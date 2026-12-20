"""
Score the workflow's insertion calls on the SMaHT HapMap mixture against the
SMaHT somatic mobile element insertion (MEI) benchmark.

The mixture is 83.5% HG005, 10% HG02622, 2% HG002, 2% HG02257, 2% HG02486 and
0.5% HG00438. The benchmark (Zenodo 10.5281/zenodo.19636324, v1.1.0) lists the
non-reference L1, Alu and SVA insertions of the five minor cell lines that
HG005 lacks, with their expected allele frequency (AF) in the mixture (0.25% to
about 14%), inside benchmark regions (BED) that cover 89% of GRCh38. HG005's own
non-reference insertions are not in it.

Truth set: the MEI VCFs, collapsed to one site per position (alleles of the
same position are split over several records; their AFs are summed). Only
sites inside the benchmark regions and on --chroms are used.

Calls:
  LOCATE  results/insertions/all_calls.tsv; scored: passed calls, AF = LOCATE's
          frequency. Recall is also given for all calls (passed or not).
  TLDR    results/tldr/calls.tsv (if tldr: run: true); scored: kept calls (the
          config's tldr: keep), AF = SampleReads / (SampleReads + EmptyReads).

Family: L1 (LINE, L1*), Alu (SINE, Alu*), SVA (Retroposon, SVA*), else other.

A call matches a truth site of the same family (unless --any-family) within
--window bp; matching is one-to-one, closest pairs first.

Unmatched scored calls are, in this order:
  outside_benchmark  not on --chroms or outside the benchmark regions
  other_family       not L1, Alu or SVA
  germline_like      AF >= --germline-af: most likely one of HG005's own
                     insertions (heterozygous in HG005: AF about 0.42), which
                     the benchmark leaves out
  false_positive     everything else
Precision = matched / (matched + false_positive), per family. Calls of
germline-like AF that do match a truth site count as matched.

Expected reads per truth site = AF x mean depth of the chromosome(s), from
results/qc/<sample>.coverage.txt (samtools coverage) if present.

Writes to <analysis>/results/smaht_comparison/:
  summary.txt     the numbers below, in words
  truth_sites.tsv each truth site, with what LOCATE and TLDR found there
  calls.tsv       each scored call on --chroms, with its classification
  recall.tsv      recall per caller, family and AF bin
  precision.tsv   precision per caller and family
"""

import argparse
import bisect
import gzip
import os
import re
import sys

import numpy as np
import pandas as pd

FAMILIES = ["L1", "Alu", "SVA"]
AF_BINS = [0, 0.005, 0.02, 0.06, 1.01]
AF_LABELS = ["<0.5%", "0.5-2%", "2-6%", ">=6%"]


def te_family(*names):
    """L1 / Alu / SVA / other from TE names or classes (first that fits)."""
    for n in names:
        n = str(n)
        if re.search(r"(^|[^A-Za-z])(L1|LINE)", n, re.I) or n.upper().startswith("L1"):
            return "L1"
        if re.search(r"alu|sine", n, re.I):
            return "Alu"
        if re.search(r"sva|retroposon", n, re.I):
            return "SVA"
    return "other"


class Regions:
    """BED intervals per chromosome (sorted, non-overlapping)."""

    def __init__(self, path, chroms):
        self.iv = {}
        with open(path) as fh:
            for line in fh:
                f = line.split("\t")
                if len(f) < 3 or f[0] not in chroms:
                    continue
                s, e = int(f[1]), int(f[2])
                if e > s:
                    self.iv.setdefault(f[0], []).append((s, e))
        for c in self.iv:
            self.iv[c].sort()
        self.starts = {c: [s for s, _ in v] for c, v in self.iv.items()}

    def contains(self, chrom, pos):
        """1-based position inside a 0-based half-open interval."""
        if chrom not in self.iv:
            return False
        i = bisect.bisect_left(self.starts[chrom], pos) - 1
        return i >= 0 and self.iv[chrom][i][0] < pos <= self.iv[chrom][i][1]

    def size(self):
        return sum(e - s for v in self.iv.values() for s, e in v)


def read_truth(truth_dir, chroms, regions):
    rows = []
    for fam, tag in (("L1", "l1"), ("Alu", "alu"), ("SVA", "sva")):
        hits = [f for f in os.listdir(truth_dir) if f.endswith(f"_mei_{tag}.vcf.gz")]
        if len(hits) != 1:
            sys.exit(f"Expected one *_mei_{tag}.vcf.gz in {truth_dir}, found {hits}")
        with gzip.open(os.path.join(truth_dir, hits[0]), "rt") as fh:
            for line in fh:
                if line.startswith("#"):
                    continue
                f = line.rstrip("\n").split("\t")
                if f[0] not in chroms:
                    continue
                info = dict(kv.split("=", 1) for kv in f[7].split(";") if "=" in kv)
                fmt = dict(zip(f[8].split(":"), f[9].split(":")))
                try:
                    af = float(fmt.get("AF", "nan"))
                except ValueError:  # "." for an unknown AF
                    af = np.nan
                sub = info.get("MEI", "").strip("()").split(",")[-1]
                rows.append(
                    {
                        "chrom": f[0],
                        "pos": int(f[1]),
                        "family": fam,
                        "subfamily": sub,
                        "af": af,
                        "length": abs(int(info.get("SVLEN", "0"))),
                    }
                )
    df = pd.DataFrame(rows)
    if df.empty:
        sys.exit(f"No truth MEIs on {','.join(chroms)}")
    site = (
        df.groupby(["chrom", "pos", "family"], as_index=False)
        .agg(
            af=("af", "sum"),
            subfamily=("subfamily", lambda x: x.mode().iloc[0]),
            length=("length", "max"),
            n_alleles=("af", "size"),
        )
        .sort_values(["chrom", "pos"])
    )
    site["af"] = site["af"].clip(upper=1)
    site["in_benchmark"] = [
        regions.contains(c, p) for c, p in zip(site["chrom"], site["pos"])
    ]
    site = site[site["in_benchmark"]].drop(columns="in_benchmark")
    site["af_bin"] = pd.cut(site["af"], AF_BINS, labels=AF_LABELS, right=False)
    return site.reset_index(drop=True)


def read_locate(path, sample, chroms):
    if not os.path.exists(path):
        sys.exit(f"Missing {path}: has the workflow finished?")
    df = pd.read_csv(path, sep="\t", dtype={"chrom": str}, low_memory=False)
    df = df[(df["sample"] == sample) & df["chrom"].isin(chroms)].copy()
    df["passed"] = df["passed"].astype(str).str.lower() == "true"
    df["family"] = [
        te_family(f, c) for f, c in zip(df["primary_family"], df["te_class"])
    ]
    df["af"] = pd.to_numeric(df["frequency"], errors="coerce")
    df["name"] = df["primary_family"].astype(str)
    df["support"] = pd.to_numeric(df["total_support"], errors="coerce")
    return df[["chrom", "start", "end", "family", "name", "af", "support", "passed"]]


def read_tldr(path, sample, chroms):
    df = pd.read_csv(path, sep="\t", dtype=str, keep_default_na=False)
    df = df[(df["sample"] == sample) & df["chrom"].isin(chroms)].copy()
    reads = pd.to_numeric(df["sample_reads"], errors="coerce")
    empty = pd.to_numeric(df["sample_empty_reads"], errors="coerce").fillna(0)
    df["af"] = reads / (reads + empty)
    df["support"] = reads
    df["family"] = [te_family(f, c) for f, c in zip(df["family"], df["te_class"])]
    df["name"] = df["tldr_family"]
    df["start"] = pd.to_numeric(df["start"], errors="coerce").astype("Int64")
    df["end"] = pd.to_numeric(df["end"], errors="coerce").astype("Int64")
    df["passed"] = df["kept"].str.lower() == "true"
    df = df[df["start"].notna() & df["end"].notna()]
    return df[["chrom", "start", "end", "family", "name", "af", "support", "passed"]]


def match(truth, calls, window, any_family):
    """One-to-one, closest first. Returns {call index: truth index} and distances."""
    pairs = []
    by_chrom = {c: g for c, g in truth.groupby("chrom")}
    for ci, c in calls.iterrows():
        g = by_chrom.get(c["chrom"])
        if g is None:
            continue
        pos = g["pos"].to_numpy()
        lo = bisect.bisect_left(pos, int(c["start"]) - window)
        hi = bisect.bisect_right(pos, int(c["end"]) + window)
        for ti in g.index[lo:hi]:
            t = truth.loc[ti]
            if not any_family and t["family"] != c["family"]:
                continue
            d = max(0, int(c["start"]) - t["pos"], t["pos"] - int(c["end"]))
            if d <= window:
                pairs.append((d, ci, ti))
    pairs.sort()
    c2t, dist, used = {}, {}, set()
    for d, ci, ti in pairs:
        if ci in c2t or ti in used:
            continue
        c2t[ci] = ti
        dist[ci] = d
        used.add(ti)
    return c2t, dist


def classify(calls, c2t, regions, germline_af):
    out = []
    for ci, c in calls.iterrows():
        if ci in c2t:
            out.append("matched")
        elif not regions.contains(c["chrom"], int(c["start"])):
            out.append("outside_benchmark")
        elif c["family"] == "other":
            out.append("other_family")
        elif pd.notna(c["af"]) and c["af"] >= germline_af:
            out.append("germline_like")
        else:
            out.append("false_positive")
    return out


def mean_depth(path, chroms):
    if not os.path.exists(path):
        return np.nan
    cov = pd.read_csv(path, sep="\t")
    cov = cov[cov.iloc[:, 0].isin(chroms)]
    if cov.empty:
        return np.nan
    length = cov["endpos"] - cov["startpos"] + 1
    return float((cov["meandepth"] * length).sum() / length.sum())


def main():
    p = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter
    )
    p.add_argument("--analysis", required=True, help="the analysis directory")
    p.add_argument("--sample", default="HapMapMix")
    p.add_argument("--chroms", default="chr1", help="comma-separated (default: chr1)")
    p.add_argument(
        "--truth-dir", help="default: <analysis>/resources/smaht/truth/GRCh38"
    )
    p.add_argument("--out", help="default: <analysis>/results/smaht_comparison")
    p.add_argument("--window", type=int, default=200, help="bp (default: 200)")
    p.add_argument(
        "--any-family", action="store_true", help="match regardless of family"
    )
    p.add_argument(
        "--germline-af",
        type=float,
        default=0.3,
        help="unmatched calls with at least this AF count as HG005 germline (default: 0.3)",
    )
    a = p.parse_args()

    A = os.path.abspath(a.analysis)
    chroms = a.chroms.split(",")
    truth_dir = a.truth_dir or os.path.join(A, "resources/smaht/truth/GRCh38")
    out = a.out or os.path.join(A, "results/smaht_comparison")
    os.makedirs(out, exist_ok=True)

    beds = [f for f in os.listdir(truth_dir) if f.endswith("_somatic_benchmark.bed")]
    if len(beds) != 1:
        sys.exit(f"Expected one *_somatic_benchmark.bed in {truth_dir}, found {beds}")
    regions = Regions(os.path.join(truth_dir, beds[0]), set(chroms))
    truth = read_truth(truth_dir, set(chroms), regions)
    depth = mean_depth(
        os.path.join(A, "results/qc", f"{a.sample}.coverage.txt"), chroms
    )
    truth["expected_reads"] = (truth["af"] * depth).round(1)

    callers = {}
    locate = read_locate(
        os.path.join(A, "results/insertions/all_calls.tsv"), a.sample, chroms
    )
    callers["LOCATE"] = locate
    tldr_path = os.path.join(A, "results/tldr/calls.tsv")
    if os.path.exists(tldr_path):
        callers["TLDR"] = read_tldr(tldr_path, a.sample, chroms)
    else:
        print(f"No {tldr_path}: TLDR is left out", file=sys.stderr)

    lines = []

    def say(s=""):
        print(s)
        lines.append(s)

    say(f"SMaHT HapMap mixture, {a.sample}, {','.join(chroms)}")
    say(
        f"Benchmark regions: {regions.size() / 1e6:.1f} Mb; mean depth: "
        + (f"{depth:.1f}x" if np.isfinite(depth) else "unknown (no coverage file)")
    )
    say(
        "Truth sites: "
        + ", ".join(f"{f} {int((truth['family'] == f).sum())}" for f in FAMILIES)
    )
    say(
        f"Matching: within {a.window} bp, "
        + ("any family" if a.any_family else "same family")
    )

    recall_rows, prec_rows, call_tables = [], [], []
    found_by = {}
    for name, calls in callers.items():
        calls = calls.reset_index(drop=True)
        scored = calls[calls["passed"]].reset_index(drop=True)
        sets = {"scored": scored}
        if name == "LOCATE":
            sets["all"] = calls
        for label, cs in sets.items():
            c2t, dist = match(truth, cs, a.window, a.any_family)
            hit = pd.Series(False, index=truth.index)
            hit[list(c2t.values())] = True
            if label == "scored":
                found_by[name] = hit
                cs = cs.copy()
                cs["status"] = classify(cs, c2t, regions, a.germline_af)
                cs["truth_pos"] = [
                    truth.loc[c2t[i], "pos"] if i in c2t else pd.NA for i in cs.index
                ]
                cs["truth_af"] = [
                    truth.loc[c2t[i], "af"] if i in c2t else np.nan for i in cs.index
                ]
                cs["dist"] = [dist.get(i, np.nan) for i in cs.index]
                cs.insert(0, "caller", name)
                call_tables.append(cs)
                for fam in FAMILIES:
                    sub = cs[cs["family"] == fam]
                    tp = int((sub["status"] == "matched").sum())
                    fp = int((sub["status"] == "false_positive").sum())
                    prec_rows.append(
                        {
                            "caller": name,
                            "family": fam,
                            "matched": tp,
                            "false_positive": fp,
                            "germline_like": int(
                                (sub["status"] == "germline_like").sum()
                            ),
                            "precision": (
                                round(tp / (tp + fp), 3) if tp + fp else np.nan
                            ),
                        }
                    )
            calls_label = {
                "all": "all",
                "scored": "passed" if name == "LOCATE" else "kept",
            }[label]
            for fam in FAMILIES + ["all"]:
                for b in AF_LABELS + ["all"]:
                    m = pd.Series(True, index=truth.index)
                    if fam != "all":
                        m &= truth["family"] == fam
                    if b != "all":
                        m &= truth["af_bin"] == b
                    n = int(m.sum())
                    k = int((hit & m).sum())
                    recall_rows.append(
                        {
                            "caller": name,
                            "calls": calls_label,
                            "family": fam,
                            "af_bin": b,
                            "truth": n,
                            "found": k,
                            "recall": round(k / n, 3) if n else np.nan,
                        }
                    )
    if len(found_by) > 1:
        either = np.logical_or.reduce([v.to_numpy() for v in found_by.values()])
        found_by["either"] = pd.Series(either, index=truth.index)
        for fam in FAMILIES + ["all"]:
            for b in AF_LABELS + ["all"]:
                m = pd.Series(True, index=truth.index)
                if fam != "all":
                    m &= truth["family"] == fam
                if b != "all":
                    m &= truth["af_bin"] == b
                n = int(m.sum())
                k = int((found_by["either"] & m).sum())
                recall_rows.append(
                    {
                        "caller": "LOCATE or TLDR",
                        "calls": "passed/kept",
                        "family": fam,
                        "af_bin": b,
                        "truth": n,
                        "found": k,
                        "recall": round(k / n, 3) if n else np.nan,
                    }
                )

    for name, hit in found_by.items():
        truth[f"found_{name}"] = hit.to_numpy()
    recall = pd.DataFrame(recall_rows)
    precision = pd.DataFrame(prec_rows)
    calls_out = (
        pd.concat(call_tables, ignore_index=True) if call_tables else pd.DataFrame()
    )

    say()
    say("== Recall (scored calls: LOCATE passed, TLDR kept) ==")
    tab = recall[(recall["calls"] != "all") & (recall["af_bin"] == "all")]
    for _, r in tab.iterrows():
        say(
            f"  {r['caller']:15s} {r['family']:4s} {r['found']:4d}/{r['truth']:<4d} {r['recall']}"
        )
    say()
    say("== Recall by allele frequency, all families ==")
    tab = recall[(recall["calls"] != "all") & (recall["family"] == "all")]
    for _, r in tab.iterrows():
        say(
            f"  {r['caller']:15s} {r['af_bin']:7s} {r['found']:4d}/{r['truth']:<4d} {r['recall']}"
        )
    if "LOCATE" in callers:
        r = recall[
            (recall["caller"] == "LOCATE")
            & (recall["calls"] == "all")
            & (recall["family"] == "all")
            & (recall["af_bin"] == "all")
        ].iloc[0]
        say(
            f"  LOCATE, all calls (passed or not): {r['found']}/{r['truth']} {r['recall']}"
        )
    say()
    say(
        f"== Precision (unmatched calls with AF >= {a.germline_af} are counted as HG005 "
        "germline, not as false positives) =="
    )
    for _, r in precision.iterrows():
        say(
            f"  {r['caller']:7s} {r['family']:4s} matched {r['matched']:4d}, false positive "
            f"{r['false_positive']:5d}, germline-like {r['germline_like']:4d}, "
            f"precision {r['precision']}"
        )
    if len(calls_out):
        say()
        say("== Scored calls by status ==")
        for (cal, st), n in calls_out.groupby(["caller", "status"]).size().items():
            say(f"  {cal:7s} {st:18s} {n}")

    truth.to_csv(os.path.join(out, "truth_sites.tsv"), sep="\t", index=False)
    calls_out.to_csv(os.path.join(out, "calls.tsv"), sep="\t", index=False)
    recall.to_csv(os.path.join(out, "recall.tsv"), sep="\t", index=False)
    precision.to_csv(os.path.join(out, "precision.tsv"), sep="\t", index=False)
    with open(os.path.join(out, "summary.txt"), "w") as fh:
        fh.write("\n".join(lines) + "\n")
    print(f"\nWritten to {out}")


if __name__ == "__main__":
    main()
