"""
Pool the LOCATE calls of all samples and compare them.

all_calls.tsv   every LOCATE call of every sample, with extra_info split into
                columns
sites.tsv       PASS calls merged across samples into sites: calls of different
                samples within --max-dist bp (and, with --match, of the same TE
                class or family) form one site. Per sample: status (PASS / FAIL =
                only a filtered call within --max-dist / - = no call), allele
                frequency, genotype, supporting reads and read depth at the site.
sample_specific.tsv
                sites that PASS in exactly one sample, have no call at all
                (passed or not) in any other sample, are covered by at least
                --min-depth reads in every other sample, do not overlap a known
                insertion, and whose sample is not in a --reference-conditions
                condition. These are the candidate de novo / somatic insertions.
"""

import argparse
import sys
from collections import Counter

import numpy as np
import pandas as pd
import pysam
from intervaltree import IntervalTree

CALL_COLS = [
    "sample",
    "condition",
    "chrom",
    "start",
    "end",
    "family",
    "primary_family",
    "te_class",
    "strand",
    "frequency",
    "genotype",
    "genotype_quality",
    "passed",
    "total_support",
    "leftClipReads",
    "spanningReads",
    "rightClipReads",
    "truncation",
    "reconstructedEnds",
    "hasPolyA",
    "hasTSD",
    "assembled",
    "singleton",
    "self2self",
    "soloLTR",
    "tsd_seq",
    "tsd_len",
    "insertion_len",
    "query_region",
    "target_region",
    "insertion_seq",
    "upstream_seq",
    "downstream_seq",
]


def parse_extra(s):
    out = {}
    for item in str(s).split(","):
        if "=" in item:
            k, v = item.split("=", 1)
            out[k] = v
    return out


def seq_len(s):
    s = str(s)
    return 0 if s in (".", "", "nan") else len(s)


def read_calls(sample, condition, path):
    df = pd.read_csv(path, sep="\t", dtype={"chrom": str})
    if df.empty:
        return pd.DataFrame(columns=CALL_COLS)
    extra = pd.DataFrame([parse_extra(x) for x in df["extra_info"]], index=df.index)
    df = pd.concat([df.drop(columns=["extra_info"]), extra], axis=1)
    df.insert(0, "sample", sample)
    df.insert(1, "condition", condition)
    df["passed"] = df["passed"].astype(str).str.lower() == "true"
    df["family"] = df["family"].astype(str)
    df["primary_family"] = df["family"].str.split(",").str[0]
    df["te_class"] = df.get("teClass", "unknown")
    df["tsd_len"] = df["tsd_seq"].map(seq_len)
    df["insertion_len"] = df["insertion_seq"].map(seq_len)
    if "genotype_quality" not in df:
        df["genotype_quality"] = np.nan
    for c in CALL_COLS:
        if c not in df:
            df[c] = np.nan
    return df[CALL_COLS]


def merge_sites(passed, max_dist, match):
    """Single-linkage merge of PASS calls on the same chromosome (and key)."""
    key = {"class": "te_class", "family": "primary_family", "none": None}[match]
    passed = passed.copy()
    passed["_key"] = passed[key] if key else ""
    passed = passed.sort_values(["chrom", "_key", "start", "end"]).reset_index(
        drop=True
    )
    site_ids = np.empty(len(passed), dtype=np.int64)
    sid, last = -1, None
    for i, (chrom, k, start, end) in enumerate(
        passed[["chrom", "_key", "start", "end"]].itertuples(index=False)
    ):
        if (
            last is None
            or last[0] != chrom
            or last[1] != k
            or start - last[2] > max_dist
        ):
            sid += 1
            last = [chrom, k, end]
        else:
            last[2] = max(last[2], end)
        site_ids[i] = sid
    passed["site_idx"] = site_ids
    return passed.drop(columns="_key")


def call_trees(calls):
    trees = {}
    for (sample, chrom), g in calls.groupby(["sample", "chrom"]):
        t = IntervalTree()
        for s, e in zip(g["start"], g["end"]):
            t.addi(int(s), max(int(e), int(s) + 1))
        trees[(sample, chrom)] = t
    return trees


def known_tree(path, window):
    trees = {}
    if not path:
        return trees
    with open(path) as fh:
        for line in fh:
            c = line.split("\t")
            if len(c) < 3:
                continue
            s, e = max(0, int(c[1]) - window), int(c[2]) + window
            trees.setdefault(c[0], IntervalTree()).addi(s, max(e, s + 1))
    return trees


def depth_at(bam, chrom, start, end, min_mapq):
    """Primary reads with MAPQ >= min_mapq that overlap the insertion site."""
    n = 0
    try:
        it = bam.fetch(chrom, max(0, start), end + 1)
    except ValueError:
        return 0
    for r in it:
        if r.is_secondary or r.is_supplementary or r.is_unmapped:
            continue
        if r.mapping_quality >= min_mapq:
            n += 1
    return n


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument(
        "--samples", nargs="+", required=True, help="sample:condition:locate_tsv:bam"
    )
    p.add_argument("--max-dist", type=int, default=100)
    p.add_argument("--match", choices=["class", "family", "none"], default="class")
    p.add_argument("--min-depth", type=int, default=5)
    p.add_argument("--min-mapq", type=int, default=20)
    p.add_argument("--reference-conditions", nargs="*", default=[])
    p.add_argument("--known")
    p.add_argument("--known-window", type=int, default=100)
    p.add_argument("--out-calls", required=True)
    p.add_argument("--out-sites", required=True)
    p.add_argument("--out-specific", required=True)
    a = p.parse_args()

    info = [s.split(":", 3) for s in a.samples]
    samples = [x[0] for x in info]
    condition = {x[0]: x[1] for x in info}
    bams = {x[0]: x[3] for x in info}

    calls = pd.concat(
        [read_calls(s, c, tsv) for s, c, tsv, _ in info], ignore_index=True
    )
    # without any call the column is object dtype, and calls[calls["passed"]]
    # would then select columns instead of rows
    calls["passed"] = calls["passed"].astype(bool)
    calls = calls.sort_values(["sample", "chrom", "start"])
    calls.to_csv(a.out_calls, sep="\t", index=False)
    print(f"{len(calls)} calls, {int(calls['passed'].sum())} PASS", file=sys.stderr)

    passed = merge_sites(calls[calls["passed"]], a.max_dist, a.match)
    trees = call_trees(calls)  # all calls, passed or not
    known = known_tree(a.known, a.known_window)
    handles = {s: pysam.AlignmentFile(b) for s, b in bams.items()}

    sites = []
    for sid, g in passed.groupby("site_idx", sort=True):
        chrom = g["chrom"].iloc[0]
        start, end = int(g["start"].min()), int(g["end"].max())
        by_sample = {
            s: gg.sort_values("total_support", kind="stable").iloc[-1]
            for s, gg in g.groupby("sample")
        }
        row = {
            "_idx": sid,
            "chrom": chrom,
            "start": start,
            "end": end,
            "te_class": Counter(g["te_class"]).most_common(1)[0][0],
            "family": Counter(g["primary_family"]).most_common(1)[0][0],
            "strand": Counter(g["strand"].astype(str)).most_common(1)[0][0],
            "n_pass": len(by_sample),
            "pass_samples": ",".join(s for s in samples if s in by_sample),
            "known": bool(known.get(chrom) and known[chrom].overlaps(start, end + 1)),
        }
        for s in samples:
            if s in by_sample:
                c = by_sample[s]
                status = "PASS"
            else:
                t = trees.get((s, chrom))
                hit = t is not None and t.overlaps(
                    start - a.max_dist, end + a.max_dist + 1
                )
                status = "FAIL" if hit else "-"
                c = None
            row[f"status_{s}"] = status
            row[f"freq_{s}"] = c["frequency"] if c is not None else np.nan
            row[f"gt_{s}"] = c["genotype"] if c is not None else ""
            row[f"support_{s}"] = c["total_support"] if c is not None else 0
            row[f"depth_{s}"] = depth_at(handles[s], chrom, start, end, a.min_mapq)
        # a site with one PASS sample can become sample-specific: the other
        # samples' depth must then be measured at the call that is reported,
        # not over the merged span (kept out of sites.tsv)
        if len(by_sample) == 1:
            ((only, c),) = by_sample.items()
            row["_rep_depth"] = {
                o: depth_at(
                    handles[o], chrom, int(c["start"]), int(c["end"]), a.min_mapq
                )
                for o in samples
                if o != only
            }
        else:
            row["_rep_depth"] = None
        sites.append(row)

    sites = pd.DataFrame(sites)
    if sites.empty:
        sites = pd.DataFrame(
            columns=[
                "site_id",
                "chrom",
                "start",
                "end",
                "te_class",
                "family",
                "strand",
                "n_pass",
                "pass_samples",
                "known",
            ]
            + [
                f"{x}_{s}"
                for s in samples
                for x in ("status", "freq", "gt", "support", "depth")
            ]
        )
    else:
        sites = sites.sort_values(["chrom", "start"]).reset_index(drop=True)
        sites.insert(0, "site_id", [f"site{i + 1:06d}" for i in range(len(sites))])
        passed["site_id"] = passed["site_idx"].map(
            dict(zip(sites["_idx"], sites["site_id"]))
        )
        sites = sites.drop(columns="_idx")

    # sample-specific insertions
    reference = set(a.reference_conditions)
    specific = []
    spec_sample = []
    for _, r in sites.iterrows():
        s = r["pass_samples"] if r["n_pass"] == 1 else ""
        ok = bool(s) and not r["known"] and condition[s] not in reference
        if ok:
            for o in samples:
                if o == s:
                    continue
                if r[f"status_{o}"] != "-" or r["_rep_depth"][o] < a.min_depth:
                    ok = False
                    break
        spec_sample.append(s if ok else "")
        if ok:
            specific.append((r["site_id"], s))
    sites["specific_sample"] = spec_sample
    rep_depth = dict(zip(sites["site_id"], sites.get("_rep_depth", [])))
    sites.drop(columns="_rep_depth", errors="ignore").to_csv(
        a.out_sites, sep="\t", index=False
    )

    # details of the PASS call behind each sample-specific site
    rows = []
    for site_id, s in specific:
        c = passed[(passed["site_id"] == site_id) & (passed["sample"] == s)]
        c = c.sort_values("total_support", kind="stable").iloc[-1]
        row = {"site_id": site_id}
        row.update({k: c[k] for k in CALL_COLS})
        others = [o for o in samples if o != s]
        row["min_depth_other_samples"] = (
            int(min(rep_depth[site_id][o] for o in others)) if others else np.nan
        )
        rows.append(row)
    out = pd.DataFrame(
        rows, columns=["site_id"] + CALL_COLS + ["min_depth_other_samples"]
    )
    out.to_csv(a.out_specific, sep="\t", index=False)

    print(f"{len(sites)} sites; {len(out)} sample-specific insertions", file=sys.stderr)
    for s in samples:
        print(
            f"  {s}: {int((out['sample'] == s).sum())} sample-specific", file=sys.stderr
        )


if __name__ == "__main__":
    main()
