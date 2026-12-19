"""
Compare the workflow's insertion calls with those of Gerdes et al. 2022
(Nat Commun 13:7470), who called them with TLDR on the same ONT data.

Paper tables (setup_analysis.sh downloads them):
  SD4 "Non-reference MEF all ONT"   3,975 non-reference insertions carried by
                                     the parental MEFs (3,524 TLDR PASS)
  SD3 "Bulk MEF miPSCs (ONT)"        rows miPSC_45 ... miPSC_87: the 43 putative
                                     de novo insertions, each in one miPSC line

Workflow tables (results/insertions/): sites.tsv, sample_specific.tsv,
all_calls.tsv.

A paper insertion matches a workflow call on the same chromosome, within
--window bp, and of the same TE class (L1 = LINE, SINE, LTR) unless
--any-class is given.

Writes to <analysis>/results/gerdes2022_comparison/:
  summary.txt          the numbers below, in words
  germline_mef.tsv     each SD4 insertion and what the workflow found there
  germline_recall.tsv  recall of SD4 insertions per TE family and TLDR filter
  denovo.tsv           each of the paper's 43 de novo insertions and what the
                       workflow found in that sample (and in the others)
  workflow_specific.tsv
                       the workflow's sample-specific calls, flagged when the
                       paper has them as de novo or as MEF germline insertions,
                       and with the paper's truncation filter (see below)
  per_sample.tsv       de novo / sample-specific counts per sample and class
  tldr_rerun_denovo.tsv
                       the de novo insertions of the workflow's own TLDR run
                       (see below), flagged against the paper and LOCATE

TLDR rerun. If the workflow ran TLDR (tldr: run: true; results/tldr/
tldr.table.txt), the paper's own steps are applied to that table: its call
filters (Family not NA, Remappable, UnmapCover >= 0.5, LengthIns >= 100,
EndTE - StartTE >= 100, a strand, SpanReads >= 1), its truncation filter (as
above, from TLDR's StartTE/EndTE and the TLDR library's consensus lengths),
and its de novo rule: reads in exactly one sample, a miPSC line, and not a
known non-reference insertion (NonRef = NA, from TLDR -n). The results are
added to germline_mef.tsv, germline_recall.tsv, denovo.tsv and per_sample.tsv
(tldr_rerun_* columns), so that the paper, the TLDR rerun and LOCATE can be
compared side by side.

Truncation filter. Before designating de novo insertions, the paper removed
3' truncated TE insertions, and B1/B2 insertions 5' truncated by more than
2 bp. The workflow does not filter on truncation, so the same rule is applied
here to its sample-specific calls, from the TE consensus coordinates in
LOCATE's target_region: 3' truncated = the TE alignment ends more than
--three-prime-tolerance bp before the end of the consensus (default 100: the
paper gives no number, but its 43 de novo insertions lack up to 74 bp of the
L1 consensus 3' end, so its cutoff was at least that); 5' truncated SINE = it starts after consensus position
--sine-five-prime-max (default 2). When LOCATE could not see that end of the
insertion (truncation 3p_unknown / 5p_unknown / 5p3p_unknown), the call is
labelled *_unknown and kept, as truncation cannot be decided. Results are
reported with and without the filter.

Needs pandas and openpyxl (envs/compare.yaml).
"""

import argparse
import os
import sys

import numpy as np
import pandas as pd

CLASS = {"L1": "LINE", "LINE": "LINE", "SINE": "SINE", "LTR": "LTR"}


def norm_class(x):
    return CLASS.get(str(x).strip().upper(), str(x).strip().upper())


def first_sample(sample_reads):
    """'miPSC_CTRL_4|2' -> 'miPSC_CTRL_4' (the de novo rows name one sample)."""
    return str(sample_reads).split(",")[0].split("|")[0]


def fasta_lengths(path):
    lengths, name = {}, None
    with open(path) as fh:
        for line in fh:
            if line.startswith(">"):
                name = line[1:].split()[0].split("#")[0]
                lengths[name] = 0
            elif name is not None:
                lengths[name] += len(line.strip())
    return lengths


def te_span(target_region, family):
    """Lowest start and highest end on the consensus of `family` (else of any
    TE) in LOCATE's target_region, e.g. 'B1_Mus1:0-140,PolyA'."""
    spans = {}
    for item in str(target_region).split(","):
        name, sep, rng = item.rpartition(":")
        if not sep or "-" not in rng:
            continue  # PolyA / PolyT / empty
        try:
            start, end = (int(x) for x in rng.split("-", 1))
        except ValueError:
            continue
        spans.setdefault(name, []).append((start, end))
    if not spans:
        return None, None, None
    name = family if family in spans else max(spans, key=lambda n: len(spans[n]))
    return (
        name,
        min(s for s, _ in spans[name]),
        max(e for _, e in spans[name]),
    )


def paper_truncation(row, te_len, three_prime_tol, sine_five_prime_max):
    """The paper's truncation filter for one workflow call: pass,
    3p_truncated, sine_5p_truncated, *_unknown (kept) or no_te_alignment."""
    name, start, end = te_span(row["target_region"], str(row["primary_family"]))
    if name is None or name not in te_len:
        return "no_te_alignment", start, end
    locate = str(row.get("truncation", ""))
    three_p_short = te_len[name] - end > three_prime_tol
    if three_p_short and locate not in ("3p_unknown", "5p3p_unknown"):
        return "3p_truncated", start, end
    # a SINE whose 3' end is unseen still gets the 5' check
    if norm_class(row["te_class"]) == "SINE" and start > sine_five_prime_max:
        if locate in ("5p_unknown", "5p3p_unknown"):
            return "sine_5p_unknown", start, end
        return "sine_5p_truncated", start, end
    if three_p_short:
        return "3p_unknown", start, end
    return "pass", start, end


def passes_paper_filter(status):
    return status == "pass" or status.endswith("_unknown")


def parse_counts(value):
    """TLDR SampleReads 'A|3,B|1' -> {'A': 3, 'B': 1}."""
    out = {}
    for item in str(value).split(","):
        name, sep, n = item.rpartition("|")
        if sep and n.isdigit():
            out[name] = out.get(name, 0) + int(n)
    return out


def tldr_lengths(path):
    """Consensus lengths of a TLDR library ('>Family:Subfamily'), by Subfamily."""
    return {name.split(":", 1)[-1]: n for name, n in fasta_lengths_raw(path).items()}


def fasta_lengths_raw(path):
    lengths, name = {}, None
    with open(path) as fh:
        for line in fh:
            if line.startswith(">"):
                name = line[1:].split()[0]
                lengths[name] = 0
            elif name is not None:
                lengths[name] += len(line.strip())
    return lengths


def read_tldr(path, te_len, three_prime_tol, sine_five_prime_max, parental):
    """The workflow's TLDR table with the paper's filters and de novo rule."""
    df = pd.read_csv(path, sep="\t", dtype=str, keep_default_na=False)
    num = {
        c: pd.to_numeric(df[c], errors="coerce")
        for c in (
            "Start",
            "End",
            "StartTE",
            "EndTE",
            "LengthIns",
            "UnmapCover",
            "SpanReads",
        )
    }
    df = df.assign(
        chrom=df["Chrom"].astype(str),
        start=num["Start"].astype(int),
        end=num["End"].astype(int),
        te_class=df["Family"].map(norm_class),
    )
    # comparisons with NaN (TLDR's "NA") are False
    call_ok = (
        (df["Family"] != "NA")
        & (df["Remappable"].str.upper() == "TRUE")
        & (num["UnmapCover"] >= 0.5)
        & (num["LengthIns"] >= 100)
        & ((num["EndTE"] - num["StartTE"]) >= 100)
        & (df["Strand"] != "None")
        & (num["SpanReads"] >= 1)
    )
    cons = df["Subfamily"].map(te_len)
    trunc3 = (cons - num["EndTE"]) > three_prime_tol
    trunc5 = (df["te_class"] == "SINE") & (num["StartTE"] > sine_five_prime_max)
    df["paper_filter"] = np.select(
        [~call_ok, cons.isna(), trunc3, trunc5],
        ["call_filter", "no_consensus_length", "3p_truncated", "sine_5p_truncated"],
        "pass",
    )
    reads = df["SampleReads"].map(parse_counts)
    df["reads"] = reads
    df["samples"] = reads.map(lambda d: ",".join(sorted(k for k, v in d.items() if v)))
    df["n_samples"] = reads.map(lambda d: sum(1 for v in d.values() if v))
    single = df["n_samples"] == 1
    df["denovo_sample"] = np.where(single, df["samples"], "")
    df["denovo"] = (
        (df["paper_filter"] == "pass")
        & single
        & (df["denovo_sample"] != parental)
        & (df["NonRef"] == "NA")
    )
    return df.drop(columns=["Consensus"], errors="ignore")


def read_paper(paper_dir):
    sd4 = pd.read_excel(
        os.path.join(paper_dir, "SD4_nonref_insertions.xlsx"),
        sheet_name="Non-reference MEF all ONT",
    )
    sd3 = pd.read_excel(
        os.path.join(paper_dir, "SD3_denovo_insertions.xlsx"),
        sheet_name="Bulk MEF miPSCs (ONT)",
    )
    sd3 = sd3[sd3["Insertion name"].astype(str).str.startswith("miPSC_")].copy()
    for df in (sd4, sd3):
        df["Chrom"] = df["Chrom"].astype(str)
        df["te_class"] = df["Family"].map(norm_class)
    sd3["sample"] = sd3["SampleReads"].map(first_sample)
    return sd4.reset_index(drop=True), sd3.reset_index(drop=True)


class Index:
    """Calls of one table, by chromosome, for window queries."""

    def __init__(self, df):
        self.df = df.reset_index(drop=True)
        self.by_chrom = {
            c: (g.index.to_numpy(), g["start"].to_numpy(), g["end"].to_numpy())
            for c, g in self.df.groupby("chrom")
        }

    def near(self, chrom, start, end, window, te_class=None):
        """Rows within window bp of [start, end], nearest first."""
        if chrom not in self.by_chrom:
            return self.df.iloc[0:0].assign(dist=[])
        idx, s, e = self.by_chrom[chrom]
        dist = np.maximum(0, np.maximum(s - end, start - e))
        keep = dist <= window
        hits = self.df.loc[idx[keep]].assign(dist=dist[keep])
        if te_class is not None:
            hits = hits[hits["te_class"].map(norm_class) == te_class]
        return hits.sort_values("dist", kind="stable")


def load_results(res):
    def read(name):
        p = os.path.join(res, name)
        if not os.path.exists(p):
            sys.exit(f"Missing {p}: has the workflow finished?")
        return pd.read_csv(p, sep="\t", dtype={"chrom": str}, low_memory=False)

    sites = read("sites.tsv")
    specific = read("sample_specific.tsv")
    calls = read("all_calls.tsv")
    samples = [c[len("status_") :] for c in sites.columns if c.startswith("status_")]
    return sites, specific, calls, samples


def main():
    p = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter
    )
    p.add_argument("--analysis", default=".", help="analysis directory (default: .)")
    p.add_argument(
        "--paper", help="paper tables (default: <analysis>/resources/gerdes2022/paper)"
    )
    p.add_argument("--results", help="default: <analysis>/results/insertions")
    p.add_argument("--out", help="default: <analysis>/results/gerdes2022_comparison")
    p.add_argument("--window", type=int, default=100, help="bp (default 100)")
    p.add_argument(
        "--any-class", action="store_true", help="match regardless of TE class"
    )
    p.add_argument("--parental", default="MEF", help="parental sample (default MEF)")
    p.add_argument(
        "--te-fasta",
        help="TE library the workflow used (default: <analysis>/resources/genome/te.fa)",
    )
    p.add_argument(
        "--three-prime-tolerance",
        type=int,
        default=100,
        help="bp missing from the consensus 3' end still counted as full (default 100)",
    )
    p.add_argument(
        "--sine-five-prime-max",
        type=int,
        default=2,
        help="SINE 5' truncation allowed, bp (default 2, as in the paper)",
    )
    p.add_argument(
        "--tldr",
        help="the workflow's TLDR table (default: <analysis>/results/tldr/tldr.table.txt;"
        " skipped if missing)",
    )
    p.add_argument(
        "--tldr-te-fasta",
        help="TLDR's TE library (default: <analysis>/resources/genome/tldr_te.fa)",
    )
    a = p.parse_args()

    paper = a.paper or os.path.join(a.analysis, "resources", "gerdes2022", "paper")
    res = a.results or os.path.join(a.analysis, "results", "insertions")
    out = a.out or os.path.join(a.analysis, "results", "gerdes2022_comparison")
    os.makedirs(out, exist_ok=True)

    sd4, sd3 = read_paper(paper)
    sites, specific, calls, samples = load_results(res)
    te_fasta = a.te_fasta or os.path.join(a.analysis, "resources", "genome", "te.fa")
    if not os.path.exists(te_fasta):
        sys.exit(f"Missing {te_fasta}: give the workflow's TE library with --te-fasta")
    te_len = fasta_lengths(te_fasta)
    trunc = [
        paper_truncation(r, te_len, a.three_prime_tolerance, a.sine_five_prime_max)
        for _, r in specific.iterrows()
    ]
    specific = specific.assign(
        te_start=pd.array([t[1] for t in trunc], dtype="Int64"),
        te_end=pd.array([t[2] for t in trunc], dtype="Int64"),
        paper_filter=[t[0] for t in trunc],
    )
    if a.parental not in samples:
        sys.exit(f"Parental sample {a.parental} not in sites.tsv ({samples})")
    site_idx, call_idx, spec_idx = Index(sites), Index(calls), Index(specific)

    tldr_table = a.tldr or os.path.join(a.analysis, "results", "tldr", "tldr.table.txt")
    tldr = None
    if os.path.exists(tldr_table):
        lib = a.tldr_te_fasta or os.path.join(
            a.analysis, "resources", "genome", "tldr_te.fa"
        )
        if not os.path.exists(lib):
            sys.exit(f"Missing {lib}: give TLDR's TE library with --tldr-te-fasta")
        tldr = read_tldr(
            tldr_table,
            tldr_lengths(lib),
            a.three_prime_tolerance,
            a.sine_five_prime_max,
            a.parental,
        )
        tldr_idx = Index(tldr)
    else:
        print(f"No {tldr_table}: the TLDR rerun is left out", file=sys.stderr)

    def tldr_near(r, sample=None):
        """The rerun's calls near paper row r (with reads in sample, if given)."""
        h = tldr_idx.near(r.Chrom, r.Start, r.End, a.window, cls(r.te_class))
        if sample is not None and len(h):
            h = h[h["reads"].map(lambda d: d.get(sample, 0) > 0)]
        return h

    def cls(x):
        return None if a.any_class else x

    lines = []

    def say(s=""):
        lines.append(s)
        print(s)

    # ---- 1. germline: the parental MEFs' non-reference insertions (SD4) ----
    rows = []
    for r in sd4.itertuples(index=False):
        hit = site_idx.near(r.Chrom, r.Start, r.End, a.window, cls(r.te_class))
        mef_pass = hit[hit[f"status_{a.parental}"] == "PASS"] if len(hit) else hit
        if len(mef_pass):
            h, status = mef_pass.iloc[0], "PASS"
        elif len(hit):
            h, status = (
                hit.iloc[0],
                f"PASS_other_samples_only/{hit.iloc[0][f'status_{a.parental}']}",
            )
        else:
            c = call_idx.near(r.Chrom, r.Start, r.End, a.window, cls(r.te_class))
            c = c[c["sample"] == a.parental] if len(c) else c
            h, status = None, ("FAIL" if len(c) else "none")
        rerun = {}
        if tldr is not None:
            t = tldr_near(r)
            t_mef = (
                t[t["reads"].map(lambda d: d.get(a.parental, 0) > 0)] if len(t) else t
            )
            t_ok = (
                t_mef[t_mef["paper_filter"] != "call_filter"] if len(t_mef) else t_mef
            )
            if len(t_ok):
                st, th = "call_filters_pass", t_ok.iloc[0]
            elif len(t_mef):
                st, th = "call_filters_fail", t_mef.iloc[0]
            elif len(t):
                st, th = "other_samples_only", t.iloc[0]
            else:
                st, th = "none", None
            rerun = {
                "tldr_rerun_mef": st,
                "tldr_rerun_filter": th["Filter"] if th is not None else "",
                "tldr_rerun_mef_reads": (
                    th["reads"].get(a.parental, 0) if th is not None else 0
                ),
            }
        rows.append(
            {
                "chrom": r.Chrom,
                "start": r.Start,
                "end": r.End,
                "family": r.Family,
                "subfamily": r.Subfamily,
                "tldr_filter": r.Filter,
                "tldr_length": r.LengthIns,
                **rerun,
                "workflow_mef": status,
                "site_id": h["site_id"] if h is not None else "",
                "workflow_family": h["family"] if h is not None else "",
                "workflow_n_pass": h["n_pass"] if h is not None else 0,
                "workflow_mef_gt": (
                    h.get(f"gt_{a.parental}", "") if h is not None else ""
                ),
                "dist": h["dist"] if h is not None else np.nan,
            }
        )
    germ = pd.DataFrame(rows)
    germ.to_csv(os.path.join(out, "germline_mef.tsv"), sep="\t", index=False)
    germ["found"] = germ["workflow_mef"] == "PASS"
    germ["rerun_found"] = (
        germ["tldr_rerun_mef"] == "call_filters_pass" if tldr is not None else False
    )
    rec = (
        germ.groupby(["family", "subfamily", "tldr_filter"])
        .agg(
            paper=("found", "size"),
            workflow_pass=("found", "sum"),
            tldr_rerun=("rerun_found", "sum"),
        )
        .reset_index()
    )
    rec["recall"] = (rec["workflow_pass"] / rec["paper"]).round(3)
    rec["tldr_rerun_recall"] = (rec["tldr_rerun"] / rec["paper"]).round(3)
    if tldr is None:
        rec = rec.drop(columns=["tldr_rerun", "tldr_rerun_recall"])
    rec.to_csv(os.path.join(out, "germline_recall.tsv"), sep="\t", index=False)

    mef_sites = sites[sites[f"status_{a.parental}"] == "PASS"]
    matched_sites = set(germ.loc[germ["found"], "site_id"])
    say("== Germline: non-reference insertions of the parental MEFs (paper SD4) ==")
    for f, g in [("TLDR PASS", germ[germ.tldr_filter == "PASS"]), ("all", germ)]:
        say(
            f"  paper {f:9s}: {len(g):5d}; workflow PASS in {a.parental}: "
            f"{int(g.found.sum()):5d} ({g.found.mean():.1%})"
        )
    for fam, g in germ[germ.tldr_filter == "PASS"].groupby("family"):
        say(
            f"    {fam:5s} {int(g.found.sum()):5d} / {len(g):5d} ({g.found.mean():.1%})"
        )
    n_match = int(mef_sites["site_id"].isin(matched_sites).sum())
    say(
        f"  workflow PASS sites in {a.parental}: {len(mef_sites)}; "
        f"{n_match} match a paper insertion, {len(mef_sites) - n_match} do not"
    )
    if "known" in mef_sites and len(mef_sites):
        say(
            f"  workflow {a.parental} PASS sites that are known non-reference insertions: "
            f"{mef_sites['known'].astype(str).str.lower().eq('true').mean():.1%} "
            "(paper: 86.3% of its calls)"
        )
    say(
        "  (the TE library has only 12 families, so calls of other families are not "
        "expected from either tool)"
    )
    if tldr is not None:
        say()
        say("== Germline, TLDR rerun (results/tldr/, the paper's call filters) ==")
        mef = tldr[
            tldr["reads"].map(lambda d: d.get(a.parental, 0) > 0)
            & (tldr["paper_filter"] != "call_filter")
        ]
        say(
            f"  rerun calls in {a.parental} passing the call filters: {len(mef)} "
            f"(paper: 3,975)"
        )
        if len(mef):
            say(
                f"  of which known non-reference insertions: "
                f"{(mef['NonRef'] != 'NA').mean():.1%} (paper: 86.3%)"
            )
            others = [s for s in samples if s != a.parental]
            frac = [mef["reads"].map(lambda d: d.get(s, 0) > 0).mean() for s in others]
            if frac:
                say(
                    f"  found in each miPSC line, on average: {np.mean(frac):.1%} "
                    "(paper: 99.6%)"
                )
        for f, g in [("TLDR PASS", germ[germ.tldr_filter == "PASS"]), ("all", germ)]:
            say(
                f"  paper {f:9s}: {len(g):5d}; rerun in {a.parental}, call filters "
                f"passed: {int(g.rerun_found.sum()):5d} ({g.rerun_found.mean():.1%})"
            )
        for st, n in germ["tldr_rerun_mef"].value_counts().items():
            say(f"    {st:20s} {n}")

    # ---- 2. the paper's 43 de novo insertions (SD3) ----
    rows = []
    for r in sd3.itertuples(index=False):
        s = r.sample
        sp = spec_idx.near(r.Chrom, r.Start, r.End, a.window, cls(r.te_class))
        sp = sp[sp["sample"] == s] if len(sp) else sp
        c = call_idx.near(r.Chrom, r.Start, r.End, a.window, cls(r.te_class))
        own = c[c["sample"] == s] if len(c) else c
        own_pass = (
            own[own["passed"].astype(str).str.lower() == "true"] if len(own) else own
        )
        others = sorted(set(c["sample"]) - {s}) if len(c) else []
        if len(sp):
            status, h = "sample_specific", sp.iloc[0]
        elif len(own_pass):
            status, h = "PASS_not_specific", own_pass.iloc[0]
        elif len(own):
            status, h = "FAIL", own.iloc[0]
        else:
            status, h = "none", None
        rerun = {}
        if tldr is not None:
            t = tldr_near(r)
            t_own = tldr_near(r, s)
            t_dn = t_own[t_own["denovo"]] if len(t_own) else t_own
            if len(t_dn):
                st, th = "denovo", t_dn.iloc[0]
            elif len(t_own):
                th = t_own.iloc[0]
                if th["paper_filter"] != "pass":
                    st = th["paper_filter"]
                elif th["n_samples"] > 1:
                    st = "also_in_other_samples"
                else:
                    st = "known_nonref"
            elif len(t):
                st, th = "other_samples_only", t.iloc[0]
            else:
                st, th = "none", None
            rerun = {
                "tldr_rerun": st,
                "tldr_rerun_filter": th["Filter"] if th is not None else "",
                "tldr_rerun_reads": th["reads"].get(s, 0) if th is not None else 0,
                "tldr_rerun_samples": th["samples"] if th is not None else "",
            }
        rows.append(
            {
                "insertion": r[sd3.columns.get_loc("Insertion name")],
                "sample": s,
                "chrom": r.Chrom,
                "start": r.Start,
                "end": r.End,
                "family": r.Family,
                "subfamily": r.Subfamily,
                "tldr_length": r.LengthIns,
                "tldr_span_reads": r.SpanReads,
                "tldr_filter": r.Filter,
                "pcr": r[sd3.columns.get_loc("PCR amplified?")],
                **rerun,
                "workflow": status,
                "workflow_paper_filter": (
                    h["paper_filter"] if status == "sample_specific" else ""
                ),
                "workflow_family": h["family"] if h is not None else "",
                "workflow_support": h["total_support"] if h is not None else np.nan,
                "workflow_frequency": h["frequency"] if h is not None else np.nan,
                "dist": h["dist"] if h is not None else np.nan,
                "calls_in_other_samples": ",".join(others),
            }
        )
    dn = pd.DataFrame(rows)
    dn.to_csv(os.path.join(out, "denovo.tsv"), sep="\t", index=False)
    say()
    say("== De novo insertions in miPSC lines (paper SD3, n = %d) ==" % len(dn))
    for st, n in dn["workflow"].value_counts().items():
        say(f"  {st:18s} {n}")
    dn_kept = (dn["workflow"] == "sample_specific") & dn["workflow_paper_filter"].map(
        passes_paper_filter
    ).astype(bool)
    say(
        f"  sample_specific and passing the paper's truncation filter: {int(dn_kept.sum())}"
    )
    for fam, g in dn.groupby("family"):
        say(
            f"    {fam:5s} sample-specific {int((g.workflow == 'sample_specific').sum())} / {len(g)}"
            f" (truncation filter: {int(dn_kept[g.index].sum())})"
        )
    if tldr is not None:
        say("  TLDR rerun, the paper's steps:")
        for st, n in dn["tldr_rerun"].value_counts().items():
            say(f"    {st:22s} {n}")
        both = int(((dn["tldr_rerun"] == "denovo") & dn_kept).sum())
        say(f"  de novo in the rerun and sample-specific + filtered in LOCATE: {both}")

    # ---- 3. the workflow's sample-specific calls ----
    sd3_idx = Index(
        sd3.rename(columns={"Chrom": "chrom", "Start": "start", "End": "end"})
    )
    sd4_idx = Index(
        sd4.rename(columns={"Chrom": "chrom", "Start": "start", "End": "end"})
    )
    flags = []
    for r in specific.itertuples(index=False):
        c = norm_class(r.te_class)
        d = sd3_idx.near(r.chrom, r.start, r.end, a.window, cls(c))
        d = d[d["sample"] == r.sample] if len(d) else d
        g = sd4_idx.near(r.chrom, r.start, r.end, a.window, cls(c))
        flags.append(
            "paper_denovo" if len(d) else ("paper_MEF_germline" if len(g) else "new")
        )
    specific = specific.assign(paper=flags)
    specific.to_csv(os.path.join(out, "workflow_specific.tsv"), sep="\t", index=False)
    say()
    say(f"== Workflow sample-specific calls (n = {len(specific)}) ==")
    for st, n in specific["paper"].value_counts().items():
        say(f"  {st:18s} {n}")
    kept = specific["paper_filter"].map(passes_paper_filter).astype(bool)
    say(
        f"  paper's truncation filter (3' > {a.three_prime_tolerance} bp, "
        f"SINE 5' > {a.sine_five_prime_max} bp): {int(kept.sum())} kept"
    )
    for st, n in specific["paper_filter"].value_counts().items():
        say(f"    {st:18s} {n}")
    for st, n in specific.loc[kept, "paper"].value_counts().items():
        say(f"    kept, {st:12s} {n}")
    say("  (a paper_MEF_germline hit means the parental MEFs carry it in the paper:")
    say("   the workflow missed it in the MEFs, and it is not de novo)")

    # ---- 3b. the TLDR rerun's de novo calls ----
    rdn = pd.DataFrame()
    if tldr is not None:
        rdn = tldr[tldr["denovo"]].copy()
        pflag, lflag = [], []
        for r in rdn.itertuples(index=False):
            c, smp = r.te_class, r.denovo_sample
            d = sd3_idx.near(r.chrom, r.start, r.end, a.window, cls(c))
            d = d[d["sample"] == smp] if len(d) else d
            g = sd4_idx.near(r.chrom, r.start, r.end, a.window, cls(c))
            pflag.append(
                "paper_denovo"
                if len(d)
                else ("paper_MEF_germline" if len(g) else "new")
            )
            sp = spec_idx.near(r.chrom, r.start, r.end, a.window, cls(c))
            sp = sp[sp["sample"] == smp] if len(sp) else sp
            own = call_idx.near(r.chrom, r.start, r.end, a.window, cls(c))
            own = own[own["sample"] == smp] if len(own) else own
            ok = (
                own[own["passed"].astype(str).str.lower() == "true"]
                if len(own)
                else own
            )
            if len(sp):
                lflag.append(
                    "sample_specific"
                    if passes_paper_filter(sp.iloc[0]["paper_filter"])
                    else f"sample_specific/{sp.iloc[0]['paper_filter']}"
                )
            else:
                lflag.append(
                    "PASS_not_specific" if len(ok) else ("FAIL" if len(own) else "none")
                )
        rdn = rdn.assign(sample=rdn["denovo_sample"], paper=pflag, locate=lflag)
        keep_cols = [
            "sample",
            "chrom",
            "start",
            "end",
            "Strand",
            "Family",
            "Subfamily",
            "te_class",
            "StartTE",
            "EndTE",
            "LengthIns",
            "UnmapCover",
            "SpanReads",
            "UsedReads",
            "EmptyReads",
            "TSD",
            "Filter",
            "paper",
            "locate",
            "UUID",
        ]
        rdn = rdn[keep_cols].sort_values(["sample", "chrom", "start"])
        rdn.to_csv(os.path.join(out, "tldr_rerun_denovo.tsv"), sep="\t", index=False)
        say()
        say(
            f"== TLDR rerun: de novo insertions by the paper's rule (n = {len(rdn)}) =="
        )
        for st, n in rdn["paper"].value_counts().items():
            say(f"  {st:18s} {n}")
        say("  LOCATE in the same sample:")
        for st, n in rdn["locate"].value_counts().items():
            say(f"    {st:30s} {n}")

    # ---- 4. per sample ----
    pp = dn.groupby(["sample", dn["family"].map(norm_class).rename("te_class")]).size()
    ww = specific.groupby(["sample", specific["te_class"].map(norm_class)]).size()
    spec_kept = specific[kept]
    wf = spec_kept.groupby(["sample", spec_kept["te_class"].map(norm_class)]).size()
    both = (
        specific[specific["paper"] == "paper_denovo"]
        .groupby(["sample", specific["te_class"].map(norm_class)])
        .size()
    )
    counts = {
        "paper_denovo": pp,
        "workflow_specific": ww,
        "workflow_specific_filtered": wf,
        "both": both,
    }
    if tldr is not None:
        counts["tldr_rerun_denovo"] = rdn.groupby(["sample", "te_class"]).size()
        counts["tldr_rerun_paper_denovo"] = (
            rdn[rdn["paper"] == "paper_denovo"].groupby(["sample", "te_class"]).size()
        )
    ps = (
        pd.concat(
            counts,
            axis=1,
        )
        .fillna(0)
        .astype(int)
        .reset_index()
    )
    for c in counts:  # a column with no counts at all is missing after concat
        if c not in ps:
            ps[c] = 0
    ps.to_csv(os.path.join(out, "per_sample.tsv"), sep="\t", index=False)
    say()
    say(
        "== Per sample (paper de novo / workflow sample-specific / "
        "after truncation filter / both"
        + (" / TLDR rerun de novo / of these in the paper" if tldr is not None else "")
        + ") =="
    )
    cols = list(counts)
    tot = ps.groupby("sample")[cols].sum()
    tot = tot.reindex([s for s in samples if s != a.parental], fill_value=0)
    for s, r in tot.iterrows():
        say(
            f"  {s:14s} {r.paper_denovo:3d} {r.workflow_specific:4d} "
            f"{r.workflow_specific_filtered:4d} {r.both:3d}"
            + (
                f" {r.tldr_rerun_denovo:4d} {r.tldr_rerun_paper_denovo:3d}"
                if tldr is not None
                else ""
            )
        )
    ctrl = [s for s in tot.index if "CTRL" in s]
    lam = [s for s in tot.index if "LAM" in s]
    if ctrl and lam:
        say(
            f"  control vs lamivudine: paper {tot.loc[ctrl, 'paper_denovo'].sum()} vs "
            f"{tot.loc[lam, 'paper_denovo'].sum()}, workflow "
            f"{tot.loc[ctrl, 'workflow_specific'].sum()} vs {tot.loc[lam, 'workflow_specific'].sum()} "
            f"({tot.loc[ctrl, 'workflow_specific_filtered'].sum()} vs "
            f"{tot.loc[lam, 'workflow_specific_filtered'].sum()} after the truncation filter) "
            "(the paper: 3TC blocks retrotransposition)"
        )
        if tldr is not None:
            say(
                f"  TLDR rerun: {tot.loc[ctrl, 'tldr_rerun_denovo'].sum()} vs "
                f"{tot.loc[lam, 'tldr_rerun_denovo'].sum()}"
            )

    with open(os.path.join(out, "summary.txt"), "w") as fh:
        fh.write("\n".join(lines) + "\n")
    print(f"\nTables in {out}", file=sys.stderr)


if __name__ == "__main__":
    main()
