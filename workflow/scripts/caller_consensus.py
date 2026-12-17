"""
Match the LOCATE calls of each sample with those of the second callers
(sTELLeR and/or TLDR).

Per sample and chromosome, calls are paired one to one, closest first, if
they are at most --max-dist bp apart and (with --match) of the same TE class
or family: LOCATE PASS calls with each second caller, then the second-caller
calls left over with each other. sTELLeR reports the TE consensus name; its
class is looked up in the TE class file. TLDR calls come from tldr_calls.py
(one row per call and sample; only rows with kept = True are used).

caller_consensus.tsv
    one row per insertion: callers = the callers that found it, joined with
    '+' (e.g. locate+steller+tldr), with the details of each caller. Each
    second caller's <caller>_distance is the distance to the row's pos (the
    LOCATE call, else the first caller's call).
caller_concordance.tsv
    per sample, second caller and TE class: calls of LOCATE and of that caller
    (each counted under its own TE class), matched pairs of that class (both)
    and matched pairs where the callers disagree on the class (class_mismatch;
    only with --match none or family), unmatched calls, and the fraction of
    each caller's calls that were matched. A second caller needs a minimum
    number of supporting reads (sTELLeR: more than --steller-sr; TLDR:
    --tldr-min-reads over all samples), so LOCATE's single- or few-read
    (low-frequency) calls may be out of its reach; the locate_multiread
    columns count only LOCATE calls with at least that many reads.
"""

import argparse

import numpy as np
import pandas as pd

LOCATE_KEEP = [
    "chrom",
    "start",
    "primary_family",
    "te_class",
    "strand",
    "frequency",
    "genotype",
    "total_support",
]
# per caller: (column of the call table, output column suffix)
DETAILS = {
    "locate": [
        ("family", "family"),
        ("strand", "strand"),
        ("frequency", "frequency"),
        ("genotype", "genotype"),
        ("total_support", "support"),
    ],
    "steller": [
        ("pos", "pos"),
        ("ins_len", "ins_len"),
        ("family", "family"),
        ("te_class", "class"),
        ("genotype", "genotype"),
    ],
    "tldr": [
        ("pos", "pos"),
        ("end", "end"),
        ("family", "family"),
        ("te_class", "class"),
        ("strand", "strand"),
        ("sample_reads", "support"),
        ("sample_empty_reads", "empty_reads"),
        ("span_reads", "span_reads"),
        ("num_samples", "num_samples"),
        ("filter", "filter"),
        ("uuid", "uuid"),
    ],
}
INT_SUFFIXES = (
    "_distance",
    "_pos",
    "_end",
    "_ins_len",
    "_support",
    "_empty_reads",
    "_span_reads",
    "_num_samples",
)
SUMMARY_COLS = [
    "sample",
    "condition",
    "caller",
    "te_class",
    "locate",
    "other",
    "both",
    "class_mismatch",
    "locate_only",
    "other_only",
    "frac_locate_confirmed",
    "frac_other_confirmed",
    "locate_multiread",
    "locate_multiread_both",
    "frac_locate_multiread_confirmed",
]

# LOCATE reads the classes from the class file in upper case but writes
# RETROPOSON as "Retroposon" (FileIO.pyx); label the other callers' calls the
# same way so that classes compare equal
LOCATE_CLASS_LABEL = {"RETROPOSON": "Retroposon"}


def locate_label(cls):
    return LOCATE_CLASS_LABEL.get(str(cls).upper(), cls)


def read_steller(path, te_class):
    rows = []
    with open(path) as fh:
        for line in fh:
            if line.startswith("#") or not line.strip():
                continue
            f = line.rstrip("\n").split("\t")
            info = dict(
                kv.split("=", 1) if "=" in kv else (kv, "") for kv in f[7].split(";")
            )
            # TE names may contain ':' (FORMAT is TE:TS:HT:GT, TE first), so
            # split the sample field from the right
            keys = f[8].split(":")
            fmt = dict(zip(keys, f[9].rsplit(":", len(keys) - 1)))
            # MEINFO=<TE>,<start>,<end>: take the name as all but the last two
            meinfo = info.get("MEINFO", "").split(",")
            te = ",".join(meinfo[:-2]) if len(meinfo) >= 3 else fmt.get("TE", "")
            end = int(meinfo[-1]) if len(meinfo) >= 3 and meinfo[-1].isdigit() else None
            pos = int(f[1])
            rows.append(
                {
                    "chrom": f[0],
                    "pos": pos,
                    "ins_len": (end if end is not None else pos) - pos,
                    "family": te,
                    "te_class": locate_label(te_class.get(te, "unknown")),
                    "genotype": fmt.get("GT", ""),
                    "support": np.nan,
                }
            )
    cols = ["chrom", "pos", "ins_len", "family", "te_class", "genotype", "support"]
    return pd.DataFrame(rows, columns=cols)


def read_samples(path):
    """
    A table with its sample, chromosome and TE name columns read verbatim:
    pandas would otherwise turn names such as NA or NULL into missing values,
    and 101 into a number that does not match "101" of another caller. An
    empty TE class becomes "unknown". Other columns are parsed as usual.
    """
    df = pd.read_csv(path, sep="\t", low_memory=False)
    names = [
        c
        for c in ("sample", "chrom", "family", "primary_family", "te_class")
        if c in df.columns
    ]
    verbatim = pd.read_csv(
        path, sep="\t", usecols=names, dtype=str, keep_default_na=False
    )
    for c in names:
        df[c] = verbatim[c]
    if "te_class" in df:
        df["te_class"] = df["te_class"].replace("", "unknown")
    return df


def read_tldr(path):
    df = read_samples(path)
    df = df[df["kept"].astype(str).str.lower() == "true"].copy()
    df["pos"] = df["start"]
    df["support"] = df["sample_reads"]
    df["te_class"] = df["te_class"].fillna("unknown").astype(str)
    return df


def pair(a, b, max_dist, match):
    """One-to-one, closest-first pairs (i, j, distance) of rows of a and b."""
    key = {"class": "te_class", "family": "family", "none": None}[match]
    cand = []
    for chrom, ag in a.groupby("chrom"):
        bg = b[b["chrom"] == chrom]
        if bg.empty:
            continue
        bpos = bg["pos"].to_numpy()
        for i, apos in zip(ag.index, ag["pos"].to_numpy()):
            d = np.abs(bpos - apos)
            for j, dist in zip(bg.index[d <= max_dist], d[d <= max_dist]):
                if key and a.at[i, key] != b.at[j, key]:
                    continue
                cand.append((int(dist), i, j))
    cand.sort()
    used_a, used_b, pairs = set(), set(), []
    for dist, i, j in cand:
        if i in used_a or j in used_b:
            continue
        used_a.add(i)
        used_b.add(j)
        pairs.append((i, j, dist))
    return pairs


def group_calls(calls, others, max_dist, match):
    """
    Groups of matched calls: dicts caller -> row index. Each LOCATE call is
    matched with each second caller. The calls left over are matched, caller
    by caller, with the groups that have no LOCATE call yet; the rest start
    groups of their own.
    """
    groups = [{"locate": i} for i in calls["locate"].index]
    for name in others:
        for i, j, _ in pair(calls["locate"], calls[name], max_dist, match):
            groups[i][name] = j
    n_locate = len(groups)
    for name in others:
        done = {g[name] for g in groups if name in g}
        left = calls[name][~calls[name].index.isin(done)]
        # groups without LOCATE and without this caller, as calls of their
        # first caller (indexed by group number)
        open_ = [k for k in range(n_locate, len(groups)) if name not in groups[k]]
        anchors = pd.DataFrame(
            [
                calls[next(iter(groups[k]))].loc[next(iter(groups[k].values()))]
                for k in open_
            ],
            index=open_,
            columns=["chrom", "pos", "te_class", "family"],
        )
        paired = pair(anchors, left, max_dist, match) if open_ else []
        for k, j, _ in paired:
            groups[k][name] = j
        done = {j for _, j, _ in paired}
        groups += [{name: j} for j in left.index if j not in done]
    return groups


def group_row(sample, condition, g, calls, callers):
    first = next(c for c in callers if c in g)
    ref = calls[first].loc[g[first]]
    row = {
        "sample": sample,
        "condition": condition,
        "callers": "+".join(c for c in callers if c in g),
        "chrom": ref["chrom"],
        "pos": int(ref["pos"]),
        "te_class": ref["te_class"],
    }
    for c in callers:
        rec = calls[c].loc[g[c]] if c in g else None
        if c != "locate":
            row[f"{c}_distance"] = (
                abs(int(rec["pos"]) - row["pos"]) if rec is not None else np.nan
            )
        for col, suffix in DETAILS[c]:
            row[f"{c}_{suffix}"] = rec[col] if rec is not None else np.nan
    return row


def call_cols(callers):
    cols = ["sample", "condition", "callers", "chrom", "pos", "te_class"]
    for c in callers:
        if c != "locate":
            cols.append(f"{c}_distance")
        cols += [f"{c}_{suffix}" for _, suffix in DETAILS[c]]
    return cols


def concordance(sample, condition, name, loc, oth, pairs, min_reads):
    """Rows of caller_concordance.tsv for LOCATE vs one second caller."""
    pl = {i: j for i, j, _ in pairs}
    loc_cls = loc["te_class"]
    oth_cls = oth["te_class"]
    pair_l = loc_cls.loc[list(pl)].to_numpy()
    pair_o = oth_cls.loc[list(pl.values())].to_numpy()
    multi = pd.to_numeric(loc["support"], errors="coerce") >= min_reads
    matched_l = loc.index.isin(list(pl))
    matched_o = oth.index.isin(list(pl.values()))
    out = []
    classes = sorted(set(loc_cls) | set(oth_cls))
    for cls in classes + ["all"]:
        if cls == "all":
            sl = np.ones(len(loc), bool)
            so = np.ones(len(oth), bool)
            n_both = int((pair_l == pair_o).sum())
            n_mismatch = int((pair_l != pair_o).sum())
        else:
            sl = (loc_cls == cls).to_numpy()
            so = (oth_cls == cls).to_numpy()
            in_l, in_o = pair_l == cls, pair_o == cls
            n_both = int((in_l & in_o).sum())
            n_mismatch = int((in_l ^ in_o).sum())
        n_loc, n_oth = int(sl.sum()), int(so.sum())
        l_matched = int((sl & matched_l).sum())
        o_matched = int((so & matched_o).sum())
        m = sl & multi.to_numpy()
        n_multi = int(m.sum())
        n_multi_both = int((m & matched_l).sum())
        out.append(
            {
                "sample": sample,
                "condition": condition,
                "caller": name,
                "te_class": cls,
                "locate": n_loc,
                "other": n_oth,
                "both": n_both,
                "class_mismatch": n_mismatch,
                "locate_only": n_loc - l_matched,
                "other_only": n_oth - o_matched,
                "frac_locate_confirmed": (
                    round(l_matched / n_loc, 4) if n_loc else np.nan
                ),
                "frac_other_confirmed": (
                    round(o_matched / n_oth, 4) if n_oth else np.nan
                ),
                "locate_multiread": n_multi,
                "locate_multiread_both": n_multi_both,
                "frac_locate_multiread_confirmed": (
                    round(n_multi_both / n_multi, 4) if n_multi else np.nan
                ),
            }
        )
    return out


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--locate", required=True, help="all_calls.tsv")
    ap.add_argument("--samples", nargs="+", required=True, help="sample:condition")
    ap.add_argument("--steller", nargs="+", default=[], help="sample:vcf")
    ap.add_argument("--tldr", help="calls.tsv of tldr_calls.py")
    ap.add_argument("--te-class", required=True)
    ap.add_argument("--max-dist", type=int, default=100)
    ap.add_argument("--match", choices=["class", "family", "none"], default="class")
    ap.add_argument("--steller-sr", type=int, default=3)
    ap.add_argument("--tldr-min-reads", type=int, default=3)
    ap.add_argument("--out-calls", required=True)
    ap.add_argument("--out-summary", required=True)
    a = ap.parse_args()

    others = (["steller"] if a.steller else []) + (["tldr"] if a.tldr else [])
    if not others:
        ap.error("give --steller and/or --tldr")
    callers = ["locate"] + others
    min_reads = {"steller": a.steller_sr + 1, "tldr": a.tldr_min_reads}

    te_class = {}
    with open(a.te_class) as fh:
        for line in fh:
            f = line.split()
            if len(f) >= 2:
                te_class[f[0]] = f[1]

    all_loc = read_samples(a.locate)
    all_loc = all_loc[all_loc["passed"].astype(str).str.lower() == "true"]
    steller_vcf = dict(t.split(":", 1) for t in a.steller)
    all_tldr = read_tldr(a.tldr) if a.tldr else None

    out, summary = [], []
    for token in a.samples:
        sample, condition = token.split(":", 1)
        loc = all_loc[all_loc["sample"] == sample][LOCATE_KEEP].copy()
        loc = loc.rename(
            columns={"primary_family": "family", "total_support": "support"}
        )
        loc["total_support"] = loc["support"]
        loc["pos"] = loc["start"]
        loc["te_class"] = loc["te_class"].fillna("unknown").astype(str)
        calls = {"locate": loc.reset_index(drop=True)}
        if "steller" in others:
            calls["steller"] = read_steller(steller_vcf[sample], te_class)
        if "tldr" in others:
            calls["tldr"] = all_tldr[all_tldr["sample"] == sample].reset_index(
                drop=True
            )

        groups = group_calls(calls, others, a.max_dist, a.match)
        out += [group_row(sample, condition, g, calls, callers) for g in groups]
        msg = [f"LOCATE PASS {len(calls['locate'])}"]
        for name in others:
            pairs = pair(calls["locate"], calls[name], a.max_dist, a.match)
            msg.append(f"{name} {len(calls[name])} (with LOCATE: {len(pairs)})")
            summary += concordance(
                sample,
                condition,
                name,
                calls["locate"],
                calls[name],
                pairs,
                min_reads[name],
            )
        print(f"{sample}: " + ", ".join(msg))

    cols = call_cols(callers)
    res = pd.DataFrame(out, columns=cols)
    res = res.sort_values(["sample", "chrom", "pos"])
    for c in cols:
        if c.endswith(INT_SUFFIXES):
            res[c] = pd.to_numeric(res[c], errors="coerce").astype("Int64")
    res.to_csv(a.out_calls, sep="\t", index=False)
    pd.DataFrame(summary, columns=SUMMARY_COLS).to_csv(
        a.out_summary, sep="\t", index=False
    )


if __name__ == "__main__":
    main()
