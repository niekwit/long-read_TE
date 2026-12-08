"""
Match the LOCATE and sTELLeR calls of each sample.

Per sample and chromosome, LOCATE PASS calls and sTELLeR calls are paired one
to one, closest first, if they are at most --max-dist bp apart and (with
--match) of the same TE class or family. sTELLeR reports the TE consensus
name; its class is looked up in the TE class file.

caller_consensus.tsv
    one row per call or matched pair: callers = both / locate / steller,
    with the details of each caller.
caller_concordance.tsv
    per sample and TE class: calls of each caller (each counted under its own
    TE class), matched pairs of that class (both) and matched pairs where the
    callers disagree on the class (class_mismatch; only with --match none or
    family), unmatched calls, and the fraction of each caller's calls that
    were matched. sTELLeR needs more than --steller-sr TE-matching reads, so
    LOCATE's single- or few-read (low-frequency) calls cannot be confirmed by
    it; the locate_multiread columns count only LOCATE calls with more support
    than that.
"""

import argparse

import numpy as np
import pandas as pd

LOCATE_KEEP = [
    "condition",
    "chrom",
    "start",
    "end",
    "primary_family",
    "te_class",
    "strand",
    "frequency",
    "genotype",
    "total_support",
]

CALL_COLS = [
    "sample",
    "condition",
    "callers",
    "chrom",
    "pos",
    "te_class",
    "distance",
    "locate_family",
    "locate_strand",
    "locate_frequency",
    "locate_genotype",
    "locate_support",
    "steller_pos",
    "steller_ins_len",
    "steller_family",
    "steller_class",
    "steller_genotype",
]
SUMMARY_COLS = [
    "sample",
    "condition",
    "te_class",
    "locate",
    "steller",
    "both",
    "class_mismatch",
    "locate_only",
    "steller_only",
    "frac_locate_confirmed",
    "frac_steller_confirmed",
    "locate_multiread",
    "locate_multiread_both",
    "frac_locate_multiread_confirmed",
]

# LOCATE reads the classes from the class file in upper case but writes
# RETROPOSON as "Retroposon" (FileIO.pyx); label sTELLeR calls the same way so
# that classes compare equal
LOCATE_CLASS_LABEL = {"RETROPOSON": "Retroposon"}


def locate_label(cls):
    return LOCATE_CLASS_LABEL.get(str(cls).upper(), cls)


def read_steller(sample, path, te_class):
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
            rows.append(
                {
                    "sample": sample,
                    "chrom": f[0],
                    "pos": int(f[1]),
                    "end": end if end is not None else int(f[1]),
                    "family": te,
                    "te_class": locate_label(te_class.get(te, "unknown")),
                    "haplotag": fmt.get("HT", ""),
                    "genotype": fmt.get("GT", ""),
                }
            )
    return pd.DataFrame(
        rows,
        columns=[
            "sample",
            "chrom",
            "pos",
            "end",
            "family",
            "te_class",
            "haplotag",
            "genotype",
        ],
    )


def pair(loc, ste, max_dist, match):
    """One-to-one, closest-first pairs of row indices (loc, ste)."""
    key = {"class": "te_class", "family": "family", "none": None}[match]
    cand = []
    for chrom, lg in loc.groupby("chrom"):
        sg = ste[ste["chrom"] == chrom]
        if sg.empty:
            continue
        spos = sg["pos"].to_numpy()
        for i, lpos in zip(lg.index, lg["start"].to_numpy()):
            d = np.abs(spos - lpos)
            for j, dist in zip(sg.index[d <= max_dist], d[d <= max_dist]):
                if key and loc.at[i, key] != ste.at[j, key]:
                    continue
                cand.append((int(dist), i, j))
    cand.sort()
    used_l, used_s, pairs = set(), set(), []
    for dist, i, j in cand:
        if i in used_l or j in used_s:
            continue
        used_l.add(i)
        used_s.add(j)
        pairs.append((i, j, dist))
    return pairs


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--locate", required=True, help="all_calls.tsv")
    ap.add_argument("--steller", nargs="+", required=True, help="sample:condition:vcf")
    ap.add_argument("--te-class", required=True)
    ap.add_argument("--max-dist", type=int, default=100)
    ap.add_argument("--match", choices=["class", "family", "none"], default="class")
    ap.add_argument("--steller-sr", type=int, default=3)
    ap.add_argument("--out-calls", required=True)
    ap.add_argument("--out-summary", required=True)
    a = ap.parse_args()

    te_class = {}
    with open(a.te_class) as fh:
        for line in fh:
            f = line.split()
            if len(f) >= 2:
                te_class[f[0]] = f[1]

    # sample names like "101" must stay strings to match the command line
    calls = pd.read_csv(a.locate, sep="\t", dtype={"chrom": str, "sample": str})
    calls = calls[calls["passed"].astype(str).str.lower() == "true"]

    out, summary = [], []
    for token in a.steller:
        sample, condition, path = token.split(":", 2)
        loc = calls[calls["sample"] == sample][LOCATE_KEEP].copy()
        loc = loc.rename(columns={"primary_family": "family"}).reset_index(drop=True)
        loc["te_class"] = loc["te_class"].fillna("unknown").astype(str)
        ste = read_steller(sample, path, te_class)
        pairs = pair(loc, ste, a.max_dist, a.match)
        paired_l = {i for i, _, _ in pairs}
        paired_s = {j for _, j, _ in pairs}
        print(
            f"{sample}: LOCATE PASS {len(loc)}, sTELLeR {len(ste)}, both {len(pairs)}"
        )

        def row(callers, i=None, j=None, dist=None):
            L = loc.loc[i] if i is not None else None
            S = ste.loc[j] if j is not None else None
            ref = L if L is not None else S
            return {
                "sample": sample,
                "condition": condition,
                "callers": callers,
                "chrom": ref["chrom"],
                "pos": int(L["start"]) if L is not None else int(S["pos"]),
                "te_class": ref["te_class"],
                "distance": dist,
                "locate_family": L["family"] if L is not None else "",
                "locate_strand": L["strand"] if L is not None else "",
                "locate_frequency": L["frequency"] if L is not None else np.nan,
                "locate_genotype": L["genotype"] if L is not None else "",
                "locate_support": L["total_support"] if L is not None else np.nan,
                "steller_pos": int(S["pos"]) if S is not None else np.nan,
                "steller_ins_len": (
                    int(S["end"]) - int(S["pos"]) if S is not None else np.nan
                ),
                "steller_family": S["family"] if S is not None else "",
                "steller_class": S["te_class"] if S is not None else "",
                "steller_genotype": S["genotype"] if S is not None else "",
            }

        rows = [row("both", i, j, d) for i, j, d in pairs]
        rows += [row("locate", i=i) for i in loc.index if i not in paired_l]
        rows += [row("steller", j=j) for j in ste.index if j not in paired_s]
        df = pd.DataFrame(rows)
        out.append(df)

        if df.empty:  # still report the sample, with zero counts
            df = pd.DataFrame(columns=CALL_COLS)
        loc["_both"] = loc.index.isin(paired_l)
        loc["_multi"] = (
            pd.to_numeric(loc["total_support"], errors="coerce") > a.steller_sr
        )
        # each caller's calls are counted under its own TE class; with
        # --match none a pair can have different classes (class_mismatch)
        lrows = df[df["callers"].isin(["both", "locate"])]
        srows = df[df["callers"].isin(["both", "steller"])]
        pairs_df = df[df["callers"] == "both"]
        same = pairs_df["te_class"] == pairs_df["steller_class"]
        classes = sorted(set(lrows["te_class"]) | set(srows["steller_class"]))
        for cls in classes + ["all"]:
            if cls == "all":
                L, S, lsel = lrows, srows, loc
                n_both = int(same.sum())
                n_mismatch = int((~same).sum())
            else:
                L = lrows[lrows["te_class"] == cls]
                S = srows[srows["steller_class"] == cls]
                lsel = loc[loc["te_class"] == cls]
                in_l = pairs_df["te_class"] == cls
                in_s = pairs_df["steller_class"] == cls
                n_both = int((in_l & in_s).sum())
                n_mismatch = int((in_l ^ in_s).sum())
            n_loc, n_ste = len(L), len(S)
            l_matched = int((L["callers"] == "both").sum())
            s_matched = int((S["callers"] == "both").sum())
            multi = lsel[lsel["_multi"]]
            summary.append(
                {
                    "sample": sample,
                    "condition": condition,
                    "te_class": cls,
                    "locate": n_loc,
                    "steller": n_ste,
                    "both": n_both,
                    "class_mismatch": n_mismatch,
                    "locate_only": n_loc - l_matched,
                    "steller_only": n_ste - s_matched,
                    "frac_locate_confirmed": (
                        round(l_matched / n_loc, 4) if n_loc else np.nan
                    ),
                    "frac_steller_confirmed": (
                        round(s_matched / n_ste, 4) if n_ste else np.nan
                    ),
                    "locate_multiread": len(multi),
                    "locate_multiread_both": int(multi["_both"].sum()),
                    "frac_locate_multiread_confirmed": (
                        round(multi["_both"].mean(), 4) if len(multi) else np.nan
                    ),
                }
            )

    out = [d for d in out if not d.empty]
    res = pd.concat(out, ignore_index=True) if out else pd.DataFrame(columns=CALL_COLS)
    res = res.sort_values(["sample", "chrom", "pos"])
    for c in ("distance", "locate_support", "steller_pos", "steller_ins_len"):
        res[c] = pd.to_numeric(res[c], errors="coerce").astype("Int64")
    res[CALL_COLS].to_csv(a.out_calls, sep="\t", index=False)
    pd.DataFrame(summary, columns=SUMMARY_COLS).to_csv(
        a.out_summary, sep="\t", index=False
    )


if __name__ == "__main__":
    main()
