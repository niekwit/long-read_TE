"""
CpG methylation summaries from modkit pileups.

family table   methylated / valid CpG calls summed over all reference copies of
               each TE family (from the RepeatMasker BED), per sample; plus one
               row per TE class and a genome-wide row.
flank profiles methylation in bins around insertion sites, oriented by the TE
               strand (negative distances = 5' of the TE). For each site and
               sample, the sample is in group "with" (PASS call) or "without"
               (no call at all), so the same loci can be compared with and
               without the insertion.
diff (option)  reference TE copies differentially methylated between two
               conditions: Fisher's exact test on calls pooled per condition,
               Bonferroni-corrected.
"""

import argparse
import gzip
import sys

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import pysam
import seaborn as sns
from matplotlib.backends.backend_pdf import PdfPages
from scipy.stats import fisher_exact
from statsmodels.stats.multitest import multipletests


def read_elements(path):
    """bedtools map output: rmsk columns + n_cpg, n_valid, n_mod."""
    rows = []
    with gzip.open(path, "rt") as fh:
        for line in fh:
            c = line.rstrip("\n").split("\t")
            n_cpg, valid, mod = c[-3:]
            rows.append(
                (
                    c[0],
                    int(c[1]),
                    int(c[2]),
                    c[3],
                    int(n_cpg),
                    0 if valid == "." else int(float(valid)),
                    0 if mod == "." else int(float(mod)),
                )
            )
    return pd.DataFrame(
        rows, columns=["chrom", "start", "end", "name", "n_cpg", "valid", "mod"]
    )


def genome_wide(bed):
    valid = mod = 0
    try:
        chunks = pd.read_csv(
            bed, sep="\t", header=None, usecols=[9, 11], chunksize=2_000_000
        )
    except pd.errors.EmptyDataError:  # no CpG calls in this sample
        return 0, 0
    for chunk in chunks:
        valid += int(chunk[9].sum())
        mod += int(chunk[11].sum())
    return valid, mod


def flank_profile(bed, sites, sample, flank, binsize, min_cov):
    """Sum mod/valid calls per (te_class, group, bin) for one sample."""
    status = sites[f"status_{sample}"]
    use = sites[status.isin(["PASS", "-"])]
    tbx = pysam.TabixFile(bed)
    contigs = set(tbx.contigs)
    nbins = int(np.ceil(flank / binsize))
    acc = {}
    for r in use.itertuples(index=False):
        chrom = getattr(r, "chrom")
        if chrom not in contigs:
            continue
        start, end = int(getattr(r, "start")), int(getattr(r, "end"))
        strand = getattr(r, "strand", "+")
        group = "with" if getattr(r, f"status_{sample}") == "PASS" else "without"
        key0 = (getattr(r, "te_class"), group)
        for line in tbx.fetch(chrom, max(0, start - flank), end + flank):
            c = line.split("\t")
            valid = int(c[9])
            if valid < min_cov:
                continue
            pos = int(c[1])
            if pos < start:
                d = pos - start  # negative: left of the site on the reference
            elif pos >= end:
                d = pos - end + 1
            else:
                continue
            if strand == "-":
                d = -d
            b = int(np.floor(d / binsize)) if d < 0 else int(np.ceil(d / binsize)) - 1
            if b < -nbins or b >= nbins:
                continue
            k = key0 + (b,)
            v, m = acc.get(k, (0, 0))
            acc[k] = (v + valid, m + int(c[11]))
    rows = [
        (sample, cls, g, (b + 0.5) * binsize, v, m)
        for (cls, g, b), (v, m) in acc.items()
    ]
    return pd.DataFrame(
        rows, columns=["sample", "te_class", "group", "bin_center", "valid", "mod"]
    )


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--samples", nargs="+", required=True, help="sample:condition")
    p.add_argument("--elements", nargs="+", required=True)
    p.add_argument("--beds", nargs="+", required=True)
    p.add_argument("--te-class", required=True)
    p.add_argument("--sites", required=True)
    p.add_argument("--min-cov", type=int, default=5)
    p.add_argument("--flank", type=int, default=5000)
    p.add_argument("--bin", type=int, default=500)
    p.add_argument("--top-families", type=int, default=30)
    p.add_argument("--diff-out")
    p.add_argument("--condition-a")
    p.add_argument("--condition-b")
    p.add_argument("--diff-min-cov", type=int, default=20)
    p.add_argument("--alpha", type=float, default=0.05)
    p.add_argument("--family-out", required=True)
    p.add_argument("--flank-out", required=True)
    p.add_argument("--pdf", required=True)
    a = p.parse_args()

    samples = [s.split(":")[0] for s in a.samples]
    cond = dict(s.split(":", 1) for s in a.samples)
    te_class = dict(
        line.split()[:2] for line in open(a.te_class) if len(line.split()) >= 2
    )
    # RepeatMasker BEDs may spell names with '-' where the TE library has '_'
    # (e.g. the Dm6 bundle: HeT-A vs HeT_A), so match on a normalised name
    norm_class = {k.replace("-", "_"): v for k, v in te_class.items()}

    # ---- per family / class / genome ---------------------------------------
    fam_rows, elements = [], {}
    for s, path, bed in zip(samples, a.elements, a.beds):
        el = read_elements(path)
        el["te_class"] = (
            el["name"].str.replace("-", "_").map(norm_class).fillna("unknown")
        )
        elements[s] = el
        covered = el[el["valid"] > 0]
        for level, key in (("family", "name"), ("class", "te_class")):
            g = covered.groupby(key).agg(
                n_elements=("name", "size"),
                n_cpg=("n_cpg", "sum"),
                valid=("valid", "sum"),
                mod=("mod", "sum"),
            )
            for name, r in g.iterrows():
                fam_rows.append(
                    (
                        s,
                        cond[s],
                        level,
                        name,
                        (
                            norm_class.get(name.replace("-", "_"), "unknown")
                            if level == "family"
                            else name
                        ),
                        r.n_elements,
                        r.n_cpg,
                        r.valid,
                        r["mod"],
                    )
                )
        v, m = genome_wide(bed)
        fam_rows.append((s, cond[s], "genome", "all_CpG", "", np.nan, np.nan, v, m))
        print(
            f"{s}: genome-wide {100 * m / max(v, 1):.1f}% CpG methylation",
            file=sys.stderr,
        )
    fam = pd.DataFrame(
        fam_rows,
        columns=[
            "sample",
            "condition",
            "level",
            "name",
            "te_class",
            "n_elements",
            "n_cpg",
            "valid_calls",
            "methylated_calls",
        ],
    )
    for c in ("n_elements", "n_cpg", "valid_calls", "methylated_calls"):
        fam[c] = fam[c].astype("Int64")
    fam["methylation_pct"] = (
        100
        * fam["methylated_calls"].astype(float)
        / fam["valid_calls"].astype(float).replace(0, np.nan)
    )
    fam.to_csv(a.family_out, sep="\t", index=False, float_format="%.3f")

    # ---- flank profiles -----------------------------------------------------
    sites = pd.read_csv(a.sites, sep="\t", dtype={"chrom": str})
    # orientation: strand of the PASS call is not in sites.tsv; use '+' unless given
    if "strand" not in sites:
        sites["strand"] = "+"
    prof = pd.concat(
        (
            [
                flank_profile(bed, sites, s, a.flank, a.bin, a.min_cov)
                for s, bed in zip(samples, a.beds)
            ]
            if len(sites)
            else [
                pd.DataFrame(
                    columns=[
                        "sample",
                        "te_class",
                        "group",
                        "bin_center",
                        "valid",
                        "mod",
                    ]
                )
            ]
        ),
        ignore_index=True,
    )
    prof["methylation_pct"] = 100 * prof["mod"] / prof["valid"].replace(0, np.nan)
    prof = prof.sort_values(["sample", "te_class", "group", "bin_center"])
    prof.to_csv(a.flank_out, sep="\t", index=False, float_format="%.3f")

    # ---- differential TE copies ---------------------------------------------
    diff = None
    if a.diff_out:
        pooled = {}
        for c in (a.condition_a, a.condition_b):
            ss = [s for s in samples if cond[s] == c]
            base = elements[ss[0]][["chrom", "start", "end", "name", "te_class"]].copy()
            base["valid"] = sum(elements[s]["valid"].to_numpy() for s in ss)
            base["mod"] = sum(elements[s]["mod"].to_numpy() for s in ss)
            pooled[c] = base
        A, B = pooled[a.condition_a], pooled[a.condition_b]
        keep = (A["valid"] >= a.diff_min_cov) & (B["valid"] >= a.diff_min_cov)
        d = A.loc[keep, ["chrom", "start", "end", "name", "te_class"]].copy()
        ma, va = A.loc[keep, "mod"].to_numpy(), A.loc[keep, "valid"].to_numpy()
        mb, vb = B.loc[keep, "mod"].to_numpy(), B.loc[keep, "valid"].to_numpy()
        d[f"pct_{a.condition_a}"] = 100 * ma / va
        d[f"pct_{a.condition_b}"] = 100 * mb / vb
        d["delta_pct"] = d[f"pct_{a.condition_b}"] - d[f"pct_{a.condition_a}"]
        d["pvalue"] = [
            fisher_exact([[x, y - x], [u, w - u]])[1]
            for x, y, u, w in zip(ma, va, mb, vb)
        ]
        if len(d):
            d["padj"] = multipletests(d["pvalue"], method="bonferroni")[1]
        else:
            d["padj"] = []
        d["significant"] = d["padj"] < a.alpha
        d = d.sort_values("pvalue")
        d.to_csv(a.diff_out, sep="\t", index=False, float_format="%.4g")
        diff = d
        print(
            f"{int(d['significant'].sum())} of {len(d)} TE copies differ "
            f"({a.condition_b} vs {a.condition_a})",
            file=sys.stderr,
        )

    # ---- plots --------------------------------------------------------------
    with PdfPages(a.pdf) as pdf:
        f = fam[fam["level"] == "family"]
        if not f.empty:
            top = (
                f.groupby("name")["n_cpg"]
                .sum()
                .sort_values(ascending=False)
                .head(a.top_families)
                .index
            )
            mat = (
                f[f["name"].isin(top)]
                .pivot_table(index="name", columns="sample", values="methylation_pct")
                .reindex(index=top, columns=samples)
            )
            mat.index = [
                f"{n} ({norm_class.get(n.replace('-', '_'), '?')})" for n in mat.index
            ]
            fig, ax = plt.subplots(
                figsize=(max(5, 0.6 * len(samples) + 4), 0.3 * len(mat) + 2)
            )
            sns.heatmap(
                mat,
                annot=True,
                fmt=".0f",
                cmap="viridis",
                vmin=0,
                vmax=100,
                cbar_kws={"label": "% CpG methylation"},
                ax=ax,
            )
            ax.set_title(f"Reference TE families (top {len(mat)} by CpGs)")
            fig.tight_layout()
            pdf.savefig(fig)
            plt.close(fig)

        c = fam[fam["level"].isin(["class", "genome"])]
        if not c.empty:
            fig, ax = plt.subplots(figsize=(8, 4.5))
            sns.barplot(c, x="name", y="methylation_pct", hue="sample", ax=ax)
            ax.set_xlabel("")
            ax.set_ylabel("% CpG methylation")
            ax.set_title("Reference TE classes and genome-wide")
            ax.legend(
                frameon=False, fontsize=8, bbox_to_anchor=(1.01, 1), loc="upper left"
            )
            sns.despine(ax=ax)
            fig.tight_layout()
            pdf.savefig(fig)
            plt.close(fig)

        if not prof.empty:
            for cls, d in prof.groupby("te_class"):
                fig, ax = plt.subplots(figsize=(7, 4.5))
                sns.lineplot(
                    d,
                    x="bin_center",
                    y="methylation_pct",
                    hue="sample",
                    style="group",
                    style_order=["with", "without"],
                    marker="o",
                    ax=ax,
                )
                ax.axvline(0, color="grey", lw=0.8, ls=":")
                ax.set_xlabel("distance from insertion (bp; negative = 5' of the TE)")
                ax.set_ylabel("% CpG methylation")
                ax.set_ylim(0, 100)
                ax.set_title(f"Flanks of {cls} insertion sites")
                ax.legend(
                    frameon=False,
                    fontsize=8,
                    bbox_to_anchor=(1.01, 1),
                    loc="upper left",
                )
                sns.despine(ax=ax)
                fig.tight_layout()
                pdf.savefig(fig)
                plt.close(fig)

        if diff is not None and len(diff):
            fig, ax = plt.subplots(figsize=(6, 5))
            y = -np.log10(diff["pvalue"].clip(lower=1e-300))
            ax.scatter(
                diff["delta_pct"],
                y,
                s=4,
                alpha=0.5,
                c=np.where(diff["significant"], "tab:red", "grey"),
            )
            ax.set_xlabel(
                f"methylation difference, {a.condition_b} - {a.condition_a} (%)"
            )
            ax.set_ylabel("-log10 p")
            ax.set_title(
                f"Reference TE copies ({int(diff['significant'].sum())} significant)"
            )
            sns.despine(ax=ax)
            fig.tight_layout()
            pdf.savefig(fig)
            plt.close(fig)


if __name__ == "__main__":
    main()
