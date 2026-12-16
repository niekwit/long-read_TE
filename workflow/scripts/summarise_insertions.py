"""
Tables and plots of the LOCATE calls (PASS only) of all samples and of the
sample-specific insertions.
"""

import argparse

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import seaborn as sns
from matplotlib.backends.backend_pdf import PdfPages
from scipy import stats

CLASS_ORDER = ["LINE", "SINE", "LTR", "DNA", "Retroposon", "unknown"]
GT_ORDER = ["0/1", "1/1", "0/0"]


def classes(df):
    present = list(df["te_class"].dropna().unique())
    return [c for c in CLASS_ORDER if c in present] + sorted(
        c for c in present if c not in CLASS_ORDER
    )


def empty_page(pdf, title, text="no insertions"):
    fig, ax = plt.subplots(figsize=(6, 3))
    ax.axis("off")
    ax.set_title(title)
    ax.text(0.5, 0.5, text, ha="center", va="center")
    pdf.savefig(fig)
    plt.close(fig)


def stacked_bar(pdf, table, title, ylabel, order=None):
    if table.empty or table.values.sum() == 0:
        empty_page(pdf, title)
        return
    if order:
        table = table[[c for c in order if c in table.columns]]
    fig, ax = plt.subplots(figsize=(max(5, 0.6 * len(table) + 3), 4.5))
    table.plot.bar(stacked=True, ax=ax, width=0.8, colormap="tab10", edgecolor="none")
    ax.set_title(title)
    ax.set_ylabel(ylabel)
    ax.set_xlabel("")
    ax.legend(frameon=False, bbox_to_anchor=(1.01, 1), loc="upper left")
    sns.despine(ax=ax)
    fig.tight_layout()
    pdf.savefig(fig)
    plt.close(fig)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--calls", required=True)
    p.add_argument("--specific", required=True)
    p.add_argument(
        "--samples",
        nargs="+",
        required=True,
        help="sample:condition, in output order (samples without calls included)",
    )
    p.add_argument("--top-families", type=int, default=20)
    p.add_argument("--title", default="")
    p.add_argument("--out-class", required=True)
    p.add_argument("--out-family", required=True)
    p.add_argument("--out-specific", required=True)
    p.add_argument("--pdf", required=True)
    a = p.parse_args()

    # sample as str: all-digit names (1, 2, 007) would otherwise be read as
    # integers and match none of the --samples labels
    dtype = {"chrom": str, "sample": str}
    calls = pd.read_csv(a.calls, sep="\t", dtype=dtype, low_memory=False)
    spec = pd.read_csv(a.specific, sep="\t", dtype=dtype, low_memory=False)
    samples = [x.split(":", 1)[0] for x in a.samples]
    cond = dict(x.split(":", 1) for x in a.samples)
    # without any call the column is object dtype, and calls[calls["passed"]]
    # would then select columns instead of rows
    calls["passed"] = calls["passed"].astype(bool)
    ok = calls[calls["passed"]].copy()
    cls = classes(ok) if not ok.empty else []

    # tables
    by_class = (
        ok.groupby(["sample", "te_class"])
        .size()
        .unstack(fill_value=0)
        .reindex(index=samples, columns=cls, fill_value=0)
    )
    by_class["total_pass"] = by_class.sum(axis=1).astype(int)
    by_class["total_calls"] = (
        calls.groupby("sample").size().reindex(samples, fill_value=0)
    )
    gt = (
        ok.groupby(["sample", "genotype"])
        .size()
        .unstack(fill_value=0)
        .reindex(samples, fill_value=0)
    )
    by_class = by_class.join(gt.add_prefix("genotype_"))
    by_class.insert(0, "condition", [cond[s] for s in samples])
    by_class.to_csv(a.out_class, sep="\t")

    by_family = (
        ok.groupby(["primary_family", "te_class", "sample"])
        .size()
        .unstack(fill_value=0)
        .reindex(columns=samples, fill_value=0)
    )
    # the total stays out of by_family, so a sample named "total" keeps its
    # own column in the table and the heatmap
    fam_total = by_family.sum(axis=1).rename("total")
    order = fam_total.sort_values(ascending=False, kind="stable").index
    by_family, fam_total = by_family.loc[order], fam_total.loc[order]
    pd.concat([by_family, fam_total], axis=1).to_csv(a.out_family, sep="\t")

    spec_cls = classes(spec) if not spec.empty else []
    spec_tab = (
        spec.groupby(["sample", "te_class"])
        .size()
        .unstack(fill_value=0)
        .reindex(index=samples, columns=spec_cls, fill_value=0)
    )
    spec_tab["total"] = spec_tab.sum(axis=1).astype(int)
    spec_tab.insert(0, "condition", [cond[s] for s in samples])
    spec_tab.to_csv(a.out_specific, sep="\t")

    title = f"{a.title}: " if a.title else ""
    with PdfPages(a.pdf) as pdf:
        # 1. PASS insertions per sample and class
        stacked_bar(
            pdf, by_class[cls], f"{title}PASS insertions per sample", "insertions"
        )

        # 2. top families
        top = by_family.head(a.top_families)
        if top.empty:
            empty_page(pdf, "Top TE families")
        else:
            mat = top[samples]
            mat.index = [f"{f} ({c})" for f, c in mat.index]
            fig, ax = plt.subplots(
                figsize=(max(5, 0.5 * len(samples) + 4), max(4, 0.3 * len(mat) + 1.5))
            )
            sns.heatmap(mat, annot=True, fmt="d", cmap="viridis", cbar=False, ax=ax)
            ax.set_title(f"{title}top {len(mat)} TE families (PASS insertions)")
            fig.tight_layout()
            pdf.savefig(fig)
            plt.close(fig)

        # 3. allele frequency
        if ok.empty:
            empty_page(pdf, "Allele frequency")
        else:
            fig, ax = plt.subplots(figsize=(7, 4.5))
            bins = np.linspace(0, 1, 21)
            for s in samples:
                f = ok.loc[ok["sample"] == s, "frequency"].dropna()
                if len(f):
                    ax.hist(f, bins=bins, histtype="step", lw=1.5, label=s)
            ax.set_xlabel("insertion allele frequency")
            ax.set_ylabel("PASS insertions")
            ax.set_title(f"{title}allele frequency")
            ax.legend(frameon=False, fontsize=8)
            sns.despine(ax=ax)
            fig.tight_layout()
            pdf.savefig(fig)
            plt.close(fig)

        # 4. genotypes
        stacked_bar(pdf, gt, f"{title}genotypes (PASS)", "insertions", GT_ORDER)

        # 5. truncation per class
        if ok.empty:
            empty_page(pdf, "Truncation")
        else:
            tr = ok.groupby(["te_class", "truncation"]).size().unstack(fill_value=0)
            tr = tr.reindex(cls).div(tr.sum(axis=1), axis=0) * 100
            stacked_bar(
                pdf,
                tr,
                f"{title}completeness of inserted TEs (PASS, all samples)",
                "% of insertions",
            )

        # 6. TSD and insertion length
        for col, label, log in [
            ("tsd_len", "TSD length (bp)", False),
            ("insertion_len", "assembled insertion length (bp)", True),
        ]:
            d = ok[ok[col] > 0]
            if d.empty:
                empty_page(pdf, label)
                continue
            fig, ax = plt.subplots(figsize=(7, 4.5))
            sns.histplot(
                d,
                x=col,
                hue="te_class",
                hue_order=[c for c in cls if c in set(d["te_class"])],
                element="step",
                fill=False,
                log_scale=log,
                ax=ax,
                bins=40 if log else range(0, int(d[col].quantile(0.99)) + 2),
            )
            ax.set_xlabel(label)
            ax.set_title(f"{title}{label}, PASS insertions of all samples")
            sns.despine(ax=ax)
            fig.tight_layout()
            pdf.savefig(fig)
            plt.close(fig)

        # 7. sample-specific insertions
        stacked_bar(
            pdf, spec_tab[spec_cls], f"{title}sample-specific insertions", "insertions"
        )
        conds = sorted(set(cond.values()))
        if len(conds) >= 2 and not spec_tab.empty:
            d = spec_tab.reset_index()
            fig, ax = plt.subplots(figsize=(1.5 * len(conds) + 2, 4.5))
            sns.boxplot(
                d,
                x="condition",
                y="total",
                order=conds,
                color="white",
                ax=ax,
                showfliers=False,
            )
            sns.stripplot(d, x="condition", y="total", order=conds, ax=ax, size=7)
            ax.set_ylabel("sample-specific insertions per sample")
            t = f"{title}sample-specific insertions per condition"
            if len(conds) == 2:
                x, y = (d.loc[d["condition"] == c, "total"] for c in conds)
                if len(x) >= 2 and len(y) >= 2:
                    pval = stats.mannwhitneyu(x, y).pvalue
                    t += f"\nMann-Whitney U p = {pval:.3g}"
            ax.set_title(t)
            sns.despine(ax=ax)
            fig.tight_layout()
            pdf.savefig(fig)
            plt.close(fig)


if __name__ == "__main__":
    main()
