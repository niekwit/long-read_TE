"""
Composite mCpG profiles of TE subfamilies laid out as in Gerdes et al. 2022
Fig. 4b: one column per subfamily, one panel per group (condition or sample),
with the profiles of single full-length copies as thin lines and their mean as
a thick line, all in the group's colour.

Input per subfamily: the per-copy profiles of methylartist composite
(--output_table with --meanplot_cutoff 1, so that no position is left out):
for each copy (chrom, start, end, strand) of each sample (its BAM, named after
the group), the smoothed mCpG fraction at each position of the consensus. As
in methylartist composite, the mean at a position is taken over the copies
with a value there, and only at positions where at least the cutoff number of
copies have one; cutoff 0 = Methylartist's default, the median number of
positions per copy. Up to max_elements copies, chosen at random, are drawn.
"""

import argparse
import gzip
import os

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

COPY = ["chrom", "start", "end", "strand"]


def read_consensus(path):
    """Name and length of the consensus the copies were aligned to."""
    with open(path) as f:
        lines = f.read().split("\n")
    return lines[0][1:].split()[0], sum(len(x.strip()) for x in lines[1:])


def read_profiles(path):
    with gzip.open(path, "rt") as f:
        df = pd.read_csv(f, sep="\t", dtype={"chrom": str, "sample": str})
    # the sample is the BAM methylartist read: <group>.bam
    df["group"] = df["sample"].map(lambda s: os.path.basename(s).removesuffix(".bam"))
    return df


def mean_profile(df, cutoff):
    """Mean over copies per position, at positions with >= cutoff copies."""
    per_copy = df.groupby(COPY).size()
    if cutoff <= 0:
        cutoff = int(np.median(per_copy))
    by_pos = df.groupby("coord")["meth"].agg(["mean", "size"])
    return by_pos[by_pos["size"] >= cutoff]["mean"], cutoff


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--families", nargs="+", required=True)
    p.add_argument("--profiles", nargs="+", required=True, help="one per family")
    p.add_argument("--consensus", nargs="+", required=True, help="one per family")
    p.add_argument("--copies", nargs="+", required=True, help="one per family")
    p.add_argument("--groups", nargs="+", required=True, help="in panel order")
    p.add_argument("--max-elements", type=int, default=100)
    p.add_argument("--meanplot-cutoff", type=int, default=0)
    p.add_argument("--seed", type=int, default=1)
    p.add_argument("--out", required=True)
    a = p.parse_args()

    rng = np.random.default_rng(a.seed)
    colours = plt.get_cmap("tab10").colors
    nrow, ncol = len(a.groups), len(a.families)
    fig, axes = plt.subplots(
        nrow,
        ncol,
        figsize=(3.6 * ncol + 0.6, 1.9 * nrow + 0.8),
        sharey=True,
        squeeze=False,
    )

    entries = zip(a.families, a.profiles, a.consensus, a.copies)
    for j, (fam, prof, cons, cop) in enumerate(entries):
        ref, length = read_consensus(cons)
        df = read_profiles(prof)
        # copies per subfamily that made it into the profiles (for a group of
        # subfamilies, copies that do not align to the consensus drop out)
        # explicit bool: a header-only table would otherwise give an object
        # column, which selects columns instead of rows
        copies = pd.read_csv(cop, sep="\t", dtype={"chrom": str, "plotted": bool})
        copies = copies[copies["plotted"]]
        used = df[COPY].drop_duplicates().merge(copies, on=COPY)
        for sub, n in copies.groupby("subfamily").size().items():
            n_used = int((used["subfamily"] == sub).sum())
            print(f"{fam}: {sub}: {n_used} of {n} full-length copies profiled")
        for i, group in enumerate(a.groups):
            ax = axes[i, j]
            colour = colours[i % len(colours)]
            g = df[df["group"] == group]
            copies = g.groupby(COPY)
            n = copies.ngroups
            if n:
                keys = list(copies.groups)
                pick = rng.choice(len(keys), size=min(n, a.max_elements), replace=False)
                for k in pick:
                    c = copies.get_group(keys[k]).sort_values("coord")
                    ax.plot(c["coord"], c["meth"], color=colour, lw=0.6, alpha=0.3)
                mean, cutoff = mean_profile(g, a.meanplot_cutoff)
                ax.plot(mean.index, mean.values, color=colour, lw=2.2)
                note = f"n = {n}" + (f" (plotted {len(pick)})" if len(pick) < n else "")
                print(
                    f"{fam} {group}: {n} copies, mean at {len(mean)} positions "
                    f"(>= {cutoff} copies)"
                )
            else:
                note = "no copies with enough calls"
                print(f"{fam} {group}: no copies with enough calls")
            ax.text(0.98, 0.04, note, transform=ax.transAxes, ha="right", fontsize=8)
            ax.set_xlim(0, length)
            ax.set_ylim(-0.03, 1.03)
            ax.set_yticks([0, 0.25, 0.5, 0.75, 1])
            for side in ("top", "right"):
                ax.spines[side].set_visible(False)
            if j == 0:
                ax.set_ylabel(group)
            if i == 0:
                title = fam if ref == fam else f"{fam}\n(aligned to {ref})"
                ax.set_title(title, fontsize=10)
            if i == nrow - 1:
                ax.set_xlabel("Position in consensus (bp)")
            else:
                ax.tick_params(labelbottom=False)
    fig.supylabel("mCpG fraction", fontsize=10)
    fig.tight_layout()
    fig.savefig(a.out)


if __name__ == "__main__":
    main()
