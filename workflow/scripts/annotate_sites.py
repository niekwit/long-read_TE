"""
Genomic context of each insertion site from a GTF (transcript + exon records):
promoter (TSS -upstream/+downstream, strand-aware) > exon > intron > intergenic.
Also lists the overlapping genes and, for intergenic sites, the nearest gene.
"""

import argparse
import bisect
import re
from collections import defaultdict

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import pandas as pd
import seaborn as sns
from intervaltree import IntervalTree
from matplotlib.backends.backend_pdf import PdfPages

CONTEXTS = ["promoter", "exon", "intron", "intergenic"]
ATTR = re.compile(r'(\S+) "([^"]*)"')


def read_gtf(path, up, down):
    trees = {k: defaultdict(IntervalTree) for k in ("promoter", "exon", "transcript")}
    with open(path) as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            c = line.rstrip("\n").split("\t")
            if len(c) < 9 or c[2] not in ("transcript", "exon"):
                continue
            chrom, start, end, strand = c[0], int(c[3]) - 1, int(c[4]), c[6]
            attrs = dict(ATTR.findall(c[8]))
            gene = attrs.get("gene_name") or attrs.get("gene_id", ".")
            if c[2] == "exon":
                trees["exon"][chrom].addi(start, end, gene)
                continue
            trees["transcript"][chrom].addi(start, end, gene)
            if strand == "-":
                ps, pe = end - down, end + up
            else:
                ps, pe = start - up, start + down
            trees["promoter"][chrom].addi(max(0, ps), max(pe, ps + 1), gene)
    # transcripts sorted by start and by end, for exact nearest-gene lookups
    bodies = {}
    for chrom, t in trees["transcript"].items():
        by_start = sorted((i.begin, i.end, i.data) for i in t)
        by_end = sorted((i.end, i.begin, i.data) for i in t)
        bodies[chrom] = (
            t,
            [x[0] for x in by_start],
            by_start,
            [x[0] for x in by_end],
            by_end,
        )
    return trees, bodies


def nearest(bodies, chrom, start, end):
    """Nearest transcript to [start, end): an overlapping one (distance 0),
    else the closer of the last one ending before and the first starting after."""
    if chrom not in bodies:
        return ".", -1
    tree, starts, by_start, ends, by_end = bodies[chrom]
    hits = tree.overlap(start, end)
    if hits:
        return sorted(h.data for h in hits)[0], 0
    best = (".", -1)
    i = bisect.bisect_right(ends, start) - 1  # largest end <= start
    if i >= 0:
        e, _, g = by_end[i]
        best = (g, start - e)
    j = bisect.bisect_left(starts, end)  # smallest start >= end
    if j < len(by_start):
        s, _, g = by_start[j]
        if best[1] < 0 or s - end < best[1]:
            best = (g, s - end)
    return best


def annotate(sites, trees, bodies):
    ctx, genes, near, dist = [], [], [], []
    for chrom, start, end in sites[["chrom", "start", "end"]].itertuples(index=False):
        s, e = int(start), max(int(end), int(start) + 1)
        found = None
        names = set()
        for k in ("promoter", "exon", "transcript"):
            hits = trees[k][chrom].overlap(s, e) if chrom in trees[k] else set()
            if hits and found is None:
                found = "intron" if k == "transcript" else k
            names |= {h.data for h in hits}
        ctx.append(found or "intergenic")
        genes.append(",".join(sorted(names)) if names else ".")
        g, d = nearest(bodies, chrom, s, e)
        near.append(g)
        dist.append(d)
    sites = sites.copy()
    sites.insert(sites.columns.get_loc("end") + 1, "context", ctx)
    sites.insert(sites.columns.get_loc("context") + 1, "genes", genes)
    sites.insert(sites.columns.get_loc("genes") + 1, "nearest_gene", near)
    sites.insert(
        sites.columns.get_loc("nearest_gene") + 1, "nearest_gene_distance", dist
    )
    return sites


def plot(sites, pdf_path):
    with PdfPages(pdf_path) as pdf:
        groups = {
            "all sites": sites,
            "sample-specific": sites[sites["specific_sample"].fillna("") != ""],
        }
        rows = []
        for name, d in groups.items():
            for (cls, c), n in d.groupby(["te_class", "context"]).size().items():
                rows.append((name, cls, c, n))
            for c, n in d.groupby("context").size().items():
                rows.append((name, "all classes", c, n))
        df = pd.DataFrame(rows, columns=["group", "te_class", "context", "n"])
        fig, ax = plt.subplots(figsize=(8, 5))
        if df.empty:
            ax.axis("off")
            ax.text(0.5, 0.5, "no insertion sites", ha="center")
        else:
            tab = df.pivot_table(
                index=["group", "te_class"], columns="context", values="n", fill_value=0
            ).reindex(columns=CONTEXTS, fill_value=0)
            n = tab.sum(axis=1)
            pct = tab.div(n, axis=0) * 100
            pct.index = [f"{g} | {c} (n={int(k)})" for (g, c), k in zip(pct.index, n)]
            pct.plot.barh(stacked=True, ax=ax, colormap="Set2", width=0.8)
            ax.invert_yaxis()
            ax.set_xlabel("% of insertion sites")
            ax.legend(frameon=False, bbox_to_anchor=(1.01, 1), loc="upper left")
            sns.despine(ax=ax)
        ax.set_title("Genomic context of insertion sites")
        fig.tight_layout()
        pdf.savefig(fig)
        plt.close(fig)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--sites", required=True)
    p.add_argument("--gtf", required=True)
    p.add_argument("--upstream", type=int, default=1000)
    p.add_argument("--downstream", type=int, default=500)
    p.add_argument("--out", required=True)
    p.add_argument("--pdf", required=True)
    a = p.parse_args()

    sites = pd.read_csv(a.sites, sep="\t", dtype={"chrom": str})
    trees, bodies = read_gtf(a.gtf, a.upstream, a.downstream)
    gtf_chroms = set(trees["transcript"])
    missing = set(sites["chrom"]) - gtf_chroms
    if len(sites) and len(missing) == len(set(sites["chrom"])):
        raise SystemExit(
            f"No site chromosome is in the GTF (sites: {sorted(missing)[:5]}, "
            f"GTF: {sorted(gtf_chroms)[:5]}): do the chromosome names match?"
        )
    sites = annotate(sites, trees, bodies)
    sites.to_csv(a.out, sep="\t", index=False)
    plot(sites, a.pdf)


if __name__ == "__main__":
    main()
