"""
BAM slices (+- flank) of every sample around each sample-specific insertion,
for inspection in IGV: <outdir>/<site_id>_<sample>/<bam sample>.bam, plus
<outdir>/sample_specific.bed with all sites.
"""

import argparse
import os

import pandas as pd
import pysam


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--specific", required=True)
    p.add_argument("--bams", nargs="+", required=True)
    p.add_argument("--flank", type=int, default=5000)
    p.add_argument("--outdir", required=True)
    a = p.parse_args()

    os.makedirs(a.outdir, exist_ok=True)
    spec = pd.read_csv(a.specific, sep="\t", dtype={"chrom": str, "sample": str})
    bams = {os.path.basename(b)[: -len(".bam")]: pysam.AlignmentFile(b) for b in a.bams}

    with open(os.path.join(a.outdir, "sample_specific.bed"), "w") as bed:
        for r in spec.itertuples(index=False):
            name = f"{r.site_id}_{r.sample}"
            bed.write(
                f"{r.chrom}\t{r.start}\t{r.end}\t{name}|{r.primary_family}\t0\t"
                f"{r.strand if r.strand in ('+', '-') else '.'}\n"
            )
            d = os.path.join(a.outdir, name)
            os.makedirs(d, exist_ok=True)
            start = max(0, int(r.start) - a.flank)
            end = int(r.end) + a.flank
            for s, bam in bams.items():
                out = os.path.join(d, f"{s}.bam")
                with pysam.AlignmentFile(out, "wb", template=bam) as fout:
                    for read in bam.fetch(r.chrom, start, end):
                        fout.write(read)
                pysam.index(out)
    print(f"{len(spec)} sites x {len(bams)} samples written to {a.outdir}")


if __name__ == "__main__":
    main()
