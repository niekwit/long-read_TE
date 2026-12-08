"""
Define the TE insertions of one simulated dataset with the LOCATE authors'
simulator (define_population_genome.py, patched), following their
simulation_protocol.sh:

- insertion counts are spread over the chromosomes by length, as a fraction of
  the whole genome (so simulating a subset of chromosomes keeps the density);
- each chromosome gets a population genome definition (pgd), split into
  sub-populations of --sub-population haploid genomes;
- the ground truth of all chromosomes is written to --truth.

Truth columns: chrom, pos, end, ins_id, expression, strand, frequency,
tsd_start, tsd_end (positions on the reference chromosome).
"""

import argparse
import os
import subprocess
import sys

TRUTH_COLS = [
    "chrom",
    "pos",
    "end",
    "ins_id",
    "expression",
    "strand",
    "frequency",
    "tsd_start",
    "tsd_end",
]


def run(cmd, cwd=None):
    print(" ".join(cmd), file=sys.stderr, flush=True)
    subprocess.run(cmd, check=True, cwd=cwd)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--genome", required=True)
    p.add_argument("--te-fasta", required=True)
    p.add_argument("--contigs", nargs="+", required=True)
    p.add_argument("--simulator", required=True, help="patched simulation/ directory")
    p.add_argument("--outdir", required=True)
    p.add_argument("--truth", required=True)
    p.add_argument("--species", default="mouse")
    p.add_argument("--somatic-tes", default="")
    p.add_argument("--population", type=int, default=100)
    p.add_argument("--sub-population", type=int, default=5)
    p.add_argument("--germline-count", type=int, default=3000)
    p.add_argument("--avg-somatic-count", type=int, default=500)
    p.add_argument("--min-distance", type=int, default=9000)
    p.add_argument("--trunc-prob", type=float, default=0.1)
    p.add_argument("--nest-prob", type=float, default=0.1)
    p.add_argument("--divergence", type=float, default=0)
    p.add_argument("--seed", type=int, default=1)
    a = p.parse_args()

    if a.population % a.sub_population:
        sys.exit("--population must be a multiple of --sub-population")
    lengths = {}
    with open(a.genome + ".fai") as fh:
        for line in fh:
            c = line.split("\t")
            lengths[c[0]] = int(c[1])
    genome_len = sum(lengths.values())
    somatic_total = a.avg_somatic_count * a.population
    define = os.path.abspath(os.path.join(a.simulator, "define_population_genome.py"))
    te = os.path.abspath(a.te_fasta)
    n_sub = a.population // a.sub_population

    truth = []
    for i, contig in enumerate(a.contigs):
        cdir = os.path.join(a.outdir, contig)
        os.makedirs(cdir, exist_ok=True)
        frac = lengths[contig] / genome_len
        n_germ = int(a.germline_count * frac + 0.5)
        n_soma = int(somatic_total * frac + 0.5)
        print(
            f"{contig}: {n_germ} germline, {n_soma} somatic insertions", file=sys.stderr
        )
        if n_germ == 0 or n_soma == 0:
            # the simulator writes no population definition without insertions
            sys.exit(
                f"{contig} is too short to receive germline and somatic insertions "
                f"at these counts ({n_germ}, {n_soma}); remove it from contigs"
            )

        # the simulator's error model only knows upper-case bases, and UCSC
        # genomes are soft-masked
        chassis = os.path.join(cdir, "chassis.fa")
        seq = subprocess.run(
            ["samtools", "faidx", a.genome, contig],
            check=True,
            capture_output=True,
            text=True,
        ).stdout.splitlines()
        with open(chassis, "w") as fh:
            for line in seq:
                fh.write((line if line.startswith(">") else line.upper()) + "\n")
        run(["samtools", "faidx", chassis])
        cmd = [
            sys.executable,
            define,
            "--chassis",
            "chassis.fa",
            "--te-seqs",
            te,
            "--N",
            str(a.population),
            "--divergence-rate",
            str(a.divergence),
            "--germline-count",
            str(n_germ),
            "--somatic-count",
            str(n_soma),
            "--min-distance",
            str(a.min_distance),
            "--species",
            a.species,
            "--truncProb",
            str(a.trunc_prob),
            "--nestProb",
            str(a.nest_prob),
            "--mode",
            "1",
            "--seed",
            str(a.seed + i),
        ]
        if a.somatic_tes:
            cmd += ["--somatic-tes", a.somatic_tes]
        run(cmd, cwd=cdir)

        # split the population definition into sub-populations (as the authors)
        header = open(os.path.join(cdir, f"{contig}.tmp.pgd.header")).read()
        body = [
            l.rstrip("\n").split(" ")
            for l in open(os.path.join(cdir, f"{contig}.tmp.pgd.body"))
        ]
        for j in range(n_sub):
            cols = slice(1 + j * a.sub_population, 1 + (j + 1) * a.sub_population)
            with open(os.path.join(cdir, f"{contig}.{j}.pgd"), "w") as fh:
                fh.write(header)
                for row in body:
                    fh.write(" ".join([row[0]] + row[cols]) + "\n")
        os.remove(os.path.join(cdir, f"{contig}.tmp.pgd.header"))
        os.remove(os.path.join(cdir, f"{contig}.tmp.pgd.body"))

        with open(os.path.join(cdir, f"{contig}.ins.summary")) as fh:
            truth += [line for line in fh if line.strip()]

    with open(a.truth, "w") as fh:
        fh.write("\t".join(TRUTH_COLS) + "\n")
        fh.writelines(truth)
    print(f"{len(truth)} insertions defined", file=sys.stderr)


if __name__ == "__main__":
    main()
