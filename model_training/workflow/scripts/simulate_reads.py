"""
Simulate the long reads of one chromosome of one dataset, as the authors'
simulation_with_blades_*.sh: for every sub-population, build its haploid
genomes (build-population-genome.py) and sample reads from them
(generate_TGS.py). Reads of all sub-populations are written to one gzipped
FASTA; names get a "<contig>.<sub>." prefix so they are unique.
"""

import argparse
import gzip
import os
import subprocess
import sys


def run(cmd, cwd):
    print(" ".join(cmd), file=sys.stderr, flush=True)
    subprocess.run(cmd, check=True, cwd=cwd)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--contig-dir", required=True)
    p.add_argument("--contig", required=True)
    p.add_argument("--simulator", required=True)
    p.add_argument("--te-fasta", required=True)
    p.add_argument("--population", type=int, default=100)
    p.add_argument("--sub-population", type=int, default=5)
    p.add_argument("--depth", type=float, required=True)
    p.add_argument("--protocol", choices=["ont", "ccs", "clr"], required=True)
    p.add_argument("--mean-length", type=float, required=True)
    p.add_argument("--min-length", type=int, default=100)
    p.add_argument("--max-length", type=int, default=300000)
    p.add_argument("--out", required=True)
    a = p.parse_args()
    # the simulator redraws read lengths until they fit, forever if they can't
    if not 0 < a.min_length <= a.max_length:
        p.error(
            f"need 0 < --min-length <= --max-length ({a.min_length}, {a.max_length})"
        )

    cdir = a.contig_dir
    sim = os.path.abspath(a.simulator)
    te = os.path.abspath(a.te_fasta)
    with open(os.path.join(cdir, "chassis.fa.fai")) as fh:
        length = int(fh.readline().split("\t")[1])
    n_sub = a.population // a.sub_population
    # reads per sub-population, as in the authors' scripts
    n_reads = int(a.depth * length / a.mean_length / n_sub)
    print(f"{a.contig}: {n_sub} sub-populations x {n_reads} reads", file=sys.stderr)

    out = os.path.abspath(a.out)
    os.makedirs(os.path.dirname(out), exist_ok=True)
    with gzip.open(out + ".part", "wt", compresslevel=3) as fout:
        for j in range(n_sub):
            pg = f"{a.contig}.{j}.fa"
            reads = f"{a.contig}.{j}_tgs.fasta"
            run(
                [
                    sys.executable,
                    os.path.join(sim, "build-population-genome.py"),
                    "--pgd",
                    f"{a.contig}.{j}.pgd",
                    "--te-seqs",
                    te,
                    "--chassis",
                    "chassis.fa",
                    "--output",
                    pg,
                    "--ins-seq",
                    "",
                    "--sub_idx",
                    str(j),
                    "--sub_size",
                    str(a.sub_population),
                ],
                cdir,
            )
            run(
                [
                    sys.executable,
                    os.path.join(sim, "generate_TGS.py"),
                    "--pg",
                    pg,
                    "--reads",
                    str(n_reads),
                    "--fasta",
                    reads,
                    "--tgs-maxl",
                    str(a.max_length),
                    "--tgs-minl",
                    str(a.min_length),
                    "--protocol",
                    a.protocol,
                ],
                cdir,
            )
            with open(os.path.join(cdir, reads)) as fin:
                for line in fin:
                    if line.startswith(">"):
                        fout.write(f">{a.contig}.{j}.{line[1:]}")
                    else:
                        fout.write(line)
            os.remove(os.path.join(cdir, pg))
            os.remove(os.path.join(cdir, reads))
    os.replace(out + ".part", out)


if __name__ == "__main__":
    main()
