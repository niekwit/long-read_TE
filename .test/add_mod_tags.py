"""
Add made-up CpG 5mC/5hmC calls (MM/ML/MN tags, as Dorado 5mCG_5hmCG models
write them) to the reads of a SAM stream, for testing the methylation part of
the workflow. The calls are random, not biological: each CpG of a read is
5mC, 5hmC or unmodified with the given probabilities, and gets a confident
modification probability for its state.

Reads SAM (with header) on stdin and writes SAM to stdout. Only primary
records are allowed (filter with samtools view -F 0x900 first).

  --unaligned        write unaligned records (like a Dorado BAM): original read
                     orientation, no alignment fields or tags, no @SQ lines
  --level CHR=FRAC   5mC fraction for reads aligned to CHR (repeatable); the
                     other reads get --methylated
"""

import argparse
import random
import sys

COMP = str.maketrans("ACGTNacgtn", "TGCAntgcan")
DROP_TAGS = ("MM:", "ML:", "MN:", "Mm:", "Ml:")


def revcomp(seq):
    return seq.translate(COMP)[::-1]


def parse_level(text):
    chrom, _, frac = text.partition("=")
    return chrom, float(frac)


def call_cpgs(seq, rng, p_mc, p_hmc):
    """MM skip counts and ML values (5hmC first, then 5mC) of every CpG C."""
    skips, ml_h, ml_m = [], [], []
    n_c = 0  # C bases since the last CpG C
    for i, base in enumerate(seq):
        if base != "C":
            continue
        if i + 1 < len(seq) and seq[i + 1] == "G":
            skips.append(n_c)
            n_c = 0
            u = rng.random()
            if u < p_hmc:
                h, m = rng.randint(217, 250), rng.randint(0, 5)
            elif u < p_hmc + p_mc:
                h, m = rng.randint(0, 5), rng.randint(217, 250)
            else:
                h, m = rng.randint(0, 12), rng.randint(0, 12)
            ml_h.append(h)
            ml_m.append(m)
        else:
            n_c += 1
    return skips, ml_h + ml_m


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--seed", type=int, required=True)
    ap.add_argument("--methylated", type=float, required=True, help="5mC fraction")
    ap.add_argument("--hydroxy", type=float, default=0.0, help="5hmC fraction")
    ap.add_argument("--level", type=parse_level, action="append", default=[])
    ap.add_argument("--unaligned", action="store_true")
    a = ap.parse_args()
    levels = dict(a.level)
    rng = random.Random(a.seed)

    out = sys.stdout
    for line in sys.stdin:
        if line.startswith("@"):
            if a.unaligned and line.startswith("@SQ"):
                continue
            if a.unaligned and line.startswith("@HD"):
                line = "@HD\tVN:1.6\tSO:unknown\n"
            out.write(line)
            continue
        f = line.rstrip("\n").split("\t")
        flag = int(f[1])
        if flag & 0x900:
            sys.exit(f"ERROR: {f[0]} is a secondary/supplementary record")
        reverse = bool(flag & 0x10) and not flag & 0x4
        # MM/ML refer to the read as sequenced
        seq = revcomp(f[9]) if reverse else f[9]
        qual = f[10][::-1] if reverse else f[10]
        p_mc = levels.get(f[2], a.methylated)
        skips, ml = call_cpgs(seq.upper(), rng, p_mc, a.hydroxy)
        if a.unaligned:
            f = [f[0], "4", "*", "0", "0", "*", "*", "0", "0", seq, qual]
        else:
            f = f[:11] + [t for t in f[11:] if not t.startswith(DROP_TAGS)]
        if skips:
            deltas = "".join("," + str(s) for s in skips)
            f.append(f"MM:Z:C+h?{deltas};C+m?{deltas};")
            f.append("ML:B:C," + ",".join(map(str, ml)))
            f.append(f"MN:i:{len(seq)}")
        out.write("\t".join(f) + "\n")


if __name__ == "__main__":
    main()
