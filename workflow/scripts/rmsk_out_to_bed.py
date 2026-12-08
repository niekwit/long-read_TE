"""RepeatMasker .out -> BED6 (name = repeat name, as in the TE library)."""

import sys


def main(src, dst):
    n = 0
    with open(src) as fin, open(dst, "w") as fout:
        for line in fin:
            cols = line.split()
            # skip the 3 header lines and blank lines
            if len(cols) < 15 or not cols[0].isdigit():
                continue
            chrom, start, end = cols[4], int(cols[5]) - 1, int(cols[6])
            strand = "-" if cols[8] == "C" else "+"
            fout.write(f"{chrom}\t{start}\t{end}\t{cols[9]}\t0\t{strand}\n")
            n += 1
    print(f"{n} repeats written to {dst}", file=sys.stderr)


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2])
