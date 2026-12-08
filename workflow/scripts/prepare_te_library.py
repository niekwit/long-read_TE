"""
Make the TE consensus FASTA and class file that LOCATE needs.

LOCATE reads the class file by line order: line i must describe sequence i of
the TE FASTA, and only the classes DNA, LTR, LINE, SINE and RETROPOSON are used.

- Sequence names are cut at the first whitespace or '#'
  (RepeatMasker/Dfam style 'L1HS#LINE/L1' becomes 'L1HS').
- With --class-file, its classes are put in FASTA order (matched by name).
- Without it, the class is taken from the '#Class/Family' part of the headers.
  Sequences of other classes (Satellite, Simple_repeat, rRNA, ...) are dropped.
"""

import argparse
import sys
from collections import Counter

TE_CLASSES = {"DNA", "LTR", "LINE", "SINE", "RETROPOSON"}
ALIASES = {"RC": "DNA", "SVA": "RETROPOSON", "RETROTRANSPOSON": "RETROPOSON"}


def read_fasta(path):
    name, header, seq = None, None, []
    with open(path) as fh:
        for line in fh:
            line = line.rstrip("\n")
            if line.startswith(">"):
                if name is not None:
                    yield name, header, "".join(seq)
                header = line[1:].strip()
                name = header.split()[0].split("#")[0]
                seq = []
            elif line:
                seq.append(line.strip())
    if name is not None:
        yield name, header, "".join(seq)


def normalise_class(raw):
    c = raw.strip().split("/")[0].upper().rstrip("?")
    return ALIASES.get(c, c)


def class_from_header(header):
    first = header.split()[0]
    if "#" not in first:
        return None
    return normalise_class(first.split("#", 1)[1])


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--fasta", required=True)
    p.add_argument("--class-file")
    p.add_argument("--out-fasta", required=True)
    p.add_argument("--out-class", required=True)
    a = p.parse_args()

    records = list(read_fasta(a.fasta))
    names = [r[0] for r in records]
    dup = [n for n, c in Counter(names).items() if c > 1]
    if dup:
        sys.exit(f"Duplicate TE names in {a.fasta}: {dup[:10]}")

    given = {}
    if a.class_file:
        with open(a.class_file) as fh:
            for line in fh:
                cols = line.split()
                if len(cols) >= 2:
                    given[cols[0].split("#")[0]] = normalise_class(cols[1])
        missing = [n for n in names if n not in given]
        if missing:
            sys.exit(
                f"{len(missing)} TE(s) of {a.fasta} are not in {a.class_file}, "
                f"e.g. {missing[:5]}"
            )

    kept, dropped = [], Counter()
    for name, header, seq in records:
        cls = given[name] if a.class_file else class_from_header(header)
        if cls is None:
            sys.exit(
                f"No class for TE '{name}': give genome: te_class, or name the "
                "sequences RepeatMasker-style (name#Class/Family)"
            )
        if cls not in TE_CLASSES:
            dropped[cls] += 1
            continue
        kept.append((name, cls, seq))

    if not kept:
        sys.exit("No TE sequences of class DNA/LTR/LINE/SINE/RETROPOSON left")

    with open(a.out_fasta, "w") as fa, open(a.out_class, "w") as fc:
        for name, cls, seq in kept:
            fa.write(f">{name}\n")
            for i in range(0, len(seq), 80):
                fa.write(seq[i : i + 80] + "\n")
            fc.write(f"{name}\t{cls}\n")

    counts = Counter(cls for _, cls, _ in kept)
    print(f"{len(kept)} TE sequences kept: {dict(counts)}", file=sys.stderr)
    if dropped:
        print(f"Dropped (not a TE class LOCATE uses): {dict(dropped)}", file=sys.stderr)


if __name__ == "__main__":
    main()
