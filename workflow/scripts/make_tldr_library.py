"""
Make the TE library for TLDR.

TLDR wants FASTA headers 'Superfamily:Subfamily' (e.g. '>L1:L1HS'); it reports
the part before ':' as Family and the rest as Subfamily.

- Without --tldr-fasta, the workflow's TE library (plain names, with the class
  file in the same order) is converted: '>L1HS' of class LINE becomes
  '>LINE:L1HS'. SVA subfamilies get the superfamily 'SVA', because TLDR exempts
  that family from one filter (TEMapTooLong: VNTR expansions make SVA inserts
  longer than their consensus).
  TLDR splits each header at ':' into exactly two parts, so '%' and ':' in
  TE names are percent-encoded ('%25', '%3A'); tldr_calls.py decodes them.
- With --tldr-fasta (a library already in TLDR format, such as TLDR's own
  teref.mouse.fa), it is checked (exactly one ':' per header) and copied,
  with '%' encoded the same way.
"""

import argparse
import sys


def encode(name):
    """TE name safe for TLDR's Family:Subfamily split (see tldr_calls.decode)."""
    return name.replace("%", "%25").replace(":", "%3A")


def read_fasta(path):
    name, seq = None, []
    with open(path) as fh:
        for line in fh:
            line = line.rstrip("\n")
            if line.startswith(">"):
                if name is not None:
                    yield name, "".join(seq)
                name = line[1:].split()[0] if line[1:].split() else ""
                seq = []
            elif line.strip():
                seq.append(line.strip())
    if name is not None:
        yield name, "".join(seq)


def write(out, records):
    seen = set()
    for name, seq in records:
        if name in seen:
            sys.exit(f"duplicate TE name for TLDR: {name}")
        seen.add(name)
        out.write(f">{name}\n")
        for i in range(0, len(seq), 80):
            out.write(seq[i : i + 80] + "\n")
    return len(seen)


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--te-fasta", help="workflow TE library (plain names)")
    ap.add_argument("--te-class", help="class file of --te-fasta (name<TAB>class)")
    ap.add_argument("--tldr-fasta", help="library already in TLDR format")
    ap.add_argument("--out", required=True)
    a = ap.parse_args()

    if a.tldr_fasta:
        records = list(read_fasta(a.tldr_fasta))
        bad = [n for n, _ in records if n.count(":") != 1 or "" in n.split(":")]
        if bad:
            sys.exit(
                f"{len(bad)} header(s) of {a.tldr_fasta} are not "
                f"'Superfamily:Subfamily' (exactly one ':'), e.g. {bad[:5]}"
            )
        records = [
            (":".join(encode(x) for x in n.split(":")), seq) for n, seq in records
        ]
    else:
        if not (a.te_fasta and a.te_class):
            sys.exit("give --tldr-fasta, or --te-fasta and --te-class")
        cls = {}
        with open(a.te_class) as fh:
            for line in fh:
                f = line.split()
                if len(f) >= 2:
                    cls[f[0]] = f[1]
        records = []
        for name, seq in read_fasta(a.te_fasta):
            if name not in cls:
                sys.exit(f"TE '{name}' is not in {a.te_class}")
            sfam = "SVA" if name.upper().startswith("SVA") else cls[name].upper()
            records.append((f"{encode(sfam)}:{encode(name)}", seq))

    if not records:
        sys.exit("no TE sequences for TLDR")
    with open(a.out, "w") as out:
        n = write(out, records)
    print(f"{n} TE sequences written to {a.out}", file=sys.stderr)


if __name__ == "__main__":
    main()
