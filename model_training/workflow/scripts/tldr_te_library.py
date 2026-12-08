"""
Turn a TLDR TE reference (headers like ">L1:L1MdA_I", ">SINE:B1") into a TE
library with RepeatMasker-style headers (">L1MdA_I#LINE/L1"), which the main
workflow's genome: te_fasta reads (class from the header).

Usage: python tldr_te_library.py teref.mouse.fa > mouse_te_library.fa

TLDR prefixes are mapped to LOCATE's classes (DNA, LTR, LINE, SINE,
RETROPOSON); a header without a known prefix stops the script, so nothing is
silently classed wrong.
"""

import sys

PREFIX_CLASS = {
    "L1": "LINE/L1",
    "LINE": "LINE",
    "ALU": "SINE/Alu",
    "SINE": "SINE",
    "SVA": "RETROPOSON/SVA",
    "LTR": "LTR",
    "ERV": "LTR/ERV",
    "HERV": "LTR/ERV",
    "HERVK": "LTR/ERVK",
    "IAP": "LTR/ERVK",
    "DNA": "DNA",
}


def main(path):
    with open(path) as fh:
        for line in fh:
            if line.startswith(">"):
                header = line[1:].strip().split()[0]
                if ":" not in header:
                    sys.exit(f"no TLDR class prefix in header: {header}")
                prefix, name = header.split(":", 1)
                cls = PREFIX_CLASS.get(prefix.upper())
                if cls is None:
                    sys.exit(
                        f"unknown TLDR prefix '{prefix}' in {header}; add it to PREFIX_CLASS"
                    )
                sys.stdout.write(f">{name}#{cls}\n")
            else:
                sys.stdout.write(line)


if __name__ == "__main__":
    main(sys.argv[1])
