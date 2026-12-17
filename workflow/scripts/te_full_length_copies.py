"""
Full-length reference copies of a TE subfamily, or of a group of subfamilies,
for a Methylartist composite plot, and the consensus they are aligned to.

An entry is a subfamily (a name in the TE library, e.g. L1MdTf_I) or, if no
subfamily has that name, the prefix of a group of subfamilies (e.g. L1MdTf for
L1MdTf_I, L1MdTf_II and L1MdTf_III: all names that start with the entry
followed by "_"), whose copies are then plotted together, as in
te_full_length_copies.py of github.com/niekwit/atac-seq.

A copy is full-length if its RepeatMasker alignment covers at least
min_consensus_fraction of its own subfamily's consensus. The covered consensus
positions come from the RepeatMasker .out file (genome: rmsk: build): on the +
strand its "position in repeat" columns are begin, end and (left), on the C
strand (left), end and begin, where (left) is the number of consensus bases
after the alignment. The consensus length is that of the sequence in the TE
library, which RepeatMasker was run with; rows that imply another length
(end + left) are counted in the log. RepeatMasker can split one element into
several rows; these are not joined, so an element counts only if one row
covers enough of the consensus.

Without a .out file (a RepeatMasker BED from a bundle or genome: rmsk), there
are no consensus positions, and the fraction is the copy's length over the
consensus length instead.

Methylartist composite aligns all copies to one consensus. For a group, that
is the consensus of the member with the most full-length copies (the first by
name if tied); copies of the other members must then align over
min_consensus_fraction of it too (Methylartist's -l option), so copies of a
member that differs too much from it drop out there.

Copies on contigs with "_" in their name are left out of the BED file, as
Methylartist composite cannot parse such names.

Outputs: BED (chrom, start, end, strand) of the full-length copies to plot, a
TSV of all copies of the entry with their subfamily, length, covered fraction
of their consensus and whether they are full-length and plotted, and the
consensus to align to (FASTA, named after its subfamily).
"""

import argparse
import sys

import pandas as pd
import pysam

COLUMNS = ["subfamily", "chrom", "start", "end", "strand"]


def read_out(path, members):
    """Rows of the member subfamilies from a RepeatMasker .out file."""
    rows = []
    with open(path) as fin:
        for line in fin:
            cols = line.split()
            # skip the 3 header lines and blank lines
            if len(cols) < 15 or not cols[0].isdigit() or cols[9] not in members:
                continue
            if cols[8] == "C":
                strand = "-"
                left, end, begin = cols[11], cols[12], cols[13]
            else:
                strand = "+"
                begin, end, left = cols[11], cols[12], cols[13]
            rows.append(
                {
                    "subfamily": cols[9],
                    "chrom": cols[4],
                    "start": int(cols[5]) - 1,
                    "end": int(cols[6]),
                    "strand": strand,
                    "rep_begin": int(begin),
                    "rep_end": int(end),
                    "rep_left": int(left.strip("()")),
                }
            )
    return pd.DataFrame(rows, columns=COLUMNS + ["rep_begin", "rep_end", "rep_left"])


def read_bed(path, members):
    """Rows of the member subfamilies from a RepeatMasker BED (name in column 4)."""
    df = pd.read_csv(
        path,
        sep="\t",
        header=None,
        usecols=[0, 1, 2, 3, 5],
        names=["chrom", "start", "end", "subfamily", "strand"],
        dtype={"chrom": str, "subfamily": str},
    )
    return df[df["subfamily"].isin(members)][COLUMNS]


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--entry", required=True, help="subfamily or prefix")
    p.add_argument("--te-fasta", required=True)
    p.add_argument("--rmsk-bed", required=True)
    p.add_argument("--rmsk-out", help="RepeatMasker .out (consensus positions)")
    p.add_argument("--min-consensus-fraction", type=float, required=True)
    p.add_argument("--bed", required=True)
    p.add_argument("--tsv", required=True)
    p.add_argument("--fasta", required=True)
    a = p.parse_args()

    entry = a.entry
    te = pysam.FastaFile(a.te_fasta)
    names = set(te.references)
    if entry in names:
        members = [entry]
    else:
        members = sorted(n for n in names if n.startswith(f"{entry}_"))
    if not members:
        sys.exit(
            f"ERROR: {entry} is not in the TE library (genome: te_fasta), and no "
            f"subfamily there is named {entry}_*"
        )
    if members != [entry]:
        print(
            f"{entry}: {len(members)} subfamilies: {', '.join(members)}",
            file=sys.stderr,
        )
    lengths = {m: te.get_reference_length(m) for m in members}

    if a.rmsk_out:
        df = read_out(a.rmsk_out, set(members))
        df["consensus_length"] = df["subfamily"].map(lengths)
        df["fraction"] = (df["rep_end"] - df["rep_begin"] + 1) / df["consensus_length"]
        for m in members:
            rows = df["subfamily"] == m
            other = (
                df.loc[rows, "rep_end"] + df.loc[rows, "rep_left"] != lengths[m]
            ).sum()
            print(
                f"{m}: consensus {lengths[m]} bp; {other} of {rows.sum()} "
                "RepeatMasker rows imply another consensus length",
                file=sys.stderr,
            )
        source = "consensus positions of the RepeatMasker .out"
    else:
        df = read_bed(a.rmsk_bed, set(members))
        df["consensus_length"] = df["subfamily"].map(lengths)
        df["fraction"] = (df["end"] - df["start"]) / df["consensus_length"]
        print(
            f"WARNING: {entry}: no RepeatMasker .out (genome: rmsk is a BED), so "
            "the fraction is copy length / consensus length; Methylartist still "
            "requires the same fraction of the consensus to align",
            file=sys.stderr,
        )
        source = "copy length / consensus length"

    df = df.sort_values(["chrom", "start"])
    df["length"] = df["end"] - df["start"]
    df["full_length"] = df["fraction"] >= a.min_consensus_fraction
    df["plotted"] = df["full_length"] & ~df["chrom"].str.contains("_")
    cols = COLUMNS + ["length", "consensus_length", "fraction", "full_length"]
    cols += ["plotted"]
    df[cols].to_csv(a.tsv, sep="\t", index=False, float_format="%.3f")
    df.loc[df["plotted"], ["chrom", "start", "end", "strand"]].to_csv(
        a.bed, sep="\t", header=False, index=False
    )

    for m in members:
        rows = df["subfamily"] == m
        n_full = int(df.loc[rows, "full_length"].sum())
        print(
            f"{m}: {n_full} full-length copies out of {rows.sum()} (at least "
            f"{a.min_consensus_fraction:.0%} of the consensus, from the {source}); "
            f"{n_full - int(df.loc[rows, 'plotted'].sum())} on contigs with '_' "
            "left out",
            file=sys.stderr,
        )

    # the consensus Methylartist aligns all copies to: the member with the most
    # plotted copies (the first by name if tied)
    plotted = df[df["plotted"]].groupby("subfamily").size()
    counts = {m: int(plotted.get(m, 0)) for m in members}
    ref = max(members, key=lambda m: (counts[m], -members.index(m)))
    if len(members) > 1:
        print(
            f"{entry}: copies aligned to the consensus of {ref}; copies of the "
            "other subfamilies that do not align over "
            f"{a.min_consensus_fraction:.0%} of it are left out by Methylartist",
            file=sys.stderr,
        )
    consensus = te.fetch(ref)
    te.close()
    with open(a.fasta, "w") as out:
        out.write(f">{ref}\n")
        for i in range(0, len(consensus), 80):
            out.write(consensus[i : i + 80] + "\n")


if __name__ == "__main__":
    main()
