"""
Full-length reference copies of one TE subfamily, for a Methylartist composite
plot, and its consensus sequence.

A copy is full-length if its RepeatMasker alignment covers at least
min_consensus_fraction of the subfamily's consensus, as in
te_full_length_copies.py of github.com/niekwit/atac-seq. The covered consensus
positions come from the RepeatMasker .out file (genome: rmsk: build): on the +
strand its "position in repeat" columns are begin, end and (left), on the C
strand (left), end and begin, where (left) is the number of consensus bases
after the alignment. The consensus length is that of the sequence in the TE
library, which RepeatMasker was run with and Methylartist aligns the copies to;
rows that imply another length (end + left) are counted in the log.
RepeatMasker can split one element into several rows; these are not joined, so
an element counts only if one row covers enough of the consensus.

Without a .out file (a RepeatMasker BED from a bundle or genome: rmsk), there
are no consensus positions, and the fraction is the copy's length over the
consensus length instead. Methylartist composite then still requires the same
fraction of the consensus to align (its -l option).

Copies on contigs with "_" in their name are left out of the BED file, as
Methylartist composite cannot parse such names.

Outputs: BED (chrom, start, end, strand) of the full-length copies to plot, a
TSV of all copies with their length, covered consensus fraction and whether
they are full-length and plotted, and the consensus sequence (FASTA).
"""

import argparse
import sys

import pandas as pd
import pysam


def read_out(path, family):
    """Rows of one subfamily from a RepeatMasker .out file."""
    rows = []
    with open(path) as fin:
        for line in fin:
            cols = line.split()
            # skip the 3 header lines and blank lines
            if len(cols) < 15 or not cols[0].isdigit() or cols[9] != family:
                continue
            if cols[8] == "C":
                strand = "-"
                left, end, begin = cols[11], cols[12], cols[13]
            else:
                strand = "+"
                begin, end, left = cols[11], cols[12], cols[13]
            rows.append(
                {
                    "chrom": cols[4],
                    "start": int(cols[5]) - 1,
                    "end": int(cols[6]),
                    "strand": strand,
                    "rep_begin": int(begin),
                    "rep_end": int(end),
                    "rep_left": int(left.strip("()")),
                }
            )
    return pd.DataFrame(
        rows,
        columns=[
            "chrom",
            "start",
            "end",
            "strand",
            "rep_begin",
            "rep_end",
            "rep_left",
        ],
    )


def read_bed(path, family):
    """Rows of one subfamily from a RepeatMasker BED (name in column 4)."""
    df = pd.read_csv(
        path,
        sep="\t",
        header=None,
        usecols=[0, 1, 2, 3, 5],
        names=["chrom", "start", "end", "name", "strand"],
        dtype={"chrom": str, "name": str},
    )
    return df[df["name"] == family].drop(columns="name")


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--family", required=True)
    p.add_argument("--te-fasta", required=True)
    p.add_argument("--rmsk-bed", required=True)
    p.add_argument("--rmsk-out", help="RepeatMasker .out (consensus positions)")
    p.add_argument("--min-consensus-fraction", type=float, required=True)
    p.add_argument("--bed", required=True)
    p.add_argument("--tsv", required=True)
    p.add_argument("--fasta", required=True)
    a = p.parse_args()

    fam = a.family
    with pysam.FastaFile(a.te_fasta) as te:
        if fam not in te.references:
            sys.exit(f"ERROR: {fam} is not in the TE library (genome: te_fasta)")
        consensus = te.fetch(fam)
    length = len(consensus)
    with open(a.fasta, "w") as out:
        out.write(f">{fam}\n")
        for i in range(0, length, 80):
            out.write(consensus[i : i + 80] + "\n")

    if a.rmsk_out:
        df = read_out(a.rmsk_out, fam)
        df["fraction"] = (df["rep_end"] - df["rep_begin"] + 1) / length
        other = (df["rep_end"] + df["rep_left"] != length).sum()
        print(
            f"{fam}: consensus {length} bp; {other} of {len(df)} RepeatMasker rows "
            "imply another consensus length",
            file=sys.stderr,
        )
        source = "consensus positions of the RepeatMasker .out"
    else:
        df = read_bed(a.rmsk_bed, fam)
        df["fraction"] = (df["end"] - df["start"]) / length
        print(
            f"WARNING: {fam}: no RepeatMasker .out (genome: rmsk is a BED), so the "
            "fraction is copy length / consensus length; Methylartist still "
            "requires the same fraction of the consensus to align",
            file=sys.stderr,
        )
        source = "copy length / consensus length"

    df = df.sort_values(["chrom", "start"])
    df["length"] = df["end"] - df["start"]
    df["consensus_length"] = length
    df["full_length"] = df["fraction"] >= a.min_consensus_fraction
    df["plotted"] = df["full_length"] & ~df["chrom"].str.contains("_")
    cols = ["chrom", "start", "end", "strand", "length", "consensus_length"]
    cols += ["fraction", "full_length", "plotted"]
    df[cols].to_csv(a.tsv, sep="\t", index=False, float_format="%.3f")
    df.loc[df["plotted"], ["chrom", "start", "end", "strand"]].to_csv(
        a.bed, sep="\t", header=False, index=False
    )

    n_full = int(df["full_length"].sum())
    print(
        f"{fam}: {n_full} full-length copies out of {len(df)} (at least "
        f"{a.min_consensus_fraction:.0%} of the consensus, from the {source}); "
        f"{n_full - int(df['plotted'].sum())} on contigs with '_' left out",
        file=sys.stderr,
    )


if __name__ == "__main__":
    main()
