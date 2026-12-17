"""
Split TLDR's joint table into one row per call and sample.

TLDR calls all BAMs together. Its SampleReads column ('A|3,B|1') counts the
supporting reads of each BAM (named after the BAM file, i.e. the sample), and
EmptyReads the reads that span the site without the insertion. A call is
listed for every sample with at least one supporting read.

The TE class comes from the workflow's class file (by Subfamily), else from
TLDR's Family (the library's superfamily prefix, e.g. L1, ALU, SINE, LTR).

kept: whether the call is used for the comparison with LOCATE, by --keep:
  pass        TLDR's Filter is PASS
  gerdes2022  the call filters of Gerdes et al. 2022 (Nat Commun 13:7470,
              Methods): Family not NA, Remappable, UnmapCover >= 0.5,
              LengthIns >= 100, EndTE - StartTE >= 100, Strand not None,
              SpanReads >= 1. (Their truncation filters and de novo rule are
              not applied here.)
"""

import argparse
import sys

import pandas as pd

# TLDR superfamily prefix -> TE class (as in LOCATE's class file)
PREFIX_CLASS = {
    "L1": "LINE",
    "LINE": "LINE",
    "ALU": "SINE",
    "SINE": "SINE",
    "SVA": "RETROPOSON",
    "RETROPOSON": "RETROPOSON",
    "LTR": "LTR",
    "ERV": "LTR",
    "HERV": "LTR",
    "HERVK": "LTR",
    "IAP": "LTR",
    "DNA": "DNA",
}
# LOCATE writes RETROPOSON as "Retroposon"; label TLDR calls the same way
LOCATE_CLASS_LABEL = {"RETROPOSON": "Retroposon"}

COLS = [
    "sample",
    "condition",
    "uuid",
    "chrom",
    "start",
    "end",
    "strand",
    "family",
    "tldr_family",
    "te_class",
    "start_te",
    "end_te",
    "length_ins",
    "unmap_cover",
    "te_match",
    "median_mapq",
    "sample_reads",
    "sample_empty_reads",
    "used_reads",
    "span_reads",
    "num_samples",
    "remappable",
    "nonref",
    "tsd",
    "filter",
    "kept",
]


def parse_counts(value):
    """'A|3,B|1' -> {'A': 3, 'B': 1}; 'NA' or '' -> {}."""
    out = {}
    value = str(value)
    if value in ("", "NA", "nan"):
        return out
    for item in value.split(","):
        if "|" not in item:
            continue
        name, n = item.rsplit("|", 1)
        out[name] = out.get(name, 0) + int(n)
    return out


def decode(name):
    """Undo make_tldr_library.encode: '%3A' -> ':', '%25' -> '%'."""
    return str(name).replace("%3A", ":").replace("%25", "%")


def te_class(subfam, fam, classes):
    cls = classes.get(subfam) or PREFIX_CLASS.get(str(fam).upper(), "unknown")
    return LOCATE_CLASS_LABEL.get(cls.upper(), cls)


def keep_mask(df, mode):
    if mode == "pass":
        return df["Filter"] == "PASS"
    num = {
        c: pd.to_numeric(df[c], errors="coerce")
        for c in ("UnmapCover", "LengthIns", "StartTE", "EndTE", "SpanReads")
    }
    # comparisons with NaN (TLDR's "NA") are False, so such calls are dropped
    return (
        (df["Family"] != "NA")
        & (df["Remappable"].str.upper() == "TRUE")
        & (num["UnmapCover"] >= 0.5)
        & (num["LengthIns"] >= 100)
        & ((num["EndTE"] - num["StartTE"]) >= 100)
        & (df["Strand"] != "None")
        & (num["SpanReads"] >= 1)
    )


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--table", required=True, help="TLDR .table.txt")
    ap.add_argument("--samples", nargs="+", required=True, help="sample:condition")
    ap.add_argument("--te-class", required=True)
    ap.add_argument("--keep", choices=["pass", "gerdes2022"], default="pass")
    ap.add_argument("--out", required=True)
    a = ap.parse_args()

    classes = {}
    with open(a.te_class) as fh:
        for line in fh:
            f = line.split()
            if len(f) >= 2:
                classes[f[0]] = f[1]
    condition = dict(t.split(":", 1) for t in a.samples)

    # keep_default_na=False: TLDR writes the literal "NA" (Family, TSD, NonRef)
    df = pd.read_csv(a.table, sep="\t", dtype=str, keep_default_na=False)
    df["Family"] = df["Family"].map(decode)
    df["Subfamily"] = df["Subfamily"].map(decode)
    df["_kept"] = keep_mask(df, a.keep)
    print(f"{len(df)} TLDR calls, {int(df['_kept'].sum())} kept ({a.keep})")

    rows, unknown = [], set()
    for _, r in df.iterrows():
        reads = parse_counts(r["SampleReads"])
        empty = parse_counts(r["EmptyReads"])
        unknown |= set(reads) - set(condition)
        for sample, n in reads.items():
            if sample not in condition or n < 1:
                continue
            rows.append(
                {
                    "sample": sample,
                    "condition": condition[sample],
                    "uuid": r["UUID"],
                    "chrom": r["Chrom"],
                    "start": int(r["Start"]),
                    "end": int(r["End"]),
                    "strand": r["Strand"],
                    "family": r["Subfamily"],
                    "tldr_family": r["Family"],
                    "te_class": te_class(r["Subfamily"], r["Family"], classes),
                    "start_te": r["StartTE"],
                    "end_te": r["EndTE"],
                    "length_ins": r["LengthIns"],
                    "unmap_cover": r["UnmapCover"],
                    "te_match": r["TEMatch"],
                    "median_mapq": r["MedianMapQ"],
                    "sample_reads": n,
                    "sample_empty_reads": empty.get(sample, 0),
                    "used_reads": r["UsedReads"],
                    "span_reads": r["SpanReads"],
                    "num_samples": r["NumSamples"],
                    "remappable": r["Remappable"],
                    "nonref": r["NonRef"],
                    "tsd": r["TSD"],
                    "filter": r["Filter"],
                    "kept": bool(r["_kept"]),
                }
            )
    if unknown:
        sys.exit(f"TLDR SampleReads names samples not in the sheet: {sorted(unknown)}")

    out = pd.DataFrame(rows, columns=COLS).sort_values(["sample", "chrom", "start"])
    out.to_csv(a.out, sep="\t", index=False)
    print(f"{len(out)} call-sample rows written to {a.out}")


if __name__ == "__main__":
    main()
