"""One table of read and alignment numbers per sample (samtools stats + coverage)."""

import argparse

import pandas as pd

STATS = {
    "raw total sequences": "reads",
    "reads mapped": "reads_mapped",
    "total length": "bases",
    "average length": "mean_read_length",
    "maximum length": "max_read_length",
    "error rate": "error_rate",
    "average quality": "mean_base_quality",
}


def parse_stats(path):
    out = {}
    with open(path) as fh:
        for line in fh:
            if not line.startswith("SN\t"):
                continue
            _, key, value = line.rstrip("\n").split("\t")[:3]
            key = key.rstrip(":")
            if key in STATS:
                out[STATS[key]] = float(value)
    return out


def parse_coverage(path):
    cov = pd.read_csv(path, sep="\t")
    length = cov["endpos"] - cov["startpos"] + 1
    return {
        "mean_depth": (cov["meandepth"] * length).sum() / length.sum(),
        "genome_covered_pct": 100 * cov["covbases"].sum() / length.sum(),
    }


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--samples", nargs="+", required=True)
    p.add_argument("--stats", nargs="+", required=True)
    p.add_argument("--coverage", nargs="+", required=True)
    p.add_argument("--out", required=True)
    a = p.parse_args()

    rows = []
    for sample, st, cv in zip(a.samples, a.stats, a.coverage):
        row = {"sample": sample, **parse_stats(st), **parse_coverage(cv)}
        if row.get("reads"):
            row["mapped_pct"] = 100 * row.get("reads_mapped", 0) / row["reads"]
        rows.append(row)
    df = pd.DataFrame(rows)
    for c in ("reads", "reads_mapped", "bases", "max_read_length"):
        if c in df:
            df[c] = df[c].astype("int64")
    df.round(3).to_csv(a.out, sep="\t", index=False)


if __name__ == "__main__":
    main()
