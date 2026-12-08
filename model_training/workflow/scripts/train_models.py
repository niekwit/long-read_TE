"""
Train LOCATE's two AutoGluon filter models from labelled clusters.

The feature sets are those of the published LOCATE models (read from the
Dm6/GRCh38 predictors): LOCATE passes its whole cluster table to
predict_proba, and AutoGluon picks these columns by name. LOCATE uses the
second column of predict_proba as the probability of a real insertion, so the
positive class is the larger label (1 here).
"""

import argparse
import sys

import pandas as pd
from autogluon.tabular import TabularPredictor

HIGH_FEATURES = [
    "numSeg",
    "locationType",
    "numSegType",
    "entropy",
    "balanceRatio",
    "lowMapQualFrac",
    "dualClipFrac",
    "alnFrac1",
    "alnFrac2",
    "alnFrac4",
    "alnFrac8",
    "alnFrac16",
    "meanMapQual",
    "meanAlnScore",
    "meanQueryMapFrac",
    "meanDivergence",
    "bgDiv",
    "bgDepth",
    "bgReadLen",
]
LOW_FEATURES = [
    "cltType",
    "locationType",
    "numSegType",
    "balanceRatio",
    "lowMapQualFrac",
    "dualClipFrac",
    "alnFrac1",
    "alnFrac2",
    "alnFrac4",
    "alnFrac8",
    "alnFrac16",
    "meanMapQual",
    "meanAlnScore",
    "meanQueryMapFrac",
    "meanDivergence",
    "bgDiv",
    "bgReadLen",
]
CATEGORICAL = [
    "cltType",
    "locationType",
    "numSegType",
]  # as in the authors' training.py


def load(paths):
    cols = sorted(set(HIGH_FEATURES + LOW_FEATURES)) + [
        "class",
        "model",
        "eligible",
        "dataset",
    ]
    df = pd.concat(
        [pd.read_csv(p, sep="\t", usecols=cols) for p in paths], ignore_index=True
    )
    return df[df["eligible"]]


def fit(df, features, out, a, name):
    pos, neg = df[df["class"] == 1], df[df["class"] == 0]
    if a.max_negatives_ratio and len(neg) > a.max_negatives_ratio * len(pos):
        neg = neg.sample(int(a.max_negatives_ratio * len(pos)), random_state=1)
    data = pd.concat([pos, neg])[features + ["class"]].copy()
    for c in CATEGORICAL:
        if c in data:
            data[c] = data[c].astype("category")
    print(
        f"{name}: {len(pos)} positives, {len(neg)} negatives",
        file=sys.stderr,
        flush=True,
    )
    if len(pos) == 0 or len(neg) == 0:
        sys.exit(f"{name}: need both positive and negative clusters to train")
    predictor = TabularPredictor(label="class", path=out, problem_type="binary").fit(
        data,
        presets=a.presets,
        time_limit=a.time_limit or None,
        num_cpus=a.threads,
    )
    lb = predictor.leaderboard(silent=True)
    lb.to_csv(f"{out}/leaderboard.tsv", sep="\t", index=False)
    return {
        "model": name,
        "positives": len(pos),
        "negatives": len(neg),
        "best_model": predictor.model_best,
        "features": ",".join(features),
    }


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--labels", nargs="+", required=True)
    p.add_argument("--out-high", required=True)
    p.add_argument("--out-low", required=True)
    p.add_argument("--summary", required=True)
    p.add_argument("--presets", default="best_quality")
    p.add_argument("--time-limit", type=int, default=0)
    p.add_argument("--max-negatives-ratio", type=float, default=0)
    p.add_argument("--threads", type=int, default=8)
    a = p.parse_args()

    df = load(a.labels)
    rows = [
        fit(df[df["model"] == "high"], HIGH_FEATURES, a.out_high, a, "HighFreq"),
        fit(df[df["model"] == "low"], LOW_FEATURES, a.out_low, a, "LowFreq"),
    ]
    pd.DataFrame(rows).to_csv(a.summary, sep="\t", index=False)


if __name__ == "__main__":
    main()
