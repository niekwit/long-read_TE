"""
Evaluate model sets on held-out simulated datasets, the way LOCATE uses them:
a cluster is kept if probability > 0.5 and numSeg < 10 (io_utils.h,
is_lowqual_clt); only eligible clusters are scored.

Writes precision, recall, F1 and average precision per model set, model
(high/low) and protocol/depth, plus precision-recall curves.
"""

import argparse

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from autogluon.tabular import TabularPredictor
from matplotlib.backends.backend_pdf import PdfPages
from sklearn.metrics import average_precision_score, precision_recall_curve


def scores(predictor, df):
    proba = predictor.predict_proba(df)
    return proba.iloc[:, 1].to_numpy()  # LOCATE takes the second column


def metrics(y, p, num_seg):
    call = (p > 0.5) & (num_seg < 10)
    tp = int((call & (y == 1)).sum())
    fp = int((call & (y == 0)).sum())
    fn = int((~call & (y == 1)).sum())
    prec = tp / (tp + fp) if tp + fp else np.nan
    rec = tp / (tp + fn) if tp + fn else np.nan
    f1 = 2 * prec * rec / (prec + rec) if prec + rec > 0 else np.nan
    ap = average_precision_score(y, p) if 0 < y.sum() < len(y) else np.nan
    return {
        "n": len(y),
        "positives": int(y.sum()),
        "tp": tp,
        "fp": fp,
        "fn": fn,
        "precision": prec,
        "recall": rec,
        "f1": f1,
        "average_precision": ap,
    }


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--labels", nargs="+", required=True)
    p.add_argument("--models", nargs="+", required=True, help="name:high_dir:low_dir")
    p.add_argument("--out", required=True)
    p.add_argument("--pdf", required=True)
    a = p.parse_args()

    df = pd.concat([pd.read_csv(f, sep="\t") for f in a.labels], ignore_index=True)
    df = df[df["eligible"]].reset_index(drop=True)

    rows, curves = [], []
    for spec in a.models:
        name, high, low = spec.split(":", 2)
        for model, path in (("high", high), ("low", low)):
            d = df[df["model"] == model]
            if d.empty:
                continue
            pred = TabularPredictor.load(path, require_py_version_match=False)
            pr = scores(pred, d)
            y = d["class"].to_numpy()
            ns = d["numSeg"].to_numpy()
            rows.append(
                {
                    "models": name,
                    "model": model,
                    "protocol": "all",
                    "depth": "all",
                    **metrics(y, pr, ns),
                }
            )
            for (proto, depth), idx in d.groupby(["protocol", "depth"]).groups.items():
                i = d.index.get_indexer(idx)
                rows.append(
                    {
                        "models": name,
                        "model": model,
                        "protocol": proto,
                        "depth": depth,
                        **metrics(y[i], pr[i], ns[i]),
                    }
                )
            if 0 < y.sum() < len(y):
                prec, rec, _ = precision_recall_curve(y, pr)
                curves.append((name, model, rec, prec))

    out = pd.DataFrame(rows)
    out.to_csv(a.out, sep="\t", index=False, float_format="%.4f")

    with PdfPages(a.pdf) as pdf:
        for model in ("high", "low"):
            fig, ax = plt.subplots(figsize=(6, 5))
            for name, m, rec, prec in curves:
                if m == model:
                    ax.plot(rec, prec, label=name)
            ax.set_xlabel("recall")
            ax.set_ylabel("precision")
            ax.set_title(f"{model}-frequency model, hold-out clusters")
            ax.legend(frameon=False)
            fig.tight_layout()
            pdf.savefig(fig)
            plt.close(fig)
        allrows = out[out["protocol"] != "all"]
        for model in ("high", "low"):
            d = allrows[allrows["model"] == model]
            if d.empty:
                continue
            fig, axes = plt.subplots(1, 2, figsize=(10, 4))
            for ax, metric in zip(axes, ("precision", "recall")):
                for (name, proto), g in d.groupby(["models", "protocol"]):
                    g = g.sort_values("depth")
                    ax.plot(
                        g["depth"].astype(float),
                        g[metric],
                        marker="o",
                        label=f"{name} {proto}",
                    )
                ax.set_xlabel("depth")
                ax.set_ylabel(metric)
                ax.set_ylim(0, 1.02)
                ax.legend(frameon=False, fontsize=8)
            fig.suptitle(
                f"{model}-frequency model by depth (threshold 0.5, numSeg < 10)"
            )
            fig.tight_layout()
            pdf.savefig(fig)
            plt.close(fig)


if __name__ == "__main__":
    main()
