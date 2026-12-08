"""
Label LOCATE candidate clusters with the simulation ground truth.

A cluster is a true positive (class 1) if a simulated insertion lies within
--window bp of it, as in the authors' Filter_TP_and_FP.py (which additionally
checked that the supporting reads came from that chromosome; LOCATE's feature
output has no read names, so that check is not made here).

Each cluster is assigned to the model LOCATE would score it with:
  high  cltType == 0 (several supporting reads)
  low   cltType > 0  (one supporting read)
and only clusters LOCATE scores at all are marked eligible
(teAlignedFrac >= 0.8 and not in the blacklist).
"""

import argparse
import sys

import numpy as np
import pandas as pd


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--features", required=True)
    p.add_argument("--truth", required=True)
    p.add_argument("--dataset", required=True)
    p.add_argument("--protocol", required=True)
    p.add_argument("--depth", type=float, required=True)
    p.add_argument("--window", type=int, default=50)
    p.add_argument("--population", type=int, default=100)
    p.add_argument("--out", required=True)
    p.add_argument("--summary", required=True)
    a = p.parse_args()

    clt = pd.read_csv(a.features, sep="\t", dtype={"chrom": str})
    truth = pd.read_csv(a.truth, sep="\t", dtype={"chrom": str})
    somatic_freq = 1.0 / a.population

    clt["class"] = 0
    clt["truth_frequency"] = np.nan
    truth["detected"] = False
    for chrom, g in clt.groupby("chrom"):
        t = truth[truth["chrom"] == chrom].sort_values("pos")
        if t.empty:
            continue
        pos = t["pos"].to_numpy()
        freq = t["frequency"].to_numpy()
        lo = np.searchsorted(pos, g["ref_start"].to_numpy() - a.window, side="left")
        hi = np.searchsorted(pos, g["ref_end"].to_numpy() + a.window, side="right")
        hit = hi > lo
        clt.loc[g.index[hit], "class"] = 1
        clt.loc[g.index[hit], "truth_frequency"] = [
            freq[l:h].max() for l, h in zip(lo[hit], hi[hit])
        ]
        for l, h in zip(lo[hit], hi[hit]):
            truth.loc[t.index[l:h], "detected"] = True

    clt["truth_type"] = np.where(
        clt["class"] == 0,
        "",
        np.where(clt["truth_frequency"] <= somatic_freq * 1.001, "somatic", "germline"),
    )
    clt["model"] = np.where(clt["cltType"] == 0, "high", "low")
    clt["eligible"] = (clt["teAlignedFrac"] >= 0.8) & (clt["isInBlacklist"] == 0)
    clt.insert(0, "dataset", a.dataset)
    clt.insert(1, "protocol", a.protocol)
    clt.insert(2, "depth", a.depth)
    clt.to_csv(a.out, sep="\t", index=False)

    is_soma = truth["frequency"] <= somatic_freq * 1.001
    el = clt[clt["eligible"]]
    summary = pd.DataFrame(
        [
            {
                "dataset": a.dataset,
                "protocol": a.protocol,
                "depth": a.depth,
                "germline_insertions": int((~is_soma).sum()),
                "germline_with_cluster": int(truth.loc[~is_soma, "detected"].sum()),
                "somatic_insertions": int(is_soma.sum()),
                "somatic_with_cluster": int(truth.loc[is_soma, "detected"].sum()),
                "clusters": len(clt),
                "eligible_high_pos": int(
                    ((el["model"] == "high") & (el["class"] == 1)).sum()
                ),
                "eligible_high_neg": int(
                    ((el["model"] == "high") & (el["class"] == 0)).sum()
                ),
                "eligible_low_pos": int(
                    ((el["model"] == "low") & (el["class"] == 1)).sum()
                ),
                "eligible_low_neg": int(
                    ((el["model"] == "low") & (el["class"] == 0)).sum()
                ),
            }
        ]
    )
    summary.to_csv(a.summary, sep="\t", index=False)
    print(summary.T.to_string(header=False), file=sys.stderr)


if __name__ == "__main__":
    main()
