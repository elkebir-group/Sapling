"""SNV clusters of the HG008 instance from a DeCiFer run (raphael-group/decifer, Satas et al. 2021).

python scripts/hg008_decifer_clusters.py --decifer DIR --instance DIR [--k K]

Reads DIR/K{k}_assign.tsv and DIR/K{k}_centers.tsv of `scripts/hg008_decifer_run.py` (K from DIR/selected.txt unless
--k is given; SNVs DeCiFer flags as poorly fit stay in their SNV cluster) and writes DIR/clusters.tsv (snv, cluster; DeCiFer's cluster ids) and DIR/clusters_summary.tsv (one row per SNV
cluster c: number of SNVs and the descendant cell fraction of c in every sample). DeCiFer's SNV clusters 0 and 1 are
fixed (absent and truncal), and 2..P+1 are fixed sample-specific clusters (present in one sample only).

Prints the cluster sizes and, for the single-cell colonies SC*, how many SNV clusters have a fraction within --tol of 0
or 1 in every colony.
"""
import argparse
from pathlib import Path

import numpy as np
import pandas as pd

SAMPLES = ["p2", "p13", "p21", "p23", "p41", "p100", "2D6", "2E6", "3E4", "SC6", "SC9", "SC14", "SC24", "SC28"]


def main():
    ap = argparse.ArgumentParser(description=(__doc__ or "").splitlines()[0])
    ap.add_argument("--decifer", required=True, help="output directory of scripts/hg008_decifer_run.py")
    ap.add_argument("--k", type=int, default=None)
    ap.add_argument("--instance", required=True)
    ap.add_argument("--tol", type=float, default=0.1)
    a = ap.parse_args()
    inst = Path(a.instance)
    d = Path(a.decifer)
    k = a.k or int((d / "selected.txt").read_text())
    out = pd.read_csv(d / f"K{k}_assign.tsv", sep="\t").rename(columns={"snv": "mut_index", "poorly_fit": "outlier"})
    cen = pd.read_csv(d / f"K{k}_centers.tsv", sep="\t").set_index("cluster")
    cen.columns = SAMPLES
    out = out.join(cen, on="cluster")
    print(f"DeCiFer K = {k}")

    snvs = pd.read_csv(inst / "snvs.tsv", sep="\t")
    ids = np.sort(snvs.snv.unique())
    missing = set(ids) - set(out.mut_index)
    if missing:
        raise ValueError(f"{len(missing)} SNVs of snvs.tsv have no DeCiFer cluster")
    out[["mut_index", "cluster"]].rename(columns={"mut_index": "snv"}).sort_values("snv").to_csv(
        inst / "clusters.tsv", sep="\t", index=False)

    summ = out.groupby("cluster").agg(n_snvs=("mut_index", "size"), n_outliers=("outlier", "sum"))
    summ = summ.join(out.groupby("cluster")[SAMPLES].first())
    summ.to_csv(inst / "clusters_summary.tsv", sep="\t", float_format="%.3f")
    print(f"SNVs {len(out)} (outliers flagged by DeCiFer {int(out.outlier.sum())}), SNV clusters {len(summ)}")
    pd.set_option("display.width", 250)
    print(summ.round(2).to_string())

    col = [s for s in SAMPLES if s.startswith("SC")]
    x = summ[col]
    near = (x <= a.tol) | (x >= 1 - a.tol)
    print(f"\ncolonies {col}, |fraction - 0 or 1| <= {a.tol}:")
    print(f"  SNV clusters with every colony near 0 or 1: {int(near.all(axis=1).sum())} of {len(summ)} "
          f"({int(summ.n_snvs[near.all(axis=1)].sum())} of {len(out)} SNVs)")
    print("  per colony, SNV clusters near 0 or 1:", {c: int(near[c].sum()) for c in col})
    print(f"  (cluster, colony) pairs near 0 or 1: {int(near.values.sum())} of {near.size}")


if __name__ == "__main__":
    main()
