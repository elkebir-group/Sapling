"""Compare the pattern SNV clusters of two HG008 instances where the second is a subset of the first (instance_v3 of
hg008_instance_subset.py, with snv_map.tsv).

python scripts/hg008_pattern_compare.py --old /mnt/storage/HG008/sapling-cn/instance_v2 --new /mnt/storage/HG008/sapling-cn/instance_v3

Prints: SNV cluster counts (all, >= 20, >= 50 SNVs) in both; adjusted Rand index on the shared SNVs; per old SNV cluster
(>= 20 SNVs) the SNVs removed and the new SNV cluster holding most of the rest; new SNV clusters whose pattern is not
among the old SNV clusters' patterns; colony profiles of the new SNV clusters that are uniform across colonies (sd < 0.15,
0.05 < mean < 0.85) or below the floor (state L) in >= 2 colonies.
"""
import argparse
from pathlib import Path

import numpy as np
import pandas as pd

COLONIES = ["2D6", "2E6", "3E4", "SC6", "SC9", "SC14", "SC24", "SC28"]


def ari(a, b):
    ct = pd.crosstab(a, b).to_numpy()
    c2 = lambda x: x * (x - 1) / 2
    s = c2(ct).sum()
    sa, sb = c2(ct.sum(1)).sum(), c2(ct.sum(0)).sum()
    e = sa * sb / c2(ct.sum())
    return (s - e) / ((sa + sb) / 2 - e)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--old", required=True)
    ap.add_argument("--new", required=True)
    a = ap.parse_args()
    old, new = Path(a.old), Path(a.new)
    co = pd.read_csv(old / "clusters_pattern.tsv", sep="\t").set_index("snv").cluster
    cn = pd.read_csv(new / "clusters_pattern.tsv", sep="\t").set_index("snv").cluster
    so = pd.read_csv(old / "clusters_pattern_summary.tsv", sep="\t").set_index("cluster")
    sn = pd.read_csv(new / "clusters_pattern_summary.tsv", sep="\t").set_index("cluster")
    mp = pd.read_csv(new / "snv_map.tsv", sep="\t")
    rm = pd.read_csv(new / "snv_removed.tsv", sep="\t").set_index("snv").reason
    pd.set_option("display.width", 250)
    pd.set_option("display.max_rows", 300)
    for nm, s in (("old", so), ("new", sn)):
        print(f"{nm}: {len(s)} SNV clusters, >= 20 SNVs {int((s.n_snvs >= 20).sum())}, >= 50 {int((s.n_snvs >= 50).sum())}, "
              f"SNVs {int(s.n_snvs.sum())}")
    j = pd.DataFrame({"old": co.reindex(mp.snv_v_in).to_numpy(), "new": cn.reindex(mp.snv).to_numpy()})
    print(f"adjusted Rand index on the {len(j)} shared SNVs: {ari(j.old, j.new):.4f}")
    ct = pd.crosstab(j.old, j.new)
    rows = []
    for k in so.index:
        n_old = int(so.n_snvs[k])
        r = co.index[co == k]
        nr = rm.reindex(r).dropna()
        d = dict(cluster_old=k, pattern_old=so.pattern[k], n_old=n_old, removed=len(nr),
                 removed_rule=int((nr == "artifact_rule").sum()), removed_tr=int((nr == "tandem_repeat_homopolymer").sum()))
        if k in ct.index and ct.loc[k].sum() > 0:
            b = ct.loc[k].idxmax()
            d.update(new_best=b, pattern_new=sn.pattern[b], share_in_best=round(ct.loc[k].max() / ct.loc[k].sum(), 3),
                     n_new_best=int(sn.n_snvs[b]))
        rows.append(d)
    t = pd.DataFrame(rows)
    print("\nper old SNV cluster with >= 20 SNVs: removed SNVs and the new SNV cluster holding most of the rest")
    print(t[t.n_old >= 20].to_string(index=False))
    print("\nold SNV clusters < 20 SNVs: total SNVs", int(t[t.n_old < 20].n_old.sum()), "removed",
          int(t[t.n_old < 20].removed.sum()))
    newpat = sn[~sn.pattern.isin(set(so.pattern))]
    print(f"\nnew SNV clusters with a pattern absent from the old: {len(newpat)}")
    if len(newpat):
        print(newpat[["pattern", "n_snvs"]].to_string())
    best_old = ct.idxmax(0)
    nb = pd.DataFrame({"n_new": sn.n_snvs, "pattern": sn.pattern, "old_best": best_old.reindex(sn.index),
                       "share_from_old_best": (ct.max(0) / ct.sum(0)).reindex(sn.index).round(3)})
    print("\nnew SNV clusters (>= 20 SNVs): old SNV cluster supplying most SNVs")
    print(nb[nb.n_new >= 20].to_string())
    fr = sn[COLONIES].to_numpy(float)
    st = np.array([list(p[:8]) for p in sn.pattern])
    uni = (fr.std(1) < 0.15) & (fr.mean(1) > 0.05) & (fr.mean(1) < 0.85)
    nL = (st == "L").sum(1)
    q = sn.assign(colony_mean=fr.mean(1).round(3), colony_sd=fr.std(1).round(3), n_L=nL)
    print(f"\nnew SNV clusters uniform across colonies (sd < 0.15, 0.05 < mean < 0.85): {int(uni.sum())}")
    print(q[uni][["pattern", "n_snvs", "colony_mean", "colony_sd"] + COLONIES].to_string())
    print(f"new SNV clusters with L (below the floor) in >= 2 colonies: {int((nL >= 2).sum())}")
    print(q[nL >= 2][["pattern", "n_snvs", "n_L"] + COLONIES].to_string())


if __name__ == "__main__":
    main()
