"""An HG008 instance minus a list of SNVs (instance_v3 = instance_v2 minus the artifact-rule and tandem-repeat SNVs).

python scripts/hg008_instance_subset.py --instance /mnt/storage/HG008/sapling-cn/instance_v2 --remove REMOVE.tsv \
    --out /mnt/storage/HG008/sapling-cn/instance_v3

REMOVE.tsv: columns snv (ids of --instance), chrom, pos, reason; copied to OUT/snv_removed.tsv. The kept SNVs are
renumbered 0..n-1 in their old order; segments left without SNVs are dropped (as hg008_instance.py leaves out segments
without SNVs) and the rest renumbered in their old order. Writes OUT/{snvs.tsv, snvs_meta.tsv, cn.tsv, calls_meta.tsv,
segments_meta.tsv (n_snvs recounted), noise.json (copy), snv_filter.tsv (removed SNVs: kept False, drop = reason;
snv = the new id), snv_map.tsv (snv, snv_v_in = id in --instance), clusters_pyclone.tsv (the input's PyClone-VI SNV
clusters restricted to the kept SNVs, for validate.py's comparison; not a refit)}. --instance is not modified.
"""
import argparse
import shutil
from pathlib import Path

import numpy as np
import pandas as pd


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--instance", required=True)
    ap.add_argument("--remove", required=True)
    ap.add_argument("--out", required=True)
    a = ap.parse_args()
    src, out = Path(a.instance), Path(a.out)
    assert src.resolve() != out.resolve()
    out.mkdir(parents=True, exist_ok=True)
    rm = pd.read_csv(a.remove, sep="\t")
    meta = pd.read_csv(src / "snvs_meta.tsv", sep="\t")
    keep = ~meta.snv.isin(rm.snv)
    old = meta.snv[keep].to_numpy()
    new_of = pd.Series(np.arange(len(old)), index=old)
    segs_old = np.sort(meta.segment[keep].unique())
    seg_of = pd.Series(np.arange(len(segs_old)), index=segs_old)

    m3 = meta[keep].copy()
    m3["snv"] = new_of[m3.snv].to_numpy()
    m3["segment"] = seg_of[m3.segment].to_numpy()
    m3.to_csv(out / "snvs_meta.tsv", sep="\t", index=False)
    pd.DataFrame({"snv": new_of.to_numpy(), "snv_v_in": old}).to_csv(out / "snv_map.tsv", sep="\t", index=False)

    s = pd.read_csv(src / "snvs.tsv", sep="\t")
    s = s[s.snv.isin(old)].copy()
    s["snv"] = new_of[s.snv].to_numpy()
    s["segment"] = seg_of[s.segment].to_numpy()
    s.sort_values(["snv", "sample"]).to_csv(out / "snvs.tsv", sep="\t", index=False)

    for fn in ["cn.tsv", "calls_meta.tsv"]:
        t = pd.read_csv(src / fn, sep="\t", dtype={"fraction": str})
        t = t[t.segment.isin(segs_old)].copy()
        t["segment"] = seg_of[t.segment].to_numpy()
        t.to_csv(out / fn, sep="\t", index=False)
    sm = pd.read_csv(src / "segments_meta.tsv", sep="\t", dtype=str, keep_default_na=False)
    sm["segment"] = sm.segment.astype(int)
    sm = sm[sm.segment.isin(segs_old)].copy()
    sm["segment"] = seg_of[sm.segment].to_numpy()
    sm["n_snvs"] = m3.groupby("segment").size().reindex(sm.segment).to_numpy()
    sm.to_csv(out / "segments_meta.tsv", sep="\t", index=False)
    shutil.copy(src / "noise.json", out / "noise.json")

    f = pd.read_csv(src / "snv_filter.tsv", sep="\t", dtype={"present": str, "intermediate": str},
                    keep_default_na=False)
    f["drop"] = f["drop"].astype(str)
    kept = f.kept.astype(str) == "True"
    sid = f.snv.astype(int)
    reason = rm.set_index("snv").reason
    hit = kept & sid.isin(rm.snv)
    f.loc[hit, "drop"] = sid[hit].map(reason).to_numpy()
    f.loc[hit, "kept"] = False
    f["kept"] = f.kept.astype(str) == "True"
    f.loc[hit, "snv"] = -1
    k2 = f.kept
    f.loc[k2, "snv"] = new_of[sid[k2]].to_numpy()
    f.to_csv(out / "snv_filter.tsv", sep="\t", index=False)

    if (src / "clusters_pyclone.tsv").exists():
        py = pd.read_csv(src / "clusters_pyclone.tsv", sep="\t")
        py = py[py.snv.isin(old)].copy()
        py["snv"] = new_of[py.snv].to_numpy()
        py.sort_values("snv").to_csv(out / "clusters_pyclone.tsv", sep="\t", index=False)
    rm.to_csv(out / "snv_removed.tsv", sep="\t", index=False)
    print(f"{src} -> {out}: {len(meta)} -> {len(m3)} SNVs ({int((~keep).sum())} removed: "
          f"{rm.reason.value_counts().to_dict()}), segments {meta.segment.nunique()} -> {len(segs_old)}")


if __name__ == "__main__":
    main()
