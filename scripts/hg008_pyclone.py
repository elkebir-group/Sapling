"""PyClone-VI (Gillis and Roth 2020) cross-check of the SNV clusters of an HG008 Sapling-CN instance.

python scripts/hg008_pyclone.py prep --instance DIR --out pyclone.input.tsv
pyclone-vi fit -i pyclone.input.tsv -o fit.h5 -c 60 -r 10 ...; pyclone-vi write-results-file -i fit.h5 -o results.tsv
python scripts/hg008_pyclone.py collect --instance DIR --results results.tsv

prep: one row per SNV i and sample p; the copy-number state is the dominant state (x, y) of the call 𝛍_s of i's
segment in p (the state of largest fraction with x + y > 0), major_cn = max(x, y), minor_cn = min(x, y), normal_cn 2,
tumour_content 1.0, error_rate ν of DIR/noise.json.
collect: writes DIR/clusters_pyclone.tsv (snv, cluster; PyClone-VI's cluster ids) and
DIR/clusters_pyclone_summary.tsv (SNV cluster x sample: number of SNVs and cellular prevalence).
"""
import argparse
import json
from pathlib import Path

import pandas as pd

SAMPLES = ["p2", "p13", "p21", "p23", "p41", "p100", "2D6", "2E6", "3E4", "SC6", "SC9", "SC14", "SC24", "SC28"]


def prep(a):
    inst = Path(a.instance)
    s = pd.read_csv(inst / "snvs.tsv", sep="\t")
    cn = pd.read_csv(inst / "cn.tsv", sep="\t")
    cn = cn[cn.x + cn.y > 0]
    dom = cn.sort_values(["segment", "sample", "fraction"]).groupby(["segment", "sample"]).tail(1)
    dom = dom.set_index(["segment", "sample"])
    t = s.join(dom[["x", "y", "fraction"]], on=["segment", "sample"])
    assert t.x.notna().all()
    nu = json.load(open(inst / "noise.json"))["error_rate"]
    out = pd.DataFrame({
        "mutation_id": "s" + t.snv.astype(str),
        "sample_id": [SAMPLES[p] for p in t["sample"]],
        "ref_counts": t.total - t.variant,
        "alt_counts": t.variant,
        "major_cn": t[["x", "y"]].max(axis=1).astype(int),
        "minor_cn": t[["x", "y"]].min(axis=1).astype(int),
        "normal_cn": 2,
        "tumour_content": 1.0,
        "error_rate": nu,
    })
    out.to_csv(a.out, sep="\t", index=False)
    print(f"wrote {a.out}: {t.snv.nunique()} SNVs x {t['sample'].nunique()} samples; dominant-state fraction "
          f"< 0.95 in {int((t.fraction < 0.95).sum())} of {len(t)} (SNV, sample) pairs")


def collect(a):
    inst = Path(a.instance)
    r = pd.read_csv(a.results, sep="\t")
    r["snv"] = r.mutation_id.str[1:].astype(int)
    cl = r.drop_duplicates("snv")[["snv", "cluster_id"]].rename(columns={"cluster_id": "cluster"}).sort_values("snv")
    n = pd.read_csv(inst / "snvs.tsv", sep="\t").snv.nunique()
    if len(cl) != n:
        raise ValueError(f"{n - len(cl)} SNVs of snvs.tsv have no PyClone-VI cluster")
    cl.to_csv(inst / "clusters_pyclone.tsv", sep="\t", index=False)
    cp = r.pivot_table(index="cluster_id", columns="sample_id", values="cellular_prevalence", aggfunc="first")[SAMPLES]
    summ = cl.cluster.value_counts().rename("n_snvs").to_frame().join(cp).sort_index()
    summ.index.name = "cluster"
    summ.to_csv(inst / "clusters_pyclone_summary.tsv", sep="\t", float_format="%.3f")
    pd.set_option("display.width", 250)
    print(f"PyClone-VI: {len(summ)} SNV clusters")
    print(summ.round(2).to_string())


def main():
    ap = argparse.ArgumentParser(description=(__doc__ or "").splitlines()[0])
    sub = ap.add_subparsers(dest="cmd", required=True)
    p = sub.add_parser("prep")
    p.add_argument("--instance", required=True)
    p.add_argument("--out", required=True)
    c = sub.add_parser("collect")
    c.add_argument("--instance", required=True)
    c.add_argument("--results", required=True)
    a = ap.parse_args()
    prep(a) if a.cmd == "prep" else collect(a)


if __name__ == "__main__":
    main()
