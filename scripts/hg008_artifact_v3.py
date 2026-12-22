"""instance_v3 removal list, genome-wide counts, and suspect copy-number regions (artifact rule applied to every SNV).

python scripts/hg008_artifact_v3.py remove  --instance INSTANCE_V2 --all WORK/snv_artifact_all.tsv --out REMOVE.tsv
python scripts/hg008_artifact_v3.py suspect --instance INSTANCE_V2 --v3 INSTANCE_V3 --all WORK/snv_artifact_all.tsv

remove: per pattern SNV cluster of INSTANCE_V2 (clusters_pattern.tsv), the SNVs the rule flags (rule.json cutoffs,
hg008_artifact_apply.py) and the SNVs in GIAB v3.6 tandem repeats or homopolymers (AllTandemRepeatsandHomopolymers_slop5),
and how many of the latter the rule does not flag; the expected number of real SNVs among the flagged ones from the
control flag rate (0.75% in sample, 1.7% split-half out of sample) times the SNVs tested. Writes REMOVE.tsv (snv, chrom,
pos, reason = artifact_rule | tandem_repeat_homopolymer; artifact_rule wins when both hold). SNVs the rule did not test
(tested = False: no present sample among the tumor files read, or 0 variant reads there; flag = NA) are kept by the rule
(the tandem repeat / homopolymer removal still applies to them); their count is printed per pattern SNV cluster.

suspect: the clean SNVs of the uniform SNV clusters (v2 pattern SNV clusters 45 47 49 53 74 76): not flagged, not in a
tandem repeat / homopolymer, low mappability or segmental duplication, not in GIAB all-difficult, tested, no variant read
(MAPQ >= 20, base quality >= 20) in either normal sample. Those kept in INSTANCE_V3 are grouped into runs of nearby
positions (same chromosome, consecutive gap <= 1 Mb, >= 2 SNVs); writes INSTANCE_V3/suspect_cn_regions.tsv (one row per
run, segment and sample: run, chrom, start, end, n_snvs, snvs (v3 ids), segment (v3), cn cluster, sample, the call
x,y:fraction;..., mean copy number ĉ, source of the call, median VAF x ĉ of the run's SNVs in that sample) and
INSTANCE_V3/suspect_cn_snvs.tsv (every clean SNV with its run, or -1).
"""
import argparse
from pathlib import Path

import numpy as np
import pandas as pd

UNIFORM = [45, 47, 49, 53, 74, 76]
SAMPLES = ["p2", "p13", "p21", "p23", "p41", "p100", "2D6", "2E6", "3E4", "SC6", "SC9", "SC14", "SC24", "SC28"]
RATES = {"in sample 0.75%": 3 / 400, "out of sample 1.7%": 0.017}
GAP = 1_000_000


def load_all(path):
    """snv_artifact_all.tsv with flag as bool (NA = not tested -> False) and a tested column."""
    e = pd.read_csv(path, sep="\t")
    fl = e.flag.astype("boolean")
    if "tested" not in e:  # files written before the presence restriction: every SNV was tested
        e["tested"] = True
    e["tested"] = e.tested.astype(bool)
    assert (fl.isna() == ~e.tested).all(), "flag must be NA exactly where tested is False"
    e["flag"] = fl.fillna(False).astype(bool)
    return e


def remove(a):
    e = load_all(a.all)
    n = len(e)
    nt = int(e.tested.sum())
    print(f"SNVs {n}; tested by the rule {nt}; not tested (kept by the rule) {n - nt}")
    print(f"flagged by the rule: {int(e.flag.sum())} ({e.flag.sum() / max(nt, 1):.4f} of tested); top features "
          f"{e[e.flag].flag_features.str.split(',').explode().value_counts().to_dict()}")
    for k, r in RATES.items():
        print(f"  expected real SNVs among the flagged at the control flag rate {k}: <= {r * nt:.0f} "
              f"(rate x tested SNVs; an upper bound, as the rate is measured on truncal SNVs with ~800 variant reads)")
    e["tr"] = e.in_tr_homopolymer
    print(f"in tandem repeats or homopolymers: {int(e.tr.sum())} ({e.tr.mean():.4f}); of these not flagged: "
          f"{int((e.tr & ~e.flag).sum())}")
    print(f"removed (flagged or tandem repeat/homopolymer): {int((e.flag | e.tr).sum())}")
    g = e.groupby("pattern_cluster").agg(n=("snv", "size"), tested=("tested", "sum"), flagged=("flag", "sum"),
                                         tr=("tr", "sum"),
                                         tr_not_flagged=("tr", lambda x: int((x & ~e.loc[x.index, "flag"]).sum())),
                                         untested_kept=("tested", lambda x: int((~x & ~e.loc[x.index, "tr"]).sum())))
    g["untested"] = g.n - g.tested
    g["removed"] = g.flagged + g.tr_not_flagged
    g["flag_share"] = g.flagged / g.tested.clip(lower=1)
    g["expected_real_flags_oos"] = g.tested * RATES["out of sample 1.7%"]
    g["removed_share"] = g.removed / g.n
    summ = pd.read_csv(Path(a.instance) / "clusters_pattern_summary.tsv", sep="\t").set_index("cluster")
    g["pattern"] = summ.pattern.reindex(g.index)
    pd.set_option("display.width", 250)
    pd.set_option("display.max_rows", 300)
    print("\nper pattern SNV cluster (v2), sorted by size")
    print(g.sort_values("n", ascending=False).round(3).to_string())
    big = g[g.n >= 50]
    print(f"\nSNV clusters >= 50 SNVs whose flag share (of tested) exceeds 1.7%: {int((big.flag_share > 0.017).sum())} "
          f"of {len(big)}")
    print(f"not tested by the rule: {n - nt} SNVs, kept unless in a tandem repeat / homopolymer "
          f"({int(g.untested_kept.sum())} kept)")
    if n > nt:
        print("per pattern SNV cluster (untested / untested kept), nonzero only:")
        print(g[g.untested > 0][["n", "untested", "untested_kept", "pattern"]].sort_values("untested", ascending=False)
              .to_string())
    r = e[e.flag | e.tr][["snv", "chrom", "pos"]].copy()
    r["reason"] = np.where(e.loc[r.index, "flag"], "artifact_rule", "tandem_repeat_homopolymer")
    r.to_csv(a.out, sep="\t", index=False)
    print(f"wrote {a.out}: {len(r)} SNVs {r.reason.value_counts().to_dict()}")


def suspect(a):
    e = load_all(a.all)
    v3 = Path(a.v3)
    mp = pd.read_csv(v3 / "snv_map.tsv", sep="\t").set_index("snv_v_in").snv
    clean = e[e.pattern_cluster.isin(UNIFORM) & e.tested & ~e.flag & ~e.in_tr_homopolymer & ~e.in_lowmap_segdup
              & ~e.in_difficult & (e.n2022_alt == 0) & (e.n9a_alt == 0)].copy()
    clean["snv_v3"] = clean.snv.map(mp)
    print(f"clean uniform SNVs: {len(clean)}; kept in v3: {int(clean.snv_v3.notna().sum())}; per v2 SNV cluster "
          f"{clean.pattern_cluster.value_counts().to_dict()}")
    clean = clean[clean.snv_v3.notna()].sort_values(["chrom", "pos"])
    clean["snv_v3"] = clean.snv_v3.astype(int)
    run, rid = [], -1
    prev = (None, -GAP - 1)
    for c, p in zip(clean.chrom, clean.pos):
        if c != prev[0] or p - prev[1] > GAP:
            rid += 1
        run.append(rid)
        prev = (c, p)
    clean["run0"] = run
    sizes = clean.run0.map(clean.run0.value_counts())
    keep_runs = sorted(clean.run0[sizes >= 2].unique())
    rmap = {r: j for j, r in enumerate(keep_runs)}
    clean["run"] = clean.run0.map(rmap).fillna(-1).astype(int)

    meta = pd.read_csv(v3 / "snvs_meta.tsv", sep="\t").set_index("snv")
    clean["segment"] = meta.segment.reindex(clean.snv_v3).to_numpy()
    clean["cn_cluster"] = meta.cluster.reindex(clean.snv_v3).to_numpy()
    s = pd.read_csv(v3 / "snvs.tsv", sep="\t")
    cn = pd.read_csv(v3 / "cn.tsv", sep="\t")
    calls = pd.read_csv(v3 / "calls_meta.tsv", sep="\t").set_index(["segment", "sample"]).source
    cn["c"] = (cn.x + cn.y) * cn.fraction
    chat = cn.groupby(["segment", "sample"]).c.sum()
    callstr = cn.assign(t=lambda t: t.x.astype(str) + "," + t.y.astype(str) + ":" + t.fraction.round(3).astype(str)) \
        .groupby(["segment", "sample"]).t.agg(";".join)
    s = s[s.snv.isin(clean.snv_v3)]
    s["vc"] = s.variant / s.total.clip(lower=1) * chat.reindex(list(zip(s.segment, s["sample"]))).to_numpy()
    rows = []
    for r, g in clean[clean.run >= 0].groupby("run"):
        for seg, gs in g.groupby("segment"):
            for p, smp in enumerate(SAMPLES):
                vc = s[s.snv.isin(gs.snv_v3) & (s["sample"] == p)].vc
                rows.append(dict(run=r, chrom=g.chrom.iloc[0], start=int(g.pos.min()), end=int(g.pos.max()),
                                 n_snvs=len(g), snvs=",".join(map(str, g.snv_v3)), v2_clusters=",".join(
                                     map(str, sorted(g.pattern_cluster.unique()))), segment=int(seg),
                                 cn_cluster=int(gs.cn_cluster.iloc[0]), n_snvs_segment=len(gs), sample=smp,
                                 call=callstr.get((seg, p), ""), chat=round(float(chat.get((seg, p), np.nan)), 3),
                                 source=calls.get((seg, p), ""), vaf_x_chat_median=round(float(vc.median()), 3)))
    out = pd.DataFrame(rows)
    out.to_csv(v3 / "suspect_cn_regions.tsv", sep="\t", index=False)
    clean[["snv", "snv_v3", "chrom", "pos", "pattern_cluster", "segment", "run", "tumor_vaf"]].rename(
        columns={"snv": "snv_v2"}).to_csv(v3 / "suspect_cn_snvs.tsv", sep="\t", index=False)
    pd.set_option("display.width", 250)
    summ = out.drop_duplicates(["run", "segment"])[["run", "chrom", "start", "end", "n_snvs", "v2_clusters", "segment",
                                                    "cn_cluster", "n_snvs_segment"]]
    print(summ.to_string(index=False))
    col = out[out["sample"].isin(SAMPLES[6:])]
    print("per run and segment: colony calls and median VAF x ĉ")
    print(col.pivot_table(index=["run", "segment"], columns="sample", values="vaf_x_chat_median").round(2).to_string())
    print(col.drop_duplicates(["run", "segment", "call"])[["run", "segment", "sample", "call", "source"]]
          .head(60).to_string(index=False))
    print(f"wrote {v3 / 'suspect_cn_regions.tsv'} ({out.run.nunique() if len(out) else 0} runs), suspect_cn_snvs.tsv; "
          f"singletons {int((clean.run < 0).sum())}")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("cmd", choices=["remove", "suspect"])
    ap.add_argument("--instance", required=True)
    ap.add_argument("--all", required=True)
    ap.add_argument("--out")
    ap.add_argument("--v3")
    a = ap.parse_args()
    remove(a) if a.cmd == "remove" else suspect(a)


if __name__ == "__main__":
    main()
