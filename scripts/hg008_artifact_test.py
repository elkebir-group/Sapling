"""Per-SNV artifact evidence and rule for the HG008 artifact test, step 2.

python scripts/hg008_artifact_test.py --instance /mnt/storage/HG008/sapling-cn/instance_v2 --work DIR --strat STRAT_DIR

Reads DIR/snv_sets.tsv and DIR/reads/<file>.tsv.gz (hg008_artifact_reads.py). Writes INSTANCE/snv_artifact_evidence.tsv
(one row per tested SNV), DIR/snv_artifact_evidence_per_bam.tsv (one row per SNV and tumor BAM) and prints the report.

Features per SNV, variant reads (allele = alt) vs reference reads (allele = ref) pooled over the 11 tumor BAMs TUMOR11
(p21, p41, p100, 8 colonies; fragment-deduplicated reads, flag 0xF04 dropped; see step 1). TUMOR (14 files, with p2, p13,
p23) is what hg008_artifact_apply.py reads; the rule here stays calibrated on TUMOR11. Each feature is a one-sided
test in the artifact direction, and z = -log10 p:
  mapq     variant reads have lower MAPQ             Mann-Whitney (alternative less)
  strand   variant reads' strand differs from ref    Fisher exact, two-sided, on (fwd, rev) x (alt, ref)
  pos      variant base nearer the aligned read end  Mann-Whitney (less) on the distance to the nearer aligned end
  bq       variant base has lower base quality       Mann-Whitney (less)
  soft     variant reads more often soft-clipped     Fisher exact (greater)
  mm       variant reads more often carry >= 2 other substitutions (base quality >= 20) at positions that are not
           polymorphic in the normal samples (a position is polymorphic when >= 3 reads of the two normal samples
           pooled carry a substitution there)       Fisher exact (greater)
           ">= 2", not ">= 1": 12 of the 400 control SNVs are somatic doublets (an adjacent VAF-table SNV in phase,
           in ~98% of the variant reads), which give every variant read exactly one other substitution; reads from a
           paralog carry several. mm_alt / mm_ref (>= 1 other substitution) are kept as descriptive columns.
  n2022    deep normal sample (2022 CRAM): variant reads v of depth d, MAPQ >= 20 and base quality >= 20,
           P(V >= v | d, ν), ν = noise.json error_rate
  n9a      the 9a normal BAM, same test
Rule (calibrated on the control set only). A peaks-over-threshold tail per feature: u_f = 90th percentile of z_f over
the 400 control SNVs, beta_f = mean excess of the control z_f above u_f (exponential tail, the shape of -log10 of a
p-value); the fitted control tail is P(Z_f > z) = 0.1 exp(-(z - u_f) / beta_f). Cutoff t_f = the z at which that tail is
ALPHA / 8 (Bonferroni over the 8 features), and never below the nominal -log10(ALPHA / 8). An SNV is flagged when
z_f > t_f on some feature f. ALPHA = 1e-3. The empirical-quantile rules (flag beyond the control's 99-100th percentile
per feature, or of a max-over-features score) were tried first: with 400 control SNVs a per-feature empirical cutoff
cannot be pushed past the control maximum, so 8 features flag 3-8% of held-out control SNVs; the fitted tail
extrapolates. The log prints a scan over ALPHA with the control flag rate in sample and out of sample (split halves:
calibrate on 200 control SNVs, count flags on the other 200; 200 random splits).
"""
import argparse
import bisect
import gzip
import json
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import binom, fisher_exact, mannwhitneyu

TUMOR = ["p2", "p13", "p21", "p23", "p41", "p100", "2D6", "2E6", "3E4", "SC6", "SC9", "SC14", "SC24", "SC28"]
TUMOR11 = ["p21", "p41", "p100", "2D6", "2E6", "3E4", "SC6", "SC9", "SC14", "SC24", "SC28"]  # the rule's calibration
NORMALS = ["normal2022", "normal9a"]
SAMPLES = ["p2", "p13", "p21", "p23", "p41", "p100", "2D6", "2E6", "3E4", "SC6", "SC9", "SC14", "SC24", "SC28"]
COLONIES = SAMPLES[6:]
FEATS = ["mapq", "strand", "pos", "bq", "soft", "mm", "n2022", "n9a"]
TEST = [45, 47, 49, 50, 53, 61, 62, 69, 74, 76, 82]
UNIFORM = [45, 47, 49, 53, 74, 76]
STRAT = {"segdup": "GRCh38_segdups.bed.gz", "lowmap": "GRCh38_lowmappabilityall.bed.gz",
         "lowmap_segdup": "GRCh38_alllowmapandsegdupregions.bed.gz", "difficult": "GRCh38_alldifficultregions.bed.gz",
         "tr_homopolymer": "GRCh38_AllTandemRepeatsandHomopolymers_slop5.bed.gz", "gc_extreme": "GRCh38_gclt25orgt65_slop50.bed.gz",
         "other_difficult": "GRCh38_allOtherDifficultregions.bed.gz", "l1h": "GRCh38_L1H_gt500.bed.gz",
         "collapsed_dup": "GRCh38_collapsed_duplication_FP_regions.bed.gz", "pop_cnv": "GRCh38_population_CNV_FP_regions.bed.gz"}
ALPHA = 1e-3
TAIL_Q = 90


def load_reads(work, name):
    r = pd.read_csv(work / "reads" / f"{name}.tsv.gz", sep="\t", dtype={"other_mm": str}, keep_default_na=False)
    r["file"] = name
    return r


def mw_less(a, b):
    if len(a) == 0 or len(b) == 0:
        return 1.0
    if np.all(a == a[0]) and np.all(b == a[0]):
        return 1.0
    return float(mannwhitneyu(a, b, alternative="less", method="asymptotic").pvalue)


def fisher(a, b, c, d, alt):
    return float(fisher_exact([[a, b], [c, d]], alternative=alt)[1])


def summarize(g, poly):
    """g: reads of one SNV (alt and ref only). Returns the feature values and p-values."""
    alt, ref = g[g.allele == 1], g[g.allele == 0]
    na, nr = len(alt), len(ref)
    o = {"n_alt": na, "n_ref": nr, "vaf": na / max(na + nr, 1)}
    for k, sub in (("alt", alt), ("ref", ref)):
        o[f"mapq_med_{k}"] = float(sub.mapq.median()) if len(sub) else np.nan
        o[f"mapq_lt20_{k}"] = float((sub.mapq < 20).mean()) if len(sub) else np.nan
        o[f"rev_{k}"] = float(sub.rev.mean()) if len(sub) else np.nan
        o[f"dist_med_{k}"] = float(sub.dist_end.median()) if len(sub) else np.nan
        o[f"bq_med_{k}"] = float(sub.bq.median()) if len(sub) else np.nan
        o[f"soft_{k}"] = float(sub.softclip.mean()) if len(sub) else np.nan
        o[f"indel_{k}"] = float(sub.indel.mean()) if len(sub) else np.nan
    nmm = g.other_mm.map(lambda s: sum(int(x) not in poly for x in s.split(",")) if s else 0).to_numpy()
    isalt = g.allele.to_numpy() == 1
    o["mm_alt"] = float((nmm[isalt] >= 1).mean()) if na else np.nan
    o["mm_ref"] = float((nmm[~isalt] >= 1).mean()) if nr else np.nan
    mma, mmr = int((nmm[isalt] >= 2).sum()), int((nmm[~isalt] >= 2).sum())
    o["mm2_alt"] = mma / na if na else np.nan
    o["mm2_ref"] = mmr / nr if nr else np.nan
    if na == 0:
        o.update({f"p_{f}": 1.0 for f in FEATS[:6] + ["indel"]})
        return o
    o["p_mapq"] = mw_less(alt.mapq.to_numpy(), ref.mapq.to_numpy())
    ra, rr = int(alt.rev.sum()), int(ref.rev.sum())
    o["p_strand"] = fisher(na - ra, ra, nr - rr, rr, "two-sided")
    o["p_pos"] = mw_less(alt.dist_end.to_numpy(), ref.dist_end.to_numpy())
    o["p_bq"] = mw_less(alt.bq.to_numpy(), ref.bq.to_numpy())
    sa, sr = int(alt.softclip.sum()), int(ref.softclip.sum())
    o["p_soft"] = fisher(sa, na - sa, sr, nr - sr, "greater")
    o["p_mm"] = fisher(mma, na - mma, mmr, nr - mmr, "greater")
    ia, ir = int(alt.indel.sum()), int(ref.indel.sum())
    o["p_indel"] = fisher(ia, na - ia, ir, nr - ir, "two-sided")
    return o


def load_bed(path):
    iv = {}
    with gzip.open(path, "rt") as fh:
        for line in fh:
            if line.startswith(("#", "track", "browser")):
                continue
            c, s, e = line.split("\t")[:3]
            iv.setdefault(c, []).append((int(s), int(e)))
    out = {}
    for c, v in iv.items():
        v.sort()
        mg = []
        for s0, e0 in v:  # merge overlaps so the bisect lookup is exact
            if mg and s0 <= mg[-1][1]:
                mg[-1][1] = max(mg[-1][1], e0)
            else:
                mg.append([s0, e0])
        out[c] = (np.array([a for a, _ in mg]), np.array([b for _, b in mg]))
    return out


def in_bed(bed, chrom, pos1):
    if chrom not in bed:
        return False
    s, e = bed[chrom]
    i = bisect.bisect_right(s, pos1 - 1) - 1
    return i >= 0 and e[i] > pos1 - 1


def calibrate(zc, alpha=ALPHA):
    """Per-feature cutoffs from the control z (rows = control SNVs): fitted exponential tail at alpha / n_features."""
    m = zc.shape[1]
    out = []
    for j in range(m):
        z = zc[:, j]
        u = np.percentile(z, TAIL_Q)
        ex = z[z > u] - u
        beta = ex.mean() if len(ex) else 0.0
        out.append(max(u + beta * np.log((1 - TAIL_Q / 100) * m / alpha), -np.log10(alpha / m)))
    return np.array(out)


def split_half(Z, ci, alpha, n=200, seed=1):
    rng = np.random.default_rng(seed)
    o = []
    for _ in range(n):
        p = rng.permutation(ci)
        A, B = p[: len(p) // 2], p[len(p) // 2:]
        o.append((Z[B] > calibrate(Z[A], alpha)).any(axis=1).mean())
    return np.array(o)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--instance", required=True)
    ap.add_argument("--work", required=True)
    ap.add_argument("--strat", required=True)
    a = ap.parse_args()
    inst, work = Path(a.instance), Path(a.work)
    nu = float(json.load(open(inst / "noise.json"))["error_rate"])
    sets = pd.read_csv(work / "snv_sets.tsv", sep="\t")
    snv = sets.drop_duplicates("snv")[["snv", "chrom", "pos", "ref", "alt", "cluster"]].set_index("snv").sort_index()
    for s in ["test", "control", "rec128"]:
        snv[f"in_{s}"] = snv.index.isin(sets.snv[sets.set == s])
    print(f"SNVs: {len(snv)}; per set {sets.groupby('set').snv.nunique().to_dict()}", flush=True)

    # normal samples: polymorphic positions and variant-read tests
    nr = pd.concat([load_reads(work, n) for n in NORMALS], ignore_index=True)
    poly = {}
    for sid, g in nr.groupby("snv"):
        cnt = {}
        for s in g.other_mm:
            if s:
                for x in s.split(","):
                    cnt[int(x)] = cnt.get(int(x), 0) + 1
        poly[sid] = {p for p, c in cnt.items() if c >= 3}
    snv["normal_indel_share"] = nr[nr.file == "normal2022"].groupby("snv").indel.mean().reindex(snv.index)
    for n, tag in (("normal2022", "n2022"), ("normal9a", "n9a")):
        g = nr[nr.file == n]
        q = g[(g.mapq >= 20) & (g.bq >= 20)]
        snv[f"{tag}_alt"] = q[q.allele == 1].groupby("snv").size().reindex(snv.index, fill_value=0)
        snv[f"{tag}_depth"] = q.groupby("snv").size().reindex(snv.index, fill_value=0)
        snv[f"{tag}_alt_any"] = g[g.allele == 1].groupby("snv").size().reindex(snv.index, fill_value=0)
        snv[f"{tag}_depth_any"] = g.groupby("snv").size().reindex(snv.index, fill_value=0)
        snv[f"{tag}_alt_mapq_med"] = g[g.allele == 1].groupby("snv").mapq.median().reindex(snv.index)
        snv[f"p_{tag}"] = binom.sf(snv[f"{tag}_alt"] - 1, snv[f"{tag}_depth"], nu)
    print("normal samples done", flush=True)

    # tumor BAMs: pooled and per BAM
    tr = pd.concat([load_reads(work, n) for n in TUMOR11], ignore_index=True)
    tr = tr[tr.allele < 2]
    pooled, per = [], []
    for k, (sid, g) in enumerate(tr.groupby("snv")):
        pset = poly.get(sid, set())
        pooled.append({"snv": sid, **summarize(g, pset)})
        for f, gf in g.groupby("file"):
            per.append({"snv": sid, "file": f, **summarize(gf, pset)})
        if (k + 1) % 200 == 0:
            print(f"tumor features {k + 1}/{len(snv)}", flush=True)
    pooled = pd.DataFrame(pooled).set_index("snv")
    snv = snv.join(pooled.rename(columns={"n_alt": "tumor_alt", "n_ref": "tumor_ref", "vaf": "tumor_vaf"}))
    per = pd.DataFrame(per)
    per.to_csv(work / "snv_artifact_evidence_per_bam.tsv", sep="\t", index=False, float_format="%.4g")

    # genomic context
    for k, fn in STRAT.items():
        bed = load_bed(Path(a.strat) / fn)
        snv[f"in_{k}"] = [in_bed(bed, c, p) for c, p in zip(snv.chrom, snv.pos)]

    # VAF-table normal and colony fraction VAF x ĉ (descriptive)
    filt = pd.read_csv(inst / "snv_filter.tsv", sep="\t", dtype={"present": str})
    filt = filt[filt.kept].set_index("snv")
    snv["vaftable_normal_alt"] = filt.normal_alt.reindex(snv.index)
    snv["vaftable_normal_depth"] = filt.normal_depth.reindex(snv.index)
    s = pd.read_csv(inst / "snvs.tsv", sep="\t")
    s = s[s.snv.isin(snv.index)]
    cn = pd.read_csv(inst / "cn.tsv", sep="\t")
    cn = cn[cn.fraction > 0].assign(c=lambda t: (t.x + t.y) * t.fraction)
    chat = cn.groupby(["segment", "sample"]).c.sum().rename("chat").reset_index()
    s = s.merge(chat, on=["segment", "sample"])
    s["vc"] = s.variant / s.total.clip(lower=1) * s.chat
    col = s[s["sample"] >= 6]
    snv["colony_vafxc_med"] = col.groupby("snv").vc.median().reindex(snv.index)
    snv["colony_vaf_med"] = (col.variant / col.total.clip(lower=1)).groupby(col.snv).median().reindex(snv.index)

    # depth of the VAF table over the raw read depth here (same sample), median over the 11 tumor BAMs
    names = dict(enumerate(SAMPLES))
    s2 = s.assign(file=s["sample"].map(names)).merge(per[["snv", "file", "n_alt", "n_ref"]], on=["snv", "file"])
    s2["ratio"] = s2.total / (s2.n_alt + s2.n_ref).clip(lower=1)
    snv["vaftable_depth_ratio"] = s2.groupby("snv").ratio.median().reindex(snv.index)

    # rule
    Z = np.column_stack([-np.log10(np.clip(snv[f"p_{f}"].to_numpy(float), 1e-300, 1)) for f in FEATS])
    ctrl = snv.in_control.to_numpy()
    tcut = calibrate(Z[ctrl])
    S = Z / tcut
    ci = np.flatnonzero(ctrl)
    for j, f in enumerate(FEATS):
        snv[f"z_{f}"] = Z[:, j]
    snv["score"] = S.max(axis=1)
    snv["top_feature"] = np.array(FEATS)[S.argmax(axis=1)]
    snv["flag"] = snv.score > 1
    snv["flag_features"] = [",".join(f for j, f in enumerate(FEATS) if S[i, j] > 1) for i in range(len(snv))]
    oos = split_half(Z, ci, ALPHA)

    pd.set_option("display.width", 250)
    pd.set_option("display.max_columns", 60)
    pd.set_option("display.max_rows", 200)
    print("\n== rule calibration (control set)")
    print("scan over ALPHA: control flagged in sample / split-half out of sample (mean) / test / rec128 flagged")
    for al in [1e-2, 3e-3, 1e-3, 3e-4, 1e-4]:
        fl = (Z > calibrate(Z[ctrl], al)).any(axis=1)
        print(f"  ALPHA {al:g}: control {int(fl[ctrl].sum())}/{ctrl.sum()}, oos {split_half(Z, ci, al).mean():.4f}, "
              f"test {int(fl[snv.in_test.to_numpy()].sum())}, rec128 {int(fl[snv.in_rec128.to_numpy()].sum())}")
    F9 = FEATS + ["indel"]
    Z9 = np.column_stack([Z, -np.log10(np.clip(snv["p_indel"].to_numpy(float), 1e-300, 1))])
    snv["z_indel"] = Z9[:, -1]
    t9 = calibrate(Z9[ctrl])
    fl9 = (Z9 > t9).any(axis=1)
    snv["flag_with_indel"] = fl9
    print(f"extension (not the rule): + indel feature (two-sided Fisher, variant vs reference reads with an I/D in the "
          f"CIGAR), cutoff {t9[-1]:.2f}: control {int(fl9[ctrl].sum())}/{ctrl.sum()}, "
          f"oos {split_half(Z9, ci, ALPHA).mean():.4f}, test {int(fl9[snv.in_test.to_numpy()].sum())}, "
          f"rec128 {int(fl9[snv.in_rec128.to_numpy()].sum())}; uniform SNV clusters "
          f"{int(fl9[snv.cluster.isin(UNIFORM).to_numpy()].sum())} vs {int(snv.flag[snv.cluster.isin(UNIFORM)].sum())}")
    print(f"ALPHA = {ALPHA:g}; per-feature z cutoffs t_f:", {f: round(float(x), 2) for f, x in zip(FEATS, tcut)})
    print(f"control flagged in sample: {int(snv.flag[ctrl].sum())}/{ctrl.sum()}; split-half out-of-sample rate: "
          f"mean {oos.mean():.4f}, 90% {np.percentile(oos, 90):.4f}")
    print("flagged control SNVs:")
    print(snv[ctrl & snv.flag.to_numpy()][["chrom", "pos", "cluster", "flag_features", "tumor_alt", "tumor_ref",
                                           "soft_alt", "soft_ref", "mm2_alt", "mm2_ref"]].to_string())

    snv["set_label"] = np.where(snv.in_test, "test", np.where(snv.in_control, "control", "rec128_only"))
    groups = {"test": snv.in_test, "control": snv.in_control, "rec128": snv.in_rec128}
    summ_cols = ["tumor_alt", "tumor_ref", "tumor_vaf", "mapq_med_alt", "mapq_med_ref", "mapq_lt20_alt", "mapq_lt20_ref",
                 "rev_alt", "dist_med_alt", "dist_med_ref", "bq_med_alt", "bq_med_ref", "soft_alt", "soft_ref",
                 "mm_alt", "mm_ref", "mm2_alt", "mm2_ref", "indel_alt", "indel_ref", "n2022_alt", "n2022_depth", "n9a_alt", "n9a_depth"]
    print("\n== feature medians per set (pooled tumor BAMs)")
    print(pd.DataFrame({g: snv.loc[m, summ_cols].median() for g, m in groups.items()}).round(3).to_string())
    print("\n== shares per set")
    rows = {}
    for g, m in groups.items():
        d = snv[m]
        rows[g] = {"n": len(d), "n2022 alt>0": (d.n2022_alt > 0).mean(), "n2022 p<0.01": (d.p_n2022 < 0.01).mean(),
                   "n9a alt>0": (d.n9a_alt > 0).mean(), "n9a p<0.01": (d.p_n9a < 0.01).mean(),
                   "vaftable normal alt>0": (d.vaftable_normal_alt > 0).mean(),
                   "alt MAPQ<20 share > 0.1": (d.mapq_lt20_alt > 0.1).mean(),
                   "p_strand<0.01": (d.p_strand < 0.01).mean(), "p_mapq<0.01": (d.p_mapq < 0.01).mean(),
                   "p_pos<0.01": (d.p_pos < 0.01).mean(), "p_bq<0.01": (d.p_bq < 0.01).mean(),
                   "p_soft<0.01": (d.p_soft < 0.01).mean(), "p_mm<0.01": (d.p_mm < 0.01).mean(),
                   "VAF-table depth / raw depth (median)": d.vaftable_depth_ratio.median(),
                   "deep normal: > 25% of reads with an indel": (d.normal_indel_share > 0.25).mean(),
                   **{f"in {k}": d[f"in_{k}"].mean() for k in STRAT}}
    print(pd.DataFrame(rows).round(3).to_string())
    print("\n== z_f quantiles per set (50 / 90 / 99%)")
    for f in FEATS:
        print(f"{f:7s}", "  ".join(f"{g}: " + "/".join(f"{x:.2f}" for x in np.percentile(snv.loc[m, f'z_{f}'], [50, 90, 99]))
                                   for g, m in groups.items()))

    print("\n== flags per set")
    for g, m in groups.items():
        d = snv[m]
        print(f"{g:8s} {int(d.flag.sum())}/{len(d)} = {d.flag.mean():.3f}; by top feature among flagged:",
              d[d.flag].top_feature.value_counts().to_dict())
    print("\n== test set per SNV cluster")
    t = snv[snv.in_test]
    tab = t.groupby("cluster").agg(n=("flag", "size"), flagged=("flag", "sum"), share=("flag", "mean"),
                                   normal2022_pos=("n2022_alt", lambda x: (x > 0).mean()),
                                   in_difficult=("in_difficult", "mean"), in_segdup=("in_segdup", "mean"),
                                   in_lowmap=("in_lowmap", "mean"),
                                   vafxc=("colony_vafxc_med", "median"))
    tab["kind"] = ["uniform" if c in UNIFORM else "multi-L" for c in tab.index]
    ff = t[t.flag].assign(ff=t.flag_features.str.split(",")).explode("ff")
    tab["flag_features"] = ff.groupby("cluster").ff.apply(lambda x: " ".join(f"{k}:{v}" for k, v in x.value_counts().items())).reindex(tab.index).fillna("")
    print(tab.round(3).to_string())
    print(f"test total: {int(t.flag.sum())}/{len(t)}")
    r = snv[snv.in_rec128]
    print("\n== rec128 by pattern SNV cluster (flagged/n)")
    print(r.groupby("cluster").flag.agg(["sum", "size"]).T.to_string())

    print("\n== uniform SNV clusters (45 47 49 53 74 76): flagged vs unflagged vs control")
    u = snv[snv.cluster.isin(UNIFORM)]
    cols = ["tumor_alt", "tumor_vaf", "colony_vaf_med", "colony_vafxc_med", "mapq_med_alt", "mapq_lt20_alt",
            "mapq_lt20_ref", "rev_alt", "dist_med_alt", "bq_med_alt", "soft_alt", "soft_ref", "mm_alt", "mm_ref",
            "mm2_alt", "mm2_ref", "n2022_alt", "n2022_depth", "n9a_alt", "z_n2022", "z_mapq", "z_mm", "z_strand", "indel_alt", "indel_ref", "z_indel", "normal_indel_share",
            "vaftable_depth_ratio"] + \
        [f"in_{k}" for k in STRAT]
    cmp = pd.DataFrame({"uniform flagged": u[u.flag][cols].mean(numeric_only=False),
                        "uniform unflagged": u[~u.flag][cols].mean(numeric_only=False),
                        "control": snv[ctrl][cols].mean(numeric_only=False)})
    print("means:"); print(cmp.astype(float).round(3).to_string())
    cmpm = pd.DataFrame({"uniform flagged": u[u.flag][cols].astype(float).median(),
                         "uniform unflagged": u[~u.flag][cols].astype(float).median(),
                         "control": snv[ctrl][cols].astype(float).median()})
    print("medians:"); print(cmpm.round(3).to_string())
    print(f"n: flagged {int(u.flag.sum())}, unflagged {int((~u.flag).sum())}")

    out_cols = (["chrom", "pos", "ref", "alt", "cluster", "in_test", "in_control", "in_rec128", "flag", "score",
                 "top_feature", "flag_features"]
                + [c for c in snv.columns if c not in ("chrom", "pos", "ref", "alt", "cluster", "in_test", "in_control",
                                                        "in_rec128", "flag", "score", "top_feature", "flag_features",
                                                        "set_label")])
    snv[out_cols].reset_index().to_csv(inst / "snv_artifact_evidence.tsv", sep="\t", index=False, float_format="%.5g")
    json.dump({"features": FEATS, "alpha": ALPHA, "tail_q": TAIL_Q, "cutoffs": dict(zip(FEATS, map(float, tcut))),
               "nu": nu, "control_flagged": int(snv.flag[ctrl].sum()), "oos_mean": float(oos.mean())},
              open(work / "rule.json", "w"), indent=1)
    print(f"\nwrote {inst / 'snv_artifact_evidence.tsv'} ({len(snv)} rows), {work / 'snv_artifact_evidence_per_bam.tsv'}")


if __name__ == "__main__":
    main()
