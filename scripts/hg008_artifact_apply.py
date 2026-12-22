"""Apply the control-calibrated artifact rule (rule.json of hg008_artifact_test.py, unchanged) to every SNV of an instance.

python scripts/hg008_artifact_apply.py --instance /mnt/storage/HG008/sapling-cn/instance_v2 \
    --work /mnt/storage/HG008/artifacts --strat /mnt/storage/HG008/ref/giab-strat-v3.6 [--jobs 6] \
    [--tumor-files p21,p41,...] [--chroms chr21,chr22] [--out FILE]

Reads WORK/reads_all/<file>/<chrom>.tsv.gz (hg008_artifact_reads.py --all) and WORK/rule.json. Per SNV it computes the
same tumor features and normal-sample tests as hg008_artifact_test.py (its summarize(), the same polymorphic-position
mask from the two normal samples, MAPQ >= 20 and base quality >= 20 for the normal-sample counts), z = -log10 p, and
flags the SNV when z_f > cutoff_f on some feature f (cutoffs from rule.json, calibrated on the 400 control SNVs).

Tumor reads of SNV i are pooled only over the tumor files whose sample is present for i: column `present` of
INSTANCE/snv_filter.tsv (14 characters 0/1 in the order of hg008_artifact_test.SAMPLES, rule 2 of the SNV filter),
joined on `snv`. Reads of samples where the SNV is absent are read errors, not evidence about the SNV (counted in
alt_absent, descriptive). An SNV with no present sample among the tumor files read, or with 0 variant reads in them, is
not tested: tested = False, flag = NA, score = NA (its z columns are still written; the normal-sample z are as before).
The 400 control SNVs are truncal, so the restriction leaves their features unchanged; when WORK/snv_sets.tsv and
INSTANCE/snv_artifact_evidence.tsv exist, the control flags and z are compared with the calibration run and printed.

--tumor-files: default all 14 tumor files (hg008_artifact_test.TUMOR); each needs WORK/reads_all/<file>/<chrom>.tsv.gz.done.
--chroms: default every chromosome of the instance. Also the GIAB strata of hg008_artifact_test.STRAT.
Writes --out (default WORK/snv_artifact_all.tsv), one row per SNV of the instance (on --chroms).
"""
import argparse
import json
import time
from multiprocessing import Pool
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import binom

from hg008_artifact_test import COLONIES, FEATS, NORMALS, SAMPLES, STRAT, TUMOR, in_bed, load_bed, summarize

A = None


def load(work, name, chrom):
    r = pd.read_csv(Path(work) / "reads_all" / name / f"{chrom}.tsv.gz", sep="\t", dtype={"other_mm": str},
                    keep_default_na=False)
    r["file"] = name
    return r


def one_chrom(chrom):
    work, nu, files, P = A
    t0 = time.time()
    nr = pd.concat([load(work, n, chrom) for n in NORMALS], ignore_index=True)
    poly = {}
    for sid, g in nr.groupby("snv"):
        cnt = {}
        for s in g.other_mm:
            if s:
                for x in s.split(","):
                    cnt[int(x)] = cnt.get(int(x), 0) + 1
        poly[sid] = {p for p, c in cnt.items() if c >= 3}
    out = {}
    for n, tag in (("normal2022", "n2022"), ("normal9a", "n9a")):
        g = nr[nr.file == n]
        q = g[(g.mapq >= 20) & (g.bq >= 20)]
        out[f"{tag}_alt"] = q[q.allele == 1].groupby("snv").size()
        out[f"{tag}_depth"] = q.groupby("snv").size()
    out["normal_indel_share"] = nr[nr.file == "normal2022"].groupby("snv").indel.mean()
    nrm = pd.DataFrame(out)
    tr = pd.concat([load(work, n, chrom) for n in files], ignore_index=True)
    tr = tr[tr.allele < 2]
    col = tr.file.map({f: SAMPLES.index(f) for f in files}).to_numpy()
    pres = P[tr.snv.to_numpy(), col]
    nrm["alt_absent"] = tr[~pres & (tr.allele == 1)].groupby("snv").size()
    tr = tr[pres]
    rows = [{"snv": sid, **summarize(g, poly.get(sid, set()))} for sid, g in tr.groupby("snv")]
    df = (pd.DataFrame(rows) if rows else pd.DataFrame(columns=["snv"])).set_index("snv").join(nrm, how="outer")
    print(f"{chrom}: {len(df)} SNVs, {len(rows)} with reads in present samples, {time.time() - t0:.0f}s", flush=True)
    return df


def main():
    global A
    ap = argparse.ArgumentParser()
    ap.add_argument("--instance", required=True)
    ap.add_argument("--work", required=True)
    ap.add_argument("--strat", required=True)
    ap.add_argument("--jobs", type=int, default=6)
    ap.add_argument("--tumor-files", default=",".join(TUMOR))
    ap.add_argument("--chroms", default=None)
    ap.add_argument("--out", default=None)
    a = ap.parse_args()
    inst, work = Path(a.instance), Path(a.work)
    out_path = Path(a.out) if a.out else work / "snv_artifact_all.tsv"
    files = a.tumor_files.split(",")
    assert all(f in TUMOR for f in files), files
    nu = float(json.load(open(inst / "noise.json"))["error_rate"])
    rule = json.load(open(work / "rule.json"))
    cut = np.array([rule["cutoffs"][f] for f in FEATS])
    meta = pd.read_csv(inst / "snvs_meta.tsv", sep="\t")[["snv", "chrom", "pos", "ref", "alt"]].set_index("snv")
    if a.chroms:
        meta = meta[meta.chrom.isin(a.chroms.split(","))]
    chroms = meta.chrom.value_counts().index.tolist()  # largest first
    missing = [f"{f}/{c}" for f in files + NORMALS for c in chroms
               if not (work / "reads_all" / f / f"{c}.tsv.gz.done").exists()]
    if missing:
        raise SystemExit(f"read extraction incomplete: {len(missing)} (file, chrom) missing, e.g. {missing[:5]}")
    # presence of each SNV per sample (rule 2 of the SNV filter), joined on snv
    filt = pd.read_csv(inst / "snv_filter.tsv", sep="\t", dtype={"present": str})
    filt = filt[filt.snv >= 0].set_index("snv")
    assert filt.index.is_unique and filt.present.str.len().eq(len(SAMPLES)).all()
    present = filt.present.reindex(meta.index)
    assert present.notna().all(), f"{int(present.isna().sum())} SNVs without a presence string"
    P = np.zeros((int(meta.index.max()) + 1, len(SAMPLES)), dtype=bool)
    P[meta.index.to_numpy()] = np.array([[ch == "1" for ch in x] for x in present])
    cols = [SAMPLES.index(f) for f in files]
    print(f"tumor files read ({len(files)}): {','.join(files)}; chromosomes: {len(chroms)}; SNVs: {len(meta)}",
          flush=True)
    A = (str(work), nu, files, P)
    with Pool(a.jobs) as pool:
        parts = pool.map(one_chrom, chroms)
    df = meta.join(pd.concat(parts))
    df["present"] = present
    df["n_present_read"] = P[df.index.to_numpy()][:, cols].sum(axis=1)
    for c in ["n2022_alt", "n2022_depth", "n9a_alt", "n9a_depth", "alt_absent"]:
        df[c] = df[c].fillna(0).astype(int)
    df["tumor_alt"] = df.pop("n_alt").fillna(0).astype(int)
    df["tumor_ref"] = df.pop("n_ref").fillna(0).astype(int)
    df = df.rename(columns={"vaf": "tumor_vaf"})
    for f in FEATS[:6]:
        df[f"p_{f}"] = df[f"p_{f}"].fillna(1.0)
    for tag in ("n2022", "n9a"):
        df[f"p_{tag}"] = binom.sf(df[f"{tag}_alt"] - 1, df[f"{tag}_depth"], nu)
    Z = np.column_stack([-np.log10(np.clip(df[f"p_{f}"].to_numpy(float), 1e-300, 1)) for f in FEATS])
    S = Z / cut
    for j, f in enumerate(FEATS):
        df[f"z_{f}"] = Z[:, j]
    tested = (df.n_present_read > 0).to_numpy() & (df.tumor_alt > 0).to_numpy()
    df["tested"] = tested
    df["score"] = np.where(tested, S.max(axis=1), np.nan)
    df["flag"] = pd.array([bool(x) if t else pd.NA for x, t in zip(S.max(axis=1) > 1, tested)], dtype="boolean")
    df["flag_features"] = [",".join(f for j, f in enumerate(FEATS) if S[i, j] > 1) if tested[i] else ""
                           for i in range(len(df))]
    Pd = P[df.index.to_numpy()]
    ci = [SAMPLES.index(s) for s in COLONIES]
    bi = [SAMPLES.index(s) for s in ("p21", "p41", "p100")]
    ei = [SAMPLES.index(s) for s in ("p2", "p13", "p23")]
    df["presence_group"] = np.select(
        [Pd[:, ci].any(1), Pd[:, bi].any(1), Pd[:, ei].any(1)],
        ["colony", "p21_p41_p100_no_colony", "only_p2_p13_p23"], "none")
    pd.set_option("display.width", 250)
    nt = ~tested
    print(f"tested {int(tested.sum())}/{len(df)}; not tested {int(nt.sum())} (no present sample among the files read: "
          f"{int((df.n_present_read == 0).sum())}; present sample(s) read but 0 variant reads: "
          f"{int(((df.n_present_read > 0) & (df.tumor_alt == 0)).sum())}); not tested with a normal-sample z above its "
          f"cutoff: {int((nt & ((S[:, FEATS.index('n2022')] > 1) | (S[:, FEATS.index('n9a')] > 1))).sum())}")
    print("per presence group:")
    print(df.groupby("presence_group").agg(n=("tested", "size"), tested=("tested", "sum"),
                                           flagged=("flag", lambda x: int(x.sum(skipna=True)))).to_string())
    sets, ev = work / "snv_sets.tsv", inst / "snv_artifact_evidence.tsv"
    if sets.exists() and ev.exists():  # control check against the calibration run (reads/, 11 tumor files)
        ss = pd.read_csv(sets, sep="\t")
        ctl = sorted(set(ss.snv[ss.set == "control"]) & set(df.index))
        e = pd.read_csv(ev, sep="\t").set_index("snv").loc[ctl]
        d = df.loc[ctl]
        allp = Pd[df.index.get_indexer(ctl)][:, cols].all(axis=1)
        same = (d.flag.fillna(False).astype(bool) == e.flag.astype(bool))
        dz = {f: float(np.nanmax(np.abs(d[f"z_{f}"].to_numpy(float) - e[f"z_{f}"].to_numpy(float)))) for f in FEATS}
        print(f"control check ({len(ctl)} control SNVs on these chromosomes): present in every tumor file read "
              f"{int(allp.sum())}; tested {int(d.tested.sum())}; flagged here {int(d.flag.sum(skipna=True))} vs "
              f"calibration {int(e.flag.sum())}; identical flags {int(same.sum())}/{len(ctl)}; max |z - z_calibration| "
              f"per feature {({f: round(v, 4) for f, v in dz.items()})}", flush=True)
    for k, fn in STRAT.items():
        bed = load_bed(Path(a.strat) / fn)
        df[f"in_{k}"] = [in_bed(bed, c, p) for c, p in zip(df.chrom, df.pos)]
    cl = pd.read_csv(inst / "clusters_pattern.tsv", sep="\t").set_index("snv").cluster
    df["pattern_cluster"] = cl.reindex(df.index)
    df.reset_index().to_csv(out_path, sep="\t", index=False, float_format="%.5g")
    print(f"wrote {out_path}: {len(df)} SNVs, tested {int(df.tested.sum())}, flagged {int(df.flag.sum(skipna=True))}, "
          f"no tumor reads in present samples {int((df.tumor_alt + df.tumor_ref == 0).sum())}", flush=True)


if __name__ == "__main__":
    main()
