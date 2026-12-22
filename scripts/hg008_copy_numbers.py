#!/usr/bin/env python3
"""Observed mean copy numbers (hat c^a_sp, hat c^b_sp) of every (segment, sample) of an HG008 instance and their 2 x 2
covariance V_sp, for the Gaussian copy-number loss of Sapling-CN (decifer2/docs/methods/gaussian-copy-number-loss.md).

    python scripts/hg008_copy_numbers.py INSTANCE [--decifer2 DIR] [--hg008 DIR] [--out copy_numbers.tsv] [--nu noise|0] [--force]
    python scripts/hg008_copy_numbers.py INSTANCE [--decifer2 DIR] [--hg008 DIR] --tau median


Inputs: refphase
(bins/refphase_v2_rho1/out/{phased_segs,phased_snps}.tsv; one row per bin and sample, B_k the BAF of copy number a
under refphase's phasing), the depth ratio R_k = 2^logR (bins/in/Tumor_LogR.txt), psi_p the ploidy of ASCAT's purity-1
fit (bins/v2_manualseg/b_rho1/summary.tsv) and the bin lengths (decifer2/data/HG008/bulk_20260613174352.tsv).
The read-error rate nu_p (the instance's noise.json, error_rate_per_sample in the order of its "samples"; --nu 0: none)
is removed from the observed BAF first: B_k = (B'_k - nu_p) / (1 - 2 nu_p).
Per bin k: hat c^a_k = B_k R_k psi_p, hat c^b_k = (1 - B_k) R_k psi_p.
Per (s, p), over the bins of the refphase segment of s (segments_meta.tsv, refphase_segment), in genome order:
- (hat c^a_sp, hat c^b_sp): the bin-length-weighted means (a = mean(B) mean(R) psi_p and
  b = (1 - mean(B)) mean(R) psi_p, both means weighted by bin length; --mean bin: the weighted mean of the per-bin
  hat c^a_k and hat c^b_k instead; the two have the same sum).
- S_sp: the 2 x 2 sample covariance of (hat c^a_k, hat c^b_k) (ddof 1).
- r_1: the adjacent-bin correlation of the residuals (hat c_k - their mean), pooled over a and b, clipped to [0, 1 - 1e-6].
- n_eff = n (1 - r_1) / (1 + r_1), V_sp = S_sp / n_eff.
- fewer than 3 bins: S_sp is the median (entrywise) S_sp of sample p over the segments of the instance with >= 3 bins,
  and n_eff = n.
- floor (after the fallback): sigma2_p is the median over the segments of sample p with >= 3 bins of their var_a and
  var_b pooled (of V_sp); every eigenvalue of V_sp below sigma2_p is raised to sigma2_p (eigenvectors kept).
Writes copy_numbers.tsv (segment, sample, chat_a, chat_b, var_a, var_b, cov_ab, n_bins, n_eff, r1); segment and sample
are the instance's indices (cn.tsv). Prints quantiles of n, sd, r_1, sqrt(var_a) and the count of fallback segments.
Also writes mirrored_states.tsv (segment, x, y, samples): the mirror (b, a) of a state (a, b) of C_s (segments_meta.tsv,
the rounded refphase states and (1, 1)) that joins C_s because, in the listed samples p, (hat c^a_sp, hat c^b_sp) is
nearer (Euclidean) to (b, a) than to every state of C_s (refphase's segment states and its per-bin phasing can name the
two copy numbers in opposite order). Sapling-CN uses them with cn_loss "gaussian" only.

--tau median (writes new files only; copy_numbers.tsv and mirrored_states.tsv are read, never written): the error of
hat c beyond the bin noise, one number tau_p^2 per sample, V'_sp = V_sp + tau_p^2 I, estimated once without a tree (as
zeta_p). Per (s, p), r^2_sp(tau) = min over the convex hull H_s of (x - h)^T (V_sp + tau^2 I)^-1 (x - h),
x = (hat c^a_sp, hat c^b_sp), H_s the hull of the states a tree can give s: C_s (segments_meta.tsv states) with the
mirrored states (mirrored_states.tsv), their doubled states 2 (a, b), and (1, 1). Exact in 2-D: 0 inside the hull, else
the least squared distance (in the metric of V'^-1) to a segment between two states (the boundary edges are among them).
tau_p^2: the value where the median over s of r^2_sp(tau) equals the median of chi^2_2, 2 ln 2 (r^2 falls as tau^2
grows; bisection), 0 if the median is already <= 2 ln 2 at tau = 0 (the tail-robust median rule of
decifercn.noise.snv_precision for zeta_p, applied to the copy-number term). If more than half the (s, p) of a sample are
inside the hull (r^2 = 0 at every tau) the rule gives 0 by construction: tau_p = 0 there, flagged in tau.json.
The rebuilt table must equal copy_numbers.tsv (else stop); sigma_p (the eigenvalue floor) is reported for scale.
Writes <instance>/copy_numbers_tau.tsv (the columns of copy_numbers.tsv; var_a, var_b with tau_p^2 added) and
<instance>/tau.json (per sample tau_p, tau_p^2, sigma_p, fraction inside the hull, median r^2 at tau = 0,
sum_s 1/2 r^2_sp at tau = 0 and at tau_p, flag; the source).
"""
import argparse
import os
import sys
from pathlib import Path

import numpy as np
import pandas as pd

D2 = Path(os.environ.get("DECIFER2_DIR", "."))                       # --decifer2: checkout of decifer2
BINS = Path(os.environ.get("HG008_DIR", ".")) / "ascat/bins"         # --hg008: HG008 data directory
RP = BINS / "refphase_v2_rho1/out"
SAMPLES = ["p2", "p13", "p21", "p23", "p41", "p100", "2D6", "2E6", "3E4", "SC6", "SC9", "SC14", "SC24", "SC28"]
R1_MAX = 1 - 1e-6


def set_inputs(decifer2, hg008):
    """The input directories of every function here (--decifer2, --hg008)."""
    global D2, BINS, RP
    D2, BINS = Path(decifer2), Path(hg008) / "ascat/bins"
    RP = BINS / "refphase_v2_rho1/out"


def joint_segments(segs):
    """The refphase joint segments in genome order."""
    key = ["chrom", "start", "end"]
    J = segs[segs.sample_id == SAMPLES[0]][key].reset_index(drop=True)
    for s in SAMPLES:
        assert segs[segs.sample_id == s][key].reset_index(drop=True).equals(J), s
    J["c"] = J.chrom.astype(int)
    J = J.sort_values(["c", "start"]).reset_index(drop=True)
    J["jseg"] = np.arange(len(J))
    return J


def locate(chrom_int, pos, Jtab):
    """joint segment index of each (chrom, pos), -1 outside every segment."""
    res = np.full(len(pos), -1)
    for ch in np.unique(chrom_int):
        m = chrom_int == ch
        Jc = Jtab[Jtab.c == ch]
        k = np.searchsorted(Jc.start.values, pos[m], "right") - 1
        ok = (k >= 0) & (pos[m] <= Jc.end.values[np.clip(k, 0, None)])
        r = np.full(m.sum(), -1)
        r[ok] = Jc.jseg.values[k[ok]]
        res[m] = r
    return res


def read_error_rates(inst):
    """{sample name: nu_p} from the instance's noise.json (error_rate_per_sample, in the order of its samples)."""
    import json
    d = json.load(open(Path(inst) / "noise.json"))
    return dict(zip(d["samples"], d["error_rate_per_sample"]))


def bins_table(nu=None):
    """One row per (sample, bin) inside a joint segment: sample, jseg, pos, w (bin length), R, ba, psi. nu: None or
    {sample: nu_p}; the BAF of copy number a is then (B' - nu_p) / (1 - 2 nu_p)."""
    summ = pd.read_csv(BINS / "v2_manualseg/b_rho1/summary.tsv", sep="\t").set_index("sample")
    segs = pd.read_csv(RP / "phased_segs.tsv", sep="\t", dtype={"chrom": str})
    snps = pd.read_csv(RP / "phased_snps.tsv", sep="\t", dtype={"chrom": str})
    logr = pd.read_csv(BINS / "in/Tumor_LogR.txt", sep="\t", index_col=0)
    bb = pd.read_csv(D2 / "data/HG008/bulk_20260613174352.tsv", sep="\t")
    bb.columns = [c.lstrip("#") for c in bb.columns]
    bb = bb.drop_duplicates(["CHR", "START", "END"])
    bb["id"] = bb.CHR.str.replace("chr", "", regex=False) + "_" + ((bb.START + bb.END) // 2).astype(str)
    blen = bb.set_index("id").eval("END - START")
    J = joint_segments(segs)
    snps["id"] = snps.chrom + "_" + snps.pos.astype(str)
    out = []
    for s in SAMPLES:
        psi = summ.loc[s, "ploidy"]
        assert summ.loc[s, "purity"] == 1
        sn = snps[snps["sample"] == s].set_index("id")
        sn = sn.assign(ba=np.where(sn.phasing == "b", 1 - sn.baf, sn.baf), R=2 ** logr.loc[sn.index, s].values,
                       w=blen.loc[sn.index].values)
        if nu is not None:
            sn["ba"] = (sn.ba - nu[s]) / (1 - 2 * nu[s])
        sn["jseg"] = locate(sn.chrom.astype(int).values, sn.pos.values, J)
        sn = sn[sn.jseg >= 0]
        out.append(pd.DataFrame(dict(sample=s, jseg=sn.jseg.values, c=sn.chrom.astype(int).values, pos=sn.pos.values,
                                     w=sn.w.values, R=sn.R.values, ba=sn.ba.values, psi=psi)))
    return pd.concat(out, ignore_index=True)


def segment_stats(g, mean="v4"):
    """(chat_a, chat_b, S (2 x 2, NaN with < 2 bins), r1 (NaN with < 3 bins), n) of the bins g of one (segment, sample)."""
    g = g.sort_values(["c", "pos"])
    n = len(g)
    psi = float(g.psi.iloc[0])
    ca_k = (g.ba * g.R * psi).values
    cb_k = ((1 - g.ba) * g.R * psi).values
    if mean == "v4":
        R, Ba = np.average(g.R, weights=g.w), np.average(g.ba, weights=g.w)
        a, b = Ba * R * psi, (1 - Ba) * R * psi
    else:
        a, b = np.average(ca_k, weights=g.w), np.average(cb_k, weights=g.w)
    S = np.cov(np.vstack([ca_k, cb_k])) if n >= 2 else np.full((2, 2), np.nan)
    r1 = np.nan
    if n >= 3:
        ea, eb = ca_k - ca_k.mean(), cb_k - cb_k.mean()
        den = (ea ** 2).sum() + (eb ** 2).sum()
        r1 = ((ea[:-1] * ea[1:]).sum() + (eb[:-1] * eb[1:]).sum()) / den if den > 0 else 0.0
    return a, b, S, r1, n


def build(inst, mean="v4", nu="noise", log=print, segment_error="independent"):
    """The copy_numbers table of the instance. nu: "noise" (the instance's noise.json), None or 0 (no correction), or
    {sample: nu_p}."""
    meta = pd.read_csv(Path(inst) / "segments_meta.tsv", sep="\t")
    seg_of = dict(zip(meta.refphase_segment, meta.segment))
    if isinstance(nu, str):
        nu = read_error_rates(inst)
    elif not nu:
        nu = None
    X = bins_table(nu)
    X = X[X.jseg.isin(seg_of)]
    rows = []
    for (s, j), g in X.groupby(["sample", "jseg"]):
        a, b, S, r1, n = segment_stats(g, mean)
        rows.append(dict(segment=seg_of[j], sample=SAMPLES.index(s), chat_a=a, chat_b=b, S=S, r1=r1, n_bins=n))
    T = pd.DataFrame(rows).sort_values(["segment", "sample"]).reset_index(drop=True)
    want = {(s, p) for s in meta.segment for p in range(len(SAMPLES))}
    have = set(zip(T.segment, T["sample"]))
    if want - have:
        raise ValueError(f"{len(want - have)} (segment, sample) without bins, e.g. {sorted(want - have)[:5]}")
    full = T.n_bins >= 3
    fallback = {}
    for p in range(len(SAMPLES)):
        Sp = np.stack([x for x, f, q in zip(T.S, full, T["sample"]) if f and q == p])
        fallback[p] = np.median(Sp, axis=0)
        assert np.all(np.linalg.eigvalsh(fallback[p]) > 0), f"median S of sample {p} not positive definite"
    out = []
    for r, f in zip(T.itertuples(), full):
        if f:
            r1 = float(np.clip(r.r1, 0.0, R1_MAX))
            n_eff = r.n_bins * (1 - r1) / (1 + r1)
            S = r.S
        else:
            r1, n_eff, S = np.nan, float(r.n_bins), fallback[r.sample]
        V = S if segment_error == "shared" else S / n_eff  # shared: one observation per segment
        out.append(dict(V=V) | dict(dict(segment=r.segment, sample=r.sample, chat_a=r.chat_a, chat_b=r.chat_b, var_a=V[0, 0],
                        var_b=V[1, 1], cov_ab=V[0, 1], n_bins=r.n_bins, n_eff=n_eff, r1=r1,
                        sd_a=np.sqrt(S[0, 0]), sd_b=np.sqrt(S[1, 1]), raw_r1=r.r1)))
    C = pd.DataFrame(out)
    # floor: no (s, p) more precise than a typical segment of its sample
    sigma2 = {p: float(np.median(np.concatenate([g.var_a[g.n_bins >= 3], g.var_b[g.n_bins >= 3]])))
              for p, g in C.groupby("sample")}
    raised = np.zeros(len(C), dtype=int)
    Vs = []
    for j, (V, p) in enumerate(zip(C.V, C["sample"])):
        w, Q = np.linalg.eigh(V)
        raised[j] = int((w < sigma2[p]).sum())
        V = (Q * np.maximum(w, sigma2[p])) @ Q.T
        Vs.append(V)
    C["var_a"] = [V[0, 0] for V in Vs]
    C["var_b"] = [V[1, 1] for V in Vs]
    C["cov_ab"] = [V[0, 1] for V in Vs]
    C["raised"] = raised
    C.attrs["sigma2"] = sigma2
    return C.drop(columns="V")


def mirrored_states(inst, C):
    """(segment, x, y, samples) of every mirror (b, a) of a state (a, b) of C_s (segments_meta.tsv) that joins C_s: in
    some sample p, (hat c^a_sp, hat c^b_sp) is nearer to (b, a) than to every state of C_s (ties: not nearer)."""
    meta = pd.read_csv(Path(inst) / "segments_meta.tsv", sep="\t")
    Cs = {int(r.segment): [tuple(int(v) for v in x.split(",")) for x in r.states.split(";")] for r in meta.itertuples()}
    rows = []
    for s, g in C.groupby("segment"):
        states = Cs[int(s)]
        X = np.array(states, dtype=float)
        add = {}
        for r in g.itertuples():
            c = np.array([r.chat_a, r.chat_b])
            dmin = np.sqrt(((X - c) ** 2).sum(1)).min()
            for a, b in states:
                m = (b, a)
                if m in states:
                    continue
                if np.hypot(c[0] - b, c[1] - a) < dmin:
                    add.setdefault(m, []).append(SAMPLES[int(r.sample)])
        for (x, y), smp in sorted(add.items()):
            rows.append(dict(segment=int(s), x=x, y=y, samples=",".join(smp)))
    return pd.DataFrame(rows, columns=["segment", "x", "y", "samples"])


CHI2_2_MEDIAN = 2.0 * np.log(2.0)


def hull_states(inst):
    """{segment: (m, 2) array} of the states of H_s: C_s (segments_meta.tsv) with the mirrored states
    (mirrored_states.tsv), their doubled states and (1, 1)."""
    meta = pd.read_csv(Path(inst) / "segments_meta.tsv", sep="\t")
    mir = pd.read_csv(Path(inst) / "mirrored_states.tsv", sep="\t")
    out = {}
    for r in meta.itertuples():
        st = {tuple(int(v) for v in x.split(",")) for x in r.states.split(";")}
        st |= {(int(m.x), int(m.y)) for m in mir[mir.segment == r.segment].itertuples()}
        st |= {(2 * a, 2 * b) for a, b in st} | {(1, 1)}
        out[int(r.segment)] = np.array(sorted(st), dtype=float)
    return out


def inside_hull(x, X, tol=1e-12):
    """x in the convex hull of the points X (2-D, full-dimensional hull; a hull of < 3 points or collinear points has
    no interior: False, and the edge distance below is exact there)."""
    from scipy.spatial import ConvexHull, QhullError
    if len(X) < 3:
        return False
    try:
        h = ConvexHull(X)
    except QhullError:
        return False
    return bool(np.all(h.equations[:, :2] @ x + h.equations[:, 2] <= tol))


def edge_r2(x, X, A):
    """min over the segments [X_i, X_j] (i <= j) of (x - h)^T A (x - h): the squared A-distance from x to the hull of X
    when x is outside it (the hull's boundary edges are among the segments; every segment lies in the hull)."""
    W = np.linalg.cholesky(A).T                      # A = W^T W
    y, Z = W @ x, X @ W.T
    i, j = np.triu_indices(len(X))
    a, d = Z[i], Z[j] - Z[i]
    dd = (d * d).sum(1)
    t = np.where(dd > 0, ((y - a) * d).sum(1) / np.where(dd > 0, dd, 1.0), 0.0)
    t = np.clip(t, 0.0, 1.0)
    e = y - a - t[:, None] * d
    return float((e * e).sum(1).min())


def tau_median(C, inst, log=print, iters=100):
    """tau_p^2 per sample by the median rule (module docstring). C: the copy_numbers table (segment, sample, chat_a,
    chat_b, var_a, var_b, cov_ab). Returns ({sample index: dict}, (len(C),) r^2 at tau = 0, (len(C),) r^2 at tau_p)."""
    H = hull_states(inst)
    x = C[["chat_a", "chat_b"]].to_numpy()
    V = np.stack([np.stack([C.var_a, C.cov_ab], -1), np.stack([C.cov_ab, C.var_b], -1)], -2)
    inside = np.array([inside_hull(x[j], H[int(s)]) for j, s in enumerate(C.segment)])
    I2 = np.eye(2)

    def r2(rows, tau2):
        return np.array([0.0 if inside[j] else edge_r2(x[j], H[int(C.segment.iat[j])], np.linalg.inv(V[j] + tau2 * I2))
                         for j in rows])

    res, r0, r1 = {}, np.zeros(len(C)), np.zeros(len(C))
    for p in sorted(C["sample"].unique()):
        rows = np.flatnonzero(C["sample"].to_numpy() == p)
        a0 = r2(rows, 0.0)
        r0[rows] = a0
        med0, fin = float(np.median(a0)), float(inside[rows].mean())
        flag = None
        if fin > 0.5:
            tau2, flag = 0.0, "more than half the (s, p) inside the hull at tau = 0: the median rule gives tau = 0"
        elif med0 <= CHI2_2_MEDIAN:
            tau2 = 0.0
        else:
            lo, hi = 0.0, 1e-4
            while np.median(r2(rows, hi)) > CHI2_2_MEDIAN:
                lo, hi = hi, 4.0 * hi
            for _ in range(iters):
                mid = 0.5 * (lo + hi)
                if np.median(r2(rows, mid)) > CHI2_2_MEDIAN:
                    lo = mid
                else:
                    hi = mid
                if hi - lo <= 1e-12 * hi:
                    break
            tau2 = hi
        a1 = r2(rows, tau2) if tau2 > 0 else a0
        r1[rows] = a1
        res[int(p)] = dict(sample=SAMPLES[int(p)], tau=float(np.sqrt(tau2)), tau2=float(tau2), inside_frac=fin,
                           median_r2_tau0=med0, median_r2_tau=float(np.median(a1)), Ls_floor_tau0=float(0.5 * a0.sum()),
                           Ls_floor_tau=float(0.5 * a1.sum()), n=int(len(rows)), flag=flag)
        log(f"tau {SAMPLES[int(p)]}: tau {np.sqrt(tau2):.4f}, inside the hull {fin:.3f}, median r2 {med0:.3f} -> "
            f"{np.median(a1):.3f}, L_s floor {0.5 * a0.sum():.1f} -> {0.5 * a1.sum():.1f}" + (f" [{flag}]" if flag else ""))
    return res, r0, r1


def main_tau(inst):
    import json
    import time
    t0 = time.time()
    log = lambda m: print(f"[{time.strftime('%H:%M:%S')} {time.time() - t0:6.0f}s] {m}", flush=True)
    inst = Path(inst)
    out, jout = inst / "copy_numbers_tau.tsv", inst / "tau.json"
    for f in (out, jout):
        if f.exists():
            sys.exit(f"{f} exists; not overwritten")
    log("rebuilding the copy_numbers table (for sigma_p) and checking it against copy_numbers.tsv")
    C = build(inst, "v4", nu="noise")
    F = pd.read_csv(inst / "copy_numbers.tsv", sep="\t").sort_values(["segment", "sample"]).reset_index(drop=True)
    C = C.sort_values(["segment", "sample"]).reset_index(drop=True)
    cols = ["chat_a", "chat_b", "var_a", "var_b", "cov_ab"]
    if not (np.array_equal(F[["segment", "sample"]], C[["segment", "sample"]])
            and np.allclose(F[cols].to_numpy(), C[cols].to_numpy(), rtol=1e-12, atol=0)):
        sys.exit("the rebuilt table differs from copy_numbers.tsv; stop")
    sigma = {int(p): float(np.sqrt(v)) for p, v in C.attrs["sigma2"].items()}
    log(f"rebuilt table = copy_numbers.tsv ({len(F)} rows); tau_p by the median rule from copy_numbers.tsv")
    res, r0, r1 = tau_median(F, inst, log=log)
    for p, d in res.items():
        d["sigma"] = sigma[p]
    T = F.copy()
    tau2 = T["sample"].map({p: d["tau2"] for p, d in res.items()}).to_numpy()
    T["var_a"] = T.var_a + tau2
    T["var_b"] = T.var_b + tau2
    T[F.columns].to_csv(out, sep="\t", index=False, float_format="%.17g")
    json.dump(dict(source="Sapling scripts/hg008_copy_numbers.py --tau median", copy_numbers=str(inst / "copy_numbers.tsv"),
                   rule="tau_p^2: median over s of r^2_sp(tau) = 2 ln 2 (median of chi^2_2), bisection; 0 if <= at tau = 0",
                   hull="C_s (segments_meta.tsv) + mirrored_states.tsv, their doubled states, (1, 1)",
                   samples=SAMPLES, tau=[res[p]["tau"] for p in sorted(res)], per_sample=[res[p] for p in sorted(res)],
                   Ls_floor_tau0=float(0.5 * r0.sum()), Ls_floor_tau=float(0.5 * r1.sum())), open(jout, "w"), indent=1)
    log(f"L_s floor (sum over (s, p) of 1/2 r^2): tau = 0 {0.5 * r0.sum():.1f}, tau_p {0.5 * r1.sum():.1f}; wrote {out}, {jout}")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("instance", help="instance directory")
    ap.add_argument("--decifer2", default=os.environ.get("DECIFER2_DIR"), required="DECIFER2_DIR" not in os.environ,
                    help="checkout of decifer2 with its data/HG008 (default $DECIFER2_DIR)")
    ap.add_argument("--hg008", default=os.environ.get("HG008_DIR"), required="HG008_DIR" not in os.environ,
                    help="HG008 data directory with ascat/bins (default $HG008_DIR)")
    ap.add_argument("--out", default=None, help="output file (default <instance>/copy_numbers.tsv)")
    ap.add_argument("--mean", choices=["v4", "bin"], default="v4")
    ap.add_argument("--nu", choices=["noise", "0"], default="noise", help="read-error rate of the BAF: noise.json or none")
    ap.add_argument("--force", action="store_true", help="overwrite copy_numbers.tsv and mirrored_states.tsv")
    ap.add_argument("--segment-error", choices=["independent", "shared"], default="independent",
                    help="independent: V_sp = S_sp / n_eff (bins carry independent errors); shared: V_sp = S_sp")
    ap.add_argument("--tau", choices=["none", "median"], default="none",
                    help="median: tau_p^2 by the median rule; writes copy_numbers_tau.tsv and tau.json only")
    a = ap.parse_args()
    set_inputs(a.decifer2, a.hg008)
    if a.tau == "median":
        return main_tau(a.instance)
    out = Path(a.out) if a.out else Path(a.instance) / "copy_numbers.tsv"
    C = build(a.instance, a.mean, nu="noise" if a.nu == "noise" else None, segment_error=a.segment_error)
    det = C.var_a * C.var_b - C.cov_ab ** 2
    npd = int(((C.var_a <= 0) | (C.var_b <= 0) | (det <= 0)).sum())
    q = [0.1, 0.25, 0.5, 0.75, 0.9]
    fb = C.n_bins < 3
    print(f"{len(C)} (segment, sample) rows, {C.segment.nunique()} segments; not positive definite: {npd}")
    print("floor sigma_p per sample: " + ", ".join(f"{SAMPLES[p]} {np.sqrt(v):.4f}" for p, v in sorted(C.attrs["sigma2"].items())))
    print(f"(s, p) with an eigenvalue raised: {int((C.raised > 0).sum())} (both eigenvalues: {int((C.raised == 2).sum())}) "
          f"of {len(C)}")
    print(f"fallback (< 3 bins): {int(fb.sum())} rows, {C[fb].segment.nunique()} segments")
    qs = lambda x: " / ".join(f"{v:.4g}" for v in np.quantile(x, q))
    print(f"quantiles {q}")
    print(f"  n (bins)       {qs(C.n_bins)}")
    print(f"  sd_a per bin   {qs(C.sd_a)}")
    print(f"  sd_b per bin   {qs(C.sd_b)}")
    print(f"  r1 (>= 3 bins) {qs(C.r1[~fb])}; raw r1 < 0: {int((C.raw_r1[~fb] < 0).sum())}, >= 0.9: {int((C.raw_r1[~fb] >= 0.9).sum())}")
    print(f"  n_eff          {qs(C.n_eff)}")
    print(f"  sqrt(var_a)    {qs(np.sqrt(C.var_a))}")
    print(f"  sqrt(var_b)    {qs(np.sqrt(C.var_b))}")
    print(f"  corr(a, b)     {qs(C.cov_ab / np.sqrt(C.var_a * C.var_b))}")
    cols = ["segment", "sample", "chat_a", "chat_b", "var_a", "var_b", "cov_ab", "n_bins", "n_eff", "r1"]
    if out.exists() and not a.force:
        sys.exit(f"{out} exists; not overwritten (--force)")
    C[cols].to_csv(out, sep="\t", index=False, float_format="%.17g")
    print(f"wrote {out}")
    Mi = mirrored_states(a.instance, C)
    mout = out.parent / "mirrored_states.tsv"
    if mout.exists() and not a.force:
        sys.exit(f"{mout} exists; not overwritten (--force)")
    Mi.to_csv(mout, sep="\t", index=False)
    print(f"mirrored states: {len(Mi)} states on {Mi.segment.nunique()} segments "
          f"(samples per state: median {Mi.samples.str.count(',').add(1).median() if len(Mi) else 0}); wrote {mout}")


if __name__ == "__main__":
    main()
