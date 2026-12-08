"""HG008 SNV clusters from colony-state patterns, refined by bulk fractions.

~/miniforge3/envs/decifer/bin/python scripts/hg008_pattern_clusters.py --instance DIR --pattern-instance DIR2 --work DIR3

Inputs: DIR/{snvs.tsv, cn.tsv, noise.json} (an instance written by hg008_instance.py --snv-filter binom or derived from
one), read-error rate ν.
ĉ_ps is the mean copy number of the call 𝛍_s in sample p, sum of fraction (x + y). Multiplicity follows the call's
mixture: an SNV on allele A (x or y) with j mutated copies has min(j, a_k) of them in state k, so its effective
multiplicity in p is m̄ = sum_k μ_k min(j, a_k), j = 1..max_k a_k, over the alleles with mean copies sum_k μ_k a_k >= 1/2
(the larger one if neither); one m̄ per (SNV, sample), chosen by likelihood. On a single-state call m̄ is the integer m.
Read loss as Sapling-CN's read_counts_loss (sapling/cn/grow.py): binomial with t = ν + (1 - 2ν) q, q = min(m̄ f / ĉ, 1).

1. Colony states per (SNV i, colony c), the tests of rule 3 of the filter at its per-test level a3 (--n-rule3):
   "absent" rejected: P(V >= v | d, ν) < a3; "floor" rejected: P(V <= v | d, p0) < a3, p0 = ν + (1 - 2ν)(1/2)/ĉ.
   A = floor rejected only, F = absent rejected only, L = both rejected, U = neither (both nulls plausible).
   Loss: an A in colony c becomes U when c has lost an allele that the colonies carrying the SNV still have: for allele
   x (or y), the call's mean copies sum mu * x < 1/2 in c and the median over the SNV's F/L colonies is >= 1/2. That
   (SNV, colony) entry is then missing data in every likelihood below (read log-likelihood 0): the SNV may have been on
   the lost allele, and Sapling-CN models the loss, so a loss must not split an SNV cluster.
   Admixed calls are not skipped: ĉ is the call's mean copy number.
2. Bulk presence per (SNV, bulk p): present (1) by the filter's presence test, P(V >= v | d, ν) < a2 (rule 2's level,
   --n-presence); absent (0) when P(V >= v | d, ν) >= a3 and the floor is rejected at a3; U otherwise (no reads beyond
   read error at the presence level but some at the per-test level, or both nulls plausible at low depth).
3. Pattern = 8 colony states | 6 bulk presences. SNVs without U keep their pattern (determined); an SNV with U entries
   takes the most populous determined pattern that matches it on every non-U entry; if none matches, its U entries are
   resolved by likelihood (colony: A at VAF ν vs F at VAF 1/ĉ, m = 1; bulk: present if P(V >= v | d, ν) < a3).
4. Consistency: per pair of patterns, the colony sets {F or L} are nested or disjoint; incompatible pairs are listed.
5. Within a pattern: a binomial read-error mixture over the dimensions = bulks present in the pattern + L colonies;
   component fraction f_kb on a grid (FGRID), each SNV choosing its multiplicity per sample; EM with --restarts
   k-means++ starts; the number of components K = 1, 2, ... by BIC (-2 LL + (K B + K - 1) log n), stopping after two
   K without improvement (cap --kmax).
6. Each SNV cluster then carries a fraction per bulk (all 6, MLE on its SNVs), per L colony (MLE), 0 in its A colonies,
   and in its F colonies a per-SNV fraction profiled over [1/2, 1] ("at or above the floor": 1/2 is one mutated copy of
   two after a doubling the call does not show; a fixed 1 made doubled colonies' F SNVs prefer free-fraction SNV
   clusters). Smallest first, an SNV cluster k is kept only if BIC prefers it over reassigning its SNVs to their best other
   SNV cluster (by likelihood + log share) with the receiving SNV clusters refit: keep iff 2 (LL_keep - LL_reassign) >
   p_k log N, LL the classification log-likelihood (log shares included), p_k = 6 + (L colonies) + 1, N all SNVs.
   Passes repeat until no SNV cluster is reassigned.
7. Writes DIR/clusters_pattern.tsv (snv, cluster), DIR/clusters_pattern_summary.tsv (pattern, size, MLE fraction per
   sample with free fraction in every sample), DIR2/ (symlinks to DIR's files, clusters.tsv = the pattern SNV clusters),
   DIR3/pattern_snvs.tsv (per SNV: states, own and assigned pattern, step-5 and final SNV cluster), DIR3/build.log.
"""
import argparse
import json
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.special import logsumexp
from scipy.stats import binom

SAMPLES = ["p2", "p13", "p21", "p23", "p41", "p100", "2D6", "2E6", "3E4", "SC6", "SC9", "SC14", "SC24", "SC28"]
BULKS = SAMPLES[:6]
COLONIES = SAMPLES[6:]
NB, NC = len(BULKS), len(COLONIES)
FGRID = np.unique(np.concatenate([np.arange(0, 0.1, 0.001), np.arange(0.1, 1.0 + 1e-9, 0.005)]))
T0 = time.time()


def log(msg):
    print(f"[{time.time() - T0:7.1f}s] {msg}", flush=True)


class Data:
    def __init__(self, inst):
        s = pd.read_csv(inst / "snvs.tsv", sep="\t")
        self.V = s.pivot(index="snv", columns="sample", values="variant").to_numpy()
        self.D = s.pivot(index="snv", columns="sample", values="total").to_numpy()
        self.snv = np.sort(s.snv.unique())
        self.seg = s.groupby("snv").segment.first().loc[self.snv].to_numpy()
        cn = pd.read_csv(inst / "cn.tsv", sep="\t")
        cn = cn[cn.fraction > 0].assign(c=lambda t: (t.x + t.y) * t.fraction, mx=lambda t: t[["x", "y"]].max(axis=1))
        g = cn.groupby(["segment", "sample"])
        chat = g.c.sum().unstack().reindex(columns=range(len(SAMPLES)))
        mmax = g.mx.max().unstack().reindex(columns=range(len(SAMPLES)))
        self.chat = chat.loc[self.seg].to_numpy()
        self.mmax = np.maximum(mmax.loc[self.seg].to_numpy(), 1).astype(int)
        assert np.isfinite(self.chat).all() and (self.chat > 0).all()
        self.nu = float(json.load(open(inst / "noise.json"))["error_rate"])
        self.n = len(self.snv)
        cn = cn.assign(ax=cn.x * cn.fraction, ay=cn.y * cn.fraction)
        self.ax = cn.groupby(["segment", "sample"]).ax.sum().unstack().loc[self.seg].to_numpy()
        self.ay = cn.groupby(["segment", "sample"]).ay.sum().unstack().loc[self.seg].to_numpy()
        self.miss = np.zeros((self.n, len(SAMPLES)), bool)       # set in states(): colony A on a lost allele
        cand = {}
        for (sg, p), t in cn.groupby(["segment", "sample"]):
            mu, al = t.fraction.to_numpy(), {"x": t.x.to_numpy(), "y": t.y.to_numpy()}
            mean = {k: float((mu * a).sum()) for k, a in al.items()}
            use = [k for k in al if mean[k] >= 0.5] or [max(mean, key=mean.get)]
            cand[(sg, p)] = sorted({round(float((mu * np.minimum(j, al[k])).sum()), 6)
                                    for k in use for j in range(1, int(al[k].max()) + 1)} - {0.0})
        K = max(len(v) for v in cand.values())
        tab = {k: np.array(v + [np.nan] * (K - len(v))) for k, v in cand.items()}
        self.mbar = np.stack([np.stack([tab[(sg, p)] for p in range(len(SAMPLES))]) for sg in self.seg])  # (n, P, K)

    def ll(self, rows, p, f):
        """Read log-likelihood of SNVs `rows` in sample p at fraction f (scalar or per-row), best multiplicity."""
        v, d, c = self.V[rows, p], self.D[rows, p], self.chat[rows, p]
        f = np.broadcast_to(np.asarray(f, float), v.shape)
        best = np.full(v.shape, -np.inf)
        for kk in range(self.mbar.shape[2]):
            m = self.mbar[rows, p, kk]
            q = np.minimum(np.nan_to_num(m) * f / c, 1.0)
            t = self.nu + (1 - 2 * self.nu) * q
            x = v * np.log(t) + (d - v) * np.log1p(-t)
            best = np.where(np.isfinite(m), np.maximum(best, x), best)
        return np.where(self.miss[rows, p], 0.0, best)

    def ll_grid(self, rows, p):
        """(len(rows), len(FGRID)) read log-likelihood on the fraction grid, best multiplicity per entry."""
        v, d = self.V[rows, p][:, None], self.D[rows, p][:, None]
        c = self.chat[rows, p][:, None]
        best = np.full((len(rows), len(FGRID)), -np.inf)
        for kk in range(self.mbar.shape[2]):
            m = self.mbar[rows, p, kk][:, None]
            q = np.minimum(np.nan_to_num(m) * FGRID[None, :] / c, 1.0)
            t = self.nu + (1 - 2 * self.nu) * q
            x = v * np.log(t) + (d - v) * np.log1p(-t)
            best = np.where(np.isfinite(m), np.maximum(best, x), best)
        best[self.miss[rows, p]] = 0.0
        return best


# ------------------------------------------------------------------ steps 1-2

def states(dt, a2, a3):
    V, D, nu = dt.V, dt.D, dt.nu
    p0 = nu + (1 - 2 * nu) * 0.5 / dt.chat
    p_abs = binom.sf(V - 1, D, nu)
    floor_rej = binom.cdf(V, D, p0) < a3
    ca, cf = p_abs[:, NB:] < a3, floor_rej[:, NB:]
    col = np.where(ca & ~cf, "F", np.where(~ca & cf, "A", np.where(ca & cf, "L", "U")))
    car = (col == "F") | (col == "L")
    with np.errstate(all="ignore"):
        import warnings
        warnings.simplefilter("ignore", RuntimeWarning)
        mx = np.nanmedian(np.where(car, dt.ax[:, NB:], np.nan), axis=1)[:, None]
        my = np.nanmedian(np.where(car, dt.ay[:, NB:], np.nan), axis=1)[:, None]
    lost = (col == "A") & (((dt.ax[:, NB:] < 0.5) & (mx >= 0.5)) | ((dt.ay[:, NB:] < 0.5) & (my >= 0.5)))
    dt.miss[:, NB:] = lost
    col = np.where(lost, "U", col)
    pb, fb = p_abs[:, :NB], floor_rej[:, :NB]
    blk = np.where(pb < a2, "1", np.where((pb >= a3) & fb, "0", "U"))
    return col, blk, p_abs


def pattern_strings(col, blk):
    return np.array(["".join(c) + "|" + "".join(b) for c, b in zip(col, blk)])


def assign_patterns(dt, col, blk, p_abs, a3):
    own = pattern_strings(col, blk)
    hasU = np.char.find(own, "U") >= 0
    det = pd.Series(own[~hasU]).value_counts()
    detp = np.array([list(x) for x in det.index])            # (patterns, 15) chars incl. '|'
    assigned, how = own.copy(), np.where(hasU, "", "determined").astype(object)
    for i in np.flatnonzero(hasU):
        a = np.array(list(own[i]))
        known = a != "U"
        ok = (detp[:, known] == a[known]).all(1)
        if ok.any():
            assigned[i] = det.index[np.flatnonzero(ok)[0]]   # value_counts is sorted by count
            how[i] = "U_to_compatible"
        else:
            r = a.copy()
            for j in range(NC):
                if r[j] == "U":
                    p = NB + j
                    la = dt.ll(np.array([i]), p, 0.0)[0]
                    lf = dt.ll(np.array([i]), p, 1.0)[0]
                    r[j] = "A" if la >= lf else "F"
            for j in range(NB):
                if r[NC + 1 + j] == "U":
                    r[NC + 1 + j] = "1" if p_abs[i, j] < a3 else "0"
            assigned[i] = "".join(r)
            how[i] = "U_resolved"
    return own, assigned, how


def consistency(assigned, out_lines):
    cnt = pd.Series(assigned).value_counts()
    sets = {p: frozenset(j for j in range(NC) if p[j] in "FL") for p in cnt.index}
    bad = []
    pats = list(cnt.index)
    for x in range(len(pats)):
        for y in range(x + 1, len(pats)):
            A, B = sets[pats[x]], sets[pats[y]]
            if A & B and not (A <= B or B <= A):
                bad.append((pats[x], int(cnt[pats[x]]), pats[y], int(cnt[pats[y]]), min(cnt[pats[x]], cnt[pats[y]])))
    bad = pd.DataFrame(bad, columns=["pattern_a", "n_a", "pattern_b", "n_b", "min_n"]).sort_values("min_n", ascending=False)
    # colony-level view: distinct colony sets
    cs = pd.Series([",".join(COLONIES[j] for j in sorted(sets[p])) or "-" for p in assigned]).value_counts()
    return bad, cs


# ------------------------------------------------------------------ step 5

def em(Gs, K, rng, restarts, maxit=500, tol=1e-7):
    """Binomial mixture on grids Gs (list of n x G arrays, one per dimension). Returns (LL, centers idx K x B, r)."""
    n, B = Gs[0].shape[0], len(Gs)
    x = np.stack([G.argmax(1) for G in Gs], 1)                # per-SNV best grid index per dimension
    best = None
    for _ in range(restarts):
        # k-means++ on the per-SNV best fractions
        fx = FGRID[x]
        cen = [rng.integers(n)]
        for _k in range(1, K):
            d2 = np.min([((fx - fx[c]) ** 2).sum(1) for c in cen], axis=0)
            if d2.sum() <= 0:
                cen.append(rng.integers(n))
            else:
                cen.append(rng.choice(n, p=d2 / d2.sum()))
        C = x[cen].copy()                                     # K x B grid indices
        pi = np.full(K, 1.0 / K)
        prev = -np.inf
        for it in range(maxit):
            L = np.zeros((n, K))
            for b, G in enumerate(Gs):
                L += G[:, C[:, b]]
            L += np.log(np.maximum(pi, 1e-300))[None, :]
            tot = logsumexp(L, axis=1)
            ll = float(tot.sum())
            r = np.exp(L - tot[:, None])
            pi = r.mean(0)
            for b, G in enumerate(Gs):
                C[:, b] = (r.T @ G).argmax(1)
            if ll - prev < tol * abs(ll):
                break
            prev = ll
        if best is None or ll > best[0]:
            best = (ll, C.copy(), r)
    return best


def split_pattern(dt, rows, dims, rng, restarts, kmax):
    """Step 5 on one pattern. Returns (labels 0.., chosen K, BIC table)."""
    n = len(rows)
    if not dims or n < 2:
        return np.zeros(n, int), 1, []
    Gs = [dt.ll_grid(rows, p) for p in dims]
    B = len(dims)
    tab, best, worse = [], None, 0
    for K in range(1, min(kmax, n) + 1):
        ll, C, r = em(Gs, K, rng, restarts if K > 1 else 1)
        bic = -2 * ll + (K * B + K - 1) * np.log(n)
        tab.append((K, ll, bic))
        if best is None or bic < best[0]:
            best, worse = (bic, K, r), 0
        else:
            worse += 1
            if worse >= 2:
                break
    lab = best[2].argmax(1)
    _, lab = np.unique(lab, return_inverse=True)
    return lab, best[1], tab


# ------------------------------------------------------------------ step 6

class Model:
    """SNV clusters with patterns, fitted fractions (bulks + L colonies), and the SNV x cluster log-likelihood."""

    def __init__(self, dt, labels, patterns):
        self.dt, self.N = dt, dt.n
        self.lab = labels.copy()
        self.pat = dict(patterns)                             # cluster -> pattern string
        self.frac = {}
        self.LL = {}
        # F colony: the SNV is at or above the floor in every cell (the state test), so its fraction is profiled per
        # SNV over [1/2, 1] (1/2: one mutated copy of two after a doubling the call does not show); not modelled further
        rows = np.arange(self.N)
        hi = FGRID[FGRID >= 0.5]
        self.FPROF = np.stack([np.max([dt.ll(rows, NB + j, f) for f in hi], axis=0) for j in range(NC)], 1)
        log("  step 6: F-colony profile likelihoods ready")
        for k in self.pat:
            self.refit(k, np.flatnonzero(self.lab == k))

    def free_samples(self, k):
        p = self.pat[k]
        return list(range(NB)) + [NB + j for j in range(NC) if p[j] == "L"]

    def fractions_for(self, k, rows):
        p = self.pat[k]
        f = np.zeros(len(SAMPLES))
        for j in range(NC):
            f[NB + j] = -1.0 if p[j] == "F" else 0.0          # -1: profiled over [1/2, 1] (FPROF)
        for s in self.free_samples(k):
            f[s] = FGRID[self.dt.ll_grid(rows, s).sum(0).argmax()] if len(rows) else 0.0
        return f

    def ll_all(self, f, rows=None):
        rows = np.arange(self.N) if rows is None else rows
        return sum(self.FPROF[rows, s - NB] if f[s] < 0 else self.dt.ll(rows, s, f[s]) for s in range(len(SAMPLES)))

    def refit(self, k, rows):
        self.frac[k] = self.fractions_for(k, rows)
        self.LL[k] = self.ll_all(self.frac[k])

    def sizes(self):
        return pd.Series(self.lab).value_counts()

    def class_ll(self, lab=None, LL=None):
        lab = self.lab if lab is None else lab
        LL = self.LL if LL is None else LL
        tot = 0.0
        for k, c in pd.Series(lab).value_counts().items():
            rows = np.flatnonzero(lab == k)
            tot += c * np.log(c / self.N) + LL[k][rows].sum()
        return tot

    def test_reassign(self, k):
        """BIC test of SNV cluster k; applies the reassignment if BIC prefers it. Returns (reassigned, info)."""
        rows = np.flatnonzero(self.lab == k)
        others = [j for j in self.pat if j != k and (self.lab == j).any()]
        if not others:
            return False, None
        sz = self.sizes()
        score = np.stack([self.LL[j][rows] + np.log(sz[j] / self.N) for j in others], 1)
        tgt = np.array(others)[score.argmax(1)]
        before = self.class_ll()
        lab2 = self.lab.copy()
        lab2[rows] = tgt
        LL2 = dict(self.LL)
        frac2 = {}
        for j in np.unique(tgt):
            r = np.flatnonzero(lab2 == j)
            frac2[j] = self.fractions_for(j, r)
            LL2[j] = self.ll_all(frac2[j])
        del LL2[k]
        after = self.class_ll(lab2, LL2)
        pk = len(self.free_samples(k)) + 1
        keep = 2 * (before - after) > pk * np.log(self.N)
        info = dict(cluster=k, pattern=self.pat[k], n=len(rows), dLL=before - after, penalty=pk * np.log(self.N) / 2,
                    targets=dict(pd.Series(tgt).value_counts()), kept=bool(keep))
        if not keep:
            self.lab = lab2
            for j in frac2:
                self.frac[j], self.LL[j] = frac2[j], LL2[j]
            del self.frac[k], self.LL[k]
        return (not keep), info


# ------------------------------------------------------------------ main

def main():
    ap = argparse.ArgumentParser(description=(__doc__ or "").splitlines()[0])
    ap.add_argument("--instance", required=True)
    ap.add_argument("--pattern-instance", required=True, help="directory with symlinks + clusters.tsv")
    ap.add_argument("--work", required=True, help="per-SNV table and log")
    ap.add_argument("--alpha", type=float, default=0.05)
    ap.add_argument("--n-presence", type=int, default=46060, help="SNVs tested by rule 2 of the filter")
    ap.add_argument("--n-rule3", type=int, default=27057, help="SNVs tested by rule 3 of the filter")
    ap.add_argument("--restarts", type=int, default=4)
    ap.add_argument("--kmax", type=int, default=12)
    ap.add_argument("--seed", type=int, default=1)
    a = ap.parse_args()
    inst, work = Path(a.instance), Path(a.work)
    work.mkdir(parents=True, exist_ok=True)
    rng = np.random.default_rng(a.seed)
    a2 = a.alpha / (a.n_presence * len(SAMPLES))
    a3 = float(np.sqrt(a.alpha / (NC * (NC - 1) // 2 * a.n_rule3)))
    dt = Data(inst)
    log(f"{dt.n} SNVs; nu = {dt.nu:.4e}; levels: presence a2 = {a2:.3e} (rule 2), per-test a3 = {a3:.3e} (rule 3)")

    col, blk, p_abs = states(dt, a2, a3)
    log(f"  loss: colony A on an allele lost relative to the SNV's colonies -> U (missing): {int(dt.miss.sum())} (SNV, colony) entries, "
        f"{int(dt.miss.any(1).sum())} SNVs")
    for j, c in enumerate(COLONIES):
        log(f"  {c}: " + ", ".join(f"{s} {int((col[:, j] == s).sum())}" for s in "AFLU"))
    for j, b in enumerate(BULKS):
        log(f"  {b}: " + ", ".join(f"{s} {int((blk[:, j] == s).sum())}" for s in "10U"))
    own, assigned, how = assign_patterns(dt, col, blk, p_abs, a3)
    hc = pd.Series(how).value_counts()
    ndet = pd.Series(own[how == "determined"]).nunique()
    log(f"step 3: determined SNVs {hc.get('determined', 0)} in {ndet} patterns; with U: to a compatible pattern "
        f"{hc.get('U_to_compatible', 0)}, resolved by likelihood {hc.get('U_resolved', 0)}; "
        f"patterns after assignment {len(set(assigned))}")
    ucol = (col == "U").any(1)
    ublk = (blk == "U").any(1)
    log(f"  SNVs with a colony U {int(ucol.sum())}, with a bulk U {int(ublk.sum())}")
    cnt = pd.Series(assigned).value_counts()
    log("  largest patterns: " + "; ".join(f"{p} {c}" for p, c in cnt.head(30).items()))

    bad, cs = consistency(assigned, None)
    bad.to_csv(work / "incompatible_pairs.tsv", sep="\t", index=False)
    log(f"step 4: {len(bad)} incompatible pattern pairs (colony sets of F/L overlapping, not nested); "
        f"with both >= 50 SNVs: {int((bad.min_n >= 50).sum())}, >= 20: {int((bad.min_n >= 20).sum())}")
    log("  top: " + "; ".join(f"{r.pattern_a}({r.n_a}) x {r.pattern_b}({r.n_b})" for r in bad.head(12).itertuples()))
    log("  colony sets {F,L}: " + "; ".join(f"{k} {v}" for k, v in cs.head(25).items()))

    # step 5
    lab5 = np.full(dt.n, -1)
    pats = {}
    k0 = 0
    rows5 = []
    for p, c in cnt.items():
        rows = np.flatnonzero(assigned == p)
        dims = [j for j in range(NB) if p[NC + 1 + j] == "1"] + [NB + j for j in range(NC) if p[j] == "L"]
        lab, K, tab = split_pattern(dt, rows, dims, rng, a.restarts, a.kmax)
        for k in range(K):
            pats[k0 + k] = p
        lab5[rows] = k0 + lab
        rows5.append(dict(pattern=p, n=c, dims=",".join(SAMPLES[s] for s in dims), K=K,
                          bic=";".join(f"{t[0]}:{t[2]:.1f}" for t in tab)))
        if c >= 50 or K > 1:
            log(f"  step 5: {p} n={c} dims [{','.join(SAMPLES[s] for s in dims)}] K={K} sizes "
                f"{np.bincount(lab).tolist()}")
        k0 += K
    pd.DataFrame(rows5).to_csv(work / "step5_patterns.tsv", sep="\t", index=False)
    log(f"step 5: {k0} SNV clusters from {len(cnt)} patterns")

    # step 6
    mdl = Model(dt, lab5, pats)
    log("step 6: model built")
    tests = []
    passes = 0
    while True:
        passes += 1
        changed = 0
        for k in mdl.sizes().sort_values(kind="stable").index.tolist():
            if not (mdl.lab == k).any():
                continue
            moved, info = mdl.test_reassign(k)
            if info:
                info["pass"] = passes
                tests.append(info)
                if len(tests) % 50 == 0:
                    log(f"    {len(tests)} tests; last: cluster {k} n={info['n']} dLL={info['dLL']:.1f} "
                        f"kept={info['kept']}")
            changed += moved
        log(f"  pass {passes}: reassigned {changed} SNV clusters; now {len(mdl.sizes())}")
        if changed == 0:
            break
    tt = pd.DataFrame(tests)
    tt.to_csv(work / "step6_tests.tsv", sep="\t", index=False)
    re = tt[~tt.kept]
    log(f"step 6: {len(re)} SNV clusters reassigned ({int(re.n.sum()) if len(re) else 0} SNVs); "
        f"{len(mdl.sizes())} SNV clusters remain")

    # relabel by size
    sz = mdl.sizes()
    order = sz.index.tolist()
    new = {k: i for i, k in enumerate(order)}
    final = np.array([new[k] for k in mdl.lab])
    out = pd.DataFrame({"snv": dt.snv, "cluster": final})
    out.to_csv(inst / "clusters_pattern.tsv", sep="\t", index=False)
    summ = []
    for k in order:
        rows = np.flatnonzero(mdl.lab == k)
        fr = [FGRID[dt.ll_grid(rows, s).sum(0).argmax()] for s in range(len(SAMPLES))]
        summ.append(dict(cluster=new[k], pattern=mdl.pat[k], n_snvs=len(rows),
                         n_own_pattern=int((assigned[rows] == mdl.pat[k]).sum()),
                         n_from_U=int((how[rows] != "determined").sum()), **dict(zip(SAMPLES, fr))))
    summ = pd.DataFrame(summ)
    summ.to_csv(inst / "clusters_pattern_summary.tsv", sep="\t", index=False, float_format="%.3f")
    pd.set_option("display.width", 250)
    pd.set_option("display.max_rows", 500)
    log("final SNV clusters:\n" + summ.round(3).to_string(index=False))
    tab = pd.DataFrame({"snv": dt.snv, "colony_states": ["".join(r) for r in col],
                        "bulk_presence": ["".join(r) for r in blk], "own_pattern": own, "pattern": assigned,
                        "how": how, "cluster_step5": lab5, "cluster": final,
                        "cluster_pattern": [mdl.pat[k] for k in mdl.lab]})
    tab.to_csv(work / "pattern_snvs.tsv", sep="\t", index=False)

    # pattern instance: symlinks + clusters.tsv
    pi = Path(a.pattern_instance)
    pi.mkdir(parents=True, exist_ok=True)
    for f in inst.iterdir():
        if f.name in ("clusters.tsv",) or f.is_dir():
            continue
        dst = pi / f.name
        if not dst.exists():
            dst.symlink_to(f.resolve())
    out.to_csv(pi / "clusters.tsv", sep="\t", index=False)
    log(f"wrote {inst / 'clusters_pattern.tsv'}, {inst / 'clusters_pattern_summary.tsv'}, {pi}/clusters.tsv, "
        f"{work / 'pattern_snvs.tsv'}")


if __name__ == "__main__":
    sys.exit(main())
