"""Vectorized drop-in for the two inner loops of DeCiFer's coordinate descent (raphael-group/decifer, Satas et al. 2021).

`decifer.new_coordinate_ascent.optimize_assignments` and `.objective` evaluate `Config.cf_to_v` and the beta log density
(scipy.stats.beta.logpdf, written out as scipy's `beta_gen._logpdf` with betaln precomputed per SNV and sample) one (SNV, state tree, SNV cluster, sample) at a time in Python. This module evaluates the same expressions over numpy
arrays: the per-(state tree, sample) constants of `Config` (d_bounds, F, the mutated-state proportion, the descendant
and multiplicity sums, lam_limit) are computed once with DeCiFer's own methods, so the arithmetic of `d_to_lam`, `v`,
the clipping, the feasibility windows (THRESHOLD = 0.05) and `compute_pdfs` (SEQERROR, EPSILON floor, -inf when
infeasible) is the same, in the same order. The sums over samples are taken over axis 0 as DeCiFer does; argmin ties
go to the first (state tree, SNV cluster) pair in DeCiFer's order. `check(...)` compares both implementations.

Only the beta model (bb is None) and DCF mode are supported, as used by scripts/hg008_decifer_run.py.

    import decifer_fast; decifer_fast.install(nca, MUTS, PURITY)   # before forking workers
"""
import numpy as np
from scipy import special as sc

THRESHOLD = 0.05
SEQERROR = 1e-40
EPSILON = -1e40
G = {}


def precompute(muts, purity):
    """Flatten every (SNV, state tree) into rows; tag configs with ._g and SNVs with ._i."""
    P = len(muts[0].a)
    rows, start, size = [], [], []
    for i, m in enumerate(muts):
        m._i = i
        start.append(len(rows))
        size.append(len(m.configs))
        for cf in m.configs:
            cf._g = len(rows)
            rows.append(cf)
    n, R = len(muts), len(rows)
    LO, HI, PM, MS, VS, F, LL = (np.zeros((P, R)) for _ in range(7))
    for g, cf in enumerate(rows):
        for s in range(P):
            lo, hi = cf.d_bounds(s)
            LO[s, g] = lo - THRESHOLD
            HI[s, g] = hi + THRESHOLD
            PM[s, g] = cf.cn_props[cf.mut_state][s]
            MS[s, g] = sum([cf.cn_props[t[:2]][s] for t in cf.other_states if t in cf.desc_set])
            VS[s, g] = sum([cf.cn_props[t[:2]][s] * t[2] for t in cf.other_states])
            F[s, g] = cf.F(s)
            LL[s, g] = cf.lam_limit(s) + THRESHOLD
    A = np.array([m.a for m in muts], float).T  # (P, n)
    D = np.array([m.d for m in muts], float).T
    owner = np.repeat(np.arange(n), size)
    A1, B1 = A + 1, (D - A) + 1  # DeCiFer's beta parameters a + 1, (d - a) + 1
    BL = sc.betaln(A1, B1)
    G.update(P=P, n=n, R=R, rows=rows, LO=LO, HI=HI, PM=PM, MS=MS, VS=VS, F=F, LL=LL, A1=A1, B1=B1, BL=BL, owner=owner,
             start=np.array(start), size=np.array(size), purity=purity)


def _logp(c, g, idx_mut, srows=slice(None)):
    """log density per (sample, row[, cluster]) for DCF c broadcast against rows g; -inf where infeasible."""
    LO, HI, PM, MS, VS, F, LL = (G[k][srows][:, g] for k in ("LO", "HI", "PM", "MS", "VS", "F", "LL"))
    if c.ndim == 3:  # (P, 1, K)
        LO, HI, PM, MS, VS, F, LL = (x[:, :, None] for x in (LO, HI, PM, MS, VS, F, LL))
    ok = (LO <= c) & (c <= HI)
    with np.errstate(divide="ignore", invalid="ignore"):
        lam = np.where(PM == 0, 0.0, (c - MS) / PM)
        v = (1.0 / F) * (PM * lam + VS)
    ok &= (lam > -THRESHOLD) & (lam < LL)
    v = np.where(v < 0, 0.0, np.where(v > 1, 1.0, v))
    v = np.clip(v, SEQERROR, 1.0 - SEQERROR)
    a = G["A1"][srows][:, idx_mut]
    b = G["B1"][srows][:, idx_mut]
    bl = G["BL"][srows][:, idx_mut]
    if c.ndim == 3:
        a, b, bl = a[:, :, None], b[:, :, None], bl[:, :, None]
    # scipy.stats.beta.logpdf(v, a, b) for 0 < v < 1: _logpdf(v, a, b) - log(scale 1)
    lp = sc.xlog1py(b - 1.0, -v) + sc.xlogy(a - 1.0, v)
    lp -= bl
    lp = np.where(lp < EPSILON, EPSILON, lp)
    return np.where(ok, lp, -np.inf)


def optimize_assignments(mutations, C, num_samples, num_clusters, bb, last=False, chunk=2000):
    assert bb is None
    K = num_clusters
    Cm = np.array([[float(x) for x in C[s]] for s in range(num_samples)])[:, None, :]  # (P, 1, K)
    vals = []
    for i0 in range(0, len(mutations), chunk):
        ms = mutations[i0:i0 + chunk]
        idx = np.array([m._i for m in ms])
        st, sz = G["start"][idx], G["size"][idx]
        g = np.concatenate([np.arange(a, a + b) for a, b in zip(st, sz)])
        owner = np.repeat(np.arange(len(ms)), sz)
        lp = _logp(Cm, g, idx[owner])  # (P, rows, K)
        obj = -np.sum(lp, axis=0)  # (rows, K), as DeCiFer: sum over samples on axis 0
        flat = obj.ravel()
        seg = np.concatenate([[0], np.cumsum(sz * K)[:-1]])
        mins = np.minimum.reduceat(flat, seg)
        pos = np.arange(flat.size)
        hit = np.where(flat == np.repeat(mins, sz * K), pos, flat.size)
        best = np.minimum.reduceat(hit, seg) - seg
        assert np.all(mins < np.inf), "A mutation cannot be assigned to any cluster"
        for m, b, v in zip(ms, best, mins):
            m.assigned_config = m.configs[b // K]
            m.assigned_cluster = int(b % K)
            vals.append(float(v))
    return mutations, sum(vals)


_CACHE = {"muti": None}


def objective(ci, muti, sample, bb):
    assert bb is None
    if _CACHE["muti"] is not muti or _CACHE["sample"] != sample:
        idx = np.array([m._i for m in muti])
        g = np.array([m.assigned_config._g for m in muti])
        _CACHE.update(muti=muti, sample=sample, idx=idx, g=g)
    lp = _logp(np.float64(ci), _CACHE["g"], _CACHE["idx"], slice(sample, sample + 1))[0]
    return -EPSILON if np.any(np.isneginf(lp)) else -np.sum(lp)


def _groups(mutations, num_clusters):
    """The SNVs of each SNV cluster in input order (DeCiFer's list(filter(...)) per cluster and sample)."""
    gr = [[] for _ in range(num_clusters)]
    for m in mutations:
        gr[m.assigned_cluster].append(m)
    return gr


def optimize_cluster_centers(mutations, num_samples, C_old, V_old, num_clusters, bb, purity):
    """decifer.new_coordinate_ascent.optimize_cluster_centers with the SNVs grouped once; same calls, same order
    (including the np.random.uniform draws for empty free SNV clusters)."""
    from scipy.optimize import minimize_scalar
    TOL = 1e-03
    gr = _groups(mutations, num_clusters)

    def minim(muti, sam):
        return min(minimize_scalar(objective, args=(muti, sam, bb), method="bounded", bounds=[0, purity[sam]],
                                   options={"xatol": TOL}).x, purity[sam])

    def getmi(muti, sam, x):
        return (x, objective(x, muti, sam, bb) if len(muti) > 0 else 0.0)

    def obj_i(muti, sam, i):
        if i < 2 + num_samples:
            if i in {0, 1}:
                return getmi(muti, sam, 0.0 if i == 0 else purity[sam])
            return getmi(muti, sam, minim(muti, sam) if (i - 2) == sam and len(muti) > 0 else 0.0)
        return getmi(muti, sam, minim(muti, sam) if len(muti) > 0 else np.random.uniform(low=0.0, high=purity[sam]))

    def selec(sam, i, R):
        return (C_old[sam][i], V_old[sam][i]) if V_old[sam][i] < R[1] else R

    R_new = [[selec(sam, i, obj_i(gr[i], sam, i)) for i in range(num_clusters)] for sam in range(num_samples)]
    C_new, V_new = map(list, zip(*[map(list, zip(*r)) for r in R_new]))
    return C_new, V_new, sum(el for r in V_new for el in r)


def update_objs(C, mutations, num_samples, num_clusters, bb):
    gr = _groups(mutations, num_clusters)
    return [[objective(C[sam][i], gr[i], sam, bb) if len(gr[i]) > 0 else 0.0 for i in range(num_clusters)]
            for sam in range(num_samples)]


def check_centers(nca, muts, P, K, purity, seed=0, nmax=3000):
    """DeCiFer's update_objs + optimize_cluster_centers (with this module's objective) vs this module's; returns
    (max |C diff|, max |V diff|, |objective diff|)."""
    from copy import deepcopy
    rng = np.random.RandomState(seed)
    C = [[0.0, purity[s]] + [purity[s] if t == s else 0.0 for t in range(P)]
         + list(rng.uniform(0, purity[s], K - 2 - P)) for s in range(P)]
    ms = deepcopy(muts[:nmax])
    optimize_assignments(ms, C, P, K, None)
    saved = nca.objective
    nca.objective = objective
    try:
        np.random.seed(seed)
        V1 = nca.update_objs(C, ms, P, K, None)
        C1, W1, o1 = nca.optimize_cluster_centers(ms, P, C, V1, K, None, purity)
    finally:
        nca.objective = saved
    np.random.seed(seed)
    V2 = update_objs(C, ms, P, K, None)
    C2, W2, o2 = optimize_cluster_centers(ms, P, C, V2, K, None, purity)
    dc = max(abs(a - b) for r1, r2 in zip(C1, C2) for a, b in zip(r1, r2))
    dv = max(abs(a - b) for r1, r2 in zip(W1, W2) for a, b in zip(r1, r2))
    return dc, dv, abs(o1 - o2)


def install(nca, muts, purity):
    precompute(muts, purity)
    nca.objective = objective
    nca.optimize_assignments = optimize_assignments
    nca.optimize_cluster_centers = optimize_cluster_centers
    nca.update_objs = update_objs


def check(nca_orig_assign, nca_orig_objective, muts, P, K, purity, seed=0, nmax=3000):
    """Compare with DeCiFer's own functions on random centers; returns (max |obj diff|, assignment mismatches)."""
    from copy import deepcopy
    rng = np.random.RandomState(seed)
    C = [[0.0, purity[s]] + [purity[s] if t == s else 0.0 for t in range(P)]
         + list(rng.uniform(0, purity[s], K - 2 - P)) for s in range(P)]
    m1 = deepcopy(muts[:nmax])
    m2 = deepcopy(muts[:nmax])
    _, o1 = nca_orig_assign(m1, C, P, K, None)
    _, o2 = optimize_assignments(m2, C, P, K, None)
    mis = sum((a.assigned_cluster != b.assigned_cluster) or (a.configs.index(a.assigned_config) !=
                                                             b.configs.index(b.assigned_config)) for a, b in zip(m1, m2))
    dobj = []
    for s in range(P):
        for k in range(K):
            mu = [m for m in m1 if m.assigned_cluster == k]
            if mu:
                x = rng.uniform(0, purity[s])
                dobj.append(abs(nca_orig_objective(x, mu, s, None) - objective(x, mu, s, None)))
    return abs(o1 - o2), mis, max(dobj)
