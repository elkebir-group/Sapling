"""Frequency filter on polishing moves: drop trees whose clone order cannot fit the cellular
prevalences of the SNV clusters estimated from the reads.

Bounds (prevalence_bounds). For an SNV i of cluster c introduced on the edge into clone w,
E[v_ip / d_ip] = F_ip / chat_{p,s} with F_ip = sum_{v below w} u_pv m_iv, and 0 <= m_iv <= A_s, the
largest allele copy number among the called states of its segment s (and (1,1)), with
m_iw >= 1. So F_ip <= A_s f_wp: f_wp >= F_ip / A_s (a lower bound on the clone frequency f_wp).
On a segment whose only non-normal called state B has both alleles >= 1 ("single gain"),
no allele count ever decreases, so m_iv >= 1 below w and F_ip >= f_wp (an upper bound). Both
hold for any tree whose states come from the calls, so they hold for the true tree.

Per (cluster c, segment s, sample p) the reads are pooled, g = sum v / sum d, and the
one-sided Wilson score limits g_lo, g_hi of the VAF are taken with the effective depth
sum d / phi, phi >= 1 the overdispersion of the group (Pearson chi^2 over its SNVs / (n - 1);
different multiplicities within the group also inflate it, which is conservative). Wilson
rather than Wald, since many groups have g near 0 in some sample. The limits on the clone
frequency are chat g_lo / A_s (lower, every group) and chat g_hi (upper, single-gain groups),
with z the Bonferroni level over all these one-sided limits: z = Phi^-1(1 - alpha / n_limits),
alpha = 0.05 family-wise. L_cp is the largest lower limit over the segments of c, U_cp the least
upper limit (1 when c has no single-gain group). With probability >= 1 - alpha every true
cluster frequency lies in [L_cp, U_cp].

Copy-number events are left out: the calls come without standard errors, so there is no
data-derived tolerance for them.

Checks (violations), on a tree with cluster c on clone w(c): L_v = max over the clusters of v
of L_c (0 if none), U_v = min of U_c (1 if none; the root has U = 1). A tree is dropped when
in some sample (i) L_d > U_a for a clone d at or below a clone a (ancestor-descendant pairs and
two clusters on one clone), or (ii) sum_{d in N(a)} L_d > U_a, N(a) the nearest clones below a
that carry clusters (disjoint subtrees, so their frequencies sum to at most f_a). The true tree
passes every check whenever all true frequencies lie in their intervals.

A polishing move is dropped when its tree fails a check and the current tree passes every
check. A current tree that fails (in growth, typically one with too few clones, where clusters
of different frequencies share a clone) filters nothing: in shadow mode on l10s45, dropping
the moves that only made its failures worse would have dropped moves the search accepted.
"""
from statistics import NormalDist

import numpy as np

from .data import NORMAL


def prevalence_bounds(bulk, alpha=0.05):
    """(L, U, z, n_limits): L, U (C x P) simultaneous confidence limits on the frequency of the
    clone of every cluster, and the Bonferroni z over the n_limits one-sided limits."""
    C, P, S = bulk.cluster.max() + 1, bulk.num_samples, bulk.num_segments
    states = [{x for p in range(P) for x, m in bulk.mu[p][s].items() if m > 1e-9} | {NORMAL} for s in range(S)]
    A = np.array([max(max(x) for x in st) for st in states], dtype=float)
    gain = [len(st - {NORMAL}) == 1 and min(next(iter(st - {NORMAL}))) >= 1 for st in states]
    groups = []  # (c, s, g (P,), effective depth (P,))
    for c in range(C):
        idx = np.flatnonzero(bulk.cluster == c)
        for s in np.unique(bulk.seg[idx]).tolist():
            j = idx[bulk.seg[idx] == s]
            V, D = bulk.v[j].astype(float), bulk.d[j].astype(float)
            g = V.sum(0) / D.sum(0)
            phi = np.ones(P)
            if len(j) > 1:
                gc = np.clip(g, 1e-6, 1 - 1e-6)
                chi2 = (((V - D * gc) ** 2) / (D * gc * (1 - gc))).sum(0)
                phi = np.maximum(1.0, chi2 / (len(j) - 1))
            groups.append((c, s, g, D.sum(0) / phi))
    n_limits = P * (len(groups) + sum(gain[s] for _, s, _, _ in groups))
    z = NormalDist().inv_cdf(1 - alpha / n_limits)
    L, U = np.zeros((C, P)), np.ones((C, P))
    for c, s, g, n in groups:
        lo, hi = wilson(g, n, z)
        L[c] = np.maximum(L[c], bulk.chat[:, s] * lo / A[s])
        if gain[s]:
            U[c] = np.minimum(U[c], bulk.chat[:, s] * hi)
    return L, U, z, n_limits


def wilson(g, n, z):
    """Wilson score limits (lower, upper) of a proportion g observed over n trials, at z."""
    z2 = z * z
    mid = (g + z2 / (2 * n)) / (1 + z2 / n)
    half = z * np.sqrt(g * (1 - g) / n + z2 / (4 * n * n)) / (1 + z2 / n)
    return np.maximum(0.0, mid - half), np.minimum(1.0, mid + half)


class FrequencyFilter:
    """Vectorized checks of many trees with the same number of clones (see the module doc)."""

    def __init__(self, L, U):
        self.L, self.U = np.asarray(L, float), np.asarray(U, float)

    def excess(self, parents, clone_of):
        """parents (n x k, root -1), clone_of (n x C) the clone of every cluster. Returns the
        total excess (n,) over all failed checks and samples: sum of L_d - U_a over the failed
        pairs (i) and of sum L_d - U_a over the failed sums (ii); 0 where every check holds."""
        par = np.asarray(parents)
        cl = np.asarray(clone_of)
        n, k = par.shape
        C, P = self.L.shape
        # anc[m, a, d]: a is d or an ancestor of d
        anc = np.zeros((n, k, k), dtype=bool)
        rows = np.arange(n)[:, None]
        cur = np.tile(np.arange(k), (n, 1))
        cols = np.tile(np.arange(k), (n, 1))
        alive = np.ones((n, k), dtype=bool)
        for _ in range(k):
            anc[rows, np.where(alive, cur, 0), cols] |= alive
            cur = np.where(alive, par[rows, np.where(alive, cur, 0)], -1)
            alive = cur >= 0
            if not alive.any():
                break
        # per clone limits: L_v = max L_c (0 if none), U_v = min U_c (1 if none)
        onehot = cl[:, :, None] == np.arange(k)[None, None, :]                       # n x C x k
        Lv = np.where(onehot[..., None], self.L[None, :, None, :], 0.0).max(axis=1)     # n x k x P
        Uv = np.where(onehot[..., None], self.U[None, :, None, :], 1.0).min(axis=1)
        has = onehot.any(axis=1)                                                     # n x k
        # (i) L_d > U_a for d at or below a
        ex = np.where(anc[..., None], np.maximum(0.0, Lv[:, None, :, :] - Uv[:, :, None, :]), 0.0).sum(axis=(1, 2, 3))
        # (ii) sum over the nearest clones with clusters below a of L_d > U_a
        strict = anc & ~np.eye(k, dtype=bool)[None]
        se = (strict & has[:, None, :]).astype(np.float32)
        between = np.matmul(se, strict.astype(np.float32)) > 0                      # some clone with clusters between
        near = strict & has[:, None, :] & ~between
        tot = np.einsum("mad,mdp->map", near.astype(float), Lv)
        return ex + np.maximum(0.0, tot - Uv).sum(axis=(1, 2))

    def violations(self, parents, clone_of):
        """True where some check fails in some sample (see excess)."""
        return self.excess(parents, clone_of) > 0

    def check(self, trees):
        """excess() of a list of Tree with the same k and every cluster placed (> 0: fails)."""
        C = self.L.shape[0]
        par = np.array([t.parent for t in trees], dtype=int)
        cl = np.zeros((len(trees), C), dtype=int)
        for m, t in enumerate(trees):
            for v, x in enumerate(t.clusters):
                for c in x:
                    cl[m, c] = v
        return self.excess(par, cl)
