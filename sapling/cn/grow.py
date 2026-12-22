"""Sapling-CN on bulk input: grow a clone tree one clone at a time (beam search).

    python -m sapling.cn.grow <instance dir> [--clones k|true] [--beam 10] [--workers 8] [--json out.json]

The input is snvs.tsv, cn.tsv and clusters.tsv (from clonesim's generatebulk), with any
number of samples. Events are SNV clusters (all SNVs of a cluster are introduced on the
same edge) and copy-number events (segment s acquires a called state B). Every edge
carries at least one event.

A tree is scored by choosing, for every SNV, the multiplicities that fit its reads best
among those allowed by its edge and the states of its segment, then solving for the
usages of every sample with fastppm-CN, and alternating the two (at most `rounds` times).
The loss is the sum over the samples. The fit of an SNV to its reads is fastppm-CN's SNV row loss
with the read-error rate nu (--read-error; default: the instance's noise.json, else 0): the
binomial loss of the VAF (nu = 0), or the read-error loss, where a read shows the variant with
probability nu + (1 - 2 nu) VAF and -log is continued below nu by its tangent (finite at every
VAF). The multiplicity choice, the solves and the reported loss and lower bound use the same loss. With --prior copy (the default) the choice is the MAP:
binomial NLL minus the log prior on mutated copy numbers, with SNV birth weights omega per
(cluster, segment) learned in the alternation, and the loss adds the prior terms (score()). Scoring runs in the C++ core (sapling.cn._core, built
from cpp/), on several threads; score() below is the same scoring in Python.

The search starts from the normal clone and one tumor clone that carries every cluster.
Each step adds one clone, as a new leaf or by splitting an edge, carrying one event moved
from another edge or a copy-number event not yet in the tree, and keeps the best `beam`
trees. Each kept tree is then polished (--polish-growth all; or only the best kept tree, all
of them every m steps, or none): the best move of whole clones or of single events
(at the same number of clones) is applied while one lowers the loss. A move lowers the loss
when its loss is below the lower bound of the current tree from fastppm-CN. The search stops
at the requested number of clones, and the best tree (or, with --final-polish beam, every
tree of the final beam) is polished once more, to convergence.

Candidates are screened with one round of alternation and at most --screen-iterations (10)
iterations of fastppm-CN per sample; the best of them are then scored fully (--warm-state: from
the screen's ADMM state). Exact speed-ups of the scoring: --merge-rows (one fastppm-CN row per
segment and multiplicities), --warm-state, --kappa-reuse (screens only), and --batch-accept in
polishing (several confirmed moves per sweep). Polishing can keep the screened
losses of moves across sweeps (--polish-reuse, moves.py), stop a polish that joins an earlier
one of the same step (--polish-merge), and drop moves that contradict the cluster frequencies
estimated from the reads (--move-filter, filter.py).
"""
import argparse
import json
import copy
import math
import time

import numpy as np

from ._fastppm import fastppm
try:
    from . import _core
except ImportError as e:
    raise ImportError("Sapling-CN needs its compiled core sapling.cn._core, built from cpp/ with cmake for this Python "
                      f"(sapling/cn/README.md, Setup): {e}") from e
from . import moves as mv
from .data import NORMAL, load_bulk, load_truth
from .filter import FrequencyFilter, prevalence_bounds
from .run import ancestor_agreement, fmt, relations
from . import transition as tm
from .tree import MAX_COPIES, Tree, beyond_limit, is_dev, p_lost, p_lost_dev, snv_option_kinds, snv_option_priors, tree_events


# ---------------------------------------------------------------------- scoring

def _clip(p):
    return np.clip(p, 1e-12, 1 - 1e-12)


def _nlog_ext(t, tau):
    """-log t continued below tau by its tangent at tau (fastppm-CN's read-error loss)."""
    with np.errstate(divide="ignore", invalid="ignore"):
        return np.where(t >= tau, -np.log(t), -math.log(tau) - (t - tau) / tau)


def read_counts_loss(q, nu, vaf_cap=True):
    """(loss of one variant read, loss of one reference read) at the VAFs q, so that an SNV with v variant reads
    of d has the loss v A + (d - v) B: the binomial loss of q clipped to [1e-12, 1 - 1e-12] (nu = 0), or the
    read-error loss of fastppm-CN (Instance::error_rate nu, tangent point nu): t = nu + (1 - 2 nu) q, A = phi(t),
    B = phi(nu + (1 - 2 nu) (1 - q)), phi = -log continued below nu by its tangent, finite at every q.
    vaf_cap (nu > 0): A = phi(min(t, 1 - nu)), the variant term held above VAF 1 (fastppm-CN's Instance::vaf_cap)."""
    if nu > 0:
        a = 1.0 - 2.0 * nu
        t = nu + a * q
        return _nlog_ext(np.minimum(t, 1.0 - nu) if vaf_cap else t, nu), _nlog_ext(nu + a * (1.0 - q), nu)
    q = _clip(q)
    return -np.log(q), -np.log1p(-q)


MAX_PRECISION = 1e100  # fastppm-CN's kMaxPrecision: a precision above it is +inf (the binomial or read-error loss)


def _bb_term(t, n, s, tau):
    """B_n(t) = -[lnGamma(s t + n) - lnGamma(s t)] + n log s (fastppm-CN's bb_term), continued below tau > 0 by its
    tangent; tau = 0: +inf at t <= 0 (n > 0); 0 where n = 0."""
    from scipy.special import digamma, gammaln
    t, n = np.broadcast_arrays(np.asarray(t, dtype=float), np.asarray(n, dtype=float))
    with np.errstate(divide="ignore", invalid="ignore"):
        x = np.maximum(t, tau) if tau > 0 else t
        val = -(gammaln(s * x + n) - gammaln(s * x)) + n * math.log(s)
        if tau > 0:
            slope = -s * (digamma(s * tau + n) - digamma(s * tau))
            val = np.where(t >= tau, val, val + slope * (t - tau))
        else:
            val = np.where(t > 0, val, np.inf)
    return np.where(n == 0, 0.0, val)


def bb_row_loss(x, v, d, s, nu=0.0, vaf_cap=True):
    """fastppm-CN's beta-binomial SNV row loss (CopyNumberADMM::snv_row_loss with precision s, error rate nu and tangent
    point tau = nu) at the VAFs x = y / hat c, broadcast over x, v, d: with t = nu + (1 - 2 nu) x,
    -[lnG(s t + v) - lnG(s t)] - [lnG(s (1 - t) + d - v) - lnG(s (1 - t))] + lnG(s + d) - lnG(s), each bracket continued
    below nu by its tangent (nu > 0); nu = 0: +inf outside [0, 1]. vaf_cap (nu > 0): the variant bracket at
    min(t, 1 - nu) (Instance::vaf_cap)."""
    from scipy.special import gammaln
    x, v, d = np.broadcast_arrays(np.asarray(x, dtype=float), np.asarray(v, dtype=float), np.asarray(d, dtype=float))
    a = 1.0 - 2.0 * nu
    t1 = np.minimum(nu + a * x, 1.0 - nu) if (vaf_cap and nu > 0) else nu + a * x
    L = (_bb_term(t1, v, s, nu) + _bb_term(nu + a * (1.0 - x), d - v, s, nu)
         + (gammaln(s + d) - gammaln(s) - d * math.log(s)))
    if nu <= 0:
        L = np.where((x < 0) | (x > 1), np.inf, L)
    return L


def resolve_precision(value, instance=None, num_samples=None):
    """The beta-binomial precision zeta_p of the SNV rows, (P,) or None (+inf: the binomial or read-error loss), from
    None, "auto" (the instance's precision.json, key zeta, one per sample in the instance's sample order), a number (every
    sample) or a (P,) array. Entries above MAX_PRECISION (or +inf) are +inf; None if no entry is finite."""
    if value is None:
        return None
    if isinstance(value, str):
        if value != "auto":
            raise ValueError(f"precision must be None, 'auto', a number or one per sample, not {value!r}")
        from .data import load_precision
        x = np.asarray(load_precision(instance)["zeta"], dtype=float)
    else:
        x = np.asarray(value, dtype=float)
        if x.ndim == 0:
            if num_samples is None:
                raise ValueError("a single precision needs num_samples")
            x = np.full(int(num_samples), float(x))
    if x.ndim != 1 or (num_samples is not None and len(x) != num_samples):
        raise ValueError(f"precision must have one value per sample ({num_samples}), not shape {x.shape}")
    if not np.all(x > 0):
        raise ValueError("precision must be positive (+inf: the binomial loss)")
    x = np.where(x > MAX_PRECISION, np.inf, x)
    return x if np.isfinite(x).any() else None


def _precision_of(bulk, precision):
    """The precision in use: `precision` if given, else bulk.precision (None: +inf everywhere)."""
    x = precision if precision is not None else getattr(bulk, "precision", None)
    return resolve_precision(x, None, bulk.num_samples) if x is not None else None


PRECISION_MODES = ("exact", "effective")


def _effective_of(bulk, precision, precision_mode="exact"):
    """(bulk, precision) as the losses see them. precision_mode "exact": unchanged (a finite precision: the exact
    beta-binomial row loss, rows unmerged). "effective": with a finite precision (`precision`, else bulk.precision),
    data.effective_counts(bulk, zeta) and precision None: the binomial / read-error row loss on the effective counts
    (k v, k d), k = 1 / (1 + (d - 1) / (zeta_p + 1)), which merges exactly; without one, unchanged."""
    if precision_mode not in PRECISION_MODES:
        raise ValueError(f"precision_mode must be 'exact' or 'effective', not {precision_mode!r}")
    if precision_mode == "exact":
        return bulk, precision
    prec = _precision_of(bulk, precision)
    if prec is None:
        return bulk, None
    from .data import effective_counts
    return effective_counts(bulk, prec), None


def resolve_prior(prior, budget):
    """The prior of a command-line run: `prior` if given, else "transition", or "copy" with a budget (which bounds the
    number of events itself, and which "transition" does not take)."""
    return prior if prior is not None else "transition" if budget is None else "copy"


def resolve_error_rate(value, instance):
    """nu from --read-error: a number in [0, 1/2), or 'auto' (the instance's noise.json, key error_rate, else 0)."""
    if value == "auto":
        from .data import load_noise
        nu = float(load_noise(instance).get("error_rate", 0.0))
    else:
        nu = float(value)
    if not 0.0 <= nu < 0.5:
        raise ValueError(f"read-error rate must be in [0, 1/2), not {nu}")
    return nu


def merged_rows(seg, M):
    """One row per (segment, multiplicities) in the order of first occurrence by SNV index:
    (row of every SNV, segment and multiplicities of every row, number of SNVs of every row)."""
    key, row_of = {}, np.empty(len(seg), dtype=np.int64)
    for i, (s, m) in enumerate(zip(seg.tolist(), map(tuple, np.asarray(M).tolist()))):
        row_of[i] = key.setdefault((s, m), len(key))
    rows = list(key)
    return (row_of, np.array([s for s, _ in rows], dtype=np.int32), np.array([m for _, m in rows], dtype=np.int32).reshape(len(rows), -1),
            np.bincount(row_of, minlength=len(rows)).astype(float))


def gaussian_quad_rows(bulk, states, p):
    """The quad rows of the Gaussian copy-number loss of sample p (cn_loss "gaussian"): with V_sp^-1 = W^T W (W = L^T,
    L the lower Cholesky factor), two rows per segment s, row j with m_j(v) = W[j, 0] a(v, s) + W[j, 1] b(v, s), target
    W[j] . (hat c^a_sp, hat c^b_sp) and weight 1/2: their loss is sum_s 1/2 r_sp^T V_sp^-1 r_sp."""
    prec = bulk.cn_precision()[p]
    rows = []
    for s, st in enumerate(states):
        W = np.linalg.cholesky(prec[s]).T
        a = np.array([x for x, _ in st], dtype=float)
        b = np.array([y for _, y in st], dtype=float)
        c = bulk.copy_numbers[p, s, :2]
        for j in range(2):
            rows.append(((W[j, 0] * a + W[j, 1] * b).tolist(), float(W[j] @ c), 0.5))
    return rows


def gaussian_cn_loss(bulk, states, u):
    """(S,) the Gaussian copy-number term sum_p 1/2 r_sp^T V_sp^-1 r_sp of every segment at usages u (P x k), computed
    directly (states[s][v]: the state of clone v on s)."""
    prec = bulk.cn_precision()
    out = np.zeros(len(states))
    for s, st in enumerate(states):
        ab = np.asarray(st, dtype=float)               # k x 2
        r = bulk.copy_numbers[:, s, :2] - u @ ab       # P x 2
        out[s] = 0.5 * np.einsum("pi,pij,pj->", r, prec[:, s], r)
    return out


def solve(bulk, tree, M, kappa=-1.0, eps=1.0, u_init=None, merge_rows=False, error_rate=0.0, cn_loss="fractions",
          precision=None, precision_mode="exact", vaf_cap=True):
    """fastppm-CN on every sample, started from the usages u_init (P x k) if given. Returns
    (loss, lower bound, u of shape P x k, converged). merge_rows: the SNVs of one segment with the
    same multiplicities are one row with their reads summed (the same loss as a function of the
    frequencies: fastppm-CN leaves out the binomial coefficients; with error_rate nu > 0 the same holds for the
    read-error loss). error_rate: the read-error rate nu of every SNV row (0: the binomial loss).
    cn_loss "gaussian": the copy-number term is the Gaussian on the observed mean copy numbers (gaussian_quad_rows; no
    state rows, no state fractions) and the VAF denominator is hat c^a_sp + hat c^b_sp. precision: the beta-binomial
    precision zeta_p of the SNV rows (None: bulk.precision, else +inf; see resolve_precision); with a finite precision the
    solves get Instance::precision zeta_p and merge_rows is off (a sum of beta-binomial counts is not beta-binomial).
    precision_mode "effective": the reads are the effective counts of that precision instead (_effective_of; rows
    binomial / read-error, merge_rows as given). The reads go to fastppm-CN as real numbers. vaf_cap: fastppm-CN's
    Instance::vaf_cap (the variant term held above VAF 1; no effect with error_rate 0)."""
    bulk, precision = _effective_of(bulk, precision, precision_mode)
    prec = _precision_of(bulk, precision)
    if prec is not None:
        merge_rows = False
    S = bulk.num_segments
    gauss = cn_loss == "gaussian"
    chat = bulk.chat_of(cn_loss)
    st = tree.states(S)
    M = np.ascontiguousarray(M, dtype=np.int32)
    seg = np.ascontiguousarray(bulk.seg, dtype=np.int32)
    V, D, cnt = bulk.v, bulk.d, None
    if merge_rows:
        row_of, seg, M, cnt = merged_rows(seg, M)
        V = np.zeros((len(seg), bulk.num_samples))
        D = np.zeros((len(seg), bulk.num_samples))
        np.add.at(V, row_of, bulk.v)  # integer counts: exact sums (effective counts: sums in SNV order, as the core)
        np.add.at(D, row_of, bulk.d)
        cnt = cnt.tolist()
    L = lb = 0.0
    ok = True
    u = np.zeros((bulk.num_samples, tree.k))
    for p in range(bulk.num_samples):
        cnkw = (dict(states=[], state_fractions=[], quad_rows=gaussian_quad_rows(bulk, st, p)) if gauss else
                dict(states=st, state_fractions=[[(x, y, float(m)) for (x, y), m in bulk.mu[p][s].items()] for s in range(S)],
                     segment_weight=bulk.weight[p].tolist()))
        res = fastppm.regress_copy_number(
            parent=tree.parent, multiplicity=M, segment=seg,
            variant=np.ascontiguousarray(V[:, p], dtype=float),
            total=np.ascontiguousarray(D[:, p], dtype=float), row_snvs=cnt,
            mean_copy_number=chat[p].tolist(),
            kappa=kappa, eps=eps, initial_usages=None if u_init is None else np.asarray(u_init[p], dtype=float).tolist(),
            error_rate=[float(error_rate)] if error_rate > 0 else None, vaf_cap=bool(vaf_cap),
            **(dict(precision=float(prec[p])) if prec is not None and np.isfinite(prec[p]) else {}), **cnkw)
        # calls of states that no clone has: fastppm-CN leaves them out, their error is mu^2 (none in the Gaussian)
        missing = 0.0 if gauss else sum(bulk.weight[p, s] * m * m for s in range(S) for x, m in bulk.mu[p][s].items()
                                        if x not in set(st[s]))
        L += res["loss"] + missing
        lb += res["lower_bound"] + missing
        u[p] = res["usages"]
        ok &= res["converged"]
    return L, lb, u, ok


def choose_multiplicities(bulk, tree, u, options, omega=None, error_rate=0.0, chat=None, precision=None,
                          precision_mode="exact", vaf_cap=True):
    """For every SNV, the allowed multiplicities (over the clones) that fit its reads best:
    the least SNV row loss (read_counts_loss with error_rate) in all samples, minus the log prior
    of the multiplicities with the SNV birth weights omega[(c, s)] = (before, after) if given (MAP).
    Returns (M, chosen), chosen[(c, s)] the index of the option of every SNV of the group. chat: (P, S) VAF
    denominators (default bulk.chat). precision: (P,) zeta_p of the beta-binomial row loss (bb_row_loss, per SNV; None:
    bulk.precision, else the binomial or read-error loss); the VAF is clipped to [1e-12, 1 - 1e-12] when nu = 0, as for
    the binomial choice. precision_mode "effective": the binomial / read-error choice on the effective counts
    (_effective_of; v A + (d - v) B). vaf_cap: the capped row loss (read_counts_loss, bb_row_loss)."""
    chat = bulk.chat if chat is None else chat
    bulk, precision = _effective_of(bulk, precision, precision_mode)
    prec = _precision_of(bulk, precision)
    M = np.zeros((len(bulk.seg), tree.k), dtype=int)
    chosen = {}
    for key, g in options.items():
        (c, s), idx, O = key, g["idx"], g["O"]
        V, D = bulk.v[idx], bulk.d[idx]
        if prec is not None:  # beta-binomial in the samples with a finite precision, per SNV (not linear in the reads)
            q = (O @ u.T) / chat[:, s][None, :]                                          # options x samples
            if error_rate <= 0:
                q = _clip(q)
            A, B = read_counts_loss(q, error_rate, vaf_cap)
            nll = np.zeros((len(idx), len(O)))
            for p in range(bulk.num_samples):
                if np.isfinite(prec[p]):
                    nll += bb_row_loss(q[None, :, p], V[:, p, None], D[:, p, None], prec[p], error_rate, vaf_cap)
                elif error_rate > 0:
                    nll += np.outer(V[:, p], A[:, p]) + np.outer(D[:, p] - V[:, p], B[:, p])
                else:
                    nll -= np.outer(V[:, p], np.log(q[:, p])) + np.outer(D[:, p] - V[:, p], np.log1p(-q[:, p]))
        elif error_rate > 0:
            A, B = read_counts_loss((O @ u.T) / chat[:, s][None, :], error_rate, vaf_cap)  # options x samples
            nll = V @ A.T + (D - V) @ B.T                                                # SNVs x options
        else:  # the binomial loss as before (bit for bit)
            prob = _clip((O @ u.T) / chat[:, s][None, :])                        # options x samples
            nll = -(V @ np.log(prob).T + (D - V) @ np.log1p(-prob).T)                    # SNVs x options
        if omega is not None:
            nll = nll + _neg_log_prior(g, omega[key])[None, :]
        chosen[key] = np.argmin(nll, axis=1)
        M[idx] = O[chosen[key]]
    return M, chosen


def _den(om, lost):
    """sum_j omega_j (1 - P(lost | j)), P(lost | after) = 0: the prior mass of the present SNVs. Three SNV birth
    positions (a doubling edge with an event on the segment): lost = (P(lost | before), P(lost | mid))."""
    if len(om) == 3:
        return om[0] * (1.0 - lost[0]) + om[1] * (1.0 - lost[1]) + om[2]
    return om[0] * (1.0 - lost) + om[1]


def _neg_log_prior(g, om):
    """-log prior(o) of every option o: (omega_before P(o | before) + omega_after P(o | after))
    over sum_j omega_j (1 - P(lost | j)), the prior conditioned on the SNV being present."""
    den = _den(om, g["lost"])
    if len(om) == 3:
        return np.array([-math.log((om[0] * pb + om[1] * pm + om[2] * pa) / den) for pb, pm, pa in g["P"].tolist()])
    return np.array([-math.log((om[0] * pb + om[1] * pa) / den) for pb, pa in g["P"].tolist()])


def _initial_omega(options):
    """Uniform SNV birth weights where the edge changes the segment, else 'after' only (three positions on a doubling
    edge with an event on the segment: 1/3 each)."""
    return {key: ((1.0 / 3, 1.0 / 3, 1.0 / 3) if g["P"].shape[1] == 3 else (0.5, 0.5)) if g["event"] else (0.0, 1.0)
            for key, g in options.items()}


def omega_objective(pb, pa, lost, x, alpha):
    """F(x) = -sum_i log prior_i - alpha (log x + log(1 - x)) of one group, omega = (x, 1 - x),
    for the chosen options' priors pb[i] = P(M_i | before), pa[i] = P(M_i | after)."""
    om = (x, 1.0 - x)
    den = _den(om, lost)
    f = 0.0
    for b, a in zip(pb, pa):
        f -= math.log((om[0] * b + om[1] * a) / den)
    return f - alpha * (math.log(om[0]) + math.log(om[1]))


def omega_step(pb, pa, lost, x, alpha, steps=100, tol=1e-12):
    """The SNV birth weight omega_before = x of one group that lowers omega_objective given the
    chosen options (alpha > 0). Minorize-maximize from x: the responsibilities
    r_i = x P_b(M_i) / (x P_b(M_i) + (1 - x) P_a(M_i)) bound -sum log(numerator) (EM), and the
    tangent at x bounds the concave n log(1 - x P(lost | before)). The bound's minimizer solves
    c y^2 - (c + N) y + B = 0 with B = sum r_i + alpha, N = n + 2 alpha, c = -n lost / (1 - x lost):
    y = 2 B / ((c + N) + sqrt((c + N)^2 - 4 c B)) (B / N, the Dirichlet MAP of the
    responsibilities, when lost = 0). Iterated while x moves by more than tol (at most `steps`);
    every step lowers F, and the result is kept only if F did not increase in floating point."""
    n = float(len(pb))
    N = n + 2.0 * alpha
    y = x
    for _ in range(steps):
        rb = 0.0
        for b, a in zip(pb, pa):
            rb += y * b / (y * b + (1.0 - y) * a)
        c = -n * lost / (1.0 - y * lost)
        B = rb + alpha
        cn = c + N
        y_next = 2.0 * B / (cn + math.sqrt(cn * cn - 4.0 * c * B))
        moved = abs(y_next - y)
        y = y_next
        if moved <= tol:
            break
    return y if omega_objective(pb, pa, lost, y, alpha) <= omega_objective(pb, pa, lost, x, alpha) else x


def omega_objective3(P, lost, om, alpha):
    """omega_objective with three SNV birth positions (before the doubling, between it and the event, after the
    event): F = -sum_i log((sum_j om_j P_ij) / den) - alpha sum_j log om_j, den = sum_j om_j (1 - P(lost | j))."""
    den = _den(om, lost)
    f = 0.0
    for pb, pm, pa in P:
        f -= math.log((om[0] * pb + om[1] * pm + om[2] * pa) / den)
    return f - alpha * (math.log(om[0]) + math.log(om[1]) + math.log(om[2]))


def omega_step3(P, lost, om, alpha, steps=100, tol=1e-12, bisect=100):
    """omega_step with three SNV birth positions (the minorize-maximize of omega_step): responsibilities
    R_j = sum_i om_j P_ij / sum_j' om_j' P_ij' bound the numerator (EM), the tangent at om bounds the concave
    n log den; the bound's minimizer on the simplex is y_j = (R_j + alpha) / (lam + g_j), g_j = n (1 - lost_j) / den,
    lam by bisection so that sum_j y_j = 1. Iterated while om moves by more than tol (at most `steps`); kept only if F
    did not increase. Same operations as the C++ core (Scorer::omega_step3)."""
    n = float(len(P))
    g1 = (1.0 - lost[0], 1.0 - lost[1], 1.0)
    y = tuple(om)
    for _ in range(steps):
        R = [0.0, 0.0, 0.0]
        for p in P:
            sm = y[0] * p[0] + y[1] * p[1] + y[2] * p[2]
            for j in range(3):
                R[j] += y[j] * p[j] / sm
        den = y[0] * g1[0] + y[1] * g1[1] + y[2] * g1[2]
        g = [n * g1[j] / den for j in range(3)]
        a = [R[j] + alpha for j in range(3)]
        A = a[0] + a[1] + a[2]
        lo, hi = max(A - max(g), -min(g)), A - min(g)
        for _ in range(bisect):
            mid = 0.5 * (lo + hi)
            f = a[0] / (mid + g[0]) + a[1] / (mid + g[1]) + a[2] / (mid + g[2])
            if f > 1.0:
                lo = mid
            else:
                hi = mid
        lam = 0.5 * (lo + hi)
        z = [a[j] / (lam + g[j]) for j in range(3)]
        sz = z[0] + z[1] + z[2]
        nxt = (z[0] / sz, z[1] / sz, z[2] / sz)
        moved = max(abs(nxt[j] - y[j]) for j in range(3))
        y = nxt
        if moved <= tol:
            break
    return y if omega_objective3(P, lost, y, alpha) <= omega_objective3(P, lost, om, alpha) else tuple(om)


def _update_omega(options, chosen, omega, alpha):
    """The SNV birth weights of every group with a change on its edge after an omega_step from
    the current ones, given the chosen options."""
    out = {}
    for key, g in options.items():
        if not g["event"]:
            out[key] = (0.0, 1.0)
            continue
        P = g["P"][chosen[key]]
        if P.shape[1] == 3:
            out[key] = omega_step3(P.tolist(), g["lost"], omega[key], alpha)
            continue
        x = omega_step(P[:, 0].tolist(), P[:, 1].tolist(), g["lost"], omega[key][0], alpha)
        out[key] = (x, 1.0 - x)
    return out


def _prior_term(bulk, options, chosen, omega, alpha):
    """-sum_i log prior(M_i) - alpha sum log omega: the SNVs summed in index order, then the
    Dirichlet terms in the order of (cluster, segment), as in the C++ core."""
    nlp = np.zeros(len(bulk.seg))
    for key, g in options.items():
        nlp[g["idx"]] = _neg_log_prior(g, omega[key])[chosen[key]]
    tot = 0.0
    for x in nlp.tolist():
        tot += x
    for key in sorted(options):
        if options[key]["event"]:
            if len(omega[key]) == 3:
                tot -= alpha * (math.log(omega[key][0]) + math.log(omega[key][1]) + math.log(omega[key][2]))
            else:
                tot -= alpha * (math.log(omega[key][0]) + math.log(omega[key][1]))
    return tot


def snv_groups(bulk, tree):
    """{(c, s): dict(idx, O, kinds, P, lost, event, truncated)} for every cluster c on the tree
    and segment s with SNVs of c (see tree.snv_option_priors and tree.p_lost); None if a group
    has no option (also: beyond the limits of the prior, tree.beyond_limit)."""
    groups = getattr(bulk, "groups", None)
    if groups is None:
        groups = _groups(bulk)
    S = bulk.num_segments
    st, ch, dbl = tree.states(S), tree.children(), tree.doubled()
    options = {}
    for w in range(1, tree.k):
        for c in tree.clusters[w]:
            for s, idx in groups[c].items():
                if beyond_limit(st[s], ch, tree.parent, w, dbl):
                    return None
                ev = tree.changes(w, s, S)  # a copy-number event on s, or a doubling of a state other than (0, 0)
                O, kinds, P, trunc = snv_option_priors(st[s], ch, tree.parent, w, ev, doubled=dbl)
                if len(O) == 0:
                    return None
                lost = p_lost_dev(st[s], tree.parent, w) if P.shape[1] == 3 else p_lost(st[s], tree.parent, w, ev, dbl)
                options[(c, s)] = dict(idx=idx, O=O, kinds=kinds, P=P, lost=lost,
                                       event=ev, truncated=trunc)
    return options


def _groups(bulk):
    groups = [{} for _ in range(bulk.cluster.max() + 1)]
    for c in range(len(groups)):
        idx = np.flatnonzero(bulk.cluster == c)
        for s in np.unique(bulk.seg[idx]):
            groups[c][int(s)] = idx[bulk.seg[idx] == s]
    return groups


def score(bulk, tree, u0, rounds=3, kappa=-1.0, eps=1.0, M=None, prior="copy", alpha=1.0, merge_rows=False, error_rate=0.0,
          cn_loss="fractions", transition=None, precision=None, precision_mode="exact", vaf_cap=True):
    """Loss of a tree, alternating the multiplicities and the usages from usages u0
    (P x k). With M given, the multiplicities are fixed (and the loss is that of fastppm-CN,
    without the prior). Returns dict(loss, lower, u, M, prior, omega). merge_rows: as in solve()
    (the C++ core's merge_rows). error_rate: the read-error rate nu of the SNV row loss, in the
    choice of the multiplicities and in the solves (the C++ core's error_rate). cn_loss: "fractions" (the squared error on
    the state fractions mu, and mu^2 for called states no clone has) or "gaussian" (sum over (s, p) of
    1/2 r_sp^T V_sp^-1 r_sp on the observed mean copy numbers, with hat c_sp = hat c^a_sp + hat c^b_sp as the VAF
    denominator; the C++ core's cn_loss).

    prior "copy": every SNV takes the MAP multiplicities (binomial NLL minus log prior on
    mutated copy numbers, conditioned on the SNV being present), the SNV birth weights omega of
    every (cluster, segment) whose edge changes the segment take an omega_step after each
    choice, and the loss adds -sum_i log prior(M_i) - alpha sum log omega. prior "none": the
    best fit alone. prior "transition": "copy", and the loss adds -log P of the states and doublings under the transition
    matrix with parameters `transition` (a transition.Params; transition.log_prior); the result's "tprior" is -log P.
    precision, precision_mode: as in solve() (precision_mode "effective": every step on the effective counts).
    vaf_cap: the variant term of the SNV row loss held above VAF 1 (read_counts_loss; the C++ core's vaf_cap), in the
    choice and in the solves."""
    bulk, precision = _effective_of(bulk, precision, precision_mode)
    if prior == "transition":
        if transition is None:
            raise ValueError("prior 'transition' needs transition (a transition.Params)")
        seg, dt = tm.log_prior(tree, bulk.num_segments, transition)
        nlp = -(float(seg.sum()) + dt)
        r = score(bulk, tree, u0, rounds, kappa, eps, M, "copy", alpha, merge_rows, error_rate, cn_loss, precision=precision,
                  vaf_cap=vaf_cap)
        r.update(loss=r["loss"] + nlp, lower=r["lower"] + nlp, tprior=nlp)
        return r
    if M is not None:
        L, lb, u, ok = solve(bulk, tree, M, kappa, eps, u_init=u0, merge_rows=merge_rows, error_rate=error_rate,
                             cn_loss=cn_loss, precision=precision, vaf_cap=vaf_cap)
        return dict(loss=L, lower=lb, u=u, M=M, converged=ok, prior=0.0, omega=None)
    if prior not in ("copy", "none"):
        raise ValueError(f"prior must be 'copy' or 'none', not {prior!r}")
    options = snv_groups(bulk, tree)
    if options is None:
        return dict(loss=np.inf, lower=np.inf, u=u0, M=None, converged=False, prior=np.inf, omega=None)
    use = prior == "copy"
    omega = _initial_omega(options) if use else None
    u, prev, pt = np.asarray(u0, dtype=float), None, 0.0
    chat = bulk.chat_of(cn_loss)
    for _ in range(rounds):
        M, chosen = choose_multiplicities(bulk, tree, u, options, omega, error_rate, chat, precision, vaf_cap=vaf_cap)
        if prev is not None and np.array_equal(M, prev):
            break
        if use:
            omega = _update_omega(options, chosen, omega, alpha)
            pt = _prior_term(bulk, options, chosen, omega, alpha)
        L, lb, u, ok = solve(bulk, tree, M, kappa, eps, u_init=u, merge_rows=merge_rows,
                             error_rate=error_rate, cn_loss=cn_loss, precision=precision,
                             vaf_cap=vaf_cap)  # warm start from the last usages
        prev = M
    return dict(loss=L + pt, lower=lb + pt, u=u, M=M, converged=ok, prior=pt, omega=omega)


# ----------------------------------------------------------------------- search

def make_scorer(bulk, kappa=-1.0, eps=1.0, threads=8, prior="copy", alpha=1.0, merge_rows=False, warm_state=False,
                error_rate=0.0, cn_loss="fractions", transition=None, precision=None, precision_mode="exact", vaf_cap=True):
    """_make_scorer, then (a finite precision: `precision`, else bulk.precision) Scorer.set_precision: beta-binomial SNV
    rows with precision zeta_p, merge_rows off. precision_mode "effective": the core gets the effective counts of that
    precision instead (_effective_of) and no precision (binomial / read-error rows, merge_rows as given)."""
    bulk, precision = _effective_of(bulk, precision, precision_mode)
    sc = _make_scorer(bulk, kappa, eps, threads, prior, alpha, merge_rows, warm_state, error_rate, cn_loss, transition,
                      vaf_cap)
    prec = _precision_of(bulk, precision)
    if prec is not None:
        sc.set_precision(np.ascontiguousarray(prec, dtype=float))
    return sc


def _make_scorer(bulk, kappa=-1.0, eps=1.0, threads=8, prior="copy", alpha=1.0, merge_rows=False, warm_state=False,
                 error_rate=0.0, cn_loss="fractions", transition=None, vaf_cap=True):
    """The C++ scoring core (sapling.cn._core) for this input (prior, merge_rows, error_rate, cn_loss and transition as
    in score(); warm_state: see Search). With prior "transition" the core runs with the prior "copy" and
    Scorer.set_transition(True, *transition)."""
    if prior == "transition":
        if transition is None:
            raise ValueError("prior 'transition' needs transition (a transition.Params)")
        sc = _make_scorer(bulk, kappa, eps, threads, "copy", alpha, merge_rows, warm_state, error_rate, cn_loss,
                          vaf_cap=vaf_cap)
        sc.set_transition(True, *transition.tuple())
        return sc
    if cn_loss == "gaussian":
        sc = _core.Scorer(
            segment=bulk.seg, variant=bulk.v, total=bulk.d, cluster=bulk.cluster,
            calls=[[[(x, y, float(m)) for (x, y), m in bulk.mu[p][s].items()] for s in range(bulk.num_segments)]
                   for p in range(bulk.num_samples)],
            mean_copy_number=bulk.chat_of(cn_loss).tolist(), segment_weight=bulk.weight.tolist(), kappa=kappa, eps=eps,
            threads=threads, prior=prior, alpha=alpha, merge_rows=merge_rows, warm_state=warm_state,
            error_rate=float(error_rate), cn_loss="gaussian", copy_numbers=np.ascontiguousarray(bulk.copy_numbers),
            vaf_cap=bool(vaf_cap))
        if bulk.vaf_denominator is not None:  # VAF denominators from a tree (Search chat "tree")
            sc.set_chat(np.ascontiguousarray(bulk.vaf_denominator, dtype=float))
        return sc
    if cn_loss != "fractions":
        raise ValueError(f"cn_loss must be 'fractions' or 'gaussian', not {cn_loss!r}")
    return _core.Scorer(
        segment=bulk.seg, variant=bulk.v, total=bulk.d, cluster=bulk.cluster,
        calls=[[[(x, y, float(m)) for (x, y), m in bulk.mu[p][s].items()] for s in range(bulk.num_segments)]
               for p in range(bulk.num_samples)],
        mean_copy_number=bulk.chat.tolist(), segment_weight=bulk.weight.tolist(), kappa=kappa, eps=eps, threads=threads,
        prior=prior, alpha=alpha, merge_rows=merge_rows, warm_state=warm_state, error_rate=float(error_rate),
        vaf_cap=bool(vaf_cap))


def tree_chat(bulk, tree, u, floor=0.05):
    """(P, S) VAF denominators from the tree: hat c_sp(T, u) = sum_v u_pv (a_{v,s} + b_{v,s}) over every clone, the root
    (normal, (1, 1)) included (u is P x k with the root's column; its rows sum to 1); a doubled clone uses its own
    state. Values below `floor` are raised to it. Returns (chat, number of (p, s) where the floor binds)."""
    st = np.asarray(tree.states(bulk.num_segments), dtype=float)   # S x k x 2
    chat = np.asarray(u, dtype=float) @ st.sum(-1).T                # P x S
    low = chat < floor
    return np.where(low, floor, chat), int(low.sum())


def _encode(tree):
    """(parent, clusters, copy-number events, doubling flags) of a tree, for the C++ core."""
    return (tree.parent, [sorted(c) for c in tree.clusters], [[(s, b[0], b[1]) for s, b in x.items()] for x in tree.cn],
            [int(x is not None) for x in tree.dbl])


def all_events(bulk, cn_loss="fractions"):
    """Every SNV cluster and every copy-number event (s, B) of a candidate state (Bulk.cn_states: the called states,
    and with cn_loss "gaussian" the mirrored states)."""
    return ([("c", c) for c in range(bulk.cluster.max() + 1)]
            + [("s", s, b) for s in range(bulk.num_segments) for b in bulk.cn_states(s, cn_loss)])


def majority_states(bulk):
    """{s: B} for every segment s whose majority state is not (1, 1). Each sample votes for its dominant state on s
    (largest mu_{s,B}); the majority state has the most votes. Ties, within a sample and between votes, go to the
    lower state by (a + b, a). One vote per sample keeps samples on different copy-number scales from adding up
    fractions of different states."""
    lower = lambda x: (x[0] + x[1], x[0])
    out = {}
    for s in range(bulk.num_segments):
        votes = {}
        for p in range(bulk.num_samples):
            mu = bulk.mu[p][s]
            if mu:
                b = min(mu, key=lambda x: (-mu[x],) + lower(x))
                votes[b] = votes.get(b, 0) + 1
        if not votes:
            continue
        b = min(votes, key=lambda x: (-votes[x],) + lower(x))
        if b != NORMAL:
            out[s] = b
    return out


def start_tree(bulk, trunk="majority"):
    """The tree the search starts from: the normal clone and one tumor clone that carries every SNV cluster;
    with trunk "majority" the tumor clone also carries, for every segment, a copy-number event to its majority
    state over the samples (majority_states), unless that state is (1, 1)."""
    if trunk not in ("normal", "majority"):
        raise ValueError(f"trunk must be 'normal' or 'majority', not {trunk!r}")
    t = Tree.trunk(bulk.cluster.max() + 1)
    if trunk == "majority":
        t.cn[1] = majority_states(bulk)
    return t


def _dedupe(items, tree_of=lambda x: x[0]):
    """The first item of every distinct tree (Tree.key), in order. Items with a loss: sort them by it first."""
    seen, out = set(), []
    for x in items:
        key = tree_of(x).key()
        if key not in seen:
            seen.add(key)
            out.append(x)
    return out


class Search:
    def __init__(self, bulk, beam=10, workers=8, kappa=-1.0, eps=1.0, rounds=3, screen=3, log=print, prior="copy",
                 alpha=1.0, reuse="off", reuse_top=3, move_filter="off", filter_alpha=0.05, reuse_scope="ancestors",
                 merge="off", polish_growth="all", refill="off", merge_rows=False, screen_iterations=10, warm_state="off",
                 kappa_reuse="off", batch_accept="off", error_rate=0.0, doubling="on", trunk="majority",
                 growth_events="all", segment_step="off", prescreen_keep=50, prescreen_usage="expand", cluster_step="off",
                 cluster_sweep="on", prescreen_clusters="off", prescreen_cluster_keep=50, option_cache="on",
                 recurrence="off", segment_states="called", budget=None, m=3, budget_schedule="fixed",
                 doubling_events="off", cn_loss="fractions", transition_params=None, gamma_sym="on", chat="data",
                 precision=None, precision_mode="exact", vaf_cap=True, move_repair="on", doubling_search="polish",
                 doubling_top=3, doubling_except=3, doubling_lookahead=2, doubling_lookahead_kind=1):
        """Candidates are screened with one round of alternation and at most screen_iterations
        iterations of fastppm-CN per sample; the best screen * beam of a growth step (screen * 5
        when polishing) are scored fully.

        merge_rows: fastppm-CN solves one row per (segment, chosen multiplicities), reads summed
        (the same loss). warm_state "on": every solve of a tree after its first starts from the full
        ADMM state of the previous one, and the full score of a screened candidate starts from the
        state its screen ended in (not only its usages). kappa_reuse "on": screens take each
        sample's penalty factor kappa from the tree they come from (growth: the beam tree extended;
        polishing: the current tree of the sweep), from its last full score, instead of predicting
        it; full scores always predict it. batch_accept "on": see polish. error_rate: the read-error
        rate nu of the SNV row loss (0: the binomial loss; see score()). vaf_cap: the variant term of that loss held
        above VAF 1 (score(); the core's vaf_cap; no effect with error_rate 0).

        doubling "on": growth may add a clone whose edge carries only a new doubling (a leaf or
        splitting an edge), and polishing moves, adds and drops doublings like copy-number events
        (tree.tree_events); validity (Tree.valid) keeps at most one doubling on any path. "off": no
        doubling is added. trunk: the start tree (start_tree: "normal" or "majority").

        growth_events "clusters": the new clone of a growth step carries an SNV cluster or a doubling (moved or
        new), not a lone copy-number event; "all": also a copy-number event; "prescreen": every cluster and
        doubling extension, and of the extensions whose new clone carries a lone copy-number event on s the best
        prescreen_keep (per beam tree) by their gain in the segment loss L_s at the usages expand gives them
        (_extensions; no other segment's loss changes there). prescreen_keep < 0: all of them (ranks recorded).
        prescreen_usage: see _extensions. prescreen_clusters "on" (with "prescreen"): of the extensions whose new
        clone carries a moved SNV cluster c, only the best prescreen_cluster_keep (per beam tree) by their gain in the
        cluster loss L_c at fixed usages (Scorer.prescreen_cluster_extensions; only L_c changes there) are screened.
        option_cache "on": the core caches the multiplicity option tables of the groups (cluster, segment) by what
        they depend on (Scorer.set_option_cache; the same losses).

        move_repair "on": a move of the polish that leaves copy-number events without effect (an event that sets the state
        its clone would have without it) loses those events (_repaired); "off": such a move is left out.

        doubling_search "polish" (with doubling "on"): when a sweep of every move finds none, polishing tries a doubling
        step (doubling_step): place, move, drop or push down a doubling, or put doublings in place of the copy-number
        events that stand in for one, judged after the fixed-u steps, and in the final polish after a polish of the
        changed tree (the look-ahead). In growth only the best kept tree of a step gets it. "off": doublings move only
        like single events. doubling_top, doubling_except, doubling_lookahead, doubling_lookahead_kind: how many
        candidates are followed up (see doubling_step).

        segment_step "on": copy-number events are placed by the segment step (segment_step()) instead of
        single-event moves. cluster_step "on": clusters are placed by the cluster step (cluster_step()) instead of
        single-cluster moves (cluster_sweep "on": they stay in the sweeps too). With either on, polishing alternates the fixed-u steps that are on to convergence
        (fixed_u_steps) with one sweep of the remaining structural moves (clone moves; moves of doublings, and of
        clusters or copy-number events whose step is off), and the kept trees of a growth step that are not
        polished get the fixed-u steps alone.

        reuse "on": polishing keeps the screened loss of every move (by its descriptor, see
        moves.py) across sweeps and re-screens only part of them (see polish), with a cache of
        scored trees within one polish, and the final polish is skipped when it would repeat the
        last sweep of the tree's polish in growth. reuse_top: the moves re-screened by their kept
        loss, as a multiple of the screen * 5 that are scored fully.
        move_filter: the frequency filter of filter.py on polishing moves ("shadow": computed and
        recorded, but every move is screened).

        recurrence "on": a copy-number event (s, B) may lie on several edges (Tree.valid(recurrence=True); the C++
        core's segment moves likewise). A copy-number event is then (key, clone) (Tree.instances): growth moves one
        such event into a new clone (_event_sources), polishing moves clones with their events, and parallel events
        arise only in the segment step (budget_step); the tree-level search adds no copy of an event.

        budget: None (no budget) or E, the most events a tree may have (Tree.num_events: every (edge, segment)
        copy-number event and every doubling count 1). With a budget, the segment step of fixed_u_steps is
        budget_step(E) (needs segment_step "on"); the start tree is brought to at most E events before growth, every
        tree the beam keeps has at most E events (a growth extension may have E + 1; the budget step after the growth
        step then forces a removal), and polishing moves that give more than E events are left out. m: the parallel
        events computed fully per add in budget_step (the pre-screen keeps the best m by the state-fraction term).

        segment_states: the states the copy-number moves of the segment step (segment_step, and budget_step by
        default) may set on segment s. "called": the called states bulk.cn_events(s) (not (1, 1)); "called+normal":
        also (1, 1) when some sample's call on s has mu_(1,1) > 0; "wide" (budget_step only): also the state of every
        clone on s ((1, 1) and states reached by a doubling, called or not). The budget step also lets moves set a
        state already set by an event of s.

        budget_schedule (with a budget E): "fixed", every step uses E; "linear", the budget at k clones is
        E_k = round(E_0 + (E - E_0) (k - k_0) / (K - k_0)) (budget_at), k_0 and E_0 the clone and event counts of the
        start tree and K the clone count grow() grows to: every tree kept at step k has at most E_k events, budget_step
        and polishing at step k use E_k; after grow() the budget is E again (a final polish uses E).

        doubling_events "on": a copy-number event may lie on a doubling edge and acts after the doubling (the state of
        s at w is the event's state, else (2a, 2b)); it must change the doubled state, a lost allele stays lost, at
        most one doubling per root path stays (Tree.valid with Tree.dev). The budget step (C++ core) places events on
        doubling edges like on any other edge, a doubling may go on a clone with copy-number events (Tree.has_slot),
        and polishing may add a doubling at the budget (the next budget step makes room with its forced drops). An SNV
        on such an edge with an event on its segment has three SNV birth positions (before the doubling, between it
        and the event, after the event; tree.snv_option_table), weighted by omega like the two positions elsewhere.
        "off": as before.

        cn_loss: the copy-number term of the loss (score()): "fractions", the squared error on the state fractions mu;
        "gaussian", the Gaussian on the observed mean copy numbers (bulk.copy_numbers). Every fixed-u evaluation of the
        core (segment losses, the pre-screens, the budget pass) uses the same term. With "gaussian" the candidate states
        of segment s (the events of growth and polishing, and the states the segment and budget steps may set) also
        hold the mirrored states of bulk.mirrored (Bulk.cn_states).

        prior "transition" (decifer2 docs/methods/transition-matrix.md): the prior "copy" on mutated copy numbers, and
        every score, segment loss and pre-screen adds -log P of the states (per segment, -log Q of both copy numbers on
        every edge) and of the doublings (Scorer.set_transition). There is no budget (budget must be None): every
        copy-number event and doubling is kept or not by the change of the objective. The segment step of
        fixed_u_steps is then _tm_segment_step (Scorer.segment_tm_pass: per segment the best of move, change of state,
        add (m parallel events computed after the pre-screen), drop and merge, at fixed u, while L_s falls), accepted
        as _fixed_u_step does. The parameters (transition_params, a transition.Params; None: the count estimates on
        the start tree) are re-estimated by hard EM (em_update: transition.counts and transition.estimate, gamma_sym
        "on": gamma_plus = gamma_minus) after every growth step from the best tree; the beam's losses are moved to the
        new parameters (-log P does not depend on u). self.tm_log: per growth step the objective and its terms.

        chat: the VAF denominator hat c_sp of the SNVs on s in sample p. "data" (default): hat c^a_sp + hat c^b_sp of
        the data (cn_loss "gaussian") or of the calls ("fractions"). "tree" (cn_loss "gaussian" only): the tree's mean
        copy number sum_v u_pv (a_{v,s} + b_{v,s}) (tree_chat), held fixed during every solve and set between solves by
        update_chat(tree, u) (or set_chat); until the first update it is the data's. The Search then works on a
        shallow copy of bulk whose vaf_denominator it sets, so every Python path (solve, choose_multiplicities, score)
        and the core (Scorer.set_chat) use the current one. L_s stays on the observed (hat c^a_sp, hat c^b_sp).

        precision_mode (with a finite precision): "exact" (default), the beta-binomial row loss per SNV, rows unmerged;
        "effective", the Search works on data.effective_counts(bulk, zeta) (reads k v, k d, k = 1 / (1 + (d - 1) /
        (zeta_p + 1))) with no precision: every path (core, choice of the mutated copy numbers, pre-screens, segment /
        cluster / transition passes, Python reference) sees only the effective counts, the rows are binomial /
        read-error and merge_rows applies. self.effective_precision: the zeta_p used (None otherwise)."""
        bulk, precision = _effective_of(bulk, precision, precision_mode)
        self.precision_mode = precision_mode
        self.effective_precision = getattr(bulk, "effective_precision", None)
        if chat not in ("data", "tree"):
            raise ValueError(f"chat must be 'data' or 'tree', not {chat!r}")
        if chat == "tree" and cn_loss != "gaussian":
            raise ValueError("chat 'tree' needs cn_loss 'gaussian'")
        if chat == "data" and getattr(bulk, "vaf_denominator", None) is not None:
            raise ValueError("chat 'data' with bulk.vaf_denominator set")
        if chat == "tree":
            bulk = copy.copy(bulk)
            bulk.vaf_denominator = None
        self.chat = chat
        self.bulk, self.beam, self.screen, self.log = bulk, beam, screen, log
        if prior not in ("copy", "none", "transition"):
            raise ValueError(f"prior must be copy, none or transition, not {prior!r}")
        self.tprior = prior == "transition"
        if gamma_sym not in ("off", "on"):
            raise ValueError("gamma_sym must be off/on")
        self.gamma_sym = gamma_sym == "on"
        if self.tprior and budget is not None:
            raise ValueError("prior 'transition' has no budget: budget must be None")
        if self.tprior and transition_params is None:
            transition_params = tm.estimate(tm.counts(start_tree(bulk, trunk), bulk.num_segments), self.gamma_sym)
        self.tparams = transition_params if self.tprior else None
        self.tm_log = []
        bulk.groups = _groups(bulk)
        if cn_loss not in ("fractions", "gaussian"):
            raise ValueError(f"cn_loss must be 'fractions' or 'gaussian', not {cn_loss!r}")
        self.events = all_events(bulk, cn_loss)
        if doubling not in ("off", "on"):
            raise ValueError("doubling must be off/on")
        self.doubling = doubling == "on"
        if move_repair not in ("off", "on") or doubling_search not in ("off", "polish"):
            raise ValueError("move_repair must be off/on and doubling_search off/polish")
        self.move_repair = move_repair == "on"
        self.doubling_search = self.doubling and doubling_search == "polish"
        self.doubling_top, self.doubling_except = int(doubling_top), int(doubling_except)
        self.doubling_lookahead, self.doubling_lookahead_kind = int(doubling_lookahead), int(doubling_lookahead_kind)
        if self.doubling_top < 1 or self.doubling_lookahead < 1 or min(self.doubling_except, self.doubling_lookahead_kind) < 0:
            raise ValueError("doubling_top and doubling_lookahead must be >= 1, doubling_except and doubling_lookahead_kind >= 0")
        self.trunk = trunk
        if growth_events not in ("clusters", "all", "prescreen") or segment_step not in ("off", "on"):
            raise ValueError("growth_events must be clusters/all/prescreen and segment_step off/on")
        self.growth_events, self.segment_step_on = growth_events, segment_step == "on"
        if cluster_step not in ("off", "on"):
            raise ValueError("cluster_step must be off/on")
        self.cluster_step_on = cluster_step == "on"
        if cluster_sweep not in ("off", "on"):
            raise ValueError("cluster_sweep must be off/on")
        self.cluster_sweep = cluster_sweep == "on"
        self.prescreen_keep = int(prescreen_keep)
        if prescreen_usage not in ("expand", "grid"):
            raise ValueError("prescreen_usage must be expand/grid")
        self.prescreen_usage = prescreen_usage
        if prescreen_clusters not in ("off", "on") or option_cache not in ("off", "on"):
            raise ValueError("prescreen_clusters and option_cache must be off/on")
        self.prescreen_clusters = prescreen_clusters == "on"
        self.prescreen_cluster_keep = int(prescreen_cluster_keep)
        self._prescreen_rank = {}  # Tree.key -> rank of its gain among its beam tree's copy-number extensions
        # the copy-number states the segment step may add on each segment: the called states (as all_events)
        # (with cn_loss "gaussian" also the mirrored states, Bulk.cn_states)
        self._add_states = [[tuple(b) for b in bulk.cn_states(s, cn_loss)] for s in range(bulk.num_segments)]
        if segment_states not in ("called", "called+normal", "wide"):
            raise ValueError("segment_states must be called, called+normal or wide")
        self.segment_states = segment_states
        # called+normal: (1, 1) added on the segments where some sample calls it
        self._add_states_normal = [x + ([NORMAL] if any(bulk.mu[p][s].get(NORMAL, 0.0) > 0 for p in range(bulk.num_samples))
                                         else []) for s, x in enumerate(self._add_states)]
        self.rounds = rounds
        if warm_state not in ("off", "on") or kappa_reuse not in ("off", "on") or batch_accept not in ("off", "on"):
            raise ValueError("warm_state, kappa_reuse and batch_accept must be off/on")
        self.merge_rows, self.screen_iterations = bool(merge_rows), int(screen_iterations)
        self.warm_state, self.kappa_reuse, self.batch_accept = warm_state == "on", kappa_reuse == "on", batch_accept == "on"
        self.error_rate = float(error_rate)
        self.vaf_cap = bool(vaf_cap)
        # beta-binomial precision zeta_p of the SNV rows (None: bulk.precision, else +inf); a number or (P,) array
        # ("auto" is resolved by the caller with resolve_precision(value, instance))
        self.precision = _precision_of(bulk, precision)
        self.cn_loss = cn_loss
        self.scorer = make_scorer(bulk, kappa, eps, threads=workers, prior=prior, alpha=alpha, merge_rows=self.merge_rows,
                                  warm_state=self.warm_state, error_rate=self.error_rate, cn_loss=cn_loss,
                                  transition=self.tparams, precision=self.precision, vaf_cap=self.vaf_cap)
        if hasattr(self.scorer, "set_option_cache"):
            self.scorer.set_option_cache(option_cache == "on")
        if recurrence not in ("off", "on"):
            raise ValueError("recurrence must be off/on")
        self.recurrence = recurrence == "on"
        if self.recurrence:
            self.scorer.set_recurrence(True)
        self.budget = None if budget is None else int(budget)
        if self.budget is not None and not self.segment_step_on:
            raise ValueError("a budget needs segment_step on (the budget step takes the segment step's place)")
        self.parallel_m = int(m)
        if budget_schedule not in ("fixed", "linear") or doubling_events not in ("off", "on"):
            raise ValueError("budget_schedule must be fixed/linear and doubling_events off/on")
        self.budget_schedule = budget_schedule
        self._E = self.budget  # the budget of the current step (budget_schedule linear: E_k during grow)
        self.doubling_events = doubling_events == "on"
        if self.doubling_events:
            self.scorer.set_doubling_events(True)
        self._kappa = {}  # Tree.key -> kappa of every sample in the tree's last full score (kappa_reuse)
        self.solves = 0
        if reuse not in ("off", "on") or move_filter not in ("off", "shadow", "on"):
            raise ValueError("reuse must be off/on and move_filter off/shadow/on")
        self.reuse, self.reuse_top, self.move_filter, self.reuse_scope = reuse, reuse_top, move_filter, reuse_scope
        self.merge = merge == "on"
        if polish_growth not in ("all", "best", "none") and not (polish_growth.startswith("every:")
                                                                 and polish_growth[6:].isdigit() and int(polish_growth[6:]) > 0):
            raise ValueError("polish_growth must be all, best, every:m (m >= 1) or none")
        self.polish_growth = polish_growth
        if refill not in ("off", "polished", "unpolished"):
            raise ValueError("refill must be off, polished or unpolished")
        self.refill = refill
        self.step_log = []  # per growth step: dict(k, distinct before refill, refill attempts, refills added)
        self.ffilter = None
        if move_filter != "off":
            L, U, z, n = prevalence_bounds(bulk, filter_alpha)
            self.ffilter = FrequencyFilter(L, U)
            self.filter_level = dict(alpha=filter_alpha, z=z, limits=n)
        self._cache, self._ctx, self._local_opt = None, "growth", {}
        self.stats = dict(time={}, accepted={}, sweeps={}, cache_hits=0, dup_polish=[0, 0, 0.0], merged=0, screened=dict(new=0, touched=0, top=0, full=0),
                          batch=dict(tried=0, kept=0, sweeps=0),
                          prescreen=dict(cn=0, kept=0, seconds=0.0, winner_ranks=[], kept_ranks=[]),
                          segment=dict(steps=0, passes=0, kept=0, fallback=0, fallback_kept=0, proposed=0, emptied=0,
                                       seconds_pass=0.0, seconds_solve=0.0),
                          cluster=dict(steps=0, passes=0, kept=0, fallback=0, fallback_kept=0, proposed=0, emptied=0,
                                       seconds_pass=0.0, seconds_solve=0.0),
                          budget=dict(steps=0, passes=0, kept=0, forced=0, fallback=0, fallback_kept=0, seconds_pass=0.0,
                                      seconds_solve=0.0),
                          repaired=0,
                          doubling_step=dict(calls=0, candidates=0, refitted=0, polished=0, accepted=0, seconds=0.0),
                          filter=dict(checked=0, filtered=0, filtered_clone=0, filtered_event=0, current_violates=0,
                                      filtered_in_top=0, filtered_below_lower=0, filtered_chosen=0, seconds=0.0,
                                      best_filtered_rank=None, sweeps=[]))

    def _map(self, cands, rounds=None, max_iterations=100000, states=None, kappa=None, keep_states=0):
        """(loss, lower bound, usages, kappa, state) of every (tree, initial usages). Within a polish
        with reuse on, a tree already scored with the same settings is taken from the cache.
        states: per candidate None or the ADMM state (warm_state) to start from; kappa: per
        candidate None or the kappa of every sample (kappa_reuse); keep_states: the states of the
        best keep_states scored trees are returned (else None)."""
        rounds = rounds or self.rounds
        out, todo = [None] * len(cands), list(range(len(cands)))
        if self._cache is not None:
            keys = [(t.key(), rounds, max_iterations) for t, _ in cands]
            todo = []
            for i, kk in enumerate(keys):
                if kk in self._cache:
                    out[i] = self._cache[kk]
                else:
                    todo.append(i)
            self.stats["cache_hits"] += len(cands) - len(todo)
        self.solves += len(todo)
        if not todo:
            return out
        t0 = time.time()
        trees, us = [_encode(cands[i][0]) for i in todo], [np.asarray(cands[i][1], dtype=float) for i in todo]
        if not (self.warm_state or self.kappa_reuse):
            loss, lower, u = self.scorer.score(trees, us, rounds, max_iterations)
            res = [(a, b, c, None, None) for a, b, c in zip(loss.tolist(), lower.tolist(), u)]
        else:
            d = self.scorer.score_ex(trees, us, rounds, max_iterations,
                                     None if states is None or not self.warm_state else [states[i] for i in todo],
                                     None if kappa is None or not self.kappa_reuse else [kappa[i] for i in todo],
                                     keep_states if self.warm_state else 0, False)
            res = list(zip(d["loss"].tolist(), d["lower"].tolist(), d["u"], list(d["kappa"]), d["states"]))
        phase = "screen" if (rounds, max_iterations) == (1, self.screen_iterations) else "full"
        tm = self.stats["time"].setdefault(f"{self._ctx} {phase}", [0, 0.0])
        tm[0] += len(todo)
        tm[1] += time.time() - t0
        for i, r in zip(todo, res):
            out[i] = r
            if self._cache is not None:
                self._cache[keys[i]] = r
            if phase == "full" and self.kappa_reuse and r[3] is not None and np.all(np.isfinite(r[3])):
                self._kappa[cands[i][0].key()] = r[3]
        return out

    def _screened(self, cands, keep, kappa=None):
        """Score every candidate with one round of alternation and at most screen_iterations
        iterations of fastppm-CN per sample (its loss is that of feasible usages), then the best
        `keep` of them fully. Returns the full results, the others marked infinite. kappa: per
        candidate, the kappa of its screen (kappa_reuse)."""
        cheap = self._map(cands, rounds=1, max_iterations=self.screen_iterations, kappa=kappa, keep_states=keep)
        order = np.argsort([r[0] for r in cheap])
        top = order[:keep]
        # started from the screen's usages (warm_state: from the screen's ADMM state)
        full = self._map([(cands[j][0], cheap[j][2]) for j in top], states=[cheap[j][4] for j in top])
        self._last_screen = (cheap, order, keep)
        out = [(np.inf, np.inf, None)] * len(cands)
        for j, r in zip(top, full):
            out[j] = r
        return out

    def events_of(self, tree):
        """The events moved or added on `tree` (tree.tree_events): self.events, the doublings of the tree
        and the copy-number events below each, and a new doubling if doubling is on."""
        if not self.doubling and not tree.has_doubling:
            return self.events
        return tree_events(tree, self.events, self.doubling)

    def _new_clone_candidates(self, tree, u, with_events=False):
        """Trees with one more clone, which carries one event moved or added to it (growth_events "clusters": an
        SNV cluster or a doubling only). with_events: (tree, usages, event) triples."""
        S, out = self.bulk.num_segments, []
        for e, v in self._event_sources(tree):
            if self.growth_events == "clusters" and e[0] not in ("c", "d"):
                continue
            t_minus, u_minus, contracted = tree.remove(e, u, self._at(e, v))
            if contracted is not None:
                continue  # e was the only event of its clone: moving it does not add a clone
            # a copy-number event below doubling d that is not in the tree is added only below d
            ext = t_minus.expand(e, u_minus, S, new_clone=True, existing=False,
                                 region_only=tree.has_doubling and v is None, recurrence=self.recurrence)
            out += [(x, uu, e) for x, uu in ext] if with_events else ext
        return out

    def _event_sources(self, tree):
        """(event, clone carrying it or None) for the events moved or added in growth, in the order of events_of: a
        cluster or doubling with its clone (None: not in the tree); with recurrence, a copy-number event key once per
        clone that carries it in its region (Tree.instances; each such (key, clone) is moved), or once with None if no
        clone does (it is added). Without recurrence every key has at most one clone, so this is events_of with
        node_of. No second instance of a key already in the tree is added: parallel events arise only in the budget
        step."""
        evs = self.events_of(tree)
        node = tree.node_of(cn=not self.recurrence)
        if not self.recurrence:
            return [(e, node.get(e)) for e in evs]
        inst, out = tree.instances(), []
        for e in evs:
            if e[0] == "s":
                out += [(e, v) for v in inst.get(e, [])] or [(e, None)]
            else:
                out.append((e, node.get(e)))
        return out

    def _at(self, e, v):
        """The `at` argument of Tree.remove for event e of clone v: the clone for a copy-number event with
        recurrence, else None (remove finds it)."""
        return v if self.recurrence and e[0] == "s" and v is not None else None

    GRID = (0.0, 0.25, 0.5, 0.75, 1.0)  # shares of the new clone in its parent's usage (prescreen_usage "grid")

    def _extensions(self, tree, u):
        """The extensions of a growth step from one beam tree: _new_clone_candidates, and with growth_events
        "prescreen" only the best prescreen_keep of those whose new clone carries a lone copy-number event (s, B),
        by the gain L_s(tree, u) - L_s(extension, its usages) of the segment loss at fixed usages (multiplicities
        and omega fitted there): at the usages expand gives an extension (a leaf takes half of its parent's usage,
        a clone splitting an edge 0) every other segment has the loss it has in the tree, so this gain is the
        extension's whole gain at those usages. Extensions keep their order.

        prescreen_usage "grid": the new clone w and its parent p share u_p + u_w (as at expand) in the proportions
        alpha in GRID (every sample alike), which leaves every other segment's loss unchanged too; an extension's gain
        is its best over alpha, and its screen starts from those usages.

        The copy-number extensions are enumerated and pre-screened in the C++ core (Scorer.prescreen_extensions);
        only those kept are built as trees. The same extensions, gains and order as _extensions_py."""
        if self.growth_events != "prescreen":
            return self._new_clone_candidates(tree, u)
        t0 = time.time()
        S = self.bulk.num_segments
        dnode = {d: v for v, d in enumerate(tree.dbl) if d is not None}
        srcs = self._event_sources(tree)
        evs = [e for e, _ in srcs]
        cn_items = []
        for e, v in srcs:
            if e[0] != "s":
                continue
            frm = -1 if v is None else v
            region = -2 if frm >= 0 or len(e) < 4 else dnode[e[3]]
            cn_items.append((e[1], e[2][0], e[2][1], frm, region))
        grid = self.prescreen_usage == "grid"
        res = self.scorer.prescreen_extensions(_encode(tree), np.asarray(u, dtype=float), cn_items,
                                               list(self.GRID) if grid else [], not grid, self.rounds) if cn_items else []
        base = self.scorer.segment_losses(_encode(tree), np.asarray(u, dtype=float), self.rounds, None, None) if res else None
        gain = np.array([base[cn_items[it][0]] - L for it, kind, p, v, L, a in res])
        gain[~np.isfinite(gain)] = -np.inf
        order = sorted(range(len(res)), key=lambda q: (-gain[q], q))
        n = len(res) if self.prescreen_keep < 0 else self.prescreen_keep
        rank = {q: r for r, q in enumerate(order)}
        kept = sorted(order[:n])
        by_item = {}
        for q in kept:
            by_item.setdefault(res[q][0], []).append(q)
        by_cl = self._prescreen_cluster_extensions(tree, u, evs, grid) if self.prescreen_clusters else None
        # build the kept extensions, in the order of _new_clone_candidates
        out, it = [], 0
        ncn = 0
        for e, src in srcs:
            if e[0] != "s":
                if self.growth_events == "clusters" and e[0] not in ("c", "d"):
                    continue
                t_minus, u_minus, contracted = tree.remove(e, u)
                if contracted is not None:
                    continue
                if by_cl is not None and e[0] == "c":
                    for kind, p, v, a in by_cl.get(e[1], []):
                        x, uu = t_minus.expand_at(e, u_minus, ("leaf", p) if kind == 0 else ("split", p, v))
                        if x is None or not x.valid(S, recurrence=self.recurrence):
                            continue
                        if a >= 0:
                            w = x.k - 1
                            tot = uu[:, p] + uu[:, w]
                            uu[:, w], uu[:, p] = a * tot, (1.0 - a) * tot
                        out.append((x, uu))
                    continue
                out += t_minus.expand(e, u_minus, S, new_clone=True, existing=False,
                                      region_only=tree.has_doubling and src is None, recurrence=self.recurrence)
                continue
            qs = by_item.get(it, [])
            it += 1
            if not qs:
                continue
            t_minus, u_minus, _ = tree.remove(e, u, self._at(e, src))
            for q in qs:
                _, kind, p, v, L, a = res[q]
                x, uu = t_minus.expand_at(e, u_minus, ("leaf", p) if kind == 0 else ("split", p, v))
                if a >= 0:
                    w = x.k - 1
                    tot = uu[:, p] + uu[:, w]
                    uu[:, w], uu[:, p] = a * tot, (1.0 - a) * tot
                self._prescreen_rank[x.key()] = rank[q]
                out.append((x, uu))
                ncn += 1
        ps = self.stats["prescreen"]
        ps["cn"] += len(res)
        ps["kept"] += ncn
        ps["seconds"] += time.time() - t0
        self._last_items = len(cn_items)  # copy-number pre-screen items of this tree (logged per growth step)
        return out

    def _prescreen_cluster_extensions(self, tree, u, evs, grid):
        """The cluster extensions kept by the cluster pre-screen (prescreen_clusters): {cluster: [(kind 0 leaf / 1
        split, p, v, share (-1: expand)), ...]} of the best prescreen_cluster_keep extensions of `tree` whose new clone
        carries a moved cluster, by the gain L_c(tree, u) - L_c(extension, its usages) of the cluster loss at fixed
        usages (only L_c changes there: Scorer.prescreen_cluster_extensions), at the usages expand gives or the best
        share of GRID (grid). Targets in the order of Tree.expand."""
        t0 = time.time()
        cls = [e[1] for e in evs if e[0] == "c"]
        res = self.scorer.prescreen_cluster_extensions(_encode(tree), np.asarray(u, dtype=float), cls,
                                                       list(self.GRID) if grid else [], not grid, self.rounds) if cls else []
        out = {}
        if res:
            base = self.scorer.cluster_losses(_encode(tree), np.asarray(u, dtype=float), self.rounds, None, None)
            gain = np.array([base[c] - L for c, kind, p, v, L, a in res])
            gain[~np.isfinite(gain)] = -np.inf
            order = sorted(range(len(res)), key=lambda q: (-gain[q], q))
            n = len(res) if self.prescreen_cluster_keep < 0 else self.prescreen_cluster_keep
            for q in sorted(order[:n]):
                c, kind, p, v, L, a = res[q]
                out.setdefault(c, []).append((kind, p, v, a))
        ps = self.stats["prescreen"]
        ps["clusters"] = ps.get("clusters", 0) + len(res)
        ps["clusters_kept"] = ps.get("clusters_kept", 0) + sum(len(x) for x in out.values())
        ps["seconds"] += time.time() - t0
        return out

    def _new_clone_nlp(self, tree):
        """{(p, s): x} under the transition prior: what a new clone below p (a leaf, or splitting an edge p -> v) that
        carries an event on s alone adds to -log P outside s: it keeps the states of p on every other segment, and its edge
        is no doubling (a factor 1 - gamma_d if a doubling could lie on it). 0 without the prior."""
        S, prm = self.bulk.num_segments, self.tparams
        if not self.tprior:
            return {(p, s): 0.0 for p in range(tree.k) for s in range(S)}
        st, reg, out = tree.states(S), tree.region(), {}
        for p in range(tree.k):
            stay = [-tm.log_q(st[s][p][0], st[s][p][0], prm) - tm.log_q(st[s][p][1], st[s][p][1], prm) for s in range(S)]
            tot = 0.0
            for x in stay:  # summed as in the core, segment s taken out at the end
                tot += x
            if reg[p] is None:
                tot += -math.log(1.0 - prm.gamma_d)
            out.update({(p, s): tot - stay[s] for s in range(S)})
        return out

    def _extensions_py(self, tree, u):
        """_extensions with every extension built in Python (the reference of the C++ pre-screen; without the cluster
        pre-screen)."""
        if self.growth_events != "prescreen":
            return self._new_clone_candidates(tree, u)
        t0 = time.time()
        items = self._new_clone_candidates(tree, u, with_events=True)
        cn = [j for j, (_, _, e) in enumerate(items) if e[0] == "s"]
        keep = set(range(len(items))) - set(cn)
        if cn:
            base = self.scorer.segment_losses(_encode(tree), np.asarray(u, dtype=float), self.rounds, None, None)
            enc = [_encode(items[j][0]) for j in cn]
            segs = [items[j][2][1] for j in cn]
            if self.prescreen_usage == "expand":
                L = self.scorer.segment_loss_batch(enc, [np.asarray(items[j][1], dtype=float) for j in cn], segs, self.rounds)
            else:
                us = []
                for j in cn:
                    x, uu, _ = items[j]
                    w = x.k - 1
                    p = x.parent[w]
                    tot = uu[:, p] + uu[:, w]
                    for a in self.GRID:
                        v = np.array(uu, dtype=float)
                        v[:, w], v[:, p] = a * tot, (1.0 - a) * tot
                        us.append(v)
                G = len(self.GRID)
                La = self.scorer.segment_loss_batch([e for e in enc for _ in range(G)], us, [x for x in segs for _ in range(G)],
                                                    self.rounds).reshape(len(cn), G)
                La[~np.isfinite(La)] = np.inf
                best = np.argmin(La, axis=1)
                L = La[np.arange(len(cn)), best]
                items = list(items)
                for q, j in enumerate(cn):
                    items[j] = (items[j][0], us[q * G + best[q]], items[j][2])
            # prior "transition": L_s holds -log P_s, the new clone's terms outside s are added
            new = self._new_clone_nlp(tree)
            L = L + np.array([new[items[j][0].parent[-1], s] for j, s in zip(cn, segs)])
            gain = np.array([base[x] for x in segs]) - L
            gain[~np.isfinite(gain)] = -np.inf
            order = sorted(range(len(cn)), key=lambda q: (-gain[q], q))
            for r, q in enumerate(order):
                self._prescreen_rank[items[cn[q]][0].key()] = r
            n = len(cn) if self.prescreen_keep < 0 else self.prescreen_keep
            keep |= {cn[q] for q in order[:n]}
        ps = self.stats["prescreen"]
        ps["cn"] += len(cn)
        ps["kept"] += sum(1 for j in cn if j in keep)
        ps["seconds"] += time.time() - t0
        return [(x, uu) for j, (x, uu, _) in enumerate(items) if j in keep]

    def grow(self, k):
        """Beam search from 2 to k clones (the normal clone included). Returns the final beam
        as (tree, usages, loss, lower bound), best first. self.history gets the best tree of
        every step, as (tree, usages, loss, lower bound)."""
        try:
            return self._grow(k)
        finally:
            self._E = self.budget  # after growth (a final polish): E

    def budget_at(self, kk, K, k0, E0):
        """The budget of the step to kk clones: E (budget_schedule fixed), or
        E_k = round(E_0 + (E - E_0) (kk - k_0) / (K - k_0)) (linear)."""
        if self.budget is None or self.budget_schedule == "fixed":
            return self.budget
        if K <= k0:
            return self.budget
        return int(round(E0 + (self.budget - E0) * (kk - k0) / (K - k0)))

    def _with_dev(self, tree):
        """The tree with Tree.dev set to doubling_events (a copy if it differs)."""
        if tree.dev == self.doubling_events:
            return tree
        t = tree.copy()
        t.dev = self.doubling_events
        return t

    def _check_limit(self, tree):
        """ValueError if a start tree of infinite loss has a copy-number state above MAX_COPIES copies of an allele, on a
        segment with SNVs (or, prior "transition", on any): no search from it can be scored."""
        used = set(self.bulk.seg.tolist())
        bad = [(s, tuple(b)) for x in tree.cn for s, b in sorted(x.items())
               if max(b) > MAX_COPIES and (self.tprior or s in used)]
        if bad:
            raise ValueError(f"the start tree has copy-number states with more than {MAX_COPIES} copies of an allele, the "
                             "limit of the prior on mutated copy numbers: "
                             + ", ".join(f"segment {self.bulk.segment_ids[s]} in state {tuple(int(y) for y in b)}" for s, b in bad)
                             + "; leave these segments out of the instance, or start from trunk 'normal'")

    def _grow(self, k):
        P = self.bulk.num_samples
        t0 = self._with_dev(start_tree(self.bulk, self.trunk))
        k0, E0 = t0.k, t0.num_events()
        self._E = self.budget_at(k0, k, k0, E0)
        self.budget_log = [dict(k=k0, E=self._E)]
        if self.log and self.budget is not None and self.budget_schedule == "linear":
            self.log(f"  budget schedule linear: k_0={k0}, E_0={E0}, K={k}, E={self.budget}; E_k "
                     f"{[(x, self.budget_at(x, k, k0, E0)) for x in range(k0, k + 1)]}")
        self._ctx = "growth"
        r = self._map([(t0, np.tile([0.2, 0.8], (P, 1)))])[0]
        if not np.isfinite(r[0]):
            self._check_limit(t0)
        beam = [(t0, r[2], r[0], r[1])]
        if self.budget is not None and t0.num_events() > self._E:
            if self.log:
                self.log(f"  start tree: {t0.num_events()} events, loss {r[0]:.1f}; budget step to E={self._E}")
            t1, u1, l1, lo1, info = self.budget_step(t0, r[2], r[0], r[1], self._E, where="start tree")
            if info["over"]:
                raise RuntimeError(f"the start tree cannot be brought to {self._E} events")
            beam = [(t1, u1, l1, lo1)]
        self.history = [beam[0]]
        if self.tprior:
            self.tm_record(k0, beam[0])
        start = time.time()
        for kk in range(3, k + 1):
            self._E = self.budget_at(kk, k, k0, E0)
            if self.log and self.budget is not None and self.budget_schedule == "linear":
                self.log(f"  {kk} clones (step start): budget E_k={self._E}")
            cands = []
            self._prescreen_rank = {}
            per_tree, items = [], []
            tstep = time.time()
            for t, u, *_ in beam:
                ka = self._kappa.get(t.key())
                self._last_items = None
                ext = self._extensions(t, u)
                per_tree.append(len(ext))
                items.append(self._last_items)
                cands += [(x, uu, ka) for x, uu in ext]
            cands = _dedupe(cands)
            if self.log and (self.recurrence or self.budget is not None):
                self.log(f"  {kk} clones (step start): {len(beam)} beam trees with {[b[0].num_events() for b in beam]} "
                         f"events; extensions per beam tree {per_tree} (copy-number pre-screen items {items}), "
                         f"{len(cands)} distinct candidates, {time.time() - tstep:.1f}s; screening")
            kappa = [c[2] for c in cands]
            cands = [(x, uu) for x, uu, _ in cands]
            self._ctx = "growth"
            res = self._screened(cands, self.screen * self.beam, kappa=kappa)
            ranked = sorted(zip(cands, res), key=lambda x: x[1][0])
            if self.log and (self.recurrence or self.budget is not None):
                self.log(f"  {kk} clones (screened): {len(cands)} screened, {self.screen * self.beam} scored fully, best "
                         f"{ranked[0][1][0]:.1f} with {ranked[0][0][0].num_events()} events, {time.time() - tstep:.1f}s; "
                         f"budget steps / polishing of the kept trees")
            kept = [(t, r[2], r[0], r[1]) for (t, _), r in ranked[: self.beam] if np.isfinite(r[0])]
            if not kept:
                raise RuntimeError(f"no valid tree with {kk} clones")
            if self.growth_events == "prescreen":  # pre-screen ranks of the kept extensions with a copy-number event
                pr = [self._prescreen_rank.get(t.key()) for t, *_ in kept]
                self.stats["prescreen"]["winner_ranks"].append(pr[0])
                self.stats["prescreen"]["kept_ranks"].append([x for x in pr if x is not None])
            beam, seen, visited = [], set(), set()
            n_pol = self._polished_at(kk, k, len(kept))
            for i, (t, u, loss, lower) in enumerate(kept):
                if i >= n_pol:  # kept unpolished, with its full score (with the segment step on: after it)
                    if self.segment_step_on or self.cluster_step_on:
                        t, u, loss, lower, _ = self.fixed_u_steps(t, u, loss, lower, where=f"{kk} clones, tree {i + 1}")
                    beam.append((t, u, loss, lower))
                    continue
                tp = time.time()
                r = self.polish(t, u, loss, lower, log=False, ctx="polish-grow", where=f"{kk} clones, tree {i + 1}",
                                visited=visited if self.merge else None, doubling_step=i == 0)
                if r is None:  # merged into an earlier polish of this step
                    self.stats["merged"] += 1
                    continue
                beam.append(r[:4])
                # polishes that end on a tree an earlier polish of this step ended on (dropped below)
                dup = beam[-1][0].key() in seen
                seen.add(beam[-1][0].key())
                self.stats["dup_polish"][0] += 1
                self.stats["dup_polish"][1] += int(dup)
                self.stats["dup_polish"][2] += (time.time() - tp) if dup else 0.0
            beam = _dedupe(sorted(beam, key=lambda b: b[2]))  # of equal trees, the one of least loss
            if self.budget is not None:  # a tree left above E (no valid removal: budget_step's "over") leaves the beam
                over = [b for b in beam if b[0].num_events() > self._E]
                if over and self.log:
                    self.log(f"  {kk} clones: {len(over)} kept trees above E={self._E} events dropped")
                beam = [b for b in beam if b[0].num_events() <= self._E]
                if not beam:
                    raise RuntimeError(f"no tree with {kk} clones and at most {self._E} events")
            distinct, tries, added = len(beam), 0, 0
            if self.refill != "off" and len(beam) < self.beam:
                tries, added = self._refill(beam, cands, ranked, len(kept), kk, visited,
                                            polish=self.refill == "polished" and n_pol == len(kept))
            beam = sorted(beam, key=lambda b: b[2])
            self.step_log.append(dict(k=kk, distinct=distinct, tries=tries, added=added, candidates=len(cands),
                                      per_tree=per_tree, items=items, events=[b[0].num_events() for b in beam]))
            if self.budget_schedule != "fixed" and self.budget is not None:
                self.step_log[-1]["E"] = self._E
            if self.tprior:  # hard EM: the parameters from the best tree; the beam's losses under the new parameters
                before, nb = beam[0][2], [self.nlp(b[0]) for b in beam]
                self.em_update(beam[0][0], where=f"{kk} clones")
                beam = sorted(self.reprior(beam, nb), key=lambda b: b[2])
                self.tm_record(kk, beam[0], before)
            self.history.append(beam[0])
            if self.log:
                ref = f", refill {added} of {tries} tried" if self.refill != "off" and distinct < self.beam else ""
                ev = f", events {beam[0][0].num_events()}" if self.budget is not None or self.recurrence else ""
                if self.budget is not None and self.budget_schedule != "fixed":
                    ev += f" (E_k={self._E})"
                self.log(f"  {kk} clones: {len(cands)} candidates, {n_pol} of {len(kept)} kept trees polished, "
                         f"{distinct} distinct{ref}, best {beam[0][2]:.1f}{ev}, {time.time() - start:.1f}s")
        return beam

    def _refill(self, beam, cands, ranked, n_kept, kk, visited, polish):
        """Fill `beam` (distinct trees, changed in place) up to self.beam trees from the step's
        extensions not used yet: first the fully scored ones by their full loss, then the next ones
        by screen rank, fully scored a few at a time. With polish, each is polished (merge applies:
        one that merges, or ends on a tree already in the beam, is dropped). At most screen * beam
        extensions are tried. A tree already in the beam takes the place of its entry if its loss is
        lower. Returns (tried, added)."""
        def known(e):
            if e[0].key() not in keys:
                return False
            i = next(i for i, b in enumerate(beam) if b[0].key() == e[0].key())
            if e[2] < beam[i][2]:
                beam[i] = e
            return True
        keys = {b[0].key() for b in beam}
        cap = self.screen * self.beam
        pool = [(t, r[2], r[0], r[1]) for (t, _), r in ranked[n_kept:] if np.isfinite(r[0])]
        cheap, order, keep = self._last_screen
        rest = [j for j in order[keep:].tolist() if np.isfinite(cheap[j][0])]
        tried = added = 0
        while len(beam) < self.beam and tried < cap:
            if not pool:
                if not rest:
                    break
                nxt, rest = rest[:self.beam], rest[self.beam:]
                self._ctx = "growth"
                full = self._map([(cands[j][0], cheap[j][2]) for j in nxt], states=[cheap[j][4] for j in nxt])
                pool = sorted([(cands[j][0], r[2], r[0], r[1]) for j, r in zip(nxt, full) if np.isfinite(r[0])],
                              key=lambda x: x[2])
                continue
            t, u, loss, lower = pool.pop(0)
            tried += 1
            if known((t, u, loss, lower)):
                continue
            if polish:
                r = self.polish(t, u, loss, lower, log=False, ctx="polish-grow", where=f"{kk} clones, refill {tried}",
                                visited=visited if self.merge else None, doubling_step=False)
                if r is None:
                    self.stats["merged"] += 1
                    continue
                t, u, loss, lower = r[:4]
                if known((t, u, loss, lower)):
                    continue
            beam.append((t, u, loss, lower))
            keys.add(t.key())
            added += 1
        return tried, added

    def _polished_at(self, kk, k, n):
        """How many of the n kept trees (best first) of the step to kk clones are polished:
        all, the best only, all every m steps (kk - 2 a multiple of m) and at the last step, or none."""
        pg = self.polish_growth
        if pg == "all":
            return n
        if pg == "best":
            return min(1, n)
        if pg == "none":
            return 0
        m = int(pg[6:])
        return n if (kk - 2) % m == 0 or kk == k else 0

    # ------------------------------------------------------------- polishing

    def _ok(self, tree):
        """Lost alleles stay lost, and every copy-number event changes the state of its clone."""
        S = self.bulk.num_segments
        if not tree.valid(S, recurrence=self.recurrence):
            return False
        if self.recurrence:  # valid has checked the rest
            return True
        return all(tree.base_state(v, s, S) != b for v in range(1, tree.k) for s, b in tree.cn[v].items())

    def _repaired(self, tree):
        """`tree` without the copy-number events that set the state their clone has anyway (dropping one changes no
        clone's state, so one pass finds them all); None if a clone is then left without events or the tree is still not
        valid (a lost allele regained, two doublings on one path)."""
        S = self.bulk.num_segments
        cn = [{s: b for s, b in x.items() if v == 0 or tuple(tree.base_state(v, s, S)) != tuple(b)}
              for v, x in enumerate(tree.cn)]
        t = Tree(tree.parent, tree.clusters, cn, tree.dbl, tree.dev)
        return t if not self._empty(t) and self._ok(t) else None

    def _clone_moves(self, tree, u):
        """Trees with the same number of clones, from moves of whole clones:
        (a) reattach a clone, with its subtree and everything on its edge, under another parent;
        (b) remove a clone (its children attach to its parent) and put everything on its edge on
            a new clone, as a leaf or splitting an edge;
        (c) swap everything on the edges of two clones."""
        return [(t, uu) for _, t, uu, _ in mv.clone_moves(tree, u)]

    def _event_moves(self, tree, u):
        """Trees with the same number of clones, from moving one event (or dropping a
        copy-number event)."""
        return [(t, uu) for _, t, uu, _ in mv.event_moves(tree, u, self.events_of(tree), self.bulk.num_segments,
                                                         recurrence=self.recurrence)]

    def _polish_moves(self, tree, u):
        """(tree, usages, kind, descriptor, involved labels) of every valid move, without repeats. With the segment
        step on, the single-event moves are those of clusters and doublings only (the segment step places the
        copy-number events). With a budget, moves that give more than E events (a new doubling at E) are left out.
        With recurrence, clone moves carry the clone's copy-number events. A move that leaves copy-number events without
        effect loses them (move_repair "on") or is left out (_ok)."""
        S = self.bulk.num_segments
        events = self.events_of(tree)
        if self.segment_step_on:
            events = [e for e in events if e[0] != "s"]
        if self.cluster_step_on and not self.cluster_sweep:
            events = [e for e in events if e[0] != "c"]
        cands = [(t, uu, "clone", d, inv) for d, t, uu, inv in mv.clone_moves(tree, u)]
        cands += [(t, uu, "event", d, inv) for d, t, uu, inv in mv.event_moves(tree, u, events, S, recurrence=self.recurrence)]
        out = []
        for c in _dedupe(cands):
            if c[0].key() == tree.key():
                continue
            if not self._ok(c[0]):
                t = self._repaired(c[0]) if self.move_repair else None
                if t is None or t.key() == tree.key():
                    continue
                c = (t,) + c[1:]
                self.stats["repaired"] += 1
            out.append(c)
        if self.budget is not None and not self.doubling_events:  # doubling_events on: a doubling may be added at E
            out = [c for c in out if c[0].num_events() <= self._E]
        return _dedupe(out)

    def _doubling_candidates(self, tree):
        """[(tree, descriptor)] of the doubling changes of doubling_step, without repeats, each with the copy-number events
        it leaves without effect dropped (_repaired); a change whose tree is not valid is left out. W: the clones whose
        edge carries a doubling.
          ("on", v)      a new doubling on clone v; the doublings above or below v are removed (one per path);
          ("move", w, v) the doubling of w moved to v (doublings above or below v removed as for "on");
          ("drop", w)    the doubling of w removed;
          ("down", w)    the doubling of w replaced by one on every child of w;
          ("events", x)  the copy-number events of x that set a segment to twice the state of x's parent removed, and a
                         doubling placed on every child of x with none in its subtree: a doubling that the events of x
                         stand in for, put on the branches below x;
          ("except", y)  the subtree of y taken out of the doubling of w above it: that doubling replaced by one on every
                         clone that hangs off the path from w to y (the events below y that undid it are dropped)."""
        k, ch, st = tree.k, tree.children(), tree.states(self.bulk.num_segments)
        below = [None] * k
        for v in reversed(tree.preorder()):
            below[v] = {v}.union(*(below[c] for c in ch[v]))
        cur = frozenset(v for v in range(k) if tree.dbl[v] is not None)
        out, seen = [], {tree.key()}

        def add(on, desc, cn=None):
            """The tree with doublings on the clones `on` and the copy-number events cn (None: those of tree)."""
            if 0 in on or any(w != v and w in below[v] for v in on for w in on):
                return
            dbl = [None] * k
            for j, v in enumerate(sorted(on)):
                dbl[v] = j
            t = self._repaired(Tree(tree.parent, tree.clusters, tree.cn if cn is None else cn, dbl, tree.dev))
            if t is None or t.key() in seen:
                return
            seen.add(t.key())
            out.append((t, desc))

        for v in range(1, k):
            if v in cur:
                continue
            rest = cur - {w for w in cur if w in below[v] or v in below[w]}
            add(rest | {v}, ("on", v))
            for w in sorted(rest):
                add((rest - {w}) | {v}, ("move", w, v))
        for w in sorted(cur):
            add(cur - {w}, ("drop", w))
            if ch[w]:
                add((cur - {w}) | set(ch[w]), ("down", w))
        for x in range(1, k):
            if x in cur or not ch[x]:
                continue
            p = tree.parent[x]
            twice = {s for s, b in tree.cn[x].items() if tuple(b) == (2 * st[s][p][0], 2 * st[s][p][1]) != tuple(st[s][p])}
            if twice:
                cn = [dict(y) for y in tree.cn]
                cn[x] = {s: b for s, b in cn[x].items() if s not in twice}
                add(cur | {c for c in ch[x] if not below[c] & cur}, ("events", x), cn)
        for w in sorted(cur):
            for y in sorted(below[w] - {w}):
                path = [y]
                while path[-1] != w:
                    path.append(tree.parent[path[-1]])
                side = {c for q in path[1:] for c in ch[q] if c not in path}
                add((cur - {w}) | side, ("except", y))
        if self.budget is not None and not self.doubling_events:
            out = [c for c in out if c[0].num_events() <= self._E]
        return out

    def doubling_step(self, tree, u, loss, lower, where="", log=True, lookahead=False):
        """The best change of the tree's doublings (_doubling_candidates), judged after the copy-number events are placed
        again: a doubling changes the base state of every segment below it, so the loss of the changed tree as it is
        says little. Returns (tree, u, loss, lower), or None if no change is below the lower bound of the current tree.

        1. Every candidate is scored fully from u. Its loss after the fixed-u steps is predicted as that loss minus the
           gain of one segment pass at its usages (_predicted).
        2. The fixed-u steps are run for: the best doubling_top by the prediction, the best by the loss as it is, every
           "events" candidate, and the best doubling_except "except" candidates by the prediction.
        3. lookahead False (growth): the best of those trees is the result.
           lookahead True (the final polish): the best doubling_lookahead of them, and the best doubling_lookahead_kind of
           the "events" and of the "except" candidates, are polished (at most 20 moves, no doubling step); the best of
           the polished trees is the result, since a doubling may pay off only once the clones below it have moved.

        The counts of 2 and 3 are a limit on the running time, not derived from the model: a candidate that ranks below
        them is not followed up, so a step that returns None does not show that no doubling change lowers the loss."""
        t0 = time.time()
        tree = self._with_dev(tree)
        cands = self._doubling_candidates(tree)
        if not cands:
            return None
        st = self.stats["doubling_step"]
        st["calls"] += 1
        st["candidates"] += len(cands)
        res = self._map([(t, u) for t, _ in cands])
        pred = self._predicted([t for t, _ in cands], res)
        finite = [i for i in range(len(cands)) if np.isfinite(pred[i])]
        by_pred = sorted(finite, key=lambda i: (pred[i], i))
        order = by_pred[:self.doubling_top] + sorted(finite, key=lambda i: (res[i][0], i))[:1]
        for kind, n in (("events", None), ("except", self.doubling_except)):
            order += [i for i in by_pred if cands[i][1][0] == kind and i not in order][:n]
        fit, tried, polished = {}, [], []
        for i in dict.fromkeys(order):
            fit[i] = self.fixed_u_steps(cands[i][0], res[i][2], res[i][0], res[i][1],
                                        where=f"{where} doubling {cands[i][1]}".strip())[:4]
            tried.append((cands[i][1], round(res[i][0] - loss, 1), round(pred[i] - loss, 1), round(fit[i][2] - loss, 1)))
        st["refitted"] += len(fit)
        if self._E is not None:  # a doubling added at E for which the budget step found no room
            fit = {i: f for i, f in fit.items() if f[0].num_events() <= self._E}
        by_fit = sorted(fit, key=lambda i: (fit[i][2], i))
        best = fit[by_fit[0]] if by_fit else None
        if lookahead and by_fit:
            sel = by_fit[:self.doubling_lookahead]
            for kind in ("events", "except"):
                sel += [i for i in by_fit if cands[i][1][0] == kind and i not in sel][:self.doubling_lookahead_kind]
            ctx = self._ctx
            for i in sel:
                r = self.polish(*fit[i], max_sweeps=20, log=False, ctx="polish-lookahead",
                                where=f"{where} lookahead {cands[i][1]}".strip(), doubling_step=False)
                polished.append((cands[i][1], round(fit[i][2] - loss, 1), round(r[2] - loss, 1), len(r[4])))
                if r[2] < best[2]:
                    best = r[:4]
            st["polished"] += len(sel)
            self._ctx = ctx
            if self.reuse == "on":  # the polishes above closed the cache of the polish this step belongs to
                self._cache = {}
        accept = best is not None and best[2] < lower
        st["accepted"] += int(accept)
        st["seconds"] += time.time() - t0
        if self.log:
            head = "  doubling step" if log and not where else f"    {where} doubling step"
            self.log(f"{head}: {len(cands)} candidates; (change, as it is, predicted, after the fixed-u steps) {tried}"
                     + (f"; (change, after the fixed-u steps, after its polish, moves) {polished}" if lookahead else "")
                     + f"{' accepted' if accept else ''}, {time.time() - t0:.1f}s")
        return best if accept else None

    def _predicted(self, trees, res):
        """Per tree with full score res[i]: its loss minus the gain of one pass of the segment step under the transition
        prior at its usages (without that prior: its loss)."""
        out = [r[0] for r in res]
        if not (self.tprior and self.segment_step_on):
            return out
        idx = [i for i, r in enumerate(res) if np.isfinite(r[0])]
        if idx:
            g = self.scorer.segment_tm_gains([_encode(trees[i]) for i in idx], [np.asarray(res[i][2], dtype=float) for i in idx],
                                             self._states_for(self.segment_states), self.rounds, 1000, self.parallel_m,
                                             self.segment_states == "wide")
            for i, x in zip(idx, g.tolist()):
                out[i] -= x
        return out

    def polish(self, tree, u, loss, lower, max_sweeps=50, log=True, ctx="polish-final", where="", visited=None,
               doubling_step=True):
        """Apply the best of all clone moves and single-event moves while its loss is below
        the lower bound of the current tree (so the move certainly lowers the minimum of
        fastppm-CN, for the chosen multiplicities), at most max_sweeps moves. Returns
        (tree, u, loss, lower, moves).

        A sweep screens moves and scores the best screen * 5 of the screened ones fully. Without
        reuse every sweep screens every move. With reuse, the first sweep screens every move and
        keeps each move's screened loss minus the loss of the current tree; after a move m is
        applied, the next sweep screens the moves not seen before, the moves that involve a
        clone m changed or an ancestor of one (moves.affected), and the best reuse_top * screen * 5
        of the others by their kept difference. A sweep of part of the moves that finds no move
        is followed by a sweep of every move, so polishing stops only when a sweep of every move
        finds none (a local optimum for all moves, as without reuse).
        The frequency filter ("on") leaves out the moves whose tree fails it, when the current
        tree passes it (filter.py).
        With batch_accept, a sweep that applies a move also applies its other fully scored moves
        below the lower bound that involve other clones and events, each confirmed by a full score
        (_batch).

        doubling_step True (with doubling_search "polish"): when a sweep of every move finds none, a doubling step is
        tried (doubling_step(); with its look-ahead in the final polish only), and after an accepted one the sweeps go on.

        With `visited` (a set of tree keys, shared by the polishes of one growth step), the polish
        stops and returns None when its current tree is one an earlier polish of the step went
        through: from there it would most likely end where that polish ended, a tree the beam
        has already. The keys of its own current trees are added to `visited` at the end."""
        S, keep, reuse = self.bulk.num_segments, self.screen * 5, self.reuse == "on"
        tree = self._with_dev(tree)
        n_top = self.reuse_top * keep
        self._ctx = ctx
        if reuse:
            self._cache = {}
        done, store, full_next, prev, converged, sweep = [], {}, True, None, False, 0
        doubling_step = doubling_step and self.doubling_search
        lookahead = ctx == "polish-final"
        trail = []
        fs = self.stats["filter"]
        seg_key = None  # the tree the last fixed-u steps ended on
        while sum(d not in ("segment", "cluster") for d in done) < max_sweeps:
            if (self.segment_step_on or self.cluster_step_on) and tree.key() != seg_key:
                tree, u, loss, lower, steps = self.fixed_u_steps(tree, u, loss, lower, where=where, log=log)
                done += steps
                seg_key = tree.key()
            if visited is not None and (not trail or trail[-1] != tree.key()):
                if tree.key() in visited:
                    if self.log:
                        self.log(f"    {where}: merged into an earlier polish after {len(done)} moves")
                    self._cache = None
                    visited.update(trail)
                    return None
                trail.append(tree.key())
            sweep += 1
            t0 = time.time()
            cands = self._polish_moves(tree, u)
            flt, ex0 = np.zeros(len(cands), dtype=bool), 0.0
            if self.ffilter is not None and cands:
                tf = time.time()
                ex0 = self.ffilter.check([tree])[0]
                fs["current_violates"] += int(ex0 > 0)
                if ex0 == 0:  # a current tree that fails the checks is still too coarse for them
                    flt = self.ffilter.check([c[0] for c in cands]) > 0
                fs["seconds"] += time.time() - tf
                fs["checked"] += len(cands)
                fs["filtered"] += int(flt.sum())
                fs["filtered_clone"] += sum(1 for c, f in zip(cands, flt) if f and c[2] == "clone")
                fs["filtered_event"] += sum(1 for c, f in zip(cands, flt) if f and c[2] == "event")
            idx = [i for i in range(len(cands)) if not (self.move_filter == "on" and flt[i])]
            partial = reuse and not full_next
            info = ""
            if partial:
                A = mv.affected(prev, tree, S, ancestors=self.reuse_scope == "ancestors")
                must, rest, n_new = [], [], 0
                for i in idx:
                    d = cands[i][3]
                    if d not in store:
                        must.append(i)
                        n_new += 1
                    elif cands[i][4] & A:
                        must.append(i)
                    else:
                        rest.append(i)
                rest.sort(key=lambda i: store[cands[i][3]])
                chosen = set(must) | set(rest[:n_top])
                sel = [i for i in idx if i in chosen]
                sc = self.stats["screened"]
                sc["new"] += n_new
                sc["touched"] += len(must) - n_new
                sc["top"] += min(n_top, len(rest))
                info = f" (new {n_new}, touched {len(must) - n_new}, by kept loss {min(n_top, len(rest))})"
            else:
                sel = idx
                if reuse:
                    self.stats["screened"]["full"] += len(sel)
            ka = self._kappa.get(tree.key()) if self.kappa_reuse else None
            cheap = self._map([(cands[i][0], cands[i][1]) for i in sel], rounds=1, max_iterations=self.screen_iterations,
                              kappa=[ka] * len(sel), keep_states=keep)
            if reuse:
                for i, r in zip(sel, cheap):
                    store[cands[i][3]] = r[0] - loss
            order = np.argsort([r[0] for r in cheap])[:keep]
            # started from the screen's usages (warm_state: from the screen's ADMM state)
            full = self._map([(cands[sel[j]][0], cheap[j][2]) for j in order], states=[cheap[j][4] for j in order])
            res = {sel[j]: r for j, r in zip(order, full)}
            if not res:
                converged = True
                break
            j = min(res, key=lambda i: (res[i][0], i))
            if self.move_filter == "shadow":
                self._shadow(cands, flt, sel, cheap, res, j, lower, where, sweep, ex0)
            accept = res[j][0] < lower
            self.stats["sweeps"][ctx] = self.stats["sweeps"].get(ctx, 0) + 1
            if self.log:
                filt = f", filtered {int(flt.sum())}" if self.ffilter is not None else ""
                head = f"  polish sweep {sweep}" if log else f"    {where} sweep {sweep}"
                self.log(f"{head}: {len(cands)} trees, screened {len(sel)}{info}{filt}, best {res[j][0]:.1f} "
                         f"({res[j][0] - loss:+.1f}, {cands[j][2]} move){' accepted' if accept else ''}, "
                         f"{time.time() - t0:.1f}s")
            if not accept:
                if partial:
                    full_next = True
                    continue
                r = self.doubling_step(tree, u, loss, lower, where=where, log=log, lookahead=lookahead) if doubling_step else None
                if r is not None:
                    tree, u, loss, lower = r
                    done.append("doubling")
                    store, full_next = {}, True
                    continue
                converged = True
                break
            prev, prev_lower = tree, lower
            tree, u, loss, lower = cands[j][0], res[j][2], res[j][0], res[j][1]
            done.append(cands[j][2])
            self.stats["accepted"][ctx] = self.stats["accepted"].get(ctx, 0) + 1
            if self.batch_accept:
                tree, u, loss, lower = self._batch(cands, res, j, prev_lower, tree, u, loss, lower, done, ctx, where, log)
            full_next = False
        if self._E is not None and tree.num_events() > self._E:  # a doubling added at E, max_sweeps reached: make room
            tree, u, loss, lower, steps = self.fixed_u_steps(tree, u, loss, lower, where=where, log=log)
            done += steps
        self._cache = None
        if visited is not None:
            visited.update(trail)
        # (not when the final polish would do more: a doubling step, or one with look-ahead)
        if converged and reuse and (not self.doubling_search or (doubling_step and lookahead)):
            self._local_opt[tree.key()] = np.array(u)
        return tree, u, loss, lower, done

    # ------------------------------------------------------------ fixed-u steps: segment step, cluster step

    def _with_segments(self, tree, change):
        """Copy of the tree with the copy-number events of every segment s in `change` replaced by change[s]
        (a list of (clone, x, y))."""
        t = tree.copy()
        for s, evs in change.items():
            for v in range(t.k):
                t.cn[v].pop(s, None)
            for w, x, y in evs:
                t.cn[w][s] = (x, y)
        return t

    def _with_clusters(self, tree, change):
        """Copy of the tree with every cluster c in `change` moved from clone change[c][0] to clone change[c][1]."""
        t = tree.copy()
        for c, (v, w) in change.items():
            t.clusters[v].discard(c)
            t.clusters[w].add(c)
        return t

    @staticmethod
    def _empty(t):
        return [v for v in range(1, t.k) if not t.clusters[v] and not t.cn[v] and t.dbl[v] is None]

    def _fixed_u_step(self, name, tree, u, loss, lower, propose, build, removes, where, log):
        """Passes of a fixed-u step until one changes nothing. propose(tree, u) gives {key: (gain at u, change)},
        changes of independent parts of the tree (segments, clusters); build(tree, {key: change}) applies them;
        removes(tree, key, change, v) whether the change takes an event off clone v. All changes are applied
        together (a clone left without events takes back the events of the change of least gain that removed one,
        until none is empty) and the tree is scored fully from u; it is kept if its loss is below the current
        loss; if not, the changes are applied one at a time in order of their gain at u, each kept if the full
        loss falls. Returns (tree, u, loss, lower, passes that changed the tree)."""
        st = self.stats[name]
        st["steps"] += 1
        kept = 0
        head = f"  {name}" if log and not where else f"    {where} {name}"
        while True:
            t0 = time.time()
            prop = propose(tree, u)
            st["passes"] += 1
            st["seconds_pass"] += time.time() - t0
            if not prop:
                break
            change = {k: c for k, (g, c) in prop.items()}
            gain = {k: g for k, (g, c) in prop.items()}
            st["proposed"] += len(change)
            emptied = 0
            while True:
                t2 = build(tree, change)
                empty = self._empty(t2)
                if not empty:
                    break
                key = min((k for k in change if removes(tree, k, change[k], empty[0])), key=lambda k: (gain[k], k))
                del change[key]
                emptied += 1
            st["emptied"] += emptied
            if not change:
                break
            t1 = time.time()
            r = self._map([(t2, u)])[0] if self._ok(t2) else None
            n_kept = 0
            if r is not None and r[0] < loss:
                tree, u, loss, lower = t2, r[2], r[0], r[1]
                n_kept = len(change)
                st["kept"] += 1
                how = "all kept"
            else:  # one change at a time, by gain at u
                st["fallback"] += 1
                for key in sorted(change, key=lambda k: (-gain[k], k)):
                    t3 = build(tree, {key: change[key]})
                    if self._empty(t3) or not self._ok(t3):
                        continue
                    r3 = self._map([(t3, u)])[0]
                    if r3[0] < loss:
                        tree, u, loss, lower = t3, r3[2], r3[0], r3[1]
                        n_kept += 1
                st["fallback_kept"] += n_kept
                how = f"together {r[0] if r is not None else float('inf'):.1f}, not lower; one at a time kept {n_kept}"
            st["seconds_solve"] += time.time() - t1
            if self.log:
                self.log(f"{head} pass: {len(change)} {'segments' if name == 'segment' else 'clusters'} changed (gain at u "
                         f"{sum(gain[k] for k in change):.1f}{f', {emptied} reverted for an empty clone' if emptied else ''}), "
                         f"{how}, loss {loss:.1f}, {time.time() - t0:.1f}s")
            if n_kept == 0:
                break
            kept += 1
        return tree, u, loss, lower, kept

    def segment_step(self, tree, u, loss, lower, where="", log=True):
        """The segment step to convergence: copy-number events placed per segment at fixed usages.

        A pass computes, in the C++ core at the usages u of the current tree, for every segment s independently,
        the moves of the copy-number events of s (move one to another clone, drop one, change its state, add a
        called state not in the tree), each applied while it lowers the segment loss L_s at u (Scorer.segment_pass;
        the loss at u is the sum of L_s over s); the segments' changes are then applied as _fixed_u_step says.
        Returns (tree, u, loss, lower, passes that changed the tree).

        At u, the multiplicities and the SNV birth weights omega of the groups (c, s) of every candidate are fitted
        as a full score fits them (omega from the uniform start: a moved event changes which groups have two SNV
        birth positions); kappa does not enter the loss at u, and the full scores predict it as always."""
        if self.segment_states == "wide":
            raise NotImplementedError("segment_step with segment_states wide is not supported (budget_step only)")

        def propose(t, uu):
            res = self.scorer.segment_pass(_encode(t), np.asarray(uu, dtype=float), self._states_for(self.segment_states),
                                           self.rounds, 1000)
            return {s: (base - best, evs) for s, base, best, m, evs in res if m > 0}
        return self._fixed_u_step("segment", tree, u, loss, lower, propose, self._with_segments,
                                  lambda t, s, ch, v: s in t.cn[v], where, log)

    def cluster_step(self, tree, u, loss, lower, where="", log=True):
        """The cluster step to convergence: SNV clusters placed at fixed usages. Moving cluster c changes only
        the loss L_c of its SNVs at u (rows and prior; Scorer.cluster_pass, in parallel over the clusters): every
        cluster's best other clone by L_c, if its clone keeps another event; the clusters' moves are then applied
        as _fixed_u_step says (conflicts that would empty a clone: the move of least gain is undone).
        Multiplicities and omega at u as in segment_step."""
        def propose(t, uu):
            res = self.scorer.cluster_pass(_encode(t), np.asarray(uu, dtype=float), self.rounds)
            return {c: (base - best, (v, w)) for c, v, base, best, w in res if w >= 0}
        return self._fixed_u_step("cluster", tree, u, loss, lower, propose, self._with_clusters,
                                  lambda t, c, ch, v: ch[0] == v, where, log)

    def fixed_u_steps(self, tree, u, loss, lower, where="", log=True):
        """The segment step and the cluster step (those that are on), alternated until neither changes the tree.
        Returns (tree, u, loss, lower, names of the kept passes)."""
        done = []
        while True:
            changed = False
            seg = (self._tm_segment_step if self.tprior else
                   self.segment_step if self.budget is None else self._budget_segment_step)
            for name, on, step in (("segment", self.segment_step_on, seg),
                                   ("cluster", self.cluster_step_on, self.cluster_step)):
                if not on:
                    continue
                tree, u, loss, lower, kept = step(tree, u, loss, lower, where=where, log=log)
                done += [name] * kept
                changed |= kept > 0
            if not changed or not (self.segment_step_on and self.cluster_step_on):
                break
        return tree, u, loss, lower, done

    def _tm_segment_step(self, tree, u, loss, lower, where="", log=True):
        """The segment step of fixed_u_steps under the transition prior: passes of Scorer.segment_tm_pass (per segment,
        at fixed u, the best of move, change of state, add, drop and merge while L_s, with -log P_s, falls; the states
        of segment_states, m = self.m parallel events per add after the pre-screen), applied and accepted as
        _fixed_u_step says. Returns (tree, u, loss, lower, passes that changed the tree)."""
        tree = self._with_dev(tree)
        states = self._states_for(self.segment_states)
        wide = self.segment_states == "wide"
        head = f"  segment" if log and not where else f"    {where} segment"

        def propose(t, uu):
            t0 = time.time()
            if self.log:
                self.log(f"{head} pass (transition): {t.num_events()} events, segment moves at fixed u ...")
            res = self.scorer.segment_tm_pass(_encode(t), np.asarray(uu, dtype=float), states, self.rounds, 1000,
                                              self.parallel_m, wide)
            out = {s: (base - best, evs) for s, base, best, mv_, evs in res if mv_ > 0}
            if self.log:
                self.log(f"{head} pass (transition): {len(out)} segments with moves ({sum(r[3] for r in res)} moves), "
                         f"gain at u {sum(g for g, _ in out.values()):.1f}, {time.time() - t0:.1f}s; re-solving")
            return out
        return self._fixed_u_step("segment", tree, u, loss, lower, propose, self._with_segments,
                                  lambda t, s, ch, v: s in t.cn[v] and all(w != v for w, x, y in ch), where, log)

    # ------------------------------------------------------------ transition prior: hard EM, terms of the objective

    def nlp(self, tree):
        """-log P of a tree under the current parameters (Scorer.log_prior)."""
        seg, dt = self.scorer.log_prior(_encode(tree))
        return -(float(np.sum(seg)) + float(dt))

    def em_update(self, tree, where=""):
        """Hard EM: the parameters re-estimated from the counts on `tree` (transition.estimate; gamma_sym), set on the
        scorer, logged. Returns the new transition.Params. If they changed, the losses kept under the old ones are dropped:
        the scored trees of polish (_cache) and the local optima (_local_opt, which let the final polish be skipped). Kept
        are _kappa (the penalty factors come from the rows of the solve; -log P is a constant there) and the core's option
        tables (functions of the states alone)."""
        c = tm.counts(tree, self.bulk.num_segments)
        old, new = self.tparams, tm.estimate(c, self.gamma_sym)
        self.tparams = new
        self.scorer.set_transition(True, *new.tuple())
        if new != old:
            self._local_opt = {}
            if self._cache is not None:
                self._cache = {}
        self.tm_params_log = getattr(self, "tm_params_log", [])
        self.tm_params_log.append(dict(where=where, counts=c, params=new.as_dict(), time=time.time()))
        if self.log:
            f = lambda p: (f"gamma+ {p.gamma_plus:.5g}, gamma- {p.gamma_minus:.5g}, xi {p.xi:.5g}, "
                           f"gamma_d {p.gamma_d:.5g}")
            self.log(f"  EM{' ' + where if where else ''}: counts n {c['n']}, n+ {c['n_plus']}, n- {c['n_minus']}, "
                     f"sum|delta| {c['abs_delta']}, doublings {c['doublings']} of {c['eligible']} eligible edges; "
                     f"{f(old)} -> {f(new)}")
        return new

    def reprior(self, entries, nlp_before):
        """(tree, u, loss, lower, ...) entries with loss and lower moved to the current parameters, given each entry's
        -log P under the parameters it was scored with (nlp_before): -log P does not depend on u, so loss - nlp_before
        + (-log P now) is the score under the new parameters."""
        out = []
        for e, nb in zip(entries, nlp_before):
            d = self.nlp(e[0]) - nb
            out.append((e[0], e[1], e[2] + d, e[3] + d) + tuple(e[4:]))
        return out

    def em_entry(self, entry, where=""):
        """em_update from entry's tree, and the entry (tree, u, loss, lower, ...) under the new parameters."""
        nb = self.nlp(entry[0])
        self.em_update(entry[0], where=where)
        return self.reprior([entry], [nb])[0]

    def terms(self, tree, u, loss):
        """The objective's terms at (tree, u, loss): L_s (sum of Scorer.frac_losses at u), -log P, and L_SNV = loss -
        L_s - (-log P) (SNV rows and the prior on mutated copy numbers)."""
        Ls = float(np.sum(self.scorer.frac_losses(_encode(tree), np.asarray(u, dtype=float))))
        nlp = self.nlp(tree) if self.tprior else 0.0
        return dict(objective=float(loss), L_s=Ls, nlp=nlp, L_SNV=float(loss) - Ls - nlp)

    def tm_record(self, k, entry, before=None):
        """Log and keep (self.tm_log) the objective and its terms, the copy-number events, doublings, recurrent (s, B)
        pairs and the parameters of a best tree."""
        t, u, loss = entry[0], entry[1], entry[2]
        d = dict(k=k, **self.terms(t, u, loss), objective_before_em=None if before is None else float(before),
                 cn_events=sum(len(x) for x in t.cn), doublings=sum(x is not None for x in t.dbl),
                 recurrent=len(t.recurrent()), params=self.tparams.as_dict(), time=time.time())
        self.tm_log.append(d)
        if self.log:
            p = self.tparams
            self.log(f"  {k} clones (transition): objective {d['objective']:.1f}"
                     f"{'' if before is None else f' ({before:.1f} before EM)'}, L_SNV {d['L_SNV']:.1f}, L_s {d['L_s']:.1f}, "
                     f"-log P {d['nlp']:.1f}; {d['cn_events']} copy-number events, {d['doublings']} doublings, "
                     f"{d['recurrent']} recurrent (s, B); gamma+ {p.gamma_plus:.5g}, gamma- {p.gamma_minus:.5g}, "
                     f"xi {p.xi:.5g}, gamma_d {p.gamma_d:.5g}")
        return d

    def _budget_segment_step(self, tree, u, loss, lower, where="", log=True):
        """The segment step of fixed_u_steps under the budget: budget_step(E) to convergence. Returns (tree, u, loss,
        lower, passes that changed the tree)."""
        key = tree.key()
        tree, u, loss, lower, info = self.budget_step(tree, u, loss, lower, self._E, where=where, log=log)
        return tree, u, loss, lower, (info["kept"] if tree.key() != key else 0)

    @staticmethod
    def _budget_allocate(res, N, E, tol=1e-9):
        """Allocate the count-changing moves of a budget pass (Scorer.segment_budget_pass results `res`) across the
        segments, for a tree with N events and budget E. Every segment takes its count-neutral moves. A segment then
        takes a prefix of its add sequence or of its removal sequence (never both); marginal gains and costs are those
        of the sequences at fixed u. In order:
          A. removals, cheapest next step first, while the tree has more than E events or the step lowers L_s;
          B. below E, adds, largest next gain first, while the gain is positive and the tree has fewer than E events;
          C. at E, swaps: the largest next add gain g and the cheapest next removal cost c, in two different
             segments, both taken while g > c; one swap at a time, A and B again after each.
        Returns ({s: (gain at u, events [(clone, x, y)], change of the count)}, units, events after): units are the
        lists of segments whose changes go together (a swap's two segments; every other segment alone)."""
        seg = {r[0]: r for r in res}
        mode, taken = {}, {s: 0 for s in seg}

        def L_at(s):
            r = seg[s]
            j = taken[s]
            if j == 0:
                return r[2]
            return (r[5] if mode[s] == "add" else r[6])[j - 1][0]

        def nxt(s, kind):
            if mode.get(s, kind) != kind:
                return None
            seq = seg[s][5] if kind == "add" else seg[s][6]
            j = taken[s]
            if j >= len(seq) or not np.isfinite(seq[j][0]):
                return None
            d = L_at(s) - seq[j][0]
            return d if kind == "add" else -d  # add: gain; removal: cost

        def best(kind, skip=None):
            out = None
            for s in seg:
                if s == skip:
                    continue
                x = nxt(s, kind)
                if x is None:
                    continue
                if out is None or (x > out[0] if kind == "add" else x < out[0]):
                    out = (x, s)
            return out

        def take(s, kind):
            mode[s] = kind
            taken[s] += 1

        count, swaps = N, []
        while True:
            while True:  # A
                b = best("rm")
                if b is None or not (count > E or b[0] < -tol):
                    break
                take(b[1], "rm")
                count -= 1
            while count < E:  # B
                b = best("add")
                if b is None or b[0] <= tol:
                    break
                take(b[1], "add")
                count += 1
            if count != E:  # C, one swap at a time (then A and B again: a sequence's next step may gain)
                break
            a, r = best("add"), best("rm")
            if a is None or r is None:
                break
            if a[1] == r[1]:
                r2, a2 = best("rm", skip=a[1]), best("add", skip=r[1])
                opts = [x for x in ((a, r2), (a2, r)) if x[0] is not None and x[1] is not None]
                if not opts:
                    break
                a, r = max(opts, key=lambda x: x[0][0] - x[1][0])
            if a[0] - r[0] <= tol:
                break
            take(a[1], "add")
            take(r[1], "rm")
            swaps.append((a[1], r[1]))
        plan = {}
        for s, r in seg.items():
            j = taken[s]
            if j == 0:
                if r[3] > 0:
                    plan[s] = (r[1] - r[2], list(r[4]), 0)
                continue
            seq = r[5] if mode[s] == "add" else r[6]
            plan[s] = (r[1] - seq[j - 1][0], list(seq[j - 1][2]), j if mode[s] == "add" else -j)
        paired = {x for p in swaps for x in p}
        units = [list(p) for p in swaps if p[0] in plan and p[1] in plan] + [[s] for s in plan if s not in paired]
        return plan, units, count

    def _states_for(self, states):
        """The add_states lists of the segment moves for a segment_states value (see Search)."""
        if states == "called+normal":
            return self._add_states_normal
        if states in ("called", "wide"):
            return self._add_states
        raise ValueError(f"states must be called, called+normal or wide, not {states!r}")

    def budget_step(self, tree, u, loss, lower, E, m=None, max_passes=100, add_seq=3, rm_seq=None, max_moves=1000,
                    fallback_max=40, states=None, where="", log=True):
        """The segment step under a budget of E events (every (edge, segment) copy-number event and every doubling
        count 1; Tree.num_events), copy-number events only (clusters, doublings and the topology stay).

        A pass computes, at the usages u of the current tree and for every segment s independently, the count-neutral
        moves to convergence and from there a greedy add sequence (new states, and parallel events (s, B) of a state
        already on s, pre-screened by the state-fraction term to the best m per add) and a greedy removal sequence
        (drops, merges at the lowest common ancestor) (Scorer.segment_budget_pass); _budget_allocate chooses the
        changes. Acceptance after re-solving the usages (a full score from u):
          - forced pass (the current tree has more than E events): the changes are kept whatever the loss;
          - otherwise: all changes together are kept if the loss falls; if not, the units (a swap's two segments, or
            one segment) are applied one at a time in order of their gain at u (at most fallback_max), each kept if
            the loss falls and the tree keeps at most E events.
        Passes stop when one keeps nothing (or after max_passes). Among the trees with at most E events met, the one
        of lowest loss is returned (if none has at most E events: the last tree, with info["over"] True; this happens
        only when every remaining event is the last event of its clone). An event leaves a clone only if the clone
        keeps another event (fastppm-CN needs every clone to differ from its parent); a clone left without events by
        changes of several segments takes back the change of least gain that removed one. rm_seq: the length of the
        removal sequences (None: enough for the excess over E spread over the segments with events, at least 3).
        The states the moves may set: the called states add_states[s] and the states on s, those set by the events of s
        states (None: the search's segment_states): "called", "called+normal" or "wide" (see Search); with "wide" the
        states on s are those of every clone on s, which adds (1, 1) and the states reached by a doubling.
        Returns (tree, u, loss, lower, info) with info dict(passes, kept, forced, history: per pass a dict)."""
        S, st = self.bulk.num_segments, self.stats["budget"]
        tree = self._with_dev(tree)
        m = self.parallel_m if m is None else m
        states = self.segment_states if states is None else states
        self._states_for(states)
        st["steps"] += 1
        head = f"  budget E={E}" if log and not where else f"    {where} budget E={E}"
        best = (tree, u, loss, lower) if tree.num_events() <= E else None
        hist = []
        for npass in range(1, max_passes + 1):
            N = tree.num_events()
            t0 = time.time()
            if rm_seq is None:
                nseg = max(1, sum(1 for s in range(S) if any(s in x for x in tree.cn)))
                rs = max(3, int(np.ceil(3 * max(0, N - E) / nseg)) + 1)
            else:
                rs = rm_seq
            res = self.scorer.segment_budget_pass(_encode(tree), np.asarray(u, dtype=float), self._states_for(states),
                                                  self.rounds, max_moves, m, False, add_seq, rs, states == "wide")
            st["passes"] += 1
            tp = time.time() - t0
            st["seconds_pass"] += tp
            plan, units, n_after = self._budget_allocate(res, N, E)
            forced = N > E
            info = dict(pass_=npass, events_before=N, forced=forced, segments=len(plan), seconds_pass=tp,
                        screened=int(sum(r[7] for r in res)), evaluated=int(sum(r[8] for r in res)),
                        adds=sum(1 for g, e, d in plan.values() if d > 0), removals=sum(1 for g, e, d in plan.values() if d < 0))
            if self.log:
                self.log(f"{head} pass {npass}: {N} events, segment pass {tp:.1f}s, {len(plan)} segments changed "
                         f"({info['adds']} adding, {info['removals']} removing; parallel adds screened {info['screened']}, "
                         f"computed {info['evaluated']}), gain at u {sum(g for g, e, d in plan.values()):.1f}; re-solving")
            if not plan:
                hist.append(info)
                break
            change = {s: p[1] for s, p in plan.items()}
            gain = {s: p[0] for s, p in plan.items()}
            was = set(self._empty(tree))  # clones without events before (none in a search tree)
            while True:
                t2 = self._with_segments(tree, change)
                empty = [v for v in self._empty(t2) if v not in was]
                if not empty:
                    break
                v = empty[0]
                key = min((s for s in change if s in tree.cn[v] and all(w != v for w, x, y in change[s])),
                          key=lambda s: (gain[s], s))
                for un in units:  # a swap's two changes go together
                    if key in un:
                        for x in un:
                            change.pop(x, None)
            units = [[s for s in un if s in change] for un in units]
            units = [un for un in units if un]
            t2 = self._with_segments(tree, change)
            t1 = time.time()
            r = self._map([(t2, u)])[0] if self._ok(t2) else None
            n_kept = 0
            if r is not None and np.isfinite(r[0]) and (forced or (r[0] < loss and t2.num_events() <= E)):
                how = "forced, kept" if forced and not r[0] < loss else "all kept"
                tree, u, loss, lower = t2, r[2], r[0], r[1]
                n_kept = len(change)
                st["kept"] += 1
                st["forced"] += int(forced)
            elif forced:
                raise RuntimeError(f"budget pass: the forced changes give an invalid tree or an infinite loss ({r})")
            else:
                st["fallback"] += 1
                order = sorted(units, key=lambda un: (-sum(gain[s] for s in un), un))[:fallback_max]
                for un in order:
                    t3 = self._with_segments(tree, {s: change[s] for s in un})
                    if t3.num_events() > E or len(self._empty(t3)) > len(self._empty(tree)) or not self._ok(t3):
                        continue
                    r3 = self._map([(t3, u)])[0]
                    if r3[0] < loss:
                        tree, u, loss, lower = t3, r3[2], r3[0], r3[1]
                        n_kept += len(un)
                st["fallback_kept"] += n_kept
                how = (f"together {r[0] if r is not None else float('inf'):.1f}, not lower; one at a time "
                       f"({len(order)} of {len(units)} units tried) kept {n_kept} segments")
            ts = time.time() - t1
            st["seconds_solve"] += ts
            info.update(kept=n_kept, how=how, loss=loss, events_after=tree.num_events(), seconds_solve=ts)
            hist.append(info)
            if tree.num_events() <= E and (best is None or loss < best[2]):
                best = (tree, u, loss, lower)
            if self.log:
                self.log(f"{head} pass {npass}: {how}, loss {loss:.1f}, {tree.num_events()} events, solve {ts:.1f}s")
            if n_kept == 0:
                break
        over = best is None
        if not over:
            tree, u, loss, lower = best
        elif self.log:
            self.log(f"{head}: no tree with at most {E} events reached ({tree.num_events()} events left)")
        return tree, u, loss, lower, dict(passes=len(hist), kept=sum(1 for h in hist if h.get("kept")), history=hist,
                                          over=over)

    def _batch(self, cands, res, j, threshold, tree, u, loss, lower, done, ctx, where, log):
        """Batch acceptance: after the sweep's move j, the sweep's other fully scored moves whose loss is
        below `threshold` (the lower bound of the tree the sweep started from) are tried in order of
        loss. A move is applied (by its descriptor) to the current tree if the clones it involves are
        disjoint from those of every move applied in this sweep and it moves another event; the result
        is scored fully from the current usages and kept only if its loss is below the current tree's
        lower bound, so every kept move still certainly lowers the loss. Returns the current tree."""
        S, b = self.bulk.num_segments, self.stats["batch"]
        used = set(cands[j][4])
        ev = {cands[j][3][1]} if cands[j][3][0] == "event" else set()
        kept = 0
        for i in sorted(res, key=lambda i: (res[i][0], i)):
            if i == j or not res[i][0] < threshold:
                continue
            d = cands[i][3]
            if cands[i][4] & used or (d[0] == "event" and d[1] in ev):
                continue
            try:
                t2, u2 = mv.apply(tree, u, d, S)
            except (KeyError, ValueError, IndexError):
                continue
            if t2 is not None and self.move_repair and not self._ok(t2):
                t2 = self._repaired(t2)
            if t2 is None or t2.key() == tree.key() or not self._ok(t2):
                continue
            r2 = self._map([(t2, u2)])[0]
            b["tried"] += 1
            if r2[0] < lower:
                tree, u, loss, lower = t2, r2[2], r2[0], r2[1]
                used |= cands[i][4]
                if d[0] == "event":
                    ev.add(d[1])
                done.append(cands[i][2])
                kept += 1
                self.stats["accepted"][ctx] = self.stats["accepted"].get(ctx, 0) + 1
        b["kept"] += kept
        b["sweeps"] += int(kept > 0)
        if self.log and kept:
            head = "  polish" if log else f"    {where}"
            self.log(f"{head}: batch acceptance kept {kept} more moves, now {loss:.1f}")
        return tree, u, loss, lower

    def _shadow(self, cands, flt, sel, cheap, res, j, lower, where, sweep, ex0):
        """Shadow mode of the frequency filter: record how the filtered moves did."""
        fs = self.stats["filter"]
        rank = {i: r for r, i in enumerate(np.argsort([c[0] for c in cheap]).tolist())}
        pos = {i: q for q, i in enumerate(sel)}
        bad = [i for i in sel if flt[i]]
        in_top = [i for i in bad if i in res]
        below = [i for i in in_top if res[i][0] < lower]
        fs["filtered_in_top"] += len(in_top)
        fs["filtered_below_lower"] += len(below)
        fs["filtered_chosen"] += int(bool(flt[j]))
        best = min((rank[pos[i]] + 1 for i in bad), default=None)
        if best is not None and (fs["best_filtered_rank"] is None or best < fs["best_filtered_rank"]):
            fs["best_filtered_rank"] = best
        fs["sweeps"].append(dict(where=where or "final", sweep=sweep, moves=len(cands), current_excess=float(ex0), filtered=len(bad),
                                 best_rank=best, in_top=len(in_top), below_lower=len(below), chosen=bool(flt[j]),
                                 top=[dict(screen=cheap[pos[i]][0], full=res[i][0], lower=lower) for i in in_top]))

    def is_local_opt(self, tree, u):
        """Whether a polish with reuse ended on this tree and these usages with a sweep of every
        move that found none (so polishing it again would repeat that sweep)."""
        x = self._local_opt.get(tree.key())
        return x is not None and np.array_equal(x, np.asarray(u))

    def set_chat(self, chat):
        """Set the VAF denominators (P x S; chat "tree") on the bulk copy and the core; the caches of scored trees
        (polish reuse, local optima, kappa) are cleared, since their losses used the old denominators."""
        if self.chat != "tree":
            raise ValueError("set_chat needs chat 'tree'")
        x = np.array(chat, dtype=float)
        if x.shape != (self.bulk.num_samples, self.bulk.num_segments) or not np.all(np.isfinite(x)) or not np.all(x > 0):
            raise ValueError("chat must be (samples x segments), positive and finite")
        self.bulk.vaf_denominator = x
        self.scorer.set_chat(np.ascontiguousarray(x))
        if self._cache is not None:
            self._cache = {}
        self._local_opt, self._kappa = {}, {}

    def update_chat(self, tree, u, floor=0.05):
        """set_chat(tree_chat(tree, u)). Returns dict(max_delta = max_{p,s} |new - old|, clamped = number of (p, s) at
        the floor, median_vs_data = median_{p,s} |new - (hat c^a_sp + hat c^b_sp)|)."""
        new, clamped = tree_chat(self.bulk, tree, u, floor)
        old = self.bulk.chat_of(self.cn_loss)
        data = self.bulk.copy_numbers[:, :, 0] + self.bulk.copy_numbers[:, :, 1]
        out = dict(max_delta=float(np.max(np.abs(new - old))), clamped=clamped,
                   median_vs_data=float(np.median(np.abs(new - data))))
        self.set_chat(new)
        return out

    def close(self):
        pass


# ------------------------------------------------------------------- evaluation

def true_tree(bulk, truth):
    """The true tree as a Tree: each cluster on the edge where its SNVs are introduced, and
    every change of state on its edge (called or not)."""
    parent, k = truth["parent"], len(truth["parent"])
    clusters = [set() for _ in range(k)]
    for c in range(bulk.cluster.max() + 1):
        clusters[int(truth["arises"][bulk.cluster == c][0])].add(c)
    st = truth["states"]
    cn = [{s: st[s][v] for s in range(bulk.num_segments) if v > 0 and st[s][v] != st[s][parent[v]]} for v in range(k)]
    return Tree(parent, clusters, cn)


def agreement(t, truth, events):
    """Fraction of ordered pairs of events (placed in both trees) with the same ancestor
    relation: over all pairs, and by type (cc: clusters, ss: copy-number events, cs: mixed)."""
    r1, r2 = relations(t, events), relations(truth, events)
    out = ancestor_agreement(t, truth, events)
    common = [p for p in r1 if p in r2]
    out["all"] = float(np.mean([r1[p] == r2[p] for p in common])) if common else float("nan")
    return out


def order_counts(bulk, tree, M):
    """For every copy-number event (s, B) on an edge (p -> w) that also carries clusters:
    {(w, s): {c: [before, undetermined, after, unmatched]}}, counting the SNVs of each cluster
    c on the edge that lie on s. An SNV arose before the change if its multiplicities M[i]
    (over the clones) come only from the options of an SNV introduced before it, after the
    change if only from those introduced after it, and is undetermined if from both. Unmatched
    counts SNVs whose multiplicities are not among the options (none, for an inferred tree).
    Clusters without SNVs on s are left out."""
    S = bulk.num_segments
    st, ch, dbl = tree.states(S), tree.children(), tree.doubled()
    out = {}
    for w in range(1, tree.k):
        for s in tree.cn[w]:
            kinds = None
            for c in sorted(tree.clusters[w]):
                idx = np.flatnonzero((bulk.cluster == c) & (bulk.seg == s))
                if len(idx) == 0:
                    continue
                if kinds is None:
                    kinds = snv_option_kinds(st[s], ch, tree.parent, w, True, doubled=dbl)
                n = [0, 0, 0, 0]
                for i in idx:
                    b, a = kinds.get(tuple(int(x) for x in M[i]), (None, None))
                    n[3 if b is None else 1 if (b and a) else 0 if b else 2] += 1
                out.setdefault((w, s), {})[c] = n
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("instance")
    ap.add_argument("--clones", default="true", help="number of clones, the normal clone included ('true': as in the true tree)")
    ap.add_argument("--beam", type=int, default=10)
    ap.add_argument("--workers", type=int, default=8)
    ap.add_argument("--kappa", type=float, default=-1.0)
    ap.add_argument("--eps", type=float, default=1.0)
    ap.add_argument("--screen", type=int, default=3)
    ap.add_argument("--prior", choices=["none", "copy", "transition"], default=None,
                    help="transition (default without --budget): the prior on mutated copy numbers in the choice of "
                         "multiplicities, and -log P of the transition matrix on states and doublings (no budget; hard EM); "
                         "copy (default with --budget): the prior on mutated copy numbers alone, so without a budget "
                         "copy-number events cost nothing; none: best fit alone")
    ap.add_argument("--transition-params", type=str, default=None,
                    help="with --prior transition: JSON file of the start parameters {gamma_plus, gamma_minus, xi, gamma_d} "
                         "(default: the count estimates on the start tree)")
    ap.add_argument("--gamma-sym", choices=["off", "on"], default="on",
                    help="with --prior transition: gamma_plus = gamma_minus in the EM")
    ap.add_argument("--polish-reuse", choices=["off", "on"], default="on",
                    help="polishing keeps the screened losses of moves across sweeps and re-screens part of them")
    ap.add_argument("--polish-merge", choices=["off", "on"], default="on",
                    help="stop a polish in growth when it reaches a tree an earlier polish of the same step went through")
    ap.add_argument("--polish-growth", default="all",
                    help="polishing inside growth: all (every kept tree at every step), best (the best kept tree only), "
                         "every:m (all kept trees every m steps and at the last step), none")
    ap.add_argument("--final-polish", choices=["best", "beam"], default="best",
                    help="at the end, polish the best tree (best) or every tree of the final beam and keep the best (beam)")
    ap.add_argument("--beam-refill", choices=["off", "polished", "unpolished"], default="off",
                    help="refill a beam left with fewer than --beam distinct trees from the step's next extensions "
                         "(polished, or entering unpolished with their full scores)")
    ap.add_argument("--reuse-scope", choices=["ancestors", "direct"], default="direct",
                    help="with --polish-reuse on: re-screen the moves involving a clone the last move changed "
                         "(direct), or also an ancestor of one (ancestors)")
    ap.add_argument("--reuse-top", type=int, default=3,
                    help="with --polish-reuse on: moves re-screened by their kept loss, as a multiple of screen * 5")
    ap.add_argument("--move-filter", choices=["off", "shadow", "on"], default="off",
                    help="frequency filter on polishing moves (shadow: computed and recorded, every move screened)")
    ap.add_argument("--merge-rows", choices=["off", "on"], default="on",
                    help="fastppm-CN solves one row per (segment, chosen multiplicities) with the reads summed (same loss)")
    ap.add_argument("--screen-iterations", type=int, default=10,
                    help="iterations of fastppm-CN per sample in a screen (one round of alternation)")
    ap.add_argument("--warm-state", choices=["off", "on"], default="on",
                    help="solves of a tree after its first, and full scores of screened candidates, start from the full "
                         "ADMM state of the previous solve (not only its usages)")
    ap.add_argument("--kappa-reuse", choices=["off", "on"], default="on",
                    help="screens take kappa per sample from the tree they come from instead of predicting it")
    ap.add_argument("--batch-accept", choices=["off", "on"], default="off",
                    help="after a polishing sweep's move, also apply its other fully scored moves below the lower bound "
                         "that involve other clones and events, each confirmed by a full score")
    ap.add_argument("--read-error", default="auto",
                    help="read-error rate nu of the SNV row loss, a number in [0, 1/2), or auto: the value of the "
                         "instance's noise.json (key error_rate) if present, else 0 (the binomial loss)")
    ap.add_argument("--vaf-cap", choices=["off", "on"], default="on",
                    help="hold the variant-read term of the SNV row loss above VAF 1 (with a read-error rate > 0), so that a "
                         "tree with more copies than measured gains nothing on SNVs without reference reads")
    ap.add_argument("--doubling", choices=["off", "on"], default="on",
                    help="growth may add a clone with a whole-genome doubling, and polishing moves, adds and drops "
                         "doublings (at most one on any path from the root)")
    ap.add_argument("--move-repair", choices=["off", "on"], default="on",
                    help="a polishing move that leaves copy-number events without effect loses those events (on) or is left "
                         "out (off)")
    ap.add_argument("--doubling-search", choices=["off", "polish"], default="polish",
                    help="with --doubling on: when a polishing sweep finds no move, try to place, move, drop or push down "
                         "a doubling, judged after the copy-number events are placed again (polish)")
    ap.add_argument("--doubling-top", type=int, default=3,
                    help="with --doubling-search polish: candidates whose copy-number events are placed again, by predicted loss")
    ap.add_argument("--doubling-except", type=int, default=3,
                    help="the same, additional candidates that take one subtree out of a doubling")
    ap.add_argument("--doubling-lookahead", type=int, default=2,
                    help="with --doubling-search polish: candidates polished before they are judged in the final polish")
    ap.add_argument("--doubling-lookahead-kind", type=int, default=1,
                    help="the same, additional candidates of each compound kind (doublings in place of events; one subtree "
                         "taken out of a doubling)")
    ap.add_argument("--trunk", choices=["normal", "majority"], default="majority",
                    help="start tree: the tumor clone carries every cluster (normal) and, for every segment, a "
                         "copy-number event to its state of largest mean call over the samples unless (1,1) (majority)")
    ap.add_argument("--growth-events", choices=["clusters", "all", "prescreen"], default="prescreen",
                    help="the new clone of a growth step carries an SNV cluster or a doubling (clusters), or also a "
                         "lone copy-number event (all), or a lone copy-number event among the best --prescreen-keep "
                         "of those by their gain in the segment loss at fixed usages (prescreen)")
    ap.add_argument("--prescreen-keep", type=int, default=250,
                    help="with --growth-events prescreen: copy-number extensions per beam tree passed to the screen "
                         "(< 0: all, with their pre-screen ranks recorded)")
    ap.add_argument("--prescreen-usage", choices=["expand", "grid"], default="grid",
                    help="with --growth-events prescreen: the pre-screen gain at the usages expand gives (expand), or the "
                         "best over the new clone's share in its parent's usage on a grid (grid; the screen starts there)")
    ap.add_argument("--prescreen-clusters", choices=["off", "on"], default="off",
                    help="with --growth-events prescreen: screen only the best --prescreen-cluster-keep extensions whose "
                         "new clone carries a moved SNV cluster, by their gain in the cluster's loss at fixed usages")
    ap.add_argument("--prescreen-cluster-keep", type=int, default=50,
                    help="with --prescreen-clusters on: cluster extensions per beam tree passed to the screen (< 0: all)")
    ap.add_argument("--option-cache", choices=["off", "on"], default="on",
                    help="cache the multiplicity option tables of the groups (cluster, segment) in the core (same losses)")
    ap.add_argument("--segment-step", choices=["off", "on"], default="on",
                    help="place copy-number events per segment at fixed usages (the segment step), alternating with "
                         "sweeps of the structural moves; off: copy-number events move one at a time in polishing")
    ap.add_argument("--cluster-step", choices=["off", "on"], default="on",
                    help="place SNV clusters at fixed usages (the cluster step: every cluster to its best clone by the "
                         "loss of its SNVs at u, jointly, then a full score), alternating with the segment step; off: "
                         "clusters move one at a time in the polishing sweeps")
    ap.add_argument("--cluster-sweep", choices=["off", "on"], default="on",
                    help="with --cluster-step on: the single-cluster moves stay in the polishing sweeps (on) or leave them "
                         "(off)")
    ap.add_argument("--recurrence", choices=["off", "on"], default="off",
                    help="a copy-number event (s, B) may lie on several edges; parallel events arise only in the budget "
                         "step (the tree-level search moves each (s, B, clone) as one event)")
    ap.add_argument("--budget-schedule", choices=["fixed", "linear"], default="fixed",
                    help="with --budget: fixed (every step uses E) or linear (E_k rises linearly from the start tree's "
                         "event count at its clone count to E at the target clone count)")
    ap.add_argument("--doubling-events", choices=["off", "on"], default="off",
                    help="copy-number events may lie on a doubling edge (after the doubling); three SNV birth positions "
                         "on such an edge")
    ap.add_argument("--budget", type=int, default=None,
                    help="at most this many events per tree (copy-number events and doublings count 1 each); the "
                         "segment step becomes the budget step (needs --segment-step on). Default: no budget")
    ap.add_argument("--segment-states", choices=["called", "called+normal", "wide"], default="called",
                    help="the states the segment step's (and budget step's) moves may set on a segment")
    ap.add_argument("--parallel-m", type=int, default=3,
                    help="with --budget: parallel events per add computed fully after the state-fraction pre-screen")
    ap.add_argument("--cn-loss", choices=["fractions", "gaussian"], default="fractions",
                    help="copy-number term: squared error on the state fractions (fractions) or the Gaussian on the observed "
                         "mean copy numbers of copy_numbers.tsv (gaussian)")
    ap.add_argument("--json", type=str)
    a = ap.parse_args()
    a.prior = resolve_prior(a.prior, a.budget)
    nu = resolve_error_rate(a.read_error, a.instance)

    bulk = load_bulk(a.instance)
    truth = load_truth(a.instance, bulk)
    srch = Search(bulk, beam=a.beam, workers=a.workers, kappa=a.kappa, eps=a.eps, screen=a.screen, prior=a.prior,
                  reuse=a.polish_reuse, reuse_top=a.reuse_top, move_filter=a.move_filter, reuse_scope=a.reuse_scope,
                  merge=a.polish_merge, polish_growth=a.polish_growth, refill=a.beam_refill, merge_rows=a.merge_rows == "on",
                  screen_iterations=a.screen_iterations, warm_state=a.warm_state, kappa_reuse=a.kappa_reuse,
                  batch_accept=a.batch_accept, error_rate=nu, doubling=a.doubling, trunk=a.trunk,
                  growth_events=a.growth_events, segment_step=a.segment_step, prescreen_keep=a.prescreen_keep,
                  prescreen_usage=a.prescreen_usage, cluster_step=a.cluster_step,
                  cluster_sweep=a.cluster_sweep, prescreen_clusters=a.prescreen_clusters,
                  prescreen_cluster_keep=a.prescreen_cluster_keep, option_cache=a.option_cache,
                  recurrence=a.recurrence, segment_states=a.segment_states, budget=a.budget, m=a.parallel_m,
                  budget_schedule=a.budget_schedule, doubling_events=a.doubling_events, cn_loss=a.cn_loss,
                  transition_params=(tm.Params(**json.load(open(a.transition_params))) if a.transition_params else None),
                  gamma_sym=a.gamma_sym, vaf_cap=a.vaf_cap == "on", move_repair=a.move_repair,
                  doubling_search=a.doubling_search, doubling_top=a.doubling_top, doubling_except=a.doubling_except,
                  doubling_lookahead=a.doubling_lookahead, doubling_lookahead_kind=a.doubling_lookahead_kind)
    srch.stats["trunk"] = dict(mode=a.trunk, events=len(start_tree(bulk, a.trunk).cn[1]))
    srch.stats["doubling"] = a.doubling
    tt = true_tree(bulk, truth)
    gt = score(bulk, tt, truth["u"], M=truth["M"], kappa=a.kappa, eps=a.eps, error_rate=nu, cn_loss=a.cn_loss,
               vaf_cap=a.vaf_cap == "on")
    # the true tree scored as the search scores trees (refitted multiplicities, with the prior)
    gt_fit = srch.scorer.score([_encode(tt)], [np.asarray(truth["u"], dtype=float)], srch.rounds, 100000)[0][0]
    k = tt.k if a.clones == "true" else int(a.clones)
    events = srch.events
    print(f"{a.instance}: {tt.k} clones, {bulk.cluster.max() + 1} clusters, {len(events) - bulk.cluster.max() - 1} "
          f"copy-number events, {bulk.num_samples} samples; ground truth loss {gt['loss']:.1f} (true multiplicities), "
          f"{gt_fit:.1f} (refitted, prior {a.prior}); searching for {k} clones, beam {a.beam}; polish reuse "
          f"{a.polish_reuse} (top {a.reuse_top} x {a.screen * 5}, {a.reuse_scope}), merge {a.polish_merge}, "
          f"polish in growth {a.polish_growth}, final polish {a.final_polish}, beam refill {a.beam_refill}, "
          f"move filter {a.move_filter}; merge rows {a.merge_rows}, screen iterations {a.screen_iterations}, warm state "
          f"{a.warm_state}, kappa reuse {a.kappa_reuse}, batch accept {a.batch_accept}; read-error rate {nu:g} "
          f"({a.read_error}); doubling {a.doubling}, trunk {a.trunk} ({srch.stats['trunk']['events']} copy-number events); "
          f"growth events {a.growth_events}"
          f"{f' (keep {a.prescreen_keep}, usage {a.prescreen_usage})' if a.growth_events == 'prescreen' else ''}, segment step {a.segment_step}, cluster step {a.cluster_step} (cluster moves in sweeps {a.cluster_sweep}), cluster pre-screen {a.prescreen_clusters}"
          f"{f' (keep {a.prescreen_cluster_keep})' if a.prescreen_clusters == 'on' else ''}, option cache {a.option_cache}")
    if srch.ffilter is not None:
        lv = srch.filter_level
        print(f"  move filter: Bonferroni z {lv['z']:.2f} over {lv['limits']} one-sided limits (alpha {lv['alpha']}); "
              f"true tree {'fails' if srch.ffilter.check([tt])[0] > 0 else 'passes'}")
    t0 = time.time()
    beam = srch.grow(k)
    tree, u, loss, lower = beam[0]
    t_grow = time.time() - t0
    if srch.tprior:  # growth re-estimated the transition parameters: the true tree under those of the final trees
        gt_fit = srch.scorer.score([_encode(tt)], [np.asarray(truth["u"], dtype=float)], srch.rounds, 100000)[0][0]
    def agree(t):  # ancestor relations need one edge per event (not defined for a tree with a recurrent event)
        return agreement(t, tt, events) if not t.has_recurrence() else dict(all=float("nan"), cc=float("nan"),
                                                                          ss=float("nan"), cs=float("nan"))
    grown = agree(tree)
    print(f"  grown: loss {loss:.1f} ({loss - gt_fit:+.1f} from the refitted true tree), agreement {fmt(grown)}, {t_grow:.0f}s")
    finals = []
    for i, (t, uu, ls, lw) in enumerate(beam if a.final_polish == "beam" else beam[:1]):
        if srch.reuse == "on" and srch.is_local_opt(t, uu):
            print(f"  final polish of beam tree {i + 1} skipped: it would repeat the last sweep of its polish in growth")
            finals.append((t, uu, ls, lw, []))
        else:
            if a.final_polish == "beam":
                print(f"  final polish of beam tree {i + 1} (loss {ls:.1f})")
            finals.append(srch.polish(t, uu, ls, lw))
    tree, u, loss, lower, moves = min(finals, key=lambda x: x[2])
    # final scoring, for the multiplicities that go with the usages
    lf, _, uf, Mf = srch.scorer.score([_encode(tree)], [np.asarray(u, dtype=float)], srch.rounds, 100000, True)
    u, M = uf[0], Mf[0]
    if abs(lf[0] - loss) > 0.05:  # the scoring starts from the final usages, so it can differ slightly
        print(f"  final scoring: loss {lf[0]:.1f}")
        loss = float(lf[0])
    dt = time.time() - t0
    srch.close()
    final = agree(tree)
    print(f"  polished: loss {loss:.1f} ({loss - gt_fit:+.1f} from the refitted true tree), {len(moves)} moves, "
          f"agreement {fmt(final)}, {srch.solves} trees scored, {dt:.0f}s; doublings on the edges into clones "
          f"{[v for v in range(tree.k) if tree.dbl[v] is not None]}")
    st = srch.stats
    print("  time in scoring: " + ", ".join(f"{c} {n} trees {x:.1f}s" for c, (n, x) in sorted(st["time"].items())))
    print(f"  accepted polishing moves: {st['accepted']}; sweeps: {st['sweeps']}; cache hits {st['cache_hits']}; "
          f"screened in polishing with reuse: {st['screened']}")
    if a.growth_events == "prescreen":
        ps = st["prescreen"]
        wr = [x for x in ps["winner_ranks"] if x is not None]
        kr = [x for r in ps["kept_ranks"] for x in r]
        print(f"  pre-screen: {ps['kept']} of {ps['cn']} copy-number extensions passed to the screen, {ps['seconds']:.1f}s; "
              f"step winners with a copy-number event {len(wr)} of {len(ps['winner_ranks'])}, their pre-screen ranks "
              f"{wr}; kept trees with one {len(kr)}, largest rank {max(kr, default=None)}, ranks {sorted(kr)}")
    for name, on in (("segment", srch.segment_step_on), ("cluster", srch.cluster_step_on)):
        if not on:
            continue
        g = st[name]
        print(f"  {name} step: {g['steps']} steps, {g['passes']} passes, {g['kept']} kept together, {g['fallback']} "
              f"fallbacks keeping {g['fallback_kept']} {name} changes, {g['proposed']} {name} changes proposed, "
              f"{g['emptied']} reverted for an empty clone; {g['seconds_pass']:.1f}s in passes, "
              f"{g['seconds_solve']:.1f}s in full scores")
    if srch.doubling_search:
        g = st["doubling_step"]
        print(f"  doubling step: {g['calls']} steps, {g['candidates']} candidates, {g['refitted']} with events placed again, "
              f"{g['polished']} polished, {g['accepted']} accepted, {g['seconds']:.1f}s; {st['repaired']} moves repaired")
    if srch.batch_accept:
        b = st["batch"]
        print(f"  batch acceptance: {b['kept']} extra moves kept of {b['tried']} tried, in {b['sweeps']} sweeps")
    sl = srch.step_log
    print(f"  growth steps with fewer than {a.beam} distinct trees before refill: "
          f"{sum(x['distinct'] < a.beam for x in sl)} of {len(sl)} (distinct per step: {[x['distinct'] for x in sl]}); "
          f"refills added {sum(x['added'] for x in sl)} of {sum(x['tries'] for x in sl)} tried")
    dp = st["dup_polish"]
    print(f"  polishes in growth: {dp[0]}, {dp[1]} ended on a tree an earlier polish of the same step ended on "
          f"({dp[2]:.1f}s in them); {st['merged']} merged into an earlier polish")
    if srch.ffilter is not None:
        fs = st["filter"]
        print(f"  move filter: {fs['filtered']} of {fs['checked']} moves filtered ({fs['filtered_clone']} clone, "
              f"{fs['filtered_event']} event), {fs['seconds']:.2f}s ({1e6 * fs['seconds'] / max(fs['checked'], 1):.1f} "
              f"us/move), current tree fails in {fs['current_violates']} sweeps"
              + (f"; shadow: {fs['filtered_in_top']} filtered in the top {a.screen * 5}, {fs['filtered_below_lower']} "
                 f"below the lower bound, {fs['filtered_chosen']} chosen, best screen rank of a filtered move "
                 f"{fs['best_filtered_rank']}" if a.move_filter == "shadow" else ""))
    if a.json:
        json.dump(dict(instance=a.instance, clones=k, prior=a.prior,
                       transition_params=srch.tparams.as_dict() if srch.tprior else None, gt_loss=gt["loss"], gt_loss_refit=gt_fit, loss_grown=beam[0][2], loss=loss,
                       agree_grown=grown, agree=final, solves=srch.solves, time_grow=t_grow, time=dt, moves=moves,
                       polish_reuse=a.polish_reuse, reuse_top=a.reuse_top, reuse_scope=a.reuse_scope, polish_merge=a.polish_merge,
                       polish_growth=a.polish_growth, final_polish=a.final_polish, beam_refill=a.beam_refill,
                       merge_rows=a.merge_rows, screen_iterations=a.screen_iterations, warm_state=a.warm_state,
                       kappa_reuse=a.kappa_reuse, batch_accept=a.batch_accept, read_error=a.read_error, error_rate=nu, vaf_cap=a.vaf_cap, move_repair=a.move_repair,
                       doubling_search=a.doubling_search, doubling_top=a.doubling_top, doubling_except=a.doubling_except,
                       doubling_lookahead=a.doubling_lookahead, doubling_lookahead_kind=a.doubling_lookahead_kind,
                       doubling=a.doubling, trunk=a.trunk, growth_events=a.growth_events, prescreen_keep=a.prescreen_keep, prescreen_usage=a.prescreen_usage,
                       segment_step=a.segment_step, cluster_step=a.cluster_step, cluster_sweep=a.cluster_sweep,
                       prescreen_clusters=a.prescreen_clusters, prescreen_cluster_keep=a.prescreen_cluster_keep,
                       option_cache=a.option_cache, cn_loss=a.cn_loss,
                       steps=srch.step_log,
                       move_filter=a.move_filter, stats=srch.stats,
                       tree=dict(parent=tree.parent, clusters=[sorted(x) for x in tree.clusters],
                                 cn=[{str(s): list(b) for s, b in x.items()} for x in tree.cn], u=u.tolist(),
                                 M=M.tolist(), doubling=[v for v in range(tree.k) if tree.dbl[v] is not None]),
                       history=[dict(parent=t.parent, clusters=[sorted(x) for x in t.clusters],
                                     cn=[{str(s): list(b) for s, b in x.items()} for x in t.cn], u=np.asarray(uu).tolist(),
                                     doubling=[v for v in range(t.k) if t.dbl[v] is not None],
                                     loss=float(ls)) for t, uu, ls, _ in srch.history]),
                  open(a.json, "w"), indent=1, default=float)


if __name__ == "__main__":
    main()
