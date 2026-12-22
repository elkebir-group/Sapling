"""Speed-ups of Sapling-CN scoring that do not change the problem (cpp/core.cpp, sapling.cn.grow):
merged SNV rows, the full ADMM state of fastppm-CN as a warm start, kappa passed in.

    PYTHONPATH=<fastppm-cn>/build-std/src:. python -m pytest tests/test_cn_speedups.py

Needs the fastppm module (with row_snvs, initial_state and return_state), the built core and the
instance in SAPLING_CN_INSTANCE (default ../instances/l10s45); skipped without them.
"""
import os
import random

import numpy as np
import pytest

from test_cn_prior import INSTANCE, _random_tree


def _setup(n_trees=8, seed=11):
    pytest.importorskip("fastppm")
    if not os.path.isdir(INSTANCE):
        pytest.skip(f"no instance at {INSTANCE}")
    from sapling.cn.data import load_bulk
    bulk = load_bulk(INSTANCE)
    rng, nr = random.Random(seed), np.random.default_rng(seed)
    trees = [_random_tree(bulk, rng, rng.randrange(4, 12)) for _ in range(n_trees)]
    u0 = [nr.dirichlet(np.ones(t.k), size=bulk.num_samples) for t in trees]
    return bulk, trees, u0


@pytest.mark.parametrize("prior", ["copy", "none"])
def test_python_cpp_agree_merged(prior):
    """With merged rows, the Python reference (grow.score) and the C++ core agree bit for bit."""
    from sapling.cn.grow import _encode, make_scorer, score
    bulk, trees, u0 = _setup(10, seed=7)
    scorer = make_scorer(bulk, threads=2, prior=prior, merge_rows=True)
    loss, lower, us, Ms = scorer.score([_encode(t) for t in trees], u0, 3, 100000, True)
    for j, t in enumerate(trees):
        r = score(bulk, t, u0[j], prior=prior, merge_rows=True)
        if not np.isfinite(r["loss"]):
            assert not np.isfinite(loss[j])
            continue
        assert np.array_equal(r["M"], Ms[j]), j
        assert r["loss"] == loss[j], (j, r["loss"], loss[j])
        assert r["lower"] == lower[j], (j, r["lower"], lower[j])


def test_merged_rows_same_optimum():
    """For fixed multiplicities, merged and unmerged rows are the same problem: the same optimal loss
    (both solved to a small gap) and each one's lower bound is below the other's loss."""
    from sapling.cn.grow import _encode, make_scorer, solve
    bulk, trees, u0 = _setup(8)
    _, _, _, Ms = make_scorer(bulk, threads=2, prior="none").score([_encode(t) for t in trees], u0, 3, 100000, True)
    eps = 1e-3
    for j, t in enumerate(trees):
        if Ms[j] is None:
            continue
        a = solve(bulk, t, Ms[j], eps=eps, u_init=u0[j])
        b = solve(bulk, t, Ms[j], eps=eps, u_init=u0[j], merge_rows=True)
        tol = 2 * eps * bulk.num_samples + 1e-6 * abs(a[0])
        assert abs(a[0] - b[0]) <= tol, (j, a[0], b[0])
        assert b[1] <= a[0] + 1e-6 * abs(a[0]) and a[1] <= b[0] + 1e-6 * abs(a[0]), j
        # and the merged problem's loss at the unmerged optimum's usages: solving the merged problem
        # from them needs no change beyond the tolerance
        c = solve(bulk, t, Ms[j], eps=eps, u_init=a[2], merge_rows=True)
        assert abs(c[0] - a[0]) <= tol, (j, a[0], c[0])


def test_warm_state_round_trip():
    """fastppm-CN: a run of 2 x 20 iterations continued from the returned state equals one run of 40
    iterations (Anderson acceleration off, so the state is complete), up to the rounding of the
    multipliers' rescaling (beta = rho lambda)."""
    import fastppm
    from sapling.cn.grow import _encode, make_scorer
    bulk, trees, u0 = _setup(4)
    _, _, _, Ms = make_scorer(bulk, threads=2, prior="none").score([_encode(t) for t in trees], u0, 1, 10, True)
    S = bulk.num_segments
    for j, t in enumerate(trees):
        if Ms[j] is None:
            continue
        st = t.states(S)
        for p in range(bulk.num_samples):
            kw = dict(parent=t.parent, states=st, multiplicity=np.ascontiguousarray(Ms[j], dtype=np.int32),
                      segment=np.ascontiguousarray(bulk.seg, dtype=np.int32),
                      variant=np.ascontiguousarray(bulk.v[:, p], dtype=np.int32), total=np.ascontiguousarray(bulk.d[:, p], dtype=np.int32),
                      state_fractions=[[(x, y, float(m)) for (x, y), m in bulk.mu[p][s].items()] for s in range(S)],
                      mean_copy_number=bulk.chat[p].tolist(), segment_weight=bulk.weight[p].tolist(), eps=1e-12,
                      anderson_memory=0, initial_usages=u0[j][p].tolist(), return_state=True)
            full = fastppm.regress_copy_number(max_iterations=40, **kw)
            half = fastppm.regress_copy_number(max_iterations=20, **kw)
            rest = fastppm.regress_copy_number(max_iterations=20, initial_state=half["state"], **kw)
            for key in ("frequencies", "multipliers", "prox"):
                x, y = np.asarray(full["state"][key]), np.asarray(rest["state"][key])
                assert x.shape == y.shape
                assert np.allclose(x, y, rtol=1e-7, atol=1e-9), (j, p, key, np.max(np.abs(x - y)))
            assert rest["lower_bound"] == pytest.approx(full["lower_bound"], rel=1e-9)
            # a state of NaN multipliers and no prox is the start from its frequencies alone
            f = half["state"]["frequencies"]
            a = fastppm.regress_copy_number(max_iterations=20, initial_state=dict(frequencies=f, multipliers=[np.nan] * len(half["state"]["multipliers"])), **kw)
            b = fastppm.regress_copy_number(max_iterations=20, initial_state=dict(frequencies=f), **kw)
            assert a["loss"] == b["loss"] and a["lower_bound"] == b["lower_bound"]


def test_core_states_and_kappa():
    """The core: (1) kappa passed in equal to the predicted one gives the same scores bit for bit;
    (2) keep_states keeps the states of the best trees only; (3) full scores started from the
    screens' states (warm_state) reach the same loss as from their usages, within the solver's
    tolerance, where they end with the same multiplicities (prior none)."""
    from sapling.cn.grow import _encode, make_scorer
    bulk, trees, u0 = _setup(10, seed=5)
    enc = [_encode(t) for t in trees]
    P = bulk.num_samples
    for merge in (False, True):
        sc = make_scorer(bulk, threads=2, prior="none", merge_rows=merge, warm_state=True)
        a = sc.score_ex(enc, u0, 1, 10, None, None, 0, False)
        b = sc.score_ex(enc, u0, 1, 10, None, [list(k) for k in a["kappa"]], 0, False)
        assert np.array_equal(a["loss"], b["loss"]) and all(np.array_equal(x, y) for x, y in zip(a["u"], b["u"]))
        keep = 4
        s = sc.score_ex(enc, u0, 1, 10, None, None, keep, False)
        kept = [j for j, x in enumerate(s["states"]) if x is not None]
        fin = np.flatnonzero(np.isfinite(s["loss"]))
        best = sorted(fin.tolist(), key=lambda j: (s["loss"][j], j))[:keep]
        assert sorted(kept) == sorted(best)
        su = [np.asarray(x) for x in s["u"]]
        f1 = sc.score_ex(enc, su, 3, 100000, s["states"], None, 0, True)
        f0 = make_scorer(bulk, threads=2, prior="none", merge_rows=merge).score_ex(enc, su, 3, 100000, None, None, 0, True)
        for j in kept:
            if np.array_equal(f1["M"][j], f0["M"][j]):
                assert abs(f1["loss"][j] - f0["loss"][j]) <= 1.0 * P + 1e-9, (merge, j, f1["loss"][j], f0["loss"][j])
                assert f1["lower"][j] <= f0["loss"][j] + 1e-6 and f0["lower"][j] <= f1["loss"][j] + 1e-6
