"""The Gaussian copy-number loss (cn_loss "gaussian"): sum over (s, p) of 1/2 r_sp^T V_sp^-1 r_sp on the observed mean
copy numbers (hat c^a_sp, hat c^b_sp), solved as two quad rows of fastppm-CN per (s, p) with no state rows.

    PYTHONPATH=<fastppm-cn>/build-ws/src:. python -m pytest tests/test_cn_gaussian.py
"""

import numpy as np
import pytest

from sapling.cn.tree import Tree
from test_cn_doubling import _instance_trees
from test_cn_segment import _hand_bulk, _hand_trees


def _with_copy_numbers(bulk, seed=0):
    """bulk with copy_numbers: means near the calls' mean state, positive definite covariances of the size seen on HG008."""
    rng = np.random.default_rng(seed)
    P, S = bulk.num_samples, bulk.num_segments
    x = np.zeros((P, S, 5))
    for p in range(P):
        for s in range(S):
            a = sum(st[0] * m for st, m in bulk.mu[p][s].items())
            b = sum(st[1] * m for st, m in bulk.mu[p][s].items())
            sa, sb = rng.uniform(0.005, 0.06, size=2)
            rho = rng.uniform(-0.8, 0.8)
            x[p, s] = [a + rng.normal(0, 0.05), max(b + rng.normal(0, 0.05), 0.02), sa ** 2, sb ** 2, rho * sa * sb]
    bulk.copy_numbers = x
    return bulk


def _scorer(bulk, nu=0.0, prior="copy", cn_loss="gaussian", merge=True):
    pytest.importorskip("fastppm")
    pytest.importorskip("sapling.cn._core")
    from sapling.cn.grow import _groups, make_scorer
    bulk.groups = _groups(bulk)
    return make_scorer(bulk, threads=2, prior=prior, merge_rows=merge, error_rate=nu, cn_loss=cn_loss)


def _cases():
    bulk, trees, u0 = _instance_trees(10, seed=11)
    hb = _hand_bulk()
    ht = _hand_trees()
    # one more hand tree with a recurrent state and a doubling
    ht.append(Tree([-1, 0, 1, 2, 2], [set(), {0}, set(), {1}, set()], [{}, {}, {}, {0: (4, 2)}, {0: (4, 2), 1: (1, 0)}],
                   [None, None, 0, None, None]))
    nr = np.random.default_rng(4)
    return [(_with_copy_numbers(bulk, 1), trees, u0, False),
            (_with_copy_numbers(hb, 2), ht, [nr.dirichlet(np.ones(t.k), size=hb.num_samples) for t in ht], True)]


def _states(bulk, t):
    return t.states(bulk.num_segments)


@pytest.mark.parametrize("nu,prior,merge", [(0.0, "copy", True), (0.01, "copy", True), (0.0, "none", False)])
def test_gaussian_cpp_equals_python_reference(nu, prior, merge):
    """C++ score = grow.score (1e-6 relative) in the Gaussian mode; segment losses at the score's u, M and omega sum to
    the loss (no term outside the segments)."""
    from sapling.cn.grow import _encode, score
    checked = 0
    for bulk, trees, u0, rec in _cases():
        sc = _scorer(bulk, nu, prior, merge=merge)
        sc.set_recurrence(rec)
        assert sc.cn_loss() == "gaussian"
        for t, u in zip(trees, u0):
            r = score(bulk, t, u, prior=prior, merge_rows=merge, error_rate=nu, cn_loss="gaussian")
            L, _, _ = sc.score([_encode(t)], [u], 3, 100000)
            if not np.isfinite(r["loss"]):
                assert not np.isfinite(L[0])
                continue
            assert L[0] == pytest.approx(r["loss"], rel=1e-6)
            om = None if r["omega"] is None else {k: w[0] for k, w in r["omega"].items()}
            Ls = sc.segment_losses(_encode(t), r["u"], 3, np.asarray(r["M"], dtype=np.int32), om)
            assert Ls.sum() == pytest.approx(r["loss"], rel=1e-6)
            checked += 1
    assert checked >= 8


def test_quad_rows_equal_the_direct_gaussian():
    """At the solved u of a solve with fixed multiplicities: fastppm-CN's loss = the SNV binomial loss + sum_sp
    1/2 r^T V^-1 r computed directly; the core's frac_losses equal the direct Gaussian term per segment."""
    from sapling.cn.grow import _encode, gaussian_cn_loss, score
    checked = 0
    for bulk, trees, u0, rec in _cases():
        sc = _scorer(bulk)
        sc.set_recurrence(rec)
        for t, u in zip(trees, u0):
            r0 = score(bulk, t, u, prior="none", cn_loss="gaussian")
            if not np.isfinite(r0["loss"]):
                continue
            M = r0["M"]
            r = score(bulk, t, u, M=M, cn_loss="gaussian", eps=1e-6)
            uu = r["u"]
            chat = bulk.chat_of("gaussian")
            q = (M @ uu.T) / chat[:, bulk.seg].T                         # SNVs x samples
            xlog = lambda n, x: np.where(n > 0, n * np.log(np.where(n > 0, x, 1.0)), 0.0)
            snv = -(xlog(bulk.v, q) + xlog(bulk.d - bulk.v, 1 - q)).sum()
            st = _states(bulk, t)
            g = gaussian_cn_loss(bulk, st, uu)
            assert r["loss"] == pytest.approx(snv + g.sum(), rel=1e-9)
            assert sc.frac_losses(_encode(t), uu) == pytest.approx(g, rel=1e-9, abs=1e-12)
            # the Gaussian term by its definition, without the Cholesky factor
            for s in range(bulk.num_segments):
                ab = np.asarray(st[s], dtype=float)
                tot = 0.0
                for p in range(bulk.num_samples):
                    x = bulk.copy_numbers[p, s]
                    V = np.array([[x[2], x[4]], [x[4], x[3]]])
                    res = x[:2] - uu[p] @ ab
                    tot += 0.5 * res @ np.linalg.solve(V, res)
                assert g[s] == pytest.approx(tot, rel=1e-9)
            checked += 1
    assert checked >= 8


def test_state_fraction_rows_cannot_be_switched_off_by_weight_but_by_no_states():
    """segment_weight 0 is refused by fastppm-CN; with states [] (no state rows) and mean_copy_number given, the loss is
    the SNV rows and the quad rows alone."""
    fastppm = pytest.importorskip("fastppm")
    M = np.array([[0, 1, 1], [0, 0, 1]], dtype=np.int32)
    kw = dict(parent=[-1, 0, 1], multiplicity=M, segment=np.zeros(2, dtype=np.int32), variant=np.array([30.0, 10.0]),
              total=np.array([100.0, 100.0]))
    with pytest.raises(Exception):
        fastppm.regress_copy_number(states=[[(1, 1), (1, 1), (2, 1)]], state_fractions=[[(1, 1, 0.6), (2, 1, 0.4)]],
                                    mean_copy_number=[2.4], segment_weight=[0.0], **kw)
    W = np.array([[10.0, 2.0], [0.0, 8.0]])
    c = np.array([1.3, 1.1])
    A, B = np.array([1.0, 1.0, 2.0]), np.ones(3)
    q = [((W[j, 0] * A + W[j, 1] * B).tolist(), float(W[j] @ c), 0.5) for j in range(2)]
    r = fastppm.regress_copy_number(states=[], state_fractions=[], mean_copy_number=[2.4], quad_rows=q, eps=1e-9, **kw)
    u = np.asarray(r["usages"])
    res = c - np.array([u @ A, u @ B])
    y = M @ u / 2.4
    snv = -(np.array([30, 10]) * np.log(y) + np.array([70, 90]) * np.log1p(-y)).sum()
    assert r["loss"] == pytest.approx(snv + 0.5 * res @ (W.T @ W) @ res, rel=1e-12)


def test_fractions_mode_is_the_default_and_unchanged():
    from sapling.cn.grow import _encode, score
    bulk = _with_copy_numbers(_hand_bulk(), 2)
    t = _hand_trees()[0]
    u = np.random.default_rng(4).dirichlet(np.ones(t.k), size=bulk.num_samples)
    a = _scorer(bulk, cn_loss="fractions")
    from sapling.cn.grow import make_scorer
    b = make_scorer(bulk, threads=2, merge_rows=True)
    assert a.cn_loss() == b.cn_loss() == "fractions"
    La, Lb = a.score([_encode(t)], [u], 3, 100000)[0], b.score([_encode(t)], [u], 3, 100000)[0]
    assert La[0] == Lb[0]
    assert score(bulk, t, u, merge_rows=True)["loss"] == score(bulk, t, u, merge_rows=True, cn_loss="fractions")["loss"]
    with pytest.raises(ValueError):
        make_scorer(bulk, cn_loss="other")


def test_budget_step_and_search_in_gaussian_mode():
    """The budget step (segment budget pass, parallel-add pre-screen on the Gaussian term) runs in the Gaussian mode and
    keeps at most E events; its loss is the full score of its tree."""
    from sapling.cn.grow import Search, _encode
    bulk = _with_copy_numbers(_hand_bulk(), 2)
    srch = Search(bulk, beam=2, workers=2, merge_rows=True, segment_step="on", recurrence="on", budget=4, m=3,
                  segment_states="called+normal", cn_loss="gaussian", log=None)
    assert srch.scorer.cn_loss() == "gaussian"
    t = _hand_trees()[0]
    u = np.random.default_rng(4).dirichlet(np.ones(t.k), size=bulk.num_samples)
    r = srch._map([(t, u)])[0]
    t2, u2, l2, lb2, info = srch.budget_step(t, r[2], r[0], r[1], 3, m=3)
    assert t2.num_events() <= 3 and l2 <= r[0] + 1e-6 or info.get("over")
    L, _, _ = srch.scorer.score([_encode(t2)], [u2], 3, 100000)
    assert np.isfinite(L[0])


def test_mirrored_states_enter_the_gaussian_mode_only():
    from sapling.cn.grow import Search, all_events
    bulk = _with_copy_numbers(_hand_bulk(), 2)
    bulk.mirrored = [[(0, 2)], [(0, 1)], []]
    f = Search(bulk, beam=2, workers=2, merge_rows=True, segment_step="on", segment_states="called+normal", log=None)
    g = Search(bulk, beam=2, workers=2, merge_rows=True, segment_step="on", segment_states="called+normal",
               cn_loss="gaussian", log=None)
    assert (0, 2) not in f._add_states[0] and (0, 1) not in f._add_states[1]
    assert (0, 2) in g._add_states[0] and (0, 1) in g._add_states[1] and (0, 2) in g._states_for("called+normal")[0]
    assert ("s", 0, (0, 2)) in g.events and ("s", 0, (0, 2)) not in f.events
    assert all_events(bulk) == f.events
    assert bulk.cn_states(2, "gaussian") == bulk.cn_events(2)
