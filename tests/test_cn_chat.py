"""The VAF denominator from the tree (Search chat "tree"): hat c_sp(T, u) = sum_v u_pv (a_{v,s} + b_{v,s}) (grow.tree_chat),
Bulk.vaf_denominator, Scorer.set_chat; the C++ core and the Python path agree at fixed u and hat c, and after an update
no component keeps the old denominators.

    PYTHONPATH=<fastppm-cn>/build-ws/src:. python -m pytest tests/test_cn_chat.py
"""
from types import SimpleNamespace

import numpy as np
import pytest

from sapling.cn import transition as tm
from sapling.cn.tree import Tree
from test_cn_gaussian import _cases as _gauss_cases
from test_cn_gaussian import _with_copy_numbers
from test_cn_segment import _hand_bulk, _hand_trees

PRM = tm.Params(gamma_plus=0.04, gamma_minus=0.03, xi=0.3, gamma_d=0.2)


def _need_core():
    pytest.importorskip("fastppm")
    pytest.importorskip("sapling.cn._core")


def test_tree_chat_of_a_hand_tree_is_the_direct_sum():
    """0 -> 1 (s0 to (3,1)) -> 2 (doubling, s1 to (3,2) after it) -> 4; 1 -> 3 (s0 to (3,0)); S = 3. The states written
    out by hand (the doubled clone 2 and its descendant 4 use their own doubled states)."""
    from sapling.cn.grow import tree_chat
    t = Tree([-1, 0, 1, 1, 2], [set(), {0}, set(), set(), {1}], [{}, {0: (3, 1)}, {1: (3, 2)}, {0: (3, 0)}, {}],
             [None, None, 0, None, None])
    t.dev = True
    tot = np.array([[2, 4, 8, 3, 8],     # s0: (1,1) (3,1) (6,2) (3,0) (6,2)
                    [2, 2, 5, 2, 5],     # s1: (1,1) (1,1) (3,2) (1,1) (3,2)
                    [2, 2, 4, 2, 4]])    # s2: (1,1) (1,1) (2,2) (1,1) (2,2)
    u = np.random.default_rng(1).dirichlet(np.ones(5), size=4)
    chat, n = tree_chat(SimpleNamespace(num_segments=3), t, u)
    want = np.array([[sum(u[p, v] * tot[s, v] for v in range(5)) for s in range(3)] for p in range(4)])
    assert n == 0
    assert np.allclose(chat, want, rtol=1e-14, atol=0)
    # the root's mass enters with (1, 1): all of u on the root gives 2 everywhere
    u0 = np.zeros((2, 5))
    u0[:, 0] = 1.0
    assert np.array_equal(tree_chat(SimpleNamespace(num_segments=3), t, u0)[0], np.full((2, 3), 2.0))


def test_tree_chat_floor_binds_only_at_zero():
    from sapling.cn.grow import tree_chat
    t = Tree([-1, 0], [set(), {0}], [{}, {0: (0, 0)}], [None, None])
    chat, n = tree_chat(SimpleNamespace(num_segments=2), t, np.array([[0.0, 1.0], [0.5, 0.5]]))
    assert n == 1 and chat[0, 0] == 0.05 and chat[0, 1] == 2.0 and chat[1, 0] == 1.0


@pytest.mark.parametrize("nu", [0.0, 0.01])
def test_cpp_equals_python_with_tree_denominators(nu):
    """With bulk.vaf_denominator from a tree: C++ score = grow.score (1e-6 relative), and at fixed u, M, omega the SNV
    loss of the core (segment losses minus the Gaussian term) = the direct binomial loss with those denominators plus
    the prior term (nu = 0)."""
    _need_core()
    from sapling.cn.grow import _encode, _groups, gaussian_cn_loss, make_scorer, score, tree_chat
    checked = 0
    for bulk, trees, u0, rec in _gauss_cases():
        bulk.groups = _groups(bulk)
        for t, u in zip(trees, u0):
            bulk.vaf_denominator = None
            data = bulk.chat_of("gaussian").copy()
            chat, _ = tree_chat(bulk, t, u)
            bulk.vaf_denominator = chat
            assert np.array_equal(bulk.chat_of("gaussian"), chat) and not np.allclose(chat, data)
            sc = make_scorer(bulk, threads=2, prior="copy", merge_rows=True, error_rate=nu, cn_loss="gaussian")
            sc.set_recurrence(rec)
            assert np.array_equal(sc.chat(), chat)
            r = score(bulk, t, u, prior="copy", merge_rows=True, error_rate=nu, cn_loss="gaussian")
            L, _, _ = sc.score([_encode(t)], [u], 3, 100000)
            if not np.isfinite(r["loss"]):
                assert not np.isfinite(L[0])
                continue
            assert L[0] == pytest.approx(r["loss"], rel=1e-6)
            if nu == 0.0:
                uu, M = r["u"], np.asarray(r["M"], dtype=np.int32)
                om = {k: w[0] for k, w in r["omega"].items()}
                snv_cpp = (sc.segment_losses(_encode(t), uu, 3, M, om).sum()
                           - sc.frac_losses(_encode(t), uu).sum())
                q = (M @ uu.T) / chat[:, bulk.seg].T
                xlog = lambda n, x: np.where(n > 0, n * np.log(np.where(n > 0, x, 1.0)), 0.0)
                snv = -(xlog(bulk.v, q) + xlog(bulk.d - bulk.v, 1 - q)).sum() + r["prior"]
                assert snv_cpp == pytest.approx(snv, rel=1e-9)
                assert sc.frac_losses(_encode(t), uu) == pytest.approx(gaussian_cn_loss(bulk, t.states(bulk.num_segments), uu),
                                                                       rel=1e-9, abs=1e-12)
            checked += 1
        bulk.vaf_denominator = None
    assert checked >= 8


def _search(bulk, chat="tree"):
    from sapling.cn.grow import Search
    return Search(bulk, beam=2, workers=2, merge_rows=True, prior="transition", transition_params=PRM,
                  segment_step="on", cluster_step="on", recurrence="on", doubling_events="on",
                  segment_states="called+normal", m=3, cn_loss="gaussian", chat=chat, log=None)


def _fresh(srch):
    from sapling.cn.grow import make_scorer
    sc = make_scorer(srch.bulk, threads=2, prior="transition", merge_rows=True, cn_loss="gaussian", transition=srch.tparams)
    sc.set_recurrence(True)
    sc.set_doubling_events(True)
    return sc


def test_no_stale_denominator_after_an_update():
    """Score a tree, update hat c from it, score again: the Search's core, a freshly built core and grow.score agree,
    and differ from the score before; the segment and cluster passes at fixed u equal those of the fresh core; the
    caller's bulk is untouched."""
    _need_core()
    from sapling.cn.grow import _encode, score, tree_chat
    bulk = _with_copy_numbers(_hand_bulk(), 2)
    srch = _search(bulk)
    assert srch.bulk is not bulk and bulk.vaf_denominator is None
    assert np.array_equal(srch.scorer.chat(), bulk.chat_of("gaussian"))
    for t in _hand_trees():
        t = srch._with_dev(t)
        u = np.random.default_rng(4).dirichlet(np.ones(t.k), size=bulk.num_samples)
        r1 = srch._map([(t, u)])[0]
        info = srch.update_chat(t, r1[2])
        want, _ = tree_chat(bulk, t, r1[2])
        assert np.array_equal(srch.bulk.vaf_denominator, want) and np.array_equal(srch.scorer.chat(), want)
        assert info["max_delta"] > 0 and info["clamped"] == 0
        assert bulk.vaf_denominator is None
        r2 = srch._map([(t, u)])[0]
        fresh = _fresh(srch)
        L3, _, _ = fresh.score([_encode(t)], [u], 3, 100000)
        r4 = score(srch.bulk, t, u, prior="transition", merge_rows=True, cn_loss="gaussian", transition=srch.tparams)
        assert r2[0] == L3[0]
        assert r2[0] == pytest.approx(r4["loss"], rel=1e-6)
        assert abs(r2[0] - r1[0]) > 1e-6
        states = srch._states_for(srch.segment_states)
        a = srch.scorer.segment_tm_pass(_encode(t), np.asarray(r2[2]), states, 3, 1000, 3, False)
        b = fresh.segment_tm_pass(_encode(t), np.asarray(r2[2]), states, 3, 1000, 3, False)
        assert a == b
        assert srch.scorer.cluster_pass(_encode(t), np.asarray(r2[2]), 3) == fresh.cluster_pass(_encode(t), np.asarray(r2[2]), 3)
        # a second update from the same (tree, u) changes nothing
        assert srch.update_chat(t, r1[2])["max_delta"] == 0.0


def test_chat_option_checks_and_default():
    _need_core()
    from sapling.cn.grow import Search
    bulk = _with_copy_numbers(_hand_bulk(), 2)
    srch = _search(bulk, chat="data")
    assert srch.bulk is bulk and np.array_equal(srch.scorer.chat(), bulk.chat_of("gaussian"))
    with pytest.raises(ValueError):
        srch.set_chat(np.ones((bulk.num_samples, bulk.num_segments)))
    with pytest.raises(ValueError):
        Search(_hand_bulk(), beam=2, workers=2, chat="tree", log=None)        # fractions
    with pytest.raises(ValueError):
        _search(bulk, chat="other")
    st = _search(bulk)
    with pytest.raises(ValueError):
        st.set_chat(np.zeros((bulk.num_samples, bulk.num_segments)))
    with pytest.raises(ValueError):
        st.scorer.set_chat(np.ones((bulk.num_samples + 1, bulk.num_segments)))
