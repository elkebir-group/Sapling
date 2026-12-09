"""Per-candidate efficiency of Sapling-CN: the option-table cache of the core (Scorer.set_option_cache, the same losses
bit for bit) and the cluster-extension pre-screen of growth (--prescreen-clusters).

    PYTHONPATH=<fastppm-cn>/build-ws/src:. python -m pytest tests/test_cn_efficiency.py
"""
import numpy as np
import pytest

from test_cn_segment import _cases, _scorer, _state_loss


def _encode_all(trees):
    from sapling.cn.grow import _encode
    return [_encode(t) for t in trees]


@pytest.mark.parametrize("nu,prior,merge", [(0.0, "copy", True), (0.01, "copy", True), (0.0, "none", False)])
def test_option_cache_gives_bit_identical_scores(nu, prior, merge):
    """Scores (loss, lower bound, usages, multiplicities, kappa) with the option cache on (cold and warm) are those
    with it off, on random trees with and without doublings and on hand trees with doublings."""
    pytest.importorskip("sapling.cn._core")
    from sapling.cn.grow import _groups, make_scorer
    checked = 0
    for bulk, trees, u0 in _cases(nu):
        bulk.groups = _groups(bulk)
        on = make_scorer(bulk, threads=2, prior=prior, merge_rows=merge, error_rate=nu)
        off = make_scorer(bulk, threads=2, prior=prior, merge_rows=merge, error_rate=nu)
        on.set_option_cache(True)
        off.set_option_cache(False)
        enc = _encode_all(trees)
        us = [np.asarray(u, dtype=float) for u in u0]
        for rounds, its in ((3, 100000), (1, 30)):
            ref = off.score_ex(enc, us, rounds, its, None, None, 0, True)
            for _ in range(2):  # cold, then from the cache
                got = on.score_ex(enc, us, rounds, its, None, None, 0, True)
                assert np.array_equal(got["loss"], ref["loss"])
                assert np.array_equal(got["lower"], ref["lower"])
                assert np.array_equal(got["kappa"], ref["kappa"], equal_nan=True)
                for a, b in zip(got["u"], ref["u"]):
                    assert np.array_equal(a, b)
                for a, b in zip(got["M"], ref["M"]):
                    assert (a is None and b is None) or np.array_equal(a, b)
        for t, u in zip(enc, us):  # the fixed-u losses use the same tables
            assert np.array_equal(on.segment_losses(t, u, 3, None, None), off.segment_losses(t, u, 3, None, None))
            assert np.array_equal(on.cluster_losses(t, u, 3, None, None), off.cluster_losses(t, u, 3, None, None))
            checked += 1
        hits, misses, entries = on.option_cache_stats()
        assert hits > 0 and misses > 0 and entries > 0
    assert checked >= 10


def test_option_cache_size_limit_keeps_scores():
    """A cache cleared whenever it fills (size 1) gives the same scores."""
    pytest.importorskip("sapling.cn._core")
    bulk, trees, u0 = _cases()[0]
    a, b = _scorer(bulk), _scorer(bulk)
    a.set_option_cache(True, 1)
    b.set_option_cache(False)
    enc, us = _encode_all(trees), [np.asarray(u, dtype=float) for u in u0]
    la, lb = a.score(enc, us, 3, 100000, False)[0], b.score(enc, us, 3, 100000, False)[0]
    assert np.array_equal(la, lb)
    assert a.option_cache_stats()[2] <= 1


@pytest.mark.parametrize("case", [0, 1])
def test_cluster_prescreen_gain_is_the_whole_gain_at_the_extension_usages(case):
    """An extension whose new clone carries a moved cluster c changes only L_c at the usages expand gives it (and at
    every share of the parent's usage): the other clusters' losses and the state terms keep their values, and L_c is
    the pre-screen's value."""
    from sapling.cn.grow import Search, _encode
    bulk, trees, u0 = _cases()[case]
    pytest.importorskip("sapling.cn._core")
    srch = Search(bulk, beam=2, workers=2, merge_rows=True, growth_events="all", log=None)
    sc = srch.scorer
    checked = 0
    for t, u in list(zip(trees, u0))[:6]:
        u = np.asarray(u, dtype=float)
        base = sc.cluster_losses(_encode(t), u, 3, None, None)
        if not np.isfinite(base.sum()):
            continue
        cls = [c for c in range(len(base)) if any(c in x for x in t.clusters)]
        for shares, exp in (([], True), (list(Search.GRID), False)):
            res = sc.prescreen_cluster_extensions(_encode(t), u, cls, shares, exp, 3)
            node = t.node_of()
            for c, kind, p, v, L, a in res:
                t_minus, u_minus, contracted = t.remove(("c", c), u)
                assert contracted is None
                x, uu = t_minus.expand_at(("c", c), u_minus, ("leaf", p) if kind == 0 else ("split", p, v))
                if a >= 0:
                    w = x.k - 1
                    tot = uu[:, p] + uu[:, w]
                    uu[:, w], uu[:, p] = a * tot, (1.0 - a) * tot
                full = sc.cluster_losses(_encode(x), uu, 3, None, None)
                if not np.isfinite(L):
                    assert not np.isfinite(full[c])
                    continue
                assert full[c] == pytest.approx(L, rel=1e-12, abs=1e-9)
                other = np.delete(full - base, c)
                assert np.allclose(other, 0.0, rtol=0, atol=1e-9 * max(1.0, abs(base.sum())))
                assert _state_loss(bulk, x, uu) == pytest.approx(_state_loss(bulk, t, u), rel=1e-12, abs=1e-12)
                checked += 1
            assert node is not None
    assert checked >= 10


@pytest.mark.parametrize("usage", ["expand", "grid"])
def test_cluster_prescreen_keeps_the_best_cluster_extensions(usage):
    """prescreen_cluster_keep < 0 keeps every cluster extension (the same trees in the same order as without the
    cluster pre-screen; at expand also the same usages); keep N passes min(N, all) of them and every other extension."""
    from sapling.cn.grow import Search
    pytest.importorskip("sapling.cn._core")
    checked = 0
    for bulk, trees, u0 in _cases():
        for t, u in list(zip(trees, u0))[:4]:
            kw = dict(beam=2, workers=2, log=None, growth_events="prescreen", prescreen_keep=-1, prescreen_usage=usage)
            ref = Search(bulk, **kw)._extensions(t, u)
            srch = Search(bulk, prescreen_clusters="on", prescreen_cluster_keep=-1, **kw)
            got = srch._extensions(t, u)
            assert [x.key() for x, _ in got] == [x.key() for x, _ in ref]
            if usage == "expand":
                for (_, a), (_, b) in zip(got, ref):
                    assert np.array_equal(a, b)
            n_cl = srch.stats["prescreen"]["clusters_kept"]

            def is_cl(x):
                w = x.k - 1
                return bool(x.clusters[w]) and not x.cn[w] and x.dbl[w] is None

            assert n_cl == sum(is_cl(x) for x, _ in ref)
            for keep in (0, 3):
                s2 = Search(bulk, prescreen_clusters="on", prescreen_cluster_keep=keep, **kw)
                p = s2._extensions(t, u)
                assert sum(is_cl(x) for x, _ in p) == min(keep, n_cl)
                assert len(p) == len(ref) - n_cl + min(keep, n_cl)
            checked += 1
    assert checked >= 5
