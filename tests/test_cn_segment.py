"""The segment step of Sapling-CN (cpp/core.cpp Scorer.segment_losses / segment_pass, grow.Search.segment_step) and the
growth by clusters and doublings (--growth-events clusters).

    PYTHONPATH=<fastppm-cn>/build-ws/src:. python -m pytest tests/test_cn_segment.py

The tests need the fastppm module and the built core; those on an instance use SAPLING_CN_INSTANCE (default
../instances/l10s45) and are skipped without it.
"""
import random

import numpy as np
import pytest

from sapling.cn.tree import Tree
from test_cn_doubling import _instance_trees


def _hand_bulk():
    """Three samples, three segments, two SNV clusters; calls with doubled states."""
    from sapling.cn.data import Bulk
    rng = np.random.default_rng(3)
    n, P = 24, 3
    seg = np.repeat([0, 1, 2], 8)
    cluster = np.array([0, 1] * 12)
    d = rng.integers(40, 80, size=(n, P))
    v = (d * rng.uniform(0.05, 0.5, size=(n, P))).astype(int)
    mu = [[{(1, 1): 0.4, (2, 2): 0.4, (2, 0): 0.2}, {(1, 1): 0.5, (2, 2): 0.3, (1, 0): 0.2}, {(1, 1): 0.6, (2, 1): 0.4}],
          [{(1, 1): 0.3, (2, 2): 0.5, (2, 0): 0.2}, {(1, 1): 0.6, (2, 2): 0.2, (1, 0): 0.2}, {(1, 1): 0.5, (2, 1): 0.5}],
          [{(1, 1): 0.5, (2, 2): 0.3, (4, 2): 0.2}, {(1, 1): 0.4, (2, 2): 0.4, (1, 0): 0.2}, {(1, 1): 0.7, (2, 1): 0.3}]]
    return Bulk(v=v, d=d, seg=seg, mu=mu, snv_ids=np.arange(n), segment_ids=np.arange(3), cluster=cluster)


def _hand_trees():
    # 0 -> 1 (C0, s1 to (1,0)) -> 2 (doubling) -> 3 (C1, s0 to (2,0)); 1 -> 4 (s2 to (2,1))
    t1 = Tree([-1, 0, 1, 2, 1], [set(), {0}, set(), {1}, set()], [{}, {1: (1, 0)}, {}, {0: (2, 0)}, {2: (2, 1)}],
              [None, None, 0, None, None])
    # 0 -> 1 (C0, C1) -> 2 (doubling); 1 -> 3 (s0 to (2,0), s2 to (2,1))
    t2 = Tree([-1, 0, 1, 1], [set(), {0, 1}, set(), set()], [{}, {}, {}, {0: (2, 0), 2: (2, 1)}], [None, None, 0, None])
    return [t1, t2]


def _scorer(bulk, nu=0.0, prior="copy"):
    pytest.importorskip("fastppm")
    pytest.importorskip("sapling.cn._core")
    from sapling.cn.grow import _groups, make_scorer
    bulk.groups = _groups(bulk)
    return make_scorer(bulk, threads=2, prior=prior, merge_rows=True, error_rate=nu)


def _cases(nu=0.0):
    bulk, trees, u0 = _instance_trees(10, seed=11)
    hb = _hand_bulk()
    ht = _hand_trees()
    nr = np.random.default_rng(4)
    return [(bulk, trees, u0), (hb, ht, [nr.dirichlet(np.ones(t.k), size=hb.num_samples) for t in ht])]


# ------------------------------------------------------------------ the loss at fixed u is a sum over segments

@pytest.mark.parametrize("nu,prior", [(0.0, "copy"), (0.01, "copy"), (0.0, "none")])
def test_segment_losses_sum_to_the_tree_loss(nu, prior):
    """At the usages and multiplicities of a score (and its omega), the segment losses sum to the score's loss."""
    from sapling.cn.grow import _encode, score
    checked = 0
    for bulk, trees, u0 in _cases(nu):
        sc = _scorer(bulk, nu, prior)
        for t, u in zip(trees, u0):
            r = score(bulk, t, u, prior=prior, merge_rows=True, error_rate=nu)
            if not np.isfinite(r["loss"]):
                continue
            om = None if r["omega"] is None else {k: w[0] for k, w in r["omega"].items()}
            Ls = sc.segment_losses(_encode(t), r["u"], 3, np.asarray(r["M"], dtype=np.int32), om)
            assert Ls.shape == (bulk.num_segments,)
            assert Ls.sum() == pytest.approx(r["loss"], rel=1e-6), (checked, Ls.sum(), r["loss"])
            checked += 1
    assert checked >= 6


@pytest.mark.parametrize("nu", [0.0, 0.01])
def test_segment_losses_refit_at_u(nu):
    """Without M, the multiplicities and omega are fitted at u as a score fits them (choose, omega step, until no
    multiplicity changes): the sum equals the loss of Python's choice at u evaluated with M and omega."""
    from sapling.cn.grow import _encode, _initial_omega, _update_omega, choose_multiplicities, snv_groups
    checked = 0
    for bulk, trees, u0 in _cases(nu):
        sc = _scorer(bulk, nu)
        for t, u in zip(trees, u0):
            options = snv_groups(bulk, t)
            if options is None:
                continue
            omega, prev = _initial_omega(options), None
            for _ in range(3):
                M, chosen = choose_multiplicities(bulk, t, u, options, omega, nu)
                if prev is not None and np.array_equal(M, prev):
                    break
                omega = _update_omega(options, chosen, omega, 1.0)
                prev = M
            ref = sc.segment_losses(_encode(t), u, 3, np.asarray(M, dtype=np.int32), {k: w[0] for k, w in omega.items()})
            got = sc.segment_losses(_encode(t), u, 3)
            if not np.isfinite(ref.sum()):
                continue
            assert got.sum() == pytest.approx(ref.sum(), rel=1e-9)
            checked += 1
    assert checked >= 6


# ------------------------------------------------------------------ the move of a segment equals a brute force

def _seg_valid(t, s, S):
    """Tree.valid, a change at every event, and each (s, B) once per region on segment s."""
    if not t.valid(S):
        return False
    st, reg = t.states(S), t.region()
    seen = set()
    for v in range(1, t.k):
        if s in t.cn[v]:
            b = t.cn[v][s]
            if st[s][t.parent[v]] == b or (b, reg[v]) in seen:
                return False
            seen.add((b, reg[v]))
    return True


def _one_move(t, s, adds, S):
    """Every valid tree one move of the copy-number events of s away from t (move to another clone, drop, change of
    state, add), the clones kept."""
    ev = {v: t.cn[v][s] for v in range(1, t.k) if s in t.cn[v]}

    def mk(new):
        x = t.copy()
        for v in range(x.k):
            x.cn[v].pop(s, None)
        for v, b in new.items():
            x.cn[v][s] = b
        return x

    free = [w for w in range(1, t.k) if t.dbl[w] is None and w not in ev]
    out = []
    for v, b in ev.items():
        rest = {w: c for w, c in ev.items() if w != v}
        if t.clusters[v] or len(t.cn[v]) > 1:
            out.append(mk(rest))
            out += [mk({**rest, w: b}) for w in free]
        out += [mk({**rest, v: b2}) for b2 in adds if b2 != b]
    out += [mk({**ev, w: b2}) for b2 in adds for w in free]
    return [x for x in out if _seg_valid(x, s, S)]


def test_segment_move_equals_brute_force():
    """The first move the segment step applies on each segment is the best valid move of that segment at fixed u."""
    from sapling.cn.grow import _encode, score
    checked = moved = 0
    for bulk, trees, u0 in _cases():
        sc = _scorer(bulk)
        S = bulk.num_segments
        adds = [[tuple(b) for b in bulk.cn_events(s)] for s in range(S)]
        for t, u in zip(trees, u0):
            r = score(bulk, t, u, merge_rows=True)
            if not np.isfinite(r["loss"]):
                continue
            uu = r["u"]
            base = sc.segment_losses(_encode(t), uu, 3)
            res = sc.segment_pass(_encode(t), uu, adds, 3, 1)
            for s, b0, b1, m, evs in res:
                assert b0 == pytest.approx(base[s], rel=1e-12, abs=1e-9)
                cands = _one_move(t, s, adds[s], S)
                bf = min((sc.segment_losses(_encode(x), uu, 3)[s] for x in cands), default=np.inf)
                tol = 1e-12 * max(1.0, abs(b0))
                if m == 0:
                    assert not bf < b0 - tol, (s, b0, bf)
                    assert b1 == b0
                else:
                    moved += 1
                    assert b1 == pytest.approx(bf, rel=1e-12, abs=1e-9), (s, b1, bf)
                    x = t.copy()
                    for v in range(x.k):
                        x.cn[v].pop(s, None)
                    for w, a, b in evs:
                        x.cn[w][s] = (a, b)
                    assert any(y.cn == x.cn for y in cands)
                    assert sc.segment_losses(_encode(x), uu, 3)[s] == b1
                checked += 1
    assert checked >= 20 and moved >= 5


# ------------------------------------------------------------------ the segment step in the search

@pytest.mark.parametrize("case", [0, 1])
def test_segment_step_gives_valid_trees_that_lower_the_loss(case):
    from sapling.cn.grow import Search
    bulk, trees, u0 = _cases()[case]
    pytest.importorskip("sapling.cn._core")
    srch = Search(bulk, beam=2, workers=2, merge_rows=True, segment_step="on", log=None)
    S = bulk.num_segments
    changed = 0
    for t, u in zip(trees, u0):
        r = srch._map([(t, u)])[0]
        if not np.isfinite(r[0]):
            continue
        t2, u2, loss, lower, kept = srch.segment_step(t, r[2], r[0], r[1])
        assert t2.k == t.k and t2.parent == t.parent and t2.clusters == t.clusters and t2.dbl == t.dbl
        assert srch._ok(t2)
        assert all(t2.clusters[v] or t2.cn[v] or t2.dbl[v] is not None for v in range(1, t2.k))
        for s in range(S):
            assert _seg_valid(t2, s, S)
        assert loss <= r[0]
        if kept:
            assert loss < r[0]
            changed += 1
    assert changed >= 1


def test_growth_events_clusters():
    """growth_events clusters: every extension's new clone carries a cluster or a doubling."""
    from sapling.cn.grow import Search, start_tree
    bulk, trees, u0 = _cases()[0]
    pytest.importorskip("sapling.cn._core")
    t = start_tree(bulk, "majority")
    u = np.tile([0.2, 0.8], (bulk.num_samples, 1))
    a = Search(bulk, beam=2, workers=1, log=None, growth_events="all")._new_clone_candidates(t, u)
    c = Search(bulk, beam=2, workers=1, log=None, growth_events="clusters")._new_clone_candidates(t, u)
    assert 0 < len(c) < len(a)
    for x, _ in c:
        new = x.k - 1
        assert x.clusters[new] or x.dbl[new] is not None
        assert not x.cn[new]
    keys = {x.key() for x, _ in a}
    assert all(x.key() in keys for x, _ in c)


def test_polish_with_segment_step_has_no_single_copy_number_moves():
    from sapling.cn.grow import Search
    bulk, trees, u0 = _cases()[0]
    pytest.importorskip("sapling.cn._core")
    on = Search(bulk, beam=2, workers=1, log=None, segment_step="on")
    off = Search(bulk, beam=2, workers=1, log=None)
    t, u = trees[0], u0[0]
    mon = on._polish_moves(t, u)
    assert all(not (d[0] == "event" and d[1][0] == "s") for _, _, _, d, _ in mon)
    assert any(d[0] == "event" and d[1][0] == "s" for _, _, _, d, _ in off._polish_moves(t, u))
    assert {x[0].key() for x in mon} <= {x[0].key() for x in off._polish_moves(t, u)}


def test_polish_with_segment_step_converges():
    from sapling.cn.grow import Search
    bulk, trees, u0 = _cases()[1]
    pytest.importorskip("sapling.cn._core")
    srch = Search(bulk, beam=2, workers=2, merge_rows=True, segment_step="on", reuse="on", log=None)
    t = trees[0]
    r = srch._map([(t, u0[0])])[0]
    t2, u2, loss, lower, moves = srch.polish(t, r[2], r[0], r[1], log=False)
    assert loss <= r[0] and srch._ok(t2)
    # converged: neither the segment step nor a sweep of the structural moves improves
    t3, _, l3, _, kept = srch.segment_step(t2, u2, loss, lower)
    assert kept == 0


# ------------------------------------------------------------------ the pre-screen of copy-number extensions

@pytest.mark.parametrize("case", [0, 1])
def test_prescreen_gain_is_the_whole_gain_at_the_extension_usages(case):
    """An extension whose new clone carries a lone copy-number event on s changes only L_s at the usages expand gives
    it: the sum of the segment losses changes by the change of L_s (segment_loss_batch)."""
    from sapling.cn.grow import Search, _encode
    bulk, trees, u0 = _cases()[case]
    pytest.importorskip("sapling.cn._core")
    srch = Search(bulk, beam=2, workers=2, merge_rows=True, growth_events="all", log=None)
    sc = srch.scorer
    checked = 0
    for t, u in zip(trees[:4], u0[:4]):
        base = sc.segment_losses(_encode(t), u, 3)
        if not np.isfinite(base.sum()):
            continue
        items = [x for x in srch._new_clone_candidates(t, u, with_events=True) if x[2][0] == "s"]
        items = items[:: max(1, len(items) // 25)]
        L = sc.segment_loss_batch([_encode(x) for x, _, _ in items], [np.asarray(uu) for _, uu, _ in items],
                                  [e[1] for _, _, e in items], 3)
        for (x, uu, e), l in zip(items, L):
            full = sc.segment_losses(_encode(x), uu, 3)
            assert full[e[1]] == l
            if not np.isfinite(l):
                continue
            other = np.delete(full - base, e[1])
            assert np.allclose(other, 0.0, rtol=0, atol=1e-9 * max(1.0, abs(base.sum()))), (e, np.abs(other).max())
            checked += 1
            # prescreen_usage grid: the new clone takes a share of u_p + u_w; still only L_s changes
            w = x.k - 1
            p = x.parent[w]
            for a in Search.GRID:
                v = np.array(uu, dtype=float)
                tot = v[:, p] + v[:, w]
                v[:, w], v[:, p] = a * tot, (1 - a) * tot
                fa = sc.segment_losses(_encode(x), v, 3)
                if np.isfinite(fa.sum()):
                    assert np.allclose(np.delete(fa - base, e[1]), 0.0, rtol=0, atol=1e-9 * max(1.0, abs(base.sum())))
    assert checked >= 10


def test_prescreen_keeps_clusters_doublings_and_the_best_copy_number_extensions():
    from sapling.cn.grow import Search, start_tree
    bulk, trees, u0 = _cases()[0]
    pytest.importorskip("sapling.cn._core")
    t, u = trees[1], u0[1]
    a = Search(bulk, beam=2, workers=1, log=None, growth_events="all")._new_clone_candidates(t, u, with_events=True)
    p_all = Search(bulk, beam=2, workers=1, log=None, growth_events="prescreen", prescreen_keep=-1)._extensions(t, u)
    assert [x.key() for x, _, _ in a] == [x.key() for x, _ in p_all]
    n_cn = sum(e[0] == "s" for _, _, e in a)
    for keep in (0, 5):
        srch = Search(bulk, beam=2, workers=1, log=None, growth_events="prescreen", prescreen_keep=keep)
        p = srch._extensions(t, u)
        assert len(p) == len(a) - n_cn + min(keep, n_cn)
        ranks = [srch._prescreen_rank[x.key()] for x, _ in p if x.cn[x.k - 1]]
        assert sorted(ranks) == list(range(min(keep, n_cn)))


# ------------------------------------------------------------------ the cluster step

def _state_loss(bulk, t, u):
    """The state-fraction terms of the loss at u: (f_B - mu_B)^2 over the states of the tree and the called states."""
    S, st = bulk.num_segments, t.states(bulk.num_segments)
    tot = 0.0
    for p in range(bulk.num_samples):
        for s in range(S):
            for b in set(st[s]) | set(bulk.mu[p][s]):
                g = sum(u[p][v] for v in range(t.k) if st[s][v] == b)
                tot += bulk.weight[p, s] * (g - bulk.mu[p][s].get(b, 0.0)) ** 2
    return tot


@pytest.mark.parametrize("nu", [0.0, 0.01])
def test_cluster_losses_plus_state_terms_are_the_tree_loss(nu):
    from sapling.cn.grow import _encode, score
    checked = 0
    for bulk, trees, u0 in _cases(nu):
        sc = _scorer(bulk, nu)
        for t, u in zip(trees, u0):
            r = score(bulk, t, u, merge_rows=True, error_rate=nu)
            if not np.isfinite(r["loss"]):
                continue
            om = {k: w[0] for k, w in r["omega"].items()}
            Lc = sc.cluster_losses(_encode(t), r["u"], 3, np.asarray(r["M"], dtype=np.int32), om)
            assert Lc.shape == (bulk.cluster.max() + 1,)
            assert Lc.sum() + _state_loss(bulk, t, r["u"]) == pytest.approx(r["loss"], rel=1e-6)
            checked += 1
    assert checked >= 6


def test_cluster_target_equals_brute_force():
    """The clone the cluster step picks for each cluster is the one of least loss at fixed u (the whole loss, the sum of
    the segment losses) over every clone the cluster can move to; its gain is the change of the whole loss."""
    from sapling.cn.grow import _encode, score
    checked = moved = 0
    for bulk, trees, u0 in _cases():
        sc = _scorer(bulk)
        for t, u in zip(trees, u0):
            r = score(bulk, t, u, merge_rows=True)
            if not np.isfinite(r["loss"]):
                continue
            uu = r["u"]
            total = sc.segment_losses(_encode(t), uu, 3).sum()
            Lc = sc.cluster_losses(_encode(t), uu, 3)
            for c, v, base, best, w in sc.cluster_pass(_encode(t), uu, 3):
                assert base == pytest.approx(Lc[c], rel=1e-12)
                cands = {}
                if len(t.clusters[v]) > 1 or t.cn[v] or t.dbl[v] is not None:
                    for x in range(1, t.k):
                        if x != v:
                            y = t.copy()
                            y.clusters[v].discard(c)
                            y.clusters[x].add(c)
                            cands[x] = sc.segment_losses(_encode(y), uu, 3).sum()
                bx = min(cands, key=cands.get) if cands else None
                tol = 1e-9 * max(1.0, abs(total))
                if w < 0:
                    assert bx is None or not cands[bx] < total - tol
                else:
                    moved += 1
                    assert cands[w] == pytest.approx(cands[bx], rel=1e-12, abs=1e-6)
                    assert total - cands[w] == pytest.approx(base - best, rel=1e-6, abs=1e-6)
                checked += 1
    assert checked >= 20 and moved >= 5


@pytest.mark.parametrize("case", [0, 1])
def test_cluster_step_gives_valid_trees_that_lower_the_loss(case):
    from sapling.cn.grow import Search
    bulk, trees, u0 = _cases()[case]
    pytest.importorskip("sapling.cn._core")
    srch = Search(bulk, beam=2, workers=2, merge_rows=True, segment_step="on", cluster_step="on", log=None)
    changed = 0
    for t, u in zip(trees, u0):
        r = srch._map([(t, u)])[0]
        if not np.isfinite(r[0]):
            continue
        t2, u2, loss, lower, steps = srch.fixed_u_steps(t, r[2], r[0], r[1])
        assert t2.k == t.k and t2.parent == t.parent and t2.dbl == t.dbl
        assert sorted(c for x in t2.clusters for c in x) == sorted(c for x in t.clusters for c in x)
        assert srch._ok(t2) and not srch._empty(t2)
        assert loss <= r[0]
        changed += "cluster" in steps
    assert changed >= 1 or case == 1


def test_polish_with_cluster_step_has_no_single_cluster_moves():
    from sapling.cn.grow import Search
    bulk, trees, u0 = _cases()[0]
    pytest.importorskip("sapling.cn._core")
    on = Search(bulk, beam=2, workers=1, log=None, segment_step="on", cluster_step="on", cluster_sweep="off")
    t, u = trees[0], u0[0]
    assert all(d[0] != "event" or d[1][0] == "d" for _, _, _, d, _ in on._polish_moves(t, u))
    keep = Search(bulk, beam=2, workers=1, log=None, segment_step="on", cluster_step="on", cluster_sweep="on")
    assert any(d[0] == "event" and d[1][0] == "c" for _, _, _, d, _ in keep._polish_moves(t, u))


@pytest.mark.parametrize("usage,keep", [("expand", -1), ("grid", -1), ("grid", 7), ("expand", 3)])
def test_prescreen_in_cpp_equals_the_python_reference(usage, keep):
    """_extensions (copy-number extensions enumerated and pre-screened in C++) gives the same extensions, usages and
    order as _extensions_py (every extension built in Python), on trees with and without doublings."""
    from sapling.cn.grow import Search
    checked = 0
    for bulk, trees, u0 in _cases():
        pytest.importorskip("sapling.cn._core")
        for t, u in list(zip(trees, u0))[:4]:
            kw = dict(beam=2, workers=2, log=None, growth_events="prescreen", prescreen_keep=keep, prescreen_usage=usage)
            a = Search(bulk, **kw)._extensions(t, u)
            b = Search(bulk, **kw)._extensions_py(t, u)
            assert [x.key() for x, _ in a] == [x.key() for x, _ in b]
            for (x, ua), (_, ub) in zip(a, b):
                assert np.array_equal(ua, ub)
            checked += 1
    assert checked >= 5
