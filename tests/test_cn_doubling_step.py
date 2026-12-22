"""Repaired polishing moves (Search move_repair) and the doubling step (doubling_search "polish"): the candidates, the
accept rule, the C++ core against the per-tree passes, and a planted instance with separate doublings on two lineages.

    PYTHONPATH=<fastppm-cn>/build/src:. python -m pytest tests/test_cn_doubling_step.py
"""
import numpy as np
import pytest

from sapling.cn import moves as mv
from sapling.cn import transition as tm
from sapling.cn.tree import Tree
from test_cn_gaussian import _with_copy_numbers
from test_cn_segment import _hand_bulk

PRM = tm.Params(gamma_plus=0.05, gamma_minus=0.05, xi=0.2, gamma_d=0.1)


def _search(bulk, **kw):
    pytest.importorskip("fastppm")
    pytest.importorskip("sapling.cn._core")
    from sapling.cn.grow import Search
    opts = dict(beam=3, workers=2, screen_iterations=10, reuse="on", reuse_scope="direct", merge="on", merge_rows=True,
                warm_state="on", kappa_reuse="on", prior="transition", transition_params=PRM, growth_events="prescreen",
                prescreen_keep=50, prescreen_usage="grid", segment_step="on", cluster_step="on", recurrence="on",
                doubling_events="on", segment_states="called+normal", m=30, cn_loss="gaussian", error_rate=0.003,
                polish_growth="every:2", log=None)
    opts.update(kw)
    return Search(bulk, **opts)


def _bulk():
    return _with_copy_numbers(_hand_bulk())


def _uniform(bulk, t):
    return np.full((bulk.num_samples, t.k), 1.0 / t.k)


def _states(t, S):
    return [tuple(x) for x in t.states(S)]


def _on(t):
    return {v for v in range(t.k) if t.dbl[v] is not None}


def _tree(parent, clusters, cn, on=()):
    dbl = [None] * len(parent)
    for j, v in enumerate(on):
        dbl[v] = j
    return Tree(parent, clusters, cn, dbl, dev=True)


# ------------------------------------------------------------------ move_repair

def _repair_cases():
    # 0 -> 1 (C0, s1 to (1,0)) -> 2 (C1, s0 to (2,2), s1 to (2,0)) -> 3 (s2 to (2,1)); 1 -> 4 (s0 to (2,2), s2 to (2,2))
    a = _tree([-1, 0, 1, 2, 1], [set(), {0}, {1}, set(), set()],
              [{}, {1: (1, 0)}, {0: (2, 2), 1: (2, 0)}, {2: (2, 1)}, {0: (2, 2), 2: (2, 2)}])
    # the same clones with a doubling on 2
    b = _tree([-1, 0, 1, 2, 1], [set(), {0}, {1}, set(), set()],
              [{}, {1: (1, 0)}, {}, {2: (2, 1)}, {0: (2, 2), 2: (2, 2)}], on=[2])
    return [a, b]


def test_repair_drops_exactly_the_events_without_effect():
    """Over every clone move of two trees: a repaired tree has the states of the move's tree on every segment and clone,
    lacks exactly its events that set the state their clone has anyway, and passes _ok; None only if a clone is left
    without events or the tree is invalid for another reason."""
    bulk = _bulk()
    S, srch = bulk.num_segments, _search(bulk)
    n = 0
    for t in _repair_cases():
        assert srch._ok(t)
        for d, x, _, _ in mv.clone_moves(t, _uniform(bulk, t)):
            if srch._ok(x):
                assert srch._repaired(x).key() == x.key()
                continue
            idle = {(v, s) for v in range(1, x.k) for s, b in x.cn[v].items() if x.base_state(v, s, S) == b}
            left = Tree(x.parent, x.clusters, [{s: b for s, b in e.items() if (v, s) not in idle} for v, e in enumerate(x.cn)],
                        x.dbl, x.dev)
            r = srch._repaired(x)
            if r is None:
                assert srch._empty(left) or not srch._ok(left)
                continue
            n += 1
            assert idle and srch._ok(r) and not srch._empty(r)
            assert _states(r, S) == _states(x, S)
            assert r.cn == left.cn and r.clusters == x.clusters and r.parent == x.parent and r.dbl == x.dbl
    assert n > 0


def test_repaired_moves_join_the_polishing_moves():
    bulk = _bulk()
    on, off = _search(bulk), _search(bulk, move_repair="off")
    more = 0
    for t in _repair_cases():
        a, b = ({c[0].key() for c in s._polish_moves(t, _uniform(bulk, t))} for s in (on, off))
        assert b <= a
        more += len(a - b)
        assert all(on._ok(c[0]) and not on._empty(c[0]) for c in on._polish_moves(t, _uniform(bulk, t)))
    assert more > 0 and on.stats["repaired"] >= more and off.stats["repaired"] == 0


# ------------------------------------------------------------------ candidates of the doubling step

def _by_desc(srch, t):
    out = {d: x for x, d in srch._doubling_candidates(t)}
    keys = [x.key() for x in out.values()]
    assert len(set(keys)) == len(keys) and t.key() not in keys
    for x in out.values():
        assert srch._ok(x) and not srch._empty(x) and x.k == t.k and x.parent == t.parent and x.clusters == t.clusters
    return out


def test_candidates_on_move_drop_down_except():
    """0 -> 1 (C0) -> 2 (doubling, C1) -> 3 (s0 to (2,1)), 4 (s1 to (1,1), the doubling undone there; s2 to (2,1));
    1 -> 5 (s2 to (1,0))."""
    bulk = _bulk()
    srch = _search(bulk)
    t = _tree([-1, 0, 1, 2, 2, 1], [set(), {0}, {1}, set(), set(), set()],
              [{}, {}, {}, {0: (2, 1)}, {1: (1, 1), 2: (2, 1)}, {2: (1, 0)}], on=[2])
    assert srch._ok(t)
    c = _by_desc(srch, t)
    # on: a second doubling beside the first; above or below it, it replaces the first one
    assert _on(c[("on", 5)]) == {2, 5}
    assert _on(c[("on", 1)]) == {1} and _on(c[("on", 3)]) == {3}
    # the doubling moved to 5: clone 4's event to (1,1) has no effect any more and is dropped, its other event stays
    x = c[("move", 2, 5)]
    assert _on(x) == {5} and x.cn[4] == {2: (2, 1)} and x.cn[3] == {0: (2, 1)}
    assert _on(c[("drop", 2)]) == set() and c[("drop", 2)].cn[4] == {2: (2, 1)}
    assert _on(c[("down", 2)]) == {3, 4}
    # 4 taken out of the doubling: it stays on 4's sibling 3 only. That is the tree of ("on", 3), so it is listed once
    assert ("except", 4) not in c and c[("on", 3)].cn[4] == {2: (2, 1)}


def test_candidate_except_covers_every_branch_off_the_path():
    """0 -> 1 (C0) -> 2 (doubling, C1) -> 3 (s0 to (2,1)) -> 4 (s1 to (1,1), s2 to (2,1)), 6 (s2 to (3,2)); 2 -> 5
    (s2 to (3,2)). Clone 4 taken out: doublings on 5 (off the path at 2) and 6 (off the path at 3)."""
    bulk = _bulk()
    srch = _search(bulk)
    t = _tree([-1, 0, 1, 2, 3, 2, 3], [set(), {0}, {1}, set(), set(), set(), set()],
              [{}, {}, {}, {0: (2, 1)}, {1: (1, 1), 2: (2, 1)}, {2: (3, 2)}, {2: (3, 2)}], on=[2])
    assert srch._ok(t)
    x = _by_desc(srch, t)[("except", 4)]
    assert _on(x) == {5, 6} and x.cn[4] == {2: (2, 1)} and x.cn[5] == {2: (3, 2)}


def test_candidate_events_replaces_a_bundle_by_doublings_below():
    """0 -> 1 (C0, s1 to (1,0)) -> 2 (C1; s0 to (2,2) and s1 to (2,0): twice the parent's states; s2 to (2,1)) -> 3 (s2 to
    (3,1)), 4 (s2 to (2,0)). ("events", 2): the two events go, doublings on 3 and 4, s2 to (2,1) stays."""
    bulk = _bulk()
    srch = _search(bulk)
    t = _tree([-1, 0, 1, 2, 2], [set(), {0}, {1}, set(), set()],
              [{}, {1: (1, 0)}, {0: (2, 2), 1: (2, 0), 2: (2, 1)}, {2: (3, 1)}, {2: (2, 0)}])
    assert srch._ok(t)
    c = _by_desc(srch, t)
    x = c[("events", 2)]
    assert _on(x) == {3, 4} and x.cn[2] == {2: (2, 1)}
    assert {d[0] for d in c} == {"on", "events"}
    # a child with a doubling below it gets none (one per path)
    t2 = _tree([-1, 0, 1, 2, 2, 4], [set(), {0}, {1}, set(), set(), set()],
               [{}, {1: (1, 0)}, {0: (2, 2), 1: (2, 0), 2: (2, 1)}, {2: (3, 1)}, {2: (2, 0)}, {}], on=[5])
    assert _on(_by_desc(srch, t2)[("events", 2)]) == {3, 5}


# ------------------------------------------------------------------ the step

@pytest.mark.parametrize("kw", [dict(), dict(prior="copy", transition_params=None),
                                dict(prior="copy", transition_params=None, budget=6)])
@pytest.mark.parametrize("lookahead", [False, True])
def test_step_never_raises_the_objective(kw, lookahead):
    """An accepted step is below the lower bound of the tree it started from and its loss is the tree's own; polish with
    the step ends at or below its start, and with a budget at most E events."""
    from sapling.cn.grow import _encode
    bulk = _bulk()
    accepted = 0
    for t in _repair_cases():
        srch = _search(bulk, **kw)
        r = srch._map([(t, _uniform(bulk, t))])[0]
        assert np.isfinite(r[0])
        x = srch.doubling_step(t, r[2], r[0], r[1], lookahead=lookahead)
        if x is not None:
            accepted += 1
            t2, u2, l2, lo2 = x
            assert l2 < r[1] and lo2 <= l2 and srch._ok(t2)
            again = srch.scorer.score([_encode(t2)], [u2], 3, 100000)[0][0]
            assert again == pytest.approx(l2, abs=2 * bulk.num_samples)  # eps = 1 per sample
        t3, u3, l3, lo3, moves = srch.polish(t, r[2], r[0], r[1], log=False)
        assert l3 <= r[0] and srch._ok(t3)
        if "budget" in kw:
            assert t3.num_events() <= 6
        assert srch.stats["doubling_step"]["calls"] > 0
    if not kw:
        assert accepted > 0


def test_step_is_off_without_doublings_or_by_option():
    bulk = _bulk()
    t = _repair_cases()[0]
    for kw in (dict(doubling="off"), dict(doubling_search="off")):
        srch = _search(bulk, **kw)
        r = srch._map([(t, _uniform(bulk, t))])[0]
        t2 = srch.polish(t, r[2], r[0], r[1], log=False)[0]
        assert srch.stats["doubling_step"]["calls"] == 0
        if "doubling" in kw:
            assert not t2.has_doubling
    for bad in (dict(doubling_search="growth"), dict(move_repair="yes"), dict(doubling_top=0), dict(doubling_except=-1)):
        with pytest.raises(ValueError):
            _search(bulk, **bad)


def test_a_growth_polish_does_not_stand_for_the_final_polish():
    """The final polish may be skipped for a tree that is a local optimum (is_local_opt); a polish in growth, without the
    look-ahead of the final polish's doubling step, does not make one."""
    bulk = _bulk()
    t = _repair_cases()[0]
    srch = _search(bulk)
    r = srch._map([(t, _uniform(bulk, t))])[0]
    x = srch.polish(t, r[2], r[0], r[1], log=False, ctx="polish-grow")
    assert not srch.is_local_opt(x[0], x[1])
    y = srch.polish(*x[:4], log=False)
    assert srch.is_local_opt(y[0], y[1])


def test_a_doubling_undone_on_every_segment_is_not_a_clone():
    """A clone with a doubling, no SNV cluster and events back to its parent's state on every segment equals its parent
    (fastppm-CN refuses it): not valid; with one segment changed, or with a cluster, it is."""
    S = 3
    for clusters, ev, ok in ((set(), {0: (1, 1), 1: (1, 1), 2: (1, 1)}, False), (set(), {0: (1, 1), 1: (1, 1)}, True),
                             ({1}, {0: (1, 1), 1: (1, 1), 2: (1, 1)}, True)):
        t = _tree([-1, 0, 1], [set(), {0}, clusters], [{}, {}, ev], on=[2])
        assert t.valid(S, recurrence=True) == ok


# ------------------------------------------------------------------ the core

def test_core_gains_equal_the_passes_per_tree():
    """segment_tm_gains (parallel over trees and segments) = the summed gains of segment_tm_pass, tree by tree, and
    _predicted = the loss minus them."""
    from sapling.cn.grow import _encode
    bulk = _bulk()
    srch = _search(bulk)
    trees = [x for t in _repair_cases() for x, _ in srch._doubling_candidates(t)]
    res = srch._map([(x, _uniform(bulk, x)) for x in trees])
    states = srch._states_for(srch.segment_states)
    want = []
    for x, r in zip(trees, res):
        sp = srch.scorer.segment_tm_pass(_encode(x), r[2], states, srch.rounds, 1000, srch.parallel_m, False)
        want.append(sum(base - best for s, base, best, m, _ in sp if m > 0))
    got = srch.scorer.segment_tm_gains([_encode(x) for x in trees], [r[2] for r in res], states, srch.rounds, 1000,
                                       srch.parallel_m, False)
    assert got.tolist() == want and max(want) > 0
    assert srch._predicted(trees, res) == [r[0] - w for r, w in zip(res, want)]


@pytest.mark.parametrize("merge", [False, True])
def test_samples_in_parallel_give_the_same_score(merge):
    """With fewer trees than threads the samples of a tree are solved in parallel: the same losses, usages, kappa and
    states of the next solve as with one thread."""
    from sapling.cn.grow import _encode, _groups, make_scorer
    bulk = _bulk()
    bulk.groups = _groups(bulk)
    out = []
    for n in (1, 8):
        sc = make_scorer(bulk, threads=n, prior="transition", transition=PRM, merge_rows=merge, warm_state=True,
                         error_rate=0.003, cn_loss="gaussian")
        sc.set_recurrence(True)
        sc.set_doubling_events(True)
        rows = []
        for t in _repair_cases():
            a = sc.score_ex([_encode(t)], [_uniform(bulk, t)], 3, 100000, None, None, 1, True)
            b = sc.score_ex([_encode(t)], [a["u"][0]], 3, 100000, a["states"], None, 0, False)
            rows.append([a["loss"][0], a["lower"][0], np.asarray(a["u"][0]), np.asarray(a["kappa"][0]), b["loss"][0],
                         b["lower"][0], np.asarray(b["u"][0])])
        out.append(rows)
    for x, y in zip(*out):
        assert all(np.array_equal(p, q) for p, q in zip(x, y))


# ------------------------------------------------------------------ planted doublings on two lineages

def _planted():
    """The normal clone and 1 (C0; s0-s5 to (1,0)) -> 2 (C1) -> 3 (doubling, C2), 4 (doubling, C3), 5 (C4): the two doubled
    lineages share the SNVs of C1 with the undoubled clone 5. Samples of clones 1, 3, 4 and two of clone 5 (0.95 each), 14
    segments, 60 SNVs per cluster, reads and copy numbers drawn from the tree. Returns (bulk, tree, usages)."""
    from sapling.cn.data import Bulk
    rng = np.random.default_rng(5)
    S, per = 14, 60
    t = _tree([-1, 0, 1, 2, 2, 2], [set(), {0}, {1}, {2}, {3}, {4}], [{}, {s: (1, 0) for s in range(6)}, {}, {}, {}, {}],
              on=[3, 4])
    u = np.array([[0.05, 0.95, 0, 0, 0, 0], [0, 0, 0.05, 0.95, 0, 0], [0, 0, 0.05, 0, 0.95, 0], [0, 0, 0.05, 0, 0, 0.95],
                  [0.05, 0, 0, 0, 0, 0.95]])
    P = len(u)
    below = {1: {1, 2, 3, 4, 5}, 2: {2, 3, 4, 5}, 3: {3}, 4: {4}, 5: {5}}
    cn = np.array(t.states(S), dtype=float)                                             # segments x clones x 2
    mean = np.einsum("pv,svh->psh", u, cn)
    v_, d_, seg, clu = [], [], [], []
    for c in range(5):
        w = c + 1
        for i in range(per):
            s = i % S
            # two copies in a doubled clone, one in an SNV born there after the doubling (every other one)
            m = [0 if x not in below[w] else 2 if t.dbl[x] is not None and (x != w or i % 2) else 1 for x in range(t.k)]
            d = rng.integers(80, 160, size=P)
            v_.append(rng.binomial(d, np.clip(u @ m / mean[:, s].sum(axis=1), 0, 1)))
            d_.append(d)
            seg.append(s)
            clu.append(c)
    mu = [[{} for _ in range(S)] for _ in range(P)]
    for p in range(P):
        for s in range(S):
            for v in range(t.k):
                if u[p, v] > 0:
                    b = t.states(S)[s][v]
                    mu[p][s][b] = mu[p][s].get(b, 0.0) + u[p, v]
    bulk = Bulk(v=np.array(v_), d=np.array(d_), seg=np.array(seg), mu=mu, snv_ids=np.arange(len(seg)),
                segment_ids=np.arange(S), cluster=np.array(clu))
    x = np.zeros((P, S, 5))
    x[..., :2] = np.maximum(mean + rng.normal(0, 0.02, size=mean.shape), 0.01)
    x[..., 2:4] = 4e-4
    bulk.copy_numbers = x
    return bulk, t, u


def _check_planted(t, u):
    """Two doublings, the samples of clones 3 and 4 below them and the other three not."""
    r = t.region()
    share = u[:, [v for v in range(t.k) if r[v] is not None]].sum(axis=1)
    assert len(_on(t)) == 2
    assert np.all(share[[1, 2]] > 0.9) and np.all(share[[0, 3, 4]] < 0.1), share


@pytest.mark.parametrize("start", ["one doubling", "events"])
def test_step_splits_a_doubling_that_single_moves_cannot(start):
    """Polishing from the planted topology with one doubling on clone 2, undone in clone 5 by an event on every segment, or
    with clone 2 carrying an event to twice the state on every segment instead. Each is a trap for single moves: the
    objective of the planted tree is reached with the doubling step only."""
    bulk, truth, u = _planted()
    S, st = bulk.num_segments, truth.states(bulk.num_segments)
    cn = [dict(e) for e in truth.cn]
    cn[5] = {s: st[s][5] for s in range(S)}
    if start == "events":
        cn[2] = {s: st[s][3] for s in range(S)}
    t = _tree(truth.parent, truth.clusters, cn, on=[2] if start == "one doubling" else [])
    end = {}
    for search in ("polish", "off"):
        srch = _search(bulk, doubling_search=search)
        assert srch._ok(t)
        ref, r = srch._map([(truth, u)])[0], srch._map([(t, u)])[0]
        x = srch.polish(t, r[2], r[0], r[1], log=False)
        end[search] = x[2] - ref[0]
        if search == "polish":
            _check_planted(x[0], x[1])
    slack = 2 * bulk.num_samples  # eps = 1 per sample in both scores
    assert end["polish"] <= slack < end["off"], end


def test_search_from_scratch_finds_both_doublings():
    bulk, truth, u = _planted()
    srch = _search(bulk, beam=10)
    t, w, loss, lower, _ = srch.polish(*srch.grow(truth.k)[0], log=False)
    assert loss <= srch._map([(truth, u)])[0][0] + 2 * bulk.num_samples  # both under the final transition parameters
    _check_planted(t, w)
