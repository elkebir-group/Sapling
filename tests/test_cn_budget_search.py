"""The Sapling-CN search (growth, structural polishing) with recurrent copy-number events under a budget of events
(Search(recurrence="on", budget=E)): a copy-number event is (key, clone) at the tree level, parallel events arise only
in the budget step, and every tree the beam keeps has at most E events.

    PYTHONPATH=<fastppm-cn>/build-ws/src:. python -m pytest tests/test_cn_budget_search.py
"""
import numpy as np
import pytest

from sapling.cn import moves as mv
from sapling.cn.tree import Tree
from test_cn_budget import _recurrent_hand_trees, _recurrent_instance_trees
from test_cn_segment import _hand_bulk


def _search(bulk, rec="on", budget=None, **kw):
    pytest.importorskip("fastppm")
    pytest.importorskip("sapling.cn._core")
    from sapling.cn.grow import Search
    opts = dict(beam=3, workers=2, screen_iterations=10, reuse="on", reuse_scope="direct", reuse_top=3, merge="on",
                merge_rows=True, warm_state="on", kappa_reuse="on", prior="copy", doubling="on", trunk="majority",
                growth_events="prescreen", prescreen_keep=20, prescreen_usage="grid", segment_step="on",
                cluster_step="on", cluster_sweep="on", prescreen_clusters="on", prescreen_cluster_keep=10,
                option_cache="on", polish_growth="every:2", log=None)
    opts.update(kw)
    return Search(bulk, recurrence=rec, budget=budget, **opts)


def _events(t):
    """Per clone (clusters, copy-number events, doubling or not), as a sorted list: the events with their clones."""
    return sorted((tuple(sorted(t.clusters[v])), tuple(sorted(t.cn[v].items())), t.dbl[v] is not None)
                  for v in range(1, t.k))


# ------------------------------------------------------------------ labels and moves of (key, clone) events

def _twin_tree():
    """0 -> 1 (C0, s0 to (2,2)); 1 -> 2 (s1 to (1,0)) -> 4 (C1); 1 -> 3 (s1 to (1,0)): clones 2 and 3 carry the same
    events (one state on two branches)."""
    return Tree([-1, 0, 1, 1, 2], [set(), {0}, set(), set(), {1}], [{}, {0: (2, 2)}, {1: (1, 0)}, {1: (1, 0)}, {}])


def test_labels_stay_unique_and_moves_apply_by_descriptor_with_recurrence():
    S = 3
    t = _twin_tree()
    assert t.valid(S, recurrence=True) and t.has_recurrence()
    lab = mv.labels(t)
    assert len(set(lab)) == t.k
    u = np.full((2, t.k), 1.0 / t.k)
    events = [("c", 0), ("c", 1), ("s", 1, (1, 0)), ("s", 2, (2, 1)), ("d", 0)]
    moves = mv.clone_moves(t, u) + mv.event_moves(t, u, events, S, recurrence=True)
    kinds = {d[0] for d, *_ in moves}
    assert kinds == {"reattach", "respawn", "swap", "event"}
    inst = [d for d, *_ in moves if d[0] == "event" and len(d) == 4]
    assert {d[3] for d in inst} == {lab[2], lab[3]}  # each instance of (s1, (1,0)) is moved on its own
    for d, t2, u2, _ in moves:
        t3, u3 = mv.apply(t, u, d, S)
        assert t3.key() == t2.key() and np.allclose(u3, u2), d
    # moving one instance leaves the other in place
    for d, t2, *_ in moves:
        if d[0] == "event" and len(d) == 4 and d[2][0] != "drop":
            assert sum(1 for v in range(1, t2.k) if t2.cn[v].get(1) == (1, 0)) >= 1
    # an absent key is added once (no copy of a key already in the tree at the tree level)
    adds = [d for d, *_ in moves if d[0] == "event" and d[1] == ("s", 2, (2, 1))]
    assert adds and all(len(d) == 3 for d in adds)
    assert not [d for d, *_ in moves if d[0] == "event" and d[1] == ("s", 1, (1, 0)) and len(d) == 3]


def test_state_on_two_branches_survives_reattach_respawn_and_swap():
    """A tree with (s1, (1,0)) on two branches: a reattach, a clone removal (respawn) and an edge swap each give valid
    trees whose clones carry the same events as before (the events travel with their clone; without
    move_repair, which drops the ones left without effect)."""
    bulk = _hand_bulk()
    srch = _search(bulk, move_repair="off")
    S = bulk.num_segments
    t = _recurrent_hand_trees()[0]  # 0 -> 1 (C0, s0 (2,2)) -> 2 (C1, s1 (1,0)); 1 -> 3 (s1 (1,0), s2 (2,1))
    assert t.recurrent() == {(1, (1, 0)): [2, 3]}
    u = np.full((bulk.num_samples, t.k), 1.0 / t.k)
    found = set()
    for d, t2, u2, _ in mv.clone_moves(t, u):
        if not srch._ok(t2):
            continue
        assert t2.valid(S, recurrence=True)
        assert _events(t2) == _events(t), d
        assert sum(len(x) for x in t2.cn) == sum(len(x) for x in t.cn)
        found.add(d[0])
    assert found == {"reattach", "respawn", "swap"}
    # the same through the search's polishing moves (no copy-number event moves with the segment step on)
    cands = srch._polish_moves(t, u)
    assert {c[2] for c in cands} <= {"clone", "event"}
    assert all(c[3][1][0] != "s" for c in cands if c[2] == "event")
    want = {t2.key() for d, t2, *_ in mv.clone_moves(t, u) if srch._ok(t2) and t2.key() != t.key()}
    assert {c[0].key() for c in cands if c[2] == "clone"} == want  # a swap may give the tree of a respawn (deduped)
    for c in cands:
        if c[2] == "clone":
            assert _events(c[0]) == _events(t)


def test_polish_of_a_recurrent_tree_keeps_the_budget():
    bulk = _hand_bulk()
    S = bulk.num_segments
    for t in _recurrent_hand_trees():
        E = t.num_events()
        srch = _search(bulk, budget=E, segment_states="called+normal", m=30)
        u = np.full((bulk.num_samples, t.k), 1.0 / t.k)
        r = srch._map([(t, u)])[0]
        if not np.isfinite(r[0]):
            continue
        t2, u2, loss, lower, done = srch.polish(t, r[2], r[0], r[1], log=False)
        assert t2.valid(S, recurrence=True) and srch._ok(t2)
        assert t2.num_events() <= E and t2.k == t.k
        assert loss <= r[0] + 1e-6


# ------------------------------------------------------------------ growth

def _check_beam(srch, beam, E, S):
    for t, u, loss, lower in beam:
        assert np.isfinite(loss)
        assert t.valid(S, recurrence=True) and srch._ok(t)
        assert t.num_events() <= E
        assert all(t.clusters[v] or t.cn[v] or t.dbl[v] is not None for v in range(1, t.k))


def test_growth_with_recurrence_and_budget_on_an_instance():
    """Growth and polishing (every 2nd step) on l10 with recurrence on and a budget E below the events the search
    would place: every tree of the history and of the final beam is valid with recurrence and has at most E events."""
    bulk, _, _ = _recurrent_instance_trees(1, seed=11)
    from sapling.cn.grow import start_tree
    S = bulk.num_segments
    n0 = start_tree(bulk, "majority").num_events()
    recurrent = 0
    for E in (n0 + 20, n0 + 3, max(1, n0 - 2)):
        srch = _search(bulk, budget=E, segment_states="called+normal", m=30, beam=5)
        beam = srch.grow(7)
        assert len(srch.history) == 6 and beam[0][0].k == 7
        recurrent += sum(t.has_recurrence() for t, *_ in srch.history + beam)
        _check_beam(srch, beam, E, S)
        _check_beam(srch, srch.history, E, S)
        assert srch.stats["budget"]["steps"] > 0
        assert all(len(x["per_tree"]) >= 1 for x in srch.step_log)
        t, u, loss, lower = beam[0]
        t2, u2, l2, lo2, _ = srch.polish(t, u, loss, lower, log=False)
        _check_beam(srch, [(t2, u2, l2, lo2)], E, S)
        assert l2 <= loss + 1e-6
    assert recurrent > 0  # the search went through trees with a recurrent event


def _recurrent_bulk():
    """Four samples, three segments, five SNV clusters, from the tree 0 -> 1 (C0) -> 2 (C1) -> 4 (C3, s1 to (1,0));
    1 -> 3 (C2) -> 5 (C4, s1 to (1,0)): the state (1,0) of segment 1 on two branches. Samples 0, 1 hold the first
    branch, samples 2, 3 the second. SNVs on segments 0 and 2 (state (1,1)) and on segment 1 above the losses."""
    from sapling.cn.data import Bulk
    rng = np.random.default_rng(7)
    parent = [-1, 0, 1, 1, 2, 3]
    U = np.array([[0.1, 0.1, 0.3, 0.0, 0.5, 0.0],
                  [0.2, 0.1, 0.4, 0.0, 0.3, 0.0],
                  [0.1, 0.1, 0.0, 0.3, 0.0, 0.5],
                  [0.2, 0.1, 0.0, 0.4, 0.0, 0.3]])
    below = {0: [1, 2, 3, 4, 5], 1: [2, 4], 2: [3, 5], 3: [4], 4: [5]}  # cluster -> clones that carry it
    P, n_per = 4, 30
    seg, cluster, v, d = [], [], [], []
    for c in range(5):
        for i in range(n_per):
            s = [0, 2, 1][i % 3] if c in (0, 1, 2) else [0, 2][i % 2]
            f = U[:, below[c]].sum(axis=1)
            cn = np.where(np.isin(np.arange(6), [4, 5]), 1, 2) if s == 1 else np.full(6, 2)
            tot = U @ cn
            mut = U[:, below[c]] @ np.ones(len(below[c]))  # one mutated copy in every clone that carries it
            vaf = mut / tot
            dd = rng.integers(80, 120, size=P)
            seg.append(s)
            cluster.append(c)
            d.append(dd)
            v.append(rng.binomial(dd, vaf))
    loss10 = U[:, 4] + U[:, 5]
    mu = [[{(1, 1): 1.0}, {(1, 1): float(1 - loss10[p]), (1, 0): float(loss10[p])}, {(1, 1): 1.0}] for p in range(P)]
    return Bulk(v=np.array(v), d=np.array(d), seg=np.array(seg), mu=mu, snv_ids=np.arange(len(seg)),
                segment_ids=np.arange(3), cluster=np.array(cluster))


def test_growth_on_hand_bulk_with_a_recurrent_state():
    """A hand bulk whose tree has the state (1,0) of segment 1 on two branches: growth to 6 clones with recurrence on
    and budgets 1, 2 and 4 (beam 10); every kept tree is valid with recurrence and within the budget, and with E >= 2
    the best tree places (1,0) on two edges and reaches the loss of the true tree."""
    bulk = _recurrent_bulk()
    S = bulk.num_segments
    true = Tree([-1, 0, 1, 1, 2, 3], [set(), {0}, {1}, {2}, {3}, {4}], [{}, {}, {}, {}, {1: (1, 0)}, {1: (1, 0)}])
    for E in (1, 2, 4):
        srch = _search(bulk, budget=E, m=30, segment_states="called+normal", beam=10)
        beam = srch.grow(6)
        _check_beam(srch, beam, E, S)
        _check_beam(srch, srch.history, E, S)
        if E >= 2:
            t = beam[0][0]
            assert t.recurrent() and list(t.recurrent()) == [(1, (1, 0))]
            lt = srch._map([(true, np.full((bulk.num_samples, true.k), 1.0 / true.k))])[0][0]
            assert beam[0][2] <= lt + 1e-3


def test_start_tree_above_the_budget_is_brought_to_E():
    bulk, _, _ = _recurrent_instance_trees(1, seed=11)
    from sapling.cn.grow import start_tree
    S = bulk.num_segments
    n0 = start_tree(bulk, "majority").num_events()
    assert n0 >= 3
    E = n0 - 2
    srch = _search(bulk, budget=E, beam=2)
    beam = srch.grow(3)
    assert srch.history[0][0].num_events() <= E
    _check_beam(srch, beam, E, S)


# ------------------------------------------------------------------ candidate counts

def _counts(srch, t, u):
    srch._last_items = None
    ext = srch._extensions(t, u)
    return len(ext), srch._last_items


def test_growth_candidates_per_tree_are_of_the_same_order_with_recurrence(capsys):
    """The growth extensions of one beam tree (all copy-number extensions kept, prescreen_keep -1, no cluster
    pre-screen) with recurrence on are within a small factor of those with it off on the same tree: on trees without
    a recurrent event, and on trees with one (against the same tree with the copied event removed)."""
    bulk, rec_trees, u0 = _recurrent_instance_trees(10, seed=11)
    from test_cn_doubling import _instance_trees
    _, base_trees, _ = _instance_trees(10, seed=11)
    on = _search(bulk, "on", prescreen_keep=-1, prescreen_clusters="off")
    off = _search(bulk, "off", prescreen_keep=-1, prescreen_clusters="off")
    S = bulk.num_segments
    ratios = []
    for t, u in zip(rec_trees, u0):
        # the instance tree it came from: the copied (second) instance removed
        base = next(b for b in base_trees if b.parent == t.parent and b.clusters == t.clusters and b.dbl == t.dbl)
        assert base.valid(S) and not base.has_recurrence()
        n_off, i_off = _counts(off, base, u)
        n_on_base, i_on_base = _counts(on, base, u)
        n_on, i_on = _counts(on, t, u)
        assert i_on_base == i_off  # the same pre-screen items on a tree without recurrence
        assert i_on <= i_off + 1   # one more (key, clone) at most: the copied event
        ratios.append((n_on_base / n_off, n_on / n_off, i_on / i_off))
    worst = max(max(r) for r in ratios)
    with capsys.disabled():
        print(f"\n  growth candidates per tree, recurrence on / off: (same tree, recurrent tree, pre-screen items) "
              f"{[tuple(round(x, 3) for x in r) for r in ratios]}; largest {worst:.3f}")
    assert worst <= 1.5
