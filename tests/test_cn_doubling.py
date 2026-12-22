"""Whole-genome doubling in Sapling-CN (sapling.cn.tree, sapling.cn.moves, sapling.cn.grow, cpp/core.cpp), and the
trunk seeding of the search start (grow.start_tree).

    PYTHONPATH=<fastppm-cn>/build-ws/src:. python -m pytest tests/test_cn_doubling.py

The tests that score trees need the fastppm module, the built core and the instance in SAPLING_CN_INSTANCE (default
../instances/l10s45; the regression test uses ../instances/l10s41); they are skipped without them.
"""
import math
import os
import random

import numpy as np
import pytest

from sapling.cn import moves as mv
from sapling.cn.tree import Tree, _hit, p_lost, snv_option_table, transition, tree_events
from test_cn_prior import INSTANCE, _random_tree

S2 = 2  # segments of the hand-built trees


def _t(parent, clusters, cn, dbl):
    return Tree(parent, clusters, cn, dbl)


# ------------------------------------------------------------------ states and validity

def test_doubling_below_a_loss():
    # 0 -> 1 (C0, s0 to (1,0)) -> 2 (doubling) -> 3 (C1)
    t = _t([-1, 0, 1, 2], [set(), {0}, set(), {1}], [{}, {0: (1, 0)}, {}, {}], [None, None, 0, None])
    st = t.states(S2)
    assert st[0] == [(1, 1), (1, 0), (2, 0), (2, 0)]
    assert st[1] == [(1, 1), (1, 1), (2, 2), (2, 2)]
    assert t.valid(S2)
    assert t.region() == [None, None, 0, 0]
    assert t.changes(2, 0, S2) and t.changes(2, 1, S2) and not t.changes(3, 0, S2)
    assert t.events_at(2) == {("d", 0)}


def test_two_doublings_on_separate_branches():
    t = _t([-1, 0, 1, 1], [set(), {0}, {1}, {2}], [{}, {}, {}, {}], [None, None, 0, 1])
    assert t.valid(S2)
    assert t.states(S2)[0] == [(1, 1), (1, 1), (2, 2), (2, 2)]


def test_second_doubling_on_one_path_is_invalid():
    t = _t([-1, 0, 1, 2], [set(), {0}, set(), {1}], [{}, {}, {}, {}], [None, 0, 1, None])
    assert not t.valid(S2)
    t = _t([-1, 0, 1, 2], [set(), {0}, {1}, {2}], [{}, {}, {}, {}], [None, 0, None, 1])  # with a clone in between
    assert not t.valid(S2)
    t = _t([-1, 0, 1, 1], [set(), {0}, {1}, {2}], [{}, {}, {}, {}], [None, None, 0, 0])  # the same id twice
    assert not t.valid(S2)


def test_copy_number_event_on_a_doubling_edge_is_invalid():
    t = _t([-1, 0, 1], [set(), {0}, {1}], [{}, {}, {0: (1, 0)}], [None, None, 0])
    assert not t.valid(S2)
    base = _t([-1, 0, 1], [set(), {0}, {1}], [{}, {}, {}], [None, None, 0])
    assert not base.has_slot(2, ("s", 0, (1, 0)))
    assert base.place(("s", 0, (1, 0)), 2) is None
    ev = _t([-1, 0, 1], [set(), {0}, {1}], [{}, {}, {0: (1, 0)}], [None, None, None])
    assert not ev.has_slot(2, ("d", 0))
    assert ev.has_slot(2, ("c", 3)) and base.has_slot(2, ("c", 3))  # clusters are allowed on a doubling edge


def test_event_once_above_and_once_below_a_doubling():
    # trunk (1,1) -> (1,0), and below the doubling (2,0) -> (1,0)
    t = _t([-1, 0, 1, 2], [set(), {0}, set(), {1}], [{}, {0: (1, 0)}, {}, {0: (1, 0)}], [None, None, 0, None])
    assert t.valid(S2)
    assert t.states(S2)[0] == [(1, 1), (1, 0), (2, 0), (1, 0)]
    node = t.node_of()
    assert node[("s", 0, (1, 0))] == 1 and node[("s", 0, (1, 0), 0)] == 3


def test_event_twice_below_one_doubling_is_invalid():
    t = _t([-1, 0, 1, 2, 2], [set(), {0}, set(), {1}, {2}], [{}, {}, {}, {0: (1, 0)}, {0: (1, 0)}],
           [None, None, 0, None, None])
    assert not t.valid(S2)
    # once below each of two doublings is valid
    t = _t([-1, 0, 1, 1, 2, 3], [set(), {0}, set(), set(), {1}, {2}], [{}, {}, {}, {}, {0: (1, 0)}, {0: (1, 0)}],
           [None, None, 0, 1, None, None])
    assert t.valid(S2)


def test_lost_allele_stays_lost_across_a_doubling():
    t = _t([-1, 0, 1, 2], [set(), {0}, set(), {1}], [{}, {0: (1, 0)}, {}, {0: (2, 1)}], [None, None, 0, None])
    assert t.states(S2)[0][2] == (2, 0)
    assert not t.valid(S2)
    t = _t([-1, 0, 1], [set(), {0}, set()], [{}, {0: (0, 0)}, {}], [None, None, 0])
    assert t.states(S2)[0][2] == (0, 0) and not t.changes(2, 0, S2)  # (0, 0) has no change


def test_key_ignores_doubling_ids():
    a = _t([-1, 0, 1, 1], [set(), {0}, {1}, {2}], [{}, {}, {}, {0: (1, 0)}], [None, None, 0, 1])
    b = _t([-1, 0, 1, 1], [set(), {0}, {1}, {2}], [{}, {}, {}, {0: (1, 0)}], [None, None, 1, 0])
    c = _t([-1, 0, 1, 1], [set(), {0}, {2}, {1}], [{}, {}, {0: (1, 0)}, {}], [None, None, 0, 1])  # renumbered clones
    d = _t([-1, 0, 1, 1], [set(), {0}, {1}, {2}], [{}, {}, {}, {0: (1, 0)}], [None, None, 0, None])
    assert a.key() == b.key() == c.key()
    assert a.key() != d.key()
    plain = _t([-1, 0, 1], [set(), {0}, {1}], [{}, {}, {}], None)
    assert isinstance(plain.key(), frozenset)  # without doublings, the key of before


# ------------------------------------------------------------------ options and prior

def _table(parent, states, w, event, doubled):
    ch = [[] for _ in parent]
    for v in range(1, len(parent)):
        ch[parent[v]].append(v)
    table, trunc = snv_option_table(states, ch, parent, w, event, doubled=doubled)
    assert not trunc
    return table


def _sums(parent, states, w, event, doubled):
    """P(. | after) sums to 1 and P(. | before) to 1 - P(lost | before) over the options."""
    table = _table(parent, states, w, event, doubled)
    assert sum(e[3] for e in table.values()) == pytest.approx(1.0, abs=1e-14)
    if event:
        lost = p_lost(states, parent, w, event, doubled)
        assert sum(e[2] for e in table.values()) + lost == pytest.approx(1.0, abs=1e-14)
    return table


def test_transition_across_a_doubling_is_exact():
    for n in range(0, 4):
        for k in range(0, n + 1):
            assert transition(n, 2 * n, k, 2 * k, True) == 1.0
            assert sum(transition(n, 2 * n, k, k2, True) for k2 in range(0, 2 * n + 1)) == 1.0
    # a focal gain a -> 2a is the Polya urn, not exact
    assert transition(2, 4, 1, 2, False) == pytest.approx(1 / 3)


@pytest.mark.parametrize("event_above", [False, True])
def test_snv_above_a_doubling_doubles_its_count(event_above):
    # 0 -> 1 (cluster; (1,1), or (1,1) -> (2,1)) -> 2 (doubling) -> 3 (a gain below the doubling)
    s1 = (2, 1) if event_above else (1, 1)
    states = [(1, 1), s1, (2 * s1[0], 2 * s1[1]), (2 * s1[0] + 1, 2 * s1[1])]
    parent, doubled = [-1, 0, 1, 2], [False, False, True, False]
    table = _sums(parent, states, 1, event_above, doubled)
    assert table
    for vec in table:
        assert vec[2] == 2 * vec[1]
    if event_above:  # both SNV birth positions on the edge into 1 are present
        assert any(e[0] for e in table.values()) and any(e[1] for e in table.values())


def test_snv_on_a_doubling_edge():
    # parent of w in (2,1); w doubles it to (4,2); x below w loses one copy of b: (4,1)
    parent, doubled = [-1, 0, 1, 2], [False, False, True, False]
    states = [(1, 1), (2, 1), (4, 2), (4, 1)]
    table = _sums(parent, states, 2, True, doubled)
    got = {v[2:]: (e[2], e[3]) for v, e in table.items()}
    # before (born in (2,1), m(w) = 2): hit a w.p. 2/3 -> (2, 2); hit b w.p. 1/3 -> 2 of 2 copies of b, x keeps 1 -> (2, 1)
    # after (m(w) = 1, in (4,2)): hit a w.p. 4/6 -> (1, 1); hit b w.p. 2/6 -> x keeps it w.p. 1/2: (1, 1) or (1, 0)
    assert set(got) == {(2, 2), (2, 1), (1, 1), (1, 0)}
    assert got[(2, 2)] == (pytest.approx(2 / 3), 0.0)
    assert got[(2, 1)] == (pytest.approx(1 / 3), 0.0)
    assert got[(1, 1)] == (0.0, pytest.approx(2 / 3 + 1 / 6))
    assert got[(1, 0)] == (0.0, pytest.approx(1 / 6))
    assert p_lost(states, parent, 2, True, doubled) == 0.0
    # the hit probabilities: before uses the parent's state, after the state of w (equal ratios here)
    assert _hit(states[1], 0) == _hit(states[2], 0) == pytest.approx(2 / 3)


@pytest.mark.parametrize("below", [None, (2, 1), (3, 2), (0, 2)])
def test_prior_sums_with_a_doubling(below):
    """Priors over one SNV's support sum to 1 with a doubling, without and with a later gain or loss below it, for
    an SNV on the doubling edge and for one on the edge above it."""
    base = [(1, 1), (1, 1), (2, 2)]
    parent, doubled = [-1, 0, 1], [False, False, True]
    if below is not None:
        base.append(below)
        parent, doubled = parent + [2], doubled + [False]
    _sums(parent, base, 2, True, doubled)      # on the doubling edge
    _sums(parent, base, 1, False, doubled)     # on the edge above it (no change there)
    gained = [(1, 1), (2, 1), (4, 2)] + ([below] if below is not None else [])
    _sums(parent, gained, 1, True, doubled)    # an SNV on an edge with a copy-number event above the doubling


# ------------------------------------------------------------------ moves and growth

def test_moves_with_doublings_apply_by_descriptor():
    """Every clone and event move of a tree with a doubling is reproduced by mv.apply from its descriptor, and its
    tree is valid; the moves include moving and dropping the doubling and adding one."""
    t = _t([-1, 0, 1, 2, 1], [set(), {0}, {1}, {2}, {3}], [{}, {0: (1, 0)}, {}, {1: (2, 1)}, {}], [None, None, 0, None, None])
    assert t.valid(S2)
    u = np.full((1, t.k), 1.0 / t.k)
    events = [("c", c) for c in range(4)] + [("s", 0, (1, 0)), ("s", 1, (2, 1)), ("s", 0, (2, 0))]
    ev = tree_events(t, events)
    assert ("d", 0) in ev and ("d", 1) in ev and ("s", 1, (2, 1), 0) in ev
    descs = []
    for d, t2, u2, _ in mv.clone_moves(t, u) + mv.event_moves(t, u, ev, S2):
        if not t2.valid(S2):
            continue
        t3, _ = mv.apply(t, u, d, S2)
        assert t3.key() == t2.key(), d
        descs.append(d)
    kinds = {(d[1][0], d[2][0]) for d in descs if d[0] == "event" and d[1][0] == "d"}
    assert ("d", "drop") in kinds and ("d", "on") in kinds
    assert any(d[0] == "event" and d[1] == ("d", 1) and d[2][0] == "on" for d in descs)  # a second doubling elsewhere
    # an event below doubling 0 added back only inside its region: s0 (1,0) below the doubling
    added = [d for d in descs if d[0] == "event" and d[1] == ("s", 0, (1, 0), 0)]
    assert added and all(d[2][0] != "drop" for d in added)
    # a clone that carries only the doubling: the doubling moves to a new leaf or splits an edge
    t = _t([-1, 0, 1, 2], [set(), {0}, set(), {1}], [{}, {0: (1, 0)}, {}, {}], [None, None, 0, None])
    u = np.full((1, t.k), 1.0 / t.k)
    kinds = {d[2][0] for d, t2, *_ in mv.event_moves(t, u, tree_events(t, events), S2) if d[1] == ("d", 0) and t2.valid(S2)}
    assert {"leaf", "split"} <= kinds


def test_growth_adds_a_doubling_clone():
    from sapling.cn.data import Bulk
    from sapling.cn.grow import Search
    pytest.importorskip("sapling.cn._core")
    n = 4
    bulk = Bulk(v=np.array([[10], [20], [5], [8]]), d=np.array([[50], [50], [50], [50]]), seg=np.array([0, 0, 1, 1]),
                mu=[[{(1, 1): 0.5, (2, 2): 0.5}, {(1, 1): 1.0}]], snv_ids=np.arange(n), segment_ids=np.array([0, 1]),
                cluster=np.array([0, 0, 1, 1]))
    srch = Search(bulk, beam=2, workers=1, trunk="normal", log=None)
    t = Tree.trunk(2)
    cands = srch._new_clone_candidates(t, np.array([[0.2, 0.8]]))
    dbl = [x for x, _ in cands if x.has_doubling]
    assert len(dbl) == 3  # a leaf under 0, a leaf under 1, splitting the edge into 1
    assert all(x.valid(2) and x.k == 3 for x in dbl)
    off = Search(bulk, beam=2, workers=1, trunk="normal", doubling="off", log=None)
    assert not any(x.has_doubling for x, _ in off._new_clone_candidates(t, np.array([[0.2, 0.8]])))


# ------------------------------------------------------------------ scoring: Python vs C++, state rows, regression

def _with_doublings(bulk, t, rng):
    """t with one or two doublings inserted by splitting random edges (and, when it stays valid, a copy-number
    event of the tree placed once more below a doubling); None if none is valid."""
    S = bulk.num_segments
    for _ in range(50):
        x = t
        for j in range(rng.choice([1, 1, 2])):
            v = rng.randrange(1, x.k)
            y, _ = x.expand_at(("d", j), np.zeros(x.k), ("split", x.parent[v], v))
            if y is None or not y.valid(S):
                break
            x = y
        if not x.has_doubling:
            continue
        evs = [(s, b) for v in range(1, x.k) for s, b in x.cn[v].items() if x.region()[v] is None]
        below = [v for v in range(1, x.k) if x.region()[v] is not None and x.dbl[v] is None]
        if evs and below and rng.random() < 0.7:
            s, b = rng.choice(evs)
            v = rng.choice(below)
            y = x.place(("s", s, b), v)
            if y is not None and y.valid(S) and y.states(S)[s][y.parent[v]] != b:
                x = y
        return x
    return None


def _instance_trees(n_trees, seed):
    pytest.importorskip("fastppm")
    if not os.path.isdir(INSTANCE):
        pytest.skip(f"no instance at {INSTANCE}")
    from sapling.cn.data import load_bulk
    bulk = load_bulk(INSTANCE)
    rng, nr = random.Random(seed), np.random.default_rng(seed)
    trees = []
    while len(trees) < n_trees:
        t = _random_tree(bulk, rng, rng.randrange(4, 10))
        if len(trees) % 2:
            t = _with_doublings(bulk, t, rng)
            if t is None:
                continue
        trees.append(t)
    u0 = [nr.dirichlet(np.ones(t.k), size=bulk.num_samples) for t in trees]
    return bulk, trees, u0


@pytest.mark.parametrize("prior,merge", [("copy", False), ("none", False), ("copy", True)])
def test_python_cpp_agree_with_doublings(prior, merge):
    from sapling.cn.grow import _encode, make_scorer, score
    bulk, trees, u0 = _instance_trees(16, seed=5)
    assert sum(t.has_doubling for t in trees) == 8
    scorer = make_scorer(bulk, threads=2, prior=prior, merge_rows=merge)
    loss, lower, us, Ms = scorer.score([_encode(t) for t in trees], u0, 3, 100000, True)
    finite_dbl = 0
    for j, t in enumerate(trees):
        r = score(bulk, t, u0[j], prior=prior, merge_rows=merge)
        if not np.isfinite(r["loss"]):
            assert not np.isfinite(loss[j])
            continue
        finite_dbl += t.has_doubling
        assert np.array_equal(r["M"], Ms[j]), j
        assert r["loss"] == loss[j], (j, r["loss"], loss[j])
        assert r["lower"] == lower[j], (j, r["lower"], lower[j])
    assert finite_dbl >= 4


def test_state_rows_cover_uncalled_states():
    """L_s runs over the called states and every state the tree gives s (mu = 0 for an uncalled one): the loss of a
    solve equals the SNV loss plus sum_s w_s sum_B (g_{s,B} - mu_{s,B})^2 over both, at the returned usages."""
    from sapling.cn.grow import score
    bulk, trees, u0 = _instance_trees(6, seed=9)
    S = bulk.num_segments
    checked = 0
    for j, t in enumerate(trees):
        if not t.has_doubling:
            continue
        r = score(bulk, t, u0[j], prior="none")
        if not np.isfinite(r["loss"]):
            continue
        st, M, u = t.states(S), r["M"], r["u"]
        uncalled = sum(1 for s in range(S) for b in set(st[s]) if b not in bulk.mu[0][s])
        assert uncalled > 0
        tot = 0.0
        for p in range(bulk.num_samples):
            q = np.clip((M @ u[p]) / bulk.chat[p, bulk.seg], 1e-12, 1 - 1e-12)
            tot -= float(np.sum(bulk.v[:, p] * np.log(q) + (bulk.d[:, p] - bulk.v[:, p]) * np.log1p(-q)))
            for s in range(S):
                for b in set(st[s]) | set(bulk.mu[p][s]):
                    g = sum(u[p][v] for v in range(t.k) if st[s][v] == b)
                    tot += bulk.weight[p, s] * (g - bulk.mu[p][s].get(b, 0.0)) ** 2
        assert tot == pytest.approx(r["loss"], rel=1e-6), j
        checked += 1
    assert checked >= 1


REGRESSION = os.path.join(os.path.dirname(INSTANCE), "l10s41")


def test_no_doubling_scores_as_before():
    """The true tree of l10s41 (no doubling) from its true usages scores exactly as before the doubling code (losses
    of the core before the change, 2026-12-08)."""
    pytest.importorskip("fastppm")
    if not os.path.isdir(REGRESSION):
        pytest.skip(f"no instance at {REGRESSION}")
    from sapling.cn.data import load_bulk, load_truth
    from sapling.cn.grow import _encode, make_scorer, resolve_error_rate, score, true_tree
    bulk = load_bulk(REGRESSION)
    truth = load_truth(REGRESSION, bulk)
    nu = resolve_error_rate("auto", REGRESSION)
    t = true_tree(bulk, truth)
    u0 = np.asarray(truth["u"], dtype=float)
    for prior, ref in (("copy", 254024.91786566924), ("none", 253627.55086452485)):
        loss = make_scorer(bulk, threads=2, prior=prior, error_rate=nu).score([_encode(t)], [u0], 3, 100000)[0][0]
        assert loss == ref, (prior, loss)
        assert score(bulk, t, u0, prior=prior, error_rate=nu)["loss"] == ref


# ------------------------------------------------------------------ trunk seeding

def test_majority_trunk():
    from sapling.cn.data import Bulk
    from sapling.cn.grow import majority_states, start_tree
    mu = [[{(1, 1): 0.3, (2, 1): 0.7}, {(1, 1): 0.6, (1, 0): 0.4}, {(1, 0): 0.5, (2, 0): 0.5}, {(1, 1): 0.5, (0, 1): 0.5}],
          [{(1, 1): 0.4, (2, 1): 0.6}, {(1, 1): 0.6, (1, 0): 0.4}, {(1, 0): 0.5, (2, 0): 0.5}, {(1, 1): 0.5, (0, 1): 0.5}]]
    n = 4
    bulk = Bulk(v=np.ones((n, 2), int), d=np.full((n, 2), 10), seg=np.arange(n), mu=mu, snv_ids=np.arange(n),
                segment_ids=np.arange(4), cluster=np.array([0, 1, 1, 0]))
    # votes (each sample's dominant state): s0: (2,1) twice; s1: (1,1) twice, no event; s2: each sample ties
    # (1,0)/(2,0) -> (1,0) (smaller a + b); s3: each ties (1,1)/(0,1) -> (0,1) (a + b 1 < 2), an event
    assert majority_states(bulk) == {0: (2, 1), 2: (1, 0), 3: (0, 1)}
    t = start_tree(bulk, "majority")
    assert t.k == 2 and t.clusters[1] == {0, 1} and t.cn[1] == {0: (2, 1), 2: (1, 0), 3: (0, 1)}
    assert t.valid(4) and t.cn[0] == {}
    assert start_tree(bulk, "normal").cn[1] == {}
    # one vote per sample, not mean fractions: three samples at (1,0) 0.6 against two at (4,0) 1.0 -> (1,0)
    mu3 = [[{(1, 0): 0.6, (2, 0): 0.4}]] * 3 + [[{(4, 0): 1.0}]] * 2
    b3 = Bulk(v=np.ones((1, 5), int), d=np.full((1, 5), 10), seg=np.arange(1), mu=mu3, snv_ids=np.arange(1),
              segment_ids=np.arange(1), cluster=np.array([0]))
    assert majority_states(b3) == {0: (1, 0)}
    # every trunk event can be dropped by a polishing move while the trunk carries clusters
    from sapling.cn.grow import all_events
    u = np.array([[0.2, 0.8], [0.2, 0.8]])
    drops = {d[1] for d, *_ in mv.event_moves(t, u, all_events(bulk), 4) if d[0] == "event" and d[2] == ("drop",)}
    assert drops == {("s", 0, (2, 1)), ("s", 2, (1, 0)), ("s", 3, (0, 1))}


def test_event_without_change_below_a_doubling_is_invalid():
    # trunk (1,1) -> (1,0), doubled to (2,0); an event (2,0) right below the doubling would not change the state
    t = _t([-1, 0, 1, 2], [set(), {0}, set(), {1}], [{}, {0: (1, 0)}, {}, {0: (2, 0)}], [None, None, 0, None])
    assert not t.valid(S2)
