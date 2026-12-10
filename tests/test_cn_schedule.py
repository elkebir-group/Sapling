"""The budget schedule (Search(budget_schedule="linear")) and copy-number events on a doubling edge
(Search(doubling_events="on"), Tree.dev, Scorer.set_doubling_events): validity, the three SNV birth positions, C++
against the Python reference, the segment losses, the budget pass on doubling edges, and growth under E_k.

    PYTHONPATH=<fastppm-cn>/build-ws/src:. python -m pytest tests/test_cn_schedule.py
"""
import random

import numpy as np
import pytest

from sapling.cn.tree import Tree, is_dev, snv_option_priors
from test_cn_budget import _recurrent_instance_trees
from test_cn_budget_search import _search
from test_cn_doubling import _instance_trees
from test_cn_segment import _scorer

S2 = 2


def _dt(parent, clusters, cn, dbl, dev=True):
    return Tree(parent, clusters, cn, dbl, dev)


# ------------------------------------------------------------------ validity

def test_event_on_a_doubling_edge_validity():
    # 0 -> 1 (C0) -> 2 (doubling, s0 to (3, 1)): (1,1) -> (2,2) -> (3,1)
    t = _dt([-1, 0, 1, 2], [set(), {0}, {1}, {2}], [{}, {}, {0: (3, 1)}, {}], [None, None, 0, None])
    assert t.valid(S2) and t.valid(S2, recurrence=True)
    assert t.states(S2)[0] == [(1, 1), (1, 1), (3, 1), (3, 1)]
    assert t.states(S2)[1] == [(1, 1), (1, 1), (2, 2), (2, 2)]
    assert t.base_state(2, 0, S2) == (2, 2)
    # the same tree without dev (doubling_events off) is invalid, as before
    assert not _dt(t.parent, t.clusters, t.cn, t.dbl, dev=False).valid(S2)
    # an event equal to the doubled state does not change it: invalid
    assert not _dt([-1, 0, 1], [set(), {0}, {1}], [{}, {}, {0: (2, 2)}], [None, None, 0]).valid(S2)
    # an event back to the parent's state (1, 1) changes the doubled state (2, 2): valid
    assert _dt([-1, 0, 1], [set(), {0}, {1}], [{}, {}, {0: (1, 1)}], [None, None, 0]).valid(S2)
    # parent (1, 0) doubles to (2, 0): (1, 0) is valid, (2, 1) regains the lost allele
    ok = _dt([-1, 0, 1], [set(), {0}, {1}], [{}, {0: (1, 0)}, {0: (1, 0)}], [None, None, 0])
    assert ok.valid(S2) and ok.states(S2)[0] == [(1, 1), (1, 0), (1, 0)]
    assert not _dt([-1, 0, 1], [set(), {0}, {1}], [{}, {0: (1, 0)}, {0: (2, 1)}], [None, None, 0]).valid(S2)
    # at most one doubling per root path stays
    assert not _dt([-1, 0, 1, 2], [set(), {0}, {1}, {2}], [{}, {}, {0: (3, 1)}, {1: (3, 3)}], [None, 0, 1, None]).valid(S2)


def test_slots_follow_doubling_events():
    base = _dt([-1, 0, 1], [set(), {0}, {1}], [{}, {}, {}], [None, None, 0])
    ev = _dt([-1, 0, 1], [set(), {0}, {1}], [{}, {}, {0: (1, 0)}], [None, None, None])
    assert base.has_slot(2, ("s", 0, (1, 0))) and ev.has_slot(2, ("d", 0))
    t = base.place(("s", 0, (3, 1)), 2)
    assert t is not None and t.dev and t.valid(S2)
    off_b = _dt(base.parent, base.clusters, base.cn, base.dbl, dev=False)
    off_e = _dt(ev.parent, ev.clusters, ev.cn, ev.dbl, dev=False)
    assert not off_b.has_slot(2, ("s", 0, (1, 0))) and not off_e.has_slot(2, ("d", 0))
    # dev is kept by copies, expansions and removals
    x, _ = base.expand_at(("c", 3), np.zeros(3), ("leaf", 2))
    assert x.dev and base.copy().dev and base.remove(("c", 1), np.ones(3))[0].dev


# ------------------------------------------------------------------ the three SNV birth positions

def test_three_birth_positions_on_a_doubling_edge_with_an_event():
    # 0 -> 1 -> 2 (doubling, s to (3, 1)) -> 3; an SNV on the edge into 2
    parent, ch = [-1, 0, 1, 2], [[1], [2], [3], []]
    st = [(1, 1), (1, 1), (3, 1), (3, 1)]
    dbl = [False, False, True, False]
    assert is_dev(st, parent, 2, dbl)
    O, kinds, P, trunc = snv_option_priors(st, ch, parent, 2, True, doubled=dbl)
    assert kinds.shape == (3, 3) and P.shape == (3, 3) and not trunc
    rows = {tuple(o): (tuple(k), tuple(p)) for o, k, p in zip(O.tolist(), kinds.tolist(), P.tolist())}
    # m(w) = 3 only before the doubling (2 copies of allele a, then a gains one), 2 only between (1 of 2 copies of a,
    # then +1 with probability 1/2), 1 from all three
    assert rows[(0, 0, 3, 3)][0] == (True, False, False)
    assert rows[(0, 0, 2, 2)][0] == (False, True, False)
    assert rows[(0, 0, 1, 1)][0] == (True, True, True)
    pb, pm, pa = (sum(r[1][j] for r in rows.values()) for j in range(3))
    from sapling.cn.tree import p_lost_dev
    lb, lm = p_lost_dev(st, parent, 2)
    assert pb == pytest.approx(1 - lb) and pm == pytest.approx(1 - lm) and pa == pytest.approx(1.0)
    assert rows[(0, 0, 3, 3)][1][0] == pytest.approx(0.5)            # hit a (1/2), both copies kept
    assert rows[(0, 0, 2, 2)][1][1] == pytest.approx(0.5 * 0.5)      # hit a (1/2), the gain copies it (1/2)
    assert lm == pytest.approx(0.5 * 0.5) and lb == 0.0             # b: 2 -> 1 keeps the mutated copy w.p. 1/2
    # a pure doubling keeps two positions
    st2 = [(1, 1), (1, 1), (2, 2), (2, 2)]
    assert not is_dev(st2, parent, 2, dbl)
    assert snv_option_priors(st2, ch, parent, 2, True, doubled=dbl)[2].shape[1] == 2


def _dev_bulk():
    """Four samples, two segments, three SNV clusters, from the tree 0 -> 1 (C0) -> 2 (doubling and s0 to (3, 1), C1)
    -> 3 (C2). The SNVs of C1 on s0 are drawn from each of the three SNV birth positions (m(2) = 3: before the
    doubling; 2: between it and the event; 1: after), those on s1 from the two positions of the doubling."""
    from sapling.cn.data import Bulk
    rng = np.random.default_rng(11)
    U = np.array([[0.1, 0.2, 0.4, 0.3], [0.2, 0.1, 0.3, 0.4], [0.1, 0.3, 0.2, 0.4], [0.3, 0.1, 0.5, 0.1]])
    cn = {0: np.array([2, 2, 4, 4]), 1: np.array([2, 2, 4, 4])}
    plan = ([(0, 0, (0, 1, 3, 3))] * 8 + [(0, 0, (0, 1, 1, 1))] * 8 + [(0, 1, (0, 1, 2, 2))] * 12
            + [(1, 0, (0, 0, 3, 3))] * 12 + [(1, 0, (0, 0, 2, 2))] * 12 + [(1, 0, (0, 0, 1, 1))] * 12
            + [(1, 1, (0, 0, 2, 2))] * 10 + [(1, 1, (0, 0, 1, 1))] * 10
            + [(2, 0, (0, 0, 0, 1))] * 10 + [(2, 1, (0, 0, 0, 1))] * 10)
    seg, cluster, v, d = [], [], [], []
    for c, s, m in plan:
        vaf = (U @ np.array(m)) / (U @ cn[s])
        dd = rng.integers(150, 250, size=4)
        seg.append(s)
        cluster.append(c)
        d.append(dd)
        v.append(rng.binomial(dd, vaf))
    f = U[:, 2] + U[:, 3]
    mu = [[{(1, 1): float(1 - f[p]), (3, 1): float(f[p])}, {(1, 1): float(1 - f[p]), (2, 2): float(f[p])}]
          for p in range(4)]
    bulk = Bulk(v=np.array(v), d=np.array(d), seg=np.array(seg), mu=mu, snv_ids=np.arange(len(seg)),
                segment_ids=np.arange(2), cluster=np.array(cluster))
    true = _dt([-1, 0, 1, 2], [set(), {0}, {1}, {2}], [{}, {}, {0: (3, 1)}, {}], [None, None, 0, None])
    return bulk, true, U


def _dev_instance_trees(n, seed):
    """l10 trees with a doubling and a copy-number event placed on the doubling edge where valid (dev), and an SNV
    cluster on the doubling edge."""
    bulk, trees, u0 = _instance_trees(3 * n, seed=seed)
    S = bulk.num_segments
    rng = random.Random(seed)
    out, uo = [], []
    for t, u in zip(trees, u0):
        if not t.has_doubling:
            continue
        x = t.copy()
        x.dev = True
        w = next(v for v in range(1, x.k) if x.dbl[v] is not None)
        segs = list(range(S))
        rng.shuffle(segs)
        for s in segs[:3]:
            a, b = x.states(S)[s][x.parent[w]]
            for st in [(2 * a + 1, 2 * b), (max(0, 2 * a - 1), 2 * b), (a, b)]:
                y = x.copy()
                y.cn[w][s] = st
                y._states = None
                if y.valid(S) and is_dev(y.states(S)[s], y.parent, w, y.doubled()):
                    x = y
                    break
        if not x.clusters[w]:  # an SNV cluster on the doubling edge (moved from a clone that keeps another)
            v = next((v for v in range(1, x.k) if v != w and len(x.clusters[v]) >= 2), None)
            if v is not None:
                c = min(x.clusters[v])
                x.clusters[v].discard(c)
                x.clusters[w].add(c)
        if any(x.cn[v] for v in range(1, x.k) if x.dbl[v] is not None):
            out.append(x)
            uo.append(u)
        if len(out) == n:
            break
    return bulk, out, uo


@pytest.mark.parametrize("nu,prior", [(0.0, "copy"), (0.01, "copy"), (0.0, "none")])
def test_cpp_equals_python_with_events_on_doubling_edges(nu, prior):
    """C++ score = Python grow.score on trees with an event on a doubling edge (hand bulk with SNVs born at each of the
    three positions; l10 trees), and the segment losses at the score's u, M and omega sum to its loss (1e-6)."""
    from sapling.cn.grow import _encode, score
    bulk, true, U = _dev_bulk()
    ib, its, iu = _dev_instance_trees(5, seed=3)
    assert len(its) >= 3
    checked = three = 0
    for b, trees, us in [(bulk, [true], [U]), (ib, its, iu)]:
        sc = _scorer(b, nu, prior)
        sc.set_doubling_events(True)
        for t, u in zip(trees, us):
            r = score(b, t, u, prior=prior, merge_rows=True, error_rate=nu)
            L, lb, uu, Ms = sc.score([_encode(t)], [u], 3, 100000, True)
            if not np.isfinite(r["loss"]):
                assert not np.isfinite(L[0])
                continue
            assert np.array_equal(r["M"], Ms[0])
            assert L[0] == pytest.approx(r["loss"], rel=1e-9)
            om = None
            if r["omega"] is not None:
                om = {k: (w if len(w) == 3 else w[0]) for k, w in r["omega"].items()}
                three += sum(len(w) == 3 for w in r["omega"].values())
            Ls = sc.segment_losses(_encode(t), r["u"], 3, np.asarray(r["M"], dtype=np.int32), om)
            assert Ls.sum() == pytest.approx(r["loss"], rel=1e-6)
            Lc = sc.cluster_losses(_encode(t), r["u"], 3, np.asarray(r["M"], dtype=np.int32), om)
            assert Lc.sum() + sc.frac_losses(_encode(t), r["u"]).sum() == pytest.approx(r["loss"], rel=1e-6)
            checked += 1
    assert checked >= 4
    if prior == "copy":
        assert three >= 3
    # on the hand bulk, the SNVs of C1 on s0 take m(2) = 3, 2 and 1: each of the three positions is used
    r = score(bulk, true, U, prior=prior, merge_rows=True, error_rate=nu)
    idx = np.flatnonzero((bulk.cluster == 1) & (bulk.seg == 0))
    assert set(r["M"][idx, 2].tolist()) == {1, 2, 3}
    if prior == "copy":
        w = r["omega"][(1, 0)]
        assert len(w) == 3 and sum(w) == pytest.approx(1.0) and min(w) > 0.0
        assert w[0] > 0.1 and w[1] > 0.1  # m(2) = 3 needs "before", m(2) = 2 needs "mid"


# ------------------------------------------------------------------ the budget pass on doubling edges

def _brute_adds(t, s, adds, S, dev_edges):
    ev = {v: t.cn[v][s] for v in range(1, t.k) if s in t.cn[v]}
    out = []
    for b in sorted(set(ev.values()) | set(adds)):
        for w in range(1, t.k):
            if w in ev or (t.dbl[w] is not None and not dev_edges):
                continue
            x = t.copy()
            x.cn[w][s] = b
            x._states = None
            if x.valid(S, recurrence=True) and all(max(a) <= 30 for row in x.states(S) for a in row):
                out.append(x)
    return out


def test_budget_pass_places_events_on_doubling_edges():
    """At fixed u, the best add of the budget pass equals the brute force over every valid (B, w), doubling edges
    included (doubling_events on); off, no event goes on a doubling edge. On the hand bulk without the event, the best
    add is (3, 1) of s0 on the doubling edge."""
    from sapling.cn.grow import Search, _encode, score
    bulk, true, U = _dev_bulk()
    ib, its, iu = _dev_instance_trees(4, seed=3)
    hand = true.copy()
    hand.cn[2] = {}
    cases = [(bulk, [hand], [U]), (ib, [_strip_dev_events(t) for t in its], iu)]
    checked = on_dbl = 0
    for b, trees, us in cases:
        sc = _scorer(b)
        sc.set_recurrence(True)
        adds = Search(b, beam=2, workers=1, merge_rows=True, log=None)._states_for("called+normal")
        S = b.num_segments
        for t, u in zip(trees, us):
            r = score(b, t, u, merge_rows=True)
            if not np.isfinite(r["loss"]):
                continue
            uu = r["u"]
            for dev in (False, True):
                sc.set_doubling_events(dev)
                res = sc.segment_budget_pass(_encode(t), uu, adds, 3, 0, 100000, True, 1, 1, False)
                for s, b0, bn, mv, evs, ad, rm, scr, ev_n in res:
                    if not dev:
                        assert all(t.dbl[v] is None for _, _, e in ad for v, x, y in e)
                    cands = _brute_adds(t, s, adds[s], S, dev)
                    Ls = [sc.segment_losses(_encode(x), uu, 3)[s] for x in cands]
                    fin = [L for L in Ls if np.isfinite(L)]
                    if fin:
                        assert ad and ad[0][0] == pytest.approx(min(fin), rel=1e-12, abs=1e-9)
                        checked += 1
                        if dev:
                            on_dbl += any(t.dbl[v] is not None and (v, x, y) not in evs for v, x, y in ad[0][2])
    sc.set_doubling_events(False)
    assert checked >= 10 and on_dbl >= 1
    # the hand tree: the best add on s0 is (3, 1) on the doubling edge
    sc = _scorer(bulk)
    sc.set_recurrence(True)
    sc.set_doubling_events(True)
    adds = Search(bulk, beam=2, workers=1, merge_rows=True, log=None)._states_for("called+normal")
    r = score(bulk, hand, U, merge_rows=True)
    res = sc.segment_budget_pass(_encode(hand), r["u"], adds, 3, 0, 100000, True, 1, 1, False)
    assert (2, 3, 1) in [tuple(e) for e in res[0][5][0][2]]


def _strip_dev_events(t):
    x = t.copy()
    for v in range(1, x.k):
        if x.dbl[v] is not None:
            x.cn[v] = {}
    return x


# ------------------------------------------------------------------ the budget schedule

def test_budget_at_follows_the_formula():
    bulk, _, _ = _dev_bulk()
    srch = _search(bulk, budget=1500, budget_schedule="linear")
    for kk in range(2, 31):
        assert srch.budget_at(kk, 30, 2, 222) == round(222 + (1500 - 222) * (kk - 2) / 28)
    assert srch.budget_at(2, 30, 2, 222) == 222 and srch.budget_at(30, 30, 2, 222) == 1500
    assert _search(bulk, budget=1500).budget_at(5, 30, 2, 222) == 1500
    with pytest.raises(ValueError):
        _search(bulk, budget=10, budget_schedule="steps")


@pytest.mark.parametrize("dev", ["off", "on"])
def test_growth_under_a_linear_schedule(dev):
    """Growth on l10 to 7 clones with E above the start tree: E_k of every step matches the formula, every tree the
    beam keeps at step k has at most E_k events, the history trees too, and a final polish keeps at most E."""
    bulk, _, _ = _recurrent_instance_trees(1, seed=11)
    from sapling.cn.grow import start_tree
    S = bulk.num_segments
    t0 = start_tree(bulk, "majority")
    k0, E0 = t0.k, t0.num_events()
    E, K = E0 + 12, 7
    srch = _search(bulk, budget=E, budget_schedule="linear", doubling_events=dev, segment_states="called+normal",
                   m=30, beam=4)
    beam = srch.grow(K)
    assert srch._E == E
    want = {kk: round(E0 + (E - E0) * (kk - k0) / (K - k0)) for kk in range(3, K + 1)}
    assert [x["E"] for x in srch.step_log] == [want[kk] for kk in range(3, K + 1)]
    for x in srch.step_log:
        assert max(x["events"]) <= x["E"]
    for t, *_ in srch.history[1:]:
        assert t.num_events() <= want[t.k] and t.valid(S, recurrence=True) and srch._ok(t)
        assert t.dev == (dev == "on")
    t, u, loss, lower = beam[0]
    t2, u2, l2, lo2, _ = srch.polish(t, u, loss, lower, log=False)
    assert t2.num_events() <= E and t2.valid(S, recurrence=True) and l2 <= loss + 1e-6


def test_growth_with_doubling_events_finds_the_event_on_the_doubling_edge():
    """Hand bulk from a tree with (3, 1) of s0 on the doubling edge: growth to 4 clones with doubling_events on reaches
    the true tree's loss; off, the event cannot go on the doubling edge."""
    bulk, true, U = _dev_bulk()
    S = bulk.num_segments
    srch = _search(bulk, budget=3, doubling_events="on", segment_states="called+normal", m=30, beam=6)
    beam = srch.grow(4)
    lt = srch._map([(true, np.full((4, 4), 0.25))])[0][0]
    t = beam[0][0]
    assert t.valid(S, recurrence=True) and t.num_events() <= 3
    assert beam[0][2] <= lt + 1e-3
    assert any(t.dbl[v] is not None and t.cn[v] for v in range(1, t.k))
