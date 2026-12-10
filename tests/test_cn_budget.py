"""Recurrent copy-number events and the segment step under a budget of events (Tree.valid(recurrence=True),
Scorer.set_recurrence / segment_budget_pass / frac_losses, grow.Search._budget_allocate / budget_step).

    PYTHONPATH=<fastppm-cn>/build-ws/src:. python -m pytest tests/test_cn_budget.py
"""
import itertools
import random

import numpy as np
import pytest

from sapling.cn.tree import Tree
from test_cn_doubling import _instance_trees
from test_cn_segment import _hand_bulk, _scorer


# ------------------------------------------------------------------ validity

def test_recurrent_state_on_two_branches_and_reacquired_on_a_path_is_valid():
    # 0 -> 1 (C0) -> 2 (s0 to (2,1)); 1 -> 3 (C1, s0 to (2,1)): one state on two branches
    t = Tree([-1, 0, 1, 1], [set(), {0}, set(), {1}], [{}, {}, {0: (2, 1)}, {0: (2, 1)}])
    assert t.valid(2, recurrence=True)
    assert t.recurrent() == {(0, (2, 1)): [2, 3]}
    # 0 -> 1 (C0, s0 to (2,1)) -> 2 (s0 to (1,1)) -> 3 (C1, s0 to (2,1)): re-acquired on one path after s left it
    t = Tree([-1, 0, 1, 2], [set(), {0}, set(), {1}], [{}, {0: (2, 1)}, {0: (1, 1)}, {0: (2, 1)}])
    assert t.valid(2, recurrence=True)
    assert t.num_events() == 3
    # below a doubling: one (s, B) twice in the region of the doubling
    t = Tree([-1, 0, 1, 2, 2], [set(), {0}, set(), {1}, set()], [{}, {}, {}, {0: (3, 2)}, {0: (3, 2), 1: (3, 2)}],
             [None, None, 0, None, None])
    assert not t.valid(2)
    assert t.valid(2, recurrence=True)
    assert t.num_events() == 4


def test_regained_zero_allele_and_event_without_change_are_invalid():
    # an allele lost on 1 is regained on 2
    t = Tree([-1, 0, 1], [set(), {0}, set()], [{}, {0: (1, 0)}, {0: (1, 1)}])
    assert not t.valid(1, recurrence=True)
    # an event that does not change the state of its clone
    t = Tree([-1, 0, 1], [set(), {0}, set()], [{}, {0: (2, 1)}, {0: (2, 1)}])
    assert not t.valid(1, recurrence=True)
    # a copy-number event on a doubling edge, and two doublings on one path, stay invalid
    t = Tree([-1, 0, 1], [set(), {0}, set()], [{}, {}, {0: (2, 1)}], [None, None, 0])
    assert not t.valid(1, recurrence=True)
    t = Tree([-1, 0, 1, 2], [set(), {0}, set(), set()], [{}, {}, {}, {}], [None, None, 0, 1])
    assert not t.valid(1, recurrence=True)


def test_recurrent_trees_fail_loudly_where_events_must_be_unique():
    t = Tree([-1, 0, 1, 1], [set(), {0}, set(), {1}], [{}, {}, {0: (2, 1)}, {0: (2, 1)}])
    with pytest.raises(ValueError):
        t.node_of()
    with pytest.raises(ValueError):
        t.remove(("s", 0, (2, 1)), np.ones((1, 4)) / 4)
    # with the clone named, the copy-number event (key, clone) is removed; clusters and doublings stay unique
    assert t.instances() == {("s", 0, (2, 1)): [2, 3]}
    assert t.node_of(cn=False) == {("c", 0): 1, ("c", 1): 3}
    t2, u2, gone = t.remove(("s", 0, (2, 1)), np.ones((1, 4)) / 4, at=3)
    assert gone is None and t2.cn == [{}, {}, {0: (2, 1)}, {}] and t2.clusters == t.clusters
    t3, u3, gone = t.remove(("s", 0, (2, 1)), np.ones((1, 4)) / 4, at=2)
    assert gone == 2 and t3.k == 3 and t3.cn == [{}, {}, {0: (2, 1)}] and np.isclose(u3[0, 1], 0.5)
    with pytest.raises(ValueError):
        t.remove(("s", 0, (2, 1)), np.ones((1, 4)) / 4, at=1)
    # the canonical key tells apart trees whose clones carry the same events
    a = Tree([-1, 0, 1, 1, 2], [set(), {0}, {1}, set(), set()], [{}, {}, {0: (2, 1)}, {0: (2, 1)}, {0: (3, 1)}])
    b = Tree([-1, 0, 1, 1, 3], [set(), {0}, {1}, set(), set()], [{}, {}, {0: (2, 1)}, {0: (2, 1)}, {0: (3, 1)}])
    c = Tree([-1, 0, 1, 1, 2], [set(), {0}, set(), {1}, set()], [{}, {}, {0: (2, 1)}, {0: (2, 1)}, {0: (3, 1)}])  # b relabeled
    assert a.key() != b.key() and b.key() == c.key()


def test_search_with_recurrence_sets_the_core_and_needs_the_segment_step_for_a_budget():
    from sapling.cn.grow import Search
    pytest.importorskip("sapling.cn._core")
    bulk = _hand_bulk()
    off = Search(bulk, beam=2, workers=2, merge_rows=True, log=None)
    assert not off.recurrence and not off.scorer.recurrence() and off.budget is None and off.parallel_m == 3
    srch = Search(bulk, beam=2, workers=2, merge_rows=True, segment_step="on", recurrence="on", budget=5, m=30, log=None)
    assert srch.scorer.recurrence() and srch.budget == 5 and srch.parallel_m == 30
    with pytest.raises(ValueError):
        Search(bulk, beam=2, workers=2, merge_rows=True, recurrence="on", budget=5, log=None)
    # growth and polishing no longer raise on recurrent trees (tests/test_cn_budget_search.py)
    t = _recurrent_hand_trees()[0]
    u = np.full((bulk.num_samples, t.k), 1.0 / t.k)
    assert srch._polish_moves(t, u)


# ------------------------------------------------------------------ scoring with a recurrent state

def _recurrent_hand_trees():
    """Trees on _hand_bulk (3 segments) with a recurrent copy-number state."""
    # 0 -> 1 (C0, s0 to (2,2)) -> 2 (C1, s1 to (1,0)) ; 1 -> 3 (s1 to (1,0), s2 to (2,1)): (1,0) on two branches
    t1 = Tree([-1, 0, 1, 1], [set(), {0}, {1}, set()], [{}, {0: (2, 2)}, {1: (1, 0)}, {1: (1, 0), 2: (2, 1)}])
    # 0 -> 1 (C0, s2 to (2,1)) -> 2 (s2 to (1,1), s0 to (2,0)) -> 3 (C1, s2 to (2,1)): (2,1) re-acquired on a path
    t2 = Tree([-1, 0, 1, 2], [set(), {0}, set(), {1}], [{}, {2: (2, 1)}, {2: (1, 1), 0: (2, 0)}, {2: (2, 1)}])
    # with a doubling: 0 -> 1 (C0) -> 2 (doubling) -> 3 (C1, s0 to (4,2)); 2 -> 4 (s0 to (4,2), s1 to (1,0))
    t3 = Tree([-1, 0, 1, 2, 2], [set(), {0}, set(), {1}, set()], [{}, {}, {}, {0: (4, 2)}, {0: (4, 2), 1: (1, 0)}],
              [None, None, 0, None, None])
    return [t1, t2, t3]


def _recurrent_instance_trees(n, seed):
    """Instance trees (l10) with one event copied to a second clone where it changes the state (a recurrent state)."""
    bulk, trees, u0 = _instance_trees(n, seed=seed)
    S = bulk.num_segments
    rng = random.Random(seed)
    out, uo = [], []
    for t, u in zip(trees, u0):
        evs = [(v, s, b) for v in range(1, t.k) for s, b in t.cn[v].items()]
        rng.shuffle(evs)
        done = False
        for v, s, b in evs:
            for w in range(1, t.k):
                if w == v or s in t.cn[w] or t.dbl[w] is not None:
                    continue
                x = t.copy()
                x.cn[w][s] = b
                if x.valid(S, recurrence=True) and x.recurrent():
                    out.append(x)
                    uo.append(u)
                    done = True
                    break
            if done:
                break
    return bulk, out, uo


def _recurrent_cases():
    bulk, trees, u0 = _recurrent_instance_trees(10, seed=11)
    hb = _hand_bulk()
    ht = _recurrent_hand_trees()
    nr = np.random.default_rng(4)
    return [(bulk, trees, u0), (hb, ht, [nr.dirichlet(np.ones(t.k), size=hb.num_samples) for t in ht])]


@pytest.mark.parametrize("nu,prior", [(0.0, "copy"), (0.01, "copy"), (0.0, "none")])
def test_recurrent_trees_score_and_segment_losses_agree(nu, prior):
    """With a recurrent state: the C++ score equals the Python reference (the encoding of the tree, the SNV options),
    and the segment losses at the score's usages, multiplicities and omega sum to its loss (1e-6 relative)."""
    from sapling.cn.grow import _encode, score
    checked = 0
    for bulk, trees, u0 in _recurrent_cases():
        sc = _scorer(bulk, nu, prior)
        sc.set_recurrence(True)
        S = bulk.num_segments
        for t, u in zip(trees, u0):
            assert t.valid(S, recurrence=True) and t.recurrent()
            r = score(bulk, t, u, prior=prior, merge_rows=True, error_rate=nu)
            if not np.isfinite(r["loss"]):
                continue
            L, _, _ = sc.score([_encode(t)], [u], 3, 100000)
            assert L[0] == pytest.approx(r["loss"], rel=1e-6)
            om = None if r["omega"] is None else {k: w[0] for k, w in r["omega"].items()}
            Ls = sc.segment_losses(_encode(t), r["u"], 3, np.asarray(r["M"], dtype=np.int32), om)
            assert Ls.sum() == pytest.approx(r["loss"], rel=1e-6)
            checked += 1
    assert checked >= 6


# ------------------------------------------------------------------ the budget pass against a brute force

def _with(t, s, evs):
    x = t.copy()
    for v in range(x.k):
        x.cn[v].pop(s, None)
    for v, b in evs.items():
        x.cn[v][s] = b
    return x


def _ok(t, S):
    st = t.states(S)
    return t.valid(S, recurrence=True) and all(a <= 30 and b <= 30 for row in st for a, b in row)


def _adds(t, s, adds, S, wide):
    """(tree, kind) of every valid add of an event (s, B) on a clone without an event on s: kind 1 (parallel) if B is a
    state on s (set by an event of s; wide: of a clone on s), else 0; B of adds or a state on s."""
    ev = {v: t.cn[v][s] for v in range(1, t.k) if s in t.cn[v]}
    present = set(t.states(S)[s]) if wide else set(ev.values())
    out = []
    for b in sorted(present | set(adds)):
        for w in range(1, t.k):
            if w in ev or t.dbl[w] is not None:
                continue
            x = _with(t, s, {**ev, w: b})
            if _ok(x, S):
                out.append((x, int(b in present)))
    return out


def _removals(t, s, S):
    """Every valid drop of one event of s and merge of two events of s with one state at their lowest common ancestor
    (not the root, not a doubling edge, no event on s there, not one of the two)."""
    ev = {v: t.cn[v][s] for v in range(1, t.k) if s in t.cn[v]}

    def anc(v):
        out = []
        while v >= 0:
            out.append(v)
            v = t.parent[v]
        return out

    out = []
    for v in ev:
        out.append(_with(t, s, {w: b for w, b in ev.items() if w != v}))
    for v1, v2 in itertools.combinations(sorted(ev), 2):
        if ev[v1] != ev[v2]:
            continue
        a2 = set(anc(v2))
        w = next(x for x in anc(v1) if x in a2)
        if w in (0, v1, v2) or t.dbl[w] is not None or w in ev:
            continue
        rest = {x: b for x, b in ev.items() if x not in (v1, v2)}
        rest[w] = ev[v1]
        out.append(_with(t, s, rest))
    return [x for x in out if _ok(x, S)]


@pytest.mark.parametrize("states", ["called", "called+normal", "wide"])
def test_budget_pass_add_and_removal_equal_brute_force(states):
    """At fixed u (no count-neutral moves): the best add of the pass, with every parallel add computed, is the best
    valid add over (B, w) by L_s; the pre-screen ranks parallel adds by the state-fraction term; the cheapest removal
    is the best drop or merge by L_s."""
    from sapling.cn.grow import Search, _encode, score
    wide = states == "wide"
    checked = par_checked = rm_checked = 0
    for bulk, trees, u0 in _recurrent_cases():
        sc = _scorer(bulk)
        sc.set_recurrence(True)
        S = bulk.num_segments
        adds = Search(bulk, beam=2, workers=1, merge_rows=True, log=None)._states_for(states)
        for t, u in zip(trees, u0):
            r = score(bulk, t, u, merge_rows=True)
            if not np.isfinite(r["loss"]):
                continue
            uu = r["u"]
            base = sc.segment_losses(_encode(t), uu, 3)
            res_all = sc.segment_budget_pass(_encode(t), uu, adds, 3, 0, 100000, True, 1, 1, wide)
            res_m = sc.segment_budget_pass(_encode(t), uu, adds, 3, 0, 2, True, 1, 1, wide)
            for (s, b0, bn, mv, evs, ad, rm, scr, ev_n), (_, _, _, _, _, ad_m, _, scr_m, ev_m) in zip(res_all, res_m):
                assert mv == 0 and bn == b0 and b0 == pytest.approx(base[s], rel=1e-12, abs=1e-9)
                cands = _adds(t, s, adds[s], S, wide)
                Ls = [sc.segment_losses(_encode(x), uu, 3)[s] for x, _ in cands]
                fin = [L for L in Ls if np.isfinite(L)]
                if fin:
                    assert ad and ad[0][0] == pytest.approx(min(fin), rel=1e-12, abs=1e-9)
                    checked += 1
                # the pre-screen: the parallel adds of least state-fraction term, the best 2 computed
                par = [(sc.frac_losses(_encode(x), uu)[s], L) for (x, k), L in zip(cands, Ls) if k == 1]
                assert scr == scr_m == len(par) and ev_n == len(par) and ev_m == min(2, len(par))
                if par:
                    par_checked += 1
                    top = sorted(par, key=lambda z: z[0])[:2]
                    new = [L for (x, k), L in zip(cands, Ls) if k == 0 and np.isfinite(L)]
                    want = min([L for _, L in top] + new)
                    if np.isfinite(want):
                        assert ad_m[0][0] == pytest.approx(want, rel=1e-12, abs=1e-9)
                rms = _removals(t, s, S)
                Lr = [sc.segment_losses(_encode(x), uu, 3)[s] for x in rms]
                Lr = [L for L in Lr if np.isfinite(L)]
                if Lr:
                    rm_checked += 1
                    assert rm and rm[0][0] == pytest.approx(min(Lr), rel=1e-12, abs=1e-9)
    assert checked >= 10 and par_checked >= 5 and rm_checked >= 10


# ------------------------------------------------------------------ the budget allocation

def _synthetic_res(rng, S):
    """Random segment_budget_pass results: base, neutral L_s, add and removal sequences with L_s after each step."""
    res = []
    for s in range(S):
        base = rng.uniform(100, 200)
        neut = base - (rng.uniform(0, 5) if rng.random() < 0.3 else 0.0)
        mv = int(neut < base)
        ad, L = [], neut
        for j in range(rng.randrange(0, 4)):
            L = L - rng.uniform(-3, 10)
            ad.append((L, 1, [(1, 2, 1)] * (j + 1)))
        rm, L = [], neut
        for j in range(rng.randrange(0, 4)):
            L = L + rng.uniform(-2, 10)
            rm.append((L, 0, []))
        res.append((s, base, neut, mv, [], ad, rm, 0, 0))
    return res


@pytest.mark.parametrize("seed", range(20))
def test_budget_allocation_respects_E_and_no_swap_helps(seed):
    """The allocation leaves at most E events (when the removal sequences allow it) and, at E, no single swap of a
    next add (gain g) for a next removal (cost c) in another segment has g > c; below E, no next add gains; no next
    removal lowers L_s."""
    from sapling.cn.grow import Search
    rng = random.Random(seed)
    S = 30
    res = _synthetic_res(rng, S)
    N = 60
    for E in (40, 55, 60, 65, 80):
        plan, units, n = Search._budget_allocate(res, N, E)
        cap = sum(len(r[6]) for r in res)
        assert n == N + sum(d for _, _, d in plan.values())
        if N - cap <= E:
            assert n <= E
        # the next step of every segment after the allocation (the mode it took, or either if none)
        seg = {r[0]: r for r in res}
        nxt_add, nxt_rm = {}, {}
        for s, r in seg.items():
            d = plan[s][2] if s in plan else 0
            Lcur = r[2] if d == 0 else (r[5][d - 1][0] if d > 0 else r[6][-d - 1][0])
            if d >= 0 and d < len(r[5]):
                nxt_add[s] = Lcur - r[5][d][0]
            if d <= 0 and -d < len(r[6]):
                nxt_rm[s] = r[6][-d][0] - Lcur
        tol = 1e-9
        assert all(c >= -tol for c in nxt_rm.values())
        if n < E:
            assert all(g <= tol for g in nxt_add.values())
        if n == E:
            for a, g in nxt_add.items():
                for b, c in nxt_rm.items():
                    if a != b:
                        assert g <= c + tol, (E, a, b, g, c)
        gains = sum(p[0] for p in plan.values())
        assert np.isfinite(gains)


def test_budget_step_keeps_at_most_E_events():
    """The budget step on recurrent hand and instance trees: every result has at most E events (when the clones that
    must keep an event and validity allow it), the clusters, doublings and topology stay, every clone keeps an event,
    the tree is valid with recurrence, and at E >= the start count the loss does not rise."""
    from sapling.cn.grow import Search, _encode
    pytest.importorskip("sapling.cn._core")
    checked = 0
    for bulk, trees, u0 in _recurrent_cases():
        srch = Search(bulk, beam=2, workers=2, merge_rows=True, recurrence="on", log=None)
        S = bulk.num_segments
        for t, u in zip(trees[:4], u0[:4]):
            r = srch._map([(t, u)])[0]
            if not np.isfinite(r[0]):
                continue
            N = t.num_events()
            for E, states in ((N + 2, "called"), (N, "called"), (max(1, N - 3), "called"), (N, "wide"),
                              (N, "called+normal"), (max(1, N - 2), "called+normal")):
                t2, u2, loss, lower, info = srch.budget_step(t, r[2], r[0], r[1], E, states=states)
                if t2.num_events() > E:  # only when no event can be dropped or merged any more
                    assert info["over"]
                    res = srch.scorer.segment_budget_pass(_encode(t2), u2, srch._add_states, 3, 0, 3, False, 0, 1)
                    assert all(not x[6] for x in res)
                    continue
                assert not info["over"]
                assert all(t2.clusters[v] or t2.cn[v] or t2.dbl[v] is not None for v in range(1, t2.k))
                assert t2.parent == t.parent and t2.clusters == t.clusters and t2.dbl == t.dbl
                assert t2.valid(S, recurrence=True) and srch._ok(t2)
                if E >= N:
                    assert loss <= r[0]
                checked += 1
    assert checked >= 6


# ------------------------------------------------------------------ the states a move may set

def test_segment_states_called_normal_adds_only_a_called_normal_state():
    """segment_states "called+normal": the called states of s plus (1, 1) where some sample calls (1, 1) on s; the
    budget step and the segment step then set no other state than those (and states already set by events of s);
    "called" is today's list."""
    from sapling.cn.data import NORMAL
    from sapling.cn.grow import Search
    pytest.importorskip("sapling.cn._core")
    for bulk, trees, u0 in _recurrent_cases():
        S = bulk.num_segments
        called = [set(tuple(b) for b in bulk.cn_events(s)) for s in range(S)]
        normal = [any(bulk.mu[p][s].get(NORMAL, 0.0) > 0 for p in range(bulk.num_samples)) for s in range(S)]
        for rec in ("off", "on"):
            srch = Search(bulk, beam=2, workers=2, merge_rows=True, recurrence=rec, segment_step="on",
                          segment_states="called+normal", log=None)
            assert srch._states_for("called") == srch._add_states == [sorted(c) for c in called]
            for s in range(S):
                assert set(srch._add_states_normal[s]) == called[s] | ({NORMAL} if normal[s] else set())
            for t, u in zip(trees[:3], u0[:3]):
                if rec == "off" and not t.valid(S):
                    continue
                if rec == "off" and t.has_recurrence():
                    continue
                r = srch._map([(t, u)])[0]
                if not np.isfinite(r[0]):
                    continue
                before = {s: {b for v in range(t.k) for s2, b in t.cn[v].items() if s2 == s} for s in range(S)}
                outs = [srch.budget_step(t, r[2], r[0], r[1], t.num_events())[0]]
                if rec == "on":
                    outs.append(srch.segment_step(t, r[2], r[0], r[1])[0])
                for t2 in outs:
                    assert t2.valid(S, recurrence=rec == "on") and srch._ok(t2)
                    for v in range(t2.k):
                        for s, b in t2.cn[v].items():
                            assert b in called[s] or (b == NORMAL and normal[s]) or b in before[s], (s, b)
    assert any(any(x) for x in [normal])
    with pytest.raises(ValueError):
        Search(bulk, beam=2, workers=1, segment_states="normal", log=None)
