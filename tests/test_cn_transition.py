"""The transition matrix (prior "transition"; decifer2 docs/methods/transition-matrix.md): log P in Python
(sapling.cn.transition) and in the C++ core, the score and the segment losses with -log P, the segment step under the
transition prior (Scorer.segment_tm_pass, Search._tm_segment_step) and the count estimates of the hard EM.

    PYTHONPATH=<fastppm-cn>/build-ws/src:. python -m pytest tests/test_cn_transition.py
"""
import math

import numpy as np
import pytest

from sapling.cn import transition as tm
from sapling.cn.tree import Tree
from test_cn_doubling import _instance_trees
from test_cn_gaussian import _with_copy_numbers
from test_cn_segment import _hand_bulk, _hand_trees

PRM = tm.Params(gamma_plus=0.04, gamma_minus=0.03, xi=0.3, gamma_d=0.2)


def _scorer(bulk, prm=PRM, cn_loss="fractions", rec=False, dev=False):
    pytest.importorskip("fastppm")
    pytest.importorskip("sapling.cn._core")
    from sapling.cn.grow import _groups, make_scorer
    bulk.groups = _groups(bulk)
    sc = make_scorer(bulk, threads=2, prior="transition", merge_rows=True, cn_loss=cn_loss, transition=prm)
    sc.set_recurrence(rec)
    sc.set_doubling_events(dev)
    return sc


def _hand_tree():
    """0 -> 1 (C0; s0 to (3,1)) -> 2 (doubling, s1 to (3,2) after it) -> 4 (C1); 1 -> 3 (s0 to (3,0))."""
    t = Tree([-1, 0, 1, 1, 2], [set(), {0}, set(), set(), {1}], [{}, {0: (3, 1)}, {1: (3, 2)}, {0: (3, 0)}, {}],
             [None, None, 0, None, None])
    t.dev = True
    return t


def _cases():
    bulk, trees, u0 = _instance_trees(10, seed=11)
    hb = _hand_bulk()
    ht = _hand_trees() + [_hand_tree()]
    nr = np.random.default_rng(4)
    return [(bulk, trees, u0, False), (hb, ht, [nr.dirichlet(np.ones(t.k), size=hb.num_samples) for t in ht], True)]


# ------------------------------------------------------------------ Q and log P

@pytest.mark.parametrize("prm", [PRM, tm.Params(0.2, 0.1, 0.7, 0.5), tm.Params(0.01, 0.01, 1e-6, 1e-6)])
def test_rows_of_q_sum_to_one(prm):
    for a in range(0, 41):
        tot = sum(math.exp(tm.log_q(a, a2, prm)) for a2 in range(0, 70))
        assert tot == pytest.approx(1.0, abs=1e-12), a


def test_log_prior_of_a_hand_tree_is_the_direct_sum_of_log_q():
    """S = 3 segments; every term written out by hand."""
    gp, gm, xi, gd = PRM.tuple()
    stay = math.log(1 - gp - gm)
    q31 = math.log(gp * (1 - xi) * xi / (1 - xi ** 29))       # Q(3 | 1): a gain of 2
    q32 = math.log(gp * (1 - xi) / (1 - xi ** 28))            # Q(3 | 2): a gain of 1 (doubling edge: start (2, 2))
    q01 = math.log(gm * (1 - xi) / (1 - xi))                  # Q(0 | 1)
    want = [6 * stay + q31 + q01, 7 * stay + q32, 8 * stay]
    seg, dt = tm.log_prior(_hand_tree(), 3, PRM)
    assert seg == pytest.approx(want, rel=1e-13)
    assert dt == pytest.approx(2 * math.log(1 - gd) + math.log(gd), rel=1e-13)  # v1, v3 not doubled; v2 doubled; v4 below


def test_cpp_log_prior_equals_python():
    from sapling.cn.grow import _encode
    n = 0
    for bulk, trees, _, rec in _cases():
        sc = _scorer(bulk, rec=rec, dev=rec)
        for t in trees:
            seg, dt = sc.log_prior(_encode(t))
            seg2, dt2 = tm.log_prior(t, bulk.num_segments, PRM)
            assert np.allclose(seg, seg2, rtol=1e-12, atol=1e-12)
            assert dt == pytest.approx(dt2, rel=1e-12, abs=1e-12)
            n += 1
    assert n >= 13


@pytest.mark.parametrize("cn_loss", ["fractions", "gaussian"])
def test_score_with_transition_cpp_equals_python_and_segments_sum_to_it(cn_loss):
    """C++ score = grow.score(prior "transition") (1e-6 relative) = the "copy" score - log P; the segment losses at
    the score's u, M and omega plus the doubling term sum to the loss (fixed u)."""
    from sapling.cn.grow import _encode, score
    checked = 0
    for bulk, trees, u0, rec in _cases():
        if cn_loss == "gaussian":
            bulk = _with_copy_numbers(bulk, 3)
        sc = _scorer(bulk, cn_loss=cn_loss, rec=rec, dev=rec)
        for t, u in zip(trees, u0):
            r = score(bulk, t, u, prior="transition", merge_rows=True, cn_loss=cn_loss, transition=PRM)
            r0 = score(bulk, t, u, prior="copy", merge_rows=True, cn_loss=cn_loss)
            L, lo, _ = sc.score([_encode(t)], [u], 3, 100000)
            if not np.isfinite(r["loss"]):
                assert not np.isfinite(L[0])
                continue
            seg, dt = tm.log_prior(t, bulk.num_segments, PRM)
            assert r["loss"] == pytest.approx(r0["loss"] - seg.sum() - dt, rel=1e-12)
            assert L[0] == pytest.approx(r["loss"], rel=1e-6)
            om = None if r["omega"] is None else {k: w[0] for k, w in r["omega"].items()}
            Ls = sc.segment_losses(_encode(t), r["u"], 3, np.asarray(r["M"], dtype=np.int32), om)
            assert Ls.sum() - dt == pytest.approx(r["loss"], rel=1e-6)
            checked += 1
    assert checked >= 8


def test_transition_off_and_on_differ_by_log_p_only():
    from sapling.cn.grow import _encode, make_scorer, _groups
    bulk, trees, u0 = _instance_trees(6, seed=3)
    bulk.groups = _groups(bulk)
    a = make_scorer(bulk, threads=2, prior="copy", merge_rows=True)
    b = make_scorer(bulk, threads=2, prior="transition", merge_rows=True, transition=PRM)
    for t, u in zip(trees, u0):
        La, la, ua = a.score([_encode(t)], [u], 3, 100000)
        Lb, lb, ub = b.score([_encode(t)], [u], 3, 100000)
        if not np.isfinite(La[0]):
            continue
        seg, dt = b.log_prior(_encode(t))
        assert Lb[0] == pytest.approx(La[0] - seg.sum() - dt, rel=1e-12)
        assert lb[0] == pytest.approx(la[0] - seg.sum() - dt, rel=1e-12)
        assert np.array_equal(ua[0], ub[0])
        Sa = a.segment_losses(_encode(t), u, 3, None, None)
        Sb = b.segment_losses(_encode(t), u, 3, None, None)
        assert np.allclose(Sb, Sa - seg, rtol=1e-12, atol=1e-9)
    b.set_transition(False, *PRM.tuple())
    for t, u in zip(trees, u0):
        assert np.array_equal(a.score([_encode(t)], [u], 3, 100000)[0], b.score([_encode(t)], [u], 3, 100000)[0])


# ------------------------------------------------------------------ the segment step under the transition prior

def _one_move_configs(t, s, states, S, rec, m_all=True):
    """Every configuration of segment s one move away (drop, move to a clone without an event on s, change of state,
    add on a clone without an event on s, merge of two events of one state at their LCA), by the rules of
    seg_tm: an event leaves a clone only if the clone keeps another event; valid and every state within 30 copies."""
    ev = {v: t.cn[v][s] for v in range(1, t.k) if s in t.cn[v]}
    others = {v: len(t.clusters[v]) + len(t.cn[v]) - (1 if v in ev else 0) + (t.dbl[v] is not None) for v in range(t.k)}
    on = set(ev.values())
    B = sorted(set(states) | on)
    free = [w for w in range(1, t.k) if w not in ev and (t.dbl[w] is None or t.dev)]
    out = []
    for v, b in ev.items():
        if others[v] > 0:
            out.append({x: y for x, y in ev.items() if x != v})
            for w in free:
                c = {x: y for x, y in ev.items() if x != v}
                c[w] = b
                out.append(c)
        for x in B:
            if x != b:
                c = dict(ev)
                c[v] = x
                out.append(c)
    for w in free:
        for x in B:
            c = dict(ev)
            c[w] = x
            out.append(c)
    depth = {0: 0}
    for v in t.preorder()[1:]:
        depth[v] = depth[t.parent[v]] + 1

    def lca(a, b):
        while depth[a] > depth[b]:
            a = t.parent[a]
        while depth[b] > depth[a]:
            b = t.parent[b]
        while a != b:
            a, b = t.parent[a], t.parent[b]
        return a
    vs = sorted(ev)
    for i, v1 in enumerate(vs):
        for v2 in vs[i + 1:]:
            if ev[v1] != ev[v2] or others[v1] <= 0 or others[v2] <= 0:
                continue
            w = lca(v1, v2)
            if w in (0, v1, v2) or w in ev or (t.dbl[w] is not None and not t.dev):
                continue
            c = {x: y for x, y in ev.items() if x not in (v1, v2)}
            c[w] = ev[v1]
            out.append(c)
    trees = []
    for c in out:
        x = t.copy()
        for v in range(x.k):
            x.cn[v].pop(s, None)
        for v, b in c.items():
            x.cn[v][s] = b
        x._states = None
        st = x.states(S)[s]
        if any(a > 30 or b > 30 for a, b in st):
            continue
        if not x.valid(S, recurrence=rec):
            continue
        if any(x.base_state(v, s, S) == x.cn[v][s] for v in range(1, x.k) if s in x.cn[v]):
            continue
        trees.append(x)
    return trees


def test_best_single_move_equals_brute_force():
    """segment_tm_pass with max_moves 1 (and m large: every parallel add computed): its L_s after equals the least L_s
    over every configuration one move away (or no move when none lowers L_s)."""
    from sapling.cn.grow import _encode
    hb = _hand_bulk()
    t = _hand_tree()
    S = hb.num_segments
    sc = _scorer(hb, rec=True, dev=True)
    states = [[(2, 0), (2, 2), (4, 2), (1, 0)], [(2, 2), (1, 0), (3, 2)], [(2, 1)]]
    nr = np.random.default_rng(7)
    n_moves = 0
    for rep in range(4):
        u = nr.dirichlet(np.ones(t.k), size=hb.num_samples)
        res = sc.segment_tm_pass(_encode(t), u, states, 3, 1, 1000, False)
        base = sc.segment_losses(_encode(t), u, 3, None, None)
        for s, b0, b1, mv_, evs in res:
            assert b0 == pytest.approx(base[s], rel=1e-12)
            cands = _one_move_configs(t, s, states[s], S, rec=True)
            Ls = sc.segment_loss_batch([_encode(x) for x in cands], [u] * len(cands), [s] * len(cands), 3)
            best = min(Ls) if len(Ls) else np.inf
            if mv_ == 0:
                assert best >= b0 - 1e-9 * max(1, abs(b0))
            else:
                n_moves += 1
                assert b1 == pytest.approx(best, rel=1e-12)
    assert n_moves >= 2


def test_segment_step_never_raises_the_loss_at_fixed_u_and_passes_are_consistent():
    """Per segment, L_s after the pass <= before, and equals L_s of the returned events; the Search step keeps the
    full loss from rising."""
    from sapling.cn.grow import Search, _encode
    bulk, trees, u0 = _instance_trees(6, seed=21)
    srch = Search(bulk, beam=2, workers=2, prior="transition", transition_params=PRM, segment_step="on",
                  cluster_step="on", recurrence="on", doubling="on", doubling_events="on", segment_states="called+normal",
                  m=3, log=None)
    sc = srch.scorer
    for t, u in zip(trees, u0):
        t = srch._with_dev(t)
        res = sc.segment_tm_pass(_encode(t), u, srch._states_for("called+normal"), 3, 1000, 3, False)
        for s, b0, b1, mv_, evs in res:
            assert b1 <= b0 + 1e-12 * max(1, abs(b0))
            if mv_:
                x = srch._with_segments(t, {s: evs})
                assert sc.segment_losses(_encode(x), u, 3, None, None)[s] == pytest.approx(b1, rel=1e-10)
        r = srch._map([(t, u)])[0]
        if not np.isfinite(r[0]):
            continue
        t2, u2, l2, lo2, kept = srch._tm_segment_step(t, r[2], r[0], r[1], log=False)
        assert l2 <= r[0]
        assert srch._ok(t2)


# ------------------------------------------------------------------ hard EM

def test_count_estimates_of_a_hand_tree():
    """_hand_tree on 3 segments: 16 + 8 triples with start >= 1 (s2 stays (1, 1), doubled to (2, 2) below v2);
    n+ = 2 (s0 a: 1 -> 3; s1 a: 2 -> 3 on the doubling edge), n- = 1 (s0 b: 1 -> 0 at v3), sum |delta| = 4; one doubling
    of 3 eligible edges."""
    c = tm.counts(_hand_tree(), 3)
    assert c == dict(n=24, n_plus=2, n_minus=1, abs_delta=4, doublings=1, eligible=3)
    p = tm.estimate(c, gamma_sym=True)
    assert p.gamma_plus == pytest.approx(3 / 48) and p.gamma_minus == pytest.approx(3 / 48)
    assert p.xi == pytest.approx(1 - 3 / 4) and p.gamma_d == pytest.approx(1 / 3)
    p = tm.estimate(c, gamma_sym=False)
    assert p.gamma_plus == pytest.approx(2 / 24) and p.gamma_minus == pytest.approx(1 / 24)
    z = tm.estimate(dict(n=10, n_plus=0, n_minus=0, abs_delta=0, doublings=0, eligible=4))
    assert z.gamma_plus == tm.FLOOR and z.gamma_d == tm.FLOOR


def test_estimates_stay_valid_when_every_copy_number_changes():
    """n_plus + n_minus = n (e.g. two clones, the second with a gain or loss of both copy numbers on every segment): the
    rates are scaled to a sum below 1, so that the core accepts them."""
    c = dict(n=8, n_plus=8, n_minus=0, abs_delta=8, doublings=0, eligible=1)
    for sym in (True, False):
        p = tm.estimate(c, gamma_sym=sym)
        assert p.gamma_plus > 0 and p.gamma_minus > 0 and p.gamma_plus + p.gamma_minus < 1
        _scorer(_hand_bulk(), prm=p)


def test_search_with_the_transition_prior():
    from sapling.cn.grow import Search, _encode
    hb = _hand_bulk()
    with pytest.raises(ValueError):
        Search(hb, beam=2, workers=2, prior="transition", budget=10, segment_step="on", log=None)
    logs = []
    srch = Search(hb, beam=3, workers=2, prior="transition", segment_step="on", cluster_step="on", recurrence="on",
                  doubling="on", doubling_events="on", segment_states="called+normal", polish_growth="all",
                  growth_events="prescreen", prescreen_usage="grid", m=3, log=logs.append)
    p0 = srch.tparams
    beam = srch.grow(5)
    assert len(srch.tm_log) == 4 and [d["k"] for d in srch.tm_log] == [2, 3, 4, 5]
    t, u, loss, lower = beam[0]
    assert len(srch.tm_params_log) == 3 and srch.tm_log[-1]["params"] == srch.tparams.as_dict()
    # the beam's losses are those of the current parameters
    L, _, _ = srch.scorer.score([_encode(t)], [np.asarray(u, dtype=float)], 3, 100000)
    assert L[0] == pytest.approx(loss, rel=1e-3)
    d = srch.tm_log[-1]
    assert d["objective"] == pytest.approx(d["L_SNV"] + d["L_s"] + d["nlp"])
    assert any("(transition)" in x for x in logs) and any(x.lstrip().startswith("EM") for x in logs)
    assert p0 is not srch.tparams


def test_command_line_prior():
    from sapling.cn.grow import resolve_prior
    assert resolve_prior(None, None) == "transition"
    assert resolve_prior(None, 40) == "copy"                      # transition takes no budget
    for p in ("none", "copy", "transition"):
        assert resolve_prior(p, None) == p and resolve_prior(p, 40) == p
