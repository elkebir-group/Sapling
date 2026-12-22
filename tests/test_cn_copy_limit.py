"""The limit of the prior on mutated copy numbers: a copy-number event that sets an allele to more than 30 copies, on the
edge into the clone of an SNV cluster (with SNVs on the segment) or below it. Such a tree has infinite loss, in the core
and in the Python reference, and the other trees of the batch keep their scores. A doubling past 30 copies is allowed
(every mutated count doubles exactly).

    PYTHONPATH=<fastppm-cn>/build/src:. python -m pytest tests/test_cn_copy_limit.py
"""
import numpy as np
import pytest

from sapling.cn import transition as tm
from sapling.cn.tree import Tree
from test_cn_segment import _hand_bulk, _hand_trees

PRM = tm.Params(gamma_plus=0.05, gamma_minus=0.05, xi=0.2, gamma_d=0.1)
PRIORS = ["none", "copy", "transition"]
HIGH = (31, 1)


def _bulk(high=HIGH, frac=0.1):
    """_hand_bulk with the state `high` called on segment 0 at fraction `frac` in every sample."""
    from sapling.cn.data import Bulk
    from sapling.cn.grow import _groups
    b = _hand_bulk()
    mu = [[dict(x) for x in m] for m in b.mu]
    for m in mu:
        m[0] = {**{k: (1 - frac) * f for k, f in m[0].items()}, high: frac}
    b = Bulk(v=b.v, d=b.d, seg=b.seg, mu=mu, snv_ids=b.snv_ids, segment_ids=np.array([5, 7, 9]), cluster=b.cluster)
    b.groups = _groups(b)
    return b


def _on_edge(b=HIGH):  # the event on the edge into the clone of C0
    return Tree([-1, 0, 1], [set(), {0}, {1}], [{}, {0: b}, {2: (2, 1)}])


def _below(b=HIGH):    # the event below the clone of C0
    return Tree([-1, 0, 1], [set(), {0}, {1}], [{}, {}, {0: b}])


def _loss_to_31():     # (40, 1), then a loss to 31 copies below it
    return Tree([-1, 0, 1, 2], [set(), set(), {0}, {1}], [{}, {0: (40, 1)}, {1: (1, 0)}, {0: (31, 1)}])


def _doubled():        # (16, 1), then a doubling to (32, 2), then a loss to (20, 2)
    return Tree([-1, 0, 1, 2], [set(), {0}, {1}, set()], [{}, {0: (16, 1)}, {}, {0: (20, 2)}], [None, None, 0, None])


def _doubled_dev():    # a doubling edge with an event above the limit after it
    return Tree([-1, 0, 1], [set(), {0}, {1}], [{}, {}, {0: HIGH}], [None, None, 0], dev=True)


def _scorer(bulk, prior, **kw):
    pytest.importorskip("fastppm")
    pytest.importorskip("sapling.cn._core")
    from sapling.cn.grow import make_scorer
    sc = make_scorer(bulk, threads=2, prior=prior, merge_rows=True, transition=PRM if prior == "transition" else None, **kw)
    sc.set_doubling_events(True)
    return sc


def _u(bulk, t):
    return np.full((bulk.num_samples, t.k), 1.0 / t.k)


BAD = [_on_edge, _below, _loss_to_31, _doubled_dev]


@pytest.mark.parametrize("prior", PRIORS)
def test_a_batch_scores_the_other_trees(prior):
    from sapling.cn.grow import _encode, score
    bulk = _bulk()
    sc = _scorer(bulk, prior)
    good = _hand_trees() + [_doubled()]
    ref = sc.score([_encode(t) for t in good], [_u(bulk, t) for t in good])
    assert np.all(np.isfinite(ref[0]))
    trees = [good[0], _on_edge(), good[1], _below(), _loss_to_31(), good[2], _doubled_dev()]
    pos = [0, 2, 5]
    enc, us = [_encode(t) for t in trees], [_u(bulk, t) for t in trees]
    loss, lower, u = sc.score(enc, us)
    ex = _scorer(bulk, prior, warm_state=True).score_ex(enc, us, keep_states=9)
    for L in (loss, lower, ex["loss"]):
        assert [np.isfinite(x) for x in L] == [i in pos for i in range(len(trees))]
    assert np.array_equal(loss[pos], ref[0]) and np.array_equal(lower[pos], ref[1])
    assert all(np.array_equal(u[i], ref[2][j]) for j, i in enumerate(pos))
    assert [s is not None for s in ex["states"]] == [i in pos for i in range(len(trees))]
    for i, t in enumerate(trees):  # the Python reference, bit for bit
        r = score(bulk, t, us[i], prior=prior, merge_rows=True, transition=PRM)
        assert r["loss"] == pytest.approx(loss[i], rel=1e-14) if prior == "transition" else r["loss"] == loss[i]
        assert np.isfinite(r["loss"]) == np.isfinite(loss[i])


@pytest.mark.parametrize("prior", PRIORS)
@pytest.mark.parametrize("bad", BAD)
def test_steps_at_fixed_usages(prior, bad):
    """Segment and cluster steps, pre-screens and the doubling step's gains take such a tree: its losses on the segment
    (the clusters above the event) are infinite, those of the others finite."""
    from sapling.cn.grow import _encode
    bulk = _bulk()
    sc = _scorer(bulk, prior)
    t, g = bad(), _hand_trees()[0]
    enc, u = _encode(t), _u(bulk, t)
    Ls = sc.segment_losses(enc, u)
    assert np.isinf(Ls[0]) and np.all(np.isfinite(Ls[1:]))
    assert np.isinf(sc.cluster_losses(enc, u)).any()
    b = sc.segment_loss_batch([enc, _encode(g)], [u, _u(bulk, g)], [0, 0])
    assert np.isinf(b[0]) and np.isfinite(b[1])
    add = [[HIGH, (2, 2)], [(2, 2)], [(2, 1)]]
    assert len(sc.cluster_pass(enc, u)) == 2
    assert len(sc.segment_pass(enc, u, add)) == 3
    assert len(sc.segment_budget_pass(enc, u, add)) == 3
    assert len(sc.segment_tm_pass(enc, u, add)) == 3
    gain = sc.segment_tm_gains([enc, _encode(g)], [u, _u(bulk, g)], add)
    assert np.all(np.isfinite(gain)) and gain[1] == sc.segment_tm_gains([_encode(g)], [_u(bulk, g)], add)[0]


@pytest.mark.parametrize("prior", PRIORS)
def test_the_moves_never_set_such_a_state(prior):
    """From a tree without one, the passes offered the state leave it out and the pre-screen gives it infinite loss."""
    from sapling.cn.grow import _encode
    bulk = _bulk()
    sc = _scorer(bulk, prior)
    t = Tree([-1, 0, 1], [set(), {0}, {1}], [{}, {0: (2, 2)}, {2: (2, 1)}])
    enc, u = _encode(t), _u(bulk, t)
    add = [[HIGH], [], []]
    for res in (sc.segment_pass(enc, u, add), sc.segment_tm_pass(enc, u, add)):
        assert all((x, y) != HIGH for r in res for _, x, y in r[4])
    ext = sc.prescreen_extensions(enc, u, [(0, 2, 0, -1, -2), (0, *HIGH, -1, -2)], [0.5], False)
    by = {}
    for item, kind, p, v, L, a in ext:
        by.setdefault(item, []).append(((kind, p, v), L))
    assert all(np.isfinite(L) for _, L in by[0])
    above = {x: L for x, L in by[1]}  # targets at or below the clone of C0 (clone 1), where an SNV of C0 passes the event
    assert all(np.isinf(above[x]) for x in ((0, 1, -1), (0, 2, -1), (1, 1, 2)))
    t = Tree([-1, 0, 1], [set(), {0, 1}, set()], [{}, {}, {0: HIGH}])
    cl = {(kind, p, v): L for _, kind, p, v, L, _ in sc.prescreen_cluster_extensions(_encode(t), _u(bulk, t), [1], [0.5], False)}
    assert np.isinf(cl[(1, 0, 1)]) and np.isinf(cl[(1, 1, 2)])            # C1 above the event
    assert np.isfinite(cl[(0, 0, -1)]) and np.isfinite(cl[(0, 2, -1)])    # beside it, below it


@pytest.mark.parametrize("prior", PRIORS)
@pytest.mark.parametrize("budget", [None, 2])
def test_the_search_stops_when_the_start_tree_has_such_a_state(prior, budget):
    from sapling.cn.grow import Search
    if prior == "transition" and budget is not None:
        pytest.skip("no budget with the transition prior")
    pytest.importorskip("fastppm")
    srch = Search(_bulk(frac=0.9), beam=2, workers=2, prior=prior, log=None, budget=budget, segment_step="on",
                  recurrence="on" if budget is not None else "off")
    with pytest.raises(ValueError, match=r"segment 5 .*\(31, 1\)"):
        srch.grow(3)


@pytest.mark.parametrize("prior", PRIORS)
@pytest.mark.parametrize("kw", [dict(segment_step="on", cluster_step="on", growth_events="prescreen", prescreen_clusters="on"),
                                dict(growth_events="all", segment_step="off")])
def test_the_search_goes_on_when_only_a_candidate_has_such_a_state(prior, kw):
    """A called state above the limit that is not a majority state: the search used to abort at the first candidate."""
    from sapling.cn.grow import Search
    pytest.importorskip("fastppm")
    srch = Search(_bulk(), beam=2, workers=2, prior=prior, log=None, doubling_events="off", **kw)
    t, u, loss, lower = srch.grow(4)[0]
    r = srch.polish(t, u, loss, lower, log=False)
    assert np.isfinite(r[2]) and t.k == 4
