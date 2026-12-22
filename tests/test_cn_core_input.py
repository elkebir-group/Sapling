"""Ids out of range given to the C++ core raise ValueError (they used to be written out of bounds).

    PYTHONPATH=<fastppm-cn>/build/src:. python -m pytest tests/test_cn_core_input.py
"""
import numpy as np
import pytest

from test_cn_copy_limit import _scorer, _u
from test_cn_segment import _hand_bulk, _hand_trees


def _scorer_args():
    pytest.importorskip("fastppm")
    pytest.importorskip("sapling.cn._core")
    b = _hand_bulk()
    P, S = b.num_samples, b.num_segments
    return dict(segment=b.seg.copy(), variant=b.v, total=b.d, cluster=b.cluster.copy(),
                calls=[[[(x, y, float(m)) for (x, y), m in b.mu[p][s].items()] for s in range(S)] for p in range(P)],
                mean_copy_number=b.chat.tolist(), segment_weight=b.weight.tolist(), threads=1)


@pytest.mark.parametrize("name,value", [("segment", -1), ("segment", 3), ("segment", 10**6), ("cluster", -1), ("cluster", -7)])
def test_ids_of_the_snvs(name, value):
    a = _scorer_args()
    from sapling.cn import _core
    _core.Scorer(**a)
    a[name][5] = value
    with pytest.raises(ValueError, match=name):
        _core.Scorer(**a)


@pytest.mark.parametrize("name", ["calls", "mean_copy_number", "segment_weight"])
def test_every_sample_needs_every_segment(name):
    a = _scorer_args()
    from sapling.cn import _core
    a[name][1] = a[name][1][:-1]
    with pytest.raises(ValueError, match="segment"):
        _core.Scorer(**a)


def _calls(sc, bulk, enc, u):
    """Every entry point of the core that takes a tree."""
    add = [[] for _ in range(bulk.num_segments)]
    return {
        "score": lambda: sc.score([enc], [u]),
        "score_ex": lambda: sc.score_ex([enc], [u]),
        "segment_losses": lambda: sc.segment_losses(enc, u),
        "cluster_losses": lambda: sc.cluster_losses(enc, u),
        "cluster_pass": lambda: sc.cluster_pass(enc, u),
        "segment_loss_batch": lambda: sc.segment_loss_batch([enc], [u], [0]),
        "prescreen_extensions": lambda: sc.prescreen_extensions(enc, u, [(0, 2, 0, -1, -2)], [], True),
        "prescreen_cluster_extensions": lambda: sc.prescreen_cluster_extensions(enc, u, [0], [], True),
        "segment_pass": lambda: sc.segment_pass(enc, u, add),
        "segment_budget_pass": lambda: sc.segment_budget_pass(enc, u, add),
        "segment_tm_pass": lambda: sc.segment_tm_pass(enc, u, add),
        "segment_tm_gains": lambda: sc.segment_tm_gains([enc], [u], add),
        "frac_losses": lambda: sc.frac_losses(enc, u),
        "log_prior": lambda: sc.log_prior(enc),
    }


BAD = {"cluster -1": (1, [[], [0, -1], [], [1], []]), "cluster 2": (1, [[], [0], [], [1, 2], []]),
       "segment -1": (2, [[], [(-1, 1, 0)], [], [], []]), "segment 3": (2, [[], [(3, 1, 0)], [], [], []]),
       "parent 9": (0, [-1, 0, 1, 9, 1]), "parent -1": (0, [-1, 0, 1, -1, 1]), "parent cycle": (0, [-1, 0, 3, 2, 1])}


@pytest.mark.parametrize("bad", sorted(BAD))
def test_ids_of_a_tree(bad):
    from sapling.cn.grow import _encode
    bulk = _hand_bulk()
    sc = _scorer(bulk, "transition")
    t = _hand_trees()[0]
    enc, u = _encode(t), _u(bulk, t)
    for f in _calls(sc, bulk, enc, u).values():
        f()
    x = list(enc)
    x[BAD[bad][0]] = BAD[bad][1]
    for name, f in _calls(sc, bulk, tuple(x), u).items():
        with pytest.raises(ValueError, match=bad.split()[0]):
            f()
            pytest.fail(name)


def test_the_clone_of_a_prescreened_event():
    from sapling.cn.grow import _encode
    bulk = _hand_bulk()
    sc = _scorer(bulk, "copy")
    t = _hand_trees()[0]
    for frm in (5, 10**6):
        with pytest.raises(ValueError):
            sc.prescreen_extensions(_encode(t), _u(bulk, t), [(0, 2, 0, frm, -2)], [], True)
