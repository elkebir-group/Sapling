"""Trees that occur more than once in a growth step (Tree.key): the entry of least loss stays in the beam.

    PYTHONPATH=<fastppm-cn>/build/src:. python -m pytest tests/test_cn_dedupe.py
"""
import numpy as np
import pytest

from test_cn_doubling_step import _bulk, _search


def test_the_beam_keeps_the_least_loss_of_a_tree():
    """Two polishes of one step end on the same tree with different usages and losses: the later, better one stays."""
    srch = _search(_bulk(), polish_growth="all", merge="off", doubling_search="off")
    ends = []

    def polish(t, u, loss, lower, **kw):
        if not ends:
            ends.append((t, u, loss, lower))
        t0, u0, l0, lo0 = ends[0]
        ends.append((t0, u0, l0 - len(ends), lo0 - len(ends), []))  # each ends on the first tree, a little lower
        return ends[-1]
    srch.polish = polish
    srch.em_update = lambda *a, **kw: None
    beam = srch.grow(3)
    assert len(ends) > 3 and len(beam) == 1
    assert beam[0][2] == pytest.approx(ends[-1][2])


@pytest.mark.parametrize("polish", [False, True])
def test_refill_keeps_the_least_loss_of_a_tree(polish):
    """An extension that gives a tree of the beam at a lower loss replaces it there, and adds no tree."""
    srch = _search(_bulk(), beam=2)
    t, u, loss, lower = srch.grow(3)[0]
    other = srch._new_clone_candidates(*srch.history[0][:2])
    other = next(x for x, _ in other if x.key() != t.key())
    r = (loss, lower, u)
    beam = [(t, u, loss + 5.0, lower + 5.0)]
    if polish:  # the polish of another tree ends on the beam's tree
        srch.polish = lambda *a, **kw: (t, u, loss, lower, [])
    srch._last_screen = ([], np.array([], dtype=int), 0)
    tried, added = srch._refill(beam, [], [((other if polish else t, u), r)], 0, 3, set(), polish)
    assert (tried, added, len(beam)) == (1, 0, 1)
    assert beam[0][2] == loss
