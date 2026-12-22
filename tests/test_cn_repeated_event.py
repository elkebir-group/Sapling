"""Without recurrence a copy-number event (s, B) lies on one edge per region (Tree.valid), also in a tree whose last doubling
was dropped: the moves of the next sweep need the one edge of every event (Tree.node_of).

    PYTHONPATH=<fastppm-cn>/build/src:. python -m pytest tests/test_cn_repeated_event.py
"""
from sapling.cn.tree import Tree


def _tree(doubling):
    """0 -> 1 (C0; s0 to (3,1)) and 0 -> 2 (C1; a doubling or none) -> 3 (C2; s0 to (3,1))."""
    return Tree([-1, 0, 0, 2], [set(), {0}, {1}, {2}], [{}, {0: (3, 1)}, {}, {0: (3, 1)}], [None, None, doubling, None])


def test_the_same_event_on_two_edges():
    t = _tree(0)
    assert t.valid(2) and not t.has_recurrence()  # two regions: outside the doubling and below it
    t.node_of()
    t = _tree(None)
    assert t.has_recurrence()
    assert not t.valid(2)
    assert t.valid(2, recurrence=True)


def test_other_trees_without_a_doubling_stay_valid():
    t = _tree(None)
    t.cn[3] = {0: (2, 1)}
    assert t.valid(2) and t.valid(2, recurrence=True)
    t.cn[3] = {1: (3, 1)}
    assert t.valid(2)
