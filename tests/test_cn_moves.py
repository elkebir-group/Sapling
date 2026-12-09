"""Move descriptors of Sapling-CN polishing (sapling.cn.moves) and the frequency filter
(sapling.cn.filter).

    PYTHONPATH=. python -m pytest tests/test_cn_moves.py
"""
import random

import numpy as np

from sapling.cn.filter import FrequencyFilter, wilson
from sapling.cn.moves import ROOT, affected, apply, clone_moves, event_moves, labels
from sapling.cn.tree import Tree

STATES = [(2, 1), (1, 2), (2, 2), (3, 1), (1, 0), (3, 2)]


def _random_tree(rng, k, C, S):
    """A random tree with k clones (root 0), C clusters and copy-number events on S segments;
    every non-root clone carries >= 1 event."""
    parent = [-1] + [rng.randrange(v) for v in range(1, k)]
    clusters = [set() for _ in range(k)]
    cn = [{} for _ in range(k)]
    for c in range(C):
        clusters[1 + c % (k - 1) if c < k - 1 else rng.randrange(1, k)].add(c)
    free = [(s, b) for s in range(S) for b in STATES[:4]]  # gains only: always valid
    rng.shuffle(free)
    for v in range(1, k):
        if not clusters[v] or rng.random() < 0.5:
            s, b = free.pop()  # each state is introduced once
            cn[v][s] = b
    return Tree(parent, clusters, cn)


def _events(C, S):
    return [("c", c) for c in range(C)] + [("s", s, b) for s in range(S) for b in STATES]


def _same(t1, u1, t2, u2):
    return t1.parent == t2.parent and t1.clusters == t2.clusters and t1.cn == t2.cn and np.array_equal(u1, u2)


def _relabel(t, u, perm):
    """The same tree with the non-root clones renumbered: new index perm[v] for old v."""
    k = t.k
    inv = [0] * k
    for v in range(k):
        inv[perm[v]] = v
    par = [-1 if t.parent[inv[j]] < 0 else perm[t.parent[inv[j]]] for j in range(k)]
    return Tree(par, [t.clusters[inv[j]] for j in range(k)], [t.cn[inv[j]] for j in range(k)]), u[..., inv]


def test_round_trip():
    """apply(descriptor) rebuilds every move's tree and usages; descriptors are unique."""
    rng = random.Random(1)
    for _ in range(20):
        C, S = rng.randint(2, 5), rng.randint(2, 4)
        k = rng.randint(2, 7)
        t = _random_tree(rng, k, C, S)
        u = np.random.default_rng(rng.randrange(10**6)).dirichlet(np.ones(k), size=2)
        ms = clone_moves(t, u) + event_moves(t, u, _events(C, S), S)
        assert len({d for d, *_ in ms}) == len(ms)
        for d, t2, u2, inv in ms:
            t3, u3 = apply(t, u, d, S)
            assert _same(t2, u2, t3, u3), d
            assert inv <= set(labels(t)), d


def test_descriptors_survive_relabeling():
    """The same descriptor names the same move (up to clone indices) after renumbering the clones."""
    rng = random.Random(2)
    for _ in range(20):
        C, S = rng.randint(2, 5), rng.randint(2, 3)
        k = rng.randint(3, 7)
        t = _random_tree(rng, k, C, S)
        u = np.random.default_rng(rng.randrange(10**6)).dirichlet(np.ones(k), size=2)
        perm = [0] + rng.sample(range(1, k), k - 1)
        t2, u2 = _relabel(t, u, perm)
        a = {d: (x.key(), inv) for d, x, _, inv in clone_moves(t, u) + event_moves(t, u, _events(C, S), S)}
        b = {d: (x.key(), inv) for d, x, _, inv in clone_moves(t2, u2) + event_moves(t2, u2, _events(C, S), S)}
        assert a.keys() == b.keys()
        for d in a:
            assert a[d] == b[d], d


def test_affected():
    """Reattaching a leaf changes it, its old and new parents and their ancestors only."""
    # 0 -> 1 -> {2, 3}, 3 -> 4
    t = Tree([-1, 0, 1, 1, 3], [set(), {0}, {1}, {2}, {3}], [{}, {}, {}, {}, {}])
    t2 = Tree([-1, 0, 1, 1, 2], t.clusters, t.cn)  # 4 from under 3 to under 2
    lab = labels(t2)
    assert affected(t, t2, 1) == {ROOT, lab[1], lab[2], lab[3], lab[4]}
    t3 = Tree([-1, 0, 1, 1, 3], [set(), {0}, {1}, {2}, {3}], [{}, {}, {0: (2, 1)}, {}, {}])  # an event on 2
    assert affected(t, t3, 1) == {ROOT, lab[1], frozenset({("c", 1), ("s", 0, (2, 1))})}


def test_filter():
    """The ancestor rule, the sum rule and two clusters on one clone (one sample)."""
    L = np.array([[0.9], [0.5], [0.45], [0.05]])
    U = np.array([[1.0], [0.6], [0.55], [0.1]])
    f = FrequencyFilter(L, U)
    trees = [[-1, 0, 1, 1, 3],   # c0 -> {c1, c2}, c2 -> c3: .5 + .45 <= 1
             [-1, 0, 1, 2, 3],   # chain c0 -> c1 -> c2 -> c3
             [-1, 0, 1, 2, 2],   # c3 -> {c1, c2}: L(c1) .5 > U(c3) .1
             [-1, 0, 1, 2, 2]]   # c1 and c3 on one clone
    cl = [[1, 2, 3, 4], [1, 2, 3, 4], [1, 3, 4, 2], [1, 2, 3, 2]]
    assert f.violations(trees, cl).tolist() == [False, False, True, True]
    U2 = U.copy()
    U2[0] = 0.9  # now .5 + .45 > .9 under c0, while every pair fits
    assert FrequencyFilter(L, U2).violations(trees[:2], cl[:2]).tolist() == [True, False]
    # clusters at the root's children: their lower limits sum above 1
    L3 = np.array([[0.6], [0.5]])
    assert FrequencyFilter(L3, np.ones((2, 1))).violations([[-1, 0, 0], [-1, 0, 1]], [[1, 2], [1, 2]]).tolist() == [True, False]


def test_wilson():
    lo, hi = wilson(np.array([0.0, 0.5]), np.array([100.0, 100.0]), 1.96)
    assert lo[0] == 0.0 and 0.0 < hi[0] < 0.05
    assert abs((lo[1] + hi[1]) / 2 - 0.5) < 1e-12
