"""The pre-screen of growth extensions under the transition prior: the C++ core (Search._extensions) against the
extensions built in Python (Search._extensions_py), and both against whole trees.

    PYTHONPATH=<fastppm-cn>/build/src:. python -m pytest tests/test_cn_prescreen_transition.py
"""
import numpy as np
import pytest

from sapling.cn.tree import Tree
from test_cn_doubling_step import PRM
from test_cn_transition import _cases


def _dev_cases():
    """_cases and, on the hand-made input, trees with a recurrent event and with two doublings."""
    cases = _cases()
    bulk, trees, u0, _ = cases[1]
    more = [Tree([-1, 0, 1, 1, 3], [set(), {0}, set(), {1}, set()],
                 [{}, {}, {0: (2, 2), 2: (2, 1)}, {0: (2, 2)}, {1: (1, 0)}], [None, None, None, None, None], dev=True),
            Tree([-1, 0, 1, 1, 3], [set(), {0}, {1}, set(), set()],
                 [{}, {1: (1, 0)}, {0: (2, 0)}, {2: (2, 1)}, {0: (2, 0)}], [None, None, 0, 1, None], dev=True)]
    nr = np.random.default_rng(8)
    cases[1] = (bulk, trees + more, u0 + [nr.dirichlet(np.ones(t.k), size=bulk.num_samples) for t in more], True)
    return cases


def _search(bulk, usage, keep, rec, dev):
    pytest.importorskip("fastppm")
    pytest.importorskip("sapling.cn._core")
    from sapling.cn.grow import Search
    return Search(bulk, beam=2, workers=2, log=None, prior="transition", transition_params=PRM, growth_events="prescreen",
                  prescreen_keep=keep, prescreen_usage=usage, recurrence=rec, doubling_events=dev)


@pytest.mark.parametrize("rec,dev", [("off", "off"), ("on", "off"), ("on", "on"), ("off", "on")])
@pytest.mark.parametrize("usage,keep", [("expand", -1), ("grid", -1), ("grid", 7), ("expand", 3)])
def test_prescreen_in_cpp_equals_the_python_reference(usage, keep, rec, dev):
    """The same extensions, usages (bit for bit) and order; with every extension kept, the same ranks of the gains (of the
    trees that only one extension gives: the ranks are kept by tree)."""
    checked = 0
    for bulk, trees, u0, _ in _dev_cases():
        for t, u in list(zip(trees, u0)):
            if t.has_recurrence() and rec == "off":
                continue
            a, b = (_search(bulk, usage, keep, rec, dev) for _ in range(2))
            t = a._with_dev(t)
            if not t.valid(bulk.num_segments, recurrence=rec == "on"):
                continue
            x, y = a._extensions(t, u), b._extensions_py(t, u)
            assert [e.key() for e, _ in x] == [e.key() for e, _ in y]
            assert all(np.array_equal(p, q) for (_, p), (_, q) in zip(x, y))
            if keep < 0:
                keys = [e.key() for e, _ in x]
                ranks = [[s._prescreen_rank.get(q) for q in keys if keys.count(q) == 1] for s in (a, b)]
                assert ranks[0] == ranks[1] and sum(r is not None for r in ranks[0]) > 20
            checked += 1
    assert checked >= 8


@pytest.mark.parametrize("usage", ["expand", "grid"])
def test_the_gain_is_that_of_the_whole_tree(usage):
    """The pre-screen's L_s with the new clone's terms: base L_s - L is the loss of the tree minus that of the extension,
    both at fixed usages, over all segments and with the doubling terms."""
    from sapling.cn.grow import _encode
    n = 0
    for bulk, trees, u0, _ in _dev_cases():
        srch = _search(bulk, usage, -1, "on", "on")
        sc = srch.scorer
        whole = lambda t, u: float(np.sum(sc.segment_losses(_encode(t), u))) - sc.log_prior(_encode(t))[1]
        for t, u in list(zip(trees, u0))[:6]:
            t = srch._with_dev(t)
            u = np.asarray(u, dtype=float)
            items = [(s, *b, -1, -2) for s in range(bulk.num_segments) for b in bulk.cn_events(s)]
            shares = [0.5] if usage == "grid" else []
            base = sc.segment_losses(_encode(t), u)
            for it, kind, p, v, L, a in sc.prescreen_extensions(_encode(t), u, items, shares, usage == "expand")[::7]:
                s, x, y = items[it][:3]
                e, w = t.expand_at(("s", s, (x, y)), u, ("leaf", p) if kind == 0 else ("split", p, v))
                if a >= 0:
                    tot = w[:, p] + w[:, -1]
                    w[:, -1], w[:, p] = a * tot, (1 - a) * tot
                if np.isfinite(whole(t, u)) and np.isfinite(L):
                    full, part = whole(t, u) - whole(e, w), base[s] - L
                    assert part == pytest.approx(full, abs=1e-9 * max(1.0, abs(whole(t, u))))
                    n += 1
    assert n > 50
