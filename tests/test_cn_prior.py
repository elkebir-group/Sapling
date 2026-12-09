"""Prior on mutated copy numbers in Sapling-CN scoring (sapling.cn.tree, sapling.cn.grow, cpp/core.cpp).

    PYTHONPATH=<fastppm-cn>/build-std/src:. python -m pytest tests/test_cn_prior.py

The Python-vs-C++ test needs the fastppm module, the built core and the instance in
SAPLING_CN_INSTANCE (default ../instances/l10s45); it is skipped without them.
"""
import os
import random
from fractions import Fraction

import numpy as np
import pytest

from sapling.cn.tree import Tree, _hit, p_lost, snv_option_priors, snv_option_table, transition

NORMAL = (1, 1)


def _tree(parent, states):
    """children lists and states of a single-segment tree given as parent and node states."""
    ch = [[] for _ in parent]
    for v in range(1, len(parent)):
        ch[parent[v]].append(v)
    return ch, states


def _check_sums(parent, states, w, event):
    """Over the options: P(. | after) sums to 1 and P(. | before) sums to 1 minus the mass of
    an SNV lost at w (m(w, i) = 0, left out of the options)."""
    ch, st = _tree(parent, states)
    table, trunc = snv_option_table(st, ch, parent, w, event)
    assert not trunc
    pa = sum(e[3] for e in table.values())
    assert pa == pytest.approx(1.0, abs=1e-14)
    for e in table.values():
        assert (e[2] > 0) == e[0] and (e[3] > 0) == e[1]
    if event:
        p = parent[w]
        lost = sum(_hit(st[p], h) * transition(st[p][h], st[w][h], 1, 0) for h in (0, 1) if st[p][h] >= 1)
        pb = sum(e[2] for e in table.values())
        assert pb + lost == pytest.approx(1.0, abs=1e-14)
    return table


def test_transition_example():
    """Methods doc: (2,1) -> gain of a to (4,1), k = 1: k' in {1, 2, 3} with 1/3 each."""
    for k2 in (1, 2, 3):
        assert transition(2, 4, 1, k2) == pytest.approx(1 / 3, abs=1e-16)
    assert transition(2, 4, 1, 0) == 0.0 and transition(2, 4, 1, 4) == 0.0


def test_transition_sums():
    for n in range(0, 6):
        for n2 in range(0, 7):
            if n == 0 and n2 > 0:
                continue  # 0 is terminal
            for k in range(0, n + 1):
                tot = sum(transition(n, n2, k, k2) for k2 in range(0, n2 + 1))
                assert tot == pytest.approx(1.0, abs=1e-14), (n, n2, k)


def test_hypergeometric_exact():
    # (3 copies, 2 mutated) -> 1 copy: mutated w.p. 2/3
    assert transition(3, 1, 2, 1) == float(Fraction(2, 3))
    assert transition(3, 1, 2, 0) == float(Fraction(1, 3))
    # LOH to 0
    assert transition(2, 0, 1, 0) == 1.0


def test_doc_example():
    """c arises in (2,1) (no change on its edge), kappa below gains a to (4,1). Hit b w.p. 1/3
    (vector (1, 1)); hit a w.p. 2/3, then k' in {1, 2, 3} at 2/9 each. The vector (1, 1) comes
    from both hits: 1/3 + 2/9."""
    parent = [-1, 0, 1, 2]
    st = [NORMAL, (2, 1), (2, 1), (4, 1)]
    table = _check_sums(parent, st, 2, False)
    got = {v[2:]: e[3] for v, e in table.items()}
    assert set(got) == {(1, 1), (1, 2), (1, 3)}
    assert got[(1, 1)] == pytest.approx(1 / 3 + 2 / 9, abs=1e-16)
    assert got[(1, 2)] == pytest.approx(2 / 9, abs=1e-16)
    assert got[(1, 3)] == pytest.approx(2 / 9, abs=1e-16)
    assert all(not e[0] for e in table.values())


@pytest.mark.parametrize("parent,states,w", [
    # loss: (2,2) -> w changes to (1,2) -> loss of b to (1,1)
    ([-1, 0, 1, 2], [NORMAL, (2, 2), (1, 2), (1, 1)], 2),
    # gain: w changes (1,1) -> (2,1), below a gain to (3,1)
    ([-1, 0, 1], [NORMAL, (2, 1), (3, 1)], 1),
    # LOH to 0: w changes (1,1) -> (2,0), below a loss to (1,0)
    ([-1, 0, 1], [NORMAL, (2, 0), (1, 0)], 1),
    # two branches below w (2,2): a gain (3,2), and a loss (1,2) followed by LOH (0,2)
    ([-1, 0, 1, 1, 3], [NORMAL, (2, 2), (3, 2), (1, 2), (0, 2)], 1),
    # w changes (2,1) -> (3,1) with two branches: (3,0) and (4,1)
    ([-1, 0, 1, 2, 2], [NORMAL, (2, 1), (3, 1), (3, 0), (4, 1)], 2),
])
def test_priors_sum_to_one(parent, states, w):
    _check_sums(parent, states, w, True)
    _check_sums(parent, states, w, False)


def _renormalized(table, lost, om):
    """The prior of every option conditioned on the SNV being present (as grow._neg_log_prior)."""
    from sapling.cn.grow import _neg_log_prior
    keys = sorted(table)
    g = dict(P=np.array([table[v][2:] for v in keys]), lost=lost)
    return np.exp(-_neg_log_prior(g, om))


GROUPS = [
    # (2,1) -> w (1,1): before, hit a (2/3) loses it w.p. 1/2: P(lost | before) = 1/3
    ([-1, 0, 1, 2], [NORMAL, (2, 1), (1, 1), (1, 2)], 2, 1 / 3),
    # LOH (1,1) -> w (2,0): before, hit b (1/2) is lost: P(lost | before) = 1/2
    ([-1, 0, 1], [NORMAL, (2, 0), (1, 0)], 1, 1 / 2),
    # (2,2) -> w (1,2) -> (1,1): before, hit a (1/2) lost w.p. 1/2: 1/4
    ([-1, 0, 1, 2], [NORMAL, (2, 2), (1, 2), (1, 1)], 2, 1 / 4),
    # (1,1) -> w (2,2), branches below: nothing is lost
    ([-1, 0, 1, 1, 3], [NORMAL, (2, 2), (3, 2), (1, 2), (0, 2)], 1, 0.0),
]


@pytest.mark.parametrize("parent,states,w,lost", GROUPS)
def test_renormalized_priors_sum_to_one(parent, states, w, lost):
    """Conditioned on the SNV being present, the prior over a group's options sums to 1 for any
    omega; P(lost | before) as computed by p_lost."""
    ch, st = _tree(parent, states)
    table, _ = snv_option_table(st, ch, parent, w, True)
    lb = p_lost(st, parent, w, True)
    assert lb == pytest.approx(lost, abs=1e-15)
    assert p_lost(st, parent, w, False) == 0.0
    for x in (0.5, 0.01, 0.3, 0.9, 0.999):
        assert _renormalized(table, lb, (x, 1.0 - x)).sum() == pytest.approx(1.0, abs=1e-13)
    # no change on the edge: omega = (0, 1), nothing lost
    table, _ = snv_option_table(st, ch, parent, w, False)
    assert _renormalized(table, 0.0, (0.0, 1.0)).sum() == pytest.approx(1.0, abs=1e-13)


def test_omega_step_lowers_objective():
    """On random groups (chosen options' priors, P(lost | before), start), an omega step never
    increases the objective in omega, and with P(lost) = 0 its first iteration is the Dirichlet
    MAP of the responsibilities."""
    from sapling.cn.grow import omega_objective, omega_step
    rng = np.random.default_rng(0)
    for t in range(2000):
        n = int(rng.integers(1, 40))
        pb = rng.random(n) * (rng.random(n) < 0.8)
        pa = rng.random(n) * (rng.random(n) < 0.8)
        pa[(pb == 0) & (pa == 0)] = 0.5
        lost = 0.0 if t % 4 == 0 else float(rng.random() * rng.choice([0.5, 0.99]))
        x0 = float(rng.uniform(1e-3, 1 - 1e-3))
        alpha = 1.0
        x1 = omega_step(pb.tolist(), pa.tolist(), lost, x0, alpha)
        assert 0.0 < x1 < 1.0
        assert omega_objective(pb.tolist(), pa.tolist(), lost, x1, alpha) <= omega_objective(pb.tolist(), pa.tolist(), lost, x0, alpha)
        if lost == 0.0:
            r = x0 * pb / (x0 * pb + (1 - x0) * pa)
            y = omega_step(pb.tolist(), pa.tolist(), 0.0, x0, alpha, steps=1)
            assert y == pytest.approx((r.sum() + alpha) / (n + 2 * alpha), rel=1e-12) or y == x0


def test_option_priors_order():
    """snv_option_priors lists the options of snv_options, sorted, with the table's priors."""
    parent = [-1, 0, 1, 1, 3]
    st = [NORMAL, (2, 2), (3, 2), (1, 2), (0, 2)]
    ch, _ = _tree(parent, st)
    O, kinds, P, trunc = snv_option_priors(st, ch, parent, 1, True)
    table, _ = snv_option_table(st, ch, parent, 1, True)
    assert [tuple(o) for o in O] == sorted(table)
    for o, kd, pp in zip(O, kinds, P):
        e = table[tuple(o)]
        assert tuple(kd) == tuple(e[:2]) and tuple(pp) == tuple(e[2:])


# ------------------------------------------------------------- Python vs C++

INSTANCE = os.environ.get("SAPLING_CN_INSTANCE",
                          os.path.join(os.path.dirname(__file__), "..", "..", "instances", "l10s45"))


def _random_tree(bulk, rng, k):
    """A random clone tree with k <= clusters + 1 clones: random parents, the clusters on random clones (each clone
    at least one),
    every copy-number event of the calls on a random clone or absent; lost alleles stay lost."""
    S, C = bulk.num_segments, bulk.cluster.max() + 1
    while True:
        parent = [-1, 0] + [rng.randrange(v) for v in range(2, k)]
        clusters = [set() for _ in range(k)]
        order = list(range(C))
        rng.shuffle(order)
        for j, c in enumerate(order):  # every clone gets a cluster, so it differs from its parent
            clusters[j + 1 if j + 1 < k else rng.randrange(1, k)].add(c)
        cn = [{} for _ in range(k)]
        for s in range(S):
            for b in bulk.cn_events(s):
                v = rng.randrange(1, k + 2)
                if v < k and s not in cn[v]:
                    cn[v][s] = b
        t = Tree(parent, clusters, cn)
        if t.valid(S):
            return t


@pytest.mark.parametrize("prior", ["copy", "none"])
def test_python_cpp_agree(prior):
    pytest.importorskip("fastppm")
    if not os.path.isdir(INSTANCE):
        pytest.skip(f"no instance at {INSTANCE}")
    from sapling.cn.data import load_bulk
    from sapling.cn.grow import _encode, make_scorer, score

    bulk = load_bulk(INSTANCE)
    scorer = make_scorer(bulk, threads=2, prior=prior)
    rng, nr = random.Random(7), np.random.default_rng(7)
    trees = [_random_tree(bulk, rng, rng.randrange(4, 12)) for _ in range(12)]
    u0 = [nr.dirichlet(np.ones(t.k), size=bulk.num_samples) for t in trees]
    loss, lower, us, Ms = scorer.score([_encode(t) for t in trees], u0, 3, 100000, True)
    for j, t in enumerate(trees):
        r = score(bulk, t, u0[j], prior=prior)
        if not np.isfinite(r["loss"]):
            assert not np.isfinite(loss[j])
            continue
        assert np.array_equal(r["M"], Ms[j]), j
        assert r["loss"] == loss[j], (j, r["loss"], loss[j])
        assert r["lower"] == lower[j], (j, r["lower"], lower[j])
