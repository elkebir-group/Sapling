"""The read-error loss in Sapling-CN (error_rate nu > 0; cpp/core.cpp, sapling.cn.grow): the multiplicity choice and
the solves use fastppm-CN's SNV row loss, a read shows the variant with probability t = nu + (1 - 2 nu) VAF and -log
is continued below nu by its tangent.

    PYTHONPATH=<fastppm-cn>/build-ws/src:. python -m pytest tests/test_cn_read_error.py

Needs the fastppm module (with error_rate and _snv_row_loss), the built core and, for the tests on an instance, the
instance in SAPLING_CN_INSTANCE (default ../instances/l10s45); those are skipped without it.
"""
import json
import math
import os
import random

import numpy as np
import pytest

from test_cn_prior import INSTANCE, _random_tree

NU = 0.01  # larger than a real rate (HG008: ~3e-3), so that it changes the choices


def _setup(n_trees=10, seed=7):
    pytest.importorskip("fastppm")
    if not os.path.isdir(INSTANCE):
        pytest.skip(f"no instance at {INSTANCE}")
    from sapling.cn.data import load_bulk
    bulk = load_bulk(INSTANCE)
    rng, nr = random.Random(seed), np.random.default_rng(seed)
    trees = [_random_tree(bulk, rng, rng.randrange(4, 12)) for _ in range(n_trees)]
    u0 = [nr.dirichlet(np.ones(t.k), size=bulk.num_samples) for t in trees]
    return bulk, trees, u0


def _two_clones(v, d):
    """One segment with the call (1, 0) at fraction 1 (hat c = 1), the SNVs with reads (v, d) on the edge into the
    one tumor clone, which carries the change (1, 1) -> (1, 0): every SNV has the multiplicities (0, 1)."""
    from sapling.cn.data import Bulk
    from sapling.cn.tree import Tree
    n = len(v)
    bulk = Bulk(v=np.array(v)[:, None], d=np.array(d)[:, None], seg=np.zeros(n, int), mu=[[{(1, 0): 1.0}]],
                snv_ids=np.arange(n), segment_ids=np.array([0]), cluster=np.zeros(n, int))
    return bulk, Tree([-1, 0], [set(), {0}], [{}, {0: (1, 0)}])


def test_row_loss_is_fastppms():
    """v A + (d - v) B of read_counts_loss is fastppm-CN's read-error row loss, at every VAF (also outside [0, 1])."""
    fastppm = pytest.importorskip("fastppm")
    from sapling.cn.grow import read_counts_loss
    q = np.array([-0.3, 0.0, 1e-4, 0.002, 0.3, 0.5, 0.97, 0.999, 1.0, 1.2])
    A, B = read_counts_loss(q, NU)
    for v, d in ((0, 10), (3, 10), (10, 10), (7, 31)):
        for j, x in enumerate(q.tolist()):
            ref = fastppm._snv_row_loss(x, v, d, math.inf, NU, NU, 0, True)  # vaf_cap (read_counts_loss default)
            assert math.isclose(v * A[j] + (d - v) * B[j], ref, rel_tol=1e-14, abs_tol=1e-12), (v, d, x)


def test_vaf_one_with_reference_reads_is_finite():
    """An SNV row with reference reads at VAF 1 (or above) has a finite loss with nu > 0: in the choice, and in
    fastppm-CN with its frequencies pinned there (infinite with nu = 0: the pins are infeasible)."""
    fastppm = pytest.importorskip("fastppm")
    from sapling.cn.grow import read_counts_loss
    A, B = read_counts_loss(np.array([1.0, 1.5]), NU)
    assert np.all(np.isfinite(A)) and np.all(np.isfinite(B))
    assert B[0] == pytest.approx(-math.log(NU))
    kw = dict(parent=[-1, 0], states=[[(1, 1), (1, 0)]], multiplicity=np.array([[0, 1]], dtype=np.int32),
              segment=np.array([0], dtype=np.int32), variant=np.array([5], dtype=np.int32),
              total=np.array([10], dtype=np.int32), state_fractions=[[(1, 0, 1.0)]], mean_copy_number=[1.0],
              node_penalty=[(1, 1.0, 1.0)], exact_pins=True)
    r0 = fastppm.regress_copy_number(**kw)
    r1 = fastppm.regress_copy_number(**kw, error_rate=[NU])
    assert not np.isfinite(r0["loss"])
    assert np.isfinite(r1["loss"])
    # the pinned usages (0, 1): the row loss of t = 1 - nu, and no error on the calls
    assert r1["loss"] == pytest.approx(-5 * math.log(1 - NU) - 5 * math.log(NU), rel=1e-9)


def test_vaf_cap_holds_the_variant_term_above_one():
    """vaf_cap: v log t of a VAF q > 1 counts as at t = 1 - nu, the reference term is unchanged and so is every row with
    q <= 1. A tree with two mutated copies where one is measured (q = 2) then gains nothing over VAF 1, in the core as in
    Python; without the cap its loss is negative."""
    pytest.importorskip("fastppm")
    from sapling.cn.data import Bulk
    from sapling.cn.grow import _encode, make_scorer, read_counts_loss, score
    from sapling.cn.tree import Tree
    q = np.array([0.0, 0.4, 1.0, 1.5, 2.0])
    (A1, B1), (A0, B0) = read_counts_loss(q, NU), read_counts_loss(q, NU, vaf_cap=False)
    assert np.array_equal(B1, B0) and np.array_equal(A1[:3], A0[:3])
    assert A1[3] == A1[4] == A1[2] == pytest.approx(-math.log(1 - NU)) and A0[4] < A0[3] < 0
    v = 50
    bulk = Bulk(v=np.array([[v]]), d=np.array([[v]]), seg=np.zeros(1, int), mu=[[{(1, 0): 1.0}]], snv_ids=np.arange(1),
                segment_ids=np.array([0]), cluster=np.zeros(1, int))
    t = Tree([-1, 0, 1], [set(), {0}, set()], [{}, {0: (1, 0)}, {}], [None, None, 0])  # (2, 0) in the doubled clone
    u = np.array([[0.0, 0.0, 1.0]])
    M = np.array([[0, 1, 2]])
    got = {}
    for cap in (True, False):
        got[cap] = score(bulk, t, u, M=M, prior="none", error_rate=NU, vaf_cap=cap)["loss"]
        r = score(bulk, t, u, prior="none", error_rate=NU, vaf_cap=cap)
        L = make_scorer(bulk, threads=1, prior="none", error_rate=NU, vaf_cap=cap).score([_encode(t)], [u], 3, 100000)[0]
        assert L[0] == r["loss"]
    assert got[True] >= -v * math.log(1 - NU) - 1e-6 and got[False] < 0


def test_screens_finite_from_vaf_one():
    """The core's screens of a tree started at VAF 1, with an SNV whose reads pull the VAF above 1 next to one
    with reference reads: finite at every iteration limit with nu > 0, and the Python reference agrees."""
    pytest.importorskip("fastppm")
    from sapling.cn.grow import _encode, make_scorer, score
    bulk, t = _two_clones([1000, 1], [1000, 10])
    for merge in (False, True):
        sc = make_scorer(bulk, threads=1, prior="none", merge_rows=merge, error_rate=NU)
        for it in (1, 2, 10, 100000):
            loss, lower, _ = sc.score([_encode(t)], [np.array([[0.0, 1.0]])], 1, it)
            assert np.isfinite(loss[0]), (merge, it)
        r = score(bulk, t, np.array([[0.0, 1.0]]), prior="none", merge_rows=merge, error_rate=NU)
        loss, lower, _ = sc.score([_encode(t)], [np.array([[0.0, 1.0]])], 3, 100000)
        assert r["loss"] == loss[0] and r["lower"] == lower[0]


@pytest.mark.parametrize("merge", [False, True])
@pytest.mark.parametrize("prior", ["copy", "none"])
def test_python_cpp_agree_read_error(prior, merge):
    """With nu > 0 the Python reference (grow.score) and the C++ core agree bit for bit (multiplicities, loss,
    lower bound; a tree with an SNV whose best options tie: to 1e-9), with and without merged rows; and nu changes the result."""
    from sapling.cn.grow import _encode, make_scorer, score
    bulk, trees, u0 = _setup(10, seed=7)
    scorer = make_scorer(bulk, threads=2, prior=prior, merge_rows=merge, error_rate=NU)
    loss, lower, us, Ms = scorer.score([_encode(t) for t in trees], u0, 3, 100000, True)
    base = make_scorer(bulk, threads=2, prior=prior, merge_rows=merge).score([_encode(t) for t in trees], u0, 3, 100000)[0]
    assert np.isfinite(loss).sum() >= 5
    assert not np.array_equal(loss, base)
    ties = 0
    for j, t in enumerate(trees):
        r = score(bulk, t, u0[j], prior=prior, merge_rows=merge, error_rate=NU)
        if not np.isfinite(r["loss"]):
            assert not np.isfinite(loss[j])
            continue
        if not np.array_equal(r["M"], Ms[j]):
            # only where the two options tie: they differ on clones without usage, so that the SNV's VAFs are equal and
            # the choice is made by the rounding of the sums; both solves then have the same optimum
            for i in np.flatnonzero((r["M"] != np.asarray(Ms[j])).any(axis=1)):
                dy = us[j] @ (np.asarray(r["M"][i], dtype=float) - np.asarray(Ms[j][i], dtype=float))
                assert np.abs(dy).max() < 1e-9, (j, i)
            assert r["loss"] == pytest.approx(loss[j], rel=1e-9), j
            ties += 1
            continue
        assert r["loss"] == loss[j], (j, r["loss"], loss[j])
        assert r["lower"] == lower[j], (j, r["lower"], lower[j])
    assert ties <= 1


def test_nu_zero_is_the_binomial():
    """error_rate 0 (the default) is the binomial loss: the same scores as a scorer without the argument."""
    from sapling.cn.grow import _encode, make_scorer
    bulk, trees, u0 = _setup(6, seed=3)
    enc = [_encode(t) for t in trees]
    a = make_scorer(bulk, threads=2, prior="copy", merge_rows=True).score(enc, u0, 3, 100000, True)
    b = make_scorer(bulk, threads=2, prior="copy", merge_rows=True, error_rate=0.0).score(enc, u0, 3, 100000, True)
    assert np.array_equal(a[0], b[0]) and np.array_equal(a[1], b[1])
    assert all((x is None and y is None) or np.array_equal(x, y) for x, y in zip(a[3], b[3]))


def test_merged_rows_same_optimum_read_error():
    """With nu > 0, for fixed multiplicities merged and unmerged rows are the same problem (the read-error loss is
    linear in the reads at one probability): the same optimal loss, each lower bound below the other's loss."""
    from sapling.cn.grow import _encode, make_scorer, solve
    bulk, trees, u0 = _setup(8, seed=11)
    _, _, _, Ms = make_scorer(bulk, threads=2, prior="none", error_rate=NU).score([_encode(t) for t in trees], u0, 3,
                                                                                  100000, True)
    eps, n = 1e-3, 0
    for j, t in enumerate(trees):
        if Ms[j] is None:
            continue
        a = solve(bulk, t, Ms[j], eps=eps, u_init=u0[j], error_rate=NU)
        b = solve(bulk, t, Ms[j], eps=eps, u_init=u0[j], merge_rows=True, error_rate=NU)
        tol = 2 * eps * bulk.num_samples + 1e-6 * abs(a[0])
        assert abs(a[0] - b[0]) <= tol, (j, a[0], b[0])
        assert a[1] <= b[0] + 1e-6 * abs(a[0]) and b[1] <= a[0] + 1e-6 * abs(a[0]), j
        n += 1
    assert n >= 4


def test_resolve_error_rate(tmp_path):
    """--read-error: a number, or auto (noise.json's error_rate, else 0)."""
    from sapling.cn.grow import resolve_error_rate
    assert resolve_error_rate("auto", tmp_path) == 0.0
    assert resolve_error_rate("0.002", tmp_path) == 0.002
    (tmp_path / "noise.json").write_text(json.dumps({"error_rate": 0.00334}))
    assert resolve_error_rate("auto", tmp_path) == 0.00334
    assert resolve_error_rate("0", tmp_path) == 0.0
    with pytest.raises(ValueError):
        resolve_error_rate("0.5", tmp_path)
