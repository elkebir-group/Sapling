"""precision_mode "effective": the overdispersed SNV row loss in a mergeable form. Each SNV row (i, p) keeps the binomial /
read-error loss on the effective counts (k_ip v_ip, k_ip d_ip), k_ip = 1 / (1 + (d_ip - 1) / (zeta_p + 1)); the loss is
linear in the reads, so merged rows (sums of k v, k d) are exact and the "v A + (d - v) B" shortcut holds everywhere.
Tests: fastppm-CN's identity w L(v, d) = L(w v, w d) on the build in use; a precision above 1e100 (k = 1 exactly) is
bit-identical to no precision; merged = unmerged; C++ = Python; the choice of the mutated copy numbers = brute force;
the segment step never raises the objective at fixed u.

    PYTHONPATH=<fastppm-cn>/build-ws/src:. python -m pytest tests/test_cn_effective_counts.py
"""
import numpy as np
import pytest

from sapling.cn import transition as tm
from test_cn_doubling import _instance_trees
from test_cn_gaussian import _cases as _gauss_cases

PRM = tm.Params(gamma_plus=0.04, gamma_minus=0.03, xi=0.3, gamma_d=0.2)


def _need_core():
    pytest.importorskip("fastppm")
    pytest.importorskip("sapling.cn._core")


def _prec(P, seed=0):
    return np.random.default_rng(seed).uniform(8.0, 60.0, size=P)


def test_effective_counts_scale():
    _need_core()
    from sapling.cn.data import effective_counts
    bulk, _, _ = _instance_trees(1, seed=3)
    z = _prec(bulk.num_samples, 1)
    z[0] = np.inf
    e = effective_counts(bulk, z)
    k = 1.0 / (1.0 + (bulk.d - 1.0) / (z[None, :] + 1.0))
    k[:, 0] = 1.0
    assert np.array_equal(e.count_scale, k)
    assert np.array_equal(e.v, k * bulk.v) and np.array_equal(e.d, k * bulk.d)
    assert np.array_equal(e.v[:, 0], bulk.v[:, 0])
    assert e.precision is None and np.array_equal(e.effective_precision, z)
    assert np.all(e.v <= e.d) and np.all(e.v >= 0)
    # the variance of the beta-binomial: d p (1 - p) (1 + (d - 1) / (zeta + 1)); of the binomial on (k v, k d) in units of
    # the original reads: (d / k) p (1 - p) ... i.e. the effective depth k d = d / inflation
    infl = 1.0 + (bulk.d[:, 1:] - 1.0) / (z[None, 1:] + 1.0)
    assert np.allclose(e.d[:, 1:] * infl, bulk.d[:, 1:])
    with pytest.raises(ValueError):
        effective_counts(e, z)  # already effective
    with pytest.raises(ValueError):
        effective_counts(bulk, z[:-1])


def test_fastppm_row_loss_is_linear_in_the_reads():
    """On the fastppm-CN build in use: the binomial and read-error row losses take real-valued reads and
    w L(x; v, d) = L(x; w v, w d); a row weight w solves exactly as the scaled reads (commit a725ea1)."""
    _need_core()
    import fastppm
    rng = np.random.default_rng(7)
    n = 0
    for nu in (0.0, 0.0033, 0.01):
        for x in (0.0, 1e-4, 0.002, 0.2, 0.5, 0.97, 1.0) + ((-0.2, 1.3) if nu > 0 else ()):
            for _ in range(6):
                d = float(rng.integers(1, 400))
                v = float(rng.integers(0, d + 1))
                w = float(rng.uniform(0.05, 1.0))
                a = w * fastppm._snv_row_loss(x, v, d, np.inf, nu, nu, 0)
                b = fastppm._snv_row_loss(x, w * v, w * d, np.inf, nu, nu, 0)
                if not np.isfinite(a):
                    assert not np.isfinite(b)
                    continue
                assert b == pytest.approx(a, rel=1e-12, abs=1e-12)
                n += 1
    assert n > 100
    # a solve with row_weight w = the solve with reads (w v, w d), bit for bit
    bulk, trees, u0 = _instance_trees(3, seed=9)
    from sapling.cn.grow import snv_groups, choose_multiplicities, _groups
    bulk.groups = _groups(bulk)
    for t, u in zip(trees, u0):
        opts = snv_groups(bulk, t)
        if opts is None:
            continue
        M, _ = choose_multiplicities(bulk, t, u, opts)
        w = rng.uniform(0.1, 1.0, size=len(bulk.seg))
        st = t.states(bulk.num_segments)
        for nu in (0.0, 0.01):
            kw = dict(parent=t.parent, states=st, multiplicity=np.ascontiguousarray(M, dtype=np.int32),
                      segment=np.ascontiguousarray(bulk.seg, dtype=np.int32),
                      state_fractions=[[(x, y, float(m)) for (x, y), m in bulk.mu[0][s].items()] for s in range(bulk.num_segments)],
                      mean_copy_number=bulk.chat[0].tolist(), error_rate=[nu] if nu > 0 else None)
            r1 = fastppm.regress_copy_number(variant=bulk.v[:, 0].astype(float), total=bulk.d[:, 0].astype(float),
                                             row_weight=w.tolist(), **kw)
            r2 = fastppm.regress_copy_number(variant=w * bulk.v[:, 0], total=w * bulk.d[:, 0], **kw)
            assert r1["loss"] == r2["loss"] and r1["usages"] == r2["usages"]


@pytest.mark.parametrize("nu", [0.0, 0.01])
def test_effective_at_huge_precision_is_bit_identical(nu):
    """zeta above 1e100: effective_counts has k = 1 exactly and every output of the core (score, score_ex,
    segment_losses, frac_losses, segment_tm_pass) and of the Python reference is bit-identical to no precision; the
    Search with precision 1e101 and precision_mode "effective" is the Search without a precision. zeta = 1e99 (finite,
    so the effective path runs) gives k = 1.0 in floating point and the same identity."""
    _need_core()
    from sapling.cn.data import effective_counts
    from sapling.cn.grow import Search, _encode, make_scorer, score
    for bulk, trees, u0, rec in _gauss_cases():
        P = bulk.num_samples
        for z in (np.full(P, 1e101), np.full(P, 1e99)):
            e = effective_counts(bulk, z)
            assert np.all(e.count_scale == 1.0) and np.array_equal(e.v, bulk.v) and e.v.dtype == float
            outs = []
            for b, kw in ((bulk, {}), (bulk, dict(precision=z, precision_mode="effective")), (e, {})):
                sc = make_scorer(b, threads=2, prior="transition", merge_rows=True, error_rate=nu, cn_loss="gaussian",
                                 transition=PRM, **kw)
                assert sc.precision() is None
                sc.set_recurrence(rec)
                encs = [_encode(t) for t in trees]
                L, lb, uu = sc.score(encs, list(u0), 3, 100000)
                ex = sc.score_ex(encs, list(u0), 3, 100000, None, None, 0, True)
                sl = [sc.segment_losses(x, y, 3, None, None) for x, y in zip(encs, uu)]
                fl = [sc.frac_losses(x, y) for x, y in zip(encs, uu)]
                py = [score(b, t, y, prior="transition", merge_rows=True, error_rate=nu, cn_loss="gaussian",
                            transition=PRM, **kw)["loss"] for t, y in zip(trees[:3], u0[:3])]
                outs.append((L, lb, uu, ex["loss"], ex["u"], ex["M"], sl, fl, py))
            for o in outs[1:]:
                for x, y in zip(outs[0], o):
                    if isinstance(x, list):
                        assert len(x) == len(y) and all(np.array_equal(a, c) for a, c in zip(x, y))
                    else:
                        assert np.array_equal(x, y)
    bulk, trees, u0 = _instance_trees(4, seed=21)
    srch = [Search(bulk, beam=2, workers=2, prior="transition", transition_params=PRM, segment_step="on", log=None,
                   error_rate=nu, merge_rows=True, **kw)
            for kw in ({}, dict(precision=1e101, precision_mode="effective"))]
    assert srch[1].precision is None and srch[1].effective_precision is None
    ra = srch[0]._map([(srch[0]._with_dev(t), u) for t, u in zip(trees, u0)])
    rb = srch[1]._map([(srch[1]._with_dev(t), u) for t, u in zip(trees, u0)])
    for x, y in zip(ra, rb):
        assert x[0] == y[0] and x[1] == y[1] and np.array_equal(x[2], y[2])


@pytest.mark.parametrize("nu", [0.0, 0.01])
def test_merged_equals_unmerged(nu):
    """Effective counts: the loss of a merged row is the sum of its SNVs' losses (rel 1e-12, at any VAF), and merged and
    unmerged solves report the loss of the unmerged rows at their usages (rel 1e-9), reach the same optimum to the solver
    tolerance and each lower bound is below the other's loss.""" 
    _need_core()
    import fastppm
    from sapling.cn.data import effective_counts
    from sapling.cn.grow import gaussian_cn_loss, merged_rows, read_counts_loss, score, solve
    checked = 0
    for bulk, trees, u0, rec in _gauss_cases():
        prec = _prec(bulk.num_samples, 3)
        e = effective_counts(bulk, prec)
        chat = bulk.chat_of("gaussian")
        for t, u in zip(trees, u0):
            r = score(bulk, t, u, prior="copy", error_rate=nu, cn_loss="gaussian", precision=prec,
                      precision_mode="effective")
            if not np.isfinite(r["loss"]):
                continue
            M = np.asarray(r["M"])
            row_of, rseg, rM, cnt = merged_rows(np.asarray(bulk.seg, dtype=np.int32), M)
            for p in range(bulk.num_samples):
                q = (rM @ r["u"][p]) / chat[p, rseg]
                Vm, Dm = np.zeros(len(rseg)), np.zeros(len(rseg))
                np.add.at(Vm, row_of, e.v[:, p])
                np.add.at(Dm, row_of, e.d[:, p])
                for j in range(len(rseg)):
                    whole = fastppm._snv_row_loss(float(q[j]), Vm[j], Dm[j], np.inf, nu, nu, 0)
                    parts = sum(fastppm._snv_row_loss(float(q[j]), float(e.v[i, p]), float(e.d[i, p]), np.inf, nu, nu, 0)
                                for i in np.flatnonzero(row_of == j))
                    if np.isfinite(whole):
                        assert whole == pytest.approx(parts, rel=1e-12, abs=1e-12)
            out = []
            eps = 1e-3
            for mr in (False, True):
                L, lb, uu, ok = solve(bulk, t, M, eps=eps, u_init=u, merge_rows=mr, error_rate=nu, cn_loss="gaussian",
                                      precision=prec, precision_mode="effective")
                q = (M @ uu.T) / chat[:, bulk.seg].T
                A, B = read_counts_loss(q, nu)
                direct = (e.v * A + (e.d - e.v) * B).sum() + gaussian_cn_loss(bulk, t.states(bulk.num_segments), uu).sum()
                assert L == pytest.approx(direct, rel=1e-9)
                assert lb <= L + 1e-9 * abs(L)
                out.append((L, lb))
            # the same problem (as test_cn_speedups.test_merged_rows_same_optimum): optimal losses within the solver
            # tolerance, each lower bound below the other's loss
            (a, la), (b, lb_) = out
            assert abs(a - b) <= 2 * eps * bulk.num_samples + 1e-6 * abs(a)
            assert lb_ <= a + 1e-6 * abs(a) and la <= b + 1e-6 * abs(a)
            checked += 1
    assert checked >= 6


@pytest.mark.parametrize("nu", [0.0, 0.01])
def test_cpp_equals_python_and_fixed_u_snv_loss(nu):
    """C++ score (effective counts, merged rows) = grow.score (1e-6), and at fixed u, M, omega the core's SNV loss
    (segment losses minus the Gaussian term) = sum of v A + (d - v) B on the effective counts plus the prior term
    (1e-9); one sample with zeta = +inf (k = 1)."""
    _need_core()
    from sapling.cn.data import effective_counts
    from sapling.cn.grow import _encode, _groups, gaussian_cn_loss, make_scorer, read_counts_loss, score
    checked = 0
    for bulk, trees, u0, rec in _gauss_cases():
        bulk.groups = _groups(bulk)
        prec = _prec(bulk.num_samples, 2)
        prec[0] = np.inf
        e = effective_counts(bulk, prec)
        sc = make_scorer(bulk, threads=2, prior="copy", merge_rows=True, error_rate=nu, cn_loss="gaussian",
                         precision=prec, precision_mode="effective")
        sc.set_recurrence(rec)
        assert sc.precision() is None
        chat = bulk.chat_of("gaussian")
        for t, u in zip(trees, u0):
            r = score(bulk, t, u, prior="copy", merge_rows=True, error_rate=nu, cn_loss="gaussian", precision=prec,
                      precision_mode="effective")
            L, _, _ = sc.score([_encode(t)], [u], 3, 100000)
            if not np.isfinite(r["loss"]):
                assert not np.isfinite(L[0])
                continue
            assert L[0] == pytest.approx(r["loss"], rel=1e-6)
            uu, M = r["u"], np.asarray(r["M"], dtype=np.int32)
            om = {k: (list(w) if len(w) == 3 else w[0]) for k, w in r["omega"].items()}
            snv_cpp = sc.segment_losses(_encode(t), uu, 3, M, om).sum() - sc.frac_losses(_encode(t), uu).sum()
            q = (M @ uu.T) / chat[:, bulk.seg].T
            if nu > 0:
                A, B = read_counts_loss(q, nu)
                snv = (e.v * A + (e.d - e.v) * B).sum()
            else:
                xlog = lambda n, x: np.where(n > 0, n * np.log(np.where(n > 0, x, 1.0)), 0.0)
                snv = -(xlog(e.v, q) + xlog(e.d - e.v, 1 - q)).sum()
            assert snv_cpp == pytest.approx(snv + r["prior"], rel=1e-9)
            assert sc.frac_losses(_encode(t), uu) == pytest.approx(gaussian_cn_loss(bulk, t.states(bulk.num_segments), uu),
                                                                   rel=1e-9, abs=1e-12)
            checked += 1
    assert checked >= 8


@pytest.mark.parametrize("nu", [0.0, 0.01])
def test_choice_of_mutated_copy_numbers_equals_brute_force(nu):
    """Python: choose_multiplicities (effective) = per SNV the argmin over its options of sum_p fastppm-CN's row loss on
    (k v, k d) minus the log prior. C++: segment_losses at fixed u (one round) = brute-force choice, one omega step, the
    chosen rows' loss plus the prior term."""
    _need_core()
    import fastppm
    from sapling.cn.data import effective_counts
    from sapling.cn.grow import (_clip, _groups, _initial_omega, _neg_log_prior, _prior_term, _update_omega, _encode,
                                 choose_multiplicities, make_scorer, snv_groups)
    bulk, trees, u0 = _instance_trees(6, seed=5)
    bulk.groups = _groups(bulk)
    prec = _prec(bulk.num_samples, 4)
    e = effective_counts(bulk, prec)
    chat = bulk.chat
    sc = make_scorer(bulk, threads=2, prior="copy", merge_rows=True, error_rate=nu, precision=prec,
                     precision_mode="effective")
    n = 0
    for t, u in zip(trees, u0):
        options = snv_groups(bulk, t)
        if options is None:
            continue
        omega = _initial_omega(options)
        M, chosen = choose_multiplicities(bulk, t, u, options, omega, nu, chat, prec, precision_mode="effective")
        brute, L_snv = {}, 0.0
        for key, g in options.items():
            s = key[1]
            nlp = _neg_log_prior(g, omega[key])
            best = []
            for i in g["idx"]:
                tot = []
                for o in g["O"]:
                    x = 0.0
                    for p in range(bulk.num_samples):
                        q = float(o @ u[p]) / chat[p, s]
                        if nu <= 0:
                            q = float(_clip(q))
                        x += fastppm._snv_row_loss(q, float(e.v[i, p]), float(e.d[i, p]), np.inf, nu, nu, 0)
                    tot.append(x)
                tot = np.asarray(tot) + nlp
                best.append(int(np.argmin(tot)))
                n += 1
            brute[key] = np.asarray(best)
            assert np.array_equal(brute[key], chosen[key])
        om1 = _update_omega(options, brute, omega, 1.0)
        for key, g in options.items():
            s = key[1]
            for j, i in enumerate(g["idx"]):
                o = g["O"][brute[key][j]]
                for p in range(bulk.num_samples):
                    q = float(o @ u[p]) / chat[p, s]
                    if nu <= 0:
                        q = float(_clip(q))
                    L_snv += fastppm._snv_row_loss(q, float(e.v[i, p]), float(e.d[i, p]), np.inf, nu, nu, 0)
        want = L_snv + _prior_term(bulk, options, brute, om1, 1.0)
        got = sc.segment_losses(_encode(t), u, 1, None, None).sum() - sc.frac_losses(_encode(t), u).sum()
        if np.isfinite(want):
            assert got == pytest.approx(want, rel=1e-9)
    assert n > 100


def test_segment_step_never_raises_the_objective_at_fixed_u():
    """Transition prior, effective counts: per segment the pass's L_s after <= before and equals segment_losses of the
    returned states; the Search's segment and cluster steps keep the objective from rising; merge_rows stays on and the
    Search sees only effective counts."""
    _need_core()
    from sapling.cn.grow import Search, _encode
    bulk, trees, u0 = _instance_trees(6, seed=21)
    prec = _prec(bulk.num_samples, 6)
    srch = Search(bulk, beam=2, workers=2, prior="transition", transition_params=PRM, segment_step="on",
                  cluster_step="on", recurrence="on", doubling="on", doubling_events="on", segment_states="called+normal",
                  m=3, log=None, error_rate=0.01, merge_rows=True, precision=prec, precision_mode="effective")
    sc = srch.scorer
    assert sc.precision() is None and srch.precision is None and srch.merge_rows
    assert srch.bulk.count_scale is not None and np.array_equal(srch.effective_precision, prec)
    assert not np.array_equal(srch.bulk.v, bulk.v)
    n_steps = 0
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
        t3, u3, l3, lo3, kept3 = srch.cluster_step(t2, u2, l2, lo2, log=False)
        assert l3 <= l2
        n_steps += 1
    assert n_steps >= 2


def test_precision_mode_checks():
    _need_core()
    from sapling.cn.grow import _effective_of
    bulk, _, _ = _instance_trees(1, seed=3)
    with pytest.raises(ValueError):
        _effective_of(bulk, 30.0, "approx")
    b, p = _effective_of(bulk, None, "effective")  # no precision: nothing to scale
    assert b is bulk and p is None
    b, p = _effective_of(bulk, 30.0, "exact")
    assert b is bulk and p == 30.0
