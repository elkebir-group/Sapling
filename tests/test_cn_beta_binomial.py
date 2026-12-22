"""The beta-binomial SNV row loss with a precision zeta_p per sample (decifer2 docs/methods/read-noise-from-heterozygous-
snps.md): grow.bb_row_loss equals fastppm-CN's row loss (CopyNumberADMM::snv_row_loss); the Python reference, the solves
(Instance::precision) and the C++ core (Scorer.set_precision) agree; a precision above 1e100 is the binomial or read-error
loss; the choice of the mutated copy numbers equals brute force; the segment step under the transition prior never raises
the objective at fixed u.

    PYTHONPATH=<fastppm-cn>/build-ws/src:. python -m pytest tests/test_cn_beta_binomial.py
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


def test_python_row_loss_equals_fastppm():
    _need_core()
    import fastppm
    from sapling.cn.grow import bb_row_loss
    rng = np.random.default_rng(3)
    n = 0
    for nu in (0.0, 0.0033, 0.01):
        for s in (2.0, 22.4, 45.0, 1e4):
            for x in (-0.3, -1e-3, 0.0, 1e-4, 0.002, 0.2, 0.5, 0.97, 1.0, 1.001, 1.6):
                for _ in range(4):
                    d = float(rng.integers(0, 400))
                    v = float(rng.integers(0, d + 1))
                    a = float(bb_row_loss(x, v, d, s, nu))
                    b = fastppm._snv_row_loss(x, v, d, s, nu, nu, 0, True)  # vaf_cap (bb_row_loss default)
                    if not np.isfinite(b):
                        assert not np.isfinite(a)
                        continue
                    assert a == pytest.approx(b, rel=1e-11, abs=1e-9)
                    n += 1
    assert n > 300


def test_precision_above_1e100_is_the_binomial_or_read_error_loss():
    """fastppm: precision 1e101 = +inf (binomial / read-error loss); Sapling: resolve_precision(1e101) is None and the
    core with set_precision(1e101) scores bit for bit as without it."""
    _need_core()
    import fastppm
    from sapling.cn.grow import _encode, make_scorer, resolve_precision
    for nu in (0.0, 0.01):
        for x, v, d in ((0.3, 5, 20), (0.01, 0, 30), (0.9, 30, 31)):
            assert fastppm._snv_row_loss(x, v, d, 1e101, nu, nu, 0) == fastppm._snv_row_loss(x, v, d, np.inf, nu, nu, 0)
    assert resolve_precision(1e101, None, 3) is None
    assert resolve_precision([1e101, np.inf], None, 2) is None
    for bulk, trees, u0, rec in _gauss_cases():
        for nu in (0.0, 0.01):
            a = make_scorer(bulk, threads=2, prior="transition", merge_rows=True, error_rate=nu, cn_loss="gaussian",
                            transition=PRM)
            b = make_scorer(bulk, threads=2, prior="transition", merge_rows=True, error_rate=nu, cn_loss="gaussian",
                            transition=PRM)
            b.set_precision(1e101)
            assert b.precision() is None
            for sc in (a, b):
                sc.set_recurrence(rec)
            ta = a.score([_encode(t) for t in trees], list(u0), 3, 100000)
            tb = b.score([_encode(t) for t in trees], list(u0), 3, 100000)
            assert np.array_equal(ta[0], tb[0]) and np.array_equal(ta[1], tb[1])
            assert all(np.array_equal(x, y) for x, y in zip(ta[2], tb[2]))


@pytest.mark.parametrize("nu", [0.0, 0.01])
def test_solver_loss_equals_python_row_loss(nu):
    """grow.solve with a finite precision: the reported loss equals the direct sum of bb_row_loss at its usages plus the
    Gaussian copy-number term (to solver tolerance); merge_rows is off with a finite precision (merged and not merged
    are the same solve, bit for bit)."""
    _need_core()
    from sapling.cn.grow import bb_row_loss, gaussian_cn_loss, score, solve
    checked = 0
    for bulk, trees, u0, rec in _gauss_cases():
        prec = _prec(bulk.num_samples, 1)
        chat = bulk.chat_of("gaussian")
        for t, u in zip(trees, u0):
            r = score(bulk, t, u, prior="copy", error_rate=nu, cn_loss="gaussian", precision=prec)
            if not np.isfinite(r["loss"]):
                continue
            M = np.asarray(r["M"])
            L1, lb1, uu, ok = solve(bulk, t, M, u_init=u, merge_rows=False, error_rate=nu, cn_loss="gaussian",
                                    precision=prec)
            L2, lb2, uu2, _ = solve(bulk, t, M, u_init=u, merge_rows=True, error_rate=nu, cn_loss="gaussian",
                                    precision=prec)
            assert L1 == L2 and lb1 == lb2 and np.array_equal(uu, uu2)
            q = (M @ uu.T) / chat[:, bulk.seg].T                                   # SNVs x samples
            snv = sum(bb_row_loss(q[:, p], bulk.v[:, p], bulk.d[:, p], prec[p], nu).sum() for p in range(bulk.num_samples))
            direct = snv + gaussian_cn_loss(bulk, t.states(bulk.num_segments), uu).sum()
            assert L1 == pytest.approx(direct, rel=1e-6)
            assert lb1 <= L1 + 1e-9 * abs(L1)
            checked += 1
    assert checked >= 6


@pytest.mark.parametrize("nu", [0.0, 0.01])
def test_cpp_equals_python_and_fixed_u_snv_loss(nu):
    """C++ score = grow.score with the same precision (1e-6), and at fixed u, M, omega the core's SNV loss (segment
    losses minus the Gaussian term) = the direct beta-binomial loss plus the prior term (1e-9)."""
    _need_core()
    from sapling.cn.grow import _encode, _groups, bb_row_loss, gaussian_cn_loss, make_scorer, score
    checked = 0
    for bulk, trees, u0, rec in _gauss_cases():
        bulk.groups = _groups(bulk)
        prec = _prec(bulk.num_samples, 2)
        prec[0] = np.inf  # one sample keeps its binomial / read-error rows
        sc = make_scorer(bulk, threads=2, prior="copy", merge_rows=True, error_rate=nu, cn_loss="gaussian", precision=prec)
        sc.set_recurrence(rec)
        assert np.array_equal(sc.precision(), prec)
        chat = bulk.chat_of("gaussian")
        for t, u in zip(trees, u0):
            r = score(bulk, t, u, prior="copy", merge_rows=True, error_rate=nu, cn_loss="gaussian", precision=prec)
            L, _, _ = sc.score([_encode(t)], [u], 3, 100000)
            if not np.isfinite(r["loss"]):
                assert not np.isfinite(L[0])
                continue
            assert L[0] == pytest.approx(r["loss"], rel=1e-6)
            uu, M = r["u"], np.asarray(r["M"], dtype=np.int32)
            om = {k: (list(w) if len(w) == 3 else w[0]) for k, w in r["omega"].items()}
            snv_cpp = sc.segment_losses(_encode(t), uu, 3, M, om).sum() - sc.frac_losses(_encode(t), uu).sum()
            q = (M @ uu.T) / chat[:, bulk.seg].T
            snv = 0.0
            for p in range(bulk.num_samples):
                if np.isfinite(prec[p]):
                    snv += bb_row_loss(q[:, p], bulk.v[:, p], bulk.d[:, p], prec[p], nu).sum()
                elif nu > 0:
                    from sapling.cn.grow import read_counts_loss
                    A, B = read_counts_loss(q[:, p], nu)
                    snv += (bulk.v[:, p] * A + (bulk.d[:, p] - bulk.v[:, p]) * B).sum()
                else:
                    xlog = lambda n, x: np.where(n > 0, n * np.log(np.where(n > 0, x, 1.0)), 0.0)
                    snv -= (xlog(bulk.v[:, p], q[:, p]) + xlog(bulk.d[:, p] - bulk.v[:, p], 1 - q[:, p])).sum()
            assert snv_cpp == pytest.approx(snv + r["prior"], rel=1e-9)
            assert sc.frac_losses(_encode(t), uu) == pytest.approx(gaussian_cn_loss(bulk, t.states(bulk.num_segments), uu),
                                                                   rel=1e-9, abs=1e-12)
            checked += 1
    assert checked >= 8


@pytest.mark.parametrize("nu", [0.0, 0.01])
def test_choice_of_mutated_copy_numbers_equals_brute_force(nu):
    """Python: choose_multiplicities with a finite precision = per SNV the argmin over its options of sum_p
    fastppm-CN's row loss (_snv_row_loss) minus the log prior. C++: segment_losses at fixed u (one round, from the
    uniform omega) = brute-force choice, one omega_step, then the chosen rows' loss plus the prior term."""
    _need_core()
    import fastppm
    from sapling.cn.grow import (_clip, _groups, _initial_omega, _neg_log_prior, _prior_term, _update_omega, _encode,
                                 choose_multiplicities, make_scorer, snv_groups)
    bulk, trees, u0 = _instance_trees(6, seed=5)
    bulk.groups = _groups(bulk)
    prec = _prec(bulk.num_samples, 4)
    chat = bulk.chat
    sc = make_scorer(bulk, threads=2, prior="copy", merge_rows=True, error_rate=nu, precision=prec)
    n = 0
    for t, u in zip(trees, u0):
        options = snv_groups(bulk, t)
        if options is None:
            continue
        omega = _initial_omega(options)
        M, chosen = choose_multiplicities(bulk, t, u, options, omega, nu, chat, prec)
        brute = {}
        L_snv = 0.0
        for key, g in options.items():
            c, s = key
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
                        x += fastppm._snv_row_loss(q, float(bulk.v[i, p]), float(bulk.d[i, p]), float(prec[p]), nu, nu, 0, True)
                    tot.append(x)
                tot = np.asarray(tot) + nlp
                best.append(int(np.argmin(tot)))
                n += 1
            brute[key] = np.asarray(best)
            assert np.array_equal(brute[key], chosen[key])
        # C++ group losses at fixed u, one round: brute-force choice, one omega step, the chosen rows' loss + prior term
        om1 = _update_omega(options, brute, omega, 1.0)
        for key, g in options.items():
            s = key[1]
            for j, i in enumerate(g["idx"]):
                o = g["O"][brute[key][j]]
                for p in range(bulk.num_samples):
                    q = float(o @ u[p]) / chat[p, s]
                    L_snv += fastppm._snv_row_loss(q, float(bulk.v[i, p]), float(bulk.d[i, p]), float(prec[p]), nu, nu, 0, True)
        want = L_snv + _prior_term(bulk, options, brute, om1, 1.0)
        got = sc.segment_losses(_encode(t), u, 1, None, None).sum() - sc.frac_losses(_encode(t), u).sum()
        if np.isfinite(want):
            assert got == pytest.approx(want, rel=1e-9)
    assert n > 100


def test_segment_step_never_raises_the_objective_at_fixed_u_with_a_finite_precision():
    """Transition prior, finite precision: per segment the pass's L_s after <= before and equals segment_losses of the
    returned states; the Search's segment step keeps the full objective from rising."""
    _need_core()
    from sapling.cn.grow import Search, _encode
    bulk, trees, u0 = _instance_trees(6, seed=21)
    prec = _prec(bulk.num_samples, 6)
    srch = Search(bulk, beam=2, workers=2, prior="transition", transition_params=PRM, segment_step="on",
                  cluster_step="on", recurrence="on", doubling="on", doubling_events="on", segment_states="called+normal",
                  m=3, log=None, error_rate=0.01, merge_rows=True, precision=prec)
    sc = srch.scorer
    assert np.array_equal(sc.precision(), prec)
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
        n_steps += 1
    assert n_steps >= 2


def test_precision_option_checks():
    from sapling.cn.grow import resolve_precision
    assert resolve_precision(None, None, 3) is None
    assert np.array_equal(resolve_precision(30.0, None, 3), [30.0, 30.0, 30.0])
    assert np.array_equal(resolve_precision([1.0, 2.0], None, 2), [1.0, 2.0])
    with pytest.raises(ValueError):
        resolve_precision([1.0, 2.0], None, 3)
    with pytest.raises(ValueError):
        resolve_precision(0.0, None, 3)
    with pytest.raises(ValueError):
        resolve_precision("binomial", None, 3)
