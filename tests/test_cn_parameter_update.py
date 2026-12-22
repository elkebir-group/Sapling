"""What a change of the transition parameters (Search.em_update) leaves behind: the caches that hold losses are cleared.

    PYTHONPATH=<fastppm-cn>/build/src:. python -m pytest tests/test_cn_parameter_update.py
"""
import numpy as np

from sapling.cn import transition as tm
from test_cn_doubling_step import PRM, _bulk, _repair_cases, _search, _uniform


def _local_optimum(**kw):
    """A Search and a tree that its polish ended on with a sweep of every move that found none."""
    bulk = _bulk()
    t = _repair_cases()[0]
    srch = _search(bulk, doubling_search="off", **kw)
    r = srch._map([(t, _uniform(bulk, t))])[0]
    x = srch.polish(t, r[2], r[0], r[1], log=False, ctx="polish-grow")
    assert srch.is_local_opt(x[0], x[1])
    return srch, x


def test_new_parameters_make_every_local_optimum_unknown():
    """The final polish is skipped for a local optimum (is_local_opt); after em_update the objective is another one, so
    the tree has to be polished again. kappa stays: it depends on the rows of the solve, not on the prior."""
    srch, x = _local_optimum()
    srch._cache = {"tree": "scored with the old parameters"}
    kappa = dict(srch._kappa)
    assert kappa
    old = srch.tparams
    srch.em_update(x[0])
    assert srch.tparams != old
    assert not srch.is_local_opt(x[0], x[1])
    assert srch._cache == {}
    assert srch._kappa.keys() == kappa.keys() and all(np.array_equal(srch._kappa[k], kappa[k]) for k in kappa)


def test_unchanged_parameters_keep_the_local_optima():
    srch, x = _local_optimum()
    srch.em_update(x[0])
    srch._local_opt[x[0].key()] = np.array(x[1])
    old = srch.tparams
    srch.em_update(x[0])  # the same counts again
    assert srch.tparams == old and srch.is_local_opt(x[0], x[1])


def test_kappa_of_a_solve_does_not_depend_on_the_transition_parameters():
    """The predicted penalty factor and the usages of a score are the same bit for bit under other parameters."""
    from sapling.cn.grow import _encode
    bulk = _bulk()
    srch = _search(bulk)
    trees = _repair_cases()
    enc, us = [_encode(t) for t in trees], [_uniform(bulk, t) for t in trees]
    a = srch.scorer.score_ex(enc, us)
    srch.scorer.set_transition(True, *tm.Params(0.3, 0.2, 0.6, 0.4).tuple())
    b = srch.scorer.score_ex(enc, us)
    assert PRM.tuple() != (0.3, 0.2, 0.6, 0.4) and not np.array_equal(a["loss"], b["loss"])
    assert np.array_equal(a["kappa"], b["kappa"], equal_nan=True)
    assert all(np.array_equal(x, y) for x, y in zip(a["u"], b["u"]))
