"""The read-error filters of scripts/hg008_instance.py (--snv-filter binom).

    python -m pytest tests/test_hg008_instance.py
"""
import argparse
import importlib.util
import json
import subprocess
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

SCRIPT = Path(__file__).parent.parent / "scripts" / "hg008_instance.py"


def _module():
    pytest.importorskip("scipy")
    spec = importlib.util.spec_from_file_location("hg008_instance", SCRIPT)
    m = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(m)
    return m


def test_binom_needs_noise(tmp_path):
    r = subprocess.run([sys.executable, str(SCRIPT), "--decifer2", str(tmp_path), "--out", str(tmp_path / "out"),
                        "--snv-filter", "binom"], capture_output=True, text=True)
    assert r.returncode == 2 and "--noise" in r.stderr and "Traceback" not in r.stderr
    assert not (tmp_path / "out").exists()


def _filters(tmp_path, clonal):
    """binom_filters on six SNVs present in every sample; the calls of the colonies are clonal or not."""
    m = _module()
    (tmp_path / "noise.json").write_text(json.dumps(dict(error_rate=0.001)))
    n, P = 6, len(m.SAMPLES)
    keys = pd.DataFrame(dict(chrom="chr1", pos=np.arange(n), ref="A", alt="C"))
    nrm = keys.assign(alt_count=0, depth=50)
    V, D = np.full((n, P), 25), np.full((n, P), 50)
    V[0, m.SAMPLES.index("SC6")] = V[0, m.SAMPLES.index("SC9")] = 5  # intermediate in two colonies
    mu = {(0, s): ({(1, 1): 1.0} if clonal else {(1, 1): 0.6, (2, 1): 0.4}) for s in m.SAMPLES}
    keep, steps = np.ones(n, bool), {}

    def step(name, bad):
        steps[name.split()[0]] = int((keep & bad).sum())
        keep[:] = keep & ~bad
    a = argparse.Namespace(noise=str(tmp_path / "noise.json"), alpha=0.05)
    tab = m.binom_filters(a, step, lambda: keep.copy(), nrm, V, D, np.zeros(n, int), mu, keys)
    return keep, steps, tab


def test_no_snv_to_test_for_rule_3(tmp_path, capsys):
    """No SNV with a clonal call in two colonies: rule 3 is skipped with a note, the table keeps its columns."""
    keep, steps, tab = _filters(tmp_path, clonal=False)
    assert keep.all() and "intermediate" not in steps
    assert "rule 3 skipped" in capsys.readouterr().out
    _, _, full = _filters(tmp_path, clonal=True)
    assert list(tab.columns) == list(full.columns)
    assert (tab.n_intermediate_colonies == 0).all() and (tab["drop"] == "").all()


def test_rule_3_drops_an_snv_intermediate_in_two_colonies(tmp_path):
    keep, steps, tab = _filters(tmp_path, clonal=True)
    assert keep.tolist() == [False] + [True] * 5 and steps["intermediate"] == 1
    assert tab["drop"][0] == "intermediate"
