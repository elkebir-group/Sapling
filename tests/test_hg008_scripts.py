"""The input directories of the HG008 scripts: an argument, by default an environment variable, else an argument error; no
absolute path of one machine in the tracked files.

    python -m pytest tests/test_hg008_scripts.py
"""
import os
import re
import subprocess
import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).parent.parent
DIRS = {"--decifer2": "DECIFER2_DIR", "--hg008": "HG008_DIR"}
NEEDS = {"hg008_instance.py": (["--out", "OUT"], ["--decifer2"]), "hg008_noise.py": (["--out", "OUT"], ["--decifer2"]),
         "hg008_copy_numbers.py": (["INSTANCE"], ["--decifer2", "--hg008"])}


def _run(script, args, **env):
    e = {k: v for k, v in os.environ.items() if k not in DIRS.values()}
    return subprocess.run([sys.executable, str(ROOT / "scripts" / script), *args], capture_output=True, text=True,
                          env={**e, **env})


@pytest.mark.parametrize("script", sorted(NEEDS))
def test_input_directories(script, tmp_path):
    pytest.importorskip("scipy")
    pytest.importorskip("pandas")
    args, dirs = NEEDS[script]
    args = [str(tmp_path / x) if x in ("OUT", "INSTANCE") else x for x in args]
    r = _run(script, args)
    assert r.returncode == 2 and all(d in r.stderr for d in dirs)
    given = [x for d in dirs for x in (d, str(tmp_path))]
    for r in (_run(script, args + given), _run(script, args, **{DIRS[d]: str(tmp_path) for d in dirs})):
        assert r.returncode == 1 and "usage:" not in r.stderr  # parsed; the empty directory lacks the inputs


def test_no_path_of_one_machine_in_the_tracked_files():
    r = subprocess.run(["git", "ls-files"], cwd=ROOT, capture_output=True, text=True)
    if r.returncode != 0:
        pytest.skip("not a git checkout")
    pat = re.compile(r"/(?:home|Users|mnt)/\w|~/\w")
    bad = []
    for f in r.stdout.splitlines():
        if (ROOT / f).suffix in (".png", ".pdf") or not (ROOT / f).is_file():
            continue
        bad += [f"{f}:{i}" for i, line in enumerate((ROOT / f).read_text().splitlines(), 1) if pat.search(line)]
    assert not bad
