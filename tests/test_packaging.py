"""The Python package: its parts and dependencies, and the messages when the compiled parts of Sapling-CN are missing.

    python -m pytest tests/test_packaging.py
"""
import re
import subprocess
import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).parent.parent


def test_packages_and_dependencies():
    setuptools = pytest.importorskip("setuptools")
    found = setuptools.find_packages(str(ROOT))
    assert {"sapling", "sapling.cn"} <= set(found)
    assert not [p for p in found if p.split(".")[0] != "sapling"]
    assert '"scipy"' in re.search(r"install_requires=\[(.*?)\]", (ROOT / "setup.py").read_text(), re.S).group(1)


def _import(module, missing, setup=""):
    code = f"import sys; sys.modules[{missing!r}] = None; {setup}import {module}"
    return subprocess.run([sys.executable, "-c", code], cwd=ROOT, capture_output=True, text=True)


@pytest.mark.parametrize("module", ["sapling.cn.grow", "sapling.cn.score", "sapling.cn.place"])
def test_message_without_fastppm(module):
    r = _import(module, "fastppm")
    assert r.returncode != 0
    assert "ImportError: Sapling-CN needs the Python module fastppm" in r.stderr and "sapling/cn/README.md" in r.stderr


def test_message_with_a_fastppm_without_copy_numbers():
    r = _import("sapling.cn.grow", "unused", "import types; sys.modules['fastppm'] = types.ModuleType('fastppm'); ")
    assert "ImportError: Sapling-CN needs the Python module fastppm" in r.stderr and "regress_copy_number" in r.stderr


def test_message_without_the_core():
    pytest.importorskip("fastppm")
    r = _import("sapling.cn.grow", "sapling.cn._core")
    assert "ImportError: Sapling-CN needs its compiled core" in r.stderr and "cpp/" in r.stderr


def test_parts_without_compiled_code_need_none():
    r = _import("sapling.cn.tree, sapling.cn.transition, sapling.cn.simulate, sapling.cn.data", "fastppm",
                "sys.modules['sapling.cn._core'] = None; ")
    assert r.returncode == 0, r.stderr
