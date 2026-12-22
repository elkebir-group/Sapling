"""The SNV clusters that sapling.cn.simulate adds to a clonesim instance.

    python -m pytest tests/test_cn_simulate.py
"""
import csv

import numpy as np
import pytest

from sapling.cn.simulate import add_clusters


def _instance(d, states):
    """0 -> 1 -> 2 with one cluster of 4 SNVs born at clone 1 on segment 0; states[v][s]."""
    d.mkdir()
    (d / "tree.tsv").write_text("0 1\n1 2\n")
    (d / "proportions.tsv").write_text("0\t0.5\n")
    with open(d / "node.tsv", "w") as fh:
        fh.write("node\tsegment\tx\ty\tm\txbar\tybar\tclusterIDofMutation\n")
        for v in range(3):
            for s, (x, y) in enumerate(states[v]):
                for m in range(4) if s == 0 else [-1]:
                    b = (-1, -1) if m < 0 else (1, 0) if v else (0, 0)
                    fh.write(f"{v}\t{s}\t{x}\t{y}\t{m}\t{b[0]}\t{b[1]}\t{0 if m >= 0 else -1}\n")
    return d


def _new(d):
    with open(d / "node.tsv", newline="") as fh:
        return [r for r in csv.DictReader(fh, delimiter="\t") if int(r["clusterIDofMutation"]) == 1]


@pytest.mark.parametrize("seed", range(5))
def test_no_snv_on_a_segment_without_copies(tmp_path, seed):
    src = _instance(tmp_path / "a", [[(1, 1)] * 3, [(1, 1)] * 3, [(1, 1), (0, 0), (2, 1)]])
    assert add_clusters(src, tmp_path / "b", seed=seed, size=20) == [(2, 1, 20)]
    rows = _new(tmp_path / "b")
    assert len({r["m"] for r in rows}) == 20 and {r["segment"] for r in rows} <= {"0", "2"}
    assert all(int(r["xbar"]) + int(r["ybar"]) == 1 for r in rows if r["node"] == "2")


def test_a_clone_without_any_copies_is_an_error(tmp_path):
    src = _instance(tmp_path / "a", [[(1, 1)] * 2, [(1, 1)] * 2, [(0, 0)] * 2])
    with pytest.raises(ValueError, match="clone 2"):
        add_clusters(src, tmp_path / "b")


def test_other_instances_are_unchanged(tmp_path):
    """Without a state (0, 0) the draws for a seed are the original ones: a segment among all, then the allele."""
    states = [(1, 1), (2, 0), (2, 1)]
    src = _instance(tmp_path / "a", [[(1, 1)] * 3, [(1, 1)] * 3, states])
    add_clusters(src, tmp_path / "b", seed=3, size=50)
    rng, want = np.random.default_rng(3), {}
    for m in range(4, 54):
        s = int(rng.choice([0, 1, 2]))
        x, y = states[s]
        want[m] = (s, 1, 0) if rng.random() < x / (x + y) else (s, 0, 1)
    got = {int(r["m"]): (int(r["segment"]), int(r["xbar"]), int(r["ybar"])) for r in _new(tmp_path / "b") if r["node"] == "2"}
    assert got == want
