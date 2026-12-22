"""Stability of DeCiFer's elbow choice over restarts, from the saved jobs of scripts/hg008_decifer_run.py.

~/miniforge3/envs/decifer/bin/python scripts/hg008_decifer_elbow.py --decifer DIR [--elbow 0.06] [--draws 2000]

For each K: the objectives of all saved restarts (spread: min, median, max, best/median). Then, for R in
{4, 8, ..., all}: draw R restarts per K (bootstrap with replacement when R = all, without replacement otherwise),
take the best objective per K, apply DeCiFer's elbow rule over the grid (as in hg008_decifer_run.elbow) and report
how often each K is selected.
"""
import argparse
import pickle
from collections import Counter
from pathlib import Path

import numpy as np


def elbow(objs, ks, cap):
    objs = dict(objs)
    for a, b in zip(ks, ks[1:]):
        if objs[a] < objs[b]:
            objs[b] = objs[a]
    chk = lambda v: v if v != 0.0 else 0.01  # noqa: E731
    left = {ks[0]: cap}
    for a, b in zip(ks, ks[1:]):
        left[b] = min((objs[a] - objs[b]) / abs(chk(objs[a])), cap)
    right = {a: (objs[a] - objs[b]) / abs(chk(objs[a])) for a, b in zip(ks, ks[1:])}
    score = {k: left[k] - right[k] for k in ks[:-1]}
    return max(ks[:-1], key=lambda k: score[k])


def main():
    ap = argparse.ArgumentParser(description=(__doc__ or "").splitlines()[0])
    ap.add_argument("--decifer", required=True)
    ap.add_argument("--elbow", type=float, default=0.06)
    ap.add_argument("--draws", type=int, default=2000)
    ap.add_argument("--seed", type=int, default=0)
    ap.add_argument("--ks", type=int, nargs="*", default=None, help="restrict to these K")
    a = ap.parse_args()
    obj = {}
    for f in sorted(Path(a.decifer, "jobs").glob("K*_r*.pkl")):
        r, k, o, *_ = pickle.load(open(f, "rb"))
        obj.setdefault(k, []).append(o)
    ks = sorted(k for k in obj if a.ks is None or k in a.ks)
    print("K  restarts  best  median  max  best/median")
    for k in ks:
        x = np.array(obj[k])
        print(f"{k:3d} {len(x):3d} {x.min():12.0f} {np.median(x):12.0f} {x.max():12.0f} {x.min() / np.median(x):.3f}")
    print("elbow with the best of all restarts:", elbow({k: min(obj[k]) for k in ks}, ks, a.elbow))
    rng = np.random.RandomState(a.seed)
    nmin = min(len(obj[k]) for k in ks)
    for R in sorted({4, 8, 12, 16, 24, 32, nmin} & set(range(1, nmin + 1))):
        cnt = Counter()
        for _ in range(a.draws):
            best = {k: min(rng.choice(obj[k], R, replace=(R == nmin))) for k in ks}
            cnt[elbow(best, ks, a.elbow)] += 1
        tag = "bootstrap" if R == nmin else "subsample"
        print(f"R={R:2d} ({tag}): selected K " + ", ".join(f"{k}: {c / a.draws:.2f}" for k, c in sorted(cnt.items())))


if __name__ == "__main__":
    main()
