"""Run DeCiFer's clustering (raphael-group/decifer, Satas et al. 2021) on the HG008 input, over a grid of K.

~/miniforge3/envs/decifer/bin/python scripts/hg008_decifer_run.py --input decifer.input.tsv --purity purity.tsv
    --statetrees state_trees_hg008.txt --out DIR --ks 16 20 24 ... --restarts 3 --maxit 50 --jobs 4

The model, the coordinate descent (`decifer.new_coordinate_ascent.coordinate_descent`) and the elbow rule of
`decifer.__main__.elbow_criteria_model_selection` are DeCiFer's, unchanged. This driver differs from the `decifer`
command in these ways, all for run time on 24k SNVs x 14 samples:
  - K runs over the grid --ks rather than every integer; the elbow rule is applied over consecutive grid points.
  - The confidence intervals of the cluster fractions (10,000 objective evaluations per cluster and sample) are not
    computed; the cluster centers are reported.
  - Each job logs every assignment and center step (time, objective) to DIR/progress.log, and each finished job one line.
  - --impl fast (default) replaces DeCiFer's per-SNV Python loops in `optimize_assignments`, `objective`,
    `update_objs` and `optimize_cluster_centers` by the vectorized, same-arithmetic versions of scripts/decifer_fast.py (--check compares both on the input and exits).
  - Every finished (K, restart) job is saved to DIR/jobs/K{k}_r{r}.pkl; a rerun skips saved jobs (resumable, and
    --ks / --restarts can be extended). The seed of a job depends only on (--seed, K, restart).
DeCiFer's poorly-fit flag (`filter_poorly_fit_SNVs`, --vafdevfilter 1.5) is computed for the selected K.

Writes DIR/model_selection.tsv, DIR/K{k}_centers.tsv (SNV cluster x sample: descendant cell fraction),
DIR/K{k}_assign.tsv (snv, cluster, state-tree index, state of the mutation, poorly-fit flag for the selected K) for
every K, and DIR/selected.txt.
"""
import argparse
import sys
import time
from copy import deepcopy
from multiprocessing import Pool
from pathlib import Path

ap = argparse.ArgumentParser(description=(__doc__ or "").splitlines()[0])
ap.add_argument("--input", required=True)
ap.add_argument("--purity", required=True)
ap.add_argument("--statetrees", required=True)
ap.add_argument("--out", required=True)
ap.add_argument("--ks", type=int, nargs="+", required=True)
ap.add_argument("--restarts", type=int, default=3)
ap.add_argument("--maxit", type=int, default=50)
ap.add_argument("--jobs", type=int, default=4)
ap.add_argument("--seed", type=int, default=1)
ap.add_argument("--elbow", type=float, default=0.06)
ap.add_argument("--vafdevfilter", type=float, default=1.5)
ap.add_argument("--impl", choices=["decifer", "fast"], default="fast")
ap.add_argument("--check", action="store_true", help="compare --impl fast with DeCiFer's loops at max(--ks) and exit")
ap.add_argument("--select-only", action="store_true", help="only model selection and outputs from saved jobs")
A = ap.parse_args()
OUT = Path(A.out)
OUT.mkdir(parents=True, exist_ok=True)
LOG = OUT / "progress.log"
JOBS = OUT / "jobs"
JOBS.mkdir(exist_ok=True)
import pickle  # noqa: E402

# decifer parses sys.argv and reads the input when its modules are imported
sys.argv = ["decifer", A.input, "-p", A.purity, "--statetrees", A.statetrees, "-j", str(A.jobs)]
import warnings  # noqa: E402

warnings.simplefilter("ignore")
import numpy as np  # noqa: E402
import decifer.new_coordinate_ascent as nca  # noqa: E402
from decifer.fileio import read_in_state_trees  # noqa: E402
from decifer.mutation import create_mutations  # noqa: E402
from decifer.parse_args import args as DARGS  # noqa: E402
from decifer.process_input import MUTATION_DF, PURITY  # noqa: E402
from decifer.__main__ import filter_poorly_fit_SNVs  # noqa: E402


def log(msg):
    with open(LOG, "a") as fh:
        fh.write(time.strftime("%Y-%m-%d %H:%M:%S ") + msg + "\n")


_orig_assign = nca.optimize_assignments
_orig_objective = nca.objective
_orig_centers = nca.optimize_cluster_centers
IMPL = {"assign": _orig_assign, "centers": _orig_centers}
JOB = {}


def _logged_assign(mutations, C, num_samples, num_clusters, bb, last=False):
    t = time.time()
    res = IMPL["assign"](mutations, C, num_samples, num_clusters, bb, last)
    JOB["n"] = JOB.get("n", 0) + 1
    log(f"  K={num_clusters} restart={JOB.get('r')} assignment step {JOB['n']}: {time.time() - t:.1f} s, "
        f"objective {res[1]:.1f}")
    return res


def _logged_centers(mutations, num_samples, C_old, V_old, num_clusters, bb, purity):
    t = time.time()
    res = IMPL["centers"](mutations, num_samples, C_old, V_old, num_clusters, bb, purity)
    log(f"  K={num_clusters} restart={JOB.get('r')} center step {JOB.get('n')}: {time.time() - t:.1f} s, "
        f"objective {res[2]:.1f}")
    return res


nca.optimize_assignments = _logged_assign
nca.optimize_cluster_centers = _logged_centers

MUTS = None
P = None


def run_job(job):
    r, k, seed = job
    JOB.clear()
    JOB["r"] = r
    np.random.seed(seed)
    import random
    random.seed(seed)
    muts = deepcopy(MUTS)
    t = time.time()
    C, best, clus, conf, obj, it = nca.coordinate_descent(r, seed, muts, P, k, A.maxit, None, None, PURITY)
    cidx = [m.configs.index(m.assigned_config) for m in best]
    log(f"done K={k} restart={r}: objective {obj:.1f}, {it} iterations, {time.time() - t:.0f} s")
    out = (r, k, obj, it, [[float(x) for x in row] for row in C], list(clus), cidx)
    with open(JOBS / f"K{k}_r{r}.pkl.tmp", "wb") as fh:
        pickle.dump(out, fh)
    (JOBS / f"K{k}_r{r}.pkl.tmp").rename(JOBS / f"K{k}_r{r}.pkl")
    return out


def elbow(objs, ks):
    """decifer.__main__.elbow_criteria_model_selection over consecutive grid points ks."""
    objs = dict(objs)
    for a, b in zip(ks, ks[1:]):
        if objs[a] < objs[b]:
            objs[b] = objs[a]
    chk = lambda v: v if v != 0.0 else 0.01  # noqa: E731
    left = {ks[0]: A.elbow}
    for a, b in zip(ks, ks[1:]):
        left[b] = min((objs[a] - objs[b]) / abs(chk(objs[a])), A.elbow)
    right = {a: (objs[a] - objs[b]) / abs(chk(objs[a])) for a, b in zip(ks, ks[1:])}
    score = {k: left[k] - right[k] for k in ks[:-1]}
    sel = max(ks[:-1], key=lambda k: score[k]) if len(ks) > 1 else ks[0]
    return sel, objs, score


def main():
    global MUTS, P
    t = time.time()
    st = read_in_state_trees(DARGS["statetrees"])
    MUTS = create_mutations(MUTATION_DF, st, True)
    P = len(MUTS[0].a)
    labels = [m.label for m in MUTS]
    log(f"start: {len(MUTS)} SNVs, {P} samples, input read in {time.time() - t:.0f} s; K grid {A.ks}, "
        f"{A.restarts} restarts, maxit {A.maxit}, {A.jobs} processes")
    if len(MUTS) != int(open(A.input).readline().split()[0]):
        log("WARNING: some SNVs were skipped by DeCiFer (no state tree)")
    if A.impl == "fast" or A.check:
        import decifer_fast
        t = time.time()
        decifer_fast.precompute(MUTS, PURITY)
        log(f"decifer_fast: {decifer_fast.G['R']} (SNV, state tree) rows precomputed in {time.time() - t:.0f} s")
        if A.check:
            k = max(A.ks)
            for sd in range(2):
                t = time.time()
                d, mis, dob = decifer_fast.check(_orig_assign, _orig_objective, MUTS, P, k, PURITY, seed=sd)
                log(f"check K={k} seed={sd}: |objective difference| {d:.3e}, assignment mismatches {mis}, "
                    f"max |center objective difference| {dob:.3e} ({time.time() - t:.0f} s)")
                dc, dv, do = decifer_fast.check_centers(nca, MUTS, P, k, PURITY, seed=sd)
                log(f"check centers K={k} seed={sd}: max |C diff| {dc:.3e}, max |V diff| {dv:.3e}, "
                    f"|objective diff| {do:.3e}")
            return
        IMPL["assign"] = decifer_fast.optimize_assignments
        IMPL["centers"] = decifer_fast.optimize_cluster_centers
        nca.objective = decifer_fast.objective
        nca.update_objs = decifer_fast.update_objs
    jobs = [(r, k, int(np.random.RandomState([A.seed, k, r]).randint(0, 2 ** 20)))
            for k in sorted(A.ks, reverse=True) for r in range(A.restarts)]
    res = {}
    for r, k, _ in jobs:
        f = JOBS / f"K{k}_r{r}.pkl"
        if f.exists():
            with open(f, "rb") as fh:
                _, _, obj, it, C, clus, cidx = pickle.load(fh)
            res[(r, k)] = (obj, it, C, clus, cidx)
    todo = [j for j in jobs if (j[0], j[1]) not in res]
    log(f"jobs: {len(jobs)}, saved {len(res)}, to run {len(todo)}")
    if todo and not A.select_only:
        with Pool(processes=min(A.jobs, len(todo))) as pool:
            for r, k, obj, it, C, clus, cidx in pool.imap_unordered(run_job, todo):
                res[(r, k)] = (obj, it, C, clus, cidx)
    A.ks = sorted({k for (r, k) in res})
    RS = {k: sorted(r for (r, kk) in res if kk == k) for k in A.ks}
    ks = sorted(A.ks)
    best = {k: min(RS[k], key=lambda r: res[(r, k)][0]) for k in ks}
    objs = {k: res[(best[k], k)][0] for k in ks}
    sel, mono, score = elbow(objs, ks)
    with open(OUT / "model_selection.tsv", "w") as fh:
        fh.write("K\tbest_objective\tmonotone_objective\telbow\tbest_restart\titerations\tobjectives_of_restarts\t"
                 "nonempty_clusters\tselected\n")
        for k in ks:
            obj, it, C, clus, cidx = res[(best[k], k)]
            fh.write(f"{k}\t{objs[k]:.2f}\t{mono[k]:.2f}\t{score.get(k, float('nan')):.5f}\t{best[k]}\t{it}\t"
                     + ",".join(f"{res[(r, k)][0]:.1f}" for r in RS[k])
                     + f"\t{len(set(clus))}\t{k == sel}\n")
    (OUT / "selected.txt").write_text(f"{sel}\n")
    for k in ks:
        obj, it, C, clus, cidx = res[(best[k], k)]
        with open(OUT / f"K{k}_centers.tsv", "w") as fh:
            fh.write("cluster\t" + "\t".join(f"dcf{p}" for p in range(P)) + "\n")
            for c in range(k):
                fh.write(f"{c}\t" + "\t".join(f"{C[p][c]:.4f}" for p in range(P)) + "\n")
        flag = [0] * len(MUTS)
        if k == sel:
            muts = deepcopy(MUTS)
            for m, c, j in zip(muts, clus, cidx):
                m.assigned_cluster, m.assigned_config = c, m.configs[j]
            hq, lq = filter_poorly_fit_SNVs(C, muts, A.vafdevfilter)
            low = {id(m) for m in lq}
            flag = [int(id(m) in low) for m in muts]
        with open(OUT / f"K{k}_assign.tsv", "w") as fh:
            fh.write("snv\tcluster\tstate_tree\tmut_state\tpoorly_fit\n")
            for m, lab, c, j, f in zip(MUTS, labels, clus, cidx, flag):
                ms = m.configs[j].mut_state
                fh.write(f"{lab}\t{c}\t{j}\t{ms[0]},{ms[1]}\t{f}\n")
    log(f"selected K={sel}; wrote {OUT}")


if __name__ == "__main__":
    main()
