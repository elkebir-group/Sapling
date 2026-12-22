"""HG008 instance for Sapling-CN from the PI's manual copy-number calls (decifer2 `analysis/`, June 2026).

python scripts/hg008_instance.py --decifer2 DIR --out DIR [--min-vaf 0.1] [--decifer-out DIR]
python scripts/hg008_instance.py --decifer2 DIR --out DIR --snv-filter binom --noise noise.json [--alpha 0.05]

Segment s of Sapling-CN is one copy-number cluster: the super-segments (blocks) of `analysis/super_segments.tsv` that
share one phased profile across the samples. 𝒞_s is `cluster_states` of `analysis/cluster_annotation.tsv`, and 𝛍_s per
sample is the fractions of `call` there, renormalized to sum to 1 (the call leaves out components below 0.12). Two kinds
of rows have no usable call and get the sum-to-one NNLS of their (A, B) over 𝒞_s (as `analysis/annotate_clusters.py`
fits the admixed rows): `noisy` rows, and `clonal` rows whose rounded state is not in 𝒞_s.

The CLUSTER ids of `cluster_annotation.tsv` are the `newcl` ids of `blocks_clustered_cn_profile.tsv` relabeled by total
bp; the block -> CLUSTER map is read from `data/HG008/bulk_supersegmented.tsv` and checked to be a bijection on newcl.

SNVs: `data/HG008/VAF_output_<sample>_union.csv` (same loci and order in every file). Filters, in order: multi-allelic
loci (every row of a position with two alt alleles), germline (normal VAF >= 0.05 and >= 3 alt reads, as decifer2),
outside every block, zero depth in every tumor sample, zero depth in some tumor sample (DeCiFer divides by the depth;
decifer2 also requires depth >= 1), no sample with VAF > --min-vaf (the mask of decifer2's
`scripts/hg008_snv_noise.py`; 0 turns it off), segments with mean copy number 0 in some sample (a (0,0) call at
fraction 1, no VAF), and with --state-trees the segments whose state set 𝒞_s ∪ {(1,1)} has no state tree in that
DeCiFer file. Segments without any SNV are left out of cn.tsv.

--snv-filter binom replaces the germline filter and the VAF mask by four read-error tests (one-sided binomials with
the read-error probability ν of --noise; rules 1, 2, 3b at the Bonferroni level alpha / (number of their tests),
rule 3 at the joint level below); they run
after the structural filters (multi-allelic, outside every block, zero depth):
  1. normal: drop SNV i if P(V >= a | d_normal, ν) < alpha (a of d reads in the normal);
  2. presence: i is present in tumor sample p if P(V >= v_ip | d_ip, ν) < alpha; keep i if present in >= 1 sample;
  3. intermediate in >= 2 single-cell colonies (COLONIES). For SNV i and colony c with a clonal call of i's segment
     (dominant state (x, y) at fraction > 0.95, x + y > 0; admixed calls are skipped and counted), c is intermediate
     for i if its reads reject both "absent", P(V >= v | d, ν) < a, and "at or above the floor",
     P(V <= v | d, p0) < a with p0 = ν + (1 - 2ν) (1/2) / (x + y), the VAF of half a mutated copy. A real SNV is
     absent, at or above the floor (in every cell of the colony; >= 1 of 2 copies even after a doubling), or
     private-late in exactly one colony, so i is dropped if intermediate in >= 2 colonies. A real SNV is intermediate
     in a colony with probability <= a, so in >= 2 of the 8 with probability <= C(8,2) a^2; a = sqrt(alpha / (C(8,2)
     N)), N the SNVs with a clonal call in >= 2 colonies (Bonferroni over SNVs for the joint event); skipped with a note if N = 0.
  3b. pooled over colonies: the colonies with a clonal call whose reads reject the floor (P(V <= v | d, p0) < a, a and
     p0 as in 3) minus the one with the largest v / d (a real SNV may be private-late in one colony) hold only read
     errors for a real SNV; drop i if P(V >= sum v | sum d, ν) < alpha / N, N the SNVs with a non-empty pool.
It also writes OUT/snv_filter.tsv: every locus of the VAF files with its test results and the first filter that drops it.

Writes OUT/{snvs.tsv, cn.tsv, segments_meta.tsv, snvs_meta.tsv, calls_meta.tsv}, and with --decifer-out the DeCiFer
input (`decifer.input.tsv`, one row per SNV and sample with every state of 𝒞_s ∪ {(1,1)} and its fraction, normal
fraction 0) and `purity.tsv` (1.0 in every sample).
"""
import argparse
import os
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.optimize import nnls

# fixed order: passages, then the bulk clones, then the single-cell colonies (decifercn.hg008.SAMPLES)
SAMPLES = ["p2", "p13", "p21", "p23", "p41", "p100", "2D6", "2E6", "3E4", "SC6", "SC9", "SC14", "SC24", "SC28"]
NORMAL_VAF_MAX = 0.05
NORMAL_ALT_MIN = 3
NORMAL = (1, 1)
COLONIES = ["2D6", "2E6", "3E4", "SC6", "SC9", "SC14", "SC24", "SC28"]
CLONAL_MIN = 0.95


def parse_states(s):
    return [tuple(int(x) for x in t.split(",")) for t in s.split(";")]


def decompose(p, V):
    """Sum-to-one NNLS of the point p = (A, B) over the states V (analysis/annotate_clusters.py)."""
    Vm = np.array(V, float)
    if len(Vm) == 1:
        return np.array([1.0])
    BIG = 1000.0
    M = np.vstack([Vm.T, BIG * np.ones(len(Vm))])
    w, _ = nnls(M, np.concatenate([p, [BIG]]))
    s = w.sum()
    return w / s if s > 0 else np.ones(len(Vm)) / len(Vm)


def calls(ann):
    """𝛍_s per (CLUSTER, SAMPLE): {state: fraction} over 𝒞_s, and how each row was obtained."""
    mu, how = {}, {}
    for r in ann.itertuples(index=False):
        V = parse_states(r.cluster_states)
        key = (int(r.CLUSTER), r.SAMPLE)
        comps = None
        if r.klass != "noisy":
            comps = {}
            for c in r.call.split("|"):
                st, _, w = c.partition(":")
                comps[tuple(int(x) for x in st.split(","))] = float(w) if w else 1.0
            if not set(comps) <= set(V):
                comps = None
                how[key] = "clonal_off_set_nnls"
            else:
                tot = sum(comps.values())
                how[key] = "call" if abs(tot - 1) < 0.011 else "call_renormalized"
                comps = {st: w / tot for st, w in comps.items()}
        else:
            how[key] = "noisy_nnls"
        if comps is None:
            w = decompose(np.array([r.A, r.B]), V)
            comps = dict(zip(V, w))
        mu[key] = {st: comps.get(st, 0.0) for st in V}
    return mu, how


def dstates(mu, c):
    """The states of segment c in the DeCiFer input: 𝒞_s and the normal state (1,1), sorted."""
    return sorted(set(mu[(c, SAMPLES[0])]) | {NORMAL})


def binom_filters(a, step, keep_now, nrm, V, D, bcl, mu, keys):
    """Rules 1-3 of --snv-filter binom (module docstring); returns the per-locus test table."""
    import json
    from scipy.stats import binom
    nu = float(json.load(open(a.noise))["error_rate"])
    n0 = len(V)
    tab = keys.copy()
    tab["drop"] = ""
    # rule 1: normal
    k = keep_now()
    al1 = a.alpha / k.sum()
    p1 = binom.sf(nrm.alt_count.values - 1, nrm.depth.values, nu)
    tab["normal_alt"], tab["normal_depth"], tab["normal_p"] = nrm.alt_count.values, nrm.depth.values, p1
    bad = p1 < al1
    tab.loc[k & bad, "drop"] = "normal"
    step(f"normal: P(V >= a | d, nu) < {al1:.2e}", bad)
    # rule 2: presence in some tumor sample
    k = keep_now()
    al2 = a.alpha / (k.sum() * len(SAMPLES))
    pres = binom.sf(V - 1, D, nu) < al2
    tab["present"] = ["".join("1" if x else "0" for x in r) for r in pres]
    tab["n_present"] = pres.sum(1)
    bad = ~pres.any(1)
    tab.loc[k & bad, "drop"] = "presence"
    step(f"presence: no tumor sample with P(V >= v | d, nu) < {al2:.2e}", bad)
    # rule 3: intermediate in >= 2 colonies (joint level, module docstring)
    k = keep_now()
    cidx = [SAMPLES.index(c) for c in COLONIES]
    clonal = np.zeros((n0, len(cidx)), bool)
    copies = np.zeros((n0, len(cidx)))
    for c in np.unique(bcl[k]):
        m = k & (bcl == c)
        for j, smp in enumerate(COLONIES):
            st, f = max(mu[(c, smp)].items(), key=lambda t: t[1])
            if f > CLONAL_MIN and st[0] + st[1] > 0:
                clonal[m, j] = True
                copies[m, j] = st[0] + st[1]
    ncl = (clonal & k[:, None]).sum(1)
    tested = k & (ncl >= 2)
    N = int(tested.sum())
    C8 = len(COLONIES) * (len(COLONIES) - 1) // 2
    a3 = float(np.sqrt(a.alpha / (C8 * N))) if N else 0.0  # N = 0: nothing to test (level 0: no test rejects)
    Vc, Dc = V[:, cidx], D[:, cidx]
    p0 = nu + (1 - 2 * nu) * 0.5 / np.where(copies > 0, copies, 1)
    not_absent = binom.sf(Vc - 1, Dc, nu) < a3
    below_floor = binom.cdf(Vc, Dc, p0) < a3
    inter = tested[:, None] & clonal & not_absent & below_floor
    ninter = inter.sum(1)
    skipped = tested[:, None] & ~clonal & (Vc > 0)
    tab["n_clonal_colonies"], tab["n_intermediate_colonies"] = ncl, ninter
    tab["n_admixed_skipped"] = (k[:, None] & ~clonal & (Vc > 0)).sum(1)
    tab["intermediate"] = ["".join("1" if x else "0" for x in r) for r in inter]
    if N == 0:
        print("  rule 3 skipped: no SNV has a clonal call in >= 2 colonies (N = 0); rule 3b then has no SNV to test either")
    else:
        print(f"  rule 3: SNVs tested (clonal call in >= 2 colonies) N = {N}; per-colony level "
              f"a = sqrt({a.alpha} / ({C8} N)) = {a3:.3e}; (SNV, colony) pairs with variant reads skipped as admixed "
              f"{int(skipped.sum())}; intermediate in exactly 1 colony {int((tested & (ninter == 1)).sum())}")
        for cp in (1, 2, 3, 4):
            q0 = nu + (1 - 2 * nu) * 0.5 / cp
            th = []
            for d in (30, 60, 100, 150, 200):
                v = np.arange(d + 1)
                ok = (binom.sf(v - 1, d, nu) < a3) & (binom.cdf(v, d, q0) < a3)
                th.append(f"d={d}: {v[ok].min()}-{v[ok].max()}" if ok.any() else f"d={d}: none")
            print(f"    intermediate read counts at x+y={cp}: " + ", ".join(th))
        bad = tested & (ninter >= 2)
        tab.loc[k & bad, "drop"] = "intermediate"
        step(f"intermediate in >= 2 colonies (per-colony level {a3:.2e})", bad)
    # rule 3b: pooled sub-floor colonies, without the one with the largest VAF
    k = keep_now()
    sub = k[:, None] & clonal & below_floor
    vaf = np.where(sub, Vc / np.maximum(Dc, 1), -1.0)
    top = np.argmax(vaf, axis=1)
    pool = sub.copy()
    pool[np.arange(n0), top] = False
    pv, pd_ = (Vc * pool).sum(1), (Dc * pool).sum(1)
    t3b = k & pool.any(1)
    N3b = int(t3b.sum())
    p3b = np.where(t3b, binom.sf(pv - 1, pd_, nu), 1.0)
    al3b = a.alpha / max(N3b, 1)
    tab["n_subfloor_colonies"], tab["pooled_v"], tab["pooled_d"], tab["pooled_p"] = sub.sum(1), pv, pd_, p3b
    print(f"  rule 3b: SNVs with >= 2 sub-floor colonies (pool non-empty) N = {N3b}; level {al3b:.2e}")
    bad = t3b & (p3b < al3b)
    tab.loc[k & bad, "drop"] = "pooled_subfloor"
    step(f"3b pooled sub-floor colonies: P(V >= sum v | sum d, nu) < {al3b:.2e}", bad)
    return tab


def read_state_tree_sets(path):
    """The state sets of a DeCiFer state-tree file (decifer.fileio.read_in_state_trees)."""
    lines = open(path).read().splitlines()
    sets, i = set(), 1
    while i < len(lines):
        sets.add(tuple(sorted({tuple(int(x) for x in t.split(",")) for t in lines[i].split()})))
        count = int(lines[i + 1].split()[0])
        i += count + 2
    return sets


def main():
    ap = argparse.ArgumentParser(description=(__doc__ or "").splitlines()[0])
    ap.add_argument("--decifer2", default=os.environ.get("DECIFER2_DIR"), required="DECIFER2_DIR" not in os.environ,
                    help="checkout of decifer2 with its data/HG008 (default $DECIFER2_DIR)")
    ap.add_argument("--out", required=True)
    ap.add_argument("--min-vaf", type=float, default=0.1, help="--snv-filter vaf only")
    ap.add_argument("--snv-filter", choices=["vaf", "binom"], default="vaf",
                    help="vaf: germline filter + VAF mask (v1); binom: the three read-error tests")
    ap.add_argument("--noise", default=None, help="--snv-filter binom: JSON with error_rate (scripts/hg008_noise.py)")
    ap.add_argument("--alpha", type=float, default=0.05, help="family-wise level of each binomial rule")
    ap.add_argument("--decifer-out", default=None)
    ap.add_argument("--state-trees", default=None,
                    help="DeCiFer state-tree file: drop the SNVs of segments whose state set has no state tree")
    a = ap.parse_args()
    if a.snv_filter == "binom" and a.noise is None:
        ap.error("--snv-filter binom needs --noise (JSON with error_rate, scripts/hg008_noise.py)")
    root = Path(a.decifer2)
    out = Path(a.out)
    out.mkdir(parents=True, exist_ok=True)

    # --- copy-number clusters: block -> CLUSTER ---
    S = pd.read_csv(root / "analysis/super_segments.tsv", sep="\t")
    lab = pd.read_csv(root / "analysis/blocks_clustered_cn_profile.tsv", sep="\t")
    bs = pd.read_csv(root / "data/HG008/bulk_supersegmented.tsv", sep="\t")
    bs.columns = [c.lstrip("#") for c in bs.columns]
    ann = pd.read_csv(root / "analysis/cluster_annotation.tsv", sep="\t", dtype={"SAMPLE": str})
    blk = S.merge(bs[["CHR", "START", "END", "CLUSTER"]].drop_duplicates(), on=["CHR", "START", "END"], how="left")
    blk = blk.merge(lab[["blk", "newcl"]], left_on="block", right_on="blk")
    assert blk.CLUSTER.notna().all(), "a block has no CLUSTER in bulk_supersegmented.tsv"
    blk["CLUSTER"] = blk.CLUSTER.astype(int)
    assert blk.groupby("newcl").CLUSTER.nunique().max() == 1 and blk.groupby("CLUSTER").newcl.nunique().max() == 1
    print(f"blocks {len(blk)}, copy-number clusters {blk.CLUSTER.nunique()}; CLUSTER == newcl for "
          f"{int((blk.CLUSTER == blk.newcl).sum())} blocks (a relabel by bp, bijective)")
    cbp = blk.groupby("CLUSTER").bp.sum()
    abp = ann.drop_duplicates("CLUSTER").set_index("CLUSTER").bp
    assert (cbp.reindex(abp.index) == abp).all(), "cluster bp of the annotation differs from the blocks"
    assert set(ann.SAMPLE) == set(SAMPLES)

    mu, how = calls(ann)
    hc = pd.Series(how).value_counts()
    print("𝛍_s rows:", hc.to_dict())

    # --- SNVs ---
    nrm = pd.read_csv(root / "data/HG008/VAF_output_normal_union.csv")
    keys = nrm[["chrom", "pos", "ref", "alt"]]
    n0 = len(keys)
    V = np.zeros((n0, len(SAMPLES)), int)
    D = np.zeros((n0, len(SAMPLES)), int)
    for p, smp in enumerate(SAMPLES):
        t = pd.read_csv(root / f"data/HG008/VAF_output_{smp}_union.csv")
        if not (t[["chrom", "pos", "ref", "alt"]].values == keys.values).all():
            raise ValueError(f"VAF_output_{smp}_union.csv loci differ from the normal file")
        V[:, p], D[:, p] = t.alt_count.values, t.depth.values
    keep = np.ones(n0, bool)
    counts = [("rows in the VAF files", n0)]

    def step(name, bad):
        nonlocal keep
        drop = keep & bad
        keep = keep & ~bad
        counts.append((name, -int(drop.sum())))

    step("multi-allelic loci", keys.duplicated(["chrom", "pos"], keep=False).values)
    if a.snv_filter == "vaf":
        step("germline (normal)", ((nrm.vaf >= NORMAL_VAF_MAX) & (nrm.alt_count >= NORMAL_ALT_MIN)).values)
    bidx = -np.ones(n0, int)
    for ch, g in blk.sort_values("START").groupby("CHR"):
        m = (keys.chrom == ch).values
        pos = keys.pos.values[m]
        i = np.clip(np.searchsorted(g.START.values, pos, "right") - 1, 0, len(g) - 1)
        inside = (pos >= g.START.values[i]) & (pos <= g.END.values[i])
        bidx[m] = np.where(inside, g.index.values[i], -1)
    step("outside every block", bidx < 0)
    step("zero depth in every sample", (D == 0).all(1))
    step("zero depth in some sample", (D == 0).any(1))
    bcl = np.where(bidx >= 0, blk.CLUSTER.values[np.maximum(bidx, 0)], -1)
    if a.snv_filter == "vaf" and a.min_vaf > 0:
        step(f"no sample with VAF > {a.min_vaf}", ~(V > a.min_vaf * D).any(1))
    if a.snv_filter == "binom":
        ftab = binom_filters(a, step, lambda: keep, nrm, V, D, bcl, mu, keys)
    clusters = sorted(ann.CLUSTER.unique())
    chat0 = {c: min(sum((x + y) * f for (x, y), f in mu[(c, smp)].items()) for smp in SAMPLES) for c in clusters}
    zero = {c for c in clusters if chat0[c] < 1e-6}
    step("mean copy number 0 in some sample", np.isin(bcl, list(zero)))
    if a.state_trees:
        have = read_state_tree_sets(a.state_trees)
        lack = {c for c in clusters if len(dstates(mu, c)) > 1 and tuple(dstates(mu, c)) not in have}
        step("no DeCiFer state tree for 𝒞_s ∪ {(1,1)}", np.isin(bcl, list(lack)))
    sel = np.flatnonzero(keep)
    counts.append(("kept", len(sel)))
    w = max(len(c) for c, _ in counts)
    for c, k in counts:
        print(f"  {c:<{w}} {k:>7}")
    if a.snv_filter == "binom":
        ftab["kept"] = keep
        ftab["snv"] = -1
        ftab.loc[keep, "snv"] = np.arange(len(sel))
        ftab.to_csv(out / "snv_filter.tsv", sep="\t", index=False)

    cl = blk.CLUSTER.values[bidx[sel]]
    nsnv = pd.Series(cl).value_counts()
    used = sorted(nsnv.index)
    segid = {c: j for j, c in enumerate(used)}
    print(f"segments: {len(used)} copy-number clusters with SNVs of {blk.CLUSTER.nunique()} "
          f"({blk.CLUSTER.nunique() - len(used)} without SNVs left out, "
          f"{cbp.drop(used).sum() / 1e6:.1f} of {cbp.sum() / 1e6:.1f} Mb)")

    # snvs.tsv
    seg = np.array([segid[c] for c in cl])
    rows = pd.DataFrame({
        "snv": np.repeat(np.arange(len(sel)), len(SAMPLES)),
        "sample": np.tile(np.arange(len(SAMPLES)), len(sel)),
        "segment": np.repeat(seg, len(SAMPLES)),
        "variant": V[sel].ravel(),
        "total": D[sel].ravel(),
    })
    rows.to_csv(out / "snvs.tsv", sep="\t", index=False)
    meta = keys.iloc[sel].reset_index(drop=True).assign(
        snv=np.arange(len(sel)), block=blk.block.values[bidx[sel]], cluster=cl, segment=seg)
    meta[["snv", "chrom", "pos", "ref", "alt", "block", "cluster", "segment"]].to_csv(
        out / "snvs_meta.tsv", sep="\t", index=False)

    # cn.tsv and the provenance of every row
    cn, prov = [], []
    for c in used:
        for p, smp in enumerate(SAMPLES):
            for (x, y), f in mu[(c, smp)].items():
                cn.append((segid[c], p, x, y, f"{f:.6f}"))
            prov.append((segid[c], c, p, smp, how[(c, smp)]))
    pd.DataFrame(cn, columns=["segment", "sample", "x", "y", "fraction"]).to_csv(out / "cn.tsv", sep="\t", index=False)
    pd.DataFrame(prov, columns=["segment", "cluster", "sample", "sample_label", "source"]).to_csv(
        out / "calls_meta.tsv", sep="\t", index=False)

    # segments_meta.tsv
    st = ann.drop_duplicates("CLUSTER").set_index("CLUSTER").cluster_states
    nb = blk.groupby("CLUSTER").size()
    sm = []
    for c in used:
        noisy = [smp for smp in SAMPLES if how[(c, smp)] == "noisy_nnls"]
        off = [smp for smp in SAMPLES if how[(c, smp)] == "clonal_off_set_nnls"]
        sm.append((segid[c], c, int(cbp[c]), int(nb[c]), st[c], int(nsnv[c]), ",".join(noisy), ",".join(off)))
    sm = pd.DataFrame(sm, columns=["segment", "cluster", "bp", "n_blocks", "states", "n_snvs", "noisy_samples",
                                   "clonal_off_set_samples"])
    sm.to_csv(out / "segments_meta.tsv", sep="\t", index=False)
    print(f"wrote {out}: {len(sel)} SNVs x {len(SAMPLES)} samples, {len(used)} segments")
    print("SNVs per segment:", nsnv.describe()[["min", "25%", "50%", "75%", "max"]].to_dict())

    if a.decifer_out:
        dout = Path(a.decifer_out)
        dout.mkdir(parents=True, exist_ok=True)
        with open(dout / "decifer.input.tsv", "w") as fh:
            fh.write(f"{len(sel)} #characters\n{len(SAMPLES)} #samples\n")
            fh.write("#sample_index\tsample_label\tcharacter_index\tcharacter_label\tref\tvar\n")
            states = {c: dstates(mu, c) for c in used}
            for p, smp in enumerate(SAMPLES):
                for i in range(len(sel)):
                    c = cl[i]
                    m = mu[(c, smp)]
                    cols = []
                    for stt in states[c]:
                        cols += [str(stt[0]), str(stt[1]), f"{m.get(stt, 0.0):.6f}"]
                    v, d = V[sel[i], p], D[sel[i], p]
                    fh.write("\t".join([str(p), smp, str(i), str(i), str(d - v), str(v)] + cols) + "\n")
        with open(dout / "purity.tsv", "w") as fh:
            for p in range(len(SAMPLES)):
                fh.write(f"{p}\t1.0\n")
        with open(dout / "state_sets.txt", "w") as fh:
            for s in sorted({tuple(v) for v in states.values()}):
                fh.write(";".join(f"{x},{y}" for x, y in s) + "\n")
        print(f"wrote DeCiFer input to {dout}")


if __name__ == "__main__":
    main()
