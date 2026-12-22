"""Validate the SNV clusters of HG008 instance_v2: artifact SNV clusters, colony founder/later split, DeCiFer vs PyClone-VI.

~/miniforge3/envs/decifer/bin/python scripts/hg008_recluster_validate.py --instance DIR --v1 DIR --recurring TSV --out DIR

Inputs: DIR/{snvs.tsv, cn.tsv, snv_filter.tsv, noise.json, clusters.tsv[, clusters_pyclone.tsv]}; --v1 the v1 instance
and --recurring its recurring-low table (`recurring_low.py`: >= 3 variant reads and VAF (x+y) < 1/4 in >= 2 colonies),
joined by locus.

1. Per SNV cluster (each clustering): size, share of v1 recurring-low SNVs, of SNVs with >= 1 variant read in the
   normal, of SNVs intermediate (rule 3) in exactly 1 colony, the leading presence pattern.
2. Private SNVs of a sample p (present, rule 2, in p only) on segments with a clonal call in p (dominant state (x, y)
   at fraction > 0.95): level L of the mutated copies, the maximum-likelihood L in {1, 1/2, 1/4, 1/8} of
   v ~ Bin(d, ν + (1 - 2ν) L / (x + y)) (founder SNV: L = 1; after a whole-genome doubling: 1/2; ...).
   Cross-tables level x SNV cluster per sample; figure: VAF histograms per state, stacked by SNV cluster.
3. Adjusted Rand index of the two clusterings, overall and on the SNVs whose SNV clusters both hold >= --large SNVs.
"""
import argparse
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from scipy.special import comb  # noqa: E402
from scipy.stats import binom  # noqa: E402

SAMPLES = ["p2", "p13", "p21", "p23", "p41", "p100", "2D6", "2E6", "3E4", "SC6", "SC9", "SC14", "SC24", "SC28"]
COLONIES = ["2D6", "2E6", "3E4", "SC6", "SC9", "SC14", "SC24", "SC28"]
LEVELS = [1.0, 0.5, 0.25, 0.125]
SERIES = ["#2a78d6", "#eb6834", "#1baf7a", "#eda100", "#e87ba4", "#008300"]
OTHER = "#b4b2a9"
K = ["chrom", "pos", "ref", "alt"]


def ari(x, y):
    t = pd.crosstab(x, y).values
    s = comb(t, 2).sum()
    a, b = comb(t.sum(1), 2).sum(), comb(t.sum(0), 2).sum()
    e = a * b / comb(t.sum(), 2)
    return (s - e) / (0.5 * (a + b) - e)


def main():
    ap = argparse.ArgumentParser(description=(__doc__ or "").splitlines()[0])
    ap.add_argument("--instance", required=True)
    ap.add_argument("--v1", required=True)
    ap.add_argument("--recurring", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--large", type=int, default=200)
    a = ap.parse_args()
    inst, out = Path(a.instance), Path(a.out)
    out.mkdir(parents=True, exist_ok=True)
    nu = json.load(open(inst / "noise.json"))["error_rate"]
    s = pd.read_csv(inst / "snvs.tsv", sep="\t")
    var = s.pivot(index="snv", columns="sample", values="variant").to_numpy()
    tot = s.pivot(index="snv", columns="sample", values="total").to_numpy()
    seg = s.groupby("snv").segment.first().to_numpy()
    n = len(seg)
    f = pd.read_csv(inst / "snv_filter.tsv", sep="\t", dtype={"present": str})
    f = f[f.kept].sort_values("snv").reset_index(drop=True)
    assert len(f) == n
    m1 = pd.read_csv(Path(a.v1) / "snvs_meta.tsv", sep="\t")[K + ["snv"]].rename(columns={"snv": "snv_v1"})
    r1 = pd.read_csv(a.recurring, sep="\t").rename(columns={"snv": "snv_v1"})
    m1 = m1.merge(r1[["snv_v1", "recurring_low"]], on="snv_v1", how="left")
    f = f.merge(m1, on=K, how="left")
    f["rec_v1"] = f.recurring_low.eq(True)
    f["normal_pos"] = f.normal_alt > 0
    f["inter1"] = f.n_intermediate_colonies == 1
    pres = np.array([[c == "1" for c in p] for p in f.present])
    f["pattern"] = [",".join(SAMPLES[j] for j in np.flatnonzero(r)) if r.sum() < len(SAMPLES) else "all"
                    for r in pres]

    cls = {"decifer": pd.read_csv(inst / "clusters.tsv", sep="\t").sort_values("snv").cluster.to_numpy()}
    if (inst / "clusters_pyclone.tsv").exists():
        cls["pyclone"] = pd.read_csv(inst / "clusters_pyclone.tsv", sep="\t").sort_values("snv").cluster.to_numpy()
    lines = []

    def say(x=""):
        print(x)
        lines.append(str(x))

    pd.set_option("display.width", 250)
    pd.set_option("display.max_rows", 500)
    base = f[["rec_v1", "normal_pos", "inter1"]].mean()
    say(f"SNVs {n}; overall shares: v1 recurring-low {base.rec_v1:.3f}, normal-positive {base.normal_pos:.3f}, "
        f"intermediate (rule 3) in exactly 1 colony {base.inter1:.3f}")
    for name, c in cls.items():
        g = f.assign(cl=c).groupby("cl")
        t = pd.DataFrame({"n": g.size(), "rec_v1": g.rec_v1.mean(), "normal_pos": g.normal_pos.mean(),
                          "inter1": g.inter1.mean(), "private": g.n_present.apply(lambda x: float((x == 1).mean())),
                          "top_pattern": g.pattern.agg(lambda x: x.value_counts().index[0]),
                          "top_share": g.pattern.agg(lambda x: x.value_counts(normalize=True).iloc[0])})
        t.to_csv(out / f"clusters_{name}_artifacts.tsv", sep="\t", float_format="%.3f")
        say(f"\n[{name}] {len(t)} SNV clusters; per SNV cluster:")
        say(t.round(3).to_string())
        flag = t[(t.rec_v1 > 0.25) | (t.normal_pos > 0.25)]
        say(f"[{name}] SNV clusters with > 25% v1 recurring-low or normal-positive SNVs: "
            f"{flag.index.tolist()} ({int(flag.n.sum())} SNVs)")

    # private SNVs and their mutated-copy level
    cn = pd.read_csv(inst / "cn.tsv", sep="\t")
    dom = cn.sort_values("fraction").groupby(["segment", "sample"]).tail(1)
    dom = dom[(dom.fraction > 0.95) & (dom.x + dom.y > 0)].set_index(["segment", "sample"])
    rows = []
    for p, smp in enumerate(SAMPLES):
        priv = np.flatnonzero(pres[:, p] & (pres.sum(1) == 1))
        for i in priv:
            key = (seg[i], p)
            if key not in dom.index:
                continue
            x, y = int(dom.loc[key, "x"]), int(dom.loc[key, "y"])
            ll = [binom.logpmf(var[i, p], tot[i, p], nu + (1 - 2 * nu) * L / (x + y)) for L in LEVELS]
            rows.append(dict(snv=i, sample=smp, state=f"{x},{y}", copies=x + y, vaf=var[i, p] / tot[i, p],
                             level=LEVELS[int(np.argmax(ll))], **{name: c[i] for name, c in cls.items()}))
    pv = pd.DataFrame(rows)
    pv.to_csv(out / "private_levels.tsv", sep="\t", index=False, float_format="%.4f")
    say("\nprivate SNVs on clonal segments, mutated-copy level (columns) per sample:")
    say(pd.crosstab(pv["sample"], pv.level).reindex(SAMPLES).to_string())
    for name in cls:
        say(f"\n[{name}] private SNVs on clonal segments: SNV cluster x level, per sample (SNV clusters with >= 10)")
        for smp in SAMPLES:
            t = pd.crosstab(pv[pv["sample"] == smp][name], pv[pv["sample"] == smp].level)
            t = t[t.sum(axis=1) >= 10]
            say(f"-- {smp}\n{t.to_string()}")
        figure(pv, name, out / f"colony_vaf_{name}.png")
    sc = pv[pv["sample"] == "SC14"]
    for name in cls:
        say(f"\n[{name}] SC14 private SNVs: level x SNV cluster")
        say(pd.crosstab(sc.level, sc[name]).to_string())

    if "pyclone" in cls:
        d, p_ = cls["decifer"], cls["pyclone"]
        say(f"\nadjusted Rand index DeCiFer vs PyClone-VI, all {n} SNVs: {ari(d, p_):.3f}")
        bd = pd.Series(d).map(pd.Series(d).value_counts()) >= a.large
        bp = pd.Series(p_).map(pd.Series(p_).value_counts()) >= a.large
        m = (bd & bp).to_numpy()
        say(f"  on SNVs in SNV clusters with >= {a.large} SNVs in both ({int(m.sum())} SNVs, "
            f"{len(set(d[m]))} DeCiFer x {len(set(p_[m]))} PyClone-VI SNV clusters): {ari(d[m], p_[m]):.3f}")
        priv = (pres.sum(1) == 1)
        say(f"  on private SNVs ({int(priv.sum())}): {ari(d[priv], p_[priv]):.3f}; on shared SNVs "
            f"({int((~priv).sum())}): {ari(d[~priv], p_[~priv]):.3f}")
        ct = pd.crosstab(pd.Series(d, name="decifer"), pd.Series(p_, name="pyclone"))
        ct.to_csv(out / "decifer_vs_pyclone.tsv", sep="\t")
        best = pd.DataFrame({"n": ct.sum(1), "pyclone_best": ct.idxmax(1),
                             "share_in_best": ct.max(1) / ct.sum(1)})
        say("  per DeCiFer SNV cluster: PyClone-VI SNV cluster holding most of its SNVs")
        say(best.round(3).to_string())
    (out / "validate.txt").write_text("\n".join(lines) + "\n")


def figure(pv, name, path):
    states = ["1,0", "1,1"]
    fig, axes = plt.subplots(len(COLONIES), 3, figsize=(11, 1.9 * len(COLONIES)), sharex="col")
    for r, smp in enumerate(COLONIES):
        t = pv[pv["sample"] == smp]
        top = t[name].value_counts().index[:len(SERIES)].tolist()
        col = {c: SERIES[j] for j, c in enumerate(top)}
        for k in range(3):
            ax = axes[r, k]
            if k < 2:
                u = t[t.state == states[k]]
                x, bins, ref = u.vaf, np.linspace(0, 1.05, 43), 1 / sum(int(z) for z in states[k].split(","))
                lab = f"VAF, state ({states[k]})"
            else:
                u = t
                x, bins, ref = t.vaf * t.copies, np.linspace(0, 2.1, 43), 1.0
                lab = "VAF (x + y), every clonal state"
            groups = [x[u[name] == c] for c in top] + [x[~u[name].isin(top)]]
            ax.hist(groups, bins=bins, stacked=True, color=[col[c] for c in top] + [OTHER],
                    label=[f"{c} (n={int((t[name] == c).sum())})" for c in top] + ["other"],
                    edgecolor="white", linewidth=0.5)
            for L, ls in zip([1, 0.5, 0.25], ["-", "--", ":"]):
                ax.axvline(L * ref, color="#4a4a48", lw=1, ls=ls)
            ax.set_title(f"{smp}: {lab}, n={len(u)}", fontsize=8)
            ax.tick_params(labelsize=7)
            ax.spines[["top", "right"]].set_visible(False)
            if k == 2:
                ax.legend(fontsize=6, title=f"{name} SNV cluster", title_fontsize=6, frameon=False)
    fig.suptitle(f"Private SNVs of each colony on clonally called segments, by {name} SNV cluster "
                 "(lines: founder, 1/2, 1/4 of founder VAF)", fontsize=9)
    fig.tight_layout()
    fig.savefig(path, dpi=110)
    plt.close(fig)


if __name__ == "__main__":
    main()
