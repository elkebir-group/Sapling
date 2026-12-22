"""Read-error rate nu of the HG008 instance (noise.json next to snvs.tsv), measured beforehand from the heterozygous
germline SNPs, as decifer2's HG008 loader does (`decifercn.hg008.het_snp_noise`).

python scripts/hg008_noise.py --decifer2 DIR --out DIR

nu is `decifercn.noise.read_error_rate` of the super-segment allele counts (ALPHA, BETA) of `data/HG008/
bulk_supersegmented.tsv` on the autosomes (the sex chromosomes of a male genome have no heterozygous SNPs), every
sample: the pooled BAF of the (segment, sample) pairs in the loss-of-heterozygosity mode, where every B-allele read is a
read error. One rate for every SNV row (--read-error auto of sapling.cn.grow reads error_rate); the per-sample rates
are recorded only. Calls decifer2's estimator (DIR on sys.path); writes OUT/noise.json.
"""
import argparse
import json
import os
import sys
from pathlib import Path

import numpy as np


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--decifer2", default=os.environ.get("DECIFER2_DIR"), required="DECIFER2_DIR" not in os.environ,
                    help="checkout of decifer2 with its data/HG008 (default $DECIFER2_DIR)")
    ap.add_argument("--out", required=True)
    a = ap.parse_args()
    root = Path(a.decifer2)
    sys.path.insert(0, str(root))
    import pandas as pd
    from decifercn.hg008 import AUTOSOMES, SAMPLES, _read_bins, _wide
    from decifercn.noise import read_error_rate

    sup = _read_bins(root / "data/HG008/bulk_supersegmented.tsv", None)
    missing = sorted(set(SAMPLES) - set(sup.SAMPLE))
    if missing:
        raise ValueError(f"samples missing from bulk_supersegmented.tsv: {missing}")
    seg0 = sup[["CHR", "START", "END"]].drop_duplicates().sort_values(["CHR", "START"]).reset_index(drop=True)
    idx = pd.MultiIndex.from_frame(seg0)
    AL, BE = _wide(sup, idx, "ALPHA", list(SAMPLES)), _wide(sup, idx, "BETA", list(SAMPLES))
    auto = np.isin(seg0.CHR.values, AUTOSOMES)
    nu = read_error_rate(np.where(auto[:, None], AL, np.nan), np.where(auto[:, None], BE, np.nan))
    out = dict(
        error_rate=float(nu.nu),
        source="decifercn.noise.read_error_rate on the autosomal super-segment ALPHA/BETA of "
               "data/HG008/bulk_supersegmented.tsv (heterozygous germline SNPs), all samples",
        samples=list(SAMPLES), error_rate_per_sample=[float(x) for x in nu.per_sample],
        cut=float(nu.cut), modes=[float(x) for x in nu.modes], loh_pairs_per_sample=[int(x) for x in nu.pairs],
        sensitivity={k: float(v) for k, v in nu.sensitivity.items()}, segments_autosomal=int(auto.sum()),
    )  # fmt: skip
    path = Path(a.out) / "noise.json"
    json.dump(out, open(path, "w"), indent=1)
    print(f"wrote {path}: nu = {out['error_rate']:.4g} (cut BAF {out['cut']:.4g}, modes {np.round(out['modes'], 4).tolist()})")
    print("per sample: " + ", ".join(f"{s} {x:.3g}" for s, x in zip(SAMPLES, out["error_rate_per_sample"])))


if __name__ == "__main__":
    main()
