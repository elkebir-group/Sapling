"""Per-read records at the SNVs of the HG008 artifact test, step 1 of 2.

python scripts/hg008_artifact_reads.py --instance INSTANCE_V2 --v1-instance INSTANCE_V1 \
    --recurring RECURRING_LOW_TSV --out DIR [--hg008 DATA_DIR] [--jobs 4]

SNV sets (written to DIR/snv_sets.tsv):
  test     every SNV of pattern SNV clusters 45 47 49 50 53 61 62 69 74 76 82 (clusters_pattern.tsv)
  control  400 SNVs drawn from pattern SNV clusters 1 and 3 (truncal), numpy default_rng(20261205)
  rec128   the v1 recurring-low SNVs still kept in instance_v2 (joined on chrom, pos, ref, alt)

Files: the 14 tumor files (p2, p13, p21, p23, p41, p100, 8 colonies), the deep normal sample CRAM (2022, 1000G GRCh38
analysis set) and the 9a normal BAM (GIAB v3 GRCh38 without alts; same chr1-22 sequence). The CRAMs (normal 2022, p2,
p13: BCM 2025 batch) are decoded with the GRCh38 no-alt analysis set FASTA, whose chr1-22 MD5s equal their @SQ M5.
p23 is the BCM Illumina 195x BAM (GIAB v3 GRCh38). The 840-SNV test (snv_sets.tsv, reads/) used the first 11 tumor
files only; p2, p13 and p23 were added for the all-SNV mode (--all --files p2,p13,p23).

Read filters: drop flag 0xF04 (unmapped, secondary, QC fail, duplicate, supplementary); no MAPQ or base-quality filter
here (both are features). Reads with a deletion or reference skip at the SNV are dropped. Overlapping mates: one read
per query name is kept (the one with the higher base quality at the SNV), so a fragment counts once.

Per read: allele (0 ref, 1 alt, 2 other base), MAPQ, strand (1 reverse), distance of the SNV base to the nearer end of
the aligned part of the read, base quality at the SNV, soft-clipped (any S in the CIGAR), indel in the read (any I or D),
and the reference positions of the other substitutions (aligned bases != reference, base quality >= 20, the SNV itself
excluded). Output: DIR/reads/<file>.tsv.gz, one row per read; progress is printed every 100 SNVs.
"""
import argparse
import gzip
import os
import time
from multiprocessing import Pool
from pathlib import Path

import numpy as np
import pandas as pd
import pysam

TEST = [45, 47, 49, 50, 53, 61, 62, 69, 74, 76, 82]
TRUNCAL = [1, 3]
N_CONTROL = 400
SEED = 20261205
# in the HG008 data directory (--hg008)
REF = "ref/GRCh38_no_alt.fna"
FILES = {s: f"{s}_bam.bam" for s in ["p21", "p41", "p100"]}
FILES.update({s: f"clonal/{s}_bam.bam" for s in ["2D6", "2E6", "3E4", "SC6", "SC9", "SC14", "SC24", "SC28"]})
FILES["p2"] = "other_passages/BCM_HTB3066_MGH3066_p2_MGH3066_p2_1.cram"
FILES["p13"] = "other_passages/BCM_HTB3066_MGH3066_p13_MGH3066_p13_1.cram"
FILES["p23"] = "p23/HG008-T_Illumina_195x_GRCh38-GIABv3.bam"
FILES["normal2022"] = "normal/2022/HG008-N_Illumina_150x_GRCh38.hgv.cram"
FILES["normal9a"] = "normal/HG008-N-D-9a_ILMN-NovaSeqX_145X_GRCh38-GIABv3.bam"
FLAG_DROP = 0xF04
WIN = 400
K = ["chrom", "pos", "ref", "alt"]


def snv_sets(a):
    inst = Path(a.instance)
    meta = pd.read_csv(inst / "snvs_meta.tsv", sep="\t")[["snv"] + K]
    cl = pd.read_csv(inst / "clusters_pattern.tsv", sep="\t")
    meta = meta.merge(cl, on="snv")
    test = meta[meta.cluster.isin(TEST)].assign(set="test")
    tr = meta[meta.cluster.isin(TRUNCAL)].sort_values("snv")
    rng = np.random.default_rng(SEED)
    ctrl = tr.iloc[np.sort(rng.choice(len(tr), N_CONTROL, replace=False))].assign(set="control")
    m1 = pd.read_csv(Path(a.v1_instance) / "snvs_meta.tsv", sep="\t")[K + ["snv"]].rename(columns={"snv": "snv_v1"})
    r1 = pd.read_csv(a.recurring, sep="\t").rename(columns={"snv": "snv_v1"})
    m1 = m1.merge(r1[["snv_v1", "recurring_low"]], on="snv_v1")
    rec = meta.merge(m1[m1.recurring_low.eq(True)][K], on=K).assign(set="rec128")
    return pd.concat([test, ctrl, rec], ignore_index=True)


def one_file(job):
    name, path, ref_fa, snvs, out = job
    t0 = time.time()
    bam = pysam.AlignmentFile(path, reference_filename=ref_fa if path.endswith(".cram") else None)
    fa = pysam.FastaFile(ref_fa)
    n = 0
    with gzip.open(out, "wt") as fh:
        fh.write("snv\tallele\tmapq\trev\tdist_end\tbq\tsoftclip\tindel\tother_mm\n")
        for k, (snv, chrom, pos, ref, alt) in enumerate(snvs):
            p0 = pos - 1
            lo = max(0, p0 - WIN)
            rseq = fa.fetch(chrom, lo, p0 + WIN + 1).upper()
            best = {}
            for r in bam.fetch(chrom, p0, p0 + 1):
                if r.flag & FLAG_DROP:
                    continue
                cig = r.cigartuples or []
                simple = not any(op in (1, 2, 3) for op, _ in cig)
                pairs = None
                if simple:  # no I/D/N: aligned bases are contiguous on both sequences
                    if not (r.reference_start <= p0 < r.reference_end):
                        continue
                    qpos = r.query_alignment_start + (p0 - r.reference_start)
                else:
                    qpos = None
                    pairs = r.get_aligned_pairs(matches_only=True)
                    for qp, rp in pairs:
                        if rp == p0:
                            qpos = qp
                            break
                    if qpos is None:
                        continue
                qs, ql = r.query_sequence, r.query_qualities
                b = qs[qpos]
                bq = ql[qpos] if ql is not None else -1
                prev = best.get(r.query_name)
                if prev is not None and prev[5] >= bq:
                    continue
                allele = 0 if b == ref else (1 if b == alt else 2)
                qa0, qa1 = r.query_alignment_start, r.query_alignment_end
                dist = min(qpos - qa0, qa1 - 1 - qpos)
                soft = int(any(op == 4 for op, _ in cig))
                indel = int(any(op in (1, 2) for op, _ in cig))
                mm = []
                if r.has_tag("NM") and r.get_tag("NM") == 0:
                    pairs = ()  # no substitution anywhere in the read
                elif pairs is None:
                    pairs = zip(range(qa0, qa1), range(r.reference_start, r.reference_end))
                for qp, rp in pairs:
                    if rp == p0 or rp < lo or rp - lo >= len(rseq):
                        continue
                    rb = rseq[rp - lo]
                    if rb == "N" or qs[qp] == rb or (ql is not None and ql[qp] < 20):
                        continue
                    mm.append(rp + 1)
                best[r.query_name] = (snv, allele, r.mapping_quality, int(r.is_reverse), dist, bq, soft, indel,
                                      ",".join(map(str, mm)))
            for row in best.values():
                fh.write("\t".join(map(str, row)) + "\n")
                n += 1
            if (k + 1) % 500 == 0:
                print(f"[{name}] {k + 1}/{len(snvs)} SNVs, {n} reads, {time.time() - t0:.0f}s", flush=True)
    print(f"[{name}] done {len(snvs)} SNVs, {n} reads, {time.time() - t0:.0f}s", flush=True)
    return name


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--instance", required=True)
    ap.add_argument("--v1-instance", required=True)
    ap.add_argument("--recurring", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--hg008", default=os.environ.get("HG008_DIR"), required="HG008_DIR" not in os.environ,
                    help="HG008 data directory with the read files and ref/ (default $HG008_DIR)")
    ap.add_argument("--jobs", type=int, default=4)
    ap.add_argument("--files", default=None, help="comma list of file names (default all)")
    ap.add_argument("--all", action="store_true",
                    help="every SNV of --instance; writes OUT/reads_all/<file>/<chrom>.tsv.gz, one job per (file, chrom)")
    a = ap.parse_args()
    out = Path(a.out)
    ref_fa, files = f"{a.hg008}/{REF}", {nm: f"{a.hg008}/{f}" for nm, f in FILES.items()}
    names = a.files.split(",") if a.files else list(FILES)
    if a.all:
        meta = pd.read_csv(Path(a.instance) / "snvs_meta.tsv", sep="\t")[["snv"] + K].sort_values(["chrom", "pos"])
        print(f"all mode: {len(meta)} SNVs, {len(names)} files", flush=True)
        jobs = []
        for nm in names:
            (out / "reads_all" / nm).mkdir(parents=True, exist_ok=True)
            for ch, g in meta.groupby("chrom"):
                o = out / "reads_all" / nm / f"{ch}.tsv.gz"
                if not Path(str(o) + ".done").exists():
                    jobs.append((f"{nm}/{ch}", files[nm], ref_fa, list(g.itertuples(index=False, name=None)), str(o)))
        jobs.sort(key=lambda j: -len(j[3]))
        print(f"{len(jobs)} (file, chrom) jobs to run", flush=True)
        t0 = time.time()
        with Pool(a.jobs) as pool:
            for k, nm in enumerate(pool.imap_unordered(one_file, jobs)):
                Path(str(out / "reads_all" / nm) + ".tsv.gz.done").touch()
                print(f"== {k + 1}/{len(jobs)} jobs done ({nm}), {time.time() - t0:.0f}s", flush=True)
        return
    (out / "reads").mkdir(parents=True, exist_ok=True)
    s = snv_sets(a)
    s.to_csv(out / "snv_sets.tsv", sep="\t", index=False)
    print(s.groupby("set").snv.nunique().to_string(), flush=True)
    u = s.drop_duplicates("snv").sort_values(["chrom", "pos"])
    snvs = list(u[["snv"] + K].itertuples(index=False, name=None))
    jobs = [(nm, files[nm], ref_fa, snvs, str(out / "reads" / f"{nm}.tsv.gz")) for nm in names
            if not (out / "reads" / f"{nm}.tsv.gz.done").exists()]
    # largest-first is irrelevant (I/O bound); keep the CRAM early since it decodes slowest
    jobs.sort(key=lambda j: j[0] != "normal2022")
    with Pool(a.jobs) as pool:
        for nm in pool.imap_unordered(one_file, jobs):
            (out / "reads" / f"{nm}.tsv.gz.done").touch()


if __name__ == "__main__":
    main()
