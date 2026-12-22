"""Input data for Sapling-CN: SNV read counts and copy-number calls, in one or more samples.

`load_bulk` reads the input: snvs.tsv (snv, sample, segment, variant, total), cn.tsv
(segment, sample, x, y, fraction), and optionally clusters.tsv (snv, cluster), as written
by clonesim's generatebulk. The SNVs of a cluster are introduced on the same edge.
`load_bulk` also reads the optional copy_numbers.tsv (segment, sample, chat_a, chat_b, var_a, var_b, cov_ab, n_bins,
n_eff; written by scripts/hg008_copy_numbers.py; `copy_numbers=` names another file of the same columns, e.g.
copy_numbers_tau.tsv, whose variances carry the per-sample term tau_p^2 of `--tau median`): the observed mean copy numbers (hat c^a_sp, hat c^b_sp) of segment s in
sample p and their 2 x 2 covariance V_sp, the data of the Gaussian copy-number loss (grow.score, cn_loss "gaussian"),
and the optional mirrored_states.tsv (segment, x, y, samples): mirrored states (b, a) of C_s that join the candidate
states of segment s in the Gaussian mode only (Bulk.cn_states).
`load_noise` reads the optional noise.json of an instance (key error_rate: the read-error rate
nu of the SNV reads, measured beforehand, e.g. by scripts/hg008_noise.py).
`effective_counts` scales the reads of every SNV row by k_ip = 1 / (1 + (d_ip - 1) / (zeta_p + 1)) (the
beta-binomial's variance in a loss linear in the reads; grow.py precision_mode "effective").
`load_truth` reads the true tree of a clonesim instance (tree.tsv, node.tsv,
proportions.tsv), for evaluation only.
`load_clonesim` is the input of the single-sample prototype (run.py, search.py), which
also takes SNV clusters from the truth.
"""
import csv
import json
from dataclasses import dataclass, field
from pathlib import Path

import numpy as np

NORMAL = (1, 1)


@dataclass
class Data:
    v: np.ndarray            # variant reads per SNV
    d: np.ndarray            # total reads per SNV
    seg: np.ndarray          # segment index of each SNV, in 0..S-1
    mu: list                 # mu[s] = {state: fraction}, the copy-number calls
    chat: np.ndarray         # mean copy number per segment
    clusters: list           # clusters[c] = array of SNV indices
    groups: dict = field(default_factory=dict)  # (c, s) -> SNV indices of cluster c on segment s
    truth: dict = None
    weight: np.ndarray = None  # w_s, weight of the squared loss on the calls of segment s

    def __post_init__(self):
        if self.weight is None:
            self.weight = np.ones(len(self.mu))
        self.cluster_segments = []
        for c, idx in enumerate(self.clusters):
            segs = [int(s) for s in np.unique(self.seg[idx])]
            self.cluster_segments.append(segs)
            for s in segs:
                self.groups[(c, s)] = idx[self.seg[idx] == s]

    @property
    def num_segments(self):
        return len(self.mu)

    def cn_events(self, min_mu=1e-9):
        """Copy-number events (s, state): every non-normal state with a positive call."""
        return [(s, st) for s in range(self.num_segments) for st, m in sorted(self.mu[s].items())
                if st != NORMAL and m > min_mu]

    def cluster_prevalence(self, c):
        """Median cellular prevalence of cluster c, assuming one mutated copy."""
        idx = self.clusters[c]
        return float(np.median(np.minimum(1.0, self.v[idx] / np.maximum(self.d[idx], 1) * self.chat[self.seg[idx]])))


@dataclass
class Bulk:
    """Read counts and copy-number calls of n SNVs on S segments in P samples."""
    v: np.ndarray        # (n, P) variant reads
    d: np.ndarray        # (n, P) total reads
    seg: np.ndarray      # (n,) segment index of each SNV, in 0..S-1
    mu: list             # mu[p][s] = {state: fraction}, the copy-number calls
    snv_ids: np.ndarray  # (n,) SNV ids of the input
    segment_ids: np.ndarray  # (S,) segment ids of the input
    cluster: np.ndarray = None  # (n,) cluster index of each SNV, in 0..C-1 (None without clusters.tsv)
    # (P, S, 5): (hat c^a_sp, hat c^b_sp, var_a, var_b, cov_ab) of copy_numbers.tsv (None without it)
    copy_numbers: np.ndarray = None
    # mirrored[s]: states (b, a) that join the candidate states of s with cn_loss "gaussian" (mirrored_states.tsv)
    mirrored: list = None
    # (P, S) VAF denominators hat c_sp set from a tree (Search chat "tree"; tree_chat in grow.py); None: from the data
    vaf_denominator: np.ndarray = None
    # (P,) beta-binomial precision zeta_p of the SNV rows (None: +inf, the binomial or read-error loss); the default of
    # grow.solve / choose_multiplicities / score / make_scorer / Search when their `precision` is None
    precision: np.ndarray = None
    # (n, P) k_ip of effective_counts (v and d are then k v, k d, real-valued); None: the reads as read
    count_scale: np.ndarray = None
    # (P,) the zeta_p that effective_counts used (record only; the losses see binomial / read-error rows on k v, k d)
    effective_precision: np.ndarray = None

    def __post_init__(self):
        S = len(self.segment_ids)
        self.chat = np.array([[sum((a + b) * x for (a, b), x in self.mu[p][s].items()) for s in range(S)]
                              for p in range(self.num_samples)])
        self.snvs_of = [np.flatnonzero(self.seg == s) for s in range(S)]
        # w_{p,s}: the total reads of the SNVs of segment s in sample p (1 if it has none)
        self.weight = np.array([[float(self.d[self.snvs_of[s], p].sum()) or 1.0 for s in range(S)]
                                for p in range(self.num_samples)])

    @property
    def num_samples(self):
        return self.v.shape[1]

    def chat_of(self, cn_loss="fractions"):
        """(P, S) VAF denominators hat c_sp: from the calls mu (cn_loss "fractions"; self.chat) or hat c^a_sp + hat c^b_sp
        (cn_loss "gaussian"; vaf_denominator instead when it is set)."""
        if cn_loss == "fractions":
            return self.chat
        if cn_loss != "gaussian":
            raise ValueError(f"cn_loss must be 'fractions' or 'gaussian', not {cn_loss!r}")
        if self.copy_numbers is None:
            raise ValueError("cn_loss 'gaussian' needs copy_numbers (copy_numbers.tsv)")
        if self.vaf_denominator is not None:  # from the tree (chat "tree"); L_s keeps the observed pair
            return self.vaf_denominator
        return self.copy_numbers[:, :, 0] + self.copy_numbers[:, :, 1]

    def cn_states(self, s, cn_loss="fractions", min_mu=1e-9):
        """The copy-number states of segment s that need an event (the search's candidates): cn_events(s), and with
        cn_loss "gaussian" also the mirrored states of s (mirrored_states.tsv)."""
        out = self.cn_events(s, min_mu)
        if cn_loss == "gaussian" and self.mirrored is not None:
            out = sorted(set(out) | {b for b in self.mirrored[s] if b != NORMAL})
        return out

    def cn_precision(self):
        """(P, S, 2, 2) V_sp^-1 of copy_numbers."""
        x = self.copy_numbers
        V = np.stack([np.stack([x[..., 2], x[..., 4]], -1), np.stack([x[..., 4], x[..., 3]], -1)], -2)
        return np.linalg.inv(V)

    @property
    def num_segments(self):
        return len(self.segment_ids)

    def cn_events(self, s, min_mu=1e-9):
        """Copy-number states of segment s that need an event: not normal, called in some sample."""
        return sorted({b for p in range(self.num_samples) for b, m in self.mu[p][s].items() if b != NORMAL and m > min_mu})


def effective_counts(bulk, zeta):
    """A copy of bulk whose reads are the effective counts (k_ip v_ip, k_ip d_ip), k_ip = 1 / (1 + (d_ip - 1) /
    (zeta_p + 1)): the binomial (or read-error) loss on them has the beta-binomial's variance and stays linear in the
    reads, so merged rows (sums of k v, k d) are exact. zeta: (P,) precisions, +inf (or above 1e100) for k = 1 in that
    sample. The copy has precision None (its rows are binomial / read-error), count_scale k and effective_precision
    zeta; chat, snvs_of and weight are recomputed (weight = sum of k d per segment, used by cn_loss "fractions" only)."""
    import dataclasses
    if bulk.count_scale is not None:
        raise ValueError("the reads are already effective counts")
    z = np.asarray(zeta, dtype=float)
    if z.shape != (bulk.num_samples,) or not np.all(z > 0):
        raise ValueError(f"zeta must be one positive value per sample ({bulk.num_samples})")
    d = np.asarray(bulk.d, dtype=float)
    k = 1.0 / (1.0 + (d - 1.0) / (z[None, :] + 1.0))
    k = np.where(z[None, :] > 1e100, 1.0, k)
    out = dataclasses.replace(bulk, v=k * np.asarray(bulk.v, dtype=float), d=k * d, precision=None, count_scale=k,
                              effective_precision=z.copy())
    if hasattr(bulk, "groups"):
        out.groups = bulk.groups
    return out


def load_bulk(path, copy_numbers="copy_numbers.tsv"):
    """The instance at path; copy_numbers: the file of (hat c^a_sp, hat c^b_sp, V_sp) in it (default copy_numbers.tsv,
    read if present; another name must exist)."""
    path = Path(path)
    if copy_numbers != "copy_numbers.tsv" and not (path / copy_numbers).exists():
        raise FileNotFoundError(f"{path / copy_numbers}")
    snv, smp, sg, var, tot = [], [], [], [], []
    with open(path / "snvs.tsv", newline="") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            snv.append(int(r["snv"])); smp.append(int(r["sample"])); sg.append(int(r["segment"]))
            var.append(int(r["variant"])); tot.append(int(r["total"]))
    calls = {}
    with open(path / "cn.tsv", newline="") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            key = (int(r["sample"]), int(r["segment"]))
            calls.setdefault(key, {})[(int(r["x"]), int(r["y"]))] = float(r["fraction"])
    samples = sorted({p for p, _ in calls} | set(smp))
    segment_ids = np.array(sorted({s for _, s in calls} | set(sg)))
    snv_ids = np.array(sorted(set(snv)))
    pi = {p: j for j, p in enumerate(samples)}
    si = {s: j for j, s in enumerate(segment_ids.tolist())}
    ni = {m: j for j, m in enumerate(snv_ids.tolist())}
    n, P = len(snv_ids), len(samples)
    v, d = np.full((n, P), -1), np.full((n, P), -1)
    seg = np.full(n, -1)
    for m, p, s, a, t in zip(snv, smp, sg, var, tot):
        j = ni[m]
        if seg[j] >= 0 and seg[j] != si[s]:
            raise ValueError(f"SNV {m} lies on two segments")
        seg[j], v[j, pi[p]], d[j, pi[p]] = si[s], a, t
    if (v < 0).any():
        raise ValueError("snvs.tsv must have every SNV in every sample")
    mu = [[calls.get((p, s), {NORMAL: 1.0}) for s in segment_ids.tolist()] for p in samples]
    cluster = None
    if (path / "clusters.tsv").exists():
        cl = {}
        with open(path / "clusters.tsv", newline="") as fh:
            for r in csv.DictReader(fh, delimiter="\t"):
                cl[int(r["snv"])] = int(r["cluster"])
        if set(cl) != set(ni):
            raise ValueError("clusters.tsv must have every SNV of snvs.tsv")
        ids = sorted(set(cl.values()))
        ci = {c: j for j, c in enumerate(ids)}
        cluster = np.array([ci[cl[m]] for m in snv_ids.tolist()])
    cn_file, copy_numbers = copy_numbers, None
    if (path / cn_file).exists():
        copy_numbers = np.full((P, len(segment_ids), 5), np.nan)
        with open(path / cn_file, newline="") as fh:
            for r in csv.DictReader(fh, delimiter="\t"):
                p, s = int(r["sample"]), int(r["segment"])
                if p not in pi or s not in si:
                    continue
                copy_numbers[pi[p], si[s]] = [float(r[c]) for c in ("chat_a", "chat_b", "var_a", "var_b", "cov_ab")]
        if np.isnan(copy_numbers).any():
            raise ValueError(f"{cn_file} must have every (segment, sample) of the instance")
    mirrored = None
    if (path / "mirrored_states.tsv").exists():
        mirrored = [[] for _ in segment_ids]
        with open(path / "mirrored_states.tsv", newline="") as fh:
            for r in csv.DictReader(fh, delimiter="\t"):
                if int(r["segment"]) in si:
                    mirrored[si[int(r["segment"])]].append((int(r["x"]), int(r["y"])))
    return Bulk(v=v, d=d, seg=seg, mu=mu, snv_ids=snv_ids, segment_ids=segment_ids, cluster=cluster,
                copy_numbers=copy_numbers, mirrored=mirrored)


def load_noise(path):
    """The instance's noise.json as a dict ({} if absent): error_rate, the read-error rate nu of every SNV row."""
    f = Path(path) / "noise.json"
    return json.load(open(f)) if f.exists() else {}


def load_precision(path):
    """The instance's precision.json (zeta: the beta-binomial precision zeta_p of the SNV rows per sample, in the
    instance's sample order; window, balanced segments, bins, source). Raises if absent."""
    f = Path(path) / "precision.json"
    if not f.exists():
        raise FileNotFoundError(f"{f}: no precision.json (precision 'auto')")
    return json.load(open(f))


def _read_clonesim(path):
    """Topology (node 0 is the root, nodes in preorder), states, copies of mutated alleles,
    and proportions of a clonesim instance, with its node, segment and SNV ids."""
    path = Path(path)
    edges = [tuple(map(int, l.split())) for l in open(path / "tree.tsv") if l.strip()]
    par = {c: p for p, c in edges}
    nodes = sorted({x for e in edges for x in e})
    root = next(x for x in nodes if x not in par)
    ch = {x: [] for x in nodes}
    for p, c in edges:
        ch[p].append(c)
    order, stack = [], [root]
    while stack:
        x = stack.pop()
        order.append(x)
        stack.extend(sorted(ch[x], reverse=True))
    idx = {x: j for j, x in enumerate(order)}
    parent = [-1] + [idx[par[x]] for x in order[1:]]
    k = len(order)

    states, mult, snv_seg = {}, {}, {}
    with open(path / "node.tsv", newline="") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            j, s, m = idx[int(r["node"])], int(r["segment"]), int(r["m"])
            states.setdefault(s, [None] * k)[j] = (int(r["x"]), int(r["y"]))
            if m >= 0:
                mult.setdefault(m, np.zeros(k, dtype=int))[j] = int(r["xbar"]) + int(r["ybar"])
                snv_seg[m] = s

    rows = [l.split() for l in open(path / "proportions.tsv").read().splitlines()[1:] if l.strip()]
    u = np.zeros((len(rows[0]) - 1, k))
    for r in rows:
        u[:, idx[int(r[0])]] = [float(x) for x in r[1:]]
    u /= u.sum(axis=1, keepdims=True)
    return dict(parent=parent, labels=order, states=states, mult=mult, snv_seg=snv_seg, u=u)


def load_truth(path, bulk):
    """The true tree of a clonesim instance, indexed like `bulk`: parent (node 0 is the
    normal clone), states[s][v], copies M (n x k) of every SNV, usages u (P x k), the node
    where each SNV arises, and the node where each called copy-number state first appears."""
    t = _read_clonesim(path)
    parent, k = t["parent"], len(t["parent"])
    states = [t["states"][s] for s in bulk.segment_ids.tolist()]
    M = np.array([t["mult"][m] for m in bulk.snv_ids.tolist()])
    arises = np.array([next(w for w in range(k) if M[i, w] > 0 and (parent[w] < 0 or M[i, parent[w]] == 0))
                       for i in range(len(M))])
    event_node = []
    for s in range(bulk.num_segments):
        first = {}
        for w in range(1, k):
            b = states[s][w]
            if b != states[s][parent[w]] and b not in first:
                first[b] = w
        event_node.append({b: first[b] for b in bulk.cn_events(s) if b in first})
    return dict(parent=parent, labels=t["labels"], states=states, M=M, u=t["u"], arises=arises,
                event_node=event_node)


def load_clonesim(path, sample=0):
    """One sample of an instance with snvs.tsv and cn.tsv (from generatebulk), as Data,
    with SNV clusters and the truth from the clonesim files."""
    bulk = load_bulk(path)
    t = _read_clonesim(path)
    parent, labels = t["parent"], t["labels"]
    k = len(parent)
    states = [t["states"][s] for s in bulk.segment_ids.tolist()]
    M = np.array([t["mult"][m] for m in bulk.snv_ids.tolist()])
    keep = np.flatnonzero(M.any(axis=1))
    M, seg = M[keep], bulk.seg[keep]
    v, d = bulk.v[keep, sample], bulk.d[keep, sample]
    mu = bulk.mu[sample]
    chat = bulk.chat[sample]
    u = t["u"][sample]

    # clusters: SNVs grouped by the node where they arise
    intro = np.array([next(w for w in range(k) if M[i, w] > 0 and (parent[w] < 0 or M[i, parent[w]] == 0))
                      for i in range(len(M))])
    cl_nodes = sorted(set(intro.tolist()))
    clusters = [np.flatnonzero(intro == w) for w in cl_nodes]
    cn = [{s: states[s][w] for s in range(len(states)) if w > 0 and states[s][w] != states[s][parent[w]]}
          for w in range(k)]
    truth = dict(parent=parent, states=states, mults=M, u=u, labels=labels,
                 cluster=[cl_nodes.index(w) if w in cl_nodes else -1 for w in range(k)], cn=cn)
    return Data(v=v, d=d, seg=seg, mu=mu, chat=chat, clusters=clusters, truth=truth)
