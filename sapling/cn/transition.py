"""The transition matrix of Sapling-CN (decifer2 docs/methods/transition-matrix.md): the prior on the states of a clonal
tree as a Markov process along its edges, one per segment, and its parameters by hard EM (count estimates).

Q(a' | a), one copy number on one edge, with parameters gamma_plus, gamma_minus and xi:
  - Q(0 | 0) = 1 (a copy number at 0 stays at 0);
  - for a >= 1: Q(a | a) = 1 - gamma_plus - gamma_minus;
    Q(a + m | a) = gamma_plus (1 - xi) xi^(m - 1) / (1 - xi^(CAP - a)) for 1 <= m <= CAP - a (0 above the cap CAP,
    renormalized over the gains as the losses are over theirs);
    Q(a - m | a) = gamma_minus (1 - xi) xi^(m - 1) / (1 - xi^a) for 1 <= m <= a.
  - a >= CAP: no gain is possible, and the row is divided by 1 - gamma_plus so that it sums to 1.
On the edge into v the process starts from t_v times the parent's state (t_v = 2 on a doubling edge, else 1).

log P = sum_v eligible [1(v in W) log gamma_d + 1(v not in W) log(1 - gamma_d)]
      + sum_{v != root} sum_s [log Q(a_{v,s} | t_v a_{pi(v),s}) + log Q(b_{v,s} | t_v b_{pi(v),s})],
an edge into v eligible when no doubling lies on the path from the root to pi(v). The SNV part (mutated copy numbers)
is the prior on mutated copy numbers, already inside the SNV loss; it is not in log_prior.

This module is the Python reference of the C++ core (Scorer.set_transition, Scorer.log_prior)."""
import math
from dataclasses import dataclass, asdict

import numpy as np

CAP = 30
FLOOR = 1e-6  # the count estimates are clipped to [FLOOR, 1 - FLOOR] (a zero count would forbid a move for good)


@dataclass
class Params:
    gamma_plus: float
    gamma_minus: float
    xi: float
    gamma_d: float

    def as_dict(self):
        return asdict(self)

    def tuple(self):
        return (self.gamma_plus, self.gamma_minus, self.xi, self.gamma_d)


def log_q(a, a2, prm):
    """log Q(a2 | a) (-inf where Q is 0)."""
    gp, gm, xi = prm.gamma_plus, prm.gamma_minus, prm.xi
    if a == 0:
        return 0.0 if a2 == 0 else -math.inf
    if a2 < 0:
        return -math.inf
    norm = -math.log(1.0 - gp) if a >= CAP else 0.0  # no gain possible: the row renormalized
    if a2 == a:
        return math.log(1.0 - gp - gm) + norm
    if a2 > a:
        if a2 > CAP:
            return -math.inf
        m = a2 - a
        return math.log(gp) + math.log(1.0 - xi) + (m - 1) * math.log(xi) - math.log(1.0 - xi ** (CAP - a))
    m = a - a2
    return math.log(gm) + math.log(1.0 - xi) + (m - 1) * math.log(xi) - math.log(1.0 - xi ** a) + norm


def _starts(tree, num_segments):
    """(states, per non-root clone v its start (t_v a, t_v b) per segment)."""
    st = tree.states(num_segments)
    out = {}
    for v in range(1, tree.k):
        t = 2 if tree.dbl[v] is not None else 1
        p = tree.parent[v]
        out[v] = [(t * st[s][p][0], t * st[s][p][1]) for s in range(num_segments)]
    return st, out


def eligible(tree):
    """The clones v != root whose edge may carry a doubling: no doubling on the path from the root to pi(v)."""
    reg = tree.region()
    return [v for v in range(1, tree.k) if reg[tree.parent[v]] is None]


def log_prior(tree, num_segments, prm):
    """(log P_s per segment (array), doubling term): log P = sum_s log P_s + doubling term."""
    st, start = _starts(tree, num_segments)
    seg = np.zeros(num_segments)
    for v in range(1, tree.k):
        for s in range(num_segments):
            (a0, b0), (a1, b1) = start[v][s], st[s][v]
            seg[s] += log_q(a0, a1, prm) + log_q(b0, b1, prm)
    dt = 0.0
    for v in eligible(tree):
        dt += math.log(prm.gamma_d) if tree.dbl[v] is not None else math.log(1.0 - prm.gamma_d)
    return seg, dt


def counts(tree, num_segments):
    """The counts of the estimation (methods doc, "Estimation"): over the triples (v, s, a or b) whose start value is
    at least 1, n, n_plus (end > start), n_minus (end < start) and sum |end - start|; the doublings |W| and the
    eligible edges."""
    st, start = _starts(tree, num_segments)
    n = npl = nmi = 0
    tot = 0
    for v in range(1, tree.k):
        for s in range(num_segments):
            for h in range(2):
                a0, a1 = start[v][s][h], st[s][v][h]
                if a0 < 1:
                    continue
                n += 1
                d = a1 - a0
                npl += d > 0
                nmi += d < 0
                tot += abs(d)
    el = eligible(tree)
    return dict(n=n, n_plus=int(npl), n_minus=int(nmi), abs_delta=int(tot),
                doublings=sum(1 for v in el if tree.dbl[v] is not None), eligible=len(el))


def _clip(x):
    return float(min(max(x, FLOOR), 1.0 - FLOOR))


def estimate(c, gamma_sym=True):
    """Params from counts(): gamma_plus = n_plus / n, gamma_minus = n_minus / n (gamma_sym: both (n_plus + n_minus) /
    (2 n)), xi = 1 - (n_plus + n_minus) / sum |delta|, gamma_d = |W| / eligible edges; each clipped to
    [FLOOR, 1 - FLOOR], and gamma_plus + gamma_minus to at most 1 - FLOOR."""
    n, npl, nmi = c["n"], c["n_plus"], c["n_minus"]
    if gamma_sym:
        gp = gm = (npl + nmi) / (2.0 * n) if n else 0.0
    else:
        gp, gm = (npl / n, nmi / n) if n else (0.0, 0.0)
    gp, gm = _clip(gp), _clip(gm)
    if gp + gm > 1.0 - FLOOR:  # every copy number changes on every edge (small trees): Q(a | a) must stay positive
        x = (1.0 - FLOOR) / (gp + gm)
        gp, gm = gp * x, gm * x
    xi = 1.0 - (npl + nmi) / c["abs_delta"] if c["abs_delta"] else 0.0
    gd = c["doublings"] / c["eligible"] if c["eligible"] else 0.0
    return Params(gp, gm, _clip(xi), _clip(gd))
