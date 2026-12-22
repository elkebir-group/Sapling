"""Clone trees whose edges carry events.

Node 0 is the normal clone, in state (1, 1) on every segment. Every other edge carries
SNV clusters (any number), copy-number events (at most one per segment) or a doubling, and
at least one event. A copy-number event (s, B) sets segment s to state B, and a node's
state on s is that of the nearest event on s at or above it. An allele with zero copies
stays lost. A copy-number event may be absent from the tree; its call then counts as
unexplained in the loss.

A doubling on the edge into w (dbl[w], an id) sets every segment from (a, b) at the parent
to (2a, 2b) at w (decifer2 docs/methods/whole-genome-doubling.md). At most one doubling lies
on any path from the root, and a doubling edge carries no copy-number event (SNV clusters
are allowed), unless Tree.dev (Search(doubling_events="on")): then a copy-number event on a doubling edge acts after
the doubling (the state of s at w is the event's state, else (2a, 2b)), must change the doubled state, and an SNV on
such an edge with an event on its segment has three SNV birth positions (before the doubling, between it and the
event, after the event; snv_option_table). Placing a doubling on a clone (dev) absorbs the clone's events that equal
the doubled state. The region of a node is the doubling at or above it (None: above every
doubling). Each copy-number event (s, B) is placed at most once per region (no homoplasy
within a region), so the event key carries its region: ("s", s, B) above every doubling,
("s", s, B, d) below doubling d. A doubling is the event ("d", d). States reached by a
doubling are not acquisitions.

With recurrence (Tree.valid(recurrence=True), Search(recurrence="on")) a copy-number event (s, B) may lie on several
edges (different branches, or again on one path after s left B); every copy-number event must then change the state
of its clone. A copy-number event is then named by (key, clone): its key as in events_at (("s", s, B) or
("s", s, B, d)) and the clone v whose edge carries it (instances() lists them). node_of() raises ValueError on such a
tree (a key has no single node); node_of(cn=False) maps the clusters and doublings only, which stay unique, and
remove(e, u, at=v) removes the copy-number event e from clone v.
"""
from itertools import product
from math import comb

import numpy as np

from .data import NORMAL


class Tree:
    __slots__ = ("parent", "clusters", "cn", "dbl", "_states", "_region", "dev")

    def __init__(self, parent, clusters, cn, dbl=None, dev=False):
        self.parent = list(parent)
        self.clusters = [set(x) for x in clusters]
        self.cn = [dict(x) for x in cn]
        self.dbl = [None] * len(self.parent) if dbl is None else list(dbl)  # doubling id on the edge into v, or None
        self.dev = bool(dev)  # copy-number events allowed on a doubling edge (Search(doubling_events="on"))
        self._states = None
        self._region = None

    @classmethod
    def trunk(cls, num_clusters):
        """The normal clone and one tumor clone that carries every SNV cluster."""
        return cls([-1, 0], [set(), set(range(num_clusters))], [{}, {}])

    @property
    def k(self):
        return len(self.parent)

    def copy(self):
        return Tree(self.parent, self.clusters, self.cn, self.dbl, self.dev)

    @property
    def has_doubling(self):
        return any(x is not None for x in self.dbl)

    def doubled(self):
        """Per node, whether the edge into it is a doubling."""
        return [x is not None for x in self.dbl]

    def doublings(self):
        """The doubling ids in the tree, sorted."""
        return sorted(x for x in self.dbl if x is not None)

    def region(self):
        """region[v]: the id of the doubling at or above v (on the path from the root, v included), or None."""
        if self._region is None:
            r = [None] * self.k
            if self.has_doubling:
                for v in self.preorder()[1:]:
                    r[v] = self.dbl[v] if self.dbl[v] is not None else r[self.parent[v]]
            self._region = r
        return self._region

    def changes(self, w, s, num_segments):
        """Whether the edge into w changes segment s: a copy-number event on s, or a doubling of a
        state other than (0, 0)."""
        if s in self.cn[w]:
            return True
        if self.dbl[w] is None:
            return False
        st = self.states(num_segments)[s]
        return st[self.parent[w]] != st[w]

    def children(self):
        ch = [[] for _ in range(self.k)]
        for v in range(1, self.k):
            ch[self.parent[v]].append(v)
        return ch

    def preorder(self):
        ch, out, stack = self.children(), [], [0]
        while stack:
            x = stack.pop()
            out.append(x)
            stack.extend(reversed(ch[x]))
        return out

    def states(self, num_segments):
        """states[s][v] for every segment and node."""
        if self._states is None:
            st = [[NORMAL] * self.k for _ in range(num_segments)]
            for v in self.preorder()[1:]:
                p = self.parent[v]
                if self.dbl[v] is not None:  # a copy-number event on a doubling edge acts after the doubling
                    for s in range(num_segments):
                        a, b = st[s][p]
                        st[s][v] = self.cn[v].get(s, (2 * a, 2 * b)) if self.cn[v] else (2 * a, 2 * b)
                    continue
                for s in range(num_segments):
                    st[s][v] = self.cn[v].get(s, st[s][p])
            self._states = st
        return self._states

    def valid(self, num_segments, recurrence=False):
        """An allele with zero copies cannot be regained. With doublings also: at most one doubling
        on any path from the root, no copy-number event on a doubling edge, each doubling id once,
        each copy-number event (s, B) at most once per region, and every copy-number event changes
        the state of its clone (below a doubling the parent's state may already be B, which
        without doublings cannot happen to a tree built by moves, since B is placed once).

        recurrence: a copy-number event (s, B) may be placed on several edges (different branches, or again on
        one path after s left B); every copy-number event must change the state of its clone (with or without
        doublings), and the doubling rules stay.

        A clone with a doubling and no cluster must differ from its parent on some segment (doubling_events: its
        copy-number events may undo the doubling); fastppm-CN has no usage for a clone equal to its parent."""
        st = self.states(num_segments)
        for v in range(1, self.k):
            p, t = self.parent[v], 2 if self.dbl[v] is not None else 1  # base_state(v, s), inline
            for s in self.cn[v]:
                (a0, b0), (a1, b1) = st[s][p], st[s][v]
                a0, b0 = t * a0, t * b0
                if (a0 == 0 and a1 > 0) or (b0 == 0 and b1 > 0):
                    return False
                if recurrence and (a0, b0) == st[s][v]:
                    return False
        if not self.has_doubling:  # one region; a dropped doubling can leave the same event on two edges
            return recurrence or not self.has_recurrence()
        reg, ids, seen = self.region(), set(), set()
        for v in range(1, self.k):
            d = self.dbl[v]
            if d is not None:
                if (self.cn[v] and not self.dev) or reg[self.parent[v]] is not None or d in ids:
                    return False
                ids.add(d)
                # copy-number events that undo the doubling on every segment, and no SNVs: the clone is its parent
                if self.cn[v] and not self.clusters[v] and all(x[v] == x[self.parent[v]] for x in st):
                    return False
            for s, b in self.cn[v].items():
                key = (s, b, reg[v])
                if (key in seen and not recurrence) or self.base_state(v, s, num_segments) == b:
                    return False
                seen.add(key)
        return True

    def base_state(self, v, s, num_segments):
        """The state on s that a copy-number event on the edge into v acts on: the parent's state, or (a doubling edge,
        doubling_events on) the doubled parent state (2a, 2b)."""
        a, b = self.states(num_segments)[s][self.parent[v]]
        return (2 * a, 2 * b) if self.dbl[v] is not None else (a, b)

    def num_events(self):
        """The events of the budget: every (edge, segment) copy-number event and every doubling count 1."""
        return sum(len(x) for x in self.cn) + sum(x is not None for x in self.dbl)

    def recurrent(self):
        """{(s, B): edges} of the copy-number events (s, B) placed on more than one edge."""
        at = {}
        for v in range(1, self.k):
            for s, b in self.cn[v].items():
                at.setdefault((s, tuple(b)), []).append(v)
        return {e: vs for e, vs in at.items() if len(vs) > 1}

    def has_recurrence(self):
        """Whether an event key (events_at) appears on more than one edge."""
        seen, n = set(), 0
        reg = self.region() if self.has_doubling else None
        for v in range(1, self.k):
            r = None if reg is None else reg[v]
            for s, b in self.cn[v].items():
                seen.add((s, b, r))
                n += 1
        return len(seen) < n

    def events_at(self, v):
        """Events on the edge into v: ("c", c), ("s", s, B) (or ("s", s, B, d) below doubling d), ("d", d)."""
        out = {("c", c) for c in self.clusters[v]}
        r = self.region()[v] if self.has_doubling else None
        if r is None:
            out |= {("s", s, b) for s, b in self.cn[v].items()}
        else:
            out |= {("s", s, b, r) for s, b in self.cn[v].items()}
        if self.dbl[v] is not None:
            out.add(("d", self.dbl[v]))
        return out

    def instances(self):
        """{key: [clones]}: for every copy-number event key of events_at (("s", s, B) or ("s", s, B, d)), the clones
        whose edges carry it, in index order. Without recurrence each list has one clone; with recurrence a copy-number
        event is the pair (key, clone)."""
        out = {}
        for v in range(1, self.k):
            for e in self.events_at(v):
                if e[0] == "s":
                    out.setdefault(e, []).append(v)
        return out

    def node_of(self, cn=True):
        """event -> node, for the events in the tree, as ('c', c) and ('s', s, state). Raises ValueError for a tree
        with a recurrent event (on several edges; see valid(recurrence=True)): the event has no single node.
        cn False: the clusters and doublings only (unique in every tree; never raises)."""
        out = {}
        for v in range(1, self.k):
            for e in self.events_at(v):
                if not cn and e[0] == "s":
                    continue
                if e in out:
                    raise ValueError(f"event {e} lies on edges {out[e]} and {v} (recurrence): node_of is not defined")
                out[e] = v
        return out

    def key(self):
        """Canonical form: the set of (events of a node, events of its parent). With doublings, the
        nested form of the tree with doubling ids and region tags left out (both are arbitrary or
        set by the position), so trees that differ only in the ids of their doublings are equal."""
        if self.has_doubling or self.has_recurrence():  # with a recurrent event, node labels need not be unique
            ch, rep = self.children(), [None] * self.k
            for v in reversed(self.preorder()):
                ev = tuple(sorted(("d",) if e[0] == "d" else e[:3] for e in self.events_at(v)))
                rep[v] = (ev, tuple(sorted(rep[c] for c in ch[v])))
            return ("doubling" if self.has_doubling else "recurrent", rep[0])
        lab = [frozenset(self.events_at(v)) for v in range(self.k)]
        lab[0] = frozenset([("root",)])
        return frozenset((lab[v], lab[self.parent[v]]) for v in range(1, self.k))

    # ------------------------------------------------------------------ edits

    def has_slot(self, v, event):
        """A cluster fits on any edge; a copy-number event on one without a doubling or an event on its
        segment; a doubling on one without a doubling or copy-number events."""
        if v <= 0:
            return False
        if event[0] == "c":
            return True
        if event[0] == "d":
            return self.dbl[v] is None and (self.dev or not self.cn[v])
        return event[1] not in self.cn[v] and (self.dev or self.dbl[v] is None)

    def place(self, event, v):
        """Copy of the tree with `event` added on the edge into v (None if v has no slot for it). A
        copy-number event takes the region of v (its region tag, if any, is not kept)."""
        if not self.has_slot(v, event):
            return None
        t = self.copy()
        if event[0] == "c":
            t.clusters[v].add(event[1])
        elif event[0] == "d":
            t.dbl[v] = event[1]
            if t.dev:  # an event of v that equals the doubled state is now the doubling's (absorbed)
                for s in [s for s, x in t.cn[v].items() if tuple(x) == tuple(2 * y for y in self.state_of(self.parent[v], s))]:
                    del t.cn[v][s]
        else:
            t.cn[v][event[1]] = event[2]
        return t

    def state_of(self, x, s):
        """The state of clone x on segment s (as states(), for one clone and segment)."""
        path = []
        while x > 0:
            path.append(x)
            x = self.parent[x]
        st = NORMAL
        for y in reversed(path):
            if self.dbl[y] is not None:
                st = (2 * st[0], 2 * st[1])
            st = self.cn[y].get(s, st)
        return tuple(st)

    def expand(self, event, u, num_segments, new_clone=True, existing=True, tags=False, region_only=False,
               recurrence=False):
        """Trees with `event` added: on a new clone (a leaf, or splitting an edge) and/or on an
        existing edge. Returns (tree, initial usages) pairs; a new clone gets index k. The
        usages u have the clones on the last axis (one row per sample, or a single vector).
        With tags, (tree, usages, tag) with tag ("leaf", p), ("split", p, v) or ("on", v).
        region_only: only targets inside the region named by the event's tag (in_region).
        recurrence: the trees are kept if valid(recurrence=True)."""
        tg = []
        if new_clone:
            ch = self.children()
            for p in range(self.k):
                tg.append(("leaf", p))
                tg += [("split", p, v) for v in ch[p]]
        if existing:
            tg += [("on", v) for v in range(1, self.k)]
        if region_only:
            tg = [x for x in tg if in_region(self, x, event)]
        out = [self.expand_at(event, u, x) + (x,) for x in tg]
        out = [x for x in out if x[0] is not None and x[0].valid(num_segments, recurrence=recurrence)]
        return out if tags else [x[:2] for x in out]

    def expand_at(self, event, u, tag):
        """(tree, usages) with `event` added at one place (see expand); tree None if the clone
        has no slot for it. A new leaf under p takes half of the usage of p; a new clone that
        splits the edge into v starts with usage 0."""
        if tag[0] == "leaf":
            p = tag[1]
            t = Tree(self.parent + [p], self.clusters + [set()], self.cn + [{}], self.dbl + [None], self.dev).place(event, self.k)
            uu = np.append(u, u[..., p:p + 1] / 2, axis=-1)
            uu[..., p] /= 2
            return t, uu
        if tag[0] == "split":
            p, v = tag[1], tag[2]
            t = Tree(self.parent + [p], self.clusters + [set()], self.cn + [{}], self.dbl + [None], self.dev)
            t.parent[v] = self.k
            return t.place(event, self.k), np.append(u, np.zeros_like(u[..., :1]), axis=-1)
        return self.place(event, tag[1]), np.array(u)

    def remove(self, event, u, at=None):
        """(tree without `event`, usages, index of the contracted node or None). A node left
        without events is contracted into its parent, which takes its usage. at: the clone whose
        copy-number event `event` is removed (needed when the event is recurrent; it must carry it);
        a cluster or doubling is found without it."""
        u = np.array(u)
        if at is not None:
            if event[0] != "s" or event not in self.events_at(at):
                raise ValueError(f"clone {at} does not carry the copy-number event {event}")
            v = at
        elif event[0] == "s":
            vs = self.instances().get(event, [])
            if not vs:
                return self.copy(), u, None
            if len(vs) > 1:
                raise ValueError(f"event {event} lies on edges {vs} (recurrence): name the clone (at)")
            v = vs[0]
        else:
            node = self.node_of(cn=False)
            if event not in node:
                return self.copy(), u, None
            v = node[event]
        t = self.copy()
        if event[0] == "c":
            t.clusters[v].discard(event[1])
        elif event[0] == "d":
            t.dbl[v] = None
        else:
            del t.cn[v][event[1]]
        if t.clusters[v] or t.cn[v] or t.dbl[v] is not None:
            return t, u, None
        p = t.parent[v]
        u[..., p] += u[..., v]
        keep = [w for w in range(t.k) if w != v]
        new = {w: j for j, w in enumerate(keep)}
        par = [-1 if t.parent[w] < 0 else new[p if t.parent[w] == v else t.parent[w]] for w in keep]
        return (Tree(par, [t.clusters[w] for w in keep], [t.cn[w] for w in keep], [t.dbl[w] for w in keep], t.dev),
                u[..., keep], v)

    # ------------------------------------------------------- SNV copy counts

    def snv_options(self, w, s, num_segments, cap=256):
        """Copy-count vectors (over nodes) of an SNV that arises on the edge into w, on segment s."""
        return snv_options(self.states(num_segments)[s], self.children(), self.parent, w,
                           self.changes(w, s, num_segments), cap, self.doubled())


def _counts(xp, xc, c, dbl=False):
    """Mutated copies in a child with xc copies of the allele, given c of xp in its parent. Across
    a doubling (dbl) exactly 2c."""
    if dbl:
        return [2 * c]
    if c == 0 or xp == xc:
        return [c]
    if c == xp:
        return [xc]
    if xc > xp:
        return list(range(c, c + xc - xp + 1))
    return list(range(max(0, xc - (xp - c)), min(c, xc) + 1))


def _edge_counts(xp, xc, c, dbl, dev):
    """_counts across the edge into a clone; on a doubling edge with an event on the segment (dev) the doubling
    (xp -> 2 xp, c -> 2 c) and then the event (2 xp -> xc)."""
    if dev:
        return _counts(2 * xp, xc, 2 * c)
    return _counts(xp, xc, c, dbl)


def _edge_transition(xp, xc, k, k2, dbl, dev):
    """transition across the edge into a clone (see _edge_counts)."""
    if dev:
        return transition(2 * xp, xc, 2 * k, k2)
    return transition(xp, xc, k, k2, dbl)


def _comb(n, k):
    return comb(n, k) if 0 <= k <= n else 0


def _rising(x, m):
    out = 1
    for j in range(m):
        out *= x + j
    return out


# The limits of the C++ core's transition() (exact 128-bit products): a copy-number event may set an allele to at most
# MAX_COPIES copies, from at most MAX_START (above 30 only below a doubling, or below an event that no SNV passes).
MAX_COPIES, MAX_START = 30, 200


def beyond_limit(st, ch, parent, w, doubled=None):
    """Whether a copy-number event on the edge into w or on an edge below it changes an allele of the segment beyond the
    limits (MAX_COPIES, MAX_START): the SNVs that arise on the edge into w then have no option, and the tree has infinite
    loss (grow.snv_groups; the C++ core's Options::beyond_limit). A doubling alone is no such change: every mutated count
    doubles exactly, so it may lead above MAX_COPIES."""
    t = 2 if doubled is not None and doubled[w] else 1
    if any(t * a != b and (b > MAX_COPIES or t * a > MAX_START) for a, b in zip(st[parent[w]], st[w])):
        return True
    return any(beyond_limit(st, ch, parent, y, doubled) for y in ch[w])


def transition(n, n2, k, k2, dbl=False):
    """P(k2 | k): the probability that an allele with k mutated of n copies has k2 mutated of
    n2 copies after a copy-number event (the prior on mutated copy numbers, step 3). A loss
    keeps a uniformly random subset of the copies (hypergeometric); a gain duplicates random
    existing copies one at a time (Polya urn, beta-binomial); 0 is terminal. Across a doubling
    (dbl, n2 = 2n) every copy is duplicated: k2 = 2k with probability 1. The exact fraction
    num / den is returned as float(num) / float(den), as the C++ core computes it. No limit on the copies here; the
    scores (grow.score and the core) use it within the limits of beyond_limit."""
    if dbl:
        return 1.0 if k2 == 2 * k else 0.0
    if k == 0 or n2 == n:
        return 1.0 if k2 == k else 0.0
    if n2 < n:
        num, den = _comb(k, k2) * _comb(n - k, n2 - k2), _comb(n, n2)
    else:
        if k == n:
            return 1.0 if k2 == n2 else 0.0
        d, j = n2 - n, k2 - k
        if j < 0 or j > d:
            return 0.0
        num, den = _comb(d, j) * _rising(k, j) * _rising(n - k, d - j), _rising(n, d)
    return float(num) / float(den)


def _hit(state, h):
    """P(hit allele h) in a state: its copies over all copies."""
    return state[h] / (state[0] + state[1])


def snv_option_table(st, ch, parent, w, event_at_w, cap=256, doubled=None):
    """Multiplicity vectors (over nodes) of an SNV that arises on the edge into w, as
    ({vector: [before, after, P(vector | before), P(vector | after)]}, truncated).

    st[v] is the state of every node on the segment of the SNV, ch the children lists, and
    event_at_w whether the edge into w changes the segment. The SNV hits one copy of one
    allele. If the edge into w also changes the segment, the SNV may arise before that change
    (SNV birth position "before": it is born in the state of the parent, and the change acts
    on it) or after it ("after": m(w, i) = 1 in the state of w); without a change only "after".
    doubled[y] (default all False): the edge into y is a doubling, across which every count
    doubles exactly (so an SNV born before a doubling on the edge into w has m(w, i) = 2).
    Below w, an amplification of the mutated allele adds 0..delta mutated copies (all of them
    if every copy is mutated), and a deletion keeps any feasible number of mutated copies. A
    count that reaches 0 stays 0; a vector with m(w, i) = 0 is left out. A vector can come
    from both positions.

    P(vector | position) is the prior on mutated copy numbers given the SNV birth position
    (the hit allele h with probability copies of h over all copies, then transition() at every
    node below), summed over the hit alleles that give the vector. The products run over the
    nodes below w in preorder and the sums in the order of enumeration, as in the C++ core.
    `truncated` is True when the cap left out some vectors (the probabilities are then not
    renormalized).
    """
    k = len(parent)
    dbl = doubled if doubled is not None else [False] * k
    trunc = [False]
    dev = [y > 0 and is_dev(st, parent, y, dbl) for y in range(k)]  # doubling edges with an event on the segment

    def below(h, x, c):
        """Assignments [(node, count), ...] for the strict subtree of x, given count c at x."""
        per_child = []
        for y in ch[x]:
            opts = []
            for cy in _edge_counts(st[x][h], st[y][h], c, dbl[y], dev[y]):
                rests = below(h, y, cy)
                for j, rest in enumerate(rests):
                    opts.append([(y, cy)] + rest)
                    if len(opts) >= cap:
                        trunc[0] |= j < len(rests) - 1
                        break
            per_child.append(opts)
        if int(np.prod([len(o) for o in per_child])) > cap:
            trunc[0] = True
        res = []
        for combo in product(*per_child):
            res.append([a for part in combo for a in part])
            if len(res) >= cap:
                break
        return res or [[]]

    table = {}
    p = parent[w]
    if is_dev(st, parent, w, dbl):
        return _dev_table(st, parent, w, below, dbl, dev), trunc[0]
    for h in (0, 1):
        after = {1} if st[w][h] >= 1 else set()
        before = set()
        if event_at_w and st[p][h] >= 1:
            before = {c for c in _counts(st[p][h], st[w][h], 1, dbl[w]) if c >= 1}
        for cw in sorted(after | before):
            for rest in below(h, w, cw):
                vec = [0] * k
                vec[w] = cw
                pt = 1.0
                for y, cy in rest:
                    vec[y] = cy
                    pt *= _edge_transition(st[parent[y]][h], st[y][h], vec[parent[y]], cy, dbl[y], dev[y])
                e = table.setdefault(tuple(vec), [False, False, 0.0, 0.0])
                if cw in before:
                    e[0] = True
                    e[2] += _hit(st[p], h) * transition(st[p][h], st[w][h], 1, cw, dbl[w]) * pt
                if cw in after:
                    e[1] = True
                    e[3] += _hit(st[w], h) * pt
    return table, trunc[0]


def is_dev(st, parent, w, doubled):
    """Whether the edge into w is a doubling that also carries a copy-number event on this segment (doubling_events
    on): the state of w differs from the doubled parent state (an event equal to it is not valid)."""
    if doubled is None or not doubled[w]:
        return False
    a, b = st[parent[w]]
    return tuple(st[w]) != (2 * a, 2 * b)


def _dev_table(st, parent, w, below, dbl, dev):
    """snv_option_table on a doubling edge with a copy-number event on the segment: three SNV birth positions,
    before the doubling (born in the parent's state, m = 2 just after the doubling, then the event acts), between the
    doubling and the event (born in the doubled state D = (2a, 2b), then the event acts) and after the event
    (m(w, i) = 1). Entries [before, mid, after, P(vector | before), P(vector | mid), P(vector | after)]."""
    p = parent[w]
    D = (2 * st[p][0], 2 * st[p][1])
    table = {}
    for h in (0, 1):
        after = {1} if st[w][h] >= 1 else set()
        before = {c for c in _counts(D[h], st[w][h], 2) if c >= 1} if st[p][h] >= 1 else set()
        mid = {c for c in _counts(D[h], st[w][h], 1) if c >= 1} if D[h] >= 1 else set()
        for cw in sorted(after | mid | before):
            for rest in below(h, w, cw):
                vec = [0] * len(parent)
                vec[w] = cw
                pt = 1.0
                for y, cy in rest:
                    vec[y] = cy
                    pt *= _edge_transition(st[parent[y]][h], st[y][h], vec[parent[y]], cy, dbl[y], dev[y])
                e = table.setdefault(tuple(vec), [False, False, False, 0.0, 0.0, 0.0])
                if cw in before:
                    e[0] = True
                    e[3] += _hit(st[p], h) * transition(D[h], st[w][h], 2, cw) * pt
                if cw in mid:
                    e[1] = True
                    e[4] += _hit(D, h) * transition(D[h], st[w][h], 1, cw) * pt
                if cw in after:
                    e[2] = True
                    e[5] += _hit(st[w], h) * pt
    return table


def p_lost_dev(st, parent, w):
    """(P(lost | before), P(lost | mid)) of an SNV on a doubling edge with a copy-number event on the segment (see
    _dev_table); P(lost | after) = 0."""
    p = parent[w]
    D = (2 * st[p][0], 2 * st[p][1])
    lb = lm = 0.0
    for h in (0, 1):
        if st[p][h] >= 1:
            lb += _hit(st[p], h) * transition(D[h], st[w][h], 2, 0)
            lm += _hit(D, h) * transition(D[h], st[w][h], 1, 0)
    return lb, lm


def p_lost(st, parent, w, event_at_w, doubled=None):
    """P(lost | before): the probability that an SNV born before the change of the edge into w
    (in the state of the parent) has no mutated copy at w, so the all-zeros vector, which is not
    an option. 0 without a change on the edge and across a doubling; P(lost | after) is always 0
    (m(w, i) = 1)."""
    lost = 0.0
    if event_at_w:
        p = parent[w]
        dw = doubled is not None and doubled[w]
        for h in (0, 1):
            if st[p][h] >= 1:
                lost += _hit(st[p], h) * transition(st[p][h], st[w][h], 1, 0, dw)
    return lost


def snv_option_kinds(st, ch, parent, w, event_at_w, cap=256, doubled=None):
    """Multiplicity vectors (over nodes) of an SNV that arises on the edge into w, each with
    (before, after): whether it arises from an SNV introduced before the edge's change of the
    segment, or after it (or with no change on the edge). A vector can come from both
    (see snv_option_table)."""
    table, _ = snv_option_table(st, ch, parent, w, event_at_w, cap, doubled)
    if is_dev(st, parent, w, doubled):  # before = before the doubling or between it and the event
        return {v: (e[0] or e[1], e[2]) for v, e in table.items()}
    return {v: (e[0], e[1]) for v, e in table.items()}


def snv_options(st, ch, parent, w, event_at_w, cap=256, doubled=None):
    """Multiplicity vectors (over nodes) of an SNV that arises on the edge into w, in sorted
    order (see snv_option_table)."""
    kinds = snv_option_kinds(st, ch, parent, w, event_at_w, cap, doubled)
    return np.array(sorted(kinds), dtype=int).reshape(-1, len(parent))


def snv_option_priors(st, ch, parent, w, event_at_w, cap=256, doubled=None):
    """(O, kinds, P, truncated): the vectors of snv_options in sorted order, kinds (n x 2, bool)
    whether each comes from the SNV birth positions (before, after), P (n x 2) its prior given
    each position (0 where it does not come from it), and whether the cap truncated them."""
    table, trunc = snv_option_table(st, ch, parent, w, event_at_w, cap, doubled)
    keys = sorted(table)
    O = np.array(keys, dtype=int).reshape(-1, len(parent))
    n = 3 if is_dev(st, parent, w, doubled) else 2  # three SNV birth positions on a doubling edge with an event
    kinds = np.array([table[v][:n] for v in keys], dtype=bool).reshape(-1, n)
    P = np.array([table[v][n:] for v in keys], dtype=float).reshape(-1, n)
    return O, kinds, P, trunc


def from_truth(truth):
    return Tree(truth["parent"], [{c} if c >= 0 else set() for c in truth["cluster"]], truth["cn"])


def tree_events(tree, events, doubling=True):
    """The events a search step tries to move or add on `tree`: `events` (the clusters and the copy-number
    events (s, B) of the calls, above every doubling); for every doubling d of the tree, ("d", d) and the
    copy-number events below it, ("s", s, B, d); and (doubling True) a new doubling ("d", n), n the smallest
    unused id. A copy-number event below d that is not in the tree is only added inside the region of d
    (see in_region): elsewhere it is the event of that region."""
    out = list(events)
    ids = tree.doublings()
    for d in ids:
        out.append(("d", d))
        out += [("s", e[1], e[2], d) for e in events if e[0] == "s"]
    if doubling:
        n = 0
        while n in ids:
            n += 1
        out.append(("d", n))
    return out


def in_region(tree, tag, e):
    """Whether an event placed at `tag` of `tree` (("leaf", p), ("split", p, v) or ("on", v), as in
    Tree.expand) lies in the region named by its tag: always for an event without a region tag; for
    ("s", s, B, d) the target must lie below doubling d."""
    if e[0] != "s" or len(e) < 4:
        return True
    return tree.region()[tag[1]] == e[3]
