"""Polishing moves of a clone tree, with descriptors that survive re-indexing of the clones.

Every non-root clone carries at least one event, and events are unique, so a clone is named
by the set of its events (its label); the root is named ROOT. A copy-number event below a
doubling carries the doubling's id (("s", s, B, d)) and a doubling is ("d", d) (tree.py), so labels
stay unique with doublings and do not depend on the clone indices. A descriptor names a move by
labels only:

    ("reattach", v, p)        reattach clone v (with its subtree) under clone p
    ("respawn", v, p, c)      remove clone v (its children go to its parent) and put its events on a
                              new clone under p, as a leaf (c None) or splitting the edge into c
    ("swap", {v, w})          swap the events of clones v and w
    ("event", e, target)      move event e (or add a copy-number event or doubling not in the tree) to
                              a target in the tree without e: ("leaf", p), ("split", p, c), ("on", v),
                              or ("drop",) to remove a copy-number event or a doubling
    ("event", e, target, v)   with recurrence: move the copy-number event e of clone v (one of the edges
                              that carry e; see Tree.instances)

With recurrence (a copy-number event (s, B) on several edges), two clones may carry the same events; labels()
then extends such a label with that of its parent (and, if still equal, an ordinal), so labels stay unique.

The labels of an "event" target are those of the tree without e (the clone that held e has lost
it; a clone left without events is contracted into its parent). apply() rebuilds the tree of a
descriptor; clone_moves() and event_moves() list the moves in the order of Search._clone_moves and
Search._event_moves, each as (descriptor, tree, usages, involved), involved the labels (in the
current tree) of the clones whose parent, children or events the move changes.
"""
import numpy as np

from .tree import Tree

ROOT = frozenset([("root",)])


def labels(tree):
    lab = [frozenset(tree.events_at(v)) for v in range(tree.k)]
    lab[0] = ROOT
    if len(set(lab)) < tree.k:  # only with recurrence: clones with the same events
        for v in tree.preorder()[1:]:  # parents first
            if lab.count(lab[v]) > 1:
                lab[v] = lab[v] | {("under", lab[tree.parent[v]])}
        seen = {}
        for v in range(1, tree.k):
            if lab.count(lab[v]) > 1:
                seen[lab[v]] = seen.get(lab[v], 0) + 1
                lab[v] = lab[v] | {("#", seen[lab[v]])}
    return lab


def _respawn_base(tree, u, v):
    """The tree without clone v (its children go to its parent pv), its usages (v's usage to pv),
    and the old -> new index map."""
    k = tree.k
    keep = [w for w in range(k) if w != v]
    new = {w: j for j, w in enumerate(keep)}
    pv = tree.parent[v]
    par = [-1 if tree.parent[w] < 0 else new[pv if tree.parent[w] == v else tree.parent[w]] for w in keep]
    uu = np.array(u)
    uu[..., pv] += uu[..., v]
    uu = uu[..., keep]
    return Tree(par, [tree.clusters[w] for w in keep], [tree.cn[w] for w in keep], [tree.dbl[w] for w in keep], tree.dev), uu, new


def _respawn(tree, v, base, uu, p, c):
    t = Tree(base.parent + [p], base.clusters + [tree.clusters[v]], base.cn + [tree.cn[v]], base.dbl + [tree.dbl[v]], tree.dev)
    if c is not None:
        t.parent[c] = base.k
    return t, np.append(uu, np.zeros_like(uu[..., :1]), axis=-1)


def clone_moves(tree, u):
    """Moves of whole clones (see Search._clone_moves), as (descriptor, tree, usages, involved)."""
    k, out, lab = tree.k, [], labels(tree)
    ch = tree.children()
    below = [None] * k
    for v in reversed(tree.preorder()):
        below[v] = {v}.union(*(below[c] for c in ch[v])) if ch[v] else {v}
    for v in range(1, k):                                                        # reattach
        for p in range(k):
            if p != tree.parent[v] and p not in below[v]:
                par = list(tree.parent)
                par[v] = p
                out.append((("reattach", lab[v], lab[p]), Tree(par, tree.clusters, tree.cn, tree.dbl, tree.dev), np.array(u),
                            {lab[v], lab[tree.parent[v]], lab[p]}))
    for v in range(1, k):                                                        # respawn
        base, uu, new = _respawn_base(tree, u, v)
        blab = [lab[w] for w in range(k) if w != v]
        pv = tree.parent[v]
        bch = base.children()
        for p in range(base.k):
            for c in [None] + bch[p]:
                if p == new[pv] and (c is None and not ch[v]):
                    continue  # puts v back where it was
                t, u2 = _respawn(tree, v, base, uu, p, c)
                inv = {lab[v], lab[pv], blab[p]} | ({blab[c]} if c is not None else set())
                out.append((("respawn", lab[v], blab[p], None if c is None else blab[c]), t, u2, inv))
    for v in range(1, k):                                                        # swap
        for w in range(v + 1, k):
            cl, cn, db = list(tree.clusters), list(tree.cn), list(tree.dbl)
            cl[v], cl[w], cn[v], cn[w], db[v], db[w] = cl[w], cl[v], cn[w], cn[v], db[w], db[v]
            out.append((("swap", frozenset([lab[v], lab[w]])), Tree(tree.parent, cl, cn, db, tree.dev), np.array(u), {lab[v], lab[w]}))
    return out


def _minus(tree, u, e, at=None):
    """tree.remove(e, u, at), the labels of the tree without e, and for each of its clones the label
    of the same clone in `tree`."""
    lab = labels(tree)
    t_minus, u_minus, contracted = tree.remove(e, u, at)
    old = [w for w in range(tree.k) if w != contracted]  # old index of every clone of t_minus
    return t_minus, u_minus, contracted, labels(t_minus), [lab[w] for w in old]


def event_moves(tree, u, events, num_segments, recurrence=False):
    """Moves of single events (see Search._event_moves), as (descriptor, tree, usages, involved).
    events: the events to move or add (tree.tree_events for trees with doublings); a copy-number
    event below a doubling that is not in the tree is added only inside that doubling's region.
    recurrence: a copy-number event key on several edges gives the moves of each of its instances (key, clone),
    named ("event", e, target, label of the clone); a key on no edge is added as without recurrence (no second
    instance of a key already in the tree is added: parallel events arise only in the budget step)."""
    out = []
    node = tree.node_of(cn=not recurrence)
    inst = tree.instances() if recurrence else None
    lab = labels(tree)
    for e in events:
        if recurrence and e[0] == "s":
            srcs = inst.get(e) or [None]
        else:
            srcs = [node.get(e)]
        for v in srcs:
            at = v if recurrence and e[0] == "s" else None
            t_minus, u_minus, contracted, mlab, back = _minus(tree, u, e, at)
            home = set()
            if v is not None:
                home = {lab[v]} | ({lab[tree.parent[v]]} if contracted is not None else set())
            src = (lab[v],) if at is not None else ()
            for t2, u2, tag in t_minus.expand(e, u_minus, num_segments, tags=True, region_only=v is None,
                                              recurrence=recurrence):
                if t2.k != tree.k:
                    continue
                tgt = (tag[0],) + tuple(mlab[x] for x in tag[1:])
                out.append((("event", e, tgt) + src, t2, u2, home | {back[x] for x in tag[1:]}))
            if e[0] in ("s", "d") and v is not None and t_minus.k == tree.k:
                out.append((("event", e, ("drop",)) + src, t_minus, u_minus, home))
    return out


def apply(tree, u, desc, num_segments=None):
    """(tree, usages) of the move named by desc, made on (tree, u)."""
    lab = labels(tree)
    idx = {x: v for v, x in enumerate(lab)}
    kind = desc[0]
    if kind == "reattach":
        par = list(tree.parent)
        par[idx[desc[1]]] = idx[desc[2]]
        return Tree(par, tree.clusters, tree.cn, tree.dbl, tree.dev), np.array(u)
    if kind == "respawn":
        v = idx[desc[1]]
        base, uu, _ = _respawn_base(tree, u, v)
        bidx = {x: j for j, x in enumerate(x for w, x in enumerate(lab) if w != v)}
        return _respawn(tree, v, base, uu, bidx[desc[2]], None if desc[3] is None else bidx[desc[3]])
    if kind == "swap":
        v, w = sorted(idx[x] for x in desc[1])
        cl, cn, db = list(tree.clusters), list(tree.cn), list(tree.dbl)
        cl[v], cl[w], cn[v], cn[w], db[v], db[w] = cl[w], cl[v], cn[w], cn[v], db[w], db[v]
        return Tree(tree.parent, cl, cn, db, tree.dev), np.array(u)
    if kind == "event":
        e, tgt = desc[1], desc[2]
        t_minus, u_minus, _, mlab, _ = _minus(tree, u, e, idx[desc[3]] if len(desc) > 3 else None)
        if tgt[0] == "drop":
            return t_minus, u_minus
        midx = {x: v for v, x in enumerate(mlab)}
        return t_minus.expand_at(e, u_minus, (tgt[0],) + tuple(midx[x] for x in tgt[1:]))
    raise ValueError(f"unknown move {desc!r}")


def affected(old, new, num_segments, ancestors=True):
    """Labels (in `new`) of the clones that a move from `old` to `new` changed: a new label, or a
    different parent, children or states; and all their ancestors (their frequencies change),
    unless ancestors is False."""
    def info(t):
        lab, ch, st = labels(t), t.children(), t.states(num_segments)
        return lab, {lab[v]: (lab[t.parent[v]] if v else None, frozenset(lab[c] for c in ch[v]),
                              tuple(st[s][v] for s in range(num_segments))) for v in range(t.k)}
    _, io = info(old)
    ln, inn = info(new)
    out = set()
    for v in range(new.k):
        if io.get(ln[v]) != inn[ln[v]]:
            if not ancestors:
                out.add(ln[v])
            while ancestors and v >= 0 and ln[v] not in out:
                out.add(ln[v])
                v = new.parent[v]
    return out
