"""Stage 4, `induce`: the graph of one multiple alignment, with one walk per row.

**Column induction.** Each column gets one node per distinct base, and each row walks through its
bases' nodes. A gap column adds nothing to a row.

**Unchopping.** A node u is merged into v when v is its only successor, u is v's only predecessor, and
no row ends at u or starts at v.

**Chopping.** Nodes longer than `max_node` (1,024, vg's default) are cut, so the graph needs no id
translation when it becomes a GBZ.

The result is a forward-only DAG with local node ids 1..n in topological order, and every row's walk
spells the row's sequence. An empty row (an allele that deletes the whole interior) has an empty walk.

**Speed.** `induce` reads the rows into a matrix of bytes and induces and unchops on arrays (numpy),
column block by column block (unchopped_columns), without a Python object per cell; `columns` and
`unchop` are what it computes. A cell's node is its column's distinct bases in the order the rows first
have them, so a column's nodes, and the edges between columns, follow from where each base first
appears in it.

**Alignments made elsewhere.** `read_gfa` reads the graph of an alignment that another aligner wrote as
a GFA (centrolign's, for one), with one P line per member, and `normalize` unchops and chops it the same
way, so it comes out in the same form.
"""
import collections
import gzip
import heapq

import numpy as np

MAX_NODE = 1024
BLOCK_CELLS = 1 << 22   # unchopped_columns reads this many cells of the matrix at a time
GAP = ord('-')


class Graph:
    def __init__(self):
        self.seq = {}            # node -> sequence
        self.edges = set()       # (from, to), all forward
        self.walks = {}          # member -> [node, ...]


def columns(rows, names):
    g = Graph()
    nid = 1
    prev = {n: None for n in names}
    walks = {n: [] for n in names}
    L = len(rows[names[0]]) if names else 0
    for c in range(L):
        col = {}
        for n in names:
            b = rows[n][c]
            if b == '-':
                continue
            v = col.get(b)
            if v is None:
                v = col[b] = nid
                g.seq[nid] = b
                nid += 1
            if prev[n] is not None:
                g.edges.add((prev[n], v))
            prev[n] = v
            walks[n].append(v)
    g.walks = walks
    return g


def unchop(g):
    out_n, in_n = collections.defaultdict(set), collections.defaultdict(set)
    for a, b in g.edges:
        out_n[a].add(b)
        in_n[b].add(a)
    ends = {w[-1] for w in g.walks.values() if w}
    starts = {w[0] for w in g.walks.values() if w}
    nxt, has_prev = {}, set()
    for u in g.seq:
        if len(out_n[u]) != 1 or u in ends:
            continue
        v = next(iter(out_n[u]))
        if len(in_n[v]) != 1 or v in starts or v == u:
            continue
        nxt[u] = v
        has_prev.add(v)
    ng, new_id, k = Graph(), {}, 0
    for u in sorted(g.seq):
        if u in has_prev:
            continue
        k += 1
        parts, x = [g.seq[u]], u
        new_id[u] = k
        while x in nxt:
            x = nxt[x]
            parts.append(g.seq[x])
            new_id[x] = k
        ng.seq[k] = ''.join(parts)
    for a, b in g.edges:
        if nxt.get(a) != b:
            ng.edges.add((new_id[a], new_id[b]))
    for n, w in g.walks.items():
        q = []
        for x in w:
            m = new_id[x]
            if not q or x not in has_prev:
                q.append(m)
        ng.walks[n] = q
    return topological(ng)


def topological(g):
    indeg, succ = collections.Counter(), collections.defaultdict(list)
    for a, b in g.edges:
        indeg[b] += 1
        succ[a].append(b)
    heap = [n for n in g.seq if indeg[n] == 0]
    heapq.heapify(heap)
    topo = []
    while heap:
        n = heapq.heappop(heap)
        topo.append(n)
        for m in succ[n]:
            indeg[m] -= 1
            if indeg[m] == 0:
                heapq.heappush(heap, m)
    if len(topo) != len(g.seq):
        raise ValueError('the induced graph has a cycle')
    ren = {n: i + 1 for i, n in enumerate(topo)}
    out = Graph()
    out.seq = {ren[n]: s for n, s in g.seq.items()}
    out.edges = {(ren[a], ren[b]) for a, b in g.edges}
    out.walks = {k: [ren[n] for n in w] for k, w in g.walks.items()}
    return out


def chop(g, max_node=MAX_NODE):
    """Cut nodes longer than max_node into pieces; ids stay in topological order."""
    if all(len(s) <= max_node for s in g.seq.values()):
        return g
    pieces, out, nid = {}, Graph(), 0
    for n in sorted(g.seq):
        s = g.seq[n]
        ids = []
        for i in range(0, max(1, len(s)), max_node):
            nid += 1
            out.seq[nid] = s[i:i + max_node]
            ids.append(nid)
        pieces[n] = ids
        for a, b in zip(ids, ids[1:]):
            out.edges.add((a, b))
    for a, b in g.edges:
        out.edges.add((pieces[a][-1], pieces[b][0]))
    out.walks = {k: [p for n in w for p in pieces[n]] for k, w in g.walks.items()}
    return out


def normalize(g, max_node=MAX_NODE):
    """`g` unchopped, numbered 1..n in topological order, and chopped."""
    return chop(unchop(g), max_node)


def read_gfa(path):
    """The graph of an alignment from a GFA's S, L and P lines: one P line per member, named by the
    member's id. Every link and step must be forward. Sequences are upper-cased, and the nodes are
    numbered 1..n in the order of their S lines; normalize puts the graph in induce's form."""
    g, ids, links, paths = Graph(), {}, [], {}
    with (gzip.open if path.endswith('.gz') else open)(path, 'rt') as f:
        for line in f:
            t = line.rstrip('\n').split('\t')
            if t[0] == 'S':
                if t[1] in ids:
                    raise ValueError('%s: node %s has two S lines' % (path, t[1]))
                ids[t[1]] = len(ids) + 1
                g.seq[ids[t[1]]] = t[2].upper()
            elif t[0] == 'L':
                if t[2] != '+' or t[4] != '+':
                    raise ValueError('%s: link %s%s %s%s is not forward' % (path, t[1], t[2], t[3], t[4]))
                links.append((t[1], t[3]))
            elif t[0] == 'P':
                if t[1] in paths:
                    raise ValueError('%s: path %s has two P lines' % (path, t[1]))
                paths[t[1]] = t[2]

    def node(name):
        try:
            return ids[name]
        except KeyError:
            raise ValueError('%s: node %s has no S line' % (path, name)) from None
    g.edges = {(node(a), node(b)) for a, b in links}
    for m, steps in paths.items():
        w = g.walks[m] = []
        for s in steps.split(','):
            if s[-1] != '+':
                raise ValueError('%s: path %s steps on %s in reverse' % (path, m, s[:-1]))
            w.append(node(s[:-1]))
    return g


def column_nodes(x, n):
    """The nodes `columns` gives the columns `x` (a block of the matrix of rows, as bytes), numbering from
    n + 1: (each cell's node, 0 for a gap; the new nodes' bases, in order of id). A column's nodes are its
    distinct bases in the order of the first row that has each."""
    nrows, w = x.shape
    filled = x != GAP
    top = filled.argmax(axis=0)
    count = filled.any(axis=0).astype(np.int64)         # nodes per column
    base = x[top, np.arange(w)]
    mixed = np.flatnonzero((filled & (x != base)).any(axis=0))      # columns of more than one base
    if len(mixed):
        xm = x[:, mixed]
        found = np.flatnonzero(np.bincount(xm.ravel(), minlength=256))
        found = found[found != GAP]
        at = np.full((len(found), len(mixed)), nrows, dtype=np.int64)      # first row with each base
        for i, b in enumerate(found):
            e = xm == b
            has = e.any(axis=0)
            at[i, has] = e.argmax(axis=0)[has]
        rank = np.empty_like(at)
        np.put_along_axis(rank, np.argsort(at, axis=0), np.arange(len(found))[:, None], axis=0)
        count[mixed] = (at < nrows).sum(axis=0)
    before = np.cumsum(count) - count + n               # the id before each column's first node
    cell = np.where(filled, (before + 1).astype(np.int32), np.int32(0))
    bases = np.empty(int(count.sum()), dtype=np.uint8)
    bases[before[count > 0] - n] = base[count > 0]
    if len(mixed):
        table = np.zeros((len(found) + 1, len(mixed)), dtype=np.int32)    # node of (base, column), 0 for a gap
        table[:-1] = np.where(at < nrows, before[mixed] + rank + 1, 0)
        code = np.full(256, len(found), dtype=np.intp)
        code[found] = np.arange(len(found))
        cell[:, mixed] = table[code[xm], np.arange(len(mixed))]
        present = at < nrows
        bases[(before[mixed] + rank - n)[present]] = np.broadcast_to(found[:, None], at.shape)[present]
    return cell, bases


def unchopped_columns(rows, names):
    """unchop(columns(rows, names)), on arrays, or None for rows that are not all ASCII of one length,
    which `columns` reads its own way, and for 2**31 cells or more, whose node ids the arrays do not hold.

    The matrix of rows is read in blocks of columns (column_nodes). The edges join each row's
    consecutive nodes. unchop's merges run from lower to higher ids, so its graph is numbered in
    topological order already, as `topological` would number it (checked)."""
    width = len(rows[names[0]]) if names else 0
    if not width or len(names) * width >= 1 << 31 or any(len(rows[n]) != width for n in names):
        return None
    try:
        m = np.frombuffer(''.join(rows[n] for n in names).encode('ascii'), dtype=np.uint8)
    except UnicodeEncodeError:
        return None
    nrows = len(names)
    m = m.reshape(nrows, width)
    step = max(1, BLOCK_CELLS // nrows)
    last = np.zeros(nrows, dtype=np.int64)      # each row's node so far, 0 before its first base
    first = np.zeros(nrows, dtype=np.int64)     # each row's first node
    blocks, node_base, edges = [], [np.zeros(1, dtype=np.uint8)], []
    n = 0
    for c0 in range(0, width, step):
        cell, bases = column_nodes(m[:, c0:c0 + step], n)
        n += len(bases)
        node_base.append(bases)
        filled = cell > 0
        count = filled.sum(axis=1)
        flat = cell[filled]                         # each row's nodes in the block, row after row
        rowid = np.repeat(np.arange(nrows), count)
        at = np.cumsum(count) - count               # where each row's nodes begin in flat
        has = count > 0
        joined = has & (last > 0)                   # the row's node before the block, to its first in it
        same = rowid[1:] == rowid[:-1]
        a, b = flat[:-1][same].astype(np.int64), flat[1:][same].astype(np.int64)
        # most edges join a node to the next id: those are kept in a bitmap of the block's nodes
        succ = b == a + 1
        nxt = np.zeros(len(bases) + 1, dtype=bool)
        nxt[a[succ] - (n - len(bases) + 1)] = True
        a = np.concatenate((np.flatnonzero(nxt) + (n - len(bases) + 1), a[~succ], last[joined]))
        b = np.concatenate((np.flatnonzero(nxt) + (n - len(bases) + 2), b[~succ], flat[at[joined]]))
        edges.append(np.unique(a << 32 | b))
        starts = has & (first == 0)
        first[starts] = flat[at[starts]]
        last[has] = flat[at[has] + count[has] - 1]
        blocks.append((flat, count))
    node_base = np.concatenate(node_base)
    edges = np.unique(np.concatenate(edges))
    u, v = edges >> 32, edges & 0xffffffff
    # unchop: u merges into v when v is its only successor, u is v's only predecessor, no row ends at u
    # and none starts at v
    is_end, is_start = np.zeros(n + 1, dtype=bool), np.zeros(n + 1, dtype=bool)
    is_end[last[last > 0]] = True
    is_start[first[first > 0]] = True
    merged = ((np.bincount(u, minlength=n + 1)[u] == 1) & (np.bincount(v, minlength=n + 1)[v] == 1) &
              ~is_end[u] & ~is_start[v] & (u != v))
    has_prev = np.zeros(n + 1, dtype=bool)
    has_prev[v[merged]] = True
    head = np.arange(n + 1)
    head[v[merged]] = u[merged]
    while True:
        up = head[head]
        if np.array_equal(up, head):
            break
        head = up
    new_id = np.zeros(n + 1, dtype=np.int64)
    heads = np.flatnonzero(~has_prev[1:]) + 1
    new_id[heads] = np.arange(1, len(heads) + 1)
    new_id = new_id[head]
    a, b = new_id[u[~merged]], new_id[v[~merged]]
    if (a >= b).any():
        return None
    g = Graph()
    # a chain's nodes are in increasing order of id, which is the order of its columns
    order = np.lexsort((np.arange(1, n + 1), new_id[1:])) + 1
    text = node_base[order].tobytes().decode('ascii')
    ends = np.cumsum(np.bincount(new_id[1:], minlength=len(heads) + 1)[1:]).tolist()
    g.seq = {k + 1: text[i:j] for k, (i, j) in enumerate(zip([0] + ends[:-1], ends))}
    g.edges = set(zip(a.tolist(), b.tolist()))
    # each row's walk: the chain heads among its nodes
    kept, row_of = [], []
    for flat, count in blocks:
        keep = ~has_prev[flat]
        kept.append(new_id[flat[keep]])
        row_of.append(np.repeat(np.arange(nrows), count)[keep])
    kept, row_of = np.concatenate(kept), np.concatenate(row_of)
    kept = kept[np.argsort(row_of, kind='stable')]
    cuts = np.cumsum(np.bincount(row_of, minlength=nrows)).tolist()
    g.walks = {name: kept[i:j].tolist() for name, i, j in zip(names, [0] + cuts[:-1], cuts)}
    return g


def induce(rows, max_node=MAX_NODE):
    """Graph of an MSA {member: row}; checks that every member's walk spells its row's bases."""
    names = sorted(rows)
    g = unchopped_columns(rows, names)
    g = normalize(columns(rows, names), max_node) if g is None else chop(g, max_node)
    for n in names:
        if ''.join(map(g.seq.__getitem__, g.walks[n])) != rows[n].replace('-', ''):
            raise ValueError('walk of %s does not spell its row' % n)
    return g
