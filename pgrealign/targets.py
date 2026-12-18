"""Stage `targets`: the tandem arrays of a reference that its graph leaves unaligned, as targets to realign.

A target is an interval of the reference that both the graph and the sequence pick out.

**The graph: haplotypes go around the reference there, on sequence no other haplotype has.** One pass over
the graph (a GFA, or `vg convert -f` of a graph in one of vg's formats) finds each haplotype walk's runs
off the reference: stretches of at least SEED bp on nodes the reference's walk does not visit, merged when
at most BRIDGE bp of the walk lie between them, of at least MIN_RUN bp, between two reference nodes of one
contig. The run goes around the reference between those nodes, and its private share is the share of its
bases on nodes that no other haplotype walk visits: sequence aligned to nothing. A window of WINDOW bp of
the reference scores the sum of the private shares of the runs that go around it, whose two nodes are at
most MAX_SPAN apart, over the haplotypes that span it (a haplotype spans a window when one of its walks
has reference nodes on both sides of it); at most 1. The walks of the reference sample, and of samples
whose names start with '_' (minigraph's segment paths in a Minigraph-Cactus graph), count for neither.
Windows that score at least `min_score` and that at least `min_haplotypes` of the haplotypes span are
candidates, those at most `gap` bp apart taken together, and kept when at least CANDIDATE_MIN bp.

**The sequence: tandem arrays, whole.** Around each candidate, CANDIDATE_PAD bp on each side, windows of
TANDEM_WINDOW bp, one every TANDEM_STEP bp (more apart in a candidate of over TANDEM_WINDOWS steps), are
tandem when they have a copy TANDEM_MIN_LAG to TANDEM_MAX_LAG bp away in at least TANDEM_IDENTITY of
their bases (catalog.copy_lag). Tandem windows at most `gap` bp apart make a stretch, and a stretch of at
least `min_length` bp that overlaps the candidate is moved out to its repeat's ends: over the windows of
EXTEND_WINDOW bp beyond it at least EXTEND_DENSITY of whose EXTEND_K-mers, one every EXTEND_STRIDE bp, it
holds twice or more, across at most EXTEND_BRIDGE windows that are not, and at most EXTEND_MAX bp on each
side. `extract` finds a haplotype's copy of a target in the same way, by its repeated k-mers, and finds
none where the target holds part of a repeat whose rest lies outside it. Stretches at most `gap` bp
apart, so moved, are one target.

**Filters.** A target is kept when its windows score at least `min_score` on average, and at least
`min_single_copy` of the SINGLE_K-mers (canonical) that start in its stretches occur once in it: an
aligner of arrays places the copies of a repeat by the sequence that tells them apart, and an array of
copies with almost none is not one it can align.

**Output.** A BED of the kept targets, chrom, start, end and id (`<prefix>_<contig>_<n>`, n counting the
contig's kept targets from 1), and a summary of every candidate and target, with why each target not kept
was dropped.
"""
import array
import collections
import os
import tempfile

import numpy as np

from .graph import GfaStream, open_text, walk_name

SEED = 1000
BRIDGE = 2000
MIN_RUN = 10000
MAX_SPAN = 50000000
WINDOW = 10000
CANDIDATE_MIN = 30000
CANDIDATE_PAD = 50000
TANDEM_WINDOW = 1000
TANDEM_STEP = 2000
TANDEM_WINDOWS = 1500
TANDEM_MIN_LAG = 100
TANDEM_MAX_LAG = 30000
TANDEM_IDENTITY = 0.9
EXTEND_K = 21
EXTEND_WINDOW = 1000
EXTEND_STRIDE = 16
EXTEND_DENSITY = 0.3
EXTEND_BRIDGE = 3
EXTEND_MAX = 300000
SINGLE_K = 31

MIN_SCORE = 0.25
MIN_HAPLOTYPES = 0.1
MIN_LENGTH = 100000
MIN_SINGLE_COPY = 0.003
GAP = 20000

# a run: the haplotype (its index), the contig (its index), the reference interval it goes around
# [start, end), its length and its private bp
Run = collections.namedtuple('Run', 'hap contig start end bp private')

_TO_SPACE = str.maketrans('<>', '  ')
_CODE = np.full(256, 255, dtype=np.uint8)
for _i, _b in enumerate(b'ACGT'):
    _CODE[_b] = _CODE[_b + 32] = _i


def _nodes(walk):
    """The node ids of a walk string such as '>12<13>14', in order."""
    return np.fromstring(walk.translate(_TO_SPACE), dtype=np.int64, sep=' ')


class Scan:
    """The pass over a graph (scan): `runs` [Run], `spans` [(haplotype, contig, start, end)], the reference
    each haplotype walk has nodes over, `haplotypes` [sample#hap], `contigs` [name] and `lengths`
    {contig: the length of the reference's walk}. The S lines come first (node), then the reference's walks
    (reference), then the haplotypes' (haplotype), and finish ends it."""

    def __init__(self, contigs):
        self.contigs = list(contigs)
        self.contig_index = {c: i for i, c in enumerate(self.contigs)}
        self.runs, self.spans, self.haplotypes, self.lengths = [], [], [], {}
        self._hap_index, self._segments = {}, []
        self._ids, self._lens = array.array('q'), array.array('q')
        self._ready = False

    def node(self, line):
        if self._ready:
            raise RuntimeError('an S line after a walk: the S lines must come first')
        x = line.split('\t', 3)
        self._ids.append(int(x[1]))
        self._lens.append(len(x[2].rstrip('\n')))

    def _setup(self):
        ids = np.frombuffer(self._ids, dtype=np.int64)
        if not len(ids):
            raise RuntimeError('no S line before the first walk')
        self.lens = np.frombuffer(self._lens, dtype=np.int64)
        self.id_min = int(ids.min())
        self.index = np.full(int(ids.max()) - self.id_min + 1, -1, dtype=np.int64)
        self.index[ids - self.id_min] = np.arange(len(ids))
        self.ref_pos = np.full(len(ids), -1, dtype=np.int64)
        self.ref_contig = np.full(len(ids), -1, dtype=np.int32)
        self.depth = np.zeros(len(ids), dtype=np.int32)
        self._ready = True

    def _walk_nodes(self, walk, name):
        ids = _nodes(walk) - self.id_min
        if len(ids) and (ids.min() < 0 or ids.max() >= len(self.index) or (self.index[ids] < 0).any()):
            raise RuntimeError('the walk of %s visits a node with no S line' % name)
        return self.index[ids]

    def reference(self, contig, start, walk):
        """The reference's walk on one of the contigs, from `start`: its nodes' positions, the first visit of
        each."""
        if not self._ready:
            self._setup()
        if contig in self.lengths:
            raise RuntimeError('two walks of the reference on %s' % contig)
        ix = self._walk_nodes(walk, 'the reference on ' + contig)
        lens = self.lens[ix]
        pos = start + np.cumsum(lens) - lens
        nodes, first = np.unique(ix, return_index=True)
        if (self.ref_pos[nodes] >= 0).any():
            raise RuntimeError('the reference visits a node on two contigs (%s)' % contig)
        self.ref_pos[nodes] = pos[first]
        self.ref_contig[nodes] = self.contig_index[contig]
        self.lengths[contig] = start + int(lens.sum())

    def haplotype(self, line, seed=SEED, bridge=BRIDGE, min_run=MIN_RUN):
        """A haplotype's walk (a W line): its nodes count for the private shares, and its runs and spans
        are kept."""
        if not self._ready:
            self._setup()
        x = line.rstrip('\n').split('\t')
        key = x[1] + '#' + x[2]
        h = self._hap_index.get(key)
        if h is None:
            h = self._hap_index[key] = len(self.haplotypes)
            self.haplotypes.append(key)
        ix = self._walk_nodes(x[6], '#'.join(x[1:5]))
        if not len(ix):
            return
        # one more walk visits each of its nodes: a node it visits twice is counted once, as an index
        # repeated in an augmented assignment is
        self.depth[ix] += 1
        rp, rc, lens = self.ref_pos[ix], self.ref_contig[ix], self.lens[ix]
        on = rp >= 0
        if not on.any():
            return
        for c in np.unique(rc[on]).tolist():
            m = on & (rc == c)
            self.spans.append((h, c, int(rp[m].min()), int((rp[m] + lens[m]).max())))
        off = ~on
        if not off.any():
            return
        cum = np.cumsum(lens)
        d = np.diff(np.concatenate(([0], off.astype(np.int8), [0])))
        b0, b1 = np.nonzero(d == 1)[0], np.nonzero(d == -1)[0]
        keep = cum[b1 - 1] - cum[b0] + lens[b0] >= seed
        merged = []
        for i0, i1 in zip(b0[keep].tolist(), b1[keep].tolist()):
            if merged and cum[i0 - 1] - cum[merged[-1][1] - 1] <= bridge:
                merged[-1][1] = i1
            else:
                merged.append([i0, i1])
        for i0, i1 in merged:
            bp = int(cum[i1 - 1] - cum[i0] + lens[i0])
            # a run needs a reference node of one contig on each side
            if bp < min_run or i0 == 0 or i1 == len(ix) or rc[i0 - 1] != rc[i1]:
                continue
            a0, a1 = int(rp[i0 - 1]), int(rp[i0 - 1] + lens[i0 - 1])
            c0, c1 = int(rp[i1]), int(rp[i1] + lens[i1])
            # the reference between the two nodes, whichever way the walk reads it
            start, end = (a1, c0) if a0 <= c0 else (c1, a0)
            self.runs.append(Run(h, int(rc[i1]), start, max(start, end), bp, 0))
            self._segments.append(ix[i0:i1].astype(np.int32))

    def finish(self):
        """The runs' private bp, once every walk has been read."""
        missing = [c for c in self.contigs if c not in self.lengths]
        if missing:
            raise RuntimeError('no walk of the reference on %s' % ', '.join(missing))
        for k, seg in enumerate(self._segments):
            self.runs[k] = self.runs[k]._replace(private=int(self.lens[seg][self.depth[seg] == 1].sum()))
        self._segments = []


def scan(graph, contigs, ref_sample='CHM13', vg=None, threads=4, tmp_dir=None):
    """Read `graph` once (Scan): the reference's walks on `contigs` and the runs off them. The reference's
    walk on a contig is its sample's W line there, or a P line named <ref_sample>#0#<contig> or
    <ref_sample>#<contig>. A haplotype walk read before the reference's walks of all of `contigs` is kept
    in a temporary file in `tmp_dir`, and read once they are."""
    s = Scan(contigs)
    contigs = set(s.contigs)
    path_names = {}
    for c in contigs:
        path_names['%s#0#%s' % (ref_sample, c)] = path_names['%s#%s' % (ref_sample, c)] = c
    spill = None
    try:
        with GfaStream(graph, vg, threads) as f:
            for line in f:
                t = line[0]
                if t == 'S':
                    s.node(line)
                elif t == 'P':
                    x = line.rstrip('\n').split('\t')
                    if x[1] in path_names:
                        s.reference(path_names[x[1]], 0,
                                    ''.join(('>' if p[-1] == '+' else '<') + p[:-1] for p in x[2].split(',')))
                elif t == 'W':
                    sample, _, contig = walk_name(line)
                    if sample == ref_sample:
                        if contig in contigs:
                            x = line.rstrip('\n').split('\t')
                            s.reference(contig, int(x[4]), x[6])
                    elif not sample.startswith('_'):
                        if len(s.lengths) < len(contigs):
                            if spill is None:
                                spill = tempfile.NamedTemporaryFile('w+', dir=tmp_dir, prefix='targets.', suffix='.w')
                            spill.write(line)
                        else:
                            s.haplotype(line)
        if spill is not None and len(s.lengths) == len(contigs):
            spill.seek(0)
            for line in spill:
                s.haplotype(line)
    finally:
        if spill is not None:
            spill.close()
    s.finish()
    return s


def window_scores(runs, spans, length, window=WINDOW, max_span=MAX_SPAN):
    """(score, spanned) for each window of `window` bp of one contig of `length` bp, from its runs and spans
    [(haplotype, start, end)] (Scan's): the sum of the private shares of the runs that go around the
    window, over the haplotypes that span it, at most 1; and how many haplotypes span it. A window is
    gone around, or spanned, when it lies wholly within the interval."""
    n = length // window + 1
    num = np.zeros(n + 1)
    den = np.zeros(n + 1, dtype=np.int64)
    for r in runs:
        if 0 < r.end - r.start <= max_span and r.bp:
            w0, w1 = -(-r.start // window), min(n, r.end // window)
            if w1 > w0:
                num[w0] += r.private / r.bp
                num[w1] -= r.private / r.bp
    by_hap = collections.defaultdict(list)
    for h, start, end in spans:
        by_hap[h].append((start, end))
    for intervals in by_hap.values():
        intervals.sort()
        merged = []
        for start, end in intervals:
            if merged and start <= merged[-1][1]:
                merged[-1][1] = max(merged[-1][1], end)
            else:
                merged.append([start, end])
        for start, end in merged:
            w0, w1 = -(-start // window), min(n, end // window)
            if w1 > w0:
                den[w0] += 1
                den[w1] -= 1
    num, den = np.cumsum(num)[:n], np.cumsum(den)[:n]
    score = np.divide(num, den, out=np.zeros(n), where=den > 0)
    return np.minimum(score, 1.0), den


def candidates(score, spanned, n_haplotypes, window=WINDOW, min_score=MIN_SCORE, min_haplotypes=MIN_HAPLOTYPES,
               gap=GAP, min_length=CANDIDATE_MIN):
    """[(start, end)] of the windows that score at least `min_score` and that at least `min_haplotypes` of
    the `n_haplotypes` span, those at most `gap` bp apart taken together, of at least `min_length` bp."""
    ok = (score >= min_score) & (spanned >= max(1, min_haplotypes * n_haplotypes))
    out = []
    for w in np.nonzero(ok)[0].tolist():
        a, b = w * window, (w + 1) * window
        if out and a - out[-1][1] <= gap:
            out[-1][1] = b
        else:
            out.append([a, b])
    return [tuple(x) for x in out if x[1] - x[0] >= min_length]


def kmer_codes(seq, k, reverse=False):
    """(codes, valid, rc): each k-mer of `seq` (str), from each start in order, as an integer of 2 bits a
    base; whether it holds only ACGT; and, with `reverse`, its reverse complement's code (else None)."""
    bases = _CODE[np.frombuffer(seq.encode('ascii', 'replace'), dtype=np.uint8)]
    n = len(bases) - k + 1
    if n <= 0:
        return np.zeros(0, dtype=np.uint64), np.zeros(0, dtype=bool), (np.zeros(0, dtype=np.uint64) if reverse else None)
    codes = np.zeros(n, dtype=np.uint64)
    rc = np.zeros(n, dtype=np.uint64) if reverse else None
    bad = np.zeros(n, dtype=bool)
    for j in range(k):
        w = bases[j:j + n]
        bad |= w == 255
        w = (w & 3).astype(np.uint64)
        codes = (codes << np.uint64(2)) | w
        if reverse:
            rc |= (np.uint64(3) - w) << np.uint64(2 * j)
    return codes, ~bad, rc


def tandem_windows(bseq, start, end, window=TANDEM_WINDOW, step=TANDEM_STEP, max_windows=TANDEM_WINDOWS,
                   min_lag=TANDEM_MIN_LAG, max_lag=TANDEM_MAX_LAG, identity=TANDEM_IDENTITY):
    """(step, [(position, tandem)]): the windows of `window` bp of bseq[start:end] (bytes), one every `step`
    bp, or every (end - start) / `max_windows` when that is more, and whether each has a copy `min_lag` to
    `max_lag` bp away in at least `identity` of its bases (catalog.copy_lag)."""
    from .catalog import copy_lag
    step = max(step, (end - start) // max_windows)
    return step, [(p, copy_lag(bseq, p, window, min_lag, max_lag, identity) is not None)
                  for p in range(max(0, start), min(len(bseq), end) - window + 1, step)]


def tandem_stretches(windows, step, window=TANDEM_WINDOW, gap=GAP, min_length=MIN_LENGTH):
    """[(start, end, tandem share)] of `windows` (tandem_windows'): tandem windows at most `gap` bp apart (or
    one step, when that is more) taken together, from the first's start to the last's end, of at least
    `min_length` bp, with the share of the windows from its start to its end that are tandem."""
    gap = max(gap, step - window)
    out = []
    for p, t in windows:
        if t:
            if out and p - out[-1][1] <= gap:
                out[-1][1] = p + window
            else:
                out.append([p, p + window])
    stretches = []
    for s, e in out:
        if e - s >= min_length:
            inside = [t for p, t in windows if s <= p < e]
            stretches.append((s, e, sum(inside) / len(inside)))
    return stretches


def _dense(seq, starts, kmers, k=EXTEND_K, window=EXTEND_WINDOW, stride=EXTEND_STRIDE, density=EXTEND_DENSITY):
    """Whether, for each window of `window` bp starting at one of `starts`, at least `density` of its k-mers,
    one every `stride` bp from its start, are among `kmers` (sorted codes)."""
    if not starts:
        return []
    lo, hi = min(starts), max(starts) + window
    codes, valid, _ = kmer_codes(seq[lo:hi], k)
    offsets = np.arange(0, window - k + 1, stride)
    at = np.array(starts)[:, None] - lo + offsets[None, :]
    found = np.minimum(np.searchsorted(kmers, codes[at]), len(kmers) - 1)
    hits = (kmers[found] == codes[at]) & valid[at]
    return (hits.sum(axis=1) >= density * len(offsets)).tolist()


def extend(seq, start, end, k=EXTEND_K, window=EXTEND_WINDOW, stride=EXTEND_STRIDE, density=EXTEND_DENSITY,
           bridge=EXTEND_BRIDGE, reach=EXTEND_MAX):
    """(start, end) of seq[start:end] moved out to its repeat's ends: over the windows of `window` bp beyond
    each end, in turn, while at least `density` of their k-mers, one every `stride` bp, are among those that
    occur twice or more in seq[start:end], or at most `bridge` windows in a row are not; at most `reach` bp
    and to the end of `seq`."""
    codes, valid, _ = kmer_codes(seq[start:end], k)
    kmers, counts = np.unique(codes[valid], return_counts=True)
    kmers = kmers[counts >= 2]
    if not len(kmers):
        return start, end

    def taken(flags):
        best, miss = 0, 0
        for j, f in enumerate(flags):
            if miss > bridge:
                break
            if f:
                best, miss = j + 1, 0
            else:
                miss += 1
        return best

    left = [a for a in range(start - window, max(0, start - reach) - 1, -window)]
    right = [a for a in range(end, min(len(seq), end + reach) - window + 1, window)]
    return (start - window * taken(_dense(seq, left, kmers, k, window, stride, density)),
            end + window * taken(_dense(seq, right, kmers, k, window, stride, density)))


def single_copy_share(seq, start, end, cores, k=SINGLE_K):
    """The share of the k-mers (canonical, of ACGT only) that start in the intervals `cores` [(start, end)]
    within seq[start:end] that occur once in seq[start:end]."""
    codes, valid, rc = kmer_codes(seq[start:end], k, reverse=True)
    if not len(codes):
        return 0.0
    canonical = np.minimum(codes, rc)[valid]
    _, inverse, counts = np.unique(canonical, return_inverse=True, return_counts=True)
    once = np.zeros(len(codes), dtype=bool)
    once[np.nonzero(valid)[0]] = counts[inverse.reshape(-1)] == 1
    in_core = np.zeros(len(codes), dtype=bool)
    for s, e in cores:
        in_core[max(0, s - start):max(0, min(len(codes), e - start))] = True
    n = int((in_core & valid).sum())
    return float((once & in_core).sum()) / n if n else 0.0


def merge_stretches(found, gap=GAP):
    """[(start, end, [core], tandem share)] of the stretches `found` [(start, end, core, tandem share)], each
    moved out to its repeat's ends from its core (extend): those at most `gap` bp apart taken together, with
    their cores, and the highest of their shares."""
    merged = []
    for s, e, core, share in sorted(found):
        if merged and s - merged[-1][1] <= gap:
            merged[-1][1] = max(merged[-1][1], e)
            merged[-1][2].append(core)
            merged[-1][3] = max(merged[-1][3], share)
        else:
            merged.append([s, e, [core], share])
    return [tuple(m) for m in merged]


def find_targets(seq, runs, spans, n_haplotypes, min_score=MIN_SCORE, min_haplotypes=MIN_HAPLOTYPES,
                 min_length=MIN_LENGTH, min_single_copy=MIN_SINGLE_COPY, gap=GAP, window=WINDOW,
                 max_span=MAX_SPAN):
    """The targets of one contig, whose reference sequence is `seq` (upper case), from its runs and spans
    [(haplotype, start, end)] (Scan's) among `n_haplotypes` haplotypes (module docstring): (candidates,
    targets), each a list of dicts. A target's `status` is `kept`, `low_score` or `low_single_copy`, the
    first test it fails."""
    score, spanned = window_scores(runs, spans, len(seq), window, max_span)
    cands = candidates(score, spanned, n_haplotypes, window, min_score, min_haplotypes, gap)
    bseq = seq.encode('ascii', 'replace')
    found, cand_out = [], []
    for a, b in cands:
        step, windows = tandem_windows(bseq, a - CANDIDATE_PAD, b + CANDIDATE_PAD)
        stretches = [x for x in tandem_stretches(windows, step, gap=gap, min_length=min_length)
                     if x[1] > a and x[0] < b]
        inside = [t for p, t in windows if a <= p < b]
        cand_out.append({'start': a, 'end': b, 'score': round(float(score[a // window:b // window].max()), 4),
                         'spanned': int(spanned[a // window:b // window].max()),
                         'tandem': round(sum(inside) / max(1, len(inside)), 4),
                         'stretches': [[s, e] for s, e, _ in stretches]})
        for s, e, share in stretches:
            found.append(extend(seq, s, e) + ((s, e), share))
    out = []
    for s, e, cores, share in merge_stretches(found, gap):
        w0, w1 = s // window, max(s // window + 1, e // window)
        around = collections.defaultdict(int)
        run_bp = collections.defaultdict(int)
        for r in runs:
            ov = min(r.end, e) - max(r.start, s)
            if ov > 0:
                around[r.hap] += ov
                run_bp[r.hap] += r.bp
        haps = [h for h, v in around.items() if v >= 0.5 * (e - s)]
        t = {'start': s, 'end': e, 'length': e - s, 'cores': [list(c) for c in cores],
             'score': round(float(score[w0:w1].mean()), 4), 'max_score': round(float(score[w0:w1].max()), 4),
             'spanned': int(np.median(spanned[w0:w1])), 'haplotypes': len(haps),
             'run_bp': int(sum(run_bp[h] for h in haps)), 'tandem': round(share, 4),
             'single_copy': round(single_copy_share(seq, s, e, cores), 5)}
        if t['score'] < min_score:
            t['status'] = 'low_score'
        elif t['single_copy'] < min_single_copy:
            t['status'] = 'low_single_copy'
        else:
            t['status'] = 'kept'
        out.append(t)
    return cand_out, out


def reference_sequences(fastas, contigs):
    """{contig: its sequence, upper case} of `contigs` in the FASTA files `fastas`."""
    from .catalog import fasta_records
    want, seqs = set(contigs), {}
    for f in fastas:
        for name, s in fasta_records(f):
            if name in want:
                seqs[name] = s.upper()
    missing = [c for c in contigs if c not in seqs]
    if missing:
        raise ValueError('no sequence for %s in %s' % (', '.join(missing), ', '.join(fastas)))
    return seqs


def build(out, graph, fastas, contigs, ref_sample='CHM13', vg=None, threads=4, prefix='array',
          min_score=MIN_SCORE, min_haplotypes=MIN_HAPLOTYPES, min_length=MIN_LENGTH,
          min_single_copy=MIN_SINGLE_COPY, gap=GAP, max_span=MAX_SPAN, tmp_dir=None):
    """Write the kept targets of `contigs` to `out`, a BED (gzipped when the name ends .gz, empty when there
    are none), from `graph` and the reference's sequence of each contig in `fastas` (module docstring).
    Walks read before the reference's are kept in `tmp_dir`, by default the directory of `out` (scan).
    Returns the summary: the number of `targets` kept and their `bp`; the graph's `haplotypes`, and the
    `runs` of their walks; `candidates`, each with its contig; and `by_target`, every target found, kept or
    not, with its contig, and its id when kept."""
    contigs = list(contigs)
    seqs = reference_sequences(fastas, contigs)
    s = scan(graph, contigs, ref_sample=ref_sample, vg=vg, threads=threads,
             tmp_dir=tmp_dir or os.path.dirname(os.path.abspath(out)))
    runs_by, spans_by = collections.defaultdict(list), collections.defaultdict(list)
    for r in s.runs:
        runs_by[r.contig].append(r)
    for h, c, a, b in s.spans:
        spans_by[c].append((h, a, b))
    summary = {'targets': 0, 'bp': 0, 'haplotypes': len(s.haplotypes), 'runs': len(s.runs), 'candidates': [],
               'by_target': []}
    with open_text(out, 'wt') as f:
        for ci, contig in enumerate(contigs):
            if len(seqs[contig]) != s.lengths[contig]:
                raise ValueError('%s: the reference sequence is %d bp and its walk %d' % (
                    contig, len(seqs[contig]), s.lengths[contig]))
            cands, targets = find_targets(seqs[contig], runs_by[ci], spans_by[ci], len(s.haplotypes),
                                          min_score=min_score, min_haplotypes=min_haplotypes,
                                          min_length=min_length, min_single_copy=min_single_copy, gap=gap,
                                          max_span=max_span)
            summary['candidates'].extend(dict(c, chrom=contig) for c in cands)
            n = 0
            for t in targets:
                t = dict(t, chrom=contig)
                if t['status'] == 'kept':
                    n += 1
                    t['id'] = '%s_%s_%d' % (prefix, contig, n)
                    f.write('%s\t%d\t%d\t%s\n' % (contig, t['start'], t['end'], t['id']))
                    summary['targets'] += 1
                    summary['bp'] += t['length']
                summary['by_target'].append(t)
    return summary
