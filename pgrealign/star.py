"""The star: one multiple alignment of a region's alleles and fragments, around one of its alleles.

This module is the alignment method on its own. It takes sequences and returns rows, and knows nothing
of graphs, files or the pipeline's stages, so other tools can call `star_msa` directly. realign.py
applies it to the region packages that extract.py writes.

**Input.**
- Alleles are a region's distinct whole sequences, each with a weight, the number of haplotypes that
  carry it. Only an allele of positive weight can be the centre.
- Fragments are sequences that cover only part of the region, each with a side. A `left` fragment
  starts at the region's left end, a `right` fragment ends at its right end, and an `internal`
  fragment touches neither end.

**Method.**
1. **Centre.** The centre is the allele the caller names, as realign.py names a region's reference
   allele, or else the medoid: the allele of positive weight with the least weighted sum of k-mer
   distances to all the alleles. The distance between two alleles is one minus the Jaccard index of
   their k-mer multisets: the copies of each k-mer the two share, over the copies in either. Ties go
   to the earlier allele. In a region so large that comparing every pair exactly would take too long,
   the Jaccard index is estimated from a fixed-size sketch of each multiset (`medoid`).
   - **Homology.** With `min_share`, the region is refused (NotHomologous) when an allele of positive
     weight shares less than that fraction of its distinct k-mers with the centre's, over those of
     whichever of the two has fewer (`share`), so an allele that is the centre plus an insertion, or
     minus a deletion, shares them all. Such an allele is unrelated to the centre, or reversed, as at
     an inversion: it has no good forward alignment to it, and the aligner would thread it through
     the centre with chance matches, each a variant of its own. An allele shorter than HOMOLOGY_BP is
     not judged, nor is any allele when the centre is: one variant can remove most of a short allele's
     k-mers, and a short allele cannot be threaded into many variants. Fragments are not judged.
2. **Pairwise alignment.** Every other allele is aligned to the centre with a global alignment,
   unbanded unless its dynamic-programming matrix would be too large (`max_cells`). An allele
   identical to the centre takes the centre's row; an empty allele, or an empty centre, is aligned as
   one deletion or insertion. A pair too large to align unbanded is aligned twice (`long_pair`): with
   the widest band that keeps within `max_cells` cells (`band_width`), and with abPOA's minimizer
   seeding, which aligns the two between shared minimizers. The one that scores higher under the
   scores is kept, the band's on a tie. A band reaches only so far from the diagonals that start and
   end the matrix, so it misses an alignment that strays further, as one that inserts several
   copies of a repeat in one place and deletes others elsewhere does; seeding has no such limit, but
   can chain the wrong copies of a repeat. Where seeding's is kept, it is then realigned window by
   window (`refine_pair`), each window between two runs of ANCHOR matched columns and at most
   `max_cells` cells, and each window's new alignment kept where it scores higher.
3. **Normalisation.** Each pair's indels are shifted left wherever the alignment's score stays the
   same.
4. **Merge.** The alignment has one column per centre base, and an insertion slot between each two
   centre bases and at both ends. The distinct insertions that fall in one slot are aligned to each
   other, longest first, with a banded alignment.
5. **Fragments.** A fragment that occurs in an allele, at the end its side names or anywhere if it is
   internal, takes that allele's row, cut to the matching bases. The first such allele in input order
   is used. Any other fragment is aligned to the centre like an allele and joins the merge.

Every row spells its input exactly, and every row has the same length; `star_msa` checks both.

**Alphabet.** The aligner sees A, C, G, T and N only. Any other character is aligned as N and restored
in the returned rows.
"""
import collections
import ctypes
import os
import shutil
import subprocess
import tempfile

K = 15
HOMOLOGY_BP = 100       # the shortest allele, and centre, that check_homology judges
ANCHOR = 32             # the matched columns in a row at which refine_pair may cut an alignment
_CODE = {'A': 0, 'C': 1, 'G': 2, 'T': 3}
_ALIGNABLE = frozenset('ACGTN')
_COMPLEMENT = str.maketrans('ACGTN', 'TGCAN')


class RealignError(Exception):
    """A region that could not be aligned. `status` names the reason in realign's output."""
    status = 'error'

    def __init__(self, message):
        super().__init__(message)


class TooBig(RealignError):
    status = 'too_big'


class AlignerFailed(RealignError):
    status = 'aligner_failed'


class ReservationRefused(AlignerFailed):
    """abPOA could not reserve its matrices on this machine (memory.py), which says nothing about the region."""
    status = 'reservation_refused'


class AlignerKilled(AlignerFailed):
    """abPOA was killed by a signal, as by the kernel's OOM killer or a job's memory limit: a failure of the
    machine, not of the region."""
    status = 'aligner_killed'


class NotHomologous(RealignError):
    status = 'not_homologous'


# ----------------------------------------------------------------------------- scores

class Scores:
    """abPOA's scores: match and mismatch, and two-piece gap open and extension penalties (o1, o2) and
    (e1, e2). A gap of length n costs min(o1 + n * e1, o2 + n * e2)."""
    __slots__ = ('match', 'mismatch', 'gap_open', 'gap_ext')

    def __init__(self, match=2, mismatch=4, gap_open=(4, 24), gap_ext=(2, 1)):
        self.match, self.mismatch = int(match), int(mismatch)
        self.gap_open = tuple(int(x) for x in gap_open)
        self.gap_ext = tuple(int(x) for x in gap_ext)

    def flags(self):
        """abPOA's command-line flags for these scores."""
        return ['-M', str(self.match), '-X', str(self.mismatch),
                '-O', '%d,%d' % self.gap_open, '-E', '%d,%d' % self.gap_ext]

    def gap(self, n):
        """The cost of a gap of n columns, 0 for none."""
        return min(self.gap_open[0] + n * self.gap_ext[0], self.gap_open[1] + n * self.gap_ext[1]) if n else 0

    def score(self, a, b):
        """The score of the two-row alignment (a, b), as abPOA scores one: a match or a mismatch for each
        column with two bases, nothing where either is N, and the cost of a gap (`gap`) for each run of
        columns with a base in the same one row only. A column with no base counts for nothing."""
        total, run, side = 0, 0, None
        for x, y in zip(a, b):
            if x == '-' or y == '-':
                if x == y:
                    continue
                if (x == '-') != side:
                    total -= self.gap(run)
                    run, side = 0, x == '-'
                run += 1
                continue
            total -= self.gap(run)
            run, side = 0, None
            if x != 'N' and y != 'N':
                total += self.match if x == y else -self.mismatch
        return total - self.gap(run)

    @classmethod
    def parse(cls, text):
        """Scores from abPOA flags, e.g. '-M 8 -X 16 -O 16,96 -E 8,1'. A flag left out takes abPOA's
        default, so '' gives abPOA's defaults."""
        s, toks = cls(), text.split()
        if len(toks) % 2:
            raise ValueError('scores need a value after every flag: %r' % text)
        for flag, value in zip(toks[0::2], toks[1::2]):
            if flag == '-M':
                s.match = int(value)
            elif flag == '-X':
                s.mismatch = int(value)
            elif flag in ('-O', '-E'):
                pair = tuple(int(x) for x in value.split(','))
                if len(pair) != 2:
                    raise ValueError('%s takes two values, as in 4,24: %r' % (flag, value))
                if flag == '-O':
                    s.gap_open = pair
                else:
                    s.gap_ext = pair
            else:
                raise ValueError('unknown scoring flag %r (use -M, -X, -O, -E)' % flag)
        return s

    def __eq__(self, other):
        return isinstance(other, Scores) and self.flags() == other.flags()

    def __repr__(self):
        return 'Scores(match=%d, mismatch=%d, gap_open=%r, gap_ext=%r)' % (
            self.match, self.mismatch, self.gap_open, self.gap_ext)


# abPOA's defaults times four, except the long-gap extension, which stays 1: a long indel then costs a
# quarter as much per base, relative to a match. Under the defaults, two unrelated stretches are
# cheaper to align base against base, threading short gaps through chance matches, than to delete one
# and insert the other, so one replacement becomes many small bubbles.
SCORES = Scores(match=8, mismatch=16, gap_open=(16, 96), gap_ext=(8, 1))


# ----------------------------------------------------------------------------- the aligner

def read_fasta_rows(path):
    out, name, chunks = collections.OrderedDict(), None, []
    with open(path) as f:
        for line in f:
            if line.startswith('>'):
                if name is not None:
                    out[name] = ''.join(chunks)
                name, chunks = line[1:].split()[0], []
            else:
                chunks.append(line.strip())
    if name is not None:
        out[name] = ''.join(chunks)
    return out


LIST_PATH = 1000        # abPOA reads each line of its list of files (-l) into 1024 bytes


class Abpoa:
    """The default aligner: the abpoa program.

    Use it as a context manager, which owns a temporary directory. Calling it with a list of sequences
    returns their global multiple alignment, one upper-case row per sequence in input order:
    `abpoa -m 0 -r 1 <scores>`, with `-b -1` (no band) unless `banded` is true. abPOA's adaptive band
    then applies, 10 cells plus 1% of the sequence's length either side (`default_band`) if `banded` is
    True, and `banded` cells either side if it is a number (`-b <banded> -f 0`). With `seeded` too,
    abPOA aligns between the minimizers the sequences share (`-S`), its own band within each window.

    `many` makes several such alignments in one run of the program (`abpoa -l`), which gives each the rows
    it would have on its own. abPOA keeps its matrices from one alignment to the next, so the run takes
    the memory of its largest alignment once, where a run per alignment maps it, and has the kernel clear
    it, every time: on Linux that was most of the time of a region's alignments."""

    def __init__(self, exe='abpoa', scores=SCORES, workdir=None):
        self.exe, self.scores, self.workdir = exe, scores, workdir
        self.dir = None

    def __enter__(self):
        self.dir = tempfile.mkdtemp(prefix='realign.', dir=self.workdir)
        return self

    def __exit__(self, *exc):
        shutil.rmtree(self.dir, ignore_errors=True)
        self.dir = None
        return False

    def flags(self, seqs, banded, seeded=False):
        """abPOA's flags for aligning `seqs`, after `-m 0 -r 1`."""
        if not banded:
            return self.scores.flags() + ['-b', '-1']
        if seeded:
            return self.scores.flags() + ['-S']
        if banded is True:
            return self.scores.flags()
        return self.scores.flags() + ['-b', str(int(banded)), '-f', '0']

    def __call__(self, seqs, banded=False, seeded=False):
        return self.many([seqs], banded, seeded)[0]

    def many(self, groups, banded=False, seeded=False):
        """The alignment of each of `groups`, lists of sequences, as calling this with it would return it,
        all from one run of abPOA, which is given them largest first, so that it maps its matrices once. In
        a directory whose path is too long for abPOA's list of files, a run each."""
        groups = list(groups)
        if not groups:
            return []
        fas = [os.path.join(self.dir, 'in.%d.fa' % g) for g in range(len(groups))]
        if len(groups) > 1 and max(map(len, fas)) >= LIST_PATH:
            return [self.many([seqs], banded, seeded)[0] for seqs in groups]
        for fa, (g, seqs) in zip(fas, enumerate(groups)):
            with open(fa, 'w') as f:
                for i, s in enumerate(seqs):
                    f.write('>s%d_%d\n%s\n' % (g, i, s))
        if len(fas) == 1:
            source = fas
        else:
            # by the cells of a group's first alignment, its second sequence to its first
            cells = [len(seqs[0]) * len(seqs[1]) if len(seqs) > 1 else 0 for seqs in groups]
            source = ['-l', os.path.join(self.dir, 'in.list')]
            with open(source[1], 'w') as f:
                f.write(''.join(fas[g] + '\n' for g in sorted(range(len(groups)), key=lambda g: -cells[g])))
        out = os.path.join(self.dir, 'out.fa')
        flags = self.flags(groups[0], banded, seeded)
        try:
            with open(out, 'w') as o:
                subprocess.run([self.exe, '-m', '0', '-r', '1', *flags, *source], stdout=o,
                               stderr=subprocess.PIPE, check=True)
        except subprocess.CalledProcessError as e:
            err = (e.stderr or b'').decode(errors='replace').strip()
            if e.returncode < 0:
                raise AlignerKilled('abPOA was killed by signal %d: %s' % (-e.returncode, err[-300:]))
            failed = ReservationRefused if 'posix_memalign fail' in err or 'mmap fail' in err else AlignerFailed
            raise failed('abPOA exited with %d: %s' % (e.returncode, err[-300:]))
        rows = read_fasta_rows(out)
        n = sum(len(seqs) for seqs in groups)
        try:
            if len(rows) != n:
                raise KeyError
            return [[rows['s%d_%d' % (g, i)].upper() for i in range(len(seqs))] for g, seqs in enumerate(groups)]
        except KeyError:
            raise AlignerFailed('abPOA returned %d rows for %d sequences' % (len(rows), n))



class _PlegmaRefOptions(ctypes.Structure):
    """Exact mirror of `plegma_ref_options` in plegma's `capi/plegma.h`."""
    _fields_ = [
        ('size', ctypes.c_uint32),
        ('preset', ctypes.c_int32),
        ('match', ctypes.c_int32),
        ('mismatch', ctypes.c_int32),
        ('gap_open1', ctypes.c_int32),
        ('gap_extend1', ctypes.c_int32),
        ('gap_open2', ctypes.c_int32),
        ('gap_extend2', ctypes.c_int32),
        ('fallback', ctypes.c_int32),
        ('fragment_global', ctypes.c_int32),
        ('threads', ctypes.c_int32),
        ('reserved', ctypes.c_int32),
        ('max_memory', ctypes.c_size_t),
        ('max_exact_cells', ctypes.c_size_t),
    ]


_PLEGMA_REQUIRED = (
    'plegma_ref_options_init',
    'plegma_ref_msa_ex',
    'plegma_result_parts',
    'plegma_result_sequence',
    'plegma_result_error',
    'plegma_result_free',
)


def _load_libplegma(exe='plegma', lib=None):
    """Loads `libplegma` next to `exe` (or at explicit path `lib`), returning `(cdll, path)` or `None`."""
    candidates = []
    if lib is False:
        return None
    if lib:
        candidates.append(lib)
    else:
        found = shutil.which(exe)
        if not found:
            return None
        real = os.path.realpath(found)
        d = os.path.dirname(real)
        for name in ('libplegma.so', 'libplegma.dylib'):
            candidates.append(os.path.join(d, name))
            candidates.append(os.path.join(os.path.dirname(d), 'lib', name))
    for path in candidates:
        if not path or not os.path.isfile(path):
            continue
        try:
            cdll = ctypes.CDLL(path)
            if not all(hasattr(cdll, sym) for sym in _PLEGMA_REQUIRED):
                continue
            cdll.plegma_ref_options_init.argtypes = [ctypes.POINTER(_PlegmaRefOptions)]
            cdll.plegma_ref_options_init.restype = None
            cdll.plegma_ref_msa_ex.argtypes = [
                ctypes.c_size_t,
                ctypes.POINTER(ctypes.POINTER(ctypes.c_uint8)),
                ctypes.POINTER(ctypes.c_size_t),
                ctypes.c_size_t,
                ctypes.POINTER(ctypes.POINTER(ctypes.c_uint8)),
                ctypes.POINTER(ctypes.c_size_t),
                ctypes.POINTER(ctypes.c_int32),
                ctypes.c_char_p,
                ctypes.c_size_t,
                ctypes.c_char_p,
                ctypes.c_size_t,
                ctypes.POINTER(_PlegmaRefOptions),
            ]
            cdll.plegma_ref_msa_ex.restype = ctypes.c_void_p
            cdll.plegma_result_parts.argtypes = [ctypes.c_void_p]
            cdll.plegma_result_parts.restype = ctypes.c_size_t
            cdll.plegma_result_sequence.argtypes = [ctypes.c_void_p, ctypes.c_size_t, ctypes.POINTER(ctypes.c_size_t)]
            cdll.plegma_result_sequence.restype = ctypes.c_void_p
            cdll.plegma_result_error.argtypes = [ctypes.c_void_p]
            cdll.plegma_result_error.restype = ctypes.c_char_p
            cdll.plegma_result_free.argtypes = [ctypes.c_void_p]
            cdll.plegma_result_free.restype = None
            return cdll, path
        except OSError:
            continue
    return None


class Plegma:
    """Plegma (`plegma ref`), called in-process via a sibling `libplegma.so`/`.dylib` when present, or as a
    subprocess otherwise. Implements the same context-manager and `many` interface as `Abpoa`, plus `star`
    for aligning a whole region's alleles and unplaced fragments in one reference-anchored call."""

    def __init__(self, exe='plegma', scores=SCORES, max_cells=None, threads=1, workdir=None, lib=None):
        self.exe = exe
        self.scores = scores
        self.max_cells = max_cells
        self.threads = max(1, int(threads))
        self.workdir = workdir
        self.lib = lib
        self._cdll = None
        self._lib_path = None
        self.dir = None

    def __enter__(self):
        self.dir = tempfile.mkdtemp(prefix='realign.plegma.', dir=self.workdir)
        loaded = _load_libplegma(self.exe, self.lib)
        if loaded is not None:
            self._cdll, self._lib_path = loaded
        return self

    def __exit__(self, *exc):
        shutil.rmtree(self.dir, ignore_errors=True)
        self.dir = None
        self._cdll = None
        self._lib_path = None
        return False

    def flags(self, max_cells=None):
        """`plegma ref` flags for aligning with `self.scores` and optional self-pinning `max_cells`."""
        mc = self.max_cells if max_cells is None else max_cells
        out = ['ref', '-r', '1', '--preset', 'pgrealign', '--no-fallback', *self.scores.flags()]
        if mc is not None and mc > 0:
            out.extend(['--max-cells', str(int(mc))])
        if self.threads > 1:
            out.extend(['-t', str(self.threads)])
        return out

    def _run_lib(self, seqs, max_cells=None):
        mc = self.max_cells if max_cells is None else max_cells
        n = len(seqs)
        raw = [s.encode('ascii') for s in seqs]
        bufs = [ctypes.create_string_buffer(b, len(b)) if b else None for b in raw]
        ptrs = (ctypes.POINTER(ctypes.c_uint8) * n)()
        lens = (ctypes.c_size_t * n)()
        for i, (b, buf) in enumerate(zip(raw, bufs)):
            lens[i] = len(b)
            if buf is not None:
                ptrs[i] = ctypes.cast(buf, ctypes.POINTER(ctypes.c_uint8))
        opts = _PlegmaRefOptions()
        self._cdll.plegma_ref_options_init(ctypes.byref(opts))
        opts.preset = 1  # PLEGMA_REF_PRESET_PGREALIGN
        opts.match = self.scores.match
        opts.mismatch = self.scores.mismatch
        opts.gap_open1, opts.gap_open2 = self.scores.gap_open
        opts.gap_extend1, opts.gap_extend2 = self.scores.gap_ext
        opts.fallback = 0
        opts.fragment_global = 1
        opts.threads = self.threads
        opts.max_memory = 0
        opts.max_exact_cells = int(mc) if (mc is not None and mc > 0) else 0
        res = self._cdll.plegma_ref_msa_ex(
            n, ptrs, lens, 0, None, None, None, None, 0, None, 0, ctypes.byref(opts),
        )
        if not res:
            raise AlignerFailed('plegma_ref_msa_ex returned NULL')
        try:
            err = self._cdll.plegma_result_error(res)
            if err:
                msg = err.decode('utf-8', errors='replace')
                low = msg.lower()
                if 'memory' in low or 'alloc' in low or 'oom' in low:
                    raise ReservationRefused('plegma failed: %s' % msg)
                raise AlignerFailed('plegma failed: %s' % msg)
            parts = int(self._cdll.plegma_result_parts(res))
            if parts != n:
                raise AlignerFailed('plegma returned %d rows for %d sequences' % (parts, n))
            rows = []
            for i in range(parts):
                ln = ctypes.c_size_t(0)
                ptr = self._cdll.plegma_result_sequence(res, i, ctypes.byref(ln))
                if not ptr or ln.value == 0:
                    rows.append('')
                else:
                    rows.append(ctypes.string_at(ptr, ln.value).decode('ascii').upper())
            return rows
        finally:
            self._cdll.plegma_result_free(res)

    def _run_cli(self, groups, max_cells=None):
        groups = list(groups)
        if not groups:
            return []
        fas = [os.path.join(self.dir, 'in.%d.fa' % g) for g in range(len(groups))]
        if len(groups) > 1 and max(map(len, fas)) >= LIST_PATH:
            return [self._run_cli([seqs], max_cells=max_cells)[0] for seqs in groups]
        for fa, (g, seqs) in zip(fas, enumerate(groups)):
            with open(fa, 'w') as f:
                for i, s in enumerate(seqs):
                    f.write('>s%d_%d\n%s\n' % (g, i, s))
        if len(fas) == 1:
            source = fas
        else:
            list_path = os.path.join(self.dir, 'in.list')
            with open(list_path, 'w') as f:
                f.write(''.join(fa + '\n' for fa in fas))
            source = ['-l', list_path]
        out = os.path.join(self.dir, 'out.fa')
        cmd = [self.exe, *self.flags(max_cells), *source]
        try:
            with open(out, 'w') as o:
                subprocess.run(cmd, stdout=o, stderr=subprocess.PIPE, check=True)
        except subprocess.CalledProcessError as e:
            err = (e.stderr or b'').decode(errors='replace').strip()
            if e.returncode < 0:
                raise AlignerKilled('plegma was killed by signal %d: %s' % (-e.returncode, err[-300:]))
            low = err.lower()
            failed = ReservationRefused if ('posix_memalign fail' in low or 'mmap fail' in low or 'out of memory' in low) else AlignerFailed
            raise failed('plegma exited with %d: %s' % (e.returncode, err[-300:]))
        rows = read_fasta_rows(out)
        n = sum(len(seqs) for seqs in groups)
        try:
            if len(rows) != n:
                raise KeyError
            return [[rows['s%d_%d' % (g, i)].upper() for i in range(len(seqs))] for g, seqs in enumerate(groups)]
        except KeyError:
            raise AlignerFailed('plegma returned %d rows for %d sequences' % (len(rows), n))

    def star(self, seqs, max_cells=None):
        """Align `seqs[1:]` to reference `seqs[0]` and merge their insertion slots in one call."""
        seqs = list(seqs)
        if not seqs:
            return []
        if self._cdll is not None:
            return self._run_lib(seqs, max_cells=max_cells)
        return self._run_cli([seqs], max_cells=max_cells)[0]

    def __call__(self, seqs, banded=False, seeded=False):
        return self.star(seqs, max_cells=self.max_cells)

    def many(self, groups, banded=False, seeded=False):
        groups = list(groups)
        if not groups:
            return []
        if self._cdll is not None:
            return [self._run_lib(seqs, max_cells=self.max_cells) for seqs in groups]
        return self._run_cli(groups, max_cells=self.max_cells)


def align_many(align, groups, banded=False):
    """The alignment of each of `groups`, lists of sequences, by the aligner `align`: in one run if it has a
    `many`, as Abpoa has, and otherwise one call each."""
    many = getattr(align, 'many', None)
    if many is not None:
        return many(groups, banded=banded) if groups else []
    return [align(seqs, banded=True) if banded else align(seqs) for seqs in groups]


# ----------------------------------------------------------------------------- centre

def kmer_counts(seq, k=K):
    """The multiset of k-mers, {k-mer code: copies}. k-mers holding a base other than A, C, G or T are
    skipped."""
    out = collections.Counter()
    mask = (1 << (2 * k)) - 1
    code, valid = 0, 0
    for c in seq:
        v = _CODE.get(c)
        if v is None:
            code, valid = 0, 0
            continue
        code = ((code << 2) | v) & mask
        valid += 1
        if valid >= k:
            out[code] += 1
    return out


# Choosing the centre compares every pair of alleles. Exactly, a pair costs about as many steps as the
# smaller allele has distinct k-mers; above MEDOID_WORK steps in all, the distances are estimated from
# sketches instead, which makes each pair cost about SKETCH steps whatever the alleles' length.
MEDOID_WORK = 1_000_000_000
SKETCH = 1000
_MIX = 0x9E3779B97F4A7C15
_MASK64 = (1 << 64) - 1


def sketch(counts, size=SKETCH):
    """The `size` smallest hashes of an allele's k-mer multiset, sorted. Each copy of a k-mer is its own
    element, so copy number counts, as in the exact distance. The hash is fixed, so the sketch is the
    same in every run."""
    hashes = []
    for code, n in counts.items():
        for j in range(1, n + 1):
            x = ((code << 20) ^ j) * _MIX & _MASK64
            x ^= x >> 29
            hashes.append(x * _MIX & _MASK64)
    hashes.sort()
    return hashes[:size]


def sketch_distance(a, b, size=SKETCH):
    """One minus the Jaccard index of two multisets, estimated from their sketches."""
    union = sorted(set(a) | set(b))[:size]
    if not union:
        return 1.0
    sa, sb = set(a), set(b)
    return 1.0 - sum(1 for h in union if h in sa and h in sb) / len(union)


def medoid(seqs, weights, k=K, max_work=MEDOID_WORK, counts=None):
    """Index of the sequence minimising sum_j w_j (1 - Jaccard(i, j)) over all the others; ties go to the
    lower index. Jaccard is over k-mer multisets: the copies of each k-mer the two share, over the
    copies in either. When comparing every pair exactly would take more than `max_work` steps, Jaccard
    is estimated from each sequence's sketch. Only sequences of positive weight are candidates, when
    there are any. `counts` are the sequences' kmer_counts, if made already."""
    n = len(seqs)
    counts = [kmer_counts(s, k) for s in seqs] if counts is None else counts
    sizes = [sum(c.values()) for c in counts]
    distinct = sorted(len(c) for c in counts)
    # each pair costs about the smaller one's distinct k-mers; sorted, the i-th is the smaller n-1-i times
    work = sum(d * (n - 1 - i) for i, d in enumerate(distinct))
    sketches = [sketch(c) for c in counts] if work > max_work else None
    dist = [[0.0] * n for _ in range(n)]
    for i in range(n):
        for j in range(i + 1, n):
            if sketches is not None:
                d = sketch_distance(sketches[i], sketches[j])
            else:
                a, b = counts[i], counts[j]
                inter = sum(min(a[x], b[x]) for x in a.keys() & b.keys())
                uni = sizes[i] + sizes[j] - inter
                d = 1.0 - (inter / uni if uni else 1.0)
            dist[i][j] = dist[j][i] = d
    cands = [i for i in range(n) if weights[i] > 0] or list(range(n))
    best = None
    for i in cands:
        d = 0.0
        for j in range(n):
            if i != j:
                d += weights[j] * dist[i][j]
        if best is None or d < best[0]:
            best = (d, i)
    return best[1]


def share(a, b):
    """The distinct k-mers that two kmer_counts `a` and `b` share, as a fraction of the distinct k-mers of
    whichever has fewer, or None if either has none. A sequence that is the other plus an insertion, or
    minus a deletion, shares them all."""
    fewer = min(len(a), len(b))
    if not fewer:
        return None
    return len(a.keys() & b.keys()) / fewer


def check_homology(names, weights, counts, ci, seqs, min_share, k=K):
    """Raise NotHomologous if an allele of positive weight and at least HOMOLOGY_BP bases shares (`share`)
    less than `min_share` of its k-mers with the centre, names[ci], when the centre has HOMOLOGY_BP bases
    or more. `counts` are the alleles' kmer_counts, and `seqs` {name: sequence} their sequences."""
    if len(seqs[names[ci]]) < HOMOLOGY_BP:
        return
    low = []
    for i, (w, c) in enumerate(zip(weights, counts)):
        if i != ci and w > 0 and len(seqs[names[i]]) >= HOMOLOGY_BP:
            s = share(c, counts[ci])
            if s is not None and s < min_share:
                low.append((s, i))
    if not low:
        return
    s, i = min(low)
    rc = share(kmer_counts(seqs[names[i]].translate(_COMPLEMENT)[::-1], k), counts[ci])
    raise NotHomologous('%d of %d alleles (weight %d) share less than %g of their %d-mers with the centre %s; '
                        'the least, %s (weight %d), shares %.3f, and %.3f reverse-complemented' % (
                            len(low), len(names), sum(weights[j] for _, j in low), min_share, k, names[ci],
                            names[i], weights[i], s, rc or 0.0))


# ----------------------------------------------------------------------------- pieces of the star

def left_normalise_pair(a, b):
    """Shift the indels of a two-row alignment left wherever its score stays the same, until nothing
    moves."""
    a, b = list(a), list(b)
    n = len(a)
    moved = True
    while moved:
        moved = False
        for g, o in ((a, b), (b, a)):
            c = 0
            while c < n:
                if g[c] != '-' or o[c] == '-':
                    c += 1
                    continue
                e = c
                while e < n and g[e] == '-' and o[e] != '-':
                    e += 1
                end, s = e, c
                while s > 0 and g[s - 1] != '-' and o[s - 1] != '-' and o[s - 1] == o[e - 1]:
                    g[e - 1], g[s - 1] = g[s - 1], '-'
                    s, e = s - 1, e - 1
                    moved = True
                c = end
    return ''.join(a), ''.join(b)


def default_band(m):
    """abPOA's own adaptive band, in cells either side, aligning a sequence of m bases: 10 cells plus 1% of m
    (its -b 10 -f 0.01)."""
    return 10 + m // 100


def band_width(n, m, max_cells):
    """The band, in cells either side, with which long_pair aligns a sequence of m bases to one of n: the
    widest whose cells, |n - m| + 2w in each of the n rows, keep within `max_cells`, and never narrower
    than abPOA's own (default_band)."""
    return max(default_band(m), (max_cells // n - abs(n - m)) // 2)


def _pair(centre, seq, rows):
    """The aligner's rows for `centre` and `seq` without their all-gap columns, checked to spell their
    inputs, and left-normalised."""
    ca, sa = rows
    keep = [i for i in range(len(ca)) if ca[i] != '-' or sa[i] != '-']
    ca, sa = ''.join(ca[i] for i in keep), ''.join(sa[i] for i in keep)
    if ca.replace('-', '') != centre or sa.replace('-', '') != seq:
        raise AlignerFailed('the aligner\'s rows do not spell their inputs')
    return left_normalise_pair(ca, sa)


def align_pair(centre, seq, align, max_cells=None, scores=SCORES):
    """The left-normalised global alignment of `seq` to `centre`, as (centre row, row): unbanded, unless its
    matrix would exceed `max_cells` cells, and then long_pair's."""
    if seq == centre:
        return centre, seq
    if not centre or not seq:
        return centre + '-' * len(seq), '-' * len(centre) + seq
    if max_cells is not None and len(centre) * len(seq) > max_cells:
        return long_pair(centre, seq, align, max_cells, scores)[0]
    return _pair(centre, seq, align([centre, seq]))


def long_pair(centre, seq, align, max_cells, scores=SCORES):
    """The alignment of `seq` to `centre`, two sequences whose matrix exceeds `max_cells` cells (see the
    module docstring): (centre row, row), whether seeding's alignment was kept, and the number of windows
    refine_pair then improved."""
    banded = _pair(centre, seq, align([centre, seq], banded=band_width(len(centre), len(seq), max_cells)))
    seeded = _pair(centre, seq, align([centre, seq], banded=True, seeded=True))
    if scores.score(*seeded) <= scores.score(*banded):
        return banded, False, 0
    rows, better = refine_pair(*seeded, align, max_cells, scores)
    return rows, True, better


def refine_pair(ca, sa, align, max_cells, scores=SCORES, anchor=ANCHOR):
    """The two-row alignment (ca, sa) realigned window by window. It is cut at each run of `anchor` or more
    matched columns, the stretches between the runs are joined, in order, into windows of as many as keep
    within `max_cells` cells, the product of a window's bases in the two rows, and each window is aligned
    unbanded and kept where that scores higher. A stretch that alone exceeds max_cells is left as it is.
    The score can only rise, since no gap crosses a matched column. Returns the alignment,
    left-normalised, and the number of windows that changed."""
    n = len(ca)
    runs, i = [(0, 0)], 0             # [start, end) of each run of `anchor` matched columns, and both ends
    while i < n:
        j = i
        while j < n and ca[j] == sa[j] != '-':
            j += 1
        if j - i >= anchor:
            runs.append((i, j))
        i = max(j, i + 1)
    runs.append((n, n))
    cpos, spos = [0], [0]             # each row's bases before each column
    for x, y in zip(ca, sa):
        cpos.append(cpos[-1] + (x != '-'))
        spos.append(spos[-1] + (y != '-'))
    out, better, k = [], 0, 0
    while k < len(runs) - 1:
        lo, j = runs[k][1], k + 1
        while j + 1 < len(runs) and \
                (cpos[runs[j + 1][0]] - cpos[lo]) * (spos[runs[j + 1][0]] - spos[lo]) <= max_cells:
            j += 1
        hi = runs[j][0]
        wc, ws = ca[lo:hi], sa[lo:hi]
        c, s = wc.replace('-', ''), ws.replace('-', '')
        if wc != ws and c and s and len(c) * len(s) <= max_cells:
            rc, rs = _pair(c, s, align([c, s])) if c != s else (c, s)
            if scores.score(rc, rs) > scores.score(wc, ws):
                wc, ws, better = rc, rs, better + 1
        out.append((wc + ca[hi:runs[j][1]], ws + sa[hi:runs[j][1]]))
        k = j
    return left_normalise_pair(''.join(x for x, _ in out), ''.join(y for _, y in out)), better


def star_merge(centre, pairs, align):
    """Merge pairwise alignments to the centre, {name: (centre row, row)}, into one alignment
    {name: row}, and the number of slot alignments it ran."""
    n = len(centre)
    cols, ins = {}, {}
    for k, (ca, sa) in pairs.items():
        col, slot, p = ['-'] * n, collections.defaultdict(list), 0
        for x, y in zip(ca, sa):
            if x == '-':
                if y != '-':
                    slot[p].append(y)
            else:
                col[p] = y
                p += 1
        if p != n:
            raise ValueError('pairwise centre row of %s spells %d of %d bases' % (k, p, n))
        cols[k], ins[k] = col, {q: ''.join(v) for q, v in slot.items()}
    byslot = collections.defaultdict(set)
    for d in ins.values():
        for q, s in d.items():
            byslot[q].add(s)
    slot_rows, aligned = {}, {}
    for q, strs in byslot.items():
        if len(strs) == 1:
            s = next(iter(strs))
            slot_rows[q] = (len(s), {s: s})
        else:
            aligned[q] = sorted(strs, key=lambda x: (-len(x), x))
    slot_alignments = len(aligned)
    for (q, recs), got in zip(aligned.items(), align_many(align, list(aligned.values()), banded=True)):
        al = dict(zip(recs, got))
        slot_rows[q] = (len(al[recs[0]]), al)
    out = {}
    for k in pairs:
        parts = []
        for q in range(n + 1):
            if q in slot_rows:
                w, al = slot_rows[q]
                s = ins[k].get(q)
                parts.append(al[s] if s else '-' * w)
            if q < n:
                parts.append(cols[k][q])
        out[k] = ''.join(parts)
    return out, slot_alignments


def drop_gap_columns(rows):
    """The alignment without its all-gap columns."""
    names = list(rows)
    if not names:
        return rows
    L = len(rows[names[0]])
    keep = [c for c in range(L) if any(rows[n][c] != '-' for n in names)]
    return {n: ''.join(rows[n][c] for c in keep) for n in names}


def place_fragment(frag, side, alleles, rows):
    """A row for a fragment, cut from the row of the first allele that contains it, or None.
    A left fragment must be a prefix of the allele, a right fragment a suffix of it, and an internal
    fragment anywhere in it, at its leftmost occurrence. `alleles` is [(id, sequence)]."""
    for aid, seq in alleles:
        if side == 'left':
            pos = 0 if seq.startswith(frag) else -1
        elif side == 'right':
            pos = len(seq) - len(frag) if seq.endswith(frag) else -1
        else:
            pos = seq.find(frag)
        if pos < 0:
            continue
        row, out, k = rows[aid], [], 0
        for ch in row:
            if ch == '-':
                out.append('-')
            else:
                out.append(ch if pos <= k < pos + len(frag) else '-')
                k += 1
        return ''.join(out)
    return None


def respell(row, seq):
    """`row` with its bases replaced, in order, by those of `seq`."""
    it = iter(seq)
    return ''.join('-' if c == '-' else next(it) for c in row)


# ----------------------------------------------------------------------------- the star

class StarMSA:
    """The result of star_msa: `rows` {id: row}, every row the same length; `centre`, the centre allele's
    id; `slot_alignments`, the number of insertion slots that needed an alignment; `fragments_exact`
    and `fragments_aligned`, the fragments placed in an allele and aligned to the centre;
    `banded_pairs`, the alignments to the centre too large to align unbanded (`max_cells`), which
    long_pair aligned; `seeded_pairs`, those of them for which it kept seeding's alignment; and
    `refined_windows`, the windows in which refine_pair then improved one."""
    __slots__ = ('rows', 'centre', 'slot_alignments', 'fragments_exact', 'fragments_aligned', 'banded_pairs',
                 'seeded_pairs', 'refined_windows')

    def __init__(self, rows, centre, slot_alignments, fragments_exact, fragments_aligned, banded_pairs=0,
                 seeded_pairs=0, refined_windows=0):
        self.rows, self.centre = rows, centre
        self.slot_alignments = slot_alignments
        self.fragments_exact, self.fragments_aligned = fragments_exact, fragments_aligned
        self.banded_pairs, self.seeded_pairs, self.refined_windows = banded_pairs, seeded_pairs, refined_windows


def star_msa(alleles, fragments=(), align=None, centre=None, k=K, max_cells=None, min_share=None,
             scores=SCORES):
    """The star alignment of a region (see the module docstring).

    `alleles` is a sequence of (id, sequence, weight), with distinct ids; `fragments` is a sequence of
    (id, sequence, side), side being 'left', 'right' or 'internal'. `align` is the aligner: called with a
    list of sequences, `banded` and `seeded` as Abpoa takes them, it returns their global alignment, one
    row per sequence in order. Pass an Abpoa inside its `with` block, and its scores as `scores`, by which
    long_pair chooses between alignments. `centre` names the centre allele instead of the medoid. An
    alignment to the centre whose dynamic-programming matrix, the product of the two lengths, would exceed
    `max_cells` is made by long_pair; every other one is unbanded. With `min_share`, raises NotHomologous,
    before aligning anything, if an allele of positive weight shares less than that fraction of its k-mers
    with the centre (check_homology). Returns a StarMSA.
    """
    if align is None:
        raise ValueError('star_msa needs an aligner, e.g. `with Abpoa() as align`')
    if not alleles:
        raise RealignError('no allele to align')
    ids = [a[0] for a in alleles] + [f[0] for f in fragments]
    if len(set(ids)) != len(ids):
        raise ValueError('allele and fragment ids must be distinct')
    for f in fragments:
        if f[2] not in ('left', 'right', 'internal'):
            raise ValueError('fragment %s has side %r' % (f[0], f[2]))
    orig = {m: s.upper() for m, s in [(a[0], a[1]) for a in alleles] + [(f[0], f[1]) for f in fragments]}
    seq = {m: s if set(s) <= _ALIGNABLE else ''.join(c if c in _ALIGNABLE else 'N' for c in s)
           for m, s in orig.items()}
    names = [a[0] for a in alleles]
    weights = [a[2] for a in alleles]
    counts = [kmer_counts(seq[m], k) for m in names] if centre is None or min_share else None
    if centre is None:
        cid = names[medoid([seq[m] for m in names], weights, k, counts=counts)]
    elif centre in seq and centre in names:
        cid = centre
    else:
        raise ValueError('centre %r is not an allele' % (centre,))
    if min_share:
        check_homology(names, weights, counts, names.index(cid), seq, min_share, k)
    cseq = seq[cid]
    found = [(m, orig[m]) for m in names]
    exact, unplaced = [], []
    for fid, _, side in fragments:
        if place_fragment(orig[fid], side, found, orig) is not None:
            exact.append((fid, side))
        else:
            unplaced.append(fid)
    big = set() if max_cells is None else {m for m in names + unplaced if seq[m] != cseq and seq[m] and cseq
                                           and len(cseq) * len(seq[m]) > max_cells}
    if hasattr(align, 'star') and cseq:
        others = list(dict.fromkeys(seq[m] for m in names + unplaced if seq[m] and seq[m] != cseq))
        if not others:
            width = len(cseq)
            row_of = {cseq: cseq}
        else:
            aligned_rows = align.star([cseq] + others, max_cells=max_cells)
            if len(aligned_rows) != 1 + len(others):
                raise AlignerFailed('aligner returned %d rows for %d sequences' % (len(aligned_rows), 1 + len(others)))
            width = len(aligned_rows[0])
            row_of = dict(zip([cseq] + others, aligned_rows))
        rows = {m: row_of[seq[m]] if seq[m] else '-' * width for m in names + unplaced}
        slot_alignments, seeded, refined = 0, len(big), 0
    else:
        # the alignments to the centre that are run unbanded, each distinct sequence's once, in one run of the aligner
        unbanded = list(dict.fromkeys(seq[m] for m in names + unplaced
                                      if m not in big and seq[m] and cseq and seq[m] != cseq))
        aligned = dict(zip(unbanded, align_many(align, [[cseq, s] for s in unbanded])))
        pairs, seeded, refined = collections.OrderedDict(), 0, 0
        for m in names + unplaced:
            if m in big:
                pairs[m], kept, better = long_pair(cseq, seq[m], align, max_cells, scores)
                seeded, refined = seeded + kept, refined + better
            elif seq[m] in aligned:
                pairs[m] = _pair(cseq, seq[m], aligned[seq[m]])
            else:
                pairs[m] = align_pair(cseq, seq[m], align)      # the centre's own sequence, or an empty one
        rows, slot_alignments = star_merge(cseq, pairs, align)
    for fid, side in exact:
        rows[fid] = place_fragment(orig[fid], side, found, rows)
    rows = drop_gap_columns(rows)
    rows = {m: respell(r, orig[m]) if seq[m] is not orig[m] else r for m, r in rows.items()}
    widths = {len(r) for r in rows.values()}
    if len(widths) != 1:
        raise ValueError('rows of unequal length')
    for m, r in rows.items():
        if r.replace('-', '') != orig[m]:
            raise ValueError('row %s does not spell its sequence' % m)
    return StarMSA(rows, cid, slot_alignments, len(exact), len(unplaced), len(big), seeded, refined)
