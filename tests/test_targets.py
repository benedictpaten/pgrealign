import json
import os
import random
import shutil
import tempfile
import unittest
from unittest import mock

from pgrealign import targets


def rand(rng, n):
    return ''.join(rng.choice('ACGT') for _ in range(n))


def mutated(seq, rate, rng):
    return ''.join(rng.choice('ACGT'.replace(c, '')) if rng.random() < rate else c for c in seq)


def tandem(rng, unit, copies, rate):
    """`copies` copies of a random unit of `unit` bp, each diverged from it by `rate`."""
    base = rand(rng, unit)
    return ''.join(mutated(base, rate, rng) for _ in range(copies))


def write_gfa(path, segments, walks, paths=()):
    """`walks` is [(sample, hap, contig, walk string)], `paths` [(name, P-line steps)], written in order."""
    with open(path, 'w') as f:
        f.write('H\tVN:Z:1.1\n')
        for n, s in segments.items():
            f.write('S\t%d\t%s\n' % (n, s))
        for name, steps in paths:
            f.write('P\t%s\t%s\t*\n' % (name, steps))
        for sample, hap, contig, w in walks:
            f.write('W\t%s\t%s\t%s\t0\t0\t%s\n' % (sample, hap, contig, w))


# a reference of nodes 1..10, 10 kb each, at 0, 10000, ..., 90000; haplotypes A and B go around nodes 4-6 on
# two nodes each, one of which they share, E around nodes 4-7 the other way on one of its own, C through
# them all, and D leaves the reference after node 3; minigraph's walk on node 22 does not count
SEGMENTS = {n: 'A' * 10000 for n in range(1, 11)}
SEGMENTS.update({21: 'C' * 6000, 22: 'G' * 6000, 23: 'T' * 6000, 24: 'C' * 6000, 25: 'G' * 15000})
REF_WALK = ''.join('>%d' % n for n in range(1, 11))
HAP_WALKS = [('A', '1', 'chrT', '>1>2>3>21>22>7>8>9>10'), ('B', '1', 'chrT', '>1>2>3>21>23>7>8>9>10'),
             ('C', '1', 'chrT', REF_WALK), ('D', '1', 'chrT', '>1>2>3>24'),
             ('E', '2', 'chrT', '<10<9<8<25<3<2<1'), ('_MINIGRAPH_', 's1', 'chrT', '>3>22>7')]
RUNS = [targets.Run(0, 0, 30000, 60000, 12000, 6000), targets.Run(1, 0, 30000, 60000, 12000, 6000),
        targets.Run(4, 0, 30000, 70000, 15000, 15000)]
SPANS = [(0, 0, 0, 100000), (1, 0, 0, 100000), (2, 0, 0, 100000), (3, 0, 0, 30000), (4, 0, 0, 100000)]


class TestScan(unittest.TestCase):
    def setUp(self):
        self.d = tempfile.mkdtemp()
        self.addCleanup(shutil.rmtree, self.d)

    def scan(self, walks, paths=()):
        gfa = os.path.join(self.d, 'g.gfa')
        write_gfa(gfa, SEGMENTS, walks, paths)
        return targets.scan(gfa, ['chrT'], tmp_dir=self.d)

    def check(self, s):
        self.assertEqual(s.haplotypes, ['A#1', 'B#1', 'C#1', 'D#1', 'E#2'])
        self.assertEqual((s.runs, s.spans, s.lengths), (RUNS, SPANS, {'chrT': 100000}))

    def test_scan(self):
        self.check(self.scan([('CHM13', '0', 'chrT', REF_WALK)] + HAP_WALKS))
        # walks read before the reference's are kept until it is read
        self.check(self.scan(HAP_WALKS + [('CHM13', '0', 'chrT', REF_WALK)]))
        # the reference as a P line
        self.check(self.scan(HAP_WALKS, [('CHM13#0#chrT', ','.join('%d+' % n for n in range(1, 11)))]))
        with self.assertRaisesRegex(RuntimeError, 'no walk of the reference on chrT'):
            self.scan(HAP_WALKS)
        with self.assertRaisesRegex(RuntimeError, 'no S line'):
            self.scan([('CHM13', '0', 'chrT', REF_WALK), ('A', '1', 'chrT', '>1>99>2')])

    def test_scores(self):
        spans = [x[:1] + x[2:] for x in SPANS]
        # a run over more than max_span counts for nothing
        score, _ = targets.window_scores(RUNS, spans, 100000, max_span=35000)
        self.assertEqual([round(x, 3) for x in score], [0, 0, 0, 0.25, 0.25, 0.25, 0, 0, 0, 0, 0])
        score, spanned = targets.window_scores(RUNS, spans, 100000)
        self.assertEqual([round(x, 3) for x in score], [0, 0, 0, 0.5, 0.5, 0.5, 0.25, 0, 0, 0, 0])
        self.assertEqual(spanned.tolist(), [5, 5, 5, 4, 4, 4, 4, 4, 4, 4, 0])

        def cands(**kw):
            return targets.candidates(score, spanned, 5, **kw)
        self.assertEqual(cands(min_score=0.5, min_length=0), [(30000, 60000)])
        self.assertEqual(cands(min_score=0.25, min_length=0), [(30000, 70000)])
        self.assertEqual(cands(min_score=0.5, min_length=40000), [])
        # windows that too few haplotypes span are not candidates
        self.assertEqual(cands(min_score=0.25, min_haplotypes=0.9, min_length=0), [])
        # windows apart by at most gap are one
        score[5] = 0
        self.assertEqual(cands(min_score=0.25, min_length=0, gap=0), [(30000, 50000), (60000, 70000)])
        self.assertEqual(cands(min_score=0.25, min_length=0, gap=10000), [(30000, 70000)])


class TestSequence(unittest.TestCase):
    def test_tandem_extend(self):
        rng = random.Random(3)
        seq = rand(rng, 40000) + tandem(rng, 2000, 30, 0.01) + rand(rng, 40000)
        step, windows = targets.tandem_windows(seq.encode(), 0, len(seq))
        self.assertEqual((step, len(windows)), (2000, 70))
        stretches = targets.tandem_stretches(windows, step, min_length=20000)
        self.assertEqual([(s, e) for s, e, _ in stretches], [(40000, 99000)])
        self.assertEqual(stretches[0][2], 1.0)
        self.assertEqual(targets.tandem_stretches(windows, step, min_length=60000), [])
        # windows further apart than a step can join: a candidate of many windows is sampled more sparsely
        step, windows = targets.tandem_windows(seq.encode(), 0, len(seq), max_windows=20)
        self.assertEqual(step, 7000)
        self.assertEqual([(s, e) for s, e, _ in targets.tandem_stretches(windows, step, gap=0, min_length=0)],
                         [(42000, 99000)])
        # part of the array moves out to its ends, within reach
        self.assertEqual(targets.extend(seq, 50000, 90000), (40000, 100000))
        self.assertEqual(targets.extend(seq, 50000, 90000, reach=5000), (45000, 95000))
        self.assertEqual(targets.extend(seq, 50000, 90000, reach=60000), (40000, 100000))
        # sequence that repeats nothing stays as it is
        self.assertEqual(targets.extend(seq, 0, 30000), (0, 30000))

    def test_merge(self):
        found = [(300, 400, (310, 390), 0.5), (0, 100, (10, 90), 0.9), (130, 200, (140, 190), 1.0),
                 (150, 180, (150, 180), 0.2)]
        self.assertEqual(targets.merge_stretches(found, gap=30),
                         [(0, 200, [(10, 90), (140, 190), (150, 180)], 1.0),
                          (300, 400, [(310, 390)], 0.5)])
        self.assertEqual([m[:2] for m in targets.merge_stretches(found, gap=29)], [(0, 100), (130, 200), (300, 400)])

    def test_single_copy(self):
        rng = random.Random(4)
        same = rand(rng, 20000) + tandem(rng, 2000, 30, 0) + rand(rng, 20000)
        self.assertEqual(targets.single_copy_share(same, 0, len(same), [(25000, 75000)]), 0)
        self.assertAlmostEqual(targets.single_copy_share(same, 0, len(same), [(0, len(same))]), 0.4, delta=0.01)
        diverged = rand(rng, 20000) + tandem(rng, 2000, 30, 0.01) + rand(rng, 20000)
        share = targets.single_copy_share(diverged, 0, len(diverged), [(25000, 75000)])
        self.assertGreater(share, 0.15)
        self.assertLess(share, 0.4)
        # the copies outside the interval do not count
        self.assertEqual(targets.single_copy_share(same, 30000, 31500, [(30000, 31500)]), 1)
        self.assertEqual(targets.single_copy_share(same, 0, 10, [(0, 10)]), 0)


class TestBuild(unittest.TestCase):
    def setUp(self):
        self.d = tempfile.mkdtemp()
        self.addCleanup(shutil.rmtree, self.d)
        self.rng = random.Random(5)

    def graph(self, rate, around=range(7, 13)):
        """A reference of 180 kb holding an array of 60 kb at 60-120 kb, in nodes of 10 kb, 1-18; six
        haplotypes that go around the nodes `around` on sequence of their own, and one through them."""
        ref = rand(self.rng, 60000) + tandem(self.rng, 2000, 30, rate) + rand(self.rng, 60000)
        segments = {n: ref[(n - 1) * 10000:n * 10000] for n in range(1, 19)}
        walks = [('CHM13', '0', 'chrT', ''.join('>%d' % n for n in range(1, 19))),
                 ('T', '1', 'chrT', ''.join('>%d' % n for n in range(1, 19)))]
        for h in range(6):
            segments[100 + h] = 'ACGT' * 5000
            walks.append(('H%d' % h, '1', 'chrT', ''.join('>%d' % n for n in range(1, around[0])) + '>%d' % (100 + h) +
                          ''.join('>%d' % n for n in range(around[-1] + 1, 19))))
        gfa, fa = os.path.join(self.d, 'g.gfa'), os.path.join(self.d, 'ref.fa')
        write_gfa(gfa, segments, walks)
        with open(fa, 'w') as f:
            f.write('>chrU\nACGT\n>chrT\n%s\n' % ref.lower())
        return gfa, fa

    def test_build(self):
        gfa, fa = self.graph(0.01)
        out = os.path.join(self.d, 'targets.bed')
        s = targets.build(out, gfa, [fa], ['chrT'], min_length=20000)
        self.assertEqual((s['targets'], s['bp'], s['haplotypes'], s['runs']), (1, 60000, 7, 6))
        self.assertEqual([(c['start'], c['end'], c['score'], c['spanned'], c['stretches']) for c in s['candidates']],
                         [(60000, 120000, 0.8571, 7, [[60000, 119000]])])
        t = s['by_target'][0]
        self.assertEqual((t['chrom'], t['start'], t['end'], t['id'], t['status'], t['score'], t['haplotypes'],
                          t['run_bp'], t['cores'], t['tandem']),
                         ('chrT', 60000, 120000, 'array_chrT_1', 'kept', 0.8571, 6, 120000, [[60000, 119000]], 1.0))
        self.assertGreater(t['single_copy'], 0.15)
        with open(out) as f:
            self.assertEqual(f.read(), 'chrT\t60000\t120000\tarray_chrT_1\n')
        # the command line
        from pgrealign import cli
        with mock.patch('sys.stdout'):
            cli.main(['targets', '--graph', gfa, '--reference', fa, '--contigs', 'chrT', '--min-length', '20000',
                      '--prefix', 'cen', '-o', out])
        with open(out) as f:
            self.assertEqual(f.read(), 'chrT\t60000\t120000\tcen_chrT_1\n')
        with open(out + '.manifest.json') as f:
            self.assertEqual(json.load(f)['summary']['targets'], 1)
        with self.assertRaisesRegex(ValueError, 'no sequence for chrV'):
            targets.build(out, gfa, [fa], ['chrT', 'chrV'])

    def test_filters(self):
        # copies with nothing to tell them apart
        gfa, fa = self.graph(0)
        out = os.path.join(self.d, 'targets.bed.gz')
        s = targets.build(out, gfa, [fa], ['chrT'], min_length=20000)
        self.assertEqual((s['targets'], [t['status'] for t in s['by_target']]), (0, ['low_single_copy']))
        self.assertEqual(s['by_target'][0]['single_copy'], 0)
        self.assertEqual(targets.build(out, gfa, [fa], ['chrT'], min_length=20000, min_single_copy=0)['targets'], 1)
        # an array the haplotypes go around half of scores half as much
        gfa, fa = self.graph(0.01, around=range(7, 10))
        s = targets.build(out, gfa, [fa], ['chrT'], min_length=20000, min_score=0.5)
        self.assertEqual([(t['start'], t['end'], t['score'], t['status']) for t in s['by_target']],
                         [(60000, 120000, 0.4286, 'low_score')])
        self.assertEqual(targets.build(out, gfa, [fa], ['chrT'], min_length=20000, min_score=0.4)['targets'], 1)
        # the reference's sequence must be its walk's
        with open(fa, 'a') as f:
            f.write('>chrT\nACGT\n')
        with self.assertRaisesRegex(ValueError, 'the reference sequence is 4 bp and its walk 180000'):
            targets.build(out, gfa, [fa], ['chrT'])


if __name__ == '__main__':
    unittest.main()
