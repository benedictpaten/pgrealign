import random
import unittest
from unittest import mock

from pgrealign import induce


def random_rows(rng):
    """An MSA of a few rows over a small alphabet, with gaps, gap runs, empty rows and repeated rows."""
    width = rng.choice([1, 2, 5, 17, 60])
    alpha = rng.choice(['A', 'AC', 'ACGT', 'ACGTacgtNRY'])
    ref = [rng.choice(alpha) for _ in range(width)]
    rows = {}
    for r in range(rng.choice([1, 2, 3, 8, 20])):
        row = [rng.choice(alpha) if rng.random() < 0.1 else b for b in ref]
        row = ['-' if rng.random() < rng.choice([0, 0.1, 0.5]) else b for b in row]
        if rng.random() < 0.1:
            row = ['-'] * width
        rows['m%d' % rng.randrange(1000)] = ''.join(row)
    if rng.random() < 0.2:
        rows['dup'] = rows[rng.choice(sorted(rows))]
    return rows


def reference(rows, max_node=induce.MAX_NODE):
    """The graph from the step-by-step functions that induce's arrays compute."""
    return induce.normalize(induce.columns(rows, sorted(rows)), max_node)


class TestInduce(unittest.TestCase):
    def test_induce(self):
        rows = {'a': 'ACG-T', 'b': 'ACGGT', 'c': 'A-G-T', 'd': '-----', 'f': '--G--'}
        g = induce.induce(rows)
        for n, r in rows.items():
            self.assertEqual(''.join(g.seq[x] for x in g.walks[n]), r.replace('-', ''))
        self.assertEqual(g.walks['d'], [])
        # ids increase along every edge
        self.assertTrue(all(a < b for a, b in g.edges))
        # A then C|- then G: the unchopped graph has A, C, G, G(insert), T -> 5 nodes
        self.assertEqual(len(g.seq), 5)

    def test_chop(self):
        rows = {'a': 'A' * 2500, 'b': 'A' * 2500}
        g = induce.induce(rows, max_node=1024)
        self.assertEqual([len(g.seq[x]) for x in g.walks['a']], [1024, 1024, 452])

    def test_arrays_match_columns_and_unchop(self):
        # unchopped_columns, in blocks of every size down to one cell, gives what columns, unchop and
        # topological give, node for node
        for seed in range(400):
            rng = random.Random(seed)
            rows = random_rows(rng)
            max_node = rng.choice([1, 3, 1024])
            with mock.patch.object(induce, 'BLOCK_CELLS', rng.choice([1, 7, 1 << 22])):
                self.assertIsNotNone(induce.unchopped_columns(rows, sorted(rows)))
                g = induce.induce(rows, max_node=max_node)
            want = reference(rows, max_node)
            self.assertEqual((g.seq, g.edges, g.walks), (want.seq, want.edges, want.walks), seed)
            self.assertEqual((list(g.seq), list(g.walks)), (list(want.seq), list(want.walks)), seed)

    def test_rows_read_by_columns(self):
        # rows of different lengths, or with other than ASCII, are left to columns, which reads them its own
        # way: by the first row's length
        for rows in ({'a': 'ACGT', 'b': 'ACG'}, {'a': 'ACG', 'b': 'ACGT'}, {'a': 'AĆG', 'b': 'ACG'}, {},
                     {'a': '', 'b': ''}):
            self.assertIsNone(induce.unchopped_columns(rows, sorted(rows)))
        with self.assertRaises(IndexError):
            induce.induce({'a': 'ACGT', 'b': 'ACG'})
        with self.assertRaisesRegex(ValueError, 'walk of b does not spell its row'):
            induce.induce({'a': 'ACG', 'b': 'ACGT'})
        self.assertEqual(induce.induce({'a': 'AĆG', 'b': 'ACG'}).walks, {'a': [1, 2, 4], 'b': [1, 3, 4]})


if __name__ == '__main__':
    unittest.main()
