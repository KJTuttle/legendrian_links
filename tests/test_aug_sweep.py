"""The sweep of a front that finds the augmentations of its LCH DGA (aug_sweep.py), against hand computations, stated
counts, the solver of the DGA and Henry-Rutherford's formula (HR = arXiv:1308.4662v2)."""
import itertools
import tracemalloc
import unittest

import numpy as np

from legendrian_links import aug_sweep
from legendrian_links.algebra.linear import Matrix
from legendrian_links.aug_sweep import FrontData, SweepLimitError

NO_LIMITS = aug_sweep._Limits(1 << 60, 1 << 60)


def plain_front(front_crossings, p, grading_mod=0, start_values=(1, 1), directions='rlrl', potentials=(0, -1, 0, -1)):
    """A front on 4 strands."""
    return FrontData(4, tuple(front_crossings), tuple(directions), tuple(potentials), tuple(start_values), p,
                     grading_mod)


def trefoil_front(p, **kwargs):
    """The right-handed trefoil with its base point on strand 0, at t = -1."""
    return plain_front([1, 1, 1], p, start_values=(-1, 1), directions='rllr', potentials=(2, 1, 1, 0), **kwargs)


def smallest_max_bytes(front, prune):
    """The smallest max_bytes with which the count finishes."""
    low, high = 0, 1 << 40
    while high - low > 1:
        middle = (low + high) // 2
        try:
            aug_sweep.count_augmentations(front, max_bytes=middle, prune=prune)
            high = middle
        except SweepLimitError:
            low = middle
    return high


def matrices_with_ways(front, layer):
    """{nonzero entries as a string such as '01 23': number of ways} for a layer over F_2."""
    pairs = aug_sweep._Entries(front).pairs
    return {' '.join(f'{i}{j}' for (i, j), x in zip(pairs, column, strict=True) if x): int(ways)
            for column, ways in zip(layer.entries.T, layer.ways, strict=True)}


class TestHandComputations(unittest.TestCase):

    def test_trefoil_layers(self):
        """Every matrix of the trefoil over F_2, with the number of ways to reach it."""
        front = trefoil_front(2)
        layers = [matrices_with_ways(front, layer) for layer in aug_sweep._sweep(front, NO_LIMITS, prune=False)]
        self.assertEqual(layers, [
            {'01 23': 1},
            {'02 13': 1, '01 02 13 23': 1},
            {'02 13': 1, '01 23': 2, '01 02 13 23': 1},
            {'02 13': 3, '01 23': 2, '01 02 13 23': 3}])
        self.assertEqual(aug_sweep.count_augmentations(front), 5)

    def test_trefoil_counts(self):
        """p^2 + 1. F_13, F_127 and F_131 are where int8 and int16 products would overflow if chosen by p alone."""
        for p in (2, 3, 5, 13, 127, 131):
            self.assertEqual(aug_sweep.count_augmentations(trefoil_front(p)), p * p + 1, p)

    def test_hopf_link_ungraded(self):
        """1 + s_0 (1 + ab) = 0 and 1 + s_1 (1 + ab) = 0, times 3^2 for the two free right cusps."""
        for start_values, expected in [((2, 2), 5), ((1, 1), 2), ((1, 2), 0), ((2, 1), 0)]:
            front = plain_front([1, 1], 3, 1, start_values, directions='rlrl')
            self.assertEqual([crossing[2:] for crossing in front.crossings], [(1, 1)] * 2)
            self.assertEqual(aug_sweep.count_augmentations(front), 9 * expected, start_values)

    def test_large_counts_are_exact(self):
        """From 63 free values on the sweep over F_2 uses Python integers. For m crossings [1, ..., 1] the end asks for
        K_m = 1, where K_m = v_m K_(m-1) + K_(m-2). When K_(m-1) = 1 one value v_m does it, and when it is 0 both do, as
        then K_(m-2) = 1. So the count is a_m = a_(m-1) + 2 (2^(m-1) - a_(m-1)) = 2^m - a_(m-1), with a_1 = 1."""
        count = {1: 1}
        for m in range(2, 90):
            count[m] = 2 ** m - count[m - 1]
        for m in (61, 63, 65, 89):     # odd m, so that the front closes up to a knot
            front = plain_front([1] * m, 2, directions='rllr', potentials=(2, 1, 1, 0))
            self.assertEqual({crossing.degree for crossing in front.crossings}, {0}, m)
            self.assertEqual(aug_sweep.count_augmentations(front), count[m], m)


class TestDropping(unittest.TestCase):

    def test_trefoil(self):
        """The dropping removes one matrix from each of the last two layers of the trefoil over F_2."""
        self.assertEqual(aug_sweep.layer_sizes(trefoil_front(2)), [1, 2, 3, 2])
        self.assertEqual(aug_sweep.layer_sizes(trefoil_front(2), prune=False), [1, 2, 3, 3])

    def test_same_counts(self):
        """Counts with and without the dropping agree for fronts [1, ..., 1] at every choice of start values."""
        n_positive = 0
        for p, m in itertools.product((2, 3, 5), (1, 2, 3, 4, 5)):
            strands = {'directions': 'rllr', 'potentials': (2, 1, 1, 0)} if m % 2 else {}
            for grading_mod, start_values in itertools.product((0, 1, 2), itertools.product(range(1, p), repeat=2)):
                front = plain_front([1] * m, p, grading_mod, start_values, **strands)
                count = aug_sweep.count_augmentations(front)
                self.assertEqual(count, aug_sweep.count_augmentations(front, prune=False), front)
                n_positive += count > 0
        self.assertGreater(n_positive, 50)

    def test_pairings_against_ranks(self):
        """Strands i < j are partners when the rank of "rows from i down, columns up to j" is one more than expected
        from the smaller blocks: r(i, j) - r(i + 1, j) - r(i, j - 1) + r(i + 1, j - 1) = 1."""
        front = trefoil_front(5)
        for layer in aug_sweep._sweep(front, NO_LIMITS, prune=False):
            found = aug_sweep._pairings(layer.entries, front)
            for column, partner in zip(layer.entries.T, found, strict=True):
                matrix = np.zeros((4, 4), dtype=int)
                matrix[np.triu_indices(4, 1)] = column

                def rank(i, j):
                    block = matrix[i:, :j + 1]
                    return Matrix(block, coeff_mod=5).rank_im() if block.size else 0
                pairs = [(i, j) for i in range(4) for j in range(i + 1, 4)
                         if rank(i, j) - rank(i + 1, j) - rank(i, j - 1) + rank(i + 1, j - 1)]
                self.assertEqual(pairs, [(i, j) for i, j in enumerate(partner) if i < j], matrix)


class TestFrontData(unittest.TestCase):

    def test_carries_directions_and_potentials(self):
        """Strands 1 ('l', potential 0) and 2 ('r', potential 1) cross, then strands 0 and 1 do."""
        front = plain_front([1, 0, 0, 1], 3, directions='rlrl', potentials=(1, 0, 3, 2))
        self.assertEqual(front.crossings, ((1, -3, 1, 1), (0, -2, 1, -1), (0, 2, 1, -1), (1, 3, 1, 1)))

    def test_refusals(self):
        good = {'n_strands': 4, 'front_crossings': (1, 1, 1), 'directions': ('r', 'l', 'l', 'r'),
                'potentials': (2, 1, 1, 0), 'start_values': (2, 1), 'p': 3, 'grading_mod': 0}
        FrontData(**good)
        cases = [
            ({'p': 1}, 'prime'), ({'p': 0}, 'prime'), ({'p': -3}, 'prime'), ({'p': 9}, 'prime'),
            ({'p': 4294967311}, 'too large'), ({'grading_mod': -2}, '>= 0'), ({'n_strands': 5}, 'even'),
            ({'n_strands': 0}, 'even'), ({'front_crossings': (1, 3)}, 'range'), ({'front_crossings': (-1,)}, 'range'),
            ({'directions': ('l', 'r')}, 'one entry per strand'), ({'potentials': (1, 0, 1)}, 'one entry per strand'),
            ({'directions': ('l', 'r', 'l', 'x')}, "'l' or 'r'"), ({'start_values': (1,)}, 'one entry per left cusp'),
            ({'start_values': (1, 3)}, 'units'), ({'directions': ('l', 'l', 'r', 'r')}, 'left cusp.*opposite'),
            ({'potentials': (0, 1, 1, 0)}, 'left cusp.*potentials'), ({'potentials': (3, 0, 1, 0)}, 'left cusp.*pot'),
            ({'front_crossings': (0,)}, 'right cusp.*potentials'),
            ({'front_crossings': (1,), 'directions': ('r', 'l', 'r', 'l')}, 'right cusp.*opposite'),
        ]
        for change, message in cases:
            with self.assertRaisesRegex(ValueError, message, msg=str(change)):
                FrontData(**{**good, **change})
        FrontData(**{**good, 'potentials': (3, 0, 1, 0), 'grading_mod': 2, 'front_crossings': ()})

    def test_entry_types(self):
        """The largest value before reducing mod p is p(p - 1)."""
        for p, dtype in [(2, np.int8), (11, np.int8), (13, np.int16), (181, np.int16), (191, np.int32),
                         (46337, np.int32), (46349, np.int64)]:
            self.assertIs(aug_sweep._entry_type(p), dtype, p)


class TestEncoding(unittest.TestCase):

    def test_codes_are_exact(self):
        """The 66 entries of 12 strands need two words over F_2. Matrices that differ in one entry have different
        codes, wherever the entry is."""
        n = 12
        front = FrontData(n, (), ('l', 'r') * 6, (1, 0) * 6, (1,) * 6, 2)
        form = aug_sweep._Entries(front)
        self.assertEqual((len(form.pairs), form.n_words), (66, 2))
        entries = np.concatenate([np.zeros((66, 1), dtype=np.int8), np.eye(66, dtype=np.int8)], axis=1)
        self.assertEqual(len(aug_sweep._merge(form.pack(entries)).starts), 67)
        self.assertEqual(len(aug_sweep._merge(form.pack(np.tile(entries, 3))).starts), 67)


class TestLimits(unittest.TestCase):

    def test_max_matrices(self):
        """The trefoil over F_3 makes 3, then at most 9 matrices. A chord whose value is 0 multiplies by 1 only."""
        front = trefoil_front(3)
        with self.assertRaisesRegex(SweepLimitError, r'crossing 0 .*max_matrices = 2\b.*larger') as caught:
            aug_sweep.count_augmentations(front, max_matrices=2, prune=False)
        self.assertEqual((caught.exception.limit, caught.exception.crossing), ('max_matrices', 0))
        self.assertEqual(aug_sweep.count_augmentations(front, max_matrices=27), 10)
        hopf = plain_front([1, 1], 3)      # degrees -1 and 1
        self.assertEqual(aug_sweep.layer_sizes(hopf, max_matrices=1, prune=False), [1, 1, 1])

    def test_max_bytes(self):
        with self.assertRaisesRegex(SweepLimitError, r'crossing 0 .*max_bytes = 100\b.*larger') as caught:
            aug_sweep.count_augmentations(trefoil_front(3), max_bytes=100, prune=False)
        self.assertEqual((caught.exception.limit, caught.exception.crossing), ('max_bytes', 0))

    def test_max_matrices_bounds_the_rulings_too(self):
        """The completable pairings are found first, from the right, at most twice as many at each crossing."""
        with self.assertRaisesRegex(SweepLimitError, r'crossing 2 .*2 pairings.*prune=False'):
            aug_sweep.count_augmentations(trefoil_front(2), max_matrices=1)

    def test_memory_estimate(self):
        """A sweep that stays below max_bytes really uses less, with int64 and with Python integers as counts."""
        for p, m in [(23, 5), (2, 65)]:
            front = plain_front([1] * m, p, directions='rllr', potentials=(2, 1, 1, 0))
            for prune in (True, False):
                needed = smallest_max_bytes(front, prune)
                tracemalloc.start()
                try:
                    aug_sweep.count_augmentations(front, prune=prune)
                    peak = tracemalloc.get_traced_memory()[1]
                finally:
                    tracemalloc.stop()
                self.assertLess(peak, needed + 2_000_000, (p, m, prune))   # 2 MB for the fixed costs
                self.assertLess(needed, 8 * peak + 2_000_000, (p, m, prune))

    def test_nothing_is_allocated_over_a_limit(self):
        """Over F_46337 the second crossing would make 46337^2 matrices."""
        tracemalloc.start()
        try:
            with self.assertRaises(SweepLimitError) as caught:
                aug_sweep.count_augmentations(trefoil_front(46337))
            self.assertLess(tracemalloc.get_traced_memory()[1], 50_000_000)
        finally:
            tracemalloc.stop()
        self.assertEqual(caught.exception.crossing, 1)


if __name__ == '__main__':
    unittest.main()
