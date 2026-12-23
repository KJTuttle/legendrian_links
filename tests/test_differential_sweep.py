"""The sweep of a front that builds the LCH differential (differential_sweep.py), against hand computations, stated
numbers of terms and the disks of the diagram."""
import doctest
import itertools
import unittest
from collections import Counter

from legendrian_links import differential_sweep
from legendrian_links.differential_sweep import MAX_TERMS, differential_words
from legendrian_links.utils import SweepLimitError
from test_aug_sweep import SIGNS_KNOT, STABILIZED, TREFOIL, diagram

UNKNOT = (2, [])
# The numbers of terms held for PlatDiagram(4, [1] * 20), at the start and after each crossing
TWENTY_CROSSINGS = [2, 4, 6, 10, 16, 26, 42, 68, 110, 178, 288, 466, 754, 1220, 1974, 3194, 5168, 8362, 13530, 21892,
                    35422]
# (copies, chords, terms with the constants of the right cusps, terms held at the end) for n-copies of m10_132_nv
N_COPIES = [(1, 25, 86, 95), (2, 100, 1157, 1302), (3, 225, 6198, 6882), (4, 400, 21674, 23744),
            (5, 625, 58970, 63885)]


def words(pd, max_terms=MAX_TERMS):
    """The differential of a plat as signed words, whether its disks are found or not."""
    directions = [pd.get_line_segment_by_left_xy(x=1, y=y).orientation for y in range(pd.n_strands)]
    return differential_words(pd.n_strands, pd.front_crossings, directions, max_terms)


def entries(matrix):
    """The nonzero entries of a matrix of the sweep, as {(i, j): {word: sign}}."""
    return {(i, j): {word: sign for sign, word in entry}
            for i, row in enumerate(matrix) for j, entry in enumerate(row) if entry}


def d_squared(differentials, gradings):
    """{x: d(dx)} for the letters x of chords, without the zero terms. The letters of the left cusps have degree 0 and
    differential 0. Also returns the number of products made."""
    output, n_products = {}, 0
    for x, terms in enumerate(differentials, 1):
        total = Counter()
        for sign, word in terms:
            for at, letter in enumerate(word):
                if letter > 0:
                    for inner_sign, inner in differentials[letter - 1]:
                        total[word[:at] + inner + word[at + 1:]] += sign * inner_sign
                        n_products += 1
                    sign *= (-1) ** gradings[letter - 1]    # the Leibniz sign of the letters to the right
        output[x] = {word: coefficient for word, coefficient in total.items() if coefficient}
    return output, n_products


class TestByHand(unittest.TestCase):

    def test_trefoil_matrices(self):
        """The strands point r, l, l, r, so every (s_u, s_d) is (-1, 1). z_0 is -1 and z_1 is -2."""
        matrix = differential_sweep._start(4)
        self.assertEqual(entries(matrix), {(0, 1): {(-1,): 1}, (2, 3): {(-2,): 1}})
        after = [
            {(0, 1): {(-1, 1): 1}, (0, 2): {(-1,): 1}, (1, 3): {(-2,): 1}, (2, 3): {(1, -2): -1}},
            {(0, 1): {(-1,): 1, (-1, 1, 2): 1}, (0, 2): {(-1, 1): 1}, (1, 3): {(1, -2): -1},
             (2, 3): {(-2,): 1, (2, 1, -2): 1}},
            {(0, 1): {(-1, 1): 1, (-1, 3): 1, (-1, 1, 2, 3): 1}, (0, 2): {(-1,): 1, (-1, 1, 2): 1},
             (1, 3): {(-2,): 1, (2, 1, -2): 1}, (2, 3): {(1, -2): -1, (3, -2): -1, (3, 2, 1, -2): -1}}]
        for chord, expected in enumerate(after, 1):
            self.assertEqual(differential_sweep._cross(matrix, 1, chord, -1, 1), [])
            self.assertEqual(entries(matrix), expected)

    def test_words(self):
        """In the order of the disks: by left cusp, passing before turning, the loop of a right cusp last."""
        cases = [
            (UNKNOT, [[(1, (-1,)), (1, ())]]),
            ((4, [1, 1]), [[], [], [(1, (-1,)), (1, (-1, 1, 2)), (1, ())], [(1, (-2,)), (1, (2, 1, -2)), (1, ())]]),
            (TREFOIL, [[], [], [], [(1, (-1, 3)), (1, (-1, 1)), (1, (-1, 1, 2, 3)), (1, ())],
                       [(-1, (3, -2)), (-1, (1, -2)), (-1, (3, 2, 1, -2)), (1, ())]]),
            (STABILIZED, [[(1, (-1,))], [], [(1, ())], [(1, (2, -2)), (1, ())]]),
            # D[k][k+1] is not 0 at three crossings here, and nothing may be dropped
            (SIGNS_KNOT, [[], [(1, (-1, 1))], [(-1, (1, -2))], [(-1, (-1, 3)), (-1, (2, -2))], [],
                          [(-1, (-2, 5)), (1, ())], [(1, (5, -1)), (1, ())]]),
        ]
        for case, expected in cases:
            self.assertEqual(words(diagram(case)), expected, case)

    def test_doctest(self):
        result = doctest.testmod(differential_sweep)
        self.assertEqual((result.failed, result.attempted), (0, 1))


class TestNCopies(unittest.TestCase):

    def test_numbers_of_terms(self):
        for copies, n_chords, n_terms, held in N_COPIES:
            pd = diagram('m10_132_nv', n_copy=copies)
            self.assertEqual(len(pd.chords), n_chords)
            self.assertEqual(sum(map(len, words(pd, max_terms=held))), n_terms)
            with self.assertRaises(SweepLimitError):
                words(pd, max_terms=held - 1)

    def test_d_squared(self):
        """d^2 = 0 over Z on the words, with the letters of the left cusps in place."""
        pd = diagram('m10_132_nv', n_copy=3)
        gradings = [c.top_line_segment.maslov_potential - c.bottom_line_segment.maslov_potential for c in pd.chords]
        output, n_products = d_squared(words(pd), gradings)
        self.assertFalse(any(output.values()))
        self.assertGreater(n_products, 100_000)


class TestLimit(unittest.TestCase):

    def test_every_crossing(self):
        """The limit counts the terms of the matrix and those given to the crossings so far, before they are made."""
        pd = diagram((4, [1] * 20))
        for crossing, (before, after) in enumerate(itertools.pairwise(TWENTY_CROSSINGS)):
            for max_terms in (before, after - 1):
                with self.assertRaisesRegex(SweepLimitError, f'max_terms = {max_terms}.*larger max_terms') as caught:
                    words(pd, max_terms)
                self.assertEqual((caught.exception.limit, caught.exception.crossing), ('max_terms', crossing))
                self.assertIn(f'At front crossing {crossing} (counted from 0', str(caught.exception))
        self.assertEqual(words(pd, 35422), words(pd))
        with self.assertRaises(SweepLimitError) as caught:
            words(pd, 1000)
        self.assertEqual(caught.exception.crossing, 12)

    def test_start(self):
        with self.assertRaisesRegex(SweepLimitError, 'starts with 2 terms') as caught:
            differential_words(4, [], 'rlrl', max_terms=1)
        self.assertEqual((caught.exception.limit, caught.exception.crossing), ('max_terms', None))
        self.assertEqual(len(differential_words(4, [], 'rlrl', max_terms=2)), 2)


class TestInput(unittest.TestCase):

    def test_refusals(self):
        for args, message in [
                ((3, [], 'rlr'), 'even number'), ((0, [], ''), 'even number'), ((4, [3], 'rlrl'), 'Crossing 3'),
                ((4, [-1], 'rlrl'), 'Crossing -1'), ((4, [], 'rl'), 'each of the 4 strands'),
                ((2, [], 'rx'), 'each of the 2 strands'), ((4, [], 'rrll'), 'left cusp'),
                ((4, [1], 'rlrl'), 'right cusp')]:
            with self.assertRaisesRegex(ValueError, message):
                differential_words(*args)


if __name__ == '__main__':
    unittest.main()
