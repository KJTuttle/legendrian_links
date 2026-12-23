"""The sweep of a front that builds the LCH differential (differential_sweep.py), against hand computations, stated
numbers of terms and the disks of the diagram."""
import doctest
import itertools
import random
import unittest
from collections import Counter
from unittest import mock

import pytest
import sympy

from legendrian_links import differential_sweep
from legendrian_links.data import LINKS
from legendrian_links.differential_sweep import MAX_TERMS, differential_words
from legendrian_links.utils import SweepLimitError
from test_aug_sweep import (
    FIGURE_EIGHT,
    HOPF,
    M8_21,
    POLYFILLABLE,
    SIGNS_KNOT,
    STABILIZED,
    TREFOIL,
    diagram,
    random_plat,
)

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


def described(dga):
    """What the differential of a DGA is made of: the gradings in order, and the expressions before and after setting
    the t_j."""
    return (list(dga.gradings.items()), [(g, d.expression) for g, d in dga.differentials.items()],
            [(g, d.expression) for g, d in dga.specialized_differentials.items()])


class TestAgainstDisks(unittest.TestCase):

    def compare(self, pd):
        """The DGA over Z and mod 2 and 3, and the base pointed DGA mod 2, 3 and 5 when every rotation number is 0, from
        the sweep and then from the disks of the same diagram."""
        pointed = all(knot['rot'] == 0 for knot in pd.knots)

        def build():
            output = []
            for coeff_mod in (0, 2, 3):
                pd.set_lch(coeff_mod=coeff_mod, lazy_augs=True, lazy_bilin=True)
                output.append(described(pd.lch_dga))
            return output, [pd.lch_base_pointed_dga(p) for p in (2, 3, 5)] if pointed else []

        self.assertFalse(hasattr(pd, 'disks'))
        from_sweep = build()
        self.assertFalse(hasattr(pd, 'disks'))      # the sweep does not find them
        pd.set_disks()
        self.assertEqual(from_sweep, build(), (pd.n_strands, pd.front_crossings, pd.orientation_flips))

    def test_by_hand(self):
        """Over Z with the t_j as symbols."""
        t_0, t_1 = sympy.symbols('t_0 t_1')
        x = [None, *(sympy.Symbol(f'{{{i}}}', commutative=False) for i in range(1, 8))]
        for case, expected in [
                (UNKNOT, [1 + 1 / t_0]),
                (HOPF, [0, 0, 1 + 1 / t_0 + x[1] * x[2] / t_0, 1 + 1 / t_1 + x[2] * x[1] / t_1]),
                (TREFOIL, [0, 0, 0, 1 + x[1] / t_0 + x[3] / t_0 + x[1] * x[2] * x[3] / t_0,
                           1 - x[1] - x[3] - x[3] * x[2] * x[1]]),
                (SIGNS_KNOT, [0, x[1] / t_0, -x[1], -x[2] - x[3] / t_0, 0, 1 - x[5], 1 + x[5] / t_0]),
                (STABILIZED, [1 / t_0, 0, 1, 1 + x[2]])]:
            pd = diagram(case)
            pd.set_lch(coeff_mod=0, lazy_augs=True, lazy_bilin=True)
            self.assertEqual([d.expression for d in pd.lch_dga.differentials.values()], expected, case)

    def test_order_of_terms(self):
        """The base pointed DGA of the trefoil: t_0^-1 is -2, and generator x - 1 is the chord in column x."""
        pd = diagram(TREFOIL)
        pd.set_lch(coeff_mod=3, lazy_augs=True, lazy_bilin=True)
        self.assertEqual(pd.lch_base_pointed_dga(3).differentials[3:], (
            ((1, (-2, 2)), (1, (-2, 0)), (1, (-2, 0, 1, 2)), (1, ())), ((2, (2,)), (2, (0,)), (2, (2, 1, 0)), (1, ()))))

    def test_named_links(self):
        for name, link in LINKS.items():
            if not link.get('num_strands_per_handle'):
                self.compare(diagram(name))

    def test_random_links(self):
        rng, seen = random.Random(54), Counter()
        for i in range(240):
            pd = random_plat(rng, max_strands=10, max_crossings=14)
            if i < 20:
                pd = diagram((2, [0] * (i // 2)), orientation_flips=[i % 2 == 1])
            self.compare(pd)
            seen['links'] += pd.n_components > 1
            seen['nonzero rotation number'] += any(knot['rot'] for knot in pd.knots)
            seen['all rotation numbers 0'] += not any(knot['rot'] for knot in pd.knots)
            seen[pd.n_strands] += 1
        self.assertEqual({k for k in seen if isinstance(k, int)}, {2, 4, 6, 8, 10})
        self.assertGreater(min(seen.values()), 19, seen)
        self.assertGreater(seen['links'], 80, seen)
        self.assertGreater(seen['nonzero rotation number'], 80, seen)
        self.assertGreater(seen['all rotation numbers 0'], 50, seen)

    def test_copies(self):
        for case, copies in [(TREFOIL, 2), (FIGURE_EIGHT, 2), (STABILIZED, 2), ('m10_132_nv', 2), (UNKNOT, 3),
                             (HOPF, 3), (STABILIZED, 3), (TREFOIL, 3)]:
            self.compare(diagram(case, n_copy=copies))

    @pytest.mark.slow
    def test_three_copy(self):
        self.compare(diagram('m10_132_nv', n_copy=3))


class TestSetLch(unittest.TestCase):

    def test_augmentations_and_polynomials(self):
        """The same augmentations in the same order, and the same (bi)linearized polynomials, as from the disks."""
        n_lists = 0
        for case, copies in [(TREFOIL, 1), (FIGURE_EIGHT, 1), (M8_21, 1), (POLYFILLABLE, 1), (HOPF, 1), (TREFOIL, 2)]:
            for coeff_mod, aug_method in itertools.product((2, 3), ('solver', 'sweep')):
                dgas = []
                for lazy_disks in (True, False):
                    pd = diagram(case, n_copy=copies, lazy_disks=lazy_disks)
                    pd.set_lch(coeff_mod=coeff_mod, aug_method=aug_method, lazy_augs=True, lazy_bilin=True)
                    pd.lch_dga.set_augmentations(decompress=False)
                    dgas.append(pd.lch_dga)
                lazy, eager = dgas
                self.assertEqual(lazy.n_augs, eager.n_augs)
                self.assertGreater(lazy.n_augs, 0)
                if lazy.n_augs <= 60:
                    n_lists += 1
                    for dga in dgas:
                        dga.set_augmentations()
                        dga.set_all_bilin()
                    self.assertEqual(lazy.augmentations, eager.augmentations)
                    self.assertEqual(lazy.lin_poly_list, eager.lin_poly_list)
                    self.assertEqual(lazy.bilin_polys, eager.bilin_polys)
        self.assertGreaterEqual(n_lists, 16)

    def test_every_choice_of_units(self):
        for case in (TREFOIL, FIGURE_EIGHT, HOPF, POLYFILLABLE):
            counts = []
            for lazy_disks in (True, False):
                pd = diagram(case, lazy_disks=lazy_disks)
                pd.set_lch(coeff_mod=5, t_values='all', aug_method='sweep', lazy_bilin=True)
                counts.append(pd.lch_n_augs_by_t)
            self.assertEqual(*counts)
            self.assertEqual(len(counts[0]), 4 ** pd.n_components)

    def test_uses_the_disks_when_they_are_found(self):
        with mock.patch.object(differential_sweep, 'differential_words', side_effect=AssertionError('swept')):
            lazy = diagram(TREFOIL)
            with self.assertRaisesRegex(AssertionError, 'swept'):
                lazy.set_lch()
            lazy.set_disks()
            for pd in (lazy, diagram(TREFOIL, lazy_disks=False)):
                pd.set_lch(max_terms=0)     # the limit is only for the sweep
                self.assertEqual(pd.lch_dga.n_augs, 5)
                self.assertEqual(len(pd.lch_base_pointed_dga(2, max_terms=0).differentials), 5)

    def test_one_handles_need_the_disks(self):
        pd = diagram((4, [1, 1, 1]), num_strands_per_handle=[2])
        before = set(vars(pd))
        with self.assertRaisesRegex(ValueError, r'lazy_disks=False, or call set_disks\(\) first'):
            pd.set_lch()
        self.assertEqual(set(vars(pd)), before)
        self.assertIsNone(pd.lch_dga)
        with self.assertRaisesRegex(ValueError, 'The sweep finds augmentations of links in R'):
            pd.set_lch(aug_method='sweep')
        with self.assertRaisesRegex(ValueError, 'aug_method must be'):
            pd.set_lch(aug_method='other')
        low = diagram((4, [1, 1, 1]), num_strands_per_handle=[2], handle_max_degree=0)
        with self.assertRaisesRegex(ValueError, 'handle_max_degree >= 1'):
            low.set_lch()
        pd.set_disks()
        pd.set_lch(lazy_augs=True, lazy_bilin=True)
        self.assertEqual(len(pd.lch_dga.gradings), len(pd.chords) + len(pd.handle_generators))

    def test_dgas_with_lazy_disks_are_still_refused(self):
        with self.assertRaisesRegex(ValueError, 'Cannot autocompute DGAs'):
            diagram(TREFOIL, lazy_lch=False)

    def test_limit(self):
        """Over the limit both functions raise, and the diagram keeps the DGAs it had."""
        pd = diagram((4, [1] * 14))
        options = {'coeff_mod': 3, 'lazy_augs': True, 'lazy_bilin': True}
        pd.set_lch(max_terms=1974, t_values='all', **options)
        dga, by_t = pd.lch_dga, pd.lch_dgas_by_t
        self.assertEqual(len(pd.lch_base_pointed_dga(3, max_terms=1974).differentials), 16)
        for build in (lambda: pd.set_lch(max_terms=1000, **options),
                      lambda: pd.lch_base_pointed_dga(3, max_terms=1000)):
            with self.assertRaisesRegex(SweepLimitError, 'max_terms = 1000') as caught:
                build()
            self.assertEqual((caught.exception.limit, caught.exception.crossing), ('max_terms', 12))
        self.assertIs(pd.lch_dga, dga)
        self.assertIs(pd.lch_dgas_by_t, by_t)


if __name__ == '__main__':
    unittest.main()
