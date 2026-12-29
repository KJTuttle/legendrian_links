"""Cancelling pairs of generators before counting (algebra/destabilize.py), against counts of the whole DGA and against
aug_sweep.plat_count, which needs no DGA."""
import os
import random
import tempfile
import unittest
from collections import Counter

import pytest
import sympy

from legendrian_links import PlatDiagram, aug_sweep
from legendrian_links.algebra import DGA, Differential
from legendrian_links.algebra.complexes import DEGREE_VAR as Q
from legendrian_links.algebra.destabilize import _cancel_pair, _candidates, _size_bound, _words, destabilize
from test_aug_sweep import K15N41185, M15N52940, diagram, random_plat
from test_bitsliced import G1312


def symbols(names):
    return sympy.symbols(names, commutative=False)


def make_dga(degrees, differentials, p, m=0, **kwargs):
    """A DGA from {symbol: degree} and {symbol: expression}, where the differentials that are left out are 0."""
    return DGA(gradings=degrees, differentials={g: Differential(differentials.get(g, 0), coeff_mod=p) for g in degrees},
               coeff_mod=p, grading_mod=m, lazy_augs=True, lazy_bilin=True, **kwargs)


def example_by_hand(m=0, degree_of_a=1):
    x, y, b, a, s, z, w = symbols('x y b a s z w')
    return make_dga({x: 0, y: 0, b: 0, a: degree_of_a, s: 1, z: 1, w: 2},
                    {a: 2*b + x*y + 1, s: x, z: b*x*b, w: 2*b*s + x*y*s + s - a*x}, p=5, m=m)


def plat_dga(pd, p, m=0, t_values=None, shifts=None):
    """The LCH DGA of a plat over F_p, graded mod m, without its augmentations."""
    if pd.lch_dga is None or pd.lch_dga.coeff_mod != p:
        pd.set_lch(coeff_mod=p, lazy_augs=True, lazy_bilin=True)
    return pd.lch_dga_with_shifts(shifts, t_values, m, lazy_augs=True)


def as_dict(expression):
    return dict(sympy.expand(expression).as_coefficients_dict())


class TestSmallExamples(unittest.TestCase):

    def test_one_step(self):
        """d z = 4x + 4xxy + 4xyx + 4xyxxy and d w = 0 after (a, b), in the example by hand."""
        x, y, b, a, z, w = 0, 1, 2, 3, 5, 6
        words = _cancel_pair(_words(example_by_hand()), a, b, 5)
        self.assertEqual(words[z], {(x,): 4, (x, x, y): 4, (x, y, x): 4, (x, y, x, x, y): 4})
        self.assertEqual(words[w], {})
        self.assertEqual(sorted(words), [0, 1, 4, 5, 6])

    def test_all_steps(self):
        for m, count, multiplier in [(0, 5, 1), (1, 3125, 25), (2, 25, 1)]:
            with self.subTest(m=m):
                found = destabilize(example_by_hand(m))
                self.assertEqual([str(g) for g in found.dga.gradings], ['y', 'z', 'w'])
                self.assertEqual([d.expression for d in found.dga.differentials.values()], [0, 0, 0])
                self.assertEqual({(str(a), str(b)) for a, b in found.pairs}, {('a', 'b'), ('s', 'x')})
                self.assertEqual((found.count_augmentations(), found.multiplier), (count, multiplier))
                self.assertEqual((found.dga.coeff_mod, found.dga.grading_mod), (5, m))
                self.assertTrue(found.dga.lazy_augs and found.dga.lazy_bilin)

    def test_inverse_of_the_unit(self):
        """d a = 2b + 1 gives b -> 2 = -1/2 over F_5, so that d c = by + 3y becomes 0."""
        y, b, a, c = symbols('y b a c')
        found = destabilize(make_dga({y: 0, b: 0, a: 1, c: 1}, {a: 2*b + 1, c: b*y + 3*y}, p=5))
        self.assertEqual(found.pairs, ((a, b),))
        self.assertEqual({g: d.expression for g, d in found.dga.differentials.items()}, {y: 0, c: 0})
        self.assertEqual(found.count_augmentations(), 5)

    def test_order(self):
        """d a = b + x1 y + x2 y, where x1 leads to b, so (a, b) must not be cancelled."""
        y, b, x1, x2, a = symbols('y b x1 x2 a')
        for m, count, linearized in [(1, 12, {1: 8, 3: 4}), (0, 1, {2*Q + 1/Q: 1})]:
            with self.subTest(m=m):
                dga = make_dga({y: -1, b: 0, x1: 1, x2: 1, a: 1}, {x1: b, x2: b, a: b + x1*y + x2*y}, p=2, m=m)
                found = destabilize(dga)
                self.assertNotIn((a, b), found.pairs)
                self.assertEqual(found.pairs[0], (x1, b))
                self.assertEqual(found.count_augmentations(), count)
                counts = {poly: found.multiplier * n for poly, n in found.dga.linearized_poincare_counts().items()}
                self.assertEqual(counts, linearized)

    def test_choice_of_the_pair(self):
        """The costs and the bounds in the example by hand. x occurs 5 times and s 3 times, b 4 times and a once."""
        x, b, a, s = 0, 2, 3, 4
        words = _words(example_by_hand())
        self.assertEqual(list(_candidates(words)), [(4 * (1 - 2) - 3, s, x), (3 * (3 - 2) - 1, a, b)])
        self.assertEqual(_size_bound(words, s, x), 2)               # b + 1 in d a, and nothing in d z and d w
        self.assertEqual(_size_bound(words, a, b), 1 + 2*2 + 4)     # d s, d z and 2 + 1 + 1 in d w

    def test_limit_of_the_size(self):
        """b -> xx + yy makes 8 words of bbb, more than the 4 words that are there."""
        x, y, b, a, z = symbols('x y b a z')
        dga = make_dga({x: 0, y: 0, b: 0, a: 1, z: 1}, {a: b + x*x + y*y, z: b*b*b}, p=2)
        for max_terms, pairs in [(0, ()), (7, ()), (8, ((a, b),))]:
            with self.subTest(max_terms=max_terms):
                found = destabilize(dga, max_terms=max_terms)
                self.assertEqual((found.pairs, found.count_augmentations()), (pairs, 2))

    def test_two_generators_are_left(self):
        g, h = symbols('g h')
        found = destabilize(make_dga({h: 1, g: 0}, {h: g}, p=2))
        self.assertEqual((found.pairs, found.multiplier, found.count_augmentations()), ((), 1, 1))

    def test_no_augmentations(self):
        """A generator with d g = 1 stays, and there are no augmentations."""
        g, h, x = symbols('g h x')
        found = destabilize(make_dga({x: 0, h: 1, g: 1}, {h: x, g: x + 1}, p=2))
        self.assertEqual(len(found.pairs), 1)
        self.assertEqual(found.count_augmentations(), 0)
        self.assertEqual(found.dga.linearized_poincare_counts(), {})


class TestRefused(unittest.TestCase):

    def check(self, message, dga):
        with self.assertRaisesRegex(ValueError, message):
            destabilize(dga)

    def test_settings(self):
        x, h = symbols('x h')
        for p in (0, 4):
            dga = make_dga({x: 0, h: 1}, {h: x}, p=2)
            dga.coeff_mod = p       # DGA itself refuses 4
            self.check('for a prime p', dga)
        self.check('do not commute', make_dga({x: 0, h: 1}, {h: x}, p=2, commutative=True))
        s, t = sympy.symbols('s t')
        self.check('do not commute', make_dga({s: 0, t: 1}, {t: s}, p=2))
        self.check('truncated by degree', make_dga({x: 0, h: 1}, {h: x}, p=2, homology_max_degree=3))

    def test_degrees(self):
        self.check('has degree 2, with grading_mod 0', example_by_hand(degree_of_a=2))
        pd = PlatDiagram(4, [0, 1])
        pd.set_lch(coeff_mod=2, lazy_augs=True, lazy_bilin=True)
        self.assertEqual(pd.lch_dga.grading_mod, 0)
        self.check('grading_mod > 0 divides 2r', pd.lch_dga)
        x, h = symbols('x h')
        self.check('A word of degree 0 ', make_dga({x: 0, h: 2}, {h: 1}, p=3))    # a constant has degree 0

    def test_cycle(self):
        """d^2 = 0, but y leads to y."""
        x, y = symbols('x y')
        dga = make_dga({x: 0, y: 0}, {x: x*y, y: y*y}, p=2, m=1)
        self.assertEqual(dga.check_d_squared(), [])
        self.check('lead to themselves', dga)

    def test_d_squared(self):
        g, h = symbols('g h')
        self.check(r'd\^2 is not 0 on g', make_dga({g: 2, h: 1}, {g: h, h: 1}, p=2))


class TestPlats(unittest.TestCase):

    def test_known_counts(self):
        """The counts over F_2, F_3 and F_5 at every t_j = -1 are also in test_aug_sweep.py."""
        cases = [((2, []), 1, (2, 3, 5)),
                 ((4, [1, 1, 1]), 0, (5, 10, 26)), ((4, [1, 1, 1]), 1, (20, 90, 650)),
                 ((4, [1, 2, 2, 0, 0, 1, 1]), 0, (2, 3, 5)), ((4, [1, 2, 2, 0, 0, 1, 1]), 1, (48, 567, 8125)),
                 ((4, [1, 0, 2, 1, 1]), 0, (2, 3, 5)), ((4, [1, 0, 2, 1, 1]), 1, (16, 81, 625)),
                 ((4, [0, 1]), 1, (0, 0, 0)), ((4, [0, 1]), 2, (0, 0, 0))]
        for case, m, counts in cases:
            for p, count in zip((2, 3, 5), counts, strict=True):
                with self.subTest(case=case, m=m, p=p):
                    found = destabilize(plat_dga(diagram(case), p, m))
                    self.assertEqual(found.count_augmentations(), count)
                    if case == (4, [1, 0, 2, 1, 1]) and m == 0:
                        self.assertEqual(found.multiplier, p)

    def test_units_and_shifts(self):
        pd = diagram((6, [3, 1, 2, 2, 1, 3, 3]))
        for t_values, shifts, count in [((-1, -1), None, 36), ((1, 1), None, 6), ((-1, 1), None, 0),
                                        ((-1, -1), [2, 0], 10)]:
            with self.subTest(t_values=t_values, shifts=shifts):
                self.assertEqual(destabilize(plat_dga(pd, 3, 0, t_values, shifts)).count_augmentations(), count)

    def test_large_plats(self):
        for case, count, ungraded in [(M15N52940, 32_448, 69_074_944), (K15N41185, 414_528, 424_476_672)]:
            pd = diagram(case)
            for m, expected in [(0, count), (1, ungraded)]:
                with self.subTest(case=case[0], m=m):
                    self.assertEqual(destabilize(plat_dga(pd, 2, m)).count_augmentations(), expected)

    def test_against_the_sweep(self):
        """Random plats, units and limits, until 40 that have augmentations and a cancelled pair have been compared."""
        rng, compared = random.Random(7), 0
        while compared < 40:
            n = rng.choice([4, 6, 8])
            pd = random_plat(rng, max_strands=n, max_crossings=14)
            if len(pd.front_crossings) < 4:
                continue
            p, m = rng.choice([2, 3, 5]), rng.choice([0, 1, 2])
            if m == 0 and any(knot['rot'] for knot in pd.knots):
                continue
            t_values = [rng.randrange(1, p) for _ in range(pd.n_components)]
            count = aug_sweep.plat_count(pd, p, grading_mod=m, t_values=t_values)
            if not count and rng.random() < 0.9:
                continue
            dga, pairs = plat_dga(pd, p, m, t_values), []
            for max_terms in (0, 10, None):
                found = destabilize(dga) if max_terms is None else destabilize(dga, max_terms=max_terms)
                self.assertEqual(found.count_augmentations(), count, (pd.front_crossings, p, m, t_values, max_terms))
                pairs.append(len(found.pairs))
            compared += count > 0 and min(pairs) > 0
        self.assertEqual(compared, 40)


class TestLinearizedHomology(unittest.TestCase):

    def check_same_counts(self, case, m):
        """linearized_poincare_counts with and without destabilize, for two DGAs that share nothing."""
        pd = diagram(case)
        whole, fresh = plat_dga(pd, 2, m), plat_dga(pd, 2, m)
        whole.aug_shortcut = None
        counts = fresh.linearized_poincare_counts(destabilize=True)
        self.assertEqual(counts, whole.linearized_poincare_counts())
        self.assertEqual(sum(counts.values()), fresh.destabilized().count_augmentations())
        return len(fresh.destabilized().pairs), counts

    def test_same_counts(self):
        """In the second plat every b with d a = b + v is also a letter of v, so nothing is cancelled."""
        for case, n_pairs in [((4, [1, 0, 2, 1, 1]), 3), ((6, [1, 1, 3, 3, 2, 2, 1, 3]), 0), (G1312, 2)]:
            for m in (0, 1, 2):
                with self.subTest(case=case, m=m):
                    found, counts = self.check_same_counts(case, m)
                    self.assertEqual(found, n_pairs)
                    if case == G1312 and m == 1:
                        self.assertEqual(counts, {5: 15872, 9: 5120})

    @pytest.mark.slow
    def test_same_counts_for_a_large_plat(self):
        for m in (0, 1):
            with self.subTest(m=m):
                self.assertGreater(self.check_same_counts(M15N52940, m)[0], 0)

    def check_over_f_3(self, case, m):
        """The number of augmentations over F_3 with each linearized polynomial, one augmentation at a time."""
        dga = plat_dga(diagram(case), 3, m)
        dga.aug_shortcut = None
        found = dga.destabilized()
        counts = []
        for d in (dga, found.dga):
            d.set_augmentations()
            counts.append(Counter(d.bilin_poincare_poly(e, e) for e in d.augmentations))
        whole, smaller = counts
        self.assertGreater(len(found.pairs), 0)
        self.assertEqual(whole, {poly: found.multiplier * n for poly, n in smaller.items()})
        return found.multiplier, whole

    def test_over_f_3(self):
        self.check_over_f_3((4, [1, 0, 2, 1, 1]), 2)

    def test_over_f_3_with_two_polynomials(self):
        multiplier, counts = self.check_over_f_3(G1312, 0)
        self.assertEqual((multiplier, len(counts), sum(counts.values())), (3, 2, 4347))

    def test_nothing_is_stored(self):
        """The whole DGA does not look for its augmentations, and a pickled and loaded DGA gives the same counts."""
        dga = plat_dga(diagram((4, [1, 0, 2, 1, 1])), 2)
        counts = dga.linearized_poincare_counts(destabilize=True)
        self.assertIs(dga.destabilized(), dga.destabilized())
        self.assertIsNone(dga.n_augs)
        self.assertIsNone(dga.augmentations_compressed)
        self.assertIsNone(dga.augmentations)
        with tempfile.TemporaryDirectory() as folder:
            file_name = os.path.join(folder, 'dga.pk')
            dga.pickle(file_name)
            loaded = DGA.from_pickle(file_name)
        self.assertIsNone(loaded.n_augs)
        self.assertEqual(loaded.linearized_poincare_counts(destabilize=True), counts)
        self.assertEqual(loaded.linearized_poincare_counts(), counts)

    def test_all_augmentations_are_counted(self):
        """aug_fill_na keeps only some augmentations in the list of the whole DGA, and the counts are of all."""
        pd = diagram((4, [1, 1, 1]), aug_fill_na=0)
        dga = plat_dga(pd, 2, 1)
        self.assertEqual(dga.aug_fill_na, 0)
        self.assertEqual(dga.destabilized().count_augmentations(), 20)
        self.assertEqual(sum(dga.linearized_poincare_counts(destabilize=True).values()), 20)
