"""rulings.nrss_check_link: the homotopy cardinality of the augmentation category of a link, against the number of
augmentations and the ruling polynomial (Ng-Rutherford-Shende-Sivek, NRSS, arXiv:1511.06724v1, Theorem 1 and Corollary
2)."""
import itertools
import unittest
from collections import Counter
from unittest import mock

import pytest
import sympy

import legendrian_links as ll
from legendrian_links import atlas, aug_choice, rulings
from legendrian_links.algebra import aug_category as ac
from test_aug_category import ISOMORPHISM_LINKS, SMALL_KNOTS, SMALL_LINKS, link_augmentations
from test_homotopy import M9_45_2

LINKS = ISOMORPHISM_LINKS | {'unlink': SMALL_LINKS['unlink']}

# (link, maslov_shifts, q, value, #Aug, {size: number of isomorphism classes}, {|Aut e|: number of classes})
VALUES = [
    ('hopf', None, 2, '3', 3, {1: 3}, {1: 3}),
    ('hopf', None, 3, '7/4', 7, {1: 1, 2: 3}, {4: 1, 2: 3}),
    ('hopf', None, 5, '21/16', 21, {1: 1, 4: 5}, {16: 1, 4: 5}),
    ('hopf', [2, 0], 3, '3/4', 1, {1: 1}, {4: 1}),
    ('unlink', None, 2, '1', 1, {1: 1}, {1: 1}),
    ('unlink', None, 3, '1/4', 1, {1: 1}, {4: 1}),
    ('unlink', None, 5, '1/16', 1, {1: 1}, {16: 1}),
    ('chain', None, 2, '6', 3, {1: 3}, {1: 3}),
    ('chain', None, 3, '21/8', 7, {1: 1, 2: 3}, {8: 1, 4: 3}),
    ('L2a1_1', None, 3, '7/4', 21, {3: 1, 6: 3}, {4: 1, 2: 3}),
    ('hopf, no flip', None, 2, '1/2', 1, {1: 1}, {2: 1}),
    ('hopf, no flip', None, 3, '1/12', 1, {1: 1}, {12: 1}),
    ('hopf, no flip', [1, 0], 2, '3', 3, {1: 3}, {1: 3}),
    ('L4a1_1', None, 2, '11', 22, {2: 11}, {1: 11}),
    ('L4a1_1', None, 3, '61/4', 183, {3: 1, 6: 30}, {4: 1, 2: 30}),
    ('L4a1_1', [2, 0], 3, '9/4', 1, {1: 1}, {4: 1}),
    ('L4a1_1', [1, 0], 2, '1/4', 1, {1: 1}, {4: 1}),
    ('m(L4a1)_1', None, 3, '1', 36, {18: 2}, {2: 2}),
    ('L6a1_2', None, 3, '49/4', 441, {9: 1, 18: 24}, {4: 1, 2: 24}),
]


def plat(n_strands, front_crossings, coeff_mod, **kwargs):
    """A PlatDiagram with its LCH DGA over F_coeff_mod, but no augmentations."""
    pd = ll.PlatDiagram(n_strands=n_strands, front_crossings=front_crossings, lazy_lch=True, **kwargs)
    pd.set_lch(coeff_mod=coeff_mod, lazy_augs=True, lazy_bilin=True)
    return pd


class TestNRSSLinks(unittest.TestCase):

    def test_values(self):
        for name, shifts, q, value, n_augs, sizes, automorphisms in VALUES:
            label = (name, shifts, q)
            n_strands, crossings, flips = LINKS[name]
            pd = plat(n_strands, crossings, q, orientation_flips=flips)
            check = rulings.nrss_check_link(pd, shifts)
            self.assertEqual(check.cardinality.value, sympy.Rational(value), label)
            self.assertTrue(check.agrees(), (label, check))
            base, augs = link_augmentations(pd, q, maslov_shifts=shifts)
            classes = ac.isomorphism_classes(base, augs)
            self.assertEqual(len(augs), n_augs, label)
            self.assertEqual(Counter(len(c) for c in classes), sizes, label)
            self.assertEqual(Counter(ac.automorphism_count(base, augs[c[0]]) for c in classes), automorphisms, label)

    def test_class_sizes(self):
        """aug_category.isomorphism_class_size (NRSS Corollary 11) is the size of the class of every augmentation."""
        for name, shifts, q, *_ in VALUES:
            n_strands, crossings, flips = LINKS[name]
            base, augs = link_augmentations(plat(n_strands, crossings, q, orientation_flips=flips), q,
                                            maslov_shifts=shifts)
            for members in ac.isomorphism_classes(base, augs):
                self.assertEqual({ac.isomorphism_class_size(base, augs[i]) for i in members}, {len(members)},
                                 (name, shifts, q))

    def test_class_sizes_with_coboundaries(self):
        """The same on a knot and a link with coboundaries of degree 0, which those of VALUES do not have."""
        shifted = atlas.plat('m(L5a1)_1')
        shifted.set_lch(coeff_mod=2, lazy_augs=True, lazy_bilin=True)
        for pd, q, shifts in ((plat(*M9_45_2, 2), 2, None), (plat(*M9_45_2, 3), 3, None), (shifted, 2, [2, 0])):
            base, augs = link_augmentations(pd, q, maslov_shifts=shifts)
            self.assertTrue(any(ac.cohomology(base, ac.m1_columns(base, e, e), 0).coboundaries for e in augs))
            for members in ac.isomorphism_classes(base, augs):
                self.assertEqual({ac.isomorphism_class_size(base, augs[i]) for i in members}, {len(members)}, q)

    def test_class_size_refusals(self):
        """Corollary 11 is for Z gradings; a count of automorphisms that does not divide the numerator raises."""
        trefoil = plat(4, [1, 1, 1], 3)
        base, augs = link_augmentations(trefoil, 3, grading_mod=2)
        with self.assertRaisesRegex(ValueError, 'grading_mod 0.*use isomorphism_classes'):
            ac.isomorphism_class_size(base, augs[0])
        base, augs = link_augmentations(trefoil, 3)
        with pytest.MonkeyPatch.context() as patch:
            patch.setattr(ac, 'automorphism_count', lambda dga, e: 5)
            with self.assertRaisesRegex(ArithmeticError, 'not an integer'):
                ac.isomorphism_class_size(base, augs[0])

    def test_knots(self):
        """For a knot, with any shift, the sides are those of nrss_check."""
        for name, q in itertools.product(('unknot', 'trefoil', 'm8_21'), (2, 3)):
            pd = ll.PlatDiagram(*SMALL_KNOTS[name], lazy_lch=True)
            pd.set_lch(coeff_mod=q, lazy_bilin=True)
            expected = rulings.nrss_check(pd)
            for shifts in (None, [3]):
                check = rulings.nrss_check_link(pd, shifts)
                self.assertTrue(check.agrees(), (name, q))
                self.assertEqual(check.cardinality.value, expected.cardinality.value, (name, q))
                for side in ('from_count', 'from_rulings'):
                    self.assertEqual(sympy.simplify(getattr(check, side) - getattr(expected, side)), 0, (name, q))

    def test_exact(self):
        """L7a4_1 over F_3 has a chord of negative odd degree, where (-1) ** n would be a float: every side is an exact
        number."""
        pd = atlas.plat('L7a4_1')
        pd.set_lch(coeff_mod=3, lazy_augs=True, lazy_bilin=True)
        check = rulings.nrss_check_link(pd)
        for side in (check.cardinality.value, check.from_count, check.from_rulings):
            self.assertFalse(side.atoms(sympy.Float), check)
        self.assertTrue(check.agrees(), check)
        gradings = (-3, -2, -1, 0, 1, 2)
        self.assertEqual(rulings.shifted_euler_characteristic(gradings), 1 - 1 + 1 + 1 - 1 + 1)
        self.assertIs(type(rulings.shifted_euler_characteristic(gradings)), int)

    def test_refusals(self):
        with self.assertRaisesRegex(ValueError, '1-handles'):
            rulings.nrss_check_link(plat(2, [], 2, num_strands_per_handle=[2]))
        rotating = atlas.plat('m(L4a1)_2')
        rotating.set_lch(coeff_mod=3, lazy_augs=True, lazy_bilin=True)
        with self.assertRaisesRegex(ValueError, r'rotation number.*\[-1, 1\]'):
            rulings.nrss_check_link(rotating)
        with self.assertRaisesRegex(ValueError, 'aug_fill_na'):
            rulings.nrss_check_link(plat(4, [1, 1], 3, orientation_flips=[True, False], aug_fill_na=0))
        with self.assertRaisesRegex(ValueError, 'set_lch'):
            rulings.nrss_check_link(ll.PlatDiagram(n_strands=4, front_crossings=[1, 1], lazy_lch=True))
        hopf = plat(4, [1, 1], 3)
        with self.assertRaisesRegex(ValueError, 'must be even'):
            rulings.nrss_check_link(hopf, [1, 0])
        with self.assertRaisesRegex(ValueError, 'one entry per component'):
            rulings.nrss_check_link(hopf, [2])
        with self.assertRaisesRegex(ValueError, 'nrss_check_link'):
            rulings.nrss_check(hopf)


class TestAtlas(unittest.TestCase):
    """The two-component atlas links with rotation numbers 0, over F_2 and F_3, with and without a shift. The size of a
    case is its number of chords of degree 0: q^size values to try at each choice of units."""

    # {(q, maslov_shifts[0]): the largest size taken}; q^size is at most 2048, and 3^10 = 59049 over F_3 with no shift
    SIZES = {(2, 0): 10, (2, 1): 10, (3, 0): 10, (3, 2): 6}

    def check(self, names, fields=(2, 3)):
        """The three sides agree on every case that is not too large. Returns the number of cases for each of SIZES."""
        n_cases = Counter()
        for name, q in itertools.product(names, fields):
            if any(atlas.ATLAS_LINKS[name]['rot']):
                continue
            pd = atlas.plat(name)
            pd.set_lch(coeff_mod=q, lazy_augs=True, lazy_bilin=True)
            for shift in (s for p, s in self.SIZES if p == q):
                if rulings.crossing_degrees(pd, [shift, 0]).count(0) <= self.SIZES[q, shift]:
                    # At this limit the solver always searches. Otherwise it takes the count 0 from the rulings when
                    # there are none, and the check compares the rulings with themselves
                    with mock.patch.object(aug_choice, 'MAX_PAIRINGS', 0):
                        check = rulings.nrss_check_link(pd, [shift, 0])
                    self.assertTrue(check.agrees(), (name, q, shift, check))
                    n_cases[q, shift] += 1
        return n_cases

    def test_few(self):
        n_cases = self.check(['L2a1_1', 'L4a1_1', 'm(L4a1)_1', 'L6a1_2', 'L7a4_1'])
        self.assertEqual(set(n_cases), set(self.SIZES))

    @pytest.mark.slow
    def test_all_over_f2(self):
        self.assertEqual(self.check(atlas.ATLAS_LINKS, [2]), {(2, 0): 33, (2, 1): 71})

    @pytest.mark.slow
    def test_all_over_f3(self):
        self.assertEqual(self.check(atlas.ATLAS_LINKS, [3]), {(3, 0): 33, (3, 2): 59})


if __name__ == '__main__':
    unittest.main()
