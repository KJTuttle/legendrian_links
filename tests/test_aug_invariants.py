"""Telling knots apart by the augmentation category (aug_invariants.py), and the products on End(e) of two knots, which
tests/test_aug_category.py checks in general."""
import itertools
import unittest
from unittest import mock

import pytest

import legendrian_links as ll
from aug_category_examples import C1, C2
from legendrian_links import aug_invariants, rulings
from legendrian_links.algebra import aug_category as ac, homotopy
from legendrian_links.aug_invariants import distinguishing_value
from legendrian_links.grid_diagrams import GridDiagram
from test_aug_category import M9_45_HOMS, all_augmentations, class_representatives, knot
from test_homotopy import M9_45_2, legendrian_mirror

TREFOIL = (4, [1, 1, 1])
MIRROR = legendrian_mirror(M9_45_2)
# A grid (X, O) of the knot m(9_45) #2, for GridDiagram.from_xo. Its plat is not the diagram M9_45_2
M9_45_GRID = ([4, 1, 9, 7, 8, 6, 3, 2, 5], [9, 8, 6, 2, 5, 1, 7, 4, 3])


def plat(knot_plat, coeff_mod=2, **kwargs):
    """The PlatDiagram of (n_strands, front_crossings), with its LCH DGA but no augmentations."""
    pd = ll.PlatDiagram(*knot_plat, lazy_lch=True, **kwargs)
    pd.set_lch(coeff_mod=coeff_mod, lazy_augs=True, lazy_bilin=True)
    return pd


# The products H^i x H^j -> H^{i+j} on End(e) over F_2, e an augmentation of m(9_45) #2 or of its Legendrian mirror
# with the larger End(e), in the pairs of degrees where they differ: {(i, j): (dimensions, (span, left, right) for
# m(9_45) #2, the same for the mirror)}, with the ranks as {rank: number of elements}
MIRROR_PRODUCTS = {
    (-1, 1): ((1, 2, 2), (0, {0: 2}, {0: 4}), (1, {0: 1, 1: 1}, {0: 2, 1: 2})),
    (1, -1): ((2, 1, 2), (1, {0: 2, 1: 2}, {0: 1, 1: 1}), (0, {0: 4}, {0: 2})),
    (-1, 2): ((1, 1, 2), (1, {0: 1, 1: 1}, {0: 1, 1: 1}), (0, {0: 2}, {0: 2})),
    (2, -1): ((1, 1, 2), (0, {0: 2}, {0: 2}), (1, {0: 1, 1: 1}, {0: 1, 1: 1})),
    (1, 2): ((2, 1, 1), (0, {0: 4}, {0: 2}), (1, {0: 2, 1: 2}, {0: 1, 1: 1})),
    (2, 1): ((1, 2, 1), (1, {0: 1, 1: 1}, {0: 2, 1: 2}), (0, {0: 2}, {0: 4})),
}


def swapped(products):
    """A product_profile with (i, left) and (j, right) swapped."""
    return tuple(sorted(((j, i), ac.RankProfile((n[1], n[0], n[2]), span, right, left))
                        for (i, j), (n, span, left, right) in products))


class TestProducts(unittest.TestCase):
    """The products on End(e) for m(9_45) #2 and its Legendrian mirror. The two are not Legendrian isotopic: Dynnikov
    and Shastin, "Distinguishing Legendrian knots with trivial orientation-preserving symmetry group",
    arXiv:1810.06460v4, Proposition 7.4 (ii), where the knot is called 9_45^(2-) (their figure shows the front of this
    knot; 9_45^(2-) itself is its reflection, Legendrian for the mirrored contact structure). Civan, Etnyre, Koprowski,
    Sabloff and Walker (arXiv:0901.0490v1, Remark 4.3) name the mirror of the 9_45 in Melvin and Shrestha's table among
    the small knots that have augmentations with noncommutative linearized cohomology rings."""

    def test_products(self):
        """Each knot has two classes with the larger End(e), with the same products. Between the knots the products
        differ exactly as in MIRROR_PRODUCTS."""
        end, profiles = M9_45_HOMS['E'], []
        for plat_ in (M9_45_2, MIRROR):
            base, augs, _ = class_representatives(plat_, 2)
            augs = [e for e in augs if ac.cohomology_dimensions(base, e, e) == end]
            self.assertEqual(len(augs), 2)
            first, second = ({(i, j): ac.composition(base, e, e, e, i, j).rank_profile() for i in end for j in end}
                             for e in augs)
            self.assertEqual(first, second)
            self.assertEqual(ac.product_profile(base, augs[0]),
                             tuple(sorted((pair, r) for pair, r in first.items() if r.span)))
            profiles.append(first)
        self.assertEqual({pair for pair in profiles[0] if profiles[0][pair] != profiles[1][pair]}, set(MIRROR_PRODUCTS))
        for pair, (dimensions, *expected) in MIRROR_PRODUCTS.items():
            for profile, (span, left, right) in zip(profiles, expected, strict=True):
                ranks = tuple(left.items()), tuple(right.items())
                self.assertEqual(profile[pair], ac.RankProfile(dimensions, span, *ranks), pair)

    def test_mirror(self):
        """Over F_2 the products of the Legendrian mirror are those of the knot with (i, left) and (j, right)
        swapped."""
        knot_products, mirror_products = (
            sorted(ac.product_profile(base, e) for e in augs)
            for base, augs, _ in (class_representatives(plat_, 2) for plat_ in (M9_45_2, MIRROR)))
        self.assertEqual(sorted(map(swapped, knot_products)), mirror_products)
        self.assertNotEqual(knot_products, mirror_products)


class TestCompareClasses(unittest.TestCase):

    def test_products(self):
        """Two made-up DGAs, not DGAs of knots, with the same dimensions and different products: generators 0, 1, 2 of
        degrees 1, 2, 4 and d(2) = the word (0, 1) or (1, 0). Each has one augmentation, 0 on every generator."""
        classes, products = [], []
        for word in ((0, 1), (1, 0)):
            base = ac.BasePointedDGA((1, 2, 4), ((), (), ((1, word),)), 2)
            (e,) = augs = all_augmentations(base)
            self.assertEqual(ac.cohomology_dimensions(base, e, e), {0: 1, 1: 1, 2: 1, 3: 1, 5: 1})
            classes.append((base, augs))
            products.append({(i, j): ac.composition(base, e, e, e, i, j).rank_profile()
                             for i, j in itertools.product((0, 1, 2, 3, 5), repeat=2)})
        zero = ac.RankProfile((1, 1, 1), 0, ((0, 2),), ((0, 2),))
        nonzero = ac.RankProfile((1, 1, 1), 1, ((0, 1), (1, 1)), ((0, 1), (1, 1)))
        self.assertEqual({pair: (r, products[1][pair]) for pair, r in products[0].items() if r != products[1][pair]},
                         {(2, 3): (zero, nonzero), (3, 2): (nonzero, zero)})
        difference = aug_invariants._compare_classes(*classes)
        self.assertEqual((difference.kind, set(difference.counts)), ('products', {1, 0}))
        self.assertIn(difference.value, [ac.product_profile(base, *augs) for base, augs in classes])
        self.assertIsNone(aug_invariants._compare_classes(classes[0], classes[0]))


class TestDistinguishingValue(unittest.TestCase):

    def check(self, plat_1, plat_2, p, grading_mod, kind, counts=None):
        """distinguishing_value finds a difference of this kind (None for no difference), with these two counts in one
        order or the other, and the counts swap with the knots."""
        pd_1, pd_2 = plat(plat_1, p), plat(plat_2, p)
        result = distinguishing_value(pd_1, pd_2, grading_mod)
        self.assertEqual(result and result.kind, kind)
        if result is not None:
            self.assertNotEqual(*result.counts)
            swapped = distinguishing_value(pd_2, pd_1, grading_mod)
            self.assertEqual(swapped, result._replace(counts=result.counts[::-1]))
        if counts is not None:
            self.assertEqual(set(result.counts), counts)

    def test_dimensions(self):
        for p, counts in ((2, {2, 0}), (3, {3, 0})):
            self.check(C1, C2, p, 0, 'dimensions')
            self.check(M9_45_2, MIRROR, p, 0, 'dimensions', counts)

    def test_dimension_value(self):
        """The profile of the two classes of m(9_45) #2 with the larger End(e), or of those of its mirror, is that of no
        class of the other knot."""
        kind, value, counts = distinguishing_value(plat(M9_45_2), plat(MIRROR))
        self.assertEqual((kind, set(counts)), ('dimensions', {2, 0}))
        self.assertEqual(value.end, tuple(M9_45_HOMS['E'].items()))

    def test_mirror_mod_2(self):
        self.check(M9_45_2, MIRROR, 2, 2, None)

    def test_same_knot(self):
        """The trefoil with itself in each grading, and m(9_45) #2 with the opposite orientation."""
        for p, grading_mod in ((2, 0), (2, 1), (2, 2), (3, 0), (3, 2)):
            self.check(TREFOIL, TREFOIL, p, grading_mod, None)
        self.assertIsNone(distinguishing_value(plat(M9_45_2), plat(M9_45_2, orientation_flips=[True])))

    def test_grid_cyclic_permutations(self):
        """A grid of m(9_45) #2, and cyclic permutations of its columns, its rows and both, which are Legendrian
        isotopies (Ozsvath-Szabo-Thurston, arXiv:math/0611841). The numbers of augmentations differ."""
        pd, n, n_augs = plat(M9_45_2), len(M9_45_GRID[0]), []
        for columns, rows in ((0, 0), (2, 0), (0, 3), (1, 1), (3, 2)):
            grid = ([(v - 1 + rows) % n + 1 for v in letters[columns:] + letters[:columns]] for letters in M9_45_GRID)
            n_strands, crossings, _ = GridDiagram.from_xo(*grid).to_plat()
            permuted = plat((n_strands, crossings))
            self.assertIsNone(distinguishing_value(pd, permuted), (columns, rows))
            n_augs.append(permuted.lch_dga_with_shifts().n_augs)
        self.assertEqual(n_augs, [20, 40, 160, 160, 80])

    def test_classes(self):
        """On m(9_45) #2 the homotopy classes are the isomorphism classes, Z-graded and mod 2."""
        for p, grading_mod in ((2, 0), (2, 2), (3, 0)):
            base, dga, augs = knot(M9_45_2, p, grading_mod)
            self.assertEqual(ac.isomorphism_classes(base, augs), homotopy.homotopy_classes(dga, dga.augmentations))

    def test_grading_mod_1(self):
        """With grading_mod 1 the classes come from isomorphism_classes, not homotopy_classes."""
        with pytest.MonkeyPatch.context() as patch:
            patch.setattr(homotopy, 'homotopy_classes', None)
            self.check(TREFOIL, TREFOIL, 2, 1, None)

    def test_augmentations_by_unit(self):
        """One DGA for each unit, with its augmentations in the order of dga.augmentations."""
        pd = plat(TREFOIL, 5)
        base = pd.lch_base_pointed_dga(5)
        by_unit = list(aug_invariants.augmentations_by_unit(pd, base, 'test'))
        self.assertEqual([next(iter(dga.coefficient_subs.values())) for dga, _ in by_unit], [-2, -1, 1, 2])
        self.assertEqual([len(augs) for _, augs in by_unit], [0, by_unit[1][0].n_augs, 0, 0])
        for dga, augs in by_unit:
            self.assertEqual([list(e.values) for e in augs], [dga.augmentation_values(e) for e in dga.augmentations])


class TestRefusals(unittest.TestCase):

    def refused(self, message, pd_1, pd_2, grading_mod=0):
        """Refused with this message, whichever of the two knots comes first."""
        for pair in ((pd_1, pd_2), (pd_2, pd_1)):
            with self.assertRaisesRegex(ValueError, message):
                distinguishing_value(*pair, grading_mod)

    def test_refusals(self):
        trefoil = plat(TREFOIL)
        self.refused('2 components.*aug_category', trefoil, plat((4, [1, 1])))
        self.refused('without 1-handles', trefoil, plat((2, [0]), num_strands_per_handle=[2]))
        self.refused('call set_lch', trefoil, ll.PlatDiagram(*TREFOIL, lazy_lch=True))
        self.refused('call set_lch.*prime', trefoil, plat(TREFOIL, 0))
        self.refused('F_[23] and F_[23].*same coeff_mod', trefoil, plat(TREFOIL, 3))
        rotating = plat((4, [0, 1, 2]))     # rot -2
        for grading_mod in (0, 3):
            self.refused('must be 0 mod grading_mod', trefoil, rotating, grading_mod)
        self.refused('odd.*needs coeff_mod 2', plat(TREFOIL, 3), plat(TREFOIL, 3), 1)

    def test_incomplete_augmentations(self):
        """The message names the function that was called."""
        partial = plat(TREFOIL, 3, aug_fill_na=0)
        text = ' needs all the augmentations: build the diagram without aug_fill_na, which keeps only some of them'
        self.refused(f'^distinguishing_value{text}$', plat(TREFOIL, 3), partial)
        with self.assertRaisesRegex(ValueError, f'^nrss_check_link{text}$'):
            rulings.nrss_check_link(partial)

    def test_too_many_elements(self):
        with pytest.MonkeyPatch.context() as patch:
            patch.setattr(ac, 'MAX_ENUMERATION', 3)
            with self.assertRaises(ac.TooManyElements):
                distinguishing_value(plat(TREFOIL), plat(TREFOIL))

    def test_max_classes(self):
        """The trefoil and m(9_45) #2 have 5 classes each, and Chekanov's two knots 1 and 3. A knot over the limit is
        refused in either place, before a dimension is computed. At the limit the answer is the one without it."""
        with mock.patch.object(ac, 'hom_dimension_table') as never:
            for first, second, limit, n_classes in ((TREFOIL, TREFOIL, 4, 5), (C1, C2, 2, 3), (C2, C1, 2, 3),
                                                    (M9_45_2, MIRROR, 0, 5)):
                with self.subTest(first=first, second=second), \
                        self.assertRaisesRegex(ac.TooManyElements, f'{n_classes} isomorphism.*max_classes = {limit}$'):
                    distinguishing_value(plat(first), plat(second), max_classes=limit)
            never.assert_not_called()
        for first, second, limit in ((TREFOIL, TREFOIL, 5), (C1, C2, 3), (M9_45_2, MIRROR, 5)):
            pair = plat(first), plat(second)
            self.assertEqual(distinguishing_value(*pair, max_classes=limit), distinguishing_value(*pair))


if __name__ == '__main__':
    unittest.main()
