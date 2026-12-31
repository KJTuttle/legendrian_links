"""The linearized polynomials of a two-component link at every shift of a Maslov potential (link_polynomials.py)."""
import doctest
import unittest

from legendrian_links import PlatDiagram, link_polynomials
from legendrian_links.algebra.homotopy import homology_dimensions
from legendrian_links.atlas import grid as atlas_grid, lin_polys_by_mixed_shift, plat as atlas_plat
from legendrian_links.grid_diagrams import GridDiagram
from legendrian_links.link_polynomials import (
    FarTriple,
    matching_shifts,
    mixed_shift_polynomials,
    numbered_plat,
    polynomials_at,
)
from legendrian_links.utils import SweepLimitError

HOPF = (4, [1, 1])
HOPF_ON_SIX_STRANDS = (6, [1, 0, 3, 2, 3, 2, 1])


def plat(n_strands, crossings, flips=None):
    return PlatDiagram(n_strands, crossings, orientation_flips=flips, lazy_disks=True)


def laurent(**terms):
    """A Laurent polynomial from its coefficients: _2 is the power 2 and m2 the power -2."""
    return tuple(sorted((int(name.replace('m', '-').replace('_', '')), n) for name, n in terms.items()))


def as_polynomials(strings):
    return {tuple(sorted(homology_dimensions(string).items())) for string in strings}


class TestDoctests(unittest.TestCase):
    def test_doctests(self):
        result = doctest.testmod(link_polynomials)
        self.assertGreater(result.attempted, 0)
        self.assertEqual(result.failed, 0)


class TestPolynomials(unittest.TestCase):
    def test_hopf_link_by_hand(self):
        """The DGA is that of test_hand_computations.py: mixed chords of degrees 1 and -1, and two pure ones of degree
        1. Only the first chord can have degree 0, at the shift -1."""
        hopf = mixed_shift_polynomials(plat(*HOPF))
        self.assertEqual(hopf.zero_shifts, (-1,))
        self.assertEqual(hopf.far, {FarTriple(laurent(_1=2), laurent(_1=1), laurent(m1=1))})
        self.assertEqual(polynomials_at(hopf, 0), {laurent(_1=3, m1=1)})
        self.assertEqual(polynomials_at(hopf, 1), {laurent(_2=1, _1=2, m2=1)})
        self.assertEqual(polynomials_at(hopf, -1), {laurent(_1=1, _0=1), laurent(_1=2, _0=2)})

    def test_hopf_link_on_six_strands(self):
        other = mixed_shift_polynomials(plat(*HOPF_ON_SIX_STRANDS))
        for shift in (-1, 1):
            self.assertEqual(polynomials_at(other, shift), {laurent(_1=3, m1=1)})
        self.assertEqual(polynomials_at(other, 0), {laurent(_1=1, _0=1), laurent(_1=2, _0=2)})

    def test_second_method_at_every_shift(self):
        """lin_polys_by_mixed_shift builds a DGA for each shift, here also for the shifts that T describes."""
        shifts = range(-8, 9)
        for name, pd in (('Hopf', plat(*HOPF)), ('(2, 4) torus', plat(4, [1, 1, 1, 1])),
                         *((name, atlas_plat(name, lazy_disks=True)) for name in ('L2a1_1', 'L4a1_1', 'L6a1_2'))):
            with self.subTest(name):
                link = mixed_shift_polynomials(pd)
                pd.set_lch(lazy_augs=True, lazy_bilin=True)
                for shift, (_, strings) in lin_polys_by_mixed_shift(pd, 1, shifts).items():
                    self.assertEqual(polynomials_at(link, shift), as_polynomials(strings), shift)

    def test_the_shift_raises_component_1_of_a_grid(self):
        """The plat of this grid numbers the components the other way round."""
        grid = atlas_grid('m(L9n17)_1')
        n_strands, crossings, components = numbered_plat(grid)
        self.assertEqual(components, (1, 0))
        pd = plat(n_strands, list(crossings))
        pd.set_lch(lazy_augs=True, lazy_bilin=True)
        link = mixed_shift_polynomials(grid)
        for shift, (_, strings) in lin_polys_by_mixed_shift(pd, 0, range(-4, 5)).items():
            self.assertEqual(polynomials_at(link, shift), as_polynomials(strings), shift)

    def test_far_triples_can_be_empty(self):
        link = mixed_shift_polynomials(atlas_grid('m(L7a2)_3'))
        self.assertEqual(link.far, frozenset())
        self.assertEqual([p for p in link.at_zero_shifts.values() if p], [{laurent(_2=1, _1=1, _0=1, m2=1)}])

    def test_the_given_plat_stays_as_it_is(self):
        """Its DGA over F_3 and its aug_fill_na are not used, and its flips are part of its potentials."""
        pd = PlatDiagram(4, [1, 1, 1, 1], orientation_flips=[False, True], aug_fill_na=0)
        pd.set_lch(coeff_mod=3)
        dga, crossings = pd.lch_dga, list(pd.front_crossings)
        link = mixed_shift_polynomials(pd)
        self.assertIs(pd.lch_dga, dga)
        self.assertEqual((pd.front_crossings, pd.aug_fill_na, pd.lch_dga.coeff_mod), (crossings, 0, 3))
        fresh = plat(4, [1, 1, 1, 1], [False, True])
        self.assertEqual(link, mixed_shift_polynomials(fresh))


class TestLimits(unittest.TestCase):
    def test_number_of_augmentations(self):
        self.assertEqual(mixed_shift_polynomials(plat(4, [1] * 12)).zero_shifts, (-1,))    # 2,731 at the shift -1
        with self.assertRaisesRegex(SweepLimitError, '10923 augmentations at the shift -1') as caught:
            mixed_shift_polynomials(plat(4, [1] * 14))
        error = caught.exception
        self.assertEqual((error.limit, error.numbers, error.shift), ('max_augmentations', (10_923, 10_000), -1))
        mixed_shift_polynomials(plat(*HOPF), max_augmentations=3)    # as many as there are
        with self.assertRaises(SweepLimitError):
            mixed_shift_polynomials(plat(*HOPF), max_augmentations=2)

    def test_number_of_terms(self):
        with self.assertRaisesRegex(SweepLimitError, 'max_terms'):
            mixed_shift_polynomials(plat(4, [1] * 20))

    def test_refused(self):
        for pd in (plat(4, [1, 1, 1]), plat(6, [1, 1, 3, 3]), plat(4, [1, 1, 2])):
            with self.assertRaisesRegex(ValueError, 'two components of rotation number 0'):
                mixed_shift_polynomials(pd)
        with self.assertRaisesRegex(ValueError, '1-handles'):
            mixed_shift_polynomials(PlatDiagram(4, [1, 1], num_strands_per_handle=[2], lazy_disks=True))
        with self.assertRaises(TypeError):
            mixed_shift_polynomials([1, 1])


class TestMatchingShifts(unittest.TestCase):
    def test_hopf_links(self):
        """The two plats have the same polynomials at the same shift nowhere near 0."""
        hopf, other = (mixed_shift_polynomials(plat(*link)) for link in (HOPF, HOPF_ON_SIX_STRANDS))
        self.assertEqual((matching_shifts(hopf, other, (0, 1)), matching_shifts(hopf, other, (1, 0))), ([1], [-1]))
        self.assertEqual((matching_shifts(other, hopf, (0, 1)), matching_shifts(other, hopf, (1, 0))), ([-1], [-1]))
        with self.assertRaises(ValueError):
            matching_shifts(hopf, other, (0, 0))

    def test_every_shift_agrees_where_one_is_found(self):
        """The definition at many shifts, for links in two orders and with both signs of d."""
        links = [mixed_shift_polynomials(pd) for pd in (
            plat(*HOPF), plat(*HOPF_ON_SIX_STRANDS), atlas_plat('L4a1_1'), atlas_plat('L6a1_2'), atlas_plat('L7a4_1'))]
        for first in links:
            for second in links:
                bound = first.largest_mixed_degree + second.largest_mixed_degree
                for order, sign in (((0, 1), 1), ((1, 0), -1)):
                    expected = [d for d in range(-bound, bound + 1) if all(
                        polynomials_at(first, s) == polynomials_at(second, sign * s + d) for s in range(-20, 21))]
                    self.assertEqual(matching_shifts(first, second, order), expected)

    def test_only_the_far_triples_differ(self):
        first = mixed_shift_polynomials(plat(6, [3, 3, 4, 2, 3, 3, 3]))
        second = mixed_shift_polynomials(plat(6, [1, 1, 0, 0, 1, 1, 1], [False, True]))
        self.assertEqual((first.zero_shifts, second.zero_shifts), ((), ()))
        self.assertEqual(first.far, {FarTriple(laurent(_2=1, _1=2, m2=1), (), ())})
        self.assertEqual(second.far, {FarTriple(laurent(_1=2, _0=2), (), ())})
        self.assertEqual(matching_shifts(first, second, (1, 0)), [])

    def test_only_the_zero_shifts_of_the_second_link_differ(self):
        """The first link has no augmentation at any shift, and T is empty for both."""
        first, second = (mixed_shift_polynomials(atlas_grid(name)) for name in ('m(L7a1)_1', 'm(L6a1)_1'))
        self.assertEqual((first.far, second.far), (frozenset(), frozenset()))
        self.assertFalse(any(first.at_zero_shifts.values()))
        self.assertTrue(any(second.at_zero_shifts.values()))
        for order in ((0, 1), (1, 0)):
            self.assertEqual(matching_shifts(first, second, order), [])
            self.assertEqual(matching_shifts(second, first, order), [])

    def test_no_augmentation_in_either_link_shows_nothing(self):
        link = mixed_shift_polynomials(atlas_grid('m(L7a1)_1'))
        self.assertIn(0, matching_shifts(link, link, (0, 1)))
        self.assertTrue(matching_shifts(link, link, (1, 0)))

    def test_components_that_cannot_be_exchanged(self):
        """The atlas says that the components of L7a6 cannot be switched. For L10n54 see docs/atlas_links.md."""
        for name in ('L7a6_1', 'L10n54_1'):
            link = mixed_shift_polynomials(atlas_grid(name))
            self.assertEqual(matching_shifts(link, link, (0, 1)), [0], name)
            self.assertEqual(matching_shifts(link, link, (1, 0)), [], name)


class TestNumberedPlat(unittest.TestCase):
    def test_components_by_their_tb(self):
        """The two components of L10n42_1 have different tb, which shows which one is which."""
        grid = atlas_grid('L10n42_1')
        n_strands, crossings, components = numbered_plat(grid)
        self.assertEqual([knot['tb'] for knot in plat(n_strands, list(crossings)).knots],
                         [grid.tb()[component] for component in components])
        exchanged = GridDiagram(grid.components[::-1])
        self.assertEqual(numbered_plat(exchanged).components, tuple(1 - c for c in components))


if __name__ == '__main__':
    unittest.main()
