"""Printed reasons against exact Lagrangian cobordisms of Maslov number 0 between two Legendrian knots (cobordisms.py).

Pan is arXiv:1606.05884v2.
"""
import doctest
import random
import unittest
from fractions import Fraction
from unittest import mock

from sympy import primefactors

import legendrian_links as ll
from aug_category_examples import C1, C2
from legendrian_links import cobordisms
from legendrian_links.cobordisms import (
    CobordismReason,
    CobordismStep,
    SkippedStep,
    augmentation_number,
    cobordism_test,
    failing_prime_power,
    homology_shortage,
    satisfies_fox_milnor,
)
from legendrian_links.rulings import ruling_polynomial
from legendrian_links.utils import SweepLimitError
from test_plat_to_grid import LINKS

TB, ALEXANDER, RULINGS, HOMOLOGY = CobordismReason
# The knots that are not in links.json: Chekanov's pair, and a knot of type m(6_2) with tb -1
PLATS = {'C1': C1, 'C2': C2, 'M62': (6, [1, 2, 0, 0, 2, 0, 3, 4, 2, 3, 1, 2, 3, 0, 2, 3, 2, 1]),
         **{name: (link['n_strands'], link['front_crossings']) for name, link in LINKS.items()}}


def knot(name, **options):
    """The PlatDiagram of a knot of PLATS."""
    return ll.PlatDiagram(*PLATS[name], lazy_disks=True, **options)


class TestRefusals(unittest.TestCase):

    def check(self, error, message, wrong, **arguments):
        """Both orders are refused."""
        for pair in ((wrong, knot('unknot')), (knot('unknot'), wrong)):
            with self.assertRaisesRegex(error, message):
                cobordism_test(*pair, **arguments)

    def test_diagrams(self):
        self.check(TypeError, 'PlatDiagram, not GridDiagram', knot('m3_1').to_grid())
        self.check(TypeError, 'PlatDiagram, not tuple', (4, [1, 1, 1]))
        self.check(ValueError, '2 components', ll.PlatDiagram(4, [1, 1], lazy_disks=True))
        self.check(ValueError, '1-handles', ll.PlatDiagram(2, [], num_strands_per_handle=[2], lazy_disks=True))
        self.check(ValueError, 'rotation number -1', ll.PlatDiagram(4, [0, 1], lazy_disks=True))


    def test_primes(self):
        """A wrong p is refused also where TB would answer."""
        pair = knot('4_1'), knot('6_1')
        for error, message, primes in ((ValueError, 'prime, not 4', (2, 4)), (ValueError, 'prime, not 1', (1,)),
                                       (ValueError, 'prime, not -3', (-3,)), (TypeError, 'integers, not 2.0', (2.0,)),
                                       (TypeError, 'integers, not True', (True,)), (ValueError, 'twice', (2, 3, 2)),
                                       (TypeError, 'sequence', 2)):
            with self.assertRaisesRegex(error, message):
                cobordism_test(*pair, primes=primes)

    def test_limits(self):
        for error, limit in ((ValueError, -1), (TypeError, 2.5), (TypeError, True)):
            with self.assertRaisesRegex(error, 'max_augmentations'):
                cobordism_test(knot('4_1'), knot('6_1'), max_augmentations=limit)


class TestTB(unittest.TestCase):
    """Chantraine, arXiv:math/0611848v3, Theorem 1.3."""

    def test_smaller_tb(self):
        for bottom, top, tb in (('4_1', '6_1', (-3, -5)), ('m3_1', 'unknot', (1, -1))):
            result = cobordism_test(knot(bottom), knot(top))
            self.assertEqual((result.obstruction, result.tb, result.genus), (TB, tb, None))
            self.assertEqual((result.tested, result.skipped), ((CobordismStep(TB),), ()))

    def test_genus(self):
        for bottom, top, genus in (('unknot', 'unknot', 0), ('6_1', '4_1', 1), ('4_1', 'm8_21', 2)):
            result = cobordism_test(knot(bottom), knot(top))
            self.assertEqual(result.genus, genus)
            self.assertIn(CobordismStep(TB), result.tested)


class TestAlexander(unittest.TestCase):

    def test_condition(self):
        """On polynomials alone, as coefficients from power 0 up."""
        trefoil, m8_21 = [1, -1, 1], [-1, 4, -5, 4, -1]
        self.assertTrue(satisfies_fox_milnor([1], [-2, 5, -2]))    # (1 - 2t) (t - 2)
        for f, g in (([1], trefoil), ([1], [-1, 3, -1]), (trefoil, m8_21), ([1], [1, -1, 1, -1, 1])):
            self.assertFalse(satisfies_fox_milnor(f, g))
            self.assertFalse(satisfies_fox_milnor(g, f))
        for f in ([1], [-2, 5, -2], trefoil, m8_21, [-1, 3, -1], [1, -1, 1, -1, 1]):
            self.assertTrue(satisfies_fox_milnor(f, f))

    def test_knots(self):
        trefoil, m8_21 = {0: 1, 1: -1, 2: 1}, {0: -1, 1: 4, 2: -5, 3: 4, 4: -1}
        result = cobordism_test(knot('m3_1'), knot('m8_21'))
        self.assertEqual((result.obstruction, result.genus, result.polynomials), (ALEXANDER, 0, (trefoil, m8_21)))
        self.assertEqual(result.tested, (CobordismStep(TB), CobordismStep(ALEXANDER)))
        for bottom, top in (('unknot', 'm10_132_nv'), ('m10_132_nv', 'unknot')):
            self.assertIs(cobordism_test(knot(bottom), knot(top)).obstruction, ALEXANDER)

    def test_only_for_genus_0(self):
        """The polynomials of the unknot and of a trefoil fail the condition, but there the genus is 1."""
        result = cobordism_test(knot('unknot'), knot('m3_1'))
        self.assertEqual((result.obstruction, result.genus, result.polynomials), (None, 1, None))
        self.assertNotIn(ALEXANDER, [step.test for step in result.tested + result.skipped])


class TestRulings(unittest.TestCase):
    """Pan, Corollary 5.18."""

    def test_polynomials(self):
        """The smallest prime power at which the inequality fails, on polynomials {power of z: count} alone."""
        for bottom, top, genus, q in (
                ({0: 2}, {0: 1}, 0, 2), ({0: 1}, {}, 0, 2), ({}, {}, 0, None), ({}, {0: 1}, 0, None),
                ({2: 1}, {0: 1}, 0, 3), ({0: 1, 2: 1}, {0: 2}, 0, 3), ({2: 1}, {0: 2}, 0, 4),
                ({2: 10}, {0: 9, 4: 1}, 0, 3), ({2: 1}, {0: 100}, 0, 103), ({0: 2}, {0: 1}, 1, None),
                ({0: 3}, {0: 1}, 1, 2), ({4: 1}, {0: 1}, 1, 4), ({4: 1}, {0: 2}, 1, 5)):
            self.assertEqual(failing_prime_power(bottom, top, genus), q, (bottom, top, genus))

    def test_fractions(self):
        """Random polynomials, against both sides as fractions at every prime power up to 200, with z^2 = (q-1)^2/q."""
        prime_powers, rng, found = [q for q in range(2, 200) if len(primefactors(q)) == 1], random.Random(3), set()
        for _ in range(400):
            bottom, top = ({2 * k: rng.randint(1, 12) for k in range(4) if rng.random() < 0.5} for _ in range(2))
            genus = rng.randint(0, 2)

            def value(polynomial, q):
                return sum(c * Fraction((q - 1) ** 2, q) ** (power // 2) for power, c in polynomial.items())

            expected = next((q for q in prime_powers if value(bottom, q) > q ** genus * value(top, q)), None)
            q = failing_prime_power(bottom, top, genus)
            self.assertEqual(q if q is None or q < 200 else None, expected, (bottom, top, genus))
            found.add(expected)
        self.assertGreater(len(found), 6)

    def test_wrong_powers(self):
        for wrong in ({1: 1}, {-2: 1}):
            for pair in ((wrong, {0: 1}), ({0: 1}, wrong)):
                with self.assertRaisesRegex(RuntimeError, 'even and at least 0'):
                    failing_prime_power(*pair, 0)

    def test_knots(self):
        """K9_46 and the unknot are printed: Pan, proof of Theorem 5.19."""
        for bottom, top in (('K9_46', 'unknot'), ('C2', 'C1')):
            result = cobordism_test(knot(bottom), knot(top))
            self.assertEqual((result.obstruction, result.genus, result.q), (RULINGS, 0, 2))
            self.assertEqual(result.tested, tuple(map(CobordismStep, (TB, ALEXANDER, RULINGS))))
        result = cobordism_test(knot('unknot'), knot('K9_46'))
        self.assertEqual((result.obstruction, result.q), (None, None))

    def test_by_itself(self):
        """Also where another test answers."""
        for bottom, top, genus, q in (('unknot', 'm10_132_nv', 0, 2), ('M62', 'm8_21', 1, None)):
            polynomials = (ruling_polynomial(knot(name)) for name in (bottom, top))
            self.assertEqual(failing_prime_power(*polynomials, genus), q)


class TestHomology(unittest.TestCase):
    """Pan, Theorem 5.15 and Corollary 5.6."""

    def test_shortage(self):
        """On the numbers of classes alone, with homologies as sorted pairs (degree, dimension)."""
        one, two = ((1, 1),), ((0, 2), (1, 1))
        for bottom, top, genus, shortage in (
                ({}, {}, 0, None), ({}, {one: 1}, 0, None), ({one: 1}, {one: 1}, 0, None), ({one: 2}, {one: 1}, 0, one),
                ({one: 1}, {one: 1}, 1, one), ({one: 1}, {two: 1}, 1, None), ({one: 1}, {two: 5}, 0, one),
                ({two: 1, one: 1}, {}, 0, two), ({one: 1, two: 1}, {}, 0, two),
                ({((0, 1),): 1}, {((0, 3),): 1}, 1, None)):
            self.assertEqual(homology_shortage(bottom, top, genus), shortage, (bottom, top, genus))

    def test_knots(self):
        """6_1 and 4_1 are printed: Pan, Proposition 5.7."""
        for bottom, top, genus, homology, counts, primes in (
                ('6_1', '4_1', 1, {-1: 2, 1: 3}, (1, 0), (2, 3, 5)),
                ('C1', 'C2', 0, {-2: 1, 1: 1, 2: 1}, (1, 0), (2,)),
                ('M62', 'm8_21', 1, {-1: 1, 0: 2, 1: 2}, (5, 4), (2,))):
            for p in primes:
                result = cobordism_test(knot(bottom), knot(top), primes=(p,))
                self.assertEqual((result.obstruction, result.genus, result.p, result.homology, result.class_counts),
                                 (HOMOLOGY, genus, p, homology, counts))
                self.assertEqual(result.tested[-2:], (CobordismStep(RULINGS), CobordismStep(HOMOLOGY, p)))

    def test_by_itself(self):
        """Where an earlier test answers."""
        bottom, top = (cobordisms._over_field(knot(name), 2).counts for name in ('unknot', 'm10_132_nv'))
        self.assertEqual((homology_shortage(bottom, top, 0), bottom, top), (((1, 1),), {((1, 1),): 1}, {}))

    def test_primes_in_order(self):
        result = cobordism_test(knot('unknot'), knot('m3_1'), primes=(3, 2))
        self.assertEqual([step.p for step in result.tested if step.test is HOMOLOGY], [3, 2])

    def test_augmentation_number(self):
        """The number from the ruling polynomial, against the list."""
        for name in PLATS:
            pd = knot(name)
            if pd.n_components == 1 and pd.knots[0]['rot'] == 0 and len(pd.front_crossings) < 25:
                for p in (2, 3):
                    pd.set_lch(coeff_mod=p, lazy_augs=True, lazy_bilin=True, aug_method='sweep')
                    pd.lch_dga.set_augmentations(decompress=False)
                    self.assertEqual(augmentation_number(pd, p), pd.lch_dga.n_augs, (name, p))

    def test_wrong_number(self):
        """No answer if the list does not have the number of augmentations that the ruling polynomial gives."""
        with mock.patch.object(cobordisms, 'augmentation_number', return_value=3), \
                self.assertRaisesRegex(RuntimeError, '2 augmentations.*3'):
            cobordism_test(knot('6_1'), knot('4_1'))

    def test_limit(self):
        pair = knot('6_1'), knot('4_1')    # both have p augmentations
        self.assertIs(cobordism_test(*pair, max_augmentations=2).obstruction, HOMOLOGY)
        for limit, primes in ((1, (2,)), (2, (3,))):
            result = cobordism_test(*pair, max_augmentations=limit, primes=primes)
            self.assertIsNone(result.obstruction)
            step = result.skipped[0]
            self.assertEqual((step.test, step.p), (HOMOLOGY, *primes))
            self.assertIn(f'max_augmentations = {limit}', step.why)
            self.assertNotIn(HOMOLOGY, [step.test for step in result.tested])
        self.assertEqual(cobordism_test(*pair, max_augmentations=2, primes=(3, 2)).p, 2)

    def test_limit_for_each_knot(self):
        """The unknot has 1 augmentation over F_2, m3_1 has 5 and m8_21 has 16."""
        for bottom, top, limit, name in (('unknot', 'm3_1', 4, 'top'), ('m8_21', 'm8_21', 15, 'bottom')):
            result = cobordism_test(knot(bottom), knot(top), max_augmentations=limit)
            self.assertIn(f'the {name} knot has {limit + 1} augmentations', result.skipped[0].why)

    def test_bottom_without_rulings(self):
        """The bottom knot has no augmentations, so the test is done however large the top knot is."""
        result = cobordism_test(knot('m10_132_nv'), knot('m3_1'), max_augmentations=0, primes=(2, 3))
        self.assertEqual((result.obstruction, result.skipped), (None, ()))
        self.assertLessEqual({CobordismStep(HOMOLOGY, 2), CobordismStep(HOMOLOGY, 3)}, set(result.tested))

    def test_sweep_limit(self):
        """A sweep over its own limit, in the differential or in the list of augmentations."""
        for target in ('legendrian_links.plat_diagram.PlatDiagram.set_lch',
                       'legendrian_links.algebra.dga.DGA.set_augmentations'):
            with mock.patch(target, side_effect=SweepLimitError('too many terms', 'max_terms')):
                result = cobordism_test(knot('6_1'), knot('4_1'))
            self.assertIsNone(result.obstruction)
            self.assertEqual(result.skipped[0], SkippedStep(HOMOLOGY, 2, 'too many terms'))

    def test_aug_fill_na(self):
        """A diagram that keeps only some of the augmentations gives the same answer, and keeps its option."""
        pd = knot('m8_21', aug_fill_na=0)
        self.assertEqual((cobordisms._working_copy(pd).aug_fill_na, pd.aug_fill_na), (None, 0))
        for p in (2, 3):
            for pair in (('6_1', '4_1'), ('M62', 'm8_21'), ('unknot', 'm8_21')):
                self.assertEqual(cobordism_test(*(knot(name, aug_fill_na=0) for name in pair), primes=(p,)),
                                 cobordism_test(*map(knot, pair), primes=(p,)))


class TestDocstrings(unittest.TestCase):

    def test_examples(self):
        result = doctest.testmod(cobordisms)
        self.assertGreater(result.attempted, 0)
        self.assertEqual(result.failed, 0)


if __name__ == '__main__':
    unittest.main()
