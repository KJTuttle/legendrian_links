"""Printed reasons against exact Lagrangian cobordisms of Maslov number 0 between two Legendrian knots (cobordisms.py).

Pan is arXiv:1606.05884v2.
"""
import doctest
import random
import unittest
from fractions import Fraction

from sympy import primefactors

import legendrian_links as ll
from aug_category_examples import C1, C2
from legendrian_links import cobordisms
from legendrian_links.cobordisms import (
    CobordismReason,
    CobordismStep,
    cobordism_test,
    failing_prime_power,
    satisfies_fox_milnor,
)
from legendrian_links.rulings import ruling_polynomial
from test_plat_to_grid import LINKS

TB, ALEXANDER, RULINGS = CobordismReason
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


class TestDocstrings(unittest.TestCase):

    def test_examples(self):
        result = doctest.testmod(cobordisms)
        self.assertGreater(result.attempted, 0)
        self.assertEqual(result.failed, 0)


if __name__ == '__main__':
    unittest.main()
