"""Printed reasons against exact Lagrangian cobordisms of Maslov number 0 between two Legendrian knots (cobordisms.py).

Pan is arXiv:1606.05884v2.
"""
import doctest
import unittest

import legendrian_links as ll
from legendrian_links import cobordisms
from legendrian_links.cobordisms import CobordismReason, CobordismStep, cobordism_test, satisfies_fox_milnor
from test_plat_to_grid import LINKS

TB, ALEXANDER = CobordismReason


def knot(name, **options):
    """The PlatDiagram of a knot of links.json."""
    return ll.PlatDiagram(LINKS[name]['n_strands'], LINKS[name]['front_crossings'], lazy_disks=True, **options)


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


class TestDocstrings(unittest.TestCase):

    def test_examples(self):
        result = doctest.testmod(cobordisms)
        self.assertGreater(result.attempted, 0)
        self.assertEqual(result.failed, 0)


if __name__ == '__main__':
    unittest.main()
