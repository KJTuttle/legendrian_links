"""H_0 of the commutative Chekanov-Eliashberg algebra with Ng's Poisson bracket (algebra/l_infinity_h0.py). The numbers
are from Ng, arXiv:2311.14614v2. The rings, lifts and brackets below are not in the paper: they were computed from its
definitions. Every random test counts its nonzero cases, so it cannot pass on zeros."""
import random
import unittest
from collections import Counter
from fractions import Fraction
from functools import cache
from itertools import combinations

import pytest
from sympy.polys.groebnertools import groebner

from l_infinity_examples import difference, link_data
from legendrian_links.algebra.l_infinity import Letter, LInfinityAlgebra, linear_combination
from legendrian_links.algebra.l_infinity_h0 import DegreeZeroHomology, H0Refused, MapCheck, check_map
from legendrian_links.atlas import ATLAS_LINKS, plat
from legendrian_links.data import LINKS
from legendrian_links.l_infinity_plat import l_infinity_algebra
from legendrian_links.plat_diagram import PlatDiagram


def h0(n_strands, crossings, flips=None):
    return DegreeZeroHomology(l_infinity_algebra(PlatDiagram(n_strands, crossings, orientation_flips=flips)))


@cache
def trefoil():
    return h0(4, [1, 1, 1])


@cache
def second_trefoil():
    return h0(4, [1, 2, 0, 2, 0, 2, 1])


@cache
def hopf():
    return h0(4, [1, 1], [True, False])


def h0_of_data(components, chord_degrees, signed_words, base_point_degrees=(0,)):
    return DegreeZeroHomology(LInfinityAlgebra(link_data(components, chord_degrees, base_point_degrees, signed_words)))


def names(letters):
    return ' '.join(map(str, letters))


def is_isomorphism(check):
    return check == MapCheck(*[True] * 7) and check.is_isomorphism


class TestExamples(unittest.TestCase):
    def check(self, h, pairs, generators, lifts, ideal, brackets):
        """lifts: those that are not the generator itself. ideal: generators of the ideal of relations. brackets: those
        that are not 0 modulo the relations; all are compared modulo the relations."""
        element = h.algebra.element
        self.assertEqual(h.removed_pairs, tuple(pairs))
        self.assertEqual(names(h.generators), generators)
        for x, lift in h.lifts.items():
            with self.subTest(lift=str(x)):
                self.assertEqual(lift, element(lifts.get(str(x), str(x))))
        if ideal is not None:
            with self.subTest(ideal=ideal):
                expected = groebner([h._polynomial(element(x)) for x in ideal] + self.units(h), h._ring)
                self.assertEqual(set(expected), set(h._basis))
        self.assertEqual(len(h.brackets), len(h.generators) * (len(h.generators) - 1) // 2)
        for (x, y), value in h.brackets.items():
            with self.subTest(x=str(x), y=str(y)):
                expected = element(brackets.get((str(x), str(y)), "0"))
                self.assertTrue(h.is_zero(difference(value, expected)), h.algebra.to_string(value))
        self.assertLessEqual(set(brackets), {(str(x), str(y)) for x, y in h.brackets})

    @staticmethod
    def units(h):
        """t_i s_i - 1, in the ring of the Groebner basis."""
        by_name = {str(x): x for x in h._ring.gens}
        return [by_name[f"t_{i}"] * by_name[f"s_{i}"] - 1 for i in range(1, h.algebra.n_base_points + 1)]

    def test_trefoil(self):
        self.check(trefoil(), [], "q_1 q_2 q_3 t_1", {}, ["t_1 + 1", "1 + q_1 + q_3 + q_1 q_2 q_3"],
                   {("q_1", "q_2"): "-1 - q_1 q_2", ("q_2", "q_3"): "-1 - q_2 q_3", ("q_1", "q_3"): "q_1 q_3"})

    def test_second_trefoil(self):
        self.check(second_trefoil(), [(2, 1)], "q_3 q_4 q_5 q_6 t_1", {"q_3": "q_3 + t_1^-1 q_2"},
                   ["t_1 + 1", "1 + q_5 + q_4 q_6", "1 + q_6 + q_3 q_5"],
                   {("q_3", "q_4"): "- t_1^-1 - q_3 q_4", ("q_3", "q_5"): "1 + q_3 q_5", ("q_3", "q_6"): "q_3 q_6",
                    ("q_4", "q_5"): "- q_4 q_5", ("q_4", "q_6"): "-1 - q_4 q_6", ("q_5", "q_6"): "- q_5 q_6"})

    def test_third_trefoil(self):
        h = h0(6, [1, 3, 4, 1, 4, 1, 2, 3])
        self.check(h, [(3, 2)], "q_1 q_4 q_5 q_6 q_7 t_1", {"q_7": "q_7 + q_1 q_3 + q_3 q_6 + q_1 q_3 q_4 q_6"},
                   ["t_1 + 1", "q_5 + 1", "q_7 + 1", "1 + q_1 + q_6 + q_1 q_4 q_6"],
                   {("q_1", "q_4"): "-1 - q_1 q_4", ("q_4", "q_6"): "-1 - q_4 q_6", ("q_1", "q_6"): "q_1 q_6"})
        self.assertTrue(is_isomorphism(check_map(
            trefoil(), h, {"q_1": "q_1", "q_2": "q_4", "q_3": "q_6", "t_1": "t_1"},
            {"q_1": "q_1", "q_4": "q_2", "q_6": "q_3", "q_5": "-1", "q_7": "-1", "t_1": "t_1"})))

    def test_hopf_link(self):
        self.check(hopf(), [], "q_1 q_2 t_1 t_2", {}, ["t_1 t_2 - 1", "1 + t_2 + q_1 q_2"],
                   {("q_1", "q_2"): "1 + q_1 q_2", ("q_1", "t_1"): "- q_1 t_1", ("q_1", "t_2"): "q_1 t_2",
                    ("q_2", "t_1"): "q_2 t_1", ("q_2", "t_2"): "- q_2 t_2"})

    def test_second_hopf_link(self):
        h = h0(4, [1, 2, 0, 2, 2, 1])
        self.check(h, [(2, 1)], "q_3 q_4 q_5 t_1 t_2", {"q_3": "q_3 + t_1^-1 t_2 q_2"}, None,
                   {("q_3", "q_4"): "- t_1^-1 t_2 + q_3 q_4", ("q_3", "q_5"): "- q_3 q_5",
                    ("q_4", "q_5"): "-1 - q_4 q_5", ("q_3", "t_1"): "- q_3 t_1", ("q_4", "t_1"): "q_4 t_1",
                    ("q_5", "t_1"): "- q_5 t_1", ("q_3", "t_2"): "q_3 t_2", ("q_4", "t_2"): "- q_4 t_2",
                    ("q_5", "t_2"): "q_5 t_2"})
        self.assertTrue(is_isomorphism(check_map(
            hopf(), h, {"q_1": "q_5", "q_2": "q_4", "t_1": "t_1", "t_2": "t_2"},
            {"q_3": "t_2 q_1", "q_4": "q_2", "q_5": "q_1", "t_1": "t_1", "t_2": "t_2"})))

    def test_torus_link(self):
        """The brackets are those of the torus link plats in test_l_infinity_plats.py."""
        def sign(exponent):
            return '-' if exponent % 2 else ''

        brackets = {}
        for i in range(1, 5):
            brackets[f"q_{i}", "t_1"] = f"{sign(i)} q_{i} t_1"
            brackets[f"q_{i}", "t_2"] = f"{sign(i + 1)} q_{i} t_2"
            for j in range(i + 1, 5):
                brackets[f"q_{i}", f"q_{j}"] = f"{sign(i + j + 1)} q_{i} q_{j}" + (" + 1" if j == i + 1 else "")
        self.check(h0(4, [1, 1, 1, 1], [True, False]), [], "q_1 q_2 q_3 q_4 t_1 t_2", {},
                   ["t_1 t_2 - 1", "1 + t_2 + q_1 q_2 + q_1 q_4 + q_3 q_4 + q_1 q_2 q_3 q_4"], brackets)

    def test_unknots(self):
        self.check(h0(2, []), [], "t_1", {}, ["t_1 + 1"], {})
        self.check(h0(4, [1]), [], "q_1 t_1", {}, ["t_1 + 1", "q_1 + 1"], {})

    def test_two_pairs(self):
        h = h0(6, [3, 1, 0, 0, 1, 4, 2, 4, 3], [False, True])
        self.assertEqual(h.algebra.data.chord_degrees[1], -2)
        self.check(h, [(3, 2), (6, 1)], "q_7 q_8 t_1 t_2", {"q_7": "q_7 + t_2 q_6 + t_1 t_2 q_1 q_3 q_5"},
                   ["t_1 + 1", "t_2 + 1", "q_7 + 1", "q_8 + 1"], {})
        self.check(h0(4, [1, 0, 0, 1, 1, 0, 2, 1], [True, True]), [(2, 1), (6, 5)], "q_3 q_7 t_1 t_2",
                   {"q_7": "q_7 + t_1^-1 t_2 q_2 + t_1^-1 t_2 q_6 - t_1^-1 t_2 q_2 q_4 q_5"},
                   ["t_1 + 1", "t_2 + 1", "q_3", "q_7"], {})

    def test_zero_ring(self):
        h = h0(6, [1, 0, 1, 3], [True])
        self.assertTrue(h.is_zero_ring)
        self.assertEqual(h.normal_form(h.algebra.element("1 + t_1")), {})
        self.assertFalse(trefoil().is_zero_ring)

    def test_weights_and_coefficients(self):
        """Algebraic test data, not a link: l_1(q_2) = 2 q_1 and l_1(q_3) = 1/4 l_1(q_2^2), of weight 2 in q_2 and
        b' = 2 q_1. So q_3' = q_3 - 1/4 q_2^2 is a cycle."""
        h = h0_of_data(["b_1 a_1^+ a_1^- a_2^+ a_2^- a_3^+ a_3^-"], [-1, 0, 0],
                       [(1, "q_1 p_2"), (1, "q_1 p_2"), (1, "q_1 q_2 p_3")])
        element = h.algebra.element
        self.assertEqual(h.algebra.l(element("q_2")), element("2 q_1"))
        self.assertEqual(h.algebra.l(element("q_3")), element("q_1 q_2"))
        self.assertEqual(h.removed_pairs, ((2, 1),))
        self.assertEqual(h.lifts[Letter('q', 3)], element("q_3 - 1/4 q_2^2"))

    def test_even_negative_chord(self):
        """Algebraic test data, not a link: l_1(q_2) = 2 q_1 with |q_1| = -2, and l_1(q_4) = q_1^2 q_3 with |q_3| = 3.
        As l_1(q_2 q_1 q_3) = 2 q_1^2 q_3, the cycle is q_4 - 1/2 q_2 q_1 q_3."""
        h = h0_of_data(["b_1 a_1^+ a_1^- a_2^+ a_2^- a_3^+ a_3^- a_4^+ a_4^-"], [-2, -1, 3, 0],
                       [(1, "q_1 p_2"), (1, "q_1 p_2"), (1, "q_1 q_1 q_3 p_4")])
        element = h.algebra.element
        self.assertEqual(h.algebra.l(element("q_2 q_1 q_3")), element("2 q_1^2 q_3"))
        self.assertEqual(h.lifts[Letter('q', 4)], element("q_4 - 1/2 q_2 q_1 q_3"))


class TestCheckMap(unittest.TestCase):
    TO_SECOND = {"q_1": "- q_3", "q_2": "q_4", "q_3": "q_6", "t_1": "t_1"}
    BACK = {"q_3": "- q_1", "q_4": "q_2", "q_5": "-1 - q_2 q_3", "q_6": "q_3", "t_1": "t_1"}
    HOPF_IDENTITY = {"q_1": "q_1", "q_2": "q_2", "t_1": "t_1", "t_2": "t_2"}

    def test_isomorphism_of_trefoils(self):
        self.assertTrue(is_isomorphism(check_map(trefoil(), second_trefoil(), self.TO_SECOND, self.BACK)))
        self.assertTrue(is_isomorphism(check_map(second_trefoil(), trefoil(), self.BACK, self.TO_SECOND)))
        one_way = check_map(trefoil(), second_trefoil(), self.TO_SECOND)
        self.assertEqual(one_way, MapCheck(True, True, True))
        self.assertTrue(one_way.is_poisson_map)
        self.assertFalse(one_way.is_isomorphism)

    def test_wrong_sign(self):
        """The wrong map sends q_1 to q_3."""
        check = check_map(trefoil(), second_trefoil(), {**self.TO_SECOND, "q_1": "q_3"}, self.BACK)
        self.assertEqual(check, MapCheck(units=True, relations=False, brackets=False, back_units=True,
                                         back_relations=True, back_after_map=False, map_after_back=False))
        self.assertFalse(check.is_poisson_map or check.is_isomorphism)

    def test_inverse_on_one_side(self):
        """Q[t_1^{+-1}] -> H_0 of the trefoil -> Q[t_1^{+-1}] is the identity, but the other composition sends q_2 to 0.
        The images of q_1, q_2, q_3 are an augmentation: 1 + q_1 + q_3 + q_1 q_2 q_3 goes to 0."""
        unknot, there = h0(2, []), {"t_1": "t_1"}
        back = {"q_1": "-1", "q_2": "0", "q_3": "0", "t_1": "t_1"}
        check = check_map(unknot, trefoil(), there, back)
        self.assertEqual((check.back_after_map, check.map_after_back), (True, False))
        self.assertFalse(check.is_isomorphism)
        check = check_map(trefoil(), unknot, back, there)
        self.assertEqual((check.back_after_map, check.map_after_back), (False, True))
        self.assertFalse(check.is_isomorphism)

    def test_every_relation_counts(self):
        """Algebraic test data: the quotients of Q[q_1, q_2, t_1^{+-1}] by q_1 and q_2, and by q_1 alone. The map that
        keeps every letter is defined only from the second to the first, as q_2 is not 0 in the second."""
        chords = "b_1 a_1^+ a_1^- a_2^+ a_2^- a_3^+ a_3^-"
        both = h0_of_data([f"{chords} a_4^+ a_4^-"], [0, 0, 1, 1], [(1, "p_3 q_1"), (1, "p_4 q_2")])
        first = h0_of_data([chords], [0, 0, 1], [(1, "p_3 q_1")])
        self.assertEqual([[h.algebra.to_string(x) for x in h.relations] for h in (both, first)],
                         [["q_1", "q_2"], ["q_1"]])
        same = {"q_1": "q_1", "q_2": "q_2", "t_1": "t_1"}
        for check, defined in ((check_map(both, first, same, same), (False, True)),
                               (check_map(first, both, same, same), (True, False))):
            self.assertEqual((check.relations, check.back_relations), defined)
            self.assertFalse(check.is_isomorphism)

    def test_ring_map_that_is_not_poisson(self):
        """The reflection q_1 <-> q_3 of the trefoil keeps the relation 1 + q_1 + q_3 + q_1 q_2 q_3 and changes the sign
        of {q_1, q_3} and of {q_1, q_2} against {q_2, q_3}."""
        swap = {"q_1": "q_3", "q_2": "q_2", "q_3": "q_1", "t_1": "t_1"}
        check = check_map(trefoil(), trefoil(), swap, swap)
        self.assertEqual(check, MapCheck(True, True, False, True, True, True, True))
        self.assertFalse(check.is_isomorphism)

    def test_relations_of_the_map_back(self):
        """Algebraic test data: Q[q_1, t_1^{+-1}] and its quotient by 1 + q_1, both with the bracket 0. With
        q_1 -> q_1 and t_1 -> t_1 both ways, the compositions are the identity on the generators, but the map back does
        not send 1 + q_1 to 0, so it is not defined."""
        free = h0_of_data(["b_1 a_1^+ a_1^-"], [0], [])
        quotient = h0_of_data(["b_1 a_1^+ a_1^- a_2^+ a_2^-"], [0, 1], [(1, "p_2"), (1, "p_2 q_1")])
        self.assertEqual(quotient.relations, (quotient.algebra.element("1 + q_1"),))
        same = {"q_1": "q_1", "t_1": "t_1"}
        check = check_map(free, quotient, same, same)
        self.assertEqual(check, MapCheck(True, True, True, True, back_relations=False, back_after_map=True,
                                         map_after_back=True))
        self.assertFalse(check.is_isomorphism)

    def test_units(self):
        """In the ring of the Hopf link 1 + q_1 q_2 = -t_2 has the inverse -t_1, and q_1 is not a unit."""
        h = hopf()
        inverse = h.inverse(h.algebra.element("1 + q_1 q_2"))
        self.assertIsNotNone(inverse)
        self.assertTrue(h.is_zero(difference(inverse, h.algebra.element("- t_1"))))
        self.assertIsNone(h.inverse(h.algebra.element("q_1")))
        self.assertIsNone(h.inverse({}))

    def test_images_of_the_base_points(self):
        """The unit check, for the map and for the map back."""
        h, same = hopf(), self.HOPF_IDENTITY
        other_name = {**same, "t_2": "-1 - q_1 q_2"}    # t_2 again
        self.assertTrue(is_isomorphism(check_map(h, h, other_name, same)))
        self.assertTrue(is_isomorphism(check_map(h, h, same, other_name)))
        not_a_unit = {**same, "t_1": "q_1"}
        self.assertEqual(check_map(h, h, not_a_unit, same), MapCheck(False, False, False, True, True, False, False))
        self.assertEqual(check_map(h, h, same, not_a_unit), MapCheck(True, True, True, False, False, False, False))
        # The map back would have to be applied to t_1^-1, where it is not defined
        self.assertEqual(check_map(h, h, {**same, "t_1": "t_2^-1"}, not_a_unit).back_after_map, False)

    def test_units_without_groebner_basis(self):
        h = h0(4, [1, 1], [True, False])
        self.assertEqual(h.inverse(h.algebra.element("2 t_1^2 t_2^-1")), h.algebra.element("1/2 t_1^-2 t_2"))
        self.assertNotIn('_basis', vars(h))

    def test_images_are_checked(self):
        with self.assertRaisesRegex(ValueError, "exactly the generators q_1, q_2, q_3, t_1"):
            check_map(trefoil(), second_trefoil(), {"q_1": "q_3"})
        with self.assertRaisesRegex(ValueError, "no letter q_1"):
            check_map(trefoil(), second_trefoil(), {**self.TO_SECOND, "q_1": "q_1"})


class TestInterface(unittest.TestCase):
    def test_basis_is_lazy(self):
        h = h0(4, [1, 2, 0, 2, 0, 2, 1])
        h.bracket(h.algebra.element("q_3 q_5"), h.algebra.element("q_4"))
        self.assertIn("q_3", h.summary())
        self.assertNotIn('_basis', vars(h))
        self.assertEqual(set(map(h.algebra.to_string, h.groebner_basis)),
                         {"1 + t_1", "1 + t_1^-1", "1 + q_5 + q_4 q_6", "1 + q_6 + q_3 q_5"})
        self.assertIn('_basis', vars(h))

    def test_normal_form(self):
        h = second_trefoil()
        self.assertEqual(h.normal_form(h.algebra.element("t_1^-3 q_3 q_5 + 1/2 q_4")),
                         h.algebra.element("1 + q_6 + 1/2 q_4"))

    def test_bracket_of_polynomials(self):
        """{q_1^2, q_2 t_1^-1} on the Hopf link: 2 q_1 t_1^-1 {q_1, q_2} - 2 q_1 q_2 t_1^-2 {q_1, t_1}."""
        h = hopf()
        element = h.algebra.element
        self.assertEqual(h.bracket(element("q_1^2"), element("q_2 t_1^-1")),
                         element("2 q_1 t_1^-1 + 4 q_1^2 q_2 t_1^-1"))

    def test_class_of(self):
        h = second_trefoil()
        element = h.algebra.element
        self.assertEqual(h.class_of(element("q_3 + t_1^-1 q_2")), element("q_3"))
        self.assertEqual(h.class_of({}), {})
        with self.assertRaisesRegex(ValueError, "not a cycle"):
            h.class_of(element("q_3"))
        with self.assertRaisesRegex(ValueError, "degree 1, not 0"):
            h.class_of(element("q_7"))
        with self.assertRaisesRegex(ValueError, "has no degree"):
            h.class_of(element("q_4 + q_7"))
        with self.assertRaisesRegex(ValueError, "letter p"):
            h.class_of(element("q_1 p_1"))

    def test_letters_are_checked(self):
        h = second_trefoil()
        for method in (h.normal_form, h.is_zero, h.inverse, h.reduced_differential,
                       lambda x: h.bracket(x, x)):
            with self.assertRaisesRegex(ValueError, "no letter q_2"):
                method(h.algebra.element("q_2"))

    def test_summary(self):
        self.assertEqual(h0(4, [1, 2, 0, 2, 2, 1]).summary().splitlines()[:7], [
            "Removed pairs: (q_2, q_1)", "Generators: new letter = its lift in the original letters",
            "  q_3 = t_1^-1 t_2 q_2 + q_3", "  q_4 = q_4", "  q_5 = q_5", "  t_1 = t_1", "  t_2 = t_2"])
        text = trefoil().summary()
        self.assertIn("Removed pairs: none", text)
        self.assertIn("Relations, in the new letters:\n", text)
        self.assertIn("  1 + q_1 + q_3 + q_1 q_2 q_3 = 0\n", text)
        self.assertIn("  {q_1, q_2} = -1 - q_1 q_2\n", text)


class TestRefusals(unittest.TestCase):
    def test_rotation_number(self):
        with self.assertRaisesRegex(H0Refused, r"\|t_1\| = 2"):
            h0(4, [0])

    def test_negative_chords(self):
        link = LINKS['4_1']
        with self.assertRaisesRegex(H0Refused, r"\(q_3 of degree -1, q_5 of degree -1\)"):
            h0(link['n_strands'], link['front_crossings'])
        with self.assertRaisesRegex(H0Refused, r"\(q_1 of degree -1\)"):
            h0(4, [1, 1])

    def test_depends_on_the_diagram(self):
        """Two plats that differ by a braid relation."""
        self.assertEqual(h0(6, [1, 3, 2, 3, 2, 1]).removed_pairs, ((4, 1),))
        with self.assertRaises(H0Refused):
            h0(6, [1, 3, 3, 2, 3, 1])

    def test_pair_that_is_given_up(self):
        """Algebraic test data, not a link. For l_1(q_7) = q_1 + q_5 q_2 + q_6 q_3 and b' = l_1(q_7), the new form of
        l_1(q_5) = q_1 q_3 q_4 contains q_5 q_2 q_3 q_4, and that of l_1(q_6) = q_1 q_2 q_4 contains q_6 q_3 q_2 q_4, so
        neither letter qualifies. The pair (7, 1) is tried first, and (8, 9) is still removed after it."""
        words = ["q_1 q_3 q_4 p_5", "q_1 q_2 q_4 p_6", "q_1 p_7", "q_5 q_2 p_7", "q_6 q_3 p_7",
                 "q_9 p_8", "t_1 q_2 p_8", "t_1 t_1 q_2 p_8", "t_1 t_1 t_1 q_2 p_8"]
        tried = []

        def choose(pairs):
            tried.append(pairs)
            return pairs

        algebra = LInfinityAlgebra(link_data([' '.join(["b_1"] + [f"a_{j}^+ a_{j}^-" for j in range(1, 10)])],
                                             [-1, -1, -1, 1, 0, 0, 0, 0, -1], [0], [(1, word) for word in words]))
        with self.assertRaisesRegex(H0Refused, r"\(q_1 of degree -1, q_2 of degree -1, q_3 of degree -1\)"):
            DegreeZeroHomology(algebra, _choose=choose)
        self.assertEqual(tried, [[(7, 1), (8, 9)], [(7, 1)]])

    def check_bad_data(self, message, *data, **options):
        """A ValueError that is not H0Refused, so that skipping refusals does not hide it."""
        with self.assertRaisesRegex(ValueError, message) as caught:
            h0_of_data(*data, **options)
        self.assertNotIsInstance(caught.exception, H0Refused)

    def test_square_of_the_differential(self):
        """l_1(q_3) = q_2 and l_1(q_2) = q_1. The data is checked before |t_1|."""
        for degree in (0, 2):
            self.check_bad_data(r"l_1\(l_1\(q_3\)\) = ", ["b_1 a_1^+ a_1^- a_2^+ a_2^- a_3^+ a_3^-"], [-1, 0, 1],
                                [(1, "p_3 q_2"), (1, "p_2 q_1")], base_point_degrees=(degree,))

    def test_order_of_the_chords(self):
        """l_1(q_1) = +-q_1 q_2 with q_2 odd, so l_1^2 = 0, but l_1(q_1) contains q_1."""
        self.check_bad_data("no order", ["b_1 a_1^+ a_1^- a_2^+ a_2^-"], [0, -1], [(1, "p_1 q_1 q_2")])


# Random plats


@cache
def random_h0(count=90, seed=5):
    """[(description, H_0)] for random plats with 4 or 6 strands and 3 to 9 crossings that are not refused, about 1 in
    25. The first PlatDiagram only finds the rotation numbers, which most of them fail."""
    rng = random.Random(seed)
    output = []
    while len(output) < count:
        n_strands = rng.choice((4, 6))
        crossings = [rng.randrange(n_strands - 1) for _ in range(rng.randint(3, 9))]
        flips = [rng.random() < 0.5 for _ in range(n_strands // 2)]
        if any(knot['rot'] for knot in
               PlatDiagram(n_strands, crossings, orientation_flips=flips, lazy_disks=True).knots):
            continue
        try:
            output.append((f"PlatDiagram({n_strands}, {crossings}, orientation_flips={flips})",
                           h0(n_strands, crossings, flips)))
        except H0Refused:
            continue
    return output


def replace_chords(algebra, x, images):
    """x with images[j] for each letter q_j with j in images."""
    terms = []
    for monomial, coefficient in x.items():
        product = {(): coefficient}
        for code, exponent in monomial:
            letter = algebra._letters[code]
            if letter.kind == 'q' and letter.number in images:
                for _ in range(exponent):
                    product = algebra.multiply(product, images[letter.number])
            else:
                product = algebra.multiply(product, {((code, exponent),): 1})
        terms.append((1, product))
    return linear_combination(terms)


def all_lifts(h):
    """{j: the expression in the original letters} for every letter q_j of the last A', of any degree."""
    return {code + 1: lift for code, lift in h._reduction.lifts.items()}


def original(h, x):
    """x, a polynomial in the generators, with every generator replaced by its lift."""
    return replace_chords(h.algebra, x, all_lifts(h))


def random_word(rng, algebra, letters, max_length=3):
    """A random product of at most max_length letters, where a t_i can be inverted."""
    letters = letters + [x._replace(exponent=-1) for x in letters if x.kind == 't']
    return algebra.word([rng.choice(letters) for _ in range(rng.randint(0, max_length))])


def random_boundary(rng, h):
    """l_1(q_a m) for a random chord q_a of degree 1 and a random monomial m of degree 0 in the original letters, or
    None if there is no such chord or q_a m = 0. m can contain a product of two letters of degrees d and -d."""
    algebra = h.algebra
    degree = {Letter('q', j): d for j, d in enumerate(algebra.data.chord_degrees, 1)}
    tops = [x for x, d in degree.items() if d == 1]
    if not tops:
        return None
    even = [x for x, d in degree.items() if d == 0] + [x for x in h.generators if x.kind == 't']
    opposite = [algebra.word([x, y]) for x, y in combinations(degree, 2) if degree[x] == -degree[y] != 0]
    m = random_word(rng, algebra, even, 2)
    if opposite and rng.random() < 0.5:
        m = algebra.multiply(m, rng.choice(opposite))
    product = algebra.multiply(algebra.letter(rng.choice(tops)), m)
    return algebra.l(product) if product else None


def with_differential(algebra, differential):
    """The algebra with l_1(q_j) = differential[j], from h = the sum of l_1(q_j) p_j."""
    return algebra.with_hamiltonian(linear_combination(
        (1, algebra.multiply(x, algebra.letter(Letter('p', j)))) for j, x in differential.items()))


def hidden_pairs(rng):
    """Algebraic test data, not a link: a DGA with three pairs of letters, after random changes of letters
    q_j -> q_j + (a polynomial in the letters before q_j) with rational coefficients. They hide the pairs and keep
    l_1^2 = 0 and the order of the letters."""
    degrees = [-2, -1, -1, 0, 0, -1, 0, 0, 0, 1, 1]
    start = {2: "2 q_1", 7: "- 1/3 t_1 q_3", 8: "t_1^-2 q_6", 10: "1 + t_1 + 3 q_4 q_5"}
    component = ' '.join(["b_1"] + [f"a_{j}^+ a_{j}^-" for j in range(1, len(degrees) + 1)])
    algebra = LInfinityAlgebra(link_data([component], degrees, [0], []))
    differential = {j: algebra.element(x) for j, x in start.items()}
    for _ in range(12):
        j = rng.randint(3, len(degrees))
        letters = [Letter('q', i) for i in range(1, j)] + [Letter('t', 1)]
        words = [x for x in (random_word(rng, algebra, letters) for _ in range(60))
                 if x and algebra.degree(x) == degrees[j - 1]]
        change = linear_combination((Fraction(rng.choice((-3, -1, 1, 2)), rng.choice((1, 2))), x) for x in words[:2])
        # In terms of y = q_j + change: l_1(y) = l_1(q_j) + l_1(change), and q_j = y - change everywhere else
        image = difference(algebra.letter(Letter('q', j)), change)
        boundary = with_differential(algebra, differential).l(change)
        differential[j] = linear_combination([(1, differential.get(j, {})), (1, boundary)])
        differential = {i: replace_chords(algebra, x, {j: image}) for i, x in differential.items()}
    return with_differential(algebra, differential)


class TestReduction(unittest.TestCase):
    def check(self, h):
        """The inclusion x' -> lift(x') and P are chain maps, P(lift(x')) = x', and l_1' has no removed letter, for the
        letters of every degree."""
        algebra, lifts = h.algebra, all_lifts(h)
        removed = {j for pair in h.removed_pairs for j in pair}
        self.assertEqual(set(lifts), set(range(1, algebra.n_chords + 1)) - removed)
        for j, lift in lifts.items():
            x = algebra.letter(Letter('q', j))
            differential = h.reduced_differential(x)
            self.assertEqual(replace_chords(algebra, differential, {j: {} for j in removed}), differential)
            self.assertEqual(algebra.l(lift), replace_chords(algebra, differential, lifts))
            self.assertEqual(h.project(lift), x)
        for j in range(1, algebra.n_chords + 1):
            x = algebra.letter(Letter('q', j))
            self.assertEqual(h.project(algebra.l(x)), h.reduced_differential(h.project(x)))

    def test_hidden_pairs(self):
        """In the default order of the pairs and in the reversed one, which more often starts with a pair where w is not
        0 in l_1(q_a) = u q_b + w."""
        count = Counter()
        for seed in range(40):
            algebra = hidden_pairs(random.Random(seed))
            differential = {j: algebra.l(algebra.letter(Letter('q', j))) for j in range(1, algebra.n_chords + 1)}
            for choose in (None, lambda pairs: pairs[::-1]):
                try:
                    h = DegreeZeroHomology(algebra, _choose=choose)
                except H0Refused:
                    continue
                with self.subTest(seed=seed, reversed=choose is not None):
                    self.check(h)
                a, b = h.removed_pairs[0]
                others = [x for j, x in differential.items() if j != a and replace_chords(algebra, x, {b: {}}) != x]
                count['works'] += 1
                count['w'] += len(differential[a]) > 1 and bool(others)
                count['long lift'] += any(len(lift) > 2 for lift in all_lifts(h).values())
        self.assertGreater(min(count[key] for key in ('works', 'w', 'long lift')), 10, count)

    def test_atlas_links(self):
        for name, n_pairs in (('m(L7n1)_1', 3), ('m(L9n4)_1', 3), ('L9n12_1', 6)):
            with self.subTest(link=name):
                h = DegreeZeroHomology(l_infinity_algebra(plat(name)))
                self.assertEqual(len(h.removed_pairs), n_pairs)
                self.check(h)


class TestRandomPlats(unittest.TestCase):
    def test_sample(self):
        """The sample has plats with pairs removed, with a ring that is not 0, and with a bracket that is not 0."""
        count = Counter()
        for _, h in random_h0():
            found = {'pair': bool(h.removed_pairs), 'two pairs': len(h.removed_pairs) > 1, 'ring': not h.is_zero_ring,
                     'lift': any(len(x) > 1 for x in h.lifts.values()),
                     'bracket': not all(map(h.is_zero, h.brackets.values()))}
            found['pair and ring'] = found['pair'] and found['ring']
            found['pair and bracket'] = found['pair'] and found['bracket']
            count.update(key for key, value in found.items() if value)
        for key, least in (('pair', 30), ('two pairs', 3), ('ring', 25), ('lift', 10), ('bracket', 10),
                           ('pair and ring', 10), ('pair and bracket', 4)):
            with self.subTest(key=key):
                self.assertGreaterEqual(count[key], least)

    def test_lifts(self):
        """l_1(lift(x')) = 0 and P(lift(x')) = x'."""
        for name, h in random_h0():
            for x, lift in h.lifts.items():
                with self.subTest(plat=name, generator=str(x)):
                    self.assertEqual(h.algebra.l(lift), {})
                    self.assertEqual(h.class_of(lift), h.algebra.letter(x))

    def test_projection_is_a_chain_map(self):
        """P(l_1(q_j)) = l_1'(P(q_j)) for every original letter q_j."""
        nonzero = 0
        for name, h in random_h0():
            for j in range(1, h.algebra.n_chords + 1):
                with self.subTest(plat=name, chord=j):
                    q = h.algebra.letter(Letter('q', j))
                    value = h.project(h.algebra.l(q))
                    self.assertEqual(value, h.reduced_differential(h.project(q)))
                    nonzero += bool(value) and bool(h.removed_pairs)
        self.assertGreater(nonzero, 80)

    def test_bracket_descends(self):
        """The bracket of a generator with a relation is 0 in H_0."""
        nonzero = 0
        for name, h in random_h0():
            for x in h.generators:
                for relation in h.relations:
                    with self.subTest(plat=name, x=str(x)):
                        value = h.bracket(h.algebra.letter(x), relation)
                        self.assertTrue(h.is_zero(value))
                        nonzero += bool(value) and not h.is_zero_ring
        self.assertGreater(nonzero, 30)

    def test_jacobi(self):
        nonzero = 0
        for name, h in random_h0():
            for triple in combinations(map(h.algebra.letter, h.generators), 3):
                with self.subTest(plat=name):
                    terms = [h.bracket(triple[i], h.bracket(triple[i - 2], triple[i - 1])) for i in range(3)]
                    self.assertTrue(h.is_zero(linear_combination((1, x) for x in terms)))
                    nonzero += not all(map(h.is_zero, terms))
        self.assertGreater(nonzero, 15)

    def test_boundaries(self):
        """The class of l_1(q_a m) is 0, for |q_a| = 1 and a monomial m of degree 0."""
        rng, nonzero = random.Random(1), Counter()
        for name, h in random_h0():
            for _ in range(6):
                x = random_boundary(rng, h)
                if x is None:
                    continue
                with self.subTest(plat=name):
                    value = h.class_of(x)
                    self.assertTrue(h.is_zero(value))
                    if not h.is_zero_ring:
                        nonzero['boundary'] += bool(x)
                        nonzero['polynomial'] += bool(value) and bool(h.removed_pairs)
        self.assertGreater(nonzero['boundary'], 60)
        self.assertGreater(nonzero['polynomial'], 15)

    def test_products_and_brackets_of_cycles(self):
        """For cycles x, y of degree 0, the classes of xy and l_2(x, y) are the product and the bracket of the classes.
        A cycle is a product of lifts, plus a boundary, which does not change its class."""
        rng, nonzero = random.Random(2), Counter()
        for name, h in random_h0():
            multiply = h.algebra.multiply
            for _ in range(6):
                x, y = (random_word(rng, h.algebra, list(h.generators)) for _ in range(2))
                x_cycle, y_cycle = (linear_combination([(1, original(h, z)), (1, random_boundary(rng, h) or {})])
                                    for z in (x, y))
                if not x_cycle or not y_cycle:
                    continue
                with self.subTest(plat=name):
                    self.assertTrue(h.is_zero(difference(h.class_of(x_cycle), x)))
                    product, bracket = h.class_of(multiply(x_cycle, y_cycle)), h.class_of(h.algebra.l(x_cycle, y_cycle))
                    self.assertTrue(h.is_zero(difference(product, multiply(x, y))))
                    self.assertTrue(h.is_zero(difference(bracket, h.bracket(x, y))))
                    for key, value in (('product', product), ('bracket', bracket)):
                        nonzero[key] += not h.is_zero(value)
                        nonzero[key, 'pair'] += bool(h.removed_pairs) and not h.is_zero(value)
        for key, least in (('product', 100), (('product', 'pair'), 40), ('bracket', 20), (('bracket', 'pair'), 8)):
            with self.subTest(key=key):
                self.assertGreater(nonzero[key], least)

    def test_order_of_the_pairs(self):
        """For two orders of the pairs that both work, the maps x' -> P_2(lift_1(x')) and x'' -> P_1(lift_2(x'')) pass
        check_map as an isomorphism."""
        count = Counter()
        for name, h in random_h0():
            if not h.removed_pairs:
                continue
            for seed in range(3):
                rng = random.Random(seed)
                try:
                    other = DegreeZeroHomology(h.algebra, _choose=lambda pairs: rng.sample(pairs, len(pairs)))
                except H0Refused:
                    continue
                if other.removed_pairs == h.removed_pairs:
                    continue
                with self.subTest(plat=name, pairs=(h.removed_pairs, other.removed_pairs)):
                    there = {str(x): other.class_of(lift) for x, lift in h.lifts.items()}
                    back = {str(x): h.class_of(lift) for x, lift in other.lifts.items()}
                    self.assertTrue(is_isomorphism(check_map(h, other, there, back)))
                    count['compared'] += 1
                    count['ring'] += not h.is_zero_ring
                    count['other letters'] += h.generators != other.generators
        self.assertGreater(count['compared'], 15)
        self.assertGreater(count['ring'], 5)
        self.assertGreater(count['other letters'], 5)


class TestCoverage(unittest.TestCase):
    """Which links of the data files the method covers. The Groebner basis is not computed."""

    @pytest.mark.slow
    def test_atlas(self):
        """The two-component links of the atlas with rotation numbers 0."""
        works, with_rotation_0 = [], 0
        for name in ATLAS_LINKS:
            pd = plat(name)
            if any(knot['maslov_mismatch'] for knot in pd.knots):
                continue
            with_rotation_0 += 1
            try:
                h = DegreeZeroHomology(l_infinity_algebra(pd))
            except H0Refused:
                continue
            works.append(name)
            with self.subTest(link=name):
                self.assertTrue(any(h.brackets.values()))
                self.assertGreater(len(h.relations), 0)
                self.assertNotIn('_basis', vars(h))
        self.assertEqual(with_rotation_0, 96)
        self.assertEqual(works, [
            'L2a1_1', 'L4a1_1', 'm(L6a3)_1', 'm(L7n1)_1', 'm(L9n4)_1', 'L9n12_1', 'm(L9n15)_1', 'L9n16_1',
            'm(L9n18)_1', 'L9n19_1', 'm(L11n133)_1', 'm(L11n204)_1', 'm(L11n205)_1'])

    @pytest.mark.slow
    def test_links(self):
        """links.json, without the links with 1-handles."""
        works = []
        for name, link in LINKS.items():
            if link.get('num_strands_per_handle'):
                continue
            try:
                h0(link['n_strands'], link['front_crossings'], link.get('orientation_flips'))
            except H0Refused:
                continue
            works.append(name)
        self.assertEqual(works, ['unknot', 'm3_1'])


if __name__ == "__main__":
    unittest.main()
