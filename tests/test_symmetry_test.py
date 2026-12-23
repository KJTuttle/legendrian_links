"""The conditions on the Alexander polynomial of a periodic or freely periodic knot, and the test for a trivial symmetry
group (symmetry_test.py).

DS is Dynnikov-Shastin, arXiv:1810.06460v4, and BRW is Boyle-Rouse-Williams, arXiv:2310.01705v3. Polynomials are lists
of coefficients from power 0 up.
"""
import doctest
import random
import unittest
from itertools import product
from unittest import mock

import pytest
from sympy import Poly, Symbol, cyclotomic_poly, primerange, totient

from legendrian_links import symmetry_test
from legendrian_links.grid_diagrams import GridDiagram
from legendrian_links.grid_moves import XO
from legendrian_links.symmetry_test import (
    SymmetryReason,
    free_period_factor,
    free_period_primes,
    is_cyclotomic,
    is_knot_like,
    period_factorization,
    period_primes,
    power_residue_exclusion,
    trivial_symmetry_test,
)
from test_grid_equivalence import DS_GRIDS, diagram
from test_knot_diagrams import K1, K1_POLYNOMIAL, POLYNOMIALS, TREFOIL, coefficients
from test_plat_to_grid import LINKS, plat

FIGURE_EIGHT = [-1, 3, -1]
# BRW, Example 2.7: the condition for free period 2 holds, with the G printed there
BRW_POLYNOMIAL, BRW_FACTOR = [4, -17, 38, -51, 38, -17, 4], [2, -3, -2, 7, -2, -3, 2]


def times(*polynomials):
    result = [1]
    for f in polynomials:
        result = [sum(result[i] * f[k - i] for i in range(len(result)) if 0 <= k - i < len(f))
                  for k in range(len(result) + len(f) - 1)]
    return result


def monic_modulo(f, p):
    """f modulo p, divided by its leading coefficient and by a power of t."""
    residues = [c % p for c in f]
    while residues[-1] == 0:
        residues.pop()
    while residues[0] == 0:
        residues.pop(0)
    return [c * pow(residues[-1], -1, p) % p for c in residues]


def is_period_factorization(D, p, f, m):
    """The condition for a period, by multiplying out."""
    divides = Poly(D[::-1], Symbol('t'), domain='QQ').rem(Poly(f[::-1], Symbol('t'), domain='QQ')).is_zero
    return (divides and is_knot_like(f) and m >= 1 and m % p != 0
            and monic_modulo(times(*[f] * p, *[[1] * m] * (p - 1)), p) == monic_modulo(D, p))


def rotation_product(G, p):
    """The coefficients of t^0, t^p, t^(2p), ... in G(t) G(z t) ... G(z^(p-1) t), multiplied out in the ring Z[z]. An
    element is a list of p integers, the coefficients of 1, z, ..., z^(p-1), whose sum is 0."""
    result = [[1] + [0] * (p - 1)]
    for i in range(p):
        new = [[0] * p for _ in range(len(result) + len(G) - 1)]
        for a, element in enumerate(result):
            for b, c in enumerate(G):
                for k, x in enumerate(element):
                    new[a + b][(k + i * b) % p] += c * x
        result = new
    values = []
    for power, element in enumerate(result):
        assert len(set(element[1:])) == 1    # the coefficient is an integer
        values.append(element[0] - element[1])
        assert power % p == 0 or values[-1] == 0
    return values[::p]


def with_free_period(p, degree, size):
    """Pairs (D, G) that satisfy the condition for free period p, for every knot-like G of this even degree with
    coefficients up to size for which D(1) = 1 or -1 and D is not a product of cyclotomic polynomials."""
    pairs = []
    for half in product(range(-size, size + 1), repeat=degree // 2):
        for value in (1, -1):
            G = [*half, value - 2 * sum(half), *half[::-1]]
            if G[0] > 0:
                D = rotation_product(G, p)
                if sum(D) in (1, -1) and not all(is_cyclotomic(f) for f, _ in symmetry_test.irreducible_factors(D)):
                    pairs.append(([sum(D) * c for c in D], G))
    return pairs


class TestPeriods(unittest.TestCase):
    def test_published_polynomials(self):
        for name, primes in (('9_42', [2, 3, 5]), ('9_43', [2, 3, 5, 7]), ('9_45', [2, 3, 5]),
                             ('10_160', [2, 3, 5, 7])):
            self.assertEqual(period_primes(POLYNOMIALS[name]), primes)
            self.assertEqual([period_factorization(POLYNOMIALS[name], p) for p in primes], [None] * len(primes), name)
        self.assertEqual(period_factorization(POLYNOMIALS['10_128'], 2), ([1], 5))
        self.assertEqual(period_factorization(FIGURE_EIGHT, 2), ([1], 3))
        self.assertEqual(period_primes(K1_POLYNOMIAL), [2, 3, 5, 7, 11, 13, 17, 19])
        for p in period_primes(K1_POLYNOMIAL):
            self.assertIsNone(period_factorization(K1_POLYNOMIAL, p))

    def test_a_square_modulo_2_is_not_enough(self):
        """f must be a divisor over the integers."""
        self.assertEqual(monic_modulo(POLYNOMIALS['9_42'], 2), monic_modulo(times([1, 1, 1], [1, 1, 1]), 2))
        self.assertIsNone(period_factorization(POLYNOMIALS['9_42'], 2))

    def test_f_must_be_symmetric(self):
        """D = h(t) t^4 h(1/t) is h^2 modulo 2, but h is not symmetric."""
        h = [1, -1, -1, 1, 1]
        D = times(h, h[::-1])
        self.assertTrue(is_knot_like(D))
        self.assertEqual(sorted(symmetry_test.irreducible_factors(D)), sorted([(h, 1), (h[::-1], 1)]))
        self.assertEqual(monic_modulo(D, 2), monic_modulo(times(h, h), 2))
        self.assertIsNone(period_factorization(D, 2))

    def test_polynomials_that_allow_a_period(self):
        """D = f g with g = (f (1 + ... + t^(m-1)))^(p-1) modulo p."""
        rng = random.Random(1971)
        for p in (2, 3, 5, 7):
            for f in ([1], FIGURE_EIGHT, [1, -1, 1], [2, -5, 2], POLYNOMIALS['9_42'], [2, -3, 1, 1, 1, -3, 2]):
                for m in (1, 2, 3, 4, 5):
                    if m % p == 0:
                        continue
                    g = times(*[times(f, [1] * m)] * (p - 1))
                    half = [p * rng.randint(-2, 2) for _ in range(len(g) // 2)]
                    g = [a + b for a, b in zip(g, [*half, 0, *half[::-1]], strict=True)]
                    g[len(g) // 2] += 1 - sum(g)    # a multiple of p, as m^(p-1) = 1 modulo p
                    D = [c * sum(f) for c in times(f, g)]
                    self.assertTrue(is_knot_like(D) and is_period_factorization(D, p, f, m))
                    found = period_factorization(D, p)
                    self.assertIsNotNone(found, (p, f, m))
                    self.assertTrue(is_period_factorization(D, p, *found))

    def test_primes_above_the_degree(self):
        """p > d + 1 matters when it divides the leading coefficient."""
        D = [7, -13, 7]
        self.assertEqual(period_primes(D), [2, 3, 7])
        self.assertEqual(period_factorization(D, 7), ([1], 1))
        D = [7, 1, -15, 1, 7]
        self.assertEqual(period_primes(D), [2, 3, 5, 7])
        self.assertIsNone(period_factorization(D, 7))
        # No other prime above d + 1 is possible
        for D in (*POLYNOMIALS.values(), FIGURE_EIGHT, [7, -13, 7], K1_POLYNOMIAL):
            for p in set(primerange(len(D) + 1, 60)) - set(period_primes(D)):
                self.assertIsNone(period_factorization(D, p))


class TestFreePeriods(unittest.TestCase):
    def test_primes(self):
        for D, first, rest in ((POLYNOMIALS['9_42'], 7, 3), (POLYNOMIALS['9_43'], 7, 5), (POLYNOMIALS['9_45'], 13, 7),
                               (POLYNOMIALS['10_160'], 13, 5), (K1_POLYNOMIAL, 19, 13)):
            self.assertEqual(free_period_primes(D, rounds=1), list(primerange(first + 1)))
            self.assertEqual(free_period_primes(D), list(primerange(rest + 1)))

    def test_the_bound_is_refused_where_it_is_not_proved(self):
        with self.assertRaisesRegex(ValueError, 'at most 54, not 56'):
            free_period_primes([1, -1, *[0] * 26, 1, *[0] * 26, -1, 1])
        with self.assertRaisesRegex(ValueError, 'not cyclotomic'):
            free_period_primes([1, -1, 1])

    def test_published_polynomials(self):
        for name in ('9_42', '9_43', '9_45', '10_160'):
            for p in free_period_primes(POLYNOMIALS[name]):
                self.assertIsNone(free_period_factor(POLYNOMIALS[name], p), (name, p))
        for p in (2, 3, 5):
            self.assertIsNone(free_period_factor(K1_POLYNOMIAL, p))

    def test_g_must_be_symmetric(self):
        for D, G in ((FIGURE_EIGHT, [-1, 1, 1]), ([1, -4, 8, -11, 8, -4, 1], [-1, 0, 2, 1, -2, 0, 1])):
            self.assertTrue(symmetry_test._is_rotation_product(D, G, 2))
            self.assertIn(rotation_product(G, 2), (D, [-c for c in D]))
            self.assertIsNone(free_period_factor(D, 2))

    def test_g_must_give_the_product(self):
        """The first factor of D allows free period 2 and the second does not. G(t) G(-t) for the first is knot-like of
        the degree of D and divides D(t^2), but it is not a G for D."""
        D = times(BRW_POLYNOMIAL, POLYNOMIALS['9_43'])
        G = times(BRW_FACTOR, [-c if i % 2 else c for i, c in enumerate(BRW_FACTOR)])
        self.assertTrue(is_knot_like(D) and is_knot_like(G) and len(G) == len(D))
        self.assertIsNone(free_period_factor(D, 2))

    def test_the_rotation_product(self):
        rng = random.Random(1981)
        for p in (2, 3, 5, 7):
            for _ in range(8):
                G = [rng.randint(-3, 3) for _ in range(rng.randint(1, 6))] + [rng.choice([-2, -1, 1, 2])]
                D = rotation_product(G, p)
                for sign in (1, -1):
                    self.assertTrue(symmetry_test._is_rotation_product([sign * c for c in D], G, p))
                D[rng.randrange(len(D))] += rng.choice([-1, 1])
                self.assertFalse(symmetry_test._is_rotation_product(D, G, p))

    def test_an_example_in_print(self):
        self.assertTrue(is_knot_like(BRW_FACTOR))
        self.assertEqual(rotation_product(BRW_FACTOR, 2), BRW_POLYNOMIAL)
        found = free_period_factor(BRW_POLYNOMIAL, 2)
        self.assertTrue(is_knot_like(found) and rotation_product(found, 2) == BRW_POLYNOMIAL)
        self.assertIn(2, free_period_primes(BRW_POLYNOMIAL))
        self.assertIsNone(power_residue_exclusion(BRW_POLYNOMIAL, 2))

    def test_polynomials_that_allow_a_free_period(self):
        for p, degree, size in ((2, 4, 6), (2, 6, 3), (3, 4, 4), (3, 6, 2), (5, 4, 3), (5, 6, 1)):
            pairs = with_free_period(p, degree, size)
            self.assertTrue(pairs, (p, degree))
            for D, G in pairs[:12]:
                self.assertIn(p, free_period_primes(D), D)
                self.assertIsNone(power_residue_exclusion(D, p), D)
                found = free_period_factor(D, p)
                self.assertIsNotNone(found, (D, G, p))
                self.assertTrue(is_knot_like(found))
                self.assertIn(rotation_product(found, p), (D, [-c for c in D]))

    def test_the_leading_coefficient_must_be_a_power(self):
        self.assertIsNone(free_period_factor([2, -5, 2], 2))
        self.assertIsNone(free_period_factor([4, -9, 4], 3))

    def test_the_fast_exclusion_agrees_with_the_exact_condition(self):
        self.assertEqual([power_residue_exclusion(K1_POLYNOMIAL, p) for p in (2, 3, 5, 7, 11, 13)],
                         [7, 7, 31, 29, 199, 53])
        rng = random.Random(2310)
        excluded = 0
        for k in range(60):
            half = [rng.choice([1, 1, 4, 8]), *(rng.randint(-5, 5) for _ in range(k % 3))]
            D = [*half, 1 - 2 * sum(half), *half[::-1]]
            if all(is_cyclotomic(f) for f, _ in symmetry_test.irreducible_factors(D)):
                continue
            D = times(D, D) if k % 5 == 0 else D
            for p in (2, 3, 5):
                if power_residue_exclusion(D, p) is not None:
                    excluded += 1
                    self.assertIsNone(free_period_factor(D, p), (D, p))
        self.assertGreater(excluded, 100)


@pytest.mark.slow
def test_the_exact_condition_on_k1():
    for p in (7, 11, 13):
        assert free_period_factor(K1_POLYNOMIAL, p) is None


def test_cyclotomic_polynomials():
    t = Symbol('t')
    for n in range(1, 80):
        f = [int(c) for c in reversed(Poly(cyclotomic_poly(n, t), t).all_coeffs())]
        assert len(f) - 1 == totient(n)
        assert is_cyclotomic(f)
        assert is_cyclotomic([-c for c in f])
    lehmer = [1, 1, 0, -1, -1, -1, -1, -1, 0, 1, 1]
    for f in (lehmer, FIGURE_EIGHT, POLYNOMIALS['9_42'], K1_POLYNOMIAL, [2, -5, 2], [1, 1, 1, 2, 1, 1, 1], [-2, 1]):
        assert not is_cyclotomic(f)


# ---- the test for a trivial group ----

# The primes that the test goes through. The groups are trivial by DS, Propositions 6.1 and 6.2.
TRIVIAL = {
    '9_42 R': ((2, 3, 5), (2, 3)),
    '9_43 1R': ((2, 3, 5, 7), (2, 3, 5)),
    '9_45 1R': ((2, 3, 5), (2, 3, 5, 7)),
    '10_160 1R': ((2, 3, 5, 7), (2, 3, 5)),
}
# Three strands along a trefoil: a satellite, which is not hyperbolic
SATELLITE = XO((3, 1, 2, 6, 4, 5, 8, 9, 7, 11, 12, 10, 13, 15, 14), (11, 10, 12, 15, 13, 14, 1, 3, 2, 4, 6, 5, 8, 9, 7))


def outcome(knot, **options):
    """The answer, the name of the reason and the prime."""
    test = trivial_symmetry_test(knot, **options)
    return test.answer, test.reason.name, test.prime


def to_plat(grid):
    return plat(*diagram(grid).to_plat()[:2])


class TestTrivialSymmetry(unittest.TestCase):
    def check_trivial(self, knot, polynomial, primes):
        test = trivial_symmetry_test(knot, hyperbolic=True)
        self.assertEqual((test.answer, test.reason, test.prime), ('trivial', SymmetryReason.NO_PERIODS, None))
        self.assertEqual(coefficients(test.polynomial), polynomial)
        self.assertEqual((test.period_primes, test.free_period_primes), primes)
        without = trivial_symmetry_test(knot)
        self.assertEqual((without.answer, without.reason), ('undecided', SymmetryReason.NOT_KNOWN_HYPERBOLIC))
        self.assertEqual((without.period_primes, without.free_period_primes), primes)

    def test_knots_with_a_trivial_group(self):
        for name, primes in TRIVIAL.items():
            for knot in (diagram(DS_GRIDS[name]), to_plat(DS_GRIDS[name])):
                self.check_trivial(knot, POLYNOMIALS[name.split()[0]], primes)

    def test_without_the_fast_exclusion(self):
        """The factoring alone gives the same answers."""
        with mock.patch.object(symmetry_test, 'power_residue_exclusion', return_value=None):
            for name, primes in TRIVIAL.items():
                self.check_trivial(diagram(DS_GRIDS[name]), POLYNOMIALS[name.split()[0]], primes)

    def test_the_plats_of_the_readme(self):
        for crossings in ([1, 2, 3, 4, 2, 3, 5, 6, 0, 4, 1, 3, 0, 6, 4, 1, 0, 6, 5, 3, 2, 4, 3, 2, 1],
                          [1, 2, 3, 4, 5, 6, 4, 5, 6, 2, 5, 3, 6, 0, 5, 2, 6, 5, 4, 6, 5, 4, 3, 2, 1]):
            self.check_trivial(plat(8, crossings), POLYNOMIALS['9_42'], TRIVIAL['9_42 R'])

    def test_k1(self):
        self.check_trivial(diagram(K1), K1_POLYNOMIAL, ((2, 3, 5, 7, 11, 13, 17, 19), (2, 3, 5, 7, 11, 13)))

    def test_a_trivial_group_that_is_not_found(self):
        for hyperbolic in (False, True):
            for knot in (diagram(DS_GRIDS['10_128 1R']), to_plat(DS_GRIDS['10_128 1R'])):
                test = trivial_symmetry_test(knot, hyperbolic=hyperbolic)
                self.assertEqual((test.answer, test.reason, test.prime), ('undecided', SymmetryReason.PERIOD, 2))
                self.assertEqual((test.period_primes, test.free_period_primes), ((2,), ()))    # it stops at once

    def test_two_bridge_knots(self):
        """They have a period 2, so the group is not trivial."""
        for name in ('4_1', 'm5_2_1', '6_1', 'm6_1_2'):
            knot = plat(LINKS[name]['n_strands'], LINKS[name]['front_crossings'])
            for hyperbolic in (False, True):
                self.assertEqual(outcome(knot, hyperbolic=hyperbolic), ('undecided', 'PERIOD', 2), name)

    def test_torus_knots_and_the_unknot(self):
        for knot in (plat(2, []), diagram(TREFOIL), plat(4, [1, 1, 1]), plat(4, [1] * 5)):
            for hyperbolic in (False, True):
                self.assertEqual(outcome(knot, hyperbolic=hyperbolic), ('undecided', 'CYCLOTOMIC', None))

    def test_why_the_knot_must_be_known_to_be_hyperbolic(self):
        for knot in (diagram(SATELLITE), to_plat(SATELLITE)):
            self.assertEqual(outcome(knot), ('undecided', 'NOT_KNOWN_HYPERBOLIC', None))

    def test_translations_reverse_and_mirror_image(self):
        rng = random.Random(6)
        for name in (*TRIVIAL, '10_128 1R'):
            grid = DS_GRIDS[name]
            n = len(grid.X)
            expected = trivial_symmetry_test(diagram(grid), hyperbolic=True)
            columns, rows = rng.randrange(1, n), rng.randrange(1, n)
            translated = XO(*(tuple((r - 1 + rows) % n + 1 for r in side[columns:] + side[:columns]) for side in grid))
            for other in (translated, XO(grid.O, grid.X), XO(grid.X[::-1], grid.O[::-1])):
                self.assertEqual(trivial_symmetry_test(diagram(other), hyperbolic=True), expected)

    def test_a_polynomial_that_allows_a_free_period(self):
        polynomial = dict(enumerate(BRW_POLYNOMIAL))
        with mock.patch.object(symmetry_test, 'alexander_polynomial', return_value=polynomial):
            for hyperbolic in (False, True):
                test = trivial_symmetry_test(diagram(TREFOIL), hyperbolic=hyperbolic)
                self.assertEqual((test.answer, test.reason, test.prime), ('undecided', SymmetryReason.FREE_PERIOD, 2))
                self.assertEqual((test.period_primes, test.free_period_primes), ((2, 3, 5, 7), (2,)))

    def test_the_degree(self):
        """The bound is 54, and the step comes before the periods."""
        for degree, reason in ((54, 'PERIOD'), (56, 'DEGREE')):
            polynomial = {0: 2, degree // 2: -3, degree: 2}    # a power of t modulo 2
            with mock.patch.object(symmetry_test, 'alexander_polynomial', return_value=polynomial):
                self.assertEqual(outcome(diagram(TREFOIL), hyperbolic=True)[:2], ('undecided', reason))

    def test_refusals(self):
        with self.assertRaisesRegex(ValueError, 'this grid has 2 components'):
            trivial_symmetry_test(GridDiagram.from_xo([1, 2, 3, 4], [3, 4, 1, 2]))
        with self.assertRaisesRegex(ValueError, 'this plat has 2 components'):
            trivial_symmetry_test(plat(4, [1, 1]), hyperbolic=True)
        with self.assertRaisesRegex(ValueError, '1-handles'):
            trivial_symmetry_test(plat(2, [], num_one_handle=1, num_strands_per_handle=[2]))
        with self.assertRaisesRegex(TypeError, 'Expected a GridDiagram or a PlatDiagram'):
            trivial_symmetry_test(DS_GRIDS['9_42 R'])
        for wrong in (None, 1, 'no', [1, 2]):
            with self.assertRaisesRegex(TypeError, 'hyperbolic must be True or False'):
                trivial_symmetry_test(diagram(TREFOIL), hyperbolic=wrong)
        with self.assertRaises(TypeError):
            trivial_symmetry_test(diagram(TREFOIL), True)


def test_docstrings():
    result = doctest.testmod(symmetry_test)
    assert result.attempted and not result.failed
