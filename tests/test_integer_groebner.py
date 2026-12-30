"""Strong Groebner bases over the integers (algebra/integer_groebner.py).

EPP is Eder, Pfister and Popescu, arXiv:1811.05736.
"""
import itertools
import math
import random
import unittest

from legendrian_links.algebra.integer_groebner import (
    MAX_DEGREE,
    Clock,
    Monomials,
    Reducer,
    StrongBasis,
    TimeIsUp,
    add_multiple,
    extended_gcd,
    gcd_polynomial,
    multiply,
    s_polynomial,
    substitute,
)

XY = Monomials(2)
NO_LIMIT = Clock()


def poly(terms, monomials=XY):
    """The polynomial {monomial: coefficient} of {exponents: coefficient}."""
    return {monomials.monomial(exponents): c for exponents, c in terms.items() if c}


def linear(a, b, c):
    """a * x + b * y + c."""
    return poly({(1, 0): a, (0, 1): b, (0, 0): c})


def contains(generators, *polynomials):
    return StrongBasis.of(generators, XY).contains_all(polynomials, NO_LIMIT)


def value(f, point, monomials=XY):
    """f at a point."""
    return sum(c * math.prod(v ** e for v, e in zip(point, monomials.exponents(m), strict=True)) for m, c in f.items())


def random_poly(rng, max_degree=2, n_terms=3, size=4):
    f = {}
    for _ in range(rng.randint(1, n_terms)):
        a = rng.randint(0, max_degree)
        add_multiple(f, poly({(a, rng.randint(0, max_degree - a)): rng.randint(-size, size)}))
    return f


class TestMonomials(unittest.TestCase):

    def test_against_exponents(self):
        """Products, quotients, multiples and the order agree with their definitions on lists of exponents."""
        def order(e):    # graded reverse lexicographic
            return sum(e), [-x for x in reversed(e)]

        rng = random.Random(1)
        for n in (0, 1, 2, 5):
            monomials = Monomials(n)
            for _ in range(300):
                e, f = ([rng.choice((0, 0, 1, 2, 7, 300)) for _ in range(n)] for _ in range(2))
                a, b = monomials.monomial(e), monomials.monomial(f)
                self.assertEqual(monomials.exponents(a), tuple(e))
                self.assertEqual(monomials.degree(a), sum(e))
                self.assertEqual(monomials.exponents(a + b), tuple(x + y for x, y in zip(e, f, strict=True)))
                self.assertEqual(monomials.divides(a, b), all(x <= y for x, y in zip(e, f, strict=True)))
                self.assertEqual(monomials.exponents(monomials.lcm(a, b)), tuple(map(max, e, f)))
                self.assertEqual(a < b, order(e) < order(f))

    def test_largest_degree(self):
        a, b = XY.monomial((MAX_DEGREE, 0)), XY.monomial((0, MAX_DEGREE))
        self.assertTrue(XY.divides(a, a))
        self.assertFalse(XY.divides(a, b) or XY.divides(b, a))
        for too_large in (lambda: XY.monomial((MAX_DEGREE, 1)), lambda: XY.lcm(a, b),
                          lambda: multiply({a: 1}, {b: 1}, XY, NO_LIMIT)):
            with self.assertRaises(OverflowError):
                too_large()
        for exponents in ((1,), (1, -1)):
            with self.assertRaises(ValueError):
                XY.monomial(exponents)


class TestPolynomials(unittest.TestCase):

    def test_values(self):
        """Sums, products and substitutions have the right values at points."""
        rng = random.Random(2)
        for _ in range(100):
            f, g = random_poly(rng), random_poly(rng)
            point = rng.randint(-5, 5), rng.randint(-5, 5)
            total = dict(f)
            add_multiple(total, g, 3, XY.monomial((1, 2)))
            self.assertEqual(value(total, point), value(f, point) + 3 * point[0] * point[1] ** 2 * value(g, point))
            self.assertEqual(value(multiply(f, g, XY, NO_LIMIT), point), value(f, point) * value(g, point))
            self.assertEqual(value(substitute(f, 0, g, XY, NO_LIMIT), point), value(f, (value(g, point), point[1])))
            self.assertNotIn(0, [*total.values(), *multiply(f, g, XY, NO_LIMIT).values()])

    def test_extended_gcd(self):
        for a, b in itertools.product(range(1, 30), repeat=2):
            g, s, t = extended_gcd(a, b)
            self.assertEqual((g, s * a + t * b), (math.gcd(a, b), g))

    def test_combinations(self):
        two_x, three_x = linear(2, 0, 0), linear(3, 0, 0)
        self.assertEqual(s_polynomial(two_x, three_x, XY), {})    # EPP, page 5
        self.assertEqual(s_polynomial(linear(2, 0, 1), linear(0, 3, 1), XY), linear(-2, 3, 0))
        self.assertEqual(s_polynomial(linear(2, 0, 1), linear(3, 0, 5), XY), linear(0, 0, -7))
        self.assertEqual(gcd_polynomial(two_x, three_x, XY), linear(1, 0, 0))    # EPP, page 5
        self.assertEqual(gcd_polynomial(two_x, linear(0, 3, 0), XY), poly({(1, 1): 1}))


class TestStrongBasis(unittest.TestCase):

    def test_by_hand(self):
        x, y, xy = linear(1, 0, 0), linear(0, 1, 0), poly({(1, 1): 1})
        self.assertTrue(contains([linear(2, 0, 0), linear(3, 0, 0)], x))    # EPP, Example 6
        self.assertTrue(contains([linear(2, 0, 1), linear(0, 2, 1)], linear(1, -1, 0)))
        self.assertTrue(contains([linear(2, 0, 0), linear(0, 3, 0)], xy))
        self.assertFalse(contains([linear(2, 0, 0), linear(0, 3, 0)], x))
        self.assertTrue(contains([linear(4, 0, 0), linear(6, 0, 0)], linear(2, 0, 0)))
        self.assertFalse(contains([linear(4, 0, 0), linear(6, 0, 0)], x))
        self.assertFalse(contains([x], x, y))    # all of them are asked for
        self.assertFalse(contains([x], y, x))
        self.assertTrue(contains([], {}))
        self.assertFalse(contains([], x))
        self.assertTrue(contains([linear(0, 0, 2), linear(0, 0, 3)], linear(0, 0, 1), xy))

    def random_ideals(self):
        rng = random.Random(3)
        for _ in range(60):
            generators = [f for f in (random_poly(rng) for _ in range(rng.randint(1, 3))) if f]
            basis = StrongBasis.of(generators, XY)
            basis.extend(NO_LIMIT)
            self.assertTrue(basis.is_complete)
            yield rng, generators, basis

    def test_random_combinations(self):
        for rng, generators, basis in self.random_ideals():
            for _ in range(5):
                combination = {}
                for g in generators:
                    add_multiple(combination, multiply(random_poly(rng), g, XY, NO_LIMIT))
                self.assertTrue(contains(generators, combination))
                self.assertEqual(basis.remainder(combination, NO_LIMIT), {})

    def test_values_mod_m(self):
        """A polynomial in the ideal is 0 mod m wherever all generators are 0 mod m."""
        n_contained = 0
        for rng, generators, basis in self.random_ideals():
            points = [(m, point) for m in range(2, 10) for point in itertools.product(range(m), repeat=2)
                      if all(value(g, point) % m == 0 for g in generators)]
            questions = [random_poly(rng) for _ in range(5)] + [linear(0, 0, c) for c in range(1, 13)]
            questions += [reducer.polynomial() for reducer in basis._elements.values()]
            for f in questions:
                if contains(generators, f):
                    n_contained += bool(f)
                    self.assertTrue(all(value(f, point) % m == 0 for m, point in points))
        self.assertGreater(n_contained, 100)

    def test_all_pairs_reduce_to_0(self):
        """EPP, Theorem 17, on the complete basis, without leaving out any pair."""
        for _, _, basis in self.random_ideals():
            elements = [reducer.polynomial() for reducer in basis._elements.values()]
            for f, g in itertools.combinations(elements, 2):
                for combination in (s_polynomial(f, g, XY), gcd_polynomial(f, g, XY)):
                    self.assertEqual(basis.remainder(combination, NO_LIMIT), {})

    def test_more_polynomials(self):
        """with_polynomials gives the sum of the ideals and leaves the first basis as it is."""
        basis = StrongBasis.of([linear(4, 0, 0)], XY)
        basis.extend(NO_LIMIT)
        larger = basis.with_polynomials([linear(6, 0, 0)])
        self.assertTrue(larger.contains_all([linear(2, 0, 0)], NO_LIMIT))
        self.assertTrue(basis.is_complete)
        self.assertFalse(basis.contains_all([linear(2, 0, 0)], NO_LIMIT))

    def test_more_polynomials_after_some_steps(self):
        """The new basis has no pairs of the old one, since these could take very long, and it has the whole ideal."""
        generators = [linear(2, 0, 1), linear(0, 2, 1), poly({(2, 0): 3, (0, 1): 5})]
        basis = StrongBasis.of(generators, XY)
        basis.extend(NO_LIMIT, new_elements=3)
        self.assertFalse(basis.is_complete)
        larger = basis.with_polynomials([linear(3, 5, 0)])
        self.assertEqual((larger._pairs, larger._elements), ([], {}))
        self.assertTrue(larger.contains_all([*generators, linear(3, 5, 0)], NO_LIMIT))

    def test_early_stop(self):
        """A yes needs only the elements found so far, and a no the complete basis."""
        x, y = linear(1, 0, 0), linear(0, 1, 0)
        generators = [x, poly({(0, 3): 2, (0, 0): 1}), poly({(1, 1): 5, (0, 2): 3, (0, 0): 1})]
        basis = StrongBasis.of(generators, XY)
        self.assertTrue(basis.contains_all([x], NO_LIMIT))
        self.assertFalse(basis.is_complete)
        self.assertFalse(basis.contains_all([y], NO_LIMIT))
        self.assertTrue(basis.is_complete)

    def test_interrupted_steps(self):
        """A basis that is interrupted many times ends up the same."""
        class ShortClock(Clock):
            """A clock that ends after a number of checks."""
            def __init__(self, checks):
                super().__init__()
                self.checks = checks

            def check(self):
                self.checks -= 1
                if self.checks < 0:
                    raise TimeIsUp

        n_interruptions = 0
        for _, generators, basis in self.random_ideals():
            interrupted = StrongBasis.of(generators, XY)
            checks = 1
            while not interrupted.is_complete:
                try:
                    interrupted.extend(ShortClock(checks))
                except TimeIsUp:
                    checks += 1
                    n_interruptions += 1
            self.assertEqual(interrupted, basis)
        self.assertGreater(n_interruptions, 100)

    def test_time_limit(self):
        with self.assertRaises(TimeIsUp):
            StrongBasis.of([linear(2, 0, 0), linear(3, 0, 0)], XY).contains_all([linear(1, 0, 0)], Clock(0))
        self.assertLessEqual(Clock(5).part(100).left(), 5)
        self.assertLessEqual(Clock().part(3).left(), 3)
        self.assertEqual(Clock().left(), math.inf)

    def test_reducer(self):
        self.assertEqual(Reducer.of(linear(-2, 1, 0)).polynomial(), linear(2, -1, 0))
