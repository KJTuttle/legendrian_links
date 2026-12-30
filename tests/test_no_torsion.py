"""The test that a knot has no torsion for any integer augmentation (algebra/no_torsion.py).

LN is Lipshitz and Ng, arXiv:2308.13482v2, and BC is Bourgeois and Connolly, arXiv:2510.22360v1.
"""
import functools
import itertools
import math
import os
import random
import subprocess
import sys
import time
import unittest
from unittest import mock

import sympy

import legendrian_links as ll
from legendrian_links.algebra import DGA, Differential, no_torsion
from legendrian_links.algebra.integer_groebner import Clock, Monomials, StrongBasis
from legendrian_links.algebra.integral import integral_augmentations
from legendrian_links.algebra.no_torsion import IDEMPOTENT, SQUARE_ZERO, NoTorsionResult
from test_grid_input import NG_PLATS
from test_integral import diagram, refused_dgas

X, Z = sympy.symbols('x z', commutative=False)

# LN, page 17 (m(3_1), m(5_1), m(7_1), 8_19) and page 18: these knots are positive. The names are those of NG_PLATS,
# with LN's names behind them.
POSITIVE = {
    'm(3_1) #1': 4,
    'm(5_1) #1': 4,
    'm(5_2) #2': 4,    # m(5_2)B
    'm(7_1) #1': 4,
    'm(7_2) #2': 4,    # m(7_2)D
    '7_3 #2': 4,    # 7_3B
    'm(7_5) #2': 4,    # m(7_5)B
    '8_19 #1': 6,
}


@functools.cache
def positive_dga(name):
    crossings = next(plat[1] for plat in NG_PLATS if plat[0] == name)
    pd = ll.PlatDiagram(POSITIVE[name], [x - 1 for x in crossings], lazy_disks=True)
    pd.set_lch(coeff_mod=0, lazy_augs=True, lazy_bilin=True)
    return pd.lch_dga


def answer(result):
    """What does not depend on the speed of the computer, if the time limit is not reached."""
    return result.status, result.degrees, result.failed_at, result.time_limit_reached


def has_torsion(dga, augmentation, degrees):
    homology = dga.integral_homology(augmentation)
    return any(homology[k].torsion for k in degrees if k in homology)


# ---- DGAs by hand ----

def hand_dga(polynomials, matrix):
    """The DGA with d(a_i) = sum of matrix[i][j] b_j and d(y_l) = polynomials[l], for polynomials in x and z. The
    degrees are 0 for x, z and a_i, -1 for b_j and 1 for y_l. The chord z is left out if nothing uses it."""
    used = set().union(*(sympy.sympify(f).free_symbols for f in [*polynomials, *itertools.chain(*matrix)]))
    b = sympy.symbols(f'b1:{len(matrix[0]) + 1}', commutative=False)
    differentials = {symbol: 0 for symbol in (X, Z) if symbol == X or symbol in used}
    gradings = dict.fromkeys(differentials, 0)
    for i, row in enumerate(matrix, 1):
        a = sympy.Symbol(f'a{i}', commutative=False)
        differentials[a] = sum(entry * b_j for entry, b_j in zip(row, b, strict=True))
        gradings[a] = 0
    for l, polynomial in enumerate(polynomials, 1):
        y = sympy.Symbol(f'y{l}', commutative=False)
        differentials[y], gradings[y] = polynomial, 1
    differentials.update(dict.fromkeys(b, 0))
    gradings.update(dict.fromkeys(b, -1))
    t = sympy.Symbol('t')
    return DGA(gradings, {g: Differential(sympy.expand(d), coeff_mod=0) for g, d in differentials.items()},
               lazy_augs=True, lazy_bilin=True, coefficient_subs={t: -1}, coefficient_gradings={t: 0})


PROVED, NO_AUGMENTATIONS = 'proved', 'no integer augmentations'
HAND_CASES = (    # number, polynomials, matrix, the answer or the size r where the test fails
    (1, (), [[X]], 1),    # x = 2 gives Z/2
    (2, (X**2 - X,), [[X]], PROVED),
    (3, (X**2,), [[X]], PROVED),
    (4, (X**3 - X**2,), [[X]], 1),    # no torsion, but the test can't see it
    (5, (2 * X + 1,), [[X]], PROVED),    # no integer augmentation, but the ring is not 0
    (6, (1,), [[X]], NO_AUGMENTATIONS),
    (7, (2, 3), [[X]], NO_AUGMENTATIONS),
    (8, (X**2 - 4,), [[X]], 1),    # x = 2 gives Z/2, and over Q the test would pass
    (9, (6 * X**2 - X,), [[X]], PROVED),
    (10, (2 * X**2, 3 * X**2), [[X]], PROVED),    # x^2 is a GCD-polynomial
    (11, (2 * X**2,), [[X]], 1),
    (12, (X * Z,), [[X, 0], [0, Z]], 1),    # I_2 = 0, and x = 2, z = 0 gives Z/2
    (13, (), [[X, 0], [0, X + 1]], 2),    # I_1 is the ring, and x = 2 gives Z/6
    (14, (X * Z - 2,), [[X, 1], [1, Z]], PROVED),    # the determinant is 1
    (15, (X * Z - 3,), [[X, 1], [1, Z]], 2),    # the determinant is 2
    (16, (X**2, Z**2), [[X, Z]], 1),    # x z is not 0
    (17, (X - 3,), [[X - 2]], PROVED),
    (18, (X**2 - Z**2 - 1,), [[X, Z], [Z, X]], PROVED),    # the determinant is 1
    (19, (X**2 - Z**2 - 3,), [[X, Z], [Z, X]], 1),    # x = 2, z = 1 gives Z/3
)


def hand_answer(expected):
    if isinstance(expected, int):
        return 'not decided', (-1,), (-1, expected), False
    return expected, (-1,), None, False


class TestDGAsByHand(unittest.TestCase):

    def test_answers(self):
        for number, polynomials, matrix, expected in HAND_CASES:
            with self.subTest(case=number):
                self.assertEqual(answer(hand_dga(polynomials, matrix).proves_no_torsion()), hand_answer(expected))

    def test_conditions(self):
        """In these cases only one of the two conditions holds."""
        for number, condition in ((2, IDEMPOTENT), (3, SQUARE_ZERO), (9, IDEMPOTENT), (10, SQUARE_ZERO)):
            _, polynomials, matrix, _ = HAND_CASES[number - 1]
            with self.subTest(case=number):
                self.assertEqual(hand_dga(polynomials, matrix).proves_no_torsion().passed, ((-1, 1, condition),))

    def test_passed_sizes(self):
        """r is the size in the whole matrix, also after a row and a column with an entry 1 are dropped."""
        for number, sizes in ((13, [(-1, 1)]), (14, [(-1, 1), (-1, 2)]), (15, [(-1, 1)]), (18, [(-1, 1), (-1, 2)])):
            _, polynomials, matrix, _ = HAND_CASES[number - 1]
            passed = hand_dga(polynomials, matrix).proves_no_torsion().passed
            with self.subTest(case=number):
                self.assertEqual([(p.degree, p.size) for p in passed], sizes)

    def test_short_turns(self):
        """The end of a turn is not an answer: with turns that start far too short the answers are the same."""
        with mock.patch.multiple(no_torsion, SHORT_SECONDS=1e-9, FIRST_TURN_SECONDS=1e-9):
            for number, polynomials, matrix, expected in HAND_CASES:
                if expected == NO_AUGMENTATIONS:
                    continue    # 'proved' is also correct if 1 = 0 is not found in the short time
                with self.subTest(case=number):
                    result = hand_dga(polynomials, matrix).proves_no_torsion(time_limit=None)
                    self.assertEqual(answer(result), hand_answer(expected))

    def test_truth_value(self):
        for number, expected in ((2, True), (1, False), (6, False)):
            _, polynomials, matrix, _ = HAND_CASES[number - 1]
            with self.subTest(case=number):
                self.assertIs(bool(hand_dga(polynomials, matrix).proves_no_torsion()), expected)
        self.assertIs(bool(NoTorsionResult('not decided', (-1,), time_limit_reached=True)), False)


# ---- the ring and the matrices ----

def substituted(polynomial, monomials, values):
    return sum(c * math.prod(v ** e for v, e in zip(values, monomials.exponents(m), strict=True))
               for m, c in polynomial.items())


class TestRingAndMatrices(unittest.TestCase):

    def test_zero_sets(self):
        """The p_y are all 0 exactly at the augmentations, on all values -1, 0 and 1."""
        for name in ('trefoil', 'T(2,5)', 'm(8_21)'):
            dga = diagram(name).lch_dga
            chords = dga.get_generators_by_grading(0)
            monomials, equations = Monomials(len(chords)), no_torsion.ring_equations(dga)
            n_zeros = 0
            for values in itertools.product((-1, 0, 1), repeat=len(chords)):
                is_zero = all(substituted(p, monomials, values) == 0 for p in equations)
                n_zeros += is_zero
                self.assertEqual(is_zero, dga.is_augmentation(dict(zip(chords, values, strict=True))))
            self.assertGreater(n_zeros, 0)

    def test_matrices(self):
        """M_k at an augmentation is the package's linearized differential."""
        for name in ('trefoil', 'T(2,5)', 'm(8_21)', 'L_1', 'L_2'):
            dga = diagram(name).lch_dga
            degrees = list(dga.gradings.values())
            monomials = Monomials(degrees.count(0))
            matrices = [no_torsion.differential_matrix(dga, k) for k in range(min(degrees) - 1, max(degrees) + 1)]
            augmentations = integral_augmentations(dga, 1, max_augmentations=60).augmentations
            self.assertTrue(augmentations)
            for augmentation in augmentations:
                left, right = dga.bilinearized_factors(dga.exact_values(augmentation))
                expected = {(y, w): c for y, column in dga._bilin_columns(left, right).items()
                            for w, c in column.items() if c}
                found = {(y, w): c for matrix in matrices for y, row in matrix.items() for w, entry in row.items()
                         if (c := substituted(entry, monomials, augmentation.values()))}
                self.assertEqual(found, expected)

    def test_m8_21_by_hand(self):
        """From d(9) = 1 - (1) - (7) - (1)(5)(7) - (3)(4)(7), d(5) = -(2)(4), d(6) = (4)(1) and d(10) = 1 + (1)(8) +
        (7)(2) + (7)(8) + (7)(2)(6)(8) + (7)(5)(1)(8). Chords are numbered from 1 here."""
        dga = diagram('m(8_21)').lch_dga
        chords = [i for i, degree in enumerate(dga.gradings.values(), 1) if degree == 0]
        self.assertEqual(chords, [1, 2, 5, 6, 7, 8])
        monomials = Monomials(6)

        def poly(terms):
            return {monomials.product_of(chords.index(i) for i in word): c for word, c in terms.items()}

        def plus(*words):
            return poly(dict.fromkeys(words, 1))

        self.assertIn(poly({(): 1, (1,): -1, (7,): -1, (1, 5, 7): -1}), no_torsion.ring_equations(dga))
        rows = {y + 1: {w + 1: entry for w, entry in row.items()}
                for y, row in no_torsion.differential_matrix(dga, -1).items()}
        self.assertEqual(rows, {1: {}, 2: {}, 5: {4: poly({(2,): -1})}, 6: {4: plus((1,))}, 7: {}, 8: {}})
        rows = {y + 1: {w + 1: entry for w, entry in row.items()}
                for y, row in no_torsion.differential_matrix(dga, 0).items()}
        self.assertEqual(list(rows), [3, 9, 10, 11])
        self.assertEqual(rows[10], {
            1: plus((8,), (5, 7, 8)),
            2: plus((7,), (6, 7, 8)),
            5: plus((1, 7, 8)),
            6: plus((2, 7, 8)),
            7: plus((2,), (8,), (2, 6, 8), (1, 5, 8)),
            8: plus((1,), (7,), (2, 6, 7), (1, 5, 7)),
        })

    def test_repeated_letter(self):
        """Every position of a letter counts: x x x + x z x has the derivatives 3 x^2 + 2 x z and x^2."""
        dga = hand_dga((X**3 + X * Z * X,), [[X]])
        monomials = Monomials(3)    # x, z and a_1
        x, z = monomials.product_of([0]), monomials.product_of([1])
        self.assertEqual(list(no_torsion.differential_matrix(dga, 0).values()),
                         [{0: {2 * x: 3, x + z: 2}, 1: {2 * x: 1}}])

    def test_minors(self):
        """The minors at a point are the determinants of the integer matrices."""
        rng = random.Random(6)
        monomials, clock = Monomials(2), Clock()
        ring = StrongBasis.of([], monomials)
        x, z = monomials.product_of([0]), monomials.product_of([1])
        for _ in range(20):
            n_rows, n_columns = rng.randint(1, 4), rng.randint(1, 4)
            matrix = {i: {j: {m: rng.randint(1, 3) for m in (x, z, 0)} for j in range(n_columns)
                          if rng.random() < 0.8} for i in range(n_rows)}
            point = rng.randint(-5, 5), rng.randint(-5, 5)
            values = sympy.Matrix(n_rows, n_columns, lambda i, j: substituted(matrix[i].get(j, {}), monomials, point))
            minors = {((), ()): {0: 1}}
            for r in range(1, min(n_rows, n_columns) + 1):
                minors = no_torsion.next_minors(matrix, minors, ring, clock)
                for rows in itertools.combinations(range(n_rows), r):
                    for columns in itertools.combinations(range(n_columns), r):
                        self.assertEqual(substituted(minors.get((rows, columns), {}), monomials, point),
                                         values.extract(rows, columns).det())


# ---- knots ----

class TestKnots(unittest.TestCase):

    def test_positive_knots(self):
        """LN, Proposition 2.9: positive knots have no torsion."""
        for name in POSITIVE:
            dga = positive_dga(name)
            with self.subTest(name=name):
                self.assertEqual(answer(dga.proves_no_torsion()), (PROVED, (-1,), None, False))
                self.assertEqual(answer(dga.proves_no_torsion(all_degrees=True)), (PROVED, (-1, 0), None, False))

    def test_no_negative_degrees(self):
        for name in ('trefoil', 'T(2,5)'):
            dga = diagram(name).lch_dga
            with self.subTest(name=name):
                self.assertEqual(dga.proves_no_torsion(), NoTorsionResult(PROVED, ()))
                self.assertEqual(answer(dga.proves_no_torsion(all_degrees=True)), (PROVED, (0,), None, False))

    def test_augmentations_of_proved_knots(self):
        for name in POSITIVE:
            dga = positive_dga(name)
            degrees = dga.proves_no_torsion(all_degrees=True).degrees
            augmentations = integral_augmentations(dga, 1, max_augmentations=60).augmentations
            self.assertTrue(augmentations)
            with self.subTest(name=name):
                self.assertFalse(any(has_torsion(dga, augmentation, degrees) for augmentation in augmentations))

    def test_knots_with_torsion(self):
        """LN, Sections 2.2.1, 2.3 and 2.5, find torsion on these knots."""
        for name, degrees, more_degrees, failed_at in (
                ('m(8_21)', (-1,), (0,), (-1, 1)),
                ('m8_21', (-1,), (0,), (-1, 1)),
                ('L_1', (-2, -1), (0, 1), (-2, 2)),
                ('L_2', (-3, -2, -1), (0, 1, 2), (-3, 2)),
                ('L_3', (-4, -3, -2, -1), (0, 3), (-4, 2)),
                ('L_4', (-5, -4, -3, -2, -1), (0, 4), (-5, 2)),
                ('L_2 # L_2', (-3, -2, -1), (0, 1, 2), (-3, 3)),
                ('11n95', (-2, -1), (0,), (-1, 7))):
            dga = diagram(name).lch_dga
            with self.subTest(name=name):
                self.assertEqual(answer(dga.proves_no_torsion()), ('not decided', degrees, failed_at, False))
                self.assertEqual(answer(dga.proves_no_torsion(all_degrees=True)),
                                 ('not decided', degrees + more_degrees, failed_at, False))

    def test_large_knots_with_torsion(self):
        """LN, Section 2.5. These can reach the time limit, and the call ends soon after it."""
        result = diagram('m(9_45)').lch_dga.proves_no_torsion(time_limit=1)
        self.assertEqual((result.status, result.degrees), ('not decided', (-1,)))
        self.assertTrue(result.failed_at == (-1, 8) or result.time_limit_reached)
        dga = diagram('11n118').lch_dga
        dga.indexed_differential_words()    # computed once, and not part of the test
        start = time.monotonic()
        result = dga.proves_no_torsion(time_limit=1)
        self.assertLess(time.monotonic() - start, 5)
        self.assertEqual((result.status, result.degrees), ('not decided', (-1,)))
        self.assertNotEqual(result.failed_at is None, not result.time_limit_reached)

    def test_no_integer_augmentations(self):
        for name in ('m10_132_v', 'm10_132_nv'):
            with self.subTest(name=name):
                self.assertEqual(diagram(name).lch_dga.proves_no_torsion().status, NO_AUGMENTATIONS)


# ---- random DGAs ----

def random_polynomial(rng):
    """Up to two terms of degree at most 2 with coefficients from -3 to 3."""
    return sum(rng.randint(-3, 3) * rng.choice((1, X, Z, X * Z, X**2, Z**2)) for _ in range(rng.randint(1, 2)))


class TestRandomDGAs(unittest.TestCase):

    def test_against_all_small_augmentations(self):
        """A proof is never wrong at the integer points with |x|, |z| <= 5. Torsion counts only in the degrees that the
        result lists, since BC's theorem is about knots, and these DGAs are not from knots."""
        rng = random.Random(5)
        n_proved_with_points = 0
        for number in range(200):
            polynomials = [random_polynomial(rng) for _ in range(rng.randint(1, 2))]
            n_rows, n_columns = rng.randint(1, 3), rng.randint(1, 2)
            matrix = [[random_polynomial(rng) for _ in range(n_columns)] for _ in range(n_rows)]
            dga = hand_dga(polynomials, matrix)
            points = [point for point in ({X: x, Z: z} for x, z in itertools.product(range(-5, 6), repeat=2))
                      if all(sympy.sympify(p).subs(point) == 0 for p in polynomials)]
            points = [{g: v for g, v in point.items() if g in dga.gradings} for point in points]
            for all_degrees in (False, True):
                result = dga.proves_no_torsion(all_degrees=all_degrees, time_limit=1)
                with self.subTest(number=number, all_degrees=all_degrees):
                    if result.status == NO_AUGMENTATIONS:
                        self.assertEqual(points, [])
                    if result:
                        self.assertFalse(any(has_torsion(dga, point, result.degrees) for point in points))
                        n_proved_with_points += bool(points)
        self.assertGreaterEqual(n_proved_with_points, 20)


# ---- limits, refusals and hash seeds ----

class TestLimitsAndRefusals(unittest.TestCase):

    def test_time_limit(self):
        for all_degrees in (False, True):
            result = positive_dga('m(5_2) #2').proves_no_torsion(all_degrees=all_degrees, time_limit=1e-9)
            self.assertEqual((result.status, result.failed_at, result.time_limit_reached), ('not decided', None, True))
            self.assertFalse(result)

    def test_wrong_time_limits(self):
        dga = diagram('trefoil').lch_dga
        for error, limits in ((ValueError, (0, -1, 0.0, math.nan, math.inf, -math.inf)),
                              (TypeError, (True, False, '1'))):
            for limit in limits:
                with self.subTest(limit=limit), self.assertRaisesRegex(error, 'time_limit'):
                    dga.proves_no_torsion(time_limit=limit)

    def test_unsupported_dgas(self):
        for message, dga in refused_dgas():
            with self.subTest(message=message), self.assertRaisesRegex(ValueError, message):
                dga.proves_no_torsion()

    def test_hash_seed(self):
        code = """if True:
            from test_integral import diagram
            from test_no_torsion import answer, positive_dga
            for dga in (positive_dga('m(5_2) #2'), positive_dga('7_3 #2'),
                        *(diagram(name).lch_dga for name in ('m(8_21)', 'L_2', '11n95', 'm10_132_v'))):
                print(answer(dga.proves_no_torsion(all_degrees=True)))"""
        paths = os.pathsep.join([os.path.dirname(os.path.abspath(__file__)), *sys.path])
        processes = [subprocess.Popen(
            [sys.executable, '-c', code], stdout=subprocess.PIPE, stderr=subprocess.DEVNULL, text=True,
            env={**os.environ, 'PYTHONHASHSEED': seed, 'PYTHONPATH': paths}) for seed in ('1', '2', '3')]
        outputs = [process.communicate()[0] for process in processes]
        self.assertEqual(outputs[0].count("('proved', "), 2)
        self.assertEqual(outputs[0].count("('not decided', "), 3)
        self.assertEqual(outputs, outputs[:1] * 3)
