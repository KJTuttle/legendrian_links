"""The linearized differential for all integer augmentations at once (algebra/no_torsion.py)."""
import itertools
import math
import unittest

import sympy

from legendrian_links.algebra import DGA, Differential, no_torsion
from legendrian_links.algebra.integer_groebner import Monomials
from legendrian_links.algebra.integral import integral_augmentations
from test_integral import diagram

X, Z = sympy.symbols('x z', commutative=False)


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
