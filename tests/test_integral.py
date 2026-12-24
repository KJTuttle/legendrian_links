"""Homology over the integers with its torsion (algebra/integral.py).

LN is Lipshitz and Ng, arXiv:2308.13482v2, and BC is Bourgeois and Connolly, arXiv:2510.22360v1.
"""
import doctest
import itertools
import math
import random
import unittest

import numpy as np
import sympy
from sympy.polys.matrices import DomainMatrix
from sympy.polys.matrices.normalforms import invariant_factors as sympy_invariant_factors

from legendrian_links.algebra import integral
from legendrian_links.algebra.integral import AbelianGroup, divisibility_chain, homology_groups, invariant_factors
from legendrian_links.surgery.sparse_rank import SparseMatrix, rank_exact, rank_mod_p

BIG = 10 ** 30


def group(rank, *torsion):
    """Z^rank + Z/n for each n in torsion."""
    return AbelianGroup(rank, torsion)


# ---- the invariant factors ----

def sparse(rows, n_columns=None):
    """The SparseMatrix with these rows, which keeps the zeros as entries."""
    n_columns = len(rows[0]) if n_columns is None else n_columns
    return SparseMatrix([{i: row[j] for i, row in enumerate(rows)} for j in range(n_columns)], len(rows))


def diagonal(*entries):
    """The rows of a diagonal matrix."""
    return [[entry if i == j else 0 for j in range(len(entries))] for i, entry in enumerate(entries)]


def product(a, b):
    """The product of two matrices of Python integers."""
    return [[sum(x * y for x, y in zip(row, column, strict=True)) for column in zip(*b, strict=True)] for row in a]


def random_unimodular(n, rng):
    """A product of random row operations, so its determinant is 1 or -1."""
    rows = diagonal(*[rng.choice((1, -1)) for _ in range(n)])
    for _ in range(4 * n):
        i, j = rng.sample(range(n), 2)
        c = rng.randint(-2, 2)
        rows[i] = [x + c * y for x, y in zip(rows[i], rows[j], strict=True)]
    rng.shuffle(rows)
    return rows


def factors_from_minors(rows):
    """The nonzero invariant factors as quotients of the gcds of the k x k minors."""
    factors, last = [], 1
    for k in range(1, min(len(rows), len(rows[0])) + 1):
        minors = [int(sympy.Matrix([[rows[i][j] for j in columns] for i in chosen]).det())
                  for chosen in itertools.combinations(range(len(rows)), k)
                  for columns in itertools.combinations(range(len(rows[0])), k)]
        divisor = math.gcd(*minors)
        if not divisor:
            break
        factors.append(divisor // last)
        last = divisor
    return tuple(factors)


def factors_from_sympy(rows):
    """The nonzero invariant factors from sympy."""
    matrix = DomainMatrix([[sympy.ZZ(x) for x in row] for row in rows], (len(rows), len(rows[0])), sympy.ZZ)
    return tuple(abs(int(f)) for f in sympy_invariant_factors(matrix) if f)


def random_rows(rng, n_rows, n_columns, density=1.0, size=4):
    return [[rng.randint(-size, size) if rng.random() < density else 0 for _ in range(n_columns)]
            for _ in range(n_rows)]


class TestInvariantFactors(unittest.TestCase):

    def test_diagonal(self):
        for entries, expected in (((2, 3), (1, 6)), ((4, 6), (2, 12)), ((-1, 0, -3), (1, 3)), ((4, 6, 10), (2, 2, 60)),
                                  ((0, 5), (5,)), ((-2,), (2,)), ((BIG, 0, 6), (2, 3 * BIG))):
            with self.subTest(entries=entries):
                self.assertEqual(invariant_factors(sparse(diagonal(*entries))), expected)

    def test_known_matrix(self):
        self.assertEqual(invariant_factors(sparse([[2, 4, 4], [-6, 6, 12], [10, -4, -16]])), (2, 6, 12))

    def test_zero_and_empty(self):
        self.assertEqual(invariant_factors(sparse([[0, 0, 0], [0, 0, 0]])), ())
        self.assertEqual(invariant_factors(SparseMatrix([], 3)), ())
        self.assertEqual(invariant_factors(SparseMatrix([{}, {}], 0)), ())
        self.assertEqual(invariant_factors(SparseMatrix([], 0)), ())

    def test_minors_and_sympy(self):
        rng = random.Random(1)
        for _ in range(60):
            rows = random_rows(rng, rng.randint(1, 4), rng.randint(1, 4), rng.choice((0.4, 0.7, 1)), 6)
            with self.subTest(rows=rows):
                found = invariant_factors(sparse(rows))
                self.assertEqual(found, factors_from_minors(rows))
                self.assertEqual(found, factors_from_sympy(rows))

    def test_sympy_on_larger_matrices(self):
        rng = random.Random(2)
        for _ in range(40):
            rows = random_rows(rng, rng.randint(5, 12), rng.randint(5, 12), 0.3)
            self.assertEqual(invariant_factors(sparse(rows)), factors_from_sympy(rows))

    def test_product_with_unimodular_matrices(self):
        rng = random.Random(3)
        for entries in ((1, 1, 2, 6, 0), (3, 3, 9, 9, 18), (1, 2, 2, BIG, 7 * BIG), (1, 0, 0, 0, 0)):
            for _ in range(5):
                rows = product(product(random_unimodular(5, rng), diagonal(*entries)), random_unimodular(5, rng))
                self.assertEqual(invariant_factors(sparse(rows)), tuple(x for x in entries if x))

    def test_large_entries(self):
        rng = random.Random(4)
        for _ in range(10):
            rows = random_rows(rng, 3, 3, size=BIG)
            self.assertEqual(invariant_factors(sparse(rows)), factors_from_minors(rows))

    def test_large_sparse_matrix(self):
        """100 x 100 matrices: the rank, and the ranks over fields, which count the factors that p does not divide."""
        rng = random.Random(5)
        for density in (0.03, 0.05, 0.1):
            matrix = sparse(random_rows(rng, 100, 100, density, 3))
            matrix.columns = [{i: v for i, v in column.items() if v} for column in matrix.columns]
            factors = invariant_factors(matrix)
            self.assertEqual(len(factors), rank_exact(matrix))
            for p in (2, 3, 5):
                self.assertEqual(sum(1 for f in factors if f % p), rank_mod_p(matrix, p))

    def test_python_integers(self):
        """Other integers are turned into Python integers, so that they cannot overflow, and the matrix stays."""
        matrix = SparseMatrix([{0: np.int64(2 ** 62), 1: sympy.Integer(3)}, {0: 5, 1: np.int64(2 ** 62)}], 2)
        columns = [dict(column) for column in matrix.columns]
        factors = invariant_factors(matrix)
        self.assertEqual(factors, (1, 2 ** 124 - 15))
        self.assertTrue(all(type(f) is int for f in factors))
        self.assertEqual(matrix.columns, columns)
        for entry in (0.5, 2.0, sympy.Rational(1, 2)):
            with self.assertRaises(TypeError):
                invariant_factors(SparseMatrix([{0: entry}], 1))


class TestDivisibilityChain(unittest.TestCase):

    def test_values(self):
        for numbers, expected in (((), ()), ((5,), (5,)), ((2, 3), (1, 6)), ((4, 6), (2, 12)), ((4, 6, 10), (2, 2, 60)),
                                  ((12, 1, 18, 1), (1, 1, 6, 36)), ((6, 10, 15), (1, 30, 30)), ((8, 4, 2), (2, 4, 8)),
                                  ((2 * BIG, 3), (1, 6 * BIG))):
            for order in itertools.permutations(numbers):
                self.assertEqual(divisibility_chain(order), expected)

    def test_same_group(self):
        """The group has the same number of elements killed by m before and after, for every m."""
        rng = random.Random(6)
        for _ in range(100):
            numbers = [rng.randint(1, 60) for _ in range(rng.randint(1, 5))]
            chain = divisibility_chain(numbers)
            self.assertTrue(all(b % a == 0 for a, b in itertools.pairwise(chain)))
            for m in range(1, 61):
                self.assertEqual(math.prod(math.gcd(m, x) for x in chain), math.prod(math.gcd(m, x) for x in numbers))


# ---- groups and the homology of a complex ----

class TestAbelianGroup(unittest.TestCase):

    def test_printing(self):
        for value, text in ((group(0), '0'), (group(1), 'Z'), (group(2), 'Z^2'), (group(2, 3), 'Z^2 + Z/3'),
                            (group(0, 2, 12), 'Z/2 + Z/12'), (group(1, BIG), f'Z + Z/{BIG}')):
            self.assertEqual(str(value), text)
            self.assertEqual(repr(value), text)

    def test_equality(self):
        self.assertEqual({group(1, 2, 4): 'a'}[AbelianGroup(1, (2, 4))], 'a')
        self.assertEqual(len({group(0, 2, 2), group(0, 4), group(1, 4), group(0, 2)}), 4)

    def test_refusals(self):
        for rank, torsion in ((-1, ()), (0, (1,)), (0, (0,)), (0, (-2,)), (0, (2, 3)), (0, (4, 2))):
            with self.subTest(rank=rank, torsion=torsion), self.assertRaises(ValueError):
                AbelianGroup(rank, torsion)
        for rank, torsion in ((1.0, ()), (True, ()), (np.int64(1), ()), (0, [2]), (0, (2.0,)),
                              (0, (sympy.Integer(2),))):
            with self.subTest(rank=rank, torsion=torsion), self.assertRaises(TypeError):
                AbelianGroup(rank, torsion)


class TestHomologyGroups(unittest.TestCase):

    def test_torsion_degree(self):
        """The projective plane: d of the 2-cell is twice the 1-cell, so the torsion is in degree 1. Its dual has it in
        degree -2."""
        self.assertEqual(homology_groups({0: 0, 1: 1, 2: 2}, {2: {1: 2}}), {0: group(1), 1: group(0, 2)})
        self.assertEqual(homology_groups({0: 0, 1: -1, 2: -2}, {1: {2: 2}}), {0: group(1), -2: group(0, 2)})

    def test_empty_degrees(self):
        self.assertEqual(homology_groups({}, {}), {})
        self.assertEqual(homology_groups({0: 5}, {}), {5: group(1)})
        self.assertEqual(homology_groups({0: 2, 1: 0, 2: 0}, {}), {2: group(1), 0: group(2)})
        self.assertEqual(homology_groups({0: 3, 1: 2, 2: 0, 3: -1}, {0: {1: -6}, 2: {3: 1}}), {2: group(0, 6)})

    def test_order_of_the_degrees(self):
        self.assertEqual(list(homology_groups({0: -1, 1: 2, 2: 0}, {})), [2, 0, -1])

    def test_cancelled_entries(self):
        self.assertEqual(homology_groups({0: 1, 1: 0}, {0: {1: 0}}), {1: group(1), 0: group(1)})

    def test_refusals(self):
        with self.assertRaisesRegex(ValueError, 'square'):
            homology_groups({0: 2, 1: 1, 2: 0}, {0: {1: 2}, 1: {2: 3}})
        for target in (0, 1, 2):    # degrees 2, 1 and -1, from degree 1
            with self.assertRaisesRegex(ValueError, 'degree'):
                homology_groups({0: 2, 1: 1, 2: -1, 3: 1}, {3: {target: 1}})


class TestDocstrings(unittest.TestCase):

    def test_examples(self):
        result = doctest.testmod(integral)
        self.assertGreater(result.attempted, 0)
        self.assertEqual(result.failed, 0)


if __name__ == "__main__":
    unittest.main()
