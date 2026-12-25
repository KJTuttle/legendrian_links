"""Homology over the integers with its torsion (algebra/integral.py).

LN is Lipshitz and Ng, arXiv:2308.13482v2, and BC is Bourgeois and Connolly, arXiv:2510.22360v1.
"""
import doctest
import functools
import itertools
import math
import os
import random
import subprocess
import sys
import unittest

import numpy as np
import pytest
import sympy
from sympy.polys.matrices import DomainMatrix
from sympy.polys.matrices.normalforms import invariant_factors as sympy_invariant_factors

import legendrian_links as ll
from helpers import generators_by_index
from legendrian_links.algebra import DGA, Differential, integral
from legendrian_links.algebra.homotopy import homology_dimensions
from legendrian_links.algebra.integral import (
    AbelianGroup,
    divisibility_chain,
    homology_groups,
    integral_augmentations,
    invariant_factors,
)
from legendrian_links.surgery.sparse_rank import SparseMatrix, rank_exact, rank_mod_p
from test_plat_to_grid import LINKS

BIG = 10 ** 30


def family(k):
    """A plat of the knot of LN, Section 2.3, for k >= 1."""
    crossings = [1, 3, 2, 2, 1, 1, 3]
    for i in range(k):
        crossings += [5 + 2 * i, 6 + 2 * i, 4 + 2 * i, 5 + 2 * i]
    return 6 + 2 * k, crossings + list(range(3, 2 * k + 4, 2))


PLATS = {
    'trefoil': (4, [1, 1, 1]),
    'T(2,5)': (4, [1] * 5),
    'm(8_21)': (6, [1, 3, 2, 2, 1, 3, 1, 3]),    # LN, Figure 1
    **{f'L_{k}': family(k) for k in (1, 2, 3, 4)},
    'L_2 # L_2': (20, [9] + family(2)[1] + [x + 10 for x in family(2)[1]]),
    'm(9_45)': (8, [1, 2, 0, 3, 4, 2, 3, 1, 2, 4, 0, 5, 6, 4, 5, 3, 4, 2, 3, 1, 2, 4, 5, 3, 2, 0, 1, 5, 4, 6, 5, 3, 4,
                    2, 1, 4, 3]),
    '11n95': (8, [1, 2, 0, 3, 4, 2, 3, 1, 2, 0, 5, 6, 4, 5, 3, 4, 2, 3, 1, 2, 6, 4, 3, 5, 2, 0, 3, 2, 5, 4, 6, 5, 3, 2,
                  1]),
    '11n118': (6, [1, 2, 3, 4, 2, 3, 0, 4, 0, 1, 3, 2, 0, 4, 2, 1, 3, 3, 2, 4, 3, 1]),
    **{name: (link['n_strands'], link['front_crossings']) for name, link in LINKS.items()},
}


@functools.cache
def diagram(name, coeff_mod=0):
    """The PlatDiagram of a name of PLATS, with its LCH DGA over Z/coeff_mod and no disks."""
    pd = ll.PlatDiagram(*PLATS[name], lazy_disks=True)
    pd.set_lch(coeff_mod=coeff_mod, lazy_augs=True, lazy_bilin=True)
    return pd


def values(name, by_number):
    """An augmentation from its values {chord number: value}."""
    generators = generators_by_index(diagram(name))
    return {generators[i]: value for i, value in by_number.items()}


def homology(name, *by_number):
    """The homology over Z for one augmentation or two, given by chord numbers."""
    return diagram(name).lch_dga.integral_homology(*(values(name, v) for v in by_number))


def family_augmentation(k, n):
    """The augmentation e_n of L_k by chord numbers."""
    last = len(family(k)[1]) - k
    return {1: n, 5: -1, 6: 1, **{last + i: (-1) ** (i + 1) for i in range(k + 1)}}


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
        for columns in ({0: {5: 1}}, {5: {0: 1}}):
            with self.assertRaisesRegex(ValueError, 'Generator 5 is in the differential but has no degree'):
                homology_groups({0: 1, 1: 0}, columns)
        for target in (0, 1, 2):    # degrees 2, 1 and -1, from degree 1
            with self.assertRaisesRegex(ValueError, 'degree'):
                homology_groups({0: 2, 1: 1, 2: -1, 3: 1}, {3: {target: 1}})


# ---- the homology of augmentations ----

class TestPublishedHomology(unittest.TestCase):

    def test_trefoil(self):
        """BC, Section 3.2, Example 4.1 and p. 15, where the three crossings have the other sign."""
        first = {1: 1}
        for n in (2, -3, 6, BIG, 1, 0):
            second = {1: 1, 2: n}
            with self.subTest(n=n):
                self.assertEqual(homology('trefoil', second), {1: group(1), 0: group(2)})
                self.assertEqual(homology('trefoil', second, second), {1: group(1), 0: group(2)})
                self.assertEqual(homology('trefoil', {3: 1}, second), {0: group(1)})
                expected = {0: group(1, abs(n))} if abs(n) > 1 else {0: group(1)}
                self.assertEqual(homology('trefoil', first, second), expected if n else {1: group(1), 0: group(2)})

    def test_order_of_the_letters(self):
        """By hand: d4 = 1 - x1 - x3 - x1 x2 x3 and d5 = 1 - x1 - x3 - x3 x2 x1. For e1 = {1: 1, 2: 5} and e2 = {3: 1},
        x1 x2 x3 gives e1(x1) e2(x3) x2 + e1(x1 x2) x3 = x2 + 5 x3 and x3 x2 x1 gives 0, so d4 goes to -x1 - x2 - 6 x3
        and d5 to -x1 - x3. With e1 and e2 exchanged it is d5 that has the three terms."""
        dga, generators = diagram('trefoil').lch_dga, generators_by_index(diagram('trefoil'))
        number = {x: i for i, g in generators.items() for x, h in enumerate(dga.gradings) if g == h}
        for pair, larger, smaller in ((({1: 1, 2: 5}, {3: 1}), 4, 5), (({3: 1}, {1: 1, 2: 5}), 5, 4)):
            left, _ = dga.bilinearized_factors(dga.exact_values(values('trefoil', pair[0])))
            _, right = dga.bilinearized_factors(dga.exact_values(values('trefoil', pair[1])))
            columns = {number[g]: {number[x]: c for x, c in column.items() if c}
                       for g, column in dga._bilin_columns(left, right).items()}
            self.assertEqual(columns, {larger: {1: -1, 2: -1, 3: -6}, smaller: {1: -1, 3: -1}})

    def test_m8_21(self):
        """LN, Section 2.2.1."""
        for n in (1, -2, 4, 6, BIG):
            torsion = () if n == 1 else (abs(n),)
            expected = {1: group(1), 0: group(2, *torsion), -1: group(0, *torsion)}
            self.assertEqual(homology('m(8_21)', {1: n, 5: -1, 7: 1, 8: -1}),
                             {k: g for k, g in expected.items() if g != group(0)})
        self.assertEqual(homology('m(8_21)', {5: -1, 7: 1, 8: -1}), {1: group(2), 0: group(4), -1: group(1)})

    def test_family(self):
        """LN, Section 2.3.1."""
        for k, n in itertools.product((1, 2, 3, 4), (2, -3, 7, BIG)):
            torsion = group(0, abs(n))
            expected = ({1: group(1, abs(n)), 0: group(2), -2: torsion} if k == 1
                        else {1: group(1), 0: group(2), k: torsion, -k - 1: torsion})
            with self.subTest(k=k, n=n):
                self.assertEqual(diagram(f'L_{k}').knots[0]['tb'], 1)
                self.assertEqual(homology(f'L_{k}', family_augmentation(k, n)), expected)

    def test_order_of_the_augmentations(self):
        e_5, e_1 = family_augmentation(1, 5), family_augmentation(1, 1)
        self.assertEqual(homology('L_1', e_5, e_1), {1: group(0, 5), 0: group(1, 4)})
        self.assertEqual(homology('L_1', e_1, e_5), {0: group(1, 4), -2: group(0, 5)})

    def test_connected_sum(self):
        """LN, Section 2.3.1, the proof of Proposition 1.2: degrees 2 and -3 are the sums of those of the two parts."""
        self.assertEqual(diagram('L_2 # L_2').knots[0]['tb'], 3)

        def summed(m, n):
            return homology('L_2 # L_2', {1: -1, **{i + 1: v for i, v in family_augmentation(2, m).items()},
                                          **{i + 19: v for i, v in family_augmentation(2, n).items()}})

        for m, n, torsion in ((2, 3, (6,)), (2, 2, (2, 2)), (4, 6, (2, 12))):
            self.assertEqual(summed(m, n), {2: group(0, *torsion), 1: group(1), 0: group(4), -3: group(0, *torsion)})
        self.assertEqual(summed(0, 4), {3: group(1), 2: group(1, 4), 1: group(1), 0: group(4), -2: group(1),
                                        -3: group(1, 4)})

    def test_other_knots_with_torsion(self):
        """LN, Section 2.5, says that these knots have torsion."""
        for name, by_number, rank, n in (
                ('m(9_45)', {2: -1, 3: 1, 10: -1, 23: -1, 26: 1, 30: 1, 32: -1, 36: 1}, 2, 3),
                ('11n95', {2: 1, 21: 1, 23: 1, 26: -1, 27: 1, 34: -1}, 4, 2),
                ('11n118', {4: 1, 9: 1, 11: -1, 14: -1, 16: -1}, 4, 2)):
            with self.subTest(name=name):
                self.assertEqual(homology(name, by_number), {1: group(1), 0: group(rank, n), -1: group(0, n)})


# ---- the check of an augmentation ----

def is_augmentation_by_substitution(dga, aug):
    """is_augmentation for values on the chords of degree 0, by substitution in the sympy differentials."""
    at = {g: sympy.Integer(aug.get(g, 0)) for g in dga.gradings}
    images = [sympy.sympify(d.expression).subs(at) for d in dga.specialized_differentials.values()]
    return all(image % dga.coeff_mod == 0 if dga.coeff_mod else image == 0 for image in images)


class TestIsAugmentation(unittest.TestCase):

    def check(self, dga):
        """Every augmentation that the solver lists passes. With one value changed, the answer is that of a direct
        substitution. Returns how many of the changed ones are not augmentations."""
        dga.set_augmentations()
        self.assertTrue(dga.augmentations)
        rng = random.Random(7)
        failures = 0
        for aug in rng.sample(dga.augmentations, min(20, len(dga.augmentations))):
            self.assertTrue(dga.is_augmentation(aug))
            g = rng.choice(list(aug))
            changed = {**aug, g: aug[g] + rng.randint(1, max(1, dga.coeff_mod - 1))}
            self.assertEqual(dga.is_augmentation(changed), is_augmentation_by_substitution(dga, changed))
            failures += not dga.is_augmentation(changed)
        return failures

    def test_solver(self):
        failures = sum(self.check(diagram(name, p).lch_dga) for name, p in itertools.product(
            ('trefoil', 'm(8_21)', '4_1', 'K9_46', 'L_1'), (2, 3, 5)))
        self.assertGreater(failures, 30)
        self.assertGreater(self.check(diagram('polyfillable', 3).lch_dga), 0)    # a link with two components

    def test_gradings_mod_2(self):
        """The chords of L_1 of degree 2 and -2 have degree 0 mod 2, so there are more augmentations."""
        dga = diagram('L_1', 3).lch_dga
        folded = DGA(dga.gradings, dga.differentials, coeff_mod=3, grading_mod=2, lazy_augs=True, lazy_bilin=True,
                     coefficient_subs=dga.coefficient_subs)
        self.assertGreater(self.check(folded), 0)
        for aug in folded.augmentations:
            nonzero_degree = any(value and dga.gradings[g] for g, value in aug.items())
            self.assertEqual(dga.is_augmentation(aug), not nonzero_degree)
        self.assertFalse(all(dga.is_augmentation(aug) for aug in folded.augmentations))

    def test_constant_term(self):
        """The zero map is not an augmentation of the trefoil, as d of a right cusp has the constant term 1."""
        for p in (0, 2, 3):
            self.assertFalse(diagram('trefoil', p).lch_dga.is_augmentation({}))
        self.assertTrue(diagram('unknot').lch_dga.is_augmentation({}))

    def test_values(self):
        dga, x = diagram('trefoil').lch_dga, generators_by_index(diagram('trefoil'))
        self.assertTrue(dga.is_augmentation({x[1]: 1}))
        self.assertTrue(dga.is_augmentation({x[1]: sympy.Integer(1), x[2]: np.int64(4), x[4]: 0}))
        self.assertTrue(dga.is_augmentation({x[1]: 1, x[2]: BIG}))
        self.assertFalse(dga.is_augmentation({x[1]: 1, x[3]: 1}))
        self.assertFalse(dga.is_augmentation({x[1]: 1, x[4]: 1}))    # nonzero in degree 1
        self.assertTrue(diagram('trefoil', 3).lch_dga.is_augmentation({x[1]: -2, x[4]: 3}))    # 3 = 0 in F_3

    def test_refused_keys_and_values(self):
        for p in (0, 3):
            dga, x = diagram('trefoil', p).lch_dga, generators_by_index(diagram('trefoil'))
            for value in (sympy.Rational(1, 2), 0.5, 2.0, sympy.Float(2.0), None, '1'):
                with self.assertRaisesRegex(ValueError, 'not an integer'):
                    dga.is_augmentation({x[1]: value})
            for key in (1, sympy.Symbol(x[1].name, commutative=True), x[1].name, *dga.coefficient_subs):
                with self.assertRaisesRegex(ValueError, 'not a generator'):
                    dga.is_augmentation({key: 1})


class TestHomologyRefusals(unittest.TestCase):

    def test_not_an_augmentation(self):
        good, bad = values('m(8_21)', {1: 5, 5: -1, 7: 1, 8: -1}), values('m(8_21)', {1: 5})
        dga = diagram('m(8_21)').lch_dga
        with self.assertRaisesRegex(ValueError, r'aug_1 is not an augmentation: the differential of \{9\}'):
            dga.integral_homology(bad)
        with self.assertRaisesRegex(ValueError, r'aug_1 is not an augmentation: the differential of \{9\}'):
            dga.integral_homology(bad, good)
        with self.assertRaisesRegex(ValueError, r'aug_2 is not an augmentation: the differential of \{9\}'):
            dga.integral_homology(good, bad)
        with self.assertRaisesRegex(ValueError, r'aug_1 is not an augmentation: the value on \{4\} is 2'):
            homology('trefoil', {1: 1, 4: 2})

    def test_keys_and_values(self):
        dga, x = diagram('trefoil').lch_dga, generators_by_index(diagram('trefoil'))
        for value in (sympy.Rational(1, 2), 0.5, 2.0):
            for pair in (({x[1]: 1, x[2]: value},), ({x[1]: 1}, {x[1]: 1, x[2]: value})):
                with self.assertRaisesRegex(ValueError, 'not an integer'):
                    dga.integral_homology(*pair)
        with self.assertRaisesRegex(ValueError, 'not a generator'):
            dga.integral_homology({x[1]: 1, 1: 0})


def refused_dgas():
    """(message, DGA) for each kind of DGA that integral_homology refuses."""
    def lch(pd, **options):
        pd.set_lch(**{'coeff_mod': 0, 'lazy_augs': True, 'lazy_bilin': True, **options})
        return pd.lch_dga

    trefoil = diagram('trefoil').lch_dga

    def changed(**options):
        return DGA(**{'gradings': trefoil.gradings, 'differentials': trefoil.differentials, 'lazy_augs': True,
                      'lazy_bilin': True, 'coefficient_subs': trefoil.coefficient_subs,
                      'coefficient_gradings': trefoil.coefficient_gradings, **options})

    x = sympy.Symbol('x', commutative=False)
    plat = functools.partial(ll.PlatDiagram, lazy_disks=True)
    return (
        ('over Z/2', lch(plat(4, [1, 1, 1]), coeff_mod=2)),
        ('grading_mod 2', changed(grading_mod=2)),
        ('non-commutative', changed(commutative=True)),
        ('1-handles', lch(ll.PlatDiagram(2, [], num_strands_per_handle=[2]))),
        ('need not send every t_j to -1', lch(plat(4, [1, 1]))),
        ('rotation number 0', lch(plat(4, [0, 1]))),
        ('t_0 = 1', lch(plat(4, [1, 1, 1]), t_values=(1,))),
        ('t_0 = None', changed(coefficient_subs=None)),
        ('not None', changed(coefficient_gradings=None)),
        ('has none', DGA({x: 1}, {x: Differential(0, coeff_mod=0)}, lazy_augs=True, lazy_bilin=True)),
    )


class TestUnsupportedDGAs(unittest.TestCase):

    def test_homology(self):
        for message, dga in refused_dgas():
            with self.subTest(message=message), self.assertRaisesRegex(ValueError, message):
                dga.integral_homology({})

    def test_search(self):
        for message, dga in refused_dgas():
            with self.subTest(message=message), self.assertRaisesRegex(ValueError, message):
                integral_augmentations(dga, 1)


# ---- the search ----

def search(name, bound, **limits):
    return integral_augmentations(diagram(name).lch_dga, bound, **limits)


def values_by_loop(name, bound):
    """The values of all augmentations with this bound, from a plain loop over all values of the chords of degree 0 and
    the polynomials that the solver uses."""
    dga = diagram(name).lch_dga
    dga.set_aug_data()
    polynomials = sympy.lambdify(list(dga.aug_symbols_to_comm_symbols.values()), dga.aug_polys)
    n_chords = len(dga.aug_symbols_to_comm_symbols)
    return [values for values in itertools.product(range(-bound, bound + 1), repeat=n_chords)
            if not any(polynomials(*values))]


class TestSearch(unittest.TestCase):

    def check_counts(self, name, counts):
        dga = diagram(name).lch_dga
        chords = [g for g, degree in dga.gradings.items() if degree == 0]
        for bound, count in counts.items():
            with self.subTest(name=name, bound=bound):
                found = search(name, bound)
                self.assertTrue(found.complete)
                self.assertEqual((len(found.augmentations), found.bound, found.stopped_by), (count, bound, None))
                rows = [tuple(aug.values()) for aug in found.augmentations]
                self.assertTrue(rows == sorted(set(rows)))    # assertEqual would compare long lists line by line
                for aug in found.augmentations:
                    self.assertEqual(list(aug), chords)
                    self.assertTrue(all(type(v) is int and abs(v) <= bound for v in aug.values()))
                    self.assertTrue(dga.is_augmentation(aug))

    def test_counts(self):
        for name, counts in (('trefoil', (9, 21, 34)), ('m(8_21)', (45, 185, 427)), ('m8_21', (45, 185, 427)),
                             ('4_1', (3, 5, 7)), ('K9_46', (12, 40, 84)), ('m10_132_nv', (0, 0, 0)),
                             ('unknot', (1, 1, 1))):
            self.check_counts(name, dict(zip((1, 2, 3), counts, strict=True)))
        self.check_counts('trefoil', {0: 0})
        self.assertEqual(search('unknot', 1).augmentations, ({},))

    def test_count_of_a_large_search(self):
        self.check_counts('K13n3158', {1: 4050})

    def test_plain_loop(self):
        for name, bound in (('trefoil', 1), ('trefoil', 4), ('4_1', 1), ('m(8_21)', 1), ('m8_21', 1)):
            with self.subTest(name=name, bound=bound):
                self.assertEqual([tuple(aug.values()) for aug in search(name, bound).augmentations],
                                 values_by_loop(name, bound))

    def test_max_augmentations(self):
        everything = search('trefoil', 1)
        self.assertEqual(search('trefoil', 1, max_augmentations=9), everything)
        for limit in (0, 1, 8):
            found = search('trefoil', 1, max_augmentations=limit)
            self.assertEqual((len(found.augmentations), found.complete, found.stopped_by),
                             (limit, False, 'max_augmentations'))
            self.assertTrue(all(aug in everything.augmentations for aug in found.augmentations))

    def test_max_steps(self):
        """The three chords get values one after the other, and the last one completes the equation, so there are
        3 + 9 + 27 steps."""
        everything = search('trefoil', 1)
        self.assertEqual(search('trefoil', 1, max_steps=39), everything)
        for limit in (0, 20, 38):
            found = search('trefoil', 1, max_steps=limit)
            self.assertEqual((found.complete, found.stopped_by), (False, 'max_steps'))
            self.assertLessEqual(len(found.augmentations), 9)
            self.assertTrue(all(aug in everything.augmentations for aug in found.augmentations))
        self.assertTrue(search('unknot', 1, max_steps=0).complete)

    def test_wrong_bounds_and_limits(self):
        for name in ('bound', 'max_augmentations', 'max_steps'):
            for limit, error in ((-1, ValueError), (1.0, TypeError), (True, TypeError), (None, TypeError)):
                with self.assertRaisesRegex(error, name):
                    integral_augmentations(diagram('trefoil').lch_dga, **{'bound': 1, name: limit})

    def test_hash_seed(self):
        """What is found before a limit is the same in processes with different hash seeds."""
        code = """if True:
            from legendrian_links.algebra.integral import integral_augmentations
            from test_integral import diagram
            for name in ('m(8_21)', 'K9_46', '11n118'):
                for limits in ({'max_augmentations': 7}, {'max_steps': 150}):
                    found = integral_augmentations(diagram(name).lch_dga, 2, **limits)
                    print(name, found.stopped_by, [list(aug.items()) for aug in found.augmentations])"""
        paths = os.pathsep.join([os.path.dirname(os.path.abspath(__file__)), *sys.path])
        processes = [subprocess.Popen(
            [sys.executable, '-c', code], stdout=subprocess.PIPE, stderr=subprocess.DEVNULL, text=True,
            env={**os.environ, 'PYTHONHASHSEED': seed, 'PYTHONPATH': paths}) for seed in ('1', '2', '3')]
        outputs = [process.communicate()[0] for process in processes]
        self.assertEqual(outputs[0].count('max_augmentations'), 3)
        self.assertEqual(outputs[0].count('max_steps'), 3)
        self.assertEqual(outputs, outputs[:1] * 3)


class TestTwoDiagrams(unittest.TestCase):

    def test_m8_21(self):
        """Two diagrams of one knot. Their lists for one bound differ, but some homologies are in both."""
        homologies = []
        for name in ('m(8_21)', 'm8_21'):
            dga = diagram(name).lch_dga
            homologies.append([dga.integral_homology(aug) for aug in search(name, 3).augmentations])
        for n in (2, 3):
            for found in homologies:
                self.assertIn({1: group(1), 0: group(2, n), -1: group(0, n)}, found)
        self.assertNotEqual(*({str(h) for h in found} for found in homologies))


# ---- the published theorems, on samples of augmentations ----

def dimensions_over_field(homology, p):
    """{degree: dimension} over F_p by universal coefficients: if p divides n, Z/n in degree k counts in degrees k and
    k + 1."""
    dimensions = {}
    for k, summand in homology.items():
        divisible = sum(n % p == 0 for n in summand.torsion)
        for degree, dimension in ((k, summand.rank + divisible), (k + 1, divisible)):
            dimensions[degree] = dimensions.get(degree, 0) + dimension
    return {k: dimension for k, dimension in dimensions.items() if dimension}


class TestTheorems(unittest.TestCase):

    def check_linearized(self, homology):
        """BC, Theorem 1.1, Corollary 2.2 and Section 3.1."""
        rank = {k: homology.get(k, group(0)).rank for k in range(-15, 16)}
        torsion = {k: homology.get(k, group(0)).torsion for k in range(-15, 16)}
        self.assertLess(max(map(abs, homology)), 15)
        self.assertEqual(rank[1], rank[-1] + 1)
        self.assertTrue(all(rank[k] == rank[-k] for k in range(2, 16)))
        self.assertEqual(rank[0] % 2, 0)
        self.assertTrue(all(torsion[k] == torsion[-k - 1] for k in range(15)))

    def check_pair(self, homology, exchanged):
        """BC, the proof of Corollary 2.2."""
        for k in {*homology, *(-k - 1 for k in exchanged)} - {0, -1}:
            self.assertEqual(homology.get(k, group(0)).torsion, exchanged.get(-k - 1, group(0)).torsion)

    def check(self, name, bound, n_samples):
        """The theorems for ordered pairs of augmentations and for the first of each pair, and universal coefficients
        against the ranks over F_p. Returns how many homologies have torsion."""
        augmentations = search(name, bound).augmentations
        dga, tb = diagram(name).lch_dga, diagram(name).knots[0]['tb']
        rng = random.Random(f'{name} {bound}')
        with_torsion = 0
        for _ in range(n_samples if augmentations else 0):
            aug_1, aug_2 = rng.choice(augmentations), rng.choice(augmentations)
            linearized, pair = dga.integral_homology(aug_1), dga.integral_homology(aug_1, aug_2)
            with self.subTest(name=name, aug_1=aug_1, aug_2=aug_2):
                self.check_linearized(linearized)
                self.check_pair(pair, dga.integral_homology(aug_2, aug_1))
                for homology, right in ((linearized, aug_1), (pair, aug_2)):
                    with_torsion += any(summand.torsion for summand in homology.values())
                    self.assertEqual(sum((-1) ** (k % 2) * summand.rank for k, summand in homology.items()), tb)
                    for p in (2, 3, 5):
                        self.assertEqual(dimensions_over_field(homology, p), homology_dimensions(
                            diagram(name, p).lch_dga.bilin_poincare_poly(aug_1, right)))
        return with_torsion

    def test_samples(self):
        """Knots with torsion whose searches are short, and a few of links.json. The slow test has all the knots."""
        with_torsion = [self.check(name, 2, 8) for name in ('trefoil', 'm(8_21)', 'm8_21', 'L_1', 'L_2', 'L_4')]
        self.assertGreater(sum(with_torsion), 20, with_torsion)
        for name in ('unknot', '4_1', 'm6_1_2', 'K9_46', 'K10_140_1', 'K14n18212'):
            self.check(name, 1, 4)

    @pytest.mark.slow
    def test_more_samples(self):
        links = [name for name in PLATS if diagram(name).n_components > 1]
        self.assertEqual(links, ['polyfillable', 'poly_double_trefoil'])
        with_torsion = {name: sum(self.check(name, bound, 15) for bound in (1, 2))
                        for name in PLATS if name not in links}
        for name in ('m(8_21)', 'm8_21', 'L_1', 'L_2', 'L_3', 'L_4', 'L_2 # L_2', 'm(9_45)', '11n118'):
            self.assertGreater(with_torsion[name], 0, with_torsion)

    def test_no_chords_of_negative_degree(self):
        """LN, Proposition 2.9."""
        for name in ('unknot', 'trefoil', 'm3_1', 'T(2,5)'):
            dga, tb = diagram(name).lch_dga, diagram(name).knots[0]['tb']
            self.assertGreaterEqual(min(dga.gradings.values()), 0)
            expected = {1: group(1), 0: group(tb + 1)} if tb > -1 else {1: group(1)}
            augmentations = search(name, 2).augmentations
            self.assertTrue(augmentations)
            for aug in augmentations:
                self.assertEqual(dga.integral_homology(aug), expected)


class TestDocstrings(unittest.TestCase):

    def test_examples(self):
        result = doctest.testmod(integral)
        self.assertGreater(result.attempted, 0)
        self.assertEqual(result.failed, 0)


if __name__ == "__main__":
    unittest.main()
