"""Transverse knots given by braids (transverse.py).

Ng is arXiv:1010.0451v2 and NT is Ng and Thurston, arXiv:0812.3665v2.
"""
import collections
import doctest
import functools
import itertools
import os
import random
import subprocess
import sys
import unittest
from unittest import mock

import pytest

from legendrian_links import transverse
from legendrian_links.algebra import transverse_homology
from legendrian_links.algebra.braid_moves import Step
from legendrian_links.algebra.transverse_homology import (
    PolynomialRing,
    StepLimitError,
    TransverseHomology,
    braid_action,
    relations,
    split_braid,
    variable_number,
)
from legendrian_links.grid_diagrams import GridDiagram
from legendrian_links.grid_moves import XO, exchange_moves, stabilize
from legendrian_links.plat_diagram import PlatDiagram
from legendrian_links.transverse import (
    Braid,
    BraidConjugacy,
    ClosedThreeBraids,
    StabilizationReason,
    ThreeBraidReason,
    TransverseReason,
    augmentation_number,
    augmentation_numbers,
    check_braid_moves,
    compare_closed_3_braids,
    compare_transverse_knots,
    decide_stabilization,
    grid_braid_columns,
    same_braid,
    transverse_pushoff,
)
from test_grid_equivalence import CHEKANOV, DS_GRIDS, FIGURE_EIGHT, G, diagram, minus as reversed_knot
from test_grid_input import ATLAS_KNOTS
from test_knot_diagrams import K1, TREFOIL
from test_plat_to_grid import LINKS
from test_symmetry_test import SATELLITE

# Ng's table, pp. 31 and 32: knot, strands, lambda, sl of both braids, and for each braid its word and its number over
# F_3 at this lambda and mu = 1
NG_TABLE = [
    ('m(7_2)', 4, 2, 1, (3, 3, -2, 3, 2, 1, 1, 2, -1), 0, (3, 3, -2, 3, 2, -1, 2, 1, 1), 5),
    ('m(7_6)', 4, 2, -1, (1, -2, 1, -2, -3, 2, 3, 3, 3), 5, (1, -2, 1, -2, 3, 3, 3, 2, -3), 0),
    ('9_44', 4, 2, -5, (-3, 1, 2, -3, -2, 3, 1, -2, -3), 5, (-2, -3, 2, 1, 2, -3, -2, 1, -2), 0),
    ('9_48', 4, 2, -1, (-2, 3, 3, 2, -1, 2, -3, 2, 1, 1, -2), 4, (2, 3, 3, 2, -1, -2, -2, -3, 2, 1, 1), 0),
    ('m(10_132)', 4, 1, -1, (3, -2, -2, 3, 3, 2, -3, -1, 2, 1, 1), 0, (3, -2, -2, 3, 3, 2, -3, 1, 1, 2, -1), 1),
    ('10_136', 4, 2, -3, (-1, 2, -1, 2, 3, 3, -2, 1, -2, -3, 2), 5, (-2, 3, -2, -1, -2, 3, -2, 1, 1, 1, 3), 0),
    ('m(10_140)', 4, 2, -1, (1, 1, -2, 1, 2, -1, -1, -3, 2, 3, 3), 1, (1, 1, -2, 1, 2, -1, -1, 3, 3, 2, -3), 2),
    ('m(10_145)', 5, 1, 1, (-2, 3, 3, 2, -1, 2, 1, 3, 2, 2, 1, -4), 0,
     (3, 2, 1, -3, -4, -2, -3, 1, 2, 2, 1, 3, 4, 4), 1),
    ('m(10_161)', 4, 1, 3, (-1, 2, 1, 1, 1, 2, 2, 1, 1, 2, -3), 0, (2, -1, 2, 2, 1, 3, 3, 2, 2, 2, -1, 2, -3), 1),
    ('12n_591', 5, 1, 5, (3, 2, 3, 2, -1, 3, 2, 1, 3, 2, 1, 2, 1, -4), 0,
     (-2, -3, -1, -2, 4, 3, 4, 3, 2, 1, 2, 1, 2, 1, 4, 3, 4, 3), 1),
]
# The grids drawn in the same table, for the two braids of each knot
NG_GRIDS = {
    'm(7_2)': (
        XO((6, 4, 9, 8, 1, 7, 3, 2, 5), (9, 8, 7, 5, 6, 2, 1, 4, 3)),
        XO((6, 4, 9, 8, 2, 7, 1, 5, 3), (9, 8, 7, 5, 6, 3, 4, 2, 1))),
    'm(7_6)': (
        XO((3, 1, 9, 8, 6, 7, 5, 4, 2), (9, 8, 7, 2, 1, 4, 3, 6, 5)),
        XO((4, 8, 9, 3, 2, 7, 6, 1, 5), (9, 1, 7, 8, 6, 5, 3, 4, 2))),
    '9_44': (
        XO((5, 8, 9, 2, 6, 1, 7, 4, 3), (9, 1, 4, 7, 8, 5, 3, 2, 6)),
        XO((5, 8, 9, 6, 4, 7, 1, 3, 2), (9, 3, 7, 1, 8, 2, 5, 6, 4))),
    '9_48': (
        XO((5, 1, 9, 2, 7, 6, 8, 4, 3), (9, 8, 4, 6, 5, 1, 3, 2, 7)),
        XO((6, 3, 9, 1, 8, 2, 5, 7, 4), (9, 8, 5, 7, 4, 6, 1, 3, 2))),
    'm(10_132)': (
        XO((6, 7, 2, 9, 1, 5, 4, 3, 8), (9, 1, 8, 3, 6, 2, 7, 5, 4)),
        XO((6, 3, 9, 8, 1, 2, 7, 4, 5), (9, 8, 7, 4, 5, 6, 3, 1, 2))),
    '10_136': (
        XO((5, 1, 9, 2, 6, 8, 7, 4, 3), (9, 8, 4, 7, 1, 5, 3, 2, 6)),
        XO((6, 2, 9, 1, 8, 3, 5, 4, 7), (9, 8, 5, 7, 4, 6, 2, 1, 3))),
    'm(10_140)': (
        XO((5, 6, 2, 9, 1, 8, 4, 3, 7), (9, 1, 8, 3, 7, 5, 2, 6, 4)),
        XO((7, 3, 9, 1, 2, 8, 6, 4, 5), (9, 8, 4, 6, 7, 5, 3, 1, 2))),
    'm(10_145)': (
        XO((6, 3, 10, 4, 9, 1, 7, 8, 2, 5), (10, 9, 8, 7, 5, 6, 3, 4, 1, 2)),
        XO((7, 2, 1, 10, 6, 5, 4, 3, 9, 8), (10, 8, 9, 3, 1, 2, 7, 5, 4, 6))),
    'm(10_161)': (
        XO((6, 4, 10, 3, 9, 1, 8, 7, 2, 5), (10, 9, 8, 7, 5, 6, 3, 4, 1, 2)),
        XO((7, 2, 1, 10, 6, 5, 4, 3, 9, 8), (10, 9, 8, 3, 2, 1, 7, 5, 4, 6))),
    '12n_591': (
        XO((6, 4, 3, 10, 9, 1, 8, 7, 2, 5), (10, 9, 8, 7, 5, 6, 4, 3, 1, 2)),
        XO((6, 2, 1, 10, 9, 5, 4, 3, 8, 7), (10, 9, 8, 7, 3, 2, 1, 6, 5, 4))),
}
NG_KNOTS = {name: (Braid(n, first), Braid(n, second)) for name, n, _, _, first, _, second, _ in NG_TABLE}


@functools.cache
def table_numbers(braid, p):
    """augmentation_numbers of a braid of the table, computed once."""
    return augmentation_numbers(braid, p)


def nonzero(numbers):
    """The numbers that are not 0."""
    return {key: number for key, number in numbers.items() if number}


def pairs(p):
    """All pairs of nonzero elements of F_p."""
    return list(itertools.product(range(1, p), repeat=2))


def values_of(braid, p, U, V, split=None):
    """The numbers for all lambda and mu at any U and V."""
    homology = TransverseHomology(braid.n_strands, braid.word, p, 10 ** 7, split)
    return {(lam, mu): homology.number(lam, mu, U, V) for lam, mu in pairs(p)}


# ---- a second way to count, by the definitions and with numbers only ----

def moved(a, letter):
    """The images of the numbers a_ij under a letter, put into its formulas (Ng, Section 2)."""
    s, t = abs(letter) - 1, abs(letter)
    b = [row[:] for row in a]
    for i in set(range(len(a))) - {s, t}:
        if letter > 0:
            b[s][i], b[i][s] = -a[t][i] - a[t][s] * a[s][i], -a[i][t] - a[i][s] * a[s][t]
            b[t][i], b[i][t] = a[s][i], a[i][s]
        else:
            b[s][i], b[i][s] = a[t][i], a[i][t]
            b[t][i], b[i][t] = -a[s][i] - a[s][t] * a[t][i], -a[i][s] - a[i][t] * a[t][s]
    b[s][t], b[t][s] = a[t][s], a[s][t]
    return b


def phi_matrices(braid, a, p):
    """PhiL and PhiR at the numbers a_ij, read off the action with one more strand: with a_l(n+1) = a_(n+1)l = 1 for
    l = m and 0 for the other l, the image of a_i(n+1) is the entry (i, m) of PhiL and that of a_(n+1)i the entry (m, i)
    of PhiR."""
    n = braid.n_strands
    left, right = [[0] * n for _ in range(n)], [[0] * n for _ in range(n)]
    for m in range(n):
        extended = [[*row, int(i == m)] for i, row in enumerate(a)] + [[int(i == m) for i in range(n)] + [0]]
        for letter in braid.word:
            extended = [[x % p for x in row] for row in moved(extended, letter)]
        for i in range(n):
            left[i][m], right[m][i] = extended[i][n], extended[n][i]
    return left, right


def product(first, second):
    return [[sum(x * y for x, y in zip(row, column, strict=True)) for column in zip(*second, strict=True)]
            for row in first]


def hat_and_check(a, mu, U, V):
    """The matrices Ah and Ac at numbers a_ij (Ng, Section 2)."""
    indices = range(len(a))
    return ([[-1 - mu * U if i == j else a[i][j] * (1 if i > j else mu * U) for j in indices] for i in indices],
            [[-V - mu if i == j else a[i][j] * (V if i > j else mu) for j in indices] for i in indices])


def matrices_of_numbers(n, p):
    """All values of the a_ij in F_p, as matrices with 0 on the diagonal."""
    for values in itertools.product(range(p), repeat=n * (n - 1)):
        rest = iter(values)
        yield [[0 if i == j else next(rest) for j in range(n)] for i in range(n)]


def counted_one_by_one(braid, p, cases):
    """The numbers for the cases (lambda, mu, U, V): the matrices of numbers for which both matrices of Ng's Definition
    2.1 are 0."""
    n = braid.n_strands
    counts = dict.fromkeys(cases, 0)
    for a in matrices_of_numbers(n, p):
        left, right = phi_matrices(braid, a, p)
        for lam, mu, U, V in cases:
            corner = lam * pow(mu, -braid.writhe, p)
            hat, check = hat_and_check(a, mu, U, V)
            first, second = product(left, check), product(hat, right)
            # The second matrix is multiplied by La, which is invertible
            counts[lam, mu, U, V] += all(
                (hat[i][j] - (corner if i == 0 else 1) * first[i][j]) % p == 0
                and ((corner if j == 0 else 1) * check[i][j] - second[i][j]) % p == 0
                for i in range(n) for j in range(n))
    return counts


def random_knot(rng, n_strands, max_length):
    """A random braid whose closure is a knot. Its length has the parity of n_strands - 1."""
    while True:
        length = rng.randrange(n_strands - 1, max_length + 1, 2)
        braid = Braid(n_strands, [rng.choice((1, -1)) * rng.randrange(1, n_strands) for _ in range(length)])
        if braid.n_components == 1:
            return braid


def conjugated(rng, braid):
    """A conjugate by a random word of two letters, rotated. The braid has at least 2 strands."""
    c = [rng.choice((1, -1)) * rng.randrange(1, braid.n_strands) for _ in range(2)]
    word = [*c, *braid.word, *(-k for k in reversed(c))]
    place = rng.randrange(len(word))
    return Braid(braid.n_strands, word[place:] + word[:place])


def stabilized(braid, sign=1):
    """The positive or the negative stabilization."""
    return Braid(braid.n_strands + 1, (*braid.word, sign * braid.n_strands))


def lengthened(rng, braid):
    """A longer braid of the same transverse knot: conjugations, a pair k, -k and a positive stabilization."""
    word = list(conjugated(rng, braid).word)
    place, k = rng.randrange(len(word) + 1), rng.choice((1, -1)) * rng.randrange(1, braid.n_strands)
    word[place:place] = [k, -k]
    return conjugated(rng, stabilized(Braid(braid.n_strands, word)))


class TestDocstrings(unittest.TestCase):
    def test_examples(self):
        result = doctest.testmod(transverse)
        self.assertGreater(result.attempted, 0)
        self.assertEqual(result.failed, 0)


class TestBraid(unittest.TestCase):
    def test_properties(self):
        for n, word, writhe, components in ((1, (), 0, 1), (3, (), 0, 3), (2, (1, 1), 2, 2), (2, (-1,), -1, 1),
                                            (4, (1, -3), 0, 2), (4, (1, 2, -3), 1, 1), (3, (1, 2, 1), 3, 2)):
            with self.subTest(n=n, word=word):
                braid = Braid(n, word)
                self.assertEqual((braid.writhe, braid.self_linking, braid.n_components),
                                 (writhe, writhe - n, components))

    def test_equal_words(self):
        self.assertEqual(Braid(3, [1, -2]), Braid(3, (1, -2)))
        self.assertEqual(len({Braid(3, [1, -2]), Braid(3, (1, -2)), Braid(4, (1, -2))}), 2)
        self.assertEqual(Braid(3, (1, 1, -2)).mirror(), Braid(3, (-2, 1, 1)))

    def test_refusals(self):
        for n, word, error, message in ((3, (1, 0), ValueError, '0 is not one'), (3, (3,), ValueError, '3 is not one'),
                                        (3, (-3,), ValueError, '-3 is not one'), (1, (1,), ValueError, '1 is not one'),
                                        (0, (), ValueError, 'at least 1 strand'), (2, (1.0,), TypeError, 'integer'),
                                        ('2', (1,), TypeError, 'integer'), (True, (), TypeError, 'integer')):
            with self.subTest(n=n, word=word), self.assertRaisesRegex(error, message):
                Braid(n, word)


class TestShortened(unittest.TestCase):
    def test_by_hand(self):
        for braid, shorter in (
                (Braid(1), Braid(1)),
                (Braid(2, (1,)), Braid(1)),
                (Braid(2, (-1,)), Braid(2, (-1,))),    # a transverse stabilization stays
                (Braid(3, (1, 1, 1, -2)), Braid(3, (1, 1, 1, -2))),
                (Braid(3, (-1, 2, 2, 2)), Braid(3, (-1, 2, 2, 2))),
                (Braid(3, (1, 2, 1, 1)), Braid(2, (1, 1, 1))),
                (Braid(3, (2, 1, 2, 2)), Braid(2, (1, 1, 1))),    # at sigma_1
                (Braid(3, (1, 1, -2, -1)), Braid(2, (-1,))),    # -1 and 1 around the cyclic word, then sigma_1
                (Braid(4, (1, -3, -1, -2, -1)), Braid(4, (-3, -2, -1))),    # 1 commutes with -3
                (Braid(3, (2, 1, -2, 1)), Braid(3, (2, 1, -2, 1)))):
            with self.subTest(braid=braid):
                self.assertEqual(braid.shortened(), shorter)

    def test_same_self_linking(self):
        rng = random.Random(1)
        for _ in range(200):
            braid = random_knot(rng, rng.randrange(2, 5), 9)
            longer = lengthened(rng, braid)
            for start in (braid, longer, stabilized(braid, -1)):
                shorter = start.shortened()
                self.assertEqual((shorter.self_linking, shorter.n_components), (start.self_linking, 1), start)
                self.assertLessEqual((shorter.n_strands, len(shorter.word)), (start.n_strands, len(start.word)))
                self.assertEqual(shorter.shortened(), shorter)
            self.assertEqual(longer.self_linking, braid.self_linking)

    def test_link(self):
        for braid, shorter in ((Braid(2, (1, 1)), Braid(2, (1, 1))), (Braid(2), Braid(2)),
                               (Braid(3, (1, 1, 2)), Braid(2, (1, 1))), (Braid(3, (2, -1, 1)), Braid(2))):
            with self.subTest(braid=braid):
                self.assertEqual(braid.shortened(), shorter)


class TestNg(unittest.TestCase):
    def test_example(self):
        """Ng, Example 2.3: the unknots with sl = -1 and sl = -3."""
        for p, numbers in ((3, {(2, 1): 1}), (5, {(2, 2): 1, (3, 1): 1, (4, 3): 1})):
            for unknot in (Braid(1), Braid(2, (1,))):
                self.assertEqual(nonzero(augmentation_numbers(unknot, p)), numbers)
        for p in (2, 3, 5):
            self.assertEqual(augmentation_numbers(Braid(2, (-1,)), p),
                             {(lam, mu): int(mu == p - 1) for lam, mu in pairs(p)})
            for U, V in itertools.product(range(p), repeat=2):
                with self.subTest(p=p, U=U, V=V):
                    unknot = {(lam, mu): int((-1 - mu * U + lam * V + lam * mu) % p == 0) for lam, mu in pairs(p)}
                    for braid in (Braid(1), Braid(2, (1,))):
                        self.assertEqual(values_of(braid, p, U, V), unknot)
                    # a_21 is in neither relation. It is given by another one, so it adds no factor p
                    self.assertEqual(values_of(Braid(2, (-1,)), p, U, V), {(lam, mu): sum(
                        (1 + mu * U + V * a) % p == 0 and (lam * (V + mu) + U * a) % p == 0 for a in range(p))
                        for lam, mu in pairs(p)})

    def test_table(self):
        for name, n, lam, sl, *halves in NG_TABLE:
            for word, number in (halves[:2], halves[2:]):
                with self.subTest(name=name, word=word):
                    self.assertEqual(Braid(n, word).self_linking, sl)
                    self.assertEqual(augmentation_number(Braid(n, word), 3, lam, 1), number)
        self.assertEqual(augmentation_number(NG_KNOTS['9_44'][1].mirror(), 3, 2, 1), 0)

    def test_table_all_numbers(self):
        """All numbers over F_3 and F_2. Five of the pairs also have the number 1 at mu = 2 and over F_2."""
        with_more = {'9_48', 'm(10_132)', 'm(10_145)', 'm(10_161)', '12n_591'}
        for name, n, lam, _, *halves in NG_TABLE:
            more = {(1, 2): 1, (2, 2): 1} if name in with_more else {}
            for word, number in (halves[:2], halves[2:]):
                with self.subTest(name=name, word=word):
                    expected = more | ({(lam, 1): number} if number else {})
                    self.assertEqual(nonzero(table_numbers(Braid(n, word), 3)), expected)
                    self.assertEqual(table_numbers(Braid(n, word), 2), {(1, 1): int(name in with_more)})

    def test_over_f5(self):
        for name, *expected in (
                ('m(7_2)', {(1, 3): 1, (3, 1): 1}, {(1, 3): 1, (2, 1): 4, (3, 1): 1, (3, 2): 9, (4, 3): 4}),
                ('m(7_6)', {(1, 3): 4, (2, 1): 4, (2, 2): 9, (3, 1): 1, (4, 3): 1}, {(3, 1): 1, (4, 3): 1}),
                ('9_44', {(2, 1): 4, (2, 3): 1, (3, 1): 1, (3, 3): 4, (4, 2): 9}, {(2, 3): 1, (3, 1): 1})):
            for braid, numbers in zip(NG_KNOTS[name], expected, strict=True):
                with self.subTest(name=name, braid=braid):
                    self.assertEqual(nonzero(augmentation_numbers(braid, 5)), numbers)


class TestRelations(unittest.TestCase):
    def test_against_all_values(self):
        rng = random.Random(2)
        for n, p, n_braids in ((2, 2, 15), (2, 3, 15), (3, 2, 30), (3, 3, 6)):
            for _ in range(n_braids):
                braid = random_knot(rng, n, 7)
                U, V = rng.randrange(p), rng.randrange(p)
                cases = [(lam, mu, *uv) for lam, mu in pairs(p) for uv in {(0, 1), (U, V)}]
                with self.subTest(braid=braid, p=p, U=U, V=V):
                    counts = counted_one_by_one(braid, p, cases)
                    for u, v in ((0, 1), (U, V)):
                        self.assertEqual(values_of(braid, p, u, v),
                                         {(lam, mu): counts[lam, mu, u, v] for lam, mu in pairs(p)})

    def test_every_split(self):
        rng = random.Random(3)
        for p, (U, V) in itertools.product((2, 3), ((0, 1), (1, 1), (0, 0), (1, 0))):
            braid = random_knot(rng, 3, 7)
            with self.subTest(braid=braid, p=p, U=U, V=V):
                expected = values_of(braid, p, U, V)
                for split in range(len(braid.word) + 1):
                    self.assertEqual(values_of(braid, p, U, V, split), expected, split)

    def test_action(self):
        """The matrices of the action against their definition, and phi_B(Ah) = PhiL_B Ah PhiR_B with the same for Ac
        (Ng, Lemma 2.8), at random numbers."""
        rng = random.Random(4)
        for _ in range(40):
            n, p = rng.randrange(2, 5), rng.choice((2, 3, 5))
            braid = Braid(n, [rng.choice((1, -1)) * rng.randrange(1, n) for _ in range(rng.randrange(7))])
            ring = PolynomialRing(p, n * (n - 1), 10 ** 7)
            a = [[0 if i == j else rng.randrange(p) for j in range(n)] for i in range(n)]

            def at_a(f):
                for i, j in itertools.permutations(range(n), 2):
                    f = ring.substitute(f, variable_number(n, i, j), ring.constant(a[i][j]))
                return f.get(0, 0)

            images, left, right = ([[at_a(f) for f in row] for row in matrix]
                                   for matrix in braid_action(ring, n, braid.word))
            with self.subTest(braid=braid, p=p, a=a):
                self.assertEqual((left, right), phi_matrices(braid, a, p))
                mu, U, V = rng.randrange(1, p), rng.randrange(p), rng.randrange(p)
                for before, after in zip(hat_and_check(a, mu, U, V), hat_and_check(images, mu, U, V), strict=True):
                    self.assertEqual([[x % p for x in row] for row in product(product(left, before), right)],
                                     [[x % p for x in row] for row in after])

    def test_inverse(self):
        rng = random.Random(5)
        for p, n in itertools.product((2, 3, 5), (2, 3, 4)):
            word = [rng.choice((1, -1)) * rng.randrange(1, n) for _ in range(5)]
            ring = PolynomialRing(p, n * (n - 1), 10 ** 7)
            self.assertEqual(braid_action(ring, n, [*word, *(-k for k in reversed(word))]), braid_action(ring, n, []))

    def test_powers(self):
        """x^p = x, for fields whose exponents just fit and for others."""
        for p in (2, 3, 5, 7, 11):
            ring = PolynomialRing(p, 3, 10 ** 6)
            x, y = ring.variable(1), ring.variable(2)
            power = ring.constant(1)
            for exponent in range(1, 2 * p):
                power = ring.combination((1, power, x))
                self.assertEqual(power, {((exponent - 1) % (p - 1) + 1) << ring.width: 1}, (p, exponent))
            top = ring.combination((1, power, y))
            self.assertEqual(ring.substitute(top, 1, ring.constant(2)), ring.combination((2, y, ring.constant(1))))


class TestInvariance(unittest.TestCase):
    def test_same_transverse_knot(self):
        """Conjugation, positive stabilization, all together, shortened() and the transverse mirror keep the numbers."""
        rng = random.Random(6)
        for p, n in itertools.product((2, 3), (2, 2, 2, 3, 3, 3, 3)):
            braid = random_knot(rng, n, 8)
            numbers = augmentation_numbers(braid, p)
            longer = lengthened(rng, braid)
            for other in (conjugated(rng, braid), stabilized(braid), longer, longer.shortened(), braid.shortened(),
                          braid.mirror()):
                with self.subTest(braid=braid, other=other, p=p):
                    self.assertEqual(other.self_linking, braid.self_linking)
                    self.assertEqual(augmentation_numbers(other, p), numbers)

    def test_transverse_stabilization(self):
        """The hat version has the number 0 unless mu = -1 (Ng, footnote 4 on p. 29). U = V = 1 keeps the numbers (Ng,
        Theorem 1.4 (2)), and for U = V = 0 they are 0 (Ng, Proposition 4.1)."""
        rng = random.Random(7)
        for p, n in itertools.product((2, 3, 5), (2, 2, 3, 3)):
            if (p, n) == (5, 3):
                continue
            braid = random_knot(rng, n, 7)
            lower = stabilized(braid, -1)
            with self.subTest(braid=braid, p=p):
                self.assertEqual({mu for _, mu in nonzero(augmentation_numbers(lower, p))} - {p - 1}, set())
                self.assertEqual(values_of(lower, p, 1, 1), values_of(braid, p, 1, 1))
                self.assertEqual(nonzero(values_of(lower, p, 0, 0)), {})


def plat_of(name, flip=False):
    link = LINKS[name]
    return PlatDiagram(link['n_strands'], link['front_crossings'], orientation_flips=[True] if flip else None,
                        lazy_disks=True)


def present_letters(X, O):
    """The letters of each column of a grid, found without a list of heights. All rows run to the right, and one whose
    X is to the left of its O does so in two pieces, from the O to the right edge and from the left edge to the X. A
    column passes over the rows between its ends that have a piece there. The place of such a row among all rows that
    have a piece there, not counting the two rows in which the column ends, gives the letter."""
    letters = []
    for c, (x_row, o_row) in enumerate(zip(X, O, strict=True), 1):
        present = []
        for r in range(len(X), 0, -1):
            x, o = X.index(r) + 1, O.index(r) + 1
            if r not in (x_row, o_row) and (o < c < x or (x < o and (c < x or c > o))):
                present.append(r)
        above = {r: sum(other > r for other in present) for r in present}
        if o_row < x_row:
            letters.append(tuple(above[r] + 1 for r in present if o_row < r < x_row))
        else:
            letters.append(tuple(-(above[r] + 1) for r in reversed(present) if x_row < r < o_row))
    return tuple(letters)


def random_knot_grids(seed, number, sizes=(2, 9)):
    """X and O of random grids of knots."""
    rng = random.Random(seed)
    while number:
        n = rng.randint(*sizes)
        X, O = (tuple(rng.sample(range(1, n + 1), n)) for _ in range(2))
        if any(x == o for x, o in zip(X, O, strict=True)) or len(diagram(XO(X, O)).components) != 1:
            continue
        number -= 1
        yield XO(X, O)


class TestColumns(unittest.TestCase):
    """The letters that each column of a grid gives to its braid."""

    def test_by_hand(self):
        for X, O, n_strands, letters in (
                # NT, Figure 1. The word is that of Figure 5
                ((1, 5, 4, 3, 2, 7, 6), (4, 2, 7, 1, 6, 5, 3), 3, ((-2,), (1, 2), (), (2,), (), (1,), (1,))),
                ((4, 3, 2, 1, 5), (1, 5, 4, 3, 2), 3, ((1, 2), (), (), (), (1, 2))),
                ((1, 4, 3, 5, 6, 2), (3, 2, 6, 1, 4, 5), 3, ((), (2,), (-1,), (2,), (), (-1,))),
                ((5, 4, 2, 3, 6, 1), (3, 6, 5, 1, 2, 4), 3, ((1,), (), (-2,), (), (1,), (-2,))),
                ((7, 6, 8, 9, 5, 2, 3, 4, 1), (5, 2, 3, 4, 1, 8, 9, 7, 6), 4,
                 ((3,), (3,), (2,), (1,), (1, 2, 3), (-2, -1), (-2, -1), (), ())),
                ((1, 2), (2, 1), 1, ((), ()))):
            with self.subTest(X=X):
                self.assertEqual(grid_braid_columns(XO(X, O)), (n_strands, letters))
                self.assertEqual(present_letters(X, O), letters)

    def test_random_grids(self):
        """The two ways give the same letters, and the self-linking number is tb - rot of the grid."""
        for grid in random_knot_grids(24, 300):
            n_strands, letters = grid_braid_columns(grid)
            self.assertEqual(letters, present_letters(*grid), grid)
            self.assertEqual(n_strands, sum(grid.X.index(r) < grid.O.index(r) for r in grid.X))
            word = [letter for column in letters for letter in column]
            self.assertEqual(transverse_pushoff(diagram(grid)), Braid(n_strands, tuple(word)))
            writhe = sum(1 if letter > 0 else -1 for letter in word)
            self.assertEqual(writhe - n_strands, diagram(grid).tb()[0] - diagram(grid).rot()[0], grid)


class TestPushoff(unittest.TestCase):
    def test_nt_figures(self):
        """NT, Figures 1 and 5."""
        grid = GridDiagram.from_xo([1, 5, 4, 3, 2, 7, 6], [4, 2, 7, 1, 6, 5, 3])
        self.assertEqual(transverse_pushoff(grid), Braid(3, (-2, 1, 2, 2, 1, 1)))

    def test_ng_grids(self):
        for name, _, lam, sl, *halves in NG_TABLE:
            for grid, braid, number in zip(NG_GRIDS[name], NG_KNOTS[name], halves[1::2], strict=True):
                with self.subTest(name=name, grid=grid):
                    pushoff = transverse_pushoff(diagram(grid))
                    self.assertEqual(pushoff.self_linking, sl)
                    if pushoff.n_strands > 5:
                        self.assertEqual(augmentation_number(pushoff, 3, lam, 1), number)
                        continue
                    self.assertEqual(table_numbers(braid, 3)[lam, 1], number)
                    for p in (2, 3):
                        self.assertEqual(augmentation_numbers(pushoff, p), table_numbers(braid, p))

    def test_other_orientation(self):
        for name, lam, number in (('m(7_2)', 2, 5), ('m(10_132)', 1, 1)):
            pushoff = transverse_pushoff(diagram(reversed_knot(NG_GRIDS[name][0])))
            self.assertEqual(augmentation_number(pushoff, 3, lam, 1), number, name)

    def check_self_linking(self, grid):
        """That the closure is a knot with sl = tb - rot (Etnyre, arXiv:math/0306256v2, Lemma 2.22), for both
        orientations."""
        for oriented in (grid, reversed_knot(grid)):
            pushoff, knot = transverse_pushoff(diagram(oriented)), diagram(oriented)
            self.assertEqual((pushoff.n_components, pushoff.self_linking), (1, knot.tb()[0] - knot.rot()[0]), oriented)

    def test_self_linking_of_grids(self):
        for grid in (G, FIGURE_EIGHT, TREFOIL, K1, SATELLITE, *CHEKANOV, *DS_GRIDS.values(),
                     *(grid for pair in NG_GRIDS.values() for grid in pair),
                     *(XO(tuple(X), tuple(O)) for X, O, _ in ATLAS_KNOTS.values())):
            self.check_self_linking(grid)

    def test_self_linking_of_plats(self):
        n_knots = 0
        for name in LINKS:
            pd = plat_of(name)
            if pd.n_components != 1:
                continue
            n_knots += 1
            for flip in (False, True):
                pd = plat_of(name, flip)
                pushoff = transverse_pushoff(pd, 100)
                with self.subTest(name=name, flip=flip):
                    self.assertEqual((pushoff.n_components, pushoff.self_linking),
                                     (1, pd.knots[0]['tb'] - pd.knots[0]['rot']))
        self.assertGreater(n_knots, 30)

    def test_plat_of_a_grid(self):
        """PlatDiagram orients its knot by a rule of its own, which can be the reverse of the grid's."""
        X, O = [8, 7, 9, 3, 6, 4, 1, 2, 5], [6, 4, 5, 8, 2, 9, 3, 7, 1]
        grid = GridDiagram.from_xo(X, O)
        self.assertEqual((grid.tb(), grid.rot(), transverse_pushoff(grid).self_linking), ([-6], [1], -7))
        for flip, sl in ((False, -5), (True, -7)):
            pd = PlatDiagram.from_grid(X=X, O=O, orientation_flips=[flip], lazy_disks=True)
            self.assertEqual(transverse_pushoff(pd).self_linking, sl)

    def check_moves(self, rng, grid, max_strands, n_moves):
        """Exchange moves and stabilizations at NE, SW and SE keep sl and the numbers, and one at NW is a transverse
        stabilization (NT, Proposition 3 and Table 1). Returns on how many grids the numbers were compared."""
        def numbers(braid):
            return [augmentation_numbers(braid, p) for p in (2, 3)] if braid.n_strands <= max_strands else None

        start = transverse_pushoff(diagram(grid))
        expected, compared = numbers(start), 0
        for _ in range(n_moves):
            n = len(grid.X)
            swaps = exchange_moves(*grid)
            if swaps and rng.random() < 0.7:
                grid = rng.choice(swaps)
            elif n < 12:
                grid = stabilize(*grid, rng.randrange(n) + 1, rng.choice(('NE', 'SW', 'SE')))
            moved = transverse_pushoff(diagram(grid))
            self.assertEqual((moved.self_linking, moved.n_components), (start.self_linking, 1), grid)
            if moved.n_strands <= max_strands and expected is not None:
                self.assertEqual(numbers(moved), expected, grid)
                compared += 1
        lower = transverse_pushoff(diagram(stabilize(*grid, rng.randrange(len(grid.X)) + 1, 'NW')))
        self.assertEqual(lower.self_linking, start.self_linking - 2)
        if lower.n_strands <= max_strands:
            self.assertEqual([n for (_, mu), n in augmentation_numbers(lower, 3).items() if mu != 2], [0, 0])
        return compared

    def test_moves(self):
        rng = random.Random(8)
        grids = [G, FIGURE_EIGHT, TREFOIL, *CHEKANOV, reversed_knot(TREFOIL), *NG_GRIDS['m(7_2)']]
        self.assertGreater(sum(self.check_moves(rng, grid, 4, 6) for grid in grids), 20)

    @pytest.mark.slow
    def test_moves_of_larger_grids(self):
        rng = random.Random(9)
        grids = [*DS_GRIDS.values(), *(grid for pair in NG_GRIDS.values() for grid in pair)]
        self.assertGreater(sum(self.check_moves(rng, grid, 5, 4) for grid in grids), 50)


class TestLimit(unittest.TestCase):
    def test_right_or_unknown(self):
        """A limit gives the right number or an error, here from one of these limits on always the number."""
        for braid, number in zip(NG_KNOTS['m(7_2)'], (0, 5), strict=True):
            known = []
            for max_steps in (1, 10, 100, 1000, 3000, 10_000, 30_000, 100_000, 10 ** 6):
                try:
                    self.assertEqual(augmentation_number(braid, 3, 2, 1, max_steps), number)
                    known.append(True)
                except StepLimitError as error:
                    self.assertIn('not known', str(error))
                    self.assertEqual(error.max_steps, max_steps)
                    known.append(False)
            self.assertEqual(known, sorted(known))
            self.assertEqual({known[0], known[-1]}, {False, True})

    def test_all_or_nothing(self):
        braid = NG_KNOTS['m(7_2)'][1]
        with self.assertRaises(StepLimitError):
            augmentation_numbers(braid, 3, 5000)

    def test_long_word(self):
        """The search for the best rotation has a share of max_steps only. If it had all of it, it would not leave
        enough for the count."""
        braid = Braid(3, (1, -2) * 20)
        number = augmentation_number(braid, 2, 1, 1)
        self.assertEqual(augmentation_number(braid, 2, 1, 1, 80_000), number)
        with mock.patch.object(transverse_homology, 'SEARCH_SHARE', 1), self.assertRaises(StepLimitError):
            augmentation_number(braid, 2, 1, 1, 80_000)

    def test_bad_first_rotation(self):
        """A rotation that costs more than the share of the search does not keep it from finding others."""
        word = (2, -1, -1, 2, -1, -1, -3, -2, -1, 2, -3, 1, 2, 1, 1)
        max_steps = 200_000
        with self.assertRaises(StepLimitError):
            split_braid(PolynomialRing(3, 12, max_steps // transverse_homology.SEARCH_SHARE), 4, word, len(word) // 2)
        numbers = augmentation_numbers(Braid(4, word), 3, max_steps)
        self.assertEqual(numbers, augmentation_numbers(Braid(4, word), 3))
        self.assertEqual(numbers, augmentation_numbers(Braid(4, word[4:] + word[:4]), 3))

    def test_no_split_in_the_search(self):
        """If the search finds no split within its share, one is built with the steps that are left."""
        braid = NG_KNOTS['m(7_2)'][1]
        with mock.patch.object(transverse_homology, 'SEARCH_SHARE', 10 ** 6):
            self.assertEqual(augmentation_number(braid, 3, 2, 1, 10 ** 6), 5)


def no_conjugacy(module):
    """A patch with which the comparison of a module finds no conjugation and no chain of moves, and has only the
    numbers. That of transverse.py also has the step for closed 3-braids, which is switched off too."""
    def undecided(first, second, max_steps):
        return BraidConjugacy('undecided', first, second)

    def no_decision(first, second, max_steps):
        return ClosedThreeBraids('undecided', ThreeBraidReason.LIMIT, first, second)

    patches = {'compare_closed_3_braids': no_decision} if module is transverse else {}
    return mock.patch.multiple(module, braid_conjugacy=undecided,
                               find_braid_moves=lambda first, second, max_steps: None, **patches)


# Closed 3-braids. BM2 is Birman and Menasco, arXiv:0802.1072v2
NEGATIVE = Braid(3, (1, 1, 1, -2, -2, 1, 1, -2)), Braid(3, (1, 1, -2, -2, 1, 1, 1, -2))    # BM2, Table III, first row
POSITIVE = Braid(3, (*[1] * 3, *[2] * 3, *[1] * 5, 2)), Braid(3, (*[1] * 5, *[2] * 3, *[1] * 3, 2))
NOT_INVERTIBLE = Braid(3, (-1, -1, 2, -1, 2, -1, 2, 2))    # by BM2, Theorem 2


class TestComparison(unittest.TestCase):
    def assert_different(self, first, second, place, numbers, **options):
        """'different' by the numbers at the place (p, lam, mu), in both orders and with the same list."""
        there, back = (compare_transverse_knots(*knots, **options) for knots in ((first, second), (second, first)))
        for result, expected in ((there, numbers), (back, numbers[::-1])):
            self.assertEqual((result.verdict, result.reason), ('different', TransverseReason.AUGMENTATION_NUMBER))
            self.assertEqual(((result.p, result.lam, result.mu), result.numbers), (place, expected))
        self.assertEqual(there.left_out, back.left_out)
        return there

    def assert_by_self_linking(self, first, second, self_linking):
        for knots, numbers in (((first, second), self_linking), ((second, first), self_linking[::-1])):
            result = compare_transverse_knots(*knots)
            self.assertEqual((result.verdict, result.reason, result.self_linking, result.p, result.numbers),
                             ('different', TransverseReason.SELF_LINKING, numbers, None, None))

    def assert_same(self, first, second):
        """'same' in both orders, with a braid that conjugates the shortened braids or a chain of moves between them.
        By the numbers it is 'undecided'."""
        for knots in ((first, second), (second, first)):
            result = compare_transverse_knots(*knots)
            self.assertEqual((result.verdict, result.p, result.numbers, result.left_out), ('same', None, None, ()))
            shortened = [(knot if isinstance(knot, Braid) else transverse_pushoff(knot)).shortened() for knot in knots]
            answer = result.conjugacy
            if result.reason is TransverseReason.BRAID_MOVES:
                self.assertTrue(check_braid_moves(*shortened, result.moves))
                self.assertIn(answer and answer.verdict, (None, 'not conjugate'))
                continue
            self.assertEqual((result.reason, result.moves), (TransverseReason.CONJUGATE_BRAIDS, None))
            self.assertEqual((answer.verdict, answer.first, answer.second), ('conjugate', *shortened))
            by = answer.by.word
            word = (*(-k for k in reversed(by)), *answer.first.word, *by)
            self.assertTrue(same_braid(Braid(answer.first.n_strands, word), answer.second))
        with no_conjugacy(transverse):
            self.assert_undecided(first, second)

    def assert_not_different(self, first, second):
        """'same' or 'undecided', with the checks for it. Returns the reason."""
        result = compare_transverse_knots(first, second)
        (self.assert_same if result.verdict == 'same' else self.assert_undecided)(first, second)
        return result.reason

    def assert_undecided(self, first, second, left_out=(), **options):
        for knots in ((first, second), (second, first)):
            result = compare_transverse_knots(*knots, **options)
            self.assertEqual((result.verdict, result.reason, result.p, result.lam, result.mu, result.numbers,
                              result.left_out, result.moves),
                             ('undecided', TransverseReason.NO_DIFFERENCE, None, None, None, None, left_out, None))

    def test_table(self):
        for name, _, lam, sl, *halves in NG_TABLE:
            with self.subTest(name=name):
                result = self.assert_different(*NG_KNOTS[name], (3, lam, 1), tuple(halves[1::2]), primes=(3,))
                self.assertEqual((result.self_linking, result.left_out), ((sl, sl), ()))
                self.assertEqual((result.conjugacy.verdict, result.conjugacy.by), ('not conjugate', None))
                self.assert_undecided(*NG_KNOTS[name], primes=(2,), max_move_steps=1000)

    def test_order_of_primes(self):
        result = self.assert_different(*NG_KNOTS['m(7_2)'], (3, 2, 1), (0, 5), primes=(5, 3, 2))
        self.assertEqual(result, compare_transverse_knots(*NG_KNOTS['m(7_2)']))
        self.assert_undecided(*NG_KNOTS['m(7_2)'], primes=())

    def test_self_linking(self):
        for braid in (Braid(1), NG_KNOTS['m(7_2)'][0]):
            sl = braid.self_linking
            self.assert_by_self_linking(braid, stabilized(braid, -1), (sl, sl - 2))

    def test_same_knot(self):
        """Longer forms, the transverse mirrors of these braids on 4 strands, and grids that differ by moves. None of
        the answers is 'different'."""
        rng, reasons = random.Random(10), []
        for name in ('m(7_2)', '9_44'):
            for braid in NG_KNOTS[name]:
                reasons.append(self.assert_not_different(braid, lengthened(rng, lengthened(rng, braid))))
                reasons.append(self.assert_not_different(braid, braid.mirror()))
        for start in (G, FIGURE_EIGHT, TREFOIL, *CHEKANOV, *NG_GRIDS['m(7_2)']):
            grid = start
            for corner in ('NE', 'SW', 'SE'):
                grid = stabilize(*grid, rng.randrange(len(grid.X)) + 1, corner)
                for _ in range(3):
                    grid = rng.choice(exchange_moves(*grid) or [grid])
            reasons.append(self.assert_not_different(diagram(start), diagram(grid)))
        self.assertEqual(collections.Counter(reason.name for reason in reasons),
                         {'CONJUGATE_BRAIDS': 10, 'BRAID_MOVES': 4, 'NO_DIFFERENCE': 1})

    def test_conjugate_braids(self):
        first, _ = NG_KNOTS['m(7_2)']
        self.assert_same(first, first.mirror())
        # primes and max_steps make no difference to 'same', and no number is computed
        with mock.patch.object(transverse, 'TransverseHomology', side_effect=AssertionError):
            for options in ({'primes': ()}, {'max_steps': 1}):
                self.assertEqual(compare_transverse_knots(first, first.mirror(), **options),
                                 compare_transverse_knots(first, first.mirror()))

    def test_not_conjugate_braids(self):
        """Braids that are not conjugate are not 'different' for that."""
        first, second = NG_KNOTS['9_48']
        self.assert_undecided(first, second, primes=(2,))
        self.assertEqual(compare_transverse_knots(first, second, primes=(2,)).conjugacy.verdict, 'not conjugate')
        for first, second in ((Braid(1), Braid(2, (-1,))), (Braid(1), NG_KNOTS['9_48'][0])):
            self.assertIsNone(compare_transverse_knots(first, second, primes=()).conjugacy)    # other sl or n_strands

    def test_conjugacy_limit(self):
        """If the search for a conjugation reaches its limit, the numbers decide, and then the moves."""
        first, second = NG_KNOTS['m(7_2)']
        self.assert_undecided(first, first.mirror(), max_conjugacy_steps=1, max_move_steps=1)
        result = compare_transverse_knots(first, first.mirror(), max_conjugacy_steps=1)
        self.assertEqual((result.verdict, result.reason, result.conjugacy.verdict),
                         ('same', TransverseReason.BRAID_MOVES, 'undecided'))
        result = self.assert_different(first, second, (3, 2, 1), (0, 5), max_conjugacy_steps=1)
        self.assertEqual(result.conjugacy.verdict, 'undecided')

    def test_braid_grid_and_plat(self):
        first, _ = NG_KNOTS['m(7_2)']
        grids = NG_GRIDS['m(7_2)']
        self.assert_same(first, diagram(grids[0]))
        self.assert_different(first, diagram(grids[1]), (3, 2, 1), (0, 5))
        # One orientation of the plat is that of the grid. The reverse has the number 5 (test_other_orientation)
        X, O = map(list, grids[0])
        plats = [PlatDiagram.from_grid(X=X, O=O, orientation_flips=[flip], lazy_disks=True) for flip in (False, True)]
        same, reverse = sorted(plats, key=lambda pd: compare_transverse_knots(first, pd).verdict, reverse=True)
        self.assert_same(first, same)
        self.assert_same(diagram(grids[0]), same)
        self.assert_different(first, reverse, (3, 2, 1), (0, 5))

    def test_orientation_of_a_plat(self):
        """The plat that from_grid makes of this grid has the reverse of its knot."""
        X, O = [8, 7, 9, 3, 6, 4, 1, 2, 5], [6, 4, 5, 8, 2, 9, 3, 7, 1]
        grid = GridDiagram.from_xo(X, O)
        self.assert_by_self_linking(grid, PlatDiagram.from_grid(X=X, O=O, lazy_disks=True), (-7, -5))
        flipped = PlatDiagram.from_grid(X=X, O=O, orientation_flips=[True], lazy_disks=True)
        self.assertEqual(compare_transverse_knots(grid, flipped).self_linking, (-7, -7))
        self.assert_same(grid, flipped)

    def test_braid_moves(self):
        """A braid and the grid of its row in Ng's table (Ng, pp. 30 to 32), whose shortened braids are not conjugate or
        have different numbers of strands, and the example of find_braid_moves."""
        for first, second, conjugacy in ((NG_KNOTS['m(7_6)'][1], diagram(NG_GRIDS['m(7_6)'][1]), 'not conjugate'),
                                         (NG_KNOTS['m(10_145)'][1], diagram(NG_GRIDS['m(10_145)'][1]), None),
                                         (Braid(3, (1, 2, 2, 2, -1, 2)), Braid(2, (1, 1, 1)), None)):
            result = compare_transverse_knots(first, second, primes=())
            self.assertEqual((result.verdict, result.reason, result.left_out),
                             ('same', TransverseReason.BRAID_MOVES, ()))
            self.assertEqual(result.conjugacy and result.conjugacy.verdict, conjugacy)
            shortened = [(knot if isinstance(knot, Braid) else transverse_pushoff(knot)).shortened()
                         for knot in (first, second)]
            self.assertTrue(check_braid_moves(*shortened, result.moves))
            self.assertEqual(compare_transverse_knots(second, first, primes=()).reason, TransverseReason.BRAID_MOVES)

    def test_moves_come_last(self):
        """The search for moves starts only if no number differs. Without a chain the answer is 'undecided', and a chain
        keeps the list of the numbers that were left out."""
        first, second = NG_KNOTS['m(7_2)']
        with mock.patch.object(transverse, 'find_braid_moves', side_effect=AssertionError):
            self.assert_different(first, second, (3, 2, 1), (0, 5))
            self.assert_by_self_linking(first, stabilized(first, -1), (1, -1))
            self.assertEqual(compare_transverse_knots(first, first.mirror()).verdict, 'same')
        with mock.patch.object(transverse, 'find_braid_moves', return_value=None) as search:
            result = compare_transverse_knots(first, second, primes=(2,), max_move_steps=7)
            self.assertEqual(result.verdict, 'undecided')
        search.assert_called_once_with(first.shortened(), second.shortened(), 7)
        longer, trefoil = Braid(3, (1, 2, 2, 2, -1, 2)), Braid(2, (1, 1, 1))
        result = compare_transverse_knots(longer, trefoil, max_steps=1)
        self.assertEqual((result.reason, len(result.left_out)), (TransverseReason.BRAID_MOVES, 5))
        braid, grid = NG_KNOTS['m(7_6)'][1], diagram(NG_GRIDS['m(7_6)'][1])    # on 4 strands
        self.assertEqual(compare_transverse_knots(braid, grid, max_steps=1).reason, TransverseReason.BRAID_MOVES)
        result = compare_transverse_knots(braid, grid, max_steps=1, max_move_steps=1)
        self.assertEqual((result.verdict, result.three_braids), ('undecided', None))

    def assert_by_three_braids(self, first, second, name, **options):
        """The verdict of compare_closed_3_braids for the shortened braids, in both orders, with the old fields as they
        are for 'undecided' and 'same'. Returns the answer."""
        for knots in ((second, first), (first, second)):
            result = compare_transverse_knots(*knots, **options)
            closed = compare_closed_3_braids(*(braid.shortened() for braid in knots))
            self.assertEqual((result.verdict, result.reason.name, result.three_braids), (closed.verdict, name, closed))
            self.assertEqual((result.p, result.lam, result.mu, result.numbers), (None,) * 4)
            self.assertEqual(result.moves, closed.moves)
            if result.verdict == 'same':
                self.assertTrue(check_braid_moves(*(braid.shortened() for braid in knots), result.moves))
        return result

    def test_closed_3_braids(self):
        """What the numbers and the moves leave open is decided. The two knots of each of the first pairs are transverse
        mirrors (Ng, p. 25), so they have the same numbers (Ng, Proposition 4.6 and p. 29)."""
        for first, second, name in ((*NEGATIVE, 'NEGATIVE_FLYPE'),
                                    (NEGATIVE[0], NEGATIVE[0].mirror(), 'NEGATIVE_FLYPE'),
                                    (NOT_INVERTIBLE, NOT_INVERTIBLE.mirror(), 'KNOT_TYPES')):
            result = self.assert_by_three_braids(first, second, name)
            self.assertEqual((result.conjugacy.verdict, result.left_out), ('not conjugate', ()))
            with no_conjugacy(transverse):
                self.assert_undecided(first, second)
        # Other numbers of strands, and numbers that are left out
        trefoil, longer = Braid(3, (1, 1, 1, -2)), Braid(3, (1, 2, 2, 2, -1, 2))
        self.assertIsNone(self.assert_by_three_braids(Braid(1), trefoil, 'KNOT_TYPES', primes=()).conjugacy)
        self.assertEqual(len(self.assert_by_three_braids(*NEGATIVE, 'NEGATIVE_FLYPE', max_steps=1).left_out), 5)
        # Chains that the search does not find with one step
        self.assert_by_three_braids(longer, Braid(2, (1, 1, 1)), 'BRAID_MOVES', max_move_steps=1)
        result = self.assert_by_three_braids(*POSITIVE, 'BRAID_MOVES', max_steps=1, max_move_steps=1)
        self.assertEqual((result.three_braids.reason.name, len(result.left_out)), ('POSITIVE_FLYPE', 5))

    def test_closed_3_braids_limit(self):
        for pair in (NEGATIVE, POSITIVE):
            result = compare_transverse_knots(*pair, max_conjugacy_steps=1, max_move_steps=1)
            self.assertEqual((result.verdict, result.reason, result.conjugacy.verdict, result.three_braids.reason),
                             ('undecided', TransverseReason.NO_DIFFERENCE, 'undecided', ThreeBraidReason.LIMIT))

    def test_closed_3_braids_come_last(self):
        """Only after the numbers and the search for moves, and only for at most 3 strands."""
        with mock.patch.object(transverse, 'compare_closed_3_braids', side_effect=AssertionError):
            unknot, trefoil = Braid(1), Braid(3, (1, 1, 1, -2))
            result = compare_transverse_knots(unknot, trefoil)
            self.assertEqual((result.verdict, result.reason, result.three_braids),
                             ('different', TransverseReason.AUGMENTATION_NUMBER, None))
            self.assertEqual(compare_transverse_knots(unknot, trefoil.mirror()), result)
            for first, second in (POSITIVE, (Braid(3, (1, 2, 2, 2, -1, 2)), Braid(2, (1, 1, 1)))):
                result = compare_transverse_knots(first, second)
                self.assertEqual((result.reason, result.three_braids), (TransverseReason.BRAID_MOVES, None))
            first, second = NG_KNOTS['m(7_2)']
            result = compare_transverse_knots(first, second, primes=(2,), max_move_steps=1)
            self.assertEqual(result.verdict, 'undecided')
        steps, homology = [], transverse.TransverseHomology

        def numbers(*arguments):
            steps.append('numbers')
            return homology(*arguments)

        def search(*arguments):
            steps.append('moves')

        def decision(*arguments):
            steps.append(arguments)
            return compare_closed_3_braids(*arguments)

        longer = [stabilized(braid) for braid in NEGATIVE]    # the shortened braids are on 3 strands
        with mock.patch.multiple(transverse, TransverseHomology=numbers, find_braid_moves=search,
                                 compare_closed_3_braids=decision):
            result = compare_transverse_knots(*longer, max_conjugacy_steps=700)
        self.assertEqual(result.reason, TransverseReason.NEGATIVE_FLYPE)
        self.assertEqual(steps, [*['numbers'] * 4, 'moves', (*(braid.shortened() for braid in longer), 700)])

    def test_closed_3_braids_switched_off(self):
        """no_conjugacy replaces the step itself, and does not rely on the test for conjugacy that the step uses."""
        step = mock.patch.object(transverse, 'compare_closed_3_braids', side_effect=AssertionError)
        with step, no_conjugacy(transverse):
            result = compare_transverse_knots(*NEGATIVE)
        self.assertEqual((result.verdict, result.three_braids.reason), ('undecided', ThreeBraidReason.LIMIT))

    def test_limit(self):
        first, second = NG_KNOTS['m(7_2)']
        everything = ((2, 1, 1), *((3, lam, mu) for lam, mu in pairs(3)))
        self.assert_undecided(first, second, everything, max_steps=1, max_move_steps=1)    # already the relations
        # Here the relations are found, but not all numbers. Every number is either right or listed
        lists = set()
        for max_steps in range(1000, 11_000, 1000):
            result = compare_transverse_knots(first, second, max_steps=max_steps, max_move_steps=1)
            back = compare_transverse_knots(second, first, max_steps=max_steps, max_move_steps=1)
            self.assertEqual((result.verdict, result.left_out), (back.verdict, back.left_out))
            unknown = []
            for p, lam, mu in everything:
                try:
                    numbers = [augmentation_number(braid.shortened(), p, lam, mu, max_steps)
                               for braid in (first, second)]
                except StepLimitError:
                    unknown.append((p, lam, mu))
                    continue
                if numbers[0] != numbers[1]:
                    self.assertEqual((result.p, result.lam, result.mu), (p, lam, mu))
                    break
            else:
                self.assertEqual(result.verdict, 'undecided')
            self.assertEqual(result.left_out, tuple(unknown), max_steps)
            lists.add(result.left_out)
        self.assertGreater(len(lists), 2)

    def test_one_knot_over_the_limit(self):
        """A number that is known for one knot only decides nothing, and its place is listed."""
        unknot, other = Braid(1), NG_KNOTS['9_48'][0]
        self.assertEqual((unknot.self_linking, other.self_linking), (-1, -1))
        self.assertEqual(augmentation_number(unknot, 3, 2, 1, 1000), 1)
        self.assert_undecided(unknot, other, ((3, 1, 1), (3, 1, 2), (3, 2, 1), (3, 2, 2)), primes=(3,), max_steps=1000)

    def test_hash_seeds(self):
        """The same answer and the same list with other values of PYTHONHASHSEED."""
        code = ("from legendrian_links.transverse import Braid, compare_transverse_knots as compare\n"
                f"knots = [Braid(b.n_strands, b.word) for b in {NG_KNOTS['m(7_6)']!r}]\n"
                "print([compare(*knots, max_steps=m, max_move_steps=500) for m in (2000, 4000, 6000, 8000, 10000, "
                "10**6)])\n"
                "print(compare(knots[0], knots[0].mirror()))\n"
                "print(compare(Braid(3, (1, 2, 2, 2, -1, 2)), Braid(2, (1, 1, 1))))\n"
                f"print(compare(*{NEGATIVE!r}))")
        processes = [subprocess.Popen([sys.executable, '-c', code], env={**os.environ, 'PYTHONHASHSEED': seed},
                                      stdout=subprocess.PIPE, text=True) for seed in ('1', '2')]
        outputs = [process.communicate()[0] for process in processes]
        self.assertEqual([process.returncode for process in processes], [0, 0])
        self.assertEqual(outputs[0], outputs[1])
        self.assertIn('different', outputs[0])
        self.assertIn('left_out=((', outputs[0])
        self.assertIn("'same'", outputs[0])

    def test_refusals(self):
        knot = Braid(1)
        for arguments, error, message in (
                ((knot, Braid(2, (1, 1))), ValueError, '2 components'), ((Braid(2), knot), ValueError, '2 components'),
                ((knot, GridDiagram.from_xo([1, 2, 3, 4], [3, 4, 1, 2])), ValueError, '2 components'),
                ((PlatDiagram(4, [], lazy_disks=True), knot), ValueError, '2 components'),
                ((PlatDiagram(2, [], num_one_handle=1, num_strands_per_handle=[2], lazy_disks=True), knot),
                 ValueError, '1-handles'),
                ((knot, (1, 1, 1)), TypeError, 'not tuple'), ((knot, knot, (2, 4)), ValueError, 'must be prime, not 4'),
                ((knot, knot, (3, 3)), ValueError, 'twice'), ((knot, knot, 3), TypeError, 'primes must be a sequence'),
                ((knot, knot, (2,), 0), ValueError, 'max_steps must be at least 1'),
                ((knot, knot, (2,), 1, 0), ValueError, 'max_conjugacy_steps must be at least 1'),
                ((knot, knot, (2,), 1, 2.0), TypeError, 'max_conjugacy_steps must be an integer'),
                ((knot, knot, (2,), 1, 1, 0), ValueError, 'max_move_steps must be at least 1'),
                ((knot, knot, (2,), 1, 1, '9'), TypeError, 'max_move_steps must be an integer')):
            with self.subTest(arguments=arguments), self.assertRaisesRegex(error, message):
                compare_transverse_knots(*arguments)


# ---- transverse stabilizations ----

Q = 2 ** 61 - 1    # a prime


def times(a, b):
    """The product of two 2 x 2 matrices over F_Q, each as (top left, top right, bottom left, bottom right)."""
    return ((a[0] * b[0] + a[1] * b[2]) % Q, (a[0] * b[1] + a[1] * b[3]) % Q,
            (a[2] * b[0] + a[3] * b[2]) % Q, (a[2] * b[1] + a[3] * b[3]) % Q)


def inverted(a):
    """The inverse of a matrix with determinant 1."""
    return a[3], -a[1] % Q, -a[2] % Q, a[0]


def random_matrix(rng):
    """A matrix in SL_2(F_Q)."""
    a, b, c = (rng.randrange(1, Q) for _ in range(3))
    return a, b, c, (1 + b * c) * pow(a, -1, Q) % Q


def acted(word, matrices):
    """What a braid makes of a tuple of matrices: sigma_i puts g h g^(-1) and g in place of g and h at the places i and
    i + 1, and its inverse goes back. Braids that give different tuples are different."""
    here = list(matrices)
    for k in word:
        i = abs(k)
        g, h = here[i - 1:i + 1]
        here[i - 1:i + 1] = (times(times(g, h), inverted(g)), g) if k > 0 else (h, times(times(inverted(h), g), h))
    return here


# Stabilizations whose words do not show it, on 4 and on 5 strands
HIDDEN_4 = [Braid(4, word) for word in (
    (2, 1, -2, 3, 2, -1, -3), (-1, 2, 3, -2, 1, 2, -3), (2, 1, -2, 3, -2, -2, -2, -1, -3),
    (2, 2, 1, -2, 3, 2, -1, 2, -3), (2, 2, 2, 1, -2, 3, 2, -1, -2, 1, 2, 2, -3))]
HIDDEN_5 = [Braid(5, word) for word in (
    (3, 2, 1, 2, -3, -3, 4, 3, 1, -4), (3, 2, 1, -2, -3, 4, 3, 2, -1, -4), (2, 1, 1, -2, -3, 4, 3, 2, 3, 2, 1, -4))]


class TestStabilization(unittest.TestCase):

    def assert_yes(self, knot, moves=None, smaller=None, **options):
        """'yes' with a chain that is replayed without same_braid, and with these moves and this B if they are given. A
        move is given as its kind, its word and by."""
        result = decide_stabilization(knot, **options)
        self.assertEqual((result.verdict, result.reason, result.p, result.lam, result.mu, result.number,
                          result.left_out), ('yes', StabilizationReason.BRAID_MOVES, None, None, None, None, ()), knot)
        given = knot if isinstance(knot, Braid) else transverse_pushoff(knot)
        self.assertEqual(result.braid, given.shortened())
        self.replay(result)
        self.assertEqual(result.smaller.self_linking, result.braid.self_linking + 2)
        self.assertEqual(result.smaller.n_components, 1)
        if result.smaller.n_strands <= 3:    # the same knot type (Ng, Theorem 1.4 (2))
            self.assertEqual(values_of(result.braid, 3, 1, 1), values_of(result.smaller, 3, 1, 1))
        if moves is not None:
            self.assertEqual([(move.kind, move.braid.word, move.by and move.by.word) for move in result.moves], moves)
        if smaller is not None:
            self.assertEqual(result.smaller, smaller)
        return result

    def replay(self, result):
        """Every move does what it says to random matrices, and the last braid is B sigma_n^(-1)."""
        rng = random.Random(3)
        matrices = [random_matrix(rng) for _ in range(12)]

        def assert_same_braid(n, first, second):
            self.assertEqual(acted(first, matrices[:n]), acted(second, matrices[:n]), result)

        n, word = result.braid.n_strands, result.braid.word
        for move in result.moves:
            m, new = move.braid.n_strands, move.braid.word
            if move.kind == 'conjugation':
                self.assertEqual((m, move.by.n_strands), (n, n))
                assert_same_braid(n, (*(-k for k in reversed(move.by.word)), *word, *move.by.word), new)
            elif move.kind == 'stabilization':
                self.assertEqual(m, n + 1)
                assert_same_braid(m, (*word, n), new)
            else:
                self.assertEqual((move.kind, m), ('destabilization', n - 1))
                assert_same_braid(n, word, (*new, m))
            n, word = m, new
        m = result.smaller.n_strands
        self.assertEqual(m, n - 1)
        assert_same_braid(n, word, (*result.smaller.word, -m))

    def assert_no(self, knot, place=None, number=None, **options):
        result = decide_stabilization(knot, **options)
        self.assertEqual((result.verdict, result.reason, result.smaller, result.moves, result.left_out),
                         ('no', StabilizationReason.AUGMENTATION_NUMBER, None, None, ()), knot)
        self.assertNotEqual((result.mu + 1) % result.p, 0)
        self.assertGreater(result.number, 0)
        if place is not None:
            self.assertEqual(((result.p, result.lam, result.mu), result.number), (place, number))
        return result

    def assert_undecided(self, knot, left_out=(), **options):
        result = decide_stabilization(knot, **options)
        self.assertEqual((result.verdict, result.reason, result.smaller, result.moves, result.p, result.lam, result.mu,
                          result.number, result.left_out),
                         ('undecided', StabilizationReason.NOTHING_FOUND, None, None, None, None, None, None, left_out))

    def test_by_hand(self):
        for knot, moves, smaller in (
                (Braid(4, (1, 1, -2, -3, 1)), [('conjugation', (1, 1, 1, -2, -3), (1, 1, -2, -3))],
                 Braid(3, (1, 1, 1, -2))),
                (Braid(4, (2, 3, -1, 2, 3)), [('conjugation', (2, 1, 2, 1, -3), (1, 2, 1, 3, 2, 1, 2, 1, -3))],
                 Braid(3, (2, 1, 2, 1))),
                (Braid(2, (-1,)), [], Braid(1)),    # Ng, Example 2.3
                (Braid(3, (-1, 2)), [], Braid(1)), (Braid(3, (-1, -2)), [], Braid(2, (-1,)))):
            with self.subTest(knot=knot):
                self.assert_yes(knot, moves, smaller)
        self.assert_no(Braid(1), (3, 2, 1), 1)    # Ng, Example 2.3

    def test_unknots(self):
        """The numbers that Ng's Example 2.3 gives at U = 0 and V = 1."""
        for p in (3, 5):
            self.assertEqual(augmentation_numbers(Braid(1), p),
                             {(lam, mu): int(lam * (1 + mu) % p == 1) for lam, mu in pairs(p)})
            self.assertEqual(augmentation_numbers(Braid(2, (-1,)), p),
                             {(lam, mu): int(mu == p - 1) for lam, mu in pairs(p)})

    def table(self):
        """The knots of Ng's table with a 'no', each with its place and its number: those over F_3 are printed there."""
        for name, _, lam, _, *halves in NG_TABLE:
            for which, number in enumerate((halves[1], halves[3])):
                if number:
                    yield name, which, (3, lam, 1), number
        for name, which, lam, mu in (('m(7_2)', 0, 1, 3), ('m(7_6)', 1, 3, 1), ('9_44', 1, 2, 3), ('10_136', 1, 1, 3)):
            yield name, which, (5, lam, mu), 1

    def check_table(self, knots, moves):
        """The answers for the knots of the table, given by name and number. moves is how many moves a 'yes' has."""
        n_no = 0
        for name, which, place, number in self.table():
            with self.subTest(name=name, which=which):
                self.assert_no(knots[name][which], place, number)
                n_no += 1
        self.assertEqual(n_no, 15)
        for name in ('m(10_145)', 'm(10_161)', '12n_591'):
            with self.subTest(name=name):
                result = self.assert_yes(knots[name][0])
                self.assertEqual([move.kind for move in result.moves], ['conjugation'] * moves)

    def test_table_of_grids(self):
        grids = {name: [diagram(grid) for grid in both] for name, both in NG_GRIDS.items()}
        self.check_table(grids, 1)
        for name, which in (('9_48', 1), ('m(10_132)', 0)):
            with self.subTest(name=name):
                self.assert_undecided(grids[name][which])

    def test_table_of_braids(self):
        self.check_table(NG_KNOTS, 0)
        for name in ('m(10_145)', 'm(10_161)', '12n_591'):
            braid = NG_KNOTS[name][0]
            self.assertEqual(decide_stabilization(braid).smaller, Braid(braid.n_strands - 1, braid.word[:-1]))

    def test_table_over_f3(self):
        for name, which in (('m(7_2)', 0), ('m(7_6)', 1), ('9_44', 1), ('10_136', 1), ('9_48', 1), ('m(10_132)', 0)):
            with self.subTest(name=name):
                self.assert_undecided(NG_KNOTS[name][which], primes=(3,))

    def test_hidden(self):
        """The limit is small enough that the words of a class must be looked at before its moves are followed."""
        for knot in (*HIDDEN_4, *HIDDEN_5):
            with self.subTest(knot=knot):
                result = self.assert_yes(knot, max_move_steps=10_000)
                self.assertGreater(len(result.moves), 0)
                if knot in HIDDEN_4:
                    self.assertLessEqual({'stabilization', 'destabilization'}, {move.kind for move in result.moves})

    def test_mu_of_minus_1(self):
        """Without a chain a stabilization is 'undecided', although it has numbers that are not 0 at mu = -1."""
        for knot in HIDDEN_4:
            with self.subTest(knot=knot):
                self.assert_undecided(knot, max_move_steps=1)
                self.assertEqual(augmentation_numbers(knot, 3), {(1, 1): 0, (1, 2): 1, (2, 1): 0, (2, 2): 1})
        self.assert_yes(Braid(2, (-1,)), [], Braid(1), max_move_steps=1)

    def test_limit(self):
        for name in ('9_48', 'm(10_161)'):
            with self.subTest(name=name):
                self.assert_undecided(NG_KNOTS[name][1], ((3, 1, 1), (3, 2, 1)), primes=(3,), max_steps=1000)
        # With fewer steps than the relations alone need
        self.assert_undecided(NG_KNOTS['9_48'][1], ((3, 1, 1), (3, 2, 1)), primes=(3,), max_steps=1, max_move_steps=1)

    def test_left_out_before_a_no(self):
        """A number over the limit decides nothing, and the function goes on to the next ones."""
        number = TransverseHomology.number

        def limited(homology, lam, mu):
            if (homology.ring.p, lam) in ((3, 2), (5, 1)):
                raise StepLimitError(1)
            return number(homology, lam, mu)

        with mock.patch.object(TransverseHomology, 'number', limited):
            result = decide_stabilization(Braid(1))
        self.assertEqual((result.verdict, (result.p, result.lam, result.mu), result.number, result.left_out),
                         ('no', (5, 2, 2), 1, ((3, 2, 1), (5, 1, 1), (5, 1, 2), (5, 1, 3))))

    def test_other_braids(self):
        trefoil = Braid(2, (1, 1, 1))
        self.assert_no(trefoil, (5, 1, 2), 1)
        self.assert_undecided(trefoil, primes=(3,))
        for knot in (Braid(2, (-1, -1, -1)), Braid(3, (1, -2, 1, -2))):
            for primes in ((3, 5), (5, 3)):
                self.assert_no(knot, (3, 2, 1), 1, primes=primes)
        for knot in NEGATIVE:
            self.assert_undecided(knot)
        self.assert_undecided(Braid(1), primes=())

    def test_plats(self):
        """Both orientations. With the first one the Legendrian knot is not a positive stabilization."""
        for crossings, tb, place, moves, smaller in (
                ([0], -2, (3, 2, 1), [], Braid(1)),
                ([0, 1, 1, 1], 0, (5, 1, 2), [('conjugation', (2, 1, 2, 1, -3), (1, 2, 1, 3, 2, 1, 2, 1, -3))],
                 Braid(3, (2, 1, 2, 1))),
                ([0, 1, 2, 2, 0, 0, 1, 1], -4, (3, 2, 1), None, Braid(3, (1, -2, 1, -2)))):
            with self.subTest(crossings=crossings):
                plats = [PlatDiagram(4 if len(crossings) > 1 else 2, crossings, orientation_flips=[flip],
                                     lazy_disks=True) for flip in (False, True)]
                self.assertEqual([(plat.knots[0]['tb'], plat.knots[0]['rot']) for plat in plats], [(tb, -1), (tb, 1)])
                self.assert_no(plats[0], place, 1)
                self.assert_yes(plats[1], moves, smaller)

    def test_refusals(self):
        knot = Braid(1)
        for arguments, error, message in (
                ((Braid(2, (1, 1)),), ValueError, '2 components'),
                ((GridDiagram.from_xo([1, 2, 3, 4], [3, 4, 1, 2]),), ValueError, '2 components'),
                ((PlatDiagram(2, [], num_one_handle=1, num_strands_per_handle=[2], lazy_disks=True),), ValueError,
                 '1-handles'),
                (('trefoil',), TypeError, 'not str'), ((knot, (2, 3)), ValueError, 'the only mu is 1 = -1'),
                ((knot, (3, 4)), ValueError, 'must be prime, not 4'), ((knot, (3, 3)), ValueError, 'twice'),
                ((knot, 3), TypeError, 'primes must be a sequence'),
                ((knot, (3,), 0), ValueError, 'max_steps must be at least 1'),
                ((knot, (3,), 1, 0), ValueError, 'max_move_steps must be at least 1'),
                ((knot, (3,), 1, '9'), TypeError, 'max_move_steps must be an integer')):
            with self.subTest(message=message), self.assertRaisesRegex(error, message):
                decide_stabilization(*arguments)

    def test_wrong_chain(self):
        """A wrong chain from the search is an error and not an answer."""
        wrong_by = Step('conjugation', 4, (1, 1, 1, -2, -3), (1,))
        for found in (([], (1, 1, 1)), ([], (1, 1, 1, -2)), ([wrong_by], (1, 1, 1, -2))):
            with (mock.patch.object(transverse, 'find_stabilization', return_value=found),
                  self.assertRaisesRegex(RuntimeError, 'decide_stabilization has a bug')):
                decide_stabilization(Braid(4, (1, 1, -2, -3, 1)))

    def test_relation_of_a_stabilization(self):
        """For B sigma_n^(-1) the entry (n, n) of the second matrix of Ng's Definition 2.1 is
        -V - mu - c mu U a_(n(n+1)). At U = 0 and V = 1 it is -1 - mu, and so is Ng's d_00 (p. 16) there."""
        rng, n_cases = random.Random(5), 0
        for _ in range(60):
            n = rng.randrange(1, 4)
            smaller = Braid(1) if n == 1 else random_knot(rng, n, 7)
            knot = stabilized(smaller, -1)
            # The new strand comes first in Ng's numbering
            new_first = Braid(n + 1, (*(k + 1 if k > 0 else k - 1 for k in smaller.word), -1))
            for p in (3, 5):
                lam, mu = rng.randrange(1, p), rng.randrange(1, p)
                c = 1 if n > 1 else pow(lam, -1, p) * pow(mu, knot.writhe, p)
                for U, V in ((0, 1), (rng.randrange(p), rng.randrange(p))):
                    ring = PolynomialRing(p, n * (n + 1), 10 ** 7)
                    split = split_braid(ring, n + 1, knot.word, 0)
                    entry = relations(ring, split, knot.writhe, lam, mu, U, V)[2 * ((n - 1) * (n + 1) + n - 1) + 1]
                    variable, = ring.variable(variable_number(n + 1, n - 1, n))
                    expected = {0: (-V - mu) % p, variable: -c * mu * U % p}
                    self.assertEqual(entry, nonzero(expected), (knot, p, lam, mu, U, V))
                    n_cases += 1
                split = split_braid(ring, n + 1, new_first.word, 0)
                self.assertEqual(relations(ring, split, knot.writhe, lam, mu)[1], nonzero({0: (-1 - mu) % p}))
        self.assertEqual(n_cases, 240)

    def test_numbers_one_by_one(self):
        """The number of a 'no' over F_3, counted by the definitions."""
        rng, n_no = random.Random(6), 0
        while n_no < 24:
            result = decide_stabilization(random_knot(rng, 2 + n_no % 2, 8), primes=(3,), max_move_steps=2000)
            if result.verdict != 'no' or result.braid.n_strands > 3:
                continue
            n_no += 1
            case = result.lam, result.mu, 0, 1
            self.assertEqual(counted_one_by_one(result.braid, 3, [case]), {case: result.number}, result.braid)

    def test_other_braids_of_a_knot(self):
        """Braids of the same transverse knot, and of its mirror, never have the answers 'yes' and 'no'."""
        rng, verdicts = random.Random(7), collections.Counter()
        options = {'max_move_steps': 2000}
        for i in range(100):
            knot = random_knot(rng, 2 + i % 3, 8)
            results = [decide_stabilization(braid, **options) for braid in (
                knot, conjugated(rng, knot), stabilized(knot), lengthened(rng, knot), knot.mirror())]
            found = {result.verdict for result in results}
            self.assertFalse({'yes', 'no'} <= found, knot)
            self.assertLessEqual(len({(result.p, result.lam, result.mu, result.number) for result in results
                                      if result.verdict == 'no'}), 1, knot)
            for result in results:
                if result.verdict == 'yes':
                    self.replay(result)
            verdicts[results[0].verdict] += 1
        self.assertEqual(verdicts.total(), 100)
        self.assertGreaterEqual(min(verdicts['yes'], verdicts['no']), 30, verdicts)

    def test_random_stabilizations(self):
        """A stabilization in other words is never 'no', and the search finds nearly all of these."""
        rng, verdicts = random.Random(9), collections.Counter()
        for i in range(100):
            knot = stabilized(random_knot(rng, 2 + i % 3, 8), -1)
            for _ in range(1 + i % 2):
                knot = lengthened(rng, knot)
            result = decide_stabilization(knot, primes=(3,), max_move_steps=10_000)
            verdicts[result.verdict] += 1
            if result.verdict == 'yes':
                self.assert_yes(knot, primes=(3,), max_move_steps=10_000)
        self.assertEqual((verdicts.total(), verdicts['no']), (100, 0))
        self.assertGreaterEqual(verdicts['yes'], 95)


class TestRefusals(unittest.TestCase):
    def test_numbers(self):
        trefoil = Braid(2, (1, 1, 1))
        for arguments, error, message in (((trefoil, 4, 1, 1), ValueError, 'p must be prime, not 4'),
                                          ((trefoil, 1, 1, 1), ValueError, 'p must be prime, not 1'),
                                          ((trefoil, 3.0, 1, 1), TypeError, 'p must be an integer'),
                                          ((trefoil, 3, 0, 1), ValueError, 'lam must not be 0 mod p'),
                                          ((trefoil, 3, 1, 6), ValueError, 'mu must not be 0 mod p'),
                                          ((trefoil, 3, 1, 0.5), TypeError, 'mu must be an integer'),
                                          ((trefoil, 3, 1, 1, 0), ValueError, 'max_steps must be at least 1'),
                                          ((trefoil, 3, 1, 1, None), TypeError, 'max_steps must be an integer'),
                                          ((Braid(2, (1, 1)), 3, 1, 1), ValueError, '2 components'),
                                          ((Braid(2), 3, 1, 1), ValueError, '2 components'),
                                          (((1, 1, 1), 3, 1, 1), TypeError, 'Expected a Braid, not tuple')):
            with self.subTest(arguments=arguments):
                with self.assertRaisesRegex(error, message):
                    augmentation_number(*arguments)
                if 'lam' not in message and 'mu' not in message:
                    with self.assertRaisesRegex(error, message):
                        augmentation_numbers(*arguments[:2], *arguments[4:])

    def test_pushoff(self):
        for thing, error, message in (
                (GridDiagram.from_xo([1, 2, 3, 4], [3, 4, 1, 2]), ValueError, 'this grid has 2 components'),
                (PlatDiagram(4, [], lazy_disks=True), ValueError, 'this plat has 2 components'),
                (PlatDiagram(2, [], num_one_handle=1, num_strands_per_handle=[2], lazy_disks=True), ValueError,
                 '1-handles'),
                (Braid(1), TypeError, 'not Braid'), ([1, 2], TypeError, 'not list')):
            with self.subTest(thing=thing), self.assertRaisesRegex(error, message):
                transverse_pushoff(thing)

    def test_residues(self):
        braid = NG_KNOTS['m(7_2)'][1]
        self.assertEqual(augmentation_number(braid, 3, -1, 4), augmentation_number(braid, 3, 2, 1))


if __name__ == "__main__":
    unittest.main()
