"""Transverse links given by braids (transverse_links.py and the components of a Braid in transverse.py).

EENS is Ekholm, Etnyre, Ng and Sullivan, arXiv:1010.0450v2, Survey is Ng, arXiv:1210.4803v2, AENV is Aganagic, Ekholm,
Ng and Vafa, arXiv:1304.5778v2, and DET is Dalton, Etnyre and Traynor, arXiv:2107.12323v2.
"""
import collections
import contextlib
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

from legendrian_links import transverse_links
from legendrian_links.algebra import transverse_link_homology
from legendrian_links.algebra.braid_conjugacy import normal_form
from legendrian_links.algebra.braid_moves import power_word
from legendrian_links.algebra.transverse_homology import PolynomialRing, StepLimitError, variable_number
from legendrian_links.algebra.transverse_link_homology import (
    TransverseLinkHomology,
    best_rotation,
    labels_after,
    link_action,
)
from legendrian_links.atlas import ATLAS_LINKS, grid as atlas_grid, plat as atlas_plat
from legendrian_links.grid_diagrams import GridDiagram
from legendrian_links.grid_moves import XO, exchange_moves, stabilize
from legendrian_links.plat_diagram import PlatDiagram
from legendrian_links.transverse import (
    Braid,
    BraidMove,
    augmentation_numbers,
    braid_conjugacy,
    check_braid_moves,
    compare_transverse_knots,
    find_braid_moves,
    transverse_pushoff,
)
from legendrian_links.transverse_links import (
    RemovedOrder,
    TransverseLinkReason,
    compare_transverse_links,
    link_augmentation_number,
    link_augmentation_numbers,
    transverse_link_pushoff,
)
from test_braid_moves import changed, random_swap
from test_grid_equivalence import FIGURE_EIGHT, G, diagram
from test_transverse import (
    NG_GRIDS,
    NG_KNOTS,
    lengthened,
    matrices_of_numbers,
    no_conjugacy,
    nonzero,
    plat_of,
    product,
    random_knot,
    stabilized,
)

M72_LINK = Braid(5, (3, 3, -2, 3, 2, 1, 1, 2, -1, 4, 4))    # Ng's first braid of m(7_2) with an unknot around it


def random_braid(rng, n_strands, max_length):
    """A random braid, whose closure can have any number of components."""
    letters = [k for k in range(1 - n_strands, n_strands) if k]
    return Braid(n_strands, [rng.choice(letters) for _ in range(rng.randrange(max_length + 1) if letters else 0)])


def component_alone(braid, component):
    """The braid of the strands of one component, with the other strands deleted."""
    labels, word = list(braid.strand_components), []
    for k in braid.word:
        above = labels[:abs(k)].count(component)
        if labels[abs(k) - 1] == labels[abs(k)] == component:
            word.append(above if k > 0 else -above)
        labels = labels_after(labels, [k])
    return Braid(braid.strand_components.count(component), word)


def linking_numbers(braid):
    return {pair: braid.linking_number(*pair) for pair in itertools.combinations(range(braid.n_components), 2)}


class TestComponents(unittest.TestCase):
    def test_by_hand(self):
        for braid, components, sl, linking in (
                (Braid(2, (1, 1)), (0, 1), (-1, -1), [1]),
                (Braid(3, (1, -2, 1, -2, 1)), (0, 1, 1), (-1, -1), [0]),
                (Braid(3, (1, 1, 2, 2)), (0, 1, 2), (-1, -1, -1), [1, 0, 1]),
                (M72_LINK, (0, 0, 0, 0, 1), (1, -1), [1])):
            with self.subTest(braid=braid):
                self.assertEqual((braid.strand_components, braid.self_linking_numbers), (components, sl))
                self.assertEqual(list(linking_numbers(braid).values()), linking)
                self.assertEqual([braid.linking_number(b, a) for a, b in linking_numbers(braid)], linking)

    def test_random(self):
        """Each component alone is a knot with this sl, and w - n is the sum of the sl and twice the linking numbers."""
        rng, seen = random.Random(1), set()
        for _ in range(300):
            braid = random_braid(rng, rng.randrange(1, 6), 12)
            components, sl = braid.strand_components, braid.self_linking_numbers
            seen.add(braid.n_components)
            with self.subTest(braid=braid):
                firsts = [components.index(c) for c in range(braid.n_components)]
                self.assertEqual((firsts, firsts[0]), (sorted(firsts), 0))
                self.assertEqual(sum(sl) + 2 * sum(linking_numbers(braid).values()), braid.self_linking)
                for c in range(braid.n_components):
                    alone = component_alone(braid, c)
                    self.assertEqual((alone.n_components, alone.self_linking), (1, sl[c]))
        self.assertEqual(seen, {1, 2, 3, 4, 5})

    def test_refusals(self):
        for a, b in ((0, 0), (0, 2), (-1, 0)):
            with self.subTest(a=a, b=b), self.assertRaisesRegex(ValueError, 'two different components'):
                Braid(2, (1, 1)).linking_number(a, b)


class TestShortened(unittest.TestCase):
    def test_links(self):
        """The same sl and linking numbers, in some order of the components."""
        rng, shorter_words, renumbered = random.Random(2), 0, 0
        for _ in range(300):
            braid = random_braid(rng, rng.randrange(2, 6), 10)
            shorter = braid.shortened()
            sl, linking = shorter.self_linking_numbers, linking_numbers(shorter)
            orders = [order for order in itertools.permutations(range(braid.n_components))
                      if braid.self_linking_numbers == tuple(sl[c] for c in order)
                      and all(number == linking[min(order[a], order[b]), max(order[a], order[b])]
                              for (a, b), number in linking_numbers(braid).items())]
            with self.subTest(braid=braid):
                self.assertEqual(shorter.n_components, braid.n_components)
                self.assertTrue(orders)
                self.assertEqual(shorter.shortened(), shorter)
            shorter_words += shorter != braid
            renumbered += tuple(range(braid.n_components)) not in orders
        self.assertGreater(shorter_words, 100)
        self.assertGreater(renumbered, 0)



def units(p, r):
    """All tuples of r nonzero elements of F_p."""
    return list(itertools.product(range(1, p), repeat=r))


def nonzero_numbers(braid, p, **options):
    return nonzero(link_augmentation_numbers(braid, p, **options))


# ---- a second way to count, by the definitions and with numbers only ----

def own_components(n, word):
    """The component of each strand and the sum of the signs of the crossings of each component with itself."""
    at = list(range(n))    # the strand at each place
    crossings = []
    for k in word:
        crossings.append((at[abs(k) - 1], at[abs(k)], 1 if k > 0 else -1))
        at[abs(k) - 1], at[abs(k)] = at[abs(k)], at[abs(k) - 1]
    joined = list(range(n))
    for _ in range(n):    # the least strand that each strand leads to
        for place, strand in enumerate(at):
            joined[place] = joined[strand] = min(joined[place], joined[strand])
    components = [sorted(set(joined)).index(least) for least in joined]
    writhes = [sum(sign for i, j, sign in crossings if components[i] == components[j] == c)
               for c in range(max(components) + 1)]
    return components, writhes


def moved(a, mt, letter, p):
    """The images of the numbers a_ij and mt_i, for i and j from 0 on, under a letter put into its formulas (EENS,
    p. 3)."""
    k, m = abs(letter), abs(letter) + 1
    q = mt[k] * pow(mt[m], -1, p)
    b = [row[:] for row in a]
    for i in set(range(len(a))) - {k, m}:
        if letter > 0:
            b[m][i], b[i][m] = a[k][i], a[i][k]
            b[k][i] = a[m][i] - a[m][k] * a[k][i]
            b[i][k] = a[i][m] - (1 if i < k else q) * a[i][k] * a[k][m]
        else:
            b[k][i], b[i][k] = a[m][i], a[i][m]
            b[m][i] = a[k][i] - a[k][m] * a[m][i]
            b[i][m] = a[i][k] - (q if i < k else 1) * a[i][m] * a[m][k]
    b[k][m], b[m][k] = (-a[m][k], -q * a[k][m]) if letter > 0 else (-q * a[m][k], -a[k][m])
    mt = mt[:]
    mt[k], mt[m] = mt[m], mt[k]
    return [[x % p for x in row] for row in b], mt


def phi_matrices(braid, a, strand_mus, p):
    """PhiL and PhiR at the numbers a_ij, read off the action on a braid with a strand 0: with a_l0 = a_0l = 1 for l = m
    and 0 for the other l, the image of a_i0 is the entry (i, m) of PhiL and that of a_0j the entry (m, j) of PhiR."""
    n = braid.n_strands
    left, right = [[0] * n for _ in range(n)], [[0] * n for _ in range(n)]
    for m in range(n):
        extended = [[0, *(int(i == m) for i in range(n))]] + [[int(i == m), *row] for i, row in enumerate(a)]
        mt = [1, *strand_mus]
        for letter in braid.word:
            extended, mt = moved(extended, mt, letter, p)
        for i in range(n):
            left[i][m], right[m][i] = extended[i + 1][0], extended[0][i + 1]
    return left, right


def scaled(a, strand_mus, U):
    """The matrix AU at numbers a_ij, which is A for U = 1 (EENS, pp. 3 and 4)."""
    return [[U + strand_mus[i] if i == j else x * (U if i < j else strand_mus[j]) for j, x in enumerate(row)]
            for i, row in enumerate(a)]


def counted_one_by_one(braid, p, cases):
    """The numbers for the cases (lambdas, mus, U): the matrices of numbers for which both matrices of EENS, Theorem
    1.3, are 0."""
    n, indices = braid.n_strands, range(braid.n_strands)
    components, writhes = own_components(n, braid.word)
    counts = dict.fromkeys(cases, 0)
    for mus in {case[1] for case in cases}:
        same_mus, strand_mus = [case for case in cases if case[1] == mus], [mus[c] for c in components]
        for a in matrices_of_numbers(n, p):
            left, right = phi_matrices(braid, a, strand_mus, p)
            A = scaled(a, strand_mus, 1)
            image = product(product(left, A), right)
            for case in same_mus:
                lams, _, U = case
                La = [1] * n
                for c, lam in enumerate(lams):
                    La[components.index(c)] = lam * pow(mus[c], writhes[c], p) % p
                rest = product(scaled(a, strand_mus, U), right)
                counts[case] += all(
                    (A[i][j] * La[j] + rest[i][j]) % p == 0
                    and (-pow(La[i], -1, p) * A[i][j] * La[j] + image[i][j]) % p == 0 for i in indices for j in indices)
    return counts


# ---- the action and the relations ----

class TestDocstrings(unittest.TestCase):
    def test_examples(self):
        result = doctest.testmod(transverse_links)
        self.assertGreater(result.attempted, 0)
        self.assertEqual(result.failed, 0)


class TestAction(unittest.TestCase):
    def test_printed_matrices(self):
        """EENS, pp. 20 and 21, on 2 strands."""
        ring = PolynomialRing(5, 2, 100)
        one, a12, a21 = ring.constant(1), ring.variable(0), ring.variable(1)
        minus_a12, minus_a21 = (ring.combination((-1, a, one)) for a in (a12, a21))
        positive, negative = (link_action(ring, [k], [1, 1]) for k in (1, -1))
        self.assertEqual(positive.left, [[minus_a21, one], [one, {}]])
        self.assertEqual(positive.right, [[minus_a12, one], [one, {}]])
        self.assertEqual(negative.right, [[{}, one], [one, minus_a21]])

    def test_against_numbers(self):
        """The matrices of the action against their definition, and phi_B(A) = PhiL_B A PhiR_B (EENS, p. 3), at random
        numbers."""
        rng = random.Random(3)
        for _ in range(60):
            n, p = rng.randrange(2, 5), rng.choice((3, 5, 7))
            braid = random_braid(rng, n, 7)
            strand_mus = rng.choices(range(1, p), k=n)    # any values, not only one for each component
            ring = PolynomialRing(p, n * (n - 1), 10 ** 7)
            a = [[0 if i == j else rng.randrange(p) for j in range(n)] for i in range(n)]

            def at_a(f):
                for i, j in itertools.permutations(range(n), 2):
                    f = ring.substitute(f, variable_number(n, i, j), ring.constant(a[i][j]))
                return f.get(0, 0)

            images, left, right = ([[at_a(f) for f in row] for row in matrix]
                                   for matrix in link_action(ring, braid.word, strand_mus))
            with self.subTest(braid=braid, p=p, a=a, strand_mus=strand_mus):
                self.assertEqual((left, right), phi_matrices(braid, a, strand_mus, p))
                after = scaled(images, labels_after(strand_mus, braid.word), 1)
                before = product(product(left, scaled(a, strand_mus, 1)), right)
                self.assertEqual([[x % p for x in row] for row in before], [[x % p for x in row] for row in after])

    def test_inverse(self):
        rng = random.Random(4)
        for p, n in itertools.product((3, 5), (2, 3, 4)):
            word, strand_mus = random_braid(rng, n, 5).word, rng.choices(range(1, p), k=n)
            ring = PolynomialRing(p, n * (n - 1), 10 ** 7)
            self.assertEqual(link_action(ring, [*word, *(-k for k in reversed(word))], strand_mus),
                             link_action(ring, [], strand_mus))

    def test_common_factor(self):
        """A common factor of all mus changes neither the action nor its steps, so one action is kept for all these."""
        rng = random.Random(5)
        for _ in range(20):
            n, p = rng.randrange(2, 5), rng.choice((3, 5, 7))
            braid, strand_mus, factor = random_braid(rng, n, 7), rng.choices(range(1, p), k=n), rng.randrange(1, p)
            results = []
            for mus in (strand_mus, [mu * factor % p for mu in strand_mus]):
                ring = PolynomialRing(p, n * (n - 1), 10 ** 7)
                results.append((link_action(ring, braid.word, mus), ring.steps))
            self.assertEqual(*results)
        for braid, p, n_actions in ((Braid(2, (1, 1, 1)), 5, 1), (Braid(2, (1, 1)), 3, 2), (Braid(2, (1, 1)), 5, 4),
                                    (Braid(3, (1, 1, 2, 2)), 3, 4)):
            homology, r = TransverseLinkHomology(braid.n_strands, braid.word, p, 10 ** 6), braid.n_components
            for lams, mus in itertools.product(units(p, r), repeat=2):
                alone = TransverseLinkHomology(braid.n_strands, braid.word, p, 10 ** 6)
                self.assertEqual(homology.number(lams, mus), alone.number(lams, mus))
            self.assertEqual(len(homology.actions), n_actions, (braid, p))

    def test_against_all_values(self):
        """The numbers against a count over all values of the a_ij, for U = 0 and for another U."""
        rng, found = random.Random(6), dict.fromkeys((1, 2, 3), 0)
        for n, p, n_braids in ((1, 3, 1), (2, 2, 10), (2, 3, 12), (3, 2, 25), (3, 3, 9)):
            for _ in range(n_braids):
                braid = random_braid(rng, n, 7)
                r, homology = braid.n_components, TransverseLinkHomology(n, braid.word, p, 10 ** 7)
                every = {(lams, mus, U): homology.number(lams, mus, U) for lams, mus in
                         itertools.product(units(p, r), repeat=2) for U in (0, rng.randrange(1, p))}
                known = nonzero(every)
                cases = {*rng.sample(sorted(known), min(4, len(known))), *rng.sample(sorted(every), min(4, len(every)))}
                with self.subTest(braid=braid, p=p):
                    self.assertEqual({case: every[case] for case in cases}, counted_one_by_one(braid, p, cases))
                found[r] += len(cases & known.keys())
        self.assertGreater(min(found.values()), 5, found)


# ---- numbers ----

# {(lams, mus): number} over F_3 for all numbers that are not 0, and the one number over F_2
SMALL_LINKS = [
    (2, (), {((2, 2), (1, 1)): 1}, 0),
    (2, (1, 1), {((1, 1), (2, 2)): 2, ((1, 2), (1, 2)): 2, ((2, 1), (2, 1)): 2, ((2, 2), (1, 1)): 5}, 1),
    (2, (-1, -1), {((2, 2), (1, 1)): 1}, 0),
    (2, (1, 1, 1, 1), {((2, 2), (1, 1)): 1, ((2, 2), (1, 2)): 2, ((2, 2), (2, 1)): 2}, 0),
    (2, (-1, -1, -1, -1), {((1, 1), (1, 2)): 2, ((1, 1), (2, 1)): 2, ((2, 2), (1, 1)): 5, ((2, 2), (2, 2)): 2}, 1),
    (3, (1, -2, 1, -2, 1), {((1, 1), (2, 2)): 2, ((1, 2), (1, 2)): 2, ((2, 1), (2, 1)): 2, ((2, 2), (1, 1)): 5}, 1),
    (3, (1, 1, 2, 2), {((1, 1, 2), (2, 2, 1)): 2, ((1, 2, 2), (1, 2, 1)): 2, ((2, 1, 1), (1, 2, 2)): 2,
                       ((2, 1, 2), (1, 1, 2)): 10, ((2, 1, 2), (2, 1, 1)): 10, ((2, 2, 1), (1, 2, 1)): 2,
                       ((2, 2, 2), (1, 1, 1)): 25, ((2, 2, 2), (2, 1, 2)): 4}, 0),
    (3, (1, -2, 1, -2, 1, -2), {((1, 1, 1), (2, 2, 2)): 4, ((1, 1, 2), (1, 1, 2)): 4, ((1, 2, 1), (1, 2, 1)): 4,
                                ((2, 1, 1), (2, 1, 1)): 4, ((2, 2, 2), (1, 1, 1)): 1}, 1),
]
# Braids of Ng's table with the letters 4, 4, which add an unknot with sl = -1 that links the knot once: the word, the
# sl of the components and the numbers over F_3 that are not 0
KNOT_AND_UNKNOT = {
    'm(7_2)': (((3, 3, -2, 3, 2, 1, 1, 2, -1, 4, 4), (1, -1), {((1, 1), (2, 2)): 2, ((2, 1), (2, 1)): 2}),
               ((3, 3, -2, 3, 2, -1, 2, 1, 1, 4, 4), (1, -1),
                {((1, 1), (2, 2)): 2, ((1, 2), (1, 2)): 10, ((2, 1), (2, 1)): 2, ((2, 2), (1, 1)): 25})),
    'm(7_6)': (((1, -2, 1, -2, -3, 2, 3, 3, 3, 4, 4), (-1, -1),
                {((1, 1), (2, 2)): 2, ((1, 2), (1, 2)): 10, ((2, 1), (2, 1)): 2, ((2, 2), (1, 1)): 25}),
               ((1, -2, 1, -2, 3, 3, 3, 2, -3, 4, 4), (-1, -1), {((1, 1), (2, 2)): 2, ((2, 1), (2, 1)): 2})),
}


class TestNumbers(unittest.TestCase):
    def test_knots(self):
        """For a knot the numbers are those of transverse.augmentation_numbers."""
        rng = random.Random(7)
        knots = [(braid, 3) for name in ('m(7_2)', 'm(7_6)', '9_44') for braid in NG_KNOTS[name]]
        knots += [(Braid(1), 5), *((random_knot(rng, n, 7), p) for n in (2, 3) for p in (2, 3, 5) for _ in range(4))]
        for braid, p in knots:
            with self.subTest(braid=braid, p=p):
                self.assertEqual(link_augmentation_numbers(braid, p),
                                 {((lam,), (mu,)): number for (lam, mu), number in
                                  augmentation_numbers(braid, p).items()})

    def test_small_links(self):
        for n, word, over_f3, over_f2 in SMALL_LINKS:
            with self.subTest(word=word):
                braid = Braid(n, word)
                numbers = link_augmentation_numbers(braid, 3)
                self.assertEqual(nonzero(numbers), over_f3)
                self.assertEqual(list(numbers), list(itertools.product(units(3, braid.n_components), repeat=2)))
                ones = (1,) * braid.n_components
                self.assertEqual(link_augmentation_numbers(braid, 2), {(ones, ones): over_f2})
        for word, n_numbers, total in (((1, 1), 22, 85), ((1, 1, 1, 1), 18, 69)):
            numbers = nonzero_numbers(Braid(2, word), 5)
            self.assertEqual((len(numbers), sum(numbers.values())), (n_numbers, total))

    def check_knot_and_unknot(self, name, half):
        word, sl, over_f3 = KNOT_AND_UNKNOT[name][half]
        braid = Braid(5, word)
        self.assertEqual((braid.self_linking_numbers, braid.linking_number(0, 1)), (sl, 1))
        self.assertEqual(nonzero_numbers(braid, 3), over_f3)
        self.assertEqual(link_augmentation_numbers(braid, 2), {((1, 1), (1, 1)): 1})

    @pytest.mark.slow
    def test_m72_first(self):
        self.check_knot_and_unknot('m(7_2)', 0)

    @pytest.mark.slow
    def test_m72_second(self):
        self.check_knot_and_unknot('m(7_2)', 1)

    @pytest.mark.slow
    def test_m76_first(self):
        self.check_knot_and_unknot('m(7_6)', 0)

    @pytest.mark.slow
    def test_m76_second(self):
        self.check_knot_and_unknot('m(7_6)', 1)

    def test_torus_links(self):
        """Components with the same sl can be exchanged (DET, Theorem 1.3), so permuting them keeps the numbers."""
        for n, word, p in (*((2, word, p) for word in ((1,) * 2, (1,) * 4, (1,) * 6, (-1,) * 2, (-1,) * 4)
                             for p in (3, 5)), (3, (1, 2) * 3, 3)):
            numbers = link_augmentation_numbers(Braid(n, word), p)
            self.assertTrue(nonzero(numbers))
            for order in itertools.permutations(range(n)):
                with self.subTest(word=word, p=p, order=order):
                    self.assertEqual({(tuple(lams[c] for c in order), tuple(mus[c] for c in order)): number
                                      for (lams, mus), number in numbers.items()}, numbers)


# The sets of equations of the augmentation varieties in AENV, with the components counted from 1 as there: p. 48 (Hopf
# link), Section 7.1 (torus links), Section 7.3 (Whitehead link) and p. 121 (the connected sum of two Hopf links, whose
# middle strand is component 3 there and 2 here). For each prime, the number of points where the count is not 0
def unknot(c):
    return f'Q - l{c} - m{c} + l{c}*m{c}'


PRINTED = {
    'Hopf link': (2, (1, 1), {3: 14, 5: 112}, [(unknot(1), unknot(2)), ('l1 - m2', 'l2 - m1')]),
    'T(2,4)': (2, (1,) * 4, {3: 10, 5: 100}, [
        (unknot(1), unknot(2)), ('l1*m1**2 - l2*m2**2', 'm1*l1**2 + (-m1*m2**2 + Q*m2)*l1 - m2**3')]),
    'T(2,6)': (2, (1,) * 6, {5: 100}, [
        (unknot(1), unknot(2)),
        ('l1*m1**3 - l2*m2**3',
         'm1**3*l1**3 + (-m1**3*m2**3 + Q*m1**2*m2**2 - m1**2*m2**2)*l1**2'
         ' + (Q*m1*m2**4 - m1*m2**4 - Q**2*m2**3)*l1 + m2**6')]),
    'Whitehead link': (3, (1, -2, 1, -2, 1), {3: 9}, [
        (unknot(1), unknot(2)),
        ('(l1*m1 - l1*m2 - m1*m2 + Q)*l2 + l1*m1*m2 - Q*l1 - Q*m1 + Q*m2',
         'm1**2*m2*l1**4'
         ' + (-m1**2*m2**2 - Q*m1**2*m2 + Q*m1*m2**2 + 2*Q*m1*m2 - Q*m1**2 - Q**2*m2 + Q**2*m1)*l1**3'
         ' + (Q*m1**2*m2**2 + Q*m1**2*m2 - 2*Q*m1*m2**2 + Q**2*m1**2 - 4*Q**2*m1*m2 + Q**2*m2**2 - 2*Q**2*m1'
         ' + Q**2*m2 + Q**3)*l1**2'
         ' + (-Q**2*m1**2*m2 + Q**2*m1*m2**2 + 2*Q**2*m1*m2 - Q**2*m2**2 + Q**3*m1 - Q**3*m2 - Q**3)*l1'
         ' + Q**3*m2')]),
    'T(3,3)': (3, (1, 2) * 3, {3: 36}, [
        (unknot(1), unknot(2), unknot(3)), ('l1 - m2', 'l2 - m1', unknot(3)), ('l1 - m3', 'l3 - m1', unknot(2)),
        ('l2 - m3', 'l3 - m2', unknot(1)),
        ('l1*m1 - l2*m2', 'l1*m1 - l3*m3', 'm1*l1**3 - m1*m2*m3*l1**2 - Q*m2*m3*l1 + m2**2*m3**2')]),
    'chain': (3, (1, 1, 2, 2), {3: 34}, [
        (unknot(1), unknot(2), unknot(3)), ('l1 - m2', 'l2 - m1', unknot(3)), ('l3 - m2', 'l2 - m3', unknot(1)),
        ('l1 - m2', 'l3 - m2', '(Q - m2)*l2 + m1*m3*(m2 - 1)')]),
}


class TestPrintedVarieties(unittest.TestCase):
    def test_equations(self):
        """Every point with a number that is not 0 is on the printed variety. In the variables of the Survey, which AENV
        uses, it is lambda_c = -l_c, mu_c = -m_c and U = Q (Survey, p. 35). sl = -1 for all components here, so that La
        has no power of U."""
        for name, (n, word, n_points, sets) in PRINTED.items():
            braid = Braid(n, word)
            r = braid.n_components
            self.assertEqual(set(braid.self_linking_numbers), {-1})
            compiled = [[compile(equation, name, 'eval') for equation in equations] for equations in sets]
            for p, expected in n_points.items():
                homology, points = TransverseLinkHomology(n, word, p, 10 ** 6), 0
                for ls, ms, Q in itertools.product(units(p, r), units(p, r), range(1, p)):
                    if not homology.number([-x % p for x in ls], [-x % p for x in ms], Q):
                        continue
                    points += 1
                    values = {'Q': Q, **{f'l{c + 1}': x for c, x in enumerate(ls)},
                              **{f'm{c + 1}': x for c, x in enumerate(ms)}}
                    self.assertTrue(any(all(eval(equation, values) % p == 0 for equation in equations)
                                        for equations in compiled), (name, p, ls, ms, Q))
                self.assertEqual(points, expected, (name, p))


# ---- invariance ----

def conjugated_with(braid, labels, conjugator):
    """The braid c^(-1) B c with the labels of its strands."""
    return (Braid(braid.n_strands, [*(-k for k in reversed(conjugator)), *braid.word, *conjugator]),
            labels_after(labels, conjugator))


def rotated(braid, labels, place):
    return Braid(braid.n_strands, braid.word[place:] + braid.word[:place]), labels_after(labels, braid.word[:place])


def with_pair(braid, labels, place, k):
    return Braid(braid.n_strands, (*braid.word[:place], k, -k, *braid.word[place:])), labels


def followed(braid, labels, p):
    """The nonzero numbers of a braid, with lams and mus for the components in the order of the labels."""
    components, r = braid.strand_components, braid.n_components
    place = {labels[components.index(c)]: c for c in range(r)}    # the component of the braid with each label
    return {tuple(tuple(values[place[label]] for label in range(r)) for values in key): number
            for key, number in nonzero_numbers(braid, p).items()}


class TestInvariance(unittest.TestCase):
    def test_same_transverse_link(self):
        """Conjugation, rotation, a pair k, -k, positive stabilization, all together and shortened(), with the
        components followed through the moves."""
        rng = random.Random(8)
        seen, stabilized_with_writhe, told_apart = set(), 0, 0
        for n, p, n_braids in ((2, 2, 4), (2, 3, 16), (3, 2, 6), (3, 3, 30)):
            for _ in range(n_braids):
                braid = random_braid(rng, n, 7)
                labels, letters = list(braid.strand_components), [k for k in range(1 - n, n) if k]
                r, numbers = braid.n_components, nonzero_numbers(braid, p)
                seen.add(r)
                conjugate = conjugated_with(braid, labels, rng.choices(letters, k=2))
                place = rng.randrange(len(braid.word) + 1)
                longer = with_pair(*conjugate, place, rng.choice(letters))
                moved_braids = [conjugate, rotated(braid, labels, place), with_pair(braid, labels, place, letters[-1])]
                for start, its_labels in ((braid, labels), longer):
                    moved_braids.append((stabilized(start), [*its_labels, its_labels[-1]]))
                    last = start.strand_components[-1]
                    has_writhe = start.self_linking_numbers[last] + start.strand_components.count(last) != 0
                    stabilized_with_writhe += r > 1 and has_writhe and any(len(set(mus)) > 1 for _, mus in numbers)
                for other, its_labels in moved_braids:
                    with self.subTest(braid=braid, other=other, p=p):
                        self.assertEqual(followed(other, its_labels, p), numbers)
                told_apart += len({frozenset((tuple(lams[c] for c in order), tuple(mus[c] for c in order), number)
                                             for (lams, mus), number in numbers.items())
                                   for order in itertools.permutations(range(r))}) > 1
                for start in (braid, moved_braids[-1][0]):
                    shorter = start.shortened()
                    with self.subTest(braid=start, shorter=shorter, p=p):
                        self.assertIn(numbers, [followed(shorter, [order[c] for c in shorter.strand_components], p)
                                                for order in itertools.permutations(range(r))])
        self.assertEqual(seen, {1, 2, 3})
        self.assertGreater(stabilized_with_writhe, 5)    # with different mus at which the number is not 0
        self.assertGreater(told_apart, 5)    # links whose numbers change when the components are permuted

    def test_leading_strands(self):
        """Any strand of a component can be the leading one (Survey, p. 34), and any rotation gives the same numbers."""
        rng, choices = random.Random(9), 0
        for _ in range(9):
            braid = random_braid(rng, 3, 6)
            places = list(itertools.product(units(3, braid.n_components), repeat=2))

            def numbers(**options):
                homology = TransverseLinkHomology(3, braid.word, 3, 10 ** 7, **options)
                return [homology.number(lams, mus, U) for lams, mus in places for U in (0, 1)]

            expected, components = numbers(), braid.strand_components
            strands = [[i for i in range(3) if components[i] == c] for c in range(braid.n_components)]
            for leading in itertools.product(*strands):
                self.assertEqual(numbers(rotation=0, leading=leading), expected, (braid, leading))
                choices += leading != tuple(strand[0] for strand in strands)
            for rotation in range(len(braid.word)):
                self.assertEqual(numbers(rotation=rotation), expected, (braid, rotation))
        self.assertGreater(choices, 5)    # choices other than the first strands


# ---- the limit ----

class TestLimit(unittest.TestCase):
    WORD = (2, -1, -1, 2, -1, -1, -3, -2, -1, 2, -3, 1, 2, 1, 1, 1)    # a link on 4 strands

    def test_rotation(self):
        """The best rotation in the first round in which one ends, against all of them one by one."""
        bound, ended = 1000, {}    # {rotation: (terms, steps)} for those that end within the bound
        while not ended:
            bound *= 4
            for start in range(len(self.WORD)):
                ring = PolynomialRing(3, 12, bound)
                with contextlib.suppress(StepLimitError):
                    ended[start] = link_action(ring, self.WORD[start:] + self.WORD[:start], [1] * 4).size(), ring.steps
        self.assertGreater(min(steps for _, steps in ended.values()), 1000)    # not in the first round
        self.assertNotIn(0, ended)
        best = min(ended, key=lambda start: (ended[start][0], start))
        self.assertEqual(best_rotation(3, 4, self.WORD, 10 ** 7), best)
        self.assertEqual(best_rotation(3, 4, self.WORD, min(steps for _, steps in ended.values()) - 1), 0)
        self.assertEqual([best_rotation(3, 4, self.WORD, max_steps) for max_steps in (1, 5)], [0, 0])

    def test_rotation_at_the_limit(self):
        """At the limit of the search the best rotation that has ended by then counts."""
        costs = {0: (900, 50), 1: (100, 30), 2: (100, 30), 3: (100, 20), 4: (100, 10)}    # {rotation: (steps, terms)}

        def action(ring, word, strand_mus):
            steps, size = costs[word[0]]
            ring.spend(steps)
            return mock.Mock(size=lambda: size)

        with mock.patch.object(transverse_link_homology, 'link_action', action):
            for max_steps, start in ((899, 0), (900, 0), (999, 0), (1000, 1), (1100, 1), (1199, 1), (1200, 3),
                                     (1299, 3), (1300, 4), (10 ** 6, 4)):
                with self.subTest(max_steps=max_steps):
                    self.assertEqual(best_rotation(3, 2, [0, 1, 2, 3, 4], max_steps), start)

    def test_right_or_unknown(self):
        """A limit gives the right number or an error, whatever else is asked for."""
        braid, known = Braid(4, self.WORD), []
        numbers = link_augmentation_numbers(braid, 3)
        places = [*nonzero(numbers), *numbers][:6]
        for max_steps in (1, 1000, 10_000, 30_000, 100_000, 10 ** 6):
            shared = TransverseLinkHomology(4, self.WORD, 3, max_steps)
            found = {}
            for order in (places, places[::-1]):
                for lams, mus in order:
                    try:
                        number = transverse_links._number(shared, lams, mus)
                    except StepLimitError:
                        number = None
                    found.setdefault((lams, mus), set()).add(number)
            for (lams, mus), values in found.items():
                try:
                    alone = link_augmentation_number(braid, 3, lams, mus, max_steps)
                    self.assertEqual(alone, numbers[lams, mus])
                except StepLimitError:
                    alone = None
                self.assertEqual(values, {alone}, (max_steps, lams, mus))
            known.append(sum(values != {None} for values in found.values()))
        self.assertEqual((known[0], known[-1]), (0, len(set(places))))
        with self.assertRaises(StepLimitError):
            link_augmentation_numbers(braid, 3, 1000)


# ---- the comparison ----

HOPF, WHITEHEAD = Braid(2, (1, 1)), Braid(3, (1, -2, 1, -2, 1))


@functools.cache
def all_numbers(braid):
    return [link_augmentation_numbers(braid, p) for p in (2, 3)]


def sent(values, order):
    """The values with values[i] at the place order[i]."""
    result = [0] * len(order)
    for i, value in enumerate(values):
        result[order[i]] = value
    return tuple(result)


def orders_that_fit(first, second):
    """The orders of the components of the second braid in which everything over F_2 and F_3 is as for the first one, by
    the definition."""
    def linking(braid, a, b):
        return braid.linking_number(a, b)

    pairs = list(itertools.combinations(range(first.n_components), 2))
    return [order for order in itertools.permutations(range(first.n_components))
            if sent(first.self_linking_numbers, order) == second.self_linking_numbers
            and all(linking(first, a, b) == linking(second, order[a], order[b]) for a, b in pairs)
            and all({(sent(lams, order), sent(mus, order)): number for (lams, mus), number in ours.items()} == theirs
                    for ours, theirs in zip(all_numbers(first), all_numbers(second), strict=True))]


class TestComparison(unittest.TestCase):
    def compare(self, first, second, **options):
        """The answer, after a check that the other direction has the same verdict and reason."""
        there, back = (compare_transverse_links(*links, **options) for links in ((first, second), (second, first)))
        self.assertEqual((there.verdict, there.reason, there.braids), (back.verdict, back.reason, back.braids[::-1]))
        return there

    def assert_reason(self, first, second, reason, **options):
        result = self.compare(first, second, **options)
        verdict = 'undecided' if reason == 'NO_DIFFERENCE' else 'different'
        self.assertEqual((result.verdict, result.reason), (verdict, TransverseLinkReason[reason]), (first, second))
        if reason != 'AUGMENTATION_NUMBERS':
            self.assertEqual((result.left_out, result.removed if reason != 'NO_DIFFERENCE' else ()), (((), ()), ()))
        self.assertEqual((result.order, result.moves), (None, None))
        return result

    def assert_order(self, first, second, result):
        """That the answer is 'same' with an order that fits the self-linking and linking numbers. For each component,
        the braids of its strands alone are conjugate too."""
        self.assertEqual((result.verdict, result.reason, result.braids),
                         ('same', TransverseLinkReason.CONJUGATE_BRAIDS, (first, second)))
        self.assertEqual((result.conjugacy.verdict, result.removed, result.left_out), ('conjugate', (), ((), ())))
        self.assertIsNone(result.moves)
        self.assertIn(result.order, transverse_links._fitting_orders(first, second))
        for c, its_component in enumerate(result.order):
            alone = component_alone(first, c), component_alone(second, its_component)
            self.assertEqual(braid_conjugacy(*alone).verdict, 'conjugate')

    def assert_not_different(self, first, second):
        """'same', with the checks for it, or 'undecided', and 'undecided' by the numbers alone. Returns the verdict."""
        result = self.compare(first, second)
        if result.verdict == 'same':
            self.assert_order(*result.braids, result)
        else:
            self.assert_reason(first, second, 'NO_DIFFERENCE')
        with no_conjugacy(transverse_links):
            self.assert_reason(first, second, 'NO_DIFFERENCE')
        return result.verdict

    def assert_removed(self, first, second, expected):
        """'different', with exactly these orders removed."""
        result = compare_transverse_links(first, second)
        self.assertEqual((result.verdict, result.reason), ('different', TransverseLinkReason.AUGMENTATION_NUMBERS))
        self.assertEqual([(order.order, order.p, order.lams, order.mus, order.numbers) for order in result.removed],
                         expected)
        self.assertEqual((result.braids, result.left_out), ((first, second), ((), ())))

    # In each pair the components with the knot type of Ng's table are different transverse knots (Ng,
    # arXiv:1010.0451v2, p. 31). For m(7_6) both components have the same sl, so that two orders fit the linking data.

    @pytest.mark.slow
    def test_m72(self):
        first, second = (Braid(5, half[0]) for half in KNOT_AND_UNKNOT['m(7_2)'])
        self.assert_removed(first, second, [((0, 1), 3, (1, 2), (1, 2), (0, 10))])

    @pytest.mark.slow
    def test_m72_exchanged(self):
        first, second = (Braid(5, half[0]) for half in KNOT_AND_UNKNOT['m(7_2)'])
        self.assert_removed(second, first, [((0, 1), 3, (1, 2), (1, 2), (10, 0))])

    @pytest.mark.slow
    def test_m76(self):
        first, second = (Braid(5, half[0]) for half in KNOT_AND_UNKNOT['m(7_6)'])
        self.assert_removed(first, second, [((0, 1), 3, (1, 2), (1, 2), (10, 0)), ((1, 0), 3, (1, 2), (1, 2), (10, 2))])

    @pytest.mark.slow
    def test_m76_exchanged(self):
        first, second = (Braid(5, half[0]) for half in KNOT_AND_UNKNOT['m(7_6)'])
        self.assert_removed(second, first, [((0, 1), 3, (1, 2), (1, 2), (0, 10)), ((1, 0), 3, (1, 2), (1, 2), (0, 2))])

    def test_unlink_and_whitehead_link(self):
        for first, second, numbers in ((Braid(2), WHITEHEAD, (0, 1)), (WHITEHEAD, Braid(2), (1, 0))):
            self.assert_removed(first, second, [(order, 2, (1, 1), (1, 1), numbers) for order in ((0, 1), (1, 0))])

    def test_without_augmentation_numbers(self):
        with mock.patch.object(transverse_links, 'TransverseLinkHomology', side_effect=AssertionError):
            self.assert_reason(HOPF, Braid(3, (1, 1, 2, 2)), 'COMPONENTS')
            self.assert_reason(Braid(1), Braid(2), 'COMPONENTS')
            for first, second in ((HOPF, Braid(2, (1, 1, 1, 1))), (HOPF, stabilized(HOPF, -1)),
                                  (WHITEHEAD, stabilized(WHITEHEAD, -1)),
                                  # sl = -1, -1, -1 and w - n = 1 for both, but the linking numbers 1, 0, 1 and 2, 0, 0
                                  (Braid(3, (1, 1, 2, 2)), Braid(3, (1, 1, 1, 1)))):
                self.assert_reason(first, second, 'LINKING')

    def test_same_link(self):
        """Longer forms, and a rotation that numbers the components the other way."""
        rng = random.Random(10)
        verdicts = [self.assert_not_different(braid, lengthened(rng, braid)) for braid in (
            HOPF, WHITEHEAD, Braid(2, (-1,) * 4), Braid(3, (1, 1, 2, 2)), Braid(3, (1, 1, 2, 2, 2)),
            Braid(3, (1, -2, 1, -2, 1, -2))) for _ in range(2)]
        self.assertGreater(verdicts.count('same'), 5)
        first, second = Braid(3, (1, 1, 2, 2, 2)), Braid(3, (1, 2, 2, 2, 1))
        self.assertEqual((first.self_linking_numbers, second.self_linking_numbers), ((-1, 1), (1, -1)))
        self.assertEqual((first.shortened(), second.shortened()), (first, second))
        self.assertEqual(self.assert_not_different(first, second), 'same')
        self.assertEqual(compare_transverse_links(first, second).order, (1, 0))

    def test_order(self):
        """Conjugates of braids with 2 to 4 components. All numbers agree when the components are sent along by order,
        and not always when they are sent the other way."""
        rng, seen, one_way = random.Random(14), {2: 0, 3: 0, 4: 0}, 0
        # Three components with the linking numbers 1, 0 and 2, and conjugations that send them around in a circle
        pairs = [(Braid(3, (1, 1, 2, 2, 2, 2)), by) for by in ((1, 2), (2, 1), (-1, 2), (-2, -1))]
        for n in rng.choices((3, 4, 4), k=100):
            letters = [k for k in range(1 - n, n) if k]
            pairs.append((random_braid(rng, n, 7).shortened(), rng.choices(letters, k=3)))
        for braid, by in pairs:
            n, r = braid.n_strands, braid.n_components
            if r == 1 or n < 3 or max(map(abs, by)) >= n:
                continue
            conjugate, _ = conjugated_with(braid, braid.strand_components, by)
            # The word of the normal form, as shortened() would undo the conjugation
            other = Braid(n, normal_form(n, conjugate.word).word()).shortened()
            if other.n_strands < n:
                continue
            seen[r] += 1
            with self.subTest(braid=braid, other=other):
                result = self.compare(braid, other)
                self.assert_order(braid, other, result)
                inverse = tuple(result.order.index(c) for c in range(r))
                numbers = [link_augmentation_numbers(link, 3) for link in (braid, other)]
                agree = [{(sent(lams, order), sent(mus, order)): number for (lams, mus), number in numbers[0].items()}
                         == numbers[1] for order in (result.order, inverse)]
                self.assertTrue(agree[0])
                one_way += not agree[1]
        self.assertGreater(min(*seen.values(), one_way), 3, (seen, one_way))

    def test_conjugate_braids(self):
        """primes and max_steps make no difference to 'same', and no number is computed."""
        first, second = Braid(3, (1, 1, 2, 2, 2)), Braid(3, (1, 2, 2, 2, 1))
        with mock.patch.object(transverse_links, 'TransverseLinkHomology', side_effect=AssertionError):
            for options in ({}, {'primes': ()}, {'max_steps': 1}):
                self.assert_order(first, second, self.compare(first, second, **options))

    def test_conjugacy_limit(self):
        """If the search for a conjugation reaches its limit, or does not start, the numbers decide, and then the
        moves."""
        first, second = Braid(3, (1, 1, 2, 2, 2)), Braid(3, (1, 2, 2, 2, 1))
        result = self.assert_reason(first, second, 'NO_DIFFERENCE', max_conjugacy_steps=1, max_move_steps=1)
        self.assertEqual(result.conjugacy.verdict, 'undecided')
        result = self.compare(first, second, max_conjugacy_steps=1)
        self.assertEqual((result.reason, result.conjugacy.verdict, result.order),
                         (TransverseLinkReason.BRAID_MOVES, 'undecided', (1, 0)))
        self.assertIsNone(self.assert_reason(Braid(2), WHITEHEAD, 'AUGMENTATION_NUMBERS').conjugacy)
        self.assertIsNone(self.assert_reason(HOPF, Braid(2, (1,) * 4), 'LINKING').conjugacy)

    def test_against_all_orders(self):
        """The verdict and the removed orders against all numbers in all orders, for pairs of random braids with the
        same self-linking and linking numbers."""
        rng, by_data = random.Random(11), {}
        for _ in range(900):
            braid = random_braid(rng, rng.choice((2, 3, 3)), 7).shortened()
            data = sorted(braid.self_linking_numbers), sorted(linking_numbers(braid).values())
            if braid.n_components > 1:
                by_data.setdefault(str(data), {})[braid] = None
        pairs = [pair for braids in by_data.values() for pair in itertools.combinations(list(braids)[:4], 2)]
        verdicts, some_left, n_same = {'different': 0, 'undecided': 0}, 0, 0
        for first, second in pairs:
            with self.subTest(first=first, second=second):
                fits, full = orders_that_fit(first, second), self.compare(first, second)
                with no_conjugacy(transverse_links):
                    result = self.compare(first, second)
                if full.verdict == 'same':
                    self.assertIn(full.order, fits)
                    n_same += 1
                elif full.verdict == 'different':
                    self.assertIsNone(find_braid_moves(first, second, 3000))
                if full.reason is not TransverseLinkReason.CONJUGATE_BRAIDS and full.verdict == 'same':
                    self.assertEqual((full.removed, full.left_out), (result.removed, result.left_out))
                elif full.verdict != 'same':
                    self.assertEqual((full.verdict, full.reason, full.removed, full.left_out),
                                     (result.verdict, result.reason, result.removed, result.left_out))
                self.assertEqual(result.verdict, 'undecided' if fits else 'different')
                self.assertEqual({removed.order for removed in result.removed} & set(fits), set())
                for removed in result.removed:
                    ours, theirs = (all_numbers(braid)[{2: 0, 3: 1}[removed.p]] for braid in (first, second))
                    lams, mus = (sent(values, removed.order) for values in (removed.lams, removed.mus))
                    self.assertEqual(removed.numbers, (ours[removed.lams, removed.mus], theirs[lams, mus]))
                    self.assertNotEqual(*removed.numbers)
                verdicts[result.verdict] += 1
                some_left += bool(fits) and tuple(range(first.n_components)) not in fits
        self.assertGreater(min(*verdicts.values(), some_left, n_same), 3, (verdicts, some_left, n_same))

    def test_order_along_chains(self):
        """Random braids with 2 to 4 components, and what random steps make of them. The order of the chain fits the
        self-linking and linking numbers, and all augmentation numbers agree when it sends the components along."""
        rng, seen = random.Random(15), collections.Counter()
        for i in range(120):
            n = rng.choice((3, 4, 4))
            first = random_braid(rng, n, 7)
            if i % 2:    # a s^v b s, which shows a swap
                a, v, b = random_swap(rng, n)
                first = Braid(n, (*a, *power_word(n - 1, v), *b, n - 1))
            second = changed(rng, n, first.word, 4)
            if first.n_components == 1 or second.n_strands > 4:
                continue
            chain = find_braid_moves(first, second, 20_000)
            if chain is None:
                seen['no chain'] += 1
                continue
            with self.subTest(first=first, second=second):
                order = transverse_links._order_along(first, chain)
                self.assertIn(order, transverse_links._fitting_orders(first, second))
                for ours, theirs in zip(all_numbers(first), all_numbers(second), strict=True):
                    self.assertEqual({(sent(lams, order), sent(mus, order)): number
                                      for (lams, mus), number in ours.items()}, theirs)
                seen[len(order)] += 1
                seen['other order'] += order != tuple(sorted(order))
                seen['stabilization'] += 'stabilization' in [move.kind for move in chain]
                seen['other n_strands'] += first.n_strands != second.n_strands
        self.assertGreater(min(seen[key] for key in (2, 3, 4, 'other order', 'stabilization', 'other n_strands')), 2,
                           seen)
        self.assertLess(seen['no chain'], 10, seen)

    def test_order_of_a_circle(self):
        """Three components that a conjugation sends around in a circle, before and after a stabilization, so that the
        order and its inverse are different."""
        first = Braid(3, (1, 1, 2, 2, 2, 2))
        by = Braid(3, (1, 2))
        turned = Braid(3, (-2, -1, *first.word, 1, 2))
        for chain in ([BraidMove('conjugation', turned, by), BraidMove('stabilization', stabilized(turned))],
                      [BraidMove('stabilization', stabilized(first)),
                       BraidMove('conjugation', Braid(4, (-2, -1, *first.word, 3, 1, 2)), Braid(4, by.word))],
                      [BraidMove('stabilization', stabilized(first)), BraidMove('destabilization', first),
                       BraidMove('conjugation', turned, by)]):
            second = chain[-1].braid
            self.assertTrue(check_braid_moves(first, second, chain))
            order = transverse_links._order_along(first, chain)
            self.assertNotEqual(order, tuple(order.index(c) for c in range(3)))
            self.assertEqual(transverse_links._fitting_orders(first, second), [order])
        # The comparison gives this order too. The word of the normal form, as shortened() would undo the conjugation
        second = Braid(3, normal_form(3, turned.word).word())
        self.assertEqual((first.shortened(), second.shortened()), (first, second))
        result = self.compare(first, second, primes=(), max_conjugacy_steps=1)
        self.assertEqual((result.reason, [result.order]),
                         (TransverseLinkReason.BRAID_MOVES, transverse_links._fitting_orders(first, second)))
        self.assertNotEqual(result.order, tuple(result.order.index(c) for c in range(3)))

    def test_impossible_order(self):
        """An order that a number removed, or that never fitted, is an error and not an answer."""
        first, second = Braid(3, (1, 1, 2, 2, 2)), Braid(3, (1, 2, 2, 2, 1))    # only the order (1, 0) fits
        with (mock.patch.object(transverse_links, '_order_along', return_value=(0, 1)),
              self.assertRaisesRegex(RuntimeError, 'compare_transverse_links has a bug')):
            compare_transverse_links(first, second, max_conjugacy_steps=1)

        def removed_or_none(numbers, others, order):
            return RemovedOrder(order, 2, (1, 1), (1, 1), (0, 1)) if order == (1, 0) else None

        for order, error in (((0, 1), None), ((1, 0), RuntimeError)):
            with (mock.patch.object(transverse_links, '_first_difference', side_effect=removed_or_none),
                  mock.patch.object(transverse_links, '_order_along', return_value=order)):
                if error is None:    # the list of removed orders stays with 'same'
                    result = compare_transverse_links(HOPF, HOPF, primes=(2,), max_conjugacy_steps=1)
                    self.assertEqual((result.reason, result.order, len(result.removed)),
                                     (TransverseLinkReason.BRAID_MOVES, order, 1))
                    continue
                with self.assertRaisesRegex(error, 'compare_transverse_links has a bug'):
                    compare_transverse_links(HOPF, HOPF, primes=(2,), max_conjugacy_steps=1)

    def test_moves_come_last(self):
        """The search for moves starts only if an order is left."""
        with mock.patch.object(transverse_links, 'find_braid_moves', side_effect=AssertionError):
            self.assert_reason(Braid(2), WHITEHEAD, 'AUGMENTATION_NUMBERS')
            self.assert_reason(HOPF, Braid(2, (1,) * 4), 'LINKING')
            self.assert_reason(Braid(1), Braid(2), 'COMPONENTS')
        self.assert_reason(Braid(2), WHITEHEAD, 'NO_DIFFERENCE', primes=())

    def test_knots(self):
        rng = random.Random(12)
        knots = [Braid(1), *NG_KNOTS['m(7_2)'], *NG_KNOTS['m(7_6)'], *(random_knot(rng, 3, 7) for _ in range(3))]
        for first, second in itertools.combinations(knots, 2):
            with self.subTest(first=first, second=second):
                self.assertEqual(self.compare(first, second).verdict, compare_transverse_knots(first, second).verdict)

    def test_primes(self):
        for primes, reason in (((), 'NO_DIFFERENCE'), ((3,), 'AUGMENTATION_NUMBERS'), ((3, 2), 'AUGMENTATION_NUMBERS')):
            result = self.assert_reason(Braid(2), WHITEHEAD, reason, primes=primes)
            self.assertEqual({removed.p for removed in result.removed}, {min(primes)} if primes else set())

    def test_limit(self):
        """A number that is known for one link only decides nothing, and its place is in the list of the other link."""
        hard = Braid(5, KNOT_AND_UNKNOT['m(7_6)'][0][0])
        self.assertEqual((hard.self_linking_numbers, hard.linking_number(0, 1)), ((-1, -1), 1))
        places = tuple((p, lams, mus) for p in (2, 3) for lams, mus in itertools.product(units(p, 2), repeat=2))
        result = compare_transverse_links(HOPF, hard, max_steps=1000)
        self.assertEqual((result.verdict, result.removed, result.left_out), ('undecided', (), ((), places)))
        result = compare_transverse_links(hard, HOPF, max_steps=1000)
        self.assertEqual((result.verdict, result.removed, result.left_out), ('undecided', (), (places, ())))
        self.assertEqual(compare_transverse_links(HOPF, hard, max_steps=1).left_out, (places, places))
        with self.assertRaises(StepLimitError):
            link_augmentation_number(hard, 3, (2, 2), (1, 1), 1000)

    def test_limits_between(self):
        """At every limit each difference is right, and each number in a list is not known alone either."""
        first, second = WHITEHEAD, Braid(3, (-2, -2, -2, 1, 1, 1, 1, -2, 1))
        lists, verdicts = set(), set()
        for max_steps in (100, 1000, 2000, 5000, 30_000):
            result = self.compare(first, second, max_steps=max_steps)
            for braid, left_out in zip(result.braids, result.left_out, strict=True):
                self.assertEqual(len(set(left_out)), len(left_out))
                for p, lams, mus in left_out:
                    with self.assertRaises(StepLimitError):
                        link_augmentation_number(braid, p, lams, mus, max_steps)
            for removed in result.removed:
                values = [removed.lams, removed.mus], [sent(values, removed.order) for values in
                                                       (removed.lams, removed.mus)]
                self.assertEqual(removed.numbers, tuple(
                    link_augmentation_number(braid, removed.p, *its_values, max_steps)
                    for braid, its_values in zip(result.braids, values, strict=True)))
            lists.add(result.left_out)
            verdicts.add(result.verdict)
        self.assertEqual((len(lists), verdicts), (5, {'undecided', 'different'}))

    def test_hash_seeds(self):
        """The same answer and the same lists with other values of PYTHONHASHSEED."""
        code = ("from legendrian_links.transverse_links import Braid, compare_transverse_links as compare\n"
                "links = [Braid(3, (1, 1, 2, 2, 2)), Braid(3, (1, 2, 2, 2, 1, 2, -2)), Braid(2), "
                "Braid(3, (1, -2, 1, -2, 1))]\n"
                "print([compare(*pair, max_steps=m, max_conjugacy_steps=1) for pair in (links[:2], links[2:])"
                " for m in (100, 300, 1000, 10**6)])\n"
                "print(compare(*links[:2]))")
        processes = [subprocess.Popen([sys.executable, '-c', code], env={**os.environ, 'PYTHONHASHSEED': seed},
                                      stdout=subprocess.PIPE, text=True) for seed in ('1', '2')]
        outputs = [process.communicate()[0] for process in processes]
        self.assertEqual([process.returncode for process in processes], [0, 0])
        self.assertEqual(outputs[0], outputs[1])
        self.assertIn("'different'", outputs[0])
        self.assertIn('left_out=(((2, (1, 1), (1, 1)),', outputs[0])
        self.assertIn("'same'", outputs[0])


# ---- grids and plats ----

def linking_data(braid):
    """The sorted self-linking numbers and the linking number of a link with two components."""
    return sorted(braid.self_linking_numbers), braid.linking_number(0, 1)


def grid_data(grid):
    """The same for the pushoff of a grid, from tb, rot and the linking number of the grid (Etnyre,
    arXiv:math/0306256v2, Lemma 2.22, for each component)."""
    return sorted(tb - rot for tb, rot in zip(grid.tb(), grid.rot(), strict=True)), grid.linking_number(0, 1)


def with_one_reversed(grid):
    """The grid with X and O exchanged in the first column and the others of its component."""
    X, O = grid.to_xo()
    columns, column = set(), 0
    while column not in columns:
        columns.add(column)
        column = X.index(O[column])
    pairs = [(o, x) if column in columns else (x, o) for column, (x, o) in enumerate(zip(X, O, strict=True))]
    return GridDiagram.from_xo(*(list(rows) for rows in zip(*pairs, strict=True)))


class TestPushoff(unittest.TestCase):
    NAMES = list(ATLAS_LINKS)[::10]

    def test_grids(self):
        for name in self.NAMES:
            grid = atlas_grid(name)
            other = with_one_reversed(grid)
            self.assertEqual(other.linking_number(0, 1), -grid.linking_number(0, 1))
            for oriented in (grid, other):
                with self.subTest(name=name, grid=oriented.to_xo()):
                    self.assertEqual(linking_data(transverse_link_pushoff(oriented)), grid_data(oriented))

    def test_plats(self):
        for name in self.NAMES:
            for flips in ([False, False], [True, False]):
                pd = atlas_plat(name, lazy_disks=True, orientation_flips=flips)
                with self.subTest(name=name, flips=flips):
                    self.assertEqual(linking_data(transverse_link_pushoff(pd, 100)), (
                        sorted(knot['tb'] - knot['rot'] for knot in pd.knots), pd.linking_matrix[0, 1]))

    def test_grid_and_plat(self):
        """One choice of the orientations of a plat gives the link of its grid."""
        for name in ('L2a1_1', 'm(L4a1)_1', 'L6a3_3'):
            grid = atlas_grid(name)
            X, O = grid.to_xo()
            plats = [PlatDiagram.from_grid(X=X, O=O, orientation_flips=list(flips), lazy_disks=True)
                     for flips in itertools.product((False, True), repeat=2)]
            self.assertIn('same', [compare_transverse_links(grid, pd).verdict for pd in plats], name)
            with no_conjugacy(transverse_links):
                self.assertIn('undecided', [compare_transverse_links(grid, pd).verdict for pd in plats], name)

    def test_moves(self):
        """Exchange moves and stabilizations at NE, SW and SE keep the pushoff, and one at NW is a transverse
        stabilization of one component (NT, arXiv:0812.3665v2, Proposition 3 and Table 1)."""
        rng, reasons = random.Random(13), collections.Counter()
        for name in ('L2a1_1', 'm(L4a1)_1', 'L7a5_2', 'L9n4_2', 'L6a3_3', 'L9n15_1', 'm(L9n11)_1'):
            start = atlas_grid(name)
            grid = XO(*map(tuple, start.to_xo()))
            for _ in range(8):
                swaps = exchange_moves(*grid)
                if swaps and rng.random() < 0.6:
                    grid = rng.choice(swaps)
                else:
                    grid = stabilize(*grid, rng.randrange(len(grid.X)) + 1, rng.choice(('NE', 'SW', 'SE')))
            with self.subTest(name=name, grid=grid):
                sl, linking = linking_data(transverse_link_pushoff(diagram(grid)))
                self.assertEqual((sl, linking), grid_data(start))
                result = compare_transverse_links(start, diagram(grid), max_steps=1)
                self.assertEqual(result.verdict, 'same')
                self.assertIn(result.order, transverse_links._fitting_orders(*result.braids))
                if result.moves is not None:
                    self.assertTrue(check_braid_moves(*result.braids, result.moves))
                reasons[result.reason.name] += 1
                with no_conjugacy(transverse_links):
                    result = compare_transverse_links(start, diagram(grid), max_steps=300_000)
                self.assertEqual((result.verdict, result.left_out[0]), ('undecided', ()))
                lower = transverse_link_pushoff(diagram(stabilize(*grid, rng.randrange(len(grid.X)) + 1, 'NW')))
                self.assertIn(linking_data(lower), [(sorted((sl[0] - 2, sl[1])), linking),
                                                    (sorted((sl[0], sl[1] - 2)), linking)])
                self.assertEqual(compare_transverse_links(start, lower).reason, TransverseLinkReason.LINKING)
        self.assertEqual(reasons, {'CONJUGATE_BRAIDS': 3, 'BRAID_MOVES': 4})

    def test_knots(self):
        """For a knot this is transverse_pushoff."""
        for knot in (diagram(G), diagram(FIGURE_EIGHT), *map(diagram, NG_GRIDS['m(7_2)']), plat_of('m3_1')):
            self.assertEqual(transverse_link_pushoff(knot), transverse_pushoff(knot))

    def test_refusals(self):
        with_handle = PlatDiagram(2, [], num_one_handle=1, num_strands_per_handle=[2], lazy_disks=True)
        for thing, error, message in ((with_handle, ValueError, '1-handles'), ([1, 2], TypeError, 'not list')):
            for function in (transverse_link_pushoff, functools.partial(compare_transverse_links, HOPF)):
                with self.subTest(thing=thing), self.assertRaisesRegex(error, message):
                    function(thing)
        with self.assertRaisesRegex(TypeError, 'not Braid'):
            transverse_link_pushoff(HOPF)


class TestRefusals(unittest.TestCase):
    def test_comparison(self):
        for arguments, error, message in (
                ((HOPF, (1, 1)), TypeError, 'not tuple'), ((HOPF, HOPF, (2, 4)), ValueError, 'must be prime, not 4'),
                ((HOPF, HOPF, (3, 3)), ValueError, 'twice'), ((HOPF, HOPF, 3), TypeError, 'primes must be a sequence'),
                ((HOPF, HOPF, (2,), 0), ValueError, 'max_steps must be at least 1'),
                ((HOPF, HOPF, (2,), 1, 0), ValueError, 'max_conjugacy_steps must be at least 1')):
            with self.subTest(arguments=arguments), self.assertRaisesRegex(error, message):
                compare_transverse_links(*arguments)

    def test_numbers(self):
        hopf, ones = Braid(2, (1, 1)), (1, 1)
        for arguments, error, message in (
                ((hopf, 3, (1,), ones), ValueError, 'lams must have one value for each of the 2 components, not 1'),
                ((hopf, 3, ones, (1, 1, 1)), ValueError, 'mus must have one value for each of the 2 components, not 3'),
                ((hopf, 3, (1, 3), ones), ValueError, r'lams\[1\] must not be 0 mod p'),
                ((hopf, 3, ones, (0, 1)), ValueError, r'mus\[0\] must not be 0 mod p'),
                ((hopf, 3, ones, (1, 0.5)), TypeError, r'mus\[1\] must be an integer'),
                ((hopf, 3, (True, 1), ones), TypeError, r'lams\[0\] must be an integer'),
                ((hopf, 3, 1, ones), TypeError, 'lams must be a sequence'),
                ((hopf, 4, ones, ones), ValueError, 'p must be prime, not 4'),
                ((hopf, 3.0, ones, ones), TypeError, 'p must be an integer'),
                ((hopf, 3, ones, ones, 0), ValueError, 'max_steps must be at least 1'),
                (((1, 1), 3, ones, ones), TypeError, 'Expected a Braid, not tuple')):
            with self.subTest(arguments=arguments):
                with self.assertRaisesRegex(error, message):
                    link_augmentation_number(*arguments)
                if 'lams' not in message and 'mus' not in message:
                    with self.assertRaisesRegex(error, message):
                        link_augmentation_numbers(*arguments[:2], *arguments[4:])

    def test_residues(self):
        hopf = Braid(2, (1, 1))
        self.assertEqual(link_augmentation_number(hopf, 3, [-1, 5], [4, -2]),
                         link_augmentation_number(hopf, 3, (2, 2), (1, 1)))


if __name__ == "__main__":
    unittest.main()
