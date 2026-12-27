"""The normal form of a braid in the band generators and the search for conjugate braids (algebra/braid_conjugacy.py,
with same_braid and braid_conjugacy of transverse.py).

BKL is Birman, Ko and Lee, arXiv:math/9712211v2, and Gebhardt is arXiv:math/0306199v2.
"""
import doctest
import functools
import itertools
import os
import random
import subprocess
import sys
import unittest
from unittest import mock

from legendrian_links.algebra import braid_conjugacy as conjugacy
from legendrian_links.algebra.braid_conjugacy import (
    NormalForm,
    canonical_factors,
    conjugated,
    cycling,
    decycling,
    fundamental,
    is_left_factor,
    left_complement,
    meet,
    normal_form,
    right_complement,
    shifted,
    trivial,
    ultra_summit_set,
)
from legendrian_links.transverse import Braid, braid_conjugacy, same_braid
from test_transverse import NG_KNOTS

MANY = 10 ** 6    # steps that are enough here


def factor(n, blocks):
    """The canonical factor with the given blocks, such as '541 32'. The places in a factor are counted from 0."""
    permutation = list(range(n))
    for block in blocks.split():
        places = sorted(int(t) - 1 for t in block)
        for start, end in zip(places, places[1:] + places[:1], strict=True):
            permutation[start] = end
    return tuple(permutation)


def form(n, power, *blocks):
    return NormalForm(n, power, tuple(factor(n, each) for each in blocks))


def band(t, s):
    """The word of a_ts (BKL, (4))."""
    return (*range(t - 1, s, -1), s, *range(-s - 1, -t, -1))


def inverse(word):
    return tuple(-k for k in reversed(word))


def random_word(rng, n, max_length):
    """At most max_length letters."""
    letters = [k for k in range(1 - n, n) if k]
    return tuple(rng.choice(letters) for _ in range(rng.randrange(max_length + 1) if letters else 0))


# ---- a second way to tell whether two words are the same braid ----

def reduced(word):
    """A word in the free group without neighbours x, x^(-1)."""
    result = []
    for x in word:
        if result and result[-1] == -x:
            result.pop()
        else:
            result.append(x)
    return tuple(result)


def free_action(n, word):
    """The images of x_1, ..., x_n in the free group, where sigma_i sends x_i to x_i x_(i+1) x_i^(-1) and x_(i+1) to
    x_i. Two words are the same braid if and only if the images are the same (E. Artin, Theorie der Zoepfe, Hamburg
    Abh. 4 (1925), 47-72). x_i is written as i and its inverse as -i."""
    images = [(i,) for i in range(1, n + 1)]
    for k in word:
        i = abs(k) - 1
        first, second = images[i], images[i + 1]
        if k > 0:
            images[i], images[i + 1] = reduced(first + second + inverse(first)), first
        else:
            images[i], images[i + 1] = second, reduced(inverse(second) + first + second)
    return images


def rewritten(rng, n, word, n_changes=6):
    """The same braid, with pairs k, -k and relations put into the word."""
    word = list(word)
    for _ in range(n_changes):
        place, k = rng.randrange(len(word) + 1), rng.randrange(1, n)
        others = [j for j in range(1, n) if j != k]
        if not others or rng.random() < 0.4:
            relation = (k, -k)
        else:
            j = rng.choice(others)
            relation = (k, j, k, -j, -k, -j) if abs(j - k) == 1 else (k, j, -k, -j)
        word[place:place] = relation if rng.random() < 0.5 else inverse(relation)
    return tuple(word)


class TestDocstrings(unittest.TestCase):
    def test_examples(self):
        result = doctest.testmod(conjugacy)
        self.assertGreater(result.attempted, 0)
        self.assertEqual(result.failed, 0)


class TestFactors(unittest.TestCase):
    def test_numbers(self):
        """The Catalan numbers (BKL, Corollary 3.5)."""
        self.assertEqual([len(canonical_factors(n)) for n in range(1, 8)], [1, 2, 5, 14, 42, 132, 429])

    def test_printed_list(self):
        """BKL, p. 18, for n = 4."""
        printed = ('21', '32', '31', '43', '42', '41', '321', '432', '431', '421', '4321', '43 21', '41 32')
        factors = canonical_factors(4)
        self.assertEqual(set(factors), {trivial(4), *(factor(4, blocks) for blocks in printed)})
        self.assertEqual((factors[0], factors[-1], fundamental(4)), (trivial(4), factor(4, '4321'), factor(4, '4321')))

    def test_sorted_by_size(self):
        """Every left factor of a factor comes before it."""
        for n in range(1, 7):
            factors = canonical_factors(n)
            self.assertEqual(len(set(factors)), len(factors))
            sizes = [sum(len(block) - 1 for block in blocks_of(A)) for A in factors]
            self.assertEqual(sizes, sorted(sizes))

    def test_meet(self):
        self.assertEqual(meet(factor(5, '541 32'), factor(5, '421')), factor(5, '41'))    # BKL, p. 26
        for A, B in itertools.product(canonical_factors(5), repeat=2):
            common = [C for C in canonical_factors(5) if is_left_factor(C, A) and is_left_factor(C, B)]
            self.assertEqual(meet(A, B), common[-1])
            self.assertTrue(all(is_left_factor(C, common[-1]) for C in common))

    def test_left_factors(self):
        """A is a left factor of B if and only if A^(-1) B is a positive braid, that is inf >= 0."""
        for A, B in itertools.product(canonical_factors(4), repeat=2):
            quotient = NormalForm.of_factors(4, 0, (A,)).inverse() * NormalForm.of_factors(4, 0, (B,))
            self.assertEqual(is_left_factor(A, B), quotient.power >= 0, (A, B))

    def test_complements(self):
        """A A* = A' A = delta, as braids by the free group and as normal forms."""
        for n in range(2, 6):
            delta = NormalForm(n, 1, ())
            for A in canonical_factors(n):
                for pair in ((A, right_complement(A)), (left_complement(A), A)):
                    self.assertLessEqual(set(pair), set(canonical_factors(n)))
                    self.assertEqual(NormalForm.of_factors(n, 0, pair), delta)
                    word = sum((NormalForm.of_factors(n, 0, (B,)).word() for B in pair), ())
                    self.assertEqual(free_action(n, word), free_action(n, range(n - 1, 0, -1)))

    def test_shifted(self):
        """tau(A) = delta^(-1) A delta."""
        for n in range(2, 6):
            for A, k in itertools.product(canonical_factors(n), (-2, -1, 0, 1, 3)):
                braid = NormalForm.of_factors(n, 0, (A,))
                power = NormalForm(n, k, ())
                self.assertEqual(power.inverse() * braid * power, NormalForm.of_factors(n, 0, (shifted(A, k),)))
            self.assertEqual(shifted(fundamental(n), 1), fundamental(n))
        self.assertEqual(shifted(factor(5, '541 32'), 1), factor(5, '521 43'))    # BKL, Lemma 2.3 (III)


def blocks_of(A):
    """The cycles of a permutation, as sorted lists of places."""
    blocks, seen = [], set()
    for start in range(len(A)):
        block = []
        while start not in seen:
            seen.add(start)
            block.append(start)
            start = A[start]
        if block:
            blocks.append(sorted(block))
    return blocks


class TestNormalForm(unittest.TestCase):
    def test_values(self):
        for n, word, expected in ((3, (1, 1, 1), form(3, 0, '21', '21', '21')), (3, (-1,), form(3, -1, '32')),
                                  (3, (1, 2, 1), form(3, 1, '32')),
                                  (3, (1, -2, 1, -2), form(3, -2, '32', '32', '31', '31')),
                                  (3, (1, 2, 1, 2, 1, 2), form(3, 3)), (4, (2, 1, 3), form(4, 0, '321', '43')),
                                  (4, (1, -3, 2, 2), form(4, -1, '421', '21', '32', '32')),
                                  (1, (), form(1, 0)), (3, (), form(3, 0)), (2, (1, 1, 1), form(2, 3)),
                                  (2, (-1, -1), form(2, -2))):
            with self.subTest(n=n, word=word):
                self.assertEqual(normal_form(n, word), expected)

    def test_relations(self):
        """BKL, Proposition 2.1, (7) and (8), and delta^n commutes with every sigma_i."""
        for n in (4, 5):
            def equal(first, second):
                self.assertEqual(normal_form(n, first), normal_form(n, second), (first, second))

            pairs = [(t, s) for t in range(1, n + 1) for s in range(1, t)]
            for (t, s), (r, q) in itertools.product(pairs, repeat=2):
                if (t - r) * (t - q) * (s - r) * (s - q) > 0:
                    equal(band(t, s) + band(r, q), band(r, q) + band(t, s))
            for r, s, t in itertools.combinations(range(1, n + 1), 3):
                equal(band(t, s) + band(s, r), band(t, r) + band(t, s))
                equal(band(t, s) + band(s, r), band(s, r) + band(t, r))
            center = tuple(range(n - 1, 0, -1)) * n
            for k in range(1, n):
                equal((*center, k), (k, *center))
            for t, s in pairs:
                blocks = f'{t}{s}'
                self.assertEqual(normal_form(n, band(t, s)), form(n, 0, blocks))

    def test_free_action(self):
        """The relations of the braid group hold for the action that the next tests use."""
        for n in range(2, 6):
            for i, j in itertools.product(range(1, n), repeat=2):
                first, second = ((i, j, i), (j, i, j)) if abs(i - j) == 1 else ((i, j), (j, i))
                self.assertEqual(free_action(n, first), free_action(n, second))
                self.assertEqual(free_action(n, first) == free_action(n, (i, -j)), False)
                self.assertEqual(free_action(n, (i, -i)), free_action(n, ()))

    def test_same_braid(self):
        """Rewritten words, and the normal form turned back into a word, against the free group."""
        rng = random.Random(1)
        for _ in range(400):
            n = rng.randrange(2, 6)
            word = random_word(rng, n, 10)
            braid = normal_form(n, word)
            with self.subTest(n=n, word=word):
                self.assertEqual(normal_form(n, rewritten(rng, n, word)), braid)
                self.assertEqual(normal_form(n, braid.word()), braid)
                self.assertEqual(free_action(n, braid.word()), free_action(n, word))
                self.assertNotIn(0, [a + b for a, b in itertools.pairwise(braid.word())])

    def test_random_pairs(self):
        """All pairs of short words, by normal forms and by the free group."""
        rng, seen = random.Random(2), set()
        for n in (2, 3, 4, 5):
            words = [random_word(rng, n, 4) for _ in range(70)]
            forms, actions = [normal_form(n, word) for word in words], [free_action(n, word) for word in words]
            for i, j in itertools.combinations(range(len(words)), 2):
                same = forms[i] == forms[j]
                self.assertEqual(same, actions[i] == actions[j], (n, words[i], words[j]))
                seen.add((n, same, words[i] == words[j]))
        self.assertLessEqual({(n, True, False) for n in (2, 3, 4, 5)} | {(n, False, False) for n in (2, 3, 4, 5)}, seen)

    def test_shape(self):
        """The conditions of BKL, Theorem 3.10, on products, inverses and long words."""
        rng = random.Random(3)
        for _ in range(200):
            n = rng.randrange(1, 8)
            first, second = random_word(rng, n, 50), random_word(rng, n, 50)    # also longer than conjugacy.BLOCK
            forms = normal_form(n, first), normal_form(n, second)
            for braid, word in ((forms[0], first), (forms[0] * forms[1], first + second),
                                (forms[0].inverse(), inverse(first))):
                self.assertEqual(braid, normal_form(n, word))
                self.assertEqual((braid.inf, braid.sup), (braid.power, braid.power + len(braid.factors)))
                self.assertEqual({trivial(n), fundamental(n)} & set(braid.factors), set())
                for A, B in itertools.pairwise(braid.factors):
                    self.assertEqual(meet(right_complement(A), B), trivial(n))


class TestSameBraid(unittest.TestCase):
    def test_answers(self):
        self.assertTrue(same_braid(Braid(3, (1, 2, 1)), Braid(3, (2, 1, 2))))
        self.assertFalse(same_braid(Braid(3, (1, 2)), Braid(3, (2, 1))))    # conjugate, but not the same
        self.assertFalse(same_braid(Braid(2, (1,)), Braid(3, (1,))))
        self.assertTrue(same_braid(Braid(1), Braid(1)))

    def test_refusals(self):
        for braids in (((1, 1), Braid(2)), (Braid(2), (1, 1))):
            with self.assertRaisesRegex(TypeError, 'Expected a Braid, not tuple'):
                same_braid(*braids)


# ---- super summit sets, by conjugating with all factors ----

def move_until_repeated(braid, move):
    seen = set()
    while braid not in seen:
        seen.add(braid)
        braid = move(braid)
    return braid


def closed_under(start, conjugates):
    """All braids that conjugates leads to from start, step by step."""
    found, todo = {start}, [start]
    for braid in todo:    # grows
        for other in conjugates(braid):
            if other not in found:
                found.add(other)
                todo.append(other)
    return found


def super_summit_set(braid):
    """BKL, Theorems 5.1 and 5.2."""
    n = braid.n_strands
    for move in (cycling, decycling):
        braid = move_until_repeated(braid, lambda other: move(other).braid)
    factors = [NormalForm.of_factors(n, 0, (A,)) for A in canonical_factors(n)]
    pairs = [(s.inverse(), s) for s in factors]
    return closed_under(braid, lambda other: [
        moved for back, s in pairs for moved in [back * other * s] if (moved.inf, moved.sup) == (braid.inf, braid.sup)])


def on_a_circuit(braid):
    """Whether c^m(Y) = Y for some m > 0."""
    seen, other = set(), cycling(braid).braid
    while other != braid and other not in seen:
        seen.add(other)
        other = cycling(other).braid
    return other == braid


def n_circuits(braids):
    """The number of circuits under cycling that a set of braids is the union of."""
    left, number = set(braids), 0
    while left:
        start = braid = next(iter(left))
        number += 1
        while braid in left:
            left.remove(braid)
            braid = cycling(braid).braid
        assert braid == start
    return number


# ---- a second way to tell whether two braids are conjugate, in the classical generators ----

class Classical:
    """Braids on n strands as Delta^u P_1 ... P_k with permutation braids P_i, for Delta the half twist (Gebhardt,
    Example 1.6). A permutation braid is written as a tuple P in which the strand at place i ends at place P[i]. A braid
    is a pair (u, (P_1, ..., P_k)), and its normal form is that of Gebhardt, Definition 1.9."""

    def __init__(self, n):
        self.n = n
        self.trivial, self.twist = tuple(range(n)), tuple(range(n - 1, -1, -1))
        self.simple = list(itertools.permutations(range(n)))
        self.left_weighted = functools.cache(self.left_weighted)

    @staticmethod
    def then(P, Q):
        return tuple(Q[place] for place in P)

    @staticmethod
    def backwards(P):
        return tuple(sorted(range(len(P)), key=P.__getitem__))

    def generator(self, k):
        places = list(range(self.n))
        places[k - 1:k + 1] = k, k - 1
        return tuple(places)

    def flipped(self, P, power):
        """Delta^(-power) P Delta^power."""
        return P if power % 2 == 0 else self.then(self.then(self.twist, P), self.twist)

    def left_weighted(self, P, Q):
        """Letters go from the front of Q to the end of P while the strands at their places do not cross in P."""
        moved = True
        while moved:
            moved = False
            for k in range(1, self.n):
                ends = self.backwards(P)
                if Q[k - 1] > Q[k] and ends[k - 1] < ends[k]:
                    letter = self.generator(k)
                    P, Q, moved = self.then(P, letter), self.then(letter, Q), True
        return P, Q

    def normal(self, power, factors):
        factors, changed = list(factors), True
        while changed:
            changed = False
            for i in range(len(factors) - 1):
                pair = self.left_weighted(factors[i], factors[i + 1])
                changed |= pair != (factors[i], factors[i + 1])
                factors[i:i + 2] = pair
        twists = factors.count(self.twist)
        return power + twists, tuple(P for P in factors[twists:] if self.trivial != P)

    def of_word(self, word):
        power, factors = 0, []
        for k in word:
            letter = self.generator(abs(k))
            if k < 0:    # sigma_k^(-1) = Delta^(-1) (Delta sigma_k^(-1))
                power -= 1
                factors = [self.flipped(P, 1) for P in factors]
                letter = self.then(self.twist, letter)
            factors.append(letter)
        return self.normal(power, factors)

    def cycled(self, braid):
        power, factors = braid
        return self.normal(power, (*factors[1:], *(self.flipped(P, power) for P in factors[:1])))

    def decycled(self, braid):
        power, factors = braid
        return self.normal(power, (*(self.flipped(P, power) for P in factors[-1:]), *factors[:-1]))

    def conjugate(self, braid, s):
        power, factors = braid
        first = self.flipped(self.then(self.twist, self.backwards(s)), power)
        return self.normal(power - 1, (first, *factors, s))

    def smallest(self, word):
        """The smallest element of the super summit set. Two braids are conjugate if and only if theirs are equal
        (Gebhardt, Theorem 1.13)."""
        start = self.of_word(word)
        for move in (self.cycled, self.decycled):
            start = move_until_repeated(start, move)
        shape = start[0], len(start[1])
        return min(closed_under(start, lambda braid: [
            other for s in self.simple for other in [self.conjugate(braid, s)] if (other[0], len(other[1])) == shape]))


BKL_PAIR = Braid(4, (-3, -3, 2, -3, 2, 1, 1, 1, -2, 1, -2)), Braid(4, (3, 3, -2, 1, 1, 1, 2, -3, -1, -2, -2))


def conjugated_by(braid, word):
    return Braid(braid.n_strands, (*inverse(word), *braid.word, *word))


classical_braids = functools.cache(Classical)
SHORT = 24    # words up to this length are compared by the free group too, where images can get exponentially long


class TestUltraSummitSet(unittest.TestCase):
    def test_moves(self):
        """The braid that each move gives is the conjugate by its braid."""
        rng = random.Random(4)
        for _ in range(150):
            n = rng.randrange(1, 6)
            braid = normal_form(n, random_word(rng, n, 12))
            for moved in (cycling(braid), decycling(braid)):
                self.assertEqual(moved.braid, moved.by.inverse() * braid * moved.by)
            for s in rng.choices(canonical_factors(n), k=3):
                by = NormalForm.of_factors(n, 0, (s,))
                self.assertEqual(conjugated(braid, s), by.inverse() * braid * by)

    def test_long_paths(self):
        """200 cyclings and decyclings: the braid that is kept conjugates as their product, and is much shorter."""
        rng, n_shorter = random.Random(11), 0
        for _ in range(30):
            n = rng.randrange(3, 7)
            start = normal_form(n, random_word(rng, n, 10))
            for move in (cycling, decycling):
                braid, path = start, []
                for _ in range(200):
                    braid, by = move(braid)
                    path.append(by)
                kept = conjugacy._path_product(start, path)
                self.assertEqual(kept.inverse() * start * kept, braid)
                n_shorter += 10 * len(kept.factors) < len(conjugacy.product(n, path).factors)
        self.assertGreater(n_shorter, 30)

    def test_bkl_example(self):
        """BKL, p. 30: the same inf, sup and size of the super summit set."""
        for braid in BKL_PAIR:
            form = normal_form(4, braid.word)
            summit, ultra = super_summit_set(form), ultra_summit_set(form, MANY)
            self.assertEqual({(other.inf, other.sup) for other in summit}, {(-3, 4)})
            self.assertEqual((len(summit), len(ultra), n_circuits(ultra)), (56, 28, 1))

    def test_by_definition(self):
        """The set is that of the elements of the super summit set on a circuit, and a conjugate has the same one."""
        rng, numbers, smaller = random.Random(5), set(), 0
        for _ in range(150):
            n = rng.choice((2, 3, 4, 4, 4))
            word, by = random_word(rng, n, 13), random_word(rng, n, 5)
            braid = normal_form(n, word)
            ultra = ultra_summit_set(braid, MANY)
            with self.subTest(n=n, word=word, by=by):
                self.assertEqual(ultra_summit_set(normal_form(n, (*inverse(by), *word, *by)), MANY), ultra)
                summit = super_summit_set(braid)
                self.assertEqual(ultra, set(filter(on_a_circuit, summit)))
                numbers.add(min(n_circuits(ultra), 3))
                smaller += len(ultra) < len(summit)
        self.assertEqual(numbers, {1, 2, 3})
        self.assertGreater(smaller, 3)

    def test_several_improvements(self):
        """Conjugates by long words, whose inf has to go up and whose sup has to go down more than once."""
        rng, several = random.Random(6), [0, 0]
        for _ in range(40):
            n = rng.choice((3, 4, 5))
            word, by = random_word(rng, n, 5), random_word(rng, n, 14)
            braid, conjugate = normal_form(n, word), normal_form(n, (*inverse(by), *word, *by))
            ultra = ultra_summit_set(braid, MANY)
            self.assertEqual(ultra_summit_set(conjugate, MANY), ultra, (n, word, by))
            for place, (move, value) in enumerate(((cycling, 'inf'), (decycling, 'sup'))):
                other, values = conjugate, set()
                while (value_now := getattr(other, value)) != getattr(next(iter(ultra)), value):
                    values.add(value_now)
                    other = move(other).braid
                several[place] += len(values) > 1
        self.assertGreater(min(several), 10)


class TestBraidConjugacy(unittest.TestCase):
    n_free_checks = 0

    def verdict(self, first, second, **options):
        """The verdict, after a check of the answer in the other direction, and of first by = by second with the
        classical generators and, for short words, with the free group."""
        n = first.n_strands
        there, back = (braid_conjugacy(*pair, **options) for pair in ((first, second), (second, first)))
        self.assertEqual((there.verdict, there.first, there.second), (back.verdict, first, second))
        for result in (there, back):
            self.assertEqual(result.by is not None, result.verdict == 'conjugate')
            if result.by is None:
                continue
            words = result.first.word + result.by.word, result.by.word + result.second.word
            self.assertEqual(*map(classical_braids(n).of_word, words))
            if max(map(len, words)) <= SHORT:
                self.assertEqual(*(free_action(n, word) for word in words))
                self.n_free_checks += 1
        return there.verdict

    def test_random_conjugates(self):
        rng = random.Random(7)
        for _ in range(150):
            n = rng.randrange(2, 6)
            braid = Braid(n, random_word(rng, n, 7))
            other = conjugated_by(braid, random_word(rng, n, 4))
            with self.subTest(braid=braid, other=other):
                self.assertEqual(self.verdict(braid, other), 'conjugate')
        self.assertGreater(self.n_free_checks, 100)

    def check_with_classical_generators(self, rng, n, length, n_braids):
        """All pairs of random braids with the same writhe against the second way."""
        classical, by_writhe, seen = classical_braids(n), {}, {'conjugate': 0, 'not conjugate': 0}
        for _ in range(n_braids):
            braid = Braid(n, random_word(rng, n, length))
            by_writhe.setdefault(braid.writhe, {})[braid] = classical.smallest(braid.word)
        for braids in by_writhe.values():
            for (first, ours), (second, theirs) in itertools.combinations(braids.items(), 2):
                expected = 'conjugate' if ours == theirs else 'not conjugate'
                self.assertEqual(braid_conjugacy(first, second).verdict, expected, (first, second))
                seen[expected] += 1
        self.assertGreater(min(seen.values()), 50, seen)

    def test_classical_generators_3(self):
        self.check_with_classical_generators(random.Random(8), 3, 9, 90)

    def test_classical_generators_4(self):
        self.check_with_classical_generators(random.Random(9), 4, 5, 90)

    def test_fixed_pairs(self):
        def F(u, v, w):
            return Braid(3, [k for i, e in ((1, u), (2, v), (1, w), (2, -1)) for k in [i if e > 0 else -i] * abs(e)])

        for (u, v, w), expected in (((-3, 3, 2), 'conjugate'), ((3, 4, -3), 'conjugate'), ((3, -2, 2), 'not conjugate'),
                                    ((4, 2, 3), 'not conjugate'), ((-4, 2, 3), 'not conjugate')):
            self.assertEqual(self.verdict(F(u, v, w), F(w, v, u)), expected, (u, v, w))
        self.assertEqual(self.verdict(*BKL_PAIR), 'not conjugate')    # BKL, p. 30

    def test_ng_table(self):
        """The two braids of a knot are different transverse knots (Ng, arXiv:1010.0451v2, p. 31)."""
        for name, braids in NG_KNOTS.items():
            with self.subTest(name=name):
                self.assertEqual(self.verdict(*braids), 'not conjugate')
                expected = {'m(7_6)': (True, False), '9_44': (True, False), 'm(10_132)': (False, True),
                            'm(10_145)': (False, True), '12n_591': (False, True)}.get(name, (True, True))
                self.assertEqual(tuple(braid_conjugacy(braid, braid.mirror()).verdict == 'conjugate'
                                       for braid in braids), expected)

    def test_few_strands(self):
        self.assertEqual(self.verdict(Braid(1), Braid(1)), 'conjugate')
        for a, b in itertools.product((-3, -1, 0, 1, 2), repeat=2):    # the powers of delta = sigma_1
            braids = [Braid(2, [1 if e > 0 else -1] * abs(e)) for e in (a, b)]
            self.assertEqual(self.verdict(*braids), 'conjugate' if a == b else 'not conjugate')
        for n, first, second, expected in ((4, (), (2, -2), 'conjugate'), (4, (), (2, -3), 'not conjugate'),
                                           (4, (1, 1, 3, 3), (3, 1, 3, 1), 'conjugate'),
                                           (4, (1, 1, 3), (3, 3, 1), 'conjugate'),    # by the half twist
                                           (4, (1, 1, 3, 3), (1, 1, 2, 2), 'not conjugate')):
            self.assertEqual(self.verdict(Braid(n, first), Braid(n, second)), expected, (first, second))

    def test_without_a_search(self):
        with mock.patch.object(conjugacy, 'explore', side_effect=AssertionError):
            self.assertEqual(self.verdict(Braid(3, (1,)), Braid(3, (1, 2))), 'not conjugate')    # the writhe
            self.assertEqual(self.verdict(Braid(3, (1, 2)), Braid(3, (1, 1))), 'not conjugate')    # inf

    def test_wrong_conjugation(self):
        """An answer that fails the check is an error, not 'conjugate'."""
        wrong = conjugacy.ConjugacySearch('conjugate', normal_form(3, (1,)))
        with (mock.patch('legendrian_links.transverse.find_conjugation', return_value=wrong),
              self.assertRaisesRegex(RuntimeError, 'has a bug')):
            braid_conjugacy(Braid(3, (1, 2)), Braid(3, (1, 2)))

    def test_refusals(self):
        braid = Braid(2)
        for arguments, error, message in (
                (((1, 1), braid), TypeError, 'not tuple'), ((braid, 'x'), TypeError, 'not str'),
                ((braid, Braid(3)), ValueError, 'these have 2 and 3'), ((braid, braid, 0), ValueError, 'at least 1'),
                ((braid, braid, 1.5), TypeError, 'max_steps must be an integer')):
            with self.subTest(arguments=arguments), self.assertRaisesRegex(error, message):
                braid_conjugacy(*arguments)


class TestLimit(unittest.TestCase):
    # Braids and words to conjugate them by, and the number of circuits of their ultra summit sets. For all but the last
    # the two elements that the search starts with are on different circuits
    PAIRS = [(Braid(3, (-2, 2, -2, -2, -2, 1)), (-2,), 3), (Braid(4, (-3, -3, -3, 2)), (1, -1, 3), 4),
             (Braid(4, (-2, 1, 1, 1, -2)), (-1, -1), 3), (Braid(5, (4, -3)), (-1, 2), 2),
             (Braid(5, (1, 2, -4, 1)), (2, -1, 2), 3), (Braid(4, (1, 1, 3, -2, 1)), (2, 2, -1), 1)]

    def test_circuits(self):
        for braid, by, number in self.PAIRS:
            forms = [normal_form(braid.n_strands, word) for word in (braid.word, conjugated_by(braid, by).word)]
            sets = [ultra_summit_set(form, MANY) for form in forms]
            self.assertEqual((sets[0], n_circuits(sets[0])), (sets[1], number))
            X, Y = (conjugacy.ultra_summit_element(form, conjugacy._Steps(MANY)).braid for form in forms)
            circuit = {X, *conjugacy._circuit(X, {}, conjugacy._Steps(MANY))}
            self.assertEqual(Y in circuit, number == 1, braid)

    def test_right_or_undecided(self):
        """At every limit the verdict is that of the full search or 'undecided', in both directions."""
        pairs = [(braid, conjugated_by(braid, by)) for braid, by, _ in self.PAIRS] + [BKL_PAIR]
        for first, second in pairs:
            full, known = braid_conjugacy(first, second).verdict, []
            for max_steps in (*range(1, 60), 100, 200, 500, 1000, 5000):
                there, back = (braid_conjugacy(*pair, max_steps) for pair in ((first, second), (second, first)))
                self.assertEqual(there.verdict, back.verdict)
                self.assertIn(there.verdict, (full, 'undecided'))
                known.append(there.verdict != 'undecided')
            self.assertEqual({known[0], known[-1]}, {False, True})
            self.assertEqual(known, sorted(known))

    def test_second_direction(self):
        """Some limits are enough from one of the two braids only, and by is right then too."""
        rng, explore, used = random.Random(10), conjugacy.explore, 0

        def counted(start, target, steps):
            calls.append(start)
            return explore(start, target, steps)

        for _ in range(60):
            n = rng.choice((3, 4))
            first = Braid(n, random_word(rng, n, 9))
            second = conjugated_by(first, random_word(rng, n, 3))
            for max_steps in (15, 25, 40):
                calls = []
                with mock.patch.object(conjugacy, 'explore', counted):
                    result = braid_conjugacy(first, second, max_steps)
                if len(calls) == 2 and result.verdict == 'conjugate':
                    used += 1
                    self.assertTrue(same_braid(conjugated_by(first, result.by.word), second))
        self.assertGreater(used, 3)

    def test_unknown_start(self):
        """If one of the first elements is not found, the verdict is 'undecided', also if the other one is known."""
        short = Braid(4, (2, 3, 2, 2, -1))
        long = conjugated_by(short, (-3, -2, 1, 2, 2, 1))
        self.assertEqual(braid_conjugacy(short, long).verdict, 'conjugate')
        limits = [next(m for m in range(1, 200) if ultra_element_found(braid, m)) for braid in (short, long)]
        self.assertLess(*limits)
        for pair in ((short, long), (long, short)):
            self.assertEqual(braid_conjugacy(*pair, limits[1] - 1).verdict, 'undecided')

    def test_many_strands(self):
        """There are 2,674,440 canonical factors on 14 strands, and none of them is listed."""
        braid = Braid(14, [k if k % 3 else -k for k in range(1, 14)] * 2)
        with mock.patch.object(conjugacy, 'canonical_factors', side_effect=AssertionError):
            self.assertEqual(braid_conjugacy(braid, conjugated_by(braid, (3, -7, 8))).verdict, 'undecided')
            on_its_circuit = cycling(cycling(normal_form(14, braid.word)).braid).braid
            self.assertEqual(braid_conjugacy(braid, Braid(14, on_its_circuit.word())).verdict, 'conjugate')

    def test_hash_seeds(self):
        """The same answers with other values of PYTHONHASHSEED."""
        pairs = [(braid, conjugated_by(braid, by)) for braid, by, _ in self.PAIRS]
        code = ("from legendrian_links.transverse import Braid, braid_conjugacy\n"
                f"print([braid_conjugacy(*pair, m) for pair in {pairs!r} for m in (10, 20, 40, 80, 10**5)])")
        processes = [subprocess.Popen([sys.executable, '-c', code], env={**os.environ, 'PYTHONHASHSEED': seed},
                                      stdout=subprocess.PIPE, text=True) for seed in ('1', '2')]
        outputs = [process.communicate()[0] for process in processes]
        self.assertEqual([process.returncode for process in processes], [0, 0])
        self.assertEqual(outputs[0], outputs[1])
        self.assertIn("'undecided'", outputs[0])
        self.assertIn("'conjugate'", outputs[0])


def ultra_element_found(braid, max_steps):
    """Whether max_steps are enough for an element of the ultra summit set."""
    try:
        conjugacy.ultra_summit_element(normal_form(braid.n_strands, braid.word), conjugacy._Steps(max_steps))
    except conjugacy._LimitReachedError:
        return False
    return True


if __name__ == "__main__":
    unittest.main()
