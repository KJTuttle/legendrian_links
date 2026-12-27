"""The normal form of a braid in the band generators (algebra/braid_conjugacy.py and same_braid of transverse.py).

BKL is Birman, Ko and Lee, arXiv:math/9712211v2.
"""
import doctest
import itertools
import random
import unittest

from legendrian_links.algebra import braid_conjugacy as conjugacy
from legendrian_links.algebra.braid_conjugacy import (
    NormalForm,
    canonical_factors,
    fundamental,
    is_left_factor,
    left_complement,
    meet,
    normal_form,
    right_complement,
    shifted,
    trivial,
)
from legendrian_links.transverse import Braid, same_braid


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
            first, second = random_word(rng, n, 25), random_word(rng, n, 25)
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


if __name__ == "__main__":
    unittest.main()
