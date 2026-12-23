"""Tests of cyclic words: the rotation sign, canonical representatives and the enumeration."""
import itertools
import random
import unittest
from collections import Counter

import pytest

from legendrian_links.surgery.cyclic_words import (
    canonical,
    cyclic_words,
    is_cyclically_composable,
    rotation_data,
    rotation_sign,
    word_counts_by_degree,
)
from legendrian_links.surgery.necklace import necklace_series, necklace_series_weighted
from legendrian_links.surgery.quiver_dga import QuiverDGA
from legendrian_links.surgery.weights import action_weights, word_weight
from surgery_examples import EXAMPLES, PLATS
from test_surgery_dga import FAST_KNOTS, converted


def free_dga(chords):
    """A DGA with zero differential; chords are (degree, top, bottom)."""
    return QuiverDGA.from_terms([(f'c{i}', d, a, b) for i, (d, a, b) in enumerate(chords)], {})


# Four small sets of chords, as (degree, top, bottom), with their counts of good cyclic words in degrees 0 to 7
NECKLACE_CASES = {
    'unknot': ([(1, 0, 0)], [0, 1, 0, 1, 0, 1, 0, 1]),
    'knot 1,2,1,3': ([(1, 0, 0), (2, 0, 0), (1, 0, 0), (3, 0, 0)], [0, 2, 2, 7, 11, 23, 44, 101]),
    'hopf-like': ([(1, 0, 1), (1, 1, 0), (1, 0, 0), (1, 1, 1)], [0, 2, 1, 4, 4, 8, 10, 20]),
    'mixed link': ([(1, 0, 1), (2, 1, 0), (1, 0, 0), (2, 1, 1), (3, 0, 1)], [0, 1, 1, 2, 2, 4, 4, 7]),
}


def brute_force(dga, weights, max_weight):
    """{degree: sorted reps} by listing every cyclically composable word of weight <= max_weight and reducing it."""
    n = len(dga.generators)
    reps = {}

    def extend(word, weight):
        if is_cyclically_composable(dga, word):
            sign, rep = canonical(dga, word)
            if sign:
                reps.setdefault(dga.word_degree(rep), set()).add(rep)
        for c in range(n):
            if weight + weights[c] <= max_weight and (not word or dga.composable(word[-1], c)):
                extend(word + (c,), weight + weights[c])

    extend((), 0)
    return {k: sorted(v, key=lambda r: (word_weight(weights, r), r)) for k, v in reps.items()}


def primitive_root(word):
    m = len(word)
    for r in range(1, m + 1):
        if m % r == 0 and word[:r] * (m // r) == word:
            return word[:r], m // r
    return None


class TestCanonical(unittest.TestCase):

    def setUp(self):
        self.dga = free_dga([(1, 0, 0), (0, 0, 0), (2, 0, 0)])   # odd, even, even

    def test_p_to_the_m_is_one(self):
        for m in range(1, 7):
            for word in itertools.product(range(3), repeat=m):
                sign, current = 1, word
                for _ in range(m):
                    sign *= rotation_sign(self.dga, current)
                    current = current[1:] + current[:1]
                self.assertEqual((sign, current), (1, word))

    def test_bad_word_rule(self):
        """canonical gives sign 0 exactly for u^k with |u| odd and k even, on all words of length <= 8."""
        for m in range(1, 9):
            for word in itertools.product(range(3), repeat=m):
                u, k = primitive_root(word)
                bad = self.dga.word_degree(u) % 2 == 1 and k % 2 == 0
                sign, rep = canonical(self.dga, word)
                self.assertEqual(sign == 0, bad, word)
                self.assertEqual(rep, min(word[i:] + word[:i] for i in range(m)))

    def test_sign_is_consistent_under_rotation(self):
        """[w] = s [rep] and [P w] = [w], so canonical(rot w) carries the sign of w times the rotation sign."""
        for m in range(1, 7):
            for word in itertools.product(range(3), repeat=m):
                s, rep = canonical(self.dga, word)
                rotated = word[1:] + word[:1]
                s2, rep2 = canonical(self.dga, rotated)
                self.assertEqual(rep, rep2)
                self.assertEqual(s, rotation_sign(self.dga, word) * s2, word)


class TestRotationData(unittest.TestCase):
    """rotation_data against its definition, on words with letters of both parities."""

    def setUp(self):
        self.dga = free_dga([(1, 0, 0), (0, 0, 0), (-1, 0, 0), (2, 0, 0)])

    def by_definition(self, word):
        """(sign, rep, r, period) from the list of all P^g word, g = 0, ..., len(word), one letter at a time."""
        rotations = [(1, word)]
        for _ in word:
            sign, w = rotations[-1]
            rotations.append((sign * rotation_sign(self.dga, w), w[1:] + w[:1]))
        period = next(g for g, (_, w) in enumerate(rotations) if g and w == word)
        rep = min(w for _, w in rotations)
        r, sign = next((g, s) for g, (s, w) in enumerate(rotations) if g and w == rep)
        return (sign if rotations[period][0] == 1 else 0), rep, r, period

    def test_random_words(self):
        rng, seen = random.Random(1), Counter()
        for _ in range(3000):
            root = tuple(rng.randrange(4) for _ in range(rng.randint(1, 5)))
            word = root * rng.choice([1, 1, 2, 3, 4])
            data = rotation_data(self.dga, word)
            self.assertEqual(tuple(data), self.by_definition(word), word)
            self.assertEqual(canonical(self.dga, word), (data.sign, data.rep), word)
            seen.update({f'sign {data.sign}': 1, 'canonical': word == data.rep, 'powers': data.period < len(word)})
        for case in ('sign -1', 'sign 0', 'sign 1', 'canonical', 'powers'):
            self.assertGreater(seen[case], 100, case)

    def test_by_hand(self):
        """With a and b of degrees 1 and 0: b a goes to a b past an even letter, and a b is its own rep, reached after
        a full period. a a is bad (P swaps two odd letters), and its rep, r and period are still given."""
        self.assertEqual(rotation_data(self.dga, (1, 0)), (1, (0, 1), 1, 2))
        self.assertEqual(rotation_data(self.dga, (0, 1)), (1, (0, 1), 2, 2))
        self.assertEqual(rotation_data(self.dga, (0, 0)), (0, (0, 0), 1, 1))
        self.assertEqual(rotation_data(self.dga, (2, 0)), (-1, (0, 2), 1, 2))
        self.assertEqual(rotation_data(self.dga, (1, 0, 1, 0)), (0, (0, 1, 0, 1), 1, 2))
        with self.assertRaises(ValueError):
            rotation_data(self.dga, ())

    def test_sign_of_several_letters(self):
        """The sign of P^g is the product of the signs of g single steps."""
        for word in itertools.product(range(4), repeat=4):
            sign, current = 1, word
            for g in range(5):
                self.assertEqual(rotation_sign(self.dga, word, letters=g), sign, (word, g))
                sign *= rotation_sign(self.dga, current)
                current = current[1:] + current[:1]


class TestEnumeration(unittest.TestCase):

    def test_necklace_counts(self):
        for name, (chords, expected) in NECKLACE_CASES.items():
            dga = free_dga(chords)
            w = (1,) * len(chords)
            self.assertEqual([len(cyclic_words(dga, w, k, 7)) for k in range(8)], expected, name)

    # Examples whose brute force at weight 8 takes well under a second; the default run checks the others at weight 6
    SMALL = ('unknot', 'unknot_n4', 'trefoil', 'hopf', 'unknot_tb-3', 'm3_1')

    def compare_with_brute_force(self, names, max_weight):
        dgas = {name: converted(name)[1] for name in names}
        dgas.update({'hand ' + name: QuiverDGA.from_terms(*ex) for name, ex in EXAMPLES.items()})
        dgas.update({'necklace ' + name: free_dga(chords) for name, (chords, _) in NECKLACE_CASES.items()})
        for name, dga in dgas.items():
            cap = max_weight(name)
            w = action_weights(dga)
            expected = brute_force(dga, w, cap)
            degrees = [g.degree for g in dga.generators]
            for k in range(min(min(degrees) * cap, 0), max(max(degrees) * cap, 0) + 1):
                self.assertEqual(list(cyclic_words(dga, w, k, cap)), expected.get(k, []), (name, k, cap))

    def test_matches_brute_force(self):
        """The pruned search equals brute force on the plats in PLATS and FAST_KNOTS, the hand-entered DGAs in
        EXAMPLES and the NECKLACE_CASES, up to weight 8 for the small plats and 6 for the rest."""
        self.compare_with_brute_force(list(PLATS) + FAST_KNOTS, lambda name: 8 if name in self.SMALL else 6)

    @pytest.mark.slow
    def test_matches_brute_force_weight_8(self):
        """The same on all of those examples up to weight 8 (about a minute)."""
        self.compare_with_brute_force(list(PLATS) + FAST_KNOTS, lambda name: 8)

    def test_reps_are_canonical_and_sorted(self):
        dga = converted('trefoil')[1]
        w = action_weights(dga)
        reps = cyclic_words(dga, w, 1, 8)
        self.assertEqual(len(reps), 242)
        self.assertEqual(list(reps), sorted(reps, key=lambda r: (word_weight(w, r), r)))
        for rep in reps:
            self.assertEqual(canonical(dga, rep), (1, rep))
            self.assertTrue(is_cyclically_composable(dga, rep))


class TestNecklace(unittest.TestCase):

    def test_necklace_cases(self):
        for name, (chords, expected) in NECKLACE_CASES.items():
            self.assertEqual(necklace_series(free_dga(chords), 7), expected, name)

    def test_against_brute_force(self):
        """The weighted series equals brute-force counts on every example at weight 6, and the unweighted series
        equals them on the necklace cases through degree 9."""
        dgas = {name: converted(name)[1] for name in list(PLATS) + FAST_KNOTS}
        dgas.update({'hand ' + name: QuiverDGA.from_terms(*ex) for name, ex in EXAMPLES.items()})
        for name, dga in dgas.items():
            w = action_weights(dga)
            counts = {k: len(v) for k, v in brute_force(dga, w, 6).items()}
            self.assertEqual(necklace_series_weighted(dga, w, 6), {k: v for k, v in counts.items() if v}, name)
        for name, (chords, _) in NECKLACE_CASES.items():
            dga = free_dga(chords)
            w = (1,) * len(chords)
            expected = word_counts_by_degree(dga, w, range(10), 9)
            self.assertEqual(necklace_series(dga, 9), [expected[k] for k in range(10)], name)

    def test_needs_positive_degrees(self):
        with self.assertRaises(ValueError):
            necklace_series(converted('trefoil')[1], 5)


if __name__ == '__main__':
    unittest.main()
