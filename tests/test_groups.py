"""Tests for groups.py: the conjugacy problem in free, free abelian and C'(1/6) groups."""
import itertools
import random
import unittest

from legendrian_links.surgery.groups import (
    FreeAbelianGroup,
    FreeGroup,
    SmallCancellationGroup,
    cyclic_reduce,
    exponent_sums,
    free_reduce,
    invert,
    least_rotation,
    parse_word,
    presented_group,
    rotations,
    show_word,
)

GENUS_2 = (1, 2, -1, -2, 3, 4, -3, -4)  # [a1, b1][a2, b2]
LETTERS = (1, -1, 2, -2, 3, -3, 4, -4)


def reduced_words(max_length):
    out = [()]
    for k in range(1, max_length + 1):
        out += [w for w in itertools.product(LETTERS, repeat=k) if free_reduce(w) == w]
    return out


class TestPresentations(unittest.TestCase):

    def test_kinds(self):
        self.assertIsInstance(presented_group(3, [(1, -1)]), FreeGroup)
        self.assertIsInstance(presented_group(2, [(2, -1, -2, 1)]), FreeAbelianGroup)
        self.assertIsInstance(presented_group(4, [GENUS_2]), SmallCancellationGroup)
        with self.assertRaises(NotImplementedError):
            presented_group(2, [(1, 1, 2, 2)])

    def test_reductions(self):
        self.assertEqual(free_reduce((1, 2, -2, -1, 3)), (3,))
        self.assertEqual(cyclic_reduce((2, 1, 3, -2)), (1, 3))
        self.assertEqual(invert((1, -2)), (2, -1))

    def test_cyclic_groups(self):
        """Z/n as <a | a^n>. For n even, a^(n/2) and a^(-n/2) are the same element, so no conjugator is needed."""
        def power(i):
            return (1,) * i if i > 0 else (-1,) * -i
        for n in range(3, 9):
            group = SmallCancellationGroup(1, [(1,) * n])
            for i, j in itertools.product(range(-n, n + 1), repeat=2):
                same = (i - j) % n == 0
                self.assertEqual(group.equal(power(i), power(j)), same, (n, i, j))
                self.assertEqual(group.is_conjugate(power(i), power(j)), same, (n, i, j))


class TestSurfaceGroup(unittest.TestCase):

    def setUp(self):
        self.G = presented_group(4, [GENUS_2])

    def test_word_problem(self):
        G = self.G
        self.assertEqual(G.max_piece(), 1)
        self.assertTrue(G.is_trivial(GENUS_2))
        self.assertTrue(G.is_trivial((1, 2) + GENUS_2[3:] + GENUS_2[:3] + (-2, -1)))
        self.assertFalse(G.is_trivial((1, 2, -1, -2)))
        self.assertTrue(G.equal((1, 2, -1, -2), invert((3, 4, -3, -4))))

    def test_conjugacy(self):
        G = self.G
        self.assertTrue(G.is_conjugate((1, 2), (2, 1)))
        self.assertFalse(G.is_conjugate((1,), (2,)))
        self.assertFalse(G.is_conjugate((1, 1), (1,)))
        self.assertTrue(G.is_conjugate((1, 2, -1, -2), (-4, -3, 4, 3)))

    def test_no_false_negatives(self):
        """Conjugates scrambled by relators are always recognised."""
        G, words = self.G, reduced_words(4)
        rng = random.Random(3)
        for _ in range(2000):
            u, z, y = rng.choice(words), rng.choice(words), rng.choice(words)
            v = free_reduce(z + u + invert(z))
            p = rng.randint(0, len(v))
            v = free_reduce(v[:p] + y + rng.choice(G.symmetrized) + invert(y) + v[p:])
            self.assertTrue(G.is_conjugate(u, v), (u, v))

    def test_matches_brute_force(self):
        """Pairs of short classes in one H_1 class that is_conjugate separates have no conjugator of length <= 3."""
        G = self.G
        keys = sorted({G.conjugacy_key(w) for w in reduced_words(3)})
        conjugators = reduced_words(3)
        for u, v in itertools.combinations(keys, 2):
            if exponent_sums(u, 4) != exponent_sums(v, 4) or G.is_conjugate(u, v):
                continue
            self.assertFalse(any(G.is_trivial(z + u + invert(z) + invert(v)) for z in conjugators), (u, v))


if __name__ == '__main__':
    unittest.main()


class TestWordHelpers(unittest.TestCase):
    """Reading, printing and rotating words, and the free and free abelian groups directly."""

    NAMES = {'a': 0, 'b': 1}

    def test_parse_and_show(self):
        self.assertEqual(parse_word('a b^-1 a', self.NAMES), (1, -2, 1))
        self.assertEqual(parse_word('a a^-1 b', self.NAMES), (2,))  # freely reduced
        self.assertEqual(parse_word('1', self.NAMES), ())
        self.assertEqual(parse_word('', self.NAMES), ())
        with self.assertRaisesRegex(ValueError, "unknown letter 'c'"):
            parse_word('a c', self.NAMES)
        self.assertEqual(show_word(()), '1')
        self.assertEqual(show_word((1, -2)), 'g0 g1^-1')
        # Printing then reading gives back every reduced word, with names or the default g0, g1, ...
        default = {f'g{i}': i for i in range(4)}
        for w in reduced_words(3):
            self.assertEqual(parse_word(show_word(w), default), w)
        names = {i: n for n, i in self.NAMES.items()}
        self.assertEqual(show_word((2, -1), names), 'b a^-1')

    def test_rotations(self):
        self.assertEqual(rotations(()), [()])
        self.assertEqual(rotations((1, 2, 3)), [(1, 2, 3), (2, 3, 1), (3, 1, 2)])
        self.assertEqual(least_rotation((3, -1, 2)), (-1, 2, 3))

    def test_free_group(self):
        g = FreeGroup(2)
        self.assertEqual(repr(g), 'FreeGroup(2)')
        self.assertTrue(g.is_trivial((1, 2, -2, -1)))
        self.assertFalse(g.is_trivial((1, 2, -1, -2)))  # a commutator is not trivial in a free group
        self.assertTrue(g.equal((1, 2, -2), (1,)))
        self.assertTrue(g.is_conjugate((1, 2), (2, 1)))
        self.assertTrue(g.is_conjugate((-2, 1, 2), (1,)))
        self.assertFalse(g.is_conjugate((1, 2), (1, -2)))
        self.assertFalse(g.is_conjugate((1,), (-1,)))

    def test_free_abelian_group(self):
        g = FreeAbelianGroup(2)
        self.assertEqual(repr(g), 'FreeAbelianGroup(2)')
        self.assertTrue(g.is_trivial((1, 2, -1, -2)))
        self.assertFalse(g.is_trivial((1, 1, -2)))
        self.assertTrue(g.equal((1, 2), (2, 1)))
        self.assertFalse(g.equal((1,), (2,)))
        self.assertTrue(g.is_conjugate((1, 2, 2), (2, 1, 2)))
        self.assertEqual(g.conjugacy_key((1, -2, -2)), (1, -2))

    def test_small_cancellation_repr(self):
        g = SmallCancellationGroup(4, [GENUS_2])
        self.assertEqual(repr(g), f"SmallCancellationGroup(4, {(GENUS_2,)})")
