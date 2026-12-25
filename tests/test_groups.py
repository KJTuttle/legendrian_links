"""Tests for groups.py: the conjugacy problem in free, free abelian and C'(1/6) groups."""
import itertools
import random
import unittest
from collections import Counter, defaultdict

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

    def test_refusals(self):
        """Presentations that are close to one of the three kinds. pi_1 of the torus as a hexagon has pieces of exactly
        a sixth of the relator. One commutator does not make three generators commute. The Klein bottle's relator is
        not a commutator."""
        for n, relator in ((3, (1, 2, 3, -1, -2, -3)), (3, (1, 2, -1, -2)), (2, (1, 2, -1, 2))):
            with self.subTest(relator=relator), self.assertRaises(NotImplementedError):
                presented_group(n, [relator])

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

    def test_no_two_layers(self):
        """In the usual presentation of a surface group no three relators can meet around a vertex."""
        for genus in (2, 3):
            relator = tuple(x for i in range(1, 2 * genus, 2) for x in (i, i + 1, -i, -i - 1))
            self.assertFalse(presented_group(2 * genus, [relator])._two_layers, genus)


class TestTwoLayers(unittest.TestCase):
    """Conjugate words whose annular diagram has two layers of regions, so that no piece conjugates them."""

    R1, R2 = (-3, 4, 3, -2, 3, 2, -4, -3), (-1, 4, 1, -2, -4, -4, 2, 4)

    def test_example(self):
        G = presented_group(4, [self.R1, self.R2])
        self.assertEqual(G.max_piece(), 1)
        u, v, w, z = self.R1[:4], self.R2[:4], (4, -2), (3, 4, 4)
        self.assertTrue(G.equal(u, free_reduce(z + v + invert(z))))
        self.assertTrue(G.is_conjugate(u, w))  # by a piece
        self.assertTrue(G.is_conjugate(w, v))  # by a piece
        self.assertTrue(G.is_conjugate(u, v))
        self.assertTrue(G.is_conjugate(v, u))
        self.assertTrue(G.is_conjugate(u + u, v + v))
        self.assertFalse(G.is_conjugate(u + u, v))
        self.assertFalse(G.is_conjugate(u, (3, 4, -2)))

    def test_random_rings(self):
        """Relators read from the regions of random diagrams with one to three regions in each layer, so that the
        outer and the inner boundary are conjugate in the group."""
        rng = random.Random(2)

        def word(n, length):
            return tuple(rng.choice((1, -1)) * rng.randint(1, n) for _ in range(length))

        new, sizes = 0, Counter()
        for _ in range(4000):
            k = rng.choice((1, 1, 2, 2, 3))
            n = rng.randint(2, 6)
            n_generators = n + 12 * k  # the last 12 k are used once or not at all
            fresh = iter(range(n + 1, n_generators + 1))
            if k == 1:
                arcs = [word(n, rng.randint(2, 6)) for _ in range(2)]
            else:  # new letters keep the pieces short
                arcs = [tuple(next(fresh) if rng.random() < 0.75 else word(n, 1)[0] for _ in range(rng.randint(3, 6)))
                        for _ in range(2 * k)]

            middle, outer_sides, inner_sides = word(n, 2 * k), word(n, k), word(n, k)
            outer, inner, relators = (), (), []
            for i in range(k):
                j = (i + 1) % k
                e, f = arcs[2 * i], arcs[2 * i + 1]
                outer, inner = outer + e, inner + f
                # Edges to the outer and to the inner layer alternate on the middle curve
                m = (middle[2 * i], middle[2 * i + 1])
                m_shifted = (middle[2 * i + 1], middle[2 * j])
                relators.append(e + (outer_sides[j],) + invert(m) + (-outer_sides[i],))
                relators.append(f + (inner_sides[j],) + invert(m_shifted) + (-inner_sides[i],))
            if any(cyclic_reduce(r) != r for r in relators) or not cyclic_reduce(outer) or not cyclic_reduce(inner):
                continue
            try:
                G = presented_group(n_generators, relators)
            except NotImplementedError:
                continue
            sizes[k] += 1
            self.assertTrue(G.is_conjugate(outer, inner), (relators, outer, inner))
            self.assertTrue(G.is_conjugate(inner, outer), (relators, outer, inner))
            new += not G._conjugate_by_a_piece(G.conjugacy_key(outer), G.conjugacy_key(inner))
        self.assertGreater(new, 10)  # so the case with two layers is really used
        self.assertEqual(set(sizes), {1, 2, 3}, sizes)

    def test_matches_brute_force(self):
        """Short words of one H_1 class that is_conjugate separates have no conjugator of length <= 3."""
        G = presented_group(4, [self.R1, self.R2])
        by_class = defaultdict(set)
        for w in reduced_words(3) + [self.R1[:4], self.R2[:4]]:
            by_class[exponent_sums(w, 4)].add(G.conjugacy_key(w))
        conjugators = reduced_words(3)
        rng = random.Random(5)
        pairs = [p for keys in by_class.values() for p in itertools.combinations(sorted(keys), 2)]
        for u, v in rng.sample(pairs, min(len(pairs), 60)):
            found = any(G.is_trivial(z + u + invert(z) + invert(v)) for z in conjugators)
            if found:
                self.assertTrue(G.is_conjugate(u, v), (u, v))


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
