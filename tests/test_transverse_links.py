"""Transverse links given by braids (transverse_links.py and the components of a Braid in transverse.py)."""
import itertools
import random
import unittest

from legendrian_links.algebra.transverse_link_homology import labels_after
from legendrian_links.transverse import Braid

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


if __name__ == "__main__":
    unittest.main()
