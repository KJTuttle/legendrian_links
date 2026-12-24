"""Transverse knots given by braids (transverse.py).

Ng is arXiv:1010.0451v2 and NT is Ng and Thurston, arXiv:0812.3665v2.
"""
import doctest
import random
import unittest

from legendrian_links import transverse
from legendrian_links.transverse import Braid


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
        with self.assertRaisesRegex(ValueError, '2 components'):
            Braid(2, (1, 1)).shortened()


if __name__ == "__main__":
    unittest.main()
