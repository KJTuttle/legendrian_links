"""Moves between braids that keep the transverse closure (algebra/braid_moves.py, with check_braid_moves of
transverse.py).

NT is Ng and Thurston, arXiv:0812.3665v2.
"""
import dataclasses
import doctest
import itertools
import random
import unittest

from legendrian_links.algebra import braid_moves
from legendrian_links.algebra.braid_moves import half_twist, moves, power_word, swap_steps, turned
from legendrian_links.transverse import Braid, BraidMove, check_braid_moves, same_braid
from test_braid_conjugacy import free_action, inverse, random_word, rewritten


def as_moves(steps):
    """The steps of algebra/braid_moves.py as those of transverse.py."""
    return tuple(BraidMove(step.kind, Braid(step.n_strands, step.word),
                           None if step.by is None else Braid(before.n_strands, step.by))
                 for before, step in zip([steps[0], *steps], steps, strict=False))


def random_swap(rng, n):
    """Random a, v and b for a swap on n strands."""
    a, b = random_word(rng, n - 1, 4), random_word(rng, n - 1, 4)
    return a, rng.choice([v for v in range(-4, 5) if v]), b


class TestDocstrings(unittest.TestCase):
    def test_examples(self):
        result = doctest.testmod(braid_moves)
        self.assertGreater(result.attempted, 0)
        self.assertEqual(result.failed, 0)


class TestMoves(unittest.TestCase):
    def assert_steps(self, n, word, steps):
        """That every step is right by the definitions, and each conjugation also by the free group."""
        for step in steps:
            if step.kind == 'conjugation':
                self.assertEqual(step.n_strands, n)
                conjugate = (*inverse(step.by), *word, *step.by)
                self.assertTrue(same_braid(Braid(n, conjugate), Braid(n, step.word)), step)
                self.assertEqual(free_action(n, conjugate), free_action(n, step.word), step)
            else:
                self.assertIsNone(step.by)
                (fewer, short), (more, long) = sorted([(n, word), (step.n_strands, step.word)])
                self.assertEqual((more, step.kind), (fewer + 1, 'stabilization' if n == fewer else 'destabilization'))
                self.assertTrue(same_braid(Braid(more, (*short, fewer)), Braid(more, long)), step)
            n, word = step.n_strands, step.word

    def test_swap(self):
        """The five steps from a s^v b s to a s b s^v for s = sigma_(n-1)."""
        rng = random.Random(1)
        for _ in range(150):
            n = rng.randrange(3, 6)
            a, v, b = random_swap(rng, n)
            with self.subTest(n=n, a=a, v=v, b=b):
                steps, s = swap_steps(n, a, v, b), n - 1
                self.assert_steps(n, (*a, *power_word(s, v), *b, s), steps)
                self.assertEqual((steps[-1].n_strands, steps[-1].word), (n, (*a, s, *b, *power_word(s, v))))
                self.assertEqual([step.kind for step in steps], ['conjugation', 'stabilization', 'conjugation',
                                                                 'destabilization', 'conjugation'])

    def test_half_twist(self):
        for n in range(2, 7):
            twist = half_twist(n)
            for i in range(1, n):
                for k, image in ((i, n - i), (-i, i - n)):
                    self.assertEqual(turned(n, (k,)), (image,))
                    self.assertTrue(same_braid(Braid(n, (*inverse(twist), k, *twist)), Braid(n, (image,))))
                    self.assertEqual(free_action(n, (*inverse(twist), k, *twist)), free_action(n, (image,)))

    def test_moves_of_words(self):
        """Every move of a rotated word a s^v b s or a s, at both ends, with right steps."""
        rng, seen = random.Random(2), set()
        for _ in range(150):
            n = rng.randrange(3, 6)
            a, v, b = random_swap(rng, n)
            v = rng.choice((0, v))
            word = (*a, *power_word(n - 1, v), *b, n - 1)
            for end, whole in enumerate((word, turned(n, word))):
                place = rng.randrange(len(whole))
                start = whole[place:] + whole[:place]
                found = list(moves(n, start))
                with self.subTest(n=n, word=start):
                    for steps in found:
                        self.assert_steps(n, start, steps)
                        seen.add((end, len(steps), v))
                    if v == 0:
                        self.assertIn((n - 1, len(a + b)), [(steps[-1].n_strands, len(steps[-1].word))
                                                            for steps in found])
                    elif a and b and v != 1:
                        self.assertIn((*a, n - 1, *b, *power_word(n - 1, v)), [steps[-1].word for steps in found])
        self.assertEqual({(end, length) for end, length, _ in seen}, {(0, 2), (0, 6), (1, 2), (1, 6)})
        self.assertLessEqual({-4, -1, 2, 4}, {v for _, _, v in seen})

    def test_no_moves(self):
        """No negative stabilization is undone, and the single letter of a swap is never an inverse."""
        for n, word in ((1, ()), (2, ()), (2, (-1,)), (2, (1, 1)), (3, (1, 1, 1, -2)), (3, (-1, 2, 2, 2)),
                        (3, (1, 1, 2, 2, 1, 1, -2)), (3, (1, 1, -2, -2, 1, 1, -2)), (3, (1, 1, 2, 1, 1, 2)),
                        (3, (1, 1, 2, -1, -1, 2, 1, 1, 2)), (3, (1, 1, 2, -2, 1, 1, 2)), (3, (1, 1, 2, 2, 1, 1, 2, 2))):
            with self.subTest(n=n, word=word):
                self.assertEqual(list(moves(n, word)), [])

    def test_two_strands(self):
        self.assertEqual([steps[-1][:3] for steps in moves(2, (1,))], [('destabilization', 1, ())])


BY_HAND = Braid(3, (1, 2, 2, 2, -1, 2)), Braid(2, (1, 1, 1))    # the same transverse knot, both with sl = 1
MOVES_BY_HAND = (BraidMove('conjugation', Braid(3, (1, 1, 1, 2)), Braid(3, (-2,))),
                 BraidMove('destabilization', Braid(2, (1, 1, 1))))


class TestCheck(unittest.TestCase):
    def test_right_chains(self):
        """The chain by hand, and swaps with other words for the braids, forwards and backwards."""
        self.assertTrue(check_braid_moves(*BY_HAND, MOVES_BY_HAND))
        rng = random.Random(3)
        for _ in range(60):
            n = rng.randrange(3, 6)
            a, v, b = random_swap(rng, n)
            chain = [dataclasses.replace(move, braid=Braid(move.braid.n_strands, rewritten(
                rng, move.braid.n_strands, move.braid.word))) for move in as_moves(swap_steps(n, a, v, b))]
            first, second = Braid(n, (*a, *power_word(n - 1, v), *b, n - 1)), chain[-1].braid
            self.assertTrue(check_braid_moves(first, second, chain))
            other = {'stabilization': 'destabilization', 'destabilization': 'stabilization'}
            back = [BraidMove(other.get(move.kind, move.kind), before,
                              move.by and Braid(move.by.n_strands, inverse(move.by.word)))
                    for before, move in zip([first, *(move.braid for move in chain)], chain, strict=False)][::-1]
            self.assertTrue(check_braid_moves(second, first, back))

    def test_empty_chain(self):
        for first, second, right in ((Braid(3, (1, 2, 1)), Braid(3, (2, 1, 2)), True), (Braid(1), Braid(1), True),
                                     (Braid(3, (1, 2)), Braid(3, (2, 1)), False), (Braid(1), Braid(2, (1,)), False)):
            self.assertIs(check_braid_moves(first, second, ()), right)

    def test_wrong_chains(self):
        """Chains with one change."""
        a, v, b = (1, -2, 1), -2, (2, 2, 1)
        chain = as_moves(swap_steps(4, a, v, b))
        first, second = Braid(4, (*a, -3, -3, *b, 3)), Braid(4, (*a, 3, *b, -3, -3))
        self.assertTrue(check_braid_moves(first, second, chain))

        def assert_wrong(*changed, start=first, end=second):
            self.assertIs(check_braid_moves(start, end, changed), False, changed)

        for i, move in enumerate(chain):
            before, after, n = chain[:i], chain[i + 1:], move.braid.n_strands
            changes = [dataclasses.replace(move, braid=Braid(n, (*move.braid.word[:-1], other)))
                       for other in (1, -move.braid.word[-1])]
            changes += [dataclasses.replace(move, braid=Braid(n + 1, move.braid.word)),
                        *(dataclasses.replace(move, kind=kind) for kind in (
                            'conjugation', 'stabilization', 'destabilization', 'negative stabilization', '', None)
                          if kind != move.kind)]
            if move.kind == 'conjugation':
                word = move.by.word
                changes += [dataclasses.replace(move, by=by) for by in (
                    None, Braid(n, inverse(word)), Braid(n, word[1:]), Braid(n + 1, word), Braid(n + 1, (*word, n)))]
            else:
                changes += [dataclasses.replace(move, by=Braid(strands)) for strands in (n - 1, n, n + 1)]
            for changed in changes:
                assert_wrong(*before, changed, *after)
            assert_wrong(*before, *after)
        for end in (Braid(4, (*second.word, 1)), Braid(5, second.word), Braid(5, (*second.word, 4)), first):
            assert_wrong(*chain, end=end)
        assert_wrong(*chain, start=Braid(4, (*first.word, 1)))
        assert_wrong(*chain, start=Braid(5, first.word))

    def test_by_on_fewer_strands(self):
        """Its word would fit, but it is not a braid on as many strands."""
        braid = Braid(3, (1, 1, 2, 2))
        for n, right in ((3, True), (2, False), (4, False)):
            chain = [BraidMove('conjugation', Braid(3, (1, 2, 2, 1)), Braid(n, (1,)))]
            self.assertIs(check_braid_moves(braid, chain[0].braid, chain), right)

    def test_negative_stabilization(self):
        """It lowers sl by 2 (NT, Proposition 3), and is a step in neither direction."""
        trefoil, lower = Braid(2, (1, 1, 1)), Braid(3, (1, 1, 1, -2))
        for first, second in itertools.permutations((trefoil, lower)):
            for kind in ('stabilization', 'destabilization'):
                self.assertFalse(check_braid_moves(first, second, [BraidMove(kind, second)]))

    def test_refusals(self):
        braid, wrong = Braid(2, (1,)), BraidMove('stabilization', (1, 2))
        for arguments, message in ((((2, (1,)), braid, ()), 'Expected a Braid, not tuple'),
                                   ((braid, 'braid', ()), 'Expected a Braid, not str'),
                                   ((braid, braid, None), 'sequence of BraidMoves, not NoneType'),
                                   ((braid, braid, [braid]), 'Expected a BraidMove, not Braid'),
                                   ((braid, braid, [wrong]), 'Expected a Braid, not tuple'),
                                   ((braid, braid, [BraidMove('conjugation', braid, (1,))]),
                                    'Expected a Braid, not tuple')):
            with self.subTest(message=message), self.assertRaisesRegex(TypeError, message):
                check_braid_moves(*arguments)


if __name__ == "__main__":
    unittest.main()
