"""Moves between braids that keep the transverse closure, and the search for a chain of them (algebra/braid_moves.py,
with check_braid_moves and find_braid_moves of transverse.py).

NT is Ng and Thurston, arXiv:0812.3665v2, Ng is arXiv:1010.0451v2, and BM is Birman and Menasco,
arXiv:math/0703669v3.
"""
import dataclasses
import doctest
import itertools
import os
import random
import subprocess
import sys
import unittest
from unittest import mock

import pytest

from legendrian_links import transverse
from legendrian_links.algebra import braid_moves
from legendrian_links.algebra.braid_conjugacy import (
    _LimitReachedError,
    _Steps,
    explore,
    normal_form,
    ultra_summit_element,
    ultra_summit_set,
)
from legendrian_links.algebra.braid_moves import (
    Step,
    find_stabilization,
    half_twist,
    moves,
    power_word,
    shown_stabilization,
    swap_steps,
    turned,
)
from legendrian_links.transverse import (
    Braid,
    BraidMove,
    augmentation_numbers,
    braid_conjugacy,
    check_braid_moves,
    find_braid_moves,
    same_braid,
    transverse_pushoff,
)
from test_braid_conjugacy import free_action, inverse, random_word, reduced, rewritten
from test_transverse import NG_GRIDS, NG_KNOTS, diagram, random_knot


def as_moves(steps):
    """The steps of algebra/braid_moves.py as those of transverse.py."""
    return tuple(BraidMove(step.kind, Braid(step.n_strands, step.word),
                           None if step.by is None else Braid(step.n_strands, step.by)) for step in steps)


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


def changed(rng, n, word, n_changes):
    """What random conjugations, stabilizations, destabilizations and swaps make of a braid, on at most 6 strands."""
    for _ in range(n_changes):
        found, choice = list(moves(n, word)), rng.random()
        if found and choice < 0.6:
            n, word = rng.choice(found)[-1][1:3]
        elif choice < 0.75 and n < 6:
            n, word = n + 1, (*word, n)
        elif n > 1:
            by = random_word(rng, n, 3)
            word = reduced((*inverse(by), *word, *by))
    return Braid(n, word)


def flype_braid(u, v, w, e):
    """sigma_1^u sigma_2^v sigma_1^w sigma_2^e."""
    return Braid(3, (*power_word(1, u), *power_word(2, v), *power_word(1, w), *power_word(2, e)))


EXPONENTS = [k for k in range(-4, 5) if abs(k) >= 2]
TRIPLES = [(u, v, w) for u, v, w in itertools.product(EXPONENTS, repeat=3)
           if u < w and flype_braid(u, v, w, 1).n_components == 1]
# BM, Theorem 3 (1), p. 4: the braids of (u, v, w) and (w, v, u) with e = -1 are different transverse knots
DIFFERENT = [(u, v, w) for u, v, w in TRIPLES if len({u, v - 1, w}) == 3 and -2 not in (u, w) and v != 2]


class TestWords(unittest.TestCase):
    def test_relations(self):
        """All words of three letters on 4 strands: a relation keeps the braid, and every braid relation is there."""
        letters = [k for k in range(-3, 4) if k]
        n_changed = 0
        for word in itertools.product(letters, repeat=3):
            for first in (word[:2], word):
                new = braid_moves._rewritten(first)
                if new is not None:
                    self.assertTrue(same_braid(Braid(4, first), Braid(4, new)), (first, new))
                    self.assertNotEqual(new, first)
                    n_changed += len(first) == 3
        self.assertEqual(n_changed, 24)    # for each of 4 pairs (i, j): i j i, i j^e i^(-1), and all signs changed
        self.assertEqual(braid_moves._rewritten((1, -1)), ())
        self.assertEqual(braid_moves._rewritten((1, -3)), (-3, 1))

    def test_neighbours(self):
        """Each neighbour is a conjugate by its braid."""
        rng = random.Random(6)
        for _ in range(100):
            n = rng.randrange(2, 6)
            word = random_word(rng, n, 8)
            for other, by in braid_moves._neighbours(word):
                self.assertTrue(same_braid(Braid(n, (*inverse(by), *word, *by)), Braid(n, other)), (word, other))


class TestSearch(unittest.TestCase):
    def found(self, first, second, **options):
        """The chain from the first braid to the second or None, after a check of it and of the other direction."""
        there, back = (find_braid_moves(*braids, **options) for braids in ((first, second), (second, first)))
        self.assertEqual(there is None, back is None, (first, second))
        for start, end, chain in ((first, second, there), (second, first, back)):
            if chain is None:
                continue
            self.assertTrue(check_braid_moves(start, end, chain))
            for before, after in itertools.pairwise(chain):
                self.assertNotEqual((before.kind, after.kind), ('conjugation', 'conjugation'))
            for move in chain:
                for braid in (move.braid, move.by or move.braid):
                    self.assertEqual(reduced(braid.word), braid.word)
        return there

    def assert_found(self, first, second):
        self.assertIsNotNone(self.found(first, second), (first, second))

    def test_by_hand(self):
        first, second = BY_HAND
        self.assertEqual((first.shortened(), second.shortened()), BY_HAND)
        self.assertEqual([move.kind for move in self.found(first, second)], ['conjugation', 'destabilization'])

    def test_conjugate_and_equal_braids(self):
        first, second = Braid(3, (1, 1, 2, -1)), Braid(3, (1, 2))
        self.assertEqual([move.kind for move in self.found(first, second)], ['conjugation'])
        self.assertEqual(self.found(Braid(3, (1, 2, 1)), Braid(3, (2, 1, 2))), ())

    def test_small_braids(self):
        """1 and 2 strands, empty words and links."""
        for first, second, there in ((Braid(1), Braid(1), True), (Braid(1), Braid(2, (1,)), True),
                                     (Braid(1), Braid(5, (4, 1, 3, 2)), True), (Braid(2), Braid(3, (2,)), True),
                                     (Braid(2), Braid(2), True), (Braid(4), Braid(4), True),
                                     (Braid(2, (1, 1)), Braid(4, (3, 1, 1, 2)), True),
                                     (Braid(1), Braid(2, (-1,)), False), (Braid(2), Braid(1), False),
                                     (Braid(2, (-1,)), Braid(3, (1, -2)), True),
                                     (Braid(2, (1, 1)), Braid(2, (-1, -1)), False)):
            with self.subTest(first=first, second=second):
                self.assertEqual(self.found(first, second) is not None, there)

    def test_no_search(self):
        """Braids whose closures have another sl or another number of components."""
        with mock.patch.object(transverse, 'find_steps', side_effect=AssertionError):
            self.assertIsNone(find_braid_moves(Braid(1), Braid(2, (-1,))))
            self.assertIsNone(find_braid_moves(Braid(2, (1, 1, 1)), Braid(3, (1, 1, 1, 1))))    # sl = 1 for both

    # The braid and the grid of a row of Ng's table (Ng, pp. 30 to 32) are the same transverse knot. The shortened
    # braids of the next five are not conjugate or have different numbers of strands.

    def assert_same_row(self, name, half, conjugate):
        braid = NG_KNOTS[name][half].shortened()
        pushoff = transverse_pushoff(diagram(NG_GRIDS[name][half])).shortened()
        if conjugate is None:
            self.assertNotEqual(braid.n_strands, pushoff.n_strands)
        else:
            self.assertEqual(braid_conjugacy(braid, pushoff).verdict, conjugate)
        self.assert_found(braid, pushoff)

    def test_m76_second(self):
        self.assert_same_row('m(7_6)', 1, 'not conjugate')

    def test_944_first(self):
        self.assert_same_row('9_44', 0, 'not conjugate')

    def test_m10145_first(self):
        self.assert_same_row('m(10_145)', 0, 'not conjugate')

    def test_m10145_second(self):
        """Needs the list of words in the order in which they came."""
        self.assert_same_row('m(10_145)', 1, None)

    def test_12n591_first(self):
        self.assert_same_row('12n_591', 0, 'not conjugate')

    def test_different_knots(self):
        """The two braids of a knot in Ng's table have different numbers (Ng, pp. 31 and 32)."""
        for name in ('9_48', '10_136', 'm(10_140)'):
            self.assertIsNone(self.found(*NG_KNOTS[name]), name)

    @pytest.mark.slow
    def test_all_different_knots(self):
        """The two braids of each of the ten rows, at the default limits."""
        self.assertEqual(len(NG_KNOTS), 10)
        for name, braids in NG_KNOTS.items():
            self.assertIsNone(self.found(*braids), name)

    def test_triples(self):
        """What the next tests are about, and which of the pairs are conjugate."""
        def not_conjugate(triples, e):
            return [triple for triple in triples if braid_conjugacy(
                flype_braid(*triple, e), flype_braid(*triple[::-1], e)).verdict != 'conjugate']

        others = [triple for triple in TRIPLES if triple not in DIFFERENT]
        self.assertEqual((len(TRIPLES), len(DIFFERENT), len(others)), (34, 14, 20))
        self.assertEqual((len(not_conjugate(TRIPLES, 1)), len(not_conjugate(DIFFERENT, -1))), (20, 14))
        self.assertEqual(not_conjugate(others, -1),
                         [(-4, 2, -3), (-4, 2, 3), (-3, 2, 2), (-3, 2, 4), (2, 2, 3), (3, 2, 4)])

    def test_positive_flypes(self):
        """They are transverse isotopies (BM, p. 4, the proof of Theorem 3)."""
        for u, v, w in TRIPLES:
            self.assert_found(flype_braid(u, v, w, 1), flype_braid(w, v, u, 1))

    def test_different_closed_3_braids(self):
        """The 14 pairs of BM, Theorem 3 (1), at the default limits."""
        for u, v, w in DIFFERENT:
            self.assertIsNone(self.found(flype_braid(u, v, w, -1), flype_braid(w, v, u, -1)), (u, v, w))

    def test_other_negative_flypes(self):
        """For the other triples the chains show that the two transverse knots are the same."""
        for u, v, w in TRIPLES:
            if (u, v, w) not in DIFFERENT:
                self.assert_found(flype_braid(u, v, w, -1), flype_braid(w, v, u, -1))

    def test_flype_of_minus_4_2_3(self):
        """Needs the list of words with a shortest one first."""
        self.assert_found(flype_braid(-4, 2, 3, -1), flype_braid(3, 2, -4, -1))

    def test_flype_of_minus_4_2_minus_3(self):
        """Needs the list of words with a shortest one first."""
        self.assert_found(flype_braid(-4, 2, -3, -1), flype_braid(-3, 2, -4, -1))

    def check_random(self, seed, n_pairs):
        """How many chains are found between random braids and what random steps make of them."""
        rng, n_found = random.Random(seed), 0
        for _ in range(n_pairs):
            n = rng.randrange(2, 6)
            braid = Braid(n, random_word(rng, n, 10))
            n_found += self.found(braid, changed(rng, n, braid.word, rng.randrange(1, 7))) is not None
        return n_found

    def test_random_steps(self):
        self.assertGreater(self.check_random(1, 40), 36)

    @pytest.mark.slow
    def test_more_random_steps(self):
        self.assertGreater(self.check_random(2, 300), 280)

    def test_against_the_numbers(self):
        """There is never a chain between knots with a different number, for random braids with the same sl."""
        rng, by_sl, seen = random.Random(4), {}, {True: 0, False: 0}
        for _ in range(60):
            braid = random_knot(rng, rng.choice((2, 3, 3, 4)), 8).shortened()
            by_sl.setdefault(braid.self_linking, {})[braid] = [augmentation_numbers(braid, p) for p in (2, 3)]
        for numbers in by_sl.values():
            for first, second in itertools.combinations(list(numbers)[:5], 2):
                there = self.found(first, second, max_steps=3000) is not None
                if there:
                    self.assertEqual(numbers[first], numbers[second], (first, second))
                seen[there] += numbers[first] == numbers[second] if there else numbers[first] != numbers[second]
        self.assertGreater(min(seen.values()), 10, seen)


class TestLimits(unittest.TestCase):
    def test_every_limit(self):
        """None or a right chain, and the same in both directions."""
        found = TestSearch.found
        for first, second in (BY_HAND, (flype_braid(2, 3, 4, 1), flype_braid(4, 3, 2, 1)),
                              (NG_KNOTS['m(10_145)'][0], transverse_pushoff(diagram(NG_GRIDS['m(10_145)'][0])))):
            there = [found(self, first, second, max_steps=n) is not None for n in (*range(1, 60), 100, 300, 1000, 5000)]
            self.assertEqual(set(there), {False, True})

    def test_steps_of_a_side(self):
        """All steps of a side, with those for its ultra summit sets, are as many as it may use."""
        class Counted(_Steps):
            total = 0

            def take(self):
                super().take()
                Counted.total += 1

        for limit in (1, 5, 40, 500, 5000):
            Counted.total = 0
            with mock.patch.object(braid_moves, '_Steps', Counted):
                side = braid_moves._Side(4, NG_KNOTS['m(7_2)'][0].word, limit)
                while not side.ended:
                    for _ in side.turn():
                        pass
            self.assertEqual((side.steps.used, Counted.total), (limit, limit))

    def test_many_strands(self):
        rng = random.Random(5)
        word = tuple(rng.choice((1, -1)) * rng.randrange(1, 14) for _ in range(30))
        with mock.patch.object(braid_moves, 'normal_form', side_effect=normal_form) as counted:
            self.assertIsNone(find_braid_moves(Braid(14, word), Braid(14, (*word, 1, 2, -3, -4)), 200))
        self.assertLess(counted.call_count, 402)

    def test_part_of_an_ultra_summit_set(self):
        """At its limit explore leaves whole circuits of the set in the dict that it was given."""
        start = ultra_summit_element(normal_form(4, NG_KNOTS['m(7_2)'][0].word), _Steps(1000)).braid
        whole, sizes = ultra_summit_set(start, 10 ** 6), set()
        for limit in (1, 10, 30, 60, 100, 200):
            found = {}
            try:
                self.assertIs(explore(start, None, _Steps(limit), found), found)
            except _LimitReachedError:
                self.assertLessEqual(set(found), whole)
                self.assertEqual(next(iter(found)), start)
                sizes.add(len(found))
        self.assertGreater(len(sizes), 1)
        self.assertEqual(set(explore(start, None, _Steps(10 ** 6), {})), whole)

    def test_small_class_limits(self):
        """Smaller limits for a class can hide chains, and every chain that is left is right."""
        n_found = {}
        for name in ('MAX_CLASS_STEPS', 'MAX_CLASS_WORDS'):
            for limit in (1, 20):
                with mock.patch.object(braid_moves, name, limit):
                    n_found[name, limit] = sum(TestSearch.found(
                        self, flype_braid(u, v, w, 1), flype_braid(w, v, u, 1), max_steps=2000) is not None
                        for u, v, w in TRIPLES[::4])
        self.assertGreater(min(n_found.values()), 0, n_found)

    def test_wrong_chain(self):
        """A wrong chain from the search is an error and not an answer."""
        first, second = BY_HAND
        for steps in ([], [Step('destabilization', 2, (1, 1, 1))]):
            with (mock.patch.object(transverse, 'find_steps', return_value=steps),
                  self.assertRaisesRegex(RuntimeError, 'find_braid_moves has a bug')):
                find_braid_moves(first, second)

    def test_hash_seeds(self):
        """The same chains with other values of PYTHONHASHSEED."""
        code = ("from legendrian_links.transverse import Braid, find_braid_moves\n"
                "for u, v, w in ((-4, 2, 3), (2, 3, 4), (-3, 4, 3)):\n"
                "    print(find_braid_moves(*(Braid(3, [*[a // abs(a)] * abs(a), *[2] * v, *[b // abs(b)] * abs(b), e])"
                " for e in (-2 if v == 2 else 2,) for a, b in ((u, w), (w, u)))))")
        processes = [subprocess.Popen([sys.executable, '-c', code], env={**os.environ, 'PYTHONHASHSEED': seed},
                                      stdout=subprocess.PIPE, text=True) for seed in ('1', '2')]
        outputs = [process.communicate()[0] for process in processes]
        self.assertEqual([process.returncode for process in processes], [0, 0])
        self.assertEqual(outputs[0], outputs[1])
        self.assertEqual([line.startswith('(BraidMove(') for line in outputs[0].splitlines()], [True] * 3)
        self.assertIn("'stabilization'", outputs[0])

    def test_refusals(self):
        braid = Braid(2, (1,))
        for arguments, error, message in ((((2, (1,)), braid), TypeError, 'Expected a Braid, not tuple'),
                                          ((braid, None), TypeError, 'Expected a Braid, not NoneType'),
                                          ((braid, braid, 0), ValueError, 'max_steps must be at least 1'),
                                          ((braid, braid, 1.5), TypeError, 'max_steps must be an integer')):
            with self.subTest(message=message), self.assertRaisesRegex(error, message):
                find_braid_moves(*arguments)


class TestFindStabilization(unittest.TestCase):
    """Steps to a braid B sigma_n^(-1) on n + 1 strands."""

    def check(self, n, word, steps, smaller):
        """The steps lead from the word to the smaller one with -m at its end, for its number m of strands."""
        m = (steps[-1].n_strands if steps else n) - 1
        self.assertTrue(check_braid_moves(Braid(n, word), Braid(m + 1, (*Braid(m, smaller).word, -m)), as_moves(steps)))

    def test_shown(self):
        for n, word, by, smaller in (
                (2, (-1,), None, ()),
                (3, (1, 1, 1, -2), None, (1, 1, 1)),    # the letter is the last one already
                (3, (-1, -2), None, (-1,)),    # both ends show one, and the last end comes first
                (4, (1, 1, -2, -3, 1), (1, 1, -2, -3), (1, 1, 1, -2)),
                (3, (-1, 2, 2, 2), (1, 2, 1, -2), (1, 1, 1)),    # only the first end
                (3, (2, 2, 2, -1), (1, 2, 1), (1, 1, 1)),    # there the half twist is enough
                (4, (2, 3, -1, 2, 3), (1, 2, 1, 3, 2, 1, 2, 1, -3), (2, 1, 2, 1))):
            with self.subTest(word=word):
                steps, found = shown_stabilization(n, word)
                self.assertEqual((found, [step.by for step in steps]), (smaller, [by] if by else []))
                self.check(n, word, steps, found)

    def test_not_shown(self):
        for n, word in ((1, ()), (2, ()), (2, (1,)), (2, (-1, -1)), (3, (1, 1, 2)), (3, (1, -2, 1, -2)),
                        (3, (-1, 2, 1, 2, -2)), (4, (2, 1, -2, 3, 2, -1, -3)), (4, (2, 2))):
            with self.subTest(n=n, word=word):
                self.assertIsNone(shown_stabilization(n, word))

    def test_random_words(self):
        """A letter -n put anywhere into a word on n strands, at both ends."""
        rng = random.Random(8)
        for _ in range(100):
            n = rng.randrange(2, 5)
            word = random_word(rng, n, 7)
            place = rng.randrange(len(word) + 1)
            longer = (*word[:place], -n, *word[place:])
            for given in (longer, turned(n + 1, longer)):
                steps, smaller = shown_stabilization(n + 1, given)
                self.assertLessEqual(len(steps), 1)
                self.check(n + 1, given, steps, smaller)
            self.assertEqual(shown_stabilization(n + 1, longer)[1], longer[place + 1:] + longer[:place])

    def test_search(self):
        word = (2, 1, -2, 3, 2, -1, -3)
        found = [find_stabilization(4, word, limit) for limit in (1, 5, 50, 500, 5000)]
        self.assertEqual([answer is None for answer in found[:2] + found[-1:]], [True, True, False])
        for answer in found:
            if answer is not None:
                self.check(4, word, *answer)
        self.assertEqual({step.kind for step in found[-1][0]}, {'conjugation', 'stabilization', 'destabilization'})
        # What a word shows needs no steps of the limit, and there may be nothing to find
        self.assertEqual(find_stabilization(2, (-1,), 1), ([], ()))
        for n, word in ((1, ()), (2, (1, 1, 1))):
            self.assertIsNone(find_stabilization(n, word, 1000))

    def test_steps_of_the_limit(self):
        for limit in (1, 5, 40, 500):
            sides = []

            class Kept(braid_moves._Side):
                def __init__(self, *given):
                    super().__init__(*given)
                    sides.append(self)

            with mock.patch.object(braid_moves, '_Side', Kept):
                self.assertIsNone(find_stabilization(4, NG_KNOTS['m(7_2)'][0].word, limit))
            self.assertEqual([side.steps.used for side in sides], [limit])


if __name__ == "__main__":
    unittest.main()
