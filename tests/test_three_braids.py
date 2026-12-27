"""Closed 3-braids: their Xu symbols and flype forms (algebra/three_braids.py), and compare_closed_3_braids of
transverse.py.

BM2 is Birman and Menasco, arXiv:0802.1072v2, BM is arXiv:math/0703669v3, and Ng is arXiv:1010.0451v2.
"""
import collections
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

from legendrian_links import transverse
from legendrian_links.algebra import three_braids
from legendrian_links.algebra.braid_conjugacy import _LimitReachedError, _Steps, normal_form
from legendrian_links.algebra.three_braids import FlypeForm, XuSymbol, flype_forms, is_non_degenerate, xu_symbol
from legendrian_links.grid_diagrams import GridDiagram
from legendrian_links.knot_diagrams import alexander_polynomial
from legendrian_links.transverse import (
    Braid,
    BraidConjugacy,
    ThreeBraidReason,
    augmentation_numbers,
    braid_conjugacy,
    check_braid_moves,
    compare_closed_3_braids,
    find_braid_moves,
    same_braid,
    transverse_pushoff,
)
from test_braid_conjugacy import inverse, random_word, rewritten
from test_braid_moves import DIFFERENT, TRIPLES, flype_braid

MANY = 10 ** 6    # steps that are enough here


def symbol(word):
    return xu_symbol(tuple(word), _Steps(MANY))


def forms(word):
    return flype_forms(tuple(word), _Steps(MANY))


def rotations(tail):
    return {tail[place:] + tail[:place] for place in range(len(tail))}


def conjugate(first, second):
    """Whether two words on 3 strands are conjugate, by braid_conjugacy."""
    return braid_conjugacy(Braid(3, first), Braid(3, second), MANY).verdict == 'conjugate'


def bands(power, *syllables):
    """The word of delta^power a_i^k ... for syllables (i, k), with a_i and delta as in BM2, (3)."""
    delta, a = (2, 1), {1: (1,), 2: (2,), 3: (-1, 2, 1)}
    word = delta * power if power >= 0 else inverse(delta) * -power
    for i, k in syllables:
        word += a[i] * k if k >= 0 else inverse(a[i]) * -k
    return word


def box(size):
    """All (u, v, w, e) with entries up to size in absolute value."""
    numbers = range(-size, size + 1)
    return [FlypeForm(*form) for form in itertools.product(numbers, numbers, numbers, (1, -1))]


class TestDocstrings(unittest.TestCase):
    def test_examples(self):
        result = doctest.testmod(three_braids)
        self.assertGreater(result.attempted, 0)
        self.assertEqual(result.failed, 0)


class TestSymbol(unittest.TestCase):
    def test_printed_symbols(self):
        """BM2, pp. 5 to 7."""
        first = bands(-3, (1, 4), (2, 1), (3, 3), (1, 2), (2, 1))
        second = bands(-1, (1, 1), (2, 3), (3, 1), (1, 2))
        self.assertTrue(conjugate(first, second))
        self.assertEqual((symbol(first), symbol(second)), (XuSymbol(-1, (1, 2, 1, 3)),) * 2)
        self.assertEqual(normal_form(3, bands(0, (1, -2), (2, -3), (1, 5), (2, 1))),
                         normal_form(3, bands(-4, (2, 2), (3, 1), (1, 5), (2, 1))))
        self.assertEqual(symbol(bands(0, (1, -5), (2, 1))), XuSymbol(-5, (1, 1, 1, 1, 2)))

    def test_by_hand(self):
        """Powers of delta and of sigma_1 and the empty word. sigma_1^(-1) is delta^(-1) a_2."""
        for word, expected in (((), (0, ())), (bands(4), (4, ())), (bands(-5), (-5, ())), ((1,), (0, (1,))),
                               ((2,) * 7, (0, (7,))), ((-1,), (-1, (1,))), ((-1, -1), (-2, (1, 1))),
                               ((1, 2), (1, ())), ((1, 2, 1), (1, (1,)))):
            with self.subTest(word=word):
                self.assertEqual(symbol(word), expected)

    def test_against_braid_conjugacy(self):
        """Equal symbols exactly for conjugate braids, for random words with the same exponent sum and for others."""
        rng, seen = random.Random(1), {True: 0, False: 0}
        words = [(), *(bands(k) for k in range(-3, 4)), *((k,) * n for k in (1, -1, -2) for n in range(1, 7)),
                 *(random_word(rng, 3, 8) for _ in range(60))]
        symbols = {word: symbol(word) for word in words}
        for first, second in itertools.combinations(symbols, 2):
            if Braid(3, first).writhe == Braid(3, second).writhe:
                same = conjugate(first, second)
                self.assertEqual(symbols[first] == symbols[second], same, (first, second))
                seen[same] += 1
        self.assertGreater(min(seen.values()), 20, seen)

    def test_conjugates(self):
        rng = random.Random(2)
        for _ in range(60):
            word, by = random_word(rng, 3, 14), random_word(rng, 3, 6)
            self.assertEqual(symbol(rewritten(rng, 3, (*inverse(by), *word, *by))), symbol(word), (word, by))

    def test_limit(self):
        """The right symbol or an error."""
        word, seen = flype_braid(-4, 3, 4, 1).word, set()
        for max_steps in range(1, 80):
            try:
                self.assertEqual(xu_symbol(word, _Steps(max_steps)), symbol(word))
                seen.add(True)
            except _LimitReachedError:
                seen.add(False)
        self.assertEqual(seen, {True, False})


# BM2, Table II (p. 7): the signs of u, v, w and e, and the symbol for p = |u|, q = |v| and r = |w|
PRINTED = (((1, 1, 1, 1), lambda p, q, r: (3, (p - 2, q - 1, r - 2))),
           ((-1, 1, 1, 1), lambda p, q, r: (1 - p, (q, r - 1, *[1] * p))),
           ((1, -1, 1, 1), lambda p, q, r: (2 - q, (p - 1, *[1] * (q - 1), r - 1))),
           ((1, 1, -1, 1), lambda p, q, r: (1 - r, (p - 1, q, *[1] * r))),
           ((1, 1, 1, -1), lambda p, q, r: (0, (p, q - 1, r))),
           ((-1, 1, 1, -1), lambda p, q, r: (-p, (q, r + 1, *[1] * (p - 2)))),
           ((1, -1, 1, -1), lambda p, q, r: (-q - 1, (r + 1, p + 1, *[1] * (q - 1)))),
           ((1, 1, -1, -1), lambda p, q, r: (-r, (p + 1, q, *[1] * (r - 2)))))


class TestFlypes(unittest.TestCase):
    def test_table_2(self):
        """The symbols of BM2, Table II, and that the row of the code gives the braid back."""
        n_checked = 0
        for (*signs, e), printed in PRINTED:
            for numbers in itertools.product(range(1, 7), repeat=3):
                form = FlypeForm(*(sign * k for sign, k in zip(signs, numbers, strict=True)), e)
                if not is_non_degenerate(*form):
                    continue
                n_checked += 1
                power, tail = printed(*numbers)
                found = symbol(form.word())
                self.assertEqual(found.power, power, form)
                self.assertIn(found.tail, rotations(tail), form)
                self.assertIn(form, three_braids._forms_in_the_table(found))
        self.assertEqual(n_checked, 738)

    def test_non_degenerate(self):
        """BM2, Lemma 1 (i). For u = w the two braids are the same, and exchanging u and w exchanges them."""
        for form in box(5):
            if form.u < form.w:
                self.assertEqual(not conjugate(form.word(), form.exchanged().word()), is_non_degenerate(*form), form)
            self.assertEqual(is_non_degenerate(*form), is_non_degenerate(*form.exchanged()), form)
            self.assertFalse(form.u == form.w and is_non_degenerate(*form), form)

    def test_positive_forms(self):
        """BM2, Lemma 1 (ii)."""
        seen = {True: 0, False: 0}
        for form in box(5):
            if form.e == -1 and is_non_degenerate(*form):
                positive = any(other.e == 1 for other in forms(form.word()))
                self.assertEqual(positive, form.u == 1 or form.w == 1 or form.v == 2, form)
                seen[positive] += 1
        self.assertGreater(min(seen.values()), 100, seen)

    def test_forms(self):
        """Each list has the form itself, its forms are conjugate, and so are the braids where their flypes lead."""
        small = [form for form in box(4) if is_non_degenerate(*form)]
        classes, n_positive = {}, 0
        for form in small:
            found = forms(form.word())
            self.assertIn(form, found)
            self.assertEqual(list(found), sorted(set(found)))
            self.assertTrue(all(is_non_degenerate(*other) for other in found))
            self.assertEqual(classes.setdefault(symbol(form.word()), found), found)
            n_positive += form.e == -1 and any(other.e == 1 for other in found)
        for first, *others in classes.values():
            for other in others:
                self.assertTrue(conjugate(first.word(), other.word()), (first, other))
                self.assertTrue(conjugate(first.exchanged().word(), other.exchanged().word()), (first, other))
        self.assertEqual((len(small), len(classes), n_positive), (260, 110, 62))
        self.assertEqual(sum(form.e == -1 for form in small), 130)

    def test_three_forms(self):
        """The three conjugate braids of BM2, p. 9."""
        three = [FlypeForm(-5, 3, -3, -1), FlypeForm(-3, -4, 2, -1), FlypeForm(2, -2, -5, -1)]
        for form in three:
            self.assertTrue(conjugate(form.word(), three[0].word()))
            self.assertEqual(list(forms(form.word())), three)

    def test_no_forms(self):
        for word in ((), (1, 2), (1, 1, 1, 2), (1, 1, 1, -2), bands(3), (1, -2, 1, -2)):
            self.assertEqual(forms(word), (), word)

    def test_wrong_form(self):
        """A form with another symbol is an error that names a bug."""
        wrong = FlypeForm(3, -2, 4, -1)
        with (mock.patch.object(three_braids, '_forms_in_the_table', return_value=[wrong]),
              self.assertRaisesRegex(RuntimeError, 'flype_forms has a bug')):
            forms(flype_braid(3, -2, 2, -1).word)


# ---- the decision ----

# BM2, Table III (p. 8): u, v, w and beta, which is sl, for the braids of (u, v, w) and (w, v, u) with e = -1
TABLE_III = ((3, -2, 2, -1), (5, -2, 2, 1), (3, -2, 4, 1), (3, -4, 2, -3), (-5, -2, 2, -9), (3, -2, -4, -7),
             (5, 3, 3, 7), (7, -2, 2, 3), (5, -2, 4, 3), (3, -2, 6, 3), (3, -6, 2, -5), (5, -4, 2, -1), (3, -4, 4, -1),
             (5, -3, 3, 1), (-7, -2, 2, -11), (-5, -3, 3, -9), (-3, -4, 4, -7), (-3, -3, 5, -5), (-3, -4, -4, -15),
             (-3, -5, 3, -9))
LEFT_AND_RIGHT = (-1, -1, 2, -1, 2, -1, 2, 2)    # the word in reverse order is not conjugate to it


def flype_pair(u, v, w, e):
    return flype_braid(u, v, w, e), flype_braid(w, v, u, e)


@functools.cache
def short_pairs():
    """The pairs of different conjugacy classes with the same exponent sum, for the words with at most 8 letters whose
    closures are knots, each with the reason of compare_closed_3_braids. Also the number of classes."""
    classes = {}
    for length in range(9):
        for word in itertools.product((1, -1, 2, -2), repeat=length):
            # Leave out words with neighbours k, -k around the cycle, which are conjugate to shorter ones, and those
            # that are not the smallest of their rotations
            if (all(word[i - 1] != -word[i] for i in range(length)) and Braid(3, word).n_components == 1
                    and word == min(word[i:] + word[:i] for i in range(length))):
                classes.setdefault(symbol(word), Braid(3, word))
    pairs = [(first, second) for first, second in itertools.combinations(classes.values(), 2)
             if first.writhe == second.writhe]
    return len(classes), {pair: compare_closed_3_braids(*pair).reason for pair in pairs}


def grid_of(braid):
    """A grid whose pushoff is a braid. Every letter is a column in which one strand passes over its neighbour to a new
    height, and at the end each strand goes back to its first height. transverse_pushoff reads the braid off again."""
    n = braid.n_strands
    first = [float(-i) for i in range(n)]    # the heights from the top at the left edge
    heights, columns = list(first), []
    for k in braid.word:
        i = abs(k) - 1
        strand, other = (i, i + 1) if k > 0 else (i + 1, i)    # vertical pieces pass over
        beyond = other + (1 if k > 0 else -1)
        end = ((heights[other] + heights[beyond]) / 2 if 0 <= beyond < n else heights[other] + (-1 if k > 0 else 1))
        columns.append((heights[strand], end))
        heights[strand], heights[other] = heights[other], end
    # Up above all heights, the top strand first, and down again, the bottom one first: no strand passes another one
    top = max(*heights, *first) + 1
    raised = [top + n - i for i in range(n)]
    columns += zip(heights, raised, strict=True)
    columns += [(raised[i], first[i]) for i in reversed(range(n))]
    rows = {height: row for row, height in enumerate(sorted({end for _, end in columns}), 1)}
    return GridDiagram.from_xo([rows[start] for start, _ in columns], [rows[end] for _, end in columns])


class TestDecision(unittest.TestCase):
    def decided(self, first, second):
        """The answer, after a check of what it carries and of the answer for the other order."""
        there, back = compare_closed_3_braids(first, second), compare_closed_3_braids(second, first)
        self.assertEqual((there.verdict, there.reason, there.symbols), (back.verdict, back.reason, back.symbols[::-1]))
        for start, end, answer in ((first, second, there), (second, first, back)):
            self.assertEqual((answer.first.n_strands, answer.second.n_strands), (3, 3))
            self.assertEqual(answer.verdict, 'same' if answer.reason in (
                ThreeBraidReason.CONJUGATE, ThreeBraidReason.POSITIVE_FLYPE) else 'different')
            self.assertEqual(answer.moves is not None, answer.verdict == 'same')
            if answer.moves is not None:
                self.assertTrue(check_braid_moves(start, end, answer.moves))
            self.assertEqual(answer.flype is not None, answer.reason in (
                ThreeBraidReason.POSITIVE_FLYPE, ThreeBraidReason.NEGATIVE_FLYPE))
            if answer.flype is not None:
                form, *ways = answer.flype.form, answer.flype.first_by, answer.flype.second_by
                self.assertEqual(form.e, 1 if answer.reason is ThreeBraidReason.POSITIVE_FLYPE else -1)
                for braid, by, (u, v, w, e) in zip((answer.first, answer.second), ways, (form, form.exchanged()),
                                                   strict=True):
                    word = (*inverse(by.word), *braid.word, *by.word)
                    self.assertTrue(same_braid(Braid(3, word), flype_braid(u, v, w, e)))
        if there.flype is not None:
            self.assertEqual(there.flype.form.exchanged(), back.flype.form)
        return there

    def assert_reason(self, first, second, name):
        self.assertEqual(self.decided(first, second).reason.name, name, (first, second))

    def test_table_3(self):
        """BM2, Table III (p. 8). The second braid is the transverse mirror of the first (Ng, p. 25)."""
        self.assertEqual(len(TABLE_III), 20)
        for u, v, w, beta in TABLE_III:
            first, second = flype_pair(u, v, w, -1)
            self.assertEqual((first.self_linking, second.self_linking), (beta, beta))
            self.assert_reason(first, second, 'NEGATIVE_FLYPE')
            self.assertTrue(conjugate(first.mirror().word, second.word))

    def test_triples(self):
        """The 14 pairs of BM, Theorem 3 (1), and the other flypes of test_braid_moves.py."""
        for triple in TRIPLES:
            for e in (1, -1):
                answer = self.decided(*flype_pair(*triple, e))
                if e == -1 and triple in DIFFERENT:
                    self.assertEqual(answer.reason, ThreeBraidReason.NEGATIVE_FLYPE, triple)
                else:
                    self.assertEqual(answer.verdict, 'same', (triple, e))

    def test_short_braids(self):
        """How the pairs split, and the chains and the Alexander polynomials for the pairs that a flype joins."""
        n_classes, pairs = short_pairs()
        self.assertEqual((n_classes, collections.Counter(reason.name for reason in pairs.values())),
                         (60, {'KNOT_TYPES': 193, 'POSITIVE_FLYPE': 7, 'NEGATIVE_FLYPE': 1}))
        for pair, reason in pairs.items():
            if reason is ThreeBraidReason.KNOT_TYPES:
                continue
            self.assert_reason(*pair, reason.name)
            self.assertEqual(find_braid_moves(*pair) is not None, reason is ThreeBraidReason.POSITIVE_FLYPE, pair)
            grids = [grid_of(braid) for braid in pair]
            for braid, grid in zip(pair, grids, strict=True):
                self.assertTrue(same_braid(transverse_pushoff(grid), braid))
            self.assertEqual(*map(alexander_polynomial, grids))
            if reason is ThreeBraidReason.NEGATIVE_FLYPE:
                self.assertEqual({symbol(braid.word) for braid in pair},
                                 {symbol(braid.word) for braid in flype_pair(3, -2, 2, -1)})

    def test_against_the_numbers(self):
        """No augmentation number over F_2 and F_3 differs, for transverse mirrors (Ng, Proposition 4.6 and p. 29) and
        for pairs that a positive flype joins."""
        pairs = [flype_pair(u, v, w, -1) for u, v, w, _ in TABLE_III]
        pairs += [pair for pair, reason in short_pairs()[1].items() if reason is ThreeBraidReason.POSITIVE_FLYPE]
        self.assertEqual(len(pairs), 27)
        for first, second in pairs:
            for p in (2, 3):
                self.assertEqual(augmentation_numbers(first, p), augmentation_numbers(second, p), (first, second))

    def check_no_chain(self, part):
        """That the search finds no chain for every fourth pair with different knot types."""
        pairs = [pair for pair, reason in short_pairs()[1].items() if reason is ThreeBraidReason.KNOT_TYPES]
        for pair in pairs[part::4]:
            self.assertIsNone(find_braid_moves(*pair), pair)

    @pytest.mark.slow
    def test_no_chain_between_knot_types_1(self):
        self.check_no_chain(0)

    @pytest.mark.slow
    def test_no_chain_between_knot_types_2(self):
        self.check_no_chain(1)

    @pytest.mark.slow
    def test_no_chain_between_knot_types_3(self):
        self.check_no_chain(2)

    @pytest.mark.slow
    def test_no_chain_between_knot_types_4(self):
        self.check_no_chain(3)

    def test_fewer_strands(self):
        for first, second, name in ((Braid(1), Braid(2, (1,)), 'CONJUGATE'), (Braid(1), Braid(3, (1, 2)), 'CONJUGATE'),
                                    (Braid(2, (1, 1, 1)), Braid(3, (1, 2, 2, 2, -1, 2)), 'CONJUGATE'),
                                    (Braid(2, (-1,)), Braid(3, (-1, 2)), 'CONJUGATE'),
                                    (Braid(2, (-1,)), Braid(3, (1, -2)), 'CONJUGATE'),
                                    (Braid(1), Braid(3, (1, 1, 1, -2)), 'KNOT_TYPES'),
                                    (Braid(2, (-1, -1, -1)), Braid(3, (-1, -2)), 'KNOT_TYPES')):
            with self.subTest(first=first, second=second):
                self.assert_reason(first, second, name)
        for braid in (Braid(1), Braid(2, (-1,)), Braid(3, (1, 2))):
            self.assertEqual(self.decided(braid, braid).moves, ())

    def test_stabilizations(self):
        """The braids on 3 strands of the answer are positive stabilizations."""
        answer = compare_closed_3_braids(Braid(1), Braid(2, (1,)))
        self.assertEqual((answer.first, answer.second), (Braid(3, (1, 2)),) * 2)
        self.assertEqual([(move.kind, move.braid.n_strands) for move in answer.moves],
                         [('stabilization', 2), ('stabilization', 3), ('destabilization', 2)])

    def test_oriented_knot_types(self):
        """A knot that is not invertible, by BM2, Theorem 2: its reverse is the closure of the word in reverse order."""
        braid = Braid(3, LEFT_AND_RIGHT)
        self.assertEqual((forms(braid.word), conjugate(braid.word, braid.mirror().word)), ((), False))
        self.assert_reason(braid, braid.mirror(), 'KNOT_TYPES')

    def test_random_flypes(self):
        """Braids that random conjugations and relations make of the two braids of a flype."""
        rng, reasons = random.Random(3), collections.Counter()
        while reasons.total() < 40:
            u, v, w = (rng.randrange(-7, 8) for _ in range(3))
            pair = flype_pair(u, v, w, rng.choice((1, -1)))
            if pair[0].n_components > 1:
                continue
            braids = []
            for braid in pair:
                by = random_word(rng, 3, 5)
                braids.append(Braid(3, rewritten(rng, 3, (*inverse(by), *braid.word, *by))))
            reasons[self.decided(*braids).reason.name] += 1
        self.assertEqual(set(reasons), {'CONJUGATE', 'POSITIVE_FLYPE', 'NEGATIVE_FLYPE'}, reasons)


class TestDecisionLimits(unittest.TestCase):
    def test_every_limit(self):
        """'undecided' or the right answer, and the same in both orders."""
        for pair in (flype_pair(3, -2, 2, -1), flype_pair(3, 3, 5, 1), flype_pair(-3, -4, 4, -1),
                     (Braid(3, LEFT_AND_RIGHT), Braid(3, LEFT_AND_RIGHT[::-1])),
                     (Braid(1), Braid(3, (1, 1, 2, -1)))):
            right, seen = compare_closed_3_braids(*pair), set()
            for max_steps in (*range(1, 50), 70, 100, 150, 200, 400, 1000):
                there = compare_closed_3_braids(*pair, max_steps)
                back = compare_closed_3_braids(*pair[::-1], max_steps)
                self.assertEqual((there.verdict, there.reason), (back.verdict, back.reason), max_steps)
                if there.reason is ThreeBraidReason.LIMIT:
                    self.assertEqual((there.verdict, there.flype, there.moves), ('undecided', None, None))
                    self.assertIn(there.symbols, (None, right.symbols))
                else:
                    self.assertEqual(there, right)
                seen.add(there.reason)
            self.assertEqual(seen, {ThreeBraidReason.LIMIT, right.reason})

    def test_hash_seeds(self):
        """The same answers with other values of PYTHONHASHSEED."""
        code = ("from legendrian_links.transverse import Braid, compare_closed_3_braids\n"
                f"for pair in {[flype_pair(3, -2, 2, -1), flype_pair(3, 3, 5, 1), flype_pair(-3, 2, 4, -1)]!r}:\n"
                "    print(compare_closed_3_braids(*pair))")
        processes = [subprocess.Popen([sys.executable, '-c', code], env={**os.environ, 'PYTHONHASHSEED': seed},
                                      stdout=subprocess.PIPE, text=True) for seed in ('1', '2')]
        outputs = [process.communicate()[0] for process in processes]
        self.assertEqual([process.returncode for process in processes], [0, 0])
        self.assertEqual(outputs[0], outputs[1])
        self.assertEqual(outputs[0].count('ClosedThreeBraids('), 3)

    def test_refusals(self):
        knot = Braid(1)
        for arguments, error, message in (
                ((knot, Braid(4, (1, 2, 3))), ValueError, 'at most 3 strands are supported, and this one has 4'),
                ((Braid(3, (1,)), knot), ValueError, '2 components'),
                ((knot, Braid(2, (-1,))), ValueError, 'self-linking numbers -1 and -3 differ'),
                (((1, ()), knot), TypeError, 'Expected a Braid, not tuple'),
                ((knot, knot, 0), ValueError, 'max_steps must be at least 1'),
                ((knot, knot, 1.5), TypeError, 'max_steps must be an integer')):
            with self.subTest(message=message), self.assertRaisesRegex(error, message):
                compare_closed_3_braids(*arguments)

    def assert_bug(self, pair, message, **patches):
        with (mock.patch.multiple(transverse, **patches),
              self.assertRaisesRegex(RuntimeError, 'compare_closed_3_braids has a bug.*' + message)):
            compare_closed_3_braids(*pair)

    def test_contradictions(self):
        """They are errors that name a bug, and never answers."""
        pair = first, second = flype_pair(3, -2, 2, -1)
        # Equal symbols for braids that are not conjugate, and different ones for conjugate braids
        self.assert_bug(pair, 'have the symbols', xu_symbol=lambda word, steps: XuSymbol(0, (1,)))
        unknots = Braid(3, (1, 2)), Braid(3, (1, 1, 2, -1))
        self.assertEqual(compare_closed_3_braids(*unknots).reason, ThreeBraidReason.CONJUGATE)
        for braid in unknots:
            self.assert_bug(unknots, 'have the symbols', xu_symbol=lambda word, steps: (
                XuSymbol(0, (1,)) if word == braid.word else xu_symbol(word, steps)))
        # A form that is missing on one side, one too many, or none
        for braid in pair:
            for wrong in (forms(braid.word)[1:], (*forms(braid.word), FlypeForm(9, 9, 5, -1)), ()):
                changed = {braid.word: wrong}
                self.assert_bug(pair, 'do not correspond', flype_forms=lambda word, steps: (
                    changed[word] if word in changed else flype_forms(word, steps)))
        # A positive flype that leads elsewhere, and forms whose class admits a positive flype by BM2, Lemma 1 (ii)
        for form in (FlypeForm(9, 9, 5, 1), FlypeForm(1, 5, 4, -1), FlypeForm(5, 2, 4, -1), FlypeForm(4, 5, 1, -1)):
            lists = {braid.word: (*forms(braid.word), more)
                     for braid, more in ((first, form), (second, form.exchanged()))}
            self.assert_bug(pair, 'admits a positive flype', flype_forms=lambda word, steps: lists[word])
        # Braids that are not conjugate to those of the flype
        def only_the_pair(*braids):
            return BraidConjugacy('not conjugate', *braids[:2])

        self.assert_bug(pair, 'but are not conjugate to them', braid_conjugacy=only_the_pair)

    def test_wrong_chain(self):
        for pair in (flype_pair(3, 3, 5, 1), (Braid(1), Braid(2, (1,)))):
            self.assert_bug(pair, 'do not lead from', check_braid_moves=lambda first, second, moves: False)


if __name__ == "__main__":
    unittest.main()
