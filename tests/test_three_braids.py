"""Closed 3-braids: their Xu symbols and flype forms (algebra/three_braids.py).

BM2 is Birman and Menasco, arXiv:0802.1072v2.
"""
import doctest
import itertools
import random
import unittest
from unittest import mock

from legendrian_links.algebra import three_braids
from legendrian_links.algebra.braid_conjugacy import _LimitReachedError, _Steps, normal_form
from legendrian_links.algebra.three_braids import FlypeForm, XuSymbol, flype_forms, is_non_degenerate, xu_symbol
from legendrian_links.transverse import Braid, braid_conjugacy
from test_braid_conjugacy import inverse, random_word, rewritten
from test_braid_moves import flype_braid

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


if __name__ == "__main__":
    unittest.main()
