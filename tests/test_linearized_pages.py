"""The pages of save_linearized_homology (linearized_pages.py): the complexes, steps and polynomials of examples, what
the check before a page is written refuses, a second method on random plats, the sentences and the data of the page, and
its script. Cancelling in a complex alone is checked in test_cancelling.py.

Over F_2 an augmentation is written as the set of the chords with the value 1."""
import doctest
import functools
import itertools
import json
import logging
import random
import subprocess
import tempfile
import unittest
from collections import Counter
from concurrent.futures import ThreadPoolExecutor
from dataclasses import replace
from pathlib import Path
from unittest import mock

import numpy as np
import pytest
import sympy

import legendrian_links as ll
from legendrian_links import aug_sweep, linearized_pages
from legendrian_links.algebra.cancelling import cancel_one, cancel_pairs
from legendrian_links.data import LINKS
from legendrian_links.linearized_pages import (
    MAX_AUGMENTATIONS,
    PER_POLYNOMIAL,
    Term,
    augmentation_text,
    check_page,
    linearized_homology_page,
    save_linearized_homology,
    term_text,
)
from legendrian_links.utils import SweepLimitError
from test_page_scripts import NODE, PageReader

logging.disable(logging.INFO)


def plat(n_strands, front_crossings, **kwargs):
    return ll.PlatDiagram(n_strands=n_strands, front_crossings=list(front_crossings), lazy_disks=True, **kwargs)


def named(name):
    return plat(LINKS[name]['n_strands'], LINKS[name]['front_crossings'])


TREFOIL = plat(4, [1, 1, 1])
HOPF = plat(4, [1, 1])
SEVEN = plat(4, [1, 1, 1, 1, 2, 2, 1])
SEVEN_VALUES = {2: 2, 3: 1, 4: -1, 7: 1}
M8_21 = named('m8_21')
M10_132_V = named('m10_132_v')
# q + 2, 2q + 4 + 1/q and so on, as (degree, dimension)
Q_2 = ((1, 1), (0, 2))
Q2_4 = ((1, 2), (0, 4), (-1, 1))
# One for each kind of page: the plat, p, and what else is given
PAGES = (
    (TREFOIL, 2, {}), (TREFOIL, 3, {}), (SEVEN, 5, {'augmentation': SEVEN_VALUES}), (M8_21, 2, {'per_polynomial': 1}),
    (M8_21, 3, {'per_polynomial': 3}), (named('m5_2_1'), 2, {}), (HOPF, 2, {}), (HOPF, 2, {'maslov_shifts': [1, 0]}),
    (HOPF, 3, {'maslov_shifts': [2, 0]}), (named('polyfillable'), 3, {'per_polynomial': 2}), (M10_132_V, 2, {}),
    (plat(2, []), 2, {}), (plat(6, [1, 3, 1, 3, 1, 3]), 7, {'augmentation': {1: 1, 2: -1}, 'maslov_shifts': None}),
)


def found_for(pd, p, augmentation=None, maslov_shifts=None, per_polynomial=PER_POLYNOMIAL,
              max_augmentations=MAX_AUGMENTATIONS):
    """What a page shows, checked."""
    found = linearized_pages._find(linearized_pages._copy_in_r3(pd), p, augmentation, maslov_shifts, per_polynomial,
                                   max_augmentations)
    check_page(found.dga, found.groups, found.number, per_polynomial)
    return found


def numbers(found):
    """[(polynomial, number of augmentations), ...]"""
    return [(group.polynomial, len(group.members)) for group in found.groups]


def values_of(found):
    """The augmentations of each group, by their values that are not 0."""
    return [[{x: value for x, value in enumerate(values, 1) if value} for values in group.members]
            for group in found.groups]


def sets_of(found):
    return [[set(values) for values in group] for group in values_of(found)]


def one(pd, p, augmentation, **given):
    """The complex of one augmentation."""
    group, = found_for(pd, p, augmentation, **given).groups
    return group.shown[0]


def steps_of(linearized):
    """[(pair, {changed arrow: (before, after)}), ...]"""
    return [(step.pair, {change[:2]: change[2:] for change in step.changes}) for step in linearized.cancelling.steps]


def cycles_of(linearized):
    return dict(zip(linearized.cancelling.left, map(dict, linearized.cancelling.cycles), strict=True))


def itself(*chords):
    return {z: {z: 1} for z in chords}


class TestExamples(unittest.TestCase):

    def test_trefoil(self):
        """The five augmentations and the polynomial: Melvin and Shrestha, arXiv:math/0411206v3, pp. 1228 and 1229. The
        arrows for one chord with the value 1: Etnyre and Ng, arXiv:1811.10966v5, Example 4.6."""
        found = found_for(TREFOIL, 2)
        self.assertEqual(numbers(found), [(Q_2, 5)])
        self.assertEqual(sets_of(found), [[{3}, {2, 3}, {1}, {1, 2}, {1, 2, 3}]])
        for x in (1, 3):
            shown = one(TREFOIL, 2, {x: 1})
            self.assertEqual(shown.arrows, dict.fromkeys([(4, 1), (4, 3), (5, 1), (5, 3)], 1))
            self.assertEqual(steps_of(shown), [((4, 1), {(5, 3): (1, 0)})])
            self.assertEqual(cycles_of(shown), {**itself(2, 3), 5: {4: 1, 5: 1}})
        shown = one(TREFOIL, 2, {2: 1, 3: 1})
        self.assertEqual(shown.arrows, dict.fromkeys([(4, 3), (5, 3)], 1))
        self.assertEqual((steps_of(shown), shown.cancelling.left), ([((4, 3), {})], (1, 2, 5)))
        self.assertEqual(numbers(found_for(TREFOIL, 3)), [(Q_2, 10)])

    def test_by_hand(self):
        found = found_for(SEVEN, 5, SEVEN_VALUES)
        self.assertEqual(numbers(found), [(Q_2, 1)])
        _, words = found.dga.indexed_differential_words()

        def differential(x):
            constant = found.dga.differential_constants()[x - 1] % 5
            return constant, {''.join(str(w + 1) for w in word): (c + 1) % 5 - 1 for c, word in words[x - 1]}

        self.assertEqual(list(found.dga.gradings.values()), [0, 0, 0, 0, 1, -1, 0, 1, 1])
        self.assertEqual(differential(5), (1, {'21': 1, '41': 1, '43': 1, '4321': 1}))
        self.assertEqual(differential(7), (0, {'16': -1, '36': -1, '3216': -1}))
        self.assertEqual(differential(8), (1, dict.fromkeys(
            ['1', '3', '7', '123', '127', '147', '156', '347', '356', '12347', '12356'], -1)))
        self.assertEqual(differential(9), (1, {'1': -1, '3': -1, '321': -1}))
        self.assertEqual([differential(x) for x in (1, 2, 3, 4, 6)], [(0, {})] * 5)
        shown = found.groups[0].shown[0]
        self.assertEqual(shown.arrows, {(5, 1): -1, (5, 3): -1, (5, 4): 1, (7, 6): -1, (8, 1): -2, (8, 4): -1,
                                        (9, 1): 2, (9, 3): -1})
        # Two terms that add up to 0, so there is no arrow 8 -> 3
        self.assertEqual(shown.terms[8, 3], (Term(-1, (3,), 0, 1), Term(-1, (3, 4, 7), 0, -1)))
        self.assertEqual([(term.word, term.coefficient * term.factor) for term in shown.terms[8, 1]],
                         [((1,), -1), ((1, 2, 3), -2), ((1, 2, 7), -2), ((1, 4, 7), 1), ((1, 2, 3, 4, 7), 2)])
        self.assertEqual(steps_of(shown), [
            ((5, 1), {(8, 3): (0, 2), (8, 4): (-1, 2), (9, 3): (-1, 2), (9, 4): (0, 2)}),
            ((8, 3), {(9, 4): (2, 0)}), ((7, 6), {})])
        self.assertEqual([step.unit for step in shown.cancelling.steps], [-1, 2, -1])
        self.assertEqual(cycles_of(shown), {**itself(2, 4), 9: {9: 1, 8: -1, 5: -1}})

    def test_m5_2(self):
        """The augmentation and the polynomial: Etnyre and Ng, arXiv:1811.10966v5, Example 4.3."""
        found = found_for(named('m5_2_1'), 2)
        self.assertEqual((numbers(found), sets_of(found)), ([(((2, 1), (1, 1), (-2, 1)), 1)], [[{1, 2}]]))
        shown = found.groups[0].shown[0]
        self.assertEqual(shown.arrows, dict.fromkeys(
            [(3, 1), (3, 2), (4, 1), (4, 2), (5, 3), (5, 4), (8, 1), (9, 1)], 1))
        self.assertEqual(steps_of(shown), [((5, 3), {}), ((4, 1), {(8, 2): (0, 1), (9, 2): (0, 1)}), ((8, 2), {})])
        self.assertEqual(cycles_of(shown), {**itself(6, 7), 9: {8: 1, 9: 1}})

    def test_m8_21(self):
        """The numbers 12 and 4 and the two polynomials: Melvin and Shrestha, arXiv:math/0411206v3, p. 1230, as reduced
        polynomials 1 and t + 2, with P(t) = t + p(t) + p(1/t) (p. 1223)."""
        found = found_for(M8_21, 2, per_polynomial=1)
        self.assertEqual(numbers(found), [(Q_2, 12), (Q2_4, 4)])
        self.assertEqual([sets[0] for sets in sets_of(found)], [{3, 4, 7}, {1, 2, 3, 4}])
        shown = found.groups[0].shown[0]
        self.assertEqual(steps_of(shown), [
            ((5, 3), {(10, 4): (0, 1), (11, 4): (0, 1)}), ((9, 1), {(10, 7): (1, 0)}), ((10, 4), {}), ((8, 6), {})])
        self.assertEqual(cycles_of(shown), {**itself(2, 7), 11: {9: 1, 10: 1, 11: 1}})
        self.assertEqual(numbers(found_for(M8_21, 3)), [(Q_2, 42), (Q2_4, 9)])

    def test_polyfillable_link(self):
        polynomials = [((1, 3), (0, 4), (-1, 1)), ((1, 1), (0, 1)), ((1, 2), (0, 3), (-1, 1)), ((1, 2), (0, 2))]
        for p, counts in ((2, (2, 2, 2, 6)), (3, (3, 6, 6, 21))):
            self.assertEqual(numbers(found_for(named('polyfillable'), p)), list(zip(polynomials, counts, strict=True)))

    def test_many_augmentations(self):
        found = found_for(named('K13n3158'), 3)
        self.assertEqual(numbers(found), [(((1, 1),), 2187), (((1, 2), (0, 2), (-1, 1)), 7290)])
        self.assertEqual((found.number, [len(group.shown) for group in found.groups]), (9477, [10, 10]))

    def test_thirteen_crossings(self):
        found = found_for(plat(4, [1] * 13), 2, per_polynomial=3)
        self.assertEqual(numbers(found), [(((1, 1), (0, 12)), 5461)])
        self.assertEqual(sets_of(found)[0][:3], [{13}, {12, 13}, {11}])

    def test_over_the_limit(self):
        """The number is found before anything is listed. A given augmentation needs no number and no list."""
        seventeen = plat(4, [1] * 17)
        with (mock.patch.object(linearized_pages, '_all_augmentations', side_effect=AssertionError),
              mock.patch.object(linearized_pages, '_dga', side_effect=AssertionError)):
            with self.assertRaisesRegex(ValueError, r'There are 87,381 Z-graded augmentations over F_2, more than '
                                        r'max_augmentations = 10,000\. One can give an augmentation or a larger max'):
                found_for(seventeen, 2)
            with self.assertRaisesRegex(SweepLimitError, 'There are 5 Z-graded augmentations') as caught:
                found_for(TREFOIL, 2, max_augmentations=4)
            self.assertEqual((caught.exception.limit, caught.exception.crossing), ('max_augmentations', None))
        self.assertEqual(found_for(TREFOIL, 2, max_augmentations=5).number, 5)
        with (mock.patch.object(aug_sweep, 'plat_count', side_effect=AssertionError),
              mock.patch.object(linearized_pages, '_all_augmentations', side_effect=AssertionError)):
            shown = one(seventeen, 2, {1: 1}, max_augmentations=1)
        self.assertEqual(len(shown.arrows), 18)
        (pair, changes), = steps_of(shown)
        self.assertEqual((pair, len(changes), set(changes.values())), ((18, 1), 8, {(1, 0)}))
        self.assertEqual(Counter(0 if z < 18 else 1 for z in shown.cancelling.left), {0: 16, 1: 1})

    def test_too_large_to_count(self):
        """The message does not name the limits of the sweep, which this function does not have."""
        error = SweepLimitError("over it, give a larger max_matrices", 'max_matrices', 7)
        with (mock.patch.object(aug_sweep, 'plat_count', side_effect=error),
              self.assertRaisesRegex(SweepLimitError, 'too large to count its augmentations. One can give an'
                                     ) as caught):
            found_for(TREFOIL, 2)
        self.assertEqual((caught.exception.limit, caught.exception.crossing), ('max_matrices', 7))
        self.assertNotIn('max_matrices', str(caught.exception))
        self.assertTrue(caught.exception.__suppress_context__)

    def test_differential_too_large(self):
        with (mock.patch.object(ll.PlatDiagram, 'set_lch', side_effect=SweepLimitError("give max_terms", 'max_terms')),
              self.assertRaisesRegex(SweepLimitError, 'its differential has too many terms') as caught):
            found_for(TREFOIL, 2, {1: 1})
        self.assertEqual(caught.exception.limit, 'max_terms')

    def test_hopf_link(self):
        for p, shifts, degrees, groups, listed in (
                (2, None, [-1, 1, 1, 1], [(((1, 3), (-1, 1)), 1)], [[{}]]),
                (2, [1, 0], [0, 0, 1, 1], [(((1, 2), (0, 2)), 1), (((1, 1), (0, 1)), 2)], [[{}], [{2: 1}, {1: 1}]]),
                (3, [2, 0], [1, -1, 1, 1], [(((1, 3), (-1, 1)), 1)], [[{}]])):
            found = found_for(HOPF, p, maslov_shifts=shifts)
            self.assertEqual(list(found.dga.gradings.values()), degrees)
            self.assertEqual((numbers(found), values_of(found)), (groups, listed))
        self.assertEqual(found_for(HOPF, 2).groups[0].shown[0].arrows, {})
        for shifts in ([1, 0], [0]):
            for augmentation in (None, {}):
                with self.assertRaisesRegex(ValueError, 'must be even|one entry per component'):
                    found_for(HOPF, 3, augmentation, maslov_shifts=shifts)

    def test_unknot_and_no_augmentation(self):
        self.assertEqual(numbers(found_for(plat(2, []), 2)), [(((1, 1),), 1)])
        self.assertEqual(found_for(M10_132_V, 2)[1:], ([], 0))


class TestCheck(unittest.TestCase):
    """What check_page refuses."""

    def assertRefused(self, found, groups, message, per_polynomial=PER_POLYNOMIAL, number=None):
        with self.assertRaisesRegex(RuntimeError, message):
            check_page(found.dga, groups, found.number if number is None else number, per_polynomial)

    def refuse(self, message, **changed):
        """The example by hand with something else in its complex."""
        found = found_for(SEVEN, 5, SEVEN_VALUES)
        group, = found.groups
        shown, = group.shown
        if 'cancelling' not in changed:
            changed = {'cancelling': replace(shown.cancelling, **changed)} if {'steps', 'left', 'cycles'} & set(
                changed) else changed
        self.assertRefused(found, [replace(group, shown=(replace(shown, **changed),))], message)

    def test_wrong_formulas(self):
        """+ for - in a step, u for its inverse, and arrows that are not updated, each in the code of the steps."""
        shown = one(SEVEN, 5, SEVEN_VALUES)
        degrees = dict(enumerate([0, 0, 0, 0, 1, -1, 0, 1, 1], 1))

        def wrong_step(arrows, pair, p, formula):
            a, b = pair
            step, _ = cancel_one(arrows, pair, p)
            after = {arrow: c for arrow, c in arrows.items() if not set(arrow) & set(pair)}
            changes = []
            for change in step.changes:
                z, w, before, _ = change
                new = formula(before, arrows[z, b], step.unit, arrows[a, w])
                new = (new + 2) % p - 2
                changes.append(change._replace(after=new))
                after.pop((z, w), None)
                if new:
                    after[z, w] = new
            return step._replace(changes=tuple(change for change in changes if change.before != change.after)), after

        for formula in (lambda d, zb, u, aw: d + zb * pow(u, -1, 5) * aw, lambda d, zb, u, aw: d - zb * u * aw,
                        lambda d, zb, u, aw: d):
            with mock.patch('legendrian_links.algebra.cancelling.cancel_one', functools.partial(
                    wrong_step, formula=formula)):
                wrong = cancel_pairs(degrees, shown.arrows, 5)
            self.assertNotEqual(wrong, shown.cancelling)
            self.refuse('gives a wrong complex|wrong change', cancelling=wrong)

    def test_wrong_steps(self):
        first, second, third = one(SEVEN, 5, SEVEN_VALUES).cancelling.steps
        for k in range(4):
            left_out = first.changes[:k] + first.changes[k + 1:]
            self.refuse('gives a wrong complex', steps=(first._replace(changes=left_out), second, third))
        more = (*first.changes, first.changes[0]._replace(source=8, target=2, after=1))
        self.refuse('gives a wrong complex', steps=(first._replace(changes=more), second, third))
        for change in (first.changes[0]._replace(before=1), first.changes[0]._replace(after=-3),
                       first.changes[0]._replace(target=1), first.changes[0]._replace(after=0)):
            self.refuse('a wrong change of the arrow', steps=(
                first._replace(changes=(change, *first.changes[1:])), second, third))
        self.refuse('changes an arrow twice', steps=(first._replace(changes=first.changes * 2), second, third))
        self.refuse('step 1 .* a wrong coefficient', steps=(first._replace(unit=1), second, third))
        self.refuse('step 1 .* the first arrow', steps=(first._replace(pair=(5, 3)), second, third))
        self.refuse('step 1 .* the first arrow', steps=(second, first, third))
        self.refuse('step 2 .* the first arrow', steps=(first, third, second))
        self.refuse('still has an arrow', steps=(first, second))
        self.refuse('step 4 .* the first arrow', steps=(first, second, third, third))

    def test_wrong_end(self):
        shown = one(SEVEN, 5, SEVEN_VALUES)
        cycles = shown.cancelling.cycles
        self.refuse('wrong chords at the end', left=(2, 3, 9))
        self.refuse('wrong number of cycles', cycles=cycles[:2])
        for wrong in (((9, 1),), ((5, 1), (8, -1), (9, 1)), ((5, -1), (8, -1), (9, 1), (4, 1)), ()):
            self.refuse('a wrong cycle for chord 9', cycles=(*cycles[:2], wrong))
        found = found_for(SEVEN, 5, SEVEN_VALUES)
        self.assertRefused(found, [replace(found.groups[0], polynomial=((1, 1), (0, 1)))], 'a wrong polynomial')

    def test_cycles_on_their_own(self):
        """_check_end finds a wrong cycle without the steps too."""
        found = found_for(SEVEN, 5, SEVEN_VALUES)
        group, = found.groups
        shown, = group.shown
        cycles = shown.cancelling.cycles
        for wrong, message in (((*cycles[:2], ((9, 1),)), 'the cycle for chord 9 is none'),
                               ((cycles[1], cycles[1], cycles[2]), 'linearly dependent'),
                               ((cycles[0], ((1, 2), (3, 2), (4, -2)), cycles[2]), 'linearly dependent'),
                               ((cycles[0], ((4, 1), (9, 1)), cycles[2]), 'a wrong cycle for chord 4'),
                               ((cycles[0], ((4, 4),), cycles[2]), 'a wrong cycle for chord 4')):
            changed = replace(shown, cancelling=replace(shown.cancelling, cycles=wrong))
            with self.assertRaisesRegex(RuntimeError, message):
                linearized_pages._check_end(found.dga, changed, group.polynomial, 'this one')

    def test_wrong_first_complex(self):
        shown = one(SEVEN, 5, SEVEN_VALUES)
        self.refuse('not the linearized differential', arrows={**shown.arrows, (8, 3): 1})
        self.refuse('not the linearized differential', arrows={**shown.arrows, (8, 1): 2})
        self.refuse('is not balanced', arrows={**shown.arrows, (8, 1): 3})
        self.refuse('the terms .* do not give', terms={**shown.terms, (8, 1): shown.terms[8, 1][1:]})
        found = found_for(TREFOIL, 2)
        self.assertRefused(found, [replace(found.groups[0], members=((0, 0, 0, 0, 0), *found.groups[0].members[1:]))],
                           'values that are no augmentation')

    def test_wrong_lists(self):
        found = found_for(M8_21, 2, per_polynomial=10)
        first, second = found.groups

        def shorter(group, k):
            members = group.members[:k] + group.members[k + 1:]
            return replace(group, members=members, shown=tuple(
                linearized_pages._linearized(found.dga, values) for values in members[:10]))

        self.assertRefused(found, [first], 'has 12 augmentations, and there are 16')
        self.assertRefused(found, [second], 'has 4 augmentations, and there are 16')
        self.assertRefused(found, [second, first], 'polynomials are not in their order')
        for k in range(12):
            self.assertRefused(found, [shorter(first, k), second], 'has 15 augmentations, and there are 16')
        twice = replace(first, members=(first.members[0], *first.members))
        self.assertRefused(found, [twice, second], 'has 17 augmentations')
        instead = replace(first, members=(first.members[0], first.members[0], *first.members[2:]))
        self.assertRefused(found, [instead, second], 'is there twice')
        for number in (15, 17, 0):
            self.assertRefused(found, found.groups, 'has 16 augmentations', number=number)
        swapped = replace(first, members=(*first.members[:10], first.members[11], first.members[10]))
        self.assertRefused(found, [swapped, second], 'are not in their order')
        for shown in (first.shown[:9], first.shown[1:], ()):
            self.assertRefused(found, [replace(first, shown=shown), second], 'does not show the first augmentations')
        self.assertRefused(found, found.groups, 'does not show the first augmentations', per_polynomial=11)
        # An augmentation in the wrong group, which the page does not show
        for k in range(4):
            moved = [replace(first, members=(*first.members, second.members[k])), shorter(second, k)]
            self.assertRefused(found, moved, 'is counted for a wrong polynomial')

    def test_polynomials_from_ranks(self):
        """The second computation of all polynomials notices each group that has another polynomial, and it works for a
        prime whose square does not fit into 64 bits."""
        for pd, p in ((M8_21, 3), (named('m5_2_1'), 2), (named('polyfillable'), 3), (SEVEN, 3)):
            found = found_for(pd, p, per_polynomial=1)
            for k, group in enumerate(found.groups):
                other = tuple((degree, dimension + 1) for degree, dimension in group.polynomial)
                self.assertRefused(found, [*found.groups[:k], replace(group, polynomial=other), *found.groups[k + 1:]],
                                   'is counted for a wrong polynomial', per_polynomial=1)
        large = 2 ** 61 - 1
        values = {1: 5, 2: 7, 3: -4 * pow(36, -1, large)}    # 1 = e(1) + e(3) + e(1)e(2)e(3)
        self.assertEqual(numbers(found_for(TREFOIL, large, values)), [(Q_2, 1)])

    def test_augmentation_missing_from_the_solver(self):
        """The number comes from the sweep of the front and the list from the solver. So a list that lacks one of them
        is refused, for each one that can be missing, and so is a list that has one twice."""
        everything = linearized_pages._all_augmentations
        with tempfile.TemporaryDirectory() as folder:
            path = Path(folder) / 'page.html'
            for pd, p, number in ((M8_21, 2, 16), (TREFOIL, 3, 10), (plat(2, []), 2, 1)):
                for k in range(number):
                    for pieces, message in ((lambda a, k: a[:k] + a[k + 1:], f'{number - 1} augmentations, and there'),
                                            (lambda a, k: a[:k + 1] + a[k:], f'{number + 1} augmentations, and there')):
                        with (mock.patch.object(linearized_pages, '_all_augmentations',
                                                lambda dga: pieces(everything(dga), k)),
                              self.assertRaisesRegex(RuntimeError, message)):
                            save_linearized_homology(path, pd, p)
            self.assertFalse(path.exists())

    def test_methods(self):
        """The list comes from the solver, also for a front whose augmentations the sweep could list."""
        found = found_for(TREFOIL, 3)
        self.assertIsNone(found.dga.aug_source)
        self.assertFalse(found.dga.aug_shortcut.auto)
        self.assertNotIsInstance(found.dga.augmentations_compressed, ll.algebra.aug_table.AugTable)


# ---- a second method on random plats ----

FAST = 2200     # random plats for the tests that are not slow


@functools.cache
def random_plats(number, only_knots=False):
    """[(plat, {p: found})] for those of the seeded random plats that have an augmentation over F_2.

    The given number of different plats is drawn, with 2 to 6 strands and at most 9 crossings. A field over which a plat
    has more than 40 augmentations is left out. A crossing repeats the one before it more often than others, as
    this gives more plats with augmentations."""
    rng = random.Random(1228)
    drawn = {(2, ()): None, (2, (0,)): None}    # in this order, so that a larger number only adds plats
    while len(drawn) < number:
        n_strands, n_crossings = rng.choice([(4, 3), (4, 6), (4, 7), (4, 8), (4, 9), (4, 9), (6, 7), (6, 8), (6, 9)])
        crossings = [rng.randrange(n_strands - 1)]
        while len(crossings) < n_crossings:
            crossings.append(crossings[-1] if rng.random() < 0.3 else rng.randrange(n_strands - 1))
        drawn[n_strands, tuple(crossings)] = None
    cases = []
    for n_strands, crossings in drawn:
        pd = plat(n_strands, crossings)
        if (any(knot['rot'] for knot in pd.knots) or (only_knots and pd.n_components > 1)
                or not aug_sweep.plat_count(pd, 2)):
            continue
        by_prime = {p: found_for(pd, p, per_polynomial=1)
                    for p in (2, 3, 5) if aug_sweep.plat_count(pd, p) <= 40}
        if by_prime:
            cases.append((pd, by_prime))
    return cases


def has_changes(found):
    return any(step.changes for group in found.groups for shown in group.shown for step in shown.cancelling.steps)


def linear_part(dga, values, p):
    """The linearized differential from sympy: the linear part of d x after replacing every chord y by y + e(y)."""
    symbols = list(dga.gradings)
    shifted = {g: g + value for g, value in zip(symbols, values, strict=True) if value}
    arrows = {}
    for x, g in enumerate(symbols, 1):
        expression = sympy.expand(sympy.sympify(dga.specialized_differentials[g].expression).subs(shifted))
        for term, c in expression.as_coefficients_dict().items():
            if term in dga.gradings and c % p:
                arrows[x, symbols.index(term) + 1] = int(c) % p
    return arrows


def counted_dimensions(degrees, arrows, p):
    """{degree: dimension of the homology} by counting all vectors of the kernels and of the images, or None if a degree
    has more than 6 chords."""
    chords = {k: [x for x, degree in degrees.items() if degree == k] for k in set(degrees.values())}
    if max(map(len, chords.values())) > 6:
        return None
    kernel, image = Counter(), Counter()
    for k, sources in chords.items():
        targets = chords.get(k - 1, [])
        vectors = np.array(list(itertools.product(range(p), repeat=len(sources))))
        matrix = np.array([[arrows.get((x, y), 0) for y in targets] for x in sources]).reshape(len(sources), -1)
        images = vectors @ matrix % p
        kernel[k] = int((~images.any(axis=1)).sum())
        image[k - 1] = len({tuple(row) for row in images.tolist()})
    dimensions = {}
    for k in chords:
        quotient, dimension = kernel[k] // (image[k] or 1), 0
        while quotient > 1:
            quotient, dimension = quotient // p, dimension + 1
        if dimension:
            dimensions[k] = dimension
    return dimensions


class TestRandomPlats(unittest.TestCase):

    def assertEnough(self, cases):
        """Most random plats have no augmentation, or no step that changes arrows, so count those that have."""
        self.assertGreaterEqual(len(cases), 50)
        self.assertGreaterEqual(sum(any(map(has_changes, found.values())) for _, found in cases), 50)

    def test_second_method(self):
        cases = random_plats(FAST)
        self.assertEnough(cases)
        self.assertGreater(sum(pd.n_components > 1 for pd, _ in cases), 20)
        counted = Counter()
        for pd, by_prime in cases:
            for p, found in by_prime.items():
                degrees = dict(enumerate(found.dga.gradings.values(), 1))
                for group in found.groups:
                    shown, = group.shown
                    arrows = {arrow: c % p for arrow, c in shown.arrows.items()}
                    self.assertEqual(arrows, linear_part(found.dga, shown.values, p), (pd.front_crossings, p))
                    dimensions = counted_dimensions(degrees, arrows, p)
                    if dimensions is not None:
                        self.assertEqual(dimensions, dict(group.polynomial), (pd.front_crossings, p))
                        counted[p] += 1
        self.assertTrue(all(counted[p] > 30 for p in (2, 3, 5)), counted)

    def test_polynomial_counts(self):
        """Over F_2 the groups are those of linearized_poincare_counts, which does not list the augmentations."""
        for pd, by_prime in random_plats(FAST):
            if 2 not in by_prime:
                continue
            pd.set_lch(lazy_augs=True, lazy_bilin=True)
            pd.lch_dga.set_augmentations(decompress=False)
            counts = {linearized_pages._polynomial(poly): number
                      for poly, number in pd.lch_dga.linearized_poincare_counts().items()}
            self.assertEqual(counts, dict(numbers(by_prime[2])))

    def test_other_order(self):
        """Cancelling the lowest degree first leaves the same number of chords in each degree."""
        cases = random_plats(FAST)
        self.assertEnough(cases)
        others = 0
        for _, by_prime in cases:
            for p, found in by_prime.items():
                degrees = dict(enumerate(found.dga.gradings.values(), 1))
                for group in found.groups:
                    arrows, left = dict(group.shown[0].arrows), set(degrees)
                    while arrows:
                        pair = min(arrows, key=lambda arrow: (degrees[arrow[0]], *arrow))
                        _, arrows = cancel_one(arrows, pair, p)
                        left -= set(pair)
                    self.assertEqual(Counter(degrees[z] for z in left), dict(group.polynomial))
                    others += left != set(group.shown[0].cancelling.left)
        self.assertGreater(others, 0)

    @pytest.mark.slow
    def test_knots(self):
        """The front read from the right has the same set of polynomials. The dimensions in the degrees k and -k are
        equal, but for one more in degree 1 than in degree -1: Etnyre and Ng, arXiv:1811.10966v5, Remark 4.5."""
        cases = random_plats(5000, only_knots=True)
        self.assertEnough(cases)
        for pd, by_prime in cases:
            for p, found in by_prime.items():
                polynomials = {group.polynomial for group in found.groups}
                for polynomial in polynomials:
                    dimensions = Counter(dict(polynomial))
                    dimensions[1] -= 1
                    self.assertTrue(all(dimensions[k] == dimensions[-k] for k in range(10)), polynomial)
                turned = plat(pd.n_strands, pd.front_crossings, reverse_front=True)
                self.assertEqual({group.polynomial for group in found_for(turned, p, per_polynomial=1).groups},
                                 polynomials)


# ---- the page ----

class ReadPage(PageReader):
    """The page that save_linearized_homology writes, with its data."""

    def __init__(self, path):
        self.source = Path(path).read_text(encoding='utf-8')
        super().__init__(self.source)
        self.data = json.loads(self.scripts[0])

    def augmentations(self):
        return [one for group in self.data['groups'] for one in group['augmentations']]


def views_of(shown, p):
    """The complex of each view of the page: the first one, the one after each step, and what is left."""
    arrows = dict(shown.arrows)
    views = [arrows]
    for step in shown.cancelling.steps:
        _, arrows = cancel_one(arrows, step.pair, p)
        views.append(arrows)
    return [[[x, y, c] for (x, y), c in sorted(view.items())] for view in [*views, arrows]]


class TestPage(unittest.TestCase):

    def setUp(self):
        folder = tempfile.TemporaryDirectory()
        self.addCleanup(folder.cleanup)
        self.path = Path(folder.name) / 'page.html'

    def page(self, pd, p=2, **given):
        return ReadPage(save_linearized_homology(self.path, pd, p, overwrite=True, **given))

    def test_data(self):
        """The data in the page gives the complexes, the steps and the cycles back."""
        for pd, p, given in PAGES:
            data = self.page(pd, p, **given).data
            found = found_for(pd, p, **given)
            self.assertEqual((data['strands'], data['places'], data['p']), (pd.n_strands, pd.front_crossings, p))
            self.assertEqual(data['degrees'], list(found.dga.gradings.values()))
            self.assertEqual([len(group['augmentations']) for group in data['groups']],
                             [min(len(group.members), given.get('per_polynomial', 10)) for group in found.groups])
            for one_group, group in zip(data['groups'], found.groups, strict=True):
                for read, shown in zip(one_group['augmentations'], group.shown, strict=True):
                    values = {x: (value if 2 * value <= p else value - p)
                              for x, value in enumerate(shown.values, 1) if value}
                    self.assertEqual((dict(read['values']), read['name']), (values, str(values)))
                    first = {(x, y): c for x, y, c in (row['arrow'] for row in read['first'])}
                    self.assertEqual({arrow: c for arrow, c in first.items() if c}, shown.arrows)
                    self.assertEqual(first.keys(), shown.terms.keys())
                    self.assertEqual([len(row['terms']) + row['more'] for row in read['first']],
                                     [len(shown.terms[x, y]) for x, y in first])
                    cancelling = shown.cancelling
                    self.assertEqual([(step['pair'], [change['arrow'] for change in step['changes']])
                                      for step in read['steps']],
                                     [([*step.pair, step.unit], [list(change) for change in step.changes])
                                      for step in cancelling.steps])
                    self.assertEqual(read['left'], list(cancelling.left))
                    self.assertEqual(read['cycles'], [[list(part) for part in cycle] for cycle in cancelling.cycles])

    def test_groups(self):
        def headings(*args, **given):
            return [group['heading'] for group in self.page(*args, **given).data['groups']]

        self.assertEqual(headings(M8_21, 2, per_polynomial=1), [
            'q + 2: 12 augmentations, the first one is shown', '2q + 4 + q⁻¹: 4 augmentations, the first one is shown'])
        self.assertEqual(headings(M8_21, 2),
                         ['q + 2: 12 augmentations, the first 10 are shown', '2q + 4 + q⁻¹: 4 augmentations'])
        self.assertEqual(headings(M8_21, 2, per_polynomial=12),
                         ['q + 2: 12 augmentations', '2q + 4 + q⁻¹: 4 augmentations'])
        self.assertEqual(headings(HOPF), ['3q + q⁻¹: 1 augmentation'])
        self.assertEqual(headings(TREFOIL, 2, augmentation={1: 1}), ['q + 2: the given augmentation'])
        names = [one['name'] for one in self.page(M8_21, 2, per_polynomial=1).augmentations()]
        self.assertEqual(names, ['{3: 1, 4: 1, 7: 1}', '{1: 1, 2: 1, 3: 1, 4: 1}'])

    def test_steps_in_words(self):
        shown, = self.page(SEVEN, 5, augmentation=SEVEN_VALUES).augmentations()
        first, second, third = shown['steps']
        self.assertEqual([change['text'] for change in first['changes']], [
            '8 → 3: 0 − (−2) · (−1)⁻¹ · (−1) = 2, so this arrow is new',
            '8 → 4: −1 − (−2) · (−1)⁻¹ · 1 = 2, so this arrow changes',
            '9 → 3: −1 − 2 · (−1)⁻¹ · (−1) = 2, so this arrow changes',
            '9 → 4: 0 − 2 · (−1)⁻¹ · 1 = 2, so this arrow is new'])
        self.assertEqual([change['text'] for change in second['changes']],
                         ['9 → 4: 2 − 2 · 2⁻¹ · 2 = 0, so this arrow vanishes'])
        self.assertEqual(second['text'].replace('\u00a0', ' '),
                         'The chords 8 and 3 cancel, because the coefficient 2 of the arrow 8 → 3 is invertible in F₅, '
                         'with the inverse 2⁻¹ = −2. All other arrows at these two chords go away with them: 8 → 4 and '
                         '9 → 3.')
        self.assertEqual(third['text'],
                         'The chords 7 and 6 cancel, because the coefficient −1 of the arrow 7 → 6 is invertible in '
                         'F₅, with the inverse (−1)⁻¹ = −1. No arrow between other chords changes.')
        self.assertEqual(shown['homology'], 'Left are 1 chord of degree 1 (9) and 2 chords of degree 0 (2 and 4). Each '
                                            'chord of degree k adds qᵏ, so P(q) = q + 2.')
        rows = {tuple(row['arrow']): row['terms'] for row in shown['first']}
        self.assertEqual(rows[8, 3, 0], ['−(3) gives −1', '−(347), with ε(4)ε(7) = −1, gives 1'])
        self.assertEqual(rows[8, 1, -2][1], '−(123), with ε(2)ε(3) = 2, gives −2')

    def test_formulas_in_words(self):
        """Every formula of a change is true mod p, and has the coefficients of the complex before the step."""
        for pd, p, given in PAGES:
            for read, shown in zip(self.page(pd, p, **given).augmentations(),
                                   [one for group in found_for(pd, p, **given).groups for one in group.shown],
                                   strict=True):
                before = views_of(shown, p)
                for step, view in zip(read['steps'], before, strict=False):
                    arrows, (a, b, unit) = {(x, y): c for x, y, c in view}, step['pair']
                    for change in step['changes']:
                        z, w, old, new = change['arrow']
                        name, formula = change['text'].split(', so')[0].split(': ')
                        self.assertEqual(name, f'{z} → {w}')
                        plain = formula.replace('−', '-').replace('⁻¹', '').replace('(', '').replace(')', '')
                        plain, result = plain.split(' = ')
                        start, product = plain.split(' - ', 1)
                        self.assertEqual([int(start), *map(int, product.split(' · ')), int(result)],
                                         [arrows.get((z, w), 0), arrows[z, b], unit, arrows[a, w], new])
                        self.assertEqual((old - arrows[z, b] * pow(unit, -1, p) * arrows[a, w] - new) % p, 0)

    def test_terms_in_words(self):
        self.assertEqual(term_text(Term(-1, (3, 4, 7), 0, -1), 5, 9), '−(347), with ε(4)ε(7) = −1, gives 1')
        self.assertEqual(term_text(Term(2, (12,), 0, 1), 5, 12), '2(12) gives 2')
        # A letter that is twice in the word counts at each place
        self.assertEqual(term_text(Term(1, (3, 2, 3), 0, 2), 5, 10),
                         '(3 2 3), for its letter 3 at place 1, with ε(2)ε(3) = 2, gives 2')
        read, = self.page(plat(4, [1] * 13), augmentation=dict.fromkeys(range(1, 9), 1)).augmentations()
        rows = read['first']
        self.assertTrue(any(row['more'] for row in rows))
        self.assertTrue(all(len(row['terms']) == 12 for row in rows if row['more']))

    def test_letter_twice_in_a_word(self):
        """Each place of a letter counts: d x = yy with e(y) = 1 gives 1 + 1."""
        x, y = sympy.symbols('x y', commutative=False)
        dga = ll.algebra.DGA(gradings={y: 0, x: 1}, coeff_mod=3, lazy_augs=True, lazy_bilin=True, differentials={
            y: ll.algebra.Differential(0, coeff_mod=3), x: ll.algebra.Differential(y * y - 1, coeff_mod=3)})
        found = linearized_pages._linearized(dga, (1, 0))
        self.assertEqual(found.terms, {(2, 1): (Term(1, (1, 1), 0, 1), Term(1, (1, 1), 1, 1))})
        self.assertEqual(found.arrows, {(2, 1): -1})
        linearized_pages._check_first_complex(dga, found, 'it')

    def test_sentences(self):
        def sentences(*args, **given):
            data = self.page(*args, **given).data
            return ' '.join([*data['definitions'], *data['summary'], data['meaning'] or ''])

        trefoil = sentences(TREFOIL)
        for part in ('arXiv:1811.10966v5, Section 4.1 and Remark 4.9', 'arXiv:math/0606318v1, Lemma 4.2',
                     'The plat has 4 strands and front_crossings = [1, 1, 1]. Chords 1 to 3 are the crossings from the '
                     'left, and chords 4 and 5 are the right cusps from the top.',
                     'There are 5 Z-graded augmentations over the field F₂ with every t_j = −1. Z-graded means that ε '
                     'is 0 on every chord of nonzero degree.',
                     'One augmentation gives one polynomial. For a knot, the set of the polynomials over all '
                     'Z-graded augmentations is an invariant (Etnyre and Ng, Theorem 4.2).',
                     'A Z-graded augmentation of a knot to a field always has ε(t) = −1 (C. Leverson, '
                     'arXiv:1403.4982, Theorem 1.1)'):
            self.assertIn(part, trefoil)
        self.assertNotIn('Maslov', trefoil)
        self.assertNotIn('others may give', trefoil)
        given = sentences(TREFOIL, 2, augmentation={1: 1})
        self.assertIn('only the augmentation that was given, and others may give other polynomials.', given)
        self.assertIn('One Z-graded augmentation over the field F₂ with every t_j = −1 was given. How many there are '
                      'was not counted. Z-graded means that ε is 0 on every chord of nonzero degree.', given)
        self.assertIn('Chord 1 is the right cusp.', sentences(plat(2, [])))
        self.assertEqual(linearized_pages._chords_text(plat(2, [0])),
                         'Chord 1 is the crossing, and chord 2 is the right cusp.')

    def test_sentences_without_an_augmentation(self):
        """The second plat has ungraded augmentations, so the page must not say that there is no augmentation at all."""
        only_ungraded = plat(4, [1, 1, 2, 0, 2, 1, 1, 0, 2, 2, 1])
        self.assertGreater(aug_sweep.plat_count(only_ungraded, 2, grading_mod=1), 0)
        for pd in (M10_132_V, only_ungraded):
            data = self.page(pd).data
            self.assertEqual(data['summary'][1:], [
                'There is no Z-graded augmentation over the field F₂ with every t_j = −1, so there is no linearized '
                'homology to show. Z-graded means that ε is 0 on every chord of nonzero degree.'])
            self.assertEqual((data['groups'], data['meaning']), ([], None))

    def test_sentences_for_links(self):
        for p, shifts, named_shifts in ((2, None, [0, 0]), (2, [1, 0], [1, 0]), (3, [2, 0], [2, 0])):
            data = self.page(HOPF, p, maslov_shifts=shifts).data
            self.assertIn('depend on the Maslov potentials of the components', data['summary'][-1])
            self.assertIn(f'maslov_shifts = {named_shifts}.', data['summary'][-1])
            self.assertEqual('Only every t_j = −1 is used here. Other units t_j can have other augmentations.'
                             in data['summary'][-1], p == 3)
            self.assertEqual(data['meaning'], 'One augmentation gives one polynomial.')

    def test_diagram_is_unchanged(self):
        """pd keeps its DGA and its disks, and its aug_fill_na does not shorten the list."""
        plain = self.page(M8_21, 3).source
        full = ll.PlatDiagram(LINKS['m8_21']['n_strands'], LINKS['m8_21']['front_crossings'], lazy_lch=False,
                              aug_fill_na=0)
        dga, disks, n_augs, compressed = full.lch_dga, full.disks, full.lch_dga.n_augs, full.lch_dga.augmentations
        generators = full.lch_generators
        self.assertEqual(self.page(full, 3).source, plain)
        self.assertIs(full.lch_dga, dga)
        self.assertIs(full.disks, disks)
        self.assertIs(full.lch_generators, generators)
        self.assertIs(dga.augmentations, compressed)
        self.assertEqual((dga.n_augs, dga.coeff_mod, full.aug_fill_na), (n_augs, 2, 0))
        self.assertIsNone(M8_21.lch_dga)

    def test_orientations(self):
        """The orientations of the components of a link count, as they do for pd itself."""
        turned = plat(4, [1, 1], orientation_flips=[True, False])
        turned.set_lch(lazy_augs=True, lazy_bilin=True)
        self.assertEqual(self.page(turned).data['degrees'], list(turned.lch_dga.gradings.values()))

    def test_nothing_from_outside(self):
        for pd, p, given in PAGES:
            page = self.page(pd, p, **given)
            self.assertNotRegex(page.source, r'\w:(//|\\\\)|@import|url\(|@@\w')
            self.assertFalse({'src', 'href', 'srcset', 'action'} & {
                name for element in page.elements for name in element['attributes']})
            self.assertNotIn('link', [element['tag'] for element in page.elements])
            self.assertIn("default-src 'none'", page.source)

    def test_title(self):
        plain = self.page(TREFOIL)
        self.assertEqual(plain.data['title'], 'Linearized homology of a plat')
        for title in ('</script><b>bold</b>', '', '<!-- <script>', '@@DATA@@ @@FRONT@@'):
            with self.subTest(title=title):
                page = self.page(TREFOIL, title=title)
                self.assertEqual(page.data, {**plain.data, 'title': title})
                self.assertEqual([element['tag'] for element in page.elements],
                                 [element['tag'] for element in plain.elements])
                shown = next(element['text'] for element in page.elements if element['tag'] == 'title')
                self.assertEqual(shown, title)

    def test_refused(self):
        """In all these cases nothing is written, and a file that is there stays as it is."""
        self.path.write_text('mine', encoding='utf-8')
        with_handle = plat(2, [], num_one_handle=1, num_strands_per_handle=[2])
        for error, message, pd, given in (
                (FileExistsError, '', TREFOIL, {'overwrite': False}), (TypeError, 'title', TREFOIL, {'title': 3}),
                (ValueError, r'Component 0 has the rotation number -1, so t_0 has the degree 2\. A Z-graded '
                             'augmentation needs', plat(4, [0, 1]), {}),
                (ValueError, 'rotation number', plat(4, [0, 1]), {'augmentation': {}}),
                (ValueError, 'without 1-handles', with_handle, {}),
                *((ValueError, f'a prime, not {p}', TREFOIL, {'coeff_mod': p}) for p in (0, 1, 4, -3, 2.0, True)),
                (ValueError, r'not a Z-graded augmentation over F_2 .*: the differential of \{4\} is sent to 1',
                 TREFOIL, {'augmentation': {}}),
                (ValueError, r'the value on \{4\} is 1, not 0, and \{4\} has degree 1', TREFOIL,
                 {'augmentation': {4: 1}}),
                (ValueError, 'names the chord 9, and this plat has the chords 1 to 5', TREFOIL,
                 {'augmentation': {9: 1}}),
                (ValueError, 'names the chord 0', TREFOIL, {'augmentation': {0: 1, 1: 1}}),
                (ValueError, 'the entry 1: 0.5', TREFOIL, {'augmentation': {1: 0.5}}),
                (ValueError, "the entry 'a': 1", TREFOIL, {'augmentation': {'a': 1}}),
                (ValueError, 'per_polynomial has to be', TREFOIL, {'per_polynomial': 0}),
                (ValueError, 'max_augmentations has to be', TREFOIL, {'max_augmentations': None}),
                (ValueError, 'There are 5 Z-graded augmentations', TREFOIL, {'max_augmentations': 4})):
            with self.subTest(message=message), self.assertRaisesRegex(error, message):
                save_linearized_homology(self.path, pd, **{'overwrite': True, **given})
        self.assertEqual(self.path.read_text(encoding='utf-8'), 'mine')
        self.assertEqual(save_linearized_homology(str(self.path), TREFOIL, overwrite=True), self.path)
        self.assertNotIn(b'\r', self.path.read_bytes())
        self.assertEqual([file.name for file in self.path.parent.iterdir()], ['page.html'])

    def test_page_is_the_file(self):
        """linearized_homology_page passes on every argument, and the pages of docs/in_action are its pages."""
        for pd, given in ((TREFOIL, {'title': 'A trefoil', 'per_polynomial': 2}), (SEVEN, {
                'coeff_mod': 5, 'augmentation': SEVEN_VALUES}), (HOPF, {'maslov_shifts': [1, 0]})):
            save_linearized_homology(self.path, pd, overwrite=True, **given)
            self.assertEqual(self.path.read_bytes(), linearized_homology_page(pd, **given).encode())
        with self.assertRaisesRegex(SweepLimitError, 'There are 5'):
            linearized_homology_page(TREFOIL, max_augmentations=4)
        for name, front, title in (
                ('homology_m8_21', (6, [1, 1, 3, 3, 2, 2, 1, 3]), 'Linearized homology of m(8_21)'),
                ('homology_chekanov_1', (6, [1, 2, 0, 2, 0, 1, 3, 4, 2, 3, 3, 1]),
                 "Linearized homology of Chekanov's first knot"),
                ('homology_chekanov_2', (4, [1, 2, 0, 2, 0, 1, 1, 0, 2, 2, 1]),
                 "Linearized homology of Chekanov's second knot")):
            with self.subTest(name=name):
                save_linearized_homology(self.path, plat(*front), title=title, overwrite=True)
                example = Path(__file__).parent.parent / 'docs' / 'in_action' / f'{name}.html'
                self.assertEqual(self.path.read_bytes(), example.read_bytes().replace(b'\r', b''))

    def test_values_are_reduced(self):
        pages = [self.page(SEVEN, 5, augmentation=values).source
                 for values in (SEVEN_VALUES, {2: -3, 3: 6, 4: 4, 7: 1, 1: 0, 9: 5}, {7: 1, 4: 9, 3: 1, 2: 7})]
        self.assertEqual(pages, pages[:1] * 3)

    def test_missing_place(self):
        """A template that lacks a part that it needs is noticed."""
        wrong = self.path.with_name('template.html')
        source = linearized_pages.TEMPLATE.read_text(encoding='utf-8')
        for name in ('ELEMENTS', 'STRANDS', 'CROSSINGS', 'FRONT', 'DATA', 'TITLE'):
            wrong.write_text(source.replace(f'@@{name}@@', ''), encoding='utf-8')
            with (mock.patch.object(linearized_pages, 'TEMPLATE', wrong),
                  self.assertRaisesRegex(RuntimeError, 'has the places')):
                save_linearized_homology(self.path, TREFOIL)
        self.assertFalse(self.path.exists())

    @unittest.skipUnless(NODE, "needs Node")
    def test_script(self):
        """The script of the page, run by Node on a stand-in for a browser (page_scripts/linearized.mjs)."""
        script = Path(__file__).parent / 'page_scripts' / 'linearized.mjs'

        def run(page, views, width):
            return subprocess.run([NODE, str(script)], capture_output=True, text=True, encoding='utf-8', timeout=60,
                                  input=json.dumps({'elements': page.elements, 'scripts': page.scripts,
                                                    'stageWidth': width, 'views': views}))

        # The last one has many arrows
        many = {14: 1, 19: -1, 20: 1, 21: 1, 25: -1, 30: 1}
        given = [*PAGES, (named('K13n3158'), 3, {'augmentation': many})]
        pages = [self.page(pd, p, title='</script><b>', **more) for pd, p, more in given]
        views = [[views_of(shown, p) for group in found_for(pd, p, **more).groups for shown in group.shown]
                 for pd, p, more in given]
        with ThreadPoolExecutor(4) as pool:
            for done in pool.map(run, pages, views, itertools.islice(itertools.cycle((5000, 700, 300)), len(pages))):
                self.assertEqual(done.returncode, 0, done.stderr[-3000:])


class TestDocstrings(unittest.TestCase):

    def test_examples(self):
        result = doctest.testmod(linearized_pages)
        self.assertGreater(result.attempted, 0)
        self.assertEqual(result.failed, 0)
        self.assertEqual(augmentation_text((0, 1, 2), 3), '{2: 1, 3: -1}')
