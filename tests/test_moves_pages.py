"""The search of the web app for moves between two knots: moves.py, and the pages /moves, /steps and /export.steps."""
import io
import json
import random
import re
import tempfile
import threading
import time
import unittest
from contextlib import contextmanager, redirect_stdout
from functools import cache
from html import unescape
from pathlib import Path
from unittest import mock
from urllib.parse import parse_qs, urlencode, urlsplit

import pytest

import legendrian_links as ll
from legendrian_links import grid_equivalence
from legendrian_links.grid_diagrams import jones_polynomial_plat
from legendrian_links.grid_equivalence import Comparison, Reason, compare_legendrian_knots
from legendrian_links.grid_moves import exchange_moves
from legendrian_links.knot_diagrams import knot_grid
from legendrian_links.move_steps import save_steps
from legendrian_links.web import jobs, moves
from legendrian_links.web.app import APP, request_from, side_args
from legendrian_links.web.arguments import LINK_NAMES, BadRequest
from legendrian_links.web.compute import build_plat
from legendrian_links.web.jobs import ComputationOutOfMemory, ComputationTimeout
from legendrian_links.web.moves import MovesResult, Try, search_moves, tb_and_rot, undecided_reason
from legendrian_links.web.store import ResultStore
from test_web_features import app_config

# A knot of type 9_42 and its Legendrian mirror, which are different by Dynnikov and Shastin, arXiv:1810.06460v4,
# Proposition 7.1
P = 'n_strands=8&crossings=1,2,3,4,2,3,5,6,0,4,1,3,0,6,4,1,0,6,5,3,2,4,3,2,1'
Q = 'n_strands=8&crossings=1,2,3,4,5,6,4,5,6,2,5,3,6,0,5,2,6,5,4,6,5,4,3,2,1'
# Two knots of type 9_45, which are different by their Proposition 7.4
X = 'grid_x=2,8,9,3,5,4,6,7,1&grid_o=9,1,4,7,2,8,3,5,6'
Y = 'grid_x=5,8,9,4,6,1,7,2,3&grid_o=9,2,7,8,3,5,4,6,1'
UNKNOT = 'n_strands=4&crossings=0,1'    # rot = -1
TREFOIL = 'n_strands=4&crossings=1,1,1'
# Two knots with the same tb, |rot| and Alexander polynomial, for which the search ends without a limit
NO_LINK_PAIR = ('K14n8579', 'K14n12406')

SAME = '<b>These are the same Legendrian knot</b>'
DIFFERENT = '<b>These are different Legendrian knots:</b>'
UNDECIDED = ('<b>The search did not decide.</b> It found no moves that join the two knots. This does not show that '
             'they are different: they can be the same or different.')
REASONS = {
    'SYMMETRY_NOT_STATED': 'A theorem may tell the two knots apart if the symmetry group of the knot is known to be '
                           'trivial, which this page cannot know.',
    'LIMIT_REACHED': 'A search stopped at its limit, and a larger search in Python may find moves.',
    'NO_LINK': 'The searches ended without reaching a limit. More steps in Python may still find moves.',
}
NOTHING_SHOWN = 'This shows nothing about the knots, which can be the same or different.'
OFFER = 'Look for moves that show they are the same Legendrian knot, or for a reason why they are different'

UNDECIDED_RESULT = MovesResult('undecided', (1, 0), (1, 0), (Try(1, False, 'undecided'),), reason='NO_LINK')


def reversed_front(name):
    return f'{name}&reverse_front=true'


def request(text):
    return request_from(side_args(text))


@cache
def search(a, b):
    """The answer about two sides as the tests give them."""
    return search_moves((request(a), request(b)))


@cache
def search_alone(a, b):
    """The answer of the search for moves itself, without the tests by the Alexander polynomial and by augmentations,
    which come before it."""
    with mock.patch.object(moves, 'differing_polynomials', return_value=None), \
            mock.patch.object(moves, 'differing_augmentations', return_value=None):
        return search_moves((request(a), request(b)))


def grid_of(knot):
    grid = knot_grid(knot)
    return grid.X, grid.O


def url(page, a, b, **more):
    return f"{page}?{urlencode({'a': a, 'b': b, **more})}"


def plain(html):
    """A page with one space for all white space."""
    return ' '.join(html.split())


class TestSearch(unittest.TestCase):

    def check(self, a, b, answer, reverse=None, reason='', tries=(), run=search):
        result = run(a, b)
        self.assertEqual((result.answer, result.reversed, result.reason), (answer, reverse, reason))
        self.assertEqual([(item.round, item.reversed) for item in result.tries], list(tries))
        for item in result.tries[:-1] if answer == 'same' else result.tries:
            self.assertEqual(item.answer, 'undecided')
        self.assertEqual(bool(result.page), answer == 'same')
        self.assertEqual(MovesResult.from_data(json.loads(json.dumps(result.data())), result.page), result)
        return result

    def test_same_as_drawn(self):
        for b in (reversed_front('m3_1'), 'grid_x=5,4,3,2,1&grid_o=2,1,5,4,3'):
            with self.subTest(b=b):
                self.check('m3_1', b, 'same', reverse=False, tries=[(1, False)])
        self.check('m3_1', f'{TREFOIL}&orientation_flips=true', 'same', reverse=False, tries=[(1, False)])

    def test_same_after_reversing(self):
        self.check('K14n8579', reversed_front('K14n8579'), 'same', reverse=True, tries=[(1, False), (1, True)])
        self.check('K12n768', reversed_front('K12n768'), 'same', reverse=True,
                   tries=[(1, False), (1, True), (2, False), (2, True)])

    def test_rotation_numbers_of_opposite_signs(self):
        """Only the orientation with the same rot is tried, and the answer is not 'different'."""
        result = self.check(UNKNOT, f'{UNKNOT}&orientation_flips=true', 'same', reverse=True, tries=[(1, True)])
        self.assertEqual((result.first, result.second), ((-2, -1), (-2, 1)))
        self.check(f'{UNKNOT}&orientation_flips=true', UNKNOT, 'same', reverse=True, tries=[(1, True)])
        self.check(UNKNOT, reversed_front(UNKNOT), 'same', reverse=False, tries=[(1, False)])

    def test_different_knots_are_never_the_same(self):
        """The search itself does not say 'same' for the last pair, which the Alexander polynomial tells apart."""
        both = [(number, reverse) for number in (1, 2, 3) for reverse in (False, True)]
        self.check(P, Q, 'undecided', reason='SYMMETRY_NOT_STATED', tries=both)
        self.check(X, Y, 'undecided', reason='SYMMETRY_NOT_STATED', tries=[(1, False), (2, False), (3, False)])
        self.check('m5_2_1', 'm3_1', 'undecided', reason='NO_LINK', tries=both, run=search_alone)
        self.check('m5_2_1', 'm3_1', 'different', reason='ALEXANDER_POLYNOMIAL')

    def test_different_by_the_classical_invariants(self):
        result = self.check('m3_1', '4_1', 'different', reason='CLASSICAL_INVARIANTS')
        self.assertEqual((result.first, result.second), ((1, 0), (-3, 0)))

    @pytest.mark.slow
    def test_third_round(self):
        both = [(number, reverse) for number in (1, 2, 3) for reverse in (False, True)]
        self.check('K11n139', reversed_front('K11n139'), 'same', reverse=True, tries=both)

    @pytest.mark.slow
    def test_undecided_for_one_knot(self):
        """One Legendrian knot (the front turned around), and yet undecided: it does not mean different."""
        self.check('K14n22789', reversed_front('K14n22789'), 'undecided', reason='LIMIT_REACHED',
                   tries=[(number, reverse) for number in (1, 2, 3) for reverse in (False, True)])

    def test_reasons(self):
        none, limit, symmetry = Reason.NO_LINK, Reason.LIMIT_REACHED, Reason.SYMMETRY_NOT_STATED
        for reasons, expected in (([none] * 6, none), ([none, limit, none, none, none, none], limit),
                                  ([limit, none, none, none, symmetry, limit], symmetry),
                                  ([symmetry, none, none, none, none, none], symmetry)):
            answers = [Comparison('undecided', reason) for reason in reasons]
            with self.subTest(expected=expected), \
                    mock.patch.object(moves, 'compare_legendrian_knots', side_effect=answers) as compare:
                result = search_moves((request('m3_1'), request('m3_1')))
                self.assertEqual((result.answer, result.reason), ('undecided', expected.name))
                self.assertEqual(undecided_reason(reasons), expected)
                self.assertEqual([call.kwargs for call in compare.call_args_list],
                                 [{'find_steps': steps, 'max_grids': grids} for steps, grids in
                                  ((0, 20_000), (1, 20_000), (0, 100_000)) for _ in range(2)])

    def test_moves_that_do_not_pass_the_check(self):
        with (mock.patch.object(moves, 'check_certificate', return_value=False) as check,
              self.assertRaisesRegex(RuntimeError, 'did not pass the check')):
            search_moves((request('m3_1'), request('m3_1')))
        check.assert_called_once()

    def test_different_by_a_try_is_an_error(self):
        with (mock.patch.object(moves, 'compare_legendrian_knots',
                                return_value=Comparison('different', Reason.THEOREM_4_2)),
              self.assertRaisesRegex(RuntimeError, 'Unexpected answer')):
            search_moves((request('m3_1'), request('m3_1')))

    def test_only_knots_without_one_handles(self):
        for text in ('polyfillable', 'm3_1&n_copy=2', f'{UNKNOT}&num_strands_per_handle=2'):
            for pair in ((text, 'm3_1'), ('m3_1', text)):
                with self.subTest(pair=pair), self.assertRaisesRegex(BadRequest, 'for knots in R³'):
                    search(*pair)

    def test_key(self):
        def key(a, b, code='now'):
            return moves.pair_key(request(a), request(b), code)
        first = key('m3_1', '4_1')
        for a, b in (('m3_1&auto_dgas=lch', '4_1&rulings=true&coeff_mod=3'), ('m3_1&orientation_flips=false', '4_1')):
            self.assertEqual(key(a, b), first)
        others = [key('4_1', 'm3_1'), key('m3_1', 'm5_2_1'), key('m3_1', reversed_front('4_1')), key('m3_1', 'm3_1'),
                  key('m3_1', '4_1&orientation_flips=true'), key(TREFOIL, '4_1'), key('m3_1', '4_1', 'before')]
        self.assertEqual(len({first, *others}), len(others) + 1)


def twists(k):
    """The plat with 4 strands and k crossings 1, for odd k a knot. Its grid has size k + 2."""
    return f"n_strands=4&crossings={','.join(['1'] * k)}"


# Another diagram of m3_1, with a grid of size 6. That of m3_1 has size 5
TREFOIL_6 = 'n_strands=6&crossings=3,3,3,1'


@contextmanager
def grid_limit(size):
    """Run with this size in the place of 255, for the test of the size and for the search itself."""
    with mock.patch.object(moves, 'MAX_SIZE', size), mock.patch.object(grid_equivalence, 'MAX_SIZE', size):
        yield


class TestGridSize(unittest.TestCase):
    """Grids that would grow above the limit are 'undecided' for a reason of their own."""

    def check_too_large(self, a, b, size, largest):
        with mock.patch.object(moves, 'compare_legendrian_knots') as never:
            result = search_moves((request(a), request(b)))
        never.assert_not_called()
        self.assertEqual((result.answer, result.reason, result.values, result.tries, result.reversed, result.page),
                         ('undecided', 'GRID_TOO_LARGE', (str(size), str(largest)), (), None, ''))
        self.assertEqual(MovesResult.from_data(json.loads(json.dumps(result.data())), ''), result)
        self.assertEqual(moves.search_code(request(a), request(b), result), '')

    def test_twists(self):
        self.assertEqual(len(grid_of(moves.plain_knot(request(twists(251))))[0]), 253)
        result = search_moves((request(twists(251)), request(reversed_front(twists(251)))))
        self.assertEqual((result.answer, result.reason, result.values), ('same', '', ()))
        for k in (253, 499):
            with self.subTest(k=k):
                self.check_too_large(twists(k), reversed_front(twists(k)), k + 2, 254)

    def test_smaller_limits(self):
        with grid_limit(5):
            self.check_too_large('m3_1', reversed_front('m3_1'), 5, 4)
        with grid_limit(6):
            self.assertEqual(search_moves((request('m3_1'), request(reversed_front('m3_1')))).answer, 'same')

    def test_either_knot_can_be_too_large(self):
        for a, b in (('m3_1', TREFOIL_6), (TREFOIL_6, 'm3_1')):
            with self.subTest(a=a, b=b):
                with grid_limit(6):
                    self.check_too_large(a, b, 6, 5)
                with grid_limit(7):
                    self.assertEqual(search_moves((request(a), request(b))).answer, 'same')

    def test_reasons_for_different_come_first(self):
        with grid_limit(5):
            for b, reason in (('m5_2_1', 'ALEXANDER_POLYNOMIAL'), ('4_1', 'CLASSICAL_INVARIANTS')):
                with self.subTest(b=b):
                    result = search_moves((request('m3_1'), request(b)))
                    self.assertEqual((result.answer, result.reason, result.tries), ('different', reason, ()))

    def test_the_search_has_the_same_limit(self):
        """At the first size that is too large every round would raise an error, and no round does so below it."""
        knot = moves.plain_knot(request('m3_1'))
        for limits in (*moves.ROUNDS, moves.LARGER_ROUND):
            with self.subTest(limits=limits):
                with grid_limit(5), self.assertRaisesRegex(ValueError, 'up to size 5'):
                    compare_legendrian_knots(knot, knot, **limits._asdict())
                with grid_limit(6):
                    self.assertEqual(compare_legendrian_knots(knot, knot, **limits._asdict()).answer, 'same')


# Knots with the same tb and |rot| and different polynomials, and how many random pairs of their diagrams the fast test
# draws. The pair 4_1 and m6_1_2 takes seconds for each search
FAST_PAIRS = {('m3_1', 'm5_2_1'): 30, ('m3_1', 'm8_21'): 1, ('m5_2_1', 'm8_21'): 1, ('unknot', 'K9_46'): 30}
SLOW_PAIR = ('4_1', 'm6_1_2')


class TestBySecondMethod(unittest.TestCase):
    """Whenever the answer is 'same', the Jones and ruling polynomials agree. They do not depend on the orientation."""

    @staticmethod
    def polynomials(knot):
        return (jones_polynomial_plat(knot.n_strands, knot.front_crossings), knot.ruling_polynomial(rho=0),
                knot.ruling_polynomial(rho=1))

    @staticmethod
    def variant(rng, name):
        """The same Legendrian knot in another way: turned around, or as the plat of a grid after random exchanges."""
        if rng.random() < 0.3:
            return reversed_front(name)
        columns = grid_of(build_plat(request(f'{name}&lazy_disks=true')))
        for _ in range(rng.randrange(1, 6)):
            columns = rng.choice(exchange_moves(*columns) or [columns])
        return 'grid_x={}&grid_o={}'.format(*(','.join(map(str, line)) for line in columns))

    def check(self, a, b, one_knot):
        """The answer of the search. For different knots it is the search without the tests that come before it. With
        them the knots are 'different' by the Alexander polynomial."""
        result = search(a, b) if one_knot else search_alone(a, b)
        first, second = (build_plat(request(f'{text}&lazy_disks=true')) for text in (a, b))
        agree = self.polynomials(first) == self.polynomials(second)
        if one_knot:
            self.assertTrue(agree)
        else:
            self.assertEqual([abs(n) for n in tb_and_rot(first)], [abs(n) for n in tb_and_rot(second)])
            self.assertFalse(agree)
            full = search(a, b)
            self.assertEqual((full.answer, full.reason, full.tries), ('different', 'ALEXANDER_POLYNOMIAL', ()))
        if result.answer == 'same':
            self.assertTrue(agree)
        self.assertNotEqual(result.answer, 'different')
        return result.answer

    def test_pairs_of_one_knot(self):
        rng = random.Random(20)
        names = [name for name, entry in LINK_NAMES.items() if len(entry['front_crossings']) <= 15
                 and len(build_plat(request(f'{name}&lazy_disks=true')).knots) == 1]
        pairs = {(self.variant(rng, name), self.variant(rng, name)) for name in names for _ in range(5)}
        answers = []
        for a, b in sorted(pairs):
            with self.subTest(a=a, b=b):
                answers.append(self.check(a, b, one_knot=True))
        self.assertGreaterEqual(len(answers), 20)
        self.assertGreater(answers.count('same'), 10)

    def test_pairs_of_different_knots(self):
        rng = random.Random(21)
        pairs = {tuple(rng.sample([self.variant(rng, a), self.variant(rng, b)], 2))
                 for (a, b), number in FAST_PAIRS.items() for _ in range(number)}
        answers = []
        for a, b in sorted(pairs):
            with self.subTest(a=a, b=b):
                answers.append(self.check(a, b, one_knot=False))
        self.assertGreaterEqual(len(answers), 20)
        self.assertEqual(set(answers), {'undecided'})

    @pytest.mark.slow
    def test_slow_pair(self):
        self.assertEqual(self.check(*SLOW_PAIR, one_knot=False), 'undecided')


class TestMovesPages(unittest.TestCase):

    def setUp(self):
        self.client = APP.test_client()
        # Without a limit the search runs in this process, where the tests can replace parts of it
        config = app_config(COMPUTE_TIMEOUT=0, COMPUTE_WAIT=600)
        config.__enter__()
        self.addCleanup(config.__exit__, None, None, None)

    def get(self, address):
        response = self.client.get(address)
        return response.status_code, plain(response.get_data(as_text=True))

    def moves(self, a, b, status=200, **more):
        got, html = self.get(url('/moves', a, b, **more))
        self.assertEqual(got, status, html)
        return html

    def with_result(self, result):
        """Run with this answer in the place of a search."""
        return mock.patch('legendrian_links.web.app.search_moves', return_value=result)

    # --- What the pages say ---

    def test_same(self):
        html = self.moves('m3_1', reversed_front('m3_1'))
        self.assertIn(f'{SAME} as they are drawn, with their orientations. The program found moves between their grids '
                      f'and checked each one.', html)
        query = urlencode({'a': 'm3_1', 'b': reversed_front('m3_1')}).replace('&', '&amp;')
        for page in ('/steps', '/export.steps', '/compare'):
            self.assertIn(f'href="{page}?{query}"', html)
        self.assertEqual(html.count('<img src="/draw.svg?'), 2)
        for text in (UNDECIDED, DIFFERENT, 'after the orientation'):
            self.assertNotIn(text, html)
        html = self.moves('K14n8579', reversed_front('K14n8579'))
        self.assertIn(f'{SAME} after the orientation of the second one is reversed. The program', html)
        self.assertNotIn('as they are drawn', html)

    def test_drawings_have_the_orientations(self):
        """The page tells which orientation of the second knot is meant, so the drawings have to show it."""
        def arrows(html):
            drawings = [self.client.get(unescape(src)).get_data(as_text=True)
                        for src in re.findall(r'<img src="(/draw[^"]*)"', html)]
            self.assertEqual(len(drawings), 2)
            return [re.findall(r'class="orientation-arrow" points="([^"]*)"', drawing) for drawing in drawings]

        flipped = f'{UNKNOT}&orientation_flips=true'
        html = self.moves(UNKNOT, flipped)
        self.assertIn('after the orientation of the second one is reversed', html)
        first, second = arrows(html)
        self.assertEqual((len(first), len(second)), (1, 1))
        self.assertNotEqual(first, second)
        self.assertEqual(arrows(self.moves(UNKNOT, UNKNOT)), [first, first])
        self.assertEqual(arrows(self.moves(flipped, f'{UNKNOT}&orientation_flips=false')), [second, first])
        # The other pages draw as before
        plain_drawing = self.client.get(f'/draw.svg?{UNKNOT}').data
        self.assertEqual(self.client.get(f'/draw.svg?{flipped}').data, plain_drawing)
        self.assertEqual(arrows(self.get(url('/compare', UNKNOT, flipped))[1]), [first, first])

    def test_undecided(self):
        for reason, sentence in REASONS.items():
            result = MovesResult('undecided', (1, 0), (1, 0), (Try(1, False, 'undecided'),), reason=reason)
            with self.subTest(reason=reason), app_config(), self.with_result(result):
                html = self.moves(*NO_LINK_PAIR)
                self.assertIn(UNDECIDED, html)
                self.assertEqual([text for text in REASONS.values() if text in html], [sentence])
                self.assertEqual('comparing_knots.md#is-the-symmetry-group-trivial"' in html,
                                 reason == 'SYMMETRY_NOT_STATED')
                self.assertIn('which can take long', html)
                for text in ('not Legendrian isotopic', 'are the same', SAME, DIFFERENT, '/steps?'):
                    self.assertNotIn(text, html)
        self.assertIn(REASONS['NO_LINK'], self.moves(*NO_LINK_PAIR))
        self.assertIn(REASONS['SYMMETRY_NOT_STATED'], self.moves(P, Q))

    def test_too_large_grids(self):
        for k in (253, 499):
            with self.subTest(k=k):
                html = self.moves(twists(k), reversed_front(twists(k)))
                self.assertIn('<b>The search did not decide.</b> The grids are too large for it, so the program did '
                              f'not look for moves. {NOTHING_SHOWN}</p> <p>The larger grid has size {k + 2}, and the '
                              'search takes grids up to size 254.</p>', html)
                for text in (UNDECIDED, *REASONS.values(), SAME, DIFFERENT, 'Python', 'python-code', '/steps?'):
                    self.assertNotIn(text, html)
        self.assertIn(SAME, self.moves(twists(251), reversed_front(twists(251))))

    def test_what_the_page_does_first(self):
        for pair in (('m3_1', reversed_front('m3_1')), ('m3_1', '4_1')):
            self.assertIn('<p>This page first looks for a reason why two Legendrian knots in R³ are different. If it '
                          'finds none, it searches for moves that join their grids.', self.moves(*pair))

    def test_different(self):
        html = self.moves('m3_1', '4_1')
        self.assertIn(f'{DIFFERENT} the first one has tb = 1 and |rot| = 0, and the second one has tb = -3 and '
                      f'|rot| = 0.', html)
        for text in (SAME, UNDECIDED, '/steps?', 'python-code'):
            self.assertNotIn(text, html)

    def test_python_code(self):
        """The code on the page runs, here with smaller limits, and has the two diagrams in the first orientation that
        was tried."""
        def code_of(a, b):
            _, _, rest = self.client.get(url('/moves', a, b)).get_data(as_text=True).partition('id="python-code">')
            return unescape(rest.partition('</code>')[0])

        code = code_of(*NO_LINK_PAIR)
        self.assertIn('find_steps=2, max_grids=1_000_000)', code)
        output = io.StringIO()
        with redirect_stdout(output):
            exec(code.replace('find_steps=2', 'find_steps=1').replace('1_000_000', '20_000'), {})
        self.assertEqual(output.getvalue(), 'undecided Reason.NO_LINK\n')
        flips = '&orientation_flips=true'
        with mock.patch.object(moves, 'compare_legendrian_knots', return_value=Comparison('undecided', Reason.NO_LINK)):
            for a, b in ((UNKNOT, UNKNOT + flips), (UNKNOT + flips, UNKNOT), (UNKNOT, UNKNOT), ('m3_1', 'm3_1' + flips),
                         (UNKNOT + flips, reversed_front(UNKNOT))):
                with self.subTest(a=a, b=b):
                    names: dict = {}
                    exec(code_of(a, b).split('# This')[0], names)
                    first, second = names['first'], names['second']
                    self.assertEqual(tb_and_rot(first), tb_and_rot(second))
                    drawn = [moves.knot_of(request(text), 'first') for text in (a, b)]
                    reverse = moves.knot_of(request(b), 'second', reverse=True)
                    self.assertEqual(grid_of(first), grid_of(drawn[0]))
                    expected = drawn[1] if tb_and_rot(drawn[1]) == tb_and_rot(first) else reverse
                    self.assertEqual(grid_of(second), grid_of(expected))

    # --- What /compare offers ---

    def test_offer(self):
        for a, b, offered in (('m3_1', reversed_front('m3_1'), True), (P, Q, True), (X, Y, True),
                              (UNKNOT, f'{UNKNOT}&orientation_flips=true', True),
                              ('m5_2_1', 'm3_1', False), ('m3_1', '4_1', False),
                              ('m3_1&n_copy=2&rulings=true', 'm3_1&n_copy=2&rulings=true', False),
                              ('Hopf link', 'Hopf link', False),
                              (f'{UNKNOT}&num_strands_per_handle=2', f'{UNKNOT}&num_strands_per_handle=2', False),
                              ('m3_1', '', False), ('m3_1', 'not-a-link', False)):
            with self.subTest(a=a, b=b):
                _, html = self.get(url('/compare', a, b))
                self.assertEqual(OFFER in html, offered)
                if offered:
                    self.assertIn(f'<a href="{url("/moves", a, b).replace("&", "&amp;")}">{OFFER}</a>. The search can '
                                  f'take a minute or more, and for larger diagrams it often ends undecided.', html)

    # --- What the pages refuse ---

    def test_refused(self):
        cases = {'polyfillable': 'has 2 components', 'm3_1&n_copy=2': 'has 2 components',
                 f'{UNKNOT}&num_strands_per_handle=2': 'has 1 1-handle',
                 'm3_1&orientation_flips=true,false': 'but the link has 1 component'}
        with mock.patch('legendrian_links.web.app.search_moves') as never:
            for text, reason in cases.items():
                for pair in ((text, 'm3_1'), ('m3_1', text)):
                    with self.subTest(pair=pair):
                        html = self.moves(*pair, status=400)
                        self.assertIn(reason, html)
                        self.assertEqual('for knots in R³, and' in html, 'flips' not in text)
                        self.steps_lead_to_moves(*pair, status=400)
            for a, b in (('m3_1', ''), ('', 'm3_1'), ('', '')):
                self.assertIn('This page needs two knots, and one is not given.', self.moves(a, b, status=400))
                self.steps_lead_to_moves(a, b, status=400)
            self.assertEqual(self.get('/moves')[0], 400)
            self.assertEqual(self.get('/moves?a=m3_1')[0], 400)
        never.assert_not_called()

    def test_wrong_name(self):
        """The message and the choices of /compare, which lead back to /moves."""
        _, compare = self.get(url('/compare', '3_1', 'm3_1'))
        html = self.moves('3_1', 'm3_1', status=400)
        message = re.search(r'<p>No link here is called.*?</p>', compare)[0]
        self.assertIn(message, html)
        choices = re.findall(r'<li><a href="/compare\?([^"]*)">', compare)
        self.assertTrue(choices)
        self.assertEqual(re.findall(r'<li><a href="/moves\?([^"]*)">', html), choices)
        self.steps_lead_to_moves('3_1', 'm3_1', status=400)

    def test_ignored_arguments(self):
        self.assertIn('it ignored link.', self.moves('m3_1', 'm3_1', link='4_1'))

    # --- The page of steps ---

    def steps_lead_to_moves(self, a, b, status, stopped=False):
        """/steps and /export.steps lead to /moves, whose page is no file."""
        for page in ('/steps', '/export.steps'):
            response = self.client.get(url(page, a, b))
            self.assertEqual(response.status_code, 302)
            split = urlsplit(response.location)
            self.assertEqual(split.path, '/moves')
            expected = {'a': [a], 'b': [b], **({'stopped': ['true']} if stopped else {})}
            self.assertEqual(parse_qs(split.query, keep_blank_values=True), expected)
            self.assertNotIn('Content-Disposition', response.headers)
            followed = self.client.get(response.location)
            self.assertEqual(followed.status_code, status)
            self.assertNotIn('Content-Disposition', followed.headers)

    def test_steps(self):
        """The page is that of save_steps for the two plats, with a title that names them."""
        for a, b, reverse, title in (
                ('m3_1', reversed_front('m3_1'), False, 'The same Legendrian knot: m3_1 and m3_1 · front reversed'),
                ('K14n8579', reversed_front('K14n8579'), True, 'The same Legendrian knot: K14n8579 and K14n8579 · '
                 'front reversed, with its orientation reversed')):
            with self.subTest(a=a), tempfile.TemporaryDirectory() as folder:
                first = ll.PlatDiagram(**self.plat(a))
                second = ll.PlatDiagram(**self.plat(b), orientation_flips=[reverse])
                path = save_steps(Path(folder) / 'steps.html', first, second, compare_legendrian_knots(
                    first, second, max_grids=20_000), title=title)
                response = self.client.get(url('/steps', a, b))
                self.assertEqual((response.status_code, response.mimetype), (200, 'text/html'))
                self.assertNotIn('Content-Disposition', response.headers)
                self.assertEqual(response.data, path.read_bytes())
                exported = self.client.get(url('/export.steps', a, b))
                self.assertEqual(exported.data, response.data)
                self.assertRegex(exported.headers['Content-Disposition'],
                                 rf'^attachment; filename="moves_{a}_and_{a}_front_reversed\.html"$')

    @staticmethod
    def plat(text):
        req = request(text)
        return {'n_strands': req.n_strands, 'front_crossings': req.crossings, 'reverse_front': req.reverse_front,
                'lazy_disks': True, 'lazy_lch': True, 'lazy_rsft': True}

    def test_steps_without_moves(self):
        """The same diagram twice."""
        html = self.moves('m3_1', 'm3_1')
        self.assertIn(SAME, html)
        self.assertEqual(self.get(url('/steps', 'm3_1', 'm3_1'))[0], 200)

    def test_names_stay_text(self):
        bad = '</script><b>bold</b>'
        with mock.patch.object(moves, 'request_label', return_value=bad):
            html = self.client.get(url('/moves', 'm3_1', 'm3_1')).get_data(as_text=True)
            page = self.client.get(url('/steps', 'm3_1', 'm3_1')).get_data(as_text=True)
        for text in (html, page):
            self.assertNotIn('<b>bold', text)
            self.assertIn('&lt;b&gt;bold', text)
        # What someone types in a and b
        html = self.moves(f'm3_1&x={bad}', f'not-a-link{bad}', status=400)
        self.assertNotIn('<b>bold', html)

    def test_steps_lead_to_moves(self):
        for a, b in ((P, Q), ('m3_1', '4_1')):
            for _ in range(2):    # the search, then the saved answer
                self.steps_lead_to_moves(a, b, status=200)

    # --- Limits, Stop and waiting ---

    def nothing_saved(self, a, b):
        code = APP.config['CODE_FINGERPRINT']
        self.assertIsNone(APP.config['STORE'].get_pair(moves.pair_key(request(a), request(b), code)))

    def test_limits_and_failures(self):
        a, b = 'm3_1', reversed_front('m3_1')
        for error, status, text in (
                (ComputationTimeout(5), 503, 'The search was stopped after 5 seconds, the time limit'),
                (ComputationOutOfMemory(1024), 503, 'The search needed more than the 1024 MB of memory'),
                (MemoryError(), 503, 'The search needed more than the 1024 MB of memory'),
                (jobs.ComputationCrashed('the computation stopped without a result (exit code 1)'), 500,
                 'The search failed: the computation stopped without a result (exit code 1).'),
                (RuntimeError('no check'), 500, 'The search failed: RuntimeError')):
            with (self.subTest(error=error), app_config(COMPUTE_TIMEOUT=5, COMPUTE_MEMORY_MB=1024),
                  mock.patch.object(jobs, 'run_with_timeout', side_effect=error) as run):
                for _ in range(2):    # other tabs, or the same page again: no new search
                    html = self.moves(a, b, status=status)
                    self.assertIn(text, html)
                    self.assertIn(NOTHING_SHOWN, html)
                    for other in (SAME, DIFFERENT, 'did not decide', 'undecided', 'data-progress'):
                        self.assertNotIn(other, html)
                    self.steps_lead_to_moves(a, b, status=status)
                run.assert_called_once()
                self.nothing_saved(a, b)

    def test_real_time_limit(self):
        """The search runs in a child process, which the limit ends."""
        a, b = 'K14n22789', reversed_front('K14n22789')
        with app_config(COMPUTE_TIMEOUT=0.5, COMPUTE_MEMORY_MB=0):
            html = self.moves(a, b, status=503)
            self.assertIn('The search was stopped after 0.5 seconds', html)
            self.nothing_saved(a, b)

    def test_child_process(self):
        with app_config(COMPUTE_TIMEOUT=300):
            self.assertIn(SAME, self.moves('m3_1', reversed_front('m3_1')))
            self.assertEqual(self.get(url('/steps', 'm3_1', reversed_front('m3_1')))[0], 200)

    def test_failed_check_gives_no_same(self):
        with mock.patch.object(moves, 'check_certificate', return_value=False):
            html = self.moves('m3_1', 'm3_1', status=500)
            self.assertNotIn(SAME, html)
            self.assertIn('did not pass the check', html)
            self.steps_lead_to_moves('m3_1', 'm3_1', status=500)
        self.nothing_saved('m3_1', 'm3_1')

    def test_waiting_and_stop(self):
        a, b = 'm3_1&auto_dgas=lch', reversed_front('m3_1')
        progress = url('/api/progress', a, b)
        started = []

        def run(func, arg, timeout, memory_mb, stop):
            started.append(arg)
            self.assertTrue(stop.wait(60))
            raise jobs.ComputationStopped

        with (app_config(COMPUTE_TIMEOUT=60, COMPUTE_WAIT=0), mock.patch.object(jobs, 'run_with_timeout', run)):
            def asked():
                return json.loads(self.client.get(progress).data)
            self.assertEqual(asked(), {'computing': False, 'stopped': False})    # asking starts nothing
            self.assertEqual(started, [])
            html = self.moves(a, b, status=202)
            query = urlencode({'a': a, 'b': b}).replace('&', '&amp;')
            self.assertIn(f'action="/stop?{query}"', html)
            self.assertIn('>Stop</button>', html)
            self.assertIn(f'data-progress="/api/progress?{query}"', html)
            self.assertIn(f'data-when-stopped="Stopped. {NOTHING_SHOWN}"', html)
            self.assertIn('Still running the search for moves between m3_1 and m3_1 · front reversed: 0 s so far (the '
                          'limit is 60 s).', html)
            # Without JavaScript the page reloads itself
            self.assertIn(f'<noscript><meta http-equiv="refresh" content="2; url=/moves?{query}&amp;waiting=true">',
                          html)
            # Another page, also with other options for computing, joins the search. /steps leads to that page
            self.moves('m3_1&rulings=true', b, status=202)
            self.steps_lead_to_moves(a, b, status=202)
            self.assertEqual(len(started), 1)
            self.assertTrue(asked()['computing'])
            self.assertIn('the search for moves between m3_1 and', asked()['message'])
            self.assertEqual(self.client.get(url('/stop', a, b)).status_code, 405)    # a link must not stop it
            self.assertTrue(asked()['computing'])

            response = self.client.post(url('/stop', a, b))
            self.assertEqual((response.status_code, response.location), (303, url('/moves', a, b, stopped='true')))
            self.assertEqual(asked(), {'computing': False, 'stopped': True})
            for more in ({'stopped': 'true'}, {'waiting': 'true'}, {'stopped': 'true'}):
                html = self.moves(a, b, status=503, **more)
                self.assertIn(f'data-stopped>Stopped. {NOTHING_SHOWN}', html)
                self.assertIn(f'<a href="/moves?{query}">Search again</a>', html)
                for text in ('data-progress', 'http-equiv="refresh"', SAME, 'did not decide'):
                    self.assertNotIn(text, html)
            self.steps_lead_to_moves(a, b, status=503, stopped=True)
            self.assertEqual(len(started), 1)
            self.nothing_saved(a, b)
            # Only the link on the page starts it again
            self.moves(a, b, status=202)
            self.assertTrue(asked()['computing'])
            self.client.post(url('/stop', a, b))
            time.sleep(0.05)
            self.assertEqual(len(started), 2)
        # When the job is forgotten, the page after Stop still starts nothing
        with app_config(), self.with_result(UNDECIDED_RESULT) as never:
            self.assertIn('Search again', self.moves(a, b, status=503, stopped='true'))
            never.assert_not_called()

    def test_stop_while_the_page_loads(self):
        a, b = 'K14n22789', reversed_front('K14n22789')
        with app_config(COMPUTE_TIMEOUT=100, COMPUTE_WAIT=60):
            timer = threading.Timer(0.5, self.client.post, args=[url('/stop', a, b)])
            timer.start()
            self.assertIn(f'data-stopped>Stopped. {NOTHING_SHOWN}', self.moves(a, b, status=503))
            timer.join()

    def test_stop_with_wrong_arguments(self):
        for a, b in (('m3_1', ''), ('not-a-link', 'm3_1')):
            response = self.client.post(url('/stop', a, b))
            self.assertEqual((response.status_code, response.location), (303, url('/moves', a, b)))
            self.assertEqual(json.loads(self.client.get(url('/api/progress', a, b)).data),
                             {'computing': False, 'stopped': False})

    def test_after_the_search(self):
        """A search that ends while the page waits: the page asks, loads again and finds the answer."""
        with app_config(COMPUTE_WAIT=0, COMPUTE_TIMEOUT=0):
            status = 202
            for _ in range(200):
                status, html = self.get(url('/moves', 'm3_1', reversed_front('m3_1')))
                if status == 200:
                    break
                time.sleep(0.05)
            self.assertEqual(status, 200)
            self.assertIn(SAME, html)

    # --- Saved answers ---

    def test_saved(self):
        a, b = 'm3_1', reversed_front('m3_1')
        store = APP.config['STORE']
        self.get('/?link=m3_1&auto_dgas=lch')

        def lists():
            found = [json.loads(self.client.get(f'/api/search?q={text}').data)
                     for text in ('', 'm3_1', 'front', 'same')]
            return found, store.count(), store.count(APP.config['CODE_FINGERPRINT']), \
                self.get('/similar?link=m3_1&auto_dgas=lch')

        before = lists()
        self.assertEqual(before[1], 1)
        answers = {pair: self.moves(*pair) for pair in ((a, b), ('m5_2_1', 'm3_1'), ('m3_1', '4_1'))}
        steps = self.client.get(url('/steps', a, b)).data
        self.assertEqual(lists(), before)
        with app_config(STORE=store), mock.patch('legendrian_links.web.app.search_moves') as never:
            for pair, html in answers.items():
                self.assertEqual(self.moves(*pair), html)
            self.assertEqual(self.client.get(url('/steps', a, b)).data, steps)
            # What the sides compute does not count
            html = self.moves('m3_1&auto_dgas=lch', f'{b}&rulings=true&coeff_mod=3')
            self.assertIn(SAME, html)
            self.assertEqual(self.client.get(url('/steps', 'm3_1&auto_dgas=lch', b)).data, steps)
            never.assert_not_called()

    def test_without_a_store(self):
        """The finished search is kept long enough for the link to the steps."""
        with app_config(STORE=ResultStore(None)):
            self.moves('m3_1', reversed_front('m3_1'))
            with mock.patch('legendrian_links.web.app.search_moves') as never:
                self.assertEqual(self.get(url('/steps', 'm3_1', reversed_front('m3_1')))[0], 200)
            never.assert_not_called()

    def test_another_name_for_the_same_plat(self):
        self.moves('m3_1', 'm3_1')
        html = self.moves(TREFOIL, TREFOIL)
        self.assertNotIn('m3_1', html)
        page = self.get(url('/steps', TREFOIL, TREFOIL))[1]
        self.assertNotIn('m3_1', page)
        self.assertIn('<title>The same Legendrian knot: plat 4: 1,1,1 and plat 4: 1,1,1</title>', page)


if __name__ == '__main__':
    unittest.main()
