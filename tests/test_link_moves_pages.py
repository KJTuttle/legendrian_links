"""The search of the web app for moves between two links (link_moves.py), and /moves, /steps, /export.steps and /compare
for links. No value here is printed in a paper."""
import io
import json
import random
import re
import tempfile
import unittest
from contextlib import contextmanager, redirect_stdout
from dataclasses import replace
from functools import cache, partial
from html import unescape
from pathlib import Path
from types import SimpleNamespace
from unittest import mock
from urllib.parse import urlencode

import pytest

import test_move_steps
from legendrian_links import PlatDiagram, link_equivalence
from legendrian_links.aug_sweep import plat_count
from legendrian_links.knot_diagrams import link_grid
from legendrian_links.link_equivalence import (
    LinkComparison,
    LinkReason,
    _components,
    _fitting_orders,
    compare_legendrian_links,
)
from legendrian_links.move_steps import save_steps
from legendrian_links.web import app, jobs, link_moves, moves
from legendrian_links.web.app import APP, request_from, side_args
from legendrian_links.web.arguments import BadRequest
from legendrian_links.web.jobs import ComputationTimeout
from legendrian_links.web.link_moves import (
    LinkMovesResult,
    LinkRound,
    further_stabilizations,
    link_search_code,
    without_code,
)
from legendrian_links.web.moves import MovesResult, search_moves
from legendrian_links.web.store import ResultStore
from test_link_equivalence import ATLAS_PAIRS, diagram, random_link, redrawn
from test_web_features import app_config

HOPF = 'n_strands=4&crossings=1,1'
UNLINK = 'n_strands=6&crossings=1,1,1&orientation_flips=true,true'
FIRST_ROUND_3, SECOND_ROUND_3 = 'n_strands=6&crossings=1,1,1,0', 'n_strands=6&crossings=0,1,2,3,0,3,1,3'
FLIP_0 = '&orientation_flips=true,false'

# (first, second): the components of the second link that are reversed, the component of the second link for each one of
# the first, the round, and the flips of the second link at which the moves end
SAME = {
    (HOPF, 'n_strands=6&crossings=1,0,3,2,3,2,1'): ((0,), (0, 1), 1, [True, False]),
    ('n_strands=6&crossings=3,3,3', UNLINK): ((0,), (1, 0), 1, [False, True]),
    ('n_strands=6&crossings=4,2&orientation_flips=false,false,true', 'n_strands=6&crossings=2,4'):
        ((1,), (0, 2, 1), 1, [False, True, False]),
    ('n_strands=6&crossings=2,4,4', 'n_strands=6&crossings=0,0,4'): ((), (1, 2, 0), 1, [False] * 3),
    ('L7a6_1&reverse_front=true', 'L7a6_1'): ((1,), (1, 0), 1, [False, True]),
    (FIRST_ROUND_3, SECOND_ROUND_3): ((), (0, 1), 3, [False] * 2),
}
UNDECIDED = FIRST_ROUND_3 + FLIP_0, SECOND_ROUND_3 + FLIP_0
JONES = HOPF + ',2' + FLIP_0, 'n_strands=6&crossings=1,4,1,1,0,3,3,2' + FLIP_0
LINEARIZED = 'L6a1_1', 'L6a1_2'
CLASSICAL = 'L6a1_1', HOPF
COMPONENTS = 'm3_1', HOPF
# Component 0 reversed needs grids of size 8, component 1 reversed of size 7, and the two other choices do not fit
SIZES = 'n_strands=6&crossings=4,2,1&orientation_flips=false,true', 'n_strands=6&crossings=0,4,1'

# Names of Python arguments and advice for Python, which no page about moves has
PYTHON_LIMITS = 'max_augmentations', 'max_matrices', 'max_bytes', 'Give a larger'
SAME_TEXT = '<b>These are the same Legendrian link</b>'
DIFFERENT_TEXT = '<b>These are different Legendrian links:</b>'
UNDECIDED_TEXT = ('<b>The search did not decide.</b> It found no moves that join the two links. This does not show '
                  'that they are different: they can be the same or different.')
NOTHING_SHOWN = 'This shows nothing about the links, which can be the same or different.'
OFFER = 'Look for moves that show they are the same Legendrian link, or for a reason why they are different'


def request(text):
    return request_from(side_args(text))


def run(a, b):
    return search_moves((request(a), request(b)))


@cache
def search(a, b):
    return run(a, b)


def hopf(*crossings):
    return f"n_strands=4&crossings={','.join(map(str, crossings))}"


def url(page, a, b, **more):
    return f"{page}?{urlencode({'a': a, 'b': b, **more})}"


def text_of(html):
    """The text of a page or of a part of it, with ^{...} for a raised part and one space for all white space."""
    raised = re.sub('<sup>(.*?)</sup>', r'^{\1}', html)
    return ' '.join(unescape(re.sub('<[^>]*>', ' ' if raised is html else '', raised)).split())


@contextmanager
def size_limit(size):
    """Grids above this size are too large for the search and for the comparison behind it."""
    with mock.patch.object(link_moves, 'MAX_SIZE', size), mock.patch.object(link_equivalence, 'MAX_SIZE', size), \
            mock.patch.object(app, 'MAX_SIZE', size):
        yield


def tries_of(result):
    return [(item.round, item.reversed, item.reason) for item in result.tries]


class TestSearch(unittest.TestCase):

    def test_same(self):
        for (a, b), (choice, order, number, _) in SAME.items():
            with self.subTest(a=a, b=b):
                result = search(a, b)
                self.assertEqual((result.answer, result.reversed, result.order), ('same', choice, order))
                self.assertEqual((result.tries[-1].round, result.tries[-1].reversed), (number, choice))
                self.assertEqual((result.reason, result.left), ('', ()))
                self.assertTrue(result.page)

    def test_steps_of_the_same(self):
        """The steps lead to the plat that the answer names. test_move_steps.py checks each step, for the pair of 7
        crossings here and for the others there."""
        checks = test_move_steps.TestLegendrianLinkSteps()
        for (a, b), (_, order, number, flips) in SAME.items():
            with self.subTest(a=a, b=b):
                first, second = plats(a, b, flips)
                if b == 'L7a6_1':
                    further, grids = link_moves.ROUNDS[number - 1]
                    comparison = compare_legendrian_links(first, second, max_stabilizations=further, max_grids=grids)
                    self.assertEqual(checks.check_link(first, second, comparison)[1], order)
                data = json.loads(re.search(r'<script[^>]*id="data">(.*?)</script>', search(a, b).page, re.S)[1])
                last = data['sections'][-1]['steps'][-1]['after']
                self.assertEqual((tuple(last['X']), tuple(last['O'])), tuple(link_grid(second)))

    def test_numbers(self):
        three = search('n_strands=6&crossings=2,4,4', 'n_strands=6&crossings=0,0,4')
        self.assertEqual((three.first.tb, three.second.tb), ((-1, -2, -3), (-3, -1, -2)))
        result = search(HOPF, 'n_strands=6&crossings=1,0,3,2,3,2,1')
        self.assertEqual((result.first.linking, result.second.linking), (((0, 1, -1),), ((0, 1, 1),)))

    def test_a_choice_that_ends_undecided(self):
        """L7a6_1: the reversal of component 0 alone fits too, and nothing is found for it before the other one."""
        self.assertEqual([item.reversed for item in search('L7a6_1&reverse_front=true', 'L7a6_1').tries],
                         [(), (0,), (1,)])
        self.assertEqual(search('L7a6_1&reverse_front=true', 'L7a6_1').tries[1].answer, 'undecided')

    def test_undecided(self):
        result = search(*UNDECIDED)
        self.assertEqual((result.answer, result.reason, result.reversed, result.order, result.page),
                         ('undecided', 'LIMIT_REACHED', None, None, ''))
        self.assertEqual([item.reversed for item in result.left], [(), (1,)])
        self.assertEqual(tries_of(result), [
            (1, (), 'NO_CHAIN'), (1, (0,), 'CLASSICAL_INVARIANTS'), (1, (1,), 'NO_CHAIN'),
            (1, (0, 1), 'CLASSICAL_INVARIANTS'), (2, (), 'NO_CHAIN'), (2, (1,), 'NO_CHAIN'),
            (3, (), 'LIMIT_REACHED'), (3, (1,), 'LIMIT_REACHED')])

    def test_different(self):
        for pair, reason, n_tries, compared in ((CLASSICAL, 'CLASSICAL_INVARIANTS', 4, None),
                                                (JONES, 'JONES_POLYNOMIALS', 4, ()),
                                                (LINEARIZED, 'LINEARIZED_POLYNOMIALS', 4, ()),
                                                (('m(L7a2)_3', 'm(L7a2)_4'), 'LINEARIZED_POLYNOMIALS', 4, ()),
                                                (COMPONENTS, 'COMPONENTS', 0, None)):
            with self.subTest(pair=pair):
                result = search(*pair)
                self.assertEqual((result.answer, result.reason, len(result.tries)), ('different', reason, n_tries))
                self.assertEqual({item.answer for item in result.tries}, {'different'} if n_tries else set())
                if compared is not None:
                    self.assertEqual(result.compared, compared)
        self.assertEqual([item.reversed for item in search(*JONES).tries if item.reason == 'JONES_POLYNOMIALS'], [()])
        self.assertEqual([item.reversed for item in search(*LINEARIZED).tries
                          if item.reason == 'LINEARIZED_POLYNOMIALS'], [(), (0, 1)])

    def test_values_of_the_polynomials(self):
        self.assertEqual(search(*JONES).jones, (((1, -1), (5, -1)), ((3, -1), (7, -2), (9, 1), (11, -1), (13, 1))))
        first, second = search(*LINEARIZED).polynomials
        shifted = {'q² + 2q + 2 + q⁻²', 'q² + q + 1 + q⁻²'}
        self.assertEqual({s: set(found) for s, found in first.at_shifts},
                         {-3: {'q³ + 3q + q⁻¹ + q⁻³'}, -2: shifted, -1: {'4q + 2q⁻¹'}, 0: shifted})
        self.assertEqual(first.others, ('2q + qˢ(q² + 1) + q⁻ˢ(1 + q⁻²)',))
        self.assertEqual({s: set(found) for s, found in second.at_shifts}, {-1: {'4q + 2q⁻¹'}, 0: {'2q + 4', 'q + 3'}})
        self.assertEqual(second.others, ('2q + 2qˢ + 2q⁻ˢ',))
        self.assertEqual([link.others for link in search('m(L7a2)_3', 'm(L7a2)_4').polynomials], [(), ()])

    def test_one_choice_alone_decides_nothing(self):
        """The Hopf links differ as drawn, by lk, and the pair of the undecided answer differs for two choices."""
        for pair in ((HOPF, 'n_strands=6&crossings=1,0,3,2,3,2,1'), UNDECIDED):
            self.assertIn('different', [item.answer for item in search(*pair).tries])
            self.assertNotEqual(search(*pair).answer, 'different')

    def test_the_first_choice_differs_and_nothing_is_found(self):
        """The pair of the undecided answer with other orientations of the second link. As drawn it differs by its
        numbers, and the choices that fit stay."""
        with mock.patch.object(link_moves, 'ROUNDS', (LinkRound(0, 300),)):
            result = run(UNDECIDED[0], SECOND_ROUND_3)
        self.assertEqual(tries_of(result)[0], (1, (), 'CLASSICAL_INVARIANTS'))
        self.assertEqual((result.answer, [item.reversed for item in result.left]), ('undecided', [(0,), (0, 1)]))

    def test_moves_that_do_not_pass_the_check(self):
        with (mock.patch.object(link_moves, 'check_link_chain', return_value=False) as check,
              self.assertRaisesRegex(RuntimeError, 'did not pass the check')):
            run(HOPF, HOPF)
        check.assert_called_once()

    def test_refused(self):
        handle, seven = f'{HOPF}&num_strands_per_handle=2', 'n_strands=14&crossings='
        for text, reason in ((handle, 'for links in R³, and the {} diagram has 1 1-handle'),
                             (seven, 'at most 6 components, and the {} link has 7')):
            for pair, which in (((text, HOPF), 'first'), ((HOPF, text), 'second'), (('m3_1', text), 'second')):
                with self.subTest(pair=pair), self.assertRaisesRegex(BadRequest, reason.format(which)):
                    run(*pair)

    def test_not_refused(self):
        six = 'n_strands=12&crossings='
        for text in (six, 'm3_1&n_copy=2'):
            result = search(text, text)
            self.assertEqual((result.answer, result.reversed), ('same', ()))
        self.assertEqual(len(search(six, six).order), 6)

    def test_key(self):
        def key(a, b):
            return moves.pair_key(request(a), request(b), 'now')
        self.assertEqual(key(HOPF, HOPF), key(f'{HOPF}&rulings=true', f'{HOPF}&orientation_flips=false,false'))
        texts = [HOPF, HOPF + FLIP_0, f'{HOPF}&orientation_flips=false,true', f'{HOPF}&orientation_flips=true,true']
        self.assertEqual(len({key(a, b) for a in texts for b in texts}), 16)

    def test_as_plain_values(self):
        for pair in (*SAME, UNDECIDED, JONES, LINEARIZED, CLASSICAL, COMPONENTS):
            result = search(*pair)
            self.assertEqual(LinkMovesResult.from_data(json.loads(json.dumps(result.data())), result.page), result)


def plats(a, b, flips):
    """The plats of two sides, made without the web app. flips are the orientations of the second one."""
    first, second = request(a), request(b)
    return [PlatDiagram(req.n_strands, req.crossings, reverse_front=req.reverse_front, orientation_flips=turned,
                        lazy_disks=True)
            for req, turned in ((first, first.orientation_flips), (second, flips))]


class TestGridSize(unittest.TestCase):
    """The limit is for each choice of orientations and each round by itself."""

    def test_sizes(self):
        first, second = map(request, SIZES)
        link = link_moves.link_of(first, 'first')
        self.assertEqual([link_moves.needed_size(link, link_moves.oriented_link(second, choice, 2))
                          for choice in link_moves.orientation_choices(2)], [None, 8, 7, None])

    def test_one_choice_too_large(self):
        """It is left out and not 'different', and the other choices are tried."""
        self.assertEqual(search(*SIZES).reversed, (0,))
        with size_limit(7):
            result = run(*SIZES)
        self.assertEqual([tuple(item) for item in result.too_large][:1], [(1, (0,), 8)])
        self.assertIn((1, (1,)), [(item.round, item.reversed) for item in result.tries])
        self.assertNotIn((0,), [item.reversed for item in result.tries])
        if result.answer == 'same':
            self.assertEqual(result.reversed, (1,))
        else:
            self.assertEqual(result.answer, 'undecided')
            self.assertIn((0,), [item.reversed for item in result.left])

    def test_the_other_choice_is_different(self):
        """The choice that is too large stays, so the answer is not 'different', and the reason is not the size."""
        def answer(first, second, **limits):
            made = compare_legendrian_links(first, second, **limits)
            return made if made.verdict == 'different' else LinkComparison('different', LinkReason.JONES_POLYNOMIALS)
        with size_limit(7), mock.patch.object(link_moves, 'compare_legendrian_links', side_effect=answer):
            result = run(*SIZES)
        self.assertEqual((result.answer, result.reason), ('undecided', 'NO_CHAIN'))
        self.assertEqual([tuple(item) for item in result.left], [((0,), 8)])

    def test_all_choices_too_large(self):
        with size_limit(6):
            result = run(*SIZES)
        self.assertEqual((result.answer, result.reason, result.least_size), ('undecided', 'GRID_TOO_LARGE', 7))
        self.assertEqual([tuple(item) for item in result.too_large],
                         [(1, (0,), 8), (1, (1,), 7), (2, (0,), 8), (2, (1,), 7), (3, (0,), 9), (3, (1,), 8)])
        self.assertEqual({item.reason for item in result.tries}, {'CLASSICAL_INVARIANTS'})

    def same_in_round_1(self, *crossings):
        result = search(hopf(*crossings), hopf(*crossings))
        self.assertEqual((result.answer, result.tries[-1].round, result.too_large), ('same', 1, ()))

    def test_many_crossings(self):
        self.same_in_round_1(0, *[1] * 252)    # size 255
        result = search(hopf(*[1] * 254), hopf(*[1] * 254))
        self.assertEqual((result.answer, result.reason, result.least_size), ('undecided', 'GRID_TOO_LARGE', 256))

    @pytest.mark.slow
    def test_252_crossings(self):
        self.same_in_round_1(*[1] * 252)

    @staticmethod
    @cache
    def undecided(crossings, reasons):
        """An undecided answer with these reasons of the rounds, in the place of a search."""
        def answer(first, second, max_stabilizations, max_grids):
            fits = link_equivalence.needed_size(first, second) is not None
            place = link_moves.ROUNDS.index((max_stabilizations, max_grids))
            return (LinkComparison('undecided', reasons[place]) if fits
                    else LinkComparison('different', LinkReason.CLASSICAL_INVARIANTS))
        with mock.patch.object(link_moves, 'compare_legendrian_links', side_effect=answer):
            return run(hopf(*crossings), hopf(*crossings))

    def test_code_near_the_limit(self):
        """Code only for a search that goes beyond those of the page: with two more stabilizations, or with fewer where
        a search of the page reached its limit."""
        ended, limited = LinkReason.NO_CHAIN, LinkReason.LIMIT_REACHED
        for crossings, size, n_rounds, reasons, most in (
                ([1] * 252, 254, 3, (limited, limited, limited), 1),
                ([1] * 252, 254, 3, (limited, limited, ended), 1),
                ([1] * 252, 254, 3, (ended, ended, limited), 1),
                ([1] * 252, 254, 3, (limited, ended, ended), None),
                ([0] + [1] * 252, 255, 2, (limited, limited, limited), 0),
                ([0] + [1] * 252, 255, 2, (limited, ended, limited), None)):
            with self.subTest(size=size, reasons=reasons):
                found = self.undecided(tuple(crossings), (limited, limited, ended))
                tries = tuple(item if item.answer == 'different' else item._replace(reason=reasons[item.round - 1].name)
                              for item in found.tries)
                result = replace(found, tries=tries, reason=link_moves._undecided_reason(tries))
                self.assertEqual(result.reason, 'LIMIT_REACHED' if limited in reasons[:n_rounds] else 'NO_CHAIN')
                self.assertEqual({item.size for item in result.left}, {size})
                self.assertEqual({item.round for item in result.tries if item.answer == 'undecided'},
                                 set(range(1, n_rounds + 1)))
                self.assertEqual({(item.round, item.size) for item in result.too_large},
                                 {(3, 256)} if n_rounds == 2 else set())
                self.assertEqual({further_stabilizations(result, item) for item in result.left}, {most})
                code = link_search_code(request(hopf(*crossings)), request(hopf(*crossings)), result)
                if most is None:
                    self.assertEqual((code, without_code(result)), ('', tuple(item.reversed for item in result.left)))
                else:
                    self.assertIn(f'], {most}),', code)
                    self.assertEqual(without_code(result), ())


@mock.patch.object(link_moves, 'ROUNDS', (LinkRound(0, 100), LinkRound(1, 200)))
class TestRandomLinks(unittest.TestCase):

    @staticmethod
    def args(plat, rng=None):
        """The arguments of a plat, with random orientations if rng is given."""
        flips = [rng.random() < 0.5 for _ in plat.knots] if rng else plat.orientation_flips[:len(plat.knots)]
        crossings = ','.join(str(crossing) for crossing in plat.front_crossings)
        return (f'n_strands={plat.n_strands}&crossings={crossings}'
                f"&orientation_flips={','.join(str(flip).lower() for flip in flips)}")

    def test_no_choice_changes_whether_they_differ(self):
        self.check_choices(4)

    @pytest.mark.slow
    def test_no_choice_changes_whether_more_pairs_differ(self):
        self.check_choices(40)

    def check_choices(self, n_pairs):
        """Other orientations of each link, and the two links exchanged. Besides the numbers, one reason at most."""
        rng, answers = random.Random(77), []
        links = [random_link(rng, 2 + k % 2, (4, 6), (2, 6)) for k in range(24)]
        pairs = [(self.args(p, rng), self.args(q, rng)) for i, p in enumerate(links) for q in links[:i]
                 if sorted(k['tb'] for k in p.knots) == sorted(k['tb'] for k in q.knots)][:n_pairs]
        for a, b in (*pairs, LINEARIZED, JONES):
            with self.subTest(a=a, b=b):
                first, second = map(request, (a, b))
                n = len(link_moves.link_of(first, 'first').knots)
                turned = [replace(req, orientation_flips=[rng.random() < 0.5 for _ in range(n)])
                          for req in (first, second)]
                results = [search_moves(pair) for pair in (
                    (first, second), (turned[0], second), (first, turned[1]), (second, first))]
                self.assertEqual(len({result.answer == 'different' for result in results}), 1)
                for result in results:
                    reasons = {item.reason for item in result.tries if item.answer == 'different'}
                    self.assertLessEqual(len(reasons - {'CLASSICAL_INVARIANTS'}), 1)
                answers.append((results[0].answer, results[0].reason))
        self.assertGreater(len(set(answers)), 3)

    def test_two_drawings_of_one_link(self):
        """Never 'different', and the order of a 'same' is one that tb, rot and the linking numbers allow."""
        rng, n_same, n_turned = random.Random(5), 0, 0
        for k in range(12):
            first = random_link(rng, 2 + k % 2, (4, 6), (2, 6))
            grid = diagram(redrawn(link_grid(first), rng, 1, 8))
            other = PlatDiagram.from_grid(grid=grid.components, lazy_disks=True)
            pair = request(self.args(first)), request(self.args(other, rng))
            with self.subTest(pair=pair):
                result = search_moves(pair)
                self.assertNotEqual(result.answer, 'different')
                if result.answer == 'same':
                    second = link_moves.oriented_link(pair[1], result.reversed, len(first.knots))
                    self.assertIn(result.order, _fitting_orders(*(_components(p.to_grid()) for p in (first, second))))
                    n_same += 1
                    n_turned += bool(result.reversed)
        self.assertGreater(n_same, 5)
        self.assertGreater(n_turned, 1)


@pytest.mark.slow
@pytest.mark.parametrize(('a', 'b'), [pair[:2] for pair in ATLAS_PAIRS if pair[2] == 'differ'])
def test_atlas_pairs(a, b):
    result = search(a, b)
    assert (result.answer, result.reason) == ('different', 'LINEARIZED_POLYNOMIALS')


class TestPages(unittest.TestCase):

    def setUp(self):
        self.client = APP.test_client()
        # Without a limit the search runs in this process, where the tests can replace parts of it
        config = app_config(COMPUTE_TIMEOUT=0, COMPUTE_WAIT=600)
        config.__enter__()
        self.addCleanup(config.__exit__, None, None, None)
        # The searches of the other tests need not run again
        searching = mock.patch('legendrian_links.web.app.search_moves', side_effect=self.answer)
        self.search = searching.start()
        self.addCleanup(searching.stop)
        self.known = {(request(a), request(b)).__repr__(): (a, b) for a, b in (
            *SAME, UNDECIDED, JONES, LINEARIZED, CLASSICAL, COMPONENTS, ('m(L7a2)_3', 'm(L7a2)_4'), SIZES)}

    def answer(self, pair):
        known = self.known.get(repr(pair))
        return search(*known) if known else search_moves(pair)

    def get(self, address):
        response = self.client.get(address)
        return response.status_code, ' '.join(response.get_data(as_text=True).split())

    def moves(self, a, b, status=200, **more):
        got, html = self.get(url('/moves', a, b, **more))
        self.assertEqual(got, status, html)
        return html

    def test_same(self):
        named = {(0,): 'component 0 of the second one is', (1,): 'component 1 of the second one is'}
        for (a, b), (choice, order, _, flips) in SAME.items():
            with self.subTest(a=a, b=b):
                html = self.moves(a, b)
                if choice:
                    self.assertIn(f'{SAME_TEXT} after {named[choice]} reversed. The program found moves', html)
                    link = re.search(r'The moves end at <a href="/\?([^"]*)">the second link with these', html)[1]
                    self.assertEqual(request(unescape(link)).orientation_flips, flips)
                    self.assertEqual(replace(request(unescape(link)), orientation_flips=None),
                                     replace(request(b), orientation_flips=None))
                    self.assertIn(f"<code>orientation_flips={','.join(str(flip).lower() for flip in flips)}</code>",
                                  html)
                else:
                    self.assertIn(f'{SAME_TEXT} as they are drawn, with their orientations.', html)
                    self.assertNotIn('The moves end at', html)
                self.assertEqual([tuple(map(int, found)) for found in re.findall(
                    r'component (\d) of the first link becomes component (\d) of the second one', html)],
                    list(enumerate(order)))
                for page in ('/steps', '/export.steps'):
                    self.assertIn(f'href="{url(page, a, b).replace("&", "&amp;")}"', html)
                for text in (UNDECIDED_TEXT, DIFFERENT_TEXT, 'knots', 'python-code'):
                    self.assertNotIn(text, html.replace('knots 0, 1 reversed', ''))

    def test_components_of_the_drawings(self):
        """The colours below a drawing are those of its components, in the order of their numbers."""
        html = self.moves('n_strands=6&crossings=2,4,4', 'n_strands=6&crossings=0,0,4')
        found = re.findall(r'<img src="([^"]*)".*?<p class="hint">The components in this drawing: (.*?)\. Their', html)
        self.assertEqual(len(found), 2)
        for source, key in found:
            drawing = self.client.get(unescape(source)).get_data(as_text=True)
            colors = re.findall(r'color: (rgb\([^)]*\))" aria-hidden="true">●</span>&nbsp;(\d)', key)
            self.assertEqual([number for _, number in colors], ['0', '1', '2'])
            arrows = re.findall(r'class="orientation-arrow"[^>]*fill="(rgb\([^)]*\))"', drawing)
            self.assertEqual([color.replace(' ', '') for color, _ in colors],
                             [color.replace(' ', '') for color in arrows])

    def test_different(self):
        html = self.moves(*COMPONENTS)
        self.assertIn(f'{DIFFERENT_TEXT} the first one has 1 component, and the second one has 2 components.', html)
        html = self.moves(*CLASSICAL)
        self.assertIn(f'{DIFFERENT_TEXT} no order of the components and no choice of orientations makes tb, rot and '
                      'the linking numbers lk agree.', html)
        rows = [re.findall('<td>(.*?)</td>', row) for row in re.findall('<tr>(.*?)</tr>', html)]
        self.assertEqual(rows[1:], [['Component 0', 'tb = -1, rot = 0', 'tb = -1, rot = 0'],
                                    ['Component 1', 'tb = -1, rot = 0', 'tb = -1, rot = 0'], ['lk(0, 1)', '2', '-1']])
        html = self.moves(*JONES)
        self.assertIn('their Jones polynomials differ, so they are different even as smooth links, however they are '
                      'oriented. The first one, as drawn, has −t^{1/2} − t^{5/2}, and the second one, as drawn, has '
                      '−t^{3/2} − 2t^{7/2} + t^{9/2} − t^{11/2} + t^{13/2}.', text_of(html))
        for pair in (COMPONENTS, CLASSICAL, JONES, LINEARIZED):
            html = self.moves(*pair)
            for text in (SAME_TEXT, UNDECIDED_TEXT, '/steps?', 'python-code'):
                self.assertNotIn(text, html)

    def test_numbers_of_every_component(self):
        """The table has tb and rot of each component as drawn, and lk of each two."""
        a, b = 'n_strands=6&crossings=2,4,4', 'n_strands=6&crossings=2,4'
        html = self.moves(a, b)
        rows = [re.findall('<td>(.*?)</td>', row) for row in re.findall('<tr>(.*?)</tr>', html)][1:]
        numbers = [plats(text, text, None)[0] for text in (a, b)]
        self.assertEqual(rows[:3], [[f'Component {k}', *(f"tb = {p.knots[k]['tb']}, rot = {p.knots[k]['rot']}"
                                                         for p in numbers)] for k in range(3)])
        self.assertEqual(rows[3:], [[f'lk({i}, {j})', *(str(p.linking_matrix[i, j]) for p in numbers)]
                                    for i, j in ((0, 1), (0, 2), (1, 2))])

    def test_different_by_linearized_polynomials(self):
        html = self.moves(*LINEARIZED)
        self.assertIn(f'{DIFFERENT_TEXT} their linearized polynomials over Z/2 differ, whatever the orientations are.',
                      html)
        self.assertIn('No shift of the second link makes all of them agree.', html)
        lists = [re.findall('<li>(.*?)</li>', part) for part in re.findall('<ul>(.*?)</ul>', html)]
        self.assertEqual([[text_of(item) for item in items] for items in lists][1],
                         ['s = -1: 4q + 2q⁻¹', 's = 0: q + 3, 2q + 4', 'every other s: 2q + 2qˢ + 2q⁻ˢ'])
        self.assertEqual(self.moves('m(L7a2)_3', 'm(L7a2)_4').count('every other s: no augmentations'), 2)

    def test_undecided(self):
        html = self.moves(*UNDECIDED)
        self.assertIn(UNDECIDED_TEXT, html)
        self.assertIn('A search stopped at its limit, and a larger search in Python may find moves.', html)
        self.assertIn('These choices of orientations of the second link are still open: as drawn; with component 1 '
                      'reversed.', html)
        self.assertIn('The linearized polynomials were not compared: a component has a rotation number other than 0.',
                      html)
        for text in (SAME_TEXT, DIFFERENT_TEXT, '/steps?', 'not Legendrian isotopic', 'knots', 'were left out'):
            self.assertNotIn(text, html)

    def test_too_many_terms(self):
        """The page gives the two numbers and no advice for Python. The text of the comparison in Python stays."""
        html = self.moves(hopf(*[1] * 20), hopf(*[1] * 20))
        self.assertIn(SAME_TEXT, html)
        comparison = compare_legendrian_links(*[PlatDiagram(4, [1] * 20, lazy_disks=True) for _ in range(2)])
        (step, why), = comparison.left_out
        terms, limit = map(int, re.search(r'would reach (\d+) terms, more than max_terms = (\d+)\. Give a larger '
                                          'max_terms if the computer has the memory', why).groups())
        self.assertEqual((step, comparison.too_many_terms, limit), ('linearized polynomials', (terms, limit), 10_000))
        self.assertIn('<p>The linearized polynomials were not compared: the differential would need at least '
                      f'{terms:,} terms, more than the limit of 10,000.</p>', html)
        for text in ('max_terms', 'memory', *PYTHON_LIMITS, 'front crossing'):
            self.assertNotIn(text, html)

    def test_too_many_augmentations(self):
        """The page gives the number, the shift and the limit. The text of the comparison in Python stays."""
        pair = hopf(*[1] * 14), hopf(*[1] * 14)
        html = self.moves(*pair)
        self.assertIn(SAME_TEXT, html)
        self.assertIn('<p>The linearized polynomials were not compared: a link has 10,923 augmentations at the shift '
                      '-1, more than the limit of 10,000.</p>', html)
        _, steps = self.get(url('/steps', *pair))
        for text in PYTHON_LIMITS:
            self.assertNotIn(text, html + steps)
        comparison = compare_legendrian_links(*[PlatDiagram(4, [1] * 14, lazy_disks=True) for _ in range(2)])
        self.assertEqual(comparison.left_out, (('linearized polynomials',
                         'The link has 10923 augmentations at the shift -1, more than max_augmentations = 10000'),))

    def test_too_much_memory_to_count(self):
        """At the two limits of the count, which are lower here, the page says only that it needs too much memory."""
        for limit in ('max_matrices', 'max_bytes'):
            count = partial(plat_count, **{limit: 1})
            with self.subTest(limit=limit), app_config(COMPUTE_TIMEOUT=0, COMPUTE_WAIT=600, STORE=ResultStore(None)), \
                    mock.patch('legendrian_links.link_polynomials.plat_count', side_effect=count) as counted:
                html = self.moves(HOPF, HOPF)
                counted.assert_called()
                found = compare_legendrian_links(*[PlatDiagram(4, [1, 1], lazy_disks=True) for _ in range(2)])
                self.assertEqual(found.polynomials_limit, limit)
                self.assertIn(f'more than {limit} = 1', found.left_out[0].why)
            self.assertIn(SAME_TEXT, html)
            self.assertIn('<p>The linearized polynomials were not compared: counting the augmentations would need too '
                          'much memory.</p>', html)
            for text in (*PYTHON_LIMITS, 'front crossing', 'matrices', 'bytes'):
                self.assertNotIn(text, html)

    def test_a_limit_without_a_text(self):
        comparison = SimpleNamespace(polynomials_limit='max_rows', too_many_terms=None, too_many_augmentations=None)
        with self.assertRaisesRegex(RuntimeError, 'no text for the limit max_rows'):
            link_moves.page_left_out(comparison)

    def test_python_code(self):
        """The code runs, here with smaller limits, and has the two links with the orientations that are left."""
        page = self.client.get(url('/moves', *UNDECIDED)).get_data(as_text=True)
        code = unescape(re.search('id="python-code">(.*?)</code>', page, re.S)[1])
        self.assertIn('    ([True, False], 2),\n    ([True, True], 2),\n]', code)
        self.assertIn('max_grids=1_000_000)', code)
        names, output = {}, io.StringIO()
        with redirect_stdout(output):
            exec(code.replace(', 2),', ', 0),').replace('1_000_000', '20_000'), names)
        self.assertEqual(output.getvalue(), '[True, False] undecided LinkReason.NO_CHAIN\n'
                                            '[True, True] undecided LinkReason.NO_CHAIN\n')
        first, second = plats(*UNDECIDED, [True, True])
        self.assertEqual((link_grid(names['first']), link_grid(names['second'])), (link_grid(first), link_grid(second)))
        # It stops at the first 'same'
        made = SimpleNamespace(verdict='same', reason='found')
        with mock.patch.object(link_equivalence, 'compare_legendrian_links', return_value=made) as compare, \
                redirect_stdout(io.StringIO()):
            exec(code, {})
        compare.assert_called_once()

    def test_grids_that_are_too_large(self):
        html = self.moves(hopf(*[1] * 254), hopf(*[1] * 254))
        self.assertIn('<b>The search did not decide.</b> The grids are too large for it, so the program did not look '
                      f'for moves. {NOTHING_SHOWN}</p> <p>The search would need grids of size 256, and it takes grids '
                      'up to size 255.</p>', html)
        for text in (UNDECIDED_TEXT, SAME_TEXT, DIFFERENT_TEXT, 'python-code', 'Python', '/steps?'):
            self.assertNotIn(text, html)

    def test_rounds_that_were_left_out(self):
        near = TestGridSize()
        ended, limited = LinkReason.NO_CHAIN, LinkReason.LIMIT_REACHED
        text = hopf(0, *[1] * 252)
        found = near.undecided((0, *[1] * 252), (limited, limited, ended))
        for reason, code in ((limited, True), (ended, False)):
            result = replace(found, reason=reason.name, tries=tuple(
                item if item.answer == 'different' else item._replace(reason=reason.name) for item in found.tries))
            with self.subTest(reason=reason), app_config(COMPUTE_TIMEOUT=0, COMPUTE_WAIT=600), \
                    mock.patch('legendrian_links.web.app.search_moves', return_value=result):
                html = self.moves(text, text)
                self.assertIn(UNDECIDED_TEXT, html)
                self.assertIn('These searches were left out, since a grid could grow above size 255: round 3 with the '
                              'second link as drawn (size 256)', html)
                self.assertEqual('id="python-code"' in html, code)
                self.assertEqual('There is no Python code for a larger search here. To search further, grids above '
                                 'size 255 could be needed, which the program does not take.' in html, not code)

    def test_offer(self):
        two = 'm3_1&n_copy=2&rulings=true'
        for a, b, offered in ((two, two, True), LINEARIZED + (True,), (HOPF, HOPF, True),
                              (HOPF, 'm3_1', False), CLASSICAL + (False,),
                              ('n_strands=12&crossings=', 'n_strands=12&crossings=', True),
                              ('n_strands=14&crossings=', 'n_strands=14&crossings=', False),
                              (f'{HOPF}&num_strands_per_handle=2', f'{HOPF}&num_strands_per_handle=2', False)):
            with self.subTest(a=a, b=b):
                _, html = self.get(url('/compare', a, b))
                self.assertEqual(OFFER in html, offered)
                self.assertNotIn('the same Legendrian knot', html)
                self.assertEqual(f'<a href="{url("/moves", a, b).replace("&", "&amp;")}">' in html, offered)

    def test_refused(self):
        for text, reason in (('n_strands=14&crossings=', 'takes links with at most 6 components, and the second link '
                              'has 7'), (f'{HOPF}&num_strands_per_handle=2', 'is for links in R³, and the second')):
            html = self.moves(HOPF, text, status=400)
            self.assertIn(reason, html)
            self.assertEqual(self.client.get(url('/steps', HOPF, text)).status_code, 302)
        self.search.assert_not_called()

    def test_steps(self):
        """The page is that of save_steps for the two plats, with a title that names them."""
        for pair, title in (
                (('n_strands=6&crossings=3,3,3', UNLINK), 'The same Legendrian link: plat 6: 3,3,3 and plat 6: 1,1,1 · '
                 'knots 0, 1 reversed, with component 0 of the second one reversed'),
                (('L7a6_1&reverse_front=true', 'L7a6_1'), 'The same Legendrian link: L7a6_1 · front reversed and '
                 'L7a6_1, with component 1 of the second one reversed')):
            with self.subTest(pair=pair), tempfile.TemporaryDirectory() as folder:
                first, second = plats(*pair, SAME[pair][3])
                path = save_steps(Path(folder) / 'steps.html', first, second, compare_legendrian_links(
                    first, second, max_stabilizations=0, max_grids=20_000), title=title)
                response = self.client.get(url('/steps', *pair))
                self.assertEqual((response.status_code, response.mimetype), (200, 'text/html'))
                self.assertEqual(response.data, path.read_bytes())
                exported = self.client.get(url('/export.steps', *pair))
                self.assertEqual(exported.data, response.data)
                self.assertRegex(exported.headers['Content-Disposition'], r'^attachment; filename="moves_.*\.html"$')

    def test_steps_lead_to_moves(self):
        for pair in (UNDECIDED, LINEARIZED, COMPONENTS):
            for page in ('/steps', '/export.steps'):
                response = self.client.get(url(page, *pair))
                self.assertEqual((response.status_code, response.location), (302, url('/moves', *pair)))

    def test_both_kinds_of_results_in_the_store(self):
        """After the job is gone, the answers for knots and for links come from the store, each as its own kind."""
        knots = 'm3_1', 'm3_1&reverse_front=true'
        kinds = {knots: MovesResult, **dict.fromkeys(
            (UNDECIDED, JONES, LINEARIZED, CLASSICAL, COMPONENTS, *list(SAME)[:2]), LinkMovesResult)}
        store = APP.config['STORE']
        html = {pair: self.moves(*pair) for pair in kinds}
        steps = {pair: self.client.get(url('/steps', *pair)).data for pair in kinds}
        self.search.reset_mock()
        with app_config(STORE=store):
            for pair, kind in kinds.items():
                with self.subTest(pair=pair):
                    result = app.get_moves(tuple(map(request, pair))).result
                    self.assertIs(type(result), kind)
                    self.assertEqual(result, run(*knots) if pair == knots else search(*pair))
                    self.assertEqual(self.moves(*pair), html[pair])
                    self.assertEqual(self.client.get(url('/steps', *pair)).data, steps[pair])
        self.search.assert_not_called()

    def test_without_a_store(self):
        pair = next(iter(SAME))
        with app_config(STORE=ResultStore(None)):
            self.moves(*pair)
            self.search.reset_mock()
            self.assertEqual(self.get(url('/steps', *pair))[0], 200)
        self.search.assert_not_called()

    def test_failures(self):
        for error, status, text in ((ComputationTimeout(5), 503, 'stopped after 5 seconds, the time limit'),
                                    (RuntimeError('no check'), 500, 'The search failed: RuntimeError')):
            with (self.subTest(error=error), app_config(COMPUTE_TIMEOUT=5, COMPUTE_MEMORY_MB=1024),
                  mock.patch.object(jobs, 'run_with_timeout', side_effect=error)):
                html = self.moves(HOPF, HOPF, status=status)
                self.assertIn(text, html)
                self.assertIn(NOTHING_SHOWN, html)
                for other in (SAME_TEXT, DIFFERENT_TEXT, 'did not decide'):
                    self.assertNotIn(other, html)
                code = APP.config['CODE_FINGERPRINT']
                self.assertIsNone(APP.config['STORE'].get_pair(moves.pair_key(request(HOPF), request(HOPF), code)))

    def test_stop_and_progress(self):
        def wait(func, arg, timeout, memory_mb, stop):
            self.assertTrue(stop.wait(60))
            raise jobs.ComputationStopped

        with (app_config(COMPUTE_TIMEOUT=60, COMPUTE_WAIT=0), mock.patch.object(jobs, 'run_with_timeout', wait)):
            html = self.moves(HOPF, HOPF, status=202)
            self.assertIn('Still running the search for moves between plat 4: 1,1 and plat 4: 1,1', html)
            self.assertIn(f'data-when-stopped="Stopped. {NOTHING_SHOWN}"', html)
            self.assertTrue(json.loads(self.client.get(url('/api/progress', HOPF, HOPF)).data)['computing'])
            response = self.client.post(url('/stop', HOPF, HOPF))
            self.assertEqual(response.location, url('/moves', HOPF, HOPF, stopped='true'))
            self.assertIn(f'data-stopped>Stopped. {NOTHING_SHOWN}', self.moves(HOPF, HOPF, status=503, stopped='true'))

    def test_child_process(self):
        with mock.patch('legendrian_links.web.app.search_moves', search_moves), app_config(COMPUTE_TIMEOUT=300):
            self.assertIn(SAME_TEXT, self.moves(HOPF, HOPF))


if __name__ == '__main__':
    unittest.main()
