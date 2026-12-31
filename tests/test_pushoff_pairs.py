"""The comparison of the transverse pushoffs of two knots in the web app: web/pushoff_pairs.py, the pages /transverse,
/transverse_steps and /export.transverse_steps, and the link on /compare.

G1 and G2 are the grids of the first pair of m(7_2) in the table of L. Ng, "Combinatorial knot contact homology and
transverse knots", arXiv:1010.0451v2, p. 31, with its numbers 0 and 5. A and B with orientation_flips=true have the
transverse knots of the first row of Table III of J. Birman and W. Menasco, arXiv:0802.1072v2, with sl = -1. The other
values come from transverse.compare_transverse_knots."""
import inspect
import json
import random
import re
import unittest
from html import unescape
from unittest import mock
from urllib.parse import parse_qsl, urlencode

import pytest

from legendrian_links.move_steps import steps_page
from legendrian_links.transverse import Braid, check_braid_moves, compare_transverse_knots, same_braid
from legendrian_links.web import jobs, pushoff_pairs
from legendrian_links.web.app import APP, cached_no_pushoff, request_from, side_args
from legendrian_links.web.arguments import BadRequest
from legendrian_links.web.compute import MAX_ALEXANDER_GRID, MAX_PUSHOFF_GRID, build_plat
from legendrian_links.web.jobs import ComputationOutOfMemory, ComputationTimeout
from legendrian_links.web.moves import pair_key
from legendrian_links.web.pushoff_pairs import (
    N_COMPARISON_NUMBERS,
    PushoffComparison,
    compare_pushoffs,
    pushoff_pair_key,
    pushoff_side,
    steps_filename,
)
from test_pushoff_web import alexander_of_braid, braids, random_knots
from test_web_features import app_config

STAR = '&orientation_flips=true'
G1 = 'grid_x=6,4,9,8,1,7,3,2,5&grid_o=9,8,7,5,6,2,1,4,3'
G2 = 'grid_x=6,4,9,8,2,7,1,5,3&grid_o=9,8,7,5,6,3,4,2,1'
A = 'n_strands=8&crossings=1,1,3,4,2,3,1,5,3,1,1,5,4,6,5,3'
B = 'n_strands=8&crossings=1,1,1,5,6,4,5,3,4,2,3,5,1,3,1,5,4,6,5,3'
C = 'n_strands=8&crossings=5,3,5,1,6,4,3,5,2,4,3,5,1,4,6,2,3,6,5,4,2,4,4,3'
D = 'n_strands=10&crossings=5,7,5,3,1,6,7,4,3,8,5,2,4,6,8,3,5,1,4,8,7,6,6,5'
STABILIZED_TREFOIL = 'n_strands=4&crossings=0,1,1,1'
STABILIZED_UNKNOT = 'n_strands=4&crossings=0,1'
UNKNOT = 'n_strands=2&crossings='
CHEKANOV = ('n_strands=6&crossings=1,2,0,2,0,1,3,4,2,3,3,1', 'n_strands=4&crossings=1,2,0,2,0,1,1,0,2,2,1')
LEFT_OUT = 'K13n579', f'K13n4514{STAR}'
SIZE_41 = f"n_strands=4&crossings={','.join(['1'] * 39)}"
TWO_COMPONENTS = 'm3_1&n_copy=2'
ONE_HANDLE = 'n_strands=4&crossings=1,1,1&num_strands_per_handle=2'

NUMBERS = {'place': (3, 2, 1), 'numbers': (0, 5)}
# For each pair: sl of both sides, the verdict, the reason, and what it rests on
ANSWERS = {
    (G1, G2): ((1, 1), 'different', 'AUGMENTATION_NUMBER', NUMBERS),
    (G1, G2 + STAR): ((1, 1), 'different', 'AUGMENTATION_NUMBER', NUMBERS),
    (G1 + STAR, G2): ((1, 1), 'same', 'BRAID_MOVES', {}),
    (G1 + STAR, G2 + STAR): ((1, 1), 'same', 'CONJUGATE_BRAIDS', {}),
    # By hand: the second knot has tb = 0 and rot = -1 as drawn. It is a negative stabilization of the first one
    ('m3_1', STABILIZED_TREFOIL): ((1, 1), 'same', 'BRAID_MOVES', {}),
    ('m3_1', STABILIZED_TREFOIL + STAR): ((1, -1), 'different', 'SELF_LINKING', {}),
    ('m3_1', 'm5_2_1'): ((1, 1), 'different', 'ALEXANDER_POLYNOMIAL',
                         {'polynomials': ('1 - t + t^2', '2 - 3t + 2t^2')}),
    (A + STAR, B + STAR): ((-1, -1), 'different', 'NEGATIVE_FLYPE', {'flype': (3, -2, 2, -1)}),
    (A, B): ((-3, -3), 'undecided', 'NO_DIFFERENCE', {}),
    (C, D): ((-3, -3), 'different', 'KNOT_TYPES', {}),
    (STABILIZED_UNKNOT, UNKNOT): ((-1, -1), 'same', 'CONJUGATE_BRAIDS', {}),
}
# Some shortened braids, by the knot and whether it is reversed
BRAIDS = {
    (STABILIZED_UNKNOT, False): (1, []),
    (UNKNOT, False): (1, []),
    ('m3_1', False): (3, [1, 2, 1, 2]),
    ('m5_2_1', False): (3, [1, -2, 1, 2, 2, 2]),
    (G1, False): (4, [3, 3, 2, 1, 1, 2, 3, -2, -1]),
    (G2, False): (4, [3, 3, 1, 2, -1, 2, 3, -2, 1]),
    (G1, True): (5, [4, 1, 2, 1, 2, 3, -2, 3, 4, -3]),
    (G2, True): (5, [2, 3, 4, 1, 2, 2, 3, 4, 1, -2, -1, -3]),
}
PICKED, OTHER = 'with the orientation that the app picks', 'with the other orientation (orientation_flips=true)'
STEPS = {'CONJUGATE_BRAIDS', 'BRAID_MOVES', 'NEGATIVE_FLYPE'}


def requests(pair):
    """The checked requests of the two sides, as the page reads them."""
    first, second = (request_from(side_args(text)) for text in pair)
    return first, second


def braids_of(answer):
    return [(braid['n_strands'], braid['word']) for braid in answer.braids]


class TestComparison(unittest.TestCase):

    def check(self, pair, sl, verdict, reason, rests_on, left_out=0):
        answer = compare_pushoffs(requests(pair))
        self.assertEqual((answer.verdict, answer.reason, answer.left_out), (verdict, reason, left_out))
        self.assertEqual(tuple(braid['self_linking'] for braid in answer.braids), sl)
        given = {name: getattr(answer, name) for name in ('polynomials', 'place', 'numbers', 'flype')}
        self.assertEqual({name: value for name, value in given.items() if value is not None}, rests_on)
        self.assertEqual(bool(answer.page), reason in STEPS)
        self.assertEqual(PushoffComparison.from_data(answer.data(), answer.page), answer)
        return answer

    def test_answers(self):
        """All but A and B, which take long. TestPage has them."""
        for pair, (sl, verdict, reason, rests_on) in ANSWERS.items():
            if pair == (A, B):
                continue
            with self.subTest(pair=pair):
                answer = self.check(pair, sl, verdict, reason, rests_on)
                for text, braid in zip(pair, braids_of(answer), strict=True):
                    known = BRAIDS.get((text.removesuffix(STAR), text.endswith(STAR)))
                    self.assertIn(known, (None, braid))

    def test_chekanov(self):
        """The pushoffs of Chekanov's two knots are the same for all four choices of orientations."""
        first, second = CHEKANOV
        for pair in ((first, second), (first, second + STAR), (first + STAR, second), (first + STAR, second + STAR)):
            answer = compare_pushoffs(requests(pair))
            self.assertEqual([answer.verdict, *(braid['self_linking'] for braid in answer.braids)], ['same', 1, 1])

    def test_exchanged_sides(self):
        for pair, (sl, verdict, reason, rests_on) in ANSWERS.items():
            if pair in ((A, B), (A + STAR, B + STAR)):
                continue
            with self.subTest(pair=pair):
                exchanged = {name: value if name == 'place' else value[::-1] for name, value in rests_on.items()}
                self.check(pair[::-1], sl[::-1], verdict, reason, exchanged)

    def test_exchanged_flype(self):
        """Exchanging the sides exchanges u and w."""
        self.check((B + STAR, A + STAR), (-1, -1), 'different', 'NEGATIVE_FLYPE', {'flype': (2, -2, 3, -1)})

    def test_flype_and_its_braids(self):
        """The two braids of a negative flype are conjugate to the ones that its exponents name, in this order."""
        answer = compare_pushoffs(requests((A + STAR, B + STAR)))
        u, v, w, e = answer.flype
        for braid, (first, second) in zip(answer.braids, ((u, w), (w, u)), strict=True):
            word = [sign * k for k, power in ((1, first), (2, v), (1, second), (2, e))
                    for sign in [1 if power > 0 else -1] * abs(power)]
            result = compare_transverse_knots(Braid(3, tuple(word)), Braid(3, tuple(braid['word'])))
            self.assertEqual(result.reason.name, 'CONJUGATE_BRAIDS')
            conjugacy = result.conjugacy
            by = conjugacy.by.word
            inverse = tuple(-k for k in reversed(by))
            self.assertTrue(same_braid(Braid(3, inverse + conjugacy.first.word + by), conjugacy.second))

    @pytest.mark.slow
    def test_numbers_left_out(self):
        self.check(LEFT_OUT, (-1, -1), 'undecided', 'NO_DIFFERENCE', {}, left_out=4)

    def test_defaults(self):
        """The numbers that an answer counts are those of the default primes, and every knot that has a braid here has
        its Alexander polynomial too, so that step 2 is never left out."""
        primes = inspect.signature(compare_transverse_knots).parameters['primes'].default
        self.assertEqual(N_COMPARISON_NUMBERS, sum((p - 1) ** 2 for p in primes))
        self.assertGreaterEqual(MAX_ALEXANDER_GRID, MAX_PUSHOFF_GRID)

    def test_a_braid_with_another_number_is_an_error(self):
        side = pushoff_side(requests(('m3_1', 'm3_1'))[0])
        with mock.patch.object(pushoff_pairs, 'transverse_pushoff', return_value=Braid(1, ())), \
                self.assertRaisesRegex(RuntimeError, 'has sl = -1, but tb - rot = 1'):
            pushoff_pairs.pushoff_braid(side)


class TestSides(unittest.TestCase):

    def test_orientations(self):
        for flips, numbers, words in (('', (0, -1, 1), PICKED), ('&orientation_flips=false', (0, -1, 1), PICKED),
                                      (STAR, (0, 1, -1), OTHER)):
            side = pushoff_side(request_from(side_args(STABILIZED_TREFOIL + flips)))
            self.assertEqual((side.tb, side.rot, side.self_linking), numbers)
            self.assertEqual((side.label, side.orientation), ('plat 4: 0,1,1,1', words))

    def test_refused(self):
        for text, reason in ((TWO_COMPONENTS, 'has 2 components'), (TWO_COMPONENTS + STAR, 'has 2 components'),
                             (ONE_HANDLE, 'has 1-handles'), (SIZE_41, 'has size 41'),
                             ('m3_1&orientation_flips=true,false', 'orientation_flips gives 2 values, but the link'),
                             ('m3_1&orientation_flips=false,true', 'orientation_flips gives 2 values, but the link')):
            with self.subTest(text=text), self.assertRaisesRegex(BadRequest, reason):
                pushoff_side(request_from(side_args(text)))

    def test_key(self):
        def key(first, second, code='now'):
            return pushoff_pair_key(requests((first, second)), code)

        first = key(G1, G2)
        for more in ('&auto_dgas=lch,rsft', '&coeff_mod=0', '&rulings=true', '&orientation_flips=false'):
            self.assertEqual({key(G1 + more, G2), key(G1, G2 + more)}, {first})
        others = [key(G1 + STAR, G2), key(G1, G2 + STAR), key(G1 + STAR, G2 + STAR), key(G2, G1), key(G1, G1),
                  key(G1 + '&reverse_front=true', G2), key(G1, G2, code='later'), pair_key(*requests((G1, G2)), 'now')]
        self.assertEqual(len({first, *others}), len(others) + 1)

    def test_filename(self):
        self.assertEqual(steps_filename(requests(('m3_1', STABILIZED_TREFOIL + STAR))),
                         'transverse_pushoffs_m3_1_and_plat_4_0_1_1_1_other_orientation.html')
        # Names have at most 40 characters, and a name of a file at most 255
        self.assertLess(len(steps_filename(requests((SIZE_41 + STAR, SIZE_41 + STAR)))), 150)



SAME, DIFFERENT, UNDECIDED = '<b>Same.</b>', '<b>Different.</b>', '<b>The comparison did not decide.</b>'
VERDICTS = {'same': SAME, 'different': DIFFERENT, 'undecided': UNDECIDED}
NOTHING_SHOWN = 'This shows nothing: the pushoffs can be the same or different.'
NOT_SHOWN = 'This does not show that the two Legendrian knots are the same.'
# What the page says about the reason of each answer
RESTS_ON = {
    (G1, G2): (
        'Their augmentation numbers at p = 3, λ = 2 and μ = 1 differ: 0 for the first one and 5 for the '
        'second one.'),
    (G2, G1): (
        'Their augmentation numbers at p = 3, λ = 2 and μ = 1 differ: 5 for the first one and 0 for the '
        'second one.'),
    ('m3_1', STABILIZED_TREFOIL + STAR): (
        'Their self-linking numbers differ: 1 for the first one and -1 for the second one.'),
    (STABILIZED_TREFOIL + STAR, 'm3_1'): (
        'Their self-linking numbers differ: -1 for the first one and 1 for the second one.'),
    ('m3_1', 'm5_2_1'): (
        'The first one has <span class="wrap">1 - t + t<sup>2</sup></span>, and the second one has <span '
        'class="wrap">2 - 3t + 2t<sup>2</sup></span>.'),
    (A + STAR, B + STAR): 'with u = 3, v = -2, w = 2 and e = -1.',
    (C, D): 'by the classification of closed 3-braids their closures are different as oriented knots.',
    (G1 + STAR, G2 + STAR): 'The two braids are conjugate:',
    (G1 + STAR, G2): 'The program found a chain of conjugations, positive stabilizations and their inverses',
    (A, B): (
        'All 5 augmentation numbers agree, and none of them was left out. A transverse knot and its '
        'transverse mirror always have equal augmentation numbers'),
}
SMOOTH_SAME = 'The smooth knots are the same.'
SMOOTH_DIFFERENT = 'The smooth knots are different too, also without orientations.'
SMOOTH_UNKNOWN = 'This reason shows nothing about the smooth knots, which can be the same or different.'
SMOOTH_ORIENTED = 'Without orientations the smooth knots can still be the same.'
OTHERS_UNKNOWN = 'This answer does not say whether they are with other orientations.'


def url(path, a, b, /, **more):
    return f"{path}?{urlencode({'a': a, 'b': b, **more})}"


def plain(html):
    """A page with one space for all white space."""
    return ' '.join(html.split())


def pair_of(address):
    """The sides a and b of an address."""
    args = dict(parse_qsl(address.partition('?')[2]))
    return args['a'], args['b']


def is_starred(text):
    return dict(parse_qsl(text)).get('orientation_flips') == 'true'


def shown(html):
    """What a page shows for each of its two sides: the orientation, tb, rot, sl and the braid, None without one."""
    found = []
    parts = html.split('<section>')[1:]
    assert len(parts) == 2, len(parts)
    for which, part in zip(('first', 'second'), parts, strict=True):
        part = part.split('</section>')[0]
        words, = re.findall(r'<p>This knot is taken ([^<]*)\.</p>', part)
        tb, rot, sl = map(int, re.search(r'<p>tb = (-?\d+), rot = (-?\d+), sl = tb − rot = (-?\d+)</p>', part).groups())
        named = braids(part)
        assert set(named) <= {f'Braid of the {which} pushoff'}, named
        found.append((words, tb, rot, sl, next(iter(named.values()), None)))
    return found


def choices_of(html):
    """The list of the four choices: for each one whether orientation_flips reverses the first and the second knot, rot
    and sl of both, and the address, or None for the present one."""
    listed, = re.findall('<h2>The four choices of orientations</h2>.*?<ul>(.*?)</ul>', html)
    knot = r'with (the other orientation|the orientation that the app picks) \(rot = (-?\d+), sl = (-?\d+)\)'
    found = {}
    for item in re.findall('<li>(.*?)</li>', listed):
        first, rot_1, sl_1, second, rot_2, sl_2 = re.search(f'First {knot}, second {knot}', item).groups()
        address = re.search('<a href="([^"]*)"', item)
        assert (address is None) == ('aria-current="page"' in item) == item.endswith('(this page)'), item
        found[first.endswith('other orientation'), second.endswith('other orientation')] = (
            (int(rot_1), int(sl_1)), (int(rot_2), int(sl_2)), unescape(address[1]) if address else None)
    assert len(found) == 4, listed
    return found


class PageTest(unittest.TestCase):

    def setUp(self):
        self.client = APP.test_client()
        # Without a limit the comparison runs in this process, where the tests can replace parts of it
        config = app_config(COMPUTE_TIMEOUT=0, COMPUTE_WAIT=600)
        config.__enter__()
        self.addCleanup(config.__exit__, None, None, None)

    def page(self, address, status=200):
        response = self.client.get(address)
        html = plain(response.get_data(as_text=True))
        self.assertEqual(response.status_code, status, html)
        self.assertNotIn('X-Complete-Page', response.headers)
        self.assertIn('<h1>Compare the transverse pushoffs of two Legendrian knots</h1>', html)
        return html

    def compared(self, a, b, status=200, **more):
        return self.page(url('/transverse', a, b, **more), status)

    def orientations_drawn(self, html):
        """The arrows in the two drawings of a page."""
        drawings = [self.client.get(unescape(src)).get_data(as_text=True)
                    for src in re.findall('<img src="(/draw[^"]*)"', html)]
        self.assertEqual(len(drawings), 2)
        return [re.findall('class="orientation-arrow" points="([^"]*)"', drawing) for drawing in drawings]

    def check_sides(self, html, pair, with_braids=True):
        """The orientations, numbers, drawings, braids and the marked choice belong to the pair of the address."""
        knots = [pushoff_side(req) for req in requests(pair)]
        flips = tuple(map(is_starred, map(urlencode_side, pair)))
        sides = shown(html)
        for text, knot, flip, side in zip(pair, knots, flips, sides, strict=True):
            self.assertEqual(side[:4], (OTHER if flip else PICKED, knot.tb, knot.rot, knot.tb - knot.rot))
            if with_braids:
                braid = pushoff_pairs.pushoff_braid(knot).shortened()
                self.assertEqual(side[4], (braid.n_strands, ', '.join(map(str, braid.word))), text)
            else:
                self.assertIsNone(side[4])
        for text, arrows in zip(pair, self.orientations_drawn(html), strict=True):
            drawing = self.client.get(f'/draw.svg?{urlencode_side(text)}&oriented=true').get_data(as_text=True)
            self.assertEqual(arrows, re.findall('class="orientation-arrow" points="([^"]*)"', drawing))
            self.assertEqual(len(arrows), 1)
        choices = choices_of(html)
        self.assertEqual([flip for flip, choice in choices.items() if choice[2] is None], [flips])
        for flip, (first, second, address) in choices.items():
            for now, chosen, knot, numbers in zip(flips, flip, knots, (first, second), strict=True):
                rot = knot.rot if now == chosen else -knot.rot
                self.assertEqual(numbers, (rot, knot.tb - rot))
            if address is not None:
                self.assertEqual(tuple(map(is_starred, map(urlencode_side, pair_of(address)))), flip)
                self.assertEqual(set(dict(parse_qsl(address.partition('?')[2]))), {'a', 'b'})
        return choices


def urlencode_side(text):
    """A side as URL arguments, also if it is a name before other arguments."""
    return urlencode(list(side_args(text).items(multi=True)))


class TestPage(PageTest):

    def test_answers(self):
        """The sentences of each answer, and none that says more."""
        for pair in {**ANSWERS, **RESTS_ON}:
            sl, verdict, reason, _ = ANSWERS.get(pair) or ANSWERS[pair[::-1]]
            sl = sl if pair in ANSWERS else sl[::-1]
            with self.subTest(pair=pair):
                html = self.compared(*pair)
                self.assertIn(RESTS_ON.get(pair, ''), html)
                self.assertEqual('<code>compare_transverse_knots</code> takes other primes and larger limits.' in html,
                                 verdict == 'undecided')
                self.assertEqual([text for text in VERDICTS.values() if text in html], [VERDICTS[verdict]])
                self.assertEqual([side[3] for side in shown(html)], list(sl))
                self.assertEqual(NOT_SHOWN in html, verdict == 'same')
                self.assertEqual('they become Legendrian isotopic after enough negative stabilizations of both' in html,
                                 verdict == 'same')
                self.assertEqual(NOTHING_SHOWN in html, verdict == 'undecided')
                smooth = {'NEGATIVE_FLYPE': SMOOTH_SAME, 'ALEXANDER_POLYNOMIAL': SMOOTH_DIFFERENT,
                          'KNOT_TYPES': SMOOTH_ORIENTED, 'SELF_LINKING': SMOOTH_UNKNOWN,
                          'AUGMENTATION_NUMBER': SMOOTH_UNKNOWN}.get(reason)
                self.assertEqual([text for text in (SMOOTH_SAME, SMOOTH_DIFFERENT, SMOOTH_UNKNOWN, SMOOTH_ORIENTED)
                                  if text in html], [smooth] if smooth else [])
                self.assertEqual(OTHERS_UNKNOWN in html, verdict == 'different' and reason != 'ALEXANDER_POLYNOMIAL')
                words = [OTHER if text.endswith(STAR) else PICKED for text in pair]
                named = (f'both {words[0]}' if words[0] == words[1] else
                         f'the first one {words[0]}, and the second one {words[1]}')
                self.assertEqual(f'So the two Legendrian knots are not Legendrian isotopic with these orientations: '
                                 f'{named}.' in html, verdict == 'different')
                # The steps have an address if there are any
                self.assertEqual('/transverse_steps?' in html, reason in STEPS)
                self.assertEqual('/export.transverse_steps?' in html, reason in STEPS)
                self.assertNotIn('moves between', html)
                if reason == 'KNOT_TYPES':
                    for text in ('different smooth knots', 'smooth knots are different', 'different as smooth knots'):
                        self.assertNotIn(text, html)

    def test_numbers_left_out_in_words(self):
        braid = {'n_strands': 1, 'word': [], 'self_linking': -1}
        reason = 'left out, because they need too many steps'
        for left_out, text in ((1, f'1 of the 5 augmentation numbers was {reason}, and the others agree.'),
                               (4, f'4 of the 5 augmentation numbers were {reason}, and the others agree.'),
                               (5, f'5 of the 5 augmentation numbers were {reason}.')):
            answer = PushoffComparison('undecided', 'NO_DIFFERENCE', (braid, braid), left_out=left_out)
            with (app_config(COMPUTE_TIMEOUT=0),
                  mock.patch('legendrian_links.web.app.compare_pushoffs', return_value=answer)):
                html = self.compared(UNKNOT, UNKNOT)
                self.assertIn(text, html)
                self.assertNotIn('none of them was left out', html)

    @pytest.mark.slow
    def test_numbers_left_out(self):
        self.assertIn('4 of the 5 augmentation numbers were left out', self.compared(*LEFT_OUT))

    def test_four_choices(self):
        """From one choice of orientations to the next by the links of the page, new and saved."""
        pairs = [(G1 + STAR * first, G2 + STAR * second) for first in (0, 1) for second in (0, 1)]
        seen = {}
        address = url('/transverse', G1, G2)
        for _ in range(2):
            for pair in pairs:
                html = self.page(address)
                choices = self.check_sides(html, pair)
                verdict = ANSWERS[pair][1]
                self.assertIn(VERDICTS[verdict], html)
                self.assertEqual(seen.setdefault(pair, html).split('<ul>')[0].split('<h2>Are')[1],
                                 html.split('<ul>')[0].split('<h2>Are')[1])
                following = pairs[(pairs.index(pair) + 1) % 4]
                address = choices[following[0].endswith(STAR), following[1].endswith(STAR)][2]

    def test_links_change_only_the_orientations(self):
        """The other arguments of a side stay as they are, also in a whole address and with an argument given twice."""
        a = 'http://localhost/?grid_x=5,4,3,2,1&grid_o=2,1,5,4,3&auto_dgas=lch&auto_dgas=rsft&coeff_mod=3'
        b = 'm3_1&orientation_flips=true&orientation_flips=false&reverse_front=true'
        choices = choices_of(self.compared(a, b))
        self.assertIsNone(choices[False, True][2])
        first = [('grid_x', '5,4,3,2,1'), ('grid_o', '2,1,5,4,3'), ('auto_dgas', 'lch'), ('auto_dgas', 'rsft'),
                 ('coeff_mod', '3')]
        second = [('link', 'm3_1'), ('reverse_front', 'true')]
        for flips, (_, _, address) in choices.items():
            if address is None:
                continue
            new_a, new_b = pair_of(address)
            self.assertEqual(new_a if not flips[0] else parse_qsl(new_a), a if not flips[0] else
                             [*first, ('orientation_flips', 'true')])
            self.assertEqual(new_b if flips[1] else sorted(parse_qsl(new_b)), b if flips[1] else
                             sorted([*second, ('orientation_flips', 'false')]))

    def test_all_sides(self):
        """rot that is not 0, whose sign the choice changes."""
        for pair in (('m3_1', STABILIZED_TREFOIL), (STABILIZED_TREFOIL + STAR, 'm3_1'), (STABILIZED_UNKNOT, UNKNOT)):
            self.check_sides(self.compared(*pair), pair)

    def test_ignored_arguments(self):
        html = self.compared('m3_1&orientation_flip=true', 'm3_1', orientation_flips='true')
        self.assertIn('This page reads only a and b, so it ignored orientation_flips.', html)
        self.assertIn("First knot: The URL argument &#39;orientation_flip&#39; is not one the page reads", html)
        self.assertNotIn('Second knot:', html)
        self.assertEqual([side[0] for side in shown(html)], [PICKED, PICKED])

    def test_names_stay_text(self):
        with mock.patch('legendrian_links.web.app.knot_label', return_value='<b>bold</b>'), \
                mock.patch('legendrian_links.web.pushoff_pairs.knot_label', return_value='</script><b>bold</b>'):
            for a, b in (('m3_1', STABILIZED_TREFOIL), ('<b>bold</b>', 'm3_1'), (TWO_COMPONENTS, 'm3_1')):
                self.assertNotIn('<b>bold', self.client.get(url('/transverse', a, b)).get_data(as_text=True))


class TestRefused(PageTest):

    REASONS = {TWO_COMPONENTS: 'this link has 2 components', TWO_COMPONENTS + STAR: 'this link has 2 components',
               ONE_HANDLE: 'this diagram has 1-handles', SIZE_41: 'the grid of this diagram has size 41',
               'm3_1&orientation_flips=true,false': 'orientation_flips gives 2 values, but the link has 1 component',
               'm3_1&orientation_flips=false,true': 'orientation_flips gives 2 values, but the link has 1 component'}

    def test_refused(self):
        with mock.patch('legendrian_links.web.app.compare_pushoffs') as never:
            for text, reason in self.REASONS.items():
                for i, pair in enumerate(((text, 'm3_1'), ('m3_1', text))):
                    with self.subTest(pair=pair):
                        html = self.compared(*pair, status=400)
                        parts = html.split('<section>')[1:]
                        self.assertEqual([reason in part for part in parts], [i == 0, i == 1])
                        self.assertNotIn('moves', html)
                        self.assertEqual('orientation_flips gives' in html, 'gives 2 values' in reason)
                        # The other side is there, and nothing that needs both
                        self.assertIn(f'This knot is taken {PICKED}.</p>', parts[1 - i])
                        for word in ('four choices', 'data-progress', 'Are the pushoffs'):
                            self.assertNotIn(word, html)
                        for page in ('/transverse_steps', '/export.transverse_steps'):
                            response = self.client.get(url(page, *pair))
                            self.assertEqual(response.status_code, 302)
                            self.assertEqual(response.location, url('/transverse', *pair))
                        progress = self.client.get(url('/api/progress', *pair, page='transverse'))
                        self.assertEqual(json.loads(progress.data), {'computing': False, 'stopped': False})
            for a, b in (('m3_1', ''), ('', 'm3_1'), ('', '')):
                self.assertIn('This page needs two knots, and one is not given.', self.compared(a, b, status=400))
            self.page('/transverse', 400)
            self.page('/transverse?a=m3_1', 400)
        never.assert_not_called()

    def test_a_large_grid_in_python(self):
        """The reason names the function that compares, on this page as on the two others."""
        for address, status in ((url('/transverse', SIZE_41, 'm3_1'), 400), (f'/stabilization?{SIZE_41}', 400),
                                (f'/?{SIZE_41}&lazy_disks=true', 200)):
            response = self.client.get(address)
            html = plain(response.get_data(as_text=True))
            self.assertEqual(response.status_code, status)
            self.assertIn('In Python, transverse.transverse_pushoff, transverse.decide_stabilization and '
                          'transverse.compare_transverse_knots take larger grids', html)

    def test_stop_and_progress_without_two_knots(self):
        self.assertEqual(json.loads(self.client.get('/api/progress?page=transverse').data),
                         {'computing': False, 'stopped': False})
        response = self.client.post('/stop?page=transverse&a=m3_1')
        self.assertEqual((response.status_code, response.location), (303, '/transverse?a=m3_1&b='))

    def test_wrong_name(self):
        html = self.compared('3_1&orientation_flips=true', 'm3_1', status=400)
        self.assertIn('only its mirror:', html)
        choice = unescape(re.search('<li><a href="([^"]*)">m3_1</a>', html)[1])
        self.check_sides(self.page(choice), ('m3_1&orientation_flips=true', 'm3_1'))


class TestSteps(PageTest):

    def test_page_and_file(self):
        """The steps are those of steps_page for the two plats, for every kind of answer that has some."""
        for pair in ((G1 + STAR, G2 + STAR), ('m3_1', STABILIZED_TREFOIL), (A + STAR, B + STAR),
                     (STABILIZED_UNKNOT, UNKNOT)):
            with self.subTest(pair=pair):
                page, file = (self.client.get(url(address, *pair))
                              for address in ('/transverse_steps', '/export.transverse_steps'))
                self.assertEqual((page.status_code, page.headers['X-Complete-Page']), (200, 'true'))
                self.assertEqual(page.data, file.data)
                self.assertNotIn('Content-Disposition', page.headers)
                plats = [pushoff_side(req).plat for req in requests(pair)]
                title = pushoff_pairs.steps_title(requests(pair), ANSWERS[pair][1])
                self.assertEqual(page.get_data(as_text=True),
                                 steps_page(*plats, compare_transverse_knots(*plats), title=title))
                self.assertEqual(file.headers['Content-Disposition'],
                                 f'attachment; filename="{steps_filename(requests(pair))}"')

    def test_titles(self):
        for pair, title in ((('m3_1', STABILIZED_TREFOIL), f'The same transverse pushoff: m3_1, {PICKED}, and plat 4: '
                                                           f'0,1,1,1, {PICKED}'),
                            ((A + STAR, A), f'Different transverse pushoffs: plat 8: 1,1,3,4,2,3,1,5,3,1,1,5,4,6,5,3, '
                                            f'{OTHER}, and plat 8: 1,1,3,4,2,3,1,5,3,1,1,5,4,6,5,3, {PICKED}')):
            verdict = 'same' if title.startswith('The same') else 'different'
            self.assertEqual(pushoff_pairs.steps_title(requests(pair), verdict), title)

    def test_links_open_the_steps(self):
        """Both links of a "same" and of a negative flype have a and b, and lead to the steps."""
        for pair in (('m3_1', STABILIZED_TREFOIL), (G1 + STAR, G2 + STAR), (A + STAR, B + STAR)):
            html = self.compared(*pair)
            title = pushoff_pairs.steps_title(requests(pair), ANSWERS[pair][1])
            for page in ('/transverse_steps', '/export.transverse_steps'):
                with self.subTest(pair=pair, page=page):
                    address, = re.findall(f'<a href="({re.escape(page)}[^"]*)"', html)
                    self.assertEqual(unescape(address), url(page, *pair))
                    response = self.client.get(unescape(address))
                    self.assertEqual((response.status_code, response.headers.get('X-Complete-Page')), (200, 'true'))
                    self.assertIn(title, response.get_data(as_text=True))

    def test_no_steps(self):
        """In every other case the addresses lead to /transverse, for a new answer and for a saved one."""
        for pair in ((G1, G2), (C, D)):
            for _ in range(2):
                for page in ('/transverse_steps', '/export.transverse_steps'):
                    response = self.client.get(url(page, *pair))
                    self.assertEqual((response.status_code, response.location), (302, url('/transverse', *pair)))
            self.assertIn(DIFFERENT, self.page(response.location))


class TestWaiting(PageTest):

    PAIR = 'm3_1', STABILIZED_TREFOIL + STAR

    def test_limits_and_failures(self):
        address = url('/transverse', *self.PAIR)
        for error, status, text in (
                (ComputationTimeout(5), 503, 'The comparison was stopped after 5 seconds, the time limit'),
                (ComputationOutOfMemory(1024), 503, 'The comparison needed more than the 1024 MB of memory'),
                (RuntimeError('no check'), 500, 'The comparison failed: RuntimeError')):
            with (self.subTest(error=error), app_config(COMPUTE_TIMEOUT=5, COMPUTE_MEMORY_MB=1024),
                  mock.patch.object(jobs, 'run_with_timeout', side_effect=error) as run):
                self.page(address, status)
                steps = [self.client.get(url(page, *self.PAIR)).location
                         for page in ('/transverse_steps', '/export.transverse_steps')]
                for again in (address, *steps):
                    html = self.page(again, status)
                    self.assertIn(text, html)
                    self.assertIn(NOTHING_SHOWN, html)
                    self.check_sides(html, self.PAIR, with_braids=False)
                    for other in (*VERDICTS.values(), 'data-progress', 'Start again'):
                        self.assertNotIn(other, html)
                run.assert_called_once()

    def test_stopped_starts_nothing(self):
        """An address with stopped=true starts no comparison, also if there never was one."""
        with mock.patch('legendrian_links.web.app.compare_pushoffs') as never:
            html = self.compared(*self.PAIR, status=503, stopped='true')
            self.assertIn(f'data-stopped>Stopped. {NOTHING_SHOWN}', html)
            self.check_sides(html, self.PAIR, with_braids=False)
            for page in ('/transverse_steps', '/export.transverse_steps'):
                response = self.client.get(url(page, *self.PAIR, stopped='true'))
                self.assertEqual((response.status_code, response.location),
                                 (302, url('/transverse', *self.PAIR, stopped='true')))
        never.assert_not_called()

    def test_child_process(self):
        with app_config(COMPUTE_TIMEOUT=300, COMPUTE_WAIT=600):
            self.assertIn(SAME, self.compared('m3_1', STABILIZED_TREFOIL))

    def test_waiting_and_stop(self):
        started = []

        def run(func, arg, timeout, memory_mb, stop):
            started.append(arg)
            self.assertTrue(stop.wait(60))
            raise jobs.ComputationStopped

        first, second = f'{self.PAIR[0]}&auto_dgas=lch', self.PAIR[1]
        with app_config(COMPUTE_TIMEOUT=60, COMPUTE_WAIT=0), mock.patch.object(jobs, 'run_with_timeout', run):
            html = self.compared(first, second, status=202)
            self.check_sides(html, (first, second), with_braids=False)
            progress = unescape(re.search('data-progress="([^"]*)"', html)[1])
            stop = unescape(re.search('<form method="post" action="([^"]*)"', html)[1])
            again = unescape(re.search('<noscript><meta http-equiv="refresh" content="2; url=([^"]*)">', html)[1])

            def asked():
                return json.loads(self.client.get(progress).data)
            self.assertIn('page=transverse&', progress)
            self.assertIn(f'data-when-stopped="Stopped. {NOTHING_SHOWN}"', html)
            self.assertIn(f'Still running the comparison of the transverse pushoffs of m3_1, {PICKED}, and plat 4: '
                          f'0,1,1,1, {OTHER}: 0 s so far (the limit is 60 s).', html)
            self.page(again, 202)
            self.page(self.client.get(url('/transverse_steps', first, second)).location, 202)
            self.assertEqual(len(started), 1)
            self.assertTrue(asked()['computing'])
            response = self.client.post(stop)
            self.assertEqual(response.status_code, 303)
            self.assertEqual(asked(), {'computing': False, 'stopped': True})
            steps = self.client.get(url('/transverse_steps', first, second)).location
            for address in (response.location, again, steps):
                html = self.page(address, 503)
                self.assertIn(f'data-stopped>Stopped. {NOTHING_SHOWN}', html)
                self.check_sides(html, (first, second), with_braids=False)
            self.assertEqual(len(started), 1)
            self.page(unescape(re.search('<a href="([^"]*)">Start again</a>', html)[1]), 202)
            self.assertEqual(len(started), 2)
            self.client.post(stop)

    def check_stops_alone(self, stopped, others):
        """Stopping the first of these addresses, as page and arguments, leaves the others running."""
        def run(func, arg, timeout, memory_mb, stop):
            self.assertTrue(stop.wait(60))
            raise jobs.ComputationStopped

        def arguments(page, pair):
            return url('', *pair, **({'page': 'transverse'} if page == '/transverse' else {}))

        with (mock.patch.object(jobs, 'run_with_timeout', run),
              app_config(COMPUTE_TIMEOUT=60, COMPUTE_WAIT=0, JOBS=jobs.JobRunner(8))):
            for page, pair in (stopped, *others):
                self.assertEqual(self.client.get(url(page, *pair)).status_code, 202)
            response = self.client.post(f'/stop{arguments(*stopped)}')
            self.assertEqual(response.location, url(stopped[0], *stopped[1], stopped='true'))
            states = [json.loads(self.client.get(f'/api/progress{arguments(*item)}').data)['computing']
                      for item in (stopped, *others)]
            self.assertEqual(states, [False] + [True] * len(others))

    def test_stop_leaves_the_search_for_moves(self):
        pair = G1, G2
        self.check_stops_alone(('/transverse', pair), [('/moves', pair)])
        self.check_stops_alone(('/moves', pair), [('/transverse', pair)])

    def test_stop_leaves_the_other_choices(self):
        pairs = [('/transverse', (G1 + STAR * first, G2 + STAR * second)) for first in (0, 1) for second in (0, 1)]
        for pair in pairs:
            self.check_stops_alone(pair, [other for other in pairs if other != pair] + [('/transverse', (G2, G1))])


class TestSaved(PageTest):

    def test_saved(self):
        """Every answer is saved, also one without steps, and none starts for another choice."""
        with mock.patch('legendrian_links.web.app.compare_pushoffs', wraps=compare_pushoffs) as run:
            pairs = [(G1, G2), (G1 + STAR, G2), (C, D), (STABILIZED_UNKNOT, UNKNOT)]
            pages = [self.compared(*pair) for pair in pairs]
            self.assertEqual(run.call_count, len(pairs))
            with app_config(COMPUTE_TIMEOUT=0, STORE=APP.config['STORE']):    # with fresh jobs
                self.assertEqual([self.compared(*pair) for pair in pairs], pages)
            self.assertEqual(run.call_count, len(pairs))
            self.compared(G1, G2 + STAR)
            self.assertEqual(run.call_count, len(pairs) + 1)

    def test_no_failure_is_saved(self):
        with mock.patch('legendrian_links.web.app.compare_pushoffs', side_effect=RuntimeError('no')):
            self.compared('m3_1', 'm3_1', status=500)
        with app_config(COMPUTE_TIMEOUT=0, STORE=APP.config['STORE']):
            self.assertIn(SAME, self.compared('m3_1', 'm3_1'))

    def test_moves_has_its_own_answer(self):
        """The two pages about the same two knots, in both orders."""
        for pages in (('/transverse', '/moves'), ('/moves', '/transverse')):
            with app_config(COMPUTE_TIMEOUT=0):
                for page in pages * 2:
                    html = self.client.get(url(page, 'm3_1', STABILIZED_TREFOIL)).get_data(as_text=True)
                    self.assertEqual(SAME in html, page == '/transverse')
                    self.assertEqual('These are different Legendrian knots' in html, page == '/moves')

    def test_in_no_list(self):
        store = APP.config['STORE']
        self.client.get('/?link=m3_1&lazy_disks=true')

        def lists():
            found = [json.loads(self.client.get(f'/api/search?q={text}').data)
                     for text in ('', 'm3_1', 'pushoff', 'transverse')]
            return found, store.count(), self.client.get('/similar?link=m3_1&lazy_disks=true').data

        before = lists()
        for pair in (('m3_1', STABILIZED_TREFOIL), ('m3_1', 'm5_2_1')):
            self.compared(*pair)
        self.assertEqual(lists(), before)


class TestCompare(PageTest):
    """The link on /compare."""

    OFFER = 'Compare the transverse pushoffs of these two knots'

    def compare(self, a, b, status=200):
        response = self.client.get(url('/compare', a, b))
        self.assertEqual(response.status_code, status)
        return plain(response.get_data(as_text=True))

    def check_link(self, html, a, b):
        address = url('/transverse', a, b).replace('&', '&amp;')
        self.assertIn(f'<p><a href="{address}">{self.OFFER}</a>. The orientations count there: each knot has the one '
                      f'that <code>orientation_flips</code> in its own address gives.</p>', html)

    def test_link(self):
        """It is there with and without differences, and has a and b as they are given."""
        for a, b, differ in ((*CHEKANOV, True), ('m3_1', 'm3_1&reverse_front=true&rulings=true', False),
                             ('http://localhost/?link=m3_1&orientation_flips=true', 'm5_2_1', True)):
            with self.subTest(a=a):
                html = self.compare(a, b)
                self.check_link(html, a, b)
                self.assertEqual('These links are not Legendrian isotopic' in html, differ)
                self.assertEqual(re.findall('<tr[^>]*> <td>[^<]*(?:pushoff|sl)[^<]*</td>', html), [])
        for first in ('', STAR):
            self.assertIn(SAME, self.compared(CHEKANOV[0] + first, CHEKANOV[1]))

    def test_a_large_grid_keeps_the_link(self):
        size_41 = f'{SIZE_41}&lazy_disks=true'
        self.check_link(self.compare(size_41, 'm3_1&lazy_disks=true'), size_41, 'm3_1&lazy_disks=true')
        self.assertIn('has size 41', self.compared(size_41, 'm3_1', status=400))

    def test_no_link(self):
        drawing = '&lazy_disks=true'
        for a, status in ((TWO_COMPONENTS + drawing, 200), ('Hopf link' + drawing, 200), (ONE_HANDLE + drawing, 200),
                          ('', 200), ('not-a-link', 400),
                          ('m3_1&orientation_flips=true,false', 400), (f'{TWO_COMPONENTS}{STAR}', 400)):
            for pair in ((a, 'm3_1' + drawing), ('m3_1' + drawing, a)):
                with self.subTest(pair=pair):
                    self.assertNotIn(self.OFFER, self.compare(*pair, status))

    def test_without_results(self):
        """The link does not wait for the results of /compare, and is there after a limit, but not after a failure."""
        def wait(func, arg, timeout, memory_mb, stop):
            self.assertTrue(stop.wait(60))
            raise jobs.ComputationStopped

        with app_config(COMPUTE_TIMEOUT=60, COMPUTE_WAIT=0), mock.patch.object(jobs, 'run_with_timeout', wait):
            self.check_link(self.compare(*CHEKANOV, 202), *CHEKANOV)
        for error, status in ((ComputationTimeout(5), 503), (ComputationOutOfMemory(1024), 503), (RuntimeError(), 500)):
            with (app_config(COMPUTE_TIMEOUT=5), mock.patch.object(jobs, 'run_with_timeout', side_effect=error)):
                self.assertEqual(self.OFFER in self.compare(*CHEKANOV, status), status == 503)

    def test_the_diagram_is_built_once(self):
        cached_no_pushoff.cache_clear()
        with mock.patch('legendrian_links.web.app.build_plat', wraps=build_plat) as build:
            for _ in range(3):
                self.compare('m3_1&reverse_front=true', f'm3_1{STAR}')
            build.assert_called_once()


class TestSecondMethod(PageTest):

    def check_same(self, pair):
        """Check a "same" of the page without its answer: the braids have equal sl and Alexander polynomials, and the
        steps behind the answer hold for them. Returns the reason."""
        html = self.compared(*pair)
        self.assertIn(SAME, html)
        first, second = ((n, [int(k) for k in word.split(',') if k.strip()])
                         for n, word in (side[4] for side in shown(html)))
        numbers = [sum(1 if k > 0 else -1 for k in word) - n for n, word in (first, second)]
        self.assertEqual(numbers[0], numbers[1])
        self.assertEqual(alexander_of_braid(*first), alexander_of_braid(*second))
        first, second = (Braid(n, tuple(word)) for n, word in (first, second))
        result = compare_transverse_knots(first, second)
        if result.reason.name == 'CONJUGATE_BRAIDS':
            by = result.conjugacy.by
            back = tuple(-k for k in reversed(by.word))
            self.assertTrue(same_braid(Braid(first.n_strands, back + first.word + by.word), second))
        else:
            self.assertTrue(check_braid_moves(first, second, result.moves))
        return result.reason.name

    def check_random(self, seed, number):
        rng = random.Random(seed)
        reasons = []
        for query in random_knots(seed, number):
            pairs = [(query, f'{query}&reverse_front=true{flips}') for flips in ('', STAR)]
            answers = [next(name for name, text in VERDICTS.items() if text in self.compared(*pair)) for pair in pairs]
            # The front turned around is the same Legendrian knot, with one of the two orientations of its plat
            self.assertNotEqual(answers, ['different', 'different'], query)
            pairs = [pair if rng.random() < 0.5 else pair[::-1] for pair in pairs]
            for pair, answer in zip(pairs, answers, strict=True):
                if answer == 'same':
                    with self.subTest(pair=pair):
                        reasons.append(self.check_same(pair))
        self.assertGreater(len(reasons), number // 2)
        self.assertEqual(set(reasons), {'CONJUGATE_BRAIDS', 'BRAID_MOVES'})

    def test_random_knots(self):
        self.check_random(seed=5, number=4)

    @pytest.mark.slow
    def test_more_random_knots(self):
        self.check_random(seed=31, number=10)

    @pytest.mark.slow
    def test_other_random_knots(self):
        self.check_random(seed=32, number=10)

    @pytest.mark.slow
    def test_still_other_random_knots(self):
        self.check_random(seed=33, number=10)


if __name__ == '__main__':
    unittest.main()
