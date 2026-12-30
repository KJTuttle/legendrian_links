"""The Alexander polynomial in the web app: on the results page, in the exports, in the search, and on /compare,
/similar and /moves.

Two knots with different polynomials are different even as smooth knots. Equal polynomials show nothing (OSS, *Grid
Homology for Knots and Links*, Definition 3.3.4 and Theorem 3.3.6, compute the polynomial from a grid)."""
import csv
import functools
import io
import json
import random
import re
import unittest
from html import unescape
from unittest import mock
from urllib.parse import unquote, urlencode

import legendrian_links as ll
import test_moves_pages
from legendrian_links.web import compute
from legendrian_links.web.app import APP, compare_rows
from legendrian_links.web.compute import (
    ALEXANDER,
    compute_results,
    format_t_polynomial,
    format_z_polynomial,
    get_alexander_context,
    search_text,
)
from legendrian_links.web.export import to_csv, to_json
from legendrian_links.web.moves import MovesResult
from test_web_features import app_config, request_of, summary_facts

# Computed by Fox calculus on the crossings of the front, with code that shares nothing with this package
POLYNOMIALS = {
    'n_strands=2': '1',
    'link=m3_1': '1 - t + t^2',
    'link=4_1': '-1 + 3t - t^2',
    'link=m5_2_1': '2 - 3t + 2t^2',
    'link=m6_1_2': '-2 + 5t - 2t^2',
    'link=m8_21': '-1 + 4t - 5t^2 + 4t^3 - t^4',
    'link=K13n3158': '-1 + 3t^2 - t^4',
    'link=K14n15581': '1',
    'link=K14n22150': '3 - 12t + 19t^2 - 12t^3 + 3t^4',
}
ONLY_KNOTS = 'computed only for knots, and this link has 2 components'
NO_HANDLES = 'computed only for knots without 1-handles'
# The last one has one component
WITHOUT_POLYNOMIAL = {
    'link=polyfillable': ONLY_KNOTS,
    'link=m3_1&n_copy=2': ONLY_KNOTS,
    'n_strands=4&crossings=1,1,1&num_strands_per_handle=2': NO_HANDLES,
    'n_strands=2&num_strands_per_handle=2&crossings=0': NO_HANDLES,
}
# Two diagrams of one Legendrian knot. Their grids have sizes 5 and 9
TREFOIL, LARGER_TREFOIL = 'link=m3_1', 'n_strands=6&crossings=3,4,4,1,3,1,1,3'
SMOOTH = 'Their Alexander polynomials differ, so they are not even the same smooth knot.'
EQUAL = 'Equal Alexander polynomials do not show that the smooth knots are the same.'
MOVES_LINK = 'href="/moves?'


def twists(k, *rest):
    """The plat with 4 strands, k crossings 1 and then the crossings rest."""
    return f"n_strands=4&crossings={','.join(map(str, [1] * k + list(rest)))}"


@functools.cache
def drawn(query):
    """The Outcome of a page that only draws the link."""
    outcome = compute_results(request_of(f'{query}&lazy_disks=true'))
    assert outcome.status == 'ok', outcome.message
    return outcome


def fact(html):
    """The Alexander polynomial among the main invariants of a page, or the reason in its place, as (tag, text)."""
    value = summary_facts(html)['Alexander polynomial']
    small = re.fullmatch(r'<small class="reason">(.*)</small>', value)
    return ('small', unescape(small[1])) if small else ('', re.sub(r'<sup>(\d+)</sup>', r'^\1', value))


def csv_values(data):
    """The values of the rows of the Alexander polynomial in the CSV export."""
    return [row[1:] for row in csv.reader(io.StringIO(to_csv(data))) if row[0] == 'Alexander polynomial']


def read_polynomial(text):
    """The dictionary {power of t: coefficient} of a polynomial as the web app writes it."""
    terms = {}
    for sign, number, t, power in re.findall(r'(-?)(\d*)(t?)(?:\^(\d+))?(?: |$)', text.replace('- ', '-')
                                             .replace('+ ', '')):
        if number or t:
            terms[int(power or 1) if t else 0] = int(number or 1) * (-1 if sign else 1)
    return terms


def plain(html):
    """A page with one space for all white space."""
    return ' '.join(html.split())


@functools.cache
def variants():
    """Pairs of random diagrams of one Legendrian knot, some with the other orientation."""
    rng = random.Random(8)
    return [tuple(test_moves_pages.TestBySecondMethod.variant(rng, name) + rng.choice(('', '&orientation_flips=true'))
                  for _ in range(2))
            for name in ('m3_1', '4_1', 'm5_2_1', 'm8_21', 'K9_46') for _ in range(6)]


class TestText(unittest.TestCase):

    def test_examples(self):
        for polynomial, text in (({0: 2, 1: -3, 2: 2}, '2 - 3t + 2t^2'), ({0: -1, 1: 3, 2: -1}, '-1 + 3t - t^2'),
                                 ({0: -1, 1: 0, 2: 3, 4: -1}, '-1 + 3t^2 - t^4'), ({0: 1}, '1'),
                                 ({2: 1, 0: 1, 1: -1}, '1 - t + t^2'), ({1: -1, 3: 10}, '-t + 10t^3'), ({}, '0')):
            with self.subTest(text=text):
                self.assertEqual(format_t_polynomial(polynomial), text)

    def test_reading_it_back(self):
        rng = random.Random(4)
        for _ in range(500):
            polynomial = {power: rng.choice((-12, -2, -1, 1, 2, 12)) for power in rng.sample(range(15), 5)}
            text = format_t_polynomial(polynomial)
            self.assertEqual(read_polynomial(text), polynomial, text)
            self.assertRegex(text, r'^-?[\dt][\dt^ +-]*$')

    def test_ruling_polynomials_are_as_before(self):
        self.assertEqual(format_z_polynomial({0: 2, 1: 1, 2: 3, 3: 0}), '2 + z + 3z^2')


class TestResults(unittest.TestCase):

    def test_polynomials(self):
        for query, text in POLYNOMIALS.items():
            with self.subTest(query=query):
                outcome = drawn(query)
                self.assertEqual(fact(outcome.html), ('', text))
                self.assertIn(f'data-copy="{text}"', outcome.html)
                self.assertEqual(json.loads(to_json(outcome.data))['alexander_polynomial'],
                                 {'polynomial': text, 'reason': None})
                self.assertEqual(csv_values(outcome.data), [['', '', text]])

    def test_reasons(self):
        for query, reason in WITHOUT_POLYNOMIAL.items():
            with self.subTest(query=query):
                outcome = drawn(query)
                self.assertEqual(fact(outcome.html), ('small', reason))
                self.assertEqual(json.loads(to_json(outcome.data))['alexander_polynomial'],
                                 {'polynomial': None, 'reason': reason})
                self.assertEqual(csv_values(outcome.data), [['', '', reason]])

    def test_limit(self):
        alternating = ' '.join(['1', '- t', *(f"{'-' if power % 2 else '+'} t^{power}" for power in range(2, 37))])
        self.assertEqual(fact(drawn(twists(37, 0)).html), ('', alternating))
        with mock.patch.object(compute, 'alexander_polynomial') as never:
            outcome = compute_results(request_of(twists(39) + '&lazy_disks=true'))
        never.assert_not_called()
        self.assertEqual(outcome.status, 'ok')
        kind, reason = fact(outcome.html)
        self.assertEqual(kind, 'small')
        self.assertIn('has size 41 and the limit of the web app is 40', reason)
        self.assertIn('knot_diagrams.alexander_polynomial has no limit', reason)

    def test_line_height_of_a_reason(self):
        """On a narrow screen the reason has several lines. Only this small text is a block, since the others, such as
        'and 2 more', stand on the line of their number."""
        with APP.test_client().get('/static/app.css') as response:
            css = response.get_data(as_text=True)
        narrow = css[css.index('@media (max-width: 600px) {'):css.index('@media (pointer: coarse)')]
        self.assertIn('  .facts .reason { display: block; }', narrow)
        self.assertEqual(css.count('.facts .reason'), 1)
        html = drawn(twists(39)).html
        self.assertEqual(html.count('class="reason"'), 1)

    def test_place_and_options(self):
        """After tb and rot, with every option, and the same for both orientations and for the front turned around."""
        self.assertEqual(list(summary_facts(drawn('link=m3_1').html))[:3], ['tb', 'rot', 'Alexander polynomial'])
        for options in ('lch_signs=true', 'auto_dgas=lch&lin_only=true', 'rulings=true&lazy_disks=true',
                        'orientation_flips=true&lazy_disks=true', 'reverse_front=true&lazy_disks=true'):
            with self.subTest(options=options):
                self.assertEqual(fact(compute_results(request_of(f'link=m3_1&{options}')).html), ('', '1 - t + t^2'))

    def test_random_plats_against_the_library(self):
        """The text gives back the dictionary of alexander_polynomial, for random knots."""
        rng = random.Random(5)
        n_knots = 0
        while n_knots < 25:
            n_strands = rng.choice((4, 6))
            crossings = [rng.randrange(n_strands - 1) for _ in range(rng.randint(3, 12))]
            pd = ll.PlatDiagram(n_strands, crossings, lazy_disks=True, lazy_lch=True, lazy_rsft=True)
            context = get_alexander_context(pd)
            self.assertEqual(context['polynomial'] is None, len(pd.knots) != 1, crossings)
            if len(pd.knots) == 1:
                n_knots += 1
                self.assertEqual(read_polynomial(context['polynomial']),
                                 ll.knot_diagrams.alexander_polynomial(pd), crossings)


class TestSearchForAPolynomial(unittest.TestCase):

    def test_search(self):
        with app_config(COMPUTE_TIMEOUT=0, COMPUTE_WAIT=600):
            client = APP.test_client()
            for name in ('m3_1', '4_1'):
                self.assertEqual(client.get(f'/?link={name}&lazy_disks=true').status_code, 200)
            for typed, names in (('1 - t + t^2', ['m3_1']), ('t^2 - t + 1', ['m3_1']), ('t^2-t+1', ['m3_1']),
                                 ('-1 + 3t - t^2', ['4_1']), ('3t - t^2 - 1', ['4_1']), ('1 + t + t^2', []),
                                 ('1 - t', [])):
                with self.subTest(typed=typed):
                    saved = client.get('/api/search', query_string={'q': typed}).get_json()['saved']
                    self.assertEqual([item['query'] for item in saved], [f'link={name}&lazy_disks=true'
                                                                         for name in names])

    def test_only_the_key_is_added(self):
        request = request_of('link=m3_1&lazy_disks=true')
        words = search_text(request, drawn('link=m3_1').data)
        self.assertEqual(words.count('[poly '), 1)
        self.assertNotIn('1 - t', words)
        self.assertNotIn('[poly', search_text(request, drawn('link=polyfillable').data))


class TestCompare(unittest.TestCase):

    def compared(self, a, b):
        """The names of the rows of /compare that differ, the values {name: (first, second)} of all rows, and the
        page."""
        # Without a limit the results are computed in this process, where the tests can change the largest grid
        with app_config(COMPUTE_TIMEOUT=0, COMPUTE_WAIT=600):
            response = APP.test_client().get('/compare?' + urlencode({'a': a, 'b': b}))
        self.assertEqual(response.status_code, 200)
        html = plain(response.get_data(as_text=True))
        rows = {}
        for row in re.search(r'<table class="compare">.*?</table>', html)[0].split('</tr>')[1:-1]:
            name, *values = [unescape(re.sub(r'<.*?>', '', cell)) for cell in re.findall(r'<td.*?>(.*?)</td>', row)]
            rows[name] = tuple(values)
        return re.findall(r'<tr class="differ"> <td>(.*?)</td>', html), rows, html

    def test_only_the_polynomial_differs(self):
        for a, b, values in (('4_1', 'm6_1_2', ('-1 + 3t - t2', '-2 + 5t - 2t2')),
                             ('m6_1_2', '4_1', ('-2 + 5t - 2t2', '-1 + 3t - t2'))):
            with self.subTest(a=a, b=b):
                differ, rows, html = self.compared(a, b)
                self.assertEqual(differ, [ALEXANDER])
                self.assertEqual(rows[ALEXANDER], values)
                self.assertEqual(list(rows)[:3], ['components', 'tb, |rot|', ALEXANDER])
                self.assertIn('LCH over Z/2: linearized polynomials', rows)
                self.assertIn(f'they differ in Alexander polynomial. {SMOOTH}', html)
                self.assertNotIn(MOVES_LINK, html)
                self.assertNotIn(EQUAL, html)

    def test_other_rows_differ_too(self):
        differ, _, html = self.compared('m3_1&lazy_disks=true', '4_1&lazy_disks=true')
        self.assertEqual(differ, ['tb, |rot|', ALEXANDER])
        self.assertIn(SMOOTH, html)

    def test_equal_polynomials(self):
        """The note is there whether other rows differ or not."""
        differ, rows, html = self.compared('unknot', 'K14n15581')
        self.assertEqual(rows[ALEXANDER], ('1', '1'))
        self.assertTrue(differ)
        self.assertNotIn(ALEXANDER, differ)
        self.assertIn(EQUAL, html)
        self.assertNotIn(SMOOTH, html)
        differ, _, html = self.compared('m3_1', 'm3_1&reverse_front=true')
        self.assertEqual(differ, [])
        self.assertIn(EQUAL, html)
        self.assertIn(MOVES_LINK, html)

    def test_a_reason_is_no_value(self):
        with mock.patch.object(compute, 'MAX_ALEXANDER_GRID', 5):
            for a, b, values in ((TREFOIL, LARGER_TREFOIL, ('1 - t + t2', 'not computed')),
                                 (LARGER_TREFOIL, TREFOIL, ('not computed', '1 - t + t2'))):
                with self.subTest(a=a, b=b):
                    differ, rows, html = self.compared(a, b)
                    self.assertEqual(differ, [])
                    self.assertEqual(rows[ALEXANDER], values)
                    for text in (EQUAL, SMOOTH):
                        self.assertNotIn(text, html)
                    self.assertIn(MOVES_LINK, html)
        differ, rows, _ = self.compared(TREFOIL, LARGER_TREFOIL)
        self.assertEqual((differ, rows[ALEXANDER]), ([], ('1 - t + t2',) * 2))

    def test_no_row_without_a_polynomial(self):
        _, rows, html = self.compared('polyfillable&lazy_disks=true', 'm3_1&n_copy=2&lazy_disks=true')
        self.assertNotIn(ALEXANDER, rows)
        for text in (EQUAL, SMOOTH):
            self.assertNotIn(text, html)

    def test_diagrams_of_one_knot(self):
        for a, b in variants():
            with self.subTest(a=a, b=b):
                rows = compare_rows(*(drawn(text if '=' in text.split('&')[0] else f'link={text}').data
                                      for text in (a, b)))
                self.assertIn(ALEXANDER, [row['name'] for row in rows])
                self.assertEqual([row for row in rows if row['differ']], [])

    def test_similar(self):
        def found(query):
            html = plain(client.get(f'/similar?{query}').get_data(as_text=True))
            self.assertIn('<td>Alexander polynomial</td>', html)
            return re.findall(r'<li><a href="/[?]([^"]*)"', html)

        with app_config(COMPUTE_TIMEOUT=0, COMPUTE_WAIT=600):
            client = APP.test_client()
            queries = [f'{query}&lazy_disks=true' for query in ('link=4_1', 'link=m6_1_2', TREFOIL, LARGER_TREFOIL)]
            for query in queries:
                self.assertEqual(client.get(f'/?{query}').status_code, 200)
            self.assertEqual(found(queries[0]), [])
            self.assertEqual([unquote(unescape(query)) for query in found(queries[2])], [queries[3]])


class TestMoves(unittest.TestCase):

    def test_different_by_the_polynomial(self):
        """In both orders and without a try. The result comes back from JSON."""
        for a, b, *values in (('4_1', 'm6_1_2', '-1 + 3t - t^2', '-2 + 5t - 2t^2'),
                              ('m5_2_1', 'm3_1', '2 - 3t + 2t^2', '1 - t + t^2'),
                              ('unknot', 'K13n3523', '1', '-2 + 5t - 2t^2')):
            for pair, wanted in (((a, b), values), ((b, a), values[::-1])):
                with self.subTest(pair=pair), \
                        mock.patch('legendrian_links.web.moves.compare_legendrian_knots') as never:
                    result = test_moves_pages.search(*pair)
                    never.assert_not_called()
                    self.assertEqual((result.answer, result.reason, result.values, result.tries, result.page),
                                     ('different', 'ALEXANDER_POLYNOMIAL', tuple(wanted), (), ''))
                    self.assertEqual(MovesResult.from_data(json.loads(json.dumps(result.data())), ''), result)

    def test_values_of_the_other_answers(self):
        for pair, answer in ((('m3_1', '4_1'), 'different'), (('m3_1', 'm3_1&reverse_front=true'), 'same'),
                             ((test_moves_pages.P, test_moves_pages.Q), 'undecided')):
            result = test_moves_pages.search(*pair)
            self.assertEqual((result.answer, result.values), (answer, ()))

    def test_equal_polynomials_decide_nothing(self):
        """The second pair has equal polynomials too, and its augmentations tell it apart."""
        result = test_moves_pages.search(*test_moves_pages.NO_LINK_PAIR)
        self.assertEqual((result.answer, result.reason), ('undecided', 'NO_LINK'))
        self.assertTrue(result.tries)
        result = test_moves_pages.search('unknot', 'K14n15581')
        self.assertEqual((result.answer, result.reason, result.tries), ('different', 'AUGMENTATION_CATEGORY', ()))

    def test_a_missing_polynomial_is_no_difference(self):
        for limit in (4, 5, 40):    # without the polynomials of both, of the larger one, and of none
            for pair in (('m3_1', LARGER_TREFOIL), (LARGER_TREFOIL, 'm3_1')):
                with self.subTest(limit=limit, pair=pair), mock.patch.object(compute, 'MAX_ALEXANDER_GRID', limit):
                    # Not the cached search, which could have been run with another limit
                    result = test_moves_pages.search.__wrapped__(*pair)
                    self.assertEqual((result.answer, result.values), ('same', ()))

    def test_diagrams_of_one_knot(self):
        answers = [test_moves_pages.search(a, b).answer for a, b in variants()]
        self.assertNotIn('different', answers)
        self.assertGreater(answers.count('same'), 10)

    def test_page(self):
        with app_config(COMPUTE_TIMEOUT=0, COMPUTE_WAIT=600):
            client = APP.test_client()
            # The second time from the store
            for _ in range(2):
                html = plain(client.get('/moves?a=4_1&b=m6_1_2').get_data(as_text=True))
                self.assertIn('<b>These are different Legendrian knots:</b> their Alexander polynomials differ, so '
                              'they are different even as smooth knots.', html)
                self.assertIn('The first one has -1 + 3t - t^2, and the second one has -2 + 5t - 2t^2.',
                              re.sub('<sup>(.*?)</sup>', r'^\1', html).replace('<span class="wrap">', '')
                              .replace('</span>', ''))
                for text in ('|rot|', 'did not decide', '/steps?', 'python-code'):
                    self.assertNotIn(text, html)
            html = plain(client.get('/moves?a=m3_1&b=4_1').get_data(as_text=True))
        self.assertIn('<b>These are different Legendrian knots:</b> the first one has tb = 1 and |rot| = 0, and the '
                      'second one has tb = -3 and |rot| = 0.</p>', html)
        self.assertNotIn('Alexander', html)


if __name__ == '__main__':
    unittest.main()
