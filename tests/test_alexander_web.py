"""The Alexander polynomial in the web app: on the results page, in the exports and in the search.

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

import legendrian_links as ll
from legendrian_links.web import compute
from legendrian_links.web.app import APP
from legendrian_links.web.compute import (
    compute_results,
    format_t_polynomial,
    format_z_polynomial,
    get_alexander_context,
    search_text,
)
from legendrian_links.web.export import to_csv, to_json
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
    small = re.fullmatch(r'<small>(.*)</small>', value)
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


if __name__ == '__main__':
    unittest.main()
