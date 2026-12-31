"""The transverse pushoff on the results page and in the JSON export.

The values in KNOTS come from transverse.transverse_pushoff. TestAgainstBurau checks the braids in a second way: the
reduced Burau matrices give the Alexander polynomial on the page."""
import json
import random
import re
import unittest
from functools import cache
from unittest import mock

import pytest
import sympy
from sympy.polys.matrices import DomainMatrix

import legendrian_links as ll
from legendrian_links.web import compute
from legendrian_links.web.compute import MAX_PUSHOFF_GRID, build_plat, results_data
from test_plat_pages import PageTest
from test_web_features import request_of

UNKNOT = 'n_strands=2&crossings='
TREFOIL = 'n_strands=4&crossings=1,1,1'
STABILIZED_UNKNOT = 'n_strands=4&crossings=0,1'
STABILIZED_TREFOIL = 'n_strands=4&crossings=0,1,1,1'
SIZE_40 = ('n_strands=4&crossings=2,0,1,0,0,1,2,2,1,1,2,2,2,1,2,2,2,2,2,1,1,1,1,0,2,2,'
           '0,1,0,1,2,0,1,0,0,1,1,2,2,0,1,2,0,2,0,1,2,2,2,1,1,0,2')
SIZE_41 = f"n_strands=4&crossings={','.join(['1'] * 39)}"
TWO_COMPONENTS = 'link=m3_1&n_copy=2'
ONE_HANDLE = 'n_strands=4&crossings=1,1,1&num_strands_per_handle=2'

# For each knot as it is drawn and then reversed: tb, rot, sl, the number of strands and the word
KNOTS = {
    UNKNOT: ((-1, 0, -1, 1, []), (-1, 0, -1, 1, [])),
    TREFOIL: ((1, 0, 1, 3, [1, 2, 1, 2]), (1, 0, 1, 2, [1, 1, 1])),
    # By hand: as drawn sl = -2 + 1 = -1. Reversed sl = -2 - 1 = -3, and the word -1 on 2 strands is the stabilization
    # of the braid with 1 strand
    STABILIZED_UNKNOT: ((-2, -1, -1, 1, []), (-2, 1, -3, 2, [-1])),
    STABILIZED_TREFOIL: ((0, -1, 1, 2, [1, 1, 1]), (0, 1, -1, 4, [2, 3, -1, 2, 3])),
    f'{STABILIZED_TREFOIL}&reverse_front=true': (
        (0, -1, 1, 3, [1, 2, 1, 2]), (0, 1, -1, 3, [-2, 1, 1, 1, 2, -1])),
    'link=m5_2_1': ((1, 0, 1, 3, [1, -2, 1, 2, 2, 2]), (1, 0, 1, 4, [1, 1, 2, 3, -1, 2, 3])),
}


def section(html):
    """The section of a results page about the pushoff."""
    parts = re.findall('<section id="transverse-pushoff">(.*?)</section>', html, re.DOTALL)
    assert len(parts) == 1, len(parts)
    return parts[0]


def braids(html):
    """The braids that a part of a page shows, by name: the number of strands and the word, as the copy button copies
    it. An empty word has no box."""
    found = {}
    named = re.findall(r'<p id="[^"]+">([^<]+), on (\d+) strands <button [^>]*data-copy-from="([^"]+)"', html)
    for name, strands, box in named:
        found[name] = int(strands), re.search(f'<pre class="code long" id="{box}"[^>]*>(.*?)</pre>', html)[1]
    for name in re.findall('<p>([^<]+): 1 strand and no crossings, so its word is empty.</p>', html):
        found[name] = 1, ''
    assert html.count('<pre') == html.count('<button') == sum(bool(word) for _, word in found.values())
    return found


def rows(html):
    """The rows of the section, as drawn and reversed: tb, rot, sl, the number of strands and the word."""
    _, *parts = re.split('<h3>(As drawn|Reversed)</h3>', section(html))
    assert parts[::2] == ['As drawn', 'Reversed']
    found = []
    for title, part in zip(parts[::2], parts[1::2], strict=True):
        numbers = tuple(map(int, re.search(r'<p>tb = (-?\d+), rot = (-?\d+), sl = (-?\d+)</p>', part).groups()))
        shown = braids(part)
        n_strands, word = shown.pop(f'Braid for the knot {title.lower()}', (None, None))
        assert not shown, shown
        found.append((*numbers, n_strands, json.loads(f'[{word}]') if word is not None else None))
    return found


def exported(client, query):
    return json.loads(client.get(f'/export.json?{query}').data)['transverse_pushoff']


class PushoffTest(PageTest):

    def rows(self, query):
        response = self.client.get(f'/?{query}&lazy_disks=true')
        self.assertEqual(response.status_code, 200)
        return rows(response.get_data(as_text=True))

class TestValues(PushoffTest):

    def test_page_and_export(self):
        for query, both in KNOTS.items():
            found, data = self.rows(query), exported(self.client, f'{query}&lazy_disks=true')
            self.assertIsNone(data['reason'])
            for key, row, values in zip(('as_drawn', 'reversed'), found, both, strict=True):
                with self.subTest(query=query, orientation=key):
                    self.assertEqual(row, values)
                    *_, sl, n_strands, word = values
                    self.assertEqual(data[key], {'self_linking': sl, 'n_strands': n_strands, 'word': word})

    def test_flips_exchange_the_rows(self):
        for query in KNOTS:
            with self.subTest(query=query):
                drawn, flipped = self.rows(query), self.rows(f'{query}&orientation_flips=true')
                self.assertEqual(flipped, drawn[::-1])

    def test_repeated_argument(self):
        """The first value counts."""
        for flips, first_rot in (('orientation_flips=true&orientation_flips=false', 1),
                                 ('orientation_flips=false&orientation_flips=true', -1)):
            found = self.rows(f'{STABILIZED_UNKNOT}&{flips}')
            self.assertEqual([row[1] for row in found], [first_rot, -first_rot])

    def test_always_there(self):
        for query in ('link=m3_1&auto_dgas=lch', 'link=m3_1&lazy_disks=true', TWO_COMPONENTS, ONE_HANDLE,
                      f'{SIZE_41}&lazy_disks=true'):
            html = self.client.get(f'/?{query}').get_data(as_text=True)
            self.assertEqual(html.count('<a href="#transverse-pushoff">Transverse pushoff</a>'), 1)
            self.assertIn('<h2>Transverse pushoff</h2>', section(html))

    def test_how_to_read_a_word(self):
        """The sentence is there where a word is, and nowhere else."""
        sentence = 'A word is read from left to right: k stands for the generator σ<sub>k</sub>'
        for url, there in ((f'/?{TREFOIL}', 1), (f'/?{TWO_COMPONENTS}', 0), (f'/?{SIZE_41}&lazy_disks=true', 0)):
            self.assertEqual(self.client.get(url).get_data(as_text=True).count(sentence), there, url)

    def test_context_without_a_request(self):
        """The values come from the diagram alone, also after reverse_front and a flip."""
        plat = ll.PlatDiagram(4, [0, 1, 1, 1], reverse_front=True, orientation_flips=[True], lazy_disks=True)
        data = results_data(request_of('link=m3_1'), compute.get_template_context(plat))['transverse_pushoff']
        drawn, other = KNOTS[f'{STABILIZED_TREFOIL}&reverse_front=true']
        self.assertEqual([data['as_drawn']['word'], data['reversed']['word']], [other[4], drawn[4]])


class TestLimits(PushoffTest):

    def test_several_components_and_handles(self):
        for query, reason in ((TWO_COMPONENTS, 'The web app gives the transverse pushoff only for knots, and this link '
                                               'has 2 components'),
                              (ONE_HANDLE, 'The web app gives the transverse pushoff only for knots in R³, and this '
                                           'diagram has 1-handles')):
            with self.subTest(query=query):
                html = self.client.get(f'/?{query}').get_data(as_text=True)
                self.assertIn(f'<p>{reason}.</p>', section(html))
                for text in ('sl =', '<h3>', 'The theorems used here'):
                    self.assertNotIn(text, section(html))
                self.assertEqual(exported(self.client, query), {'as_drawn': None, 'reversed': None, 'reason': reason})

    def test_largest_grid(self):
        found = self.rows(SIZE_40)
        self.assertEqual([row[:4] for row in found], [(-9, 0, -9, 15), (-9, 0, -9, 20)])
        for _, _, sl, n_strands, word in found:
            self.assertEqual(sum(1 if k > 0 else -1 for k in word) - n_strands, sl)

    def test_grid_that_is_too_large(self):
        query = f'{SIZE_41}&lazy_disks=true'
        with mock.patch.object(compute, 'transverse_pushoff', side_effect=AssertionError):
            html = self.client.get(f'/?{query}').get_data(as_text=True)
            data = exported(self.client, query)
        self.assertEqual(rows(html), [(37, 0, 37, None, None)] * 2)
        self.assertIn(f'<p>{data["reason"]}.</p>', section(html))
        self.assertIn(f'at most {MAX_PUSHOFF_GRID}, and the grid of this diagram has size 41.', data['reason'])
        self.assertEqual(MAX_PUSHOFF_GRID, 40)
        for orientation in ('as_drawn', 'reversed'):
            self.assertEqual(data[orientation], {'self_linking': 37, 'n_strands': None, 'word': None})

    def test_a_braid_with_another_number_is_an_error(self):
        plat = build_plat(request_of(f'{TREFOIL}&lazy_disks=true'))
        with (mock.patch.object(compute, 'transverse_pushoff', return_value=ll.transverse.Braid(2, (1,))),
              self.assertRaisesRegex(RuntimeError, 'sl = -1, but tb - rot = 1')):
            compute.get_pushoff_context(plat)


class TestElsewhere(PushoffTest):

    def test_nothing_new_elsewhere(self):
        """The CSV and LaTeX exports, the search and /compare, whose rows are those of the other invariants."""
        query = f'{STABILIZED_TREFOIL}&lazy_disks=true'
        for url in (f'/export.csv?{query}', f'/export.tex?{query}', f'/similar?{query}',
                    '/compare?a=m3_1&b=m3_1%26orientation_flips%3Dtrue'):
            text = self.client.get(url).get_data(as_text=True).lower()
            for word in ('pushoff', 'self-linking', 'self_linking', 'stabilization'):
                self.assertNotIn(word, text)
        self.assertEqual(json.loads(self.client.get('/api/search?q=pushoff').data)['saved'], [])


T = sympy.symbols('t')
POLYNOMIALS = sympy.ZZ[T]


@cache
def burau(n_strands, k):
    """The matrix of the letter k in the reduced Burau representation, times t if k < 0, over the integer polynomials in
    t. That of sigma_i is the identity except for column i, which has -t, -t, -1 in the rows i - 1, i, i + 1, as far as
    they exist (J. Birman and T. Brendle, "Braids: a survey", arXiv:math/0409205v2, p. 46)."""
    place, size = abs(k) - 1, n_strands - 1
    diagonal, column = (1, (-T, -T, -1)) if k > 0 else (T, (-T, -1, -1))
    entries = [[diagonal if row == other else 0 for other in range(size)] for row in range(size)]
    for row, entry in zip(range(place - 1, place + 2), column, strict=True):
        if 0 <= row < size:
            entries[row][place] = entry
    return DomainMatrix.from_Matrix(sympy.Matrix(entries)).convert_to(POLYNOMIALS)


def alexander_of_braid(n_strands, word):
    """The Alexander polynomial of the closure of a braid, as det(M - I) / (1 + t + ... + t^(n - 1)) for its reduced
    Burau matrix M (Birman and Brendle, (15) on p. 47), in the form of normal_form."""
    if n_strands == 1:
        return sympy.Poly(1, T)
    one = DomainMatrix.eye(n_strands - 1, POLYNOMIALS).to_dense()
    product = one
    for k in word:
        product = product * burau(n_strands, k)
    # Each inverse was multiplied by t
    difference = product - POLYNOMIALS.from_sympy(T**sum(k < 0 for k in word)) * one
    quotient, rest = sympy.div(sympy.Poly(POLYNOMIALS.to_sympy(difference.det()), T),
                               sympy.Poly(sum(T**power for power in range(n_strands)), T))
    assert rest.is_zero
    return normal_form(quotient)


def normal_form(polynomial):
    """A polynomial in t without a factor t and with a positive constant term."""
    while polynomial.eval(0) == 0:
        polynomial = sympy.quo(polynomial, sympy.Poly(T, T))
    return polynomial if polynomial.eval(0) > 0 else -polynomial


def random_knots(seed, number):
    """Requests of random plats with one component. Crossings with odd numbers, between two cusps, are more frequent,
    so that fewer of the knots are unknots."""
    rng = random.Random(seed)
    while number:
        n_strands = rng.choice((4, 6))
        crossings = rng.choices(range(n_strands - 1), [1 + 3 * (k % 2) for k in range(n_strands - 1)],
                                k=rng.randrange(4, 11))
        if len(ll.PlatDiagram(n_strands, crossings, lazy_disks=True).knots) == 1:
            yield f"n_strands={n_strands}&crossings={','.join(map(str, crossings))}"
            number -= 1


class TestAgainstBurau(PageTest):

    def test_random_knots(self):
        self.check_knots(seed=22, number=12)

    @pytest.mark.slow
    def test_more_random_knots(self):
        self.check_knots(seed=8, number=60)

    def check_knots(self, seed, number):
        seen = set()
        for query in random_knots(seed, number):
            data = json.loads(self.client.get(f'/export.json?{query}&lazy_disks=true').data)
            text = data['alexander_polynomial']['polynomial']
            wanted = normal_form(sympy.Poly(sympy.sympify(re.sub(r'(\d)t', r'\1*t', text).replace('^', '**')), T))
            component, = data['diagram']['components']
            for key, sign in (('as_drawn', 1), ('reversed', -1)):
                pushoff = data['transverse_pushoff'][key]
                with self.subTest(query=query, orientation=key):
                    self.assertEqual(alexander_of_braid(pushoff['n_strands'], pushoff['word']), wanted)
                    writhe = sum(1 if k > 0 else -1 for k in pushoff['word'])
                    self.assertEqual(writhe - pushoff['n_strands'], pushoff['self_linking'])
                    self.assertEqual(component['tb'] - sign * component['rot'], pushoff['self_linking'])
            seen.add(text)
        self.assertGreater(len(seen), 4)


if __name__ == '__main__':
    unittest.main()
