"""The pages of the web app about one plat: plat_pages.py, the addresses /rulings and /linearized and their files, and
the links to them on the results page."""
import json
import random
import re
import threading
import time
import unittest
from html import unescape
from pathlib import Path
from unittest import mock
from urllib.parse import parse_qsl, urlencode

import sympy
from werkzeug.datastructures import MultiDict

import legendrian_links as ll
from legendrian_links import aug_sweep
from legendrian_links.linearized_pages import save_linearized_homology
from legendrian_links.ruling_pages import save_rulings
from legendrian_links.utils import SweepLimitError
from legendrian_links.web import jobs, plat_pages
from legendrian_links.web.app import APP, page_request_from, with_page_links
from legendrian_links.web.compute import page_mark
from legendrian_links.web.jobs import ComputationOutOfMemory, ComputationTimeout
from legendrian_links.web.plat_pages import PageOutcome, make_page, page_key, page_kind, page_plat
from legendrian_links.web.store import ResultStore
from test_page_scripts import PageReader
from test_web_features import app_config, temporary_folder

POLYFILLABLE = 'link=polyfillable'
FLIPPED = f'{POLYFILLABLE}&orientation_flips=false,true'
REVERSED = f'{POLYFILLABLE}&reverse_front=true'
ROT_1 = 'n_strands=4&crossings=1,2,0,0,1,1'
ONE_HANDLE = 'n_strands=4&crossings=1,1,1&num_strands_per_handle=2'
GRID = 'grid_x=5,4,3,2,1&grid_o=2,1,5,4,3'
FIFTEEN = f"n_strands=4&crossings={','.join('1' * 15)}"
# What a page says when a limit or Stop ended it, unless the reason gives the number of augmentations
NOT_NONE = {'rulings': 'This does not mean that there are no rulings.',
            'linearized': 'This does not mean that there are no augmentations.'}
KINDS = ('rulings', 'linearized')

# Diagram, rho, polynomial, and the switches of the rulings, or of the first one and the number of all
RULINGS = [
    ('link=m3_1', 0, 'z² + 2', [(1, 2, 3), (1,), (3,)], 3),
    (POLYFILLABLE, 0, '2z² + 2', [(1, 6, 7), (1,), (3, 4, 7), (7,)], 4),
    (FLIPPED, 0, 'z² + 2', [(1, 6, 7), (1,), (7,)], 3),
    (REVERSED, 0, '2z² + 2', [(1, 2, 7), (1, 4, 5), (1,), (7,)], 4),
    ('link=4_1', 0, '1', [(7,)], 1),
    ('link=4_1', 1, 'z² + 1', [(3, 4, 7), (7,)], 2),
    ('link=m3_1&n_copy=2', 0, 'z⁶ + 6z⁴ + 9z² + 4', [(3, 6, 7, 8, 9, 10, 11, 14)], 20),
    (ROT_1, 1, 'z', [(3, 6)], 1),
    (ROT_1, 2, '0', [], 0),
    ('link=m10_132_v', 0, '0', [], 0),
]
# The front and the degrees of the crossings of the polyfillable link, as it is, with a flip, and turned around
POLYFILLABLE_FRONTS = {
    POLYFILLABLE: ([3, 1, 2, 2, 1, 3, 3], [0, -1, 0, 0, 1, 0, 0]),
    FLIPPED: ([3, 1, 2, 2, 1, 3, 3], [0, -2, -1, 1, 2, 0, 0]),
    REVERSED: ([3, 3, 1, 2, 2, 1, 3], [0, 0, -1, 0, 0, 1, 0]),
}
# Diagram, p, and the number of augmentations for each polynomial
HOMOLOGY = [
    ('link=m3_1', 2, {'q + 2': 5}),
    ('link=m3_1', 3, {'q + 2': 10}),
    ('link=m3_1&aug_fill_na=0', 2, {'q + 2': 5}),
    ('link=4_1', 2, {'2q + q⁻¹': 2}),
    ('link=m5_2_1', 2, {'q² + q + q⁻²': 1}),
    (POLYFILLABLE, 2, {'3q + 4 + q⁻¹': 2, 'q + 1': 2, '2q + 3 + q⁻¹': 2, '2q + 2': 6}),
    (POLYFILLABLE, 3, {'3q + 4 + q⁻¹': 3, 'q + 1': 6, '2q + 3 + q⁻¹': 6, '2q + 2': 21}),
    (FLIPPED, 2, {'q² + 3q + 2 + q⁻¹ + q⁻²': 2, '2q + 2': 3}),
    ('link=m3_1&n_copy=2', 2, {'3q + 8 + q⁻¹': 10, '2q + 7 + q⁻¹': 30, '2q + 6': 80, 'q + 5': 204}),
    ('link=m10_132_v', 2, {}),
]


def rulings_url(diagram, rho, page='/rulings'):
    return f'{page}?{diagram}&rulings=true&ruling_rho={rho}'


def homology_url(diagram, p, page='/linearized'):
    return f'{page}?{diagram}&coeff_mod={p}'


def args_of(query):
    return MultiDict(parse_qsl(query, keep_blank_values=True))


def request(kind, query):
    return page_request_from(kind, args_of(query))


def plain(html):
    """A page with one space for all white space."""
    return ' '.join(html.split())


def page_data(html):
    """The data of one of the two pages."""
    return json.loads(PageReader(html).scripts[0])


def numbers(data):
    """How many augmentations each polynomial of a page of the linearized homology has."""
    found = {group['polynomial']: int(re.search(r': ([\d,]+) augmentation', group['heading'])[1].replace(',', ''))
             for group in data['groups']}
    assert len(found) == len(data['groups'])
    return found


def number_of_all(data):
    """The number of all augmentations that the page names."""
    there = re.match(r'There (?:is|are) (no|[\d,]+) Z-graded augmentation', data['summary'][1])[1]
    return 0 if there == 'no' else int(there.replace(',', ''))


def expression(text):
    """A polynomial as the pages or the exports write it."""
    plain_powers = re.sub('[⁻⁰¹²³⁴⁵⁶⁷⁸⁹]+', lambda power: '**(' + power[0].translate(
        str.maketrans('⁻⁰¹²³⁴⁵⁶⁷⁸⁹', '-0123456789')) + ')', text.replace('^', '**'))
    return sympy.expand(re.sub(r'(\d)([qz])', r'\1*\2', plain_powers))


class PageTest(unittest.TestCase):
    """Tests without a limit, so that a page is made in this process, where they can replace parts of it."""

    CONFIG: dict = {}

    def setUp(self):
        self.client = APP.test_client()
        config = app_config(COMPUTE_TIMEOUT=0, COMPUTE_WAIT=600, **self.CONFIG)
        config.__enter__()
        self.addCleanup(config.__exit__, None, None, None)

    def data(self, address):
        """The data of a complete page."""
        response = self.client.get(address)
        self.assertEqual(response.status_code, 200, address)
        self.assertEqual(response.headers['X-Complete-Page'], 'true')
        return page_data(response.get_data(as_text=True))

    def app_page(self, address, status):
        """The text of a page of the app, which is no file and no page of a plat."""
        response = self.client.get(address)
        html = plain(response.get_data(as_text=True))
        self.assertEqual(response.status_code, status, html)
        for header in ('X-Complete-Page', 'Content-Disposition'):
            self.assertNotIn(header, response.headers)
        self.assertIn('<link rel="stylesheet" href="/static/app.css">', html)
        self.assertRegex(html, r'<a href="/\?[^"]*">Show the results page</a>')
        return html


# Finished pages stay in memory for a while, and a file for them takes time
NO_STORE = {'STORE': ResultStore(None)}


class TestValues(PageTest):

    CONFIG = NO_STORE

    def test_rulings(self):
        for diagram, rho, polynomial, switches, number in RULINGS:
            with self.subTest(diagram=diagram, rho=rho):
                data = self.data(rulings_url(diagram, rho))
                self.assertIn(f'The ruling polynomial is {polynomial}.', data['summary'])
                self.assertEqual((data['rho'], data['number'], len(data['rulings'])), (rho, str(number), number))
                listed = [tuple(ruling['switches']) for ruling in data['rulings']]
                self.assertEqual(listed if len(switches) == number else listed[:1], switches)
                terms = sum(sympy.Symbol('z') ** ruling['power'] for ruling in data['rulings'])
                self.assertEqual(terms, expression(polynomial))
                self.assertEqual(data['noRuling'] is None, number > 0)
                if number == 0:
                    self.assertEqual(data['numberText'], 'This front has no such ruling.')
                    self.assertIn('has no ρ-graded augmentation to any field', data['noRuling'])

    def test_fronts(self):
        for diagram, (front, degrees) in POLYFILLABLE_FRONTS.items():
            with self.subTest(diagram=diagram):
                rulings, homology = self.data(rulings_url(diagram, 0)), self.data(homology_url(diagram, 2))
                self.assertEqual((rulings['places'], rulings['degrees']), (front, degrees))
                self.assertEqual((homology['places'], homology['degrees'][:-3]), (front, degrees))

    def test_linearized_homology(self):
        for diagram, p, wanted in HOMOLOGY:
            with self.subTest(diagram=diagram, p=p):
                data = self.data(homology_url(diagram, p))
                self.assertEqual((data['p'], numbers(data)), (p, wanted))
                self.assertEqual(number_of_all(data), sum(wanted.values()))

    def test_default_prime_and_bare_address(self):
        self.assertEqual(self.data('/linearized?link=m3_1')['p'], 2)
        self.assertEqual(self.data('/linearized'), self.data('/linearized?link=m3_1'))

    def test_pages_are_those_of_python(self):
        """Every part of the diagram counts, and the file has the same bytes as the page."""
        temporary = temporary_folder('web')
        self.addCleanup(temporary.cleanup)
        folder = Path(temporary.name)
        pd = ll.PlatDiagram(4, [1, 2, 2, 1], n_copy=2, reverse_front=True, lazy_disks=True,
                            orientation_flips=[True, False, False, False])
        diagram = 'n_strands=4&crossings=1,2,2,1&n_copy=2&reverse_front=true&orientation_flips=true,false,false,false'
        label = 'plat 4: 1,2,2,1 · 2-copy · front reversed · knot 0 reversed'
        stem = 'plat_4_1_2_2_1_2-copy_front_reversed_knot_0_reversed'
        save_rulings(folder / 'rulings', pd, 1, title=f'Normal rulings of {label}, ρ = 1')
        save_linearized_homology(folder / 'linearized', pd, 3, title=f'Linearized homology of {label} over F₃')
        for kind, url, name in (('rulings', rulings_url(diagram, 1, ''), f'rulings_{stem}_rho_1'),
                                ('linearized', homology_url(diagram, 3, ''), f'linearized_homology_{stem}_mod_3')):
            with self.subTest(kind=kind):
                shown, saved = (self.client.get(f'/{start}{kind}{url}') for start in ('', 'export.'))
                self.assertEqual(shown.data, (folder / kind).read_bytes())
                self.assertEqual((shown.mimetype, saved.data), ('text/html', shown.data))
                self.assertNotIn('Content-Disposition', shown.headers)
                self.assertEqual(saved.headers['Content-Disposition'], f'attachment; filename="{name}.html"')

    def test_no_dga_and_no_disks(self):
        """The plat of a page has neither, whatever the address computes."""
        query = 'link=m3_1&auto_dgas=lch,rsft&spec_poly=true&aug_fill_na=1&rulings=true&ruling_rho=0&sh=true'
        for kind in KINDS:
            with (mock.patch.object(ll.PlatDiagram, 'set_lch', side_effect=AssertionError),
                  mock.patch.object(ll.PlatDiagram, 'set_rsft', side_effect=AssertionError)):
                pd = page_plat(request(kind, query))
            self.assertTrue(pd.lazy_disks)
            self.assertIsNone(pd.lch_dga)
            self.assertIsNone(pd.rsft_dga)


def random_queries(seed, number):
    """Random plats with their options, as pairs (URL arguments, number of components)."""
    rng = random.Random(seed)
    for i in range(number):
        copies = 2 if i % 6 == 0 else 1
        n_strands = 4 if copies == 2 else rng.choice((4, 6))
        crossings = [rng.randrange(n_strands - 1) for _ in range(rng.randrange(1, 4 if copies == 2 else 9))]
        query = (f"n_strands={n_strands}&crossings={','.join(map(str, crossings))}&n_copy={copies}"
                 f"&reverse_front={rng.choice(('true', 'false'))}")
        components = ll.PlatDiagram(n_strands, crossings, n_copy=copies, lazy_disks=True).n_components
        flips = ','.join(rng.choice(('true', 'false')) for _ in range(components))
        yield (f'{query}&orientation_flips={flips}&rulings=true&ruling_rho={rng.randrange(3)}'
               f'&coeff_mod={rng.choice((2, 3))}&auto_dgas=lch&lin_only=true', components)


class TestAgainstTheExport(PageTest):
    """The results page finds the same numbers in other ways: the polynomials from the DGA with its disks, and the
    number of rulings without a list."""

    CONFIG = NO_STORE
    SEED = 1257

    def compare_rulings(self, query, row):
        if row['polynomial'] is None:
            self.assertIn('rulings are not defined for rho', self.app_page(f'/rulings?{query}', 400))
            return
        data = self.data(f'/rulings?{query}')
        self.assertEqual((data['rho'], data['number'], len(data['rulings'])),
                         (row['rho'], str(row['count']), min(row['count'], 100)))
        polynomial = re.fullmatch(r'The ruling polynomial is (.*)\.', data['summary'][2])[1]
        self.assertEqual(expression(polynomial), expression(row['polynomial']))

    def compare_homology(self, query, result):
        dga, = result['dgas']
        if any(component['rot'] for component in result['diagram']['components']):
            self.assertEqual((dga['n_augs'], dga['lin_polys']), (0, []))
            self.assertIn('has the rotation number', self.app_page(f'/linearized?{query}', 400))
            return
        data = self.data(f'/linearized?{query}')
        self.assertEqual((data['p'], number_of_all(data), sum(numbers(data).values())),
                         (dga['coeff_mod'], dga['n_augs'], dga['n_augs']))
        self.assertEqual({expression(text) for text in numbers(data)}, {expression(text) for text in dga['lin_polys']})
        self.assertEqual(data['places'], result['diagram']['front_crossings'])

    def test_random_plats(self):
        n_links = n_with_augmentations = 0
        for query, components in random_queries(self.SEED, 30):
            with self.subTest(query=query):
                result = json.loads(self.client.get(f'/export.json?{query}').data)
                self.compare_rulings(query, result['rulings'][0])
                self.compare_homology(query, result)
                n_links += components > 1
                n_with_augmentations += result['dgas'][0]['n_augs'] > 0
        self.assertGreaterEqual(n_links, 10)
        self.assertGreaterEqual(n_with_augmentations, 10)


class TestRefused(PageTest):

    def refused(self, address, reason, title='', limit=None):
        """The page and the file are both refused with this reason, and nothing starts. With limit, the name of a Python
        function or '', the link is too large. Only save_linearized_homology, whose reason gives the number of
        augmentations, goes without the sentence of NOT_NONE."""
        kind, _, query = address.lstrip('/').partition('?')
        for start in ('/', '/export.'):
            with self.subTest(address=start + address):
                html = unescape(self.app_page(f'{start}{kind}?{query}', 400))
                self.assertIn(reason, html)
                self.assertIn(f'<h1 class="wrap">{title}', html)
                self.assertEqual('This does not mean' in html, limit in ('', 'save_rulings'))
                self.assertEqual(NOT_NONE[kind] in html, limit in ('', 'save_rulings'))
                self.assertEqual('In Python, <code>' in html, bool(limit))
                if limit:
                    self.assertIn(f'In Python, <code>{limit}</code> takes a larger <code>max_', html)

    def test_not_defined(self):
        with mock.patch('legendrian_links.web.app.make_page', side_effect=AssertionError):
            self.refused(rulings_url(ROT_1, 0), 'rho has to divide 2 rot of every component, and the rotation numbers '
                         'are [1].', 'Normal rulings of plat 4: 1,2,0,0,1,1, ρ = 0')
            self.refused(homology_url(ROT_1, 2), 'Component 0 has the rotation number 1,', 'Linearized homology of')
            for rho in (0, 1):
                self.refused(rulings_url(ONE_HANDLE, rho), 'is for plats in R^3, without 1-handles')
            self.refused(homology_url(ONE_HANDLE, 2), 'is for links in R^3, without 1-handles')

    def test_wrong_arguments(self):
        with mock.patch('legendrian_links.web.app.make_page', side_effect=AssertionError):
            needs = 'This page needs rulings=true and one value of rho, such as ruling_rho=0. The address '
            for query, reason in (('link=m3_1', 'does not have rulings=true.'),
                                  ('link=m3_1&ruling_rho=0', 'does not have rulings=true.'),
                                  ('link=m3_1&rulings=false&ruling_rho=0', 'does not have rulings=true.'),
                                  ('link=m3_1&rulings=true', 'gives no rho.'),
                                  ('link=m3_1&rulings=true&ruling_rho=0,1', 'gives 0, 1.')):
                self.refused(f'/rulings?{query}', needs + reason)
            for query in ('coeff_mod=0', 'lch_signs=true', 'lch_signs=true&coeff_mod=3', 'coeff_mod=0&lazy_disks=true',
                          'lch_signs=true&lazy_disks=true'):
                self.refused(f'/linearized?link=m3_1&{query}', 'coeff_mod has to be a prime. The address asks for LCH '
                             'over the integers')
            self.refused(homology_url('link=m3_1', 4), 'coeff_mod must be a prime')
            for url in (rulings_url(f'{POLYFILLABLE}&orientation_flips=true', 0),
                        homology_url(f'{POLYFILLABLE}&orientation_flips=true', 2)):
                self.refused(url, 'orientation_flips gives 1 value, but the link has 2 components')

    def test_wrong_name(self):
        """The links to choose from keep the kind of page and its number."""
        for url in (rulings_url('link=3_1', 1), homology_url('link=3_1', 3)):
            html = self.app_page(url, 400)
            self.assertIn('No link here is called', html)
            choice, = re.findall(r'<li><a href="([^"]*)">m3_1</a>', html)
            data = self.data(unescape(choice))
            self.assertEqual((data.get('rho'), data.get('p')), (1, None) if 'rulings' in url else (None, 3))

    def test_ignored_arguments(self):
        html = self.app_page(rulings_url('link=m3_1&max_pairings=5', '0,1'), 400)
        self.assertIn('The URL argument &#39;max_pairings&#39; is not one the page reads', html)

    def test_too_large(self):
        """The results page shows a polynomial for the first link."""
        copy = 'link=m3_1&n_copy=4'
        row, = json.loads(self.client.get(rulings_url(copy, 0, '/export.json')).data)['rulings']
        self.assertEqual(row['count'], 6483)
        self.refused(rulings_url(copy, 0), 'keeps more than max_pairings = 100000 pairings',
                     'Normal rulings of m3_1 · 4-copy, ρ = 0', limit='save_rulings')
        self.refused(homology_url(FIFTEEN, 2), 'There are 21,845 Z-graded augmentations over F_2, more than '
                     'max_augmentations = 10,000.', 'Linearized homology of plat', limit='save_linearized_homology')
        self.assertIsNone(APP.config['STORE'].get_pair(page_key(
            request('linearized', homology_url(FIFTEEN, 2, '')[1:]), APP.config['CODE_FINGERPRINT'])))

    def test_too_large_for_limits_that_are_no_arguments(self):
        """Python takes no larger limit for these two."""
        error = SweepLimitError('give a larger max_matrices', 'max_matrices')
        with mock.patch.object(aug_sweep, 'plat_count', side_effect=error):
            self.refused(homology_url('link=m3_1', 2), 'The front is too large to count its augmentations.', limit='')
        error = SweepLimitError('give a larger max_terms', 'max_terms')
        with mock.patch.object(ll.PlatDiagram, 'set_lch', side_effect=error):
            self.refused(homology_url('link=4_1', 2), 'its differential has too many terms.', limit='')


class TestKeysAndNames(PageTest):

    def test_key(self):
        def key(kind, query, code='now'):
            return page_key(request(kind, query), code)

        rulings, homology = 'rulings=true&ruling_rho=0', 'coeff_mod=2'
        first = {'rulings': key('rulings', f'link=m3_1&{rulings}'), 'linearized': key('linearized', 'link=m3_1')}
        for kind in KINDS:
            for more in ('auto_dgas=lch,rsft&spec_poly=true&lin_only=true', 'aug_fill_na=1', 'sh=true&simplify=true',
                         'lazy_disks=true', 'orientation_flips=false', homology):
                self.assertEqual(key(kind, f'link=m3_1&{rulings}&{more}'), first[kind])
            others = [key(kind, f'{diagram}&{rulings}') for diagram in (
                'n_strands=4&crossings=1,1,1', 'link=m3_1&n_copy=2', 'link=m3_1&reverse_front=true',
                'link=m3_1&orientation_flips=true', 'link=4_1')]
            others += [key(kind, f'link=m3_1&{rulings}', 'before')]
            others += [key('rulings', 'link=m3_1&rulings=true&ruling_rho=1'),
                       key('linearized', 'link=m3_1&coeff_mod=3')]
            self.assertEqual(len({*first.values(), *others}), len(others) + 2)

    def test_kinds(self):
        self.assertEqual([page_kind(kind) for kind in KINDS], list(KINDS))
        for text in ('', 'steps', 'Rulings'):
            with self.assertRaisesRegex(ValueError, 'page must be rulings, linearized or stabilization'):
                page_kind(text)

    def test_names_stay_text(self):
        bad = '</script><b>bold</b>'
        with mock.patch.object(plat_pages, 'request_label', return_value=bad):
            for url in (rulings_url('link=m3_1', 0), homology_url('link=m3_1', 2)):
                html = self.client.get(url).get_data(as_text=True)
                self.assertIn('&lt;b&gt;bold', html)
                self.assertNotIn('<b>bold', html)
                self.assertIn(bad, page_data(html)['title'])
                name = self.client.get(url.replace('/', '/export.')).headers['Content-Disposition']
                self.assertRegex(name, r'^attachment; filename="[A-Za-z0-9_-]+\.html"$')
            self.assertNotIn('<b>bold', self.app_page(homology_url(FIFTEEN, 2), 400))
        for query in ({'link': bad}, {'link': 'm3_1', bad: '1'}, {'n_strands': bad}):
            for kind in KINDS:
                html = self.app_page(f"/{kind}?{urlencode({**query, 'lch_signs': 'true'})}", 400)
                self.assertNotIn('<b>bold', html)


class TestWaiting(PageTest):

    def test_limits_and_failures(self):
        for kind, url in (('rulings', rulings_url('link=m3_1', 0)), ('linearized', homology_url('link=m3_1', 2))):
            for error, status, text in (
                    (ComputationTimeout(5), 503, 'The computation was stopped after 5 seconds, the time limit'),
                    (ComputationOutOfMemory(1024), 503, 'The computation needed more than the 1024 MB of memory'),
                    (MemoryError(), 503, 'The computation needed more than the 1024 MB of memory'),
                    (jobs.ComputationCrashed('the computation stopped without a result (exit code 1)'), 500,
                     'The computation failed: the computation stopped without a result (exit code 1).'),
                    (RuntimeError('no check'), 500, 'The computation failed: RuntimeError')):
                with (self.subTest(url=url, error=error), app_config(COMPUTE_TIMEOUT=5, COMPUTE_MEMORY_MB=1024),
                      mock.patch.object(jobs, 'run_with_timeout', side_effect=error) as run):
                    for address in (url, url, url.replace('/', '/export.')):    # no second try
                        html = self.app_page(address, status)
                        self.assertIn(text, html)
                        self.assertIn(NOT_NONE[kind], html)
                        for other in ('data-progress', 'In Python', 'Start again'):
                            self.assertNotIn(other, html)
                    run.assert_called_once()

    def test_opened_again_after_a_limit(self):
        """A page that a limit ended is not saved. It is made again once its job is forgotten, and not before."""
        refusal = PageOutcome(refusal='Too large', limit='max_pairings')
        for ended, status in (({'side_effect': ComputationTimeout(5)}, 503), ({'return_value': refusal}, 400)):
            for url in (rulings_url('link=m3_1', 0), homology_url('link=m3_1', 2)):
                with (self.subTest(url=url, status=status), app_config(COMPUTE_TIMEOUT=5),
                      mock.patch.object(jobs, 'run_with_timeout', **ended) as run):
                    self.app_page(url, status)
                    self.app_page(url, status)
                    self.assertEqual(run.call_count, 1)
                    with mock.patch.object(jobs, 'FINISHED_JOB_SECONDS', -1):
                        self.app_page(url, status)
                    self.assertEqual(run.call_count, 2)

    def test_child_process(self):
        with app_config(COMPUTE_TIMEOUT=300):
            self.assertEqual(self.data(rulings_url('link=m3_1', 1))['rho'], 1)
            self.assertEqual(self.data(homology_url('link=m3_1', 3))['p'], 3)
        with app_config(COMPUTE_TIMEOUT=0.2, COMPUTE_MEMORY_MB=0):
            html = self.app_page(homology_url('link=m3_1&n_copy=2', 2), 503)
            self.assertIn('The computation was stopped after 0.2 seconds', html)

    def test_waiting_and_stop(self):
        for kind, url, name in (('rulings', rulings_url('link=m3_1&auto_dgas=lch', 0), 'normal rulings of m3_1, ρ = 0'),
                                ('linearized', homology_url('link=m3_1&auto_dgas=lch', 3),
                                 'linearized homology of m3_1 over F₃')):
            with self.subTest(kind=kind):
                self.check_waiting_and_stop(kind, url, name)

    def check_waiting_and_stop(self, kind, url, name):
        started = []

        def run(func, arg, timeout, memory_mb, stop):
            started.append(arg)
            self.assertTrue(stop.wait(60))
            raise jobs.ComputationStopped

        export = url.replace('/', '/export.')
        with (app_config(COMPUTE_TIMEOUT=60, COMPUTE_WAIT=0), mock.patch.object(jobs, 'run_with_timeout', run)):
            html = self.app_page(url, 202)
            progress = unescape(re.search('data-progress="([^"]*)"', html)[1])
            stop = unescape(re.search('<form method="post" action="([^"]*)"', html)[1])
            again = unescape(re.search('<noscript><meta http-equiv="refresh" content="2; url=([^"]*)">', html)[1])

            def asked():
                return json.loads(self.client.get(progress).data)
            self.assertIn('>Stop</button>', html)
            self.assertIn(f'data-when-stopped="Stopped. {NOT_NONE[kind]}"', html)
            self.assertIn(f'Still making the page with the {name}: 0 s so far (the limit is 60 s).', html)
            self.assertIn(f'<h1 class="wrap">{name[0].upper()}{name[1:]}</h1>', html)
            # Other addresses of the same page join, and the file leads to the page that waits
            self.app_page(f'{url}&lin_only=true', 202)
            self.app_page(again, 202)
            response = self.client.get(export)
            self.assertEqual(response.status_code, 302)
            self.app_page(response.location, 202)
            self.assertEqual(len(started), 1)
            self.assertTrue(asked()['computing'])
            self.assertIn(name, asked()['message'])
            self.assertEqual(self.client.get(stop).status_code, 405)    # a link must not stop it
            self.assertTrue(asked()['computing'])

            response = self.client.post(stop)
            self.assertEqual(response.status_code, 303)
            self.assertEqual(asked(), {'computing': False, 'stopped': True})
            for address in (response.location, again, self.client.get(export).location):
                html = self.app_page(address, 503)
                self.assertIn(f'data-stopped>Stopped. {NOT_NONE[kind]}', html)
                for text in ('data-progress', 'http-equiv="refresh"'):
                    self.assertNotIn(text, html)
            self.assertEqual(len(started), 1)
            # Only the link on the page starts it again
            self.app_page(unescape(re.search('<a href="([^"]*)">Start again</a>', html)[1]), 202)
            self.assertTrue(asked()['computing'])
            self.client.post(stop)
            stopped = response.location
        # When the job is forgotten, the page after Stop still starts nothing
        with app_config(), mock.patch('legendrian_links.web.app.make_page') as never:
            self.assertIn('Start again', self.app_page(stopped, 503))
            self.assertEqual(json.loads(self.client.get(progress).data), {'computing': False, 'stopped': False})
            never.assert_not_called()

    def test_stopping_one_leaves_the_others(self):
        """The result and the two pages of one address are three jobs."""
        query = 'link=m3_1&auto_dgas=lch&rulings=true&ruling_rho=0'

        def run(func, arg, timeout, memory_mb, stop):
            self.assertTrue(stop.wait(60))
            raise jobs.ComputationStopped

        whole = {'': f'/?{query}', 'page=rulings&': f'/rulings?{query}', 'page=linearized&': f'/linearized?{query}'}
        for first in whole:
            with (self.subTest(first=first), mock.patch.object(jobs, 'run_with_timeout', run),
                  app_config(COMPUTE_TIMEOUT=60, COMPUTE_WAIT=0, JOBS=jobs.JobRunner(3))):
                for url in whole.values():
                    self.assertEqual(self.client.get(url).status_code, 202)
                done = []
                for which in (first, *(other for other in whole if other != first)):
                    self.assertEqual(self.client.post(f'/stop?{which}{query}').status_code, 303)
                    done.append(which)
                    states = {other: json.loads(self.client.get(f'/api/progress?{other}{query}').data)['computing']
                              for other in whole}
                    self.assertEqual(states, {other: other not in done for other in whole})

    def test_stop_while_the_page_loads(self):
        with app_config(COMPUTE_TIMEOUT=100, COMPUTE_WAIT=60):
            query = homology_url('link=m3_1&n_copy=2', 2, '')[1:]
            started = threading.Event()

            def run(func, arg, timeout, memory_mb, stop):
                started.set()
                self.assertTrue(stop.wait(60))
                raise jobs.ComputationStopped

            def stop():
                started.wait(60)
                APP.test_client().post(f'/stop?page=linearized&{query}')

            with mock.patch.object(jobs, 'run_with_timeout', run):
                thread = threading.Thread(target=stop)
                thread.start()
                self.assertIn('data-stopped>Stopped.', self.app_page(f'/linearized?{query}', 503))
                thread.join()

    def test_stop_with_wrong_arguments(self):
        for kind in KINDS:
            for address in ('/stop', '/api/progress'):
                self.assertEqual(self.client.open(f'{address}?page={kind}&link=not-a-link',
                                                  method='POST' if address == '/stop' else 'GET').status_code,
                                 303 if address == '/stop' else 200)
            response = self.client.post(f'/stop?page={kind}&link=not-a-link')
            self.assertEqual(response.location, f'/{kind}?link=not-a-link')
        self.assertEqual(self.client.post('/stop?page=steps&link=m3_1').status_code, 400)
        self.assertEqual(json.loads(self.client.get('/api/progress?page=steps&link=m3_1').data),
                         {'computing': False, 'stopped': False})

    def test_after_the_waiting(self):
        with app_config(COMPUTE_WAIT=0, COMPUTE_TIMEOUT=0):
            url = homology_url('link=m3_1&n_copy=2', 2)
            for _ in range(400):
                response = self.client.get(url)
                if response.status_code == 200:
                    break
                time.sleep(0.02)
            self.assertEqual(numbers(page_data(response.get_data(as_text=True))), HOMOLOGY[8][2])


class TestSaved(PageTest):

    ADDRESSES = (rulings_url('link=4_1', 0), rulings_url('link=4_1', 1), homology_url('link=4_1', 2),
                 homology_url('link=4_1', 3))

    def test_no_page_gives_another(self):
        """rho = 0 and 1, p = 2 and 3 and the two kinds of page, new and saved, for the page and the file."""
        pages = [self.client.get(url).data for url in self.ADDRESSES]
        self.assertEqual([(data.get('rho'), data.get('p')) for data in map(self.data, self.ADDRESSES)],
                         [(0, None), (1, None), (None, 2), (None, 3)])
        with app_config(STORE=APP.config['STORE']), mock.patch('legendrian_links.web.app.make_page') as never:
            for url, page in zip(self.ADDRESSES, pages, strict=True):
                for address in (url, url.replace('/', '/export.'), f'{url}&auto_dgas=lch&aug_fill_na=1'):
                    self.assertEqual(self.client.get(address).data, page)
            # A saved page is not shown for an address that is wrong
            self.app_page(f'{self.ADDRESSES[0]}&orientation_flips=false,false', 400)
            never.assert_not_called()

    def test_in_no_list(self):
        store = APP.config['STORE']
        self.client.get('/?link=4_1&auto_dgas=lch')

        def lists():
            found = [json.loads(self.client.get(f'/api/search?q={text}').data) for text in ('', '4_1', 'rulings', 'q')]
            return (found, store.count(), store.count(APP.config['CODE_FINGERPRINT']),
                    self.client.get('/similar?link=4_1&auto_dgas=lch').data)

        before = lists()
        self.assertEqual(before[1], 1)
        for url in self.ADDRESSES:
            self.data(url)
        self.assertEqual(lists(), before)

    def test_size_limit(self):
        """The pages are inside the size limit of the store: the last one stays, and the others go."""
        temporary = temporary_folder('web')
        self.addCleanup(temporary.cleanup)
        folder = Path(temporary.name)
        size = len(self.client.get(self.ADDRESSES[2]).data) // 8
        with app_config(STORE=ResultStore(folder / 'small.sqlite3', max_bytes=size)):
            store, code = APP.config['STORE'], APP.config['CODE_FINGERPRINT']
            for url in self.ADDRESSES:
                self.data(url)
                time.sleep(0.02)
            keys = [page_key(request(url[1:].split('?')[0], url.split('?')[1]), code) for url in self.ADDRESSES]
            there = [store.get_pair(key) is not None for key in keys]
            self.assertFalse(all(there))
            self.assertEqual(there, sorted(there))

    def test_without_a_store(self):
        """The finished page is kept long enough for its file."""
        with app_config(STORE=ResultStore(None)):
            page = self.client.get(self.ADDRESSES[0]).data
            with mock.patch('legendrian_links.web.app.make_page') as never:
                self.assertEqual(self.client.get(self.ADDRESSES[0].replace('/', '/export.')).data, page)
            never.assert_not_called()

    def test_outcome(self):
        found = make_page(request('rulings', 'link=m3_1&n_copy=4&rulings=true&ruling_rho=0'))
        self.assertEqual((found.page, found.limit), ('', 'max_pairings'))
        self.assertEqual(found, PageOutcome(refusal=found.refusal, limit='max_pairings'))


def section(html, name):
    """The text of a section of the results page, or '' if it is not there."""
    return html.partition(f'<section id="{name}">')[2].partition('</section>')[0]


def formula(html):
    """A polynomial that the results page shows, for expression."""
    return re.sub('<sup>(.*?)</sup>', r'**(\1)', html)


def links_of(html):
    """The addresses of the links in a part of a page to the page of a plat and to its file."""
    found = [unescape(address) for address in re.findall(r'<a href="([^"]*)"', html)]
    return [address for address in found if re.match('/(export[.])?(rulings|linearized)[?]', address)]


class ResultsPage:
    """What a results page shows beside its links: [(rho, polynomial, number of rulings, links)], and the polynomials
    and the links of the line Linearized of LCH, or None."""

    def __init__(self, html):
        self.html = html
        self.rulings = []
        for row in section(html, 'rulings').split('<tr>')[2:]:
            rho, polynomial, *more = re.findall(r'<td[^>]*>(.*?)</td>', row, re.DOTALL)
            count = int(more[0]) if more else None
            self.rulings.append((int(rho), formula(polynomial) if more else None, count, links_of(row)))
        line = re.search(r'<li>Linearized: (.*?)</li>', section(html, 'lch-augmentations'), re.DOTALL)
        self.homology = None
        if line:
            shown = line[1].partition('. ')[0]
            self.homology = [formula(text) for text in shown.split(', ')], links_of(line[1])


class TestLinks(PageTest):

    CONFIG = NO_STORE

    def results(self, query):
        response = self.client.get(f'/?{query}')
        self.assertEqual(response.status_code, 200)
        return ResultsPage(response.get_data(as_text=True))

    def follow(self, links):
        """The data of the page that two links lead to: the page, and the same as a file."""
        page, file = links
        self.assertEqual(file, page.replace('/', '/export.', 1))
        shown, saved = self.client.get(page), self.client.get(file)
        self.assertEqual((shown.status_code, saved.data), (200, shown.data))
        self.assertIn('Content-Disposition', saved.headers)
        return page_data(shown.get_data(as_text=True))

    def check_rulings(self, results, rhos, front, label):
        self.assertEqual([row[0] for row in results.rulings], rhos)
        for rho, polynomial, count, links in results.rulings:
            data = self.follow(links)
            self.assertEqual((data['rho'], data['places'], data['number']), (rho, front, str(count)))
            self.assertEqual(data['title'], f'Normal rulings of {label}, ρ = {rho}')
            shown = re.fullmatch(r'The ruling polynomial is (.*)\.', data['summary'][2])[1]
            self.assertEqual(expression(shown), expression(polynomial))

    def check_homology(self, results, p, front, label):
        polynomials, links = results.homology
        data = self.follow(links)
        self.assertEqual((data['p'], data['places']), (p, front))
        self.assertTrue(data['title'].startswith(f'Linearized homology of {label} over F'))
        self.assertEqual({expression(text) for text in numbers(data)}, {expression(text) for text in polynomials})
        return data

    def test_each_link_leads_to_its_page(self):
        for diagram, label, more, rhos, p in (
                ('link=polyfillable', 'polyfillable', '', [0, 1], 2),
                ('link=polyfillable', 'polyfillable', '&ruling_rho=0,1,2&coeff_mod=3', [0, 1, 2], 3),
                (FLIPPED, 'polyfillable · knot 1 reversed', '', [0, 1], 2),
                (REVERSED, 'polyfillable · front reversed', '&ruling_rho=2', [2], 2),
                ('n_strands=4&crossings=1,2,2,0,0,1,1', 'plat 4: 1,2,2,0,0,1,1', '&auto_dgas=rsft', [0, 1], 2),
                (GRID, 'grid diagram', '', [0, 1], 2),
                ('n_strands=2&n_copy=2', 'plat 2, no crossings · 2-copy', '', [0, 1], 2)):
            with self.subTest(diagram=diagram, more=more):
                query = f'{diagram}&rulings=true&auto_dgas=lch&lin_only=true{more}'
                results = self.results(query)
                front = json.loads(self.client.get(f'/export.json?{query}').data)['diagram']['front_crossings']
                self.check_rulings(results, rhos, front, label)
                data = self.check_homology(results, p, front, label)
                if diagram == GRID:
                    self.assertEqual((len(front), number_of_all(data)), (7, 10))
                if diagram in POLYFILLABLE_FRONTS and p == 2:
                    self.assertEqual((front, data['degrees'][:-3]), POLYFILLABLE_FRONTS[diagram])

    def test_only_lch_has_the_homology(self):
        both = self.results('link=polyfillable&auto_dgas=lch,rsft')
        self.assertEqual(len(both.homology[1]), 2)
        self.assertIn('Linearized: ', section(both.html, 'rsft-augmentations'))
        self.assertEqual(links_of(both.html), both.homology[1])
        for query in ('link=polyfillable&auto_dgas=rsft', 'link=polyfillable&lch_signs=true',
                      'link=polyfillable&lazy_disks=true'):
            self.assertEqual(links_of(self.results(query).html), [])

    def test_spectral_sequence_polynomials(self):
        """spec_poly changes the polynomials of RSFT only."""
        plain_page = self.results('link=polyfillable&auto_dgas=lch,rsft')
        results = self.results('link=polyfillable&auto_dgas=lch,rsft&spec_poly=true')
        self.assertEqual(results.homology[0], plain_page.homology[0])
        self.check_homology(results, 2, POLYFILLABLE_FRONTS[POLYFILLABLE][0], 'polyfillable')
        rsft = section(results.html, 'rsft-augmentations')
        self.assertNotEqual(rsft, section(plain_page.html, 'rsft-augmentations'))
        self.assertEqual(links_of(rsft), [])
        self.assertEqual(links_of(results.html), results.homology[1])

    def test_no_ruling_and_no_augmentation(self):
        results = self.results('link=m10_132_v&auto_dgas=lch&rulings=true&ruling_rho=0')
        (rho, polynomial, count, links), = results.rulings
        self.assertEqual((rho, polynomial, count), (0, '0', 0))
        self.assertIsNotNone(self.follow(links)['noRuling'])
        self.assertIsNone(results.homology)
        self.assertEqual(links_of(results.html), links)

    def test_rotation_number(self):
        results = self.results(f'{ROT_1}&auto_dgas=lch&rulings=true&ruling_rho=0,1,2')
        self.assertIsNone(results.homology)
        self.assertEqual([(rho, len(links)) for rho, _, _, links in results.rulings], [(0, 0), (1, 2), (2, 2)])
        for rho, _, count, links in results.rulings[1:]:
            data = self.follow(links)
            self.assertEqual((data['rho'], data['number']), (rho, str(count)))

    def test_one_handles(self):
        """A sentence stands in the place of the links, if there is a polynomial."""
        rulings = 'The page that shows the rulings one at a time is only for links in R³, without 1-handles.'
        homology = ('The page that shows the linearized homology step by step is only for links in R³, without '
                    '1-handles.')
        with_augmentations = 'n_strands=4&crossings=1,0,2,1&num_strands_per_handle=2'
        for query, sentences in ((f'{ONE_HANDLE}&rulings=true&ruling_rho=1&auto_dgas=lch', [rulings]),
                                 (f'{with_augmentations}&auto_dgas=lch', [homology]),
                                 (f'{with_augmentations}&auto_dgas=lch&rulings=true', [rulings, homology]),
                                 ('link=m3_1&auto_dgas=lch&rulings=true', [])):
            with self.subTest(query=query):
                html = plain(self.results(query).html)
                self.assertEqual([text for text in (rulings, homology) if text in html], sentences)
                self.assertEqual([html.count(text) for text in sentences], [1] * len(sentences))
                self.assertEqual(bool(links_of(html)), not sentences)
        self.assertIn('<td>2z<sup>2</sup> + z<sup>4</sup></td>',
                      self.results(f'{ONE_HANDLE}&rulings=true&ruling_rho=1').html)

    def test_only_some_augmentations(self):
        sentence = 'That page is about all 5 augmentations, so it can have more polynomials.'
        results = self.results('link=m3_1&auto_dgas=lch&aug_fill_na=0')
        self.assertIn(sentence, plain(results.html))
        self.assertIn('keeps only these of the 5 augmentations', plain(results.html))
        self.assertEqual(numbers(self.follow(results.homology[1])), {'q + 2': 5})
        for query in ('link=m3_1&auto_dgas=lch', 'link=m5_2_1&auto_dgas=lch&aug_fill_na=0'):
            self.assertNotIn('That page is about all', plain(self.results(query).html))

    def test_two_addresses_with_one_result(self):
        """The saved results have no address. Each address gets links with its own arguments, and all are right."""
        first, second = (f'link=m3_1&auto_dgas=lch&rulings=true&{name}=true' for name in ('reverse_front', 'mirror'))
        with app_config():
            one = self.results(first)
            with mock.patch('legendrian_links.web.app.compute_results') as never:
                two = self.results(second)
                never.assert_not_called()
            self.assertEqual(APP.config['STORE'].count(), 1)
        for results, name in ((one, 'reverse_front=true'), (two, 'mirror=true')):
            links = links_of(results.html)
            self.assertEqual(len(links), 6)
            for link in links:
                self.assertIn(name, link)
            self.check_homology(results, 2, [1, 1, 1], 'm3_1 · front reversed')

    def test_repeated_arguments(self):
        """The links have the value that the results page shows."""
        for more, label, rhos, p in (
                ('link=m3_1&link=4_1', 'm3_1', [0, 1], 2), ('link=4_1&link=m3_1', '4_1', [0, 1], 2),
                ('link=&link=m3_1', 'm10_132_nv', [0, 1], 2),
                ('link=m3_1&coeff_mod=3&coeff_mod=2', 'm3_1', [0, 1], 3),
                ('link=m3_1&coeff_mod=2&coeff_mod=3', 'm3_1', [0, 1], 2),
                ('link=m3_1&ruling_rho=1&ruling_rho=0', 'm3_1', [1], 2),
                ('link=m3_1&ruling_rho=0,2&ruling_rho=1', 'm3_1', [0, 2], 2),
                ('link=m3_1&reverse_front=false&reverse_front=true', 'm3_1', [0, 1], 2),
                ('link=m3_1&n_copy=1&n_copy=2', 'm3_1', [0, 1], 2)):
            with self.subTest(more=more):
                results = self.results(f'{more}&auto_dgas=lch&lin_only=true&rulings=true')
                self.assertIn(f'<h1 class="wrap">{label}</h1>', results.html)
                self.check_rulings(results, rhos, ll.data.LINKS[label]['front_crossings'], label)
                if label == 'm10_132_nv':
                    self.assertIn('No augmentations of the LCH DGA', results.html)
                    self.assertIsNone(results.homology)
                else:
                    self.check_homology(results, p, ll.data.LINKS[label]['front_crossings'], label)

    def test_bare_address(self):
        results = ResultsPage(self.client.get('/').get_data(as_text=True))
        self.check_homology(results, 2, [1, 1, 1], 'm3_1')

    def test_marks(self):
        """A text cannot make a link, and an address cannot leave its place."""
        mark = '<!-- page rulings 0 -->'
        with mock.patch('legendrian_links.web.compute.diagram_name', return_value=f'{mark}<!-- tools -->'):
            results = self.results('link=m3_1&auto_dgas=lch')
        self.assertIn('&lt;!-- page rulings 0 --&gt;&lt;!-- tools --&gt;', results.html)
        self.assertEqual(links_of(results.html), results.homology[1])
        for name in ('page rulings', 'page linearized'):
            self.assertNotIn(f'<!-- {name}', results.html)
        html = with_page_links(mark, MultiDict([('link', '"><b>x</b>&y'), ('n_copy', "'2")]))
        self.assertNotIn('<b>', html)
        page = PageReader(html)
        self.assertEqual([element['tag'] for element in page.elements], ['a', 'a'])
        self.assertEqual(dict(parse_qsl(page.elements[0]['attributes']['href'].partition('?')[2])),
                         {'link': '"><b>x</b>&y', 'n_copy': "'2", 'rulings': 'true', 'ruling_rho': '0'})
        self.assertRegex(html, '&amp;ruling_rho=0"')
        for kind, number in (('steps', 0), ('rulings', '0 --><b>'), ('rulings', -1)):
            with self.assertRaisesRegex(ValueError, 'There is no page'):
                page_mark(kind, number)

    def test_other_pages_have_no_links(self):
        query = 'link=m3_1&auto_dgas=lch&rulings=true'
        for url in (f"/compare?{urlencode({'a': query, 'b': query})}", f'/similar?{query}', f'/export.json?{query}',
                    f'/export.csv?{query}', f'/export.tex?{query}'):
            html = self.client.get(url).get_data(as_text=True)
            self.assertEqual(links_of(html), [])
            self.assertNotIn('<!-- page', html)


if __name__ == '__main__':
    unittest.main()
