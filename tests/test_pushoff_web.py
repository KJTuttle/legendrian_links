"""The transverse pushoff on the results page and in the JSON export, and the pages /stabilization, /stabilization_steps
and /export.stabilization_steps about it.

The values in KNOTS come from transverse.transverse_pushoff and transverse.decide_stabilization. TestAgainstBurau checks
the braids in a second way: the reduced Burau matrices give the Alexander polynomial on the page."""
import inspect
import json
import random
import re
import unittest
from functools import cache
from html import unescape
from unittest import mock
from urllib.parse import parse_qsl

import pytest
import sympy
from sympy.polys.matrices import DomainMatrix
from werkzeug.datastructures import MultiDict

import legendrian_links as ll
from legendrian_links.move_steps import stabilization_page
from legendrian_links.transverse import decide_stabilization
from legendrian_links.web import compute, jobs, plat_pages
from legendrian_links.web.app import APP, page_request_from, with_page_links
from legendrian_links.web.compute import MAX_PUSHOFF_GRID, build_plat, page_mark, results_data
from legendrian_links.web.jobs import ComputationOutOfMemory, ComputationTimeout
from legendrian_links.web.plat_pages import N_STABILIZATION_NUMBERS, make_page, page_filename, page_key
from test_plat_pages import PageTest
from test_web_features import app_config, request_of

UNKNOT = 'n_strands=2&crossings='
TREFOIL = 'n_strands=4&crossings=1,1,1'
STABILIZED_UNKNOT = 'n_strands=4&crossings=0,1'
STABILIZED_TREFOIL = 'n_strands=4&crossings=0,1,1,1'
NOT_SHORT = 'n_strands=4&crossings=2,2,1'
UNDECIDED = 'n_strands=6&crossings=1,3,2,1,0,3,4,0,1,1,2,2,4,4,4,4,1,3,1,0'
SIZE_40 = ('n_strands=4&crossings=2,0,1,0,0,1,2,2,1,1,2,2,2,1,2,2,2,2,2,1,1,1,1,0,2,2,'
           '0,1,0,1,2,0,1,0,0,1,1,2,2,0,1,2,0,2,0,1,2,2,2,1,1,0,2')
SIZE_41 = f"n_strands=4&crossings={','.join(['1'] * 39)}"
TWO_COMPONENTS = 'link=m3_1&n_copy=2'
ONE_HANDLE = 'n_strands=4&crossings=1,1,1&num_strands_per_handle=2'

NOTHING_SHOWN = 'This shows nothing: the pushoff can be a transverse stabilization or not.'
PICKED, OTHER = 'with the orientation that the app picks', 'with the other orientation (orientation_flips=true)'

# For each knot as it is drawn and then reversed: tb, rot, sl, the number of strands and the word, and the answer. That
# is (p, lambda, mu) for 'no', where the number is 1, the braid B for 'yes', and None where it is not checked here
KNOTS = {
    UNKNOT: ((-1, 0, -1, 1, [], (3, 2, 1)), (-1, 0, -1, 1, [], (3, 2, 1))),
    TREFOIL: ((1, 0, 1, 3, [1, 2, 1, 2], (5, 1, 2)), (1, 0, 1, 2, [1, 1, 1], (5, 1, 2))),
    # By hand: as drawn sl = -2 + 1 = -1. Reversed sl = -2 - 1 = -3, and the word -1 on 2 strands is the stabilization
    # of the braid with 1 strand
    STABILIZED_UNKNOT: ((-2, -1, -1, 1, [], (3, 2, 1)), (-2, 1, -3, 2, [-1], [1, []])),
    STABILIZED_TREFOIL: ((0, -1, 1, 2, [1, 1, 1], (5, 1, 2)), (0, 1, -1, 4, [2, 3, -1, 2, 3], [3, [2, 1, 2, 1]])),
    # As drawn, transverse_pushoff gives the word -1, -1, 1, which is shortened
    NOT_SHORT: ((-3, 0, -3, 2, [-1], [1, []]), (-3, 0, -3, 2, [-1], [1, []])),
    f'{STABILIZED_TREFOIL}&reverse_front=true': (
        (0, -1, 1, 3, [1, 2, 1, 2], None), (0, 1, -1, 3, [-2, 1, 1, 1, 2, -1], None)),
    'link=m5_2_1': ((1, 0, 1, 3, [1, -2, 1, 2, 2, 2], (5, 1, 3)), (1, 0, 1, 4, [1, 1, 2, 3, -1, 2, 3], (5, 1, 3))),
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
    """The rows of the section, as drawn and reversed: tb, rot, sl, the number of strands, the word and the link."""
    _, *parts = re.split('<h3>(As drawn|Reversed)</h3>', section(html))
    assert parts[::2] == ['As drawn', 'Reversed']
    found = []
    for title, part in zip(parts[::2], parts[1::2], strict=True):
        numbers = tuple(map(int, re.search(r'<p>tb = (-?\d+), rot = (-?\d+), sl = (-?\d+)</p>', part).groups()))
        shown = braids(part)
        n_strands, word = shown.pop(f'Braid for the knot {title.lower()}', (None, None))
        assert not shown, shown
        links = [unescape(link) for link in re.findall('<a href="(/[^"]*)"', part)]
        assert len(links) == (word is not None), links
        found.append((*numbers, n_strands, json.loads(f'[{word}]') if word is not None else None,
                      links[0] if links else None))
    return found


def exported(client, query):
    return json.loads(client.get(f'/export.json?{query}').data)['transverse_pushoff']


def stabilization_url(query, page='/stabilization'):
    return f'{page}?{query}'


def page_of(kind, query):
    """The checked request for a page."""
    return page_request_from(kind, MultiDict(parse_qsl(query)))


def steps_of_the_stabilized_trefoil():
    """The page of steps of STABILIZED_TREFOIL with orientation_flips=true, made without the web app."""
    plat = ll.PlatDiagram(4, [0, 1, 1, 1], orientation_flips=[True], lazy_disks=True)
    return stabilization_page(plat, decide_stabilization(plat),
                              title=f'Transverse stabilization test of plat 4: 0,1,1,1, {OTHER}')


def flips_of(address):
    return dict(parse_qsl(address.partition('?')[2])).get('orientation_flips')


class PushoffTest(PageTest):

    def rows(self, query):
        response = self.client.get(f'/?{query}&lazy_disks=true')
        self.assertEqual(response.status_code, 200)
        return rows(response.get_data(as_text=True))

    def check_test(self, address, tb, rot, sl, n_strands, word):
        """The page of a test is about the knot with these numbers and this braid. Returns the page."""
        html = self.app_page(address, 200)
        self.assertIn(f'The knot has tb = {tb} and rot = {rot}, so its pushoff has sl = tb − rot = {sl}.', html)
        found = braids(html)
        self.assertEqual(found['Braid of the pushoff'], (n_strands, ', '.join(map(str, word))))
        there, missing = (OTHER, PICKED) if flips_of(address) == 'true' else (PICKED, OTHER)
        self.assertEqual(html.count(there), 3)    # in the title, the heading and the first sentence
        # 'front reversed' is the name of reverse_front, which is not about the orientation
        for text in (missing, 'as drawn', 'As drawn', 'knot 0 reversed', 'Reversed'):
            self.assertNotIn(text, html)
        return html

    def check_answer(self, html, answer, sl):
        """The page of a test has this answer, written as in KNOTS."""
        self.assertEqual([word for word in ('<b>Yes.</b>', '<b>No.</b>', 'did not decide') if word in html],
                         ['<b>Yes.</b>' if isinstance(answer, list) else '<b>No.</b>'])
        if isinstance(answer, list):
            self.assertEqual(braids(html)['Braid B'], (answer[0], ', '.join(map(str, answer[1]))))
            self.assertIn(f'The closure of B has sl = {sl + 2}.', html)
        else:
            p, lam, mu = answer
            self.assertIn(f'at p = {p}, λ = {lam} and μ = {mu} is 1.', html)


class TestValues(PushoffTest):

    def test_page_export_and_answers(self):
        for query, both in KNOTS.items():
            found, data = self.rows(query), exported(self.client, f'{query}&lazy_disks=true')
            self.assertIsNone(data['reason'])
            for key, row, (*values, answer) in zip(('as_drawn', 'reversed'), found, both, strict=True):
                with self.subTest(query=query, orientation=key):
                    self.assertEqual(list(row[:5]), values)
                    *_, sl, n_strands, word = values
                    self.assertEqual(data[key], {'self_linking': sl, 'n_strands': n_strands, 'word': word})
                    html = self.check_test(row[5], *values)
                    if answer is not None:
                        self.check_answer(html, answer, sl)

    def test_flips_exchange_the_rows_and_the_links(self):
        for query in KNOTS:
            with self.subTest(query=query):
                drawn, flipped = self.rows(query), self.rows(f'{query}&orientation_flips=true')
                self.assertEqual([row[:5] for row in flipped], [row[:5] for row in reversed(drawn)])
                self.assertEqual([flips_of(row[5]) for row in drawn], ['false', 'true'])
                self.assertEqual([flips_of(row[5]) for row in flipped], ['true', 'false'])
                if query != 'link=m5_2_1':    # it takes longest, and test_page_export_and_answers has it
                    for row in flipped:
                        self.check_test(row[5], *row[:5])
                # The two links differ in nothing else
                self.assertEqual(*(re.sub('&orientation_flips=[a-z]+', '', row[5]) for row in drawn))

    def test_one_saved_result_for_two_addresses(self):
        for first, second in (('orientation_flips=true', 'orientation_flips=1'),
                              ('orientation_flips=true&reverse_front=true', 'orientation_flips=yes&mirror=true')):
            with self.subTest(second=second), app_config(COMPUTE_TIMEOUT=0, COMPUTE_WAIT=600):
                one = self.rows(f'{STABILIZED_TREFOIL}&{first}')
                with mock.patch('legendrian_links.web.app.compute_results') as never:
                    two = self.rows(f'{STABILIZED_TREFOIL}&{second}')
                    never.assert_not_called()
                self.assertEqual(APP.config['STORE'].count(), 1)
                self.assertEqual([row[:5] for row in two], [row[:5] for row in one])
                self.assertEqual([row[1] for row in one], [1, -1])
                for row in (*one, *two):
                    self.check_test(row[5], *row[:5])
                self.assertEqual(['mirror=true' in row[5] for row in (*one, *two)],
                                 [False, False, 'mirror' in second, 'mirror' in second])

    def test_repeated_argument(self):
        """The first value counts, for the page and for its links."""
        for flips, first_rot in (('orientation_flips=true&orientation_flips=false', 1),
                                 ('orientation_flips=false&orientation_flips=true', -1)):
            found = self.rows(f'{STABILIZED_UNKNOT}&{flips}')
            self.assertEqual([row[1] for row in found], [first_rot, -first_rot])
            for row in found:
                self.check_test(row[5], *row[:5])

    def test_always_there(self):
        for query in ('link=m3_1&auto_dgas=lch', 'link=m3_1&lazy_disks=true', TWO_COMPONENTS, ONE_HANDLE,
                      f'{SIZE_41}&lazy_disks=true'):
            html = self.client.get(f'/?{query}').get_data(as_text=True)
            self.assertEqual(html.count('<a href="#transverse-pushoff">Transverse pushoff</a>'), 1)
            self.assertIn('<h2>Transverse pushoff</h2>', section(html))

    def test_how_to_read_a_word(self):
        """The sentence is there where a word is, and nowhere else."""
        sentence = 'A word is read from left to right: k stands for the generator σ<sub>k</sub>'
        for url, there in ((f'/?{TREFOIL}', 1), (f'/?{TWO_COMPONENTS}', 0), (f'/?{SIZE_41}&lazy_disks=true', 0),
                           (f'/stabilization?{TREFOIL}', 1)):
            self.assertEqual(self.client.get(url).get_data(as_text=True).count(sentence), there, url)

    def test_context_without_a_request(self):
        """The values come from the diagram alone, also after reverse_front and a flip."""
        plat = ll.PlatDiagram(4, [0, 1, 1, 1], reverse_front=True, orientation_flips=[True], lazy_disks=True)
        data = results_data(request_of('link=m3_1'), compute.get_template_context(plat))['transverse_pushoff']
        drawn, other = KNOTS[f'{STABILIZED_TREFOIL}&reverse_front=true']
        self.assertEqual([data['as_drawn']['word'], data['reversed']['word']], [other[4], drawn[4]])


class TestLimits(PushoffTest):

    def refused(self, query, reason):
        """/stabilization gives the reason and starts nothing, and the pages of steps lead to it."""
        with mock.patch('legendrian_links.web.app.make_page', side_effect=AssertionError) as never:
            html = self.app_page(stabilization_url(query), 400)
            self.assertIn(f'<p>{reason}.', html)
            for text in ('ValueError', NOTHING_SHOWN, 'Start again', 'data-progress'):
                self.assertNotIn(text, html)
            for page in ('/stabilization_steps', '/export.stabilization_steps'):
                response = self.client.get(stabilization_url(query, page))
                self.assertEqual(response.status_code, 302)
                self.app_page(response.location, 400)
            never.assert_not_called()

    def test_several_components_and_handles(self):
        for query, reason in ((TWO_COMPONENTS, 'The web app gives the transverse pushoff only for knots, and this link '
                                               'has 2 components'),
                              (ONE_HANDLE, 'The web app gives the transverse pushoff only for knots in R³, and this '
                                           'diagram has 1-handles')):
            with self.subTest(query=query):
                html = self.client.get(f'/?{query}').get_data(as_text=True)
                self.assertIn(f'<p>{reason}.</p>', section(html))
                for text in ('sl =', '<h3>', '/stabilization', '<!-- page', 'The theorems used here'):
                    self.assertNotIn(text, section(html))
                self.assertEqual(exported(self.client, query), {'as_drawn': None, 'reversed': None, 'reason': reason})
                self.refused(query, reason)

    def test_largest_grid(self):
        found = self.rows(SIZE_40)
        self.assertEqual([row[:4] for row in found], [(-9, 0, -9, 15), (-9, 0, -9, 20)])
        for _, _, sl, n_strands, word, link in found:
            self.assertEqual(sum(1 if k > 0 else -1 for k in word) - n_strands, sl)
            plat_pages.page_plat(page_of('stabilization', link.partition('?')[2]))

    def test_grid_that_is_too_large(self):
        query = f'{SIZE_41}&lazy_disks=true'
        with mock.patch.object(compute, 'transverse_pushoff', side_effect=AssertionError):
            html = self.client.get(f'/?{query}').get_data(as_text=True)
            data = exported(self.client, query)
        self.assertEqual(rows(html), [(37, 0, 37, None, None, None)] * 2)
        self.assertIn(f'<p>{data["reason"]}.</p>', section(html))
        self.assertIn(f'at most {MAX_PUSHOFF_GRID}, and the grid of this diagram has size 41.', data['reason'])
        self.assertEqual(MAX_PUSHOFF_GRID, 40)
        for orientation in ('as_drawn', 'reversed'):
            self.assertEqual(data[orientation], {'self_linking': 37, 'n_strands': None, 'word': None})
        for flips in ('', '&orientation_flips=true'):
            self.refused(query + flips, data['reason'])

    def test_wrong_number_of_flips(self):
        html = self.app_page(stabilization_url('link=m3_1&orientation_flips=true,false'), 400)
        self.assertIn('orientation_flips gives 2 values, but the link has 1 component', html)

    def test_a_braid_with_another_number_is_an_error(self):
        plat = build_plat(request_of(f'{TREFOIL}&lazy_disks=true'))
        with (mock.patch.object(compute, 'transverse_pushoff', return_value=ll.transverse.Braid(2, (1,))),
              self.assertRaisesRegex(RuntimeError, 'sl = -1, but tb - rot = 1')):
            compute.get_pushoff_context(plat)


class TestAnswers(PushoffTest):
    """What the three answers say, when they are just computed and when they come from the store."""

    def new_and_saved(self, query):
        """The page of an answer, new and then from the store, without the jobs that keep the new one."""
        new = self.client.get(stabilization_url(query)).data
        with (app_config(STORE=APP.config['STORE'], COMPUTE_TIMEOUT=0),
              mock.patch('legendrian_links.web.app.make_page') as never):
            html = self.app_page(stabilization_url(query), 200)
            self.assertEqual(self.client.get(stabilization_url(query)).data, new)
            never.assert_not_called()
        self.assertEqual(APP.config['STORE'].count(), 0)
        return html

    def test_yes(self):
        html = self.new_and_saved(f'{STABILIZED_TREFOIL}&orientation_flips=true')
        self.assertIn('It does not show that the Legendrian knot is a stabilization.', html)
        self.assertNotRegex(html, 'Legendrian knot[^.]* is (not )?a (positive|negative)')
        links = [unescape(link) for link in re.findall('<a href="([^"]*stabilization_steps[^"]*)"', html)]
        self.assertEqual([link.partition('?')[0] for link in links],
                         ['/stabilization_steps', '/export.stabilization_steps'])
        for link in links:
            response = self.client.get(link)
            self.assertEqual(response.status_code, 200, link)
            self.assertEqual(response.get_data(as_text=True), steps_of_the_stabilized_trefoil())

    def test_no(self):
        html = self.new_and_saved(TREFOIL)
        self.assertIn('So the Legendrian knot with this orientation is not a positive stabilization. It can still be a '
                      'negative stabilization, since these do not change the pushoff.', html)
        self.assertEqual(html.count('Legendrian knot'), 1)
        self.assertNotIn('stabilization_steps', html)

    def test_undecided(self):
        """Nothing is left out here. test_undecided_with_places_left_out has the other case."""
        html = self.new_and_saved(UNDECIDED)
        self.check_undecided(html, 'None of the 14 augmentation numbers was left out.')
        flipped = self.app_page(stabilization_url(f'{UNDECIDED}&orientation_flips=true'), 200)
        self.assertIn('<b>Yes.</b>', flipped)
        self.assertEqual(braids(flipped)['Braid B'][0], 5)

    @pytest.mark.slow
    def test_undecided_with_places_left_out(self):
        self.check_undecided(self.new_and_saved('link=m10_132_v&orientation_flips=true'),
                             '4 of the 14 augmentation numbers were left out, because they need too many steps.')

    def check_undecided(self, html, left_out):
        self.assertIn('<b>The test did not decide.</b>', html)
        self.assertIn(NOTHING_SHOWN, html)
        self.assertIn(f'{left_out} In Python, <code>decide_stabilization</code> takes other primes and '
                      'larger limits.', html)
        for text in ('<b>No.</b>', '<b>Yes.</b>', 'Legendrian knot', 'positive stabilization', 'stabilization_steps'):
            self.assertNotIn(text, html)

    def test_number_of_places(self):
        primes = inspect.signature(decide_stabilization).parameters['primes'].default
        self.assertEqual(N_STABILIZATION_NUMBERS, sum((p - 1) * (p - 2) for p in primes))
        self.assertEqual(N_STABILIZATION_NUMBERS, 14)

    def test_defaults_and_the_plat(self):
        """The test gets the oriented plat and no limits of its own."""
        with mock.patch.object(plat_pages, 'decide_stabilization', wraps=decide_stabilization) as asked:
            make_page(page_of('stabilization', f'{STABILIZED_TREFOIL}&orientation_flips=1'))
        (plat,), options = asked.call_args
        self.assertEqual((type(plat), plat.knots[0]['rot'], options), (ll.PlatDiagram, 1, {}))
        self.assertEqual(asked.call_count, 1)


class TestSteps(PushoffTest):

    def test_page_and_file(self):
        query = f'{STABILIZED_TREFOIL}&orientation_flips=true'
        shown = self.client.get(stabilization_url(query, '/stabilization_steps'))
        saved = self.client.get(stabilization_url(query, '/export.stabilization_steps'))
        self.assertEqual((shown.status_code, shown.headers['X-Complete-Page']), (200, 'true'))
        self.assertEqual(shown.data, saved.data)
        self.assertNotIn('Content-Disposition', shown.headers)
        name = 'transverse_stabilization_plat_4_0_1_1_1_other_orientation.html'
        self.assertEqual(saved.headers['Content-Disposition'], f'attachment; filename="{name}"')
        html = shown.get_data(as_text=True)
        # The page is that of the plat, with its pictures of the plat and the grid, and not that of the braid
        self.assertEqual(html, steps_of_the_stabilized_trefoil())
        self.assertEqual(page_filename(page_of('stabilization', STABILIZED_TREFOIL)),
                         'transverse_stabilization_plat_4_0_1_1_1.html')

    def test_no_steps(self):
        """Without a 'yes' the steps lead to the test, for a new answer and for a saved one."""
        for _ in range(2):
            for page in ('/stabilization_steps', '/export.stabilization_steps'):
                response = self.client.get(stabilization_url(TREFOIL, page))
                self.assertEqual(response.status_code, 302)
                self.assertIn('<b>No.</b>', self.app_page(response.location, 200))


class TestWaiting(PushoffTest):

    def test_limits_and_failures(self):
        url = stabilization_url(TREFOIL)
        for error, status, text in (
                (ComputationTimeout(5), 503, 'The computation was stopped after 5 seconds, the time limit'),
                (ComputationOutOfMemory(1024), 503, 'The computation needed more than the 1024 MB of memory'),
                (RuntimeError('no check'), 500, 'The computation failed: RuntimeError')):
            with (self.subTest(error=error), app_config(COMPUTE_TIMEOUT=5, COMPUTE_MEMORY_MB=1024),
                  mock.patch.object(jobs, 'run_with_timeout', side_effect=error) as run):
                self.app_page(url, status)
                steps = [self.client.get(stabilization_url(TREFOIL, page)).location
                         for page in ('/stabilization_steps', '/export.stabilization_steps')]
                for address in (url, *steps):
                    html = self.app_page(address, status)
                    self.assertIn(text, html)
                    self.assertIn(NOTHING_SHOWN, html)
                    for other in ('<b>No.</b>', 'data-progress', 'Start again'):
                        self.assertNotIn(other, html)
                run.assert_called_once()

    def test_child_process(self):
        with app_config(COMPUTE_TIMEOUT=300, COMPUTE_WAIT=600):
            self.assertIn('<b>No.</b>', self.app_page(stabilization_url(TREFOIL), 200))

    def test_waiting_and_stop(self):
        started = []

        def run(func, arg, timeout, memory_mb, stop):
            started.append(arg)
            self.assertTrue(stop.wait(60))
            raise jobs.ComputationStopped

        url = stabilization_url(f'{TREFOIL}&auto_dgas=lch&orientation_flips=true')
        steps = url.replace('/stabilization', '/stabilization_steps')
        with app_config(COMPUTE_TIMEOUT=60, COMPUTE_WAIT=0), mock.patch.object(jobs, 'run_with_timeout', run):
            html = self.app_page(url, 202)
            progress = unescape(re.search('data-progress="([^"]*)"', html)[1])
            stop = unescape(re.search('<form method="post" action="([^"]*)"', html)[1])
            again = unescape(re.search('<noscript><meta http-equiv="refresh" content="2; url=([^"]*)">', html)[1])

            def asked():
                return json.loads(self.client.get(progress).data)
            self.assertIn('page=stabilization&', progress)
            self.assertIn(f'data-when-stopped="Stopped. {NOTHING_SHOWN}"', html)
            self.assertIn(f'Still running the transverse stabilization test of plat 4: 1,1,1, {OTHER}: 0 s so far (the '
                          'limit is 60 s).', html)
            self.app_page(again, 202)
            self.app_page(self.client.get(steps).location, 202)
            self.assertEqual(len(started), 1)
            self.assertTrue(asked()['computing'])
            response = self.client.post(stop)
            self.assertEqual(response.status_code, 303)
            self.assertEqual(asked(), {'computing': False, 'stopped': True})
            for address in (response.location, again, self.client.get(steps).location):
                html = self.app_page(address, 503)
                self.assertIn(f'data-stopped>Stopped. {NOTHING_SHOWN}', html)
            self.assertEqual(len(started), 1)
            self.app_page(unescape(re.search('<a href="([^"]*)">Start again</a>', html)[1]), 202)
            self.assertEqual(len(started), 2)
            self.client.post(stop)

    def test_stopping_one_orientation_leaves_the_other(self):
        def run(func, arg, timeout, memory_mb, stop):
            self.assertTrue(stop.wait(60))
            raise jobs.ComputationStopped

        queries = (TREFOIL, f'{TREFOIL}&orientation_flips=true')
        for first, second in (queries, queries[::-1]):
            with (self.subTest(first=first), mock.patch.object(jobs, 'run_with_timeout', run),
                  app_config(COMPUTE_TIMEOUT=60, COMPUTE_WAIT=0)):
                for query in queries:
                    self.app_page(stabilization_url(query), 202)
                self.client.post(f'/stop?page=stabilization&{first}')
                states = [json.loads(self.client.get(f'/api/progress?page=stabilization&{query}').data)
                          for query in (first, second)]
                self.assertEqual([state['computing'] for state in states], [False, True])


class TestKeysAndLists(PushoffTest):

    def test_key(self):
        def key(kind, query):
            return page_key(page_of(kind, query))

        first = key('stabilization', TREFOIL)
        for more in ('auto_dgas=lch,rsft', 'coeff_mod=0', 'lch_signs=true', 'rulings=true', 'orientation_flips=false'):
            self.assertEqual(key('stabilization', f'{TREFOIL}&{more}'), first)
        others = [key('stabilization', f'{TREFOIL}&orientation_flips=true'),
                  key('stabilization', f'{TREFOIL}&reverse_front=true'),
                  key('stabilization', STABILIZED_TREFOIL), key('linearized', f'{TREFOIL}&coeff_mod=2'),
                  key('rulings', f'{TREFOIL}&rulings=true&ruling_rho=0')]
        self.assertEqual(len({first, *others}), len(others) + 1)

    def test_no_answer_for_the_other_orientation(self):
        """Both orientations one after the other, new and saved."""
        both = {query: self.client.get(stabilization_url(query)).data
                for query in (STABILIZED_TREFOIL, f'{STABILIZED_TREFOIL}&orientation_flips=true')}
        self.assertEqual(['<b>Yes.</b>' in page.decode() for page in both.values()], [False, True])
        for query, page in both.items():
            self.assertEqual(self.client.get(stabilization_url(query)).data, page)

    def test_in_no_list(self):
        store = APP.config['STORE']
        self.client.get('/?link=m3_1&lazy_disks=true')

        def lists():
            found = [json.loads(self.client.get(f'/api/search?q={text}').data)
                     for text in ('', 'm3_1', 'stabilization')]
            return (found, store.count(), self.client.get('/similar?link=m3_1&lazy_disks=true').data)

        before = lists()
        for flips in ('false', 'true'):
            self.app_page(stabilization_url(f'link=m3_1&orientation_flips={flips}'), 200)
        self.assertEqual(lists(), before)

    def test_nothing_new_elsewhere(self):
        """The CSV and LaTeX exports, the search and the tables of /compare, whose rows are those of the other
        invariants. /compare has only a link to the page about both pushoffs."""
        query = f'{STABILIZED_TREFOIL}&lazy_disks=true'
        texts = [self.client.get(url).get_data(as_text=True)
                 for url in (f'/export.csv?{query}', f'/export.tex?{query}', f'/similar?{query}')]
        compare = self.client.get('/compare?a=m3_1&b=m3_1%26orientation_flips%3Dtrue').get_data(as_text=True)
        self.assertEqual(compare.count('pushoff'), 1)
        tables = re.findall('<table.*?</table>', compare, re.DOTALL)
        self.assertGreater(len(tables), 0)
        for text in map(str.lower, texts + tables):
            for word in ('pushoff', 'self-linking', 'self_linking', 'stabilization'):
                self.assertNotIn(word, text)
        self.assertEqual(json.loads(self.client.get('/api/search?q=pushoff').data)['saved'], [])

    def test_marks(self):
        html = with_page_links(str(page_mark('stabilization', 1)), MultiDict([('link', '"><b>x</b>&y')]))
        self.assertNotIn('<b>', html)
        self.assertEqual(flips_of(unescape(re.search('href="([^"]*)"', html)[1])), 'true')
        for number in (2, -1):
            with self.assertRaisesRegex(ValueError, 'There is no page'):
                page_mark('stabilization', number)

    def test_names_stay_text(self):
        bad = '</script><b>bold</b>'
        with mock.patch.object(plat_pages, 'request_label', return_value=bad):
            for query in (TREFOIL, TWO_COMPONENTS, f'{STABILIZED_TREFOIL}&orientation_flips=true'):
                response = self.client.get(stabilization_url(query))
                self.assertNotIn('<b>bold', response.get_data(as_text=True))
            steps = self.client.get(stabilization_url(query, '/export.stabilization_steps'))
            self.assertNotIn('<b>bold', steps.get_data(as_text=True))
            self.assertRegex(steps.headers['Content-Disposition'], r'^attachment; filename="[A-Za-z0-9_-]+\.html"$')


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
