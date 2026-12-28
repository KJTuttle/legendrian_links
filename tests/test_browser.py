"""The browser version of the web app (browser/): the pages app_bridge.py makes, and running without threads, child
processes and timers, which Python has none of in a browser. browser/smoke_test.mjs checks the built site itself."""
import signal
import sys
import threading
import unittest
from pathlib import Path
from unittest import mock
from urllib.parse import urlencode

import sympy

from helpers import comparable_list_of_dicts
from legendrian_links import polynomials
from legendrian_links.web import jobs
from legendrian_links.web.app import APP
from test_web_features import app_config

BROWSER = Path(__file__).resolve().parent.parent / 'browser'
sys.path.insert(0, str(BROWSER))

import app_bridge


class TestBridge(unittest.TestCase):

    def test_pages_need_no_server(self):
        for url in ('/', '/?link=m3_1&auto_dgas=lch', '/editor?link=m3_1', '/compare?a=m3_1&b=m3_1',
                    '/similar?link=m3_1&auto_dgas=lch', '/moves?a=m3_1&b=m3_1', '/?link=not-a-link'):
            with self.subTest(url=url):
                status, kind, filename, page = app_bridge.handle(url)
                self.assertEqual(status, 400 if 'not-a-link' in url else 200)
                self.assertEqual((kind, filename), ('text/html', ''))
                self.assertNotIn('/static/', page)
                self.assertNotIn('src="/', page)
                # The bridge comes before the scripts of the page, which use it
                self.assertLess(page.index('window.parent.shell'), page.index('setUpSearch'))

    def test_exports_are_files(self):
        status, kind, filename, text = app_bridge.handle('/export.csv?link=m3_1&auto_dgas=lch')
        self.assertEqual((status, kind), (200, 'text/csv'))
        self.assertTrue(filename.endswith('.csv'), filename)
        self.assertIn('q + 2', text)

    def test_steps_stay_as_they_are(self):
        """The page of steps is complete in itself. /steps shows it, and /export.steps has a file name."""
        query = urlencode({'a': 'm3_1', 'b': 'm3_1&reverse_front=true'})
        with app_config(COMPUTE_WAIT=600):
            page = APP.test_client().get(f'/steps?{query}').get_data(as_text=True)
            self.assertTrue(page.startswith('<!DOCTYPE html>'))
            self.assertNotIn('window.parent.shell', page)
            self.assertEqual(app_bridge.handle(f'/steps?{query}'), [200, 'text/html', '', page])
            self.assertEqual(app_bridge.handle(f'/export.steps?{query}'),
                             [200, 'text/html', 'moves_m3_1_and_m3_1_front_reversed.html', page])
            status, kind, filename, page = app_bridge.handle(f'/moves?{query}')
            self.assertEqual((status, kind, filename), (200, 'text/html', ''))
            self.assertIn('window.parent.shell', page)
            self.assertIn('/steps?', page)

    def test_steps_without_an_answer_lead_to_moves(self):
        """In every other case both addresses give the page of /moves, with the bridge and without a file name."""
        a, b = 'm3_1', 'm3_1&reverse_front=true'

        def check(wanted, text, a=a, b=b):
            for address in ('/steps', '/export.steps'):
                with self.subTest(address=address, text=text):
                    status, kind, filename, page = app_bridge.handle(f"{address}?{urlencode({'a': a, 'b': b})}")
                    self.assertEqual((status, kind, filename), (wanted, 'text/html', ''))
                    self.assertIn('<h1>Look for moves between two knots</h1>', page)
                    self.assertIn('window.parent.shell', page)
                    self.assertIn(text, page)

        with app_config(COMPUTE_WAIT=600):
            check(200, 'The search did not decide.', a='m5_2_1', b='m3_1')
            check(200, 'These are different Legendrian knots', b='4_1')
            check(400, 'one is not given', b='')
            check(400, 'has 2 components', b='polyfillable')
        for error, status, text in ((jobs.ComputationTimeout(5), 503, 'the time limit'),
                                    (MemoryError(), 503, 'MB of memory'), (RuntimeError(), 500, 'The search failed')):
            with app_config(COMPUTE_WAIT=600), mock.patch.object(jobs, 'run_with_timeout', side_effect=error):
                check(status, text)

        def wait_for_stop(func, arg, timeout, memory_mb, stop):
            stop.wait(60)
            raise jobs.ComputationStopped

        with app_config(COMPUTE_WAIT=0, COMPUTE_TIMEOUT=60), mock.patch.object(jobs, 'run_with_timeout', wait_for_stop):
            check(202, 'Still running the search')
            APP.test_client().post(f"/stop?{urlencode({'a': a, 'b': b})}")
            check(503, 'Search again')

    def test_stop_shows_the_form(self):
        """What the Stop button of the browser version asks for when it ends a search before there is a page."""
        status, _, _, page = app_bridge.handle('/form?a=m3_1&b=4_1')
        self.assertEqual(status, 200)
        self.assertIn('window.parent.shell', page)

    def test_changed_layout_is_noticed(self):
        with self.assertRaises(ValueError):
            app_bridge.self_contained('<html></html>')


class TestWithoutThreads(unittest.TestCase):

    def test_jobs_run_at_once(self):
        with (mock.patch.object(jobs, 'IN_BROWSER', True),
              mock.patch.object(threading.Thread, 'start', side_effect=RuntimeError("can't start new thread")),
              mock.patch.object(jobs, 'mp_context', side_effect=OSError('no processes'))):
            runner = jobs.JobRunner(1)
            seen = []
            job = runner.submit('a', abs, -3, 60, 1024, on_done=seen.append)
            self.assertTrue(job.wait(0))
            self.assertEqual((job.state, job.result, job.error), ('done', 3, None))
            bad = runner.submit('b', int, 'not a number', 60, 1024, on_done=seen.append)
            self.assertIsInstance(bad.error, ValueError)
            self.assertEqual(seen, [job, bad])

    @unittest.skipUnless(hasattr(signal, 'setitimer'), 'needs setitimer')
    def test_zero_set_without_timers(self):
        """Pyodide has SIGALRM but not setitimer. zero_set used to stop with an AttributeError there."""
        a, b, c = sympy.symbols('a,b,c')
        polys = [a * b + 1, b + c, a + b * c]
        setitimer = signal.setitimer
        del signal.setitimer
        try:
            got = polynomials.zero_set(polys=polys, symbols=[a, b, c], modulus=2)
        finally:
            signal.setitimer = setitimer
        self.assertEqual(comparable_list_of_dicts(polynomials.expand_zero_set_from_unset(got, modulus=2)),
                         comparable_list_of_dicts([{a: 1, b: 1, c: 1}]))


if __name__ == "__main__":
    unittest.main()
