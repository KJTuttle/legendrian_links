"""The browser version of the web app (browser/): the pages app_bridge.py makes, and running without threads, child
processes and timers, which Python has none of in a browser. browser/smoke_test.mjs checks the built site itself."""
import signal
import sys
import threading
import unittest
from pathlib import Path
from unittest import mock

import sympy

from helpers import comparable_list_of_dicts
from legendrian_links import polynomials
from legendrian_links.web import jobs

BROWSER = Path(__file__).resolve().parent.parent / 'browser'
sys.path.insert(0, str(BROWSER))

import app_bridge


class TestBridge(unittest.TestCase):

    def test_pages_need_no_server(self):
        for url in ('/', '/?link=m3_1&auto_dgas=lch', '/editor?link=m3_1', '/compare?a=m3_1&b=m3_1',
                    '/similar?link=m3_1&auto_dgas=lch', '/?link=not-a-link'):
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
