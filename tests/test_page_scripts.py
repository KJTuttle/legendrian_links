"""The scripts of the web app's pages, run by Node on the small stand-in for a browser's page in page_scripts/dom.mjs.
They are skipped where there is no Node."""
import json
import shutil
import subprocess
import unittest
from html.parser import HTMLParser
from pathlib import Path
from unittest import mock
from urllib.parse import urlencode

from legendrian_links.web import jobs
from legendrian_links.web.app import APP
from test_web_features import app_config

HERE = Path(__file__).resolve().parent
STATIC = Path(APP.root_path) / 'static'
NODE = shutil.which('node')
VOID = {'area', 'base', 'br', 'col', 'embed', 'hr', 'img', 'input', 'link', 'meta', 'source', 'track', 'wbr'}


class PageReader(HTMLParser):
    """The elements of a page, each with its tag, attributes, the number of its parent and its first text, and the
    page's inline scripts."""

    def __init__(self, html):
        super().__init__()
        self.elements, self.scripts, self.open = [], [], []
        self.feed(html)
        self.close()

    def handle_starttag(self, tag, attrs):
        self.elements.append({'tag': tag, 'attributes': {k: v or '' for k, v in attrs}, 'text': '',
                              'parent': self.open[-1] if self.open else None})
        if tag not in VOID:
            self.open.append(len(self.elements) - 1)

    def handle_startendtag(self, tag, attrs):
        self.handle_starttag(tag, attrs)
        if tag not in VOID:
            self.open.pop()

    def handle_endtag(self, tag):
        while self.open and self.elements[self.open.pop()]['tag'] != tag:
            pass

    def handle_data(self, data):
        if self.open:
            element = self.elements[self.open[-1]]
            if element['tag'] == 'script':
                self.scripts.append(data)
            elif not element['text']:
                element['text'] = data


@unittest.skipUnless(NODE, "needs Node")
class TestPageScripts(unittest.TestCase):

    def run_node(self, name, html, **more):
        page = PageReader(html)
        given = json.dumps({'elements': page.elements, 'scripts': page.scripts, **more})
        done = subprocess.run([NODE, str(HERE / 'page_scripts' / f'{name}.mjs')], input=given, capture_output=True,
                              text=True, encoding='utf-8', timeout=60)
        self.assertEqual(done.returncode, 0, done.stderr[-3000:])

    def page(self, url):
        response = APP.test_client().get(url)
        self.assertEqual(response.status_code, 200)
        return response.get_data(as_text=True)

    def test_browser_shell(self):
        self.run_node('shell', (HERE.parent / 'browser' / 'index.html').read_text(encoding='utf-8'))

    def test_editor(self):
        for plat, url in (({'n_strands': 4}, '/editor?n_strands=4&crossings=1,0,2'),
                          ({'n_strands': 1}, '/editor?n_strands=1&num_strands_per_handle=1')):
            with self.subTest(url=url):
                self.run_node('editor', self.page(url), plat=plat)

    def test_results(self):
        self.run_node('results', self.page('/?n_strands=4&crossings=1,1,1&auto_dgas=lch'),
                      script=(STATIC / 'app.js').read_text(encoding='utf-8'))

    def test_results_without_the_table_of_pairs(self):
        for query in ('auto_dgas=lch&lin_only=true', 'auto_dgas=rsft'):
            with self.subTest(query=query):
                self.run_node('results_linearized', self.page(f'/?link=polyfillable&{query}'),
                              script=(STATIC / 'app.js').read_text(encoding='utf-8'))

    def test_waiting_for_moves(self):
        """After a Stop the page of /moves says so and does not load again."""
        def wait_for_stop(func, arg, timeout, memory_mb, stop):
            stop.wait(60)
            raise jobs.ComputationStopped

        query = urlencode({'a': 'm3_1', 'b': '4_1'})
        with app_config(COMPUTE_WAIT=0, COMPUTE_TIMEOUT=60), mock.patch.object(jobs, 'run_with_timeout', wait_for_stop):
            response = APP.test_client().get(f'/moves?{query}')
            APP.test_client().post(f'/stop?{query}')
        self.assertEqual(response.status_code, 202)
        self.run_node('waiting', response.get_data(as_text=True), progress=f'/api/progress?{query}',
                      script=(STATIC / 'app.js').read_text(encoding='utf-8'),
                      stopped='Stopped. This shows nothing about the knots, which can be the same or different.')

    def test_waiting_for_a_page_about_a_plat(self):
        """The same for /rulings and /linearized."""
        def wait_for_stop(func, arg, timeout, memory_mb, stop):
            stop.wait(60)
            raise jobs.ComputationStopped

        for kind, query, things in (('rulings', 'link=m3_1&rulings=true&ruling_rho=0', 'rulings'),
                                    ('linearized', 'link=m3_1&coeff_mod=3', 'augmentations')):
            with (self.subTest(kind=kind), app_config(COMPUTE_WAIT=0, COMPUTE_TIMEOUT=60),
                  mock.patch.object(jobs, 'run_with_timeout', wait_for_stop)):
                response = APP.test_client().get(f'/{kind}?{query}')
                APP.test_client().post(f'/stop?page={kind}&{query}')
                self.assertEqual(response.status_code, 202)
                self.run_node('waiting', response.get_data(as_text=True),
                              progress=f'/api/progress?page={kind}&{query}',
                              script=(STATIC / 'app.js').read_text(encoding='utf-8'),
                              stopped=f'Stopped. This does not mean that there are no {things}.')


if __name__ == '__main__':
    unittest.main()
