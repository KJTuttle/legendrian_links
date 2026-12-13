"""The surgery CH script and the web app flag (milestone M8)."""
import importlib.util
import json
import os
import re
import tempfile
import time
import unittest

import pytest

from legendrian_links.surgery import parse_degrees
from legendrian_links.web.app import APP


SCRIPT_PATH = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'scripts', 'surgery_ch_script.py')


def load_script():
    spec = importlib.util.spec_from_file_location('surgery_ch_script', SCRIPT_PATH)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def run_script(*argv):
    """Run the script's main with these arguments; return the result and the JSON it wrote."""
    with tempfile.TemporaryDirectory() as tmp:
        path = os.path.join(tmp, 'out.json')
        result = load_script().main(list(argv) + ['--json', path])
        with open(path) as f:
            return result, json.load(f)


def surgery_rows(html):
    """The rows (k, h_k, stable, c_k, dim CH_k) of the surgery table on a rendered page."""
    block = html[html.index('Contact homology after'):]
    return [tuple(re.findall(r'<td>(.*?)</td>', row)) for row in re.findall(r'<tr><td>.*?</tr>', block)]


class TestParseDegrees(unittest.TestCase):

    def test_forms(self):
        self.assertEqual(parse_degrees('0-4'), [0, 1, 2, 3, 4])
        self.assertEqual(parse_degrees('3,1'), [1, 3])
        self.assertEqual(parse_degrees('-1-1'), [-1, 0, 1])
        self.assertEqual(parse_degrees('2'), [2])
        with self.assertRaises(ValueError):
            parse_degrees('1..3')


class TestScript(unittest.TestCase):

    def test_symplectic_homology_with_handle(self):
        """--sh with a cancelling handle pair beside the standard unknot gives SH(T*S^2): rank 1 in degrees 0-4."""
        result, output = run_script('--sh', '--n-strands', '3', '--handles', '1', '--degrees', '0-4', '--max-weight',
                                    '8', '--window', '4')
        self.assertEqual(result.h, {j: 1 for j in range(5)})
        self.assertEqual(output['plat']['num_strands_per_handle'], [1])
        self.assertEqual(output['sh_degree']['2'], 0)

    def test_handles_need_sh(self):
        with self.assertRaises(SystemExit):
            run_script('--n-strands', '3', '--handles', '1', '--degrees', '0-2', '--max-weight', '4')

    def test_unknot(self):
        """The tb = -1 unknot gives CH(T*S^2): Q in degree 1 and Q^2 in each odd degree >= 3."""
        result, output = run_script('--n-strands', '2', '--degrees', '0-7', '--max-weight', '8', '--window', '2')
        expected = {k: (0 if k % 2 == 0 else 1 if k == 1 else 2) for k in range(8)}
        self.assertEqual({k: result.ch_bounds[k] for k in range(8)}, {k: (v, v) for k, v in expected.items()})
        self.assertEqual(output['plat'], {'n_strands': 2, 'front_crossings': []})
        self.assertEqual(output['max_weight'], 8)
        self.assertEqual({int(k): v for k, v in output['h'].items() if int(k) >= 0},
                         {k: k % 2 for k in range(8)})

    def test_link_name(self):
        result, output = run_script('--link', 'm3_1', '--degrees', '3', '--max-weight', '6', '--window', '0')
        self.assertEqual(output['link'], 'm3_1')
        self.assertEqual(output['plat'], {'n_strands': 4, 'front_crossings': [1, 1, 1]})
        self.assertEqual(result.degrees, (3,))

    @pytest.mark.slow
    def test_trefoil_reproduces_m7(self):
        """The script gives the M7 numbers for the trefoil at cap 10, window 2."""
        result, _ = run_script('--link', 'm3_1', '--degrees', '0-4', '--max-weight', '10', '--window', '2')
        self.assertEqual([result.h[k] for k in range(5)], [3892, 109, 0, 0, 0])
        self.assertEqual([result.ch_bounds[k] for k in range(5)], [(3892, 3892), (109, 109), (0, 0), (1, 1), (0, 0)])


class TestWebApp(unittest.TestCase):

    def setUp(self):
        self.client = APP.test_client()

    def test_trefoil(self):
        """The trefoil URL renders the table at the default cap in under 30 seconds."""
        start = time.time()
        response = self.client.get('/?n_strands=4&crossings=1,1,1&surgery_ch=True')
        self.assertLess(time.time() - start, 30)
        self.assertEqual(response.status_code, 200)
        html = response.get_data(as_text=True)
        self.assertIn('weight at most 8', html)
        self.assertIn('bounded, not computed', html)
        rows = surgery_rows(html)
        self.assertEqual([row[0] for row in rows], ['0', '1', '2', '3', '4'])
        self.assertEqual(rows[3], ('3', '0', 'yes', '1', '1'))

    def test_degrees_flag(self):
        html = self.client.get('/?n_strands=2&surgery_ch=True&surgery_degrees=1,3&surgery_max_weight=6').get_data(
            as_text=True)
        self.assertIn('weight at most 6', html)
        self.assertEqual([row[0] for row in surgery_rows(html)], ['1', '3'])

    def test_cap_refused_above_10(self):
        response = self.client.get('/?n_strands=2&surgery_ch=True&surgery_max_weight=11')
        self.assertEqual(response.status_code, 400)
        self.assertIn('surgery_ch_script.py', response.get_data(as_text=True))

    def test_bad_flags_refused(self):
        """A cap below 1, or a cap or degrees that do not parse, get a 400 response rather than a server error."""
        for query in ('surgery_max_weight=0', 'surgery_max_weight=abc', 'surgery_degrees=1-x'):
            response = self.client.get(f'/?n_strands=2&surgery_ch=True&{query}')
            self.assertEqual(response.status_code, 400, query)

    def test_nothing_runs_without_the_flag(self):
        html = self.client.get('/?n_strands=4&crossings=1,1,1').get_data(as_text=True)
        self.assertNotIn('Contact homology after', html)

    def test_refused_diagram_shows_the_reason(self):
        html = self.client.get('/?n_strands=2&crossings=0&surgery_ch=True').get_data(as_text=True)
        self.assertIn('Not computed: component 0 has rot', html)


if __name__ == '__main__':
    unittest.main()
