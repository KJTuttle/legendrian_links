"""The command-line tools (legendrian_links/cli.py) and scripts/pickled_run.py."""
import contextlib
import importlib.util
import io
import os
import subprocess
import sys
import tempfile
import unittest

import legendrian_links as ll
from legendrian_links import cli

ROOT = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..')


def load_script(name):
    spec = importlib.util.spec_from_file_location(name, os.path.join(ROOT, 'scripts', f'{name}.py'))
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


class TestCommands(unittest.TestCase):

    def test_surgery_returns_nothing(self):
        """The console script exits with the command's return value, so the command must return None."""
        with tempfile.TemporaryDirectory() as tmp, contextlib.redirect_stdout(io.StringIO()):
            self.assertIsNone(cli.surgery(['--n-strands', '2', '--degrees', '0-2', '--max-weight', '4',
                                           '--json', os.path.join(tmp, 'out.json')]))

    def test_module_entry_point(self):
        with tempfile.TemporaryDirectory() as tmp:
            path = os.path.join(tmp, 'out.json')
            done = subprocess.run([sys.executable, '-m', 'legendrian_links.cli', 'surgery', '--sh', '--n-strands', '2',
                                   '--degrees', '0-2', '--max-weight', '6', '--json', path],
                                  capture_output=True, text=True, check=True)
            self.assertIn('Wrote', done.stdout)
            self.assertTrue(os.path.exists(path))

    def test_unknown_command(self):
        with self.assertRaises(SystemExit):
            cli.main(['nonsense'])

    def test_atlas_scan(self):
        """The Hopf link of two tb = -1 unknots: one profile line per shift."""
        with contextlib.redirect_stdout(io.StringIO()) as out:
            profiles = cli.run_atlas_scan(['L2a1_1', '--shifts', '0', '1'])
        self.assertEqual(sorted(profiles['L2a1_1']), [0, 1])
        self.assertIn('L2a1_1: tb', out.getvalue())

    def test_atlas_scan_unknown_name(self):
        with self.assertRaises(SystemExit):
            cli.run_atlas_scan(['L99z1_1'])

    def test_surgery_link_has_no_handles(self):
        with self.assertRaises(SystemExit) as stopped:
            cli.run_surgery(['--link', 'm3_1', '--strands-per-handle', '2', '--sh'])
        self.assertIn('--strands-per-handle', str(stopped.exception))


class TestPickledRun(unittest.TestCase):

    def test_build_then_resume(self):
        """The trefoil in two runs: build and find the augmentations, then resume for the bilinearized homology."""
        script = load_script('pickled_run')
        with tempfile.TemporaryDirectory() as tmp:
            path = os.path.join(tmp, 'm3_1.pk')
            first = script.main(['--link', 'm3_1', '--pickle', path, '--steps', 'aug_data,augs'])
            second = script.main(['--pickle', path, '--resume', '--steps', 'bilin'])
            self.assertEqual(second.n_augs, first.n_augs)
            self.assertTrue(second.bilin_polys)
            loaded = ll.DGA.from_pickle(path, decompress=True)
            self.assertEqual(loaded.n_augs, first.n_augs)

    def test_needs_a_source(self):
        script = load_script('pickled_run')
        with self.assertRaises(SystemExit), contextlib.redirect_stderr(io.StringIO()):
            script.main(['--pickle', 'x.pk'])


if __name__ == "__main__":
    unittest.main()
