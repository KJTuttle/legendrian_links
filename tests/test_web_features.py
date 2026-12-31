"""The web app's background jobs, memory limit, saved results, search, exports, compare and similar pages, plat
editor, drawing and disk outlines."""
import contextlib
import copy
import csv
import gzip
import io
import json
import os
import re
import sqlite3
import subprocess
import sys
import tempfile
import threading
import time
import unittest
from html import unescape
from pathlib import Path
from unittest import mock
from urllib.parse import parse_qs, unquote, urlencode

import sympy
from werkzeug.datastructures import MultiDict

import legendrian_links as ll
from legendrian_links.web import jobs
from legendrian_links.web.app import APP, compare_rows, computing_state, query_of, side_args
from legendrian_links.web.arguments import (
    LINK_NAMES,
    LinkRequest,
    canonical_args,
    parse_request,
    request_key,
    request_label,
)
from legendrian_links.web.compute import (
    KNOT_COLORS,
    comparable_invariants,
    compute_results,
    dga_data,
    diagram_dependent_values,
    generator_order,
    get_dga_context,
    get_disks_context,
    looks_like_polynomial,
    polynomial_key,
    show_formula,
    show_links,
    show_subscripts,
    tex_symbol_name,
)
from legendrian_links.web.export import python_code, to_csv
from legendrian_links.web.store import PAGE_FILES, ResultStore, code_fingerprint

MB = 1024 * 1024


def summary_facts(html: str) -> dict[str, str]:
    """The names and values at the top of a results page, without the copy buttons."""
    facts = ' '.join(html[html.index('<dl class="facts">'):html.index('</dl>')].split())
    facts = re.sub(r'<span class="polynomial">(.*?)<button.*?</button>(,?)</span>', r'\1\2', facts)
    return {name: value.strip() for name, value in re.findall(r'<dt>(.*?)</dt><dd>(.*?)</dd>', facts)}


def use_cpu_past_the_limit(seconds):
    """Set a CPU limit, then compute until it ends this process."""
    if jobs.set_cpu_limit(seconds):
        while True:
            pass


def allocate(n_bytes):
    """Allocate this many bytes, and return only how many, since sending them back would take more memory."""
    return len(bytearray(n_bytes))


def fail_like_a_refused_allocation(_):
    """What CPython can raise when an allocation fails inside C code under a memory limit."""
    raise SystemError('error return without exception set')


class TooLargeToPickle:
    """A result for which the memory runs out when it is pickled."""

    def __reduce__(self):
        raise MemoryError


def compute_too_large_to_pickle(_):
    return TooLargeToPickle()


def temporary_folder(kind: str) -> tempfile.TemporaryDirectory:
    """A folder legendrian-{kind}-test-... that goes at the end of its with block or with cleanup(). On Windows a file
    that is still open cannot be deleted. Then the folder stays, without an error."""
    return tempfile.TemporaryDirectory(prefix=f'legendrian-{kind}-test-', ignore_cleanup_errors=True)


def stop_jobs(runner: jobs.JobRunner) -> None:
    """Stop the jobs that are not done, and wait for their ends: a job can have the file of the store open."""
    unfinished = [job for job in list(runner._jobs.values()) if job.state != 'done']
    for job in unfinished:
        runner.stop(job.key)
    for job in unfinished:
        job.wait(10)


@contextlib.contextmanager
def app_config(**config):
    """Run with these APP.config values, by default a fresh store and fresh jobs, so no saved result or job from
    another test is reused; then stop the jobs, put the old values back and remove the store."""
    with temporary_folder('web') as folder:
        config = {'STORE': ResultStore(Path(folder) / 'results.sqlite3'), 'JOBS': jobs.JobRunner(2), **config}
        old = {key: APP.config[key] for key in config}
        APP.config.update(config)
        try:
            yield
        finally:
            APP.config.update(old)
            stop_jobs(config['JOBS'])


def augmentation_section(html: str, name: str) -> str:
    """The part of a results page about the augmentations of LCH or RSFT."""
    return html.partition(f'<section id="{name.lower()}-augmentations">')[2].partition('</section>')[0]


def rows_of_numbers(html: str, name: str) -> tuple[list[str], dict[int, list[str]]]:
    """The table of the class name in a part of a page: the texts of its first row, and the cells of the other rows by
    the number of their augmentation. The cells keep their tags."""
    table = html.partition(f'<table class="{name} numbers">')[2].partition('</table>')[0]
    head, *rows = re.findall(r'<tr[^>]*>(.*?)</tr>', table, re.DOTALL)
    return ([re.sub('<.*?>', '', cell) for cell in re.findall(r'<th>(.*?)</th>', head)],
            {int(re.findall(r'data-aug="(\d+)"', row)[0]): re.findall(r'<td[^>]*>(.*?)</td>', row) for row in rows})


def request_of(query: str) -> LinkRequest:
    return parse_request(MultiDict(re.findall(r'([^&=]+)=([^&]*)', query)))


class TestJobs(unittest.TestCase):

    def test_memory_limit(self):
        start = time.time()
        with self.assertRaises(jobs.ComputationOutOfMemory):
            jobs.run_with_timeout(bytearray, 600 * MB, 60, memory_mb=200)
        self.assertLess(time.time() - start, 30)
        # Below the limit the computation runs as usual
        self.assertEqual(len(jobs.run_with_timeout(bytearray, 20 * MB, 60, memory_mb=400)), 20 * MB)
        # A refused allocation can also show up as a SystemError
        with self.assertRaises(jobs.ComputationOutOfMemory):
            jobs.run_with_timeout(fail_like_a_refused_allocation, None, 60, memory_mb=400)

    def test_memory_limit_leaves_out_what_the_process_holds(self):
        # A child process holds more than 50 MB before it computes anything, on any number of CPUs
        self.assertEqual(jobs.run_with_timeout(allocate, 20 * MB, 60, memory_mb=50), 20 * MB)
        with self.assertRaises(jobs.ComputationOutOfMemory):
            jobs.run_with_timeout(allocate, 60 * MB, 60, memory_mb=50)

    def test_memory_runs_out_while_the_result_is_sent(self):
        with self.assertRaises(jobs.ComputationOutOfMemory):
            jobs.run_with_timeout(compute_too_large_to_pickle, None, 60, memory_mb=400)

    def test_out_of_memory_message_is_sent_after_the_exception(self):
        """While an exception is handled, it still holds the memory of the computation, and send needs some too."""
        def refuse(error):
            raise error

        for error, refused_by in ((MemoryError(), 'func'), (SystemError(), 'func'), (MemoryError(), 'send')):
            with self.subTest(error=error, refused_by=refused_by), mock.patch.object(jobs, 'set_memory_limit'):
                sent = []

                def send(result, error=error, sent=sent):
                    if result == 'too large':
                        raise error
                    sent.append((result, sys.exception()))

                func = refuse if refused_by == 'func' else lambda _: 'too large'
                jobs._run_child(func, error, mock.Mock(send=send), memory_mb=400)
                self.assertEqual(sent, [(jobs._OUT_OF_MEMORY, None)])

    def test_data_segment_that_cannot_be_read(self):
        for status in ({'side_effect': FileNotFoundError}, {'return_value': b'Name:\tpython\nVmRSS:\t   80 kB\n'}):
            with self.subTest(status=status), mock.patch.object(Path, 'read_bytes', **status):
                self.assertEqual(jobs.data_segment_bytes(), 0)
        with mock.patch.object(Path, 'read_bytes', return_value=b'Name:\tpython\nVmData:\t   80 kB\n'):
            self.assertEqual(jobs.data_segment_bytes(), 80 * 1024)

    def test_same_key_joins_the_running_job(self):
        runner = jobs.JobRunner(2)
        first = runner.submit('a', time.sleep, 0.3, 0, 0)
        self.assertIs(runner.submit('a', time.sleep, 0.3, 0, 0), first)
        self.assertTrue(first.wait(10))
        self.assertEqual(first.state, 'done')
        self.assertIsNone(first.error)
        self.assertGreater(first.seconds_running(), 0.2)
        runner.forget('a')
        self.assertIsNone(runner.get('a'))

    def test_jobs_wait_their_turn(self):
        runner = jobs.JobRunner(1)
        first = runner.submit('a', time.sleep, 0.5, 0, 0)
        while first.state != 'running':
            time.sleep(0.01)
        second = runner.submit('b', time.sleep, 0, 0, 0)
        third = runner.submit('c', time.sleep, 0, 0, 0)
        time.sleep(0.1)
        self.assertEqual(second.state, 'queued')
        self.assertEqual(runner.queue_position(third), 1)
        # A job that has not finished is kept
        runner.forget('b')
        self.assertIs(runner.get('b'), second)
        for job in (first, second, third):
            self.assertTrue(job.wait(10))

    def test_stop(self):
        runner = jobs.JobRunner(1)
        running = runner.submit('running', time.sleep, 60, 60, 0)
        while running.state != 'running':
            time.sleep(0.01)
        waiting = runner.submit('waiting', time.sleep, 0, 60, 0)
        began = time.monotonic()
        # The one that waits ends at once, and never runs
        runner.stop('waiting')
        self.assertTrue(waiting.wait(0))
        self.assertIsInstance(waiting.error, jobs.ComputationStopped)
        self.assertIsNone(waiting.started)
        # The one that runs ends soon, which frees its place. The same request then starts afresh
        runner.stop('running')
        self.assertTrue(running.wait(30))
        self.assertIsInstance(running.error, jobs.ComputationStopped)
        again = runner.submit('running', abs, -3, 60, 0)
        self.assertIsNot(again, running)
        self.assertTrue(again.wait(30))
        self.assertEqual(again.result, 3)
        self.assertLess(time.monotonic() - began, 30)
        # Nothing to stop
        runner.stop('running')
        runner.stop('no such job')
        self.assertIsNone(again.error)

    def test_stopped_jobs_are_kept_longer(self):
        """So that a page in a tab that was asleep learns of the stop, and does not start the computation again."""
        runner = jobs.JobRunner(1)
        runner.submit('running', time.sleep, 60, 60, 0)
        for key in ('stopped', 'done'):
            runner.submit(key, abs, -3, 60, 0)
        runner.stop('stopped')
        runner.stop('running')
        self.assertTrue(runner.get('done').wait(30))
        for seconds, kept in ((jobs.FINISHED_JOB_SECONDS + 1, True), (jobs.STOPPED_JOB_SECONDS + 1, False)):
            for job in filter(None, map(runner.get, ('stopped', 'done'))):
                job.finished = time.time() - seconds
            self.assertIsNone(runner.get('done'))
            self.assertEqual(runner.get('stopped') is not None, kept)

    def test_errors_and_on_done(self):
        runner = jobs.JobRunner(1)
        seen = []
        job = runner.submit('bad', int, 'not a number', 0, 0, on_done=seen.append)
        self.assertTrue(job.wait(10))
        self.assertIsInstance(job.error, ValueError)
        self.assertEqual(seen, [job])


class TestStore(unittest.TestCase):

    def setUp(self):
        folder = temporary_folder('store')
        self.addCleanup(folder.cleanup)
        self.path = Path(folder.name) / 'results.sqlite3'

    def put(self, store, key, label, classical='[[1, 0]]', html='<p>page</p>'):
        store.put(key, label, f"link={label}", html, {'label': label}, classical, f"{label} lch", 1.5)

    def test_folder_of_the_whole_run(self):
        """conftest.py makes a folder only without LEGENDRIAN_WEB_STORE, and only its maker removes it."""
        script = 'import os, conftest; print(os.environ["LEGENDRIAN_WEB_STORE"], os.listdir(os.environ["TEMP"]))'
        with temporary_folder('store') as temp:
            env = {**os.environ, 'TEMP': temp, 'TMP': temp, 'TMPDIR': temp}
            shared = Path(temp) / 'shared'
            shared.mkdir()
            for given in ({}, {'LEGENDRIAN_WEB_STORE': str(shared)}):
                with self.subTest(given=given):
                    env.pop('LEGENDRIAN_WEB_STORE', None)
                    done = subprocess.run([sys.executable, '-c', script], cwd=Path(__file__).parent, env=env | given,
                                          capture_output=True, text=True, check=True)
                    self.assertEqual('legendrian-web-test-' in done.stdout, not given)
                    self.assertEqual(os.listdir(temp), ['shared'])

    def test_put_get_search(self):
        store = ResultStore(self.path)
        self.assertTrue(store.enabled)
        self.put(store, 'k1', 'm3_1')
        self.put(store, 'k2', 'm4_1', classical='[[-3, 0]]')
        saved = store.get('k1')
        self.assertEqual((saved.label, saved.html, saved.data), ('m3_1', '<p>page</p>', {'label': 'm3_1'}))
        self.assertIsNone(store.get('missing'))
        self.assertEqual([r.label for r in store.search(['M3'])], ['m3_1'])
        self.assertEqual({r.label for r in store.search(['lch'])}, {'m3_1', 'm4_1'})
        self.assertEqual(store.search(['m3', 'rsft']), [])
        self.assertEqual([r.label for r in store.with_classical('[[-3, 0]]')], ['m4_1'])
        self.assertEqual(store.count(), 2)
        # Another store on the same file sees the same results
        self.assertEqual(ResultStore(self.path).count(), 2)

    def test_oldest_results_go_first(self):
        store = ResultStore(self.path, max_bytes=2500)
        page = 'x'.join(str(n) for n in range(600))  # about 1 KB after gzip
        self.put(store, 'old', 'a', html=page)
        time.sleep(0.01)
        self.put(store, 'new', 'b', html=page)
        time.sleep(0.01)
        store.get('old')  # used last, so kept
        self.put(store, 'newest', 'c', html=page)
        self.assertIsNotNone(store.get('old'))
        self.assertIsNone(store.get('new'))
        self.assertIsNotNone(store.get('newest'))

    def test_lists_leave_out_results_of_other_code(self):
        store = ResultStore(self.path)
        store.put('old', 'm3_1', 'link=m3_1', '<p>old</p>', {}, '[[1, 0]]', 'm3_1 lch', 1.0, code='before')
        store.put('new', 'm3_1', 'link=m3_1', '<p>new</p>', {}, '[[1, 0]]', 'm3_1 lch', 1.0, code='now')
        self.assertEqual([r.key for r in store.search(['m3_1'], code='now')], ['new'])
        self.assertEqual([r.key for r in store.with_classical('[[1, 0]]', code='now')], ['new'])
        self.assertEqual((store.count('now'), store.count()), (1, 2))
        self.assertEqual(len(store.search(['m3_1'])), 2)

    def test_store_made_before_the_code_column(self):
        with sqlite3.connect(self.path) as db:
            db.execute('CREATE TABLE results (key TEXT PRIMARY KEY, label TEXT NOT NULL, query TEXT NOT NULL, '
                       'html BLOB NOT NULL, data BLOB NOT NULL, classical TEXT NOT NULL, search_text TEXT NOT NULL, '
                       'seconds REAL NOT NULL, created REAL NOT NULL, last_used REAL NOT NULL, size INTEGER NOT NULL)')
        db.close()
        store = ResultStore(self.path)
        self.assertTrue(store.enabled)
        self.put(store, 'k1', 'm3_1')
        self.assertEqual(store.count(''), 1)

    def test_pairs_are_apart_from_results(self):
        store = ResultStore(self.path)
        store.put_pair('k1', {'answer': 'same', 'name': 'm3_1 lch'}, '<p>steps ∂</p>', 2.5)
        saved = store.get_pair('k1')
        self.assertEqual((saved.data, saved.page, saved.seconds),
                         ({'answer': 'same', 'name': 'm3_1 lch'}, '<p>steps ∂</p>', 2.5))
        self.assertIsNone(store.get_pair('missing'))
        self.assertIsNone(store.get('k1'))
        self.assertEqual((store.search([]), store.search(['m3_1']), store.count(), store.count('')), ([], [], 0, 0))
        self.put(store, 'k1', 'm4_1')
        self.assertEqual((store.get('k1').label, store.get_pair('k1').page), ('m4_1', '<p>steps ∂</p>'))
        disabled = ResultStore(None)
        disabled.put_pair('k1', {}, '', 1.0)
        self.assertIsNone(disabled.get_pair('k1'))

    def test_store_made_before_the_table_of_pairs(self):
        """A file with the one table of older versions opens, keeps its results and takes pairs."""
        with sqlite3.connect(self.path) as db:
            db.executescript("""
                CREATE TABLE results (
                    key TEXT PRIMARY KEY, label TEXT NOT NULL, query TEXT NOT NULL, html BLOB NOT NULL,
                    data BLOB NOT NULL, classical TEXT NOT NULL, search_text TEXT NOT NULL, seconds REAL NOT NULL,
                    created REAL NOT NULL, last_used REAL NOT NULL, size INTEGER NOT NULL,
                    code TEXT NOT NULL DEFAULT '');
                CREATE INDEX results_classical ON results (classical);
                CREATE INDEX results_last_used ON results (last_used);""")
            row = ('k1', 'm3_1', 'link=m3_1', gzip.compress(b'<p>old</p>'), gzip.compress(b'{"n": 1}'), '[[1, 0]]',
                   'm3_1 lch', 1.0, 1.0, 1.0, 60, 'now')
            db.execute(f"INSERT INTO results VALUES ({', '.join('?' * len(row))})", row)
        db.close()
        store = ResultStore(self.path)
        self.assertTrue(store.enabled)
        self.assertEqual((store.get('k1').html, store.get('k1').data), ('<p>old</p>', {'n': 1}))
        self.assertEqual([r.label for r in store.search(['m3_1'], code='now')], ['m3_1'])
        store.put_pair('p1', {'answer': 'undecided'}, '', 1.0)
        self.assertEqual(ResultStore(self.path).get_pair('p1').data, {'answer': 'undecided'})
        self.assertEqual(store.count(), 1)

    def test_size_limit_counts_both_tables(self):
        """The least recently used entry goes first, whichever table it is in."""
        text = 'x'.join(str(n) for n in range(600))    # about 1 KB after gzip, so the limit leaves two entries

        def add(store, kind, key):
            if kind == 'result':
                self.put(store, key, 'm3_1', html=text)
            else:
                store.put_pair(key, {}, text, 1.0)
            time.sleep(0.01)

        def there(store, kind, key):
            return (store.get(key) if kind == 'result' else store.get_pair(key)) is not None

        for number, (first, second) in enumerate([('result', 'pair'), ('pair', 'result'), ('pair', 'pair')]):
            for newest in ('result', 'pair'):
                for read_first in (False, True):
                    with self.subTest(first=first, second=second, newest=newest, read_first=read_first):
                        path = self.path.with_name(f'{number}{newest}{read_first}.sqlite3')
                        store = ResultStore(path, max_bytes=2700)
                        add(store, first, 'a')
                        add(store, second, 'b')
                        self.assertTrue(there(store, second, 'b'))
                        if read_first:
                            time.sleep(0.01)
                            self.assertTrue(there(store, first, 'a'))    # used last, so kept
                            time.sleep(0.01)
                        add(store, newest, 'c')
                        self.assertEqual([there(store, first, 'a'), there(store, second, 'b'),
                                          there(store, newest, 'c')], [read_first, not read_first, True])

    def test_fingerprint(self):
        """It changes with the code, the templates of the web app and the files that the pages in data/ are made of."""
        folder = temporary_folder('code')
        self.addCleanup(folder.cleanup)
        root = Path(folder.name)
        files = ('grid_moves.py', 'web/app.py', 'web/static/compare.html', *PAGE_FILES)
        self.assertEqual(set(PAGE_FILES), {'data/move_steps.html', 'data/plat_drawing.js', 'data/rulings.html',
                                           'data/linearized.html'})
        for name in files:
            self.assertTrue((Path(ll.__file__).parent / name).is_file(), name)
            (root / name).parent.mkdir(parents=True, exist_ok=True)
            (root / name).write_text('before', encoding='utf-8')
        seen = {code_fingerprint(root)}
        self.assertEqual(seen, {code_fingerprint(root)})
        for name in files:
            (root / name).write_text('after', encoding='utf-8')
            seen.add(code_fingerprint(root))
        self.assertEqual(len(seen), len(files) + 1)
        self.assertEqual(code_fingerprint(), code_fingerprint(Path(ll.__file__).resolve().parent))

    def test_file_that_cannot_be_written(self):
        """A store that becomes full or read-only while the server runs still gives what it holds."""
        store = ResultStore(self.path)
        self.put(store, 'k1', 'm3_1')
        connect = sqlite3.connect
        for pragma in ('query_only = ON', 'max_page_count = 1'):
            def limited(*args, pragma=pragma, **kwargs):
                db = connect(*args, **kwargs)
                db.execute(f'PRAGMA {pragma}')
                return db
            with self.subTest(pragma=pragma), mock.patch.object(sqlite3, 'connect', limited):
                self.assertEqual(store.get('k1').label, 'm3_1')
                self.assertEqual([r.label for r in store.search([])], ['m3_1'])
                self.put(store, 'k2', 'm4_1', html=''.join(map(chr, range(500, 20000))))
                self.assertIsNone(store.get('k2'))
        self.put(store, 'k2', 'm4_1')
        self.assertEqual(store.count(), 2)

    def test_file_that_cannot_be_read(self):
        store = ResultStore(self.path)
        self.put(store, 'k1', 'm3_1')
        self.path.write_bytes(b'no database' * 1000)
        self.assertIsNone(store.get('k1'))
        self.put(store, 'k2', 'm4_1')
        self.assertEqual((store.search([]), store.with_classical('[[1, 0]]'), store.count()), ([], [], 0))
        with app_config(STORE=store):
            response = APP.test_client().get('/?link=m3_1&auto_dgas=lch')
        self.assertEqual(response.status_code, 200)

    def test_disabled_store(self):
        # No system can make a folder inside a file
        file = self.path.with_name('file')
        file.write_text('not a folder', encoding='utf-8')
        for store in (ResultStore(None), ResultStore(file / 'no' / 'such' / 'folder' / 'results.sqlite3')):
            self.assertFalse(store.enabled)
            self.put(store, 'k', 'm3_1')
            self.assertIsNone(store.get('k'))
            self.assertEqual((store.search([]), store.with_classical('[]'), store.count()), ([], [], 0))


class TestArguments(unittest.TestCase):

    def test_canonical_args(self):
        pairs = [('rulings', 'true'), ('auto_dgas', 'rsft'), ('junk', '1'), ('link', 'm3_1'), ('auto_dgas', 'lch'),
                 ('n_copy', '')]
        self.assertEqual(canonical_args(pairs), [('link', 'm3_1'), ('auto_dgas', 'lch,rsft'), ('rulings', 'true')])

    def test_request_key_and_label(self):
        req = request_of('link=m3_1&auto_dgas=lch&coeff_mod=3&rulings=true')
        self.assertEqual(request_label(req), 'm3_1 · LCH mod 3 · rulings')
        self.assertEqual(request_key(req, 'code'), request_key(request_of('rulings=true&coeff_mod=3&auto_dgas=lch&'
                                                                          'link=m3_1'), 'code'))
        self.assertNotEqual(request_key(req, 'code'), request_key(req, 'other code'))
        self.assertNotEqual(request_key(req, 'code'), request_key(request_of('link=m3_1&auto_dgas=lch'), 'code'))

    def test_labels_name_the_options(self):
        """Two saved results that differ in one option have different labels, and defaults are not named."""
        trefoil = 'link=m3_1&auto_dgas=lch,rsft'
        surgery = 'link=m3_1&surgery_ch=true&sh=true'
        torus = 'n_strands=4&num_strands_per_handle=2,2&crossings=1&sh=true&sh_handle_model=laurent'
        for query, option in (
                (trefoil, 'aug_fill_na=0'), (trefoil, 'aug_fill_na=1'), (trefoil, 'lin_only'), (trefoil, 'spec_poly'),
                (trefoil, 'rsft_partition=0'), (trefoil, 'rsft_h1_coefficients'),
                (trefoil + '&rulings=true', 'ruling_rho=0,1,2'), (surgery, 'simplify'),
                (surgery, 'surgery_max_weight=5'), (surgery, 'sh_max_weight=5'), (surgery, 'surgery_degrees=0,1'),
                (surgery, 'sh_degrees=0,1'), (torus, 'sh_loop_class=1,0'), (torus, 'sh_conjugacy_class=u0')):
            with self.subTest(option):
                plain = request_label(request_of(query))
                changed = request_of(f'{query}&{option}' + ('' if '=' in option else '=true'))
                self.assertEqual(request_label(changed), f'{plain} · {option}')
        self.assertEqual(request_label(request_of(surgery + '&surgery_max_weight=8&sh_degrees=0-4')),
                         'm3_1 · surgery CH · SH')

    def test_reversed_components_are_named(self):
        for flips, note in (('false,true', 'knot 1 reversed'), ('true,true', 'knots 0, 1 reversed'),
                            ('false,false', '')):
            query = f'link=L2a1_1&auto_dgas=lch&orientation_flips={flips}'
            req = request_of(query)
            self.assertEqual(request_label(req), ' · '.join(filter(None, ('L2a1_1', note, 'LCH'))))
            # The exports keep the label they had
            self.assertEqual(request_label(req, export=True), 'L2a1_1 · LCH')
            with app_config():
                html = APP.test_client().get('/?' + query).get_data(as_text=True)
            summary = html[html.index('<section class="summary"'):html.index('<dl class="facts">')]
            self.assertEqual(f'2 components. {note.capitalize()}.' in summary, bool(note))
            self.assertEqual('reversed' in summary, bool(note))

    def test_plat_without_crossings_has_a_whole_title(self):
        for query, title, exported in (
            ('n_strands=12', 'plat 12, no crossings', 'plat 12: '),
            ('n_strands=4&num_strands_per_handle=2', 'plat 4, no crossings, handles 2', 'plat 4:  handles 2'),
            ('n_strands=4&crossings=1', 'plat 4: 1', 'plat 4: 1'),
        ):
            with self.subTest(query=query), app_config():
                html = APP.test_client().get(f'/?{query}&lazy_disks=true').get_data(as_text=True)
                self.assertIn(f'<h1 class="wrap">{title}</h1>', html)
                self.assertIn(f'<title>Legendrian links: {title} · drawing only</title>', html)
                # The exports keep the label they had
                response = APP.test_client().get(f'/export.json?{query}&lazy_disks=true')
                self.assertEqual(json.loads(response.data)['label'], f'{exported} · drawing only')
                found = json.loads(APP.test_client().get('/api/search', query_string={'q': title}).data)
                self.assertEqual([item['label'] for item in found['saved']], [f'{title} · drawing only'])

    def test_compare_box(self):
        self.assertEqual(side_args('m3_1').to_dict(), {'link': 'm3_1'})
        self.assertEqual(side_args('m3_1&mirror=true').to_dict(), {'link': 'm3_1', 'mirror': 'true'})
        self.assertEqual(side_args('http://host/?link=4_1&auto_dgas=lch').to_dict(),
                         {'link': '4_1', 'auto_dgas': 'lch'})

    def test_tex_names(self):
        self.assertEqual(tex_symbol_name('{5}'), 'a_{5}')
        self.assertEqual(tex_symbol_name('{2,4}'), 'a_{2,4}')
        self.assertEqual(tex_symbol_name('C1_3_2_1'), 'c^{1}_{3,2;1}')
        self.assertEqual(tex_symbol_name('t_0'), 't_{0}')

    def test_formulas(self):
        for text, shown in (
                ('2 + z^2 + q**-1', '2 + z<sup>2</sup> + q<sup>-1</sup>'),
                ('<b>x</b>^2', '&lt;b&gt;x&lt;/b&gt;<sup>2</sup>'),
                ('1 + {1}/t_0 + t_12', '1 + {1}/t<sub>0</sub> + t<sub>12</sub>'),
                ('part_0', 'part_0'),
                # Products without *, with the factors in the order they came
                ('2*q + 2', '2q + 2'),
                ('2*p*q*r + 2*p*q', '2pqr + 2pq'),
                ('{3}*{2}*{1} + 2*{1,4}*{3}', '{3}{2}{1} + 2{1,4}{3}'),
                ('-t_0*T_1*{2}**2*{1}/t_1',
                 '-t<sub>0</sub>T<sub>1</sub>{2}<sup>2</sup>{1}/t<sub>1</sub>'),
                ('C0_0_1_10*C1_1_0_0*{1}', 'C0_0_1_10\N{THIN SPACE}C1_1_0_0\N{THIN SPACE}{1}'),
                ('q*2*3', 'q*2*3')):
            self.assertEqual(str(show_formula(text)), shown)

    def test_subscripts(self):
        self.assertEqual(str(show_subscripts('h_k and dim CH_k(X), <b>')),
                         'h<sub>k</sub> and dim CH<sub>k</sub>(X), &lt;b&gt;')
        with app_config():
            html = APP.test_client().get('/?link=m3_1&surgery_ch=true').get_data(as_text=True)
        shown = html[html.index('<main'):html.index('</main>')]
        # The Python code keeps the name it prints
        shown = re.sub(r'<pre.*?</pre>', '', shown, flags=re.DOTALL)
        self.assertNotRegex(shown, r'(CH|h|c)_k')
        for text in ('dim CH<sub>k</sub>(X)', '<th>h<sub>k</sub></th>', '<th>c<sub>k</sub></th>',
                     '<p class="aside">h<sub>k</sub> differs from its value'):
            self.assertIn(text, shown)

    def test_links_in_notes(self):
        self.assertEqual(str(show_links('CH from https://arxiv.org/pdf/1012.5038.pdf')),
                         'CH from <a href="https://arxiv.org/pdf/1012.5038.pdf">arXiv:1012.5038</a>')
        self.assertEqual(str(show_links('See https://arxiv.org/abs/1307.7998. <b>')),
                         'See <a href="https://arxiv.org/abs/1307.7998">arXiv:1307.7998</a>. &lt;b&gt;')
        self.assertEqual(str(show_links('https://a.org/x')), '<a href="https://a.org/x">https://a.org/x</a>')


class TestGeneratorOrder(unittest.TestCase):

    def test_numbers_compare_as_numbers(self):
        ordered = ['{1}', '{2}', '{2,4}', '{2,10}', '{10}', '{10,2}', 'C0_0_1_0', 'C0_0_10_0', 'C1_0_0_0', 'C1_2_10_0',
                   'C1_10_2_0', 'C2_0_0_0', 'C10_0_0_0', 'C0_2_3_1', 'C1_2_2_1', 'C2_2_2_1', 'C0_30_31_10']
        self.assertEqual(sorted(sorted(ordered), key=generator_order), ordered)

    def test_tables_and_exports_use_it(self):
        with app_config():
            data = json.loads(APP.test_client().get('/export.json?link=m10_132_nv&auto_dgas=lch').data)
            self.assertEqual([g['name'] for g in data['dgas'][0]['generators']],
                             [f'{{{n}}}' for n in range(1, 26)])
            html = APP.test_client().get('/?link=K9_46&auto_dgas=lch&lin_only=true').get_data(
                as_text=True)
        augs = html[html.index('<table class="augs numbers">'):]
        columns = [int(n) for n in re.findall(r'<th>\{(\d+)\}</th>', augs[:augs.index('</tr>')])]
        self.assertEqual(columns, sorted(columns))
        self.assertGreater(columns[-1], 9)


class TestDisks(unittest.TestCase):

    def test_disk_terms_add_up_to_the_differentials(self):
        for name in ('m3_1', '4_1'):
            info = LINK_NAMES[name]
            pd = ll.PlatDiagram(n_strands=info['n_strands'], front_crossings=info['front_crossings'], lazy_lch=True,
                                lazy_rsft=True)
            pd.set_lch(lazy_augs=True, lazy_bilin=True, coeff_mod=0)
            context = get_disks_context(pd)
            self.assertTrue(context['drawn'])
            self.assertEqual(len(context['paths']), context['n_disks'])
            symbols = {str(s): s for d in pd.lch_dga.differentials.values()
                       for s in sympy.sympify(d.expression).free_symbols}
            for generator, differential in pd.lch_dga.differentials.items():
                disks = context['by_generator'].get(str(generator), [])
                for disk in disks:
                    self.assertTrue(context['paths'][disk['id']].startswith('M'))
                total = sum((parse_term(disk['term'], symbols) for disk in disks), sympy.Integer(0))
                self.assertEqual(sympy.expand(total - differential.expression), 0, (name, generator))


def parse_term(text: str, symbols: dict) -> sympy.Expr:
    """A disk's term, with the generator names (such as {3}, which sympy cannot read) put back as the DGA's
    symbols, which do not commute."""
    names = {}
    for n, name in enumerate(sorted(symbols, key=len, reverse=True)):
        text = text.replace(name, f"X{n}_")
        names[f"X{n}_"] = symbols[name]
    stand_ins = {key: sympy.Symbol(key, commutative=symbol.is_commutative) for key, symbol in names.items()}
    return sympy.sympify(text, locals=stand_ins).subs({stand_ins[key]: names[key] for key in names})


class TestPages(unittest.TestCase):

    def setUp(self):
        self.client = APP.test_client()

    def get(self, url):
        response = self.client.get(url)
        return response.status_code, response.get_data(as_text=True)

    def test_still_computing_then_saved(self):
        with app_config(COMPUTE_WAIT=0):
            status, html = self.get('/?link=m3_1&auto_dgas=lch')
            self.assertEqual(status, 202)
            self.assertIn('http-equiv="refresh"', html)
            self.assertIn('m3_1 · LCH', html)
            APP.config['COMPUTE_WAIT'] = 600
            status, html = self.get('/?link=m3_1&auto_dgas=lch')
            self.assertEqual(status, 200)
            self.assertIn('LCH generators', html)
            # The next page comes from the saved results, whatever order its arguments are in
            status, html = self.get('/?auto_dgas=lch&link=m3_1')
            self.assertEqual(status, 200)
            self.assertIn('Saved result: computed', html)

    def test_stop_a_computation(self):
        slow = 'link=polyfillable&n_copy=2&auto_dgas=lch%2Crsft'     # takes minutes
        with app_config(COMPUTE_WAIT=0):
            def progress():
                return json.loads(self.client.get('/api/progress?' + slow).data)
            self.assertEqual(progress(), {'computing': False, 'stopped': False})   # asking starts nothing
            status, html = self.get('/?' + slow)
            self.assertEqual(status, 202)
            self.assertIn(f'action="/stop?{slow.replace("&", "&amp;")}"', html)
            self.assertIn('>Stop</button>', html)
            # Without JavaScript the page still reloads itself
            self.assertRegex(html, r'<noscript><meta http-equiv="refresh"')
            self.assertTrue(progress()['computing'])
            self.assertIn('polyfillable · 2-copy · LCH · RSFT', progress()['message'])
            self.assertEqual(self.client.get('/stop?' + slow).status_code, 405)    # a link must not stop it
            self.assertTrue(progress()['computing'])
            response = self.client.post('/stop?' + slow)
            self.assertEqual((response.status_code, response.location), (303, f'/form?{slow}&stopped=true'))
            self.assertEqual(progress(), {'computing': False, 'stopped': True})
            status, html = self.get(response.location)
            self.assertEqual(status, 200)
            self.assertIn('Stopped. Choose another link or fewer invariants.', html)
            self.assertNotIn('is not one the page reads', html)
            self.assertRegex(html, r'name="link"[^>]* value="polyfillable"')
        # With no time limit the computation runs in the server, where nothing can stop it
        with app_config(COMPUTE_TIMEOUT=0):
            self.assertFalse(computing_state(jobs.Job('a'), 'm3_1')['can_stop'])

    def test_compare_and_similar_wait_as_the_main_page_does(self):
        slow = 'link=polyfillable&n_copy=2&auto_dgas=lch%2Crsft'     # takes minutes
        progress = f'data-progress="/api/progress?{slow.replace("&", "&amp;")}"'
        compare = '/compare?' + urlencode({'a': unquote(slow), 'b': 'm3_1&auto_dgas=lch'})
        with app_config(COMPUTE_WAIT=1):
            for url in ('/similar?' + slow, compare):
                with self.subTest(url=url):
                    status, html = self.get(url)
                    self.assertEqual(status, 202)
                    self.assertEqual(html.count(progress), 1)     # the page asks only about the side that still runs
                    self.assertIn('Still computing polyfillable · 2-copy · LCH · RSFT:', html)
                    # Only without JavaScript does the page reload itself, over what someone types
                    self.assertEqual(html.count('http-equiv="refresh"'), 1)
                    self.assertIn('<noscript><meta http-equiv="refresh"', html)
            # Stopped in another tab while the page loads: it says so, and the script does not load it again
            APP.config['COMPUTE_WAIT'] = 60
            timer = threading.Timer(0.5, self.client.post, args=['/stop?' + slow])
            timer.start()
            status, html = self.get(compare)
            timer.join()
        self.assertEqual(status, 503)
        self.assertIn('data-stopped><p>Stopped. Choose another link or fewer invariants.', html)
        self.assertNotIn('data-progress', html)

    def test_out_of_memory_page(self):
        # A small computation fits in the memory the process already has. This one needs about 35 MB more
        with app_config(COMPUTE_MEMORY_MB=1, COMPUTE_WAIT=60):
            status, html = self.get('/?link=m10_132_nv&n_copy=2&lch_signs=true')
        self.assertEqual(status, 503)
        self.assertIn('1 MB of memory', html)

    def test_search(self):
        with app_config():
            self.get('/?link=m3_1&auto_dgas=lch')
            found = json.loads(self.client.get('/api/search?q=m3').data)
            self.assertEqual([item['label'] for item in found['saved']], ['m3_1 · LCH'])
            self.assertEqual(found['saved'][0]['url'], '/?link=m3_1&auto_dgas=lch')
            self.assertIn('m3_1', [item['name'] for item in found['links']])
            found = json.loads(self.client.get('/api/search?q=trefoil').data)
            self.assertIn('m3_1', [item['name'] for item in found['links']])
            self.assertEqual(json.loads(self.client.get('/api/search?q=no_such_link_at_all').data),
                             {'saved': [], 'links': [], 'about': ''})

    def test_search_by_polynomial(self):
        with app_config():
            self.get('/?link=m3_1&auto_dgas=lch')
            self.get('/?link=m5_2_1&auto_dgas=lch')

            def saved(q: str) -> list[str]:
                found = json.loads(self.client.get('/api/search', query_string={'q': q}).data)
                return sorted(item['label'] for item in found['saved'])

            # A whole polynomial, in any order of terms and with any spacing
            self.assertEqual(saved('q + 2'), ['m3_1 · LCH'])
            self.assertEqual(saved('2+q'), ['m3_1 · LCH'])
            self.assertEqual(saved('q^-2 + q^2 + q'), ['m5_2_1 · LCH'])
            self.assertEqual(saved('q**2 + q + q**(-2)'), ['m5_2_1 · LCH'])
            self.assertEqual(saved('q + 3'), [])
            # A single letter or a name is still a word search
            self.assertEqual(saved('q'), ['m3_1 · LCH', 'm5_2_1 · LCH'])
            self.assertEqual(saved('tb 1'), ['m3_1 · LCH', 'm5_2_1 · LCH'])

    def test_polynomial_keys(self):
        self.assertEqual(polynomial_key('q + 2'), polynomial_key(' 2 +q'))
        self.assertNotEqual(polynomial_key('q + 2'), polynomial_key('2*q + 1/q'))
        self.assertEqual(polynomial_key('1 - q'), polynomial_key('-q + 1'))
        self.assertEqual(polynomial_key('q**(-1) + t'), polynomial_key('t + q^-1'))
        self.assertEqual(polynomial_key('2q + 2'), polynomial_key('2*q + 2'))     # as the page writes it
        for text in ('q + 2', 'z^2', 'q**-1 + 1', '1 - q'):
            self.assertTrue(looks_like_polynomial(text), text)
        for text in ('q', '2', 'm3_1', 'tb -1', 'trefoil', '5 augmentations', ''):
            self.assertFalse(looks_like_polynomial(text), text)

    def test_exports(self):
        with app_config():
            data = json.loads(self.client.get('/export.json?link=m3_1&auto_dgas=lch&rulings=true').data)
            self.assertEqual(data['label'], 'm3_1 · LCH · rulings')
            self.assertEqual(data['dgas'][0]['lin_polys'], ['q + 2'])
            rows = list(csv.reader(io.StringIO(self.client.get('/export.csv?link=m3_1&auto_dgas=lch').get_data(
                as_text=True))))
            self.assertEqual(rows[0], ['section', 'name', 'degree', 'value'])
            self.assertGreater(len(rows), 5)
            tex = self.client.get('/export.tex?link=m3_1&auto_dgas=lch').get_data(as_text=True)
            self.assertIn(r'\begin{align*}', tex)
            self.assertIn(r'\partial a_{4}', tex)
            # The credit is a comment, so it does not print
            self.assertRegex(tex, r"^% .*Kevin Tuttle's .*Russell Avdek's code\n% https://\S+\n% ")
            response = self.client.get('/export.json?n_strands=4&crossings=9')
            self.assertEqual(response.status_code, 400)

    def test_csv_keeps_the_warnings(self):
        """What the page says about how far to trust a number is in the CSV file too."""
        def rows(query):
            with app_config():
                text = self.client.get('/export.csv?' + query).get_data(as_text=True)
            return list(csv.reader(io.StringIO(text)))

        found = rows('link=m3_1&surgery_ch=true&surgery_max_weight=4&surgery_degrees=0-1&sh=true&sh_max_weight=4')
        self.assertIn(['surgery CH', 'dim CH_k', '0', '37 (stable: no)'], found)
        self.assertIn(['surgery CH', 'dim CH_k', '1', '0 (stable: yes)'], found)
        self.assertIn(['surgery CH', 'action weight at most', '', '4'], found)
        for section in ('surgery CH', 'SH'):
            self.assertTrue(any(row[:2] == [section, 'warning'] and 'truncation-limited' in row[3] for row in found))
        # The reason why something was not computed: the surgery code needs rot = 0
        found = rows('n_strands=2&crossings=0&surgery_ch=true&sh=true')
        for section in ('surgery CH', 'SH'):
            self.assertTrue(any(row[:2] == [section, 'not computed'] and 'rot' in row[3] for row in found))
        # The ranks for one loop class only
        torus = '3,4,2,3,1,2,0,1,1,3,2,4,3,5,4,6,5,1,3,4,1,0,2,1,3,2,4,3,0,2,1'
        found = rows(f'n_strands=8&num_strands_per_handle=2,2&crossings={torus}&sh=true&sh_max_weight=3'
                     '&sh_degrees=0&sh_handle_model=laurent&sh_loop_class=1,0')
        self.assertIn(['SH', 'loop_class', '', '[1, 0]'], found)

    def test_csv_says_when_d_squared_is_not_zero(self):
        data = {'diagram': {'components': []}, 'chords': [],
                'alexander_polynomial': {'polynomial': None, 'reason': 'computed only for knots'}, 'dgas': [{
            'name': 'RSFT', 'coeff_mod': 2, 'generators': [], 'n_augs': 2, 'n_augs_in_all': None, 'max_degree': None,
            'lin_polys': ['q'], 'bilin_polys': [], 'd_squared_failures': 3}]}
        self.assertIn('RSFT warning,d^2 != 0,,"for 3 pairs of augmentations, whose polynomials', to_csv(data))
        data['dgas'][0]['d_squared_failures'] = 0
        self.assertNotIn('warning', to_csv(data))

    def test_python_code_runs(self):
        for query, expected in (('link=m3_1&auto_dgas=lch&rulings=true', 'linearized: [q + 2]'),
                                ('link=m3_1&lch_signs=true', '{4} -> 1 + {1}/t_0'),
                                # With the stability of each rank and the warnings
                                ('link=m3_1&surgery_ch=true&surgery_max_weight=4&surgery_degrees=0-1',
                                 'those values and the bounds that use them are truncation-limited.'),
                                ('link=unknot&auto_dgas=rsft&rsft_algebra=tensor', 'pairs of augmentations with d^2')):
            code = python_code(request_of(query))
            done = subprocess.run([sys.executable, '-c', code], capture_output=True, text=True, timeout=300,
                                  env={'PYTHONPATH': str(Path(__file__).parents[1] / 'src')})
            self.assertEqual(done.returncode, 0, done.stderr)
            self.assertIn(expected, done.stdout)
        with app_config():
            _, html = self.get('/?link=m3_1&auto_dgas=lch')
        self.assertIn('pd = ll.PlatDiagram(n_strands=4, front_crossings=[1, 1, 1]', html)

    def test_compare(self):
        with app_config():
            status, html = self.get('/compare?a=m3_1%26auto_dgas%3Dlch%26rulings%3Dtrue'
                                    '&b=4_1%26auto_dgas%3Dlch%26rulings%3Dtrue')
            self.assertEqual(status, 200)
            self.assertIn('m3_1 · LCH · rulings', html)
            self.assertIn('4_1 · LCH · rulings', html)
            self.assertGreaterEqual(html.count('class="differ"'), 3)
            # The trefoil with its front reversed agrees on all of them
            status, html = self.get('/compare?a=m3_1%26auto_dgas%3Dlch&b=m3_1%26reverse_front%3Dtrue%26auto_dgas%3Dlch')
            self.assertEqual(status, 200)
            self.assertNotIn('class="differ"', html)
            status, html = self.get('/compare?a=m3_1&b=no_such_link')
            self.assertEqual(status, 400)
            self.assertIn('Unknown link', html)

    def test_compare_with_the_options_of_the_other_side(self):
        a = 'm3_1&auto_dgas=lch&coeff_mod=3&surgery_ch=true&surgery_max_weight=4'
        with app_config():
            for sides in ({'a': a, 'b': 'm5_2_1'}, {'a': 'm5_2_1', 'b': a}):
                _, html = self.get('/compare?' + urlencode(sides))
                self.assertIn('m5_2_1 · LCH mod 3 · surgery CH · surgery_max_weight=4</a>', html)
                self.assertEqual(html.count('Computed with the options of the other side'), 1)
                self.assertNotIn('not computed', html)
            # What the side says itself stays, and what belongs to one link is not taken over
            _, html = self.get('/compare?' + urlencode({'a': a, 'b': 'm5_2_1&coeff_mod=2'}))
            self.assertIn('m5_2_1 · LCH · surgery CH · surgery_max_weight=4</a>', html)
            _, html = self.get('/compare?' + urlencode({
                'a': 'polyfillable&auto_dgas=rsft&rsft_partition=0,1&orientation_flips=true,false', 'b': 'm3_1'}))
            self.assertIn('m3_1 · RSFT</a>', html)
            # A drawing, or a link that is not there, has no options to take
            for other in ('4_1&lazy_disks=true', 'no_such_link&auto_dgas=rsft'):
                _, html = self.get('/compare?' + urlencode({'a': 'm3_1', 'b': other}))
                self.assertIn('m3_1 · LCH · rulings</a>', html)
                self.assertIn('compares LCH and rulings', html)

    def test_compare_offers_more_invariants(self):
        def offered(url):
            _, html = self.get(url)
            verdict = html[html.index('They agree on every invariant'):html.index('<table class="compare">')]
            return {name: unescape(url) for url, name in re.findall(r'<a href="(/compare.*?)">(.*?)</a>', verdict)}
        with app_config():
            more = offered('/compare?' + urlencode({'a': 'm3_1&auto_dgas=lch', 'b': 'm3_1&reverse_front=true'}))
            self.assertEqual(list(more), ['ruling polynomials', 'RSFT', 'LCH mod 3'])
            _, html = self.get(more['RSFT'])
            self.assertIn('m3_1 · LCH · RSFT</a>', html)
            self.assertIn('m3_1 · front reversed · LCH · RSFT</a>', html)
            self.assertEqual(list(offered(offered(more['RSFT'])['LCH mod 3'])), ['ruling polynomials'])
            # RSFT is not defined with 1-handles
            handles = 'n_strands=4&crossings=1,1,1&num_strands_per_handle=2&auto_dgas=lch&rulings=true'
            self.assertEqual(list(offered('/compare?' + urlencode({'a': handles, 'b': handles}))), ['LCH mod 3'])

    def test_compare_offers_more_than_a_side_says(self):
        """What it offers replaces a value that a side gives itself, and a DGA joins the ones that it gives."""
        side = 'm3_1&auto_dgas=lch&coeff_mod=2&rulings=false'
        with app_config():
            _, html = self.get('/compare?' + urlencode({'a': side, 'b': f'{side}&reverse_front=true'}))
            links = {name: unescape(url) for url, name in re.findall(r'<a href="(/compare.*?)">(.*?)</a>', html)}
            for name, shown in (('ruling polynomials', 'LCH · rulings'), ('RSFT', 'LCH · RSFT'),
                                ('LCH mod 3', 'LCH mod 3')):
                with self.subTest(name=name):
                    _, html = self.get(links[name])
                    self.assertIn(f'>m3_1 · {shown}</a>', html)
                    self.assertIn(f'>m3_1 · front reversed · {shown}</a>', html)

    def test_repeated_argument(self):
        """The links of a page are about the link that it shows, the first value of a repeated argument."""
        for query, standard in (
                ('link=m3_1&link=4_1', 'link=m3_1'),
                ('link=m3_1&coeff_mod=3&coeff_mod=2', 'link=m3_1&coeff_mod=3'),
                # An empty first value counts as none, as on the page
                ('link=&link=4_1&auto_dgas=lch', 'auto_dgas=lch'),
                ('link=m3_1&auto_dgas=rsft&auto_dgas=lch', 'link=m3_1&auto_dgas=lch%2Crsft')):
            with self.subTest(query=query):
                self.assertEqual(sorted(query_of(side_args(query)).split('&')), sorted(standard.split('&')))
        with app_config():
            _, html = self.get('/?link=m3_1&link=4_1&auto_dgas=lch')
            self.assertIn('m3_1 · LCH', html)
            links = [unescape(url) for url in re.findall(r'(?:href|data-copy-address)="(/[^"]*)"', html)]
            for page in ('/export.json?', '/export.csv?', '/export.tex?', '/compare?', '/similar?', '/editor?', '/?'):
                with self.subTest(page=page):
                    urls = [unquote(url) for url in links if url.startswith(page)]
                    self.assertTrue(any('link=m3_1' in url for url in urls), urls)
                    self.assertFalse(any('4_1' in url for url in urls), urls)

    def test_compare_leaves_space_under_the_column_numbers(self):
        # They end at the bottom edge of the drawing itself
        svg = self.client.get('/draw.svg?link=m3_1').get_data(as_text=True)
        self.assertRegex(svg, r'<text x="85" y="210"')
        self.assertIn('height="210"', svg)
        with self.client.get('/static/app.css') as response:
            rule = re.search(r'^\.sides img \{(.*?)\}', response.get_data(as_text=True), re.MULTILINE)[1]
        self.assertRegex(rule, r'padding-bottom: 0\.[1-9]')

    def test_compare_wraps_tb_and_rot(self):
        """That row is the only one of plain numbers, one pair for each component. The polynomials stay on one line."""
        html = self.compared('link=L9n4_1&auto_dgas=lch', 'reverse_front=true')
        table = html[html.index('<table class="compare">'):]
        self.assertEqual(re.findall(r'<td class="formula wraps">(.*?)</td>', table),
                         2 * ['tb -10, |rot| 1; tb -1, |rot| 0'])
        with self.client.get('/static/app.css') as response:
            css = response.get_data(as_text=True)
        self.assertIn('table.compare td.formula:not(.wraps) { white-space: nowrap; }', css)

    def test_compare_offers_the_links_of_a_name(self):
        with app_config():
            status, html = self.get('/compare?' + urlencode({'a': 'm3_1', 'b': 'whitehead&auto_dgas=lch'}))
            self.assertEqual(status, 400)
            error = html[html.index('<div class="error"'):html.index('</main>')]
            self.assertIn("3 links here are called 'whitehead'. Choose one:", unescape(error))
            self.assertIn('3_1 is the left-handed trefoil', error)
            links = {name: unescape(url) for url, name in re.findall(r'<a href="(.*?)">(.*?)</a>', error)}
            self.assertEqual(links, {name: '/compare?' + urlencode({
                'a': 'm3_1', 'b': urlencode({'link': name, 'auto_dgas': 'lch'})})
                for name in ('L5a1_1', 'L5a1_2', 'm(L5a1)_1')})
            status, html = self.get(links['L5a1_2'])
        self.assertEqual(status, 200)
        self.assertIn('L5a1_2 · LCH</a>', html)

    def test_compare_degrees_after_surgery(self):
        self.assertEqual(str(show_subscripts('dim CH_0, rank SH^2 and rank SH^-1')),
                         'dim CH<sub>0</sub>, rank SH<sup>2</sup> and rank SH<sup>-1</sup>')
        options = '&surgery_ch=true&surgery_max_weight=4&sh=true&sh_max_weight=4'
        html = self.compared('link=m3_1' + options, 'reverse_front=true')
        for text in ('dim CH<sub>0</sub> after surgery', 'rank SH<sup>-2</sup> (weight'):
            self.assertIn(text, html)
        self.assertNotRegex(html, r'CH_\d|SH\^')

    def test_compare_gives_the_reason_without_a_table(self):
        """A table after surgery needs rot = 0."""
        options = '&surgery_ch=true&surgery_max_weight=4&sh=true&sh_max_weight=4'
        html = self.compared('n_strands=4&crossings=1,1,0,0,2,1' + options, 'reverse_front=true')
        for theory in ('contact', 'symplectic'):
            self.assertRegex(html, rf'<td>{theory} homology after surgery</td><td>not computed: [^<]*rot')

    def test_compare_links_in_different_manifolds(self):
        with app_config():
            for a, b, handles in (('m3_1', 'n_strands=2&num_strands_per_handle=2&crossings=0', 1),
                                  ('n_strands=4&num_strands_per_handle=2&crossings=1,1',
                                   'n_strands=4&num_strands_per_handle=2,2&crossings=1,1', 2)):
                status, html = self.get('/compare?' + urlencode({'a': a, 'b': b}))
                self.assertEqual(status, 200)
                self.assertIn('not Legendrian isotopic:</b> they differ in 1-handles of the 3-manifold', html)
                self.assertIn(f'<td class="formula">{handles}</td>', html)
            for a in ('m3_1', 'n_strands=4&num_strands_per_handle=2&crossings=1,1'):
                self.assertNotIn('1-handles of the 3-manifold', self.compared(a, 'reverse_front=true'))

    def test_compare_one_request_twice_that_fails(self):
        """The page of a computation that hit its limit does not start it again, which would load the page forever."""
        slow = 'link=polyfillable&n_copy=2&auto_dgas=lch,rsft'     # takes minutes
        url = '/compare?' + urlencode({'a': slow, 'b': slow})
        with app_config(COMPUTE_WAIT=0, COMPUTE_TIMEOUT=1):
            status, html = self.get(url)
            self.assertEqual(status, 202)
            for _ in range(200):
                if not json.loads(self.client.get('/api/progress?' + slow).data)['computing']:
                    break
                time.sleep(0.1)
            status, html = self.get(url)
        self.assertEqual(status, 503)
        self.assertEqual(html.count('The computation was stopped after 1 second'), 2)
        self.assertNotIn('data-progress', html)

    def test_compare_bare_names_and_stray_arguments(self):
        with app_config():
            status, html = self.get('/compare?a=m3_1&b=4_1&auto_dgas=lch')
        self.assertEqual(status, 200)
        self.assertIn('compares LCH and rulings', html)
        self.assertIn('ruling polynomial', html)
        self.assertIn('it ignored auto_dgas', html)
        self.assertIn('tb 1, |rot| 0', html)

    def error_of(self, query):
        """The error of a page, as text, and the links it offers: name -> address."""
        with app_config():
            status, html = self.get('/?' + query)
        self.assertEqual(status, 400)
        error = re.search(r'<div class="error" role="alert">(.*?)</div>', html, re.DOTALL)[1]
        links = {name: unescape(address) for address, name in re.findall(r'<a href="(/\?.*?)">(.*?)</a>', error)}
        return ' '.join(unescape(re.sub(r'<.*?>', '', error)).split()), links

    def test_unknown_link_suggests_names(self):
        # Words of a note, which is not a name
        error, links = self.error_of('link=pair+of+trefoils')
        self.assertIn("Unknown link 'pair of trefoils', but 1 link matches it: poly_double_trefoil", error)
        self.assertEqual(links, {'poly_double_trefoil': '/?link=poly_double_trefoil'})
        error, links = self.error_of('link=slice')
        self.assertIn('but 24 links match it, such as these 5:', error)
        self.assertEqual(len(links), 5)
        error, links = self.error_of('link=5_1')
        self.assertIn("Unknown link '5_1'. You can give it as a plat or a grid diagram instead.", error)
        self.assertEqual(links, {})

    def test_link_by_common_name(self):
        with app_config():
            for typed, name in (('trefoil', 'm3_1'), ('m(3_1)', 'm3_1'), ('Hopf link', 'L2a1_1')):
                status, html = self.get('/?' + urlencode({'link': typed, 'auto_dgas': 'lch'}))
                self.assertEqual(status, 200, typed)
                self.assertIn(f'<h1 class="wrap">{name}</h1>', html)
                # The addresses on the page have the entry's own name
                self.assertIn(unescape(re.search(r'data-copy-address="(.*?)"', html)[1]),
                              f'/?{urlencode({"link": name, "auto_dgas": "lch"})}')
                # A common name says what it found. Another spelling of the same name needs no note
                self.assertEqual(f'{typed} is {name}: ' in html, typed != 'm(3_1)')

    def test_name_of_several_links(self):
        error, links = self.error_of('link=whitehead+link&auto_dgas=lch&rulings=true')
        self.assertIn("3 links here are called 'whitehead link'. Choose one:", error)
        self.assertEqual(links, {name: '/?' + urlencode({'link': name, 'auto_dgas': 'lch', 'rulings': 'true'})
                                 for name in ('L5a1_1', 'L5a1_2', 'm(L5a1)_1')})
        self.assertIn('m(L5a1)_1 the mirror of L5a1;', error)
        self.assertIn('3_1 is the left-handed trefoil', error)
        # Both have the name that was typed, so nothing is called a mirror
        error, links = self.error_of('link=m(10_132)')
        self.assertEqual(list(links), ['m10_132_v', 'm10_132_nv'])
        self.assertNotIn('mirror', error)

    def test_mirror_is_only_suggested(self):
        for typed in ('3_1', 'left-handed trefoil'):
            error, links = self.error_of(urlencode({'link': typed}))
            self.assertIn(f"No link here is called '{typed}', only its mirror: m3_1 right-handed trefoil, "
                          "the mirror of Rolfsen's 3_1", error)
            self.assertIn('3_1 is the left-handed trefoil. Other tables can differ.', error)
            self.assertEqual(links, {'m3_1': '/?link=m3_1'})
            # In the menu of the form, and in words where an error is only text
            found = json.loads(self.client.get('/api/search', query_string={'q': typed}).data)
            self.assertEqual(found['links'][0], {'name': 'm3_1',
                                                 'note': "right-handed trefoil, the mirror of Rolfsen's 3_1"})
            self.assertIn('Other tables can differ', found['about'])
            text = self.client.get('/export.json', query_string={'link': typed}).get_data(as_text=True)
            self.assertIn("m3_1 (right-handed trefoil, the mirror of Rolfsen's 3_1). Names follow", text)
            # Not the links that only have these characters in their names, such as L6a3_1
            self.assertEqual([item['name'] for item in found['links']], ['m3_1'])
        self.assertIn('only links that may be its mirror: K9_46 from lch.sage', self.error_of('link=9_46')[0])
        self.assertIn("No link here is called 'L9n1{0}': the names here do not say which orientation",
                      self.error_of('link=L9n1{0}')[0])
        self.assertEqual(json.loads(self.client.get('/api/search?q=trefoil').data)['about'], '')
        # A saved result says it too
        with app_config():
            self.get('/?link=m3_1&auto_dgas=lch')
            for typed, note in (('3_1', "right-handed trefoil, the mirror of Rolfsen's 3_1"), ('m3_1', '')):
                found = json.loads(self.client.get('/api/search', query_string={'q': typed}).data)
                self.assertEqual([(item['label'], item['note']) for item in found['saved']], [('m3_1 · LCH', note)])

    def test_link_with_crossings(self):
        _, html = self.get('/?link=m3_1&crossings=1')
        self.assertIn('Give a link by name or a plat', html)

    def test_cpu_backstop(self):
        # The child sets a CPU limit just past its time limit, so it ends even if the server dies
        self.assertTrue(jobs.run_with_timeout(jobs.set_cpu_limit, 5, 30))
        # The system ends it, long before the time limit, and that counts as reaching the time limit
        start = time.monotonic()
        with self.assertRaises(jobs.ComputationTimeout):
            jobs.run_with_timeout(use_cpu_past_the_limit, 0, 60)
        self.assertLess(time.monotonic() - start, 45)

    def test_similar(self):
        with app_config():
            self.get('/?link=m3_1&auto_dgas=lch')
            self.get('/?link=m3_1&reverse_front=true&auto_dgas=lch')
            self.get('/?link=4_1&auto_dgas=lch')
            status, html = self.get('/similar?link=m3_1&auto_dgas=lch')
        self.assertEqual(status, 200)
        listed = html[html.index('</h1>'):]
        self.assertIn('m3_1 · front reversed · LCH', listed)
        self.assertNotIn('4_1 · LCH', listed)
        # A result of the same link saved by other code is not listed as a match
        with app_config():
            self.get('/?link=m3_1&auto_dgas=lch')
            store = APP.config['STORE']
            store.put('stale', 'm3_1 · LCH', 'link=m3_1&auto_dgas=lch', '<p>old</p>', store.get(
                request_key(request_of('link=m3_1&auto_dgas=lch'), APP.config['CODE_FINGERPRINT'])).data,
                '', '', 1.0, code='older code')
            _, html = self.get('/similar?link=m3_1&auto_dgas=lch')
        self.assertNotIn('<li>', html[html.index('</h1>'):])

    def test_similar_needs_every_shared_invariant(self):
        """m5_2_1 and m3_1 have the same tb and rot, but other polynomials."""
        with app_config():
            self.get('/?link=m3_1&auto_dgas=lch')
            _, html = self.get('/similar?link=m5_2_1&auto_dgas=lch')
            self.assertIn('saved results agrees', html)
            self.assertNotIn('<li>', html[html.index('</h1>'):])
            _, html = self.get('/compare?a=m3_1&b=m5_2_1')
            self.assertIn('tb 1, |rot| 0', html)

    def test_similar_says_how_many_results_it_read(self):
        with app_config(), mock.patch('legendrian_links.web.app.MAX_SIMILAR', 1):
            self.get('/?link=m3_1&auto_dgas=lch')
            self.assertNotIn('were compared', self.get('/similar?link=m3_1&auto_dgas=lch')[1])
            self.get('/?link=m5_2_1&auto_dgas=lch')
            _, html = self.get('/similar?link=m5_2_1&auto_dgas=lch')
        self.assertIn('2 saved results have the same tb and |rot|. Only the 1 most recently', html)

    def test_drawing_and_editor(self):
        response = self.client.get('/draw.svg?link=m3_1')
        self.assertEqual(response.status_code, 200)
        self.assertEqual(response.content_type, 'image/svg+xml; charset=utf-8')
        self.assertTrue(response.get_data(as_text=True).startswith('<?xml'))
        self.assertEqual(self.client.get('/draw.svg?n_strands=4&crossings=9').status_code, 400)
        status, html = self.get('/editor?link=m3_1')
        self.assertEqual(status, 200)
        self.assertIn('crossings: [1, 1, 1]', html)
        # Its only way on is the form, which opens unfolded, with LCH ticked as on the first page, and computes nothing
        tools = html[html.index('<div class="tools">'):html.index('<h2>Lagrangian')]
        self.assertEqual(re.findall(r'<a id="(.*?)"', tools), ['open-form'])
        self.assertIn("getElementById('open-form').href = `/form?${query()}&${OPTIONS || 'auto_dgas=lch'}`", html)
        _, form = self.get('/form?n_strands=4&crossings=1,1,1&auto_dgas=lch')
        self.assertIn('<details id="form" open>', form)
        self.assertRegex(form, r'value="lch" checked')
        self.assertNotIn('id="diagram"', form)
        status, html = self.get('/editor?n_strands=4&crossings=9')
        self.assertEqual(status, 200)
        self.assertIn('starting from an empty plat', html)

    def test_editor_keeps_what_a_result_computes(self):
        for query, options in (
                ('link=polyfillable&auto_dgas=lch,rsft&rulings=true&ruling_rho=1',
                 'auto_dgas=lch%2Crsft&rulings=true&ruling_rho=1'),
                ('link=m3_1&auto_dgas=lch&coeff_mod=3&sh=true', 'auto_dgas=lch&coeff_mod=3&sh=true'),
                # What belongs to one link may not fit the next plat
                ('link=polyfillable&auto_dgas=rsft&rsft_partition=0,1&orientation_flips=true,false', 'auto_dgas=rsft'),
                ('link=m3_1', ''), ('', '')):
            with self.subTest(query=query):
                _, html = self.get('/editor?' + query)
                kept = json.loads(re.search(r'const OPTIONS = (".*?");', html)[1])
                self.assertEqual(kept, options)
                status, form = self.get(f'/form?n_strands=4&crossings=1,1&{kept or "auto_dgas=lch"}')
                self.assertEqual(status, 200)
                self.assertEqual(re.findall(r'name="auto_dgas" value="(\w+)" checked', form),
                                 parse_qs(kept or 'auto_dgas=lch')['auto_dgas'][0].split(','))

    def test_one_handles_as_boxes(self):
        crossings = '3,4,2,3,1,2,0,1,1,3,2,4,3,5,4,6,5,1,3,4,1,0,2,1,3,2,4,3,0,2,1'
        plat = f'n_strands=8&crossings={crossings}&num_strands_per_handle=2,2'
        with app_config():
            _, html = self.get(f'/?{plat}&lazy_disks=true')
            # Each handle has a box at each end, with its number counted from 0 as in the generators C0_i_j_<handle>,
            # and the drawing starts above y = 0 to fit them
            self.assertEqual(html.count('<g class="handle-box">'), 4)
            self.assertEqual(len(re.findall(r'<title>1-handle 1, (left|right) end</title>', html)), 2)
            self.assertEqual(len(re.findall(r'<title>1-handle 0, (left|right) end</title>', html)), 2)
            self.assertIn('viewBox="0 -6 ', html)
            self.assertIn('tb and rot are left undefined with 1-handles.', html)
            # The plat can be opened in the editor, which draws the handles too
            self.assertRegex(html, r'<a href="/editor\?[^"]*num_strands_per_handle=2%2C2')
            status, html = self.get(f'/editor?{plat}')
            self.assertEqual(status, 200)
            self.assertIn('handles: [2, 2]', html)
            self.assertNotIn('class="note"', html)
            # A plat without handles has no boxes and starts at y = 0
            _, html = self.get('/?link=m3_1')
            self.assertNotIn('handle-box', html)
            self.assertIn('viewBox="0 0 ', html)
        svg = self.client.get(f'/draw.svg?{plat}').get_data(as_text=True)
        self.assertEqual(svg.count('<g class="handle-box">'), 4)

    def test_clickable_disks(self):
        with app_config():
            _, html = self.get('/?link=m3_1&auto_dgas=lch')
        disk_ids = set(re.findall(r'<path id="disk-(\d+)"', html))
        buttons = set(re.findall(r'class="disk-term"[^>]*data-disk="(\d+)"', html))
        self.assertTrue(buttons)
        self.assertEqual(buttons, disk_ids)
        self.assertIn('class="chord"', html)
        # The knot table is outside the drawing's scroll box, so the box's scroll bar sits under the drawing
        drawing_box = html[html.index('<div class="scroll drawing-box">\n<svg'):]
        self.assertLess(drawing_box.index('</svg>'), drawing_box.index('</div>'))
        self.assertNotIn('Base point', drawing_box[:drawing_box.index('</div>')])

    def test_component_colors_show_on_white(self):
        def contrast_with_white(rgb):
            """The contrast ratio of WCAG 2, which asks for at least 3 for graphics."""
            parts = [c / 255 for c in rgb]
            red, green, blue = (c / 12.92 if c <= 0.04045 else ((c + 0.055) / 1.055) ** 2.4 for c in parts)
            return 1.05 / (0.2126 * red + 0.7152 * green + 0.0722 * blue + 0.05)
        for rgb in KNOT_COLORS:
            with self.subTest(rgb=rgb):
                self.assertGreaterEqual(contrast_with_white(rgb), 3)
        # The drawings and the editor use them all, in the same order
        with app_config():
            _, html = self.get('/?n_strands=12&lazy_disks=true')
        used = [tuple(map(int, rgb)) for rgb in re.findall(r'<circle cx="7"[^>]*rgb\((\d+),(\d+),(\d+)\)', html)]
        self.assertEqual(used, KNOT_COLORS)
        self.assertIn(f'const COLORS = {json.dumps(KNOT_COLORS)}.map', self.get('/editor')[1])

    def test_copy_buttons(self):
        """They copy the polynomials and the differentials as the exports write them, and the address of the result."""
        query = 'link=polyfillable&auto_dgas=lch,rsft&coeff_mod=3&rulings=true'
        with app_config():
            _, html = self.get('/?' + query)
            data = json.loads(self.client.get('/export.json?' + query).data)
            tex = self.client.get('/export.tex?' + query).get_data(as_text=True)
            _, home = self.get('/')
            _, bad = self.get('/?link=not-a-link')
            facts = html[html.index('<dl class="facts">'):html.index('</dl>')]
            lch, rsft = data['dgas']
            self.assertEqual(re.findall(r'data-copy="(.*?)"', facts),
                             lch['lin_polys'][:4] + lch['bilin_polys'][:4] + rsft['lin_polys'][:4] +
                             [row['polynomial'] for row in data['rulings']])
            sections = [html[html.index(f'<section id="{name}">'):] for name in ('lch', 'rsft')]
            for section, coefficients in zip(sections, ('Z/3', 'Z/2'), strict=True):
                differentials = unescape(re.search(r'data-copy="(.*?)">Copy as LaTeX', section, re.DOTALL)[1])
                self.assertIn(f'DGA over {coefficients};', differentials)
                self.assertTrue(differentials.endswith(r'\end{align*}'))
                self.assertIn(differentials + '\n', tex)
            address = unescape(re.search(r'data-copy-address="(.*?)"', html)[1])
            self.assertEqual(self.get(address)[1].partition('<dl class="facts">')[2].partition('</dl>')[0],
                             facts.partition('<dl class="facts">')[2])
        # The address of a bare / names the link, so it still opens this result if the first page changes
        self.assertIn('data-copy-address="/?link=m3_1&amp;auto_dgas=lch"', home)
        self.assertNotIn('data-copy-address', bad)

    def test_wide_drawing_options(self):
        with app_config():
            _, html = self.get('/?link=m3_1&auto_dgas=lch')
        # The menu the page's script reads, the box it wraps into rows, and what it needs from the drawing
        for part in ('id="keep-in-view" checked', '<select id="drawing-size">', '<option value="fit">',
                     '<option value="rows">', '<option value="full">', '<div class="drawing-rows" hidden>',
                     '<g class="y-labels">', 'class="label-backdrop"',
                     'data-shrink="0.7" data-grow="1.6" data-left="60" data-increment="50" data-columns="7"'):
            self.assertIn(part, html)
        # Each disk and chord mark says what it marks, so a copy of it in a row can be found too
        self.assertEqual(set(re.findall(r'<path id="disk-(\d+)" data-mark="disk-(\d+)"', html)),
                         {(i, i) for i in re.findall(r'<path id="disk-(\d+)"', html)})
        self.assertIn('data-mark="chord-1"', html)
        # The drawing alone, as a file, has none of this
        svg = self.client.get('/draw.svg?link=m3_1').get_data(as_text=True)
        self.assertNotIn('data-columns', svg)
        self.assertNotIn('label-backdrop', svg)

    def test_first_visit_opens_the_form(self):
        with app_config():
            _, html = self.get('/')
            self.assertIn('<details id="form" open>', html)
            _, html = self.get('/?link=m3_1&auto_dgas=lch')
            self.assertIn('<details id="form" >', html)

    def test_summary_at_the_top(self):
        with app_config():
            _, html = self.get('/?link=m3_1&auto_dgas=lch&rulings=true')
        summary = html[html.index('<section class="summary"'):]
        summary = re.sub(r'\s+', ' ', summary[:summary.index('</section>')])
        self.assertIn('<h1 class="wrap">m3_1</h1> <p class="aside">Right handed trefoil. 4 strands, 3 crossings, '
                      '1 component.</p>', summary)
        self.assertEqual(summary_facts(html), {
            'tb': '1', 'rot': '0', 'Alexander polynomial': '1 - t + t<sup>2</sup>', 'Chords': '5',
            'LCH augmentations, mod 2': '5', 'Linearized LCH, mod 2': 'q + 2',
            'Bilinearized LCH, mod 2': '1, q + 2', 'Rulings, rho = 0': '2 + z<sup>2</sup>',
            'Rulings, rho = 1': '2 + z<sup>2</sup>'})
        # The tools come next, then the sections and links to them
        self.assertLess(html.index('</dl>'), html.index('<div class="tools">'))
        self.assertLess(html.index('<div class="tools">'), html.index('<nav class="jump"'))
        links = re.findall(r'href="#([\w-]+)"', html[html.index('<nav class="jump"'):html.index('</nav>\n\n')])
        self.assertEqual(links, ['diagram', 'chords', 'lch', 'lch-augmentations', 'rulings', 'transverse-pushoff'])
        sections = re.findall(r'<section id="([\w-]+)">', html)
        self.assertEqual([section for section in sections if section != 'components'], links)

    def test_counts_of_one(self):
        with app_config():
            self.get('/?n_strands=4&crossings=1&auto_dgas=lch')
            pages = [self.get(url)[1] for url in (
                '/?n_strands=4&crossings=1&auto_dgas=lch', '/?link=unknot&auto_dgas=lch',
                '/?n_strands=1&num_strands_per_handle=1&auto_dgas=lch', '/similar?link=unknot&auto_dgas=lch',
                '/?n_strands=2&num_strands_per_handle=2&num_one_handle=2', '/?n_strands=2&num_strands_per_handle=1',
                '/?link=L2a1_1&orientation_flips=true', '/?grid_x=1&grid_o=1,2')]
        for page, text in zip(pages, (
                '4 strands, 1 crossing, 1 component.', '1 LCH generator<', '1 strand, 0 crossings, 1 component.',
                '1 of the 3 saved results has the same tb and |rot| and agrees on every invariant',
                'num_strands_per_handle lists 1 handle (', 'The 1 strand outside the 1-handles',
                'orientation_flips gives 1 value, but the link has 2 components', 'X has 1 entry and O has 2'),
                strict=True):
            self.assertIn(text, ' '.join(page.split()))
        self.assertIn('LCH has 1 augmentation, given by its values', ' '.join(pages[0].split()))
        for page in pages:
            self.assertNotRegex(re.sub(r'<.*?>', '', page), r'(?<![\w.,-])1 (LCH |RSFT |other |saved )?[a-z]+[^s]s\b')
        with app_config():
            self.assertIn('No other result is saved yet.', self.get('/similar?link=unknot&auto_dgas=lch')[1])

    def test_summary_names_the_coefficients_and_what_is_missing(self):
        def facts(query):
            with app_config():
                _, html = self.get('/?' + query)
            return summary_facts(html)
        self.assertEqual(facts('link=m3_1&auto_dgas=lch&coeff_mod=3')['LCH augmentations, mod 3'], '10')
        self.assertEqual(facts('link=m3_1&lch_signs=true')['LCH augmentations, over Z'], 'not computed')
        self.assertEqual(facts('link=m10_132_nv&auto_dgas=lch')['LCH augmentations, mod 2'], 'none found')
        # RSFT stays mod 2, and its commutative algebra has no bilinearized polynomials
        rsft = facts('link=polyfillable&auto_dgas=rsft,lch&coeff_mod=3')
        self.assertEqual(rsft['Linearized RSFT, mod 2'], '2q + 2')
        self.assertIn('Bilinearized LCH, mod 3', rsft)
        self.assertNotIn('Bilinearized RSFT, mod 2', rsft)
        self.assertEqual((rsft['tb, rot of knot 0'], rsft['tb, rot of knot 1']), ('-1, 0', '1, 0'))
        partial = facts('n_strands=4&crossings=1,2,2,0,2,1&auto_dgas=lch&aug_fill_na=1')
        self.assertEqual(partial['LCH augmentations, mod 2'], '2 <small>of 6, by aug_fill_na</small>')
        handle = facts('n_strands=2&num_strands_per_handle=2&orientation_flips=true,false&auto_dgas=lch')
        self.assertIn('Linearized LCH, mod 2, degrees at most 0', handle)

    def test_summary_says_when_d_does_not_square_to_zero(self):
        with app_config():
            _, html = self.get('/?link=poly_double_trefoil&auto_dgas=rsft&rsft_algebra=tensor')
        self.assertRegex(summary_facts(html)['Not ranks of a homology'],
                         r'<small>&part;<sup>2</sup> &ne; 0 for \d+ of \d+ pairs</small>')

    def test_augmentations_link_to_the_table_of_pairs(self):
        with app_config():
            _, html = self.get('/?link=m3_1&auto_dgas=lch')
        pairs = html[html.index('<table class="pairs numbers">'):]
        pairs = pairs[:pairs.index('</table>')]
        augs = html[html.index('<table class="augs numbers">'):]
        augs = augs[:augs.index('</table>')]
        n = 5
        self.assertEqual(set(re.findall(r'class="aug" data-aug="(\d+)"', augs)), {str(i) for i in range(n)})
        # Each augmentation heads one row and one column of the table of pairs
        self.assertEqual(sorted(re.findall(r'class="aug" data-aug="(\d+)"', pairs)),
                         sorted(2 * [str(i) for i in range(n)]))
        self.assertEqual(len(re.findall(r'<td data-i="\d+" data-j="\d+"', pairs)), n * n)
        self.assertEqual(len(re.findall(r'<tr class="aug-row" data-aug="\d+">', augs)), n)

    def test_polynomials_beside_the_values_without_bilinearized_ones(self):
        """Where only linearized polynomials are computed there is no table of pairs. Row i of the other table then
        starts with the polynomial of augmentation i."""
        with app_config():
            full, lin, rsft = (self.get(f'/?link=polyfillable&auto_dgas={more}')[1]
                               for more in ('lch', 'lch&lin_only=true', 'rsft'))
        _, pairs = rows_of_numbers(augmentation_section(full, 'LCH'), 'pairs')
        lch_diagonal = [pairs[i][i] for i in range(len(pairs))]
        self.assertGreater(len(set(lch_diagonal)), 1)    # so a wrong order shows
        full_head, values = rows_of_numbers(augmentation_section(full, 'LCH'), 'augs')
        dga = ll.PlatDiagram(6, [3, 1, 2, 2, 1, 3, 3], lazy_disks=False, lazy_lch=True, lazy_rsft=False).rsft_dga
        rsft_diagonal = [str(show_formula(dga.bilin_polys[i, i])) for i in range(len(dga.augmentations))]
        for name, html, diagonal in (('LCH', lin, lch_diagonal), ('RSFT', rsft, rsft_diagonal)):
            with self.subTest(name=name):
                section = augmentation_section(html, name)
                self.assertNotIn('class="pairs', section)
                self.assertNotIn('table of pairs', section)
                self.assertNotIn('diagonal', section)
                self.assertIn('<summary>Linearized polynomials and values on the degree 0 generators<', section)
                self.assertIn("Tap an augmentation's number to highlight its row.</p>", section)
                head, rows = rows_of_numbers(section, 'augs')
                self.assertEqual(head[:2], ['Augmentation', 'Linearized polynomial'])
                self.assertEqual({i: row[0] for i, row in rows.items()}, dict(enumerate(diagonal)))
                self.assertEqual({len(row) for row in rows.values()}, {len(head) - 1})
                if name == 'LCH':
                    self.assertEqual(head[2:], full_head[1:])
                    self.assertEqual({i: row[1:] for i, row in rows.items()}, values)

    def test_table_of_pairs_stays_with_bilinearized_polynomials(self):
        with app_config():
            trefoil, both, tensor = (self.get(f'/?{query}')[1] for query in (
                'link=m3_1&auto_dgas=lch', 'link=polyfillable&auto_dgas=lch,rsft',
                'link=polyfillable&auto_dgas=rsft&rsft_algebra=tensor'))
        for name, html, there in (('LCH', trefoil, True), ('LCH', both, True), ('RSFT', both, False),
                                  ('RSFT', tensor, True)):
            with self.subTest(name=name, there=there):
                section = augmentation_section(html, name)
                self.assertEqual('<table class="pairs numbers">' in section, there)
                self.assertEqual('row and column in the table of pairs.</p>' in section, there)
                self.assertEqual('<summary>Values on the degree 0 generators</summary>' in section, there)
                self.assertEqual('Linearized polynomial' in rows_of_numbers(section, 'augs')[0], not there)
        _, pairs = rows_of_numbers(augmentation_section(trefoil, 'LCH'), 'pairs')
        self.assertEqual({i: len(row) for i, row in pairs.items()}, dict.fromkeys(range(5), 5))

    def test_page_of_many_augmentations_is_small(self):
        with app_config():
            _, html = self.get(f"/?n_strands=4&crossings={','.join('1' * 9)}&auto_dgas=lch&lin_only=true")
        self.assertEqual(len(rows_of_numbers(augmentation_section(html, 'LCH'), 'augs')[1]), 341)
        self.assertLess(len(html.encode()), 500_000)

    def test_drawings_fit_the_page(self):
        with app_config():
            _, html = self.get('/?link=m3_1')
            # Without the page's script, a drawing fits the page between 0.7 and 1.6 times its size
            self.assertIn('style="width: max(305px, min(100%, 698px)); height: auto"', html)
            # The drawing alone, as a file, keeps its size
            self.assertNotIn(b'max(', self.client.get('/draw.svg?link=m3_1').data)

    def compared(self, a: str, options: str) -> str:
        with app_config():
            status, html = self.get('/compare?' + urlencode({'a': a, 'b': f'{a}&{options}'}))
        self.assertEqual(status, 200)
        return html

    def test_compare_the_same_link_twice(self):
        """Two diagrams, or two orientations, of one Legendrian link are never called different."""
        link = 'n_strands=6&crossings=3,2,1,1,4,3,3'
        for a, options in (
            ('n_strands=4&crossings=2,1&auto_dgas=lch', 'reverse_front=true'),        # the sign of rot
            ('n_strands=4&crossings=2,1&auto_dgas=lch', 'orientation_flips=true'),
            (f'{link}&auto_dgas=lch', 'reverse_front=true'),                          # Maslov potentials of a link
            (f'{link}&rulings=true', 'reverse_front=true'),
            ('n_strands=4&crossings=1,1&auto_dgas=lch&rulings=true', 'orientation_flips=true,false'),
            ('n_strands=4&crossings=1,2,2,0,2,1&auto_dgas=lch', 'aug_fill_na=1'),     # some of the augmentations
            ('n_strands=6&crossings=3,1,2,2,1,3,3&auto_dgas=rsft', 'spec_poly=true'),
            ('n_strands=6&crossings=3,1,2,2,1,3,3&auto_dgas=rsft', 'rsft_partition=0,1'),
            ('n_strands=6&crossings=3,1,2,2,1,3,3&auto_dgas=rsft', 'rsft_algebra=cyclic'),
        ):
            with self.subTest(a=a, options=options):
                self.assertNotIn('not Legendrian isotopic', self.compared(a, options))

    def test_compare_sees_that_one_side_has_no_augmentations(self):
        """The unknot has one augmentation and m(10_132) none, over Z/2. Each side lists its answer."""
        for option in ('', '&spec_poly=true', '&lin_only=true', '&aug_fill_na=1'):
            for other in ('m10_132_v', 'm10_132_nv'):
                with self.subTest(option=option, other=other), app_config():
                    _, html = self.get('/compare?' + urlencode({'a': f'link=unknot&auto_dgas=lch{option}',
                                                                'b': f'link={other}&auto_dgas=lch'}))
                    self.assertIn('not Legendrian isotopic', html)
                    row = html[html.index('<td>LCH over Z/2: has augmentations'):].split('</tr>')[0]
                    self.assertEqual(re.findall('>(yes|no)<', row), ['yes', 'no'])

    def test_short_lists_of_augmentations_are_no_invariants(self):
        """aug_fill_na lists only some of the augmentations of this knot, and another diagram of it can list others. So
        with aug_fill_na on both sides, polynomials that differ prove nothing."""
        data = compute_results(request_of('link=m8_21&auto_dgas=lch&aug_fill_na=1')).data
        self.assertLess(data['dgas'][0]['n_augs'], data['dgas'][0]['n_augs_in_all'])
        self.assertEqual(comparable_invariants(data)['LCH over Z/2: has augmentations'], 'yes')
        self.assertFalse([name for name in comparable_invariants(data) if 'LCH' in name and 'polynomial' in name])
        other = copy.deepcopy(data)
        other['dgas'][0]['lin_polys'] = ['2*q + 2']
        self.assertFalse(any(row['differ'] for row in compare_rows(data, other)))
        self.assertIn('LCH over Z/2 (aug_fill_na=1): linearized polynomials', diagram_dependent_values(data))

    def test_the_tensor_algebra_gives_no_invariants(self):
        """d^2 = 0 can fail in the RSFT tensor algebra, so its values are for reference only."""
        for link in ('poly_double_trefoil', 'm3_1'):
            data = compute_results(request_of(f'link={link}&auto_dgas=rsft&rsft_algebra=tensor')).data
            self.assertEqual(data['dgas'][0]['d_squared_failures'] > 0, link == 'poly_double_trefoil')
            self.assertFalse([name for name in comparable_invariants(data) if 'RSFT' in name])
            self.assertTrue([name for name in diagram_dependent_values(data) if 'linearized' in name])

    def test_compare_shows_dependent_values_for_reference(self):
        html = self.compared('n_strands=6&crossings=3,2,1,1,4,3,3&auto_dgas=lch', 'reverse_front=true')
        self.assertIn('for reference', html)
        self.assertIn('LCH over Z/2: linearized polynomials', html)

    def test_page_says_what_the_polynomials_leave_out(self):
        with app_config():
            _, handle = self.get('/?n_strands=2&num_strands_per_handle=2&orientation_flips=true,false&auto_dgas=lch')
            _, partial = self.get('/?n_strands=4&crossings=1,2,2,0,2,1&auto_dgas=lch&aug_fill_na=1')
            _, plain = self.get('/?n_strands=4&crossings=1,1,1&auto_dgas=lch')
        self.assertIn('handle_max_degree', handle)
        self.assertIn('of the 6 augmentations', ' '.join(partial.split()))
        self.assertNotIn('handle_max_degree', plain)

    def test_rulings_without_disks(self):
        with app_config():
            status, html = self.get('/?n_strands=4&crossings=1,1,1&lazy_disks=true&rulings=true')
        self.assertEqual(status, 200)
        self.assertIn('ruling', html)

    def test_link_rulings_in_the_verdict(self):
        """This 2-component link and its reversed front have different 2-graded ruling polynomials, 1 and 1 + z^2,
        since the relative Maslov potentials differ. For links only the ungraded ones (rho = 1) may count."""
        link = 'n_strands=6&crossings=1,2,3,3,0,1,1&rulings=true&ruling_rho='
        both = []
        for end in ('', '&reverse_front=true'):
            with app_config():
                response = self.client.get('/export.json?' + link + '1,2' + end)
            both.append(json.loads(response.get_data(as_text=True)))
        self.assertEqual([[row['polynomial'] for row in data['rulings']] for data in both],
                         [['1 + z^2', '1'], ['1 + z^2', '1 + z^2']])
        for data in both:
            self.assertEqual([name for name in comparable_invariants(data) if 'ruling' in name],
                             ['ruling polynomial, rho = 1'])
        for rho in ('2', '1,2', '0,1,2'):
            with self.subTest(rho=rho), app_config():
                a, b = link + rho, link + rho + '&reverse_front=true'
                _, html = self.get('/compare?' + urlencode({'a': a, 'b': b}))
                self.assertIn('They agree on every invariant', html)
                self.assertNotIn('not Legendrian isotopic', html)
                self.get('/?' + b)   # saves the result, so that /similar can find it
                _, html = self.get('/similar?' + a)
                self.assertIn('front reversed', html)

    def test_n_copy_with_a_list_of_handles(self):
        for query in ('n_strands=4&crossings=1&num_strands_per_handle=2&n_copy=2',
                      'n_strands=4&crossings=1&num_strands_per_handle=2&num_one_handle=1&n_copy=2&lazy_disks=true'):
            with app_config():
                status, html = self.get('/?' + query)
            self.assertEqual(status, 400)
            self.assertIn('not implemented for diagrams with 1-handles', html)

    def test_formulas_only_change_on_the_page(self):
        """The page writes the differentials of the exports, with every factor in the same place, without *."""
        for query in ('link=polyfillable&auto_dgas=lch,rsft&rsft_algebra=tensor',
                      'n_strands=4&crossings=1,1,1&num_strands_per_handle=2,2&lch_signs=true'):
            with app_config():
                _, html = self.get('/?' + query)
                data = json.loads(self.client.get('/export.json?' + query).data)
            for dga in data['dgas']:
                section = html[html.index(f'<section id="{dga["name"].lower()}">'):]
                cells = re.findall(r'<td role="cell" class="formula">(.*?)</td>', section[:section.index('</section>')])
                shown = [unescape(re.sub(r'<.*?>', '', cell)) for cell in cells]
                exported = [text for g in dga['generators'] for text in (g['name'], g['differential'])]
                self.assertTrue(any('*' in text for text in exported))
                self.assertFalse(any('*' in text for text in shown))
                self.assertEqual([re.sub(r'[_\s]', '', text) for text in shown],
                                 [re.sub(r'[*_\s]', '', text) for text in exported])

    def test_last_pages_that_are_zero_are_a_difference(self):
        """Hand-made complexes on a, b with the pages X, X, 0 and X, X, X, as the RSFT DGA of a summary. The pair c, e,
        with d(c) = e, adds one more page and no homology."""
        data = compute_results(request_of('link=unknot&auto_dgas=rsft&spec_poly=true')).data
        a, b, c, e = sympy.symbols('a b c e', commutative=False)

        def summary(d_a, extra_page=False):
            generators = {a: (1, 3, d_a), b: (0, 1, 0), **({c: (3, 4, e), e: (2, 4, 0)} if extra_page else {})}
            dga = ll.algebra.DGA(
                gradings={g: degree for g, (degree, _, _) in generators.items()},
                filtration_levels={g: level for g, (_, level, _) in generators.items()},
                differentials={g: ll.algebra.Differential(d) for g, (_, _, d) in generators.items()},
                coeff_mod=2, spec_poly=True)
            return {**data, 'dgas': [dga_data(get_dga_context(dga, 'RSFT'))]}

        names = [f'RSFT over Z/2 (spec_poly): {kind} polynomials' for kind in ('linearized', 'bilinearized')]
        for d_a, d_other in ((0, b), (b, 0), (0, 0), (b, b)):
            for extra_page in (False, True):
                with self.subTest(d_a=d_a, d_other=d_other, extra_page=extra_page):
                    rows = compare_rows(summary(d_a), summary(d_other, extra_page))
                    self.assertEqual([row['name'] for row in rows if row['differ']], names if d_a != d_other else [])

    def test_spec_poly_with_a_rotation_number(self):
        with app_config():
            status, html = self.get('/?n_strands=4&crossings=0,1&auto_dgas=lch,rsft&spec_poly=true')
        self.assertEqual(status, 400)
        self.assertIn('spec_poly needs a Z-graded RSFT DGA, but the rotation numbers -1 grade it mod 2', html)

    def test_repeated_pages_are_not_a_difference(self):
        """spec_poly gives 2pq and 2pqr + 2pq for these two plats of one link: the second repeats its last page."""
        first = 'n_strands=6&crossings=3&auto_dgas=rsft&spec_poly=true'
        second = 'n_strands=6&crossings=1,0,2,1,3,1,0,2,1&auto_dgas=rsft&spec_poly=true'
        other = 'n_strands=6&crossings=3,1,2,2,1,3,3&auto_dgas=rsft&spec_poly=true'
        with app_config():
            _, html = self.get('/compare?' + urlencode({'a': first, 'b': second}))
            self.assertIn('They agree on every invariant', html)
            self.assertNotIn('not Legendrian isotopic', html)
            self.assertIn('2pqr + 2pq', html)     # both polynomials are still shown in full
            self.assertIn('<td class="formula">2pq</td>', html)
            self.assertIn('the last page repeats', html)
            _, html = self.get('/similar?' + second)
            self.assertIn('crossings=3&amp;', html)
            _, html = self.get('/compare?' + urlencode({'a': first, 'b': other}))
            self.assertIn('RSFT over Z/2 (spec_poly): linearized polynomials', html.split('not Legendrian isotopic')[1])


if __name__ == '__main__':
    unittest.main()
