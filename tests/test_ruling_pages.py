"""The pages of save_rulings (ruling_pages.py): what the check before a page is written refuses, the sentences and the
data of the page, and its script. The list of the rulings itself is checked in test_rulings.py."""
import doctest
import itertools
import json
import logging
import subprocess
import tempfile
import unittest
from concurrent.futures import ThreadPoolExecutor
from dataclasses import replace
from pathlib import Path
from unittest import mock

import legendrian_links as ll
from legendrian_links import move_steps, ruling_pages, rulings
from legendrian_links.data import LINKS
from legendrian_links.move_steps import save_steps
from legendrian_links.ruling_pages import check_rulings, rulings_page, save_rulings
from legendrian_links.rulings import NormalRuling, NormalRulings, normal_rulings, ruling_front_in_r3
from legendrian_links.transverse_links import Braid, compare_transverse_links
from legendrian_links.utils import SweepLimitError
from test_page_scripts import NODE, PageReader

logging.disable(logging.INFO)


def plat(n_strands, front_crossings, **kwargs):
    return ll.PlatDiagram(n_strands=n_strands, front_crossings=front_crossings, lazy_disks=True, **kwargs)


TREFOIL = plat(4, [1, 1, 1])
FIGURE_EIGHT = plat(4, [1, 2, 2, 0, 0, 1, 1])
EIGHT_STRANDS = plat(8, [1, 2, 3, 4, 2, 3, 5, 6, 0, 4, 1, 3, 0, 6, 4, 1, 0, 6, 5, 3, 2, 4, 3, 2, 1])
HOPF = plat(4, [1, 1])
TWELVE = plat(4, [1] * 12)
M10_132_V = plat(LINKS['m10_132_v']['n_strands'], LINKS['m10_132_v']['front_crossings'])
# One for each kind of page: the plat, rho, and what else is given
PAGES = (
    (TREFOIL, 0, {}), (FIGURE_EIGHT, 0, {}), (FIGURE_EIGHT, 1, {}), (EIGHT_STRANDS, 1, {}), (EIGHT_STRANDS, 2, {}),
    (HOPF, 1, {}), (HOPF, 0, {'maslov_shifts': [1, 0]}), (M10_132_V, 0, {}), (plat(4, [0, 1]), 1, {}),
    (TWELVE, 1, {'max_rulings': 20}), (plat(2, []), 0, {}), (plat(6, []), 1, {}), (plat(6, [1, 1, 1, 3, 3, 3]), 0, {}),
)


def walked(pd, switches):
    """The ruling that these switches would give, without any of the conditions."""
    eyes = [tuple(k // 2 + 1 for k in range(pd.n_strands))]
    for t, i in enumerate(pd.front_crossings, 1):
        here = eyes[-1]
        eyes.append(here if t in switches else (*here[:i], here[i + 1], here[i], *here[i + 2:]))
    return NormalRuling(tuple(switches), tuple(eyes), len(switches) - pd.n_strands // 2 + pd.n_components)


class TestCheck(unittest.TestCase):
    """What check_rulings refuses."""

    def assertRefused(self, pd, rho, found, message, max_rulings=100):
        with self.assertRaisesRegex(RuntimeError, message):
            check_rulings(ruling_front_in_r3(pd, rho), found, max_rulings)

    def test_accepts_the_list(self):
        for pd, rho, given in PAGES:
            found = normal_rulings(pd, rho, **given)
            check_rulings(ruling_front_in_r3(pd, rho, given.get('maslov_shifts')), found, given.get('max_rulings', 100))
        self.assertEqual(walked(FIGURE_EIGHT, (3, 4, 7)), normal_rulings(FIGURE_EIGHT, 1).rulings[0])

    def test_no_normal_rulings(self):
        for pd, rho, switches, message in (
                (TREFOIL, 0, (2,), r'the switches \(2,\) has a switch between interlaced eyes at crossing 2'),
                (TREFOIL, 0, (), r'the switches \(\) does not close'),
                (FIGURE_EIGHT, 0, (3, 4, 7), 'has a switch of degree -1 at crossing 3'),
                (plat(4, [0]), 1, (1,), 'the two edges of an eye cross at crossing 1')):
            found = normal_rulings(pd, rho)
            wrong = walked(pd, switches)
            for ruling_list in ((wrong,), (wrong, *found.rulings), (*found.rulings, wrong)):
                self.assertRefused(pd, rho, replace(found, rulings=ruling_list), message)

    def test_wrong_details(self):
        found = normal_rulings(TREFOIL)
        first, *others = found.rulings
        eyes = first.eyes
        for wrong, message in (
                (replace(first, eyes=(*eyes[:2], (1, 2, 1, 2), eyes[3])), 'a wrong eye after crossing 2'),
                (replace(first, eyes=(*eyes[:3], (2, 2, 1, 1))), 'a wrong eye after crossing 3'),
                (replace(first, eyes=(eyes[0][::-1], *eyes[1:])), 'does not start at the left cusps'),
                (replace(first, eyes=(*eyes[:2], (1, 1), eyes[3])), 'a wrong eye after crossing 2'),
                (replace(first, eyes=eyes[:-1]), 'does not have its eyes'),
                (replace(first, switches=(1, 3, 2)), 'from left to right'), (replace(first, power=1), 'power of z')):
            self.assertRefused(TREFOIL, 0, replace(found, rulings=(wrong, *others)), message)
        self.assertRefused(TREFOIL, 0, replace(found, degrees=(0, 0, 1)), 'other degrees')

    def test_wrong_lists(self):
        for pd, rho in ((TREFOIL, 0), (EIGHT_STRANDS, 1)):
            found = normal_rulings(pd, rho)
            listed = found.rulings
            for k in range(len(listed)):
                left_out = (*listed[:k], *listed[k + 1:])
                self.assertRefused(pd, rho, replace(found, rulings=left_out), 'a wrong length')
                self.assertRefused(pd, rho, NormalRulings(left_out, len(left_out), found.degrees), 'the number of all')
                twice = (*listed[:k], listed[k], *listed[k:])
                self.assertRefused(pd, rho, replace(found, rulings=twice), 'there twice')
                # One left out and another one twice, so that the length is right
                neighbour = listed[k - 1] if k else listed[1]
                twice = (*listed[:k], neighbour, *listed[k + 1:])
                self.assertRefused(pd, rho, replace(found, rulings=twice), 'there twice')
            self.assertRefused(pd, rho, replace(found, rulings=listed[::-1]), 'in a wrong place')
            for number in (found.number - 1, found.number + 1, 0):
                self.assertRefused(pd, rho, replace(found, number=number), 'the number of all')
        nothing = normal_rulings(M10_132_V, 1)
        self.assertRefused(M10_132_V, 1, replace(nothing, number=1), 'the number of all')

    def test_other_polynomial(self):
        """The terms are compared with the ruling polynomial, and not only the number of rulings."""
        with mock.patch.object(ruling_pages, 'ruling_polynomial_from_front', return_value={0: 1, 2: 2}):
            self.assertRefused(TREFOIL, 0, normal_rulings(TREFOIL), 'the terms do not add up')

    def test_wrong_lists_with_a_limit(self):
        """A ruling left out in the middle, with the next one put at the end: the length, the order and the number of
        all rulings are right, and only the count of the rulings before the last one notices it."""
        front = ruling_front_in_r3(TWELVE, 1)
        everything = normal_rulings(TWELVE, 1, max_rulings=1000).rulings
        found = normal_rulings(TWELVE, 1, max_rulings=100)
        self.assertEqual((found.rulings, found.number), (everything[:100], 233))
        check_rulings(front, found, 100)
        for k in (0, 50, 99):
            wrong = replace(found, rulings=(*everything[:k], *everything[k + 1:101]))
            self.assertEqual(len(wrong.rulings), 100)
            self.assertRefused(TWELVE, 1, wrong, 'a ruling before the last one is left out')
        self.assertRefused(TWELVE, 1, replace(found, rulings=everything[:99]), 'a wrong length')
        self.assertRefused(TWELVE, 1, replace(found, rulings=everything[:101]), 'a wrong length')

    def test_number_before(self):
        """It is the place in the list, for every ruling."""
        for pd, rho, given in PAGES:
            front = ruling_front_in_r3(pd, rho, given.get('maslov_shifts'))
            found = normal_rulings(pd, rho, given.get('maslov_shifts'), max_rulings=1000)
            self.assertEqual([ruling_pages._number_before(front, ruling, None) for ruling in found.rulings],
                             list(range(found.number)))

    def test_near_the_pairing_limit(self):
        """A limit that is just enough for the list is enough for the check, whose sweeps each have it to themselves."""
        limits = []

        class Recorded(rulings._PairingLimit):
            def __init__(self, max_pairings):
                super().__init__(max_pairings)
                limits.append(self)

        with tempfile.TemporaryDirectory() as folder:
            for pd, max_rulings, is_more in ((TWELVE, 100, True), (TWELVE, 1, False), (EIGHT_STRANDS, 5, False),
                                             (EIGHT_STRANDS, 13, True)):
                path = Path(folder) / 'rulings.html'
                with mock.patch.object(rulings, '_PairingLimit', Recorded):
                    limits.clear()
                    found = normal_rulings(pd, 1, max_rulings=max_rulings, max_pairings=None)
                    needed = max(limit.kept for limit in limits)
                    limits.clear()
                    check_rulings(ruling_front_in_r3(pd, 1), found, max_rulings, needed)
                    # In some of the cases these sweeps are over the limit together, but each one is within it
                    kept = [limit.kept for limit in limits if limit.max_pairings]
                    self.assertEqual(sum(kept) > needed, is_more)
                save_rulings(path, pd, 1, max_rulings=max_rulings, max_pairings=needed)
                path.unlink()
                with self.assertRaisesRegex(SweepLimitError, 'Give a larger max_pairings'):
                    save_rulings(path, pd, 1, max_rulings=max_rulings, max_pairings=needed - 1)
                self.assertFalse(path.exists())


class ReadPage(PageReader):
    """The page that save_rulings writes, with its data."""

    def __init__(self, path):
        self.source = Path(path).read_text(encoding='utf-8')
        super().__init__(self.source)
        self.data = json.loads(self.scripts[0])


class TestPage(unittest.TestCase):

    def setUp(self):
        folder = tempfile.TemporaryDirectory()
        self.addCleanup(folder.cleanup)
        self.path = Path(folder.name) / 'rulings.html'

    def page(self, pd, rho=0, **given):
        return ReadPage(save_rulings(self.path, pd, rho, overwrite=True, **given))

    def test_data(self):
        """The data in the page gives the rulings back."""
        for pd, rho, given in PAGES:
            data = self.page(pd, rho, **given).data
            found = normal_rulings(pd, rho, **given)
            read = [NormalRuling(tuple(ruling['switches']), tuple(map(tuple, ruling['eyes'])), ruling['power'])
                    for ruling in data['rulings']]
            self.assertEqual(read, list(found.rulings))
            self.assertEqual((data['number'], data['isComplete']), (str(found.number), found.is_complete))
            self.assertEqual((data['strands'], data['places'], data['degrees'], data['rho'], data['components']),
                             (pd.n_strands, list(pd.front_crossings), list(found.degrees), rho, pd.n_components))
            self.assertEqual(data['graded'], [degree % rho == 0 if rho else degree == 0 for degree in found.degrees])

    def test_positions(self):
        first, _ = self.page(FIGURE_EIGHT, 1).data['rulings']
        self.assertEqual(first['positions'],
                         ['disjoint', 'interlaced', 'nested', 'nested', 'nested', 'interlaced', 'disjoint'])

    def test_sentences(self):
        def sentences(*given, **more):
            data = self.page(*given, **more).data
            return ' '.join([data['definition'], *data['summary'], data['numberText'], data['noRuling'] or '']
                            ).replace('\u00a0', ' ')

        trefoil = sentences(TREFOIL)
        for part in ('front_crossings = [1, 1, 1]', 'ρ = 0 (graded', 'The ruling polynomial is z² + 2.',
                     'There are 3 such rulings, and all of them are shown',
                     'arXiv:1403.4982, Definition 2.8 and Figure 7'):
            self.assertIn(part, trefoil)
        self.assertNotIn('Maslov', trefoil)
        self.assertIn('There is one such ruling, and it is shown', sentences(FIGURE_EIGHT))
        self.assertIn('a crossing whose degree is divisible by 2.', sentences(FIGURE_EIGHT, 2))
        nothing = sentences(M10_132_V)
        self.assertIn('This front has no such ruling. So the DGA of this front has no ρ-graded augmentation to any '
                      'field, for ρ = 0 (C. Leverson, arXiv:1403.4982, Theorem 1.1).', nothing)
        self.assertIn('The ruling polynomial is 0.', nothing)
        limited = sentences(TWELVE, 1, max_rulings=20)
        self.assertIn('There are 233 such rulings, and only the first 20 are shown here.', limited)
        self.assertIn('There are 2,504,730,781,961 such rulings, and only the first one is shown here.',
                      sentences(plat(4, [1] * 60), 1, max_rulings=1))

    def test_sentences_for_links(self):
        for rho, shifts, part in ((0, None, 'maslov_shifts = [0, 0]'), (0, [1, 0], 'maslov_shifts = [1, 0]')):
            line = self.page(HOPF, rho, maslov_shifts=shifts).data['summary'][-1]
            self.assertIn('depend on the Maslov potentials of the components, and so do the rulings.', line)
            self.assertIn(part, line)
        ungraded = self.page(HOPF, 1).data
        self.assertIn('they do not change the rulings', ungraded['summary'][-1])
        self.assertIn('arXiv:1510.06071v1, Definition 2.11', ungraded['definition'])

    def test_nothing_from_outside(self):
        for pd, rho, given in PAGES:
            page = self.page(pd, rho, **given)
            self.assertNotRegex(page.source, r'\w:(//|\\\\)|@import|url\(|@@\w')
            self.assertFalse({'src', 'href', 'srcset', 'action'} & {
                name for element in page.elements for name in element['attributes']})
            self.assertNotIn('link', [element['tag'] for element in page.elements])
            self.assertIn("default-src 'none'", page.source)

    def test_title(self):
        plain = self.page(TREFOIL)
        self.assertEqual(plain.data['title'], 'Normal rulings of a plat')
        for title in ('</script><b>bold</b>', '', '<!-- <script>', '&lt;b&gt; "quoted" \'\\', '@@DATA@@ @@STRANDS@@'):
            with self.subTest(title=title):
                page = self.page(TREFOIL, title=title)
                self.assertEqual(page.data, {**plain.data, 'title': title})
                self.assertEqual([element['tag'] for element in page.elements],
                                 [element['tag'] for element in plain.elements])
                self.assertEqual(next(element['text'] for element in page.elements if element['tag'] == 'title'), title)

    def test_refused(self):
        """In all these cases nothing is written, and a file that is there stays as it is."""
        self.path.write_text('mine', encoding='utf-8')
        with_handle = plat(2, [], num_one_handle=1, num_strands_per_handle=[2])
        for error, message, pd, given in (
                (FileExistsError, '', TREFOIL, {}), (TypeError, 'title', TREFOIL, {'title': 3, 'overwrite': True}),
                (ValueError, 'rotation numbers', plat(4, [0, 1]), {'overwrite': True}),
                (ValueError, '1-handles', with_handle, {'overwrite': True}),
                (ValueError, 'max_rulings', TREFOIL, {'max_rulings': 0, 'overwrite': True}),
                (SweepLimitError, 'max_pairings', TREFOIL, {'max_pairings': 1, 'overwrite': True})):
            with self.subTest(message=message), self.assertRaisesRegex(error, message):
                save_rulings(self.path, pd, **given)
        wrong = replace(normal_rulings(TREFOIL), number=4)
        with mock.patch.object(ruling_pages, 'normal_rulings', return_value=wrong), self.assertRaises(RuntimeError):
            save_rulings(self.path, TREFOIL, overwrite=True)
        self.assertEqual(self.path.read_text(encoding='utf-8'), 'mine')
        self.assertEqual(save_rulings(str(self.path), TREFOIL, overwrite=True), self.path)
        self.assertNotIn(b'\r', self.path.read_bytes())
        self.assertEqual([file.name for file in self.path.parent.iterdir()], ['rulings.html'])

    def test_page_is_the_file(self):
        """rulings_page passes on every argument, and the page of docs/in_action is its page."""
        hopf = plat(4, [1, 1])
        for pd, given in ((TREFOIL, {'rho': 1, 'max_rulings': 2, 'title': 'A trefoil'}),
                          (hopf, {'maslov_shifts': [1, 0]})):
            save_rulings(self.path, pd, overwrite=True, **given)
            self.assertEqual(self.path.read_bytes(), rulings_page(pd, **given).encode())
        self.assertNotEqual(rulings_page(hopf), rulings_page(hopf, maslov_shifts=[1, 0]))
        with self.assertRaisesRegex(SweepLimitError, 'max_pairings = 1 '):
            rulings_page(TREFOIL, max_pairings=1)
        save_rulings(self.path, plat(6, [1, 1, 3, 3, 2, 2, 1, 3]), title='The normal rulings of m(8_21)',
                     overwrite=True)
        example = Path(__file__).parent.parent / 'docs' / 'in_action' / 'rulings.html'
        self.assertEqual(self.path.read_bytes(), example.read_bytes().replace(b'\r', b''))

    def test_missing_place(self):
        """A template that lacks a place or has one too many is noticed, for this page and for that of save_steps."""
        wrong = self.path.with_name('template.html')
        braids = Braid(2, (1, 1, 1)), Braid(2, (1, 1, 1))
        answer = compare_transverse_links(*braids)
        for module, write in ((ruling_pages, lambda: save_rulings(self.path, TREFOIL)),
                              (move_steps, lambda: save_steps(self.path, *braids, answer))):
            source = module.TEMPLATE.read_text(encoding='utf-8')
            sources = [source.replace(f'@@{name}@@', '') for name in ('CROSSINGS', 'FRONT') if f'@@{name}@@' in source]
            self.assertEqual(len(sources), 2 if module is ruling_pages else 1)
            for changed in (*sources, source + '@@FRONT@@', source + '@@OTHER@@'):
                wrong.write_text(changed, encoding='utf-8')
                with (mock.patch.object(module, 'TEMPLATE', wrong),
                      self.assertRaisesRegex(RuntimeError, 'has the places')):
                    write()
        self.assertFalse(self.path.exists())

    @unittest.skipUnless(NODE, "needs Node")
    def test_script(self):
        """The script of the page, run by Node on a stand-in for a browser (page_scripts/rulings.mjs)."""
        script = Path(__file__).parent / 'page_scripts' / 'rulings.mjs'

        def run(page, width):
            return subprocess.run([NODE, str(script)], capture_output=True, text=True, encoding='utf-8', timeout=60,
                                  input=json.dumps({'elements': page.elements, 'scripts': page.scripts,
                                                     'stageWidth': width}))

        pages = [self.page(pd, rho, title='</script><b>', **given) for pd, rho, given in PAGES]
        with ThreadPoolExecutor(3) as pool:
            for done in pool.map(run, pages, itertools.islice(itertools.cycle((5000, 700, 300)), len(pages))):
                self.assertEqual(done.returncode, 0, done.stderr[-3000:])


class TestDocstrings(unittest.TestCase):

    def test_examples(self):
        result = doctest.testmod(ruling_pages)
        self.assertGreater(result.attempted, 0)
        self.assertEqual(result.failed, 0)
