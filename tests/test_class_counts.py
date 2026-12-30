"""The numbers of homotopy classes of augmentations in the web app: the table on the results page, the row of /compare
and the exports (algebra/homotopy.py, homotopy_class_counts; Ng-Rutherford-Shende-Sivek, arXiv:1511.06724v1,
Proposition 7 and Corollary 11)."""
import contextlib
import copy
import csv
import functools
import io
import json
import random
import re
import time
import unittest
from collections import Counter
from html import unescape
from unittest import mock
from urllib.parse import urlencode

import sympy

import legendrian_links as ll
from legendrian_links.algebra import DGA, homotopy
from legendrian_links.web.app import APP, compare_rows
from legendrian_links.web.compute import (
    ALEXANDER,
    build_plat,
    classical_invariants,
    comparable_invariants,
    compute_results,
    diagram_dependent_values,
    get_template_context,
    results_data,
)
from legendrian_links.web.export import python_code, to_csv
from test_aug_invariants import M9_45_GRID
from test_web_features import app_config, request_of

GRID = 'grid_x=5,4,3,2,1&grid_o=2,1,5,4,3'
# m(9_45) #2 of test_homotopy.py, and its Legendrian mirror
M9_45 = 'n_strands=6&crossings=1,2,0,3,4,2,3,1,2,2,0,4,1,3,1,0,2,1,3,1'
M9_45_MIRROR = 'n_strands=6&crossings=3,2,4,1,0,2,1,3,2,2,4,0,3,1,3,4,2,3,1,3'
SMALL, LARGE = 'q + 2', 'q**2 + 2*q + 2 + 1/q + q**(-2)'
# (knot, p, {linearized polynomial: (augmentations, homotopy classes)}). The values over F_2 also come from code that
# shares nothing with this package. The 3 + 2 classes of m(9_45) are the "5 augmentations", no two of them equivalent,
# of arXiv:1511.06724v1, introduction
KNOTS = [
    ('link=m3_1', 2, {SMALL: (5, 5)}),
    ('link=m3_1', 3, {SMALL: (10, 10)}),
    (GRID, 2, {SMALL: (10, 5)}),
    (GRID, 3, {SMALL: (30, 10)}),
    ('link=m8_21', 2, {SMALL: (12, 6), '2*q + 4 + 1/q': (4, 4)}),
    ('link=m8_21', 3, {SMALL: (42, 14), '2*q + 4 + 1/q': (9, 9)}),
    ('link=4_1', 2, {'2*q + 1/q': (2, 1)}),
    ('link=K9_46', 2, {'q': (8, 2)}),
    ('link=K10_140_1', 2, {'q': (2, 1)}),
    ('link=K14n15581', 2, {'q': (8, 1), 'q**2 + 2*q + 1/q + q**(-2)': (8, 1)}),
    ('link=K13n3158&lin_only=true', 2, {'q': (128, 1), '2*q + 2 + 1/q': (320, 5)}),
    (M9_45, 2, {SMALL: (12, 3), LARGE: (8, 2)}),
    (M9_45, 3, {SMALL: (63, 7), LARGE: (27, 3)}),
]
# Diagrams for which the numbers are not defined, or not complete
WITHOUT_NUMBERS = {
    'links': ['link=polyfillable', 'link=m3_1&n_copy=2&lin_only=true'],
    '1-handles': ['n_strands=4&crossings=1,2,0,1&num_strands_per_handle=2',
                  'n_strands=2&crossings=0&num_strands_per_handle=2'],
    'aug_fill_na': ['link=m8_21&aug_fill_na=0', 'link=m8_21&aug_fill_na=0&coeff_mod=3', 'link=m3_1&aug_fill_na=0'],
}
# Knots without augmentations; the second has rotation number 1
NO_AUGMENTATIONS = ['link=m10_132_v', 'n_strands=4&crossings=1,2,0,0,1,1']
# The row of /compare
CLASSES = 'LCH over Z/2: homotopy classes by linearized polynomial'
NOT_SHOWN = 'The numbers of homotopy classes are not shown, because aug_fill_na leaves out some'


@functools.cache
def computed(query):
    """The Outcome of a results page."""
    return compute_results(request_of(query))


@functools.cache
def summary(query):
    """The summary of a results page, without the page."""
    req = request_of(query)
    return results_data(req, get_template_context(build_plat(req)))


def lch(query, p=2):
    """A query with its LCH over Z/p."""
    return f'{query}&auto_dgas=lch&coeff_mod={p}'


def lch_entry(query, p=2):
    """The LCH DGA in the JSON export of a query."""
    [dga] = summary(lch(query, p))['dgas']
    return dga


def table_of(html):
    """The rows of the table of homotopy classes on a results page, as text, or None without the table."""
    match = re.search(r'<table class="class-counts.*?</table>', html, re.DOTALL)
    if not match:
        return None
    rows = [re.findall(r'<t[dh].*?>(.*?)</t[dh]>', row, re.DOTALL) for row in match[0].split('</tr>')[:-1]]
    return [[unescape(re.sub(r'<.*?>', '', cell)) for cell in row] for row in rows]


def written(polynomial):
    """A polynomial as the page writes it, without its tags."""
    return re.sub(r'\*\*\(?(-?\d+)\)?', r'\1', polynomial).replace('*', '')


@functools.cache
def random_knots():
    """30 different plats of knots with an augmentation, with 4 or 6 strands and 5 to 9 crossings."""
    rng = random.Random(20261229)
    found: list[str] = []
    while len(found) < 30:
        n_strands = rng.choice((4, 6))
        crossings = [rng.randrange(n_strands - 1) for _ in range(rng.randint(5, 9))]
        query = f"n_strands={n_strands}&crossings={','.join(map(str, crossings))}&lin_only=true"
        knots = ll.PlatDiagram(n_strands, crossings, lazy_disks=True, lazy_lch=True, lazy_rsft=True).knots
        if query not in found and len(knots) == 1 and not knots[0]['rot'] and lch_entry(query)['n_augs']:
            found.append(query)
    return found


class TestResultsPage(unittest.TestCase):

    def test_values(self):
        """The numbers in the JSON and on the page, in the order of the line Linearized."""
        for query, p, expected in KNOTS:
            with self.subTest(query=query, p=p):
                outcome = computed(lch(query, p))
                self.assertEqual(outcome.status, 'ok', outcome.message)
                [dga] = outcome.data['dgas']
                rows = dga['homotopy_classes']
                self.assertEqual({row['polynomial']: (row['n_augs'], row['n_classes']) for row in rows}, expected)
                self.assertEqual([row['polynomial'] for row in rows], dga['lin_polys'])
                self.assertEqual(dga['n_augs'], sum(n_augs for n_augs, _ in expected.values()))
                html = outcome.html
                self.assertEqual(table_of(html), [['Linearized polynomial', 'Augmentations', 'Homotopy classes']] + [
                    [written(row['polynomial']), str(row['n_augs']), str(row['n_classes'])] for row in rows])
                self.assertIn('docs/augmentations.md#homotopy-of-augmentations"', html)
                self.assertIn('The numbers of homotopy classes do not depend on the diagram', html)
                self.assertNotIn(NOT_SHOWN, html)

    def test_all_augmentations_listed_with_aug_fill_na(self):
        dga = lch_entry('link=m5_2_1&aug_fill_na=0')
        self.assertEqual(dga['homotopy_classes'],
                         [{'polynomial': 'q**2 + q + q**(-2)', 'n_augs': 1, 'n_classes': 1}])
        self.assertIsNotNone(table_of(computed(lch('link=m5_2_1&aug_fill_na=0')).html))

    def test_no_numbers(self):
        for kind, queries in WITHOUT_NUMBERS.items():
            for query in queries:
                with self.subTest(query=query):
                    p = 3 if 'coeff_mod=3' in query else 2
                    query = query.replace('&coeff_mod=3', '')
                    dga = lch_entry(query, p)
                    self.assertIn('homotopy_classes', dga)
                    self.assertIsNone(dga['homotopy_classes'])
                    html = computed(lch(query, p)).html
                    self.assertIsNone(table_of(html))
                    self.assertEqual(NOT_SHOWN in html, kind == 'aug_fill_na')
        # This knot with a 1-handle has augmentations, so a table could be there
        self.assertEqual(lch_entry(WITHOUT_NUMBERS['1-handles'][0])['n_augs'], 2)

    def test_knots_without_augmentations(self):
        """An empty list, and no table."""
        for query in NO_AUGMENTATIONS:
            for p in (2, 3):
                self.assertEqual(lch_entry(query, p)['homotopy_classes'], [])
                html = computed(lch(query, p)).html
                self.assertIsNone(table_of(html))
                self.assertNotIn(NOT_SHOWN, html)

    def test_other_dgas(self):
        """RSFT, and the signs of LCH alone, have no entry."""
        for query in ('link=m3_1&auto_dgas=rsft', 'link=m3_1&auto_dgas=rsft&aug_fill_na=0', 'link=m3_1&lch_signs=true'):
            outcome = computed(query)
            self.assertEqual(outcome.status, 'ok')
            self.assertNotIn('homotopy_classes', outcome.data['dgas'][0])
            self.assertIsNone(table_of(outcome.html))
            self.assertNotIn(NOT_SHOWN, outcome.html)

    def test_against_homotopies(self):
        """The classes that the search for homotopies between pairs finds, by polynomial."""
        divided = 0
        for query in [*random_knots(), 'link=m8_21', M9_45]:
            for p in (2, 3):
                with self.subTest(query=query, p=p):
                    dga = build_plat(request_of(lch(query, p))).lch_dga
                    classes = homotopy.homotopy_classes(dga, dga.augmentations, method='pairs')
                    self.assertEqual(
                        {row['polynomial']: row['n_classes'] for row in lch_entry(query, p)['homotopy_classes']},
                        Counter(str(dga.bilin_polys[members[0], members[0]]) for members in classes))
                    divided += len(classes) < len(dga.augmentations)
        self.assertGreater(divided, 30)

    def test_the_polynomials_are_not_computed_again(self):
        """homotopy_class_counts gives the same from the polynomials of the web app's DGA, without computing one, and
        without them."""
        for query, p, expected in KNOTS:
            with self.subTest(query=query, p=p):
                dga = build_plat(request_of(lch(query, p))).lch_dga
                expected = {sympy.sympify(poly): classes for poly, (_, classes) in expected.items()}
                with mock.patch.object(DGA, 'linearized_poincare_counts', side_effect=AssertionError), \
                        mock.patch.object(DGA, 'bilin_poincare_poly', side_effect=AssertionError):
                    self.assertEqual(homotopy.homotopy_class_counts(dga), expected)
                dga.bilin_polys = {}
                self.assertEqual(homotopy.homotopy_class_counts(dga), expected)

    def test_time(self):
        """5,461 augmentations, as many classes."""
        crossings = ','.join('1' * 13)
        dga = build_plat(request_of(lch(f'n_strands=4&crossings={crossings}&lin_only=true'))).lch_dga
        start = time.perf_counter()
        counts = homotopy.homotopy_class_counts(dga)
        self.assertLess(time.perf_counter() - start, 1)
        self.assertEqual(counts, {sympy.sympify('q + 12'): 5461})

    def test_an_inexact_division_fails(self):
        """Then the list of augmentations is wrong, so there is no page, and nothing is saved."""
        def wrong_size(gradings, homology):
            return 1

        with mock.patch.object(homotopy, 'rank_to_degree_minus_one', wrong_size), \
                mock.patch('legendrian_links.web.jobs.run_with_timeout', lambda f, req, *_, **__: f(req)), app_config():
            response = APP.test_client().get('/?' + lch('link=m3_1'))
            self.assertEqual(response.status_code, 500)
            self.assertIn('not a multiple of the size', unescape(response.get_data(as_text=True)))
            self.assertEqual(APP.config['STORE'].count(APP.config['CODE_FINGERPRINT']), 0)

    def test_export_json(self):
        with app_config():
            data = json.loads(APP.test_client().get('/export.json?' + lch('link=K9_46')).get_data(as_text=True))
        self.assertEqual(data['dgas'][0]['homotopy_classes'], [{'polynomial': 'q', 'n_augs': 8, 'n_classes': 2}])


class TestCompare(unittest.TestCase):

    def compared(self, a, b):
        """The names of the rows of /compare that differ, the values {name: (first, second)} of all rows, and the
        page."""
        with mock.patch('legendrian_links.web.jobs.run_with_timeout', lambda f, req, *_, **__: f(req)), app_config():
            response = APP.test_client().get('/compare?' + urlencode({'a': a, 'b': b}))
        self.assertEqual(response.status_code, 200)
        html = response.get_data(as_text=True)
        table = re.search(r'<table class="compare">.*?</table>', html, re.DOTALL)[0]
        rows = {}
        for row in table.split('</tr>')[1:-1]:
            name, *values = [unescape(re.sub(r'<.*?>', '', cell)) for cell in re.findall(r'<td.*?>(.*?)</td>', row)]
            rows[name] = tuple(values)
        return re.findall(r'<tr class="differ">\s*<td>(.*?)</td>', table), rows, html

    def test_only_the_numbers_of_classes_differ(self):
        """Different smooth knots, with the same linearized polynomials. Besides the numbers, only their Alexander
        polynomials differ."""
        for first, second, values in (
                ('K9_46', 'K10_140_1', ('2 with q', '1 with q')),
                ('K13n3158', 'K14n21563', ('5 with 2q + 2 + 1/q, 1 with q', '3 with 2q + 2 + 1/q, 1 with q'))):
            with self.subTest(first=first, second=second):
                differ, rows, html = self.compared(*(f'link={name}&auto_dgas=lch&lin_only=true'
                                                     for name in (first, second)))
                self.assertEqual(differ, [ALEXANDER, CLASSES])
                self.assertEqual(rows[CLASSES], values)
                self.assertIn('not Legendrian isotopic', html)

    def test_diagrams_of_one_knot(self):
        """Two trefoils with 5 and 10 augmentations."""
        differ, rows, html = self.compared(lch('link=m3_1'), lch(GRID))
        self.assertEqual(differ, [])
        self.assertEqual(rows[CLASSES], ('5 with q + 2', '5 with q + 2'))
        self.assertNotIn('not Legendrian isotopic', html)

    def test_legendrian_mirror(self):
        """m(9_45) #2 and its mirror are different, but no invariant of this page shows it."""
        differ, rows, html = self.compared(lch(M9_45), lch(M9_45_MIRROR))
        self.assertEqual(differ, [])
        self.assertEqual(rows[CLASSES], ('3 with q + 2, 2 with q2 + 2q + 2 + 1/q + q-2',) * 2)
        self.assertEqual(comparable_invariants(summary(lch(M9_45)))[CLASSES],
                         '3 with q + 2, 2 with q**2 + 2*q + 2 + 1/q + q**(-2)')
        self.assertNotIn('not Legendrian isotopic', html)
        self.assertIn('/moves?', html)

    def test_cyclic_permutations_of_a_grid(self):
        """The five diagrams of test_aug_invariants.TestDistinguishingValue.test_grid_cyclic_permutations."""
        n, n_augs = len(M9_45_GRID[0]), []
        for columns, rows in ((0, 0), (2, 0), (0, 3), (1, 1), (3, 2)):
            x, o = ([(v - 1 + rows) % n + 1 for v in letters[columns:] + letters[:columns]] for letters in M9_45_GRID)
            query = f"grid_x={','.join(map(str, x))}&grid_o={','.join(map(str, o))}&lin_only=true"
            n_augs.append(lch_entry(query)['n_augs'])
            self.assertEqual(comparable_invariants(summary(lch(query)))[CLASSES],
                             '3 with q + 2, 2 with q**2 + 2*q + 2 + 1/q + q**(-2)')
        self.assertEqual(n_augs, [20, 40, 160, 160, 80])

    def test_other_orientations_and_reversed_fronts(self):
        for query in random_knots():
            for p in (2, 3):
                data = summary(lch(query, p))
                for option in ('reverse_front=true', 'orientation_flips=true'):
                    with self.subTest(query=query, p=p, option=option):
                        rows = compare_rows(data, summary(lch(f'{query}&{option}', p)))
                        self.assertIn(CLASSES.replace('Z/2', f'Z/{p}'), [row['name'] for row in rows])
                        self.assertEqual([row for row in rows if row['differ']], [])

    def test_order_of_the_rows(self):
        """The value does not depend on the order of the polynomials."""
        data = summary(lch('link=m8_21'))
        turned = copy.deepcopy(data)
        turned['dgas'][0]['homotopy_classes'].reverse()
        for summary_ in (data, turned):
            self.assertEqual(comparable_invariants(summary_)[CLASSES], '4 with 2*q + 4 + 1/q, 6 with q + 2')

    def test_options_are_not_in_the_name(self):
        """lin_only and spec_poly do not change the numbers, so the rows are compared."""
        plain = comparable_invariants(summary(lch('link=m8_21')))[CLASSES]
        for option in ('lin_only=true', 'spec_poly=true'):
            self.assertEqual(comparable_invariants(summary(lch(f'link=m8_21&{option}')))[CLASSES], plain)

    def test_different_p(self):
        """Two rows, each with a value on one side, and no difference."""
        differ, rows, _ = self.compared(lch('link=m3_1'), lch('link=m3_1', 3))
        self.assertEqual(differ, [])
        self.assertEqual(rows[CLASSES], ('5 with q + 2', 'not computed'))
        self.assertEqual(rows[CLASSES.replace('Z/2', 'Z/3')], ('not computed', '10 with q + 2'))

    def test_no_numbers(self):
        for queries in WITHOUT_NUMBERS.values():
            for query in queries:
                with self.subTest(query=query):
                    data = summary(query + '&auto_dgas=lch')
                    self.assertFalse([name for name in (*comparable_invariants(data), *diagram_dependent_values(data))
                                      if 'homotopy classes' in name])

    def test_aug_fill_na_on_one_side(self):
        differ, rows, _ = self.compared(lch('link=m8_21'), lch('link=m8_21&aug_fill_na=0'))
        self.assertEqual(differ, [])
        self.assertEqual(rows[CLASSES], ('4 with 2q + 4 + 1/q, 6 with q + 2', 'not computed'))

    def test_knots_without_augmentations(self):
        for query in NO_AUGMENTATIONS:
            self.assertEqual(comparable_invariants(summary(lch(query)))[CLASSES], 'none')

    def test_data_without_the_entry(self):
        """Then there is no row, also for a knot without augmentations."""
        for query in ('link=m8_21', *NO_AUGMENTATIONS):
            data = copy.deepcopy(summary(lch(query)))
            del data['dgas'][0]['homotopy_classes']
            self.assertNotIn(CLASSES, comparable_invariants(data))
            self.assertFalse(any(row['differ'] for row in compare_rows(data, summary(lch(query)))))

    def test_similar(self):
        """A second diagram of the trefoil finds the first. K10_140_1 does not find K9_46, which has the same tb, |rot|
        and polynomials, but another number of classes."""
        for first, second, found in (('link=m3_1', GRID, True), ('link=K9_46', 'link=K10_140_1', False)):
            queries = [lch(f'{query}&lin_only=true') for query in (first, second)]
            self.assertEqual(*(classical_invariants(summary(query)) for query in queries))
            with (mock.patch('legendrian_links.web.jobs.run_with_timeout', lambda f, req, *_, **__: f(req)),
                  app_config()):
                _, html = (APP.test_client().get('/similar?' + query).get_data(as_text=True) for query in queries)
            self.assertIn(CLASSES, unescape(html))
            self.assertEqual('agreeing on' in html, found)


class TestExports(unittest.TestCase):

    def test_csv(self):
        """One row for each polynomial, and none without numbers."""
        def rows(query, p=2):
            table = csv.reader(io.StringIO(to_csv(summary(lch(query, p)))))
            return [row for row in table if 'homotopy classes' in row[0]]

        self.assertEqual(rows('link=m8_21'), [['LCH homotopy classes', '2*q + 4 + 1/q', '', '4'],
                                              ['LCH homotopy classes', 'q + 2', '', '6']])
        self.assertEqual(rows('link=m3_1', 3), [['LCH mod 3 homotopy classes', 'q + 2', '', '10']])
        for query in ('link=polyfillable', 'link=m8_21&aug_fill_na=0', *NO_AUGMENTATIONS):
            self.assertEqual(rows(query), [])

    def output(self, query):
        """What the printed Python code prints when it runs."""
        with contextlib.redirect_stdout(io.StringIO()) as out:
            exec(python_code(request_of(query)), {})
        return out.getvalue()

    def test_python_code(self):
        """The code runs, and prints the numbers when they exist. Only it can see how many components there are."""
        text = 'homotopy classes of augmentations by linearized polynomial:'
        self.assertIn(f'{text} {{q + 2: 5}}\n', self.output(lch(GRID)))
        self.assertIn(f'{text} {{q + 2: 10}}\n', self.output(lch('link=m3_1', 3)))
        for query in (*WITHOUT_NUMBERS['links'], *NO_AUGMENTATIONS):
            code = python_code(request_of(lch(query)))
            self.assertIn('homotopy_class_counts', code)
            printed = self.output(lch(query))
            self.assertIn(' augmentations\n', printed)
            self.assertNotIn(text, printed)
        for query in (*WITHOUT_NUMBERS['1-handles'], 'link=m8_21&aug_fill_na=0', 'link=m5_2_1&aug_fill_na=0'):
            self.assertNotIn('homotopy_class_counts', python_code(request_of(lch(query))))
        self.assertIn(' augmentations\n', self.output(lch(WITHOUT_NUMBERS['1-handles'][0])))


if __name__ == '__main__':
    unittest.main()
