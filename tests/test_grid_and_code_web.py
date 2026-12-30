"""The grid of a link and the planar diagram code of a knot on the results page and in the JSON export.

Both have to be of the link on the page, with its copies, its reversed front and its orientations. The values in
REQUESTS come from PlatDiagram.to_grid and knot_diagrams.planar_diagram_code. TestTypedIntoTheForm checks the grids in a
second way: the form reads them and gives a link with the same tb, rot and linking numbers."""
import ast
import functools
import json
import random
import re
import unittest
from html import unescape
from unittest import mock

import legendrian_links as ll
from legendrian_links.knot_diagrams import planar_diagram_code
from legendrian_links.web import compute
from legendrian_links.web.app import APP, compare_rows
from legendrian_links.web.arguments import MAX_GRID_SIZE
from legendrian_links.web.compute import build_plat, compute_results, get_grid_context
from legendrian_links.web.export import to_csv, to_json, to_tex
from test_web_features import app_config, request_of

TREFOIL = 'n_strands=4&crossings=1,1,1'
TWO_CROSSINGS = 'n_strands=4&crossings=0,1'
UNKNOT = 'n_strands=2&crossings='
# The plat of a grid of size 5 that is typed into the form. Its own grid has size 6
FROM_GRID = ([4, 1, 2, 3, 5, 6], [3, 5, 6, 1, 2, 4],
             [[0, 3, 1, 4], [1, 8, 2, 9], [5, 10, 6, 11], [7, 2, 8, 3], [11, 6, 12, 7], [12, 10, 13, 9], [13, 5, 0, 4]])


def only_knots(n_components):
    return f'given only for knots, and this link has {n_components} components'


# X, O, and the code or the reason why there is none
REQUESTS = {
    TREFOIL: ([4, 3, 2, 1, 5], [1, 5, 4, 3, 2], [[1, 5, 2, 4], [3, 1, 4, 0], [5, 3, 0, 2]]),
    f'{TREFOIL}&orientation_flips=true': ([1, 5, 4, 3, 2], [4, 3, 2, 1, 5],
                                          [[0, 4, 1, 3], [2, 0, 3, 5], [4, 2, 5, 1]]),
    TWO_CROSSINGS: ([1, 3, 4, 2], [2, 4, 1, 3], [[0, 0, 1, 3], [1, 2, 2, 3]]),
    f'{TWO_CROSSINGS}&reverse_front=true': ([3, 1, 4, 2], [1, 4, 2, 3], [[2, 1, 3, 2], [3, 1, 0, 0]]),
    'link=m3_1&n_copy=2': ([7, 8, 5, 6, 3, 4, 1, 2, 9, 10], [1, 2, 9, 10, 7, 8, 5, 6, 3, 4], only_knots(2)),
    'link=polyfillable': ([5, 3, 4, 2, 1, 6, 7], [1, 6, 7, 5, 3, 2, 4], only_knots(2)),
    'grid_x=1,2,3,4,5&grid_o=4,5,1,2,3': FROM_GRID,
    UNKNOT: ([1, 2], [2, 1], []),
}


@functools.cache
def drawn(query):
    """The Outcome of a page that only draws the link."""
    outcome = compute_results(request_of(f'{query}&lazy_disks=true'))
    assert outcome.status == 'ok', outcome.message
    return outcome


def folded_part(html):
    """The closed part of a page with the grid and the code."""
    parts = re.findall(r'<details class="grid-and-code">(.*?)</details>', html, re.DOTALL)
    assert len(parts) == 1, len(parts)
    return parts[0]


def boxes(html):
    """What the copy buttons in this part of a page copy, by the name in front of the button: the text of the box that
    the button names."""
    part = folded_part(html)
    texts = dict(re.findall(r'<pre class="code long" id="([^"]+)"[^>]*>(.*?)</pre>', part, re.DOTALL))
    buttons = re.findall(r'<p id="[^"]+">([^<]+) <button [^>]*data-copy-from="([^"]+)"', part)
    assert len(buttons) == len(texts) == part.count('<button'), (buttons, texts)
    return {name: unescape(texts[box].replace('<wbr>', '')) for name, box in buttons}


def exported(outcome):
    """The grid and the planar diagram code in the JSON export."""
    data = json.loads(to_json(outcome.data))
    return data['grid'], data['planar_diagram_code']


def commas(rows):
    return ','.join(map(str, rows))


class TestValues(unittest.TestCase):

    def check(self, query, x, o, code):
        """The page and the export of a request. code is the code, or the reason why there is none."""
        outcome = drawn(query)
        grid, entry = exported(outcome)
        self.assertEqual(grid, {'x': x, 'o': o, 'reason': None})
        shown = {'Row of the X in each column': commas(x), 'Row of the O in each column': commas(o)}
        if isinstance(code, str):
            self.assertEqual(entry, {'code': None, 'reason': code})
            self.assertIn(f'<p>{code.capitalize()}.</p>', folded_part(outcome.html))
        else:
            self.assertEqual(entry, {'code': code, 'reason': None})
            shown['One entry for each front crossing'] = str(code)
        self.assertEqual(boxes(outcome.html), shown)

    def test_requests(self):
        for query, values in REQUESTS.items():
            with self.subTest(query=query):
                self.check(query, *values)

    def test_three_components(self):
        outcome = drawn('link=m3_1&n_copy=3')
        reason = 'given only for knots, and this link has 3 components'
        grid, entry = exported(outcome)
        self.assertEqual(entry, {'code': None, 'reason': reason})
        self.assertEqual(len(grid['x']), 15)
        self.assertIn(f'<p>{reason.capitalize()}.</p>', folded_part(outcome.html))

    def test_one_handles(self):
        """Neither exists. The first one has several components too, and the reason is still the 1-handles."""
        for query, n_components in ((f'{TREFOIL}&num_strands_per_handle=2', 2),
                                    ('n_strands=2&num_strands_per_handle=2&crossings=0', 1)):
            with self.subTest(query=query):
                outcome = drawn(query)
                self.assertEqual(len(outcome.data['diagram']['components']), n_components)
                self.assertEqual(exported(outcome), (
                    {'x': None, 'o': None, 'reason': 'given only for links without 1-handles'},
                    {'code': None, 'reason': 'given only for knots without 1-handles'}))
                self.assertEqual(boxes(outcome.html), {})
                self.assertIn('<p>Given only for links without 1-handles.</p>', folded_part(outcome.html))
                self.assertIn('<p>Given only for knots without 1-handles.</p>', folded_part(outcome.html))

    def test_grid_that_the_plat_was_made_from(self):
        """The web app does not keep pd.grid_diagram, so this calls the function itself. The second grid is the first
        with X and O swapped, and both give the same plat."""
        first, second = [1, 2, 3, 4, 5], [4, 5, 1, 2, 3]
        for x, o, rot in ((first, second, 1), (second, first, -1)):
            with self.subTest(x=x):
                pd = ll.PlatDiagram.from_grid(X=x, O=o)
                self.assertEqual((pd.grid_diagram.to_xo(), pd.grid_diagram.rot()), ((x, o), [rot]))
                self.assertEqual(len(planar_diagram_code(pd.grid_diagram)), 3)
                self.assertEqual([knot['rot'] for knot in pd.knots], [1])
                self.assertEqual(get_grid_context(pd), {
                    'grid': {'x': FROM_GRID[0], 'o': FROM_GRID[1], 'reason': None},
                    'planar_diagram_code': {'code': FROM_GRID[2], 'reason': None}})

    def test_499_crossings(self):
        outcome = drawn(f"n_strands=4&crossings={commas([1] * 499)}")
        grid, entry = exported(outcome)
        for rows in (grid['x'], grid['o']):
            self.assertEqual(sorted(rows), list(range(1, 502)))
        self.assertEqual(len(entry['code']), 499)
        self.assertEqual(sorted(arc for crossing in entry['code'] for arc in crossing), sorted([*range(998)] * 2))
        shown = boxes(outcome.html)
        self.assertEqual(shown['Row of the X in each column'], commas(grid['x']))
        self.assertEqual(shown['Row of the O in each column'], commas(grid['o']))
        self.assertEqual(ast.literal_eval(shown['One entry for each front crossing']), entry['code'])


class TestTypedIntoTheForm(unittest.TestCase):

    @staticmethod
    def invariants(pd):
        """tb and rot of each component, and the linking numbers."""
        n = len(pd.knots)
        return ([(knot['tb'], knot['rot']) for knot in pd.knots],
                [pd.linking_matrix[i, j] for i in range(n) for j in range(i)])

    def typed(self, query):
        """The plat of a page, and the plat of the form with the exported grid; None for a grid the form refuses."""
        grid, _ = exported(drawn(query))
        if len(grid['x']) > MAX_GRID_SIZE:
            return None
        arguments = f"grid_x={commas(grid['x'])}&grid_o={commas(grid['o'])}&lazy_disks=true"
        return build_plat(request_of(f'{query}&lazy_disks=true')), build_plat(request_of(arguments))

    def test_random_links(self):
        rng = random.Random(5)
        knots = links = 0
        while knots < 20 or links < 20:
            n_strands = rng.choice((2, 4, 6))
            crossings = [rng.randrange(n_strands - 1) for _ in range(rng.randrange(9))]
            query = (f'n_strands={n_strands}&crossings={commas(crossings)}&n_copy={rng.choice((1, 1, 2))}'
                     f"&reverse_front={rng.choice(('true', 'false'))}")
            plats = self.typed(query)
            if plats is None:
                continue
            with self.subTest(query=query):
                page, form = map(self.invariants, plats)
                self.assertEqual(form, page)
                if len(page[0]) > 1:
                    links += 1
                    continue
                knots += 1
                # The form chooses the orientation itself, so it does not keep the other one
                (((tb, rot),), _), form = map(self.invariants, self.typed(f'{query}&orientation_flips=true'))
                self.assertEqual(form, ([(tb, -rot)], []))


class TestPage(unittest.TestCase):

    def test_place(self):
        """Closed, in the section of the diagram, between the line under its title and the drawing."""
        html = drawn(TREFOIL).html
        places = [html.index(text) for text in (
            '<section id="diagram">', 'Lagrangian resolution of the plat with', '<details class="grid-and-code">',
            '<summary>Grid and planar diagram code</summary>', '</section>\n<div class="drawing">')]
        self.assertEqual(places, sorted(places))
        self.assertNotRegex(folded_part(html), r'\bPD\b')

    def test_sentences(self):
        reads = ('SnapPy reads this code as it is, and KnotTheory counts the arcs from 1 and writes each crossing as '
                 'X[...].')
        empty = 'The knot has no crossings, so the code is empty.'
        for query, sentence, other in ((TREFOIL, reads, empty), (UNKNOT, empty, reads)):
            with self.subTest(query=query):
                self.assertIn(sentence, folded_part(drawn(query).html))
                self.assertNotIn(other, folded_part(drawn(query).html))

    def test_limit_of_the_form(self):
        for limit in (MAX_GRID_SIZE, 7):
            with self.subTest(limit=limit), mock.patch.object(compute, 'MAX_GRID_SIZE', limit):
                html = compute_results(request_of(TREFOIL)).html
                self.assertIn(f'The form takes this grid back up to size {limit}, ', folded_part(html))

    def test_link_to_the_section_leaves_it_closed(self):
        """The links to the sections open the first folded part of a section, but not this one."""
        with APP.test_client().get('/static/app.js') as response:
            script = response.get_data(as_text=True)
        self.assertIn("'details:not([open], .grid-and-code)'", script)


class TestOtherPages(unittest.TestCase):

    def test_export_address(self):
        with app_config(COMPUTE_WAIT=600):
            data = json.loads(APP.test_client().get(f'/export.json?{TREFOIL}').data)
        x, o, code = REQUESTS[TREFOIL]
        self.assertEqual(data['grid'], {'x': x, 'o': o, 'reason': None})
        self.assertEqual(data['planar_diagram_code'], {'code': code, 'reason': None})

    def test_compare(self):
        """Both depend on the diagram, so they are neither compared nor shown for reference."""
        rows = compare_rows(drawn(TREFOIL).data, drawn(UNKNOT).data)
        self.assertEqual([row['name'] for row in rows], ['components', 'tb, |rot|', 'Alexander polynomial'])

    def test_the_rest_does_not_read_them(self):
        request = request_of(f'{TREFOIL}&auto_dgas=lch&rulings=true')
        data = compute_results(request).data
        without = {key: value for key, value in data.items() if key not in ('grid', 'planar_diagram_code')}
        self.assertEqual(len(without), len(data) - 2)
        for function in (to_csv, to_tex, compute.comparable_invariants, compute.comparison_keys,
                         compute.diagram_dependent_values, compute.truncated_invariants, compute.classical_invariants,
                         functools.partial(compute.search_text, request)):
            with self.subTest(function=function):
                self.assertEqual(function(data), function(without))


if __name__ == '__main__':
    unittest.main()
