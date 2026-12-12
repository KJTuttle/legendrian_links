"""Grid diagrams as input: GridDiagram.from_xo and to_xo, PlatDiagram.from_grid, and the web app's grid arguments.

The X-O data are from the Chongchitmate-Ng atlas of Legendrian knots (sites.math.duke.edu/~ng/atlas/, file
XO Permutation.tex, March 2024), with the (tb, r) printed in the atlas (the atlas chooses r >= 0).
"""
import doctest
import unittest

from legendrian_links import PlatDiagram, atlas
from legendrian_links.grid_diagrams import GridDiagram, jones_polynomial_plat
from legendrian_links.web.app import APP

# name: (X, O, atlas (tb, r))
ATLAS_KNOTS = {
    '3_1 #1': ([5, 1, 2, 3, 4], [2, 3, 4, 5, 1], (-6, 1)),
    'm(3_1) #1': ([5, 4, 3, 2, 1], [2, 1, 5, 4, 3], (1, 0)),
    '4_1 #1': ([6, 1, 4, 5, 3, 2], [3, 5, 6, 2, 1, 4], (-3, 0)),
    'm(7_2) #4': ([6, 4, 9, 8, 2, 7, 1, 5, 3], [9, 8, 7, 5, 6, 3, 4, 2, 1], (1, 0)),
    '10_132 #1': ([3, 8, 2, 9, 4, 7, 5, 6, 1], [9, 1, 7, 6, 8, 3, 2, 4, 5], (-8, 1)),
    'm(10_132) #1': ([6, 2, 9, 8, 4, 5, 3, 7, 1], [9, 8, 7, 3, 1, 2, 6, 4, 5], (-1, 0)),
    '12n_591 #3': ([8, 7, 3, 11, 10, 2, 1, 9, 6, 5, 4], [11, 10, 9, 6, 5, 8, 7, 4, 3, 2, 1], (5, 0)),
    'm(15n_41185) #1': ([4, 5, 6, 7, 8, 9, 1, 2, 3], [9, 1, 2, 3, 4, 5, 6, 7, 8], (-20, 1)),
}


def vertex_sets(g):
    return {frozenset(comp) for comp in g.components}


class TestFromXO(unittest.TestCase):

    def test_docstring_examples(self):
        failures, _ = doctest.testmod(__import__('legendrian_links.grid_diagrams', fromlist=['x']))
        self.assertEqual(failures, 0)

    def test_atlas_knots_have_the_atlas_tb_and_r(self):
        for name, (X, O, (tb, r)) in ATLAS_KNOTS.items():
            g = GridDiagram.from_xo(X, O)
            self.assertEqual(len(g.components), 1, name)
            self.assertEqual((g.tb()[0], abs(g.rot()[0])), (tb, r), name)
            self.assertEqual(g.to_xo(), (X, O), name)

    def test_figure_eight_jones_polynomial(self):
        X, O, _ = ATLAS_KNOTS['4_1 #1']
        n, word, _ = GridDiagram.from_xo(X, O).to_plat()
        self.assertEqual(jones_polynomial_plat(n, word), {-2: 1, -1: -1, 0: 1, 1: -1, 2: 1})

    def test_zero_based_rows_from_the_top(self):
        X, O, _ = ATLAS_KNOTS['m(7_2) #4']
        n = len(X)
        g = GridDiagram.from_xo(X, O)
        h = GridDiagram.from_xo([n - x for x in X], [n - o for o in O], one_based=False, rows_from_bottom=False)
        self.assertEqual(g.components, h.components)
        self.assertEqual(h.to_xo(one_based=False, rows_from_bottom=False), ([n - x for x in X], [n - o for o in O]))

    def test_link_atlas_grids_round_trip(self):
        """Every grid of the atlas of two-component links survives to_xo then from_xo, and keeps its tb."""
        for name, e in atlas.ATLAS_LINKS.items():
            g = GridDiagram(e['grid'])
            h = GridDiagram.from_xo(*g.to_xo())
            self.assertEqual(vertex_sets(g), vertex_sets(h), name)
            self.assertEqual(sorted(g.tb()), sorted(h.tb()), name)

    def test_bad_xo_is_rejected(self):
        for X, O in [([1, 2, 3], [2, 3]), ([1, 1, 2], [2, 3, 1]), ([1, 2, 3], [1, 3, 2]), ([0, 1], [1, 0])]:
            with self.assertRaises(ValueError, msg=(X, O)):
                GridDiagram.from_xo(X, O)


class TestPlatDiagramFromGrid(unittest.TestCase):

    def test_xo_input(self):
        X, O, (tb, r) = ATLAS_KNOTS['m(3_1) #1']
        pd = PlatDiagram.from_grid(X=X, O=O)
        self.assertEqual((pd.n_strands, pd.front_crossings), (4, [1, 2, 0, 2, 0, 2, 1]))
        self.assertEqual([(k['tb'], abs(k['rot'])) for k in pd.knots], [(tb, r)])
        self.assertEqual(pd.grid_diagram.to_xo(), (X, O))

    def test_vertex_input_matches_the_stored_atlas_plats(self):
        for name in ['L2a1_1', 'm(L4a1)_1', 'L6a3_2']:
            e = atlas.ATLAS_LINKS[name]
            pd = PlatDiagram.from_grid(grid=e['grid'])
            self.assertEqual((pd.n_strands, pd.front_crossings), (e['n_strands'], e['front_crossings']), name)

    def test_other_arguments_are_passed_on(self):
        X, O, _ = ATLAS_KNOTS['m(3_1) #1']
        pd = PlatDiagram.from_grid(X=X, O=O, mirror=True)
        self.assertEqual(pd.front_crossings, [1, 2, 0, 2, 0, 2, 1][::-1])

    def test_grid_or_xo_but_not_both(self):
        X, O, _ = ATLAS_KNOTS['m(3_1) #1']
        for kwargs in [{}, {'X': X}, {'grid': atlas.ATLAS_LINKS['L2a1_1']['grid'], 'X': X, 'O': O}]:
            with self.assertRaises(ValueError, msg=kwargs):
                PlatDiagram.from_grid(**kwargs)


class TestWebGridArguments(unittest.TestCase):

    def setUp(self):
        self.client = APP.test_client()

    def test_xo_arguments(self):
        response = self.client.get('/?grid_x=5,4,3,2,1&grid_o=2,1,5,4,3')
        self.assertEqual(response.status_code, 200)
        html = response.get_data(as_text=True)
        self.assertIn('Converted to a plat from the grid diagram with X = [5, 4, 3, 2, 1]', html)
        self.assertIn('front crossings 1,2,0,2,0,2,1', html)

    def test_vertex_argument(self):
        for grid in ['0,0;2,0;2,2;0,2|1,1;3,1;3,3;1,3', '[[[0,0],[2,0],[2,2],[0,2]],[[1,1],[3,1],[3,3],[1,3]]]']:
            response = self.client.get('/?grid=' + grid)
            self.assertEqual(response.status_code, 200, grid)
            self.assertIn('front crossings 1,2,0,2,2,1', response.get_data(as_text=True))

    def test_bad_grid_arguments_are_rejected(self):
        for url in ['/?grid_x=1,2,3&grid_o=1,3,2', '/?grid_x=5,4,3,2,1', '/?grid=0,0;1,0', '/?grid=a',
                    '/?grid_x=5,4,3,2,1&grid_o=2,1,5,4,3&n_strands=4',
                    '/?grid=0,0;2,0;2,2;0,2&grid_x=1,2&grid_o=2,1']:
            self.assertEqual(self.client.get(url).status_code, 400, url)


if __name__ == '__main__':
    unittest.main()
