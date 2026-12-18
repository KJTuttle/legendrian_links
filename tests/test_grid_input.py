"""Grid diagrams as input: GridDiagram.from_xo and to_xo, PlatDiagram.from_grid, and the web app's grid arguments.

The X-O data are from the Chongchitmate-Ng atlas of Legendrian knots (sites.math.duke.edu/~ng/atlas/, file
XO Permutation.tex, March 2024), with the (tb, r) printed in the atlas (the atlas chooses r >= 0). The plats in
NG_PLATS are from the atlas's table of plat presentations (file braid presentation.tex on the same page).
"""
import doctest
import unittest

from legendrian_links import PlatDiagram, atlas
from legendrian_links.grid_diagrams import GridDiagram, jones_polynomial_plat
from legendrian_links.web.app import APP

# Ng's plats that the grid converter reproduces. Each entry: (the knot and plat number as in Ng's table, his braid
# word as printed there, the atlas diagram, its X and O, how the two plats agree). Ng's word lists sigma_i for
# i = 1, 2, ...: as in his numbering, crossing i - 1 of ours with strands counted from the top. His other 56 plats
# have a different number of strands or crossings from the converter's plat of every diagram of the knot type, or
# the same size but a different braid, so they are other fronts (his two 10_132 plats are of m(10_132)).
#   'commuting': the two words are equal after reordering crossings that commute (sigma_i sigma_j, |i - j| >= 2).
#   'flipped and braid moves': Ng's front turned upside down (sigma_i -> sigma_{n-i}) is equal to ours after
#   commuting crossings and braid moves sigma_i sigma_{i+1} sigma_i = sigma_{i+1} sigma_i sigma_{i+1} (six of them),
#   which are Legendrian Reidemeister III moves of the front. Turning a front upside down, (x, y, z) -> (x, -y, -z),
#   can change the Legendrian, but 8_19 is a positive torus knot, so it is Legendrian simple (Etnyre-Honda) and the
#   two plats, with the same tb and r = 0, are Legendrian isotopic.
NG_8_19 = [4, 5, 2, 1, 3, 2, 1, 5, 2, 4, 1, 5, 2, 1, 2, 3, 1, 2, 5, 4]
X_8_19, O_8_19 = [3, 2, 1, 7, 6, 5, 4], [7, 6, 5, 4, 3, 2, 1]
NG_PLATS = [
    ('m(3_1) #1', [2, 3, 1, 3, 1, 3, 2], 'm(3_1) #1', [5, 4, 3, 2, 1], [2, 1, 5, 4, 3], 'commuting'),
    ('4_1 #1', [2, 3, 1, 3, 1, 2, 2], '4_1 #1', [6, 1, 4, 5, 3, 2], [3, 5, 6, 2, 1, 4], 'commuting'),
    ('m(5_1) #1', [2, 3, 1, 1, 3, 1, 1, 3, 2], 'm(5_1) #1', [2, 1, 7, 6, 5, 4, 3], [7, 6, 5, 4, 3, 2, 1], 'commuting'),
    ('m(5_2) #1', [2, 3, 1, 3, 4, 5, 1, 2, 3, 4, 2, 4], 'm(5_2) #1', [4, 1, 7, 6, 3, 2, 5], [7, 6, 5, 2, 1, 4, 3],
     'commuting'),
    ('m(5_2) #2', [2, 3, 1, 3, 1, 2, 2, 3, 1, 3, 2], 'm(5_2) #2', [4, 2, 7, 6, 1, 5, 3], [7, 6, 5, 3, 4, 2, 1],
     'commuting'),
    ('6_1 #1', [2, 3, 1, 1, 3, 1, 1, 2, 2], '6_1 #1', [8, 1, 6, 7, 4, 5, 3, 2], [3, 7, 8, 5, 6, 2, 1, 4], 'commuting'),
    ('m(6_1) #2', [2, 3, 1, 3, 1, 2, 2, 1, 3, 2, 2], 'm(6_1) #2', [8, 3, 6, 7, 5, 2, 1, 4], [5, 7, 8, 4, 1, 6, 3, 2],
     'commuting'),
    ('m(7_1) #1', [2, 3, 1, 1, 3, 1, 1, 1, 1, 3, 2], 'm(7_1) #1', [2, 1, 9, 8, 7, 6, 5, 4, 3],
     [9, 8, 7, 6, 5, 4, 3, 2, 1], 'commuting'),
    ('m(7_2) #2', [2, 3, 3, 1, 1, 2, 2, 3, 1, 2, 2, 1, 3, 3, 2], 'm(7_2) #4', [6, 4, 9, 8, 2, 7, 1, 5, 3],
     [9, 8, 7, 5, 6, 3, 4, 2, 1], 'commuting'),
    ('7_3 #1', [2, 3, 1, 1, 3, 4, 5, 1, 1, 2, 3, 4, 2, 4], '7_3 #1', [4, 1, 9, 8, 7, 6, 3, 2, 5],
     [9, 8, 7, 6, 5, 2, 1, 4, 3], 'commuting'),
    ('7_3 #2', [2, 3, 1, 3, 1, 1, 1, 2, 2, 1, 3, 3, 2], '7_3 #2', [4, 2, 9, 8, 7, 6, 1, 5, 3],
     [9, 8, 7, 6, 5, 3, 4, 2, 1], 'commuting'),
    ('7_4 #4', [2, 3, 3, 1, 2, 2, 1, 3, 1, 2, 2, 1, 3, 3, 2], '7_4 #4', [7, 4, 9, 2, 8, 6, 1, 5, 3],
     [9, 8, 6, 7, 5, 3, 4, 2, 1], 'commuting'),
    ('m(7_5) #2', [2, 3, 3, 1, 1, 1, 2, 2, 1, 3, 1, 3, 2], 'm(7_5) #2', [5, 2, 9, 8, 7, 1, 6, 4, 3],
     [9, 8, 7, 6, 4, 5, 3, 2, 1], 'commuting'),
    ('8_19 #1', NG_8_19, '8_19 #1', X_8_19, O_8_19, 'flipped and braid moves'),
    ('m(10_140) #2', [2, 3, 1, 3, 4, 5, 2, 3, 4, 2, 1, 4, 3, 5, 1, 4, 2, 4, 3, 5, 4, 2], 'm(10_140) #2',
     [7, 3, 9, 1, 2, 8, 6, 4, 5], [9, 8, 4, 6, 7, 5, 3, 1, 2], 'commuting'),
    ('11n_118 #1', [2, 3, 4, 5, 1, 3, 4, 5, 1, 2, 4, 3, 5, 1, 3, 4, 2, 4, 3, 5, 4, 2], '11n_118 #1',
     [5, 3, 9, 1, 8, 2, 7, 4, 6], [9, 8, 7, 6, 4, 5, 3, 1, 2], 'commuting'),
]


def commutation_normal_form(word):
    """The lexicographically least word equal to word after reordering crossings i, j with |i - j| >= 2."""
    word, out = list(word), []
    while word:
        k = min((k for k in range(len(word)) if all(abs(word[k] - b) >= 2 for b in word[:k])), key=lambda k: word[k])
        out.append(word.pop(k))
    return out


def braid_action(n_strands, word):
    """The Artin action of the braid word (crossing i is sigma_{i+1}) on the free group on n_strands generators, as
    reduced words in 1, ..., n and their inverses -1, ..., -n. Two braid words are equal in the braid group exactly
    when their actions are equal."""
    def reduce(w):
        out = []
        for a in w:
            if out and out[-1] == -a:
                out.pop()
            else:
                out.append(a)
        return out
    images = {g: [g] for g in range(1, n_strands + 1)}
    for c in word:
        x, y = images[c + 1], images[c + 2]
        images[c + 1], images[c + 2] = reduce(x + y + [-a for a in reversed(x)]), x
    return [images[g] for g in range(1, n_strands + 1)]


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


class TestNgPlats(unittest.TestCase):

    def test_ng_plats_are_reproduced(self):
        for ng_name, ng_word, diagram, X, O, how in NG_PLATS:
            n, ours, _ = GridDiagram.from_xo(X, O).to_plat()
            ng = [i - 1 for i in ng_word]
            self.assertEqual(n, max(ng_word) + 1, ng_name)
            self.assertEqual(len(ours), len(ng), ng_name)
            if how == 'commuting':
                self.assertEqual(commutation_normal_form(ours), commutation_normal_form(ng), (ng_name, diagram))
            else:
                flipped = [n - 2 - c for c in ng]
                self.assertNotEqual(commutation_normal_form(ours), commutation_normal_form(flipped), ng_name)
                self.assertNotEqual(braid_action(n, ours), braid_action(n, ng), ng_name)
                self.assertEqual(braid_action(n, ours), braid_action(n, flipped), (ng_name, diagram))

    def test_braid_helpers(self):
        self.assertEqual(commutation_normal_form([3, 1, 0, 2]), [1, 0, 3, 2])
        self.assertEqual(braid_action(3, [0, 1, 0]), braid_action(3, [1, 0, 1]))
        self.assertNotEqual(braid_action(3, [0, 1]), braid_action(3, [1, 0]))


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
        self.assertIn('front crossings <span class="wrap">1,2,0,2,0,2,1</span>', html)

    def test_vertex_argument(self):
        for grid in ['0,0;2,0;2,2;0,2|1,1;3,1;3,3;1,3', '[[[0,0],[2,0],[2,2],[0,2]],[[1,1],[3,1],[3,3],[1,3]]]']:
            response = self.client.get('/?grid=' + grid)
            self.assertEqual(response.status_code, 200, grid)
            self.assertIn('front crossings <span class="wrap">1,2,0,2,2,1</span>', response.get_data(as_text=True))

    def test_bad_grid_arguments_are_rejected(self):
        for url in ['/?grid_x=1,2,3&grid_o=1,3,2', '/?grid_x=5,4,3,2,1', '/?grid=0,0;1,0', '/?grid=a',
                    '/?grid_x=5,4,3,2,1&grid_o=2,1,5,4,3&n_strands=4',
                    '/?grid=0,0;2,0;2,2;0,2&grid_x=1,2&grid_o=2,1']:
            self.assertEqual(self.client.get(url).status_code, 400, url)


if __name__ == '__main__':
    unittest.main()
