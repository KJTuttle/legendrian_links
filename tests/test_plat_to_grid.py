"""The conversion of a plat to a grid (grid_diagrams.plat_to_grid and PlatDiagram.to_grid)."""
import doctest
import json
import random
import unittest
from importlib import resources
from itertools import combinations
from unittest import mock

import pytest

from legendrian_links import PlatDiagram, grid_diagrams, plat_diagram
from legendrian_links.grid_diagrams import GridDiagram, PlatSweep, plat_grid_with_crossings, plat_to_grid

LINKS = json.loads((resources.files('legendrian_links') / 'data' / 'links.json').read_text(encoding='utf8'))

# (n_strands, crossings, orientation_flips, X, O, [(tb, rot) of each component]), converted by hand
BY_HAND = [
    (2, [], None, [1, 2], [2, 1], [(-1, 0)]),
    (2, [], [True], [2, 1], [1, 2], [(-1, 0)]),
    (4, [1], None, [2, 1, 3], [1, 3, 2], [(-1, 0)]),
    (4, [0, 1], None, [1, 3, 4, 2], [2, 4, 1, 3], [(-2, -1)]),
    (6, [1, 3, 2], None, [1, 4, 2, 5, 3], [3, 1, 5, 4, 2], [(-2, 1)]),
    (4, [1, 1, 1], None, [4, 3, 2, 1, 5], [1, 5, 4, 3, 2], [(1, 0)]),
    (4, [1, 1, 1], [True], [1, 5, 4, 3, 2], [4, 3, 2, 1, 5], [(1, 0)]),
    (4, [1, 2, 2, 0, 0, 1, 1], None, [6, 3, 5, 7, 2, 1, 4], [5, 7, 1, 4, 6, 3, 2], [(-3, 0)]),
    (4, [1, 1], None, [1, 2, 3, 4], [3, 4, 1, 2], [(-1, 0), (-1, 0)]),
]


def plat(n_strands, crossings, **options):
    return PlatDiagram(n_strands, crossings, lazy_disks=True, **options)


def random_plat(rng):
    n = 2 * rng.randint(1, 5)
    return n, [rng.randrange(n - 1) for _ in range(rng.randint(0, 40))]


# ---- the front as a graph, from its list of events ----

def front_graph(events):
    """{(vertex, side): (vertex, side)} for the strands between the cusps and crossings of a front. A vertex is
    (kind, number), and a side says where a strand meets it, such as 'right upper'."""
    joined, strands = {}, []
    for number, (kind, i, *_) in enumerate(events):
        vertex = kind, number
        right_ends = [(vertex, 'right upper'), (vertex, 'right lower')]
        if kind == 'left_cusp':
            strands[i:i] = right_ends
            continue
        for strand, side in zip(strands[i:i + 2], ('left upper', 'left lower'), strict=True):
            joined[strand] = vertex, side
            joined[vertex, side] = strand
        strands[i:i + 2] = right_ends if kind == 'crossing' else []
    assert not strands
    return joined


def up_to_renaming(graph):
    """The same value for two graphs exactly when renaming the vertices takes one to the other. A piece is walked from
    each of its left cusps in turn, which numbers its vertices, and the least description is kept."""
    neighbours = {}
    for (vertex, side), end in graph.items():
        neighbours.setdefault(vertex, {})[side] = end
    pieces, seen = [], set()
    for start in neighbours:
        if start[0] != 'left_cusp' or start in seen:
            continue
        descriptions, roots = [], [start]
        for root in roots:    # grows below
            numbers, order = {root: 0}, [root]
            description = []
            for vertex in order:    # grows below
                for side, (other, other_side) in sorted(neighbours[vertex].items()):
                    if other not in numbers:
                        numbers[other] = len(order)
                        order.append(other)
                    description.append((vertex[0], side, numbers[other], other_side))
            descriptions.append(description)
            if root == start:
                roots += [v for v in order if v[0] == 'left_cusp' and v != start]
                seen.update(order)
        pieces.append(min(descriptions))
    return sorted(pieces)


def plat_events(n_strands, crossings):
    return ([('left_cusp', i) for i in range(0, n_strands, 2)] + [('crossing', i) for i in crossings]
            + [('right_cusp', 0)] * (n_strands // 2))


class TestConversion(unittest.TestCase):

    def test_docstring_examples(self):
        for module in (grid_diagrams, plat_diagram):
            self.assertEqual(doctest.testmod(module).failed, 0)

    def test_by_hand(self):
        for n, crossings, flips, X, O, classical in BY_HAND:
            grid = plat(n, crossings, orientation_flips=flips).to_grid()
            self.assertEqual(grid.to_xo(), (X, O), (n, crossings, flips))
            self.assertEqual(list(zip(grid.tb(), grid.rot(), strict=True)), classical, (n, crossings, flips))

    def test_places_of_the_crossings(self):
        """The (column, row) of each crossing of a plat, columns from the left and rows from the bottom."""
        for crossings, X, O, places in (
                ([1, 1, 1], [4, 3, 2, 1, 5], [1, 5, 4, 3, 2], ((2, 4), (3, 3), (4, 2))),
                ([1, 2, 2, 0, 0, 1, 1], [6, 3, 5, 7, 2, 1, 4], [5, 7, 1, 4, 6, 3, 2],
                 ((2, 6), (2, 5), (3, 3), (4, 6), (5, 4), (5, 3), (6, 2)))):
            for flip, grid in ((False, (X, O)), (True, (O, X))):
                made, found = plat_grid_with_crossings(4, crossings, [flip])
                self.assertEqual((made.to_xo(), found), (grid, places))

    def test_places_in_the_front(self):
        """The points are the crossings of the grid. If a strand goes from one crossing of the plat to a later one, the
        later one is further to the right in the front too."""
        rng = random.Random(44)
        for _ in range(100):
            n, crossings = random_plat(rng)
            grid, places = plat_grid_with_crossings(n, crossings)
            X, O = grid.to_xo()
            self.assertEqual(sorted(places), sorted(
                (c, r) for c in range(1, len(X) + 1) for r in range(1, len(X) + 1)
                if min(X[c - 1], O[c - 1]) < r < max(X[c - 1], O[c - 1])
                and min(X.index(r), O.index(r)) + 1 < c < max(X.index(r), O.index(r)) + 1))
            last = [None] * n    # the crossing that each strand comes from
            for i, (column, row) in zip(crossings, places, strict=True):
                for before in last[i:i + 2]:
                    if before is not None:
                        self.assertGreater(column - row, before[0] - before[1])
                last[i:i + 2] = [(column, row)] * 2

    def check_graph(self, n, crossings):
        grid = plat_to_grid(n, crossings)
        self.assertEqual(up_to_renaming(front_graph(grid.front_events())),
                         up_to_renaming(front_graph(plat_events(n, crossings))), (n, crossings))

    def test_the_graph_tells_fronts_apart(self):
        """Fronts that differ by a Reidemeister move, a mirror image or a zigzag have different graphs."""
        graphs = [up_to_renaming(front_graph(plat_events(*p))) for p in [
            (4, [1, 1, 1]), (4, [1, 2, 0, 2, 0, 2, 1]), (4, [0, 1]), (4, [1, 0]), (4, [2, 1]), (6, [1, 3, 2])]]
        for first, second in combinations(graphs, 2):
            self.assertNotEqual(first, second)
        # Two crossings far apart, in the other order
        self.assertEqual(*(up_to_renaming(front_graph(plat_events(4, w))) for w in ([1, 0, 2, 1], [1, 2, 0, 1])))

    def test_the_graph_of_random_plats(self):
        rng = random.Random(611841)
        for _ in range(250):
            self.check_graph(*random_plat(rng))

    def test_the_graph_of_the_links_of_the_menu(self):
        for link in LINKS.values():
            self.check_graph(link['n_strands'], link['front_crossings'])

    def test_random_plats_with_orientations(self):
        """tb, rot and linking numbers, computed here from the plat and from the grid. to_grid checks them too."""
        rng = random.Random(1)
        links = 0
        for _ in range(150):
            n, crossings = random_plat(rng)
            pd = plat(n, crossings, orientation_flips=[rng.random() < 0.5 for _ in range(n // 2)])
            grid = pd.to_grid()
            self.assertEqual([(k['tb'], k['rot']) for k in pd.knots], list(zip(grid.tb(), grid.rot(), strict=True)))
            for pair in combinations(range(len(pd.knots)), 2):
                links += pd.linking_matrix[pair] != 0
                self.assertEqual(pd.linking_matrix[pair], grid.linking_number(*pair), (n, crossings))
        self.assertGreater(links, 20)

    def test_other_options_of_a_plat(self):
        """The grid is that of the front that the PlatDiagram has, whatever options made it."""
        for options, crossings in [({'reverse_front': True}, [0, 1]), ({'n_copy': 2}, [1, 1, 1])]:
            pd = plat(4, crossings, **options)
            self.assertEqual(pd.to_grid().to_xo(), plat_to_grid(pd.n_strands, pd.front_crossings).to_xo())

    def test_not_the_grid_it_came_from(self):
        """to_grid has the orientation of the plat, and grid_diagram that of the grid given to from_grid."""
        pds = [PlatDiagram.from_grid(X=X, O=O, lazy_disks=True) for X, O in
               [([1, 3, 4, 2], [2, 4, 1, 3]), ([2, 4, 1, 3], [1, 3, 4, 2])]]
        self.assertEqual([pd.grid_diagram.rot() for pd in pds], [[-1], [1]])
        for pd in pds:
            self.assertEqual(pd.to_grid().rot(), [pd.knots[0]['rot']])
        self.assertEqual(pds[0].knots[0]['rot'], pds[1].knots[0]['rot'])

    def test_refusals(self):
        with self.assertRaisesRegex(ValueError, '1-handles'):
            PlatDiagram(4, [1], num_strands_per_handle=[2], lazy_disks=True).to_grid()
        for n, crossings, flips in [(3, [], None), (0, [], None), (4, [3], None), (4, [-1], None), (4, [1], []),
                                    (4, [1, 1], [True])]:
            with self.assertRaises(ValueError, msg=(n, crossings, flips)):
                plat_to_grid(n, crossings, flips)


class TestTheCheckOfAConversion(unittest.TestCase):
    """A wrong conversion raises RuntimeError and is never returned."""

    def test_lines_in_a_wrong_place(self):
        right = {name: getattr(PlatSweep, name) for name in ('_new_column', '_new_row')}
        for name, places in (('_new_column', 'columns'), ('_new_row', 'rows')):
            def at_the_other_end(sweep, place):
                line = right[name](sweep, place)
                getattr(sweep, places).remove(line)
                getattr(sweep, places).insert(0, line)
                return line
            with mock.patch.object(PlatSweep, name, at_the_other_end), self.assertRaises(RuntimeError):
                plat_to_grid(4, [1, 1, 1])

    def test_a_wrong_order_along_a_component(self):
        """The points are right, and two crossings have each other's numbers."""
        right = grid_diagrams._grid_meetings

        def numbers_swapped(grid, crossings, *cusps):
            return right(grid, {p: {0: 1, 1: 0}.get(number, number) for p, number in crossings.items()}, *cusps)
        with mock.patch.object(grid_diagrams, '_grid_meetings', numbers_swapped), self.assertRaises(RuntimeError):
            plat_to_grid(4, [1, 1, 1])

    def test_a_wrong_orientation(self):
        def reversed_grid(*args):
            return GridDiagram([component[::-1] for component in plat_to_grid(*args).components])
        with mock.patch.object(plat_diagram, 'plat_to_grid', reversed_grid), self.assertRaises(RuntimeError):
            plat(4, [0, 1]).to_grid()


@pytest.mark.slow
@pytest.mark.parametrize('seed', range(4))
def test_the_graph_of_many_random_plats(seed):
    rng = random.Random(seed)
    for _ in range(1000):
        TestConversion().check_graph(*random_plat(rng))


if __name__ == '__main__':
    unittest.main()
