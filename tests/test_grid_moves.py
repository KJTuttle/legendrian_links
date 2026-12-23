"""Undoing stabilizations and making grids smaller (grid_moves.destabilizations, grid_equivalence.reduce_grid). The
other moves are tested in test_grid_equivalence.py."""
import doctest
import random
import unittest

import test_plat_to_grid
from legendrian_links import grid_moves
from legendrian_links.grid_equivalence import XO, Chain, Comparison, Reason, check_certificate, reduce_grid
from legendrian_links.grid_moves import CORNERS, destabilizations, exchange_moves, normal_form, stabilize
from test_grid_equivalence import DS_GRIDS, FIGURE_EIGHT, G, diagram, random_grid

# The size of the grid made from a plat of links.json, and the size reached from it by reduce_grid
SIZES = {
    'm3_1': (5, 5), 'm5_2_1': (7, 7), '4_1': (7, 6), '6_1': (9, 8), 'm6_1_2': (9, 8), 'm8_21': (8, 8), 'K9_46': (9, 8),
    'm10_132_v': (12, 9), 'm10_132_nv': (12, 9), 'K10_140_1': (15, 9), 'K10_140_2': (12, 9), 'K11n139': (10, 10),
    'K14n8579': (11, 11), 'K14n12406': (12, 11),
}


def plat_grid(name):
    """The grid X / O of a plat of links.json."""
    link = test_plat_to_grid.LINKS[name]
    grid = test_plat_to_grid.plat(link['n_strands'], link['front_crossings']).to_grid()
    return XO(*map(tuple, grid.to_xo()))


class TestDocstrings(unittest.TestCase):

    def test_docstring_examples(self):
        """doctest.testmod(grid_equivalence) skips these functions, as they are defined in another module."""
        result = doctest.testmod(grid_moves)
        self.assertGreater(result.attempted, 3)
        self.assertEqual(result.failed, 0)


def destabilizations_by_hand(grid, link_type):
    """The normal forms of all grids of which a grid is a stabilization of a type at an X, by trying every smaller grid
    that is left when one column and one row are removed and one X is put anywhere."""
    n = len(grid.X)
    found = set()
    for c in range(n):
        for r in range(1, n + 1):
            X = [x - (x > r) if x != r else None for k, x in enumerate(grid.X) if k != c]
            O = [o - (o > r) if o != r else None for k, o in enumerate(grid.O) if k != c]
            if X.count(None) != 1 or None in O:
                continue
            X[X.index(None)] = ({*range(1, n)} - {*X}).pop()
            if any(x == o for x, o in zip(X, O, strict=True)):
                continue
            if any(normal_form(*stabilize(X, O, column, corner)) == normal_form(*grid)
                   for column in range(1, n) for corner in CORNERS[link_type]):
                found.add(normal_form(X, O))
    return found


class TestDestabilizations(unittest.TestCase):

    def test_they_undo_stabilizations(self):
        """Every stabilization is undone, whatever translate of it is given, and what is found is right."""
        rng = random.Random(43)
        for k in range(60):
            grid = random_grid(rng, 2 + k % 6)
            for link_type, corners in CORNERS.items():
                for corner in corners:
                    column = rng.randint(1, len(grid.X))
                    larger = stabilize(*grid, column, corner)
                    shift = rng.randrange(len(larger.X))
                    larger = XO(*(rows[shift:] + rows[:shift] for rows in larger))
                    smaller = destabilizations(*larger, link_type)
                    self.assertIn(normal_form(*grid), {normal_form(*s.grid) for s in smaller}, (grid, column, corner))
                    for s in smaller:
                        self.assertIn(s.corner, corners)
                        self.assertEqual(normal_form(*stabilize(*s.grid, s.column, s.corner)), normal_form(*larger))

    def test_all_are_found(self):
        rng = random.Random(44)
        found = 0
        for k in range(120):
            grid = random_grid(rng, 3 + k % 5)
            for link_type in CORNERS:
                ours = {normal_form(*s.grid) for s in destabilizations(*grid, link_type)}
                self.assertEqual(ours, destabilizations_by_hand(grid, link_type), (grid, link_type))
                found += len(ours)
        self.assertGreater(found, 40)

    def test_a_square_has_nothing_smaller(self):
        """The 2 x 2 grid, and a link with such a component."""
        for grid in [((1, 2), (2, 1)), ((1, 2, 3, 4), (2, 1, 4, 3))]:
            for link_type in CORNERS:
                self.assertEqual(destabilizations(*grid, link_type), [])


class TestReduceGrid(unittest.TestCase):

    def check(self, grid, reduction):
        """The links lead from the grid to the smaller one, and L+ keeps tb and rot."""
        ends = diagram(grid), diagram(reduction.grid)
        self.assertEqual(*((d.tb(), d.rot()) for d in ends))
        certificate = Comparison('same', Reason.CHAIN_OF_LINKS, Chain(reduction.links))
        self.assertTrue(check_certificate(*ends, certificate))
        self.assertEqual(len(grid.X) - len(reduction.links), len(reduction.grid.X))

    def test_sizes_of_the_plats(self):
        for name, (converted, reduced) in SIZES.items():
            grid = plat_grid(name)
            reduction = reduce_grid(grid)
            self.assertEqual(len(grid.X), converted, name)
            self.assertLessEqual(len(reduction.grid.X), reduced, name)
            self.assertFalse(reduction.limit_reached)
            self.check(grid, reduction)

    def test_stabilizations_of_type_one_are_undone(self):
        rng = random.Random(45)
        for name in ('9_42 R', '9_45 1R', '10_160 2R'):
            grid = DS_GRIDS[name]
            for corner in ('NE', 'SW', 'NE'):
                grid = stabilize(*grid, rng.randint(1, len(grid.X)), corner)
                for _ in range(50):
                    grid = rng.choice(exchange_moves(*grid))
            reduction = reduce_grid(grid)
            self.assertLessEqual(len(reduction.grid.X), len(DS_GRIDS[name].X))
            self.check(grid, reduction)

    def test_type_two_is_not_undone(self):
        grid = stabilize(*FIGURE_EIGHT, 1, 'NW')
        reduction = reduce_grid(grid)
        self.check(grid, reduction)
        self.assertGreater(len(reduction.grid.X), 6)

    def test_nothing_to_do(self):
        grid = DS_GRIDS['9_43 1R']
        self.assertEqual(reduce_grid(grid), (grid, (), False))

    def test_the_limit(self):
        """The search stops in the first class above the limit and says so. A small class is still complete."""
        grid = plat_grid('m10_132_nv')
        for limit in (1, 5, 20):
            reduction = reduce_grid(grid, limit)
            self.assertTrue(reduction.limit_reached)
            self.check(grid, reduction)
        for limit, reached in ((51, True), (52, False)):    # its class has 52 grids and nothing smaller
            self.assertEqual(reduce_grid(DS_GRIDS['9_43 1R'], limit).limit_reached, reached)

    def test_refusals(self):
        for error, args in [(ValueError, (XO((1, 1), (2, 2)),)), (ValueError, (G, 0))]:
            with self.assertRaises(error):
                reduce_grid(*args)


if __name__ == '__main__':
    unittest.main()
