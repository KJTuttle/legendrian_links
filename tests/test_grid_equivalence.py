"""Grid moves, exchange classes and the comparison of Legendrian knots by them (grid_equivalence.py).

DS is Dynnikov-Shastin, arXiv:1810.06460v4. Grids are written X / O as GridDiagram.from_xo reads them.
"""
import doctest
import random
import unittest
from itertools import pairwise

import pytest

from legendrian_links import PlatDiagram, grid_equivalence
from legendrian_links.grid_diagrams import GridDiagram
from legendrian_links.grid_equivalence import XO, exchange_class, exchange_moves, find_link, normal_form, stabilize

G = XO((3, 5, 2, 4, 1), (4, 1, 3, 5, 2))
G_CLASS = [XO((3, 5, 2, 4, 1), (4, 1, 3, 5, 2)), XO((1, 2, 5, 4, 3), (2, 3, 1, 5, 4)),
           XO((1, 3, 5, 4, 2), (2, 4, 1, 5, 3))]
# Chekanov's pair of m(5_2) knots (tests/test_grid_input.py)
CHEKANOV = [XO((4, 1, 7, 6, 3, 2, 5), (7, 6, 5, 2, 1, 4, 3)), XO((4, 2, 7, 6, 1, 5, 3), (7, 6, 5, 3, 4, 2, 1))]

# The grids of DS, Figures 8, 11, 13, 16, 20 and 22
DS_GRIDS = {
    '9_42 R': XO((8, 4, 3, 2, 5, 7, 6, 1), (2, 1, 7, 6, 8, 4, 3, 5)),
    '9_43 1R': XO((4, 8, 9, 3, 2, 7, 1, 6, 5), (9, 1, 7, 8, 6, 5, 4, 3, 2)),
    '9_43 2R': XO((1, 2, 4, 3, 9, 7, 8, 6, 5), (3, 8, 1, 7, 6, 5, 4, 2, 9)),
    '9_44 1R': XO((3, 8, 1, 9, 6, 4, 5, 7, 2), (9, 5, 7, 2, 1, 8, 3, 4, 6)),
    '9_44 2R': XO((4, 8, 2, 9, 3, 6, 7, 5, 1), (9, 1, 7, 5, 8, 2, 4, 3, 6)),
    '9_44 3R': XO((5, 8, 9, 1, 2, 4, 3, 7, 6), (9, 3, 7, 6, 8, 1, 5, 4, 2)),
    '9_44 4R': XO((4, 6, 2, 7, 1, 3, 9, 8, 5), (1, 3, 5, 4, 6, 8, 7, 2, 9)),
    '9_44 5R': XO((1, 2, 6, 4, 3, 5, 8, 9, 7), (3, 8, 1, 9, 7, 2, 4, 6, 5)),
    '9_45 1R': XO((2, 8, 9, 3, 5, 4, 6, 7, 1), (9, 1, 4, 7, 2, 8, 3, 5, 6)),
    '9_45 2R': XO((5, 8, 9, 4, 6, 1, 7, 2, 3), (9, 2, 7, 8, 3, 5, 4, 6, 1)),
    '9_45 3R': XO((1, 2, 6, 8, 3, 9, 4, 5, 7), (3, 9, 1, 5, 7, 6, 8, 2, 4)),
    '9_45 4R': XO((1, 2, 5, 6, 8, 7, 9, 3, 4), (3, 7, 9, 4, 5, 1, 6, 8, 2)),
    '9_45 5R': XO((1, 2, 4, 6, 3, 5, 9, 7, 8), (3, 5, 7, 9, 8, 1, 4, 2, 6)),
    '9_45 6R': XO((6, 5, 7, 1, 8, 3, 9, 2, 4), (3, 1, 2, 6, 4, 7, 5, 8, 9)),
    '10_128 1R': XO((5, 1, 9, 4, 3, 2, 8, 7, 6), (9, 8, 2, 1, 7, 6, 5, 4, 3)),
    '10_128 2R': XO((7, 3, 9, 2, 1, 8, 6, 5, 4), (9, 8, 6, 7, 5, 4, 3, 2, 1)),
    '10_160 1R': XO((5, 1, 9, 2, 4, 3, 8, 7, 6), (9, 8, 3, 7, 1, 6, 5, 4, 2)),
    '10_160 2R': XO((5, 2, 9, 3, 1, 8, 7, 4, 6), (9, 8, 4, 7, 6, 5, 2, 1, 3)),
    '10_160 3R': XO((1, 7, 9, 3, 6, 5, 4, 2, 8), (3, 2, 4, 8, 1, 9, 7, 6, 5)),
}

# Sizes of the exchange classes of a grid and of its stabilizations at the X of column 1 with NE, SW, NW, SE empty
CLASS_SIZES = {
    '9_42 R': (1, 384, 384, 121, 121),
    '9_43 1R': (52, 9912, 34710, 9108, 9108),
    '9_44 1R': (16, 4264, 4264, 2418, 34002),
    '9_44 2R': (42, 10064, 10064, 3816, 34002),
    '9_44 3R': (14, 3577, 3577, 3816, 34002),
    '9_45 1R': (1, 1065, 1260, 774, 2776),
    '9_45 2R': (4, 3253, 3558, 774, 2776),
    '9_45 5R': (4, 1405, 1405, 7852, 2298),
    '10_128 1R': (1, 158, 758, 1086, 1086),
    '10_128 2R': (12, 1802, 7736, 1086, 1086),
    '10_160 1R': (1, 138, 600, 453, 453),
    '10_160 2R': (2, 316, 1226, 453, 453),
}


def flip(grid):
    """The grid with its columns in reverse order. Its L+ is the mirror image of L- of the grid."""
    return XO(grid.X[::-1], grid.O[::-1])


def diagram(grid):
    return GridDiagram.from_xo(list(grid.X), list(grid.O))


def classical(grid):
    """(tb, rot) of L+ and of L- of a grid of a knot."""
    return tuple((d.tb()[0], d.rot()[0]) for d in (diagram(grid), diagram(flip(grid))))


def linearized_polynomials(grid):
    """The set of linearized Poincare polynomials over F_2 of the plat of a grid, as strings."""
    pd = PlatDiagram.from_grid(X=list(grid.X), O=list(grid.O), lin_only=True)
    pd.set_lch(coeff_mod=2, lazy_augs=False, lazy_bilin=False)
    return {str(p) for p in pd.lch_dga.lin_poly_list}


# ---- a slow version of exchange moves, written from DS, Definition 4.2 ----

def random_grid(rng, n):
    while True:
        X, O = rng.sample(range(1, n + 1), n), rng.sample(range(1, n + 1), n)
        if all(x != o for x, o in zip(X, O, strict=True)):
            return XO(tuple(X), tuple(O))


def vertices(grid):
    """{(theta, phi): sign} for the vertices of a grid."""
    return {(c, r): sign for rows, sign in ((grid.X, 1), (grid.O, -1)) for c, r in enumerate(rows, 1)}


def grid_of(signed):
    """The grid of signed vertices on any meridians and longitudes, renumbered in their order."""
    thetas, phis = (sorted({v[k] for v in signed}) for k in (0, 1))
    rows = {(theta, sign): phis.index(phi) + 1 for (theta, phi), sign in signed.items()}
    return XO(*(tuple(rows[theta, sign] for theta in thetas) for sign in (1, -1)))


def in_arc(a, b, p):
    """Whether p lies in the arc [a; b] of a circle, from a to b in the positive direction."""
    return a <= p <= b if a < b else p >= a or p <= b


def moves_by_definition(grid):
    """Every exchange move of a grid. The number of vertices stays the same and the symmetric difference contains an
    edge of one of the grids, so an edge leaves its meridian (or longitude) for a free one; each of its two vertices
    keeps its sign, as every longitude has one vertex of each sign. The free places between two meridians all give the
    same grid, so one of them (at a half integer) is enough."""
    old = vertices(grid)
    n = len(grid.X)
    for axis in (0, 1):
        for place in range(1, n + 1):
            edge = {v: sign for v, sign in old.items() if v[axis] == place}
            others = {v: sign for v, sign in old.items() if v[axis] != place}     # in both grids, and not corners
            p, q = (v[1 - axis] for v in edge)
            for target in (gap + 0.5 for gap in range(1, n + 1)):
                if any(not any(in_arc(*across, v[axis]) and in_arc(*along, v[1 - axis]) for v in others)
                       for across in ((place, target), (target, place)) for along in ((p, q), (q, p))):
                    moved = {((target, v[1]) if axis == 0 else (v[0], target)): sign for v, sign in edge.items()}
                    yield grid_of(others | moved)


def least_translate(grid):
    """The least of the translates of a grid with first X in row 1."""
    n = len(grid.X)
    return min(XO(*(tuple((r - grid.X[k]) % n + 1 for r in rows[k:] + rows[:k]) for rows in grid)) for k in range(n))


def class_by_definition(grid):
    seen, todo = {least_translate(grid)}, [least_translate(grid)]
    while todo:
        new = {least_translate(g) for g in moves_by_definition(todo.pop())} - seen
        seen |= new
        todo += new
    return seen


class TestExchangeMoves(unittest.TestCase):

    def test_docstring_examples(self):
        self.assertEqual(doctest.testmod(grid_equivalence).failed, 0)

    def test_against_the_definition(self):
        """Every swap is a move of the definition, and every move of the definition stays in our class. Classes of up
        to 50 grids are also compared as a whole."""
        rng = random.Random(1810)
        whole_classes = 0
        for k in range(90):
            grid = random_grid(rng, 2 + k % 6)
            by_definition = {least_translate(g) for g in moves_by_definition(grid)}
            self.assertLessEqual({least_translate(g) for g in exchange_moves(*grid)}, by_definition, grid)
            ours = {least_translate(g) for g in exchange_class(*grid)}
            self.assertLessEqual(by_definition, ours, grid)
            if len(ours) <= 50:
                self.assertEqual(ours, class_by_definition(grid), grid)
                whole_classes += len(ours) > 1
        self.assertGreater(whole_classes, 15)

    def test_swaps_of_columns(self):
        self.assertCountEqual(exchange_moves(*G), [
            ((5, 3, 2, 4, 1), (1, 4, 3, 5, 2)), ((3, 2, 5, 4, 1), (4, 3, 1, 5, 2)), ((3, 5, 4, 2, 1), (4, 1, 5, 3, 2)),
            ((3, 5, 2, 1, 4), (4, 1, 3, 2, 5)), ((1, 5, 2, 4, 3), (2, 1, 3, 5, 4))])

    def test_swaps_of_rows(self):
        moves = exchange_moves([5, 3, 1, 4, 2], [3, 1, 4, 2, 5])
        self.assertEqual(len(moves), 5)
        self.assertIn(((1, 3, 5, 4, 2), (3, 5, 4, 2, 1)), moves)    # rows 5 and 1
        self.assertIn(((5, 3, 2, 4, 1), (3, 2, 4, 1, 5)), moves)    # rows 1 and 2

    def test_linked_columns_are_not_swapped(self):
        self.assertEqual(exchange_moves([5, 4, 3, 2, 1], [2, 1, 5, 4, 3]), [])


class TestExchangeClass(unittest.TestCase):

    def test_by_hand(self):
        self.assertEqual(exchange_class(*G), {normal_form(*g) for g in G_CLASS})
        self.assertEqual(normal_form(*G), normal_form([1, 3, 5, 2, 4], [2, 4, 1, 3, 5]))

    def test_the_limit_never_gives_a_part(self):
        self.assertEqual(len(exchange_class(*G, max_grids=3)), 3)
        for limit in (1, 2):
            with self.assertRaises(grid_equivalence.TooManyGrids):
                exchange_class(*G, max_grids=limit)
        with self.assertRaises(ValueError):
            exchange_class(*G, max_grids=0)

    def test_bad_grids_are_refused(self):
        for X, O in [((1, 2, 3), (1, 3, 2)), ((1, 1), (2, 2)), ((0, 1), (1, 0)), ((), ()), ((1, 2), (2, 1, 3))]:
            for function in (normal_form, exchange_moves, exchange_class):
                with self.assertRaises(ValueError, msg=(X, O)):
                    function(X, O)

    def test_size_limit(self):
        def staircase(n):
            return range(1, n + 1), [*range(2, n + 1), 1]
        self.assertEqual(len(normal_form(*staircase(255)).X), 255)
        with self.assertRaisesRegex(ValueError, 'size 256'):
            normal_form(*staircase(256))

    def check_sizes(self, small):
        """The sizes in CLASS_SIZES up to 2000 (small), or those above."""
        for name, sizes in CLASS_SIZES.items():
            grid = DS_GRIDS[name]
            grids = [grid] + [stabilize(*grid, 1, corner) for corner in ('NE', 'SW', 'NW', 'SE')]
            for g, size in zip(grids, sizes, strict=True):
                if (size <= 2000) == small:
                    self.assertEqual(len(exchange_class(*g)), size, (name, g))

    def test_sizes(self):
        self.check_sizes(small=True)

    @pytest.mark.slow
    def test_large_sizes(self):
        self.check_sizes(small=False)


class TestStabilizations(unittest.TestCase):
    # what a stabilization adds to (tb, rot) of L+ and to (tb, rot) of L- (DS, p. 9)
    CHANGES = {'NE': ((0, 0), (-1, 1)), 'SW': ((0, 0), (-1, -1)), 'SE': ((-1, -1), (0, 0)), 'NW': ((-1, 1), (0, 0))}

    def test_by_hand(self):
        self.assertEqual(classical(G), ((-2, -1), (-3, -2)))
        for corner, X, O, invariants in [
                ('NE', (4, 3, 6, 2, 5, 1), (3, 5, 1, 4, 6, 2), ((-2, -1), (-4, -1))),
                ('SW', (4, 3, 6, 2, 5, 1), (5, 4, 1, 3, 6, 2), ((-2, -1), (-4, -3))),
                ('NW', (3, 4, 6, 2, 5, 1), (5, 3, 1, 4, 6, 2), ((-3, 0), (-3, -2))),
                ('SE', (3, 4, 6, 2, 5, 1), (4, 5, 1, 3, 6, 2), ((-3, -2), (-3, -2)))]:
            self.assertEqual(stabilize(*G, 1, corner), (X, O), corner)
            self.assertEqual(classical(XO(X, O)), invariants, corner)

    def test_tb_and_rot_under_the_moves(self):
        rng = random.Random(4)
        knots = 0
        while knots < 40:
            grid = random_grid(rng, rng.randint(2, 7))
            if len(diagram(grid).components) > 1:
                continue
            knots += 1
            n, before = len(grid.X), classical(grid)
            self.assertEqual(before[0][0] + before[1][0], -n, grid)
            for moved in [*exchange_moves(*grid), normal_form(*grid)]:
                self.assertEqual(classical(moved), before, (grid, moved))
            for column in range(1, n + 1):
                for corner, changes in self.CHANGES.items():
                    after = tuple((tb + d_tb, rot + d_rot)
                                  for (tb, rot), (d_tb, d_rot) in zip(before, changes, strict=True))
                    self.assertEqual(classical(stabilize(*grid, column, corner)), after, (grid, column, corner))

    def test_linearized_polynomials_under_the_moves(self):
        """L+ does not change, so the plats have the same linearized homology over F_2."""
        for grid in (CHEKANOV[1], DS_GRIDS['9_43 1R'], flip(DS_GRIDS['9_45 2R'])):
            expected = linearized_polynomials(grid)
            self.assertGreater(len(expected), 0)
            for moved in (exchange_moves(*grid)[0], stabilize(*grid, 1, 'NE'), stabilize(*grid, 1, 'SW')):
                self.assertEqual(linearized_polynomials(moved), expected, grid)

    def test_bad_arguments_are_refused(self):
        for column, corner in [(0, 'NE'), (6, 'NE'), (1, 'N'), (1, 'ne')]:
            with self.assertRaises(ValueError, msg=(column, corner)):
                stabilize(*G, column, corner)


def minus(grid):
    """-R: the X's and the O's swapped, for the same knots with the other orientation."""
    return XO(grid.O, grid.X)


def mu(grid):
    """mu(R): the grid turned by 180 degrees, for the Legendrian mirrors (DS, p. 15)."""
    n = len(grid.X)
    return XO(*(tuple(n + 1 - r for r in reversed(rows)) for rows in grid))


FIGURE_EIGHT = XO((6, 1, 4, 5, 3, 2), (3, 5, 6, 2, 1, 4))


class TestFindLink(unittest.TestCase):

    def corners(self, link):
        return [[s.corner for s in side] for side in (link.stabilizations_1, link.stabilizations_2)]

    def test_translates_need_no_stabilization(self):
        link = find_link(G, normal_form(*G), 'I').link
        self.assertEqual((link.path, self.corners(link)), ((normal_form(*G),), [[], []]))

    def test_path_inside_an_exchange_class(self):
        start, goal = XO((1, 2, 5, 4, 3), (2, 3, 1, 5, 4)), XO((1, 3, 5, 4, 2), (2, 4, 1, 5, 3))
        path = find_link(start, goal, 'II').link.path
        self.assertEqual((path[0], path[-1]), (normal_form(*start), normal_form(*goal)))
        for grid, moved in pairwise(path):
            self.assertIn(moved, {normal_form(*g) for g in exchange_moves(*grid)})

    def test_figure_eight_and_its_reverse(self):
        """Links of both types with one stabilization, and no exchange moves between the grids."""
        reverse = minus(FIGURE_EIGHT)
        for link_type in ('I', 'II'):
            self.assertEqual(find_link(FIGURE_EIGHT, reverse, link_type).outcome, 'none')
            self.assertEqual(find_link(FIGURE_EIGHT, reverse, link_type, 1).outcome, 'found')

    def test_corners_can_differ_on_the_two_sides(self):
        link = find_link(minus(DS_GRIDS['9_43 1R']), DS_GRIDS['9_43 2R'], 'I', 1).link
        self.assertEqual(self.corners(link), [['NE'], ['SW']])

    def test_reversed_link(self):
        link = find_link(FIGURE_EIGHT, minus(FIGURE_EIGHT), 'I', 1).link
        back = link.reversed()
        self.assertEqual((back.grid_1, back.path[0], back.reversed()), (link.grid_2, link.path[-1], link))

    def test_different_sizes(self):
        grid = DS_GRIDS['9_42 R']
        for corner, link_type in [('NE', 'I'), ('SW', 'I'), ('NW', 'II'), ('SE', 'II')]:
            larger = stabilize(*grid, 3, corner)
            link = find_link(grid, larger, link_type).link
            self.assertEqual(self.corners(link), [[corner], []])
            self.assertEqual(find_link(larger, grid, {'I': 'II', 'II': 'I'}[link_type]).outcome, 'none')

    def test_the_limit_is_not_none(self):
        self.assertEqual(find_link(FIGURE_EIGHT, minus(FIGURE_EIGHT), 'I', 1, max_grids=3).outcome, 'limit')


if __name__ == '__main__':
    unittest.main()
