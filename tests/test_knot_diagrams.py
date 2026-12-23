"""Invariants and codes of a knot given by a grid or a plat (knot_diagrams.py).

DS is Dynnikov-Shastin, arXiv:1810.06460v4. Grids are written X / O as GridDiagram.from_xo reads them.
"""
import doctest
import random
import unittest

import pytest

from legendrian_links import knot_diagrams
from legendrian_links.grid_diagrams import GridDiagram
from legendrian_links.grid_moves import XO, exchange_moves, stabilize
from legendrian_links.knot_diagrams import alexander_polynomial, planar_diagram_code
from test_grid_equivalence import DS_GRIDS, FIGURE_EIGHT, diagram, random_grid
from test_plat_to_grid import LINKS, plat, random_plat

TREFOIL = XO((1, 2, 3, 4, 5), (4, 5, 1, 2, 3))
# The knot K1 of DS, from the list of its vertices on pp. 23-24
K1 = XO((14, 36, 37, 20, 23, 24, 25, 10, 11, 12, 30, 35, 21, 22, 9, 32, 33, 34, 19, 5, 6, 7, 8, 31, 13, 17, 18, 3, 4,
         29, 15, 16, 1, 2, 26, 27, 28),
        (29, 15, 16, 1, 2, 7, 8, 26, 27, 28, 13, 14, 36, 37, 23, 10, 11, 12, 35, 20, 21, 22, 24, 9, 32, 33, 34, 19, 25,
         5, 30, 31, 17, 18, 3, 4, 6))

# Coefficients from power 0 up: the Rolfsen table of the Knot Atlas (katlas.org), and formula (1) of DS for K1
POLYNOMIALS = {
    '9_42': [-1, 2, -1, 2, -1],
    '9_43': [-1, 3, -2, 1, -2, 3, -1],
    '9_45': [-1, 6, -9, 6, -1],
    '10_128': [2, -3, 1, 1, 1, -3, 2],
    '10_160': [-1, 4, -4, 3, -4, 4, -1],
}
K1_POLYNOMIAL = [1, -1, 1, -3, 3, -5, 10, -5, 6, -14, 15, -14, 6, -5, 10, -5, 3, -3, 1, -1, 1]


def coefficients(polynomial):
    """The list of the coefficients of {power: coefficient}, from power 0 up."""
    return [polynomial.get(power, 0) for power in range(max(polynomial) + 1)]


def is_knot(grid):
    return len(diagram(grid).components) == 1


# ---- a second way to the polynomial: the Alexander matrix of a diagram ----

PRIME = 2 ** 61 - 1


def determinant_mod(matrix):
    """The determinant modulo PRIME."""
    rows, result = [[x % PRIME for x in row] for row in matrix], 1
    while rows:
        pivot = next((i for i, row in enumerate(rows) if row[0]), None)
        if pivot is None:
            return 0
        top = rows.pop(pivot)
        result = result * top[0] * (-1) ** pivot % PRIME
        inverse = pow(top[0], -1, PRIME)
        rows = [[(x - row[0] * inverse * y) % PRIME for x, y in zip(row[1:], top[1:], strict=True)] for row in rows]
    return result


def has_polynomial(crossings, polynomial):
    """Whether the Alexander matrix of a knot diagram gives a polynomial, up to a sign and a power of t.

    crossings has (over arc, under arc on its left, under arc on its right) for each crossing, where the arcs are
    numbered and end at the undercrossings, and left and right are those of the oriented over arc. The row of a crossing
    has 1 - t for the over arc, t for the left and -1 for the right one. The two sides are compared at three random
    values of t modulo a prime."""
    rng = random.Random(len(crossings))
    size = len(crossings)
    units = {(sign, power) for sign in (1, -1) for power in range(-size, size + 1)}
    for _ in range(3):
        t = rng.randrange(2, PRIME)
        matrix = [[0] * size for _ in crossings]
        for row, (over, left, right) in zip(matrix, crossings, strict=True):
            row[over] += 1 - t
            row[left] += t
            row[right] -= 1
        determinant = determinant_mod([row[1:] for row in matrix[1:]])
        value = sum(c * pow(t, power, PRIME) for power, c in polynomial.items())
        units = {(sign, power) for sign, power in units
                 if (sign * pow(t, power, PRIME) * value - determinant) % PRIME == 0}
    return bool(units)


def plat_crossings(n_strands, front_crossings):
    """The crossings of the front of a plat for has_polynomial, or None if the plat is not a knot."""
    passes, place, left_cusps = [], 0, 0    # a pass is (crossing, over or not, 1 going right or -1 going left)
    while True:
        left_cusps += 1
        for t, i in enumerate(front_crossings):
            if place in (i, i + 1):
                passes.append((t, place == i, 1))
                place = 2 * i + 1 - place
        place ^= 1
        for t, i in reversed(list(enumerate(front_crossings))):
            if place in (i, i + 1):
                passes.append((t, place == i + 1, -1))
                place = 2 * i + 1 - place
        place ^= 1
        if place == 0:
            break
    if left_cusps < n_strands // 2:
        return None
    over, under, arc = {}, {}, 0
    for t, is_over, direction in passes:
        if is_over:
            over[t] = arc, direction
        else:
            after = (arc + 1) % len(front_crossings)
            # The under strand goes up to the right: its arcs at its right and at its left end
            under[t] = (after, arc) if direction == 1 else (arc, after)
            arc = after
    # The over strand goes down to the right, and then has the right end of the under strand on its left
    return [(over[t][0], *(under[t] if over[t][1] == 1 else under[t][::-1])) for t in range(len(front_crossings))]


class TestAlexanderPolynomial(unittest.TestCase):
    def test_the_trefoil_by_hand(self):
        self.assertEqual(knot_diagrams._winding_numbers(TREFOIL), [
            [0, 0, 0, 0, 0], [0, 1, 1, 0, 0], [0, 1, 2, 1, 0], [0, 1, 2, 2, 1], [0, 0, 1, 1, 1]])
        self.assertEqual(alexander_polynomial(diagram(TREFOIL)), {0: 1, 1: -1, 2: 1})

    def test_unknots(self):
        for grid in (XO((1, 2), (2, 1)), XO((1, 2, 3), (2, 3, 1)), XO((3, 1, 2), (1, 2, 3))):
            self.assertEqual(alexander_polynomial(diagram(grid)), {0: 1})
        self.assertEqual(alexander_polynomial(plat(2, [])), {0: 1})

    def test_published_polynomials(self):
        for name, grid in DS_GRIDS.items():
            knot = name.split()[0]
            if knot in POLYNOMIALS:
                self.assertEqual(coefficients(alexander_polynomial(diagram(grid))), POLYNOMIALS[knot], name)
        self.assertEqual(alexander_polynomial(diagram(FIGURE_EIGHT)), {0: -1, 1: 3, 2: -1})

    def test_k1(self):
        self.assertEqual(coefficients(alexander_polynomial(diagram(K1))), K1_POLYNOMIAL)

    def test_zero_coefficients_are_left_out(self):
        self.assertEqual(alexander_polynomial(plat(4, [1] * 3)), {0: 1, 1: -1, 2: 1})
        torus_knot = GridDiagram.from_xo([1, 2, 3, 4, 5, 6, 7], [4, 5, 6, 7, 1, 2, 3])    # T(3, 4)
        self.assertEqual(alexander_polynomial(torus_knot), {0: 1, 1: -1, 3: 1, 5: -1, 6: 1})

    def test_moves_reverse_and_mirror_image(self):
        rng = random.Random(9)
        for k in range(40):
            grid = random_grid(rng, 3 + k % 6)
            if not is_knot(grid):
                continue
            polynomial = alexander_polynomial(diagram(grid))
            others = [XO(grid.O, grid.X), XO(grid.X[::-1], grid.O[::-1])]
            others += [stabilize(*grid, rng.randint(1, len(grid.X)), corner) for corner in ('NE', 'NW', 'SE', 'SW')]
            others += list(exchange_moves(*grid))[:4]
            for other in others:
                self.assertEqual(alexander_polynomial(diagram(other)), polynomial, (grid, other))

    def test_plats_by_the_alexander_matrix(self):
        rng = random.Random(1981)
        plats = [diagram(DS_GRIDS[name]).to_plat()[:2] for name in ('9_42 R', '9_43 1R', '9_45 1R', '10_128 1R')]
        plats += [(link['n_strands'], link['front_crossings']) for link in LINKS.values()]
        plats += [random_plat(rng) for _ in range(150)]
        knots = [(crossings, pd) for pd in plats if (crossings := plat_crossings(*pd)) is not None]
        self.assertGreater(len(knots), 60)
        nontrivial = 0
        for crossings, pd in knots:
            polynomial = alexander_polynomial(plat(*pd))
            self.assertTrue(has_polynomial(crossings, polynomial), pd)
            self.assertFalse(has_polynomial(crossings, {**polynomial, 1: polynomial.get(1, 0) + 1}), pd)
            nontrivial += len(polynomial) > 1
        self.assertGreater(nontrivial, 30)

    def test_determinants(self):
        for matrix, determinant in (([[0, 1], [1, 0]], -1), ([[2, 3], [4, 6]], 0), ([[0, 1], [0, 2]], 0),
                                    ([[0, 2, 1], [3, 0, 5], [1, 1, 4]], -11)):
            self.assertEqual(knot_diagrams._determinant(matrix), determinant)

    def test_a_wrong_determinant_is_noticed(self):
        with self.assertRaisesRegex(RuntimeError, 'remainder'):
            knot_diagrams._divide_by_one_minus_t([1, 1])
        for wrong in ([], [1, 1], [1, -3, 1, 2], [2, 0, -1]):
            with self.assertRaisesRegex(RuntimeError, 'symmetric'):
                knot_diagrams._normal_form(wrong)


# ---- the planar diagram code ----

def crossings_of_code(code):
    """The crossings of a planar diagram code for has_polynomial, whose arcs end only at undercrossings."""
    names, arc = {}, 0
    starts_under = {k for _, _, k, _ in code}
    for number in range(2 * len(code)):
        arc += number in starts_under
        names[number] = arc % len(code)    # the numbers before the first undercrossing belong to the last arc
    # If the over strand goes from l to j, then k is on its left
    return [(names[j], names[k], names[i]) if j == (l + 1) % (2 * len(code)) else (names[j], names[i], names[k])
            for i, j, k, l in code]


def number_of_faces(code):
    """The number of regions that a planar diagram code has if the arcs are glued along their two sides."""
    ends = {}
    for crossing in range(len(code)):
        for side, arc in enumerate(code[crossing]):
            ends.setdefault(arc, []).append((crossing, side))
    corners, faces = {(crossing, side) for crossing in range(len(code)) for side in range(4)}, 0
    while corners:
        faces += 1
        start = here = min(corners)
        while True:
            corners.remove(here)
            crossing, side = here
            first, second = ends[code[crossing][side]]
            crossing, side = second if here == first else first
            here = crossing, (side + 1) % 4
            if here == start:
                break
    return faces


class TestPlanarDiagramCode(unittest.TestCase):
    def check(self, grid):
        """The code of a grid of a knot against its crossings and its polynomial."""
        knot = diagram(grid)
        code = planar_diagram_code(knot)
        n_crossings = len(knot.crossings())
        self.assertEqual(len(code), n_crossings)
        self.assertEqual(sorted(arc for crossing in code for arc in crossing), sorted([*range(2 * n_crossings)] * 2))
        if not code:
            self.assertEqual(alexander_polynomial(knot), {0: 1})
            return code
        self.assertEqual(number_of_faces(code), n_crossings + 2)    # Euler characteristic 2: the code is planar
        if n_crossings > 1:    # with one crossing the numbers do not show the direction of the over strand
            # Going through each crossing to the opposite side visits every arc once, in the order of the numbers
            positive = [j == (l + 1) % (2 * n_crossings) for _, j, _, l in code]
            after = {i: k for i, _, k, _ in code}
            after.update((l, j) if sign else (j, l) for (_, j, _, l), sign in zip(code, positive, strict=True))
            self.assertEqual(after, {arc: (arc + 1) % (2 * n_crossings) for arc in range(2 * n_crossings)})
            self.assertEqual(2 * sum(positive) - n_crossings,
                             sum(GridDiagram.crossing_sign(v, h) for v, h, _, _ in knot.crossings()))
        self.assertTrue(has_polynomial(crossings_of_code(code), alexander_polynomial(knot)))
        return code

    def test_the_trefoil_by_hand(self):
        """The code that the Knot Atlas prints for 3_1, with its arcs numbered from 0."""
        atlas = [[1, 4, 2, 5], [3, 6, 4, 1], [5, 2, 6, 3]]
        self.assertEqual(self.check(TREFOIL), [[arc - 1 for arc in crossing] for crossing in atlas])

    def test_no_crossings_and_one(self):
        self.assertEqual(planar_diagram_code(diagram(XO((1, 2), (2, 1)))), [])
        self.assertEqual(planar_diagram_code(plat(2, [])), [])
        self.assertEqual(len(self.check(XO((2, 1, 3), (1, 3, 2)))), 1)

    def test_published_grids(self):
        for grid in (FIGURE_EIGHT, *DS_GRIDS.values(), K1):
            self.check(grid)

    def test_random_grids(self):
        rng = random.Random(3)
        knots = [grid for k in range(200) if is_knot(grid := random_grid(rng, 3 + k % 9))]
        for grid in knots:
            self.check(grid)
        self.assertGreater(len(knots), 40)

    def test_plats(self):
        """A plat has the code of its grid."""
        for name in ('m3_1', '4_1', 'm8_21', 'm10_132_nv'):
            pd = plat(LINKS[name]['n_strands'], LINKS[name]['front_crossings'])
            X, O = pd.to_grid().to_xo()
            self.assertEqual(planar_diagram_code(pd), self.check(XO(tuple(X), tuple(O))))


@pytest.mark.parametrize('function', [alexander_polynomial, planar_diagram_code])
def test_refusals(function):
    with pytest.raises(ValueError, match='this grid has 2 components'):
        function(GridDiagram.from_xo([1, 2, 3, 4], [3, 4, 1, 2]))
    with pytest.raises(ValueError, match='this plat has 2 components'):
        function(plat(4, [1, 1]))
    with pytest.raises(ValueError, match='1-handles'):
        function(plat(2, [], num_one_handle=1, num_strands_per_handle=[2]))
    for other in ((4, [1, 1, 1]), TREFOIL, None):
        with pytest.raises(TypeError, match='Expected a GridDiagram or a PlatDiagram'):
            function(other)


def test_docstrings():
    result = doctest.testmod(knot_diagrams)
    assert result.attempted and not result.failed
