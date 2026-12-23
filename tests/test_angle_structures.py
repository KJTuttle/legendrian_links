"""Angle structures (angle_structures.py)."""
import doctest
import random
import unittest
from fractions import Fraction
from itertools import batched, combinations
from unittest import mock

import numpy as np

from legendrian_links import angle_structures
from legendrian_links.angle_structures import angle_structure

FIGURE_EIGHT = [[0, 2, 1, 0, 2, 1], [2, 0, 1, 2, 0, 1]]
TREFOIL = [[2, 1, 2, 2, 2, 1], [0, 1, 0, 0, 0, 1]]
K9_42 = [[1, 1, 0, 1, 0, 0, 1, 0, 1, 0, 1, 1, 1, 0, 1], [0, 0, 0, 0, 1, 0, 0, 2, 0, 1, 0, 0, 0, 0, 1],
         [0, 1, 0, 0, 0, 2, 1, 0, 0, 0, 0, 0, 0, 0, 0], [1, 0, 0, 1, 0, 0, 0, 0, 1, 1, 0, 1, 1, 1, 0],
         [0, 0, 2, 0, 1, 0, 0, 0, 0, 0, 1, 0, 0, 1, 0]]


def is_angle_structure(angles, edges):
    return (all(isinstance(angle, Fraction) and angle > 0 for angle in angles)
            and all(sum(three) == 1 for three in batched(angles, 3))
            and all(sum(x * angle for x, angle in zip(row, angles, strict=True)) == 2 for row in edges))


def random_equations(rng, n):
    """n rows of length 3n whose columns add up to 2. They need not come from a triangulation."""
    rows = [[0] * (3 * n) for _ in range(n)]
    for column in range(3 * n):
        for _ in range(2):
            rows[rng.randrange(n)][column] += 1
    return rows


def solve(columns, right_side):
    """The solution of a linear system given by its columns, in fractions, or None if there is none or more than one."""
    rows = [[Fraction(x) for x in row] for row in zip(*columns, right_side, strict=True)]
    for k in range(len(columns)):
        pivot = next((i for i in range(k, len(rows)) if rows[i][k]), None)
        if pivot is None:
            return None
        rows[k], rows[pivot] = rows[pivot], rows[k]
        rows[k] = [x / rows[k][k] for x in rows[k]]
        rows = [row if i == k else [x - row[k] * y for x, y in zip(row, rows[k], strict=True)]
                for i, row in enumerate(rows)]
    return None if any(row[-1] for row in rows[len(columns):]) else [row[-1] for row in rows[:len(columns)]]


def largest_smallest_angle(edges):
    """The largest s for which there are angles >= s >= 0 that solve the equations, or None. With angles s + y it is
    reached at a vertex of the set of all (s, y) >= 0, where the columns of the nonzero variables are independent. So
    every set of columns is tried."""
    n = len(edges)
    equations = [[int(j // 3 == t) for j in range(3 * n)] for t in range(n)] + edges
    columns = [[sum(row) for row in equations], *map(list, zip(*equations, strict=True))]
    found = []
    for size in range(2 * n + 1):
        for chosen in combinations(columns[1:], size):
            for with_s in ([], [columns[0]]):
                solution = solve([*with_s, *chosen], [1] * n + [2] * n)
                if solution and min(solution) >= 0:
                    found.append(solution[0] if with_s else 0)
    return max(found, default=None)


class TestAngleStructure(unittest.TestCase):
    def test_knots(self):
        self.assertEqual(angle_structure(FIGURE_EIGHT), [Fraction(1, 3)] * 6)
        self.assertTrue(is_angle_structure(angle_structure(K9_42), K9_42))
        self.assertIsNone(angle_structure(TREFOIL))

    def test_equations_without_a_solution(self):
        """The three angles of the first tetrahedron would have to add up to 1 and to 2."""
        self.assertIsNone(angle_structure([[1, 1, 1, 2, 2, 2], [1, 1, 1, 0, 0, 0]]))

    def test_the_order_does_not_matter(self):
        rng = random.Random(42)
        for edges in (FIGURE_EIGHT, K9_42, TREFOIL):
            n = len(edges)
            smallest = {min(angle_structure(edges) or [0])}
            for _ in range(6):
                rows = rng.sample(edges, n)
                columns = [3 * t + k for t in rng.sample(range(n), n) for k in rng.sample(range(3), 3)]
                permuted = [[row[column] for column in columns] for row in rows]
                angles = angle_structure(permuted)
                self.assertTrue(angles is None or is_angle_structure(angles, permuted))
                smallest.add(min(angles or [0]))
            self.assertEqual(len(smallest), 1)

    def test_against_every_vertex(self):
        rng = random.Random(1004)
        outcomes = {'none': 0, 'zero': 0, 'positive': 0}
        for k in range(120):
            edges = random_equations(rng, 3 if k % 24 == 0 else 2)
            expected = largest_smallest_angle(edges)
            angles = angle_structure(edges)
            if angles is None:
                self.assertIn(expected, (None, 0), edges)
            else:
                self.assertTrue(is_angle_structure(angles, edges))
                self.assertEqual(min(angles), expected, edges)
            outcomes['none' if expected is None else 'positive' if expected else 'zero'] += 1
        self.assertGreater(min(outcomes.values()), 2, outcomes)

    def test_other_integers(self):
        self.assertEqual(angle_structure(np.array(FIGURE_EIGHT)), angle_structure(FIGURE_EIGHT))

    def test_refusals(self):
        first, second = FIGURE_EIGHT
        cusp = [[1, 0, 0, 0, 1, 0], [0, 0, 0, 0, 2, 2]]
        for edges, message in (
                ([], 'at least one'),
                ([first, [2, 0, 1.0, 2, 0, 1]], 'Row 1 has an entry that is not an integer'),
                ([[0, 2, Fraction(1), 0, 2, 1], second], 'Row 0 has an entry that is not an integer'),
                ([[0, 3, 1, 0, 2, 1], [2, -1, 1, 2, 0, 1]], 'Row 1 has a negative entry'),
                ([first, second[:5]], 'must have 6 entries, but row 1 has 5'),
                ([first, second, *cusp], 'must have 12 entries, but row 0 has 6'),
                ([[*row, *[0] * 6] for row in FIGURE_EIGHT + cusp], 'Column 0 adds up to 3 and not to 2'),
                ([first, first], 'Column 0 adds up to 0 and not to 2')):
            with self.assertRaisesRegex(ValueError, message):
                angle_structure(edges)

    def test_a_wrong_solution_is_noticed(self):
        """If the maximization stops too early, the solution is not returned."""
        maximize = angle_structures._maximize

        def then_change_a_value(rows, costs, basis):
            maximize(rows, costs, basis)
            if not costs[-1]:
                return
            rows[0][-1] += Fraction(1, 7)
        with mock.patch.object(angle_structures, '_maximize', then_change_a_value), \
                self.assertRaisesRegex(RuntimeError, 'does not solve'):
            angle_structure(K9_42)


def test_docstrings():
    result = doctest.testmod(angle_structures)
    assert result.attempted and not result.failed
