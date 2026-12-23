"""Angle structures on ideal triangulations, which prove that a manifold is hyperbolic.

An ideal triangulation with n tetrahedra of a 3-manifold whose boundary consists of tori has n edges. The six dihedral
angles of a tetrahedron come in three pairs of opposite edges, and the two angles of a pair are equal. An angle
structure is a choice of these 3n angles, all positive, such that the three angles of each tetrahedron add up to pi and
the angles around each edge of the triangulation add up to 2 pi (FG, Definition 3.1). Angles are fractions of pi here.

Theorem (Casson; FG, Theorem 1.1). If an ideal triangulation of an orientable 3-manifold whose boundary consists of
tori has an angle structure, the manifold has a complete hyperbolic metric.

FG is D. Futer and F. Gueritaud, "From angled triangulations to hyperbolic structures", arXiv:1004.0440v2.
"""
from __future__ import annotations

from collections.abc import Sequence
from fractions import Fraction
from operator import index


def _checked_equations(edge_equations: Sequence[Sequence[int]]) -> list[list[int]]:
    """The rows as lists of int. Raises ValueError if they cannot be the edge equations of a triangulation."""
    n = len(edge_equations)
    if not n:
        raise ValueError("There must be at least one edge equation")
    rows = []
    for number, row in enumerate(edge_equations):
        try:
            entries = [index(entry) for entry in row]
        except TypeError:
            raise ValueError(f"Row {number} has an entry that is not an integer") from None
        if len(entries) != 3 * n:
            raise ValueError(f"There are {n} rows, one for each edge, so there are {n} tetrahedra and each row "
                             f"must have {3 * n} entries, but row {number} has {len(entries)}")
        if min(entries) < 0:
            raise ValueError(f"Row {number} has a negative entry")
        rows.append(entries)
    for number, column in enumerate(zip(*rows, strict=True)):
        if sum(column) != 2:
            raise ValueError(f"Column {number} adds up to {sum(column)} and not to 2, the number of edges of a "
                             "tetrahedron that have this angle. Rows for the cusps must be left out")
    return rows


def _pivot(rows: list[list[Fraction]], costs: list[Fraction], basis: list[int], leaving: int, entering: int) -> None:
    """Make column entering the basic one of row leaving, in place."""
    factor = rows[leaving][entering]
    rows[leaving] = [x / factor for x in rows[leaving]]
    for row in (*rows[:leaving], *rows[leaving + 1:], costs):
        if factor := row[entering]:
            row[:] = [x - factor * y for x, y in zip(row, rows[leaving], strict=True)]
    basis[leaving] = entering


def _maximize(rows: list[list[Fraction]], costs: list[Fraction], basis: list[int]) -> None:
    """The simplex method with Bland's rule, which does not cycle, in place on a tableau with a feasible basis.

    Each row is an equation, with its right side last, that gives the variable basis[row] in terms of those not in the
    basis. costs has the objective in terms of the latter, and last minus its value. It must be bounded."""
    while True:
        entering = next((j for j, cost in enumerate(costs[:-1]) if cost > 0), None)
        if entering is None:
            return
        _, _, leaving = min((row[-1] / row[entering], basis[i], i) for i, row in enumerate(rows) if row[entering] > 0)
        _pivot(rows, costs, basis, leaving, entering)


def angle_structure(edge_equations: Sequence[Sequence[int]]) -> list[Fraction] | None:
    """An angle structure on an ideal triangulation, as 3n fractions of pi, or None if there is none.

    There is one row for each of the n edges of the triangulation, of length 3n: how often each of the 3n angles occurs
    around that edge. Columns 3t, 3t + 1 and 3t + 2 belong to the three pairs of opposite edges of tetrahedron t, in any
    order. Every column adds up to 2, as a pair has two edges.

    If the rows come from an ideal triangulation of the complement of a knot, an angle structure proves by Casson's
    theorem that the knot is hyperbolic. So it is neither a torus knot nor a satellite. None proves nothing: another
    triangulation of the same complement may have an angle structure, and for a hyperbolic link in S^3 some
    triangulation has one (Hodgson, Rubinstein and Segerman, arXiv:1111.3168, Corollary 1.2).

    This function cannot check that the rows come from the complement of a given knot, or from a triangulation at all.
    The caller answers for that.

    The linear problem is decided exactly. Each angle is written as s + y with s, y >= 0, and the simplex method in
    fractions finds the largest s. There is an angle structure exactly when it is positive. The solution returned makes
    the smallest angle as large as possible, and it is checked in the equations.

    Raises ValueError for no rows, entries that are not integers >= 0, rows of a length other than 3n, and a column that
    does not add up to 2, as when the rows for the cusps are still there.

    >>> [str(angle) for angle in angle_structure([[0, 2, 1, 0, 2, 1], [2, 0, 1, 2, 0, 1]])]    # the figure eight knot
    ['1/3', '1/3', '1/3', '1/3', '1/3', '1/3']
    >>> angle_structure([[2, 1, 2, 2, 2, 1], [0, 1, 0, 0, 0, 1]]) is None    # a trefoil
    True
    """
    edges = _checked_equations(edge_equations)
    n = len(edges)
    tetrahedra = [[int(j // 3 == t) for j in range(3 * n)] for t in range(n)]
    equations = [(row, 1) for row in tetrahedra] + [(row, 2) for row in edges]
    # The variables are the y and then s. Each row starts with a variable of its own in the basis, numbered after them,
    # that must become 0. When it leaves the basis, it is dropped.
    n_variables = 3 * n + 1
    rows = [[Fraction(x) for x in (*row, sum(row), total)] for row, total in equations]
    basis = [n_variables + i for i in range(len(rows))]
    costs = [sum(column, Fraction(0)) for column in zip(*rows, strict=True)]    # last: the sum of these variables
    _maximize(rows, costs, basis)
    if costs[-1]:
        return None
    for i in reversed(range(len(rows))):
        if basis[i] >= n_variables:
            entering = next((j for j, x in enumerate(rows[i][:-1]) if x), None)
            if entering is None:    # the equation follows from the others
                del rows[i], basis[i]
            else:
                _pivot(rows, costs, basis, i, entering)
    costs = [Fraction(j == n_variables - 1) for j in range(n_variables + 1)]
    if n_variables - 1 in basis:
        costs = [x - y for x, y in zip(costs, rows[basis.index(n_variables - 1)], strict=True)]
    _maximize(rows, costs, basis)
    values = [Fraction(0)] * n_variables
    for variable, row in zip(basis, rows, strict=True):
        values[variable] = row[-1]
    *differences, smallest = values
    if smallest <= 0:
        return None
    angles = [smallest + y for y in differences]
    if min(angles) <= 0 or any(sum(x * angle for x, angle in zip(row, angles, strict=True)) != total
                               for row, total in equations):
        raise RuntimeError("The solution found does not solve the equations")
    return angles
