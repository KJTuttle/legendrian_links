"""The Alexander polynomial and the planar diagram code of a knot given by a grid or by a plat.

A grid is written as GridDiagram.from_xo reads it by default: X[c] and O[c] are the rows of the X and the O in a column,
columns numbered from the left and rows from the bottom, both from 1. The knot goes from the X to the O along a column
and from the O to the X along a row, and the vertical segments pass over. A plat goes through PlatDiagram.to_grid, which
keeps the knot.

OSS is P. Ozsvath, A. Stipsicz and Z. Szabo, "Grid Homology for Knots and Links" (AMS, 2015).
"""
from __future__ import annotations

from collections.abc import Sequence
from itertools import accumulate
from math import factorial

from .grid_diagrams import GridDiagram
from .grid_moves import XO
from .plat_diagram import PlatDiagram


def _oriented_grid(diagram: GridDiagram | PlatDiagram) -> GridDiagram:
    """A grid as it is, or the grid that a plat is converted to. Raises TypeError for anything else, and ValueError for
    a plat with 1-handles."""
    if not isinstance(diagram, (GridDiagram, PlatDiagram)):
        raise TypeError(f"Expected a GridDiagram or a PlatDiagram, not {type(diagram).__name__}: make one with "
                        "GridDiagram.from_xo(X, O) or PlatDiagram(n_strands, front_crossings)")
    # Not diagram.grid_diagram: a plat made from a grid can have the other orientation
    return diagram.to_grid() if isinstance(diagram, PlatDiagram) else diagram


def link_grid(diagram: GridDiagram | PlatDiagram) -> XO:
    """The X and O of a grid, or of the grid that a plat is converted to, with any number of components. Raises
    TypeError for anything else, and ValueError for a plat with 1-handles."""
    X, O = _oriented_grid(diagram).to_xo()
    return XO(tuple(X), tuple(O))


def knot_grid(diagram: GridDiagram | PlatDiagram) -> XO:
    """The X and O of a grid of a knot, or of the grid that a plat of a knot is converted to. Raises TypeError or
    ValueError for anything else."""
    grid = _oriented_grid(diagram)
    if len(grid.components) != 1:
        kind = 'plat' if isinstance(diagram, PlatDiagram) else 'grid'
        raise ValueError(f"The theorems used here are about knots, and this {kind} has {len(grid.components)} "
                         "components")
    X, O = grid.to_xo()
    return XO(tuple(X), tuple(O))


# ---- the Alexander polynomial ----

def _winding_numbers(grid: XO) -> list[list[int]]:
    """How often the knot goes clockwise around each lattice point of a grid. Entry [r][c] is for the point at the
    bottom edge of row r + 1 and the left edge of column c + 1."""
    windings = []
    for row in range(1, len(grid.X) + 1):
        winding, along_row = 0, []
        for x, o in zip(*grid, strict=True):
            along_row.append(winding)
            if min(x, o) < row <= max(x, o):    # the column goes past this height, upwards if o > x
                winding += 1 if o > x else -1
        windings.append(along_row)
    return windings


def _determinant(matrix: Sequence[Sequence[int]]) -> int:
    """The determinant of a square integer matrix by fraction-free (Bareiss) elimination: after k steps the entries
    are minors of size k + 1, so each division is exact."""
    rows = [list(row) for row in matrix]
    sign, previous = 1, 1
    while len(rows) > 1:
        pivot = next((i for i, row in enumerate(rows) if row[0]), None)
        if pivot is None:
            return 0
        if pivot:
            rows[0], rows[pivot] = rows[pivot], rows[0]
            sign = -sign
        top = rows[0]
        rows = [[(top[0] * x - row[0] * y) // previous for x, y in zip(row[1:], top[1:], strict=True)]
                for row in rows[1:]]
        previous = top[0]
    return sign * rows[0][0]


def _balanced_digits(number: int, bits: int) -> list[int]:
    """The digits of a number in base B = 2^bits, lowest first, each from -B/2 + 1 to B/2."""
    base = 1 << bits
    digits = []
    while number:
        digit = number % base
        if digit > base // 2:
            digit -= base
        digits.append(digit)
        number = (number - digit) >> bits
    return digits


def _divide_by_one_minus_t(coefficients: Sequence[int]) -> list[int]:
    """The quotient of a polynomial, given by its coefficients from power 0 up, by 1 - t."""
    quotient = list(accumulate(coefficients))
    if quotient and quotient.pop():
        raise RuntimeError("The determinant of the grid matrix divided by a power of 1 - t leaves a remainder")
    return quotient


def _normal_form(coefficients: Sequence[int]) -> dict[int, int]:
    """The Alexander polynomial of a knot from its coefficients up to a sign and a power of t, in the form that
    alexander_polynomial returns."""
    powers = [power for power, c in enumerate(coefficients) if c]
    trimmed = coefficients[powers[0]:powers[-1] + 1] if powers else []
    sign = sum(trimmed)
    if sign not in (1, -1) or trimmed != trimmed[::-1]:
        raise RuntimeError(f"The polynomial with coefficients {list(trimmed)} is not symmetric with value 1 or -1 at "
                           "t = 1, so it is not the Alexander polynomial of a knot")
    return {power: sign * c for power, c in enumerate(trimmed) if c}


def alexander_polynomial(diagram: GridDiagram | PlatDiagram) -> dict[int, int]:
    """The Alexander polynomial D of a knot, as {power of t: coefficient} in increasing order without zeros. The powers
    start at 0, D is symmetric and D(1) = 1, which fixes D among its multiples by a sign and a power of t.

    Let n be the size of the grid and w the winding number of the knot at a lattice point. The determinant of the
    n x n matrix of the t^(-w) is D up to a sign, a power of t and the factor (1 - t)^(n - 1) (OSS, Definition 3.3.4 and
    Theorem 3.3.6). The sign of w does not matter, as D is symmetric. The determinant is a sum of n! terms, each a power
    of t up to sign, so no coefficient is above n! in absolute value. After a shift of the powers it is computed at one
    integer t = B > 2 n!, and the coefficients are its digits in base B between -B/2 and B/2.

    Raises TypeError or ValueError as knot_grid does for anything but a knot given by a grid or by a plat without
    1-handles, and RuntimeError if the result does not have the form above, which would be a bug.

    >>> alexander_polynomial(GridDiagram.from_xo([8, 4, 3, 2, 5, 7, 6, 1], [2, 1, 7, 6, 8, 4, 3, 5]))    # 9_42
    {0: -1, 1: 2, 2: -1, 3: 2, 4: -1}
    >>> alexander_polynomial(PlatDiagram(4, [1, 1, 1]))    # a trefoil
    {0: 1, 1: -1, 2: 1}
    """
    grid = knot_grid(diagram)
    size = len(grid.X)
    windings = _winding_numbers(grid)
    highest = max(map(max, windings))
    bits = (2 * factorial(size)).bit_length()    # B = 2^bits
    determinant = _determinant([[1 << bits * (highest - w) for w in row] for row in windings])
    coefficients = _balanced_digits(determinant, bits)
    for _ in range(size - 1):
        coefficients = _divide_by_one_minus_t(coefficients)
    return _normal_form(coefficients)


# ---- the planar diagram code ----

def planar_diagram_code(diagram: GridDiagram | PlatDiagram) -> list[list[int]]:
    """The planar diagram code of a knot: its c crossings as lists [i, j, k, l] of arcs.

    The crossings cut the knot into 2c arcs, numbered 0, ..., 2c - 1 along it. At a crossing i is the incoming under
    arc, and j, k, l follow counterclockwise, so k is the outgoing under arc. This is the convention of KnotTheory
    (katlas.org, "Planar Diagrams"), which numbers the arcs from 1. It gives another program exactly this knot, and not
    its mirror image. The crossings are listed in the order in which the knot goes under.

    A diagram without crossings, which is an unknot, gives an empty list. Raises TypeError or ValueError as knot_grid
    does for anything but a knot given by a grid or by a plat without 1-handles.

    >>> planar_diagram_code(GridDiagram.from_xo([1, 2, 3, 4, 5], [4, 5, 1, 2, 3]))    # a left-handed trefoil
    [[0, 3, 1, 4], [2, 5, 3, 0], [4, 1, 5, 2]]
    """
    X, O = knot_grid(diagram)
    column_of_x, column_of_o = ({row: column for column, row in enumerate(rows)} for rows in (X, O))
    # The crossings as (column, row) in the order in which the knot passes them, and whether it goes up or right there
    passes: list[tuple[tuple[int, int], bool, bool]] = []    # (crossing, over or not, up or right)
    column = 0
    for _ in X:
        start, row = X[column], O[column]
        step = 1 if row > start else -1
        passes += [((column, r), True, step == 1) for r in range(start + step, row, step)
                   if min(column_of_x[r], column_of_o[r]) < column < max(column_of_x[r], column_of_o[r])]
        start, column = column, column_of_x[row]
        step = 1 if column > start else -1
        passes += [((c, row), False, step == 1) for c in range(start + step, column, step)
                   if min(X[c], O[c]) < row < max(X[c], O[c])]
    # Pass number k leads from arc k to the next arc
    arcs = {(crossing, over): (k, (k + 1) % len(passes), forward) for k, (crossing, over, forward) in enumerate(passes)}
    code = []
    for crossing, over, _ in passes:
        if over:
            continue
        incoming, outgoing, right = arcs[crossing, False]
        below, above, up = arcs[crossing, True]
        if not up:
            below, above = above, below
        # Counterclockwise from the left come below, right and above, and from the right above, left and below
        code.append([incoming, below, outgoing, above] if right else [incoming, above, outgoing, below])
    return code
