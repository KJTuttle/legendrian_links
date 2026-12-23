"""Comparing two Legendrian knots by the moves between their grid diagrams.

The source, called DS below, is I. Dynnikov and V. Shastin, "Distinguishing Legendrian knots with trivial
orientation-preserving symmetry group", arXiv:1810.06460v4 (Algebr. Geom. Topol. 23 (2023), 1849-1889).

Conventions. A grid R is written as GridDiagram.from_xo reads it by default: X[i] and O[i] are the rows of the X and
the O in a column, columns numbered from the left and rows from the bottom, both from 1. The X is the positive vertex of
DS and the O the negative one. Grids are taken up to translation, that is cyclic permutation of the columns and of the
rows (DS, Section 4). A grid gives two Legendrian knots (DS, p. 8):

- L+(R), the knot of the front that GridDiagram makes of R;
- L-(R), Legendrian for the mirror image of the standard contact structure. The front that GridDiagram makes of the grid
  with its columns in reverse order, X[::-1] and O[::-1], is the mirror image of L-(R). So two grids have the same L- if
  and only if their column reversals have the same L+.

Moves. An exchange move (DS, Definition 4.2) keeps the size of the grid, L+ and L-. A stabilization (DS, Definition
4.3) of type I keeps L+ and one of type II keeps L-.
"""
from __future__ import annotations

from collections.abc import Iterator, Sequence
from typing import Literal, NamedTuple

MAX_SIZE = 255    # the largest grid whose code (_code) is made: its entries are bytes

Corner = Literal['NE', 'NW', 'SE', 'SW']
LinkType = Literal['I', 'II']

# The empty corners of the stabilizations of each type (DS, Definition 4.3 and the table on p. 8), with rows from the
# bottom. Of the knot that the type does not keep, a stabilization at an X lowers tb by 1, and it changes rot, in the
# sign of GridDiagram.rot, by +1 for the first corner and by -1 for the second (DS, p. 9).
CORNERS: dict[LinkType, tuple[Corner, Corner]] = {'I': ('NE', 'SW'), 'II': ('NW', 'SE')}


class XO(NamedTuple):
    """The rows of the X's and of the O's of a grid, column by column, as GridDiagram.from_xo reads them by default."""
    X: tuple[int, ...]
    O: tuple[int, ...]


class TooManyGrids(Exception):
    """An exchange class has more grids than the limit."""


# ---- grids up to translation ----

def _is_grid(X: Sequence[int], O: Sequence[int]) -> bool:
    """Whether X and O list each row 1, ..., n once, with the X and the O of each column in different rows."""
    rows = list(range(1, len(X) + 1))
    return bool(rows) and sorted(X) == rows and sorted(O) == rows and all(x != o for x, o in zip(X, O, strict=True))


def _check_grid(X: Sequence[int], O: Sequence[int]) -> None:
    if not _is_grid(X, O):
        raise ValueError("X and O must each list the rows 1, ..., n once, and differ in every column")


def _code(X: Sequence[int], O: Sequence[int]) -> bytes:
    """The same bytes for two grids of one size exactly when they differ by a translation.

    The differences o_1 - x_1, x_2 - x_1, o_2 - x_2, x_3 - x_2, ..., o_n - x_n, x_1 - x_n mod n fix the grid up to
    a cyclic permutation of the rows. Permuting the columns rotates them two at a time, and the code is the least
    rotation."""
    n = len(X)
    if n > MAX_SIZE:
        raise ValueError(f"The grid has size {n}, and grids are compared up to size {MAX_SIZE}")
    differences = bytearray(2 * n)
    for c in range(n):
        differences[2 * c] = (O[c] - X[c]) % n
        differences[2 * c + 1] = (X[c + 1 - n] - X[c]) % n
    twice = bytes(differences) * 2
    return min([twice[k:k + 2 * n] for k in range(0, 2 * n, 2)])


def _rows_from_code(code: bytes) -> tuple[list[int], list[int]]:
    """X and O, with rows numbered from 0, of the grid with this code whose first X is in row 0."""
    n = len(code) // 2
    X, O = [], []
    x = 0
    for c in range(n):
        X.append(x)
        O.append((x + code[2 * c]) % n)
        x = (x + code[2 * c + 1]) % n
    return X, O


def _xo_from_code(code: bytes) -> XO:
    X, O = _rows_from_code(code)
    return XO(tuple(x + 1 for x in X), tuple(o + 1 for o in O))


def normal_form(X: Sequence[int], O: Sequence[int]) -> XO:
    """One grid chosen among the translates of a grid, so two grids have the same normal form exactly when they differ
    by cyclic permutations of the columns and of the rows.

    >>> normal_form([3, 5, 2, 4, 1], [4, 1, 3, 5, 2]) == normal_form([1, 3, 5, 2, 4], [2, 4, 1, 3, 5])
    True
    """
    _check_grid(X, O)
    return _xo_from_code(_code(X, O))


# ---- stabilizations ----

def stabilize(X: Sequence[int], O: Sequence[int], column: int, corner: Corner) -> XO:
    """The stabilization of a grid at the X of a column (numbered from 1) with the given corner empty.

    The column and the row of the X become two each. In the 2 x 2 square where they meet, the corner opposite the empty
    one gets an O and the other two an X. The old O of the column and the old O of the row go to the new column and the
    new row that lack one. The type is I if the empty corner is NE or SW, which keeps L+, and II if it is NW or SE,
    which keeps L- (DS, Definition 4.3 and the table on p. 8).

    >>> stabilize([3, 5, 2, 4, 1], [4, 1, 3, 5, 2], 1, 'NE')
    XO(X=(4, 3, 6, 2, 5, 1), O=(3, 5, 1, 4, 6, 2))
    """
    _check_grid(X, O)
    if not 1 <= column <= len(X):
        raise ValueError(f"There is no column {column} in a grid of size {len(X)}")
    if corner not in ('NE', 'NW', 'SE', 'SW'):
        raise ValueError(f"The empty corner must be 'NE', 'NW', 'SE' or 'SW', not {corner!r}")
    c = column - 1
    row = X[c]
    empty_row, full_row = (row + 1, row) if corner[0] == 'N' else (row, row + 1)
    new_X = [x + (x > row) for x in X]
    # The row with the empty corner has no O in the square, so it keeps the old O of the row
    new_O = [empty_row if o == row else o + (o > row) for o in O]
    # (X, O) of the new column with the empty corner, and of the one with the O of the square
    with_empty, with_o = (full_row, new_O[c]), (empty_row, full_row)
    pair = (with_empty, with_o) if corner[1] == 'W' else (with_o, with_empty)
    new_X[c:c + 1], new_O[c:c + 1] = [x for x, _ in pair], [o for _, o in pair]
    return XO(tuple(new_X), tuple(new_O))


# ---- exchange moves ----

def _unlinked(a: int, b: int, c: int, d: int) -> bool:
    """Whether a, b, c, d are four different points of a circle and c, d lie in the same arc between a and b."""
    if a > b:
        a, b = b, a
    return a != c and a != d and b != c and b != d and (a < c < b) == (a < d < b)


def _swaps(X: Sequence[int], O: Sequence[int]) -> Iterator[tuple[list[int], list[int]]]:
    """The exchange moves of a grid that swap two neighbouring columns or rows, with rows numbered from 0. The last
    column is a neighbour of the first, and the same for rows. See exchange_moves."""
    n = len(X)
    for c in range(n):
        d = (c + 1) % n
        if _unlinked(X[c], O[c], X[d], O[d]):
            new_X, new_O = list(X), list(O)
            new_X[c], new_X[d] = X[d], X[c]
            new_O[c], new_O[d] = O[d], O[c]
            yield new_X, new_O
    column_of_x, column_of_o = [0] * n, [0] * n
    for c in range(n):
        column_of_x[X[c]] = column_of_o[O[c]] = c
    for r in range(n):
        s = (r + 1) % n
        if _unlinked(column_of_x[r], column_of_o[r], column_of_x[s], column_of_o[s]):
            new_X, new_O = list(X), list(O)
            new_X[column_of_x[r]], new_X[column_of_x[s]] = s, r
            new_O[column_of_o[r]], new_O[column_of_o[s]] = s, r
            yield new_X, new_O


def exchange_moves(X: Sequence[int], O: Sequence[int]) -> list[XO]:
    """The grids that one swap of two neighbouring columns, or of two neighbouring rows, makes of a grid. The last
    column is a neighbour of the first, and the last row of the first.

    Two neighbouring columns with corners in rows {a, b} and {c, d} may be swapped if the four rows are different and
    c, d lie in the same one of the two arcs into which a, b cut the circle of rows. Then the rectangle between the
    columns over the other arc is empty, and the swap is an exchange move (DS, Definition 4.2). Conversely, every
    exchange move is a chain of moves that take an edge past at most one other (I. Dynnikov, "Transverse-Legendrian
    links", arXiv:1911.11806v1, start of the proof of Proposition 5.4), and these are swaps up to translation.

    >>> len(exchange_moves([3, 5, 2, 4, 1], [4, 1, 3, 5, 2])), exchange_moves([5, 4, 3, 2, 1], [2, 1, 5, 4, 3])
    (5, [])
    """
    _check_grid(X, O)
    return [XO(tuple(x + 1 for x in new_X), tuple(o + 1 for o in new_O))
            for new_X, new_O in _swaps([x - 1 for x in X], [o - 1 for o in O])]


def _neighbours(code: bytes) -> list[bytes]:
    """The codes of the grids one swap away from the grid with this code."""
    return [_code(X, O) for X, O in _swaps(*_rows_from_code(code))]


def _exchange_codes(start: bytes, max_grids: int) -> set[bytes]:
    """The codes of the complete exchange class of the grid with code start, or TooManyGrids."""
    seen = {start}
    todo = [start]
    while todo:
        for code in _neighbours(todo.pop()):
            if code not in seen:
                if len(seen) >= max_grids:
                    raise TooManyGrids(f"The exchange class has more than max_grids = {max_grids} grids")
                seen.add(code)
                todo.append(code)
    return seen


def exchange_class(X: Sequence[int], O: Sequence[int], max_grids: int = 100_000) -> frozenset[XO]:
    """The exchange class of a grid: the normal forms of all grids that exchange moves reach from it, itself included.
    Raises TooManyGrids if there are more than max_grids, so what is returned is always the whole class.

    >>> sorted(exchange_class([5, 4, 3, 2, 1], [2, 1, 5, 4, 3])) == [normal_form([5, 4, 3, 2, 1], [2, 1, 5, 4, 3])]
    True
    """
    _check_grid(X, O)
    if max_grids < 1:
        raise ValueError(f"max_grids must be at least 1, not {max_grids}")
    return frozenset(_xo_from_code(code) for code in _exchange_codes(_code(X, O), max_grids))
