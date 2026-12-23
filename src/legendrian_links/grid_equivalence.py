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
from dataclasses import dataclass
from typing import Literal, NamedTuple

from .grid_diagrams import GridDiagram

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


def _reverse_columns(grid: XO) -> XO:
    """The grid with its columns in reverse order. Its L+ is the mirror image of L- of the grid."""
    return XO(grid.X[::-1], grid.O[::-1])


def _classical(X: Sequence[int], O: Sequence[int]) -> tuple[int, int]:
    """(tb, rot) of L+ of a grid of a knot. For L- give the grid with its columns in reverse order."""
    diagram = GridDiagram.from_xo(list(X), list(O))
    return diagram.tb()[0], diagram.rot()[0]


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


# ---- links ----

class Stabilization(NamedTuple):
    """The stabilization at the X of a column, numbered from 1, that leaves a corner empty (see stabilize)."""
    column: int
    corner: Corner


@dataclass(frozen=True)
class Link:
    """A link between two grids: stabilizations of one type of each (or none) that lie in one exchange class.

    A link of type I proves that the grids have the same L+, and a link of type II that they have the same L- (DS,
    Theorem 4.1). path goes from the stabilized grid_1 to the stabilized grid_2, both up to translation, by one
    exchange move at a time. Its grids are normal forms."""
    type: LinkType
    grid_1: XO
    grid_2: XO
    stabilizations_1: tuple[Stabilization, ...]
    stabilizations_2: tuple[Stabilization, ...]
    path: tuple[XO, ...]

    def reversed(self) -> Link:
        """The same link from grid_2 to grid_1."""
        return Link(self.type, self.grid_2, self.grid_1, self.stabilizations_2, self.stabilizations_1,
                    self.path[::-1])


class PathSearch(NamedTuple):
    """The outcome of a search: 'found', 'none' when there is no path, or 'limit' when the limit stopped it."""
    outcome: Literal['found', 'none', 'limit']
    path: tuple[bytes, ...] = ()


def _path_back(parents: dict[bytes, bytes | None], code: bytes | None) -> list[bytes]:
    """The codes from code back to where its side of the search started."""
    path = []
    while code is not None:
        path.append(code)
        code = parents[code]
    return path


def _find_path(start: bytes, goal: bytes, max_grids: int) -> PathSearch:
    """A path of swaps between two grids, given by their codes, searched from both ends at once. The side with the
    smaller frontier grows. If one side is exhausted, its whole exchange class was seen and there is no path. The
    limit is on the number of grids that both sides have seen together."""
    if start == goal:
        return PathSearch('found', (start,))
    parents: list[dict[bytes, bytes | None]] = [{start: None}, {goal: None}]
    frontiers = [[start], [goal]]
    while frontiers[0] and frontiers[1]:
        side = 0 if len(frontiers[0]) <= len(frontiers[1]) else 1
        ours, theirs = parents[side], parents[1 - side]
        frontier = []
        for code in frontiers[side]:
            for neighbour in _neighbours(code):
                if neighbour in ours:
                    continue
                if neighbour in theirs:
                    half, other_half = _path_back(ours, code)[::-1], _path_back(theirs, neighbour)
                    path = half + other_half
                    return PathSearch('found', tuple(path if side == 0 else path[::-1]))
                if len(ours) + len(theirs) >= max_grids:
                    return PathSearch('limit')
                ours[neighbour] = code
                frontier.append(neighbour)
        frontiers[side] = frontier
    return PathSearch('none')


def _corner_choices(
    link_type: LinkType, rot_1: int, number_1: int, rot_2: int, number_2: int
) -> list[tuple[list[Corner], list[Corner]]]:
    """The corners to try for number_1 stabilizations of one grid and number_2 of another, for a link of a type.

    rot_1 and rot_2 are the rotation numbers of the knots that the type does not keep. Exchange moves keep them, so
    they must agree after the stabilizations. Choices that use both corners evenly come first; the order is only a
    matter of speed."""
    up, down = CORNERS[link_type]
    choices = []
    for ups_1 in range(number_1 + 1):
        rot = rot_1 + 2 * ups_1 - number_1
        ups_2, odd = divmod(rot - rot_2 + number_2, 2)
        if not odd and 0 <= ups_2 <= number_2:
            unevenness = abs(2 * ups_1 - number_1) + abs(2 * ups_2 - number_2)
            choices.append((unevenness, ups_1, ups_2))
    return [([up] * ups_1 + [down] * (number_1 - ups_1), [up] * ups_2 + [down] * (number_2 - ups_2))
            for _, ups_1, ups_2 in sorted(choices)]


def _stabilize_first_column(grid: XO, corners: Sequence[Corner]) -> XO:
    """The grid stabilized at the X of column 1, once for each corner in turn."""
    for corner in corners:
        grid = stabilize(*grid, 1, corner)
    return grid


class LinkSearch(NamedTuple):
    """The outcome of find_link: 'found' with the link, 'none' when every search showed that there is no path, or
    'limit' when no link was found and the limit stopped at least one search."""
    outcome: Literal['found', 'none', 'limit']
    link: Link | None = None


def find_link(grid_1: XO, grid_2: XO, link_type: LinkType, stabilizations: int = 0, max_grids: int = 100_000
              ) -> LinkSearch:
    """Search for a link of the given type between two grids of knots.

    stabilizations is the number of stabilizations on the larger grid. The smaller one gets as many more as the sizes
    differ. They are all made at the X of the first column, and every choice of corners of the type that can give a
    link is tried. 'none' is about these stabilizations only: others, or more of them, may still give a link.
    max_grids limits each search for a path."""
    _check_grid(*grid_1)
    _check_grid(*grid_2)
    # The knots that the type keeps, and those whose rot it changes
    kept, changed = [[_classical(*grid) for grid in grids] for grids in (
        (grid_1, grid_2), (_reverse_columns(grid_1), _reverse_columns(grid_2)))][::1 if link_type == 'I' else -1]
    if kept[0] != kept[1]:
        return LinkSearch('none')
    larger = max(len(grid_1.X), len(grid_2.X)) + stabilizations
    limited = False
    for corners_1, corners_2 in _corner_choices(link_type, changed[0][1], larger - len(grid_1.X),
                                                changed[1][1], larger - len(grid_2.X)):
        search = _find_path(_code(*_stabilize_first_column(grid_1, corners_1)),
                            _code(*_stabilize_first_column(grid_2, corners_2)), max_grids)
        if search.outcome == 'found':
            return LinkSearch('found', Link(
                link_type, grid_1, grid_2, tuple(Stabilization(1, corner) for corner in corners_1),
                tuple(Stabilization(1, corner) for corner in corners_2), tuple(map(_xo_from_code, search.path))))
        limited |= search.outcome == 'limit'
    return LinkSearch('limit' if limited else 'none')
