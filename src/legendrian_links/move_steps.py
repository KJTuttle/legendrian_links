"""The moves behind an answer of compare_legendrian_knots, step by step, with a picture before and after each move.

describe_steps turns the certificate of an answer into sections of steps. It adds no mathematics: it checks the
certificate, writes its moves out one at a time, and checks every step before it returns them.

Grids. The conventions are those of grid_equivalence.py: X[i] and O[i] are the rows of the X and the O in a column,
columns numbered from the left and rows from the bottom, both from 1. L+ and L- are explained there too. The grids in
the path of a Link are normal forms, so two neighbours can look quite different. Here one grid is drawn and changed, and
each picture differs from the one before only by the move:

- Every column and every row of the drawn grid has a name, a number that moves along with it. So one edge can be
  followed through all steps. A stabilization gives names to one new column and one new row. The new column is the one
  that gets the O of the small square, and so is the new row. The other column and row keep their O, and their names.
- An exchange on the path becomes a swap of two neighbouring columns or rows of the drawn grid with the same normal
  form. If only the last and the first one will do, the grid is shifted by one before, so that they are side by side.
- The stabilizations of a Link refer to its grids as they are stored. So the grid is shifted to that position before
  them. Those of the second grid are undone in reverse order.

A shift is a cyclic permutation of the columns and of the rows. It keeps the Legendrian knot (Ozsvath, Szabo and
Thurston, arXiv:math/0611841, Lemma 4.3 and Proposition 4.4).
"""
from __future__ import annotations

from collections.abc import Sequence
from dataclasses import dataclass, replace
from functools import cached_property
from itertools import pairwise
from typing import Literal, assert_never

from .grid_diagrams import GridDiagram
from .grid_equivalence import (
    Chain,
    Comparison,
    Link,
    Reason,
    SeparatedGrids,
    _classical,
    _reverse_columns,
    check_certificate,
)
from .grid_moves import (
    XO,
    Corner,
    LinkType,
    TooManyGrids,
    _unlinked,
    exchange_class,
    exchange_moves,
    normal_form,
    stabilize,
)
from .knot_diagrams import knot_grid
from .plat_diagram import PlatDiagram

Names = tuple[int, ...]
Line = Literal['column', 'row']
LINES: tuple[Line, Line] = 'column', 'row'


# ---- pictures ----

@dataclass(frozen=True)
class GridPicture:
    """A grid as it is drawn, with a name for each column, from the left, and for each row, from the bottom. The marked
    ones, given by their names, take part in the move."""
    X: tuple[int, ...]
    O: tuple[int, ...]
    columns: Names
    rows: Names
    marked_columns: Names = ()
    marked_rows: Names = ()

    @property
    def grid(self) -> XO:
        """The grid without names and marks."""
        return XO(self.X, self.O)

    @property
    def size(self) -> int:
        """The number of columns."""
        return len(self.X)

    @cached_property
    def crossings(self) -> tuple[tuple[int, int], ...]:
        """The (column, row) of each crossing. The vertical edge passes over the horizontal one."""
        diagram = GridDiagram.from_xo(list(self.X), list(self.O))
        return tuple((column + 1, self.size - row) for _, _, column, row in diagram.crossings())

    @cached_property
    def classical(self) -> tuple[int, int]:
        """(tb, rot) of L+, the Legendrian knot of the front of the grid."""
        return _classical(*self.grid)

    @cached_property
    def classical_minus(self) -> tuple[int, int]:
        """(tb, rot) for L-, which are those of L+ of the grid with its columns in reverse order. The front of that grid
        is the mirror image of L-."""
        return _classical(*_reverse_columns(self.grid))


def _plain(picture: GridPicture) -> GridPicture:
    """The picture without marks."""
    return replace(picture, marked_columns=(), marked_rows=())


def _drawn(grid: XO, first_name: int) -> GridPicture:
    """A grid with the names first_name, first_name + 1, ... for its columns, and the same for its rows."""
    names = tuple(range(first_name, first_name + len(grid.X)))
    return GridPicture(*grid, names, names)


# ---- moves ----

@dataclass(frozen=True)
class Shift:
    """A cyclic permutation. The first columns go from the left edge to the right edge, or, if columns is negative, the
    last -columns ones from the right edge to the left. The first rows go from the bottom to the top in the same way."""
    columns: int
    rows: int


@dataclass(frozen=True)
class Exchange:
    """Two neighbouring columns or rows, number first and first + 1, change places. ends are the two rows in which the
    edge in each column ends, or the two columns for the edge in each row, the smaller one first."""
    line: Line
    first: int
    ends: tuple[tuple[int, int], tuple[int, int]]

    @property
    def position(self) -> Literal['below', 'above', 'inside', 'around']:
        """Where the first edge lies: below (or to the left of) the second one, above (or to the right of) it, between
        its ends, or around it."""
        (a, b), (c, d) = self.ends
        if b < c:
            return 'below'
        if d < a:
            return 'above'
        return 'inside' if c < a else 'around'


@dataclass(frozen=True)
class Stabilization:
    """The stabilization at the X in a column and a row of a grid of a size, which leaves a corner of the new square
    empty. undone tells that the step goes the other way, from the larger grid to this one."""
    column: int
    row: int
    corner: Corner
    type: LinkType
    size: int
    undone: bool = False


Move = Shift | Exchange | Stabilization


# ---- steps ----

@dataclass(frozen=True)
class Step:
    """A move with a title, sentences about it, and the pictures before and after it. All numbers in the sentences are
    those of the move."""
    move: Move
    title: str
    text: tuple[str, ...]
    before: GridPicture
    after: GridPicture


@dataclass(frozen=True)
class Section:
    """Steps that belong together: each starts with the picture after the one before it. The first section of an answer
    has no steps, but the pictures of the two diagrams, each with its label. link_type is that of the links of grids:
    steps of type I keep L+, and steps of type II keep L-."""
    name: str
    text: tuple[str, ...]
    steps: tuple[Step, ...] = ()
    pictures: tuple[tuple[str, GridPicture], ...] = ()
    link_type: LinkType | None = None


# ---- sentences about grids ----

OSZT = 'Ozsváth, Szabó and Thurston, arXiv:math/0611841'
DYNNIKOV_SHASTIN = 'Dynnikov and Shastin, arXiv:1810.06460v4'
CORNER_NAMES: dict[Corner, str] = {'NE': 'northeast', 'NW': 'northwest', 'SE': 'southeast', 'SW': 'southwest'}


def _counted(number: int, noun: str) -> str:
    """'1 row' or '2 rows'."""
    return f"{number} {noun}{'' if number == 1 else 's'}"


def _kept(link_type: LinkType) -> str:
    """What exchange moves and shifts keep, in words that fit the section."""
    return 'the Legendrian knot' if link_type == 'I' else 'both L+ and L−'


def _shift_text(move: Shift, reason: str, link_type: LinkType) -> tuple[str, tuple[str, ...]]:
    parts = [f"{_counted(abs(number), noun)} from the {edges[number < 0]}" for number, noun, edges in (
        (move.columns, 'column', ('left edge to the right edge', 'right edge to the left edge')),
        (move.rows, 'row', ('bottom to the top', 'top to the bottom'))) if number]
    return 'Shift the grid around', (
        f"Move {' and '.join(parts)}. {reason}",
        f"Cyclic shifts of the columns and of the rows keep {_kept(link_type)} ({OSZT}, Lemma 4.3 and Proposition "
        f"4.4).")


def _exchange_text(move: Exchange, link_type: LinkType) -> tuple[str, tuple[str, ...]]:
    line, other = move.line, 'row' if move.line == 'column' else 'column'
    first, second = f"{line} {move.first}", f"{line} {move.first + 1}"
    (a, b), (c, d) = move.ends
    below, above = ('below', 'above') if line == 'column' else ('to the left of', 'to the right of')
    how = {'below': f"The edge in {first} lies completely {below} the one in {second}",
           'above': f"The edge in {first} lies completely {above} the one in {second}",
           'inside': f"The edge in {first} fits between the ends of the one in {second}",
           'around': f"The edge in {second} fits between the ends of the one in {first}"}[move.position]
    return f"Exchange {line}s {move.first} and {move.first + 1}", (
        f"The two {'vertical' if line == 'column' else 'horizontal'} edges change places. The one in {first} runs "
        f"between {other}s {a} and {b}, and the one in {second} between {other}s {c} and {d}.",
        f"{how}, so the two can pass each other.",
        f"An exchange move keeps {_kept(link_type)} ({DYNNIKOV_SHASTIN}, Definition 4.2 and Theorem 4.1).")


def _stabilization_text(move: Stabilization) -> tuple[str, tuple[str, ...]]:
    c, r, corner, n = move.column, move.row, CORNER_NAMES[move.corner], move.size
    kept = 'It keeps the Legendrian knot' if move.type == 'I' else 'It keeps L−, and it changes L+'
    square = f"where columns {c} and {c + 1} meet rows {r} and {r + 1}"
    source = f"{kept} ({DYNNIKOV_SHASTIN}, Definition 4.3 and Theorem 4.1)."
    if move.undone:
        return f"Undo a stabilization in columns {c} and {c + 1}", (
            f"The small square {square} has two X’s and one O, and its {corner} corner is empty. It shrinks to a "
            f"single X in column {c} and row {r}. The grid shrinks from size {n + 1} to {n}.",
            f"This is a stabilization of type {move.type}, read backwards. {source}")
    return f"Stabilize at the X in column {c}", (
        f"The X in column {c} and row {r} becomes a small square, {square}. The square gets two X’s and one O, and its "
        f"{corner} corner stays empty. The grid grows from size {n} to {n + 1}.",
        f"With an empty {corner} corner this is a stabilization of type {move.type}. {source}")


# ---- walking along links of grids ----

def _shifted(picture: GridPicture, move: Shift) -> GridPicture:
    """The picture after a shift, without marks."""
    n = picture.size
    c, r = move.columns % n, move.rows % n
    X, O = (tuple((row - 1 - r) % n + 1 for row in (*rows[c:], *rows[:c])) for rows in picture.grid)
    return GridPicture(X, O, picture.columns[c:] + picture.columns[:c], picture.rows[r:] + picture.rows[:r])


def _exchange_at(picture: GridPicture, line: Line, first: int) -> Exchange | None:
    """The exchange of two neighbouring columns or rows, number first and first + 1, or None if it is no exchange
    move."""
    ends = []
    for number in (first, first + 1):
        if line == 'column':
            pair = picture.X[number - 1], picture.O[number - 1]
        else:
            pair = picture.X.index(number) + 1, picture.O.index(number) + 1
        ends.append((min(pair), max(pair)))
    return Exchange(line, first, (ends[0], ends[1])) if _unlinked(*ends[0], *ends[1]) else None


def _swapped(places: Names, first: int) -> Names:
    """The names with number first and first + 1, counted from 1, exchanged."""
    return (*places[:first - 1], places[first], places[first - 1], *places[first + 1:])


def _exchanged(picture: GridPicture, move: Exchange) -> GridPicture:
    """The picture after an exchange, without marks."""
    k = move.first
    if move.line == 'column':
        return GridPicture(_swapped(picture.X, k), _swapped(picture.O, k), _swapped(picture.columns, k), picture.rows)
    new_row = {k: k + 1, k + 1: k}
    X, O = (tuple(new_row.get(row, row) for row in rows) for rows in picture.grid)
    return GridPicture(X, O, picture.columns, _swapped(picture.rows, k))


def _new_places(move: Stabilization) -> tuple[int, int]:
    """The numbers of the new column and of the new row in the larger grid. They meet at the O of the small square,
    which is opposite the empty corner."""
    return move.column + (move.corner[1] == 'W'), move.row + (move.corner[0] == 'S')


class _GridWalk:
    """A drawn grid and the steps that have changed it, for links of one type."""

    def __init__(self, start: GridPicture, link_type: LinkType) -> None:
        self.here = start
        self.link_type = link_type
        self.steps: list[Step] = []
        self.next_name = max(*start.columns, *start.rows) + 1    # larger than all names so far

    def _add(self, move: Move, text: tuple[str, tuple[str, ...]], after: GridPicture, before_marks: tuple[Names, Names],
             after_marks: tuple[Names, Names]) -> None:
        """Add a step. The marks are the names of columns and of rows."""
        before = replace(self.here, marked_columns=before_marks[0], marked_rows=before_marks[1])
        self.here = after
        self.steps.append(Step(move, *text, before, replace(after, marked_columns=after_marks[0],
                                                            marked_rows=after_marks[1])))

    def shift(self, move: Shift, reason: str) -> None:
        """Shift the grid, unless the shift changes nothing."""
        if move != Shift(0, 0):
            self._add(move, _shift_text(move, reason, self.link_type), _shifted(self.here, move), ((), ()), ((), ()))

    def shift_to(self, grid: XO, reason: str) -> None:
        """Shift the grid by as few columns and rows as possible to make it look like the given one."""
        n = self.here.size
        numbers = sorted(range(-((n - 1) // 2), n // 2 + 1), key=lambda number: (abs(number), -number))
        fitting = [move for move in (Shift(columns, rows) for columns in numbers for rows in numbers)
                   if _shifted(self.here, move).grid == grid]
        if not fitting:
            raise RuntimeError(f"move_steps has a bug: {self.here.grid} is no translate of {grid}")
        self.shift(min(fitting, key=lambda move: abs(move.columns) + abs(move.rows)), reason)

    def exchange_to(self, goal: XO) -> None:
        """Exchange two neighbouring columns or rows so that the grid has the normal form goal."""
        n = self.here.size
        for line in LINES:
            for first in range(1, n):
                if self._exchange(line, first, goal):
                    return
        for line, by_one in zip(LINES, (Shift(1, 0), Shift(0, 1)), strict=True):
            across = _exchange_at(_shifted(self.here, by_one), line, n - 1)
            if across is not None and normal_form(*_exchanged(_shifted(self.here, by_one), across).grid) == goal:
                self.shift(by_one, f"The first and the last {line} are neighbours too, and the next move exchanges "
                                   f"them. The shift puts them side by side.")
                self._exchange(line, n - 1, goal)
                return
        raise RuntimeError(f"move_steps has a bug: no exchange move leads from {self.here.grid} to {goal}")

    def _exchange(self, line: Line, first: int, goal: XO) -> bool:
        """Add the exchange of these two columns or rows if it leads to the normal form goal. Tell whether it does."""
        move = _exchange_at(self.here, line, first)
        if move is None or normal_form(*_exchanged(self.here, move).grid) != goal:
            return False
        names = (self.here.columns if line == 'column' else self.here.rows)[first - 1:first + 1]
        marks = (names, ()) if line == 'column' else ((), names)
        self._add(move, _exchange_text(move, self.link_type), _exchanged(self.here, move), marks, marks)
        return True

    def stabilize(self, column: int, corner: Corner) -> None:
        """Stabilize the drawn grid at the X in a column."""
        here = self.here
        move = Stabilization(column, here.X[column - 1], corner, self.link_type, here.size)
        new_column, new_row = _new_places(move)
        columns, rows = list(here.columns), list(here.rows)
        columns.insert(new_column - 1, self.next_name)
        rows.insert(new_row - 1, self.next_name)
        self.next_name += 1
        after = GridPicture(*stabilize(*here.grid, column, corner), tuple(columns), tuple(rows))
        self._add(move, _stabilization_text(move), after, *_square_marks(here, after, move))

    def destabilize(self, smaller: XO, column: int, corner: Corner) -> None:
        """Undo the stabilization of a smaller grid at the X in a column."""
        self.shift_to(stabilize(*smaller, column, corner), "This puts the small square of the next move in place.")
        here = self.here
        move = Stabilization(column, smaller.X[column - 1], corner, self.link_type, len(smaller.X), undone=True)
        new_column, new_row = _new_places(move)
        after = GridPicture(*smaller, here.columns[:new_column - 1] + here.columns[new_column:],
                            here.rows[:new_row - 1] + here.rows[new_row:])
        self._add(move, _stabilization_text(move), after, *_square_marks(after, here, move)[::-1])

    def follow(self, link: Link) -> None:
        """Add the steps of a link of this type."""
        if link.stabilizations_1:
            self.shift_to(link.grid_1, "This is the position in which the next move is described.")
        for column, corner in link.stabilizations_1:
            self.stabilize(column, corner)
        for grid in link.path[1:]:
            self.exchange_to(grid)
        grids = [link.grid_2]
        for column, corner in link.stabilizations_2:
            grids.append(stabilize(*grids[-1], column, corner))
        for smaller, (column, corner) in reversed(list(zip(grids[:-1], link.stabilizations_2, strict=True))):
            self.destabilize(smaller, column, corner)


def _square_marks(smaller: GridPicture, larger: GridPicture, move: Stabilization
                  ) -> tuple[tuple[Names, Names], tuple[Names, Names]]:
    """The names of the column and the row of the X in the smaller grid, and those of the two columns and the two rows
    of the small square in the larger one."""
    c, r = move.column, move.row
    return ((smaller.columns[c - 1:c], smaller.rows[r - 1:r]), (larger.columns[c - 1:c + 1], larger.rows[r - 1:r + 1]))


def _grid_section(name: str, text: tuple[str, ...], start: GridPicture, links: Sequence[Link], end: XO, end_name: str,
                  link_type: LinkType) -> tuple[Section, GridPicture]:
    """The section for links of one type from a drawn grid to another one, and the last picture."""
    walk = _GridWalk(start, link_type)
    for link in links:
        walk.follow(link)
    walk.shift_to(end, f"Now the grid is {end_name} as it was given.")
    if not walk.steps:
        text = (*text, f"This grid is {end_name} already, so there is no move here.")
    return Section(name, text, tuple(walk.steps), () if walk.steps else ((f"This is {end_name}", walk.here),),
                   link_type), walk.here


# ---- checking the steps ----

def _require(condition: bool, what: str) -> None:
    if not condition:
        raise RuntimeError(f"move_steps has a bug: {what}")


def _edges(picture: GridPicture) -> dict[int, tuple[int, int]]:
    """For the name of each column, the names of the rows of its X and its O. Exchanges and shifts keep this."""
    return {name: (picture.rows[x - 1], picture.rows[o - 1])
            for name, x, o in zip(picture.columns, picture.X, picture.O, strict=True)}


def _is_swap(before: Names, after: Names) -> bool:
    """Whether the names differ by an exchange of two neighbours."""
    places = [k for k, (one, other) in enumerate(zip(before, after, strict=True)) if one != other]
    return (len(places) == 2 and places[1] == places[0] + 1
            and before[places[0]:places[1] + 1] == after[places[0]:places[1] + 1][::-1])


def _is_rotation(before: Names, after: Names, number: int) -> bool:
    """Whether the first number names went to the end, or the last -number ones to the beginning."""
    return all(name == before[(place + number) % len(before)] for place, name in enumerate(after))


def _ends_of(picture: GridPicture, line: Line, number: int) -> tuple[int, ...]:
    """The two rows in which the edge in a column ends, or the two columns for the edge in a row."""
    if line == 'column':
        return tuple(sorted((picture.X[number - 1], picture.O[number - 1])))
    return tuple(column for column, rows in enumerate(zip(*picture.grid, strict=True), 1) if number in rows)


def _is_grid_step(step: Step) -> bool:
    """Whether a step on grids is right, with all numbers of its move. This compares the edges by their names, and the
    grids by grid_moves.py. It uses nothing of what made the step."""
    before, after, move = step.before, step.after, step.move
    match move:
        case Shift():
            return (_edges(before) == _edges(after) and _is_rotation(before.columns, after.columns, move.columns)
                    and _is_rotation(before.rows, after.rows, move.rows))
        case Exchange():
            changed, kept = (('columns', 'rows') if move.line == 'column' else ('rows', 'columns'))
            return (after.grid in exchange_moves(*before.grid) and _edges(before) == _edges(after)
                    and move.ends == tuple(_ends_of(before, move.line, move.first + k) for k in (0, 1))
                    and _is_swap(getattr(before, changed), getattr(after, changed))
                    and getattr(before, kept) == getattr(after, kept)
                    and set(getattr(before, f'marked_{changed}')) == {
                        *getattr(before, changed)[move.first - 1:move.first + 1]})
        case Stabilization():
            smaller, larger = (after, before) if move.undone else (before, after)
            if (stabilize(*smaller.grid, move.column, move.corner) != larger.grid or move.size != smaller.size
                    or smaller.X[move.column - 1] != move.row):
                return False
            new_column, new_row = (set(names) - set(old) for names, old in (
                (larger.columns, smaller.columns), (larger.rows, smaller.rows)))
            if len(new_column) != 1 or len(new_row) != 1:
                return False
            (column,), (row,) = new_column, new_row
            old_column, old_row = smaller.columns[move.column - 1], smaller.rows[move.row - 1]
            edges = _edges(smaller)
            # The old column keeps its O and gets its X in the new row. The new column has its X in the old row
            edges.update({old_column: (row, edges[old_column][1]), column: (old_row, row)})
            return (_edges(larger) == edges and tuple(c for c in larger.columns if c != column) == smaller.columns
                    and tuple(r for r in larger.rows if r != row) == smaller.rows)
    assert_never(move)


def _check_grid_section(section: Section) -> None:
    """Raise RuntimeError unless every step is right, starts where the one before it ends, and keeps tb and rot of L+
    for type I and those of L- for type II."""
    for step in section.steps:
        _require(_is_grid_step(step), f"the step {step.move} from {step.before} to {step.after} is wrong")
        kept = [picture.classical if section.link_type == 'I' else picture.classical_minus
                for picture in (step.before, step.after)]
        _require(kept[0] == kept[1], f"the step {step.move} changes tb or rot from {kept[0]} to {kept[1]}")
        _require(all(set(picture.marked_columns) <= set(picture.columns) and set(picture.marked_rows) <= set(
            picture.rows) for picture in (step.before, step.after)), f"the step {step.move} marks an unknown edge")
    for one, other in pairwise(section.steps):
        _require(_plain(one.after) == _plain(other.before), f"the steps {one.move} and {other.move} do not join")


# ---- comparisons of Legendrian knots ----

L_PLUS_AND_MINUS = (
    "A grid gives two Legendrian knots. L+ is the knot of its front, the one that is compared here. L− is Legendrian "
    f"for the mirror image of the standard contact structure ({DYNNIKOV_SHASTIN}, p. 8). A stabilization of type I "
    "keeps L+. One of type II keeps L−, and it changes L+. Exchange moves keep both.",
    "So in this section tb and rot of L+ can change, and those of L− stay the same. The numbers for L− are read off "
    "the grid with its columns in reverse order, whose front is the mirror image of L−.")


def _no_moves(answer: str, reason: str) -> ValueError:
    return ValueError(f"There are no moves to show, since the answer is {answer!r} for this reason: {reason}")


def _check_belongs(belongs: bool) -> None:
    if not belongs:
        raise ValueError("The comparison does not belong to the two diagrams: its certificate is not right for them")


def _origin(diagram: GridDiagram | PlatDiagram, which: str) -> tuple[str, ...]:
    """A sentence about where a grid comes from, if it was not given."""
    if isinstance(diagram, PlatDiagram):
        return (f"The {which} diagram was given as a plat. It was turned into the grid shown here, which has the same "
                f"front up to an isotopy.",)
    return ()


def _legendrian_sections(first: GridDiagram | PlatDiagram, second: GridDiagram | PlatDiagram, comparison: Comparison
                         ) -> tuple[Section, ...]:
    if comparison.answer == 'undecided' or comparison.reason is Reason.CLASSICAL_INVARIANTS:
        raise _no_moves(comparison.answer, comparison.reason.value)
    _check_belongs(check_certificate(first, second, comparison))
    certificate = comparison.certificate
    grids = knot_grid(first), knot_grid(second)
    start = _drawn(grids[0], 0)
    origins = (*_origin(first, 'first'), *_origin(second, 'second'))
    if isinstance(certificate, Chain):
        section, end = _grid_section('From the first grid to the second', (), start, certificate.links, grids[1],
                                     'the second grid', 'I')
        if not section.steps:
            origins += ("The two grids are the same, so there is no move to show.",)
        sections = [section] if section.steps else []
        _require(end.grid == grids[1], "the steps do not end at the second grid")
    else:
        assert isinstance(certificate, SeparatedGrids)    # check_certificate accepts nothing else
        _check_classes(certificate)
        to_a, grid_a = _grid_section('From the first grid to A', (
            "These moves keep the first knot, so A is another grid of it.",), start, certificate.first_to_a,
            certificate.grid_a, 'the grid A', 'I')
        a_to_b, end = _grid_section('From A to B', L_PLUS_AND_MINUS, grid_a, certificate.a_to_b, certificate.grid_b,
                                    'the grid B', 'II')
        # The edges of the second knot get names of their own, as they have nothing to do with those above
        last_name = max(name for section in (to_a, a_to_b) for picture in (start, grid_a, end, *(
            step.after for step in section.steps)) for name in (*picture.columns, *picture.rows))
        end = _drawn(grids[1], last_name + 1)
        to_b, grid_b = _grid_section('From the second grid to B', (
            "These moves keep the second knot, so B is another grid of it.",), end, certificate.second_to_b,
            certificate.grid_b, 'the grid B', 'I')
        _require((grid_a.grid, grid_b.grid) == (certificate.grid_a, certificate.grid_b), "the steps miss A or B")
        sections = [to_a, to_b, a_to_b]
        size = certificate.exchange_class_size
        reached = "only A itself" if size == 1 else f"{size} grids, with A itself, and the program lists them all"
        origins += (
            f"The steps lead from the first grid to a grid A, from the second grid to a grid B, and from A to B. The "
            f"last ones keep L−, the second Legendrian knot of a grid. A and B are not related by exchange moves: up "
            f"to shifts, exchange moves reach from A {reached}. B is not among them.",
            f"If the two knots were the same, A and B would have the same L+ and the same L−, and exchange moves would "
            f"join them ({DYNNIKOV_SHASTIN}, Theorem 4.2). This theorem is about knots whose orientation-preserving "
            f"symmetry group is trivial. The user stated that it is, and the program did not check it. The answer "
            f"rests on this statement.")
    for section in sections:
        _check_grid_section(section)
    return (Section('The two grids', origins, pictures=(('The first grid', start), ('The second grid', end))),
            *sections)


def _check_classes(certificate: SeparatedGrids) -> None:
    """Raise ValueError unless the complete exchange class of A has the size that the certificate says and does not
    contain B."""
    size = certificate.exchange_class_size
    try:
        reached = exchange_class(*certificate.grid_a, max_grids=size)
    except TooManyGrids:
        reached = frozenset()
    if len(reached) != size or normal_form(*certificate.grid_b) in reached:
        raise ValueError(f"The certificate is wrong: the exchange class of A does not have {size} grids without B")


# ---- all steps of an answer ----

def describe_steps(first: GridDiagram | PlatDiagram, second: GridDiagram | PlatDiagram, comparison: Comparison
                   ) -> tuple[Section, ...]:
    """The moves behind an answer, as sections of steps. The first section has no steps. It has the pictures of the two
    diagrams and what the reader has to know about them.

    :param first: the first of the two diagrams that were compared, and second the second one
    :param comparison: what compare_legendrian_knots(first, second, ...) returned

    'same' has one section, for the chain of links of type I. 'different' by Theorem 4.2 has three: from the first grid
    to A, from the second grid to B, and from A to B by links of type II. A plat is first turned into a grid. If the two
    diagrams are the same already, there is only the first section.

    The certificate is checked first (check_certificate). For Theorem 4.2 the exchange class of A is also listed again.
    Then each step is checked, and that it starts where the one before it ends.

    Raises TypeError for objects of another type, and ValueError if the answer has no moves, which are 'undecided' and
    'different' by tb or rot, or if the comparison does not belong to the two diagrams.

    >>> knot = GridDiagram.from_xo([8, 4, 3, 2, 5, 7, 6, 1], [2, 1, 7, 6, 8, 4, 3, 5])    # 9_42
    >>> reverse = GridDiagram.from_xo([2, 1, 7, 6, 8, 4, 3, 5], [8, 4, 3, 2, 5, 7, 6, 1])
    >>> from legendrian_links.grid_equivalence import compare_legendrian_knots
    >>> sections = describe_steps(knot, reverse, compare_legendrian_knots(knot, reverse))
    >>> [(section.name, len(section.steps)) for section in sections]
    [('The two grids', 0), ('From the first grid to the second', 33)]
    >>> sections[1].steps[0].title
    'Stabilize at the X in column 1'
    """
    if not isinstance(comparison, Comparison):
        raise TypeError(f"Expected the Comparison of two Legendrian knots, not {type(comparison).__name__}")
    return _legendrian_sections(first, second, comparison)
