"""The moves behind an answer of compare_legendrian_knots, compare_legendrian_links, compare_transverse_knots or
compare_transverse_links, step by step, with a picture before and after each move.

describe_steps turns the certificate of an answer into sections of steps. It adds no mathematics: it checks the
certificate, writes its moves out one at a time, and checks every step before it returns them. save_steps writes them as
one HTML file, which works without a network, and steps_page returns the same page as a string. The template is
data/move_steps.html.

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

Links of grids. The chain of compare_legendrian_links has moves of type I only, which keep the oriented Legendrian link
(NT, Proposition 2 and Table 1, for links by p. 1). Each component has a letter, which belongs to its columns:

- Component 0 of the first link is A, component 1 is B, and so on. These are the numbers of the given diagram, pd.knots
  for a plat. GridDiagram.from_xo can give other ones, since it numbers the components by their first columns.
- A shift and an exchange move carry the columns along with their letters. The new column of a stabilization has the
  letter of its X, since the stabilization is made at an X of this component.
- So the letters of the last grid tell which component of the second link each component of the first one goes to
  (component_order). It has to be an order in which tb, rot and the linking numbers agree.

Braids. The conventions, and the sources NT and BM2, are those of transverse.py. A picture is a word, drawn from left to
right, whose closure is meant. A conjugating braid can have a hundred letters, and c^(-1) X c then explains nothing. So
a conjugation is shown as single moves, if a short search finds some:

- The search goes from both ends at once, breadth first, through cyclic words. A move is one relation of the braid group
  at any place (_neighbours in algebra/braid_moves.py), or turning the braid over, which is conjugation by the half
  twist. It stops at MAX_PICTURE_WORDS words. It is only for the pictures and changes no answer.
- A cyclic word comes with the component of the closure that each strand at its left edge belongs to. So a path that
  sends the components elsewhere than the conjugating braid does ends at another place, and is not found.
- The words are drawn as linear ones. Crossings slide around the closed braid only if a relation goes across the place
  where the braid is cut open, and at the end.
- If the search finds nothing, the conjugation is one step.

A stabilization and a destabilization are one step each. Before a destabilization, moves of the same kind bring the
crossing that is removed to the end of the word. The braid and the component of each strand are then the same as before.

Before the first move. For knots, sections after the first one show what the program did with a diagram that is not a
braid. They have no moves of their own, except for making a grid smaller:

- A plat becomes a grid whose front is that of the plat (plat_grid_with_crossings; Ozsvath, Szabo and Thurston, proof of
  Proposition 4.4). The crossings have the same numbers in the plat, in the front of the grid and in the grid.
- For transverse knots, the grid of a plat is made smaller by reduce_grid, with links of type I.
- For transverse knots, a grid becomes a braid (NT, Section 2.4), and each block of the braid has the letters of one
  column (grid_braid_columns).

The numbers, the letters of each column and the smaller grid are checked before they are shown.

A transverse stabilization. describe_stabilization, stabilization_page and save_stabilization do the same for a 'yes' of
decide_stabilization, which is about one knot. The chain is drawn as above. One more step at its end takes the last
strand with its one crossing sigma_n^(-1) away. It is the only step that raises sl, by 2, and it has a check of its own
(_is_stabilization_removed) and a warning, since it is not a transverse isotopy.
"""
from __future__ import annotations

import os
from collections import deque
from collections.abc import Iterator, Sequence
from dataclasses import dataclass, replace
from functools import cached_property
from itertools import combinations, groupby
from pathlib import Path
from string import ascii_uppercase
from typing import Any, Literal, NamedTuple

from .algebra.braid_moves import Word, _first_rotation, _neighbours, _rewritten, half_twist, inverse_word, turned
from .algebra.three_braids import FlypeForm
from .algebra.transverse_link_homology import labels_after
from .grid_diagrams import GridDiagram, _from_least, _plat_meetings, plat_grid_with_crossings
from .grid_equivalence import (
    Chain,
    Comparison,
    Link,
    Reason,
    SeparatedGrids,
    _classical,
    _reverse_columns,
    check_certificate,
    reduce_grid,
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
from .knot_diagrams import _oriented_grid, knot_grid
from .link_equivalence import LinkComparison, Order, check_link_chain
from .pages import DATA_FOLDER, SUPERSCRIPTS, check_title, filled_template, write_page
from .plat_diagram import PlatDiagram
from .transverse import (
    Braid,
    BraidMove,
    StabilizationDecision,
    TransverseComparison,
    TransverseReason,
    _check_knot,
    _conjugated_by,
    _negative_stabilization,
    check_braid_moves,
    compare_closed_3_braids,
    grid_braid_columns,
    same_braid,
    transverse_pushoff,
)
from .transverse_links import (
    TransverseLinkComparison,
    TransverseLinkReason,
    _order_along,
    transverse_link_pushoff,
)

MAX_PUSHOFF_GRIDS = 10_000    # max_grids of transverse_pushoff, for the smaller grid of a plat
MAX_PICTURE_WORDS = 20_000    # the most cyclic words in the search for the single moves of one conjugation

Diagram = Braid | GridDiagram | PlatDiagram
AnyComparison = Comparison | LinkComparison | TransverseComparison | TransverseLinkComparison
Names = tuple[int, ...]
Line = Literal['column', 'row']
LINES: tuple[Line, Line] = 'column', 'row'


# ---- pictures ----

@dataclass(frozen=True)
class GridPicture:
    """A grid as it is drawn, with a name for each column, from the left, and for each row, from the bottom. The marked
    ones, given by their names, take part in the move. For a link, components has a name, 0, 1, ..., for the component
    of each column from the left. A component keeps its name through all steps. For a knot it is empty."""
    X: tuple[int, ...]
    O: tuple[int, ...]
    columns: Names
    rows: Names
    marked_columns: Names = ()
    marked_rows: Names = ()
    components: Names = ()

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
        """(tb, rot) of L+, the Legendrian knot of the front of the grid. For a link they are those of the component in
        column 1 only, and a shift can put another one there: use component_numbers."""
        return _classical(*self.grid)

    @cached_property
    def component_numbers(self) -> tuple[dict[int, tuple[int, int]], dict[tuple[int, int], int]]:
        """(tb, rot) of each component of L+, by its name, and the linking number of each two, by their names. Raises
        RuntimeError if the names in components do not fit the components of the grid."""
        diagram = GridDiagram.from_xo(list(self.X), list(self.O))
        names = [{self.components[column] for column, _ in component} for component in diagram.components]
        _require(all(len(name) == 1 for name in names) and len(set().union(*names)) == len(names),
                 f"{self} has wrong names of components")
        numbers = {name: number for number, (name,) in enumerate(names)}
        tb, rot = diagram.tb(), diagram.rot()
        return ({name: (tb[numbers[name]], rot[numbers[name]]) for name in sorted(numbers)},
                {(a, b): diagram.linking_number(numbers[a], numbers[b]) for a, b in combinations(sorted(numbers), 2)})

    @cached_property
    def classical_minus(self) -> tuple[int, int]:
        """(tb, rot) for L-, which are those of L+ of the grid with its columns in reverse order. The front of that grid
        is the mirror image of L-."""
        return _classical(*_reverse_columns(self.grid))


class Crossing(NamedTuple):
    """A crossing of a braid. The strands are given by their places at the left edge, counted from 1 at the top. upper
    is the one that comes in at the upper place and leaves at the lower one."""
    upper: int
    lower: int
    over: int    # the one of the two that passes over


class Mark(NamedTuple):
    """Crossings that take part in a move, as places in the word, counted from 1, and the label of their block."""
    label: str
    places: tuple[int, ...]


@dataclass(frozen=True)
class BraidPicture:
    """A braid as it is drawn, whose closure is meant. components has a name, 0, 1, ..., for the component of each
    strand from the top at the left edge. A component keeps its name through all steps. Its number, which is that of
    Braid.strand_components, can change."""
    n_strands: int
    word: Word
    components: Names
    marks: tuple[Mark, ...] = ()

    @property
    def braid(self) -> Braid:
        """The braid without names and marks."""
        return Braid(self.n_strands, self.word)

    @cached_property
    def crossings(self) -> tuple[Crossing, ...]:
        """The crossing of each letter. For sigma_i the upper strand goes down in front of the other one, and for its
        inverse behind it (NT, Section 2.2)."""
        crossings, places = [], list(range(1, self.n_strands + 1))
        for letter in self.word:
            i = abs(letter)
            upper, lower = places[i - 1:i + 1]
            crossings.append(Crossing(upper, lower, upper if letter > 0 else lower))
            places[i - 1:i + 1] = lower, upper
        return tuple(crossings)

    @cached_property
    def self_linking_numbers(self) -> dict[int, int]:
        """The self-linking number of each component, by its name."""
        numbers, braid = self._numbers(), self.braid
        return {name: braid.self_linking_numbers[numbers[name]] for name in sorted(numbers)}

    @cached_property
    def linking_numbers(self) -> dict[tuple[int, int], int]:
        """The linking number of each two components, by their names."""
        numbers = self._numbers()
        return {(a, b): self.braid.linking_number(numbers[a], numbers[b]) for a, b in combinations(sorted(numbers), 2)}

    def _numbers(self) -> dict[int, int]:
        """The number of the component with each name. Raises RuntimeError if the names do not fit the closure."""
        pairs = set(zip(self.components, self.braid.strand_components, strict=True))
        numbers = dict(pairs)
        _require(len(pairs) == len(numbers) == self.braid.n_components, f"{self} has wrong names of components")
        return numbers


Picture = GridPicture | BraidPicture


@dataclass(frozen=True)
class PlatPicture:
    """The front of a plat as it is drawn, as in PlatDiagram: strands are numbered from 0 at the top, the entry i of
    front_crossings crosses the strands in places i and i + 1, and places 2j and 2j + 1 are joined by a cusp at both
    ends. The crossings have the numbers 1, 2, ... from the left."""
    n_strands: int
    front_crossings: tuple[int, ...]

    @cached_property
    def crossings(self) -> tuple[Crossing, ...]:
        """The two strands of each crossing, by their places at the left cusps, counted from 1. In a front the strand
        that goes down to the right passes over, as for sigma_(i + 1) in a braid."""
        return BraidPicture(self.n_strands, tuple(i + 1 for i in self.front_crossings), ()).crossings


@dataclass(frozen=True)
class ShownGrid:
    """A grid that is always drawn in one view: as a grid or as its Legendrian front.

    numbers has the (column, row) of the crossings 1, 2, ..., and is empty if they have no numbers. With split, each
    row whose X is to the left of its O is drawn as two pieces that run to the right, one from the O to the right edge
    and one from the left edge to the X. All pieces pass under the columns (NT, Section 2.4)."""
    grid: GridPicture
    view: Literal['grid', 'front']
    numbers: tuple[tuple[int, int], ...] = ()
    split: bool = False

    def __post_init__(self) -> None:
        if self.split and (self.view != 'grid' or self.numbers):
            raise ValueError("Only a grid that is drawn as a grid and without numbers can have split rows")

    @cached_property
    def split_rows(self) -> tuple[int, ...]:
        """The rows, counted from the bottom, that are split. There is one strand of the braid for each."""
        X, O = self.grid.grid
        return tuple(row for row in range(1, len(X) + 1) if X.index(row) < O.index(row)) if self.split else ()

    @cached_property
    def crossings(self) -> tuple[tuple[int, int], ...]:
        """The (column, row) of each crossing that is drawn. A column crosses the rows between its two ends that have a
        piece there."""
        if not self.split:
            return self.grid.crossings
        X, O = self.grid.grid
        found = []
        for column, ends in enumerate(zip(X, O, strict=True), 1):
            for row in range(min(ends) + 1, max(ends)):
                x, o = X.index(row) + 1, O.index(row) + 1
                if o < column < x or (x < o and not x <= column <= o):
                    found.append((column, row))
        return tuple(found)


Shown = Picture | PlatPicture | ShownGrid


def _plain(picture: Picture) -> Picture:
    """The picture without marks."""
    if isinstance(picture, GridPicture):
        return replace(picture, marked_columns=(), marked_rows=())
    return replace(picture, marks=())


def _drawn(grid: XO, first_name: int, components: Names = ()) -> GridPicture:
    """A grid with the names first_name, first_name + 1, ... for its columns, and the same for its rows."""
    names = tuple(range(first_name, first_name + len(grid.X)))
    return GridPicture(*grid, names, names, components=components)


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


@dataclass(frozen=True)
class Relation:
    """A relation of the braid group: the letters old, the first of which is letter number place of the word, become
    new. If old is empty, the new letters are put in there."""
    place: int
    old: Word
    new: Word


@dataclass(frozen=True)
class Slide:
    """The first crossings slide around the closed braid to the end of the word, or, if number is negative, the last
    -number ones to the beginning."""
    number: int


@dataclass(frozen=True)
class Turn:
    """The closed braid on n_strands strands is turned over. This is conjugation by the half twist."""
    n_strands: int


@dataclass(frozen=True)
class Conjugation:
    """by^(-1) before by = after."""
    by: Word


@dataclass(frozen=True)
class Rewriting:
    """Another word for the same braid."""


@dataclass(frozen=True)
class BraidStabilization:
    """The positive stabilization from a braid B on n_strands strands to B sigma_n on one more. undone tells that the
    step goes the other way."""
    n_strands: int
    undone: bool = False


@dataclass(frozen=True)
class StabilizationRemoved:
    """A transverse stabilization is undone: from B sigma_n^(-1) on n + 1 strands to a braid B on n = n_strands strands.
    This changes the transverse knot, so it is never a step between two braids of the same one."""
    n_strands: int


@dataclass(frozen=True)
class FlypeMove:
    """The flype from sigma_1^u sigma_2^v sigma_1^w sigma_2^e to sigma_1^w sigma_2^v sigma_1^u sigma_2^e, for the form
    (u, v, w, e)."""
    form: FlypeForm


GridMove = Shift | Exchange | Stabilization
WordMove = Relation | Slide | Turn | Conjugation | Rewriting | BraidStabilization | StabilizationRemoved | FlypeMove


# ---- steps ----

@dataclass(frozen=True)
class Step:
    """A move with a title, sentences about it, and the pictures before and after it. All numbers in the sentences are
    those of the move. warning is a sentence for a step that does not keep the knot, and empty for all others."""
    move: GridMove | WordMove
    title: str
    text: tuple[str, ...]
    before: Picture
    after: Picture
    warning: str = ''


@dataclass(frozen=True)
class Section:
    """Steps that belong together: each starts with the picture after the one before it. The first section of an answer
    has no steps, but the pictures of the two diagrams, each with its label. The sections about what comes before the
    first move have no steps either, unless a grid is made smaller. link_type is that of the links of grids:
    steps of type I keep L+, and steps of type II keep L-. main has the same way in fewer and larger steps, and is empty
    if there is no such way. For steps on grids, goal is the picture that they lead to, with its label. routes is only
    for the plan of an answer by Theorem 4.2 (_plan): the names of the three sections with moves, each with what they
    keep.
    """
    name: str
    text: tuple[str, ...]
    steps: tuple[Step, ...] = ()
    pictures: tuple[tuple[str, Shown], ...] = ()
    link_type: LinkType | None = None
    main: tuple[Step, ...] = ()
    goal: tuple[str, Picture] | None = None
    routes: tuple[tuple[str, str], ...] = ()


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


def _shift_text(move: Shift, reason: str, link_type: LinkType, is_link: bool = False) -> tuple[str, tuple[str, ...]]:
    parts = [f"{_counted(abs(number), noun)} from the {edges[number < 0]}" for number, noun, edges in (
        (move.columns, 'column', ('left edge to the right edge', 'right edge to the left edge')),
        (move.rows, 'row', ('bottom to the top', 'top to the bottom'))) if number]
    kept = (f"the Legendrian link ({NG_THURSTON}, Proposition 2)" if is_link else
            f"{_kept(link_type)} ({OSZT}, Lemma 4.3 and Proposition 4.4)")
    return 'Shift the grid around', (
        f"Move {' and '.join(parts)}. {reason}", f"Cyclic shifts of the columns and of the rows keep {kept}.")


def _exchange_text(move: Exchange, link_type: LinkType, is_link: bool = False) -> tuple[str, tuple[str, ...]]:
    line, other = move.line, 'row' if move.line == 'column' else 'column'
    first, second = f"{line} {move.first}", f"{line} {move.first + 1}"
    (a, b), (c, d) = move.ends
    below, above = ('below', 'above') if line == 'column' else ('to the left of', 'to the right of')
    how = {'below': f"The edge in {first} lies completely {below} the one in {second}",
           'above': f"The edge in {first} lies completely {above} the one in {second}",
           'inside': f"The edge in {first} fits between the ends of the one in {second}",
           'around': f"The edge in {second} fits between the ends of the one in {first}"}[move.position]
    kept = (f"the Legendrian link ({NG_THURSTON}, Proposition 2)" if is_link else
            f"{_kept(link_type)} ({DYNNIKOV_SHASTIN}, Definition 4.2 and Theorem 4.1)")
    return f"Exchange {line}s {move.first} and {move.first + 1}", (
        f"The two {'vertical' if line == 'column' else 'horizontal'} edges change places. The one in {first} runs "
        f"between {other}s {a} and {b}, and the one in {second} between {other}s {c} and {d}.",
        f"{how}, so the two can pass each other.",
        f"An exchange move keeps {kept}.")


def _stabilization_text(move: Stabilization, component: str = '') -> tuple[str, tuple[str, ...]]:
    """component is the letter of the component of the X, or empty for a knot."""
    c, r, corner, n = move.column, move.row, CORNER_NAMES[move.corner], move.size
    square = f"where columns {c} and {c + 1} meet rows {r} and {r + 1}"
    if component:
        source = (f"It is made on component {component} and keeps the Legendrian link ({NG_THURSTON}, Proposition 2 "
                  f"and Table 1).")
    else:
        kept = 'It keeps the Legendrian knot' if move.type == 'I' else 'It keeps L−, and it changes L+'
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
    return GridPicture(X, O, picture.columns[c:] + picture.columns[:c], picture.rows[r:] + picture.rows[:r],
                       components=picture.components[c:] + picture.components[:c])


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
        return GridPicture(_swapped(picture.X, k), _swapped(picture.O, k), _swapped(picture.columns, k), picture.rows,
                           components=_swapped(picture.components, k) if picture.components else ())
    new_row = {k: k + 1, k + 1: k}
    X, O = (tuple(new_row.get(row, row) for row in rows) for rows in picture.grid)
    return GridPicture(X, O, picture.columns, _swapped(picture.rows, k), components=picture.components)


def _new_places(move: Stabilization) -> tuple[int, int]:
    """The numbers of the new column and of the new row in the larger grid. They meet at the O of the small square,
    which is opposite the empty corner."""
    return move.column + (move.corner[1] == 'W'), move.row + (move.corner[0] == 'S')


def _letter_at(picture: GridPicture, column: int) -> str:
    """The letter of the component of a column, or an empty text for a knot."""
    return component_name(picture.components[column - 1]) if picture.components else ''


class _GridWalk:
    """A drawn grid and the steps that have changed it, for links of one type. next_name is larger than all names so
    far, also those of columns and rows that are gone, so that no name is used twice."""

    def __init__(self, start: GridPicture, link_type: LinkType, next_name: int) -> None:
        self.here = start
        self.link_type = link_type
        self.next_name = next_name
        self.steps: list[Step] = []

    def _add(self, move: GridMove, text: tuple[str, tuple[str, ...]], after: GridPicture,
             before_marks: tuple[Names, Names], after_marks: tuple[Names, Names]) -> None:
        """Add a step. The marks are the names of columns and of rows."""
        before = replace(self.here, marked_columns=before_marks[0], marked_rows=before_marks[1])
        self.here = after
        self.steps.append(Step(move, *text, before, replace(after, marked_columns=after_marks[0],
                                                            marked_rows=after_marks[1])))

    def shift(self, move: Shift, reason: str) -> None:
        """Shift the grid, unless the shift changes nothing."""
        if move != Shift(0, 0):
            text = _shift_text(move, reason, self.link_type, bool(self.here.components))
            self._add(move, text, _shifted(self.here, move), ((), ()), ((), ()))

    def shift_to(self, grid: XO, reason: str) -> None:
        """Shift the grid by as few columns and rows as possible to make it look like the given one."""
        n = self.here.size
        numbers = sorted(range(-((n - 1) // 2), n // 2 + 1), key=lambda number: (abs(number), -number))
        # The X of the first column alone leaves one number of rows for each number of columns
        fitting = [move for move in (Shift(columns, rows) for columns in numbers for rows in numbers
                                     if (self.here.X[columns % n] - rows - grid.X[0]) % n == 0)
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
        text = _exchange_text(move, self.link_type, bool(self.here.components))
        self._add(move, text, _exchanged(self.here, move), marks, marks)
        return True

    def stabilize(self, column: int, corner: Corner) -> None:
        """Stabilize the drawn grid at the X in a column."""
        here = self.here
        move = Stabilization(column, here.X[column - 1], corner, self.link_type, here.size)
        new_column, new_row = _new_places(move)
        columns, rows, components = list(here.columns), list(here.rows), list(here.components)
        columns.insert(new_column - 1, self.next_name)
        rows.insert(new_row - 1, self.next_name)
        if components:
            components.insert(new_column - 1, components[column - 1])
        self.next_name += 1
        after = GridPicture(*stabilize(*here.grid, column, corner), tuple(columns), tuple(rows),
                            components=tuple(components))
        self._add(move, _stabilization_text(move, _letter_at(here, column)), after, *_square_marks(here, after, move))

    def destabilize(self, smaller: XO, column: int, corner: Corner) -> None:
        """Undo the stabilization of a smaller grid at the X in a column."""
        self.shift_to(stabilize(*smaller, column, corner), "This puts the small square of the next move in place.")
        here = self.here
        move = Stabilization(column, smaller.X[column - 1], corner, self.link_type, len(smaller.X), undone=True)
        new_column, new_row = _new_places(move)
        after = GridPicture(*smaller, here.columns[:new_column - 1] + here.columns[new_column:],
                            here.rows[:new_row - 1] + here.rows[new_row:],
                            components=here.components[:new_column - 1] + here.components[new_column:])
        self._add(move, _stabilization_text(move, _letter_at(after, column)), after,
                  *_square_marks(after, here, move)[::-1])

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
                  link_type: LinkType, next_name: int) -> tuple[Section, GridPicture, int]:
    """The section for links of one type from a drawn grid to another one, the last picture, and the next name that is
    free (_GridWalk)."""
    walk = _GridWalk(start, link_type, next_name)
    for link in links:
        walk.follow(link)
    walk.shift_to(end, f"Now the grid is {end_name} as it was given.")
    if not walk.steps:
        text = (*text, f"This grid is {end_name} already, so there is no move here.")
        section = Section(name, text, (), ((f"This is {end_name}", walk.here),), link_type)
    else:
        section = Section(name, text, tuple(walk.steps), link_type=link_type, goal=(f"Goal: {end_name}", walk.here))
    return section, walk.here, walk.next_name


# ---- sentences about braids ----

NG_THURSTON = 'Ng and Thurston, arXiv:0812.3665v2'
BIRMAN_MENASCO = 'Birman and Menasco, arXiv:0802.1072v2'
NG = 'Ng, arXiv:1010.0451v2'
SUBSCRIPTS = str.maketrans('0123456789', '₀₁₂₃₄₅₆₇₈₉')


def word_name(word: Word) -> str:
    """A word with powers.

    >>> word_name((1, 1, -2, 1, -3, -3)), word_name(())
    ('σ₁² σ₂⁻¹ σ₁ σ₃⁻²', '1 (the trivial braid)')
    """
    if not word:
        return '1 (the trivial braid)'
    names = []
    for letter, run in groupby(word):
        exponent = len(list(run)) * (1 if letter > 0 else -1)
        power = '' if exponent == 1 else str(exponent).translate(SUPERSCRIPTS)
        names.append('σ' + str(abs(letter)).translate(SUBSCRIPTS) + power)
    return ' '.join(names)


def component_name(name: int) -> str:
    """The letter for the name of a component: A, B, ..., Z, A1, B1, ..."""
    turn, letter = divmod(name, len(ascii_uppercase))
    return ascii_uppercase[letter] + (str(turn) if turn else '')


def _signed(number: int) -> str:
    """A number with a minus sign as in formulas."""
    return str(number).replace('-', '−')


def _word_text(move: WordMove, noun: str) -> tuple[str, tuple[str, ...]]:
    """The title and the sentences of a move. noun is 'knot' or 'link'."""
    match move:
        case Relation(_, old, new):
            same = "This only moves the strands, so it is still the same braid."
            if not new:
                return 'Pull two strands apart', (
                    f"{word_name(old[:1])} and {word_name(old[1:])} are next to each other and undo each other. So "
                    f"both crossings disappear (Reidemeister II).", same)
            if not old:
                return 'Lay two strands over each other', (
                    f"The two crossings {word_name(new[:1])} and {word_name(new[1:])} appear next to each other. They "
                    f"undo each other (Reidemeister II).", same)
            if len(old) == 2:
                return f"Exchange {word_name(old[:1])} and {word_name(old[1:])}", (
                    "The two crossings have no strand in common, so they slide past each other.", same)
            return 'Move a strand across a crossing', (
                f"{word_name(old)} = {word_name(new)}. One of three strands moves across the crossing of the other two "
                f"(Reidemeister III).", same)
        case Slide(number):
            crossings = 'crossing' if abs(number) == 1 else f"{abs(number)} crossings"
            way = f"first {crossings}", 'end'
            if number < 0:
                way = f"last {crossings}", 'beginning'
            return f"Slide {_counted(abs(number), 'crossing')} around", (
                f"Slide the {way[0]} around the closed braid to the {way[1]} of the word.",
                f"This is a conjugation. Only the place where the closed braid is cut open moves, so the transverse "
                f"{noun} stays the same ({NG_THURSTON}, Proposition 4).")
        case Turn(n):
            return 'Turn the braid over', (
                f"Turn the closed braid by half a turn about its core, so that the top strand becomes the bottom one. "
                f"Each σᵢ becomes the σ with index {n} − i, with the same sign.",
                f"This is conjugation by the half twist, and it keeps the transverse {noun} ({NG_THURSTON}, "
                f"Proposition 4).")
        case Conjugation(by):
            size = f", which has {_counted(len(by), 'crossing')}" if len(by) > 8 else ''
            return 'Conjugate', (
                f"Conjugating a braid X by a braid c gives c⁻¹ X c. In the closed braid the two new pieces meet and "
                f"undo each other. Here c = {word_name(by)}{size}.",
                f"The second picture shows the result, written with another word. A conjugation keeps the transverse "
                f"{noun} ({NG_THURSTON}, Proposition 4).")
        case Rewriting():
            return 'Write the same braid with another word', (
                "The two words are words for the same braid: the relations of the braid group lead from one to the "
                "other.",)
        case BraidStabilization(n, undone):
            letter = word_name((n,))
            if undone:
                return f"Remove the last strand with {letter}", (
                    f"Strand {n + 1} is used only in the last crossing {letter}, which is positive. Pulling the loop "
                    f"tight removes both.",
                    f"This is a positive stabilization, read backwards. It keeps the transverse {noun} ({NG_THURSTON}, "
                    f"Proposition 4).")
            return f"Add a strand with {letter}", (
                f"Strand {n + 1} is added at the bottom, with one positive crossing {letter} at the end of the word.",
                f"A positive stabilization keeps the transverse {noun} ({NG_THURSTON}, Proposition 4).")
        case StabilizationRemoved(n):
            letter = word_name((-n,))
            return f"Remove the last strand with {letter}", (
                f"Strand {n + 1} is used only in the last crossing {letter}, which is negative. Both are removed, and "
                f"what is left is the smaller braid on {_counted(n, 'strand')}.",)
        case FlypeMove((u, v, w, e)):
            sign = 'positive' if e == 1 else 'negative'
            return f"A {sign} flype", (
                f"The word is σ₁ᵘ σ₂ᵛ σ₁ʷ σ₂ᵋ with u = {_signed(u)}, v = {_signed(v)}, w = {_signed(w)} and "
                f"ε = {_signed(e)}. The flype turns a part of the diagram over. In the word the blocks u and w change "
                f"places.", f"This flype keeps the knot type ({BIRMAN_MENASCO}, Theorem 3).")


# ---- the search for single moves ----

Coloured = tuple[Word, Names]    # a word, and the component of each strand at the left edge


def _cyclic(word: Word, components: Names) -> Coloured:
    """The same for all rotations of a word, with the components of the strands carried along: the smallest rotation,
    and if several places give it, the smallest components."""
    place = _first_rotation(word)
    components = tuple(labels_after(components, word[:place]))
    word = word[place:] + word[:place]
    if len(set(components)) == 1:
        return word, components
    period = next((k for k in range(1, len(word)) if word[k:] + word[:k] == word), 0)
    fitting = [components]
    while period and (after := tuple(labels_after(fitting[-1], word[:period]))) != components:
        fitting.append(after)
    return word, min(fitting)


def _single_moves(n: int, start: Coloured, goal: Coloured) -> list[Coloured] | None:
    """Cyclic words from start to goal, one relation or one turn at a time, or None if MAX_PICTURE_WORDS words give no
    path. A relation can also be read backwards, as the search goes on from both ends."""
    ends = _cyclic(*start), _cyclic(*goal)
    if ends[0] == ends[1]:
        return [ends[0]]
    before: tuple[dict[Coloured, Coloured | None], ...] = {ends[0]: None}, {ends[1]: None}
    todo = deque([ends[0]]), deque([ends[1]])

    def back(side: int, coloured: Coloured | None) -> list[Coloured]:
        path = []
        while coloured is not None:
            path.append(coloured)
            coloured = before[side][coloured]
        return path

    while todo[0] or todo[1]:
        side = 0 if todo[0] and (not todo[1] or len(before[0]) <= len(before[1])) else 1
        word, components = here = todo[side].popleft()
        others = [_cyclic(new, tuple(labels_after(components, by))) for new, by in _neighbours(word)]
        for other in (*others, _cyclic(turned(n, word), components[::-1])):
            if other in before[side]:
                continue
            if len(before[0]) + len(before[1]) >= MAX_PICTURE_WORDS:
                return None
            before[side][other] = here
            if other in before[1 - side]:
                return [*back(0, other)[::-1], *back(1, other)[1:]]
            todo[side].append(other)
    return None


# ---- walking along braids ----

def _places(first: int, number: int) -> tuple[Mark, ...]:
    """The mark for number crossings from number first on, or none."""
    return (Mark('', tuple(range(first, first + number))),) if number else ()


class _BraidWalk:
    """A drawn braid and the steps that have changed it. noun is 'knot' or 'link'."""

    def __init__(self, start: BraidPicture, noun: str) -> None:
        self.here = start
        self.noun = noun
        self.steps: list[Step] = []

    def add(self, move: WordMove, after: BraidPicture, before_marks: tuple[Mark, ...] = (),
            after_marks: tuple[Mark, ...] = (), warning: str = '') -> None:
        """Add a step. after has no marks."""
        self.steps.append(Step(move, *_word_text(move, self.noun), replace(self.here, marks=before_marks),
                               replace(after, marks=after_marks), warning))
        self.here = after

    def slide(self, number: int) -> None:
        """Slide crossings around the closed braid (Slide)."""
        here, m = self.here, len(self.here.word)
        cut, few = number % m, abs(number)
        after = replace(here, word=here.word[cut:] + here.word[:cut],
                        components=tuple(labels_after(here.components, here.word[:cut])))
        ends = _places(1, few), _places(m - few + 1, few)
        self.add(Slide(number), after, *(ends if number > 0 else ends[::-1]))

    def relation(self, place: int, old: Word, new: Word) -> None:
        """Put new in place of the letters old, the first of which is number place."""
        word = self.here.word
        after = replace(self.here, word=word[:place - 1] + new + word[place - 1 + len(old):])
        self.add(Relation(place, old, new), after, _places(place, len(old)), _places(place, len(new)))

    def single_move(self, goal: Coloured) -> None:
        """Add the relation or the turn that leads to a cyclic word, after a slide if the relation goes across the place
        where the braid is cut open."""
        n, word, components = self.here.n_strands, self.here.word, self.here.components
        m = len(word)
        for first in range(m):
            rotated, carried = word[first:] + word[:first], tuple(labels_after(components, word[:first]))
            for length in range(2, min(3, m) + 1):
                old = rotated[:length]
                new = _rewritten(old)
                if new is None or _cyclic(new + rotated[length:], carried) != goal:
                    continue
                at_the_end, at_the_start = m - first, first + length - m    # letters on the two sides of the cut
                if at_the_start <= 0:
                    self.relation(first + 1, old, new)
                elif at_the_end <= at_the_start:
                    self.slide(-at_the_end)
                    self.relation(1, old, new)
                else:
                    self.slide(at_the_start)
                    self.relation(m - length + 1, old, new)
                return
        for first in range(m + 1):
            for k in (*range(1, n), *range(-1, -n, -1)):
                if _cyclic((*word[:first], k, -k, *word[first:]), components) == goal:
                    self.relation(first + 1, (), (k, -k))
                    return
        after = replace(self.here, word=turned(n, word), components=components[::-1])
        _require(_cyclic(after.word, after.components) == goal, f"no single move leads from {self.here} to {goal}")
        self.add(Turn(n), after)

    def single_moves(self, goal: Coloured) -> bool:
        """Go to a word, with these components, by single moves. False if the search finds none, and then nothing is
        added."""
        path = _single_moves(self.here.n_strands, (self.here.word, self.here.components), goal)
        if path is None:
            return False
        for coloured in path[1:]:
            self.single_move(coloured)
        if (self.here.word, self.here.components) != goal:
            m = len(self.here.word)
            self.slide(next(number for number in sorted(range(-((m - 1) // 2), m // 2 + 1), key=abs) if number and (
                self.here.word[number % m:] + self.here.word[:number % m],
                tuple(labels_after(self.here.components, self.here.word[:number % m]))) == goal))
        return True


NOT_FOUND = "No path of single moves was found for this, so it is shown in one step."


def _changed_word(start: BraidPicture, move: Conjugation | Rewriting, after: BraidPicture, noun: str
                  ) -> tuple[tuple[Step, ...], tuple[Step, ...], tuple[str, ...]]:
    """The single moves from a braid to another word for it or for a conjugate, the same in one step, and the sentence
    that says if none were found. Then the first ones are the one step too."""
    large, small = _BraidWalk(start, noun), _BraidWalk(start, noun)
    large.add(move, after)
    if small.single_moves((after.word, after.components)):
        return tuple(small.steps), tuple(large.steps), ()
    return tuple(large.steps), tuple(large.steps), (NOT_FOUND,)


def _section(name: str, text: tuple[str, ...], steps: tuple[Step, ...], main: tuple[Step, ...]) -> Section:
    """A section, without main steps if these are the same."""
    return Section(name, text, steps, main=() if main == steps else main)


def _conjugation_section(here: BraidPicture, by: Word, word: Word, noun: str) -> tuple[list[Section], BraidPicture]:
    """The section for a conjugation by a braid, with the result written as a given word, and the picture at its end.
    There is no section if the picture stays the same."""
    after = replace(here, word=word, components=tuple(labels_after(here.components, by)))
    if after == here:
        return [], here
    steps, main, note = _changed_word(here, Conjugation(by), after, noun)
    return [_section('Conjugation', note, steps, main)], after


def _strand_section(here: BraidPicture, move: BraidMove, noun: str) -> tuple[Section, BraidPicture]:
    """The section for a stabilization or a destabilization, and the picture at its end. Where the word that is needed
    is another one for the same braid, moves to it are part of the section."""
    n, word = here.n_strands, move.braid.word
    steps: tuple[Step, ...] = ()
    main: tuple[Step, ...] = ()
    note: tuple[str, ...] = ()
    if move.kind == 'destabilization':
        longer = replace(here, word=(*word, n - 1))
        if longer != here:
            steps, main, note = _changed_word(here, Rewriting(), longer, noun)
        walk = _BraidWalk(longer, noun)
        walk.add(BraidStabilization(n - 1, undone=True),
                 BraidPicture(n - 1, word, here.components[:-1]), _places(len(word) + 1, 1))
        return _section('Destabilization', note, (*steps, *walk.steps), (*main, *walk.steps)), walk.here
    walk = _BraidWalk(here, noun)
    walk.add(BraidStabilization(n), BraidPicture(n + 1, (*here.word, n), (*here.components, here.components[-1])),
             after_marks=_places(len(here.word) + 1, 1))
    after = replace(walk.here, word=word)
    if after != walk.here:
        steps, main, note = _changed_word(walk.here, Rewriting(), after, noun)
    return _section('Stabilization', note, (*walk.steps, *steps), (*walk.steps, *main)), after


def _chain_sections(start: BraidPicture, moves: Sequence[BraidMove], end: Braid, noun: str
                    ) -> tuple[list[Section], BraidPicture]:
    """The sections for a chain of moves from a braid, and the picture at the end, which has the word of the last
    braid."""
    sections, here = [], start
    for move in moves:
        if move.by is not None:
            new, here = _conjugation_section(here, move.by.word, move.braid.word, noun)
        else:
            section, here = _strand_section(here, move, noun)
            new = [section]
        sections += new
    after = replace(here, word=end.word)
    if after != here:
        steps, main, note = _changed_word(here, Rewriting(), after, noun)
        sections.append(_section('Another word', note, steps, main))
    return sections, after


NOT_AN_ISOTOPY = (
    "This step is not a transverse isotopy. The program listed the flypes of the two braids up to conjugation, and no "
    "positive flype leads from one to the other. So the two transverse knots are different, although they have the "
    f"same knot type ({BIRMAN_MENASCO}, Theorem 3).")


def _flype_marks(form: FlypeForm, order: str) -> tuple[Mark, ...]:
    """The marks of the four blocks of a side of a flype, which stand in this order. The blocks u and w are powers of
    sigma_1, and v and ε are powers of sigma_2."""
    lengths = {'u': abs(form.u), 'v': abs(form.v), 'w': abs(form.w), 'ε': abs(form.e)}
    marks, place = [], 1
    for label in order:
        marks.append(Mark(label, tuple(range(place, place + lengths[label]))))
        place += lengths[label]
    return tuple(marks)


def _flype_sections(start: BraidPicture, form: FlypeForm, first_by: Word, second_by: Word, end: Braid
                    ) -> tuple[list[Section], BraidPicture]:
    """The sections for a negative flype: a conjugation to its first side, the flype, and a conjugation from its second
    side. first_by and second_by conjugate the two given braids to the sides."""
    sections, here = _conjugation_section(start, first_by, form.word(), 'knot')
    walk = _BraidWalk(here, 'knot')
    walk.add(FlypeMove(form), replace(here, word=form.exchanged().word()), _flype_marks(form, 'uvwε'),
             _flype_marks(form, 'wvuε'), NOT_AN_ISOTOPY)
    last, here = _conjugation_section(walk.here, inverse_word(second_by), end.word, 'knot')
    return [*sections, Section('Flype', (), tuple(walk.steps)), *last], here


def _stabilization_section(here: BraidPicture) -> tuple[Section, BraidPicture]:
    """The section that takes the last strand with its one crossing sigma_n^(-1) from a braid B sigma_n^(-1), and the
    picture of B."""
    n = here.n_strands - 1
    after = BraidPicture(n, here.word[:-1], here.components[:-1])
    walk = _BraidWalk(here, 'knot')
    walk.add(StabilizationRemoved(n), after, _places(len(here.word), 1), warning=(
        f"This step is not a transverse isotopy. It undoes a transverse stabilization ({NG_THURSTON}, Proposition 3). "
        f"So sl goes up by 2, from {_signed(here.braid.self_linking)} to {_signed(after.braid.self_linking)}. The knot "
        f"type stays the same."))
    return Section('The stabilization', (), tuple(walk.steps)), after


# ---- checking the steps ----

def _require(condition: bool, what: str) -> None:
    if not condition:
        raise RuntimeError(f"move_steps has a bug: {what}")


def _edges(picture: GridPicture) -> dict[int, tuple[int, int]]:
    """For the name of each column, the names of the rows of its X and its O. Exchanges and shifts keep this."""
    return {name: (picture.rows[x - 1], picture.rows[o - 1])
            for name, x, o in zip(picture.columns, picture.X, picture.O, strict=True)}


def _component_names(picture: GridPicture) -> dict[int, int]:
    """For the name of each column, the name of its component. Empty for a knot. Exchanges and shifts keep this."""
    return dict(zip(picture.columns, picture.components, strict=True)) if picture.components else {}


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


def _is_grid_step(move: GridMove | WordMove, before: GridPicture, after: GridPicture) -> bool:
    """Whether a step on grids is right, with all numbers of its move. This compares the edges by their names, and the
    grids by grid_moves.py. Each column of a link keeps its component. It uses nothing of what made the step."""
    match move:
        case Shift():
            return (_edges(before) == _edges(after) and _component_names(before) == _component_names(after)
                    and _is_rotation(before.columns, after.columns, move.columns)
                    and _is_rotation(before.rows, after.rows, move.rows))
        case Exchange():
            changed, kept = (('columns', 'rows') if move.line == 'column' else ('rows', 'columns'))
            return (after.grid in exchange_moves(*before.grid) and _edges(before) == _edges(after)
                    and _component_names(before) == _component_names(after)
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
            # Both columns of the small square belong to the component of the X
            components = _component_names(smaller)
            if components:
                components[column] = components[old_column]
            return (_edges(larger) == edges and _component_names(larger) == components
                    and tuple(c for c in larger.columns if c != column) == smaller.columns
                    and tuple(r for r in larger.rows if r != row) == smaller.rows)
    return False


def _is_stabilization_removed(move: StabilizationRemoved, before: BraidPicture, after: BraidPicture) -> bool:
    """Whether a step takes the last strand and the last letter sigma_n^(-1) from a braid B sigma_n^(-1), with B on n
    strands, and sl goes up by 2."""
    n = after.n_strands
    return (move.n_strands == n == before.n_strands - 1 and before.word == (*after.word, -n)
            and before.components == (*after.components, after.components[-1])
            and before.marks == _places(len(before.word), 1) and not after.marks
            and after.braid.self_linking == before.braid.self_linking + 2)


def _is_braid_step(move: GridMove | WordMove, before: BraidPicture, after: BraidPicture) -> bool:
    """Whether a step on braids is right, with all numbers of its move, and the components go where it sends them.
    Braids are compared by same_braid. All moves but StabilizationRemoved keep the self-linking numbers."""
    if isinstance(move, StabilizationRemoved):
        return _is_stabilization_removed(move, before, after)
    if (before.self_linking_numbers, before.linking_numbers) != (after.self_linking_numbers, after.linking_numbers):
        return False
    n, word = before.n_strands, before.word
    same_strands = before.components == after.components
    no_marks = not before.marks and not after.marks
    match move:
        case Relation(place, old, new):
            start, rest = word[:place - 1], word[place - 1 + len(old):]
            return (word == start + old + rest and after.word == start + new + rest and same_strands
                    and before.marks == _places(place, len(old)) and after.marks == _places(place, len(new))
                    and same_braid(before.braid, after.braid))
        case Slide(number):
            first = word[:number] if number > 0 else word[:len(word) + number]
            ends = _places(1, abs(number)), _places(len(word) - abs(number) + 1, abs(number))
            return (0 < abs(number) < len(word) and after.word == word[len(first):] + first
                    and (before.marks, after.marks) == (ends if number > 0 else ends[::-1])
                    and after.components == tuple(labels_after(before.components, first)))
        case Turn():
            return (move.n_strands == n and no_marks and after.components == before.components[::-1]
                    and same_braid(_conjugated_by(before.braid, Braid(n, half_twist(n))), after.braid))
        case Conjugation(by):
            return (no_marks and after.components == tuple(labels_after(before.components, by))
                    and same_braid(_conjugated_by(before.braid, Braid(n, by)), after.braid))
        case Rewriting():
            return no_marks and same_strands and same_braid(before.braid, after.braid)
        case BraidStabilization():
            smaller, larger = (after, before) if move.undone else (before, after)
            return (move.n_strands == smaller.n_strands == larger.n_strands - 1
                    and larger.word == (*smaller.word, smaller.n_strands)
                    and larger.components == (*smaller.components, smaller.components[-1])
                    and larger.marks == _places(len(larger.word), 1) and not smaller.marks)
        case FlypeMove(form):
            return (n == after.n_strands == 3 and word == form.word() and after.word == form.exchanged().word()
                    and same_strands and before.marks == _flype_marks(form, 'uvwε')
                    and after.marks == _flype_marks(form, 'wvuε'))
    return False


def _is_right(step: Step) -> bool:
    """Whether a step is right."""
    before, after = step.before, step.after
    if isinstance(before, GridPicture) and isinstance(after, GridPicture):
        return _is_grid_step(step.move, before, after)
    if isinstance(before, BraidPicture) and isinstance(after, BraidPicture):
        return _is_braid_step(step.move, before, after)
    return False


def _check_steps(steps: Sequence[Step], start: Picture, end: Picture) -> None:
    """Raise RuntimeError unless every step is right and they lead from one picture to another one."""
    here = start
    for step in steps:
        _require(_plain(step.before) == here, f"the step {step.move} does not start at {here}")
        _require(_is_right(step), f"the step {step.move} from {step.before} to {step.after} is wrong")
        here = _plain(step.after)
    _require(here == end, f"the steps end at {here} and not at {end}")


def _check_grid_section(section: Section, start: GridPicture, end: GridPicture) -> None:
    """Raise RuntimeError unless every step is right, they lead from one picture to another one, and all keep tb and rot
    of L+ for type I and those of L- for type II. This is for knots, and _check_link_section is for links."""
    _check_steps(section.steps, start, end)
    for step, picture in _step_grids(section):
        kept = [grid.classical if section.link_type == 'I' else grid.classical_minus for grid in (start, picture)]
        _require(kept[0] == kept[1], f"the step {step.move} changes tb or rot from {kept[0]} to {kept[1]}")


def _step_grids(section: Section) -> Iterator[tuple[Step, GridPicture]]:
    """The grids before and after each step of a section, whose marks have to be edges of the grid."""
    for step in section.steps:
        for picture in (step.before, step.after):
            assert isinstance(picture, GridPicture)
            _require(set(picture.marked_columns) <= set(picture.columns) and set(picture.marked_rows) <= set(
                picture.rows), f"the step {step.move} marks an unknown edge")
            yield step, picture


def _check_link_section(section: Section, start: GridPicture, end: GridPicture, first: GridDiagram) -> None:
    """Raise RuntimeError unless every step on the grids of a link is right, they lead from one picture to another one,
    and all keep tb and rot of each component of L+ and the linking number of each two, by their names.

    first is the grid of the first link, with the numbers of its components. In the picture at the start, the columns of
    component k must have the name k, and the numbers by the names must be those of first."""
    _require(section.link_type == 'I', "only links of type I keep the Legendrian link")
    for k, component in enumerate(first.components):
        names = {start.components[column] for column, _ in component}
        _require(names == {k}, f"component {k} of the first link has the names {names}")
    pairs = combinations(range(len(first.components)), 2)
    given = (dict(enumerate(zip(first.tb(), first.rot(), strict=True))),
             {pair: first.linking_number(*pair) for pair in pairs})
    _require(start.component_numbers == given, f"the first link has the numbers {given}, not {start.component_numbers}")
    _check_steps(section.steps, start, end)
    for step, picture in _step_grids(section):
        _require(picture.component_numbers == given, f"the step {step.move} changes the numbers of the components from "
                 f"{given} to {picture.component_numbers}")


# ---- before the first move: plats, grids and their braids ----

def _flips(plat: PlatDiagram) -> list[bool]:
    """The flips with which PlatDiagram.to_grid orients the grid of a plat."""
    return [knot['line_segments'][0].orientation == 'l' for knot in plat.knots]


def _passes(shown: ShownGrid) -> list[tuple[str, int, int]]:
    """How the knot of a grid goes through its crossings with numbers, in cyclic order: ('over' or 'under', number, 1
    going to the right in the front or -1 going to the left). It starts at the X in column 1. Columns go from X to O and
    pass over, and rows go from O to X. Right along a row and down a column is to the right in the front."""
    X, O = shown.grid.grid
    numbers = {point: number for number, point in enumerate(shown.numbers, 1)}
    passes, column = [], 1
    while True:
        x, o = X[column - 1], O[column - 1]
        down = 1 if o < x else -1
        passes += [('over', numbers[column, row], down) for row in range(x, o, -down) if (column, row) in numbers]
        end = X.index(o) + 1
        right = 1 if end > column else -1
        passes += [('under', numbers[c, o], right) for c in range(column, end, right) if (c, o) in numbers]
        column = end
        if column == 1:
            return passes


def _check_numbers(plat: PlatPicture, shown: ShownGrid, flips: Sequence[bool]) -> None:
    """Raise RuntimeError unless the numbered points of a grid are exactly its crossings, one for each crossing of the
    plat, and the knot goes through the crossings of the plat and of the grid in the same cyclic order and direction,
    over or under in both."""
    _require(len(shown.numbers) == len(plat.front_crossings) and sorted(shown.numbers) == sorted(shown.crossings),
             f"the numbers {shown.numbers} are not at the crossings of {shown.grid.grid}")
    meetings, = _plat_meetings(plat.n_strands, plat.front_crossings, flips)
    in_plat = [(kind, number + 1, direction) for kind, number, direction in meetings if kind in ('over', 'under')]
    in_grid = _passes(shown)
    _require(len(in_grid) == len(in_plat) and (not in_plat or _from_least(in_grid) == _from_least(in_plat)),
             f"the numbers {shown.numbers} are at other crossings of {shown.grid.grid} than those of the plat")


def _column_letters(grid: XO) -> tuple[Word, ...]:
    """The letters that each column gives to the braid of a grid, found from the rows that it crosses and not from a
    list of strands as in grid_braid_columns. In column c, row r is present if it runs to the right over c, or if one of
    the two pieces of a split row does. The strand in a present row with a present rows above it is in place a + 1, not
    counting the strand of the column. So a column that goes down past this strand gives the letter a + 1, and one that
    goes up gives -(a + 1)."""
    X, O = grid
    letters = []
    for column, (start, end) in enumerate(zip(X, O, strict=True), 1):
        present = [row for row in range(len(X), 0, -1) if row not in (start, end)
                   and (O.index(row) + 1 < column < X.index(row) + 1
                        or (X.index(row) < O.index(row) and not X.index(row) + 1 <= column <= O.index(row) + 1))]
        places = [(row, place) for place, row in enumerate(present, 1)]
        letters.append(tuple(place for row, place in places if end < row < start) if end < start else
                       tuple(-place for row, place in reversed(places) if start < row < end))
    return tuple(letters)


def _check_columns(shown: ShownGrid, picture: BraidPicture, columns: Sequence[Word], given: Braid) -> None:
    """Raise RuntimeError unless each column of a grid with split rows gives the letters in columns, the blocks of the
    picture are these letters with the numbers of their columns, and all together are the braid that was given."""
    _require(picture.n_strands == len(shown.split_rows), f"the braid has {picture.n_strands} strands and the grid has "
             f"{len(shown.split_rows)} split rows")
    found = _column_letters(shown.grid.grid)
    _require(tuple(columns) == found, f"the columns give the letters {found} and not {tuple(columns)}")
    _require(picture.braid == given and given.word == tuple(letter for word in columns for letter in word),
             f"the columns give the braid {picture.braid} and not {given}")
    places = [place for mark in picture.marks for place in mark.places]
    _require(places == list(range(1, len(picture.word) + 1)) and [
        (mark.label, tuple(picture.word[place - 1] for place in mark.places)) for mark in picture.marks] == [
            (str(column), word) for column, word in enumerate(columns, 1) if word],
        f"the blocks {picture.marks} are not the letters {tuple(columns)} of the columns")


def _plat_section(name: str, plat: PlatDiagram, grid: GridPicture) -> Section:
    """The front of a plat, the front of its grid and the grid, with the same numbers at their crossings. name is
    'plat', or 'first plat' or 'second plat' if there are two diagrams."""
    flips = _flips(plat)
    made, numbers = plat_grid_with_crossings(plat.n_strands, plat.front_crossings, flips)
    _require(made.to_xo() == (list(grid.X), list(grid.O)), f"{grid.grid} is not the grid of the {name}")
    picture = PlatPicture(plat.n_strands, tuple(plat.front_crossings))
    front, shown = ShownGrid(grid, 'front', numbers), ShownGrid(grid, 'grid', numbers)
    _check_numbers(picture, shown, flips)
    return Section(f'The {name} as a grid', (
        f"These are the {name}, the front of its grid, and the grid. "
        + ("A crossing has the same number in all three, counted from the left in the plat." if numbers else
           "They have no crossings."),
        f"The front of the grid is that of the plat, up to an isotopy of the plane that keeps it a front. So the knot "
        f"is the same ({OSZT}, proof of Proposition 4.4)."),
        pictures=((f'The {name}', picture), ('The front of its grid', front), ('Its grid', shown)))


def _check_smaller(grid: GridPicture, given: Braid) -> None:
    """Raise RuntimeError unless the smaller grid is the one whose braid was compared."""
    n_strands, columns = grid_braid_columns(grid.grid)
    _require((n_strands, tuple(letter for word in columns for letter in word)) == (given.n_strands, given.word),
             f"the steps end at {grid.grid}, whose braid is not {given}")


def _smaller_section(name: str, start: GridPicture, given: Braid, next_name: int
                     ) -> tuple[tuple[Section, ...], GridPicture, int]:
    """The steps from the grid of a plat to the smaller one from which transverse_pushoff reads the braid, the smaller
    grid with the names that it has after them, and the next name that is free. There is no section if the grid of the
    plat is not made smaller."""
    reduction = reduce_grid(start.grid, MAX_PUSHOFF_GRIDS)
    if not reduction.links:
        _check_smaller(start, given)
        return (), start, next_name
    section, end, next_name = _grid_section(f'A smaller grid of the {name}', (
        f"The program reads the braid from a smaller grid. These steps make the grid of the {name} smaller.",
        f"Exchange moves and stabilizations of type I, done or undone, keep the Legendrian knot ({DYNNIKOV_SHASTIN}, "
        f"Theorem 4.1)."), start, reduction.links, reduction.grid, 'the smaller grid', 'I', next_name)
    _check_grid_section(section, start, end)
    _check_smaller(end, given)
    return (section,), end, next_name


def _braid_section(name: str, grid: GridPicture, given: Braid, shortened: Braid, start: str) -> Section:
    """The grid with split rows, and its braid with a block for each column that gives letters. start says what starts
    at the shortened braid."""
    n_strands, columns = grid_braid_columns(grid.grid)
    marks, place = [], 1
    for column, word in enumerate(columns, 1):
        if word:
            marks.append(Mark(str(column), tuple(range(place, place + len(word)))))
        place += len(word)
    braid = Braid(n_strands, tuple(letter for word in columns for letter in word))
    picture = BraidPicture(n_strands, braid.word, braid.strand_components, tuple(marks))
    shown = ShownGrid(grid, 'grid', split=True)
    _check_columns(shown, picture, columns, given)
    if marks:
        blocks = "Each block has the crossings of one column, with the number of the column."
        if len(marks) < len(columns):
            blocks += " Some columns pass over no row and have no block."
    else:
        blocks = "No column passes over a row, so the braid has no crossings."
    text: tuple[str, ...] = (
        "Each row that runs to the left is split into two pieces that run to the right. All rows pass under the "
        "columns.",
        f"This gives a braid, and its closure is the transverse pushoff of the knot ({NG_THURSTON}, Section 2.4). "
        f"{blocks}")
    if given != shortened:
        text += (f"{start} at a shorter braid, which has {_counted(shortened.n_strands, 'strand')} and "
                 f"{_counted(len(shortened.word), 'crossing')}.",)
    return Section(f'The braid of the {name}', text,
                   pictures=(('The grid with split rows', shown), ('Its braid', picture)))


def _legendrian_origins(diagrams: tuple[Diagram, Diagram], grids: tuple[GridPicture, GridPicture]
                        ) -> tuple[Section, ...]:
    """The sections before the first move for Legendrian knots: each plat with its grid, as the first page shows it."""
    return tuple(_plat_section(f'{which} plat', diagram, grid)
                 for which, diagram, grid in zip(('first', 'second'), diagrams, grids, strict=True)
                 if isinstance(diagram, PlatDiagram))


def _transverse_origin(which: str, diagram: Diagram, given: Braid, shortened: Braid, start: str, next_name: int
                       ) -> tuple[list[Section], int]:
    """The sections before the first move for one transverse knot: how a plat becomes a grid and this a smaller one, and
    how a grid becomes a braid. There are none for a braid. Also the next name that is free. which is 'first ' or
    'second ' if there are two diagrams, and otherwise empty. start says what starts at the shortened braid."""
    if isinstance(diagram, Braid):
        return [], next_name
    name = which + _kind(diagram)
    sections: list[Section] = []
    grid = _drawn(knot_grid(diagram), next_name)
    next_name += grid.size
    if isinstance(diagram, PlatDiagram):
        sections.append(_plat_section(name, diagram, grid))
        smaller, grid, next_name = _smaller_section(name, grid, given, next_name)
        sections += smaller
    return [*sections, _braid_section(name, grid, given, shortened, start)], next_name


def _transverse_origins(diagrams: tuple[Diagram, Diagram], given: tuple[Braid, Braid], shortened: tuple[Braid, Braid]
                        ) -> tuple[Section, ...]:
    """The sections before the first move for two transverse knots. The edges of the second diagram have other names
    than those of the first one."""
    sections: list[Section] = []
    next_name = 0
    for which, diagram, braid, short in zip(('first ', 'second '), diagrams, given, shortened, strict=True):
        new, next_name = _transverse_origin(which, diagram, braid, short, 'The comparison starts', next_name)
        sections += new
    return tuple(sections)


# ---- comparisons of Legendrian knots ----

TO_A, TO_B, A_TO_B = 'From the first grid to A', 'From the second grid to B', 'From A to B'
PLAN = (
    "1. The first knot is also the knot of A. Moves that keep it lead from the first grid to A.",
    "2. The second knot is also the knot of B. Moves that keep it lead from the second grid to B.",
    "3. A and B have one thing in common, a second Legendrian knot called L−. Moves that keep L− lead from A to B.",
    "4. If the two knots were the same, exchange moves would lead from A to B. The last page shows that they don't.")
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


def _origins(first: GridDiagram | PlatDiagram, second: GridDiagram | PlatDiagram) -> tuple[str, ...]:
    """A paragraph about where the grids come from, if they were not given."""
    plats = [which for diagram, which in ((first, 'first'), (second, 'second')) if isinstance(diagram, PlatDiagram)]
    if not plats:
        return ()
    start = ("Both diagrams were given as plats. Each" if len(plats) == 2 else
             f"The {plats[0]} diagram was given as a plat. It")
    return (f"{start} was turned into the grid shown here, whose front is that of the plat, up to an isotopy of the "
            f"plane that keeps it a front.",)


def _legendrian_sections(first: Diagram, second: Diagram, comparison: Comparison) -> tuple[Section, ...]:
    if isinstance(first, Braid) or isinstance(second, Braid):
        raise TypeError("The comparison is one of Legendrian knots, which are given by grids or plats, not by braids")
    if comparison.answer == 'undecided' or comparison.reason is Reason.CLASSICAL_INVARIANTS:
        raise _no_moves(comparison.answer, comparison.reason.value)
    _check_belongs(check_certificate(first, second, comparison))
    certificate = comparison.certificate
    grids = knot_grid(first), knot_grid(second)
    start = _drawn(grids[0], 0)
    origins = _origins(first, second)
    if isinstance(certificate, Chain):
        section, end, _ = _grid_section('From the first grid to the second', (), start, certificate.links, grids[1],
                                        'the second grid', 'I', start.size)
        if not section.steps:
            origins += ("The two grids are the same, so there is no move to show.",)
        _check_grid_section(section, start, end)
        sections = [section] if section.steps else []
        _require(end.grid == grids[1], "the steps do not end at the second grid")
    else:
        assert isinstance(certificate, SeparatedGrids)    # check_certificate accepts nothing else
        _check_classes(certificate)
        to_a, grid_a, name = _grid_section(TO_A, (
            "These moves keep the first knot, so A is another grid of it.",), start, certificate.first_to_a,
            certificate.grid_a, 'the grid A', 'I', start.size)
        a_to_b, last, name = _grid_section(A_TO_B, L_PLUS_AND_MINUS, grid_a, certificate.a_to_b,
                                           certificate.grid_b, 'the grid B', 'II', name)
        # The edges of the second knot get names of their own, as they have nothing to do with those above
        end = _drawn(grids[1], name)
        to_b, grid_b, _ = _grid_section(TO_B, (
            "These moves keep the second knot, so B is another grid of it.",), end, certificate.second_to_b,
            certificate.grid_b, 'the grid B', 'I', name + end.size)
        _check_grid_section(to_a, start, grid_a)
        _check_grid_section(to_b, end, grid_b)
        _check_grid_section(a_to_b, grid_a, last)
        _require((grid_a.grid, grid_b.grid, last.grid) == (certificate.grid_a, certificate.grid_b, certificate.grid_b),
                 "the steps miss A or B")
        sections = [to_a, to_b, a_to_b]
        _require(start.classical == end.classical, "tb or rot tells the knots apart, and Theorem 4.2 is not needed")
        return (_plan(origins, start, end, sections), *_legendrian_origins((first, second), (start, end)), *sections,
                _why_different(grid_a, grid_b, certificate))
    return (Section('The two grids', origins, pictures=(('The first grid', start), ('The second grid', end))),
            *_legendrian_origins((first, second), (start, end)), *sections)


# ---- comparisons of Legendrian links ----

def _column_components(grid: GridDiagram) -> Names:
    """The number of the component of each column of a grid, from the left."""
    numbers = {column: k for k, component in enumerate(grid.components) for column, _ in component}
    return tuple(numbers[column] for column in range(grid.size))


def _link_picture(grid: GridDiagram, first_name: int) -> GridPicture:
    """The picture of a grid of a link, where each component has its number as its name."""
    X, O = grid.to_xo()
    return _drawn(XO(tuple(X), tuple(O)), first_name, _column_components(grid))


def _order_of_names(end: GridPicture, second: GridDiagram) -> Order:
    """For the last picture, the number in the second link of each component of the first one, by the names."""
    pairs = set(zip(end.components, _column_components(second), strict=True))
    order = dict(pairs)
    _require(len(pairs) == len(order) == len(second.components) == len(set(order.values())),
             f"the names {end.components} do not fit the components of the second link")
    return tuple(order[k] for k in range(len(order)))


class _LinkSteps(NamedTuple):
    """The checked steps from the grid of one link to that of another one. order[i] is the component of the second link
    that component i of the first one goes to."""
    section: Section
    start: GridPicture
    end: GridPicture
    order: Order


def _link_steps(first: Diagram, second: Diagram, comparison: LinkComparison) -> _LinkSteps:
    """The steps behind a 'same' of compare_legendrian_links. Raises what describe_steps raises."""
    if isinstance(first, Braid) or isinstance(second, Braid):
        raise TypeError("The comparison is one of Legendrian links, which are given by grids or plats, not by braids")
    if comparison.verdict != 'same':
        raise _no_moves(comparison.verdict, comparison.reason.value)
    chain = comparison.chain
    _check_belongs(chain is not None and check_link_chain(first, second, chain))
    assert chain is not None
    grids = _oriented_grid(first), _oriented_grid(second)
    start, goal = _link_picture(grids[0], 0), _link_picture(grids[1], 0)
    section, end, _ = _grid_section('From the first grid to the second', (), start, chain.links, goal.grid,
                                    'the second grid', 'I', start.size)
    _check_link_section(section, start, end, grids[0])
    _require(end.grid == goal.grid, "the steps do not end at the second grid")
    order = _order_of_names(end, grids[1])
    # The components of the second link by the names of the first one
    renamed = replace(goal, components=tuple(order.index(k) for k in goal.components))
    _require(renamed.component_numbers == start.component_numbers,
             f"tb, rot or a linking number does not agree in the order {order}")
    return _LinkSteps(section, start, end, order)


def component_order(first: GridDiagram | PlatDiagram, second: GridDiagram | PlatDiagram, comparison: LinkComparison
                    ) -> Order:
    """Which component goes to which one in the moves behind a 'same' of compare_legendrian_links: component i of the
    first link goes to component order[i] of the second one. The numbers are those of the given diagrams, pd.knots for a
    plat and grid.components for a grid. Other moves between the two links can have another order.

    The columns of the grids are followed through the steps, which are checked as describe_steps does. The order is one
    of those in which tb, the rotation numbers and the linking numbers agree, and otherwise RuntimeError is raised.

    Raises TypeError for braids, and ValueError if the answer has no moves or does not belong to the two diagrams.

    >>> from legendrian_links.link_equivalence import compare_legendrian_links
    >>> first = PlatDiagram(6, [2, 4, 4], lazy_disks=True)
    >>> second = PlatDiagram(6, [0, 0, 4], lazy_disks=True)
    >>> component_order(first, second, compare_legendrian_links(first, second, max_grids=20_000))
    (1, 2, 0)
    >>> [knot['tb'] for knot in first.knots], [knot['tb'] for knot in second.knots]
    ([-1, -2, -3], [-3, -1, -2])
    """
    return _link_steps(first, second, comparison).order


def _link_sections(first: Diagram, second: Diagram, comparison: LinkComparison) -> tuple[Section, ...]:
    """The sections for two Legendrian links. How a plat becomes a grid is told in words."""
    section, start, end, order = _link_steps(first, second, comparison)
    assert not isinstance(first, Braid) and not isinstance(second, Braid)    # _link_steps accepts none
    text = (*_origins(first, second), _letters_text(list(enumerate(order)), 'link'))
    if not section.steps:
        text += ("The two grids are the same, so there is no move to show.",)
    pictures = ('The first grid', start), ('The second grid', end)
    return (Section('The two grids', text, pictures=pictures), *([section] if section.steps else []))


def _plan(origins: tuple[str, ...], first: GridPicture, second: GridPicture, sections: Sequence[Section]) -> Section:
    """The first section of an answer by Theorem 4.2: the question, and the way from the two grids to A and B, which the
    three sections with moves go. The grids A and B are drawn as these sections end at them."""
    tb, rot = map(_signed, first.classical)
    question = (
        f"Are these two Legendrian knots the same? Both have tb = {tb} and rot = {rot}, so these numbers do not tell "
        f"them apart. Moves alone can't show that two knots are different, so the page uses a theorem about two "
        f"further grids, A and B. The goal of the moves is to reach A and B.")
    ends = [section.steps[-1].after if section.steps else section.pictures[0][1] for section in sections[:2]]
    grid_a, grid_b = (end for end in ends if isinstance(end, GridPicture))
    return Section('The question and the plan', (question, *origins, *PLAN), pictures=(
        ('The first grid', first), ('Goal: the grid A', _plain(grid_a)), ('The second grid', second),
        ('Goal: the grid B', _plain(grid_b))), routes=(
        (TO_A, 'keep the first knot'), (TO_B, 'keep the second knot'), (A_TO_B, 'keep L−, not the knot')))


def _why_different(grid_a: GridPicture, grid_b: GridPicture, certificate: SeparatedGrids) -> Section:
    """The last section of an answer by Theorem 4.2: why A and B show that the knots are different. _check_classes has
    checked what it says about the exchange class of A."""
    if exchange_moves(*certificate.grid_a):
        reached = (f"Exchange moves reach from A {_counted(certificate.exchange_class_size, 'grid')}, up to shifts and "
                   f"with A itself. The program lists them all, and B is not among them.")
    else:
        reached = ("A has no exchange move at all. Two neighbouring columns can change places only if their four ends "
                   "are in four different rows, and the ends of one don't separate those of the other, going around "
                   "the grid. That fails for every two neighbouring columns of A, and in the same way for every two "
                   "neighbouring rows. The last and the first one count as neighbours. So exchange moves lead from A "
                   "only to A itself, up to shifts, and B is another grid.")
    return Section('Why the knots are different', (
        "A is a grid of the first knot, B is a grid of the second knot, and both have the same L−. The steps before "
        "this page show it.",
        f"Suppose that the two knots were the same. Then exchange moves would lead from A to B ({DYNNIKOV_SHASTIN}, "
        f"Theorem 4.2).",
        reached,
        "So the two knots are different.",
        "The theorem needs a knot whose orientation-preserving symmetry group is trivial. The user stated that it is, "
        "and the program did not check it. The answer rests on this statement."),
        pictures=(('The grid A, of the first knot', grid_a), ('The grid B, of the second knot', grid_b)))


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


# ---- comparisons of transverse knots and links ----

def _kind(diagram: Diagram) -> str:
    return 'braid' if isinstance(diagram, Braid) else 'plat' if isinstance(diagram, PlatDiagram) else 'grid'


def _on_strands(braid: Braid) -> str:
    """The word of a braid with its number of strands."""
    return f"{word_name(braid.word)} on {_counted(braid.n_strands, 'strand')}"


def _shortening_text(what: str, result: str, noun: str, verb: str = 'compared') -> str:
    return (f" The program shortened {what} before it {verb}. {result}. Shortening keeps the transverse {noun}: it "
            f"uses only relations of the braid group, conjugations and undone positive stabilizations ({NG_THURSTON}, "
            f"Proposition 4).")


def _braid_origin(diagram: Diagram, given: Braid, shortened: Braid, which: str, noun: str, verb: str = 'compared'
                  ) -> tuple[str, ...]:
    """What the program did with a diagram before the steps start, with the word of its braid and the shortened one.
    which is 'first ' or 'second ' if there are two diagrams, and otherwise empty."""
    if isinstance(diagram, Braid) and given == shortened:
        return ()
    text = f"The {which}braid was given as {_on_strands(given)}."
    if not isinstance(diagram, Braid):
        smaller = " The program turned it into a grid of the same Legendrian " + noun + " and made this smaller."
        text = (f"The {which}diagram was given as a {_kind(diagram)}.{smaller if _kind(diagram) == 'plat' else ''} It "
                f"stands for its transverse pushoff, which is the closure of the braid {_on_strands(given)} "
                f"({NG_THURSTON}, Section 2.4).")
    if given != shortened:
        text += _shortening_text('this braid', f"The shortened braid, shown here, is {_on_strands(shortened)}", noun,
                                 verb)
    return (text,)


def _braid_origins(diagrams: tuple[Diagram, Diagram], given: tuple[Braid, Braid], shortened: tuple[Braid, Braid],
                   noun: str) -> tuple[str, ...]:
    """_braid_origin for both diagrams. If the same was done with both, it is said once."""
    kind = _kind(diagrams[0])
    changed = [k for k in (0, 1) if given[k] != shortened[k]]
    if kind != _kind(diagrams[1]) or (kind == 'braid' and len(changed) < 2):
        return (*_braid_origin(diagrams[0], given[0], shortened[0], 'first ', noun),
                *_braid_origin(diagrams[1], given[1], shortened[1], 'second ', noun))
    text = f"The two braids were given as {_on_strands(given[0])} and as {_on_strands(given[1])}."
    if kind != 'braid':
        smaller = " The program turned each into a grid of the same Legendrian " + noun + " and made this smaller."
        text = (f"Both diagrams were given as {kind}s.{smaller if kind == 'plat' else ''} Each stands for its "
                f"transverse pushoff, which is the closure of a braid ({NG_THURSTON}, Section 2.4). The braid of the "
                f"first one is {_on_strands(given[0])}, and that of the second one is {_on_strands(given[1])}.")
    if len(changed) == 2:
        both = f"{_on_strands(shortened[0])} and {_on_strands(shortened[1])}"
        text += _shortening_text('both braids', f"The shortened braids, shown here, are {both}", noun)
    elif changed:
        k, = changed
        text += _shortening_text(f"the {('first', 'second')[k]} braid",
                                 f"The shortened braid, shown here, is {_on_strands(shortened[k])}", noun)
    return (text,)


def _component_text(start: BraidPicture, end: BraidPicture) -> str:
    """Which component of the first braid is which one of the second, by their numbers."""
    numbers = [picture._numbers() for picture in (start, end)]
    return _letters_text([(numbers[0][name], numbers[1][name]) for name in sorted(numbers[0])], 'braid')


def _letters_text(numbers: Sequence[tuple[int, int]], noun: str) -> str:
    """What the letters stand for. numbers has the numbers of the components A, B, ... in the first diagram and in the
    second one, and noun says what a diagram is called."""
    pairs = [f"{component_name(name)} is number {one} of the first {noun} and number {other} of the second"
             for name, (one, other) in enumerate(numbers)]
    return (f"The link has {len(pairs)} components. Each keeps its letter and its colour through all steps, also where "
            f"its number changes. In the numbering of the program, which starts at 0, {', '.join(pairs)}.")


def _check_flype(braids: tuple[Braid, Braid], comparison: TransverseComparison) -> None:
    """Raise ValueError unless compare_closed_3_braids gives this negative flype again. A knot whose shortened braid has
    fewer than 3 strands never has this reason (see KNOT_TYPES there), so the two braids are on 3 strands."""
    given = comparison.three_braids
    _check_belongs(given is not None and given.flype is not None and (given.first, given.second) == braids)
    # It has the steps that it needs, as the comparison came to an end with fewer
    again = compare_closed_3_braids(*braids, max_steps=10**12)
    _check_belongs(given is not None and (again.reason, again.flype) == (given.reason, given.flype))


def _transverse_sections(first: Diagram, second: Diagram, comparison: TransverseComparison | TransverseLinkComparison
                         ) -> tuple[Section, ...]:
    if comparison.reason not in (TransverseReason.CONJUGATE_BRAIDS, TransverseReason.BRAID_MOVES,
                                 TransverseReason.NEGATIVE_FLYPE, TransverseLinkReason.CONJUGATE_BRAIDS,
                                 TransverseLinkReason.BRAID_MOVES):
        raise _no_moves(comparison.verdict, comparison.reason.value)
    is_link = isinstance(comparison, TransverseLinkComparison)
    pushoff, noun = (transverse_link_pushoff, 'link') if is_link else (transverse_pushoff, 'knot')
    given = tuple(diagram if isinstance(diagram, Braid) else pushoff(diagram) for diagram in (first, second))
    if not is_link:
        for braid in given:
            _check_knot(braid)
    braids = given[0].shortened(), given[1].shortened()
    start = BraidPicture(braids[0].n_strands, braids[0].word, braids[0].strand_components)
    conjugacy = comparison.conjugacy
    if comparison.reason is TransverseReason.NEGATIVE_FLYPE:
        assert isinstance(comparison, TransverseComparison)
        _check_flype(braids, comparison)
        assert comparison.three_braids is not None and comparison.three_braids.flype is not None
        flype = comparison.three_braids.flype
        for braid, by, form in zip(braids, (flype.first_by, flype.second_by), (flype.form, flype.form.exchanged()),
                                   strict=True):
            _check_belongs(same_braid(_conjugated_by(braid, by), Braid(3, form.word())))
        sections, end = _flype_sections(start, flype.form, flype.first_by.word, flype.second_by.word, braids[1])
    else:
        if comparison.reason.name == 'CONJUGATE_BRAIDS':
            _check_belongs(conjugacy is not None and conjugacy.by is not None
                           and (conjugacy.first, conjugacy.second) == braids)
            assert conjugacy is not None and conjugacy.by is not None
            moves: Sequence[BraidMove] = (BraidMove('conjugation', braids[1], conjugacy.by),)
            if not conjugacy.by.word:
                moves = ()    # the two are the same braid
        else:
            _check_belongs(comparison.moves is not None)
            moves = comparison.moves or ()
        _check_belongs(check_braid_moves(*braids, moves))
        if isinstance(comparison, TransverseLinkComparison):
            order = _order_along(braids[0], moves)
            _check_belongs((comparison.braids, comparison.order) == (braids, order))
        if moves:
            sections, end = _chain_sections(start, moves, braids[1], noun)
        else:
            sections, end = [], replace(start, word=braids[1].word)
    for way in ([section.steps for section in sections], [section.main or section.steps for section in sections]):
        if sections:
            _check_steps([step for steps in way for step in steps], start, end)
    _require(end.braid == braids[1], "the steps do not end at the second braid")
    text = _braid_origins((first, second), (given[0], given[1]), braids, noun)
    if start.braid.n_components > 1:
        assert isinstance(comparison, TransverseLinkComparison) and comparison.order is not None
        _require(end._numbers() == dict(enumerate(comparison.order)), "the components do not go where the answer says")
        text += (_component_text(start, end),)
    if not sections:
        text += (("The two braids are the same" if start.word == end.word else
                  "The two words are words for the same braid") + ", so there is no move between them to show.",)
    before = () if is_link else _transverse_origins((first, second), (given[0], given[1]), braids)
    return (Section('The two braids', text, pictures=(('The first braid', start), ('The second braid', end))),
            *before, *sections)


def _yes_text(knot: Diagram, given: Braid, result: StabilizationDecision, smaller: Braid) -> tuple[str, ...]:
    """What the page of a transverse stabilization says before its pictures."""
    n = smaller.n_strands
    letter = word_name((-n,))
    chain, keep = "The shortened braid is", ''
    if result.moves:
        chain = "The steps on braids before the last one lead from the shortened braid to"
        keep = (f" They are conjugations and positive stabilizations, done or undone, which keep the transverse knot "
                f"({NG_THURSTON}, Proposition 4).")
    text = (*_braid_origin(knot, given, result.braid, '', 'knot', 'searched'),
            f"{chain} a braid B {letter} on {n + 1} strands, where B is the smaller braid, on "
            f"{_counted(n, 'strand')}.{keep} B {letter} is a negative stabilization of B. So its closure is the "
            f"transverse stabilization of the closure of B ({NG_THURSTON}, Proposition 3; {NG}, proof of Proposition "
            f"4.1).",
            "The closure of B is one transverse knot with this stabilization. The answer does not say that it is the "
            "only one.")
    if isinstance(knot, Braid):
        return text
    return (*text, f"The answer is about the transverse pushoff. A positive Legendrian stabilization becomes the "
            f"transverse stabilization, and a negative one does not change the pushoff ({NG_THURSTON}, Proposition 3 "
            f"and p. 6). So the answer does not say that the Legendrian knot itself is a stabilization. The "
            f"orientation counts: with the other one the answer can change.")


def describe_stabilization(knot: Diagram, result: StabilizationDecision) -> tuple[Section, ...]:
    """The moves behind a 'yes' of decide_stabilization, as sections of steps.

    :param knot: the braid, grid or plat that was given to decide_stabilization, and result what it returned

    - 'The braid' has no steps, but the pictures of the shortened braid and of the smaller braid B, and what the answer
      rests on.
    - For a grid or a plat the sections about what comes before the first move are next, as in describe_steps.
    - There is one section for each move of the chain from the shortened braid to B sigma_n^(-1). A chain without moves
      has none.
    - 'The stabilization' has one step, which removes the last strand with its crossing sigma_n^(-1). It is not a
      transverse isotopy, and its warning says so. No other step has a warning.

    The shortened braid of the knot must be the one in the result, and check_braid_moves checks the chain again. Then
    each step is checked, as in describe_steps.

    Raises TypeError for objects of another type, and ValueError for 'no' and 'undecided', which have no moves, for a
    link, with 1-handles, and if the result does not belong to the knot.

    >>> from legendrian_links.transverse import decide_stabilization
    >>> knot = Braid(4, (1, 1, -2, -3, 1))
    >>> sections = describe_stabilization(knot, decide_stabilization(knot))
    >>> [(section.name, len(section.steps)) for section in sections]
    [('The braid', 0), ('Conjugation', 1), ('The stabilization', 1)]
    >>> sections[-1].steps[0].title
    'Remove the last strand with σ₃⁻¹'
    """
    if not isinstance(result, StabilizationDecision):
        raise TypeError(f"Expected the answer of decide_stabilization, not {type(result).__name__}")
    if result.verdict != 'yes':
        raise _no_moves(result.verdict, result.reason.value)
    given = knot if isinstance(knot, Braid) else transverse_pushoff(knot)
    _check_knot(given)
    braid, smaller, moves = given.shortened(), result.smaller, result.moves
    if (smaller is None or moves is None or result.braid != braid
            or not check_braid_moves(braid, _negative_stabilization(smaller), moves)):
        raise ValueError("The result does not belong to the knot: its certificate is not right for it")
    start = BraidPicture(braid.n_strands, braid.word, braid.strand_components)
    sections, here = _chain_sections(start, moves, _negative_stabilization(smaller), 'knot')
    last, end = _stabilization_section(here)
    sections.append(last)
    for way in ([section.steps for section in sections], [section.main or section.steps for section in sections]):
        _check_steps([step for steps in way for step in steps], start, end)
    _require(end.braid == smaller, "the steps do not end at the smaller braid")
    before, _ = _transverse_origin('', knot, given, braid, 'The steps start', 0)
    return (Section('The braid', _yes_text(knot, given, result, smaller),
                    pictures=(('The shortened braid', start), ('The smaller braid', end))), *before, *sections)


# ---- all steps of an answer ----

def describe_steps(first: Diagram, second: Diagram, comparison: AnyComparison) -> tuple[Section, ...]:
    """The moves behind an answer, as sections of steps. The first section has no steps. It has the pictures of the two
    diagrams and what the reader has to know about them. For steps on grids, goal is the grid that a section leads to.
    For knots that are not given as braids, the sections about what comes before the first move are next.

    :param first: the first of the two diagrams that were compared, and second the second one
    :param comparison: what compare_legendrian_knots, compare_legendrian_links, compare_transverse_knots or
        compare_transverse_links returned for first and second

    These answers have moves:

    - 'same' for Legendrian knots: one section for the chain of links of type I.
    - 'same' for Legendrian links: the same. Each component has a letter, A for component 0 of the first link, and the
      first section says which component of the second link it is (component_order).
    - 'different' for Legendrian knots by Theorem 4.2: three sections, from the first grid to A, from the second grid to
      B, and from A to B by links of type II. The first section also has the grids A and B and says what they are for,
      and a last section without steps says why the knots are then different.
    - 'same' for transverse knots and links: one section for each step of the chain, or one for the conjugation.
    - 'different' for transverse knots by a negative flype: the conjugation to one side of the flype, the flype, and the
      conjugation from its other side. A conjugation that changes nothing is left out.

    A plat is first turned into a grid, and for transverse knots and links a grid or a plat into a braid. For knots this
    is shown, for the first diagram and then for the second one:

    - a plat as a grid: the plat, the front of its grid and the grid, with the same numbers at the crossings.
    - for transverse knots, the steps from the grid of a plat to a smaller one, if it is made smaller.
    - for transverse knots, the braid of the grid: the grid with split rows, and the braid with a block for each column
      that gives letters.

    For links the first section tells it in words. The steps for braids start at the shortened braids (Braid.shortened),
    and the shortening is told in words too. If the two grids or braids are the same already, there are no sections for
    the moves between them.

    The certificate is checked first, by check_certificate, check_link_chain or check_braid_moves. For Theorem 4.2 the
    exchange class of A is listed again, and for a flype compare_closed_3_braids is asked again. Then each step is
    checked, and that it starts where the one before it ends. A wrong step, or a wrong number, letter or grid in what
    comes before the first move, raises RuntimeError.

    Raises TypeError for objects of another type, and ValueError if the answer has no moves, such as 'undecided' and
    'different' by a number, or if the comparison does not belong to the two diagrams.

    >>> knot = GridDiagram.from_xo([8, 4, 3, 2, 5, 7, 6, 1], [2, 1, 7, 6, 8, 4, 3, 5])    # 9_42
    >>> reverse = GridDiagram.from_xo([2, 1, 7, 6, 8, 4, 3, 5], [8, 4, 3, 2, 5, 7, 6, 1])
    >>> from legendrian_links.grid_equivalence import compare_legendrian_knots
    >>> sections = describe_steps(knot, reverse, compare_legendrian_knots(knot, reverse))
    >>> [(section.name, len(section.steps)) for section in sections]
    [('The two grids', 0), ('From the first grid to the second', 33)]
    >>> sections[1].steps[0].title
    'Stabilize at the X in column 1'
    >>> from legendrian_links.transverse import compare_transverse_knots
    >>> first, second = Braid(3, (1, 1, 2, 2, 1, 2)), Braid(3, (2, 1, 1, 2, 2, 1))
    >>> _, section = describe_steps(first, second, compare_transverse_knots(first, second))
    >>> [step.title for step in section.steps]
    ['Slide 1 crossing around']
    """
    if isinstance(comparison, Comparison):
        return _legendrian_sections(first, second, comparison)
    if isinstance(comparison, LinkComparison):
        return _link_sections(first, second, comparison)
    if isinstance(comparison, TransverseComparison | TransverseLinkComparison):
        return _transverse_sections(first, second, comparison)
    raise TypeError(f"Expected the answer of compare_legendrian_knots, compare_legendrian_links, "
                    f"compare_transverse_knots or compare_transverse_links, not {type(comparison).__name__}")


# ---- the page ----

TEMPLATE = DATA_FOLDER / 'move_steps.html'


def _grid_data(grid: GridPicture, link_type: LinkType | None) -> dict[str, Any]:
    """A grid for the page. plus and minus are (tb, rot) of L+ and for L-. The second one is only shown where the steps
    are of type II. For a link both are None, and tb, rot and the linking numbers come by the letters of the components.
    """
    data = {'kind': 'grid', 'X': grid.X, 'O': grid.O, 'columns': grid.columns, 'rows': grid.rows,
            'marked': {'column': grid.marked_columns, 'row': grid.marked_rows}, 'crossings': grid.crossings}
    if not grid.components:
        return {**data, 'plus': grid.classical, 'minus': grid.classical_minus if link_type == 'II' else None}
    numbers, linking = grid.component_numbers
    return {**data, 'plus': None, 'minus': None, 'components': grid.components,
            'names': [component_name(name) for name in grid.components],
            'componentPlus': [(component_name(name), *pair) for name, pair in numbers.items()],
            'linking': [(component_name(a), component_name(b), number) for (a, b), number in linking.items()]}


def _braid_data(braid: BraidPicture) -> dict[str, Any]:
    """A braid for the page, with its word in powers and the letter of the component of each strand."""
    return {'kind': 'braid', 'strands': braid.n_strands, 'word': braid.word, 'name': word_name(braid.word),
            'components': braid.components, 'names': [component_name(name) for name in braid.components],
            'crossings': braid.crossings, 'marks': [mark._asdict() for mark in braid.marks],
            'sl': braid.braid.self_linking,
            'componentSl': {component_name(name): sl for name, sl in braid.self_linking_numbers.items()}}


def _plat_data(plat: PlatPicture) -> dict[str, Any]:
    """A plat for the page. places has the entries of front_crossings."""
    return {'kind': 'plat', 'strands': plat.n_strands, 'places': plat.front_crossings, 'crossings': plat.crossings}


def _shown_grid_data(shown: ShownGrid) -> dict[str, Any]:
    """A grid that is always drawn in one view. splitRows is None if no row can be split."""
    return {**_grid_data(shown.grid, None), 'crossings': shown.crossings, 'view': shown.view, 'numbers': shown.numbers,
            'splitRows': shown.split_rows if shown.split else None}


def _picture_data(picture: Shown, link_type: LinkType | None) -> dict[str, Any]:
    if isinstance(picture, GridPicture):
        return _grid_data(picture, link_type)
    if isinstance(picture, ShownGrid):
        return _shown_grid_data(picture)
    return _plat_data(picture) if isinstance(picture, PlatPicture) else _braid_data(picture)


def _section_data(section: Section) -> dict[str, Any]:
    def steps(some: tuple[Step, ...]) -> list[dict[str, Any]]:
        return [{'title': step.title, 'text': step.text, 'warning': step.warning,
                 'before': _picture_data(step.before, section.link_type),
                 'after': _picture_data(step.after, section.link_type)} for step in some]

    goal = section.goal and {'label': section.goal[0], 'picture': _picture_data(section.goal[1], section.link_type)}
    return {'name': section.name, 'text': section.text, 'steps': steps(section.steps), 'main': steps(section.main),
            'goal': goal, 'routes': section.routes,
            'pictures': [{'label': label, 'picture': _picture_data(picture, section.link_type)}
                         for label, picture in section.pictures]}


def _headline(comparison: AnyComparison) -> tuple[str, str]:
    """The title of the page, if none is given, and a sentence with the answer."""
    checked = "The program checked every step before it wrote this page."
    if isinstance(comparison, Comparison):
        if comparison.answer == 'same':
            return 'Two grids of the same Legendrian knot', (
                f"The answer is 'same': the two grids give the same Legendrian knot. {checked}")
        return 'Two grids of different Legendrian knots', (
            f"The answer is 'different': the two grids give different Legendrian knots, if the orientation-preserving "
            f"symmetry group of the knot is trivial, as the user stated. {checked}")
    if isinstance(comparison, LinkComparison):
        return 'Two grids of the same Legendrian link', (
            f"The answer is 'same': the two grids give the same oriented Legendrian link. {checked}")
    noun = 'link' if isinstance(comparison, TransverseLinkComparison) else 'knot'
    if comparison.verdict == 'same':
        return f'Two braids of the same transverse {noun}', (
            f"The answer is 'same': the closures of the two braids are the same transverse {noun}. {checked}")
    return f'Two braids of different transverse {noun}s', (
        f"The answer is 'different': the closures of the two braids are different transverse {noun}s of the same "
        f"{noun} type. {checked}")


def _page(title: str, answer: str, sections: Sequence[Section]) -> str:
    """The page with the title, the answer and the sections."""
    return filled_template(TEMPLATE, title, {'title': title, 'answer': answer,
                                             'sections': [_section_data(section) for section in sections]})


def steps_page(first: Diagram, second: Diagram, comparison: AnyComparison, *, title: str | None = None) -> str:
    """The page that save_steps writes, as a string of HTML. The parameters are those of save_steps, and it raises what
    describe_steps raises.

    >>> from legendrian_links.transverse import compare_transverse_knots
    >>> first, second = Braid(3, (1, 1, 2, 2, 1, 2)), Braid(3, (2, 1, 1, 2, 2, 1))
    >>> steps_page(first, second, compare_transverse_knots(first, second))[:15]
    '<!DOCTYPE html>'
    """
    check_title(title)
    sections = describe_steps(first, second, comparison)
    own_title, answer = _headline(comparison)
    return _page(own_title if title is None else title, answer, sections)


def save_steps(path: str | os.PathLike[str], first: Diagram, second: Diagram, comparison: AnyComparison, *,
               title: str | None = None, overwrite: bool = False) -> Path:
    """Write the moves behind an answer as one HTML file, which a browser shows step by step. Returns the path.

    The page has the steps of describe_steps, with a picture before and after each one. For knots it also shows how a
    plat becomes a grid and, for transverse knots, how a grid becomes a braid. The certificate of the answer
    and every step are checked before the file is written. For 'same' the moves are the proof, together with the
    theorems that the page names. A 'different' also rests on the theorem that the page names, and with Theorem 4.2 on
    the caller's statement trivial_symmetry=True, which nothing here checks. The file needs no network.

    :param first: the first of the two diagrams that were compared, and second the second one
    :param comparison: what compare_legendrian_knots, compare_legendrian_links, compare_transverse_knots or
        compare_transverse_links returned for first and second
    :param title: the title of the page. Without it the page gets one that fits the answer
    :param overwrite: whether a file that is there already may be replaced

    Raises what describe_steps raises: TypeError for objects of another type, and ValueError if the answer has no moves
    or does not belong to the two diagrams. Raises FileExistsError if the file is there and overwrite is False. In all
    these cases nothing is written.

    >>> import tempfile
    >>> from legendrian_links.transverse import compare_transverse_knots
    >>> first, second = Braid(3, (1, 1, 2, 2, 1, 2)), Braid(3, (2, 1, 1, 2, 2, 1))
    >>> with tempfile.TemporaryDirectory() as folder:
    ...     path = save_steps(Path(folder) / 'steps.html', first, second, compare_transverse_knots(first, second))
    ...     path.name, path.read_text(encoding='utf-8')[:15]
    ('steps.html', '<!DOCTYPE html>')
    """
    return write_page(path, steps_page(first, second, comparison, title=title), overwrite)


def stabilization_page(knot: Diagram, result: StabilizationDecision, *, title: str | None = None) -> str:
    """The page that save_stabilization writes, as a string of HTML. The parameters are those of save_stabilization, and
    it raises what describe_stabilization raises.

    >>> from legendrian_links.transverse import decide_stabilization
    >>> knot = Braid(4, (1, 1, -2, -3, 1))
    >>> stabilization_page(knot, decide_stabilization(knot))[:15]
    '<!DOCTYPE html>'
    """
    check_title(title)
    sections = describe_stabilization(knot, result)
    answer = ("The answer is 'yes': the transverse knot is a transverse stabilization. The program checked every step "
              "before it wrote this page.")
    return _page('A transverse stabilization' if title is None else title, answer, sections)


def save_stabilization(path: str | os.PathLike[str], knot: Diagram, result: StabilizationDecision, *,
                       title: str | None = None, overwrite: bool = False) -> Path:
    """Write the moves behind a 'yes' of decide_stabilization as one HTML file, which a browser shows step by step.
    Returns the path.

    The page has the steps of describe_stabilization, with a picture before and after each one. The certificate of the
    answer and every step are checked before the file is written. The file needs no network.

    :param knot: the braid, grid or plat that was given to decide_stabilization, and result what it returned
    :param title: the title of the page. Without it the page gets one that fits the answer
    :param overwrite: whether a file that is there already may be replaced

    Raises what describe_stabilization raises: TypeError for objects of another type, and ValueError for 'no' and
    'undecided', which have no moves, and if the result does not belong to the knot. Raises FileExistsError if the file
    is there and overwrite is False. In all these cases nothing is written.

    >>> import tempfile
    >>> from legendrian_links.transverse import decide_stabilization
    >>> knot = Braid(4, (1, 1, -2, -3, 1))
    >>> with tempfile.TemporaryDirectory() as folder:
    ...     path = save_stabilization(Path(folder) / 'steps.html', knot, decide_stabilization(knot))
    ...     path.name, path.read_text(encoding='utf-8')[:15]
    ('steps.html', '<!DOCTYPE html>')
    """
    return write_page(path, stabilization_page(knot, result, title=title), overwrite)
