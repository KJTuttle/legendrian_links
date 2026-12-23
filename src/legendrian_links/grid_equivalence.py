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
4.3) of type I keeps L+ and one of type II keeps L-. The two theorems used, for grids R1 and R2 of knots, are:

- Theorem 4.1 (Ozsvath, Szabo and Thurston, arXiv:math/0611841): L+(R1) = L+(R2) if and only if exchange moves and
  stabilizations and destabilizations of type I lead from R1 to R2. The same holds for L- with type II.
- Theorem 4.2: if the orientation-preserving symmetry group of the knot is trivial, then L+(R1) = L+(R2) and
  L-(R1) = L-(R2) together hold if and only if exchange moves alone lead from R1 to R2.

The moves themselves are in grid_moves.py. compare_legendrian_knots applies the theorems to two knots given by grids or
by plats, and check_certificate replays the moves behind its answer. A plat is first turned into a grid with the same
oriented front (PlatDiagram.to_grid) and made smaller (reduce_grid). aug_invariants.distinguishing_value compares two
knots by their augmentations instead.
"""
from __future__ import annotations

from collections.abc import Collection, Sequence
from dataclasses import dataclass
from enum import Enum
from itertools import pairwise
from typing import Literal, NamedTuple

from .grid_diagrams import GridDiagram
from .grid_moves import (
    CORNERS,
    MAX_SIZE,
    XO,
    Corner,
    Destabilization,
    LinkType,
    TooManyGrids,
    _check_grid,
    _code,
    _destabilizations,
    _exchange_codes,
    _is_grid,
    _neighbours,
    _path_back,
    _walk_class,
    _xo_from_code,
    exchange_class as exchange_class,  # not used here, but part of this module's interface
    exchange_moves,
    normal_form,
    stabilize,
)
from .plat_diagram import PlatDiagram


def _reverse_columns(grid: XO) -> XO:
    """The grid with its columns in reverse order. Its L+ is the mirror image of L- of the grid."""
    return XO(grid.X[::-1], grid.O[::-1])


def _classical(X: Sequence[int], O: Sequence[int]) -> tuple[int, int]:
    """(tb, rot) of L+ of a grid of a knot. For L- give the grid with its columns in reverse order."""
    diagram = GridDiagram.from_xo(list(X), list(O))
    return diagram.tb()[0], diagram.rot()[0]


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


# ---- making a grid smaller ----

class Reduction(NamedTuple):
    """The outcome of reduce_grid."""
    grid: XO
    links: tuple[Link, ...]    # of type I, from the given grid to this one
    limit_reached: bool        # whether the search ended at max_grids and not with a complete exchange class


def reduce_grid(grid: XO, max_grids: int = 100_000) -> Reduction:
    """A grid with the same L+, made smaller by exchange moves and undone stabilizations of type I at an X.

    The exchange class is searched breadth first for a grid that is such a stabilization (destabilizations). The search
    goes on from the smaller grid, and ends when a complete exchange class has none, or has more than max_grids grids.
    The result can depend on the order of the search, and a smaller grid with the same L+ can exist.

    >>> grid = XO((6, 3, 5, 7, 2, 1, 4), (5, 7, 1, 4, 6, 3, 2))    # a figure eight knot
    >>> smaller = reduce_grid(grid)
    >>> len(smaller.grid.X), len(smaller.links), smaller.limit_reached
    (6, 1, False)
    """
    _check_grid(*grid)
    if max_grids < 1:
        raise ValueError(f"max_grids must be at least 1, not {max_grids}")
    links: list[Link] = []
    while True:
        parents: dict[bytes, bytes | None] = {}
        try:
            found = next(((code, smaller) for code in _walk_class(_code(*grid), max_grids, parents)
                          for smaller in _destabilizations(code, 'I')), None)
        except TooManyGrids:
            return Reduction(grid, tuple(links), True)
        if found is None:
            return Reduction(grid, tuple(links), False)
        code, (smaller_grid, column, corner) = found
        path = tuple(map(_xo_from_code, reversed(_path_back(parents, code))))
        links.append(Link('I', grid, smaller_grid, (), (Stabilization(column, corner),), path))
        grid = smaller_grid


# ---- comparing two knots ----

class Reason(Enum):
    """Why compare_legendrian_knots gives its answer."""
    CLASSICAL_INVARIANTS = 'tb or rot differ'
    CHAIN_OF_LINKS = 'a chain of type I links joins the grids'
    THEOREM_4_2 = 'Theorem 4.2 of Dynnikov-Shastin tells them apart, given that the symmetry group is trivial'
    SYMMETRY_NOT_STATED = ('Theorem 4.2 of Dynnikov-Shastin would tell them apart if the symmetry group is trivial, '
                           'which was not said')
    NO_LINK = 'the searches found no links that decide it'
    LIMIT_REACHED = 'a search reached the limit max_grids'


@dataclass(frozen=True)
class ClassicalInvariants:
    """(tb, rot) of the two knots, which differ."""
    first: tuple[int, int]
    second: tuple[int, int]


@dataclass(frozen=True)
class Chain:
    """Links of type I that lead from the first grid to the second."""
    links: tuple[Link, ...]


@dataclass(frozen=True)
class SeparatedGrids:
    """Two grids A and B with the same L- that are not related by exchange moves, where L+ of A is the first knot and
    L+ of B the second. With a trivial symmetry group the two knots are then different (DS, Theorem 4.2)."""
    grid_a: XO
    grid_b: XO
    first_to_a: tuple[Link, ...]     # of type I, from the first grid to A
    second_to_b: tuple[Link, ...]    # of type I, from the second grid to B
    a_to_b: tuple[Link, ...]         # of type II
    exchange_class_size: int         # of the complete exchange class of A, which does not contain B


@dataclass(frozen=True)
class Comparison:
    """The answer of compare_legendrian_knots, its reason, and what proves it (None for 'undecided')."""
    answer: Literal['same', 'different', 'undecided']
    reason: Reason
    certificate: ClassicalInvariants | Chain | SeparatedGrids | None = None


class _Links:
    """The links between some grids, given by their positions in a list. Each search is done once."""

    def __init__(self, grids: Sequence[XO], max_grids: int) -> None:
        self.grids = grids
        self.max_grids = max_grids
        self.limit_reached = False
        self._searches: dict[tuple[int, int, LinkType, int], LinkSearch] = {}

    def _link(self, i: int, j: int, link_type: LinkType, stabilizations: int) -> Link | None:
        """A link from grid i to grid j with this number of stabilizations on the larger one, or None."""
        first, second = sorted((i, j))
        key = first, second, link_type, stabilizations
        if key not in self._searches:
            search = find_link(self.grids[first], self.grids[second], link_type, stabilizations, self.max_grids)
            self._searches[key] = search
            self.limit_reached |= search.outcome == 'limit'
        link = self._searches[key].link
        return link.reversed() if link is not None and i > j else link

    def chains_from(self, start: int, link_type: LinkType, max_stabilizations: int, stop_at: Collection[int] = ()
                    ) -> dict[int, tuple[Link, ...]]:
        """For each grid that chains of links reach from the grid start, one such chain. It ends early when it reaches
        a grid of stop_at, which is then the last one listed."""
        chains: dict[int, tuple[Link, ...]] = {start: ()}
        todo = [start]
        for i in todo:    # grows below
            for j in sorted(range(len(self.grids)), key=lambda j: j not in stop_at):
                if j in chains:
                    continue
                for stabilizations in range(max_stabilizations + 1):
                    link = self._link(i, j, link_type, stabilizations)
                    if link is not None:
                        chains[j] = (*chains[i], link)
                        if j in stop_at:
                            return chains
                        todo.append(j)
                        break
        return chains


def _separated_grids(links: _Links, first_chains: dict[int, tuple[Link, ...]],
                     second_chains: dict[int, tuple[Link, ...]], max_stabilizations: int) -> SeparatedGrids | None:
    """Grids A and B as in SeparatedGrids, with A among the grids of first_chains and B among those of second_chains,
    or None if the searches find none. No grid is in both."""
    too_large = set()
    for stabilizations in range(max_stabilizations + 1):
        for a, first_to_a in first_chains.items():
            if a in too_large:
                continue
            chains = links.chains_from(a, 'II', stabilizations, stop_at=second_chains)
            b, a_to_b = list(chains.items())[-1]
            if b not in second_chains:
                continue
            grid_a, grid_b = links.grids[a], links.grids[b]
            try:
                exchange_codes = _exchange_codes(_code(*grid_a), links.max_grids)
            except TooManyGrids:
                links.limit_reached = True
                too_large.add(a)
                continue
            # If B were in this class, a link of type I without stabilizations would join A to B. The search for it
            # sees only grids of the class, so it stays below the limit that the whole class respects, and it would
            # have found the link. Then a chain would join the two knots and the answer would have been 'same'.
            if _code(*grid_b) not in exchange_codes:
                return SeparatedGrids(grid_a, grid_b, first_to_a, second_chains[b], a_to_b, len(exchange_codes))
    return None


# ---- helper grids found by the program ----

class _Classes:
    """Exchange classes, numbered in the order they are found, each with one grid that is kept to stand for it. Only
    complete classes get a number, so two grids whose classes have different numbers are not related by exchange moves.

    A chain below is a tuple of links of one type between grids that are kept."""

    def __init__(self, max_grids: int) -> None:
        self.max_grids = max_grids
        self.limit_reached = False
        self.grids: list[XO] = []     # the grid kept for each class
        self.sizes: list[int] = []
        self._numbers: dict[bytes, int | None] = {}    # by the code of a grid; None if its class is above the limit
        self._steps: dict[tuple[int, LinkType], dict[int, tuple[Link, ...]]] = {}

    def locate(self, grid: XO, link_type: LinkType) -> tuple[int, tuple[Link, ...]] | None:
        """The number of the class of a grid, and the links from the grid to the one that is kept: none if they are
        translates, and otherwise one of the given type without stabilizations. None if the class is above the limit."""
        code = _code(*grid)
        if code not in self._numbers:
            parents: dict[bytes, bytes | None] = {}
            number: int | None = len(self.grids)
            try:
                for _ in _walk_class(code, self.max_grids, parents):
                    pass
                self.grids.append(grid)
                self.sizes.append(len(parents))
            except TooManyGrids:
                self.limit_reached = True
                number = None
            self._numbers.update(dict.fromkeys(parents, number))
        number = self._numbers[code]
        if number is None:
            return None
        kept = self.grids[number]
        if _code(*kept) == code:
            return number, ()
        search = _find_path(code, _code(*kept), self.max_grids)
        if search.outcome != 'found':
            raise RuntimeError("Two grids of one exchange class are not joined by a path")
        return number, (Link(link_type, grid, kept, (), (), tuple(map(_xo_from_code, search.path))),)

    def steps(self, number: int, link_type: LinkType) -> dict[int, tuple[Link, ...]]:
        """The other classes that one step of a type reaches from a class, each with a chain between the grids kept.

        For each corner of the type, the grid kept is stabilized at the X of column 1, and stabilizations of the same
        type at an X are undone wherever a grid of the complete exchange class of the result allows it. A class above
        the limit is left out with all its links."""
        if (number, link_type) in self._steps:
            return self._steps[number, link_type]
        grid = self.grids[number]
        reached: dict[int, tuple[Link, ...]] = {}
        for corner in CORNERS[link_type]:
            parents: dict[bytes, bytes | None] = {}
            found: dict[bytes, tuple[bytes, Destabilization]] = {}    # by the code of the smaller grid
            try:
                for code in _walk_class(_code(*stabilize(*grid, 1, corner)), self.max_grids, parents):
                    for smaller in _destabilizations(code, link_type):
                        found.setdefault(_code(*smaller.grid), (code, smaller))
            except TooManyGrids:
                self.limit_reached = True
                continue
            for code, smaller in found.values():
                located = self.locate(smaller.grid, link_type)
                if located is None or located[0] == number or located[0] in reached:
                    continue
                path = tuple(map(_xo_from_code, reversed(_path_back(parents, code))))
                link = Link(link_type, grid, smaller.grid, (Stabilization(1, corner),),
                            (Stabilization(smaller.column, smaller.corner),), path)
                reached[located[0]] = (link, *located[1])
        self._steps[number, link_type] = reached
        return reached

    def chains_from(self, starts: dict[int, tuple[Link, ...]], link_type: LinkType, rounds: int,
                    stop_at: Collection[int] = ()) -> dict[int, tuple[Link, ...]]:
        """The chains of starts, continued by up to this many steps to each further class that they reach. It ends
        early when it reaches a class of stop_at."""
        chains = dict(starts)
        frontier = list(starts)
        for _ in range(rounds):
            new = []
            for number in frontier:
                for other, step in self.steps(number, link_type).items():
                    if other not in chains:
                        chains[other] = (*chains[number], *step)
                        if other in stop_at:
                            return chains
                        new.append(other)
            frontier = new
        return chains


class _HelperSearch:
    """The search for helper grids between two knots, from all the grids that links are known to reach.

    first_chains and second_chains are the chains of type I from each knot, by the positions of their last grids in
    links.grids."""

    def __init__(self, links: _Links, first_chains: dict[int, tuple[Link, ...]],
                 second_chains: dict[int, tuple[Link, ...]]) -> None:
        self.links = links
        self.classes = _Classes(links.max_grids)
        self.given = first_chains
        self.first = self._located(first_chains, 'I')
        self.second = self._located(second_chains, 'I')

    def _located(self, chains: dict[int, tuple[Link, ...]], link_type: LinkType) -> dict[int, tuple[Link, ...]]:
        """Chains to given grids, continued to the grids kept, by the numbers of the classes."""
        located: dict[int, tuple[Link, ...]] = {}
        for i, chain in chains.items():
            found = self.classes.locate(self.links.grids[i], link_type)
            if found is not None:
                located.setdefault(found[0], (*chain, *found[1]))
        return located

    def chain(self, find_steps: int) -> tuple[Link, ...] | None:
        """A chain of type I from the first knot to the second, by at most find_steps rounds of steps from both, or
        None. Without one, self.first and self.second then have the chains to all the classes reached."""
        starts = self.first, self.second
        for rounds in range(1, find_steps + 1):
            self.first = self.classes.chains_from(starts[0], 'I', rounds)
            self.second = self.classes.chains_from(starts[1], 'I', rounds, stop_at=self.first)
            for number, chain in self.second.items():
                if number in self.first:
                    return (*self.first[number], *_reversed_chain(chain))
        return None

    def separated_grids(self, max_stabilizations: int, find_steps: int) -> SeparatedGrids | None:
        """Grids A and B as in SeparatedGrids, or None. A stands for a class of self.first and B for one of
        self.second, which have no class in common once chain has returned None. The chain of type II has at most
        find_steps steps, from A or from a given grid that links of type II join to A."""
        starts = {a: self._joined_to(a, max_stabilizations) for a in self.first}
        for rounds in range(1, find_steps + 1):
            for a, first_to_a in self.first.items():
                a_chains = self.classes.chains_from(starts[a], 'II', rounds, stop_at=self.second)
                for b, a_to_b in a_chains.items():
                    # The class of A is complete, and that of B has another number, so A and B are not related by
                    # exchange moves
                    if b in self.second and b != a:
                        return SeparatedGrids(self.classes.grids[a], self.classes.grids[b], first_to_a,
                                              self.second[b], a_to_b, self.classes.sizes[a])
        return None

    def _joined_to(self, a: int, max_stabilizations: int) -> dict[int, tuple[Link, ...]]:
        """Chains of type II from the grid kept for class a to itself and to the given grids that links join to it."""
        joined: dict[int, tuple[Link, ...]] = {a: ()}
        for i in self.given:
            located = self.classes.locate(self.links.grids[i], 'II')
            if located is not None and located[0] == a:
                back = _reversed_chain(located[1])
                chains = self._located(self.links.chains_from(i, 'II', max_stabilizations), 'II')
                for number, chain in chains.items():
                    joined.setdefault(number, (*back, *chain))
        return joined


# ---- the comparison ----

def _knot_grid(diagram: GridDiagram | PlatDiagram) -> XO:
    """The X and O of a grid of a knot, or of the grid that a plat of a knot is converted to. Raises TypeError or
    ValueError for anything else."""
    if not isinstance(diagram, (GridDiagram, PlatDiagram)):
        raise TypeError(f"Expected a GridDiagram or a PlatDiagram, not {type(diagram).__name__}: make one with "
                        "GridDiagram.from_xo(X, O) or PlatDiagram(n_strands, front_crossings)")
    # Not diagram.grid_diagram: a plat made from a grid can have the other orientation
    grid = diagram.to_grid() if isinstance(diagram, PlatDiagram) else diagram
    if len(grid.components) != 1:
        kind = 'plat' if isinstance(diagram, PlatDiagram) else 'grid'
        raise ValueError(f"The theorems used here are about knots, and this {kind} has {len(grid.components)} "
                         "components")
    X, O = grid.to_xo()
    return XO(tuple(X), tuple(O))


def _reversed_chain(chain: Sequence[Link]) -> tuple[Link, ...]:
    """The links that lead back from the end of a chain to its start."""
    return tuple(link.reversed() for link in reversed(chain))


def compare_legendrian_knots(
    grid_1: GridDiagram | PlatDiagram,
    grid_2: GridDiagram | PlatDiagram,
    *,
    through: Sequence[GridDiagram | PlatDiagram] = (),
    trivial_symmetry: bool = False,
    max_stabilizations: int = 1,
    max_grids: int = 100_000,
    find_steps: int = 0,
) -> Comparison:
    """Whether two diagrams give the same oriented Legendrian knot: for a grid its L+, the knot of the front that
    GridDiagram makes, and for a plat its own knot.

    A grid is used as it is. A plat is converted to a grid (PlatDiagram.to_grid), which reduce_grid then makes smaller.
    The certificate starts at the converted grid. Below, the grid of a plat is this smaller grid. The answer is

    - 'different' if tb or rot differ;
    - 'same' if a chain of type I links joins the two grids (DS, Theorem 4.1);
    - 'different' if trivial_symmetry is set and there are grids A and B such that chains of type I links join the
      first grid to A and the second to B, a chain of type II links joins A to B, and the complete exchange class of A
      does not contain B. If the knots were the same, A and B would have the same L+ and the same L-, and DS, Theorem
      4.2, would put B in the exchange class of A;
    - 'undecided' otherwise. This says nothing about the knots: they can be the same or different, and more
      stabilizations, a higher limit, more find_steps or other grids in through may decide it.

    The rules are tried in this order, and with find_steps = k > 0 the program looks for helper grids itself, by steps
    of one type. A step from a grid stabilizes it at the X of column 1, goes through the complete exchange class of the
    result, and undoes stabilizations of the same type at an X. First come up to k rounds of steps of type I from both
    knots, and the answer is 'same' if they meet. Only then can it be 'different' by Theorem 4.2, by the links between
    the given grids or by up to k steps of type II from a grid A to a grid B that the steps of type I reached. So with
    find_steps = k that answer comes only after k rounds found no 'same'. This does not check what trivial_symmetry
    says. The steps start from the two knots and from the grids of through that links join to them.

    To compare the knots L-, give all the grids with their columns in reverse order. A plat keeps only L+, so the L- of
    its grid means nothing.

    :param through: Further grids or plats of the same knot that may serve as steps of the chains. One of another knot
        does no harm, as no link joins it to the others.
    :param trivial_symmetry: The caller vouches, from a published source, that the orientation-preserving symmetry group
        of the knot is trivial: every diffeomorphism of S^3 that keeps the orientations of S^3 and of the knot is
        isotopic to the identity through such diffeomorphisms (DS, Definition 3.1). This is the one assumption, it is
        not checked, and without it 'different' can be wrong. The figure eight knot [6, 1, 4, 5, 3, 2] /
        [3, 5, 6, 2, 1, 4] and its reverse show it: they have links of both types and different exchange classes, and
        they are the same Legendrian knot. DS, Proposition 6.1, proves that the group is trivial for 9_42, 9_43, 9_44,
        9_45, 10_128 and 10_160.
    :param max_stabilizations: The number of stabilizations of the larger of two grids in a link; the smaller one gets
        as many more as the sizes differ. Links with fewer are tried first.
    :param max_grids: The most grids that one search for a path, or one exchange class, may see. If the reduction of a
        plat reaches it, the comparison goes on with the grid reached.
    :param find_steps: The number of rounds of steps to helper grids; 0 looks for none. Two plats often need 1 or 2
        for 'different', as a plat keeps only L+ and its grid can have another L- than expected. Steps keep the size of
        a grid, so knots whose grids have different sizes meet only by a link between given grids. Helper grids can be
        missed.

    Raises TypeError for input that is neither a GridDiagram nor a PlatDiagram, and ValueError for a link with more than
    one component, a plat with 1-handles, a negative max_stabilizations or find_steps, a max_grids below 1, or grids
    that would grow beyond size 255.

    >>> knot = GridDiagram.from_xo([8, 4, 3, 2, 5, 7, 6, 1], [2, 1, 7, 6, 8, 4, 3, 5])    # 9_42
    >>> reverse = GridDiagram.from_xo([2, 1, 7, 6, 8, 4, 3, 5], [8, 4, 3, 2, 5, 7, 6, 1])
    >>> compare_legendrian_knots(knot, reverse).answer
    'same'
    >>> plat = PlatDiagram(4, [1, 2, 2, 0, 0, 1, 1])    # a figure eight knot
    >>> compare_legendrian_knots(plat, PlatDiagram(4, [1, 2, 2, 0, 0, 1, 1], orientation_flips=[True])).answer
    'same'
    """
    diagrams = (grid_1, grid_2, *through)
    grids = [_knot_grid(diagram) for diagram in diagrams]
    if max_stabilizations < 0:
        raise ValueError(f"max_stabilizations must not be negative, not {max_stabilizations}")
    if max_grids < 1:
        raise ValueError(f"max_grids must be at least 1, not {max_grids}")
    if find_steps < 0:
        raise ValueError(f"find_steps must not be negative, not {find_steps}")
    growth = max(max_stabilizations, 1) if find_steps else max_stabilizations    # a step makes one stabilization
    largest = max(len(grid.X) for grid in grids) + growth
    if largest > MAX_SIZE:
        raise ValueError(f"The largest grid would have size {largest} after the {growth} stabilizations that "
                         f"max_stabilizations and find_steps allow, and grids are compared up to size {MAX_SIZE}")

    invariants = ClassicalInvariants(_classical(*grids[0]), _classical(*grids[1]))
    if invariants.first != invariants.second:
        return Comparison('different', Reason.CLASSICAL_INVARIANTS, invariants)
    reductions = [reduce_grid(grid, max_grids) if isinstance(diagram, PlatDiagram) else Reduction(grid, (), False)
                  for diagram, grid in zip(diagrams, grids, strict=True)]
    links = _Links([reduction.grid for reduction in reductions], max_grids)
    links.limit_reached = any(reduction.limit_reached for reduction in reductions)

    def chains_from(start: int, stabilizations: int, stop_at: Collection[int] = ()) -> dict[int, tuple[Link, ...]]:
        """The chains of type I from a knot, begun at its grid before the reduction."""
        chains = links.chains_from(start, 'I', stabilizations, stop_at)
        return {i: (*reductions[start].links, *chain) for i, chain in chains.items()}

    first_chains: dict[int, tuple[Link, ...]] = {}
    for stabilizations in range(max_stabilizations + 1):
        first_chains = chains_from(0, stabilizations, stop_at={1})
        if 1 in first_chains:
            chain = (*first_chains[1], *_reversed_chain(reductions[1].links))
            return Comparison('same', Reason.CHAIN_OF_LINKS, Chain(chain))
    second_chains = chains_from(1, max_stabilizations)
    helpers = _HelperSearch(links, first_chains, second_chains) if find_steps else None
    if helpers is not None:
        # Before any 'different' by Theorem 4.2, which would be wrong for these knots if trivial_symmetry is not true
        found = helpers.chain(find_steps)
        if found is not None:
            return Comparison('same', Reason.CHAIN_OF_LINKS, Chain(found))
    separated = _separated_grids(links, first_chains, second_chains, max_stabilizations)
    if separated is None and helpers is not None:
        separated = helpers.separated_grids(max_stabilizations, find_steps)
    if separated is not None:
        if trivial_symmetry:
            return Comparison('different', Reason.THEOREM_4_2, separated)
        return Comparison('undecided', Reason.SYMMETRY_NOT_STATED)
    limit_reached = links.limit_reached or (helpers is not None and helpers.classes.limit_reached)
    return Comparison('undecided', Reason.LIMIT_REACHED if limit_reached else Reason.NO_LINK)


# ---- checking a certificate ----

def _is_link(link: Link, link_type: LinkType) -> bool:
    """Whether a link is right and of the given type: only corners of the type, stabilizations that lead to the two
    ends of the path, and one exchange move at each step of it."""
    if link.type != link_type or not link.path or not all(_is_grid(*g) for g in (link.grid_1, link.grid_2, *link.path)):
        return False
    for grid, stabilizations, end in ((link.grid_1, link.stabilizations_1, link.path[0]),
                                      (link.grid_2, link.stabilizations_2, link.path[-1])):
        stabilized = grid
        for column, corner in stabilizations:
            if corner not in CORNERS[link_type] or not 1 <= column <= len(stabilized.X):
                return False
            stabilized = stabilize(*stabilized, column, corner)
        if normal_form(*stabilized) != normal_form(*end):
            return False
    return all(normal_form(*after) in {normal_form(*moved) for moved in exchange_moves(*before)}
               for before, after in pairwise(link.path))


def _joins(links: Sequence[Link], link_type: LinkType, start: XO, end: XO) -> bool:
    """Whether the links are right, of the given type, and lead from start to end up to translation."""
    here = normal_form(*start)
    for link in links:
        if not _is_link(link, link_type) or normal_form(*link.grid_1) != here:
            return False
        here = normal_form(*link.grid_2)
    return here == normal_form(*end)


def check_certificate(grid_1: GridDiagram | PlatDiagram, grid_2: GridDiagram | PlatDiagram, comparison: Comparison
                      ) -> bool:
    """Check the certificate of compare_legendrian_knots(grid_1, grid_2, ...) step by step, without any search. A plat
    is converted again, and stands for its grid (PlatDiagram.to_grid) below.

    - 'same': the links are right, of type I, and lead from grid_1 to grid_2.
    - 'different' by tb or rot: they are computed again.
    - 'different' by Theorem 4.2: the links from grid_1 to A and from grid_2 to B are right and of type I, those from A
      to B are right and of type II, and A and B are not translates of each other. Two things are not checked: that
      the exchange class of A does not contain B (exchange_class computes it), and that the symmetry group is trivial.
    - 'undecided': True, as nothing is claimed and there is nothing to check.

    A link is right if its stabilizations have empty corners of its type and lead to the ends of its path, and each step
    of the path is an exchange move. Grids are compared up to translation. Raises as compare_legendrian_knots does for
    diagrams that are not of knots."""
    first, second = _knot_grid(grid_1), _knot_grid(grid_2)
    certificate = comparison.certificate
    match comparison.answer, comparison.reason:
        case 'undecided', _:
            return True
        case 'different', Reason.CLASSICAL_INVARIANTS:
            return (certificate == ClassicalInvariants(_classical(*first), _classical(*second))
                    and _classical(*first) != _classical(*second))
        case 'same', Reason.CHAIN_OF_LINKS:
            return isinstance(certificate, Chain) and _joins(certificate.links, 'I', first, second)
        case 'different', Reason.THEOREM_4_2:
            if not isinstance(certificate, SeparatedGrids):
                return False
            grid_a, grid_b = certificate.grid_a, certificate.grid_b
            return (_is_grid(*grid_a) and _is_grid(*grid_b) and normal_form(*grid_a) != normal_form(*grid_b)
                    and _joins(certificate.first_to_a, 'I', first, grid_a)
                    and _joins(certificate.second_to_b, 'I', second, grid_b)
                    and _joins(certificate.a_to_b, 'II', grid_a, grid_b))
    return False
