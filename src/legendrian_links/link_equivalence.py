"""Comparing two oriented Legendrian links in R^3 with at least two components, given by grids or by plats.

The components are not ordered. An order sends component i of the first link to component order[i] of the second one.
The components of a PlatDiagram pd are numbered as in pd.knots and those of a GridDiagram as in grid.components.

compare_legendrian_links looks for a difference in tb, rot and the linking numbers, then in the Jones polynomials, then
in the linearized polynomials (link_polynomials.py), and at last for a chain of grid moves. Its answer is 'same',
'different' or 'undecided', and 'undecided' does not mean that the links are the same.

Moves. Grids are written as in grid_equivalence.py and taken up to translation. Translations, exchange moves, and
stabilizations and destabilizations of type I (the empty corner at an X is NE or SW) keep the oriented Legendrian link
L+ of a grid (NT, Proposition 2 and Table 1, for links by p. 1). So a chain of them shows that two links are the same.

In grid_equivalence.py a Link is a link between two grids: stabilizations of each and exchange moves that join them.
Here that is called a join, and a link is always a Legendrian link.

Stabilizations. The result of one depends on the component. A stabilization of type I at an X of a component adds one
column to this component. It keeps tb and rot of every component in L+, and it changes the rotation number of this
component in L- by 1 or -1 (DS, p. 9). Exchange moves keep the number of columns of each component and its rotation
number in L-. So if exchange moves join two stabilized grids, the components that they send to each other have as many
columns and the same rotation number in L-.

Sources:

- NT: L. Ng and D. Thurston, "Grid diagrams, braids, and contact geometry", arXiv:0812.3665v2.
- DS: I. Dynnikov and V. Shastin, "Distinguishing Legendrian knots with trivial orientation-preserving symmetry group",
  arXiv:1810.06460v4.
"""
from __future__ import annotations

from collections.abc import Iterator, Sequence
from dataclasses import dataclass
from itertools import combinations, permutations, product
from typing import Literal, NamedTuple

from .grid_diagrams import GridDiagram
from .grid_equivalence import (
    Chain,
    Link as Join,
    Reduction,
    Stabilization,
    _corner_choices,
    _find_path,
    _joins,
    _reversed_chain,
    reduce_grid,
)
from .grid_moves import XO, Corner, _code, _xo_from_code, stabilize
from .knot_diagrams import _oriented_grid, link_grid
from .plat_diagram import PlatDiagram

MAX_COMPONENTS = 6    # all orders of the components are listed

Order = tuple[int, ...]


# ---- the numbers of each component ----

@dataclass(frozen=True)
class _Components:
    """What is known of each component of a grid, in the order of its components."""
    tb: tuple[int, ...]
    rot: tuple[int, ...]
    linking: dict[tuple[int, int], int]    # for every ordered pair of two components
    columns: tuple[int, ...]               # the number of columns of each component
    rot_minus: tuple[int, ...]             # the rotation number in L-, as that of the grid with its columns reversed


def _components(grid: GridDiagram) -> _Components:
    """The numbers of the components of a grid."""
    # The columns are reversed in the vertices, which keeps the order of the components and their orientations
    reversed_grid = GridDiagram([[(grid.size - 1 - column, row) for column, row in component]
                                 for component in grid.components])
    return _Components(
        tuple(grid.tb()), tuple(grid.rot()),
        {(a, b): grid.linking_number(a, b) for a, b in permutations(range(len(grid.components)), 2)},
        tuple(len(component) // 2 for component in grid.components), tuple(reversed_grid.rot()))


def _fitting_orders(first: _Components, second: _Components) -> list[Order]:
    """The orders of the components in which the second link has tb, rot and the linking numbers of the first one."""
    n = len(first.tb)
    if n != len(second.tb):
        return []
    return [order for order in permutations(range(n))
            if all((first.tb[i], first.rot[i]) == (second.tb[order[i]], second.rot[order[i]]) for i in range(n))
            and all(first.linking[i, j] == second.linking[order[i], order[j]] for i, j in combinations(range(n), 2))]


# ---- stabilized grids ----

def _first_column(grid: XO, component: int) -> int:
    """The first column, numbered from 1, of a component of a grid. The components are numbered by their first columns,
    as GridDiagram.from_xo does."""
    column_of_x = {row: column for column, row in enumerate(grid.X)}
    seen: set[int] = set()
    first_columns = []
    for start in range(len(grid.X)):
        if start in seen:
            continue
        first_columns.append(start + 1)
        column = start
        while column not in seen:
            seen.add(column)
            column = column_of_x[grid.O[column]]
    return first_columns[component]


class _Stabilized(NamedTuple):
    """A stabilized grid, by its code, and the stabilizations that lead to it, one after the other."""
    code: bytes
    stabilizations: tuple[Stabilization, ...]


def _stabilize_components(grid: XO, corners: Sequence[Sequence[Corner]]) -> _Stabilized:
    """The grid after one stabilization of component i for each corner in corners[i]. Each one is made at the X of the
    first column of the component at that moment. The two columns that it makes are neighbours, so the components keep
    their numbers."""
    stabilizations = []
    for component, component_corners in enumerate(corners):
        for corner in component_corners:
            stabilizations.append(Stabilization(_first_column(grid, component), corner))
            grid = stabilize(*grid, *stabilizations[-1])
    return _Stabilized(_code(*grid), tuple(stabilizations))


def _stabilization_choices(first: _Components, second: _Components, order: Order, further: int
                           ) -> Iterator[tuple[tuple[tuple[Corner, ...], ...], tuple[tuple[Corner, ...], ...]]]:
    """The corners to try for each component of the first grid and of the second one, for one order of the components.

    Of two components that belong together, the one with fewer columns gets the missing ones. There are further more
    stabilizations of each grid, in pairs: one of component i of the first grid and one of component order[i] of the
    second one. All of them are of type I, and the rotation numbers in L- agree afterwards."""
    n = len(order)
    for pairs in product(range(further + 1), repeat=n):
        if sum(pairs) != further:
            continue
        choices = []
        for i, j in enumerate(order):
            columns = max(first.columns[i], second.columns[j]) + pairs[i]
            choices.append(_corner_choices('I', first.rot_minus[i], columns - first.columns[i],
                                           second.rot_minus[j], columns - second.columns[j]))
        for chosen in product(*choices):
            yield (tuple(tuple(corners) for corners, _ in chosen),
                   tuple(tuple(chosen[order.index(j)][1]) for j in range(n)))


def _stabilized_pairs(grid_1: XO, grid_2: XO, max_stabilizations: int) -> Iterator[tuple[_Stabilized, _Stabilized]]:
    """The pairs of stabilized grids that exchange moves could join, each pair of grids up to translation once. Those
    with fewer stabilizations come first, up to max_stabilizations further pairs of them."""
    first, second = (_components(GridDiagram.from_xo(list(grid.X), list(grid.O))) for grid in (grid_1, grid_2))
    orders = _fitting_orders(first, second)
    made: tuple[dict, dict] = ({}, {})    # the stabilized grids by their corners
    seen = set()
    for further in range(max_stabilizations + 1):
        for order in orders:
            for corners in _stabilization_choices(first, second, order, further):
                for grid, known, chosen in zip((grid_1, grid_2), made, corners, strict=True):
                    if chosen not in known:
                        known[chosen] = _stabilize_components(grid, chosen)
                pair = made[0][corners[0]], made[1][corners[1]]
                codes = pair[0].code, pair[1].code
                if codes not in seen:
                    seen.add(codes)
                    yield pair


# ---- the search for moves ----

class _MoveSearch(NamedTuple):
    """The outcome of _search_moves: 'found' with the chain, 'none' if every search showed that there is no path, or
    'limit' if no chain was found and the limit stopped a search or made a grid stay larger."""
    outcome: Literal['found', 'none', 'limit']
    chain: Chain | None = None


def _search_moves(grid_1: XO, grid_2: XO, max_stabilizations: int, max_grids: int) -> _MoveSearch:
    """Search for a chain of moves that keep L+ from one grid to another. Both are made smaller first (reduce_grid).
    That can change the numbers of the components, so the orders that fit are found again for the smaller grids.
    max_grids holds for each search on its own."""
    reductions: list[Reduction] = [reduce_grid(grid, max_grids) for grid in (grid_1, grid_2)]
    small_1, small_2 = (reduction.grid for reduction in reductions)
    limited = any(reduction.limit_reached for reduction in reductions)
    for stabilized_1, stabilized_2 in _stabilized_pairs(small_1, small_2, max_stabilizations):
        search = _find_path(stabilized_1.code, stabilized_2.code, max_grids)
        if search.outcome == 'found':
            join = Join('I', small_1, small_2, stabilized_1.stabilizations, stabilized_2.stabilizations,
                        tuple(map(_xo_from_code, search.path)))
            return _MoveSearch('found', Chain((*reductions[0].links, join, *_reversed_chain(reductions[1].links))))
        limited |= search.outcome == 'limit'
    return _MoveSearch('limit' if limited else 'none')


# ---- the given links ----

def _checked_grid(diagram: GridDiagram | PlatDiagram) -> GridDiagram:
    """A grid as it is, or the grid of a plat, whose components have the same numbers. Raises TypeError for another
    object, and ValueError for 1-handles, a knot, and more than MAX_COMPONENTS components."""
    grid = _oriented_grid(diagram)
    n = len(grid.components)
    if n == 1:
        raise ValueError("A link with at least two components is needed here, and this is a knot: use "
                         "grid_equivalence.compare_legendrian_knots")
    if n > MAX_COMPONENTS:
        raise ValueError(f"Links with at most {MAX_COMPONENTS} components are compared, and this one has {n}")
    return grid


def check_link_chain(first: GridDiagram | PlatDiagram, second: GridDiagram | PlatDiagram, chain: Chain) -> bool:
    """Whether the chain of a 'same' of compare_legendrian_links leads from the first link to the second one. Every
    move is made again, without any search. A plat is converted again and stands for its grid (PlatDiagram.to_grid).

    Each step must start where the one before ended, up to translation. Its stabilizations must have the empty corner NE
    or SW and lead to the ends of its path, and each step of the path must be one exchange move. Raises as
    compare_legendrian_links does for diagrams that are not of links with 2 to 6 components."""
    for diagram in (first, second):
        _checked_grid(diagram)
    return _joins(chain.links, 'I', link_grid(first), link_grid(second))
