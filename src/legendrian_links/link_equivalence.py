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
from enum import Enum
from itertools import combinations, permutations, product
from typing import Any, Literal, NamedTuple

from .grid_diagrams import GridDiagram, kauffman_bracket_plat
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
from .grid_moves import MAX_SIZE, XO, Corner, _code, _xo_from_code, stabilize
from .knot_diagrams import _oriented_grid, link_grid
from .link_polynomials import (
    MAX_AUGMENTATIONS,
    MixedShiftPolynomials,
    NumberedPlat,
    matching_shifts,
    mixed_shift_polynomials,
    numbered_plat,
)
from .plat_diagram import PlatDiagram
from .utils import SweepLimitError, parity_sign

MAX_COMPONENTS = 6    # all orders of the components are listed
MAX_STRANDS = 16      # of the plats whose Jones polynomials are compared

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


def _check_limit(name: str, value: int, least: int) -> None:
    if not isinstance(value, int) or isinstance(value, bool) or value < least:
        raise ValueError(f"{name} must be an integer and at least {least}, not {value!r}")


def _jones_polynomial(plat: NumberedPlat, components: _Components) -> dict[int, int]:
    """The Jones polynomial of an oriented link as {power of A: coefficient}, where t = A^(-4). It is
    (-A^3)^(-w) <D> for the bracket <D> of the plat and the writhe w of its front. A plat with n strands has n / 2 right
    cusps, so w is n / 2 plus the sum of all tb(i) plus twice the sum of lk(i, j) over i < j. The plat and the numbers
    must be of the same link. The orientations are only in the numbers, as the plat of a grid can have others."""
    pairs = combinations(range(len(components.tb)), 2)
    writhe = sum(components.tb) + 2 * sum(components.linking[pair] for pair in pairs) + plat.n_strands // 2
    bracket = kauffman_bracket_plat(plat.n_strands, list(plat.front_crossings))
    return {power - 3 * writhe: parity_sign(writhe) * coefficient for power, coefficient in sorted(bracket.items())}


# ---- comparing two links ----

class LinkReason(Enum):
    """What the answer of compare_legendrian_links rests on."""
    COMPONENTS = 'the numbers of components differ'
    CLASSICAL_INVARIANTS = 'no order of the components fits tb, the rotation numbers and the linking numbers'
    JONES_POLYNOMIALS = 'the Jones polynomials of the oriented links differ'
    LINEARIZED_POLYNOMIALS = 'every order of the components that fits is excluded by the linearized polynomials'
    CHAIN_OF_MOVES = 'a chain of grid moves that keep the Legendrian link joins the grids'
    NO_CHAIN = 'no difference and no chain of moves was found, which does not mean that the links are the same'
    LIMIT_REACHED = 'no difference was found, and a search for moves reached the limit max_grids'


class LeftOut(NamedTuple):
    """A step that was left out, and why."""
    step: Literal['Jones polynomials', 'linearized polynomials']
    why: str


@dataclass(frozen=True)
class LinkComparison:
    """The answer of compare_legendrian_links and what it rests on."""
    verdict: Literal['same', 'different', 'undecided']
    reason: LinkReason
    # The orders of the components that were not excluded, in the numbers of the two given diagrams. order[i] is the
    # component of the second link for component i of the first one. Empty for 'different'
    orders: tuple[Order, ...] = ()
    jones: tuple[dict[int, int], dict[int, int]] | None = None    # {power of A: coefficient} if they differ, t = A^(-4)
    # The linearized polynomials of both links at all shifts, if they were compared
    polynomials: tuple[MixedShiftPolynomials, MixedShiftPolynomials] | None = None
    chain: Chain | None = None    # for 'same', from the first grid to the second one (see check_link_chain)
    left_out: tuple[LeftOut, ...] = ()
    # If the linearized polynomials were left out since a differential has too many terms: the number of terms at which
    # its computation stopped, and the limit
    too_many_terms: tuple[int, int] | None = None
    # The same for too many augmentations at one Maslov shift: their number, the shift, and the limit
    too_many_augmentations: tuple[int, int, int] | None = None
    # If the linearized polynomials were left out at any limit: its name, which is the limit of the SweepLimitError
    polynomials_limit: str | None = None


def _largest_size(first: _Components, second: _Components, orders: Sequence[Order]) -> int:
    """The size of the largest grid that the search for moves could need for one of these orders, without further
    stabilizations: components i and order[i] get the same number of columns."""
    return max(sum(max(first.columns[i], second.columns[j]) for i, j in enumerate(order)) for order in orders)


def needed_size(first: GridDiagram | PlatDiagram, second: GridDiagram | PlatDiagram) -> int | None:
    """The size of the largest grid that compare_legendrian_links could need for these two links with
    max_stabilizations=0, or None if no order of the components fits tb, the rotation numbers and the linking numbers,
    so that nothing is searched. Each further stabilization adds 1. If the sum is larger than MAX_SIZE = 255,
    compare_legendrian_links raises ValueError.

    It raises what compare_legendrian_links raises for diagrams that are not of links with 2 to 6 components.

    >>> needed_size(PlatDiagram(4, [1, 1], lazy_disks=True), PlatDiagram(6, [1, 0, 3, 2, 3, 2, 1],
    ...             orientation_flips=[True, False], lazy_disks=True))
    6
    """
    components = _components(_checked_grid(first)), _components(_checked_grid(second))
    orders = _fitting_orders(*components)
    return _largest_size(*components, orders) if orders else None


def _check_size(first: _Components, second: _Components, orders: Sequence[Order], max_stabilizations: int) -> None:
    """Raise ValueError if the search for moves could need a grid larger than MAX_SIZE for one of the orders."""
    largest = max_stabilizations + _largest_size(first, second, orders)
    if largest > MAX_SIZE:
        raise ValueError(f"The largest grid could have size {largest} with max_stabilizations = {max_stabilizations}, "
                         f"and grids are compared up to size {MAX_SIZE}")


def _orders_left(first: MixedShiftPolynomials, second: MixedShiftPolynomials, orders: Sequence[Order]) -> list[Order]:
    """The orders of two components that the linearized polynomials do not exclude."""
    return [order for order in orders if matching_shifts(first, second, order)]


def _limit_fields(error: SweepLimitError | None) -> dict[str, Any]:
    """The fields of LinkComparison about the limit at which the linearized polynomials were left out."""
    if error is None:
        return {}
    fields: dict[str, Any] = {'polynomials_limit': error.limit}
    if error.limit == 'max_terms':
        fields['too_many_terms'] = error.numbers
    if error.limit == 'max_augmentations' and error.numbers is not None and error.shift is not None:
        number, most = error.numbers
        fields['too_many_augmentations'] = number, error.shift, most
    return fields


def compare_legendrian_links(first: GridDiagram | PlatDiagram, second: GridDiagram | PlatDiagram, *,
                             max_stabilizations: int = 1, max_grids: int = 100_000,
                             max_augmentations: int = MAX_AUGMENTATIONS) -> LinkComparison:
    """Try to decide whether two oriented links with 2 to 6 components are Legendrian isotopic in R^3, where the
    components may be exchanged. A grid stands for its L+, the link of the front that GridDiagram makes, and a plat for
    its own link. Orientations count. The given diagrams do not change.

    The first of these steps that decides gives the answer:

    1. The orders of the components in which the second link has tb, the rotation numbers and the linking numbers of the
       first one. Without such an order the links are different.
    2. The Jones polynomials of the oriented links. If they differ, the links are different.
    3. For two components with rotation number 0, the linearized polynomials over F_2 at all shifts of a Maslov
       potential (link_polynomials.py). They can exclude orders, and if none is left, the links are different.
    4. A search for grid moves that keep the Legendrian link. If a chain of them is found, the links are the same. Both
       grids are made smaller first (reduce_grid). Then stabilizations are added on the components that need them, and
       exchange moves are searched between the two grids.

    The answer:

    - 'different' means that the links are not Legendrian isotopic as oriented links, whatever happens to the
      components.
    - 'same' means that they are. chain has the moves, and check_link_chain(first, second, chain) makes them again.
    - 'undecided' means that neither was shown. The links can be the same or different.

    orders has the orders that steps 1 and 3 did not exclude, always in the numbers of the two given diagrams and never
    in those of the smaller grids. A 'same' does not confirm one of them. Its chain can belong to any order that fits in
    step 1, and the answer does not say which component goes to which. For 'different' no order is left.

    left_out names the steps that were left out, and why. Step 2 is left out if one of the plats has more than 16
    strands, where a grid stands for the plat of GridDiagram.to_plat. Step 3 is left out for other numbers of components
    or rotation numbers, and at its limits.

    Time. max_grids holds for each search on its own: for making each grid smaller, and for each pair of stabilized
    grids. So the total grows with the number of pairs. Each pair is searched once. For six components that no number
    tells apart, there is one pair without further stabilizations, and there are up to 72 with one.

    :param max_stabilizations: the most further stabilizations of each grid, after those that make the numbers of
        columns of the components agree
    :param max_grids: the most grids that one search may see. If a search for moves reaches it, the others go on
    :param max_augmentations: the most augmentations at one shift in step 3
    :raises TypeError: for an object that is neither a GridDiagram nor a PlatDiagram
    :raises ValueError: for a knot (use grid_equivalence.compare_legendrian_knots), more than 6 components, 1-handles, a
        limit that is not an integer or too small, and, if an order fits in step 1, for grids that the search could
        make larger than 255

    >>> hopf = PlatDiagram(4, [1, 1], lazy_disks=True)
    >>> other = PlatDiagram(6, [1, 0, 3, 2, 3, 2, 1], orientation_flips=[True, False], lazy_disks=True)
    >>> comparison = compare_legendrian_links(hopf, other)
    >>> comparison.verdict, comparison.orders, check_link_chain(hopf, other, comparison.chain)
    ('same', ((0, 1), (1, 0)), True)
    >>> turned = PlatDiagram(4, [1, 1], orientation_flips=[True, False], lazy_disks=True)
    >>> compare_legendrian_links(hopf, turned).reason.value    # the linking numbers are -1 and 1
    'no order of the components fits tb, the rotation numbers and the linking numbers'
    """
    _check_limit('max_stabilizations', max_stabilizations, 0)
    _check_limit('max_grids', max_grids, 1)
    _check_limit('max_augmentations', max_augmentations, 1)
    grids = _checked_grid(first), _checked_grid(second)    # both are checked before any orders are listed
    components = _components(grids[0]), _components(grids[1])
    if len(grids[0].components) != len(grids[1].components):
        return LinkComparison('different', LinkReason.COMPONENTS)
    orders = _fitting_orders(*components)
    if not orders:
        return LinkComparison('different', LinkReason.CLASSICAL_INVARIANTS)
    _check_size(*components, orders, max_stabilizations)

    left_out = []
    plats = numbered_plat(first), numbered_plat(second)
    n_strands = max(plat.n_strands for plat in plats)
    if n_strands > MAX_STRANDS:
        left_out.append(LeftOut('Jones polynomials', f'a plat has {n_strands} strands, more than {MAX_STRANDS}'))
    else:
        jones = _jones_polynomial(plats[0], components[0]), _jones_polynomial(plats[1], components[1])
        if jones[0] != jones[1]:
            return LinkComparison('different', LinkReason.JONES_POLYNOMIALS, jones=jones)

    polynomials = limit_error = None
    if len(grids[0].components) != 2:
        left_out.append(LeftOut('linearized polynomials', 'they are only compared for two components'))
    elif any(components[0].rot):
        left_out.append(LeftOut('linearized polynomials', 'a component has a rotation number other than 0'))
    else:
        try:
            polynomials = (mixed_shift_polynomials(first, max_augmentations),
                           mixed_shift_polynomials(second, max_augmentations))
        except SweepLimitError as error:
            left_out.append(LeftOut('linearized polynomials', str(error)))
            limit_error = error
        else:
            orders = _orders_left(*polynomials, orders)
            if not orders:
                return LinkComparison('different', LinkReason.LINEARIZED_POLYNOMIALS, polynomials=polynomials,
                                      left_out=tuple(left_out))

    search = _search_moves(link_grid(first), link_grid(second), max_stabilizations, max_grids)
    verdict: Literal['same', 'undecided'] = 'same' if search.outcome == 'found' else 'undecided'
    reason = {'found': LinkReason.CHAIN_OF_MOVES, 'none': LinkReason.NO_CHAIN,
              'limit': LinkReason.LIMIT_REACHED}[search.outcome]
    return LinkComparison(verdict, reason, tuple(orders), polynomials=polynomials, chain=search.chain,
                          left_out=tuple(left_out), **_limit_fields(limit_error))


# ---- checking a chain ----

def check_link_chain(first: GridDiagram | PlatDiagram, second: GridDiagram | PlatDiagram, chain: Chain) -> bool:
    """Whether the chain of a 'same' of compare_legendrian_links leads from the first link to the second one. Every
    move is made again, without any search. A plat is converted again and stands for its grid (PlatDiagram.to_grid).

    Each step must start where the one before ended, up to translation. Its stabilizations must have the empty corner NE
    or SW and lead to the ends of its path, and each step of the path must be one exchange move. Raises as
    compare_legendrian_links does for diagrams that are not of links with 2 to 6 components."""
    for diagram in (first, second):
        _checked_grid(diagram)
    return _joins(chain.links, 'I', link_grid(first), link_grid(second))
