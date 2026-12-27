"""Transverse links in the standard contact R^3, given by braids, grids or plats, and their augmentation numbers.

Braids are those of transverse.py. The components of the closure are numbered from 0 by their first strands at the left
edge (Braid.strand_components), and everything with one entry for each component is in this order.

The augmentation number of a transverse link has one nonzero l_c and one nonzero m_c in F_p for each component c. It is
the number of ring maps to F_p from the hat version of the degree 0 transverse homology of the link with lambda_c = -l_c
and mu_c = 1 / m_c in the variables of EENS. For a knot, l and m are then lambda and mu in the convention of Ng (Ng,
Section 3.4; Survey, p. 35), and the number is that of transverse.augmentation_number. So this is Ng's convention for a
knot, used for each component of a link.

The number is an invariant of the transverse link with numbered components (EENS, Theorem 1.1; Survey, p. 34). So two
transverse links are different if no numbering of the components of the second one gives it the self-linking numbers,
linking numbers and augmentation numbers of the first one, all with the same numbering and for all primes at once.
Different numbers under one numbering prove nothing if another one fits, and equal numbers prove nothing.

Conjugate braids have the same transverse closure, for links too (NT, Proposition 4 and p. 1), and so have braids that a
chain of conjugations and positive stabilizations joins (transverse.find_braid_moves). The conjugating braids say which
component goes to which.

compare_transverse_links looks for a conjugation of the braids, then for a difference, and then for such a chain. Its
answer is 'same',
'different' or 'undecided', and 'undecided' does not mean that the links are the same.

The positive transverse pushoff of a Legendrian link given by a grid is the closure of the braid of the grid (NT,
Section 2.4; a knot in NT can be a link, p. 1), and each component has sl = tb - rot (Etnyre, Lemma 2.22, for the
component). Legendrian isotopies and negative stabilizations of a component keep the pushoff, and a positive
stabilization is a transverse stabilization of one component (NT, Proposition 3 and Table 1). So two oriented Legendrian
links are different if their pushoffs are. If the pushoffs are the same, the Legendrian links become Legendrian isotopic
after enough negative stabilizations (NT, p. 6).

algebra/transverse_link_homology.py has the relations, the count and the sources EENS, Survey and Ng, and transverse.py
has the sources NT and Etnyre.
"""
from __future__ import annotations

from collections.abc import Iterable, Sequence
from dataclasses import dataclass
from enum import Enum
from itertools import combinations, permutations, product
from typing import Literal

from .algebra.transverse_homology import StepLimitError
from .algebra.transverse_link_homology import TransverseLinkHomology, labels_after
from .grid_diagrams import GridDiagram
from .knot_diagrams import link_grid
from .plat_diagram import PlatDiagram
from .transverse import (
    MAX_CONJUGACY_STEPS,
    MAX_MOVE_STEPS,
    MAX_STEPS,
    Braid,
    BraidConjugacy,
    BraidMove,
    _check_braid,
    _check_nonzero,
    _check_prime,
    _check_primes,
    _check_steps,
    _pushoff_braid,
    braid_conjugacy,
    find_braid_moves,
)

Values = tuple[int, ...]    # one value for each component
Place = tuple[int, Values, Values]    # (p, lams, mus)


# ---- Legendrian links ----

def transverse_link_pushoff(diagram: GridDiagram | PlatDiagram, max_grids: int = 10_000) -> Braid:
    """A braid whose closure is the positive transverse pushoff of the oriented Legendrian link of a grid or a plat.

    A GridDiagram is read as it stands. A PlatDiagram is first turned into a grid of the same oriented Legendrian link,
    and this is made smaller. For a knot this is transverse.transverse_pushoff.

    The components of the braid are numbered by their first strands, which need not be the numbering of the diagram. The
    orientation of each component counts, and a PlatDiagram orients its components by a rule of its own. Its option
    orientation_flips, a list with one bool for each component, turns some of them around.

    :param max_grids: for a plat, the most grids of an exchange class that reduce_grid looks at

    Raises TypeError for anything but a GridDiagram or a PlatDiagram, and ValueError with 1-handles.

    >>> grid = GridDiagram.from_xo([1, 2, 3, 4], [3, 4, 1, 2])
    >>> braid = transverse_link_pushoff(grid)
    >>> braid, braid.self_linking_numbers, braid.linking_number(0, 1)
    (Braid(n_strands=2, word=(-1, -1)), (-1, -1), -1)
    >>> grid.tb(), grid.rot(), grid.linking_number(0, 1)
    ([-1, -1], [0, 0], -1)
    """
    return _pushoff_braid(diagram, link_grid(diagram), max_grids)


# ---- augmentation numbers ----

def _check_values(name: str, values: Sequence[int], p: int, n_components: int) -> None:
    """Raise TypeError or ValueError unless there is one integer that is not 0 mod p for each component."""
    if not isinstance(values, Sequence):
        raise TypeError(f"{name} must be a sequence with an integer for each component, not {values!r}")
    if len(values) != n_components:
        raise ValueError(f"{name} must have one value for each of the {n_components} components, not {len(values)}")
    for c, value in enumerate(values):
        _check_nonzero(f"{name}[{c}]", value, p)


def _number(homology: TransverseLinkHomology, lams: Sequence[int], mus: Sequence[int]) -> int:
    """The number at l_c = lams[c] and m_c = mus[c], which are not 0 mod p (module docstring). Raises
    StepLimitError."""
    p = homology.p
    return homology.number([-lam % p for lam in lams], [pow(mu, -1, p) for mu in mus])


def _places(p: int, n_components: int) -> Iterable[tuple[Values, Values]]:
    """All (lams, mus) with entries from 1 to p - 1, in order."""
    values = list(product(range(1, p), repeat=n_components))
    return product(values, values)


def link_augmentation_number(braid: Braid, p: int, lams: Sequence[int], mus: Sequence[int],
                             max_steps: int = MAX_STEPS) -> int:
    """The augmentation number over F_p of the closure of a braid, which can be a link (module docstring).

    :param lams: one integer for each component, in the order of Braid.strand_components, that is not 0 mod p. The same
        for mus
    :param max_steps: the most steps that may be used, which are products of terms of polynomials and not seconds. The
        search for a good rotation of the word has as many again for itself

    Raises StepLimitError (algebra/transverse_homology.py) if the number is not found within max_steps, TypeError for
    anything but a Braid, integers and sequences of integers, and ValueError if p is not prime, if a value is 0 mod p or
    if there is not one value for each component.

    >>> hopf = Braid(2, (1, 1))
    >>> link_augmentation_number(hopf, 3, (2, 2), (1, 1)), link_augmentation_number(hopf, 3, (1, 2), (1, 2))
    (5, 2)
    """
    _check_braid(braid)
    _check_prime(p)
    _check_steps(max_steps)
    for name, values in (('lams', lams), ('mus', mus)):
        _check_values(name, values, p, braid.n_components)
    return _number(TransverseLinkHomology(braid.n_strands, braid.word, p, max_steps), lams, mus)


def link_augmentation_numbers(braid: Braid, p: int, max_steps: int = MAX_STEPS) -> dict[tuple[Values, Values], int]:
    """The augmentation numbers {(lams, mus): number} over F_p for all values from 1 to p - 1, in order, with the zeros.

    For r components there are (p - 1)^(2 r) of them: over F_3 these are 16 for two components and 64 for three. Every
    number has max_steps to itself, so there is an answer exactly if link_augmentation_number has one for each of them.
    Raises what link_augmentation_number raises.

    >>> numbers = link_augmentation_numbers(Braid(2, (1, 1)), 3)    # the Hopf link
    >>> {place: number for place, number in numbers.items() if number}
    {((1, 1), (2, 2)): 2, ((1, 2), (1, 2)): 2, ((2, 1), (2, 1)): 2, ((2, 2), (1, 1)): 5}
    """
    _check_braid(braid)
    _check_prime(p)
    _check_steps(max_steps)
    homology = TransverseLinkHomology(braid.n_strands, braid.word, p, max_steps)
    return {(lams, mus): _number(homology, lams, mus) for lams, mus in _places(p, braid.n_components)}


# ---- comparing two transverse links ----

class TransverseLinkReason(Enum):
    """What the answer of compare_transverse_links rests on."""
    COMPONENTS = 'the numbers of components differ'
    LINKING = 'no numbering of the components fits the self-linking and linking numbers'
    CONJUGATE_BRAIDS = 'the shortened braids are conjugate'
    BRAID_MOVES = 'conjugations and positive stabilizations lead from one shortened braid to the other'
    AUGMENTATION_NUMBERS = 'every numbering that fits these has an augmentation number that differs'
    NO_DIFFERENCE = 'no difference was found, which does not mean that the transverse links are the same'


@dataclass(frozen=True)
class RemovedOrder:
    """An order of the components that a difference excludes. order[i] is the component of the second link for component
    i of the first one. The first link has the first of the numbers, at (p, lams, mus). The second link has the other
    one, at the same values sent along: lams[i] and mus[i] for its component order[i]."""
    order: tuple[int, ...]
    p: int
    lams: Values
    mus: Values
    numbers: tuple[int, int]


@dataclass(frozen=True)
class TransverseLinkComparison:
    """The answer of compare_transverse_links and what it rests on."""
    verdict: Literal['same', 'different', 'undecided']
    reason: TransverseLinkReason
    braids: tuple[Braid, Braid]    # the shortened braids, whose components all numbers of components here refer to
    removed: tuple[RemovedOrder, ...] = ()    # the orders that augmentation numbers exclude
    # For each link the (p, lams, mus) at which its number was needed and max_steps left it out, for its own components
    left_out: tuple[tuple[Place, ...], tuple[Place, ...]] = ((), ())
    # The answer of braid_conjugacy for the shortened braids. None if it was not asked for, which is the case if the
    # numbers of strands differ or if no order of the components fits
    conjugacy: BraidConjugacy | None = None
    # For 'same': order[i] is the component of the second link that component i of the first one goes to
    order: tuple[int, ...] | None = None
    # For BRAID_MOVES, the chain of find_braid_moves from the first shortened braid to the second one
    moves: tuple[BraidMove, ...] | None = None


class _KnownNumbers:
    """The augmentation numbers of a braid over F_p, each computed once and when it is asked for."""

    def __init__(self, braid: Braid, p: int, max_steps: int) -> None:
        self.homology = TransverseLinkHomology(braid.n_strands, braid.word, p, max_steps)
        self.numbers: dict[tuple[Values, Values], int | None] = {}

    def at(self, lams: Values, mus: Values) -> int | None:
        """The number, or None if it needs more than max_steps."""
        if (lams, mus) not in self.numbers:
            try:
                self.numbers[lams, mus] = _number(self.homology, lams, mus)
            except StepLimitError:
                self.numbers[lams, mus] = None
        return self.numbers[lams, mus]

    def left_out(self) -> list[Place]:
        """The places that were asked for and are not known, in the order of the questions."""
        return [(self.homology.p, *place) for place, number in self.numbers.items() if number is None]


def _fitting_orders(first: Braid, second: Braid) -> list[tuple[int, ...]]:
    """The orders of the components of the second closure in which it has the self-linking and linking numbers of the
    first one, with as many components."""
    components = range(first.n_components)
    first_sl, second_sl = first.self_linking_numbers, second.self_linking_numbers
    linking = {(a, b): first.linking_number(a, b) for a, b in combinations(components, 2)}
    second_linking = {(a, b): second.linking_number(a, b) for a, b in permutations(components, 2)}
    return [order for order in permutations(components)
            if all(first_sl[c] == second_sl[order[c]] for c in components)
            and all(number == second_linking[order[a], order[b]] for (a, b), number in linking.items())]


def _sent(values: Values, order: tuple[int, ...]) -> Values:
    """The values for the second link that has values[i] at its component order[i]."""
    return tuple(values[order.index(c)] for c in range(len(order)))


def _first_difference(first: _KnownNumbers, second: _KnownNumbers, order: tuple[int, ...]) -> RemovedOrder | None:
    """The first place at which both numbers are known and differ, for this order of the components, or None. A number
    that is not known decides nothing. Both numbers of a place are always asked for, so that left_out has both."""
    p = first.homology.p
    for lams, mus in _places(p, len(order)):
        numbers = first.at(lams, mus), second.at(_sent(lams, order), _sent(mus, order))
        if numbers[0] is not None and numbers[1] is not None and numbers[0] != numbers[1]:
            return RemovedOrder(order, p, lams, mus, (numbers[0], numbers[1]))
    return None


def _order_from(first: Braid, second: Braid, by: Braid) -> tuple[int, ...]:
    """The order of the components that a braid with by^(-1) first by = second gives. If strand i of by ends at place
    p(i), the component of first with strand i goes to the component of second with strand p(i)."""
    components, order = second.strand_components, [0] * first.n_components
    ends = labels_after(first.strand_components, by.word)    # the component of first that by brings to each place
    for place, component in enumerate(ends):
        order[component] = components[place]
    return tuple(order)


def _order_along(first: Braid, moves: Sequence[BraidMove]) -> tuple[int, ...]:
    """The order of the components that a chain of moves from a braid gives. A positive stabilization adds strand n + 1
    to the component of strand n. So the first strands of the components stay the same, and with them their numbers. The
    same holds backwards for a destabilization. Only the conjugations change the numbers."""
    order, here = tuple(range(first.n_components)), first
    for move in moves:
        if move.by is not None:
            step = _order_from(here, move.braid, move.by)
            order = tuple(step[component] for component in order)
        here = move.braid
    return order


def compare_transverse_links(first: Braid | GridDiagram | PlatDiagram, second: Braid | GridDiagram | PlatDiagram,
                             primes: Sequence[int] = (2, 3), max_steps: int = MAX_STEPS,
                             max_conjugacy_steps: int = MAX_CONJUGACY_STEPS,
                             max_move_steps: int = MAX_MOVE_STEPS) -> TransverseLinkComparison:
    """Try to decide whether two transverse links are transversely isotopic. A Braid stands for its closure, and a
    GridDiagram or a PlatDiagram for the positive transverse pushoff of its oriented Legendrian link
    (transverse_link_pushoff).

    Both braids are shortened first, and all numbers of components in the answer are those of the shortened braids. If
    the links have as many components, these are the steps:

    - find the orders of the components of the second link in which it has the self-linking numbers and the linking
      numbers of the first one;
    - if there are some, and the braids have as many strands, ask whether the braids are conjugate (braid_conjugacy).
      Then the links are the same;
    - otherwise, for each p in primes, from the smallest on, and for each order that is left, go through the
      augmentation numbers of the first link, for lams and then mus in order, with those of the second link at the same
      values sent along. The first difference removes the order;
    - if an order is left, look for a chain of conjugations, positive stabilizations and destabilizations from one
      shortened braid to the other (find_braid_moves). If one is found, the links are the same.

    The answer:

    - 'same' means that the links are transversely isotopic. The reason is CONJUGATE_BRAIDS or BRAID_MOVES. The
      conjugating braid is conjugacy.by, for the shortened braids. The chain is moves, and check_braid_moves(*braids,
      moves) checks it. order says which component goes to which: order[i] is the component of the second link for
      component i of the first one. Other orders can be possible too. If both links are pushoffs, the oriented
      Legendrian links become Legendrian isotopic after enough negative stabilizations of both (NT, p. 6). They need not
      be Legendrian isotopic themselves.
    - 'different' means that no order is left, so the transverse links are different. It does not say whether they are
      the same as topological links. If both are pushoffs, the oriented Legendrian links are different too.
    - 'undecided' means that neither was shown. Braids that are not conjugate can still have the same transverse
      closure, and the search for a chain can miss one. So neither 'not conjugate' in conjugacy nor a search without a
      chain makes the links 'different'.

    For knots compare_transverse_knots can decide more, by the classification of closed 3-braids. It is not used here,
    also not for a link with one component.

    A number that needs more than max_steps removes no order, and left_out lists its place. After an order is removed
    its other places are not tried, so left_out has only the places that were needed. Exchanging the two links gives the
    same verdict and reason.

    :param max_steps: the most steps for each number of each link (see link_augmentation_number)
    :param max_conjugacy_steps: the most steps for each search for a conjugation (see max_steps of braid_conjugacy)
    :param max_move_steps: the most steps for each braid in the search for a chain (see max_steps of find_braid_moves).
        If there is a conjugation or a chain within these two limits, the answer is 'same' for all primes and max_steps

    Raises TypeError for objects of another type, ValueError with 1-handles, and TypeError or ValueError for a p that is
    not prime or given twice and for a wrong max_steps, max_conjugacy_steps or max_move_steps.

    >>> unlink, whitehead = Braid(2), Braid(3, (1, -2, 1, -2, 1))    # both have sl = -1, -1 and linking number 0
    >>> result = compare_transverse_links(unlink, whitehead)
    >>> result.verdict, result.reason.name
    ('different', 'AUGMENTATION_NUMBERS')
    >>> for removed in result.removed:
    ...     print(removed.order, removed.p, removed.lams, removed.mus, removed.numbers)
    (0, 1) 2 (1, 1) (1, 1) (0, 1)
    (1, 0) 2 (1, 1) (1, 1) (0, 1)
    >>> result = compare_transverse_links(Braid(3, (1, 1, 2, 2, 2)), Braid(3, (1, 2, 2, 2, 1)))
    >>> result.verdict, result.order
    ('same', (1, 0))
    """
    _check_primes(primes)
    _check_steps(max_steps)
    _check_steps(max_conjugacy_steps, 'max_conjugacy_steps')
    _check_steps(max_move_steps, 'max_move_steps')
    given = [link if isinstance(link, Braid) else transverse_link_pushoff(link) for link in (first, second)]
    braids = given[0].shortened(), given[1].shortened()
    if braids[0].n_components != braids[1].n_components:
        return TransverseLinkComparison('different', TransverseLinkReason.COMPONENTS, braids)
    orders = _fitting_orders(*braids)
    if not orders:
        return TransverseLinkComparison('different', TransverseLinkReason.LINKING, braids)
    conjugacy = None
    if braids[0].n_strands == braids[1].n_strands:
        conjugacy = braid_conjugacy(*braids, max_conjugacy_steps)
        if conjugacy.by is not None:
            return TransverseLinkComparison('same', TransverseLinkReason.CONJUGATE_BRAIDS, braids, conjugacy=conjugacy,
                                            order=_order_from(*braids, conjugacy.by))
    removed: list[RemovedOrder] = []
    left_out: tuple[list[Place], list[Place]] = ([], [])
    for p in sorted(primes):
        known = _KnownNumbers(braids[0], p, max_steps), _KnownNumbers(braids[1], p, max_steps)
        differences = {order: _first_difference(*known, order) for order in orders}
        removed += [difference for difference in differences.values() if difference is not None]
        orders = [order for order in orders if differences[order] is None]
        for places, numbers in zip(left_out, known, strict=True):
            places += numbers.left_out()
        if not orders:
            break
    found = tuple(removed), (tuple(left_out[0]), tuple(left_out[1])), conjugacy
    if not orders:
        return TransverseLinkComparison('different', TransverseLinkReason.AUGMENTATION_NUMBERS, braids, *found)
    moves = find_braid_moves(*braids, max_move_steps)
    if moves is None:
        return TransverseLinkComparison('undecided', TransverseLinkReason.NO_DIFFERENCE, braids, *found)
    order = _order_along(braids[0], moves)
    if order not in orders:
        raise RuntimeError(f"compare_transverse_links has a bug: braid moves from {braids[0]} to {braids[1]} give the "
                           f"order {order} of the components, and only {orders} fit the numbers")
    return TransverseLinkComparison('same', TransverseLinkReason.BRAID_MOVES, braids, *found, order, moves)
