"""Transverse knots in the standard contact R^3, given by braids.

A braid on n strands is written as a word of nonzero integers, read from left to right: k is the generator sigma_k and
-k its inverse, for k = 1, ..., n - 1. Braids run from left to right with strand 1 on top, and in sigma_1 the top strand
passes over the second one (NT, Section 2.2). The writhe w is the sum of the signs of the letters.

The closure of a braid is a transverse link. Two braids give the same one if and only if conjugations, positive
stabilizations (B on n strands goes to B sigma_n on n + 1 strands) and their inverses lead from one to the other (the
transverse Markov theorem: NT, Proposition 4; Ng, Definition 1.1). Its self-linking number is sl = w - n (Ng, Definition
1.3). The transverse stabilization goes from B to B sigma_n^(-1) (NT, Proposition 3) and lowers sl by 2.

The augmentation number of a transverse knot, for a prime p and nonzero l and m in F_p, is the number of ring maps from
the hat version of its degree 0 transverse homology to F_p that send lambda to l and mu to m (Ng, Definition 5.4). Two
transverse knots with different numbers for some p, l and m are not transversely isotopic (Ng, Proposition 5.5). Equal
numbers prove nothing. A transverse knot and its transverse mirror always have the same numbers (Ng, Proposition 4.6 and
p. 29), so the numbers can never tell them apart. The relations and the count are in algebra/transverse_homology.py.

same_braid decides whether two words are the same braid, and braid_conjugacy whether two braids are conjugate, by the
search in algebra/braid_conjugacy.py. Conjugate braids have the same transverse closure. Braids that are not conjugate
can have the same one too, because of the positive stabilizations.

find_braid_moves looks for a chain of conjugations, positive stabilizations and their inverses from one braid to
another, by the search in algebra/braid_moves.py, and check_braid_moves replays a chain. The search is not complete, so
it proves nothing if it finds no chain.

compare_closed_3_braids decides whether two transverse knots with the same sl are the same, for the closures of braids
on at most 3 strands. It uses the classification of closed 3-braids by Birman and Menasco (BM2, Theorems 1 and 3) and
the symbols in algebra/three_braids.py. It can tell some transverse knots from their transverse mirrors.

compare_transverse_knots compares two transverse knots by sl, by a conjugation of their braids, by the augmentation
numbers, by a chain of braid moves and, for braids on at most 3 strands, by this classification. Its answer is 'same',
'different' or 'undecided', and 'undecided' does not mean that the knots are the same.

decide_stabilization tries to decide whether a transverse knot is a transverse stabilization. 'yes' comes with a chain
of braid moves to a braid B sigma_n^(-1), with B on n strands. 'no' comes with an augmentation number that is not 0 at a
mu other than -1. A stabilized transverse knot has none (Ng, footnote 4 on p. 29): on the closure of B sigma_n^(-1) one
of the relations is -1 - mu = 0, so a ring map to F_p must send mu to -1. Section 2.9 of docs/code_explanation.md has
the proof. 'undecided' proves nothing.

The positive transverse pushoff of an oriented Legendrian knot in R^3 has sl = tb - rot (Etnyre, Lemma 2.22). Legendrian
isotopies and negative stabilizations of the Legendrian knot keep it, and a positive stabilization is a transverse
stabilization of it (NT, Proposition 3 and Table 1). So two oriented Legendrian knots are different if their pushoffs
are. If the pushoffs are the same, the Legendrian knots become Legendrian isotopic after enough negative stabilizations
(NT, p. 6), and need not be Legendrian isotopic themselves. The orientation counts: the reverse of a Legendrian knot has
the opposite rot and can have other numbers. transverse_pushoff reads a braid of the pushoff off a grid.

A Braid can have a link as its closure, also in same_braid, braid_conjugacy, find_braid_moves and check_braid_moves. The
other functions here for pushoffs, augmentation numbers, closed 3-braids, comparisons and stabilizations are for knots,
and refuse a link. transverse_links.py has pushoffs, augmentation numbers and comparisons for links.

Sources:

- Ng: L. Ng, "Combinatorial knot contact homology and transverse knots", arXiv:1010.0451v2 (Adv. Math. 227 (2011),
  2189-2219).
- NT: L. Ng and D. Thurston, "Grid diagrams, braids, and contact geometry", arXiv:0812.3665v2.
- Etnyre: J. Etnyre, "Legendrian and transversal knots", arXiv:math/0306256v2.
- BM: J. Birman and W. Menasco, "A note on transversal knots which are closed 3-braids", arXiv:math/0703669v3.
- BM2: J. Birman and W. Menasco, "A note on closed 3-braids", arXiv:0802.1072v2.
"""
from __future__ import annotations

from collections.abc import Sequence
from dataclasses import dataclass, replace
from enum import Enum
from itertools import product
from typing import Literal

from sympy import isprime

from .algebra.braid_conjugacy import _LimitReachedError, _Steps, find_conjugation, normal_form
from .algebra.braid_moves import (
    Step,
    _backwards,
    _joined,
    find_stabilization,
    find_steps,
    power_word,
    swap_steps,
)
from .algebra.three_braids import FlypeForm, XuSymbol, flype_forms, xu_symbol
from .algebra.transverse_homology import StepLimitError, TransverseHomology
from .algebra.transverse_link_homology import crossing_signs, strand_components
from .grid_diagrams import GridDiagram
from .grid_equivalence import reduce_grid
from .grid_moves import XO
from .knot_diagrams import knot_grid
from .plat_diagram import PlatDiagram

MAX_STEPS = 5_000_000    # the default of max_steps
MAX_CONJUGACY_STEPS = 100_000    # the default of max_steps of braid_conjugacy, and of max_conjugacy_steps
MAX_MOVE_STEPS = 100_000    # the default of max_steps of find_braid_moves


@dataclass(frozen=True)
class Braid:
    """A braid on n_strands strands, given by a word as in the module docstring. The word may be given as any sequence
    and is stored as a tuple. Two Braids are equal if the words are, which is less than being the same braid (see
    same_braid).

    The components of the closure are numbered from 0 by their first strands, counted from the top at the left edge:
    component 0 has strand 1, component 1 the first strand that is not in component 0, and so on.

    Raises TypeError for a number of strands or a letter that is not an integer, and ValueError if there is no strand or
    if a letter is 0 or has no strand to act on.

    >>> trefoil = Braid(2, (1, 1, 1))
    >>> trefoil.writhe, trefoil.self_linking, trefoil.n_components
    (3, 1, 1)
    >>> link = Braid(3, (1, -2, 1, -2, 1))
    >>> link.strand_components, link.self_linking_numbers, link.linking_number(0, 1)
    ((0, 1, 1), (-1, -1), 0)
    """
    n_strands: int
    word: tuple[int, ...] = ()

    def __post_init__(self) -> None:
        object.__setattr__(self, 'word', tuple(self.word))
        for name, number in (('The number of strands', self.n_strands), *(('A letter', k) for k in self.word)):
            if not isinstance(number, int) or isinstance(number, bool):
                raise TypeError(f"{name} of a braid must be an integer, not {number!r}")
        if self.n_strands < 1:
            raise ValueError(f"A braid has at least 1 strand, not {self.n_strands}")
        for k in self.word:
            if not 0 < abs(k) < self.n_strands:
                raise ValueError(f"The letters of a braid on {self.n_strands} strands are nonzero and at most "
                                 f"{self.n_strands - 1} in absolute value, so {k} is not one")

    @property
    def writhe(self) -> int:
        """The sum of the signs of the letters."""
        return sum(1 if k > 0 else -1 for k in self.word)

    @property
    def self_linking(self) -> int:
        """The self-linking number of the closure, w - n (Ng, Definition 1.3)."""
        return self.writhe - self.n_strands

    @property
    def strand_components(self) -> tuple[int, ...]:
        """The component of the closure that each strand belongs to, for the strands from the top at the left edge."""
        return tuple(strand_components(self.n_strands, self.word))

    @property
    def n_components(self) -> int:
        """The number of components of the closure."""
        return max(self.strand_components) + 1

    @property
    def self_linking_numbers(self) -> tuple[int, ...]:
        """The self-linking number of each component of the closure. A component alone is the closure of the braid of
        its strands, so this is the sum of the signs of its crossings with itself minus the number of its strands (Ng,
        Definition 1.3). self_linking is the sum of these numbers and of twice the linking numbers of all pairs."""
        components, signs = self.strand_components, crossing_signs(self.n_strands, self.word)
        return tuple(signs[c][c] - components.count(c) for c in range(len(signs)))

    def linking_number(self, a: int, b: int) -> int:
        """The linking number of two different components of the closure: half the sum of the signs of their crossings
        with each other. Raises ValueError if a and b are not the numbers of two components."""
        signs = crossing_signs(self.n_strands, self.word)
        if a == b or not {a, b} <= set(range(len(signs))):
            raise ValueError(f"The linking number is that of two different components, numbered from 0 to "
                             f"{len(signs) - 1}, and not of {a} and {b}")
        return signs[a][b] // 2

    def mirror(self) -> Braid:
        """The word in reverse order. Its closure is the transverse mirror (Ng, Definition 4.5)."""
        return Braid(self.n_strands, self.word[::-1])

    def shortened(self) -> Braid:
        """A braid of the same transverse link whose word is at most as long, found by these steps while one applies:

        - remove k and -k, if every letter between them, on one of the two ways around the cyclic word, commutes with
          them (letters commute if they differ by at least 2 in absolute value);
        - undo a positive stabilization, if n - 1 occurs exactly once and -(n - 1) does not;
        - the same with 1 in place of n - 1. Conjugation with the half twist sends sigma_i to sigma_(n - i), which
          exchanges the two ends. The other letters go down by 1 in absolute value.

        Negative stabilizations are never undone, since that changes the transverse link. A shorter braid of the same
        transverse link can exist. The first strands of the components can change, so the result can number the
        components of a link in another way.

        >>> Braid(4, (3, 1, 2, -1, 1, 1, 1, -3, 3)).shortened()
        Braid(n_strands=2, word=(1, 1, 1))
        """
        n, word = self.n_strands, self.word
        while True:
            pair = _cancelling_pair(word)
            if pair is not None:
                word = tuple(k for place, k in enumerate(word) if place not in pair)
            elif _only_once(word, n - 1):
                word = _without(word, n - 1)
                n -= 1
            elif _only_once(word, 1):
                word = tuple(k - 1 if k > 0 else k + 1 for k in _without(word, 1))
                n -= 1
            else:
                return Braid(n, word)


def _check_braid(braid: Braid) -> None:
    """Raise TypeError for anything but a Braid."""
    if not isinstance(braid, Braid):
        raise TypeError(f"Expected a Braid, not {type(braid).__name__}: make one with Braid(n_strands, word)")


def _check_knot(braid: Braid) -> None:
    """Raise TypeError or ValueError for anything but a Braid whose closure is a knot."""
    _check_braid(braid)
    if braid.n_components != 1:
        raise ValueError(f"The closure of the braid has {braid.n_components} components, and only knots are supported")


# ---- equal and conjugate braids ----

def same_braid(first: Braid, second: Braid) -> bool:
    """Whether two Braids are the same braid: they have as many strands, and the relations of the braid group lead from
    one word to the other. This is decided by the normal form in algebra/braid_conjugacy.py. == compares the words only.

    Raises TypeError for anything but two Braids.

    >>> same_braid(Braid(3, (1, 2, 1)), Braid(3, (2, 1, 2))), Braid(3, (1, 2, 1)) == Braid(3, (2, 1, 2))
    (True, False)
    """
    for braid in (first, second):
        _check_braid(braid)
    return normal_form(first.n_strands, first.word) == normal_form(second.n_strands, second.word)


@dataclass(frozen=True)
class BraidConjugacy:
    """The answer of braid_conjugacy."""
    verdict: Literal['conjugate', 'not conjugate', 'undecided']
    first: Braid
    second: Braid
    by: Braid | None = None    # for 'conjugate', a braid with by^(-1) first by = second


def _conjugated_by(braid: Braid, by: Braid) -> Braid:
    """The word by^(-1) braid by."""
    return Braid(braid.n_strands, (*(-k for k in reversed(by.word)), *braid.word, *by.word))


def braid_conjugacy(first: Braid, second: Braid, max_steps: int = MAX_CONJUGACY_STEPS) -> BraidConjugacy:
    """Decide whether two braids are conjugate, that is, whether by^(-1) first by = second for some braid by. The
    closures may be links.

    - 'conjugate' comes with such a braid by. It is checked before it is returned. Conjugate braids have the same
      transverse closure (NT, Proposition 4).
    - 'not conjugate' says nothing about the closures: positive stabilizations can still lead from one braid to the
      other, and then their transverse closures are the same.
    - 'undecided' means that the search reached max_steps.

    The braids are compared by their ultra summit sets (algebra/braid_conjugacy.py). Exchanging them gives the same
    verdict. The word of by need not be a shortest one.

    :param max_steps: the most steps for each of up to four searches: one for an element of each ultra summit set and,
        from each of the two braids, one for the rest of its set. A step is a cycling, a decycling or a canonical factor
        looked at, and not a time

    Raises TypeError for anything but two Braids and an integer, and ValueError for different numbers of strands and for
    a max_steps below 1.

    >>> first, second = Braid(3, (1, 1, 2, -1)), Braid(3, (1, 2))
    >>> result = braid_conjugacy(first, second)
    >>> result.verdict, result.by
    ('conjugate', Braid(n_strands=3, word=(1,)))
    >>> back = [-k for k in reversed(result.by.word)]
    >>> same_braid(Braid(3, (*back, *first.word, *result.by.word)), second)    # a check of the answer
    True
    """
    for braid in (first, second):
        _check_braid(braid)
    _check_steps(max_steps)
    if first.n_strands != second.n_strands:
        raise ValueError(f"Only braids on the same number of strands can be conjugate, and these have "
                         f"{first.n_strands} and {second.n_strands}")
    if first.writhe != second.writhe:
        return BraidConjugacy('not conjugate', first, second)
    outcome, found = find_conjugation(normal_form(first.n_strands, first.word),
                                      normal_form(second.n_strands, second.word), max_steps)
    if found is None:
        return BraidConjugacy('undecided' if outcome == 'limit' else 'not conjugate', first, second)
    by = Braid(first.n_strands, found.with_central_power_removed().word())
    if not same_braid(_conjugated_by(first, by), second):
        raise RuntimeError(f"braid_conjugacy has a bug: {by} does not conjugate {first} to {second}")
    return BraidConjugacy('conjugate', first, second, by)


# ---- braid moves ----

@dataclass(frozen=True)
class BraidMove:
    """One step of a chain of braids that all have the same transverse closure (NT, Proposition 4), as find_braid_moves
    returns it and check_braid_moves checks it."""
    kind: Literal['conjugation', 'stabilization', 'destabilization']
    braid: Braid    # after the step
    by: Braid | None = None    # for a conjugation, a braid with by^(-1) before by = after


def _is_stabilization(smaller: Braid, larger: Braid) -> bool:
    """Whether the second braid is B sigma_n on n + 1 strands, for the first braid B on n strands."""
    n = smaller.n_strands
    return larger.n_strands == n + 1 and same_braid(Braid(n + 1, (*smaller.word, n)), larger)


def _is_right(before: Braid, move: BraidMove) -> bool:
    """Whether a step leads from the braid before it to its own braid."""
    if move.kind == 'conjugation':
        return (move.by is not None and move.by.n_strands == before.n_strands
                and same_braid(_conjugated_by(before, move.by), move.braid))
    if move.by is not None:
        return False
    if move.kind == 'stabilization':
        return _is_stabilization(before, move.braid)
    return move.kind == 'destabilization' and _is_stabilization(move.braid, before)


def check_braid_moves(first: Braid, second: Braid, moves: Sequence[BraidMove]) -> bool:
    """Check a chain of steps from one braid to another, step by step and without a search. If it is right, the two
    braids have the same transverse closure, which can be a link (NT, Proposition 4 and p. 1).

    - A conjugation needs a braid by on as many strands with by^(-1) before by = after.
    - A stabilization from a braid B on n strands leads to B sigma_n on n + 1 strands.
    - A destabilization is a stabilization the other way round.

    Braids are compared by same_braid, and not by their words. The last braid must be the same braid as second. An empty
    chain is right if first and second are the same braid. Anything else gives False.

    Raises TypeError if first or second is not a Braid, if moves is not a sequence of BraidMoves, or if the braid or the
    by of one of them is of another type.

    >>> first, second = Braid(3, (1, 2, 2, 2, -1, 2)), Braid(2, (1, 1, 1))
    >>> moves = [BraidMove('conjugation', Braid(3, (1, 1, 1, 2)), by=Braid(3, (-2,))),
    ...          BraidMove('destabilization', second)]
    >>> check_braid_moves(first, second, moves), check_braid_moves(first, second, moves[1:])
    (True, False)
    """
    if not isinstance(moves, Sequence):
        raise TypeError(f"moves must be a sequence of BraidMoves, not {type(moves).__name__}")
    for move in moves:
        if not isinstance(move, BraidMove):
            raise TypeError(f"Expected a BraidMove, not {type(move).__name__}")
    for braid in (first, second, *(move.braid for move in moves), *(move.by for move in moves if move.by is not None)):
        _check_braid(braid)
    here = first
    for move in moves:
        if not _is_right(here, move):
            return False
        here = move.braid
    return same_braid(here, second)


def find_braid_moves(first: Braid, second: Braid, max_steps: int = MAX_MOVE_STEPS) -> tuple[BraidMove, ...] | None:
    """Look for a chain of conjugations, positive stabilizations and destabilizations from one braid to another. Then
    both have the same transverse closure, which can be a link (NT, Proposition 4 and p. 1).

    None means only that no chain was found. It does not mean that the closures are different. If the self-linking
    numbers or the numbers of components differ, there is no chain and no search.

    The search is that of algebra/braid_moves.py. It goes through conjugacy classes from both braids at once, by
    destabilizations and by a move that contains the exchange moves (NT, p. 5). The number of strands goes up only
    inside this move, by 1. Exchanging the two braids does not change whether a chain is found, but can change the
    chain.

    check_braid_moves has accepted every chain that is returned. Neighbouring conjugations are put together, and an
    empty chain means that the two are the same braid.

    :param max_steps: the most steps for each of the two braids. A step is a cycling, a decycling, a canonical factor
        looked at, a new word or a word that leads to a class, and not a time

    Raises TypeError for anything but two Braids and an integer, and ValueError for a max_steps below 1.

    >>> first, second = Braid(3, (1, 2, 2, 2, -1, 2)), Braid(2, (1, 1, 1))
    >>> moves = find_braid_moves(first, second)
    >>> [(move.kind, move.braid) for move in moves]
    [('conjugation', Braid(n_strands=3, word=(1, 1, 1, 2))), ('destabilization', Braid(n_strands=2, word=(1, 1, 1)))]
    >>> check_braid_moves(first, second, moves)
    True
    """
    for braid in (first, second):
        _check_braid(braid)
    _check_steps(max_steps)
    if (first.self_linking, first.n_components) != (second.self_linking, second.n_components):
        return None
    steps = find_steps((first.n_strands, first.word), (second.n_strands, second.word), max_steps)
    return None if steps is None else _checked_moves(first, second, steps, 'find_braid_moves')


def _checked_moves(first: Braid, second: Braid, steps: Sequence[Step], function: str) -> tuple[BraidMove, ...]:
    """The steps as BraidMoves, or RuntimeError with the name of the function that made them if they are wrong."""
    moves = tuple(BraidMove(step.kind, Braid(step.n_strands, step.word),
                            None if step.by is None else Braid(step.n_strands, step.by)) for step in steps)
    if not check_braid_moves(first, second, moves):
        raise RuntimeError(f"{function} has a bug: {moves} do not lead from {first} to {second}")
    return moves


# ---- closed 3-braids ----

class ThreeBraidReason(Enum):
    """What the answer of compare_closed_3_braids rests on."""
    CONJUGATE = 'the braids are conjugate on 3 strands'
    POSITIVE_FLYPE = 'a positive flype joins the braids'
    NEGATIVE_FLYPE = 'a negative flype joins the braids, and no positive one'
    KNOT_TYPES = 'the oriented knot types are different'
    LIMIT = 'a search reached max_steps'


@dataclass(frozen=True)
class Flype:
    """A flype from the class of one braid on 3 strands to that of another. For form = (u, v, w, e) it leads from
    F(u, v, w, e) = sigma_1^u sigma_2^v sigma_1^w sigma_2^e to F(w, v, u, e)."""
    form: FlypeForm
    first_by: Braid    # first_by^(-1) first first_by = F(u, v, w, e)
    second_by: Braid    # second_by^(-1) second second_by = F(w, v, u, e)


@dataclass(frozen=True)
class ClosedThreeBraids:
    """The answer of compare_closed_3_braids."""
    verdict: Literal['same', 'different', 'undecided']
    reason: ThreeBraidReason
    first: Braid    # on 3 strands, after positive stabilizations if the given braid has fewer
    second: Braid
    symbols: tuple[XuSymbol, XuSymbol] | None = None    # of first and second. None if max_steps was reached before
    flype: Flype | None = None    # for POSITIVE_FLYPE and NEGATIVE_FLYPE
    moves: tuple[BraidMove, ...] | None = None    # for 'same', from the given first braid to the given second one


def _stabilizations(braid: Braid) -> list[Step]:
    """The positive stabilizations that lead from a braid on at most 3 strands to one on 3."""
    return [Step('stabilization', n, (*braid.word, *range(braid.n_strands, n))) for n in range(braid.n_strands + 1, 4)]


def _on_3_strands(braid: Braid) -> Braid:
    """The braid after these stabilizations."""
    return Braid(3, (*braid.word, *range(braid.n_strands, 3)))


def _flype_chain(flype: Flype, second: Braid) -> list[Step]:
    """The steps from the first braid of a positive flype to the second one, both on 3 strands. The flype is the swap of
    algebra/braid_moves.py from F(u, v, w, 1) to sigma_1^u sigma_2 sigma_1^w sigma_2^v, which is conjugate to
    F(w, v, u, 1)."""
    u, v, w, _ = flype.form
    a, b = power_word(1, u), power_word(1, w)
    back = tuple(-k for k in reversed(flype.second_by.word))
    return [Step('conjugation', 3, flype.form.word(), flype.first_by.word), *swap_steps(3, a, v, b),
            Step('conjugation', 3, flype.form.exchanged().word(), (*a, 2)), Step('conjugation', 3, second.word, back)]


def _leading_forms(braids: tuple[Braid, Braid], symbols: tuple[XuSymbol, XuSymbol], max_steps: int
                   ) -> tuple[tuple[FlypeForm, ...], list[FlypeForm]]:
    """All flype forms of the first of two braids on 3 strands that are not conjugate, and those of them whose flypes
    lead to the class of the second one. Raises _LimitReachedError.

    If there is one, the two are the only classes of 3-braids of their link type (BM2, Theorem 1). The flypes of the
    forms of each class then lead to the other, so exchanging u and w in the forms of one gives exactly those of the
    other. RuntimeError if not, which would be a bug."""
    forms = [flype_forms(braid.word, _Steps(max_steps)) for braid in braids]
    leading = [[form for form in own if xu_symbol(form.exchanged().word(), _Steps(max_steps)) == symbol]
               for own, symbol in zip(forms, symbols[::-1], strict=True)]
    if any(leading) and sorted(form.exchanged() for form in forms[0]) != sorted(forms[1]):
        raise RuntimeError(f"compare_closed_3_braids has a bug: a flype joins {braids[0]} and {braids[1]}, but their "
                           f"flype forms {forms[0]} and {forms[1]} do not correspond")
    return forms[0], leading[0]


def compare_closed_3_braids(first: Braid, second: Braid, max_steps: int = MAX_CONJUGACY_STEPS) -> ClosedThreeBraids:
    """Decide whether two transverse knots with the same self-linking number are transversely isotopic, for the closures
    of braids on at most 3 strands.

    Positive stabilizations keep the transverse knot (NT, Proposition 4). So both braids are taken on 3 strands. With
    F(u, v, w, e) = sigma_1^u sigma_2^v sigma_1^w sigma_2^e the first of these that holds is the answer:

    - CONJUGATE, 'same': the braids are conjugate.
    - POSITIVE_FLYPE, 'same': they are conjugate to F(u, v, w, 1) and F(w, v, u, 1). A positive flype is a transverse
      isotopy (BM2, p. 3).
    - NEGATIVE_FLYPE, 'different': they are conjugate to F(u, v, w, -1) and F(w, v, u, -1), and no positive flype leads
      to another class. The knots have the same type, but are different transverse knots (BM2, Theorem 3, and BM,
      Theorem 3). Each is the transverse mirror of the other (Ng, p. 25).
    - KNOT_TYPES, 'different': none of these. A link type of braid index 3 has at most two classes of 3-braids, and if
      there are two, a flype joins them (BM2, Theorem 1). So the oriented knot types are different if one of them has
      braid index 3. Otherwise the braids are conjugate to sigma_1^k sigma_2 and sigma_1^(k + 2) sigma_2^(-1), since the
      exponent sums are equal. The closures are the torus knots (2, k) and (2, k + 2), with determinants |k| and
      |k + 2|. These are equal only for k = -1, and then the braids are conjugate. A knot and its reverse can have
      different types here.
    - LIMIT, 'undecided': a search reached max_steps.

    The flypes are found by the symbols of the conjugacy classes and Table II of BM2 (algebra/three_braids.py). The
    conjugating braids in flype and the chain in moves are checked before they are returned: check_braid_moves(first,
    second, moves) checks the chain again. Exchanging the braids gives the same verdict and reason.

    :param max_steps: the most steps for each search: those of braid_conjugacy, and those for the symbol and for the
        flype forms of a braid. A step is a cycling, a decycling or a canonical factor looked at, and not a time

    Raises TypeError for anything but two Braids and an integer, and ValueError for a braid on more than 3 strands, for
    links, for different self-linking numbers and for a max_steps below 1.

    >>> first, second = Braid(3, (1, 1, 1, -2, -2, 1, 1, -2)), Braid(3, (1, 1, -2, -2, 1, 1, 1, -2))
    >>> answer = compare_closed_3_braids(first, second)    # BM2, Table III, the first row
    >>> answer.verdict, answer.reason.name, tuple(answer.flype.form)
    ('different', 'NEGATIVE_FLYPE', (3, -2, 2, -1))
    >>> compare_closed_3_braids(Braid(1), Braid(3, (1, 1, 1, -2))).reason.name    # the unknot and a trefoil
    'KNOT_TYPES'
    """
    for braid in (first, second):
        _check_knot(braid)
        if braid.n_strands > 3:
            raise ValueError(f"Only braids on at most 3 strands are supported, and this one has {braid.n_strands}")
    _check_steps(max_steps)
    if first.self_linking != second.self_linking:
        raise ValueError(f"The self-linking numbers {first.self_linking} and {second.self_linking} differ, so the "
                         f"transverse knots are different")
    braids = _on_3_strands(first), _on_3_strands(second)
    limit = ClosedThreeBraids('undecided', ThreeBraidReason.LIMIT, *braids)
    conjugacy = braid_conjugacy(*braids, max_steps)
    try:
        symbols = xu_symbol(braids[0].word, _Steps(max_steps)), xu_symbol(braids[1].word, _Steps(max_steps))
    except _LimitReachedError:
        return limit
    limit = replace(limit, symbols=symbols)
    if conjugacy.verdict == 'undecided':
        return limit
    if (conjugacy.verdict == 'conjugate') != (symbols[0] == symbols[1]):
        raise RuntimeError(f"compare_closed_3_braids has a bug: {braids[0]} and {braids[1]} are {conjugacy.verdict}, "
                           f"but have the symbols {symbols[0]} and {symbols[1]}")

    def same(reason: ThreeBraidReason, between: list[Step], flype: Flype | None = None) -> ClosedThreeBraids:
        """The answer 'same' with a chain, for the steps between the two braids on 3 strands."""
        down = _backwards(second.n_strands, second.word, _stabilizations(second))
        chain = [] if same_braid(first, second) else _joined([*_stabilizations(first), *between, *down])
        moves = _checked_moves(first, second, chain, 'compare_closed_3_braids')
        return ClosedThreeBraids('same', reason, *braids, symbols, flype, moves)

    if conjugacy.by is not None:
        return same(ThreeBraidReason.CONJUGATE, [Step('conjugation', 3, braids[1].word, conjugacy.by.word)])
    try:
        forms, leading = _leading_forms(braids, symbols, max_steps)
    except _LimitReachedError:
        return limit
    if not leading:
        return ClosedThreeBraids('different', ThreeBraidReason.KNOT_TYPES, *braids, symbols)
    # A shortest one, by a rule that gives the same flype for both orders of the braids
    form = min([form for form in leading if form.e == 1] or leading,
               key=lambda form: (len(form.word()), min(form, form.exchanged())))
    if form.e == -1 and any(e == 1 or u == 1 or w == 1 or v == 2 for u, v, w, e in forms):
        raise RuntimeError(f"compare_closed_3_braids has a bug: only negative flypes join {braids[0]} and {braids[1]}, "
                           f"but the class of the first one admits a positive flype by its forms {forms}")
    ways = [braid_conjugacy(braid, Braid(3, end.word()), max_steps)
            for braid, end in zip(braids, (form, form.exchanged()), strict=True)]
    if any(way.verdict == 'undecided' for way in ways):
        return limit
    if ways[0].by is None or ways[1].by is None:
        raise RuntimeError(f"compare_closed_3_braids has a bug: {braids[0]} and {braids[1]} have the symbols of the "
                           f"two braids of the flype {form}, but are not conjugate to them")
    flype = Flype(form, ways[0].by, ways[1].by)
    if form.e == 1:
        return same(ThreeBraidReason.POSITIVE_FLYPE, _flype_chain(flype, braids[1]), flype)
    return ClosedThreeBraids('different', ThreeBraidReason.NEGATIVE_FLYPE, *braids, symbols, flype)


# ---- shorter words ----

def _cancelling_pair(word: tuple[int, ...]) -> tuple[int, int] | None:
    """The places of two inverse letters of a cyclic word such that all letters from the first on to the second, going
    around, commute with them. None if there are none."""
    for first, k in enumerate(word):
        for distance in range(1, len(word)):
            second = (first + distance) % len(word)
            if word[second] == -k:
                return first, second
            if abs(abs(word[second]) - abs(k)) < 2:
                break
    return None


def _only_once(word: tuple[int, ...], k: int) -> bool:
    """Whether the generator k > 0 occurs exactly once in a word and its inverse does not."""
    return word.count(k) == 1 and -k not in word


def _without(word: tuple[int, ...], k: int) -> tuple[int, ...]:
    """The word rotated so that its only letter k is the last one, without this letter."""
    place = word.index(k)
    return word[place + 1:] + word[:place]


# ---- Legendrian knots ----

def grid_braid_columns(grid: XO) -> tuple[int, tuple[tuple[int, ...], ...]]:
    """The number of strands of the braid of a grid of a knot or link, and the letters that each column gives, from the
    left. All letters one after the other are the word of the braid (NT, Section 2.4).

    X[c] and O[c] are the rows of the X and the O in a column, counted from the bottom and from 1. Columns go from X to
    O and rows from O to X, and the vertical segments pass over. A row that runs to the left is replaced by two pieces
    that run to the right under all columns: one from the O to the right edge and one from the left edge to the X.

    The heights of the strands are kept as a list from the top. At the left edge it holds the rows whose X is to the
    left of their O. In each column the strand at the height of the X moves to the height of the O and passes over the
    strands between them. Going down past the strand below it, from place i to place i + 1, it makes the letter i, and
    going up from place i + 1 to place i the letter -i.

    >>> grid_braid_columns(XO((1, 5, 4, 3, 2, 7, 6), (4, 2, 7, 1, 6, 5, 3)))    # NT, Figure 1
    (3, ((-2,), (1, 2), (), (2,), (), (1,), (1,)))
    """
    column_of_x, column_of_o = ({row: column for column, row in enumerate(rows)} for rows in grid)
    heights = [row for row in range(len(grid.X), 0, -1) if column_of_x[row] < column_of_o[row]]
    columns: list[tuple[int, ...]] = []
    for start, end in zip(*grid, strict=True):
        place = heights.index(start)    # counted from 0
        heights.pop(place)
        new_place = sum(height > end for height in heights)
        heights.insert(new_place, end)
        columns.append(tuple(range(place + 1, new_place + 1) if new_place > place else range(-place, -new_place)))
    return len(heights), tuple(columns)


def _grid_braid(grid: XO) -> Braid:
    """The braid of a grid (NT, Section 2.4). grid_braid_columns has the construction."""
    n_strands, columns = grid_braid_columns(grid)
    return Braid(n_strands, tuple(letter for column in columns for letter in column))


def _pushoff_braid(diagram: GridDiagram | PlatDiagram, grid: XO, max_grids: int) -> Braid:
    """The braid of the pushoff of a diagram, from the X and O of its grid. The grid of a plat is made smaller first."""
    if isinstance(diagram, PlatDiagram):
        grid = reduce_grid(grid, max_grids).grid
    return _grid_braid(grid)


def transverse_pushoff(diagram: GridDiagram | PlatDiagram, max_grids: int = 10_000) -> Braid:
    """A braid whose closure is the positive transverse pushoff of the oriented Legendrian knot of a grid or a plat.

    A GridDiagram is read as it stands, by the construction of NT, Section 2.4. A PlatDiagram is first turned into a
    grid of the same oriented Legendrian knot (PlatDiagram.to_grid), and this is made smaller (reduce_grid), as it is
    large. The word is not shortened (see Braid.shortened).

    The orientation counts, and a PlatDiagram orients its knot by a rule of its own. So the plat that
    PlatDiagram.from_grid makes of a grid can have the reverse of the knot of the grid, and then its pushoff can have
    another sl. Give orientation_flips=[True] to PlatDiagram or to from_grid for the other orientation. rot tells which
    one a diagram has, if it is not 0: pd.knots[0]['rot'] for a plat and grid.rot()[0] for a grid.

    :param max_grids: for a plat, the most grids of an exchange class that reduce_grid looks at

    Raises TypeError for anything but a GridDiagram or a PlatDiagram, and ValueError for a link and with 1-handles.

    >>> transverse_pushoff(GridDiagram.from_xo([1, 5, 4, 3, 2, 7, 6], [4, 2, 7, 1, 6, 5, 3]))    # NT, Figures 1 and 5
    Braid(n_strands=3, word=(-2, 1, 2, 2, 1, 1))
    """
    return _pushoff_braid(diagram, knot_grid(diagram), max_grids)


# ---- augmentation numbers ----

def _check_prime(p: int) -> None:
    if not isinstance(p, int) or isinstance(p, bool):
        raise TypeError(f"p must be an integer, not {p!r}")
    if not isprime(p):
        raise ValueError(f"p must be prime, not {p}")


def _check_steps(max_steps: int, name: str = 'max_steps') -> None:
    if not isinstance(max_steps, int) or isinstance(max_steps, bool):
        raise TypeError(f"{name} must be an integer, not {max_steps!r}")
    if max_steps < 1:
        raise ValueError(f"{name} must be at least 1, not {max_steps}")


def _check_nonzero(name: str, value: int, p: int) -> None:
    """Raise TypeError or ValueError unless a value is an integer that is not 0 mod p."""
    if not isinstance(value, int) or isinstance(value, bool):
        raise TypeError(f"{name} must be an integer, not {value!r}")
    if value % p == 0:
        raise ValueError(f"{name} must not be 0 mod p, but it is {value} and p = {p}")


def augmentation_number(braid: Braid, p: int, lam: int, mu: int, max_steps: int = MAX_STEPS) -> int:
    """The augmentation number of the closure of a braid over F_p at lambda = lam and mu = mu, for the hat version of
    transverse homology (module docstring). It is an invariant of the transverse knot (Ng, Theorem 1.4 (1)).

    This is not cobordisms.augmentation_number, which counts the augmentations of a Legendrian knot.

    :param lam: an integer that is not 0 mod p, and the same for mu
    :param max_steps: the most steps that may be used, which are products of terms of polynomials and not seconds. This
        includes the work for the relations

    Raises StepLimitError (algebra/transverse_homology.py) if the number is not found within max_steps, TypeError for
    anything but a Braid and integers, and ValueError if p is not prime, if lam or mu is 0 mod p, or if the closure of
    the braid is not a knot.

    >>> augmentation_number(Braid(4, (3, 3, -2, 3, 2, 1, 1, 2, -1)), 3, 2, 1)    # Ng, p. 31, m(7_2)
    0
    >>> augmentation_number(Braid(4, (3, 3, -2, 3, 2, -1, 2, 1, 1)), 3, 2, 1)
    5
    """
    _check_knot(braid)
    _check_prime(p)
    _check_steps(max_steps)
    _check_nonzero('lam', lam, p)
    _check_nonzero('mu', mu, p)
    return TransverseHomology(braid.n_strands, braid.word, p, max_steps).number(lam % p, mu % p)


def augmentation_numbers(braid: Braid, p: int, max_steps: int = MAX_STEPS) -> dict[tuple[int, int], int]:
    """The augmentation numbers {(lam, mu): number} over F_p for all lam and mu from 1 to p - 1, in this order, with the
    zeros. Every number has max_steps to itself, so there is an answer exactly if augmentation_number has one for each
    of them. Raises what augmentation_number raises.

    >>> augmentation_numbers(Braid(1), 3)    # Ng, Example 2.3: the unknot with sl = -1
    {(1, 1): 0, (1, 2): 0, (2, 1): 1, (2, 2): 0}
    """
    _check_knot(braid)
    _check_prime(p)
    _check_steps(max_steps)
    homology = TransverseHomology(braid.n_strands, braid.word, p, max_steps)
    return {(lam, mu): homology.number(lam, mu) for lam in range(1, p) for mu in range(1, p)}


# ---- comparing two transverse knots ----

class TransverseReason(Enum):
    """What the answer of compare_transverse_knots rests on."""
    SELF_LINKING = 'the self-linking numbers differ'
    CONJUGATE_BRAIDS = 'the shortened braids are conjugate'
    BRAID_MOVES = 'conjugations and positive stabilizations lead from one shortened braid to the other'
    AUGMENTATION_NUMBER = 'an augmentation number differs'
    NEGATIVE_FLYPE = 'closed 3-braids that a negative flype joins, and no positive one'
    KNOT_TYPES = 'closed 3-braids of different knot types'
    NO_DIFFERENCE = 'no difference was found, which does not mean that the transverse knots are the same'


@dataclass(frozen=True)
class TransverseComparison:
    """The answer of compare_transverse_knots and what it rests on."""
    verdict: Literal['same', 'different', 'undecided']
    reason: TransverseReason
    self_linking: tuple[int, int]    # of the first and of the second knot
    p: int | None = None    # for AUGMENTATION_NUMBER, where the numbers differ
    lam: int | None = None
    mu: int | None = None
    numbers: tuple[int, int] | None = None    # for AUGMENTATION_NUMBER, those of the first and of the second knot
    left_out: tuple[tuple[int, int, int], ...] = ()    # the (p, lam, mu) that max_steps left out before the end
    # The answer of braid_conjugacy for the shortened braids. None if it was not asked for, which is the case if the
    # self-linking numbers or the numbers of strands differ
    conjugacy: BraidConjugacy | None = None
    # For BRAID_MOVES, the chain from the first shortened braid to the second one
    moves: tuple[BraidMove, ...] | None = None
    # The answer of compare_closed_3_braids for the shortened braids. None if it was not asked for, which is the case if
    # an earlier step decides or if one of these braids has more than 3 strands
    three_braids: ClosedThreeBraids | None = None


# What an answer of compare_closed_3_braids that is not 'undecided' gives for compare_transverse_knots
_THREE_BRAID_REASONS = {ThreeBraidReason.CONJUGATE: TransverseReason.BRAID_MOVES,
                        ThreeBraidReason.POSITIVE_FLYPE: TransverseReason.BRAID_MOVES,
                        ThreeBraidReason.NEGATIVE_FLYPE: TransverseReason.NEGATIVE_FLYPE,
                        ThreeBraidReason.KNOT_TYPES: TransverseReason.KNOT_TYPES}


def _check_primes(primes: Sequence[int]) -> None:
    """Raise TypeError or ValueError unless primes is a sequence of different primes."""
    if not isinstance(primes, Sequence):
        raise TypeError(f"primes must be a sequence of primes, such as (2, 3), not {primes!r}")
    for p in primes:
        _check_prime(p)
    if len(set(primes)) != len(primes):
        raise ValueError(f"primes lists a prime twice: {primes}")


def _homology_or_none(braid: Braid, p: int, max_steps: int) -> TransverseHomology | None:
    """The transverse homology over F_p, or None if its relations alone reach max_steps."""
    try:
        return TransverseHomology(braid.n_strands, braid.word, p, max_steps)
    except StepLimitError:
        return None


def _number_or_none(homology: TransverseHomology | None, lam: int, mu: int) -> int | None:
    """The number of a knot, or None if it is not known."""
    if homology is None:
        return None
    try:
        return homology.number(lam, mu)
    except StepLimitError:
        return None


def _numbers_or_none(homologies: Sequence[TransverseHomology | None], lam: int, mu: int) -> tuple[int, int] | None:
    """The numbers of both knots, or None if one of them is not known."""
    first, second = homologies
    if first is None or second is None:
        return None
    try:
        return first.number(lam, mu), second.number(lam, mu)
    except StepLimitError:
        return None


def compare_transverse_knots(first: Braid | GridDiagram | PlatDiagram, second: Braid | GridDiagram | PlatDiagram,
                             primes: Sequence[int] = (2, 3), max_steps: int = MAX_STEPS,
                             max_conjugacy_steps: int = MAX_CONJUGACY_STEPS,
                             max_move_steps: int = MAX_MOVE_STEPS) -> TransverseComparison:
    """Try to decide whether two transverse knots are transversely isotopic. A Braid stands for its closure, and a
    GridDiagram or a PlatDiagram for the positive transverse pushoff of its oriented Legendrian knot
    (transverse_pushoff).

    The self-linking numbers are compared first. If they agree, both braids are shortened. If these have as many
    strands and are conjugate (braid_conjugacy), the knots are the same. Otherwise the augmentation numbers are compared
    for each p in primes, from the smallest on, and for lam and then mu from 1 to p - 1. The first difference ends the
    function. If there is none, a chain of conjugations, positive stabilizations and destabilizations from one shortened
    braid to the other is looked for (find_braid_moves). If one is found, the knots are the same. If none is found and
    both shortened braids have at most 3 strands, the classification of closed 3-braids decides
    (compare_closed_3_braids), unless it reaches max_conjugacy_steps.

    - 'same' means that the transverse knots are transversely isotopic. The reason is CONJUGATE_BRAIDS or BRAID_MOVES.
      The conjugating braid is conjugacy.by, for the shortened braids conjugacy.first and conjugacy.second. The chain is
      moves, and check_braid_moves(first.shortened(), second.shortened(), moves) checks it, for the braids or the
      pushoffs of the knots. If both knots are pushoffs, the oriented Legendrian knots become Legendrian isotopic after
      enough negative stabilizations of both (NT, p. 6). They need not be Legendrian isotopic themselves.
    - 'different' means that the transverse knots are different. If both are pushoffs, the oriented Legendrian knots are
      different too. The reasons SELF_LINKING and AUGMENTATION_NUMBER say nothing about the knot types. For
      NEGATIVE_FLYPE both knots have the same type, and for KNOT_TYPES their types as oriented knots are different.
      three_braids has the details for these two.
    - 'undecided' means that neither was shown. Braids that are not conjugate can still have the same transverse
      closure, and the search for a chain can miss one. So neither 'not conjugate' in conjugacy nor a search without a
      chain makes the knots 'different'. If both shortened braids have at most 3 strands, the answer is 'undecided' only
      if compare_closed_3_braids reaches its limit.

    A transverse knot and its transverse mirror always have the same sl and the same numbers (Ng, Proposition 4.6 and
    p. 29). So here they can be 'different' only by NEGATIVE_FLYPE or KNOT_TYPES, for shortened braids on at most 3
    strands. With more strands they are 'same' or 'undecided', also when they are different.

    The orientation of a Legendrian knot counts. A PlatDiagram orients its knot by a rule of its own, so a grid and the
    plat that PlatDiagram.from_grid makes of it can be 'different', because the plat has the reverse of the knot of the
    grid. Give orientation_flips=[True] to from_grid for the other orientation (see transverse_pushoff).

    If the number of one of the knots needs more than max_steps at some (p, lam, mu), this place decides nothing, and
    left_out of the result lists it. If the function ends with a difference, the places after it were not tried, so
    left_out has only those before it. Exchanging the two knots gives the same verdict, reason, p, lam, mu and left_out.

    :param max_steps: the most steps for each number of each knot (see augmentation_number)
    :param max_conjugacy_steps: the most steps for each search for a conjugation (see max_steps of braid_conjugacy) and
        for each search of compare_closed_3_braids
    :param max_move_steps: the most steps for each braid in the search for a chain (see max_steps of find_braid_moves).
        If there is a conjugation or a chain within these two limits, the answer is 'same' for all primes and max_steps

    Raises TypeError for objects of another type, ValueError for links and with 1-handles, and TypeError or ValueError
    for a p that is not prime or given twice and for a wrong max_steps, max_conjugacy_steps or max_move_steps.

    >>> first, second = Braid(4, (3, 3, -2, 3, 2, 1, 1, 2, -1)), Braid(4, (3, 3, -2, 3, 2, -1, 2, 1, 1))
    >>> result = compare_transverse_knots(first, second)    # Ng, p. 31, m(7_2)
    >>> result.verdict, result.self_linking, (result.p, result.lam, result.mu), result.numbers
    ('different', (1, 1), (3, 2, 1), (0, 5))
    >>> result = compare_transverse_knots(first, first.mirror())
    >>> result.verdict, result.reason.value, result.conjugacy.verdict
    ('same', 'the shortened braids are conjugate', 'conjugate')
    >>> first, second = Braid(3, (1, 2, 2, 2, -1, 2)), Braid(2, (1, 1, 1))
    >>> result = compare_transverse_knots(first, second)
    >>> result.verdict, result.reason.name, check_braid_moves(first.shortened(), second.shortened(), result.moves)
    ('same', 'BRAID_MOVES', True)
    >>> first = Braid(3, (1, 1, 1, -2, -2, 1, 1, -2))
    >>> result = compare_transverse_knots(first, first.mirror())    # BM2, Table III, the first row
    >>> result.verdict, result.reason.name, tuple(result.three_braids.flype.form)
    ('different', 'NEGATIVE_FLYPE', (3, -2, 2, -1))
    """
    _check_primes(primes)
    _check_steps(max_steps)
    _check_steps(max_conjugacy_steps, 'max_conjugacy_steps')
    _check_steps(max_move_steps, 'max_move_steps')
    braids = [knot if isinstance(knot, Braid) else transverse_pushoff(knot) for knot in (first, second)]
    for braid in braids:
        _check_knot(braid)
    self_linking = braids[0].self_linking, braids[1].self_linking
    if self_linking[0] != self_linking[1]:
        return TransverseComparison('different', TransverseReason.SELF_LINKING, self_linking)
    braids = [braid.shortened() for braid in braids]
    conjugacy = None
    if braids[0].n_strands == braids[1].n_strands:
        conjugacy = braid_conjugacy(braids[0], braids[1], max_conjugacy_steps)
        if conjugacy.verdict == 'conjugate':
            return TransverseComparison('same', TransverseReason.CONJUGATE_BRAIDS, self_linking, conjugacy=conjugacy)
    left_out: list[tuple[int, int, int]] = []
    for p in sorted(primes):
        homologies = [_homology_or_none(braid, p, max_steps) for braid in braids]
        for lam, mu in product(range(1, p), repeat=2):
            numbers = _numbers_or_none(homologies, lam, mu)
            if numbers is None:
                left_out.append((p, lam, mu))
            elif numbers[0] != numbers[1]:
                return TransverseComparison('different', TransverseReason.AUGMENTATION_NUMBER, self_linking, p, lam, mu,
                                            numbers, tuple(left_out), conjugacy)
    moves = find_braid_moves(braids[0], braids[1], max_move_steps)
    if moves is not None:
        return TransverseComparison('same', TransverseReason.BRAID_MOVES, self_linking, left_out=tuple(left_out),
                                    conjugacy=conjugacy, moves=moves)
    # Last, so that this step changes only an answer 'undecided'
    three_braids = None
    if max(braid.n_strands for braid in braids) <= 3:
        three_braids = compare_closed_3_braids(braids[0], braids[1], max_conjugacy_steps)
        if three_braids.verdict != 'undecided':
            return TransverseComparison(three_braids.verdict, _THREE_BRAID_REASONS[three_braids.reason], self_linking,
                                        left_out=tuple(left_out), conjugacy=conjugacy, moves=three_braids.moves,
                                        three_braids=three_braids)
    return TransverseComparison('undecided', TransverseReason.NO_DIFFERENCE, self_linking, left_out=tuple(left_out),
                                conjugacy=conjugacy, three_braids=three_braids)


# ---- transverse stabilizations ----

class StabilizationReason(Enum):
    """What the answer of decide_stabilization rests on."""
    BRAID_MOVES = 'conjugations and positive stabilizations lead to a braid with a negative stabilization at its end'
    AUGMENTATION_NUMBER = 'an augmentation number at a mu other than -1 is not 0'
    NOTHING_FOUND = 'neither moves nor such a number were found, which proves nothing'


@dataclass(frozen=True)
class StabilizationDecision:
    """The answer of decide_stabilization and what it rests on."""
    verdict: Literal['yes', 'no', 'undecided']
    reason: StabilizationReason
    braid: Braid    # the shortened braid of the transverse knot
    # For 'yes', a braid B on n strands, and the chain from the shortened braid to B sigma_n^(-1) on n + 1 strands
    smaller: Braid | None = None
    moves: tuple[BraidMove, ...] | None = None
    p: int | None = None    # for 'no', where the number is not 0
    lam: int | None = None
    mu: int | None = None
    number: int | None = None
    left_out: tuple[tuple[int, int, int], ...] = ()    # the (p, lam, mu) that max_steps left out before the end


def _negative_stabilization(smaller: Braid) -> Braid:
    """The braid B sigma_n^(-1) on n + 1 strands for a braid B on n strands."""
    return Braid(smaller.n_strands + 1, (*smaller.word, -smaller.n_strands))


def decide_stabilization(knot: Braid | GridDiagram | PlatDiagram, primes: Sequence[int] = (3, 5),
                         max_steps: int = MAX_STEPS, max_move_steps: int = MAX_MOVE_STEPS) -> StabilizationDecision:
    """Try to decide whether a transverse knot T is a transverse stabilization, that is, whether there is a transverse
    knot whose transverse stabilization is T. A Braid stands for its closure, and a GridDiagram or a PlatDiagram for the
    positive transverse pushoff of its oriented Legendrian knot (transverse_pushoff).

    The braid is shortened. Then a chain of conjugations, positive stabilizations and destabilizations from it to a
    braid B sigma_n^(-1) on n + 1 strands is looked for, where B is a word on the first n strands
    (algebra/braid_moves.py). If there is none, the augmentation numbers are computed for each p in primes, from the
    smallest on, and for lam from 1 to p - 1 and then mu from 1 to p - 2. The first number that is not 0 ends the
    function.

    - 'yes' means that T is the transverse stabilization of the closure of B, which is smaller. The moves keep T (NT,
      Proposition 4), and B sigma_n^(-1) is a negative stabilization, whose closure is the transverse stabilization of
      that of B (NT, Proposition 3; Ng, proof of Proposition 4.1). sl(B) = sl(T) + 2. moves is the chain, and
      check_braid_moves(braid, Braid(n + 1, (*smaller.word, -n)), moves) checks it. This is one such knot, and the
      answer does not say that it is the only one.
    - 'no' means that T is not a transverse stabilization. All augmentation numbers of a stabilized transverse knot at a
      mu other than -1 are 0 (Ng, footnote 4 on p. 29), and the one at p, lam and mu is not. The reason: on the closure
      of B sigma_n^(-1), one relation of the hat version is -1 - mu = 0, so a ring map to F_p must send mu to -1.
      Section 2.9 of docs/code_explanation.md has the proof.
    - 'undecided' proves nothing: not that T is a stabilization, and not that it is not one. The search for a chain is
      not complete, and all numbers at mu != -1 for the given primes can be 0 for a knot that is not a stabilization.
      Braid(2, (1, 1, 1)) over F_3 is an example.

    For a Legendrian knot the answer is about its pushoff. A positive Legendrian stabilization becomes the transverse
    stabilization of the pushoff, and a negative one does not change it (NT, Proposition 3 and p. 6). So 'no' shows that
    the oriented Legendrian knot is not a positive stabilization. It can still be a negative one. 'yes' does not say
    that the Legendrian knot itself is a stabilization. The orientation counts (see transverse_pushoff).

    If a number needs more than max_steps at some (p, lam, mu), this place decides nothing, and left_out of the result
    lists it. If the function ends with a number that is not 0, left_out has only the places before it.

    :param primes: different odd primes. In F_2 the only mu is 1 = -1, so 2 cannot give a 'no'. For primes=() the answer
        is 'yes' or 'undecided'
    :param max_steps: the most steps for each number (see augmentation_number)
    :param max_move_steps: the most steps of the search for a chain, counted as for one braid in find_braid_moves. If it
        reaches them, the numbers are tried. A chain that the shortened word shows by itself needs none

    Raises TypeError for an object of another type, ValueError for a link and with 1-handles, and TypeError or
    ValueError for a p that is 2, not prime or given twice and for a wrong max_steps or max_move_steps.

    >>> knot = Braid(4, (1, 1, -2, -3, 1))
    >>> result = decide_stabilization(knot)
    >>> result.verdict, result.smaller, len(result.moves)
    ('yes', Braid(n_strands=3, word=(1, 1, 1, -2)), 1)
    >>> check_braid_moves(result.braid, Braid(4, (*result.smaller.word, -3)), result.moves)
    True
    >>> result = decide_stabilization(Braid(2, (1, 1, 1)))
    >>> result.verdict, (result.p, result.lam, result.mu), result.number
    ('no', (5, 1, 2), 1)
    >>> decide_stabilization(Braid(2, (1, 1, 1)), primes=(3,)).verdict
    'undecided'
    """
    _check_primes(primes)
    if 2 in primes:
        raise ValueError("primes must not have 2: the numbers that decide are those at a mu other than -1, and in F_2 "
                         "the only mu is 1 = -1")
    _check_steps(max_steps)
    _check_steps(max_move_steps, 'max_move_steps')
    given = knot if isinstance(knot, Braid) else transverse_pushoff(knot)
    _check_knot(given)
    braid = given.shortened()
    found = find_stabilization(braid.n_strands, braid.word, max_move_steps)
    if found is not None:
        steps, word = found
        smaller = Braid((steps[-1].n_strands if steps else braid.n_strands) - 1, word)
        moves = _checked_moves(braid, _negative_stabilization(smaller), steps, 'decide_stabilization')
        return StabilizationDecision('yes', StabilizationReason.BRAID_MOVES, braid, smaller, moves)
    left_out: list[tuple[int, int, int]] = []
    for p in sorted(primes):
        homology = _homology_or_none(braid, p, max_steps)
        for lam, mu in product(range(1, p), range(1, p - 1)):    # mu = p - 1 is -1
            number = _number_or_none(homology, lam, mu)
            if number is None:
                left_out.append((p, lam, mu))
            elif number != 0:
                return StabilizationDecision('no', StabilizationReason.AUGMENTATION_NUMBER, braid, p=p, lam=lam, mu=mu,
                                             number=number, left_out=tuple(left_out))
    return StabilizationDecision('undecided', StabilizationReason.NOTHING_FOUND, braid, left_out=tuple(left_out))
