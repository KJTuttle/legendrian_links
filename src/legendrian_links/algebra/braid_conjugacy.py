"""The normal form of a braid in the band generators, which decides whether two words are the same braid, and a search
that decides whether two braids are conjugate.

A braid on n strands is a word of nonzero integers, k for sigma_k and -k for its inverse, read from left to right, as in
transverse.py, which has the functions for users. Only the relations between the sigma_k matter here.

Band generators (BKL, (4)). For n >= t > s >= 1,

    a_ts = (sigma_(t-1) ... sigma_(s+1)) sigma_s (sigma_(s+1)^(-1) ... sigma_(t-1)^(-1)),

so a_(s+1)s = sigma_s. The fundamental braid is delta = sigma_(n-1) ... sigma_2 sigma_1 (BKL, (5)). delta^n is central
(BKL, p. 3).

Canonical factors (BKL, Theorem 3.4 and Corollary 3.5). These are the positive braids between the trivial braid e and
delta. They correspond to the noncrossing partitions of {1, ..., n}: a block t_1 > t_2 > ... > t_j stands for
a_(t_1)(t_2) a_(t_2)(t_3) ... a_(t_(j-1))(t_j), and the products for different blocks commute. There is a Catalan number
of them, (2n)! / (n! (n + 1)!), with e and delta.

A canonical factor is given by its permutation, which determines it (BKL, p. 25). It is written as a tuple A in which
the strand at place i ends at place A[i], and the places are counted from 0. Each block is a cycle that goes up: every
element to the next larger one of its block, and the largest one to the smallest. The permutation of a product A B is
that of A followed by that of B.

- The right complement A* and the left complement A' of A have A A* = A' A = delta, and are canonical factors.
- tau(A) = delta^(-1) A delta moves every index up by 1, mod n (BKL, Lemma 2.3 (III)), so A delta^k = delta^k tau^k(A).
- The meet of A and B is their largest common left factor. Its blocks are the intersections of the blocks of A and of B
  (BKL, Lemma 4.1).
- A is a left factor of B if and only if every block of A lies in a block of B (BKL, Corollary 3.7).

Normal form (BKL, Theorem 3.10). Every braid is delta^u A_1 ... A_k in exactly one way with canonical factors A_i other
than e and delta such that the meet of A_i* and A_(i+1) is e for all i. Then inf = u and sup = u + k. Two words are the
same braid if and only if their normal forms are equal. On one strand delta is e, and the only normal form has u = 0.

Cycling and decycling (BKL, p. 29; Gebhardt, Definition 1.11). For X = delta^u A_1 ... A_k with k > 0,

    c(X) = delta^u A_2 ... A_k tau^(-u)(A_1) = T^(-1) X T    with T = tau^(-u)(A_1),
    d(X) = delta^u tau^u(A_k) A_1 ... A_(k-1) = A_k X A_k^(-1).

For k = 0 both leave X as it is.

The super summit set of X has the conjugates of X with the largest inf and the smallest sup, which are reached together
(BKL, Theorem 5.1 (III)). Cycling reaches the largest inf, and then decycling the smallest sup (BKL, Theorem 5.1 and
p. 30). The ultra summit set of X has those Y in it with c^m(Y) = Y for some m > 0 (Gebhardt, Definition 1.16). It is
finite and a union of circuits, which are the orbits of cycling. Gebhardt's results are for every Garside group, and the
band generators give one (Gebhardt, Example 1.7). Two braids are conjugate if and only if their ultra summit sets have a
common element, and then these are equal (Gebhardt, p. 7).

The whole ultra summit set comes from one of its elements (Gebhardt, Corollaries 1.18 and 1.20, Theorem 1.21 and
Algorithm 1.22): for one element Y of each circuit, add the circuits of the s^(-1) Y s that lie in the set, for the
canonical factors s other than e. It is enough to use the s that are minimal among these, for left factors.

Sources:

- BKL: J. Birman, K. H. Ko and S. J. Lee, "A new approach to the word and conjugacy problems in the braid groups",
  arXiv:math/9712211v2 (Adv. Math. 139 (1998), 322-353).
- Gebhardt: V. Gebhardt, "A new approach to the conjugacy problem in Garside groups", arXiv:math/0306199v2.
"""
from __future__ import annotations

from collections.abc import Callable, Iterable, Sequence
from dataclasses import dataclass
from functools import lru_cache
from math import comb
from typing import Literal, NamedTuple

Factor = tuple[int, ...]    # a canonical factor, by its permutation (module docstring)

CACHE_SIZE = 50_000    # the most results that each cache of a function of factors keeps
BLOCK = 32    # longer words are cut in two for their normal form


# ---- canonical factors ----

def trivial(n: int) -> Factor:
    """The trivial braid e."""
    return tuple(range(n))


def fundamental(n: int) -> Factor:
    """The fundamental braid delta."""
    return (*range(1, n), 0)


def _then(A: Factor, B: Factor) -> Factor:
    """The permutation of A B."""
    return tuple(B[place] for place in A)


def _backwards(A: Factor) -> Factor:
    """The permutation of A^(-1)."""
    starts = [0] * len(A)
    for start, end in enumerate(A):
        starts[end] = start
    return tuple(starts)


def right_complement(A: Factor) -> Factor:
    """A* with A A* = delta."""
    return _then(_backwards(A), fundamental(len(A)))


def left_complement(A: Factor) -> Factor:
    """A' with A' A = delta."""
    return _then(fundamental(len(A)), _backwards(A))


def shifted(A: Factor, k: int) -> Factor:
    """tau^k(A) = delta^(-k) A delta^k, for any integer k."""
    n = len(A)
    return tuple((A[(place - k) % n] + k) % n for place in range(n))


def _blocks(A: Factor) -> list[int]:
    """The smallest element of the block of each place."""
    smallest = list(range(len(A)))
    for place, larger in enumerate(A):
        if larger > place:
            smallest[larger] = smallest[place]
    return smallest


def meet(A: Factor, B: Factor) -> Factor:
    """The largest common left factor of A and B."""
    result = list(range(len(A)))
    ends: dict[tuple[int, int], tuple[int, int]] = {}    # the first and the last place so far of each intersection
    for place, block in enumerate(zip(_blocks(A), _blocks(B), strict=True)):
        first, last = ends.get(block, (place, place))
        result[last], result[place] = place, first
        ends[block] = first, place
    return tuple(result)


def is_left_factor(A: Factor, B: Factor) -> bool:
    """Whether B = A C for a positive braid C."""
    blocks = _blocks(B)
    return all(blocks[start] == blocks[end] for start, end in enumerate(A))


@lru_cache(maxsize=8)
def canonical_factors(n: int) -> tuple[Factor, ...]:
    """All canonical factors of the braids on n strands, from e to delta. They are sorted by the number of band
    generators in them and then by their permutations. So every left factor of a factor comes before it.

    >>> canonical_factors(3)
    ((0, 1, 2), (0, 2, 1), (1, 0, 2), (2, 1, 0), (1, 2, 0))
    """
    partitions: list[list[Factor]] = [[()]]    # those of 0, 1, ... places
    for size in range(1, n + 1):
        alone = [(0, *(place + 1 for place in rest)) for rest in partitions[size - 1]]
        # The place after 0 in its block is j. The places between them, and those from j on, have partitions of their
        # own, and 0 goes into the block of j, whose largest element then goes to 0
        joined = [(j, *(place + 1 for place in between), *(place + j if place else 0 for place in rest))
                  for j in range(1, size) for between in partitions[j - 1] for rest in partitions[size - j]]
        partitions.append(alone + joined)
    return tuple(sorted(partitions[n], key=lambda A: (sum(end > start for start, end in enumerate(A)), A)))


@lru_cache(maxsize=CACHE_SIZE)
def _left_weighted(A: Factor, B: Factor) -> tuple[Factor, Factor]:
    """Canonical factors A C and C^(-1) B with the same product as A and B, for C the meet of A* and B (BKL,
    Lemma 4.3)."""
    C = meet(right_complement(A), B)
    return _then(A, C), _then(_backwards(C), B)


# ---- the normal form ----

@dataclass(frozen=True)
class NormalForm:
    """The braid delta^power A_1 ... A_k in normal form, with the canonical factors A_i in factors (module docstring).
    Make one with normal_form or of_factors: the class itself does not check that the factors are left-weighted.
    Products are written with *."""
    n_strands: int
    power: int
    factors: tuple[Factor, ...]

    @classmethod
    def of_factors(cls, n: int, power: int, factors: Iterable[Factor]) -> NormalForm:
        """The normal form of delta^power times any canonical factors, which can also be e and delta.

        The factors are added one by one. For each new one the pairs of neighbours are made left-weighted once, from the
        right to the left, which is enough by BKL, Corollary 3.14. Every delta then is at the front and every e at the
        end."""
        weighted: list[Factor] = []
        for factor in factors:
            weighted.append(factor)
            for place in range(len(weighted) - 2, -1, -1):
                before = weighted[place], weighted[place + 1]
                after = _left_weighted(*before)
                if after == before:
                    break    # the pairs further to the left are as they were
                weighted[place], weighted[place + 1] = after
        e, delta = trivial(n), fundamental(n)
        if e == delta:    # on one strand
            return cls(n, 0, ())
        n_deltas = weighted.count(delta)
        return cls(n, power + n_deltas, tuple(weighted[n_deltas:len(weighted) - weighted.count(e)]))

    @property
    def inf(self) -> int:
        """The largest u such that the braid is delta^u times a positive braid."""
        return self.power

    @property
    def sup(self) -> int:
        """The smallest v such that delta^v is the braid times a positive braid."""
        return self.power + len(self.factors)

    def __mul__(self, other: NormalForm) -> NormalForm:
        return product(self.n_strands, (self, other))

    def inverse(self) -> NormalForm:
        """BKL, Proposition 3.11 (II)."""
        factors = [shifted(right_complement(A), -(self.power + place)) for place, A in enumerate(self.factors, 1)]
        return NormalForm(self.n_strands, -self.sup, tuple(factors[::-1]))

    def with_central_power_removed(self) -> NormalForm:
        """This braid times the power of the central braid delta^n that brings the power of delta closest to 0."""
        half = self.n_strands // 2
        return NormalForm(self.n_strands, (self.power + half) % self.n_strands - half, self.factors)

    def word(self) -> tuple[int, ...]:
        """A word for the braid without neighbours k, -k. A shorter one can exist."""
        delta = range(self.n_strands - 1, 0, -1)
        letters = [*delta] * self.power if self.power >= 0 else [-k for k in reversed(delta)] * -self.power
        for A in self.factors:
            starts = _backwards(A)
            for t in range(self.n_strands, 1, -1):    # the a_ts of each block with t from the largest element down
                s = starts[t - 1] + 1
                if s < t:
                    letters += [*range(t - 1, s - 1, -1), *range(-s - 1, -t, -1)]
        return _without_pairs(letters)


def _without_pairs(letters: Iterable[int]) -> tuple[int, ...]:
    """A word without its neighbours k, -k, also those that meet when others are gone."""
    word: list[int] = []
    for k in letters:
        if word and word[-1] == -k:
            word.pop()
        else:
            word.append(k)
    return tuple(word)


def product(n: int, braids: Sequence[NormalForm]) -> NormalForm:
    """The product of braids on n strands, from the first to the last."""
    factors: list[Factor] = []    # from the last to the first
    power = 0    # that of delta to the right of the next braid
    for braid in reversed(braids):
        factors += [shifted(A, power) for A in reversed(braid.factors)]
        power += braid.power
    return NormalForm.of_factors(n, power, reversed(factors))


def normal_form(n: int, word: Sequence[int]) -> NormalForm:
    """The normal form of a word on n strands (BKL, pp. 27 and 28). The inverse of sigma_k is delta^(-1) times the left
    complement of sigma_k, and all powers of delta are moved to the left. A long word is the product of its halves,
    which is faster, since a delta that appears then has fewer factors to pass.

    >>> normal_form(3, (1, 2, 1))    # delta sigma_2
    NormalForm(n_strands=3, power=1, factors=((0, 2, 1),))
    >>> normal_form(3, (1, 2, 1)) == normal_form(3, (2, 1, 2))
    True
    """
    if len(word) > BLOCK:
        half = len(word) // 2
        return normal_form(n, word[:half]) * normal_form(n, word[half:])
    letters = []
    for k in word:
        place = abs(k) - 1
        generator = (*range(place), place + 1, place, *range(place + 2, n))
        letters.append(NormalForm(n, 0, (generator,)) if k > 0 else NormalForm(n, -1, (left_complement(generator),)))
    return product(n, letters)


# ---- the ultra summit set ----

class _LimitReachedError(Exception):
    """A search needs more steps than it may use."""


class _Steps:
    """The steps of one search: the cyclings, the decyclings and the canonical factors looked at."""

    def __init__(self, max_steps: int) -> None:
        self.max_steps = max_steps
        self.used = 0

    def take(self) -> None:
        """Count one step, or raise _LimitReachedError if there is none left."""
        if self.used >= self.max_steps:
            raise _LimitReachedError
        self.used += 1


class Conjugate(NamedTuple):
    """The braid by^(-1) X by, for a braid X that is clear from the context."""
    braid: NormalForm
    by: NormalForm


def _factor_braid(A: Factor) -> NormalForm:
    """A canonical factor other than delta and e as a braid."""
    return NormalForm(len(A), 0, (A,))


def cycling(X: NormalForm) -> Conjugate:
    """c(X), and T for by (module docstring)."""
    if not X.factors:
        return Conjugate(X, NormalForm(X.n_strands, 0, ()))
    first, *others = X.factors
    T = shifted(first, -X.power)
    return Conjugate(NormalForm.of_factors(X.n_strands, X.power, [*others, T]), _factor_braid(T))


def decycling(X: NormalForm) -> Conjugate:
    """d(X), and A_k^(-1) for by (module docstring)."""
    if not X.factors:
        return Conjugate(X, NormalForm(X.n_strands, 0, ()))
    *others, last = X.factors
    braid = NormalForm.of_factors(X.n_strands, X.power, [shifted(last, X.power), *others])
    return Conjugate(braid, _factor_braid(last).inverse())


def _path_product(X: NormalForm, path: Sequence[NormalForm]) -> NormalForm:
    """A braid that conjugates X to the same braid as the product of the path.

    Cycling around a long circuit gives thousands of factors. X^j b conjugates X to the same braid as b, since X
    commutes with its powers. So the product is made block by block, and is multiplied with X or X^(-1) while that
    leaves fewer factors."""
    n, start, size = X.n_strands, 0, len(X.factors) + 1
    by = NormalForm(n, 0, ())
    while start < len(path):
        by = product(n, (by, *path[start:start + size]))
        for power in (X, X.inverse()):
            while len((shorter := power * by).factors) < len(by.factors):
                by = shorter
        start += size
        size = max(size, len(by.factors))
    return by


def _repeated(X: NormalForm, move: Callable[[NormalForm], Conjugate], steps: _Steps) -> Conjugate:
    """The first braid that comes twice when X is moved again and again. inf never goes down under cycling and sup never
    goes up under decycling, so all braids between the two times have the same."""
    start, places = X, {X: 0}
    path: list[NormalForm] = []
    while True:
        steps.take()
        braid, by = move(X)
        if braid in places:
            return Conjugate(braid, _path_product(start, path[:places[braid]]))
        path.append(by)
        places[braid] = len(path)
        X = braid


def ultra_summit_element(X: NormalForm, steps: _Steps) -> Conjugate:
    """An element of the ultra summit set of X: cycling gives the largest inf, then decycling the smallest sup, and then
    cycling an element that comes back."""
    by = NormalForm(X.n_strands, 0, ())
    for move in (cycling, decycling, cycling):
        X, more = _repeated(X, move, steps)
        by *= more
    return Conjugate(X, by)


def conjugated(Y: NormalForm, s: Factor) -> NormalForm:
    """s^(-1) Y s, for Y = delta^u A_1 ... A_k. This is delta^(u - 1) tau^u(s') A_1 ... A_k s for the left complement
    s' of s, since s^(-1) = delta^(-1) s'."""
    return NormalForm.of_factors(Y.n_strands, Y.power - 1, [shifted(left_complement(s), Y.power), *Y.factors, s])


# For each element Z of an ultra summit set but the first, another element Y and a factor s with s^(-1) Y s = Z
Links = dict[NormalForm, tuple[NormalForm, Factor] | None]


def _circuit(Y: NormalForm, known: Links, steps: _Steps) -> Links | None:
    """The elements after Y on its circuit under cycling with their links, or None if Y is on no circuit. known has
    whole circuits without Y, so Y is on no circuit if cycling reaches one of them."""
    links: Links = {}
    X = Y
    while True:
        steps.take()
        braid, by = cycling(X)
        if braid == Y:
            return links
        if braid in links or braid in known:
            return None
        links[braid] = X, by.factors[0]
        X = braid


def explore(start: NormalForm, target: NormalForm | None, steps: _Steps, found: Links | None = None) -> Links:
    """The ultra summit set of one of its elements, circuit by circuit (module docstring). It ends early with the
    circuit that has the target.

    The canonical factors are not listed if there are more of them than steps, since the search could not end. Then only
    the first circuit is looked at. Raises _LimitReachedError. A new, empty dict can be given for found. It is filled
    and returned, and at the limit it has the whole circuits that were found so far, or only the start."""
    n = start.n_strands
    if found is None:
        found = {}
    found[start] = None
    found.update(_circuit(start, {}, steps) or {})
    if target in found or not start.factors:    # delta^u has no other conjugate with the same inf and sup
        return found
    if comb(2 * n, n) // (n + 1) > steps.max_steps:
        raise _LimitReachedError
    firsts = [start]    # one element of each circuit
    for Y in firsts:    # grows below
        minimal: list[Factor] = []
        for s in canonical_factors(n)[1:]:
            steps.take()
            if any(is_left_factor(smaller, s) for smaller in minimal):
                continue
            braid = conjugated(Y, s)
            if (braid.inf, braid.sup) != (start.inf, start.sup):
                continue
            if braid not in found:
                circuit = _circuit(braid, found, steps)
                if circuit is None:
                    continue
                found[braid] = Y, s
                found.update(circuit)
                firsts.append(braid)
                if target in found:
                    return found
            minimal.append(s)
    return found


def ultra_summit_set(X: NormalForm, max_steps: int) -> set[NormalForm] | None:
    """The ultra summit set of X, or None if one of the two searches, for its first element and for the others, needs
    more than max_steps."""
    try:
        return set(explore(ultra_summit_element(X, _Steps(max_steps)).braid, None, _Steps(max_steps)))
    except _LimitReachedError:
        return None


# ---- conjugate braids ----

class ConjugacySearch(NamedTuple):
    """The outcome of find_conjugation, with a braid by such that by^(-1) first by = second if there is one."""
    outcome: Literal['conjugate', 'not conjugate', 'limit']
    by: NormalForm | None = None


def _conjugation(links: Links, target: NormalForm) -> NormalForm:
    """The braid b with b^(-1) Y b = target, for the first element Y of the links."""
    path, link = [], links[target]
    while link is not None:
        braid, s = link
        path.append(NormalForm.of_factors(braid.n_strands, 0, (s,)))    # s can be delta
        link = links[braid]
    return _path_product(next(iter(links)), path[::-1])


def find_conjugation(first: NormalForm, second: NormalForm, max_steps: int) -> ConjugacySearch:
    """Decide whether two braids on the same number of strands are conjugate.

    There are up to four searches, and each may use max_steps: for an element of each ultra summit set, for the second
    of these elements in the ultra summit set of the first braid, and, if that search reaches the limit, for the first
    in that of the second braid. The outcome is 'limit' if one of the elements is not found or if both of the last
    searches reach the limit. So exchanging the braids gives the same outcome."""
    try:
        X, Y = (ultra_summit_element(braid, _Steps(max_steps)) for braid in (first, second))
    except _LimitReachedError:
        return ConjugacySearch('limit')
    if (X.braid.inf, X.braid.sup) != (Y.braid.inf, Y.braid.sup):
        return ConjugacySearch('not conjugate')
    for forward in (True, False):
        start, target = (X.braid, Y.braid) if forward else (Y.braid, X.braid)
        try:
            links = explore(start, target, _Steps(max_steps))
        except _LimitReachedError:
            continue
        if target not in links:
            return ConjugacySearch('not conjugate')
        between = _conjugation(links, target)
        by = product(first.n_strands, (X.by, between if forward else between.inverse(), Y.by.inverse()))
        return ConjugacySearch('conjugate', by)
    return ConjugacySearch('limit')
