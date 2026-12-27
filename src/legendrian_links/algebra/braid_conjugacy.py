"""The normal form of a braid in the band generators, which decides whether two words are the same braid.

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

Source:

- BKL: J. Birman, K. H. Ko and S. J. Lee, "A new approach to the word and conjugacy problems in the braid groups",
  arXiv:math/9712211v2 (Adv. Math. 139 (1998), 322-353).
"""
from __future__ import annotations

from collections.abc import Iterable, Sequence
from dataclasses import dataclass
from functools import lru_cache

Factor = tuple[int, ...]    # a canonical factor, by its permutation (module docstring)

CACHE_SIZE = 50_000    # the most results that each cache of a function of factors keeps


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
        moved = [shifted(A, other.power) for A in self.factors]
        return NormalForm.of_factors(self.n_strands, self.power + other.power, [*moved, *other.factors])

    def inverse(self) -> NormalForm:
        """BKL, Proposition 3.11 (II)."""
        factors = [shifted(right_complement(A), -(self.power + place)) for place, A in enumerate(self.factors, 1)]
        return NormalForm(self.n_strands, -self.sup, tuple(factors[::-1]))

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


def normal_form(n: int, word: Sequence[int]) -> NormalForm:
    """The normal form of a word on n strands (BKL, pp. 27 and 28). The inverse of sigma_k is delta^(-1) times the left
    complement of sigma_k, and all powers of delta are moved to the left.

    >>> normal_form(3, (1, 2, 1))    # delta sigma_2
    NormalForm(n_strands=3, power=1, factors=((0, 2, 1),))
    >>> normal_form(3, (1, 2, 1)) == normal_form(3, (2, 1, 2))
    True
    """
    factors: list[Factor] = []
    power = 0    # that of delta to the right of the letter
    for k in reversed(word):
        place = abs(k) - 1
        generator = (*range(place), place + 1, place, *range(place + 2, n))
        factors.append(shifted(generator if k > 0 else left_complement(generator), power))
        power -= k < 0
    return NormalForm.of_factors(n, power, reversed(factors))
