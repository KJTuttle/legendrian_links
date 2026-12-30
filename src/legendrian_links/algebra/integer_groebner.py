"""Strong Groebner bases of ideals in Z[x_0, ..., x_(n-1)], and the question whether polynomials are in an ideal.

Conventions. A polynomial is a dict {monomial: coefficient} without zero coefficients, so {} is 0. A monomial is one
Python integer (see Monomials), and 0 is the monomial 1. The order is the graded reverse lexicographic one with
x_0 > x_1 > ..., which is the order of these integers. For a polynomial f, lm(f) is its largest monomial and lc(f) the
coefficient of lm(f). All coefficients are Python integers, which have no largest value.

Over Z a term c * X can be reduced by g only if lm(g) divides X and lc(g) divides c. A strong Groebner basis of an ideal
is a finite subset such that the leading term of every nonzero element of the ideal can be reduced by an element of it.
So a polynomial is in the ideal exactly when it reduces to 0. EPP call this a strong standard basis (Definition 4).

An element of the ideal can be found to be one long before the basis is complete, since everything that StrongBasis
finds is in the ideal. The answer "no" needs the complete basis.

Source:

- EPP: C. Eder, G. Pfister and A. Popescu, "Standard bases over Euclidean domains", arXiv:1811.05736. Algorithm 3
  (page 8), Lemmas 13 and 14 (page 8) and Theorem 17 (pages 9-10).
"""
from __future__ import annotations

import math
from collections.abc import Iterable, Sequence
from dataclasses import dataclass, field
from heapq import heapify, heappop, heappush
from itertools import combinations
from time import monotonic
from typing import NamedTuple

Polynomial = dict[int, int]    # {monomial: nonzero coefficient}

FIELD_BITS = 16
MAX_DEGREE = 2 ** (FIELD_BITS - 1) - 1


# ---- time ----

class TimeIsUp(Exception):
    """A Clock has reached its limit."""


class Clock:
    """A time limit in seconds from now, or no limit for None."""

    def __init__(self, seconds: float | None = None) -> None:
        self.deadline = math.inf if seconds is None else monotonic() + seconds

    def check(self) -> None:
        """Raise TimeIsUp if the limit is reached."""
        if monotonic() >= self.deadline:
            raise TimeIsUp

    def left(self) -> float:
        """The seconds that are left: at least 0, and math.inf without a limit."""
        return max(0.0, self.deadline - monotonic())

    def part(self, seconds: float) -> Clock:
        """A clock for the next seconds that doesn't go beyond the limit of this one."""
        clock = Clock(seconds)
        clock.deadline = min(clock.deadline, self.deadline)
        return clock


# ---- monomials ----

class Monomials:
    """The monomials in n variables, as integers whose sum is the product and whose order is the monomial order.

    The integer has 2n fields of FIELD_BITS bits. The lowest n fields are the exponents e_0, ..., e_(n-1). The fields
    above them are the sums e_0, e_0 + e_1, ..., with the degree at the top. Two monomials of one degree are compared
    by the sum without e_(n-1), then by the one without e_(n-2) and e_(n-1), and so on: this is the graded reverse
    lexicographic order. Degrees go up to MAX_DEGREE, so the top bit of each field is 0. OverflowError above that."""

    def __init__(self, n_variables: int) -> None:
        self.n_variables = n_variables
        self._width = FIELD_BITS * n_variables
        self._exponent_mask = (1 << self._width) - 1
        self._ones = sum(1 << (FIELD_BITS * i) for i in range(n_variables))
        self.top_bits = self._ones << (FIELD_BITS - 1)    # of the exponent fields

    def _with_sums(self, exponents: int) -> int:
        """The monomial for the integer with only the exponent fields. The product with 1 in every field adds up the
        fields below each field."""
        monomial = exponents | ((exponents * self._ones & self._exponent_mask) << self._width)
        self.check_degree(monomial)
        return monomial

    def degree(self, monomial: int) -> int:
        """The sum of the exponents."""
        return monomial >> (2 * self._width - FIELD_BITS) if self.n_variables else 0

    def check_degree(self, monomial: int) -> None:
        """Raise OverflowError if the degree is too large for the fields."""
        if self.degree(monomial) > MAX_DEGREE:
            raise OverflowError(f"A monomial has degree {self.degree(monomial)}, and the largest one is {MAX_DEGREE}")

    def monomial(self, exponents: Sequence[int]) -> int:
        """The monomial with these exponents, one for each variable."""
        if len(exponents) != self.n_variables or any(e < 0 for e in exponents):
            raise ValueError(f"{self.n_variables} exponents that are at least 0 are needed, not {exponents}")
        if sum(exponents) > MAX_DEGREE:
            raise OverflowError(f"A monomial has degree {sum(exponents)}, and the largest one is {MAX_DEGREE}")
        return self._with_sums(sum(e << (FIELD_BITS * i) for i, e in enumerate(exponents)))

    def exponents(self, monomial: int) -> tuple[int, ...]:
        """The exponents of a monomial, one for each variable."""
        return tuple(self.exponent(monomial, i) for i in range(self.n_variables))

    def exponent(self, monomial: int, variable: int) -> int:
        """The exponent of one variable."""
        return (monomial >> (FIELD_BITS * variable)) & MAX_DEGREE

    def product_of(self, variables: Iterable[int]) -> int:
        """The product of the variables with these numbers, which can occur more than once."""
        exponents = [0] * self.n_variables
        for i in variables:
            exponents[i] += 1
        return self.monomial(exponents)

    def divides(self, a: int, b: int) -> bool:
        """Whether a divides b. The quotient is then b - a. If an exponent of a is larger, the subtraction borrows and
        leaves a 1 in the top bit of the lowest such field."""
        return not (b - a) & self.top_bits

    def lcm(self, a: int, b: int) -> int:
        """The least common multiple: the larger exponent in each field."""
        a, b = a & self._exponent_mask, b & self._exponent_mask
        a_is_larger = ((a | self.top_bits) - b) & self.top_bits    # the top bit of each field where a's is >= b's
        use_a = a_is_larger - (a_is_larger >> (FIELD_BITS - 1))    # all lower bits of these fields
        return self._with_sums((a & use_a) | (b & ~use_a))


# ---- polynomials ----

def add_multiple(f: Polynomial, g: Polynomial, coefficient: int = 1, monomial: int = 0) -> None:
    """Add coefficient * monomial * g to f, in place."""
    for m, c in g.items():
        m += monomial
        c = f.get(m, 0) + coefficient * c
        if c:
            f[m] = c
        else:
            f.pop(m, None)


def multiply(f: Polynomial, g: Polynomial, monomials: Monomials, clock: Clock) -> Polynomial:
    """The product f * g."""
    if not f or not g:
        return {}
    monomials.check_degree(max(f) + max(g))    # the order is graded, so no other term has a larger degree
    product: Polynomial = {}
    for m, c in f.items():
        clock.check()
        add_multiple(product, g, c, m)
    return product


def substitute(f: Polynomial, variable: int, value: Polynomial, monomials: Monomials, clock: Clock) -> Polynomial:
    """f with the polynomial value put in for a variable."""
    x = monomials.product_of([variable])
    by_exponent: dict[int, Polynomial] = {}
    for m, c in f.items():
        e = monomials.exponent(m, variable)
        by_exponent.setdefault(e, {})[m - e * x] = c
    result: Polynomial = {}
    power: Polynomial = {0: 1}
    for e in range(max(by_exponent, default=0) + 1):
        if e:
            power = multiply(power, value, monomials, clock)
        add_multiple(result, multiply(by_exponent.get(e, {}), power, monomials, clock))
    return result


class Reducer(NamedTuple):
    """A nonzero polynomial with a positive leading coefficient, ready to reduce others."""
    lead: int
    coefficient: int
    tail: tuple[tuple[int, int], ...]    # the other terms

    @classmethod
    def of(cls, f: Polynomial) -> Reducer:
        """The reducer for f or -f."""
        lead = max(f)
        sign = 1 if f[lead] > 0 else -1
        return cls(lead, sign * f[lead], tuple((m, sign * c) for m, c in f.items() if m != lead))

    def polynomial(self) -> Polynomial:
        """The polynomial as a dict."""
        return {self.lead: self.coefficient, **dict(self.tail)}


def reduce(f: Polynomial, reducers: Sequence[Reducer], monomials: Monomials, clock: Clock) -> Polynomial:
    """A remainder of f: f minus multiples of the reducers, such that no term of it can be reduced any more. The terms
    are taken from the largest down, each with the first reducer that fits."""
    terms = dict(f)
    queue = [-m for m in terms]
    heapify(queue)
    top_bits = monomials.top_bits
    remainder: Polynomial = {}
    while queue:
        m = -heappop(queue)
        c = terms.pop(m)    # 0 if the term has cancelled
        if not c:
            continue
        clock.check()
        for lead, coefficient, tail in reducers:
            if lead <= m and not (m - lead) & top_bits and not c % coefficient:
                factor, shift = c // coefficient, m - lead
                for tail_monomial, tail_coefficient in tail:
                    tail_monomial += shift
                    if tail_monomial not in terms:
                        heappush(queue, -tail_monomial)
                    terms[tail_monomial] = terms.get(tail_monomial, 0) - factor * tail_coefficient
                break
        else:
            remainder[m] = c
    return remainder


# ---- the two kinds of combinations ----

def extended_gcd(a: int, b: int) -> tuple[int, int, int]:
    """(g, s, t) with g = gcd(a, b) = s * a + t * b, for positive a and b."""
    s, t, next_s, next_t = 1, 0, 0, 1
    while b:
        quotient = a // b
        a, b = b, a - quotient * b
        s, t, next_s, next_t = next_s, next_t, s - quotient * next_s, t - quotient * next_t
    return a, s, t


def _combination(f: Polynomial, g: Polynomial, factor_f: int, factor_g: int, monomials: Monomials) -> Polynomial:
    """factor_f * t_f * f + factor_g * t_g * g for the monomials t_f, t_g with t_f lm(f) = t_g lm(g) = lcm(lm(f),
    lm(g))."""
    lead_f, lead_g = max(f), max(g)
    t = monomials.lcm(lead_f, lead_g)
    result: Polynomial = {}
    add_multiple(result, f, factor_f, t - lead_f)
    add_multiple(result, g, factor_g, t - lead_g)
    return result


def s_polynomial(f: Polynomial, g: Polynomial, monomials: Monomials) -> Polynomial:
    """(a / lc(f)) t_f f - (a / lc(g)) t_g g, where a = lcm(lc(f), lc(g)), and t_f and t_g are the monomials that bring
    lm(f) and lm(g) to their least common multiple. The leading terms cancel."""
    a, b = f[max(f)], g[max(g)]
    multiple = math.lcm(a, b)
    return _combination(f, g, multiple // a, -(multiple // b), monomials)


def gcd_polynomial(f: Polynomial, g: Polynomial, monomials: Monomials) -> Polynomial:
    """b_f t_f f + b_g t_g g, where b_f lc(f) + b_g lc(g) = gcd(lc(f), lc(g)), and t_f and t_g are as in s_polynomial.
    Its leading coefficient is this gcd. For positive leading coefficients."""
    _, factor_f, factor_g = extended_gcd(f[max(f)], g[max(g)])
    return _combination(f, g, factor_f, factor_g, monomials)


def pair_polynomials(f: Reducer, g: Reducer, monomials: Monomials) -> list[Polynomial]:
    """The combinations of f and g that have to reduce to 0 in a strong basis. The S-polynomial is left out if the
    leading monomials are coprime and the leading coefficients are coprime (EPP, Lemma 14), and the GCD-polynomial if
    one leading coefficient divides the other (EPP, Lemma 13)."""
    f_dict, g_dict = f.polynomial(), g.polynomial()
    gcd = math.gcd(f.coefficient, g.coefficient)
    coprime = monomials.lcm(f.lead, g.lead) == f.lead + g.lead and gcd == 1
    found = [] if coprime else [s_polynomial(f_dict, g_dict, monomials)]
    if gcd not in (f.coefficient, g.coefficient):
        found.append(gcd_polynomial(f_dict, g_dict, monomials))
    return [h for h in found if h]


# ---- the basis ----

@dataclass
class StrongBasis:
    """A strong Groebner basis of an ideal that is computed step by step, as far as it is needed.

    This is EPP's Algorithm 3 with one change. When the leading term of a new element divides the one of an older
    element, the older one leaves the basis, and its remainder is added instead. So the elements and the waiting
    polynomials always generate the ideal. After such a change all pairs of the current elements are done again. The
    basis is complete when no polynomial and no pair is left, and no element has left since the last time that all pairs
    were taken up. Then all combinations of two elements reduce to 0, so the basis is strong (EPP, Theorem 17).

    A step that TimeIsUp interrupts changes nothing, so the work can go on later. The order of the steps depends only on
    the polynomials."""
    monomials: Monomials
    _waiting: list[Polynomial] = field(default_factory=list)    # to reduce and add, the last one first
    _elements: dict[int, Reducer] = field(default_factory=dict)    # by number, in the order in which they were found
    _pairs: list[tuple[int, int, int]] = field(default_factory=list)    # a heap of (lcm of the leading monomials, i, j)
    _n_found: int = 0
    _to_confirm: bool = False    # whether an element has left since all pairs were taken up
    _start: list[Polynomial] = field(default_factory=list)    # the generators of the ideal that were given

    @classmethod
    def of(cls, generators: Iterable[Polynomial], monomials: Monomials) -> StrongBasis:
        """The basis for the ideal of these generators, before the first step."""
        return cls(monomials).with_polynomials(generators)

    def with_polynomials(self, polynomials: Iterable[Polynomial]) -> StrongBasis:
        """A new basis for the ideal of this one and the polynomials, before the first step. It starts from the
        generators of this one and not from the elements found so far. An incomplete basis can have a very large number
        of waiting pairs, and the new polynomials can make most of them needless."""
        start = [*self._start, *(f for f in polynomials if f)]
        waiting = sorted(start, key=lambda f: sorted(f.items(), reverse=True), reverse=True)
        return StrongBasis(self.monomials, waiting, _start=start)

    @property
    def is_complete(self) -> bool:
        """Whether this is a strong Groebner basis."""
        return not (self._waiting or self._pairs or self._to_confirm)

    def remainder(self, f: Polynomial, clock: Clock, more: Iterable[Reducer] = ()) -> Polynomial:
        """f minus an element of the ideal, reduced by the elements found so far, and by more reducers if they are
        given."""
        return reduce(f, [*self._elements.values(), *more], self.monomials, clock)

    def _add(self, f: Polynomial) -> None:
        """Take a reduced nonzero polynomial into the basis."""
        new = Reducer.of(f)
        for i, old in list(self._elements.items()):
            if self.monomials.divides(new.lead, old.lead) and not old.coefficient % new.coefficient:
                del self._elements[i]
                self._waiting.append(old.polynomial())
                self._to_confirm = True
        for i, old in self._elements.items():
            heappush(self._pairs, (self.monomials.lcm(old.lead, new.lead), i, self._n_found))
        self._elements[self._n_found] = new
        self._n_found += 1

    def _step(self, clock: Clock) -> None:
        """Do one waiting polynomial, or else one pair, or else take up all pairs again."""
        if self._waiting:
            remainder = self.remainder(self._waiting[-1], clock)
            self._waiting.pop()
            if remainder:
                self._add(remainder)
        elif self._pairs:
            _, i, j = self._pairs[0]
            remainders = []
            if i in self._elements and j in self._elements:
                combinations_of_pair = pair_polynomials(self._elements[i], self._elements[j], self.monomials)
                remainders = [self.remainder(f, clock) for f in combinations_of_pair]
            heappop(self._pairs)
            self._waiting += [f for f in remainders if f]
        else:
            self._pairs = [(self.monomials.lcm(f.lead, g.lead), i, j)
                           for (i, f), (j, g) in combinations(self._elements.items(), 2)]
            heapify(self._pairs)
            self._to_confirm = False

    def extend(self, clock: Clock, new_elements: float = math.inf) -> None:
        """Go on until there are this many new elements or the basis is complete. TimeIsUp if the clock ends before."""
        goal = self._n_found + new_elements
        while not self.is_complete and self._n_found < goal:
            clock.check()
            self._step(clock)

    def contains_all(self, polynomials: Iterable[Polynomial], clock: Clock) -> bool:
        """Whether all the polynomials are in the ideal. The answer is True as soon as they reduce to 0 by the elements
        found so far, and False only when the basis is complete and a remainder is left. TimeIsUp if the clock ends
        before."""
        open_ones = [f for f in polynomials if f]
        while True:
            is_complete = self.is_complete
            while open_ones:
                open_ones[-1] = self.remainder(open_ones[-1], clock)
                if open_ones[-1]:
                    break
                open_ones.pop()
            if not open_ones:
                return True
            if is_complete:
                return False
            self.extend(clock, new_elements=max(3, len(self._elements) // 10))
