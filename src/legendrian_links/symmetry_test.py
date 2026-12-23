"""Conditions on the Alexander polynomial of a knot with a period or a free period.

A polynomial is a list of its integer coefficients from power 0 up, and D is an Alexander polynomial of degree d as
alexander_polynomial normalizes it: D(0) is not 0, D is symmetric and D(1) = 1. An integer polynomial f is called
knot-like if it is symmetric, t^(deg f) f(1/t) = f(t), and f(1) = 1 or -1. All arithmetic is exact.

Periods (Murasugi). If a knot has prime period p, there are a knot-like divisor f of D over the integers, the
polynomial of the quotient knot, and an integer m >= 1 not divisible by p, the linking number with the axis, with

    D = f^p (1 + t + ... + t^(m-1))^(p-1)    modulo p, up to a factor c t^k.

Free periods (Hartley, Theorem 1.2). If a knot has prime free period p, there is a knot-like G of degree d with

    D(t^p) = +- G(t) G(z t) ... G(z^(p-1) t),    z a primitive p-th root of unity.

Sources:

- K. Murasugi, "On periodic knots", Comment. Math. Helv. 46 (1971), 162-174; restated in J. Hillman, C. Livingston and
  S. Naik, "Twisted Alexander polynomials of periodic knots", arXiv:math/0412380v3, Theorems 1 and 2.
- J. Davis and C. Livingston, "Alexander polynomials of periodic knots", Topology 30 (1991), 551-564.
- R. Hartley, "Knots with free period", Canad. J. Math. 33 (1981), 91-102; restated in BRW, Theorem 1.2.
- BRW: K. Boyle, N. Rouse and B. Williams, "Obstructions to free periodicity and symmetric L-space knots",
  arXiv:2310.01705v3.
- M. Mossinghoff, G. Rhin and Q. Wu, "Minimal Mahler measures", Experiment. Math. 17 (2008), 451-458; restated, with
  Landau's inequality, in W. Sawin, M. Shusterman and M. Stoll, "Irreducibility of polynomials with a large gap",
  arXiv:1803.10811v1, Section 2.
"""
from __future__ import annotations

from collections.abc import Iterator, Sequence
from itertools import count, islice

from sympy import Poly, Symbol, integer_nthroot, isprime, nextprime, primefactors, primerange

from .knot_diagrams import _determinant

MAX_DEGREE = 54    # the largest degree for which the least Mahler measure above 1 is known (Mossinghoff, Rhin and Wu)
_PRIMES_TRIED = 40    # the number of primes q with which power_residue_exclusion tries to exclude a free period

Factors = list[tuple[list[int], int]]    # irreducible polynomials with their multiplicities


# ---- polynomials ----

def _poly(f: Sequence[int]) -> Poly:
    return Poly(f[::-1], Symbol('t'), domain='ZZ')


def irreducible_factors(f: Sequence[int]) -> Factors:
    """The irreducible factors of f over the integers with their multiplicities, each up to its sign. Constant factors
    are left out: a polynomial with value 1 or -1 at t = 1 has only 1 and -1."""
    return [([int(c) for c in reversed(factor.all_coeffs())], multiplicity)
            for factor, multiplicity in _poly(f).factor_list()[1]]


def is_cyclotomic(f: Sequence[int]) -> bool:
    """Whether an irreducible polynomial is cyclotomic, up to its sign."""
    return bool(_poly(f if f[-1] > 0 else [-c for c in f]).is_cyclotomic)


def is_knot_like(f: Sequence[int]) -> bool:
    return list(f) == list(f)[::-1] and sum(f) in (1, -1)


def _product(f: Sequence[int], g: Sequence[int]) -> list[int]:
    result = [0] * (len(f) + len(g) - 1)
    for i, a in enumerate(f):
        if a:
            for j, b in enumerate(g):
                result[i + j] += a * b
    return result


def _stretch(f: Sequence[int], p: int) -> list[int]:
    """f(t^p)."""
    result = [0] * (p * (len(f) - 1) + 1)
    result[::p] = f
    return result


def _products(factors: Sequence[tuple[Sequence[int], int, int]], limit: int) -> Iterator[list[int]]:
    """Every product of some of the factors, given as (polynomial, multiplicity, size), whose sizes add up to at most
    limit."""
    if not factors:
        yield [1]
        return
    (factor, multiplicity, size), *others = factors
    power = [1]
    for exponent in range(multiplicity + 1):
        if exponent * size > limit:
            return
        for product in _products(others, limit - exponent * size):
            yield _product(power, product)
        power = _product(power, factor)


# ---- periods ----

def _modulo(f: Sequence[int], p: int) -> list[int]:
    """f modulo p up to a factor c t^k: the coefficients from the first that is not 0 to the last, which becomes 1."""
    residues = [c % p for c in f]
    places = [i for i, c in enumerate(residues) if c]
    if not places:
        return []
    inverse = pow(residues[places[-1]], -1, p)
    return [c * inverse % p for c in residues[places[0]:places[-1] + 1]]


def period_primes(D: Sequence[int]) -> list[int]:
    """The primes p that can be a period of a nontrivial knot with polynomial D: those up to d + 1, and the larger ones
    that divide the leading coefficient (Davis and Livingston, Corollary 4.2(a))."""
    return sorted({*primerange(len(D) + 1), *primefactors(abs(D[-1]))})


def period_factorization(D: Sequence[int], p: int) -> tuple[list[int], int] | None:
    """Some f and m that satisfy the condition for the prime period p at the top of this module, or None if there are
    none. None proves that no knot with polynomial D has period p."""
    target = _modulo(D, p)
    degree = len(target) - 1
    # Modulo p, f^p is f(t^p), of p times the degree of f
    factors = [(factor, multiplicity, p * (len(_modulo(factor, p)) - 1))
               for factor, multiplicity in irreducible_factors(D)]
    quotients = [f for f in _products(factors, degree) if is_knot_like(f)]
    for m in range(1, degree // (p - 1) + 2):
        if m % p == 0:
            continue
        axis = [1]
        for _ in range(p - 1):
            axis = [c % p for c in _product(axis, [1] * m)]
        for f in quotients:
            if _modulo(_product(_stretch(_modulo(f, p), p), axis), p) == target:
                return f, m
    return None


# ---- free periods ----

def free_period_primes(D: Sequence[int], rounds: int = 5) -> list[int]:
    """The primes p that can be a free period of a knot with polynomial D, by the size of the roots. D must have an
    irreducible factor that is not cyclotomic, and degree at most 54.

    This is the argument of Hartley's Corollary to Lemma 4.1 with Mahler measures. The Mahler measure M(f) is the
    absolute value of the leading coefficient times the product of max(1, |root|). It is multiplicative, and
    M(D(t^p)) = M(D). Rotating the roots does not change it, so the condition for p gives M(D) = M(G)^p. As D has a
    factor that is not cyclotomic, M(D) > 1, so G has one too, of degree at most 54, and M(G) >= 1.17628 > 147/125
    (Mossinghoff, Rhin and Wu). Let D_0 = D and D_(r+1)(t^2) = D_r(t) D_r(-t). The roots of D_(r+1) are the squares of
    those of D_r, so by Landau's inequality M(D)^(2^r) = M(D_r) <= |D_r|, where |f|^2 is the sum of the squared
    coefficients. So p is excluded if (147/125)^(2^(r+1) p) > |D_r|^2 for some r, here for r = 0, ..., rounds - 1."""
    if len(D) - 1 > MAX_DEGREE:
        raise ValueError(f"The bound for free periods needs a degree of at most {MAX_DEGREE}, not {len(D) - 1}")
    if all(is_cyclotomic(factor) for factor, _ in irreducible_factors(D)):
        raise ValueError("The bound for free periods needs a factor that is not cyclotomic")
    norms, power = [], list(D)
    for _ in range(rounds):
        norms.append(sum(c * c for c in power))
        power = _product(power, [-c if i % 2 else c for i, c in enumerate(power)])[::2]
    primes, p = [], 2
    # Once a prime is excluded, so are all the larger ones
    while not any(147 ** (2 ** (r + 1) * p) > norm * 125 ** (2 ** (r + 1) * p) for r, norm in enumerate(norms)):
        primes.append(p)
        p = nextprime(p)
    return primes


def power_residue_exclusion(D: Sequence[int], p: int) -> int | None:
    """A prime q that proves that no knot with polynomial D has the prime free period p, or None if a few dozen primes
    show nothing. This is a fast test before free_period_factor.

    Let h be a noncyclotomic irreducible factor of D and s its multiplicity. If p satisfies the condition for a free
    period, then for a root alpha of h, alpha^s is a p-th power in the field Q(alpha) (BRW, Proposition 2.6 and
    Corollary 2.9). Let q = 1 modulo p be a prime that does not divide the leading coefficient of h, and a a simple root
    of h modulo q that is not 0. It gives a prime ideal of Q(alpha) with q residues, where alpha is a unit with residue
    a. So a^s is a p-th power modulo q, and a^(s (q - 1) / p) = 1 modulo q. If this fails, p is excluded."""
    factors = [(h, s) for h, s in irreducible_factors(D) if not is_cyclotomic(h)]
    for q in islice((q for q in count(p + 1, p) if isprime(q)), _PRIMES_TRIED):
        for h, s in factors:
            if h[-1] % q == 0:
                continue
            derivative = [i * c for i, c in enumerate(h)][1:]
            for a in range(1, q):
                if (pow(a, s * (q - 1) // p, q) != 1 and _value(h, a, q) == 0 and _value(derivative, a, q) != 0):
                    return q
    return None


def _value(f: Sequence[int], a: int, q: int) -> int:
    """f(a) modulo q."""
    result = 0
    for c in reversed(f):
        result = (result * a + c) % q
    return result


def _is_rotation_product(D: Sequence[int], G: Sequence[int], p: int) -> bool:
    """Whether D(t^p) = +- G(t) G(z t) ... G(z^(p-1) t), for G of the degree d of D and z a primitive p-th root of
    unity.

    Let s = t^p. The numbers z^i t are the roots of y^p = s, so the product is the determinant of the multiplication by
    G(y) on the polynomials in y modulo y^p - s. It is a polynomial in s of degree at most d, and so is D(s). They are
    compared at the d + 1 values s = 0, ..., d."""
    signs = {1, -1}
    for s in range(len(D)):
        # The remainder of G(y) modulo y^p - s
        remainder = [sum(c * s ** k for k, c in enumerate(G[i::p])) for i in range(p)]
        matrix = [[remainder[(i - j) % p] * (s if i < j else 1) for j in range(p)] for i in range(p)]
        determinant = _determinant(matrix)
        value = sum(c * s ** k for k, c in enumerate(D))
        signs = {sign for sign in signs if sign * determinant == value}
    return bool(signs)


def free_period_factor(D: Sequence[int], p: int) -> list[int] | None:
    """Some G that satisfies the condition for the prime free period p at the top of this module, or None if there is
    none. None proves that no knot with polynomial D has free period p.

    The leading coefficient of D is then the p-th power of that of G, up to sign (Hartley, (1.5)). If it is a p-th
    power, D(t^p) is factored over the integers, and every product of factors that is knot-like of degree d is
    tried."""
    if not integer_nthroot(abs(D[-1]), p)[1]:
        return None
    degree = len(D) - 1
    factors = [(factor, multiplicity, len(factor) - 1)
               for factor, multiplicity in irreducible_factors(_stretch(D, p))]
    return next((G for G in _products(factors, degree)
                 if len(G) - 1 == degree and is_knot_like(G) and _is_rotation_product(D, G, p)), None)
