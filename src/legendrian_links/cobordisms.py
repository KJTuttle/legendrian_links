"""Printed reasons why there is no exact Lagrangian cobordism from one Legendrian knot in R^3 up to another.

L- is the bottom knot and L+ the top knot, both with rotation number 0, as Pan assumes. A cobordism from L- to L+ is
here a surface S in the symplectization of R^3 that

- is exact Lagrangian, and a cylinder over L- far down and over L+ far up (Pan, Definition 2.1),
- is connected and orientable,
- and has Maslov number 0.

The order of the knots matters: a cobordism from L- to L+ need not give one from L+ to L-. Nothing is said about other
surfaces.

cobordism_test runs tests that every pair with a cobordism passes, by a printed theorem. If one of them fails, there is
no cobordism. If none fails, that does not mean that a cobordism exists. All decisions use exact arithmetic.

TB. tb(L+) - tb(L-) = -chi(S) (Chantraine, Theorem 1.3). S is connected and orientable with two ends, so -chi(S) = 2g
with g >= 0 its genus. So there is no cobordism if tb(L+) < tb(L-), and otherwise g = (tb(L+) - tb(L-)) / 2. This is an
integer, because tb of a knot with rotation number 0 is odd.

ALEXANDER, only for g = 0. Then S is a smooth concordance, so L+ # -L- is a slice knot (Fox and Milnor, Section 3), and
the product D of the two Alexander polynomials is f(t) f(1/t) up to a sign and a power of t, for an integer polynomial f
(Fox and Milnor, Theorem 2). So there is no cobordism if D is not of this form (satisfies_fox_milnor).

RULINGS. For every prime power q, with z = q^(1/2) - q^(-1/2) and R the graded ruling polynomials,

    R_{L-}(z) <= q^g R_{L+}(z)

(Pan, Corollary 5.18). This needs S to be spin, and a compact orientable surface is. So there is no cobordism if the
inequality fails for some q (failing_prime_power).

Sources:

- Pan: Y. Pan, "The augmentation category map induced by exact Lagrangian cobordisms", arXiv:1606.05884v2. The theorem
  numbers are those of this version.
- Chantraine: B. Chantraine, "Lagrangian concordance of Legendrian knots", arXiv:math/0611848v3.
- Fox and Milnor: R. Fox and J. Milnor, "Singularities of 2-spheres in 4-space and cobordism of knots", Osaka J. Math. 3
  (1966), 257-267.
"""
from __future__ import annotations

from collections.abc import Sequence
from dataclasses import dataclass
from enum import Enum
from typing import NamedTuple

from sympy import Poly, Symbol, primefactors

from .knot_diagrams import alexander_polynomial
from .plat_diagram import PlatDiagram
from .rulings import ruling_polynomial
from .symmetry_test import _product, irreducible_factors


class CobordismReason(Enum):
    """The tests of cobordism_test, in their order, each with what it means when it fails."""
    TB = 'tb of the top knot is smaller than tb of the bottom knot'
    ALEXANDER = 'the genus would be 0, and the Alexander polynomials do not allow a concordance'
    RULINGS = 'the inequality of the ruling polynomials fails'


class CobordismStep(NamedTuple):
    """A test that was done."""
    test: CobordismReason


class SkippedStep(NamedTuple):
    """A test that was not done, and why."""
    test: CobordismReason
    why: str


@dataclass(frozen=True)
class CobordismResult:
    """The answer of cobordism_test and the data behind it.

    If obstruction is not None, there is no cobordism, and the test it names is the last one in tested. If it is None,
    the tests in tested found no reason, which does not mean that a cobordism exists."""
    obstruction: CobordismReason | None
    tb: tuple[int, int]    # of the bottom and of the top knot
    genus: int | None = None    # the genus that a cobordism would have, None for TB
    tested: tuple[CobordismStep, ...] = ()
    skipped: tuple[SkippedStep, ...] = ()
    polynomials: tuple[dict[int, int], dict[int, int]] | None = None    # for ALEXANDER, both Alexander polynomials
    q: int | None = None    # for RULINGS, the smallest prime power at which the inequality fails


def _check_knot(pd: PlatDiagram) -> None:
    """Raise TypeError or ValueError for anything but a plat of a knot in R^3 with rotation number 0."""
    if not isinstance(pd, PlatDiagram):
        raise TypeError(f"cobordism_test needs a PlatDiagram, not {type(pd).__name__}: GridDiagram.to_plat turns a "
                        "grid into a plat")
    if pd.has_one_handles():
        raise ValueError("cobordism_test is for knots in R^3, without 1-handles")
    if pd.n_components != 1:
        raise ValueError(f"cobordism_test is for knots, not for links with {pd.n_components} components")
    if pd.knots[0]['rot'] != 0:
        raise ValueError(f"cobordism_test needs knots with rotation number 0, not rotation number {pd.knots[0]['rot']}")


# ---- the Alexander polynomials ----

def satisfies_fox_milnor(bottom: Sequence[int], top: Sequence[int]) -> bool:
    """Whether the product D of two Alexander polynomials of knots is f(t) f(1/t) up to a sign and a power of t, for an
    integer polynomial f. The polynomials are given by their coefficients from power 0 up.

    D has this form exactly when every irreducible factor h over the integers that is symmetric up to sign,
    t^(deg h) h(1/t) = +- h(t), has an even multiplicity. The other factors come in pairs h(t), t^(deg h) h(1/t) of
    equal multiplicity, because D is symmetric. D(1) = 1 leaves no constant factor but 1 and -1."""
    return all(multiplicity % 2 == 0 for h, multiplicity in irreducible_factors(_product(bottom, top))
               if h[::-1] in (h, [-c for c in h]))


def _coefficients(polynomial: dict[int, int]) -> list[int]:
    """The coefficients of an alexander_polynomial from power 0 up."""
    return [polynomial.get(power, 0) for power in range(max(polynomial) + 1)]


# ---- the ruling polynomials ----

def _ruling_side(polynomial: dict[int, int], degree: int) -> Poly:
    """q^degree R(z) as a polynomial in q, for z^2 = (q - 1)^2 / q and R of degree at most 2 degree in z."""
    q = Symbol('q')
    side = Poly(0, q, domain='ZZ')
    for power, rulings in polynomial.items():
        side += rulings * Poly(q - 1, q, domain='ZZ') ** power * Poly(q, q, domain='ZZ') ** (degree - power // 2)
    return side


def _graded_rulings(pd: PlatDiagram) -> dict[int, int]:
    """The graded ruling polynomial of a knot with rotation number 0."""
    polynomial = ruling_polynomial(pd)
    assert polynomial is not None    # Z-graded rulings are defined, as the rotation number is 0
    return polynomial


def failing_prime_power(bottom: dict[int, int], top: dict[int, int], genus: int) -> int | None:
    """The smallest prime power q with R-(z) > q^genus R+(z) at z = q^(1/2) - q^(-1/2), or None if there is none.
    R- = bottom and R+ = top are the graded ruling polynomials of two knots, as ruling_polynomial returns them. Pan's
    are these divided by z, which changes nothing, as z > 0.

    The surface of a graded ruling of a knot is orientable with one boundary circle, so every power of z is even, and
    RuntimeError is raised if one is not. So only z^2 = (q - 1)^2 / q occurs, and after multiplying by a power of q the
    inequality fails exactly where an integer polynomial P(q) is above 0. This is decided for all prime powers:

    - If the leading coefficient of P is above 0, so is P(q) for all large q, and the search upwards ends.
    - If it is below 0, so is P(q) above the Cauchy bound 1 + max|coefficient| / |leading coefficient| of its roots, and
      the search ends there.
    - If P = 0, the inequality never fails."""
    powers = [*bottom, *top]
    if any(power % 2 or power < 0 for power in powers):
        raise RuntimeError("The powers of z in the graded ruling polynomial of a knot are even and at least 0, but the "
                           f"polynomials are {bottom} and {top}")
    degree = max(powers, default=0) // 2
    q = Symbol('q')
    P = _ruling_side(bottom, degree) - Poly(q, q, domain='ZZ') ** genus * _ruling_side(top, degree)
    if P.is_zero:
        return None
    leading, largest = int(P.LC()), max(abs(int(c)) for c in P.all_coeffs())
    n = 2
    while leading > 0 or (n - 1) * -leading <= largest:
        if P.eval(n) > 0 and len(primefactors(n)) == 1:
            return n
        n += 1
    return None


# ---- the test ----

def cobordism_test(bottom: PlatDiagram, top: PlatDiagram) -> CobordismResult:
    """Look for a printed reason why there is no exact Lagrangian cobordism of Maslov number 0, connected and
    orientable, from the Legendrian knot bottom up to the Legendrian knot top (module docstring).

    The order of the two knots matters. If the obstruction of the result is not None, there is no such cobordism. If it
    is None, no reason was found, which does not mean that a cobordism exists. The first test that finds a reason ends
    the function. The tests are:

    1. TB: tb of the top knot is at least tb of the bottom knot. This also gives the genus g.
    2. ALEXANDER, only for g = 0: the condition of Fox and Milnor on the Alexander polynomials of concordant knots. For
       g > 0 it does not apply, and the result lists it neither in tested nor in skipped.
    3. RULINGS: the inequality of the graded ruling polynomials, for every prime power q.

    Raises TypeError for anything but two PlatDiagrams, and ValueError for a link, with 1-handles and for a rotation
    number other than 0.

    >>> cobordism_test(PlatDiagram(4, [1, 1, 1]), PlatDiagram(2, [])).obstruction.name    # a trefoil and the unknot
    'TB'
    """
    for pd in (bottom, top):
        _check_knot(pd)
    tb = bottom.knots[0]['tb'], top.knots[0]['tb']
    tested = [CobordismStep(CobordismReason.TB)]
    if tb[1] < tb[0]:
        return CobordismResult(CobordismReason.TB, tb, tested=tuple(tested))
    genus, remainder = divmod(tb[1] - tb[0], 2)
    if remainder:
        raise RuntimeError(f"tb of a knot with rotation number 0 is odd, but the two knots have tb {tb}")
    if genus == 0:
        tested.append(CobordismStep(CobordismReason.ALEXANDER))
        polynomials = alexander_polynomial(bottom), alexander_polynomial(top)
        if not satisfies_fox_milnor(*map(_coefficients, polynomials)):
            return CobordismResult(CobordismReason.ALEXANDER, tb, genus, tuple(tested), polynomials=polynomials)
    tested.append(CobordismStep(CobordismReason.RULINGS))
    q = failing_prime_power(_graded_rulings(bottom), _graded_rulings(top), genus)
    if q is not None:
        return CobordismResult(CobordismReason.RULINGS, tb, genus, tuple(tested), q=q)
    return CobordismResult(None, tb, genus, tuple(tested))
