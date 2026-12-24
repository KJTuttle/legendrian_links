"""Published reasons why there is no exact Lagrangian cobordism from one Legendrian knot in R^3 up to another.

L- is the bottom knot and L+ the top knot, both with rotation number 0, as Pan assumes. A cobordism from L- to L+ is
here a surface S in the symplectization of R^3 that

- is exact Lagrangian, and a cylinder over L- far down and over L+ far up (Pan, Definition 2.1),
- is connected and orientable,
- and has Maslov number 0.

The order of the knots matters: a cobordism from L- to L+ need not give one from L+ to L-. Nothing is said about other
surfaces.

cobordism_test runs tests that every pair with a cobordism passes, by a published theorem. If one of them fails, there
is no cobordism. If none fails, that does not mean that a cobordism exists. All decisions use exact arithmetic.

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

HOMOLOGY, over F_p for each p asked for. S makes an augmentation of L+ from one of L-, and this gives an injective map
a -> a+ on isomorphism classes in Aug_+ (Pan, Theorem 5.15), which for a knot are the homotopy classes (NRSSZ,
Proposition 5.19). The linearized homology of a+ is that of a with 2g added to the dimension in degree 0 (Pan, Corollary
5.6). So the number of classes of L- with homology h is at most the number of classes of L+ with this larger homology,
and there is no cobordism if this fails for some h (homology_shortage).

PAIRS, over F_p for each p asked for. For any classes a and b of L-, H^* Hom_+(a+, b+) is H^* Hom_+(a, b) with 2g added
to the dimension in degree 1 (Pan, Theorem 5.5). If a and b are different, so are a+ and b+. So for every ordered pair
of different classes of L-, take the dimensions of H^* Hom_+ of (a, a), (b, b), (a, b) and (b, a), with 2g added in
degree 1. Some ordered pair of different classes of L+ has these four dimensions, and there is no cobordism if none has
(missing_pair).

Sources:

- Pan: Y. Pan, "The augmentation category map induced by exact Lagrangian cobordisms", arXiv:1606.05884v2. The theorem
  numbers are those of this version.
- Chantraine: B. Chantraine, "Lagrangian concordance of Legendrian knots", arXiv:math/0611848v3.
- NRSSZ: L. Ng, D. Rutherford, V. Shende, S. Sivek and E. Zaslow, "Augmentations are sheaves", arXiv:1502.04939v3.
- Leverson: C. Leverson, "Augmentations and rulings of Legendrian knots", arXiv:1403.4982.
- Fox and Milnor: R. Fox and J. Milnor, "Singularities of 2-spheres in 4-space and cobordism of knots", Osaka J. Math. 3
  (1966), 257-267.
"""
from __future__ import annotations

import copy
from collections import Counter
from collections.abc import Iterator, Mapping, Sequence
from dataclasses import dataclass
from enum import Enum
from fractions import Fraction
from itertools import permutations
from typing import TYPE_CHECKING, Any, NamedTuple

from sympy import Poly, Symbol, isprime, primefactors

from .algebra import aug_category
from .algebra.homotopy import homology_dimensions, homotopy_class_counts, homotopy_classes
from .knot_diagrams import alexander_polynomial
from .plat_diagram import PlatDiagram
from .rulings import crossing_degrees, ruling_polynomial, shifted_euler_characteristic
from .symmetry_test import _product, irreducible_factors
from .utils import SweepLimitError

if TYPE_CHECKING:
    from .algebra.aug_category import BasePointedDGA, Dimensions
    from .algebra.dga import DGA

    Pair = tuple[Dimensions, Dimensions, Dimensions, Dimensions]    # for the classes (a, a), (b, b), (a, b), (b, a)
    HomTable = Sequence[Sequence[Mapping[int, int]]]    # as aug_category.hom_dimension_table returns it


class CobordismReason(Enum):
    """The tests of cobordism_test, in their order, each with what it means when it fails."""
    TB = 'tb of the top knot is smaller than tb of the bottom knot'
    ALEXANDER = 'the genus would be 0, and the Alexander polynomials do not allow a concordance'
    RULINGS = 'the inequality of the ruling polynomials fails'
    HOMOLOGY = 'the top knot has too few classes of augmentations with the linearized homology that is needed'
    PAIRS = 'the top knot has no pair of classes of augmentations with the dimensions of H^* Hom_+ that are needed'


class CobordismStep(NamedTuple):
    """A test that was done, over F_p if it uses a field."""
    test: CobordismReason
    p: int | None = None


class SkippedStep(NamedTuple):
    """A test over F_p that was not done, and why."""
    test: CobordismReason
    p: int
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
    p: int | None = None    # for HOMOLOGY and PAIRS, the prime
    homology: dict[int, int] | None = None    # for HOMOLOGY, {degree: dimension} of some classes of the bottom knot
    class_counts: tuple[int, int] | None = None    # for HOMOLOGY, how many classes the bottom knot has with it, and how
    # many the top knot has with 2 genus more in degree 0
    pair: tuple[dict[int, int], ...] | None = None    # for PAIRS, {degree: dimension} of H^* Hom_+ of (a, a), (b, b),
    # (a, b) and (b, a), for two classes a and b of the bottom knot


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


# ---- the augmentations over F_p ----

class _OverLimit(Exception):
    """A limit of cobordism_test leaves a test out."""


class _KnotOverField(NamedTuple):
    """A knot over F_p, with all its Z-graded augmentations."""
    dga: DGA
    base: BasePointedDGA
    counts: dict[Dimensions, int]    # {linearized homology: number of homotopy classes of augmentations with it}


def augmentation_number(pd: PlatDiagram, p: int) -> int:
    """The number of Z-graded augmentations over F_p of a knot with rotation number 0, without listing them. It is
    p^((chi* + 1) / 2) R(z) at z = p^(1/2) - p^(-1/2), with R the graded ruling polynomial and chi* the shifted Euler
    characteristic of the chords (Henry and Rutherford, arXiv:1308.4662, Theorem 1.1; rulings.henry_rutherford_number).
    It is computed with fractions, as the powers of z are even."""
    # The chords of a plat are the front crossings and one of degree 1 for each right cusp
    chi_star = shifted_euler_characteristic([*crossing_degrees(pd), *[1] * (pd.n_strands // 2)])
    value = sum((c * Fraction((p - 1) ** 2, p) ** (power // 2) for power, c in _graded_rulings(pd).items()), Fraction())
    number = value * Fraction(p) ** ((chi_star + 1) // 2)
    if chi_star % 2 == 0 or number.denominator != 1:
        raise RuntimeError(f"The number of augmentations over F_{p} from the ruling polynomial, {number} with chi* = "
                           f"{chi_star}, is not an integer")
    return int(number)


def _working_copy(pd: PlatDiagram) -> PlatDiagram:
    """A copy whose set_lch leaves pd as it is, and which lists all the augmentations also if pd has aug_fill_na."""
    working = copy.copy(pd)
    working.aug_fill_na = None
    return working


def _over_field(pd: PlatDiagram, p: int) -> _KnotOverField:
    """The LCH DGA over F_p of a knot, a _working_copy, whose lch_dga this sets.

    The DGA has t = -1. This misses no augmentation: a Z-graded augmentation of a knot to a field sends t to -1
    (Leverson, Theorem 1.1; docs/code_explanation.md, section 6.2). RuntimeError if the number of augmentations is not
    augmentation_number."""
    pd.set_lch(coeff_mod=p, lazy_augs=True, lazy_bilin=True, aug_method='sweep')
    dga = pd.lch_dga
    assert dga is not None    # set by set_lch
    dga.set_augmentations()
    expected = augmentation_number(pd, p)
    if dga.n_augs != expected:
        raise RuntimeError(f"The knot has {dga.n_augs} augmentations over F_{p}, but its ruling polynomial gives "
                           f"{expected}")
    base = pd.lch_base_pointed_dga(p, 0)
    return _KnotOverField(dga, base, {_sorted_dimensions(homology_dimensions(polynomial)): n
                                      for polynomial, n in homotopy_class_counts(dga).items()})


def _both_over_field(bottom: PlatDiagram, top: PlatDiagram, p: int,
                     max_augmentations: int) -> tuple[_KnotOverField, _KnotOverField]:
    """Both knots over F_p. Raises _OverLimit if one has too many augmentations, before any DGA is built, and
    SweepLimitError if a sweep of the front reaches a limit."""
    for name, pd in (('bottom', bottom), ('top', top)):
        number = augmentation_number(pd, p)
        if number > max_augmentations:
            raise _OverLimit(f"the {name} knot has {number} augmentations over F_{p}, more than max_augmentations = "
                             f"{max_augmentations}")
    return _over_field(bottom, p), _over_field(top, p)


def _sorted_dimensions(dimensions: Mapping[int, int]) -> Dimensions:
    """The pairs (degree, dimension) in order of the degree, without zeros."""
    return tuple(sorted((degree, n) for degree, n in dimensions.items() if n))


def _enlarged(dimensions: Dimensions, degree: int, n: int) -> Dimensions:
    """The dimensions with n added in one degree."""
    larger = dict(dimensions)
    larger[degree] = larger.get(degree, 0) + n
    return _sorted_dimensions(larger)


def homology_shortage(bottom: Mapping[Dimensions, int], top: Mapping[Dimensions, int], genus: int) -> Dimensions | None:
    """The smallest linearized homology h that more classes of the bottom knot have than classes of the top knot have h
    with 2 genus added in degree 0, or None if there is none. The arguments are {linearized homology: number of homotopy
    classes of augmentations with it}, with a homology as its sorted pairs (degree, dimension)."""
    return min((h for h, n in bottom.items() if n > top.get(_enlarged(h, 0, 2 * genus), 0)), default=None)


def _hom_table(knot: _KnotOverField) -> HomTable:
    """The dimensions of H^* Hom_+ for all pairs of classes, with one augmentation from each homotopy class. These are
    the isomorphism classes of Aug_+ (NRSSZ, Proposition 5.19).

    RuntimeError if the classes do not have the linearized homologies that knot.counts says, where dim H^k Hom_+(a, a)
    is the dimension of the linearized homology of a in degree 1 - k (NRSSZ, Section 5.2)."""
    augmentations = knot.dga.augmentations
    assert augmentations is not None    # listed by _over_field
    table = aug_category.hom_dimension_table(knot.base, [
        aug_category.augmentation_from_dga(knot.base, knot.dga, augmentations[members[0]])
        for members in homotopy_classes(knot.dga, augmentations)])
    counts = Counter(_sorted_dimensions({1 - k: n for k, n in row[i].items()}) for i, row in enumerate(table))
    if counts != knot.counts:
        raise RuntimeError(f"The homotopy classes over F_{knot.base.coeff_mod} have the linearized homologies "
                           f"{dict(counts)}, but homotopy_class_counts gives {knot.counts}")
    return table


def _pairs(table: HomTable) -> Iterator[Pair]:
    """The four dimensions for every ordered pair of different classes."""
    entries = [[_sorted_dimensions(dimensions) for dimensions in row] for row in table]
    for a, b in permutations(range(len(entries)), 2):
        yield entries[a][a], entries[b][b], entries[a][b], entries[b][a]


def missing_pair(bottom: HomTable, top: HomTable, genus: int) -> Pair | None:
    """The smallest four dimensions, those of H^* Hom_+ of (a, a), (b, b), (a, b) and (b, a) for different classes a and
    b of the bottom knot, such that no ordered pair of different classes of the top knot has them with 2 genus added in
    degree 1. None if there are none. Entry [i][j] of a table is {k: dim H^k Hom_+(e_i, e_j)}, with one augmentation e_i
    from each class."""
    available = set(_pairs(top))
    return min((pair for pair in _pairs(bottom)
                if tuple(_enlarged(dimensions, 1, 2 * genus) for dimensions in pair) not in available), default=None)


def _missing_pair_of_knots(bottom: _KnotOverField, top: _KnotOverField, genus: int, max_classes: int) -> Pair | None:
    """missing_pair for two knots that pass HOMOLOGY. Raises _OverLimit if the top knot has too many classes. The bottom
    knot has at most as many, since it passes HOMOLOGY."""
    n_bottom, n_top = (sum(knot.counts.values()) for knot in (bottom, top))
    if n_bottom < 2:
        return None
    if n_top > max_classes:
        raise _OverLimit(f"the top knot has {n_top} classes of augmentations over F_{top.base.coeff_mod}, more than "
                         f"max_classes = {max_classes}")
    return missing_pair(_hom_table(bottom), _hom_table(top), genus)


# ---- the test ----

def _check_primes(primes: Sequence[int]) -> None:
    """Raise TypeError or ValueError unless primes is a sequence of different primes."""
    if not isinstance(primes, Sequence):
        raise TypeError(f"primes must be a sequence of primes, such as (2, 3), not {primes!r}")
    for p in primes:
        if not isinstance(p, int) or isinstance(p, bool):
            raise TypeError(f"primes must be integers, not {p!r}")
        if not isprime(p):
            raise ValueError(f"Each p in primes must be prime, not {p}")
    if len(set(primes)) != len(primes):
        raise ValueError(f"primes lists a prime twice: {primes}")


def _check_limit(name: str, limit: int) -> None:
    """Raise TypeError or ValueError unless limit is an integer that is at least 0."""
    if not isinstance(limit, int) or isinstance(limit, bool):
        raise TypeError(f"{name} must be an integer, not {limit!r}")
    if limit < 0:
        raise ValueError(f"{name} must be at least 0, not {limit}")


def cobordism_test(bottom: PlatDiagram, top: PlatDiagram, *, primes: Sequence[int] = (2,),
                   max_augmentations: int = 20_000, max_classes: int = 100) -> CobordismResult:
    """Look for a published reason why there is no exact Lagrangian cobordism of Maslov number 0, connected and
    orientable, from the Legendrian knot bottom up to the Legendrian knot top (module docstring).

    The order of the two knots matters. If the obstruction of the result is not None, there is no such cobordism. If it
    is None, no reason was found, which does not mean that a cobordism exists. The first test that finds a reason ends
    the function. The tests are:

    1. TB: tb of the top knot is at least tb of the bottom knot. This also gives the genus g.
    2. ALEXANDER, only for g = 0: the condition of Fox and Milnor on the Alexander polynomials of concordant knots. For
       g > 0 it does not apply, and the result lists it neither in tested nor in skipped.
    3. RULINGS: the inequality of the graded ruling polynomials, for every prime power q.
    4. HOMOLOGY, over F_p for each p in primes: the numbers of homotopy classes of augmentations with each linearized
       homology.
    5. PAIRS, over F_p for each p in primes, after HOMOLOGY for all of them: the dimensions of H^* Hom_+ for the pairs
       of classes.

    A test that a limit leaves out is in skipped, with the reason. If the bottom knot has no graded ruling, it has no
    augmentations, and HOMOLOGY and PAIRS count as done for every p, whatever the limits. If HOMOLOGY is skipped for a
    p, so is PAIRS. Otherwise PAIRS counts as done if the bottom knot has fewer than two classes. The two diagrams do
    not change.

    :param primes: the primes p, in the order in which they are tried. With none, HOMOLOGY and PAIRS are left out
    :param max_augmentations: the most augmentations over F_p that either knot may have for HOMOLOGY and PAIRS. Their
        number is known before they are listed (augmentation_number). A sweep of the front that reaches a limit of its
        own (SweepLimitError) leaves the tests out too
    :param max_classes: the most homotopy classes of augmentations that either knot may have for PAIRS, which computes
        H^* Hom_+ for every pair of them

    Raises TypeError for anything but two PlatDiagrams, ValueError for a link, with 1-handles and for a rotation number
    other than 0, and TypeError or ValueError for a p that is not prime or given twice and for a wrong limit. The primes
    are checked first of all. RuntimeError means that two ways to find the same number disagree, which would be a bug.

    >>> cobordism_test(PlatDiagram(4, [1, 1, 1]), PlatDiagram(2, [])).obstruction.name    # a trefoil and the unknot
    'TB'
    """
    _check_primes(primes)
    _check_limit('max_augmentations', max_augmentations)
    _check_limit('max_classes', max_classes)
    for pd in (bottom, top):
        _check_knot(pd)
    bottom, top = _working_copy(bottom), _working_copy(top)
    tb = bottom.knots[0]['tb'], top.knots[0]['tb']
    tested = [CobordismStep(CobordismReason.TB)]
    skipped: list[SkippedStep] = []

    def answer(obstruction: CobordismReason | None, **data: Any) -> CobordismResult:
        return CobordismResult(obstruction, tb, tested=tuple(tested), skipped=tuple(skipped), **data)

    if tb[1] < tb[0]:
        return answer(CobordismReason.TB)
    genus, remainder = divmod(tb[1] - tb[0], 2)
    if remainder:
        raise RuntimeError(f"tb of a knot with rotation number 0 is odd, but the two knots have tb {tb}")

    if genus == 0:
        tested.append(CobordismStep(CobordismReason.ALEXANDER))
        polynomials = alexander_polynomial(bottom), alexander_polynomial(top)
        if not satisfies_fox_milnor(*map(_coefficients, polynomials)):
            return answer(CobordismReason.ALEXANDER, genus=genus, polynomials=polynomials)

    tested.append(CobordismStep(CobordismReason.RULINGS))
    bottom_rulings = _graded_rulings(bottom)
    q = failing_prime_power(bottom_rulings, _graded_rulings(top), genus)
    if q is not None:
        return answer(CobordismReason.RULINGS, genus=genus, q=q)

    if not bottom_rulings:    # no augmentations over any field
        tested += [CobordismStep(test, p) for test in (CobordismReason.HOMOLOGY, CobordismReason.PAIRS) for p in primes]
        return answer(None, genus=genus)

    over_field: dict[int, tuple[_KnotOverField, _KnotOverField]] = {}
    for p in primes:
        try:
            over_field[p] = knots = _both_over_field(bottom, top, p, max_augmentations)
        except (_OverLimit, SweepLimitError) as error:
            skipped.append(SkippedStep(CobordismReason.HOMOLOGY, p, str(error)))
            continue
        tested.append(CobordismStep(CobordismReason.HOMOLOGY, p))
        homology = homology_shortage(knots[0].counts, knots[1].counts, genus)
        if homology is not None:
            counts = knots[0].counts[homology], knots[1].counts.get(_enlarged(homology, 0, 2 * genus), 0)
            return answer(CobordismReason.HOMOLOGY, genus=genus, p=p, homology=dict(homology), class_counts=counts)

    for p in primes:
        if p not in over_field:
            skipped.append(SkippedStep(CobordismReason.PAIRS, p, f"HOMOLOGY was skipped over F_{p}"))
            continue
        try:
            pair = _missing_pair_of_knots(*over_field[p], genus, max_classes)
        except _OverLimit as error:
            skipped.append(SkippedStep(CobordismReason.PAIRS, p, str(error)))
            continue
        tested.append(CobordismStep(CobordismReason.PAIRS, p))
        if pair is not None:
            return answer(CobordismReason.PAIRS, genus=genus, p=p, pair=tuple(map(dict, pair)))
    return answer(None, genus=genus)
