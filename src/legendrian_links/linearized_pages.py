"""The linearized homology of a plat in R^3 over F_p as one HTML page: the chords in columns by degree, with an arrow
for each coefficient of the linearized differential that is not 0, and then pairs of chords that cancel one at a time
until only the homology is left (algebra/cancelling.py). linearized_homology_page makes it from the template
data/linearized.html, and save_linearized_homology writes it as a file.

EN below is J. Etnyre and L. Ng, arXiv:1811.10966v5.

Conventions. For a plat with n strands and m crossings the chords have the numbers 1, ..., m for the crossings from the
left and m + 1, ..., m + n/2 for the right cusps from the top, as in dga.gradings. Every t_j is -1. For a knot this
misses no augmentation, as every graded augmentation of a knot to a field sends t to -1 (C. Leverson, arXiv:1403.4982,
Theorem 1.1). Degrees are integers. An augmentation e is Z-graded here: it is 0 on every chord of nonzero degree, and
e(d x) = 0 for every chord x (EN, Section 4.1). It is given by its values {number of a chord: value}, and a chord that
is not named has the value 0. Coefficients are integers c with -p/2 < c <= p/2.

The linearized differential is the linear part of f d f^-1 for f(x) = x + e(x) (EN, Section 4.1). So each term c w_1
... w_k of d x adds c e(w_1) ... e(w_{i-1}) e(w_{i+1}) ... e(w_k) to the coefficient of w_i, for each i (EN, Remark 4.9
for n = 1, which leaves out the signs). A letter that is twice in a word counts at each of its places.

The list. The number of all augmentations comes from the sweep of the front (aug_sweep.plat_count), and the list from
the solver of the DGA. So these are two methods, and a list that lacks an augmentation is noticed. Before a page is
written, check_page checks everything on it again, with code that is not that of algebra/cancelling.py.
"""
from __future__ import annotations

import operator
import os
from collections import Counter
from collections.abc import Iterable, Mapping, Sequence
from dataclasses import dataclass
from itertools import pairwise
from pathlib import Path
from typing import TYPE_CHECKING, Any, NamedTuple

import numpy as np
import sympy

from . import aug_sweep, utils
from .algebra.cancelling import Arrow, Cancelling, Step, balanced, cancel_pairs
from .algebra.complexes import DEGREE_VAR
from .pages import DATA_FOLDER, FRONT_PARTS, check_title, filled_template, polynomial_text, write_page
from .plat_diagram import PlatDiagram
from .utils import SweepLimitError

if TYPE_CHECKING:
    from sympy.core.expr import Expr

    from .algebra import DGA

TEMPLATE = DATA_FOLDER / 'linearized.html'
PER_POLYNOMIAL = 10             # augmentations shown for each polynomial
MAX_AUGMENTATIONS = 10_000      # augmentations of a plat, unless one of them is given
MAX_TERMS_SHOWN = 12            # terms of d x shown for one coefficient
CHECKED_AT_ONCE = 2_000         # augmentations whose matrices the check holds at once
SUBSCRIPTS = str.maketrans('0123456789', '₀₁₂₃₄₅₆₇₈₉')

Values = tuple[int, ...]        # the values 0, ..., p - 1 of an augmentation at the chords 1, 2, ...
Polynomial = tuple[tuple[int, int], ...]     # (degree, dimension) from high to low, without the dimensions 0


class Term(NamedTuple):
    """What a term of d x adds to the coefficient of its letter at place i, counted from 0: coefficient * factor, where
    factor is the product of the values of the other letters. Both are balanced."""
    coefficient: int
    word: tuple[int, ...]
    place: int
    factor: int


@dataclass(frozen=True)
class Linearized:
    """The linearized complex of one augmentation, and how it cancels. terms has every pair (x, y) with a term that is
    not 0, also if the terms add up to 0. arrows has the sums that are not 0."""
    values: Values
    terms: Mapping[Arrow, tuple[Term, ...]]
    arrows: Mapping[Arrow, int]
    cancelling: Cancelling


@dataclass(frozen=True)
class Group:
    """All augmentations with the same polynomial, in their order, and the first ones with their complexes."""
    polynomial: Polynomial
    members: tuple[Values, ...]
    shown: tuple[Linearized, ...]


class Found(NamedTuple):
    """The DGA, the groups in their order, and how many augmentations there are, or 1 if one was given."""
    dga: DGA
    groups: list[Group]
    number: int


# ---- what is given ----

def check_diagram(pd: PlatDiagram, coeff_mod: int) -> None:
    """Raises ValueError for a plat or a coeff_mod that this page is not made for: a plat with 1-handles, a coeff_mod
    that is not a prime, and a rotation number that is not 0."""
    if pd.has_one_handles():
        raise ValueError("The page of the linearized homology is for links in R^3, without 1-handles")
    if isinstance(coeff_mod, bool) or not isinstance(coeff_mod, int) or not sympy.isprime(coeff_mod):
        raise ValueError(f"The page of the linearized homology needs a field F_p, so coeff_mod has to be a prime, not "
                         f"{coeff_mod!r}")
    for j, knot in enumerate(pd.knots):
        if knot['rot'] != 0:
            raise ValueError(f"Component {j} has the rotation number {knot['rot']}, so t_{j} has the degree "
                             f"{-2 * knot['rot']}. A Z-graded augmentation needs the degree 0 for each t_j, "
                             "so there is none, and no linearized homology to show")


def _check_limits(per_polynomial: int, max_augmentations: int) -> None:
    """Raises ValueError for a limit that is not an integer from 1 on."""
    for name, limit in (('per_polynomial', per_polynomial), ('max_augmentations', max_augmentations)):
        if isinstance(limit, bool) or not isinstance(limit, int) or limit < 1:
            raise ValueError(f"{name} has to be an integer that is at least 1, not {limit!r}")


def _copy_in_r3(pd: PlatDiagram) -> PlatDiagram:
    """The same oriented link again, without disks. So pd and its DGA stay as they are, and its aug_fill_na does not
    count here."""
    return PlatDiagram(pd.n_strands, list(pd.front_crossings), orientation_flips=pd.orientation_flips, lazy_disks=True)


def _dga(plat: PlatDiagram, p: int, maslov_shifts: Sequence[int] | None) -> DGA:
    """The LCH DGA over F_p at t_j = -1 with these Maslov shifts. Its augmentations come from the solver when they are
    asked for. plat is a diagram of _copy_in_r3. SweepLimitError if the differential has too many terms."""
    try:
        plat.set_lch(coeff_mod=p, lazy_augs=True, lazy_bilin=True)
    except SweepLimitError as error:
        raise SweepLimitError("The front is too large for this page: its differential has too many terms", error.limit,
                              error.crossing) from None
    dga = plat.lch_dga_with_shifts(maslov_shifts, aug_method='solver', lazy_augs=True)
    dga.lin_only = True
    return dga


def _given_values(dga: DGA, augmentation: Mapping[int, int]) -> Values:
    """The values of the augmentation that was given, mod p. ValueError if it is none."""
    p, m = dga.coeff_mod, len(dga.gradings)
    values = [0] * m
    for chord, value in augmentation.items():
        try:
            number, reduced = operator.index(chord), operator.index(value) % p
        except TypeError:
            raise ValueError("augmentation has to have the form {number of a chord: integer}, and it has the entry "
                             f"{chord!r}: {value!r}") from None
        if not 1 <= number <= m:
            raise ValueError(f"augmentation names the chord {number}, and this plat has the chords 1 to {m}")
        values[number - 1] = reduced
    failure = dga.augmentation_failure(values)
    if failure is not None:
        raise ValueError(f"The given values are not a Z-graded augmentation over F_{p} with every t_j = -1: {failure}")
    return tuple(values)


# ---- all augmentations ----

def _number_of_augmentations(plat: PlatDiagram, p: int, maslov_shifts: Sequence[int] | None,
                             max_augmentations: int) -> int:
    """How many augmentations there are, from the sweep of the front. SweepLimitError if they are too many for the page
    or the front is too large to count them."""
    try:
        number = aug_sweep.plat_count(plat, p, maslov_shifts=maslov_shifts)
    except SweepLimitError as error:
        raise SweepLimitError("The front is too large to count its augmentations. One can give an augmentation, which "
                              "needs no count", error.limit, error.crossing) from None
    if number > max_augmentations:
        raise SweepLimitError(f"There are {number:,} Z-graded augmentations over F_{p}, more than max_augmentations "
                              f"= {max_augmentations:,}. One can give an augmentation or a larger max_augmentations",
                              'max_augmentations')
    return number


def _all_augmentations(dga: DGA) -> list[Values]:
    """Every augmentation, from the solver, sorted by the values at the chords 1, 2, ..."""
    dga.set_augmentations()
    return sorted(tuple(value % dga.coeff_mod for value in dga.exact_values(aug)) for aug in dga.augmentations or [])


def _as_augmentation(dga: DGA, values: Values) -> dict[Any, int]:
    return dict(zip(dga.gradings, values, strict=True))


def _polynomial(expression: Expr) -> Polynomial:
    """A Poincare polynomial of the DGA as (degree, dimension) from high to low."""
    terms = sympy.sympify(expression).as_coefficients_dict().items()
    return tuple(sorted(((int(term.as_powers_dict().get(DEGREE_VAR, 0)), int(number)) for term, number in terms
                         if number), reverse=True))


def _polynomials(dga: DGA, augmentations: Sequence[Values]) -> list[Polynomial]:
    """The polynomial of the linearized homology of each of these augmentations."""
    dga.augmentations = [_as_augmentation(dga, values) for values in augmentations]
    dga.set_all_bilin()
    return [_polynomial(dga.bilin_polys[i, i]) for i in range(len(augmentations))]


# ---- the complexes ----

def _terms(dga: DGA, values: Values) -> dict[Arrow, tuple[Term, ...]]:
    """What the terms of each d x add to the coefficient of each y, without what is 0. The terms are sorted by the
    length of their words, then by the words."""
    p = dga.coeff_mod
    found: dict[Arrow, list[Term]] = {}
    for x, terms in dga.indexed_differential_words()[1].items():
        for coefficient, word in terms:
            for place, y in enumerate(word):
                factor = 1
                for other in word[:place] + word[place + 1:]:
                    factor = factor * values[other] % p
                if coefficient * factor % p:
                    term = Term(balanced(coefficient, p), tuple(w + 1 for w in word), place, balanced(factor, p))
                    found.setdefault((x + 1, y + 1), []).append(term)
    return {arrow: tuple(sorted(found[arrow], key=lambda term: (len(term.word), term.word, term.place)))
            for arrow in sorted(found)}


def _degrees(dga: DGA) -> dict[int, int]:
    return dict(enumerate(dga.gradings.values(), 1))


def _linearized(dga: DGA, values: Values) -> Linearized:
    p = dga.coeff_mod
    terms = _terms(dga, values)
    sums = {arrow: balanced(sum(term.coefficient * term.factor for term in some), p) for arrow, some in terms.items()}
    arrows = {arrow: coefficient for arrow, coefficient in sums.items() if coefficient}
    return Linearized(values, terms, arrows, cancel_pairs(_degrees(dga), arrows, p))


def _groups(dga: DGA, augmentations: Sequence[Values], per_polynomial: int) -> list[Group]:
    """These augmentations by their polynomials. The groups are in the order of their first members."""
    members: dict[Polynomial, list[Values]] = {}
    for values, polynomial in zip(augmentations, _polynomials(dga, augmentations), strict=True):
        members.setdefault(polynomial, []).append(values)
    return [Group(polynomial, tuple(some), tuple(_linearized(dga, values) for values in some[:per_polynomial]))
            for polynomial, some in members.items()]


def _find(plat: PlatDiagram, p: int, augmentation: Mapping[int, int] | None, maslov_shifts: Sequence[int] | None,
          per_polynomial: int, max_augmentations: int) -> Found:
    """What the page shows, not checked yet. plat is a diagram of _copy_in_r3."""
    if augmentation is None:
        number = _number_of_augmentations(plat, p, maslov_shifts, max_augmentations)
        dga = _dga(plat, p, maslov_shifts)
        augmentations = _all_augmentations(dga)
    else:
        dga = _dga(plat, p, maslov_shifts)
        number, augmentations = 1, [_given_values(dga, augmentation)]
    return Found(dga, _groups(dga, augmentations, per_polynomial), number)


# ---- the check before the page is written. It uses nothing from algebra/cancelling.py but the types ----

def _require(condition: bool, what: str) -> None:
    if not condition:
        raise RuntimeError(f"The linearized homology is wrong, so no page is written: {what}")


def _image(chain: Mapping[int, int], arrows: Mapping[Arrow, int], p: int) -> dict[int, int]:
    """The differential of a chain {chord: coefficient}, with coefficients 1, ..., p - 1."""
    total: Counter[int] = Counter()
    for (x, y), coefficient in arrows.items():
        if x in chain:
            total[y] += chain[x] * coefficient
    return {y: c % p for y, c in total.items() if c % p}


def _rank(vectors: Iterable[Mapping[int, int]], p: int) -> int:
    """The rank of these vectors {place: entry} over F_p."""
    pivots: dict[int, dict[int, int]] = {}
    for vector in vectors:
        row = {place: entry % p for place, entry in vector.items() if entry % p}
        while row and min(row) in pivots:
            place = min(row)
            factor, pivot = row[place], pivots[place]
            row = {k: (row.get(k, 0) - factor * pivot.get(k, 0)) % p for k in row.keys() | pivot.keys()}
            row = {k: entry for k, entry in row.items() if entry}
        if row:
            inverse = pow(row[min(row)], p - 2, p)
            pivots[min(row)] = {k: entry * inverse % p for k, entry in row.items()}
    return len(pivots)


def _check_first_complex(dga: DGA, found: Linearized, name: str) -> None:
    """The values are an augmentation, and the complex is that of the DGA by its two own ways: sympy expressions and
    slots."""
    p, degrees = dga.coeff_mod, _degrees(dga)
    _require(dga.augmentation_failure(found.values) is None, f"{name} is no augmentation")
    number = {g: x for x, g in enumerate(dga.gradings, 1)}
    augmentation = _as_augmentation(dga, found.values)
    expressions = {(number[g], number[h]): int(c) % p
                   for g, d in dga.get_bilin_differential(augmentation, augmentation).items()
                   for h, c in sympy.sympify(d.expression).as_coefficients_dict().items() if c % p}
    slots: Counter[Arrow] = Counter()
    left, right = dga.bilinearized_factors(list(found.values))
    for (x, y, *_), before, after in zip(dga.bilinearized_slots(), left, right, strict=True):
        slots[x + 1, y + 1] += before * after
    arrows = {arrow: c % p for arrow, c in found.arrows.items()}
    _require(arrows == expressions == {arrow: c % p for arrow, c in slots.items() if c % p},
             f"the arrows of {name} are not the linearized differential")
    _require(all(-p < 2 * c <= p and c for c in found.arrows.values()), f"a coefficient of {name} is not balanced")
    sums = {arrow: sum(term.coefficient * term.factor for term in some) % p for arrow, some in found.terms.items()}
    _require({arrow: c for arrow, c in sums.items() if c} == arrows, f"the terms of {name} do not give its arrows")
    _require(all(degrees[y] == degrees[x] - 1 for x, y in arrows), f"an arrow of {name} does not lower the degree by 1")
    _require(not any(_image(_image({x: 1}, arrows, p), arrows, p) for x in degrees), f"d^2 is not 0 for {name}")


def _after_step(arrows: Mapping[Arrow, int], step: Step, p: int, name: str) -> dict[Arrow, int]:
    """The complex after a step, from the changes that the step names."""
    after = {arrow: c for arrow, c in arrows.items() if not set(arrow) & set(step.pair)}
    _require(len({change[:2] for change in step.changes}) == len(step.changes), f"{name} changes an arrow twice")
    for z, w, before, new in step.changes:
        _require(not {z, w} & set(step.pair) and before == arrows.get((z, w), 0) != new and -p < 2 * new <= p,
                 f"{name} has a wrong change of the arrow {z} -> {w}")
        after[z, w] = new
    return {arrow: c for arrow, c in after.items() if c}


def _check_steps(degrees: Mapping[int, int], found: Linearized, p: int, name: str) -> None:
    """Each step cancels the first arrow there is, and gives the right complex. For z that stays let g(z) = z - u^-1
    d(z, b) a. Then d(g(z)) = g(d'(z)), compared at all chords. As g(z) has z with the coefficient 1 and no other chord
    that stays, this holds for one d' only. At the end there is no arrow, and the cycle of each chord that is left is
    its image under all the g."""
    arrows, chords = dict(found.arrows), set(degrees)
    maps: list[dict[int, dict[int, int]]] = []
    for i, step in enumerate(found.cancelling.steps, 1):
        here = f"step {i} of {name}"
        top = max((degrees[x] for x, _ in arrows), default=None)
        first = min((arrow for arrow in arrows if degrees[arrow[0]] == top), default=None)
        _require(step.pair == first, f"{here} does not cancel the first arrow")
        a, b = step.pair
        _require(step.unit == arrows[a, b], f"{here} has a wrong coefficient of its pair")
        inverse = pow(step.unit, p - 2, p) if p > 2 else 1
        after = _after_step(arrows, step, p, here)
        chords -= {a, b}
        g = {z: {z: 1, a: -inverse * arrows.get((z, b), 0) % p} for z in chords}
        for z in chords:
            wanted: Counter[int] = Counter()
            for w, c in _image({z: 1}, after, p).items():
                for x, e in g[w].items():
                    wanted[x] += c * e
            _require(_image(g[z], arrows, p) == {x: c % p for x, c in wanted.items() if c % p},
                     f"{here} gives a wrong complex at chord {z}")
        maps.append(g)
        arrows = after
    _require(not arrows, f"{name} still has an arrow at the end")
    _require(found.cancelling.left == tuple(sorted(chords)), f"{name} has wrong chords at the end")
    _require(len(found.cancelling.cycles) == len(chords), f"{name} has a wrong number of cycles")
    for z, cycle in zip(found.cancelling.left, found.cancelling.cycles, strict=True):
        chain = {z: 1}
        for g in reversed(maps):
            total: Counter[int] = Counter()
            for w, c in chain.items():
                for x, e in g[w].items():
                    total[x] += c * e
            chain = {x: c % p for x, c in total.items() if c % p}
        _require({x: c % p for x, c in cycle} == chain, f"{name} has a wrong cycle for chord {z}")


def _check_end(dga: DGA, found: Linearized, polynomial: Polynomial, name: str) -> None:
    """The chords that are left have the numbers of the homology in each degree, and their cycles are cycles of the
    first complex that are linearly independent modulo the image of d."""
    p, degrees = dga.coeff_mod, _degrees(dga)
    augmentation = _as_augmentation(dga, found.values)
    left = Counter(degrees[z] for z in found.cancelling.left)
    _require(polynomial == tuple(sorted(left.items(), reverse=True))
             == _polynomial(dga.bilin_poincare_poly(augmentation, augmentation)), f"{name} has a wrong polynomial")
    cycles = [dict(cycle) for cycle in found.cancelling.cycles]
    for z, cycle in zip(found.cancelling.left, cycles, strict=True):
        _require(all(degrees[x] == degrees[z] for x in cycle) and all(-p < 2 * c <= p and c for c in cycle.values()),
                 f"{name} has a wrong cycle for chord {z}")
        _require(not _image(cycle, found.arrows, p), f"in {name} the cycle for chord {z} is none")
    boundaries = [_image({x: 1}, found.arrows, p) for x in degrees]
    _require(_rank([*boundaries, *cycles], p) == _rank(boundaries, p) + len(cycles),
             f"the cycles of {name} are linearly dependent in the homology")


def _table(augmentations: Sequence[Values], p: int) -> np.ndarray:
    """The values as a table with a row for each augmentation. Products of two values fit into its entries."""
    return np.array(augmentations, dtype=np.int64 if p < 2 ** 31 else object)


def _products(table: np.ndarray, coefficient: int, letters: Sequence[int], p: int) -> np.ndarray:
    """coefficient times the values of these letters, for each row of the table, mod p."""
    product = np.full(len(table), coefficient % p, dtype=table.dtype)
    for y in letters:
        product = product * table[:, y] % p
    return product


def _are_augmentations(dga: DGA, table: np.ndarray) -> bool:
    """Whether every row of the table is an augmentation."""
    p = dga.coeff_mod
    _, words = dga.indexed_differential_words()
    for x, (degree, constant) in enumerate(zip(dga.gradings.values(), dga.differential_constants(), strict=True)):
        if degree != 0 and table[:, x].any():
            return False
        image = _products(table, constant, (), p)
        for coefficient, word in words[x]:
            image = (image + _products(table, coefficient, word, p)) % p
        if image.any():
            return False
    return True


def _powers(values: np.ndarray, exponent: int, p: int) -> np.ndarray:
    """values ** exponent mod p, entry by entry."""
    result = np.full(values.shape, 1, dtype=values.dtype)
    while exponent:
        if exponent % 2:
            result = result * values % p
        values = values * values % p
        exponent //= 2
    return result


def _ranks(matrices: np.ndarray, p: int) -> np.ndarray:
    """The rank over F_p of each of the matrices [k, row, column], which are changed."""
    ranks = np.zeros(len(matrices), dtype=np.int64)
    every = np.arange(len(matrices))
    is_used = np.zeros(matrices.shape[:2], dtype=bool)
    for column in range(matrices.shape[2]):
        entries = np.where(is_used, 0, matrices[:, :, column])
        pivots = (entries != 0).argmax(axis=1)
        has_pivot = entries[every, pivots] != 0
        inverses = _powers(entries[every, pivots], p - 2, p) if p > 2 else entries[every, pivots]
        pivot_rows = matrices[every, pivots] * inverses[:, None] % p
        entries[every, pivots] = 0
        entries[~has_pivot] = 0
        matrices = (matrices - entries[:, :, None] * pivot_rows[:, None, :]) % p
        is_used[every[has_pivot], pivots[has_pivot]] = True
        ranks += has_pivot
    return ranks


def _polynomials_from_ranks(dga: DGA, table: np.ndarray) -> list[Polynomial]:
    """The polynomials of these augmentations again, from the words of the DGA and the ranks of all matrices of a degree
    at once."""
    p, degrees = dga.coeff_mod, list(dga.gradings.values())
    _, words = dga.indexed_differential_words()
    dimensions = {k: np.full(len(table), degrees.count(k), dtype=np.int64) for k in set(degrees)}
    for k in dimensions:
        if k - 1 not in dimensions:
            continue
        rows = [x for x, degree in enumerate(degrees) if degree == k]
        column = {y: i for i, y in enumerate(y for y, degree in enumerate(degrees) if degree == k - 1)}
        matrices = np.zeros((len(table), len(rows), len(column)), dtype=table.dtype)
        for i, x in enumerate(rows):
            for coefficient, word in words[x]:
                for place, y in enumerate(word):
                    if y in column:
                        adds = _products(table, coefficient, word[:place] + word[place + 1:], p)
                        matrices[:, i, column[y]] = (matrices[:, i, column[y]] + adds) % p
        ranks = _ranks(matrices, p)
        dimensions[k] -= ranks
        dimensions[k - 1] -= ranks
    from_high = sorted(dimensions, reverse=True)
    return [tuple((k, number) for k, number in zip(from_high, row, strict=True) if number)
            for row in zip(*(dimensions[k].tolist() for k in from_high), strict=True)]


def _check_groups(dga: DGA, groups: Sequence[Group], number: int, per_polynomial: int) -> None:
    """The groups have every augmentation once and in the right order, as number says how many there are. Each one has
    the polynomial of its group, and the page shows the first ones of every group."""
    members = [values for group in groups for values in group.members]
    polynomials = [group.polynomial for group in groups for _ in group.members]
    _require(len(members) == number, f"the list has {len(members):,} augmentations, and there are {number:,}")
    _require(len(set(members)) == number, "an augmentation is there twice")
    for start in range(0, number, CHECKED_AT_ONCE):
        table = _table(members[start:start + CHECKED_AT_ONCE], dga.coeff_mod)
        _require(_are_augmentations(dga, table), "the list has values that are no augmentation")
        _require(_polynomials_from_ranks(dga, table) == polynomials[start:start + CHECKED_AT_ONCE],
                 "an augmentation is counted for a wrong polynomial")
    _require(all(one < other for group in groups for one, other in pairwise(group.members)),
             "the augmentations of a polynomial are not in their order")
    _require(all(group.members for group in groups) and len({group.polynomial for group in groups}) == len(groups)
             and all(one.members[0] < other.members[0] for one, other in pairwise(groups)),
             "the polynomials are not in their order, or one of them is there twice")
    for group in groups:
        _require(tuple(found.values for found in group.shown) == group.members[:per_polynomial],
                 "the page does not show the first augmentations of a polynomial")


def check_page(dga: DGA, groups: Sequence[Group], number: int, per_polynomial: int) -> None:
    """Check everything that the page shows. number is how many augmentations there are, or 1 if one was given.

    :raises RuntimeError: if something is wrong
    """
    _check_groups(dga, groups, number, per_polynomial)
    for group in groups:
        for found in group.shown:
            name = f"the augmentation {augmentation_text(found.values, dga.coeff_mod)}"
            _check_first_complex(dga, found, name)
            _check_steps(_degrees(dga), found, dga.coeff_mod, name)
            _check_end(dga, found, group.polynomial, name)


# ---- the sentences ----

def _signed(number: int) -> str:
    return str(number).replace('-', '−')


def _factor(number: int) -> str:
    """A number in a product, so with parentheses if it is negative."""
    return f'({_signed(number)})' if number < 0 else str(number)


def field_text(p: int) -> str:
    """The name of the field with p elements.

    >>> field_text(2)
    'F₂'
    """
    return 'F' + str(p).translate(SUBSCRIPTS)


def _counted(number: int, noun: str) -> str:
    return f"{number:,} {noun}{'' if number == 1 else 's'}"


def _listed(names: Iterable[object]) -> str:
    *first, last = map(str, names)
    return f"{', '.join(first)} and {last}" if first else last


def augmentation_text(values: Values, p: int) -> str:
    """The values that are not 0, in the form in which save_linearized_homology takes an augmentation.

    >>> augmentation_text((0, 1, 2), 3), augmentation_text((0, 0), 2)
    ('{2: 1, 3: -1}', '{}')
    """
    return str({chord: balanced(value, p) for chord, value in enumerate(values, 1) if value})


def _word_text(word: Sequence[int], n_chords: int) -> str:
    """A word of chords, for example (432), or with spaces if a plat has more than 9 chords."""
    return f"({('' if n_chords < 10 else ' ').join(map(str, word))})"


def term_text(term: Term, p: int, n_chords: int) -> str:
    """How a term of d x gives a part of a coefficient.

    >>> term_text(Term(1, (3, 4, 7), 0, 2), 5, 9)
    '(347), with ε(4)ε(7) = 2, gives 2'
    >>> term_text(Term(2, (3,), 0, 1), 5, 9), term_text(Term(1, (3, 2, 3), 2, 2), 5, 10)
    ('2(3) gives 2', '(3 2 3), for its letter 3 at place 3, with ε(3)ε(2) = 2, gives 2')
    """
    sign = {1: '', -1: '−'}.get(term.coefficient, _signed(term.coefficient))
    text = sign + _word_text(term.word, n_chords)
    letter = term.word[term.place]
    others = term.word[:term.place] + term.word[term.place + 1:]
    gives = f"gives {_signed(balanced(term.coefficient * term.factor, p))}"
    if not others:
        return f"{text} {gives}"
    if letter in others:
        text += f", for its letter {letter} at place {term.place + 1}"
    return f"{text}, with {''.join(f'ε({other})' for other in others)} = {_signed(term.factor)}, {gives}"


def _change_text(arrows: Mapping[Arrow, int], step: Step, change: Sequence[int]) -> str:
    """The formula of a change with its numbers."""
    (a, b), (z, w, before, after) = step.pair, change
    what = ("this arrow vanishes" if after == 0 else "this arrow is new" if before == 0 else "this arrow changes")
    product = f"{_factor(arrows[z, b])} · {_factor(step.unit)}⁻¹ · {_factor(arrows[a, w])}"
    return f"{z} → {w}: {_signed(before)} − {product} = {_signed(after)}, so {what}"


def _step_text(arrows: Mapping[Arrow, int], step: Step, p: int) -> str:
    """Which pair cancels and why, and which arrows go with it."""
    a, b = step.pair
    inverse = _signed(balanced(pow(step.unit, -1, p), p))
    text = (f"The chords {a} and {b} cancel, because the coefficient {_signed(step.unit)} of the arrow {a} → {b} is "
            f"invertible in {field_text(p)}, with the inverse {_factor(step.unit)}⁻¹ = {inverse}.")
    # With spaces at which a line does not break
    others = [f"{x}\u00a0→\u00a0{y}" for x, y in sorted(arrows) if {x, y} & {a, b} and (x, y) != (a, b)]
    if others:
        text += f" All other arrows at these two chords go away with them: {_listed(others)}."
    if not step.changes:
        text += " No arrow between other chords changes."
    return text


def _group_text(polynomial: Polynomial, number: int, shown: int, is_given: bool) -> str:
    """The heading of a group in the list."""
    text = f"{polynomial_text(dict(polynomial), 'q')}: "
    if is_given:
        return f"{text}the given augmentation"
    text += _counted(number, 'augmentation')
    if shown < number:
        text += f", the first {'one is' if shown == 1 else f'{shown:,} are'} shown"
    return text


def _homology_text(polynomial: Polynomial, degrees: Mapping[int, int], left: Sequence[int]) -> str:
    """How the polynomial comes about from the chords that are left."""
    if not left:
        return "No chord is left, so the linearized homology is 0 and P = 0."
    parts = []
    for degree, number in polynomial:
        chords = [z for z in left if degrees[z] == degree]
        parts.append(f"{_counted(number, 'chord')} of degree {_signed(degree)} ({_listed(chords)})")
    return (f"Left {'is' if len(left) == 1 else 'are'} {_listed(parts)}. Each chord of degree k adds qᵏ, so "
            f"P(q) = {polynomial_text(dict(polynomial), 'q')}.")


# What the page shows, for someone who knows the DGA of a front
DEFINITIONS = (
    "The linearized differential for an augmentation ε takes each term of ∂x at each of its letters y and replaces the "
    "other letters by their values under ε, and an arrow x → y means that y then has a coefficient d(x, y) that is not "
    "0 (J. Etnyre and L. Ng, arXiv:1811.10966v5, Section 4.1 and Remark 4.9).",
    "Two chords a and b with an arrow a → b cancel without a change of the homology: they go away with all their "
    "arrows, and d(z, w) becomes d(z, w) − d(z, b) · d(a, b)⁻¹ · d(a, w) for all other chords z and w (D. Bar-Natan, "
    "arXiv:math/0606318v1, Lemma 4.2).",
)


def _chords_text(plat: PlatDiagram) -> str:
    """Which chords have which numbers."""
    def named(first: int, last: int) -> str:
        return f"{first} {'and' if last == first + 1 else 'to'} {last}"

    m, cusps = len(plat.front_crossings), plat.n_strands // 2
    parts = [] if m == 0 else ["chord 1 is the crossing" if m == 1 else
                               f"chords {named(1, m)} are the crossings from the left"]
    parts.append(f"chord {m + 1} is the right cusp" if cusps == 1 else
                 f"chords {named(m + 1, m + cusps)} are the right cusps from the top")
    text = ", and ".join(parts)
    return f"{text[0].upper()}{text[1:]}."


def _links_text(plat: PlatDiagram, p: int, maslov_shifts: Sequence[int] | None) -> str:
    shifts = utils.component_shifts(maslov_shifts, plat.n_components)
    text = (f"This is a link with {plat.n_components} components. The degrees of the chords between two components "
            f"depend on the Maslov potentials of the components, and so does everything here. The shifts used here are "
            f"maslov_shifts = {shifts}.")
    if p > 2:
        text += " Only every t_j = −1 is used here. Other units t_j can have other augmentations."
    return text


def _meaning_text(plat: PlatDiagram, is_given: bool) -> str:
    """What one polynomial says, and what all of them say."""
    text = "One augmentation gives one polynomial."
    if is_given:
        text += " This page shows only the augmentation that was given, and others may give other polynomials."
    if plat.n_components == 1:
        text += (" For a knot, the set of the polynomials over all Z-graded augmentations is an invariant "
                 "(Etnyre and Ng, Theorem 4.2). A Z-graded augmentation of a knot to a field always has ε(t) = −1 "
                 "(C. Leverson, arXiv:1403.4982, Theorem 1.1), so none is missed here by the choice of t.")
    return text


def _summary(plat: PlatDiagram, p: int, maslov_shifts: Sequence[int] | None, number: int, is_given: bool) -> list[str]:
    """The sentences about this plat, its augmentations and their number."""
    lines = [f"The plat has {plat.n_strands} strands and front_crossings = {list(plat.front_crossings)}. "
             f"{_chords_text(plat)}"]
    here = f"over the field {field_text(p)} with every t_j = −1"
    if is_given:
        text = f"One Z-graded augmentation {here} was given. How many there are was not counted."
    elif number:
        text = f"There {'is' if number == 1 else 'are'} {_counted(number, 'Z-graded augmentation')} {here}."
    else:
        text = f"There is no Z-graded augmentation {here}, so there is no linearized homology to show."
    lines.append(f"{text} Z-graded means that ε is 0 on every chord of nonzero degree.")
    if plat.n_components > 1:
        lines.append(_links_text(plat, p, maslov_shifts))
    return lines


# ---- the page ----

def _steps_data(found: Linearized, p: int) -> list[dict[str, Any]]:
    """The steps for the page, each with its sentences. An arrow is [x, y, coefficient], a change [z, w, before,
    after]."""
    steps, arrows = [], dict(found.arrows)
    for i, step in enumerate(found.cancelling.steps, 1):
        steps.append({'pair': [*step.pair, step.unit], 'text': _step_text(arrows, step, p),
                      'changes': [{'arrow': change, 'text': _change_text(arrows, step, change)}
                                  for change in step.changes]})
        arrows = _after_step(arrows, step, p, f"step {i}")
    return steps


def _augmentation_data(found: Linearized, group: Group, degrees: Mapping[int, int], p: int) -> dict[str, Any]:
    first = [{'arrow': [x, y, found.arrows.get((x, y), 0)],
              'terms': [term_text(term, p, len(degrees)) for term in terms[:MAX_TERMS_SHOWN]],
              'more': max(0, len(terms) - MAX_TERMS_SHOWN)} for (x, y), terms in found.terms.items()]
    cancelling = found.cancelling
    return {'name': augmentation_text(found.values, p),
            'values': [[chord, balanced(value, p)] for chord, value in enumerate(found.values, 1) if value],
            'first': first, 'steps': _steps_data(found, p), 'left': cancelling.left, 'cycles': cancelling.cycles,
            'homology': _homology_text(group.polynomial, degrees, cancelling.left)}


def _page_data(title: str, plat: PlatDiagram, found: Found, maslov_shifts: Sequence[int] | None, is_given: bool
               ) -> dict[str, Any]:
    dga, groups, number = found
    p, degrees = dga.coeff_mod, _degrees(dga)
    return {'title': title, 'definitions': DEFINITIONS,
            'summary': _summary(plat, p, maslov_shifts, number, is_given),
            'meaning': _meaning_text(plat, is_given) if groups else None,
            'strands': plat.n_strands, 'places': plat.front_crossings, 'degrees': list(degrees.values()), 'p': p,
            'groups': [{'heading': _group_text(group.polynomial, len(group.members), len(group.shown), is_given),
                        'polynomial': polynomial_text(dict(group.polynomial), 'q'),
                        'augmentations': [_augmentation_data(one, group, degrees, p) for one in group.shown]}
                       for group in groups]}


def linearized_homology_page(pd: PlatDiagram, coeff_mod: int = 2, *, augmentation: Mapping[int, int] | None = None,
                             maslov_shifts: Sequence[int] | None = None, per_polynomial: int = PER_POLYNOMIAL,
                             max_augmentations: int = MAX_AUGMENTATIONS, title: str | None = None) -> str:
    """The page of save_linearized_homology as text, with the same arguments. check_page checks everything on it before
    it is made. Raises what save_linearized_homology raises, except for FileExistsError.

    >>> import legendrian_links as ll
    >>> trefoil = ll.PlatDiagram(n_strands=4, front_crossings=[1, 1, 1], lazy_disks=True)
    >>> linearized_homology_page(trefoil, coeff_mod=3, title='The trefoil')[:15]
    '<!DOCTYPE html>'
    """
    check_title(title)
    check_diagram(pd, coeff_mod)
    _check_limits(per_polynomial, max_augmentations)
    plat = _copy_in_r3(pd)
    found = _find(plat, coeff_mod, augmentation, maslov_shifts, per_polynomial, max_augmentations)
    check_page(found.dga, found.groups, found.number, per_polynomial)
    title = "Linearized homology of a plat" if title is None else title
    data = _page_data(title, plat, found, maslov_shifts, augmentation is not None)
    return filled_template(TEMPLATE, title, data, FRONT_PARTS)


def save_linearized_homology(path: str | os.PathLike[str], pd: PlatDiagram, coeff_mod: int = 2, *,
                             augmentation: Mapping[int, int] | None = None, maslov_shifts: Sequence[int] | None = None,
                             per_polynomial: int = PER_POLYNOMIAL, max_augmentations: int = MAX_AUGMENTATIONS,
                             title: str | None = None, overwrite: bool = False) -> Path:
    """Write the linearized homology of a plat in R^3 over F_p, with every t_j = -1, as one HTML file. Returns the path.
    A browser shows the linearized complex of an augmentation and then cancels one pair of chords after the other until
    only the homology is left. The file needs no network and no other file, and pd stays as it is.

    The augmentations are Z-graded: they are 0 on every chord of nonzero degree. The page has every polynomial of the
    linearized homology, with the number of its augmentations and the first ones of them. If the plat has no Z-graded
    augmentation, it shows the front and says so. check_page checks everything on the page again before the file is
    written.

    :param coeff_mod: the prime p
    :param augmentation: show only this augmentation, {number of a chord: value}. The chords are numbered from 1, first
        the crossings from the left and then the right cusps from the top. A chord that is not named has the value 0
    :param maslov_shifts: for links, as in PlatDiagram.lch_dga_with_shifts
    :param per_polynomial: the most augmentations shown for each polynomial. The page says if there are more
    :param max_augmentations: the most augmentations that the plat may have. Not used with augmentation
    :param title: the title of the page
    :param overwrite: whether a file that is there already may be replaced
    :raises ValueError: for a plat with 1-handles or with a rotation number that is not 0, a coeff_mod that is not a
        prime, values that are no Z-graded augmentation, and maslov_shifts that this field does not allow
    :raises SweepLimitError: a ValueError, for more than max_augmentations augmentations, a front that is too large to
        count them, and a differential with too many terms. Only the first of these limits is an argument here
    :raises TypeError: if title is not a string
    :raises RuntimeError: if the check fails
    :raises FileExistsError: if the file is there and overwrite is False

    In all these cases nothing is written.

    >>> import tempfile
    >>> import legendrian_links as ll
    >>> trefoil = ll.PlatDiagram(n_strands=4, front_crossings=[1, 1, 1], lazy_disks=True)
    >>> with tempfile.TemporaryDirectory() as folder:
    ...     path = save_linearized_homology(Path(folder) / 'trefoil.html', trefoil, coeff_mod=3, augmentation={3: 1})
    ...     path.name, path.read_text(encoding='utf-8')[:15]
    ('trefoil.html', '<!DOCTYPE html>')
    """
    page = linearized_homology_page(pd, coeff_mod, augmentation=augmentation, maslov_shifts=maslov_shifts,
                                    per_polynomial=per_polynomial, max_augmentations=max_augmentations, title=title)
    return write_page(path, page, overwrite)
