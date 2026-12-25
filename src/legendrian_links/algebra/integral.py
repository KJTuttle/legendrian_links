"""Linearized and bilinearized contact homology over the integers, with its torsion, for Legendrian knots in R^3 with
rotation number 0.

An augmentation with values in Z is a ring map e from the DGA to Z that is 0 on the chords of nonzero degree and
satisfies e(d x) = 0 for every chord x (LN, Section 2.1). For a knot, e(t) = -1 (LN, Section 2.1, from Leverson's
theorem for fields). For two augmentations e_1 and e_2, the bilinearized differential sends a chord x to the sum, over
the words b_1 ... b_k of d x with their coefficients and over i, of

    e_1(b_1 ... b_(i-1)) e_2(b_(i+1) ... b_k) b_i

(BC, Section 2.3). For e_1 = e_2 it is the linearized differential (LN, Section 2.1; BC, Section 2.2). The collection of
the homologies over all augmentations, or over all ordered pairs, is a Legendrian invariant (BC, Sections 2.2 and 2.3).

For a chain complex of free abelian groups C_k of finite rank,

    H_k = ker d_k / im d_(k+1)

has rank dim C_k - rank d_k - rank d_(k+1), and its torsion is the sum of the Z/n over the invariant factors n > 1 of
the matrix of d_(k+1). The invariant factors of an integer matrix are the diagonal entries of its Smith normal form.

Everything is computed with Python integers, which have no largest value: floats round, and numpy integers overflow.

Sources:

- LN: R. Lipshitz and L. Ng, "Torsion in linearized contact homology for Legendrian knots", arXiv:2308.13482v2.
- BC: F. Bourgeois and S. Connolly, "On torsion in (bi)linearized Legendrian contact homology in dimension 3",
  arXiv:2510.22360v1.
"""
from __future__ import annotations

import operator
from collections.abc import Iterable, Iterator, Mapping, Sequence
from dataclasses import dataclass
from itertools import pairwise
from math import gcd, prod
from typing import TYPE_CHECKING, Any, NamedTuple

from ..surgery.sparse_rank import SparseMatrix
from .complexes import SparseGradedLayout

if TYPE_CHECKING:
    from sympy.core.symbol import Symbol

    from .dga import DGA

# ---- groups ----

@dataclass(frozen=True, repr=False)
class AbelianGroup:
    """The group Z^rank + Z/n_1 + ... + Z/n_s, with torsion = (n_1, ..., n_s), where every n_i is at least 2 and
    divides the next one. Every finitely generated abelian group has exactly one such form, so two groups are
    isomorphic exactly when they are equal here.

    >>> AbelianGroup(2, (3,)), AbelianGroup(0, (2, 12)), AbelianGroup()
    (Z^2 + Z/3, Z/2 + Z/12, 0)
    """
    rank: int = 0
    torsion: tuple[int, ...] = ()

    def __post_init__(self) -> None:
        """Raise TypeError or ValueError unless the group is given in the form above, with Python integers."""
        if not isinstance(self.torsion, tuple):
            raise TypeError(f"torsion must be a tuple, not {self.torsion!r}")
        if any(type(n) is not int for n in (self.rank, *self.torsion)):
            raise TypeError(f"rank and torsion must be Python integers, not {self.rank!r} and {self.torsion!r}")
        if self.rank < 0:
            raise ValueError(f"rank must be at least 0, not {self.rank}")
        if any(n < 2 for n in self.torsion) or any(b % a for a, b in pairwise(self.torsion)):
            raise ValueError(f"The numbers in torsion must be at least 2, and each must divide the next one, not "
                             f"{self.torsion}")

    def __repr__(self) -> str:
        free = [] if not self.rank else ['Z'] if self.rank == 1 else [f'Z^{self.rank}']
        return ' + '.join(free + [f'Z/{n}' for n in self.torsion]) or '0'


# ---- the invariant factors of a matrix ----

def _nearest_quotient(c: int, a: int) -> int:
    """An integer q with |c - q a| <= |a| / 2, for a != 0."""
    q = (2 * c + abs(a)) // (2 * abs(a))
    return q if a > 0 else -q


def _choose_pivot(columns: list[dict[int, int]]) -> tuple[int, int]:
    """The (row, column) of an entry of smallest absolute value, among nonempty columns without zero entries. Of these
    it takes one with the fewest products in the elimination step (Markowitz's rule), and then the first one."""
    row_sizes: dict[int, int] = {}
    for column in columns:
        for i in column:
            row_sizes[i] = row_sizes.get(i, 0) + 1
    _, _, j, i = min((abs(value), (row_sizes[i] - 1) * (len(column) - 1), j, i)
                     for j, column in enumerate(columns) for i, value in column.items())
    return i, j


def _clear_pivot(columns: list[dict[int, int]], i: int, j: int) -> bool:
    """Subtract multiples of column j from the other columns, and then of row i from the other rows, to make the pivot
    in row i and column j the only entry of its row and column. False if a remainder is left, which is then a nonzero
    entry smaller than the pivot."""
    pivot_column = columns[j]
    pivot = pivot_column[i]
    cleared = True
    for k, column in enumerate(columns):
        if k == j or i not in column:
            continue
        q = _nearest_quotient(column[i], pivot)
        for row, value in pivot_column.items():
            entry = column.get(row, 0) - q * value
            if entry:
                column[row] = entry
            else:
                column.pop(row, None)
        cleared = cleared and i not in column
    if not cleared:
        return False
    # Row i is now zero outside column j, so the row operations change column j only
    for row in [row for row in pivot_column if row != i]:
        entry = pivot_column[row] - _nearest_quotient(pivot_column[row], pivot) * pivot
        if entry:
            pivot_column[row] = entry
            cleared = False
        else:
            del pivot_column[row]
    return cleared


def divisibility_chain(numbers: Iterable[int]) -> tuple[int, ...]:
    """The numbers n_1, n_2, ..., each dividing the next one, for which the sum of the Z/n_i is isomorphic to the sum of
    the Z/n over the given positive integers n. There are as many as were given, so some can be 1.

    It replaces pairs (a, b) by (gcd(a, b), lcm(a, b)), which keeps Z/a + Z/b up to isomorphism.

    >>> divisibility_chain([4, 6, 10])
    (2, 2, 60)
    """
    chain = list(numbers)
    for i in range(len(chain)):
        for j in range(i + 1, len(chain)):
            divisor = gcd(chain[i], chain[j])
            chain[i], chain[j] = divisor, chain[i] // divisor * chain[j]
    return tuple(chain)


def invariant_factors(matrix: SparseMatrix) -> tuple[int, ...]:
    """The nonzero invariant factors of an integer matrix: positive, each dividing the next one, with the factors 1
    included, so that their number is the rank. The matrix does not change. TypeError for an entry that is not an
    integer.

    Row and column operations make the matrix diagonal. The pivot is always an entry of smallest absolute value, so the
    entries 1 and -1 come first. When a pivot does not divide its row and column, a smaller entry is left, so this ends.
    The diagonal entries need not divide each other, and divisibility_chain does that last step.

    >>> invariant_factors(SparseMatrix([{0: 2}, {1: 3}], n_rows=2))
    (1, 6)
    """
    columns = [{i: value for i, entry in column.items() if (value := operator.index(entry))}
               for column in matrix.columns]
    columns = [column for column in columns if column]
    pivots = []
    while columns:
        i, j = _choose_pivot(columns)
        if _clear_pivot(columns, i, j):
            pivots.append(abs(columns[j][i]))
            columns = [column for k, column in enumerate(columns) if k != j and column]
    return divisibility_chain(pivots)


# ---- the homology of a complex ----

def _check_complex(gradings: Mapping[int, int], columns: Mapping[int, Mapping[int, int]]) -> None:
    """Raise ValueError unless every generator has a degree, d lowers the degree by 1 and d^2 = 0."""
    for g, column in columns.items():
        for x in (g, *column):
            if x not in gradings:
                raise ValueError(f"Generator {x} is in the differential but has no degree")
        square: dict[int, int] = {}
        for x, c in column.items():
            if c and gradings[x] != gradings[g] - 1:
                raise ValueError(f"d of generator {g}, of degree {gradings[g]}, has a term in generator {x}, of degree "
                                 f"{gradings[x]}")
            for y, e in columns.get(x, {}).items():
                square[y] = square.get(y, 0) + c * e
        if any(square.values()):
            raise ValueError(f"The differential does not square to 0 on generator {g}, so there is no homology")


def homology_groups(gradings: dict[int, int], columns: Mapping[int, Mapping[int, int]]) -> dict[int, AbelianGroup]:
    """The homology {degree: group} over Z of the free chain complex with these generators, highest degree first. The
    degrees where it is 0 are left out.

    :param gradings: {generator: degree}
    :param columns: the differential {g: {x: coefficient of x in d(g)}}. Generators that are missing are sent to 0.

    ValueError unless every generator in columns has a degree, d lowers the degree by 1 and d^2 = 0.

    >>> homology_groups({0: 0, 1: 1, 2: 2}, {2: {1: 2}})    # the projective plane, with one cell in each degree
    {1: Z/2, 0: Z}
    """
    _check_complex(gradings, columns)
    if not gradings:
        return {}
    layout = SparseGradedLayout(gradings)
    factors = {}    # of d_k, from degree k to degree k - 1
    for k in layout.all_gradings:
        row_of = layout.row_of[k]
        factors[k] = invariant_factors(SparseMatrix(
            [{row_of[x]: c for x, c in columns.get(g, {}).items() if c} for g in layout.by_grading.get(k, [])],
            n_rows=len(row_of)))
    homology = {}
    for k in reversed(layout.all_gradings):
        into = factors.get(k + 1, ())
        rank = len(layout.by_grading.get(k, [])) - len(factors[k]) - len(into)
        homology[k] = AbelianGroup(rank, tuple(n for n in into if n > 1))
    return {k: group for k, group in homology.items() if group != AbelianGroup()}


# ---- the DGA of a knot ----

def check_supported(dga: DGA) -> None:
    """Raise ValueError unless dga can be the LCH DGA over Z of a knot in R^3 with rotation number 0, graded by Z and
    with t = -1, as PlatDiagram.set_lch(coeff_mod=0) makes it."""
    if dga.coeff_mod != 0:
        raise ValueError(f"Integer augmentations need a DGA over Z (coeff_mod 0), not over Z/{dga.coeff_mod}")
    if dga.grading_mod != 0:
        raise ValueError(f"Integer augmentations are for Z gradings (grading_mod 0), not grading_mod {dga.grading_mod}")
    if dga.commutative:
        raise ValueError("Integer augmentations need a non-commutative DGA: the commutative quotient forgets the order "
                         "of the letters, which the bilinearized differential depends on")
    if dga.homology_max_degree is not None:
        raise ValueError("Integer augmentations are for knots in R^3, without 1-handles, and this DGA is cut off in "
                         "high degrees (homology_max_degree), as with 1-handles")
    variables = list(dict.fromkeys([*dga.coefficient_gradings, *dga.coefficient_subs]))
    if not variables:
        raise ValueError("Integer augmentations are for the DGA of a knot, which has one variable t, and this DGA has "
                         "none")
    if len(variables) > 1:
        raise ValueError(f"Integer augmentations are for knots, not for links, and this DGA has the variables "
                         f"{variables}: an augmentation of a link need not send every t_j to -1 (Henry and Rutherford, "
                         f"arXiv:1308.4662)")
    t = variables[0]
    degree, value = dga.coefficient_gradings.get(t), dga.coefficient_subs.get(t)
    if degree != 0:
        raise ValueError(f"Integer augmentations need a knot with rotation number 0, where {t} has degree 0, not "
                         f"{degree}")
    if value != -1:
        raise ValueError(f"An integer augmentation of a knot sends {t} to -1, and this DGA has {t} = {value}")


def _augmentation_values(dga: DGA, aug: Mapping[Symbol, Any], name: str) -> list[int]:
    """The values of aug in the order of dga.gradings. ValueError if it is not an augmentation."""
    values = dga.exact_values(aug)
    failure = dga.augmentation_failure(values)
    if failure is not None:
        raise ValueError(f"{name} is not an augmentation: {failure}")
    return values


def integral_homology(
    dga: DGA, aug_1: Mapping[Symbol, Any], aug_2: Mapping[Symbol, Any] | None = None
) -> dict[int, AbelianGroup]:
    """The bilinearized homology {degree: group} over Z for the augmentations aug_1 (left factors) and aug_2 (right
    factors), highest degree first and without the degrees where it is 0. Without aug_2 it is the linearized homology of
    aug_1. An augmentation is {generator: integer}, and generators that are missing count as 0.

    ValueError for values that are not an augmentation, with the first generator where they fail, and for a DGA that
    check_supported refuses."""
    check_supported(dga)
    values_1 = _augmentation_values(dga, aug_1, 'aug_1')
    values_2 = values_1 if aug_2 is None else _augmentation_values(dga, aug_2, 'aug_2')
    left_1, _ = dga.bilinearized_factors(values_1)
    _, right_2 = dga.bilinearized_factors(values_2)
    gradings, _ = dga.indexed_differential_words()
    return homology_groups(gradings, dga._bilin_columns(left_1, right_2))


# ---- the search for augmentations ----

class _Equation(NamedTuple):
    """The equation e(d x) = 0 for a chord x of degree 1: the sum of coefficient * product of the values of the letters
    is 0. Generators are numbered by their position."""
    terms: tuple[tuple[tuple[int, ...], int], ...]    # (letters, coefficient), with no letters for the constant term
    chords: tuple[int, ...]    # the chords in it, in order

    def holds(self, values: Mapping[int, int]) -> bool:
        """Whether the equation is true for these values, one for each of its chords."""
        return sum(coefficient * prod(values[x] for x in letters) for letters, coefficient in self.terms) == 0


@dataclass(frozen=True)
class IntegralAugmentations:
    """The answer of integral_augmentations: augmentations with all values between -bound and bound. These are all of
    them if stopped_by is None. Otherwise it names the limit that stopped the search, 'max_augmentations' or
    'max_steps', and there can be more."""
    augmentations: tuple[dict[Symbol, int], ...]
    bound: int
    stopped_by: str | None = None

    @property
    def complete(self) -> bool:
        """Whether all the values between -bound and bound were searched."""
        return self.stopped_by is None


def _check_limit(name: str, limit: int) -> None:
    """Raise TypeError or ValueError unless limit is an integer that is at least 0."""
    if not isinstance(limit, int) or isinstance(limit, bool):
        raise TypeError(f"{name} must be an integer, not {limit!r}")
    if limit < 0:
        raise ValueError(f"{name} must be at least 0, not {limit}")


def _augmentation_equations(dga: DGA) -> list[_Equation]:
    """The different equations e(d x) = 0 for the chords x of degree 1, in the order of dga.gradings, without 0 = 0. The
    terms with a letter of nonzero degree are left out, since e is 0 there. For x of another degree every term of d x
    has such a letter. The values commute, so the letters are sorted and equal terms are added up."""
    gradings, words = dga.indexed_differential_words()
    constants = dga.differential_constants()
    equations: dict[_Equation, None] = {}    # a dict keeps the order
    for x, terms in words.items():
        if gradings[x] != 1:
            continue
        coefficients: dict[tuple[int, ...], int] = {(): constants[x]}
        for coefficient, word in terms:
            if all(gradings[y] == 0 for y in word):
                letters = tuple(sorted(word))
                coefficients[letters] = coefficients.get(letters, 0) + coefficient
        kept = tuple(sorted((letters, c) for letters, c in coefficients.items() if c))
        if kept:
            equations[_Equation(kept, tuple(sorted({y for letters, _ in kept for y in letters})))] = None
    return list(equations)


def _search(equations: Sequence[_Equation], chords: Sequence[int], bound: int) -> Iterator[tuple[int, ...] | None]:
    """A depth-first search for the values between -bound and bound of the chords that solve the equations. It yields
    None before each step, which gives one value to one chord, and the values of all the chords for each solution."""
    if any(not equation.chords for equation in equations):
        return    # a nonzero constant would have to be 0
    values: dict[int, int] = {}

    def next_chord() -> int | None:
        """The first open chord of the first equation with the fewest open chords. If no equation has one, the first
        open chord, and None if every chord has a value."""
        unsolved = [chords_left for equation in equations
                    if (chords_left := [x for x in equation.chords if x not in values])]
        return next((x for x in (min(unsolved, key=len) if unsolved else chords) if x not in values), None)

    def level(chord: int) -> tuple[int, Iterator[int], list[_Equation]]:
        """The chord, the values to try, and the equations in which it is the last open chord."""
        return chord, iter(range(-bound, bound + 1)), [
            equation for equation in equations
            if chord in equation.chords and all(x == chord or x in values for x in equation.chords)]

    chord = next_chord()
    if chord is None:
        yield ()
        return
    levels = [level(chord)]
    while levels:
        chord, to_try, equations_to_test = levels[-1]
        value = next(to_try, None)
        if value is None:
            levels.pop()
            del values[chord]
            continue
        yield None
        values[chord] = value
        if all(equation.holds(values) for equation in equations_to_test):
            following = next_chord()
            if following is None:
                yield tuple(values[x] for x in chords)
            else:
                levels.append(level(following))


def integral_augmentations(
    dga: DGA, bound: int, max_augmentations: int = 10_000, max_steps: int = 1_000_000
) -> IntegralAugmentations:
    """The integer augmentations of a knot with all values between -bound and bound.

    A knot can have infinitely many integer augmentations. The list is complete only for this bound, and only if the
    result says so (complete). So an empty list does not show that the knot has no integer augmentation. The list for
    one bound depends on the diagram: it is not an invariant of the knot.

    Each augmentation is {chord: int} with one entry for each chord of degree 0, in the order of dga.gradings. The list
    is sorted by these values, compared chord by chord in this order. If a limit stops the search, the list has the ones
    that were found first, sorted in the same way.

    The search goes depth first through the chords of degree 0, on the equations e(d x) = 0 for the chords x of
    degree 1. It takes the first equation with the fewest open chords and gives its first open chord the values from
    -bound up. After each value it tests the equations in which all chords now have values. Chords in no equation take
    every value.

    :param max_augmentations: the most augmentations to list. If there are exactly this many, the list is complete
    :param max_steps: the most steps, each of which gives one value to one chord

    ValueError for a DGA that check_supported refuses, and TypeError or ValueError for a wrong bound or limit.
    """
    check_supported(dga)
    for name, limit in (('bound', bound), ('max_augmentations', max_augmentations), ('max_steps', max_steps)):
        _check_limit(name, limit)
    generators = list(dga.gradings)
    chords = [i for i, g in enumerate(generators) if dga.gradings[g] == 0]
    found: list[tuple[int, ...]] = []
    steps = 0
    stopped_by = None
    for solution in _search(_augmentation_equations(dga), chords, bound):
        if solution is None:
            if steps == max_steps:
                stopped_by = 'max_steps'
                break
            steps += 1
        else:
            if len(found) == max_augmentations:
                stopped_by = 'max_augmentations'
                break
            found.append(solution)
    keys = [generators[i] for i in chords]
    return IntegralAugmentations(tuple(dict(zip(keys, solution, strict=True)) for solution in sorted(found)), bound,
                                 stopped_by)
