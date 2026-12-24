"""Homology over the integers: finitely generated abelian groups, with their torsion.

For a chain complex of free abelian groups C_k of finite rank,

    H_k = ker d_k / im d_(k+1)

has rank dim C_k - rank d_k - rank d_(k+1), and its torsion is the sum of the Z/n over the invariant factors n > 1 of
the matrix of d_(k+1). The invariant factors of an integer matrix are the diagonal entries of its Smith normal form.

Everything is computed with Python integers, which have no largest value: floats round, and numpy integers overflow.
"""
from __future__ import annotations

import operator
from collections.abc import Iterable, Mapping
from dataclasses import dataclass
from itertools import pairwise
from math import gcd

from ..surgery.sparse_rank import SparseMatrix
from .complexes import SparseGradedLayout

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
    """Raise ValueError unless d lowers the degree by 1 and d^2 = 0."""
    for g, column in columns.items():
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

    ValueError unless d lowers the degree by 1 and d^2 = 0.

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
