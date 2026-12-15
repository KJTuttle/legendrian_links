"""Sparse integer matrices: ranks modulo primes, ranks over Q certified by fraction-free elimination, and persistence
ranks of a weight-filtered complex."""
from __future__ import annotations

from bisect import bisect_left, bisect_right
from collections import defaultdict
from collections.abc import KeysView
from dataclasses import dataclass, field
from fractions import Fraction
from math import gcd
from typing import TYPE_CHECKING, Any

if TYPE_CHECKING:
    from legendrian_links.surgery.cyclic_complex import CyclicComplex
    from legendrian_links.surgery.hochschild import HochschildComplex
    from legendrian_links.surgery.laurent import LaurentHochschildComplex


@dataclass
class SparseMatrix:
    """A matrix stored by columns: columns[j] maps a row index to a nonzero integer entry.

    row_labels, when given, names each row (for the cyclic complex, the canonical word of that row)."""
    columns: list[dict[int, int]]
    n_rows: int
    row_labels: list | None = field(default=None)

    @property
    def n_columns(self) -> int:
        """The number of columns."""
        return len(self.columns)

    def restrict_rows(self, rows: set[int]) -> SparseMatrix:
        """The same matrix with every row outside the set `rows` set to zero."""
        return SparseMatrix([{i: v for i, v in col.items() if i in rows} for col in self.columns], self.n_rows,
                            self.row_labels)

    def to_dense(self) -> list[list[int]]:
        """The matrix as a dense list of rows."""
        dense = [[0] * self.n_columns for _ in range(self.n_rows)]
        for j, col in enumerate(self.columns):
            for i, v in col.items():
                dense[i][j] = v
        return dense


class FilteredComplex:
    """The matrices of a weight-filtered complex, for subclasses with basis(degree, max_weight) (a list of elements)
    and boundary(element) ({element: nonzero integer coefficient}). CyclicComplex and HochschildComplex are two."""

    if TYPE_CHECKING:
        def basis(self, degree: int, max_weight: int) -> Any: ...
        def boundary(self, element: Any) -> Any: ...

    def matrix(self, degree: int, max_weight: int, row_index: Any = None) -> SparseMatrix:
        """The matrix of the differential on basis(degree, max_weight). Rows are numbered as their elements first
        appear, unless row_index ({element: row}) is given, in which case every target must be in it."""
        labels: list[Any] | None = None
        if row_index is None:
            row_index, labels = {}, []
        columns = []
        for element in self.basis(degree, max_weight):
            col = {}
            for target, v in self.boundary(element).items():
                if target not in row_index:
                    if labels is None:
                        raise KeyError(f"boundary term {target} is not in the given row index")
                    row_index[target] = len(labels)
                    labels.append(target)
                col[row_index[target]] = v
            columns.append(col)
        n_rows = len(labels) if labels is not None else len(row_index)
        return SparseMatrix(columns, n_rows, labels)

    def check_d_squared(self, degree: int, max_weight: int) -> list[Any]:
        """The basis elements of the given degree and weight cap with d(d(element)) != 0, computed in integers."""
        bad = []
        for element in self.basis(degree, max_weight):
            total: defaultdict[Any, int] = defaultdict(int)
            for e2, v in self.boundary(element).items():
                for e3, v3 in self.boundary(e2).items():
                    total[e3] += v * v3
            if any(total.values()):
                bad.append(element)
        return bad


DEFAULT_PRIMES = (2147483647, 2147483629)
# Matrices with at most this many columns have their rank recomputed exactly over Q.
DEFAULT_CERTIFY_BELOW = 2000


@dataclass(frozen=True)
class RankResult:
    """A rank and whether it was checked exactly over Q."""
    value: int
    certified: bool     # True when the value was recomputed exactly over Q


def _pivot_rows_mod_p(matrix: SparseMatrix, p: int) -> KeysView[int]:
    """The leading rows of the pivots that Gaussian elimination modulo the prime p finds on the columns of a
    SparseMatrix, where a column's leading row is the largest row index of a nonzero entry.

    Each column is reduced against the pivots found so far (keyed by their leading row) until it is zero or has a new
    leading row. The pivots span the column space and have distinct leading rows, so there are rank-many. For any
    split, the pivots led by a row >= split stay independent when the rows below split are set to zero, and the others
    vanish there, so their number is the rank of that restricted matrix."""
    pivots: dict[int, Any] = {}
    for column in matrix.columns:
        _add_column_mod_p(pivots, column, p)
    return pivots.keys()


def _add_column_mod_p(pivots: dict[int, dict[int, int]], column: dict[int, int], p: int) -> None:
    """Reduce one column modulo p against pivots ({leading row: pivot column}, changed in place) and keep it as a new
    pivot if it does not reduce to zero."""
    col = {i: v % p for i, v in column.items() if v % p}
    while col:
        lead = max(col)
        pivot = pivots.get(lead)
        if pivot is None:
            inv = pow(col[lead], p - 2, p)
            pivots[lead] = {i: (v * inv) % p for i, v in col.items()}
            return
        f = col[lead]
        for i, v in pivot.items():
            x = (col.get(i, 0) - f * v) % p
            if x:
                col[i] = x
            else:
                col.pop(i, None)


def rank_mod_p(matrix: SparseMatrix, p: int) -> int:
    """The rank of a SparseMatrix modulo the prime p, by Gaussian elimination on its columns (see _pivot_rows_mod_p)."""
    return len(_pivot_rows_mod_p(matrix, p))


def _pivot_rows_exact(matrix: SparseMatrix) -> KeysView[int]:
    """The leading rows of the pivots found over Q by fraction-free elimination over the integers, with the same
    meaning as in _pivot_rows_mod_p.

    A column is reduced by col <- a * col - b * pivot, which clears the leading entry without fractions, and then
    divided by the gcd of its entries to keep the integers small."""
    pivots: dict[int, Any] = {}
    for column in matrix.columns:
        _add_column_exact(pivots, column)
    return pivots.keys()


def _add_column_exact(pivots: dict[int, dict[int, int]], column: dict[int, int]) -> None:
    """Reduce one column over Q, without fractions, against pivots ({leading row: pivot column}, changed in place) and
    keep it as a new pivot if it does not reduce to zero."""
    col = {i: v for i, v in column.items() if v}
    while col:
        lead = max(col)
        pivot = pivots.get(lead)
        if pivot is None:
            pivots[lead] = col
            return
        a, b = pivot[lead], col[lead]
        g = gcd(a, b)
        a, b = a // g, b // g
        new = {i: a * v for i, v in col.items()}
        for i, v in pivot.items():
            x = new.get(i, 0) - b * v
            if x:
                new[i] = x
            else:
                new.pop(i, None)
        content = 0
        for v in new.values():
            content = gcd(content, v)
            if content == 1:
                break
        col = {i: v // content for i, v in new.items()} if content > 1 else new


def pivot_rows_by_prefix(matrix: SparseMatrix, ends: list[int], p: int = 0) -> list[list[Any]]:
    """For each end in `ends` (increasing), the sorted leading rows of the pivots of the first `end` columns of a
    SparseMatrix, modulo the prime p (or over Q when p is 0), in one pass over the columns.

    Column elimination only ever adds pivots, so the pivots after the first `end` columns are those of that prefix,
    and, as in _pivot_rows_mod_p, the number of them led by a row >= split is the rank of that prefix with the rows
    below split set to zero."""
    pivots: dict[int, Any] = {}
    out: list[list[Any]] = []
    j = 0
    for end in ends:
        while j < end:
            if p:
                _add_column_mod_p(pivots, matrix.columns[j], p)
            else:
                _add_column_exact(pivots, matrix.columns[j])
            j += 1
        out.append(sorted(pivots))
    return out


def reduce_with_chains(
    matrix: SparseMatrix, p: int = 0
) -> tuple[list[int | None], list[dict[int, Any]]]:
    """The column elimination of pivot_rows_by_prefix, keeping track of the combination of columns behind each
    reduced column: column j is reduced against the earlier columns whose pivots share its leading (largest) row, until
    that row is new or the column is zero. Returns (leads, chains): leads[j] is the leading row of the reduced column j,
    or None when it reduces to zero, and chains[j] ({column: coefficient}, with chains[j][j] = 1) is the combination of
    columns <= j that the matrix sends to the reduced column j. Coefficients are integers modulo the prime p, or
    Fractions when p is 0. This is the reduction R = D V of persistent homology."""
    leads: list[int | None] = []
    chains: list[dict[int, Any]] = []
    reduced: list[dict[int, Any]] = []
    by_lead: dict[int, int] = {}
    for j, column in enumerate(matrix.columns):
        if p:
            col: dict[int, Any] = {i: v % p for i, v in column.items() if v % p}
        else:
            col = {i: Fraction(v) for i, v in column.items() if v}
        chain: dict[int, Any] = {j: 1 if p else Fraction(1)}
        while col:
            lead = max(col)
            other = by_lead.get(lead)
            if other is None:
                break
            pivot = reduced[other]
            f = (col[lead] * pow(pivot[lead], p - 2, p)) % p if p else col[lead] / pivot[lead]
            for target, source in ((col, pivot), (chain, chains[other])):
                for i, v in source.items():
                    x = target.get(i, 0) - f * v
                    if p:
                        x %= p
                    if x:
                        target[i] = x
                    else:
                        target.pop(i, None)
        lead_row = max(col) if col else None
        if lead_row is not None:
            by_lead[lead_row] = j
        leads.append(lead_row)
        chains.append(chain)
        reduced.append(col)
    return leads, chains


def rank_exact(matrix: SparseMatrix) -> int:
    """The rank over Q of a SparseMatrix, by fraction-free elimination over the integers (see _pivot_rows_exact)."""
    return len(_pivot_rows_exact(matrix))


def rank_q(
    matrix: SparseMatrix, primes: tuple[int, int] = DEFAULT_PRIMES, certify_below: int = DEFAULT_CERTIFY_BELOW
) -> RankResult:
    """The rank over Q. The rank modulo p never exceeds it, and equals it for all but finitely many p, so the largest
    value over the primes is taken. When the matrix has at most certify_below columns it is recomputed exactly and
    certified; a disagreement raises."""
    if not any(matrix.columns):
        return RankResult(0, True)
    value = max(rank_mod_p(matrix, p) for p in primes) if primes else None
    if matrix.n_columns <= certify_below or value is None:
        exact = rank_exact(matrix)
        if value is not None and exact != value:
            raise ArithmeticError(f"rank over Q is {exact} but modulo {primes} it is {value}")
        return RankResult(exact, True)
    return RankResult(value, False)


class FilteredRanks:
    """Homology and persistence ranks of a weight-filtered complex, caching the eliminations they share.

    The complex `cx` needs basis(degree, cap), matrix(degree, cap) (whose row_labels name the target basis elements)
    and weight(element), with every differential lowering the weight, so that F_W, spanned by the basis elements of
    weight <= W, is a subcomplex. CyclicComplex and HochschildComplex are two. Every rank is a RankResult over Q, see
    rank_q.

    Each matrix is eliminated once per prime, with its rows numbered in order of weight, and only the leading rows of
    its pivots are kept. The rank of the matrix with the rows of weight <= W set to zero is then the number of pivots
    led by a row of weight > W (see _pivot_rows_mod_p), so one elimination gives that rank for every W.
    """

    def __init__(
        self,
        cx: HochschildComplex | CyclicComplex | LaurentHochschildComplex,
        primes: tuple[int, int] = DEFAULT_PRIMES,
        certify_below: int = DEFAULT_CERTIFY_BELOW,
    ) -> None:
        self.cx = cx
        self.primes = primes
        self.certify_below = certify_below
        self._pivots: dict[tuple[int, int], tuple[list[Any], list[list[Any]], list[Any] | None]] = {}

    def matrix(self, degree: int, cap: int) -> SparseMatrix:
        """The differential out of degree `degree` on F_cap, with its rows numbered in order of weight (ties in order
        of first appearance)."""
        m = self.cx.matrix(degree, cap)
        labels = m.row_labels
        assert labels is not None  # FilteredComplex.matrix labels the rows
        order = sorted(range(m.n_rows), key=lambda i: self.cx.weight(labels[i]))
        new_row = [0] * m.n_rows
        for new, old in enumerate(order):
            new_row[old] = new
        return SparseMatrix([{new_row[i]: v for i, v in col.items()} for col in m.columns], m.n_rows,
                            [labels[i] for i in order])

    def _eliminated(
        self, degree: int, cap: int
    ) -> tuple[list[Any], list[list[Any]], list[Any] | None]:
        """(row weights in order, sorted pivot rows for each prime, sorted pivot rows over Q or None) for
        matrix(degree, cap). The exact elimination is done when the matrix has at most certify_below columns."""
        key = (degree, cap)
        if key not in self._pivots:
            m = self.matrix(degree, cap)
            assert m.row_labels is not None
            row_weights = [self.cx.weight(r) for r in m.row_labels]
            mod_p = [sorted(_pivot_rows_mod_p(m, p)) for p in self.primes]
            exact = None
            if m.n_columns <= self.certify_below or not self.primes:
                exact = sorted(_pivot_rows_exact(m))
            self._pivots[key] = (row_weights, mod_p, exact)
        return self._pivots[key]

    def _rank_above(self, degree: int, cap: int, weight: int | None = None) -> RankResult:
        """The rank over Q of matrix(degree, cap) with every row of weight <= `weight` set to zero (no row, when
        `weight` is None), as a RankResult: the largest value over the primes, certified as in rank_q."""
        row_weights, mod_p, exact = self._eliminated(degree, cap)
        split = 0 if weight is None else bisect_right(row_weights, weight)
        if split == len(row_weights):
            return RankResult(0, True)
        value = max(len(rows) - bisect_left(rows, split) for rows in mod_p) if mod_p else None
        if exact is not None:
            exact_value = len(exact) - bisect_left(exact, split)
            if value is not None and exact_value != value:
                raise ArithmeticError(f"rank over Q is {exact_value} but modulo {self.primes} it is {value}")
            return RankResult(exact_value, True)
        assert value is not None  # with no primes the exact rank is always computed
        return RankResult(value, False)

    def rank_d(self, degree: int, cap: int) -> RankResult:
        """The rank of matrix(degree, cap), as a RankResult."""
        return self._rank_above(degree, cap)

    def homology(self, degree: int, cap: int) -> RankResult:
        """dim H_k(F_cap) = dim F_cap - rank d_k - rank d_{k+1}, as a RankResult."""
        out, into = self.rank_d(degree, cap), self.rank_d(degree + 1, cap)
        return RankResult(len(self.cx.basis(degree, cap)) - out.value - into.value, out.certified and into.certified)

    def persistence(self, degree: int, cap: int, big_cap: int) -> RankResult:
        """The rank of H_k(F_cap) -> H_k(F_big_cap), as a RankResult. F_cap is zero for cap < 1, and with
        big_cap == cap this is dim H_k(F_cap).

        It equals dim Z_k(F_cap) - dim(B_k(F_big_cap) ∩ F_cap). The last term is rank B - the rank of B projected onto
        the basis elements of weight > cap, since that projection has kernel B ∩ F_cap.
        """
        if big_cap < cap:
            raise ValueError("big_cap must be at least cap")
        if cap < 1:
            return RankResult(0, True)
        if big_cap == cap:
            return self.homology(degree, cap)
        out, into = self.rank_d(degree, cap), self.rank_d(degree + 1, big_cap)
        projected = self._rank_above(degree + 1, big_cap, cap)
        cycles = len(self.cx.basis(degree, cap)) - out.value
        return RankResult(cycles - (into.value - projected.value),
                          out.certified and into.certified and projected.certified)


def persistence_rank(
    cx: CyclicComplex,
    degree: int,
    cap: int,
    big_cap: int,
    primes: tuple[int, int] = DEFAULT_PRIMES,
    certify_below: int = DEFAULT_CERTIFY_BELOW,
) -> RankResult:
    """The rank of H_k(F_cap) -> H_k(F_big_cap) for the filtered complex cx, as a RankResult; a one-off
    FilteredRanks.persistence. With big_cap == cap this is dim H_k(F_cap)."""
    return FilteredRanks(cx, primes, certify_below).persistence(degree, cap, big_cap)
