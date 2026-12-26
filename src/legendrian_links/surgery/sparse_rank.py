"""Sparse integer matrices: ranks modulo primes, ranks over Q certified by fraction-free elimination, and persistence
ranks of a weight-filtered complex."""
from __future__ import annotations

from array import array
from bisect import bisect_right
from collections import defaultdict
from collections.abc import Container, Iterator, KeysView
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
    and compute_boundary(element) ({element: nonzero integer coefficient}). CyclicComplex, HochschildComplex and
    LaurentHochschildComplex are three.

    boundary(element) is compute_boundary cached, for callers that need an element's boundary more than once (such as
    check_d_squared). FilteredRanks needs each boundary once, so it calls compute_boundary and the cache stays small."""

    _boundary: dict[Any, Any]

    if TYPE_CHECKING:
        def basis(self, degree: int, max_weight: int) -> Any: ...
        def compute_boundary(self, element: Any) -> Any: ...

    def boundary(self, element: Any) -> Any:
        """d(element) as {element: nonzero integer coefficient}, cached."""
        try:
            return self._boundary[element]
        except KeyError:
            out = self._boundary[element] = self.compute_boundary(element)
            return out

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
# A prime above this is far larger than any entry of a boundary map, so an entry that vanishes modulo it is 0.
LARGE_PRIME = 2 ** 30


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


def _add_column_mod_p(pivots: dict[int, dict[int, int]], column: dict[int, int], p: int) -> int:
    """Reduce one column modulo p against pivots ({leading row: pivot column}, changed in place) and keep it as a new
    pivot if it does not reduce to zero. Returns the new pivot's leading row, or -1 when the column reduces to zero."""
    col = {i: v % p for i, v in column.items() if v % p}
    while col:
        lead = max(col)
        pivot = pivots.get(lead)
        if pivot is None:
            inv = pow(col[lead], p - 2, p)
            pivots[lead] = {i: (v * inv) % p for i, v in col.items()}
            return lead
        f = col[lead]
        for i, v in pivot.items():
            x = (col.get(i, 0) - f * v) % p
            if x:
                col[i] = x
            else:
                col.pop(i, None)
    return -1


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


def _add_column_exact(pivots: dict[int, dict[int, int]], column: dict[int, int]) -> int:
    """Reduce one column over Q, without fractions, against pivots ({leading row: pivot column}, changed in place) and
    keep it as a new pivot if it does not reduce to zero. Returns the new pivot's leading row, or -1 when the column
    reduces to zero."""
    col = {i: v for i, v in column.items() if v}
    while col:
        lead = max(col)
        pivot = pivots.get(lead)
        if pivot is None:
            pivots[lead] = col
            return lead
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
    return -1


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


@dataclass
class _Reduction:
    """The column reduction of one differential d_k on F_cap, as FilteredRanks keeps it: only the leading row of each
    reduced column, so the reduced columns themselves are dropped once the pass ends.

    rows and columns are basis(k - 1, cap) and basis(k, cap), each sorted by weight; leads[t][j] is the leading row of
    column j reduced modulo the t-th prime (-1 when it reduces to zero), and exact_leads the same over Q for the first
    len(exact_leads) columns. tops[j] is the largest row of a nonzero entry of column j before reduction (-1 for a zero
    column), which tells when a restriction of the matrix is zero.

    tops[j] is also -1 for a cleared column whose boundary was not computed (FilteredRanks._skipped). That column is a
    combination of the columns before it, over Q or modulo a large prime p. So in the rows where all of those vanish it
    vanishes too: modulo p at least, and then exactly, since its entries are far smaller than p. The maximum of tops
    over a prefix therefore still tells when the prefix is zero above a row."""
    cap: int
    rows: tuple[Any, ...]
    row_weights: list[int]
    col_weights: list[int]
    leads: list[array[int]]
    exact_leads: array[int]
    tops: array[int]


def _no_leads(n: int) -> array[int]:
    """The leading rows of n columns that are zero or reduce to zero: n times -1."""
    return array('q', [-1]) * n


class FilteredRanks:
    """Homology and persistence ranks of a weight-filtered complex, caching the eliminations they share.

    The complex `cx` needs basis(degree, cap) and weight(element), with every differential lowering the weight, so that
    F_W, spanned by the basis elements of weight <= W, is a subcomplex, and its basis in each degree at a cap W the
    elements of weight <= W of the basis at any larger cap. The differential comes from cx.compute_boundary(element)
    (FilteredComplex: CyclicComplex, HochschildComplex and LaurentHochschildComplex are three) or, for any other
    complex, from cx.matrix(degree, cap), whose row_labels name the target basis elements. Every rank is a RankResult
    over Q, see rank_q.

    Each differential d_k is reduced once per prime, column by column with the columns and rows in order of weight,
    and only the leading row of each reduced column is kept. Column reduction of a prefix of the columns does not
    depend on the later columns, and the rank of the first n columns with the rows of weight <= W set to zero is the
    number of their pivots led by a row of weight > W (see _pivot_rows_mod_p). So one reduction at the largest cap
    gives the rank for every smaller cap and every W.

    The columns are fed in one at a time from compute_boundary and never stored as a matrix, so memory holds the reduced
    pivots and one integer per column. Reductions are done from the top degree down where prepare() is told the caps:
    then the pivots of d_{k+1} clear columns of d_k before they are reduced (the clearing of Chen and Kerber,
    "Persistent homology computation with a twist", 2011). A reduced column of d_{k+1} led by row j is a cycle whose
    largest basis element is j, so column j of d_k is a combination of the columns before it and reduces to zero; it is
    skipped, and its boundary is not even computed when no pass needs it (_skipped). Clearing leaves every leading row
    as it was, so the ranks are unchanged, and it skips exactly the columns that cost the most to reduce.
    """

    def __init__(
        self,
        cx: HochschildComplex | CyclicComplex | LaurentHochschildComplex | Any,
        primes: tuple[int, int] = DEFAULT_PRIMES,
        certify_below: int = DEFAULT_CERTIFY_BELOW,
    ) -> None:
        self.cx = cx
        self.primes = primes
        self.certify_below = certify_below
        self._reductions: dict[int, _Reduction] = {}
        self._orders: dict[tuple[int, int], tuple[tuple[Any, ...], list[int]]] = {}

    def prepare(self, caps: dict[int, int]) -> None:
        """Reduce each d_k at the cap caps[k] (unless it is already reduced at a cap at least that big), from the top
        degree down, so that each reduction is cleared by the one above it. Queries at caps up to caps[k] then reuse
        these reductions."""
        for degree in sorted(caps, reverse=True):
            self._reduction(degree, caps[degree])

    def _order(self, degree: int, cap: int) -> tuple[tuple[Any, ...], list[int]]:
        """(basis(degree, cap) sorted by weight, the weights in that order), cached for the reductions that share it."""
        key = (degree, cap)
        if key not in self._orders:
            weight = self.cx.weight
            basis = self.cx.basis(degree, cap)
            pairs = sorted((weight(e), i) for i, e in enumerate(basis))
            self._orders[key] = (tuple(basis[i] for _, i in pairs), [w for w, _ in pairs])
        return self._orders[key]

    def _boundaries(self, degree: int, cap: int, columns: tuple[Any, ...]) -> Iterator[dict[Any, int]]:
        """d(element) for each element of `columns` in turn, as {element: integer coefficient}."""
        compute = getattr(self.cx, 'compute_boundary', None)
        if compute is not None:
            return (compute(e) for e in columns)
        m = self.cx.matrix(degree, cap)
        labels = m.row_labels
        assert labels is not None  # FilteredRanks needs the row labels of cx.matrix
        by_element = {e: {labels[i]: v for i, v in col.items()}
                      for e, col in zip(self.cx.basis(degree, cap), m.columns, strict=True)}
        return (by_element[e] for e in columns)

    def _cleared(self, degree: int, columns: tuple[Any, ...]) -> tuple[list[set[int]], set[int]]:
        """The columns of d_degree known to reduce to zero, for each prime and over Q: the leading rows of the reduction
        of d_{degree + 1} that index these columns. Its rows and these columns are both a degree's basis sorted by
        weight, at two caps, so one begins the other; the leads are used only where that is checked."""
        above = self._reductions.get(degree + 1)
        n = min(len(columns), len(above.rows)) if above is not None else 0
        if above is None or above.rows[:n] != columns[:n]:
            return [set() for _ in self.primes], set()
        return ([{j for j in leads if 0 <= j < n} for leads in above.leads],
                {j for j in above.exact_leads if 0 <= j < n})

    def _skipped(self, cleared: list[set[int]], cleared_exact: set[int], exact: bool) -> set[int]:
        """The columns whose boundary _reduction need not compute, out of those that _cleared gives: cleared for every
        prime, and also over Q when the exact pass runs. Without that pass, one prime must be large: a column cleared
        only modulo small primes can have nonzero entries that they divide, and its rank must not count as certified."""
        if exact:
            return cleared_exact.intersection(*cleared)
        return set.intersection(*cleared) if max(self.primes) > LARGE_PRIME else set()

    def _columns(
        self, degree: int, cap: int, columns: tuple[Any, ...], rows: tuple[Any, ...], skipped: Container[int]
    ) -> Iterator[tuple[int, dict[int, int]]]:
        """(j, column j of d_degree on `columns`) for each j not in `skipped`, one at a time, a column being
        {row index: integer entry} with the rows numbered as in `rows`. Raises ValueError for a boundary term outside
        `rows`, which means the weights do not filter the complex (some differential does not lower the weight)."""
        row_index = {e: i for i, e in enumerate(rows)}
        kept = [j for j in range(len(columns)) if j not in skipped]
        elements = tuple(columns[j] for j in kept)
        for j, element, boundary in zip(kept, elements, self._boundaries(degree, cap, elements), strict=True):
            try:
                yield j, {row_index[target]: v for target, v in boundary.items()}
            except KeyError as e:
                raise ValueError(f"the boundary of {element} has the term {e.args[0]}, which is not in basis("
                                 f"{degree - 1}, {cap}); the weights do not make the differential lower the weight") \
                    from None

    def _exact_prefix(self, degree: int, reduction: _Reduction) -> None:
        """Reduce the first certify_below columns of d_degree exactly over Q, for a reduction done without it because it
        has more columns than that. Only queries with at most certify_below columns need it, so it is done for the
        first of them."""
        columns = self._order(degree, reduction.cap)[0][:self.certify_below]
        _, cleared = self._cleared(degree, columns)
        pivots: dict[int, dict[int, int]] = {}
        leads = _no_leads(len(columns))
        for j, column in self._columns(degree, reduction.cap, columns, reduction.rows, cleared):
            leads[j] = _add_column_exact(pivots, column)
        reduction.exact_leads = leads

    def _reduction(self, degree: int, cap: int) -> _Reduction:
        """The reduction of d_degree at `cap` or at a larger cap already done."""
        done = self._reductions.get(degree)
        if done is not None and done.cap >= cap:
            return done
        columns, col_weights = self._order(degree, cap)
        rows, row_weights = self._order(degree - 1, cap)
        cleared, cleared_exact = self._cleared(degree, columns)
        # The exact pass runs here only when every query on this map can be certified; a larger map gets its first
        # certify_below columns reduced exactly when a query first needs them (_exact_prefix).
        exact = not self.primes or len(columns) <= self.certify_below
        # With no rows every column is zero
        skipped = self._skipped(cleared, cleared_exact, exact) if rows else range(len(columns))
        pivots: list[dict[int, dict[int, int]]] = [{} for _ in self.primes]
        exact_pivots: dict[int, dict[int, int]] = {}
        leads = [_no_leads(len(columns)) for _ in self.primes]
        exact_leads = _no_leads(len(columns) if exact else 0)
        tops = _no_leads(len(columns))
        for j, column in self._columns(degree, cap, columns, rows, skipped):
            tops[j] = max(column, default=-1)
            for t, p in enumerate(self.primes):
                if j not in cleared[t]:
                    leads[t][j] = _add_column_mod_p(pivots[t], column, p)
            if exact and j not in cleared_exact:
                exact_leads[j] = _add_column_exact(exact_pivots, column)
        reduction = _Reduction(cap, rows, row_weights, col_weights, leads, exact_leads, tops)
        self._reductions[degree] = reduction
        # Only the reductions at the largest caps are kept, and orders no reduction uses are dropped.
        in_use = {key for k, r in self._reductions.items() for key in ((k, r.cap), (k - 1, r.cap))}
        self._orders = {key: v for key, v in self._orders.items() if key in in_use}
        return reduction

    def _rank_above(self, degree: int, cap: int, weight: int | None = None) -> RankResult:
        """The rank over Q of d_degree on F_cap with every row of weight <= `weight` set to zero (no row, when
        `weight` is None), as a RankResult: the largest value over the primes, certified as in rank_q (exactly over
        Q when d_degree on F_cap has at most certify_below columns)."""
        r = self._reduction(degree, cap)
        n = bisect_right(r.col_weights, cap)
        split = 0 if weight is None else bisect_right(r.row_weights, weight)
        if max(r.tops[:n], default=-1) < split:
            return RankResult(0, True)  # the restricted matrix is zero
        if self.primes and len(r.exact_leads) < n <= self.certify_below:
            self._exact_prefix(degree, r)
        values = [sum(1 for lead in leads[:n] if lead >= split) for leads in r.leads]
        value = max(values) if values else None
        if n <= len(r.exact_leads):
            exact_value = sum(1 for lead in r.exact_leads[:n] if lead >= split)
            if value is not None and exact_value != value:
                raise ArithmeticError(f"rank over Q is {exact_value} but modulo {self.primes} it is {value}")
            return RankResult(exact_value, True)
        assert value is not None  # with no primes the exact rank is always computed
        return RankResult(value, False)

    def rank_d(self, degree: int, cap: int) -> RankResult:
        """The rank of the differential out of degree `degree` on F_cap, as a RankResult."""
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
