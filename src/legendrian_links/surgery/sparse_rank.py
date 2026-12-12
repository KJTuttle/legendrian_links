"""Sparse integer matrices: ranks modulo primes, ranks over Q certified by fraction-free elimination, and persistence
ranks of a weight-filtered complex."""
from dataclasses import dataclass, field


@dataclass
class SparseMatrix:
    """A matrix stored by columns: columns[j] maps a row index to a nonzero integer entry.

    row_labels, when given, names each row (for the cyclic complex, the canonical word of that row)."""
    columns: list[dict[int, int]]
    n_rows: int
    row_labels: list = field(default=None)

    @property
    def n_columns(self):
        return len(self.columns)

    def to_dense(self):
        dense = [[0] * self.n_columns for _ in range(self.n_rows)]
        for j, col in enumerate(self.columns):
            for i, v in col.items():
                dense[i][j] = v
        return dense


DEFAULT_PRIMES = (2147483647, 2147483629)


@dataclass(frozen=True)
class RankResult:
    value: int
    certified: bool     # True when the value was recomputed exactly over Q


def rank_mod_p(matrix, p):
    """The rank of a SparseMatrix modulo the prime p, by Gaussian elimination on its columns.

    Each column is reduced against the pivots found so far (keyed by their leading row) until it is zero or has a
    new leading row."""
    pivots = {}
    rank = 0
    for column in matrix.columns:
        col = {i: v % p for i, v in column.items() if v % p}
        while col:
            lead = max(col)
            pivot = pivots.get(lead)
            if pivot is None:
                inv = pow(col[lead], p - 2, p)
                pivots[lead] = {i: (v * inv) % p for i, v in col.items()}
                rank += 1
                break
            f = col[lead]
            for i, v in pivot.items():
                x = (col.get(i, 0) - f * v) % p
                if x:
                    col[i] = x
                else:
                    col.pop(i, None)
    return rank


def rank_exact(matrix):
    """The rank over Q of a SparseMatrix, by fraction-free elimination over the integers.

    A column is reduced by col <- a * col - b * pivot, which clears the leading entry without fractions, and then
    divided by the gcd of its entries to keep the integers small."""
    from math import gcd

    pivots = {}
    rank = 0
    for column in matrix.columns:
        col = {i: v for i, v in column.items() if v}
        while col:
            lead = max(col)
            pivot = pivots.get(lead)
            if pivot is None:
                pivots[lead] = col
                rank += 1
                break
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
    return rank


def rank_q(matrix, primes=DEFAULT_PRIMES, certify_below=2000):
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


def persistence_rank(cx, degree, cap, big_cap, primes=DEFAULT_PRIMES, certify_below=2000):
    """The rank of H_k(F_cap) -> H_k(F_big_cap) for the cyclic complex cx, where F_W is spanned by the words of weight
    <= W. With big_cap == cap this is dim H_k(F_cap).

    It equals dim Z_k(F_cap) - dim(B_k(F_big_cap) ∩ F_cap). The last term is rank B - rank of B projected onto the
    words of weight > cap, since that projection has kernel B ∩ F_cap.

    :return: RankResult, certified when all three ranks were
    """
    if big_cap < cap:
        raise ValueError("big_cap must be at least cap")
    words_k = cx.basis(degree, big_cap)
    index_k = {r: i for i, r in enumerate(words_k)}
    low = cx.basis(degree, cap)
    d_k = cx.matrix(degree, cap)
    r_dk = rank_q(d_k, primes, certify_below)
    cycles = len(low) - r_dk.value
    b = cx.matrix(degree + 1, big_cap, row_index=index_k)
    high = {i for i, r in enumerate(words_k) if cx.weight(r) > cap}
    projected = SparseMatrix([{i: v for i, v in col.items() if i in high} for col in b.columns], b.n_rows)
    r_b = rank_q(b, primes, certify_below)
    r_proj = rank_q(projected, primes, certify_below)
    value = cycles - (r_b.value - r_proj.value)
    return RankResult(value, r_dk.certified and r_b.certified and r_proj.certified)
