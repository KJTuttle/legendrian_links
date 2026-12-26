"""Bilinearized homology of every pair of augmentations of a DGA over Z/p, many pairs at a time.

DGA.bilin_poincare_poly computes the bilinearized homology of one pair (e_1, e_2). A DGA with n augmentations has n^2
pairs, whose complexes all have the same generators, so this module computes them together with numpy.

1. Tables. A slot (g, x, c, before, after) of DGA.bilinearized_slots adds c e_1(before) e_2(after) to the coefficient
   of x in the bilinearized d(g). So the table of this coefficient, with a row for each e_1 and a column for each e_2,
   is a matrix product: the left factors c e_1(before) times the right factors e_2(after), summed over the slots of
   (g, x).

2. Ranks. A matrix whose entries are such tables holds the differential from one degree to the next for every pair. One
   Gaussian elimination, carried out on all pairs at once, gives the rank for each pair, which has its own pivots.

Over Z/2 a table has one bit per pair, as in algebra/bitsliced.py, whose lane_ranks finds the ranks. Over Z/p with p odd
it has one small integer per pair (batch_ranks_mod_p). The pairs are handled in blocks of a few rows e_1, which bounds
the memory.

A *grid* below is the array of the pairs of one block, with shape (rows, columns). Its rows are the e_1 of the block and
its columns are all e_2. When only the pairs (e, e) are wanted, the grid has one row, with a column for each e of the
block.

The result agrees pair by pair with DGA.bilin_poincare_poly (tests/test_bilinearized.py).
"""
from __future__ import annotations

from typing import TYPE_CHECKING, Any

import numpy as np

from .bitsliced import lane_ranks, pack_bits

if TYPE_CHECKING:
    from sympy.core.expr import Expr

    from .complexes import SparseGradedLayout
    from .dga import DGA

# The number of pairs handled at once. Each nonzero entry of the differential takes this many bits over Z/2, and this
# many integers over Z/p
BLOCK_PAIRS = 1 << 16

# A differential for every pair of a grid, as sparse columns {g: {x: the table of the coefficient of x in d(g)}}
Columns = dict[int, dict[int, np.ndarray]]


class _BitTables:
    """Tables over Z/2: uint64 arrays of shape (rows, words), with column 64 * w + b of the grid in bit b of word w. The
    bits after the last column are padding."""
    dtype: Any = np.uint8       # of the factors, before spread and pack

    def spread(self, factors: np.ndarray) -> np.ndarray:
        """Factors of shape (slots, rows, 1), the same in every column, as words of 64 equal bits."""
        return np.negative(factors.astype(np.uint64))

    def pack(self, factors: np.ndarray) -> np.ndarray:
        """Factors of shape (slots, rows, columns) as tables, one for each slot."""
        return pack_bits(factors)

    def add_product(self, total: Any, a: np.ndarray, b: np.ndarray) -> np.ndarray:
        """The table total + a * b. The total can be the integer 0."""
        return total ^ (a & b)

    def nonzero(self, table: np.ndarray) -> np.ndarray:
        """Where a table is not 0, with shape (rows, columns and padding)."""
        return np.unpackbits(table.astype('<u8').view(np.uint8), axis=-1, bitorder='little').astype(bool)

    def ranks(self, matrix: np.ndarray) -> np.ndarray:
        """The ranks of a matrix of shape (n_columns, n_rows, all words of a table), one for each bit."""
        return lane_ranks(matrix)


class _IntegerTables:
    """Tables over Z/p: integer arrays of shape (rows, columns) with entries 0, ..., p - 1. The methods are those of
    _BitTables."""

    def __init__(self, p: int) -> None:
        self.p = p
        self.dtype = integer_type(p)

    def spread(self, factors: np.ndarray) -> np.ndarray:
        """Numpy repeats an axis of length 1 by itself."""
        return factors

    def pack(self, factors: np.ndarray) -> np.ndarray:
        """There is one integer per pair already."""
        return factors

    def add_product(self, total: Any, a: np.ndarray, b: np.ndarray) -> np.ndarray:
        """The table total + a * b. The total can be the integer 0."""
        return (total + a * b) % self.p

    def nonzero(self, table: np.ndarray) -> np.ndarray:
        """Where a table is not 0, with shape (rows, columns)."""
        return table != 0

    def ranks(self, matrix: np.ndarray) -> np.ndarray:
        """The ranks of a matrix of shape (n_columns, n_rows, all pairs of the grid), one for each pair."""
        return batch_ranks_mod_p(matrix, self.p)


def integer_type(p: int) -> Any:
    """The smallest integer type in which the sums and products here cannot overflow.

    With entries 0, ..., p - 1 the largest number is (p - 1)^2 + p (p - 1) < 2 p^2, in batch_ranks_mod_p. So int16 is
    enough up to p = 127, int32 up to 32,749 and int64 up to 2^31 - 1. A DGA takes any prime, and beyond that the arrays
    hold Python integers, which are slow but never overflow."""
    return next((t for t in (np.int16, np.int32, np.int64) if 2 * p ** 2 <= np.iinfo(t).max), object)


def batch_ranks_mod_p(matrix: np.ndarray, p: int) -> np.ndarray:
    """The rank modulo the prime p of each matrix of a batch.

    :param matrix: shape (n_columns, n_rows, n_lanes), of the type integer_type(p), with entries 0, ..., p - 1;
        matrix[:, :, l] is the matrix of lane l
    :return: int array of length n_lanes
    """
    if matrix.shape[1] > matrix.shape[0]:
        matrix = matrix.transpose(1, 0, 2)      # fewer steps for the same ranks
    m = matrix.copy()
    ranks = np.zeros(m.shape[2], dtype=np.int64)
    for j in range(m.shape[1]):
        # In each lane, the first column with a nonzero entry in row j is the pivot for row j
        nonzero = m[:, j] != 0
        found = nonzero.any(axis=0)
        if not found.any():
            continue
        ranks += found
        # The pivot column of each lane, from row j on: shape (n_rows - j, n_lanes)
        pivot = np.take_along_axis(m[:, j:], nonzero.argmax(axis=0)[None, None], axis=0)[0]
        lead = pivot[0] + ~found        # 1 in the lanes without a pivot
        # column <- lead * column - (its entry in row j) * pivot, written with nonnegative numbers. This clears row j,
        # and all of the pivot column, so that it is not used again. It changes nothing in a lane without a pivot, where
        # row j is 0. Rows <= j are never read again
        m[:, j + 1:] = (lead * m[:, j + 1:] + (p - m[:, j])[:, None] * pivot[1:]) % p
    return ranks


def _word_values(values: np.ndarray, words: set[tuple[int, ...]], p: int) -> dict[tuple[int, ...], np.ndarray]:
    """{word: its value mod p at every augmentation}, where the empty word has value 1.

    :param values: shape (generators, augmentations), of the type integer_type(p) or, for p = 2, any integer type, with
        entries 0, ..., p - 1, so that each product is at most (p - 1)^2
    """
    word_values = {}
    for word in words:
        value = np.ones(values.shape[1], dtype=values.dtype)
        for x in word:
            value = value * values[x] % p
        word_values[word] = value
    return word_values


def _factors(dga: DGA, dtype: Any) -> tuple[np.ndarray, np.ndarray]:
    """The left and the right factors of every augmentation mod p, two arrays of shape (slots, augmentations) and the
    given type. They are those of DGA.bilinearized_factors, computed for all augmentations at once."""
    p = dga.coeff_mod
    slots = dga.bilinearized_slots()
    assert dga.augmentations is not None
    # Reduced as Python integers, since a value can be negative or too large for dtype
    values = np.array([[v % p for v in dga.augmentation_values(aug)] for aug in dga.augmentations], dtype=dtype).T
    word_values = _word_values(values, {word for _, _, _, before, after in slots for word in (before, after)}, p)
    left = np.empty((len(slots), len(dga.augmentations)), dtype=dtype)
    right = np.empty_like(left)
    for s, (_, _, c, before, after) in enumerate(slots):
        left[s] = c % p * word_values[before] % p
        right[s] = word_values[after]
    return left, right


def _bilin_columns(
    slots: list[Any], left: np.ndarray, right: np.ndarray, tables: _BitTables | _IntegerTables
) -> Columns:
    """The bilinearized differentials of the pairs of a grid.

    :param left: the left factors, with one entry per slot on the first axis; left[s] and right[s] broadcast to a table
    :param right: the right factors, likewise
    """
    columns: Columns = {}
    for (g, x, _, _, _), a, b in zip(slots, left, right, strict=True):
        column = columns.setdefault(g, {})
        column[x] = tables.add_product(column.get(x, 0), a, b)
    return columns


def _d_squared_failures(
    columns: Columns, tables: _BitTables | _IntegerTables, shape: tuple[int, int]
) -> np.ndarray:
    """Where d^2 is not 0, as a bool array of the given shape, that of the grid."""
    failures = np.zeros(shape, dtype=bool)
    for column in columns.values():
        square: dict[int, np.ndarray] = {}
        for x, a in column.items():
            for y, b in columns.get(x, {}).items():
                square[y] = tables.add_product(square.get(y, 0), a, b)
        for table in square.values():
            failures |= tables.nonzero(table)[:, :shape[1]]
    return failures


def _ranks(
    columns: Columns, tables: _BitTables | _IntegerTables, layout: SparseGradedLayout, shape: tuple[int, int]
) -> dict[int, np.ndarray]:
    """{k: the rank of the differential from degree k to degree k - 1, for each pair of a grid of the given shape, row
    by row}. Degrees that are left out have rank 0 for every pair."""
    ranks = {}
    for k in layout.needed_degrees:
        row_of = layout.row_of[k]
        entries = [(i, row_of[x], table) for i, g in enumerate(layout.by_grading.get(k, []))
                   for x, table in columns.get(g, {}).items() if x in row_of]
        if not entries:
            continue
        table = entries[0][2]
        matrix = np.zeros((len(layout.by_grading[k]), len(row_of), table.size), dtype=table.dtype)
        for i, j, table in entries:
            matrix[i, j] = table.reshape(-1)
        ranks[k] = tables.ranks(matrix).reshape(shape[0], -1)[:, :shape[1]].reshape(-1)
    return ranks


def _polys_from_ranks(layout: SparseGradedLayout, ranks: dict[int, np.ndarray], n_pairs: int) -> list[Expr]:
    """The Poincare polynomial of each pair, from the arrays of length n_pairs that _ranks gives. Each polynomial is
    made once for all pairs with the same ranks."""
    # Number the different sets of ranks, one degree at a time. The numbers stay below n_pairs, so they cannot overflow,
    # however many degrees there are
    number = np.zeros(n_pairs, dtype=np.int64)
    for r in ranks.values():
        number = np.unique(number * (r.max() + 1) + r, return_inverse=True)[1]
    _, examples = np.unique(number, return_index=True)
    polys = [layout.poly_from_ranks({k: int(r[pair]) for k, r in ranks.items()}) for pair in examples]
    return [polys[i] for i in number.tolist()]


def all_poincare_polys(
    dga: DGA, block_pairs: int = BLOCK_PAIRS
) -> tuple[dict[tuple[int, int], Expr], list[tuple[int, int]]]:
    """The Poincare polynomials of the bilinearized homologies of all pairs of dga.augmentations.

    :param dga: a DGA with a prime coeff_mod whose augmentations are set. With commutative or lin_only only the pairs
        (i, i) are computed
    :param block_pairs: about how many pairs are handled at once, but always at least one e_1 with every e_2
    :return: ({(i, j): polynomial for the augmentations i (left factors) and j (right factors)}, the pairs whose
        differential does not square to 0), both ordered by i and then j
    """
    dga._check_bilinearization_is_defined()
    if dga.coeff_mod == 0:
        raise ValueError("all_poincare_polys needs a prime coeff_mod, not 0")
    if dga.augmentations is None:
        raise ValueError("Set the augmentations (set_augmentations) before the bilinearized polys")
    polys: dict[tuple[int, int], Expr] = {}
    failures: list[tuple[int, int]] = []
    n_augs = len(dga.augmentations)
    if n_augs == 0:
        return polys, failures
    layout = dga.bilinearized_layout()
    slots = dga.bilinearized_slots()
    tables = _BitTables() if dga.coeff_mod == 2 else _IntegerTables(dga.coeff_mod)
    left, right = _factors(dga, tables.dtype)
    diagonal = dga.commutative or dga.lin_only
    all_right = tables.pack(right[:, None, :])
    n_rows = max(1, block_pairs // (1 if diagonal else n_augs))
    for start in range(0, n_augs, n_rows):
        block = range(n_augs)[start:start + n_rows]
        if diagonal:
            pairs = [(i, i) for i in block]
            shape = (1, len(block))
            columns = _bilin_columns(slots, tables.pack(left[:, None, block]), tables.pack(right[:, None, block]),
                                     tables)
        else:
            pairs = [(i, j) for i in block for j in range(n_augs)]
            shape = (len(block), n_augs)
            columns = _bilin_columns(slots, tables.spread(left[:, block, None]), all_right, tables)
        failures += [pairs[k] for k in np.flatnonzero(_d_squared_failures(columns, tables, shape))]
        ranks = _ranks(columns, tables, layout, shape)
        polys.update(zip(pairs, _polys_from_ranks(layout, ranks, len(pairs)), strict=True))
    return polys, failures
