"""Linearized homology of every augmentation of a DGA over Z/2, 64 augmentations at a time.

DGA.bilin_poincare_poly computes the linearized homology of one augmentation. Over Z/2 an augmentation search can
find billions of augmentations (most ungraded ones do), far too many to treat one at a time, so the atlas runs used to
take a random sample and report a lower bound on the set of Poincare polynomials. This module counts the Poincare
polynomial of every augmentation exactly, with two ideas.

1. Bit slicing. A machine word holds the value of one generator under 64 augmentations, so a product of values is a
   bitwise AND and a sum mod 2 is a XOR. The linearized differential of 64 * W augmentations is then a matrix whose
   entries are arrays of W words, and one Gaussian elimination, carried out on all lanes at once with numpy, gives the
   rank for each lane (each augmentation picks its own pivots, through masks).

2. Free variables that cannot matter. The search returns compressed solutions: some generators are free and the rest
   are polynomials in them. The linearized differential d_eps(g) = sum over terms c w_1 ... w_k of d(g) and positions i
   of c eps(w_1 ... w_{i-1}) eps(w_{i+1} ... w_k) w_i (DGA.bilinearized_slots) only reads eps on the letters around
   w_i. A free generator that is none of these letters and enters none of their values changes no entry, so every
   value of it gives the same homology: it multiplies the count by 2 and is not enumerated. On the Petkova-Schwartz
   grids this cuts the enumeration 30 to 100 times (16,515,072 augmentations of A1640 give at most 516,096 matrices).

A table of augmentations (aug_table.AugTable) needs no polynomials: 64 of its rows at a time are packed into words, and
from there the work is the same (_LaneCounter). A free generator that is read takes both values at every row, and one
that is not read multiplies the counts by 2.

The result agrees augmentation by augmentation with DGA.bilin_poincare_poly(aug, aug) (tests/test_bitsliced.py).
"""
from __future__ import annotations

from collections import Counter
from typing import TYPE_CHECKING, Any

import numpy as np

from .. import polynomials
from .aug_table import AugTable
from .complexes import _poincare_poly_from_dims

if TYPE_CHECKING:
    from sympy.core.expr import Expr

    from .dga import DGA

LANE_BITS_DEFAULT = 18
_ONES = np.uint64(0xFFFFFFFFFFFFFFFF)
_ZERO = np.uint64(0)
# _PATTERNS[v]: the word whose bit b is bit v of b, for the free variables numbered below 6 (they vary inside a word)
_PATTERNS = [np.uint64(sum(1 << b for b in range(64) if (b >> v) & 1)) for v in range(6)]
_SHIFTS = np.arange(64, dtype=np.uint64)


def _lane_masks(n_vars: int, chunk: int, lane_bits: int) -> tuple[list[np.ndarray], int, int]:
    """The values of free variables 0, ..., n_vars - 1 on the lanes of one chunk, as arrays of W words: lane
    64 * w + b of chunk c is the point whose bits are b (variables 0-5), w (the next variables up to lane_bits) and c
    (the rest). Returns (masks, W, number of lanes in use)."""
    lanes = min(lane_bits, n_vars)
    n_words = max(1, (1 << lanes) // 64)
    word_index = np.arange(n_words, dtype=np.uint64)
    masks = []
    for v in range(n_vars):
        if v < 6 and v < lanes:
            masks.append(np.full(n_words, _PATTERNS[v], dtype=np.uint64))
        elif v < lanes:
            masks.append(np.where((word_index >> np.uint64(v - 6)) & np.uint64(1), _ONES, _ZERO).astype(np.uint64))
        else:
            masks.append(np.full(n_words, _ONES if (chunk >> (v - lanes)) & 1 else _ZERO, dtype=np.uint64))
    return masks, n_words, 1 << lanes


def lane_ranks(matrix: np.ndarray) -> np.ndarray:
    """The rank over Z/2 of each lane of a bit-sliced matrix.

    :param matrix: shape (n_columns, n_rows, W), uint64; bit b of matrix[i, j, w] is the (i, j) entry of the matrix of
        lane 64 * w + b
    :return: int array of length 64 * W, the rank of each lane
    """
    n_cols, n_rows, n_words = matrix.shape
    ranks = np.zeros((n_words, 64), dtype=np.int64)
    # Columns and rows that are zero in every lane change no rank
    nonzero = matrix.any(axis=2)
    matrix = matrix[nonzero.any(axis=1)][:, nonzero.any(axis=0)]
    n_cols, n_rows = matrix.shape[:2]
    if n_cols == 0 or n_rows == 0:
        return ranks.reshape(-1)
    m = matrix.copy()
    used = np.zeros((n_cols, n_words), dtype=np.uint64)  # lanes where column i is already a pivot column
    for j in range(n_rows):
        # In each lane, the first column not used yet with a 1 in row j is the pivot for row j
        found = np.zeros(n_words, dtype=np.uint64)
        chosen = np.zeros((n_cols, n_words), dtype=np.uint64)
        for i in range(n_cols):
            pick = m[i, j] & ~used[i] & ~found
            chosen[i] = pick
            found |= pick
        if not found.any():
            continue
        ranks += ((found[:, None] >> _SHIFTS) & np.uint64(1)).astype(np.int64)
        if j + 1 == n_rows:
            break
        # The pivot column of each lane, on the rows not processed yet
        rest = m[:, j + 1:, :]
        pivot = np.bitwise_xor.reduce(rest & chosen[:, None, :], axis=0)
        used |= chosen
        # Clear row j from the other unused columns of the lanes that have a pivot; rows <= j are never read again
        clear = m[:, j, :] & found[None, :] & ~used
        rest ^= pivot[None, :, :] & clear[:, None, :]
    return ranks.reshape(-1)


def _layout(dga: DGA) -> tuple[list[int], list[int], int]:
    """(gradings by position, the degrees to report, the largest degree whose rank is needed), as SparseGradedLayout
    does for bilin_poincare_poly."""
    gradings = [int(dga.gradings[g]) for g in dga.gradings]
    m = dga.grading_mod
    degrees = list(range(m)) if m else list(range(min(gradings), max(gradings) + 1))
    if dga.homology_max_degree is not None and not m:
        degrees = [k for k in degrees if k <= dga.homology_max_degree]
    return gradings, degrees, m


class _LaneCounter:
    """Counts linearized homologies over Z/2 from the values of the generators, bit-sliced. Generators are numbered by
    their position in dga.gradings.

    read holds the generators whose values the linearized differential reads, so add needs no others. counts is the
    answer so far: {((degree, dimension), ...): number of augmentations}."""

    def __init__(self, dga: DGA) -> None:
        self._gradings, self._degrees, self._m = _layout(dga)
        self._by_degree: dict[int, list[int]] = {}
        for i, k in enumerate(self._gradings):
            self._by_degree.setdefault(k, []).append(i)
        self._needed = sorted(set(self._degrees) | {self._shift(k, 1) for k in self._degrees})
        self._index_in_degree = {i: n for members in self._by_degree.values() for n, i in enumerate(members)}
        # Slots that land in the matrix of d out of degree |g|, with the letters whose values they read
        self._slots = [(g, x, before + after) for g, x, c, before, after in dga.bilinearized_slots()
                       if c % 2 and self._gradings[x] == self._shift(self._gradings[g], -1)
                       and self._gradings[g] in self._needed]
        self.read = {y for _, _, word in self._slots for y in word}
        self.counts: Counter[tuple[tuple[int, int], ...]] = Counter()

    def _shift(self, k: int, by: int) -> int:
        return (k + by) % self._m if self._m else k + by

    def _n_generators(self, k: int) -> int:
        return len(self._by_degree.get(k, []))

    def add(self, eps: dict[int, np.ndarray], n_words: int, n_lanes: int, weight: int) -> None:
        """Count the homology of each lane, weight times.

        :param eps: {generator: its values, one bit per lane}, as arrays of n_words words. The value is 0 at a
            generator of read that is missing
        :param n_lanes: the lanes in use, from bit 0 of word 0 on. The bits after them are not read
        """
        matrices = {k: np.zeros((self._n_generators(k), self._n_generators(self._shift(k, -1)), n_words),
                                dtype=np.uint64) for k in self._needed}
        ones = np.full(n_words, _ONES, dtype=np.uint64)
        for g, x, word in self._slots:
            if any(y not in eps for y in word):
                continue
            entry = ones.copy()
            for y in word:
                entry &= eps[y]
            matrices[self._gradings[g]][self._index_in_degree[g], self._index_in_degree[x]] ^= entry
        ranks = {k: lane_ranks(matrices[k])[:n_lanes] for k in self._needed}
        dims = np.stack([self._n_generators(k) - ranks[k] - ranks[self._shift(k, 1)] for k in self._degrees],
                        axis=1) if self._degrees else np.zeros((n_lanes, 0), dtype=np.int64)
        rows, multiplicity = np.unique(dims, axis=0, return_counts=True)
        for row, c in zip(rows, multiplicity, strict=True):
            self.counts[tuple(zip(self._degrees, (int(v) for v in row), strict=True))] += int(c) * weight


def _count_solution(
    counter: _LaneCounter, compressed: dict[Any, Any], position: dict[Any, int], lane_bits: int
) -> None:
    """Add the augmentations of one compressed solution of the solver to the counter.

    :param position: the position in dga.gradings of the generator of each key of compressed
    """
    free = [s for s, v in compressed.items() if v is polynomials.UNSET_VAR]
    solved = polynomials._solve_in_free_variables(compressed, free)
    free_set = set(free)
    relevant: set[Any] = set()
    values: dict[int, Any] = {}
    for s, v in compressed.items():
        g = position[s]
        if g not in counter.read:
            continue
        if v is polynomials.UNSET_VAR:
            relevant.add(s)
        else:
            values[g] = solved[s]
            relevant |= solved[s].free_symbols & free_set
    variables = [s for s in free if s in relevant]
    weight = 2 ** (len(free) - len(variables))
    terms = {g: polynomials._integer_terms(v, variables, 2) for g, v in values.items()}
    for chunk in range(1 << max(0, len(variables) - lane_bits)):
        masks, n_words, n_lanes = _lane_masks(len(variables), chunk, lane_bits)
        ones = np.full(n_words, _ONES, dtype=np.uint64)
        eps = {position[s]: mask for s, mask in zip(variables, masks, strict=True) if position[s] in counter.read}
        for g, polynomial in terms.items():
            value = np.zeros(n_words, dtype=np.uint64)
            for c, exponents in polynomial:
                if c % 2:
                    term = ones.copy()
                    for t, e in enumerate(exponents):
                        if e:
                            term &= masks[t]
                    value ^= term
            eps[g] = value
        counter.add(eps, n_words, n_lanes, weight)


def pack_bits(bits: np.ndarray) -> np.ndarray:
    """An array of 0s and 1s with its last axis packed into uint64 words: entry 64 * w + b of this axis is in bit b of
    word w. The last word is filled up with zeros."""
    n_bits = bits.shape[-1]
    padded = np.zeros((*bits.shape[:-1], -(-n_bits // 64) * 64), dtype=np.uint8)
    padded[..., :n_bits] = bits
    return np.packbits(padded, axis=-1, bitorder='little').view('<u8').astype(np.uint64)


def _count_table(counter: _LaneCounter, table: AugTable, position: dict[Any, int], lane_bits: int) -> None:
    """Add the augmentations of a table to the counter, at most 2^lane_bits at a time.

    With f free generators that the counter reads, lane L is row L >> f, and the last f bits of L are the values of
    these generators, the last one in bit 0. The other free generators only multiply the counts.

    :param position: the position in dga.gradings of each generator of the table
    """
    columns = {position[s]: c for c, s in enumerate(table.generators) if position[s] in counter.read}
    free = [position[s] for s in table.free if position[s] in counter.read]
    weight = 2 ** (len(table.free) - len(free))
    n_lanes = len(table) << len(free)
    for start in range(0, n_lanes, 1 << lane_bits):
        lanes = np.arange(start, min(start + (1 << lane_bits), n_lanes))
        rows = lanes >> len(free)
        eps = {g: pack_bits(table.values[rows, c]) for g, c in columns.items()}
        for bit, g in enumerate(reversed(free)):
            eps[g] = pack_bits((lanes >> bit) & 1)
        counter.add(eps, -(-len(lanes) // 64), len(lanes), weight)


def linearized_poincare_counts(
    dga: DGA, lane_bits: int = LANE_BITS_DEFAULT
) -> dict[tuple[tuple[int, int], ...], int]:
    """The number of augmentations of dga with each linearized homology, over Z/2.

    Each key is the tuple of (degree, dimension) pairs that _poincare_poly_from_dims turns into the Poincare polynomial
    that dga.bilin_poincare_poly(aug, aug) gives, and the counts add up to dga.n_augs. Uses the compressed augmentations
    (dga.get_compressed_augmentations finds them first if they are missing), never the expanded list, which stays as it
    is.

    :param dga: a DGA with coeff_mod 2
    :param lane_bits: at most 2^lane_bits augmentations are handled at once (memory grows with 2^lane_bits times the
        square of the number of generators of one degree)
    """
    if dga.coeff_mod != 2:
        raise ValueError("linearized_poincare_counts works over Z/2 only")
    found = dga.get_compressed_augmentations()
    numbered = {g: i for i, g in enumerate(dga.gradings)}
    position = {s: numbered[g] for s, g in dga.aug_comm_symbols_to_symbols.items()}
    counter = _LaneCounter(dga)
    if isinstance(found, AugTable):
        _count_table(counter, found, position, lane_bits)
    else:
        for compressed in found:
            _count_solution(counter, compressed, position, lane_bits)
    return dict(counter.counts)


def linearized_poincare_polys(dga: DGA, lane_bits: int = LANE_BITS_DEFAULT) -> dict[Expr, int]:
    """linearized_poincare_counts with each key turned into its Poincare polynomial, as bilin_poincare_poly gives
    it."""
    return {_poincare_poly_from_dims(key): n for key, n in linearized_poincare_counts(dga, lane_bits).items()}
