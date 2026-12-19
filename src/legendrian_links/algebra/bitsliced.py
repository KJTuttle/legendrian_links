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

The result agrees augmentation by augmentation with DGA.bilin_poincare_poly(aug, aug) (tests/test_bitsliced.py).
"""
from __future__ import annotations

from collections import Counter
from typing import TYPE_CHECKING, Any

import numpy as np

from .. import polynomials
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


def linearized_poincare_counts(
    dga: DGA, lane_bits: int = LANE_BITS_DEFAULT
) -> dict[tuple[tuple[int, int], ...], int]:
    """The number of augmentations of dga with each linearized homology, over Z/2.

    Each key is the tuple of (degree, dimension) pairs that _poincare_poly_from_dims turns into the Poincare polynomial
    that dga.bilin_poincare_poly(aug, aug) gives, and the counts add up to dga.n_augs. Uses the compressed augmentations
    (dga.set_augmentations(decompress=False) is run first if they are missing), never the expanded list.

    :param dga: a DGA with coeff_mod 2
    :param lane_bits: at most 2^lane_bits augmentations are handled at once (memory grows with 2^lane_bits times the
        square of the number of generators of one degree)
    """
    if dga.coeff_mod != 2:
        raise ValueError("linearized_poincare_counts works over Z/2 only")
    if dga.augmentations_compressed is None:
        dga.set_augmentations(decompress=False)
    assert dga.augmentations_compressed is not None
    symbols = list(dga.gradings)
    position = {g: i for i, g in enumerate(symbols)}
    gradings, degrees, m = _layout(dga)

    def shift(k: int, by: int) -> int:
        return (k + by) % m if m else k + by

    by_degree: dict[int, list[int]] = {}
    for i, k in enumerate(gradings):
        by_degree.setdefault(k, []).append(i)
    needed = sorted(set(degrees) | {shift(k, 1) for k in degrees})
    index_in_degree = {i: by_degree[k].index(i) for k, members in by_degree.items() for i in members}
    # Slots that land in the matrix of d out of degree |g|, with the letters whose values they read
    slots = [(g, x, before + after) for g, x, c, before, after in dga.bilinearized_slots()
             if c % 2 and gradings[x] == shift(gradings[g], -1) and gradings[g] in needed]
    read = {y for _, _, word in slots for y in word}

    counts: Counter[tuple[tuple[int, int], ...]] = Counter()
    for compressed in dga.augmentations_compressed:
        free = [s for s, v in compressed.items() if v is polynomials.UNSET_VAR]
        solved = polynomials._solve_in_free_variables(compressed, free)
        free_set = set(free)
        relevant: set[Any] = set()
        values: dict[int, Any] = {}
        for s, v in compressed.items():
            g = position[dga.aug_comm_symbols_to_symbols[s]]
            if g not in read:
                continue
            if v is polynomials.UNSET_VAR:
                relevant.add(s)
            else:
                values[g] = solved[s]
                relevant |= solved[s].free_symbols & free_set
        variables = [s for s in free if s in relevant]
        weight = 2 ** (len(free) - len(variables))
        terms = {g: polynomials._integer_terms(v, variables, 2) for g, v in values.items()}
        free_position = {position[dga.aug_comm_symbols_to_symbols[s]]: t for t, s in enumerate(variables)}
        for chunk in range(1 << max(0, len(variables) - lane_bits)):
            masks, n_words, n_lanes = _lane_masks(len(variables), chunk, lane_bits)
            zero, ones = np.zeros(n_words, dtype=np.uint64), np.full(n_words, _ONES, dtype=np.uint64)
            eps: dict[int, np.ndarray] = {}
            for g in read:
                if g in free_position:
                    eps[g] = masks[free_position[g]]
                elif g in terms:
                    value = zero.copy()
                    for c, exponents in terms[g]:
                        if c % 2:
                            term = ones.copy()
                            for t, e in enumerate(exponents):
                                if e:
                                    term &= masks[t]
                            value ^= term
                    eps[g] = value
                else:
                    eps[g] = zero  # a generator the augmentation sends to 0 (not degree 0, or not in compressed)
            matrices = {k: np.zeros((len(by_degree.get(k, [])), len(by_degree.get(shift(k, -1), [])), n_words),
                                    dtype=np.uint64) for k in needed}
            for g, x, word in slots:
                entry = ones.copy()
                for y in word:
                    entry &= eps[y]
                matrices[gradings[g]][index_in_degree[g], index_in_degree[x]] ^= entry
            ranks = {k: lane_ranks(matrices[k])[:n_lanes] for k in needed}
            dims = np.stack([len(by_degree.get(k, [])) - ranks[k] - ranks.get(shift(k, 1), 0) for k in degrees],
                            axis=1) if degrees else np.zeros((n_lanes, 0), dtype=np.int64)
            rows, multiplicity = np.unique(dims, axis=0, return_counts=True)
            for row, c in zip(rows, multiplicity, strict=True):
                counts[tuple(zip(degrees, (int(v) for v in row), strict=True))] += int(c) * weight
    return dict(counts)


def linearized_poincare_polys(dga: DGA, lane_bits: int = LANE_BITS_DEFAULT) -> dict[Expr, int]:
    """linearized_poincare_counts with each key turned into its Poincare polynomial, as bilin_poincare_poly gives
    it."""
    return {_poincare_poly_from_dims(key): n for key, n in linearized_poincare_counts(dga, lane_bits).items()}
