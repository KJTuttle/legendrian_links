"""Augmentations of the LCH DGA of a plat in R^3 over F_p, counted by one sweep of the front from left to right.

The sweep builds no differential and solves no equations. It gives the same augmentations as solving the equations
e(d a) = 0 (polynomials.zero_set). HR below is Henry-Rutherford, "Ruling polynomials and augmentations over finite
fields", arXiv:1308.4662v2.

The recursion. The n strands are numbered 0 to n - 1 from the top, and D is a strictly upper triangular n x n matrix
over F_p.

- Start: D[2i][2i+1] is the start value of left cusp i, the value of the t monomial of the disks that begin there. All
  other entries are 0.
- At a front crossing of strands k and k + 1, D[k][k+1] must be 0; otherwise this partial choice is dropped. The chord
  of the crossing takes a value v: any element of F_p when its degree is 0 mod grading_mod, and 0 otherwise. Let s_u
  and s_d be the orientation signs of the crossing's 'u' and 'd' corners (DiskCorner.set_lch_orientation). Add s_u v
  times row k + 1 to row k, then s_d v times column k to column k + 1, then swap rows k and k + 1 and columns k and
  k + 1.
- End, after the last front crossing: D[2i][2i+1] = -1 for every i.

The augmentations are exactly the choices of values that get through. The chords of the right cusps have degree 1, so
they go to 0; with grading_mod 1 they have degree 0 too, and their n/2 values are free.

Why it is true. A partial disk with ends i < j before a column is a path of disk segments from column 0 up to that
column, whose corners are all 'u' or 'd' and whose boundary strands arrive at heights i (top) and j (bottom). Its value
is its t monomial times, for each corner, the orientation sign of the corner times the value of its chord. Then D[i][j]
is the sum of the values of the partial disks with ends i < j:

- Column 0 holds only the strips at the left cusps, which is the start matrix.
- At a crossing of strands k and k + 1, a partial disk with ends (k, k + 1) cannot go on. Any other can pass with no
  corner, and strands k and k + 1 trade places. If its top end is k + 1 it can also turn at a 'u' corner and leave at
  height k + 1, with factor s_u v. If its bottom end is k it can also turn at a 'd' corner and leave at height k, with
  factor s_d v. So the matrix D' after the crossing has D'[k+1][j] = D[k][j] + s_u v D[k+1][j] for j > k + 1 and
  D'[i][k] = D[i][k+1] + s_d v D[i][k] for i < k, and D'[k][k+1] = 0; the other entries only move. As D[k][k+1] = 0,
  this is the recursion. It uses no relation between s_u and s_d, so it holds for every p and grading_mod.

The equations. An LCH disk whose positive corner is on its right, at a front crossing q of strands k and k + 1, is a
partial disk with ends (k, k + 1) that stops there. No other LCH disk has its positive corner at q: a disk that starts
at q goes right and ends at another positive corner, or in the last column between strands 2i and 2i + 1, which have
just crossed at the chord of right cusp i, so that only the loop of that cusp ends there. So e(dq) = D[k][k+1] up to a
sign that depends only on q. The chord c of right cusp i has one more disk, the loop, with value 1, and its signs are
all +1. So e(dc) = 1 + D[2i][2i+1].

HR have this recursion in their conventions (Lemma 5.4 with formula (11)), and the bijection between augmentations and
A-form Morse complex sequences (Theorem 5.2), for fronts in nearly plat position. They put the base points at right
cusps, start with 1 at every left cusp and give negative signs to other quadrants. The argument above is for the
conventions of this package, with base points at left cusps and the signs of DiskCorner, and needs no translation.
"""
from __future__ import annotations

import sys
from collections.abc import Iterator
from dataclasses import dataclass
from functools import cached_property
from math import isqrt
from typing import Any, NamedTuple

import numpy as np

from .rulings import _is_graded

# The default limits of a sweep. Each is an argument of the functions that check it.
MAX_MATRICES = 1 << 22      # matrices made at one crossing, before equal ones are merged
MAX_BYTES = 1 << 31         # estimated memory

# (s_u, s_d), the orientation signs of the 'u' and 'd' corners of a crossing (DiskCorner.set_lch_orientation), by the
# directions of the upper and the lower strand on its left.
CORNER_SIGNS = {('r', 'r'): (1, -1), ('l', 'l'): (-1, 1), ('r', 'l'): (1, 1), ('l', 'r'): (1, 1)}


class SweepLimitError(ValueError):
    """Raised before a sweep would go over one of its limits. limit is the name of the argument that sets the limit,
    and crossing the front crossing where it was reached, counted from 0 (None when it was not at a crossing)."""

    def __init__(self, message: str, limit: str, crossing: int | None = None) -> None:
        super().__init__(message)
        self.limit = limit
        self.crossing = crossing


def _entry_type(p: int) -> type[np.signedinteger[Any]]:
    """The smallest integer type that holds p(p - 1), the largest value a sweep computes before it reduces mod p."""
    for dtype in (np.int8, np.int16, np.int32, np.int64):
        if p * (p - 1) <= np.iinfo(dtype).max:
            return dtype
    raise ValueError(f"p = {p} is too large: the sweep needs p(p - 1) < 2^63, so that no product overflows an int64")


def _check_prime(p: int) -> None:
    """Raise ValueError unless p is a prime that _entry_type accepts."""
    if p >= 2:
        _entry_type(p)      # refuse a large p before looking for its divisors
    if p < 2 or any(p % d == 0 for d in range(2, isqrt(p) + 1)):
        raise ValueError(f"p = {p} is not a prime: augmentations are counted over the field F_p")


class Crossing(NamedTuple):
    """A front crossing of strands k and k + 1, with the degree of its chord and the signs of its corners."""
    k: int
    degree: int
    s_u: int
    s_d: int


@dataclass(frozen=True)
class FrontData:
    """An oriented, graded plat front with values at its left cusps: what a sweep needs to know, checked when made.

    The directions and potentials are those of the strands just before the first crossing, from the top. The sweep
    carries them through the crossings and derives each chord's degree and corner signs from them (see crossings), so
    these always belong to an oriented, graded front.

    The parities of the potentials are not compared with the directions, as potentials may be given mod an odd
    grading_mod. Over odd p the DGA needs the two to agree; plat_front makes sure of that for a PlatDiagram.

    :param n_strands: number of strands, even; left and right cusp i join strands 2i and 2i + 1
    :param front_crossings: k for a crossing of strands k and k + 1, from left to right
    :param directions: 'r' or 'l' for each strand, as LineSegment.orientation
    :param potentials: the Maslov potential of each strand
    :param start_values: the value of the t monomial at each left cusp, a unit mod p
    :param p: a prime
    :param grading_mod: augmentations are nonzero only at chords of degree 0 mod grading_mod (0: of degree 0)
    """
    n_strands: int
    front_crossings: tuple[int, ...]
    directions: tuple[str, ...]
    potentials: tuple[int, ...]
    start_values: tuple[int, ...]
    p: int
    grading_mod: int = 0

    def __post_init__(self) -> None:
        n = self.n_strands
        _check_prime(self.p)
        if self.grading_mod < 0:
            raise ValueError(f"grading_mod must be >= 0, not {self.grading_mod}")
        if n < 2 or n % 2:
            raise ValueError(f"A plat needs a positive even number of strands, not {n}")
        for k in self.front_crossings:
            if not 0 <= k <= n - 2:
                raise ValueError(f"Crossing {k} is out of range: {n} strands have crossings 0 to {n - 2}")
        if len(self.directions) != n or len(self.potentials) != n:
            raise ValueError(f"directions and potentials need one entry per strand ({n}), not {len(self.directions)} "
                             f"and {len(self.potentials)}")
        if any(d not in ('l', 'r') for d in self.directions):
            raise ValueError(f"Each direction must be 'l' or 'r', not {self.directions}")
        if len(self.start_values) != n // 2:
            raise ValueError(f"start_values needs one entry per left cusp ({n // 2}), not {len(self.start_values)}")
        if any(s % self.p == 0 for s in self.start_values):
            raise ValueError(f"start_values must be units mod {self.p}, not {self.start_values}")
        self._check_cusps('left', self.directions, self.potentials)
        self._check_cusps('right', *self._carried[1:])

    def _check_cusps(self, side: str, directions: tuple[str, ...], potentials: tuple[int, ...]) -> None:
        """Raise ValueError unless the two strands of every cusp on one side point opposite ways, and the potential of
        the upper one is that of the lower one plus 1 mod grading_mod."""
        for i in range(0, self.n_strands, 2):
            if directions[i] == directions[i + 1]:
                raise ValueError(f"Strands {i} and {i + 1} meet at a {side} cusp, so they must point opposite ways, "
                                 f"not both {directions[i]!r}")
            step = potentials[i] - potentials[i + 1]
            if not _is_graded(step - 1, self.grading_mod):
                wanted = f"1 mod {self.grading_mod}" if self.grading_mod else "1"
                raise ValueError(f"Strands {i} and {i + 1} meet at a {side} cusp, so their Maslov potentials must "
                                 f"differ by {wanted} (upper minus lower), not {step}")

    @cached_property
    def _carried(self) -> tuple[tuple[Crossing, ...], tuple[str, ...], tuple[int, ...]]:
        """The crossings, and the directions and potentials of the strands after the last one. A strand keeps both
        through a crossing."""
        directions, potentials = list(self.directions), list(self.potentials)
        crossings = []
        for k in self.front_crossings:
            s_u, s_d = CORNER_SIGNS[directions[k], directions[k + 1]]
            crossings.append(Crossing(k, potentials[k] - potentials[k + 1], s_u, s_d))
            directions[k], directions[k + 1] = directions[k + 1], directions[k]
            potentials[k], potentials[k + 1] = potentials[k + 1], potentials[k]
        return tuple(crossings), tuple(directions), tuple(potentials)

    @property
    def crossings(self) -> tuple[Crossing, ...]:
        """The crossings from left to right. The degree of a chord is the potential of its upper strand minus that of
        its lower strand, just left of the crossing."""
        return self._carried[0]

    def n_values(self, crossing: Crossing) -> int:
        """How many values the chord of a crossing may take: p when its degree is 0 mod grading_mod, and otherwise 1
        (the value 0)."""
        return self.p if _is_graded(crossing.degree, self.grading_mod) else 1

    @property
    def n_free_cusps(self) -> int:
        """The number of right cusps whose chord takes any value: all of them when grading_mod is 1, else none."""
        return self.n_strands // 2 if self.grading_mod == 1 else 0


class _Entries:
    """How a layer stores its matrices: an array with one row for each entry above the diagonal and one column for
    each matrix. pack turns every matrix into the same number of 64-bit words, an exact encoding: each entry has its
    own bits, and none is split between two words."""

    def __init__(self, front: FrontData) -> None:
        n = front.n_strands
        self.pairs = [(i, j) for i in range(n) for j in range(i + 1, n)]
        self.position = {pair: e for e, pair in enumerate(self.pairs)}
        self.dtype = _entry_type(front.p)
        self.bits = (front.p - 1).bit_length()
        self.per_word = 64 // self.bits
        self.n_words = -(-len(self.pairs) // self.per_word)
        self.matrix_bytes = len(self.pairs) * np.dtype(self.dtype).itemsize

    def start(self, front: FrontData) -> np.ndarray:
        """The single start matrix."""
        entries = np.zeros((len(self.pairs), 1), dtype=self.dtype)
        for i, value in enumerate(front.start_values):
            entries[self.position[2 * i, 2 * i + 1]] = value % front.p
        return entries

    def pack(self, entries: np.ndarray) -> np.ndarray:
        """The code of each matrix, as an array with n_words rows."""
        words = np.zeros((self.n_words, entries.shape[1]), dtype=np.uint64)
        for e, row in enumerate(entries):
            word, place = divmod(e, self.per_word)
            words[word] |= row.astype(np.uint64) << np.uint64(place * self.bits)
        return words

    def cross(self, entries: np.ndarray, crossing: Crossing, n_values: int, p: int) -> np.ndarray:
        """The matrices after a crossing for the chord values 0, ..., n_values - 1, given matrices with D[k][k+1] = 0.
        Matrix m with value v becomes column v * (number of matrices) + m."""
        k, at = crossing.k, self.position
        after = np.zeros((len(self.pairs), n_values, entries.shape[1]), dtype=self.dtype)
        values = np.arange(n_values, dtype=np.int64)[:, None]
        up, down = ((sign * values % p).astype(self.dtype) for sign in (crossing.s_u, crossing.s_d))
        swap = {k: k + 1, k + 1: k}
        for e, (i, j) in enumerate(self.pairs):
            if (i, j) == (k, k + 1):
                continue        # no partial disk leaves with these ends
            moved = entries[at[swap.get(i, i), swap.get(j, j)]]
            if i == k + 1:
                after[e] = (moved + up * entries[at[k + 1, j]]) % p
            elif j == k:
                after[e] = (moved + down * entries[at[i, k]]) % p
            else:
                after[e] = moved
        return after.reshape(len(self.pairs), -1)


class _Merged(NamedTuple):
    """Equal codes grouped together."""
    order: np.ndarray       # the codes in an order that puts equal ones next to each other
    starts: np.ndarray      # where each group starts in that order


def _merge(codes: np.ndarray) -> _Merged:
    """Group the equal columns of codes, comparing whole codes."""
    order = np.lexsort(codes)
    ordered = codes[:, order]
    is_new = np.ones(len(order), dtype=bool)
    is_new[1:] = (ordered[:, 1:] != ordered[:, :-1]).any(axis=0)
    return _Merged(order, np.flatnonzero(is_new))


class _Layer(NamedTuple):
    """The distinct matrices after a crossing (or at the start), and the number of ways to reach each: int64 when
    every count fits, Python integers otherwise."""
    entries: np.ndarray
    ways: np.ndarray


class _Limits(NamedTuple):
    """The limits of one sweep."""
    max_matrices: int
    max_bytes: int

    def check(self, crossing: int, k: int, n_matrices: int, n_bytes: int) -> None:
        """Raise SweepLimitError if a crossing would make more matrices, or need more memory, than allowed."""
        where = f"At front crossing {crossing} (counted from 0, strands {k} and {k + 1}) the sweep"
        if n_matrices > self.max_matrices:
            raise SweepLimitError(f"{where} would make up to {n_matrices} matrices, more than max_matrices = "
                                  f"{self.max_matrices}. Give a larger max_matrices, or a front with fewer strands or "
                                  "crossings", 'max_matrices', crossing)
        if n_bytes > self.max_bytes:
            raise SweepLimitError(f"{where} would need about {n_bytes} bytes, more than max_bytes = {self.max_bytes}. "
                                  "Give a larger max_bytes if the computer has the memory, or a front with fewer "
                                  "strands or crossings", 'max_bytes', crossing)


def _ways_type(front: FrontData) -> tuple[Any, int]:
    """The type for the numbers of ways, and a bound for the bytes of each. No number of ways exceeds p to the number
    of crossings with a free value, so int64 is exact when that fits."""
    bound = front.p ** sum(front.n_values(crossing) > 1 for crossing in front.crossings)
    if bound <= np.iinfo(np.int64).max:
        return np.int64, 8
    return object, 8 + sys.getsizeof(bound)


def _sweep(front: FrontData, limits: _Limits) -> Iterator[_Layer]:
    """The layers of the sweep: the start, then one after each crossing."""
    form = _Entries(front)
    ways_type, ways_bytes = _ways_type(front)
    layer = _Layer(form.start(front), np.ones(1, dtype=ways_type))
    yield layer
    for c, crossing in enumerate(front.crossings):
        n_values = front.n_values(crossing)
        may_cross = np.flatnonzero(layer.entries[form.position[crossing.k, crossing.k + 1]] == 0)
        made = n_values * len(may_cross)
        # Both layers and the matrices before merging; the codes twice; and the index arrays and temporaries
        n_bytes = ((len(layer.ways) + 2 * made) * (form.matrix_bytes + ways_bytes) + made * form.matrix_bytes
                   + made * (16 * form.n_words + 80))
        limits.check(c, crossing.k, made, n_bytes)
        after = form.cross(layer.entries[:, may_cross], crossing, n_values, front.p)
        merged = _merge(form.pack(after))
        ways = np.tile(layer.ways[may_cross], n_values)[merged.order]
        if made:
            ways = np.add.reduceat(ways, merged.starts)
        layer = _Layer(after[:, merged.order[merged.starts]], ways)
        yield layer


def _satisfies_end(front: FrontData, layer: _Layer) -> np.ndarray:
    """Which matrices of the last layer satisfy the equations of the right cusps, D[2i][2i+1] = -1 for every i."""
    position = _Entries(front).position
    cusps = [position[i, i + 1] for i in range(0, front.n_strands, 2)]
    return (layer.entries[cusps] == front.p - 1).all(axis=0)


def count_augmentations(front: FrontData, *, max_matrices: int = MAX_MATRICES, max_bytes: int = MAX_BYTES) -> int:
    """The exact number of augmentations, with the factor p^(n_strands / 2) of the free right cusps when grading_mod
    is 1. Keeps one layer of matrices at a time and lists nothing.

    :param max_matrices: the most matrices made at one crossing, before equal ones are merged
    :param max_bytes: the most memory, estimated from the same number
    :raises SweepLimitError: before a crossing that would go over a limit
    """
    for layer in _sweep(front, _Limits(max_matrices, max_bytes)):
        last = layer
    return sum(last.ways[_satisfies_end(front, last)].tolist()) * front.p ** front.n_free_cusps


def layer_sizes(front: FrontData, *, max_matrices: int = MAX_MATRICES, max_bytes: int = MAX_BYTES) -> list[int]:
    """The number of distinct matrices at the start and after each crossing."""
    return [len(layer.ways) for layer in _sweep(front, _Limits(max_matrices, max_bytes))]
