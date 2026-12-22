"""Augmentations of the LCH DGA of a plat in R^3 over F_p, counted and listed by one sweep of the front.

The sweep goes from left to right, builds no differential and solves no equations. It gives the same augmentations as
solving the equations e(d a) = 0 (polynomials.zero_set). HR below is Henry-Rutherford, "Ruling polynomials and
augmentations over finite fields", arXiv:1308.4662v2.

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
cusps, start with 1 at every left cusp and give negative signs to the quadrants on the right of the understrand at every
crossing. The argument above is for the conventions of this package, with base points at left cusps and the signs of
DiskCorner, and needs no translation.

One sign for each strand. D^2 need not be 0 when s_u = s_d and v is not 0, which happens for odd grading_mod and odd p.
Let g_i = 1 if the strand at height i points right and -1 if it points left, G the diagonal matrix of the g_i, and
M = G D. Let E have a single 1, at (k, k + 1), and let P swap k and k + 1. Then M' = B^-1 M B at every crossing, with
B = (1 + s_d v E) P: as D[k][k+1] = 0, the recursion is D' = A D B with A = P (1 + s_u v E). The strands keep their
directions, so G' = P G P and G' A = P (1 + g_k g_(k+1) s_u v E) G. In each case of CORNER_SIGNS g_k g_(k+1) s_u = -s_d,
so G' A = P (1 - s_d v E) G = B^-1 G. At the start M is nonzero only at places (2i, 2i + 1), so M^2 = 0 there, and then
before every column. The sweep itself works with D and does not need G.

M is the matrix of HR's sequences for the chord values e_R(q) = e(q) if the overstrand (the upper one on the left of the
crossing) points left and the understrand right, and e_R(q) = -e(q) otherwise: this is (8) and (11) of HR, where the
handleslide before q has coefficient -s_d v. M starts with g_(2i) times the start value of left cusp i and ends with
-g_(2i). Multiplying the strands by units that are constant between cusps turns the starts into 1, as in HR, moves the
signs and monomials to the marked right cusps and rescales the chord values. So over all units t_j together the
augmentations for the two conventions correspond one to one.

Dropping matrices that cannot finish. M is strictly upper triangular with M^2 = 0 and has no homology, as every strand
is paired with another at the start and conjugation keeps this. So the strands pair up in a unique way: some triangular
change of basis makes M nonzero exactly at the pairs (i, partner of i). The pairing depends only on the ranks of the
blocks "rows from i down, columns up to j", which signs on the rows do not change, so it can be computed from D
(_pairings). For an augmentation these pairings form a normal ruling of the front that is graded mod grading_mod (HR,
Section 6.1.2 with Lemma 4.5, where the ruling is built from the Morse complex sequence). That proof uses a field,
M^2 = 0, strands paired at the left cusps, M[k][k+1] = 0 before a crossing, and v = 0 unless the degree is 0 mod
grading_mod; it does not use the parity of the degrees. So a matrix whose pairing is not completed by any graded normal
ruling to its right can be dropped (_completable_pairings). This changes time and memory, never the answer.

The module has two layers. FrontData, count_augmentations and list_augmentations know only numbers. plat_front,
plat_count and plat_augmentations read these numbers from a PlatDiagram, which needs neither disks nor a DGA.
SweepSource gives the list to a DGA (PlatDiagram.set_lch with aug_method='sweep').
"""
from __future__ import annotations

import sys
from collections.abc import Iterator, Sequence
from dataclasses import dataclass
from functools import cached_property
from math import isqrt
from typing import TYPE_CHECKING, Any, NamedTuple

import numpy as np

from .algebra.aug_table import AugTable
from .rulings import _component_shifts, _is_graded, _shifted_potential

if TYPE_CHECKING:
    from sympy.core.symbol import Symbol

    from .front import Chord
    from .plat_diagram import PlatDiagram

# The default limits of a sweep. Each is an argument of the functions that check it.
MAX_MATRICES = 1 << 22      # matrices made at one crossing, before equal ones are merged
MAX_BYTES = 1 << 31         # estimated memory
MAX_ROWS = 10_000_000       # augmentations listed

PAIRING_CHUNK = 1 << 14     # matrices whose pairings are computed at once, which bounds the memory of that step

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


def _pairings(entries: np.ndarray, front: FrontData) -> np.ndarray:
    """The pairing of the strands given by each matrix (see "Dropping" in the module docstring), as an array with one
    row for each matrix: the partner of every strand.

    Takes the rows from the bottom up. While the leftmost nonzero entry of a row lies in a column that a lower row owns,
    a multiple of that reduced row clears it. If no row owns the column, this row does, and the two strands are
    partners. Rows are multiplied by units instead of dividing, so no value exceeds p(p - 1)."""
    n, p, n_matrices = front.n_strands, front.p, entries.shape[1]
    matrices = np.zeros((n_matrices, n, n), dtype=entries.dtype)
    rows, columns = np.triu_indices(n, 1)
    matrices[:, rows, columns] = entries.T
    owner = np.full((n_matrices, n), -1)
    partner = np.full((n_matrices, n), -1)
    for i in range(n - 1, -1, -1):
        left = np.arange(n_matrices)        # the matrices whose row i is not reduced yet
        while len(left):
            nonzero = matrices[left, i] != 0
            some = nonzero.any(axis=1)
            left, column = left[some], nonzero[some].argmax(axis=1)
            lower = owner[left, column]
            new = lower < 0
            owner[left[new], column[new]] = i
            partner[left[new], i], partner[left[new], column[new]] = column[new], i
            left, column, lower = left[~new], column[~new], lower[~new]
            entry, pivot = matrices[left, i, column][:, None], matrices[left, lower, column][:, None]
            matrices[left, i] = (matrices[left, i] * pivot % p + (p - entry) * matrices[left, lower]) % p
    if (partner < 0).any():
        raise RuntimeError("A matrix of the sweep leaves a strand without a partner, which M^2 = 0 rules out")
    return partner


def _completable_pairings(front: FrontData, limits: _Limits) -> list[set[tuple[int, ...]]]:
    """The pairings (partner of each strand) at the start and after each crossing that some normal ruling, graded mod
    grading_mod, completes from there to the right cusps. One sweep of rulings from right to left: the moves of a ruling
    at a crossing, pass or switch (rulings._sweep), are the same read backwards."""
    pairing_bytes = 200 + 8 * front.n_strands       # a tuple of small integers and its place in a set
    layers = [{tuple(i ^ 1 for i in range(front.n_strands))}]
    n_bytes = pairing_bytes
    for c in range(len(front.crossings) - 1, -1, -1):
        crossing = front.crossings[c]
        k, made = crossing.k, 2 * len(layers[-1])
        limits.check(c, k, made, n_bytes + made * pairing_bytes, "sweep of rulings", "pairings",
                     "or prune=False")
        before = set()
        for pairing in layers[-1]:
            a, b = pairing[k], pairing[k + 1]
            if a == k + 1:
                continue        # strands that have just crossed are not partners
            passed = list(pairing)
            passed[k], passed[k + 1] = b, a
            passed[a], passed[b] = k + 1, k
            before.add(tuple(passed))
            # A switch keeps the pairing. The two eyes are nested or disjoint on both sides of it.
            if front.n_values(crossing) > 1 and ((a < k and b > k + 1) or k + 1 < b < a or b < a < k):
                before.add(pairing)
        layers.append(before)
        n_bytes += len(before) * pairing_bytes
    return layers[::-1]


def _can_finish(entries: np.ndarray, front: FrontData, completable: set[tuple[int, ...]]) -> np.ndarray:
    """Which matrices have a pairing in completable. Works on PAIRING_CHUNK matrices at a time."""
    can = np.zeros(entries.shape[1], dtype=bool)
    for start in range(0, len(can), PAIRING_CHUNK):
        found, which = np.unique(_pairings(entries[:, start:start + PAIRING_CHUNK], front), axis=0, return_inverse=True)
        good = np.array([tuple(pairing) in completable for pairing in found.tolist()], dtype=bool)
        can[start:start + PAIRING_CHUNK] = good[which.reshape(-1)]
    return can


class _Layer(NamedTuple):
    """The distinct matrices after a crossing (or at the start), and the number of ways to reach each: int64 when
    every count fits, Python integers otherwise. For a list, children[m, v] is the matrix of this layer that matrix m
    of the layer before goes to with chord value v, or -1 when there is none."""
    entries: np.ndarray
    ways: np.ndarray
    children: np.ndarray | None = None


class _Limits(NamedTuple):
    """The limits of one sweep."""
    max_matrices: int
    max_bytes: int

    def check(self, crossing: int, k: int, n_matrices: int, n_bytes: int, what: str = "sweep",
              things: str = "matrices", advice: str = "or a front with fewer strands or crossings") -> None:
        """Raise SweepLimitError if a crossing would make more matrices (or other things that max_matrices bounds), or
        need more memory, than allowed."""
        where = f"At front crossing {crossing} (counted from 0, strands {k} and {k + 1}) the {what}"
        if n_matrices > self.max_matrices:
            raise SweepLimitError(f"{where} would make up to {n_matrices} {things}, more than max_matrices = "
                                  f"{self.max_matrices}. Give a larger max_matrices, {advice}", 'max_matrices',
                                  crossing)
        if n_bytes > self.max_bytes:
            raise SweepLimitError(f"{where} would need about {n_bytes} bytes, more than max_bytes = {self.max_bytes}. "
                                  f"Give a larger max_bytes if the computer has the memory, {advice}", 'max_bytes',
                                  crossing)


def _ways_type(front: FrontData) -> tuple[Any, int]:
    """The type for the numbers of ways, and a bound for the bytes of each. No number of ways exceeds p to the number
    of crossings with a free value, so int64 is exact when that fits."""
    bound = front.p ** sum(front.n_values(crossing) > 1 for crossing in front.crossings)
    if bound <= np.iinfo(np.int64).max:
        return np.int64, 8
    return object, 8 + sys.getsizeof(bound)


def _dropped(layer: _Layer, front: FrontData, completable: set[tuple[int, ...]]) -> _Layer:
    """The layer without the matrices whose pairing is not completable."""
    can = _can_finish(layer.entries, front, completable)
    children = layer.children
    if children is not None:
        renumbered = np.append(np.where(can, np.cumsum(can) - 1, -1), -1)      # the last entry sends -1 to -1
        children = renumbered[children]
    return _Layer(layer.entries[:, can], layer.ways[can], children)


def _sweep(front: FrontData, limits: _Limits, prune: bool, with_children: bool = False) -> Iterator[_Layer]:
    """The layers of the sweep: the start, then one after each crossing. With prune, matrices whose pairing no graded
    normal ruling completes are dropped from each. With with_children each layer has its table of children, and the
    memory estimate assumes that the caller keeps them all."""
    form = _Entries(front)
    ways_type, ways_bytes = _ways_type(front)
    completable = _completable_pairings(front, limits) if prune else []
    layer = _Layer(form.start(front), np.ones(1, dtype=ways_type))
    if prune:
        layer = _dropped(layer, front, completable[0])
    yield layer
    kept_bytes = 0      # the tables of children so far
    for c, crossing in enumerate(front.crossings):
        n_values = front.n_values(crossing)
        if not len(layer.ways):     # no matrix is left, so all later layers are empty too
            yield layer._replace(children=np.empty((0, n_values), dtype=np.int64) if with_children else None)
            continue
        may_cross = np.flatnonzero(layer.entries[form.position[crossing.k, crossing.k + 1]] == 0)
        made = n_values * len(may_cross)
        # Both layers and the matrices before merging; the codes twice; and the index arrays and temporaries
        n_bytes = ((len(layer.ways) + 2 * made) * (form.matrix_bytes + ways_bytes) + made * form.matrix_bytes
                   + made * (16 * form.n_words + 80))
        if with_children:
            kept_bytes += 8 * n_values * len(layer.ways)
            n_bytes += kept_bytes + 8 * n_values * len(layer.ways) + 24 * made
        limits.check(c, crossing.k, made, n_bytes)
        after = form.cross(layer.entries[:, may_cross], crossing, n_values, front.p)
        merged = _merge(form.pack(after))
        ways = np.tile(layer.ways[may_cross], n_values)[merged.order]
        if made:
            ways = np.add.reduceat(ways, merged.starts)
        children = None
        if with_children:
            group = np.empty(made, dtype=np.int64)
            group[merged.order] = np.repeat(np.arange(len(merged.starts)), np.diff(merged.starts, append=made))
            children = np.full((len(layer.ways), n_values), -1, dtype=np.int64)
            children[may_cross] = group.reshape(n_values, -1).T
        layer = _Layer(after[:, merged.order[merged.starts]], ways, children)
        if prune:
            layer = _dropped(layer, front, completable[c + 1])
        yield layer


def _satisfies_end(front: FrontData, layer: _Layer) -> np.ndarray:
    """Which matrices of the last layer satisfy the equations of the right cusps, D[2i][2i+1] = -1 for every i."""
    position = _Entries(front).position
    cusps = [position[i, i + 1] for i in range(0, front.n_strands, 2)]
    return (layer.entries[cusps] == front.p - 1).all(axis=0)


def count_augmentations(front: FrontData, *, max_matrices: int = MAX_MATRICES, max_bytes: int = MAX_BYTES,
                        prune: bool = True) -> int:
    """The exact number of augmentations, with the factor p^(n_strands / 2) of the free right cusps when grading_mod
    is 1. Keeps one layer of matrices at a time and lists nothing.

    :param max_matrices: the most matrices made at one crossing, before equal ones are merged
    :param max_bytes: the most memory, estimated from the same number
    :param prune: drop matrices that cannot finish (see the module docstring). The answer is the same without it
    :raises SweepLimitError: before a crossing that would go over a limit
    """
    for layer in _sweep(front, _Limits(max_matrices, max_bytes), prune):
        last = layer
    return sum(last.ways[_satisfies_end(front, last)].tolist()) * front.p ** front.n_free_cusps


def layer_sizes(front: FrontData, *, max_matrices: int = MAX_MATRICES, max_bytes: int = MAX_BYTES,
                prune: bool = True) -> list[int]:
    """The number of distinct matrices kept at the start and after each crossing."""
    return [len(layer.ways) for layer in _sweep(front, _Limits(max_matrices, max_bytes), prune)]


class AugmentationList(NamedTuple):
    """Every augmentation, by its values at the front crossings."""
    values: np.ndarray      # values[a, c] in 0, ..., p - 1 is the value of augmentation a at front crossing c
    n_free_cusps: int       # the chords of this many right cusps take any value too, independently (grading_mod 1)


def list_augmentations(front: FrontData, *, max_rows: int = MAX_ROWS, max_matrices: int = MAX_MATRICES,
                       max_bytes: int = MAX_BYTES, prune: bool = True) -> AugmentationList:
    """All augmentations by their values at the front crossings, one row for each, in lexicographic order. This differs
    from the order in which polynomials.zero_set finds them.

    The chords of the right cusps go to 0. With grading_mod 1 they are free instead: the array still has one row for
    each choice of values at the front crossings, and n_free_cusps says how many free chords it leaves out, so
    count_augmentations is p^n_free_cusps times the number of rows.

    A backward pass finds how many rows each matrix completes to, so only rows that finish are built.

    :param max_rows: the most rows, compared with their exact number before any row is built
    :param max_matrices: as for count_augmentations
    :param max_bytes: as for count_augmentations; the list also keeps, for each crossing, where each matrix goes
    :param prune: as for count_augmentations
    :raises SweepLimitError: before going over a limit. count_augmentations may still finish
    """
    limits = _Limits(max_matrices, max_bytes)
    tables = []
    for layer in _sweep(front, limits, prune, with_children=True):
        last = layer
        if layer.children is not None:
            tables.append(layer.children)
    ends = _satisfies_end(front, last)
    n_rows = sum(last.ways[ends].tolist())
    dtype = _entry_type(front.p)
    n_values = max((table.shape[1] for table in tables), default=1)
    n_bytes = (n_rows * (len(tables) * np.dtype(dtype).itemsize + 8 * (2 * n_values + 6))
               + 2 * sum(table.nbytes for table in tables))
    if n_rows > max_rows:
        raise SweepLimitError(f"The list would have {n_rows} rows, more than max_rows = {max_rows}. Give a larger "
                              "max_rows, or use count_augmentations, which lists nothing", 'max_rows')
    if n_bytes > max_bytes:
        raise SweepLimitError(f"The list of {n_rows} rows would need about {n_bytes} bytes, more than max_bytes = "
                              f"{max_bytes}. Give a larger max_bytes if the computer has the memory, or use "
                              "count_augmentations, which lists nothing", 'max_bytes')
    # completions[c][m]: the number of ways to finish from matrix m of layer c, with a last entry 0 for "no matrix"
    completions = [np.append(ends.astype(np.int64), 0)]
    for table in reversed(tables):
        completions.append(np.append(completions[-1][table].sum(axis=1), 0))
    completions.reverse()
    # Partial rows in lexicographic order, each by its last matrix. A partial row fills as many rows as it completes to.
    values = np.empty((n_rows, len(tables)), dtype=dtype)
    matrix = np.zeros(min(n_rows, 1), dtype=np.int64)
    for c, table in enumerate(tables):
        following = table[matrix]
        n_following = completions[c + 1][following]
        row, value = np.nonzero(n_following)
        values[:, c] = np.repeat(value, n_following[row, value])
        matrix = following[row, value]
    return AugmentationList(values, front.n_free_cusps)


def _unit_values(pd: PlatDiagram, p: int, t_values: Sequence[int] | None) -> list[int]:
    """The value of each t_j mod p, -1 for all of them when t_values is None."""
    units = [-1] * pd.n_components if t_values is None else list(t_values)
    if len(units) != pd.n_components:
        raise ValueError(f"t_values needs one value per component ({pd.n_components}), not {len(units)}: {units}")
    if any(u % p == 0 for u in units):
        raise ValueError(f"t_values must be units mod {p}, not {units}: give each t_j a value that {p} does not divide")
    return [u % p for u in units]


def _check_grading_mod(pd: PlatDiagram, grading_mod: int) -> None:
    """Raise ValueError unless every base point has degree -2 rot = 0 mod grading_mod."""
    if grading_mod < 0:
        raise ValueError(f"grading_mod must be >= 0, not {grading_mod}")
    for j, knot in enumerate(pd.knots):
        if not _is_graded(2 * knot['rot'], grading_mod):
            raise ValueError(f"grading_mod {grading_mod} does not divide 2 rot = {2 * knot['rot']} of component {j}. "
                             "Choose a divisor of 2 rot of every component (0 only when every rot is 0)")


def _start_values(pd: PlatDiagram, p: int, units: Sequence[int]) -> tuple[int, ...]:
    """The value of the t monomial at each left cusp, as get_disk_base_point_exponents reads it off a disk that starts
    there: each base point on the two strands of the cusp in column 0 gives t_j when it is on the upper strand and that
    strand points left, or on the lower strand and that strand points right, and otherwise t_j^-1."""
    values = []
    for i in range(0, pd.n_strands, 2):
        value = 1
        for y, direction in ((i, 'l'), (i + 1, 'r')):
            ls = pd.get_line_segment_by_right_xy(x=1, y=y)
            if ls.t_label:
                assert ls.knot_label is not None    # labeled when the diagram is built
                value = value * pow(units[ls.knot_label], 1 if ls.orientation == direction else -1, p) % p
        values.append(value)
    return tuple(values)


def plat_front(pd: PlatDiagram, p: int, grading_mod: int = 0, t_values: Sequence[int] | None = None,
               maslov_shifts: Sequence[int] | None = None) -> FrontData:
    """The FrontData of a plat in R^3, for the augmentations over F_p that send each t_j to t_values[j].

    The arguments mean what they do in PlatDiagram.lch_dga_with_shifts, and the augmentations are those of that DGA.
    It needs no disks and no DGA, so pd may be made with lazy_disks=True.

    :param grading_mod: must divide 2 rot of every component; 0 needs every rot to be 0
    :param t_values: a unit mod p for each component; None for every t_j = -1
    :param maslov_shifts: added to the Maslov potential of each component. Over odd p their differences must be even,
        because an odd one makes the signs of the gradings disagree with those of the disks
    :raises ValueError: for arguments that this does not allow, a p that is not a prime, and a diagram with 1-handles
    """
    if pd.has_one_handles():
        raise ValueError("The sweep finds augmentations of links in R^3, without 1-handles. For a diagram with "
                         "1-handles use set_lch, which solves the equations of its DGA")
    _check_prime(p)
    _check_grading_mod(pd, grading_mod)
    shifts = _component_shifts(pd, maslov_shifts)
    if p != 2 and any((shift - shifts[0]) % 2 for shift in shifts):
        raise ValueError(f"The differences of maslov_shifts {shifts} must be even over F_{p}: an odd one makes the "
                         "signs of the gradings disagree with those of the disks. Use even differences, or p = 2")
    units = _unit_values(pd, p, t_values)
    strands = [pd.get_line_segment_by_left_xy(x=1, y=y) for y in range(pd.n_strands)]
    return FrontData(
        n_strands=pd.n_strands, front_crossings=tuple(pd.front_crossings),
        directions=tuple(str(ls.orientation) for ls in strands),
        potentials=tuple(_shifted_potential(ls, shifts) for ls in strands),
        start_values=_start_values(pd, p, units), p=p, grading_mod=grading_mod)


def plat_count(pd: PlatDiagram, p: int, grading_mod: int = 0, t_values: Sequence[int] | None = None,
               maslov_shifts: Sequence[int] | None = None, *, max_matrices: int = MAX_MATRICES,
               max_bytes: int = MAX_BYTES, prune: bool = True) -> int:
    """The number of augmentations over F_p of the LCH DGA of a plat in R^3. The arguments are those of plat_front and
    count_augmentations. Always counts all of them, whatever aug_fill_na of the diagram is.

    >>> import legendrian_links as ll
    >>> plat_count(ll.PlatDiagram(n_strands=4, front_crossings=[1, 1, 1], lazy_disks=True), p=3)
    10

    :param prune: drop matrices that cannot finish (see the module docstring). The answer is the same without it
    """
    return count_augmentations(plat_front(pd, p, grading_mod, t_values, maslov_shifts), max_matrices=max_matrices,
                               max_bytes=max_bytes, prune=prune)


class PlatAugmentations(NamedTuple):
    """Every augmentation of a plat, by its values on the chords."""
    values: np.ndarray              # values[a, c] in 0, ..., p - 1 is the value of augmentation a at chords[c]
    chords: tuple[Chord, ...]       # the front crossings, from left to right
    free_chords: tuple[Chord, ...]  # the right cusps when grading_mod is 1: each takes any value, independently


def plat_augmentations(pd: PlatDiagram, p: int, grading_mod: int = 0, t_values: Sequence[int] | None = None,
                       maslov_shifts: Sequence[int] | None = None, *, max_rows: int = MAX_ROWS,
                       max_matrices: int = MAX_MATRICES, max_bytes: int = MAX_BYTES,
                       prune: bool = True) -> PlatAugmentations:
    """All augmentations over F_p of the LCH DGA of a plat in R^3. The arguments are those of plat_front and
    list_augmentations.

    - The rows are in lexicographic order, which differs from the order of DGA.augmentations.
    - Always lists all augmentations. DGA.augmentations lists only some when the diagram has aug_fill_na set.
    - A chord in neither chords nor free_chords is a right cusp and goes to 0.

    :param prune: drop matrices that cannot finish (see the module docstring). The answer is the same without it
    """
    front = plat_front(pd, p, grading_mod, t_values, maslov_shifts)
    found = list_augmentations(front, max_rows=max_rows, max_matrices=max_matrices, max_bytes=max_bytes,
                               prune=prune)
    n_crossings = len(pd.front_crossings)
    # Front crossing c is in column c + 1, and the right cusps follow, one column each
    return PlatAugmentations(
        found.values, tuple(pd.get_chord_from_x(c + 1) for c in range(n_crossings)),
        tuple(pd.get_chord_from_x(n_crossings + 1 + i) for i in range(found.n_free_cusps)))


@dataclass(frozen=True)
class SweepSource:
    """The augmentations of a front as a source for an LCH DGA (algebra.DGA with aug_source). It holds numbers and
    names only, no diagram.

    :param front: the front, whose p and grading_mod must be the coeff_mod and grading_mod of the DGA
    :param crossing_generators: the generator of each front crossing, from left to right
    :param cusp_generators: the generator of each right cusp, from the top
    """
    front: FrontData
    crossing_generators: tuple[Symbol, ...]
    cusp_generators: tuple[Symbol, ...]

    def __post_init__(self) -> None:
        wanted = (len(self.front.front_crossings), self.front.n_strands // 2)
        if (len(self.crossing_generators), len(self.cusp_generators)) != wanted:
            raise ValueError(f"The front has {wanted[0]} crossings and {wanted[1]} right cusps, not "
                             f"{len(self.crossing_generators)} and {len(self.cusp_generators)}")

    def __call__(self, *, max_rows: int = MAX_ROWS, max_matrices: int = MAX_MATRICES, max_bytes: int = MAX_BYTES,
                 prune: bool = True) -> AugTable:
        """Every augmentation, in lexicographic order of the values from left to right. The columns are the crossings
        of degree 0 mod grading_mod, as the others have value 0 in every augmentation. The generators of the right
        cusps are free when grading_mod is 1, and otherwise left out: they have degree 1. The arguments are those of
        list_augmentations.

        :raises SweepLimitError: before going over a limit
        """
        found = list_augmentations(self.front, max_rows=max_rows, max_matrices=max_matrices, max_bytes=max_bytes,
                                   prune=prune)
        graded = np.array([self.front.n_values(crossing) > 1 for crossing in self.front.crossings], dtype=bool)
        if found.values[:, ~graded].any():
            raise RuntimeError("The sweep found an augmentation that is nonzero at a crossing of nonzero degree")
        return AugTable(found.values[:, graded],
                        [g for g, kept in zip(self.crossing_generators, graded, strict=True) if kept],
                        self.cusp_generators[:found.n_free_cusps])


def plat_source(pd: PlatDiagram, front: FrontData) -> SweepSource:
    """The source for front = plat_front(pd, ...) and an LCH DGA of pd, whose generators must be set."""
    # Front crossing c is in column c + 1, and the right cusps follow, one column each
    symbols = [pd.get_lch_generator_from_chord(pd.get_chord_from_x(x)).symbol for x in range(1, len(pd.chords) + 1)]
    n_crossings = len(front.front_crossings)
    return SweepSource(front, tuple(symbols[:n_crossings]), tuple(symbols[n_crossings:]))
