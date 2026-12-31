"""The LCH differential of a plat in R^3 over Z, built by one sweep of the front from left to right.

It gives the signed words of the LCH disks (Disk.is_lch) without listing disks: the same words, signs and order as
PlatDiagram.disks. NRSSZ below is Ng-Rutherford-Shende-Sivek-Zaslow, "Augmentations are sheaves", arXiv:1502.04939v3.

The recursion. The n strands are numbered 0 to n - 1 from the top, and D is a strictly upper triangular n x n matrix.
Its entries are integer combinations of words in the chords (the crossings from left to right, then the right cusps
from the top) and one letter z_i for each left cusp i.

- Start: D[2i][2i+1] = z_i. All other entries are 0.
- At a front crossing of strands k and k + 1 with chord c, let s_u and s_d be the orientation signs of its 'u' and 'd'
  corners (disks.CORNER_SIGNS). Then dc = s_d D[k][k+1], and the matrix D' after the crossing has
      D'[k+1][j] = D[k][j] + s_u c D[k+1][j]   and   D'[k][j] = D[k+1][j]     for j > k + 1,
      D'[i][k] = D[i][k+1] + s_d D[i][k] c     and   D'[i][k+1] = D[i][k]     for i < k,
  and D'[k][k+1] = 0. The other entries stay.
- End, after the last front crossing: the chord of right cusp i has differential 1 + D[2i][2i+1].

In the LCH DGA z_i stands for the base points that a disk passes at left cusp i (LCHMixin.left_cusp_base_points), or for
the empty word when there are none.

Why it is true. A partial disk with ends i < j before a column is a path of disk segments from column 0 up to that
column, whose corners are all 'u' or 'd' and whose boundary strands arrive at heights i (top) and j (bottom). Its sign
is the product of the signs of its corners. Its word is: the chords of its 'u' corners from right to left, then the
letter of the left cusp where it starts, then the chords of its 'd' corners from left to right. Then D[i][j] is the sum
of the signed words of the partial disks with ends i < j:

- Column 0 holds only the strips at the left cusps, which is the start matrix.
- At a crossing of strands k and k + 1 with chord c, a partial disk with ends (k, k + 1) cannot go on, as its two
  boundary strands meet there. Any other can pass with no corner, and strands k and k + 1 trade places. If its top end
  is k + 1 it can also turn at a 'u' corner and leave at height k + 1. This corner lies to the right of all earlier ones
  on the top boundary, so c comes first in the word, with sign s_u. If its bottom end is k it can also turn at a 'd'
  corner and leave at height k. This corner is the last one on the bottom boundary, so c comes last, with sign s_d. No
  partial disk has top end k + 1 and bottom end k, so the two cases do not meet, and none leaves with ends (k, k + 1).
  This is the recursion.

No step uses D[k][k+1] = 0, and nothing is dropped when it is not 0, unlike in the sweep of aug_sweep.py.

The differentials. The word of an LCH disk is read counterclockwise from its positive corner. If that is the 'r' corner
of a front crossing c of strands k and k + 1, the disk is a partial disk with ends (k, k + 1) that stops there. Its
boundary runs back along the top, past the left cusp, and out along the bottom, so its word is that of the partial
disk. Its sign is that of the partial disk times the sign of the 'r' corner, which is s_d. No other LCH disk has its
positive corner at c: a disk that starts at c (an 'l' corner) goes right and ends at another positive corner, or in the
last column between strands 2i and 2i + 1. Those two have just crossed at the chord of right cusp i, so only the loop
of that cusp ends there. At the chord of right cusp i the strands point opposite ways, so all signs are 1. Its disks
are the partial disks with ends (2i, 2i + 1) and the loop, whose word is empty. The crossings of the other right cusps
do not change D[2i][2i+1].

No two partial disks have the same word: the word gives the left cusp and the crossings where the disk turns, and these
give the path, as at most one kind of turn is possible at each crossing. So every coefficient is 1 or -1, there are no
like terms to collect, and an entry is a plain list of (sign, word).

The order of the terms is that of PlatDiagram.disks, which follows the paths of the disk graph
(DiskSegmentGraph.compute_paths): by left cusp from the top, and for the same left cusp, at the first crossing where two
disks differ, the one that passes comes before the one that turns. The loop of a right cusp comes last. This needs the
letters z_i, so replace them only at the end.

Sources. NRSSZ have the rule for one crossing over Z. The DGA of a piece of a front has a generator a_ij for each pair
of strands at its left end (Definition 6.6), and the DGA of a front is glued from those of its pieces (Theorem 6.13).
For a piece with one crossing c of strands k and k + 1, numbered from 1, dc = a_(k,k+1) (Section 7.2.2), and the pairs
b_ij at its right end map to (proof of Proposition 7.25)
    b_ik -> a_(i,k+1) + a_ik c,   b_(i,k+1) -> a_ik,   b_(k,k+1) -> 0,
    b_kj -> a_(k+1,j),            b_(k+1,j) -> a_kj - (-1)^|c| c a_(k+1,j)       for i < k and j > k + 1.
This is the recursion with (s_u, s_d) = (-1, 1) for even |c| and (1, 1) for odd |c|, and dc = +a_(k,k+1). Here |c| is
even exactly when the two strands point the same way. So the two rules agree after c is replaced by -c at every crossing
whose strands both point right, which turns (-1, 1) into (1, -1) and changes the sign of dc. Cutting a front into pieces
goes back to Sivek, "A bordered Chekanov-Eliashberg algebra", arXiv:1004.4929v2, Theorem 2.14, over Z/2.

This module knows only numbers. LCHMixin (lch.py) reads them from a PlatDiagram and turns the words into the DGA.
"""
from __future__ import annotations

from collections.abc import Sequence

from .disks import CORNER_SIGNS
from .utils import SweepLimitError

MAX_TERMS = 1_000_000       # the default limit on the number of terms held at once

# A word is a tuple of nonzero integers. The letter x >= 1 is the chord in column x: the front crossings from left to
# right are 1, 2, ..., and the right cusps from the top follow. The letter -(i + 1) is z_i, for left cusp i counted from
# 0 at the top. The empty word is the constant 1.
Word = tuple[int, ...]
Term = tuple[int, Word]             # (1 or -1, word)
Matrix = list[list[list[Term]]]     # D[i][j] is the list of the terms of an entry


def left_cusp_letter(cusp: int) -> int:
    """The letter z_i of left cusp i (counted from 0 at the top) in a word."""
    return -(cusp + 1)


def _check_front(n_strands: int, front_crossings: Sequence[int], directions: Sequence[str]) -> None:
    """Raise ValueError unless the arguments of differential_words describe a plat front with a direction for each
    strand. _corner_signs checks the directions at the cusps."""
    if n_strands < 2 or n_strands % 2:
        raise ValueError(f"A plat needs a positive even number of strands, not {n_strands}")
    for k in front_crossings:
        if not 0 <= k <= n_strands - 2:
            raise ValueError(f"Crossing {k} is out of range: {n_strands} strands have crossings 0 to {n_strands - 2}")
    if len(directions) != n_strands or any(d not in ('l', 'r') for d in directions):
        raise ValueError(f"directions needs 'l' or 'r' for each of the {n_strands} strands, not {directions}")


def _check_cusps(side: str, directions: Sequence[str]) -> None:
    """Raise ValueError unless the two strands of every cusp on one side point opposite ways."""
    for i in range(0, len(directions), 2):
        if directions[i] == directions[i + 1]:
            raise ValueError(f"Strands {i} and {i + 1} meet at a {side} cusp, so they must point opposite ways, "
                             f"not both {directions[i]!r}")


def _corner_signs(front_crossings: Sequence[int], directions: Sequence[str]) -> list[tuple[int, int]]:
    """(s_u, s_d) for each crossing. A strand keeps its direction through a crossing. ValueError unless the strands of
    every cusp point opposite ways."""
    _check_cusps('left', directions)
    now = list(directions)
    signs = []
    for k in front_crossings:
        signs.append(CORNER_SIGNS[now[k], now[k + 1]])
        now[k], now[k + 1] = now[k + 1], now[k]
    _check_cusps('right', now)
    return signs


def _start(n_strands: int) -> Matrix:
    """The matrix before the first crossing."""
    matrix: Matrix = [[[] for _ in range(n_strands)] for _ in range(n_strands)]
    for i in range(n_strands // 2):
        matrix[2 * i][2 * i + 1] = [(1, (left_cusp_letter(i),))]
    return matrix


def _n_new_terms(matrix: Matrix, k: int) -> int:
    """How many terms a crossing of strands k and k + 1 adds: one for each partial disk that can turn there."""
    return sum(map(len, matrix[k + 1][k + 2:])) + sum(len(matrix[i][k]) for i in range(k))


def _cross(matrix: Matrix, k: int, chord: int, s_u: int, s_d: int) -> list[Term]:
    """Change the matrix to the one after a crossing of strands k and k + 1, whose chord has this letter and whose 'u'
    and 'd' corners have these signs. Returns the entry (k, k + 1) from before, whose disks end at the crossing."""
    ended = matrix[k][k + 1]
    matrix[k][k + 1] = []
    for j in range(k + 2, len(matrix)):
        upper, lower = matrix[k][j], matrix[k + 1][j]
        matrix[k][j] = lower
        matrix[k + 1][j] = upper + [(s_u * sign, (chord, *word)) for sign, word in lower]
    for row in matrix[:k]:
        left, right = row[k], row[k + 1]
        row[k] = right + [(s_d * sign, (*word, chord)) for sign, word in left]
        row[k + 1] = left
    return ended


def _disk_order(term: Term) -> tuple[int, tuple[int, ...]]:
    """The sort key that puts the terms of an entry in the order of PlatDiagram.disks (see the module docstring): the
    left cusp, then -x over the columns x of the corners from left to right. A tuple comes before its extensions."""
    corners = []
    cusp = 0
    for letter in term[1]:
        if letter < 0:
            cusp = -letter
        else:
            corners.append(-letter)
    return cusp, tuple(sorted(corners, reverse=True))


def differential_words(n_strands: int, front_crossings: Sequence[int], directions: Sequence[str],
                       max_terms: int = MAX_TERMS) -> list[list[Term]]:
    """The differential of every chord of a plat front in R^3, as a list of terms (sign, word) for each: the front
    crossings from left to right, then the right cusps from the top. The encoding of the words is described at Word and
    the order of the terms in the module docstring.

    The right-handed trefoil:

    >>> for terms in differential_words(4, [1, 1, 1], 'rllr'):
    ...     print(terms)
    []
    []
    []
    [(1, (-1, 3)), (1, (-1, 1)), (1, (-1, 1, 2, 3)), (1, ())]
    [(-1, (3, -2)), (-1, (1, -2)), (-1, (3, 2, 1, -2)), (1, ())]

    :param n_strands: number of strands, even; left and right cusp i join strands 2i and 2i + 1
    :param front_crossings: k for a crossing of strands k and k + 1, from left to right
    :param directions: 'r' or 'l' for each strand just before the first crossing, from the top
    :param max_terms: the most terms held at once: those of the matrix and those already given to the front crossings.
        The constants 1 of the right cusps are not counted
    :raises SweepLimitError: before a crossing that would go over max_terms
    :raises ValueError: for arguments that describe no oriented plat front
    """
    _check_front(n_strands, front_crossings, directions)
    signs = _corner_signs(front_crossings, directions)
    n_terms = n_strands // 2
    if n_terms > max_terms:
        raise SweepLimitError(f"The sweep starts with {n_terms} terms, one for each left cusp, more than max_terms = "
                              f"{max_terms}. Give a larger max_terms", 'max_terms', numbers=(n_terms, max_terms))
    matrix = _start(n_strands)
    differentials = []
    for c, (k, (s_u, s_d)) in enumerate(zip(front_crossings, signs, strict=True)):
        # Every term stays, in the matrix or in the differential of the crossing, so the number only grows
        n_terms += _n_new_terms(matrix, k)
        if n_terms > max_terms:
            raise SweepLimitError(f"At front crossing {c} (counted from 0, strands {k} and {k + 1}) the differential "
                                  f"would reach {n_terms} terms, more than max_terms = {max_terms}. Give a larger "
                                  "max_terms if the computer has the memory, or a front with fewer strands or "
                                  "crossings", 'max_terms', c, (n_terms, max_terms))
        ended = _cross(matrix, k, c + 1, s_u, s_d)
        differentials.append([(s_d * sign, word) for sign, word in sorted(ended, key=_disk_order)])
    loop: Term = (1, ())
    differentials.extend(sorted(matrix[i][i + 1], key=_disk_order) + [loop] for i in range(0, n_strands, 2))
    return differentials
