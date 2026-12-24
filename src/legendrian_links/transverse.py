"""Transverse knots in the standard contact R^3, given by braids.

A braid on n strands is written as a word of nonzero integers, read from left to right: k is the generator sigma_k and
-k its inverse, for k = 1, ..., n - 1. Braids run from left to right with strand 1 on top, and in sigma_1 the top strand
passes over the second one (NT, Section 2.2). The writhe w is the sum of the signs of the letters.

The closure of a braid is a transverse link. Two braids give the same one if and only if conjugations, positive
stabilizations (B on n strands goes to B sigma_n on n + 1 strands) and their inverses lead from one to the other (the
transverse Markov theorem: NT, Proposition 4; Ng, Definition 1.1). Its self-linking number is sl = w - n (Ng, Definition
1.3). The transverse stabilization goes from B to B sigma_n^(-1) (NT, Proposition 3) and lowers sl by 2.

Everything here is about knots, so a braid whose closure has several components is refused by all that follows.

Sources:

- Ng: L. Ng, "Combinatorial knot contact homology and transverse knots", arXiv:1010.0451v2 (Adv. Math. 227 (2011),
  2189-2219).
- NT: L. Ng and D. Thurston, "Grid diagrams, braids, and contact geometry", arXiv:0812.3665v2.
"""
from __future__ import annotations

from dataclasses import dataclass


@dataclass(frozen=True)
class Braid:
    """A braid on n_strands strands, given by a word as in the module docstring. The word may be given as any sequence
    and is stored as a tuple. Two Braids are equal if the words are, which is less than being the same braid.

    Raises TypeError for a number of strands or a letter that is not an integer, and ValueError if there is no strand or
    if a letter is 0 or has no strand to act on.

    >>> trefoil = Braid(2, (1, 1, 1))
    >>> trefoil.writhe, trefoil.self_linking, trefoil.n_components
    (3, 1, 1)
    """
    n_strands: int
    word: tuple[int, ...] = ()

    def __post_init__(self) -> None:
        object.__setattr__(self, 'word', tuple(self.word))
        for name, number in (('The number of strands', self.n_strands), *(('A letter', k) for k in self.word)):
            if not isinstance(number, int) or isinstance(number, bool):
                raise TypeError(f"{name} of a braid must be an integer, not {number!r}")
        if self.n_strands < 1:
            raise ValueError(f"A braid has at least 1 strand, not {self.n_strands}")
        for k in self.word:
            if not 0 < abs(k) < self.n_strands:
                raise ValueError(f"The letters of a braid on {self.n_strands} strands are nonzero and at most "
                                 f"{self.n_strands - 1} in absolute value, so {k} is not one")

    @property
    def writhe(self) -> int:
        """The sum of the signs of the letters."""
        return sum(1 if k > 0 else -1 for k in self.word)

    @property
    def self_linking(self) -> int:
        """The self-linking number of the closure, w - n (Ng, Definition 1.3)."""
        return self.writhe - self.n_strands

    @property
    def n_components(self) -> int:
        """The number of components of the closure: the cycles of the permutation of the strands."""
        ends = list(range(self.n_strands))
        for k in map(abs, self.word):
            ends[k - 1], ends[k] = ends[k], ends[k - 1]
        seen: set[int] = set()
        cycles = 0
        for start in range(self.n_strands):
            cycles += start not in seen
            strand = start
            while strand not in seen:
                seen.add(strand)
                strand = ends[strand]
        return cycles

    def mirror(self) -> Braid:
        """The word in reverse order. Its closure is the transverse mirror (Ng, Definition 4.5)."""
        return Braid(self.n_strands, self.word[::-1])

    def shortened(self) -> Braid:
        """A braid of the same transverse knot whose word is at most as long, found by these steps while one applies:

        - remove k and -k, if every letter between them, on one of the two ways around the cyclic word, commutes with
          them (letters commute if they differ by at least 2 in absolute value);
        - undo a positive stabilization, if n - 1 occurs exactly once and -(n - 1) does not;
        - the same with 1 in place of n - 1. Conjugation with the half twist sends sigma_i to sigma_(n - i), which
          exchanges the two ends. The other letters go down by 1 in absolute value.

        Negative stabilizations are never undone, since that changes the transverse knot. A shorter braid of the same
        transverse knot can exist. Raises ValueError if the closure is not a knot.

        >>> Braid(4, (3, 1, 2, -1, 1, 1, 1, -3, 3)).shortened()
        Braid(n_strands=2, word=(1, 1, 1))
        """
        _check_knot(self)
        n, word = self.n_strands, self.word
        while True:
            pair = _cancelling_pair(word)
            if pair is not None:
                word = tuple(k for place, k in enumerate(word) if place not in pair)
            elif _only_once(word, n - 1):
                word = _without(word, n - 1)
                n -= 1
            elif _only_once(word, 1):
                word = tuple(k - 1 if k > 0 else k + 1 for k in _without(word, 1))
                n -= 1
            else:
                return Braid(n, word)


def _check_knot(braid: Braid) -> None:
    """Raise TypeError or ValueError for anything but a Braid whose closure is a knot."""
    if not isinstance(braid, Braid):
        raise TypeError(f"Expected a Braid, not {type(braid).__name__}: make one with Braid(n_strands, word)")
    if braid.n_components != 1:
        raise ValueError(f"The closure of the braid has {braid.n_components} components, and only knots are supported")


# ---- shorter words ----

def _cancelling_pair(word: tuple[int, ...]) -> tuple[int, int] | None:
    """The places of two inverse letters of a cyclic word such that all letters from the first on to the second, going
    around, commute with them. None if there are none."""
    for first, k in enumerate(word):
        for distance in range(1, len(word)):
            second = (first + distance) % len(word)
            if word[second] == -k:
                return first, second
            if abs(abs(word[second]) - abs(k)) < 2:
                break
    return None


def _only_once(word: tuple[int, ...], k: int) -> bool:
    """Whether the generator k > 0 occurs exactly once in a word and its inverse does not."""
    return word.count(k) == 1 and -k not in word


def _without(word: tuple[int, ...], k: int) -> tuple[int, ...]:
    """The word rotated so that its only letter k is the last one, without this letter."""
    place = word.index(k)
    return word[place + 1:] + word[:place]
