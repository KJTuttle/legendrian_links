"""Generators of the LCH and RSFT DGAs: Reeb chords, words of chords, and the internal generators of 1-handles."""
from __future__ import annotations

from typing import TYPE_CHECKING

import sympy

from .front import HALF, Chord

if TYPE_CHECKING:
    from legendrian_links.front import CappingPath


def graded_by_valid_or_except(graded_by: int) -> None:
    """Raise a ValueError unless graded_by is 0 (Z grading) or 2 (Z/2 grading)."""
    if graded_by not in [0, 2]:
        raise ValueError(f"Generator must be graded by Z or Z2. Graded by Z/{graded_by!s}Z")


class LCHGenerator:
    """A Reeb chord as a generator of the LCH DGA, with its grading (from Maslov potentials) and a non-commutative
    sympy symbol named after the chord's column."""

    def __init__(self, chord: Chord, grading_mod: int, capping_path: CappingPath | None = None) -> None:
        self.chord = chord
        self.capping_path = capping_path
        graded_by_valid_or_except(grading_mod)
        self.grading_mod = grading_mod
        self._set_grading()
        self._set_x()
        self._set_symbol()

    def __repr__(self) -> str:
        return "{" + str(self.chord.x) + "}"

    def _set_grading(self) -> None:
        """The grading is the Maslov potential of the top strand minus that of the bottom strand, reduced mod 2 when
        grading_mod is nonzero."""
        top = self.chord.top_line_segment
        bottom = self.chord.bottom_line_segment
        if top.maslov_potential is None or bottom.maslov_potential is None:
            raise ValueError("LCH generators need Maslov potentials on both strands of the chord")
        self.grading = top.maslov_potential - bottom.maslov_potential
        if self.grading_mod != 0:
            self.grading %= 2

    def _set_x(self) -> None:
        self.x = self.chord.x

    def _set_symbol(self) -> None:
        self.symbol = sympy.Symbol(str(self), commutative=False)


class HandleGenerator:
    """Internal generator c^p_{ij;l} of 1-handle l (Ekholm-Ng, arXiv:1307.8436, sections 2.3 and 2.4).

    Generators are c^0_{ij} for i < j and c^p_{ij} for all i, j and p >= 1. There are infinitely many, so the
    diagram keeps p <= P for a cutoff P (see PlatDiagram._set_handle_generators); since d(c^p) only involves
    c^q with q <= p, this is a sub-DGA.

    Strands through a handle are labeled by their y value at the left end (x=0), so i < j means strand i is
    above strand j at x=0. Strands with the same label at x=0 and x=max are joined through the handle.
    Grading is |c^p_{ij}| = 2p - 1 + m(i) - m(j), with m the Maslov potential (the same at both ends of the handle).
    Symbols are non-commutative. Only the c^0 appear in disks, at the point where a disk meets the handle.
    The differential is set in PlatDiagram._handle_differential.
    """

    def __init__(self, p: int, i: int, j: int, handle_index: int, maslov_i: int, maslov_j: int) -> None:
        if p < 0 or (p == 0 and not i < j):
            raise ValueError(f"Handle generator c^{p}_{{{i}{j}}} does not exist: need p >= 0, and i < j when p = 0")
        self.p = p
        self.i = i
        self.j = j
        self.handle_index = handle_index
        # Z grading; PlatDiagram._set_lch_dga reduces it if the DGA is graded mod 2
        self.grading = 2 * p - 1 + maslov_i - maslov_j
        self.symbol = sympy.Symbol(str(self), commutative=False)

    def __repr__(self) -> str:
        return f"C{self.p}_{self.i}_{self.j}_{self.handle_index}"


class RSFTGenerator:
    """A word of chords. Its grading is either given (as computed from Maslov potentials by RSFTMixin, reduced mod
    grading_mod, which can be any even number or 0) or computed from capping paths (Z, grading_mod 0)."""

    def __init__(
        self,
        word: list[Chord],
        grading_mod: int,
        capping_paths: list[CappingPath] | None = None,
        grading: int | None = None,
    ) -> None:
        for chord in word:
            if not isinstance(chord, Chord):
                raise ValueError("Trying to create WordOfChord object not from a list of chords")
        self.word = word
        self.filtration_level = len(word)
        self.grading_mod = grading_mod
        self.capping_paths = capping_paths
        if grading is not None:
            if grading_mod < 0 or grading_mod % 2:
                raise ValueError(f"RSFT generator graded by Z/{grading_mod}Z: need 0 or an even modulus")
            self.grading = grading % grading_mod if grading_mod else grading
        else:
            self._validate_capping_paths()
            self._set_grading()
        self._set_knot_labels()
        self._set_x()
        self._set_symbol()

    def __repr__(self) -> str:
        return "{" + ",".join([str(chord.x) for chord in self.word]) + "}"

    def _validate_capping_paths(self) -> None:
        """Without a given grading, the grading comes from capping paths, one per letter, and is in Z."""
        if self.grading_mod != 0:
            raise ValueError(f"An RSFT generator graded by Z/{self.grading_mod}Z needs its grading given; capping "
                             "paths give a Z grading (grading_mod=0)")
        if self.capping_paths is None:
            raise ValueError("Z graded RSFT generators need capping paths.")
        if len(self.capping_paths) != len(self.word):
            raise ValueError(f"len(capping_paths) = {len(self.capping_paths)} != len(word) = {len(self.word)}")

    def _set_grading(self) -> None:
        """The grading from capping paths: -1 + len(word) / 2 + the sum of their rotation numbers."""
        assert self.capping_paths is not None  # checked by _validate_capping_paths
        self.grading = -1 + HALF*len(self.word) + sum([path.rotation_number for path in self.capping_paths])

    def _set_knot_labels(self) -> None:
        knot_labels = []
        for chord in self.word:
            kl = chord.top_line_segment.knot_label
            if kl is None:
                raise RuntimeError(f"Trying to set knot labels for {self!s} with unlabeled chord {chord}")
            knot_labels.append(kl)
        self.knot_labels = knot_labels

    def _set_x(self) -> None:
        self.x = [chord.x for chord in self.word]

    def _set_symbol(self) -> None:
        self.symbol = sympy.Symbol(str(self), commutative=False)
