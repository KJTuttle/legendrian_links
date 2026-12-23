"""Builds the LCH DGA of a plat diagram, including the internal generators of 1-handles and the t_j base point
variables. PlatDiagram inherits these methods; set_lch is the entry point."""
from __future__ import annotations

import itertools
import logging
import math
from collections.abc import Iterable, Sequence
from typing import TYPE_CHECKING, Any

import sympy
from sympy import Expr

from . import algebra, differential_sweep, utils
from .algebra import aug_category
from .algebra.aug_category import BasePointedDGA
from .algebra.linear import prod
from .generators import HandleGenerator, LCHGenerator

if TYPE_CHECKING:
    from sympy.core.symbol import Symbol

    from legendrian_links.algebra.aug_table import AugSource
    from legendrian_links.disks import Disk, DiskSegment
    from legendrian_links.front import Chord, LineSegment

LOG = utils.get_logger(__name__)
# Where the augmentations of an LCH DGA come from: the solver of the DGA, or the sweep of the front (aug_sweep.py)
AUG_METHODS = ('solver', 'sweep')


def check_aug_method(aug_method: str) -> None:
    """Raise ValueError unless aug_method is one of AUG_METHODS."""
    if aug_method not in AUG_METHODS:
        raise ValueError(f"aug_method must be one of {AUG_METHODS}, not {aug_method!r}")


def t_unit_choices(n_components: int, coeff_mod: int) -> list[tuple[int, ...]]:
    """Every choice of a unit of Z/coeff_mod for each of n_components t_j, written as -coeff_mod/2 < value <=
    coeff_mod/2 so that -1 reads as -1 (over Z/2 the only unit is 1 = -1, written -1). Over Z (coeff_mod=0) the
    units are 1 and -1."""
    if coeff_mod == 0:
        units = [-1, 1]
    elif coeff_mod == 2:
        units = [-1]
    else:
        units = sorted(u if u <= coeff_mod // 2 else u - coeff_mod for u in range(1, coeff_mod)
                       if math.gcd(u, coeff_mod) == 1)
    return list(itertools.product(units, repeat=n_components))

class LCHMixin:
    """LCH methods of PlatDiagram. They use the diagram's chords, line segments, knots and disks."""

    if TYPE_CHECKING:
        # Set or defined by PlatDiagram.
        chords: list[Chord]
        knots: list[dict[str, Any]]
        line_segments: list[LineSegment]
        num_strands_per_handle: list[int]
        n_strands: int
        front_crossings: list[int]
        disks: list[Disk]   # missing until set_disks has run
        n_components: int
        handle_max_degree: int
        aug_fill_na: int | None
        lin_only: bool
        lch_dga: algebra.DGA | None
        lch_dgas_by_t: dict[tuple[int, ...], algebra.DGA] | None

        def has_one_handles(self) -> bool: ...
        def get_line_segment_by_left_xy(self, x: int, y: float) -> LineSegment: ...
        def get_line_segment_by_right_xy(self, x: int, y: float) -> LineSegment: ...
        def _get_handle_boundary_ys(self, handle_idx: int) -> tuple[list[float], list[float]]: ...

        def _one_handle_partner_y(self, handle_idx: int, y: float, from_side: str) -> float: ...
        def _sweep_source(self, p: int, grading_mod: int, t_values: Sequence[int],
                          maslov_shifts: Sequence[int] | None) -> AugSource: ...

    def get_lch_generator_from_chord(self, chord: Chord) -> LCHGenerator:
        """The LCH generator of a chord; RuntimeError if there is none."""
        if chord not in self._lch_generator_by_chord:
            raise RuntimeError(f"Found no LCH generator for chord {chord}")
        return self._lch_generator_by_chord[chord]

    def _disks_are_found(self) -> bool:
        """Has set_disks run? With lazy_disks=True it has not, unless it was called later."""
        return hasattr(self, 'disks')

    def _uses_differential_sweep(self) -> bool:
        """Whether the LCH differential comes from the sweep of the front (differential_sweep.py) and not from the
        disks: when the diagram has no 1-handles and its disks have not been found. Both ways give the same DGA."""
        return not self.has_one_handles() and not self._disks_are_found()

    def _check_differential_source(self) -> None:
        """Raise ValueError for a diagram with 1-handles whose disks have not been found."""
        if self.has_one_handles() and not self._disks_are_found():
            raise ValueError("With 1-handles the LCH differential needs the disks: build the PlatDiagram with "
                             "lazy_disks=False, or call set_disks() first")

    def _differential_words(self, max_terms: int) -> list[list[differential_sweep.Term]]:
        """The differential of each LCH generator, in the order of self.lch_generators, as signed words from the sweep
        of the front. The words are described in differential_sweep.py: the letter x >= 1 is the chord in column x,
        which is lch_generators[x - 1], and the letters of the left cusps stand for their base points
        (left_cusp_base_points). For diagrams without 1-handles."""
        strands = [self.get_line_segment_by_left_xy(x=1, y=y) for y in range(self.n_strands)]
        words = differential_sweep.differential_words(
            self.n_strands, self.front_crossings, [str(ls.orientation) for ls in strands], max_terms)
        LOG.info(f"The sweep of the front found {sum(map(len, words))} terms of the LCH differential")
        return words

    def _set_lch_grading_mod(self) -> None:
        """The LCH DGA is always Z graded, on purpose: the t_j carry the rotation numbers (|t_j| = -2 rot), so the
        grading is well defined over Z even when rot != 0. The grading_mod == 2 branch in _set_lch_dga is kept for a
        future mod 2 option (see the 1-handle item in the README to-do list)."""
        self.lch_grading_mod = 0

    @utils.log_start_stop
    def _set_lch_generators(self) -> None:
        """One LCH generator per chord (handle generators are made separately)."""
        lch_generators = [
            LCHGenerator(chord=chord, grading_mod=self.lch_grading_mod, capping_path=None)
            for chord in self.chords
        ]
        self.lch_generators = lch_generators
        self._lch_generator_by_chord = {g.chord: g for g in lch_generators}

    def _set_handle_potentials(self) -> None:
        """self.handle_potentials[l] maps each strand label of handle l (its y value at x=0, in increasing order)
        to its Maslov potential."""
        handle_potentials: list[dict[int, int]] = []
        for h in range(len(self.num_strands_per_handle)):
            potentials: dict[int, int] = {}
            for y in self._get_handle_boundary_ys(h)[0]:
                potential = self.get_line_segment_by_left_xy(x=0, y=y).maslov_potential
                assert potential is not None  # the Maslov potentials are set before the handle generators
                potentials[int(y)] = potential  # strand heights at a 1-handle are whole numbers
            handle_potentials.append(potentials)
        self.handle_potentials = handle_potentials

    def _handle_max_level(self, handle_index: int) -> int:
        """Smallest cutoff P >= 1 such that every c^p_{ij} with degree <= self.handle_max_degree has p <= P.
        |c^p_{ij}| = 2p - 1 + m(i) - m(j) <= D  <=>  p <= (D + 1 - m(i) + m(j)) / 2."""
        potentials = self.handle_potentials[handle_index]
        levels = [(self.handle_max_degree + 1 - potentials[i] + potentials[j]) // 2
                  for i in potentials for j in potentials]
        return max([1] + levels)

    @utils.log_start_stop
    def _set_handle_generators(self) -> None:
        """self.handle_generators maps (p, i, j, l) to the generator c^p_{ij;l}: c^0_{ij} for i < j, and c^p_{ij}
        for all i, j and 1 <= p <= P, with P = _handle_max_level(l). We always keep p = 1, which carries the 1
        in d(c^1_{ii})."""
        self._set_handle_potentials()
        self.handle_generators = {}
        for h, potentials in enumerate(self.handle_potentials):
            for p in range(self._handle_max_level(h) + 1):
                for i in potentials:
                    for j in potentials:
                        if p == 0 and not i < j:
                            continue
                        self.handle_generators[(p, i, j, h)] = HandleGenerator(
                            p=p, i=i, j=j, handle_index=h, maslov_i=potentials[i], maslov_j=potentials[j])

    def _handle_differential(self, generator: HandleGenerator) -> Expr | int:
        """Ekholm-Ng (arXiv:1307.8436, section 2.3), with sigma_i = (-1)^{m(i)} and c^0_{ij} = 0 for i >= j:
            d(c^0_{ij}) = sum_m sigma_i sigma_m c^0_{im} c^0_{mj}
            d(c^1_{ij}) = delta_{ij} + sum_m sigma_i sigma_m (c^0_{im} c^1_{mj} + c^1_{im} c^0_{mj})
            d(c^p_{ij}) = sum_{l=0}^{p} sum_m sigma_i sigma_m c^l_{im} c^{p-l}_{mj}    (p >= 2)
        The p = 0 and p = 1 cases are the general sum restricted to the terms that exist, plus delta_{ij}."""
        p, i, j, h = generator.p, generator.i, generator.j, generator.handle_index
        potentials = self.handle_potentials[h]
        output = 1 if (p == 1 and i == j) else 0
        for m in potentials:
            sign = (-1) ** ((potentials[i] + potentials[m]) % 2)
            for l in range(p + 1):
                # c^0_{ab} = 0 for a >= b
                if (l == 0 and not i < m) or (l == p and not m < j):
                    continue
                left = self.get_handle_generator(l, i, m, h)
                right = self.get_handle_generator(p - l, m, j, h)
                output += sign * left.symbol * right.symbol
        return output

    def get_handle_generator(self, p: int, i: int, j: int, handle_index: int) -> HandleGenerator:
        """The 1-handle generator c^p_{ij} of handle handle_index; RuntimeError if there is none."""
        generator = self.handle_generators.get((p, i, j, handle_index))
        if generator is None:
            raise RuntimeError(f"No generator c^{p}_{{{i}{j}}} for handle {handle_index}")
        return generator

    def _c0_label_of_disk_end(self, disk_segment: DiskSegment) -> tuple[int, int, int]:
        """Return (i, j, l) naming the C0 generator where a disk ends in handle l.

        Strand labels are y values at x=0. A right end has y values at x=max, which are sent to the label
        of the strand they connect to through the handle (the pairing is reversed, see _one_handle_partner_y)."""
        if not disk_segment.ends_on_one_handle:
            raise RuntimeError(f"Disk segment {disk_segment} does not end in a 1-handle")
        h = disk_segment.one_handle_index
        ys = disk_segment.one_handle_indices
        assert h is not None and ys is not None
        ends: tuple[float, ...] = ys
        if disk_segment.x != 0:
            ends = tuple(self._one_handle_partner_y(h, y, from_side="right") for y in ys)
        i, j = sorted(ends)
        return int(i), int(j), h  # strand heights at a 1-handle are whole numbers

    def _c0_corner_orientation(self, disk_segment: DiskSegment) -> int:
        """Orientation sign of the C0 corner where a disk ends in a 1-handle (Ekholm-Ng, arXiv:1307.8436, 2.4.C):
        +1 at the left end (x=0), and (-1)^{m(i) - m(j)} = (-1)^{|c^0_{ij}| + 1} at the right end."""
        if disk_segment.x == 0:
            return 1
        i, j, h = self._c0_label_of_disk_end(disk_segment)
        potentials = self.handle_potentials[h]
        return (-1) ** ((potentials[i] - potentials[j]) % 2)

    def get_lch_disk_orientation(self, disk: Disk) -> int:
        """Sign of an LCH disk: the product of the orientation signs of its crossing corners and its C0 corners."""
        orientation = disk.lch_orientation
        if orientation is None:
            raise RuntimeError(f"The LCH orientation of disk {disk} is not set (set_lch_orientation)")
        for ds in disk.disk_segments:
            if ds.ends_on_one_handle:
                orientation *= self._c0_corner_orientation(ds)
        return orientation

    def _set_t_variables(self) -> None:
        """One commuting variable t_j for each link component j, as in Etnyre-Ng (arXiv:1811.10966, section 3.1) and
        Ekholm-Ng (arXiv:1307.8436, section 2.4.A). Component j has its base point at the right end (x = 1) of its
        t-labeled segment, where its Maslov potential jumps (see assign_local_maslov_potentials). Gradings are
        |t_j| = -2 rot = maslov_mismatch, which makes the differential homogeneous over Z when rot != 0."""
        if any(ls.t_label and ls.x_left != 0 for ls in self.line_segments):
            raise RuntimeError("A t-labeled segment is not in column 0, where get_lch_disk_t_monomial looks for it")
        self.t_symbols = [sympy.Symbol(f"t_{j}") for j in range(self.n_components)]
        self.t_gradings = {t: knot['maslov_mismatch'] for t, knot in zip(self.t_symbols, self.knots, strict=True)}

    def get_lch_disk_t_monomial(self, disk: Disk) -> Expr | int:
        """Product of t_j^{n_j} over components j, where n_j counts the times the counterclockwise boundary of the disk
        passes the base point of component j: +1 along the orientation of the component and -1 against it (Etnyre-Ng,
        arXiv:1811.10966, section 3.1 and Examples 3.5, 3.6). A base point lies at x = 1 on a segment in column 0, so
        the boundary passes it exactly when the disk's first segment is in column 0 and has that segment on top
        (traversed right to left) or on the bottom (left to right)."""
        return self._t_monomial(enumerate(self.get_disk_base_point_exponents(disk)))

    def _t_monomial(self, exponents: Iterable[tuple[int, int]]) -> Expr | int:
        """The product of t_j^{n_j} over the pairs (j, n_j)."""
        output = 1
        for component, exponent in exponents:
            if exponent != 0:
                output *= self.t_symbols[component] ** exponent
        return output

    def get_disk_base_point_exponents(self, disk: Disk) -> list[int]:
        """For each component j, the signed number of times the counterclockwise boundary of the disk passes the base
        point of component j (see get_lch_disk_t_monomial). Works for disks with any number of positive corners, and
        is also used for the T variables of RSFT."""
        output = [0] * self.n_components
        first = disk.disk_segments[0]
        if first.x == 0:
            for ls, direction in ((first.top_left_ls, 'l'), (first.bottom_left_ls, 'r')):
                if ls is not None and ls.t_label:
                    assert ls.knot_label is not None
                    output[ls.knot_label] += 1 if ls.orientation == direction else -1
        return output

    @staticmethod
    def _positive_corner_index(boundary: list[tuple[str, Any]]) -> int:
        """The position of the positive corner of an LCH disk in its counterclockwise boundary."""
        return next(k for k, (kind, item) in enumerate(boundary) if kind == 'corner' and item.pos_neg == '+')

    def get_lch_word(self, disk: Disk) -> tuple[Chord, list[Symbol]] | tuple[Chord, list[Any]]:
        """Return (positive chord, list of negative generator symbols in counterclockwise order) for an LCH disk.
        C0 symbols appear in the word where the disk meets a 1-handle."""
        boundary = disk.get_ccw_boundary()
        pos_index = self._positive_corner_index(boundary)
        pos_chord = boundary[pos_index][1].chord
        neg_symbols = []
        for kind, item in boundary[pos_index + 1:] + boundary[:pos_index]:
            if kind == 'corner':
                neg_symbols.append(self.get_lch_generator_from_chord(item.chord).symbol)
            else:
                neg_symbols.append(self.get_handle_generator(0, *self._c0_label_of_disk_end(item)).symbol)
        return pos_chord, neg_symbols

    def _shifted_lch_gradings(self, coeff_mod: int, grading_mod: int, maslov_shifts: Sequence[int] | None) -> list[int]:
        """The gradings of the LCH generators of a link in R^3, in order, after adding maslov_shifts[j] to the Maslov
        potential of each component j (all 0 when it is None), as in rulings.crossing_degrees: |a| gains
        s_{r(a)} - s_{c(a)}, for the components r(a) and c(a) of the upper and lower ends of a. Reduced mod
        grading_mod.

        Raises ValueError with 1-handles, when a base point has nonzero degree |t_j| = -2 rot_j mod grading_mod, for
        a wrong number of shifts, and over Z/coeff_mod with coeff_mod != 2 when two shifts differ by an odd number: the
        disk signs are read from the orientations and the Leibniz signs from the gradings, so d^2 = 0 needs the
        parities of _normalize_maslov_parity."""
        if self.has_one_handles():
            raise ValueError("The augmentation category is built here for links in R^3, without 1-handles")
        for j, knot in enumerate(self.knots):
            t_degree = -2 * knot['rot']
            if (t_degree % grading_mod if grading_mod else t_degree) != 0:
                raise ValueError(f"The base point of component {j} has degree -2 rot = {t_degree}, which must be 0 mod "
                                 f"grading_mod {grading_mod} here")
        shifts = [0] * self.n_components if maslov_shifts is None else list(maslov_shifts)
        if len(shifts) != self.n_components:
            raise ValueError(f"maslov_shifts needs one entry per component ({self.n_components}), not {shifts}")
        if coeff_mod != 2 and any((s - shifts[0]) % 2 for s in shifts):
            raise ValueError(f"The differences of maslov_shifts {shifts} must be even over Z/{coeff_mod}: an odd one "
                             "makes the signs of the gradings disagree with those of the disks")
        if self.lch_dga is None:
            raise ValueError("Build the LCH DGA (set_lch) first: its generators number the generators here")
        gradings = []
        for g in self.lch_generators:
            upper, lower = self._chord_components(g.chord)
            grading = int(g.grading) + shifts[upper] - shifts[lower]
            gradings.append(grading % grading_mod if grading_mod else grading)
        return gradings

    @staticmethod
    def _chord_components(chord: Chord) -> tuple[int, int]:
        """(r, c) for a chord: the components of its upper and lower ends."""
        upper, lower = chord.top_line_segment.knot_label, chord.bottom_line_segment.knot_label
        assert upper is not None and lower is not None   # labeled when the diagram is built
        return upper, lower

    def lch_dga_with_shifts(
        self, maslov_shifts: Sequence[int] | None = None, t_values: Sequence[int] | None = None, grading_mod: int = 0,
        aug_method: str = 'solver', lazy_augs: bool = False
    ) -> algebra.DGA:
        """self.lch_dga of a link in R^3, with its augmentations, for other Maslov potentials (maslov_shifts, one entry
        per component), another choice of units t_j (t_values, one per component; None for every t_j = -1) and gradings
        mod grading_mod. Its augmentations are those of lch_base_pointed_dga with the same coeff_mod, grading_mod and
        maslov_shifts that take these values on the t_j (aug_category.augmentation_from_dga). self.lch_dga itself does
        not change. The shifts and gradings allowed are in _shifted_lch_gradings.

        :param aug_method: 'solver' or 'sweep', as for set_lch, whatever self.lch_dga was built with. Any grading_mod
            that is allowed here works for both
        :param lazy_augs: leave the augmentations to a later set_augmentations. With decompress=False there, a list
            that is too long to expand stays compressed (a table for 'sweep')
        """
        check_aug_method(aug_method)
        if self.lch_dga is None:
            raise ValueError("Build the LCH DGA (set_lch) first")
        dga = self.lch_dga
        gradings = self._shifted_lch_gradings(dga.coeff_mod, grading_mod, maslov_shifts)
        units = (-1,) * self.n_components if t_values is None else tuple(t_values)
        if len(units) != self.n_components:
            raise ValueError(f"t_values needs one value per component ({self.n_components}), not {units}")
        if any(math.gcd(u, dga.coeff_mod) != 1 for u in units):
            raise ValueError(f"t_values must be units of Z/{dga.coeff_mod}, not {units}")
        source = (self._sweep_source(dga.coeff_mod, grading_mod, units, maslov_shifts) if aug_method == 'sweep'
                  else None)
        return algebra.DGA(
            gradings={g.symbol: grading for g, grading in zip(self.lch_generators, gradings, strict=True)},
            differentials=dga.differentials, coeff_mod=dga.coeff_mod, grading_mod=grading_mod,
            lazy_augs=lazy_augs, lazy_bilin=True, aug_fill_na=self.aug_fill_na, aug_source=source,
            coefficient_subs=dict(zip(self.t_symbols, units, strict=True)), coefficient_gradings=self.t_gradings)

    def _base_point_letters(self, disk: Disk) -> list[int]:
        """The letters t_j^{+-1} (aug_category.t_letter, t_inverse_letter) of the base points that a disk passes, in the
        order of its counterclockwise boundary: that of the top strand of its first segment, then that of the bottom
        strand (see get_disk_base_point_exponents)."""
        first = disk.disk_segments[0]
        if first.x != 0:
            return []
        letters = []
        for ls, direction in ((first.top_left_ls, 'l'), (first.bottom_left_ls, 'r')):
            if ls is not None and ls.t_label:
                assert ls.knot_label is not None
                to_letter = aug_category.t_letter if ls.orientation == direction else aug_category.t_inverse_letter
                letters.append(to_letter(ls.knot_label))
        return letters

    def left_cusp_base_points(self, cusp: int) -> list[tuple[int, int]]:
        """The base points on the two strands of a left cusp in column 0 (cusps numbered from 0 at the top) as pairs
        (component j, exponent of t_j), the one on the upper strand first: what a disk that starts at the cusp passes
        there, in the order of its counterclockwise boundary. The exponent is 1 on an upper strand that points left and
        on a lower strand that points right, and otherwise -1, as in _base_point_letters. For diagrams without
        1-handles."""
        output = []
        for y, direction in ((2 * cusp, 'l'), (2 * cusp + 1, 'r')):
            ls = self.get_line_segment_by_right_xy(x=1, y=y)
            if ls.t_label:
                assert ls.knot_label is not None    # labeled when the diagram is built
                output.append((ls.knot_label, 1 if ls.orientation == direction else -1))
        return output

    def lch_base_pointed_dga(
        self, coeff_mod: int, grading_mod: int = 0, maslov_shifts: Sequence[int] | None = None,
        max_terms: int = differential_sweep.MAX_TERMS
    ) -> BasePointedDGA:
        """The LCH DGA of a link in R^3 with its base point letters t_j^{+-1} kept in place in each word, over
        Z/coeff_mod and with gradings mod grading_mod (which must make every |t_j| = -2 rot_j zero): the semi-free DGA
        (NRSSZ arXiv:1502.04939v3, Definition 3.1) with the link grading of its components (Definition 3.5), from which
        aug_category builds the augmentation category (their Propositions 4.14 and, for a knot, 4.26). lch_dga treats
        the t_j as commuting coefficients and so forgets where a disk passes a base point, which the n-copies depend
        on. Generators are numbered in the order of lch_dga.gradings, so DGA.augmentation_values lists an
        augmentation's values.

        maslov_shifts[j] is added to the Maslov potential of component j, which changes the degrees of the chords
        between components; lch_dga_with_shifts gives the augmentations for the same shifts. The shifts and gradings
        allowed are in _shifted_lch_gradings.

        The base points sit at x = 1 on segments in column 0 (_set_t_variables), so a disk passes them at its left
        end. The terms come from the disks, or from the sweep of the front when the disks have not been found
        (_uses_differential_sweep). They are the same terms in the same order.

        :param max_terms: the limit of that sweep, as for set_lch
        """
        gradings = tuple(self._shifted_lch_gradings(coeff_mod, grading_mod, maslov_shifts))
        differentials = (self._base_pointed_terms_from_sweep(coeff_mod, max_terms) if self._uses_differential_sweep()
                         else self._base_pointed_terms_from_disks(coeff_mod))
        components = [self._chord_components(g.chord) for g in self.lch_generators]
        return BasePointedDGA(gradings=gradings, differentials=tuple(tuple(terms) for terms in differentials),
                              coeff_mod=coeff_mod, grading_mod=grading_mod,
                              upper_components=tuple(upper for upper, _ in components),
                              lower_components=tuple(lower for _, lower in components),
                              n_components=self.n_components)

    def _base_pointed_terms_from_sweep(self, coeff_mod: int, max_terms: int) -> list[list[tuple[int, tuple[int, ...]]]]:
        """The terms (coefficient, word) of lch_base_pointed_dga for each generator, from the sweep of the front: each
        chord becomes the number of its generator, and each left cusp the letters of its base points."""
        letters = {x: [x - 1] for x in range(1, len(self.lch_generators) + 1)}
        for cusp in range(self.n_strands // 2):
            letters[differential_sweep.left_cusp_letter(cusp)] = [
                aug_category.t_letter(component) if exponent == 1 else aug_category.t_inverse_letter(component)
                for component, exponent in self.left_cusp_base_points(cusp)]
        return [[(sign % coeff_mod, tuple(new for letter in word for new in letters[letter])) for sign, word in terms]
                for terms in self._differential_words(max_terms)]

    def _base_pointed_terms_from_disks(self, coeff_mod: int) -> list[list[tuple[int, tuple[int, ...]]]]:
        """The terms (coefficient, word) of lch_base_pointed_dga for each generator, from the disks.

        Disk.disk_corners starts right after the left end (bottom corners left to right, then top corners right to
        left), so in the word read from the positive corner the base points come after the corners that follow the
        positive corner in that list: len(boundary) - pos_index - 1 letters."""
        position = {g.symbol: i for i, g in enumerate(self.lch_generators)}
        differentials: list[list[tuple[int, tuple[int, ...]]]] = [[] for _ in self.lch_generators]
        for disk in self.disks:
            if not disk.is_lch():
                continue
            pos_chord, neg_symbols = self.get_lch_word(disk)
            word = [position[s] for s in neg_symbols]
            seam = len(disk.get_ccw_boundary()) - self._positive_corner_index(disk.get_ccw_boundary()) - 1
            g = position[self.get_lch_generator_from_chord(pos_chord).symbol]
            coefficient = self.get_lch_disk_orientation(disk) % coeff_mod
            differentials[g].append((coefficient, tuple(word[:seam] + self._base_point_letters(disk) + word[seam:])))
        return differentials

    def _t_choices(self, t_values: tuple[int, ...] | str | None, coeff_mod: int) -> list[tuple[int, ...]]:
        """The choices of units t_j that _set_lch_dga builds a DGA for: all of them for 'all', and otherwise one."""
        if t_values == 'all':
            return t_unit_choices(self.n_components, coeff_mod)
        if isinstance(t_values, str):
            raise ValueError(f"t_values must be None, a tuple of units or 'all', not {t_values!r}")
        units = (-1,) * self.n_components if t_values is None else tuple(t_values)
        if len(units) != self.n_components:
            raise ValueError(f"t_values needs one value per component ({self.n_components}), not {units}")
        if any(math.gcd(t, coeff_mod) != 1 for t in units):
            ring = f"Z/{coeff_mod}" if coeff_mod else "Z"
            raise ValueError(f"t_values must be units of {ring}, not {units}")
        return [units]

    def _lch_terms_from_sweep(self, max_terms: int) -> dict[LCHGenerator, list[Expr]]:
        """The terms of the differential of each LCH generator, from the sweep of the front: the sign times the t
        monomial of the left cusp times the word of chords."""
        symbols = [g.symbol for g in self.lch_generators]
        monomials = {differential_sweep.left_cusp_letter(cusp): self._t_monomial(self.left_cusp_base_points(cusp))
                     for cusp in range(self.n_strands // 2)}
        return {g: [sympy.Mul(sign, *(monomials[letter] for letter in word if letter < 0),
                              *(symbols[letter - 1] for letter in word if letter > 0)) for sign, word in terms]
                for g, terms in zip(self.lch_generators, self._differential_words(max_terms), strict=True)}

    def _lch_terms_from_disks(self) -> dict[LCHGenerator, list[Expr]]:
        """The terms of the differential of each LCH generator, one for each LCH disk: (orientation sign) * (t monomial)
        * (word of negative chords)."""
        lch_terms: dict[LCHGenerator, list[Expr]] = {g: [] for g in self.lch_generators}
        for d in self.disks:
            if not d.is_lch():
                continue
            pos_chord, neg_symbols = self.get_lch_word(d)
            pos_generator = self.get_lch_generator_from_chord(pos_chord)
            if LOG.isEnabledFor(logging.DEBUG):
                LOG.debug(f"[LCH disk] pos={pos_chord.x}, neg word={[str(s) for s in neg_symbols]}")
            neg_monomial = prod(neg_symbols)
            lch_terms[pos_generator].append(
                self.get_lch_disk_orientation(d) * self.get_lch_disk_t_monomial(d) * neg_monomial)
        return lch_terms

    @utils.log_start_stop
    def _set_lch_dga(
        self,
        lazy_augs: bool = False,
        lazy_bilin: bool = False,
        coeff_mod: int = 2,
        t_values: tuple[int, ...] | str | None = None,
        aug_method: str = 'solver',
        max_terms: int = differential_sweep.MAX_TERMS,
    ) -> None:
        """Build self.lch_dga. Each LCH disk adds (orientation sign) * (t monomial) * (word of negative chords) to the
        differential of its positive chord; 1-handle generators get the Ekholm-Ng differentials. Without 1-handles these
        terms come from the sweep of the front when the disks have not been found (_uses_differential_sweep).
        Augmentations take t_j = -1 (coefficient_subs) unless t_values says otherwise.

        :param lazy_augs: skip computing augmentations
        :param lazy_bilin: skip computing bilinearized homologies
        :param coeff_mod: coefficient modulus passed to the DGA
        :param t_values: None for t_j = -1; a tuple with one value per component; or 'all', which also builds one DGA
            for each choice of units t_j in Z/coeff_mod (self.lch_dgas_by_t), as augmentations of a link may send the
            t_j to any units (Henry-Rutherford, arXiv:1308.4662). self.lch_dga is then the one at t_j = -1.
        :param aug_method: 'solver' or 'sweep' (see PlatDiagram.set_lch). Each DGA gets the sweep at its own units
        :param max_terms: the limit of the sweep that builds the differential (see PlatDiagram.set_lch)
        """
        minus_ones = (-1,) * self.n_components
        choices = self._t_choices(t_values, coeff_mod)
        # Made first, so that what the sweep refuses raises before any DGA is built. minus_ones is there for a coeff_mod
        # without units, which has no choices.
        sources = {units: self._sweep_source(coeff_mod, self.lch_grading_mod, units, None)
                   for units in [minus_ones, *choices]} if aug_method == 'sweep' else {}
        lch_terms = (self._lch_terms_from_sweep(max_terms) if self._uses_differential_sweep()
                     else self._lch_terms_from_disks())
        lch_del = {g: sympy.Add(*terms) for g, terms in lch_terms.items()}

        generators = self.lch_generators + list(self.handle_generators.values())
        # Generator gradings may be sympy numbers; the DGA wants plain ints
        if self.lch_grading_mod == 2:
            gradings = {g.symbol: (int(g.grading) % 2) for g in generators}
        else:
            gradings = {g.symbol: int(g.grading) for g in generators}
        lch_del = {g.symbol: algebra.Differential(lch_del[g], coeff_mod=coeff_mod) for g in lch_del}
        for g in self.handle_generators.values():
            lch_del[g.symbol] = algebra.Differential(self._handle_differential(g), coeff_mod=coeff_mod)

        def build(values: tuple[int, ...]) -> algebra.DGA:
            return algebra.DGA(
                gradings=gradings, differentials=lch_del, coeff_mod=coeff_mod, grading_mod=self.lch_grading_mod,
                lazy_augs=lazy_augs, lazy_bilin=lazy_bilin, aug_fill_na=self.aug_fill_na, lin_only=self.lin_only,
                coefficient_subs=dict(zip(self.t_symbols, values, strict=True)), coefficient_gradings=self.t_gradings,
                homology_max_degree=self.handle_max_degree - 1 if self.has_one_handles() else None,
                aug_source=sources.get(values)
            )

        # Set only when every DGA is built, so that an error leaves both as they were
        dgas = {values: build(values) for values in choices}
        self.lch_dga = dgas[minus_ones if t_values == 'all' else choices[0]]
        self.lch_dgas_by_t = dgas if t_values == 'all' else None

    @property
    def lch_n_augs_by_t(self) -> dict[tuple[int, ...], int | None] | None:
        """The number of augmentations at each choice of units t_j (set_lch with t_values='all'), or None."""
        if self.lch_dgas_by_t is None:
            return None
        return {values: dga.n_augs for values, dga in self.lch_dgas_by_t.items()}
