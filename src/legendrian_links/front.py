"""The front diagram: line segments, crossings (Reeb chords), capping paths, and columns (plat segments)."""
from __future__ import annotations

from typing import Any

import sympy

from . import utils
from .disks import DiskCorner, DiskSegment

LOG = utils.get_logger(__name__)
HALF = sympy.Rational(1, 2)


class Chord:
    """A crossing of the Lagrangian projection, which is a Reeb chord. It is made from the two line segments that
    cross in column x: top_line_segment enters the column at height y and goes down to y + 1, and
    bottom_line_segment enters at y + 1 and goes up to y. sign is +1 when the two strands are oriented the same way
    and -1 otherwise."""

    def __init__(self, top_line_segment: LineSegment, bottom_line_segment: LineSegment) -> None:
        self.top_line_segment = top_line_segment
        self.bottom_line_segment = bottom_line_segment
        self._set_xy()
        self._set_sign()

    def __repr__(self) -> str:
        return str(self.x)

    def is_composable_with(self, chord: Chord) -> bool:
        """Can chord follow this one in a word: does this chord end (top) on the component where chord starts
        (bottom)?"""
        return self.top_line_segment.knot_label == chord.bottom_line_segment.knot_label

    def is_pure(self) -> bool:
        """Do both ends of the chord lie on the same component?"""
        return self.is_composable_with(self)

    def _set_xy(self) -> None:
        self.x = self.top_line_segment.x_left
        self.y = self.top_line_segment.y_left

    def _set_sign(self) -> None:
        if self.top_line_segment.orientation is None or self.bottom_line_segment.orientation is None:
            raise ValueError(f"Trying to initialize crossing with unoriented line segments. "
                             f"Top {self.top_line_segment.to_array()}, "
                             f"bottom {self.bottom_line_segment.to_array()}")
        self.sign = 1 if self.top_line_segment.orientation == self.bottom_line_segment.orientation else -1


class LineSegment:
    """A piece of strand from (x_left, y_left) to (x_right, y_right), crossing one column of the diagram. y grows
    downwards. It carries its component (knot_label), its direction of travel (orientation, 'l' or 'r'), whether it
    holds its component's base point (t_label), its Maslov potential, and the 1-handle it enters, if any."""
    ORIENTATIONS = ('l', 'r')

    def __init__(self, x_left: int, y_left: int | float, x_right: int, y_right: int | float) -> None:
        self.x_left = x_left
        self.y_left = y_left
        self.x_right = x_right
        self.y_right = y_right
        # Set by PlatDiagram once the diagram is built
        self.orientation: str | None = None
        self.knot_label: int | None = None
        self.t_label = False
        self.maslov_potential: int | None = None
        self.one_handle_index: int | None = None

    def to_array(self) -> list[list[int | float]]:
        """The endpoints as [[x_left, y_left], [x_right, y_right]]."""
        return [[self.x_left, self.y_left], [self.x_right, self.y_right]]

    def __repr__(self) -> str:
        return str(self.to_array())

    def set_orientation(self, o: str) -> None:
        """Set the orientation ('l' or 'r'); ValueError for any other value."""
        if o not in self.ORIENTATIONS:
            raise ValueError(f'LineSegment orientation must be in {list(self.ORIENTATIONS)}')
        self.orientation = o

    def toggle_t_label(self) -> None:
        """Switch whether this segment carries a base point t."""
        self.t_label = not self.t_label

    def set_knot_label(self, kl: int) -> None:
        """Set the label of the link component this segment belongs to."""
        self.knot_label = kl


class CappingPath:
    """Records capping path starting at the top endpoint of start_chord and ending at the initial point of end_chord.
    CappingPath's always follow orientation of the knot in which they're contained.
    The rotation number counts each change of direction (cusp) along the path as +1 or -1 and adds 1/2 for the turns
    at the two chord endpoints; see _set_rotation_number.

    RSFT gradings always come from Maslov potentials (RSFTMixin.rsft_word_grading). Capping paths are only a
    cross-check of them, in the tests (RSFTMixin.rsft_capping_path_grading).
    """

    def __init__(self, start_chord: Chord, end_chord: Chord, line_segments: list[LineSegment], t_label: bool) -> None:
        self.start_chord = start_chord
        self.end_chord = end_chord
        self.line_segments = line_segments
        self.t_label = t_label
        self._set_touches_basepoint()
        self._set_rotation_number()

    def __repr__(self) -> str:
        return ", ".join([str(ls) for ls in self.line_segments])

    def _set_touches_basepoint(self) -> None:
        self.touches_basepoint = any(segment.t_label for segment in self.line_segments)

    def _set_rotation_number(self) -> None:
        """Rotation numbers will be multiples of one half, given by rotation angles divided by pi.
        Stored as sympy.Rational to avoid float issues"""
        switches = [
            (self.line_segments[i], self.line_segments[i+1])
            for i in range(len(self.line_segments) - 1)
            if self.line_segments[i].orientation != self.line_segments[i+1].orientation
        ]

        def sign_of_switch(switch: tuple[LineSegment, LineSegment]) -> int:
            if switch[0].orientation == 'r':
                return 1 if switch[0].y_left > switch[1].y_left else -1
            return -1 if switch[0].y_right > switch[1].y_right else 1

        switch_total: int = sum(sign_of_switch(switch) for switch in switches)
        rotation_number = switch_total
        # we get a quarter at both the initial and terminal points
        rotation_number += HALF

        self.rotation_number = rotation_number


class PlatSegment:
    """One column of the diagram, from x to x + 1: its line segments and the chord in it, if any. The first and last
    columns (left_close, right_close) hold the cusps and the 1-handle ends."""

    def __init__(
        self,
        line_segments: list[LineSegment],
        chord: Chord | None = None,
        left_close: bool = False,
        right_close: bool = False,
    ) -> None:
        self.line_segments = line_segments
        self.chord = chord
        self.n_strands = len(line_segments)
        self.left_close = left_close
        self.right_close = right_close
        self._set_xy()

    def to_dict(self) -> dict[str, Any]:
        """The column as a dict (x, number of strands, closing columns, crossing height), for the web app."""
        return {
            "x": self.x,
            "n_strands": self.n_strands,
            "left_close": self.left_close,
            "right_close": self.right_close,
            "crossing_y": self.crossing_y
        }

    def _closure_disk_segments(self, line_segments: list[LineSegment], handle_side: str, plat_side: str) -> list[Any]:
        """Disk segments of a closing column (x = 0 or x = max_x).

        Strands of each 1-handle are paired in all possible ways within that handle; these disk segments end on the
        handle and are marked with the handle index and the two y values (on handle_side, 'left' or 'right') of their
        strands. These y values are not the strand labels used to name C0 generators; see
        PlatDiagram._c0_label_of_disk_end. The remaining (plat closure) strands, sorted by their y value on
        plat_side, are paired up adjacently, as at a cusp.
        """
        handle_y = f'y_{handle_side}'
        plat_y = f'y_{plat_side}'
        disk_segments = []
        by_handle: dict[int, list[LineSegment]] = {}
        for ls in line_segments:
            if ls.one_handle_index is not None:
                by_handle.setdefault(ls.one_handle_index, []).append(ls)
        for h_idx, segs in by_handle.items():
            segs = sorted(segs, key=lambda ls: getattr(ls, handle_y))
            for a in range(len(segs)):
                for b in range(a + 1, len(segs)):
                    ds = DiskSegment(
                        x=self.x, disk_corner=None,
                        top_left_ls=segs[a], top_right_ls=segs[a],
                        bottom_left_ls=segs[b], bottom_right_ls=segs[b]
                    )
                    ds.ends_on_one_handle = True
                    ds.one_handle_index = h_idx
                    ds.one_handle_indices = tuple(sorted((getattr(segs[a], handle_y), getattr(segs[b], handle_y))))
                    disk_segments.append(ds)

        plat_segments = sorted([ls for ls in line_segments if ls.one_handle_index is None],
                               key=lambda ls: getattr(ls, plat_y))
        disk_segments.extend(
            DiskSegment(
                x=self.x, disk_corner=None,
                top_left_ls=plat_segments[i], top_right_ls=plat_segments[i],
                bottom_left_ls=plat_segments[i + 1], bottom_right_ls=plat_segments[i + 1]
            )
            for i in range(0, len(plat_segments) - 1, 2)
        )
        return disk_segments

    def get_disk_segments(self) -> list[Any]:
        """Return the disk segments of this column: the possible pieces of a disk's boundary between two strands."""
        if self.left_close:
            return self._closure_disk_segments(self.line_segments, handle_side='left', plat_side='right')
        line_segments = sorted(self.line_segments, key=lambda ls: ls.y_left)
        if self.right_close:
            return self._closure_disk_segments(line_segments, handle_side='right', plat_side='left')

        disk_segments: list[DiskSegment] = []
        # disk segments without crossings
        for top_ls in line_segments:
            bottom_line_segments = [
                ls for ls in line_segments if ls.y_left > top_ls.y_left and ls.y_right > top_ls.y_right
            ]
            disk_segments.extend(
                DiskSegment(
                    x=self.x,
                    disk_corner=None,
                    top_left_ls=top_ls, top_right_ls=top_ls,
                    bottom_left_ls=bottom_ls, bottom_right_ls=bottom_ls
                )
                for bottom_ls in bottom_line_segments
            )

        # a crossing appears in all other cases
        chord = self.chord
        assert chord is not None  # every column but the two closures has a crossing
        # with a crossing on the bottom
        bottom_left_ls = chord.top_line_segment
        bottom_right_ls = chord.bottom_line_segment
        top_line_segments = [
            ls for ls in line_segments if ls.y_left < bottom_left_ls.y_left and ls.y_right < bottom_right_ls.y_right
        ]
        disk_segments.extend(
            DiskSegment(
                x=self.x,
                disk_corner=DiskCorner(chord=chord, corner='d'),
                top_right_ls=ls, top_left_ls=ls,
                bottom_left_ls=bottom_left_ls, bottom_right_ls=bottom_right_ls
            )
            for ls in top_line_segments
        )
        # with a crossing on the top
        top_right_ls = chord.top_line_segment
        top_left_ls = chord.bottom_line_segment
        bottom_line_segments = [
            ls for ls in line_segments if ls.y_left > bottom_left_ls.y_left and ls.y_right > bottom_right_ls.y_right
        ]
        disk_segments.extend(
            DiskSegment(
                x=self.x,
                disk_corner=DiskCorner(chord=chord, corner='u'),
                top_right_ls=top_right_ls, top_left_ls=top_left_ls,
                bottom_left_ls=ls, bottom_right_ls=ls
            )
            for ls in bottom_line_segments
        )
        # with a crossing on the left
        disk_segments.append(
            DiskSegment(
                x=self.x,
                disk_corner=DiskCorner(chord=chord, corner='l'),
                top_left_ls=None, bottom_left_ls=None,
                top_right_ls=chord.bottom_line_segment, bottom_right_ls=chord.top_line_segment
            )
        )
        # with a crossing on the right
        disk_segments.append(
            DiskSegment(
                x=self.x,
                disk_corner=DiskCorner(chord=chord, corner='r'),
                top_left_ls=chord.top_line_segment, bottom_left_ls=chord.bottom_line_segment,
                top_right_ls=None, bottom_right_ls=None
            )
        )
        return disk_segments

    def _set_xy(self) -> None:
        x_left_values = list({ls.x_left for ls in self.line_segments})
        n_x_left_values = len(x_left_values)
        if n_x_left_values > 1:
            raise ValueError(f"Found {n_x_left_values} different left x values for line segments in PlatSegment")
        self.x = x_left_values[0]
        self.crossing_y = None
        if self.chord is not None:
            self.crossing_y = self.chord.top_line_segment.y_left
