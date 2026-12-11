"""The front diagram: line segments, crossings (Reeb chords), capping paths, and columns (plat segments)."""
import sympy
from . import utils
from .disks import DiskCorner, DiskSegment

LOG = utils.get_logger(__name__)
HALF = sympy.Rational(1, 2)


class Chord(object):
    """Object which carries crossing information.
    Should be able to see the line segments at the positive and negative ends of a chord.
    From this we should be able to implement signs for holomorphic disks."""


    def __init__(self, top_line_segment, bottom_line_segment):
        self.top_line_segment = top_line_segment
        self.bottom_line_segment = bottom_line_segment
        self._set_xy()
        self._set_sign()

    def __repr__(self):
        return str(self.x)

    def is_composable_with(self, chord):
        return self.top_line_segment.knot_label == chord.bottom_line_segment.knot_label

    def is_pure(self):
        return self.is_composable_with(self)

    def _set_xy(self):
        self.x = self.top_line_segment.x_left
        self.y = self.top_line_segment.y_left

    def _set_sign(self):
        if self.top_line_segment.orientation is None or self.bottom_line_segment.orientation is None:
            raise ValueError(f"Trying to initialize crossing with unoriented line segments. "
                             f"Top {self.top_line_segment.to_array()}, "
                             f"bottom {self.bottom_line_segment.to_array()}")
        self.sign = 1 if self.top_line_segment.orientation == self.bottom_line_segment.orientation else -1


class LineSegment(object):
    ORIENTATIONS = ['l', 'r']

    def __init__(self, x_left, y_left, x_right, y_right):
        self.x_left = x_left
        self.y_left = y_left
        self.x_right = x_right
        self.y_right = y_right
        self.orientation = None
        self.knot_label = None
        self.t_label = False
        self.maslov_potential = None
        self.one_handle_index = None

    def to_array(self):
        return [[self.x_left, self.y_left], [self.x_right, self.y_right]]

    def __repr__(self):
        return str(self.to_array())

    def set_orientation(self, o):
        if o not in self.ORIENTATIONS:
            raise ValueError(f'LineSegment orientation must be in {self.ORIENTATIONS}')
        self.orientation = o

    def toggle_t_label(self):
        self.t_label = not self.t_label

    def set_knot_label(self, kl):
        self.knot_label = kl


class CappingPath(object):
    """Records capping path starting at the top endpoint of start_chord and ending at the initial point of end_chord.
    CappingPath's always follow orientation of the knot in which they're contained.
    Rotation numbers are computed assuming that all .
    """
    # CappingPaths don't work great in S^1xS^2 for grading
    # so we modify to instead use Maslov Potential
    def __init__(self, start_chord, end_chord, line_segments, t_label):
        self.start_chord = start_chord
        self.end_chord = end_chord
        self.line_segments = line_segments
        self.t_label = t_label
        self._set_touches_basepoint()
        self._set_rotation_number()

    def __repr__(self):
        return ", ".join([str(ls) for ls in self.line_segments])

    def _set_touches_basepoint(self):
        self.touches_basepoint = any([segment.t_label for segment in self.line_segments])

    def _set_rotation_number(self):
        """Rotation numbers will be multiples of one half, given by rotation angles divided by pi.
        Stored as sympy.Rational to avoid float issues"""
        switches = [
            (self.line_segments[i], self.line_segments[i+1])
            for i in range(len(self.line_segments) - 1)
            if self.line_segments[i].orientation != self.line_segments[i+1].orientation
        ]

        def sign_of_switch(switch):
            if switch[0].orientation == 'r':
                return 1 if switch[0].y_left > switch[1].y_left else -1
            else:
                return -1 if switch[0].y_right > switch[1].y_right else 1

        rotation_number = sum([sign_of_switch(switch) for switch in switches])
        # we get a quarter at both the initial and terminal points
        rotation_number += HALF

        self.rotation_number = rotation_number


class PlatSegment(object):

    def __init__(self, line_segments, chord=None, left_close=False, right_close=False):
        self.line_segments = line_segments
        self.chord = chord
        self.n_strands = len(line_segments)
        self.left_close = left_close
        self.right_close = right_close
        self._set_xy()

    def to_dict(self):
        return {
            "x": self.x,
            "n_strands": self.n_strands,
            "left_close": self.left_close,
            "right_close": self.right_close,
            "crossing_y": self.crossing_y
        }

    def get_disk_segments(self):
        disk_segments = []

        # --- LEFT CLOSE (x=0) ---
        if self.left_close:
            # One-handle strands: pair within each handle only
            by_handle = {}
            for ls in self.line_segments:
                h = getattr(ls, "one_handle_index", None)
                if h is not None:
                    by_handle.setdefault(h, []).append(ls)

            for h_idx, segs in by_handle.items():
                # Order by left side at x=0 (only left endpoints should be considered)
                segs = sorted(segs, key=lambda ls: ls.y_left)
                m = len(segs)
                for a in range(m):
                    for b in range(a+1, m):
                        ds = DiskSegment(
                            x=self.x, disk_corner=None,
                            top_left_ls=segs[a], top_right_ls=segs[a],
                            bottom_left_ls=segs[b], bottom_right_ls=segs[b]
                        )
                        # Explicitly mark C0 data from LEFT side y’s
                        i, j = sorted((segs[a].y_left, segs[b].y_left))
                        ds.ends_on_one_handle = True
                        ds.one_handle_index = h_idx
                        ds.one_handle_indices = (i, j)
                        disk_segments.append(ds)

            # Plat closure strands: pair up adjacently on left-close using y_right ordering for cusps
            plat_segments = [ls for ls in self.line_segments if getattr(ls, "one_handle_index", None) is None]
            plat_segments = sorted(plat_segments, key=lambda ls: ls.y_right)
            for i in range(0, len(plat_segments)-1, 2):
                ds = DiskSegment(
                    x=self.x, disk_corner=None,
                    top_left_ls=plat_segments[i], top_right_ls=plat_segments[i],
                    bottom_left_ls=plat_segments[i+1], bottom_right_ls=plat_segments[i+1]
                )
                disk_segments.append(ds)

            LOG.info(f"[LEFT CLOSE x={self.x}] {len(disk_segments)} disk_segments: " +
                     " | ".join(repr(ds) for ds in disk_segments))
            return disk_segments

        # --- RIGHT CLOSE (x=max_x) ---
        line_segments = sorted(self.line_segments, key=lambda ls: ls.y_left)
        if self.right_close:
            # One-handle strands: pair within each handle only
            by_handle = {}
            for ls in line_segments:
                h = getattr(ls, "one_handle_index", None)
                if h is not None:
                    by_handle.setdefault(h, []).append(ls)

            for h_idx, segs in by_handle.items():
                # At the right boundary, only RIGHT endpoints should be considered
                segs = sorted(segs, key=lambda ls: ls.y_right)
                m = len(segs)
                for a in range(m):
                    for b in range(a+1, m):
                        ds = DiskSegment(
                            x=self.x, disk_corner=None,
                            top_left_ls=segs[a], top_right_ls=segs[a],
                            bottom_left_ls=segs[b], bottom_right_ls=segs[b]
                        )
                        # These are y values at the right end. They are not the strand labels used to
                        # name C0 generators; see PlatDiagram._c0_label_of_disk_end.
                        i, j = sorted((segs[a].y_right, segs[b].y_right))
                        ds.ends_on_one_handle = True
                        ds.one_handle_index = h_idx
                        ds.one_handle_indices = (i, j)
                        disk_segments.append(ds)

            # Plat closure strands: pair up adjacently; sort by left y near right close
            plat_segments = [ls for ls in line_segments if getattr(ls, "one_handle_index", None) is None]
            plat_segments = sorted(plat_segments, key=lambda ls: ls.y_left)
            for i in range(0, len(plat_segments)-1, 2):
                ds = DiskSegment(
                    x=self.x, disk_corner=None,
                    top_left_ls=plat_segments[i], top_right_ls=plat_segments[i],
                    bottom_left_ls=plat_segments[i+1], bottom_right_ls=plat_segments[i+1]
                )
                disk_segments.append(ds)
            return disk_segments

        # disk segments without crossings
        for top_ls in line_segments:
            bottom_line_segments = [
                ls for ls in line_segments if ls.y_left > top_ls.y_left and ls.y_right > top_ls.y_right
            ]
            for bottom_ls in bottom_line_segments:
                disk_segments.append(
                    DiskSegment(
                        x=self.x,
                        disk_corner=None,
                        top_left_ls=top_ls, top_right_ls=top_ls,
                        bottom_left_ls=bottom_ls, bottom_right_ls=bottom_ls
                    )
                )

        # a crossing appears in all other cases
        chord = self.chord
        # with a crossing on the bottom
        bottom_left_ls = chord.top_line_segment
        bottom_right_ls = chord.bottom_line_segment
        top_line_segments = [
            ls for ls in line_segments if ls.y_left < bottom_left_ls.y_left and ls.y_right < bottom_right_ls.y_right
        ]
        for ls in top_line_segments:
            disk_segments.append(DiskSegment(
                x=self.x,
                disk_corner=DiskCorner(chord=chord, corner='d'),
                top_right_ls=ls, top_left_ls=ls,
                bottom_left_ls=bottom_left_ls, bottom_right_ls=bottom_right_ls
            ))
        # with a crossing on the top
        top_right_ls = chord.top_line_segment
        top_left_ls = chord.bottom_line_segment
        bottom_line_segments = [
            ls for ls in line_segments if ls.y_left > bottom_left_ls.y_left and ls.y_right > bottom_right_ls.y_right
        ]
        for ls in bottom_line_segments:
            disk_segments.append(
                DiskSegment(
                    x=self.x,
                    disk_corner=DiskCorner(chord=chord, corner='u'),
                    top_right_ls=top_right_ls, top_left_ls=top_left_ls,
                    bottom_left_ls=ls, bottom_right_ls=ls
                )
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

    def _set_xy(self):
        x_left_values = list(set([ls.x_left for ls in self.line_segments]))
        n_x_left_values = len(x_left_values)
        if n_x_left_values > 1:
            raise ValueError(f"Found {n_x_left_values} different left x values for line segments in PlatSegment")
        self.x = x_left_values[0]
        self.crossing_y = None
        if self.chord is not None:
            self.crossing_y = self.chord.top_line_segment.y_left
