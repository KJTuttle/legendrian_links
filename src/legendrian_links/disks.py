"""Disks in the front: their corners, their segments in each column, and the graph whose paths are the disks."""
from __future__ import annotations

from types import MappingProxyType
from typing import TYPE_CHECKING, Any

if TYPE_CHECKING:
    from legendrian_links.front import Chord, LineSegment

# (s_u, s_d), the orientation signs of the 'u' and 'd' corners of a crossing (DiskCorner.set_lch_orientation), by the
# directions of the upper and the lower strand on its left. The sign of the 'l' corner is s_u and that of 'r' is s_d.
CORNER_SIGNS = {('r', 'r'): (1, -1), ('l', 'l'): (-1, 1), ('r', 'l'): (1, 1), ('l', 'r'): (1, 1)}


class DiskCorner:
    """Convex corner of a disk in the Lagrangian projection. Corner type tells the direction it points."""
    # Read-only, so no instance can change it for every other.
    CORNER_TYPES = MappingProxyType({
        'l': '+',
        'r': '+',
        'u': '-',
        'd': '-'
    })

    def __init__(self, chord: Chord, corner: str) -> None:
        self.chord = chord
        if corner not in self.CORNER_TYPES:
            raise ValueError(f"Incoming type {corner} not in {list(self.CORNER_TYPES)}")
        self.corner = corner
        self.pos_neg = self.CORNER_TYPES[self.corner]
        self.lch_orientation: int | None = None

    def set_lch_orientation(self) -> None:
        """Set lch_orientation, the sign (+1 or -1) of this corner in the LCH differential, from the orientations of the
        chord's two strands and the direction the corner points."""
        c = self.corner  # direction towards which the corner points
        if self.chord.top_line_segment.orientation != self.chord.bottom_line_segment.orientation:
            self.lch_orientation = 1
        elif self.chord.top_line_segment.orientation == 'r' and self.chord.bottom_line_segment.orientation == 'r':
            if c == 'r' or c == 'd':
                self.lch_orientation = -1
            else:
                self.lch_orientation = 1
        elif self.chord.top_line_segment.orientation == 'l' and self.chord.bottom_line_segment.orientation == 'l':
            if c == 'l' or c == 'u':
                self.lch_orientation = -1
            else:
                self.lch_orientation = 1

    def __repr__(self) -> str:
        return str(self.to_dict())

    def to_dict(self) -> dict[str, Any]:
        """The corner as a dict (column, components, corner type, sign), for the web app and debugging."""
        return {
            'x': self.chord.top_line_segment.x_left,
            'from_knot': self.chord.bottom_line_segment.knot_label,
            'to_knot': self.chord.top_line_segment.knot_label,
            'corner': self.corner,
            'pos_neg': self.pos_neg,
            'lch_orientation': self.lch_orientation
        }


class DiskSegment:
    """The part of a disk in one column of the plat (between x and x + 1): its top and bottom boundary strands on
    the left and on the right, and the convex corner it has in this column, if any (disk_corner, or None)."""

    def __init__(
        self,
        x: int,
        disk_corner: DiskCorner | None,
        top_left_ls: LineSegment | None,
        bottom_left_ls: LineSegment | None,
        top_right_ls: LineSegment | None,
        bottom_right_ls: LineSegment | None,
    ) -> None:
        self.x = x
        self.disk_corner = disk_corner
        self.top_left_ls = top_left_ls
        self.bottom_left_ls = bottom_left_ls
        self.top_right_ls = top_right_ls
        self.bottom_right_ls = bottom_right_ls
        self.corner = disk_corner.corner if disk_corner is not None else None
        self._set_y_values()
        # Only disk segments in a closing column can end on a 1-handle. PlatSegment._closure_disk_segments sets
        # these after construction.
        self.ends_on_one_handle = False
        self.one_handle_indices: tuple[int, ...] | None = None
        self.one_handle_index: int | None = None

    def _set_y_values(self) -> None:
        self.left_y_values = [
            getattr(self.top_left_ls, 'y_left', None),
            getattr(self.bottom_left_ls, 'y_left', None)
        ]
        self.right_y_values = [
            getattr(self.top_right_ls, 'y_right', None),
            getattr(self.bottom_right_ls, 'y_right', None)
        ]

    def to_dict(self) -> dict[str, Any]:
        """The segment as a dict (its corner, if any, column and endpoints), for the web app and debugging."""
        output: dict[str, Any] = {}
        if self.disk_corner is not None:
            output = self.disk_corner.to_dict()
        output['x'] = self.x
        output['left_endpoints'] = self.left_y_values
        output['right_endpoints'] = self.right_y_values
        output['ends_on_one_handle'] = self.ends_on_one_handle
        output['one_handle_indices'] = self.one_handle_indices
        output['one_handle_index'] = self.one_handle_index
        return output

    def short_str(self) -> str:
        """A one-line description of the segment (column, corner, endpoints, 1-handle chord), for debug logs."""
        if self.one_handle_indices is not None and self.one_handle_index is not None:
            i, j = self.one_handle_indices
            c0 = f"({i}, {j}; {self.one_handle_index})"
        else:
            c0 = None
        return f"(x={self.x}, c={self.corner or '.'}, L={self.left_y_values}, R={self.right_y_values}, C0={c0})"

    def __repr__(self) -> str:
        return self.short_str()


class DiskSegmentGraph:
    """A directed graph which encodes how DiskSegments with x coordinates are linked together"""

    def __init__(self, n_segments: int) -> None:
        self.vertices: list[DiskSegment] = []
        self.edges: list[Any] = []
        self.n_segments = n_segments

    def add_vertex(self, disk_segment: DiskSegment) -> None:
        """Add a disk segment as a vertex of the graph."""
        self.vertices.append(disk_segment)

    def vertex_is_initial(self, i: int) -> bool:
        """Can a disk start (at its left end) with vertex i? True in the first column or at a left corner."""
        vertex = self.vertices[i]
        return bool(vertex.x == 0 or vertex.corner == 'l')

    def vertex_is_terminal(self, i: int) -> bool:
        """Can a disk end (at its right end) with vertex i? True in the last column or at a right corner."""
        vertex = self.vertices[i]
        return bool(vertex.x == self.n_segments - 1 or vertex.corner == 'r')

    def vertices_are_consecutive(self, i: int, j: int) -> bool:
        """Can vertex j follow vertex i in a disk: is j in the next column, with the same boundary strands where they
        meet?"""
        v_left = self.vertices[i]
        v_right = self.vertices[j]
        if v_right.x != v_left.x + 1:
            return False
        return v_left.right_y_values == v_right.left_y_values

    def compute_edges(self) -> None:
        """Fill self.edges with the pairs [i, j] of consecutive vertices."""
        # Only vertices in the next column can follow vertex i. Edges come out in the same order as a double loop.
        by_x: dict[int, list[int]] = {}
        for j, v in enumerate(self.vertices):
            by_x.setdefault(v.x, []).append(j)
        for i in range(len(self.vertices)):
            for j in by_x.get(self.vertices[i].x + 1, []):
                if self.vertices_are_consecutive(i, j):
                    self.edges.append([i, j])
        self._outgoing: dict[int, list[int]] = {}
        for i, j in self.edges:
            self._outgoing.setdefault(i, []).append(j)

    def _outgoing_vertices(self, i: int) -> list[int]:
        """The vertices j with an edge i -> j, in the order of self.edges."""
        outgoing = getattr(self, '_outgoing', None)
        return outgoing.get(i, []) if outgoing is not None else [e[1] for e in self.edges if e[0] == i]

    def compute_paths_from_vertex(self, i: int) -> list[list[int]]:
        """All paths of vertex indices from vertex i to a terminal vertex. A path that gets stuck is dropped."""
        if self.vertex_is_terminal(i):
            return [[i]]
        return [[i] + p for v in self._outgoing_vertices(i) for p in self.compute_paths_from_vertex(v)]

    def _onward_vertices(self) -> dict[int, list[int]]:
        """The vertices from which some path reaches a terminal vertex, each with the vertices among them that can
        follow it, in the order of _outgoing_vertices. A terminal vertex ends its path, so nothing follows it. Every
        other vertex here has at least one that follows. Goes through the columns from the right, as edges only go one
        column to the right."""
        onward: dict[int, list[int]] = {}
        for i in sorted(range(len(self.vertices)), key=lambda i: self.vertices[i].x, reverse=True):
            if self.vertex_is_terminal(i):
                onward[i] = []
            else:
                following = [j for j in self._outgoing_vertices(i) if j in onward]
                if following:
                    onward[i] = following
        return onward

    def compute_paths(self) -> list[list[int]]:
        """All paths from an initial vertex to a terminal vertex; each one is a disk. The same paths, in the same
        order, as compute_paths_from_vertex for each initial vertex in turn. This search is depth first too, but it only
        enters vertices from which a terminal vertex can be reached (_onward_vertices), so no partial path gets
        stuck."""
        onward = self._onward_vertices()
        paths = []
        for start in range(len(self.vertices)):
            if start not in onward or not self.vertex_is_initial(start):
                continue
            path: list[int] = []
            stack = [(start, 0)]    # vertices to visit, each with its position in the path; the last one is next
            while stack:
                i, position = stack.pop()
                del path[position:]
                path.append(i)
                if onward[i]:
                    stack.extend((j, position + 1) for j in reversed(onward[i]))
                else:
                    paths.append(path.copy())
        return paths

    def path_to_disk(self, index_path: list[int]) -> Disk:
        """The Disk made of the vertices along a path of vertex indices."""
        return Disk([self.vertices[i] for i in index_path])

    def compute_disks(self) -> list[Any]:
        """Return the Disks of the diagram: one for each path from an initial to a terminal vertex."""
        paths = self.compute_paths()
        return [self.path_to_disk(p) for p in paths]


class Disk:
    """A disk is a list of disk segments such that the right endpoints of one segment
    agree with the left endpoints of the next. This is supposed to model an index 1
    J-disk in the Lagrangian projection determined by a Lagrangian resolution."""

    def __init__(self, disk_segments: list[DiskSegment]) -> None:
        self.disk_segments = disk_segments
        self._set_disk_corners()
        self.lch_orientation: int | None = None
        if self.is_lch():
            self.set_lch_orientation()

    def __repr__(self) -> str:
        return str([str(dc) for dc in self.disk_corners])

    def _set_disk_corners(self) -> None:
        disk_segments = sorted(self.disk_segments, key=lambda disk_seg: disk_seg.x)
        # To go CCW, left and down corners go left-to-right. Vice versa for up and right corners
        disk_corners = [ds.disk_corner for ds in disk_segments
                        if ds.disk_corner is not None and ds.disk_corner.corner in ['l', 'd']]
        disk_corners.extend(ds.disk_corner for ds in reversed(disk_segments)
                            if ds.disk_corner is not None and ds.disk_corner.corner in ['u', 'r'])
        self.disk_corners = disk_corners
        self.pos_corners = [c for c in self.disk_corners if c.pos_neg == '+']

    def is_lch(self) -> bool:
        """Does the disk have exactly one positive corner, so that it counts in the LCH differential?"""
        return len(self.pos_corners) == 1

    def set_lch_orientation(self) -> None:
        """Set self.lch_orientation to +1 or -1 for an LCH disk: the product of the orientations of its corners."""
        if not self.is_lch():
            raise RuntimeError("Trying to compute LCH orientation for non-LCH disk")
        orientation = 1
        for c in self.disk_corners:
            c.set_lch_orientation()
            assert c.lch_orientation is not None  # set just above
            orientation = orientation * c.lch_orientation
        self.lch_orientation = orientation

    def get_ccw_boundary(self) -> list[tuple[str, Any]]:
        """Corners and 1-handle ends of the disk in counterclockwise order around its boundary.

        Each entry is ('corner', DiskCorner) or ('handle', DiskSegment). In Ekholm-Ng (arXiv:1307.8436, 2.4.C)
        a disk may not pass through a 1-handle but may have a negative corner c^0_{ij;l} where it meets one.
        self.disk_corners is already counterclockwise: the bottom boundary left to right ('l' and 'd' corners),
        then the top boundary right to left ('u' and 'r' corners). A left end (x=0) goes before the bottom
        corners and a right end (x=max) between bottom and top. A plat disk never doubles back, so it meets a
        handle at most once, but the handle corner can still sit in the middle of the word: from a positive
        'r' corner the word is (u corners) c^0 (d corners).
        """
        ends = [ds for ds in self.disk_segments if ds.ends_on_one_handle]
        left_ends = [('handle', ds) for ds in ends if ds.x == 0]
        right_ends = [('handle', ds) for ds in ends if ds.x != 0]
        corners = [('corner', c) for c in self.disk_corners]
        n_bottom = len([c for c in self.disk_corners if c.corner in ['l', 'd']])
        return left_ends + corners[:n_bottom] + right_ends + corners[n_bottom:]

    def get_one_handle_terms(self) -> list[tuple[Any, Any, int]]:
        """Return list of (i, j, l) for each segment that ends on one-handle l with strands i<j.
        Debugging only: i, j are y values at the end the disk meets, which for a right end are not
        the strand labels. Use PlatDiagram._c0_label_of_disk_end for labels."""
        terms = []
        for ds in self.disk_segments:
            if ds.ends_on_one_handle and ds.one_handle_indices is not None and ds.one_handle_index is not None:
                i, j = ds.one_handle_indices
                if i > j:
                    i, j = j, i
                terms.append((i, j, ds.one_handle_index))
        return terms

    def path_xs(self) -> list[int]:
        """The column (x) of each of the disk's segments, left to right."""
        return [ds.x for ds in self.disk_segments]

    def debug_summary(self) -> str:
        """One line describing the disk's columns, segments, corners and 1-handle ends, for debug logs."""
        corners = [(dc.corner, dc.chord.x) for dc in self.disk_corners]
        c0s = [f"({i}, {j}; {l})" for (i, j, l) in self.get_one_handle_terms()]
        segs = " -> ".join(ds.short_str() for ds in self.disk_segments)
        return f"path_x={self.path_xs()} | segments: {segs} | corners={corners} | C0={c0s}"
