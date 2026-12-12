"""Disks in the front: their corners, their segments in each column, and the graph whose paths are the disks."""


class DiskCorner(object):
    """Convex corner of a disk in the Lagrangian projection. Corner type tells the direction it points."""
    CORNER_TYPES = {
        'l': '+',
        'r': '+',
        'u': '-',
        'd': '-'
    }

    def __init__(self, chord, corner):
        self.chord = chord
        if corner not in self.CORNER_TYPES.keys():
            raise ValueError(f"Incoming type {corner} not in {self.CORNER_TYPES}")
        self.corner = corner
        self.pos_neg = self.CORNER_TYPES[self.corner]
        self.lch_orientation = None

    def set_lch_orientation(self):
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

    def __repr__(self):
        return str(self.to_dict())

    def to_dict(self):
        return {
            'x': self.chord.top_line_segment.x_left,
            'from_knot': self.chord.bottom_line_segment.knot_label,
            'to_knot': self.chord.top_line_segment.knot_label,
            'corner': self.corner,
            'pos_neg': self.pos_neg,
            'lch_orientation': self.lch_orientation
        }


class DiskSegment(object):
    def __init__(self, x, disk_corner, top_left_ls, bottom_left_ls, top_right_ls, bottom_right_ls):
        self.x = x
        self.disk_corner = disk_corner
        self.top_left_ls = top_left_ls
        self.bottom_left_ls = bottom_left_ls
        self.top_right_ls = top_right_ls
        self.bottom_right_ls = bottom_right_ls
        self.corner = disk_corner.corner if disk_corner is not None else None
        self._set_y_values()
        self.ends_on_one_handle, self.one_handle_indices, self.one_handle_index = self._check_one_handle_end()

    def _set_y_values(self):
        self.left_y_values = [
            getattr(self.top_left_ls, 'y_left', None),
            getattr(self.bottom_left_ls, 'y_left', None)
        ]
        self.right_y_values = [
            getattr(self.top_right_ls, 'y_right', None),
            getattr(self.bottom_right_ls, 'y_right', None)
        ]

    def _check_one_handle_end(self):
        # Check if both endpoints are on one-handle strands and in the same one-handle
        endpoints = [
            (self.top_left_ls, getattr(self.top_left_ls, 'one_handle_index', None)),
            (self.bottom_left_ls, getattr(self.bottom_left_ls, 'one_handle_index', None)),
            (self.top_right_ls, getattr(self.top_right_ls, 'one_handle_index', None)),
            (self.bottom_right_ls, getattr(self.bottom_right_ls, 'one_handle_index', None)),
        ]
        one_handle_endpoints = [(ls, idx) for ls, idx in endpoints if idx is not None and ls is not None]
        if len(one_handle_endpoints) == 2:
            idx0 = one_handle_endpoints[0][1]
            idx1 = one_handle_endpoints[1][1]
            y0 = getattr(one_handle_endpoints[0][0], 'y_left', None)
            y1 = getattr(one_handle_endpoints[1][0], 'y_left', None)
            if idx0 == idx1 and y0 is not None and y1 is not None and y0 != y1:
                i, j = sorted((y0, y1))
                return True, (i, j), idx0
        return False, None, None

    def to_dict(self):
        output = dict()
        if self.disk_corner is not None:
            output = self.disk_corner.to_dict()
        output['x'] = self.x
        output['left_endpoints'] = self.left_y_values
        output['right_endpoints'] = self.right_y_values
        output['ends_on_one_handle'] = self.ends_on_one_handle
        output['one_handle_indices'] = self.one_handle_indices
        output['one_handle_index'] = self.one_handle_index
        return output
    def short_str(self):
        if self.one_handle_indices is not None and self.one_handle_index is not None:
            i, j = self.one_handle_indices
            c0 = f"({i}, {j}; {self.one_handle_index})"
        else:
            c0 = None
        return f"(x={self.x}, c={self.corner or '.'}, L={self.left_y_values}, R={self.right_y_values}, C0={c0})"
    def __repr__(self):
        return self.short_str()

class DiskSegmentGraph(object):
    """A directed graph which encodes how DiskSegments with x coordinates are linked together"""

    def __init__(self, n_segments):
        self.vertices = list()
        self.edges = list()
        self.n_segments = n_segments

    def add_vertex(self, disk_segment):
        self.vertices.append(disk_segment)

    def vertex_is_initial(self, i):
        vertex = self.vertices[i]
        if (vertex.x == 0) or (vertex.corner == 'l'):
            return True
        return False

    def vertex_is_terminal(self, i):
        vertex = self.vertices[i]
        if (vertex.x == self.n_segments - 1) or (vertex.corner == 'r'):
            return True
        return False

    def vertices_are_consecutive(self, i, j):
        v_left = self.vertices[i]
        v_right = self.vertices[j]
        if v_right.x != v_left.x + 1:
            return False
        return v_left.right_y_values == v_right.left_y_values

    def compute_edges(self):
        # Only vertices in the next column can follow vertex i. Edges come out in the same order as a double loop.
        by_x = dict()
        for j, v in enumerate(self.vertices):
            by_x.setdefault(v.x, []).append(j)
        for i in range(len(self.vertices)):
            for j in by_x.get(self.vertices[i].x + 1, []):
                if self.vertices_are_consecutive(i, j):
                    self.edges.append([i, j])
        self._outgoing = dict()
        for i, j in self.edges:
            self._outgoing.setdefault(i, []).append(j)

    def compute_paths_from_vertex(self, i):
        if self.vertex_is_terminal(i):
            return [[i]]
        outgoing = getattr(self, '_outgoing', None)
        outgoing_vertices = outgoing.get(i, []) if outgoing is not None else [e[1] for e in self.edges if e[0] == i]
        return [[i] + p for v in outgoing_vertices for p in self.compute_paths_from_vertex(v)]

    def compute_paths(self):
        # TODO: Divide and conquer is suboptimal. Can instead use dynamic algo which is faster.
        # This may actually be important for very large numbers of disks.
        paths = []
        for i in range(len(self.vertices)):
            if self.vertex_is_initial(i):
                paths += self.compute_paths_from_vertex(i)
        paths = [p for p in paths if self.vertex_is_terminal(p[-1])]
        return paths

    def path_to_disk(self, index_path):
        return Disk([self.vertices[i] for i in index_path])

    def compute_disks(self):
        paths = self.compute_paths()
        return [self.path_to_disk(p) for p in paths]


class Disk(object):
    """A disk is a list of disk segments such that the right endpoints of one segment
    agree with the left endpoints of the next. This is supposed to model an index 1
    J-disk in the Lagrangian projection determined by a Lagrangian resolution."""

    def __init__(self, disk_segments):
        self.disk_segments = disk_segments
        self._set_disk_corners()
        self.lch_orientation = None
        if self.is_lch():
            self.set_lch_orientation()

    def __repr__(self):
        return str([str(dc) for dc in self.disk_corners])

    def _set_disk_corners(self):
        disk_corners = []
        disk_segments = sorted(self.disk_segments, key=lambda disk_seg: disk_seg.x)
        # To go CCW, left and down corners go left-to-right. Vice versa for up and right corners
        for ds in disk_segments:
            if ds.disk_corner is not None:
                if ds.disk_corner.corner in ['l', 'd']:
                    disk_corners.append(ds.disk_corner)
        for ds in reversed(disk_segments):
            if ds.disk_corner is not None:
                if ds.disk_corner.corner in ['u', 'r']:
                    disk_corners.append(ds.disk_corner)
        self.disk_corners = disk_corners
        self.pos_corners = [c for c in self.disk_corners if c.pos_neg == '+']

    def is_lch(self):
        return len(self.pos_corners) == 1

    def set_lch_orientation(self):
        """Set self.lch_orientation to +1 or -1 for an LCH disk: the product of the orientations of its corners."""
        if not self.is_lch():
            raise RuntimeError("Trying to compute LCH orientation for non-LCH disk")
        orientation = 1
        for c in self.disk_corners:
            c.set_lch_orientation()
            orientation = orientation * c.lch_orientation
        self.lch_orientation = orientation
    def get_ccw_boundary(self):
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

    def get_one_handle_terms(self):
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
    def path_xs(self):
        return [ds.x for ds in self.disk_segments]

    def debug_summary(self):
        corners = [(dc.corner, dc.chord.x) for dc in self.disk_corners]
        c0s = [f"({i}, {j}; {l})" for (i, j, l) in self.get_one_handle_terms()]
        segs = " -> ".join(ds.short_str() for ds in self.disk_segments)
        return f"path_x={self.path_xs()} | segments: {segs} | corners={corners} | C0={c0s}"
