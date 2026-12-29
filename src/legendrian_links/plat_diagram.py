"""PlatDiagram: a Legendrian link in plat position, its Lagrangian resolution, and its LCH and RSFT invariants."""
from __future__ import annotations

import logging
from collections.abc import Sequence
from itertools import combinations
from typing import Any

from . import aug_choice, aug_sweep, differential_sweep, utils
from .algebra import DGA
from .disks import DiskSegmentGraph
from .front import HALF, CappingPath, Chord, LineSegment, PlatSegment
from .grid_diagrams import GridDiagram, plat_to_grid
from .lch import LCHMixin, check_aug_method
from .rsft import RSFTMixin

LOG = utils.get_logger(__name__)


class PlatDiagram(LCHMixin, RSFTMixin):
    """A Legendrian link given by a plat diagram: n_strands strands, closed by cusps (or 1-handles) at both ends,
    with the given front crossings. On construction it builds the Lagrangian resolution (line segments and chords),
    labels components and orientations, computes tb, rot and linking numbers, Maslov potentials and the rigid disks,
    and, unless lazy, the LCH and RSFT DGAs."""

    @classmethod
    def from_grid(
        cls,
        grid: Sequence[Sequence[Sequence[int]]] | None = None,
        X: list[int] | None = None,
        O: list[int] | None = None,
        one_based: bool = True,
        rows_from_bottom: bool = True,
        **kwargs: Any,
    ) -> PlatDiagram:
        """The PlatDiagram of a Legendrian link given by a grid diagram, converted to plat position by
        GridDiagram.to_plat (which checks the plat's tb and linking numbers against the grid's).

        Give the grid either as grid, a list of components, each a list of vertices (column, row) in cyclic order with
        columns from the left and rows from the top, numbered from 0 (as in GridDiagram); or as X and O, where entry
        i is the row of the X (or O) in column i, read by default as the Chongchitmate-Ng atlas and gridlink write
        them, numbered from 1 with rows from the bottom (see GridDiagram.from_xo). Other keyword arguments go to
        PlatDiagram. The grid is kept as pd.grid_diagram.

        >>> pd = PlatDiagram.from_grid(X=[5, 4, 3, 2, 1], O=[2, 1, 5, 4, 3])  # m(3_1) #1 of the atlas
        >>> pd.n_strands, pd.front_crossings
        (4, [1, 2, 0, 2, 0, 2, 1])
        >>> [(k['tb'], k['rot']) for k in pd.knots]
        [(1, 0)]
        """
        if (grid is None) == (X is None and O is None):
            raise ValueError("give either grid or X and O")
        if grid is not None:
            g = GridDiagram(grid)
        else:
            if X is None or O is None:
                raise ValueError("give both X and O")
            g = GridDiagram.from_xo(X, O, one_based=one_based, rows_from_bottom=rows_from_bottom)
        n_strands, front_crossings, _ = g.to_plat()
        pd = cls(n_strands=n_strands, front_crossings=front_crossings, **kwargs)
        pd.grid_diagram = g
        return pd

    def to_grid(self) -> GridDiagram:
        """A grid diagram of the same oriented Legendrian link: its front is the front of this plat, up to an isotopy of
        the plane that keeps it a front (grid_diagrams.plat_to_grid). Component k of the grid is component k here.

        This is not pd.grid_diagram, the grid that from_grid was given, which can have other orientations. ValueError
        for a diagram with 1-handles, and RuntimeError if the grid does not have the crossings, cusps, tb, rotation
        numbers and linking numbers of this diagram.

        >>> grid = PlatDiagram(n_strands=4, front_crossings=[1, 1, 1], lazy_disks=True).to_grid()
        >>> grid.to_xo(), grid.tb(), grid.rot()
        (([4, 3, 2, 1, 5], [1, 5, 4, 3, 2]), [1], [0])
        """
        if self.has_one_handles() or self.linking_matrix is None:
            raise ValueError("A diagram with 1-handles has no grid diagram")
        # plat_to_grid orients each component to the right on the strand that comes first in line_segments
        flips = [knot['line_segments'][0].orientation == 'l' for knot in self.knots]
        grid = plat_to_grid(self.n_strands, self.front_crossings, flips)
        if (grid.tb() != [knot['tb'] for knot in self.knots] or grid.rot() != [knot['rot'] for knot in self.knots]
                or any(grid.linking_number(a, b) != self.linking_matrix[a, b]
                       for a, b in combinations(range(self.n_components), 2))):
            raise RuntimeError("tb, rot or the linking numbers of the grid differ from those of the plat")
        return grid

    def __init__(
        self,
        n_strands: int,
        front_crossings: list[Any] | None = None,
        n_copy: int = 1,
        orientation_flips: list[bool] | None = None,
        reverse_front: bool = False,
        lazy_disks: bool = False,
        lazy_lch: bool = True,
        lazy_rsft: bool = True,
        aug_fill_na: int | None = None,
        spec_poly: bool = False,
        num_one_handle: int = 0,
        num_strands_per_handle: list[int] | None = None,
        handle_max_degree: int = 1,
        rsft_method: str = 'pda',
        rsft_algebra: str = 'commutative',
        rsft_h1_coefficients: bool = False,
        lin_only: bool = False,
        rsft_partition: list[list[int]] | None = None,
        mirror: bool = False,
    ) -> None:
        """Plat diagram of a Legendrian link in R^3, or in #^k(S^1xS^2) when num_strands_per_handle is given.
        See docs/python.md and docs/url_arguments.md for the other parameters.

        :param lazy_disks: Do not find the disks. set_lch then builds the LCH DGA of a link in R^3 by a sweep of the
            front. set_rsft, and set_lch with 1-handles, need set_disks() first.
        :param reverse_front: Reverse the order of the front crossings: the map (x, y, z) -> (-x, -y, z), a rotation
            about the z-axis that is contact isotopic to the identity, so the link is Legendrian isotopic to the
            original (not its mirror).
        :param mirror: The old name of reverse_front, kept so that old code still runs.

        :param handle_max_degree: The LCH DGA includes every internal 1-handle generator c^p_{ij;l} of degree
            <= handle_max_degree (Ekholm-Ng have infinitely many). Default 1 covers degrees 0 and 1, which is all
            augmentations need. Homology in degree d needs handle_max_degree >= d + 1.
        :param rsft_method: How set_rsft computes the RSFT differential: 'pda' (default) or 'legacy'.
        :param rsft_algebra: The algebra of the RSFT DGA: 'tensor' (T(V)), 'commutative' (PDA^com) or 'cyclic'
            (PDA^cyc). See pda.to_algebra.
        :param rsft_h1_coefficients: Give the RSFT DGA coefficients in F[H1], one variable T_j per component, using the
            base points of the LCH t_j. The grading is then Z even when rotation numbers are nonzero.
        :param lin_only: The LCH and RSFT DGAs compute only linearized homology, one complex per augmentation, and
            not bilinearized homology for pairs of augmentations. See DGA.
        :param rsft_partition: A partition of the components into sublinks for the RSFT DGA, as a list of lists of
            component indices, such as [[0, 1], [2]]. Words visit each block at most once. None (default) is the
            finest partition, each component its own block; one block gives the LCH DGA (mod 2, t = 1).
        :param num_one_handle: The number of 1-handles. The handles come from num_strands_per_handle, so this is only
            checked against its length, and may be left out.
        :raises ValueError: for a crossing outside 0 to n_strands - 2, n_copy < 1, n_copy > 1 with 1-handles, a
            num_one_handle other than the length of num_strands_per_handle, or fewer orientation_flips than components
            (extra entries are ignored)
        """
        front_crossings = list(front_crossings or [])
        self._check_arguments(n_strands, front_crossings, n_copy, num_one_handle, num_strands_per_handle or [])
        self.lch_dga: DGA | None = None
        self.lch_dgas_by_t: dict[tuple[int, ...], DGA] | None = None
        self.rsft_dga: DGA | None = None
        self.grid_diagram: GridDiagram | None = None  # set by from_grid
        self.n_strands = n_strands
        reverse_front = reverse_front or mirror
        self.front_crossings = list(reversed(front_crossings)) if reverse_front else front_crossings
        self.spec_poly = spec_poly
        self.n_copy = n_copy
        self.orientation_flips = orientation_flips
        self.lazy_disks = lazy_disks
        self.lazy_lch = lazy_lch
        self.lazy_rsft = lazy_rsft
        self.aug_fill_na = aug_fill_na
        self.lin_only = lin_only
        self.num_one_handle = num_one_handle
        self.num_strands_per_handle = num_strands_per_handle or []
        self.handle_max_degree = handle_max_degree
        self.rsft_method = rsft_method
        self.rsft_algebra = rsft_algebra
        self.rsft_h1_coefficients = rsft_h1_coefficients
        self.rsft_partition = None
        self._rsft_partition_arg = rsft_partition
        LOG.info(
            f"PlatDiagram(n_strands={n_strands}, front_crossings={front_crossings}, reverse_front={reverse_front}, "
            f"n_copy={n_copy}, lazy_disks={lazy_disks}, lazy_lch={lazy_lch}, lazy_rsft={lazy_rsft}), "
            f"aug_fill_na={aug_fill_na}, num_one_handle={num_one_handle}, "
            f"num_strands_per_handle={num_strands_per_handle}")

        if lazy_disks and ((not lazy_lch) or (not lazy_rsft)):
            raise ValueError("Cannot autocompute DGAs with lazy_disks=True")

        if n_copy > 1:
            self.front_crossings = self.copy_front_crossings(n_copy)
            self.n_strands = n_copy * self.n_strands
            self.n_copy = 1

        self._set_line_segments()
        self.max_x_left = max([ls.x_left for ls in self.line_segments])
        self.max_x_right = max([ls.x_right for ls in self.line_segments])
        self._label_line_segments()
        # wait to set crossings until the line segments have been labeled
        self._set_chords()
        self._set_knots()
        self.set_rsft_partition(self._rsft_partition_arg)
        self._set_linking_matrix()
        self.assign_local_maslov_potentials()   # rulings need the potentials but no disks
        if lazy_disks:
            LOG.debug("lazy_disks=True: skipping disks and DGAs. set_lch can still build the LCH DGA of a link in R^3")
            return
        self.set_disks()
        if not lazy_lch:
            self.set_lch()
        if not lazy_rsft:
            self.set_rsft()

    @staticmethod
    def _check_arguments(n_strands: int, front_crossings: Sequence[int], n_copy: int, num_one_handle: int,
                         num_strands_per_handle: Sequence[int]) -> None:
        """Raise ValueError for arguments of __init__ that describe no diagram, or not the one asked for."""
        for c in front_crossings:
            if not 0 <= c <= n_strands - 2:
                raise ValueError(f"Crossing {c} is out of range: a plat with {n_strands} strands has crossings 0 to "
                                 f"{n_strands - 2}")
        if num_one_handle and num_one_handle != len(num_strands_per_handle):
            raise ValueError(f"num_one_handle is {num_one_handle}, but num_strands_per_handle lists "
                             f"{len(num_strands_per_handle)} handles: {list(num_strands_per_handle)}")
        if n_copy < 1:
            raise ValueError(f"n_copy must be at least 1, not {n_copy}")
        if n_copy > 1 and any(num_strands_per_handle):
            raise ValueError("n_copy > 1 is not implemented for diagrams with 1-handles")

    def copy_front_crossings(self, n: int) -> list[int]:
        """Front crossings of the n-copy of the diagram, which has n * n_strands strands: each cusp and each crossing
        is replaced by the crossings of n parallel copies. For diagrams in R^3 only: strands through a 1-handle have no
        cusps."""
        new_front_crossings = []

        # Each left cusp creates these new crossings
        left_triangle = []
        for i in range(1, n):
            left_triangle += [i + 2*j for j in range(n-i)]
        # Each right cusp creates these new crossings
        right_triangle = list(reversed(left_triangle))
        # Each old front crossing creates these new front crossings
        crossing_block = []
        for i in range(n - 1, -1, -1):
            crossing_block += [i + j for j in range(n)]

        # Crossings for left cusps
        for i in range(self.n_strands):
            if i % 2 == 0:
                new_front_crossings += [j + n*i for j in left_triangle]

        # New crossings from old
        for c in self.front_crossings:
            new_front_crossings += [c*n + j for j in crossing_block]

        # Crossings for right cusps
        for i in range(self.n_strands):
            if i % 2 == 0:
                new_front_crossings += [j + n*i for j in right_triangle]

        LOG.info(f"Front crossings after applying {n}-copy: {new_front_crossings}")
        return new_front_crossings

    def get_line_segment_array(self) -> list[dict[str, Any]]:
        """Line segments as dicts (endpoints, component, orientation, base point), for drawing in the web app."""
        return [
            {
                'array': ls.to_array(),
                'knot_label': ls.knot_label,
                'orientation': ls.orientation,
                't_label': ls.t_label
            }
            for ls in self.line_segments]

    def _line_segments_at(self, side: str, x: int, y: float) -> list[LineSegment]:
        """Line segments whose left (side='left') or right end is at (x, y), from an index built once per list of
        line segments. The coordinates of a line segment never change after it is made."""
        cache = getattr(self, '_line_segment_index', None)
        if cache is None or cache[0] is not self.line_segments or cache[1] != len(self.line_segments):
            index: dict[str, dict[tuple[int, float], list[LineSegment]]] = {'left': {}, 'right': {}}
            for ls in self.line_segments:
                index['left'].setdefault((ls.x_left, ls.y_left), []).append(ls)
                index['right'].setdefault((ls.x_right, ls.y_right), []).append(ls)
            cache = (self.line_segments, len(self.line_segments), index)
            self._line_segment_index = cache
        return cache[2][side].get((x, y), [])

    def get_line_segment_by_right_xy(self, x: int, y: float) -> LineSegment:
        """The unique line segment whose right end is at (x, y); RuntimeError if there is not exactly one."""
        search_results = self._line_segments_at('right', x, y)
        n_results = len(search_results)
        if n_results != 1:
            raise RuntimeError(
                f'Found {n_results} in search for line segment by right_xy, rather than 1 at x,y={x},{y}. '
                f'Line segments available: {[ls.to_array() for ls in self.line_segments]}')
        return search_results[0]

    def get_line_segment_by_left_xy(self, x: int, y: float) -> LineSegment:
        """The unique line segment whose left end is at (x, y); RuntimeError if there is not exactly one."""
        search_results = self._line_segments_at('left', x, y)
        n_results = len(search_results)
        if n_results != 1:
            raise RuntimeError(
                f'Found {n_results} in search for line segment by left_xy, rather than 1 at x,y={x},{y}. '
                f'Line segments available: {[ls.to_array() for ls in self.line_segments]}')
        return search_results[0]

    # --- One-handle helper: boundary y-orders and reversed partner mapping ---
    def _get_handle_boundary_ys(self, handle_idx: int) -> tuple[list[float], list[float]]:
        """y values of the strands of 1-handle handle_idx at the left end (x = 0) and at the right end, each sorted."""
        if not hasattr(self, "_handle_boundary_ys"):
            self._handle_boundary_ys: dict[int, tuple[list[float], list[float]]] = {}
        if handle_idx in self._handle_boundary_ys:
            return self._handle_boundary_ys[handle_idx]
        left_ys = sorted({
            ls.y_left for ls in self.line_segments
            if ls.one_handle_index == handle_idx and ls.x_left == 0
        })
        right_ys = sorted({
            ls.y_left for ls in self.line_segments
            if ls.one_handle_index == handle_idx and ls.x_left == self.max_x_left
        })
        self._handle_boundary_ys[handle_idx] = (left_ys, right_ys)
        return left_ys, right_ys

    def _one_handle_partner_y(self, handle_idx: int, y: float, from_side: str) -> float:
        """Where the strand at height y on one side of a 1-handle comes out on the other side. The order is reversed:
        the i-th strand from the top on one side is the i-th from the bottom on the other."""
        # from_side: "left" means mapping from x=0 -> x=max; "right" means from x=max -> x=0
        left_ys, right_ys = self._get_handle_boundary_ys(handle_idx)
        if from_side == "right":
            idx = right_ys.index(y)
            return left_ys[-1 - idx]
        idx = left_ys.index(y)
        return right_ys[-1 - idx]

    def get_next_line_segment(self, ls: LineSegment, reverse: bool = False) -> LineSegment:
        """The line segment after ls along its component, following its orientation (or against it if reverse)."""
        orientation = ls.orientation
        if orientation is None:
            raise RuntimeError(f"Line segment {ls} has no orientation yet")
        if reverse:
            orientation = 'l' if orientation == 'r' else 'r'
        return self._next_line_segment_and_orientation(ls, orientation)[0]

    def _next_line_segment_and_orientation(self, ls: LineSegment, orientation: str) -> tuple[LineSegment, str]:
        """The line segment after ls when traveling in direction orientation, and the direction of travel there,
        which reverses at a cusp."""
        # One handle teleports (reversed strand pairing)
        if ls.one_handle_index is not None:
            h = ls.one_handle_index
            if orientation == 'r' and ls.x_left == self.max_x_left:
                partner_y = self._one_handle_partner_y(h, ls.y_left, from_side="right")
                next_ls = next(seg for seg in self.line_segments
                           if seg.one_handle_index == h and seg.x_left == 0 and seg.y_left == partner_y)
                return next_ls, 'r'
            if orientation == 'l' and ls.x_left == 0:
                partner_y = self._one_handle_partner_y(h, ls.y_left, from_side="left")
                next_ls = next(seg for seg in self.line_segments
                           if seg.one_handle_index == h and seg.x_left == self.max_x_left
                           and seg.y_left == partner_y)
                return next_ls, 'l'

        if orientation == 'r':
            if ls.x_left == self.max_x_left:
                if ls.y_left > ls.y_right:
                    return self.get_line_segment_by_left_xy(x=ls.x_left, y=ls.y_left - 1), 'l'
                return self.get_line_segment_by_left_xy(x=ls.x_left, y=ls.y_left + 1), 'l'
            return self.get_line_segment_by_left_xy(x=ls.x_right, y=ls.y_right), 'r'
        if ls.x_left == 0:
            if ls.y_left > ls.y_right:
                return self.get_line_segment_by_right_xy(x=ls.x_right, y=ls.y_right + 1), 'r'
            return self.get_line_segment_by_right_xy(x=ls.x_right, y=ls.y_right - 1), 'r'
        return self.get_line_segment_by_right_xy(x=ls.x_left, y=ls.y_left), 'l'

    def _cusp_direction(self, line_segment: LineSegment) -> str | None:
        """If line_segment runs into a cusp (a closing column strand, not on a 1-handle, traveling toward the edge of
        the diagram), return 'up' or 'down' according to whether the strand continues above or below it after the
        cusp. Otherwise return None."""
        if line_segment.one_handle_index is not None:
            return None
        if line_segment.x_left == 0 and line_segment.orientation == 'l':
            y, next_y = line_segment.y_right, self.get_next_line_segment(line_segment).y_right
        elif line_segment.x_left == self.max_x_left and line_segment.orientation == 'r':
            y, next_y = line_segment.y_left, self.get_next_line_segment(line_segment).y_left
        else:
            return None
        return 'up' if next_y < y else 'down' if next_y > y else None

    def line_segment_is_incoming_to_left_up_cusp(self, line_segment: LineSegment) -> bool:
        """Whether the segment starts at the left edge and runs into a left cusp from below."""
        return line_segment.x_left == 0 and self._cusp_direction(line_segment) == 'up'

    def line_segment_is_incoming_to_left_down_cusp(self, line_segment: LineSegment) -> bool:
        """Whether the segment starts at the left edge and runs into a left cusp from above."""
        return line_segment.x_left == 0 and self._cusp_direction(line_segment) == 'down'

    def line_segment_is_incoming_to_right_up_cusp(self, line_segment: LineSegment) -> bool:
        """Whether the segment is in the last column and runs into a right cusp from below."""
        return line_segment.x_left == self.max_x_left and self._cusp_direction(line_segment) == 'up'

    def line_segment_is_incoming_to_right_down_cusp(self, line_segment: LineSegment) -> bool:
        """Whether the segment is in the last column and runs into a right cusp from above."""
        return line_segment.x_left == self.max_x_left and self._cusp_direction(line_segment) == 'down'

    def get_capping_path(self, start_chord: Chord, end_chord: Chord) -> CappingPath:
        """The capping path from start_chord to end_chord; RuntimeError if there is not exactly one."""
        search_results = [p for p in self.capping_paths if p.start_chord == start_chord and p.end_chord == end_chord]
        n_results = len(search_results)
        if n_results != 1:
            raise RuntimeError(f"Found {n_results} possible capping paths for"
                               f"start_chord={start_chord} and"
                               f"end_chord={end_chord}")
        return search_results[0]

    def get_chord_from_x(self, x: int) -> Chord:
        """The chord in column x; ValueError if there is not exactly one."""
        search_results = [c for c in self.chords if c.x == x]
        if len(search_results) != 1:
            raise ValueError(f"{len(search_results)} possible chords found with x={x}")
        return search_results[0]

    def ruling_polynomial(self, rho: int = 0, maslov_shifts: Sequence[int] | None = None) -> dict[int, int] | None:
        """rho-graded ruling polynomial, {exponent of z: number of rulings}; None when rho does not divide 2 r(L).
        See rulings.ruling_polynomial."""
        from .rulings import ruling_polynomial
        return ruling_polynomial(self, rho=rho, maslov_shifts=maslov_shifts)

    def set_disks(self) -> None:
        """Find composable pairs of chords and all rigid disks (via the graph of disk segments). Gradings come from
        the Maslov potentials (assign_local_maslov_potentials), not from here."""
        self._set_composable_pairs()
        # Capping paths are not built here: only rsft_capping_path_grading, a cross-check for the tests, needs them.
        self._set_plat_segments()
        self._set_disk_graph()
        self._set_disks()

    def set_disks_and_gradings(self) -> None:
        """The old name of set_disks, from when it also built the capping paths whose rotation numbers gave the
        gradings. Kept so that old code still runs."""
        self.set_disks()

    def set_lch(
        self,
        lazy_augs: bool = False,
        lazy_bilin: bool = False,
        coeff_mod: int = 2,
        t_values: tuple[int, ...] | str | None = None,
        aug_method: str = 'solver',
        max_terms: int = differential_sweep.MAX_TERMS,
    ) -> None:
        """Build self.lch_dga. The steps are in lch.py. self.lch_dga and self.lch_dgas_by_t change only when all the
        DGAs are built, so they stay as they were when this raises.

        The differential comes from the disks. If they have not been found (lazy_disks=True), it comes from one sweep of
        the front (differential_sweep.py), which gives the same DGA and is much faster on large plats. That needs a link
        in R^3: with 1-handles and no disks this raises ValueError.

        :param t_values: Values of the t_j in augmentations: None for every t_j = -1, a tuple with one value per
            component, or 'all' to also find the augmentations at every choice of units (self.lch_dgas_by_t and
            self.lch_n_augs_by_t), as for links, where augmentations need not send each t_j to -1.
        :param aug_method: 'solver' solves the equations of the DGA (polynomials.zero_set), unless the front has no
            graded normal ruling and so no augmentation. 'sweep' lists every
            augmentation by one sweep of the front (aug_sweep.py), in another order. It needs a link in R^3 with every
            rotation number 0, as this DGA is graded over Z, and a prime coeff_mod, and otherwise raises ValueError.
            With lazy_augs the DGA remembers the choice. The limits of the sweep are arguments of set_augmentations,
            so for a list over a limit use lazy_augs=True and then self.lch_dga.set_augmentations(max_rows=...).
            'auto' counts the normal rulings of the front when the augmentations are first asked for (aug_choice.py).
            It uses no search when there is no ruling, the sweep for at most aug_choice.MAX_LISTED augmentations over
            all units t_j, and otherwise the solver, also for every diagram that the sweep refuses. When the solver is
            chosen because there are too many, use lazy_augs=True and then
            self.lch_dga.set_augmentations(decompress=False), as with 'solver'.
        :param max_terms: The most terms of the differential that the sweep of the front holds at once
            (differential_sweep.differential_words). Over it this raises SweepLimitError. Not used with the disks.
        """
        check_aug_method(aug_method)
        # With 1-handles the internal generators c^p are kept up to degree handle_max_degree. Augmentations only see
        # degrees 0 and 1, so they need handle_max_degree >= 1, and the (bi)linearized polynomials are cut off at
        # degree handle_max_degree - 1, the last degree whose homology the truncation leaves right.
        # The sweep refuses 1-handles by itself.
        if self.has_one_handles() and not lazy_augs and self.handle_max_degree < 1 and aug_method != 'sweep':
            raise ValueError(f"Augmentations with 1-handles need handle_max_degree >= 1, not {self.handle_max_degree}")
        # aug_method='sweep' refuses every diagram with 1-handles, so finding the disks would not help it
        if aug_method != 'sweep':
            self._check_differential_source()
        self._set_lch_grading_mod()
        self._set_t_variables()
        self._set_lch_generators()
        self._set_handle_generators()
        self._set_lch_dga(lazy_augs=lazy_augs, lazy_bilin=lazy_bilin, coeff_mod=coeff_mod, t_values=t_values,
                          aug_method=aug_method, max_terms=max_terms)

    def _sweep_source(self, p: int, grading_mod: int, t_values: Sequence[int],
                      maslov_shifts: Sequence[int] | None) -> aug_sweep.SweepSource:
        """The sweep as the source of the augmentations of an LCH DGA of this diagram (lch.py). It is here because
        aug_sweep imports rulings, which imports lch. ValueError for what the sweep refuses (aug_sweep.plat_front)."""
        return aug_sweep.plat_source(self, aug_sweep.plat_front(self, p, grading_mod, t_values, maslov_shifts))

    def _ruling_shortcuts(self, p: int, grading_mod: int, t_choices: Sequence[tuple[int, ...]],
                          maslov_shifts: Sequence[int] | None,
                          aug_method: str) -> dict[tuple[int, ...], aug_choice.RulingShortcut]:
        """What the rulings of this diagram tell its LCH DGA at each choice of units before the solver searches
        (aug_choice.py). None of them for aug_method='sweep'. It is here for the same reason as _sweep_source."""
        if aug_method == 'sweep':
            return {}
        return aug_choice.ruling_shortcuts(self, p, grading_mod, t_choices, maslov_shifts, auto=aug_method == 'auto')

    def set_rsft(
        self,
        lazy_augs: bool = False,
        lazy_bilin: bool = False,
        method: str | None = None,
        rsft_algebra: str | None = None,
        h1_coefficients: bool | None = None,
        partition: list[list[int]] | str | None = 'default',
    ) -> None:
        """Build self.rsft_dga. The steps are in rsft.py. Arguments left as None take the values given to __init__.
        NotImplementedError for a diagram with 1-handles, where RSFT is not defined (see rsft.RSFT_ONE_HANDLES_MESSAGE).

        :param method: 'pda' (inscription into planar diagrams, pda.py) or 'legacy' (the original disk extensions).
        :param rsft_algebra: 'tensor', 'commutative' or 'cyclic'.
        :param h1_coefficients: Use F[H1] coefficients, one T_j per component.
        :param partition: A partition of the components (see rsft_partition of __init__); None for the finest. Left
            out, it keeps the current one.
        """
        self._check_rsft_is_defined()
        if isinstance(partition, str):
            if partition != 'default':
                raise ValueError("partition must be a list of lists of components, None or 'default', "
                                 f"not {partition!r}")
        else:
            self.set_rsft_partition(partition)
        method = method or self.rsft_method
        rsft_algebra = rsft_algebra or self.rsft_algebra
        h1_coefficients = self.rsft_h1_coefficients if h1_coefficients is None else h1_coefficients
        self._set_rsft_grading_mod(h1_coefficients=h1_coefficients)
        if self.spec_poly and self.rsft_grading_mod:
            raise ValueError("spec_poly needs a Z-graded RSFT DGA, but the rotation numbers "
                             f"{', '.join(str(knot['rot']) for knot in self.knots)} grade it mod "
                             f"{self.rsft_grading_mod}. Leave spec_poly out, or use rsft_h1_coefficients, which gives "
                             "it a Z-grading")
        if not getattr(self, 'composable_admissible_words', None):
            self._set_composable_admissible_words()
        self._set_rsft_generators()
        self._set_rsft_dga(lazy_augs=lazy_augs, lazy_bilin=lazy_bilin, method=method, rsft_algebra=rsft_algebra,
                           h1_coefficients=h1_coefficients)

    # Here is where we resolve the front diagram into a lagrangian projection, and in doing so
    # we create an extra crossing at the right cusp then close.
    def _set_line_segments(self) -> None:
        """Build self.line_segments, the Lagrangian resolution of the front: the closing columns, then one column per
        crossing (front crossings, the half twists of the 1-handles, and one crossing for each right cusp)."""
        lines = []

        def add_handle_segments(x: int) -> None:
            """The straight segments of the 1-handle strands at column x, each marked with its handle."""
            offset = 0
            for handle_idx, n in enumerate(self.num_strands_per_handle):
                for y in range(offset, offset + n):
                    ls = LineSegment(x_left=x, y_left=y, x_right=x+1, y_right=y)
                    ls.one_handle_index = handle_idx
                    lines.append(ls)
                offset += n

        # Right cusps generate a crossing when converting to lagrangian projection
        lag_crossings_from_right_cusps = [
            i + sum(self.num_strands_per_handle)
            for i in range(self.n_strands - sum(self.num_strands_per_handle))
            if i % 2 == 0
        ]

        # One handles generate half twists when converting to lagrangian projection
        lag_crossings_from_one_handles: list[int] = []
        offset = 0
        for n in self.num_strands_per_handle:
            # Reversed triangular pattern within the handle block
            if n > 1:
                for start in range(n - 2, -1, -1):
                    lag_crossings_from_one_handles.extend(offset + j for j in range(start, n - 1))
            offset += n

        lag_crossings = self.front_crossings + lag_crossings_from_one_handles + lag_crossings_from_right_cusps

        # --- Identify one handle and plat closure y-values ---
        n_one_handle_strands = sum(self.num_strands_per_handle)
        plat_ys = list(range(n_one_handle_strands, self.n_strands))

        # --- LEFT closing part ---
        x = 0
        add_handle_segments(x)
        # Plat closure: paired up adjacent remaining strands with cusps
        if len(plat_ys) % 2 != 0:
            raise ValueError("Number of plat closure strands must be even for proper plat closure.")
        for i in range(0, len(plat_ys), 2):
            y1 = plat_ys[i]
            y2 = plat_ys[i+1]
            lines.append(LineSegment(x_left=x, y_left=y1 + .5, x_right=x+1, y_right=y1))
            lines.append(LineSegment(x_left=x, y_left=y2 - .5, x_right=x+1, y_right=y2))

        # --- Segments at x values where there are crossings ---
        for fcy in lag_crossings:
            x += 1
            for s in range(self.n_strands):
                if s == fcy:
                    lines.append(LineSegment(x_left=x, y_left=s, x_right=x + 1, y_right=s + 1))
                elif s == fcy + 1:
                    lines.append(LineSegment(x_left=x, y_left=s, x_right=x + 1, y_right=s - 1))
                else:
                    lines.append(LineSegment(x_left=x, y_left=s, x_right=x + 1, y_right=s))

        # --- RIGHT closing part ---
        x += 1
        add_handle_segments(x)
        # Plat closure: paired up with cusps
        for i in range(0, len(plat_ys), 2):
            y1 = plat_ys[i]
            y2 = plat_ys[i+1]
            lines.append(LineSegment(x_left=x, y_left=y1, x_right=x+1, y_right=y1 + .5))
            lines.append(LineSegment(x_left=x, y_left=y2, x_right=x+1, y_right=y2 - .5))
        self.line_segments = lines

    def _label_line_segments(self) -> None:
        """Walk each component, giving its line segments a knot_label and an orientation (left to right at the start
        unless orientation_flips says otherwise), and put the base point (t_label) on its first line segment."""
        knot_label = 0
        while True:
            unlabeled_line_segments = [ls for ls in self.line_segments if ls.knot_label is None]
            n_unlabeled_line_segments = len(unlabeled_line_segments)
            if n_unlabeled_line_segments == 0:
                break
            initial_ls = unlabeled_line_segments[0]
            initial_ls.set_knot_label(knot_label)
            left_right = 'r'
            # A list that is too short is reported below, once the components are counted
            if self.orientation_flips is not None and any(self.orientation_flips[knot_label:knot_label + 1]):
                left_right = 'l'
            initial_ls.set_orientation(left_right)
            ls = self._label_next_line_segment(initial_ls)
            while ls != initial_ls:
                ls = self._label_next_line_segment(ls)
            LOG.debug(f"Finished component {knot_label}")
            knot_label += 1
        self.n_components = len({ls.knot_label for ls in self.line_segments})
        if self.orientation_flips is not None and len(self.orientation_flips) < self.n_components:
            raise ValueError(f"orientation_flips needs one entry per component ({self.n_components}), not "
                             f"{len(self.orientation_flips)}")
        # add a t label to exactly one line segment in each component of the link
        for knot_label in range(self.n_components):
            knot = [ls for ls in self.line_segments if ls.knot_label == knot_label]
            knot[0].toggle_t_label()

    def _label_next_line_segment(self, ls: LineSegment) -> LineSegment:
        if ls not in self.line_segments:
            LOG.error('line_segment does not belong to PlatDiagram instance')
            raise ValueError('line_segment does not belong to PlatDiagram instance')
        if ls.orientation is None:
            LOG.error('Cannot find next line segment if it is not orientated')
            raise ValueError('Cannot find next line segment if it is not orientated')
        if ls.knot_label is None:
            LOG.error('Cannot find knot_label for line_segment')
            raise ValueError('Cannot find knot_label for line_segment')
        next_ls, orientation = self._next_line_segment_and_orientation(ls, ls.orientation)
        next_ls.set_orientation(orientation)
        next_ls.set_knot_label(ls.knot_label)
        return next_ls

    def _set_chords(self) -> None:
        """Build self.chords, one Chord for each crossing of the Lagrangian resolution."""
        chords = []
        for x in range(self.max_x_left):
            x_segments = [ls for ls in self.line_segments if ls.x_left == x]
            for y in range(self.n_strands - 1):
                if x == 0:
                    top_left_ls = next(ls for ls in x_segments if ls.y_right == y)
                    bottom_left_ls = next(ls for ls in x_segments if ls.y_right == y + 1)
                else:
                    top_left_ls = next(ls for ls in x_segments if ls.y_left == y)
                    bottom_left_ls = next(ls for ls in x_segments if ls.y_left == y + 1)
                are_crossing = (top_left_ls.y_right == y + 1) and (bottom_left_ls.y_right == y)
                if are_crossing:
                    chords.append(Chord(top_line_segment=top_left_ls, bottom_line_segment=bottom_left_ls))
        self.chords = chords

    def has_one_handles(self) -> bool:
        """Does any strand pass through a 1-handle?"""
        return sum(self.num_strands_per_handle) > 0

    def _set_knots(self) -> None:
        """Build self.knots, one dict per component with its line segments, tb (the writhe of its self crossings) and
        rot (from its cusps). With 1-handles tb and rot are None, since they are only defined for null-homologous
        components."""
        knot_labels = sorted({ls.knot_label for ls in self.line_segments if ls.knot_label is not None})
        knots: list[dict[str, Any]] = []
        for kl in knot_labels:
            knot_line_segments = [ls for ls in self.line_segments if ls.knot_label == kl]
            # With one handles, tb and rot are only defined for null-homologous components, and the
            # writhe of the Lagrangian projection picks up the half twist crossings. Suppress them.
            if self.has_one_handles():
                knots.append({
                    'line_segments': knot_line_segments,
                    'tb': None,
                    'rot': None
                })
                continue
            # compute tb as writhe in the Lagrangian projection
            self_chords = [c for c in self.chords
                           if c.top_line_segment.knot_label == kl and c.bottom_line_segment.knot_label == kl]
            tb = sum([c.sign for c in self_chords])
            knots.append({
                'line_segments': knot_line_segments,
                'tb': tb,
                'rot': self._cusp_rotation_number(knot_line_segments)
            })

        self.knots = knots
        self.link_is_connected = len(self.knots) == 1

    def _cusp_rotation_number(self, knot_line_segments: list[LineSegment]) -> int:
        """Half the signed count of the cusps a component meets: (down cusps - up cusps) / 2, read along its
        orientation (Gompf, Ann. of Math. 148 (1998), standard form). Strands through 1-handles add no cusps."""
        rot = 0
        for ls in knot_line_segments:
            if self.line_segment_is_incoming_to_left_down_cusp(ls):
                rot += 1
            if self.line_segment_is_incoming_to_right_up_cusp(ls):
                rot += 1
            if self.line_segment_is_incoming_to_left_up_cusp(ls):
                rot -= 1
            if self.line_segment_is_incoming_to_right_down_cusp(ls):
                rot -= 1
        return rot // 2

    def rotation_number_with_handles(self, knot_label: int) -> int:
        """Gompf's rotation number of a component, also when it passes through 1-handles, where knots[k]['rot'] is
        None. For a diagram with 1-handles, rot = 0 on every component means the Maslov potentials are single-valued,
        so the DGA is Z-graded and c_1 of the surgered 4-manifold vanishes (Gompf, Prop. 2.3)."""
        return self._cusp_rotation_number(self.knots[knot_label]['line_segments'])

    def _set_linking_matrix(self) -> None:
        """Build self.linking_matrix[(i, j)], half the signed count of crossings between components i and j (None with
        1-handles)."""
        # Linking numbers are only defined for null-homologous components when there are one handles.
        if self.has_one_handles():
            self.linking_matrix = None
            return
        output = {}
        for k_1 in range(len(self.knots)):
            for k_2 in range(len(self.knots)):
                output[(k_1, k_2)] = 0
        for c in self.chords:
            if not c.is_pure():
                start = c.bottom_line_segment.knot_label
                end = c.top_line_segment.knot_label
                assert start is not None and end is not None  # labelled by _label_line_segments
                output[(start, end)] += HALF * c.sign
                output[(end, start)] += HALF * c.sign
        self.linking_matrix = output

    @utils.log_start_stop
    def _set_composable_pairs(self) -> None:
        self.composable_pairs = [
            (chord_1, chord_2) for chord_1 in self.chords for chord_2 in self.chords
            if chord_1.is_composable_with(chord_2)
        ]

    def assign_local_maslov_potentials(self) -> None:
        """
        Assign Maslov potentials to all line segments in each knot component.
        Start at the t-labeled segment (potential 0, or maslov_mismatch, see below), propagate using
        get_next_line_segment.
        At each segment, increment or decrement the potential according to cusp logic.
        self.knots[knot_label]['maslov_mismatch'] is how far the potential is off on returning to the start, which is
        -2 rot when rot is defined. The potential jumps by this amount at the component's base point, which is the
        right end (x = 1) of its t-labeled segment (see _set_t_variables). The t-labeled segment is in column 0, so the
        base point is never at a crossing or in a 1-handle, and the potential is the same at both ends of a 1-handle.
        """
        for knot_label in range(self.n_components):
            knot = [ls for ls in self.line_segments if ls.knot_label == knot_label]
            start = next(ls for ls in knot if ls.t_label)
            current = start
            current.maslov_potential = 0
            LOG.debug(f"[Maslov] Start knot {knot_label} at segment {current.to_array()} "
                      f"(t_label={current.t_label}), set potential = 0")
            visited = set()
            while True:
                visited.add(current)
                next_ls = self.get_next_line_segment(current)
                # Start with the current potential
                next_potential = current.maslov_potential
                assert next_potential is not None  # set when the walk reached this segment
                # Apply cusp rules, right cusp rules are backwards as the resolution turns
                # down cusps into up cusps via an extra crossing
                if self.line_segment_is_incoming_to_left_down_cusp(current):
                    next_potential -= 1
                if self.line_segment_is_incoming_to_right_up_cusp(current):
                    next_potential -= 1
                if self.line_segment_is_incoming_to_left_up_cusp(current):
                    next_potential += 1
                if self.line_segment_is_incoming_to_right_down_cusp(current):
                    next_potential += 1
                if next_ls in visited:
                    assert next_ls.maslov_potential is not None and start.maslov_potential is not None
                    mismatch = next_potential - next_ls.maslov_potential
                    self.knots[knot_label]['maslov_mismatch'] = mismatch
                    # The walk started at the left end of the t-labeled segment when it is oriented left to right.
                    # Move the jump to its right end, the base point.
                    if start.orientation == 'r':
                        start.maslov_potential += mismatch
                    LOG.debug(f"[Maslov] Finished knot {knot_label} loop at segment {next_ls.to_array()}, "
                             f"mismatch {mismatch}")
                    break  # Finished the loop
                next_ls.maslov_potential = next_potential
                current = next_ls
        self._normalize_maslov_parity()

    def _normalize_maslov_parity(self) -> None:
        """Shift each component's Maslov potential by 1 if needed so that its parity matches the orientation: even on
        strands oriented left to right, odd on strands oriented right to left. The crossing signs (Etnyre-Ng, Fig. 4)
        are read from orientations while the Leibniz signs use gradings, so d^2 = 0 over Z needs the two to agree.
        On 1-handle strands this is also the parity Ekholm-Ng require (arXiv:1307.8436, 2.4.B and Remark 2.6), which
        the signs sigma_i = (-1)^{m(i)} in d(c^0_{ij}) depend on.

        parity(m) + [orientation is 'l'] is constant along a component: a cusp changes both by one, and crossings
        and 1-handles change neither. So shifting a whole component by 1 fixes the parity of all its strands.
        This only changes gradings of generators between different components, which are a choice anyway."""
        for knot_label, knot in enumerate(self.knots):
            # 0 when the potential already has the required parity, 1 when the component needs a shift
            parity_errors = {(ls.maslov_potential + (ls.orientation == 'l')) % 2 for ls in knot['line_segments']}
            if len(parity_errors) != 1:
                raise RuntimeError(f"Inconsistent Maslov parity on component {knot_label}")
            if parity_errors.pop() == 1:
                for ls in knot['line_segments']:
                    ls.maslov_potential += 1

    def _ensure_capping_paths(self) -> None:
        """Build the capping paths if they have not been built yet. Only rsft_capping_path_grading needs them, which
        the tests use to cross-check the gradings from Maslov potentials (rsft_word_grading)."""
        if hasattr(self, "capping_paths") and isinstance(self.capping_paths, list) and len(self.capping_paths) > 0:
            return
        LOG.debug("[Capping] ensuring capping paths (lazy build)")
        self._set_capping_paths()

    @utils.log_start_stop
    def _set_capping_paths(self) -> None:
        """Build self.capping_paths, one for each composable pair of chords: the path along the component from the
        top of the first chord to the bottom of the second."""
        self.capping_paths = []
        for start_chord, end_chord in self.composable_pairs:
            start_segment = start_chord.top_line_segment
            end_segment = end_chord.bottom_line_segment
            capping_path_segments = [start_segment]
            path_is_t_labeled = False
            while capping_path_segments[-1] != end_segment:
                next_segment = self.get_next_line_segment(capping_path_segments[-1])
                if next_segment.t_label:
                    path_is_t_labeled = True
                capping_path_segments.append(next_segment)
            self.capping_paths.append(
                CappingPath(
                    start_chord=start_chord,
                    end_chord=end_chord,
                    line_segments=capping_path_segments,
                    t_label=path_is_t_labeled
                )
            )

    @utils.log_start_stop
    def _set_plat_segments(self) -> None:
        """Build self.plat_segments, one PlatSegment per column."""
        max_left_x = max([ls.x_left for ls in self.line_segments])
        plat_segments = []
        for x in range(max_left_x + 1):
            left_x_segments = [ls for ls in self.line_segments if ls.x_left == x]
            left_close = x == 0
            right_close = x == max_left_x
            chords = [c for c in self.chords
                      if c.bottom_line_segment in left_x_segments or c.top_line_segment in left_x_segments]
            if len(chords) > 1:
                raise ValueError('More than 1 chord at a plat segment')
            chord = chords[0] if len(chords) == 1 else None
            ps = PlatSegment(left_x_segments, chord = chord, left_close=left_close, right_close=right_close)
            plat_segments.append(ps)
        self.plat_segments = plat_segments

    @utils.log_start_stop
    def _set_disk_graph(self) -> None:
        """Build the graph whose vertices are the disk segments of every column and whose edges join segments that fit
        together."""
        disk_graph = DiskSegmentGraph(n_segments=len(self.plat_segments))
        for x in range(len(self.plat_segments)):
            segment = self.plat_segments[x]
            disk_segments = segment.get_disk_segments()
            for d in disk_segments:
                disk_graph.add_vertex(d)
        disk_graph.compute_edges()
        self.disk_graph = disk_graph

    @utils.log_start_stop
    def _set_disks(self) -> None:
        """Set self.disks, the paths through the disk graph from an initial to a terminal segment."""
        self.disks = self.disk_graph.compute_disks()
        LOG.info(f"Found {len(self.disks)} rigid holomorphic disks")
        if LOG.isEnabledFor(logging.DEBUG):
            for k, d in enumerate(self.disks):
                LOG.debug(f"[Disk {k}] {d.debug_summary()}")
