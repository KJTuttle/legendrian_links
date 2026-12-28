"""Grid (Cromwell) diagrams of Legendrian links and their conversion to plat diagrams.

A grid diagram is given by its components, each a cyclic list of vertices (column, row). Columns are numbered from
the left and rows from the top, both starting at 0. Consecutive vertices of a component alternate between sharing a
row and sharing a column, and every row and every column of the grid holds exactly two vertices. At every crossing the
vertical segment passes over the horizontal one.

Legendrian front. Rotating the grid 45 degrees counterclockwise and smoothing turns the grid into the front of a
Legendrian link of the same topological type:

- front x = column + row, front z = column - row (rows counted from the top), up to scale and translation;
- horizontal segments get slope +1 and vertical segments slope -1, so in the front the vertical segment has the smaller
  slope and is the strand in front, which agrees with "vertical over horizontal";
- northwest corners become left cusps, southeast corners become right cusps, and the other corners are smoothed.

This is the convention under which the tb pairs of the Chongchitmate-Ng atlas of two-component Legendrian links are
reproduced (see tests/test_atlas_links.py).

Plat position. The front is swept from left to right into a list of events (cusps and crossings). Cusps are first
slid left (left cusps) and right (right cusps) past events they do not touch, a planar isotopy (simplify_events).
Then every left cusp is moved to the far left, where all the left cusps wait stacked below the strands, and every
right cusp to the far right, below the waiting cusps, by Legendrian Reidemeister II moves: a cusp moves past a strand
by adding two crossings. In front_crossings, strand 0 is the top strand (largest z) and crossing i swaps strands i
and i + 1, as in PlatDiagram. to_plat checks the plat's tb and linking numbers against the grid's and raises if they
differ.

From a plat to a grid. plat_to_grid is the converse: a grid whose front is the front of a plat, up to an isotopy of the
plane that keeps it a front, so without any Reidemeister move. PlatSweep says how the grid is laid out.
"""
from __future__ import annotations

from collections import Counter
from collections.abc import Sequence
from fractions import Fraction
from typing import Any, Literal, NamedTuple


class GridDiagram:
    """A grid diagram, with its segments and crossings, the classical invariants read off it (tb, rot, linking
    numbers) and its conversion to a plat (to_plat)."""

    def __init__(self, components: Sequence[Sequence[Sequence[int]]]) -> None:
        """:param components: list of components, each a list of vertices (column, row) in cyclic order."""
        self.components = [[tuple(v) for v in comp] for comp in components]
        self._check()
        self.size = 1 + max(max(c for c, _ in comp) for comp in self.components)
        self._set_segments()
        self._set_crossings()

    @classmethod
    def from_xo(cls, X: list[int], O: list[int], one_based: bool = True, rows_from_bottom: bool = True) -> GridDiagram:
        """The grid diagram with X's at (i, X[i]) and O's at (i, O[i]): entry i of X (or O) is the row of the X (or
        O) in column i. The defaults read X and O the way the Chongchitmate-Ng atlas and gridlink write them: columns
        and rows numbered from 1, columns from the left and rows from the bottom. Each component is oriented from X
        to O along columns and from O to X along rows, and the components are listed in order of their leftmost
        column.

        >>> GridDiagram.from_xo([1, 2], [2, 1]).components
        [[(0, 1), (0, 0), (1, 0), (1, 1)]]
        """
        X, O = [int(x) for x in X], [int(o) for o in O]
        n = len(X)
        base = 1 if one_based else 0
        if len(O) != n:
            raise ValueError(f"X has {n} {'entry' if n == 1 else 'entries'} and O has {len(O)}")
        for name, perm in (('X', X), ('O', O)):
            if sorted(perm) != list(range(base, base + n)):
                raise ValueError(f"{name} must list each row {base}, ..., {base + n - 1} once")
        if any(x == o for x, o in zip(X, O, strict=True)):
            raise ValueError("a column has its X and O in the same row")

        def row(v: int) -> int:
            v -= base
            return n - 1 - v if rows_from_bottom else v

        column_of_x = {row(X[c]): c for c in range(n)}
        components = []
        seen = set()
        for start in range(n):
            if start in seen:
                continue
            comp = []
            c = start
            while c not in seen:
                seen.add(c)
                comp += [(c, row(X[c])), (c, row(O[c]))]
                c = column_of_x[row(O[c])]
            components.append(comp)
        return cls(components)

    def to_xo(self, one_based: bool = True, rows_from_bottom: bool = True) -> tuple[list[int], list[int]]:
        """(X, O) in the form from_xo reads, using the orientation of each component along its list of vertices:
        along a column the component goes from its X to its O. Orienting a component the other way swaps its X's and
        O's."""
        n = self.size
        X: list[Any] = [None] * n
        O: list[Any] = [None] * n
        base = 1 if one_based else 0
        for comp in self.components:
            for i, (c, r) in enumerate(comp):
                c2, r2 = comp[(i + 1) % len(comp)]
                if c == c2:
                    X[c], O[c] = r, r2

        def label(r: int) -> int:
            return (n - 1 - r if rows_from_bottom else r) + base
        return [label(r) for r in X], [label(r) for r in O]

    # ---- construction and checks ----

    def _check(self) -> None:
        cols: Counter[int] = Counter()
        rows: Counter[int] = Counter()
        for k, comp in enumerate(self.components):
            if len(comp) < 4 or len(comp) % 2:
                raise ValueError(f"component {k} needs an even number (>= 4) of vertices")
            for i, (c, r) in enumerate(comp):
                cols[c] += 1
                rows[r] += 1
                c2, r2 = comp[(i + 1) % len(comp)]
                if (c == c2) == (r == r2):
                    raise ValueError(f"component {k}: {(c, r)} -> {(c2, r2)} is not a horizontal or vertical step")
            # steps alternate between horizontal and vertical
            kinds = [comp[i][1] == comp[(i + 1) % len(comp)][1] for i in range(len(comp))]
            if any(kinds[i] == kinds[(i + 1) % len(kinds)] for i in range(len(kinds))):
                raise ValueError(f"component {k}: steps do not alternate between horizontal and vertical")
        n = len(cols)
        if sorted(cols) != list(range(n)) or sorted(rows) != list(range(n)):
            raise ValueError("columns and rows must be 0, ..., n-1 with none empty")
        bad = [("column", c) for c, m in cols.items() if m != 2] + [("row", r) for r, m in rows.items() if m != 2]
        if bad:
            raise ValueError(f"every row and column needs exactly two vertices: {bad}")

    def _set_segments(self) -> None:
        """self.segments: list of dicts with keys comp, kind ('h' or 'v'), start, end (vertices in traversal order)."""
        self.segments: list[dict[str, Any]] = []
        for k, comp in enumerate(self.components):
            for i, v in enumerate(comp):
                w = comp[(i + 1) % len(comp)]
                kind = 'h' if v[1] == w[1] else 'v'
                self.segments.append({'comp': k, 'kind': kind, 'start': v, 'end': w, 'index': i})

    def _set_crossings(self) -> None:
        """self._crossings: the list that crossings() returns, computed once."""
        self._crossings = []
        verticals = [s for s in self.segments if s['kind'] == 'v']
        horizontals = [s for s in self.segments if s['kind'] == 'h']
        for v in verticals:
            c = v['start'][0]
            r_lo, r_hi = sorted([v['start'][1], v['end'][1]])
            for h in horizontals:
                r = h['start'][1]
                c_lo, c_hi = sorted([h['start'][0], h['end'][0]])
                if c_lo < c < c_hi and r_lo < r < r_hi:
                    self._crossings.append((v, h, c, r))

    # ---- invariants read off the grid ----

    def corner_type(self, comp: int, i: int) -> str:
        """'NW', 'NE', 'SW' or 'SE' for vertex i of a component: the corner of the L the two edges make."""
        verts = self.components[comp]
        c, r = verts[i]
        nbrs = [verts[i - 1], verts[(i + 1) % len(verts)]]
        horizontal = next(n for n in nbrs if n[1] == r)
        vertical = next(n for n in nbrs if n[0] == c)
        ew = 'E' if horizontal[0] > c else 'W'      # direction of the horizontal edge from the corner
        ns = 'S' if vertical[1] > r else 'N'        # rows grow downward
        # The corner is named for where it sits on the L: edges going E and S make a NW corner.
        return {('E', 'S'): 'NW', ('W', 'S'): 'NE', ('E', 'N'): 'SW', ('W', 'N'): 'SE'}[(ew, ns)]

    def crossings(self) -> list[tuple[dict[str, Any], dict[str, Any], int, int]]:
        """List of (vertical segment, horizontal segment, column, row), one entry per crossing."""
        return list(self._crossings)

    @staticmethod
    def crossing_sign(
        vertical: dict[str, Any], horizontal: dict[str, Any]
    ) -> int:
        """Sign of an oriented crossing with the vertical strand over. Directions use x to the right and y up (rows
        grow downward)."""
        over = (0, 1 if vertical['end'][1] < vertical['start'][1] else -1)
        under = (1 if horizontal['end'][0] > horizontal['start'][0] else -1, 0)
        # right-handed (positive) crossing: (over x under) points toward the viewer
        cross = over[0] * under[1] - over[1] * under[0]
        return 1 if cross > 0 else -1

    def tb(self) -> list[int]:
        """Thurston-Bennequin number of each component: writhe of its self crossings minus its number of right cusps
        (southeast corners)."""
        out = []
        for k in range(len(self.components)):
            writhe = sum(self.crossing_sign(v, h) for v, h, _, _ in self._crossings
                         if v['comp'] == k and h['comp'] == k)
            se = sum(1 for i in range(len(self.components[k])) if self.corner_type(k, i) == 'SE')
            out.append(writhe - se)
        return out

    def rot(self) -> list[int]:
        """Rotation number of each component, oriented along the order of its vertices: (down cusps - up cusps) / 2.

        At a NW corner (left cusp) the horizontal edge is the upper branch; traveling west along it into the corner
        goes down through the cusp. At a SE corner (right cusp) the vertical edge is the upper branch; traveling south
        along it into the corner goes down through the cusp."""
        out = []
        for k, verts in enumerate(self.components):
            total = 0
            for i, (c, r) in enumerate(verts):
                prev = verts[i - 1]
                corner = self.corner_type(k, i)
                if corner == 'NW':
                    came_along_horizontal = prev[1] == r
                    total += 1 if came_along_horizontal else -1
                elif corner == 'SE':
                    came_along_vertical = prev[0] == c
                    total += 1 if came_along_vertical else -1
            assert total % 2 == 0
            out.append(total // 2)
        return out

    def linking_number(self, a: int = 0, b: int = 1) -> int:
        """Linking number of components a and b, oriented along the order of their vertices: half the signed count of
        their crossings."""
        crossings = [(v, h) for v, h, _, _ in self._crossings if {v['comp'], h['comp']} == {a, b}]
        total = sum(self.crossing_sign(v, h) for v, h in crossings)
        assert total % 2 == 0
        return total // 2

    def n_left_cusps(self) -> int:
        """Number of left cusps (northwest corners) of the front, over all components."""
        return sum(1 for k, verts in enumerate(self.components) for i in range(len(verts))
                   if self.corner_type(k, i) == 'NW')

    # ---- front and plat ----

    def front_events(self) -> list[tuple[Any, ...]]:
        """Sweep the front. Returns the list of events ('left_cusp', position, comp), ('right_cusp', position, comp)
        or ('crossing', position) in left to right order, positions counted from the top strand at that moment."""
        # front coordinates of a grid point (column, row): x = c + r, z = c - r
        def fx(p: Sequence[int]) -> int:
            return p[0] + p[1]

        def fz_at(seg: dict[str, Any], x: float) -> float:
            c1, r1 = seg['start']
            # a point of the segment with front x = x
            if seg['kind'] == 'h':
                r = r1
                c = x - r
            else:
                c = c1
                r = x - c
            return c - r

        def x_range(seg: dict[str, Any]) -> tuple[int, ...]:
            return tuple(sorted([fx(seg['start']), fx(seg['end'])]))

        xs = sorted({fx(v) for comp in self.components for v in comp}
                    | {c + r for _, _, c, r in self._crossings})
        events: list[tuple[Any, ...]] = []
        prev_order: list[Any] = []
        for x in range(min(xs), max(xs) + 1):
            # strands just to the right of x
            here = [s for s in self.segments if x_range(s)[0] <= x + 0.5 <= x_range(s)[1]]
            order = sorted(here, key=lambda s: -fz_at(s, x + 0.5))
            events.extend(self._events_between(prev_order, order, x))
            prev_order = order
        if prev_order:
            raise RuntimeError("strands left over at the right end of the front")
        return events

    def _events_between(self, before: list[Any], after: list[Any], x: int) -> list[Any]:
        """Events at front x between the strand orders just left and just right of x. Events at the same x involve
        disjoint strands, so they are applied one at a time while tracking positions."""
        def key(seg: dict[str, Any]) -> tuple[int, int]:
            return (seg['comp'], seg['index'])

        comps = self.components

        # Identify each strand of `before` with a strand of `after` when they are the same curve (same segment, or
        # consecutive segments meeting at a smoothed corner at this x).
        def same_curve(s: dict[str, Any], t: dict[str, Any]) -> bool:
            if key(s) == key(t):
                return True
            if s['comp'] != t['comp']:
                return False
            # s and t share a vertex at this x that is a smoothed corner
            shared = {s['start'], s['end']} & {t['start'], t['end']}
            for v in shared:
                if v[0] + v[1] == x:
                    k = s['comp']
                    if self.corner_type(k, comps[k].index(v)) in ('NE', 'SW'):
                        return True
            return False

        current = list(before)
        events: list[tuple[Any, ...]] = []
        # right cusps: pairs of strands in `before` that end at a SE corner with front x == x
        for seg in before:
            for which in ('start', 'end'):
                v = seg[which]
                if v[0] + v[1] != x:
                    continue
                k = seg['comp']
                if self.corner_type(k, comps[k].index(v)) != 'SE':
                    continue
                if seg not in current:
                    continue
                partner = [t for t in current if t is not seg and t['comp'] == k and v in (t['start'], t['end'])]
                assert len(partner) == 1
                i, j = sorted([current.index(seg), current.index(partner[0])])
                if j != i + 1:
                    raise RuntimeError(f"right cusp strands not adjacent at x={x}")
                events.append(('right_cusp', i, k))
                del current[i:i + 2]
        # crossings at this x: swap adjacent strands
        for v, h, c, r in self._crossings:
            if c + r != x:
                continue
            i, j = sorted([current.index(v), current.index(h)])
            if j != i + 1:
                raise RuntimeError(f"crossing strands not adjacent at x={x}")
            events.append(('crossing', i))
            current[i], current[j] = current[j], current[i]
        # smoothed corners: replace the strand by its continuation
        for idx, seg in enumerate(current):
            if seg in after:
                continue
            cont = [t for t in after if t is not seg and same_curve(seg, t)]
            if cont:
                current[idx] = cont[0]
        # left cusps: pairs in `after` that start at a NW corner with front x == x
        new = [t for t in after if t not in current]
        while new:
            seg = new[0]
            k = seg['comp']
            partner = [t for t in new if t is not seg and t['comp'] == k
                       and ({t['start'], t['end']} & {seg['start'], seg['end']})]
            assert len(partner) == 1, (x, seg, new)
            pair = [seg, partner[0]]
            pos_a, pos_b = sorted(after.index(t) for t in pair)
            if pos_b != pos_a + 1:
                raise RuntimeError(f"left cusp strands not adjacent at x={x}")
            # position among the strands already present: count those above it in `after`
            p = sum(1 for t in after[:pos_a] if t in current)
            events.append(('left_cusp', p, k))
            upper, lower = after[pos_a], after[pos_b]
            current[p:p] = [upper, lower]
            new = [t for t in new if t not in pair]
        if current != after:
            raise RuntimeError(f"front sweep lost track of strands at x={x}")
        return events

    @staticmethod
    def simplify_events(
        events: list[tuple[Any, ...]],
    ) -> list[tuple[Any, ...]]:
        """Move left cusps left and right cusps right past events they do not touch (a planar isotopy of the front),
        so that fewer crossings are needed to turn the front into a plat. Positions count strands from the top, a cusp
        at p has its strands at p, p + 1, and a crossing i swaps the strands at i, i + 1."""
        events = list(events)

        def swap(a: tuple[Any, ...], b: tuple[Any, ...]) -> tuple[tuple[Any, ...], tuple[Any, ...]] | None:
            """(b', a') equal to the pair (a, b) with b moved before a, or None if they do not commute."""
            if a[0] == 'crossing' and b[0] == 'left_cusp':
                i, p = a[1], b[1]
                if i <= p - 2:
                    return b, a
                if i >= p:
                    return b, ('crossing', i + 2)
            elif a[0] == 'right_cusp' and b[0] == 'crossing':
                p, i = a[1], b[1]
                if i <= p - 2:
                    return b, a
                if i >= p:
                    return ('crossing', i + 2), a
            elif a[0] == 'right_cusp' and b[0] == 'left_cusp':
                p1, p2 = a[1], b[1]
                if p2 <= p1:
                    return b, ('right_cusp', p1 + 2, a[2])
                return ('left_cusp', p2 + 2, b[2]), a
            elif a[0] == 'left_cusp' and b[0] == 'left_cusp':
                p1, p2 = a[1], b[1]
                if p2 <= p1:
                    return b, ('left_cusp', p1 + 2, a[2])
            elif a[0] == 'right_cusp' and b[0] == 'right_cusp':
                p1, p2 = a[1], b[1]
                if p2 >= p1:
                    return ('right_cusp', p2 + 2, b[2]), a
            return None

        for _ in range(len(events) ** 2 + 1):
            changed = False
            for k in range(len(events) - 1):
                swapped = swap(events[k], events[k + 1])
                if swapped is not None:
                    events[k], events[k + 1] = swapped
                    changed = True
            if not changed:
                return events
        raise RuntimeError('simplify_events did not settle')

    def to_plat(self) -> tuple[int, list[int], list[int]]:
        """(n_strands, front_crossings, pair_components): a plat front Legendrian isotopic to the grid's front, and
        the component (index into self.components) of each left cusp pair, top to bottom."""
        events = self.simplify_events(self.front_events())
        left = [e for e in events if e[0] == 'left_cusp']
        n_pairs = len(left)
        n_strands = 2 * n_pairs
        crossings = []
        # From top to bottom the strands are: the active strands, the pairs of left cusps still waiting (in the
        # order their cusps come), then the pairs whose right cusps have been moved down out of the way.
        active = 0
        waiting = n_strands
        pair_components = [e[2] for e in left]
        for e in events:
            if e[0] == 'left_cusp':
                p = e[1]
                # the next waiting pair is at positions active, active + 1 and moves up to p
                for j in range(active - 1, p - 1, -1):
                    crossings += [j, j + 1]
                active += 2
                waiting -= 2
            elif e[0] == 'right_cusp':
                p = e[1]
                # move the pair at p, p + 1 down past the rest of the active strands and the waiting pairs
                for j in range(p, active + waiting - 2):
                    crossings += [j + 1, j]
                active -= 2
            else:
                crossings.append(e[1])
        assert active == 0 and waiting == 0
        self._check_plat(n_strands, crossings, pair_components)
        return n_strands, crossings, pair_components

    def _check_plat(self, n_strands: int, crossings: list[int], pair_components: list[int]) -> None:
        """Compare the plat's classical invariants with the grid's: the Thurston-Bennequin number of each component
        and the absolute value of each linking number (the plat's orientations need not match the grid's)."""
        comp_of_pair, info = trace_plat(n_strands, crossings)
        to_grid: dict[int, int] = {}
        for k, c in enumerate(comp_of_pair):
            if to_grid.setdefault(c, pair_components[k]) != pair_components[k]:
                raise RuntimeError('plat component does not match a grid component')
        if len(to_grid) != len(self.components):
            raise RuntimeError(f'plat has {len(to_grid)} components, grid has {len(self.components)}')
        n = len(self.components)
        tb = [0] * n
        lk: Counter[tuple[int, ...]] = Counter()
        for c in comp_of_pair:
            tb[to_grid[c]] -= 1            # one right cusp per pair
        for (oc, uc, sign) in info:
            a, b = to_grid[oc], to_grid[uc]
            if a == b:
                tb[a] += sign
            else:
                lk[tuple(sorted((a, b)))] += sign
        grid_tb = self.tb()
        if tb != grid_tb:
            raise RuntimeError(f'plat tb {tb} differs from grid tb {grid_tb}')
        for a in range(n):
            for b in range(a + 1, n):
                if abs(lk[(a, b)]) != 2 * abs(self.linking_number(a, b)):
                    raise RuntimeError('plat linking number differs from the grid')


# ---- from a plat to a grid ----

class SweepStrand(NamedTuple):
    """A strand at one moment of PlatSweep: it goes down a column ('V') or right along a row ('H')."""
    kind: Literal['V', 'H']
    line: int    # the name of the column or row


class PlatSweep:
    """A grid laid out while a plat front is read from left to right.

    Every Legendrian front can be turned into a grid: stretch it until nothing is steeper than 45 degrees, approximate
    it by segments of slope +1 and -1, turn it by 45 degrees and move the segments to consecutive integers (Ozsvath,
    Szabo and Thurston, arXiv:math/0611841v2, proof of Proposition 4.4; their cusps are the southwest and northeast
    corners, so they turn it the other way). This class is one explicit choice of the segments and their places.

    In the grid each strand goes right along rows and down along columns. self.strands lists the strands from top to
    bottom. A new column is put directly to the left of the column of the nearest V strand above its place in the list,
    or at the far right if there is none. A new row is put directly above the row of the nearest H strand below its
    place, or at the very bottom if there is none.

    Why nothing else is met: from bottom to top of the list, the columns of the V strands go from left to right and the
    rows of the H strands go upwards. If a V strand is above an H strand, nothing has yet been drawn at or beyond the
    point where its column and that row meet, that is both to the right of or on the column and below or on the row. A
    new line is put directly beside such lines, so it meets nothing that is drawn, and each step keeps both statements.
    """

    def __init__(self) -> None:
        self.strands: list[SweepStrand] = []
        # Lines are named by numbers in the order they are made, and listed here by their places in the grid
        self.columns: list[int] = []            # from left to right
        self.rows: list[int] = []               # from top to bottom
        self.rows_of: list[list[int]] = []      # the two rows in which each column has its corners, upper one first
        self.columns_of: list[list[int]] = []   # the two columns in which each row has its corners, left one first

    def _corner(self, column: int, row: int) -> None:
        self.rows_of[column].append(row)
        self.columns_of[row].append(column)

    def _new_column(self, place: int) -> int:
        """A new column for a strand with this many strands above it."""
        column = len(self.rows_of)
        self.rows_of.append([])
        above = [s.line for s in self.strands[:place] if s.kind == 'V']
        self.columns.insert(self.columns.index(above[-1]) if above else len(self.columns), column)
        return column

    def _new_row(self, place: int) -> int:
        """A new row for a strand that has strands[place:] below it."""
        row = len(self.columns_of)
        self.columns_of.append([])
        below = [s.line for s in self.strands[place:] if s.kind == 'H']
        self.rows.insert(self.rows.index(below[0]) if below else len(self.rows), row)
        return row

    def left_cusp(self, place: int) -> tuple[int, int]:
        """A left cusp with this many strands above it, at the northwest corner (column, row) that is returned. Its
        upper strand starts along the row, its lower one down the column."""
        column, row = self._new_column(place), self._new_row(place)
        self._corner(column, row)
        self.strands[place:place] = [SweepStrand('H', row), SweepStrand('V', column)]
        return column, row

    def _meet(self, i: int) -> tuple[int, int]:
        """Turn strand i onto a column and strand i + 1 onto a row, each only if it is not on one, and return the
        column and the row."""
        if self.strands[i].kind == 'H':
            column = self._new_column(i)
            self._corner(column, self.strands[i].line)
            self.strands[i] = SweepStrand('V', column)
        if self.strands[i + 1].kind == 'V':
            row = self._new_row(i + 2)
            self._corner(self.strands[i + 1].line, row)
            self.strands[i + 1] = SweepStrand('H', row)
        return self.strands[i].line, self.strands[i + 1].line

    def crossing(self, i: int) -> tuple[int, int]:
        """Cross strands i and i + 1, at the point (column, row) that is returned."""
        point = self._meet(i)
        self.strands[i], self.strands[i + 1] = self.strands[i + 1], self.strands[i]
        return point

    def right_cusp(self, i: int) -> tuple[int, int]:
        """End strands i and i + 1 in a right cusp, at the southeast corner (column, row) that is returned."""
        point = self._meet(i)
        self._corner(*point)
        del self.strands[i:i + 2]
        return point

    def component_from(self, corner: tuple[int, int]) -> list[tuple[int, int]]:
        """The corners of the component of a corner, starting there and going along its row first."""
        corners = [corner]
        while True:
            column, row = corners[-1]
            if len(corners) % 2:
                left, right = self.columns_of[row]
                column = left if column == right else right
            else:
                upper, lower = self.rows_of[column]
                row = upper if row == lower else lower
            if (column, row) == corner:
                return corners
            corners.append((column, row))


# One thing a component meets on its way: ('over' or 'under', number of the crossing, 1 going right or -1 going left) or
# ('left cusp' or 'right cusp', number of the cusp, 1 going up through it or -1 going down)
_Meeting = tuple[str, int, int]


def _from_least(meetings: list[_Meeting]) -> list[_Meeting]:
    """The cyclic list, started at its least entry. No entry of the lists used here comes twice."""
    start = meetings.index(min(meetings))
    return meetings[start:] + meetings[:start]


def _plat_meetings(n_strands: int, front_crossings: Sequence[int], flips: Sequence[bool]) -> list[list[_Meeting]]:
    """What each component of a plat meets, in cyclic order. The components are numbered and oriented as by
    trace_plat, and those with a true entry in flips the other way."""
    components: list[list[_Meeting]] = []
    seen: set[int] = set()    # the left cusps passed
    for first in range(n_strands // 2):
        if first in seen:
            continue
        meetings: list[_Meeting] = []
        place = 2 * first
        while True:
            # Here the walk leaves the left cusp place // 2 to the right
            seen.add(place // 2)
            meetings.append(('left cusp', place // 2, 1 if place % 2 == 0 else -1))
            for t, i in enumerate(front_crossings):
                if place in (i, i + 1):
                    meetings.append(('over' if place == i else 'under', t, 1))
                    place = 2 * i + 1 - place
            place ^= 1
            meetings.append(('right cusp', place // 2, 1 if place % 2 == 0 else -1))
            for t, i in reversed(list(enumerate(front_crossings))):
                if place in (i, i + 1):
                    meetings.append(('over' if place == i + 1 else 'under', t, -1))
                    place = 2 * i + 1 - place
            place ^= 1
            if place == 2 * first:
                break
        components.append(meetings)
    if len(flips) != len(components):
        raise ValueError(f"flips needs one entry per component ({len(components)}), not {len(flips)}")
    return [[(kind, number, -direction) for kind, number, direction in reversed(meetings)] if flip else meetings
            for meetings, flip in zip(components, flips, strict=True)]


def _grid_meetings(grid: GridDiagram, crossings: dict[tuple[int, int], int], left_cusps: dict[tuple[int, int], int],
                   right_cusps: dict[tuple[int, int], int]) -> list[list[_Meeting]]:
    """What each component of a grid meets, in cyclic order, with the numbers given for the points (column, row).
    RuntimeError if the crossings and cusps of the grid are not exactly the points given."""
    corners = {kind: sorted(v for k, component in enumerate(grid.components) for i, v in enumerate(component)
                            if grid.corner_type(k, i) == kind) for kind in ('NW', 'SE')}
    if (sorted((c, r) for _, _, c, r in grid.crossings()) != sorted(crossings)
            or corners['NW'] != sorted(left_cusps) or corners['SE'] != sorted(right_cusps)):
        raise RuntimeError("The crossings or cusps of the grid are not those of the plat")
    components = []
    for k, component in enumerate(grid.components):
        meetings: list[_Meeting] = []
        for i, (c, r) in enumerate(component):
            next_c, next_r = component[(i + 1) % len(component)]
            leaves_by_row = r == next_r
            # At a northwest corner the row is the upper branch, and at a southeast corner the column is
            match grid.corner_type(k, i):
                case 'NW':
                    meetings.append(('left cusp', left_cusps[c, r], 1 if leaves_by_row else -1))
                case 'SE':
                    meetings.append(('right cusp', right_cusps[c, r], -1 if leaves_by_row else 1))
            direction = 1 if (next_c, next_r) > (c, r) else -1    # right along a row or down a column is to the right
            points = [(x, r) for x in range(c, next_c, direction)] if leaves_by_row else [
                (c, y) for y in range(r, next_r, direction)]
            meetings += [('under' if leaves_by_row else 'over', crossings[p], direction)
                         for p in points[1:] if p in crossings]
        components.append(meetings)
    return components


def plat_to_grid(n_strands: int, front_crossings: Sequence[int], flips: Sequence[bool] | None = None) -> GridDiagram:
    """A grid whose front is the front of a plat, up to an isotopy of the plane that keeps it a front. PlatSweep has
    the construction. No Reidemeister move is used, and the grid need not be the smallest one.

    The components are numbered and oriented as by trace_plat, except that those with a true entry in flips are
    oriented the other way. The result is checked: its crossings and cusps are those of the plat and no others, and
    each component meets them in the same cyclic order and direction, over or under as in the plat. RuntimeError if not.

    >>> plat_to_grid(4, [1, 1, 1]).to_xo()
    ([4, 3, 2, 1, 5], [1, 5, 4, 3, 2])
    """
    return plat_grid_with_crossings(n_strands, front_crossings, flips)[0]


def plat_grid_with_crossings(n_strands: int, front_crossings: Sequence[int], flips: Sequence[bool] | None = None
                             ) -> tuple[GridDiagram, tuple[tuple[int, int], ...]]:
    """The grid of plat_to_grid, and where each crossing of the plat is in it: the (column, row) of crossing 1, 2, ...,
    counted from the left in the plat. Columns are counted from the left and rows from the bottom, both from 1, as in
    GridDiagram.to_xo. The points do not depend on flips. They are part of what plat_to_grid checks.

    >>> grid, crossings = plat_grid_with_crossings(4, [1, 1, 1])
    >>> grid.to_xo(), crossings
    (([4, 3, 2, 1, 5], [1, 5, 4, 3, 2]), ((2, 4), (3, 3), (4, 2)))
    """
    if n_strands < 2 or n_strands % 2:
        raise ValueError(f"A plat has an even number of strands, at least 2, not {n_strands}")
    if any(not 0 <= i <= n_strands - 2 for i in front_crossings):
        raise ValueError(f"A plat with {n_strands} strands has crossings 0 to {n_strands - 2}")
    n_components = len(set(trace_plat(n_strands, front_crossings)[0]))
    flips = [False] * n_components if flips is None else list(flips)
    expected = _plat_meetings(n_strands, front_crossings, flips)

    sweep = PlatSweep()
    left_cusps = [sweep.left_cusp(place) for place in range(0, n_strands, 2)]
    crossings = [sweep.crossing(i) for i in front_crossings]
    right_cusps = [sweep.right_cusp(0) for _ in range(n_strands // 2)]

    components: list[list[tuple[int, int]]] = []
    for corner in left_cusps:
        if not any(corner in component for component in components):
            components.append(sweep.component_from(corner))
    column_place = {name: place for place, name in enumerate(sweep.columns)}
    row_place = {name: place for place, name in enumerate(sweep.rows)}

    def point(line_names: tuple[int, int]) -> tuple[int, int]:
        return column_place[line_names[0]], row_place[line_names[1]]

    placed = [[point(corner) for corner in component] for component in components]
    grid = GridDiagram([component[::-1] if flip else component for component, flip in zip(placed, flips, strict=True)])
    numbers = [{point(names): number for number, names in enumerate(points)}
               for points in (crossings, left_cusps, right_cusps)]
    if list(map(_from_least, _grid_meetings(grid, *numbers))) != list(map(_from_least, expected)):
        raise RuntimeError("The components of the grid do not meet its crossings and cusps as those of the plat do")
    size = len(sweep.columns)
    return grid, tuple((column + 1, size - row) for column, row in map(point, crossings))


# ---- Jones polynomial of a plat, for checking topological types ----

def _padd(p: dict[int, int], q: dict[int, int], shift: int = 0, scale: int = 1) -> dict[int, int]:
    """p + scale * A^shift * q for Laurent polynomials {power of A: coefficient}, in place on p."""
    for k, v in q.items():
        p[k + shift] = p.get(k + shift, 0) + scale * v
        if p[k + shift] == 0:
            del p[k + shift]
    return p


def _pmul(p: dict[int, int], q: dict[int, int]) -> dict[int, int]:
    """The product of two Laurent polynomials {power of A: coefficient}."""
    out: dict[int, int] = {}
    for k, v in q.items():
        _padd(out, p, k, v)
    return out


def kauffman_bracket_plat(n_strands: int, front_crossings: list[Any]) -> dict[int, int]:
    """Kauffman bracket <D> (normalized so the unknot is 1) of the front of a plat, read as a knot diagram: at each
    front crossing the strand going down to the right is over. Returns {power of A: coefficient}.

    The front is swept from left to right; a state is the matching of the strands at the current x made by the arcs
    to their left (Temperley-Lieb basis). At a crossing the A-smoothing lets both strands pass straight through and
    the B-smoothing joins them into a cap on the left and a cup on the right. Each closed loop gives d = -A^2 - A^-2."""
    d = {2: -1, -2: -1}
    start = tuple(i + 1 if i % 2 == 0 else i - 1 for i in range(n_strands))
    states = {start: {0: 1}}
    for i in front_crossings:
        new: dict[Any, dict[int, int]] = {}
        for m, coeff in states.items():
            # A-smoothing: matching unchanged
            _padd(new.setdefault(m, {}), coeff, 1)
            # B-smoothing: cap i, i+1 on the left, cup i, i+1 on the right
            if m[i] == i + 1:
                m2, c2 = m, _pmul(coeff, d)
            else:
                a, b = m[i], m[i + 1]
                lst = list(m)
                lst[a], lst[b] = b, a
                lst[i], lst[i + 1] = i + 1, i
                m2, c2 = tuple(lst), coeff
            _padd(new.setdefault(m2, {}), c2, -1)
        states = {m: c for m, c in new.items() if c}
    total: dict[int, int] = {}
    for m, coeff in states.items():
        # close with caps (0,1), (2,3), ... and count loops
        seen = set()
        loops = 0
        for s0 in range(n_strands):
            if s0 in seen:
                continue
            loops += 1
            p = s0
            while True:
                seen.add(p)
                q = m[p]
                seen.add(q)
                p = q ^ 1
                if p == s0:
                    break
        term = coeff
        for _ in range(loops - 1):
            term = _pmul(term, d)
        _padd(total, term)
    return total


def trace_plat(n_strands: int, front_crossings: Sequence[int]) -> tuple[list[Any], list[Any]]:
    """Follow the strands of a plat front. Returns (component_of_pair, crossing_info), where component_of_pair[k]
    labels the left cusp pair k (strands 2k, 2k+1), components numbered in order of their first pair, and
    crossing_info[t] = (over_comp, under_comp, sign) for front crossing t. Each component is oriented so that it leaves
    the top strand of its first left cusp pair going right. The over strand at a front crossing is the one going down
    to the right."""
    n_cols = len(front_crossings)
    comp_of_pair: list[Any] = [None] * (n_strands // 2)
    info: list[Any] = [None] * n_cols
    # dirs[t][role] = (comp, +1 rightward / -1 leftward), role 'down'/'up'
    dirs: list[dict[str, tuple[int, int]]] = [{} for _ in range(n_cols)]
    n_comp = 0
    for k in range(n_strands // 2):
        if comp_of_pair[k] is not None:
            continue
        comp = n_comp
        n_comp += 1
        p, t, direction = 2 * k, 0, 1     # at the left end, position p, about to enter column t, going right
        start = (p, direction)
        while True:
            if direction == 1:
                if t == 0:
                    comp_of_pair[p // 2] = comp
                if t == n_cols:
                    p ^= 1                 # right cusp
                    direction = -1
                    continue
                i = front_crossings[t]
                if p == i:
                    dirs[t]['down'] = (comp, 1)
                    p = i + 1
                elif p == i + 1:
                    dirs[t]['up'] = (comp, 1)
                    p = i
                t += 1
            else:
                if t == 0:
                    comp_of_pair[p // 2] = comp
                    p ^= 1                 # left cusp
                    direction = 1
                    if (p, direction) == start:
                        break
                    continue
                t -= 1
                i = front_crossings[t]
                # going left through column t: the strand at p on the right of the crossing continues on the left
                if p == i + 1:
                    dirs[t]['down'] = (comp, -1)
                    p = i
                elif p == i:
                    dirs[t]['up'] = (comp, -1)
                    p = i + 1
    for t in range(n_cols):
        (oc, od), (uc, ud) = dirs[t]['down'], dirs[t]['up']
        over = (od, -od)       # the down strand, rightward direction (1, -1)
        under = (ud, ud)       # the up strand, rightward direction (1, 1)
        cross = over[0] * under[1] - over[1] * under[0]
        info[t] = (oc, uc, 1 if cross > 0 else -1)
    return comp_of_pair, info


def jones_polynomial_plat(
    n_strands: int, front_crossings: list[Any], flip: list[int] | None = None
) -> dict[Fraction, int]:
    """Jones polynomial of the plat front as a knot diagram, as {power of t (a Fraction, a multiple of 1/2):
    coefficient}, with the orientation of trace_plat; flip is a list of components whose orientation is reversed.
    V(t) = (-A^3)^(-writhe) <D> at A = t^(-1/4)."""
    flipped = set(flip or [])
    _, info = trace_plat(n_strands, front_crossings)
    writhe = 0
    for oc, uc, sign in info:
        writhe += -sign if ((oc in flipped) != (uc in flipped)) else sign
    bracket = kauffman_bracket_plat(n_strands, front_crossings)
    writhe_sign = -1 if writhe % 2 else 1     # the sign of (-A^3)^(-writhe)
    out = {}
    for power, coeff in bracket.items():
        a_power = power - 3 * writhe
        out[Fraction(-a_power, 4)] = writhe_sign * coeff
    return dict(sorted(out.items()))
