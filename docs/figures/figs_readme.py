"""Figures for README.md.

Run through make_figures.py, which calls main().
"""
from make_figures import *  # noqa: F403  (the shared SVG helpers and constants)
from make_figures import (
    COLORS,
    DISK_FILLS,
    INK,
    MUTED,
    Frame,
    column_guides,
    disk_boundary_pieces,
    draw_disk_fill,
    draw_resolved,
    ll,
    marker_id,
    math,
    path_d,
    point_at,
    sign_mark,
    svg_document,
    text,
    write,
)

GREEN, PURPLE = COLORS[2], COLORS[3]
MONO = 'font-family="Menlo, Consolas, monospace"'


def mono_text(*args, **kwargs):
    """text() in a monospace font, for things the reader types."""
    return text(*args, **kwargs).replace('<text ', f'<text {MONO} ', 1)


# ---------------------------------------------------------------------------------------------------------------
# Grid diagrams
# ---------------------------------------------------------------------------------------------------------------

HOPF_GRID = [[(0, 0), (2, 0), (2, 2), (0, 2)], [(1, 1), (3, 1), (3, 3), (1, 3)]]


def _arrow_mid(p, q, color, frac=0.55):
    """A small arrowhead on the segment from p to q, at the fraction frac of the way, pointing from p to q."""
    a = (p[0] + (q[0] - p[0]) * (frac - 0.06), p[1] + (q[1] - p[1]) * (frac - 0.06))
    b = (p[0] + (q[0] - p[0]) * frac, p[1] + (q[1] - p[1]) * frac)
    return (f'<path d="M {a[0]:.1f} {a[1]:.1f} L {b[0]:.1f} {b[1]:.1f}" stroke="{color}" stroke-width="0.1" '
            f'marker-end="url(#{marker_id(color)})" fill="none"/>\n')


def _cusp_mark(x, y, color, dashed=False):
    """A ring marking a cusp or the grid corner that becomes one."""
    dash = ' stroke-dasharray="4 3"' if dashed else ''
    return f'<circle cx="{x:.1f}" cy="{y:.1f}" r="11" fill="none" stroke="{color}" stroke-width="2.2"{dash}/>\n'


def _xo_glyph(x, y, kind, color):
    """An X or an O at a vertex of a grid."""
    out = f'<rect x="{x - 8:.1f}" y="{y - 8:.1f}" width="16" height="16" fill="white"/>\n'
    if kind == 'O':
        return out + f'<circle cx="{x:.1f}" cy="{y:.1f}" r="6" fill="none" stroke="{color}" stroke-width="2.4"/>\n'
    d = 5.5
    return out + (f'<path d="M {x - d:.1f} {y - d:.1f} L {x + d:.1f} {y + d:.1f} M {x - d:.1f} {y + d:.1f} '
                  f'L {x + d:.1f} {y - d:.1f}" stroke="{color}" stroke-width="2.4"/>\n')


def _grid_panel(g, ox, oy, cell, flip=False, labels='xo', cusp_corners=('NW', 'SE'), segments=True):
    """One drawing of a grid diagram g (a GridDiagram: columns from the left and rows from the top, from 0), with
    its top left grid point at (ox, oy). flip reverses the columns (the Petkova-Schwartz picture). labels is 'xo' to
    put X and O at the vertices, or 'corners' to put dots there. The corners of the types in cusp_corners (in the
    picture as drawn) are ringed: with segments, the first type in green (left cusps) and the second in purple (right
    cusps), the vertical segments passing over the horizontal ones; without segments (only the X's and O's, as an
    atlas lists them) both in dashed grey."""
    n = g.size

    def pt(v):
        c, r = v
        if flip:
            c = n - 1 - c
        return ox + cell * c, oy + cell * r

    out = ''
    for i in range(n):
        out += (f'<line x1="{ox + cell * i}" y1="{oy - cell * 0.5}" x2="{ox + cell * i}" y2="{oy + cell * (n - 0.5)}" '
                f'stroke="#e4e4e4"/>\n')
        out += (f'<line x1="{ox - cell * 0.5}" y1="{oy + cell * i}" x2="{ox + cell * (n - 0.5)}" y2="{oy + cell * i}" '
                f'stroke="#e4e4e4"/>\n')
    # Horizontal segments first, then a white gap at each crossing, then the vertical segments over them.
    for kind in ('h', 'v') if segments else ():
        if kind == 'v':
            for _, _, c, r in g.crossings():
                x, y = pt((c, r))
                out += (f'<line x1="{x:.1f}" y1="{y - 9:.1f}" x2="{x:.1f}" y2="{y + 9:.1f}" stroke="white" '
                        f'stroke-width="10"/>\n')
        for s in g.segments:
            if s['kind'] != kind:
                continue
            (x1, y1), (x2, y2) = pt(s['start']), pt(s['end'])
            color = COLORS[s['comp']]
            out += (f'<line x1="{x1:.1f}" y1="{y1:.1f}" x2="{x2:.1f}" y2="{y2:.1f}" stroke="{color}" '
                    f'stroke-width="3" stroke-linecap="round"/>\n')
            out += _arrow_mid((x1, y1), (x2, y2), color, frac=0.3 if kind == 'v' else 0.75)
    mirror = {'NW': 'NE', 'NE': 'NW', 'SW': 'SE', 'SE': 'SW'}
    for k, comp in enumerate(g.components):
        for i, v in enumerate(comp):
            x, y = pt(v)
            corner = g.corner_type(k, i)
            if flip:
                corner = mirror[corner]
            if corner in cusp_corners:
                if segments:
                    out += _cusp_mark(x, y, GREEN if corner == cusp_corners[0] else PURPLE)
                else:
                    out += _cusp_mark(x, y, MUTED, dashed=True)
            if labels == 'xo':
                # Along a column the component goes from its X to its O (GridDiagram.from_xo and to_xo).
                is_x = comp[(i + 1) % len(comp)][0] == v[0]
                out += _xo_glyph(x, y, 'X' if is_x else 'O', COLORS[k])
            else:
                out += f'<circle cx="{x:.1f}" cy="{y:.1f}" r="4.5" fill="{COLORS[k]}"/>\n'
    return out


def _axis_labels(ox, oy, cell, n, rows_from_bottom, base):
    """Column numbers under the grid and row numbers to its left."""
    out = ''
    for i in range(n):
        out += text(ox + cell * i, oy + cell * (n - 0.5) + 12, str(i + base), size=12, fill=MUTED)
        row = (n - 1 - i if rows_from_bottom else i) + base
        out += text(ox - cell * 0.5 - 10, oy + cell * i, str(row), size=12, fill=MUTED)
    return out


def _front_panel(g, ox, oy, u):
    """The front of the grid g: the grid rotated 45 degrees counterclockwise, front x = column + row and
    z = column - row (grid_diagrams.py). (ox, oy) is the pixel position of grid point (0, 0); u is the pixel length
    of one unit of front x. Northwest corners become left cusps (ringed green), southeast corners right cusps (ringed
    purple), the other corners are smoothed, and the vertical segment of the grid passes in front at each crossing."""

    def pt(v):
        c, r = v
        return ox + u * (c + r), oy - u * (c - r)

    def unit(p, q):
        length = math.hypot(q[0] - p[0], q[1] - p[1])
        return (q[0] - p[0]) / length, (q[1] - p[1]) / length

    d = 0.42 * u  # how far from a vertex the corner curve starts
    out = ''
    # Straight pieces of each segment, trimmed by d at both ends.
    pieces = {'h': [], 'v': []}
    for s in g.segments:
        p, q = pt(s['start']), pt(s['end'])
        e = unit(p, q)
        pieces[s['kind']].append(((p[0] + d * e[0], p[1] + d * e[1]), (q[0] - d * e[0], q[1] - d * e[1]),
                                  COLORS[s['comp']]))
    rings = []
    for k, comp in enumerate(g.components):
        for i, v in enumerate(comp):
            V = pt(v)
            ea, eb = unit(V, pt(comp[i - 1])), unit(V, pt(comp[(i + 1) % len(comp)]))
            A, B = (V[0] + d * ea[0], V[1] + d * ea[1]), (V[0] + d * eb[0], V[1] + d * eb[1])
            corner = g.corner_type(k, i)
            if corner in ('NW', 'SE'):
                # A cusp: both branches arrive at V with a horizontal tangent.
                sx = 1 if corner == 'NW' else -1
                C = (V[0] + sx * 0.55 * d, V[1])
                path = (f'M {A[0]:.1f} {A[1]:.1f} Q {C[0]:.1f} {C[1]:.1f} {V[0]:.1f} {V[1]:.1f} '
                        f'Q {C[0]:.1f} {C[1]:.1f} {B[0]:.1f} {B[1]:.1f}')
                rings.append((V, GREEN if corner == 'NW' else PURPLE))
            else:
                path = f'M {A[0]:.1f} {A[1]:.1f} Q {V[0]:.1f} {V[1]:.1f} {B[0]:.1f} {B[1]:.1f}'
            out += f'<path d="{path}" fill="none" stroke="{COLORS[k]}" stroke-width="3" stroke-linecap="round"/>\n'
    for p, q, color in pieces['h']:
        out += (f'<line x1="{p[0]:.1f}" y1="{p[1]:.1f}" x2="{q[0]:.1f}" y2="{q[1]:.1f}" stroke="{color}" '
                f'stroke-width="3" stroke-linecap="round"/>\n')
    for _, _, c, r in g.crossings():
        x, y = pt((c, r))
        out += (f'<line x1="{x - 7:.1f}" y1="{y - 7:.1f}" x2="{x + 7:.1f}" y2="{y + 7:.1f}" stroke="white" '
                f'stroke-width="10"/>\n')
    for p, q, color in pieces['v']:
        out += (f'<line x1="{p[0]:.1f}" y1="{p[1]:.1f}" x2="{q[0]:.1f}" y2="{q[1]:.1f}" stroke="{color}" '
                f'stroke-width="3" stroke-linecap="round"/>\n')
    for (x, y), color in rings:
        out += _cusp_mark(x, y, color)
    return out


def fig_grid_conventions():
    """grid_conventions.svg (README, Grid diagrams): the Hopf link grid grid=0,0;2,0;2,2;0,2|1,1;3,1;3,3;1,3 drawn
    four ways: with the X/O numbering of the atlas, with the corner numbering of grid=, as the Petkova-Schwartz atlas
    would list it (columns reversed), and rotated into a front. The lists and the plat are computed by GridDiagram
    and PlatDiagram.from_grid."""
    from legendrian_links.grid_diagrams import GridDiagram
    g = GridDiagram(HOPF_GRID)
    X1, O1 = g.to_xo()
    X0, O0 = g.to_xo(one_based=False)
    Xps, Ops = X0[::-1], O0[::-1]
    # The Petkova-Schwartz lists, read with the columns reversed, give the same plat as the grid.
    pd = ll.PlatDiagram.from_grid(grid=HOPF_GRID)
    pd_ps = ll.PlatDiagram.from_grid(X=Xps[::-1], O=Ops[::-1], one_based=False)
    assert (pd.n_strands, pd.front_crossings) == (pd_ps.n_strands, pd_ps.front_crossings)
    pd_xo = ll.PlatDiagram.from_grid(X=X1, O=O1)
    assert (pd.n_strands, pd.front_crossings) == (pd_xo.n_strands, pd_xo.front_crossings)
    n, cell, pw = g.size, 40, 216
    top = 92
    body = ''
    titles = [
        ('X and O lists (atlas)', 'from 1, rows from the bottom'),
        ('Corners: grid=', 'from 0, rows from the top'),
        ('Petkova–Schwartz', 'from 0, rows from the bottom'),
        ('Rotated 45° into a front', 'counterclockwise'),
    ]
    for k, (title, sub) in enumerate(titles):
        cx = 20 + pw * k + pw / 2
        body += text(cx, 24, title, size=14, weight='bold')
        body += text(cx, 44, sub, size=12, fill=MUTED)
    gx = [20 + pw * k + pw / 2 - cell * (n - 1) / 2 + 8 for k in range(3)]
    body += _grid_panel(g, gx[0], top, cell, labels='xo')
    body += _axis_labels(gx[0], top, cell, n, True, 1)
    body += _grid_panel(g, gx[1], top, cell, labels='corners')
    body += _axis_labels(gx[1], top, cell, n, False, 0)
    body += _grid_panel(g, gx[2], top, cell, flip=True, labels='xo', cusp_corners=('NE', 'SW'),
                        segments=False)
    body += _axis_labels(gx[2], top, cell, n, True, 0)
    # The front: grid point (0, 0) sits at front x = 0, z = 0, and z runs from -(n - 1) to n - 1.
    u = 27
    body += _front_panel(g, 20 + pw * 3 + pw / 2 - u * (n - 1), top + cell * (n - 1) / 2, u)
    # Under each panel, what you type (or what the conversion gives).
    ly = top + cell * (n - 0.5) + 42
    lines = [
        (f'X = {X1}', f'O = {O1}'),
        ('grid=0,0;2,0;2,2;0,2', '|1,1;3,1;3,3;1,3'),
        (f'X = {Xps}', f'O = {Ops}'),
        (f'n_strands = {pd.n_strands}', 'crossings = ' + ','.join(map(str, pd.front_crossings))),
    ]
    for k, (a, b) in enumerate(lines):
        cx = 20 + pw * k + pw / 2
        body += mono_text(cx, ly, a, size=12)
        body += mono_text(cx, ly + 17, b, size=12)
    body += text(20 + pw * 2.5, ly + 36, 'read them with X[::-1], O[::-1]', size=12, fill=MUTED)
    body += text(20 + pw * 3.5, ly + 36, 'the plat from_grid makes', size=12, fill=MUTED)
    # Legend.
    leg_y = ly + 70
    body += _cusp_mark(34, leg_y, GREEN)
    body += text(52, leg_y, 'NW corner: becomes a left cusp', size=12, anchor='start')
    body += _cusp_mark(34, leg_y + 26, PURPLE)
    body += text(52, leg_y + 26, 'SE corner: becomes a right cusp', size=12, anchor='start')
    body += _cusp_mark(262, leg_y, MUTED, dashed=True)
    body += text(280, leg_y, 'Petkova–Schwartz: NE and SW', size=12, anchor='start')
    body += text(280, leg_y + 18, 'corners become cusps', size=12, anchor='start')
    body += text(500, leg_y, 'Arrows: each component runs from X to O along columns.', size=12, anchor='start')
    body += text(500, leg_y + 26, 'At each crossing the vertical segment is in front.', size=12, anchor='start')
    write('grid_conventions.svg', svg_document(40 + 4 * pw, leg_y + 46, body))


# ---------------------------------------------------------------------------------------------------------------
# t variables
# ---------------------------------------------------------------------------------------------------------------

def _ccw_boundary_arrows(disk, frame, color=INK):
    """The boundary of a disk drawn as a line with arrowheads, in the counterclockwise direction of
    Disk.get_ccw_boundary: the bottom boundary from left to right, then the top boundary from right to left.
    disk_boundary_pieces runs the other way (top left to right, then bottom right to left), so it is reversed."""
    pieces = [list(reversed(b)) for b in reversed(disk_boundary_pieces(disk))]
    out = (f'<path d="{path_d(frame, pieces)}Z" fill="none" stroke="{color}" stroke-width="2" '
           f'stroke-linejoin="round"/>\n')
    for b in pieces:
        # One arrowhead on each piece long enough to hold it.
        (x0, y0), (x1, y1) = frame.p(b[0]), frame.p(b[3])
        if math.hypot(x1 - x0, y1 - y0) < 30:
            continue
        p, q = frame.p(point_at(b, 0.5)), frame.p(point_at(b, 0.56))
        out += (f'<path d="M {p[0]:.1f} {p[1]:.1f} L {q[0]:.1f} {q[1]:.1f}" stroke="{color}" stroke-width="0.1" '
                f'marker-end="url(#{marker_id(color)})" fill="none"/>\n')
    return out


def fig_t_power_disk():
    """t_power_disk.svg (README, t variables): how a disk of the trefoil picks up a power of t0. Left, disk 0 with
    positive corner {4} and negative corner {3}: its counterclockwise boundary runs along the top segment of column 0
    from right to left, through the base point t0 (x = 1), against the orientation of that segment, so the disk gives
    t0^-1, the term {3}/t_0 of d{4}. Right, disk 3 ({5} to {3}) for contrast: it meets column 0 only on the lower
    loop, which has no base point, so it gives t0^0, the term -{3} of d{5}. The exponents and terms are computed by
    get_disk_base_point_exponents and the LCH DGA over Z."""
    trefoil = ll.PlatDiagram(n_strands=4, front_crossings=[1, 1, 1])
    trefoil.set_lch(lazy_augs=True, lazy_bilin=True, coeff_mod=0)
    d = {str(g): str(v) for g, v in trefoil.lch_dga.differentials.items()}
    assert d['{4}'] == '1 + {1}/t_0 + {1}*{2}*{3}/t_0 + {3}/t_0', d['{4}']
    assert d['{5}'] == '1 - {1} - {3} - {3}*{2}*{1}', d['{5}']
    panels = [
        (0, DISK_FILLS[0], 'Disk 0: the term {3}/t0 of d{4}',
         ['The boundary passes t0 from right to left,', 'against the orientation: a factor t0^-1 = 1/t0']),
        (3, DISK_FILLS[1], 'Disk 3: the term −{3} of d{5}',
         ['The boundary misses t0, which is on the', 'other loop of column 0: no factor of t0']),
    ]
    expected = {0: [-1], 3: [0]}
    sx, sy, pw = 52, 50, 425
    body = ''
    for i, (k, fill, title, notes) in enumerate(panels):
        disk = trefoil.disks[k]
        assert trefoil.get_disk_base_point_exponents(disk) == expected[k]
        ox, oy = 35 + i * pw, 82
        f = Frame(ox, oy, sx, sy)
        body += text(ox + sx * 3.5, 24, title, size=14, weight='bold')
        body += column_guides(trefoil, f, top=-0.6, bottom=3.4)
        body += draw_disk_fill(disk, f, fill, opacity=0.55)
        # Chord labels go on the side away from the disk's corner signs.
        sides = {dc.chord.x: 'above' if dc.corner == 'u' else 'below' for dc in disk.disk_corners
                 if dc.corner in 'ud'}
        body += draw_resolved(trefoil, f, arrows=True, base_points=True, label_size=12,
                              chord_label_side=lambda c, sides=sides: sides.get(
                                  c.x, 'below' if c.y >= 1 else 'above'))
        body += _ccw_boundary_arrows(disk, f)
        for dc in disk.disk_corners:
            cx, cy = f.p((dc.chord.x + 0.5, dc.chord.y + 0.5))
            off = {'l': (13, 0), 'r': (-13, 0), 'u': (0, 13), 'd': (0, -13)}[dc.corner]
            body += sign_mark(cx + off[0], cy + off[1], dc.pos_neg, size=17)
        if k == 0:
            # Ring the base point that the boundary passes.
            bx, by = f.p((1, 0))
            body += (f'<circle cx="{bx:.1f}" cy="{by:.1f}" r="9" fill="none" stroke="#c0392b" stroke-width="1.8" '
                     f'stroke-dasharray="3 2"/>\n')
        for j, line in enumerate(notes):
            body += text(ox + sx * 3.5, oy + sy * 3.4 + 34 + 18 * j, line, size=13)
    ly = 82 + sy * 3.4 + 86
    body += f'<line x1="40" y1="{ly}" x2="66" y2="{ly}" stroke="{COLORS[0]}" stroke-width="3"/>\n'
    body += (f'<path d="M 50 {ly} L 58 {ly}" stroke="{COLORS[0]}" stroke-width="0.1" '
             f'marker-end="url(#{marker_id(COLORS[0])})" fill="none"/>\n')
    body += text(74, ly, 'orientation of the component', size=12, anchor='start')
    body += f'<line x1="290" y1="{ly}" x2="316" y2="{ly}" stroke="{INK}" stroke-width="2"/>\n'
    body += (f'<path d="M 300 {ly} L 308 {ly}" stroke="{INK}" stroke-width="0.1" '
             f'marker-end="url(#{marker_id(INK)})" fill="none"/>\n')
    body += text(324, ly, 'counterclockwise boundary of the disk', size=12, anchor='start')
    body += f'<circle cx="590" cy="{ly}" r="4.5" fill="#c0392b"/>\n'
    body += text(600, ly, 'base point t0, at x = 1', size=12, anchor='start')
    write('t_power_disk.svg', svg_document(2 * pw + 30, ly + 22, body))


# ---------------------------------------------------------------------------------------------------------------
# Surgery contact homology and symplectic homology: charts from computed data
# ---------------------------------------------------------------------------------------------------------------

# h_k and h_stable of the trefoil after surgery, k = 0..4, at caps W = 4..13 with window 2, computed by
#
#     from legendrian_links import PlatDiagram
#     from legendrian_links.surgery import compute_surgery_ch
#     for W in range(4, 14):
#         r = compute_surgery_ch(PlatDiagram(n_strands=4, front_crossings=[1, 1, 1]), degrees=range(0, 5),
#                                max_weight=W, window=2)
#         print(W, [r.h[k] for k in range(5)], [r.h_stable[k] for k in range(5)])
#
# (about 2 minutes in all; W = 13 alone takes about 75 s). Set RECOMPUTE_CHARTS=1 to recompute.
TREFOIL_SURGERY = {
    4: ([37, 0, 0, 0, 0], [False, True, True, True, True]),
    5: ([72, 1, 0, 0, 0], [False, False, True, True, True]),
    6: ([149, 3, 0, 0, 0], [False, False, True, True, True]),
    7: ([312, 9, 0, 0, 0], [False, False, True, True, True]),
    8: ([697, 19, 0, 0, 0], [False, False, True, True, True]),
    9: ([1618, 46, 0, 0, 0], [False, False, True, True, True]),
    10: ([3892, 109, 0, 0, 0], [False, False, True, True, True]),
    11: ([9567, 287, 0, 0, 0], [False, False, True, True, True]),
    12: ([24000, 785, 1, 0, 0], [False, False, False, True, True]),
    13: ([60817, 2222, 3, 0, 0], [False, False, False, True, True]),
}


def _recompute():
    """Whether to recompute the cached chart data (environment variable RECOMPUTE_CHARTS=1)."""
    import os
    return os.environ.get('RECOMPUTE_CHARTS') == '1'


def _marker(x, y, color, filled, r=5):
    """A round data marker, filled where the value is stable and hollow where it is not, on a white ring."""
    fill = color if filled else 'white'
    return (f'<circle cx="{x:.1f}" cy="{y:.1f}" r="{r + 2}" fill="white"/>\n'
            f'<circle cx="{x:.1f}" cy="{y:.1f}" r="{r}" fill="{fill}" stroke="{color}" stroke-width="2"/>\n')


def fig_surgery_convergence():
    """surgery_convergence.svg (README, Surgery contact homology): h_k of the trefoil against the weight cap W, on a
    log scale, with stable values filled and the others hollow. Zeros sit in a strip under the log axis."""
    data = TREFOIL_SURGERY
    if _recompute():
        from legendrian_links.surgery import compute_surgery_ch
        data = {}
        for W in range(4, 14):
            r = compute_surgery_ch(ll.PlatDiagram(n_strands=4, front_crossings=[1, 1, 1]), degrees=range(5),
                                   max_weight=W, window=2)
            data[W] = ([r.h[k] for k in range(5)], [r.h_stable[k] for k in range(5)])
        assert data == TREFOIL_SURGERY, data
    caps = sorted(data)
    left, right, top = 92, 640, 46
    decades = 5  # 1 to 100000
    dec_h = 52
    bottom = top + decades * dec_h          # the line y = 1
    strip_top = bottom + 34                 # the strip of zeros, one row per degree 1 to 4
    row_h = 20

    def px(W):
        return left + (W - caps[0]) / (caps[-1] - caps[0]) * (right - left)

    def py(v):
        return bottom - math.log10(v) * dec_h

    body = text(left - 70, 20, 'h_k after surgery on the trefoil, window = 2', size=14, weight='bold', anchor='start')
    for k in range(decades + 1):
        y = bottom - k * dec_h
        body += f'<line x1="{left}" y1="{y}" x2="{right}" y2="{y}" stroke="#e8e8e8"/>\n'
        body += text(left - 10, y, f'{10 ** k:,}', size=12, fill=MUTED, anchor='end')
    for W in caps:
        body += text(px(W), strip_top + 4 * row_h + 10, str(W), size=12, fill=MUTED)
    body += text((left + right) / 2, strip_top + 4 * row_h + 32, 'weight cap W (max_weight)', size=12, fill=INK)
    body += text(left - 70, bottom - decades * dec_h / 2 - 12, 'h_k', size=12, fill=INK, anchor='start')
    body += text(left - 70, bottom - decades * dec_h / 2 + 4, '(log)', size=12, fill=MUTED, anchor='start')
    # The zero strip.
    body += f'<rect x="{left}" y="{strip_top - 12}" width="{right - left}" height="{4 * row_h + 4}" fill="#f6f6f6"/>\n'
    colors = {0: COLORS[0], 1: COLORS[1], 2: COLORS[2], 3: INK, 4: INK}
    for j, k in enumerate((1, 2, 3, 4)):
        body += text(left - 10, strip_top + j * row_h, f'h_{k} = 0', size=12, fill=INK, anchor='end')
    # Lines of the nonzero values.
    for k in (0, 1, 2):
        pts = [(px(W), py(data[W][0][k])) for W in caps if data[W][0][k] > 0]
        if len(pts) > 1:
            body += ('<polyline points="' + ' '.join(f'{x:.1f},{y:.1f}' for x, y in pts) +
                     f'" fill="none" stroke="{colors[k]}" stroke-width="2"/>\n')
    # h_2 jumps from the zero strip to 1 between W = 11 and W = 12.
    first = next(W for W in caps if data[W][0][2] > 0)
    body += (f'<line x1="{px(first - 1):.1f}" y1="{strip_top + row_h:.1f}" x2="{px(first):.1f}" '
             f'y2="{py(data[first][0][2]):.1f}" '
             f'stroke="{colors[2]}" stroke-width="2" stroke-dasharray="5 4"/>\n')
    for W in caps:
        h, stable = data[W]
        for k in range(5):
            if h[k] > 0:
                body += _marker(px(W), py(h[k]), colors[k], stable[k])
            elif k >= 1:
                body += _marker(px(W), strip_top + (k - 1) * row_h, colors[k], stable[k], r=4.5)
    # Direct labels at the right end of each line.
    for k in (0, 1, 2):
        body += text(right + 12, py(data[caps[-1]][0][k]), f'h_{k}', size=13, fill=INK, anchor='start',
                     weight='bold')
    body += text(right + 12, py(data[caps[-1]][0][0]) + 16, f'{data[caps[-1]][0][0]:,}', size=11, fill=MUTED,
                 anchor='start')
    body += text(right + 12, py(data[caps[-1]][0][1]) + 16, f'{data[caps[-1]][0][1]:,}', size=11, fill=MUTED,
                 anchor='start')
    # Note on h_2.
    nx, ny = px(first) - 8, py(data[first][0][2]) - 30
    body += text(nx, ny, 'h_2 was stable at 0 up to W = 11,', size=12, fill=INK, anchor='end')
    body += text(nx, ny + 16, f'then is {data[first][0][2]} at W = {first}', size=12, fill=INK, anchor='end')
    # Legend.
    ly = strip_top + 4 * row_h + 60
    body += _marker(left, ly, INK, True)
    body += text(left + 12, ly, 'stable: equal to h_k one window lower', size=12, anchor='start')
    body += _marker(left + 280, ly, INK, False)
    body += text(left + 292, ly, 'not stable', size=12, anchor='start')
    write('surgery_convergence.svg', svg_document(right + 80, ly + 22, body))


# Ranks h_j and h_stable of the Hopf link's symplectic homology, j = 0..6, at caps 6, 8, ..., 30 with window 2,
# computed by
#
#     from legendrian_links import PlatDiagram
#     from legendrian_links.surgery import compute_symplectic_homology
#     for W in range(6, 31, 2):
#         r = compute_symplectic_homology(PlatDiagram(n_strands=4, front_crossings=[1, 1]), degrees=range(0, 7),
#                                         max_weight=W, window=2)
#         print(W, [r.h[j] for j in range(7)], [r.h_stable[j] for j in range(7)])
#
# (about 5 minutes in all, nearly 4 of them for cap 30). Set RECOMPUTE_CHARTS=1 to recompute.
_S = [True] * 7
HOPF_SH = {
    6: ([2, 2, 2, 0, 0, 0, 0], [True, False, False, True, True, True, True]),
    8: ([2, 2, 2, 0, 0, 0, 0], _S),
    10: ([2, 2, 2, 0, 0, 0, 0], _S),
    12: ([2, 2, 2, 1, 1, 0, 0], [True, True, True, False, False, True, True]),
    14: ([2, 2, 2, 2, 2, 0, 0], [True, True, True, False, False, True, True]),
    16: ([2, 2, 2, 2, 2, 0, 0], _S),
    18: ([2, 2, 2, 2, 2, 0, 0], _S),
    20: ([2, 2, 2, 2, 2, 1, 1], [True, True, True, True, True, False, False]),
    22: ([2, 2, 2, 2, 2, 2, 2], [True, True, True, True, True, False, False]),
    24: ([2, 2, 2, 2, 2, 2, 2], _S),
    26: ([2, 2, 2, 2, 2, 2, 2], _S),
    28: ([2, 2, 2, 2, 2, 2, 2], _S),
    30: ([2, 2, 2, 2, 2, 2, 2], _S),
}


def fig_sh_heatmap():
    """sh_heatmap.svg (README, Symplectic homology): the rank h_j of SH of the Hopf link (the A_2 Milnor fiber) by
    degree j and weight cap, window 2, stable cells outlined. Etgu and Lekili predict rank 2 in every degree j >= 0."""
    data = HOPF_SH
    if _recompute():
        from legendrian_links.surgery import compute_symplectic_homology
        data = {}
        for W in range(6, 31, 2):
            r = compute_symplectic_homology(ll.PlatDiagram(n_strands=4, front_crossings=[1, 1]), degrees=range(7),
                                            max_weight=W, window=2)
            data[W] = ([r.h[j] for j in range(7)], [r.h_stable[j] for j in range(7)])
        assert data == HOPF_SH, data
    caps = sorted(data)
    cw, ch, left, top = 50, 25, 96, 78
    shades = {0: '#f4f4f4', 1: '#c6dcf0', 2: '#7fb0dc'}
    body = text(20, 20, 'Symplectic homology of the Hopf link, window = 2', size=14, weight='bold', anchor='start')
    body += text(left + cw * 3.5, top - 34, 'degree j', size=12, fill=INK)
    for j in range(7):
        body += text(left + cw * (j + 0.5), top - 14, str(j), size=12, fill=MUTED)
    body += text(left - 12, top - 14, 'cap W', size=12, fill=INK, anchor='end')
    for i, W in enumerate(caps):
        y = top + ch * i
        body += text(left - 12, y + ch / 2, str(W), size=12, fill=MUTED, anchor='end')
        h, stable = data[W]
        for j in range(7):
            x = left + cw * j
            body += (f'<rect x="{x + 1}" y="{y + 1}" width="{cw - 2}" height="{ch - 2}" fill="{shades[h[j]]}"/>\n')
            if stable[j]:
                body += (f'<rect x="{x + 2.5}" y="{y + 2.5}" width="{cw - 5}" height="{ch - 5}" fill="none" '
                         f'stroke="{INK}" stroke-width="1.6"/>\n')
            body += text(x + cw / 2, y + ch / 2 + 1, str(h[j]), size=12, fill=INK,
                         weight='bold' if stable[j] else 'normal')
    # The prediction, under the table.
    py = top + ch * len(caps) + 10
    for j in range(7):
        x = left + cw * j
        body += (f'<rect x="{x + 1}" y="{py + 1}" width="{cw - 2}" height="{ch - 2}" fill="white" '
                 f'stroke="{shades[2]}" stroke-width="1.5" stroke-dasharray="4 3"/>\n')
        body += text(x + cw / 2, py + ch / 2 + 1, '2', size=12, fill=INK)
    body += text(left - 12, py + ch / 2, 'predicted', size=12, fill=INK, anchor='end')
    # The cap 8 warning: degrees 3 and 4 stable at 0.
    i8 = caps.index(8)
    x0, y0 = left + cw * 3, top + ch * i8
    body += (f'<rect x="{x0 - 1}" y="{y0 - 1}" width="{2 * cw + 2}" height="{ch + 2}" fill="none" stroke="{COLORS[1]}" '
             f'stroke-width="2.5"/>\n')
    ax = left + cw * 7 + 18
    body += (f'<rect x="{ax - 2}" y="{y0 + ch / 2 - 16}" width="14" height="14" fill="none" stroke="{COLORS[1]}" '
             f'stroke-width="2.5"/>\n')
    notes = [(y0 + ch / 2 - 8, 'Cap 8: degrees 3 and 4 are 0'), (y0 + ch / 2 + 8, 'and stable, but the true rank is 2')]
    for y, s in notes:
        body += text(ax + 20, y, s, size=12, anchor='start')
    body += text(ax, py + ch / 2 - 8, 'Etgü and Lekili, Corollary 42:', size=12, anchor='start')
    body += text(ax, py + ch / 2 + 8, 'rank 2 in every degree j ≥ 0', size=12, anchor='start')
    # Legend.
    ly = py + ch + 26
    body += (f'<rect x="{left}" y="{ly - 9}" width="26" height="18" fill="{shades[2]}"/>\n'
             f'<rect x="{left + 1.5}" y="{ly - 7.5}" width="23" height="15" fill="none" stroke="{INK}" '
             f'stroke-width="1.6"/>\n')
    body += text(left + 34, ly, 'stable: equal to the rank one window lower', size=12, anchor='start')
    body += f'<rect x="{left + 300}" y="{ly - 9}" width="26" height="18" fill="{shades[1]}"/>\n'
    body += text(left + 334, ly, 'not stable', size=12, anchor='start')
    write('sh_heatmap.svg', svg_document(ax + 240, ly + 22, body))


# ---------------------------------------------------------------------------------------------------------------
# The heart-shaped sphere
# ---------------------------------------------------------------------------------------------------------------

def fig_heart_sphere():
    """heart_sphere.svg (README, Poincare polynomials and spectral sequences): an SVG redraw of
    src/legendrian_links/web/static/heart_sphere.png, the heart-shaped sphere with its four critical points, the Morse
    trajectories between them and the filtration levels p = 1 to 4 labeled. The curves are traced from the PNG
    (1200 by 939 pixels) and scaled down."""
    import re
    s, gx, gy = 0.42, 92, 22

    def P(x, y):
        return gx + s * x, gy + s * y

    def scale_path(d):
        nums = [float(v) for v in re.findall(r'-?[0-9.]+', d)]
        it = iter(nums)
        out = re.sub(r'-?[0-9.]+', lambda m: '{}', d)
        pts = []
        for x in it:
            px, py = P(x, next(it))
            pts += [f'{px:.1f}', f'{py:.1f}']
        return out.format(*pts)

    outline = ('M 275 33 C 180 20 140 300 137 590 C 135 800 300 860 550 860 C 800 860 965 800 965 600 '
               'C 965 400 950 320 825 308 C 740 300 705 430 680 480 C 640 560 590 585 550 585 '
               'C 470 570 420 330 390 200 C 360 80 320 33 275 33 Z')
    thick = ['M 275 33 C 280 300 400 560 550 585', 'M 825 308 C 825 470 680 580 550 585',
             'M 550 585 C 620 650 615 780 550 860']
    dotted = 'M 550 585 C 490 650 490 780 550 860'
    body = ''
    levels = [172, 447, 722]  # the lines between the filtration levels, in PNG pixels
    for y in levels:
        x0, py = P(0, y)
        x1, _ = P(1100, y)
        body += f'<line x1="{x0 - 70:.1f}" y1="{py:.1f}" x2="{x1:.1f}" y2="{py:.1f}" stroke="#aaaaaa"/>\n'
    tops = [0] + levels
    bottoms = levels + [939]
    for level, t, b in zip((4, 3, 2, 1), tops, bottoms, strict=True):
        _, py = P(0, (t + b) / 2)
        body += text(gx - 40, py, f'p = {level}', size=13, fill=MUTED)
    body += f'<path d="{scale_path(outline)}" fill="#f3f7fb" stroke="{INK}" stroke-width="1.2"/>\n'
    for d in thick:
        body += f'<path d="{scale_path(d)}" fill="none" stroke="{COLORS[0]}" stroke-width="3.2"/>\n'
    body += (f'<path d="{scale_path(dotted)}" fill="none" stroke="{COLORS[0]}" stroke-width="3" '
             f'stroke-dasharray="2 5" stroke-linecap="round"/>\n')
    points = [('w', 275, 33, 2), ('x', 825, 308, 2), ('y', 550, 585, 1), ('z', 550, 860, 0)]
    for name, x, y, degree in points:
        px, py = P(x, y)
        body += f'<circle cx="{px:.1f}" cy="{py:.1f}" r="6.5" fill="{INK}"/>\n'
        dx, dy = (16, 2) if name != 'z' else (14, 18)
        body += text(px + dx, py + dy, name, size=15, weight='bold', style='italic', anchor='start', halo=True)
        body += text(px + dx + 20, py + dy, f'(degree {degree})', size=12, anchor='start', fill=INK, halo=True)
    write('heart_sphere.svg', svg_document(gx + s * 1200 + 30, gy + s * 939 + 22, body))


# ---------------------------------------------------------------------------------------------------------------
# The results page, annotated
# ---------------------------------------------------------------------------------------------------------------

RESULTS_URL = '/?n_strands=4&crossings=1,1,1&auto_dgas=lch'


def _marked_results_html(html):
    """The results page as it looks after three taps: the term {3}/t0 of d{4} (disk 0, shaded), chord 4 in the chords
    table (circled) and augmentation 2 (its row and column highlighted). WeasyPrint runs no JavaScript, so the classes
    that app.js would set are set here, and the SVG fill and stroke that app.css gives the marks become attributes,
    since WeasyPrint ignores CSS on SVG shapes."""
    import re

    def sub(old, new):
        nonlocal html
        assert old in html, old
        html = html.replace(old, new)

    sub('<path id="disk-0" data-mark="disk-0"', '<path id="disk-0" data-mark="disk-0" fill="rgba(255,153,0,0.45)"')
    html = re.sub(r'(<path id="disk-0" [^>]*?)visibility="hidden"', r'\1visibility="visible"', html)
    sub('<circle class="chord-mark" id="chord-4" data-mark="chord-4" cx="285.0" cy="35.0" r="13" fill="none" '
        'visibility="hidden"/>',
        '<circle class="chord-mark on" id="chord-4" data-mark="chord-4" cx="285.0" cy="35.0" r="13" fill="none" '
        'stroke="#c26401" stroke-width="3" visibility="visible"/>')
    sub('class="disk-term" data-disk="0"', 'class="disk-term on" data-disk="0"')
    sub('class="chord" data-chord="4"', 'class="chord on" data-chord="4"')
    html = html.replace('class="aug" data-aug="2"', 'class="aug on" data-aug="2"')
    html = html.replace('<tr class="aug-row" data-aug="2">', '<tr class="aug-row picked" data-aug="2">')

    def pick(m):
        i, j = m.group(1), m.group(2)
        if (i == '2') != (j == '2') or i == j == '2':
            return m.group(0).replace('<td ', '<td data-picked="1" ', 1)
        return m.group(0)

    html = re.sub(r'<td data-i="(\d+)" data-j="(\d+)"', pick, html)
    # app.css: table.pairs td.picked has this background; a class added to a td that may have class="diagonal"
    # would need parsing, so the attribute is styled in the extra CSS below instead.
    return html


def fig_results_annotated():
    """results_annotated.png (README, What the results page shows): parts of the trefoil's results page with numbered
    callouts. Rendered like make_screenshots.py (Flask test client, WeasyPrint, PyMuPDF), then cut and annotated with
    PIL. Skipped when weasyprint or pymupdf is missing."""
    import io
    import os
    os.environ['LEGENDRIAN_WEB_TIMEOUT'] = '0'
    os.environ['LEGENDRIAN_WEB_STORE'] = 'off'
    try:
        import pymupdf
        import weasyprint
        from PIL import Image, ImageDraw, ImageFont
        from weasyprint.urls import URLFetcherResponse
    except ImportError as e:
        print('skipped results_annotated.png:', e)
        return
    import logging
    logging.getLogger('weasyprint').setLevel(logging.ERROR)
    logging.getLogger('fontTools').setLevel(logging.ERROR)
    import make_screenshots as ms
    client = ms.APP.test_client()
    html = _marked_results_html(client.get(RESULTS_URL).get_data(as_text=True))

    def fetch(address, *args, **kwargs):
        response = client.get(address.replace('http://localhost', ''))
        return URLFetcherResponse(address, body=response.data, headers={'Content-Type': response.mimetype})

    # Show what the print style hides (the export line, Clear marks and the drawing options), and the picks.
    extra = ('.tools { display: flex !important; } '
             'button.clear-marks { display: inline-block !important; width: auto !important; } '
             '.drawing-options { display: block !important; } td[data-picked] { background: #fff1dc; }')
    document = weasyprint.HTML(string=html, base_url='http://localhost/', url_fetcher=fetch)
    pdf = pymupdf.open(stream=document.write_pdf(stylesheets=[weasyprint.CSS(string=ms.PRINT_CSS),
                                                              weasyprint.CSS(string=extra)]), filetype='pdf')
    page = pdf[0]
    zoom = 1.5

    def hit(text_, below=0.0):
        return ms.first_hit(page, text_, below)

    def grab(x0, y0, x1, y1):
        pix = page.get_pixmap(matrix=pymupdf.Matrix(zoom, zoom), clip=pymupdf.Rect(x0, y0, x1, y1))
        return Image.open(io.BytesIO(pix.tobytes('png'))).convert('RGB')

    # The pieces, found from the text on the page, in PDF points (the page is 825 points wide). Each is
    # (left, top, right, bottom).
    first = hit('Legendrian links').y1 + 6
    pieces = {
        'top': (0, first, hit('Edit the').x0 - 10, hit('Knots with classical invariants').y0 - 4),
        'pairs': (14, hit('Table of polynomials by pair').y0 - 4, 345, hit('LCH has 5 augmentations').y0 - 2),
    }
    augs_title = hit('Tap an augmentation')
    pieces['augs'] = (14, hit('{1}', below=augs_title.y1).y0 - 7, 170, hit('5 generators and their').y0 - 2)
    chord_title = hit('Chords are labeled')
    pieces['chords'] = (14, chord_title.y0 - 4, 270, hit('To knot').y1 + 8)
    gen_y0 = hit('LCH generators').y0 - 4
    pieces['gens'] = (14, gen_y0, 760, hit('{5}', below=gen_y0).y1 + 8)
    images = {k: grab(*v) for k, v in pieces.items()}
    margin, gap = 54, 18   # room on the left of each piece for the callouts
    # Layout: the top of the page on the left; the tables of pairs and of augmentations and the chords on the right;
    # the table of generators across the bottom.
    pos = {'top': (margin, gap)}
    rx = margin + images['top'].width + margin
    pos['pairs'] = (rx, gap)
    pos['augs'] = (rx, gap + images['pairs'].height + gap)
    pos['chords'] = (rx, pos['augs'][1] + images['augs'].height + gap)
    right_bottom = pos['chords'][1] + images['chords'].height
    gy = max(gap + images['top'].height, right_bottom) + gap
    pos['gens'] = (margin, gy)
    width = max(rx + max(images[k].width for k in ('pairs', 'augs', 'chords')), margin + images['gens'].width) + gap
    height = gy + images['gens'].height + gap
    out = Image.new('RGB', (width, height), 'white')
    draw = ImageDraw.Draw(out)
    for k, img in images.items():
        x, y = pos[k]
        out.paste(img, (x, y))
        # A thin frame, so that each piece reads as cut from the one page.
        draw.rectangle((x - 3, y - 3, x + img.width + 2, y + img.height + 2), outline='#d0d0d0', width=2)
    try:
        font = ImageFont.truetype('DejaVuSans-Bold.ttf', 25)
    except OSError:
        font = ImageFont.load_default()

    def at(piece, x_pt, y_pt):
        """The pixel position in the picture of a point of the page, given in PDF points, inside a piece."""
        x0, y0 = pieces[piece][:2]
        return pos[piece][0] + (x_pt - x0) * zoom, pos[piece][1] + (y_pt - y0) * zoom

    def callout(n, x, y):
        r = 18
        draw.ellipse((x - r - 3, y - r - 3, x + r + 3, y + r + 3), fill='white')
        draw.ellipse((x - r, y - r, x + r, y + r), fill='#c0392b')
        draw.text((x, y), str(n), fill='white', font=font, anchor='mm')

    def left_of(piece, rect, n):
        """A callout in the margin to the left of a piece, level with rect."""
        callout(n, pos[piece][0] - 28, at(piece, 0, (rect.y0 + rect.y1) / 2)[1])

    # 1 summary, 2 clickable disks and chords, 3 augmentations by number, 4 export, 5 wide drawings
    left_of('top', hit('5 chords.'), 1)
    left_of('top', hit('Export:'), 4)
    left_of('top', hit('Tap a chord below'), 2)
    left_of('top', hit('For a drawing wider'), 5)
    pairs_rows = [r for r in page.search_for('2') if pieces['pairs'][1] < r.y0 < pieces['pairs'][3] and r.x0 < 40]
    left_of('pairs', max(pairs_rows, key=lambda r: r.y0), 3)
    augs_rows = [r for r in page.search_for('2') if pieces['augs'][1] < r.y0 < pieces['augs'][3] and r.x0 < 40]
    left_of('augs', min(augs_rows, key=lambda r: r.y0), 3)
    left_of('chords', hit('From knot', below=chord_title.y1), 2)
    row4 = hit('{4}', below=gen_y0)
    disks_x = hit('Disks, with their terms').x0
    term = min((r for r in page.search_for('{3}/t') if abs(r.y0 - row4.y0) < 6 and r.x0 > disks_x),
               key=lambda r: r.x0)
    callout(2, *at('gens', term.x0 + 6, term.y0 - 12))
    path = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'results_annotated.png')
    out.convert('P', palette=Image.Palette.ADAPTIVE, colors=128).save(path, optimize=True)
    print('wrote', os.path.relpath(path))


# ---------------------------------------------------------------------------------------------------------------
# The life of a web request
# ---------------------------------------------------------------------------------------------------------------

def _box(cx, cy, w, h, lines, fill='#eef4fb', stroke=COLORS[0], rx=9, bold_first=True):
    """A rounded box with lines of text, the first in bold."""
    out = (f'<rect x="{cx - w / 2:.1f}" y="{cy - h / 2:.1f}" width="{w}" height="{h}" rx="{rx}" fill="{fill}" '
           f'stroke="{stroke}" stroke-width="1.4"/>\n')
    y0 = cy - 8 * (len(lines) - 1)
    for i, line in enumerate(lines):
        out += text(cx, y0 + 16 * i, line, size=13 if i == 0 else 12, weight='bold' if (i == 0 and bold_first) else
                    'normal', fill=INK if i == 0 else '#444444')
    return out


def _diamond(cx, cy, w, h, lines):
    """A decision: a diamond with lines of text."""
    pts = f'{cx},{cy - h / 2} {cx + w / 2},{cy} {cx},{cy + h / 2} {cx - w / 2},{cy}'
    out = f'<polygon points="{pts}" fill="#fff7e6" stroke="{COLORS[1]}" stroke-width="1.4"/>\n'
    y0 = cy - 8 * (len(lines) - 1)
    for i, line in enumerate(lines):
        out += text(cx, y0 + 16 * i, line, size=12)
    return out


def _flow_arrow(points, label='', label_at=None, anchor='start', color=INK):
    """An arrow along a polyline, with an optional label."""
    d = 'M ' + ' L '.join(f'{x:.1f} {y:.1f}' for x, y in points)
    out = (f'<path d="{d}" fill="none" stroke="{color}" stroke-width="1.5" '
           f'marker-end="url(#{marker_id(color)})"/>\n')
    if label:
        x, y = label_at
        out += text(x, y, label, size=12, fill=MUTED, anchor=anchor, weight='bold', halo=True)
    return out


def fig_request_lifecycle():
    """request_lifecycle.svg (README, Saved results): what the web app does with a request, from app.py (home,
    get_result, finished_result) and jobs.py (JobRunner, run_with_timeout). The still-computing page reloads itself,
    which is a new request for the same URL: it finds the saved result, or joins the job that is still running."""
    cx = 300
    body = ''
    body += _box(cx, 34, 250, 38, ['A request for a URL'], fill='#f6f6f6', stroke='#999999')
    body += _diamond(cx, 112, 240, 72, ['Are the arguments', 'valid?'])
    body += _box(620, 112, 250, 50, ['Status 400', 'the form, with the reason'], fill='#fdecea', stroke='#c0392b')
    body += _diamond(cx, 218, 260, 84, ['Is a result saved for this', 'URL and this version', 'of the code?'])
    body += _box(620, 218, 250, 50, ['Status 200', 'the saved result, at once'], fill='#e8f5e9', stroke=COLORS[2])
    body += _box(cx, 330, 380, 66, ['The job for this URL', 'joins the running one or starts one, and waits its turn:',
                                    'at most LEGENDRIAN_WEB_JOBS run at once'])
    body += _box(cx, 422, 380, 66, ['A child process computes', 'stopped after LEGENDRIAN_WEB_TIMEOUT seconds',
                                    'or above LEGENDRIAN_WEB_MEMORY_MB'])
    body += _diamond(cx, 528, 270, 84, ['Done within', 'LEGENDRIAN_WEB_WAIT', 'seconds?'])
    body += _box(620, 528, 250, 66, ['Status 202', '"still computing" page,', 'reloads itself every 2 seconds'],
                 fill='#fff7e6', stroke=COLORS[1])
    outcomes = [
        (130, ['Status 200', 'finished: saved and shown'], '#e8f5e9', COLORS[2]),
        (360, ['Status 503', 'stopped by time or memory'], '#fdecea', '#c0392b'),
        (590, ['Status 400 or 500', 'bad input or a failure'], '#fdecea', '#c0392b'),
    ]
    for x, lines, fill, stroke in outcomes:
        body += _box(x, 650, 210, 50, lines, fill=fill, stroke=stroke)
    body += _flow_arrow([(cx, 53), (cx, 74)])
    body += _flow_arrow([(cx + 120, 112), (493, 112)], 'no', (cx + 134, 102))
    body += _flow_arrow([(cx, 148), (cx, 174)], 'yes', (cx - 8, 162), anchor='end')
    body += _flow_arrow([(cx + 130, 218), (493, 218)], 'yes', (cx + 142, 208))
    body += _flow_arrow([(cx, 260), (cx, 295)], 'no', (cx + 8, 278))
    body += _flow_arrow([(cx, 363), (cx, 387)])
    body += _flow_arrow([(cx, 455), (cx, 484)])
    body += _flow_arrow([(cx + 135, 528), (493, 528)], 'no', (cx + 148, 518))
    # The reload is a new request for the same URL: back to the saved-result check.
    body += _flow_arrow([(745, 528), (775, 528), (775, 160), (cx + 40, 160), (cx + 40, 178)], color=COLORS[1])
    body += text(783, 344, 'reload', size=12, fill=COLORS[1], anchor='start', weight='bold')
    body += _flow_arrow([(cx, 570), (cx, 598), (130, 598), (130, 623)], 'yes', (cx + 8, 584))
    body += _flow_arrow([(cx, 598), (360, 598), (360, 623)])
    body += _flow_arrow([(360, 598), (590, 598), (590, 623)])
    body += text(130, 690, 'later visits find it saved', size=12, fill=MUTED)
    body += text(475, 690, 'not saved: the next visit computes again', size=12, fill=MUTED)
    write('request_lifecycle.svg', svg_document(840, 708, body))


def main():
    """Draw this document's figures."""
    fig_grid_conventions()
    fig_t_power_disk()
    fig_surgery_convergence()
    fig_sh_heatmap()
    fig_heart_sphere()
    fig_request_lifecycle()
    fig_results_annotated()
