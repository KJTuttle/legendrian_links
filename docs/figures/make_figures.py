"""Draws the figures of docs/code_explanation.md and the other pages in docs/.

Run from the root of the repository with

    python docs/figures/make_figures.py

The diagrams of links (fronts, resolved diagrams, disks, the disk segment graph) are drawn from the data that
PlatDiagram computes, so they match the code. The other figures (the pipeline, the search tree, the planar diagram
and the spectral sequence) are drawn by hand from the examples in the document.
"""
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.join(HERE, '..', '..', 'src'))
os.environ.setdefault('LEGENDRIAN_LINKS_LOG_LEVEL', 'WARNING')

import itertools
import math

import legendrian_links as ll

COLORS = ['#1f6fb4', '#d9622b', '#2a9d5c', '#8e44ad']
DISK_FILLS = ['#f2c14e', '#7fc8f8', '#f28482', '#b8e0a8']
INK = '#222222'
MUTED = '#777777'
FONT = 'font-family="Helvetica, Arial, sans-serif"'


# ---------------------------------------------------------------------------------------------------------------
# Small SVG helpers
# ---------------------------------------------------------------------------------------------------------------

def marker_id(color):
    """The id of the arrowhead marker drawn in this color."""
    return 'arrow-' + color.lstrip('#')


def markers():
    """The SVG defs with an arrowhead marker for each color."""
    out = '<defs>'
    for color in COLORS + [INK, '#999999']:
        out += (f'<marker id="{marker_id(color)}" viewBox="0 0 10 10" refX="9" refY="5" markerWidth="11" '
                f'markerHeight="11" markerUnits="userSpaceOnUse" orient="auto"><path d="M 0 0 L 10 5 L 0 10 z" '
                f'fill="{color}"/></marker>')
    return out + '</defs>\n'


def svg_document(width, height, body):
    """A whole SVG document of the given size around body."""
    return (
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{width:.0f}" height="{height:.0f}" '
        f'viewBox="0 0 {width:.0f} {height:.0f}" {FONT}>\n'
        f'<rect width="100%" height="100%" fill="white"/>\n'
        + markers() + body + '</svg>\n'
    )


def text(x, y, s, size=13, fill=INK, anchor='middle', weight='normal', style='normal', halo=False):
    """An SVG text element, with the text escaped and an optional white halo behind it."""
    s = s.replace('&', '&amp;').replace('<', '&lt;').replace('>', '&gt;')
    extra = ' stroke="white" stroke-width="4" paint-order="stroke" stroke-linejoin="round"' if halo else ''
    return (f'<text x="{x:.1f}" y="{y:.1f}" font-size="{size}" fill="{fill}" text-anchor="{anchor}" '
            f'font-weight="{weight}" font-style="{style}" dominant-baseline="middle"{extra}>{s}</text>\n')


def write(name, svg):
    """Write an SVG file next to this script."""
    path = os.path.join(HERE, name)
    with open(path, 'w') as f:
        f.write(svg)
    print('wrote', os.path.relpath(path))


# ---------------------------------------------------------------------------------------------------------------
# Geometry of the resolved diagram: each line segment is drawn as a cubic Bezier curve
# ---------------------------------------------------------------------------------------------------------------

class Frame:
    """Maps diagram coordinates (x = column, y = strand height, growing downwards) to pixels."""

    def __init__(self, ox, oy, sx, sy):
        self.ox, self.oy, self.sx, self.sy = ox, oy, sx, sy

    def p(self, pt):
        """The pixel position of a diagram point (x, y)."""
        return (self.ox + self.sx * pt[0], self.oy + self.sy * pt[1])


def is_half(y):
    """Whether y is a half-integer height, where the front has a cusp."""
    return abs(y - round(y)) > 0.25


def bezier(x0, y0, x1, y1):
    """Control points of a strand from (x0, y0) to (x1, y1). Ends at a cusp point (half integer height) leave
    vertically, so that cusps of the front become smooth turns."""
    if is_half(y0):
        return [(x0, y0), (x0, y1), (x0 + 0.4, y1), (x1, y1)]
    if is_half(y1):
        return [(x0, y0), (x1 - 0.4, y0), (x1, y0), (x1, y1)]
    k = 0.45
    return [(x0, y0), (x0 + k, y0), (x1 - k, y1), (x1, y1)]


def ls_bezier(ls):
    """The Bezier control points of a line segment."""
    return bezier(ls.x_left, ls.y_left, ls.x_right, ls.y_right)


def split(b, t=0.5):
    """Split a cubic Bezier curve at parameter t into two curves (de Casteljau)."""
    p0, p1, p2, p3 = b

    def lerp(a, c):
        return (a[0] + (c[0] - a[0]) * t, a[1] + (c[1] - a[1]) * t)

    a, bb, c = lerp(p0, p1), lerp(p1, p2), lerp(p2, p3)
    d, e = lerp(a, bb), lerp(bb, c)
    f = lerp(d, e)
    return [p0, a, d, f], [f, e, c, p3]


def point_at(b, t):
    """The point at parameter t on a cubic Bezier curve."""
    return split(b, t)[0][3]


def reverse(b):
    """The same curve traversed the other way."""
    return list(reversed(b))


def path_d(frame, pieces):
    """SVG path data through a chain of Bezier pieces."""
    pts = [frame.p(q) for q in pieces[0]]
    d = f'M {pts[0][0]:.1f} {pts[0][1]:.1f} '
    for piece in pieces:
        a, b, c = [frame.p(q) for q in piece[1:]]
        d += f'C {a[0]:.1f} {a[1]:.1f} {b[0]:.1f} {b[1]:.1f} {c[0]:.1f} {c[1]:.1f} '
    return d


def crossing_point(chord):
    """The diagram point of a chord's crossing, the middle of its column."""
    return (chord.x + 0.5, chord.y + 0.5)


def draw_resolved(pd, frame, chord_labels=True, arrows=True, base_points=True, chord_label_side=None,
                  stroke=3.0, muted=False, label_size=13):
    """The resolved (Lagrangian) diagram of a PlatDiagram. At each crossing, the top strand of the chord (the one
    with the larger z coordinate) is drawn over the bottom strand."""
    under = {id(c.bottom_line_segment) for c in pd.chords}
    out = ''
    for ls in pd.line_segments:
        color = '#bbbbbb' if muted else COLORS[ls.knot_label % len(COLORS)]
        b = ls_bezier(ls)
        if id(ls) in under:
            # Leave a gap at the crossing, where the top strand passes over.
            left, right = split(b)
            pieces = [[split(left, 0.88)[0]], [split(right, 0.12)[1]]]
        else:
            pieces = [[b]]
        for piece in pieces:
            out += (f'<path d="{path_d(frame, piece)}" fill="none" stroke="{color}" stroke-width="{stroke}" '
                    f'stroke-linecap="round"/>\n')
    if arrows:
        for ls in pd.line_segments:
            if ls.x_left != 0:
                continue
            b = ls_bezier(ls)
            if ls.orientation == 'l':
                b = reverse(b)
            p, q = point_at(b, 0.55), point_at(b, 0.65)
            p, q = frame.p(p), frame.p(q)
            color = '#bbbbbb' if muted else COLORS[ls.knot_label % len(COLORS)]
            out += (f'<path d="M {p[0]:.1f} {p[1]:.1f} L {q[0]:.1f} {q[1]:.1f}" stroke="{color}" stroke-width="0.1" '
                    f'marker-end="url(#{marker_id(color)})" fill="none"/>\n')
    if base_points:
        for ls in pd.line_segments:
            if not ls.t_label:
                continue
            # The base point is the right end of the t-labelled segment, on the line x = 1 (the segment is in
            # column 0).
            p = frame.p((ls.x_right, ls.y_right))
            out += f'<circle cx="{p[0]:.1f}" cy="{p[1]:.1f}" r="4.5" fill="#c0392b"/>\n'
            dy = -12 if ls.y_right < ls.y_left else 12
            out += text(p[0] - 9, p[1] + dy, f't{ls.knot_label}', size=12, fill='#c0392b', anchor='end', halo=True)
    if chord_labels:
        for c in pd.chords:
            x, y = frame.p(crossing_point(c))
            side = chord_label_side(c) if chord_label_side else 'below'
            dy = 0.34 * frame.sy if side == 'below' else -0.34 * frame.sy
            out += text(x, y + dy, f'{{{c.x}}}', size=label_size, weight='bold', halo=True)
    return out


def disk_boundary_pieces(disk):
    """Bezier pieces of the boundary of a disk, read from its disk segments: the top boundary from left to right,
    then the bottom boundary from right to left."""
    top, bottom = [], []
    for ds in disk.disk_segments:
        corner = ds.corner
        if corner == 'l':
            top.append(split(ls_bezier(ds.top_right_ls))[1])
            bottom.append(split(ls_bezier(ds.bottom_right_ls))[1])
        elif corner == 'r':
            top.append(split(ls_bezier(ds.top_left_ls))[0])
            bottom.append(split(ls_bezier(ds.bottom_left_ls))[0])
        elif corner == 'u':
            top.append(split(ls_bezier(ds.top_left_ls))[0])
            top.append(split(ls_bezier(ds.top_right_ls))[1])
            bottom.append(ls_bezier(ds.bottom_left_ls))
        elif corner == 'd':
            top.append(ls_bezier(ds.top_left_ls))
            bottom.append(split(ls_bezier(ds.bottom_left_ls))[0])
            bottom.append(split(ls_bezier(ds.bottom_right_ls))[1])
        else:
            top.append(ls_bezier(ds.top_left_ls))
            bottom.append(ls_bezier(ds.bottom_left_ls))
    return top + [reverse(b) for b in reversed(bottom)]


# Where the sign of a corner is drawn, in pixels from the crossing, towards the disk.
CORNER_OFFSETS = {'l': (1, 0), 'r': (-1, 0), 'u': (0, 1), 'd': (0, -1)}


def draw_disk_fill(disk, frame, fill, opacity=0.6):
    """An SVG path filling the region of a disk."""
    d = path_d(frame, disk_boundary_pieces(disk)) + 'Z'
    return f'<path d="{d}" fill="{fill}" fill-opacity="{opacity}" stroke="none"/>\n'


def sign_mark(x, y, sign, size=17):
    """A bold plus or minus sign centred at (x, y), for sign '+' or '-'. The minus is drawn as a bar of the same
    weight as the plus, on a white halo."""
    if sign == '+':
        return text(x, y, '+', size=size, weight='bold', halo=True)
    w, h = 0.62 * size, 0.17 * size
    return (f'<rect x="{x - w / 2 - 2:.1f}" y="{y - h / 2 - 2:.1f}" width="{w + 4:.1f}" height="{h + 4:.1f}" rx="2" '
            f'fill="white"/>\n'
            f'<rect x="{x - w / 2:.1f}" y="{y - h / 2:.1f}" width="{w:.1f}" height="{h:.1f}" fill="{INK}"/>\n')


def draw_disk(disk, frame, fill=None, signs=True, offset=14, sign_size=17):
    """The outline of a disk and the signs of its corners, each drawn offset pixels from its crossing towards the
    disk. Draw draw_disk_fill first, under the diagram."""
    d = path_d(frame, disk_boundary_pieces(disk)) + 'Z'
    out = f'<path d="{d}" fill="none" stroke="{INK}" stroke-width="1.3"/>\n'
    if signs:
        for dc in disk.disk_corners:
            cx, cy = frame.p(crossing_point(dc.chord))
            ox, oy = CORNER_OFFSETS[dc.corner]
            out += sign_mark(cx + offset * ox, cy + offset * oy, dc.pos_neg, size=sign_size)
    return out


def column_guides(pd, frame, top=-0.6, bottom=None, labels=True):
    """Dashed vertical lines at the column boundaries, with the column numbers on top when labels is set."""
    bottom = pd.n_strands - 0.4 if bottom is None else bottom
    out = ''
    for x in range(pd.max_x_right + 1):
        (px, py0), (_, py1) = frame.p((x, top)), frame.p((x, bottom))
        out += (f'<line x1="{px:.1f}" y1="{py0:.1f}" x2="{px:.1f}" y2="{py1:.1f}" stroke="#cccccc" '
                f'stroke-dasharray="4 4"/>\n')
    if labels:
        for x in range(pd.max_x_right):
            px, py = frame.p((x + 0.5, bottom))
            out += text(px, py + 10, f'x = {x}', size=11, fill=MUTED)
    return out


# ---------------------------------------------------------------------------------------------------------------
# Fronts of plats
# ---------------------------------------------------------------------------------------------------------------

def plat_front_paths(n_strands, front_crossings):
    """The front of a plat as a list of (strand index at the left, list of Bezier pieces), one per strand piece
    between two cusps. Columns: 0 holds the left cusps, then one per crossing, then the right cusps."""
    n_cols = len(front_crossings)
    # position[s] = the height at which the strand that started at height s is now
    pieces = []
    heights = list(range(n_strands))  # heights[i] = height of the i-th strand piece
    curves = [[] for _ in range(n_strands)]
    for i in range(n_strands):
        cusp_y = (i // 2) * 2 + 0.5
        sign = -1 if i % 2 == 0 else 1
        curves[i].append([(0, cusp_y), (0.45, cusp_y), (0.55, cusp_y + sign * 0.5), (1, cusp_y + sign * 0.5)])
    for col, k in enumerate(front_crossings, start=1):
        for i in range(n_strands):
            y = heights[i]
            if y == k:
                ny = k + 1
            elif y == k + 1:
                ny = k
            else:
                ny = y
            curves[i].append(bezier(col, y, col + 1, ny))
            heights[i] = ny
    end = n_cols + 1
    for i in range(n_strands):
        y = heights[i]
        cusp_y = (y // 2) * 2 + 0.5
        curves[i].append([(end, y), (end + 0.45, y), (end + 0.55, cusp_y), (end + 1, cusp_y)])
        pieces.append((i, curves[i]))
    return pieces, end + 1


def front_components(n_strands, front_crossings):
    """Component label of each strand piece of the front, by following cusps."""
    pieces, _ = plat_front_paths(n_strands, front_crossings)
    right_height = {}
    for i, curve in pieces:
        right_height[i] = curve[-1][0][1]
    parent = list(range(n_strands))

    def find(a):
        while parent[a] != a:
            a = parent[a]
        return a

    for i in range(0, n_strands, 2):
        parent[find(i + 1)] = find(i)
    by_right = {}
    for i in range(n_strands):
        by_right.setdefault(int(right_height[i]) // 2, []).append(i)
    for pair in by_right.values():
        parent[find(pair[1])] = find(pair[0])
    roots = []
    labels = {}
    for i in range(n_strands):
        r = find(i)
        if r not in roots:
            roots.append(r)
        labels[i] = roots.index(r)
    return labels


def draw_front(n_strands, front_crossings, frame, stroke=3.0):
    """The front projection of a plat, each component in its own color."""
    pieces, _ = plat_front_paths(n_strands, front_crossings)
    labels = front_components(n_strands, front_crossings)
    out = ''
    for i, curve in pieces:
        d = path_d(frame, curve)
        out += (f'<path d="{d}" fill="none" stroke="{COLORS[labels[i] % len(COLORS)]}" stroke-width="{stroke}" '
                f'stroke-linecap="round" stroke-linejoin="round"/>\n')
    return out


# ---------------------------------------------------------------------------------------------------------------
# The figures
# ---------------------------------------------------------------------------------------------------------------

def fig_pipeline():
    """pipeline.svg: the steps from the input diagram to the DGAs and their invariants."""
    note = '#444444'
    boxes = {
        'grid': (105, 30, 'grid diagram', '', 190),
        'input': (360, 30, 'n_strands, front_crossings', '', 215),
        'pd': (360, 115, 'PlatDiagram', 'plat_diagram.py, front.py, disks.py', 230),
        'rulings': (115, 115, 'Rulings (on the front)', 'rulings.py', 190),
        'lch': (130, 245, 'LCH DGA', 'lch.py', 215),
        'rsft': (360, 245, 'RSFT DGA (PDA)', 'rsft.py, pda.py', 215),
        'quiver': (610, 245, 'QuiverDGA', 'surgery/quiver_dga.py, cancel.py', 230),
        'dga': (245, 360, 'algebra.DGA', 'algebra/dga.py', 215),
        'cyc': (495, 360, 'Cyclic complex', 'surgery/cyclic_complex.py', 215),
        'hh': (735, 360, 'Hochschild complex', 'surgery/hochschild.py', 215),
        'hom': (290, 495, 'Homotopy, augmentation category', 'algebra/homotopy.py, aug_category.py', 290),
    }
    h = 52
    body = ''
    for key, (cx, cy, title, sub, w) in boxes.items():
        fill = '#eef4fb' if key not in ('input', 'grid') else '#f6f6f6'
        body += (f'<rect x="{cx - w / 2}" y="{cy - h / 2}" width="{w}" height="{h}" rx="9" fill="{fill}" '
                 f'stroke="{COLORS[0]}" stroke-width="1.5"/>\n')
        if sub:
            body += text(cx, cy - 9, title, size=15, weight='bold')
            body += text(cx, cy + 12, sub, size=12, fill=note)
        else:
            body += text(cx, cy, title, size=14, style='italic')

    def arrow(x1, y1, x2, y2):
        return (f'<line x1="{x1}" y1="{y1}" x2="{x2}" y2="{y2}" stroke="{INK}" stroke-width="1.5" '
                f'marker-end="url(#arrow-222222)"/>\n')

    body += arrow(200, 30, 250, 30)
    body += text(225, 18, 'to_plat', size=12, fill=note)
    body += arrow(360, 56, 360, 89)
    body += arrow(245, 115, 212, 115)
    body += arrow(330, 141, 150, 219)
    body += arrow(360, 141, 360, 219)
    body += arrow(390, 141, 590, 219)
    body += text(530, 168, 'integer LCH DGA', size=12, fill=note, halo=True)
    body += arrow(150, 271, 225, 334)
    body += arrow(350, 271, 265, 334)
    body += arrow(590, 271, 515, 334)
    body += arrow(630, 271, 715, 334)
    body += arrow(300, 386, 300, 469)
    # What PlatDiagram computes
    notes = ['resolved diagram, chords', 'components, orientations, base points', 'tb, rot, linking numbers',
             'Maslov potentials, gradings', 'disk segment graph, disks']
    for i, s in enumerate(notes):
        body += text(485, 84 + 15 * i, '• ' + s, size=12, fill=INK, anchor='start')
    rulings_notes = ['ruling polynomial', 'augmentation counts over F_q']
    for i, s in enumerate(rulings_notes):
        body += text(30, 158 + 15 * i, '• ' + s, size=12, fill=INK, anchor='start')
    dga_notes = ['augmentations (polynomials.py)', '(bi)linearized homology', 'spectral sequences']
    for i, s in enumerate(dga_notes):
        body += text(40, 405 + 15 * i, '• ' + s, size=12, fill=INK, anchor='start')
    cyc_notes = ['ranks by action weight', 'bounds on CH after surgery', 'growth profiles']
    for i, s in enumerate(cyc_notes):
        body += text(450, 405 + 15 * i, '• ' + s, size=12, fill=INK, anchor='start')
    hh_notes = ['symplectic homology', 'also with 1-handles']
    for i, s in enumerate(hh_notes):
        body += text(665, 405 + 15 * i, '• ' + s, size=12, fill=INK, anchor='start')
    write('pipeline.svg', svg_document(860, 540, body))


def fig_plat_anatomy():
    """plat_anatomy.svg (describing_links.md): how the numbers of a plat are read, on the trefoil n_strands=4,
    crossings=1,1,1. Left, the front with strand positions and crossing positions; right, the resolved diagram that the
    web page draws, with its columns, chords and base point. The right cusps of the front and the chords {4} and {5}
    that Ng's resolution adds for them are circled in orange."""
    trefoil = ll.PlatDiagram(n_strands=4, front_crossings=[1, 1, 1])
    cusp_color = COLORS[1]
    body = ''
    ox1, oy, sx, sy = 122, 86, 56, 52
    f1 = Frame(ox1, oy, sx, sy)
    body += text(ox1 + sx * 2.5, 24, 'Front (x, z): what you type', size=15, weight='bold')
    body += draw_front(4, [1, 1, 1], f1)
    for s in range(4):
        body += text(ox1 + sx * 5 + 12, oy + sy * s, f'strand {s}', size=12, fill=MUTED, anchor='start')
    for k in range(3):
        px, py = ox1 - 34, oy + sy * (k + 0.5)
        body += (f'<rect x="{px - 11}" y="{py - 11}" width="22" height="22" rx="4" fill="#f6f6f6" '
                 f'stroke="#bbbbbb"/>\n')
        body += text(px, py, str(k), size=13, weight='bold')
    body += text(ox1 - 34, oy + sy * 3.05, 'crossing', size=12, fill=MUTED)
    body += text(ox1 - 34, oy + sy * 3.05 + 15, 'positions', size=12, fill=MUTED)
    for col in range(1, 4):
        px, py = f1.p((col + 0.5, 1.5))
        body += f'<circle cx="{px:.1f}" cy="{py:.1f}" r="13" fill="none" stroke="{INK}" stroke-dasharray="3 3"/>\n'
    # The right cusps, at the right end of the front (column 5), between strands 0, 1 and strands 2, 3.
    for y in (0.5, 2.5):
        px, py = f1.p((5, y))
        body += (f'<circle cx="{px - 4:.1f}" cy="{py:.1f}" r="15" fill="none" stroke="{cusp_color}" '
                 f'stroke-width="2" stroke-dasharray="4 3"/>\n')
    body += text(ox1 + sx * 2.5, oy + sy * 3.75, 'front_crossings = [1, 1, 1]: three crossings,', size=12)
    body += text(ox1 + sx * 2.5, oy + sy * 3.75 + 17, 'each at position 1 (between strands 1 and 2)', size=12,
                 fill=MUTED)
    body += text(ox1 + sx * 0.5, oy - 32, 'left cusps', size=12, fill=MUTED)
    body += text(ox1 + sx * 4.6, oy - 32, 'right cusps', size=12, fill=cusp_color, weight='bold')

    ox2 = ox1 + sx * 5 + 150
    cw = 52
    # The resolve arrow between the panels, as in unknot_resolution.svg.
    ax = ox1 + sx * 5 + 76
    body += (f'<path d="M {ax} {oy + sy * 1.5:.0f} L {ax + 50} {oy + sy * 1.5:.0f}" stroke="#999999" '
             f'stroke-width="2" marker-end="url(#arrow-999999)"/>\n')
    body += text(ax + 25, oy + sy * 1.5 - 15, 'resolve', size=12, fill=MUTED)
    f2 = Frame(ox2, oy, cw, sy)
    width_cols = trefoil.max_x_right
    body += text(ox2 + cw * width_cols / 2, 24, 'Resolved diagram (x, y)', size=15, weight='bold')
    body += column_guides(trefoil, f2, top=-0.5, bottom=3.4)
    body += draw_resolved(trefoil, f2, chord_label_side=lambda c: 'below' if c.y >= 1 else 'above')
    for c in trefoil.chords:
        if c.x in (4, 5):
            px, py = f2.p(crossing_point(c))
            body += (f'<circle cx="{px:.1f}" cy="{py:.1f}" r="15" fill="none" stroke="{cusp_color}" '
                     f'stroke-width="2" stroke-dasharray="4 3"/>\n')
    cap = oy + sy * 3.4 + 34
    body += text(ox2 + cw * width_cols / 2, cap, '{4}, {5}: one chord per right cusp', size=13,
                 fill=cusp_color, weight='bold')
    body += text(ox2 + cw * width_cols / 2, cap + 18,
                 'chords {x} are named by their column x; t0 is the base point,', size=12, fill=MUTED)
    body += text(ox2 + cw * width_cols / 2, cap + 34, 'arrows show the orientation', size=12, fill=MUTED)
    write('plat_anatomy.svg', svg_document(ox2 + cw * width_cols + 25, cap + 50, body))


def fig_polyfillable():
    """polyfillable.svg: the front and resolved diagram of the polyfillable link (6 strands, crossings 3,1,2,2,1,3,3),
    the running example of the planar diagram algebra."""
    poly = ll.PlatDiagram(n_strands=6, front_crossings=[3, 1, 2, 2, 1, 3, 3])
    body = ''
    fx = 85
    f1 = Frame(fx, 70, 46, 40)
    body += text(fx + 46 * 4.5, 25, 'front_crossings = [3, 1, 2, 2, 1, 3, 3]', size=15, weight='bold')
    body += draw_front(6, [3, 1, 2, 2, 1, 3, 3], f1)
    for s in range(6):
        body += text(fx - 10, 70 + 40 * s, f'strand {s}', size=11, fill=MUTED, anchor='end')
    ox = fx + 46 * 9 + 60
    f2 = Frame(ox, 70, 46, 40)
    body += text(ox + 46 * poly.max_x_right / 2, 25, 'Resolved diagram, chords {1} to {10}', size=15, weight='bold')
    body += column_guides(poly, f2, top=-0.5, bottom=5.4, labels=False)
    body += draw_resolved(poly, f2, chord_label_side=lambda c: 'below' if c.y >= 2 else 'above')
    write('polyfillable.svg', svg_document(ox + 46 * poly.max_x_right + 40, 70 + 40 * 5.6, body))


def fig_trefoil_potentials():
    """trefoil_potentials.svg: the Maslov potential of every line segment of the trefoil's resolved diagram, after
    parity normalization, with the base point. Under each crossing is its grading |{k}| (from pd.lch_generators),
    and at {4} the two potentials that give it are ringed in orange: |{4}| = 0 - (-1) = 1."""
    trefoil = ll.PlatDiagram(n_strands=4, front_crossings=[1, 1, 1])
    trefoil.set_lch(coeff_mod=2, lazy_augs=True, lazy_bilin=True)
    grading = {g.chord.x: g.grading for g in trefoil.lch_generators}
    callout = COLORS[1]
    chord4 = next(c for c in trefoil.chords if c.x == 4)
    ringed = {id(chord4.top_line_segment), id(chord4.bottom_line_segment)}
    body = ''
    f = Frame(40, 70, 80, 62)
    body += text(40 + 80 * trefoil.max_x_right / 2, 25, 'Maslov potentials and gradings of the trefoil', size=15,
                 weight='bold')
    body += column_guides(trefoil, f, top=-0.5, bottom=3.75)
    body += draw_resolved(trefoil, f, chord_labels=False)
    for ls in trefoil.line_segments:
        if ls.maslov_potential is None:
            continue
        x, y = f.p(point_at(ls_bezier(ls), 0.25))
        ring = (callout, 2.5) if id(ls) in ringed else (MUTED, 1)
        body += (f'<circle cx="{x:.1f}" cy="{y:.1f}" r="10" fill="white" stroke="{ring[0]}" '
                 f'stroke-width="{ring[1]}"/>\n')
        body += text(x, y, str(ls.maslov_potential), size=12, weight='bold')
    # The grading of each chord, under its crossing: top strand's potential minus bottom strand's.
    for c in trefoil.chords:
        top, bottom = c.top_line_segment.maslov_potential, c.bottom_line_segment.maslov_potential
        assert grading[c.x] == top - bottom
        x, y = f.p((c.x + 0.5, c.y + 0.5))
        dy = {4: 0.8, 5: 0.78}.get(c.x, 0.85)
        color = callout if c.x == 4 else INK
        body += text(x, y + dy * f.sy, f'|{{{c.x}}}| = {grading[c.x]}', size=13, weight='bold', fill=color,
                     halo=True)
    x4, y4 = f.p((4.5, 0.5))
    body += f'<circle cx="{x4:.1f}" cy="{y4:.1f}" r="7" fill="none" stroke="{callout}" stroke-width="2"/>\n'
    note_y = 70 + 62 * 3.75 + 36
    body += text(40 + 80 * trefoil.max_x_right / 2, note_y,
                 f'At {{4}}: top strand 0, bottom strand −1, so |{{4}}| = 0 − (−1) = {grading[4]}', size=13,
                 fill=callout, weight='bold')
    write('trefoil_potentials.svg', svg_document(40 + 80 * trefoil.max_x_right + 40, note_y + 24, body))


def fig_trefoil_all_disks():
    """trefoil_all_disks.svg (trefoil walkthrough): all 10 disks of the trefoil with their positive and negative
    corners, one row per family and coloured by family: disks 0-2 (from {4}), 3-5 (from {5}), 8-9 (no negative
    corner), and 6-7 in grey (two positive corners, not counted by LCH)."""
    trefoil = ll.PlatDiagram(n_strands=4, front_crossings=[1, 1, 1])
    family_fill = {0: DISK_FILLS[0], 1: DISK_FILLS[0], 2: DISK_FILLS[0], 3: DISK_FILLS[1], 4: DISK_FILLS[1],
                   5: DISK_FILLS[1], 6: '#dddddd', 7: '#dddddd', 8: DISK_FILLS[3], 9: DISK_FILLS[3]}
    rows = [[0, 1, 2], [3, 4, 5], [8, 9], [6, 7]]
    body = ''
    sx, sy = 40, 34
    panel_w = sx * trefoil.max_x_right + 30
    panel_h = sy * 3.4 + 62
    for row, disks in enumerate(rows):
        for col, k in enumerate(disks):
            disk = trefoil.disks[k]
            ox, oy = 25 + col * (panel_w + 20), 52 + row * panel_h
            f = Frame(ox, oy, sx, sy)
            pos = ''.join(f'{{{dc.chord.x}}}' for dc in disk.disk_corners if dc.pos_neg == '+')
            neg = ''.join(f'{{{dc.chord.x}}}' for dc in disk.disk_corners if dc.pos_neg == '-') or '1'
            title = f'Disk {k}: {pos} → {neg}' if disk.is_lch() else f'Disk {k}: positive corners {pos}, not in LCH'
            body += text(ox + sx * trefoil.max_x_right / 2, oy - 30, title, size=13, weight='bold',
                         fill=INK if disk.is_lch() else MUTED)
            body += draw_disk_fill(disk, f, family_fill[k], opacity=0.7)
            # Chord labels go on the side away from the disk's corner signs.
            sides = {dc.chord.x: 'above' if dc.corner == 'u' else 'below' for dc in disk.disk_corners
                     if dc.corner in 'ud'}
            body += draw_resolved(trefoil, f, arrows=False, base_points=True, label_size=11, stroke=2.2,
                                  chord_label_side=lambda c, sides=sides: sides.get(
                                      c.x, 'below' if c.y >= 1 else 'above'))
            body += draw_disk(disk, f, signs=True, offset=13, sign_size=18)
    height = 52 + (len(rows) - 1) * panel_h + sy * 3 + 30
    write('trefoil_all_disks.svg', svg_document(30 + 3 * (panel_w + 20), height, body))


def fig_hopf_front_and_resolution():
    """hopf_front_and_resolution.svg: the Hopf link's front and its Lagrangian resolution."""
    hopf = ll.PlatDiagram(n_strands=4, front_crossings=[1, 1])
    body = ''
    fx = 90
    f1 = Frame(fx, 70, 68, 48)
    body += text(fx + 68 * 2, 25, 'Front (x, z)', size=15, weight='bold')
    body += draw_front(4, [1, 1], f1)
    for s in range(4):
        body += text(fx - 10, 70 + 48 * s, f'strand {s}', size=11, fill=MUTED, anchor='end')
    for x in range(4):
        px = fx + 68 * (x + 0.5)
        body += text(px, 70 + 48 * 3.6, ['cusps', '1', '1', 'cusps'][x], size=11, fill=MUTED)
    body += text(fx + 68 * 2, 70 + 48 * 4.1, 'front_crossings = [1, 1]', size=12, fill=MUTED)

    ox = 450
    f2 = Frame(ox, 70, 62, 48)
    body += text(ox + 62 * 3, 25, 'Resolved diagram (x, y)', size=15, weight='bold')
    body += column_guides(hopf, f2, top=-0.5, bottom=3.5)
    body += draw_resolved(hopf, f2, chord_label_side=lambda c: 'below' if c.y >= 1 else 'above')
    write('hopf_front_and_resolution.svg', svg_document(ox + 62 * 6 + 40, 290, body))


def fig_unknot_resolution():
    """unknot_resolution.svg: the unknot's front and its Lagrangian resolution."""
    unknot = ll.PlatDiagram(n_strands=2, front_crossings=[])
    body = ''
    f1 = Frame(100, 65, 80, 60)
    _, front_cols = plat_front_paths(2, [])
    body += text(100 + 80 * front_cols / 2, 22, 'Front', size=15, weight='bold')
    body += draw_front(2, [], f1)
    body += text(100 - 8, 65 + 30, 'left cusp', size=11, fill=MUTED, anchor='end')
    body += text(100 + 80 * front_cols + 8, 65 + 30, 'right cusp', size=11, fill=MUTED, anchor='start')

    body += ('<path d="M 365 95 L 415 95" stroke="#999999" stroke-width="2" marker-end="url(#arrow-999999)"/>\n')
    body += text(390, 80, 'resolve', size=11, fill=MUTED)

    ox = 450
    f2 = Frame(ox, 65, 80, 60)
    body += text(ox + 80 * 1.5, 22, 'Resolved diagram', size=15, weight='bold')
    body += column_guides(unknot, f2, top=-0.4, bottom=1.5)
    body += draw_resolved(unknot, f2, chord_label_side=lambda c: 'above')
    write('unknot_resolution.svg', svg_document(ox + 80 * 3 + 40, 190, body))


def fig_corners():
    """The four kinds of corner. In each panel the shaded region is the disk near the crossing. The over-strand is
    the descending one, as top_line_segment goes down from height y to y + 1 (heights grow downwards). The arrow
    shows the direction the corner points: the tip of the disk at the crossing, away from the shaded quadrant."""
    panels = [
        ('l', 'positive', 'the disk starts here', 'right quadrant', (1, 0)),
        ('r', 'positive', 'the disk ends here', 'left quadrant', (-1, 0)),
        ('u', 'negative', 'on the top boundary', 'lower quadrant', (0, 1)),
        ('d', 'negative', 'on the bottom boundary', 'upper quadrant', (0, -1)),
    ]
    body = ''
    pw = 170
    for i, (name, sign, words, quadrant, (dx, dy)) in enumerate(panels):
        cx, cy = 20 + pw * i + pw / 2, 110
        a, b = 62, 44
        if dx:
            pts = [(cx, cy), (cx + dx * a, cy - b), (cx + dx * a, cy + b)]
        else:
            pts = [(cx, cy), (cx - a, cy + dy * b), (cx + a, cy + dy * b)]
        fill = DISK_FILLS[0] if sign == 'positive' else DISK_FILLS[1]
        body += ('<polygon points="' + ' '.join(f'{p:.0f},{q:.0f}' for p, q in pts) +
                 f'" fill="{fill}" fill-opacity="0.65"/>\n')
        # The rising strand passes under: draw it first, then the white halo and the descending over-strand.
        body += (f'<line x1="{cx - a}" y1="{cy + b}" x2="{cx + a}" y2="{cy - b}" stroke="{COLORS[0]}" '
                 f'stroke-width="3"/>\n')
        body += (f'<line x1="{cx - a}" y1="{cy - b}" x2="{cx + a}" y2="{cy + b}" stroke="white" '
                 f'stroke-width="10"/>\n')
        body += (f'<line x1="{cx - a}" y1="{cy - b}" x2="{cx + a}" y2="{cy + b}" stroke="{COLORS[0]}" '
                 f'stroke-width="3"/>\n')
        sx, sy = cx + dx * 40, cy + dy * 30
        body += sign_mark(sx, sy, '+' if sign == 'positive' else '-', size=22)
        # The arrow: from the crossing in the direction the corner's tip points, away from the disk.
        bx, by, ax, ay = cx - dx * 12, cy - dy * 10, cx - dx * 54, cy - dy * 40
        body += (f'<line x1="{bx:.0f}" y1="{by:.0f}" x2="{ax:.0f}" y2="{ay:.0f}" stroke="{INK}" stroke-width="1.8" '
                 f'marker-end="url(#{marker_id(INK)})"/>\n')
        body += text(cx, 25, f"'{name}'", size=17, weight='bold')
        body += text(cx, 45, 'points ' + {'l': 'left', 'r': 'right', 'u': 'up', 'd': 'down'}[name], size=12,
                     fill=MUTED)
        body += text(cx, 183, f'{sign} corner', size=13)
        body += text(cx, 201, words, size=12, fill=MUTED)
        body += text(cx, 218, f'disk in the {quadrant}', size=12, fill=MUTED)
    body += f'<rect x="20" y="236" width="14" height="14" fill="{DISK_FILLS[0]}" fill-opacity="0.65"/>\n'
    body += text(40, 243, 'positive (left and right quadrants)', size=12, anchor='start')
    body += f'<rect x="250" y="236" width="14" height="14" fill="{DISK_FILLS[1]}" fill-opacity="0.65"/>\n'
    body += text(270, 243, 'negative (upper and lower quadrants)', size=12, anchor='start')
    body += text(505, 243, 'over-strand: the descending one', size=12, anchor='start', fill=MUTED)
    write('corners.svg', svg_document(40 + 4 * pw, 262, body))


def fig_trefoil_disks():
    """trefoil_disks.svg: the trefoil's disks that start at the first vertex of the disk graph."""
    trefoil = ll.PlatDiagram(n_strands=4, front_crossings=[1, 1, 1])
    g = trefoil.disk_graph
    paths = g.compute_paths_from_vertex(0)
    body = ''
    sx, sy = 58, 44
    panel_w = sx * trefoil.max_x_right + 40
    panel_h = 255
    # One panel per row, so that the labels stay legible at the width of a rendered page.
    for i, (disk_index, path) in enumerate(zip([0, 1, 2], paths, strict=False)):
        disk = trefoil.disks[disk_index]
        ox, oy = 30, 75 + i * panel_h
        f = Frame(ox, oy, sx, sy)
        word = ''.join(f'{{{dc.chord.x}}}' for dc in disk.disk_corners if dc.pos_neg == '-')
        pos = ''.join(f'{{{dc.chord.x}}}' for dc in disk.disk_corners if dc.pos_neg == '+')
        body += text(ox + sx * trefoil.max_x_right / 2, oy - 55, f'Disk {disk_index}: {pos} → {word}', size=15,
                     weight='bold')
        body += text(ox + sx * trefoil.max_x_right / 2, oy - 35, 'path ' + ', '.join(map(str, path)), size=12,
                     fill=MUTED)
        body += column_guides(trefoil, f, top=-0.4, bottom=3.4)
        body += draw_disk_fill(disk, f, DISK_FILLS[i])
        body += draw_resolved(trefoil, f, arrows=False, base_points=False, label_size=12,
                              chord_label_side=lambda c: 'below' if c.y >= 1 else 'above')
        body += draw_disk(disk, f, DISK_FILLS[i])
    write('trefoil_disks.svg', svg_document(panel_w + 30, 75 + 2 * panel_h + sy * 3.4 + 30, body))


def fig_disk_graph():
    """trefoil_disk_graph.svg: the trefoil's disk segment graph and the paths that give its disks."""
    trefoil = ll.PlatDiagram(n_strands=4, front_crossings=[1, 1, 1])
    g = trefoil.disk_graph
    paths = g.compute_paths_from_vertex(0)
    def heights(v):
        # The heights of the top and bottom boundary strands at the segment's left end (at its right end when it
        # starts at a cusp, where the left end is a point)
        left = v.left_y_values
        values = left if None not in left and left[0] != left[1] else v.right_y_values
        return tuple(values)

    cols = {}
    for i, v in enumerate(g.vertices):
        cols.setdefault(v.x, []).append(i)
    for idxs in cols.values():
        idxs.sort(key=lambda i: (heights(g.vertices[i]), i))  # top to bottom, as in the diagram
    col_w, row_h, ox, oy = 115, 34, 60, 60
    pos = {}
    max_rows = max(len(v) for v in cols.values())
    for x, idxs in cols.items():
        top = oy + (max_rows - len(idxs)) * row_h / 2
        for r, i in enumerate(idxs):
            pos[i] = (ox + col_w * x, top + r * row_h)
    on_path = {}
    for k, path in enumerate(paths):
        for a, b in itertools.pairwise(path):
            on_path.setdefault((a, b), []).append(k)
    body = ''
    for a, b in g.edges:
        if (a, b) in on_path:
            continue
        (x1, y1), (x2, y2) = pos[a], pos[b]
        body += f'<line x1="{x1}" y1="{y1}" x2="{x2}" y2="{y2}" stroke="#cfcfcf" stroke-width="1.2"/>\n'
    path_colors = ['#d99a00', '#2b8fd6', '#d8434a']
    for (a, b), ks in on_path.items():
        (x1, y1), (x2, y2) = pos[a], pos[b]
        for j, k in enumerate(ks):
            # Paths sharing an edge are drawn side by side, 6 px apart, offset perpendicular to the edge.
            off = (j - (len(ks) - 1) / 2) * 6
            length = math.hypot(x2 - x1, y2 - y1)
            nx, ny = -(y2 - y1) / length * off, (x2 - x1) / length * off
            body += (f'<line x1="{x1 + nx:.1f}" y1="{y1 + ny:.1f}" x2="{x2 + nx:.1f}" y2="{y2 + ny:.1f}" '
                     f'stroke="{path_colors[k]}" stroke-width="2.5"/>\n')
    for i, v in enumerate(g.vertices):
        x, y = pos[i]
        initial, terminal = g.vertex_is_initial(i), g.vertex_is_terminal(i)
        stroke = '#2a9d5c' if initial else ('#8e44ad' if terminal else '#999999')
        width = 2.5 if (initial or terminal) else 1
        body += f'<circle cx="{x}" cy="{y}" r="11" fill="white" stroke="{stroke}" stroke-width="{width}"/>\n'
        body += text(x, y + 1, str(i), size=10)
        if v.corner:
            body += text(x + 17, y - 8, v.corner, size=10, fill=MUTED, style='italic')
        top, bottom = heights(v)
        body += text(x + 15, y + 10, f'{top:g}–{bottom:g}', size=9, fill=MUTED, anchor='start')
    for x in sorted(cols):
        body += text(ox + col_w * x, oy - 35, f'x = {x}', size=12, fill=MUTED)
    ly = oy + max_rows * row_h + 15
    legend = [('#2a9d5c', 'initial vertex'), ('#8e44ad', 'terminal vertex')]
    lx = ox - 20
    for color, label in legend:
        body += f'<circle cx="{lx}" cy="{ly}" r="8" fill="white" stroke="{color}" stroke-width="2.5"/>\n'
        body += text(lx + 14, ly, label, size=12, anchor='start')
        lx += 140
    for k, color in enumerate(path_colors):
        body += f'<line x1="{lx}" y1="{ly}" x2="{lx + 26}" y2="{ly}" stroke="{color}" stroke-width="2.5"/>\n'
        body += text(lx + 32, ly, f'disk {k}', size=12, anchor='start')
        lx += 95
    body += text(ox - 20, ly + 28, 'Small letters give the corner of a vertex, and a-b the heights of its top and '
                 'bottom strands. The colored paths are the three disks that start at vertex 0.', size=12,
                 anchor='start', fill=MUTED)
    write('trefoil_disk_graph.svg', svg_document(ox + col_w * max(cols) + 70, ly + 50, body))


def fig_hopf_rsft_disk():
    """hopf_rsft_disk.svg: a disk of the Hopf link with two positive corners, as used for RSFT."""
    hopf = ll.PlatDiagram(n_strands=4, front_crossings=[1, 1])
    disk = next(d for d in hopf.disks if len(d.pos_corners) == 2)
    f = Frame(40, 55, 66, 50)
    body = text(40 + 66 * 3, 20, 'A Hopf link disk with two positive corners, at {1} and {2}', size=13,
                weight='bold')
    body += draw_disk_fill(disk, f, DISK_FILLS[0])
    body += draw_resolved(hopf, f, arrows=True, base_points=False,
                          chord_label_side=lambda c: 'below' if c.y >= 1 else 'above')
    body += draw_disk(disk, f, DISK_FILLS[0])
    write('hopf_rsft_disk.svg', svg_document(40 + 66 * 6 + 40, 245, body))


def fig_unknot3_inscription():
    """unknot3_inscription.svg: a disk of the 3-copy of the unknot and its inscription."""
    u3 = ll.PlatDiagram(n_strands=2, front_crossings=[], n_copy=3)
    disk = next(d for d in u3.disks
            if [(dc.corner, dc.chord.x) for dc in d.disk_corners] == [('d', 2), ('d', 4), ('r', 6)])
    f = Frame(40, 60, 52, 44)
    body = text(40 + 52 * u3.max_x_right / 2, 20,
                "The disk with corners ('d', 2), ('d', 4), ('r', 6) in the 3-copy of the unknot", size=14,
                weight='bold')
    body += draw_disk_fill(disk, f, DISK_FILLS[0])
    body += draw_resolved(u3, f, arrows=False, base_points=False, label_size=11,
                          chord_label_side=lambda c: 'below')
    body += draw_disk(disk, f, DISK_FILLS[0])
    left = 40 + 52 * u3.max_x_right + 40
    for k in range(3):
        x = 40 + 150 * k
        body += f'<line x1="{x}" y1="335" x2="{x + 24}" y2="335" stroke="{COLORS[k]}" stroke-width="3"/>\n'
        body += text(x + 30, 335, f'component {k}', size=12, anchor='start')

    # PD(w) for w = ({3}, {6}, {5}): a triangle whose edges are labeled by components.
    cx, cy, r = left + 170, 185, 105
    names = ['{3}', '{6}', '{5}']
    angles = [-90, 150, 30]  # counterclockwise
    verts = [(cx + r * math.cos(math.radians(a)), cy + r * math.sin(math.radians(a))) for a in angles]
    body += text(cx, 20, 'PD(w) for w = {3,6,5}', size=14, weight='bold')
    edge_comp = [0, 1, 2]  # edge from k_i to k_(i+1) is labeled top(k_i)
    # The two regions cut off by the negative corners {2} and {4}: dashed segments cutting off {5} and {3}.

    def lerp(a, b, t):
        return (a[0] + (b[0] - a[0]) * t, a[1] + (b[1] - a[1]) * t)

    cut5 = (lerp(verts[1], verts[2], 0.62), lerp(verts[2], verts[0], 0.38))
    cut3 = (lerp(verts[2], verts[0], 0.62), lerp(verts[0], verts[1], 0.38))
    region5 = [cut5[0], verts[2], cut5[1]]
    region3 = [cut3[0], verts[0], cut3[1]]
    inner = [cut3[1], verts[1], cut5[0], cut5[1], cut3[0]]
    body += ('<polygon points="' + ' '.join(f'{p[0]:.1f},{p[1]:.1f}' for p in inner) +
             f'" fill="{DISK_FILLS[0]}" fill-opacity="0.55"/>\n')
    for region in (region5, region3):
        body += ('<polygon points="' + ' '.join(f'{p[0]:.1f},{p[1]:.1f}' for p in region) +
                 '" fill="#eeeeee"/>\n')
    # The edges go over the fills, each in the colour of its component.
    for i in range(3):
        a, b = verts[i], verts[(i + 1) % 3]
        body += (f'<line x1="{a[0]:.1f}" y1="{a[1]:.1f}" x2="{b[0]:.1f}" y2="{b[1]:.1f}" '
                 f'stroke="{COLORS[edge_comp[i]]}" stroke-width="4"/>\n')
    for cut, label in ((cut5, '{2}'), (cut3, '{4}')):
        a, b = cut
        body += (f'<line x1="{a[0]:.1f}" y1="{a[1]:.1f}" x2="{b[0]:.1f}" y2="{b[1]:.1f}" stroke="{INK}" '
                 f'stroke-width="1.8" stroke-dasharray="5 3"/>\n')
        m = lerp(a, b, 0.5)
        body += text(m[0] + (m[0] - cx) * 0.25, m[1] + (m[1] - cy) * 0.25 - 2, '−' + label, size=13,
                     weight='bold')
    for i in range(3):
        a, b = verts[i], verts[(i + 1) % 3]
        m = lerp(a, b, 0.5)
        body += text(m[0] + (m[0] - cx) * 0.38, m[1] + (m[1] - cy) * 0.38, f'edge {edge_comp[i]}', size=11,
                     fill=COLORS[edge_comp[i]])
    for (x, y), name in zip(verts, names, strict=False):
        body += f'<circle cx="{x:.1f}" cy="{y:.1f}" r="5" fill="{INK}"/>\n'
        body += text(x + (x - cx) * 0.17, y + (y - cy) * 0.17, name, size=14, weight='bold')
    body += text(cx, cy + 10, '+{6}', size=13, weight='bold')
    body += text(cx, 330, 'output words {2,5} and {3,4}', size=12, fill=MUTED)
    write('unknot3_inscription.svg', svg_document(cx + r + 70, 355, body))


def fig_search_tree():
    """search_tree.svg: the case-splitting tree of the augmentation search on a small example."""
    body = ''
    nodes = {
        'root': (330, 45, ['ab + c + 1, a + b'], 'degree 1: solve a = 2b'),
        'mid': (330, 140, ['2b² + c + 1'], 'degree 2: branch on b'),
        'b0': (120, 250, ['c + 1'], 'b = 0, so a = 0; then c = 2'),
        'b1': (330, 250, ['c'], 'b = 1, so a = 2; then c = 0'),
        'b2': (540, 250, ['c'], 'b = 2, so a = 1; then c = 0'),
    }
    w, h = 190, 50
    edges = [('root', 'mid', ''), ('mid', 'b0', 'b = 0'), ('mid', 'b1', 'b = 1'), ('mid', 'b2', 'b = 2')]
    for a, b, label in edges:
        (x1, y1), (x2, y2) = nodes[a][:2], nodes[b][:2]
        body += (f'<line x1="{x1}" y1="{y1 + h / 2}" x2="{x2}" y2="{y2 - h / 2}" stroke="{INK}" stroke-width="1.5" '
                 f'marker-end="url(#arrow-222222)"/>\n')
        if label:
            body += text((x1 + x2) / 2 + (14 if x2 >= x1 else -14), (y1 + y2) / 2 - 12, label, size=12,
                         fill=COLORS[1], anchor='start' if x2 >= x1 else 'end')
    for key, (x, y, polys, note) in nodes.items():
        fill = '#e8f5e9' if key.startswith('b') else '#eef4fb'
        body += (f'<rect x="{x - w / 2}" y="{y - h / 2}" width="{w}" height="{h}" rx="9" fill="{fill}" '
                 f'stroke="{COLORS[0]}" stroke-width="1.3"/>\n')
        body += text(x, y - 9, ', '.join(polys), size=14)
        body += text(x, y + 12, note, size=11, fill=MUTED)
    body += text(330, 310, 'Each leaf is a solution: (a, b, c) = (0, 0, 2), (2, 1, 0), (1, 2, 0) over Z/3',
                 size=12)
    write('search_tree.svg', svg_document(660, 335, body))


def fig_spectral_sequence():
    """heart_spectral_sequence.svg (linearized_homology.md, code_explanation.md): the pages of the heart-shaped sphere's
    spectral sequence, generators placed by filtration p (across) and degree q (up). E_1 has all four generators and d_1
    maps x to y; E_2 keeps z and the class of w, which the code represents by w + x (SpectralSequence.representatives);
    d_2 of that class would be y, which is already gone, so E_3 = E_4 = E_2 is the homology of the sphere."""
    ox, oy, cw, rh, pw = 70, 78, 52, 52, 282
    gens = {'z': (1, 0), 'y': (2, 1), 'x': (3, 2), 'w': (4, 2)}
    panels = [
        ('E₁: the terms without r', 'p + p²q + p³q² + p⁴q²', {'z', 'y', 'x', 'w'}),
        ('E₂: the coefficient of r', 'p + p⁴q²', {'z', 'w'}),
        ('E₃ = E₄: the coefficients of r², r³', 'p + p⁴q² (the sphere: 1 + q²)', {'z', 'w'}),
    ]
    body = ''
    for k, (title, poly, alive) in enumerate(panels):
        px0 = ox + pw * k

        def at(f, d, px0=px0):
            return px0 + cw * (f - 1), oy + rh * (2 - d)

        body += text(px0 + cw * 1.5, 24, title, size=14, weight='bold')
        for f in range(1, 5):
            x, _ = at(f, 0)
            body += (f'<line x1="{x}" y1="{oy - 22}" x2="{x}" y2="{oy + rh * 2 + 22}" stroke="#eeeeee"/>\n')
            body += text(x, oy + rh * 2 + 36, f'p = {f}', size=12, fill=MUTED)
        if k == 0:
            for d in range(3):
                body += text(ox - 30, at(1, d)[1], f'q = {d}', size=12, fill=MUTED, anchor='end')
        for name, (f, d) in gens.items():
            x, y = at(f, d)
            label = 'w + x' if (name == 'w' and k > 0) else name
            if name in alive:
                r = 21 if label == 'w + x' else 17
                body += (f'<ellipse cx="{x}" cy="{y}" rx="{r + 4 if label == "w + x" else r}" ry="17" fill="#eef4fb" '
                         f'stroke="{COLORS[0]}" stroke-width="1.5"/>\n')
                body += text(x, y + 1, label, size=15 if len(label) == 1 else 13, weight='bold', style='italic')
            else:
                body += (f'<circle cx="{x}" cy="{y}" r="17" fill="white" stroke="#cccccc" stroke-width="1.2" '
                         f'stroke-dasharray="3 3"/>\n')
                body += text(x, y + 1, name, size=15, style='italic', fill='#bbbbbb')
        if k == 0:
            (x1, y1), (x2, y2) = at(3, 2), at(2, 1)
            body += (f'<line x1="{x1 - 13}" y1="{y1 + 11}" x2="{x2 + 13}" y2="{y2 - 11}" stroke="{COLORS[1]}" '
                     f'stroke-width="2.2" marker-end="url(#{marker_id(COLORS[1])})"/>\n')
            body += text((x1 + x2) / 2 - 16, (y1 + y2) / 2 - 18, 'd₁', size=14, fill=COLORS[1], weight='bold',
                         halo=True)
            body += text(px0 + cw * 1.5, oy + rh * 2 + 76, 'd₁ x = y kills x and y', size=12, fill=COLORS[1])
        if k == 1:
            (x1, y1), (x2, y2) = at(4, 2), at(2, 1)
            body += (f'<path d="M {x1 - 12} {y1 + 15} Q {(x1 + x2) / 2 + 10} {y2 + 30} {x2 + 20} {y2 + 6}" '
                     f'fill="none" stroke="{COLORS[2]}" stroke-width="2.2" stroke-dasharray="6 4" '
                     f'marker-end="url(#{marker_id(COLORS[2])})"/>\n')
            body += text((x1 + x2) / 2 + 22, y2 + 40, 'd₂', size=14, fill=COLORS[2], weight='bold', halo=True)
            body += text(px0 + cw * 1.5, oy + rh * 2 + 76, 'd₂ would hit y, which is gone: d₂ = 0', size=12,
                         fill=COLORS[2])
        if k == 2:
            body += text(px0 + cw * 1.5, oy + rh * 2 + 76, 'nothing changes after E₂', size=12, fill=MUTED)
        body += text(px0 + cw * 1.5, oy + rh * 2 + 58, poly, size=13)
    write('heart_spectral_sequence.svg', svg_document(ox + pw * 2 + cw * 3 + 85, oy + rh * 2 + 96, body))


def main():
    """Draw every figure."""
    fig_pipeline()
    fig_unknot_resolution()
    fig_hopf_front_and_resolution()
    fig_corners()
    fig_trefoil_disks()
    fig_disk_graph()
    fig_search_tree()
    fig_hopf_rsft_disk()
    fig_unknot3_inscription()
    fig_spectral_sequence()
    fig_plat_anatomy()
    fig_polyfillable()
    fig_trefoil_potentials()
    fig_trefoil_all_disks()
    # Figures grouped by the document they illustrate. Each module reuses the helpers above.
    import figs_code
    import figs_readme
    import figs_trefoil
    figs_code.main()
    figs_readme.main()
    figs_trefoil.main()


if __name__ == '__main__':
    main()
