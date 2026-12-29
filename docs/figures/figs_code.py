"""Figures for docs/code_explanation.md and its pages.

Run through make_figures.py, which calls main().
"""
import itertools
import math
import re

from make_figures import *  # noqa: F403  (the shared SVG helpers and constants)
from make_figures import (
    COLORS,
    CORNER_OFFSETS,
    DISK_FILLS,
    INK,
    MUTED,
    Frame,
    bezier,
    column_guides,
    crossing_point,
    disk_boundary_pieces,
    draw_disk,
    draw_disk_fill,
    draw_resolved,
    ll,
    marker_id,
    path_d,
    plat_front_paths,
    point_at,
    reverse,
    sign_mark,
    split,
    svg_document,
    text,
    write,
)

# Helvetica advance widths in thousandths of an em, for placing rich text (the rest count as 556).
_WIDTHS = dict(zip(' ()+,-./:;=[]{}|\'', [278, 333, 333, 584, 278, 333, 278, 278, 278, 278, 584, 278, 278, 334, 334,
                                           260, 191], strict=True))
_WIDTHS.update(dict(zip('cfijklrstvxyzIJ', [500, 278, 222, 222, 500, 222, 333, 500, 278, 500, 500, 500, 500, 278,
                                            500], strict=True)))
_WIDTHS.update({'m': 833, 'w': 722, 'M': 833, 'W': 944, 'A': 667, 'X': 667, 'Y': 667, 'H': 722, 'N': 722,
                'P': 667, 'S': 667})


def _text_width(s, size, weight):
    """The approximate width in pixels of s in Helvetica at this size."""
    w = sum(_WIDTHS.get(ch, 556) for ch in s) * size / 1000
    return w * (1.07 if weight == 'bold' else 1.0)


def rich(x, y, s, size=13, fill=INK, anchor='middle', weight='normal', style='normal'):
    """Like text, with superscripts ^{...} and subscripts _{...} drawn as smaller raised or lowered tspans (Unicode
    superscript letters and plus signs are missing from common fonts). The text is placed with text-anchor start
    from an estimate of its width, since some renderers misplace centred text made of several tspans."""
    parts = [p for p in re.split(r'(\^\{[^}]*\}|_\{[^}]*\})', s) if p]
    small = round(size * 0.75)
    up, down = round(size * 0.42), round(size * 0.28)
    pieces = []
    for part in parts:
        if part.startswith('^{'):
            pieces.append((part[2:-1], -up, small))
        elif part.startswith('_{'):
            pieces.append((part[2:-1], down, small))
        else:
            pieces.append((part, 0, size))
    width = sum(_text_width(t, fs, weight) for t, _, fs in pieces)
    x0 = x - {'start': 0, 'middle': width / 2, 'end': width}[anchor]
    inner, offset = '', 0
    for t, target, fs in pieces:
        t = t.replace('&', '&amp;').replace('<', '&lt;').replace('>', '&gt;')
        inner += f'<tspan dy="{target - offset}" font-size="{fs}">{t}</tspan>'
        offset = target
    return (f'<text x="{x0:.1f}" y="{y:.1f}" font-size="{size}" fill="{fill}" text-anchor="start" '
            f'font-weight="{weight}" font-style="{style}" dominant-baseline="middle">{inner}</text>\n')


HANDLE_FILL = '#dce8f7'
HANDLE_STROKE = '#4a5568'


# ---------------------------------------------------------------------------------------------------------------
# Section 8: a front with a 1-handle
# ---------------------------------------------------------------------------------------------------------------

def handle_front_paths(n_strands, front_crossings, n_handle_strands):
    """The front of a plat whose top n_handle_strands strands go through 1-handles, as a list of (height at the left,
    list of Bezier pieces). A handle strand runs from the left edge (x = 0) to the right edge (x = n_cols + 2) at the
    height where it ends. The other strands open and close with cusps, as in plat_front_paths. In the front the
    handle matches the strands in order: the strand that leaves the right box at height y returns through the left box
    at height y (Gompf standard form). The reversal that PlatDiagram._one_handle_partner_y describes belongs to the
    resolved diagram, after the half twist."""
    n_cols = len(front_crossings)
    end = n_cols + 1
    heights = list(range(n_strands))
    curves = [[] for _ in range(n_strands)]
    for i in range(n_strands):
        if i < n_handle_strands:
            curves[i].append(bezier(0, i, 1, i))
        else:
            j = i - n_handle_strands
            cusp_y = n_handle_strands + (j // 2) * 2 + 0.5
            sign = -1 if j % 2 == 0 else 1
            curves[i].append([(0, cusp_y), (0.45, cusp_y), (0.55, cusp_y + sign * 0.5), (1, cusp_y + sign * 0.5)])
    for col, k in enumerate(front_crossings, start=1):
        for i in range(n_strands):
            y = heights[i]
            ny = k + 1 if y == k else (k if y == k + 1 else y)
            curves[i].append(bezier(col, y, col + 1, ny))
            heights[i] = ny
    for i in range(n_strands):
        y = heights[i]
        if y < n_handle_strands:
            curves[i].append(bezier(end, y, end + 1, y))
        else:
            j = y - n_handle_strands
            cusp_y = n_handle_strands + (j // 2) * 2 + 0.5
            curves[i].append([(end, y), (end + 0.45, y), (end + 0.55, cusp_y), (end + 1, cusp_y)])
    return [(i, curves[i]) for i in range(n_strands)], end + 1


def handle_box(frame, x, y_top, y_bottom, side, label=None):
    """A 1-handle's attaching box on the line x, around the strands at heights y_top to y_bottom: to the left of the
    line for side 'left', to the right for side 'right'. The label is the box number the web page shows (handle
    index + 1)."""
    px, py0 = frame.p((x, y_top - 0.38))
    _, py1 = frame.p((x, y_bottom + 0.38))
    w = 20
    bx = px - w if side == 'left' else px
    out = (f'<rect x="{bx:.1f}" y="{py0:.1f}" width="{w}" height="{py1 - py0:.1f}" rx="6" fill="{HANDLE_FILL}" '
           f'stroke="{HANDLE_STROKE}" stroke-width="1.6"/>\n')
    if label:
        out += text(bx + w / 2, (py0 + py1) / 2, label, size=11, fill=HANDLE_STROKE)
    return out


def closed_disk_path(frame, disk):
    """SVG path data of a disk's boundary, which also follows the edge of a 1-handle box where the disk ends in one:
    disk_boundary_pieces leaves a gap there, which a straight piece closes."""
    pieces = disk_boundary_pieces(disk)
    fixed = [pieces[0]]
    for piece in pieces[1:]:
        last = fixed[-1][3]
        if math.dist(last, piece[0]) > 1e-6:
            fixed.append([last, last, piece[0], piece[0]])
        fixed.append(piece)
    return path_d(frame, fixed) + 'Z'


def fig_one_handle_gompf():
    """one_handle_gompf.svg (section 8, one_handles.md): the trefoil plat with its top two strands through a 1-handle.
    Left, its front in Gompf standard form; right, its resolved diagram, with the half twist chord {4} and the disk
    with positive corner {4} that ends in the handle. That disk gives the term C0_0_1_0 of the differential of {4}."""
    pd = ll.PlatDiagram(n_strands=4, front_crossings=[1, 1, 1], num_one_handle=1, num_strands_per_handle=[2])
    pd.set_lch(coeff_mod=0, lazy_augs=True, lazy_bilin=True)
    diff4 = next(d for g, d in pd.lch_dga.differentials.items() if str(g) == '{4}')
    n_terms = len(diff4.expression.as_ordered_terms())
    # The disk with positive corner {4} and no negative corner ends in the right box: its word is C0_0_1_0 alone.
    disk = next(d for d in pd.disks
                if d.is_lch() and [(dc.corner, dc.chord.x) for dc in d.disk_corners] == [('l', 4)])
    i, j, h = pd._c0_label_of_disk_end(next(ds for ds in disk.disk_segments if ds.ends_on_one_handle))
    label = f'C0_{i}_{j}_{h}'
    assert label in [str(s) for s in diff4.expression.free_symbols]
    # The colour of each strand of the front: the component of the column 0 segment that ends at its height.
    knot_of_height = {ls.y_right: ls.knot_label for ls in pd.line_segments if ls.x_left == 0}

    sx, sy, oy = 48, 50, 130
    ox1 = 100
    pieces, n_cols = handle_front_paths(4, [1, 1, 1], 2)
    sx2 = 46
    ox2 = ox1 + sx * n_cols + 120
    w2 = sx2 * pd.max_x_right
    width = ox2 + w2 + 115
    body = ''
    body += text(width / 2, 24, 'A Legendrian link in S¹ × S² in Gompf standard form', size=17, weight='bold')
    body += text(width / 2, 46, 'PlatDiagram(n_strands=4, front_crossings=[1, 1, 1], num_one_handle=1, '
                 'num_strands_per_handle=[2])', size=12, fill=MUTED)

    # Left: the front.
    f1 = Frame(ox1, oy, sx, sy)
    body += text(ox1 + sx * n_cols / 2, 85, 'Front: what you type', size=15, weight='bold')
    body += handle_box(f1, 0, 0, 1, 'left', '0')
    body += handle_box(f1, n_cols, 0, 1, 'right', '0')
    for s, curve in pieces:
        color = COLORS[knot_of_height[s] % len(COLORS)]
        body += (f'<path d="{path_d(f1, curve)}" fill="none" stroke="{color}" stroke-width="3" '
                 f'stroke-linecap="round"/>\n')
    for s in range(4):
        body += text(ox1 - (28 if s < 2 else 8), oy + sy * s, f'strand {s}', size=11, fill=MUTED, anchor='end')
    fnotes = ['Strands 0 and 1 leave through the right box', 'and come back through the left box at the',
              'same height. Strands 2 and 3 close with cusps.']
    for k, s in enumerate(fnotes):
        body += text(ox1 + sx * n_cols / 2, oy + sy * 3.6 + 17 * k, s, size=12)

    # Right: the resolved diagram.
    f2 = Frame(ox2, oy, sx2, sy)
    body += text(ox2 + w2 / 2, 85, 'Resolved diagram: chords and a disk', size=15, weight='bold')
    body += f'<path d="{closed_disk_path(f2, disk)}" fill="{DISK_FILLS[0]}" fill-opacity="0.7" stroke="none"/>\n'
    body += handle_box(f2, 0, 0, 1, 'left', '0')
    body += handle_box(f2, pd.max_x_right, 0, 1, 'right', '0')
    body += draw_resolved(pd, f2, chord_label_side=lambda c: 'above' if c.y == 0 else 'below', label_size=12)
    body += f'<path d="{closed_disk_path(f2, disk)}" fill="none" stroke="{INK}" stroke-width="1.3"/>\n'
    for dc in disk.disk_corners:
        cx, cy = f2.p(crossing_point(dc.chord))
        dx, dy = CORNER_OFFSETS[dc.corner]
        body += sign_mark(cx + 16 * dx, cy + 16 * dy, dc.pos_neg, size=17)
    # Where the disk ends in the handle: the edge of the right box between strands 0 and 1.
    ex, ey0 = f2.p((pd.max_x_right, 0))
    _, ey1 = f2.p((pd.max_x_right, 1))
    body += (f'<line x1="{ex:.1f}" y1="{ey0:.1f}" x2="{ex:.1f}" y2="{ey1:.1f}" stroke="{INK}" stroke-width="4" '
             f'stroke-linecap="round"/>\n')
    body += text(ex + 28, (ey0 + ey1) / 2, label, size=13, weight='bold', anchor='start', halo=True)
    hx, hy = f2.p(crossing_point(next(c for c in pd.chords if c.x == 4)))
    body += text(hx, hy - 50, 'half twist', size=12, fill=MUTED)
    rnotes = ['The yellow disk runs from its positive corner at {4} into the',
              f'handle, so its word is {label}, one of the {n_terms} terms of ∂{{4}}.',
              'The half twist reverses the order of the handle strands.']
    for k, s in enumerate(rnotes):
        body += text(ox2 + w2 / 2, oy + sy * 3.6 + 17 * k, s, size=12)
    write('one_handle_gompf.svg', svg_document(width, oy + sy * 3.6 + 50, body))


# ---------------------------------------------------------------------------------------------------------------
# Section 5.2: orientation signs
# ---------------------------------------------------------------------------------------------------------------

def orientation_sign(corner, over, under):
    """The orientation sign of a corner, as DiskCorner.set_lch_orientation computes it from the orientations ('r' or
    'l') of the chord's top (over) and bottom (under) line segments."""
    if over != under:
        return 1
    if over == 'r':
        return -1 if corner in ('r', 'd') else 1
    return -1 if corner in ('l', 'u') else 1


def fig_orientation_signs():
    """orientation_signs.svg (section 5.2, conventions.md, the walkthrough): the orientation sign of each quadrant of a
    crossing, drawn as in corners.svg (the over-strand descends from left to right). Each quadrant is labelled with
    the corner name of a disk that covers it. The quadrants with sign -1 are hatched. The signs come from
    orientation_sign, which copies DiskCorner.set_lch_orientation."""
    hatch = '#c0392b'
    body = (f'<defs><pattern id="hatch" patternUnits="userSpaceOnUse" width="7" height="7" '
            f'patternTransform="rotate(45)"><rect width="7" height="7" fill="#fbe3e0"/>'
            f'<line x1="0" y1="0" x2="0" y2="7" stroke="{hatch}" stroke-width="2.2"/></pattern></defs>\n')
    body += text(400, 24, 'Orientation signs at a crossing', size=17, weight='bold')
    body += text(400, 46, 'The sign of a disk over Z is the product of the signs of its corners (Etnyre and Ng, '
                 'Figure 4)', size=12, fill=MUTED)
    panels = [
        ('r', 'r', 'Both strands point right', 'even degree'),
        ('l', 'l', 'Both strands point left', 'even degree'),
        ('r', 'l', 'Opposite directions', 'odd degree'),
    ]
    # Quadrant: (corner name of a disk covering it, direction from the crossing to the quadrant)
    quadrants = [('r', (-1, 0)), ('l', (1, 0)), ('d', (0, -1)), ('u', (0, 1))]
    pw, a, b = 260, 82, 62
    for n, (over, under, title, degree) in enumerate(panels):
        cx, cy = 10 + pw * n + pw / 2, 180
        body += text(cx, 82, title, size=14, weight='bold')
        body += text(cx, 100, degree, size=12, fill=MUTED)
        for corner, (dx, dy) in quadrants:
            if dx:
                pts = [(cx, cy), (cx + dx * a, cy - b), (cx + dx * a, cy + b)]
            else:
                pts = [(cx, cy), (cx - a, cy + dy * b), (cx + a, cy + dy * b)]
            sign = orientation_sign(corner, over, under)
            fill = 'url(#hatch)' if sign == -1 else '#f4f4f4'
            body += ('<polygon points="' + ' '.join(f'{p:.0f},{q:.0f}' for p, q in pts) + f'" fill="{fill}"/>\n')
            tx, ty = cx + dx * 0.62 * a, cy + dy * 0.6 * b
            color = hatch if sign == -1 else INK
            body += (f'<rect x="{tx - 17:.0f}" y="{ty - 20:.0f}" width="34" height="40" rx="5" fill="white" '
                     f'fill-opacity="0.9"/>\n')
            body += text(tx, ty - 9, f"'{corner}'", size=14, weight='bold')
            body += text(tx, ty + 9, '−1' if sign == -1 else '+1', size=13, weight='bold', fill=color)

        def strand(x1, y1, x2, y2, orientation, width=3.0):
            # An oriented strand: the arrowhead sits at the end it points to.
            if orientation == 'l':
                x1, y1, x2, y2 = x2, y2, x1, y1
            return (f'<line x1="{x1:.0f}" y1="{y1:.0f}" x2="{x2:.0f}" y2="{y2:.0f}" stroke="{COLORS[0]}" '
                    f'stroke-width="{width}" marker-end="url(#{marker_id(COLORS[0])})"/>\n')

        # The rising strand passes under: draw it first, then the white halo and the descending over-strand.
        body += strand(cx - a, cy + b, cx + a, cy - b, under)
        body += (f'<line x1="{cx - a}" y1="{cy - b}" x2="{cx + a}" y2="{cy + b}" stroke="white" '
                 f'stroke-width="10"/>\n')
        body += strand(cx - a, cy - b, cx + a, cy + b, over)
        body += text(cx + a + 8, cy - b + 4, 'under', size=11, fill=MUTED, anchor='start')
        body += text(cx + a + 8, cy + b - 4, 'over', size=11, fill=MUTED, anchor='start')
        minus = [c for c, _ in quadrants if orientation_sign(c, over, under) == -1]
        line = (f"−1 on '{minus[0]}' and '{minus[1]}'" if minus else 'every quadrant +1')
        body += text(cx, cy + b + 34, line, size=13)
        if minus:
            body += text(cx, cy + b + 52, 'left of the under-strand', size=12, fill=MUTED)
    ly = 325
    body += f'<rect x="40" y="{ly - 8}" width="16" height="16" fill="url(#hatch)"/>\n'
    body += text(62, ly, 'orientation sign −1', size=12, anchor='start')
    body += text(205, ly, "'l', 'r', 'u', 'd': the corner name of a disk that covers that quadrant (section 4.1)",
                 size=12, anchor='start', fill=MUTED)
    write('orientation_signs.svg', svg_document(20 + 3 * pw, ly + 22, body))


# ---------------------------------------------------------------------------------------------------------------
# Section 6.6: reading a coefficient of m_k
# ---------------------------------------------------------------------------------------------------------------

KEPT = '#d9622b'      # letters kept in the word (off-diagonal, neighbouring copies)
KEPT_FILL = '#fde3d3'
DIAG_FILL = '#e6eef8'


def matrix(x, y, name, entries, highlight, cell_w=46, cell_h=30):
    """A 2 x 2 matrix named name, with its top left corner at (x, y), the entry highlight = (row, column) boxed.
    Entries use rich's markup."""
    out = text(x - 10, y + cell_h, name + ' =', size=15, weight='bold', anchor='end')
    h = 2 * cell_h
    for side, bx in (('l', x), ('r', x + 2 * cell_w)):
        d = 7 if side == 'l' else -7
        out += (f'<path d="M {bx + d} {y} L {bx} {y} L {bx} {y + h} L {bx + d} {y + h}" fill="none" stroke="{INK}" '
                f'stroke-width="1.5"/>\n')
    for r in range(2):
        for c in range(2):
            cx, cy = x + cell_w * (c + 0.5), y + cell_h * (r + 0.5)
            if (r, c) == highlight:
                out += (f'<rect x="{cx - 20}" y="{cy - 12}" width="40" height="24" rx="5" fill="{KEPT_FILL}" '
                        f'stroke="{KEPT}" stroke-width="1.5"/>\n')
            e = entries[r][c]
            out += rich(cx, cy + 1, e, size=15, style='normal' if e in '01' else 'italic')
    return out


def word_tiles(x, y, letters, w=70, h=34, gap=16):
    """A word as a row of tiles, starting at (x, y). letters is a list of (text, kind, epsilon), where kind is 'diag'
    (a subword in one copy, replaced by its epsilon value) or 'kept' (a letter between neighbouring copies)."""
    out = ''
    for k, (s, kind, eps) in enumerate(letters):
        bx = x + k * (w + gap)
        cx = bx + w / 2
        fill, stroke = (KEPT_FILL, KEPT) if kind == 'kept' else (DIAG_FILL, COLORS[0])
        out += (f'<rect x="{bx}" y="{y}" width="{w}" height="{h}" rx="6" fill="{fill}" stroke="{stroke}" '
                f'stroke-width="1.5"/>\n')
        out += rich(cx, y + h / 2 + 1, s, size=16, style='italic')
        if kind == 'diag':
            out += (f'<line x1="{cx}" y1="{y + h + 3}" x2="{cx}" y2="{y + h + 22}" stroke="{COLORS[0]}" '
                    f'stroke-width="1.5" marker-end="url(#{marker_id(COLORS[0])})"/>\n')
            out += rich(cx, y + h + 35, eps, size=14, fill=COLORS[0], style='italic')
        else:
            out += text(cx, y + h + 35, 'kept', size=12, fill=KEPT)
    return out


def fig_mk_coefficient():
    """mk_coefficient.svg (section 6.6): how one coefficient of m_1 and of m_2 is read, schematically. Top left, the
    2-copy as matrices, whose (1, 2) entries are dual to the basis a^+, x^+, y^+ of Hom_+(e_1, e_2). Top right and
    bottom, one term lambda w_1 b w_3 (and lambda w_1 b_1 w_3 b_2 w_5) of the knot's differential of a, read in the
    (1, 2) entry of the 2-copy (the (1, 3) entry of the 3-copy): the diagonal letters become epsilon values (step 1
    of the text) and the off-diagonal ones are kept (step 2). This matches the slots in the docstring of
    algebra/aug_category.py: a letter w_p in the (1, 2) slot gets c e_1(w_1 ... w_(p-1)) e_2(w_(p+1) ... w_n)."""
    eps = ['ε_{1}', 'ε_{2}', 'ε_{3}']
    body = text(430, 24, 'Reading one coefficient of m₁ and m₂', size=17, weight='bold')
    body += rich(430, 46, 'm_{k} comes from the (k + 1)-copy. Superscripts number copies; '
                 f'{eps[0]}, {eps[1]}, {eps[2]} are augmentations.', size=12, fill=MUTED)
    # Top left: the 2-copy as matrices, with the (1, 2) entries pointing up to the basis of Hom_+.
    mx = [(55, 'A', [['a^{11}', 'a^{12}'], ['a^{21}', 'a^{22}']]), (205, 'X', [['1', 'x^{12}'], ['0', '1']]),
          (355, 'Y', [['0', 'y^{12}'], ['0', '0']])]
    basis = {'A': ('a^{+}', 'degree |a| + 1'), 'X': ('x^{+}', 'degree 1'), 'Y': ('y^{+}', 'degree 0')}
    body += rich(225, 82, f'Basis of Hom_{{+}}({eps[0]}, {eps[1]})', size=14, weight='bold')
    for x, name, entries in mx:
        body += matrix(x, 172, name, entries, (0, 1))
        bx = x + 46 * 1.5
        b_name, deg = basis[name]
        body += rich(bx, 108, b_name, size=16, weight='bold', style='italic')
        body += text(bx, 126, deg, size=12, fill=MUTED)
        body += (f'<line x1="{bx}" y1="{174}" x2="{bx}" y2="{140}" stroke="{KEPT}" stroke-width="1.5" '
                 f'marker-end="url(#{marker_id(INK)})"/>\n')
    body += text(225, 250, 'The 2-copy as matrices: their (1, 2) entries', size=12)
    body += text(225, 266, 'are dual to the basis above', size=12)

    # Top right: m_1.
    rx = 670
    body += rich(rx, 82, 'm_{1} from the 2-copy', size=14, weight='bold')
    body += rich(rx, 104, 'one term λ w_{1} b w_{3} of ∂a, in the (1, 2) entry of ∂A', size=12, fill=MUTED)
    body += word_tiles(rx - (3 * 70 + 2 * 16) / 2, 122, [('w_{1}^{11}', 'diag', f'{eps[0]}(w_{{1}})'),
                                                         ('b^{12}', 'kept', ''),
                                                         ('w_{3}^{22}', 'diag', f'{eps[1]}(w_{{3}})')])
    body += rich(rx, 222, f'coefficient of b^{{12}}: λ {eps[0]}(w_{{1}}) {eps[1]}(w_{{3}})', size=13)
    body += rich(rx, 244, f'so λ {eps[0]}(w_{{1}}) {eps[1]}(w_{{3}}) a^{{+}} is a term of m_{{1}}(b^{{+}})', size=13,
                 weight='bold')

    body += '<line x1="30" y1="288" x2="830" y2="288" stroke="#dddddd" stroke-width="1"/>\n'
    # Bottom: m_2.
    body += rich(430, 312, 'm_{2} from the 3-copy', size=14, weight='bold')
    body += rich(430, 334, 'one term λ w_{1} b_{1} w_{3} b_{2} w_{5} of ∂a, in the (1, 3) entry of ∂A', size=12,
                 fill=MUTED)
    letters = [('w_{1}^{11}', 'diag', f'{eps[0]}(w_{{1}})'), ('b_{1}^{12}', 'kept', ''),
               ('w_{3}^{22}', 'diag', f'{eps[1]}(w_{{3}})'), ('b_{2}^{23}', 'kept', ''),
               ('w_{5}^{33}', 'diag', f'{eps[2]}(w_{{5}})')]
    body += word_tiles(430 - (5 * 70 + 4 * 16) / 2, 352, letters)
    body += rich(430, 452, f'coefficient of the word b_{{1}}^{{12}} b_{{2}}^{{23}}: λ {eps[0]}(w_{{1}}) '
                 f'{eps[1]}(w_{{3}}) {eps[2]}(w_{{5}})', size=13)
    body += rich(430, 474, 'with the sign of NRSSZ Proposition 4.26, a term of the coefficient of a^{+} in '
                 'm_{2}(b_{2}^{+}, b_{1}^{+})', size=13, weight='bold')
    notes = ['Step 1: each diagonal letter c^{ii} becomes c^{ii} + ε_{i}(c); the coefficient '
             'uses only the constant ε_{i}(c).',
             'Step 2: keep one letter for each pair of neighbouring copies. Each w is a subword of degree 0, maybe '
             'empty.']
    for k, s in enumerate(notes):
        body += rich(30, 506 + 19 * k, s, size=12, anchor='start', fill=MUTED)
    write('mk_coefficient.svg', svg_document(860, 542, body))

# ---------------------------------------------------------------------------------------------------------------
# Section 6.4: the normal rulings of the trefoil
# ---------------------------------------------------------------------------------------------------------------

def normal_rulings(n_strands, front_crossings, degrees, rho=0):
    """Every rho-graded normal ruling of a plat front in R^3, as the set of indices (from 0) of its switched front
    crossings, found by trying every set of switches. partner[h] is the height paired with height h. A crossing
    between heights a and a + 1 may not join partners; it may be a switch only if its degree is 0 mod rho and the
    two eyes there are nested or disjoint."""
    plat_pairs = tuple(i ^ 1 for i in range(n_strands))
    found = []
    for switches in itertools.product([False, True], repeat=len(front_crossings)):
        partner, ok = plat_pairs, True
        for k, (a, switch) in enumerate(zip(front_crossings, switches, strict=True)):
            b = a + 1
            if partner[a] == b:
                ok = False
                break
            if switch:
                graded = degrees[k] % rho == 0 if rho else degrees[k] == 0
                low, high = sorted((a, partner[a]))
                if not graded or (low < b < high) != (low < partner[b] < high):
                    ok = False
                    break
            else:
                crossed = list(partner)
                crossed[a], crossed[b] = partner[b], partner[a]
                crossed[partner[a]], crossed[partner[b]] = b, a
                partner = tuple(crossed)
        if ok and partner == plat_pairs:
            found.append({k for k, sw in enumerate(switches) if sw})
    return found


def ruling_eyes(n_strands, front_crossings, switches):
    """The eyes of a normal ruling of a plat front, as one closed path (a list of Bezier pieces) for each left cusp,
    in the coordinates of plat_front_paths. Each eye is followed by its top and bottom boundaries. At a switch the
    two strands of the crossing turn back, so each boundary takes half of one branch of the crossing and half of the
    other, and the two eyes touch at the crossing point."""
    n_cols = len(front_crossings)
    eyes = []
    for e in range(n_strands // 2):
        cy = 2 * e + 0.5
        eyes.append({'top': [[(0, cy), (0.45, cy), (0.55, cy - 0.5), (1, cy - 0.5)]],
                     'bottom': [[(0, cy), (0.45, cy), (0.55, cy + 0.5), (1, cy + 0.5)]],
                     'heights': [2 * e, 2 * e + 1]})
    for col, k in enumerate(front_crossings, start=1):
        switch = (col - 1) in switches
        for eye in eyes:
            for side, idx in (('top', 0), ('bottom', 1)):
                y = eye['heights'][idx]
                if y not in (k, k + 1):
                    eye[side].append(bezier(col, y, col + 1, y))
                    continue
                other = k + 1 if y == k else k
                if switch:
                    first = split(bezier(col, y, col + 1, other))[0]
                    second = split(bezier(col, other, col + 1, y))[1]
                    eye[side] += [first, second]
                else:
                    eye[side].append(bezier(col, y, col + 1, other))
                    eye['heights'][idx] = other
        for eye in eyes:
            eye['heights'].sort()
    end = n_cols + 1
    paths = []
    for eye in eyes:
        top_y, bottom_y = eye['heights']
        assert bottom_y == top_y + 1 and top_y % 2 == 0, 'not a ruling: the eye does not close at a right cusp'
        cy = top_y + 0.5
        top = eye['top'] + [[(end, top_y), (end + 0.45, top_y), (end + 0.55, cy), (end + 1, cy)]]
        bottom = eye['bottom'] + [[(end, bottom_y), (end + 0.45, bottom_y), (end + 0.55, cy), (end + 1, cy)]]
        paths.append(top + [reverse(b) for b in reversed(bottom)])
    return paths


def fig_trefoil_rulings():
    """trefoil_rulings.svg (section 6.4): the three normal rulings of the trefoil front (front_crossings = [1, 1, 1]),
    found by normal_rulings and checked against ruling_polynomial. Each ruling's two eyes are shaded, its switches
    circled, and its term z^(switches - right cusps + components) written under it."""
    n_strands, crossings = 4, [1, 1, 1]
    pd = ll.PlatDiagram(n_strands=n_strands, front_crossings=crossings)
    from legendrian_links.rulings import crossing_degrees
    rulings = normal_rulings(n_strands, crossings, crossing_degrees(pd))
    rulings.sort(key=lambda sw: (-len(sw), sorted(sw)))
    right_cusps = n_strands // 2
    exponents = [len(sw) - right_cusps + pd.n_components for sw in rulings]
    poly = {}
    for e in exponents:
        poly[e] = poly.get(e, 0) + 1
    assert dict(sorted(poly.items())) == pd.ruling_polynomial(), (poly, pd.ruling_polynomial())
    sx, sy = 46, 38
    pieces, n_cols = plat_front_paths(n_strands, crossings)
    pw = sx * n_cols + 50
    body = text(3 * pw / 2 + 10, 24, 'The three normal rulings of the trefoil', size=17, weight='bold')
    body += text(3 * pw / 2 + 10, 46, 'front_crossings = [1, 1, 1]; the switches are circled', size=12, fill=MUTED)
    eye_fills = [DISK_FILLS[0], DISK_FILLS[1]]
    for n, switches in enumerate(rulings):
        ox, oy = 35 + n * pw, 90
        f = Frame(ox, oy, sx, sy)
        for e, path in enumerate(ruling_eyes(n_strands, crossings, switches)):
            body += (f'<path d="{path_d(f, path)}Z" fill="{eye_fills[e]}" fill-opacity="0.55" '
                     f'stroke="none"/>\n')
        for _, curve in pieces:
            body += (f'<path d="{path_d(f, curve)}" fill="none" stroke="{INK}" stroke-width="2" '
                     f'stroke-linecap="round"/>\n')
        for k in range(len(crossings)):
            px, py = f.p((k + 1.5, crossings[k] + 0.5))
            body += text(px, f.p((0, 3.45))[1], f'{{{k + 1}}}', size=12, fill=MUTED)
            if k in switches:
                body += (f'<circle cx="{px:.1f}" cy="{py:.1f}" r="13" fill="none" stroke="#c0392b" '
                         f'stroke-width="2.2"/>\n')
        cx = ox + sx * n_cols / 2
        names = ', '.join(f'{{{k + 1}}}' for k in sorted(switches))
        word = 'switches' if len(switches) > 1 else 'switch'
        body += text(cx, oy + sy * 3 + 52, f'{len(switches)} {word}: {names}', size=13)
        term = f'z^{{{exponents[n]}}}' + (' = 1' if exponents[n] == 0 else '')
        body += rich(cx, oy + sy * 3 + 72, f'{len(switches)} − 2 + 1 = {exponents[n]}: {term}', size=13,
                     weight='bold')
    total = ' + '.join(['z²'] * poly.get(2, 0) + ['1'] * poly.get(0, 0))
    body += text(3 * pw / 2 + 10, oy + sy * 3 + 104, f'Ruling polynomial: {total} = z² + 2, as ruling_polynomial() '
                 f'returns ({pd.ruling_polynomial()})', size=13)
    body += text(3 * pw / 2 + 10, oy + sy * 3 + 122, 'Exponent: switches − right cusps + components. '
                 'Column x of the front holds the crossing of chord {x}.', size=12, fill=MUTED)
    write('trefoil_rulings.svg', svg_document(3 * pw + 30, oy + sy * 3 + 140, body))


# ---------------------------------------------------------------------------------------------------------------
# Section 6.6: where a disk passes the base point
# ---------------------------------------------------------------------------------------------------------------

def fig_base_point_disk():
    """base_point_disk.svg (section 6.6): the trefoil's disk 2 (section 4.2), {4} -> {1}{2}{3}, with its boundary
    arrowed counterclockwise from the positive corner. The boundary passes the base point t0 at the disk's left end,
    against the orientation, before the bottom corners, so the base-pointed word from lch_base_pointed_dga is
    t^-1 {1}{2}{3}. The word is read from the code."""
    from legendrian_links.algebra.aug_category import T_INV, T
    trefoil = ll.PlatDiagram(n_strands=4, front_crossings=[1, 1, 1])
    trefoil.set_lch(coeff_mod=0, lazy_augs=True, lazy_bilin=True)
    disk = trefoil.disks[2]
    assert [(dc.corner, dc.chord.x) for dc in disk.disk_corners] == [('d', 1), ('d', 2), ('d', 3), ('r', 4)]
    bp = trefoil.lch_base_pointed_dga(coeff_mod=3)
    names = [str(g.symbol) for g in trefoil.lch_generators]
    g4 = names.index('{4}')
    # The term of d{4} with the negative corners {1}, {2}, {3}: disk 2's word.
    want = tuple(names.index(c) for c in ('{1}', '{2}', '{3}'))
    word = next(w for _, w in bp.differentials[g4] if tuple(x for x in w if x >= 0) == want)
    letters = ['t^{-1}' if x == T_INV else ('t' if x == T else names[x]) for x in word]
    sx, sy = 70, 52
    ox, oy = 60, 95
    f = Frame(ox, oy, sx, sy)
    w = sx * trefoil.max_x_right
    body = text(ox + w / 2, 24, 'Where a disk passes the base point', size=17, weight='bold')
    body += text(ox + w / 2, 46, 'The trefoil\'s disk 2, {4} → {1}{2}{3}, with its boundary read counterclockwise from '
                 '{4}', size=12, fill=MUTED)
    body += column_guides(trefoil, f, top=-0.5, bottom=3.4)
    body += draw_disk_fill(disk, f, DISK_FILLS[2], opacity=0.55)
    body += draw_resolved(trefoil, f, arrows=True, base_points=True, label_size=13,
                          chord_label_side=lambda c: 'below' if c.y >= 1 else 'above')
    body += draw_disk(disk, f, signs=True, offset=15, sign_size=17)
    # Arrowheads along the boundary, counterclockwise: the reverse of disk_boundary_pieces' order.
    pieces = [reverse(b) for b in reversed(disk_boundary_pieces(disk))]
    for b in pieces:
        p, q = f.p(point_at(b, 0.48)), f.p(point_at(b, 0.56))
        if math.dist(p, q) < 3:
            continue
        body += (f'<path d="M {p[0]:.1f} {p[1]:.1f} L {q[0]:.1f} {q[1]:.1f}" stroke="{INK}" stroke-width="0.1" '
                 f'marker-end="url(#{marker_id(INK)})" fill="none"/>\n')
    # Number the letters of the word where the boundary meets them.
    tls = next(ls for ls in trefoil.line_segments if ls.t_label)
    spots = {'t^{-1}': f.p((tls.x_right, tls.y_right)), **{f'{{{dc.chord.x}}}': f.p(crossing_point(dc.chord))
                                                         for dc in disk.disk_corners}}
    badge_offsets = {'t^{-1}': (4, 20), '{1}': (0, -44), '{2}': (0, -44), '{3}': (0, -44)}
    for k, letter in enumerate(letters, start=1):
        (x, y), (dx, dy) = spots[letter], badge_offsets[letter]
        body += f'<circle cx="{x + dx:.1f}" cy="{y + dy:.1f}" r="9" fill="{INK}"/>\n'
        body += text(x + dx, y + dy + 1, str(k), size=11, fill='white', weight='bold')
    ly = oy + sy * 3.4 + 40
    body += rich(ox + w / 2, ly, 'Base-pointed word from lch_base_pointed_dga, letters 1 to 4: ' + ' '.join(letters),
                 size=13, weight='bold')
    body += rich(ox + w / 2, ly + 20, 'From {4} the boundary runs left along the top, passes t0 against the '
                 'orientation (t^{-1}),', size=12)
    body += text(ox + w / 2, ly + 37, 'then right along the bottom through {1}, {2}, {3}. lch_dga writes the same term '
                 'as {1}*{2}*{3}/t_0.', size=12)
    write('base_point_disk.svg', svg_document(ox + w + 60, ly + 55, body))


# ---------------------------------------------------------------------------------------------------------------
# Section 11.2: persistence rank and stability
# ---------------------------------------------------------------------------------------------------------------

def fig_persistence_stability():
    """persistence_stability.svg (section 11.2): the subcomplexes F_4, F_6, F_8 of the trefoil's cyclic complex, the
    dimensions of H_0 of each and the ranks of the maps between them, as compute_surgery_ch computes them (window 0
    for the dimensions, window 2 for the ranks; well under a second). Below, schematic bars of classes by the weights
    where they are born and die, which show what each number counts."""
    from legendrian_links.surgery import compute_surgery_ch
    trefoil = ll.PlatDiagram(n_strands=4, front_crossings=[1, 1, 1])
    dims = {w: compute_surgery_ch(trefoil, degrees=[0], max_weight=w).h[0] for w in (4, 6, 8)}
    rank_46 = compute_surgery_ch(trefoil, degrees=[0], max_weight=4, window=2).h[0]
    result_68 = compute_surgery_ch(trefoil, degrees=[0], max_weight=6, window=2)
    rank_68, stable = result_68.h[0], result_68.h_stable[0]
    assert stable == (rank_46 == rank_68)

    x0, scale = 50, 56

    def X(w):
        return x0 + scale * w

    width = 840
    body = text(width / 2, 24, 'Persistence rank and stability', size=17, weight='bold')
    body += text(width / 2, 46, 'The trefoil\'s cyclic complex in degree 0, with W = 6 and window 2, as in section '
                 '11.3', size=12, fill=MUTED)
    # The weight axis and the nested subcomplexes.
    ay = 84
    body += (f'<line x1="{X(0)}" y1="{ay}" x2="{X(9.3)}" y2="{ay}" stroke="{INK}" stroke-width="1.5" '
             f'marker-end="url(#{marker_id(INK)})"/>\n')
    for w in range(10):
        body += f'<line x1="{X(w)}" y1="{ay - 4}" x2="{X(w)}" y2="{ay + 4}" stroke="{INK}"/>\n'
        body += text(X(w), ay - 14, str(w), size=12, weight='bold' if w in (4, 6, 8) else 'normal',
                     fill=INK if w in (4, 6, 8) else MUTED)
    body += text(X(9.5), ay, 'action weight', size=12, fill=MUTED, anchor='start')
    for k, w in enumerate((8, 6, 4)):
        y = ay + 20 + 22 * k
        body += (f'<rect x="{X(0)}" y="{y}" width="{X(w) - X(0)}" height="16" rx="4" fill="{COLORS[0]}" '
                 f'fill-opacity="{0.18 + 0.14 * k:.2f}"/>\n')
        body += rich(X(w) + 8, y + 8, f'F_{{{w}}}', size=13, anchor='start', weight='bold')
    body += rich(X(9.5), ay + 42, 'F_{W}: the cyclic words of weight', size=12, anchor='start', fill=MUTED)
    body += rich(X(9.5), ay + 59, 'at most W, nested as W grows', size=12, anchor='start', fill=MUTED)
    # Homology of each and the maps between them.
    hy = ay + 140
    hx = {4: 150, 6: width / 2, 8: width - 150}
    for w in (4, 6, 8):
        body += (f'<rect x="{hx[w] - 70}" y="{hy - 21}" width="140" height="42" rx="8" fill="#eef4fb" '
                 f'stroke="{COLORS[0]}" stroke-width="1.3"/>\n')
        body += rich(hx[w], hy - 7, f'H_{{0}}(F_{{{w}}})', size=14, weight='bold')
        body += text(hx[w], hy + 11, f'dimension {dims[w]}', size=12, fill=MUTED)
    for (a, b), r, label, color in (((4, 6), rank_46, 'checked against', MUTED),
                                    ((6, 8), rank_68, 'reported as h₀', COLORS[1])):
        body += (f'<line x1="{hx[a] + 74}" y1="{hy}" x2="{hx[b] - 76}" y2="{hy}" stroke="{color}" stroke-width="2" '
                 f'marker-end="url(#{marker_id(INK)})"/>\n')
        body += text((hx[a] + hx[b]) / 2, hy - 26, f'rank {r}', size=14, weight='bold', fill=color)
        body += text((hx[a] + hx[b]) / 2, hy - 44, label, size=12, fill=color)
    # Schematic bars: classes by the weights where they appear and die.
    by = hy + 60
    body += text(X(0), by, 'Schematic: each bar is a class of H₀, from the weight where it appears to the weight '
                 'where a boundary kills it.', size=12, anchor='start', fill=MUTED)
    for w in (4, 6, 8):
        body += (f'<line x1="{X(w)}" y1="{by + 14}" x2="{X(w)}" y2="{by + 106}" stroke="#bbbbbb" '
                 f'stroke-dasharray="4 4"/>\n')
    bars = [(1.5, 9.2, COLORS[2], 'alive from 4 to 8: counted by both ranks'),
            (5, 9.2, COLORS[2], 'appears after 4: counted by h₀ only'),
            (3, 7, COLORS[3], 'killed at 7: counted by the check and by dim H₀(F₆), not by h₀')]
    for k, (a, b, color, label) in enumerate(bars):
        y = by + 32 + 28 * k
        body += (f'<line x1="{X(a)}" y1="{y}" x2="{X(b)}" y2="{y}" stroke="{color}" stroke-width="7" '
                 f'stroke-linecap="round"/>\n')
        if b >= 9:
            body += (f'<line x1="{X(b) - 2}" y1="{y}" x2="{X(b) + 8}" y2="{y}" stroke="{color}" stroke-width="1" '
                     f'marker-end="url(#{marker_id(INK)})"/>\n')
        body += text(X(9.5), y, label, size=12, anchor='start') if b >= 9 else text(X(b) + 14, y, label, size=12,
                                                                                 anchor='start')
    verdict = 'stable' if stable else 'not stable'
    body += text(width / 2, by + 132, f'h₀ = {rank_68} differs from {rank_46}, so degree 0 is {verdict}. '
                 f'dim H₀(F₆) = {dims[6]} would also count {dims[6] - rank_68} classes that die by weight 8.', size=13)
    write('persistence_stability.svg', svg_document(width, by + 152, body))


# ---------------------------------------------------------------------------------------------------------------
# Section 7.2: the bilinearized pipeline
# ---------------------------------------------------------------------------------------------------------------

def fig_bilinearized_pipeline():
    """bilinearized_pipeline.svg (section 7.2): the four steps that compute the bilinearized homology of every pair of
    augmentations, with how often each runs for the trefoil over Z/2 (read from the code: 10 slots, the
    distinct words around their kept letters, 5 augmentations, 25 ordered pairs in one block, and one degree with a
    nonzero differential), and one slot drawn out."""
    from legendrian_links.algebra.bilinearized import BLOCK_PAIRS
    trefoil = ll.PlatDiagram(n_strands=4, front_crossings=[1, 1, 1])
    trefoil.set_lch(coeff_mod=2)
    dga = trefoil.lch_dga
    slots = dga.bilinearized_slots()
    n_augs = dga.n_augs
    pairs = len(dga.bilin_polys)
    assert pairs <= BLOCK_PAIRS     # one block
    degrees = sorted(set(dga.gradings.values()))
    # Degrees k where the matrix of d from degree k to k - 1 is not empty (generators in both degrees).
    rank_degrees = [k for k in degrees if k - 1 in degrees]
    names = [str(g) for g in dga.gradings]
    words = {word for sl in slots for word in sl[3:]}
    # The slot drawn out: the word {1}{2}{3} of d{4} with {2} kept.
    slot = next(sl for sl in slots if names[sl[0]] == '{4}' and names[sl[1]] == '{2}')
    g, kept, coeff, before, after = slot
    width = 860
    body = text(width / 2, 24, 'Bilinearized homology of every pair of augmentations', size=17, weight='bold')
    body += text(width / 2, 46, f'The trefoil over Z/2: {len(slots)} slots, {n_augs} augmentations, {pairs} ordered '
                 'pairs', size=12, fill=MUTED)
    steps = [
        ('1. Slots', 'once per DGA', '1 run', [f'{len(slots)} places where a', 'word can contribute']),
        ('2. Factors', 'once per distinct word', f'{len(words)} runs',
         ['values of the word at', f'all {n_augs} augmentations']),
        ('3. Differentials', 'once per block of pairs', '1 run',
         ['sums of left factor of ε₁', 'times right factor of ε₂']),
        ('4. Ranks', 'per block and degree', '1 run' if len(rank_degrees) == 1 else f'{len(rank_degrees)} runs',
         [f'{pairs} ranks at once', f'(here only {rank_degrees[0]} → {rank_degrees[0] - 1})']),
    ]
    bw, bh, gap = 180, 118, 32
    x0 = (width - 4 * bw - 3 * gap) / 2
    by = 70
    for k, (title, when, runs, lines) in enumerate(steps):
        bx = x0 + k * (bw + gap)
        body += (f'<rect x="{bx}" y="{by}" width="{bw}" height="{bh}" rx="9" fill="#eef4fb" stroke="{COLORS[0]}" '
                 f'stroke-width="1.5"/>\n')
        body += text(bx + bw / 2, by + 20, title, size=14, weight='bold')
        body += text(bx + bw / 2, by + 39, when, size=12, fill=MUTED)
        for j, line in enumerate(lines):
            body += text(bx + bw / 2, by + 62 + 16 * j, line, size=12)
        body += (f'<rect x="{bx + bw / 2 - 36}" y="{by + bh - 6}" width="72" height="22" rx="11" '
                 f'fill="{COLORS[1]}"/>\n')
        body += text(bx + bw / 2, by + bh + 5, runs, size=12, fill='white', weight='bold')
        if k < 3:
            body += (f'<line x1="{bx + bw + 3}" y1="{by + bh / 2}" x2="{bx + bw + gap - 3}" y2="{by + bh / 2}" '
                     f'stroke="{INK}" stroke-width="1.6" marker-end="url(#{marker_id(INK)})"/>\n')
    # One slot drawn out.
    sy = by + bh + 62
    body += text(width / 2, sy, f'One slot: the word {"".join(names[x] for x in (*before, kept, *after))} of '
                 f'∂{names[g]}, with {names[kept]} kept', size=14, weight='bold')
    word = [(names[x], 'left') for x in before] + [(names[kept], 'kept')] + [(names[x], 'right') for x in after]
    tw, tg = 70, 16
    tx0 = width / 2 - (len(word) * tw + (len(word) - 1) * tg) / 2
    for k, (name, role) in enumerate(word):
        bx = tx0 + k * (tw + tg)
        fill, stroke = (KEPT_FILL, KEPT) if role == 'kept' else (DIAG_FILL, COLORS[0])
        body += (f'<rect x="{bx}" y="{sy + 18}" width="{tw}" height="34" rx="6" fill="{fill}" stroke="{stroke}" '
                 f'stroke-width="1.5"/>\n')
        body += text(bx + tw / 2, sy + 36, name, size=15, weight='bold')
        below = {'left': f'ε₁({name})', 'right': f'ε₂({name})', 'kept': 'kept'}[role]
        body += text(bx + tw / 2, sy + 68, below, size=13, fill=KEPT if role == 'kept' else COLORS[0])
    body += text(width / 2, sy + 96, f'It adds {coeff} · ε₁({"".join(names[x] for x in before)}) · '
                 f'ε₂({"".join(names[x] for x in after)}) to the coefficient of {names[kept]} in ∂{names[g]}: '
                 'the left factor comes from ε₁ in step 2, the right one from ε₂.', size=12)
    body += text(width / 2, sy + 120, f'Results: lin_poly_list {dga.lin_poly_list}, bilin_poly_list '
                 f'{dga.bilin_poly_list}', size=12, fill=MUTED)
    write('bilinearized_pipeline.svg', svg_document(width, sy + 138, body))


# ---------------------------------------------------------------------------------------------------------------
# Section 9.3: a disk inscribed into PD({2,5}) of the polyfillable link
# ---------------------------------------------------------------------------------------------------------------

def fig_polyfillable_inscription():
    """polyfillable_inscription.svg (section 9.3): the polyfillable link's disk with positive corner {5} and negative
    corners {1} and {4}, and its inscription into the two-gon PD({2,5}). The region cut off by {4} contains the vertex
    {2}, which is a letter of the word but not a corner of the disk. The output words are {2,4} and {1}, the term
    {2,4}{1} of the differential of {2,5}, which the code computes."""
    poly = ll.PlatDiagram(n_strands=6, front_crossings=[3, 1, 2, 2, 1, 3, 3], rsft_algebra='tensor')
    disk = next(d for d in poly.disks
                if [(dc.corner, dc.chord.x) for dc in d.disk_corners] == [('d', 1), ('d', 4), ('r', 5)])
    poly.set_rsft()
    diff = next(d for g, d in poly.rsft_dga.differentials.items() if str(g) == '{2,5}')
    assert '{2,4}*{1}' in str(diff), diff
    chords = {c.x: c for c in poly.chords}
    top = {x: chords[x].top_line_segment.knot_label for x in (1, 2, 4, 5)}
    bottom = {x: chords[x].bottom_line_segment.knot_label for x in (1, 2, 4, 5)}
    sx, sy = 40, 40
    ox, oy = 30, 70
    f = Frame(ox, oy, sx, sy)
    w = sx * poly.max_x_right
    body = text(ox + w / 2, 24, "The disk ('d', 1), ('d', 4), ('r', 5) of the polyfillable link", size=14,
                weight='bold')
    body += draw_disk_fill(disk, f, DISK_FILLS[0])
    sides = {dc.chord.x: 'below' for dc in disk.disk_corners if dc.corner == 'd'}
    body += draw_resolved(poly, f, arrows=False, base_points=False, label_size=11,
                          chord_label_side=lambda c: sides.get(c.x, 'below' if c.y >= 2 else 'above'))
    body += draw_disk(disk, f, DISK_FILLS[0])
    ly = oy + sy * 5 + 40
    for k in range(2):
        x = ox + 160 * k
        body += f'<line x1="{x}" y1="{ly}" x2="{x + 24}" y2="{ly}" stroke="{COLORS[k]}" stroke-width="3"/>\n'
        body += text(x + 30, ly, f'component {k}', size=12, anchor='start')

    # PD({2,5}): a two-gon with {2} on the left and {5} on the right. Going counterclockwise from {5}: the upper
    # edge, from {5} to {2}, is labeled top({5}); the lower edge, from {2} to {5}, is labeled top({2}).
    cx, cy, half, bulge = ox + w + 175, 175, 125, 105
    L, R = (cx - half, cy), (cx + half, cy)

    def upper(t):
        # From L (t = 0) to R (t = 1), bulging up.
        return ((1 - t) ** 2 * L[0] + 2 * t * (1 - t) * cx + t ** 2 * R[0],
                (1 - t) ** 2 * cy + 2 * t * (1 - t) * (cy - bulge) + t ** 2 * cy)

    def lower(t):
        return ((1 - t) ** 2 * L[0] + 2 * t * (1 - t) * cx + t ** 2 * R[0],
                (1 - t) ** 2 * cy + 2 * t * (1 - t) * (cy + bulge) + t ** 2 * cy)

    def pts(fn, a, b, n=24):
        return [fn(a + (b - a) * i / n) for i in range(n + 1)]

    def poly_svg(points, fill):
        return ('<polygon points="' + ' '.join(f'{x:.1f},{y:.1f}' for x, y in points) + f'" fill="{fill}"/>\n')

    body += text(cx, 24, 'PD(w) for w = {2,5}', size=14, weight='bold')
    t4u, t4l = 0.3, 0.3        # where the cut of {4} meets the upper and lower edges
    n1a, n1b = 0.52, 0.82      # where the cut of {1} meets the upper edge

    def dip(t):
        # The cut of {1}: a curve from upper(n1a) to upper(n1b) that dips into the two-gon.
        (x0, y0), (x1, y1) = upper(n1a), upper(n1b)
        mx, my = (x0 + x1) / 2, (y0 + y1) / 2 + 42
        return ((1 - t) ** 2 * x0 + 2 * t * (1 - t) * mx + t ** 2 * x1,
                (1 - t) ** 2 * y0 + 2 * t * (1 - t) * my + t ** 2 * y1)

    inner = pts(lower, t4l, 1) + pts(upper, 1, n1b) + pts(dip, 1, 0) + pts(upper, n1a, t4u)
    body += (poly_svg(inner, DISK_FILLS[0])).replace('/>', ' fill-opacity="0.6"/>')
    body += poly_svg(pts(upper, t4u, 0) + pts(lower, 0, t4l), '#eeeeee')
    body += poly_svg(pts(upper, n1a, n1b) + pts(dip, 1, 0), '#eeeeee')
    for fn, label, comp, t_lab, dy in ((upper, f'edge {top[5]}', top[5], 0.5, -18),
                                       (lower, f'edge {top[2]}', top[2], 0.5, 18)):
        d = 'M ' + ' L '.join(f'{x:.1f} {y:.1f}' for x, y in pts(fn, 0, 1, 48))
        body += f'<path d="{d}" fill="none" stroke="{COLORS[comp]}" stroke-width="4"/>\n'
        x, y = fn(t_lab)
        body += text(x + (60 if fn is upper else 0), y + dy, label, size=12, fill=COLORS[comp])
    for fn, label, off in ((lambda t: (upper(t4u)[0] + t * (lower(t4l)[0] - upper(t4u)[0]),
                                       upper(t4u)[1] + t * (lower(t4l)[1] - upper(t4u)[1])), '−{4}', (26, 0)),
                           (dip, '−{1}', (0, 18))):
        d = 'M ' + ' L '.join(f'{x:.1f} {y:.1f}' for x, y in pts(fn, 0, 1))
        body += f'<path d="{d}" fill="none" stroke="{INK}" stroke-width="1.8" stroke-dasharray="5 3"/>\n'
        mx, my = fn(0.5)
        body += text(mx + off[0], my + off[1], label, size=13, weight='bold')
    for (x, y), name, dx in ((L, '{2}', -22), (R, '{5}', 22)):
        body += f'<circle cx="{x:.1f}" cy="{y:.1f}" r="5" fill="{INK}"/>\n'
        body += text(x + dx, y, name, size=14, weight='bold')
    body += text(R[0] - 42, cy, '+{5}', size=13, weight='bold')
    body += text(cx, cy + bulge / 2 + 48, 'The region cut off by {4} holds the vertex {2}.', size=12)
    body += text(cx, cy + bulge / 2 + 66, 'Output words {2,4} and {1}: the term {2,4}{1} of ∂{2,5}', size=12,
                 fill=MUTED)
    assert bottom[5] == top[2] and bottom[2] == top[5]
    write('polyfillable_inscription.svg', svg_document(cx + half + 50, ly + 22, body))


# ---------------------------------------------------------------------------------------------------------------
# Section 3.1: the cusp rules of the Maslov potential
# ---------------------------------------------------------------------------------------------------------------

def fig_maslov_cusp_rules():
    """maslov_cusp_rules.svg (section 3.1): why the rule at a right cusp looks reversed. A left cusp, the same in the
    front and in the resolved diagram; a right cusp of the front; and its resolution, Ng's loop, where the crossing
    swaps the branches before the cusp. Each panel shows a walk that turns downwards at the cusp and the change of the
    potential along it, as assign_local_maslov_potentials applies it. Branch labels: the upper branch of a cusp of
    the front has potential one more than the lower one."""
    sx, sy = 62, 56
    walk = INK
    strand = COLORS[0]

    def curve(frame, pieces, width=3.0, color=strand):
        return (f'<path d="{path_d(frame, pieces)}" fill="none" stroke="{color}" stroke-width="{width}" '
                f'stroke-linecap="round"/>\n')

    def arrows(frame, b, ts=(0.5,)):
        out = ''
        for t in ts:
            p, q = frame.p(point_at(b, t)), frame.p(point_at(b, t + 0.08))
            out += (f'<path d="M {p[0]:.1f} {p[1]:.1f} L {q[0]:.1f} {q[1]:.1f}" stroke="{walk}" stroke-width="0.1" '
                    f'marker-end="url(#{marker_id(walk)})" fill="none"/>\n')
        return out

    def label(frame, pt, s, dy):
        x, y = frame.p(pt)
        return text(x, y + dy, s, size=13, weight='bold', halo=True)

    body = text(430, 24, 'The cusp rules of the Maslov potential', size=17, weight='bold')
    body += text(430, 46, 'At a cusp of the front the upper branch has potential one more than the lower branch',
                 size=12, fill=MUTED)
    oy = 142
    # Panel 1: a left cusp. The walk comes in along the upper branch, leftwards, and leaves along the lower one.
    f = Frame(70, oy, sx, sy)
    up = [bezier(0, 0.5, 1, 0), bezier(1, 0, 2.2, 0)]
    low = [bezier(0, 0.5, 1, 1), bezier(1, 1, 2.2, 1)]
    body += text(70 + sx * 1.1, 82, 'Left cusp, resolved', size=14, weight='bold')
    body += text(70 + sx * 1.1, 100, 'branches as in the front', size=12, fill=MUTED)
    body += curve(f, up) + curve(f, low)
    body += arrows(f, reverse(up[1])) + arrows(f, low[1])
    body += label(f, (1.6, 0), 'μ + 1', -16) + label(f, (1.6, 1), 'μ', 18)
    body += text(70 + sx * 1.1, oy + sy * 1 + 52, 'walk turns downwards:', size=12)
    body += text(70 + sx * 1.1, oy + sy * 1 + 70, 'from μ + 1 to μ, subtract 1', size=13, weight='bold')

    # Panel 2: a right cusp of the front.
    f = Frame(340, oy, sx, sy)
    # A cusp of the front is pointed: both branches arrive horizontally at the cusp point.
    up = [bezier(0, 0, 1.2, 0), [(1.2, 0), (1.65, 0), (1.75, 0.5), (2.2, 0.5)]]
    low = [bezier(0, 1, 1.2, 1), [(1.2, 1), (1.65, 1), (1.75, 0.5), (2.2, 0.5)]]
    body += text(340 + sx * 1.1, 82, 'Right cusp in the front', size=14, weight='bold')
    body += text(340 + sx * 1.1, 100, 'before the resolution', size=12, fill=MUTED)
    body += curve(f, up) + curve(f, low)
    body += label(f, (0.6, 0), 'μ + 1', -16) + label(f, (0.6, 1), 'μ', 18)
    body += text(340 + sx * 1.1, oy + sy * 1 + 52, 'the same rule:', size=12)
    body += text(340 + sx * 1.1, oy + sy * 1 + 70, 'upper branch μ + 1, lower μ', size=13, weight='bold')

    # Panel 3: its resolution, Ng's loop. The descending strand of the crossing passes over.
    f = Frame(590, oy, sx, sy)
    upper_in, lower_in = bezier(0, 0, 1, 0), bezier(0, 1, 1, 1)
    over, under = bezier(1, 0, 2, 1), bezier(1, 1, 2, 0)
    loop_top, loop_bottom = bezier(2, 0, 3, 0.5), bezier(2, 1, 3, 0.5)
    body += text(590 + sx * 1.5, 82, 'Right cusp, resolved', size=14, weight='bold')
    body += text(590 + sx * 1.5, 100, 'Ng\'s loop: a crossing, then the turn', size=12, fill=MUTED)
    left, right = split(under)
    body += curve(f, [upper_in]) + curve(f, [lower_in])
    body += curve(f, [split(left, 0.86)[0]]) + curve(f, [split(right, 0.14)[1]])
    body += curve(f, [split(split(over, 0.3)[1], 0.57)[0]], width=10, color='white') + curve(f, [over])
    body += curve(f, [loop_top]) + curve(f, [loop_bottom])
    # The walk: along the loop's upper branch to the right, round the cusp, back along the lower branch.
    body += arrows(f, lower_in) + arrows(f, under, (0.66,)) + arrows(f, reverse(over), (0.2,))
    body += arrows(f, reverse(upper_in))
    body += label(f, (0.5, 0), 'μ + 1', -16) + label(f, (0.5, 1), 'μ', 18)
    body += label(f, (2.45, 0.12), 'μ', -16) + label(f, (2.45, 0.88), 'μ + 1', 18)
    body += text(590 + sx * 1.5, oy + sy * 1 + 52, 'walk turns downwards:', size=12)
    body += text(590 + sx * 1.5, oy + sy * 1 + 70, 'from μ to μ + 1, add 1', size=13, weight='bold')
    body += text(430, oy + sy + 106, 'The crossing swaps the branches, so the upper branch of the loop carries the '
                 'front\'s lower branch.', size=12, fill=MUTED)
    write('maslov_cusp_rules.svg', svg_document(860, oy + sy + 124, body))


# ---------------------------------------------------------------------------------------------------------------
# The reading map at the top of the document
# ---------------------------------------------------------------------------------------------------------------

def fig_reading_map():
    """reading_map.svg (top of the document): which sections build on which. Sections 2 to 4 feed everything; 5 to 8
    (LCH) and 9 to 10 (the PDA) are two branches; 11 uses 5 and 8 (8 builds on 5, so one arrow path shows both); 12
    to 15 are for reference."""
    nodes = {
        'base': (100, 95, '2 to 4', 'diagrams, gradings, disks'),
        '5': (290, 45, '5', 'LCH DGA'),
        '6': (450, 45, '6', 'augmentations'),
        '7': (610, 45, '7', '(bi)linearized'),
        '8': (450, 112, '8', '1-handles'),
        '11': (610, 112, '11', 'surgery'),
        '9': (290, 168, '9', 'PDA (RSFT)'),
        '10': (450, 168, '10', 'spectral sequences'),
    }
    edges = [('base', '5'), ('base', '9'), ('5', '6'), ('6', '7'), ('5', '8'), ('8', '11'), ('9', '10')]
    h = 42

    def width_of(key):
        return 172 if key == 'base' else 132

    body = ''
    for a, b in edges:
        (x1, y1), (x2, y2) = nodes[a][:2], nodes[b][:2]
        # From the right side of a to the left side of b (or the top of b when b is right above or below a).
        if abs(x1 - x2) < 1:
            p1, p2 = (x1, y1 + h / 2 * (1 if y2 > y1 else -1)), (x2, y2 - h / 2 * (1 if y2 > y1 else -1) - 3)
        else:
            p1, p2 = (x1 + width_of(a) / 2, y1), (x2 - width_of(b) / 2 - 3, y2)
        body += (f'<line x1="{p1[0]:.1f}" y1="{p1[1]:.1f}" x2="{p2[0]:.1f}" y2="{p2[1]:.1f}" stroke="#999999" '
                 f'stroke-width="1.5" marker-end="url(#arrow-999999)"/>\n')
    for key, (x, y, num, name) in nodes.items():
        w = width_of(key)
        fill = '#f6f6f6' if key == 'base' else ('#fdf0e6' if key in ('9', '10') else '#eef4fb')
        stroke = MUTED if key == 'base' else (COLORS[1] if key in ('9', '10') else COLORS[0])
        body += (f'<rect x="{x - w / 2}" y="{y - h / 2}" width="{w}" height="{h}" rx="8" fill="{fill}" '
                 f'stroke="{stroke}" stroke-width="1.4"/>\n')
        body += text(x, y - 8, 'Sections ' + num if key == 'base' else 'Section ' + num, size=12, weight='bold')
        body += text(x, y + 10, name, size=12, fill='#444444')
    body += text(100, 168, 'Sections 12 to 15:', size=12, weight='bold')
    body += text(100, 185, 'reference, read any time', size=12, fill='#444444')
    write('reading_map.svg', svg_document(700, 205, body))


def main():
    """Draw this document's figures."""
    fig_one_handle_gompf()
    fig_orientation_signs()
    fig_mk_coefficient()
    fig_trefoil_rulings()
    fig_base_point_disk()
    fig_persistence_stability()
    fig_bilinearized_pipeline()
    fig_polyfillable_inscription()
    fig_maslov_cusp_rules()
    fig_reading_map()
