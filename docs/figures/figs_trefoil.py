# ruff: noqa: F405  (the helpers come from the star import of make_figures below)
"""Figures for docs/trefoil_walkthrough.md.

Run through make_figures.py, which calls main().
"""
import sympy
from make_figures import *  # noqa: F403  (the shared SVG helpers and constants)

# The colour of an orientation sign (the sign of a term of the differential), and of the base point t_0, which
# draw_resolved draws in this red.
SIGN_COLOR = COLORS[3]
BASE_COLOR = '#c0392b'
# The fill of each of the trefoil's disks, by family, as in trefoil_all_disks.svg.
FAMILY_FILL = {0: DISK_FILLS[0], 1: DISK_FILLS[0], 2: DISK_FILLS[0], 3: DISK_FILLS[1], 4: DISK_FILLS[1],
               5: DISK_FILLS[1], 6: '#dddddd', 7: '#dddddd', 8: DISK_FILLS[3], 9: DISK_FILLS[3]}


def trefoil():
    """The trefoil of the walkthrough, n_strands=4, front_crossings=[1, 1, 1]."""
    return ll.PlatDiagram(n_strands=4, front_crossings=[1, 1, 1])


def esc(s):
    """s escaped for SVG text."""
    return s.replace('&', '&amp;').replace('<', '&lt;').replace('>', '&gt;')


# Advance widths of Helvetica glyphs (from its AFM metrics, in thousandths of an em), regular and bold, for laying
# out text made of coloured pieces.
_W_REG = dict(zip('abcdefghijklmnopqrstuvwxyz', [556, 556, 500, 556, 556, 278, 556, 556, 222, 222, 500, 222, 833,
                                                   556, 556, 556, 556, 333, 500, 278, 556, 500, 722, 500, 500, 500],
                  strict=True))
_W_BOLD = dict(zip('abcdefghijklmnopqrstuvwxyz', [556, 611, 556, 611, 556, 333, 611, 611, 278, 278, 556, 278, 889,
                                                    611, 611, 611, 611, 389, 556, 333, 611, 556, 778, 556, 556, 500],
                   strict=True))
_W_PUNCT = {' ': 278, '{': 334, '}': 334, '(': 333, ')': 333, '[': 278, ']': 278, ',': 278, '.': 278, ':': 278,
            ';': 278, '-': 333, '+': 584, '−': 584, '=': 584, '×': 584, '|': 260, "'": 191, '/': 278, '→': 1000,
            '_': 556, '…': 1000, '·': 278}


def text_width(s, size, weight='normal'):
    """The width in pixels of s in Helvetica at this size."""
    letters = _W_BOLD if weight == 'bold' else _W_REG
    total = 0
    for ch in s:
        if ch.isdigit():
            total += 556
        elif ch in letters:
            total += letters[ch]
        elif ch.lower() in letters:
            total += 700 if weight == 'bold' else 667
        else:
            total += _W_PUNCT.get(ch, 600) + (55 if weight == 'bold' and ch in '{}:' else 0)
    # A little slack, so that pieces never touch when a renderer substitutes a wider font.
    return total * size / 1000 * 1.04


def rich_text(x, y, parts, size=13, anchor='middle', weight='normal'):
    """Text made of coloured pieces, laid out one text element per piece (so that every renderer places them the
    same way). parts is a list of (string, colour), (string, colour, weight) or (string, colour, weight, shift),
    where shift 'sub' or 'sup' sets the piece smaller, below or above the line."""
    pieces = []
    for part in parts:
        s, fill = part[0], part[1]
        w = part[2] if len(part) > 2 else weight
        shift = part[3] if len(part) > 3 else ''
        sz = size * 0.68 if shift else size
        pieces.append((s, fill, w, shift, sz, text_width(s, sz, w)))
    total = sum(p[5] for p in pieces)
    x0 = x - total / 2 if anchor == 'middle' else (x - total if anchor == 'end' else x)
    out = ''
    for s, fill, w, shift, sz, width in pieces:
        dy = {'sub': 0.28 * size, 'sup': -0.36 * size}.get(shift, 0)
        out += (f'<text x="{x0:.1f}" y="{y + dy:.1f}" font-size="{sz:.1f}" fill="{fill}" text-anchor="start" '
                f'font-weight="{w}" dominant-baseline="middle" xml:space="preserve">{esc(s)}</text>\n')
        x0 += width
    return out


def t_power(power, color=None, weight='bold'):
    """The pieces of t_0 to this power (-1, 1), as subscript and superscript."""
    color = color or BASE_COLOR
    parts = [('t', color, weight), ('0', color, weight, 'sub')]
    if power != 1:
        parts.append(('−1' if power == -1 else str(power), color, weight, 'sup'))
    return parts


def box(cx, cy, w, h, fill='#eef4fb', stroke=COLORS[0], rx=9, width=1.3, dash=''):
    """A rounded box centred at (cx, cy)."""
    d = f' stroke-dasharray="{dash}"' if dash else ''
    return (f'<rect x="{cx - w / 2:.1f}" y="{cy - h / 2:.1f}" width="{w:.1f}" height="{h:.1f}" rx="{rx}" '
            f'fill="{fill}" stroke="{stroke}" stroke-width="{width}"{d}/>\n')


def arrow_line(x1, y1, x2, y2, color=INK, width=1.5, dash=''):
    """A straight arrow from (x1, y1) to (x2, y2)."""
    d = f' stroke-dasharray="{dash}"' if dash else ''
    return (f'<line x1="{x1:.1f}" y1="{y1:.1f}" x2="{x2:.1f}" y2="{y2:.1f}" stroke="{color}" stroke-width="{width}"'
            f'{d} marker-end="url(#{marker_id(color)})"/>\n')


# ---------------------------------------------------------------------------------------------------------------
# Step 7: the differential, assembled
# ---------------------------------------------------------------------------------------------------------------

def lch_terms(pd):
    """The term of each LCH disk, from the code: {disk index: (positive chord column, sign, t power, word)}. The
    t power is -1 for 1/t_0 and 0 for 1; the word is the list of the negative corners' symbols, counterclockwise."""
    t0 = pd.t_symbols[0]
    terms = {}
    for k, d in enumerate(pd.disks):
        if not d.is_lch():
            continue
        pos, neg = pd.get_lch_word(d)
        power = {1: 0, 1 / t0: -1, t0: 1}[pd.get_lch_disk_t_monomial(d)]
        terms[k] = (pos.x, pd.get_lch_disk_orientation(d), power, list(neg))
    return terms


def term_parts(sign, power, word, first):
    """The coloured pieces of one term: the sign in SIGN_COLOR (left out for a leading +), the power of t_0 in the
    base point's red, the word in ink."""
    parts = []
    if not first or sign < 0:
        parts.append(('+ ' if sign > 0 else '− ', SIGN_COLOR, 'bold'))
    if power:
        parts += t_power(power) + [(' ', INK)]
    parts.append((''.join(str(s) for s in word) or '1', INK))
    return parts


def fig_trefoil_differential():
    """trefoil_differential.svg: d{4} and d{5} of the trefoil over the integers, each term under a thumbnail of
    its disk. The terms (sign, power of t_0, word) are read from the code: get_lch_word,
    get_lch_disk_orientation and get_lch_disk_t_monomial, after set_lch(coeff_mod=0); the function checks that
    they add up to pd.lch_dga.differentials. In the thumbnails the corners with orientation sign -1 are tagged in
    purple, like the term's sign, and the base point is the red dot, like the power of t_0."""
    pd = trefoil()
    pd.set_lch(coeff_mod=0, lazy_augs=True, lazy_bilin=True)
    terms = lch_terms(pd)
    t0 = pd.t_symbols[0]
    rows = [(4, [8, 1, 0, 2]), (5, [9, 4, 3, 5])]
    for g, disks in rows:
        assert sorted(disks) == sorted(k for k, t in terms.items() if t[0] == g)
        sym = next(s for s in pd.lch_dga.differentials if str(s) == f'{{{g}}}')
        total = sum(terms[k][1] * t0 ** terms[k][2] * sympy.Mul(*terms[k][3]) for k in disks)
        assert sympy.expand(total - pd.lch_dga.differentials[sym].expression) == 0
    sx, sy = 25, 20
    thumb_w = sx * pd.max_x_right
    col_w, left = 190, 120
    row_h = 190
    bp = next(ls for ls in pd.line_segments if ls.t_label)
    body = ''
    for r, (g, disks) in enumerate(rows):
        oy = 50 + r * row_h
        base = oy + sy * 3 + 52
        body += rich_text(left - 14, base, [(f'd{{{g}}} =', INK, 'bold')], size=26, anchor='end')
        for i, k in enumerate(disks):
            disk = pd.disks[k]
            cx = left + i * col_w + col_w / 2
            ox = cx - thumb_w / 2
            f = Frame(ox, oy, sx, sy)
            body += text(cx, oy - 30, f'disk {k}', size=12, fill=MUTED)
            body += draw_disk_fill(disk, f, FAMILY_FILL[k], opacity=0.75)
            body += draw_resolved(pd, f, chord_labels=False, arrows=False, base_points=False, stroke=1.6)
            body += draw_disk(disk, f, signs=True, offset=8, sign_size=12)
            # The base point; ringed where the disk's boundary passes it (a power of t_0).
            bx, by = f.p((bp.x_right, bp.y_right))
            body += f'<circle cx="{bx:.1f}" cy="{by:.1f}" r="3.2" fill="{BASE_COLOR}"/>\n'
            if terms[k][2]:
                body += (f'<circle cx="{bx:.1f}" cy="{by:.1f}" r="7.5" fill="none" stroke="{BASE_COLOR}" '
                         f'stroke-width="1.8"/>\n')
            # Corners with orientation sign -1, tagged outside the disk.
            for dc in disk.disk_corners:
                if dc.lch_orientation == -1:
                    px, py = f.p(crossing_point(dc.chord))
                    body += text(px, py + (-15 if dc.corner == 'u' else 15), '−1', size=11, fill=SIGN_COLOR,
                                 weight='bold', halo=True)
            _, sign, power, word = terms[k]
            body += rich_text(cx, base, term_parts(sign, power, word, i == 0), size=22)
    key_x, key_y = 30, 50 + 2 * row_h - 14
    body += f'<circle cx="{key_x + 8}" cy="{key_y}" r="3.2" fill="{BASE_COLOR}"/>\n'
    body += (f'<circle cx="{key_x + 8}" cy="{key_y}" r="7.5" fill="none" stroke="{BASE_COLOR}" '
             f'stroke-width="1.8"/>\n')
    body += rich_text(key_x + 24, key_y, t_power(-1) + [(':  the boundary of disks 0, 1, 2 passes the base point '
                                                       '(red dot) against the orientation', INK)],
                      size=13, anchor='start')
    body += rich_text(key_x + 1, key_y + 24, [('−1', SIGN_COLOR, 'bold'),
                                              ('    a corner with orientation sign −1; the product over the corners '
                                               'is the sign of the term', INK)], size=13, anchor='start')
    body += text(key_x, key_y + 48, '+ and the black bars are the Reeb signs of the corners: the positive corner '
                 'gives d{k}, the negative ones the word', size=13, fill=MUTED, anchor='start')
    write('trefoil_differential.svg', svg_document(left + 4 * col_w + 15, key_y + 68, body))


def main():
    """Draw this document's figures."""
    fig_trefoil_differential()
    fig_trefoil_search_tree()
    fig_trefoil_linearized_complex()
    fig_trefoil_aug_cube()
    fig_trefoil_steps()
    fig_trefoil_columns()


# ---------------------------------------------------------------------------------------------------------------
# Step 10: the search tree and the cube of augmentations
# ---------------------------------------------------------------------------------------------------------------

def trefoil_aug_dga(p=2):
    """The trefoil's LCH DGA over Z/p, with its compressed augmentations found (set_augmentations(decompress=False))
    and then decompressed."""
    pd = trefoil()
    pd.set_lch(coeff_mod=p, lazy_augs=True, lazy_bilin=True)
    dga = pd.lch_dga
    dga.set_aug_data()
    dga.set_augmentations(decompress=False)
    compressed = [dict(a) for a in dga.augmentations_compressed]
    dga.decompress_augmentations()
    return dga, compressed


def as_x(aug):
    """An augmentation {symbol: value} as the tuple (x1, x2, x3) of its values on {1}, {2}, {3}."""
    by_name = {str(k): v for k, v in aug.items()}
    return tuple(by_name[f'{{{i}}}'] for i in (1, 2, 3))


# The nodes of the zero_set search over Z/2, recorded by wrapping SolutionSearchNode.run in a run of
# set_augmentations(decompress=False) (polynomials.py), with x_i for {i}: the polynomials after the node's
# substitution, what the node did, and its children (value chosen, child). A leaf is a solution (x1, x2, x3), None for
# a free unknown. fig_trefoil_search_tree checks the leaves against dga.augmentations_compressed.
TREFOIL_SEARCH_Z2 = {
    'root': ('1 + x1 + x3 + x1 x2 x3', ['nothing to solve; branch on x1', '(it ties with x3 and comes first)'],
             [('x1 = 0', 'a'), ('x1 = 1', 'b')], None),
    'a': ('1 + x3', ['affine, so x3 = 1;', 'no polynomials left, so x2 is free'], [], (0, None, 1)),
    'b': ('x3 + x2 x3', ['nothing to solve; branch on x3', '(2 monomials, x2 has 1)'],
          [('x3 = 0', 'b0'), ('x3 = 1', 'b1')], None),
    'b0': ('0', ['the polynomial is gone,', 'so x2 is free'], [], (1, None, 0)),
    'b1': ('1 + x2', ['affine, so x2 = 1'], [], (1, 1, 1)),
}


# The same search over Z/3, recorded the same way. The search first scales the equation by 2, so that it reads
# 2 + x1 + x3 + x1 x2 x3 = 0, and the nodes below the root show that equation after their substitutions. DEAD marks
# a leaf with no solution.
DEAD = 'dead'
TREFOIL_SEARCH_Z3 = {
    'root': ('1 + 2x1 + 2x3 + 2x1 x2 x3', ['scaled by 2: 2 + x1 + x3 + x1 x2 x3;', 'branch on x1 (it ties with x3)'],
             [('x1 = 0', 'a'), ('x1 = 1', 'b'), ('x1 = 2', 'c')], None),
    'a': ('2 + x3', ['affine, so x3 = 1;', 'x2 is free'], [], (0, None, 1)),
    'b': ('x3 + x2 x3', ['nothing to solve; branch on x3', '(2 monomials, x2 has 1)'],
          [('x3 = 0', 'b0'), ('x3 = 1', 'b1'), ('x3 = 2', 'b2')], None),
    'b0': ('0', ['the polynomial is gone,', 'so x2 is free'], [], (1, None, 0)),
    'b1': ('1 + x2', ['affine, so x2 = 2'], [], (1, 2, 1)),
    'b2': ('2 + 2x2', ['affine, so x2 = 2'], [], (1, 2, 2)),
    'c': ('1 + x3 + 2x2 x3', ['nothing to solve; branch on x3', '(2 monomials, x2 has 1)'],
          [('x3 = 0', 'c0'), ('x3 = 1', 'c1'), ('x3 = 2', 'c2')], None),
    'c0': ('1', ['a nonzero constant,', 'so no solution'], [], DEAD),
    'c1': ('2 + 2x2', ['affine, so x2 = 2'], [], (2, 2, 1)),
    'c2': ('x2', ['affine, so x2 = 0'], [], (2, 0, 2)),
}


def solution_text(sol):
    """A compressed solution as the doc writes it: {x1: 0, x2: None, x3: 1}."""
    return '{' + ', '.join(f'x{i + 1}: {v}' for i, v in enumerate(sol)) + '}'


def search_tree_body(tree, pos, w, p):
    """The SVG body of a recorded zero_set search tree over Z/p (TREFOIL_SEARCH_Z2 or TREFOIL_SEARCH_Z3) with its
    nodes centred at pos and boxes w wide: each node shows its remaining equation and what it does, each edge the
    value chosen, each leaf its compressed solution and how many augmentations it stands for (or that it has none)."""
    def n_augs(sol):
        return p ** sum(v is None for v in sol)

    body = ''
    heights = {}
    for key, (_, notes, _, sol) in tree.items():
        heights[key] = 30 + 16 * len(notes) + (46 if sol and sol != DEAD else 0)
    for key, (_, _, children, _) in tree.items():
        x1, y1 = pos[key]
        for label, child in children:
            x2, y2 = pos[child]
            ya, yb = y1 + heights[key] / 2, y2 - heights[child] / 2
            body += arrow_line(x1, ya, x2, yb)
            mx, my = (x1 + x2) / 2, (ya + yb) / 2
            if abs(x2 - x1) < 1:
                body += text(mx + 8, my - 6, label, size=13, fill=COLORS[1], weight='bold', anchor='start',
                             halo=True)
                continue
            right = x2 >= x1
            body += text(mx + (10 if right else -10), my - 6, label, size=13, fill=COLORS[1], weight='bold',
                         anchor='start' if right else 'end', halo=True)
    for key, (poly, notes, _, sol) in tree.items():
        x, y = pos[key]
        h = heights[key]
        if sol == DEAD:
            fill, stroke = '#f4f4f4', MUTED
        elif sol:
            fill, stroke = '#e8f5e9', COLORS[2]
        else:
            fill, stroke = '#eef4fb', COLORS[0]
        body += box(x, y, w, h, fill=fill, stroke=stroke, dash='5,4' if sol == DEAD else '')
        top = y - h / 2
        body += text(x, top + 17, f'{poly} = 0', size=14)
        for i, note in enumerate(notes):
            body += text(x, top + 36 + 16 * i, note, size=12, fill=MUTED)
        if sol and sol != DEAD:
            n = n_augs(sol)
            ly = top + 30 + 16 * len(notes)
            body += (f'<line x1="{x - w / 2 + 12}" y1="{ly:.1f}" x2="{x + w / 2 - 12}" y2="{ly:.1f}" '
                     f'stroke="#bfe0c4"/>\n')
            body += text(x, ly + 14, solution_text(sol), size=13, weight='bold')
            body += text(x, ly + 32, f'{n} augmentation' + ('s' if n > 1 else ''), size=12, fill=COLORS[2],
                         weight='bold')
    return body


def search_tree_leaves(tree):
    """The compressed solutions at the leaves of a recorded search tree, in the order the search found them."""
    return [v[3] for v in tree.values() if v[3] is not None and v[3] != DEAD]


def fig_trefoil_search_tree():
    """trefoil_search_tree.svg and trefoil_search_tree_z3.svg: the zero_set search trees of the trefoil over Z/2 and
    Z/3, in the style of search_tree.svg. Both check their leaves against dga.augmentations_compressed."""
    for p, tree, pos, w, size, name in [
        (2, TREFOIL_SEARCH_Z2,
         {'root': (400, 58), 'a': (165, 205), 'b': (560, 190), 'b0': (420, 365), 'b1': (690, 365)},
         250, (830, 470), 'trefoil_search_tree.svg'),
        (3, TREFOIL_SEARCH_Z3,
         {'root': (600, 58), 'a': (115, 205), 'b': (340, 205), 'c': (985, 205),
          'b0': (125, 385), 'b1': (340, 385), 'b2': (555, 385),
          'c0': (770, 385), 'c1': (985, 385), 'c2': (1200, 385)},
         205, (1320, 490), 'trefoil_search_tree_z3.svg'),
    ]:
        dga, compressed = trefoil_aug_dga(p)
        leaves = search_tree_leaves(tree)
        assert leaves == [as_x(a) for a in compressed], (p, leaves)
        counts = [p ** sum(v is None for v in s) for s in leaves]
        assert sum(counts) == dga.n_augs
        body = search_tree_body(tree, pos, w, p)
        width, height = size
        takes = 'both' if p == 2 else f'all {p}'
        body += text(pos['root'][0], height - 22,
                     f'{len(leaves)} compressed solutions, {" + ".join(map(str, counts))} = {sum(counts)} '
                     f'augmentations over Z/{p} (a free unknown, None, takes {takes} values)', size=13)
        write(name, svg_document(width, height, body))


# ---------------------------------------------------------------------------------------------------------------
# Step 11: the (bi)linearized complexes
# ---------------------------------------------------------------------------------------------------------------

def linear_terms(differential):
    """The generators with nonzero coefficient in a linear Differential over Z/2, by name."""
    expr = sympy.sympify(differential.expression)
    if expr == 0:
        return []
    return sorted(str(s) for s, c in expr.as_coefficients_dict().items() if int(c) % 2)


def fig_trefoil_linearized_complex():
    """trefoil_linearized_complex.svg: the bilinearized complex of the trefoil over Z/2 for the pairs
    (aug 0, aug 0) and (aug 0, aug 1): generators by degree, an arrow for each nonzero entry of the differential
    (from get_bilin_differential), and the homology classes that survive ringed in green. The ranks are checked
    against bilin_poincare_poly."""
    dga, _ = trefoil_aug_dga(2)
    augs = dga.augmentations
    deg1, deg0 = ['{4}', '{5}'], ['{1}', '{2}', '{3}']
    panels = [((0, 0), 'linearized'), ((0, 1), 'bilinearized')]
    pw, ox0 = 405, 20
    green, arrow_color = COLORS[2], COLORS[1]
    body = ''
    for p, ((i, j), kind) in enumerate(panels):
        diff = {str(g): linear_terms(d) for g, d in dga.get_bilin_differential(augs[i], augs[j]).items()}
        # Homology over Z/2 by brute force. Degree 1: the nonzero sums of {4}, {5} with d = 0 (no degree 2).
        # Degree 0: the generators, in order, that are independent of the image and of those already chosen.
        image = [set(diff[g]) for g in deg1]
        def xor(sets):
            out = set()
            for x in sets:
                out ^= x
            return out

        kernel = [combo for combo in (['{4}'], ['{5}'], ['{4}', '{5}']) if not xor(set(diff[g]) for g in combo)]

        def span(vectors):
            out = {frozenset()}
            for v in vectors:
                out |= {s ^ frozenset(v) for s in out}
            return out

        survivors, chosen = [], list(image)
        for g in deg0:
            if frozenset({g}) not in span(chosen):
                survivors.append(g)
                chosen.append({g})
        poly = dga.bilin_poincare_poly(augs[i], augs[j])
        q = sympy.Symbol('q')
        assert sympy.expand(poly - (len(kernel) * q + len(survivors))) == 0
        ox = ox0 + p * pw
        cx = ox + pw / 2
        title = f'(aug {i}, aug {j}): {kind}'
        body += text(cx, 26, title, size=15, weight='bold')
        body += text(cx, 47, f'ε1 = {as_x(augs[i])}, ε2 = {as_x(augs[j])} on ({{1}}, {{2}}, {{3}})', size=12,
                     fill=MUTED)
        y1, y0 = 105, 225
        xs1 = {g: cx - 35 + 110 * k for k, g in enumerate(deg1)}
        xs0 = {g: cx - 85 + 105 * k for k, g in enumerate(deg0)}
        body += text(ox + 12, y1, 'degree 1', size=12, fill=MUTED, anchor='start')
        body += text(ox + 12, y0, 'degree 0', size=12, fill=MUTED, anchor='start')
        for g in deg1:
            for h in diff[g]:
                (ax, bx) = xs1[g], xs0[h]
                dx, dy = bx - ax, y0 - y1
                L = math.hypot(dx, dy)
                body += arrow_line(ax + dx / L * 21, y1 + dy / L * 21, bx - dx / L * 23, y0 - dy / L * 23,
                                   color=arrow_color, width=2)
        if kernel:
            k = kernel[0]
            xa, xb = xs1[k[0]], xs1[k[-1]]
            body += (f'<rect x="{xa - 30}" y="{y1 - 28}" width="{xb - xa + 60}" height="56" rx="28" fill="none" '
                     f'stroke="{green}" stroke-width="2.5"/>\n')
            body += text((xa + xb) / 2, y1 - 40, ' + '.join(k) + ' survives', size=12, fill=green, weight='bold')
        for g in survivors:
            body += (f'<circle cx="{xs0[g]}" cy="{y0}" r="25" fill="none" stroke="{green}" '
                     f'stroke-width="2.5"/>\n')
        for g, x, y in [(g, xs1[g], y1) for g in deg1] + [(g, xs0[g], y0) for g in deg0]:
            body += f'<circle cx="{x}" cy="{y}" r="18" fill="#eef4fb" stroke="{COLORS[0]}" stroke-width="1.5"/>\n'
            body += text(x, y + 1, g, size=14, weight='bold')
        dtext = ', '.join(f'd{g} = {" + ".join(diff[g]) or "0"}' for g in deg1)
        body += text(cx, y0 + 50, dtext, size=13)
        body += text(cx, y0 + 72, f'rank {len(deg1) - len(kernel)}: H has dimension {len(kernel)} in degree 1, '
                     f'{len(survivors)} in degree 0', size=12, fill=MUTED)
        body += rich_text(cx, y0 + 96, [('Poincaré polynomial ', INK), (str(poly), green, 'bold')], size=14)
    body += f'<line x1="{ox0 + pw}" y1="20" x2="{ox0 + pw}" y2="330" stroke="#dddddd"/>\n'
    body += text(ox0 + pw, 350, 'orange arrow: a nonzero entry of the matrix of d;  green ring: a class that '
                 'survives in homology', size=12, fill=MUTED)
    write('trefoil_linearized_complex.svg', svg_document(ox0 * 2 + 2 * pw, 370, body))


# Where each vertex of the cube is labelled: (dx, dy, text-anchor), chosen so that no label sits on an edge.
LABEL_PLACES = {(0, 0, 0): (0, 24, 'middle'), (0, 0, 1): (-16, 0, 'end'), (0, 1, 1): (0, -22, 'middle'),
                (1, 1, 1): (20, -20, 'start'), (1, 0, 1): (-14, 20, 'end'), (0, 1, 0): (14, -16, 'start'),
                (1, 1, 0): (16, 0, 'start'), (1, 0, 0): (0, 24, 'middle')}


def fig_trefoil_aug_cube():
    """trefoil_aug_cube.svg: the cube (Z/2)^3 of maps ({1}, {2}, {3}) -> Z/2, with the trefoil's 5 augmentations
    (dga.augmentations) filled and the other 3 points open. The two compressed solutions with a free x2 are drawn as
    edges parallel to the x2 axis, the third as a single ringed vertex."""
    dga, compressed = trefoil_aug_dga(2)
    augs = {as_x(a) for a in dga.augmentations}
    sols = [as_x(a) for a in compressed]
    assert len(augs) == dga.n_augs == 5
    origin, e1, e2, e3 = (150, 385), (230, 0), (110, -85), (0, -215)

    def P(v):
        return (origin[0] + v[0] * e1[0] + v[1] * e2[0] + v[2] * e3[0],
                origin[1] + v[0] * e1[1] + v[1] * e2[1] + v[2] * e3[1])

    verts = list(itertools.product((0, 1), repeat=3))
    hidden = (0, 1, 0)
    sol_colors = [COLORS[0], COLORS[1], COLORS[3]]
    body = text(320, 24, 'The 8 points of (Z/2)³ and the 5 augmentations', size=15, weight='bold')
    # The cube's edges, dashed where they are hidden behind the cube.
    for a in verts:
        for b in verts:
            if a < b and sum(x != y for x, y in zip(a, b, strict=True)) == 1:
                (x1, y1), (x2, y2) = P(a), P(b)
                dash = ' stroke-dasharray="5 4"' if hidden in (a, b) else ''
                body += (f'<line x1="{x1:.1f}" y1="{y1:.1f}" x2="{x2:.1f}" y2="{y2:.1f}" stroke="#bbbbbb" '
                         f'stroke-width="1.5"{dash}/>\n')
    # The compressed solutions: an edge along x2 for a free x2, a ring for a single point.
    for sol, color in zip(sols, sol_colors, strict=True):
        if None in sol:
            ends = [tuple(v if v is not None else c for v in sol) for c in (0, 1)]
            (x1, y1), (x2, y2) = P(ends[0]), P(ends[1])
            body += (f'<line x1="{x1:.1f}" y1="{y1:.1f}" x2="{x2:.1f}" y2="{y2:.1f}" stroke="{color}" '
                     f'stroke-width="7" stroke-linecap="round" stroke-opacity="0.85"/>\n')
        else:
            x, y = P(sol)
            body += f'<circle cx="{x:.1f}" cy="{y:.1f}" r="15" fill="none" stroke="{color}" stroke-width="3"/>\n'
    for v in verts:
        x, y = P(v)
        if v in augs:
            body += f'<circle cx="{x:.1f}" cy="{y:.1f}" r="8" fill="{INK}"/>\n'
        else:
            body += f'<circle cx="{x:.1f}" cy="{y:.1f}" r="8" fill="white" stroke="{INK}" stroke-width="1.8"/>\n'
        dx, dy, anchor = LABEL_PLACES[v]
        body += text(x + dx, y + dy, f'({v[0]}, {v[1]}, {v[2]})', size=13, anchor=anchor,
                     fill=INK if v in augs else MUTED, halo=True)
    # Axes, from just outside the origin.
    ax0 = (40, origin[1] + 20)
    for e, name in ((e1, 'x1'), (e2, 'x2'), (e3, 'x3')):
        n = math.hypot(*e)
        tip = (ax0[0] + e[0] / n * 45, ax0[1] + e[1] / n * 45)
        body += arrow_line(ax0[0], ax0[1], tip[0], tip[1], color=INK, width=1.3)
        body += text(tip[0] + e[0] / n * 13, tip[1] + e[1] / n * 13, name, size=13, weight='bold', style='italic')
    # Key: the compressed solutions.
    kx, ky = 570, 130
    body += text(kx, ky - 40, 'Compressed solutions', size=14, weight='bold', anchor='start')
    for k, (sol, color) in enumerate(zip(sols, sol_colors, strict=True)):
        y = ky + 50 * k
        if None in sol:
            body += (f'<line x1="{kx}" y1="{y}" x2="{kx + 34}" y2="{y}" stroke="{color}" stroke-width="7" '
                     f'stroke-linecap="round" stroke-opacity="0.85"/>\n')
        else:
            body += f'<circle cx="{kx + 17}" cy="{y}" r="11" fill="none" stroke="{color}" stroke-width="3"/>\n'
        n = 2 ** sum(v is None for v in sol)
        body += text(kx + 48, y - 7, solution_text(sol), size=13, anchor='start', weight='bold')
        body += text(kx + 48, y + 11, ('an edge: x2 is free, ' if n > 1 else 'a single point, ') +
                     f'{n} augmentation' + ('s' if n > 1 else ''), size=12, fill=MUTED, anchor='start')
    ly = ky + 165
    body += f'<circle cx="{kx + 17}" cy="{ly}" r="7" fill="{INK}"/>\n'
    body += text(kx + 48, ly, 'augmentation: 1 + x1 + x3 + x1 x2 x3 = 0', size=12, anchor='start')
    body += f'<circle cx="{kx + 17}" cy="{ly + 26}" r="7" fill="white" stroke="{INK}" stroke-width="1.8"/>\n'
    body += text(kx + 48, ly + 26, 'not a solution', size=12, anchor='start')
    write('trefoil_aug_cube.svg', svg_document(880, 430, body))


# ---------------------------------------------------------------------------------------------------------------
# The eleven steps
# ---------------------------------------------------------------------------------------------------------------

def fig_trefoil_steps():
    """trefoil_steps.svg: the eleven steps of the walkthrough as boxes, bracketed into PlatDiagram.__init__ (steps
    1 to 6) and set_lch (steps 7 to 11), each with what it makes for the trefoil. The numbers are read from the
    code."""
    pd = trefoil()
    knot = pd.knots[0]
    n_lch = sum(d.is_lch() for d in pd.disks)
    bp = next(ls for ls in pd.line_segments if ls.t_label)
    pd.set_lch(coeff_mod=2)
    dga = pd.lch_dga
    grading = {g.chord.x: g.grading for g in pd.lch_generators}
    deg1 = [x for x, g in sorted(grading.items()) if g == 1]
    others = [p for p in dga.bilin_poly_list if p not in dga.lin_poly_list]
    n_other_pairs = sum(1 for (i, j), p in dga.bilin_polys.items() if i != j and p in others)
    steps = [
        ('Line segments', f'{len(pd.line_segments)} segments', f'in {pd.max_x_right} columns'),
        ('Orientation', f'{pd.n_components} component', f'base point at x = {bp.x_right}'),
        ('Chords', f'{len(pd.chords)} crossings', f'{{{pd.chords[0].x}}} to {{{pd.chords[-1].x}}}'),
        ('Invariants', f'tb = {knot["tb"]}', f'rot = {knot["rot"]}'),
        ('Maslov potentials', 'one per segment', f'mismatch {knot["maslov_mismatch"]}'),
        ('Disks', f'{len(pd.disks)} disks', f'{n_lch} counted by LCH'),
        ('LCH differential', ' = '.join(f'|{{{x}}}|' for x in deg1) + ' = 1', 'd{4}, d{5} over Z'),
        ('Specialize t', 't0 = −1', f'coefficients Z/{dga.coeff_mod}'),
        ('Equations', f'{len(dga.aug_polys)} equation' + ('s' if len(dga.aug_polys) > 1 else ''),
         'in x1, x2, x3'),
        ('Solve', f'{len(dga.augmentations_compressed)} compressed', f'{dga.n_augs} augmentations'),
        ('Homology', f'linearized {dga.lin_poly_list[0]}', f'{n_other_pairs} pairs give {others[0]}'),
    ]
    assert len(dga.lin_poly_list) == 1 and len(others) == 1
    bw, bh, gap = 126, 76, 16
    x0 = 40
    rows = [(range(6), 75, 'PlatDiagram(n_strands=4, front_crossings=[1, 1, 1]): steps 1 to 6 run in __init__',
             '#eef4fb', COLORS[0]),
            (range(6, 11), 250, 'pd.set_lch(coeff_mod=2): steps 7 to 11', '#fdf0e8', COLORS[1])]
    body = ''
    centers = {}
    for idxs, y, label, tint, color in rows:
        n = len(idxs)
        width = n * bw + (n - 1) * gap
        body += (f'<rect x="{x0 - 14}" y="{y - bh / 2 - 34}" width="{width + 28}" height="{bh + 48}" rx="12" '
                 f'fill="{tint}" stroke="{color}" stroke-width="1" stroke-opacity="0.5"/>\n')
        # The set_lch label goes on the right, clear of the arrow that comes down from step 6 to step 7.
        right = idxs[0] > 0
        body += text(x0 + width if right else x0, y - bh / 2 - 17, label, size=13, weight='bold', fill=color,
                     anchor='end' if right else 'start')
        for k, i in enumerate(idxs):
            cx = x0 + bw / 2 + k * (bw + gap)
            centers[i] = (cx, y)
            title, a, b = steps[i]
            body += box(cx, y, bw, bh, fill='white', stroke=color, width=1.4)
            # The step number sits on the box's top left corner.
            body += f'<circle cx="{cx - bw / 2 + 3}" cy="{y - bh / 2 + 3}" r="11" fill="{color}"/>\n'
            body += text(cx - bw / 2 + 3, y - bh / 2 + 4, str(i + 1), size=12, weight='bold', fill='white')
            body += text(cx, y - bh / 2 + 18, title, size=12.5, weight='bold')
            body += text(cx, y + 6, a, size=12)
            body += text(cx, y + 24, b, size=12, fill=MUTED)
    for i in range(10):
        (xa, ya), (xb, yb) = centers[i], centers[i + 1]
        if ya == yb:
            body += arrow_line(xa + bw / 2 + 1, ya, xb - bw / 2 - 2, yb, color=INK, width=1.4)
    # From step 6 down to step 7: right, down, left along the gap, down.
    (xa, ya), (xb, yb) = centers[5], centers[6]
    mid = (ya + bh / 2 + yb - bh / 2) / 2 + 6
    body += (f'<path d="M {xa:.1f} {ya + bh / 2:.1f} L {xa:.1f} {mid:.1f} L {xb:.1f} {mid:.1f} '
             f'L {xb:.1f} {yb - bh / 2 - 2:.1f}" fill="none" stroke="{INK}" stroke-width="1.4" '
             f'marker-end="url(#{marker_id(INK)})"/>\n')
    write('trefoil_steps.svg', svg_document(x0 * 2 + 6 * bw + 5 * gap, 320, body))


# ---------------------------------------------------------------------------------------------------------------
# Step 1: the columns and the straight segments
# ---------------------------------------------------------------------------------------------------------------

def fig_trefoil_columns():
    """trefoil_columns.svg: the trefoil's 28 line segments as the code stores them, straight from (x, y_left) to
    (x + 1, y_right) (ls.to_array()), in columns x = 0 to 6 labelled at their centres. Column 1 is highlighted and
    its four segments are printed as the doctest prints them. Crossings are circled and named {x}; the
    under-strand (bottom_line_segment) has a gap."""
    pd = trefoil()
    hl = COLORS[1]
    sx, sy = 104, 64
    ox, oy = 78, 62
    f = Frame(ox, oy, sx, sy)
    under = {id(c.bottom_line_segment) for c in pd.chords}
    col1 = [ls for ls in pd.line_segments if ls.x_left == 1]
    body = text(ox + sx * pd.max_x_right / 2, 24,
                f'The trefoil as the code stores it: {len(pd.line_segments)} straight segments in '
                f'{pd.max_x_right} columns', size=15, weight='bold')
    x1a, _ = f.p((1, 0))
    body += (f'<rect x="{x1a:.1f}" y="{oy - 0.5 * sy:.1f}" width="{sx}" height="{3.9 * sy:.1f}" fill="#fdf0e8"/>\n')
    body += column_guides(pd, f, top=-0.5, bottom=3.4, labels=False)
    for x in range(pd.max_x_right):
        px, py = f.p((x + 0.5, 3.4))
        body += text(px, py + 12, f'column {x}', size=12, fill=hl if x == 1 else MUTED,
                     weight='bold' if x == 1 else 'normal')
    for y in range(pd.n_strands):
        px, py = f.p((0, y))
        body += text(px - 14, py, f'y = {y}', size=12, fill=MUTED, anchor='end')
    for ls in pd.line_segments:
        (xa, ya), (xb, yb) = ls.to_array()
        color, width = (hl, 3.4) if ls.x_left == 1 else ('#444444', 2)
        pieces = [((xa, ya), (xb, yb))]
        if id(ls) in under:
            def at(t, xa=xa, ya=ya, xb=xb, yb=yb):
                return (xa + (xb - xa) * t, ya + (yb - ya) * t)
            pieces = [((xa, ya), at(0.39)), (at(0.61), (xb, yb))]
        for a, b in pieces:
            (pa, qa), (pb, qb) = f.p(a), f.p(b)
            body += (f'<line x1="{pa:.1f}" y1="{qa:.1f}" x2="{pb:.1f}" y2="{qb:.1f}" stroke="{color}" '
                     f'stroke-width="{width}" stroke-linecap="round"/>\n')
    for c in pd.chords:
        px, py = f.p(crossing_point(c))
        body += text(px, py + (-24 if c.y == 0 else 24), f'{{{c.x}}}', size=13, weight='bold', halo=True)
        body += f'<circle cx="{px:.1f}" cy="{py:.1f}" r="13" fill="none" stroke="{MUTED}" stroke-width="1.2"/>\n'
    # The four segments of column 1, as [ls.to_array() for ls in pd.line_segments if ls.x_left == 1] prints them,
    # in a box under the diagram, one segment a row from the top strand down.
    lines = [str(ls.to_array()) for ls in col1]
    cx1, _ = f.p((1.5, 0))
    top = oy + sy * 3.4 + 32
    bw = 4 * 150
    bx = cx1 - 60
    body += (f'<line x1="{cx1:.1f}" y1="{top - 10:.1f}" x2="{cx1:.1f}" y2="{top:.1f}" stroke="{hl}" '
             f'stroke-width="1.4"/>\n')
    body += box(bx + bw / 2, top + 28, bw, 56, fill='white', stroke=hl, rx=8, width=1.4)
    body += text(bx + bw / 2, top + 15, 'column 1, ls.to_array() for each segment, from top to bottom:', size=12,
                 weight='bold', fill=hl)
    for i, s in enumerate(lines):
        body += text(bx + 75 + 150 * i, top + 38, s, size=13)
    write('trefoil_columns.svg', svg_document(ox + sx * pd.max_x_right + 30, oy + sy * 3.4 + 100, body))
