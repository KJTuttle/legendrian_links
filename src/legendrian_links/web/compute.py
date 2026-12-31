"""Computing a page of the web app: build_plat makes the PlatDiagram of a checked request, the get_*_context functions
collect what the templates show, and compute_results renders the results part of the page and a JSON summary of
the invariants (Outcome.data) for saved results, search, compare and export. compute_results never raises, so it
can run in a child process (see jobs.run_with_timeout)."""
from __future__ import annotations

import json
import os
import re
import time
import traceback
from dataclasses import dataclass, field
from typing import Any, NamedTuple

import numpy as np
import sympy
from jinja2 import Environment, FileSystemLoader, select_autoescape
from markupsafe import Markup, escape

import legendrian_links as ll
from legendrian_links import utils
from legendrian_links.algebra import homotopy
from legendrian_links.knot_diagrams import alexander_polynomial, planar_diagram_code
from legendrian_links.surgery import compute_surgery_ch, compute_symplectic_homology
from legendrian_links.transverse import transverse_pushoff
from legendrian_links.web.arguments import (
    MAX_GRID_SIZE,
    SH_WINDOW,
    SURGERY_WINDOW,
    BadRequest,
    LinkRequest,
    counted,
    diagram_name,
    request_label,
    reversed_note,
)
from legendrian_links.web.export import differentials_tex

LOG = utils.get_logger(__name__)

# Templates. Autoescaping is on, so text from the URL, and error messages that quote it, show as text.
STATIC_PATH = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'static')
JINJA_ENV = Environment(loader=FileSystemLoader(STATIC_PATH), autoescape=select_autoescape(['html', 'svg']))


def show_formula(text: Any) -> Markup:
    """A formula as the page writes it: z^2 and q**-1 as z<sup>2</sup> and q<sup>-1</sup>, t_0 as t<sub>0</sub>, as in
    the drawing, and products without *, as in 2q and {1}{2}. The factors keep their order, since the algebra is not
    commutative. The text is escaped first."""
    raised = re.sub(r'(?:\*\*|\^)\(?(-?\d+)\)?', r'<sup>\1</sup>', str(escape(text)))
    lowered = re.sub(r'\b([tT])_(\d+)', r'\1<sub>\2</sub>', raised)
    # A thin space ends the name of a 1-handle generator, and a number keeps the * before it: 2*3 is not 23
    spaced = re.sub(r'\b(C\d+_\d+_\d+_\d+)\*', '\\1\N{THIN SPACE}', lowered)
    return Markup(re.sub(r'\*(?!\d)', '', spaced))


def show_subscripts(text: str) -> Markup:
    """Text with the degree of CH_k, h_k, c_k and CH_0 as a subscript, and that of SH^2 raised, for the page. The text
    is escaped first."""
    lowered = re.sub(r'\b(CH|h|c)_(k|\d+)\b', r'\1<sub>\2</sub>', str(escape(text)))
    return Markup(re.sub(r'\bSH\^(-?\d+)', r'SH<sup>\1</sup>', lowered))


def show_links(text: str) -> Markup:
    """Text with its web addresses as links, an arXiv one shown as arXiv:1012.5038. The text is escaped first."""
    def link(match: re.Match[str]) -> str:
        address = match[0]
        paper = re.fullmatch(r'https://arxiv\.org/(?:abs|pdf)/(.+?)(?:\.pdf)?', address)
        return f'<a href="{address}">{f"arXiv:{paper[1]}" if paper else address}</a>'
    return Markup(re.sub(r'https?://\S*[^\s.,]', link, str(escape(text))))


def show_time(seconds: float) -> str:
    """A time (seconds since 1970) as local date and time, such as 2026-12-18 17:34."""
    return time.strftime('%Y-%m-%d %H:%M', time.localtime(seconds))


JINJA_ENV.filters['formula'] = show_formula
JINJA_ENV.filters['subscripts'] = show_subscripts
JINJA_ENV.filters['links'] = show_links
JINJA_ENV.filters['datetime'] = show_time
JINJA_ENV.filters['counted'] = counted
RESULTS_TEMPLATE = JINJA_ENV.get_template('results.html')
# Where the page puts its tools (export, compare, ...) in the results: after the summary, before the drawing
TOOLS_MARK = Markup('<!-- tools -->')

# Where the page puts the links to /rulings, /linearized and /stabilization (plat_pages.py), with rho, p or the
# orientation. The results are saved without their address, and two addresses can share them, so the links are made when
# they are shown. A mark is an HTML comment. Text from the URL is escaped, so it has no < and cannot look like one
PAGE_MARK = re.compile(r'<!-- page (rulings \d+|linearized \d+|stabilization [01]) -->')


def page_mark(kind: str, number: int) -> Markup:
    """The place of the links to a page about the plat: kind is 'rulings', with number = rho, 'linearized', with number
    = p, or 'stabilization', with number = 1 for the orientation of orientation_flips=true and 0 for the other one."""
    mark = f'<!-- page {kind} {number} -->'
    if not PAGE_MARK.fullmatch(mark):
        raise ValueError(f"There is no page {kind!r} with the number {number!r}")
    return Markup(mark)


JINJA_ENV.globals['page_mark'] = page_mark

# The colors of the components, in the drawings and the editor. Each has a contrast of at least 3 to 1 with white, which
# a test checks
KNOT_COLORS = [
    (255, 0, 0),
    (128, 0, 128),
    (0, 0, 255),
    (0, 128, 128),
    (0, 160, 0),
    (128, 128, 0)
]

# The page draws the disks of the LCH differential (tap a term to shade its disk) up to this many disks; past it the
# page would get too large, so it only lists them.
MAX_DRAWN_DISKS = 2000

# Half-length and half-width, in pixels, of the arrowhead drawn on each base point's segment to show the orientation
ARROW_LENGTH = 9
ARROW_WIDTH = 7


def orientation_arrow(start: list[int], end: list[int], orientation: str) -> str:
    """SVG polygon points of an arrowhead at the midpoint of the segment from start to end, pointing towards end
    when orientation is 'r' (the component runs to the right there) and towards start when it is 'l'. It is drawn in
    the strand's color, in place of a text arrow, whose characters (such as U+23E9) many renderers draw as emoji."""
    (x1, y1), (x2, y2) = (start, end) if orientation == 'r' else (end, start)
    length = ((x2 - x1) ** 2 + (y2 - y1) ** 2) ** 0.5 or 1.0
    ux, uy = (x2 - x1) / length, (y2 - y1) / length
    mx, my = (x1 + x2) / 2, (y1 + y2) / 2
    tip = (mx + ARROW_LENGTH * ux, my + ARROW_LENGTH * uy)
    back = (mx - ARROW_LENGTH * ux, my - ARROW_LENGTH * uy)
    corners = [tip, (back[0] - ARROW_WIDTH * uy, back[1] + ARROW_WIDTH * ux),
               (back[0] + ARROW_WIDTH * uy, back[1] - ARROW_WIDTH * ux)]
    return ' '.join(f'{x:.1f},{y:.1f}' for x, y in corners)


def line_context(ls: dict[str, Any], increment: int, pad: int) -> dict[str, Any]:
    """Pixel coordinates and color of one line segment of pd.get_line_segment_array(), with an arrowhead showing the
    orientation on the segment that carries its component's base point."""
    start = [increment + pad + int(increment * ls['array'][0][0]), pad + int(increment * ls['array'][0][1])]
    end = [increment + pad + int(increment * ls['array'][1][0]), pad + int(increment * ls['array'][1][1])]
    return {
        'start_xy': start,
        'end_xy': end,
        'rgb': KNOT_COLORS[ls['knot_label'] % len(KNOT_COLORS)],
        'arrow': orientation_arrow(start, end, ls['orientation']) if ls['t_label'] else '',
    }


def get_template_context(pd: ll.PlatDiagram, skip_augs: bool = False) -> dict[str, Any]:
    """Everything the page template needs for a plat diagram: its crossings, the SVG drawing, its chords, its Alexander
    polynomial, its grid and planar diagram code, its transverse pushoff, and the context of each DGA it has (LCH,
    RSFT)."""
    chords = [
        {
            "string": str(chord),
            "from_knot": chord.bottom_line_segment.knot_label,
            "to_knot": chord.top_line_segment.knot_label
        }
        for chord in pd.chords]
    dgas = []
    in_r3_knot = len(pd.knots) == 1 and not pd.num_strands_per_handle
    if pd.lch_dga is not None:
        dgas.append(get_dga_context(pd.lch_dga, name="LCH", skip_augs=skip_augs, in_r3_knot=in_r3_knot))
    if pd.rsft_dga is not None:
        dgas.append(get_dga_context(pd.rsft_dga, name="RSFT", skip_augs=skip_augs))
    return {
        'disks': get_disks_context(pd) if not pd.lazy_disks else None,
        'chord_marks': get_chord_marks(pd),
        'front_crossings': ','.join([str(c) for c in pd.front_crossings]),
        'front_crossings_list': list(pd.front_crossings),
        'n_strands': pd.n_strands,
        'svg_context': get_diagram_context(pd),
        'chords': chords,
        'alexander_polynomial': get_alexander_context(pd),
        **get_grid_context(pd),
        'transverse_pushoff': get_pushoff_context(pd),
        'pushoff_orientations': pushoff_orientations(pd),
        'dgas': dgas
    }


# 1-handle boxes in the drawing: their width, how far they reach past the top and bottom strands, and their fills
HANDLE_BOX_WIDTH = 20
HANDLE_BOX_MARGIN = 14
HANDLE_TINTS = ('#dbe7fb', '#fde2c8', '#d9f2e3', '#f3dcf5', '#fbf3c4', '#e3e3e3')


def get_diagram_context(pd: ll.PlatDiagram, increment: int = 50, pad: int = 10) -> dict[str, Any]:
    """Coordinates for drawing the diagram as SVG, increment pixels per unit with pad pixels of margin. It also
    gives each of pd.knots a label and a color, in place."""
    knots = pd.knots
    for k in range(len(knots)):
        knots[k]["label"] = k
        knots[k]["rgb"] = KNOT_COLORS[k % len(KNOT_COLORS)]
    n_strands = pd.n_strands
    n_segments = pd.max_x_right
    height = increment * n_strands + pad
    width = (increment * n_segments) + pad + increment + HANDLE_BOX_WIDTH + 6  # room for the right handle boxes
    line_segments = pd.get_line_segment_array()

    # --- 1-handles: a box at each end of the diagram around the strands of each handle, with its number ---
    handle_boxes = []
    left_x = increment + pad
    right_x = increment + pad + int(increment * n_segments)
    y_cursor = 0
    for i, n in enumerate(pd.num_strands_per_handle):
        if n:
            top = pad + increment * y_cursor - HANDLE_BOX_MARGIN
            box_height = increment * (n - 1) + 2 * HANDLE_BOX_MARGIN
            for side, x in (('left', left_x - HANDLE_BOX_WIDTH), ('right', right_x)):
                handle_boxes.append({
                    "x": x, "y": top, "width": HANDLE_BOX_WIDTH, "height": box_height,
                    "label_x": x + HANDLE_BOX_WIDTH / 2, "label_y": top + box_height / 2 + 5,
                    "handle_index": i,  # as in the generators C0_i_j_<handle_index>
                    "side": side,
                    "tint": HANDLE_TINTS[i % len(HANDLE_TINTS)],
                })
        y_cursor += n

    return {
        "knots": knots,
        "knot_labels": list(range(len(knots))),
        "link_is_connected": pd.link_is_connected,
        "linking_matrix": pd.linking_matrix,
        "pad": pad,
        "increment": increment,
        "height": height,
        "width": width,
        "lines": [line_context(ls, increment, pad) for ls in line_segments],
        # Column x lies between the lines x and x + 1; its number is centred under it (text-anchor="middle")
        'x_labels': [{"label": x, "x": int(left_x + increment * x + increment / 2)} for x in range(n_segments)],
        'y_labels': [{"label": y, "y": int(pad + increment * y + increment / 2)} for y in range(n_strands - 1)],
        # Where the columns of the drawing start, and how many there are, for wrapping a wide drawing into rows
        'left_x': left_x,
        'columns': n_segments,
        'handle_boxes': handle_boxes,
        # The handle boxes reach past the top strand, so the drawing starts this far above y = 0
        'view_top': max(0, HANDLE_BOX_MARGIN - pad + 2) if handle_boxes else 0,
        # Base point of component k, labeled t_k, at the right end (x = 1) of its t-labeled segment
        'base_points': [
            {
                'x': increment + pad + int(increment * ls['array'][1][0]),
                'y': pad + int(increment * ls['array'][1][1]),
                'knot_label': ls['knot_label'],
            }
            for ls in line_segments if ls['t_label']
        ],
    }


def generator_order(name: str) -> tuple[int, list[int], str]:
    """Where a generator goes in the page's tables and the exports, comparing numbers as numbers: the chords and words
    of chords such as {2,4} first, by their entries, then the 1-handle generators Cp_i_j_l by handle l, level p and
    strands i, j."""
    if match := re.fullmatch(r'C(\d+)_(\d+)_(\d+)_(\d+)', name):
        p, i, j, handle = map(int, match.groups())
        return 1, [handle, p, i, j], name
    return 0, [int(digits) for digits in re.findall(r'\d+', name)], name


def class_count_rows(dga: ll.algebra.DGA) -> list[dict[str, Any]] | None:
    """The numbers of augmentations and of their homotopy classes for each linearized polynomial, in the order of
    lin_poly_list, for the LCH DGA of a knot in R^3 with its polynomials computed. None when aug_fill_na leaves
    augmentations out, and an empty list for a knot without augmentations. Raises ArithmeticError if a number of
    augmentations does not fit the size of its classes (homotopy.homotopy_class_counts)."""
    if not dga.has_all_augmentations():
        return None
    n_augs, n_classes = homotopy.linearized_counts(dga), homotopy.homotopy_class_counts(dga)
    return [{'polynomial': p, 'n_augs': n_augs[p], 'n_classes': n_classes[p]} for p in dga.lin_poly_list or []]


def get_dga_context(dga: ll.algebra.DGA, name: str, skip_augs: bool = False,
                    in_r3_knot: bool = False) -> dict[str, Any]:
    """Generators, differentials, augmentations and (bi)linearized polynomials of a DGA, for the page template.
    in_r3_knot says that the DGA is of a knot in R^3 without 1-handles. Only then LCH gets the numbers of homotopy
    classes: for a link they are not numbers of isomorphism classes, and its gradings depend on choices."""
    output: dict[str, Any] = {}
    output["name"] = name
    output["grading_mod"] = dga.grading_mod
    output["coeff_mod"] = dga.coeff_mod
    # A commutative DGA (RSFT with rsft_algebra='commutative') only gets linearized polynomials, for i == j
    output["commutative"] = dga.commutative
    # With lin_only only the linearized polynomials are computed, for i == j
    output["lin_only"] = dga.lin_only
    generators = [
        {
            "symbol": g,
            "name": str(g),
            "grading": dga.gradings[g],
            "del": str(dga.differentials[g]),
            "tex": tex_expression(dga.differentials[g].expression),
            "tex_name": tex_symbol_name(str(g)),
        }
        for g in dga.symbols
    ]
    generators.sort(key=lambda g: generator_order(g["name"]))
    output["generators"] = generators
    output["tex"] = differentials_tex(output)
    # This variable tells us if we should include information about augmentations/bilinearization
    output["skip_augs"] = skip_augs
    if not skip_augs:
        output["lin_poly_list"] = dga.lin_poly_list
        output["bilin_poly_list"] = dga.bilin_poly_list
        if dga.augmentations is not None:
            output["n_augs"] = len(dga.augmentations)
            output["has_augs"] = len(dga.augmentations) > 0
            deg_0_gens = [g for g in generators if g["grading"] == 0]
            output["deg_0_gens"] = deg_0_gens
            output["augs"] = [{g["name"]: aug[g["symbol"]] for g in deg_0_gens} for aug in dga.augmentations]
        else:
            output["n_augs"] = 0
            output["has_augs"] = False
            output["deg_0_gens"] = []
            output["augs"] = []
        output["bilin_polys"] = dga.bilin_polys or {}
        output["spec_poly"] = dga.spec_poly
        output["n_pages"] = dga.max_filtration
        # With 1-handles the polynomials leave out the degrees above this (None: no degree is left out)
        output["max_degree"] = dga.homology_max_degree
        # aug_fill_na can keep only some of the augmentations; None when they are all listed
        output["n_augs_in_all"] = (dga._count_augs_from_compressed()
                                   if dga.augmentations is not None and not dga.has_all_augmentations() else None)
        if name == 'LCH':
            output["in_r3_knot"] = in_r3_knot
            output["homotopy_classes"] = class_count_rows(dga) if in_r3_knot else None
        # Pairs whose (bi)linearized differential has d^2 != 0 (set_all_bilin checks; older pickles have no record)
        output["d_squared_failures"] = len(getattr(dga, "bilin_d_squared_failures", None) or [])
        output["n_bilin_pairs"] = len(output["bilin_polys"])
        # The value that the search for augmentations gives each t_j of LCH, or T_j of RSFT with H_1 coefficients: none,
        # -1 or 1. Mod 2 they are the same
        output["unit_values"] = [1 if dga.coeff_mod == 2 else value for value in dga.coefficient_subs.values()]
    return output


def format_z_polynomial(polynomial: dict[int, int]) -> str:
    """A ruling polynomial {exponent of z: coefficient} as text, such as '2 + z^2'; '0' when there are no rulings."""
    terms = []
    for e, c in sorted(polynomial.items()):
        if c == 0:
            continue
        power = '' if e == 0 else 'z' if e == 1 else f'z^{e}'
        terms.append(str(c) if not power else power if c == 1 else f'{c}{power}')
    return ' + '.join(terms) or '0'


def format_t_polynomial(polynomial: dict[int, int]) -> str:
    """A polynomial {exponent of t: coefficient} as text, lowest power first, such as '-1 + 3t - t^2'; '0' without
    terms."""
    text = ''
    for e, c in sorted(polynomial.items()):
        if c == 0:
            continue
        power = '' if e == 0 else 't' if e == 1 else f't^{e}'
        number = '' if power and abs(c) == 1 else str(abs(c))
        sign = (' - ' if c < 0 else ' + ') if text else ('-' if c < 0 else '')
        text += f'{sign}{number}{power}'
    return text or '0'


# The largest grid whose Alexander polynomial the web app computes. The time grows fast with the size of the grid, and
# every page has the polynomial, also one that only draws the link
MAX_ALEXANDER_GRID = 40


def get_alexander_context(pd: ll.PlatDiagram) -> dict[str, str | None]:
    """The Alexander polynomial of a knot as text, in the normal form of knot_diagrams.alexander_polynomial, or the
    reason why it is not computed: 1-handles, several components, or a grid (PlatDiagram.to_grid) of a size above
    MAX_ALEXANDER_GRID. In that form two knots have the same polynomial exactly when the texts are equal."""
    def without(reason: str) -> dict[str, str | None]:
        return {'polynomial': None, 'reason': reason}

    if pd.has_one_handles():
        return without('computed only for knots without 1-handles')
    if len(pd.knots) != 1:
        return without(f'computed only for knots, and this link has {len(pd.knots)} components')
    grid = pd.to_grid()
    size = len(grid.to_xo()[0])
    if size > MAX_ALEXANDER_GRID:
        return without(f'not computed, since the grid of this diagram has size {size} and the limit of the web app is '
                       f'{MAX_ALEXANDER_GRID}. In Python, knot_diagrams.alexander_polynomial has no limit')
    return {'polynomial': format_t_polynomial(alexander_polynomial(grid)), 'reason': None}


def get_grid_context(pd: ll.PlatDiagram) -> dict[str, dict[str, Any]]:
    """The grid of a link and the planar diagram code of a knot, each with the reason why there is none, or None.

    'grid' has the lists x and o of PlatDiagram.to_grid().to_xo(): the rows of the X and the O in each column, numbered
    from 1 and from the bottom. It is the grid of pd as it is, with its copies and orientations, and not
    pd.grid_diagram, the grid that a plat was made from. There is none with 1-handles.

    'planar_diagram_code' has the code of that grid (knot_diagrams.planar_diagram_code), with the arcs numbered from 0
    and one entry for each front crossing. There is none for several components or with 1-handles."""
    if pd.has_one_handles():
        return {'grid': {'x': None, 'o': None, 'reason': 'given only for links without 1-handles'},
                'planar_diagram_code': {'code': None, 'reason': 'given only for knots without 1-handles'}}
    grid = pd.to_grid()
    x, o = grid.to_xo()
    code: dict[str, Any]
    if len(pd.knots) == 1:
        code = {'code': planar_diagram_code(grid), 'reason': None}
    else:
        code = {'code': None, 'reason': f'given only for knots, and this link has {len(pd.knots)} components'}
    return {'grid': {'x': x, 'o': o, 'reason': None}, 'planar_diagram_code': code}


# The largest grid (PlatDiagram.to_grid) whose transverse pushoff the web app gives as a braid, tests (plat_pages.py)
# and compares (pushoff_pairs.py). transverse_pushoff first makes the grid smaller, which takes nearly all of its time,
# and every page has the pushoff for both orientations, also one that only draws the link
MAX_PUSHOFF_GRID = 40


def no_pushoff(pd: ll.PlatDiagram) -> str | None:
    """Why the web app does not give the transverse pushoff of a diagram, or None: it has 1-handles or several
    components. The reason can be read on its own."""
    if pd.has_one_handles():
        return "The web app gives the transverse pushoff only for knots in R³, and this diagram has 1-handles"
    if len(pd.knots) != 1:
        return f"The web app gives the transverse pushoff only for knots, and this link has {len(pd.knots)} components"
    return None


def no_pushoff_braid(pd: ll.PlatDiagram) -> str | None:
    """Why the web app gives no braid of the transverse pushoff of a diagram and does not test or compare it, or None:
    the reason of no_pushoff, or a grid of a size above MAX_PUSHOFF_GRID. Nothing long is computed for it."""
    reason = no_pushoff(pd)
    if reason is not None:
        return reason
    size = len(pd.to_grid().to_xo()[0])
    if size > MAX_PUSHOFF_GRID:
        return (f"The web app gives the braid of a transverse pushoff, and tests it, only for a diagram whose grid has "
                f"size at most {MAX_PUSHOFF_GRID}, and the grid of this diagram has size {size}. In Python, "
                f"transverse.transverse_pushoff, transverse.decide_stabilization and "
                f"transverse.compare_transverse_knots take larger grids")
    return None


def is_reversed(pd: ll.PlatDiagram) -> bool:
    """Whether the diagram of a knot has the orientation that orientation_flips=[True] gives."""
    return bool(pd.orientation_flips and pd.orientation_flips[0])


def reversed_knot(pd: ll.PlatDiagram) -> ll.PlatDiagram:
    """The diagram of a knot in R^3 with the other orientation, without disks. pd.front_crossings already has the order
    that reverse_front gives, so reverse_front is not given again."""
    return ll.PlatDiagram(n_strands=pd.n_strands, front_crossings=list(pd.front_crossings),
                          orientation_flips=[not is_reversed(pd)], lazy_disks=True)


def pushoff_data(pd: ll.PlatDiagram, with_braid: bool) -> dict[str, Any]:
    """The positive transverse pushoff of the oriented knot of a diagram: its self-linking number tb - rot (Etnyre,
    arXiv:math/0306256v2, Lemma 2.22), and the number of strands and the word of a braid whose closure it is
    (transverse_pushoff), shortened (Braid.shortened), or None for both without with_braid."""
    component, = pd.knots
    self_linking = int(component['tb']) - int(component['rot'])
    if not with_braid:
        return {'self_linking': self_linking, 'n_strands': None, 'word': None}
    braid = transverse_pushoff(pd).shortened()
    if braid.self_linking != self_linking:
        raise RuntimeError(f"The braid of the pushoff has sl = {braid.self_linking}, but tb - rot = {self_linking}")
    return {'self_linking': self_linking, 'n_strands': braid.n_strands, 'word': list(braid.word)}


def pushoff_orientations(pd: ll.PlatDiagram) -> dict[str, int]:
    """The orientation of each of the two pushoffs of get_pushoff_context, as page_mark takes it. It is the value that
    orientation_flips has for this orientation, and not whether it is the one of the drawing."""
    return {'as_drawn': int(is_reversed(pd)), 'reversed': int(not is_reversed(pd))}


def get_pushoff_context(pd: ll.PlatDiagram) -> dict[str, Any]:
    """The transverse pushoffs of the knot of a diagram with both orientations: as it is drawn, and reversed. reason
    says why there are none (no_pushoff), or no braids (no_pushoff_braid), and is None if there are braids."""
    if (reason := no_pushoff(pd)) is not None:
        return {'as_drawn': None, 'reversed': None, 'reason': reason}
    reason = no_pushoff_braid(pd)
    return {'as_drawn': pushoff_data(pd, with_braid=reason is None),
            'reversed': pushoff_data(reversed_knot(pd), with_braid=reason is None), 'reason': reason}


def get_rulings_context(pd: ll.PlatDiagram, rhos: list[int]) -> list[dict[str, Any]]:
    """One row for each rho: the rho-graded ruling polynomial and the number of rulings, or why there are none."""
    rows: list[dict[str, Any]] = []
    for rho in rhos:
        try:
            polynomial = pd.ruling_polynomial(rho=rho)
        except ValueError as e:
            rows.append({'rho': rho, 'polynomial': None, 'reason': str(e)})
            continue
        if polynomial is None:
            reason = (f"not defined, since {rho} does not divide 2r(L)" if rho else
                      "not defined, since the rotation number is not 0")
            rows.append({'rho': rho, 'polynomial': None, 'reason': reason})
        else:
            rows.append({'rho': rho, 'polynomial': format_z_polynomial(polynomial), 'reason': None,
                         'count': sum(polynomial.values())})
    return rows


def get_surgery_context(pd: ll.PlatDiagram, max_weight: int, degrees: list[int],
                        simplify: bool = False) -> dict[str, Any]:
    """The surgery_ch block of the page: the table from compute_surgery_ch, or the reason it could not run."""
    output: dict[str, Any] = {"max_weight": max_weight, "window": SURGERY_WINDOW, "simplify": simplify}
    try:
        result = compute_surgery_ch(pd, degrees=degrees, max_weight=max_weight, window=SURGERY_WINDOW,
                                    simplify=simplify)
    except (ValueError, NotImplementedError, ArithmeticError) as e:
        output["error"] = str(e)
        return output
    rows = []
    for k in result.degrees:
        lower, upper = result.ch_bounds[k]
        rows.append({
            "k": k,
            "h": result.h[k],
            "stable": "yes" if result.h_stable[k] else "no",
            "c": result.c[k],
            "ch": str(upper) if lower == upper else f"{lower} to {upper}",
            # Whether every h that the bounds use is stable: h_k, and h_(k - 1) when c_k is not 0
            "ch_stable": "yes" if result.h_stable[k] and (result.c[k] == 0 or result.h_stable[k - 1]) else "no",
        })
    output["rows"] = rows
    output["warnings"] = result.warnings
    return output


def get_sh_context(pd: ll.PlatDiagram, req: LinkRequest) -> dict[str, Any]:
    """The sh block of the page: the table from compute_symplectic_homology, or the reason it could not run."""
    output: dict[str, Any] = {
        "max_weight": req.sh_max_weight, "window": SH_WINDOW, "simplify": req.simplify,
        "handle_model": req.sh_handle_model if pd.has_one_handles() else None,
        "loop_class": req.sh_loop_class, "conjugacy_class": req.sh_conjugacy_class}
    try:
        result = compute_symplectic_homology(
            pd, degrees=req.sh_degrees, max_weight=req.sh_max_weight, window=SH_WINDOW, simplify=req.simplify,
            handle_model=req.sh_handle_model, loop_class=req.sh_loop_class,
            conjugacy_class=req.sh_conjugacy_class)
    except (ValueError, NotImplementedError, ArithmeticError) as e:
        output["error"] = str(e)
        return output
    output["rows"] = [
        {"j": j, "sh_degree": result.sh_degree[j], "rank": result.h[j],
         "stable": "proven" if result.acyclic else "yes" if result.h_stable[j] else "no",
         # From group homology, for a one-relator DGA with handle_model=laurent (surgery/one_relator.py)
         "predicted": result.predicted[j] if result.predicted else None}
        for j in result.degrees]
    output["acyclic"] = bool(result.acyclic)
    output["warnings"] = result.warnings
    return output


def build_plat(req: LinkRequest) -> ll.PlatDiagram:
    """The PlatDiagram of a request, with the DGAs it asks for. ValueError on arguments the library refuses."""
    common: dict[str, Any] = {
        'n_strands': req.n_strands,
        'front_crossings': req.crossings,
        'n_copy': req.n_copy,
        'reverse_front': req.reverse_front,
        'num_one_handle': len(req.strands_per_handle),
        'num_strands_per_handle': req.strands_per_handle,
    }
    if req.orientation_flips is not None:
        # PlatDiagram reads orientation_flips by component, so check its length on a bare drawing first
        n_components = len(ll.PlatDiagram(lazy_disks=True, **common).knots)
        if len(req.orientation_flips) != n_components:
            raise BadRequest(f"orientation_flips gives {counted(len(req.orientation_flips), 'value')}, but the link "
                             f"has {counted(n_components, 'component')}", 'orientation_flips')
    if req.lch_signs:
        LOG.info("Displaying LCH signs only")
        pd = ll.PlatDiagram(orientation_flips=req.orientation_flips, lazy_disks=False, lazy_lch=True,
                            lazy_rsft=True, **common)
        pd.set_lch(lazy_augs=True, lazy_bilin=True, coeff_mod=0)
        return pd
    pd = ll.PlatDiagram(
        orientation_flips=req.orientation_flips,
        lazy_disks=req.lazy_disks,
        lazy_lch=True,
        lazy_rsft=True,
        aug_fill_na=req.aug_fill_na,
        spec_poly=req.spec_poly,
        lin_only=req.lin_only,
        rsft_algebra=req.rsft_algebra,
        rsft_h1_coefficients=req.rsft_h1_coefficients,
        rsft_partition=req.rsft_partition,
        **common,
    )
    if req.lch:
        pd.set_lch(coeff_mod=req.coeff_mod)
    if req.rsft:
        pd.set_rsft()
    return pd


# --- The summary of a computation, for saved results, search, compare and export ---

def jsonable(value: Any) -> Any:
    """value with every part made plain for JSON: sympy and other objects as text, numpy numbers as numbers, tuples
    as lists and dict keys as text (a tuple key (i, j) as 'i,j')."""
    if value is None or isinstance(value, bool | int | float | str):
        return value
    if isinstance(value, np.integer):
        return int(value)
    if isinstance(value, np.floating):
        return float(value)
    if isinstance(value, dict):
        return {(','.join(map(str, k)) if isinstance(k, tuple) else str(k)): jsonable(v) for k, v in value.items()}
    if isinstance(value, list | tuple | set | frozenset):
        items = [jsonable(v) for v in value]
        return sorted(items, key=str) if isinstance(value, set | frozenset) else items
    if isinstance(value, sympy.Basic):
        return str(value)
    return str(value)


def dga_data(ctx: dict[str, Any]) -> dict[str, Any]:
    """The summary of one DGA from its page context."""
    output: dict[str, Any] = {
        'name': ctx['name'],
        'coeff_mod': ctx['coeff_mod'],
        'grading_mod': ctx['grading_mod'],
        'generators': [{'name': g['name'], 'grading': g['grading'], 'differential': g['del'], 'tex_name': g['tex_name'],
                        'tex': g['tex']} for g in ctx['generators']],
    }
    if not ctx['skip_augs']:
        output.update(
            n_augs=ctx['n_augs'],
            lin_polys=[str(p) for p in ctx['lin_poly_list'] or []],
            bilin_polys=(None if ctx['commutative'] or ctx['lin_only']
                         else [str(p) for p in ctx['bilin_poly_list'] or []]),
            max_degree=ctx['max_degree'],
            n_augs_in_all=ctx['n_augs_in_all'],
            d_squared_failures=ctx['d_squared_failures'],
            augmentations=ctx['augs'],
        )
        if 'homotopy_classes' in ctx:
            output['homotopy_classes'] = ctx['homotopy_classes']
        if ctx['spec_poly']:
            # What /compare and /similar compare: the number of pages in the polynomials depends on the diagram
            for key in ('lin_polys', 'bilin_polys'):
                if output[key] is not None:
                    output[f'{key}_trimmed'] = [ll.algebra.pages_key(p, ctx['n_pages'])
                                                for p in ctx[key.replace('polys', 'poly_list')] or []]
    return jsonable(output)  # type: ignore[no-any-return]


def results_data(req: LinkRequest, context: dict[str, Any]) -> dict[str, Any]:
    """The summary of a computation: what was asked, the classical invariants, the Alexander polynomial, the grid,
    the planar diagram code and the transverse pushoff, each with the reason if there is none, the chords, each DGA and
    the other invariants. Everything in it is plain JSON."""
    svg = context['svg_context']
    data = {
        'label': request_label(req, export=True),
        'request': {key: value for key, value in vars(req).items() if key != 'notes'},
        'diagram': {
            'n_strands': context['n_strands'],
            'front_crossings': context['front_crossings_list'],
            'components': [{'tb': knot['tb'], 'rot': knot['rot']} for knot in svg['knots']],
            'linking_matrix': (None if svg['link_is_connected'] or svg['linking_matrix'] is None else
                               [[svg['linking_matrix'][(i, j)] for j in svg['knot_labels']]
                                for i in svg['knot_labels']]),
        },
        'alexander_polynomial': context['alexander_polynomial'],
        'grid': context['grid'],
        'planar_diagram_code': context['planar_diagram_code'],
        'transverse_pushoff': context['transverse_pushoff'],
        'chords': [{'name': c['string'], 'from_knot': c['from_knot'], 'to_knot': c['to_knot']}
                   for c in context['chords']],
        'dgas': [dga_data(ctx) for ctx in context['dgas']],
        'rulings': context.get('rulings'),
        'surgery': context.get('surgery'),
        'sh': context.get('sh'),
    }
    return jsonable(data)  # type: ignore[no-any-return]


def _tb_and_abs_rot(data: dict[str, Any]) -> list[list[int | None]]:
    """[tb, |rot|] of each component, in a standard order (None and None with 1-handles). The code picks the
    orientation of each component from the diagram, and reversing it changes the sign of rot."""
    return sorted([c['tb'], None if c['rot'] is None else abs(c['rot'])] for c in data['diagram']['components'])


def classical_invariants(data: dict[str, Any]) -> str:
    """The number of components and their (tb, |rot|), in a standard order, as text: results with equal text can be
    the same link. Used to find saved results that may have the same invariants."""
    return json.dumps(_tb_and_abs_rot(data))


class InvariantEntry(NamedTuple):
    """One value of a summary, for /compare and /similar."""
    name: str         # says which options the value depends on
    value: Any        # as the pages show it
    invariant: bool   # whether it is an invariant of the unoriented Legendrian link
    key: Any          # what two diagrams of one link agree on: value, but for spec_poly without repeated final pages


# The name of its entry, which the compare page looks for
ALEXANDER = 'Alexander polynomial'


def class_counts_text(rows: list[dict[str, Any]]) -> str:
    """The numbers of homotopy classes in the rows of class_count_rows as text, such as '4 with 2*q + 4 + 1/q, 6 with
    q + 2', sorted by the text of the polynomial. The numbers of augmentations are left out: they depend on the
    diagram."""
    ordered = sorted(rows, key=lambda row: str(row['polynomial']))
    return ', '.join(f"{row['n_classes']} with {row['polynomial']}" for row in ordered) or 'none'


def _invariant_entries(data: dict[str, Any]) -> list[InvariantEntry]:
    """The components, the Alexander polynomial of a knot, whether each DGA has augmentations, its (bi)linearized
    polynomials, the numbers of homotopy classes of augmentations of the LCH DGA of a knot, and the ruling polynomials
    of a summary.

    The Alexander polynomial has no entry when it was not computed. The reason is not a value: two diagrams of one knot
    can lie on both sides of MAX_ALEXANDER_GRID. The polynomial depends only on the smooth knot without its orientation.
    It is det(V - t V^T) up to a sign and a power of t, for a Seifert matrix V, and it is symmetric. Reversing the knot
    turns V into V^T, and the mirror image has the matrix -V, so both have the same polynomial (Ozsvath, Stipsicz and
    Szabo, Grid Homology for Knots and Links, Theorem 2.4.1, Lemma 2.4.3 and Exercise 2.4.4(b)).

    An entry is not an invariant of the unoriented Legendrian link when it depends on

    - the relative Maslov potentials of the components of a link, which the code reads off the diagram: the LCH
      augmentations and their polynomials, the RSFT ones for a given partition, and the rho-graded rulings for rho
      other than 1;
    - which augmentations are listed (aug_fill_na);
    - the RSFT tensor algebra (rsft_algebra=tensor), where d^2 = 0 can fail, so that it need not be a DGA."""
    request, pairs = data['request'], _tb_and_abs_rot(data)
    is_link = len(pairs) > 1
    entries: list[InvariantEntry] = []

    def add(name: str, value: Any, invariant: bool, key: Any = None) -> None:
        entries.append(InvariantEntry(name, value, invariant, value if key is None else key))

    add('components', len(pairs), True)
    if all(tb is not None for tb, _ in pairs):
        add('tb, |rot|', '; '.join(f"tb {tb}, |rot| {rot}" for tb, rot in pairs), True)
    if data['alexander_polynomial']['polynomial'] is not None:
        add(ALEXANDER, data['alexander_polynomial']['polynomial'], True)
    for dga in data['dgas']:
        if dga.get('lin_polys') is None:
            continue
        rsft = dga['name'] == 'RSFT'
        partition = request.get('rsft_partition') if rsft else None
        algebra = request['rsft_algebra'] if rsft else 'commutative'
        options = [f"rsft_algebra={algebra}"] if algebra != 'commutative' else []
        options += ['rsft_h1_coefficients'] if rsft and request.get('rsft_h1_coefficients') else []
        options += [f"rsft_partition={'|'.join(','.join(map(str, block)) for block in partition)}"] if partition else []
        ring = f"{dga['name']} over Z/{dga['coeff_mod']}" if dga['coeff_mod'] else f"{dga['name']} over Z"
        invariant = not (partition or algebra == 'tensor' or (is_link and not rsft))
        # Both answers are listed, or a link with augmentations and one without would have nothing to compare. The
        # options below only change the polynomials, or how many augmentations are listed, so they are not in the name
        where = f"{ring} ({', '.join(options)})" if options else ring
        add(f"{where}: has augmentations", 'yes' if dga['n_augs'] else 'no', invariant)
        partial = dga['n_augs_in_all'] is not None
        options += ['spec_poly'] if request.get('spec_poly') else []
        options += [f"degrees at most {dga['max_degree']}"] if dga['max_degree'] is not None else []
        options += [f"aug_fill_na={request.get('aug_fill_na')}"] if partial else []
        where = f"{ring} ({', '.join(options)})" if options else ring
        invariant = invariant and not (partial or dga['d_squared_failures'])
        for key, kind in (('lin_polys', 'linearized'), ('bilin_polys', 'bilinearized')):
            if dga[key] or (dga[key] is not None and not dga['n_augs']):
                add(f"{where}: {kind} polynomials", ', '.join(sorted(dga[key])) or 'none', invariant,
                    ', '.join(sorted(dga.get(f'{key}_trimmed') or dga[key])) or 'none')
        # Only LCH of a knot in R^3 with every augmentation listed has these numbers, and no option changes them
        if dga.get('homotopy_classes') is not None:
            add(f"{ring}: homotopy classes by linearized polynomial", class_counts_text(dga['homotopy_classes']),
                invariant)
    for row in data.get('rulings') or []:
        add(f"ruling polynomial, rho = {row['rho']}", row['polynomial'] or row['reason'],
            not is_link or row['rho'] == 1)
    return entries


def n_one_handles(data: dict[str, Any]) -> int:
    """How many 1-handles the diagram of a summary has. Links with different numbers are in different 3-manifolds."""
    return len(data['request']['strands_per_handle'] or [])


def is_knot(data: dict[str, Any]) -> bool:
    """Whether a summary is of a knot in R^3: one component and no 1-handles."""
    return len(data['diagram']['components']) == 1 and not n_one_handles(data)


def comparable_invariants(data: dict[str, Any]) -> dict[str, Any]:
    """The invariants of the unoriented Legendrian link in a summary, by name: two diagrams of the same link agree on
    every one they both have, up to the number of pages of spec_poly polynomials (see comparison_keys). Augmentation
    counts depend on the diagram, and _invariant_entries says what else does."""
    return {entry.name: entry.value for entry in _invariant_entries(data) if entry.invariant}


def comparison_keys(data: dict[str, Any]) -> dict[str, Any]:
    """What /compare and /similar compare for each of comparable_invariants. Two diagrams of one link agree on it."""
    return {entry.name: entry.key for entry in _invariant_entries(data) if entry.invariant}


def diagram_dependent_values(data: dict[str, Any]) -> dict[str, Any]:
    """The entries of _invariant_entries that depend on choices the code reads off the diagram, by name. They are
    shown side by side but never taken as proof that two links differ."""
    return {entry.name: entry.value for entry in _invariant_entries(data) if not entry.invariant}


# What /compare calls the stable column of the surgery and symplectic homology tables
STABILITY = {'yes': 'stable', 'no': 'not stable', 'proven': 'proven'}


def truncated_invariants(data: dict[str, Any]) -> dict[str, Any]:
    """The surgery and symplectic homology tables by degree. They come from words of bounded action weight, and the
    bound cuts different diagrams of the same link differently, so they are shown side by side but never taken as
    proof that two links differ. A table that could not be computed gives the reason."""
    output: dict[str, Any] = {}
    surgery = data.get('surgery') or {}
    if surgery.get('error'):
        output['contact homology after surgery'] = f"not computed: {surgery['error']}"
    for row in surgery.get('rows', []):
        output[f"dim CH_{row['k']} after surgery (weight at most {surgery['max_weight']})"] = (
            f"{row['ch']} ({STABILITY[row['ch_stable']]})")
    sh = data.get('sh') or {}
    if sh.get('error'):
        output['symplectic homology after surgery'] = f"not computed: {sh['error']}"
    where = ', '.join(f"{key} {sh[key]}" for key in ('handle_model', 'loop_class', 'conjugacy_class') if sh.get(key))
    for row in sh.get('rows', []):
        output[f"rank SH^{row['sh_degree']} (weight at most {sh['max_weight']}{', ' + where if where else ''})"] = (
            f"{row['rank']} ({STABILITY[row['stable']]})")
    return output


def looks_like_polynomial(text: str) -> bool:
    """Whether a search is a polynomial, such as q + 2 or z^2 + 1: only numbers, one-letter variables and the signs
    of a polynomial, with at least one +, - or power between them. Words such as tb -1 are not polynomials."""
    text = text.strip().lower()
    return (bool(re.fullmatch(r'[0-9a-z^*+\-/() ]+', text)) and bool(re.search(r'[0-9a-z]', text))
            and not re.search(r'[a-z]{2}', text)
            and bool(re.search(r'[0-9a-z)]\s*[+\-]|\^|\*\*', text)))


def polynomial_key(text: str) -> str:
    """A polynomial written the same way whatever the order of its terms, spaces and multiplication signs, so
    q + 2, 2 + q and 2+q all give [poly 2+q]. Powers are written ^, and a minus sign of an exponent stays with it."""
    text = re.sub(r'\s+', '', str(text).lower()).replace('**', '^')
    text = re.sub(r'\^\((-?\d+)\)', r'^\1', text).replace('*', '')
    # Split before each + or - that starts a term, not one that follows ^ (a negative exponent)
    terms = [term for term in re.split(r'(?<!\^)(?=[+-])', text) if term not in ('', '+')]
    terms = sorted(term.removeprefix('+') for term in terms)
    return '[poly ' + '+'.join(terms) + ']'


def search_text(req: LinkRequest, data: dict[str, Any]) -> str:
    """Words a search can match for a saved result: its label, the link's note, tb and rot, and the polynomials, each
    also written as its polynomial_key so a search for a whole polynomial matches only that polynomial. The Alexander
    polynomial is there only in this form, since its plain text would match many searches for numbers."""
    words = [request_label(req), req.link_note or '', req.grid_note or '']
    words += [f"tb {c['tb']} rot {c['rot']}" for c in data['diagram']['components']]
    polynomials = []
    for dga in data['dgas']:
        words += [dga['name'], f"{dga.get('n_augs', '')} augmentations", *dga.get('lin_polys', [])]
        polynomials += [*dga.get('lin_polys', []), *(dga.get('bilin_polys') or [])]
    rulings = [row['polynomial'] for row in data.get('rulings') or [] if row['polynomial']]
    words += rulings
    alexander = data['alexander_polynomial']['polynomial']
    words += sorted({polynomial_key(p) for p in [*polynomials, *rulings, *([alexander] if alexander else [])]})
    return ' '.join(str(word) for word in words)


@dataclass
class Outcome:
    """What compute_results returns: status 'ok' with the page's html and its summary data, 'bad' with a message for
    arguments the library refuses and the fields at fault, if it knows them, or 'error' with a message for anything
    else that went wrong."""
    status: str
    html: str = ''
    message: str = ''
    fields: tuple[str, ...] = ()
    data: dict[str, Any] = field(default_factory=dict)


def compute_results(req: LinkRequest) -> Outcome:
    """Build the plat and render the results part of the page, with its summary. Never raises, except MemoryError and
    SystemError (see below), so it can run in a child process."""
    try:
        try:
            pd = build_plat(req)
        except ValueError as e:
            if isinstance(e, BadRequest):
                return Outcome('bad', message=str(e), fields=e.fields)
            return Outcome('bad', message=f"Bad link arguments: {e}")
        context = get_template_context(pd=pd, skip_augs=req.lch_signs)
        context.update(
            title=diagram_name(req),
            # Without the name, which the title gives
            link_note=(req.link_note or '').removeprefix(req.link_name or '').removeprefix(': '),
            n_copy=req.n_copy,
            reverse_front=req.reverse_front,
            reversed_note=reversed_note(req),
            tools_mark=TOOLS_MARK,
            grid_note=req.grid_note,
            lazy_disks=req.lazy_disks,
            lch_signs=req.lch_signs,
            max_drawn_disks=MAX_DRAWN_DISKS,
            max_grid_size=MAX_GRID_SIZE,
            rulings=get_rulings_context(pd, req.ruling_rhos) if req.ruling_rhos else None,
            surgery=(get_surgery_context(pd, req.surgery_max_weight, req.surgery_degrees, req.simplify)
                     if req.surgery else None),
            sh=get_sh_context(pd, req) if req.sh else None,
        )
        return Outcome('ok', html=RESULTS_TEMPLATE.render(**context), data=results_data(req, context))
    except (MemoryError, SystemError):
        # Past a memory limit, an allocation that fails inside C code (compile, for instance) can show up as a
        # SystemError rather than a MemoryError; run_with_timeout counts both as running out of memory
        raise
    except Exception as e:
        LOG.error(f"Computation failed for {req}:\n{traceback.format_exc()}")
        return Outcome('error', message=f"{type(e).__name__}: {e}")


# --- Drawing disks and chords ---

Point = tuple[float, float]


def line_intersection(a: Any, b: Any) -> Point:
    """Where two line segments of one column cross (LineSegment, from (x_left, y_left) to (x_right, y_right))."""
    slope_a = a.y_right - a.y_left
    slope_b = b.y_right - b.y_left
    if slope_a == slope_b:
        # Parallel segments only meet at an end; use the midpoint of the column between them
        return a.x_left + 0.5, (a.y_left + a.y_right + b.y_left + b.y_right) / 4
    t = (b.y_left - a.y_left) / (slope_a - slope_b)
    return a.x_left + t, a.y_left + t * slope_a


def boundary_path(left: Any, right: Any, other_left: Any, other_right: Any) -> list[Point]:
    """One side (top or bottom) of a disk in one column, from left to right. left and right are the line segments of
    that side at the left and right of the column; one is None where the disk has a left or right corner in the
    column, and the side then starts or ends where the two sides cross. Where left and right differ, the side turns
    at the crossing of the two segments (an up or down corner)."""
    if left is not None and right is not None:
        if left is right:
            return [(left.x_left, left.y_left), (left.x_right, left.y_right)]
        corner = line_intersection(left, right)
        return [(left.x_left, left.y_left), corner, (right.x_right, right.y_right)]
    if right is not None:
        return [line_intersection(right, other_right), (right.x_right, right.y_right)]
    if left is not None:
        return [(left.x_left, left.y_left), line_intersection(left, other_left)]
    return []


def disk_outline(disk: Any) -> list[list[Point]]:
    """The disk as polygons in plat coordinates, one for each column it covers: its top side left to right, then its
    bottom side right to left."""
    polygons = []
    for ds in disk.disk_segments:
        top = boundary_path(ds.top_left_ls, ds.top_right_ls, ds.bottom_left_ls, ds.bottom_right_ls)
        bottom = boundary_path(ds.bottom_left_ls, ds.bottom_right_ls, ds.top_left_ls, ds.top_right_ls)
        if top and bottom:
            polygons.append(top + bottom[::-1])
    return polygons


def svg_path(polygons: list[list[Point]], increment: int, pad: int) -> str:
    """Polygons in plat coordinates as the d attribute of an SVG path, in the coordinates of get_diagram_context."""
    parts = []
    for polygon in polygons:
        points = [(increment + pad + increment * x, pad + increment * y) for x, y in polygon]
        parts.append('M' + ' L'.join(f"{x:.1f},{y:.1f}" for x, y in points) + ' Z')
    return ' '.join(parts)


def get_disks_context(pd: ll.PlatDiagram, increment: int = 50, pad: int = 10) -> dict[str, Any]:
    """The LCH disks for the page: for each disk its outline as an SVG path, and for each LCH generator the disks of
    its differential, each with its term over Z (sign, t monomial and word of negative chords). Empty when the LCH
    DGA was not computed; only counts past MAX_DRAWN_DISKS."""
    if pd.lch_dga is None:
        return {'drawn': False, 'n_disks': 0, 'paths': [], 'by_generator': {}}
    lch_disks = [d for d in pd.disks if d.is_lch()]
    if len(lch_disks) > MAX_DRAWN_DISKS:
        return {'drawn': False, 'n_disks': len(lch_disks), 'paths': [], 'by_generator': {}}
    paths = []
    by_generator: dict[str, list[dict[str, Any]]] = {}
    for n, disk in enumerate(lch_disks):
        pos_chord, neg_symbols = pd.get_lch_word(disk)
        term = pd.get_lch_disk_orientation(disk) * pd.get_lch_disk_t_monomial(disk) * sympy.Mul(*neg_symbols)
        paths.append(svg_path(disk_outline(disk), increment, pad))
        name = str(pd.get_lch_generator_from_chord(pos_chord).symbol)
        by_generator.setdefault(name, []).append({'id': n, 'term': str(term)})
    return {'drawn': True, 'n_disks': len(lch_disks), 'paths': paths, 'by_generator': by_generator}


def get_chord_marks(pd: ll.PlatDiagram, increment: int = 50, pad: int = 10) -> list[dict[str, Any]]:
    """Where each chord is in the drawing (the crossing of its two segments), for highlighting it."""
    marks = []
    for chord in pd.chords:
        x, y = line_intersection(chord.top_line_segment, chord.bottom_line_segment)
        marks.append({'name': str(chord), 'x': increment + pad + increment * x, 'y': pad + increment * y})
    return marks


# --- Generator names in TeX ---

def tex_symbol_name(name: str) -> str:
    """A generator's name in TeX: chord {5} as a_{5}, RSFT word {2,4} as a_{2,4}, 1-handle generator C1_3_2_1 as
    c^{1}_{3,2;1} and t_0 as t_{0}."""
    if match := re.fullmatch(r'\{([\d,]+)\}', name):
        return f"a_{{{match.group(1)}}}"
    if match := re.fullmatch(r'C(\d+)_(\d+)_(\d+)_(\d+)', name):
        k, i, j, handle = match.groups()
        return f"c^{{{k}}}_{{{i},{j};{handle}}}"
    if match := re.fullmatch(r'([tT])_(\d+)', name):
        return f"{match.group(1)}_{{{match.group(2)}}}"
    return name


def tex_expression(expression: Any) -> str:
    """A differential as TeX, with the generator names of tex_symbol_name."""
    if not isinstance(expression, sympy.Basic):
        return str(expression)
    names = {symbol: tex_symbol_name(str(symbol)) for symbol in expression.free_symbols}
    return sympy.latex(expression, symbol_names=names)


# --- The diagram alone ---

SVG_TEMPLATE = JINJA_ENV.get_template('diagram.svg')


def draw_svg(req: LinkRequest) -> str:
    """The Lagrangian resolution of the plat of a request as a standalone SVG document, without disks or DGAs, with the
    orientations that the request gives."""
    pd = ll.PlatDiagram(n_strands=req.n_strands, front_crossings=req.crossings, n_copy=req.n_copy,
                        reverse_front=req.reverse_front, orientation_flips=req.orientation_flips,
                        num_one_handle=len(req.strands_per_handle), num_strands_per_handle=req.strands_per_handle,
                        lazy_disks=True, lazy_lch=True, lazy_rsft=True)
    return SVG_TEMPLATE.render(ctx=get_diagram_context(pd))
