"""The Flask web app: draws a plat diagram from URL arguments and shows its LCH and RSFT invariants, and optionally
contact homology after surgery."""
from __future__ import annotations

import json
import os
from typing import Any

from flask import Flask, make_response, request
from jinja2 import Environment, FileSystemLoader

import legendrian_links as ll
from legendrian_links import utils
from legendrian_links.data import LINKS
from legendrian_links.grid_diagrams import GridDiagram
from legendrian_links.surgery import compute_surgery_ch, parse_degrees

LOG = utils.get_logger(__name__)

# Link resources
DEFAULT_LINK_KEY = 'm10_132_nv'

# Static resources
STATIC_PATH = os.path.join(
    os.path.dirname(os.path.abspath(__file__)), 'static')
JINJA_ENV = Environment(loader=FileSystemLoader(STATIC_PATH))
INDEX_TEMPLATE = JINJA_ENV.get_template('index.html')

# App resources
APP = Flask(__name__)

KNOT_COLORS = [
    (255, 0, 0),
    (128, 0, 128),
    (0, 0, 255),
    (0, 128, 128),
    (0, 255, 0),
    (128, 128, 0)
]
# Values of the rsft_algebra argument, as PlatDiagram takes them
RSFT_ALGEBRAS = ('commutative', 'cyclic', 'tensor')

# Contact homology after Legendrian surgery (surgery_ch=True)
SURGERY_DEFAULT_MAX_WEIGHT = 8
SURGERY_LARGEST_MAX_WEIGHT = 10
SURGERY_DEFAULT_DEGREES = '0-4'
SURGERY_WINDOW = 2

KNOT_ORIENTATIONS_TO_ARROW = {
    'l': '⏪',
    'r': '⏩'
}


def flag(name: str, default: bool = False) -> bool:
    """Read a true/false URL argument: 'true' (any case) is True, anything else False, and a missing one default."""
    value = request.args.get(name)
    return default if value is None else value.lower() == 'true'


def parse_grid_vertices(text: str) -> list[list[list[int]]]:
    """Components of a grid diagram from a URL argument: components separated by '|', vertices 'column,row'
    separated by ';', e.g. '0,0;2,0;2,2;0,2|1,1;3,1;3,3;1,3' (or the same list as JSON)."""
    text = text.strip()
    if text.startswith('['):
        return json.loads(text)
    return [[[int(x) for x in v.split(',')] for v in comp.split(';') if v.strip()]
            for comp in text.split('|') if comp.strip()]


def grid_from_args() -> tuple[GridDiagram, str] | None:
    """(GridDiagram, description) from the URL arguments grid, or grid_x and grid_o; None if none is given.
    Raises ValueError on a bad grid."""
    grid_text = request.args.get('grid')
    grid_x, grid_o = request.args.get('grid_x'), request.args.get('grid_o')
    if grid_text is None and grid_x is None and grid_o is None:
        return None
    if grid_text is not None:
        if grid_x is not None or grid_o is not None:
            raise ValueError("give grid or grid_x and grid_o, not both")
        g = GridDiagram(parse_grid_vertices(grid_text))
        return g, f"the grid diagram with vertices {g.components}"
    if grid_x is None or grid_o is None:
        raise ValueError("give both grid_x and grid_o")
    X = [int(x) for x in grid_x.split(',')]
    O = [int(x) for x in grid_o.split(',')]
    return GridDiagram.from_xo(X, O), f"the grid diagram with X = {X} and O = {O}"


def get_template_context(pd: ll.PlatDiagram, skip_augs: bool = False) -> dict[str, Any]:
    """Everything the page template needs for a plat diagram: its crossings, the SVG drawing, its chords and the
    context of each DGA it has (LCH, RSFT)."""
    chords = [
        {
            "string": str(chord),
            "from_knot": chord.bottom_line_segment.knot_label,
            "to_knot": chord.top_line_segment.knot_label
        }
        for chord in pd.chords]
    dgas = []
    if pd.lch_dga is not None:
        dgas.append(get_dga_context(pd.lch_dga, name="LCH", skip_augs=skip_augs))
    if pd.rsft_dga is not None:
        dgas.append(get_dga_context(pd.rsft_dga, name="RSFT", skip_augs=skip_augs))
    return {
        'front_crossings': ','.join([str(c) for c in pd.front_crossings]),
        'svg_context': get_diagram_context(pd),
        'chords': chords,
        'dgas': dgas
    }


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
    width = (increment * n_segments) + pad + increment + 20  # +20 for handle dots
    line_segments = pd.get_line_segment_array()

    # --- One handle dot logic ---
    handle_dots = []
    y_cursor = 0
    for i, n in enumerate(pd.num_strands_per_handle):
        for j in range(n):
            strand_idx = y_cursor + j
            y = pad + increment * strand_idx
            # Left dot at x=0
            handle_dots.append({
                "x": increment + pad,
                "y": y,
                "handle_index": i + 1,  # 1-based for display
                "side": "left"
            })
            # Right dot at x=width
            handle_dots.append({
                "x": increment + pad + int(increment * n_segments),
                "y": y,
                "handle_index": i + 1,
                "side": "right"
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
        "lines": [
            {
                'start_xy': [
                    increment + pad + int(increment * ls['array'][0][0]), pad + int(increment * ls['array'][0][1])],
                'end_xy': [
                    increment + pad + int(increment * ls['array'][1][0]), pad + int(increment * ls['array'][1][1])],
                'rgb': KNOT_COLORS[ls['knot_label'] % len(KNOT_COLORS)],
                'label': {
                    'x': increment + pad + int(increment * (ls['array'][0][0] + ls['array'][1][0]) / 2),
                    'y': pad + int(increment * (ls['array'][0][1] + ls['array'][1][1]) / 2),
                    'marker': KNOT_ORIENTATIONS_TO_ARROW[ls['orientation']] if ls['t_label'] else ''
                },
            }
            for ls in line_segments
        ],
        'x_labels': [{"label": x, "x": int(increment + increment * x + increment / 2)} for x in range(n_segments)],
        'y_labels': [{"label": y, "y": int(pad + increment * y + increment / 2)} for y in range(n_strands - 1)],
        'handle_dots': handle_dots,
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


def get_dga_context(dga: ll.algebra.DGA, name: str, skip_augs: bool = False) -> dict[str, Any]:
    """Generators, differentials, augmentations and (bi)linearized polynomials of a DGA, for the page template."""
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
            "del": str(dga.differentials[g])
        }
        for g in dga.symbols
    ]
    generators = sorted(generators, key=lambda g: g["name"])
    output["generators"] = generators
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
        output["bilin_polys_dual"] = dga.bilin_polys_dual
    return output


def get_surgery_context(pd: ll.PlatDiagram, max_weight: int, degrees: list[int]) -> dict[str, Any]:
    """The surgery_ch block of the page: the table from compute_surgery_ch, or the reason it could not run."""
    output: dict[str, Any] = {"max_weight": max_weight, "window": SURGERY_WINDOW}
    try:
        result = compute_surgery_ch(pd, degrees=degrees, max_weight=max_weight, window=SURGERY_WINDOW)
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
        })
    output["rows"] = rows
    output["warnings"] = result.warnings
    return output


@APP.route('/')
def home() -> Any:
    """The main page. Without n_strands it shows the default link; otherwise it builds the plat diagram from the URL
    arguments (400 on bad ones) and, if surgery_ch is set, the contact homology after surgery."""
    # Contact homology after surgery: parse and check the flags before any computation
    surgery = flag('surgery_ch')
    if surgery:
        try:
            surgery_max_weight = int(request.args.get('surgery_max_weight', SURGERY_DEFAULT_MAX_WEIGHT))
            surgery_degrees = parse_degrees(request.args.get('surgery_degrees', SURGERY_DEFAULT_DEGREES))
        except ValueError as e:
            return make_response(f"Bad surgery_max_weight or surgery_degrees: {e}", 400)
        if not 1 <= surgery_max_weight <= SURGERY_LARGEST_MAX_WEIGHT:
            return make_response(
                f"surgery_max_weight={surgery_max_weight} is outside 1 to {SURGERY_LARGEST_MAX_WEIGHT}, the range the "
                f"web app computes. Use the legendrian-surgery command for larger caps.", 400)
    n_strands_arg = request.args.get('n_strands')
    crossings_arg = request.args.get('crossings')
    # A grid diagram (grid, or grid_x and grid_o) is converted to a plat and replaces n_strands and crossings
    grid_note = None
    try:
        grid = grid_from_args()
        if grid is not None:
            grid_plat = grid[0].to_plat()
    except (ValueError, KeyError, TypeError, RuntimeError) as e:
        return make_response(f"Bad grid diagram: {e}", 400)
    if grid is not None:
        if n_strands_arg is not None or crossings_arg is not None:
            return make_response("Give a grid diagram or n_strands and crossings, not both", 400)
        grid_note = grid[1]
        n_grid, crossings_grid, _ = grid_plat
        n_strands_arg = str(n_grid)
        crossings_arg = ','.join(str(c) for c in crossings_grid)
    if n_strands_arg is not None:
        try:
            n_strands = int(n_strands_arg)
            crossings = [int(x) for x in crossings_arg.split(",")] if crossings_arg else []
            num_one_handle = int(request.args.get('num_one_handle', 0))
            handles_arg = request.args.get('num_strands_per_handle')
            num_strands_per_handle = [int(x) for x in handles_arg.split(',')] if handles_arg else []
            n_copy = int(request.args.get('n_copy', 1))
            aug_fill_na_arg = request.args.get('aug_fill_na')
            aug_fill_na = int(aug_fill_na_arg) if aug_fill_na_arg is not None else None
        except ValueError as e:
            return make_response(f"Bad link arguments: {e}", 400)

        # Validation
        error = None
        if num_one_handle != len(num_strands_per_handle):
            error = "num_one_handle does not match length of num_strands_per_handle"
        elif sum(num_strands_per_handle) > n_strands:
            error = "Sum of strands per handle exceeds total number of strands"
        elif any(x <= 0 for x in num_strands_per_handle):
            error = "All strands per handle must be positive"
        elif (n_strands - sum(num_strands_per_handle)) % 2 != 0:
            error = "Cannot close the remaining strands into a plat"
        if error is not None:
            return make_response(error, 400)

        mirror = flag('mirror')
        # Possibly modify orientations of link components
        orientation_flips = None
        orientations = request.args.get('orientation_flips')
        if orientations is not None:
            orientation_flips = [x.lower() == 'true' for x in orientations.split(',')]
        # Display LCH diff with signs? If true, disregard other flags
        if flag('lch_signs'):
            LOG.info("Displaying LCH signs only")
            pd = ll.PlatDiagram(
                n_strands=n_strands,
                front_crossings=crossings,
                n_copy=n_copy,
                mirror=mirror,
                orientation_flips=orientation_flips,
                lazy_disks=False,
                lazy_lch=True,
                lazy_rsft=True,
                aug_fill_na=None,
                spec_poly=False,
                num_one_handle=num_one_handle,
                num_strands_per_handle=num_strands_per_handle
            )
            pd.set_lch(lazy_augs=True, lazy_bilin=True, coeff_mod=0)
            template_context = get_template_context(pd=pd, skip_augs=True)
        else:
            # Manage computation of algebraic invariants
            lazy_lch = True
            lazy_rsft = True
            auto_dga = request.args.get('auto_dgas')
            if auto_dga is not None:
                auto_dgas = auto_dga.lower().split(',')
                if 'lch' in auto_dgas:
                    lazy_lch = False
                if 'rsft' in auto_dgas:
                    lazy_rsft = False
            lazy_disks = flag('lazy_disks')
            spec_poly = flag('spec_poly')
            lin_only = flag('lin_only')
            rsft_algebra = request.args.get('rsft_algebra', 'commutative').lower()
            if rsft_algebra not in RSFT_ALGEBRAS:
                return make_response(f"rsft_algebra must be one of {', '.join(RSFT_ALGEBRAS)}, not {rsft_algebra}", 400)
            rsft_h1_coefficients = flag('rsft_h1_coefficients')
            partition_arg = request.args.get('rsft_partition')
            try:
                rsft_partition = ([[int(c) for c in block.split(',')] for block in partition_arg.split('|')]
                                  if partition_arg else None)
            except ValueError as e:
                return make_response(f"Bad rsft_partition: {e}", 400)
            try:
                pd = ll.PlatDiagram(
                    n_strands=n_strands,
                    front_crossings=crossings,
                    n_copy=n_copy,
                    mirror=mirror,
                    orientation_flips=orientation_flips,
                    lazy_disks=lazy_disks,
                    lazy_lch=lazy_lch,
                    lazy_rsft=lazy_rsft,
                    aug_fill_na=aug_fill_na,
                    spec_poly=spec_poly,
                    lin_only=lin_only,
                    rsft_algebra=rsft_algebra,
                    rsft_h1_coefficients=rsft_h1_coefficients,
                    rsft_partition=rsft_partition,
                    num_one_handle=num_one_handle,
                    num_strands_per_handle=num_strands_per_handle
                )
            except ValueError as e:
                return make_response(f"Bad link arguments: {e}", 400)
            template_context = get_template_context(pd=pd)
    else:
        # Display a default link
        data = LINKS[DEFAULT_LINK_KEY].copy()
        data.pop('comment')
        data['lazy_lch'] = True
        data['lazy_rsft'] = False
        pd = ll.PlatDiagram(**data)
        template_context = get_template_context(pd=pd)
    template_context['grid_note'] = grid_note
    if surgery:
        template_context['surgery'] = get_surgery_context(pd, surgery_max_weight, surgery_degrees)
    context = INDEX_TEMPLATE.render(**template_context)
    return make_response(context)


if __name__ == "__main__":
    APP.run()
