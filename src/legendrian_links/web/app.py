"""The Flask web app: draws a plat diagram from URL arguments (or the form on the page) and shows its LCH and RSFT
invariants, its ruling polynomials, and optionally contact homology or symplectic homology after surgery.

A page is made in two steps. parse_request checks every URL argument and collects them in a LinkRequest, or raises
BadRequest with a message for the user, before anything is computed. compute_results then builds the plat and renders
the results. run_with_timeout runs it in a child process, stopped after APP.config['COMPUTE_TIMEOUT'] seconds (the
LEGENDRIAN_WEB_TIMEOUT environment variable, default 120; 0 runs it in the server process with no limit)."""
from __future__ import annotations

import json
import multiprocessing
import os
import re
import traceback
from collections.abc import Callable, Mapping
from dataclasses import dataclass, field
from typing import Any

from flask import Flask, Response, make_response, request
from jinja2 import Environment, FileSystemLoader, select_autoescape
from markupsafe import Markup

import legendrian_links as ll
from legendrian_links import atlas, utils
from legendrian_links.data import LINKS
from legendrian_links.grid_diagrams import GridDiagram
from legendrian_links.surgery import compute_surgery_ch, compute_symplectic_homology, parse_degrees

LOG = utils.get_logger(__name__)

# Link resources
DEFAULT_LINK_KEY = 'm10_132_nv'

# Static resources. Autoescaping is on, so text from the URL, and error messages that quote it, show as text.
STATIC_PATH = os.path.join(
    os.path.dirname(os.path.abspath(__file__)), 'static')
JINJA_ENV = Environment(loader=FileSystemLoader(STATIC_PATH), autoescape=select_autoescape(['html']))
INDEX_TEMPLATE = JINJA_ENV.get_template('index.html')
RESULTS_TEMPLATE = JINJA_ENV.get_template('results.html')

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
# Values of auto_dgas
DGA_NAMES = ('lch', 'rsft')

# Size limits. Drawing a plat this size takes about a second. The disks and DGAs of a large plat can take much
# longer, which the time limit covers.
MAX_STRANDS = 40
MAX_CROSSINGS = 500
MAX_COPY = 4
MAX_GRID_SIZE = 20
# Augmentations are counted over Z/p for primes p up to this
MAX_COEFF_MOD = 97
# Degrees for surgery and symplectic homology: at most MAX_DEGREES of them, each between -MAX_DEGREE and MAX_DEGREE
MAX_DEGREE = 30
MAX_DEGREES = 15
# Ruling polynomials: at most MAX_RULING_RHOS values of rho, each between 0 and MAX_RULING_RHO
MAX_RULING_RHOS = 4
MAX_RULING_RHO = 20
DEFAULT_RULING_RHOS = '0,1'

# Contact homology after Legendrian surgery (surgery_ch=True)
SURGERY_DEFAULT_MAX_WEIGHT = 8
SURGERY_LARGEST_MAX_WEIGHT = 10
SURGERY_DEFAULT_DEGREES = '0-4'
SURGERY_WINDOW = 2

# Symplectic homology after Legendrian surgery (sh=True)
SH_DEFAULT_MAX_WEIGHT = 8
SH_LARGEST_MAX_WEIGHT = 10
SH_DEFAULT_DEGREES = '0-4'
SH_WINDOW = 2
SH_HANDLE_MODELS = ('truncation', 'etgu-lekili', 'laurent')

# Time limit for the computations of one page, in seconds
TIMEOUT_ENV = 'LEGENDRIAN_WEB_TIMEOUT'
DEFAULT_TIMEOUT = 120.0

KNOT_ORIENTATIONS_TO_ARROW = {
    'l': '⏪',
    'r': '⏩'
}

TRUE_WORDS = ('true', '1', 'yes', 'on')
FALSE_WORDS = ('false', '0', 'no', 'off')

# Every URL argument the page reads. Any other is reported on the page, since it is most likely misspelled.
KNOWN_ARGS = (
    'link', 'n_strands', 'crossings', 'num_one_handle', 'num_strands_per_handle', 'grid', 'grid_x', 'grid_o',
    'n_copy', 'mirror', 'orientation_flips', 'lazy_disks', 'auto_dgas', 'coeff_mod', 'aug_fill_na', 'lin_only',
    'spec_poly', 'lch_signs', 'rsft_algebra', 'rsft_h1_coefficients', 'rsft_partition', 'rulings', 'ruling_rho',
    'surgery_ch', 'surgery_max_weight', 'surgery_degrees', 'sh', 'sh_max_weight', 'sh_degrees', 'sh_handle_model',
    'sh_loop_class', 'sh_conjugacy_class', 'simplify',
)


def read_timeout() -> float:
    """The time limit from the LEGENDRIAN_WEB_TIMEOUT environment variable, DEFAULT_TIMEOUT if it is not set."""
    text = os.environ.get(TIMEOUT_ENV, '').strip()
    if not text:
        return DEFAULT_TIMEOUT
    try:
        return max(float(text), 0.0)
    except ValueError:
        LOG.warning(f"{TIMEOUT_ENV}={text!r} is not a number; using {DEFAULT_TIMEOUT} seconds")
        return DEFAULT_TIMEOUT


APP.config['COMPUTE_TIMEOUT'] = read_timeout()


class BadRequest(ValueError):
    """A URL argument the page cannot use. The message is shown to the user."""


class ComputationTimeout(Exception):
    """The computations of a page ran past the time limit and were stopped."""


class ComputationCrashed(Exception):
    """The child process running the computations ended without a result (out of memory, say)."""


# --- Reading URL arguments ---

def text_arg(args: Mapping[str, str], name: str) -> str | None:
    """A URL argument with surrounding spaces removed, or None if it is missing or empty (as the form sends it)."""
    value = args.get(name)
    if value is None:
        return None
    return value.strip() or None


def parse_flag(args: Mapping[str, str], name: str, default: bool = False) -> bool:
    """A true/false URL argument: true, 1, yes or on, or false, 0, no or off (any case); missing or empty is default."""
    value = text_arg(args, name)
    if value is None:
        return default
    if value.lower() in TRUE_WORDS:
        return True
    if value.lower() in FALSE_WORDS:
        return False
    raise BadRequest(f"{name} must be true or false, not {value!r}")


def parse_int(text: str, name: str, low: int | None = None, high: int | None = None) -> int:
    """An integer argument between low and high (inclusive, when given)."""
    try:
        value = int(text)
    except ValueError:
        raise BadRequest(f"{name} must be a whole number, not {text!r}") from None
    if low is not None and value < low:
        raise BadRequest(f"{name} must be at least {low}, not {value}")
    if high is not None and value > high:
        raise BadRequest(f"{name} must be at most {high}, not {value}")
    return value


def int_arg(args: Mapping[str, str], name: str, default: int, low: int | None = None,
            high: int | None = None) -> int:
    """An integer URL argument, default if it is missing."""
    text = text_arg(args, name)
    return default if text is None else parse_int(text, name, low, high)


def parse_int_list(text: str, name: str) -> list[int]:
    """Comma-separated integers, such as '1,1,1'."""
    parts = [part.strip() for part in text.split(',')]
    if any(not part for part in parts):
        raise BadRequest(f"{name} has an empty entry: {text!r}")
    return [parse_int(part, name) for part in parts]


def parse_flag_list(text: str, name: str) -> list[bool]:
    """Comma-separated true/false values, such as 'true,false'."""
    values = []
    for part in text.split(','):
        word = part.strip().lower()
        if word not in TRUE_WORDS + FALSE_WORDS:
            raise BadRequest(f"{name} must give true or false for each component, not {text!r}")
        values.append(word in TRUE_WORDS)
    return values


def parse_degree_arg(args: Mapping[str, str], name: str, default: str) -> list[int]:
    """Degrees such as '0-4' or '1,3' (see parse_degrees): at most MAX_DEGREES of them, none beyond MAX_DEGREE."""
    text = text_arg(args, name) or default
    # Check the size of the numbers before parse_degrees lists the range
    if len(text) > 100 or any(int(n) > MAX_DEGREE for n in re.findall(r'\d+', text)):
        raise BadRequest(f"{name}: degrees must lie between -{MAX_DEGREE} and {MAX_DEGREE}")
    try:
        degrees = parse_degrees(text)
    except ValueError as e:
        raise BadRequest(f"Bad {name}: {e}") from None
    if len(degrees) > MAX_DEGREES:
        raise BadRequest(f"{name} lists {len(degrees)} degrees; the web app computes at most {MAX_DEGREES}")
    return degrees


def parse_grid_vertices(text: str) -> list[list[list[int]]]:
    """Components of a grid diagram from a URL argument: components separated by '|', vertices 'column,row'
    separated by ';', e.g. '0,0;2,0;2,2;0,2|1,1;3,1;3,3;1,3' (or the same list as JSON)."""
    text = text.strip()
    if text.startswith('['):
        try:
            components = json.loads(text)
        except json.JSONDecodeError as e:
            raise BadRequest(f"grid is not valid JSON: {e}") from None
        if not (isinstance(components, list) and all(
                isinstance(comp, list) and all(
                    isinstance(v, list) and len(v) == 2 and all(type(x) is int for x in v) for v in comp)
                for comp in components)):
            raise BadRequest("grid as JSON must be a list of components, each a list of [column, row] pairs")
        return components
    components = []
    for comp in text.split('|'):
        vertices = []
        for v in comp.split(';'):
            if not v.strip():
                continue
            coords = v.split(',')
            if len(coords) != 2:
                raise BadRequest(f"grid vertex {v.strip()!r} must be two numbers 'column,row'")
            vertices.append([parse_int(x.strip(), 'grid') for x in coords])
        if vertices:
            components.append(vertices)
    return components


def grid_from_args(args: Mapping[str, str]) -> tuple[GridDiagram, str] | None:
    """(GridDiagram, description) from the URL arguments grid, or grid_x and grid_o; None if none is given.
    Raises BadRequest on a bad grid."""
    grid_text = text_arg(args, 'grid')
    grid_x, grid_o = text_arg(args, 'grid_x'), text_arg(args, 'grid_o')
    if grid_text is None and grid_x is None and grid_o is None:
        return None
    try:
        if grid_text is not None:
            if grid_x is not None or grid_o is not None:
                raise BadRequest("give grid or grid_x and grid_o, not both")
            components = parse_grid_vertices(grid_text)
            if any(not 0 <= x < MAX_GRID_SIZE for comp in components for v in comp for x in v):
                raise BadRequest(f"grid coordinates must lie between 0 and {MAX_GRID_SIZE - 1}")
            g = GridDiagram(components)
            return g, f"the grid diagram with vertices {g.components}"
        if grid_x is None or grid_o is None:
            raise BadRequest("give both grid_x and grid_o")
        X = parse_int_list(grid_x, 'grid_x')
        O = parse_int_list(grid_o, 'grid_o')
        if max(len(X), len(O)) > MAX_GRID_SIZE:
            raise BadRequest(f"the web app takes grids of size at most {MAX_GRID_SIZE}")
        return GridDiagram.from_xo(X, O), f"the grid diagram with X = {X} and O = {O}"
    except (ValueError, KeyError, TypeError, IndexError, RuntimeError) as e:
        # BadRequest is a ValueError too
        raise BadRequest(f"Bad grid diagram: {e}") from None


def copied_crossing_count(n_strands: int, n_crossings: int, n_copy: int) -> int:
    """The number of front crossings of the n_copy-copy of a plat (see PlatDiagram.copy_front_crossings): n_copy^2
    for each crossing, and n_copy (n_copy - 1) / 2 for each cusp."""
    return n_copy ** 2 * n_crossings + n_strands * n_copy * (n_copy - 1) // 2


def all_link_names() -> dict[str, dict[str, Any]]:
    """The links the page can show by name: the examples of data/links.json, then the two-component atlas links."""
    names: dict[str, dict[str, Any]] = {}
    for key, value in LINKS.items():
        names[key] = {'n_strands': value['n_strands'], 'front_crossings': value['front_crossings'],
                      'note': value.get('comment', '').strip()}
    for key, value in atlas.ATLAS_LINKS.items():
        names[key] = {'n_strands': value['n_strands'], 'front_crossings': value['front_crossings'],
                      'note': f"two-component link of the Legendrian link atlas, tb {value['tb']}, rot {value['rot']}"}
    return names


LINK_NAMES = all_link_names()


@dataclass
class LinkRequest:
    """Everything the URL arguments ask for, checked by parse_request. It holds only plain values, so it can be sent
    to the child process that runs compute_results."""
    n_strands: int
    crossings: list[int]
    strands_per_handle: list[int] = field(default_factory=list)
    n_copy: int = 1
    mirror: bool = False
    orientation_flips: list[bool] | None = None
    link_note: str | None = None
    grid_note: str | None = None
    lazy_disks: bool = False
    lch: bool = False
    rsft: bool = False
    coeff_mod: int = 2
    aug_fill_na: int | None = None
    lin_only: bool = False
    spec_poly: bool = False
    lch_signs: bool = False
    rsft_algebra: str = 'commutative'
    rsft_h1_coefficients: bool = False
    rsft_partition: list[list[int]] | None = None
    ruling_rhos: list[int] = field(default_factory=list)
    surgery: bool = False
    surgery_max_weight: int = SURGERY_DEFAULT_MAX_WEIGHT
    surgery_degrees: list[int] = field(default_factory=list)
    sh: bool = False
    sh_max_weight: int = SH_DEFAULT_MAX_WEIGHT
    sh_degrees: list[int] = field(default_factory=list)
    sh_handle_model: str = 'truncation'
    sh_loop_class: tuple[int, ...] | None = None
    sh_conjugacy_class: str | None = None
    simplify: bool = False
    # Remarks for the page, such as options that do not apply
    notes: list[str] = field(default_factory=list)


def is_prime(p: int) -> bool:
    """Whether p is a prime number."""
    return p >= 2 and all(p % d for d in range(2, int(p ** 0.5) + 1))


def parse_link_shape(args: Mapping[str, str]) -> LinkRequest:
    """The diagram part of a request: a link by name, or n_strands and crossings (and 1-handles), or a grid diagram.
    With none of them, the default link."""
    link = text_arg(args, 'link')
    n_strands_text = text_arg(args, 'n_strands')
    crossings_text = text_arg(args, 'crossings')
    handles_text = text_arg(args, 'num_strands_per_handle')
    num_one_handle_text = text_arg(args, 'num_one_handle')
    grid = grid_from_args(args)

    given = [name for name, value in (('link', link), ('n_strands', n_strands_text), ('a grid diagram', grid))
             if value is not None]
    if len(given) > 1:
        raise BadRequest(f"Give one diagram: {' or '.join(given)}, not both")
    if n_strands_text is None and (crossings_text or handles_text or num_one_handle_text):
        raise BadRequest("crossings and 1-handles need n_strands")

    link_note = grid_note = None
    handles: list[int] = []
    if grid is not None:
        grid_note = grid[1]
        try:
            n_strands, crossings, _ = grid[0].to_plat()
        except (ValueError, KeyError, IndexError, RuntimeError) as e:
            raise BadRequest(f"Bad grid diagram: {e}") from None
    elif n_strands_text is not None:
        n_strands = parse_int(n_strands_text, 'n_strands', 1, MAX_STRANDS)
        crossings = parse_int_list(crossings_text, 'crossings') if crossings_text else []
        handles = parse_int_list(handles_text, 'num_strands_per_handle') if handles_text else []
        if num_one_handle_text is not None:
            num_one_handle = parse_int(num_one_handle_text, 'num_one_handle', 0)
            if num_one_handle != len(handles):
                raise BadRequest(f"num_one_handle is {num_one_handle}, but num_strands_per_handle lists "
                                 f"{len(handles)} handles (num_one_handle can be left out)")
        if any(x <= 0 for x in handles):
            raise BadRequest("All strands per handle must be positive")
        if sum(handles) > n_strands:
            raise BadRequest(f"The 1-handles take {sum(handles)} strands, more than n_strands = {n_strands}")
        if (n_strands - sum(handles)) % 2:
            raise BadRequest(f"The {n_strands - sum(handles)} strands outside the 1-handles cannot be closed into a "
                             f"plat: n_strands minus the strands through 1-handles must be even")
    else:
        name = link or DEFAULT_LINK_KEY
        if name not in LINK_NAMES:
            raise BadRequest(f"Unknown link {name!r}: choose one from the list in the form")
        entry = LINK_NAMES[name]
        n_strands, crossings = entry['n_strands'], list(entry['front_crossings'])
        link_note = f"{name}: {entry['note']}" if entry['note'] else name

    if n_strands > MAX_STRANDS:
        raise BadRequest(f"This plat has {n_strands} strands; the web app draws at most {MAX_STRANDS}")
    bad = [c for c in crossings if not 0 <= c <= n_strands - 2]
    if bad:
        raise BadRequest(f"Crossing {bad[0]} is out of range: with {n_strands} strands, crossings are numbered "
                         f"0 to {n_strands - 2}" if n_strands >= 2 else
                         f"Crossing {bad[0]} is out of range: a plat with 1 strand has no crossings")
    if len(crossings) > MAX_CROSSINGS:
        raise BadRequest(f"This plat has {len(crossings)} crossings; the web app takes at most {MAX_CROSSINGS}")
    return LinkRequest(n_strands=n_strands, crossings=crossings, strands_per_handle=handles, link_note=link_note,
                       grid_note=grid_note)


def parse_request(args: Mapping[str, str], dga_list: list[str] | None = None) -> LinkRequest:
    """Check every URL argument and collect them in a LinkRequest; BadRequest with a message for the user on a bad
    one. dga_list holds the values of auto_dgas (the form sends one for each ticked box); by default
    args['auto_dgas']."""
    req = parse_link_shape(args)
    no_diagram_given = all(text_arg(args, name) is None for name in ('link', 'n_strands', 'grid', 'grid_x', 'grid_o'))

    # The diagram
    req.n_copy = int_arg(args, 'n_copy', 1, 1, MAX_COPY)
    if req.n_copy > 1:
        if req.n_copy * req.n_strands > MAX_STRANDS:
            raise BadRequest(f"The {req.n_copy}-copy has {req.n_copy * req.n_strands} strands; the web app draws at "
                             f"most {MAX_STRANDS}")
        copied = copied_crossing_count(req.n_strands, len(req.crossings), req.n_copy)
        if copied > MAX_CROSSINGS:
            raise BadRequest(f"The {req.n_copy}-copy has {copied} crossings; the web app takes at most "
                             f"{MAX_CROSSINGS}")
    req.mirror = parse_flag(args, 'mirror')
    flips_text = text_arg(args, 'orientation_flips')
    req.orientation_flips = parse_flag_list(flips_text, 'orientation_flips') if flips_text else None
    req.lazy_disks = parse_flag(args, 'lazy_disks')

    # The DGAs
    if dga_list is None:
        dga_list = [args['auto_dgas']] if args.get('auto_dgas') else []
    dgas = [name.strip().lower() for text in dga_list for name in text.split(',') if name.strip()]
    unknown = [name for name in dgas if name not in DGA_NAMES]
    if unknown:
        raise BadRequest(f"auto_dgas takes lch and rsft, not {unknown[0]!r}")
    req.lch = 'lch' in dgas
    req.rsft = 'rsft' in dgas
    # The default page shows the RSFT DGA of the default link, unless it is asked for something else
    default_rsft = no_diagram_given and not dgas
    req.coeff_mod = int_arg(args, 'coeff_mod', 2, 2, MAX_COEFF_MOD)
    if not is_prime(req.coeff_mod):
        raise BadRequest(f"coeff_mod must be a prime, since augmentations are counted over the field Z/p, not "
                         f"{req.coeff_mod}")
    fill_text = text_arg(args, 'aug_fill_na')
    req.aug_fill_na = None if fill_text is None else parse_int(fill_text, 'aug_fill_na', 0, req.coeff_mod - 1)
    req.lin_only = parse_flag(args, 'lin_only')
    req.spec_poly = parse_flag(args, 'spec_poly')
    req.lch_signs = parse_flag(args, 'lch_signs')
    rsft_algebra = (text_arg(args, 'rsft_algebra') or 'commutative').lower()
    if rsft_algebra not in RSFT_ALGEBRAS:
        raise BadRequest(f"rsft_algebra must be one of {', '.join(RSFT_ALGEBRAS)}, not {rsft_algebra!r}")
    req.rsft_algebra = rsft_algebra
    req.rsft_h1_coefficients = parse_flag(args, 'rsft_h1_coefficients')
    partition_text = text_arg(args, 'rsft_partition')
    if partition_text is not None:
        try:
            req.rsft_partition = [parse_int_list(block, 'rsft_partition') for block in partition_text.split('|')]
        except BadRequest as e:
            raise BadRequest(f"Bad rsft_partition: {e}") from None

    # Rulings
    if parse_flag(args, 'rulings'):
        rhos = parse_int_list(text_arg(args, 'ruling_rho') or DEFAULT_RULING_RHOS, 'ruling_rho')
        if len(rhos) > MAX_RULING_RHOS:
            raise BadRequest(f"ruling_rho lists {len(rhos)} values; the web app computes at most {MAX_RULING_RHOS}")
        if any(not 0 <= rho <= MAX_RULING_RHO for rho in rhos):
            raise BadRequest(f"ruling_rho values must lie between 0 and {MAX_RULING_RHO}")
        req.ruling_rhos = sorted(set(rhos))

    # Contact homology and symplectic homology after surgery
    req.simplify = parse_flag(args, 'simplify')
    req.surgery = parse_flag(args, 'surgery_ch')
    if req.surgery:
        req.surgery_max_weight = int_arg(args, 'surgery_max_weight', SURGERY_DEFAULT_MAX_WEIGHT, 1)
        if req.surgery_max_weight > SURGERY_LARGEST_MAX_WEIGHT:
            raise BadRequest(
                f"surgery_max_weight={req.surgery_max_weight} is outside 1 to {SURGERY_LARGEST_MAX_WEIGHT}, the range "
                f"the web app computes. Use the legendrian-surgery command for larger caps.")
        req.surgery_degrees = parse_degree_arg(args, 'surgery_degrees', SURGERY_DEFAULT_DEGREES)
    req.sh = parse_flag(args, 'sh')
    if req.sh:
        req.sh_max_weight = int_arg(args, 'sh_max_weight', SH_DEFAULT_MAX_WEIGHT, 1)
        if req.sh_max_weight > SH_LARGEST_MAX_WEIGHT:
            raise BadRequest(
                f"sh_max_weight={req.sh_max_weight} is outside 1 to {SH_LARGEST_MAX_WEIGHT}, the range the web app "
                f"computes. Use the legendrian-surgery command with --sh for larger caps.")
        req.sh_degrees = parse_degree_arg(args, 'sh_degrees', SH_DEFAULT_DEGREES)
        model = (text_arg(args, 'sh_handle_model') or 'truncation').lower()
        if model not in SH_HANDLE_MODELS:
            raise BadRequest(f"sh_handle_model must be one of {', '.join(SH_HANDLE_MODELS)}, not {model!r}")
        req.sh_handle_model = model
        loop_text = text_arg(args, 'sh_loop_class')
        req.sh_loop_class = tuple(parse_int_list(loop_text, 'sh_loop_class')) if loop_text else None
        req.sh_conjugacy_class = text_arg(args, 'sh_conjugacy_class')
        if req.sh_conjugacy_class is not None and not re.fullmatch(r"[\w\s^-]{1,100}", req.sh_conjugacy_class):
            raise BadRequest("sh_conjugacy_class must be a word in the handle letters, such as u0 or u0 u1^-1")
        if (req.sh_loop_class is not None or req.sh_conjugacy_class is not None) and model != 'laurent':
            raise BadRequest("sh_loop_class and sh_conjugacy_class need sh_handle_model=laurent")
        if req.simplify and model == 'laurent' and req.strands_per_handle:
            req.notes.append("simplify does not apply to the laurent handle model, which cancels chords itself.")

    # Combinations that cannot work
    if req.lazy_disks:
        wanted = [name for name, on in (('auto_dgas', bool(dgas)), ('lch_signs', req.lch_signs),
                                         ('surgery_ch', req.surgery), ('sh', req.sh)) if on]
        if wanted:
            raise BadRequest(f"lazy_disks only draws the diagram, so it cannot be used with {', '.join(wanted)}")
        default_rsft = False
    req.rsft = req.rsft or default_rsft
    if req.strands_per_handle and req.ruling_rhos:
        req.notes.append("Rulings of diagrams with 1-handles are not implemented yet, so none are shown.")
        req.ruling_rhos = []
    if req.lch_signs:
        if dgas or req.coeff_mod != 2:
            req.notes.append("lch_signs shows only the LCH differentials over Z, so auto_dgas and coeff_mod are "
                             "ignored.")
        req.lch = req.rsft = False
    elif req.coeff_mod != 2 and not req.lch:
        req.notes.append("coeff_mod only applies to the LCH DGA, which is not computed: add lch to auto_dgas.")
    elif req.coeff_mod != 2 and req.rsft:
        req.notes.append("The RSFT DGA is computed over Z/2; coeff_mod only applies to the LCH DGA.")
    return req


# --- Computing the page ---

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
        'n_strands': pd.n_strands,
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


def format_z_polynomial(polynomial: dict[int, int]) -> str:
    """A ruling polynomial {exponent of z: coefficient} as text, such as '2 + z^2'; '0' when there are no rulings."""
    terms = []
    for e, c in sorted(polynomial.items()):
        if c == 0:
            continue
        power = '' if e == 0 else 'z' if e == 1 else f'z^{e}'
        terms.append(str(c) if not power else power if c == 1 else f'{c}{power}')
    return ' + '.join(terms) or '0'


def get_rulings_context(pd: ll.PlatDiagram, rhos: list[int]) -> list[dict[str, Any]]:
    """One row for each rho: the rho-graded ruling polynomial and the number of rulings, or why there are none."""
    rows = []
    for rho in rhos:
        try:
            polynomial = pd.ruling_polynomial(rho=rho)
        except (ValueError, NotImplementedError) as e:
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
         "stable": "yes" if result.h_stable[j] else "no"}
        for j in result.degrees]
    output["warnings"] = result.warnings
    return output


def build_plat(req: LinkRequest) -> ll.PlatDiagram:
    """The PlatDiagram of a request, with the DGAs it asks for. ValueError on arguments the library refuses."""
    common: dict[str, Any] = {
        'n_strands': req.n_strands,
        'front_crossings': req.crossings,
        'n_copy': req.n_copy,
        'mirror': req.mirror,
        'num_one_handle': len(req.strands_per_handle),
        'num_strands_per_handle': req.strands_per_handle,
    }
    if req.orientation_flips is not None:
        # PlatDiagram reads orientation_flips by component, so check its length on a bare drawing first
        n_components = len(ll.PlatDiagram(lazy_disks=True, **common).knots)
        if len(req.orientation_flips) != n_components:
            raise BadRequest(f"orientation_flips gives {len(req.orientation_flips)} values, but the link has "
                             f"{n_components} component{'' if n_components == 1 else 's'}")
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


def compute_results(req: LinkRequest) -> tuple[str, str]:
    """Build the plat and render the results part of the page. Returns (status, text): ('ok', html), ('bad',
    message) for arguments the library refuses, or ('error', message) for anything else that went wrong. It never
    raises, so it can run in a child process."""
    try:
        try:
            pd = build_plat(req)
        except ValueError as e:
            return 'bad', str(e) if isinstance(e, BadRequest) else f"Bad link arguments: {e}"
        context = get_template_context(pd=pd, skip_augs=req.lch_signs)
        context.update(
            link_note=req.link_note,
            grid_note=req.grid_note,
            lazy_disks=req.lazy_disks,
            lch_signs=req.lch_signs,
            rulings=get_rulings_context(pd, req.ruling_rhos) if req.ruling_rhos else None,
            surgery=(get_surgery_context(pd, req.surgery_max_weight, req.surgery_degrees, req.simplify)
                     if req.surgery else None),
            sh=get_sh_context(pd, req) if req.sh else None,
        )
        return 'ok', RESULTS_TEMPLATE.render(**context)
    except Exception as e:
        LOG.error(f"Computation failed for {req}:\n{traceback.format_exc()}")
        return 'error', f"{type(e).__name__}: {e}"


# --- Running the computations with a time limit ---

_MP_CONTEXT: Any = None


def mp_context() -> Any:
    """The multiprocessing context for the computations: forkserver where there is one (a server process that has
    imported the package forks each child, so children start quickly, and safely from a threaded web server), spawn
    otherwise (Windows)."""
    global _MP_CONTEXT
    if _MP_CONTEXT is None:
        if 'forkserver' in multiprocessing.get_all_start_methods():
            forkserver = multiprocessing.get_context('forkserver')
            forkserver.set_forkserver_preload(['legendrian_links.web.app'])
            _MP_CONTEXT = forkserver
        else:
            _MP_CONTEXT = multiprocessing.get_context('spawn')
    return _MP_CONTEXT


def _run_child[T, R](func: Callable[[T], R], arg: T, connection: Any) -> None:
    """The child process: send func(arg) back to the parent."""
    connection.send(func(arg))
    connection.close()


def run_with_timeout[T, R](func: Callable[[T], R], arg: T, timeout: float) -> R:
    """func(arg), run in a child process that is stopped after timeout seconds (ComputationTimeout); with timeout 0,
    run here with no limit. func must be a module-level function, and arg and the result picklable."""
    if not timeout:
        return func(arg)
    context = mp_context()
    receiver, sender = context.Pipe(duplex=False)
    process = context.Process(target=_run_child, args=(func, arg, sender), daemon=True)
    process.start()
    sender.close()
    try:
        if not receiver.poll(timeout):
            raise ComputationTimeout(timeout)
        try:
            result: R = receiver.recv()
        except EOFError:
            raise ComputationCrashed(
                f"the computation stopped without a result (exit code {process.exitcode})") from None
        return result
    finally:
        receiver.close()
        process.join(timeout=1)
        if process.is_alive():
            process.terminate()
            process.join()


# --- The page ---

def form_state(args: Any) -> dict[str, Any]:
    """What to fill the form with: the URL arguments as given, read leniently (it never raises)."""
    return {
        'values': {name: args.get(name, '') for name in KNOWN_ARGS},
        'checked': {name for name in KNOWN_ARGS if args.get(name, '').strip().lower() in TRUE_WORDS},
        # The default page (no arguments) shows the RSFT DGA, so its box starts ticked
        'dgas': ({name.strip().lower() for text in args.getlist('auto_dgas') for name in text.split(',')}
                 if args else {'rsft'}),
    }


def link_menu() -> list[dict[str, Any]]:
    """The link menu of the form: the examples, then the atlas links."""
    return [
        {'label': 'Examples', 'links': [{'name': name, 'note': LINK_NAMES[name]['note']} for name in LINKS]},
        {'label': 'Two-component links of the Legendrian link atlas',
         'links': [{'name': name, 'note': ''} for name in atlas.ATLAS_LINKS]},
    ]


def render_page(args: Any, status: int, results: str | None = None, error: str | None = None,
                notes: list[str] | None = None) -> Response:
    """The whole page: the form, filled in from args, then an error or notes, and the results."""
    page = INDEX_TEMPLATE.render(
        form=form_state(args),
        link_menu=link_menu(),
        rsft_algebras=RSFT_ALGEBRAS,
        sh_handle_models=SH_HANDLE_MODELS,
        limits={'strands': MAX_STRANDS, 'crossings': MAX_CROSSINGS, 'copy': MAX_COPY, 'grid': MAX_GRID_SIZE,
                'surgery_weight': SURGERY_LARGEST_MAX_WEIGHT, 'sh_weight': SH_LARGEST_MAX_WEIGHT,
                'coeff_mod': MAX_COEFF_MOD},
        defaults={'surgery_weight': SURGERY_DEFAULT_MAX_WEIGHT, 'surgery_degrees': SURGERY_DEFAULT_DEGREES,
                  'sh_weight': SH_DEFAULT_MAX_WEIGHT, 'sh_degrees': SH_DEFAULT_DEGREES,
                  'ruling_rho': DEFAULT_RULING_RHOS, 'link': DEFAULT_LINK_KEY},
        error=error,
        notes=notes or [],
        # The results were rendered by RESULTS_TEMPLATE, which escapes what it shows
        results=Markup(results) if results is not None else None,
    )
    return make_response(page, status)


@APP.route('/')
def home() -> Response:
    """The main page. Without a diagram it shows the default link, otherwise the diagram the URL arguments give. A
    bad argument gets the form back with the reason (400), and a computation past the time limit 503."""
    args = request.args
    notes = [f"The URL argument {name!r} is not one the page reads, so it was ignored."
             for name in args if name not in KNOWN_ARGS]
    try:
        req = parse_request(args, dga_list=args.getlist('auto_dgas'))
    except BadRequest as e:
        return render_page(args, 400, error=str(e), notes=notes)
    notes += req.notes
    timeout = APP.config['COMPUTE_TIMEOUT']
    try:
        status, text = run_with_timeout(compute_results, req, timeout)
    except ComputationTimeout:
        return render_page(args, 503, notes=notes, error=(
            f"The computation was stopped after {timeout:g} seconds. Try a smaller diagram or fewer invariants, or "
            f"compute it in Python, which has no time limit. The web app's limit is set by the {TIMEOUT_ENV} "
            f"environment variable."))
    except ComputationCrashed as e:
        return render_page(args, 500, notes=notes, error=f"The computation failed: {e}.")
    if status == 'bad':
        return render_page(args, 400, error=text, notes=notes)
    if status == 'error':
        return render_page(args, 500, notes=notes,
                           error=f"The computation failed with {text}. The details are in the server log.")
    return render_page(args, 200, results=text, notes=notes)


if __name__ == "__main__":
    # Run the app by its module name, so the child processes find compute_results in legendrian_links.web.app
    from legendrian_links.web.app import APP as app
    app.run()
