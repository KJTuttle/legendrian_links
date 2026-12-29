"""Reading the web app's URL arguments: every limit and default, the checks of parse_request, and LinkRequest, which
holds a checked request. A bad argument raises BadRequest with a message for the user, before anything is computed.
request_key, request_label and canonical_query name a request for the store of saved results."""
from __future__ import annotations

import hashlib
import json
import re
from collections.abc import Iterable, Mapping, Sequence
from dataclasses import asdict, dataclass, field
from typing import Any

from legendrian_links.grid_diagrams import GridDiagram
from legendrian_links.rsft import RSFT_ONE_HANDLES_MESSAGE
from legendrian_links.surgery import parse_degrees
from legendrian_links.web.names import (
    LINK_NAMES,
    NAMING_NOTE,
    ORIENTATION,
    Found,
    entry_called,
    find_names,
    has_words,
    plain_form,
)

# What a bare / shows, as URL arguments
HOME_ARGS = {'link': 'm3_1', 'auto_dgas': 'lch'}
# The link of a request that has arguments but gives no diagram, such as /?auto_dgas=lch
DEFAULT_LINK_KEY = 'm10_132_nv'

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
# Links that an error about a link name offers
MAX_CHOICES = 5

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

TRUE_WORDS = ('true', '1', 'yes', 'on')
FALSE_WORDS = ('false', '0', 'no', 'off')

# Every URL argument the page reads. Any other is reported on the page, since it is most likely misspelled.
KNOWN_ARGS = (
    'link', 'n_strands', 'crossings', 'num_one_handle', 'num_strands_per_handle', 'grid', 'grid_x', 'grid_o', 'n_copy',
    'reverse_front', 'mirror', 'orientation_flips', 'lazy_disks', 'auto_dgas', 'coeff_mod', 'aug_fill_na', 'lin_only',
    'spec_poly', 'lch_signs', 'rsft_algebra', 'rsft_h1_coefficients', 'rsft_partition', 'rulings', 'ruling_rho',
    'surgery_ch', 'surgery_max_weight', 'surgery_degrees', 'sh', 'sh_max_weight', 'sh_degrees', 'sh_handle_model',
    'sh_loop_class', 'sh_conjugacy_class', 'simplify',
)

GRID_ARGS = ('grid', 'grid_x', 'grid_o')


class BadRequest(ValueError):
    """A URL argument the page cannot use. The message is shown to the user, and fields names the arguments at fault,
    which the form marks. choices are links to choose from instead: the main page lists them, and str() of the error
    has them in words."""

    def __init__(self, message: str, *fields: str, choices: Sequence[Found] = ()) -> None:
        listed = ': ' + '; '.join(f'{item.name} ({item.note})' for item in choices) if choices else ''
        about = f'. {NAMING_NOTE}' if any(item.mirror for item in choices) else ''
        super().__init__(message + listed + about)
        self.message = message
        self.fields = fields
        self.choices = list(choices)


def counted(n: int, noun: str) -> str:
    """A number with its noun, such as '1 crossing' or '3 crossings'."""
    return f"{n} {noun}{'' if n == 1 else 's'}"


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
    raise BadRequest(f"{name} must be true or false, not {value!r}", name)


def parse_int(text: str, name: str, low: int | None = None, high: int | None = None) -> int:
    """An integer argument between low and high (inclusive, when given)."""
    try:
        value = int(text)
    except ValueError:
        raise BadRequest(f"{name} must be a whole number, not {text!r}", name) from None
    if low is not None and value < low:
        raise BadRequest(f"{name} must be at least {low}, not {value}", name)
    if high is not None and value > high:
        raise BadRequest(f"{name} must be at most {high}, not {value}", name)
    return value


def int_arg(args: Mapping[str, str], name: str, default: int, low: int | None = None,
            high: int | None = None) -> int:
    """An integer URL argument, default if it is missing."""
    text = text_arg(args, name)
    return default if text is None else parse_int(text, name, low, high)


def parse_int_list(text: str, name: str) -> list[int]:
    """Integers separated by commas or spaces, such as '1,1,1' or '1 1 1', with or without the brackets of a list."""
    inner = text.strip().removeprefix('[').removesuffix(']')
    parts = [part.strip() for part in (inner.split(',') if ',' in inner else inner.split() or [''])]
    if any(not part for part in parts):
        raise BadRequest(f"{name} has an empty entry: {text!r}", name)
    try:
        return [int(part) for part in parts]
    except ValueError:
        raise BadRequest(f"{name} must be whole numbers separated by commas or spaces, such as 1,1,1, not {text!r}",
                         name) from None


def parse_flag_list(text: str, name: str) -> list[bool]:
    """Comma-separated true/false values, such as 'true,false'."""
    values = []
    for part in text.split(','):
        word = part.strip().lower()
        if word not in TRUE_WORDS + FALSE_WORDS:
            raise BadRequest(f"{name} must give true or false for each component, not {text!r}", name)
        values.append(word in TRUE_WORDS)
    return values


def parse_degree_arg(args: Mapping[str, str], name: str, default: str) -> list[int]:
    """Degrees such as '0-4' or '1,3' (see parse_degrees): at most MAX_DEGREES of them, none beyond MAX_DEGREE."""
    text = text_arg(args, name) or default
    # Check the size of the numbers before parse_degrees lists the range
    if len(text) > 100 or any(int(n) > MAX_DEGREE for n in re.findall(r'\d+', text)):
        raise BadRequest(f"{name}: degrees must lie between -{MAX_DEGREE} and {MAX_DEGREE}", name)
    try:
        degrees = parse_degrees(text)
    except ValueError as e:
        raise BadRequest(f"Bad {name}: {e}", name) from None
    if len(degrees) > MAX_DEGREES:
        raise BadRequest(f"{name} lists {len(degrees)} degrees; the web app computes at most {MAX_DEGREES}",
                         name)
    return degrees


def parse_grid_vertices(text: str) -> list[list[list[int]]]:
    """Components of a grid diagram from a URL argument: components separated by '|', vertices 'column,row'
    separated by ';', e.g. '0,0;2,0;2,2;0,2|1,1;3,1;3,3;1,3' (or the same list as JSON)."""
    text = text.strip()
    if text.startswith('['):
        try:
            components = json.loads(text)
        except json.JSONDecodeError as e:
            raise BadRequest(f"grid is not valid JSON: {e}", 'grid') from None
        if not (isinstance(components, list) and all(
                isinstance(comp, list) and all(
                    isinstance(v, list) and len(v) == 2 and all(type(x) is int for x in v) for v in comp)
                for comp in components)):
            raise BadRequest("grid as JSON must be a list of components, each a list of [column, row] pairs",
                             'grid')
        return components
    components = []
    for comp in text.split('|'):
        vertices = []
        for v in comp.split(';'):
            if not v.strip():
                continue
            coords = v.split(',')
            if len(coords) != 2:
                raise BadRequest(f"grid vertex {v.strip()!r} must be two numbers 'column,row'",
                                 'grid')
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
                raise BadRequest("give grid or grid_x and grid_o, not both", 'grid', 'grid_x', 'grid_o')
            components = parse_grid_vertices(grid_text)
            if any(not 0 <= x < MAX_GRID_SIZE for comp in components for v in comp for x in v):
                raise BadRequest(f"grid coordinates must lie between 0 and {MAX_GRID_SIZE - 1}", 'grid')
            g = GridDiagram(components)
            return g, f"the grid diagram with vertices {g.components}"
        if grid_x is None or grid_o is None:
            raise BadRequest("give both grid_x and grid_o", 'grid_o' if grid_o is None else 'grid_x')
        X = parse_int_list(grid_x, 'grid_x')
        O = parse_int_list(grid_o, 'grid_o')
        if max(len(X), len(O)) > MAX_GRID_SIZE:
            raise BadRequest(f"the web app takes grids of size at most {MAX_GRID_SIZE}", 'grid_x', 'grid_o')
        return GridDiagram.from_xo(X, O), f"the grid diagram with X = {X} and O = {O}"
    except (ValueError, KeyError, TypeError, IndexError, RuntimeError) as e:
        # BadRequest is a ValueError too
        fields = e.fields if isinstance(e, BadRequest) else [name for name in GRID_ARGS if text_arg(args, name)]
        raise BadRequest(f"Bad grid diagram: {e}", *fields) from None


def copied_crossing_count(n_strands: int, n_crossings: int, n_copy: int) -> int:
    """The number of front crossings of the n_copy-copy of a plat (see PlatDiagram.copy_front_crossings): n_copy^2
    for each crossing, and n_copy (n_copy - 1) / 2 for each cusp."""
    return n_copy ** 2 * n_crossings + n_strands * n_copy * (n_copy - 1) // 2


@dataclass
class LinkRequest:
    """Everything the URL arguments ask for, checked by parse_request. It holds only plain values, so it can be sent
    to the child process that runs compute_results."""
    n_strands: int
    crossings: list[int]
    strands_per_handle: list[int] = field(default_factory=list)
    n_copy: int = 1
    reverse_front: bool = False
    orientation_flips: list[bool] | None = None
    link_note: str | None = None
    # The name of the link, when it was given by name (the link argument or the default)
    link_name: str | None = None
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


def unused_name(name: str) -> BadRequest:
    """Why a link name does not give one link: several have it, only mirrors or the like do, or none does. Then it
    lists the links that have every word of it (has_words)."""
    found = find_names(name)
    same = [item for item in found if item.same]
    if same:
        return BadRequest(f"{len(same)} links here are called {name!r}. Choose one", 'link', choices=same)
    if found and ORIENTATION.search(name):
        return BadRequest(f"No link here is called {name!r}: the names here do not say which orientation a link has. "
                          "These may be it, its mirror, or either with another orientation", 'link', choices=found)
    if found:
        near = 'its mirror' if all(item.mirror for item in found) else 'links that may be its mirror'
        return BadRequest(f"No link here is called {name!r}, only {near}", 'link', choices=found)
    words = name.lower().split()
    matches = [Found(key, entry['note'], same=False, mirror=False) for key, entry in LINK_NAMES.items()
               if words and has_words(words, key, entry['note'])]
    if not matches:
        return BadRequest(f"Unknown link {name!r}. You can give it as a plat or a grid diagram instead", 'link')
    count = '1 link matches' if len(matches) == 1 else f'{len(matches)} links match'
    more = f", such as these {MAX_CHOICES}" if len(matches) > MAX_CHOICES else ''
    return BadRequest(f"Unknown link {name!r}, but {count} it{more}", 'link', choices=matches[:MAX_CHOICES])


def asks_for_integers(args: Mapping[str, str]) -> bool:
    """Whether URL arguments ask for LCH over the integers: lch_signs=true or coeff_mod=0."""
    return parse_flag(args, 'lch_signs') or text_arg(args, 'coeff_mod') == '0'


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
        raise BadRequest(f"Give one diagram: {' or '.join(given)}, not both",
                         *(name for name in ('link', 'n_strands', *GRID_ARGS) if text_arg(args, name)))
    if n_strands_text is None and (crossings_text or handles_text or num_one_handle_text):
        if link is not None:
            raise BadRequest("Give a link by name or a plat (n_strands with crossings), not both", 'link', 'crossings')
        raise BadRequest("crossings and 1-handles need n_strands", 'n_strands')

    link_note = grid_note = link_name = None
    handles: list[int] = []
    if grid is not None:
        grid_note = grid[1]
        try:
            n_strands, crossings, _ = grid[0].to_plat()
        except (ValueError, KeyError, IndexError, RuntimeError) as e:
            raise BadRequest(f"Bad grid diagram: {e}", *(name for name in GRID_ARGS if text_arg(args, name))) from None
    elif n_strands_text is not None:
        n_strands = parse_int(n_strands_text, 'n_strands', 1, MAX_STRANDS)
        crossings = parse_int_list(crossings_text, 'crossings') if crossings_text else []
        handles = parse_int_list(handles_text, 'num_strands_per_handle') if handles_text else []
        if num_one_handle_text is not None:
            num_one_handle = parse_int(num_one_handle_text, 'num_one_handle', 0)
            if num_one_handle != len(handles):
                raise BadRequest(f"num_one_handle is {num_one_handle}, but num_strands_per_handle lists "
                                 f"{counted(len(handles), 'handle')} (num_one_handle can be left out)",
                                 'num_strands_per_handle')
        if any(x <= 0 for x in handles):
            raise BadRequest("All strands per handle must be positive", 'num_strands_per_handle')
        if sum(handles) > n_strands:
            raise BadRequest(f"The 1-handles take {sum(handles)} strands, more than n_strands = {n_strands}",
                             'num_strands_per_handle', 'n_strands')
        if n_strands % 2 and not handles:
            raise BadRequest(f"A plat needs an even number of strands, not {n_strands}", 'n_strands')
        if (n_strands - sum(handles)) % 2:
            raise BadRequest(f"The {counted(n_strands - sum(handles), 'strand')} outside the 1-handles cannot be "
                             f"closed into a plat: n_strands minus the strands through 1-handles must be even",
                             'n_strands')
    else:
        name = entry_called(link or DEFAULT_LINK_KEY)
        if name is None:
            raise unused_name(link or DEFAULT_LINK_KEY)
        entry = LINK_NAMES[name]
        n_strands, crossings = entry['n_strands'], list(entry['front_crossings'])
        link_note = f"{name}: {entry['note']}" if entry['note'] else name
        link_name = name

    if n_strands > MAX_STRANDS:
        raise BadRequest(f"This plat has {n_strands} strands; the web app draws at most {MAX_STRANDS}",
                         'n_strands')
    bad = [c for c in crossings if not 0 <= c <= n_strands - 2]
    if bad:
        raise BadRequest(f"Crossing {bad[0]} is out of range: with {n_strands} strands, crossings are numbered "
                         f"0 to {n_strands - 2}" if n_strands >= 2 else
                         f"Crossing {bad[0]} is out of range: a plat with 1 strand has no crossings", 'crossings')
    if len(crossings) > MAX_CROSSINGS:
        raise BadRequest(f"This plat has {len(crossings)} crossings; the web app takes at most {MAX_CROSSINGS}",
                         'crossings')
    notes = [f"{link} is {link_note} here."] if link and link_name and plain_form(link) != plain_form(link_name) else []
    return LinkRequest(n_strands=n_strands, crossings=crossings, strands_per_handle=handles, link_note=link_note,
                       link_name=link_name, grid_note=grid_note, notes=notes)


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
                             f"most {MAX_STRANDS}", 'n_copy')
        copied = copied_crossing_count(req.n_strands, len(req.crossings), req.n_copy)
        if copied > MAX_CROSSINGS:
            raise BadRequest(f"The {req.n_copy}-copy has {copied} crossings; the web app takes at most "
                             f"{MAX_CROSSINGS}", 'n_copy')
    # mirror is the old name of reverse_front
    req.reverse_front = parse_flag(args, 'reverse_front') or parse_flag(args, 'mirror')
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
    # Without a diagram and a DGA, the RSFT DGA of the default link is computed
    default_rsft = no_diagram_given and not dgas
    # coeff_mod=0 asks for the integers, as in Python: the same as lch_signs=True
    integers = text_arg(args, 'coeff_mod') == '0'
    req.coeff_mod = 2 if integers else int_arg(args, 'coeff_mod', 2, 2, MAX_COEFF_MOD)
    if not is_prime(req.coeff_mod):
        raise BadRequest(f"coeff_mod must be a prime, since augmentations are counted over the field Z/p, not "
                         f"{req.coeff_mod}", 'coeff_mod')
    fill_text = text_arg(args, 'aug_fill_na')
    req.aug_fill_na = None if fill_text is None else parse_int(fill_text, 'aug_fill_na', 0, req.coeff_mod - 1)
    req.lin_only = parse_flag(args, 'lin_only')
    req.spec_poly = parse_flag(args, 'spec_poly')
    req.lch_signs = asks_for_integers(args)
    rsft_algebra = (text_arg(args, 'rsft_algebra') or 'commutative').lower()
    if rsft_algebra not in RSFT_ALGEBRAS:
        raise BadRequest(f"rsft_algebra must be one of {', '.join(RSFT_ALGEBRAS)}, not {rsft_algebra!r}",
                         'rsft_algebra')
    req.rsft_algebra = rsft_algebra
    req.rsft_h1_coefficients = parse_flag(args, 'rsft_h1_coefficients')
    partition_text = text_arg(args, 'rsft_partition')
    if partition_text is not None:
        try:
            req.rsft_partition = [parse_int_list(block, 'rsft_partition') for block in partition_text.split('|')]
        except BadRequest as e:
            raise BadRequest(f"Bad rsft_partition: {e}", 'rsft_partition') from None

    # Rulings
    if parse_flag(args, 'rulings'):
        rhos = parse_int_list(text_arg(args, 'ruling_rho') or DEFAULT_RULING_RHOS, 'ruling_rho')
        if len(rhos) > MAX_RULING_RHOS:
            raise BadRequest(f"ruling_rho lists {len(rhos)} values; the web app computes at most {MAX_RULING_RHOS}",
                             'ruling_rho')
        if any(not 0 <= rho <= MAX_RULING_RHO for rho in rhos):
            raise BadRequest(f"ruling_rho values must lie between 0 and {MAX_RULING_RHO}", 'ruling_rho')
        req.ruling_rhos = sorted(set(rhos))

    # Contact homology and symplectic homology after surgery
    req.simplify = parse_flag(args, 'simplify')
    req.surgery = parse_flag(args, 'surgery_ch')
    if req.surgery:
        req.surgery_max_weight = int_arg(args, 'surgery_max_weight', SURGERY_DEFAULT_MAX_WEIGHT, 1)
        if req.surgery_max_weight > SURGERY_LARGEST_MAX_WEIGHT:
            raise BadRequest(
                f"surgery_max_weight={req.surgery_max_weight} is outside 1 to {SURGERY_LARGEST_MAX_WEIGHT}, the range "
                f"the web app computes. Use the legendrian-surgery command for larger caps.", 'surgery_max_weight')
        req.surgery_degrees = parse_degree_arg(args, 'surgery_degrees', SURGERY_DEFAULT_DEGREES)
    req.sh = parse_flag(args, 'sh')
    if req.sh:
        req.sh_max_weight = int_arg(args, 'sh_max_weight', SH_DEFAULT_MAX_WEIGHT, 1)
        if req.sh_max_weight > SH_LARGEST_MAX_WEIGHT:
            raise BadRequest(
                f"sh_max_weight={req.sh_max_weight} is outside 1 to {SH_LARGEST_MAX_WEIGHT}, the range the web app "
                f"computes. Use the legendrian-surgery command with --sh for larger caps.", 'sh_max_weight')
        req.sh_degrees = parse_degree_arg(args, 'sh_degrees', SH_DEFAULT_DEGREES)
        model = (text_arg(args, 'sh_handle_model') or 'truncation').lower()
        if model not in SH_HANDLE_MODELS:
            raise BadRequest(f"sh_handle_model must be one of {', '.join(SH_HANDLE_MODELS)}, not {model!r}",
                             'sh_handle_model')
        req.sh_handle_model = model
        loop_text = text_arg(args, 'sh_loop_class')
        req.sh_loop_class = tuple(parse_int_list(loop_text, 'sh_loop_class')) if loop_text else None
        req.sh_conjugacy_class = text_arg(args, 'sh_conjugacy_class')
        if req.sh_conjugacy_class is not None and not re.fullmatch(r"[\w\s^-]{1,100}", req.sh_conjugacy_class):
            raise BadRequest("sh_conjugacy_class must be a word in the handle letters, such as u0 or u0 u1^-1",
                             'sh_conjugacy_class')
        if (req.sh_loop_class is not None or req.sh_conjugacy_class is not None) and model != 'laurent':
            raise BadRequest("Loop class and Conjugacy class need the laurent 1-handle model", 'sh_handle_model')
        if req.simplify and model == 'laurent' and req.strands_per_handle:
            req.notes.append('"Cancel pairs of generators first" makes no difference to symplectic homology with the '
                             'laurent model, which always cancels chords itself.')

    # Combinations where one choice rules out another
    if req.lazy_disks:
        # What needs the disks is left out. The form has LCH ticked at first, so this is not an error
        left_out = [name for name, on in (('LCH', req.lch or req.lch_signs), ('RSFT', req.rsft),
                                          ('contact homology after surgery', req.surgery),
                                          ('symplectic homology', req.sh)) if on]
        if left_out:
            req.notes.append(f'Not computed, since "Only draw it" is ticked: {", ".join(left_out)}.')
        req.lch = req.lch_signs = req.rsft = req.surgery = req.sh = default_rsft = False
    req.rsft = req.rsft or default_rsft
    if req.rsft and req.strands_per_handle and not req.lch_signs:
        # PlatDiagram.set_rsft refuses 1-handles; say why here and still compute the rest
        req.notes.append(RSFT_ONE_HANDLES_MESSAGE)
        req.rsft = False
    if req.rsft and not req.lch_signs and req.aug_fill_na is not None and req.aug_fill_na > 1:
        raise BadRequest(f"RSFT is computed over Z/2, so with RSFT unset values can be filled with 0 or 1, not "
                         f"{req.aug_fill_na}", 'aug_fill_na')
    if req.lch_signs:
        left_out = [name for name, on in (('augmentations', 'lch' in dgas), ('RSFT', 'rsft' in dgas),
                                          (f'LCH mod {req.coeff_mod}', req.coeff_mod != 2)) if on]
        if left_out:
            req.notes.append(f"LCH over Z gives only the differentials. Not computed: {', '.join(left_out)}.")
        req.lch = req.rsft = False
    elif req.coeff_mod != 2 and req.lch and req.rsft:
        req.notes.append(f"RSFT is computed over Z/2. The coefficients mod {req.coeff_mod} are only for LCH.")
    req.notes += unused_settings(args, req)
    return req


def unused_settings(args: Mapping[str, str], req: LinkRequest) -> list[str]:
    """A note for each computation that req does not do although args give settings for it, which would otherwise be
    ignored in silence. The settings are named by their labels in the form."""
    lch = req.lch or req.lch_signs
    groups = (
        (lch, 'LCH is not computed', {'coeff_mod': 'Coefficients mod p'}),
        (req.lch or req.rsft, 'no augmentations are computed',
         {'aug_fill_na': 'Fill unset values with', 'lin_only': 'Linearized only'}),
        (req.rsft, 'RSFT is not computed',
         {'spec_poly': 'Spectral sequence polynomials', 'rsft_algebra': 'Algebra', 'rsft_partition': 'Partition',
          'rsft_h1_coefficients': 'H1 coefficients'}),
        (req.ruling_rhos, 'ruling polynomials are not computed', {'ruling_rho': 'Values of rho'}),
        (req.surgery, 'contact homology after surgery is not computed',
         {'surgery_max_weight': 'Weight at most', 'surgery_degrees': 'Degrees'}),
        (req.sh, 'symplectic homology is not computed',
         {'sh_max_weight': 'Weight at most', 'sh_degrees': 'Degrees', 'sh_handle_model': '1-handle model',
          'sh_loop_class': 'Loop class', 'sh_conjugacy_class': 'Conjugacy class'}),
        (req.surgery or req.sh, 'no homology after surgery is computed',
         {'simplify': 'Cancel pairs of generators first'}),
    )
    notes = []
    for computed, reason, labels in groups:
        # A box that is not ticked can still be in a URL, as spec_poly=false
        given = [label for name, label in labels.items()
                 if text_arg(args, name) is not None and getattr(req, name, None) is not False]
        if given and not computed:
            notes.append(f"Not used, since {reason}: {', '.join(given)}.")
    return notes


# --- Naming a request ---

def request_fields(req: LinkRequest) -> dict[str, Any]:
    """Every field of a request that changes what is computed or shown, as plain values (the notes are left out)."""
    fields = asdict(req)
    del fields['notes']
    return fields


def request_key(req: LinkRequest, fingerprint: str = '') -> str:
    """A key for the results of a request: equal requests get equal keys. fingerprint names the version of the code,
    so results saved by older code get other keys and are never shown."""
    text = json.dumps(request_fields(req), sort_keys=True)
    return hashlib.sha256(f"{fingerprint}\n{text}".encode()).hexdigest()[:32]


def diagram_name(req: LinkRequest, longest: int = 40, export: bool = False) -> str:
    """A short name for the diagram of a request: the link's name, 'grid diagram', or the plat's crossings. The exports
    keep their own form for a plat without crossings, which ends at the colon."""
    if req.link_name:
        return req.link_name
    if req.grid_note:
        return 'grid diagram'
    if req.crossings or export:
        text = f"plat {req.n_strands}: {','.join(map(str, req.crossings))}"
    else:
        text = f"plat {req.n_strands}, no crossings"
    if req.strands_per_handle:
        text += f"{'' if req.crossings or export else ','} handles {','.join(map(str, req.strands_per_handle))}"
    return text if len(text) <= longest else text[:longest - 1] + '…'


def reversed_note(req: LinkRequest) -> str:
    """The components that orientation_flips reverses, such as 'knot 1 reversed' or 'knots 0, 1 reversed', else ''."""
    knots = [str(knot) for knot, flip in enumerate(req.orientation_flips or []) if flip]
    return f"knot{'s' if len(knots) > 1 else ''} {', '.join(knots)} reversed" if knots else ''


def changed_options(req: LinkRequest) -> list[str]:
    """The options that change what a request computes and are not at their defaults, as URL arguments such as
    aug_fill_na=1 (the name alone for a switch). Only options that this request uses, and that request_label does not
    name in another way."""
    def comma_list(numbers: Iterable[int]) -> str:
        return ','.join(map(str, numbers))

    switches = [('lin_only', req.lin_only and (req.lch or req.rsft)),
                ('spec_poly', req.spec_poly and (req.lch or req.rsft)),
                ('rsft_h1_coefficients', req.rsft_h1_coefficients and req.rsft),
                ('simplify', req.simplify and (req.surgery or req.sh))]
    options = [name for name, on in switches if on]
    if req.aug_fill_na is not None and (req.lch or req.rsft):
        options.append(f'aug_fill_na={req.aug_fill_na}')
    if req.rsft_partition and req.rsft:
        options.append(f"rsft_partition={'|'.join(map(comma_list, req.rsft_partition))}")
    if req.ruling_rhos and comma_list(req.ruling_rhos) != DEFAULT_RULING_RHOS:
        options.append(f'ruling_rho={comma_list(req.ruling_rhos)}')
    if req.surgery and req.surgery_max_weight != SURGERY_DEFAULT_MAX_WEIGHT:
        options.append(f'surgery_max_weight={req.surgery_max_weight}')
    if req.surgery and req.surgery_degrees != parse_degrees(SURGERY_DEFAULT_DEGREES):
        options.append(f'surgery_degrees={comma_list(req.surgery_degrees)}')
    if req.sh and req.sh_max_weight != SH_DEFAULT_MAX_WEIGHT:
        options.append(f'sh_max_weight={req.sh_max_weight}')
    if req.sh and req.sh_degrees != parse_degrees(SH_DEFAULT_DEGREES):
        options.append(f'sh_degrees={comma_list(req.sh_degrees)}')
    if req.sh and req.sh_loop_class is not None:
        options.append(f'sh_loop_class={comma_list(req.sh_loop_class)}')
    if req.sh and req.sh_conjugacy_class is not None:
        options.append(f'sh_conjugacy_class={req.sh_conjugacy_class}')
    return options


def request_label(req: LinkRequest, export: bool = False) -> str:
    """What a request computes, for menus and lists, such as 'm3_1 · LCH mod 3 · rulings', with the options that are not
    at their defaults (changed_options). The exports keep their own form, without these and the reversed components;
    see also diagram_name."""
    parts = [diagram_name(req, export=export)]
    if req.n_copy > 1:
        parts.append(f"{req.n_copy}-copy")
    if req.reverse_front:
        parts.append('front reversed')
    if not export and (note := reversed_note(req)):
        parts.append(note)
    if req.lazy_disks:
        parts.append('drawing only')
    if req.lch_signs:
        parts.append('LCH signs')
    if req.lch:
        parts.append('LCH' if req.coeff_mod == 2 else f"LCH mod {req.coeff_mod}")
    if req.rsft:
        parts.append('RSFT' if req.rsft_algebra == 'commutative' else f"RSFT {req.rsft_algebra}")
    if req.ruling_rhos:
        parts.append('rulings')
    if req.surgery:
        parts.append('surgery CH')
    if req.sh:
        parts.append('SH' if not req.strands_per_handle else f"SH {req.sh_handle_model}")
    if not export:
        parts += changed_options(req)
    return ' · '.join(parts)


def canonical_args(pairs: Iterable[tuple[str, str]]) -> list[tuple[str, str]]:
    """The URL arguments of a request in a standard form: only the arguments the page reads, without empty ones, in
    the order of KNOWN_ARGS, with every auto_dgas value in one sorted list and a link by its entry's own name. Equal
    forms give equal pages."""
    values: dict[str, str] = {}
    dgas: set[str] = set()
    for name, value in pairs:
        value = value.strip()
        if name not in KNOWN_ARGS or not value:
            continue
        if name == 'auto_dgas':
            dgas.update(part.strip().lower() for part in value.split(',') if part.strip())
        else:
            values[name] = value
    if dgas:
        values['auto_dgas'] = ','.join(sorted(dgas))
    if 'link' in values:
        values['link'] = entry_called(values['link']) or values['link']
    return [(name, values[name]) for name in KNOWN_ARGS if name in values]
