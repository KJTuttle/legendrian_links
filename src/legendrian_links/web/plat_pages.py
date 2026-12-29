"""The two pages of the web app about one plat: its normal rulings (ruling_pages.py) and its linearized homology over
F_p (linearized_pages.py).

The diagram is the plat that build_plat makes from the request, so after n_copy, reverse_front and orientation_flips,
with the Maslov potentials that the code picks. A page has one number: rho for the rulings, and the prime p = coeff_mod
for the linearized homology, which is that of LCH with every t_j = -1 and always about all augmentations. What else a
request computes does not count.

make_page runs in a child process. page_plat makes the diagram without disks and refuses the ones that a page is not
made for, so that nothing starts for them."""
from __future__ import annotations

import hashlib
import json
import re
from collections.abc import Mapping
from dataclasses import dataclass, replace
from typing import Literal

from legendrian_links.linearized_pages import check_diagram, field_text, linearized_homology_page
from legendrian_links.plat_diagram import PlatDiagram
from legendrian_links.ruling_pages import rulings_page
from legendrian_links.rulings import ruling_front_in_r3
from legendrian_links.utils import SweepLimitError
from legendrian_links.web.arguments import BadRequest, LinkRequest, asks_for_integers, request_label, text_arg
from legendrian_links.web.compute import build_plat
from legendrian_links.web.moves import diagram_fields, diagram_of

PageKind = Literal['rulings', 'linearized']
# The limits that are arguments in Python, with the function that takes them
PYTHON_LIMITS = {'max_pairings': 'save_rulings', 'max_augmentations': 'save_linearized_homology'}


@dataclass(frozen=True)
class PageRequest:
    """A checked request for a page. number is rho for the rulings and p for the linearized homology. req can also ask
    for other things, which do not count."""
    kind: PageKind
    req: LinkRequest
    number: int


@dataclass(frozen=True)
class PageOutcome:
    """What make_page returns: the page, or why the link is too large for it, with the name of the limit."""
    page: str = ''
    refusal: str = ''
    limit: str = ''


# --- Reading a request ---

def page_kind(text: str) -> PageKind:
    """The kind of page with this name."""
    match text:
        case 'rulings' | 'linearized':
            return text
    raise BadRequest(f"page must be rulings or linearized, not {text!r}")


def _rho(req: LinkRequest, args: Mapping[str, str]) -> int:
    """The one value of rho that a request for the rulings gives."""
    needs = "This page needs rulings=true and one value of rho, such as ruling_rho=0"
    if not req.ruling_rhos:
        raise BadRequest(f"{needs}. The address does not have rulings=true", 'ruling_rho')
    if text_arg(args, 'ruling_rho') is None:
        raise BadRequest(f"{needs}. The address gives no rho", 'ruling_rho')
    if len(req.ruling_rhos) > 1:
        raise BadRequest(f"{needs}. The address gives {', '.join(map(str, req.ruling_rhos))}", 'ruling_rho')
    return req.ruling_rhos[0]


def _prime(req: LinkRequest, args: Mapping[str, str]) -> int:
    """The prime p of a request for the linearized homology. The arguments are asked for the integers, since
    lazy_disks=true takes them out of the request."""
    if asks_for_integers(args):
        raise BadRequest("This page is about LCH over a field F_p, so coeff_mod has to be a prime. The address asks "
                         "for LCH over the integers (coeff_mod=0 or lch_signs=true)", 'coeff_mod')
    return req.coeff_mod


def page_request(kind: PageKind, req: LinkRequest, args: Mapping[str, str]) -> PageRequest:
    """The request for a page of this kind from URL arguments and their checked request req. BadRequest if they do not
    give the one number that the page has."""
    return PageRequest(kind, req, _rho(req, args) if kind == 'rulings' else _prime(req, args))


def page_plat(page: PageRequest) -> PlatDiagram:
    """The plat of a page, without disks or a DGA. BadRequest for arguments that the library refuses, and for a plat for
    which the page is not defined, with the reason of the library."""
    # The flips as they were given, so that a wrong number of them is noticed
    req = replace(diagram_of(page.req), lazy_disks=True, orientation_flips=page.req.orientation_flips)
    try:
        plat = build_plat(req)
    except BadRequest:
        raise
    except ValueError as e:
        raise BadRequest(f"Bad link arguments: {e}") from None
    try:
        if page.kind == 'rulings':
            ruling_front_in_r3(plat, page.number)
        else:
            check_diagram(plat, page.number)
    except ValueError as e:
        raise BadRequest(str(e)) from None
    return plat


# --- Naming a page ---

def page_name(page: PageRequest) -> str:
    """What a page shows, such as 'linearized homology of m3_1 over F₂', or 'normal rulings of m3_1' with rho. It names
    the diagram as request_label does, without what the request computes."""
    label = request_label(diagram_of(page.req))
    return (f"normal rulings of {label}, ρ = {page.number}" if page.kind == 'rulings' else
            f"linearized homology of {label} over {field_text(page.number)}")


def page_title(page: PageRequest) -> str:
    """The title of a page."""
    name = page_name(page)
    return name[0].upper() + name[1:]


def page_filename(page: PageRequest) -> str:
    """The name of the file of a page: what its title says, in letters, digits, - and _."""
    label = request_label(diagram_of(page.req))
    text = (f"rulings {label} rho {page.number}" if page.kind == 'rulings' else
            f"linearized homology {label} mod {page.number}")
    return re.sub('[^A-Za-z0-9-]+', '_', text).strip('_') + '.html'


def page_key(page: PageRequest, fingerprint: str = '') -> str:
    """A key for a page: its kind, its number and the diagram with its name, which the title has. fingerprint names the
    version of the code."""
    text = json.dumps([page.kind, page.number, diagram_fields(page.req)], sort_keys=True)
    return hashlib.sha256(f"{fingerprint}\n{text}".encode()).hexdigest()[:32]


# --- Making a page ---

def make_page(page: PageRequest) -> PageOutcome:
    """The page of a request that page_plat accepts, or the reason if the link is over one of the limits. It runs in a
    child process. Every other error is one of the code, and is raised."""
    plat, title = page_plat(page), page_title(page)
    try:
        html = (rulings_page(plat, page.number, title=title) if page.kind == 'rulings' else
                linearized_homology_page(plat, page.number, title=title))
    except SweepLimitError as e:
        return PageOutcome(refusal=str(e), limit=e.limit)
    return PageOutcome(page=html)
