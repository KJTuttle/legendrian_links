"""The three pages of the web app about one plat: its normal rulings (ruling_pages.py), its linearized homology over F_p
(linearized_pages.py), and the test whether its positive transverse pushoff is a transverse stabilization
(transverse.decide_stabilization).

The diagram is the plat that build_plat makes from the request, so after n_copy, reverse_front and orientation_flips,
with the Maslov potentials that the code picks. A page has one number: rho for the rulings, the prime p = coeff_mod for
the linearized homology, which is that of LCH with every t_j = -1 and always about all augmentations, and for the test
the orientation, 1 with orientation_flips=true and 0 otherwise. What else a request computes does not count.

The first two are complete pages (pages.py), or a refusal if the link is too large. The test has an answer, 'yes', 'no'
or 'undecided', which the app shows, and only a 'yes' has a complete page too: its steps (move_steps.py).

make_page runs in a child process. page_plat makes the diagram without disks and refuses the ones that a page is not
made for, so that nothing starts for them."""
from __future__ import annotations

import hashlib
import json
import re
from collections.abc import Mapping
from dataclasses import dataclass, field, replace
from typing import Any, Literal

from legendrian_links.linearized_pages import check_diagram, field_text, linearized_homology_page
from legendrian_links.move_steps import stabilization_page
from legendrian_links.plat_diagram import PlatDiagram
from legendrian_links.ruling_pages import rulings_page
from legendrian_links.rulings import ruling_front_in_r3
from legendrian_links.transverse import Braid, decide_stabilization
from legendrian_links.utils import SweepLimitError
from legendrian_links.web.arguments import BadRequest, LinkRequest, asks_for_integers, request_label, text_arg
from legendrian_links.web.compute import build_plat, no_pushoff_braid
from legendrian_links.web.moves import diagram_fields, diagram_of, is_flipped, tb_and_rot

PageKind = Literal['rulings', 'linearized', 'stabilization']
# The limits that are arguments in Python, with the function that takes them
PYTHON_LIMITS = {'max_pairings': 'save_rulings', 'max_augmentations': 'save_linearized_homology'}
# How many augmentation numbers decide_stabilization tries with its default primes 3 and 5: one for each lam from 1 to
# p - 1 and each mu from 1 to p - 2
N_STABILIZATION_NUMBERS = sum((p - 1) * (p - 2) for p in (3, 5))


@dataclass(frozen=True)
class PageRequest:
    """A checked request for a page. number is rho for the rulings, p for the linearized homology, and for the test of
    the pushoff 1 if orientation_flips reverses the knot, else 0. req can also ask for other things, which do not
    count."""
    kind: PageKind
    req: LinkRequest
    number: int


@dataclass(frozen=True)
class PageOutcome:
    """What make_page returns: the page, or why the link is too large for it, with the name of the limit. For the test
    of the pushoff it is the answer (stabilization_answer), with the page of its steps for a 'yes' and no page
    otherwise."""
    page: str = ''
    refusal: str = ''
    limit: str = ''
    answer: dict[str, Any] = field(default_factory=dict)


# --- Reading a request ---

def page_kind(text: str) -> PageKind:
    """The kind of page about one plat with this name. page=transverse, about two knots, is read before (app.py)."""
    match text:
        case 'rulings' | 'linearized' | 'stabilization':
            return text
    raise BadRequest(f"page must be rulings, linearized or stabilization, or transverse with a and b, not {text!r}")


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
    match kind:
        case 'rulings':
            number = _rho(req, args)
        case 'linearized':
            number = _prime(req, args)
        case 'stabilization':
            number = int(is_flipped(req))
    return PageRequest(kind, req, number)


def page_plat(page: PageRequest) -> PlatDiagram:
    """The plat of a page, without disks or a DGA. BadRequest for arguments that the library refuses, and for a plat for
    which the page is not defined, with the reason of the library, or of no_pushoff_braid for the test of the
    pushoff."""
    # The flips as they were given, so that a wrong number of them is noticed
    req = replace(diagram_of(page.req), lazy_disks=True, orientation_flips=page.req.orientation_flips)
    try:
        plat = build_plat(req)
    except BadRequest:
        raise
    except ValueError as e:
        raise BadRequest(f"Bad link arguments: {e}") from None
    if page.kind == 'stabilization':
        if (reason := no_pushoff_braid(plat)) is not None:
            raise BadRequest(reason)
        return plat
    try:
        if page.kind == 'rulings':
            ruling_front_in_r3(plat, page.number)
        else:
            check_diagram(plat, page.number)
    except ValueError as e:
        raise BadRequest(str(e)) from None
    return plat


# --- Naming a page ---

def knot_label(page: PageRequest) -> str:
    """The name of the diagram of a test of the pushoff, without its orientation."""
    return request_label(replace(diagram_of(page.req), orientation_flips=None))


def orientation_text(page: PageRequest) -> str:
    """The orientation that a test of the pushoff is about. It does not say 'as drawn' or 'reversed', since the results
    pages of both orientations lead to the same test, one of them from each of these two rows."""
    return ('with the other orientation (orientation_flips=true)' if page.number else
            'with the orientation that the app picks')


def page_name(page: PageRequest) -> str:
    """What a page shows, such as 'linearized homology of m3_1 over F₂', or 'normal rulings of m3_1' with rho. It names
    the diagram as request_label does, without what the request computes. The test of the pushoff names the orientation
    in words of its own (orientation_text)."""
    label = request_label(diagram_of(page.req))
    match page.kind:
        case 'rulings':
            return f"normal rulings of {label}, ρ = {page.number}"
        case 'linearized':
            return f"linearized homology of {label} over {field_text(page.number)}"
        case 'stabilization':
            return f"transverse stabilization test of {knot_label(page)}, {orientation_text(page)}"


def page_title(page: PageRequest) -> str:
    """The title of a page."""
    name = page_name(page)
    return name[0].upper() + name[1:]


def page_filename(page: PageRequest) -> str:
    """The name of the file of a page: what its title says, in letters, digits, - and _."""
    label = request_label(diagram_of(page.req))
    match page.kind:
        case 'rulings':
            text = f"rulings {label} rho {page.number}"
        case 'linearized':
            text = f"linearized homology {label} mod {page.number}"
        case 'stabilization':
            text = f"transverse stabilization {knot_label(page)}{' other orientation' if page.number else ''}"
    return re.sub('[^A-Za-z0-9-]+', '_', text).strip('_') + '.html'


def page_key(page: PageRequest, fingerprint: str = '') -> str:
    """A key for a page: its kind, its number and the diagram with its name, which the title has. fingerprint names the
    version of the code."""
    text = json.dumps([page.kind, page.number, diagram_fields(page.req)], sort_keys=True)
    return hashlib.sha256(f"{fingerprint}\n{text}".encode()).hexdigest()[:32]


# --- Making a page ---

def braid_data(braid: Braid) -> dict[str, Any]:
    """A braid as plain values, with the self-linking number of its closure."""
    return {'n_strands': braid.n_strands, 'word': list(braid.word), 'self_linking': braid.self_linking}


def stabilization_outcome(plat: PlatDiagram, title: str) -> PageOutcome:
    """The answer of decide_stabilization with its defaults for the pushoff of the oriented knot of a plat, as plain
    values: tb and rot of the knot, the shortened braid of its pushoff, the verdict, and what it rests on. That is the
    smaller braid B for 'yes', the place and the augmentation number for 'no', and for 'undecided' how many numbers were
    left out. A 'yes' has the page of its steps."""
    result = decide_stabilization(plat)
    tb, rot = tb_and_rot(plat)
    answer = {'verdict': result.verdict, 'tb': tb, 'rot': rot, 'braid': braid_data(result.braid),
              'smaller': braid_data(result.smaller) if result.smaller is not None else None,
              'p': result.p, 'lam': result.lam, 'mu': result.mu, 'number': result.number,
              'left_out': len(result.left_out)}
    return PageOutcome(page=stabilization_page(plat, result, title=title) if result.verdict == 'yes' else '',
                       answer=answer)


def make_page(page: PageRequest) -> PageOutcome:
    """The page of a request that page_plat accepts, or the reason if the link is over one of the limits, or the answer
    of the test of the pushoff. It runs in a child process. Every other error is one of the code, and is raised."""
    plat, title = page_plat(page), page_title(page)
    if page.kind == 'stabilization':
        return stabilization_outcome(plat, title)
    try:
        html = (rulings_page(plat, page.number, title=title) if page.kind == 'rulings' else
                linearized_homology_page(plat, page.number, title=title))
    except SweepLimitError as e:
        return PageOutcome(refusal=str(e), limit=e.limit)
    return PageOutcome(page=html)
