"""The search of the web app for moves between two knots, which can show that they are the same Legendrian knot.

It asks compare_legendrian_knots (grid_equivalence.py), which looks for exchange moves and for stabilizations and
destabilizations of type I between the grids of two knots. Such moves show that the knots are the same (Dynnikov and
Shastin, arXiv:1810.06460v4, Theorem 4.1).

Orientations. The pages of the web app compare knots without their orientations, but compare_legendrian_knots compares
oriented ones. So the second knot is tried as it is drawn, that is with the orientation that the PlatDiagram of its
request has, and with that orientation reversed. (reverse_front is something else: it turns the front around and keeps
the Legendrian knot.) A try is made only if tb and rot of the second knot, in that orientation, are those of the first
one, since otherwise the oriented knots are different.

The answers:

- 'same': moves were found in one of the tries, and check_certificate has checked them.
- 'different', for one of two reasons (Difference), and then no try is made:
  - tb or |rot| differ. Reversing a knot keeps tb and changes the sign of rot, so then the knots differ in both
    orientations.
  - The Alexander polynomials differ. The polynomial depends only on the smooth knot without its orientation (see
    compute._invariant_entries), and a Legendrian isotopy is a smooth isotopy. So then the knots differ in both
    orientations, even as smooth knots. Equal polynomials show nothing, and neither does a polynomial that was not
    computed, as for a grid of a size above compute.MAX_ALEXANDER_GRID.
  Theorem 4.2 of the paper can also tell knots apart, but only if the orientation-preserving symmetry group of the knot
  is trivial. Nobody has said so here, so trivial_symmetry is never set.
- 'undecided': everything else. It says nothing about the knots, which can be the same or different."""
from __future__ import annotations

import hashlib
import json
from collections.abc import Collection
from dataclasses import asdict, dataclass, replace
from enum import Enum
from typing import Any, Literal, NamedTuple

from legendrian_links.grid_equivalence import Reason, check_certificate, compare_legendrian_knots
from legendrian_links.move_steps import steps_page
from legendrian_links.plat_diagram import PlatDiagram
from legendrian_links.web.arguments import BadRequest, LinkRequest, counted, request_label
from legendrian_links.web.compute import build_plat, get_alexander_context


class Round(NamedTuple):
    """The limits of one round of the search, as arguments of compare_legendrian_knots."""
    find_steps: int
    max_grids: int


# Each round tries the second knot as drawn, then reversed. The first 'same' ends the search
ROUNDS = (Round(0, 20_000), Round(1, 20_000), Round(0, 100_000))
# What the Python code on the page goes on with
LARGER_ROUND = Round(2, 1_000_000)
# Why a search is undecided: the first of these that some try gave
REASONS = (Reason.SYMMETRY_NOT_STATED, Reason.LIMIT_REACHED, Reason.NO_LINK)


class Difference(Enum):
    """Why two knots are different."""
    CLASSICAL_INVARIANTS = 'tb or |rot| differ'
    ALEXANDER_POLYNOMIAL = 'the Alexander polynomials differ, so the knots are different even as smooth knots'


class Try(NamedTuple):
    """One call of compare_legendrian_knots: its round, counted from 1, whether the second knot was reversed, and the
    answer."""
    round: int
    reversed: bool
    answer: str


@dataclass(frozen=True)
class MovesResult:
    """The answer of a search, in plain values, which can be sent between processes and saved."""
    answer: Literal['same', 'undecided', 'different']
    # (tb, rot) of the two knots as they are drawn
    first: tuple[int, int]
    second: tuple[int, int]
    tries: tuple[Try, ...] = ()
    # Whether the second knot is the first one after its orientation is reversed. None without a 'same'
    reversed: bool | None = None
    # The name of a Reason for 'undecided', and of a Difference for 'different'
    reason: str = ''
    # The values of the two knots that differ, as text, for a Difference other than CLASSICAL_INVARIANTS, whose values
    # are in first and second. Empty in every other case
    values: tuple[str, ...] = ()
    # The page of steps (move_steps.steps_page), for 'same'
    page: str = ''

    def data(self) -> dict[str, Any]:
        """Everything but the page, as plain values for JSON. from_data reads it."""
        fields = asdict(self)
        del fields['page']
        return fields

    @classmethod
    def from_data(cls, data: dict[str, Any], page: str) -> MovesResult:
        """The result whose data() is data, also after it was written as JSON and read again."""
        first, second = ((int(tb), int(rot)) for tb, rot in (data['first'], data['second']))
        return cls(**{**data, 'first': first, 'second': second, 'tries': tuple(Try(*item) for item in data['tries']),
                      'values': tuple(data['values']), 'page': page})


# --- The two knots ---

def diagram_of(req: LinkRequest) -> LinkRequest:
    """The diagram of a request with its name, without what the request computes. Flips that change nothing are left
    out."""
    flips = req.orientation_flips
    return LinkRequest(n_strands=req.n_strands, crossings=list(req.crossings),
                       strands_per_handle=list(req.strands_per_handle), n_copy=req.n_copy,
                       reverse_front=req.reverse_front, orientation_flips=flips if flips and any(flips) else None,
                       link_name=req.link_name, grid_note=req.grid_note)


def diagram_fields(req: LinkRequest) -> dict[str, Any]:
    """The diagram of a request as plain values for a key, with its name, which the pages have in their titles."""
    diagram = diagram_of(req)
    return {**asdict(diagram), 'grid_note': None, 'label': request_label(diagram)}


def is_flipped(req: LinkRequest) -> bool:
    """Whether the request of a knot reverses the orientation that the code picks."""
    return any(req.orientation_flips or [])


def knot_of(req: LinkRequest, which: str, reverse: bool = False) -> PlatDiagram:
    """The plat of a request, for the search: a knot in R^3, oriented as it is drawn or the other way. Raises
    BadRequest for a link with several components and a plat with 1-handles. which names the knot in the message."""
    plat = build_plat(replace(req, lazy_disks=True, lch=False, rsft=False, lch_signs=False))
    if req.strands_per_handle:
        raise BadRequest(f"The search for moves is for knots in R³, and the {which} diagram has "
                         f"{counted(len(req.strands_per_handle), '1-handle')}")
    if len(plat.knots) != 1:
        raise BadRequest(f"The search for moves is for knots in R³, and the {which} link has "
                         f"{len(plat.knots)} components")
    return build_plat(replace(diagram_of(req), lazy_disks=True, orientation_flips=[not is_flipped(req)])
                      ) if reverse else plat


def tb_and_rot(knot: PlatDiagram) -> tuple[int, int]:
    """tb and rot of a knot, with the orientation it has."""
    component, = knot.knots
    return int(component['tb']), int(component['rot'])


def pair_label(*requests: LinkRequest) -> str:
    """The names of the diagrams, without what the requests compute."""
    return ' and '.join(request_label(diagram_of(req)) for req in requests)


def pair_key(first: LinkRequest, second: LinkRequest, fingerprint: str = '') -> str:
    """A key for the search between two knots: the diagrams count, and their names, which the page of steps has in its
    title. What the requests compute does not count. fingerprint names the version of the code."""
    text = json.dumps(['moves', diagram_fields(first), diagram_fields(second)], sort_keys=True)
    return hashlib.sha256(f"{fingerprint}\n{text}".encode()).hexdigest()[:32]


# --- The search ---

def undecided_reason(reasons: Collection[Reason]) -> Reason:
    """Why a search with these reasons of its tries is undecided: the first of REASONS among them."""
    return next(reason for reason in REASONS if reason in reasons)


def differing_polynomials(first: PlatDiagram, second: PlatDiagram) -> tuple[str, str] | None:
    """The Alexander polynomials of two knots as text if they differ. None if they are equal or if one of them was not
    computed: neither shows anything about the knots."""
    a, b = (get_alexander_context(knot)['polynomial'] for knot in (first, second))
    return None if a is None or b is None or a == b else (a, b)


def steps_title(first: LinkRequest, second: LinkRequest, reverse: bool) -> str:
    """The title of the page of steps."""
    return f"The same Legendrian knot: {pair_label(first, second)}{', with its orientation reversed' * reverse}"


def search_moves(pair: tuple[LinkRequest, LinkRequest]) -> MovesResult:
    """Look for moves between two knots, by the rules at the top of this file. It runs in a child process.

    Raises BadRequest for diagrams that are not knots in R^3, and RuntimeError if moves were found but do not pass
    check_certificate, or if a try gives 'different', although tb and rot agree and trivial_symmetry is not set."""
    first, second = pair
    knot = knot_of(first, 'first')
    others = {reverse: knot_of(second, 'second', reverse) for reverse in (False, True)}
    invariants = tb_and_rot(knot)
    other_drawn = others[False]
    drawn = tb_and_rot(other_drawn)
    others = {reverse: other for reverse, other in others.items() if tb_and_rot(other) == invariants}
    if not others:
        return MovesResult('different', invariants, drawn, reason=Difference.CLASSICAL_INVARIANTS.name)
    polynomials = differing_polynomials(knot, other_drawn)
    if polynomials is not None:
        return MovesResult('different', invariants, drawn, reason=Difference.ALEXANDER_POLYNOMIAL.name,
                           values=polynomials)
    tries: list[Try] = []
    reasons: set[Reason] = set()
    for number, limits in enumerate(ROUNDS, start=1):
        for reverse, other in others.items():
            comparison = compare_legendrian_knots(knot, other, find_steps=limits.find_steps,
                                                  max_grids=limits.max_grids)
            tries.append(Try(number, reverse, comparison.answer))
            if comparison.answer == 'same':
                if not check_certificate(knot, other, comparison):
                    raise RuntimeError('The moves that the search found did not pass the check')
                page = steps_page(knot, other, comparison, title=steps_title(first, second, reverse))
                return MovesResult('same', invariants, drawn, tuple(tries), reversed=reverse, page=page)
            if comparison.answer != 'undecided':
                raise RuntimeError(f"Unexpected answer {comparison.answer!r} for knots with the same tb and rot")
            reasons.add(comparison.reason)
    return MovesResult('undecided', invariants, drawn, tuple(tries), reason=undecided_reason(reasons).name)


# --- Python code that goes on with the search ---

def _plat_code(req: LinkRequest, flip: bool) -> str:
    """Python code for the knot of a request, without disks or DGAs."""
    args = [f"n_strands={req.n_strands}", f"front_crossings={req.crossings}"]
    if req.reverse_front:
        args.append("reverse_front=True")
    if flip:
        args.append("orientation_flips=[True]")
    return f"ll.PlatDiagram({', '.join([*args, 'lazy_disks=True', 'lazy_lch=True', 'lazy_rsft=True'])})"


def search_code(first: LinkRequest, second: LinkRequest, result: MovesResult) -> str:
    """Python code for a larger search between the two knots of an 'undecided', with the second one in the first
    orientation that the search tried."""
    flip = is_flipped(second) != result.tries[0].reversed
    return '\n'.join([
        "import legendrian_links as ll",
        "from legendrian_links.grid_equivalence import compare_legendrian_knots",
        "",
        f"first = {_plat_code(first, is_flipped(first))}",
        f"second = {_plat_code(second, flip)}",
        "# This can take long",
        f"comparison = compare_legendrian_knots(first, second, find_steps={LARGER_ROUND.find_steps}, "
        f"max_grids={LARGER_ROUND.max_grids:_})",
        "print(comparison.answer, comparison.reason)",
        ""])
