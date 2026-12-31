"""The comparison of the web app between the positive transverse pushoffs of two Legendrian knots.

Orientations. Each knot has the orientation that orientation_flips in its own URL arguments gives, and an answer is
about these two orientations only. Two knots have four choices of orientations, and the answers can all be different.
Reversing a knot keeps tb and changes the sign of rot, so it changes the self-linking number sl = tb - rot of the
pushoff (Etnyre, arXiv:math/0306256v2, Lemma 2.22) if rot is not 0.

compare_pushoffs gives the answer. The first of these steps that decides ends it:

1. The self-linking numbers differ: 'different'.
2. The Alexander polynomials differ: 'different', since transversely isotopic knots are isotopic as smooth knots.
   transverse.compare_transverse_knots does not test this. Equal polynomials show nothing.
3. transverse.compare_transverse_knots decides the rest, with its defaults.

What the answers show:

- 'same': the pushoffs are transversely isotopic. Then the oriented Legendrian knots become Legendrian isotopic after
  enough negative stabilizations of both (Ng and Thurston, arXiv:0812.3665v2, p. 6). They need not be Legendrian
  isotopic themselves.
- 'different': the pushoffs are not transversely isotopic. The pushoffs of Legendrian isotopic knots are, so the
  Legendrian knots with these orientations are not Legendrian isotopic. What this shows about the smooth knots depends
  on the reason. Different Alexander polynomials belong to different smooth knots, in every orientation. For
  NEGATIVE_FLYPE the smooth knots are the same, and for KNOT_TYPES they are different as oriented knots, but can be the
  same without orientations (Birman and Menasco, arXiv:0802.1072v2, Theorems 1 and 3). SELF_LINKING and
  AUGMENTATION_NUMBER (Ng, arXiv:1010.0451v2, Proposition 5.5) show nothing about them.
- 'undecided': nothing. The pushoffs can be the same or different.

compare_pushoffs runs in a child process. pushoff_side makes the diagram without disks and refuses the ones that have no
braid of a pushoff, so that nothing starts for them."""
from __future__ import annotations

import hashlib
import json
import re
from collections.abc import Sequence
from dataclasses import asdict, dataclass, replace
from typing import Any, Literal

from legendrian_links.move_steps import steps_page
from legendrian_links.plat_diagram import PlatDiagram
from legendrian_links.transverse import (
    Braid,
    TransverseComparison,
    TransverseReason,
    compare_transverse_knots,
    transverse_pushoff,
)
from legendrian_links.web.arguments import BadRequest, LinkRequest
from legendrian_links.web.compute import build_plat, no_pushoff_braid
from legendrian_links.web.moves import diagram_fields, diagram_of, differing_polynomials, is_flipped, tb_and_rot
from legendrian_links.web.plat_pages import PageRequest, braid_data, knot_label, orientation_text, page_plat

# How many augmentation numbers compare_transverse_knots compares with its default primes 2 and 3: one for each lam and
# each mu from 1 to p - 1
N_COMPARISON_NUMBERS = sum((p - 1) ** 2 for p in (2, 3))
# The reason of step 2, beside those of TransverseReason
ALEXANDER_POLYNOMIAL = 'ALEXANDER_POLYNOMIAL'
# The answers whose moves steps_page shows
REASONS_WITH_STEPS = (TransverseReason.CONJUGATE_BRAIDS, TransverseReason.BRAID_MOVES, TransverseReason.NEGATIVE_FLYPE)


# --- The two knots ---

@dataclass(frozen=True)
class PushoffSide:
    """One of the two knots with its orientation: its plat without disks, its name without the orientation, the
    orientation in words, and tb and rot."""
    plat: PlatDiagram
    label: str
    orientation: str
    tb: int
    rot: int

    @property
    def self_linking(self) -> int:
        """The self-linking number of the positive transverse pushoff."""
        return self.tb - self.rot


def side_page(req: LinkRequest) -> PageRequest:
    """The request for the test of the pushoff of the same oriented knot, whose names and checks count here too."""
    return PageRequest('stabilization', req, int(is_flipped(req)))


def no_side_reason(req: LinkRequest) -> str | None:
    """Why the diagram of a request has no braid of a transverse pushoff here, or None: the reason of no_pushoff_braid.
    The flips are left out, since their number can be wrong for a link with several components, and the reason does not
    depend on them."""
    try:
        plat = build_plat(replace(diagram_of(req), lazy_disks=True, orientation_flips=None))
    except BadRequest:
        raise
    except ValueError as e:
        raise BadRequest(f"Bad link arguments: {e}") from None
    return no_pushoff_braid(plat)


def pushoff_side(req: LinkRequest) -> PushoffSide:
    """The knot of a request with its orientation. BadRequest for a diagram that no_side_reason refuses, for one that
    the library refuses, and for a wrong number of flips."""
    if (reason := no_side_reason(req)) is not None:
        raise BadRequest(reason)
    page = side_page(req)
    plat = page_plat(page)
    tb, rot = tb_and_rot(plat)
    return PushoffSide(plat, knot_label(page), orientation_text(page), tb, rot)


def pushoff_pair_name(pair: Sequence[LinkRequest]) -> str:
    """The names of the two knots with their orientations."""
    return ', and '.join(f"{knot_label(page)}, {orientation_text(page)}" for page in map(side_page, pair))


def pushoff_pair_key(pair: Sequence[LinkRequest], fingerprint: str = '') -> str:
    """A key for the comparison: the two diagrams in their order, each with its orientation and its name, which the page
    of steps has in its title. What the requests compute does not count. fingerprint names the version of the code."""
    text = json.dumps(['transverse', *map(diagram_fields, pair)], sort_keys=True)
    return hashlib.sha256(f"{fingerprint}\n{text}".encode()).hexdigest()[:32]


def steps_title(pair: Sequence[LinkRequest], verdict: str) -> str:
    """The title of the page of steps, for the verdict 'same' or 'different'."""
    kind = 'The same transverse pushoff' if verdict == 'same' else 'Different transverse pushoffs'
    return f"{kind}: {pushoff_pair_name(pair)}"


def steps_filename(pair: Sequence[LinkRequest]) -> str:
    """The name of the file of steps: both names with their orientations, in letters, digits, - and _."""
    names = [f"{knot_label(page)}{' other orientation' if page.number else ''}" for page in map(side_page, pair)]
    return re.sub('[^A-Za-z0-9-]+', '_', f"transverse pushoffs {' and '.join(names)}").strip('_') + '.html'


# --- The comparison ---

@dataclass(frozen=True)
class PushoffComparison:
    """The answer of a comparison and what it rests on, in plain values, which can be sent between processes and
    saved."""
    verdict: Literal['same', 'different', 'undecided']
    # The name of a TransverseReason, or ALEXANDER_POLYNOMIAL
    reason: str
    # The shortened braids of the two pushoffs (plat_pages.braid_data)
    braids: tuple[dict[str, Any], dict[str, Any]]
    # The Alexander polynomials as text, for ALEXANDER_POLYNOMIAL
    polynomials: tuple[str, str] | None = None
    # (p, lam, mu) and the augmentation numbers of the two pushoffs there, for AUGMENTATION_NUMBER
    place: tuple[int, int, int] | None = None
    numbers: tuple[int, int] | None = None
    # (u, v, w, e) for NEGATIVE_FLYPE: the first braid is conjugate to s1^u s2^v s1^w s2^e, and the second one to
    # s1^w s2^v s1^u s2^e (transverse.Flype)
    flype: tuple[int, int, int, int] | None = None
    # How many of the N_COMPARISON_NUMBERS augmentation numbers needed too many steps, before the end
    left_out: int = 0
    # The page of steps (move_steps.steps_page), for REASONS_WITH_STEPS
    page: str = ''

    def data(self) -> dict[str, Any]:
        """Everything but the page, as plain values for JSON. from_data reads it."""
        fields = asdict(self)
        del fields['page']
        return fields

    @classmethod
    def from_data(cls, data: dict[str, Any], page: str) -> PushoffComparison:
        """The comparison whose data() is data, also after it was written as JSON and read again."""
        values: dict[str, Any] = {name: tuple(value) if isinstance(value, list) else value
                                  for name, value in data.items()}
        return cls(**values, page=page)


def pushoff_braid(side: PushoffSide) -> Braid:
    """The braid of transverse_pushoff for the pushoff of a knot, not shortened. RuntimeError if the self-linking number
    of its closure is not tb - rot."""
    braid = transverse_pushoff(side.plat)
    if braid.self_linking != side.self_linking:
        raise RuntimeError(f"The braid of the pushoff has sl = {braid.self_linking}, but tb - rot = "
                           f"{side.self_linking}")
    return braid


def flype_exponents(result: TransverseComparison) -> tuple[int, int, int, int] | None:
    """(u, v, w, e) of the negative flype that a comparison rests on, or None."""
    if result.reason is not TransverseReason.NEGATIVE_FLYPE:
        return None
    if result.three_braids is None or result.three_braids.flype is None:
        raise RuntimeError('The answer rests on a negative flype but does not name it')
    u, v, w, e = result.three_braids.flype.form
    return u, v, w, e


def compare_pushoffs(pair: tuple[LinkRequest, LinkRequest]) -> PushoffComparison:
    """Compare the positive transverse pushoffs of two oriented knots, by the steps at the top of this file. Both braids
    are part of every answer.

    Raises BadRequest for diagrams that pushoff_side refuses. Every other error is one of the code."""
    first, second = map(pushoff_side, pair)
    pushoffs = pushoff_braid(first), pushoff_braid(second)
    braids = braid_data(pushoffs[0].shortened()), braid_data(pushoffs[1].shortened())
    if first.self_linking != second.self_linking:
        return PushoffComparison('different', TransverseReason.SELF_LINKING.name, braids)
    polynomials = differing_polynomials(first.plat, second.plat)
    if polynomials is not None:
        return PushoffComparison('different', ALEXANDER_POLYNOMIAL, braids, polynomials=polynomials)
    result = compare_transverse_knots(*pushoffs)
    place = None if result.p is None or result.lam is None or result.mu is None else (result.p, result.lam, result.mu)
    page = ''
    if result.reason in REASONS_WITH_STEPS:
        page = steps_page(first.plat, second.plat, result, title=steps_title(pair, result.verdict))
    return PushoffComparison(result.verdict, result.reason.name, braids, place=place, numbers=result.numbers,
                             flype=flype_exponents(result), left_out=len(result.left_out), page=page)
