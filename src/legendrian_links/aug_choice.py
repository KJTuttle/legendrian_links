"""Decides from the normal rulings of a front, before any search, how to find the augmentations of its LCH DGA.

The rulings of a front (rulings.py) usually take milliseconds, and they say two things about its augmentations:

- None. A front with no rho-graded normal ruling has no rho-graded augmentation to any field, for any units t_j
  (Leverson, arXiv:1510.06071v1, Theorem 1.1 for links in R^3; with 1-handles Theorem 1.3 of the published version,
  Pacific J. Math. 288 (2017), 381-423, for the graded rulings of its Definition 2.14, which are those of rulings.py;
  see rulings._graded_end_pairing). The converse can fail at a fixed choice of the t_j, so a ruling proves nothing about
  t_j = -1 for a link.
- How many. For a plat in R^3 the rulings give the number of augmentations over all units t_j together
  (rulings.augmentations_over_units), an upper bound at each choice of units.

With aug_method='solver' (PlatDiagram.set_lch) only the first is used: without a ruling there is no search. With 'auto'
the second chooses between the sweep of the front (aug_sweep.py), which lists every augmentation, and the solver, whose
compressed solutions can stand for far more of them than a list can hold.

Both are about the LCH DGA over a field, so nothing here is used for the PDA or for a coeff_mod that is not a prime.
"""
from __future__ import annotations

from collections.abc import Sequence
from dataclasses import dataclass
from functools import cached_property
from typing import TYPE_CHECKING, Any, NamedTuple

import sympy

from . import utils
from .rulings import RulingFront, augmentations_over_units, has_ruling, ruling_front
from .utils import SweepLimitError

if TYPE_CHECKING:
    from .algebra.aug_table import AugTable
    from .aug_sweep import SweepSource
    from .plat_diagram import PlatDiagram

LOG = utils.get_logger(__name__)

# 'auto' uses the sweep for at most this many augmentations. This is the size of the expanded list, in which each right
# cusp that is free for grading_mod 1 takes all p values, and not the number of rows of the sweep's table, which is
# smaller by the factor p^(number of right cusps). So 'auto' never expands a longer list from the sweep.
MAX_LISTED = 1_000_000

# The most pairings of the strands that the sweeps of rulings keep for one front, over all crossings and, with
# 1-handles, over all starting pairings. It bounds the time of the check to about half a second. The number of pairings
# grows quickly with the number of strands: the 3-copy of the trefoil (12 strands) has 10,131 and the 4-copy 865,158.
MAX_PAIRINGS = 100_000


class AugBound(NamedTuple):
    """What the rulings say about the number of augmentations at any one choice of units t_j."""
    number: int | None      # an upper bound, 0 when there is none, or None when the rulings give no bound
    reason: str             # the same in words, for the log


@dataclass(frozen=True)
class FrontBound:
    """The AugBound of a front over F_p. The rulings are swept once, when the bound is first read, and all the DGAs of
    a diagram, one for each choice of units, share this object."""
    front: RulingFront
    p: int

    @cached_property
    def bound(self) -> AugBound:
        """The bound, for all units t_j."""
        try:
            if self.front.strands_per_handle:
                if has_ruling(self.front, MAX_PAIRINGS):
                    return AugBound(None, "with 1-handles the rulings do not bound the number of augmentations")
                number = 0
            else:
                number = augmentations_over_units(self.front, self.p, MAX_PAIRINGS).number
        except SweepLimitError:
            return AugBound(None, f"the front has more than {MAX_PAIRINGS} pairings, so its rulings were not counted")
        if number == 0:
            return AugBound(0, "the front has no graded normal ruling")
        return AugBound(number, f"the rulings give {number} augmentations over all units t_j")


@dataclass(frozen=True)
class RulingShortcut:
    """What an LCH DGA asks before its solver searches (algebra.DGA with aug_shortcut). It holds numbers and names only,
    no diagram.

    :param front_bound: None when the rulings say nothing (see no_bound)
    :param auto: whether to choose between the sweep and the solver (aug_method='auto')
    :param source: the sweep at the units of the DGA; None when it was refused, and without auto
    :param no_bound: why there is no front_bound
    :param refusal: why there is no source
    """
    front_bound: FrontBound | None
    auto: bool = False
    source: SweepSource | None = None
    no_bound: str = ''
    refusal: str = ''

    def __call__(self) -> AugTable | list[dict[Any, Any]] | None:
        """No augmentations as the empty list that the solver would give, or the table of the sweep, or None to let the
        solver search. Logs what was chosen and why."""
        number, reason = self.front_bound.bound if self.front_bound else (None, self.no_bound)
        if number == 0:
            LOG.info(f"No search for augmentations, there are none: {reason}")
            return []
        if not self.auto:
            return None
        if number is None or number > MAX_LISTED:
            limit = "" if number is None else f", more than {MAX_LISTED}"
            LOG.info(f"Augmentations by the solver: {reason}{limit}")
            return None
        if self.source is None:
            LOG.info(f"Augmentations by the solver: the sweep refuses this diagram ({self.refusal})")
            return None
        LOG.info(f"Augmentations by the sweep: {reason}, at most {MAX_LISTED}")
        try:
            return self.source()
        except SweepLimitError as error:
            LOG.info(f"Augmentations by the solver after all: {error}")
            return None


def _front_bound(pd: PlatDiagram, p: int, grading_mod: int,
                 maslov_shifts: Sequence[int] | None) -> tuple[FrontBound | None, str]:
    """The FrontBound of a DGA of pd, or None and the reason why the rulings say nothing about that DGA."""
    if not sympy.isprime(p):
        return None, f"coeff_mod {p} is not a prime"
    if pd.has_one_handles() and pd.handle_max_degree < 1:
        # The DGA leaves out generators of degree 1, so its equations can have solutions that are no augmentations
        return None, f"handle_max_degree {pd.handle_max_degree} cuts off equations of the augmentations"
    front = ruling_front(pd, grading_mod, maslov_shifts)
    if front is None:
        return None, f"grading_mod {grading_mod} does not divide 2 rot of every component"
    return FrontBound(front, p), ''


def ruling_shortcuts(pd: PlatDiagram, p: int, grading_mod: int, t_choices: Sequence[tuple[int, ...]],
                     maslov_shifts: Sequence[int] | None, auto: bool) -> dict[tuple[int, ...], RulingShortcut]:
    """The shortcut of the LCH DGA of pd at each of t_choices, with the grading_mod and maslov_shifts of these DGAs.
    They share one FrontBound. No ruling is counted here, only when a DGA first looks for its augmentations.

    :param auto: whether the shortcuts choose the sweep too (aug_method='auto'); the generators of pd must be set
    """
    front_bound, no_bound = _front_bound(pd, p, grading_mod, maslov_shifts)
    shortcuts = {}
    for units in t_choices:
        source, refusal = None, ''
        if auto and front_bound is not None:
            try:
                source = pd._sweep_source(p, grading_mod, units, maslov_shifts)
            except ValueError as error:
                refusal = str(error)
        shortcuts[units] = RulingShortcut(front_bound, auto, source, no_bound, refusal)
    return shortcuts
