"""Printed reasons why there is no exact Lagrangian cobordism from one Legendrian knot in R^3 up to another.

L- is the bottom knot and L+ the top knot, both with rotation number 0, as Pan assumes. A cobordism from L- to L+ is
here a surface S in the symplectization of R^3 that

- is exact Lagrangian, and a cylinder over L- far down and over L+ far up (Pan, Definition 2.1),
- is connected and orientable,
- and has Maslov number 0.

The order of the knots matters: a cobordism from L- to L+ need not give one from L+ to L-. Nothing is said about other
surfaces.

cobordism_test runs tests that every pair with a cobordism passes, by a printed theorem. If one of them fails, there is
no cobordism. If none fails, that does not mean that a cobordism exists. All decisions use exact arithmetic.

TB. tb(L+) - tb(L-) = -chi(S) (Chantraine, Theorem 1.3). S is connected and orientable with two ends, so -chi(S) = 2g
with g >= 0 its genus. So there is no cobordism if tb(L+) < tb(L-), and otherwise g = (tb(L+) - tb(L-)) / 2. This is an
integer, because tb of a knot with rotation number 0 is odd.

Sources:

- Pan: Y. Pan, "The augmentation category map induced by exact Lagrangian cobordisms", arXiv:1606.05884v2. The theorem
  numbers are those of this version.
- Chantraine: B. Chantraine, "Lagrangian concordance of Legendrian knots", arXiv:math/0611848v3.
"""
from __future__ import annotations

from dataclasses import dataclass
from enum import Enum
from typing import NamedTuple

from .plat_diagram import PlatDiagram


class CobordismReason(Enum):
    """The tests of cobordism_test, in their order, each with what it means when it fails."""
    TB = 'tb of the top knot is smaller than tb of the bottom knot'


class CobordismStep(NamedTuple):
    """A test that was done."""
    test: CobordismReason


class SkippedStep(NamedTuple):
    """A test that was not done, and why."""
    test: CobordismReason
    why: str


@dataclass(frozen=True)
class CobordismResult:
    """The answer of cobordism_test and the data behind it.

    If obstruction is not None, there is no cobordism, and the test it names is the last one in tested. If it is None,
    the tests in tested found no reason, which does not mean that a cobordism exists."""
    obstruction: CobordismReason | None
    tb: tuple[int, int]    # of the bottom and of the top knot
    genus: int | None = None    # the genus that a cobordism would have, None for TB
    tested: tuple[CobordismStep, ...] = ()
    skipped: tuple[SkippedStep, ...] = ()


def _check_knot(pd: PlatDiagram) -> None:
    """Raise TypeError or ValueError for anything but a plat of a knot in R^3 with rotation number 0."""
    if not isinstance(pd, PlatDiagram):
        raise TypeError(f"cobordism_test needs a PlatDiagram, not {type(pd).__name__}: GridDiagram.to_plat turns a "
                        "grid into a plat")
    if pd.has_one_handles():
        raise ValueError("cobordism_test is for knots in R^3, without 1-handles")
    if pd.n_components != 1:
        raise ValueError(f"cobordism_test is for knots, not for links with {pd.n_components} components")
    if pd.knots[0]['rot'] != 0:
        raise ValueError(f"cobordism_test needs knots with rotation number 0, not rotation number {pd.knots[0]['rot']}")


def cobordism_test(bottom: PlatDiagram, top: PlatDiagram) -> CobordismResult:
    """Look for a printed reason why there is no exact Lagrangian cobordism of Maslov number 0, connected and
    orientable, from the Legendrian knot bottom up to the Legendrian knot top (module docstring).

    The order of the two knots matters. If the obstruction of the result is not None, there is no such cobordism. If it
    is None, no reason was found, which does not mean that a cobordism exists. The first test that finds a reason ends
    the function. The tests are:

    1. TB: tb of the top knot is at least tb of the bottom knot.

    Raises TypeError for anything but two PlatDiagrams, and ValueError for a link, with 1-handles and for a rotation
    number other than 0.

    >>> cobordism_test(PlatDiagram(4, [1, 1, 1]), PlatDiagram(2, [])).obstruction.name    # a trefoil and the unknot
    'TB'
    """
    for pd in (bottom, top):
        _check_knot(pd)
    tb = bottom.knots[0]['tb'], top.knots[0]['tb']
    tested = [CobordismStep(CobordismReason.TB)]
    if tb[1] < tb[0]:
        return CobordismResult(CobordismReason.TB, tb, tested=tuple(tested))
    genus, remainder = divmod(tb[1] - tb[0], 2)
    if remainder:
        raise RuntimeError(f"tb of a knot with rotation number 0 is odd, but the two knots have tb {tb}")
    return CobordismResult(None, tb, genus, tuple(tested))
