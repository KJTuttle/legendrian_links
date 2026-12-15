"""rho-graded normal rulings and ruling polynomials of plat diagrams in R^3.

A normal ruling of a front pairs its strands into eyes: the two strands born at a left cusp are partners, the two
strands that die at a right cusp must be partners, and at a crossing the two strands either pass through each other
or switch partners. A switch is allowed only between strands that are not partners, when the two eyes meeting there
are disjoint or nested (not interlaced). The ruling is rho-graded when every switch is at a crossing whose degree,
the difference of the Maslov potentials of its two strands, is 0 mod rho (rho = 0: Z-graded, rho = 1: ungraded).
rho must divide 2 rot of every component.

The ruling polynomial is the sum over rho-graded normal rulings of z^(#switches - #right cusps + #components). For
knots this is the convention of Chekanov-Pushkar and of Ng's atlas (right trefoil: z^2 + 2); for a link with c
components it is z^c R(z) in Henry-Rutherford's notation (arXiv:1308.4662), and Hopf link H_0 gives z^2 + 1.

Rulings are Legendrian isotopy invariants. A front has a rho-graded normal ruling if and only if its DGA has a
rho-graded augmentation (Fuchs, Sabloff, Leverson arXiv:1403.4982), and the ruling polynomial fixes the number of
rho-graded augmentations over every finite field (Henry-Rutherford, Theorem 1.1; see henry_rutherford_number).

For links the polynomial depends on the Maslov potential chosen on each component, through the degrees of mixed
crossings; it uses the potentials of the PlatDiagram (the ones the LCH gradings use), shifted by maslov_shifts.
"""
from __future__ import annotations

from collections import Counter, defaultdict
from collections.abc import Sequence
from math import gcd
from typing import TYPE_CHECKING

if TYPE_CHECKING:
    from .plat_diagram import PlatDiagram


def crossing_degrees(pd: PlatDiagram, maslov_shifts: Sequence[int] | None = None) -> list[int]:
    """Degree of each front crossing, in the order of pd.front_crossings: Maslov potential of the top strand minus
    that of the bottom strand just left of the crossing, which is the LCH grading of its chord. maslov_shifts[j] is
    added to the potential of component j, which changes only the degrees of crossings between components."""
    shifts = list(maslov_shifts) if maslov_shifts is not None else [0] * pd.n_components
    if len(shifts) != pd.n_components:
        raise ValueError(f"maslov_shifts needs one entry per component ({pd.n_components})")
    degrees: list[int] = []
    for k in range(len(pd.front_crossings)):
        chord = pd.get_chord_from_x(k + 1)
        top, bottom = chord.top_line_segment, chord.bottom_line_segment
        if (top.knot_label is None or bottom.knot_label is None
                or top.maslov_potential is None or bottom.maslov_potential is None):
            raise RuntimeError("Line segments have no component or Maslov potential yet")
        degrees.append(top.maslov_potential + shifts[top.knot_label]
                       - bottom.maslov_potential - shifts[bottom.knot_label])
    return degrees


def grading_period(pd: PlatDiagram) -> int:
    """2 r(L): the gcd of 2 rot over the components, the period of the Maslov potentials. 0 when every rot is 0."""
    return gcd(*(abs(knot['maslov_mismatch']) for knot in pd.knots))


def ruling_polynomial_from_front(
        n_strands: int, front_crossings: Sequence[int], degrees: Sequence[int], rho: int, n_components: int = 1,
) -> dict[int, int]:
    """{exponent of z: number of rho-graded normal rulings} for a plat front with the given crossing degrees.

    Sweeps the front from left to right, keeping the pairing of strand positions and counting rulings by number of
    switches. The plat closes with cusps pairing positions (0, 1), (2, 3), ... at both ends."""
    if n_strands % 2:
        raise ValueError("A plat needs an even number of strands")
    plat_pairing = tuple(k ^ 1 for k in range(n_strands))  # partner of each position
    states: dict[tuple[int, ...], Counter[int]] = {plat_pairing: Counter({0: 1})}
    for i, degree in zip(front_crossings, degrees, strict=True):
        graded = degree % rho == 0 if rho else degree == 0
        new_states: defaultdict[tuple[int, ...], Counter[int]] = defaultdict(Counter)
        for pairing, counts in states.items():
            a, b = pairing[i], pairing[i + 1]  # partners of the strands at positions i and i + 1
            if a == i + 1:
                continue  # partners cannot cross
            # the strands pass through each other: positions i and i + 1 swap
            crossed = list(pairing)
            crossed[i], crossed[i + 1] = b, a
            crossed[a], crossed[b] = i + 1, i
            new_states[tuple(crossed)].update(counts)
            # a switch keeps the pairing; normal when the eyes are nested or disjoint after the crossing
            nested = (a < i and b > i + 1) or (i + 1 < b < a) or (b < a < i)
            if graded and nested:
                for switches, count in counts.items():
                    new_states[pairing][switches + 1] += count
        states = new_states
    counts = states.get(plat_pairing, Counter())
    right_cusps = n_strands // 2
    return {s - right_cusps + n_components: c for s, c in sorted(counts.items()) if c}


def ruling_polynomial(
        pd: PlatDiagram, rho: int = 0, maslov_shifts: Sequence[int] | None = None,
) -> dict[int, int] | None:
    """rho-graded ruling polynomial of a plat diagram in R^3, as {exponent of z: coefficient}; {} when there are no
    rho-graded rulings, None when rho does not divide 2 r(L) (so rho-graded rulings are not defined).

    >>> import legendrian_links as ll
    >>> ruling_polynomial(ll.PlatDiagram(n_strands=4, front_crossings=[1, 1, 1]), rho=0)
    {0: 2, 2: 1}
    """
    if pd.has_one_handles():
        raise NotImplementedError("Rulings of diagrams with 1-handles (Leverson, arXiv:1510.06071) are not done yet")
    if rho < 0:
        raise ValueError("rho must be >= 0")
    period = grading_period(pd)
    if (rho == 0 and period != 0) or (rho and period % rho):
        return None
    return ruling_polynomial_from_front(pd.n_strands, pd.front_crossings, crossing_degrees(pd, maslov_shifts), rho,
                                        n_components=pd.n_components)


def henry_rutherford_number(polynomial: dict[int, int], q: int) -> float:
    """Henry-Rutherford's normalized augmentation number Aug_rho(L, q) = q^(-d/2) R(z), z = q^(1/2) - q^(-1/2), with
    R the ruling polynomial in the convention above and d its top degree (arXiv:1308.4662, Theorem 1.1).

    The number of rho-graded augmentations over F_q is this times a power of q^(1/2) that depends only on the DGA's
    generators; for rho = 0 and 1 the count is q^((chi* + c)/2) R(z), chi* as in Ng-Sabloff (arXiv:math/0503168),
    c the number of components. Henry-Rutherford count augmentations with every epsilon(t_j) in F_q^*. The DGA code
    fixes t_j = -1, which gives the same count for knots but fewer for links (Hopf link H_0 over F_3: 15 at
    t_j = -1, 21 in all). tests/test_rulings.py checks this."""
    if not polynomial:
        return 0.0
    z = q ** 0.5 - q ** -0.5
    top = max(polynomial)
    return sum(c * z ** e for e, c in polynomial.items()) * q ** (-top / 2)
