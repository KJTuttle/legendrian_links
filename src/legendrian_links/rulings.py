"""rho-graded normal rulings and ruling polynomials of plat diagrams in R^3 and in #^k(S^1 x S^2).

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
rho-graded augmentations over every finite field (Henry-Rutherford, Theorem 1.1; see henry_rutherford_number). For
rho = 0 in R^3 it also gives the homotopy cardinality of the augmentation category (Ng-Rutherford-Shende-Sivek,
arXiv:1511.06724v1, Corollary 2), which nrss_check tests for knots and nrss_check_link for links.

For links the polynomial depends on the Maslov potential chosen on each component, through the degrees of mixed
crossings; it uses the potentials of the PlatDiagram (the ones the LCH gradings use), shifted by maslov_shifts.

With 1-handles the rulings are Leverson's (arXiv:1510.06071, Definition 2.11): the conditions above, and at the two
ends of the front (x = 0 and x = A, glued through the handles) each handle strand is paired with a strand of the same
handle, by the same pairing at both ends. A plat puts the handle strands at the top of both ends in the same order, so
the sweep starts from every such pairing of the handle strands (with the cusp strands below paired as in R^3) and keeps
the rulings that end where they started. A rho-graded ruling also needs each pair of handle strands to have Maslov
potentials differing by 1 mod rho, as every pair born at a cusp does (Definition 2.14 of the published version,
Pacific J. Math. 288 (2017); see _graded_end_pairing). The ruling polynomial is a Legendrian isotopy invariant (Theorem
1.2), and a rho-graded normal ruling exists if and only if a rho-graded augmentation to a field does (Theorem 1.3); a
handle with an odd number of strands has neither (Corollary 4.3). henry_rutherford_number is for diagrams in R^3.
"""
from __future__ import annotations

from collections import Counter, defaultdict
from collections.abc import Iterator, Sequence
from itertools import product
from math import gcd
from typing import TYPE_CHECKING, NamedTuple

import sympy

from .algebra import aug_category
from .algebra.homotopy import Cardinality
from .lch import t_unit_choices

if TYPE_CHECKING:
    from sympy.core.expr import Expr

    from .algebra.dga import DGA
    from .front import LineSegment
    from .plat_diagram import PlatDiagram


def _component_shifts(pd: PlatDiagram, maslov_shifts: Sequence[int] | None) -> list[int]:
    """maslov_shifts as a list with one entry per component, all 0 when it is None."""
    shifts = list(maslov_shifts) if maslov_shifts is not None else [0] * pd.n_components
    if len(shifts) != pd.n_components:
        raise ValueError(f"maslov_shifts needs one entry per component ({pd.n_components})")
    return shifts


def _shifted_potential(ls: LineSegment, shifts: Sequence[int]) -> int:
    """Maslov potential of a line segment, plus the shift of its component."""
    if ls.knot_label is None or ls.maslov_potential is None:
        raise RuntimeError("Line segments have no component or Maslov potential yet")
    return ls.maslov_potential + shifts[ls.knot_label]


def crossing_degrees(pd: PlatDiagram, maslov_shifts: Sequence[int] | None = None) -> list[int]:
    """Degree of each front crossing, in the order of pd.front_crossings: Maslov potential of the top strand minus
    that of the bottom strand just left of the crossing, which is the LCH grading of its chord. maslov_shifts[j] is
    added to the potential of component j, which changes only the degrees of crossings between components."""
    shifts = _component_shifts(pd, maslov_shifts)
    degrees: list[int] = []
    for k in range(len(pd.front_crossings)):
        chord = pd.get_chord_from_x(k + 1)
        degrees.append(_shifted_potential(chord.top_line_segment, shifts)
                       - _shifted_potential(chord.bottom_line_segment, shifts))
    return degrees


def handle_strand_potentials(pd: PlatDiagram, maslov_shifts: Sequence[int] | None = None) -> list[int]:
    """Maslov potential of each 1-handle strand at the left end (x = 0), from the top, shifted as in crossing_degrees.
    The potential is the same at both ends of a handle (Leverson, arXiv:1510.06071, Section 2.5 (1))."""
    shifts = _component_shifts(pd, maslov_shifts)
    return [_shifted_potential(pd.get_line_segment_by_left_xy(x=0, y=y), shifts)
            for y in range(sum(pd.num_strands_per_handle))]


def grading_period(pd: PlatDiagram) -> int:
    """2 r(L): the gcd of 2 rot over the components, the period of the Maslov potentials. 0 when every rot is 0."""
    return gcd(*(abs(knot['maslov_mismatch']) for knot in pd.knots))


def _matchings(positions: tuple[int, ...]) -> Iterator[list[tuple[int, int]]]:
    """Every way to split positions into pairs; none when there is an odd number of them."""
    if not positions:
        yield []
        return
    first, rest = positions[0], positions[1:]
    for k, other in enumerate(rest):
        for matching in _matchings(rest[:k] + rest[k + 1:]):
            yield [(first, other), *matching]


def end_pairings(n_strands: int, strands_per_handle: Sequence[int] = ()) -> list[tuple[int, ...]]:
    """The pairings a normal ruling of a plat can have at its two ends, each as the partner of every position.

    The top sum(strands_per_handle) positions are the handle strands, handle by handle; Leverson's condition (5)
    (arXiv:1510.06071, Definition 2.11) pairs each with a strand of the same handle, in any way. The cusp strands below
    are paired (h, h + 1), (h + 2, h + 3), ... as the plat's cusps pair them. Without handles this is the one plat
    pairing; with a handle of an odd number of strands there is none (Corollary 4.3)."""
    n_handle_strands = sum(strands_per_handle)
    if (n_strands - n_handle_strands) % 2:
        raise ValueError("A plat needs an even number of strands below its 1-handles, to pair off at the cusps")
    blocks: list[list[list[tuple[int, int]]]] = []
    offset = 0
    for n in strands_per_handle:
        blocks.append(list(_matchings(tuple(range(offset, offset + n)))))
        offset += n
    cusp_pairs = [(k, k + 1) for k in range(n_handle_strands, n_strands, 2)]
    pairings = []
    for choice in product(*blocks):
        partner = [0] * n_strands
        for matching in (*choice, cusp_pairs):
            for a, b in matching:
                partner[a], partner[b] = b, a
        pairings.append(tuple(partner))
    return pairings


def _sweep(start: tuple[int, ...], front_crossings: Sequence[int], degrees: Sequence[int],
           rho: int) -> dict[tuple[int, ...], Counter[int]]:
    """{pairing at the right end: number of partial rulings by number of switches} for the rho-graded normal rulings
    of the front that start with the pairing start at its left end (partner of each position)."""
    states: dict[tuple[int, ...], Counter[int]] = {start: Counter({0: 1})}
    for i, degree in zip(front_crossings, degrees, strict=True):
        graded = _is_graded(degree, rho)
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
    return states


def _is_graded(degree: int, rho: int) -> bool:
    """Whether degree is 0 mod rho (rho = 0: whether it is 0)."""
    return degree % rho == 0 if rho else degree == 0


def _graded_end_pairing(pairing: tuple[int, ...], handle_potentials: Sequence[int], rho: int) -> bool:
    """Whether each pair of handle strands i < j (i on top) has m(i) - m(j) = 1 mod rho, the degree of c^0_{ij} being
    m(i) - m(j) - 1 = 0 mod rho.

    In R^3 every pair of a ruling has this, from its cusp, and keeps it through graded switches. A pair of handle
    strands need not meet a cusp, so it is a condition on the ruling: Leverson's rho-graded rulings ask it of every
    pair (Definition 2.14 in Pacific J. Math. 288 (2017); arXiv:1510.06071v1 grades only the switches). Her proof of
    Theorem 1.3 needs it: the augmentation made from a ruling sends c^0_{ij} to 1 (Section 5). Without it Theorem 1.3
    fails: two parallel strands through one handle, oriented the same way, have a ruling and no graded augmentation.
    For rho = 2 it is Rutherford's condition that pairs reverse the orientation (arXiv:1206.5437, Section 4)."""
    return all(_is_graded(handle_potentials[i] - handle_potentials[j] - 1, rho)
               for i, j in enumerate(pairing[:len(handle_potentials)]) if i < j)


def ruling_polynomial_from_front(
        n_strands: int, front_crossings: Sequence[int], degrees: Sequence[int], rho: int, n_components: int = 1,
        strands_per_handle: Sequence[int] = (), handle_potentials: Sequence[int] = (),
) -> dict[int, int]:
    """{exponent of z: number of rho-graded normal rulings} for a plat front with the given crossing degrees.

    Sweeps the front from left to right, keeping the pairing of strand positions and counting rulings by number of
    switches. The plat closes with cusps pairing the positions below the 1-handle strands (strands_per_handle, the
    number of strands of each handle from the top) two by two at both ends. With handles, a ruling starts from each
    pairing in end_pairings that is graded for the Maslov potentials of the handle strands (handle_potentials, from the
    top; see _graded_end_pairing) and must end with the same one (Leverson, arXiv:1510.06071, Definition 2.11 (5)).
    That is one sweep for each start, (N - 1)!! of them for a handle of N strands: 1 for 2 strands, 105 for 8."""
    if len(handle_potentials) != sum(strands_per_handle):
        raise ValueError("handle_potentials needs one entry per 1-handle strand")
    counts: Counter[int] = Counter()
    for start in end_pairings(n_strands, strands_per_handle):
        if _graded_end_pairing(start, handle_potentials, rho):
            counts.update(_sweep(start, front_crossings, degrees, rho).get(start, Counter()))
    right_cusps = (n_strands - sum(strands_per_handle)) // 2
    return {s - right_cusps + n_components: c for s, c in sorted(counts.items()) if c}


def ruling_polynomial(
        pd: PlatDiagram, rho: int = 0, maslov_shifts: Sequence[int] | None = None,
) -> dict[int, int] | None:
    """rho-graded ruling polynomial of a plat diagram in R^3 or, with 1-handles, in #^k(S^1 x S^2) (Leverson,
    arXiv:1510.06071, Definition 2.14), as {exponent of z: coefficient}; {} when there are no rho-graded rulings, None
    when rho does not divide 2 r(L) (so rho-graded rulings are not defined). With handles, r(L) is Gompf's rotation
    number (rotation_number_with_handles).

    >>> import legendrian_links as ll
    >>> ruling_polynomial(ll.PlatDiagram(n_strands=4, front_crossings=[1, 1, 1]), rho=0)
    {0: 2, 2: 1}
    """
    if rho < 0:
        raise ValueError("rho must be >= 0")
    period = grading_period(pd)
    if (rho == 0 and period != 0) or (rho and period % rho):
        return None
    return ruling_polynomial_from_front(pd.n_strands, pd.front_crossings, crossing_degrees(pd, maslov_shifts), rho,
                                        n_components=pd.n_components, strands_per_handle=pd.num_strands_per_handle,
                                        handle_potentials=handle_strand_potentials(pd, maslov_shifts))


def henry_rutherford_number(polynomial: dict[int, int], q: int) -> float:
    """Henry-Rutherford's normalized augmentation number Aug_rho(L, q) = q^(-d/2) R(z), z = q^(1/2) - q^(-1/2), with
    R the ruling polynomial in the convention above and d its top degree (arXiv:1308.4662, Theorem 1.1).

    The number of rho-graded augmentations over F_q is this times a power of q^(1/2) that depends only on the DGA's
    generators; for rho = 0 and 1 the count is q^((chi* + c)/2) R(z), chi* as in Ng-Sabloff (arXiv:math/0503168),
    c the number of components. Henry-Rutherford count augmentations with every epsilon(t_j) in F_q^*. The DGA code
    fixes t_j = -1. For knots this gives the same count for even rho, and for odd rho over F_2 and F_3, where every
    -x^2 with x a unit is -1 (Leverson, arXiv:1403.4982, Theorems 1.2 and 3.1); otherwise it can give fewer (an
    ungraded augmentation of the left-handed trefoil over F_5 can send t to 1). For links it can give fewer (Hopf
    link H_0 over F_3: 15 at t_j = -1, 21 in all). tests/test_rulings.py checks this over F_2 and F_3."""
    if not polynomial:
        return 0.0
    z = q ** 0.5 - q ** -0.5
    top = max(polynomial)
    return sum(c * z ** e for e, c in polynomial.items()) * q ** (-top / 2)


def shifted_euler_characteristic(gradings: Sequence[int]) -> int:
    """chi* = sum_{i >= 0} (-1)^i r_i + sum_{i < 0} (-1)^(i+1) r_i, r_i the number of generators of degree i
    (Ng-Sabloff arXiv:math/0503168; Ng-Rutherford-Shende-Sivek arXiv:1511.06724, Section 1). Unknot: -1, right
    trefoil: 1."""
    # the sign from the parity: (-1) ** n is a float for negative n
    return sum(1 if (i % 2 == 0) == (i >= 0) else -1 for i in gradings)


class NRSSCheck(NamedTuple):
    """The three sides of Ng-Rutherford-Shende-Sivek's count for a Legendrian knot or link with l components over F_q
    (arXiv:1511.06724v1, Theorem 1 and Corollary 2), as exact sympy numbers; they agree by those results."""
    cardinality: Cardinality   # the homotopy cardinality, a sum over the isomorphism classes of augmentations
    from_count: Expr           # q^((tb - chi*)/2) (q - 1)^-l #Aug (Theorem 1)
    from_rulings: Expr         # q^(tb/2) R(q^(1/2) - q^(-1/2)) with R in NRSS's normalization (Corollary 2)

    def agrees(self) -> bool | None:
        """Whether the three sides are equal; None when the homotopy cardinality could not be computed."""
        if sympy.simplify(self.from_count - self.from_rulings) != 0:
            return False
        if self.cardinality.value is None:
            return None
        return sympy.simplify(self.cardinality.value - self.from_count) == 0


def nrss_check(pd: PlatDiagram, dga: DGA | None = None) -> NRSSCheck:
    """Compute both sides of Ng-Rutherford-Shende-Sivek's formula for the homotopy cardinality of the augmentation
    category of a knot with rotation number 0 over F_q, q = dga.coeff_mod:

        sum over homotopy classes = q^((tb - chi*)/2) (q - 1)^-1 #Aug = q^(tb/2) R(q^(1/2) - q^(-1/2)).

    #Aug counts the Z-graded augmentations with epsilon(t) = -1, as the DGA code does; with that count the formula gives
    1/(q - 1) for the unknot and NRSS's 4 sqrt(2) q^(tb/2) for m(8_21) (their Equation (1)). |Aut e| of a class with
    dim LCH^e_1 > 1 comes from the augmentation category (aug_category.automorphism_count). NRSS's ruling polynomial is
    sum z^(-chi(R)) with chi(R) = #right cusps - #switches, which is z^-1 times this module's.

    :param dga: the Z-graded LCH DGA of pd with its augmentations decompressed (default pd.lch_dga)
    """
    if pd.has_one_handles() or pd.n_components != 1:
        raise ValueError("nrss_check is for knots in R^3; for links in R^3, where the homotopy classes are not the "
                         "isomorphism classes of Aug_+, use nrss_check_link")
    if pd.knots[0]['rot'] != 0:
        raise ValueError(f"nrss_check needs rotation number 0 (Z-graded augmentations), not {pd.knots[0]['rot']}")
    dga = pd.lch_dga if dga is None else dga
    if dga is None or dga.grading_mod or dga.n_augs is None or not dga.has_all_augmentations():
        raise ValueError("nrss_check needs the Z-graded LCH DGA with all its augmentations (decompressed, with no free "
                         "variables filled by aug_fill_na or fill_na)")
    q = sympy.Integer(dga.coeff_mod)
    tb = pd.knots[0]['tb']
    chi_star = shifted_euler_characteristic(list(dga.gradings.values()))
    polynomial = ruling_polynomial(pd, rho=0)
    assert polynomial is not None   # rot = 0, so Z-graded rulings are defined
    z = sympy.sqrt(q) - 1 / sympy.sqrt(q)
    bases: list[aug_category.BasePointedDGA] = []    # built when a class first needs |Aut|

    def automorphisms(i: int) -> int | None:
        assert dga is not None and dga.augmentations is not None   # set by homotopy_cardinality
        if not bases:
            bases.append(pd.lch_base_pointed_dga(dga.coeff_mod))
        augmentation = aug_category.augmentation_from_dga(bases[0], dga, dga.augmentations[i])
        try:
            return aug_category.automorphism_count(bases[0], augmentation)
        except aug_category.TooManyElements:
            return None

    return NRSSCheck(
        cardinality=dga.homotopy_cardinality(automorphisms),
        from_count=q ** sympy.Rational(tb - chi_star, 2) * dga.n_augs / (q - 1),
        from_rulings=q ** sympy.Rational(tb, 2) * sum(c * z ** (e - 1) for e, c in polynomial.items()),
    )


def _all_augmentations(
        pd: PlatDiagram, base: aug_category.BasePointedDGA, maslov_shifts: Sequence[int] | None,
) -> list[aug_category.Augmentation]:
    """The Z-graded augmentations of base = pd.lch_base_pointed_dga(p, maslov_shifts=maslov_shifts) at every choice of
    units t_j. Raises ValueError when aug_fill_na leaves some out."""
    augmentations = []
    for units in t_unit_choices(pd.n_components, base.coeff_mod):
        dga = pd.lch_dga_with_shifts(maslov_shifts, units)
        if dga.augmentations is None or not dga.has_all_augmentations():
            raise ValueError("nrss_check_link needs all the augmentations: build the diagram without aug_fill_na, "
                             "which keeps only some of them")
        augmentations += [aug_category.augmentation_from_dga(base, dga, aug) for aug in dga.augmentations]
    return augmentations


def _link_cardinality(
        base: aug_category.BasePointedDGA, augmentations: Sequence[aug_category.Augmentation]) -> Expr:
    """The homotopy cardinality of Aug_+ over F_q for all the Z-graded augmentations of base (NRSS arXiv:1511.06724v1,
    Section 1): the sum over isomorphism classes [e] of q^(dim H^-1 - dim H^-2 + dim H^-3 - ...) / |Aut e|, with
    H^k = H^k Hom_+(e, e)."""
    q = sympy.Integer(base.coeff_mod)
    total = sympy.Integer(0)
    for members in aug_category.isomorphism_classes(base, augmentations):
        e = augmentations[members[0]]
        dimensions = aug_category.cohomology_dimensions(base, e, e)
        exponent = sum(n if k % 2 else -n for k, n in dimensions.items() if k < 0)
        total += q ** exponent / aug_category.automorphism_count(base, e)
    return total


def nrss_check_link(pd: PlatDiagram, maslov_shifts: Sequence[int] | None = None) -> NRSSCheck:
    """nrss_check for a link in R^3 with l components, one base point on each and every rotation number 0, over F_q with
    q the coeff_mod of set_lch, which must be called first (lazy_augs=True is enough). The sides are

        sum over isomorphism classes = q^((tb - chi*)/2) (q - 1)^-l #Aug = q^(tb/2) R(q^(1/2) - q^(-1/2)),

    (NRSS arXiv:1511.06724v1, Theorem 1 and Corollary 2). For a knot they are those of nrss_check.

    - #Aug and the classes are those of the Z-graded augmentations at every choice of units t_j, not only t_j = -1.
    - maslov_shifts[j] is added to the Maslov potential of component j, in the DGA and in the rulings alike. All three
      sides depend on it. An odd difference of shifts is refused unless q = 2 (PlatDiagram.lch_base_pointed_dga).
    - tb is the sum of (-1)^|a| over the chords a: the tb of the whole link, in the orientation that matches these
      gradings. It is not the sum of the tb of the components, and an odd shift, which reverses a component, changes it.
    - NRSS's R is the sum of z^(#switches - #right cusps), which is z^-l times this module's.

    Raises ValueError with 1-handles, for a nonzero rotation number and when aug_fill_na leaves out augmentations, and
    aug_category.TooManyElements when the isomorphisms are too many to list."""
    if pd.has_one_handles():
        raise ValueError("nrss_check_link is for links in R^3, without 1-handles")
    rotation_numbers = [knot['rot'] for knot in pd.knots]
    if any(rotation_numbers):
        raise ValueError(f"nrss_check_link needs every rotation number to be 0 (Z-graded augmentations), not "
                         f"{rotation_numbers}")
    if pd.lch_dga is None or not pd.lch_dga.coeff_mod:
        raise ValueError("nrss_check_link needs the LCH DGA over a field: call set_lch with a prime coeff_mod first")
    base = pd.lch_base_pointed_dga(pd.lch_dga.coeff_mod, maslov_shifts=maslov_shifts)
    augmentations = _all_augmentations(pd, base, maslov_shifts)
    polynomial = ruling_polynomial(pd, rho=0, maslov_shifts=maslov_shifts)
    assert polynomial is not None   # every rot is 0, so Z-graded rulings are defined
    q, n_components = sympy.Integer(base.coeff_mod), pd.n_components
    tb = sum(-1 if grading % 2 else 1 for grading in base.gradings)
    chi_star = shifted_euler_characteristic(base.gradings)
    z = sympy.sqrt(q) - 1 / sympy.sqrt(q)
    return NRSSCheck(
        cardinality=Cardinality(_link_cardinality(base, augmentations), ""),
        from_count=q ** sympy.Rational(tb - chi_star, 2) * len(augmentations) / (q - 1) ** n_components,
        from_rulings=q ** sympy.Rational(tb, 2) * sum(c * z ** (e - n_components) for e, c in polynomial.items()),
    )
