"""The linearized polynomials of a Legendrian link in R^3 with two components, for every shift of a Maslov potential.

The link has components 0 and 1, both with rotation number 0. They are numbered as in pd.knots for a PlatDiagram pd and
as in grid.components for a GridDiagram. The shift s adds s to the Maslov potential of component 1. So it adds s to the
degree of a mixed chord whose upper end is on component 1 and subtracts s from the degree of one whose lower end is on
it. The differential does not change.

P(s) is the set of the Poincare polynomials sum dim H_k q^k of the linearized homology over F_2, over all Z-graded
augmentations at the shift s. It does not say how often a polynomial occurs.

Isotopic links. NRSSZ, Theorem 2.4: if two Legendrian links are isotopic, there is for every Maslov potential of the
first one a potential of the second one such that the DGAs are stable tame isomorphic. An isotopy carries the potentials
along, so raising a component by s goes to raising its image by s. The potentials that are given differ from these by
constants. A stable tame isomorphism that keeps the grading carries graded augmentations to graded augmentations, and a
stabilization adds two generators whose homology is 0, so P stays the same (the method is that of Chekanov, Lemma 4.1,
which is about total dimensions). So there is an integer d with, for every integer s,

- P(s) = P'(s + d) if the isotopy takes component 0 to 0 and 1 to 1;
- P(s) = P'(-s + d) if it exchanges the components.

Finitely many tests decide whether there is such a d. Z is the finite set of shifts at which some mixed chord has degree
0. For s outside Z every graded augmentation is 0 on the mixed chords. A term of the differential of a mixed chord has a
mixed chord in it, and one of a pure chord has none or at least two. So the graded augmentations are the same for all
these s, the linearized differential keeps the pure chords, those raised by s and those lowered by s apart, and

    P(s) = {C + q^s A + q^(-s) B for (C, A, B) in T}    for one finite set T of triples of Laurent polynomials.

matching_shifts has the tests that follow from this.

Sources:

- NRSSZ: L. Ng, D. Rutherford, V. Shende, S. Sivek and E. Zaslow, "Augmentations are sheaves", arXiv:1502.04939v3.
- Chekanov: Yu. Chekanov, "Differential algebras of Legendrian links", arXiv:math/9709233.
"""
from __future__ import annotations

from collections import Counter
from collections.abc import Iterable
from dataclasses import dataclass
from typing import NamedTuple

from .algebra.homotopy import homology_dimensions
from .aug_sweep import plat_count
from .grid_diagrams import GridDiagram, trace_plat
from .plat_diagram import PlatDiagram
from .utils import SweepLimitError

MAX_TERMS = 10_000            # the most terms of the differential that its sweep holds at once
MAX_AUGMENTATIONS = 10_000    # the most augmentations at one shift

# A Laurent polynomial as pairs (power of q, coefficient), lowest power first
Polynomial = tuple[tuple[int, int], ...]


# ---- the plat of a diagram ----

class NumberedPlat(NamedTuple):
    """The front of a plat with the numbers that its components have in the diagram it comes from."""
    n_strands: int
    front_crossings: tuple[int, ...]
    components: tuple[int, ...]    # components[k] is the component of the diagram that is component k of the plat


def numbered_plat(diagram: GridDiagram | PlatDiagram) -> NumberedPlat:
    """The front of a plat as it is, or of the plat that GridDiagram.to_plat makes of a grid. That one can number the
    components in another order than the grid, and it says nothing about their orientations. Raises TypeError for
    another object and ValueError for 1-handles.

    >>> numbered_plat(GridDiagram.from_xo([2, 4, 3, 1], [3, 1, 2, 4]))
    NumberedPlat(n_strands=4, front_crossings=(1, 2, 2, 1), components=(1, 0))
    """
    if isinstance(diagram, PlatDiagram):
        if diagram.has_one_handles():
            raise ValueError("A link in R^3 is needed here, and this diagram has 1-handles")
        return NumberedPlat(diagram.n_strands, tuple(diagram.front_crossings), tuple(range(diagram.n_components)))
    if not isinstance(diagram, GridDiagram):
        raise TypeError(f"Expected a GridDiagram or a PlatDiagram, not {type(diagram).__name__}")
    n_strands, crossings, pair_components = diagram.to_plat()
    # Both lists have one entry for each pair of left cusps, from top to bottom
    plat_components, _ = trace_plat(n_strands, crossings)
    numbers = dict(zip(plat_components, pair_components, strict=True))
    return NumberedPlat(n_strands, tuple(crossings), tuple(numbers[k] for k in range(len(numbers))))


# ---- polynomials ----

def _polynomial(terms: Iterable[tuple[int, int]]) -> Polynomial:
    """The Laurent polynomial with these terms (power, coefficient), where a power can occur several times."""
    total: Counter[int] = Counter()
    for power, coefficient in terms:
        total[power] += coefficient
    return tuple(sorted((power, coefficient) for power, coefficient in total.items() if coefficient))


def _times_power(polynomial: Polynomial, power: int) -> Polynomial:
    """q^power times a Laurent polynomial."""
    return tuple((k + power, coefficient) for k, coefficient in polynomial)


class FarTriple(NamedTuple):
    """Laurent polynomials C, A and B. The polynomial at a shift s outside Z is C + q^s A + q^(-s) B."""
    pure: Polynomial       # C, from the pure chords
    raised: Polynomial     # A, from the mixed chords with their upper end on component 1
    lowered: Polynomial    # B, from the mixed chords with their lower end on component 1


@dataclass(frozen=True)
class MixedShiftPolynomials:
    """The sets P(s) of a link for all shifts s, as the module docstring describes them (see polynomials_at)."""
    zero_shifts: tuple[int, ...]    # Z: the shifts at which some mixed chord has degree 0, in increasing order
    far: frozenset[FarTriple]       # T. It is empty if there is no augmentation outside Z
    at_zero_shifts: dict[int, frozenset[Polynomial]]    # P(s) for each s in Z
    largest_mixed_degree: int       # the largest |degree| of a mixed chord at the shift 0, or 0 if there is none


def mixed_shift_polynomials(diagram: GridDiagram | PlatDiagram, max_augmentations: int = MAX_AUGMENTATIONS
                            ) -> MixedShiftPolynomials:
    """P(s) for all shifts s of a link with two components, both with rotation number 0. The given diagram does not
    change, and the options and DGAs that it has are not used.

    The shift 0 is the Maslov potential that a PlatDiagram gets by itself. For a grid it is that of the plat that
    GridDiagram.to_plat makes of it, and the shift s still raises component 1 of the grid. T is read off at the shift
    2 E + 1, where E is the largest |degree| of a chord at the shift 0. There the pure chords have degrees from -E to E,
    the raised mixed chords have higher ones and the lowered mixed chords have lower ones.

    :param max_augmentations: the most augmentations at one shift. They are counted at all shifts that are needed
        before anything is listed
    :raises ValueError: for another number of components, another rotation number, and 1-handles
    :raises SweepLimitError: for more than max_augmentations augmentations, more than MAX_TERMS terms of the
        differential, and at the limits of plat_count

    >>> hopf = mixed_shift_polynomials(PlatDiagram(4, [1, 1], lazy_disks=True))
    >>> hopf.zero_shifts, sorted(hopf.at_zero_shifts[-1])    # q + 1 and 2 q + 2
    ((-1,), [((0, 1), (1, 1)), ((0, 2), (1, 2))])
    >>> hopf.far                                             # C = 2 q, A = q and B = q^(-1)
    frozenset({FarTriple(pure=((1, 2),), raised=((1, 1),), lowered=((-1, 1),))})
    """
    n_strands, crossings, components = numbered_plat(diagram)
    rot = diagram.rot() if isinstance(diagram, GridDiagram) else [knot['rot'] for knot in diagram.knots]
    if len(components) != 2 or any(rot):
        raise ValueError("The shifts of one Maslov potential are used for links with two components of rotation number "
                         f"0, and this link has the rotation numbers {rot}")
    # The flips of a plat are part of the potentials that it gets by itself. They change no differential over F_2
    flips = diagram.orientation_flips if isinstance(diagram, PlatDiagram) else None
    pd = PlatDiagram(n_strands, list(crossings), orientation_flips=flips, lazy_disks=True)
    pd.set_lch(lazy_augs=True, lazy_bilin=True, max_terms=MAX_TERMS)
    second = components.index(1)
    raised: list[int] = []
    lowered: list[int] = []
    largest_degree = 0
    for generator in pd.lch_generators:
        upper, lower = (end.knot_label == second for end in
                        (generator.chord.top_line_segment, generator.chord.bottom_line_segment))
        degree = int(generator.grading)
        largest_degree = max(largest_degree, abs(degree))
        if upper != lower:
            (raised if upper else lowered).append(degree)
    zero_shifts = tuple(sorted({-degree for degree in raised} | set(lowered)))
    far_shift = 2 * largest_degree + 1

    def potentials(shift: int) -> list[int]:
        return [shift if k == second else 0 for k in range(2)]

    counts = {shift: plat_count(pd, 2, maslov_shifts=potentials(shift)) for shift in (*zero_shifts, far_shift)}
    for shift, count in counts.items():
        if count > max_augmentations:
            raise SweepLimitError(f"The link has {count} augmentations at the shift {shift}, more than "
                                  f"max_augmentations = {max_augmentations}", 'max_augmentations',
                                  numbers=(count, max_augmentations), shift=shift)

    def polynomials(shift: int) -> frozenset[Polynomial]:
        if not counts[shift]:
            return frozenset()
        dga = pd.lch_dga_with_shifts(potentials(shift), aug_method='sweep', lazy_augs=True)
        return frozenset(_polynomial(homology_dimensions(poly).items()) for poly in dga.linearized_poincare_counts())

    far = frozenset(FarTriple(
        tuple(term for term in polynomial if abs(term[0]) <= largest_degree),
        _times_power(tuple(term for term in polynomial if term[0] > largest_degree), -far_shift),
        _times_power(tuple(term for term in polynomial if term[0] < -largest_degree), far_shift))
        for polynomial in polynomials(far_shift))
    return MixedShiftPolynomials(zero_shifts, far, {shift: polynomials(shift) for shift in zero_shifts},
                                 max(map(abs, raised + lowered), default=0))


def polynomials_at(link: MixedShiftPolynomials, shift: int) -> frozenset[Polynomial]:
    """P(shift): what was computed for a shift in Z, and otherwise C + q^shift A + q^(-shift) B for each triple of T.

    >>> hopf = mixed_shift_polynomials(PlatDiagram(4, [1, 1], lazy_disks=True))
    >>> polynomials_at(hopf, 1)    # q^2 + 2 q + q^(-2)
    frozenset({((-2, 1), (1, 2), (2, 1))})
    """
    if shift in link.at_zero_shifts:
        return link.at_zero_shifts[shift]
    return frozenset(_polynomial((*pure, *_times_power(raised, shift), *_times_power(lowered, -shift)))
                     for pure, raised, lowered in link.far)


# ---- two links ----

def matching_shifts(first: MixedShiftPolynomials, second: MixedShiftPolynomials, order: tuple[int, ...]) -> list[int]:
    """The integers d with |d| <= D + D' such that P(s) = P'(s + d) for every integer s, for the order (0, 1) of the
    components, or P(s) = P'(-s + d) for the order (1, 0). D and D' are the largest_mixed_degree of the two links.
    order[i] is the component of the second link that component i of the first one goes to.

    An empty list means that no integer d at all works, so that no Legendrian isotopy sends the components in this
    order. For if some d works, then one with |d| <= D + D' does:

    - If a triple of T has a mixed part that is not 0, then d moves the powers of the mixed parts of T', which lie
      between -D' and D', to those of T, which lie between -D and D.
    - Otherwise P(s) does not depend on s outside Z, and neither does P'(s) outside Z'. Say that |d| > D + D'. As Z lies
      between -D and D, and Z' between -D' and D', the shift of the second link that belongs to an s in Z is not in Z',
      and the other way round. So P and P' are constant and equal, and d = 0 works.

    For one d, the triples and the shifts in Z and Z' decide. At large s the terms of the three parts lie apart, so the
    equality for all large s says that d turns T' into T. Then it holds for every s such that neither s is in Z nor the
    shift of the second link that belongs to it is in Z'. The other s are finitely many, and are compared one by one.

    This argument has not been verified by a person."""
    if sorted(order) != [0, 1]:
        raise ValueError(f"The order of two components is (0, 1) or (1, 0), not {order}")
    exchanged = tuple(order) == (1, 0)
    bound = first.largest_mixed_degree + second.largest_mixed_degree

    def works(d: int) -> bool:
        if exchanged:
            far = {FarTriple(pure, _times_power(lowered, -d), _times_power(raised, d))
                   for pure, raised, lowered in second.far}
            shifts = {*first.zero_shifts, *(d - shift for shift in second.zero_shifts)}
        else:
            far = {FarTriple(pure, _times_power(raised, d), _times_power(lowered, -d))
                   for pure, raised, lowered in second.far}
            shifts = {*first.zero_shifts, *(shift - d for shift in second.zero_shifts)}
        return first.far == far and all(
            polynomials_at(first, shift) == polynomials_at(second, d - shift if exchanged else shift + d)
            for shift in shifts)

    return [d for d in range(-bound, bound + 1) if works(d)]
