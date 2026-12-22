"""The data of algebra/l_infinity.py for a plat: its cyclic lists of chord ends, its gradings, and the Hamiltonian h of
Ng, An L-infinity structure for Legendrian contact homology (arXiv:2311.14614v2), read from the disks of the diagram.

Numbering. a_k is pd.chords[k - 1], and b_i is the base point of component i - 1. So t_i here is the variable t_{i-1} of
the LCH DGA.

Words (Definition 2.12). A disk gives the word of its counterclockwise boundary: p_j or q_j at a corner, by the label
of the quadrant that the disk fills, and t_i or t_i^-1 where it passes the base point of component i - 1 along or
against the orientation. The left and right quadrants of a crossing are labelled p, the top and bottom ones q. A
DiskCorner is named after the side of the disk where the crossing lies, so the disk fills the opposite quadrant:

    corner    fills     letter    the boundary leaves along
    'l'       right     p         top_line_segment, to the right
    'r'       left      p         top_line_segment, to the left
    'd'       top       q         bottom_line_segment, to the right
    'u'       bottom    q         bottom_line_segment, to the left

Signs (Definition 2.15). The sign of a disk is the product of a sign for every corner, times +1 if the boundary leaves
the last corner of the word along the orientation of the link and -1 if against it. The signs of the corners (Figure 6):

- negative crossing (|q_j| odd): +1 for a q quadrant; for a p quadrant +1 if the boundary leaves the corner along the
  orientation, else -1;
- positive crossing (|q_j| even): -1 for both p quadrants; -1 for the q quadrant on the right of the direction of travel
  of the two strands, and +1 for the other one.

These are not the signs of the LCH differential (DiskCorner.set_lch_orientation). The differential of set_lch, with its
generators made to commute, becomes l_1 after q_j -> -q_j for every chord of even degree.
"""
from __future__ import annotations

from typing import TYPE_CHECKING

from .algebra import aug_category
from .algebra.l_infinity import BasePoint, ChordEnd, Letter, LInfinityAlgebra, PointedLinkData, Word

if TYPE_CHECKING:
    from legendrian_links.disks import Disk, DiskCorner
    from legendrian_links.front import Chord
    from legendrian_links.plat_diagram import PlatDiagram


def pointed_link_data(pd: PlatDiagram) -> PointedLinkData:
    """The pointed Legendrian link of a plat in R^3, with one base point on each component. ValueError for a diagram
    with 1-handles or one built with lazy_disks=True, which has no disks."""
    if pd.has_one_handles():
        raise ValueError("The L-infinity operations are for links in R^3, without 1-handles")
    if pd.lazy_disks:
        raise ValueError("The L-infinity operations need the disks: build the PlatDiagram with lazy_disks=False")
    return PointedLinkData(
        components=tuple(_component(pd, label) for label in range(pd.n_components)),
        chord_degrees=tuple(_chord_degree(chord) for chord in pd.chords),
        base_point_degrees=tuple(int(knot['maslov_mismatch']) for knot in pd.knots),
        hamiltonian=_hamiltonian(pd))


def l_infinity_algebra(pd: PlatDiagram) -> LInfinityAlgebra:
    """The L-infinity operations of a plat in R^3; see pointed_link_data for the numbering and the diagrams refused."""
    return LInfinityAlgebra(pointed_link_data(pd))


def _component(pd: PlatDiagram, label: int) -> tuple[ChordEnd | BasePoint, ...]:
    """The base point and the chord ends of a component along its orientation, from its base point on. The base point
    is on the segment in column 0 that has the t label, and no chord is in that column."""
    ends = {}
    for number, chord in enumerate(pd.chords, 1):
        ends[id(chord.top_line_segment)] = ChordEnd(number, True)
        ends[id(chord.bottom_line_segment)] = ChordEnd(number, False)
    start = next(ls for ls in pd.knots[label]['line_segments'] if ls.t_label)
    marks: list[ChordEnd | BasePoint] = [BasePoint(label + 1)]
    segment = pd.get_next_line_segment(start)
    while segment is not start:
        if id(segment) in ends:
            marks.append(ends[id(segment)])
        segment = pd.get_next_line_segment(segment)
    return tuple(marks)


def _chord_degree(chord: Chord) -> int:
    """|q_j|: the Maslov potential of the upper strand minus that of the lower one. It is even exactly at a positive
    crossing (Section 2.4), which the signs of the disks rely on."""
    upper, lower = chord.top_line_segment.maslov_potential, chord.bottom_line_segment.maslov_potential
    if upper is None or lower is None:
        raise RuntimeError(f"The strands of chord {chord} have no Maslov potentials")
    degree = upper - lower
    if (degree % 2 == 0) != (chord.sign == 1):
        raise RuntimeError(f"Chord {chord} has degree {degree} but crossing sign {chord.sign}")
    return int(degree)


def _hamiltonian(pd: PlatDiagram) -> tuple[tuple[int, Word], ...]:
    """The signed words of the disks of a plat."""
    number = {id(chord): k for k, chord in enumerate(pd.chords, 1)}
    t_letters = {aug_category.t_letter(j): Letter('t', j + 1) for j in range(pd.n_components)}
    t_letters |= {aug_category.t_inverse_letter(j): Letter('t', j + 1, -1) for j in range(pd.n_components)}
    output = []
    for disk in pd.disks:
        # A disk passes base points only at its left end, between the last and the first entry of disk_corners.
        base_points = [t_letters[letter] for letter in pd._base_point_letters(disk)]
        corners = [Letter('p' if corner.corner in 'lr' else 'q', number[id(corner.chord)])
                   for corner in disk.disk_corners]
        output.append((_disk_sign(disk), tuple(base_points + corners)))
    return tuple(output)


def _leaves_along_orientation(corner: DiskCorner) -> bool:
    """Does the counterclockwise boundary of the disk leave the corner along the orientation of the link?"""
    is_p = corner.corner in 'lr'
    segment = corner.chord.top_line_segment if is_p else corner.chord.bottom_line_segment
    direction = 'r' if corner.corner in 'ld' else 'l'
    return segment.orientation == direction


def _corner_sign(corner: DiskCorner) -> int:
    """The sign of a corner of a disk of h (Figure 6)."""
    is_p = corner.corner in 'lr'
    if corner.chord.sign == -1:
        return -1 if is_p and not _leaves_along_orientation(corner) else 1
    if is_p:
        return -1
    # The bottom quadrant ('u') is on the right of strands that travel to the right, the top one ('d') of strands that
    # travel to the left.
    right_of_travel = 'u' if corner.chord.top_line_segment.orientation == 'r' else 'd'
    return -1 if corner.corner == right_of_travel else 1


def _disk_sign(disk: Disk) -> int:
    """The sign of a disk in h, for its word that ends with the last entry of disk_corners (Definition 2.15)."""
    sign = 1 if _leaves_along_orientation(disk.disk_corners[-1]) else -1
    for corner in disk.disk_corners:
        sign *= _corner_sign(corner)
    return sign
