"""Checks of the two-component links transcribed from the Chongchitmate-Ng atlas (data/atlas_two_component_links.json)
and of their conversion from grid diagrams to plats (grid_diagrams.py).

Each conversion is checked against things that do not come from the converter: the tb numbers printed in the atlas,
the Jones polynomials listed in the Knot Atlas, hand computations written out below, and linearized contact homology
of plats whose DGA is computed by hand in test_hand_computations.py. docs/atlas_links.md has the results.
"""
import logging
import unittest
from fractions import Fraction as F

import pytest

import legendrian_links as ll
from legendrian_links import atlas
from legendrian_links.grid_diagrams import GridDiagram, jones_polynomial_plat

logging.disable(logging.INFO)

# The Jones polynomials of the Knot Atlas (katlas.org/wiki/<link type>; for L10n56, whose page does not print it,
# katlas.org/wiki/Data:L10n56/Jones_Polynomial), {power of q: coefficient}, for one choice of orientation. The atlas
# links are unoriented, so a grid matches when one of its two relative orientations does. The Jones polynomial of m(L)
# is that of L with q -> 1/q.
KNOT_ATLAS_JONES = {
    'L2a1': {F(-5, 2): -1, F(-1, 2): -1},
    'L4a1': {F(-9, 2): -1, F(-5, 2): -1, F(-3, 2): 1, F(-1, 2): -1},
    'L5a1': {F(-7, 2): 1, F(-5, 2): -2, F(-3, 2): 1, F(-1, 2): -2, F(1, 2): 1, F(3, 2): -1},
    'L6a1': {F(-9, 2): -1, F(-7, 2): 1, F(-5, 2): -3, F(-3, 2): 2, F(-1, 2): -2, F(1, 2): 2, F(3, 2): -1},
    'L6a2': {F(-15, 2): -1, F(-13, 2): 1, F(-11, 2): -2, F(-9, 2): 2, F(-7, 2): -2, F(-5, 2): 1, F(-3, 2): -1},
    'L6a3': {F(-17, 2): -1, F(-15, 2): 1, F(-13, 2): -1, F(-11, 2): 1, F(-9, 2): -1, F(-5, 2): -1},
    'L7a1': {F(-5, 2): 1, F(-3, 2): -3, F(-1, 2): 3, F(1, 2): -5, F(3, 2): 4, F(5, 2): -4, F(7, 2): 3, F(9, 2): -1},
    'L7a2': {F(-17, 2): 1, F(-15, 2): -2, F(-13, 2): 3, F(-11, 2): -4, F(-9, 2): 3, F(-7, 2): -4, F(-5, 2): 2,
             F(-3, 2): -1},
    'L7a3': {F(-1, 2): -1, F(1, 2): 1, F(3, 2): -3, F(5, 2): 2, F(7, 2): -3, F(9, 2): 3, F(11, 2): -2, F(13, 2): 1},
    'L7a4': {F(-3, 2): -1, F(-1, 2): 1, F(1, 2): -3, F(3, 2): 3, F(5, 2): -3, F(7, 2): 2, F(9, 2): -2, F(11, 2): 1},
    'L7a5': {F(-11, 2): 1, F(-9, 2): -2, F(-7, 2): 2, F(-5, 2): -4, F(-3, 2): 3, F(-1, 2): -3, F(1, 2): 2, F(3, 2): -1},
    'L7a6': {F(-1, 2): -1, F(1, 2): 1, F(3, 2): -2, F(5, 2): 2, F(7, 2): -3, F(9, 2): 2, F(11, 2): -2, F(13, 2): 1},
    'L7n1': {F(-15, 2): 1, F(-13, 2): -1, F(-9, 2): -1, F(-5, 2): -1},
    'L7n2': {F(-11, 2): 1, F(-9, 2): -1, F(-7, 2): 1, F(-5, 2): -2, F(-3, 2): 1, F(-1, 2): -2},
    'L8n1': {F(-11, 2): -2, F(-9, 2): 2, F(-7, 2): -2, F(-5, 2): 2, F(-3, 2): -2, F(-1, 2): 1, F(1, 2): -1},
    'L8n2': {F(-7, 2): -1, F(-5, 2): 1, F(-3, 2): -1, F(-1, 2): 1, F(1, 2): -2, F(3, 2): 1, F(5, 2): -1},
    'L9n1': {F(-19, 2): 1, F(-17, 2): -1, F(-15, 2): 2, F(-13, 2): -3, F(-11, 2): 1, F(-9, 2): -2, F(-7, 2): 1,
             F(-5, 2): -1},
    'L9n2': {F(-15, 2): 1, F(-13, 2): -1, F(-11, 2): 2, F(-9, 2): -3, F(-7, 2): 2, F(-5, 2): -3, F(-3, 2): 2,
             F(-1, 2): -2},
    'L9n3': {F(-15, 2): 1, F(-13, 2): -1, F(-11, 2): 1, F(-9, 2): -1, F(-7, 2): 1, F(-5, 2): -2, F(-1, 2): -1},
    'L9n4': {F(-21, 2): 1, F(-15, 2): -1, F(-11, 2): -1, F(-7, 2): -1},
    'L9n5': {F(-17, 2): 1, F(-15, 2): -1, F(-13, 2): 2, F(-11, 2): -3, F(-9, 2): 3, F(-7, 2): -3, F(-5, 2): 1,
             F(-3, 2): -2},
    'L9n6': {F(-17, 2): 1, F(-15, 2): -2, F(-13, 2): 4, F(-11, 2): -4, F(-9, 2): 4, F(-7, 2): -5, F(-5, 2): 2,
             F(-3, 2): -2},
    'L9n7': {F(-19, 2): 2, F(-17, 2): -3, F(-15, 2): 3, F(-13, 2): -4, F(-11, 2): 3, F(-9, 2): -3, F(-7, 2): 1,
             F(-5, 2): -1},
    'L9n8': {F(-13, 2): 2, F(-11, 2): -3, F(-9, 2): 4, F(-7, 2): -5, F(-5, 2): 3, F(-3, 2): -4, F(-1, 2): 2,
             F(1, 2): -1},
    'L9n9': {F(-21, 2): 1, F(-19, 2): -1, F(-17, 2): 1, F(-15, 2): -1, F(-11, 2): -1, F(-5, 2): -1},
    'L9n10': {F(-9, 2): -2, F(-7, 2): 3, F(-5, 2): -5, F(-3, 2): 5, F(-1, 2): -5, F(1, 2): 4, F(3, 2): -3, F(5, 2): 1},
    'L9n11': {F(-13, 2): 1, F(-11, 2): -3, F(-9, 2): 3, F(-7, 2): -4, F(-5, 2): 3, F(-3, 2): -3, F(-1, 2): 2,
              F(1, 2): -1},
    'L9n12': {F(-5, 2): -1, F(-1, 2): -1, F(1, 2): -1, F(3, 2): 1, F(5, 2): -1, F(7, 2): 1, F(9, 2): -1, F(11, 2): 1},
    'L9n13': {F(-13, 2): -1, F(-11, 2): 2, F(-9, 2): -2, F(-7, 2): 3, F(-5, 2): -4, F(-3, 2): 2, F(-1, 2): -3,
              F(1, 2): 1},
    'L9n14': {F(-5, 2): -1, F(-3, 2): 1, F(-1, 2): -2, F(1, 2): 1, F(3, 2): -2, F(5, 2): 1, F(7, 2): -1, F(9, 2): 1},
    'L9n15': {F(-11, 2): -1, F(-7, 2): -1},
    'L9n16': {F(-13, 2): -1, F(-11, 2): 1, F(-9, 2): -2, F(-7, 2): 2, F(-5, 2): -3, F(-3, 2): 2, F(-1, 2): -2,
              F(1, 2): 1},
    'L9n17': {F(-17, 2): 1, F(-15, 2): -2, F(-13, 2): 3, F(-11, 2): -4, F(-9, 2): 4, F(-7, 2): -4, F(-5, 2): 2,
              F(-3, 2): -2},
    'L9n18': {F(-21, 2): -1, F(-15, 2): 1, F(-11, 2): -1, F(-7, 2): -1},
    'L9n19': {F(-19, 2): -1, F(-5, 2): -1},
    'L10n23': {F(1, 2): -1, F(3, 2): 1, F(5, 2): -3, F(7, 2): 2, F(9, 2): -3, F(11, 2): 2, F(13, 2): -2, F(15, 2): 2},
    'L10n24': {F(-5, 2): -1, F(-3, 2): 2, F(-1, 2): -3, F(1, 2): 2, F(3, 2): -3, F(5, 2): 2, F(7, 2): -2, F(9, 2): 1},
    'L10n34': {F(1, 2): -3, F(3, 2): 3, F(5, 2): -4, F(7, 2): 4, F(9, 2): -4, F(11, 2): 3, F(13, 2): -2, F(15, 2): 1},
    'L10n42': {F(1, 2): -1, F(3, 2): 1, F(5, 2): -2, F(7, 2): 1, F(9, 2): -2, F(11, 2): 1, F(13, 2): -1, F(15, 2): 1},
    'L10n44': {F(-15, 2): 1, F(-13, 2): -2, F(-11, 2): 2, F(-9, 2): -3, F(-7, 2): 3, F(-5, 2): -3, F(-3, 2): 2,
               F(-1, 2): -2},
    'L10n45': {F(-7, 2): -1, F(-3, 2): -1, F(-1, 2): 1, F(1, 2): -1, F(3, 2): 1, F(5, 2): -1},
    'L10n46': {F(-15, 2): -2, F(-13, 2): 2, F(-11, 2): -3, F(-9, 2): 4, F(-7, 2): -3, F(-5, 2): 2, F(-3, 2): -2},
    'L10n54': {F(1, 2): -1, F(3, 2): 1, F(5, 2): -2, F(7, 2): 2, F(9, 2): -2, F(11, 2): 1, F(13, 2): -2, F(15, 2): 1},
    'L10n56': {F(-11, 2): 1, F(-9, 2): -1, F(-5, 2): -1, F(1, 2): -1, F(3, 2): 1, F(5, 2): -1},
    'L10n57': {F(-9, 2): 1, F(-7, 2): -1, F(-3, 2): -1, F(-1, 2): -1, F(5, 2): 1, F(7, 2): -1},
    'L11n119': {F(3, 2): -3, F(5, 2): 4, F(7, 2): -7, F(9, 2): 7, F(11, 2): -7, F(13, 2): 6, F(15, 2): -4, F(17, 2): 2},
    'L11n132': {F(-21, 2): 1, F(-19, 2): -1, F(-17, 2): 1, F(-15, 2): -1, F(-13, 2): 1, F(-11, 2): -1, F(-7, 2): -1,
                F(-5, 2): -1},
    'L11n133': {F(-25, 2): 1, F(-23, 2): -1, F(-21, 2): 1, F(-19, 2): -1, F(-13, 2): -1, F(-9, 2): -1},
    'L11n139': {F(-3, 2): -1, F(1, 2): -1, F(7, 2): -1, F(9, 2): 1, F(11, 2): -1, F(13, 2): 1},
    'L11n140': {F(-17, 2): 2, F(-15, 2): -3, F(-13, 2): 4, F(-11, 2): -6, F(-9, 2): 5, F(-7, 2): -5, F(-5, 2): 3,
                F(-3, 2): -2},
    'L11n148': {F(-11, 2): -1, F(-5, 2): -1, F(-3, 2): 1, F(-1, 2): -2, F(1, 2): 1, F(3, 2): -1, F(5, 2): 1},
    'L11n204': {F(-23, 2): -1, F(-21, 2): 1, F(-13, 2): -1, F(-9, 2): -1},
    'L11n205': {F(-17, 2): -1, F(-7, 2): -1},
    'L11n218': {F(-3, 2): -1, F(-1, 2): 1, F(1, 2): -1, F(5, 2): -1, F(7, 2): -1, F(9, 2): 1, F(11, 2): -1,
                F(13, 2): 1},
    'L11n219': {F(-1, 2): -1, F(3, 2): -1, F(5, 2): 1, F(7, 2): -2, F(9, 2): 1, F(11, 2): -1, F(13, 2): 1},
    'L11n226': {F(-15, 2): 1, F(-13, 2): -1, F(-3, 2): -1, F(1, 2): -1},
}

# Links whose Jones polynomial, in either orientation, cannot tell them from their mirror. For these the Jones check
# confirms the link type up to mirror only, and the chirality rests on the tb numbers matching the atlas.
JONES_BLIND_TO_MIRROR = {'L2a1', 'L6a2', 'L9n15', 'L9n19', 'L10n46', 'L11n205'}

# The atlas prints these tb pairs next to the two m(L4a1) diagrams in the opposite order to the grids drawn there.
SWAPPED_LABELS = {'m(L4a1)_1', 'm(L4a1)_2'}

# The atlas prints (tb1, tb2) = (-3, -1) next to this diagram, but its red component has tb -1 and its blue one -3.
SWAPPED_COMPONENTS = {'m(L10n57)_1'}

# The second L10n57 diagram has the Jones polynomial of m(L10n57), not of L10n57, in both orientations.
MIRROR_OF_ITS_LABEL = {'L10n57_2'}


def mirror(jones):
    return {-p: c for p, c in jones.items()}


def base_type(link_type):
    return link_type[2:-1] if link_type.startswith('m(') else link_type


class TestAtlasData(unittest.TestCase):

    def test_tb_matches_the_atlas(self):
        for name, e in atlas.ATLAS_LINKS.items():
            tb = GridDiagram(e['grid']).tb()
            self.assertEqual(tb, e['tb'], name)
            if name in SWAPPED_LABELS:
                self.assertNotEqual(tb, e['atlas_tb'], name)
            elif name in SWAPPED_COMPONENTS:
                self.assertEqual(tb, e['atlas_tb'][::-1], name)
            else:
                self.assertEqual(tb, e['atlas_tb'], name)
        printed = sorted(atlas.ATLAS_LINKS[n]['atlas_tb'] for n in SWAPPED_LABELS)
        computed = sorted(atlas.ATLAS_LINKS[n]['tb'] for n in SWAPPED_LABELS)
        self.assertEqual(printed, computed)

    def test_stored_invariants_and_plats_are_reproduced(self):
        for name, e in atlas.ATLAS_LINKS.items():
            g = GridDiagram(e['grid'])
            self.assertEqual(g.rot(), e['rot'], name)
            self.assertEqual(g.linking_number(), e['linking_number'], name)
            self.assertEqual(list(g.to_plat()), [e['n_strands'], e['front_crossings'], e['cusp_pair_components']],
                             name)

    def test_plat_code_agrees_with_the_grid(self):
        """The plat code's tb, rot and linking number of each converted plat are the grid's."""
        for name, e in atlas.ATLAS_LINKS.items():
            pd = atlas.plat(name, lazy_disks=True)
            to_grid = atlas.grid_component_of_knot(name, pd)
            by_grid = sorted(to_grid, key=to_grid.get)
            self.assertEqual([pd.knots[k]['tb'] for k in by_grid], e['tb'], name)
            # The components are unoriented; the grid and the plat code may orient one differently, which flips
            # the sign of its rot (this happens for m(L10n23)_1, whose grid starts at a corner that is not the
            # left-most cusp of its red component).
            self.assertEqual([abs(pd.knots[k]['rot']) for k in by_grid], [abs(r) for r in e['rot']], name)
            self.assertEqual(abs(pd.linking_matrix[(0, 1)]), abs(e['linking_number']), name)

    def test_jones_polynomial_matches_the_knot_atlas(self):
        for name, e in atlas.ATLAS_LINKS.items():
            link_type = e['link_type']
            expected = KNOT_ATLAS_JONES[base_type(link_type)]
            wrong = mirror(expected)
            if link_type.startswith('m('):
                expected, wrong = wrong, expected
            if name in MIRROR_OF_ITS_LABEL:
                expected, wrong = wrong, expected
            n, crossings = e['n_strands'], e['front_crossings']
            jones = [jones_polynomial_plat(n, crossings), jones_polynomial_plat(n, crossings, flip=[1])]
            self.assertIn(expected, jones, name)
            if base_type(link_type) not in JONES_BLIND_TO_MIRROR:
                self.assertNotIn(wrong, jones, name)


class TestJonesPolynomial(unittest.TestCase):
    """The Jones polynomial of a plat, checked on links whose Jones polynomial is well known."""

    def test_unknot(self):
        self.assertEqual(jones_polynomial_plat(2, []), {0: 1})
        self.assertEqual(jones_polynomial_plat(4, [1]), {0: 1})

    def test_right_handed_trefoil(self):
        self.assertEqual(jones_polynomial_plat(4, [1, 1, 1]), {1: 1, 3: 1, 4: -1})

    def test_hopf_link(self):
        """The two orientations of the Hopf link have linking numbers -1 and +1 and Jones polynomials
        -q^(-5/2) - q^(-1/2) and -q^(1/2) - q^(5/2)."""
        both = [jones_polynomial_plat(4, [1, 1]), jones_polynomial_plat(4, [1, 1], flip=[1])]
        self.assertCountEqual(both, [{F(-5, 2): -1, F(-1, 2): -1}, {F(1, 2): -1, F(5, 2): -1}])


class TestHandConversions(unittest.TestCase):

    def test_hopf_link_grid_to_plat(self):
        """L2a1, the Hopf link: red (0,0), (2,0), (2,2), (0,2) and blue (1,1), (3,1), (3,3), (1,3).

        Front x = column + row, z = column - row. Red is a diamond with its left cusp at (x, z) = (0, 0) (the NW
        corner (0,0)), its right cusp at (4, 0) (the SE corner (2,2)), and smoothed corners at (2, 2) and (2, -2).
        Blue is the same diamond moved 2 to the right: cusps at (2, 0) and (6, 0), corners at (4, 2) and (4, -2).
        On 2 < x < 4 the strands are, from the top, red upper z = 4 - x, blue upper z = x - 2, blue lower z = 2 - x,
        red lower z = x - 4. Red upper meets blue upper at x = 3 (z = 1), and blue lower meets red lower at x = 3
        (z = -1); red upper and blue lower, and blue upper and red lower, never meet.

        Sweeping left to right, with positions counted from the top:
            x = 0: left cusp at 0 (red);
            x = 2: left cusp at 1 (blue, between the red strands);
            x = 3: crossings at 0 and 2;
            x = 4: right cusp at 1 (red, whose strands are now in positions 1 and 2);
            x = 6: right cusp at 0 (blue).
        No cusp slides past a crossing (each would have to cross a strand it touches). To make a plat, the blue left
        cusp waits at positions 2, 3 below the red one and moves up past the red lower strand: crossing 1, then 2.
        The red right cusp (positions 1, 2) moves down past blue lower strand: crossing 2, then 1. So the plat is
            4 strands, crossings [1, 2, 0, 2, 2, 1], cusp pairs (red, blue).
        """
        self.assertEqual(GridDiagram(atlas.ATLAS_LINKS['L2a1_1']['grid']).to_plat(), (4, [1, 2, 0, 2, 2, 1], [0, 1]))

    def test_first_m_L4a1_grid_by_hand(self):
        """The first m(L4a1) diagram of the atlas, printed with (-2, -2). Red (0,0), (2,0), (2,3), (5,3), (5,5),
        (3,5), (3,2), (0,2); blue (1,1), (4,1), (4,4), (1,4).

        Blue is a square: no self crossings and one SE corner, (4,4), so tb = 0 - 1 = -1.
        Red corners: (0,0) NW, (2,0) NE, (2,3) SW, (5,3) NE, (5,5) SE, (3,5) SW, (3,2) NE, (0,2) SW, so one right
        cusp. Red crosses itself where column 2 (rows 0 to 3, going down) passes over row 2 (columns 3 to 0, going
        left), and where column 3 (rows 5 to 2, going up) passes over row 3 (columns 2 to 5, going right). With the
        over strand going down and the under strand going left, over x under = (0, -1) x (-1, 0) = -1: negative.
        With the over strand going up and the under strand going right, (0, 1) x (1, 0) = -1: negative. So red has
        writhe -2 and tb = -2 - 1 = -3.

        Red has one left and one right cusp. At the NW corner (0,0) red arrives from (0,2) along the vertical edge, the
        lower branch, so it goes up through the cusp; at the SE corner (5,5) it arrives from (5,3) along the vertical
        edge, the upper branch, so it goes down. rot = (1 - 1) / 2 = 0. Blue: up at (1,1), arriving from (1,4);
        down at (4,4), arriving from (4,1). rot = 0.

        So this diagram has (tb1, tb2) = (-3, -1), and the second has (-2, -2): the printed labels are swapped.
        """
        g = GridDiagram(atlas.ATLAS_LINKS['m(L4a1)_1']['grid'])
        self.assertEqual(g.tb(), [-3, -1])
        self.assertEqual(g.rot(), [0, 0])
        self.assertEqual(GridDiagram(atlas.ATLAS_LINKS['m(L4a1)_2']['grid']).tb(), [-2, -2])

    def test_L6a3_rotation_numbers_by_hand(self):
        """The atlas says its two L6a3 links with (tb1, tb2) = (-3, -3) differ in rotation number.

        Second diagram, red (0,0), (2,0), (2,6), (4,6), (4,4), (6,4), (6,2), (0,2), oriented in this order. Cusps:
        NW (0,0) arriving vertically (up), SE (4,6) arriving horizontally (up), NW (4,4) arriving vertically (up),
        SE (6,4) arriving horizontally (up). Four up cusps: rot = (0 - 4) / 2 = -2.
        Blue (1,1), (7,1), (7,3), (5,3), (5,5), (3,5), (3,7), (1,7): NW (1,1) arriving vertically (up); SE (7,3),
        (5,5), (3,7) arriving vertically (down); NW (5,3), (3,5) arriving horizontally (down). rot = (5 - 1) / 2 = 2.
        So (rot1, rot2) = (-2, 2), and the first diagram has (0, 0). Reversing orientations changes signs only, so
        the two links differ.
        """
        self.assertEqual(GridDiagram(atlas.ATLAS_LINKS['L6a3_2']['grid']).rot(), [-2, 2])
        self.assertEqual(GridDiagram(atlas.ATLAS_LINKS['L6a3_1']['grid']).rot(), [0, 0])


class TestLinearizedHomology(unittest.TestCase):
    """The converted plats against plats of the same Legendrian links whose DGAs are computed by hand in
    test_hand_computations.py. The degrees of mixed chords depend on a choice of offset between the components'
    Maslov potentials, so the comparison is of the linearized polynomials over a range of offsets, up to a
    translation of the offset."""

    def profile(self, pd, shifts):
        pd.set_lch(lazy_augs=True, lazy_bilin=True, coeff_mod=2)
        return atlas.lin_polys_by_mixed_shift(pd, 1, shifts)

    def test_translations_need_three_offsets(self):
        """A translation counts only when at least three offsets are compared, which a constant profile shows."""
        constant = dict.fromkeys(range(4), (1, ['q']))
        self.assertEqual(atlas.same_up_to_translation(constant, constant), [-1, 0, 1])
        self.assertEqual(atlas.same_up_to_translation({0: (1, ['q']), 1: (1, ['q'])}, constant), [])

    def test_hopf_link(self):
        """The Hopf link of the atlas against [1, 1] (test_hand_computations.test_hopf_link). The hand DGA has
        d{3} = -{1}{2}, d{4} = -{2}{1} at t = -1, so at the plat code's offset LCH has Poincare polynomial
        q^-1 + 3q, and shifting moves the mixed chords: q^(-1-s) + q^(1+s) + 2q."""
        hand = self.profile(ll.PlatDiagram(4, [1, 1], lazy_disks=False, lazy_lch=True, lazy_rsft=True), range(-3, 4))
        self.assertEqual(hand[0][1], ['3*q + 1/q'])
        converted = self.profile(atlas.plat('L2a1_1'), range(-3, 4))
        self.assertIn(1, atlas.same_up_to_translation(hand, converted))

    @pytest.mark.slow
    def test_two_four_torus_link(self):
        """L4a1 of the atlas against [1, 1, 1, 1] (test_hand_computations.test_two_four_torus_link), whose hand
        Poincare polynomial at the code's offset is 2q^-1 + 4q."""
        hand = self.profile(ll.PlatDiagram(4, [1, 1, 1, 1], lazy_disks=False, lazy_lch=True, lazy_rsft=True),
                            range(-2, 3))
        self.assertEqual(hand[0][1], ['4*q + 2/q'])
        converted = self.profile(atlas.plat('L4a1_1'), range(-2, 3))
        self.assertIn(1, atlas.same_up_to_translation(hand, converted))


    @pytest.mark.slow
    def test_the_two_L6a1_links_differ(self):
        """The atlas says linearized contact homology tells its two L6a1 links (both (tb1, tb2) = (-1, -1)) apart.
        Their linearized polynomials disagree at every relative offset: the first has q^2 + 2q + 2 + q^-2 and
        q^2 + q + 1 + q^-2 where the second has 2q + 4 and q + 3, and no translation of the offset lines them up."""
        first = self.profile(atlas.plat('L6a1_1'), range(-2, 5))
        second = self.profile(atlas.plat('L6a1_2'), range(-3, 4))
        self.assertEqual(atlas.same_up_to_translation(first, second), [])
        self.assertIn(['2*q + 4', 'q + 3'], [v[1] for v in second.values()])
        self.assertNotIn(['2*q + 4', 'q + 3'], [v[1] for v in first.values()])

    @pytest.mark.slow
    def test_L7a6_components_cannot_be_switched(self):
        """The atlas says (its one proven ✗ in the Legendrian Switch? column) that LCH shows the two components of
        L7a6 cannot be exchanged by a Legendrian isotopy. Exchanging them reflects the offset, s -> -s, so a
        switchable link has a profile symmetric about some offset. L7a6's is not: far from the middle it has
        q^(k+1) + 2q^k + 2q + 2q^-k + q^(-k-1) on one side and 2q^k + q^(k-1) + 2q + q^(1-k) + 2q^-k on the
        other, so no translation of the reflected profile matches it, however far out."""
        prof = self.profile(atlas.plat('L7a6_1'), range(-4, 5))
        self.assertEqual(atlas.same_up_to_translation(prof, {-s: v for s, v in prof.items()}), [])
        self.assertTrue(all(v[1] for v in prof.values()))

    @pytest.mark.slow
    def test_switchable_L7a4_link_has_a_symmetric_profile(self):
        """The second L7a4 diagram is marked ✓ (components can be switched): its profile is symmetric, about the
        offset halfway between the code's s = 0 and s = 1, where it has 2q + 1 + q^-1 and 3q + 2 + q^-1."""
        prof = self.profile(atlas.plat('L7a4_2'), range(-4, 5))
        # prof[s] = prof[1 - s]: the reflected profile matches after a translation by -1
        self.assertIn(-1, atlas.same_up_to_translation(prof, {-s: v for s, v in prof.items()}))
        self.assertEqual(prof[0][1], ['2*q + 1 + 1/q', '3*q + 2 + 1/q'])

    @pytest.mark.slow
    def test_L10n54_components_cannot_be_switched(self):
        """The atlas marks L10n54 (tb (-1, -1)) with ✗?10: believed not switchable, checked by its program on grids
        up to size 10, not proved. LCH proves it, as for L7a6: far from the middle the profile has
        q^k + 3q^(k-1) + 2q + 3q^(1-k) + q^-k on one side and 3q^(k+1) + q^k + 2q + q^-k + 3q^(-k-1) on the other,
        so no translation of the reflected profile matches it. Takes about 5 minutes (688 augmentations at one
        offset)."""
        prof = self.profile(atlas.plat('L10n54_1'), range(-4, 5))
        self.assertEqual(atlas.same_up_to_translation(prof, {-s: v for s, v in prof.items()}), [])
        self.assertTrue(all(v[1] for v in prof.values()))

    def test_mixed_shift_coefficients(self):
        """The prime is the DGA's. A DGA mod 2 has lost the signs needed mod 3, and an odd shift breaks them."""
        pd = atlas.plat('m(L5a1)_1')
        pd.set_lch(coeff_mod=2, lazy_augs=True, lazy_bilin=True)
        self.assertEqual(atlas.lin_polys_by_mixed_shift(pd, 1, [0, 1]),
                         atlas.lin_polys_by_mixed_shift(pd, 1, [0, 1], coeff_mod=2))
        with self.assertRaisesRegex(ValueError, 'over Z/2'):
            atlas.lin_polys_by_mixed_shift(pd, 1, [0], coeff_mod=3)
        mod_3 = {}
        for coeff_mod in (0, 3):
            pd.set_lch(coeff_mod=coeff_mod, lazy_augs=True, lazy_bilin=True)
            mod_3[coeff_mod] = atlas.lin_polys_by_mixed_shift(pd, 1, [-2, 0, 2], coeff_mod=3)
            with self.assertRaisesRegex(ValueError, 'even'):
                atlas.lin_polys_by_mixed_shift(pd, 1, [1], coeff_mod=3)
        self.assertEqual(mod_3[0], mod_3[3])


if __name__ == '__main__':
    unittest.main()
