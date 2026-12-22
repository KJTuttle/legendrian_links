import itertools
import unittest

import numpy as np
import sympy

import legendrian_links as ll
from helpers import apply_differential, at_t_equals_1, mod_2, poly_equal, term_degree


class TestOneHandles(unittest.TestCase):
    """Internal 1-handle generators c^p_{ij;l} and C0 corners, following Ekholm-Ng (arXiv:1307.8436, section 2)."""

    @staticmethod
    def _pd(n_strands, front_crossings, num_strands_per_handle, coeff_mod=0, orientation_flips=None,
            handle_max_degree=1):
        pd = ll.PlatDiagram(
            n_strands=n_strands, front_crossings=front_crossings, num_one_handle=len(num_strands_per_handle),
            num_strands_per_handle=num_strands_per_handle, orientation_flips=orientation_flips, lazy_lch=True,
            handle_max_degree=handle_max_degree)
        pd.set_lch(coeff_mod=coeff_mod, lazy_augs=True, lazy_bilin=True)
        return pd

    @staticmethod
    def _c0_generators(pd):
        return {(g.i, g.j, g.handle_index): g for g in pd.handle_generators.values() if g.p == 0}

    def _assert_homogeneous(self, pd):
        """Every monomial of d(a) must have degree |a| - 1, with |t_j| = pd.t_gradings[t_j]. Returns the number of
        monomials checked."""
        gradings = {**pd.lch_dga.gradings, **pd.t_gradings}
        n_terms = 0
        for g, d in pd.lch_dga.differentials.items():
            for term in sympy.Add.make_args(sympy.expand(d.expression)):
                if term == 0:
                    continue
                n_terms += 1
                self.assertEqual(
                    term_degree(term, gradings), gradings[g] - 1,
                    f"term {term} of d({g}) has wrong degree; |{g}|={gradings[g]}")
        return n_terms

    def _d_squared_nonzero(self, pd):
        """Generators g with d(d(g)) != 0 over Z/2, using the code's differential. Since d^2 = 0 does not use
        gradings or expected outputs, it checks the placement and labels of the C0 corners and d(C0) independently."""
        diff = {g: sympy.sympify(d.expression) for g, d in pd.lch_dga.differentials.items()}
        return [g for g in diff if mod_2(apply_differential(diff[g], diff)) != 0]

    def test_c0_generators(self):
        pd = self._pd(4, [1, 1, 1], [2])
        c0s = self._c0_generators(pd)
        self.assertEqual([str(g) for g in c0s.values()], ['C0_0_1_0'])
        c0 = c0s[(0, 1, 0)].symbol
        self.assertFalse(c0.is_commutative)
        self.assertIn(c0, pd.lch_dga.gradings)
        # |c^0_{ij}| = m(i) - m(j) - 1
        m = pd.handle_potentials[0]
        self.assertEqual(pd.lch_dga.gradings[c0], m[0] - m[1] - 1)
        self.assertEqual(pd.lch_dga.differentials[c0].expression, 0)

    def test_c0_generators_for_each_pair_and_handle(self):
        self.assertEqual(
            sorted(str(g) for g in self._c0_generators(self._pd(7, [], [3, 2])).values()),
            ['C0_0_1_0', 'C0_0_2_0', 'C0_1_2_0', 'C0_3_4_1'])
        self.assertEqual(self._c0_generators(self._pd(4, [1], [1, 1])), {})

    def test_c0_word_order(self):
        """C0 sits in the word where the disk meets the handle, which can be in the middle."""
        pd = self._pd(6, [1, 1, 4, 3, 4, 2, 3, 3], [4])
        symbols = {str(s): s for s in pd.lch_dga.symbols}
        d_11 = at_t_equals_1(pd, pd.lch_dga.differentials[symbols['{11}']].expression)
        terms = sympy.Add.make_args(d_11)
        middle = symbols['{1}'] * symbols['C0_2_3_0'] * symbols['{4}']
        self.assertIn(middle, terms)
        self.assertNotIn(symbols['C0_2_3_0'] * symbols['{1}'] * symbols['{4}'], terms)
        self.assertNotIn(symbols['{1}'] * symbols['{4}'] * symbols['C0_2_3_0'], terms)

    def test_c0_between_top_and_bottom_corners(self):
        """Counterclockwise from a positive corner at the right: top corners right to left, then the handle at x=0,
        then bottom corners left to right. Symmetrically for a positive corner at the left and the handle at x=max."""
        n_checked = 0
        for n, fc, hs in [(6, [1, 1, 4, 3, 4, 2, 3, 3], [4]), (6, [1, 4, 4, 4, 2, 3, 0, 4], [4]),
                          (5, [2, 1, 3, 0, 2, 3, 1], [3]), (6, [0, 2, 1, 3, 2, 4, 1], [2, 2])]:
            pd = self._pd(n, fc, hs)
            for d in pd.disks:
                ends = [ds for ds in d.disk_segments if ds.ends_on_one_handle]
                if not d.is_lch() or not ends:
                    continue
                self.assertEqual(len(ends), 1, "a plat disk meets a 1-handle at most once")
                end = ends[0]
                pos = d.pos_corners[0]
                segs = sorted(d.disk_segments, key=lambda ds: ds.x)
                top = [pd.get_lch_generator_from_chord(ds.disk_corner.chord).symbol
                       for ds in reversed(segs) if ds.disk_corner is not None and ds.corner == 'u']
                bottom = [pd.get_lch_generator_from_chord(ds.disk_corner.chord).symbol
                          for ds in segs if ds.disk_corner is not None and ds.corner == 'd']
                c0 = pd.get_handle_generator(0, *pd._c0_label_of_disk_end(end)).symbol
                if end.x == 0:
                    self.assertEqual(pos.corner, 'r')
                    expected = top + [c0] + bottom
                else:
                    self.assertEqual(pos.corner, 'l')
                    expected = bottom + [c0] + top
                pos_chord, word = pd.get_lch_word(d)
                self.assertEqual(pos_chord, pos.chord)
                self.assertEqual(word, expected)
                n_checked += 1
        self.assertGreater(n_checked, 0)

    def test_right_end_c0_labels(self):
        """At x=max, y values must be sent through the handle (reversed pairing) to get strand labels.
        Naming the right end by its own y values gives C0_1_2_0 here, which has the wrong degree."""
        pd = self._pd(5, [2, 1, 3, 0, 2, 3, 1], [3])
        symbols = {str(s): s for s in pd.lch_dga.symbols}
        self.assertTrue(poly_equal(
            pd.lch_dga.differentials[symbols['{10}']].expression, 1 - symbols['C0_0_1_0']))
        self.assertEqual(pd.lch_dga.gradings[symbols['C0_0_1_0']], 0)
        self.assertEqual(pd.lch_dga.gradings[symbols['C0_1_2_0']], -2)
        self._assert_homogeneous(pd)

    def test_differentials_are_homogeneous(self):
        rng = np.random.default_rng(0)
        n_terms = 0
        n_right_ends = 0
        n_mismatched = 0
        for _ in range(60):
            hs = [[2], [3], [2, 2], [1, 2], [4], [3, 2]][rng.integers(6)]
            n = sum(hs) + int(rng.choice([0, 2, 4]))
            fc = [int(x) for x in rng.integers(0, n - 1, size=rng.integers(0, 9))]
            pd = self._pd(n, fc, hs)
            # With t variables this holds also when the Maslov potential does not close up (rot != 0)
            n_mismatched += any(knot['maslov_mismatch'] for knot in pd.knots)
            n_terms += self._assert_homogeneous(pd)
            n_right_ends += len([ds for d in pd.disks if d.is_lch()
                                 for ds in d.disk_segments if ds.ends_on_one_handle and ds.x != 0])
        self.assertGreater(n_terms, 100)
        self.assertGreater(n_right_ends, 10)
        self.assertGreater(n_mismatched, 10)

    def test_c0_differential(self):
        """d(c^0_{ij}) = sum_{i<m<j} sigma_i sigma_m c^0_{im} c^0_{mj}, sigma_i = (-1)^{m(i)} (Ekholm-Ng 2.3).
        This checks the code against the formula as we read it in the paper. d^2 = 0 cannot fix the signs on its own
        (other conventions differ by rescaling generators by -1).
        Diagram: 4 strands, all through one handle, no crossings, with component 2 reversed. Strand 2 then runs right
        to left through the handle, so its potential is odd: sigma = (+, +, -, +). The expected values are worked
        out by hand from that."""
        pd = self._pd(4, [], [4], orientation_flips=[False, False, True, False])
        c = {(i, j): g.symbol for (i, j, _), g in self._c0_generators(pd).items()}
        sigma = {y: (-1) ** (m % 2) for y, m in pd.handle_potentials[0].items()}
        self.assertEqual(sigma, {0: 1, 1: 1, 2: -1, 3: 1})
        d = {g: sympy.expand(pd.lch_dga.differentials[g].expression) for g in pd.lch_dga.symbols}
        for i, j in [(0, 1), (1, 2), (2, 3)]:
            self.assertEqual(d[c[(i, j)]], 0)
        self.assertEqual(d[c[(0, 2)]], c[(0, 1)] * c[(1, 2)])  # sigma_0 sigma_1 = +1
        self.assertEqual(d[c[(1, 3)]], -c[(1, 2)] * c[(2, 3)])  # sigma_1 sigma_2 = -1
        self.assertEqual(d[c[(0, 3)]], sympy.expand(c[(0, 1)] * c[(1, 3)] - c[(0, 2)] * c[(2, 3)]))

    def test_handle_differential_squares_to_zero_over_z(self):
        """The internal handle algebra (all c^p kept) is a sub-DGA, so d^2 = 0 there over Z with Leibniz signs.
        This checks sigma and the gradings together. test_d_squared_vanishes_over_z covers the crossings."""
        n_checked = 0
        n_checked_higher = 0
        for n, fc, hs, flips, max_degree in [
                (4, [], [4], None, 1), (5, [], [5], None, 1), (5, [2, 1, 3, 0, 2, 3, 1], [3], None, 1),
                (7, [0, 3, 5, 1], [3, 2], None, 1), (6, [1, 1, 4, 3, 4, 2, 3, 3], [4], None, 1),
                (8, [3, 5, 2, 6], [4, 2], None, 1), (4, [1, 1, 0], [4], [False, False, True], 1),
                (4, [], [4], [False, False, True, False], 1), (4, [], [2], [True, False, False], 5),
                (4, [], [4], [False, False, True, False], 4)]:
            pd = self._pd(n, fc, hs, orientation_flips=flips, handle_max_degree=max_degree)
            gradings = pd.lch_dga.gradings
            diff = {g: sympy.sympify(d.expression) for g, d in pd.lch_dga.differentials.items()}
            for g in pd.handle_generators.values():
                self.assertEqual(apply_differential(diff[g.symbol], diff, gradings), 0,
                                 f"d^2({g}) != 0, n={n}, fc={fc}")
                n_checked += 1
                n_checked_higher += g.p >= 2
        self.assertGreater(n_checked, 100)
        self.assertGreater(n_checked_higher, 20)

    def test_c0_corner_signs(self):
        """Ekholm-Ng (arXiv:1307.8436, 2.4.C): a C0 corner has orientation sign +1 at x=0 and (-1)^{m(i) - m(j)} at
        x=max. Worked by hand on two diagrams with one 2-strand handle whose first strand runs right to left, so
        m = (1, 0), |c^0_01| = 0 and the right-end sign is -1. The half-twist crossing has degree m(0) - m(1) = 1
        (Remark 2.6), so all its corners have sign +1 in both our convention and theirs.
        - No other crossings: one disk from the half-twist crossing ends at each end of the handle, giving
          c^0_01 - c^0_01 = 0. Without the right-end sign this is 2 c^0_01.
        - With front crossing 1: the disk to x=0 now has a corner at {1} (sign -1), and the disk to x=max still gives
          -c^0_01. This matches the published d(d_k) = (+-a) - c^0_{12;k} for the half-twist crossings d_k at the
          right end of each 2-strand handle in the proof of Ekholm-Ng Prop. 3.6. Rescaling c^0_01 by -1 is an
          automorphism of the handle algebra, so this pins our presentation to theirs rather than testing an
          invariant."""
        pd = self._pd(2, [], [2], orientation_flips=[True, False])
        self.assertEqual(pd.handle_potentials[0], {0: 1, 1: 0})
        symbols = {str(s): s for s in pd.lch_dga.symbols}
        self.assertEqual(pd.lch_dga.gradings[symbols['{1}']], 1)
        self.assertEqual(at_t_equals_1(pd, pd.lch_dga.differentials[symbols['{1}']].expression), 0)

        pd = self._pd(4, [1], [2], orientation_flips=[True, False])
        self.assertEqual(pd.handle_potentials[0], {0: 1, 1: 0})
        symbols = {str(s): s for s in pd.lch_dga.symbols}
        c0 = symbols['C0_0_1_0']
        self.assertEqual(pd.lch_dga.gradings[symbols['{2}']], 1)
        self.assertEqual(at_t_equals_1(pd, pd.lch_dga.differentials[symbols['{2}']].expression),
                         sympy.expand(-c0 - c0 * symbols['{1}']))

    @staticmethod
    def _symbol(name):
        return sympy.Symbol(name, commutative=False)

    def _assert_matches_hand_calculation(self, n_strands, front_crossings, num_strands_per_handle, hand,
                                         orientation_flips=None, gradings=None):
        """Compare d of every crossing generator {k} with a value worked by hand from the rules of Ekholm-Ng
        (arXiv:1307.8436, section 2.4), counting disks in the xy picture without the code's disk search. The code
        signs crossings by the link orientation, so over Z its values may differ from the hand values by rescaling
        some {k} by -1: passes if one such rescaling makes all of them equal. C0 generators are not rescaled.
        Over Z/2 the values must be equal, and so must the gradings in `gradings`. The hand values have no base
        points, so we compare at t = 1."""
        pd = self._pd(n_strands, front_crossings, num_strands_per_handle, orientation_flips=orientation_flips)
        crossings = sorted(str(s) for s in pd.lch_dga.symbols if str(s).startswith('{'))
        self.assertEqual(sorted(hand), crossings)
        code = {name: at_t_equals_1(pd, pd.lch_dga.differentials[self._symbol(name)].expression) for name in crossings}
        rescalings = (dict(zip(crossings, signs, strict=True))
                      for signs in itertools.product([1, -1], repeat=len(crossings)))
        self.assertTrue(
            any(all(code[name] == sympy.expand(
                sign[name] * hand[name].xreplace({self._symbol(k): s * self._symbol(k) for k, s in sign.items()}))
                    for name in crossings) for sign in rescalings),
            f"code {code} is not a rescaling of hand {hand}")
        if gradings is not None:
            self.assertEqual({name: pd.lch_dga.gradings[self._symbol(name)] for name in gradings}, gradings)

        pd = self._pd(n_strands, front_crossings, num_strands_per_handle, coeff_mod=2,
                      orientation_flips=orientation_flips)
        for name in crossings:
            self.assertEqual(mod_2(at_t_equals_1(pd, pd.lch_dga.differentials[self._symbol(name)].expression)),
                             mod_2(hand[name]), name)

    def test_hand_worked_one_handle_alone(self):
        """One 2-strand handle on two components. The half twist {1} has two disks, one ending at each end of the handle
        at c^0_01, with signs +1 and -1, so d{1} = 0 whichever component is flipped."""
        hand = {'{1}': sympy.Integer(0)}
        self._assert_matches_hand_calculation(2, [], [2], hand, gradings={'{1}': 0, 'C0_0_1_0': -1})
        self._assert_matches_hand_calculation(2, [], [2], hand, orientation_flips=[False, True])

    def test_hand_worked_three_strand_handle(self):
        """One 3-strand handle on three components. The half twist has crossings {1}, {2}, {3} (word [1, 0, 1]).
        Counting disks gives d{1} = d{3} = 0 and d{2} = c^0_01 {1} - (-1)^{m(0) - m(1)} {3} c^0_12, where the second
        sign is the right-end C0 sign. Flipping the middle component makes m(0) - m(1) odd and changes that sign."""
        c01, c12 = self._symbol('C0_0_1_0'), self._symbol('C0_1_2_0')
        h1, h3 = self._symbol('{1}'), self._symbol('{3}')
        self._assert_matches_hand_calculation(
            3, [], [3], {'{1}': sympy.Integer(0), '{2}': c01 * h1 - h3 * c12, '{3}': sympy.Integer(0)},
            gradings={'{1}': 0, '{2}': 0, '{3}': 0, 'C0_0_1_0': -1, 'C0_0_2_0': -1, 'C0_1_2_0': -1})
        self._assert_matches_hand_calculation(
            3, [], [3], {'{1}': sympy.Integer(0), '{2}': c01 * h1 + h3 * c12, '{3}': sympy.Integer(0)},
            orientation_flips=[False, True, False])

    def test_hand_worked_crossing_then_handle(self):
        """A 2-strand handle on strands 0, 1 and a cusp pair on strands 2, 3, with front crossing {1} between strands 1
        and 2, then half twist {2} and right cusp crossing {3}. Counting disks gives d{1} = 0, d{2} = c^0_01 {1} -
        c^0_01 and d{3} = 1 - {1}. No rescaling of crossings changes the product of the relative signs in d{2} and d{3},
        which is +1, so this pins the C0 signs against the cusp disks. The hand values are the same for every choice of
        orientations."""
        c, a = self._symbol('C0_0_1_0'), self._symbol('{1}')
        hand = {'{1}': sympy.Integer(0), '{2}': c * a - c, '{3}': 1 - a}
        self._assert_matches_hand_calculation(
            4, [1], [2], hand, gradings={'{1}': 0, '{2}': 0, '{3}': 1, 'C0_0_1_0': -1})
        for flips in ([True, False], [False, True]):
            self._assert_matches_hand_calculation(4, [1], [2], hand, orientation_flips=flips)

    def test_hand_worked_crossing_inside_handle(self):
        """A 2-strand handle on strands 0, 1 and a cusp pair on strands 2, 3, with front crossing {1} between the two
        handle strands, then half twist {2} and right cusp crossing {3}. Counting disks gives d{1} = c^0_01, d{2} =
        -c^0_01 and d{3} = 2 (two disks, both with sign +1), so over Z/2 d{3} = 0."""
        c = self._symbol('C0_0_1_0')
        self._assert_matches_hand_calculation(
            4, [0], [2], {'{1}': c, '{2}': -c, '{3}': sympy.Integer(2)},
            gradings={'{1}': 0, '{2}': 0, '{3}': 1, 'C0_0_1_0': -1})

    def test_hand_worked_two_handles(self):
        """Two 2-strand handles on strands 0, 1 and 2, 3, with front crossing {1} between strands 1 and 2, then half
        twists {2}, {3}. Counting disks gives d{1} = 0, d{2} = c {1} - c and d{3} = -{1} c' - c', with c, c' the C0
        generators of handles 0 and 1. The product of the relative signs in d{2} and d{3} is -1 and no rescaling of
        crossings changes it. The hand values are the same for every choice of orientations."""
        c, c_prime, a = self._symbol('C0_0_1_0'), self._symbol('C0_2_3_1'), self._symbol('{1}')
        hand = {'{1}': sympy.Integer(0), '{2}': c * a - c, '{3}': -a * c_prime - c_prime}
        self._assert_matches_hand_calculation(
            4, [1], [2, 2], hand, gradings={'{1}': 0, '{2}': 0, '{3}': 0, 'C0_0_1_0': -1, 'C0_2_3_1': -1})
        for flips in ([True, False, False], [False, True, False]):
            self._assert_matches_hand_calculation(4, [1], [2, 2], hand, orientation_flips=flips)

    def test_d_squared_vanishes_over_z(self):
        """d^2 = 0 over Z with Leibniz signs, crossings included, on random diagrams with orientation flips.
        This cannot detect a missing right-end C0 sign: that sign is sigma_i sigma_j, and a sign of that form at one
        end changes the two terms of each cancelling pair in d^2 equally (in a pair where d(c^0_{ij}) gives
        c^0_{im} c^0_{mj}, the other term has two disks ending at the same end, with signs
        sigma_i sigma_m and sigma_m sigma_j). It does detect signs not of that form, such as (-1)^{|c^0_{ij}|}."""
        rng = np.random.default_rng(0)
        n_mixed_parity = 0
        n_negative_right_ends = 0
        for _ in range(40):
            hs = [[2], [3], [2, 2], [1, 2], [4], [3, 2], [1, 3]][rng.integers(7)]
            n = sum(hs) + int(rng.choice([0, 2, 4]))
            fc = [int(x) for x in rng.integers(0, n - 1, size=rng.integers(0, 10))]
            n_components = ll.PlatDiagram(n_strands=n, front_crossings=fc, num_one_handle=len(hs),
                                          num_strands_per_handle=hs, lazy_disks=True).n_components
            flips = [bool(b) for b in rng.integers(0, 2, size=n_components)]
            pd = self._pd(n, fc, hs, orientation_flips=flips)
            gradings = pd.lch_dga.gradings
            diff = {g: sympy.sympify(d.expression) for g, d in pd.lch_dga.differentials.items()}
            for g in pd.lch_generators:
                self.assertEqual(apply_differential(diff[g.symbol], diff, gradings), 0,
                                 f"d^2({g}) != 0 for n={n}, crossings={fc}, handles={hs}, flips={flips}")
            n_mixed_parity += len({m % 2 for potentials in pd.handle_potentials for m in potentials.values()}) > 1
            n_negative_right_ends += len([ds for d in pd.disks if d.is_lch() for ds in d.disk_segments
                                          if ds.ends_on_one_handle and pd._c0_corner_orientation(ds) == -1])
        self.assertGreater(n_mixed_parity, 10)
        self.assertGreater(n_negative_right_ends, 50)

    def test_handle_generators_match_ekholm_ng_example(self):
        """Ekholm-Ng section 2.5 (Fig. 7) lists, for a 2-strand handle with |c^0_12| = 0:
            d(c^1_11) = 1 - c^0_12 c^1_21,   d(c^1_22) = 1 - c^1_21 c^0_12,
            d(c^1_12) = -c^0_12 c^1_22 + c^1_11 c^0_12,
            |c^p_11| = |c^p_22| = 2p - 1,   |c^p_12| = 2p,   |c^p_21| = 2p - 2.
        Our labels are 0, 1 for their 1, 2. Reversing one of the two strands gives m = (1, 0), as in their example."""
        pd = self._pd(4, [], [2], orientation_flips=[True, False, False], handle_max_degree=6)
        self.assertEqual(pd.handle_potentials[0], {0: 1, 1: 0})
        c = {(p, i, j): g.symbol for (p, i, j, _), g in pd.handle_generators.items()}
        d = {g: sympy.expand(pd.lch_dga.differentials[g].expression) for g in pd.lch_dga.symbols}
        gradings = pd.lch_dga.gradings
        self.assertEqual(d[c[(1, 0, 0)]], 1 - c[(0, 0, 1)] * c[(1, 1, 0)])
        self.assertEqual(d[c[(1, 1, 1)]], 1 - c[(1, 1, 0)] * c[(0, 0, 1)])
        self.assertEqual(d[c[(1, 0, 1)]], -c[(0, 0, 1)] * c[(1, 1, 1)] + c[(1, 0, 0)] * c[(0, 0, 1)])
        self.assertEqual(gradings[c[(0, 0, 1)]], 0)
        for (p, i, j), symbol in c.items():
            if p >= 1:
                expected = {(0, 0): 2 * p - 1, (1, 1): 2 * p - 1, (0, 1): 2 * p, (1, 0): 2 * p - 2}[(i, j)]
                self.assertEqual(gradings[symbol], expected)

    def test_single_strand_handle(self):
        """Ekholm-Ng Remark 2.23: a strand passing through a handle once gives d(c^1_11) = 1."""
        pd = self._pd(3, [1], [1])
        c1 = pd.get_handle_generator(1, 0, 0, 0).symbol
        self.assertEqual(pd.lch_dga.differentials[c1].expression, 1)
        self.assertEqual(pd.lch_dga.gradings[c1], 1)

    def test_handle_truncation(self):
        """Keeping c^p for p <= P must give a sub-DGA (closed under d), include every generator of degree
        <= handle_max_degree, and use the smallest such P >= 1."""
        for n, fc, hs, flips in [(4, [], [2], [True, False, False]), (5, [2, 1, 3, 0, 2, 3, 1], [3], None),
                                 (8, [3, 5, 2, 6], [4, 2], None), (4, [], [4], [False, False, True, False])]:
            for max_degree in [1, 2, 4]:
                pd = self._pd(n, fc, hs, coeff_mod=2, orientation_flips=flips, handle_max_degree=max_degree)
                symbols = set(pd.lch_dga.symbols) | set(pd.t_symbols)
                for g, d in pd.lch_dga.differentials.items():
                    self.assertTrue(sympy.sympify(d.expression).free_symbols <= symbols, f"d({g}) leaves the DGA")
                for h, n_h in enumerate(hs):
                    m = pd.handle_potentials[h]
                    gens = [g for g in pd.handle_generators.values() if g.handle_index == h]
                    top = max(g.p for g in gens)
                    self.assertEqual({g.p for g in gens}, set(range(top + 1)))
                    self.assertEqual(len(gens), n_h * (n_h - 1) // 2 + top * n_h ** 2)
                    # every generator left out (level top + 1) has degree > max_degree ...
                    for i in m:
                        for j in m:
                            self.assertGreater(2 * (top + 1) - 1 + m[i] - m[j], max_degree)
                    # ... and the top level is needed (or is the minimum level 1)
                    self.assertTrue(top == 1 or any(g.grading <= max_degree for g in gens if g.p == top))

    def test_half_twist_gradings(self):
        """Ekholm-Ng (arXiv:1307.8436, Remark 2.6): a crossing in the half-twist at a handle between the strands labeled
        i < j has grading m(S_i) - m(S_j). This also holds when the Maslov potential does not close up around a
        component, since the base point where it jumps is never in a handle. Orientations are flipped at random: without
        that, the two strands at a half-twist crossing almost always have equal potential, so the grading is 0 and the
        sign convention is not tested."""
        rng = np.random.default_rng(2)
        n_checked = 0
        n_mismatched = 0
        nonzero = set()
        for _ in range(60):
            hs = [[2], [3], [4], [2, 2], [3, 2], [1, 3]][rng.integers(6)]
            n = sum(hs) + int(rng.choice([0, 2, 4]))
            fc = [int(x) for x in rng.integers(0, n - 1, size=rng.integers(0, 9))]
            n_components = ll.PlatDiagram(n_strands=n, front_crossings=fc, num_one_handle=len(hs),
                                          num_strands_per_handle=hs, lazy_disks=True).n_components
            flips = [bool(b) for b in rng.integers(0, 2, size=n_components)]
            pd = self._pd(n, fc, hs, coeff_mod=2, orientation_flips=flips)
            n_mismatched += any(knot['maslov_mismatch'] for knot in pd.knots)
            # the half-twist crossings come right after the front crossings
            first = len(fc) + 1
            half_twist_xs = range(first, first + sum(k * (k - 1) // 2 for k in hs))
            for chord in [c for c in pd.chords if c.x in half_twist_xs]:
                labels = []
                for ls in [chord.top_line_segment, chord.bottom_line_segment]:
                    while ls.x_left != pd.max_x_left:
                        ls = pd.get_line_segment_by_left_xy(x=ls.x_right, y=ls.y_right)
                    labels.append((pd._one_handle_partner_y(ls.one_handle_index, ls.y_left, from_side="right"),
                                   ls.one_handle_index))
                (i, h), (j, h_other) = sorted(labels)
                self.assertEqual(h, h_other)
                m = pd.handle_potentials[h]
                grading = pd.lch_dga.gradings[pd.get_lch_generator_from_chord(chord).symbol]
                self.assertEqual(grading, m[i] - m[j], f"n={n}, crossings={fc}, handles={hs}, chord at x={chord.x}")
                n_checked += 1
                if grading != 0:
                    nonzero.add(grading)
        self.assertGreater(n_checked, 50)
        self.assertGreater(n_mismatched, 5)
        self.assertTrue({1, -1} <= nonzero, "the test should see half-twist crossings of both nonzero signs")

    def test_one_handle_maslov_parity(self):
        """Ekholm-Ng: potential of a strand through a handle is even if oriented left to right, odd otherwise."""
        for n, fc, hs, flips in [(4, [1, 1, 1], [2], None), (5, [2, 1, 3, 0, 2, 3, 1], [3], None),
                                 (7, [0, 3, 5, 1], [3, 2], None), (4, [], [2], [True, False, False]),
                                 (4, [], [2], [False, True, True])]:
            pd = ll.PlatDiagram(n_strands=n, front_crossings=fc, num_one_handle=len(hs), num_strands_per_handle=hs,
                                orientation_flips=flips, lazy_lch=True)
            for ls in pd.line_segments:
                if ls.one_handle_index is not None:
                    self.assertEqual(ls.maslov_potential % 2, 0 if ls.orientation == 'r' else 1,
                                     f"n={n}, fc={fc}, handles={hs}, segment {ls}")

    def test_d_squared_vanishes(self):
        rng = np.random.default_rng(3)
        for _ in range(40):
            hs = [[2], [1, 2], [2, 2], [3], [4], [3, 2]][rng.integers(6)]
            n = sum(hs) + int(rng.choice([0, 2, 4]))
            fc = [int(x) for x in rng.integers(0, n - 1, size=rng.integers(0, 10))]
            pd = self._pd(n, fc, hs, coeff_mod=2)
            self.assertEqual(self._d_squared_nonzero(pd), [], f"d^2 != 0 for n={n}, crossings={fc}, handles={hs}")
        # Diagrams with a known C0 in the middle of a word, and the right-end labeling regression
        for n, fc, hs in [(6, [1, 1, 4, 3, 4, 2, 3, 3], [4]), (5, [2, 1, 3, 0, 2, 3, 1], [3])]:
            self.assertEqual(self._d_squared_nonzero(self._pd(n, fc, hs, coeff_mod=2)), [])

    def test_number_of_handles_must_match(self):
        """num_one_handle may be left out, and is otherwise the length of num_strands_per_handle."""
        for count in (0, 1):
            pd = ll.PlatDiagram(n_strands=2, front_crossings=[], num_one_handle=count, num_strands_per_handle=[2])
            self.assertEqual(pd.num_strands_per_handle, [2])
        for count, handles in ((1, None), (3, [2]), (1, [2, 2])):
            with self.assertRaisesRegex(ValueError, 'num_one_handle'):
                ll.PlatDiagram(n_strands=4, front_crossings=[], num_one_handle=count, num_strands_per_handle=handles)

    def test_n_copy_is_refused(self):
        """Copies of strands through a 1-handle would need more strands in the handle. The list of handles is enough to
        refuse them: num_one_handle may be left out."""
        for handles, n_copy, lazy_disks in itertools.product(([2], [1, 1]), (2, 3), (True, False)):
            for count in ({}, {'num_one_handle': len(handles)}):
                with self.subTest(handles=handles, n_copy=n_copy, lazy_disks=lazy_disks, **count), \
                        self.assertRaisesRegex(ValueError, 'n_copy'):
                    ll.PlatDiagram(n_strands=4, front_crossings=[1], num_strands_per_handle=handles, n_copy=n_copy,
                                   lazy_disks=lazy_disks, **count)

    def test_polynomials_stop_below_the_cutoff(self):
        """Two opposite strands through one handle: the class in degree 1 shows from handle_max_degree = 2 on."""
        q = sympy.Symbol('q')
        for cutoff, expected in ((1, 1), (2, q + 1), (3, q + 1)):
            pd = ll.PlatDiagram(n_strands=2, front_crossings=[], num_strands_per_handle=[2],
                                orientation_flips=[True, False], handle_max_degree=cutoff)
            pd.set_lch()
            self.assertEqual(pd.lch_dga.homology_max_degree, cutoff - 1)
            self.assertEqual([sympy.sympify(str(p)) for p in pd.lch_dga.lin_poly_list], [expected])


if __name__ == '__main__':
    unittest.main()
