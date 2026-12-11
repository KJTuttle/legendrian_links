import itertools
import json
import os
import tempfile
import unittest
import numpy as np
import sympy
import legendrian_links as ll
from legendrian_links import algebra, polynomials, utils


LOG = utils.get_logger(__name__)


def comparable_list_of_dicts(l):
    # Have to convert to sets of json strings as we cannot make sets of dicts in TestCase.AssertEqual
    return sorted([json.dumps({str(k): str(v) for k, v in d.items()}, sort_keys=True) for d in l])


def mod_2(expr):
    """Reduce the coefficients of a (non-commutative) polynomial mod 2."""
    return algebra.Differential(sympy.expand(expr), coeff_mod=2).expression


def at_t_equals_1(pd, expr):
    """Set every t variable of pd to 1, for comparing with values computed without base points."""
    return sympy.expand(sympy.sympify(expr).subs({t: 1 for t in pd.t_symbols}))


def generators_by_index(pd):
    """Map k to the LCH generator {k} (the crossing at x = k) of a diagram without 1-handles."""
    return {int(str(g)[1:-1]): g for g in pd.lch_dga.symbols}


def apply_differential(expr, diff, gradings=None):
    """Apply d to a non-commutative polynomial by the Leibniz rule d(xy) = d(x)y + (-1)^{|x|} x d(y), where diff
    maps each generator to its differential. With gradings=None the signs are dropped (fine mod 2).
    Commuting factors (integers and the t variables) are coefficients: d(t) = 0 and |t| is even."""
    output = 0
    for term in sympy.Add.make_args(sympy.expand(expr)):
        commuting, non_commuting = term.args_cnc()
        coeff = sympy.Mul(*commuting)
        factors = []
        for f in non_commuting:
            base, exp = f.as_base_exp()
            factors += [base] * int(exp)
        degree_so_far = 0
        for k in range(len(factors)):
            sign = 1 if gradings is None else (-1) ** (degree_so_far % 2)
            output += sign * coeff * sympy.Mul(*factors[:k]) * diff[factors[k]] * sympy.Mul(*factors[k + 1:])
            if gradings is not None:
                degree_so_far += gradings[factors[k]]
    return sympy.expand(output)


class TestUtils(unittest.TestCase):

    def test_num_inverse(self):
        self.assertEqual(sympy.Rational(1, 2), utils.num_inverse(2, 0))
        self.assertEqual(sympy.Rational(3, 2), utils.num_inverse(sympy.Rational(2, 3), 0))
        self.assertEqual(1, utils.num_inverse(1, 2))
        self.assertEqual(2, utils.num_inverse(3, 5))

    def test_prod(self):
        a, b, c = sympy.symbols('a b c', commutative=False)
        factors = [a, b, c]
        self.assertEqual(utils.prod(factors), a * b * c)
        self.assertNotEqual(utils.prod(factors), c * b * a)
        self.assertEqual(factors, [a, b, c], "prod must not modify its argument")
        self.assertEqual(utils.prod([]), 1)
        self.assertEqual(utils.prod([2, 3, 5]), 30)

    def test_one_hot(self):
        self.assertTrue(np.array_equal(utils.one_hot_array(1, 2), [0, 1]))
        self.assertTrue(np.array_equal(utils.one_hot_array(3, 5), [0, 0, 0, 1, 0]))


class TestLinks(unittest.TestCase):

    def _test_link(self, n_strands, front_crossings, n_knots, n_disks, tb_rot=None, lch_gradings=None):

        pd = ll.PlatDiagram(n_strands=n_strands, front_crossings=front_crossings, lazy_lch=False, lazy_rsft=False)

        # There is exactly one right close and one left close
        self.assertEqual(len([ps for ps in pd.plat_segments if ps.left_close]), 1)
        self.assertEqual(len([ps for ps in pd.plat_segments if ps.right_close]), 1)

        # Number of knots, chords, and disks are expected
        self.assertEqual(len(pd.knots), n_knots)
        self.assertEqual(len(pd.chords), len(front_crossings) + (n_strands // 2))
        self.assertEqual(len(pd.disks), n_disks)

        # There is exactly one t_label for each component of the link
        for knot in pd.knots:
            t_labeled_segments = [ls for ls in knot['line_segments'] if ls.t_label]
            self.assertEqual(len(t_labeled_segments), 1)

        # Each capping path should have rotation an odd multiple of 1/2. Capping paths are only built when the RSFT
        # grading needs them (Z gradings, all rot = 0), so build them here to check them for every link.
        pd._ensure_capping_paths()
        self.assertGreater(len(pd.capping_paths), 0)
        for cp in pd.capping_paths:
            self.assertEqual(int(2 * cp.rotation_number) % 2, 1)

        if lch_gradings is not None:
            self.assertEqual({g.grading for g in pd.lch_generators}, lch_gradings)

        # The x-values of disk segments in each disk are all distinct
        for d in pd.disks:
            ds_x_values = [ds.x for ds in d.disk_segments]
            self.assertEqual(len(ds_x_values), len(set(ds_x_values)))

        # tb and rot
        if tb_rot is not None:
            tb, rot = tb_rot
            if len(pd.knots) == 1:
                self.assertEqual(pd.knots[0]['tb'], tb)
                self.assertTrue(pd.knots[0]['rot'] in rot)

    def test_unknot(self):
        self._test_link(2, [], 1, 2, tb_rot=[-1, [0]], lch_gradings={1})

    def test_stabilized_unknot(self):
        self._test_link(2, [0], 1, 3, tb_rot=[-2, [1, -1]])

    def test_twisted_unknot(self):
        self._test_link(4, [1], 1, 4, lch_gradings={0, 1})

    def test_very_twisted_unknot(self):
        self._test_link(2, [0]*5, 1, 7, tb_rot=[-6, [1, -1]])

    def test_double_unlink(self):
        self._test_link(4, [], 2, 4)

    def test_hopf_link(self):
        self._test_link(4, [1]*2, 2, 7)

    def test_trefoil(self):
        self._test_link(4, [1]*3, 1, 10, tb_rot=[1, [0]], lch_gradings={0, 1})

    def test_composable(self):
        trefoil = ll.PlatDiagram(n_strands=4, front_crossings=[1, 1, 1])
        chord_1 = trefoil.get_chord_from_x(1)
        chord_2 = trefoil.get_chord_from_x(2)
        self.assertTrue(chord_1.is_composable_with(chord_1))
        self.assertTrue(chord_1.is_composable_with(chord_2))

        hopf = ll.PlatDiagram(n_strands=4, front_crossings=[1, 1])
        chord_1 = hopf.get_chord_from_x(1)
        chord_2 = hopf.get_chord_from_x(2)
        self.assertFalse(chord_1.is_composable_with(chord_1))
        self.assertTrue(chord_1.is_composable_with(chord_2))

    def test_word_is_admissible(self):
        trefoil = ll.PlatDiagram(n_strands=4, front_crossings=[1, 1, 1])
        chord_1 = trefoil.get_chord_from_x(1)
        chord_2 = trefoil.get_chord_from_x(2)
        self.assertTrue(trefoil.word_is_admissible([chord_1]))
        self.assertFalse(trefoil.word_is_admissible([chord_1, chord_1]))
        self.assertFalse(trefoil.word_is_admissible([chord_1, chord_2]))

        hopf = ll.PlatDiagram(n_strands=4, front_crossings=[1, 1])
        chord_1 = hopf.get_chord_from_x(1)
        chord_2 = hopf.get_chord_from_x(2)
        self.assertTrue(hopf.word_is_admissible([chord_1], cyclic=False))
        self.assertFalse(hopf.word_is_admissible([chord_1], cyclic=True))
        self.assertTrue(hopf.word_is_admissible([chord_1, chord_2], cyclic=True))
        self.assertTrue(hopf.word_is_admissible([chord_1, chord_2], cyclic=False))
        self.assertFalse(hopf.word_is_admissible([chord_1, chord_1], cyclic=True))
        self.assertFalse(hopf.word_is_admissible([chord_1, chord_1], cyclic=False))
        self.assertFalse(hopf.word_is_admissible([chord_1, chord_2, chord_1], cyclic=False))
        self.assertFalse(hopf.word_is_admissible([chord_1, chord_2, chord_1], cyclic=True))
        self.assertFalse(hopf.word_is_admissible([chord_1, chord_2, chord_1, chord_2], cyclic=True))

    def test_lch_orientations(self):
        """d^2 = 0 over Z with Leibniz signs on links with reversed components. The crossing signs come from the
        orientations and the Leibniz signs from the gradings, so they agree only if (-1)^{|a|} is the sign of the
        crossing for every chord a, including chords between components. Both links failed d^2 = 0 when the Maslov
        potential of a reversed component kept the parity it had before the reversal."""
        for n_strands, front_crossings, flips in [(6, [3, 2, 2, 3, 0, 0], [False, False, True]),
                                                  (4, [1, 2, 2, 1, 2, 0, 2], [False, True])]:
            pd = ll.PlatDiagram(n_strands=n_strands, front_crossings=front_crossings, orientation_flips=flips,
                                lazy_lch=True)
            pd.set_lch(coeff_mod=0, lazy_augs=True, lazy_bilin=True)
            for g in pd.lch_generators:
                self.assertEqual((-1) ** (g.grading % 2), g.chord.sign, g)
            diff = {g: sympy.sympify(d.expression) for g, d in pd.lch_dga.differentials.items()}
            for g in diff:
                self.assertEqual(apply_differential(diff[g], diff, pd.lch_dga.gradings), 0, g)

    def test_maslov_mismatch(self):
        """Going once around a component, the Maslov potential is off by 2 rot (up to sign)."""
        n_nonzero = 0
        for n_strands, front_crossings in [(2, []), (2, [0]), (2, [0] * 5), (4, [1]), (4, [1, 1, 1]),
                                           (4, [1, 1]), (4, [1, 2, 2, 0, 0, 1, 1])]:
            pd = ll.PlatDiagram(n_strands=n_strands, front_crossings=front_crossings)
            for knot in pd.knots:
                self.assertEqual(abs(knot['maslov_mismatch']), 2 * abs(knot['rot']))
                n_nonzero += knot['maslov_mismatch'] != 0
        self.assertGreater(n_nonzero, 0)


    def _check_t_variables(self, pd, msg):
        """One t_j per component, |t_j| = -2 rot, d homogeneous over Z with these gradings, and d^2 = 0 over
        Z[t^(+-1)]. Returns the number of terms with a t, and the number of those that involve a mixed chord."""
        self.assertEqual(len(pd.t_symbols), pd.n_components)
        self.assertEqual([pd.t_gradings[t] for t in pd.t_symbols], [-2 * knot['rot'] for knot in pd.knots])
        mixed = {g.symbol for g in pd.lch_generators if not g.chord.is_pure()}
        gradings = {**pd.lch_dga.gradings, **pd.t_gradings}
        diff = {g: sympy.sympify(d.expression) for g, d in pd.lch_dga.differentials.items()}
        n_t_terms, n_mixed_t_terms = 0, 0
        for g, d in diff.items():
            for term in sympy.Add.make_args(sympy.expand(d)):
                if term == 0:
                    continue
                if term.free_symbols & set(pd.t_symbols):
                    n_t_terms += 1
                    n_mixed_t_terms += g in mixed or bool(term.free_symbols & mixed)
                self.assertEqual(TestOneHandles._term_degree(term, gradings), gradings[g] - 1, f"term {term} of d({g}), {msg}")
            self.assertEqual(apply_differential(d, diff, gradings), 0, f"d^2({g}), {msg}")
        return n_t_terms, n_mixed_t_terms

    def test_t_variables(self):
        """_check_t_variables on random links with reversed components, many with rot != 0. Homogeneity pins the
        sign of the exponent of t: this test fails with t^-1 in place of t."""
        rng = np.random.default_rng(4)
        n_rot = 0
        n_t_terms = 0
        for _ in range(60):
            n = int(rng.choice([2, 4, 6]))
            fc = [int(x) for x in rng.integers(0, n - 1, size=rng.integers(0, 9))]
            n_components = ll.PlatDiagram(n_strands=n, front_crossings=fc, lazy_disks=True).n_components
            flips = [bool(b) for b in rng.integers(0, 2, size=n_components)]
            pd = ll.PlatDiagram(n_strands=n, front_crossings=fc, orientation_flips=flips, lazy_lch=True)
            pd.set_lch(coeff_mod=0, lazy_augs=True, lazy_bilin=True)
            n_rot += any(knot['rot'] for knot in pd.knots)
            n_t_terms += self._check_t_variables(pd, f"n={n}, crossings={fc}, flips={flips}")[0]
        self.assertGreater(n_rot, 10)
        self.assertGreater(n_t_terms, 100)

    def test_t_variables_mixed_chords(self):
        """_check_t_variables on 2-copies, whose many mixed chords random plats rarely have, with and without
        reversed components and rot != 0."""
        rng = np.random.default_rng(11)
        n_rot = 0
        n_mixed_t_terms = 0
        for n, fc in [(2, []), (2, [0]), (2, [0, 0]), (4, [1, 1, 1]), (4, [1, 1, 1, 0]), (4, [1, 2, 0, 1])]:
            n_components = ll.PlatDiagram(n_strands=n, front_crossings=fc, n_copy=2, lazy_disks=True).n_components
            for flips in (None, [bool(b) for b in rng.integers(0, 2, size=n_components)]):
                pd = ll.PlatDiagram(n_strands=n, front_crossings=fc, n_copy=2, orientation_flips=flips, lazy_lch=True)
                pd.set_lch(coeff_mod=0, lazy_augs=True, lazy_bilin=True)
                n_rot += any(knot['rot'] for knot in pd.knots)
                n_mixed_t_terms += self._check_t_variables(pd, f"n={n}, crossings={fc}, 2-copy, flips={flips}")[1]
        self.assertGreater(n_rot, 3)
        self.assertGreater(n_mixed_t_terms, 100)

    def test_stabilized_unknot_t(self):
        """Worked by hand: the base point is on the top left cusp, which is oriented left to right. The disk of the
        front crossing {1} is the left lobe, whose top boundary passes the base point against the orientation, so
        d{1} = t^-1. The right cusp {2} bounds the right lobe, which misses it: d{2} = 1. rot = -1, so |t| = 2 and
        |{1}| = -1 = |t^-1| + 1."""
        pd = ll.PlatDiagram(n_strands=2, front_crossings=[0], lazy_lch=True)
        pd.set_lch(coeff_mod=0, lazy_augs=True, lazy_bilin=True)
        x = generators_by_index(pd)
        [t] = pd.t_symbols
        self.assertEqual(pd.t_gradings, {t: 2})
        self.assertEqual({k: pd.lch_dga.gradings[g] for k, g in x.items()}, {1: -1, 2: 1})
        self.assertEqual({k: pd.lch_dga.differentials[g].expression for k, g in x.items()}, {1: 1 / t, 2: 1})


class TestOneHandles(unittest.TestCase):
    """Internal 1-handle generators c^p_{ij;l} and C0 corners, following Ekholm-Ng (arXiv:1307.8436, section 2)."""

    @staticmethod
    def _pd(n_strands, front_crossings, num_strands_per_handle, coeff_mod=0, orientation_flips=None,
            handle_max_degree=1):
        pd = ll.PlatDiagram(
            n_strands=n_strands, front_crossings=front_crossings, num_one_handle=len(num_strands_per_handle),
            num_strands_per_handle=num_strands_per_handle, orientation_flips=orientation_flips, lazy_lch=True,
            handle_max_degree=handle_max_degree)
        pd.set_lch(coeff_mod=coeff_mod)
        return pd

    @staticmethod
    def _c0_generators(pd):
        return {(g.i, g.j, g.handle_index): g for g in pd.handle_generators.values() if g.p == 0}

    @staticmethod
    def _term_degree(term, gradings):
        degree = 0
        for factor in sympy.Mul.make_args(term):
            if factor.is_number:
                continue
            base, exp = factor.as_base_exp()
            degree += gradings[base] * int(exp)
        return degree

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
                    self._term_degree(term, gradings), gradings[g] - 1,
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
        self.assertTrue(utils.poly_equal(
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
        rescalings = (dict(zip(crossings, signs)) for signs in itertools.product([1, -1], repeat=len(crossings)))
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
            d(c^1_11) = 1 - c^0_12 c^1_21,   d(c^1_22) = 1 - c^1_21 c^0_12,   d(c^1_12) = -c^0_12 c^1_22 + c^1_11 c^0_12,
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
        """Ekholm-Ng (arXiv:1307.8436, Remark 2.6): a crossing in the half-twist at a handle between the strands
        labeled i < j has grading m(S_i) - m(S_j). This also holds when the Maslov potential does not close up
        around a component, since the base point where it jumps is never in a handle. Orientations are flipped at random:
        without that, the two strands at a half-twist crossing almost always have equal potential, so the grading
        is 0 and the sign convention is not tested."""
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


class TestSivekM10132(unittest.TestCase):
    """Two Legendrian m(10_132) plats from Sivek, "The contact homology of Legendrian knots with maximal
    Thurston-Bennequin invariant", arXiv:1012.5038 (Appendices A and B, Figures 1 and 2). Both have tb = -1, r = 0.
    K1 (links.json 'm10_132_v') has vanishing contact homology; K2 ('m10_132_nv') does not.

    Sivek's generators x_1, x_2, ... are the crossings of the resolved plat from left to right, which are our {1},
    {2}, .... His differentials come from the Mathematica program of Melvin et al., an independent implementation.
    K1's are over Z[t, t^-1] with signs; K2's are over Z/2."""

    # Sivek's braid words, numbered 1..n-1 from the top; ours are numbered 0..n-2.
    BRAID_WORDS = {
        'm10_132_v': [6, 7, 4, 3, 7, 5, 3, 6, 4, 2, 5, 1, 3, 2, 5, 2, 4, 6, 2],
        'm10_132_nv': [4, 5, 3, 5, 3, 2, 4, 1, 3, 2, 4, 2, 5, 1, 3, 2, 4, 4, 3, 5, 4, 2],
    }
    # Number of strands, read off Figures 1 and 2
    N_STRANDS = {'m10_132_v': 8, 'm10_132_nv': 6}
    # Number of generators x_1, ..., x_n in Appendices A and B
    N_GENERATORS = {'m10_132_v': 23, 'm10_132_nv': 25}
    # Generators of odd degree in K1, as listed in section 2.1
    K1_ODD = [2, 3, 5, 9, 11, 12, 13, 15, 20, 21, 22, 23]

    @staticmethod
    def _pd(key, coeff_mod, lazy_augs=True):
        data = {k: v for k, v in utils.LINKS[key].items() if k != 'comment'}
        pd = ll.PlatDiagram(**data, lazy_lch=True, lazy_rsft=True)
        pd.set_lch(lazy_augs=lazy_augs, lazy_bilin=True, coeff_mod=coeff_mod)
        return pd

    @staticmethod
    def _k1_differentials(x):
        """Sivek Appendix A, with t = 1 (our base point is elsewhere, so we compare at t = 1)."""
        return {
            2: -x[1], 4: x[3], 6: x[3] * x[1], 8: x[3] + x[3] * x[2] * x[5] - x[6] * x[5],
            9: x[1] + x[7] * x[4] * x[1] - x[7] * x[6],
            11: 1 + x[2] * x[5] + x[7] * x[4] + x[7] * x[4] * x[2] * x[5] - x[7] * x[8] + x[9] * x[5],
            12: x[10], 13: x[10] * x[4] * x[1] - x[10] * x[6], 14: -x[12] * x[4] * x[1] + x[12] * x[6] + x[13],
            17: (x[10] * x[4] * x[15] + x[10] * x[4] * x[2] * x[5] * x[15] - x[10] * x[8] * x[15]
                 + x[13] * x[5] * x[15]),
            18: -x[15] * x[7],
            20: 1 - x[4] * x[1] + x[6] - x[4] * x[1] * x[16] * x[19] + x[6] * x[16] * x[19],
            21: (1 - x[12] * x[4] * x[15] - x[12] * x[4] * x[2] * x[5] * x[15] + x[12] * x[8] * x[15]
                 - x[14] * x[5] * x[15] + x[17] - x[19] * x[5] * x[15] - x[19] * x[16] * x[12] * x[4] * x[15]
                 - x[19] * x[16] * x[12] * x[4] * x[2] * x[5] * x[15] + x[19] * x[16] * x[12] * x[8] * x[15]
                 - x[19] * x[16] * x[14] * x[5] * x[15] + x[19] * x[16] * x[17]),
            22: (1 - x[10] + x[17] * x[7] + x[10] * x[4] * x[18] + x[10] * x[4] * x[2] * x[5] * x[18]
                 - x[10] * x[8] * x[18] + x[13] * x[5] * x[18]),
            23: 1 + x[15] * x[2] + x[15] * x[7] * x[4] * x[2] + x[15] * x[9] - x[18] * x[3] * x[2] + x[18] * x[6],
        }

    @staticmethod
    def _k2_differentials(x):
        """Sivek Appendix B, over Z/2."""
        s = x[2] + x[3]
        c = s + (1 + s * x[4]) * x[17] + x[14] * (x[13] + x[8] * s) + x[16] * (1 + x[5] * s)
        return {
            2: x[1], 3: x[1], 7: x[4] + x[5] * (1 + s * x[4]), 8: x[6], 9: x[6] * (1 + s * x[4]),
            10: x[9] + x[8] * (1 + s * x[4]), 13: x[6] * s + x[11] * (1 + x[5] * s), 14: (1 + s * x[4]) * x[12],
            15: x[12] * x[11], 16: x[14] * x[11] + (1 + s * x[4]) * x[15],
            17: x[12] * (x[13] + x[8] * s) + x[15] * (1 + x[5] * s), 19: (1 + s * x[4]) + c * x[18],
            20: x[18] * x[12], 21: x[14] + x[19] * x[12] + c * x[20], 22: (1 + x[5] * s) * x[18],
            23: 1 + x[11] * x[22] + (x[13] + x[8] * s) * x[18], 24: 1 + x[22] * x[12] + (1 + x[5] * s) * x[20],
            25: 1 + c,
        }

    def test_plats_match_paper(self):
        for key, word in self.BRAID_WORDS.items():
            self.assertEqual(utils.LINKS[key]['front_crossings'], [b - 1 for b in word])
            self.assertEqual(utils.LINKS[key]['n_strands'], self.N_STRANDS[key])

    def test_differentials_match_mod_2(self):
        """Exact equality as non-commutative polynomials, so this also checks the counterclockwise word order."""
        for key, paper in [('m10_132_v', self._k1_differentials), ('m10_132_nv', self._k2_differentials)]:
            pd = self._pd(key, coeff_mod=2)
            x = generators_by_index(pd)
            expected = paper(x)
            self.assertEqual(sorted(x), list(range(1, self.N_GENERATORS[key] + 1)))
            for k, g in x.items():
                self.assertEqual(mod_2(at_t_equals_1(pd, pd.lch_dga.differentials[g].expression)),
                                 mod_2(expected.get(k, 0)), f"{key}: d x{k}")

    def test_grading_parity(self):
        pd = self._pd('m10_132_v', coeff_mod=2)
        x = generators_by_index(pd)
        self.assertEqual(sorted(k for k, g in x.items() if pd.lch_dga.gradings[g] % 2), self.K1_ODD)

    def test_signs_agree_up_to_generator_signs(self):
        """Sign conventions are only defined up to replacing some generators x_k by -x_k. Check that some choice of
        e_k in {1, -1} turns our differential over Z into Sivek's (at t = 1). A monomial c x_a x_b ... in d(x_k)
        imposes e_k e_a e_b ... = (paper's c) / (our c), a linear equation over Z/2."""
        pd = self._pd('m10_132_v', coeff_mod=0)
        x = generators_by_index(pd)
        paper = self._k1_differentials(x)
        index = {g: k for k, g in x.items()}
        rows = []
        for k, g in x.items():
            ours = at_t_equals_1(pd, pd.lch_dga.differentials[g].expression)
            theirs = sympy.expand(paper.get(k, 0))
            ours_terms = dict(ours.as_coefficients_dict()) if ours != 0 else {}
            theirs_terms = dict(theirs.as_coefficients_dict()) if theirs != 0 else {}
            self.assertEqual(set(ours_terms), set(theirs_terms), f"monomials of d x{k}")
            for monomial, coeff in ours_terms.items():
                self.assertEqual(abs(coeff), abs(theirs_terms[monomial]))
                row = {k}
                for factor in ([] if monomial == 1 else sympy.Mul.make_args(monomial)):
                    row ^= {index[factor]}
                rows.append((row, int(coeff != theirs_terms[monomial])))
        # Gaussian elimination over Z/2; the system is inconsistent iff we reach 0 = 1
        pivots = {}
        for row, rhs in rows:
            row = set(row)
            while row and max(row) in pivots:
                pivot_row, pivot_rhs = pivots[max(row)]
                row ^= pivot_row
                rhs ^= pivot_rhs
            if row:
                pivots[max(row)] = (row, rhs)
            else:
                self.assertEqual(rhs, 0, "no choice of generator signs matches the paper")

    def test_k1_vanishing_element(self):
        """Section 2.1: with a = x12(x4(1 + x2x5) - x8) + x14x5 and c = x22 + x12 - a x18,
        d(x20 - (c(x6 - x4x1) + (x17 - a x15)(x9 + x2))(1 + x16x19)) = 1, so the homology of K1 vanishes.
        Checked mod 2, where the Leibniz rule needs no signs."""
        pd = self._pd('m10_132_v', coeff_mod=2)
        x = generators_by_index(pd)
        a = x[12] * (x[4] * (1 + x[2] * x[5]) - x[8]) + x[14] * x[5]
        c = x[22] + x[12] - a * x[18]
        w = x[20] - (c * (x[6] - x[4] * x[1]) + (x[17] - a * x[15]) * (x[9] + x[2])) * (1 + x[16] * x[19])
        diff = {g: at_t_equals_1(pd, d.expression) for g, d in pd.lch_dga.differentials.items()}
        self.assertEqual(mod_2(apply_differential(w, diff)), 1)

    def test_no_augmentations(self):
        """K1 has vanishing homology, and Sivek (section 3) shows the characteristic algebra of K2 has no
        finite-dimensional representations; an augmentation is a 1-dimensional one. So neither has augmentations."""
        for key in self.BRAID_WORDS:
            self.assertEqual(self._pd(key, coeff_mod=2, lazy_augs=False).lch_dga.n_augs, 0, key)


class TestEtnyreNg(unittest.TestCase):
    """Examples from Etnyre-Ng, "Legendrian contact homology in R^3", arXiv:1811.10966 (Surveys in Differential
    Geometry 25, 2020). Our signs follow their convention (Figure 4) and so does the exponent of t (section 3.1: a
    disk passing the base point along the orientation gets t, against it t^-1), so the differentials agree exactly,
    up to where the base point is."""

    def test_unknot_differential(self):
        """Example 3.5 and Figure 5: the standard Legendrian unknot, whose front is the 2-strand plat. Its DGA has
        one generator a with |a| = 1 and d(a) = 1 + t^-1: the disk through the base point passes it against the
        orientation. Our base point is also on the left lobe. (The paper's "tb = 1" is a typo: the standard unknot has
        tb = -1, as checked in TestLinks.test_unknot.)"""
        pd = ll.PlatDiagram(n_strands=2, front_crossings=[], lazy_lch=True)
        pd.set_lch(lazy_augs=True, lazy_bilin=True, coeff_mod=0)
        [(a, d)] = pd.lch_dga.differentials.items()
        [t] = pd.t_symbols
        self.assertEqual(pd.lch_dga.gradings[a], 1)
        self.assertEqual(pd.t_gradings, {t: 0})
        self.assertEqual(sympy.expand(d.expression - (1 + t ** -1)), 0)

    def test_trefoil_differential(self):
        """Example 3.6 and Figure 6: the right-handed trefoil with tb = 1, rot = 0. The paper draws only the Lagrangian
        projection; it is the resolution of the 4-strand plat whose three crossings are between the middle strands,
        which is [1, 1, 1] in our 0-based numbering (2, 2, 2 in the 1-based numbering of Sivek's braid words).
        Reading Figure 6, the crossings a5, a4, a3 are our {1}, {2}, {3} (left to right) and the right cusps a1, a2
        are our {4}, {5} (top, bottom). The paper gives |a1| = |a2| = 1, |a3| = |a4| = |a5| = 0,
            d(a1) = 1 + a3 + a5 + a5 a4 a3,    d(a2) = 1 - a3 t - a5 t - a3 a4 a5 t,    d(a3) = d(a4) = d(a5) = 0.
        Our base point is at the top left cusp and theirs is elsewhere. Moving a base point past an end of a crossing a
        changes the DGA by a -> t^(+-1) a, and here a3 -> t a3, a4 -> t^-1 a4, a5 -> t a5 turns our differential into
        theirs exactly."""
        pd = ll.PlatDiagram(n_strands=4, front_crossings=[1, 1, 1], lazy_lch=True)
        pd.set_lch(lazy_augs=True, lazy_bilin=True, coeff_mod=0)
        self.assertEqual(pd.n_components, 1)
        self.assertEqual((pd.knots[0]['tb'], pd.knots[0]['rot']), (1, 0))
        x = generators_by_index(pd)
        a1, a2, a3, a4, a5 = x[4], x[5], x[3], x[2], x[1]
        [t] = pd.t_symbols
        self.assertEqual(pd.t_gradings, {t: 0})
        move_base_point = {a3: t * a3, a4: a4 / t, a5: t * a5}
        expected = {
            a1: (1 + a3 + a5 + a5 * a4 * a3, 1),
            a2: (1 - a3 * t - a5 * t - a3 * a4 * a5 * t, 1),
            a3: (0, 0), a4: (0, 0), a5: (0, 0),
        }
        self.assertEqual(set(expected), set(pd.lch_dga.symbols))
        for g, (differential, grading) in expected.items():
            # a1, a2 are not rescaled, and d = 0 on the rescaled generators, so this is the whole comparison
            ours = pd.lch_dga.differentials[g].expression.xreplace(move_base_point)
            self.assertEqual(sympy.expand(ours - differential), 0, f"d({g})")
            self.assertEqual(pd.lch_dga.gradings[g], grading, f"|{g}|")


class TestZeroSet(unittest.TestCase):

    def setUp(self):
        self.a, self.b, self.c = sympy.symbols('a,b,c')
        self.symbols = [self.a, self.b, self.c]

    def test_is_linear(self):
        self.assertTrue(polynomials.is_linear(0))
        self.assertFalse(polynomials.is_linear(1 + self.a))
        self.assertTrue(polynomials.is_linear(self.a + self.b))
        self.assertFalse(polynomials.is_linear(1 + self.a + self.b))
        self.assertFalse(polynomials.is_linear(self.a * self.b))

    def test_is_affine(self):
        self.assertTrue(polynomials.is_affine(0))
        self.assertTrue(polynomials.is_affine(1 + self.a))
        self.assertTrue(polynomials.is_affine(self.a + self.b))
        self.assertTrue(polynomials.is_affine(1 + self.a + self.b))
        self.assertFalse(polynomials.is_affine(self.a * self.b))

    def test_poly_symbols(self):
        z = sympy.Poly(1 + self.a * self.b * self.c, *self.symbols)
        self.assertEqual(polynomials.poly_symbols(z), set(self.symbols))

        z = sympy.Poly(1, *self.symbols)
        self.assertEqual(polynomials.poly_symbols(z), set())

        z = sympy.Poly(1 + self.a * self.b, *self.symbols)
        self.assertEqual(polynomials.poly_symbols(z), {self.a, self.b})

    def test_expand_zero_set_from_unset(self):
        z = []
        output = polynomials.expand_zero_set_from_unset(z, 2)
        self.assertEqual(output, [])

        z = [{'a': polynomials.UNSET_VAR}]
        output = polynomials.expand_zero_set_from_unset(z, 2)
        self.assertEqual(comparable_list_of_dicts(output), comparable_list_of_dicts([{'a': 0}, {'a': 1}]))

        z = [{'a': 1}]
        output = polynomials.expand_zero_set_from_unset(z, 2)
        self.assertEqual(output, z)

        z = [{'a': 1, 'b': polynomials.UNSET_VAR}]
        output = polynomials.expand_zero_set_from_unset(z, 2)
        expected = [{'a': 1, 'b': 0}, {'a': 1, 'b': 1}]
        self.assertEqual(comparable_list_of_dicts(output), comparable_list_of_dicts(expected))

        z = [{self.a: 1, self.b: self.a}]
        output = polynomials.expand_zero_set_from_unset(z, 2)
        expected = [{self.a: 1, self.b: 1}]
        self.assertEqual(comparable_list_of_dicts(output), comparable_list_of_dicts(expected))

        z = [{self.a: 1, self.b: self.a, self.c: self.b}]
        output = polynomials.expand_zero_set_from_unset(z, 2)
        expected = [{self.a: 1, self.b: 1, self.c: 1}]
        self.assertEqual(comparable_list_of_dicts(output), comparable_list_of_dicts(expected))

        z = [{'a': 1, 'b': polynomials.UNSET_VAR}]
        output = polynomials.expand_zero_set_from_unset(z, modulus=2, fill_na=0)
        expected = [{'a': 1, 'b': 0}]
        self.assertEqual(comparable_list_of_dicts(output), comparable_list_of_dicts(expected))

        z = [{'a': 1, 'b': polynomials.UNSET_VAR}]
        output = polynomials.expand_zero_set_from_unset(z, modulus=2, fill_na=1)
        expected = [{'a': 1, 'b': 1}]
        self.assertEqual(comparable_list_of_dicts(output), comparable_list_of_dicts(expected))

        z = [{self.a: polynomials.UNSET_VAR, self.b: self.a, self.c: self.b}]
        output = polynomials.expand_zero_set_from_unset(z, modulus=2, fill_na=0)
        expected = [{self.a: 0, self.b: 0, self.c: 0}]
        self.assertEqual(comparable_list_of_dicts(output), comparable_list_of_dicts(expected))

    def test_non_zero_const(self):
        polys = [1]
        output = polynomials.zero_set(polys=polys, symbols=self.symbols)
        self.assertEqual(len(output), 0)

        output = polynomials.zero_set(polys=polys, symbols=[])
        self.assertEqual(len(output), 0)

    def test_zero_const(self):
        polys = [0]
        output = polynomials.zero_set(polys=polys, symbols=self.symbols, allow_unset=False)
        self.assertEqual(len(output), 8)
        output = polynomials.zero_set(polys=polys, symbols=self.symbols, allow_unset=True)
        self.assertEqual(len(output), 1)

        output = polynomials.zero_set(polys=polys, symbols=[])
        self.assertEqual(output, [dict()])

    def test_quad(self):
        polys = [1 + self.a*self.b]
        expected_output = [{self.a: 1, self.b: 1}]
        results = polynomials.zero_set(polys=polys, symbols=[self.a, self.b], allow_unset=False)
        self.assertEqual(expected_output, results)

        expected_output = [{self.a: 1, self.b: 1, self.c: polynomials.UNSET_VAR}]
        results = polynomials.zero_set(polys=polys, symbols=self.symbols, allow_unset=True)
        self.assertEqual(comparable_list_of_dicts(expected_output), comparable_list_of_dicts(results))

    def test_deg_three(self):
        polys = [1 + self.a * self.b * self.c]
        expected_output = [{self.a: 1, self.b: 1, self.c: 1}]
        output = polynomials.zero_set(polys=polys, symbols=self.symbols, allow_unset=False)
        self.assertEqual(expected_output, output)

    def test_trefoil(self):
        polys = [1 + self.a + self.c + self.a * self.b * self.c]
        results = polynomials.zero_set(polys=polys, symbols=self.symbols, modulus=2)
        results = polynomials.expand_zero_set_from_unset(results, modulus=2)
        expected_results = [
            {self.a: 0, self.c: 1, self.b: 0},
            {self.a: 0, self.c: 1, self.b: 1},
            {self.a: 1, self.b: 0, self.c: 0},
            {self.a: 1, self.b: 1, self.c: 0},
            {self.a: 1, self.b: 1, self.c: 1}
        ]
        self.assertEqual(comparable_list_of_dicts(results), comparable_list_of_dicts(expected_results))

    def test_fivefold(self):
        d, e = sympy.symbols('d, e')
        polys = [1 + self.a + e + (self.a * self.b * self.c * d * e)]
        symbols = self.symbols + [d, e]
        results = polynomials.zero_set(polys=polys, symbols=symbols, modulus=2, allow_unset=False)
        results = polynomials.expand_zero_set_from_unset(results, modulus=2)
        self.assertEqual(len(results), 17)

    def test_fivefold_plus_linear(self):
        d, e = sympy.symbols('d, e')
        polys = [1 + self.a + e + (self.a * self.b * self.c * d * e), self.a]
        symbols = self.symbols + [d, e]
        results = polynomials.zero_set(polys=polys, symbols=symbols, modulus=2, allow_unset=False)
        results = polynomials.expand_zero_set_from_unset(results, modulus=2)
        self.assertEqual(len(results), 8)

        polys = [1 + self.a + e + (self.a * self.b * self.c * d * e), self.a + 1]
        results = polynomials.zero_set(polys=polys, symbols=symbols, modulus=2, allow_unset=False)
        results = polynomials.expand_zero_set_from_unset(results, modulus=2)
        self.assertEqual(len(results), 9)

        polys = [1 + self.a + e + (self.a * self.b * self.c * d * e), self.a + 1, e]
        results = polynomials.zero_set(polys=polys, symbols=symbols, modulus=2, allow_unset=False)
        results = polynomials.expand_zero_set_from_unset(results, modulus=2)
        self.assertEqual(len(results), 8)

        polys = [1 + self.a + e + (self.a * self.b * self.c * d * e), self.a + 1, e + 1]
        results = polynomials.zero_set(polys=polys, symbols=symbols, modulus=2, allow_unset=False)
        results = polynomials.expand_zero_set_from_unset(results, modulus=2)
        self.assertEqual(len(results), 1)

    def test_hopf_link(self):
        polys = [self.a * self.b]
        results = polynomials.zero_set(polys=polys, symbols=[self.a, self.b], modulus=2)
        results = polynomials.expand_zero_set_from_unset(results, modulus=2)
        expected_results = [
            {self.a: 1, self.b: 0},
            {self.a: 0, self.b: 0},
            {self.a: 0, self.b: 1}
        ]
        self.assertEqual(comparable_list_of_dicts(results), comparable_list_of_dicts(expected_results))


class TestMatrix(unittest.TestCase):

    def test_modulus(self):
        self.assertFalse(
            np.any(
                algebra.Matrix([[4]], coeff_mod=3).values
                - algebra.Matrix([[1]], coeff_mod=3).values
            )
        )
        self.assertFalse(
            np.any(
                algebra.Matrix([[1, 2], [2, 2]], coeff_mod=2).values
                - algebra.Matrix([[1, 0], [0, 0]], coeff_mod=2).values
            )
        )

    def test_ref_methods(self):
        ref_q = algebra.Matrix([[1, 0], [1, 1]], coeff_mod=2)
        ref_q_inv = ref_q
        ref = algebra.Matrix([[1, 1, 1, 0], [0, 1, 0, 0]], coeff_mod=2)
        mat = ref_q_inv.multiply(ref)
        mat.set_row_echelon()
        self.assertTrue(np.array_equal(ref.values, mat.ref.values))
        self.assertTrue(np.array_equal(ref_q_inv.values, mat.ref_q_inv.values))
        self.assertTrue(np.array_equal(ref_q.values, mat.ref_q.values))

        ref_q = algebra.Matrix([[1, 0], [1, 1]], coeff_mod=2)
        ref_q_inv = ref_q
        ref = algebra.Matrix([[1, 0, 1, 0], [0, 1, 0, 0]], coeff_mod=2)
        mat = ref_q_inv.multiply(ref)
        mat.set_red_row_echelon()
        self.assertTrue(np.array_equal(ref.values, mat.ref.values))
        self.assertTrue(np.array_equal(ref_q_inv.values, mat.ref_q_inv.values))
        self.assertTrue(np.array_equal(ref_q.values, mat.ref_q.values))

    def test_kernel(self):
        mat = algebra.Matrix([[0, 1], [0, 0]])
        ker = mat.kernel()
        self.assertEqual(len(ker), 1)
        self.assertTrue(np.array_equal([1, 0], ker[0]))

        mat = algebra.Matrix([[1, 5], [0, 0]])
        ker = mat.kernel()
        self.assertEqual(len(ker), 1)
        self.assertTrue(np.array_equal([-5, 1], ker[0]))

        mat = algebra.Matrix(np.zeros([2, 2]))
        ker = mat.kernel()
        self.assertEqual(len(ker), 2)


class TestMatrixChainComplex(unittest.TestCase):

    def test_trivial(self):
        ranks = {0: 1}
        differentials = dict()
        cx = algebra.MatrixChainComplex(ranks=ranks, differentials=differentials, coeff_mod=2)
        self.assertEqual(cx.poincare_poly(), 1)

    def test_stabilization(self):
        ranks = {0: 1, 1: 1}
        differentials = {1: algebra.Matrix([[1]], coeff_mod=0)}
        cx = algebra.MatrixChainComplex(ranks=ranks, differentials=differentials, coeff_mod=0)
        self.assertEqual(cx.poincare_poly(), 0)

    def test_circle(self):
        ranks = {0: 1, 1: 1}
        differentials = {1: algebra.Matrix([[0]], coeff_mod=0)}
        cx = algebra.MatrixChainComplex(ranks=ranks, differentials=differentials, coeff_mod=0)
        self.assertEqual(cx.poincare_poly(), 1 + algebra.DEGREE_VAR)

    def test_rp2(self):
        ranks = {0: 1, 1: 1, 2: 1}
        differentials = {
            2: algebra.Matrix([[2]], coeff_mod=0),
            1: algebra.Matrix([[0]], coeff_mod=0)
        }
        cx = algebra.MatrixChainComplex(ranks=ranks, differentials=differentials, coeff_mod=0)
        self.assertEqual(cx.poincare_poly(), 1)

        ranks = {0: 1, 1: 1, 2: 1}
        differentials = {
            2: algebra.Matrix([[2]], coeff_mod=2),
            1: algebra.Matrix([[0]], coeff_mod=2)
        }
        cx = algebra.MatrixChainComplex(ranks=ranks, differentials=differentials, coeff_mod=2)
        self.assertEqual(cx.poincare_poly(), 1 + algebra.DEGREE_VAR + algebra.DEGREE_VAR ** 2)

    def test_non_diag(self):
        ranks = {0: 1, 1: 2}
        differentials = {
            1: algebra.Matrix([[1, 0]], coeff_mod=0)
        }
        cx = algebra.MatrixChainComplex(ranks=ranks, differentials=differentials, coeff_mod=0)
        self.assertEqual(cx.poincare_poly(), algebra.DEGREE_VAR)

        ranks = {0: 2, 1: 2}
        differentials = {
            1: algebra.Matrix([[1, 0], [0, 0]], coeff_mod=0)
        }
        cx = algebra.MatrixChainComplex(ranks=ranks, differentials=differentials, coeff_mod=0)
        self.assertEqual(cx.poincare_poly(), 1 + algebra.DEGREE_VAR)

        ranks = {0: 2, 1: 2}
        differentials = {
            1: algebra.Matrix([[0, 1], [0, 0]], coeff_mod=0)
        }
        cx = algebra.MatrixChainComplex(ranks=ranks, differentials=differentials, coeff_mod=0)
        cx.set_qrs_decomposition()
        self.assertEqual(cx.poincare_poly(), 1 + algebra.DEGREE_VAR)


class TestSpectralSequence(unittest.TestCase):

    def test_trivial(self):
        x = sympy.symbols('x')
        gradings = {x: 0}
        differentials = {x: algebra.Differential(0, coeff_mod=0)}
        filtration_levels = {x: 1}
        specseq = algebra.SpectralSequence(
            gradings=gradings, differentials=differentials, filtration_levels=filtration_levels, coeff_mod=0)
        p_poly = specseq.poincare_poly()
        self.assertEqual(p_poly, algebra.FILTRATION_VAR)

    def test_circle(self):
        # Morse function on a circle
        n, s = sympy.symbols('n, s')
        gradings = {n: 1, s: 0}
        differentials = {
            n: algebra.Differential(0, coeff_mod=0),
            s: algebra.Differential(0, coeff_mod=0)}
        filtration_levels = {n: 1, s: 1}
        specseq = algebra.SpectralSequence(
            gradings=gradings, differentials=differentials, filtration_levels=filtration_levels, coeff_mod=0)
        p_poly = specseq.poincare_poly()
        self.assertTrue(utils.poly_equal(p_poly, algebra.FILTRATION_VAR * (1 + algebra.DEGREE_VAR)))

    def test_sphere(self):
        # Morse function with a pair of critical points on S2 for north and south poles
        # This converges at the zeroth page
        n, s = sympy.symbols('n, s')
        gradings = {n: 2, s: 0}
        differentials = {
            n: algebra.Differential(0, coeff_mod=0),
            s: algebra.Differential(0, coeff_mod=0)}
        filtration_levels = {n: 2, s: 1}
        specseq = algebra.SpectralSequence(
            gradings=gradings, differentials=differentials, filtration_levels=filtration_levels, coeff_mod=0)
        p_poly = specseq.poincare_poly()
        expected = (
                (algebra.PAGE_VAR + 1) * algebra.FILTRATION_VAR
                * (1 + algebra.FILTRATION_VAR * algebra.DEGREE_VAR ** 2)
        )
        LOG.info('sphere')
        LOG.info(p_poly)
        LOG.info(expected)
        self.assertTrue(utils.poly_equal(p_poly, expected))

    def test_heart_sphere(self):
        # Try the heart shaped sphere, wth one of the humps higher than the other,
        # each critical point in its own filtration level
        w, x, y, z = sympy.symbols('w,x,y,z')
        gradings = {w: 2, x: 2, y: 1, z: 0}
        differentials = {
            w: algebra.Differential(y, coeff_mod=2),
            x: algebra.Differential(y, coeff_mod=2),
            y: algebra.Differential(0, coeff_mod=2),
            z: algebra.Differential(0, coeff_mod=2)}
        filtration_levels = {w: 4, x: 3, y: 2, z: 1}
        specseq = algebra.SpectralSequence(
            gradings=gradings, differentials=differentials, filtration_levels=filtration_levels, coeff_mod=2)
        p_poly = specseq.poincare_poly()
        # Checked by hand
        p = algebra.FILTRATION_VAR
        q = algebra.DEGREE_VAR
        r = algebra.PAGE_VAR
        expected = p + (q * p**2) + (p**3 + p**4)*q**2 + (r + r**2 + r**3)*(p + (p**4)*(q**2))
        LOG.info('heart sphere')
        LOG.info(p_poly)
        LOG.info(expected)
        self.assertTrue(utils.poly_equal(p_poly, expected))


class TestDGA(unittest.TestCase):

    def test_pickle(self):
        pd = ll.PlatDiagram(n_strands=4, front_crossings=[1, 1, 1], lazy_disks=False, lazy_lch=False, lazy_rsft=True)
        dga = pd.lch_dga
        with tempfile.TemporaryDirectory() as d:
            temp_name = os.path.join(d, 'blah.pk')
            dga.pickle(temp_name, compress=False)
            new_dga = algebra.DGA.from_pickle(temp_name, decompress=True)
        self.assertEqual(dga.augmentations, new_dga.augmentations)
        self.assertEqual(dga.coefficient_subs, new_dga.coefficient_subs)

    def test_augmentations_at_t_equals_1(self):
        """Augmentations and bilinearized homology are computed at t = 1, through coefficient_subs. They must match
        a DGA built from the differentials at t = 1. The trefoil has 5 augmentations to Z/2."""
        pd = ll.PlatDiagram(n_strands=4, front_crossings=[1, 1, 1], lazy_lch=True)
        pd.set_lch(coeff_mod=2)
        dga = pd.lch_dga
        self.assertTrue(any(d.expression.free_symbols & set(pd.t_symbols) for d in dga.differentials.values()))
        at_1 = algebra.DGA(
            gradings=dga.gradings, coeff_mod=2,
            differentials={g: algebra.Differential(at_t_equals_1(pd, d.expression), coeff_mod=2)
                           for g, d in dga.differentials.items()})
        self.assertEqual(dga.n_augs, 5)
        self.assertEqual(dga.augmentations, at_1.augmentations)
        self.assertEqual(dga.bilin_poly_list, at_1.bilin_poly_list)
        cylinder = dga.get_cylinder(lazy_augs=True, lazy_bilin=True)
        self.assertFalse(any(d.expression.free_symbols & set(pd.t_symbols) for d in cylinder.differentials.values()))


if __name__ == '__main__':
    unittest.main()
