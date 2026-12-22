import unittest

import numpy as np
import sympy

import legendrian_links as ll
from helpers import apply_differential, generators_by_index, term_degree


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

        # Each capping path should have rotation an odd multiple of 1/2. Capping paths are only a cross-check of
        # the RSFT gradings and are not built by default, so build them here to check them for every link.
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
                self.assertEqual(term_degree(term, gradings), gradings[g] - 1, f"term {term} of d({g}), {msg}")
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

    def test_arguments_out_of_range(self):
        for arguments, message in (
            ({'front_crossings': [3]}, 'Crossing 3'),
            ({'front_crossings': [-1]}, 'Crossing -1'),
            ({'front_crossings': [3], 'lazy_disks': True}, 'Crossing 3'),
            ({'front_crossings': [1, 1], 'n_copy': 0}, 'n_copy'),
            ({'front_crossings': [1, 1], 'orientation_flips': [True]}, 'orientation_flips'),
        ):
            with self.subTest(arguments=arguments), self.assertRaisesRegex(ValueError, message):
                ll.PlatDiagram(n_strands=4, **arguments)

    def test_t_values_must_be_units(self):
        pd = ll.PlatDiagram(n_strands=4, front_crossings=[1, 1])
        for coeff_mod, t_values in ((3, (0, -1)), (3, (3, 1)), (5, (10, 1)), (0, (2, 1))):
            with self.subTest(coeff_mod=coeff_mod, t_values=t_values), self.assertRaisesRegex(ValueError, 'units'):
                pd.set_lch(coeff_mod=coeff_mod, t_values=t_values, lazy_augs=True, lazy_bilin=True)
        for coeff_mod, t_values in ((3, (2, 1)), (5, (3, -1)), (0, (-1, 1))):
            pd.set_lch(coeff_mod=coeff_mod, t_values=t_values, lazy_augs=True, lazy_bilin=True)


if __name__ == '__main__':
    unittest.main()
