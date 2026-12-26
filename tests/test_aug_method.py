"""The sweep as the source of the augmentations of an LCH DGA (aug_method='sweep'), against the solver."""
import os
import pickle
import tempfile
import unittest
from unittest import mock

import numpy as np
import pytest
import sympy

from helpers import solver_alone
from legendrian_links import PlatDiagram, aug_sweep, rulings
from legendrian_links.algebra import DGA, bitsliced, homotopy
from legendrian_links.algebra.aug_table import AugTable
from legendrian_links.aug_sweep import SweepLimitError, SweepSource
from test_aug_sweep import (
    FIGURE_EIGHT,
    HOPF,
    K15N41185,
    M5_2,
    M8_21,
    M15N52940,
    ODD_LINK,
    POLYFILLABLE,
    STABILIZED,
    TREFOIL,
    diagram,
)
from test_bitsliced import one_at_a_time

Q = sympy.Symbol('q')

# (diagram, grading_mod, maslov_shifts, {linearized polynomial: number of augmentations}, number of homotopy classes)
# over F_2 at t_j = -1
LINEARIZED = [
    (TREFOIL, 0, None, {Q + 2: 5}, 5), (TREFOIL, 2, None, {Q + 2: 5}, 5), (TREFOIL, 1, None, {3: 20}, 10),
    (FIGURE_EIGHT, 0, None, {2*Q + 1/Q: 2}, 1), (FIGURE_EIGHT, 1, None, {3: 48}, 6),
    (M5_2, 0, None, {Q**2 + Q + Q**-2: 1}, 1), (M5_2, 2, None, {Q + 2: 6}, 3),
    (M8_21, 0, None, {Q + 2: 12, 2*Q + 4 + 1/Q: 4}, 10), (M8_21, 2, None, {Q + 2: 12, 3*Q + 4: 4}, 10),
    (M8_21, 1, None, {3: 224, 7: 64}, 30),
    (POLYFILLABLE, 0, None, {Q + 1: 2, 2*Q + 2: 6, 2*Q + 3 + 1/Q: 2, 3*Q + 4 + 1/Q: 2}, 8),
    (POLYFILLABLE, 0, [0, 1], {2*Q + 2: 3, Q**2 + 3*Q + 2 + 1/Q + Q**-2: 2}, 5),
    (POLYFILLABLE, 1, None, {2: 64, 4: 96, 6: 48, 8: 16}, 36),
    (HOPF, 0, None, {3*Q + 1/Q: 1}, 1), (HOPF, 0, [1, 0], {Q + 1: 2, 2*Q + 2: 1}, 3), (HOPF, 1, None, {2: 8, 4: 4}, 8),
    (ODD_LINK, 3, None, {Q + 1: 2, 2*Q + 2: 1}, 3),
]


def lazy_diagram(case, p=2, **kwargs):
    """A diagram with its LCH DGA over F_p and no augmentations yet."""
    pd = diagram(case, lazy_disks=False, **kwargs)
    pd.set_lch(coeff_mod=p, lazy_augs=True, lazy_bilin=True)
    return pd


def both(pd, *args, **kwargs):
    """pd.lch_dga_with_shifts(...) with the augmentations of the solver, and with those of the sweep."""
    return (solver_alone(pd.lch_dga_with_shifts(*args, lazy_augs=True, **kwargs)),
            pd.lch_dga_with_shifts(*args, aug_method='sweep', **kwargs))


def renumbering(solver, sweep):
    """The number in the solver's list of each augmentation of the sweep's list."""
    number = {frozenset(aug.items()): i for i, aug in enumerate(solver.augmentations)}
    return [number[frozenset(aug.items())] for aug in sweep.augmentations]


class TestAgainstSolver(unittest.TestCase):

    def assert_same_augmentations(self, solver, sweep):
        """The same set of dicts, with the same keys and types of values."""
        self.assertIsInstance(sweep.augmentations_compressed, AugTable)
        self.assertNotIsInstance(solver.augmentations_compressed, AugTable)
        self.assertEqual((sweep.n_augs, len(sweep.augmentations)), (solver.n_augs, solver.n_augs))
        self.assertEqual(sorted(renumbering(solver, sweep)), list(range(solver.n_augs)))
        self.assertTrue(sweep.has_all_augmentations())
        for dga in (solver, sweep):
            for aug in dga.augmentations:
                self.assertEqual(aug.keys(), {g for g, degree in dga.gradings.items() if degree == 0})
                self.assertTrue(all(isinstance(v, sympy.Integer) for v in aug.values()))

    def test_same_augmentations(self):
        for case, p, grading_mod, shifts in [
            (TREFOIL, 2, 0, None), (TREFOIL, 3, 1, None), (TREFOIL, 5, 2, None), (FIGURE_EIGHT, 5, 0, None),
            (FIGURE_EIGHT, 2, 3, None), (M5_2, 3, 2, None), (M8_21, 2, 1, None), (M8_21, 3, 0, None),
            (POLYFILLABLE, 5, 0, None), (POLYFILLABLE, 3, 0, [2, 0]), (POLYFILLABLE, 2, 0, [0, 1]),
            (POLYFILLABLE, 2, 1, None), (ODD_LINK, 2, 3, None), (ODD_LINK, 3, 3, None), (ODD_LINK, 5, 3, None),
            (HOPF, 3, 1, None), (HOPF, 2, 0, None), ('m10_132_nv', 2, 0, None), (STABILIZED, 3, 2, None),
        ]:
            with self.subTest(case=case, p=p, grading_mod=grading_mod, shifts=shifts):
                self.assert_same_augmentations(*both(lazy_diagram(case, p), shifts, None, grading_mod))

    def test_edge_cases(self):
        """The Hopf link with grading_mod 0 has no generator of degree 0 and one augmentation, the zero map. m(10_132)
        has generators of degree 0 and no augmentation."""
        hopf, none = (diagram(case, lazy_disks=False) for case in (HOPF, 'm10_132_nv'))
        for pd in (hopf, none):
            pd.set_lch(aug_method='sweep')
        self.assertEqual((hopf.lch_dga.augmentations, hopf.lch_dga.n_augs), ([{}], 1))
        self.assertEqual((none.lch_dga.augmentations, none.lch_dga.n_augs, none.lch_dga.lin_poly_list), ([], 0, []))
        self.assertGreater(len(none.lch_dga.augmentations_compressed.generators), 0)
        self.assertEqual(none.lch_dga.linearized_poincare_counts(), {})

    def test_two_copy(self):
        self.assert_same_augmentations(*both(lazy_diagram(TREFOIL, n_copy=2)))

    def test_every_choice_of_units(self):
        """t_values='all' gives each DGA the sweep at its own units, and a tuple gives one DGA."""
        solver, sweep = (diagram(POLYFILLABLE, lazy_disks=False) for _ in range(2))
        solver.set_lch(coeff_mod=5, t_values='all', lazy_bilin=True)
        sweep.set_lch(coeff_mod=5, t_values='all', lazy_bilin=True, aug_method='sweep')
        self.assertEqual(list(sweep.lch_dgas_by_t), list(solver.lch_dgas_by_t))
        self.assertEqual({t: n for t, n in sweep.lch_n_augs_by_t.items() if n},
                         {(-1, -1): 150, (1, 1): 20, (2, -2): 20, (-2, 2): 20})
        for t_values, dga in sweep.lch_dgas_by_t.items():
            self.assert_same_augmentations(solver.lch_dgas_by_t[t_values], dga)
        self.assertIs(sweep.lch_dga, sweep.lch_dgas_by_t[-1, -1])
        self.assert_same_augmentations(*both(solver, None, (2, -2)))
        expected = sweep.lch_dgas_by_t[2, -2].augmentations
        sweep.set_lch(coeff_mod=5, t_values=(2, -2), lazy_bilin=True, aug_method='sweep')
        self.assertEqual(sweep.lch_dga.augmentations, expected)
        self.assertIsNone(sweep.lch_dgas_by_t)

    def test_order(self):
        """The two lists of the trefoil over F_2, by the values at the three front crossings."""
        rows = [[''.join(str(aug[g]) for g in dga.gradings if g in aug) for aug in dga.augmentations]
                for dga in both(lazy_diagram(TREFOIL))]
        self.assertEqual(rows, [['011', '001', '110', '100', '111'], ['001', '011', '100', '110', '111']])

    def test_everything_numbered_by_augmentation(self):
        """Polynomials of all pairs, homotopy classes, cardinality and NRSS's formulas, after renumbering."""
        for case, p, grading_mod, shifts in [
            (TREFOIL, 2, 0, None), (TREFOIL, 2, 1, None), (TREFOIL, 3, 0, None), (TREFOIL, 3, 2, None),
            (FIGURE_EIGHT, 2, 0, None), (M5_2, 3, 2, None), (M8_21, 2, 0, None), (POLYFILLABLE, 2, 0, [0, 1]),
            (POLYFILLABLE, 3, 0, None), (ODD_LINK, 2, 3, None),
        ]:
            with self.subTest(case=case, p=p, grading_mod=grading_mod, shifts=shifts):
                pd = lazy_diagram(case, p)
                solver, sweep = both(pd, shifts, None, grading_mod)
                number = renumbering(solver, sweep)
                for dga in (solver, sweep):
                    dga.set_all_bilin()
                    dga.set_homotopy_classes()
                self.assertEqual({(number[i], number[j]): poly for (i, j), poly in sweep.bilin_polys.items()},
                                 solver.bilin_polys)
                self.assertEqual((sweep.lin_poly_list, sweep.bilin_poly_list),
                                 (solver.lin_poly_list, solver.bilin_poly_list))
                self.assertEqual(sorted(sorted(number[i] for i in members) for members in sweep.homotopy_classes),
                                 sorted(solver.homotopy_classes))
                # The reason can name an augmentation by its number, so only the values are compared
                self.assertEqual(sweep.homotopy_cardinality().value, solver.homotopy_cardinality().value)
                if pd.n_components == 1 and grading_mod == 0:
                    ours, theirs = rulings.nrss_check(pd, sweep), rulings.nrss_check(pd, solver)
                    self.assertTrue(ours.agrees())
                    self.assertEqual((ours.cardinality.value, *ours[1:]), (theirs.cardinality.value, *theirs[1:]))

    def test_homotopy_class_counts(self):
        """The numbers of homotopy classes by linearized polynomial, over F_2 also from a table that is never
        expanded."""
        for case, over_f2 in ((TREFOIL, {Q + 2: 5}), (M8_21, {Q + 2: 6, 2*Q + 4 + 1/Q: 4})):
            for p in (2, 3):
                with self.subTest(case=case, p=p):
                    pd = lazy_diagram(case, p)
                    solver, sweep = (homotopy.homotopy_class_counts(dga) for dga in both(pd))
                    self.assertEqual(sweep, solver)
                    self.assertGreater(len(sweep), 0)
                    if p == 2:
                        self.assertEqual(sweep, over_f2)
                        table_only = pd.lch_dga_with_shifts(aug_method='sweep', lazy_augs=True)
                        table_only.set_augmentations(decompress=False)
                        self.assertEqual(homotopy.homotopy_class_counts(table_only), over_f2)
                        self.assertIsNone(table_only.augmentations)


class TestLinearizedCounts(unittest.TestCase):

    def test_stated_values(self):
        """The counts from the table, those of one augmentation at a time, and the number of homotopy classes."""
        for case, grading_mod, shifts, expected, n_classes in LINEARIZED:
            with self.subTest(case=case, grading_mod=grading_mod, shifts=shifts):
                dga = lazy_diagram(case).lch_dga_with_shifts(shifts, None, grading_mod, aug_method='sweep')
                self.assertEqual(dga.linearized_poincare_counts(), expected)
                self.assertEqual(dict(one_at_a_time(dga)), expected)
                dga.set_homotopy_classes()
                self.assertEqual(dga.n_homotopy_classes, n_classes)

    def test_chunks_give_the_same_counts(self):
        dga = lazy_diagram(M8_21).lch_dga_with_shifts(grading_mod=1, aug_method='sweep', lazy_augs=True)
        for lane_bits in (1, 3, 6, 7):
            self.assertEqual(bitsliced.linearized_poincare_counts(dga, lane_bits=lane_bits),
                             {((0, 3),): 224, ((0, 7),): 64}, lane_bits)
        self.assertIsNone(dga.augmentations)

    def check_large(self, case, grading_mod, expected, n_rows, n_free=0):
        """The counts of a diagram over F_2 from its table, never expanded."""
        dga = lazy_diagram(case).lch_dga_with_shifts(grading_mod=grading_mod, aug_method='sweep', lazy_augs=True)
        dga.set_augmentations(decompress=False)
        table = dga.augmentations_compressed
        self.assertEqual((len(table), len(table.free), dga.n_augs), (n_rows, n_free, sum(expected.values())))
        self.assertEqual(dga.linearized_poincare_counts(), expected)
        self.assertIsNone(dga.augmentations)

    def test_large_lists(self):
        self.check_large(M15N52940, 0, {Q + 8: 29888, 2*Q + 10 + 1/Q: 2560}, 32448)
        self.check_large(M15N52940, 2, {Q + 8: 29888, 3*Q + 10: 2560}, 32448)
        self.check_large(K15N41185, 0, {Q + 12: 414528}, 414528)

    @pytest.mark.slow
    def test_large_ungraded_list(self):
        self.check_large(M15N52940, 1, {5: 2621440, 9: 61210624, 13: 5242880}, 2158592, n_free=5)


class TestPickle(unittest.TestCase):

    def test_round_trip(self):
        """An LCH DGA with a table and its polynomials (test_aug_table.py has the options of pickle)."""
        pd = diagram(M8_21, lazy_disks=False)
        pd.set_lch(aug_method='sweep')
        dga = pd.lch_dga
        with tempfile.TemporaryDirectory() as d:
            dga.pickle(os.path.join(d, 'sweep.pk'))
            loaded = DGA.from_pickle(os.path.join(d, 'sweep.pk'), decompress=True)
        self.assertEqual((loaded.augmentations, loaded.bilin_polys, loaded.lin_poly_list),
                         (dga.augmentations, dga.bilin_polys, dga.lin_poly_list))
        self.assertEqual(loaded.linearized_poincare_counts(), {Q + 2: 12, 2*Q + 4 + 1/Q: 4})


class TestRefusals(unittest.TestCase):

    def assert_refused(self, message, pd, build):
        """build raises ValueError before any DGA is made, and leaves the DGAs of pd as they were."""
        before = (pd.lch_dga, pd.lch_dgas_by_t)
        with mock.patch('legendrian_links.lch.algebra.DGA') as dga, self.assertRaisesRegex(ValueError, message):
            build()
        dga.assert_not_called()
        self.assertIs(pd.lch_dga, before[0])
        self.assertIs(pd.lch_dgas_by_t, before[1])

    def test_set_lch(self):
        handle = {'num_one_handle': 1, 'num_strands_per_handle': [2], 'lazy_disks': False}
        for pd, coeff_mod, message in [
            (diagram(TREFOIL, **handle), 2, '1-handles'),
            (diagram(TREFOIL, handle_max_degree=0, **handle), 2, 'without 1-handles'),
            *[(lazy_diagram(TREFOIL), coeff_mod, 'prime') for coeff_mod in (0, 1, 4)],
            (lazy_diagram(STABILIZED), 2, 'does not divide 2 rot'),
        ]:
            for t_values in (None, 'all'):
                for lazy in (False, True):
                    self.assert_refused(message, pd, lambda: pd.set_lch(
                        lazy_augs=lazy, lazy_bilin=True, coeff_mod=coeff_mod, t_values=t_values, aug_method='sweep'))

    def test_lch_dga_with_shifts(self):
        pd = lazy_diagram(POLYFILLABLE, 3)
        self.assert_refused('must be even', pd, lambda: pd.lch_dga_with_shifts([0, 1], aug_method='sweep'))
        self.assert_refused('units', pd, lambda: pd.lch_dga_with_shifts(t_values=[1, 3], aug_method='sweep'))
        over_z = lazy_diagram(TREFOIL, 0)
        self.assert_refused('prime', over_z, lambda: over_z.lch_dga_with_shifts(aug_method='sweep'))
        stabilized = lazy_diagram(STABILIZED)
        self.assert_refused('degree -2 rot', stabilized,
                            lambda: stabilized.lch_dga_with_shifts(grading_mod=3, aug_method='sweep'))

    def test_unknown_method(self):
        pd = lazy_diagram(TREFOIL)
        self.assert_refused("not 'sweeps'", pd, lambda: pd.set_lch(aug_method='sweeps'))
        self.assert_refused("not None", pd, lambda: pd.lch_dga_with_shifts(aug_method=None))


class TestState(unittest.TestCase):

    def test_a_limit_inside_set_lch(self):
        """A limit that is hit at the second choice of units leaves lch_dga and lch_dgas_by_t as they were, also
        before the first set_lch."""
        listed, limit = aug_sweep.list_augmentations, SweepLimitError('too long', 'max_rows')
        pd = diagram(HOPF, lazy_disks=False)
        for _ in range(2):
            before = (pd.lch_dga, pd.lch_dgas_by_t)
            found = listed(aug_sweep.plat_front(pd, 3))
            with (mock.patch.object(aug_sweep, 'list_augmentations', side_effect=[found, limit]) as mocked,
                  self.assertRaises(SweepLimitError)):
                pd.set_lch(coeff_mod=3, t_values='all', aug_method='sweep')
            self.assertEqual(mocked.call_count, 2)
            self.assertIs(pd.lch_dga, before[0])
            self.assertIs(pd.lch_dgas_by_t, before[1])
            pd.set_lch(coeff_mod=2, t_values='all')

    def test_lazy_augs_remembers_the_sweep(self):
        pd = lazy_diagram(M8_21)
        self.assertIsNone(pd.lch_dga.aug_source)
        pd.set_lch(lazy_augs=True, lazy_bilin=True, aug_method='sweep')
        for dga in (pd.lch_dga, pd.lch_dga_with_shifts(aug_method='sweep', lazy_augs=True)):
            self.assertIsNone(dga.augmentations_compressed)
            dga.set_augmentations(decompress=False)
            self.assertIsInstance(dga.augmentations_compressed, AugTable)
            self.assertEqual((dga.augmentations, dga.n_augs), (None, 16))
        self.assertIsNone(pd.lch_dga_with_shifts(lazy_augs=True).augmentations_compressed)

    def test_limits(self):
        """The limits and prune are arguments of set_augmentations, and a limit that is hit changes nothing."""
        pd = lazy_diagram(M8_21)
        dga = pd.lch_dga_with_shifts(aug_method='sweep')
        dga.set_all_bilin()
        before = (dga.augmentations, dga.augmentations_compressed, dga.n_augs, dga.bilin_polys, dga.lin_poly_list)
        for limit, value in (('max_rows', 15), ('max_matrices', 1), ('max_bytes', 100)):
            with self.assertRaises(SweepLimitError) as caught:
                dga.set_augmentations(decompress=False, **{limit: value})
            self.assertEqual(caught.exception.limit, limit)
        for old, new in zip(before, (dga.augmentations, dga.augmentations_compressed, dga.n_augs, dga.bilin_polys,
                                     dga.lin_poly_list), strict=True):
            self.assertIs(old, new)
        with mock.patch.object(aug_sweep, 'list_augmentations', wraps=aug_sweep.list_augmentations) as mocked:
            dga.set_augmentations(max_rows=16, prune=False)
        self.assertEqual((mocked.call_args.kwargs['max_rows'], mocked.call_args.kwargs['prune']), (16, False))
        self.assertEqual(dga.augmentations, before[0])
        with self.assertRaises(TypeError):
            dga.set_augmentations(max_row=16)

    def test_fill_na(self):
        """The trefoil with grading_mod 1 over F_2: only the 2 right cusps are free in the sweep's table, so fill_na=0
        keeps 5 of the 20 augmentations. The solver leaves a front crossing free too and keeps 3."""
        for aug_method, n_kept in (('sweep', 5), ('solver', 3)):
            dga = lazy_diagram(TREFOIL).lch_dga_with_shifts(grading_mod=1, aug_method=aug_method)
            self.assertEqual(dga.n_augs, 20)
            dga.decompress_augmentations(fill_na=0)
            self.assertEqual((dga.n_augs, dga.has_all_augmentations()), (n_kept, False))
            with self.assertRaisesRegex(ValueError, 'fill_na'):
                dga.homotopy_cardinality()
            with self.assertRaises(ValueError):
                rulings.nrss_check(lazy_diagram(TREFOIL), dga)
            with self.assertRaisesRegex(ValueError, 'fill_na'):
                dga.decompress_augmentations(fill_na=2)


class TestSweepSource(unittest.TestCase):

    def test_holds_no_diagram(self):
        """The source survives a pickle on its own, equal to what it was, and names no PlatDiagram there."""
        source = lazy_diagram(TREFOIL).lch_dga_with_shifts(grading_mod=1, aug_method='sweep').aug_source
        data = pickle.dumps(source)
        self.assertNotIn(PlatDiagram.__name__.encode(), data)
        self.assertEqual(pickle.loads(data), source)
        self.assertEqual(pickle.loads(data)().values.tolist(), source().values.tolist())

    def test_checks(self):
        source = lazy_diagram(M8_21).lch_dga_with_shifts(aug_method='sweep').aug_source
        with self.assertRaisesRegex(ValueError, '8 crossings and 3 right cusps'):
            SweepSource(source.front, source.crossing_generators[1:], source.cusp_generators)
        self.assertLess(len(source().generators), 8)
        everywhere = aug_sweep.AugmentationList(np.ones((1, 8), dtype=np.int8), 0)
        with (mock.patch.object(aug_sweep, 'list_augmentations', return_value=everywhere),
              self.assertRaisesRegex(RuntimeError, 'nonzero degree')):
            source()


if __name__ == "__main__":
    unittest.main()
