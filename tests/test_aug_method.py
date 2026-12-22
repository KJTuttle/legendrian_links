"""The sweep as the source of the augmentations of an LCH DGA (aug_method='sweep'), against the solver."""
import pickle
import unittest
from unittest import mock

import numpy as np

from legendrian_links import PlatDiagram, aug_sweep, rulings
from legendrian_links.algebra.aug_table import AugTable
from legendrian_links.aug_sweep import SweepLimitError, SweepSource
from test_aug_sweep import HOPF, M8_21, POLYFILLABLE, STABILIZED, TREFOIL, diagram


def lazy_diagram(case, p=2, **kwargs):
    """A diagram with its LCH DGA over F_p and no augmentations yet."""
    pd = diagram(case, lazy_disks=False, **kwargs)
    pd.set_lch(coeff_mod=p, lazy_augs=True, lazy_bilin=True)
    return pd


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
