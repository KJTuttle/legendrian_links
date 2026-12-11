import os
import tempfile
import unittest
import legendrian_links as ll
from legendrian_links import algebra
from helpers import at_t_equals_1, comparable_list_of_dicts as comparable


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

    def test_pickle_from_old_modules(self):
        """A trefoil LCH DGA over Z/2 pickled before the package existed, when Differential lived in the top-level
        module algebra. It still loads, with the same differentials and augmentations as one computed now."""
        old = ll.DGA.from_pickle(os.path.join(os.path.dirname(__file__), 'data', 'trefoil_lch_mod2_old_modules.pk'),
                                 decompress=True)
        pd = ll.PlatDiagram(n_strands=4, front_crossings=[1, 1, 1], lazy_lch=True)
        pd.set_lch(coeff_mod=2)
        with tempfile.TemporaryDirectory() as d:
            temp_name = os.path.join(d, 'new.pk')
            pd.lch_dga.pickle(temp_name, compress=True)
            dga = ll.DGA.from_pickle(temp_name, decompress=True)
        self.assertEqual({str(g): str(d.expression) for g, d in old.differentials.items()},
                         {str(g): str(d.expression) for g, d in dga.differentials.items()})
        self.assertEqual(len(old.augmentations), 5)
        self.assertEqual(comparable(old.augmentations), comparable(dga.augmentations))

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
