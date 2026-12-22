"""AugTable (algebra/aug_table.py) on its own, and in a DGA that takes its augmentations from a source."""
import os
import pickle
import tempfile
import unittest

import numpy as np
import sympy

from legendrian_links.algebra import DGA, Differential
from legendrian_links.algebra.aug_table import AugTable
from legendrian_links.polynomials import UNSET_VAR, expand_zero_set_from_unset

W, X, Y, Z = sympy.symbols('w x y z', commutative=False)


def table(rows, generators=(X, Y), free=(), dtype=np.int8):
    return AugTable(np.array(rows, dtype=dtype).reshape(len(rows), len(generators)), generators, free)


class TestAugTable(unittest.TestCase):

    def test_items_are_compressed_solutions(self):
        found = table([[0, 2], [1, 0]], free=[Z])
        self.assertEqual(list(found), [{X: 0, Y: 2, Z: UNSET_VAR}, {X: 1, Y: 0, Z: UNSET_VAR}])
        self.assertEqual(found[-1], {X: 1, Y: 0, Z: UNSET_VAR})
        self.assertIs(type(found[0][X]), int)
        with self.assertRaises(IndexError):
            found[2]

    def test_slice_is_a_table(self):
        part = table([[0, 2], [1, 0], [1, 1]], free=[Z])[1:]
        self.assertIsInstance(part, AugTable)
        self.assertEqual((part.values.tolist(), part.generators, part.free), ([[1, 0], [1, 1]], (X, Y), (Z,)))

    def test_expand(self):
        """Lexicographic order, and the same dicts as expanding the items one by one, with the same types."""
        found = table([[0, 2], [1, 0]], free=[Z])
        full = found.expand(3)
        self.assertEqual([tuple(aug.values()) for aug in full],
                         [(0, 2, 0), (0, 2, 1), (0, 2, 2), (1, 0, 0), (1, 0, 1), (1, 0, 2)])
        self.assertEqual(found.n_augmentations(3), 6)
        for fill_na in (None, 0, 2):
            ours, theirs = (sorted(augs, key=str) for augs in
                            (found.expand(3, fill_na), expand_zero_set_from_unset(list(found), 3, fill_na)))
            self.assertEqual(ours, theirs)
            self.assertEqual([[type(v) for v in aug.values()] for aug in ours],
                             [[type(v) for v in aug.values()] for aug in theirs])

    def test_expand_varies_the_last_free_generator_fastest(self):
        self.assertEqual([tuple(aug.values()) for aug in table([[1]], [X], [Y, Z]).expand(2)],
                         [(1, 0, 0), (1, 0, 1), (1, 1, 0), (1, 1, 1)])

    def test_expand_refuses_a_bad_fill_na(self):
        """As expand_zero_set_from_unset does, also when no generator is free."""
        for found in (table([[0, 1]], free=[Z]), table([[0, 1]])):
            for fill_na in (-1, 3):
                with self.assertRaisesRegex(ValueError, 'fill_na'):
                    found.expand(3, fill_na)

    def test_edge_cases(self):
        none, zero_map = table([]), AugTable(np.zeros((1, 0), dtype=np.int8), [])
        self.assertEqual((len(none), none.n_augmentations(2), none.expand(2)), (0, 0, []))
        self.assertEqual((len(zero_map), zero_map.n_augmentations(2), zero_map.expand(2)), (1, 1, [{}]))
        none.validate([X, Y], 2)
        zero_map.validate([], 2)

    def test_refuses_a_bad_shape(self):
        for values, generators, free in [
            (np.zeros(2, dtype=np.int8), [X, Y], []), (np.zeros((1, 2)), [X, Y], []),
            (np.zeros((1, 2), dtype=np.int8), [X], []), (np.zeros((1, 2), dtype=np.int8), [X, X], []),
            (np.zeros((1, 2), dtype=np.int8), [X, Y], [Y]), (np.zeros((1, 1), dtype=np.int8), [X], [Y, Y]),
        ]:
            with self.assertRaises(ValueError):
                AugTable(values, generators, free)

    def test_validate(self):
        found = table([[0, 2], [1, 0]], free=[Z])
        found.validate([Z, Y, X], 3)
        for generators, p, message in [([X, Y], 3, 'not of degree 0'), ([X, Y, Z, sympy.Symbol('w')], 3, 'missing'),
                                       ([X, Y, Z], 2, r'0, \.\.\., 1')]:
            with self.assertRaisesRegex(ValueError, message):
                found.validate(generators, p)
        with self.assertRaisesRegex(ValueError, 'must lie in'):
            table([[0, -1]]).validate([X, Y], 3)

    def test_read_only(self):
        values = np.zeros((1, 2), dtype=np.int8)
        with self.assertRaises(ValueError):
            AugTable(values, [X, Y]).values[0, 0] = 1
        values[0, 0] = 1        # the array that was given stays writable

    def test_pickle(self):
        found = pickle.loads(pickle.dumps(table([[0, 2], [1, 0]], free=[Z])[1:]))
        self.assertEqual((found.values.tolist(), found.values.dtype, found.generators, found.free),
                         ([[1, 0]], np.int8, (X, Y), (Z,)))
        with self.assertRaises(ValueError):
            found.values[0, 0] = 0


class TestSource(unittest.TestCase):
    """The DGA with d(w) = 1 + x y over Z/3, w of degree 1 and x, y, z of degree 0: x y = 2 and z is free."""

    def dga(self, source, **kwargs):
        differentials = {W: 1 + X * Y, X: 0, Y: 0, Z: 0}
        return DGA(gradings={W: 1, X: 0, Y: 0, Z: 0}, coeff_mod=3, aug_source=source, **kwargs,
                   differentials={g: Differential(d, coeff_mod=3) for g, d in differentials.items()})

    @staticmethod
    def source(**options):
        """The whole list. The option raises stands for a limit that is hit."""
        if options.pop('raises', False):
            raise ValueError('a limit')
        assert not options
        return table([[1, 2], [2, 1]], free=[Z])

    def state(self, dga):
        return (dga.augmentations, dga.augmentations_compressed, dga.n_augs, dga.n_augs_compressed, dga.bilin_polys,
                dga.lin_poly_list, dga.bilin_poly_list, dga.homotopy_classes, dga.n_homotopy_classes)

    def test_same_as_the_solver(self):
        ours, theirs = self.dga(self.source), self.dga(None)
        self.assertEqual([[int(aug[g]) for g in (X, Y, Z)] for aug in ours.augmentations],
                         [[1, 2, 0], [1, 2, 1], [1, 2, 2], [2, 1, 0], [2, 1, 1], [2, 1, 2]])
        self.assertCountEqual(ours.augmentations, theirs.augmentations)
        self.assertEqual((ours.n_augs, ours.n_augs_compressed, ours.has_all_augmentations()), (6, 2, True))
        self.assertEqual(ours.lin_poly_list, theirs.lin_poly_list)
        self.assertEqual(ours.get_decompressed_augmentations(1, 2), ours.augmentations[3:])

    def test_fill_na(self):
        dga = self.dga(self.source, aug_fill_na=1, lazy_bilin=True)
        self.assertEqual([aug[Z] for aug in dga.augmentations], [1, 1])
        self.assertFalse(dga.has_all_augmentations())
        with self.assertRaisesRegex(ValueError, 'fill_na'):
            dga.decompress_augmentations(fill_na=3)
        self.assertEqual(dga.n_augs, 2)

    def test_options(self):
        dga = self.dga(self.source, lazy_augs=True, lazy_bilin=True)
        for options in ({'batch_size': 1}, {'filtered': True}):
            with self.assertRaisesRegex(ValueError, 'options of the solver'):
                dga.set_augmentations(**options)
        self.assertIsNone(dga.augmentations_compressed)
        dga.aug_source = None
        with self.assertRaisesRegex(TypeError, 'max_rows'):
            dga.set_augmentations(max_rows=1)

    def test_nothing_changes_when_the_source_fails(self):
        """When the source raises, and for tables that do not fit the DGA."""
        dga = self.dga(self.source)
        dga.set_homotopy_classes()
        before = self.state(dga)
        with self.assertRaisesRegex(ValueError, 'a limit'):
            dga.set_augmentations(decompress=False, raises=True)
        for bad in (table([[1, 2]]), table([[1, 2]], [X, W], [Y, Z]), table([[1, 3]], free=[Z])):
            dga.aug_source = lambda bad=bad: bad
            with self.assertRaises(ValueError):
                dga.set_augmentations(decompress=False)
        for old, new in zip(before, self.state(dga), strict=True):
            self.assertIs(old, new)

    def test_switching_clears(self):
        """Each method in turn, with decompress=False, leaves nothing that the other one numbered."""
        dga = self.dga(self.source)
        for source in (None, self.source):
            dga.set_augmentations()
            dga.set_all_bilin()
            dga.set_homotopy_classes()
            dga.aug_source = source
            dga.set_augmentations(decompress=False)
            self.assertEqual(isinstance(dga.augmentations_compressed, AugTable), source is not None)
            self.assertEqual(self.state(dga)[4:], ({}, None, None, None, None))
            self.assertEqual((dga.augmentations, dga.n_augs), (None, 6))

    def test_pickle(self):
        """With and without the expanded list and polynomials, which come back as they were."""
        for expanded in (True, False):
            dga = self.dga(self.source, lazy_augs=True, lazy_bilin=True)
            dga.set_augmentations(decompress=expanded)
            if expanded:
                dga.set_all_bilin()
            for compress in (True, False):
                with tempfile.TemporaryDirectory() as d:
                    dga.pickle(os.path.join(d, 'table.pk'), compress=compress)
                    loaded, full = (DGA.from_pickle(os.path.join(d, 'table.pk'), decompress=decompress)
                                    for decompress in (False, True))
                self.assertIsInstance(loaded.augmentations_compressed, AugTable)
                self.assertEqual(loaded.augmentations, dga.augmentations if expanded and not compress else None)
                self.assertEqual((loaded.pickle_format, loaded.n_augs, loaded.n_augs_compressed), (3, 6, 2))
                self.assertEqual(full.augmentations, self.source().expand(3))
                self.assertTrue(full.has_all_augmentations())
                for other in (loaded, full):
                    self.assertEqual((other.bilin_polys, other.lin_poly_list, other.bilin_poly_list),
                                     (dga.bilin_polys, dga.lin_poly_list, dga.bilin_poly_list))
                self.assertIsNone(loaded.aug_source)
                loaded.set_augmentations()      # by the solver
                self.assertNotIsInstance(loaded.augmentations_compressed, AugTable)
                self.assertCountEqual(loaded.augmentations, full.augmentations)


if __name__ == "__main__":
    unittest.main()
