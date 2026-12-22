"""AugTable (algebra/aug_table.py) on its own, and in a DGA that takes its augmentations from a source."""
import pickle
import unittest

import numpy as np
import sympy

from legendrian_links.algebra.aug_table import AugTable
from legendrian_links.polynomials import UNSET_VAR, expand_zero_set_from_unset

X, Y, Z = sympy.symbols('x y z', commutative=False)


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


if __name__ == "__main__":
    unittest.main()
