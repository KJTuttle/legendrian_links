"""linearized_poincare_counts (algebra/bitsliced.py) against DGA.bilin_poincare_poly, one augmentation at a time."""
import unittest
from collections import Counter

import numpy as np
import pytest
import sympy

import legendrian_links as ll
from legendrian_links import algebra
from legendrian_links.algebra import bitsliced
from legendrian_links.algebra.aug_table import AugTable
from legendrian_links.data import LINKS

# Knots and a link from links.json, at gradings where they have augmentations (m = 1 has the most)
CASES = [('m3_1', 0), ('m8_21', 0), ('m8_21', 1), ('m8_21', 2), ('4_1', 1), ('m6_1_2', 1), ('m5_2_1', 1)]


# Petkova-Schwartz grid G1312 (m10n4) as a plat (tests/test_petkova_lch.py), ungraded: 20,992 augmentations whose
# 22 compressed solutions have free generators that change no entry of the linearized differential
G1312 = (6, [1, 2, 3, 4, 2, 4, 3, 3, 2, 4, 0, 2, 4, 3, 2, 2, 2, 1])


def regraded_dga(name, m, decompress=True):
    data = LINKS[name] if isinstance(name, str) else dict(zip(('n_strands', 'front_crossings'), name, strict=True))
    pd = ll.PlatDiagram(n_strands=data['n_strands'], front_crossings=data['front_crossings'], lazy_disks=False,
                        lazy_lch=True, lazy_rsft=True)
    pd.set_lch(lazy_augs=True, lazy_bilin=True, coeff_mod=2)
    base = pd.lch_dga
    dga = algebra.DGA(gradings={g: (v % m if m else v) for g, v in base.gradings.items()},
                      differentials=base.differentials, coeff_mod=2, grading_mod=m,
                      coefficient_subs=base.coefficient_subs, coefficient_gradings=base.coefficient_gradings,
                      lazy_augs=True, lazy_bilin=True)
    dga.set_augmentations(decompress=decompress)
    return dga


def one_at_a_time(dga):
    return Counter(sympy.expand(dga.bilin_poincare_poly(aug, aug)) for aug in dga.augmentations)


class TestLinearizedPoincareCounts(unittest.TestCase):

    def test_matches_one_augmentation_at_a_time(self):
        for name, m in CASES:
            with self.subTest(name=name, m=m):
                dga = regraded_dga(name, m)
                self.assertGreater(dga.n_augs, 0)
                expected = one_at_a_time(dga)
                counts = bitsliced.linearized_poincare_polys(dga)
                self.assertEqual({sympy.expand(p): n for p, n in counts.items()}, dict(expected))
                self.assertEqual(sum(counts.values()), dga.n_augs)

    @pytest.mark.slow
    def test_petkova_grid_ungraded(self):
        """A grid where most free generators are skipped: same counts as one augmentation at a time (about 20 s)."""
        dga = regraded_dga(G1312, 1)
        counts = bitsliced.linearized_poincare_counts(dga)
        self.assertEqual(counts, {((0, 5),): 15872, ((0, 9),): 5120})
        self.assertEqual(one_at_a_time(dga), Counter({5: 15872, 9: 5120}))

    def test_skips_free_generators_that_change_nothing(self):
        """Without expanding: G1312 at m = 1 gives the same counts as test_petkova_grid_ungraded checks."""
        dga = regraded_dga(G1312, 1, decompress=False)
        self.assertEqual(bitsliced.linearized_poincare_counts(dga), {((0, 5),): 15872, ((0, 9),): 5120})

    def test_chunks_give_the_same_counts(self):
        """With lane_bits below the number of free variables the augmentations are split into chunks, and with fewer
        than 6 a word is only partly used."""
        dga = regraded_dga('m8_21', 1)
        full = bitsliced.linearized_poincare_counts(dga)
        for lane_bits in (1, 3, 6, 7):
            with self.subTest(lane_bits=lane_bits):
                self.assertEqual(bitsliced.linearized_poincare_counts(dga, lane_bits=lane_bits), full)

    def test_lane_ranks(self):
        """Each lane of a random bit-sliced matrix has the rank of its own matrix over Z/2."""
        rng = np.random.default_rng(0)
        for n_cols, n_rows in ((5, 7), (8, 8), (12, 3)):
            entries = rng.integers(0, 2, size=(n_cols, n_rows, 128), dtype=np.uint64)
            # Sparser lanes, so that low ranks show up too
            entries &= rng.integers(0, 2, size=(n_cols, n_rows, 128), dtype=np.uint64)
            sliced = np.zeros((n_cols, n_rows, 2), dtype=np.uint64)
            for lane in range(128):
                sliced[:, :, lane // 64] |= entries[:, :, lane] << np.uint64(lane % 64)
            ranks = bitsliced.lane_ranks(sliced)
            for lane in range(128):
                self.assertEqual(ranks[lane], _rank_mod_2(entries[:, :, lane]), (n_cols, n_rows, lane))

    def test_needs_z2(self):
        data = LINKS['m3_1']
        pd = ll.PlatDiagram(n_strands=data['n_strands'], front_crossings=data['front_crossings'], lazy_disks=False,
                            lazy_lch=True, lazy_rsft=True)
        pd.set_lch(lazy_augs=True, lazy_bilin=True, coeff_mod=3)
        with self.assertRaises(ValueError):
            bitsliced.linearized_poincare_counts(pd.lch_dga)


W, X, Y, Z = sympy.symbols('w x y z', commutative=False)


def table_dga(differential, rows, columns, free):
    """The DGA over Z/2 with |w| = 1, |x| = |y| = |z| = 0 and this d(w), its augmentations given by a table."""
    return algebra.DGA(
        gradings={W: 1, X: 0, Y: 0, Z: 0}, coeff_mod=2, lazy_bilin=True,
        differentials={g: algebra.Differential(d, coeff_mod=2) for g, d in ((W, differential), (X, 0), (Y, 0), (Z, 0))},
        aug_source=lambda: AugTable(np.array(rows, dtype=np.int8).reshape(len(rows), len(columns)), columns, free))


class TestTables(unittest.TestCase):

    def check(self, dga, expected):
        """The counts, against stated ones and one augmentation at a time, also in small chunks."""
        self.assertIsInstance(dga.augmentations_compressed, AugTable)
        self.assertEqual(dict(one_at_a_time(dga)), expected)
        for lane_bits in (1, 3, 6, 7, 18):
            self.assertEqual(bitsliced.linearized_poincare_polys(dga, lane_bits=lane_bits), expected, lane_bits)

    def test_free_generators(self):
        """With d(w) = x y z + x y and e(x) = 0, e(d w) = 0 for all values of y and z. The linear part of d(w) is
        (e(y) e(z) + e(y)) x, which is x when e(y) = 1 and e(z) = 0, and otherwise 0."""
        q = sympy.Symbol('q')
        d = X * Y * Z + X * Y
        zero_map, x_cancels = q + 3, sympy.Integer(2)
        self.check(table_dga(d, [[0]], [X], [Y, Z]), {zero_map: 3, x_cancels: 1})
        self.check(table_dga(d, [[0]], [X], [Z, Y]), {zero_map: 3, x_cancels: 1})
        self.check(table_dga(d, [[0, 0], [0, 1]], [X, Y], [Z]), {zero_map: 3, x_cancels: 1})
        # z is in no differential
        self.check(table_dga(X * Y, [[0, 0], [0, 1], [1, 0]], [X, Y], [Z]), {zero_map: 2, x_cancels: 4})

    def test_no_rows_and_no_generators(self):
        self.check(table_dga(sympy.Integer(1), [], [X, Y, Z], []), {})
        dga = algebra.DGA(gradings={W: 1}, differentials={W: algebra.Differential(0, coeff_mod=2)}, coeff_mod=2,
                          lazy_bilin=True, aug_source=lambda: AugTable(np.zeros((1, 0), dtype=np.int8), []))
        self.check(dga, {sympy.Symbol('q'): 1})

    def test_more_rows_than_a_word(self):
        """With d(w) = y x x z + y x z every choice of values is an augmentation, and the linear part of d(w) is
        e(y) e(z) x. The 130 rows (many of them equal, which changes nothing here) with y free fill 4 words and 4 lanes
        of a fifth."""
        q, d = sympy.Symbol('q'), Y * X * X * Z + Y * X * Z
        rows = np.random.default_rng(1).integers(0, 2, size=(130, 2))
        n_cancel = int(rows[:, 0].sum())        # z = 1, and y = 1 for one of the two values of y
        self.check(table_dga(d, rows, [Z, X], [Y]), {q + 3: 260 - n_cancel, sympy.Integer(2): n_cancel})
        self.check(table_dga(d, [[0], [1]], [X], [Y, Z]), {q + 3: 6, sympy.Integer(2): 2})

    def test_pack_bits(self):
        bits = np.random.default_rng(2).integers(0, 2, size=131, dtype=np.int8)
        words = bitsliced.pack_bits(bits)
        self.assertEqual(words.shape, (3,))
        self.assertEqual([int(words[i // 64]) >> (i % 64) & 1 for i in range(192)], [*bits.tolist(), *[0] * 61])


def _rank_mod_2(matrix):
    rows = [int(''.join(str(int(v)) for v in row), 2) for row in matrix]
    rank = 0
    for bit in reversed(range(matrix.shape[1])):
        pivot = next((r for r in rows if (r >> bit) & 1), None)
        if pivot is None:
            continue
        rows = [r ^ pivot if (r >> bit) & 1 else r for r in rows if r != pivot]
        rank += 1
    return rank
