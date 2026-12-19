"""linearized_poincare_counts (algebra/bitsliced.py) against DGA.bilin_poincare_poly, one augmentation at a time."""
import unittest
from collections import Counter

import numpy as np
import pytest
import sympy

import legendrian_links as ll
from legendrian_links import algebra
from legendrian_links.algebra import bitsliced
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
