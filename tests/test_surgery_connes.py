"""The computer check of the proof (milestone M9): reduced cyclic homology through Connes' (b, B) bicomplex equals the
homology of the cyclic complex at every weight cap.

The comparison is with dim H_k(F_W) of the cyclic complex at the same cap W, not with the persistence rank that
compute_surgery_ch reports, since the proof identifies the two truncated complexes.
"""
import unittest

import pytest

from legendrian_links.surgery.connes import ConnesComplex
from legendrian_links.surgery.cyclic_complex import CyclicComplex
from legendrian_links.surgery.quiver_dga import QuiverDGA
from legendrian_links.surgery.sparse_rank import SparseMatrix, rank_q
from surgery_examples import EXAMPLES
from test_surgery_dga import converted

# A tensor algebra with zero differential on two components, with chords of both parities, so that bad words occur:
# u is a loop at 0 of degree 1, v goes from 0 to 1 in degree 2, w from 1 to 0 in degree 0, and z is a loop at 1 of
# degree 3.
FREE = QuiverDGA.from_terms(
    [('u', 1, 0, 0), ('v', 2, 0, 1), ('w', 0, 1, 0), ('z', 3, 1, 1)],
    {'u': [], 'v': [], 'w': [], 'z': []},
)

DEGREES = range(-1, 5)


def cyclic_homology(cx, degree, cap):
    """dim H_degree(F_cap) of the cyclic complex."""
    return (len(cx.basis(degree, cap)) - rank_q(cx.matrix(degree, cap)).value
            - rank_q(cx.matrix(degree + 1, cap)).value)


def disagreements(dga, caps, degrees=DEGREES):
    """The (degree, cap) where HC^red and the cyclic complex's homology differ, with both values."""
    connes, cyclic = ConnesComplex(dga), CyclicComplex(dga)
    out = []
    for cap in caps:
        for k in degrees:
            hc, _ = connes.reduced_cyclic_homology(k, cap)
            h = cyclic_homology(cyclic, k, cap)
            if hc != h:
                out.append((k, cap, hc, h))
    return out


class TestConnesComplex(unittest.TestCase):

    def test_d_squared(self):
        """The total differential squares to zero, on diagrams with constant terms and with negative degrees."""
        dgas = {name: converted(name)[1] for name in ['unknot_n4', 'trefoil', 'hopf', 'figure_eight', 'unknot_tb-3']}
        dgas.update({'hand ' + name: QuiverDGA.from_terms(*ex) for name, ex in EXAMPLES.items()})
        dgas['free'] = FREE
        for name, dga in dgas.items():
            cx = ConnesComplex(dga)
            for k in range(-2, 5):
                self.assertEqual(cx.check_d_squared(k, 4), [], (name, k))

    def test_chains_have_their_degree_and_weight(self):
        cx = ConnesComplex(converted('trefoil')[1])
        for k in range(0, 4):
            for p, chain in cx.basis(k, 5):
                self.assertEqual(cx.chain_degree(chain), k - 2 * p)
                self.assertLessEqual(cx.chain_weight(chain), 5)
                self.assertTrue(all(chain[1:]), chain)
                self.assertTrue(len(chain) > 1 or chain[0], chain)


class TestFreeAlgebra(unittest.TestCase):

    def test_cyclic_words_in_hochschild_degree_zero(self):
        """With zero differential, HC^red is the good cyclic words, and the chains a0 with n = 0 in the first column
        span it: adding them to the boundaries raises the rank by exactly dim HC^red."""
        connes, cyclic = ConnesComplex(FREE), CyclicComplex(FREE)
        for cap in range(1, 7):
            for k in range(0, 8):
                hc, certified = connes.reduced_cyclic_homology(k, cap)
                self.assertTrue(certified)
                self.assertEqual(hc, len(cyclic.basis(k, cap)), (k, cap))
                basis = connes.basis(k, cap)
                row = {element: i for i, element in enumerate(basis)}
                boundaries = []
                for p, chain in connes.basis(k + 1, cap):
                    boundaries.append({row[target]: v for target, v in connes.boundary(p, chain).items()})
                degree_zero = [{i: 1} for i, (p, chain) in enumerate(basis) if p == 0 and len(chain) == 1]
                with_degree_zero = rank_q(SparseMatrix(boundaries + degree_zero, len(basis))).value
                self.assertEqual(with_degree_zero - rank_q(SparseMatrix(boundaries, len(basis))).value, hc, (k, cap))


class TestAgreement(unittest.TestCase):
    """HC^red_k at cap W equals dim H_k(F_W) of the cyclic complex for every k in DEGREES and every W <= 8."""

    def test_unknots_and_hopf(self):
        for name in ['unknot', 'unknot_n4', 'hopf']:
            self.assertEqual(disagreements(converted(name)[1], range(1, 9)), [], name)
        self.assertEqual(disagreements(QuiverDGA.from_terms(*EXAMPLES['hopf']), range(1, 9)), [])

    def test_trefoil(self):
        self.assertEqual(disagreements(converted('trefoil')[1], range(1, 7)), [])

    def test_negative_degrees(self):
        """The figure eight and the tb = -3 unknot have chords of negative degree."""
        for name in ['figure_eight', 'unknot_tb-3']:
            self.assertEqual(disagreements(converted(name)[1], range(1, 5), range(-2, 4)), [], name)

    @pytest.mark.slow
    def test_trefoil_caps_7_and_8(self):
        self.assertEqual(disagreements(converted('trefoil')[1], [7, 8]), [])


if __name__ == '__main__':
    unittest.main()
