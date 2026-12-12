"""Homology of the cyclic complex against the prototype's numbers and known answers (milestones M5 onwards)."""
import unittest
import pytest
from legendrian_links.surgery.cyclic_complex import CyclicComplex
from legendrian_links.surgery.necklace import necklace_series
from legendrian_links.surgery.sparse_rank import persistence_rank
from test_surgery_dga import converted


def ranks(name, degrees, caps, window):
    """{(degree, cap): rank of H_k(F_cap) -> H_k(F_cap+window)}."""
    cx = CyclicComplex(converted(name)[1])
    return {(k, cap): persistence_rank(cx, k, cap, cap + window).value for k in degrees for cap in caps}


class TestPrototypeNumbers(unittest.TestCase):
    """The persistence ranks recorded by the prototype in the plan doc, at the same caps and windows."""

    def test_unknot_tb_minus_1(self):
        """n = 4, crossings [1]: Q in degree 1, and in degree 3 once the cap reaches 6 (window 3)."""
        got = ranks('unknot_n4', range(0, 6), (5, 6), 3)
        expected = {(k, cap): 0 for k in range(0, 6) for cap in (5, 6)}
        expected.update({(1, 5): 1, (1, 6): 1, (3, 6): 1})
        self.assertEqual(got, expected)

    def test_unknot_tb_minus_5(self):
        got = ranks('unknot_tb-5', range(0, 5), (5,), 3)
        self.assertEqual(got, {(0, 5): 0, (1, 5): 1, (2, 5): 0, (3, 5): 1, (4, 5): 0})

    def test_hopf_link(self):
        got = ranks('hopf', range(-2, 5), (5, 6), 3)
        expected = {(k, cap): 0 for k in range(-2, 5) for cap in (5, 6)}
        expected.update({(1, 5): 2, (1, 6): 2})
        self.assertEqual(got, expected)
        self.assertEqual(ranks('hopf', (2, 3), (9, 11), 3), {(2, 9): 0, (2, 11): 0, (3, 9): 0, (3, 11): 1})

    def test_figure_eight(self):
        got = ranks('figure_eight', range(-1, 3), (4, 5), 3)
        self.assertEqual(got, {(-1, 4): 7, (-1, 5): 16, (0, 4): 8, (0, 5): 11, (1, 4): 3, (1, 5): 6,
                               (2, 4): 0, (2, 5): 1})

    def test_trefoil(self):
        """Degree 1: 19 from cap 8 to 12. Degree 2: 1 and degree 3: 0 at cap 12 (window 3)."""
        self.assertEqual(ranks('trefoil', (1,), (8,), 4), {(1, 8): 19})
        self.assertEqual(ranks('trefoil', (2, 3), (12,), 3), {(2, 12): 1, (3, 12): 0})

    @pytest.mark.slow
    def test_trefoil_degree_1_cap_10(self):
        """Degree 1: 61 from cap 10 to 14 (about 10 seconds)."""
        self.assertEqual(ranks('trefoil', (1,), (10,), 4), {(1, 10): 61})


class TestNecklaceIsHomologyWhenDIsZero(unittest.TestCase):

    def test_unknot(self):
        """The tb = -1 unknot with n = 2 has zero differential, so h_k equals the necklace count up to degree 9."""
        dga = converted('unknot')[1]
        self.assertEqual(dga.differential, ((),))
        cx = CyclicComplex(dga)
        h = [persistence_rank(cx, k, 9, 9).value for k in range(10)]
        self.assertEqual(h, necklace_series(dga, 9))
        self.assertEqual(h, [0, 1, 0, 1, 0, 1, 0, 1, 0, 1])


if __name__ == '__main__':
    unittest.main()
