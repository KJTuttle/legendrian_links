"""The 'laurent' handle model (surgery/laurent.py): 2-strand 1-handles as invertible letters, and cancelling
against units."""
import logging
import unittest
import pytest
import legendrian_links as ll
from legendrian_links.surgery import (HandleLetter, HochschildComplex, LaurentDGA, LaurentHochschildComplex, QuiverDGA,
                                      cancel_units, compute_symplectic_homology)
from legendrian_links.surgery.quiver_dga import Generator, InvalidDGA
from legendrian_links.surgery.sparse_rank import FilteredRanks
from surgery_examples import HOPF, TREFOIL, UNKNOT

logging.getLogger('legendrian_links').setLevel(logging.WARNING)

# Etgu-Lekili (arXiv:1703.04515) Fig. 9, as a plat through two 2-strand handles: X = T*T^2
T_STAR_T2 = [3, 4, 2, 3, 1, 2, 0, 1, 1, 3, 2, 4, 3, 5, 4, 6, 5, 1, 3, 4, 1, 0, 2, 1, 3, 2, 4, 3, 0, 2, 1]


def t_star_t2():
    return ll.PlatDiagram(n_strands=8, front_crossings=T_STAR_T2, num_strands_per_handle=[2, 2], lazy_lch=True)


def circle():
    """One handle letter u and no chords: B = k[u, u^-1], whose HH is H_*(L S^1): 1, 1 in degrees 0, 1 in every
    loop class."""
    return LaurentDGA((), (), (HandleLetter('u0', 0, 0, 'C0_0_1_0'),), 1, ((1,), (-1,)))


def ranks(cx, degrees, a, b):
    fr = FilteredRanks(cx, certify_below=0)
    return {j: fr.persistence(j, a, b).value for j in degrees}


class TestLaurentDGA(unittest.TestCase):

    def test_words_reduce(self):
        L = circle()
        u, v = 0, 1
        self.assertEqual(L.reduce((u, v, u, u, v)), (u,))
        self.assertEqual(L.invert_word((u, u)), (v, v))
        self.assertEqual(L.show(()), '1')

    def test_no_handles_matches_hochschild(self):
        """With no handles the Laurent complex is the ordinary small Hochschild complex."""
        for example in (UNKNOT, HOPF, TREFOIL):
            dga = QuiverDGA.from_terms(*example)
            ordinary = FilteredRanks(HochschildComplex(dga), certify_below=0)
            laurent = FilteredRanks(LaurentHochschildComplex(LaurentDGA.from_quiver_dga(dga)), certify_below=0)
            for j in range(0, 5):
                self.assertEqual(laurent.homology(j, 6).value, ordinary.homology(j, 6).value, (example, j))

    def test_circle(self):
        for cls in ((0,), (1,), (-2,)):
            cx = LaurentHochschildComplex(circle(), loop_class=cls)
            for j in range(0, 3):
                self.assertEqual(cx.check_d_squared(j, 6), [])
            self.assertEqual(ranks(cx, range(0, 3), 4, 6), {0: 1, 1: 1, 2: 0}, cls)

    def test_unit_cancellation(self):
        """d a = u b q + 1 with q = u: b is replaced by -u^-1 u^-1, and nothing is left."""
        gens = (Generator('a', 1, 0, 0), Generator('b', 0, 0, 0))
        L = LaurentDGA(gens, ((), ()), (HandleLetter('u0', 0, 0, 'C0_0_1_0'),), 1)
        L = LaurentDGA(gens, (((1, ()), (1, (2, 1, 2))), ()), L.handles, 1)
        L.validate()
        reduced, pairs = cancel_units(L)
        self.assertEqual(reduced.n_chords, 0)
        self.assertEqual((pairs[0].a, pairs[0].b, pairs[0].left, pairs[0].right), ('a', 'b', 'u0', 'u0'))
        self.assertEqual(pairs[0].substitution, ((-1, ('u0^-1', 'u0^-1')),))


class TestTStarT2(unittest.TestCase):

    @classmethod
    def setUpClass(cls):
        cls.ldga = LaurentDGA.from_plat_diagram(t_star_t2())
        cls.reduced, cls.pairs = cancel_units(cls.ldga)

    def test_conversion(self):
        self.assertEqual(len(self.ldga.handles), 2)
        self.assertEqual(self.ldga.n_chords, 35)
        self.assertEqual({u.source for u in self.ldga.handles}, {'C0_0_1_0', 'C0_2_3_1'})

    def test_reduces_to_the_commutator(self):
        """Everything cancels but one degree-1 chord whose differential is a commutator of the two handle letters."""
        R = self.reduced
        self.assertEqual(len(self.pairs), 17)
        self.assertEqual(R.n_chords, 1)
        self.assertEqual(R.generators[0].degree, 1)
        terms = R.differential[0]
        self.assertEqual(sorted(v for v, _ in terms), [-1, 1])
        a, b = (w for _, w in terms)
        self.assertEqual((len(a), len(b)), (2, 2))
        self.assertEqual(a, b[::-1])
        self.assertEqual(R.least_weights()[0], 3)

    def test_d_squared(self):
        for L, cap in ((self.ldga, 5), (self.reduced, 8)):
            for cls in ((0, 0), (1, 0), (0, -1)):
                cx = LaurentHochschildComplex(L, loop_class=cls)
                for j in range(0, 4):
                    self.assertEqual(cx.check_d_squared(j, cap), [], (cls, j))

    @pytest.mark.slow
    def test_symplectic_homology(self):
        """SH of T*T^2 is H_*(L T^2): 1, 2, 1 in degrees 0, 1, 2 in every loop class."""
        for cls in ((0, 0), (1, 0), (0, 1), (1, -1)):
            result = compute_symplectic_homology(t_star_t2(), range(0, 4), 10, window=4, handle_model='laurent',
                                                 loop_class=cls, certify_below=0)
            self.assertEqual(result.h, {0: 1, 1: 2, 2: 1, 3: 0}, cls)
            self.assertEqual(result.handle_model, 'laurent')


class TestRefusals(unittest.TestCase):

    def test_one_strand_handle(self):
        pd = ll.PlatDiagram(n_strands=3, front_crossings=[], num_one_handle=1, num_strands_per_handle=[1],
                            lazy_lch=True)
        with self.assertRaisesRegex(InvalidDGA, 'truncation'):
            compute_symplectic_homology(pd, range(0, 3), 4, handle_model='laurent')

    def test_loop_class_needs_laurent(self):
        with self.assertRaisesRegex(ValueError, 'laurent'):
            compute_symplectic_homology(QuiverDGA.from_terms(*UNKNOT), range(0, 3), 4, loop_class=(0,))

    def test_loop_class_needs_classes(self):
        with self.assertRaises(ValueError):
            LaurentHochschildComplex(LaurentDGA.from_quiver_dga(QuiverDGA.from_terms(*UNKNOT)), loop_class=(0,))


if __name__ == '__main__':
    unittest.main()
