import re
import unittest

import sympy

import legendrian_links as ll
from helpers import apply_differential, at_t_equals_1, generators_by_index, mod_2, solver_alone
from legendrian_links.data import LINKS


class TestSivekM10132(unittest.TestCase):
    """Two Legendrian m(10_132) plats from Sivek, "The contact homology of Legendrian knots with maximal
    Thurston-Bennequin invariant", arXiv:1012.5038 (Appendices A and B, Figures 1 and 2). Both have tb = -1, r = 0.
    K1 (links.json 'm10_132_v') has vanishing contact homology; K2 ('m10_132_nv') does not.

    Sivek's generators x_1, x_2, ... are the crossings of the resolved plat from left to right, which are our {1},
    {2}, .... His differentials come from the Mathematica program of Melvin et al., an independent implementation.
    K1's are over Z[t, t^-1] with signs; K2's are over Z/2."""

    # Sivek's braid words, numbered 1..n-1 from the top; ours are numbered 0..n-2.
    BRAID_WORDS = {
        'm10_132_v': [6, 7, 4, 3, 7, 5, 3, 6, 4, 2, 5, 1, 3, 2, 5, 2, 4, 6, 2],
        'm10_132_nv': [4, 5, 3, 5, 3, 2, 4, 1, 3, 2, 4, 2, 5, 1, 3, 2, 4, 4, 3, 5, 4, 2],
    }
    # Number of strands, read off Figures 1 and 2
    N_STRANDS = {'m10_132_v': 8, 'm10_132_nv': 6}
    # Number of generators x_1, ..., x_n in Appendices A and B
    N_GENERATORS = {'m10_132_v': 23, 'm10_132_nv': 25}
    # Generators of odd degree in K1, as listed in section 2.1
    K1_ODD = [2, 3, 5, 9, 11, 12, 13, 15, 20, 21, 22, 23]

    @staticmethod
    def _pd(key, coeff_mod, lazy_augs=True):
        data = {k: v for k, v in LINKS[key].items() if k != 'comment'}
        pd = ll.PlatDiagram(**data, lazy_lch=True, lazy_rsft=True)
        pd.set_lch(lazy_augs=lazy_augs, lazy_bilin=True, coeff_mod=coeff_mod)
        return pd

    @staticmethod
    def _k1_differentials(x):
        """Sivek Appendix A, with t = 1 (our base point is elsewhere, so we compare at t = 1)."""
        return {
            2: -x[1], 4: x[3], 6: x[3] * x[1], 8: x[3] + x[3] * x[2] * x[5] - x[6] * x[5],
            9: x[1] + x[7] * x[4] * x[1] - x[7] * x[6],
            11: 1 + x[2] * x[5] + x[7] * x[4] + x[7] * x[4] * x[2] * x[5] - x[7] * x[8] + x[9] * x[5],
            12: x[10], 13: x[10] * x[4] * x[1] - x[10] * x[6], 14: -x[12] * x[4] * x[1] + x[12] * x[6] + x[13],
            17: (x[10] * x[4] * x[15] + x[10] * x[4] * x[2] * x[5] * x[15] - x[10] * x[8] * x[15]
                 + x[13] * x[5] * x[15]),
            18: -x[15] * x[7],
            20: 1 - x[4] * x[1] + x[6] - x[4] * x[1] * x[16] * x[19] + x[6] * x[16] * x[19],
            21: (1 - x[12] * x[4] * x[15] - x[12] * x[4] * x[2] * x[5] * x[15] + x[12] * x[8] * x[15]
                 - x[14] * x[5] * x[15] + x[17] - x[19] * x[5] * x[15] - x[19] * x[16] * x[12] * x[4] * x[15]
                 - x[19] * x[16] * x[12] * x[4] * x[2] * x[5] * x[15] + x[19] * x[16] * x[12] * x[8] * x[15]
                 - x[19] * x[16] * x[14] * x[5] * x[15] + x[19] * x[16] * x[17]),
            22: (1 - x[10] + x[17] * x[7] + x[10] * x[4] * x[18] + x[10] * x[4] * x[2] * x[5] * x[18]
                 - x[10] * x[8] * x[18] + x[13] * x[5] * x[18]),
            23: 1 + x[15] * x[2] + x[15] * x[7] * x[4] * x[2] + x[15] * x[9] - x[18] * x[3] * x[2] + x[18] * x[6],
        }

    @staticmethod
    def _k2_differentials(x):
        """Sivek Appendix B, over Z/2."""
        s = x[2] + x[3]
        c = s + (1 + s * x[4]) * x[17] + x[14] * (x[13] + x[8] * s) + x[16] * (1 + x[5] * s)
        return {
            2: x[1], 3: x[1], 7: x[4] + x[5] * (1 + s * x[4]), 8: x[6], 9: x[6] * (1 + s * x[4]),
            10: x[9] + x[8] * (1 + s * x[4]), 13: x[6] * s + x[11] * (1 + x[5] * s), 14: (1 + s * x[4]) * x[12],
            15: x[12] * x[11], 16: x[14] * x[11] + (1 + s * x[4]) * x[15],
            17: x[12] * (x[13] + x[8] * s) + x[15] * (1 + x[5] * s), 19: (1 + s * x[4]) + c * x[18],
            20: x[18] * x[12], 21: x[14] + x[19] * x[12] + c * x[20], 22: (1 + x[5] * s) * x[18],
            23: 1 + x[11] * x[22] + (x[13] + x[8] * s) * x[18], 24: 1 + x[22] * x[12] + (1 + x[5] * s) * x[20],
            25: 1 + c,
        }

    def test_plats_match_paper(self):
        for key, word in self.BRAID_WORDS.items():
            self.assertEqual(LINKS[key]['front_crossings'], [b - 1 for b in word])
            self.assertEqual(LINKS[key]['n_strands'], self.N_STRANDS[key])

    def test_differentials_match_mod_2(self):
        """Exact equality as non-commutative polynomials, so this also checks the counterclockwise word order."""
        for key, paper in [('m10_132_v', self._k1_differentials), ('m10_132_nv', self._k2_differentials)]:
            pd = self._pd(key, coeff_mod=2)
            x = generators_by_index(pd)
            expected = paper(x)
            self.assertEqual(sorted(x), list(range(1, self.N_GENERATORS[key] + 1)))
            for k, g in x.items():
                self.assertEqual(mod_2(at_t_equals_1(pd, pd.lch_dga.differentials[g].expression)),
                                 mod_2(expected.get(k, 0)), f"{key}: d x{k}")

    def test_grading_parity(self):
        pd = self._pd('m10_132_v', coeff_mod=2)
        x = generators_by_index(pd)
        self.assertEqual(sorted(k for k, g in x.items() if pd.lch_dga.gradings[g] % 2), self.K1_ODD)

    def test_signs_agree_up_to_generator_signs(self):
        """Sign conventions are only defined up to replacing some generators x_k by -x_k. Check that some choice of
        e_k in {1, -1} turns our differential over Z into Sivek's (at t = 1). A monomial c x_a x_b ... in d(x_k)
        imposes e_k e_a e_b ... = (paper's c) / (our c), a linear equation over Z/2."""
        pd = self._pd('m10_132_v', coeff_mod=0)
        x = generators_by_index(pd)
        paper = self._k1_differentials(x)
        index = {g: k for k, g in x.items()}
        rows = []
        for k, g in x.items():
            ours = at_t_equals_1(pd, pd.lch_dga.differentials[g].expression)
            theirs = sympy.expand(paper.get(k, 0))
            ours_terms = dict(ours.as_coefficients_dict()) if ours != 0 else {}
            theirs_terms = dict(theirs.as_coefficients_dict()) if theirs != 0 else {}
            self.assertEqual(set(ours_terms), set(theirs_terms), f"monomials of d x{k}")
            for monomial, coeff in ours_terms.items():
                self.assertEqual(abs(coeff), abs(theirs_terms[monomial]))
                row = {k}
                for factor in ([] if monomial == 1 else sympy.Mul.make_args(monomial)):
                    row ^= {index[factor]}
                rows.append((row, int(coeff != theirs_terms[monomial])))
        # Gaussian elimination over Z/2; the system is inconsistent iff we reach 0 = 1
        pivots = {}
        for row, rhs in rows:
            row = set(row)
            while row and max(row) in pivots:
                pivot_row, pivot_rhs = pivots[max(row)]
                row ^= pivot_row
                rhs ^= pivot_rhs
            if row:
                pivots[max(row)] = (row, rhs)
            else:
                self.assertEqual(rhs, 0, "no choice of generator signs matches the paper")

    def test_k1_vanishing_element(self):
        """Section 2.1: with a = x12(x4(1 + x2x5) - x8) + x14x5 and c = x22 + x12 - a x18,
        d(x20 - (c(x6 - x4x1) + (x17 - a x15)(x9 + x2))(1 + x16x19)) = 1, so the homology of K1 vanishes.
        Checked mod 2, where the Leibniz rule needs no signs."""
        pd = self._pd('m10_132_v', coeff_mod=2)
        x = generators_by_index(pd)
        a = x[12] * (x[4] * (1 + x[2] * x[5]) - x[8]) + x[14] * x[5]
        c = x[22] + x[12] - a * x[18]
        w = x[20] - (c * (x[6] - x[4] * x[1]) + (x[17] - a * x[15]) * (x[9] + x[2])) * (1 + x[16] * x[19])
        diff = {g: at_t_equals_1(pd, d.expression) for g, d in pd.lch_dga.differentials.items()}
        self.assertEqual(mod_2(apply_differential(w, diff)), 1)

    def test_no_augmentations(self):
        """K1 has vanishing homology, and Sivek (section 3) shows the characteristic algebra of K2 has no
        finite-dimensional representations; an augmentation is a 1-dimensional one. So neither has augmentations."""
        for key in self.BRAID_WORDS:
            self.assertEqual(solver_alone(self._pd(key, coeff_mod=2).lch_dga).n_augs, 0, key)


class TestEtnyreNg(unittest.TestCase):
    """Examples from Etnyre-Ng, "Legendrian contact homology in R^3", arXiv:1811.10966 (Surveys in Differential
    Geometry 25, 2020). Our signs follow their convention (Figure 4) and so does the exponent of t (section 3.1: a
    disk passing the base point along the orientation gets t, against it t^-1), so the differentials agree exactly,
    up to where the base point is."""

    def test_unknot_differential(self):
        """Example 3.5 and Figure 5: the standard Legendrian unknot, whose front is the 2-strand plat. Its DGA has
        one generator a with |a| = 1 and d(a) = 1 + t^-1: the disk through the base point passes it against the
        orientation. Our base point is also on the left lobe. (The paper's "tb = 1" is a typo: the standard unknot has
        tb = -1, as checked in TestLinks.test_unknot.)"""
        pd = ll.PlatDiagram(n_strands=2, front_crossings=[], lazy_lch=True)
        pd.set_lch(lazy_augs=True, lazy_bilin=True, coeff_mod=0)
        [(a, d)] = pd.lch_dga.differentials.items()
        [t] = pd.t_symbols
        self.assertEqual(pd.lch_dga.gradings[a], 1)
        self.assertEqual(pd.t_gradings, {t: 0})
        self.assertEqual(sympy.expand(d.expression - (1 + t ** -1)), 0)

    def test_trefoil_differential(self):
        """Example 3.6 and Figure 6: the right-handed trefoil with tb = 1, rot = 0. The paper draws only the Lagrangian
        projection; it is the resolution of the 4-strand plat whose three crossings are between the middle strands,
        which is [1, 1, 1] in our 0-based numbering (2, 2, 2 in the 1-based numbering of Sivek's braid words).
        Reading Figure 6, the crossings a5, a4, a3 are our {1}, {2}, {3} (left to right) and the right cusps a1, a2
        are our {4}, {5} (top, bottom). The paper gives |a1| = |a2| = 1, |a3| = |a4| = |a5| = 0,
            d(a1) = 1 + a3 + a5 + a5 a4 a3,    d(a2) = 1 - a3 t - a5 t - a3 a4 a5 t,    d(a3) = d(a4) = d(a5) = 0.
        Our base point is at the top left cusp and theirs is elsewhere. Moving a base point past an end of a crossing a
        changes the DGA by a -> t^(+-1) a, and here a3 -> t a3, a4 -> t^-1 a4, a5 -> t a5 turns our differential into
        theirs exactly."""
        pd = ll.PlatDiagram(n_strands=4, front_crossings=[1, 1, 1], lazy_lch=True)
        pd.set_lch(lazy_augs=True, lazy_bilin=True, coeff_mod=0)
        self.assertEqual(pd.n_components, 1)
        self.assertEqual((pd.knots[0]['tb'], pd.knots[0]['rot']), (1, 0))
        x = generators_by_index(pd)
        a1, a2, a3, a4, a5 = x[4], x[5], x[3], x[2], x[1]
        [t] = pd.t_symbols
        self.assertEqual(pd.t_gradings, {t: 0})
        move_base_point = {a3: t * a3, a4: a4 / t, a5: t * a5}
        expected = {
            a1: (1 + a3 + a5 + a5 * a4 * a3, 1),
            a2: (1 - a3 * t - a5 * t - a3 * a4 * a5 * t, 1),
            a3: (0, 0), a4: (0, 0), a5: (0, 0),
        }
        self.assertEqual(set(expected), set(pd.lch_dga.symbols))
        for g, (differential, grading) in expected.items():
            # a1, a2 are not rescaled, and d = 0 on the rescaled generators, so this is the whole comparison
            ours = pd.lch_dga.differentials[g].expression.xreplace(move_base_point)
            self.assertEqual(sympy.expand(ours - differential), 0, f"d({g})")
            self.assertEqual(pd.lch_dga.gradings[g], grading, f"|{g}|")


class TestNotesOfTheExamples(unittest.TestCase):
    """The notes in links.json that give a tb."""

    def test_tb(self):
        notes = {name: re.search(r'tb ?= ?(-?\d+)', link['comment']) for name, link in LINKS.items()}
        given = {name: int(match[1]) for name, match in notes.items() if match}
        self.assertLessEqual({'unknot', '4_1', '6_1'}, set(given))
        for name, tb in given.items():
            pd = ll.PlatDiagram(LINKS[name]['n_strands'], LINKS[name]['front_crossings'], lazy_disks=True,
                                lazy_lch=True, lazy_rsft=True)
            self.assertEqual([knot['tb'] for knot in pd.knots], [tb], name)


if __name__ == '__main__':
    unittest.main()
