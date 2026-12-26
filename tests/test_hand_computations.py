"""Linearized contact homology and the cyclic complex of small Legendrian unknots and links, computed by hand.

Each test writes out a hand computation in its docstring and checks the code against it at three levels:

1. The DGA. The plat code labels each Reeb chord {x} by its x position (crossings first, then right cusps) and gives
   its degree and differential. The test writes the DGA out by hand, at t = -1 over Z, and checks that
   QuiverDGA.from_plat_diagram produces exactly that. A chord's ends are (top, bottom), the components of its upper
   and lower strands, and a word c1 c2 is composable when bottom(c1) == top(c2).
2. Linearized contact homology (LCH). An augmentation is a graded algebra map e from the DGA to the coefficients with
   e(d c) = 0 for every chord c, so it vanishes off degree 0 (and on mixed chords). Conjugating by e, x -> x + e(x),
   the linear part of the differential is a differential d_e on the vector space spanned by the chords, and LCH is its
   homology. Its Poincare polynomial is sum_k dim LCH_k q^k. For a word w = w_1 ... w_m the linear part of
   e-conjugated w is sum_i e(w_1) ... e(w_{i-1}) w_i e(w_{i+1}) ... e(w_m).
   The hand answer is checked twice: against the package's own linearized polynomials (over Z/2 at t = 1, from
   PlatDiagram.set_lch), and against linearized_homology below (over Q at t = -1, from the QuiverDGA).
3. The cyclic complex LH^cyc used for contact homology after Legendrian surgery (Bourgeois-Ekholm-Eliashberg), where
   it applies: its homology H_k(F_W) on cyclic words of action weight <= W, and the bounds on dim CH_k(X).

Useful checks on the hand answers: a stabilized component always has a chord with d c = +-1, so there is no
augmentation; and for a knot, the linearized polynomial at q = -1 is tb.
"""
import logging
import unittest
from collections import defaultdict
from math import prod

import sympy

import legendrian_links as ll
from helpers import solver_alone
from legendrian_links.algebra import DEGREE_VAR as q
from legendrian_links.surgery import CyclicComplex, QuiverDGA, compute_surgery_ch
from legendrian_links.surgery.sparse_rank import FilteredRanks, SparseMatrix, rank_exact

logging.disable(logging.INFO)


def plat(n_strands, front_crossings):
    """A plat diagram with its LCH DGA over Z/2 (augmentations and linearized polynomials included)."""
    pd = ll.PlatDiagram(n_strands=n_strands, front_crossings=front_crossings, lazy_disks=False, lazy_lch=True,
                        lazy_rsft=True)
    pd.set_lch(coeff_mod=2)
    return pd


def quiver(n_strands, front_crossings):
    """The LCH DGA of a plat over Z at t = -1."""
    pd = ll.PlatDiagram(n_strands=n_strands, front_crossings=front_crossings, lazy_disks=False, lazy_lch=True,
                        lazy_rsft=True)
    return QuiverDGA.from_plat_diagram(pd)


def linearized_homology(dga, augmentation):
    """{degree: dim LCH_degree} over Q for a QuiverDGA and an augmentation {generator name: integer}, missing names
    meaning 0. Raises ValueError unless the augmentation is graded and kills every differential."""
    gens = dga.generators
    e = [augmentation.get(g.name, 0) for g in gens]
    if any(value and g.degree != 0 for value, g in zip(e, gens, strict=True)):
        raise ValueError("an augmentation vanishes off degree 0")
    for c, terms in enumerate(dga.differential):
        if sum(coeff * prod(e[letter] for letter in word) for coeff, word in terms):
            raise ValueError(f"the augmentation does not kill d({gens[c].name})")
    by_degree = defaultdict(list)
    for c, g in enumerate(gens):
        by_degree[g.degree].append(c)

    def rank(degree):
        columns = []
        for c in by_degree.get(degree, []):
            column = defaultdict(int)
            for coeff, word in dga.differential[c]:
                for i, letter in enumerate(word):
                    column[letter] += coeff * prod(e[other] for j, other in enumerate(word) if j != i)
            columns.append({row: v for row, v in column.items() if v})
        return rank_exact(SparseMatrix(columns, len(gens)))

    return {k: len(cs) - rank(k) - rank(k + 1) for k, cs in sorted(by_degree.items())
            if len(cs) - rank(k) - rank(k + 1)}


def poincare(dims):
    """{degree: dim} as a Laurent polynomial in q."""
    return sum(dim * q ** k for k, dim in dims.items())


class TestHandLinearizedHomology(unittest.TestCase):

    def assertDGA(self, n_strands, front_crossings, generators, differential):
        """The plat's DGA at t = -1 is the hand-written one: generators (name, degree, top, bottom) in x order and
        differential {name: [(coefficient, word of names)]}."""
        self.assertEqual(quiver(n_strands, front_crossings), QuiverDGA.from_terms(generators, differential))

    def assertLCH(self, n_strands, front_crossings, augmentations, expected):
        """Every hand augmentation (over Q at t = -1) gives the hand Poincare polynomial, and so does every
        augmentation the package finds over Z/2 at t = 1."""
        dga = quiver(n_strands, front_crossings)
        for augmentation in augmentations:
            self.assertEqual(sympy.expand(poincare(linearized_homology(dga, augmentation)) - expected), 0,
                             augmentation)
        pd = plat(n_strands, front_crossings)
        self.assertGreater(pd.lch_dga.n_augs, 0)
        for poly in pd.lch_dga.lin_poly_list:
            self.assertEqual(sympy.expand(sympy.sympify(poly) - expected), 0)

    def assertNoAugmentation(self, n_strands, front_crossings):
        self.assertEqual(solver_alone(plat(n_strands, front_crossings).lch_dga).n_augs, 0)

    # ---- unknots ----

    def test_unknot_tb_minus_1(self):
        """The standard unknot (2 strands, no crossings), tb = -1, rot = 0.

        One chord, the right cusp {1}, of degree 1, with d{1} = 1 + t^-1: the two disks with one positive corner at
        the cusp, one through each half of the eye, and the base point on one of them. At t = -1, d{1} = 0. There is
        nothing in degree 0, so the only augmentation is e = 0, d_e = 0 and LCH = Q in degree 1.

            Poincare polynomial: q.    Check: at q = -1 it is -1 = tb.
        """
        self.assertDGA(2, [], [('{1}', 1, 0, 0)], {})
        self.assertLCH(2, [], [{}], q)

    def test_unknot_tb_minus_1_with_four_strands(self):
        """The same unknot drawn with 4 strands and one crossing between the two eyes (front_crossings [1]), so the
        answer must again be q.

        Chords: the crossing {1} in degree 0, and the right cusps {2}, {3} in degree 1. At t = -1,
            d{2} = 1 - {1},   d{3} = 1 - {1},   d{1} = 0.
        A graded augmentation is fixed by e({1}), and e(d{2}) = 1 - e({1}) = 0 forces e({1}) = 1 (also over Z/2 at
        t = 1, where d{2} = d{3} = 1 + {1}). Conjugating, {1} -> {1} + 1, gives d_e{2} = d_e{3} = -{1}: rank 1 from
        degree 1 to degree 0. So LCH_0 = 1 - 1 = 0 and LCH_1 = 2 - 1 = 1.

            Poincare polynomial: q.
        """
        self.assertDGA(4, [1], [('{1}', 0, 0, 0), ('{2}', 1, 0, 0), ('{3}', 1, 0, 0)],
                       {'{2}': [(1, ()), (-1, ('{1}',))], '{3}': [(1, ()), (-1, ('{1}',))]})
        self.assertLCH(4, [1], [{'{1}': 1}], q)

    def test_unknot_tb_minus_1_with_six_strands(self):
        """The same unknot with 6 strands and crossings [1, 3], a chain of three eyes.

        Chords {1}, {2} (crossings, degree 0) and {3}, {4}, {5} (right cusps, degree 1). At t = -1,
            d{3} = 1 - {1},   d{4} = 1 + {1}{2},   d{5} = 1 + {2}.
        So e({1}) = 1 and e({2}) = -1, and then e(d{4}) = 1 + (1)(-1) = 0 as it must. Conjugating,
            d_e{3} = -{1},   d_e{4} = e({1}){2} + {1}e({2}) = {2} - {1},   d_e{5} = {2},
        of rank 2. So LCH_0 = 2 - 2 = 0 and LCH_1 = 3 - 2 = 1. (Over Z/2 at t = 1 the signs go and e = (1, 1).)

            Poincare polynomial: q.
        """
        self.assertDGA(6, [1, 3], [('{1}', 0, 0, 0), ('{2}', 0, 0, 0), ('{3}', 1, 0, 0), ('{4}', 1, 0, 0),
                                   ('{5}', 1, 0, 0)],
                       {'{3}': [(1, ()), (-1, ('{1}',))], '{4}': [(1, ()), (1, ('{1}', '{2}'))],
                        '{5}': [(1, ()), (1, ('{2}',))]})
        self.assertLCH(6, [1, 3], [{'{1}': 1, '{2}': -1}], q)

    def test_stabilized_unknot_tb_minus_2(self):
        """The once-stabilized unknot (2 strands, crossing [0]): tb = -2, rot = -1, so the grading is only modulo
        2 rot = 2 and surgery contact homology does not apply.

        The crossing {1} has d{1} = t^-1 and the cusp {2} has d{2} = 1: the cusp's only disk has no negative corner.
        Any augmentation would need e(d{2}) = 1 = 0, so there is none and LCH is not defined. This is Ng's
        observation that a stabilized knot has a DGA with 1 exact.
        """
        pd = plat(2, [0])
        self.assertEqual((pd.knots[0]['tb'], pd.knots[0]['rot']), (-2, -1))
        degrees = {str(g.symbol): g.grading for g in pd.lch_generators}
        self.assertEqual(degrees, {'{1}': -1, '{2}': 1})
        self.assertEqual(sympy.sympify(pd.lch_dga.differentials[sympy.Symbol('{2}', commutative=False)].expression),
                         1)
        self.assertNoAugmentation(2, [0])

    def test_stabilized_unknots_tb_minus_3_and_minus_5(self):
        """The unknots stabilized once each way (crossings [0, 0], tb = -3) and twice each way ([0, 0, 0, 0],
        tb = -5). Both have rot = 0.

        For tb = -3 the chords are {1} (degree 1), {2} (degree -1) and the cusp {3} (degree 1), with, at t = -1,
            d{1} = -1,   d{2} = 0,   d{3} = 1.
        So 1 = d{3} is exact and there is no augmentation (likewise over Z/2). For tb = -5 the last cusp again has
        d = 1, and there is no augmentation either.
        """
        self.assertDGA(2, [0, 0], [('{1}', 1, 0, 0), ('{2}', -1, 0, 0), ('{3}', 1, 0, 0)],
                       {'{1}': [(-1, ())], '{3}': [(1, ())]})
        self.assertNoAugmentation(2, [0, 0])
        dga = quiver(2, [0, 0, 0, 0])
        self.assertEqual([g.degree for g in dga.generators], [1, -1, 1, -1, 1])
        self.assertEqual(dga.differential[-1], ((1, ()),))
        self.assertNoAugmentation(2, [0, 0, 0, 0])

    # ---- links of unknots ----

    def test_unlink_of_two_tb_minus_1_unknots(self):
        """Two standard unknots, one above the other (4 strands, no crossings). Component 0 is the upper eye.

        The only chords are the two right cusps: {1} on component 0 and {2} on component 1, both of degree 1, with
        d{1} = 1 + t_0^-1 and d{2} = 1 + t_1^-1, so both vanish at t = -1. There are no mixed chords, since the eyes
        never cross. The augmentation is e = 0 and d_e = 0, so LCH is Q^2 in degree 1, one class per component.

            Poincare polynomial: 2q.
        """
        self.assertDGA(4, [], [('{1}', 1, 0, 0), ('{2}', 1, 1, 1)], {})
        self.assertLCH(4, [], [{}], 2 * q)

    def test_unlink_with_a_stabilized_component(self):
        """A tb = -3 unknot and a tb = -1 unknot, unlinked. The stabilization is on the upper eye (crossings
        [0, 0]) or on the lower one ([2, 2]).

        The stabilized component contributes its chords {1}, {2}, {3} as in the tb = -3 unknot, among them a cusp
        with d = 1, and the other contributes one cusp of degree 1 with d = 0 at t = -1. As 1 is exact, the whole
        link has no augmentation, whichever component is stabilized: one stabilized component is enough.
        """
        self.assertDGA(4, [0, 0], [('{1}', 1, 0, 0), ('{2}', -1, 0, 0), ('{3}', 1, 0, 0), ('{4}', 1, 1, 1)],
                       {'{1}': [(-1, ())], '{3}': [(1, ())]})
        self.assertDGA(4, [2, 2], [('{1}', 1, 1, 1), ('{2}', -1, 1, 1), ('{3}', 1, 0, 0), ('{4}', 1, 1, 1)],
                       {'{1}': [(-1, ())], '{4}': [(1, ())]})
        self.assertNoAugmentation(4, [0, 0])
        self.assertNoAugmentation(4, [2, 2])

    def test_hopf_link(self):
        """The Hopf link of two tb = -1 unknots: 4 strands with two crossings between the eyes ([1, 1]).

        Chords: the crossings {1} (from component 0 to 1, degree -1) and {2} (from 1 to 0, degree 1), which are
        mixed, and the cusps {3} on component 0 and {4} on component 1, both of degree 1. At t = -1,
            d{3} = -{1}{2},   d{4} = -{2}{1},   d{1} = d{2} = 0.
        The degrees of the mixed chords depend on how the two components' Maslov potentials are offset; shifting one
        component by m moves {1} and {2} by -m and +m in degree. The plat code fixes one offset.
        Nothing is in degree 0, so e = 0, and the differential has no linear part: d_e = 0. So LCH is spanned by
        every chord.

            Poincare polynomial: q^-1 + 3q (the mixed chords give q^-1 + q, each component q).
        """
        self.assertDGA(4, [1, 1], [('{1}', -1, 0, 1), ('{2}', 1, 1, 0), ('{3}', 1, 0, 0), ('{4}', 1, 1, 1)],
                       {'{3}': [(-1, ('{1}', '{2}'))], '{4}': [(-1, ('{2}', '{1}'))]})
        self.assertLCH(4, [1, 1], [{}], 1 / q + 3 * q)

    def test_two_four_torus_link(self):
        """The (2, 4) torus link of two tb = -1 unknots: four crossings between the eyes ([1, 1, 1, 1]).

        Chords: {1}, {3} from component 0 to 1 (degree -1), {2}, {4} from 1 to 0 (degree 1), and the cusps {5}, {6}
        (degree 1). At t = -1,
            d{5} = -({1}{2} + {1}{4} + {3}{4} + {1}{2}{3}{4}),   d{6} = -({2}{1} + {4}{1} + {4}{3} + {4}{3}{2}{1}),
        one term for each disk with a positive corner at the cusp. Again e = 0 and every term has two or more
        letters, so d_e = 0.

            Poincare polynomial: 2q^-1 + 4q.
        """
        mixed = [('{1}', -1, 0, 1), ('{2}', 1, 1, 0), ('{3}', -1, 0, 1), ('{4}', 1, 1, 0)]
        self.assertDGA(4, [1, 1, 1, 1], mixed + [('{5}', 1, 0, 0), ('{6}', 1, 1, 1)], {
            '{5}': [(-1, ('{1}', '{2}')), (-1, ('{1}', '{4}')), (-1, ('{3}', '{4}')),
                    (-1, ('{1}', '{2}', '{3}', '{4}'))],
            '{6}': [(-1, ('{2}', '{1}')), (-1, ('{4}', '{1}')), (-1, ('{4}', '{3}')),
                    (-1, ('{4}', '{3}', '{2}', '{1}'))]})
        self.assertLCH(4, [1, 1, 1, 1], [{}], 2 / q + 4 * q)

    def test_trefoil_for_comparison(self):
        """The right-handed trefoil with tb = 1 ([1, 1, 1]), a knot that is not an unknot, for comparison.

        Chords {1}, {2}, {3} in degree 0 and the cusps {4}, {5} in degree 1. At t = -1,
            d{4} = 1 - {1} - {3} - {1}{2}{3},   d{5} = 1 - {1} - {3} - {3}{2}{1}.
        Augmentations over Q need e1 + e3 + e1 e2 e3 = 1, an infinite family; over Z/2 there are 5. Two by hand:
        - e = (1, 0, 0): the cubic terms have no linear part (two of their letters augment to 0), so
          d_e{4} = d_e{5} = -{1} - {3}, of rank 1;
        - e = (1, 1, 0): the cubic terms have linear part e1 e2 {3} = {3}, so d_e{4} = d_e{5} = -{1} - 2{3}, of
          rank 1.
        Either way LCH_0 = 3 - 1 = 2 and LCH_1 = 2 - 1 = 1. The test also tries e = (0, 0, 1) and e = (2, -1, 1);
        for the last, which has no Z/2 counterpart, d_e{4} = d_e{5} = -2{2} + {3}, again of rank 1.

            Poincare polynomial: q + 2 (Chekanov's, for all 5 augmentations over Z/2). Check: at q = -1, 1 = tb.
        """
        self.assertDGA(4, [1, 1, 1], [('{1}', 0, 0, 0), ('{2}', 0, 0, 0), ('{3}', 0, 0, 0), ('{4}', 1, 0, 0),
                                      ('{5}', 1, 0, 0)],
                       {'{4}': [(1, ()), (-1, ('{1}',)), (-1, ('{3}',)), (-1, ('{1}', '{2}', '{3}'))],
                        '{5}': [(1, ()), (-1, ('{1}',)), (-1, ('{3}',)), (-1, ('{3}', '{2}', '{1}'))]})
        self.assertLCH(4, [1, 1, 1],
                       [{'{1}': 1}, {'{1}': 1, '{2}': 1}, {'{3}': 1}, {'{1}': 2, '{2}': -1, '{3}': 1}], q + 2)
        self.assertEqual(plat(4, [1, 1, 1]).lch_dga.n_augs, 5)

    def test_linearized_homology_refuses_a_non_augmentation(self):
        """The helper itself: e({1}) = 0 does not kill d{2} = 1 - {1} on the 4-strand unknot, and e must vanish
        off degree 0."""
        dga = quiver(4, [1])
        with self.assertRaises(ValueError):
            linearized_homology(dga, {})
        with self.assertRaises(ValueError):
            linearized_homology(dga, {'{1}': 1, '{2}': 1})


class TestHandCyclicHomology(unittest.TestCase):
    """The cyclic complex LH^cyc behind contact homology after Legendrian surgery, by hand.

    Its basis in degree k is the good cyclic words of degree k: cyclically composable words up to rotation, where
    rotating c_1 ... c_m to c_2 ... c_m c_1 costs the sign (-1)^{|c_1| (|c_2| + ... + |c_m|)}, and u^j with |u| odd
    and j even is bad (rotation acts on it by -1, so it is zero). d_cyc applies the Leibniz rule and drops the empty
    word. F_W is spanned by the words of action weight <= W.
    """

    def test_unlink_of_two_tb_minus_1_unknots(self):
        """Surgery on the two-component unlink of tb = -1 unknots, X = T*S^2 boundary-summed with T*S^2.

        The chords a = {1} (component 0) and b = {2} (component 1) have degree 1, weight 1 and d = 0. A word cannot
        mix them (bottom(a) = 0 != 1 = top(b)), so the cyclic words are a^j and b^j, which are good exactly for odd j.
        d_cyc = 0, so h_k = 2 for odd k >= 1 and 0 otherwise, once the cap reaches k.

        With c_k = 1 for odd k >= 3 (CH(B^4)), the connecting map delta_k : CH_k(B^4) -> H_{k-1} lands in an even
        degree, where h = 0, so it vanishes and

            dim CH_k(X) = h_k + c_k = 2 for k = 1, 3 for odd k >= 3, and 0 for even k,

        Compare a single unknot (T*S^2): 0, 1, 0, 2, 0, 2. The unlink doubles h, but the two handles share one
        CH(B^4), so odd degrees >= 3 get 3 rather than 4.
        """
        dga = quiver(4, [])
        cx = CyclicComplex(dga)
        self.assertEqual(cx.weights, (1, 1))
        for k in range(1, 8):
            expected = ((0,) * k, (1,) * k) if k % 2 else ()
            self.assertEqual(cx.basis(k, 9), expected, k)
        result = compute_surgery_ch(dga, degrees=range(-1, 8), max_weight=9, window=2)
        self.assertEqual([result.h[k] for k in range(-1, 8)], [0, 0, 2, 0, 2, 0, 2, 0, 2])
        self.assertTrue(all(result.h_stable[k] for k in range(-1, 8)))
        self.assertEqual([result.ch_bounds[k] for k in range(-1, 8)],
                         [(n, n) for n in (0, 0, 2, 0, 3, 0, 3, 0, 3)])

    def test_hopf_link_at_low_weight(self):
        """The Hopf link, with x = {1} (degree -1, from 0 to 1), y = {2} (degree 1, from 1 to 0), p = {3} and
        q = {4} (degree 1), d p = -x y and d q = -y x at t = -1.

        Action weights: x and y weigh 1, and p and q weigh 1 + w(x y) = 3. The cyclic words of weight <= 5:
            weight 2: [x y] (degree 0);   weight 3: [p], [q] (degree 1);   weight 4: [x y x y] (degree 0, good since
            |x y| = 0 is even);   weight 5: [x y p], [x q y] (degree 1).
        Rotating y x to x y costs (-1)^{|y||x|} = -1, so [y x] = -[x y]. Then
            d[p] = -[x y],   d[q] = -[y x] = [x y],   d[x y p] = x y (d p) = -[x y x y],
            d[x q y] = (-1)^{|x|} x (d q) y = [x y x y],
        and nothing has degree -1 or 2 at these weights. So, with H_k(F_W) = dim F_W - rank d_k - rank d_{k+1}:

            W = 3: H_0 = 1 - 1 = 0,   H_1 = 2 - 1 = 1 (spanned by [p] + [q])
            W = 4: H_0 = 2 - 1 = 1 ([x y x y]),   H_1 = 1
            W = 5: H_0 = 2 - 2 = 0,   H_1 = 4 - 2 = 2 ([p] + [q] and [x y p] + [x q y])

        and the class [x y x y] in H_0(F_4) dies in F_5: the persistence rank H_0(F_4) -> H_0(F_5) is 0.
        """
        dga = quiver(4, [1, 1])
        cx = CyclicComplex(dga)
        ranks = FilteredRanks(cx)
        self.assertEqual(cx.weights, (1, 1, 3, 3))
        x, y, p, q_ = range(4)
        self.assertEqual(cx.basis(0, 5), ((x, y), (x, y, x, y)))
        self.assertEqual(cx.basis(1, 5), ((p,), (q_,), (x, y, p), (x, q_, y)))
        self.assertEqual(cx.boundary((p,)), {(x, y): -1})
        self.assertEqual(cx.boundary((q_,)), {(x, y): 1})
        self.assertEqual(cx.boundary((x, y, p)), {(x, y, x, y): -1})
        self.assertEqual(cx.boundary((x, q_, y)), {(x, y, x, y): 1})
        expected = {3: {0: 0, 1: 1}, 4: {0: 1, 1: 1}, 5: {0: 0, 1: 2}}
        for cap, dims in expected.items():
            for k in (-1, 2):
                self.assertEqual(ranks.homology(k, cap).value, 0, (k, cap))
            for k, dim in dims.items():
                self.assertEqual(ranks.homology(k, cap).value, dim, (k, cap))
        self.assertEqual(ranks.persistence(0, 4, 5).value, 0)

    def test_stabilized_unknot_at_low_weight(self):
        """The tb = -3 unknot: a = {1} (degree 1, d a = -1), b = {2} (degree -1, d b = 0), c = {3} (degree 1,
        d c = 1). The DGA has 1 exact, so LCH is not defined, but the cyclic complex drops the empty word and is not
        acyclic. Every chord weighs 1.

        Weight 1: [a], [c] in degree 1 and [b] in degree -1, all cycles (their differentials are constants).
        Weight 2: a a, b b, c c are bad (odd letters squared), leaving [a b], [b c] in degree 0 and [a c] in degree 2,
        with
            d[a b] = (d a) b - a (d b) = -[b],   d[b c] = (d b) c - b (d c) = -[b],   d[a c] = (d a) c - a (d c)
                   = -[c] - [a].
        So:

            W = 1: H_-1 = 1, H_1 = 2
            W = 2: H_-1 = 1 - 1 = 0,   H_0 = 2 - 1 = 1 ([a b] - [b c]),   H_1 = 2 - 1 = 1,   H_2 = 1 - 1 = 0
        """
        dga = quiver(2, [0, 0])
        cx = CyclicComplex(dga)
        ranks = FilteredRanks(cx)
        self.assertEqual(cx.weights, (1, 1, 1))
        a, b, c = range(3)
        self.assertEqual(cx.basis(0, 2), ((a, b), (b, c)))
        self.assertEqual(cx.basis(2, 2), ((a, c),))
        self.assertEqual(cx.boundary((a, b)), {(b,): -1})
        self.assertEqual(cx.boundary((b, c)), {(b,): -1})
        self.assertEqual(cx.boundary((a, c)), {(a,): -1, (c,): -1})
        expected = {1: {-1: 1, 0: 0, 1: 2, 2: 0}, 2: {-1: 0, 0: 1, 1: 1, 2: 0}}
        for cap, dims in expected.items():
            for k, dim in dims.items():
                self.assertEqual(ranks.homology(k, cap).value, dim, (k, cap))


if __name__ == '__main__':
    unittest.main()
