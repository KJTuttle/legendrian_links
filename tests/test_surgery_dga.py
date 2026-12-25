"""Tests of QuiverDGA and the converter from plat diagrams."""
import functools
import logging
import unittest

import legendrian_links as ll
from legendrian_links.data import LINKS
from legendrian_links.surgery.quiver_dga import Generator, InvalidDGA, QuiverDGA
from legendrian_links.surgery.weights import NotActionDecreasing, action_weights, word_weight
from surgery_examples import EXAMPLES, PLATS, TREFOIL

FAST_KNOTS = ['m3_1', '4_1', '6_1', 'm5_2_1', 'm6_1_2', 'm8_21']   # as in test_lch_invariants.py


@functools.cache
def plat(n_strands, front_crossings, **kwargs):
    logging.disable(logging.CRITICAL)
    return ll.PlatDiagram(n_strands=n_strands, front_crossings=list(front_crossings), lazy_disks=False, lazy_lch=True,
                          lazy_rsft=True, **kwargs)


def converted(name):
    n, crossings = PLATS[name] if name in PLATS else (LINKS[name]['n_strands'], LINKS[name]['front_crossings'])
    pd = plat(n, tuple(crossings))
    if pd.lch_dga is None:
        pd.set_lch(lazy_augs=True, lazy_bilin=True, coeff_mod=0)
    return pd, QuiverDGA.from_plat_diagram(pd)


def by_name(dga):
    """{name: {word of names: coefficient}} for comparing DGAs whose generators are listed in different orders."""
    return {g.name: {tuple(dga.generators[c].name for c in w): v for v, w in dga.differential[i]}
            for i, g in enumerate(dga.generators)}


class TestQuiverDGA(unittest.TestCase):

    def test_hand_examples_validate(self):
        for name, (gens, diff) in EXAMPLES.items():
            dga = QuiverDGA.from_terms(gens, diff)
            self.assertEqual(dga.d_squared_failures(), [], name)

    def test_word_rule(self):
        """A word c1 c2 is composable when bottom(c1) == top(c2): in the Hopf link x goes 0 -> 1 and y goes 1 -> 0."""
        dga = QuiverDGA.from_terms(*EXAMPLES['hopf'])
        x, y, p = dga.index('x'), dga.index('y'), dga.index('p')
        self.assertTrue(dga.composable(x, y))
        self.assertTrue(dga.composable(y, x))
        self.assertFalse(dga.composable(x, x))
        self.assertFalse(dga.composable(x, p))
        self.assertTrue(dga.composable(p, x))
        self.assertEqual(dga.word_ends((x, y)), (0, 0))
        self.assertEqual(dga.word_degree((x, y, x)), -1)

    def test_leibniz_signs(self):
        """d(a b) = d(a) b + (-1)^{|a|} a d(b) on the trefoil, where d a1 has a constant term."""
        dga = QuiverDGA.from_terms(*TREFOIL)
        a1, a2, a3 = dga.index('a1'), dga.index('a2'), dga.index('a3')
        d = dga.apply_differential((a1, a2))
        self.assertEqual(d[(a2,)], 1)           # from d(a1) a2, constant term of d(a1)
        self.assertEqual(d[(a1,)], -1)          # from -a1 d(a2), constant term of d(a2)
        self.assertEqual(dga.apply_differential((a3, a1))[(a3,)], 1)
        self.assertEqual(dga.apply_differential(()), {})

    def test_invalid_dgas_raise(self):
        cases = {
            'non-composable': ([('x', 0, 0, 1), ('z', 1, 0, 0)], {'z': [(1, ('x', 'x'))]}),
            'wrong ends': ([('x', 0, 0, 1), ('z', 1, 0, 0)], {'z': [(1, ('x',))]}),
            'wrong degree': ([('a', 1, 0, 0), ('b', 1, 0, 0)], {'b': [(1, ('a',))]}),
            'constant on a mixed chord': ([('x', 1, 0, 1)], {'x': [(1, ())]}),
            'd^2 = 2': ([('a', 2, 0, 0), ('b', 1, 0, 0)], {'a': [(1, ('b',))], 'b': [(2, ())]}),
            'd^2 != 0': ([('a', 0, 0, 0), ('b', 1, 0, 0), ('c', 2, 0, 0)], {'b': [(1, ('a',))], 'c': [(1, ('b',))]}),
        }
        for name, (gens, diff) in cases.items():
            with self.assertRaises(InvalidDGA, msg=name):
                QuiverDGA.from_terms(gens, diff)

    def test_generator_tuple_or_dataclass(self):
        dga = QuiverDGA.from_terms([Generator('a', 1, 0, 0)], {})
        self.assertEqual(dga.generators[0], Generator('a', 1, 0, 0))
        self.assertEqual(dga.differential, ((),))


class TestConverter(unittest.TestCase):

    def test_trefoil_is_etnyre_ng(self):
        """The plat trefoil equals Etnyre-Ng's Example 3.6 at t = -1 after {1}, {2}, {3}, {4}, {5} -> a3, a4, a5, a2, a1
        and x -> -x on the degree-0 chords."""
        _, dga = converted('trefoil')
        rename = {'{1}': 'a3', '{2}': 'a4', '{3}': 'a5', '{4}': 'a2', '{5}': 'a1'}
        degree = {g.name: g.degree for g in dga.generators}
        ours = {}
        for g, terms in by_name(dga).items():
            ours[rename[g]] = {tuple(rename[c] for c in w): v * (-1) ** sum(degree[c] == 0 for c in w)
                               for w, v in terms.items()}
        # the overall sign of d(c) changes too when c itself has degree 0, but those differentials vanish
        self.assertEqual(ours, by_name(QuiverDGA.from_terms(*TREFOIL)))

    def test_examples_validate_and_agree_with_sympy(self):
        """Every example converts (which validates it), and the integer d^2 = 0 check agrees with the package's."""
        names = list(PLATS) + FAST_KNOTS
        for name in names:
            pd, dga = converted(name)
            self.assertTrue(all(k['rot'] == 0 for k in pd.knots), name)
            self.assertEqual(dga.d_squared_failures(), [], name)
            self.assertEqual(pd.lch_dga.check_d_squared(), [], name)
            self.assertEqual(len(dga.generators), len(pd.lch_generators), name)
            self.assertEqual(dga.n_components, len(pd.knots), name)

    def test_generators_in_chord_order(self):
        pd, dga = converted('figure_eight')
        xs = sorted(g.chord.x for g in pd.lch_generators)
        self.assertEqual([g.name for g in dga.generators], ['{' + str(x) + '}' for x in xs])

    def test_hopf_link_conventions(self):
        """Gradings and ends of the plat Hopf link, and its differential, match the hand-entered version."""
        _, dga = converted('hopf')
        self.assertEqual([(g.degree, g.top, g.bottom) for g in dga.generators],
                         [(-1, 0, 1), (1, 1, 0), (1, 0, 0), (1, 1, 1)])
        rename = {'{1}': 'x', '{2}': 'y', '{3}': 'p', '{4}': 'q'}
        ours = {rename[g]: {tuple(rename[c] for c in w): v for w, v in t.items()} for g, t in by_name(dga).items()}
        self.assertEqual(ours, by_name(QuiverDGA.from_terms(*EXAMPLES['hopf'])))

    def test_t_value(self):
        """At t = -1 the tb = -1 unknot has d a = 1 + t^-1 = 0; at t = 1 it is 2."""
        pd = plat(2, ())
        self.assertEqual(QuiverDGA.from_plat_diagram(pd, t_value=-1).differential, ((),))
        self.assertEqual(QuiverDGA.from_plat_diagram(pd, t_value=1).differential, (((2, ()),),))
        # The same for both t_0 and t_1 of the Hopf link
        for t_value, constant in ((-1, 0), (1, 2)):
            terms = by_name(QuiverDGA.from_plat_diagram(plat(4, (1, 1)), t_value=t_value))
            self.assertEqual([terms[name].get((), 0) for name in ('{3}', '{4}')], [constant, constant])

    def test_diagram_with_a_dga_mod_2(self):
        """A diagram whose LCH DGA was computed mod 2 gives the DGA over Z, signs included."""
        pd = ll.PlatDiagram(n_strands=4, front_crossings=[1, 1, 1], lazy_lch=True)
        pd.set_lch(coeff_mod=2)
        self.assertEqual(QuiverDGA.from_plat_diagram(pd).differential, converted('trefoil')[1].differential)

    def test_rot_nonzero_raises(self):
        pd = plat(2, (0,))
        self.assertEqual(pd.knots[0]['rot'], -1)
        with self.assertRaisesRegex(InvalidDGA, 'rot'):
            QuiverDGA.from_plat_diagram(pd)

    def test_one_handles_raise(self):
        pd = ll.PlatDiagram(n_strands=4, front_crossings=[1, 1, 1], num_one_handle=1, num_strands_per_handle=[2],
                            lazy_lch=True)
        with self.assertRaisesRegex(InvalidDGA, '1-handles'):
            QuiverDGA.from_plat_diagram(pd)


class TestActionWeights(unittest.TestCase):

    def all_dgas(self):
        dgas = {name: converted(name)[1] for name in list(PLATS) + FAST_KNOTS}
        dgas.update({'hand ' + name: QuiverDGA.from_terms(*ex) for name, ex in EXAMPLES.items()})
        return dgas

    def test_reference_weights(self):
        self.assertEqual(action_weights(converted('trefoil')[1]), (1, 1, 1, 4, 4))
        self.assertEqual(action_weights(converted('hopf')[1]), (1, 1, 3, 3))
        self.assertEqual(action_weights(converted('unknot_n4')[1]), (1, 2, 2))

    def test_decreasing_and_least(self):
        """Every word of d(c) is strictly lighter than c, and lowering any one weight by 1 breaks that or positivity."""
        for name, dga in self.all_dgas().items():
            w = action_weights(dga)
            for c in range(len(dga.generators)):
                for _, word in dga.differential[c]:
                    self.assertLess(word_weight(w, word), w[c], (name, c, word))
            for c in range(len(w)):
                lower = list(w)
                lower[c] -= 1
                broken = lower[c] < 1 or any(
                    word_weight(lower, word) >= lower[d] for d in range(len(w)) for _, word in dga.differential[d])
                self.assertTrue(broken, (name, c))

    def test_long_chain(self):
        """d c0 = c1, d c1 = c2, ..., d c4 = c5 has the least weights 6, 5, ..., 1 (d^2 = 0 is not checked here)."""
        dga = QuiverDGA.from_terms([(f'c{i}', 1, 0, 0) for i in range(6)],
                                   {f'c{i}': [(1, (f'c{i + 1}',))] for i in range(5)}, validate=False)
        self.assertEqual(action_weights(dga), (6, 5, 4, 3, 2, 1))

    def test_cycle_raises(self):
        """d a = b x and d b = a y, with |x| = |y| = 0, is not action-decreasing (d^2 = 0 is not checked here)."""
        dga = QuiverDGA.from_terms([('x', 0, 0, 0), ('y', 0, 0, 0), ('a', 1, 0, 0), ('b', 1, 0, 0)],
                                   {'a': [(1, ('b', 'x'))], 'b': [(1, ('a', 'y'))]}, validate=False)
        with self.assertRaisesRegex(NotActionDecreasing, 'a -> b -> a|b -> a -> b'):
            action_weights(dga)


if __name__ == '__main__':
    unittest.main()
