"""Tests of the cyclic complex: d_cyc^2 = 0, weights drop along d_cyc, and word counts (milestone M4)."""
import unittest

import pytest

from legendrian_links.surgery.cyclic_complex import CyclicComplex
from legendrian_links.surgery.quiver_dga import QuiverDGA
from surgery_examples import EXAMPLES, PLATS
from test_surgery_dga import FAST_KNOTS, converted

# Weight caps for the d^2 check: the default run, and the slow tier. Beyond these the number of cyclic words makes the
# check take minutes (the tb = -5 unknot has 1.26 million words of weight <= 10, the knot 6_1 more).
DEFAULT_CAPS = {'unknot': 10, 'unknot_n4': 10, 'trefoil': 10, 'hopf': 10, 'unknot_tb-3': 10, 'm3_1': 10}
SLOW_CAPS = {'figure_eight': 10, '4_1': 10, 'unknot_tb-5': 8, '6_1': 8, 'm5_2_1': 8, 'm6_1_2': 8, 'm8_21': 8}


def all_complexes():
    cxs = {name: CyclicComplex(converted(name)[1]) for name in list(PLATS) + FAST_KNOTS}
    cxs.update({'hand ' + name: CyclicComplex(QuiverDGA.from_terms(*ex)) for name, ex in EXAMPLES.items()})
    return cxs


def degree_range(cx, cap):
    degrees = [g.degree for g in cx.dga.generators]
    return range(min(min(degrees) * cap, 0), max(max(degrees) * cap, 0) + 1)


class TestCyclicComplex(unittest.TestCase):

    def check(self, caps, default_cap):
        for name, cx in all_complexes().items():
            cap = caps.get(name.removeprefix('hand '), default_cap)
            for k in degree_range(cx, cap):
                self.assertEqual(cx.check_d_squared(k, cap), [], (name, k, cap))
                for rep in cx.basis(k, cap):
                    for target in cx.boundary(rep):
                        self.assertLess(cx.weight(target), cx.weight(rep), (name, rep, target))
                        self.assertEqual(cx.degree(target), k - 1)

    def test_d_squared_and_weights(self):
        """d_cyc^2 = 0 and d_cyc lowers weight on every basis word: weight 10 for the small examples, 6 for the rest."""
        self.check(DEFAULT_CAPS, 6)

    @pytest.mark.slow
    def test_d_squared_and_weights_higher_caps(self):
        """The same at weight 10 for the figure eight and weight 8 for the larger diagrams (about a minute)."""
        self.check({**DEFAULT_CAPS, **SLOW_CAPS}, 6)

    def test_trefoil_word_counts(self):
        """The prototype's counts: degree 1 has 242 words at cap 8 and 2,186 at cap 10, degree 2 has 1,081 at cap 12."""
        cx = CyclicComplex(converted('trefoil')[1])
        self.assertEqual(len(cx.basis(1, 8)), 242)
        self.assertEqual(len(cx.basis(1, 10)), 2186)
        self.assertEqual(len(cx.basis(2, 12)), 1081)
        self.assertEqual(len(cx.basis(3, 12)), 4)

    def test_basis_restricts_from_a_bigger_cap(self):
        cx = CyclicComplex(converted('trefoil')[1])
        big = cx.basis(1, 10)
        self.assertEqual(cx.basis(1, 8), tuple(r for r in big if cx.weight(r) <= 8))
        fresh = CyclicComplex(converted('trefoil')[1])
        self.assertEqual(fresh.basis(1, 8), cx.basis(1, 8))

    def test_matrix(self):
        """Columns are basis(k, W); rows are numbered as targets appear and land in basis(k - 1, W - 1)."""
        cx = CyclicComplex(converted('trefoil')[1])
        m = cx.matrix(1, 8)
        self.assertEqual(m.n_columns, 242)
        self.assertTrue(set(m.row_labels) <= set(cx.basis(0, 7)))
        index = {r: i for i, r in enumerate(cx.basis(0, 7))}
        m2 = cx.matrix(1, 8, row_index=index)
        self.assertEqual(m2.n_rows, len(index))
        for j, rep in enumerate(cx.basis(1, 8)):
            self.assertEqual({m.row_labels[i]: v for i, v in m.columns[j].items()}, cx.boundary(rep))
            self.assertEqual({cx.basis(0, 7)[i]: v for i, v in m2.columns[j].items()}, cx.boundary(rep))


if __name__ == '__main__':
    unittest.main()
