"""Symplectic homology after surgery as Hochschild homology (surgery/hochschild.py), with and without 1-handles."""
import logging
import unittest
from dataclasses import replace
from unittest import mock

import pytest

import legendrian_links as ll
from legendrian_links.surgery import (
    HochschildComplex,
    QuiverDGA,
    acyclicity_certificate,
    assemble,
    cancel,
    check_certificate,
    compute_surgery_ch,
    compute_symplectic_homology,
    remove_components,
)
from legendrian_links.surgery.connes import ConnesComplex
from legendrian_links.surgery.quiver_dga import InvalidDGA
from legendrian_links.surgery.sparse_rank import FilteredRanks, SparseMatrix
from surgery_examples import EXAMPLES, HOPF, TREFOIL, UNKNOT
from test_surgery_cancel import hopf_stabilized
from test_surgery_dga import converted

logging.getLogger('legendrian_links').setLevel(logging.WARNING)

ACYCLIC = ([('e', 1, 0, 0)], {'e': [(1, ())]})


def ranks(example, include_tau=True):
    return FilteredRanks(HochschildComplex(QuiverDGA.from_terms(*example), include_tau=include_tau))


def handle_plat(n_strands, crossings, strands_per_handle):
    return ll.PlatDiagram(n_strands=n_strands, front_crossings=crossings, num_one_handle=len(strands_per_handle),
                          num_strands_per_handle=strands_per_handle, lazy_lch=True)


class BarHochschild:
    """The p = 0 column of ConnesComplex (normalized Hochschild chains relative to R, reduced), with the
    interface FilteredRanks needs. An independent model of reduced HH to compare against."""

    def __init__(self, dga):
        self.cc = ConnesComplex(dga)

    def basis(self, degree, cap):
        return tuple(chain for p, chain in self.cc.basis(degree, cap) if p == 0)

    def weight(self, chain):
        return self.cc.chain_weight(chain)

    def matrix(self, degree, cap):
        index, labels, columns = {}, [], []
        for chain in self.basis(degree, cap):
            col = {}
            for target, v in self.cc.hochschild(chain).items():
                if target not in index:
                    index[target] = len(labels)
                    labels.append(target)
                col[index[target]] = v
            columns.append(col)
        return SparseMatrix(columns, len(labels), labels)


class TestComplex(unittest.TestCase):

    def test_d_squared(self):
        for name, example in EXAMPLES.items():
            cx = HochschildComplex(QuiverDGA.from_terms(*example))
            cap = 7 if name == 'trefoil' else 9
            for k in range(-3, 6):
                with self.subTest(name=name, degree=k):
                    self.assertEqual(cx.check_d_squared(k, cap), [])

    def test_d_squared_plats(self):
        for name in ('unknot_n4', 'figure_eight', 'unknot_tb-3'):
            cx = HochschildComplex(converted(name)[1])
            for k in range(-2, 4):
                with self.subTest(name=name, degree=k):
                    self.assertEqual(cx.check_d_squared(k, 6), [])

    def test_hatted_unknot_words(self):
        """d(hat a^n) = ((-1)^{n-1} - 1) check a^n for the unknot, by the rotation part alone."""
        cx = HochschildComplex(QuiverDGA.from_terms(*UNKNOT))
        for n in range(1, 7):
            word = (0,) * n
            expected = {} if n % 2 else {('c', word): -2}
            self.assertEqual(cx.boundary(('h', word)), expected)

    def test_constant_term_goes_to_tau(self):
        cx = HochschildComplex(QuiverDGA.from_terms(*ACYCLIC))
        self.assertEqual(cx.boundary(('c', (0,))), {('t', 0): 1})
        self.assertEqual(HochschildComplex(QuiverDGA.from_terms(*ACYCLIC), include_tau=False).boundary(('c', (0,))),
                         {})

    def test_weights_filter(self):
        """Every term of d(x) is at most as heavy as x, so F_W is a subcomplex."""
        cx = HochschildComplex(QuiverDGA.from_terms(*TREFOIL))
        for k in range(-1, 4):
            for x in cx.basis(k, 8):
                for y in cx.boundary(x):
                    self.assertLessEqual(cx.weight(y), cx.weight(x))
                    self.assertEqual(cx.degree(y), k - 1)

    def test_closed_words_by_degree(self):
        """A search for the words in a range of degrees finds exactly the words of those degrees, for DGAs with
        generators of both signs of degree, and a search already made is filtered instead of repeated."""
        dgas = [QuiverDGA.from_terms(*TREFOIL), QuiverDGA.from_terms(*HOPF),
                QuiverDGA.from_plat_diagram(handle_plat(3, [], [1]), handle_levels=4)]
        for dga in dgas:
            everything = HochschildComplex(dga).closed_words(8)
            degrees = {d for d, _ in everything.values()}
            for low in range(min(degrees) - 1, max(degrees) + 2):
                for high in (low, low + 2):
                    for cap in (6, 8):
                        self.assertEqual(HochschildComplex(dga).closed_words(cap, low, high),
                                         {w: (d, wt) for w, (d, wt) in everything.items()
                                          if low <= d <= high and wt <= cap}, (dga, low, high, cap))
            cx = HochschildComplex(dga)
            cx.closed_words(8, -1, 3)
            cx.closed_words(6, 0, 1)
            cx.basis(2, 7)
            self.assertEqual(list(cx._words), [(8, -1, 3)])

    def test_agrees_with_bar_model(self):
        """The reduced small model has the same homology as the normalized bar model, degree by degree."""
        for name, cap in (('unknot', 7), ('hopf', 7), ('trefoil', 5)):
            dga = QuiverDGA.from_terms(*EXAMPLES[name])
            small = FilteredRanks(HochschildComplex(dga, include_tau=False))
            bar = FilteredRanks(BarHochschild(dga))
            for k in range(-2, 7):
                with self.subTest(name=name, degree=k):
                    self.assertEqual(small.homology(k, cap).value, bar.homology(k, cap).value)


class TestValues(unittest.TestCase):

    def test_unknot_is_loop_space_of_s2(self):
        """SH(T*S^2): rank 1 in each degree j >= 0, H_j(LS^2; Q) by Viterbo (Etgu-Lekili, Example 20)."""
        fr = ranks(UNKNOT)
        self.assertEqual({k: fr.homology(k, 5).value for k in range(-1, 8)},
                         {-1: 0, 0: 1, 1: 1, 2: 1, 3: 1, 4: 1, 5: 1, 6: 1, 7: 0})
        self.assertEqual({k: fr.persistence(k, 5, 10).value for k in range(-1, 7)},
                         {-1: 0, 0: 1, 1: 1, 2: 1, 3: 1, 4: 1, 5: 1, 6: 1})

    def test_acyclic(self):
        fr = ranks(ACYCLIC)
        self.assertEqual([fr.persistence(k, 10, 20).value for k in range(-1, 12)], [0] * 13)

    def test_hopf(self):
        """The A_2 Milnor fiber: rank 2 in degrees 0, 1, 2 (Etgu-Lekili, arXiv:1502.07922, Corollary 42); degrees 3
        and 4 only start to appear by cap 12 (test_hopf_higher_degrees has them settled)."""
        fr = ranks(HOPF)
        for cap in (6, 8, 10):
            self.assertEqual({k: fr.persistence(k, cap, 20).value for k in range(-2, 6)},
                             {-2: 0, -1: 0, 0: 2, 1: 2, 2: 2, 3: 0, 4: 0, 5: 0}, cap)
        self.assertEqual({k: fr.persistence(k, 12, 20).value for k in range(-2, 6)},
                         {-2: 0, -1: 0, 0: 2, 1: 2, 2: 2, 3: 1, 4: 1, 5: 0})

    @pytest.mark.slow
    def test_hopf_higher_degrees(self):
        """Etgu-Lekili (arXiv:1502.07922, Corollary 42): SH^* of the A_2 Milnor fiber has rank 2 in every degree
        * <= 2, that is LH^Ho_j has rank 2 for every j >= 0. Degrees 3 and 4 settle by cap 20 (window 6)."""
        result = compute_symplectic_homology(QuiverDGA.from_terms(*HOPF), range(-1, 5), 20, window=6)
        self.assertEqual(result.h, {-1: 0, 0: 2, 1: 2, 2: 2, 3: 2, 4: 2})
        self.assertTrue(all(result.h_stable.values()))

    def test_cancelling_pair_keeps_ranks(self):
        """HH is a quasi-isomorphism invariant: the Hopf DGA with a cancelling pair added, and after cancelling."""
        for dga in (hopf_stabilized(), cancel(hopf_stabilized()).dga):
            fr = FilteredRanks(HochschildComplex(dga))
            self.assertEqual({k: fr.persistence(k, 10, 20).value for k in range(-1, 5)},
                             {-1: 0, 0: 2, 1: 2, 2: 2, 3: 0, 4: 0})

    def test_stabilized_unknot_is_zero(self):
        result = compute_symplectic_homology(converted('unknot_tb-3')[1], range(-1, 6), 6, window=3)
        self.assertEqual(set(result.h.values()), {0})


class TestEntryPoint(unittest.TestCase):

    def test_unknot_plat(self):
        result = compute_symplectic_homology(ll.PlatDiagram(n_strands=2, front_crossings=[]), range(-1, 5), 8,
                                             window=4)
        self.assertEqual(result.h, {-1: 0, 0: 1, 1: 1, 2: 1, 3: 1, 4: 1})
        self.assertTrue(all(result.h_stable.values()))
        self.assertEqual(result.sh_degree[2], 0)
        self.assertIsNone(result.handle_levels)
        self.assertIn('rank', result.table())
        self.assertEqual(result.to_dict()['h']['2'], 1)

    def test_hopf_plat_matches_hand_dga(self):
        plat = compute_symplectic_homology(converted('hopf')[1], range(-2, 5), 10, window=4)
        hand = compute_symplectic_homology(QuiverDGA.from_terms(*HOPF), range(-2, 5), 10, window=4)
        self.assertEqual(plat.h, hand.h)

    def test_simplify(self):
        dga = converted('figure_eight')[1]
        plain = compute_symplectic_homology(dga, [-1, 1, 2], 6, window=2)
        simple = compute_symplectic_homology(dga, [-1, 1, 2], 6, window=2, simplify=True)
        self.assertEqual(len(simple.cancelled), 1)
        self.assertEqual(simple.h, plain.h)

    def test_bad_arguments(self):
        dga = QuiverDGA.from_terms(*UNKNOT)
        with self.assertRaises(ValueError):
            compute_symplectic_homology(dga, [], 5)
        with self.assertRaises(ValueError):
            compute_symplectic_homology(dga, [0], 0)

    def test_diagram_is_not_changed(self):
        """The surgery code builds its own DGA over Z and leaves the one on the diagram alone."""
        pd = ll.PlatDiagram(n_strands=4, front_crossings=[1, 1, 1])
        pd.set_lch(coeff_mod=3)
        dga = pd.lch_dga
        compute_symplectic_homology(pd, [0], 3)
        compute_surgery_ch(pd, [0], 3)
        self.assertIs(pd.lch_dga, dga)
        with_handle = handle_plat(4, [], [2])
        compute_symplectic_homology(with_handle, [0], 5)
        self.assertEqual(with_handle.handle_max_degree, 1)
        self.assertIsNone(with_handle.lch_dga)


class TestOneHandles(unittest.TestCase):

    def test_rotation_number_with_handles(self):
        """The cusp count equals -1/2 the Maslov mismatch, which is what the grading needs."""
        for n, crossings, handles in [(3, [1], [1]), (1, [], [1]), (3, [], [1]), (4, [], [2]),
                                      (5, [2, 1, 3, 0, 2, 3, 1], [3]), (8, [3, 5, 2, 6], [4, 2])]:
            pd = handle_plat(n, crossings, handles)
            pd.set_lch(lazy_augs=True, lazy_bilin=True, coeff_mod=0)
            for k, knot in enumerate(pd.knots):
                self.assertIsNone(knot['rot'])
                self.assertEqual(-2 * pd.rotation_number_with_handles(k), knot['maslov_mismatch'])

    def test_handle_generators(self):
        dga = QuiverDGA.from_plat_diagram(handle_plat(4, [], [2]), handle_levels=3)
        names = {g.name for g in dga.generators}
        self.assertIn('C0_0_1_0', names)
        self.assertIn('C3_1_1_0', names)
        self.assertNotIn('C4_0_0_0', names)
        self.assertEqual(sum(1 for name in names if name.startswith('C')), 1 + 3 * 4)
        weights = dict(zip((g.name for g in dga.generators), HochschildComplex(dga).weights, strict=True))
        for p in range(1, 4):
            for i in (0, 1):
                for j in (0, 1):
                    self.assertGreaterEqual(weights[f'C{p}_{i}_{j}_0'], 2 * p - 1)

    def test_cancelling_handle(self):
        """One strand through one handle: X is B^4, so SH = 0. dim H_j(F_9) is not 0 near the cap (7 and 8 in
        degrees 9 and 10), while every persistent rank is."""
        result = compute_symplectic_homology(handle_plat(1, [], [1]), range(-1, 12), 9, window=3,
                                             certificate_weight=0)
        self.assertEqual(result.handle_levels, 7)
        self.assertEqual(set(result.h.values()), {0})
        self.assertEqual((result.h_ranks[9][0], result.h_ranks[10][0]), (7, 8))

    def test_unknot_with_cancelling_pair(self):
        """A standard unknot beside a cancelling handle pair: X = T*S^2, in both handle models."""
        for model in ('truncation', 'etgu-lekili'):
            result = compute_symplectic_homology(handle_plat(3, [], [1]), range(-1, 8), 8, window=4,
                                                 handle_model=model)
            self.assertEqual(result.h, {-1: 0, 0: 1, 1: 1, 2: 1, 3: 1, 4: 1, 5: 1, 6: 1, 7: 1}, model)
            self.assertEqual(result.handle_levels, 7 if model == 'truncation' else 1)

    def test_refusals(self):
        with self.assertRaisesRegex(InvalidDGA, 'compute_symplectic_homology'):
            compute_surgery_ch(handle_plat(3, [], [1]), range(3), 5)
        with self.assertRaisesRegex(InvalidDGA, 'rot = -1'):
            compute_symplectic_homology(handle_plat(3, [1], [1]), range(3), 5)
        with self.assertRaises(ValueError):
            compute_symplectic_homology(handle_plat(3, [], [1]), range(3), 5, handle_model='other')

    def test_acyclic_is_proven(self):
        """One component that passes twice through a 1-handle: d(c^1_00 - {1} c^1_10) = 1, so SH = 0. Without the
        certificates two ranks look stable at 1."""
        def pd():
            return handle_plat(2, [0], [2])
        plain = compute_symplectic_homology(pd(), range(2), 8, window=2, certificate_weight=0)
        self.assertEqual((plain.h, plain.h_stable, plain.acyclic), ({0: 1, 1: 1}, {0: True, 1: True}, ()))
        for model in ('truncation', 'etgu-lekili', 'laurent'):
            result = compute_symplectic_homology(pd(), range(-1, 5), 8, window=2, handle_model=model)
            self.assertEqual(set(result.h.values()), {0}, model)
            self.assertEqual(len(result.acyclic), 1)
            self.assertEqual(result.removed, result.acyclic)
            self.assertIn('proven', result.table())
            self.assertEqual(len(result.to_dict()['acyclic']), 1)
        # Also with window = 0, which otherwise gives dim H_j(F_8)
        self.assertEqual(compute_symplectic_homology(pd(), range(2), 8).h, {0: 0, 1: 0})
        truncated = compute_symplectic_homology(pd(), range(2), 8, certificate_weight=0)
        self.assertGreater(min(truncated.h.values()), 0)
        certificate = compute_symplectic_homology(pd(), [0], 8).acyclic[0]
        dga = QuiverDGA.from_plat_diagram(pd(), handle_levels=1)
        self.assertTrue(check_certificate(dga, certificate))

    def test_zero_needs_every_component(self):
        """A chord with d(e) = 1 on one component and an unknot on the other: only one empty loop is a boundary, and
        the ranks are the unknot's."""
        dga = QuiverDGA.from_terms([('e', 1, 0, 0), ('a', 1, 1, 1)], {'e': [(1, ())]})
        self.assertEqual(acyclicity_certificate(dga, 4)[1], None)
        result = compute_symplectic_homology(dga, range(3), 6, window=2, certificate_weight=0)
        self.assertEqual((result.acyclic, result.removed), ((), ()))
        self.assertEqual(result.h, {0: 1, 1: 1, 2: 1})

def sublink_plat(pd, removed):
    """The plat of the components of pd (in R^3) outside `removed`: their strands and the crossings between them."""
    labels = [pd.get_line_segment_by_left_xy(x=1, y=y).knot_label for y in range(pd.n_strands)]
    crossings = []
    for c in pd.front_crossings:
        if labels[c] not in removed and labels[c + 1] not in removed:
            crossings.append(sum(label not in removed for label in labels[:c]))
        labels[c], labels[c + 1] = labels[c + 1], labels[c]
    return ll.PlatDiagram(n_strands=sum(label not in removed for label in labels), front_crossings=crossings)


class TestStability(unittest.TestCase):

    def test_window_as_large_as_the_cap(self):
        """No words are left one window lower, so nothing is called stable. The unknot has rank 1 in degrees 3 to 5."""
        unknot = QuiverDGA.from_terms(*EXAMPLES['unknot'])
        for cap, window in ((1, 8), (4, 4)):
            for result in (compute_symplectic_homology(unknot, range(3, 6), cap, window=window),
                           compute_surgery_ch(unknot, range(3, 6), cap, window=window)):
                self.assertFalse(any(result.h_stable.values()))
                self.assertIn('stability was not checked', result.table())
                self.assertNotIn('yes', result.table())
        self.assertTrue(all(compute_symplectic_homology(unknot, range(3), 5, window=4).h_stable.values()))

    def test_unknown_handle_model(self):
        """It is refused also without 1-handles."""
        with self.assertRaisesRegex(ValueError, "unknown handle_model 'other'"):
            compute_symplectic_homology(handle_plat(2, [], []), range(2), 4, handle_model='other')


class TestRemovedComponents(unittest.TestCase):
    """Components whose empty loop is a boundary are removed before the ranks are computed."""

    def test_ranks_settle(self):
        """One component passes twice through a 1-handle and has a certificate, the other is an unknot, so SH has rank
        1 in every degree j >= 0. With both components, the ranks in degrees 0 and 1 look stable at 2."""
        def pd():
            return handle_plat(4, [0], [2])
        whole = compute_symplectic_homology(pd(), range(5), 8, window=2, certificate_weight=0)
        self.assertEqual([(whole.h[j], whole.h_stable[j]) for j in (0, 1)], [(2, True), (2, True)])
        for model in ('truncation', 'etgu-lekili', 'laurent'):
            with self.subTest(model=model):
                result = compute_symplectic_homology(pd(), range(-1, 5), 8, window=2, handle_model=model)
                self.assertEqual(result.h, {-1: 0, 0: 1, 1: 1, 2: 1, 3: 1, 4: 1})
                self.assertTrue(all(result.h_stable.values()))
                self.assertEqual([c.component for c in result.removed], [0])
                self.assertEqual(result.acyclic, ())
                self.assertIn('removed component 0', result.table())
                self.assertEqual([c['component'] for c in result.to_dict()['removed']], [0])

    def test_sublink_drawn_as_its_own_plat(self):
        """In R^3 the DGA without a component is the DGA of the sublink, so the ranks at every cap are those of the
        sublink's own plat. All but the last example have mixed chords at the removed component."""
        for n_strands, crossings, removed in (
            (4, [0, 1, 1, 0], [0]),
            (4, [0, 0, 1, 1], [0]),
            (4, [2, 1, 1, 2], [1]),
            (6, [1, 1, 0, 0], [0]),
            (6, [2, 2, 1, 1], [1]),
            (6, [0, 0, 3, 3], [0]),
        ):
            with self.subTest(n_strands=n_strands, crossings=crossings):
                pd = ll.PlatDiagram(n_strands=n_strands, front_crossings=crossings)
                result = compute_symplectic_homology(pd, range(-1, 5), 6, window=2)
                self.assertEqual([c.component for c in result.removed], removed)
                own = compute_symplectic_homology(sublink_plat(pd, removed), range(-1, 5), 6, window=2,
                                                  certificate_weight=0)
                self.assertEqual(result.h_ranks, own.h_ranks)
                self.assertGreater(sum(result.h.values()), 0)

    def test_only_certified_components_are_removed(self):
        """Without certificates nothing is removed, and every removed component has one that check_certificate accepts
        in the DGA it was removed from."""
        for name in ('unknot', 'trefoil', 'hopf'):
            result = compute_symplectic_homology(QuiverDGA.from_terms(*EXAMPLES[name]), range(3), 5)
            self.assertEqual(result.removed, (), name)
        # Here only component 0 has one, at weight 3, or at weight 1 in the smaller DGA that cancel() gives
        pd = handle_plat(4, [0], [2])
        dga = QuiverDGA.from_plat_diagram(pd, handle_levels=1)
        self.assertIsNone(acyclicity_certificate(dga, 2)[0])
        self.assertEqual(compute_symplectic_homology(pd, range(3), 4, certificate_weight=0).removed, ())
        for weight in (1, 3):
            result = compute_symplectic_homology(pd, range(3), 4, certificate_weight=weight)
            self.assertEqual([c.component for c in result.removed], [0])
            self.assertTrue(check_certificate(dga, result.removed[0]))
        # A certificate for one component is refused for another, and so is an x with another boundary
        certificate = result.removed[0]
        for wrong in (replace(certificate, component=1), replace(certificate, x=certificate.x[:1]),
                      replace(certificate, x=()), replace(certificate, x=((1, ('{3}',)),), component=1)):
            with self.assertRaisesRegex(ValueError, 'not an acyclicity certificate'):
                remove_components(dga, [wrong])

    def test_certificate_after_cancelling(self):
        """The certificate {4} of the smaller DGA (d {4} = 1) proves SH = 0, with and without simplify. In the DGA
        itself it has weight 6, where there are too many words to look at. Without it the rank in degree 2 is 1 and
        stable."""
        pd = handle_plat(5, [2, 0, 3, 1, 2], [3])
        for simplify in (False, True):
            wrong = compute_symplectic_homology(pd, range(5), 8, window=2, simplify=True, certificate_weight=0)
            self.assertEqual((wrong.h[2], wrong.h_stable[2]), (1, True))
            for model in ('truncation', 'etgu-lekili', 'laurent'):
                result = compute_symplectic_homology(pd, range(5), 8, window=2, simplify=simplify, handle_model=model)
                self.assertEqual((set(result.h.values()), len(result.acyclic)), ({0}, 1), model)
                dga = QuiverDGA.from_plat_diagram(pd, handle_levels=1)
                self.assertTrue(check_certificate(dga, result.acyclic[0]), model)

    def test_search_that_stops_early(self):
        """The result says where the search for a certificate stopped, and warns when a stable rank is not 0."""
        stopped = compute_symplectic_homology(handle_plat(3, [0, 0], [3]), range(3), 6, window=2,
                                              handle_model='etgu-lekili')
        self.assertTrue(any(stopped.h[j] and stopped.h_stable[j] for j in range(3)))
        self.assertEqual((stopped.search_stopped, stopped.to_dict()['search_stopped']), ((0, 1, 2), [0, 1, 2]))
        self.assertIn('the search for an acyclicity certificate at components 0, 1, 2 stopped early', stopped.table())
        finished = compute_symplectic_homology(QuiverDGA.from_terms(*EXAMPLES['hopf']), range(3), 8, window=2)
        self.assertEqual((finished.search_stopped, finished.warnings), ((), ()))

    def test_stopped_search_matters_for_stable_ranks_only(self):
        """The warning about the stopped search is for a stable rank that is not 0, as in degree 0 at cap 4. The rank
        in degree 1 is not stable there, and the rank in degree 2 is 0."""
        for degree, rank, stable in ((0, 3, True), (1, 1, False), (2, 0, True)):
            result = compute_symplectic_homology(handle_plat(3, [0, 0], [3]), [degree], 4, window=2,
                                                 handle_model='etgu-lekili')
            with self.subTest(degree=degree):
                self.assertEqual((result.h[degree], result.h_stable[degree], result.search_stopped),
                                 (rank, stable, (0, 1, 2)))
                self.assertEqual(any('stopped early' in w for w in result.warnings), degree == 0)

    def test_stopped_search_after_a_removal(self):
        """Component 1 has a certificate and is removed. The search stops early on the others, which are components 0
        and 1 of the DGA that is left. The result still numbers them as in the input, 0 and 2."""
        dga = QuiverDGA.from_terms(
            [('e', 1, 1, 1), ('a', 1, 0, 0), ('b', 0, 0, 0), ('c', 1, 2, 2), ('f', 0, 2, 2)], {'e': [(1, ())]})
        with mock.patch.object(assemble, 'CERTIFICATE_MAX_WORDS', 3):
            result = compute_symplectic_homology(dga, range(2), 3, window=1)
        self.assertEqual([c.component for c in result.removed], [1])
        self.assertEqual((result.search_stopped, result.to_dict()['search_stopped']), ((0, 2), [0, 2]))

    def test_second_round(self):
        """d(b) = 1 + y x, where x and y join the components and d(e) = 1 on component 0. Component 1 has the
        certificate b - y e x, of weight 5, and after component 0 is removed the lighter b."""
        dga = QuiverDGA.from_terms([('e', 1, 0, 0), ('x', 0, 0, 1), ('y', 0, 1, 0), ('b', 1, 1, 1)],
                                   {'e': [(1, ())], 'b': [(1, ()), (1, ('y', 'x'))]})
        self.assertIsNone(acyclicity_certificate(dga, 2)[1])
        rest = remove_components(dga, [acyclicity_certificate(dga, 2)[0]])
        self.assertEqual((rest.n_components, [g.name for g in rest.generators], rest.differential),
                         (1, ['b'], (((1, ()),),)))
        result = compute_symplectic_homology(dga, range(3), 6, certificate_weight=2)
        self.assertEqual([c.component for c in result.removed], [0, 1])
        self.assertEqual((result.acyclic, set(result.h.values())), (result.removed, {0}))

    def test_laurent_classes_only_warn(self):
        """With a loop class or a conjugacy class nothing is removed, and a warning names the certified component: the
        second one, a stabilized unknot below a knot through the handle."""
        def pd():
            return handle_plat(6, [1, 0, 2, 1, 4, 4], [2])
        everything = compute_symplectic_homology(pd(), range(2), 2, window=1, handle_model='laurent')
        self.assertEqual([c.component for c in everything.removed], [1])
        for option in ({'loop_class': (0,)}, {'conjugacy_class': '1'}):
            with self.subTest(option=option):
                result = compute_symplectic_homology(pd(), range(2), 2, window=1, handle_model='laurent', **option)
                self.assertEqual(result.removed, ())
                self.assertIn('component 1 could be removed', result.warnings[0])
                plain = compute_symplectic_homology(pd(), range(2), 2, window=1, handle_model='laurent',
                                                    certificate_weight=0, **option)
                self.assertEqual((result.h, result.warnings[1:]), (plain.h, plain.warnings))


if __name__ == '__main__':
    unittest.main()
