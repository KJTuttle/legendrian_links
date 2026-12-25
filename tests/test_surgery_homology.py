"""Homology of the cyclic complex against the numbers of an earlier prototype and known answers."""
import json
import logging
import unittest

import pytest

import legendrian_links as ll
from legendrian_links.surgery import QuiverDGA, ch_b4_rank, compute_surgery_ch
from legendrian_links.surgery.assemble import ch_bounds
from legendrian_links.surgery.cyclic_complex import CyclicComplex
from legendrian_links.surgery.necklace import necklace_series
from legendrian_links.surgery.sparse_rank import persistence_rank
from surgery_examples import PLATS, TREFOIL
from test_surgery_dga import converted


def ranks(name, degrees, caps, window):
    """{(degree, cap): rank of H_k(F_cap) -> H_k(F_cap+window)}."""
    cx = CyclicComplex(converted(name)[1])
    return {(k, cap): persistence_rank(cx, k, cap, cap + window).value for k in degrees for cap in caps}


class TestPrototypeNumbers(unittest.TestCase):
    """The persistence ranks recorded by an earlier prototype of this code, at the same caps and windows."""

    def test_unknot_tb_minus_1(self):
        """n = 4, crossings [1]: Q in degree 1, and in degree 3 once the cap reaches 6 (window 3)."""
        got = ranks('unknot_n4', range(6), (5, 6), 3)
        expected = {(k, cap): 0 for k in range(6) for cap in (5, 6)}
        expected.update({(1, 5): 1, (1, 6): 1, (3, 6): 1})
        self.assertEqual(got, expected)

    def test_unknot_tb_minus_5(self):
        got = ranks('unknot_tb-5', range(5), (5,), 3)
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


def plat(name):
    logging.disable(logging.CRITICAL)
    n, crossings = PLATS[name]
    return ll.PlatDiagram(n_strands=n, front_crossings=crossings)


class TestComputeSurgeryCH(unittest.TestCase):

    def test_ch_b4_and_bounds(self):
        self.assertEqual([ch_b4_rank(k) for k in range(-1, 9)], [0, 0, 0, 0, 1, 0, 1, 0, 1, 0])
        c = {k: ch_b4_rank(k) for k in range(6)}
        self.assertEqual(ch_bounds(2, {1: 0, 2: 1}, c), (0, 1))     # delta_3 may kill the degree-2 class
        self.assertEqual(ch_bounds(3, {2: 1, 3: 0}, c), (0, 1))     # or the degree-3 class of CH(B^4)
        self.assertEqual(ch_bounds(3, {2: 0, 3: 1}, c), (2, 2))     # nothing for delta to hit

    def test_unknot_gives_ch_of_t_star_s2(self):
        """Surgery on the tb = -1 unknot gives T*S^2: Q in degree 1 and Q^2 in degrees 3, 5, 7, exactly. At cap 10 the
        degree-7 class (weight 7) is already present one window lower, so every degree is marked stable."""
        result = compute_surgery_ch(plat('unknot'), degrees=range(8), max_weight=10, window=2)
        self.assertEqual({k: result.ch_bounds[k] for k in range(8)},
                         {0: (0, 0), 1: (1, 1), 2: (0, 0), 3: (2, 2), 4: (0, 0), 5: (2, 2), 6: (0, 0), 7: (2, 2)})
        self.assertTrue(all(result.h_stable[k] for k in range(8)))
        self.assertTrue(all(result.exact(k) for k in range(8)))
        self.assertEqual(result.necklace, {k: k % 2 for k in range(8)})

    def test_unknot_n4(self):
        """The other tb = -1 unknot diagram gives the same answer once the cap reaches degree 3."""
        result = compute_surgery_ch(plat('unknot_n4'), degrees=range(4), max_weight=6, window=3)
        self.assertEqual([result.ch_bounds[k] for k in range(4)], [(0, 0), (1, 1), (0, 0), (2, 2)])

    def test_computes_h_of_k_minus_1(self):
        result = compute_surgery_ch(plat('hopf'), degrees=[3], max_weight=6, window=1)
        self.assertEqual(sorted(result.h), [2, 3])
        self.assertIn(2, result.h_stable)
        self.assertEqual(list(result.ch_bounds), [3])

    def test_unstable_degrees_are_marked(self):
        """The trefoil's degree-1 homology keeps growing with the cap, so it is marked unstable."""
        result = compute_surgery_ch(plat('trefoil'), degrees=range(5), max_weight=8, window=2)
        self.assertFalse(result.h_stable[1])
        self.assertTrue(any('degrees 0, 1' in w for w in result.warnings))
        self.assertIn('no', result.table())
        json.dumps(result.to_dict())

    def test_bad_arguments_raise(self):
        """No degrees, a cap below 1 or a negative window is refused before any computation."""
        dga = QuiverDGA.from_terms(*TREFOIL)
        for kwargs in ({'degrees': [], 'max_weight': 4}, {'degrees': [1], 'max_weight': 0},
                       {'degrees': [1], 'max_weight': 4, 'window': -1}):
            with self.assertRaises(ValueError, msg=kwargs):
                compute_surgery_ch(dga, **kwargs)

    def test_window_zero(self):
        """With window = 0, h_k is dim H_k(F_W), no degree is marked stable, and the table says so."""
        result = compute_surgery_ch(plat('unknot'), degrees=range(4), max_weight=6)
        self.assertEqual([result.h[k] for k in range(4)], [0, 1, 0, 1])
        self.assertFalse(any(result.h_stable.values()))
        self.assertTrue(all(result.h_ranks[k][1] is None for k in result.h_ranks))
        self.assertIn('window = 0: stability was not checked.', result.warnings)
        self.assertIn('   -', result.table())

    def test_to_dict_round_trips_through_json(self):
        """to_dict has only JSON types, with string keys, and keeps every number."""
        result = compute_surgery_ch(plat('hopf'), degrees=range(3), max_weight=5, window=1)
        data = json.loads(json.dumps(result.to_dict()))
        self.assertEqual(data['degrees'], [0, 1, 2])
        self.assertEqual({int(k): v for k, v in data['h'].items()}, result.h)
        self.assertEqual({int(k): tuple(v) for k, v in data['ch_bounds'].items()}, result.ch_bounds)
        self.assertEqual(data['weights'], result.weights)
        self.assertEqual(data['warnings'], list(result.warnings))

    def test_certified_below_the_column_limit_only(self):
        """Ranks are certified over Q when the matrices are small, and reported as modulo primes otherwise."""
        small = compute_surgery_ch(plat('trefoil'), degrees=[1], max_weight=6, window=1)
        self.assertTrue(all(small.certified.values()))
        large = compute_surgery_ch(plat('trefoil'), degrees=[1], max_weight=6, window=1, certify_below=0)
        self.assertFalse(all(large.certified.values()))
        self.assertEqual(large.h, small.h)
        self.assertTrue(any('not certified over Q' in w for w in large.warnings))

    def test_certified_degrees_by_matrix_size(self):
        """Degree k is certified exactly when d_k up to the cap and d_(k+1) up to cap + window are zero or have at most
        certify_below columns. The limits tried include every size that occurs."""
        for name, cap, window in (('hopf', 4, 2), ('trefoil', 4, 1)):
            dga = converted(name)[1]
            cx = CyclicComplex(dga)

            def columns(k, weight):
                basis = cx.basis(k, weight)
                return len(basis) if any(cx.boundary(w) for w in basis) else 0

            needed = {k: max(columns(k, cap), columns(k + 1, cap + window)) for k in range(-1, 4)}
            for limit in sorted({size + e for size in needed.values() for e in (-1, 0)} - {-1}):
                result = compute_surgery_ch(dga, range(4), cap, window=window, certify_below=limit)
                with self.subTest(name, limit=limit):
                    self.assertEqual(result.certified, {k: size <= limit for k, size in needed.items()})

    def test_warnings_name_the_degree_below(self):
        """The bounds in degree k use h_(k-1), so the warnings name k - 1 also when only degree k was asked for."""
        def warnings(degree, certify_below):
            return ' '.join(compute_surgery_ch(converted('trefoil')[1], [degree], 4, window=1,
                                               certify_below=certify_below).warnings)
        self.assertIn('(weight 3 to 4) in degrees 0;', warnings(1, 2000))
        self.assertNotIn('certified', warnings(1, 2000))
        self.assertIn('ranks in degrees 1 are modulo', warnings(2, 1))

    def test_degrees_below_zero(self):
        """One chord of degree -1 and d = 0: the words of odd length are left, in degrees -1 and -3 up to weight 4."""
        result = compute_surgery_ch(QuiverDGA.from_terms([('a', -1, 0, 0)], {}), [-3, -1], 4, window=1)
        self.assertEqual(result.h, {-4: 0, -3: 1, -2: 0, -1: 1})

    def test_hand_trefoil_agrees_with_plat_trefoil(self):
        """Etnyre-Ng's trefoil and the plat trefoil differ by x -> -x on the degree-0 chords, an isomorphism."""
        a = compute_surgery_ch(QuiverDGA.from_terms(*TREFOIL), degrees=range(4), max_weight=8, window=2)
        b = compute_surgery_ch(plat('trefoil'), degrees=range(4), max_weight=8, window=2)
        self.assertEqual((a.h, a.h_ranks, a.ch_bounds), (b.h, b.h_ranks, b.ch_bounds))

    @pytest.mark.slow
    def test_trefoil_interval_in_degrees_2_and_3(self):
        """At cap 12 the trefoil has a degree-2 class, so delta_3 may be nonzero and CH_2, CH_3 are each known to
        within 1 (about 10 seconds)."""
        result = compute_surgery_ch(plat('trefoil'), degrees=[2, 3], max_weight=12, window=3)
        self.assertEqual(result.h[2], 1)
        self.assertEqual(result.h[3], 0)
        self.assertEqual(result.ch_bounds, {2: (0, 1), 3: (0, 1)})


def isotopic_plats(n_strands, front_crossings, kinks=True):
    """Plats of the same Legendrian: a front Reidemeister I kink at either end (as in test_lch_invariants.py), the
    reversed orientation and reverse_front=True."""
    base = {'lazy_disks': False, 'lazy_lch': True, 'lazy_rsft': True}
    variants = {
        'reversed': ll.PlatDiagram(n_strands=n_strands, front_crossings=front_crossings, orientation_flips=[True],
                                   **base),
        'front reversed': ll.PlatDiagram(n_strands=n_strands, front_crossings=front_crossings, reverse_front=True,
                                        **base),
    }
    if kinks:
        variants['kink at start'] = ll.PlatDiagram(n_strands=n_strands + 2,
                                                   front_crossings=[n_strands - 1] + front_crossings, **base)
        variants['kink at end'] = ll.PlatDiagram(n_strands=n_strands + 2,
                                                 front_crossings=front_crossings + [n_strands - 1], **base)
    return variants


class TestInvariance(unittest.TestCase):
    """Plats of the same Legendrian give the same h_k in every degree that both mark stable. Action weights differ
    between diagrams, so ranks that are not stable are not compared."""

    def check(self, name, cap, kinks=True):
        n, crossings = PLATS[name]
        degrees = range(5)
        reference = compute_surgery_ch(plat(name), degrees=degrees, max_weight=cap, window=2)
        for label, pd in isotopic_plats(n, list(crossings), kinks).items():
            result = compute_surgery_ch(pd, degrees=degrees, max_weight=cap, window=2)
            both = [k for k in degrees if reference.h_stable[k] and result.h_stable[k]]
            self.assertTrue(both, (name, label))
            self.assertEqual({k: result.h[k] for k in both}, {k: reference.h[k] for k in both}, (name, label))

    def test_unknot(self):
        self.check('unknot', 6)

    def test_figure_eight(self):
        self.check('figure_eight', 6)

    def test_trefoil(self):
        self.check('trefoil', 8, kinks=False)

    @pytest.mark.slow
    def test_trefoil_kinked(self):
        """The kinked trefoils have six strands and take about 12 seconds each at cap 8."""
        self.check('trefoil', 8)


if __name__ == '__main__':
    unittest.main()
