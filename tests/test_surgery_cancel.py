"""Cancelling pairs of generators (surgery/cancel.py), the acyclicity certificate and growth estimates."""
import random
import unittest
from dataclasses import replace
from fractions import Fraction

import legendrian_links as ll
from legendrian_links.surgery import (
    InvalidDGA,
    NotActionDecreasing,
    QuiverDGA,
    acyclicity_certificate,
    cancel,
    carry_weights,
    check_certificate,
    compute_surgery_ch,
    compute_symplectic_homology,
    fit_growth,
    growth_profile,
    lift_certificate,
)
from legendrian_links.surgery.cyclic_complex import CyclicComplex
from legendrian_links.surgery.sparse_rank import FilteredRanks, persistence_rank
from surgery_examples import EXAMPLES, HOPF, TREFOIL, UNKNOT
from test_surgery_dga import by_name, converted


def hopf_stabilized(extra=()):
    """The Hopf DGA with a cancelling pair added by a tame change of variables: start from the stabilization
    d e = f, d f = 0 and substitute f -> f + x y p. Then d e = f + x y p and d f = x y x y. `extra` adds
    'g' (d g = d e, a closed loop g once (e, f) is cancelled) and 'r' (d r = (f + x y p)^2, the image of d r = f f)."""
    gens, diff = HOPF
    gens = list(gens) + [('f', 1, 0, 0), ('e', 2, 0, 0)]
    diff = dict(diff)
    diff['f'] = [(1, ('x', 'y', 'x', 'y'))]
    diff['e'] = [(1, ('f',)), (1, ('x', 'y', 'p'))]
    if 'g' in extra:
        gens.append(('g', 2, 0, 0))
        diff['g'] = [(1, ('f',)), (1, ('x', 'y', 'p'))]
    if 'r' in extra:
        gens.append(('r', 3, 0, 0))
        diff['r'] = [(1, ('f', 'f')), (1, ('f', 'x', 'y', 'p')), (1, ('x', 'y', 'p', 'f')),
                     (1, ('x', 'y', 'p', 'x', 'y', 'p'))]
    return QuiverDGA.from_terms(gens, diff)


def persistence_profile(dga, weights, degrees, cap, big_cap):
    ranks = FilteredRanks(CyclicComplex(dga, weights))
    return [ranks.persistence(k, cap, big_cap).value for k in degrees]


class TestCancelHandExamples(unittest.TestCase):

    def test_hopf_stabilized_gives_hopf(self):
        result = cancel(hopf_stabilized())
        self.assertEqual([(p.a, p.b, p.sign) for p in result.pairs], [('e', 'f', 1)])
        self.assertEqual(result.pairs[0].substitution, ((-1, ('x', 'y', 'p')),))
        self.assertEqual(result.dga, QuiverDGA.from_terms(*HOPF))
        self.assertTrue(result.weights_kept)
        self.assertEqual(result.weights, (1, 1, 3, 3))

    def test_extra_closed_loop(self):
        """g has d g = f + x y p, which becomes 0 after f -> -x y p; its weight 6 is kept."""
        result = cancel(hopf_stabilized(extra=('g',)))
        self.assertEqual(by_name(result.dga)['g'], {})
        self.assertEqual(result.weights_by_name['g'], 6)

    def test_substitution_inside_other_differentials(self):
        """d r = (f + x y p)^2 becomes 0, so the result is the Hopf DGA plus a closed generator r."""
        result = cancel(hopf_stabilized(extra=('r',)))
        expected = by_name(QuiverDGA.from_terms(*HOPF))
        expected['r'] = {}
        self.assertEqual(by_name(result.dga), expected)

    def test_constant_term(self):
        """d a = b, d c = 1 + b: cancelling (a, b) leaves d c = 1."""
        dga = QuiverDGA.from_terms([('a', 1, 0, 0), ('b', 0, 0, 0), ('c', 1, 0, 0)],
                                   {'a': [(1, ('b',))], 'c': [(1, ()), (1, ('b',))]})
        result = cancel(dga)
        self.assertEqual([(p.a, p.b) for p in result.pairs], [('a', 'b')])
        self.assertEqual(by_name(result.dga), {'c': {(): 1}})

    def test_negative_sign(self):
        """d a = -b + u v: then b -> u v."""
        dga = QuiverDGA.from_terms([('u', 0, 0, 0), ('v', 0, 0, 0), ('b', 0, 0, 0), ('a', 1, 0, 0),
                                    ('c', 1, 0, 0)],
                                   {'a': [(-1, ('b',)), (1, ('u', 'v'))], 'c': [(1, ('b',)), (-1, ('u', 'v'))]})
        result = cancel(dga)
        self.assertEqual(result.pairs[0].substitution, ((1, ('u', 'v')),))
        self.assertEqual(by_name(result.dga), {'u': {}, 'v': {}, 'c': {}})

    def test_nothing_cancels_in_minimal_examples(self):
        """The unknot, trefoil and Hopf DGAs have no cancellable pair (for the trefoil, a3 and a5 occur linearly in
        d a1 but also inside a5 a4 a3)."""
        for name, (gens, diff) in EXAMPLES.items():
            with self.subTest(name):
                dga = QuiverDGA.from_terms(gens, diff)
                result = cancel(dga)
                self.assertEqual(result.pairs, ())
                self.assertEqual(result.dga, dga)

    def test_coefficient_two_is_skipped(self):
        dga = QuiverDGA.from_terms([('b', 0, 0, 0), ('a', 1, 0, 0)], {'a': [(2, ('b',))]})
        self.assertEqual(cancel(dga).pairs, ())

    def test_max_pairs(self):
        dga = QuiverDGA.from_terms([('b', 0, 0, 0), ('a', 1, 0, 0), ('d', 0, 0, 0), ('c', 1, 0, 0)],
                                   {'a': [(1, ('b',))], 'c': [(1, ('d',))]})
        self.assertEqual(len(cancel(dga).pairs), 2)
        self.assertEqual(len(cancel(dga, max_pairs=1).pairs), 1)

    def test_cyclic_ranks_unchanged(self):
        """LH^cyc persistence ranks agree before and after cancelling, at several caps, with carried weights."""
        degrees = range(-1, 7)
        for extra in ((), ('g',), ('r',)):
            dga = hopf_stabilized(extra)
            result = cancel(dga)
            for cap, big in ((8, 14), (10, 16), (12, 20)):
                with self.subTest(extra=extra, cap=cap):
                    self.assertEqual(persistence_profile(dga, None, degrees, cap, big),
                                     persistence_profile(result.dga, result.weights, degrees, cap, big))

    def test_simplify_option(self):
        dga = hopf_stabilized(extra=('r',))
        plain = compute_surgery_ch(dga, range(6), 12, window=4)
        simple = compute_surgery_ch(dga, range(6), 12, window=4, simplify=True)
        self.assertEqual(simple.cancelled, (('e', 'f'),))
        self.assertEqual(plain.h, simple.h)
        self.assertEqual(plain.ch_bounds, simple.ch_bounds)
        self.assertLess(sum(simple.word_counts.values()), sum(plain.word_counts.values()))
        self.assertEqual(simple.to_dict()['cancelled'], [['e', 'f']])


class TestPairsThatLeaveNoWeights(unittest.TestCase):
    """cancel() leaves a pair in place when the DGA without it has no action weights."""

    def test_by_hand(self):
        """d y = b p, d x = b p q, d a = b + x - y q. Cancelling (a, b) would give d y = -x p + y q p, with y in its own
        differential. So (a, x) is cancelled, with x -> -b + y q."""
        dga = QuiverDGA.from_terms(
            [('p', 0, 0, 1), ('q', -1, 1, 0), ('b', 1, 0, 0), ('y', 2, 0, 1), ('x', 1, 0, 0), ('a', 2, 0, 0)],
            {'y': [(1, ('b', 'p'))], 'x': [(1, ('b', 'p', 'q'))],
             'a': [(1, ('b',)), (1, ('x',)), (-1, ('y', 'q'))]}, n_components=2)
        result = cancel(dga)
        self.assertEqual([(p.a, p.b, p.sign) for p in result.pairs], [('a', 'x', 1)])
        self.assertEqual({w: c for c, w in result.pairs[0].substitution}, {('b',): -1, ('y', 'q'): 1})
        self.assertEqual(by_name(result.dga), {'p': {}, 'q': {}, 'b': {}, 'y': {('b', 'p'): 1}})
        self.assertEqual((result.weights, result.weights_kept), ((1, 1, 1, 3), True))

    def test_plat_in_r3(self):
        """A diagram without 1-handles where the first choice of a pair leaves no weights."""
        pd = ll.PlatDiagram(4, [1, 0, 0, 1, 1, 2, 1])
        result = cancel(QuiverDGA.from_plat_diagram(pd))
        self.assertEqual([(p.a, p.b) for p in result.pairs], [('{8}', '{6}'), ('{2}', '{1}'), ('{4}', '{3}')])
        self.assertEqual(result.weights_by_name, {'{5}': 1, '{7}': 4, '{9}': 1})
        for simplify in (False, True):
            ranks = compute_surgery_ch(pd, range(1, 4), 5, window=1, simplify=simplify)
            self.assertEqual(ranks.h, {0: 0, 1: 1, 2: 0, 3: 1})
            self.assertTrue(all(ranks.h_stable.values()))

    def test_plat_with_a_handle(self):
        ranks = compute_symplectic_homology(
            ll.PlatDiagram(3, [0, 0, 0, 1], num_strands_per_handle=[3]), range(3), 4, window=2, simplify=True,
            handle_model='etgu-lekili', certificate_weight=0)
        self.assertEqual(ranks.cancelled, (('{1}', 'C0_0_1_0'), ('{7}', 'C0_1_2_0'), ('{6}', 'C0_0_2_0')))

    def test_input_without_weights(self):
        """d a = b x and d b = a y, with |x| = |y| = 0 (d^2 = 0 is not checked here)."""
        dga = QuiverDGA.from_terms([('x', 0, 0, 0), ('y', 0, 0, 0), ('a', 1, 0, 0), ('b', 1, 0, 0)],
                                   {'a': [(1, ('b', 'x'))], 'b': [(1, ('a', 'y'))]}, validate=False)
        with self.assertRaises(NotActionDecreasing):
            cancel(dga, weights=(1, 1, 1, 1))


class TestLiftCertificate(unittest.TestCase):

    def test_by_hand(self):
        """d a = b + u, d c = 1 + b: cancelling (a, b) gives d c = 1 - u, and with d e = u the certificate c + e. In the
        larger DGA d(c + e) = 1 + b + u, so a is taken away."""
        dga = QuiverDGA.from_terms(
            [('b', 0, 0, 0), ('u', 0, 0, 0), ('a', 1, 0, 0), ('c', 1, 0, 0), ('e', 1, 0, 0)],
            {'a': [(1, ('b',)), (1, ('u',))], 'c': [(1, ()), (1, ('b',))], 'e': [(1, ('u',))]})
        cancellation = cancel(dga, max_pairs=1)
        self.assertEqual([(p.a, p.b) for p in cancellation.pairs], [('a', 'b')])
        small = acyclicity_certificate(cancellation.dga, 2)[0]
        self.assertEqual({word: c for c, word in small.x}, {('c',): 1, ('e',): 1})
        self.assertFalse(check_certificate(dga, small))
        lifted = lift_certificate(dga, cancellation, small)
        self.assertEqual({word: c for c, word in lifted.x}, {('a',): -1, ('c',): 1, ('e',): 1})
        self.assertTrue(check_certificate(dga, lifted))
        with self.assertRaisesRegex(ValueError, 'not a certificate'):
            lift_certificate(dga, cancellation, replace(small, x=small.x[:1]))

    def test_random_plats(self):
        """Every certificate of the smaller DGA lifts, also where the DGA itself shows none at the same weights."""
        rng = random.Random(2026)
        lifted = only_smaller = longest = 0
        while lifted < 150:
            handle = rng.choice([1, 2, 3])
            n = handle + rng.choice([0, 2])
            if n < 2:
                continue
            pd = ll.PlatDiagram(n, [rng.randrange(n - 1) for _ in range(rng.randrange(7))],
                                num_strands_per_handle=[handle], lazy_lch=True)
            try:
                dga = QuiverDGA.from_plat_diagram(pd, handle_levels=1)
            except InvalidDGA:      # a component with rotation number != 0
                continue
            cancellation = cancel(dga)
            for i, small in acyclicity_certificate(cancellation.dga, 3, max_words=1000).items():
                if small is not None:
                    certificate = lift_certificate(dga, cancellation, small)
                    self.assertTrue(check_certificate(dga, certificate), pd)
                    lifted += 1
                    longest = max(longest, len(certificate.x))
                    only_smaller += acyclicity_certificate(dga, 3, component=i, max_words=1000)[i] is None
        self.assertGreater(only_smaller, 20)
        self.assertGreater(longest, 5)


class TestCarryWeights(unittest.TestCase):

    def test_kept_and_raised(self):
        dga = QuiverDGA.from_terms(*TREFOIL)
        self.assertEqual(carry_weights(dga, (1, 1, 1, 4, 4)), ((1, 1, 1, 4, 4), True))
        self.assertEqual(carry_weights(dga, (1, 1, 1, 1, 9)), ((1, 1, 1, 4, 9), False))


class TestAcyclicity(unittest.TestCase):

    def test_generator_with_constant_differential(self):
        dga = QuiverDGA.from_terms([('a', 1, 0, 0), ('b', 0, 0, 0), ('c', 1, 0, 0)],
                                   {'a': [(1, ('b',))], 'c': [(1, ()), (1, ('b',))]})
        cert = acyclicity_certificate(dga, 5)[0]
        self.assertIsNotNone(cert)
        self.assertEqual(cert.x, ((Fraction(-1), ('a',)), (Fraction(1), ('c',))))
        self.assertTrue(check_certificate(dga, cert))
        quick = acyclicity_certificate(cancel(dga).dga, 5)[0]
        self.assertEqual(quick.x, ((Fraction(1), ('c',)),))

    def test_rational_solution(self):
        """d c = 2: the certificate is x = c / 2, which needs Q coefficients."""
        dga = QuiverDGA.from_terms([('c', 1, 0, 0)], {'c': [(2, ())]})
        cert = acyclicity_certificate(dga, 3)[0]
        self.assertEqual(cert.x, ((Fraction(1, 2), ('c',)),))
        self.assertTrue(check_certificate(dga, cert))

    def test_minimal_examples_have_none(self):
        for name, (gens, diff) in EXAMPLES.items():
            with self.subTest(name):
                dga = QuiverDGA.from_terms(gens, diff)
                self.assertTrue(all(v is None for v in acyclicity_certificate(dga, 8).values()))


class TestGrowth(unittest.TestCase):

    def test_unknot_is_linear(self):
        """The tb = -1 unknot: LH^cyc has Q in each odd degree, a^k of weight k, so r(W) = W / 2."""
        dga = QuiverDGA.from_terms(*UNKNOT)
        profile = growth_profile(dga, [4, 8, 16, 32], range(65))
        self.assertEqual(profile, {4: 2, 8: 4, 16: 8, 32: 16})
        fit = fit_growth(profile)
        self.assertAlmostEqual(fit.poly_degree, 1.0)
        self.assertEqual(fit.likely(), 'polynomial')

    def test_profile_against_its_definition(self):
        """r(W) sums the ranks of H_k(F_W) -> H_k(F_2W), not dim H_k(F_W): on the trefoil the two differ."""
        dga = QuiverDGA.from_terms(*TREFOIL)
        caps, degrees = [2, 3, 4], range(5)
        cx = CyclicComplex(dga)
        ranks = {cap: sum(persistence_rank(cx, k, cap, 2 * cap).value for k in degrees) for cap in caps}
        whole = {cap: sum(persistence_rank(cx, k, cap, cap).value for k in degrees) for cap in caps}
        self.assertNotEqual(ranks, whole)
        self.assertEqual(growth_profile(dga, caps, degrees), ranks)

    def test_needs_two_points(self):
        with self.assertRaises(ValueError):
            fit_growth({4: 0, 8: 3})

    def test_likely(self):
        for ranks, answer in (
                ({4: 16, 6: 64}, 'undecided'),  # two caps
                ({4: 2, 6: 3}, 'undecided'),
                ({2: 0, 4: 1, 6: 2}, 'undecided'),  # two caps with a nonzero rank
                ({2: 3, 3: 7, 4: 11, 5: 19, 6: 29}, 'undecided'),  # cyclic words in 2 letters at small caps
                ({4: 11, 6: 29, 8: 85, 10: 275}, 'exponential'),  # and at larger ones
                ({2: 4, 4: 16, 6: 64}, 'exponential'),
                ({2: 0, 4: 1, 6: 2, 8: 3, 10: 4}, 'polynomial'),
                ({2: 3, 4: 3, 6: 3}, 'polynomial')):
            with self.subTest(ranks=ranks):
                fit = fit_growth(ranks)
                self.assertEqual(fit.likely(), answer)
                self.assertEqual(fit.caps, tuple(cap for cap, rank in ranks.items() if rank))


class TestPlats(unittest.TestCase):
    """Cancellation on DGAs computed from plat diagrams."""

    def test_unknot_n4_reduces_to_unknot(self):
        """4 strands, crossing [1]: one degree 1 chord cancels against the degree 0 crossing, leaving one degree 1
        generator with d = 0, the DGA of the 2-strand unknot."""
        _, dga = converted('unknot_n4')
        result = cancel(dga)
        self.assertEqual(len(result.pairs), 1)
        self.assertEqual(len(result.dga.generators), 1)
        self.assertEqual(result.dga.generators[0].degree, 1)
        self.assertEqual(result.dga.differential, ((),))

    def test_stabilized_unknots_are_acyclic(self):
        for name in ('unknot_tb-3', 'unknot_tb-5'):
            with self.subTest(name):
                _, dga = converted(name)
                cert = acyclicity_certificate(cancel(dga).dga, 10)[0]
                self.assertIsNotNone(cert)
                cert_raw = acyclicity_certificate(dga, 10)[0]
                self.assertIsNotNone(cert_raw)
                self.assertTrue(check_certificate(dga, cert_raw))

    def test_cancelled_pairs(self):
        """Which pairs the greedy search finds on the test plats. The stabilized unknots cancel nothing: their
        differentials are only constants (d c = 1 or -1), with no single-generator term to pair with. They are acyclic
        because the unit is a boundary, which the certificate shows."""
        expected = {'unknot': 0, 'unknot_n4': 1, 'trefoil': 0, 'hopf': 0, 'figure_eight': 1, 'unknot_tb-3': 0,
                    'unknot_tb-5': 0}
        for name, n_pairs in expected.items():
            with self.subTest(name):
                self.assertEqual(len(cancel(converted(name)[1]).pairs), n_pairs)

    def test_plats_keep_ranks(self):
        """The cancelled DGA passes validate() (inside cancel), and LH^cyc persistence ranks from weight 6 to 10
        match the original in degrees -2 to 4. (unknot_tb-5 is left out because its words are slow to enumerate.)"""
        for name in ('unknot', 'unknot_n4', 'trefoil', 'hopf', 'figure_eight', 'unknot_tb-3'):
            with self.subTest(name):
                _, dga = converted(name)
                result = cancel(dga)
                degrees = range(-2, 5)
                self.assertEqual(persistence_profile(dga, None, degrees, 6, 10),
                                 persistence_profile(result.dga, result.weights, degrees, 6, 10))
