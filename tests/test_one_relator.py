"""Predicted symplectic homology for one-relator laurent DGAs (surgery/one_relator.py): the group
homology of the centraliser, compared with the Hochschild computation."""
import logging
import unittest
from collections import defaultdict
from dataclasses import replace

from legendrian_links.surgery import (
    HandleLetter,
    LaurentDGA,
    LaurentHochschildComplex,
    QuiverDGA,
    cancel_units,
    compute_symplectic_homology,
    contractible_class_cycle,
    marked_chord_sum,
    one_relator_prediction,
    one_relator_shape,
)
from legendrian_links.surgery.groups import FreeAbelianGroup, SmallCancellationGroup
from legendrian_links.surgery.one_relator import generates_free_group, handle_word, is_proper_power
from legendrian_links.surgery.quiver_dga import Generator
from surgery_examples import HOPF
from test_surgery_laurent import surface_plat, t_star_t2

logging.getLogger('legendrian_links').setLevel(logging.WARNING)


def one_chord(terms, n_handles=1, chord_degree=1, handle_degree=0):
    """A LaurentDGA with one chord x and the given differential, a tuple of (coefficient, word); handle h is the letter
    1 + 2h and its inverse 2 + 2h."""
    handles = tuple(HandleLetter(f'u{h}', 0, 0, f'C0_0_1_{h}', handle_degree) for h in range(n_handles))
    return LaurentDGA((Generator('x', chord_degree, 0, 0),), (tuple(terms),), handles, 1)


class TestShape(unittest.TestCase):

    def test_t_star_t2(self):
        """The T*T^2 plat cancels to d x = u0 u1 - u1 u0: G = Z^2, and every class gives H_*(T^2) = 1, 2, 1."""
        ldga, _ = cancel_units(LaurentDGA.from_plat_diagram(t_star_t2()))
        shape = one_relator_shape(ldga)
        self.assertIsInstance(shape.letter_group, FreeAbelianGroup)
        self.assertEqual(len(shape.relator), 4)
        self.assertTrue(shape.labels_match)
        for word in ((), (ldga.n_chords,), (ldga.n_chords, ldga.n_chords + 2)):
            self.assertEqual(one_relator_prediction(ldga, word), {0: 1, 1: 2, 2: 1}, word)

    def test_t_star_sigma_2(self):
        """T*Sigma_2: the contractible class gives H_*(Sigma_2) = 1, 4, 1 and any other class H_*(S^1) = 1, 1, as for
        the free loop space; a nonempty word that is trivial in G is the contractible class."""
        ldga, _ = cancel_units(LaurentDGA.from_plat_diagram(surface_plat(2)))
        shape = one_relator_shape(ldga)
        self.assertIsInstance(shape.letter_group, SmallCancellationGroup)
        self.assertEqual(len(shape.relator), 8)
        self.assertTrue(shape.labels_match)
        self.assertEqual(one_relator_prediction(ldga), {0: 1, 1: 4, 2: 1})
        self.assertEqual(one_relator_prediction(ldga, (ldga.n_chords,)), {0: 1, 1: 1})
        (_, a), (_, b) = ldga.differential[0]
        self.assertEqual(one_relator_prediction(ldga, a + ldga.invert_word(b)), {0: 1, 1: 4, 2: 1})
        self.assertEqual(handle_word(ldga, a + ldga.invert_word(a)), ())

    def test_class_word_with_the_chord(self):
        """A class word may name the chord: its class is that of its label in pi_1(X), as the complex decides it. The
        chord x has the label of A, so x A^-1 is contractible."""
        ldga, _ = cancel_units(LaurentDGA.from_plat_diagram(surface_plat(2)))
        (_, a), _ = ldga.differential[0]
        self.assertEqual(one_relator_prediction(ldga, (0,) + ldga.invert_word(a)), {0: 1, 1: 4, 2: 1})
        self.assertEqual(one_relator_prediction(ldga, (0,)), {0: 1, 1: 1})
        # without labels only handle letters can name a class
        plain = replace(ldga, labels=None)
        self.assertEqual(one_relator_prediction(plain, (ldga.n_chords,)), {0: 1, 1: 1})
        self.assertIsNone(one_relator_prediction(plain, (0,)))
        with self.assertRaises(ValueError):
            handle_word(ldga, (0,))

    def test_labels_must_match(self):
        """When the handle letters' labels do not give an automorphism of the free group, the classes the complex keeps
        need not be the presentation's, so there is no prediction."""
        ldga, _ = cancel_units(LaurentDGA.from_plat_diagram(surface_plat(2)))
        labels = list(ldga.labels)
        n = ldga.n_chords
        labels[n], labels[n + 1] = labels[n + 2], labels[n + 3]  # u0 gets u1's label
        broken = replace(ldga, labels=tuple(labels))
        self.assertFalse(one_relator_shape(broken).labels_match)
        self.assertIsNone(one_relator_prediction(broken))

    def test_relators_must_match(self):
        """d x = u0 u1 u0 u1^-1 - 1, where the presentation of pi_1(X) has the relator a: no prediction."""
        labels = ((), (1,), (-1,), (2,), (-2,))
        ldga = replace(one_chord([(1, (1, 3, 1, 4)), (-1, ())], n_handles=2), labels=labels, n_handle_generators=2)
        own = replace(ldga, relators=((1, 2, 1, -2),))
        self.assertTrue(one_relator_shape(own).labels_match)
        self.assertEqual(one_relator_prediction(own), {0: 1, 1: 1, 2: 0})
        self.assertIsNone(one_relator_prediction(replace(ldga, relators=((1,),))))

    def test_generates_free_group(self):
        self.assertTrue(generates_free_group([(1,), (1, 2, -1)], 2))
        self.assertTrue(generates_free_group([(1,), (1, 1, 2)], 2))
        self.assertTrue(generates_free_group([(2, 1), (1,), (3,)], 3))
        self.assertFalse(generates_free_group([(1, 1), (2,)], 2))
        self.assertFalse(generates_free_group([(1, 2, -1, -2), (2,)], 2))
        self.assertFalse(generates_free_group([(1,)], 2))

    def test_exponent_sums(self):
        """d x = u0 - 1 kills u0: G is trivial, with homology 1, 0, 0, which the exponent sum of R accounts for."""
        self.assertEqual(one_relator_prediction(one_chord([(1, (1,)), (-1, ())])), {0: 1, 1: 0, 2: 0})
        # two handles, d x = u0 - 1: G = Z, homology 1, 1, 0
        self.assertEqual(one_relator_prediction(one_chord([(2, (1,)), (-2, ())], n_handles=2)), {0: 1, 1: 1, 2: 0})

    def test_refusals(self):
        """No prediction when Lyndon's theorem or the grading does not apply."""
        cases = {
            'proper power': one_chord([(1, (1, 1)), (-1, ())]),
            'same signs': one_chord([(1, (1,)), (1, ())]),
            'trivial relator': one_chord([(1, (1,)), (-1, (1,))]),
            'chord degree 2': one_chord([(1, (1,)), (-1, ())], chord_degree=2),
            'handle degree 1': one_chord([(1, (1,)), (-1, ())], handle_degree=1),
            'handle degrees 2 and -2': LaurentDGA(
                (Generator('x', 1, 0, 0),), (((1, (1, 3)), (-1, (3, 1))),),
                (HandleLetter('u0', 0, 0, 'C0_0_1_0', 2), HandleLetter('u1', 0, 0, 'C0_0_1_1', -2)), 1),
            'three terms': one_chord([(1, (1,)), (-1, ()), (1, (2,))]),
            'no handles': LaurentDGA.from_quiver_dga(QuiverDGA.from_terms(*HOPF)),
        }
        for name, ldga in cases.items():
            with self.subTest(name):
                self.assertIsNone(one_relator_shape(ldga))
                self.assertIsNone(one_relator_prediction(ldga))

    def test_unknown_centraliser(self):
        """A one-relator group with no conjugacy algorithm here (not free abelian or C'(1/6)) still predicts the
        contractible class, but not the others."""
        ldga = one_chord([(1, (1, 3, 3)), (-1, ())], n_handles=2)  # R = u0 u1^2, not C'(1/6)
        shape = one_relator_shape(ldga)
        self.assertIsNone(shape.letter_group)
        self.assertEqual(one_relator_prediction(ldga), {0: 1, 1: 1, 2: 0})
        self.assertIsNone(one_relator_prediction(ldga, (1,)))

    def test_is_proper_power(self):
        self.assertTrue(is_proper_power((1, 2, 1, 2)))
        self.assertTrue(is_proper_power((1, 1, 1)))
        self.assertFalse(is_proper_power((1, 2, 1)))
        self.assertFalse(is_proper_power((1,)))


class TestContractibleCycle(unittest.TestCase):
    """The degree-2 class of the contractible loops as an explicit cycle, certified by marked_chord_sum."""

    def test_marked_chord_sum_vanishes_on_boundaries(self):
        t2, _ = cancel_units(LaurentDGA.from_plat_diagram(t_star_t2()))
        for cls in ((0, 0), (1, 0), (1, 1), (2, -1)):
            cx = LaurentHochschildComplex(t2, loop_class=cls)
            for k in (2, 3, 4):
                for e in cx.basis(k, 9):
                    self.assertEqual(marked_chord_sum(cx.compute_boundary(e)), 0, (cls, k, cx.show(e)))
        sigma, _ = cancel_units(LaurentDGA.from_plat_diagram(surface_plat(2)))
        for word in ('1', 'u0', 'u0 u1'):
            cx = LaurentHochschildComplex(sigma, conjugacy_class=word)
            for k in (2, 3):
                for e in cx.basis(k, 11):
                    self.assertEqual(marked_chord_sum(cx.compute_boundary(e)), 0, (word, k, cx.show(e)))

    def check_cycle(self, cx, weight, terms):
        z = contractible_class_cycle(cx)
        self.assertIsNotNone(z)
        self.assertEqual((max(cx.weight(e) for e in z), len(z)), (weight, terms))
        total = defaultdict(int)
        for e, c in z.items():
            self.assertEqual(cx.degree(e), 2)
            for f, v in cx.compute_boundary(e).items():
                total[f] += c * v
        self.assertFalse(any(total.values()), 'd z != 0')
        self.assertNotEqual(marked_chord_sum(z), 0)

    def test_t_star_t2(self):
        """A 4-term cycle of weight 10; the full computation finds the class at the same weight."""
        ldga, _ = cancel_units(LaurentDGA.from_plat_diagram(t_star_t2()))
        self.check_cycle(LaurentHochschildComplex(ldga, loop_class=(0, 0)), 10, 4)

    def test_t_star_sigma_2(self):
        """An 8-term cycle of weight 22: the class Lyndon's theorem predicts, above every cap computed in full (the
        contractible class has no degree-2 cycle at all up to weight 17)."""
        ldga, _ = cancel_units(LaurentDGA.from_plat_diagram(surface_plat(2)))
        self.check_cycle(LaurentHochschildComplex(ldga, conjugacy_class='1'), 22, 8)
        self.assertIsNone(contractible_class_cycle(LaurentHochschildComplex(ldga, conjugacy_class='u0')))

    def test_needs_the_shape(self):
        ldga = LaurentDGA.from_quiver_dga(QuiverDGA.from_terms(*HOPF))
        self.assertIsNone(contractible_class_cycle(LaurentHochschildComplex(ldga)))


class TestAgainstComputation(unittest.TestCase):

    def test_sigma_2_classes(self):
        """The computed ranks equal the prediction where they are stable and the class is within the cap; the
        contractible class's degree-2 rank lies above it and is reported."""
        for word, expected in (('1', {0: 1, 1: 4, 2: 1}), ('u0', {0: 1, 1: 1, 2: 0})):
            result = compute_symplectic_homology(surface_plat(2), range(3), 6, window=2, handle_model='laurent',
                                                 conjugacy_class=word, certify_below=0)
            with self.subTest(word):
                self.assertEqual(result.predicted, expected)
                self.assertEqual({j: result.h[j] for j in (0, 1)}, {j: expected[j] for j in (0, 1)})
                self.assertIn('predicted', result.table())
                self.assertEqual(result.to_dict()['predicted'], {str(j): v for j, v in expected.items()})
                differs = [w for w in result.warnings if 'one-relator prediction' in w]
                self.assertEqual(bool(differs), word == '1')

    def test_loop_class_of_a_nonabelian_group(self):
        """A loop class of T*Sigma_2 holds many conjugacy classes, so it has no prediction."""
        result = compute_symplectic_homology(surface_plat(2), range(3), 2, window=1, handle_model='laurent',
                                             loop_class=(0, 0, 0, 0))
        self.assertIsNone(result.predicted)

    def test_ranks_below_the_prediction(self):
        """T*T^2, class u0: at cap 4 degree 2 is still 0, and the warning says that 1 is predicted. With a small limit
        for the exact ranks another warning names the degrees that are not certified."""
        def warnings(**options):
            return ' '.join(compute_symplectic_homology(t_star_t2(), range(3), 4, window=2, handle_model='laurent',
                                                        conjugacy_class='u0', **options).warnings)
        self.assertIn('degree 2 (computed 0, predicted 1, stable)', warnings())
        self.assertNotIn('certified', warnings())
        self.assertIn('ranks in degrees 0, 1 are modulo 2 primes, not certified', warnings(certify_below=1))

    def test_t_star_t2_loop_class(self):
        """pi_1(T*T^2) is abelian, so a loop class is a conjugacy class and gets a prediction; all classes together
        do not (there are infinitely many)."""
        one = compute_symplectic_homology(t_star_t2(), range(3), 7, window=2, handle_model='laurent',
                                          loop_class=(1, 0), certify_below=0)
        self.assertEqual(one.predicted, {0: 1, 1: 2, 2: 1})
        self.assertEqual({j: one.h[j] for j in (0, 1)}, {0: 1, 1: 2})
        every = compute_symplectic_homology(t_star_t2(), range(2), 5, window=1, handle_model='laurent',
                                            certify_below=0)
        self.assertIsNone(every.predicted)
        self.assertNotIn('predicted', every.table())


if __name__ == '__main__':
    unittest.main()
