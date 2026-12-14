"""Augmentations and (bi)linearized homology of the LCH DGA with 1-handles (direction 5 of the future-directions
plan). Augmentations only see generators of degree 0 and the differentials of degree 1, and the default
handle_max_degree = 1 keeps every internal generator c^p of degree <= 1, so the search is exact. The (bi)linearized
polynomials are cut off at degree handle_max_degree - 1, the last degree whose homology the truncation leaves right.

The examples are a trefoil on the plat strands with a 2-strand handle on top, and crossings between them. They were
found by a random search for diagrams with several augmentations."""
import logging
import unittest

import sympy

import legendrian_links as ll
from legendrian_links.algebra import DEGREE_VAR as q
from test_lch_invariants import brute_force_augmentations, chi_star, comparable, kinked

logging.disable(logging.CRITICAL)

# (n_strands, front_crossings, num_strands_per_handle, orientation_flips)
EXAMPLES = [
    (6, [3, 3, 3, 3, 3, 1], [2], [True, False]),
    (6, [3, 3, 1, 3, 1], [2], [True, False, False]),
    (6, [3, 3, 3, 3], [2], [True, False, True, False]),
    (8, [5, 5, 5, 3], [2, 2], [True, False, True, False]),
    (6, [3, 3, 4, 4, 3], [2], [True, False, True]),
    (4, [1, 1], [2], [True, False, True]),
]


def handle_plat(n_strands, front_crossings, hs, flips, coeff_mod=2, handle_max_degree=1, **kwargs):
    pd = ll.PlatDiagram(n_strands=n_strands, front_crossings=front_crossings, num_one_handle=len(hs),
                        num_strands_per_handle=hs, orientation_flips=flips, handle_max_degree=handle_max_degree)
    pd.set_lch(coeff_mod=coeff_mod, **kwargs)
    return pd


def nonzero_values(dga):
    """Each augmentation as its nonzero values, keyed by generator name, so that two cutoffs (with different
    sets of generators above degree 0) can be compared."""
    return sorted(str(sorted((str(k), int(v)) for k, v in aug.items() if int(v))) for aug in dga.augmentations)


def top_degree(poly):
    """The largest power of q in a Laurent polynomial (-inf for 0)."""
    poly = sympy.expand(sympy.sympify(poly))
    if poly == 0:
        return float('-inf')
    return max(sympy.degree(t * q ** 100, q) - 100 for t in sympy.Add.make_args(poly))


def cut(poly, top):
    """The terms of a Laurent polynomial in q of degree <= top."""
    poly = sympy.expand(sympy.sympify(poly))
    return sympy.Add(*[t for t in sympy.Add.make_args(poly) if top_degree(t) <= top])


class TestHandleAugmentations(unittest.TestCase):

    def test_augmentations_are_computed(self):
        pd = handle_plat(*EXAMPLES[0])
        self.assertTrue(pd.has_one_handles())
        self.assertEqual(pd.lch_dga.n_augs, 21)
        self.assertIsNotNone(pd.lch_dga.lin_poly_list)

    def test_matches_brute_force(self):
        """Every map from the degree 0 generators (handle generators included) to Z/p that kills every
        differential, found by trying them all."""
        for example in EXAMPLES:
            for coeff_mod in (2, 3):
                dga = handle_plat(*example, coeff_mod=coeff_mod, lazy_bilin=True).lch_dga
                self.assertGreater(dga.n_augs, 0, f"{example} mod {coeff_mod}")
                self.assertEqual(comparable(dga.augmentations, dga),
                                 comparable(brute_force_augmentations(dga), dga), f"{example} mod {coeff_mod}")

    def test_handle_generators_take_values(self):
        """Some augmentation is nonzero on a degree 0 handle generator, so they are not left out of the search."""
        pd = handle_plat(*EXAMPLES[0], lazy_bilin=True)
        handle_symbols = {g.symbol for g in pd.handle_generators.values() if pd.lch_dga.gradings[g.symbol] == 0}
        self.assertTrue(handle_symbols)
        self.assertTrue(any(aug.get(s, 0) for aug in pd.lch_dga.augmentations for s in handle_symbols))

    def test_independent_of_handle_max_degree(self):
        """The augmentations do not depend on handle_max_degree >= 1, and the polynomials agree in the degrees both
        cutoffs leave right."""
        for example in EXAMPLES:
            low = handle_plat(*example, coeff_mod=3, handle_max_degree=1).lch_dga
            high = handle_plat(*example, coeff_mod=3, handle_max_degree=3).lch_dga
            self.assertEqual(low.n_augs, high.n_augs, example)
            self.assertEqual(nonzero_values(low), nonzero_values(high), example)
            for (i, j), poly in low.bilin_polys.items():
                self.assertLessEqual(top_degree(poly), 0, example)
                self.assertLessEqual(top_degree(high.bilin_polys[(i, j)]), 2, example)
                self.assertEqual(sympy.expand(poly - cut(high.bilin_polys[(i, j)], 0)), 0, f"{example}, {(i, j)}")

    def test_isotopy_invariance(self):
        """A Reidemeister I move on the plat strands, at either end, keeps the sets of linearized and bilinearized
        polynomials and the normalized count #Aug p^(-chi*/2) (Ng-Sabloff; the handle generators are the same on
        both sides, so their part of chi* cancels)."""

        def invariants(pd, coeff_mod):
            dga = pd.lch_dga
            return (set(map(str, dga.lin_poly_list)), set(map(str, dga.bilin_poly_list)),
                    sympy.nsimplify(dga.n_augs * sympy.sqrt(coeff_mod) ** -chi_star(dga)))

        for n, fc, hs, flips in EXAMPLES[:4]:
            for coeff_mod in (2, 3):
                expected = invariants(handle_plat(n, fc, hs, flips, coeff_mod, handle_max_degree=2), coeff_mod)
                for at_start in (True, False):
                    moved = handle_plat(*kinked(n, fc, at_start), hs, flips + [False], coeff_mod, handle_max_degree=2)
                    self.assertEqual(invariants(moved, coeff_mod), expected, f"{(n, fc, hs)}, start={at_start}")

    def test_needs_degree_one_generators(self):
        with self.assertRaises(ValueError):
            handle_plat(*EXAMPLES[0], handle_max_degree=0)
        # Without augmentations a smaller cutoff is still fine
        handle_plat(*EXAMPLES[0], handle_max_degree=0, lazy_augs=True, lazy_bilin=True)


if __name__ == '__main__':
    unittest.main()
