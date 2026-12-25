import os
import random
import tempfile
import unittest
from collections import Counter
from unittest import mock

import sympy

import legendrian_links as ll
from helpers import apply_differential, at_t, comparable_list_of_dicts as comparable, mod_2, term_degree
from legendrian_links import algebra, polynomials
from legendrian_links.algebra import dga as dga_module
from legendrian_links.data import LINKS


class TestDGA(unittest.TestCase):

    def test_bilin_d_squared_check(self):
        """set_all_bilin finds d^2 = 0 on the trefoil's (bi)linearized complexes, and the check itself catches a
        differential that squares to a nonzero multiple of a generator."""
        pd = ll.PlatDiagram(n_strands=4, front_crossings=[1, 1, 1], lazy_disks=False, lazy_lch=False, lazy_rsft=True)
        dga = pd.lch_dga
        self.assertEqual(len(dga.bilin_polys), 25)
        self.assertEqual(dga.bilin_d_squared_failures, [])
        self.assertTrue(dga._bilin_d_squared_is_zero({0: {1: 1}, 1: {}}))
        self.assertFalse(dga._bilin_d_squared_is_zero({0: {1: 1}, 1: {2: 1}}))
        self.assertTrue(dga._bilin_d_squared_is_zero({0: {1: 1, 2: 1}, 1: {3: 1}, 2: {3: 1}}))  # 2 = 0 mod 2

    def test_pickle(self):
        pd = ll.PlatDiagram(n_strands=4, front_crossings=[1, 1, 1], lazy_disks=False, lazy_lch=False, lazy_rsft=True)
        dga = pd.lch_dga
        with tempfile.TemporaryDirectory() as d:
            temp_name = os.path.join(d, 'blah.pk')
            dga.pickle(temp_name, compress=False)
            new_dga = algebra.DGA.from_pickle(temp_name, decompress=True)
        self.assertEqual(dga.augmentations, new_dga.augmentations)
        self.assertEqual(new_dga.pickle_format, algebra.dga.PICKLE_FORMAT)
        self.assertEqual(dga.coefficient_subs, new_dga.coefficient_subs)
        self.assertEqual(dga.coefficient_gradings, new_dga.coefficient_gradings)

    def test_a_new_list_clears_the_old_one(self):
        """m8_21 over Z/2 has 16 augmentations, and fill_na=0 lists 5 of them. set_augmentations(decompress=False) then
        counted 16 but kept the list of 5."""
        pd = ll.PlatDiagram(n_strands=6, front_crossings=[1, 1, 3, 3, 2, 2, 1, 3])
        pd.set_lch()
        dga = pd.lch_dga
        dga.decompress_augmentations(fill_na=0)
        dga.set_all_bilin()
        dga.set_homotopy_classes()
        self.assertEqual((dga.n_augs, len(dga.augmentations)), (5, 5))
        dga.set_augmentations(decompress=False)
        self.assertEqual(dga.n_augs, 16)
        self.assertEqual((dga.augmentations, dga.bilin_polys, dga.lin_poly_list, dga.bilin_poly_list,
                          dga.homotopy_classes, dga.n_homotopy_classes), (None, {}, None, None, None, None))

    def test_counts_keep_an_expanded_list(self):
        """A pickle with only the expanded augmentations: linearized_poincare_counts finds the compressed ones and
        leaves the list, its number and its polynomials as they are, for the full list and for one of fill_na."""
        pd = ll.PlatDiagram(n_strands=6, front_crossings=[1, 1, 3, 3, 2, 2, 1, 3])
        pd.set_lch()
        for fill_na, n_augs in ((None, 16), (0, 5)):
            dga = pd.lch_dga
            dga.set_augmentations(decompress=False)
            dga.decompress_augmentations(fill_na=fill_na)
            dga.set_all_bilin()
            dga.augmentations_compressed = None
            with tempfile.TemporaryDirectory() as d:
                dga.pickle(os.path.join(d, 'expanded.pk'), compress=False)
                loaded = ll.DGA.from_pickle(os.path.join(d, 'expanded.pk'))
            self.assertIsNone(loaded.augmentations_compressed)
            kept = (loaded.augmentations, loaded.bilin_polys, loaded.lin_poly_list, loaded.bilin_poly_list)
            self.assertEqual(sum(loaded.linearized_poincare_counts().values()), 16)
            self.assertEqual((len(loaded.augmentations), loaded.n_augs, len(loaded.bilin_polys)),
                             (n_augs, n_augs, n_augs ** 2))
            for old, new in zip(kept, (loaded.augmentations, loaded.bilin_polys, loaded.lin_poly_list,
                                       loaded.bilin_poly_list), strict=True):
                self.assertIs(old, new)
            self.assertEqual(loaded.has_all_augmentations(), fill_na is None)

    def check_specialized(self, dga):
        """specialized_differentials is what subs gives, reduced the same way."""
        for g, d in dga.differentials.items():
            expected = algebra.Differential(sympy.sympify(d.expression).subs(dga.coefficient_subs),
                                            coeff_mod=dga.coeff_mod)
            self.assertEqual(dga.specialized_differentials[g].expression, expected.expression, (g, d))
        self.assertEqual(list(dga.specialized_differentials), list(dga.differentials))

    def test_specialized_differentials(self):
        rng, seen = random.Random(113), Counter()
        for i in range(80):
            handles = rng.choice([[2], [3], [2, 2], [1, 2]]) if i % 2 else []
            n = sum(handles) + rng.randrange(0 if handles else 2, 5, 2)
            pd = ll.PlatDiagram(n, [rng.randrange(n - 1) for _ in range(rng.randrange(9))],
                                num_strands_per_handle=handles,
                                orientation_flips=[rng.random() < 0.5 for _ in range(n)])
            for coeff_mod, units in [(0, (1, -1)), (2, (1, -1)), (3, (1, -1)), (5, (1, 2, -2, -1))]:
                t_values = tuple(rng.choice(units) for _ in range(pd.n_components))
                pd.set_lch(coeff_mod=coeff_mod, t_values=t_values, lazy_augs=True, lazy_bilin=True)
                dga = pd.lch_dga
                self.assertEqual(dga.coefficient_subs, dict(zip(pd.t_symbols, t_values, strict=True)))
                self.assertTrue(all(type(value) is int for value in dga.coefficient_subs.values()))
                self.check_specialized(dga)
                t_used = any(sympy.sympify(d.expression).has(*pd.t_symbols) for d in dga.differentials.values())
                if t_used and set(t_values) != {-1}:
                    seen['with 1-handles' if handles else 'without 1-handles', coeff_mod] += 1
        self.assertEqual(len(seen), 8)
        self.assertGreater(min(seen.values()), 5, seen)

    def test_specialized_differentials_of_a_pda(self):
        pd = ll.PlatDiagram(n_strands=4, front_crossings=[1, 1])
        pd.set_rsft(h1_coefficients=True, lazy_augs=True, lazy_bilin=True)
        self.assertTrue(any(sympy.sympify(d.expression).has(*pd.rsft_t_symbols)
                            for d in pd.rsft_dga.differentials.values()))
        self.check_specialized(pd.rsft_dga)

    def test_pickle_from_old_modules(self):
        """A trefoil LCH DGA over Z/2 pickled before the package existed, when Differential lived in the top-level
        module algebra. It still loads, with the same differentials and augmentations as one computed now."""
        old = ll.DGA.from_pickle(os.path.join(os.path.dirname(__file__), 'data', 'trefoil_lch_mod2_old_modules.pk'),
                                 decompress=True)
        self.assertEqual(old.pickle_format, 0)  # saved before pickles had a format key
        pd = ll.PlatDiagram(n_strands=4, front_crossings=[1, 1, 1], lazy_lch=True)
        pd.set_lch(coeff_mod=2)
        with tempfile.TemporaryDirectory() as d:
            temp_name = os.path.join(d, 'new.pk')
            pd.lch_dga.pickle(temp_name, compress=True)
            dga = ll.DGA.from_pickle(temp_name, decompress=True)
        self.assertEqual({str(g): str(d.expression) for g, d in old.differentials.items()},
                         {str(g): str(d.expression) for g, d in dga.differentials.items()})
        self.assertEqual(len(old.augmentations), 5)
        self.assertEqual(comparable(old.augmentations), comparable(dga.augmentations))

    def test_augmentations_at_t_equals_minus_1(self):
        """Augmentations and bilinearized homology are computed at t = -1, through coefficient_subs. They must match
        a DGA built from the differentials at t = -1. The trefoil has 5 augmentations to Z/2 and 10 to Z/3; at t = 1 it
        has none to Z/3, since d(x1) + d(x2) is then 2."""
        for coeff_mod, n_augs in [(2, 5), (3, 10)]:
            pd = ll.PlatDiagram(n_strands=4, front_crossings=[1, 1, 1], lazy_lch=True)
            pd.set_lch(coeff_mod=coeff_mod)
            dga = pd.lch_dga
            self.assertTrue(any(d.expression.free_symbols & set(pd.t_symbols) for d in dga.differentials.values()))

            def specialized(value):
                return algebra.DGA(
                    gradings=dga.gradings, coeff_mod=coeff_mod, lazy_bilin=True,
                    differentials={g: algebra.Differential(at_t(pd, d.expression, value), coeff_mod=coeff_mod)
                                   for g, d in dga.differentials.items()})
            at_minus_1 = specialized(-1)
            at_minus_1.set_all_bilin()
            self.assertEqual(dga.n_augs, n_augs)
            self.assertEqual(dga.augmentations, at_minus_1.augmentations)
            self.assertEqual(dga.bilin_poly_list, at_minus_1.bilin_poly_list)
            self.assertEqual(specialized(1).n_augs, 5 if coeff_mod == 2 else 0)
            if coeff_mod == 2:  # the cylinder is only built mod 2 (test_cylinder_needs_coeff_mod_2)
                cylinder = dga.get_cylinder(lazy_augs=True, lazy_bilin=True)
                self.assertFalse(any(d.expression.free_symbols & set(pd.t_symbols)
                                     for d in cylinder.differentials.values()))

    def test_bilin_poincare_poly_matches_chain_complex(self):
        """DGA.bilin_poincare_poly (word lists and sparse ranks) gives the same polynomial as a ChainComplex built from
        get_bilin_differential, for every pair of augmentations of the trefoil over Z/2 and Z/3 and of a 2-copy."""
        cases = [{'n_strands': 4, 'front_crossings': [1, 1, 1], 'coeff_mod': 2},
                 {'n_strands': 4, 'front_crossings': [1, 1, 1], 'coeff_mod': 3},
                 {'n_strands': 4, 'front_crossings': [1, 1], 'n_copy': 2, 'coeff_mod': 2}]
        for case in cases:
            coeff_mod = case.pop('coeff_mod')
            pd = ll.PlatDiagram(lazy_lch=True, **case)
            pd.set_lch(coeff_mod=coeff_mod, lazy_bilin=True)
            dga = pd.lch_dga
            self.assertGreater(dga.n_augs, 0)
            for aug_1 in dga.augmentations:
                for aug_2 in dga.augmentations:
                    cx = algebra.ChainComplex(gradings=dga.gradings,
                                              differentials=dga.get_bilin_differential(aug_1, aug_2),
                                              grading_mod=dga.grading_mod, coeff_mod=coeff_mod)
                    self.assertEqual(sympy.expand(dga.bilin_poincare_poly(aug_1, aug_2) - cx.poincare_poly()), 0)

    def test_bilin_poincare_poly_by_hand(self):
        """Small complexes worked by hand, including words with a repeated generator, which the formula
        sum_i aug_1(x_1 ... x_{i-1}) x_i aug_2(x_{i+1} ... x_n) treats letter by letter."""
        x, y, z = sympy.symbols('x y z', commutative=False)
        q = sympy.Symbol('q')

        def dga(d_x, coeff_mod, grading_mod=0):
            return algebra.DGA(
                gradings={x: 1, y: 0, z: 0},
                differentials={g: algebra.Differential(d, coeff_mod=coeff_mod) for g, d in [(x, d_x), (y, 0), (z, 0)]},
                coeff_mod=coeff_mod, grading_mod=grading_mod, lazy_augs=True, lazy_bilin=True)
        # d x = z z with aug(z) = 1 linearizes to 2 z: zero mod 2, so H = <x> + <y> + <z>, but a unit mod 3
        self.assertEqual(dga(z * z, 2).bilin_poincare_poly({y: 1, z: 1}, {y: 1, z: 1}), q + 2)
        self.assertEqual(dga(z * z, 3).bilin_poincare_poly({y: 1, z: 1}, {y: 1, z: 1}), 1)
        # d x = y z z: y + z + z, which is y mod 2
        self.assertEqual(dga(y * z * z, 2).bilin_poincare_poly({y: 1, z: 1}, {y: 1, z: 1}), 1)
        # d x = y z: aug_2(z) = 1 gives d x = y, aug_1(y) = 1 gives d x = z, and with both 0 it is 0
        self.assertEqual(dga(y * z, 2).bilin_poincare_poly({y: 0, z: 0}, {y: 0, z: 1}), 1)
        self.assertEqual(dga(y * z, 2).bilin_poincare_poly({y: 1, z: 0}, {y: 0, z: 0}), 1)
        self.assertEqual(dga(y * z, 2).bilin_poincare_poly({y: 0, z: 1}, {y: 1, z: 0}), q + 2)
        # over Q, and with gradings mod 2 (x in degree 1, y and z in degree 0)
        self.assertEqual(dga(2 * y, 0).bilin_poincare_poly({}, {}), 1)
        self.assertEqual(dga(y, 2, grading_mod=2).bilin_poincare_poly({}, {}), 1)

    def test_bilinearized_slots(self):
        """A term with two letters of nonzero degree has no slot, a term with one has a slot at that letter, and a
        term whose letters all have degree 0 has a slot at each letter. Augmentations vanish outside degree 0."""
        w, x, y, z = sympy.symbols('w x y z', commutative=False)
        dga = algebra.DGA(
            gradings={w: 2, x: 1, y: 0, z: 0},
            differentials={w: algebra.Differential(x * x + 3 * y * x * z, coeff_mod=0),
                           x: algebra.Differential(y * z, coeff_mod=0),
                           y: algebra.Differential(0, coeff_mod=0), z: algebra.Differential(0, coeff_mod=0)},
            coeff_mod=0, lazy_augs=True, lazy_bilin=True)
        # generators by position: w 0, x 1, y 2, z 3
        self.assertEqual(sorted(dga.bilinearized_slots()),
                         [(0, 1, 3, (2,), (3,)), (1, 2, 1, (), (3,)), (1, 3, 1, (2,), ())])
        self.assertEqual(dga.augmentation_values({y: 1, z: 2}), [0, 0, 1, 2])
        with self.assertRaises(ValueError):
            dga.augmentation_values({x: 1})

    def test_lin_only(self):
        """lin_only computes the diagonal pairs (i, i) alone, with the same polynomials as a full computation."""
        def lch_dga(lin_only):
            pd = ll.PlatDiagram(n_strands=6, front_crossings=[3, 1, 2, 2, 1, 3, 3], lazy_disks=False, lin_only=lin_only)
            pd.set_lch(coeff_mod=2)
            return pd.lch_dga
        full, lin = lch_dga(False), lch_dga(True)
        self.assertGreater(full.n_augs, 1)
        self.assertEqual(set(lin.bilin_polys), {(i, i) for i in range(lin.n_augs)})
        self.assertEqual(lin.bilin_polys, {k: v for k, v in full.bilin_polys.items() if k[0] == k[1]})
        self.assertEqual(lin.lin_poly_list, full.lin_poly_list)
        self.assertIsNone(lin.bilin_poly_list)
        self.assertIsNotNone(full.bilin_poly_list)

    def test_bilin_poincare_poly_needs_numeric_coefficients(self):
        x, y = sympy.symbols('x y', commutative=False)
        t = sympy.Symbol('t')
        dga = algebra.DGA(
            gradings={x: 1, y: 0},
            differentials={x: algebra.Differential(t * y, coeff_mod=2), y: algebra.Differential(0, coeff_mod=2)},
            coeff_mod=2, lazy_augs=True, lazy_bilin=True)
        with self.assertRaises(ValueError):
            dga.bilin_poincare_poly({}, {})

    def test_cylinder_differentials(self):
        x, y, z = sympy.symbols('x y z', commutative=False)
        dga = algebra.DGA(
            gradings={x: 1, y: 0, z: 0},
            differentials={g: algebra.Differential(d, coeff_mod=2) for g, d in [(x, y * z * z), (y, 0), (z, 0)]},
            coeff_mod=2, lazy_augs=True, lazy_bilin=True)
        cyl = dga.get_cylinder(lazy_augs=True, lazy_bilin=True)
        s = {str(g): g for g in cyl.symbols}
        self.assertEqual(cyl.differentials[s['xL']].expression, s['yL'] * s['zL']**2)
        self.assertEqual(cyl.differentials[s['xR']].expression, s['yR'] * s['zR']**2)
        self.assertEqual(
            sympy.expand(cyl.differentials[s['xH']].expression - (
                s['xR'] + s['xL'] + s['yH'] * s['zR']**2 + s['yL'] * s['zH'] * s['zR'] + s['yL'] * s['zL'] * s['zH'])),
            0)
        self.assertEqual(cyl.gradings[s['xH']], 2)
        self.assertEqual(cyl.check_d_squared(), [])

    def test_cylinder_needs_coeff_mod_2(self):
        """The cylinder has no Koszul signs, so d^2 = 0 only mod 2: it is refused over Z and Z/p for odd p, and
        d^2 = 0 holds mod 2 on the cylinders of atlas knots."""
        for name in ['m3_1', '4_1', '6_1', 'K9_46']:
            pd = ll.PlatDiagram(n_strands=LINKS[name]['n_strands'], front_crossings=LINKS[name]['front_crossings'])
            for coeff_mod in (0, 3, 5):
                pd.set_lch(lazy_augs=True, lazy_bilin=True, coeff_mod=coeff_mod)
                with self.assertRaisesRegex(NotImplementedError, "only mod 2"):
                    pd.lch_dga.get_cylinder(lazy_augs=True, lazy_bilin=True)
            pd.set_lch(lazy_augs=True, lazy_bilin=True, coeff_mod=2)
            self.assertEqual(pd.lch_dga.get_cylinder(lazy_augs=True, lazy_bilin=True).check_d_squared(), [], name)

    def test_leibniz_signs_and_degree(self):
        a, b, c, e = sympy.symbols('a b c e', commutative=False)
        t = sympy.Symbol('t')
        dga = algebra.DGA(
            gradings={a: 1, b: 1, c: 0, e: 0},
            differentials={g: algebra.Differential(d, coeff_mod=0) for g, d in [(a, c), (b, e), (c, 0), (e, 0)]},
            coeff_mod=0, lazy_augs=True, lazy_bilin=True, coefficient_gradings={t: -2})
        self.assertEqual(dga.apply_differential(3 * t * a * b), 3 * t * c * b - 3 * t * a * e)
        self.assertEqual(dga.degree(5 * t * a * b**2), 1)
        self.assertEqual(dga.check_d_squared(), [])

    def test_augs_when_a_differential_is_one_nonzero_degree_generator(self):
        # The mixed-shift scan in atlas.py can give a degree-1 generator a differential that is a
        # single generator of nonzero degree; this used to crash set_aug_data.
        x, y, z = sympy.symbols('x y z', commutative=False)
        dga = algebra.DGA(
            gradings={x: 1, y: 2, z: 0},
            differentials={g: algebra.Differential(d, coeff_mod=2) for g, d in [(x, y), (y, 0), (z, 0)]},
            coeff_mod=2, grading_mod=0, lazy_bilin=True)
        self.assertEqual(dga.aug_polys, [])
        self.assertEqual(len(dga.augmentations), 2)

    def test_augs_with_grading_mod_1(self):
        """With grading_mod = 1 every generator has degree 0 = 1 mod 1, so every differential is an augmentation
        equation. set_aug_data used to look for degree == 1, found none, and counted every map."""
        x, y = sympy.symbols('x y', commutative=False)

        def dga(grading_mod):
            return algebra.DGA(
                gradings={x: 1, y: 0},
                differentials={g: algebra.Differential(d, coeff_mod=2) for g, d in [(x, 1 + y), (y, 0)]},
                coeff_mod=2, grading_mod=grading_mod, lazy_bilin=True)
        # Z-graded: only y has degree 0 and d x = 1 + y forces y = 1
        self.assertEqual(len(dga(0).augmentations), 1)
        self.assertEqual(len(dga(2).augmentations), 1)
        # 1-graded: x is a degree 0 generator too and is free; y = 1 still
        augs = dga(1).augmentations
        self.assertEqual(len(augs), 2)
        self.assertTrue(all(aug[y] == 1 for aug in augs))

    def test_1_graded_augmentations_of_the_right_handed_trefoil(self):
        """Ng's atlas plat m(3_1)-1 (tb 1, rot 0) has ruling polynomial 2 + z^2 in every grading. Over Z/2 the
        Ng-Sabloff count is 2^c R(2^(1/2) - 2^(-1/2)) = 2^c * 5/2, with 2c = number of generators + 1 = 10 when
        m = 1, so 80 augmentations; the Z-graded count is 10."""
        pd = ll.PlatDiagram(n_strands=4, front_crossings=[1, 2, 0, 2, 0, 2, 1], lazy_disks=False)
        pd.set_lch(coeff_mod=2, lazy_augs=True, lazy_bilin=True)
        base = pd.lch_dga
        counts = {}
        for m in (0, 1, 2):
            d = algebra.DGA(gradings=dict(base.gradings), differentials=base.differentials, coeff_mod=2,
                            grading_mod=m, coefficient_subs=base.coefficient_subs,
                            coefficient_gradings=base.coefficient_gradings, lazy_bilin=True)
            counts[m] = d.n_augs
        self.assertEqual(len(base.gradings), 9)
        self.assertEqual(counts, {0: 10, 1: 80, 2: 10})

    def test_check_d_squared_finds_error(self):
        x, y, z = sympy.symbols('x y z', commutative=False)
        dga = algebra.DGA(
            gradings={x: 2, y: 1, z: 0},
            differentials={g: algebra.Differential(d, coeff_mod=0) for g, d in [(x, y), (y, z), (z, 0)]},
            coeff_mod=0, lazy_augs=True, lazy_bilin=True)
        self.assertEqual(dga.check_d_squared(), [x])

    def test_methods_match_test_helpers(self):
        """DGA.apply_differential and DGA.degree agree with the test helpers, and d^2 = 0, on LCH DGAs with t
        variables, 1-handles and a 2-copy, over Z and Z/2."""
        cases = [
            {'n_strands': 4, 'front_crossings': [1, 1, 1]},
            {'n_strands': 4, 'front_crossings': [1, 2, 2, 0, 0, 1, 1, 0, 2, 1, 1]},
            {'n_strands': 4, 'front_crossings': [1, 1], 'n_copy': 2},
            {'n_strands': 4, 'front_crossings': [1, 1, 1], 'num_one_handle': 1, 'num_strands_per_handle': [2]},
            {'n_strands': 7, 'front_crossings': [], 'num_one_handle': 2, 'num_strands_per_handle': [3, 2]}]
        for case in cases:
            for coeff_mod in (0, 2):
                pd = ll.PlatDiagram(lazy_disks=False, lazy_lch=True, lazy_rsft=True, **case)
                pd.set_lch(coeff_mod=coeff_mod, lazy_augs=True, lazy_bilin=True)
                dga = pd.lch_dga
                msg = f"{case}, coeff_mod={coeff_mod}"
                diff = {g: sympy.sympify(d.expression) for g, d in dga.differentials.items()}
                gradings = {**dga.gradings, **pd.t_gradings}
                for g, d in diff.items():
                    expected = apply_differential(d, diff, dga.gradings)
                    if coeff_mod == 2:
                        expected = mod_2(expected)
                    self.assertEqual(sympy.expand(dga.apply_differential(d) - expected), 0, f"d(d({g})), {msg}")
                    for term in sympy.Add.make_args(sympy.expand(d)):
                        if term != 0:
                            self.assertEqual(dga.degree(term), term_degree(term, gradings), f"{term}, {msg}")
                self.assertEqual(dga.check_d_squared(), [], msg)

    def test_new_augmentations_clear_the_polynomials(self):
        """The polynomials are numbered by the list of augmentations, so a new list drops those of the old one."""
        pd = ll.PlatDiagram(n_strands=4, front_crossings=[1, 2, 2, 0, 2, 1])
        pd.set_lch()
        dga = pd.lch_dga
        self.assertEqual((dga.n_augs, len(dga.bilin_polys)), (6, 36))
        dga.decompress_augmentations(fill_na=1)
        self.assertLess(dga.n_augs, 6)
        self.assertFalse(dga.bilin_polys)
        self.assertIsNone(dga.lin_poly_list)
        dga.set_all_bilin()
        self.assertEqual(len(dga.bilin_polys), dga.n_augs ** 2)
        for (i, j), polynomial in dga.bilin_polys.items():
            self.assertEqual(polynomial, dga.bilin_poincare_poly(dga.augmentations[i], dga.augmentations[j]))

    def test_pickle_keeps_counts_and_options(self):
        """n_augs, spec_poly and the pairs with d^2 != 0 come back; decompress keeps polynomials of the full list."""
        pd = ll.PlatDiagram(n_strands=6, front_crossings=[3, 1, 2, 2, 1, 3, 3], spec_poly=True, lazy_rsft=False)
        dga = pd.rsft_dga
        dga.bilin_d_squared_failures = [(0, 0)]
        with tempfile.TemporaryDirectory() as tmp:
            path = os.path.join(tmp, 'dga.pk')
            for compress in (True, False):
                dga.pickle(path, compress=compress)
                for decompress in (True, False):
                    loaded = algebra.DGA.from_pickle(path, decompress=decompress)
                    self.assertEqual(loaded.augmentations is None, compress and not decompress)
                    self.assertEqual((loaded.spec_poly, loaded.n_augs), (True, dga.n_augs))
                    self.assertEqual(loaded.bilin_d_squared_failures, [(0, 0)])
                    self.assertEqual(loaded.lin_poly_list, dga.lin_poly_list)
                    self.assertEqual(loaded.bilin_polys, dga.bilin_polys)

    def test_pickle_drops_polynomials_of_part_of_the_list(self):
        pd = ll.PlatDiagram(n_strands=4, front_crossings=[1, 2, 2, 0, 2, 1])
        pd.set_lch()
        pd.lch_dga.decompress_augmentations(fill_na=1)
        pd.lch_dga.set_all_bilin()
        with tempfile.TemporaryDirectory() as tmp:
            path = os.path.join(tmp, 'dga.pk')
            pd.lch_dga.pickle(path)
            loaded = algebra.DGA.from_pickle(path, decompress=True)
        self.assertEqual(loaded.n_augs, 6)
        self.assertFalse(loaded.bilin_polys)

    def test_pickle_with_polynomials_of_an_older_list(self):
        """Before format 2, polynomials of an older list stayed in the pickle when a shorter list replaced it. Their
        number is then right and some of them are wrong, so they are dropped."""
        pd = ll.PlatDiagram(n_strands=4, front_crossings=[1, 2, 2, 0, 2, 1])
        pd.set_lch()
        with tempfile.TemporaryDirectory() as tmp:
            path = os.path.join(tmp, 'dga.pk')
            for pickle_format, kept in ((0, False), (1, False), (2, True)):
                with self.subTest(pickle_format), mock.patch.object(dga_module, 'PICKLE_FORMAT', pickle_format):
                    pd.lch_dga.pickle(path)
                    loaded = algebra.DGA.from_pickle(path, decompress=True)
                    self.assertEqual((loaded.n_augs, bool(loaded.bilin_polys)), (6, kept))
                    self.assertEqual(loaded.lin_poly_list, pd.lch_dga.lin_poly_list if kept else None)
                    # Not assertLogs: some test modules switch logging off for the whole run
                    with mock.patch.object(dga_module.LOG, 'warning') as warning:
                        algebra.DGA.from_pickle(path)
                    self.assertEqual(warning.called, not kept)

    def test_pickle_says_when_the_polynomials_are_partial(self):
        pd = ll.PlatDiagram(n_strands=4, front_crossings=[1, 2, 2, 0, 2, 1])
        pd.set_lch()
        dga = pd.lch_dga
        self.assertTrue(dga.has_all_polynomials())
        with tempfile.TemporaryDirectory() as tmp:
            path = os.path.join(tmp, 'dga.pk')
            dga.pickle(path)
            self.assertTrue(algebra.DGA.from_pickle(path).has_all_polynomials())
            dga.decompress_augmentations(fill_na=1)
            self.assertFalse(dga.has_all_polynomials())      # not computed yet
            dga.set_all_bilin()
            dga.pickle(path)
            with mock.patch.object(dga_module.LOG, 'warning') as warning:
                loaded = algebra.DGA.from_pickle(path)
            self.assertIn(f'only {dga.n_augs} of the 6 augmentations', warning.call_args[0][0])
            self.assertEqual(loaded.lin_poly_list, dga.lin_poly_list)
            self.assertFalse(loaded.has_all_polynomials())

    def test_aug_fill_na_does_not_depend_on_groebner_bases(self):
        """Groebner bases need timers, which other threads, Windows and browsers do not have, and time. Without them the
        search can leave other generators free, so aug_fill_na must not use them."""
        def lists(aug_fill_na):
            pd = ll.PlatDiagram(6, [1, 3, 0, 3, 2, 3, 1], aug_fill_na=aug_fill_na)
            pd.set_lch()
            return comparable(pd.lch_dga.augmentations), pd.lch_dga.lin_poly_list

        for aug_fill_na in (None, 0, 1):
            with self.subTest(aug_fill_na):
                here = lists(aug_fill_na)
                with mock.patch.object(polynomials, 'in_main_thread', return_value=False):
                    self.assertEqual(lists(aug_fill_na), here)

    def test_bilinearization_needs_signs(self):
        """With an odd grading_mod the signs (-1)^|x| make sense only mod 2. On this knot graded mod 1 the linearized
        differential over Z/3 does not square to zero."""
        pd = ll.PlatDiagram(n_strands=4, front_crossings=[1, 1, 0, 0, 2, 1])
        pd.set_lch(coeff_mod=0, lazy_augs=True, lazy_bilin=True)
        for coeff_mod in (2, 3):
            dga = algebra.DGA(
                gradings=dict.fromkeys(pd.lch_dga.gradings, 0), differentials=pd.lch_dga.differentials,
                coefficient_subs=dict.fromkeys(pd.t_symbols, -1), coeff_mod=coeff_mod, grading_mod=1, lazy_bilin=True)
            self.assertTrue(dga.augmentations)
            if coeff_mod == 2:
                dga.set_all_bilin()
                self.assertEqual(dga.bilin_d_squared_failures, [])
            else:
                with self.assertRaisesRegex(ValueError, 'odd'):
                    dga.set_all_bilin()
                for method in (dga.bilin_poincare_poly, dga.get_bilin_differential, dga.bilin_spectral_poly,
                               dga.bilin_spectral_representatives):
                    with self.subTest(method=method.__name__), self.assertRaisesRegex(ValueError, 'odd'):
                        method(dga.augmentations[0], dga.augmentations[0])


if __name__ == '__main__':
    unittest.main()
