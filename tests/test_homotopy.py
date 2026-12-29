"""Homotopy of augmentations (algebra/homotopy.py, DGA.are_homotopy_equivalent, DGA.set_homotopy_classes) and the
homotopy cardinality check of Ng-Rutherford-Shende-Sivek (rulings.nrss_check, arXiv:1511.06724).

The reference for the linear algebra is brute force: every map K on the degree -1 generators, extended to words as an
(e_1, e_2)-derivation with its signs, checked against e_1 - e_2 = K d on every generator."""
import itertools
import random
import unittest
from collections import Counter
from unittest import mock

import pytest
import sympy

import legendrian_links as ll
from helpers import solver_alone
from legendrian_links import algebra, rulings
from legendrian_links.algebra import homotopy
from legendrian_links.data import LINKS
from test_grid_input import NG_PLATS
from test_rulings import NG_ATLAS

# m(9_45) #2 of Ng's Legendrian knot atlas (arXiv:1010.3997), tb 1, rot 0, as the plat the grid converter makes of
# the atlas's grid diagram. It is the m(9_45) of Ng-Rutherford-Shende-Sivek's example (arXiv:1511.06724, after
# Corollary 2, from NRSSZ arXiv:1502.04939, Section 4.4.4): its augmentations over F_2 fall into 5 homotopy classes,
# their "5 augmentations, none equivalent" (this plat has two more generators of degree 0 than theirs, so each class
# holds 4); the other m(9_45) with tb 1 in the atlas has 8 classes.
M9_45_2 = (6, [1, 2, 0, 3, 4, 2, 3, 1, 2, 2, 0, 4, 1, 3, 1, 0, 2, 1, 3, 1])


def legendrian_mirror(plat):
    """The Legendrian mirror of a plat (n_strands, front_crossings): the front reflected top to bottom, which takes
    crossing c to n_strands - 2 - c."""
    n_strands, crossings = plat
    return n_strands, [n_strands - 2 - c for c in crossings]


def lch_dga(n_strands, front_crossings, coeff_mod, grading_mod=0):
    """The LCH DGA of a plat with its augmentations, regraded mod grading_mod (as the Petkova-Schwartz runs do)."""
    pd = ll.PlatDiagram(n_strands=n_strands, front_crossings=front_crossings, lazy_lch=True)
    pd.set_lch(coeff_mod=coeff_mod, lazy_augs=True, lazy_bilin=True)
    base = pd.lch_dga
    dga = algebra.DGA(gradings=dict(base.gradings), differentials=base.differentials, coeff_mod=coeff_mod,
                      grading_mod=grading_mod, coefficient_subs=base.coefficient_subs,
                      coefficient_gradings=base.coefficient_gradings, lazy_augs=True, lazy_bilin=True)
    dga.set_augmentations()
    return dga


def derivation_value(dga, aug_1, aug_2, k, word):
    """K(w_1 ... w_n) = sum_i (-1)^|w_1 ... w_{i-1}| e_1(w_1 ... w_{i-1}) K(w_i) e_2(w_{i+1} ... w_n), the
    (e_1, e_2)-derivation extending K, with the signs written out."""
    total, prefix_degree = 0, 0
    for i, x in enumerate(word):
        if k.get(x, 0):
            term = (-1) ** (prefix_degree % 2) * k[x]
            for w in word[:i]:
                term *= aug_1.get(w, 0)
            for w in word[i + 1:]:
                term *= aug_2.get(w, 0)
            total += term
        prefix_degree += dga.gradings[x]
    return total


def is_homotopy(dga, aug_1, aug_2, k):
    """Whether e_1 - e_2 = K d holds mod p on every generator, for K the derivation extending k."""
    p = dga.coeff_mod
    for g, terms in dga.differential_words().items():
        k_dg = sum(c * derivation_value(dga, aug_1, aug_2, k, word) for c, word in terms)
        if (aug_1.get(g, 0) - aug_2.get(g, 0) - k_dg) % p:
            return False
    return True


def brute_force_homotopy(dga, aug_1, aug_2):
    """A homotopy from aug_1 to aug_2 found by trying every K on the degree -1 generators, or None."""
    minus_one = -1 % dga.grading_mod if dga.grading_mod else -1
    unknowns = [g for g, grading in dga.gradings.items() if grading == minus_one]
    for values in itertools.product(range(dga.coeff_mod), repeat=len(unknowns)):
        k = dict(zip(unknowns, values, strict=True))
        if is_homotopy(dga, aug_1, aug_2, k):
            return k
    return None


def random_plats(seed, count, max_degree_minus_one, coeff_mod, grading_mod=0, max_generators=None):
    """Random plats with 4 or 6 strands whose LCH DGA has augmentations and at most max_degree_minus_one generators
    of degree -1 (so brute force stays small), as (front crossings, DGA)."""
    rng = random.Random(seed)
    found = []
    while len(found) < count:
        n = rng.choice([4, 6])
        crossings = [rng.randrange(n - 1) for _ in range(rng.randrange(2, 9))]
        dga = lch_dga(n, crossings, coeff_mod, grading_mod)
        minus_one = -1 % grading_mod if grading_mod else -1
        if (dga.n_augs and list(dga.gradings.values()).count(minus_one) <= max_degree_minus_one
                and (max_generators is None or len(dga.gradings) <= max_generators)):
            found.append((crossings, dga))
    return found


def twisted_stabilization(dga, seed, n_twists=6):
    """A DGA stable tame isomorphic to dga (Chekanov): new generators e of degree 0 and f of degree -1 with d e = f,
    then random elementary automorphisms phi: g -> g + w (w a word in other generators, of the degree of g), with d
    replaced by phi d phi^-1 each time. Its homotopy classes correspond to those of dga, and it has coeff_mod times as
    many augmentations (e is free). Built from the differentials after coefficient_subs."""
    rng = random.Random(seed)
    p, m = dga.coeff_mod, dga.grading_mod
    e, f = sympy.symbols('e_s f_s', commutative=False)
    gradings = {**dga.gradings, e: 0, f: -1 % m if m else -1}
    differentials = {g: sympy.sympify(d.expression) for g, d in dga.specialized_differentials.items()}
    differentials.update({e: f, f: sympy.Integer(0)})

    def build(lazy):
        return algebra.DGA(gradings=gradings, coeff_mod=p, grading_mod=m, lazy_augs=lazy, lazy_bilin=True,
                           differentials={g: algebra.Differential(d, coeff_mod=p) for g, d in differentials.items()})

    by_degree = {degree: [g for g, grading in gradings.items() if grading == degree]
                 for degree in set(gradings.values())}
    for _ in range(n_twists):
        current = build(lazy=True)
        g = rng.choice(by_degree[0] + by_degree[gradings[f]])
        others_0 = [x for x in by_degree[0] if x != g]
        if gradings[g] == 0:
            factors = rng.sample(others_0, min(len(others_0), rng.choice([1, 2])))
        else:
            factors = [rng.choice([x for x in by_degree[gradings[f]] if x != g] or [None])]
            if factors[0] is None:
                continue
            if others_0:
                factors.insert(rng.randrange(2), rng.choice(others_0))
        if not factors:
            continue
        w = rng.randrange(1, p) * sympy.Mul(*factors)
        differentials = {x: sympy.expand(current.apply_differential(g - w if x == g else x).subs({g: g + w}))
                         for x in gradings}
    twisted = build(lazy=False)
    assert twisted.check_d_squared() == []
    return twisted


class TestHandExamples(unittest.TestCase):

    def test_algebraic_stabilization(self):
        """a of degree 0, b of degree -1, d a = b: every value of e(a) is an augmentation, all are homotopic, and
        the homotopy is K(b) = e_1(a) - e_2(a)."""
        a, b = sympy.symbols('a b', commutative=False)
        for p in (2, 3, 5):
            dga = algebra.DGA(gradings={a: 0, b: -1}, coeff_mod=p, lazy_bilin=True,
                              differentials={a: algebra.Differential(b, coeff_mod=p),
                                             b: algebra.Differential(0, coeff_mod=p)})
            self.assertEqual(dga.n_augs, p)
            for aug_1, aug_2 in itertools.product(dga.augmentations, repeat=2):
                k = homotopy.homotopy(dga, aug_1, aug_2)
                self.assertEqual(k.get(b, 0), (aug_1[a] - aug_2[a]) % p)
                self.assertTrue(dga.are_homotopy_equivalent(aug_1, aug_2))
            dga.set_homotopy_classes()
            self.assertEqual(dga.homotopy_classes, [list(range(p))])

    def test_unknot_and_trefoil(self):
        """Unknot (tb -1): 1 augmentation, homotopy cardinality 1/(q - 1). Right trefoil (tb 1): q^2 + 1
        augmentations, no generators of degree -1, so q^2 + 1 classes, each with LCH = q + 2, and homotopy
        cardinality (q^2 + 1)/(q - 1) (counted by hand). Both NRSS identities hold."""
        for q in (2, 3, 5):
            for n_strands, crossings, n_augs, cardinality in [
                (2, [], 1, sympy.Rational(1, q - 1)),
                (4, [1, 1, 1], q ** 2 + 1, sympy.Rational(q ** 2 + 1, q - 1)),
            ]:
                pd = ll.PlatDiagram(n_strands=n_strands, front_crossings=crossings, lazy_lch=True)
                pd.set_lch(coeff_mod=q)
                dga = pd.lch_dga
                check = rulings.nrss_check(pd)
                self.assertEqual((dga.n_augs, dga.n_homotopy_classes), (n_augs, n_augs))
                self.assertEqual(check.cardinality.value, cardinality)
                self.assertTrue(check.agrees(), check)

    def test_m8_21(self):
        """m(8_21) over F_2: 16 augmentations in 10 homotopy classes, as Ng-Rutherford-Shende-Sivek say. chi* = 3, and
        q^(-chi*/2) (q - 1)^-1 #Aug = 4 sqrt 2 is their Equation (1). The 4 augmentations with LCH = 2q + 4 + 1/q have
        dim LCH_1 = 2, so their |Aut| comes from the augmentation category (aug_category), and all three NRSS sides
        agree."""
        pd = ll.PlatDiagram(n_strands=LINKS['m8_21']['n_strands'], front_crossings=LINKS['m8_21']['front_crossings'],
                            lazy_lch=True)
        pd.set_lch(coeff_mod=2, lazy_bilin=True)
        dga = pd.lch_dga
        dga.set_homotopy_classes()
        self.assertEqual((dga.n_augs, dga.n_homotopy_classes), (16, 10))
        chi_star = rulings.shifted_euler_characteristic(list(dga.gradings.values()))
        self.assertEqual(chi_star, 3)
        self.assertEqual(sympy.Integer(2) ** sympy.Rational(-chi_star, 2) * 16, 4 * sympy.sqrt(2))
        cardinality = dga.homotopy_cardinality()
        self.assertIsNone(cardinality.value)
        self.assertIn('dim LCH_1 = 2', cardinality.reason)
        self.assertTrue(rulings.nrss_check(pd).agrees())

    def test_m9_45(self):
        """NRSS's m(9_45): 5 homotopy classes over F_2 (M9_45_2 above)."""
        dga = lch_dga(*M9_45_2, coeff_mod=2)
        dga.set_homotopy_classes()
        self.assertEqual(dga.n_homotopy_classes, 5)

    def test_refusals(self):
        a, b = sympy.symbols('a b', commutative=False)
        differentials = {a: algebra.Differential(b, coeff_mod=3), b: algebra.Differential(0, coeff_mod=3)}
        dga = algebra.DGA(gradings={a: 0, b: -1}, coeff_mod=3, lazy_augs=True, lazy_bilin=True,
                          differentials=differentials, commutative=True)
        with self.assertRaisesRegex(ValueError, 'non-commutative'):
            homotopy.homotopy(dga, {a: 1}, {a: 0})
        dga = algebra.DGA(gradings={a: 0, b: 2}, coeff_mod=3, grading_mod=3, lazy_augs=True, lazy_bilin=True,
                          differentials=differentials)
        with self.assertRaisesRegex(ValueError, 'coeff_mod 2'):
            homotopy.homotopy(dga, {a: 1}, {a: 0})
        with self.assertRaisesRegex(ValueError, 'decompressed'):
            dga.set_homotopy_classes()
        trefoil = lch_dga(4, [1, 1, 1], 3)
        trefoil.set_homotopy_classes()
        trefoil.aug_fill_na = 0
        trefoil.decompress_augmentations()
        self.assertIsNone(trefoil.homotopy_classes, "classes of the old list of augmentations are dropped")
        with self.assertRaisesRegex(ValueError, 'aug_fill_na'):
            trefoil.homotopy_cardinality()
        hopf = ll.PlatDiagram(n_strands=4, front_crossings=[1, 1], lazy_lch=True)
        hopf.set_lch(coeff_mod=2)
        with self.assertRaisesRegex(ValueError, 'knots'):
            rulings.nrss_check(hopf)

    def test_partial_augmentation_list_is_refused(self):
        """decompress_augmentations(fill_na=0) keeps 6 of the 10 augmentations of the trefoil over F_3. The homotopy
        cardinality and nrss_check then refuse the short list, and give (3^2 + 1)/(3 - 1) = 5 again once every
        augmentation is back."""
        pd = ll.PlatDiagram(n_strands=4, front_crossings=[1, 1, 1], lazy_lch=True)
        pd.set_lch(coeff_mod=3)
        dga = pd.lch_dga
        self.assertTrue(dga.has_all_augmentations())
        self.assertEqual(dga.homotopy_cardinality().value, 5)
        dga.decompress_augmentations(fill_na=0)
        self.assertEqual((len(dga.augmentations), dga.n_augs), (6, 6))
        self.assertFalse(dga.has_all_augmentations())
        with self.assertRaisesRegex(ValueError, 'aug_fill_na.*fill_na'):
            dga.homotopy_cardinality()
        with self.assertRaisesRegex(ValueError, 'aug_fill_na.*fill_na'):
            rulings.nrss_check(pd)
        dga.decompress_augmentations()
        self.assertTrue(dga.has_all_augmentations())
        self.assertEqual(dga.homotopy_cardinality().value, 5)
        check = rulings.nrss_check(pd)
        self.assertEqual(check.cardinality.value, 5)
        self.assertTrue(check.agrees(), check)

    def test_refusal_comes_before_the_classes(self):
        """A refused call does not first compute the homotopy classes, for a short list or a homology_max_degree.
        Without any decompressed augmentations the error still says so."""
        trefoil = lch_dga(4, [1, 1, 1], 3)
        trefoil.decompress_augmentations(fill_na=0)
        with self.assertRaisesRegex(ValueError, 'aug_fill_na'):
            trefoil.homotopy_cardinality()
        self.assertIsNone(trefoil.homotopy_classes)
        trefoil.decompress_augmentations()
        trefoil.homology_max_degree = 0
        with self.assertRaisesRegex(ValueError, 'homology_max_degree'):
            trefoil.homotopy_cardinality()
        self.assertIsNone(trefoil.homotopy_classes)
        trefoil.homology_max_degree = None
        trefoil.set_augmentations(decompress=False)
        trefoil.augmentations = None
        with self.assertRaisesRegex(ValueError, 'Set the decompressed augmentations'):
            trefoil.homotopy_cardinality()

    def test_aug_fill_na_in_the_constructor(self):
        """The trefoil over F_3 with aug_fill_na=0 has a short list, which both functions refuse. The unknot has no free
        variables, so its list is complete whatever aug_fill_na is, and both give the same values as without it."""
        trefoil = ll.PlatDiagram(n_strands=4, front_crossings=[1, 1, 1], lazy_lch=True, aug_fill_na=0)
        trefoil.set_lch(coeff_mod=3)
        self.assertEqual(trefoil.lch_dga.n_augs, 6)
        with self.assertRaisesRegex(ValueError, 'aug_fill_na'):
            trefoil.lch_dga.homotopy_cardinality()
        with self.assertRaisesRegex(ValueError, 'aug_fill_na'):
            rulings.nrss_check(trefoil)
        checks = []
        for fill_na in (None, 0):
            unknot = ll.PlatDiagram(n_strands=2, front_crossings=[], lazy_lch=True, aug_fill_na=fill_na)
            unknot.set_lch(coeff_mod=3)
            self.assertEqual(unknot.lch_dga.homotopy_cardinality().value, sympy.Rational(1, 2))
            checks.append(rulings.nrss_check(unknot))
        self.assertEqual(checks[0], checks[1])
        self.assertTrue(checks[1].agrees(), checks[1])

    def test_uncounted_augmentations_are_not_complete(self):
        """has_all_augmentations is False before the augmentations are found and while they are only compressed."""
        pd = ll.PlatDiagram(n_strands=4, front_crossings=[1, 1, 1], lazy_lch=True)
        pd.set_lch(coeff_mod=3, lazy_augs=True, lazy_bilin=True)
        self.assertFalse(pd.lch_dga.has_all_augmentations())
        pd.lch_dga.set_augmentations(decompress=False)
        self.assertEqual(pd.lch_dga.n_augs, 10)
        self.assertFalse(pd.lch_dga.has_all_augmentations())
        with self.assertRaises(ValueError):
            rulings.nrss_check(pd)


class TestAgainstBruteForce(unittest.TestCase):

    def assertClassesPartition(self, classes, n):
        self.assertEqual(sorted(i for members in classes for i in members), list(range(n)))

    def test_rank_test_matches_brute_force(self):
        """On random plats over F_2 and F_3, Z-graded and mod 2, and ungraded over F_2: the linear system finds a
        homotopy exactly when brute force does, and the K it returns satisfies e_1 - e_2 = K d on every generator."""
        cases = [(2, 0, 3, None), (3, 0, 3, None), (3, 2, 3, None), (2, 2, 4, None), (2, 1, 9, 9)]
        for seed, (p, m, max_minus_one, max_generators) in enumerate(cases):
            for crossings, dga in random_plats(seed, 4, max_minus_one, p, m, max_generators):
                augs = dga.augmentations[:6]
                for aug_1, aug_2 in itertools.product(augs, repeat=2):
                    k = homotopy.homotopy(dga, aug_1, aug_2)
                    expected = brute_force_homotopy(dga, aug_1, aug_2)
                    self.assertEqual(k is None, expected is None, (crossings, p, m, aug_1, aug_2))
                    if k is not None:
                        self.assertTrue(is_homotopy(dga, aug_1, aug_2, k), (crossings, p, m, k))

    def test_methods_agree_and_classes_are_equivalence_classes(self):
        """The orbit and pairs methods give the same partition; members of one class are homotopic (both ways) and
        members of different classes are not."""
        cases = [(2, 0), (3, 0), (3, 2), (2, 2), (5, 0)]
        for seed, (p, m) in enumerate(cases, start=10):
            for crossings, dga in random_plats(seed, 4, 3, p, m):
                augs = dga.augmentations
                orbit = homotopy.homotopy_classes(dga, augs, method='orbit')
                self.assertEqual(orbit, homotopy.homotopy_classes(dga, augs, method='pairs'), (crossings, p, m))
                self.assertClassesPartition(orbit, len(augs))
                representatives = [members[0] for members in orbit]
                for members in orbit:
                    for i in members[:3]:
                        self.assertTrue(dga.are_homotopy_equivalent(augs[i], augs[members[0]]))
                        self.assertTrue(dga.are_homotopy_equivalent(augs[members[0]], augs[i]))
                for i, j in itertools.combinations(representatives[:6], 2):
                    self.assertFalse(dga.are_homotopy_equivalent(augs[i], augs[j]), (crossings, p, m))

    def test_stable_tame_isomorphism(self):
        """A twisted stabilization (stable tame isomorphic, so its classes correspond to the original's) of the
        trefoil, m(8_21) and 4_1: coeff_mod times the augmentations, the same number of classes (by pairs, and by
        orbits when the twists leave an order for them), and brute force agrees with the linear system on its pairs,
        which here are often homotopic."""
        n_homotopic = 0
        for name, (p, m), seed in itertools.product(['m3_1', 'm8_21', '4_1'], [(2, 0), (3, 0), (3, 2)], [0, 2]):
            dga = lch_dga(LINKS[name]['n_strands'], LINKS[name]['front_crossings'], p, m)
            twisted = twisted_stabilization(dga, seed)
            self.assertEqual(twisted.n_augs, p * dga.n_augs)
            n_classes = len(homotopy.homotopy_classes(dga, dga.augmentations))
            for method in (None, 'pairs'):
                classes = homotopy.homotopy_classes(twisted, twisted.augmentations, method=method)
                self.assertEqual(len(classes), n_classes, (name, p, m, seed, method))
            for aug_1, aug_2 in itertools.product(twisted.augmentations[:6], repeat=2):
                k = homotopy.homotopy(twisted, aug_1, aug_2)
                self.assertEqual(k is None, brute_force_homotopy(twisted, aug_1, aug_2) is None, (name, p, m, seed))
                if k is not None:
                    self.assertTrue(is_homotopy(twisted, aug_1, aug_2, k))
                    n_homotopic += aug_1 != aug_2
        self.assertGreater(n_homotopic, 50)

    def test_partial_list(self):
        """Classes of part of the augmentations are the classes of all of them restricted to that part."""
        _, dga = random_plats(30, 1, 3, 3)[0]
        whole = homotopy.homotopy_classes(dga, dga.augmentations)
        part = list(range(0, dga.n_augs, 2))
        restricted = [[part.index(i) for i in members if i in part] for members in whole]
        self.assertEqual(homotopy.homotopy_classes(dga, [dga.augmentations[i] for i in part]),
                         [members for members in restricted if members])

    def test_orbits_with_a_handle(self):
        """Six components through one 1-handle: the classes found as orbits are those found pair by pair."""
        pd = ll.PlatDiagram(n_strands=8, front_crossings=[], num_strands_per_handle=[4],
                            orientation_flips=[True, True, False, False, True, False])
        pd.set_lch(lazy_bilin=True)
        dga = pd.lch_dga
        orbits = homotopy.homotopy_classes(dga, dga.augmentations, method='orbit')
        self.assertEqual((dga.n_augs, len(orbits)), (8, 3))
        self.assertEqual(orbits, homotopy.homotopy_classes(dga, dga.augmentations, method='pairs'))


class TestInvariance(unittest.TestCase):

    @staticmethod
    def class_profile(pd, p, m):
        """{linearized polynomial: number of homotopy classes} of the LCH DGA regraded mod m."""
        dga = lch_dga(pd.n_strands, pd.front_crossings, p, m)
        dga.set_homotopy_classes()
        profile = {}
        for members in dga.homotopy_classes:
            poly = dga.bilin_poincare_poly(dga.augmentations[members[0]], dga.augmentations[members[0]])
            profile[poly] = profile.get(poly, 0) + 1
        return profile

    def test_grid_cyclic_permutations(self):
        """Cyclically permuting the columns or rows of a grid diagram is a Legendrian isotopy (Ozsvath-Szabo-Thurston,
        arXiv:math/0611841), so the plats of the permuted grids have the same homotopy classes, counted by
        linearized polynomial."""
        self.check_cyclic_permutations(NG_PLATS[:4], [(2, 0), (3, 0), (2, 1)])

    @pytest.mark.slow
    def test_grid_cyclic_permutations_all(self):
        """test_grid_cyclic_permutations on every grid of NG_PLATS, Z-graded over F_2 and F_3."""
        self.check_cyclic_permutations(NG_PLATS, [(2, 0), (3, 0)])

    def check_cyclic_permutations(self, plats, fields_and_gradings):
        for name, _, _, x, o, _ in plats:
            n = len(x)
            grids = [(x, o), (x[1:] + x[:1], o[1:] + o[:1]), ([v % n + 1 for v in x], [v % n + 1 for v in o])]
            for p, m in fields_and_gradings:
                profiles = [self.class_profile(ll.PlatDiagram.from_grid(X=a, O=b, lazy_lch=True), p, m)
                            for a, b in grids]
                self.assertEqual(profiles[1], profiles[0], (name, p, m))
                self.assertEqual(profiles[2], profiles[0], (name, p, m))


class TestNRSS(unittest.TestCase):

    def test_ng_atlas_and_links_json(self):
        """Ng-Rutherford-Shende-Sivek's identities on the knots with rot 0 in NG_ATLAS and links.json, over F_2 and
        F_3: the three sides always agree. Classes with dim LCH_1 > 1 take |Aut| from the augmentation category
        (aug_category); the DGA alone, without it, leaves their cardinality as None."""
        plats = [(n, c) for _, n, c, _ in NG_ATLAS] + [(LINKS[k]['n_strands'], LINKS[k]['front_crossings'])
                                                         for k in ('m3_1', '4_1', '6_1', 'm5_2_1', 'm6_1_2')]
        n_needing_aut = 0
        for (n_strands, crossings), q in itertools.product(plats, (2, 3)):
            pd = ll.PlatDiagram(n_strands=n_strands, front_crossings=crossings, lazy_lch=True)
            if pd.n_components != 1 or pd.knots[0]['rot'] != 0:
                continue
            pd.set_lch(coeff_mod=q, lazy_augs=True, lazy_bilin=True)
            solver_alone(pd.lch_dga)    # with no ruling the default solver would take the count 0 from the rulings
            check = rulings.nrss_check(pd)
            self.assertTrue(check.agrees(), (crossings, q, check))
            n_needing_aut += pd.lch_dga.homotopy_cardinality().value is None
        self.assertGreater(n_needing_aut, 3)

    def test_m9_45_over_f3(self):
        """NRSS's m(9_45) over F_3: 90 augmentations in 10 classes."""
        dga = lch_dga(*M9_45_2, coeff_mod=3)
        dga.set_homotopy_classes()
        self.assertEqual((dga.n_augs, dga.n_homotopy_classes), (90, 10))


M8_21, FIGURE_EIGHT = ((LINKS[name]['n_strands'], LINKS[name]['front_crossings']) for name in ('m8_21', '4_1'))

# (name, plat, p, #Aug, {linearized polynomial: number of homotopy classes}), Z-graded
CLASS_COUNTS = [
    ('unknot', (2, []), 2, 1, {'q': 1}),
    ('trefoil', (4, [1, 1, 1]), 2, 5, {'q + 2': 5}),
    ('trefoil', (4, [1, 1, 1]), 3, 10, {'q + 2': 10}),
    ('m(8_21)', M8_21, 2, 16, {'q + 2': 6, '2*q + 4 + 1/q': 4}),
    ('m(8_21)', M8_21, 3, 51, {'q + 2': 14, '2*q + 4 + 1/q': 9}),
    ('m(8_21)', M8_21, 5, 235, {'q + 2': 42, '2*q + 4 + 1/q': 25}),
    ('4_1', FIGURE_EIGHT, 3, 3, {'2*q + 1/q': 1}),
    ('m(9_45)', M9_45_2, 2, 20, {'q + 2': 3, 'q**2 + 2*q + 2 + 1/q + q**-2': 2}),
    ('m(9_45)', M9_45_2, 3, 90, {'q + 2': 7, 'q**2 + 2*q + 2 + 1/q + q**-2': 3}),
    ('mirror of m(9_45)', legendrian_mirror(M9_45_2), 2, 20, {'q + 2': 3, 'q**2 + 2*q + 2 + 1/q + q**-2': 2}),
    ('mirror of m(9_45)', legendrian_mirror(M9_45_2), 3, 90, {'q + 2': 7, 'q**2 + 2*q + 2 + 1/q + q**-2': 3}),
]


class TestClassCounts(unittest.TestCase):
    """homotopy.homotopy_class_counts (Ng-Rutherford-Shende-Sivek, arXiv:1511.06724v1, Corollary 11)."""

    def test_values(self):
        """The table, and the same counts from the classes that homotopy_classes lists."""
        for name, plat, p, n_augs, expected in CLASS_COUNTS:
            dga = lch_dga(*plat, p)
            self.assertEqual(dga.n_augs, n_augs, (name, p))
            counts = homotopy.homotopy_class_counts(dga)
            self.assertEqual(counts, {sympy.sympify(poly): n for poly, n in expected.items()}, (name, p))
            members = [dga.augmentations[c[0]] for c in homotopy.homotopy_classes(dga, dga.augmentations)]
            self.assertEqual(Counter(dga.bilin_poincare_poly(e, e) for e in members), counts, (name, p))

    def test_compressed(self):
        """Over F_2 compressed augmentations are enough, and aug_fill_na does not change the counts."""
        expected = homotopy.homotopy_class_counts(lch_dga(*M8_21, 2))
        pd = ll.PlatDiagram(*M8_21, lazy_lch=True, aug_fill_na=0)
        pd.set_lch(coeff_mod=2, lazy_bilin=True)
        self.assertFalse(pd.lch_dga.has_all_augmentations())
        self.assertEqual(homotopy.homotopy_class_counts(pd.lch_dga), expected)
        pd.set_lch(coeff_mod=2, lazy_augs=True, lazy_bilin=True)
        pd.lch_dga.set_augmentations(decompress=False)
        self.assertEqual(homotopy.homotopy_class_counts(pd.lch_dga), expected)
        self.assertIsNone(pd.lch_dga.augmentations)

    def counts_without_recounting(self, dga):
        """homotopy_class_counts, where computing a linearized polynomial again raises an error."""
        with mock.patch.object(algebra.DGA, 'linearized_poincare_counts', side_effect=AssertionError), \
                mock.patch.object(algebra.DGA, 'bilin_poincare_poly', side_effect=AssertionError):
            return homotopy.homotopy_class_counts(dga)

    def test_polynomials_that_are_there(self):
        """The same counts from the polynomials in bilin_polys, which are then not computed again."""
        for name, plat, p, _, expected in CLASS_COUNTS:
            with self.subTest(name=name, p=p):
                dga = lch_dga(*plat, p)
                dga.lin_only = True
                dga.set_all_bilin()
                self.assertEqual(self.counts_without_recounting(dga),
                                 {sympy.sympify(poly): n for poly, n in expected.items()})

    def test_polynomials_of_a_shortened_list(self):
        """A list of augmentations that somebody shortens still has polynomials for every augmentation, and is not
        counted: over F_3 this is refused, and over F_2 the compressed augmentations give the full counts."""
        for p in (2, 3):
            dga = lch_dga(*M8_21, p)
            dga.set_all_bilin()
            expected = homotopy.homotopy_class_counts(dga)
            dga.augmentations = dga.augmentations[:-1]
            self.assertTrue(dga.has_all_polynomials())
            if p == 2:
                self.assertEqual(homotopy.homotopy_class_counts(dga), expected)
            else:
                with self.assertRaisesRegex(ValueError, 'needs all the augmentations'):
                    homotopy.homotopy_class_counts(dga)

    def test_polynomials_that_are_not_counted(self):
        """Polynomials of some pairs only, and those of an old pickle, which does not say what they are, are computed
        again."""
        for p in (2, 3):
            expected = homotopy.homotopy_class_counts(lch_dga(*M8_21, p))
            dga = lch_dga(*M8_21, p)
            dga.set_all_bilin()
            del dga.bilin_polys[0, 0]
            self.assertEqual(homotopy.homotopy_class_counts(dga), expected)
            dga.set_all_bilin()
            dga.bilin_polys = dict.fromkeys(dga.bilin_polys, sympy.Integer(0))
            dga.pickle_format = 1
            self.assertEqual(homotopy.homotopy_class_counts(dga), expected)

    def test_nonzero_rotation_number(self):
        """A knot with rot -2 has no Z-graded augmentations."""
        for p in (2, 3):
            self.assertEqual(homotopy.homotopy_class_counts(lch_dga(4, [0, 1, 2], p)), {})

    def test_rank_to_degree_minus_one(self):
        """Chords in degrees 2, 1, 1, 0, 0, 0, -1 with ranks d_2 = 1, d_1 = 1 and d_0 = 1 have dim H_0 = 1."""
        gradings = [2, 1, 1, 0, 0, 0, -1]
        self.assertEqual(homotopy.rank_to_degree_minus_one(gradings, {0: 1}), 1)
        self.assertEqual(homotopy.rank_to_degree_minus_one([-1, -2], {-1: 1, -2: 1}), 0)
        with self.assertRaisesRegex(ArithmeticError, 'degree 1 would have rank -1'):
            homotopy.rank_to_degree_minus_one(gradings, {1: 2})

    def test_not_a_multiple(self):
        with pytest.MonkeyPatch.context() as patch:
            patch.setattr(homotopy, 'rank_to_degree_minus_one', lambda gradings, homology: 1)
            with self.assertRaisesRegex(ArithmeticError, 'not a multiple'):
                homotopy.homotopy_class_counts(lch_dga(4, [1, 1, 1], 2))

    def test_refusals(self):
        def refused(message, dga):
            with self.assertRaisesRegex(ValueError, message):
                homotopy.homotopy_class_counts(dga)

        refused('grading_mod 0.*use homotopy_classes', lch_dga(4, [1, 1, 1], 2, grading_mod=2))
        refused('isomorphism_classes', lch_dga(4, [1, 1], 2))
        spectral = lch_dga(4, [1, 1, 1], 2)
        spectral.spec_poly = True
        refused('without spec_poly', spectral)
        handle = ll.PlatDiagram(2, [0], num_strands_per_handle=[2], lazy_lch=True)
        handle.set_lch(coeff_mod=2, lazy_bilin=True)
        self.assertEqual(handle.n_components, 1)
        refused('without homology_max_degree', handle.lch_dga)
        partial = lch_dga(4, [1, 1, 1], 3)
        partial.decompress_augmentations(fill_na=0)
        refused('aug_fill_na', partial)
        for p in (2, 3):
            unset = ll.PlatDiagram(4, [1, 1, 1], lazy_lch=True)
            unset.set_lch(coeff_mod=p, lazy_augs=True, lazy_bilin=True)
            refused('set_augmentations', unset.lch_dga)


if __name__ == '__main__':
    unittest.main()
