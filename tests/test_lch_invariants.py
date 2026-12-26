"""Checks of the LCH augmentations and linearized homology against facts that do not come from this code: a brute-force
search, published answers, theorems about Legendrian knots, and invariance under Legendrian isotopy.

Everything is at t = -1 (where the code computes augmentations), and over Z/2 unless a test says otherwise."""
import functools
import itertools
import json
import random
import unittest
from collections import Counter

import sympy

import legendrian_links as ll
from helpers import solver_alone
from legendrian_links import algebra
from legendrian_links.algebra import DEGREE_VAR as q
from legendrian_links.data import LINKS

# Knots from links.json that take well under a second each
FAST_KNOTS = ['m3_1', '4_1', '6_1', 'm5_2_1', 'm6_1_2', 'm8_21']


def plat(n_strands, front_crossings, coeff_mod=2, lazy_augs=False, lazy_bilin=False, **kwargs):
    pd = ll.PlatDiagram(n_strands=n_strands, front_crossings=front_crossings, lazy_disks=False, lazy_lch=True,
                        lazy_rsft=True, **kwargs)
    pd.set_lch(lazy_augs=lazy_augs, lazy_bilin=lazy_bilin, coeff_mod=coeff_mod)
    return pd


def link(name, **kwargs):
    data = LINKS[name]
    return plat(data['n_strands'], data['front_crossings'], **kwargs)


@functools.cache
def full_link(name, coeff_mod=2):
    """link(name) with augmentations and bilinearized homology, shared by the tests that only read it."""
    return link(name, coeff_mod=coeff_mod)


def comparable(augmentations, dga):
    """Augmentations as sorted JSON strings, with every generator present (0 off degree 0)."""
    return sorted(json.dumps({str(g): int(aug.get(g, 0)) % dga.coeff_mod for g in dga.symbols}, sort_keys=True)
                  for aug in augmentations)


def brute_force_augmentations(dga):
    """Every map from the generators to Z/p that is 0 off degree 0 and kills each differential at the DGA's
    coefficient_subs."""
    p = dga.coeff_mod
    degree_0 = [g for g in dga.symbols if dga.gradings[g] == 0]
    others = {g: 0 for g in dga.symbols if dga.gradings[g] != 0}
    expressions = [sympy.sympify(d.expression) for d in dga.specialized_differentials.values()]
    found = []
    for values in itertools.product(range(p), repeat=len(degree_0)):
        aug = {**others, **dict(zip(degree_0, values, strict=True))}
        if all(int(e.xreplace(aug)) % p == 0 for e in expressions):
            found.append(aug)
    return found


def chi_star(dga):
    """Ng-Sabloff's chi*_0 = sum_{k >= 0} (-1)^k a_k + sum_{k < 0} (-1)^(k+1) a_k, a_k = number of generators of
    degree k."""
    a = Counter(dga.gradings[g] for g in dga.symbols)
    return sum((-1) ** k * n if k >= 0 else (-1) ** (k + 1) * n for k, n in a.items())


def graded_ruling_switch_counts(n_strands, front_crossings, crossing_degrees):
    """The number of switches s(R) of each 0-graded normal ruling R of the plat front, found by trying every choice
    of switches. Strands are numbered 0 to n_strands - 1 and each crossing k swaps strands
    front_crossings[k] and front_crossings[k] + 1. A ruling pairs the strands at each x into the two sides of its
    eyes; the left (and right) cusps of a plat pair 0 with 1, 2 with 3 and so on. A crossing may be a switch only if
    it has degree 0 and the two eyes meeting there are nested or disjoint (not interlaced), and the two strands of a
    crossing may never be partners."""
    plat_pairs = tuple(i ^ 1 for i in range(n_strands))
    counts = []

    def extend(k, partner, switches):
        if k == len(front_crossings):
            if partner == plat_pairs:
                counts.append(switches)
            return
        a = front_crossings[k]
        b = a + 1
        if partner[a] == b:
            return
        # Not a switch: the strands cross, so their partners swap
        crossed = list(partner)
        crossed[a], crossed[b] = partner[b], partner[a]
        crossed[partner[a]], crossed[partner[b]] = b, a
        extend(k + 1, tuple(crossed), switches)
        if crossing_degrees[k] == 0:
            low, high = sorted((a, partner[a]))
            if (low < b < high) == (low < partner[b] < high):
                extend(k + 1, partner, switches + 1)

    extend(0, plat_pairs, 0)
    return counts


def ruling_augmentation_count(n_strands, front_crossings, pd):
    """Ng-Sabloff, "The correspondence between augmentations and rulings for Legendrian knots", arXiv:math/0503168,
    Theorem 2 (rho = 0): each 0-graded ruling R of a plat of a knot with rotation number 0 corresponds to
    2^((theta(R) + chi*)/2) augmentations to Z/2, where theta(R) = (number of right cusps) - s(R), and every
    augmentation corresponds to one ruling."""
    # The crossing at position k of the front is the generator {k+1} (x = k + 1); the right cusps come after
    degree = {g.x: g.grading for g in pd.lch_generators}
    crossing_degrees = [degree[k + 1] for k in range(len(front_crossings))]
    exponents = [n_strands // 2 - s + chi_star(pd.lch_dga)
                 for s in graded_ruling_switch_counts(n_strands, front_crossings, crossing_degrees)]
    assert all(e % 2 == 0 and e >= 0 for e in exponents), exponents
    return sum(2 ** (e // 2) for e in exponents)


def random_knot_plats(seed, count):
    """Random plats of one component with rotation number 0 (the theorem above needs rot = 0)."""
    rng = random.Random(seed)
    found = []
    while len(found) < count:
        n = rng.choice([4, 6])
        front_crossings = [rng.randrange(n - 1) for _ in range(rng.randrange(2, 11))]
        pd = plat(n, front_crossings, lazy_augs=True, lazy_bilin=True)
        if pd.n_components == 1 and pd.knots[0]['rot'] == 0:
            found.append((n, front_crossings))
    return found


def kinked(n_strands, front_crossings, at_start):
    """A front Reidemeister I move: a new eye past the last strand, whose nearer strand crosses the old last strand.
    It is a Legendrian isotopy."""
    kink = [n_strands - 1]
    return n_strands + 2, kink + front_crossings if at_start else front_crossings + kink


class TestAugmentations(unittest.TestCase):

    def test_matches_brute_force(self):
        """The augmentations found are exactly the ones a search over every assignment of 0 and 1 to the degree-0
        generators finds. This checks both that each one kills every differential and that none is missed."""
        for name in FAST_KNOTS + ['K9_46', 'K10_140_2', 'polyfillable']:
            dga = link(name, lazy_bilin=True).lch_dga
            expected = comparable(brute_force_augmentations(dga), dga)
            self.assertEqual(comparable(dga.augmentations, dga), expected, name)
            self.assertEqual(dga.n_augs, len(expected), name)

    def test_no_z_graded_augmentations_when_rot_is_nonzero(self):
        """A knot with nonzero rotation number has no Z-graded augmentations: one would send t, of degree -2 rot, to a
        unit, but an augmentation is zero on every element of nonzero degree."""
        for n_strands, front_crossings, rot in [(2, [0], -1), (8, [4, 1, 0, 3, 0, 2, 5], 2)]:
            pd = ll.PlatDiagram(n_strands=n_strands, front_crossings=front_crossings, lazy_lch=True)
            pd.set_lch()
            self.assertEqual([k['rot'] for k in pd.knots], [rot], front_crossings)
            self.assertEqual(pd.lch_dga.n_augs, 0, front_crossings)

    def test_rulings_predict_augmentation_count(self):
        """Ng-Sabloff's count of augmentations from graded rulings (see ruling_augmentation_count), on the
        knots of links.json with rot = 0, their reversed fronts and 40 random plats. The rulings are found here by a
        search that shares nothing with the augmentation code but the gradings of the crossings."""
        cases = [(LINKS[name]['n_strands'], LINKS[name]['front_crossings'], name)
                 for name in ['m3_1', '4_1', '6_1', 'm5_2_1', 'm6_1_2', 'm8_21', 'K9_46', 'K10_140_2', 'K11n139',
                              'K14n8579', 'm10_132_v', 'm10_132_nv']]
        cases += [(n, list(reversed(fc)), f"reversed front of {name}") for n, fc, name in cases]
        cases += [(n, fc, "random") for n, fc in random_knot_plats(seed=1, count=40)]
        for n, front_crossings, name in cases:
            pd = plat(n, front_crossings, lazy_augs=True, lazy_bilin=True)
            self.assertEqual(pd.knots[0]['rot'], 0, name)
            self.assertEqual(solver_alone(pd.lch_dga).n_augs, ruling_augmentation_count(n, front_crossings, pd),
                             f"{name}: {n} strands, {front_crossings}")

    def test_search_modes_agree(self):
        """The filtered search and the count taken without decompressing agree with the default search."""
        for name in FAST_KNOTS + ['K9_46', 'polyfillable', 'm10_132_nv']:
            dga = solver_alone(link(name, lazy_augs=True, lazy_bilin=True).lch_dga)
            default = comparable(dga.augmentations, dga)
            dga.set_augmentations(filtered=True)
            self.assertEqual(comparable(dga.augmentations, dga), default, f"{name}, filtered")
            dga.set_augmentations(decompress=False)
            self.assertEqual(dga.n_augs, len(default), f"{name}, decompress=False")
            self.assertEqual(comparable(dga.get_decompressed_augmentations(), dga), default, name)

    def test_batch_search_agrees(self):
        """The batch search finds the same augmentations as the default search. It used to leave out generators in
        none of the equations (4_1's {6}, which is free, so 4_1 got 1 augmentation instead of 2), and to stop with
        sympy's CoercionFailed when a later batch met a generator set or left free by an earlier one (m8_21, K9_46,
        polyfillable)."""
        cases = [(name, 2) for name in ['m3_1', '4_1', 'm8_21', 'K9_46', 'polyfillable']]
        # Mod 3 these two have values that refer to other generators, which a later batch must substitute in full
        cases += [('K14n12406', 3), ('K14n22789', 3)]
        for name, coeff_mod in cases:
            dga = link(name, coeff_mod=coeff_mod, lazy_augs=True, lazy_bilin=True).lch_dga
            dga.set_augmentations()
            default = comparable(dga.augmentations, dga)
            for batch_size in (1, 2, 3):
                dga.set_augmentations(batch_size=batch_size)
                self.assertEqual(comparable(dga.augmentations, dga), default,
                                 f"{name} mod {coeff_mod}, batch_size={batch_size}")

    def test_mod_p_matches_brute_force(self):
        """Over Z/3 and Z/5 the augmentations match the brute-force search, and every value is in 0, ..., p - 1.
        SolutionSearchNode._manually_reduce_polys used to solve g + r = 0 as g = r, which is only right mod 2, so 4_1
        got 3 augmentations mod 3 where there were none at t = 1."""
        for coeff_mod in (3, 5):
            for name in ['m3_1', '4_1', 'm5_2_1', 'm6_1_2', 'polyfillable']:
                dga = link(name, coeff_mod=coeff_mod, lazy_bilin=True).lch_dga
                self.assertEqual(comparable(dga.augmentations, dga),
                                 comparable(brute_force_augmentations(dga), dga), f"{name} mod {coeff_mod}")
                self.assertTrue(all(0 <= v < coeff_mod for aug in dga.augmentations for v in aug.values()), name)

    def test_t_is_minus_1(self):
        """Leverson, "Augmentations and rulings of Legendrian knots", arXiv:1403.4982, Theorem 3.1: a Z-graded
        augmentation of a knot to a field sends t to -1. Over Z/3 the brute-force search finds augmentations only at
        t = -1, and the code finds the same ones. For a link that is not so: the 2-component polyfillable has 6
        augmentations at t = (1, 1) besides the 36 at t = (-1, -1), which set_lch(t_values='all') finds."""

        def brute_force_at(dga, values):
            return brute_force_augmentations(algebra.DGA(
                gradings=dga.gradings, differentials=dga.differentials, coeff_mod=dga.coeff_mod,
                lazy_augs=True, lazy_bilin=True, coefficient_subs=values))

        for name in ['m3_1', '4_1', 'm5_2_1', 'm6_1_2']:
            pd = link(name, coeff_mod=3, lazy_bilin=True)
            [t] = pd.t_symbols
            self.assertEqual(brute_force_at(pd.lch_dga, {t: 1}), [], name)
            self.assertGreater(pd.lch_dga.n_augs, 0, name)
            pd.set_lch(coeff_mod=3, lazy_bilin=True, t_values='all')
            self.assertEqual(pd.lch_n_augs_by_t[(1,)], 0, name)
        pd = link('polyfillable', coeff_mod=3, lazy_bilin=True)
        counts = {values: len(brute_force_at(pd.lch_dga, dict(zip(pd.t_symbols, values, strict=True))))
                  for values in itertools.product([1, -1], repeat=2)}
        self.assertEqual(counts, {(1, 1): 6, (1, -1): 0, (-1, 1): 0, (-1, -1): 36})
        self.assertEqual(pd.lch_dga.n_augs, 36)
        pd.set_lch(coeff_mod=3, t_values='all')
        self.assertEqual(pd.lch_n_augs_by_t, counts)
        self.assertEqual(pd.lch_dga.n_augs, 36)
        for values, dga in pd.lch_dgas_by_t.items():
            self.assertEqual(comparable(dga.augmentations, dga),
                             comparable(brute_force_at(dga, dict(zip(pd.t_symbols, values, strict=True))), dga), values)
        self.assertEqual(set(map(str, pd.lch_dgas_by_t[(1, 1)].lin_poly_list)), {'q + 1'})

    def test_t_values(self):
        """Over Z/5 the polyfillable has augmentations at four choices of t, among them t = (2, -2), where t_0 t_1 = 1
        as at (1, 1) and (-1, -1); t_values also takes one choice."""
        pd = link('polyfillable', coeff_mod=5, lazy_bilin=True)
        pd.set_lch(coeff_mod=5, lazy_bilin=True, t_values='all')
        nonzero = {values: n for values, n in pd.lch_n_augs_by_t.items() if n}
        self.assertEqual(nonzero, {(-2, 2): 20, (-1, -1): 150, (1, 1): 20, (2, -2): 20})
        self.assertEqual(len(pd.lch_n_augs_by_t), 16)
        pd.set_lch(coeff_mod=5, lazy_bilin=True, t_values=(2, -2))
        self.assertEqual(pd.lch_dga.n_augs, 20)
        self.assertIsNone(pd.lch_n_augs_by_t)
        with self.assertRaises(ValueError):
            pd.set_lch(coeff_mod=5, lazy_bilin=True, t_values=(1,))

    def test_bad_arguments(self):
        dga = link('m3_1', lazy_augs=True, lazy_bilin=True).lch_dga
        with self.assertRaises(ValueError):
            dga.set_augmentations(batch_size=2, filtered=True)
        with self.assertRaises(ValueError):
            link('m3_1', coeff_mod=0, lazy_augs=True, lazy_bilin=True).lch_dga.set_augmentations()


    def test_fractions_at_other_units(self):
        """d a = 1 + t^-1 for the unknot, so over any field its one augmentation has t = -1, and the unlink's one has
        t = (-1, -1). At t = -2 over F_5, 1 + t^-1 is 1/2 = 3 and not 0. A unit may be written as any integer in its
        class."""
        for n_strands, p in itertools.product((2, 4), (5, 7)):
            pd = ll.PlatDiagram(n_strands=n_strands, front_crossings=[], lazy_lch=True)
            pd.set_lch(coeff_mod=p, lazy_bilin=True, t_values='all')
            counts = {t: n for t, n in pd.lch_n_augs_by_t.items() if n}
            self.assertEqual(counts, {(-1,) * (n_strands // 2): 1}, (n_strands, p))
        for p, t, n_augs in ((5, 4, 1), (5, -2, 0), (3, 2, 1), (3, -2, 0), (2, 3, 1)):
            pd = ll.PlatDiagram(n_strands=2, front_crossings=[], lazy_lch=True)
            pd.set_lch(coeff_mod=p, lazy_bilin=True, t_values=(t,))
            self.assertEqual(pd.lch_dga.n_augs, n_augs, (p, t))


class TestLinearizedHomology(unittest.TestCase):

    @staticmethod
    def _linearized_polys(pd):
        """The linearized Poincare polynomial of each augmentation, in order."""
        dga = pd.lch_dga
        return [sympy.sympify(dga.bilin_polys[(i, i)]) for i in range(dga.n_augs)]

    def assertPolyCounts(self, polys, expected, msg):
        self.assertEqual(Counter(sympy.expand(p) for p in polys), Counter(sympy.expand(p) for p in expected), msg)

    def test_melvin_shrestha(self):
        """Melvin-Shrestha, "The nonuniqueness of Chekanov polynomials", arXiv:math/0411206: the trefoil has 5
        augmentations, each with polynomial t + 2; their K2 = m(8_21) has 16, of which 4 have 2t + 4 + t^-1 and 12
        have t + 2, so two Legendrian knots can share a polynomial while one has another."""
        self.assertPolyCounts(self._linearized_polys(full_link('m3_1')), [q + 2] * 5, 'm3_1')
        self.assertPolyCounts(self._linearized_polys(full_link('m8_21')), [2 * q + 4 + 1 / q] * 4 + [q + 2] * 12,
                              'm8_21')

    def test_chongchitmate_ng_atlas(self):
        """Chongchitmate-Ng, "An atlas of Legendrian knots", arXiv:1010.3997, lists the linearized polynomials of
        4_1 (tb = -3), the first m(5_2) (tb = 1) and the second m(6_1) (tb = -3)."""
        expected = {'4_1': (-3, 2 * q + 1 / q), 'm5_2_1': (1, q ** 2 + q + q ** -2), 'm6_1_2': (-3, 2 * q + 1 / q)}
        for name, (tb, poly) in expected.items():
            pd = full_link(name)
            self.assertEqual((pd.knots[0]['tb'], pd.knots[0]['rot']), (tb, 0), name)
            self.assertGreater(pd.lch_dga.n_augs, 0, name)
            self.assertPolyCounts(self._linearized_polys(pd), [poly] * pd.lch_dga.n_augs, name)

    def test_duality_and_euler_characteristic(self):
        """Every linearized polynomial of a knot is q + p(q) + p(1/q) with p having non-negative integer coefficients
        (Sabloff duality, as stated by Melvin-Shrestha), and its value at q = -1 is tb. Every bilinearized
        polynomial also has value tb at q = -1, since the complex has the same generators. Duality holds over any
        field, so also check Z/3."""
        for name, coeff_mod in [(name, 2) for name in FAST_KNOTS + ['K9_46']] + \
                [(name, 3) for name in ['m3_1', '4_1', '6_1', 'm5_2_1', 'm6_1_2']]:
            pd = full_link(name, coeff_mod)
            tb = pd.knots[0]['tb']
            for p in self._linearized_polys(pd):
                rest = sympy.expand(p - q)
                self.assertEqual(sympy.expand(rest - rest.subs(q, 1 / q)), 0, f"{name} mod {coeff_mod}: {p}")
            for (i, j), p in pd.lch_dga.bilin_polys.items():
                p = sympy.sympify(p)
                coefficients = sympy.Poly(sympy.expand(p * q ** 20), q).coeffs()
                self.assertTrue(all(c.is_integer and c > 0 for c in coefficients), f"{name} mod {coeff_mod}: {p}")
                self.assertEqual(p.subs(q, -1), tb, f"{name} mod {coeff_mod}, augmentations {i}, {j}: {p}")

    def test_isotopy_invariance(self):
        """tb, rot, the set of linearized polynomials, the set of bilinearized polynomials and the normalized
        augmentation count 2^(-chi*/2) #Aug (Ng-Sabloff) are invariants of Legendrian isotopy. Check them under a
        Reidemeister I move at either end, under reversing the orientation and under reverse_front=True, which
        reflects the front in a vertical line, the map (x, y, z) -> (-x, -y, z): rotation by pi about the z-axis.
        The change of coordinates z -> z + xy/2 takes dz - y dx to dz + (x dy - y dx)/2, which every rotation about
        the z-axis preserves, and commutes with this one; so it is the end of a path of contactomorphisms from the
        identity, and a Legendrian isotopy. (The raw count is not invariant: the reversed front of m5_2_1 has 2
        augmentations to its 1.)"""

        def invariants(pd):
            dga = pd.lch_dga
            return ((pd.knots[0]['tb'], pd.knots[0]['rot']), set(map(str, dga.lin_poly_list)),
                    set(map(str, dga.bilin_poly_list)), sympy.nsimplify(dga.n_augs * sympy.sqrt(2) ** -chi_star(dga)))

        for name in ['m3_1', '4_1', '6_1', 'm5_2_1', 'm6_1_2']:
            n, front_crossings = LINKS[name]['n_strands'], LINKS[name]['front_crossings']
            expected = invariants(plat(n, front_crossings))
            moved = {
                'kink at start': plat(*kinked(n, front_crossings, at_start=True)),
                'kink at end': plat(*kinked(n, front_crossings, at_start=False)),
                'reversed': plat(n, front_crossings, orientation_flips=[True]),
                'front reversed': plat(n, front_crossings, reverse_front=True),
            }
            for move, pd in moved.items():
                self.assertEqual(invariants(pd), expected, f"{name}, {move}")


if __name__ == '__main__':
    unittest.main()
