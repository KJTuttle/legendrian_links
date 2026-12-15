"""Checks of rulings.py, the rho-graded ruling polynomials, against facts that do not come from it: hand counts, a
brute-force search over every choice of switches, Ng's Legendrian knot atlas, the Etnyre-Ng-Vertesi count for twist
knots, invariance under Legendrian isotopy, and the number of augmentations the DGA code finds (Henry-Rutherford)."""
import itertools
import logging
import random
import unittest
from collections import Counter
from fractions import Fraction

import legendrian_links as ll
from legendrian_links import algebra, atlas, rulings
from legendrian_links.data import LINKS

logging.disable(logging.INFO)


def plat(n_strands, front_crossings, **kwargs):
    return ll.PlatDiagram(n_strands=n_strands, front_crossings=front_crossings, **kwargs)


def kinked(n_strands, front_crossings, at_start):
    """A front Reidemeister I move: a new eye past the last strand, whose nearer strand crosses the old last strand."""
    kink = [n_strands - 1]
    return n_strands + 2, kink + front_crossings if at_start else front_crossings + kink


def rhos(pd, top=6):
    """The gradings rho <= top at which rho-graded rulings are defined: rho divides 2 r(L)."""
    period = rulings.grading_period(pd)
    return [r for r in range(top + 1) if (r == 0 and period == 0) or (r and period % r == 0)]


def brute_force_ruling_polynomial(pd, rho):
    """Every choice of switches, kept when the strands end paired as the plat closes them. A ruling pairs the strands
    at each x into the two sides of its eyes. A crossing may be a switch only if its degree (the grading of its LCH
    generator) is 0 mod rho, its strands are not partners and their eyes are nested or disjoint (not interlaced)."""
    n, front_crossings = pd.n_strands, pd.front_crossings
    if pd.lch_dga is None:
        pd.set_lch(lazy_augs=True, lazy_bilin=True)
    degree = {g.x: g.grading for g in pd.lch_generators}
    plat_pairs = tuple(i ^ 1 for i in range(n))
    counts = Counter()
    for switches in itertools.product([False, True], repeat=len(front_crossings)):
        partner, ok = plat_pairs, True
        for k, (a, switch) in enumerate(zip(front_crossings, switches, strict=True)):
            b = a + 1
            if partner[a] == b:
                ok = False
                break
            if switch:
                graded = degree[k + 1] % rho == 0 if rho else degree[k + 1] == 0
                low, high = sorted((a, partner[a]))
                if not graded or (low < b < high) != (low < partner[b] < high):
                    ok = False
                    break
            else:
                crossed = list(partner)
                crossed[a], crossed[b] = partner[b], partner[a]
                crossed[partner[a]], crossed[partner[b]] = b, a
                partner = tuple(crossed)
        if ok and partner == plat_pairs:
            counts[sum(switches) - n // 2 + pd.n_components] += 1
    return dict(sorted(counts.items()))


def random_plats(seed, count, max_crossings=9):
    """Random plats of 4 or 6 strands, knots and links."""
    rng = random.Random(seed)
    output = []
    for _ in range(count):
        n = rng.choice([4, 6])
        output.append((n, [rng.randrange(n - 1) for _ in range(rng.randrange(1, max_crossings + 1))]))
    return output


# Ng's Legendrian knot atlas (arXiv:1010.3997 and its enhanced tables), plats drawn from its grid diagrams: the full
# rho-graded ruling polynomials it lists, {rho: {exponent of z: coefficient}}. The full rho-graded polynomial is the
# sum of the atlas's primitive entries at the multiples of rho.
NG_ATLAS = [
    ('51-2', 10, [1, 2, 3, 4, 5, 6, 7, 8, 0, 4, 8, 2, 6, 8, 7, 6, 5, 4, 3, 2, 1], {3: {1: 1}}),
    ('m(52)-1', 6, [1, 2, 0, 2, 0, 1, 3, 4, 2, 3, 3, 1], {0: {0: 1}, 2: {0: 1, 2: 1}}),
    ('m(61)-1', 8, [1, 2, 0, 2, 0, 1, 3, 4, 2, 3, 5, 6, 4, 5, 1, 5, 3], {0: {0: 1}, 3: {0: 1, 2: 1}}),
    ('71-2', 8, [1, 2, 0, 2, 1, 1, 0, 2, 1, 3, 4, 2, 3, 5, 6, 4, 5, 3, 1, 5], {3: {1: 1}}),
    ('71-3', 14, [1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 0, 4, 8, 12, 2, 6, 10, 12, 11, 10, 9, 8, 7, 6, 5, 4, 3, 2,
                  1], {5: {1: 1}}),
    ('m(72)-1', 10, [1, 2, 0, 2, 0, 1, 3, 4, 2, 3, 5, 6, 4, 5, 7, 8, 6, 7, 3, 7, 5, 1], {0: {0: 1}, 4: {0: 1, 2: 1}}),
    ('m(31)-1', 4, [1, 2, 0, 2, 0, 2, 1], {0: {0: 2, 2: 1}}),
    ('41-1', 4, [1, 2, 0, 2, 0, 1, 1], {0: {0: 1}, 1: {0: 1, 2: 1}}),
    ('m(51)-1', 4, [1, 2, 0, 0, 2, 0, 0, 2, 1], {0: {0: 3, 2: 4, 4: 1}}),
    ('m(52)-2', 4, [1, 2, 0, 2, 0, 1, 1, 0, 2, 2, 1], {0: {0: 1, 2: 1}}),
    ('61-1', 4, [1, 2, 0, 0, 2, 0, 0, 1, 1], {0: {0: 1}, 1: {0: 1, 2: 3, 4: 1}}),
    ('62-1', 4, [1, 2, 2, 0, 1, 1, 0, 2, 0, 1, 1], {0: {}, 1: {2: 1}}),
    ('74-1', 10, [1, 2, 0, 3, 4, 2, 3, 1, 2, 4, 3, 5, 6, 4, 5, 2, 0, 1, 7, 8, 6, 7, 5, 6, 4, 5, 3, 4, 2, 3, 5, 7, 3,
                  1], {0: {}, 2: {2: 1}}),
    ('74-2', 8, [1, 2, 0, 3, 4, 2, 3, 1, 2, 4, 3, 2, 0, 1, 5, 6, 4, 5, 3, 4, 2, 3, 5, 6, 4, 3, 5, 1, 5, 4, 6, 5, 3],
     {0: {}, 2: {2: 1}}),
]

# Etnyre-Ng-Vertesi (arXiv:1002.2400) twist knots K_{z+,z-} of type K_{-6} = m(7_2) with tb 1, rot 0: a clasp and a
# twist box of 4 letters Z or S, z+ Z's at even places and z- at odd places. Proof of Prop 3.6: with
# k = z+ + z- + 1 - n (n = 3 here), there are 2 rho-graded rulings when rho divides 2k and 1 otherwise.
TWIST_KNOTS = [
    ((0, 0), 12, [9, 7, 5, 3, 1, 9, 8, 10, 9, 7, 6, 8, 7, 5, 4, 6, 5, 3, 2, 4, 3, 1, 1]),
    ((1, 0), 12, [7, 9, 10, 8, 9, 7, 7, 6, 8, 7, 9, 8, 10, 9, 5, 3, 1, 7, 6, 8, 7, 5, 4, 6, 5, 3, 2, 4, 3, 1, 1]),
    ((0, 1), 12, [7, 5, 9, 10, 8, 9, 7, 8, 6, 7, 5, 9, 8, 10, 9, 5, 4, 6, 5, 7, 6, 8, 7, 3, 1, 5, 4, 6, 5, 3, 2, 4,
                  3, 1, 1]),
    ((1, 1), 12, [5, 7, 8, 6, 7, 9, 10, 8, 9, 5, 7, 7, 6, 8, 7, 9, 8, 10, 9, 5, 4, 6, 5, 7, 6, 8, 7, 3, 1, 5, 4, 6, 5,
                  3, 2, 4, 3, 1, 1]),
    ((2, 0), 12, [5, 7, 8, 6, 7, 5, 5, 4, 6, 5, 7, 6, 8, 7, 9, 8, 10, 9, 3, 7, 8, 6, 7, 5, 6, 4, 5, 3, 7, 6, 8, 7, 3,
                  2, 4, 3, 5, 4, 6, 5, 1, 3, 2, 4, 3, 1, 1]),
    ((2, 1), 12, [3, 5, 6, 4, 5, 7, 8, 6, 7, 9, 10, 8, 9, 3, 5, 7, 7, 6, 8, 7, 9, 8, 10, 9, 5, 4, 6, 5, 7, 6, 8, 7, 3,
                  2, 4, 3, 5, 4, 6, 5, 1, 3, 2, 4, 3, 1, 1]),
]


def augmentation_count(pd, q, rho):
    """Number of rho-graded augmentations over F_q, summed over every value +-1 of each t_j. (The DGA code fixes
    t_j = -1. Henry-Rutherford count augmentations with any epsilon(t_j) in F_q^*, and F_2^*, F_3^* are {1, -1}.)"""
    pd.set_lch(coeff_mod=q, lazy_augs=True, lazy_bilin=True)
    base = pd.lch_dga
    gradings = {g: int(v) % rho if rho else int(v) for g, v in base.gradings.items()}
    ts = list(base.coefficient_subs)
    total = 0
    # 1/t must stay a sign: t = 2 over F_3 would make 1/t the rational 1/2
    for signs in itertools.product([1] if q == 2 else [1, -1], repeat=len(ts)):
        dga = algebra.DGA(gradings=gradings, differentials=base.differentials, coeff_mod=q, grading_mod=rho,
                          coefficient_subs=dict(zip(ts, signs, strict=True)),
                          coefficient_gradings=base.coefficient_gradings, lazy_augs=True, lazy_bilin=True)
        dga.set_aug_data()
        dga.set_augmentations(decompress=False)
        total += dga.n_augs
    return total, gradings


def chi_star(gradings):
    """Ng-Sabloff's chi* = sum_{k >= 0} (-1)^k a_k + sum_{k < 0} (-1)^(k+1) a_k, a_k = number of generators of
    degree k."""
    a = Counter(gradings.values())
    return sum((-1) ** k * n if k >= 0 else (-1) ** (k + 1) * n for k, n in a.items())


def power_of(q, x):
    """k with x = q^k, or None."""
    k = 0
    while x > 1 and x.numerator % q == 0:
        x, k = x / q, k + 1
    while x < 1 and x.denominator % q == 0:
        x, k = x * q, k - 1
    return k if x == 1 else None


class TestRulingPolynomial(unittest.TestCase):

    def test_hand_examples(self):
        # Unknot, max tb
        self.assertEqual(plat(2, []).ruling_polynomial(0), {0: 1})
        # Right trefoil, tb 1: one ruling with three switches, two with one
        for rho in (0, 1, 2):
            self.assertEqual(plat(4, [1, 1, 1]).ruling_polynomial(rho), {0: 2, 2: 1})
        # A stabilized unknot (rot -1): no rulings, and Z-graded rulings are not defined
        stabilized = plat(4, [0, 1])
        self.assertEqual(stabilized.knots[0]['rot'], -1)
        self.assertIsNone(stabilized.ruling_polynomial(0))
        self.assertEqual(stabilized.ruling_polynomial(1), {})
        self.assertEqual(stabilized.ruling_polynomial(2), {})
        self.assertIsNone(stabilized.ruling_polynomial(3))
        # Hopf link H_0: z^2 + 1 ungraded (Capovilla-Searle-Pan, arXiv:2608.18255); its Z-graded polynomial depends
        # on the Maslov potentials of the two components, which set the degrees of the two crossings
        hopf = plat(4, [1, 1])
        self.assertEqual(hopf.n_components, 2)
        self.assertEqual(hopf.ruling_polynomial(1), {0: 1, 2: 1})
        self.assertEqual(rulings.crossing_degrees(hopf), [-1, 1])
        self.assertEqual(hopf.ruling_polynomial(0), {0: 1})
        self.assertEqual(rulings.crossing_degrees(hopf, maslov_shifts=[1, 0]), [0, 0])
        self.assertEqual(hopf.ruling_polynomial(0, maslov_shifts=[1, 0]), {0: 1, 2: 1})

    def test_disjoint_union_multiplies(self):
        """A trefoil next to an unknot: same polynomial as the trefoil (the unknot's is 1)."""
        union = plat(6, [1, 1, 1])
        self.assertEqual(union.n_components, 2)
        self.assertEqual(union.ruling_polynomial(0), {0: 2, 2: 1})

    def test_one_handles_not_done(self):
        pd = ll.PlatDiagram(n_strands=2, front_crossings=[], num_strands_per_handle=[2])
        with self.assertRaises(NotImplementedError):
            pd.ruling_polynomial(1)

    def test_matches_brute_force(self):
        """The sweep agrees with a search over every choice of switches, on knots and links, at every grading."""
        cases = [(LINKS[name]['n_strands'], LINKS[name]['front_crossings'])
                 for name in ['m3_1', '4_1', '6_1', 'm5_2_1']]
        cases += random_plats(seed=7, count=60, max_crossings=12)
        for n, front_crossings in cases:
            pd = plat(n, front_crossings)
            for rho in rhos(pd):
                self.assertEqual(pd.ruling_polynomial(rho), brute_force_ruling_polynomial(pd, rho),
                                 f"{n} strands, {front_crossings}, rho = {rho}")

    def test_ng_atlas(self):
        for name, n, front_crossings, polynomials in NG_ATLAS:
            pd = plat(n, front_crossings)
            for rho, expected in polynomials.items():
                self.assertEqual(pd.ruling_polynomial(rho), expected, f"{name}, rho = {rho}")

    def test_twist_knots(self):
        for (z_plus, z_minus), n, front_crossings in TWIST_KNOTS:
            pd = plat(n, front_crossings)
            self.assertEqual((pd.knots[0]['tb'], pd.knots[0]['rot']), (1, 0))
            k = z_plus + z_minus + 1 - 3
            for rho in (0, 1, 2, 3, 4, 6):
                divides = k == 0 if rho == 0 else (2 * k) % rho == 0
                self.assertEqual(pd.ruling_polynomial(rho), {0: 1, 2: 1} if divides else {0: 1},
                                 f"K_{z_plus},{z_minus}, rho = {rho}")

    def test_invariant_under_kinks(self):
        """A front Reidemeister I move at either end is a Legendrian isotopy."""
        for n, front_crossings in random_plats(seed=11, count=30):
            pd = plat(n, front_crossings)
            for at_start in (True, False):
                moved = plat(*kinked(n, front_crossings, at_start))
                for rho in rhos(pd):
                    self.assertEqual(pd.ruling_polynomial(rho), moved.ruling_polynomial(rho),
                                     f"{n} strands, {front_crossings}, rho = {rho}, at_start = {at_start}")

    def test_mirror(self):
        """Reflecting the front left to right (mirror=True) keeps the ruling polynomial."""
        for n, front_crossings in random_plats(seed=13, count=30):
            pd, mirrored = plat(n, front_crossings), plat(n, front_crossings, mirror=True)
            for rho in rhos(pd):
                self.assertEqual(pd.ruling_polynomial(rho), mirrored.ruling_polynomial(rho), f"{front_crossings}")


class TestHenryRutherford(unittest.TestCase):
    """Henry-Rutherford (arXiv:1308.4662, Thm 1.1): the number of rho-graded augmentations over F_q is
    q^(K/2) * sum over rulings of z^e at z = q^(1/2) - q^(-1/2), with e the ruling's exponent and K depending only on
    the DGA's generators; for rho = 0 and 1, K = chi* + (number of components), as Ng-Sabloff (arXiv:math/0503168,
    Thm 2) have for knots over Z/2. (Written out, the sum is sum c (q - 1)^e q^(-e/2).)"""

    CASES = [(4, [1, 1, 1]), (4, [1, 2, 0, 2, 0, 1, 1]), (4, [0, 1]), (6, [1, 1, 1]), (6, [3]), (4, [1, 1]), 'L2a1_1',
             'L4a1_1']

    def test_counts(self):
        for case in self.CASES:
            pd = atlas.plat(case) if isinstance(case, str) else plat(*case)
            for rho in rhos(pd, top=4):
                polynomial = pd.ruling_polynomial(rho)
                for q in (2, 3):
                    count, gradings = augmentation_count(pd, q, rho)
                    name = f"{case}, rho = {rho}, q = {q}"
                    if not polynomial:
                        self.assertEqual(count, 0, name)
                        continue
                    # count = q^((K - d)/2) T with T = sum c (q - 1)^e q^((d - e)/2), d the top exponent
                    d = max(polynomial)
                    total = sum(c * (q - 1) ** e * q ** ((d - e) // 2) for e, c in polynomial.items())
                    k = power_of(q, Fraction(count ** 2, total ** 2))
                    self.assertIsNotNone(k, f"{name}: {count} augmentations, {polynomial}")
                    if rho in (0, 1):
                        self.assertEqual(k + d, chi_star(gradings) + pd.n_components, name)
                    self.assertGreater(rulings.henry_rutherford_number(polynomial, q), 0, name)
