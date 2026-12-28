"""Checks of rulings.py, the rho-graded ruling polynomials, against facts that do not come from it: hand counts, a
brute-force search over every choice of switches, Ng's Legendrian knot atlas, the Etnyre-Ng-Vertesi count for twist
knots, invariance under Legendrian isotopy, and the number of augmentations the DGA code finds (Henry-Rutherford)."""
import doctest
import itertools
import logging
import random
import time
import unittest
from collections import Counter
from fractions import Fraction
from math import comb

import pytest

import legendrian_links as ll
from legendrian_links import algebra, atlas, rulings
from legendrian_links.data import LINKS
from legendrian_links.utils import SweepLimitError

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


def handle_plat(n_strands, front_crossings, handles, **kwargs):
    """A plat whose top sum(handles) strands go through 1-handles, handles[k] strands through the k-th."""
    return plat(n_strands, front_crossings, num_one_handle=len(handles), num_strands_per_handle=handles, **kwargs)


def handle_end_pairings(n_strands, handles):
    """Leverson's Definition 2.11 (1) and (5), read directly: every fixed-point-free involution of the handle
    positions that keeps each strand in its handle, with the cusp strands below paired as the plat's cusps pair them."""
    h = sum(handles)
    handle_of = [k for k, n in enumerate(handles) for _ in range(n)]
    cusps = tuple(h + ((k - h) ^ 1) for k in range(h, n_strands))
    return [p + cusps for p in itertools.permutations(range(h))
            if all(p[p[i]] == i != p[i] and handle_of[p[i]] == handle_of[i] for i in range(h))]


def brute_force_handle_rulings(pd, rho):
    """Leverson's normal rulings (arXiv:1510.06071, Definition 2.11) of a plat with 1-handles, as (start pairing,
    indices of the switched crossings), by a depth-first search over every choice of switches from every start.

    sigma_m is sigma_{m-1} conjugated by the transposition of the crossing's positions, or the same when the crossing
    is switched (3); the crossing strands are never partners (3); a switch is graded and meets one of the three
    inequalities of (4); the ruling ends with the pairing it started with (Remark 2.12). Graded also asks that paired
    handle strands i < j have |c^0_ij| = 0 mod rho (rulings._graded_end_pairing). Degrees are the LCH gradings."""
    if pd.lch_dga is None:
        pd.set_lch(lazy_augs=True, lazy_bilin=True)
    degree = {g.x: g.grading for g in pd.lch_generators}
    c0_degree = {(i, j): g.grading for (p, i, j, _), g in pd.handle_generators.items() if p == 0}
    graded = (lambda d: d % rho == 0) if rho else (lambda d: d == 0)
    crossings = pd.front_crossings
    found = []

    def search(k, sigma, switched, start):
        if k == len(crossings):
            if sigma == start:
                found.append((start, tuple(switched)))
            return
        low, high = crossings[k], crossings[k] + 1
        if sigma[low] == high:
            return
        swap = {low: high, high: low}
        search(k + 1, tuple(swap.get(sigma[swap.get(i, i)], sigma[swap.get(i, i)]) for i in range(len(sigma))),
               switched, start)
        a, b = sigma[low], sigma[high]
        if graded(degree[k + 1]) and (b < a < low or (a < low and high < b) or high < b < a):
            search(k + 1, sigma, [*switched, k], start)

    for start in handle_end_pairings(pd.n_strands, pd.num_strands_per_handle):
        if all(graded(c0_degree[(i, j)]) for i, j in enumerate(start[:sum(pd.num_strands_per_handle)]) if i < j):
            search(0, start, [], start)
    return found


def polynomial_of(found, pd):
    """The ruling polynomial, in the convention of rulings.py, of the rulings brute_force_handle_rulings found."""
    right_cusps = (pd.n_strands - sum(pd.num_strands_per_handle)) // 2
    return dict(sorted(Counter(len(s) - right_cusps + pd.n_components for _, s in found).items()))


def random_handle_plats(seed, count, max_crossings=10, handle_choices=((2,), (2,), (4,), (2, 2), (3,), (1, 1), (2, 4))):
    """Random small plats with 1-handles: (n_strands, front_crossings, handles, orientation_flips)."""
    rng = random.Random(seed)
    output = []
    for _ in range(count):
        handles = list(rng.choice(handle_choices))
        n = sum(handles) + rng.choice([0, 2, 2, 4])
        front_crossings = [rng.randrange(n - 1) for _ in range(rng.randrange(1, max_crossings + 1))]
        output.append((n, front_crossings, handles, [rng.random() < 0.5 for _ in range(n)]))
    return output


def leverson_example_2_5(**kwargs):
    """Leverson's Example 2.5 (Figure 6), a 3-component link in #^2(S^1 x S^2) whose handles have 4 and 2 strands,
    redrawn as a plat. Her front has one left and one right cusp near the top, at positions 1, 2 and 0, 1 of 8. The
    plat starts with its cusp at the bottom and moves it up past the five strands above (two crossings each, a
    Legendrian Reidemeister II move), then has her eight crossings in order, then moves her right cusp down to the
    bottom past six strands."""
    up = [c for p in (5, 4, 3, 2, 1) for c in (p, p + 1)]
    figure_6 = [0, 2, 0, 1, 5, 4, 6, 5]  # a1-a4 by the cusps, then a6-a9 between strands 3, 4 and 1bar, 2bar
    down = [c for p in range(6) for c in (p + 1, p)]
    return handle_plat(8, up + figure_6 + down, [4, 2], **kwargs)


# Leverson's Maslov potentials m(1), ..., m(4), m(1bar), m(2bar) of Example 2.5, from those of leverson_example_2_5
LEVERSON_POTENTIALS = [2, 1, 0, -1, 0, -1]
LEVERSON_SHIFTS = [2, 0, -1]


def gompf_4(n_strands, front_crossings, handles):
    """Gompf move 4 (Leverson, Figure 9) on the cusp just below the last handle: its two strands go through the
    handle instead, and the cusp moves to the right end of the handle, which as a plat is a left cusp at the bottom
    whose strands cross up past the strands that end at right cusps."""
    rise = [c for p in range(n_strands - 1, sum(handles) - 1, -1) for c in (p, p + 1)]
    return n_strands + 2, front_crossings + rise, handles[:-1] + [handles[-1] + 2]


def gompf_6(n_strands, front_crossings, handles):
    """Gompf move 6 (Figure 9) for the cusp just below the last handle, as two plats: the cusp above the handle
    strands with its lower strand crossing down past them (moved there from the bottom by Reidemeister II moves), and
    the cusp below them with its upper strand crossing up past them."""
    h, k = sum(handles), handles[-1]
    up = [c for p in range(h - 1, h - k - 1, -1) for c in (p, p + 1)]
    above = up + list(range(h - k + 1, h + 1)) + front_crossings
    below = list(range(h - 1, h - k - 1, -1)) + front_crossings
    return above, below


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


def count_exponent(polynomial, count, q):
    """(k, d) with count^2 = q^k T^2, or (None, d): count = q^((K - d)/2) T with T = sum c (q - 1)^e q^((d - e)/2), d
    the top exponent of the (nonzero) ruling polynomial, K = k + d."""
    d = max(polynomial)
    total = sum(c * (q - 1) ** e * q ** ((d - e) // 2) for e, c in polynomial.items())
    return power_of(q, Fraction(count ** 2, total ** 2)), d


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
        for rho in (3, 4, 6):  # these do not divide 2
            self.assertIsNone(stabilized.ruling_polynomial(rho), rho)
        # With rot -2, rho has to divide 4
        twice = plat(6, [3, 1, 4, 0])
        self.assertEqual(twice.knots[0]['rot'], -2)
        self.assertEqual([rho for rho in range(7) if twice.ruling_polynomial(rho) is not None], [1, 2, 4])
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

    def test_one_handle_alone(self):
        """Two strands through a handle, nothing else: two circles, paired with each other and no switches, so z^2 (1 in
        Leverson's convention). Z-graded only when the upper potential is one more than the lower."""
        pd = handle_plat(2, [], [2])
        self.assertEqual(pd.n_components, 2)
        self.assertEqual(pd.ruling_polynomial(1), {2: 1})
        potentials = rulings.handle_strand_potentials(pd)
        for shift in range(-2, 3):
            expected = {2: 1} if potentials[0] + shift - potentials[1] == 1 else {}
            self.assertEqual(pd.ruling_polynomial(0, maslov_shifts=[shift, 0]), expected, f"shift {shift}")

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

    def test_reverse_front(self):
        """Reflecting the front left to right (reverse_front=True) keeps the ruling polynomial."""
        for n, front_crossings in random_plats(seed=13, count=30):
            pd, mirrored = plat(n, front_crossings), plat(n, front_crossings, reverse_front=True)
            for rho in rhos(pd):
                self.assertEqual(pd.ruling_polynomial(rho), mirrored.ruling_polynomial(rho), f"{front_crossings}")

    def test_lazy_disks(self):
        """Rulings need the front and its Maslov potentials, but no disks."""
        for rho in (0, 1, 2):
            lazy = ll.PlatDiagram(n_strands=4, front_crossings=[1, 1, 1], lazy_disks=True)
            full = ll.PlatDiagram(n_strands=4, front_crossings=[1, 1, 1])
            self.assertEqual(lazy.ruling_polynomial(rho), full.ruling_polynomial(rho))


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
                    k, d = count_exponent(polynomial, count, q)
                    self.assertIsNotNone(k, f"{name}: {count} augmentations, {polynomial}")
                    if rho in (0, 1):
                        self.assertEqual(k + d, chi_star(gradings) + pd.n_components, name)
                    self.assertGreater(rulings.henry_rutherford_number(polynomial, q), 0, name)


class TestRulingsWithHandles(unittest.TestCase):
    """Leverson's normal rulings of links in #^k(S^1 x S^2) (arXiv:1510.06071, Section 2.7), checked against a direct
    search, her Example 2.5, Corollary 4.3 and invariance under Legendrian isotopy (Theorem 1.2)."""

    def test_end_pairings(self):
        self.assertEqual(rulings.end_pairings(4), [(1, 0, 3, 2)])
        self.assertEqual(rulings.end_pairings(6, [4]), [(1, 0, 3, 2, 5, 4), (2, 3, 0, 1, 5, 4), (3, 2, 1, 0, 5, 4)])
        self.assertEqual(rulings.end_pairings(4, [2, 2]), [(1, 0, 3, 2)])
        for n, handles in [(4, [2]), (6, [4]), (8, [2, 4]), (8, [6]), (10, [4, 4])]:
            self.assertEqual(sorted(rulings.end_pairings(n, handles)), sorted(handle_end_pairings(n, handles)))
        with self.assertRaises(ValueError):
            rulings.end_pairings(5, [2])

    def test_matches_brute_force(self):
        """The sweep agrees with a direct search over every choice of switches and start, at every grading."""
        cases = random_handle_plats(seed=17, count=300)
        with_rulings = 0
        for n, front_crossings, handles, flips in cases:
            pd = handle_plat(n, front_crossings, handles, orientation_flips=flips)
            for rho in rhos(pd):
                polynomial = pd.ruling_polynomial(rho)
                self.assertEqual(polynomial, polynomial_of(brute_force_handle_rulings(pd, rho), pd),
                                 f"{n} strands, {front_crossings}, handles {handles}, flips {flips}, rho = {rho}")
                with_rulings += bool(polynomial)
        self.assertGreater(with_rulings, 30)  # the comparison is not only of empty polynomials

    def test_leverson_example_2_5(self):
        pd = leverson_example_2_5()
        self.assertEqual(pd.n_components, 3)
        self.assertEqual([pd.rotation_number_with_handles(k) for k in range(3)], [0, 0, 0])
        self.assertEqual(rulings.handle_strand_potentials(pd, LEVERSON_SHIFTS), LEVERSON_POTENTIALS)
        # her degrees: |a1| = |a2| = |a3| = 0, |a4| = 1 by the cusps; |a6| = -1, |a7| = |a8| = 0, |a9| = 1
        self.assertEqual(rulings.crossing_degrees(pd, LEVERSON_SHIFTS)[10:18], [0, 0, 0, 1, -1, 0, 0, 1])
        # Example 2.15 (2.17 when published): z^-1 + z in her convention, j = switches - right cusps; ours adds
        # the 3 components
        for rho in (0, 1, 2, 3):
            self.assertEqual(pd.ruling_polynomial(rho, LEVERSON_SHIFTS), {2: 1, 4: 1}, f"rho = {rho}")
        # Figure 8: both rulings pair 1 with 2, 3 with 4 and 1bar with 2bar at the handles; one has no switches and
        # the other switches at two of her crossings by the cusps (positions 10-13 of the plat word)
        oriented = leverson_example_2_5(orientation_flips=[False, True, False])  # these potentials make it Z-graded
        self.assertEqual(oriented.ruling_polynomial(0), {2: 1, 4: 1})
        found = sorted(brute_force_handle_rulings(oriented, 0), key=lambda r: len(r[1]))
        self.assertEqual([start for start, _ in found], [(1, 0, 3, 2, 5, 4, 7, 6)] * 2)
        self.assertEqual(found[0][1], ())
        self.assertEqual(len(found[1][1]), 2)
        self.assertTrue(set(found[1][1]) <= set(range(10, 14)))

    def test_odd_handles_have_no_rulings(self):
        """Corollary 4.3: a handle with an odd number of strands has no augmentations, so no rulings."""
        for n, front_crossings, handles, flips in random_handle_plats(seed=19, count=40,
                                                                      handle_choices=((3,), (1, 1), (2, 3), (5,))):
            pd = handle_plat(n, front_crossings, handles, orientation_flips=flips)
            for rho in rhos(pd):
                self.assertEqual(pd.ruling_polynomial(rho), {}, f"{front_crossings}, handles {handles}")

    def test_cotangent_bundles(self):
        """The T*T^2 knot (Etgu-Lekili, arXiv:1703.04515, Fig. 9) and its genus-2 sum: one ruling each, in every
        grading, so their symplectic homology is not zero (Leverson, Corollary 1.4)."""
        from test_surgery_laurent import surface_plat, t_star_t2
        t2 = t_star_t2()
        self.assertEqual(polynomial_of(brute_force_handle_rulings(t2, 0), t2), {2: 1})
        for pd, expected in [(t2, {2: 1}), (surface_plat(2), {4: 1})]:
            for rho in (0, 1, 2, 3):
                self.assertEqual(pd.ruling_polynomial(rho), expected, f"{pd.num_strands_per_handle}, rho = {rho}")

    def polynomials(self, pd, rho):
        """The rho-graded ruling polynomial for a knot. For a link, the set of its polynomials over the Maslov
        potentials: they depend only on how far apart the potentials of the components are, and are the same once
        those are farther apart than the degrees in the diagram, so shifts of all but the first component in [-4, 4]
        give every one for these small diagrams. Links of more than 3 components are compared at rho = 1 only."""
        if pd.n_components == 1:
            return pd.ruling_polynomial(rho)
        if pd.n_components > 3:
            return pd.ruling_polynomial(1)
        shifts = itertools.product(range(-4, 5), repeat=pd.n_components - 1)
        return {str(pd.ruling_polynomial(rho, maslov_shifts=[0, *shift])) for shift in shifts}

    def assert_same_polynomials(self, pd, moved, name):
        self.assertEqual(pd.n_components, moved.n_components, name)
        for rho in rhos(pd):
            self.assertEqual(self.polynomials(pd, rho), self.polynomials(moved, rho), f"{name}, rho = {rho}")

    def test_invariant_under_isotopy(self):
        """Theorem 1.2: Gompf moves 4, 5 and 6 (Figure 9), Legendrian Reidemeister I and III moves of the cusp
        strands, and both together."""
        rng = random.Random(23)
        cases = random_handle_plats(seed=29, count=60, handle_choices=((2,), (4,), (2, 2), (2, 4)))
        for n, front_crossings, handles, flips in cases:
            pd = handle_plat(n, front_crossings, handles, orientation_flips=flips)
            name = f"{n} strands, {front_crossings}, handles {handles}"
            # Gompf 5: a crossing of two strands of the last handle, next to the handle at the left or at the right
            i = sum(handles) - 2
            # orientation_flips is per component; plats with more strands ignore the extra entries
            flips = flips + [False] * 4
            self.assert_same_polynomials(handle_plat(n, [i] + front_crossings, handles, orientation_flips=flips),
                                         handle_plat(n, front_crossings + [i], handles, orientation_flips=flips),
                                         f"Gompf 5, {name}")
            if n == sum(handles):
                continue  # the moves below need a cusp
            moved = handle_plat(*gompf_4(n, front_crossings, handles), orientation_flips=flips)
            self.assert_same_polynomials(pd, moved, f"Gompf 4, {name}")
            above, below = gompf_6(n, front_crossings, handles)
            self.assert_same_polynomials(handle_plat(n, above, handles, orientation_flips=flips),
                                         handle_plat(n, below, handles, orientation_flips=flips), f"Gompf 6, {name}")
            for at_start in (True, False):
                self.assert_same_polynomials(
                    pd, handle_plat(*kinked(n, front_crossings, at_start), handles, orientation_flips=flips),
                    f"kink, {name}")
            # Reidemeister III: i, i + 1, i <-> i + 1, i, i + 1, here on new strands below, after a kink
            n2, kinked_crossings = kinked(n, front_crossings, at_start=False)
            j = rng.randrange(len(kinked_crossings) + 1)
            braid = handle_plat(n2 + 2, kinked_crossings[:j] + [n2 - 2, n2 - 1, n2 - 2] + kinked_crossings[j:],
                                handles, orientation_flips=flips)
            braided = handle_plat(n2 + 2, kinked_crossings[:j] + [n2 - 1, n2 - 2, n2 - 1] + kinked_crossings[j:],
                                  handles, orientation_flips=flips)
            self.assert_same_polynomials(braid, braided, f"Reidemeister III, {name}")


class TestHandleRulingsAndAugmentations(unittest.TestCase):
    """Leverson's Theorem 1.3: a Z-graded augmentation to a field exists if and only if a Z-graded normal ruling
    does. Our augmentation search with handles is exact for existence (it keeps every generator of degree 0 and 1)."""

    def assert_rulings_iff_augmentations(self, cases):
        """Checks every case with rot 0; returns how many have Z-graded rulings."""
        n_with = 0
        for name, pd in cases:
            if rulings.grading_period(pd):
                continue
            has_ruling = bool(pd.ruling_polynomial(0))
            n_with += has_ruling
            for q in (2, 3):
                count, _ = augmentation_count(pd, q, 0)
                self.assertEqual(count > 0, has_ruling, f"{name}, q = {q}: {count} augmentations")
        return n_with

    def test_examples(self):
        from test_handle_augmentations import EXAMPLES
        from test_surgery_laurent import t_star_t2
        cases = [(str(e), handle_plat(n, fc, hs, orientation_flips=fl)) for e in EXAMPLES for n, fc, hs, fl in [e]]
        # with these orientations Example 2.5 has rulings, with the default ones it has none
        cases += [(f"Example 2.5, flips {flips}", leverson_example_2_5(orientation_flips=flips))
                  for flips in ([False, True, False], [False, False, False])]
        cases.append(('T*T^2', t_star_t2()))
        self.assertEqual(self.assert_rulings_iff_augmentations(cases), len(EXAMPLES) + 2)

    @pytest.mark.slow
    def test_random_plats(self):
        """Example 2.5 with every orientation, and random plats with rot 0, as many with Z-graded rulings as
        without."""
        cases = [(f"Example 2.5, flips {flips}", leverson_example_2_5(orientation_flips=list(flips)))
                 for flips in itertools.product([False, True], repeat=3)]
        wanted = {True: 15, False: 15}
        for c in random_handle_plats(seed=31, count=2000, max_crossings=8):
            pd = handle_plat(c[0], c[1], c[2], orientation_flips=c[3])
            if rulings.grading_period(pd) == 0 and wanted[has := bool(pd.ruling_polynomial(0))]:
                wanted[has] -= 1
                cases.append((str(c), pd))
        self.assertEqual(wanted, {True: 0, False: 0})
        self.assertGreaterEqual(self.assert_rulings_iff_augmentations(cases), 15)


def partitions(n, largest=None):
    """The partitions of n, each as a tuple in decreasing order."""
    if n == 0:
        yield ()
        return
    for first in range(min(n, largest or n), 0, -1):
        for rest in partitions(n - first, first):
            yield (first, *rest)


def matrices(row_sums, column_sums):
    """Every matrix of nonnegative integers with these row and column sums, as a list of rows."""
    if not row_sums:
        if not any(column_sums):
            yield []
        return
    for row in itertools.product(*(range(c + 1) for c in column_sums)):
        if sum(row) == row_sums[0]:
            for rest in matrices(row_sums[1:], [c - v for c, v in zip(column_sums, row, strict=True)]):
                yield [list(row), *rest]


def rutherford_polynomial(lam, mu):
    """Rutherford's 2-graded ruling polynomial of A_lambda A_-mu in S^1 x S^2 (arXiv:1206.5437, Theorem 4.6):
    z^(2lk - l - k) sum over matrices (b_ij) with row sums lambda and column sums mu of prod <b_ij>, with
    <m> = sum_{k < m} C(m + k, 2k + 1) z^(2k) and <0> = z^-2, in his convention j = switches - right cusps."""
    def bracket(m):
        return Counter({-2: 1}) if m == 0 else Counter({2 * k: comb(m + k, 2 * k + 1) for k in range(m)})

    def times(p, q):
        product = Counter()
        for (e, c), (f, d) in itertools.product(p.items(), q.items()):
            product[e + f] += c * d
        return product

    total = Counter()
    for matrix in matrices(list(lam), list(mu)):
        term = Counter({0: 1})
        for b in itertools.chain(*matrix):
            term = times(term, bracket(b))
        total.update(term)
    shift = 2 * len(lam) * len(mu) - len(lam) - len(mu)
    return {e + shift: c for e, c in sorted(total.items()) if c}


def rutherford_plat(lam, mu):
    """A_lambda A_-mu as a plat through one handle: A_m is the closure of the braid sigma_1 ... sigma_{m-1} on m
    strands through the handle, oriented left to right, A_-m the same reversed, and products are stacked."""
    blocks = [*lam, *mu]
    n = sum(blocks)
    starts = [sum(blocks[:i]) for i in range(len(blocks))]
    front_crossings = [c for start, m in zip(starts, blocks, strict=True) for c in range(start, start + m - 1)]
    pd = handle_plat(n, front_crossings, [n])
    flips = [False] * pd.n_components
    for start in starts[len(lam):]:
        flips[pd.get_line_segment_by_left_xy(x=0, y=start).knot_label] = True
    return handle_plat(n, front_crossings, [n], orientation_flips=flips)


class TestRutherfordS1xS2(unittest.TestCase):
    """Rutherford's 2-graded rulings of Legendrian links in S^1 x S^2 (arXiv:1206.5437, Section 4): pairs reverse the
    orientation, which for rho = 2 is the pair condition of rulings._graded_end_pairing. With one handle Leverson's
    condition (5) always holds, so the two definitions agree."""

    def test_examples_4_7(self):
        self.assertEqual(rutherford_polynomial((1,), (1,)), {0: 1})
        self.assertEqual(rutherford_polynomial((2,), (2,)), {0: 2, 2: 1})
        self.assertEqual(rutherford_polynomial((1, 1), (2,)), {1: 1})

    def test_theorem_4_6(self):
        """Every A_lambda A_-mu with |lambda| + |mu| <= 7; ours has the extra z^(components)."""
        for a, b in itertools.product(range(1, 7), repeat=2):
            if a + b > 7:
                continue
            for lam, mu in itertools.product(partitions(a), partitions(b)):
                pd = rutherford_plat(lam, mu)
                self.assertEqual(pd.n_components, len(lam) + len(mu))
                expected = {e + pd.n_components: c for e, c in rutherford_polynomial(lam, mu).items()}
                self.assertEqual(pd.ruling_polynomial(2), expected, f"lambda = {lam}, mu = {mu}")


# (n_strands, front_crossings), rho, the switches of all rulings in order. Worked out by hand or by the search of
# listed_by_search, except that the three rulings of the trefoil are those of docs/figures/trefoil_rulings.svg
FIGURE_EIGHT = (4, [1, 2, 2, 0, 0, 1, 1])
EIGHT_STRANDS = (8, [1, 2, 3, 4, 2, 3, 5, 6, 0, 4, 1, 3, 0, 6, 4, 1, 0, 6, 5, 3, 2, 4, 3, 2, 1])
M8_21 = (LINKS['m8_21']['n_strands'], LINKS['m8_21']['front_crossings'])
M10_132_V = (LINKS['m10_132_v']['n_strands'], LINKS['m10_132_v']['front_crossings'])
LISTS = [
    ((4, [1, 1, 1]), 0, [(1, 2, 3), (1,), (3,)]), ((4, [1, 1, 1]), 1, [(1, 2, 3), (1,), (3,)]),
    (FIGURE_EIGHT, 0, [(7,)]), (FIGURE_EIGHT, 1, [(3, 4, 7), (7,)]),
    (M8_21, 0, [(1, 2, 3, 7), (1, 3, 4, 8), (1, 3), (1, 8), (3, 7)]),
    (M8_21, 1, [(1, 2, 3, 7), (1, 3, 4, 8), (1, 3, 5, 6), (1, 3), (1, 8), (3, 7)]),
    (EIGHT_STRANDS, 0, [(10, 12, 13, 14, 15), (10, 14, 15), (12, 13, 14)]),
    ((4, [1, 1]), 0, [()]), ((4, [1, 1]), 1, [(1, 2), ()]), ((2, []), 0, [()]), ((2, []), 1, [()]),
    (M10_132_V, 0, []), (M10_132_V, 1, []), ((4, [0, 1]), 1, []),
]


def eyes_of(ruling):
    return [''.join('.ABCDEFGH'[eye] for eye in eyes) for eyes in ruling.eyes]


def position(eyes, i):
    """How the eyes of the places i and i + 1 lie, by the definition: P has the places p1 < p2, and Q q1 < q2."""
    (p1, p2), (q1, q2) = ([k for k, eye in enumerate(eyes) if eye == eyes[j]] for j in (i, i + 1))
    if (p1, p2) == (q1, q2):
        return 'partners'
    if p2 < q1 or q2 < p1:
        return 'disjoint'
    return 'nested' if (p1 < q1 and q2 < p2) or (q1 < p1 and p2 < q2) else 'interlaced'


def listed_by_search(n, front_crossings, degrees, rho):
    """All sets of crossings, those with a switch at an earlier crossing first, that are the switches of a ruling: as
    (switches, the eyes before each crossing and at the right end)."""
    found = []
    for choice in itertools.product([True, False], repeat=len(front_crossings)):
        eyes = [[k // 2 + 1 for k in range(n)]]
        for i, degree, switch in zip(front_crossings, degrees, choice, strict=True):
            here = eyes[-1]
            how = position(here, i)
            if how == 'partners' or (switch and (how == 'interlaced' or (degree if rho == 0 else degree % rho))):
                break
            eyes.append(list(here) if switch else [*here[:i], here[i + 1], here[i], *here[i + 2:]])
        else:
            if all(eyes[-1][k] == eyes[-1][k + 1] for k in range(0, n, 2)):
                found.append((tuple(k for k, switch in enumerate(choice, 1) if switch), tuple(map(tuple, eyes))))
    return found


def small_plats(seed, count, max_crossings=11):
    """Random plats with 2 to 8 strands, knots and links. A crossing is often at the place of the one before it, as
    plats without such twists rarely have rulings."""
    rng = random.Random(seed)
    for _ in range(count):
        n = rng.choice([2, 4, 4, 6, 6, 8])
        front_crossings = []
        for _ in range(rng.randrange(max_crossings + 1)):
            is_twist = front_crossings and rng.random() < 0.65
            front_crossings.append(front_crossings[-1] if is_twist else rng.randrange(n - 1))
        yield n, front_crossings


class TestNormalRulings(unittest.TestCase):
    """The list of the rulings."""

    def test_lists(self):
        for (n, front_crossings), rho, expected in LISTS:
            with self.subTest(front_crossings=front_crossings, rho=rho):
                pd = plat(n, front_crossings, lazy_disks=True)
                found = rulings.normal_rulings(pd, rho)
                self.assertEqual([ruling.switches for ruling in found.rulings], expected)
                self.assertEqual((found.number, found.is_complete), (len(expected), True))
                self.assertEqual(found.degrees, tuple(rulings.crossing_degrees(pd)))
                self.assertEqual(Counter(ruling.power for ruling in found.rulings), pd.ruling_polynomial(rho))

    def test_docstrings(self):
        result = doctest.testmod(rulings)
        self.assertGreater(result.attempted, 0)
        self.assertEqual(result.failed, 0)

    def test_powers(self):
        """The trefoil has z^2 + 2 (Chongchitmate and Ng's atlas, m(3_1)), and the unknot 1."""
        for (n, front_crossings), powers in (((4, [1, 1, 1]), [2, 0, 0]), ((2, []), [0])):
            found = rulings.normal_rulings(plat(n, front_crossings, lazy_disks=True))
            self.assertEqual([ruling.power for ruling in found.rulings], powers)

    def test_eyes_of_a_figure_eight_knot(self):
        found = rulings.normal_rulings(plat(*FIGURE_EIGHT, lazy_disks=True), rho=1)
        self.assertEqual(found.degrees, (0, 1, -1, 1, -1, 0, 0))
        first, second = found.rulings
        self.assertEqual(eyes_of(first), ['AABB', 'ABAB', 'ABBA', 'ABBA', 'ABBA', 'BABA', 'BBAA', 'BBAA'])
        self.assertEqual([position(eyes, i) for eyes, i in zip(first.eyes[:-1], FIGURE_EIGHT[1], strict=True)],
                         ['disjoint', 'interlaced', 'nested', 'nested', 'nested', 'interlaced', 'disjoint'])
        self.assertEqual(first.power, 2)
        self.assertEqual(eyes_of(second), ['AABB', 'ABAB', 'ABBA', 'ABAB', 'BAAB', 'ABAB', 'AABB', 'AABB'])

    def test_eight_strands(self):
        found = rulings.normal_rulings(plat(*EIGHT_STRANDS, lazy_disks=True), rho=1)
        self.assertEqual(found.number, 14)
        self.assertEqual(found.rulings[0].switches, (9, 10, 11, 12, 13, 14, 15, 16, 17))
        self.assertEqual(found.rulings[-1].switches, (12, 13, 14))

    def test_potentials_of_a_link(self):
        """The Hopf link: the shift of a component changes the degrees, and with them the graded rulings."""
        hopf = plat(4, [1, 1], lazy_disks=True)
        self.assertEqual(rulings.normal_rulings(hopf).degrees, (-1, 1))
        found = rulings.normal_rulings(hopf, maslov_shifts=[1, 0])
        self.assertEqual((found.degrees, [ruling.switches for ruling in found.rulings]), ((0, 0), [(1, 2), ()]))
        with self.assertRaises(ValueError):
            rulings.normal_rulings(hopf, maslov_shifts=[1])

    def test_refused(self):
        stabilized = plat(4, [0, 1], lazy_disks=True)
        with self.assertRaisesRegex(ValueError, r'rho = 0: rho has to divide 2 rot .* \[-1\]'):
            rulings.normal_rulings(stabilized)
        for given, message in (({'rho': -1}, 'rho must be >= 0'), ({'rho': 1, 'max_rulings': 0}, 'max_rulings')):
            with self.assertRaisesRegex(ValueError, message):
                rulings.normal_rulings(stabilized, **given)
        with self.assertRaisesRegex(ValueError, 'without 1-handles'):
            rulings.normal_rulings(handle_plat(2, [], [2]), rho=1)

    def test_max_rulings(self):
        twelve = plat(4, [1] * 12, lazy_disks=True)
        everything = rulings.normal_rulings(twelve, rho=1, max_rulings=1000)
        self.assertEqual((everything.number, everything.is_complete), (233, True))
        self.assertEqual(everything.rulings[0].switches, tuple(range(1, 13)))
        for limit in (1, 100, 232, 233, 234):
            found = rulings.normal_rulings(twelve, rho=1, max_rulings=limit)
            self.assertEqual(found.rulings, everything.rulings[:limit])
            self.assertEqual((found.number, found.is_complete), (233, limit >= 233))

    def test_very_many_rulings(self):
        """The rulings that are not listed cost no time."""
        long = plat(4, [1] * 60, lazy_disks=True)
        start = time.perf_counter()
        found = rulings.normal_rulings(long, rho=1)
        self.assertLess(time.perf_counter() - start, 1)
        self.assertEqual((found.number, len(found.rulings)), (2504730781961, 100))
        self.assertEqual(found.rulings[0].switches, tuple(range(1, 61)))

    def test_max_pairings(self):
        """Both sweeps have the limit: with one pairing less than the larger one needs, the error names the argument."""
        for n, front_crossings in ((4, [1] * 12), EIGHT_STRANDS, FIGURE_EIGHT):
            pd = plat(n, front_crossings, lazy_disks=True)
            front = rulings.ruling_front(pd, 1)
            start, = rulings.end_pairings(n)
            count, close = rulings._PairingLimit(None), rulings._PairingLimit(None)
            count.add(1)
            rulings._sweep(front, start, count, 1)
            rulings._closing_pairings(front, start, close)
            needed = max(count.kept, close.kept)
            self.assertEqual(rulings.normal_rulings(pd, 1, max_pairings=needed), rulings.normal_rulings(pd, 1))
            with self.assertRaisesRegex(SweepLimitError, 'max_pairings') as raised:
                rulings.normal_rulings(pd, 1, max_pairings=needed - 1)
            self.assertEqual(raised.exception.limit, 'max_pairings')

    def test_against_all_sets_of_crossings(self):
        n_rulings = n_links = 0
        for n, front_crossings in small_plats(seed=1, count=200):
            pd = plat(n, front_crossings, lazy_disks=True)
            for rho in rhos(pd, top=2):
                found = rulings.normal_rulings(pd, rho, max_rulings=10 ** 6)
                expected = listed_by_search(n, front_crossings, rulings.crossing_degrees(pd), rho)
                self.assertEqual([(ruling.switches, ruling.eyes) for ruling in found.rulings], expected)
                self.assertEqual(found.number, len(expected))
                n_rulings += len(expected)
                n_links += pd.n_components > 1 and len(expected) > 1
        self.assertGreater(n_rulings, 200)
        self.assertGreater(n_links, 10)

    def test_turned_around(self):
        """The plat read from right to left and upside down has the same rulings, with the crossings renumbered."""
        n_rulings = 0
        for n, front_crossings in small_plats(seed=2, count=150):
            pd = plat(n, front_crossings, lazy_disks=True)
            turned = plat(n, [n - 2 - i for i in reversed(front_crossings)], lazy_disks=True)
            m = len(front_crossings)
            for rho in rhos(pd, top=1):
                front = rulings.ruling_front(pd, rho)._replace(front_crossings=tuple(turned.front_crossings))
                front = front._replace(degrees=front.degrees[::-1])
                start, = rulings.end_pairings(n)
                other = {ruling.switches: ruling.power
                         for ruling in rulings._listed(front, start, rulings._PairingLimit(None))}
                if rho == 1:
                    found = rulings.normal_rulings(turned, 1, max_rulings=10 ** 6)
                    self.assertEqual({ruling.switches: ruling.power for ruling in found.rulings}, other)
                mine = rulings.normal_rulings(pd, rho, max_rulings=10 ** 6).rulings
                self.assertEqual({tuple(m + 1 - t for t in reversed(ruling.switches)): ruling.power for ruling in mine},
                                 other)
                n_rulings += len(mine)
        self.assertGreater(n_rulings, 200)
