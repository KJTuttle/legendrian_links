"""The sweep of a front that finds the augmentations of its LCH DGA (aug_sweep.py), against hand computations, stated
counts, the solver of the DGA and Henry-Rutherford's formula (HR = arXiv:1308.4662v2)."""
import itertools
import random
import tracemalloc
import unittest
from collections import Counter
from fractions import Fraction

import numpy as np
import pytest

from helpers import solver_alone
from legendrian_links import PlatDiagram, aug_sweep, rulings
from legendrian_links.algebra.linear import Matrix
from legendrian_links.aug_sweep import FrontData, SweepLimitError, plat_count, plat_front
from legendrian_links.data import LINKS
from legendrian_links.disks import DiskCorner
from legendrian_links.lch import t_unit_choices
from test_rulings import TWIST_KNOTS, chi_star, count_exponent, plat, rhos

NO_LIMITS = aug_sweep._Limits(1 << 60, 1 << 60)

TREFOIL = (4, [1, 1, 1])
FIGURE_EIGHT = (4, [1, 2, 2, 0, 0, 1, 1])
M5_2 = (4, [1, 1, 0, 2, 1, 1, 1])
M8_21 = (6, [1, 1, 3, 3, 2, 2, 1, 3])
SIGNS_KNOT = (4, [1, 0, 2, 1, 1])               # one sign per crossing gives a wrong set of the right size here
STABILIZED = (4, [0, 1])
ODD_LINK = (8, [1, 1, 3, 2, 5, 0, 1, 5])        # grading_mod 3 has augmentations nonzero in degrees 3 and -3
HOPF = (4, [1, 1])
POLYFILLABLE = (6, [3, 1, 2, 2, 1, 3, 3])       # docs/code_explanation.md, section 6.2

# m(15n52940), from the table of grids of Petkova-Schwartz, and 15n41185, from the atlas of Chongchitmate-Ng
M15N52940 = (10, [1, 2, 3, 4, 2, 3, 5, 6, 6, 7, 8, 4, 5, 3, 4, 0, 5, 1, 4, 6, 8, 0, 5, 3, 4, 8, 7, 6, 6, 5, 3, 2, 4, 3,
                  2, 1])
K15N41185 = (8, [1, 2, 3, 4, 2, 3, 5, 6, 4, 5, 3, 4, 0, 1, 6, 2, 5, 0, 4, 6, 1, 5, 0, 2, 6, 1, 0, 4, 3, 5, 4, 6, 5, 3,
                 2, 4, 3, 2, 1])

# (diagram, grading_mod, numbers of augmentations over F_2, F_3 and F_5 at t_j = -1)
COUNTS = [
    ((2, []), 0, (1, 1, 1)), ((2, []), 1, (2, 3, 5)),
    (TREFOIL, 0, (5, 10, 26)), (TREFOIL, 2, (5, 10, 26)), (TREFOIL, 1, (20, 90, 650)),
    (FIGURE_EIGHT, 0, (2, 3, 5)), (FIGURE_EIGHT, 2, (2, 3, 5)), (FIGURE_EIGHT, 1, (48, 567, 8125)),
    (M5_2, 0, (1, 1, 1)), (M5_2, 2, (6, 21, 105)), (M5_2, 1, (48, 567, 13125)),
    (M8_21, 0, (16, 51, 235)), (M8_21, 2, (16, 51, 235)), (M8_21, 1, (288, 5103, 171875)),
    (SIGNS_KNOT, 1, (16, 81, 625)), ('m10_132_nv', 0, (0, 0, 0)), ('m10_132_nv', 2, (0, 0, 0)),
    (STABILIZED, 1, (0, 0, 0)), (STABILIZED, 2, (0, 0, 0)), (ODD_LINK, 3, (3, 5, 9)),
]


def diagram(case, **kwargs):
    """The PlatDiagram of a (n_strands, front_crossings) pair, or of a name in links.json, without disks by default."""
    kwargs = {'lazy_disks': True, **kwargs}
    if isinstance(case, str):
        return PlatDiagram(LINKS[case]['n_strands'], list(LINKS[case]['front_crossings']), **kwargs)
    return PlatDiagram(case[0], list(case[1]), **kwargs)


def random_plat(rng, max_strands=8, max_crossings=9, **kwargs):
    """A random plat with random orientations."""
    n = rng.randrange(4, max_strands + 1, 2)
    front_crossings = [rng.randrange(n - 1) for _ in range(rng.randrange(2, max_crossings + 1))]
    return diagram((n, front_crossings), orientation_flips=[rng.random() < 0.5 for _ in range(n // 2)], **kwargs)


def random_shifts(rng, pd, p):
    """Random Maslov shifts, with even differences unless p is 2."""
    return [rng.randrange(-2, 3) * (1 if p == 2 else 2) for _ in range(pd.n_components)]


def solver_rows(pd, p, grading_mod=0, t_values=None, shifts=None):
    """The augmentations that the solver finds, as the set of their values mod p on the front crossings and then on the
    right cusps, and their number."""
    if pd.lch_dga is None or pd.lch_dga.coeff_mod != p:
        pd.set_lch(coeff_mod=p, lazy_augs=True, lazy_bilin=True)
    dga = solver_alone(pd.lch_dga_with_shifts(shifts, t_values, grading_mod, lazy_augs=True))
    symbols = [pd.get_lch_generator_from_chord(pd.get_chord_from_x(x)).symbol for x in range(1, len(pd.chords) + 1)]
    return {tuple(int(aug.get(symbol, 0)) % p for symbol in symbols) for aug in dga.augmentations}, dga.n_augs


def sweep_rows(pd, p, grading_mod=0, t_values=None, shifts=None):
    """The same set from the sweep, with every choice of values at the free right cusps."""
    found = aug_sweep.plat_augmentations(pd, p, grading_mod, t_values, shifts)
    n_cusps = pd.n_strands // 2
    cusps = list(itertools.product(range(p), repeat=n_cusps)) if found.free_chords else [(0,) * n_cusps]
    return {(*row, *cusp) for row in map(tuple, found.values.tolist()) for cusp in cusps}


def cross_reference(matrix, k, s_u, s_d, v, p):
    """The matrix after a crossing, with the partial disk sums written out (the module docstring of aug_sweep), as lists
    of Python integers. The entry (k, k + 1) is left out, whatever it is."""
    n = len(matrix)
    after = [[0] * n for _ in range(n)]
    height = {k: k + 1, k + 1: k}
    for i, j in itertools.combinations(range(n), 2):
        if (i, j) != (k, k + 1):
            after[height.get(i, i)][height.get(j, j)] += matrix[i][j]       # no corner
            if i == k + 1:
                after[k + 1][j] += s_u * v * matrix[i][j]                   # a 'u' corner
            if j == k:
                after[i][k] += s_d * v * matrix[i][j]                       # a 'd' corner
    return [[x % p for x in row] for row in after]


def start_matrix(front):
    """The start matrix of a front, as lists of Python integers."""
    matrix = [[0] * front.n_strands for _ in range(front.n_strands)]
    for i, value in enumerate(front.start_values):
        matrix[2 * i][2 * i + 1] = value % front.p
    return matrix


def plain_front(front_crossings, p, grading_mod=0, start_values=(1, 1), directions='rlrl', potentials=(0, -1, 0, -1)):
    """A front on 4 strands."""
    return FrontData(4, tuple(front_crossings), tuple(directions), tuple(potentials), tuple(start_values), p,
                     grading_mod)


def trefoil_front(p, **kwargs):
    """The right-handed trefoil with its base point on strand 0, at t = -1."""
    return plain_front([1, 1, 1], p, start_values=(-1, 1), directions='rllr', potentials=(2, 1, 1, 0), **kwargs)


def matrices_with_ways(front, layer):
    """{nonzero entries as a string such as '01 23': number of ways} for a layer over F_2."""
    pairs = aug_sweep._Entries(front).pairs
    return {' '.join(f'{i}{j}' for (i, j), x in zip(pairs, column, strict=True) if x): int(ways)
            for column, ways in zip(layer.entries.T, layer.ways, strict=True)}


class TestHandComputations(unittest.TestCase):

    def test_trefoil_layers(self):
        """Every matrix of the trefoil over F_2, with the number of ways to reach it."""
        front = trefoil_front(2)
        layers = [matrices_with_ways(front, layer) for layer in aug_sweep._sweep(front, NO_LIMITS, prune=False)]
        self.assertEqual(layers, [
            {'01 23': 1},
            {'02 13': 1, '01 02 13 23': 1},
            {'02 13': 1, '01 23': 2, '01 02 13 23': 1},
            {'02 13': 3, '01 23': 2, '01 02 13 23': 3}])
        self.assertEqual(aug_sweep.count_augmentations(front), 5)

    def test_trefoil_counts(self):
        """p^2 + 1. F_13, F_127 and F_131 are where int8 and int16 products would overflow if chosen by p alone."""
        for p in (2, 3, 5, 13, 127, 131):
            self.assertEqual(aug_sweep.count_augmentations(trefoil_front(p)), p * p + 1, p)

    def test_hopf_link_ungraded(self):
        """1 + s_0 (1 + ab) = 0 and 1 + s_1 (1 + ab) = 0, times 3^2 for the two free right cusps."""
        for start_values, expected in [((2, 2), 5), ((1, 1), 2), ((1, 2), 0), ((2, 1), 0)]:
            front = plain_front([1, 1], 3, 1, start_values, directions='rlrl')
            self.assertEqual([crossing[2:] for crossing in front.crossings], [(1, 1)] * 2)
            self.assertEqual(aug_sweep.count_augmentations(front), 9 * expected, start_values)

    def test_large_counts_are_exact(self):
        """From 63 free values on the sweep over F_2 uses Python integers. For m crossings [1, ..., 1] the end asks for
        K_m = 1, where K_m = v_m K_(m-1) + K_(m-2). When K_(m-1) = 1 one value v_m does it, and when it is 0 both do, as
        then K_(m-2) = 1. So the count is a_m = a_(m-1) + 2 (2^(m-1) - a_(m-1)) = 2^m - a_(m-1), with a_1 = 1."""
        count = {1: 1}
        for m in range(2, 90):
            count[m] = 2 ** m - count[m - 1]
        for m in (61, 63, 65, 89):     # odd m, so that the front closes up to a knot
            front = plain_front([1] * m, 2, directions='rllr', potentials=(2, 1, 1, 0))
            self.assertEqual({crossing.degree for crossing in front.crossings}, {0}, m)
            self.assertEqual(aug_sweep.count_augmentations(front), count[m], m)


class TestList(unittest.TestCase):

    def rows(self, front, **kwargs):
        """The list as strings of digits, after checking its number of rows against the count and its order."""
        found = aug_sweep.list_augmentations(front, **kwargs)
        rows = [''.join(map(str, row)) for row in found.values.tolist()]
        self.assertEqual(rows, sorted(rows))
        self.assertEqual(len(rows) * front.p ** found.n_free_cusps, aug_sweep.count_augmentations(front))
        return rows

    def test_trefoil(self):
        self.assertEqual(self.rows(trefoil_front(2)), ['001', '011', '100', '110', '111'])
        self.assertEqual({crossing[2:] for crossing in trefoil_front(3).crossings}, {(-1, 1)})
        self.assertEqual(self.rows(trefoil_front(3)),
                         ['001', '011', '021', '100', '110', '120', '121', '122', '202', '221'])

    def test_hopf_link_ungraded(self):
        for start_values, expected in [((2, 2), ['00', '01', '02', '10', '20']), ((1, 1), ['11', '22']),
                                       ((1, 2), []), ((2, 1), [])]:
            front = plain_front([1, 1], 3, 1, start_values)
            self.assertEqual(self.rows(front), expected)
            self.assertEqual(aug_sweep.list_augmentations(front).n_free_cusps, 2)

    def test_no_crossings(self):
        """The unknot has the empty row when its start value is -1, and no row otherwise."""
        for start_value, n_rows in [(2, 1), (1, 0)]:
            front = FrontData(2, (), ('r', 'l'), (0, -1), (start_value,), 3)
            self.assertEqual(aug_sweep.list_augmentations(front).values.shape, (n_rows, 0))

    def test_same_without_dropping(self):
        for p, grading_mod in itertools.product((2, 3, 5), (0, 1)):
            front = plain_front([1] * 5, p, grading_mod, (-1, 1), directions='rllr', potentials=(2, 1, 1, 0))
            self.assertEqual(self.rows(front), self.rows(front, prune=False))

    def test_entry_type(self):
        """Values up to p - 1 stay nonnegative."""
        for p, dtype in [(3, np.int8), (131, np.int16)]:
            values = aug_sweep.list_augmentations(trefoil_front(p)).values
            self.assertEqual((values.dtype, values.min(), values.max()), (dtype, 0, p - 1))


class TestDropping(unittest.TestCase):

    def test_trefoil(self):
        """The dropping removes one matrix from the last layer of the trefoil over F_2, and none from the others."""
        self.assertEqual(aug_sweep.layer_sizes(trefoil_front(2)), [1, 2, 3, 2])
        self.assertEqual(aug_sweep.layer_sizes(trefoil_front(2), prune=False), [1, 2, 3, 3])

    def test_completable_pairings_of_the_hopf_link(self):
        """Both crossings have odd degree, so only an ungraded ruling can switch there, at both of them."""
        cusps, crossed = (1, 0, 3, 2), (2, 3, 0, 1)
        for grading_mod, expected in [(0, [{cusps}, {crossed}, {cusps}]),
                                      (1, [{cusps, crossed}, {cusps, crossed}, {cusps}])]:
            front = plain_front([1, 1], 3, grading_mod)
            self.assertEqual(aug_sweep._completable_pairings(front, NO_LIMITS), expected)

    def test_same_counts(self):
        """Counts with and without the dropping agree for fronts [1, ..., 1] at every choice of start values."""
        n_positive = 0
        for p, m in itertools.product((2, 3, 5), (1, 2, 3, 4, 5)):
            strands = {'directions': 'rllr', 'potentials': (2, 1, 1, 0)} if m % 2 else {}
            for grading_mod, start_values in itertools.product((0, 1, 2), itertools.product(range(1, p), repeat=2)):
                front = plain_front([1] * m, p, grading_mod, start_values, **strands)
                count = aug_sweep.count_augmentations(front)
                self.assertEqual(count, aug_sweep.count_augmentations(front, prune=False), front)
                n_positive += count > 0
        self.assertGreater(n_positive, 50)

    def test_pairings_against_ranks(self):
        """Strands i < j are partners when the rank of "rows from i down, columns up to j" is one more than expected
        from the smaller blocks: r(i, j) - r(i + 1, j) - r(i, j - 1) + r(i + 1, j - 1) = 1."""
        front = trefoil_front(5)
        for layer in aug_sweep._sweep(front, NO_LIMITS, prune=False):
            found = aug_sweep._pairings(layer.entries, front)
            for column, partner in zip(layer.entries.T, found, strict=True):
                matrix = np.zeros((4, 4), dtype=int)
                matrix[np.triu_indices(4, 1)] = column

                def rank(i, j):
                    block = matrix[i:, :j + 1]
                    return Matrix(block, coeff_mod=5).rank_im() if block.size else 0
                pairs = [(i, j) for i in range(4) for j in range(i + 1, 4)
                         if rank(i, j) - rank(i + 1, j) - rank(i, j - 1) + rank(i + 1, j - 1)]
                self.assertEqual(pairs, [(i, j) for i, j in enumerate(partner) if i < j], matrix)

    def test_same_counts_on_random_links(self):
        """Counts with and without the dropping agree, over even and odd p and grading_mod. The dropping leaves the
        start matrix exactly when the front has a graded normal ruling."""
        rng, positive, smaller = random.Random(40), Counter(), 0
        while min(positive[key] for key in itertools.product((0, 1), repeat=2)) < 15:
            pd = random_plat(rng, max_strands=6)
            p, grading_mod = rng.choice([2, 3, 5]), rng.choice(rhos(pd))
            shifts = random_shifts(rng, pd, p)
            front = plat_front(pd, p, grading_mod, maslov_shifts=shifts)
            has_ruling = bool(pd.ruling_polynomial(grading_mod, shifts))
            self.assertEqual(aug_sweep.layer_sizes(front)[0], has_ruling, front)
            if not has_ruling and rng.random() < 0.9:
                continue
            count = aug_sweep.count_augmentations(front)
            self.assertEqual(count, aug_sweep.count_augmentations(front, prune=False), front)
            positive[p % 2, grading_mod % 2] += count > 0
            smaller += count > 0 and aug_sweep.layer_sizes(front) != aug_sweep.layer_sizes(front, prune=False)
        self.assertGreater(smaller, 30)


class TestStatedCounts(unittest.TestCase):

    def test_counts(self):
        for case, grading_mod, expected in COUNTS:
            pd = diagram(case)
            self.assertEqual(tuple(plat_count(pd, p, grading_mod) for p in (2, 3, 5)), expected, (case, grading_mod))

    def counts_by_t(self, case, p, grading_mod, shifts=None):
        """{t_values: count}, without the zeros."""
        pd = diagram(case)
        counts = {t: plat_count(pd, p, grading_mod, t, shifts) for t in t_unit_choices(pd.n_components, p)}
        return {t: count for t, count in counts.items() if count}

    def test_links_at_every_t(self):
        for case, p, grading_mod, shifts, expected in [
            (POLYFILLABLE, 3, 0, None, {(-1, -1): 36, (1, 1): 6}),
            (POLYFILLABLE, 5, 0, None, {(-1, -1): 150, (1, 1): 20, (2, -2): 20, (-2, 2): 20}),
            (POLYFILLABLE, 3, 0, [2, 0], {(-1, -1): 10}),
            (POLYFILLABLE, 2, 0, None, {(-1, -1): 12}), (POLYFILLABLE, 2, 0, [0, 1], {(-1, -1): 5}),
            (POLYFILLABLE, 2, 1, None, {(-1, -1): 224}), (POLYFILLABLE, 3, 1, None, {(-1, -1): 3402, (1, 1): 972}),
            (HOPF, 2, 0, None, {(-1, -1): 1}), (HOPF, 2, 0, [1, 0], {(-1, -1): 3}),
            (HOPF, 3, 1, None, {(-1, -1): 45, (1, 1): 18}),
            (HOPF, 5, 1, None, {(-1, -1): 225, (1, 1): 100, (2, 2): 100, (-2, -2): 100}),
        ]:
            self.assertEqual(self.counts_by_t(case, p, grading_mod, shifts), expected, (case, p, grading_mod, shifts))


class TestAgainstSolver(unittest.TestCase):
    """The same set of augmentations as polynomials.zero_set, not only the same number."""

    def compare(self, pd, p, grading_mod=0, t_values=None, shifts=None):
        """Compare the two sets, and return the sweep's."""
        name = (pd.n_strands, pd.front_crossings, pd.orientation_flips, p, grading_mod, t_values, shifts)
        rows, (expected, n_augs) = (find(pd, p, grading_mod, t_values, shifts) for find in (sweep_rows, solver_rows))
        self.assertEqual(rows, expected, name)
        self.assertEqual((len(rows), plat_count(pd, p, grading_mod, t_values, shifts)), (n_augs, n_augs), name)
        return rows

    def compare_counted(self, counted):
        """Compare the diagrams of COUNTS whose number of augmentations passes the test counted."""
        for case, grading_mod, expected in COUNTS:
            pd = diagram(case, lazy_disks=False)
            for p, count in zip((2, 3, 5), expected, strict=True):
                if counted(count):
                    self.compare(pd, p, grading_mod)

    def test_diagrams_with_stated_counts(self):
        self.compare_counted(lambda count: count <= 1000)

    @pytest.mark.slow
    def test_diagrams_with_large_stated_counts(self):
        self.compare_counted(lambda count: count > 1000)

    def test_links_at_every_t(self):
        for case, p, grading_mod, shifts in [
            (HOPF, 3, 1, None), (HOPF, 5, 1, None), (HOPF, 2, 0, [1, 0]), (POLYFILLABLE, 3, 0, None),
            (POLYFILLABLE, 5, 0, None), (POLYFILLABLE, 3, 0, [2, 0]), (POLYFILLABLE, 2, 0, [0, 1]),
            (POLYFILLABLE, 2, 1, None), (POLYFILLABLE, 3, 1, None), (ODD_LINK, 3, 3, None),
        ]:
            pd = diagram(case, lazy_disks=False)
            for t_values in t_unit_choices(pd.n_components, p):
                self.compare(pd, p, grading_mod, t_values, shifts)

    def test_named_links(self):
        for name in ('m3_1', '4_1', '6_1', 'm5_2_1', 'm6_1_2', 'm8_21', 'K9_46', 'K11n139', 'polyfillable'):
            pd = diagram(name, lazy_disks=False)
            for p in (2, 3):
                self.compare(pd, p)
        self.compare(diagram('6_1', lazy_disks=False), 2, grading_mod=1)

    def test_two_copy(self):
        """The 2-copy of the trefoil, a link of 2 components on 8 strands."""
        self.assertEqual(len(self.compare(diagram(TREFOIL, n_copy=2, lazy_disks=False), 2)), 324)

    def test_twelve_strands(self):
        """A twist knot with 39 crossings, whose matrices need two words over F_2 (TWIST_KNOTS in test_rulings.py)."""
        pd = plat(*TWIST_KNOTS[3][1:])
        self.assertEqual(pd.n_strands, 12)
        for p, count in [(2, 48), (3, 567)]:
            self.assertEqual(len(self.compare(pd, p)), count)

    def compare_random(self, seed, p, grading_mods, n_wanted, max_rows):
        """Compare random knots and links with random orientations and shifts, at every choice of units, until n_wanted
        of them have augmentations for each of grading_mods. One case in 20 without a ruling is compared too. Returns
        counts of what was compared."""
        rng, seen = random.Random(seed), Counter()
        while any(seen[grading_mod] < n_wanted for grading_mod in grading_mods):
            pd = random_plat(rng)
            shifts = random_shifts(rng, pd, p)
            wanted = [m for m in grading_mods if m in rhos(pd) and seen[m] < n_wanted
                      and (pd.ruling_polynomial(m, shifts) or rng.random() < 0.05)]
            if not wanted or (pd.n_components > 2 and p == 5):      # 64 choices of units or more
                continue
            grading_mod, units = rng.choice(wanted), t_unit_choices(pd.n_components, p)
            if max(plat_count(pd, p, grading_mod, t_values, shifts) for t_values in units) > max_rows:
                continue
            pd.set_disks()
            degrees = rulings.crossing_degrees(pd, shifts)
            rows = [row for t_values in units for row in self.compare(pd, p, grading_mod, t_values, shifts)]
            if not rows:
                seen['without'] += 1
                continue
            seen[grading_mod] += 1
            seen['links'] += pd.n_components > 1
            seen['8 strands'] += pd.n_strands == 8
            seen['odd shifts'] += any((shift - shifts[0]) % 2 for shift in shifts)
            seen['nonzero in odd degree'] += any(
                value and degree % 2 for row in rows for value, degree in zip(row, degrees, strict=False))
        return seen

    def check_random(self, seed, p, n_wanted, max_rows=700):
        """compare_random for grading_mod 0, 1, 2 and odd ones above 1, with enough links, augmentations nonzero in odd
        degree, and so on."""
        seen = self.compare_random(seed, p, (0, 1, 2, 3, 5), n_wanted, max_rows)
        for kind in ('without', 'links', '8 strands', 'nonzero in odd degree', *['odd shifts'] * (p == 2)):
            self.assertGreaterEqual(seen[kind], n_wanted // 3, (kind, seen))

    def test_random_f2(self):
        self.check_random(seed=42, p=2, n_wanted=8)

    def test_random_f3(self):
        self.check_random(seed=43, p=3, n_wanted=6)

    def test_random_f5(self):
        self.check_random(seed=44, p=5, n_wanted=4)

    @pytest.mark.slow
    def test_more_random_f2(self):
        self.check_random(seed=45, p=2, n_wanted=80, max_rows=3000)

    @pytest.mark.slow
    def test_more_random_f3(self):
        self.check_random(seed=46, p=3, n_wanted=50, max_rows=3000)

    @pytest.mark.slow
    def test_more_random_f5(self):
        self.check_random(seed=47, p=5, n_wanted=20, max_rows=3000)

    def test_odd_degrees(self):
        """Over F_3 with grading_mod 1 and 3, augmentations that are nonzero at chords of odd degree."""
        seen = self.compare_random(seed=48, p=3, grading_mods=(1, 3), n_wanted=12, max_rows=300)
        self.assertGreaterEqual(seen['nonzero in odd degree'], 8, seen)


class TestRecursion(unittest.TestCase):
    """The two arguments of the module docstring, away from augmentations."""

    def differentials(self, pd, value, units, q):
        """{chord: e(d chord) mod q} from the disks, for a value of every chord."""
        by_symbol = {pd.get_lch_generator_from_chord(chord).symbol: v for chord, v in value.items()}
        output = dict.fromkeys(pd.chords, 0)
        for disk in pd.disks:
            if disk.is_lch():
                chord, word = pd.get_lch_word(disk)
                term = pd.get_lch_disk_orientation(disk)
                for unit, exponent in zip(units, pd.get_disk_base_point_exponents(disk), strict=True):
                    term = term * pow(unit, exponent, q) % q
                for symbol in word:
                    term = term * by_symbol[symbol] % q
                output[chord] = (output[chord] + term) % q
        return output

    def test_disk_sums(self):
        """For random values of all chords mod a large prime q and random units, D[k][k+1] = s e(dq) at every front
        crossing, with s = -1 if both strands point right and 1 otherwise, and 1 + D[2i][2i+1] = e(dc) at every right
        cusp. No equation is imposed on the values."""
        rng, q, n_nonzero = random.Random(45), 1_000_003, 0
        for _ in range(60):
            pd = random_plat(rng, lazy_disks=False)
            pd.set_lch(coeff_mod=2, lazy_augs=True, lazy_bilin=True)
            units = [rng.randrange(1, q) for _ in range(pd.n_components)]
            value = {chord: rng.randrange(q) for chord in pd.chords}
            expected = self.differentials(pd, value, units, q)
            front = plat_front(pd, q, grading_mod=1, t_values=units)
            matrix = start_matrix(front)
            for c, (k, _, s_u, s_d) in enumerate(front.crossings):
                chord = pd.get_chord_from_x(c + 1)
                sign = -1 if (s_u, s_d) == (1, -1) else 1
                self.assertEqual(matrix[k][k + 1], sign * expected[chord] % q, (front, c))
                n_nonzero += matrix[k][k + 1] != 0
                matrix = cross_reference(matrix, k, s_u, s_d, value[chord], q)
            for i in range(0, pd.n_strands, 2):
                cusp = pd.get_chord_from_x(len(pd.front_crossings) + 1 + i // 2)
                self.assertEqual((1 + matrix[i][i + 1]) % q, expected[cusp], (front, i))
        self.assertGreater(n_nonzero, 100)

    def test_conjugation(self):
        """M = G D, with G the strand directions, has M^2 = 0 before every column and M' = B^-1 M B at every crossing,
        B = (1 + s_d v E) P, although D^2 is not always 0. The crossings of the module agree with the reference."""
        rng, n_crossings, d_squared_nonzero = random.Random(46), 0, 0
        for _ in range(1600):
            p = rng.choice([3, 5])
            front = plat_front(random_plat(rng, max_strands=6), p, grading_mod=1)
            n, form = front.n_strands, aug_sweep._Entries(front)
            directions, rows, columns = list(front.directions), *np.triu_indices(n, 1)
            before = np.array(start_matrix(front))
            for crossing in front.crossings:
                k = crossing.k
                if before[k, k + 1]:
                    break
                v = rng.randrange(p)
                after = np.array(cross_reference(before.tolist(), k, crossing.s_u, crossing.s_d, v, p))
                made = form.cross(before[rows, columns][:, None].astype(form.dtype), crossing, p, p)
                self.assertEqual(made[:, v].tolist(), after[rows, columns].tolist())
                m = np.diag([1 if d == 'r' else -1 for d in directions]) @ before
                directions[k], directions[k + 1] = directions[k + 1], directions[k]
                m_after = np.diag([1 if d == 'r' else -1 for d in directions]) @ after
                elementary, swap = np.eye(n, dtype=int), np.eye(n, dtype=int)
                elementary[k, k + 1] = crossing.s_d * v
                swap[[k, k + 1]] = swap[[k + 1, k]]
                b = elementary @ swap
                self.assertFalse(((b @ m_after - m @ b) % p).any(), (front, k, v))      # B is invertible
                self.assertFalse((m @ m % p).any() or (m_after @ m_after % p).any(), (front, k, v))
                n_crossings += 1
                d_squared_nonzero += bool((after @ after % p).any())
                before = after
        self.assertGreater(n_crossings, 1000)
        self.assertGreater(d_squared_nonzero, 50)

    def test_d_squared_of_the_hopf_link(self):
        """After the first crossing with value 1 over F_3, D^2 is not 0 and M^2 is."""
        front = plain_front([1, 1], 3, 1, (2, 2))
        after = np.array(cross_reference(start_matrix(front), 1, 1, 1, 1, 3))
        g = np.diag([1, 1, -1, -1])     # the directions rlrl after strands 1 and 2 have crossed
        self.assertTrue((after @ after % 3).any())
        self.assertFalse((g @ after @ g @ after % 3).any())


def nested_or_disjoint(a, b, k):
    """Whether the eyes of strands k and k + 1, with partners a and b, are nested or disjoint."""
    return (a < k and b > k + 1) or k + 1 < b < a or b < a < k


def ruling_sum(pd, q, grading_mod, shifts):
    """HR Theorem 3.4: the number of augmentations over F_q at all units t_j together, as the sum over graded normal
    rulings of (q - 1)^(switches - right cusps + components) q^r. Here r is the number of returns of degree 0 mod
    grading_mod, plus the number of right cusps when grading_mod is 1. A crossing that is not a switch is a return when
    the two eyes are nested or disjoint just after it."""
    n = pd.n_strands
    standard = tuple(i ^ 1 for i in range(n))
    states = {standard: Counter({(0, 0): 1})}       # {pairing: number of rulings by (switches, graded returns)}
    for k, degree in zip(pd.front_crossings, rulings.crossing_degrees(pd, shifts), strict=True):
        graded = degree % grading_mod == 0 if grading_mod else degree == 0
        new = {}
        for pairing, counts in states.items():
            a, b = pairing[k], pairing[k + 1]
            if a == k + 1:
                continue
            passed = list(pairing)
            passed[k], passed[k + 1], passed[a], passed[b] = b, a, k + 1, k
            is_return = graded and nested_or_disjoint(b, a, k)
            for (switches, returns), count in counts.items():
                new.setdefault(tuple(passed), Counter())[switches, returns + is_return] += count
                if graded and nested_or_disjoint(a, b, k):
                    new.setdefault(pairing, Counter())[switches + 1, returns] += count
        states = new
    cusps = n // 2
    return sum(count * Fraction(q - 1) ** (switches - cusps + pd.n_components)
               * q ** (returns + (cusps if grading_mod == 1 else 0))
               for (switches, returns), count in states.get(standard, {}).items())


class TestHenryRutherford(unittest.TestCase):
    """Checks that use no solver, at all units t_j together."""

    def total(self, pd, q, grading_mod, shifts=None):
        return sum(plat_count(pd, q, grading_mod, t, shifts) for t in t_unit_choices(pd.n_components, q))

    def check_sum_over_rulings(self, seed, n_wanted):
        """HR Theorem 3.4 on random links, for even and odd grading_mod over F_2, F_3 and F_5, until n_wanted of the
        links have augmentations in each case."""
        rng, positive = random.Random(seed), Counter()
        cells = list(itertools.product((2, 3, 5), (0, 1, 2, 3, 4, 5)))
        while any(positive[cell] < n_wanted for cell in cells):
            pd = random_plat(rng)
            for q, grading_mod in cells:
                if grading_mod not in rhos(pd) or (q == 5 and pd.n_components > 2):
                    continue
                if positive[q, grading_mod] >= n_wanted:
                    continue
                shifts = random_shifts(rng, pd, q)
                total = self.total(pd, q, grading_mod, shifts)
                self.assertEqual(total, ruling_sum(pd, q, grading_mod, shifts),
                                 (pd.n_strands, pd.front_crossings, pd.orientation_flips, q, grading_mod, shifts))
                positive[q, grading_mod] += total > 0

    def test_sum_over_rulings(self):
        self.check_sum_over_rulings(seed=49, n_wanted=2)

    @pytest.mark.slow
    def test_sum_over_more_rulings(self):
        self.check_sum_over_rulings(seed=50, n_wanted=25)

    def test_ruling_polynomial(self):
        """HR Theorem 1.1, as TestHenryRutherford in test_rulings.py checks it for the solver: the count is a power of
        q^(1/2) times henry_rutherford_number, for grading_mod 0 and 1 the power that chi* gives."""
        for case in (TREFOIL, FIGURE_EIGHT, M5_2, M8_21, STABILIZED, ODD_LINK, HOPF, POLYFILLABLE):
            pd = diagram(case)
            for q, grading_mod in itertools.product((2, 3), rhos(pd, top=4)):
                polynomial, name = pd.ruling_polynomial(grading_mod), (case, q, grading_mod)
                total = self.total(pd, q, grading_mod)
                if not polynomial:
                    self.assertEqual(total, 0, name)
                    continue
                k, d = count_exponent(polynomial, total, q)
                self.assertIsNotNone(k, name)
                # henry_rutherford_number is q^-d T, with T as in count_exponent, and count = q^(k/2) T
                number = rulings.henry_rutherford_number(polynomial, q)
                self.assertAlmostEqual(total / (number * q ** (k / 2 + d)), 1, msg=name)
                if grading_mod in (0, 1):
                    degrees = [*rulings.crossing_degrees(pd), *[1] * (pd.n_strands // 2)]
                    gradings = {c: degree % grading_mod if grading_mod else degree for c, degree in enumerate(degrees)}
                    self.assertEqual(k + d, chi_star(gradings) + pd.n_components, name)


class TestLargerDiagrams(unittest.TestCase):
    """Two diagrams of 15-crossing knots over F_2."""

    def test_counts(self):
        for case, count, ungraded in [(M15N52940, 32_448, 69_074_944), (K15N41185, 414_528, 424_476_672)]:
            pd = diagram(case)
            for grading_mod in (0, 2):
                self.assertEqual(plat_count(pd, 2, grading_mod), count)
                self.assertEqual(aug_sweep.count_augmentations(plat_front(pd, 2, grading_mod), prune=False), count)
                values = aug_sweep.plat_augmentations(pd, 2, grading_mod).values
                self.assertEqual(len(values), count)
                step = values[1:] - values[:-1]     # the first nonzero entry is positive in lexicographic order
                self.assertTrue((step[np.arange(count - 1), (step != 0).argmax(axis=1)] > 0).all())
            self.assertEqual(plat_count(pd, 2, 1), ungraded)

    def test_layers(self):
        """The most matrices in a layer, with the dropping."""
        for case, largest in [(M15N52940, 1_280), (K15N41185, 2_880)]:
            self.assertEqual(max(aug_sweep.layer_sizes(plat_front(diagram(case), 2))), largest)

    def test_count_works_where_the_list_hits_its_limit(self):
        with self.assertRaisesRegex(SweepLimitError, '26529792 rows.*max_rows = 10000000'):
            aug_sweep.plat_augmentations(diagram(K15N41185), 2, 1)


class TestPlatFront(unittest.TestCase):

    def test_degrees_and_signs(self):
        """The degrees and corner signs carried through the crossings are those of rulings.crossing_degrees and
        DiskCorner.set_lch_orientation, for knots with rot not 0, links with shifts and random orientations."""
        rng, with_rotation, with_shifts = random.Random(41), 0, 0
        for _ in range(300):
            pd = random_plat(rng)
            shifts = random_shifts(rng, pd, 2)
            front = plat_front(pd, 2, 1, maslov_shifts=shifts)
            self.assertEqual([crossing.degree for crossing in front.crossings], rulings.crossing_degrees(pd, shifts))
            for c, crossing in enumerate(front.crossings):
                corners = [DiskCorner(pd.get_chord_from_x(c + 1), direction) for direction in 'ud']
                for corner in corners:
                    corner.set_lch_orientation()
                self.assertEqual([crossing.s_u, crossing.s_d], [corner.lch_orientation for corner in corners])
            with_rotation += any(knot['rot'] for knot in pd.knots)
            with_shifts += len(set(shifts)) > 1
        self.assertGreater(with_rotation, 50)
        self.assertGreater(with_shifts, 50)

    def test_refusals(self):
        trefoil, hopf, stabilized = diagram(TREFOIL), diagram(HOPF), diagram(STABILIZED)
        with_handle = plat(4, [0], num_strands_per_handle=[2], lazy_disks=True)
        for pd, arguments, message in [
            (with_handle, {'p': 2}, '1-handles.*set_lch'), (trefoil, {'p': 4}, 'not a prime'),
            (trefoil, {'p': 0}, 'not a prime'), (trefoil, {'p': 2, 'grading_mod': -2}, '>= 0'),
            (stabilized, {'p': 2}, 'does not divide 2 rot.*Choose'),
            (stabilized, {'p': 2, 'grading_mod': 3}, 'does not divide 2 rot'),
            (hopf, {'p': 2, 'maslov_shifts': [1]}, 'maslov_shifts needs one entry per component'),
            (hopf, {'p': 3, 'maslov_shifts': [1, 0]}, 'must be even over Z/3.*Z/2'),
            (hopf, {'p': 3, 't_values': [1]}, 't_values needs one value per component'),
            (hopf, {'p': 3, 't_values': [1, 3]}, 'units of Z/3'), (hopf, {'p': 3, 't_values': [0, 1]}, 'units of Z/3'),
        ]:
            for function in (plat_front, plat_count, aug_sweep.plat_augmentations):
                with self.assertRaisesRegex(ValueError, message):
                    function(pd, **arguments)
        self.assertEqual(plat_count(hopf, 3, maslov_shifts=[3, 1]), plat_count(hopf, 3, maslov_shifts=[2, 0]))

    def test_limits_are_passed_on(self):
        pd = diagram(TREFOIL)
        for limit in ('max_matrices', 'max_bytes'):
            with self.assertRaisesRegex(SweepLimitError, limit):
                plat_count(pd, 3, **{limit: 2})
        for limit in ('max_matrices', 'max_bytes', 'max_rows'):
            with self.assertRaisesRegex(SweepLimitError, limit):
                aug_sweep.plat_augmentations(pd, 3, **{limit: 2})

    def test_prune_is_passed_on(self):
        """The limit on the pairings names prune=False, and both functions take it. The Hopf link then stays within the
        limit, with one matrix in each layer."""
        trefoil, hopf, m8_21 = diagram(TREFOIL), diagram(HOPF), diagram(M8_21)
        for function in (plat_count, aug_sweep.plat_augmentations):
            for pd in (trefoil, hopf):
                with self.assertRaisesRegex(SweepLimitError, 'pairings.*max_matrices = 1.*prune=False'):
                    function(pd, 2, max_matrices=1)
            function(hopf, 2, max_matrices=1, prune=False)
        self.assertEqual(plat_count(m8_21, 3, prune=False), plat_count(m8_21, 3))
        pruned, unpruned = (aug_sweep.plat_augmentations(m8_21, 3, prune=prune) for prune in (True, False))
        self.assertEqual(unpruned.values.tolist(), pruned.values.tolist())
        self.assertEqual(unpruned[1:], pruned[1:])

    def test_chords(self):
        """The columns are the front crossings, and the free chords the right cusps when grading_mod is 1."""
        pd = diagram(M8_21)
        for grading_mod, free in [(0, []), (1, [9, 10, 11])]:
            found = aug_sweep.plat_augmentations(pd, 2, grading_mod)
            self.assertEqual([chord.x for chord in found.chords], list(range(1, 9)))
            self.assertEqual([chord.x for chord in found.free_chords], free)
            self.assertEqual(len(found.values) * 2 ** len(free), plat_count(pd, 2, grading_mod))


class TestFrontData(unittest.TestCase):

    def test_carries_directions_and_potentials(self):
        """Strands 1 ('l', potential 0) and 2 ('r', potential 1) cross, then strands 0 and 1 do."""
        front = plain_front([1, 0, 0, 1], 3, directions='rlrl', potentials=(1, 0, 3, 2))
        self.assertEqual(front.crossings, ((1, -3, 1, 1), (0, -2, 1, -1), (0, 2, 1, -1), (1, 3, 1, 1)))

    def test_refusals(self):
        good = {'n_strands': 4, 'front_crossings': (1, 1, 1), 'directions': ('r', 'l', 'l', 'r'),
                'potentials': (2, 1, 1, 0), 'start_values': (2, 1), 'p': 3, 'grading_mod': 0}
        FrontData(**good)
        cases = [
            ({'p': 1}, 'prime'), ({'p': 0}, 'prime'), ({'p': -3}, 'prime'), ({'p': 9}, 'prime'),
            ({'p': 4294967311}, 'too large'), ({'grading_mod': -2}, '>= 0'), ({'n_strands': 5}, 'even'),
            ({'n_strands': 0}, 'even'), ({'front_crossings': (1, 3)}, 'range'), ({'front_crossings': (-1,)}, 'range'),
            ({'directions': ('l', 'r')}, 'one entry per strand'), ({'potentials': (1, 0, 1)}, 'one entry per strand'),
            ({'directions': ('l', 'r', 'l', 'x')}, "'l' or 'r'"), ({'start_values': (1,)}, 'one entry per left cusp'),
            ({'start_values': (1, 3)}, 'units'), ({'directions': ('l', 'l', 'r', 'r')}, 'left cusp.*opposite'),
            ({'potentials': (0, 1, 1, 0)}, 'left cusp.*potentials'), ({'potentials': (3, 0, 1, 0)}, 'left cusp.*pot'),
            ({'front_crossings': (0,)}, 'right cusp.*potentials'),
            ({'front_crossings': (1,), 'directions': ('r', 'l', 'r', 'l')}, 'right cusp.*opposite'),
        ]
        for change, message in cases:
            with self.assertRaisesRegex(ValueError, message, msg=str(change)):
                FrontData(**{**good, **change})
        FrontData(**{**good, 'potentials': (3, 0, 1, 0), 'grading_mod': 2, 'front_crossings': ()})

    def test_entry_types(self):
        """The largest value before reducing mod p is p(p - 1)."""
        for p, dtype in [(2, np.int8), (11, np.int8), (13, np.int16), (181, np.int16), (191, np.int32),
                         (46337, np.int32), (46349, np.int64)]:
            self.assertIs(aug_sweep._entry_type(p), dtype, p)


class TestEncoding(unittest.TestCase):

    def test_codes_are_exact(self):
        """The 66 entries of 12 strands need two words over F_2. Matrices that differ in one entry have different
        codes, wherever the entry is."""
        n = 12
        front = FrontData(n, (), ('l', 'r') * 6, (1, 0) * 6, (1,) * 6, 2)
        form = aug_sweep._Entries(front)
        self.assertEqual((len(form.pairs), form.n_words), (66, 2))
        entries = np.concatenate([np.zeros((66, 1), dtype=np.int8), np.eye(66, dtype=np.int8)], axis=1)
        self.assertEqual(len(aug_sweep._merge(form.pack(entries)).starts), 67)
        self.assertEqual(len(aug_sweep._merge(form.pack(np.tile(entries, 3))).starts), 67)


class TestLimits(unittest.TestCase):

    def test_max_matrices(self):
        """The trefoil over F_3 makes 3, then at most 9 matrices. A chord whose value is 0 multiplies by 1 only."""
        front = trefoil_front(3)
        with self.assertRaisesRegex(SweepLimitError, r'crossing 0 .*max_matrices = 2\b.*larger') as caught:
            aug_sweep.count_augmentations(front, max_matrices=2, prune=False)
        self.assertEqual((caught.exception.limit, caught.exception.crossing), ('max_matrices', 0))
        self.assertEqual(aug_sweep.count_augmentations(front, max_matrices=27), 10)
        hopf = plain_front([1, 1], 3)      # degrees -1 and 1
        self.assertEqual(aug_sweep.layer_sizes(hopf, max_matrices=1, prune=False), [1, 1, 1])

    def test_max_rows(self):
        """The count works where the list hits its limit, which uses the exact number of rows."""
        front = trefoil_front(3)
        self.assertEqual(len(aug_sweep.list_augmentations(front, max_rows=10).values), 10)
        with self.assertRaisesRegex(SweepLimitError, 'have 10 rows.*max_rows = 9.*count_augmentations') as caught:
            aug_sweep.list_augmentations(front, max_rows=9)
        self.assertEqual((caught.exception.limit, caught.exception.crossing), ('max_rows', None))
        self.assertEqual(aug_sweep.count_augmentations(front), 10)

    def test_list_needs_more_memory_than_count(self):
        front = plain_front([1] * 15, 2, directions='rllr', potentials=(2, 1, 1, 0))
        n_rows = aug_sweep.count_augmentations(front, max_bytes=100_000)
        with self.assertRaisesRegex(SweepLimitError, f'list of {n_rows} rows .*max_bytes'):
            aug_sweep.list_augmentations(front, max_bytes=100_000)

    def test_max_bytes(self):
        with self.assertRaisesRegex(SweepLimitError, r'crossing 0 .*max_bytes = 100\b.*larger') as caught:
            aug_sweep.count_augmentations(trefoil_front(3), max_bytes=100, prune=False)
        self.assertEqual((caught.exception.limit, caught.exception.crossing), ('max_bytes', 0))

    def test_max_matrices_bounds_the_rulings_too(self):
        """The completable pairings are found first, from the right, at most twice as many at each crossing."""
        with self.assertRaisesRegex(SweepLimitError, r'crossing 2 .*2 pairings.*prune=False'):
            aug_sweep.count_augmentations(trefoil_front(2), max_matrices=1)

    def test_memory_estimate(self):
        """The estimate is above the memory really used, and below 8 times as much: with a limit just under the measured
        peak a sweep is refused. The second case counts with Python integers."""
        count, as_list = aug_sweep.count_augmentations, aug_sweep.list_augmentations
        braid = FrontData(6, (1, 1, 3, 3, 2, 2, 2, 2) * 6, ('r', 'l') * 3, (0, -1) * 3, (1, 1, 1), 3, 1)   # 3^48 > 2^63
        for sweep, front in [(count, trefoil_front(101)), (count, braid), (as_list, trefoil_front(101)),
                             (as_list, plain_front([1] * 17, 2, directions='rllr', potentials=(2, 1, 1, 0)))]:
            tracemalloc.start()
            try:
                sweep(front, prune=False)
                peak = tracemalloc.get_traced_memory()[1]
            finally:
                tracemalloc.stop()
            self.assertGreater(peak, 500_000)       # well above the slack below
            with self.assertRaisesRegex(SweepLimitError, 'max_bytes', msg=(sweep, front, peak)):
                sweep(front, prune=False, max_bytes=peak - 200_000)     # 0.2 MB for the fixed costs
            sweep(front, prune=False, max_bytes=8 * peak)

    def test_nothing_is_allocated_over_a_limit(self):
        """Over F_46337 the second crossing would make 46337^2 matrices."""
        tracemalloc.start()
        try:
            with self.assertRaises(SweepLimitError) as caught:
                aug_sweep.count_augmentations(trefoil_front(46337))
            self.assertLess(tracemalloc.get_traced_memory()[1], 50_000_000)
        finally:
            tracemalloc.stop()
        self.assertEqual(caught.exception.crossing, 1)


if __name__ == '__main__':
    unittest.main()
