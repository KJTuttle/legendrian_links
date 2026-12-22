"""The sweep of a front that finds the augmentations of its LCH DGA (aug_sweep.py), against hand computations, stated
counts, the solver of the DGA and Henry-Rutherford's formula (HR = arXiv:1308.4662v2)."""
import itertools
import random
import tracemalloc
import unittest
from collections import Counter

import numpy as np

from legendrian_links import PlatDiagram, aug_sweep, rulings
from legendrian_links.algebra.linear import Matrix
from legendrian_links.aug_sweep import FrontData, SweepLimitError, plat_count, plat_front
from legendrian_links.data import LINKS
from legendrian_links.disks import DiskCorner
from legendrian_links.lch import t_unit_choices
from test_rulings import plat, rhos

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
        """The dropping removes one matrix from each of the last two layers of the trefoil over F_2."""
        self.assertEqual(aug_sweep.layer_sizes(trefoil_front(2)), [1, 2, 3, 2])
        self.assertEqual(aug_sweep.layer_sizes(trefoil_front(2), prune=False), [1, 2, 3, 3])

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
        """Counts with and without the dropping agree, over even and odd p and grading_mod."""
        rng, positive, smaller = random.Random(40), Counter(), 0
        while min(positive[key] for key in itertools.product((0, 1), repeat=2)) < 15:
            pd = random_plat(rng, max_strands=6)
            p, grading_mod = rng.choice([2, 3, 5]), rng.choice(rhos(pd))
            shifts = random_shifts(rng, pd, p)
            if not pd.ruling_polynomial(grading_mod, shifts) and rng.random() < 0.9:
                continue
            front = plat_front(pd, p, grading_mod, maslov_shifts=shifts)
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
            (hopf, {'p': 3, 'maslov_shifts': [1, 0]}, 'must be even over F_3.*p = 2'),
            (hopf, {'p': 3, 't_values': [1]}, 't_values needs one value per component'),
            (hopf, {'p': 3, 't_values': [1, 3]}, 'units mod 3'), (hopf, {'p': 3, 't_values': [0, 1]}, 'units mod 3'),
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
