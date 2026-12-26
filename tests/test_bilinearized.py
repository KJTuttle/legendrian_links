"""All pairs of augmentations at once (algebra/bilinearized.py) against DGA.bilin_poincare_poly, one pair at a time."""
import unittest
from collections import Counter
from unittest import mock

import numpy as np
import sympy

import legendrian_links as ll
from legendrian_links import algebra
from legendrian_links.algebra import bilinearized
from legendrian_links.data import LINKS
from legendrian_links.surgery.sparse_rank import SparseMatrix, rank_mod_p

Q = sympy.Symbol('q')
# One prime for each integer type: int16 (up to 127), int32 (from 131 on), int64 (up to 2^31 - 1) and Python integers
PRIMES = (2, 3, 5, 127, 131, 32749, 32771, 2 ** 31 - 1, 2 ** 31 + 11)


def plat(name, **options):
    data = LINKS[name]
    return ll.PlatDiagram(n_strands=data['n_strands'], front_crossings=data['front_crossings'], lazy_disks=False,
                          lazy_lch=True, lazy_rsft=True, **options)


def rebuilt(dga, **changes):
    """The DGA with some arguments changed, without augmentations. Gradings are reduced mod grading_mod."""
    arguments = {
        'gradings': dga.gradings, 'differentials': dga.differentials, 'coeff_mod': dga.coeff_mod,
        'grading_mod': dga.grading_mod, 'coefficient_subs': dga.coefficient_subs,
        'coefficient_gradings': dga.coefficient_gradings, 'commutative': dga.commutative}
    return algebra.DGA(**{**arguments, **changes}, lazy_augs=True, lazy_bilin=True)


def lch(name, p, **changes):
    """The LCH DGA of a link of links.json over Z/p with its augmentations."""
    pd = plat(name)
    pd.set_lch(lazy_augs=True, lazy_bilin=True, coeff_mod=p)
    dga = rebuilt(pd.lch_dga, **changes)
    dga.set_augmentations()
    return dga


def pda(name, rsft_algebra):
    pd = plat(name, rsft_algebra=rsft_algebra)
    pd.set_rsft(lazy_augs=True, lazy_bilin=True)
    pd.rsft_dga.set_augmentations()
    return pd.rsft_dga


def dga_from(gradings, differentials, p, augmentations=None):
    """A DGA from {name: degree} and {name: differential}, with the generators that are left out sent to 0. The
    augmentations are {name: value} dicts and are not checked."""
    symbols = {name: sympy.Symbol(name, commutative=False) for name in gradings}
    dga = algebra.DGA(
        gradings={symbols[name]: k for name, k in gradings.items()},
        differentials={g: algebra.Differential(sympy.sympify(differentials.get(name, 0), locals=symbols), coeff_mod=p)
                       for name, g in symbols.items()},
        coeff_mod=p, lazy_augs=True, lazy_bilin=True)
    if augmentations is not None:
        dga.augmentations = [{symbols[name]: v for name, v in aug.items()} for aug in augmentations]
    return dga


def one_pair_at_a_time(dga):
    """What all_poincare_polys should give, as lists so that the order counts too."""
    polys, failures = [], []
    for i, aug_1 in enumerate(dga.augmentations):
        for j, aug_2 in enumerate(dga.augmentations):
            if i != j and (dga.commutative or dga.lin_only):
                continue
            polys.append(((i, j), dga.bilin_poincare_poly(aug_1, aug_2)))
            left, _ = dga.bilinearized_factors(dga.augmentation_values(aug_1))
            _, right = dga.bilinearized_factors(dga.augmentation_values(aug_2))
            if not dga._bilin_d_squared_is_zero(dga._bilin_columns(left, right)):
                failures.append((i, j))
    return polys, failures


class TestAllPairs(unittest.TestCase):

    def check(self, dga, n_augs, n_failures=0):
        """set_all_bilin, and other block sizes, against one pair at a time. Returns the polynomials."""
        self.assertEqual(len(dga.augmentations), n_augs)
        polys, failures = one_pair_at_a_time(dga)
        self.assertEqual(len(failures), n_failures)
        dga.set_all_bilin()
        self.assertEqual(list(dga.bilin_polys.items()), polys)
        self.assertEqual(dga.bilin_d_squared_failures, failures)
        self.assertEqual(dga.lin_poly_list, sorted({p for (i, j), p in polys if i == j}, key=str))
        self.assertEqual(dga.bilin_poly_list, None if dga.lin_only else sorted({p for _, p in polys}, key=str))
        for block_pairs in (1, 3 * n_augs + 1, 10 ** 9):
            again = bilinearized.all_poincare_polys(dga, block_pairs=block_pairs)
            self.assertEqual((list(again[0].items()), again[1]), (polys, failures), block_pairs)
        return dict(polys)

    def test_knots(self):
        for name, p, n_augs in (('m8_21', 2, 16), ('K9_46', 2, 8), ('K14n24246', 2, 8), ('m8_21', 3, 51),
                                ('K9_46', 3, 18), ('m3_1', 5, 26)):
            with self.subTest(name=name, p=p):
                self.check(lch(name, p), n_augs)

    def test_links_with_several_components(self):
        for name, p, n_augs in (('polyfillable', 2, 12), ('polyfillable', 3, 36), ('poly_double_trefoil', 2, 54)):
            with self.subTest(name=name, p=p):
                self.assertGreater(plat(name).n_components, 1)
                self.check(lch(name, p), n_augs)

    def test_cyclic_gradings(self):
        for name, p, m, n_augs in (('m3_1', 2, 1, 20), ('4_1', 2, 1, 48), ('m8_21', 2, 2, 16), ('m3_1', 5, 2, 26)):
            with self.subTest(name=name, p=p, m=m):
                self.check(lch(name, p, grading_mod=m), n_augs)

    def test_odd_grading_mod_needs_z2(self):
        dga = lch('m3_1', 3, grading_mod=1)
        with self.assertRaisesRegex(ValueError, 'needs coeff_mod 2'):
            bilinearized.all_poincare_polys(dga)

    def test_lin_only(self):
        for p, n_augs in ((2, 16), (3, 51)):
            with self.subTest(p=p):
                polys = self.check(lch('m8_21', p, lin_only=True), n_augs)
                self.assertEqual(list(polys), [(i, i) for i in range(n_augs)])

    def test_tensor_pda_with_d_squared_not_zero(self):
        """The tensor algebra is not a DGA here, and 3,504 of the 7,056 pairs have d^2 != 0."""
        polys = self.check(pda('poly_double_trefoil', 'tensor'), 84, n_failures=3504)
        self.assertEqual(len(polys), 7056)

    def test_commutative_pda(self):
        polys = self.check(pda('poly_double_trefoil', 'commutative'), 84)
        self.assertEqual(len(polys), 84)

    def test_homology_max_degree(self):
        """The polynomials are the full ones without the degrees above the limit. The rank from the first degree above
        it still counts."""
        full = self.check(lch('m8_21', 3), 51)
        for max_degree in (-1, 0, 1):
            with self.subTest(max_degree=max_degree):
                polys = self.check(lch('m8_21', 3, homology_max_degree=max_degree), 51)
                self.assertEqual(polys, {pair: sum(poly.coeff(Q, k) * Q ** k for k in range(-1, max_degree + 1))
                                         for pair, poly in full.items()})

    def test_few_augmentations(self):
        for p in (2, 3):
            for n_augs in (0, 1):
                with self.subTest(p=p, n_augs=n_augs):
                    dga = lch('m8_21', p)
                    dga.augmentations = dga.augmentations[:n_augs]
                    self.check(dga, n_augs)

    def test_no_generators_of_degree_0(self):
        """The only augmentation is 0, on d(x) = y + z y with |x| = 2, |y| = 1 and |z| = 1, so d(x) = y in homology."""
        for p in (2, 3):
            with self.subTest(p=p):
                dga = dga_from({'x': 2, 'y': 1, 'z': 1}, {'x': 'y + z*y'}, p)
                dga.set_augmentations()
                self.assertEqual(self.check(dga, 1), {(0, 0): Q})
        with self.subTest('no terms at all'):
            self.assertEqual(self.check(dga_from({'x': 1}, {}, 3, [{}]), 1), {(0, 0): Q})

    def test_left_and_right(self):
        """By hand: with d(x) = a y b, |x| = 2, |y| = 1 and |a| = |b| = 0, the pair (e_1, e_2) has d(x) = e_1(a) e_2(b)
        y. So x and y cancel exactly when e_1(a) and e_2(b) are both nonzero."""
        for p in (2, 3, 131):
            with self.subTest(p=p):
                dga = dga_from({'x': 2, 'y': 1, 'a': 0, 'b': 0}, {'x': 'a*y*b'}, p, [{'a': 1}, {'b': p - 1}])
                kept, cancelled = Q ** 2 + Q + 2, sympy.Integer(2)
                self.assertEqual(self.check(dga, 2), {(0, 0): kept, (0, 1): cancelled, (1, 0): kept, (1, 1): kept})

    def test_every_integer_type(self):
        """Random values in degree 0 in place of augmentations, also beyond 0, ..., p - 1, so that d^2 is often not 0.
        The first one is 0, where the differential is 0. The value -1 gives the entry p - 1, the largest one."""
        rng = np.random.default_rng(0)
        for p in PRIMES:
            with self.subTest(p=p):
                dga = dga_from(
                    {'w': 3, 'x1': 2, 'x2': 2, 'y1': 1, 'y2': 1, 'z': 0, 'a': 0, 'b': 0},
                    {'w': 'a*x1 - x2*b + x1*b*a', 'x1': 'a*y1*b + y2*b*b*b', 'x2': 'b*y1 - 2*y2*a*a',
                     'y1': 'a*z*b - 3*z*a + b*b', 'y2': 'z*z*a - b'}, p,
                    [{}] + [{name: int(rng.choice([0, 1, -1, p // 2, p + 2])) for name in 'zab'} for _ in range(11)])
                polys, failures = one_pair_at_a_time(dga)
                self.assertGreater(len({poly for _, poly in polys}), 2)
                self.assertTrue(0 < len(failures) < 144, len(failures))
                self.check(dga, 12, n_failures=len(failures))

    def test_many_degrees(self):
        """d(x_k) = a_k y_k in 70 different degrees: 2^70 possible sets of ranks, more than fit into 64 bits."""
        n = 70
        dga = dga_from(
            {name: k for i in range(n) for name, k in ((f'x{i}', 2 * i + 2), (f'y{i}', 2 * i + 1), (f'a{i}', 0))},
            {f'x{i}': f'a{i}*y{i}' for i in range(n)}, 2, [{}, *({f'a{i}': 1} for i in range(n))])
        polys = self.check(dga, n + 1)
        self.assertEqual(len(set(polys.values())), n + 1)

    def test_polynomials_are_made_once_for_each_set_of_ranks(self):
        dga = lch('m8_21', 2)
        layout = dga.bilinearized_layout()
        with mock.patch.object(layout, 'poly_from_ranks', wraps=layout.poly_from_ranks) as make:
            dga.set_all_bilin()
        self.assertEqual((len(dga.bilin_polys), make.call_count), (256, 5))

    def test_published_table(self):
        """The 256 pairs of m(8_21) over Z/2: Bourgeois and Galant, arXiv:1905.12037v4, Example 3.4."""
        dga = lch('m8_21', 2)
        dga.set_all_bilin()
        self.assertEqual(Counter(dga.bilin_polys.values()),
                         {2 * Q + 4 + 1 / Q: 4, Q + 3 + 1 / Q: 12, Q + 2: 108, sympy.Integer(1): 48, 2 + 1 / Q: 84})

    def test_integer_augmentations(self):
        """Over Z, set_all_bilin takes one pair at a time. With d(x) = 2 a y the rank is over Q."""
        dga = dga_from({'x': 2, 'y': 1, 'a': 0}, {'x': '2*a*y'}, 0, [{'a': 0}, {'a': 3}])
        dga.set_all_bilin()
        kept, cancelled = Q ** 2 + Q + 1, sympy.Integer(1)
        self.assertEqual(dga.bilin_polys, {(0, 0): kept, (0, 1): kept, (1, 0): cancelled, (1, 1): cancelled})
        with self.assertRaisesRegex(ValueError, 'prime coeff_mod'):
            bilinearized.all_poincare_polys(dga)


class TestFactors(unittest.TestCase):
    """The factors of all augmentations at once against DGA.bilinearized_factors, one augmentation at a time."""

    def check(self, dga):
        p = dga.coeff_mod
        dtype = np.uint8 if p == 2 else bilinearized.integer_type(p)
        shape = (len(dga.bilinearized_slots()), len(dga.augmentations))
        one_at_a_time = [dga.bilinearized_factors(dga.augmentation_values(aug)) for aug in dga.augmentations]
        for side, factors in enumerate(bilinearized._factors(dga, dtype)):
            self.assertEqual((factors.shape, factors.dtype), (shape, np.dtype(dtype)))
            self.assertEqual(factors.T.tolist(), [[int(v) % p for v in both[side]] for both in one_at_a_time])

    def test_every_prime(self):
        """The words around y include the empty one, a repeated letter, and one word on both sides. The values and the
        coefficients include p - 1, which gives the largest products, and numbers outside 0, ..., p - 1."""
        for p in PRIMES:
            with self.subTest(p=p):
                numbers = (0, 1, -1, p - 1, p, p + 2, -p - 1, p // 2, 5 * p ** 3 - 1)
                dga = dga_from({'x': 2, 'y': 1, 'a': 0, 'b': 0},
                               {'x': f'y - a*a*a*y*b + {p + 1}*a*b*y*a*b - {p // 2}*b*y*a*a*a + y*b*a'}, p,
                               [{'a': a, 'b': b} for a in numbers for b in numbers])
                words = {word for slot in dga.bilinearized_slots() for word in slot[3:]}
                a, b = 2, 3
                self.assertTrue({(), (a, a, a), (a, b)} <= words, words)
                self.check(dga)

    def test_no_slots(self):
        for p in PRIMES:
            with self.subTest(p=p):
                dga = dga_from({'x': 1, 'a': 0}, {}, p, [{}, {'a': -1}, {'a': p + 1}])
                self.assertEqual(dga.bilinearized_slots(), [])
                self.check(dga)

    def test_values_outside_degree_0(self):
        dga = dga_from({'x': 2, 'y': 1, 'a': 0}, {'x': 'a*y'}, 3, [{'a': 1}, {'y': 1}])
        with self.assertRaisesRegex(ValueError, 'has degree 1, not 0'):
            bilinearized.all_poincare_polys(dga)


class TestBatchRanks(unittest.TestCase):

    def check(self, matrix, p):
        ranks = bilinearized.batch_ranks_mod_p(matrix, p)
        self.assertEqual(ranks.shape, matrix.shape[2:])
        for lane in range(matrix.shape[2]):
            columns = [{i: int(v) for i, v in enumerate(column) if v} for column in matrix[:, :, lane]]
            self.assertEqual(ranks[lane], rank_mod_p(SparseMatrix(columns=columns, n_rows=matrix.shape[1]), p),
                             (p, matrix.shape, lane))
        return ranks

    def test_random_matrices(self):
        """Dense and sparse ones, products of low rank, and zero matrices in lanes among the others."""
        rng = np.random.default_rng(0)
        for p in PRIMES:
            dtype = bilinearized.integer_type(p)
            for n_columns, n_rows in ((1, 1), (5, 7), (7, 5), (6, 6), (1, 4)):
                dense = rng.integers(0, p, size=(n_columns, n_rows, 40))
                sparse = dense * (rng.random(dense.shape) < 0.3)
                low = np.einsum('ail,ajl->ijl', rng.integers(0, p, size=(2, n_columns, 40)).astype(object),
                                rng.integers(0, p, size=(2, n_rows, 40)).astype(object)) % p
                matrix = np.concatenate([dense, sparse, low, np.zeros_like(dense[:, :, :3])], axis=2).astype(dtype)
                before = matrix.copy()
                ranks = self.check(matrix, p)
                self.assertTrue((matrix == before).all())
                self.assertEqual(ranks[-3:].tolist(), [0, 0, 0])
                self.assertEqual(ranks.max(), min(n_columns, n_rows))

    def test_largest_entries(self):
        """Entries p - 1 give the largest products."""
        for p in PRIMES:
            matrix = np.full((4, 4, 2), p - 1, dtype=bilinearized.integer_type(p))
            for i in range(4):
                matrix[i, i, 1] = 0
            self.assertEqual(self.check(matrix, p).tolist(), [1, 4 if p != 3 else 3])

    def test_empty_matrices(self):
        for shape in ((0, 0, 5), (3, 0, 5), (0, 3, 5), (2, 3, 0)):
            self.assertEqual(self.check(np.zeros(shape, dtype=np.int16), 3).tolist(), [0] * shape[2])

    def test_integer_types(self):
        self.assertEqual([bilinearized.integer_type(p) for p in PRIMES[1:]],
                         [np.int16] * 3 + [np.int32] * 2 + [np.int64] * 2 + [object])
