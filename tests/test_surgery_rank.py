"""Tests of the sparse exact ranks."""
import math
import random
import unittest
from collections import Counter

import sympy
from sympy.polys.matrices import DomainMatrix

from legendrian_links.surgery.cyclic_complex import CyclicComplex
from legendrian_links.surgery.hochschild import HochschildComplex
from legendrian_links.surgery.laurent import LaurentDGA, LaurentHochschildComplex
from legendrian_links.surgery.quiver_dga import QuiverDGA
from legendrian_links.surgery.rotation_complex import RotationComplex
from legendrian_links.surgery.sparse_rank import (
    DEFAULT_PRIMES,
    FilteredRanks,
    SparseMatrix,
    persistence_rank,
    rank_exact,
    rank_mod_p,
    rank_q,
)
from test_surgery_dga import converted


def sympy_rank(m):
    """sympy's exact rank over Q (its DomainMatrix, since Matrix.rank is slow on entries near 2^31)."""
    if not (m.n_rows and m.n_columns):
        return 0
    rows = [[sympy.QQ(v) for v in row] for row in m.to_dense()]
    return DomainMatrix(rows, (m.n_rows, m.n_columns), sympy.QQ).rank()


def kernel_basis(m, n_columns):
    """A basis of the kernel over Q of a SparseMatrix with n_columns columns, as sparse integer vectors."""
    if not m.n_rows:
        return [{j: 1} for j in range(n_columns)]
    basis = []
    for vector in sympy.Matrix(m.to_dense()).nullspace():
        scale = math.lcm(*[int(v.q) for v in vector])
        basis.append({i: int(v * scale) for i, v in enumerate(vector) if v})
    return basis


def random_sparse(rng, n_rows, n_cols, density, entries):
    columns = []
    for _ in range(n_cols):
        col = {}
        for i in range(n_rows):
            if rng.random() < density:
                v = rng.choice(entries)
                if v:
                    col[i] = v
        columns.append(col)
    return SparseMatrix(columns, n_rows)


def low_rank(rng, n_rows, n_cols, rank):
    """A product of random integer matrices of the given inner dimension, so its rank is at most `rank`."""
    a = [[rng.randint(-3, 3) for _ in range(rank)] for _ in range(n_rows)]
    b = [[rng.randint(-3, 3) for _ in range(n_cols)] for _ in range(rank)]
    columns = [{i: sum(a[i][t] * b[t][j] for t in range(rank)) for i in range(n_rows)} for j in range(n_cols)]
    return SparseMatrix([{i: v for i, v in col.items() if v} for col in columns], n_rows)


class TestRanks(unittest.TestCase):

    def test_primes_are_prime(self):
        for p in DEFAULT_PRIMES:
            self.assertTrue(sympy.isprime(p))

    def test_against_sympy(self):
        """rank_q, rank_exact and the rank modulo each prime equal sympy's rank on 200 random matrices up to 40 x 40,
        some with entries divisible by one of the primes and some of low rank."""
        rng = random.Random(20261212)
        p = DEFAULT_PRIMES[0]
        for trial in range(200):
            n_rows, n_cols = rng.randint(1, 40), rng.randint(1, 40)
            kind = trial % 4
            if kind == 0:
                m = random_sparse(rng, n_rows, n_cols, 0.1, [-2, -1, 1, 2, 3])
            elif kind == 1:
                m = random_sparse(rng, n_rows, n_cols, 0.3, [-1, 1, p, 2 * p, p + 1, -p])
            elif kind == 2:
                m = low_rank(rng, n_rows, n_cols, rng.randint(0, min(n_rows, n_cols, 6)))
            else:
                m = random_sparse(rng, n_rows, n_cols, 0.5, list(range(-5, 6)))
            expected = sympy_rank(m)
            self.assertEqual(rank_exact(m), expected, trial)
            self.assertEqual(rank_q(m).value, expected, trial)
            self.assertTrue(rank_q(m).certified)
            uncertified = rank_q(m, certify_below=0)
            self.assertEqual(uncertified.certified, not any(m.columns))     # a zero matrix is certified anyway
            self.assertEqual(uncertified.value, expected, trial)
            if kind != 1:
                for q in DEFAULT_PRIMES:
                    self.assertEqual(rank_mod_p(m, q), expected, trial)

    def test_a_prime_can_undercount(self):
        """The diagonal matrix diag(1, p) has rank 2 over Q and rank 1 modulo p; rank_q takes the other prime."""
        p, q = DEFAULT_PRIMES
        m = SparseMatrix([{0: 1}, {1: p}], 2)
        self.assertEqual(rank_mod_p(m, p), 1)
        self.assertEqual(rank_mod_p(m, q), 2)
        self.assertEqual(rank_q(m, certify_below=0).value, 2)

    def test_largest_rank_over_the_primes(self):
        """The unknot's Hochschild differential has entries 2, which vanish mod 2. With the primes 2 and 2^31 - 1 the
        larger rank counts, also when nothing is computed over Q."""
        cx = HochschildComplex(converted('unknot')[1])
        both, two, exact = (FilteredRanks(cx, primes, certify_below=0) for primes in ((2, 2**31 - 1), (2,), ()))
        got = [[ranks.rank_d(k, 6).value for k in range(5)] for ranks in (both, two, exact)]
        self.assertEqual(got[0], got[2])
        self.assertLess(sum(got[1]), sum(got[0]))

    def test_persistence_equals_rank_at_equal_caps(self):
        """With big_cap == cap the persistence rank is dim Z_k - dim B_k of the truncated complex."""
        cx = CyclicComplex(converted('figure_eight')[1])
        for k in range(-1, 3):
            for cap in (3, 4):
                z = len(cx.basis(k, cap)) - rank_q(cx.matrix(k, cap)).value
                b = rank_q(cx.matrix(k + 1, cap)).value
                self.assertEqual(persistence_rank(cx, k, cap, cap).value, z - b, (k, cap))


    def test_persistence_against_its_definition(self):
        """The rank of H_k(F_cap) -> H_k(F_big) is dim Z_k(F_cap) - dim(Z_k(F_cap) ∩ B_k(F_big)). Compute it that
        way, with the intersection's dimension as dim Z + dim B - dim(Z + B), from explicit bases in the coordinates
        of basis(k, big), and compare with the projection formula FilteredRanks uses."""
        for name in ('hopf', 'figure_eight', 'trefoil'):
            cx = CyclicComplex(converted(name)[1])
            ranks = FilteredRanks(cx)
            for k in range(-1, 3):
                for cap, big in ((2, 3), (3, 5), (4, 6)):
                    n_big = len(cx.basis(k, big))
                    # basis(k, big) is sorted by weight, so basis(k, cap) is its first part and a cycle of F_cap
                    # has the same coordinates in both
                    z = kernel_basis(cx.matrix(k, cap), len(cx.basis(k, cap)))
                    b = cx.matrix(k + 1, big, row_index={w: i for i, w in enumerate(cx.basis(k, big))}).columns
                    dim_z, dim_b = len(z), sympy_rank(SparseMatrix(b, n_big))
                    dim_intersection = dim_z + dim_b - sympy_rank(SparseMatrix(z + b, n_big))
                    self.assertEqual(ranks.persistence(k, cap, big).value, dim_z - dim_intersection,
                                     (name, k, cap, big))

    def test_filtered_ranks_edge_cases(self):
        """F_cap is zero below weight 1; big_cap below cap is refused; equal caps give dim H_k(F_cap); and each
        differential is reduced once per cap it is first needed at, though persistence reads it at several caps."""
        cx = CyclicComplex(converted('trefoil')[1])
        ranks = FilteredRanks(cx)
        built = []
        reduce = ranks._reduction

        def counting(degree, cap):
            before = ranks._reductions.get(degree)
            result = reduce(degree, cap)
            if result is not before:
                built.append((degree, result.cap))
            return result
        ranks._reduction = counting
        self.assertEqual(ranks.persistence(1, 0, 4).value, 0)
        self.assertEqual(ranks.persistence(1, -3, 4).value, 0)
        with self.assertRaises(ValueError):
            ranks.persistence(1, 4, 3)
        self.assertEqual(ranks.persistence(1, 4, 4), ranks.homology(1, 4))
        ranks.persistence(0, 2, 4)
        ranks.persistence(0, 3, 4)
        ranks.rank_d(1, 4)
        self.assertEqual(len(built), len(set(built)))
        self.assertIn((1, 4), built)

    def test_prepare_clears_and_keeps_ranks(self):
        """Reducing from the top degree down lets d_{k+1} clear columns of d_k. The ranks, and whether they are
        certified, are the same as with no clearing at all, at every pair of caps, and the same as rank_q of the
        matrices built directly."""
        for name, certify in (('hopf', 2000), ('figure_eight', 2000), ('figure_eight', 20)):
            lazy = FilteredRanks(HochschildComplex(converted(name)[1]), certify_below=certify)
            lazy._cleared = lambda degree, columns: ([set() for _ in DEFAULT_PRIMES], set())
            prepared = FilteredRanks(HochschildComplex(converted(name)[1]), certify_below=certify)
            cleared = []
            find = prepared._cleared

            def counting(degree, columns):
                out = find(degree, columns)
                cleared.append(sum(map(len, out[0])))
                return out
            prepared._cleared = counting
            prepared.prepare(dict.fromkeys(range(-1, 4), 7))
            self.assertGreater(sum(cleared), 0, name)
            for k in range(-1, 3):
                for cap, big in ((3, 7), (5, 7), (7, 7), (2, 4)):
                    with self.subTest(name=name, certify=certify, k=k, cap=cap, big=big):
                        self.assertEqual(prepared.persistence(k, cap, big), lazy.persistence(k, cap, big))
                        self.assertEqual(prepared.rank_d(k, cap), lazy.rank_d(k, cap))
                        direct = rank_q(prepared.cx.matrix(k, cap), certify_below=certify)
                        self.assertEqual(prepared.rank_d(k, cap), direct)

    def test_boundary_term_outside_the_basis(self):
        """A complex whose boundary leaves its own basis (weights that do not filter it) is reported, not silently
        miscounted."""
        cx = HochschildComplex(converted('hopf')[1])
        basis = cx.basis
        cx.basis = lambda degree, cap: tuple(e for e in basis(degree, cap) if degree != 0 or e[0] != 'c')
        with self.assertRaisesRegex(ValueError, 'not in basis'):
            FilteredRanks(cx).rank_d(1, 6)

    def test_exact_reduction_only_when_needed(self):
        """A map with more than certify_below columns is reduced exactly only when a query small enough to certify
        asks, and then only its first certify_below columns; the answers match a fresh object's."""
        cx = HochschildComplex(converted('figure_eight')[1])
        ranks = FilteredRanks(cx, certify_below=10)
        ranks.prepare({1: 7})
        self.assertGreater(len(cx.basis(1, 7)), 10)
        self.assertEqual(len(ranks._reductions[1].exact_leads), 0)
        small = next(cap for cap in range(7, 0, -1) if len(cx.basis(1, cap)) <= 10)
        result = ranks.rank_d(1, small)
        self.assertTrue(result.certified)
        self.assertEqual(len(ranks._reductions[1].exact_leads), 10)
        self.assertEqual(result, rank_q(cx.matrix(1, small), certify_below=10))
        self.assertFalse(ranks.rank_d(1, 7).certified)

    def test_restrict_rows(self):
        m = SparseMatrix([{0: 1, 2: 5}, {1: -2}, {}], 3, ['a', 'b', 'c'])
        r = m.restrict_rows({1, 2})
        self.assertEqual(r.columns, [{2: 5}, {1: -2}, {}])
        self.assertEqual((r.n_rows, r.row_labels), (3, ['a', 'b', 'c']))
        self.assertEqual(m.columns, [{0: 1, 2: 5}, {1: -2}, {}])     # unchanged


class MatrixOnly:
    """A complex that gives FilteredRanks its matrices and no compute_boundary."""

    def __init__(self, cx):
        self.basis, self.weight, self.matrix = cx.basis, cx.weight, cx.matrix


def count_boundaries(cx):
    """Make cx record the elements whose boundary is computed, in the list returned."""
    computed, compute = [], cx.compute_boundary

    def counting(element):
        computed.append(element)
        return compute(element)
    cx.compute_boundary = counting
    return computed


class TestSkippedColumns(unittest.TestCase):
    """FilteredRanks does not compute the boundaries of cleared columns, and no rank or certificate changes."""

    def compare_with_matrices(self, label, cx, top, cap, **options):
        """The rank of every d_k on every F_w, with the rows of weight <= split set to zero for every split, and whether
        it is certified, against rank_q of the matrix built directly."""
        ranks = FilteredRanks(cx, **options)
        ranks.prepare(dict.fromkeys(range(-1, top + 1), cap))
        for k in range(-1, top + 1):
            for w in range(1, cap + 1):
                m = cx.matrix(k, w)
                for split in range(w):
                    rows = {i for i, e in enumerate(m.row_labels) if cx.weight(e) > split}
                    self.assertEqual(ranks._rank_above(k, w, split), rank_q(m.restrict_rows(rows), **options),
                                     (label, options, k, w, split))

    def test_every_restriction(self):
        dgas = {name: converted(name)[1] for name in ('trefoil', 'hopf', 'figure_eight')}
        for name, dga in dgas.items():
            laurent = LaurentHochschildComplex(LaurentDGA.from_quiver_dga(dga))
            for cx in (CyclicComplex(dga), RotationComplex(dga), HochschildComplex(dga), laurent,
                       MatrixOnly(CyclicComplex(dga))):
                for certify_below in (2000, 15, 0):
                    self.compare_with_matrices((name, type(cx).__name__), cx, 3, 5, certify_below=certify_below)
            self.compare_with_matrices(name, CyclicComplex(dga), 3, 5, primes=(3,), certify_below=0)

    def test_fewer_boundaries_than_columns(self):
        """In the degrees 0, 1 and 2 of the figure eight knot some columns are cleared. Their boundaries are not
        computed, and every other one is computed once, with the exact pass over Q and without it."""
        for kind, cap in ((CyclicComplex, 6), (RotationComplex, 5), (HochschildComplex, 5)):
            for certify_below in (2000, 0):
                cx = kind(converted('figure_eight')[1])
                computed = count_boundaries(cx)
                FilteredRanks(cx, certify_below=certify_below).prepare(dict.fromkeys(range(4), cap))
                self.assertEqual(len(computed), len(set(computed)))
                calls = Counter(cx.degree(e) for e in computed)
                for k in range(3):
                    self.assertGreater(len(cx.basis(k - 1, cap)), 0)
                    self.assertGreater(calls[k], 0)
                    self.assertLess(calls[k], len(cx.basis(k, cap)), (kind, certify_below, k))
                self.assertEqual(calls[3], len(cx.basis(3, cap)))     # there is nothing in degree 4

    def test_no_boundaries_into_zero(self):
        """The trefoil has no words of degree -1, so no boundary of a word of degree 0 is computed."""
        cx = CyclicComplex(converted('trefoil')[1])
        computed = count_boundaries(cx)
        result = FilteredRanks(cx).rank_d(0, 5)
        self.assertEqual((result.value, result.certified, computed), (0, True, []))
        self.assertGreater(len(cx.basis(0, 5)), 0)

    def test_exact_prefix_skips_cleared_columns(self):
        """With certify_below smaller than the number of columns of d_1, its first columns are reduced over Q when a
        small query needs them, without the ones that d_2 clears over Q."""
        cx, cap = CyclicComplex(converted('figure_eight')[1]), 6
        certify_below = len(cx.basis(1, cap)) - 1
        ranks = FilteredRanks(cx, certify_below=certify_below)
        ranks.prepare({2: cap, 1: cap})
        self.assertLessEqual(len(cx.basis(2, cap)), certify_below)
        self.assertEqual(len(ranks._reductions[1].exact_leads), 0)
        computed = count_boundaries(cx)
        result = ranks.rank_d(1, cap - 1)
        self.assertEqual(len(ranks._reductions[1].exact_leads), certify_below)
        self.assertGreater(len(computed), 0)
        self.assertLess(len(computed), certify_below)
        self.assertEqual(result, rank_q(cx.matrix(1, cap - 1)))
        self.assertTrue(result.certified)

    def test_small_primes_do_not_certify(self):
        """d x = -3 z, d y = z and d a = x + 3 y. Modulo 3 the boundary of a is x, which clears the column of x, though
        that is not zero. On F_2 it is the only column, so the rank is 1 over Q and 0 modulo 3: the 0 must not be
        certified."""
        dga = QuiverDGA.from_terms([('z', 0, 0, 0), ('x', 1, 0, 0), ('y', 1, 0, 0), ('a', 2, 0, 0)],
                                   {'x': [(-3, ('z',))], 'y': [(1, ('z',))], 'a': [(1, ('x',)), (3, ('y',))]})
        for primes, expected in (((3,), (0, False)), ((3, DEFAULT_PRIMES[0]), (1, False)), (DEFAULT_PRIMES, (1, False)),
                                 ((), (1, True))):
            ranks = FilteredRanks(CyclicComplex(dga, (1, 2, 3, 6)), primes, certify_below=0)
            ranks.prepare({2: 6, 1: 6})
            result = ranks.rank_d(1, 2)
            self.assertEqual((result.value, result.certified), expected, primes)


class TestInvalidWeights(unittest.TestCase):
    """Weights that do not make the differential lower the weight are refused when a complex is built."""

    KINDS = (CyclicComplex, HochschildComplex, RotationComplex)

    def test_refused(self):
        dga = converted('trefoil')[1]     # weights (1, 1, 1, 4, 4) are the least
        for kind in self.KINDS:
            for weights in ((2, 2, 2, 1, 1), (1, 1, 1, 4, 3), (1, 2, 1, 4, 5)):
                with self.assertRaisesRegex(ValueError, 'do not make the differential lower the weight'):
                    kind(dga, weights)
            with self.assertRaisesRegex(ValueError, 'weight >= 1'):
                kind(dga, (0, 1, 1, 4, 4))

    def test_names_the_generators(self):
        with self.assertRaisesRegex(ValueError, r'too small on \{5\}$'):
            CyclicComplex(converted('trefoil')[1], (1, 1, 1, 4, 3))

    def test_other_weights_are_kept(self):
        dga = converted('trefoil')[1]
        for kind in self.KINDS:
            self.assertEqual(kind(dga, [1, 2, 1, 5, 7]).weights, (1, 2, 1, 5, 7))
            self.assertEqual(kind(dga).weights, (1, 1, 1, 4, 4))


if __name__ == '__main__':
    unittest.main()
