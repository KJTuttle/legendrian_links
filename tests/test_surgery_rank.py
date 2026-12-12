"""Tests of the sparse exact ranks (milestone M5)."""
import random
import unittest
import sympy
from sympy.polys.matrices import DomainMatrix
from legendrian_links.surgery.cyclic_complex import CyclicComplex
from legendrian_links.surgery.sparse_rank import (
    DEFAULT_PRIMES, SparseMatrix, persistence_rank, rank_exact, rank_mod_p, rank_q)
from test_surgery_dga import converted


def sympy_rank(m):
    """sympy's exact rank over Q (its DomainMatrix, since Matrix.rank is slow on entries near 2^31)."""
    if not (m.n_rows and m.n_columns):
        return 0
    rows = [[sympy.QQ(v) for v in row] for row in m.to_dense()]
    return DomainMatrix(rows, (m.n_rows, m.n_columns), sympy.QQ).rank()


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

    def test_persistence_equals_rank_at_equal_caps(self):
        """With big_cap == cap the persistence rank is dim Z_k - dim B_k of the truncated complex."""
        cx = CyclicComplex(converted('figure_eight')[1])
        for k in range(-1, 3):
            for cap in (3, 4):
                z = len(cx.basis(k, cap)) - rank_q(cx.matrix(k, cap)).value
                b = rank_q(cx.matrix(k + 1, cap)).value
                self.assertEqual(persistence_rank(cx, k, cap, cap).value, z - b, (k, cap))


if __name__ == '__main__':
    unittest.main()
