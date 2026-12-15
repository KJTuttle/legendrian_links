import unittest

import numpy as np
import sympy

from helpers import poly_equal
from legendrian_links import algebra, utils
from legendrian_links.algebra import linear

LOG = utils.get_logger(__name__)


class TestMatrix(unittest.TestCase):

    def test_modulus(self):
        self.assertFalse(
            np.any(
                algebra.Matrix([[4]], coeff_mod=3).values
                - algebra.Matrix([[1]], coeff_mod=3).values
            )
        )
        self.assertFalse(
            np.any(
                algebra.Matrix([[1, 2], [2, 2]], coeff_mod=2).values
                - algebra.Matrix([[1, 0], [0, 0]], coeff_mod=2).values
            )
        )

    def test_ref_methods(self):
        ref_q = algebra.Matrix([[1, 0], [1, 1]], coeff_mod=2)
        ref_q_inv = ref_q
        ref = algebra.Matrix([[1, 1, 1, 0], [0, 1, 0, 0]], coeff_mod=2)
        mat = ref_q_inv.multiply(ref)
        mat.set_row_echelon()
        self.assertTrue(np.array_equal(ref.values, mat.ref.values))
        self.assertTrue(np.array_equal(ref_q_inv.values, mat.ref_q_inv.values))
        self.assertTrue(np.array_equal(ref_q.values, mat.ref_q.values))

        ref_q = algebra.Matrix([[1, 0], [1, 1]], coeff_mod=2)
        ref_q_inv = ref_q
        ref = algebra.Matrix([[1, 0, 1, 0], [0, 1, 0, 0]], coeff_mod=2)
        mat = ref_q_inv.multiply(ref)
        mat.set_red_row_echelon()
        self.assertTrue(np.array_equal(ref.values, mat.ref.values))
        self.assertTrue(np.array_equal(ref_q_inv.values, mat.ref_q_inv.values))
        self.assertTrue(np.array_equal(ref_q.values, mat.ref_q.values))

    def test_kernel(self):
        mat = algebra.Matrix([[0, 1], [0, 0]])
        ker = mat.kernel()
        self.assertEqual(len(ker), 1)
        self.assertTrue(np.array_equal([1, 0], ker[0]))

        mat = algebra.Matrix([[1, 5], [0, 0]])
        ker = mat.kernel()
        self.assertEqual(len(ker), 1)
        self.assertTrue(np.array_equal([-5, 1], ker[0]))

        mat = algebra.Matrix(np.zeros([2, 2]))
        ker = mat.kernel()
        self.assertEqual(len(ker), 2)


    def test_non_square_det_and_inverse_raise(self):
        mat = algebra.Matrix([[1, 0, 1]], coeff_mod=2)
        with self.assertRaises(ValueError):
            mat.det()
        with self.assertRaises(ValueError):
            mat.get_inverse()

    def test_linear_map_matrix(self):
        x, y, a, b = sympy.symbols('x y a b')
        lin = linear.LinearMap(coeff_dict={x: 2 * a - b, y: b}, range_symbols=[a, b], coeff_mod=0)
        self.assertTrue(np.array_equal(lin.matrix.values, [[2, 0], [-1, 1]]))

class TestMatrixChainComplex(unittest.TestCase):

    def test_trivial(self):
        ranks = {0: 1}
        differentials = {}
        cx = algebra.MatrixChainComplex(ranks=ranks, differentials=differentials, coeff_mod=2)
        self.assertEqual(cx.poincare_poly(), 1)

    def test_stabilization(self):
        ranks = {0: 1, 1: 1}
        differentials = {1: algebra.Matrix([[1]], coeff_mod=0)}
        cx = algebra.MatrixChainComplex(ranks=ranks, differentials=differentials, coeff_mod=0)
        self.assertEqual(cx.poincare_poly(), 0)

    def test_circle(self):
        ranks = {0: 1, 1: 1}
        differentials = {1: algebra.Matrix([[0]], coeff_mod=0)}
        cx = algebra.MatrixChainComplex(ranks=ranks, differentials=differentials, coeff_mod=0)
        self.assertEqual(cx.poincare_poly(), 1 + algebra.DEGREE_VAR)

    def test_rp2(self):
        ranks = {0: 1, 1: 1, 2: 1}
        differentials = {
            2: algebra.Matrix([[2]], coeff_mod=0),
            1: algebra.Matrix([[0]], coeff_mod=0)
        }
        cx = algebra.MatrixChainComplex(ranks=ranks, differentials=differentials, coeff_mod=0)
        self.assertEqual(cx.poincare_poly(), 1)

        ranks = {0: 1, 1: 1, 2: 1}
        differentials = {
            2: algebra.Matrix([[2]], coeff_mod=2),
            1: algebra.Matrix([[0]], coeff_mod=2)
        }
        cx = algebra.MatrixChainComplex(ranks=ranks, differentials=differentials, coeff_mod=2)
        self.assertEqual(cx.poincare_poly(), 1 + algebra.DEGREE_VAR + algebra.DEGREE_VAR ** 2)

    def test_non_diag(self):
        ranks = {0: 1, 1: 2}
        differentials = {
            1: algebra.Matrix([[1, 0]], coeff_mod=0)
        }
        cx = algebra.MatrixChainComplex(ranks=ranks, differentials=differentials, coeff_mod=0)
        self.assertEqual(cx.poincare_poly(), algebra.DEGREE_VAR)

        ranks = {0: 2, 1: 2}
        differentials = {
            1: algebra.Matrix([[1, 0], [0, 0]], coeff_mod=0)
        }
        cx = algebra.MatrixChainComplex(ranks=ranks, differentials=differentials, coeff_mod=0)
        self.assertEqual(cx.poincare_poly(), 1 + algebra.DEGREE_VAR)

        ranks = {0: 2, 1: 2}
        differentials = {
            1: algebra.Matrix([[0, 1], [0, 0]], coeff_mod=0)
        }
        cx = algebra.MatrixChainComplex(ranks=ranks, differentials=differentials, coeff_mod=0)
        cx.set_qrs_decomposition()
        self.assertEqual(cx.poincare_poly(), 1 + algebra.DEGREE_VAR)


class TestSpectralSequence(unittest.TestCase):

    def test_trivial(self):
        x = sympy.symbols('x')
        gradings = {x: 0}
        differentials = {x: algebra.Differential(0, coeff_mod=0)}
        filtration_levels = {x: 1}
        specseq = algebra.SpectralSequence(
            gradings=gradings, differentials=differentials, filtration_levels=filtration_levels, coeff_mod=0)
        p_poly = specseq.poincare_poly()
        self.assertEqual(p_poly, algebra.FILTRATION_VAR)

    def test_circle(self):
        # Morse function on a circle
        n, s = sympy.symbols('n, s')
        gradings = {n: 1, s: 0}
        differentials = {
            n: algebra.Differential(0, coeff_mod=0),
            s: algebra.Differential(0, coeff_mod=0)}
        filtration_levels = {n: 1, s: 1}
        specseq = algebra.SpectralSequence(
            gradings=gradings, differentials=differentials, filtration_levels=filtration_levels, coeff_mod=0)
        p_poly = specseq.poincare_poly()
        self.assertTrue(poly_equal(p_poly, algebra.FILTRATION_VAR * (1 + algebra.DEGREE_VAR)))

    def test_sphere(self):
        # Morse function with a pair of critical points on S2 for north and south poles
        # This converges at the zeroth page
        n, s = sympy.symbols('n, s')
        gradings = {n: 2, s: 0}
        differentials = {
            n: algebra.Differential(0, coeff_mod=0),
            s: algebra.Differential(0, coeff_mod=0)}
        filtration_levels = {n: 2, s: 1}
        specseq = algebra.SpectralSequence(
            gradings=gradings, differentials=differentials, filtration_levels=filtration_levels, coeff_mod=0)
        p_poly = specseq.poincare_poly()
        expected = (
                (algebra.PAGE_VAR + 1) * algebra.FILTRATION_VAR
                * (1 + algebra.FILTRATION_VAR * algebra.DEGREE_VAR ** 2)
        )
        LOG.info('sphere')
        LOG.info(p_poly)
        LOG.info(expected)
        self.assertTrue(poly_equal(p_poly, expected))

    def test_heart_sphere(self):
        # Try the heart shaped sphere, with one of the humps higher than the other,
        # each critical point in its own filtration level
        w, x, y, z = sympy.symbols('w,x,y,z')
        gradings = {w: 2, x: 2, y: 1, z: 0}
        differentials = {
            w: algebra.Differential(y, coeff_mod=2),
            x: algebra.Differential(y, coeff_mod=2),
            y: algebra.Differential(0, coeff_mod=2),
            z: algebra.Differential(0, coeff_mod=2)}
        filtration_levels = {w: 4, x: 3, y: 2, z: 1}
        specseq = algebra.SpectralSequence(
            gradings=gradings, differentials=differentials, filtration_levels=filtration_levels, coeff_mod=2)
        p_poly = specseq.poincare_poly()
        # Checked by hand
        p = algebra.FILTRATION_VAR
        q = algebra.DEGREE_VAR
        r = algebra.PAGE_VAR
        expected = p + (q * p**2) + (p**3 + p**4)*q**2 + (r + r**2 + r**3)*(p + (p**4)*(q**2))
        LOG.info('heart sphere')
        LOG.info(p_poly)
        LOG.info(expected)
        self.assertTrue(poly_equal(p_poly, expected))


class TestLinearHelpers(unittest.TestCase):

    def test_num_inverse(self):
        self.assertEqual(sympy.Rational(1, 2), linear.num_inverse(2, 0))
        self.assertEqual(sympy.Rational(3, 2), linear.num_inverse(sympy.Rational(2, 3), 0))
        self.assertEqual(1, linear.num_inverse(1, 2))
        self.assertEqual(2, linear.num_inverse(3, 5))

    def test_prod(self):
        a, b, c = sympy.symbols('a b c', commutative=False)
        factors = [a, b, c]
        self.assertEqual(linear.prod(factors), a * b * c)
        self.assertNotEqual(linear.prod(factors), c * b * a)
        self.assertEqual(factors, [a, b, c], "prod must not modify its argument")
        self.assertEqual(linear.prod([]), 1)
        self.assertEqual(linear.prod([2, 3, 5]), 30)

    def test_one_hot(self):
        self.assertTrue(np.array_equal(linear.one_hot_array(1, 2), [0, 1]))
        self.assertTrue(np.array_equal(linear.one_hot_array(3, 5), [0, 0, 0, 1, 0]))


if __name__ == '__main__':
    unittest.main()


class TestSparseSpectralSequence(unittest.TestCase):
    """The sparse spectral sequence (algebra.complexes.SparseFilteredLayout), which DGA.bilin_spectral_poly uses."""

    @staticmethod
    def random_complex(rng, p):
        """A filtered complex that splits into pairs x -> y and free generators, hidden by a random change of basis
        that keeps degree and filtration. A pair whose filtration levels differ by s lives on the pages 1 to s (none
        when s = 0), and a free generator on every page, which gives the expected polynomial."""
        from legendrian_links.algebra import DEGREE_VAR as q, FILTRATION_VAR as f, PAGE_VAR as r
        gens, diff, pages = [], {}, []

        def new(degree, level):
            g = sympy.Symbol(f"g{len(gens)}")
            gens.append((g, degree, level))
            diff[g] = {}
            return g

        for _ in range(rng.randint(0, 5)):
            degree, lx = rng.randint(0, 3), rng.randint(1, 4)
            ly = rng.randint(1, lx)
            x, y = new(degree, lx), new(degree - 1, ly)
            diff[x] = {y: rng.randint(1, p - 1)}
            pages.append((degree, lx, lx - ly))
            pages.append((degree - 1, ly, lx - ly))
        for _ in range(rng.randint(0, 4)):
            degree, level = rng.randint(-1, 3), rng.randint(1, 4)
            new(degree, level)
            pages.append((degree, level, None))
        if not gens:
            new(0, 1)
            pages.append((0, 1, None))
        degrees = {g: d for g, d, _ in gens}
        levels = {g: lev for g, _, lev in gens}
        for _ in range(rng.randint(0, 12)):
            a, b = rng.sample(sorted(degrees, key=str), 2) if len(gens) > 1 else (None, None)
            if a is None or degrees[a] != degrees[b] or levels[b] > levels[a]:
                continue
            c = rng.randint(1, p - 1)
            # New basis a' = a + c b: d(a') = d(a) + c d(b), and the b coordinate of every vector drops by c times
            # its a coordinate.
            column = dict(diff[a])
            for t, v in diff[b].items():
                column[t] = (column.get(t, 0) + c * v) % p
            diff[a] = {t: v for t, v in column.items() if v}
            for g in diff:
                if a in diff[g]:
                    diff[g][b] = (diff[g].get(b, 0) - c * diff[g][a]) % p
                    if not diff[g][b]:
                        del diff[g][b]
        top = max(levels.values())
        expected = sympy.Add(*[q ** degree * f ** level * r ** k
                               for degree, level, s in pages for k in range(top) if s is None or k < s])
        return degrees, levels, diff, expected

    def test_random_complexes(self):
        import random

        from legendrian_links.algebra.complexes import sparse_spectral_poincare_poly
        for p in (2, 3, 5):
            rng = random.Random(p)
            for _ in range(150):
                degrees, levels, diff, expected = self.random_complex(rng, p)
                result = sparse_spectral_poincare_poly(degrees, levels, diff, coeff_mod=p)
                self.assertEqual(sympy.expand(result - expected), 0, (p, diff))

    def test_last_page_is_homology(self):
        """On m(5_2) the RSFT DGA's last page, summed over the filtration, is the linearized homology. The old dense
        spectral sequence code stopped with an error on this link."""
        import legendrian_links as ll
        from legendrian_links.algebra import FILTRATION_VAR as f, PAGE_VAR as r
        from legendrian_links.data import LINKS
        data = LINKS['m5_2_1']
        pd = ll.PlatDiagram(n_strands=data['n_strands'], front_crossings=data['front_crossings'], spec_poly=True)
        pd.set_rsft(lazy_bilin=True)
        dga = pd.rsft_dga
        top = max(dga.filtration_levels.values())
        self.assertGreater(dga.n_augs, 0)
        for aug in dga.augmentations:
            spectral = sympy.expand(dga.bilin_spectral_poly(aug, aug))
            last = sympy.expand(spectral.coeff(r, top - 1).subs(f, 1))
            self.assertEqual(sympy.expand(last - dga.bilin_poincare_poly(aug, aug)), 0)


class TestMatrixKernel(unittest.TestCase):
    """Matrix.kernel over Q and mod p, including non-unit pivots over Q and rows with more than one nonzero entry."""

    def test_small(self):
        m = algebra.Matrix([[1, 1]], coeff_mod=2)
        self.assertEqual([list(map(int, v)) for v in m.kernel()], [[1, 1]])
        m = algebra.Matrix([[2, 1]], coeff_mod=0)
        self.assertEqual([list(v) for v in m.kernel()], [[sympy.Rational(-1, 2), 1]])
        self.assertEqual(linear.num_inverse(np.int64(2), 3), 2)

    def test_random(self):
        rng = np.random.default_rng(0)
        for p in (0, 2, 3, 5):
            for _ in range(200):
                n_rows, n_cols = (int(x) for x in rng.integers(1, 6, 2))
                low = -2 if p == 0 else 0
                values = rng.integers(low, max(p, 3), (n_rows, n_cols)) * (rng.random((n_rows, n_cols)) < 0.6)
                m = algebra.Matrix(values.tolist(), coeff_mod=p)
                kernel = m.kernel()
                self.assertEqual(len(kernel), m.rank_ker(), (p, values))
                for v in kernel:
                    image = [sum(int(values[i, j]) * v[j] for j in range(n_cols)) for i in range(n_rows)]
                    self.assertTrue(all((x % p if p else x) == 0 for x in image), (p, values, v))


class TestQRSDecomposition(unittest.TestCase):
    """MatrixChainComplex.set_qrs_decomposition on complexes C_2 -> C_1 -> C_0 where both differentials are nonzero,
    so the image of d_2 has to be split off before d_1 is reduced."""

    def check(self, ranks, differentials, p):
        cx = algebra.MatrixChainComplex(
            ranks=ranks, differentials={k: algebra.Matrix(v, coeff_mod=p) for k, v in differentials.items()},
            coeff_mod=p)
        cx.set_qrs_decomposition()
        for n, dec in cx.qrs_decomposition.items():
            m = cx.differentials[n].values.astype(object)
            r = 0
            if n + 1 in cx.qrs_decomposition:
                m = m.dot(cx.qrs_decomposition[n + 1]['ref_q'].values.astype(object))
                r = cx.rank_im(n + 1)
            b = cx.rank_homology(n)
            s = dec['s'].values
            self.assertEqual(dec['ref'].values.shape, m.shape)
            # The first b rows of S are cycles that, with the image of d_{n+1} (the first r basis vectors after
            # Q_{n+1}), span a space of dimension b + r: they represent the homology.
            for v in s[:b]:
                self.assertTrue(all((x % p if p else x) == 0 for x in m.dot(v.astype(object))), (n, v))
            span = [list(v) for v in s[:b]] + [list(np.eye(s.shape[1])[i]) for i in range(r)]
            if span:
                self.assertEqual(np.linalg.matrix_rank(np.array(span, dtype=float)), b + r, n)
        return cx

    def test_three_term(self):
        ranks = {2: 1, 1: 3, 0: 1}
        cx = self.check(ranks, {2: [[1], [0], [0]], 1: [[0, 0, 1]]}, 2)
        self.assertEqual([cx.rank_homology(k) for k in (0, 1, 2)], [0, 1, 0])
        self.check(ranks, {2: [[0], [1], [1]], 1: [[1, 1, 1]]}, 2)
        cx = self.check(ranks, {2: [[0], [1], [-1]], 1: [[2, 1, 1]]}, 0)
        self.assertEqual([cx.rank_homology(k) for k in (0, 1, 2)], [0, 1, 0])
        self.check({2: 2, 1: 3, 0: 2}, {2: [[1, 0], [0, 1], [0, 0]], 1: [[0, 0, 1], [0, 0, 2]]}, 3)
