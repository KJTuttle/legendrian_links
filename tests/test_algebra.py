import random
import unittest

import numpy as np
import sympy

import legendrian_links as ll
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

    @staticmethod
    def _random_square(rng, n, p):
        return [[int(rng.integers(-3, 4)) for _ in range(n)] for _ in range(n)]

    def test_det_matches_sympy(self):
        # Row swaps flip the sign, so include matrices that need them.
        self.assertEqual(algebra.Matrix([[0, 1], [1, 0]]).det(), -1)
        self.assertEqual(algebra.Matrix([[2, 1], [1, 1]]).det(), 1)
        self.assertEqual(algebra.Matrix([[1, 2], [3, 4]], coeff_mod=7).det(), 5)  # -2 mod 7
        rng = np.random.default_rng(0)
        for _ in range(200):
            n = int(rng.integers(1, 6))
            p = int(rng.choice([0, 2, 3, 5, 7]))
            values = self._random_square(rng, n, p)
            expected = int(sympy.Matrix(values).det())
            if p:
                expected %= p
            self.assertEqual(algebra.Matrix(values, coeff_mod=p).det(), expected, (values, p))

    def test_inverse(self):
        rng = np.random.default_rng(1)
        n_checked = 0
        for _ in range(200):
            n = int(rng.integers(1, 6))
            p = int(rng.choice([0, 2, 3, 5, 7]))
            values = self._random_square(rng, n, p)
            mat = algebra.Matrix(values, coeff_mod=p)
            if mat.det() == 0:
                with self.assertRaisesRegex(ValueError, "non-invertible"):
                    mat.get_inverse()
                continue
            n_checked += 1
            product = np.array(mat.get_inverse().values, dtype=object).dot(np.array(values, dtype=object))
            if p:
                product %= p
            self.assertTrue(all(product[i][j] == (i == j) for i in range(n) for j in range(n)), (values, p))
        self.assertGreater(n_checked, 50)

    def test_is_square(self):
        self.assertTrue(algebra.Matrix([[1, 2], [3, 4]]).is_square())
        self.assertFalse(algebra.Matrix([[1, 2, 3]]).is_square())
        self.assertTrue(algebra.Matrix(np.zeros((0, 0))).is_square())

    def test_bad_input(self):
        with self.assertRaisesRegex(ValueError, "unfriendly shape"):
            algebra.Matrix([1, 2, 3])
        with self.assertRaisesRegex(ValueError, "coeff_modulus"):
            algebra.Matrix([[1]], coeff_mod=2).multiply(algebra.Matrix([[1]], coeff_mod=3))
        with self.assertRaisesRegex(ValueError, "multiply matrix with"):
            algebra.Matrix([[1]]).multiply([[1]])

    def test_multiply_and_delete(self):
        a = algebra.Matrix([[1, 2], [3, 4]], coeff_mod=5)
        b = algebra.Matrix([[0, 1], [1, 0]], coeff_mod=5)
        self.assertTrue(np.array_equal((a * b).values, [[2, 1], [4, 3]]))
        self.assertTrue(np.array_equal(a * [1, 1], [3, 2]))  # (3, 7) mod 5
        self.assertTrue(np.array_equal(a.delete(rows=[0]).values, [[3, 4]]))
        self.assertTrue(np.array_equal(a.delete(cols=[1]).values, [[1], [3]]))
        self.assertEqual(repr(a), str(a.values))

    def test_no_rows(self):
        # A map to the zero space: everything is kernel.
        mat = algebra.Matrix(np.zeros((0, 3)))
        self.assertEqual(mat.rank_im(), 0)
        self.assertEqual(mat.rank_ker(), 3)
        mat.set_row_echelon()
        mat.set_red_row_echelon()
        self.assertIs(mat.ref, mat)

    def test_kernel_random(self):
        rng = np.random.default_rng(2)
        for _ in range(100):
            n_rows, n_cols = int(rng.integers(1, 5)), int(rng.integers(1, 6))
            p = int(rng.choice([0, 2, 3, 5]))
            values = [[int(rng.integers(-2, 3)) for _ in range(n_cols)] for _ in range(n_rows)]
            mat = algebra.Matrix(values, coeff_mod=p)
            ker = mat.kernel()
            self.assertEqual(len(ker), mat.rank_ker())
            self.assertEqual(mat.rank_im() + mat.rank_ker(), n_cols)
            for v in ker:
                image = np.array(values, dtype=object).dot(np.array(v, dtype=object))
                if p:
                    image = [int(x) % p for x in image]
                self.assertTrue(all(x == 0 for x in image), (values, p, v))
            if ker:
                rank = sympy.Matrix([list(v) for v in ker])
                if p:
                    rank = rank.applyfunc(lambda x: int(x) % p)
                    self.assertEqual(rank.rank(iszerofunc=lambda x: x % p == 0), len(ker))
                else:
                    self.assertEqual(rank.rank(), len(ker))

    def test_linear_map_kernel(self):
        x, y, z, a, b = sympy.symbols('x y z a b')
        # d x = a, d y = a, d z = b: the kernel is spanned by x - y.
        lin = linear.LinearMap(coeff_dict={x: a, y: a, z: b}, range_symbols=[a, b], coeff_mod=0)
        self.assertEqual(lin.rank_im(), 2)
        self.assertEqual(lin.rank_ker(), 1)
        (k,) = lin.kernel()
        self.assertEqual(sympy.expand(k * sympy.sign(k.coeff(x))), x - y)
        self.assertIs(lin.kernel(), lin.kernel())  # cached
        self.assertEqual(repr(lin), str(lin.coeff_dict))
        with self.assertRaisesRegex(ValueError, "len\\(array\\)=2"):
            lin.array_to_domain_expression(np.array([1, 0]))

class TestChainComplex(unittest.TestCase):
    """ChainComplex homology from the ranks of the matrices of d (Matrix.rank_im)."""

    def poly(self, gradings, differentials, coeff_mod):
        return algebra.ChainComplex(
            gradings=gradings,
            differentials={g: algebra.Differential(d, coeff_mod=coeff_mod) for g, d in differentials.items()},
            coeff_mod=coeff_mod).poincare_poly()

    def test_small(self):
        a, b, c = sympy.symbols('a b c')
        q = algebra.DEGREE_VAR
        self.assertEqual(self.poly({a: 0}, {a: 0}, 2), 1)
        self.assertEqual(self.poly({a: 1, b: 0}, {a: b, b: 0}, 0), 0)
        self.assertEqual(self.poly({a: 1, b: 0}, {a: 0, b: 0}, 0), 1 + q)
        # RP^2: d c = 2 b, d b = 0
        self.assertEqual(self.poly({c: 2, b: 1, a: 0}, {c: 2 * b, b: 0, a: 0}, 0), 1)
        self.assertTrue(poly_equal(self.poly({c: 2, b: 1, a: 0}, {c: 2 * b, b: 0, a: 0}, 2), 1 + q + q ** 2))
        # d a = b with an extra generator c of degree 1 and a cycle in degree 0
        self.assertEqual(self.poly({a: 1, c: 1, b: 0}, {a: b, c: 0, b: 0}, 0), q)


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

    def test_bilinearize_squared_letters(self):
        """sympy writes x*x as x**2; bilinearize reads it as the word x x, so each copy of x is the linear letter once,
        with e_1 on the letters to its left and e_2 on those to its right."""
        x, y = sympy.symbols('x y', commutative=False)
        e_1, e_2 = {x: 2, y: 3}, {x: 5, y: 7}
        d = linear.Differential(x * x * y + 4 * x**2, coeff_mod=0)
        self.assertEqual(
            sympy.expand(d.bilinearize(e_1, e_2).expression),
            # x x y: (x) e_2(x) e_2(y) + e_1(x) (x) e_2(y) + e_1(x) e_1(x) (y); 4 x x: 4 (x) e_2(x) + 4 e_1(x) (x)
            sympy.expand(35 * x + 14 * x + 4 * y + 20 * x + 8 * x))
        # A commuting coefficient is not a letter
        t = sympy.Symbol('t')
        self.assertEqual(sympy.expand(linear.Differential(t**2 * x * y, coeff_mod=0).bilinearize(e_1, e_2).expression),
                         sympy.expand(7 * t**2 * x + 2 * t**2 * y))
        with self.assertRaisesRegex(ValueError, "positive integers"):
            linear.word_factors(x**-1 * y)

    def test_fractions_mod_p(self):
        """A coefficient a/b is a b^-1 mod p, in the constant term and in the others, and is refused when p divides
        b."""
        x = sympy.Symbol('x', commutative=False)
        half = sympy.Rational(1, 2)
        for expression, expected in ((half, 3), (-half, 2), (half * x, 3 * x), (half + half * x, 3 + 3 * x),
                                     (sympy.Rational(5, 2), 0), (6.0, 1), (6.0 * x, x)):
            self.assertEqual(linear.Differential(expression, coeff_mod=5).expression, expected)
        for factor, message in ((sympy.Rational(3, 5), 'denominator 5 is not'), (0.5, 'not a rational number')):
            for expression in (factor, factor * x):
                with self.assertRaisesRegex(ValueError, message):
                    linear.Differential(expression, coeff_mod=5)


if __name__ == '__main__':
    unittest.main()


class TestSparseSpectralSequence(unittest.TestCase):
    """The sparse spectral sequence (algebra.complexes.SparseFilteredLayout), which DGA.bilin_spectral_poly uses."""

    @staticmethod
    def random_complex(rng, p):
        """A filtered complex over Z/p (or Q when p is 0) that splits into pairs x -> y and free generators, hidden by a
        random change of basis that keeps degree and filtration. A pair whose filtration levels differ by s lives on
        the pages 1 to s (none when s = 0), and a free generator on every page, which gives the expected polynomial."""
        from legendrian_links.algebra import DEGREE_VAR as q, FILTRATION_VAR as f, PAGE_VAR as r
        gens, diff, pages = [], {}, []

        def coefficient():
            """A nonzero coefficient: mod p, or an integer from -2 to 2 over Q (p = 0)."""
            return rng.randint(1, p - 1) if p else rng.choice([-2, -1, 1, 2])

        def reduce(v):
            return v % p if p else v

        def new(degree, level):
            g = sympy.Symbol(f"g{len(gens)}")
            gens.append((g, degree, level))
            diff[g] = {}
            return g

        for _ in range(rng.randint(0, 5)):
            degree, lx = rng.randint(0, 3), rng.randint(1, 4)
            ly = rng.randint(1, lx)
            x, y = new(degree, lx), new(degree - 1, ly)
            diff[x] = {y: coefficient()}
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
            c = coefficient()
            # New basis a' = a + c b: d(a') = d(a) + c d(b), and the b coordinate of every vector drops by c times
            # its a coordinate.
            column = dict(diff[a])
            for t, v in diff[b].items():
                column[t] = reduce(column.get(t, 0) + c * v)
            diff[a] = {t: v for t, v in column.items() if v}
            for g in diff:
                if a in diff[g]:
                    diff[g][b] = reduce(diff[g].get(b, 0) - c * diff[g][a])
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

    def test_levels_start_at_1(self):
        for levels in ({0: 1, 1: 0}, {0: 0, 1: -1}):
            with self.assertRaisesRegex(ValueError, 'at least 1'):
                algebra.complexes.SparseFilteredLayout({0: 1, 1: 0}, levels, 2)

    def test_terms_that_raise_the_level_are_dropped(self):
        """The associated spectral sequence uses only the terms of the differential that do not raise the level."""
        def poly(columns, levels):
            return algebra.complexes.SparseFilteredLayout({0: 1, 1: 0}, levels, 2).poincare_poly(columns)
        self.assertEqual(poly({0: {1: 1}}, {0: 1, 1: 2}), poly({}, {0: 1, 1: 2}))
        self.assertNotEqual(poly({0: {1: 1}}, {0: 2, 1: 1}), poly({}, {0: 2, 1: 1}))

    def test_trim_repeated_pages(self):
        p, q, r = algebra.FILTRATION_VAR, algebra.DEGREE_VAR, algebra.PAGE_VAR
        for polynomial, expected in (
            (2 * p * q * r + 2 * p * q, 2 * p * q),
            (p * q * (1 + r + r ** 2), p * q),
            ((p + p ** 2 / q) + p * r + p * r ** 2, p + p ** 2 / q + p * r),
            (p + p * q * r, p + p * q * r),                  # the last page differs from the one before it
            (p + p * q * r + p * r ** 2, p + p * q * r + p * r ** 2),
            (p * r + p * r ** 2, p * r),                     # an empty page is not equal to the one after it
            (sympy.Integer(0), 0),
        ):
            self.assertEqual(sympy.expand(algebra.trim_repeated_pages(polynomial) - expected), 0, polynomial)

    def test_last_pages_that_are_zero(self):
        """X, X, 0 is not X on every page, but it is X, X, 0, 0."""
        p, r = algebra.FILTRATION_VAR, algebra.PAGE_VAR
        key = algebra.pages_key
        self.assertEqual(len({key(p + p * r, 3), key(p + p * r, 4)}), 1)
        self.assertEqual(len({key(p, 1), key(p + p * r, 2), key(p + p * r + p * r ** 2, 3)}), 1)
        self.assertEqual(len({key(p, 1), key(p, 2), key(p + p * r, 3)}), 3)
        self.assertEqual((key(sympy.Integer(0), 1), key(sympy.Integer(0), 5)), ('0', '0'))

    def test_pages_of_two_diagrams_of_one_link(self):
        """The number of pages is the number of filtration levels, which here is 1 on one plat of an isotopy class and
        2 on another. The polynomials agree without the repeated last page."""
        polys = []
        for crossings in ([3], [1, 0, 2, 1, 3, 1, 0, 2, 1]):
            pd = ll.PlatDiagram(n_strands=6, front_crossings=crossings, spec_poly=True, lazy_rsft=False)
            polys.append(pd.rsft_dga.lin_poly_list)
        p, q, r = algebra.FILTRATION_VAR, algebra.DEGREE_VAR, algebra.PAGE_VAR
        self.assertEqual([[sympy.expand(f) for f in fs] for fs in polys],
                         [[2 * p * q], [2 * p * q * r + 2 * p * q]])
        self.assertEqual(*[[algebra.trim_repeated_pages(f) for f in fs] for fs in polys])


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


class TestExactArithmetic(unittest.TestCase):
    """Over Z and Q, and modulo large primes, no entry may be rounded, cut off or overflow."""

    @staticmethod
    def product(n, inner):
        """An n x n matrix of rank at most inner."""
        rng = random.Random(0)
        a = [[rng.randint(-1, 1) for _ in range(inner)] for _ in range(n)]
        b = [[rng.randint(-1, 1) for _ in range(n)] for _ in range(inner)]
        return [[sum(x * y for x, y in zip(row, column, strict=True)) for column in zip(*b, strict=True)]
                for row in a]

    def test_rank_with_large_entries_on_the_way(self):
        """The entries of the matrix are small, but those of its row reduction pass 2^63."""
        values = self.product(33, 31)
        self.assertLess(max(abs(x) for row in values for x in row), 20)
        self.assertEqual(algebra.Matrix(values, coeff_mod=0).rank_im(), 31)
        x = [sympy.Symbol(f'x{i}', commutative=False) for i in range(33)]
        y = [sympy.Symbol(f'y{i}', commutative=False) for i in range(33)]
        d = {x[j]: algebra.Differential(sum(values[i][j] * y[i] for i in range(33)), coeff_mod=0) for j in range(33)}
        d.update({s: algebra.Differential(0, coeff_mod=0) for s in y})
        chain = algebra.ChainComplex({**dict.fromkeys(x, 1), **dict.fromkeys(y, 0)}, d)
        self.assertTrue(poly_equal(chain.poincare_poly(), 2 * algebra.DEGREE_VAR + 2))

    def test_determinant(self):
        rng = random.Random(1)
        values = [[rng.randint(-9, 9) for _ in range(20)] for _ in range(20)]
        exact = sympy.Matrix(values).det()
        self.assertGreater(abs(exact), 2 ** 63)
        self.assertEqual(algebra.Matrix(values, coeff_mod=0).det(), exact)
        self.assertEqual(algebra.Matrix([[2 ** 40, 1], [1, 2 ** 40]], coeff_mod=0).det(), 2 ** 80 - 1)

    def test_large_prime(self):
        p = 2 ** 61 - 1
        matrix = algebra.Matrix([[p - 1, 2], [3, p - 5]], coeff_mod=p)
        self.assertEqual(matrix.det(), (5 - 6) % p)
        self.assertEqual(algebra.Matrix([[p - 1, 2], [1, p - 2]], coeff_mod=p).rank_im(), 1)

    def complex_with(self, kind, expression, **options):
        a, b, c = sympy.symbols('a b c', commutative=False)
        d = {a: expression(b, c), b: 0, c: 0}
        return kind({a: 1, b: 0, c: 0}, {g: algebra.Differential(x, coeff_mod=0) for g, x in d.items()}, **options)

    def test_fractions(self):
        """d(a) = b/2 is not 0: ChainComplex counts it, and SpectralSequence, which works over Z, refuses it."""
        def half(b, c):
            return b / 2
        self.assertEqual(self.complex_with(algebra.ChainComplex, half).poincare_poly(), 1)
        with self.assertRaisesRegex(ValueError, 'coefficient 1/2, which is not an integer'):
            self.complex_with(algebra.SpectralSequence, half, coeff_mod=0, filtration_levels=dict.fromkeys(
                sympy.symbols('a b c', commutative=False), 1))

    def test_terms_that_are_not_linear(self):
        for expression in (lambda b, c: b * c, lambda b, c: b + 1):
            with self.assertRaisesRegex(ValueError, 'not a multiple of a generator'):
                self.complex_with(algebra.SpectralSequence, expression, coeff_mod=0, filtration_levels=dict.fromkeys(
                    sympy.symbols('a b c', commutative=False), 1))


def _reduce_rows(vectors, p):
    """Row reduce a list of vectors (lists) over Z/p, or Q when p is 0; return the nonzero rows."""
    from fractions import Fraction
    rows = [[(x % p if p else Fraction(x)) for x in v] for v in vectors]
    out = []
    for v in rows:
        for pivot_col, row in out:
            if v[pivot_col]:
                f = (v[pivot_col] * pow(row[pivot_col], p - 2, p)) % p if p else v[pivot_col] / row[pivot_col]
                v = [(x - f * y) % p if p else x - f * y for x, y in zip(v, row, strict=True)]
        nonzero = [i for i, x in enumerate(v) if x]
        if nonzero:
            out.append((nonzero[0], v))
    return [row for _, row in out]


def _kernel(matrix, n_cols, p):
    """A basis of the kernel of a matrix (list of rows) over Z/p or Q, as vectors of length n_cols."""
    from fractions import Fraction
    vectors = []
    # Column j of the matrix together with the unit vector e_j; a column that reduces to zero gives a kernel vector.
    n_rows = len(matrix)
    aug = [[matrix[i][j] for i in range(n_rows)] + [1 if k == j else 0 for k in range(n_cols)] for j in range(n_cols)]
    reduced = []
    for v in aug:
        v = [(x % p if p else Fraction(x)) for x in v]
        for pivot_col, row in reduced:
            if v[pivot_col]:
                f = (v[pivot_col] * pow(row[pivot_col], p - 2, p)) % p if p else v[pivot_col] / row[pivot_col]
                v = [(x - f * y) % p if p else x - f * y for x, y in zip(v, row, strict=True)]
        lead = [i for i in range(n_rows) if v[i]]
        if lead:
            reduced.append((lead[0], v))
        else:
            vectors.append(v[n_rows:])
    return vectors


class TestSpectralRepresentatives(unittest.TestCase):
    """SparseFilteredLayout.representatives: as many chains as poincare_poly counts, each in Z^k_f, and independent
    modulo Z^{k-1}_{f-1} + B^{k-1}_f on its page, checked by dense linear algebra."""

    def check(self, degrees, levels, diff, p):
        from legendrian_links.algebra import DEGREE_VAR as q, FILTRATION_VAR as f, PAGE_VAR as r
        from legendrian_links.algebra.complexes import SparseFilteredLayout
        layout = SparseFilteredLayout(degrees, levels, coeff_mod=p)
        reps = layout.representatives(diff)
        counted = sympy.Add(*[len(v) * r ** k * f ** lev * q ** d for (k, lev, d), v in reps.items()])
        self.assertEqual(sympy.expand(counted - layout.poincare_poly(diff)), 0)
        by_degree = {}
        for g in sorted(degrees, key=str):
            by_degree.setdefault(degrees[g], []).append(g)

        def matrix(d, cols, rows):
            """Rows `rows` (degree d - 1) and columns `cols` (degree d) of the differential."""
            return [[diff.get(g, {}).get(h, 0) for g in cols] for h in rows]

        for (k, lev, d), chains in reps.items():
            page = k + 1
            gens, below, above = by_degree[d], by_degree.get(d - 1, []), by_degree.get(d + 1, [])
            for x in chains:
                self.assertTrue(all(levels[g] <= lev and degrees[g] == d for g in x), x)
                image = {}
                for g, c in x.items():
                    for h, v in diff.get(g, {}).items():
                        image[h] = image.get(h, 0) + c * v
                self.assertTrue(all(levels[h] <= lev - page for h, v in image.items() if (v % p if p else v)),
                                (x, image))
            # Z^{page-1}_{f-1}: chains of level <= f - 1 whose boundary has level <= f - page
            cols = [g for g in gens if levels[g] <= lev - 1]
            rows = [h for h in below if levels[h] > lev - page]
            z = [dict(zip(cols, v, strict=True)) for v in _kernel(matrix(d, cols, rows), len(cols), p)]
            # B^{page-1}_f: boundaries of chains of level <= f + page - 1 that have level <= f
            cols = [g for g in above if levels[g] <= lev + page - 1]
            high = [h for h in gens if levels[h] > lev]
            b = []
            for v in _kernel(matrix(d + 1, cols, high), len(cols), p):
                bd = {}
                for g, c in zip(cols, v, strict=True):
                    for h, w in diff.get(g, {}).items():
                        bd[h] = bd.get(h, 0) + c * w
                b.append(bd)
            denominator = [[vec.get(g, 0) for g in gens] for vec in z + b]
            vectors = [[x.get(g, 0) for g in gens] for x in chains]
            base = len(_reduce_rows(denominator, p))
            self.assertEqual(len(_reduce_rows(denominator + vectors, p)), base + len(chains), (k, lev, d))

    def test_random_complexes(self):
        import random
        for p in (0, 2, 3, 5):
            rng = random.Random(10 + p)
            for _ in range(150):
                degrees, levels, diff, _ = TestSparseSpectralSequence.random_complex(rng, p)
                self.check(degrees, levels, diff, p)

    def test_heart_sphere(self):
        w, x, y, z = sympy.symbols('w,x,y,z')
        degrees = {w: 2, x: 2, y: 1, z: 0}
        levels = {w: 4, x: 3, y: 2, z: 1}
        diff = {w: {y: 1}, x: {y: 1}}
        for p in (0, 2):
            self.check(degrees, levels, diff, p)
        specseq = algebra.SpectralSequence(
            gradings=degrees, filtration_levels=levels, coeff_mod=2,
            differentials={w: algebra.Differential(y, coeff_mod=2), x: algebra.Differential(y, coeff_mod=2),
                           y: algebra.Differential(0, coeff_mod=2), z: algebra.Differential(0, coeff_mod=2)})
        reps = specseq.representatives()
        # x kills y on page 1 (levels 3 and 2); w + x survives to the end in degree 2 at level 4.
        self.assertEqual(reps[(0, 2, 1)], [{y: 1}])
        self.assertNotIn((1, 2, 1), reps)
        self.assertEqual(reps[(3, 4, 2)], [{w: 1, x: 1}])

    def test_rsft_m5_2(self):
        """On m(5_2) the representatives of the RSFT DGA's spectral sequence match bilin_spectral_poly in number, and
        those on the last page are cycles of the bilinearized differential."""
        import legendrian_links as ll
        from legendrian_links.algebra import DEGREE_VAR as q, FILTRATION_VAR as f, PAGE_VAR as r
        from legendrian_links.data import LINKS
        data = LINKS['m5_2_1']
        pd = ll.PlatDiagram(n_strands=data['n_strands'], front_crossings=data['front_crossings'], spec_poly=True)
        pd.set_rsft(lazy_bilin=True)
        dga = pd.rsft_dga
        top = max(dga.filtration_levels.values())
        aug = dga.augmentations[0]
        reps = dga.bilin_spectral_representatives(aug, aug)
        counted = sympy.Add(*[len(v) * r ** k * f ** lev * q ** d for (k, lev, d), v in reps.items()])
        self.assertEqual(sympy.expand(counted - dga.bilin_spectral_poly(aug, aug)), 0)
        differential = dga.get_bilin_differential(aug, aug)
        for (k, _, _), chains in reps.items():
            if k != top - 1:
                continue
            for x in chains:
                image = sympy.expand(sum(c * differential[g].expression for g, c in x.items()))
                terms = sympy.sympify(image).as_coefficients_dict().items()
                self.assertTrue(all(int(c) % dga.coeff_mod == 0 if dga.coeff_mod else c == 0 for _, c in terms), x)
