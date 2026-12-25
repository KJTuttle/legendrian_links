import itertools
import os
import random
import signal
import subprocess
import sys
import time
import unittest
from contextlib import contextmanager
from unittest import mock

import sympy

from helpers import comparable_list_of_dicts
from legendrian_links import polynomials


class TestZeroSet(unittest.TestCase):

    def setUp(self):
        self.a, self.b, self.c = sympy.symbols('a,b,c')
        self.symbols = [self.a, self.b, self.c]

    def test_is_linear(self):
        self.assertTrue(polynomials.is_linear(0))
        self.assertFalse(polynomials.is_linear(1 + self.a))
        self.assertTrue(polynomials.is_linear(self.a + self.b))
        self.assertFalse(polynomials.is_linear(1 + self.a + self.b))
        self.assertFalse(polynomials.is_linear(self.a * self.b))

    def test_is_affine(self):
        self.assertTrue(polynomials.is_affine(0))
        self.assertTrue(polynomials.is_affine(1 + self.a))
        self.assertTrue(polynomials.is_affine(self.a + self.b))
        self.assertTrue(polynomials.is_affine(1 + self.a + self.b))
        self.assertFalse(polynomials.is_affine(self.a * self.b))

    def test_poly_symbols(self):
        z = sympy.Poly(1 + self.a * self.b * self.c, *self.symbols)
        self.assertEqual(polynomials.poly_symbols(z), set(self.symbols))

        z = sympy.Poly(1, *self.symbols)
        self.assertEqual(polynomials.poly_symbols(z), set())

        z = sympy.Poly(1 + self.a * self.b, *self.symbols)
        self.assertEqual(polynomials.poly_symbols(z), {self.a, self.b})

    def test_expand_zero_set_from_unset(self):
        z = []
        output = polynomials.expand_zero_set_from_unset(z, 2)
        self.assertEqual(output, [])

        z = [{'a': polynomials.UNSET_VAR}]
        output = polynomials.expand_zero_set_from_unset(z, 2)
        self.assertEqual(comparable_list_of_dicts(output), comparable_list_of_dicts([{'a': 0}, {'a': 1}]))

        z = [{'a': 1}]
        output = polynomials.expand_zero_set_from_unset(z, 2)
        self.assertEqual(output, z)

        z = [{'a': 1, 'b': polynomials.UNSET_VAR}]
        output = polynomials.expand_zero_set_from_unset(z, 2)
        expected = [{'a': 1, 'b': 0}, {'a': 1, 'b': 1}]
        self.assertEqual(comparable_list_of_dicts(output), comparable_list_of_dicts(expected))

        z = [{self.a: 1, self.b: self.a}]
        output = polynomials.expand_zero_set_from_unset(z, 2)
        expected = [{self.a: 1, self.b: 1}]
        self.assertEqual(comparable_list_of_dicts(output), comparable_list_of_dicts(expected))

        z = [{self.a: 1, self.b: self.a, self.c: self.b}]
        output = polynomials.expand_zero_set_from_unset(z, 2)
        expected = [{self.a: 1, self.b: 1, self.c: 1}]
        self.assertEqual(comparable_list_of_dicts(output), comparable_list_of_dicts(expected))

        z = [{'a': 1, 'b': polynomials.UNSET_VAR}]
        output = polynomials.expand_zero_set_from_unset(z, modulus=2, fill_na=0)
        expected = [{'a': 1, 'b': 0}]
        self.assertEqual(comparable_list_of_dicts(output), comparable_list_of_dicts(expected))

        z = [{'a': 1, 'b': polynomials.UNSET_VAR}]
        output = polynomials.expand_zero_set_from_unset(z, modulus=2, fill_na=1)
        expected = [{'a': 1, 'b': 1}]
        self.assertEqual(comparable_list_of_dicts(output), comparable_list_of_dicts(expected))

        z = [{self.a: polynomials.UNSET_VAR, self.b: self.a, self.c: self.b}]
        output = polynomials.expand_zero_set_from_unset(z, modulus=2, fill_na=0)
        expected = [{self.a: 0, self.b: 0, self.c: 0}]
        self.assertEqual(comparable_list_of_dicts(output), comparable_list_of_dicts(expected))

    def test_non_zero_const(self):
        polys = [1]
        output = polynomials.zero_set(polys=polys, symbols=self.symbols)
        self.assertEqual(len(output), 0)

        output = polynomials.zero_set(polys=polys, symbols=[])
        self.assertEqual(len(output), 0)

    def test_zero_const(self):
        polys = [0]
        output = polynomials.zero_set(polys=polys, symbols=self.symbols, allow_unset=False)
        self.assertEqual(len(output), 8)
        output = polynomials.zero_set(polys=polys, symbols=self.symbols, allow_unset=True)
        self.assertEqual(len(output), 1)

        output = polynomials.zero_set(polys=polys, symbols=[])
        self.assertEqual(output, [{}])

    def test_quad(self):
        polys = [1 + self.a*self.b]
        expected_output = [{self.a: 1, self.b: 1}]
        results = polynomials.zero_set(polys=polys, symbols=[self.a, self.b], allow_unset=False)
        self.assertEqual(expected_output, results)

        expected_output = [{self.a: 1, self.b: 1, self.c: polynomials.UNSET_VAR}]
        results = polynomials.zero_set(polys=polys, symbols=self.symbols, allow_unset=True)
        self.assertEqual(comparable_list_of_dicts(expected_output), comparable_list_of_dicts(results))

    def test_deg_three(self):
        polys = [1 + self.a * self.b * self.c]
        expected_output = [{self.a: 1, self.b: 1, self.c: 1}]
        output = polynomials.zero_set(polys=polys, symbols=self.symbols, allow_unset=False)
        self.assertEqual(expected_output, output)

    def test_trefoil(self):
        polys = [1 + self.a + self.c + self.a * self.b * self.c]
        results = polynomials.zero_set(polys=polys, symbols=self.symbols, modulus=2)
        results = polynomials.expand_zero_set_from_unset(results, modulus=2)
        expected_results = [
            {self.a: 0, self.c: 1, self.b: 0},
            {self.a: 0, self.c: 1, self.b: 1},
            {self.a: 1, self.b: 0, self.c: 0},
            {self.a: 1, self.b: 1, self.c: 0},
            {self.a: 1, self.b: 1, self.c: 1}
        ]
        self.assertEqual(comparable_list_of_dicts(results), comparable_list_of_dicts(expected_results))

    def test_fivefold(self):
        d, e = sympy.symbols('d, e')
        polys = [1 + self.a + e + (self.a * self.b * self.c * d * e)]
        symbols = self.symbols + [d, e]
        results = polynomials.zero_set(polys=polys, symbols=symbols, modulus=2, allow_unset=False)
        results = polynomials.expand_zero_set_from_unset(results, modulus=2)
        self.assertEqual(len(results), 17)

    def test_fivefold_plus_linear(self):
        d, e = sympy.symbols('d, e')
        polys = [1 + self.a + e + (self.a * self.b * self.c * d * e), self.a]
        symbols = self.symbols + [d, e]
        results = polynomials.zero_set(polys=polys, symbols=symbols, modulus=2, allow_unset=False)
        results = polynomials.expand_zero_set_from_unset(results, modulus=2)
        self.assertEqual(len(results), 8)

        polys = [1 + self.a + e + (self.a * self.b * self.c * d * e), self.a + 1]
        results = polynomials.zero_set(polys=polys, symbols=symbols, modulus=2, allow_unset=False)
        results = polynomials.expand_zero_set_from_unset(results, modulus=2)
        self.assertEqual(len(results), 9)

        polys = [1 + self.a + e + (self.a * self.b * self.c * d * e), self.a + 1, e]
        results = polynomials.zero_set(polys=polys, symbols=symbols, modulus=2, allow_unset=False)
        results = polynomials.expand_zero_set_from_unset(results, modulus=2)
        self.assertEqual(len(results), 8)

        polys = [1 + self.a + e + (self.a * self.b * self.c * d * e), self.a + 1, e + 1]
        results = polynomials.zero_set(polys=polys, symbols=symbols, modulus=2, allow_unset=False)
        results = polynomials.expand_zero_set_from_unset(results, modulus=2)
        self.assertEqual(len(results), 1)

    def test_hopf_link(self):
        polys = [self.a * self.b]
        results = polynomials.zero_set(polys=polys, symbols=[self.a, self.b], modulus=2)
        results = polynomials.expand_zero_set_from_unset(results, modulus=2)
        expected_results = [
            {self.a: 1, self.b: 0},
            {self.a: 0, self.b: 0},
            {self.a: 0, self.b: 1}
        ]
        self.assertEqual(comparable_list_of_dicts(results), comparable_list_of_dicts(expected_results))


class TestGroebnerTimeoutEscape(unittest.TestCase):

    def test_zero_set_survives_an_alarm_after_the_body(self):
        """The Groebner time limit's alarm can arrive just after the body of timeout_ctx finishes, inside contextlib's
        __exit__, where timeout_ctx cannot catch it. zero_set used to stop with that TimeoutError; now the step
        counts as a Groebner timeout and the search goes on."""
        a, b, c = sympy.symbols('a,b,c')
        polys = [a * b + 1, b + c, a + b * c]
        expected = polynomials.zero_set(polys=polys, symbols=[a, b, c], modulus=2)

        @contextmanager
        def late_alarm(time):
            yield
            raise TimeoutError

        with mock.patch.object(polynomials, 'timeout_ctx', late_alarm):
            got = polynomials.zero_set(polys=polys, symbols=[a, b, c], modulus=2)
        self.assertEqual(comparable_list_of_dicts(got), comparable_list_of_dicts(expected))
        self.assertEqual(comparable_list_of_dicts(polynomials.expand_zero_set_from_unset(got, modulus=2)),
                         comparable_list_of_dicts([{a: 1, b: 1, c: 1}]))

    @unittest.skipUnless(hasattr(signal, 'SIGALRM'), 'needs SIGALRM')
    def test_alarm_of_the_caller_survives(self):
        """timeout_ctx puts back the caller's SIGALRM handler and the time left on its timer."""
        fired = []

        def handler(signum, frame):
            fired.append(signum)

        old_handler = signal.signal(signal.SIGALRM, handler)
        try:
            signal.setitimer(signal.ITIMER_REAL, 100)
            with polynomials.timeout_ctx(0.01):
                time.sleep(1)
            left, _ = signal.setitimer(signal.ITIMER_REAL, 0)
            self.assertTrue(90 < left < 100, left)
            self.assertIs(signal.getsignal(signal.SIGALRM), handler)
            # A timer that runs out inside the block fires after it, once
            signal.setitimer(signal.ITIMER_REAL, 0.01)
            with polynomials.timeout_ctx(10):
                time.sleep(0.05)
                self.assertEqual(fired, [])
            time.sleep(0.05)
            self.assertEqual(fired, [signal.SIGALRM])
        finally:
            signal.setitimer(signal.ITIMER_REAL, 0)
            signal.signal(signal.SIGALRM, old_handler)


class TestZeroSetBruteForce(unittest.TestCase):

    def test_constants(self):
        """A constant is a condition mod p, with and without variables."""
        x = sympy.Symbol('x')
        for symbols in ([], [x]):
            for constant, p in itertools.product((-3, -1, 0, 1, 2, 3, 6), (2, 3)):
                for value in (constant, sympy.Integer(constant)):
                    found = (polynomials.zero_set([value], symbols, p),
                             polynomials.batch_zero_set([value], symbols, p),
                             polynomials.filtered_zero_set([value], symbols, dict.fromkeys(symbols, 0), p))
                    for zeros in found:
                        self.assertEqual(len(zeros), constant % p == 0, (constant, p, symbols))

    def test_hash_seeds(self):
        """With aug_fill_na, each search keeps the same augmentations in processes with different hash seeds."""
        code = """if True:
            import legendrian_links as ll
            for n, crossings in ((6, [1, 0, 2, 3, 2, 2, 1]), (4, [1, 1, 1, 2, 2]), (6, [3, 1, 2, 2, 3, 1, 2])):
                pd = ll.PlatDiagram(n, crossings, aug_fill_na=1, lazy_lch=True)
                pd.set_lch(lazy_augs=True, lazy_bilin=True)
                for search in ({}, {'filtered': True}, {'batch_size': 1}, {'batch_size': 3}):
                    pd.lch_dga.set_augmentations(**search)
                    print([[(str(g), v) for g, v in aug.items()] for aug in pd.lch_dga.augmentations])"""
        processes = [subprocess.Popen(
            [sys.executable, '-c', code], stdout=subprocess.PIPE, stderr=subprocess.DEVNULL, text=True,
            env={**os.environ, 'PYTHONHASHSEED': seed, 'PYTHONPATH': os.pathsep.join(sys.path)})
            for seed in ('0', '1', '2', '5')]
        outputs = [process.communicate()[0] for process in processes]
        self.assertEqual(outputs[0].count('\n'), 12)
        self.assertEqual(outputs, outputs[:1] * 4)

    def test_random_systems(self):
        """zero_set, batch_zero_set and filtered_zero_set find exactly the points that a check of every point of
        (Z/p)^k finds, on 300 random systems of up to 3 polynomials in up to 4 variables over Z/2, Z/3 and Z/5, with
        random filtration levels 0, 1, 2. The systems include polynomials that are 0 mod p and repeated polynomials.
        Values come out in 0, ..., p - 1. filtered_zero_set used to stop with a SympifyError on 135 of them."""
        rng = random.Random(3)
        xs = sympy.symbols('x0:4')
        for trial in range(300):
            p = rng.choice([2, 3, 5])
            k = rng.randrange(1, 5)
            syms = list(xs[:k])
            polys = []
            for _ in range(rng.randrange(1, 4)):
                monomials = [sympy.Mul(*rng.sample(syms, rng.randrange(0, min(3, k) + 1)))
                             for _ in range(rng.randrange(1, 4))]
                polys.append(sympy.expand(sum(rng.randrange(1, p) * m for m in monomials)))
            expected = sorted(point for point in itertools.product(range(p), repeat=k)
                              if all(int(f.subs(dict(zip(syms, point, strict=True)))) % p == 0 for f in polys))
            levels = {x: rng.randrange(3) for x in syms}
            searches = {
                'zero_set': lambda: polynomials.zero_set(polys, syms, modulus=p),
                'batch_zero_set, batch_size=1':
                    lambda: polynomials.batch_zero_set(polys, syms, modulus=p, batch_size=1),
                'batch_zero_set, batch_size=2':
                    lambda: polynomials.batch_zero_set(polys, syms, modulus=p, batch_size=2),
                'filtered_zero_set': lambda: polynomials.filtered_zero_set(polys, syms, levels, modulus=p),
            }
            for name, search in searches.items():
                found = polynomials.expand_zero_set_from_unset(search(), modulus=p)
                self.assertEqual(sorted(tuple(z[x] for x in syms) for z in found), expected,
                                 f"{name}, trial {trial}: {polys} mod {p}")


if __name__ == '__main__':
    unittest.main()
