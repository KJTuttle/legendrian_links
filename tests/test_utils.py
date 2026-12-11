import unittest
import numpy as np
import sympy
from legendrian_links import utils


class TestUtils(unittest.TestCase):

    def test_num_inverse(self):
        self.assertEqual(sympy.Rational(1, 2), utils.num_inverse(2, 0))
        self.assertEqual(sympy.Rational(3, 2), utils.num_inverse(sympy.Rational(2, 3), 0))
        self.assertEqual(1, utils.num_inverse(1, 2))
        self.assertEqual(2, utils.num_inverse(3, 5))

    def test_prod(self):
        a, b, c = sympy.symbols('a b c', commutative=False)
        factors = [a, b, c]
        self.assertEqual(utils.prod(factors), a * b * c)
        self.assertNotEqual(utils.prod(factors), c * b * a)
        self.assertEqual(factors, [a, b, c], "prod must not modify its argument")
        self.assertEqual(utils.prod([]), 1)
        self.assertEqual(utils.prod([2, 3, 5]), 30)

    def test_one_hot(self):
        self.assertTrue(np.array_equal(utils.one_hot_array(1, 2), [0, 1]))
        self.assertTrue(np.array_equal(utils.one_hot_array(3, 5), [0, 0, 0, 1, 0]))


if __name__ == '__main__':
    unittest.main()
