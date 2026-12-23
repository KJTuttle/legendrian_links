"""Grids up to translation and their moves (grid_moves.py). The tests of the moves themselves are in
test_grid_equivalence.py."""
import doctest
import unittest

from legendrian_links import grid_moves


class TestDocstrings(unittest.TestCase):

    def test_docstring_examples(self):
        """doctest.testmod(grid_equivalence) skips these functions, as they are defined in another module."""
        result = doctest.testmod(grid_moves)
        self.assertGreater(result.attempted, 3)
        self.assertEqual(result.failed, 0)


if __name__ == '__main__':
    unittest.main()
