"""The examples in docs/code_explanation.md and docs/trefoil_walkthrough.md run as doctests, so the docs stay in step
with the code."""
import doctest
import os
import unittest

DOCS = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'docs')


class TestDocExamples(unittest.TestCase):
    def test_examples(self):
        for name in ('code_explanation.md', 'trefoil_walkthrough.md'):
            with self.subTest(doc=name):
                result = doctest.testfile(os.path.join(DOCS, name), module_relative=False,
                                          optionflags=doctest.NORMALIZE_WHITESPACE)
                self.assertGreater(result.attempted, 0)
                self.assertEqual(result.failed, 0)


if __name__ == "__main__":
    unittest.main()
