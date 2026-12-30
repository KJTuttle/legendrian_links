"""The reasons for 'different' on /moves that come from augmentations over F_2: whether a knot has any, and the
augmentation categories Aug_+.

Legendrian isotopic knots have equivalent categories Aug_+ (Ng, Rutherford, Shende, Sivek and Zaslow,
arXiv:1502.04939v3, Theorem 4.20). The numbers of classes below come from this package. TestBySecondMethod checks three
of the pairs without the module aug_category."""
import json
import random
import unittest
from collections import Counter
from functools import cache
from unittest import mock

import pytest

import legendrian_links as ll
import test_moves_pages
from legendrian_links import aug_sweep
from legendrian_links.algebra import aug_category
from legendrian_links.algebra.aug_category import TooManyElements
from legendrian_links.algebra.bilinearized import all_poincare_polys
from legendrian_links.aug_invariants import Distinction
from legendrian_links.grid_equivalence import Comparison, Reason
from legendrian_links.utils import SweepLimitError
from legendrian_links.web import moves
from legendrian_links.web.arguments import LINK_NAMES
from legendrian_links.web.moves import MovesResult, differing_augmentations, plain_knot, search_moves, tb_and_rot
from test_homotopy import M9_45_2, legendrian_mirror
from test_moves_pages import DIFFERENT, NO_LINK_PAIR, P, Q, X, Y, request, reversed_front

FLIP = '&orientation_flips=true'
UNDECIDED = Comparison('undecided', Reason.NO_LINK)
BOTH = (False, True)


def text_of(n_strands, crossings):
    return f"n_strands={n_strands}&crossings={','.join(map(str, crossings))}"


def mirror(name):
    req = request(name)
    return text_of(*legendrian_mirror((req.n_strands, req.crossings)))


def twists(k):
    """The plat with 4 strands and k crossings 1."""
    return text_of(4, [1] * k)


KNOT, MIRROR = text_of(*M9_45_2), text_of(*legendrian_mirror(M9_45_2))
# Chekanov's two knots of type m(5_2)
CHEKANOV = ('n_strands=6&crossings=1,2,0,2,0,1,3,4,2,3,3,1', 'n_strands=4&crossings=1,2,0,2,0,1,1,0,2,2,1')
# (first, second, how many classes of each have the value that differs)
BY_CATEGORY = [(KNOT, MIRROR, '0', '2'), ('K13n3158', mirror('K13n3158'), '1', '0'),
               ('K14n2601', mirror('K14n2601'), '1', '0'), ('K14n15581', mirror('K14n15581'), '1', '0'),
               ('K14n21563', mirror('K14n21563'), '0', '1'), (*CHEKANOV, '1', '0'), ('unknot', 'K14n15581', '0', '1'),
               ('K9_46', 'K13n3523', '0', '1')]
# With 10 augmentations and with none. Both have tb -1, rot 0 and the same Alexander polynomial
SOME, NONE = 'n_strands=6&crossings=1,0,0,2,0,3,3,1,1,3', 'n_strands=6&crossings=3,0,0,1,3,1,2,2,1,3'
NO_AUGMENTATIONS = ('m10_132_v', 'm10_132_nv')
# A knot with 640 augmentations and 51,579 terms in its LCH differential
MANY_TERMS = ('n_strands=8&crossings='
              '1,0,2,1,5,4,1,0,6,5,2,1,1,0,5,2,6,4,5,3,1,4,2,1,3,5,3,1,1,1,0,2,1,1,2,0,1,1,0,2,5,6,4,5,5,1,4,6,'
              '5,5,6,4,1,5,0,2,1,1,0,2,1,1,0,2,1,5,6,4,5,3,4,2,3,1,0,5,2,1,4,6,5,3,2,4,5,3,4,6,5,3,4,2,3,3,2,4,'
              '3,5,4,6,5')


def moves_client():
    return test_moves_pages.APP.test_client()


def spy(target, name):
    """The function with this name, watched but not changed."""
    return mock.patch.object(target, name, autospec=True, side_effect=getattr(target, name))


def has_rot_0(name):
    """Whether this is a knot in R^3 with rotation number 0."""
    req = request(name)
    if req.strands_per_handle:
        return False
    pd = ll.PlatDiagram(req.n_strands, req.crossings, lazy_disks=True, lazy_lch=True, lazy_rsft=True)
    return len(pd.knots) == 1 and tb_and_rot(pd)[1] == 0


def without_search():
    """Run with a search that finds nothing, for what comes before it."""
    return mock.patch.object(moves, 'compare_legendrian_knots', return_value=UNDECIDED)


def find(a, b, orientations=BOTH):
    return differing_augmentations(request(a), request(b), orientations)


class TestDifferent(unittest.TestCase):

    def check(self, a, b, reason, *values):
        """'different' for this reason, without a try, and the result comes back from JSON."""
        with mock.patch.object(moves, 'compare_legendrian_knots') as never:
            result = search_moves((request(a), request(b)))
        never.assert_not_called()
        self.assertEqual((result.answer, result.reason, result.values, result.tries, result.reversed, result.page),
                         ('different', reason, values, (), None, ''))
        self.assertEqual(MovesResult.from_data(json.loads(json.dumps(result.data())), ''), result)
        return result

    def test_by_the_category(self):
        for a, b, *values in BY_CATEGORY:
            with self.subTest(a=a, b=b):
                self.check(a, b, 'AUGMENTATION_CATEGORY', *values)
                self.check(b, a, 'AUGMENTATION_CATEGORY', *values[::-1])

    def test_options_do_not_matter(self):
        """aug_fill_na leaves out augmentations, and distinguishing_value refuses it."""
        for option in ('aug_fill_na=1', 'coeff_mod=3', 'orientation_flips=true'):
            with self.subTest(option=option):
                self.check(f'{KNOT}&{option}', MIRROR, 'AUGMENTATION_CATEGORY', '0', '2')
                self.check(MIRROR, f'{KNOT}&{option}', 'AUGMENTATION_CATEGORY', '2', '0')

    def test_by_having_augmentations(self):
        """No limit on the number of augmentations matters here."""
        for limit in (moves.MAX_AUGMENTATIONS, 1):
            with self.subTest(limit=limit), mock.patch.object(moves, 'MAX_AUGMENTATIONS', limit), \
                    mock.patch.object(moves, 'distinguishing_value') as never:
                result = self.check(SOME, NONE, 'AUGMENTATIONS', 'yes', 'no')
                self.check(NONE, SOME, 'AUGMENTATIONS', 'no', 'yes')
                never.assert_not_called()
        self.assertEqual((result.first, result.second), ((-1, 0), (-1, 0)))
        some, none = (plain_knot(request(text)) for text in (SOME, NONE))
        self.assertEqual([aug_sweep.plat_count(pd, 2) for pd in (some, none)], [10, 0])
        # A second method: a knot has a graded augmentation exactly when it has a graded normal ruling
        self.assertEqual([pd.ruling_polynomial(rho=0) for pd in (some, none)], [{0: 2, 2: 1}, {}])

    def test_pages(self):
        def page(a, b):
            with test_moves_pages.app_config(COMPUTE_TIMEOUT=0, COMPUTE_WAIT=600):
                response = moves_client().get(test_moves_pages.url('/moves', a, b))
            self.assertEqual(response.status_code, 200)
            return test_moves_pages.plain(response.get_data(as_text=True))

        smooth = 'This is about the Legendrian knots: the smooth knots can be the same.'
        for a, b, sentence in (
                (SOME, NONE, 'the first one has augmentations over Z/2, and the second one has none.'),
                (NONE, SOME, 'the first one has no augmentations over Z/2, and the second one has some.')):
            html = page(a, b)
            self.assertIn(f'{DIFFERENT} {sentence}', html)
            self.assertIn(smooth, html)
        for a, b, first, second in ((KNOT, MIRROR, 0, 2), (MIRROR, KNOT, 2, 0)):
            html = page(a, b)
            self.assertIn(f'{DIFFERENT} their augmentation categories Aug<sub>+</sub> over Z/2 differ.', html)
            self.assertIn(f'the first knot has {first} of these classes, and the second one has {second}.', html)
            self.assertIn('docs/code_explanation/augmentation_category.md#telling-two-knots-apart"', html)
            self.assertIn(smooth, html)
            for text in (test_moves_pages.SAME, test_moves_pages.UNDECIDED, '/steps?', 'python-code'):
                self.assertNotIn(text, html)


class TestNotDifferent(unittest.TestCase):

    def test_undecided_as_before(self):
        """Different numbers of augmentations show nothing: P has 20 and Q has 80. The last two knots have none. The
        search between NO_LINK_PAIR is in tests/test_alexander_web.py."""
        for a, b, compared in ((P, Q, True), (*NO_LINK_PAIR, True), (*NO_AUGMENTATIONS, False)):
            with self.subTest(a=a, b=b):
                with spy(moves, 'distinguishing_value') as compare:
                    self.assertIsNone(find(a, b))
                self.assertEqual(compare.called, compared)
        self.assertEqual([aug_sweep.plat_count(plain_knot(request(text)), 2) for text in (P, Q)], [20, 80])
        self.undecided(P, Q)

    @pytest.mark.slow
    def test_undecided_without_augmentations(self):
        self.undecided(*NO_AUGMENTATIONS)

    def undecided(self, a, b):
        result = test_moves_pages.search(a, b)
        self.assertEqual((result.answer, result.reason, result.values), ('undecided', 'SYMMETRY_NOT_STATED', ()))

    def test_other_rotation_numbers(self):
        """X and Y have |rot| = 1, and the test by augmentations is left out."""
        with mock.patch.object(aug_sweep, 'plat_count') as count, \
                mock.patch.object(moves, 'distinguishing_value') as compare:
            result = search_moves((request(X), request(Y)))
            count.assert_not_called()
            compare.assert_not_called()
        self.assertEqual((abs(result.first[1]), abs(result.second[1])), (1, 1))
        self.assertEqual((result.answer, result.reason), ('undecided', 'SYMMETRY_NOT_STATED'))

    def test_same_as_before(self):
        for name in ('m8_21', '4_1'):
            for pair in ((name, mirror(name)), (mirror(name), name)):
                with self.subTest(pair=pair):
                    self.assertEqual(search_moves((request(pair[0]), request(pair[1]))).answer, 'same')

    def test_earlier_reasons_come_first(self):
        with mock.patch.object(moves, 'differing_augmentations') as never:
            for a, b, reason in (('m3_1', '4_1', 'CLASSICAL_INVARIANTS'), ('4_1', 'm6_1_2', 'ALEXANDER_POLYNOMIAL')):
                result = search_moves((request(a), request(b)))
                self.assertEqual((result.answer, result.reason), ('different', reason))
            never.assert_not_called()

    def test_diagrams_of_one_knot(self):
        """No difference between two diagrams of one Legendrian knot, with random orientations. K13n3158, with 448
        augmentations or more, is left out because it is slow."""
        rng = random.Random(6)
        names = [name for name in sorted(LINK_NAMES) if name != 'K13n3158' and has_rot_0(name)]
        compared: Counter[str] = Counter()
        with spy(moves, 'distinguishing_value') as compare:
            for _ in range(24):
                name = rng.choice(names)
                a, b = (test_moves_pages.TestBySecondMethod.variant(rng, name) + rng.choice(['', FLIP])
                        for _ in range(2))
                with self.subTest(a=a, b=b):
                    called = compare.call_count
                    self.assertIsNone(find(a, b))
                    compared[name] += compare.call_count > called
        # distinguishing_value was called for enough pairs, of several knots, and gave None each time
        self.assertGreaterEqual((compared.total(), len(+compared)), (12, 8))


class TestOrientations(unittest.TestCase):
    """The answer is 'different' only if both orientations of the second knot are told apart from the first knot."""

    def search_with(self, function, effects):
        """The answer for two diagrams of one trefoil, with these results in the place of the function."""
        target = aug_sweep if function == 'plat_count' else moves
        with mock.patch.object(target, function, side_effect=effects):
            return search_moves((request('m3_1'), request(reversed_front('m3_1'))))

    def test_one_orientation_is_not_enough(self):
        def difference(*counts):
            return Distinction('dimensions', None, counts)

        limits = (TooManyElements('a test'), SweepLimitError('a test', 'max_terms'))
        for other in (None, *limits):
            for effects in ([difference(1, 0), other], [other, difference(1, 0)]):
                with self.subTest(effects=effects):
                    self.assertEqual(self.search_with('distinguishing_value', effects).answer, 'same')
        # The values are those of the second knot as drawn
        result = self.search_with('distinguishing_value', [difference(1, 0), difference(3, 2)])
        self.assertEqual((result.answer, result.values), ('different', ('1', '0')))

    def test_having_augmentations_in_one_orientation(self):
        """Not a case that a knot can give: the counts of the first and of the second knot, for each orientation."""
        for counts in ([5, 0, 5, 5], [5, 5, 5, 0], [5, 0, 0, 0]):
            with self.subTest(counts=counts):
                self.assertEqual(self.search_with('plat_count', counts).answer, 'same')
        self.assertEqual(self.search_with('plat_count', [5, 0, 5, 0]).values, ('yes', 'no'))

    def test_only_the_given_orientations(self):
        with spy(moves, 'distinguishing_value') as compare:
            for orientations in ((False,), (True,), BOTH):
                compare.reset_mock()
                self.assertEqual(find(KNOT, MIRROR, orientations).values, ('0', '2'))
                self.assertEqual(compare.call_count, len(orientations))


class TestLimits(unittest.TestCase):

    def test_many_twists(self):
        """From 1,000 augmentations on no DGA is built, and for more than 50 classes no dimension is computed."""
        for k, n_augmentations, built, dimensions in ((5, 21, True, True), (7, 85, True, False), (9, 341, True, False),
                                                      (11, 1365, False, False),
                                                      (99, (2 ** 100 - 1) // 3, False, False)):
            pair = request(twists(k)), request(reversed_front(twists(k)))
            self.assertEqual(aug_sweep.plat_count(plain_knot(pair[0]), 2), n_augmentations)
            with self.subTest(k=k), spy(ll.PlatDiagram, 'set_lch') as set_lch, \
                    spy(aug_category, 'hom_dimension_table') as table:
                self.assertEqual(search_moves(pair).answer, 'same')
                self.assertEqual((set_lch.called, table.called), (built, dimensions))

    def test_most_crossings_of_the_web_app(self):
        with mock.patch.object(ll.PlatDiagram, 'set_lch', side_effect=AssertionError('a DGA was built')):
            self.assertIsNone(find(twists(499), reversed_front(twists(499))))
        self.assertEqual(aug_sweep.plat_count(plain_knot(request(twists(499))), 2), (2 ** 500 - 1) // 3)

    def test_many_terms(self):
        self.assertEqual((moves.MAX_LCH_TERMS, aug_sweep.plat_count(plain_knot(request(MANY_TERMS)), 2)), (10_000, 640))
        with spy(ll.PlatDiagram, 'set_lch') as set_lch, mock.patch.object(moves, 'distinguishing_value') as never:
            self.assertIsNone(find(MANY_TERMS, MANY_TERMS))
            set_lch.assert_called_once()
            never.assert_not_called()

    def test_each_limit(self):
        """Over a limit the first pair of BY_CATEGORY is undecided, without an error on the page. Each knot has 20
        augmentations and 5 classes, and at these numbers the pair is still 'different'."""
        pair = request(KNOT), request(MIRROR)
        for name, limit in (('MAX_COUNT_MATRICES', 1), ('MAX_AUGMENTATIONS', 19), ('MAX_LCH_TERMS', 20),
                            ('MAX_CLASSES', 4)):
            with self.subTest(name=name), mock.patch.object(moves, name, limit), without_search(), \
                    test_moves_pages.app_config(COMPUTE_TIMEOUT=0, COMPUTE_WAIT=600):
                result = search_moves(pair)
                self.assertEqual((result.answer, result.reason, result.values), ('undecided', 'NO_LINK', ()))
                response = moves_client().get(test_moves_pages.url('/moves', KNOT, MIRROR))
                self.assertEqual(response.status_code, 200)
                self.assertIn(test_moves_pages.UNDECIDED, test_moves_pages.plain(response.get_data(as_text=True)))
        for name, limit in (('MAX_AUGMENTATIONS', 20), ('MAX_CLASSES', 5)):
            with self.subTest(name=name), mock.patch.object(moves, name, limit):
                self.assertEqual(search_moves(pair).answer, 'different')

    def test_large_rank_profile(self):
        """The products are compared only when the dimensions agree, so here for two diagrams of one knot."""
        first, second = (plain_knot(request(text)) for text in ('m3_1', reversed_front('m3_1')))
        with mock.patch.object(aug_category, 'MAX_ENUMERATION', 3):
            with self.assertRaises(TooManyElements):
                moves.augmentation_difference(first, second)
            self.assertIsNone(find('m3_1', reversed_front('m3_1')))
            self.assertEqual(search_moves((request('m3_1'), request(reversed_front('m3_1')))).answer, 'same')

    def test_other_errors_are_not_hidden(self):
        with mock.patch.object(moves, 'distinguishing_value', side_effect=ValueError('a mistake')), \
                self.assertRaisesRegex(ValueError, 'a mistake'):
            find(KNOT, MIRROR)


@cache
def rows_and_columns(text):
    """For the table of the bilinearized polynomials P(e_i, e_j) over F_2 of the LCH DGA: how often each pair of P(e_i,
    e_i) and the multiset of the row i occurs, and the same with the columns."""
    pd = plain_knot(request(text))
    pd.set_lch(coeff_mod=2, lazy_bilin=True)
    polys, failures = all_poincare_polys(pd.lch_dga)
    assert not failures
    n = len(pd.lch_dga.augmentations)
    return tuple(Counter((polys[i, i], frozenset(Counter(polys[pair(i, j)] for j in range(n)).items()))
                         for i in range(n)) for pair in (lambda i, j: (i, j), lambda i, j: (j, i)))


class TestBySecondMethod(unittest.TestCase):
    """Without aug_category. The words of the DGA of the Legendrian mirror are those of the knot, reversed."""

    def test_rows_and_columns(self):
        for a, b in ((KNOT, MIRROR), ('K14n15581', mirror('K14n15581')), ('K14n21563', mirror('K14n21563'))):
            with self.subTest(a=a):
                rows, columns = rows_and_columns(a)
                self.assertNotEqual(rows, columns)
                self.assertEqual(rows_and_columns(b), (columns, rows))
        for name in ('m8_21', 'K9_46', '4_1', 'm3_1'):
            with self.subTest(name=name):
                rows, columns = rows_and_columns(name)
                self.assertEqual(rows, columns)




if __name__ == '__main__':
    unittest.main()
