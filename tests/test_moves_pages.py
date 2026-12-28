"""The search of the web app for moves between two knots (moves.py)."""
import json
import random
import unittest
from functools import cache
from unittest import mock

import pytest

from legendrian_links.grid_diagrams import jones_polynomial_plat
from legendrian_links.grid_equivalence import Comparison, Reason
from legendrian_links.grid_moves import exchange_moves
from legendrian_links.knot_diagrams import knot_grid
from legendrian_links.web import moves
from legendrian_links.web.app import request_from, side_args
from legendrian_links.web.arguments import LINK_NAMES, BadRequest
from legendrian_links.web.compute import build_plat
from legendrian_links.web.moves import MovesResult, search_moves, tb_and_rot, undecided_reason

# A knot of type 9_42 and its Legendrian mirror, which are different by Dynnikov and Shastin, arXiv:1810.06460v4,
# Proposition 7.1
P = 'n_strands=8&crossings=1,2,3,4,2,3,5,6,0,4,1,3,0,6,4,1,0,6,5,3,2,4,3,2,1'
Q = 'n_strands=8&crossings=1,2,3,4,5,6,4,5,6,2,5,3,6,0,5,2,6,5,4,6,5,4,3,2,1'
# Two knots of type 9_45, which are different by their Proposition 7.4
X = 'grid_x=2,8,9,3,5,4,6,7,1&grid_o=9,1,4,7,2,8,3,5,6'
Y = 'grid_x=5,8,9,4,6,1,7,2,3&grid_o=9,2,7,8,3,5,4,6,1'
UNKNOT = 'n_strands=4&crossings=0,1'    # rot = -1
TREFOIL = 'n_strands=4&crossings=1,1,1'


def reversed_front(name):
    return f'{name}&reverse_front=true'


def request(text):
    return request_from(side_args(text))


@cache
def search(a, b):
    """The answer about two sides as the tests give them."""
    return search_moves((request(a), request(b)))


def grid_of(knot):
    grid = knot_grid(knot)
    return grid.X, grid.O


class TestSearch(unittest.TestCase):

    def check(self, a, b, answer, reverse=None, reason='', tries=()):
        result = search(a, b)
        self.assertEqual((result.answer, result.reversed, result.reason), (answer, reverse, reason))
        self.assertEqual([(item.round, item.reversed) for item in result.tries], list(tries))
        for item in result.tries[:-1] if answer == 'same' else result.tries:
            self.assertEqual(item.answer, 'undecided')
        self.assertEqual(bool(result.page), answer == 'same')
        self.assertEqual(MovesResult.from_data(json.loads(json.dumps(result.data())), result.page), result)
        return result

    def test_same_as_drawn(self):
        for b in (reversed_front('m3_1'), 'grid_x=5,4,3,2,1&grid_o=2,1,5,4,3'):
            with self.subTest(b=b):
                self.check('m3_1', b, 'same', reverse=False, tries=[(1, False)])
        self.check('m3_1', f'{TREFOIL}&orientation_flips=true', 'same', reverse=False, tries=[(1, False)])

    def test_same_after_reversing(self):
        self.check('K14n8579', reversed_front('K14n8579'), 'same', reverse=True, tries=[(1, False), (1, True)])
        self.check('K12n768', reversed_front('K12n768'), 'same', reverse=True,
                   tries=[(1, False), (1, True), (2, False), (2, True)])

    def test_rotation_numbers_of_opposite_signs(self):
        """Only the orientation with the same rot is tried, and the answer is not 'different'."""
        result = self.check(UNKNOT, f'{UNKNOT}&orientation_flips=true', 'same', reverse=True, tries=[(1, True)])
        self.assertEqual((result.first, result.second), ((-2, -1), (-2, 1)))
        self.check(f'{UNKNOT}&orientation_flips=true', UNKNOT, 'same', reverse=True, tries=[(1, True)])
        self.check(UNKNOT, reversed_front(UNKNOT), 'same', reverse=False, tries=[(1, False)])

    def test_different_knots_are_never_the_same(self):
        both = [(number, reverse) for number in (1, 2, 3) for reverse in (False, True)]
        self.check(P, Q, 'undecided', reason='SYMMETRY_NOT_STATED', tries=both)
        self.check(X, Y, 'undecided', reason='SYMMETRY_NOT_STATED', tries=[(1, False), (2, False), (3, False)])
        self.check('m5_2_1', 'm3_1', 'undecided', reason='NO_LINK', tries=both)

    def test_different_by_the_classical_invariants(self):
        result = self.check('m3_1', '4_1', 'different')
        self.assertEqual((result.first, result.second), ((1, 0), (-3, 0)))

    @pytest.mark.slow
    def test_third_round(self):
        both = [(number, reverse) for number in (1, 2, 3) for reverse in (False, True)]
        self.check('K11n139', reversed_front('K11n139'), 'same', reverse=True, tries=both)

    @pytest.mark.slow
    def test_undecided_for_one_knot(self):
        """One Legendrian knot (the front turned around), and yet undecided: it does not mean different."""
        self.check('K14n22789', reversed_front('K14n22789'), 'undecided', reason='LIMIT_REACHED',
                   tries=[(number, reverse) for number in (1, 2, 3) for reverse in (False, True)])

    def test_reasons(self):
        none, limit, symmetry = Reason.NO_LINK, Reason.LIMIT_REACHED, Reason.SYMMETRY_NOT_STATED
        for reasons, expected in (([none] * 6, none), ([none, limit, none, none, none, none], limit),
                                  ([limit, none, none, none, symmetry, limit], symmetry),
                                  ([symmetry, none, none, none, none, none], symmetry)):
            answers = [Comparison('undecided', reason) for reason in reasons]
            with self.subTest(expected=expected), \
                    mock.patch.object(moves, 'compare_legendrian_knots', side_effect=answers) as compare:
                result = search_moves((request('m3_1'), request('m3_1')))
                self.assertEqual((result.answer, result.reason), ('undecided', expected.name))
                self.assertEqual(undecided_reason(reasons), expected)
                self.assertEqual([call.kwargs for call in compare.call_args_list],
                                 [{'find_steps': steps, 'max_grids': grids} for steps, grids in
                                  ((0, 20_000), (1, 20_000), (0, 100_000)) for _ in range(2)])

    def test_moves_that_do_not_pass_the_check(self):
        with (mock.patch.object(moves, 'check_certificate', return_value=False) as check,
              self.assertRaisesRegex(RuntimeError, 'did not pass the check')):
            search_moves((request('m3_1'), request('m3_1')))
        check.assert_called_once()

    def test_different_by_a_try_is_an_error(self):
        with (mock.patch.object(moves, 'compare_legendrian_knots',
                                return_value=Comparison('different', Reason.THEOREM_4_2)),
              self.assertRaisesRegex(RuntimeError, 'Unexpected answer')):
            search_moves((request('m3_1'), request('m3_1')))

    def test_only_knots_without_one_handles(self):
        for text in ('polyfillable', 'm3_1&n_copy=2', f'{UNKNOT}&num_strands_per_handle=2'):
            for pair in ((text, 'm3_1'), ('m3_1', text)):
                with self.subTest(pair=pair), self.assertRaisesRegex(BadRequest, 'for knots in R³'):
                    search(*pair)

    def test_key(self):
        def key(a, b, code='now'):
            return moves.pair_key(request(a), request(b), code)
        first = key('m3_1', '4_1')
        for a, b in (('m3_1&auto_dgas=lch', '4_1&rulings=true&coeff_mod=3'), ('m3_1&orientation_flips=false', '4_1')):
            self.assertEqual(key(a, b), first)
        others = [key('4_1', 'm3_1'), key('m3_1', 'm5_2_1'), key('m3_1', reversed_front('4_1')), key('m3_1', 'm3_1'),
                  key('m3_1', '4_1&orientation_flips=true'), key(TREFOIL, '4_1'), key('m3_1', '4_1', 'before')]
        self.assertEqual(len({first, *others}), len(others) + 1)


# Knots with the same tb and |rot| and different polynomials, and how many random pairs of their diagrams the fast test
# draws. The pair 4_1 and m6_1_2 takes seconds for each search
FAST_PAIRS = {('m3_1', 'm5_2_1'): 30, ('m3_1', 'm8_21'): 1, ('m5_2_1', 'm8_21'): 1, ('unknot', 'K9_46'): 30}
SLOW_PAIR = ('4_1', 'm6_1_2')


class TestBySecondMethod(unittest.TestCase):
    """Whenever the answer is 'same', the Jones and ruling polynomials agree. They do not depend on the orientation."""

    @staticmethod
    def polynomials(knot):
        return (jones_polynomial_plat(knot.n_strands, knot.front_crossings), knot.ruling_polynomial(rho=0),
                knot.ruling_polynomial(rho=1))

    @staticmethod
    def variant(rng, name):
        """The same Legendrian knot in another way: turned around, or as the plat of a grid after random exchanges."""
        if rng.random() < 0.3:
            return reversed_front(name)
        columns = grid_of(build_plat(request(f'{name}&lazy_disks=true')))
        for _ in range(rng.randrange(1, 6)):
            columns = rng.choice(exchange_moves(*columns) or [columns])
        return 'grid_x={}&grid_o={}'.format(*(','.join(map(str, line)) for line in columns))

    def check(self, a, b, one_knot):
        result = search(a, b)
        first, second = (build_plat(request(f'{text}&lazy_disks=true')) for text in (a, b))
        agree = self.polynomials(first) == self.polynomials(second)
        if one_knot:
            self.assertTrue(agree)
        else:
            self.assertEqual([abs(n) for n in tb_and_rot(first)], [abs(n) for n in tb_and_rot(second)])
            self.assertFalse(agree)
        if result.answer == 'same':
            self.assertTrue(agree)
        self.assertNotEqual(result.answer, 'different')
        return result.answer

    def test_pairs_of_one_knot(self):
        rng = random.Random(20)
        names = [name for name, entry in LINK_NAMES.items() if len(entry['front_crossings']) <= 15
                 and len(build_plat(request(f'{name}&lazy_disks=true')).knots) == 1]
        pairs = {(self.variant(rng, name), self.variant(rng, name)) for name in names for _ in range(5)}
        answers = []
        for a, b in sorted(pairs):
            with self.subTest(a=a, b=b):
                answers.append(self.check(a, b, one_knot=True))
        self.assertGreaterEqual(len(answers), 20)
        self.assertGreater(answers.count('same'), 10)

    def test_pairs_of_different_knots(self):
        rng = random.Random(21)
        pairs = {tuple(rng.sample([self.variant(rng, a), self.variant(rng, b)], 2))
                 for (a, b), number in FAST_PAIRS.items() for _ in range(number)}
        answers = []
        for a, b in sorted(pairs):
            with self.subTest(a=a, b=b):
                answers.append(self.check(a, b, one_knot=False))
        self.assertGreaterEqual(len(answers), 20)
        self.assertEqual(set(answers), {'undecided'})

    @pytest.mark.slow
    def test_slow_pair(self):
        self.assertEqual(self.check(*SLOW_PAIR, one_knot=False), 'undecided')


if __name__ == '__main__':
    unittest.main()
