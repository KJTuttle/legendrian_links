"""The comparison of the transverse pushoffs of two knots in the web app: web/pushoff_pairs.py, the pages /transverse,
/transverse_steps and /export.transverse_steps, and the link on /compare.

G1 and G2 are the grids of the first pair of m(7_2) in the table of L. Ng, "Combinatorial knot contact homology and
transverse knots", arXiv:1010.0451v2, p. 31, with its numbers 0 and 5. A and B with orientation_flips=true have the
transverse knots of the first row of Table III of J. Birman and W. Menasco, arXiv:0802.1072v2, with sl = -1. The other
values come from transverse.compare_transverse_knots."""
import inspect
import unittest
from unittest import mock

import pytest

from legendrian_links.transverse import Braid, compare_transverse_knots, same_braid
from legendrian_links.web import pushoff_pairs
from legendrian_links.web.app import request_from, side_args
from legendrian_links.web.arguments import BadRequest
from legendrian_links.web.compute import MAX_ALEXANDER_GRID, MAX_PUSHOFF_GRID
from legendrian_links.web.moves import pair_key
from legendrian_links.web.pushoff_pairs import (
    N_COMPARISON_NUMBERS,
    PushoffComparison,
    compare_pushoffs,
    pushoff_pair_key,
    pushoff_side,
    steps_filename,
)

STAR = '&orientation_flips=true'
G1 = 'grid_x=6,4,9,8,1,7,3,2,5&grid_o=9,8,7,5,6,2,1,4,3'
G2 = 'grid_x=6,4,9,8,2,7,1,5,3&grid_o=9,8,7,5,6,3,4,2,1'
A = 'n_strands=8&crossings=1,1,3,4,2,3,1,5,3,1,1,5,4,6,5,3'
B = 'n_strands=8&crossings=1,1,1,5,6,4,5,3,4,2,3,5,1,3,1,5,4,6,5,3'
C = 'n_strands=8&crossings=5,3,5,1,6,4,3,5,2,4,3,5,1,4,6,2,3,6,5,4,2,4,4,3'
D = 'n_strands=10&crossings=5,7,5,3,1,6,7,4,3,8,5,2,4,6,8,3,5,1,4,8,7,6,6,5'
STABILIZED_TREFOIL = 'n_strands=4&crossings=0,1,1,1'
STABILIZED_UNKNOT = 'n_strands=4&crossings=0,1'
UNKNOT = 'n_strands=2&crossings='
CHEKANOV = ('n_strands=6&crossings=1,2,0,2,0,1,3,4,2,3,3,1', 'n_strands=4&crossings=1,2,0,2,0,1,1,0,2,2,1')
LEFT_OUT = 'K13n579', f'K13n4514{STAR}'
SIZE_41 = f"n_strands=4&crossings={','.join(['1'] * 39)}"
TWO_COMPONENTS = 'm3_1&n_copy=2'
ONE_HANDLE = 'n_strands=4&crossings=1,1,1&num_strands_per_handle=2'

NUMBERS = {'place': (3, 2, 1), 'numbers': (0, 5)}
# For each pair: sl of both sides, the verdict, the reason, and what it rests on
ANSWERS = {
    (G1, G2): ((1, 1), 'different', 'AUGMENTATION_NUMBER', NUMBERS),
    (G1, G2 + STAR): ((1, 1), 'different', 'AUGMENTATION_NUMBER', NUMBERS),
    (G1 + STAR, G2): ((1, 1), 'same', 'BRAID_MOVES', {}),
    (G1 + STAR, G2 + STAR): ((1, 1), 'same', 'CONJUGATE_BRAIDS', {}),
    # By hand: the second knot has tb = 0 and rot = -1 as drawn. It is a negative stabilization of the first one
    ('m3_1', STABILIZED_TREFOIL): ((1, 1), 'same', 'BRAID_MOVES', {}),
    ('m3_1', STABILIZED_TREFOIL + STAR): ((1, -1), 'different', 'SELF_LINKING', {}),
    ('m3_1', 'm5_2_1'): ((1, 1), 'different', 'ALEXANDER_POLYNOMIAL',
                         {'polynomials': ('1 - t + t^2', '2 - 3t + 2t^2')}),
    (A + STAR, B + STAR): ((-1, -1), 'different', 'NEGATIVE_FLYPE', {'flype': (3, -2, 2, -1)}),
    (A, B): ((-3, -3), 'undecided', 'NO_DIFFERENCE', {}),
    (C, D): ((-3, -3), 'different', 'KNOT_TYPES', {}),
    (STABILIZED_UNKNOT, UNKNOT): ((-1, -1), 'same', 'CONJUGATE_BRAIDS', {}),
}
# The shortened braids of G1 and G2, by the side and whether it is reversed
BRAIDS = {
    (G1, False): (4, [3, 3, 2, 1, 1, 2, 3, -2, -1]),
    (G2, False): (4, [3, 3, 1, 2, -1, 2, 3, -2, 1]),
    (G1, True): (5, [4, 1, 2, 1, 2, 3, -2, 3, 4, -3]),
    (G2, True): (5, [2, 3, 4, 1, 2, 2, 3, 4, 1, -2, -1, -3]),
}
PICKED, OTHER = 'with the orientation that the app picks', 'with the other orientation (orientation_flips=true)'
STEPS = {'CONJUGATE_BRAIDS', 'BRAID_MOVES', 'NEGATIVE_FLYPE'}


def requests(pair):
    """The checked requests of the two sides, as the page reads them."""
    first, second = (request_from(side_args(text)) for text in pair)
    return first, second


def braids_of(answer):
    return [(braid['n_strands'], braid['word']) for braid in answer.braids]


class TestComparison(unittest.TestCase):

    def check(self, pair, sl, verdict, reason, rests_on, left_out=0):
        answer = compare_pushoffs(requests(pair))
        self.assertEqual((answer.verdict, answer.reason, answer.left_out), (verdict, reason, left_out))
        self.assertEqual(tuple(braid['self_linking'] for braid in answer.braids), sl)
        given = {name: getattr(answer, name) for name in ('polynomials', 'place', 'numbers', 'flype')}
        self.assertEqual({name: value for name, value in given.items() if value is not None}, rests_on)
        self.assertEqual(bool(answer.page), reason in STEPS)
        self.assertEqual(PushoffComparison.from_data(answer.data(), answer.page), answer)
        return answer

    def test_answers(self):
        for pair, (sl, verdict, reason, rests_on) in ANSWERS.items():
            with self.subTest(pair=pair):
                self.check(pair, sl, verdict, reason, rests_on)

    def test_braids(self):
        for first, second in ((False, False), (False, True), (True, False), (True, True)):
            answer = compare_pushoffs(requests((G1 + STAR * first, G2 + STAR * second)))
            self.assertEqual(braids_of(answer), [BRAIDS[G1, first], BRAIDS[G2, second]])
        self.assertEqual(braids_of(compare_pushoffs(requests((STABILIZED_UNKNOT, UNKNOT)))), [(1, []), (1, [])])

    def test_chekanov(self):
        """The pushoffs of Chekanov's two knots are the same for all four choices of orientations."""
        first, second = CHEKANOV
        for pair in ((first, second), (first, second + STAR), (first + STAR, second), (first + STAR, second + STAR)):
            answer = compare_pushoffs(requests(pair))
            self.assertEqual([answer.verdict, *(braid['self_linking'] for braid in answer.braids)], ['same', 1, 1])

    def test_exchanged_sides(self):
        for pair, (sl, verdict, reason, rests_on) in ANSWERS.items():
            if pair in ((A, B), (A + STAR, B + STAR)):
                continue
            with self.subTest(pair=pair):
                exchanged = {name: value if name == 'place' else value[::-1] for name, value in rests_on.items()}
                self.check(pair[::-1], sl[::-1], verdict, reason, exchanged)

    def test_exchanged_flype(self):
        """Exchanging the sides exchanges u and w."""
        self.check((B + STAR, A + STAR), (-1, -1), 'different', 'NEGATIVE_FLYPE', {'flype': (2, -2, 3, -1)})

    def test_flype_and_its_braids(self):
        """The two braids of a negative flype are conjugate to the ones that its exponents name, in this order."""
        answer = compare_pushoffs(requests((A + STAR, B + STAR)))
        u, v, w, e = answer.flype
        for braid, (first, second) in zip(answer.braids, ((u, w), (w, u)), strict=True):
            word = [sign * k for k, power in ((1, first), (2, v), (1, second), (2, e))
                    for sign in [1 if power > 0 else -1] * abs(power)]
            result = compare_transverse_knots(Braid(3, tuple(word)), Braid(3, tuple(braid['word'])))
            self.assertEqual(result.reason.name, 'CONJUGATE_BRAIDS')
            conjugacy = result.conjugacy
            by = conjugacy.by.word
            inverse = tuple(-k for k in reversed(by))
            self.assertTrue(same_braid(Braid(3, inverse + conjugacy.first.word + by), conjugacy.second))

    @pytest.mark.slow
    def test_numbers_left_out(self):
        self.check(LEFT_OUT, (-1, -1), 'undecided', 'NO_DIFFERENCE', {}, left_out=4)

    def test_defaults(self):
        """The numbers that an answer counts are those of the default primes, and every knot that has a braid here has
        its Alexander polynomial too, so that step 2 is never left out."""
        primes = inspect.signature(compare_transverse_knots).parameters['primes'].default
        self.assertEqual(N_COMPARISON_NUMBERS, sum((p - 1) ** 2 for p in primes))
        self.assertGreaterEqual(MAX_ALEXANDER_GRID, MAX_PUSHOFF_GRID)

    def test_a_braid_with_another_number_is_an_error(self):
        side = pushoff_side(requests(('m3_1', 'm3_1'))[0])
        with mock.patch.object(pushoff_pairs, 'transverse_pushoff', return_value=Braid(1, ())), \
                self.assertRaisesRegex(RuntimeError, 'has sl = -1, but tb - rot = 1'):
            pushoff_pairs.pushoff_braid(side)


class TestSides(unittest.TestCase):

    def test_orientations(self):
        for flips, numbers, words in (('', (0, -1, 1), PICKED), ('&orientation_flips=false', (0, -1, 1), PICKED),
                                      (STAR, (0, 1, -1), OTHER)):
            side = pushoff_side(request_from(side_args(STABILIZED_TREFOIL + flips)))
            self.assertEqual((side.tb, side.rot, side.self_linking), numbers)
            self.assertEqual((side.label, side.orientation), ('plat 4: 0,1,1,1', words))

    def test_refused(self):
        for text, reason in ((TWO_COMPONENTS, 'has 2 components'), (TWO_COMPONENTS + STAR, 'has 2 components'),
                             (ONE_HANDLE, 'has 1-handles'), (SIZE_41, 'has size 41'),
                             ('m3_1&orientation_flips=true,false', 'orientation_flips gives 2 values, but the link'),
                             ('m3_1&orientation_flips=false,true', 'orientation_flips gives 2 values, but the link')):
            with self.subTest(text=text), self.assertRaisesRegex(BadRequest, reason):
                pushoff_side(request_from(side_args(text)))

    def test_key(self):
        def key(first, second, code='now'):
            return pushoff_pair_key(requests((first, second)), code)

        first = key(G1, G2)
        for more in ('&auto_dgas=lch,rsft', '&coeff_mod=0', '&rulings=true', '&orientation_flips=false'):
            self.assertEqual({key(G1 + more, G2), key(G1, G2 + more)}, {first})
        others = [key(G1 + STAR, G2), key(G1, G2 + STAR), key(G1 + STAR, G2 + STAR), key(G2, G1), key(G1, G1),
                  key(G1 + '&reverse_front=true', G2), key(G1, G2, code='later'), pair_key(*requests((G1, G2)), 'now')]
        self.assertEqual(len({first, *others}), len(others) + 1)

    def test_filename(self):
        self.assertEqual(steps_filename(requests(('m3_1', STABILIZED_TREFOIL + STAR))),
                         'transverse_pushoffs_m3_1_and_plat_4_0_1_1_1_other_orientation.html')
        # Names have at most 40 characters, and a name of a file at most 255
        self.assertLess(len(steps_filename(requests((SIZE_41 + STAR, SIZE_41 + STAR)))), 150)


if __name__ == '__main__':
    unittest.main()
