"""compare_legendrian_knots with find_steps, which looks for helper grids by itself.

DS is Dynnikov-Shastin, arXiv:1810.06460v4. trivial_symmetry=True is used only for the knots of its Proposition 6.1,
and for one pair of grids that shows what a false claim does.
"""
import unittest
from dataclasses import replace
from unittest import mock

import pytest

from legendrian_links import grid_equivalence
from legendrian_links.grid_equivalence import (
    XO,
    Reason,
    check_certificate,
    compare_legendrian_knots,
    normal_form,
)
from test_grid_equivalence import (
    CHEKANOV,
    DS_GRIDS,
    FAST_PAIRS,
    FIGURE_EIGHT,
    PAIR_NAMES,
    SLOW_PAIRS,
    G,
    diagram,
    diagrams,
    minus,
    mu,
)
from test_plat_comparison import ds_plats, menu_plat, plat_of


def check_pair(pair, answer, **options):
    """The answer with and without trivial_symmetry, and the certificate."""
    comparison = compare_legendrian_knots(*pair, trivial_symmetry=True, **options)
    assert comparison.answer == answer
    assert comparison.reason == (Reason.CHAIN_OF_LINKS if answer == 'same' else Reason.THEOREM_4_2)
    assert check_certificate(*pair, comparison)
    without = compare_legendrian_knots(*pair, **options)
    if answer == 'same':
        assert without == comparison
    else:
        assert (without.answer, without.reason) == ('undecided', Reason.SYMMETRY_NOT_STATED)
    return comparison


# The printed pairs of DS from plats, with nothing in through
QUICK = [pair for pair in FAST_PAIRS if pair[1] in ('9_42', '10_160')]
LONG = [pair for pair in FAST_PAIRS + SLOW_PAIRS if pair not in QUICK]


@pytest.mark.parametrize(PAIR_NAMES, QUICK)
def test_printed_pairs_from_plats(proposition, knot, side, first, second, answer, through):
    check_pair(ds_plats(knot, side, first, second), answer, find_steps=2)


@pytest.mark.slow
@pytest.mark.parametrize(PAIR_NAMES, LONG)
def test_more_printed_pairs_from_plats(proposition, knot, side, first, second, answer, through):
    check_pair(ds_plats(knot, side, first, second), answer, find_steps=2)


def test_all_printed_pairs_are_there():
    assert (len(QUICK), len(LONG)) == (10, 43)


@pytest.mark.parametrize('knot, first, second', [('9_42', 'R', 'mu(R)'), ('10_160', '1R', '-2R'),
                                                 ('10_160', '1R', 'mu(1R)')])
def test_grids_without_through(knot, first, second):
    """Pairs that need a grid in through otherwise."""
    grids = diagrams(knot, 'L+', first, second)
    assert compare_legendrian_knots(*grids, trivial_symmetry=True).reason == Reason.NO_LINK
    check_pair(grids, 'different', find_steps=2)


@pytest.mark.slow
@pytest.mark.parametrize('first, second', [('4R', '-mu(1R)'), ('3R', '-mu(2R)'), ('5R', '-6R')])
def test_a_step_instead_of_two_stabilizations(first, second):
    """DS, Proposition 7.4: 9_45. A single link needs max_stabilizations=2 (test_grid_equivalence.py)."""
    check_pair(diagrams('9_45', 'L+', first, second), 'same', max_stabilizations=1, find_steps=2)


class TestOrder(unittest.TestCase):
    """'same' is looked for in every round before any 'different' by Theorem 4.2."""
    R = XO((2, 8, 9, 3, 5, 4, 6, 7, 1), (9, 1, 5, 7, 8, 2, 3, 4, 6))
    PAIR = diagram(R), diagram(minus(mu(R)))

    def test_a_false_claim_about_the_symmetry_group(self):
        """L+ of R and of -mu(R) are the same knot, as a chain shows after one round. So trivial_symmetry is false for
        it, and with this false claim a search without rounds answers 'different'."""
        self.assertEqual(minus(mu(self.R)), XO((4, 6, 7, 8, 2, 3, 5, 9, 1), (9, 3, 4, 6, 5, 7, 1, 2, 8)))
        self.assertEqual([(d.tb(), d.rot()) for d in self.PAIR], [([-12], [1])] * 2)
        self.assertEqual(compare_legendrian_knots(*self.PAIR, trivial_symmetry=True).answer, 'different')
        check_pair(self.PAIR, 'same', find_steps=1)

    def test_the_certificate_of_the_given_grids_comes_first(self):
        """Without a 'same', a 'different' that needs no helper grids keeps its certificate, and none are looked for by
        steps of type II."""
        grids = diagrams('9_42', 'L-', 'R', '-R')
        with mock.patch.object(grid_equivalence._HelperSearch, 'separated_grids', side_effect=AssertionError):
            self.assertEqual(compare_legendrian_knots(*grids, trivial_symmetry=True, find_steps=2),
                             compare_legendrian_knots(*grids, trivial_symmetry=True))


BEFORE = {
    ('9_42', 'R', 'mu(R)', '-R'): ([('SW', 'SW', 28)], [('SE', 'SE', 18)], [], 1),
    ('9_45', '1R', '2R'): ([], [('SE', 'SE', 16)], [], 1),
    ('10_160', '1R', '-2R', '-1R'): ([('SW', 'NE', 28)], [('SE', 'SE', 33)], [], 1),
}


class TestNothingChangesWithoutSteps(unittest.TestCase):

    def test_the_certificates_of_before(self):
        """The certificates that the comparison gave before it had find_steps: for each link its corners on both sides
        and the length of its path, and the size of the exchange class of A."""
        def shape(chain):
            return [(''.join(s.corner for s in link.stabilizations_1), ''.join(s.corner for s in link.stabilizations_2),
                     len(link.path)) for link in chain]
        for (knot, *names), expected in BEFORE.items():
            first, second, *through = diagrams(knot, 'L+', *names)
            comparison = compare_legendrian_knots(first, second, through=through, trivial_symmetry=True)
            self.assertEqual(comparison, compare_legendrian_knots(first, second, through=through, trivial_symmetry=True,
                                                                  find_steps=0))
            c = comparison.certificate
            self.assertEqual((shape(c.first_to_a), shape(c.a_to_b), shape(c.second_to_b), c.exchange_class_size),
                             expected, names)


class TestHelperGrids(unittest.TestCase):

    def test_undecided_knots(self):
        """Without trivial_symmetry these stay undecided, whatever is found."""
        for pair in ([plat_of(grid) for grid in CHEKANOV], [menu_plat('m10_132_v'), menu_plat('m10_132_nv')]):
            self.assertEqual(compare_legendrian_knots(*pair, find_steps=2).answer, 'undecided')

    def test_together_with_through(self):
        """DS, Proposition 7.6 (i): 2R and -2R of 10_160 need 1R in through as well as a step."""
        *pair, step = diagrams('10_160', 'L+', '2R', '-2R', '1R')
        for through, find_steps, answer in [([], 1, 'undecided'), ([step], 0, 'undecided'), ([step], 1, 'different')]:
            comparison = compare_legendrian_knots(*pair, through=through, find_steps=find_steps, trivial_symmetry=True)
            self.assertEqual(comparison.answer, answer, (len(through), find_steps))
            self.assertTrue(check_certificate(*pair, comparison))

    def test_steps_against_the_links_of_the_given_grids(self):
        """A step of a type keeps the size and one of the two knots, and its links are right."""
        for name in ('9_42 R', '10_160 2R', '9_45 1R'):
            for link_type in ('I', 'II'):
                classes = grid_equivalence._Classes(100_000)
                start, _ = classes.locate(DS_GRIDS[name], link_type)
                steps = classes.steps(start, link_type)
                self.assertGreater(len(steps), 0)
                for number, chain in steps.items():
                    self.assertNotEqual(number, start)
                    self.assertEqual(len(classes.grids[number].X), len(DS_GRIDS[name].X))
                    self.assertTrue(grid_equivalence._joins(chain, link_type, DS_GRIDS[name], classes.grids[number]))

    def test_each_class_is_numbered_once(self):
        classes = grid_equivalence._Classes(100_000)
        grids = sorted(grid_equivalence.exchange_class(*DS_GRIDS['9_43 1R']))
        located = [classes.locate(grid, 'I') for grid in grids]
        self.assertEqual({number for number, _ in located}, {0})
        self.assertEqual(classes.sizes, [52])
        for grid, (_, chain) in zip(grids, located, strict=True):
            self.assertTrue(grid_equivalence._joins(chain, 'I', grid, classes.grids[0]))


class TestLimits(unittest.TestCase):

    def test_a_round_that_is_cut_off(self):
        """DS, Proposition 7.1: 'different' with steps. The class of a stabilization of 9_42 has 384 grids or 121."""
        for pair in (diagrams('9_42', 'L+', 'R', 'mu(R)'), ds_plats('9_42', 'L+', 'R', 'mu(R)')):
            for limit in (1, 100, 383):
                comparison = compare_legendrian_knots(*pair, trivial_symmetry=True, find_steps=2, max_grids=limit)
                self.assertEqual((comparison.answer, comparison.reason), ('undecided', Reason.LIMIT_REACHED), limit)
            self.assertEqual(compare_legendrian_knots(*pair, trivial_symmetry=True, find_steps=2).answer, 'different')

    def test_only_the_rounds_reach_the_limit(self):
        """The search between the given grids has no limit in its way here, and the classes of the steps do."""
        pair = diagrams('9_42', 'L+', 'R', 'mu(R)')
        right = grid_equivalence._Classes
        with mock.patch.object(grid_equivalence, '_Classes', lambda max_grids: right(100)):
            self.assertEqual(compare_legendrian_knots(*pair).reason, Reason.NO_LINK)
            self.assertEqual(compare_legendrian_knots(*pair, find_steps=2).reason, Reason.LIMIT_REACHED)

    def test_a_class_above_the_limit_gets_no_number(self):
        classes = grid_equivalence._Classes(51)
        self.assertIsNone(classes.locate(DS_GRIDS['9_43 1R'], 'I'))
        self.assertTrue(classes.limit_reached)
        self.assertEqual((classes.grids, classes.sizes), ([], []))
        # A neighbour in the same class is known to be above the limit too
        neighbour = grid_equivalence.exchange_moves(*DS_GRIDS['9_43 1R'])[0]
        with mock.patch.object(grid_equivalence, '_walk_class', side_effect=AssertionError):
            self.assertIsNone(classes.locate(neighbour, 'I'))

    def test_refusals(self):
        with self.assertRaisesRegex(ValueError, 'find_steps'):
            compare_legendrian_knots(diagram(G), diagram(G), find_steps=-1)
        staircase = diagram(XO(tuple(range(1, 256)), (*range(2, 256), 1)))
        self.assertEqual(compare_legendrian_knots(staircase, staircase, max_stabilizations=0).answer, 'same')
        with self.assertRaisesRegex(ValueError, 'size 256'):
            compare_legendrian_knots(staircase, staircase, max_stabilizations=0, find_steps=1)


class TestCertificates(unittest.TestCase):

    def check_changes(self, pair, comparison, fields):
        self.assertTrue(check_certificate(*pair, comparison))
        other = {'NE': 'SW', 'SW': 'NE', 'NW': 'SE', 'SE': 'NW'}

        def rejected(field, chain):
            changed = replace(comparison, certificate=replace(comparison.certificate, **{field: tuple(chain)}))
            self.assertFalse(check_certificate(*pair, changed), field)
        for field in fields:
            chain = getattr(comparison.certificate, field)
            self.assertGreater(len(chain), 0)
            for k, link in enumerate(chain):
                rejected(field, chain[:k] + chain[k + 1:])
                changes = [{'grid_1': FIGURE_EIGHT}, {'grid_2': FIGURE_EIGHT},
                           {'path': (normal_form(*FIGURE_EIGHT), *link.path[1:])}]
                if link.stabilizations_1:
                    changes.append({'stabilizations_1': tuple(
                        stab._replace(corner=other[stab.corner]) for stab in link.stabilizations_1)})
                for change in changes:
                    rejected(field, (*chain[:k], replace(link, **change), *chain[k + 1:]))

    def test_same(self):
        """DS, Proposition 7.4: 9_45."""
        pair = diagrams('9_45', 'L+', '4R', '-mu(1R)')
        comparison = compare_legendrian_knots(*pair, find_steps=1)
        self.assertGreater(len(comparison.certificate.links), 1)
        self.check_changes(pair, comparison, ['links'])

    def test_different(self):
        pair = ds_plats('10_160', 'L+', '1R', '-2R')
        comparison = compare_legendrian_knots(*pair, trivial_symmetry=True, find_steps=2)
        self.check_changes(pair, comparison, ['first_to_a', 'second_to_b', 'a_to_b'])
        self.assertEqual(comparison.certificate.exchange_class_size,
                         len(grid_equivalence.exchange_class(*comparison.certificate.grid_a)))
        self.assertNotIn(normal_form(*comparison.certificate.grid_b),
                         grid_equivalence.exchange_class(*comparison.certificate.grid_a))


if __name__ == '__main__':
    unittest.main()
