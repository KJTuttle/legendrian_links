"""compare_legendrian_knots for knots given by plats.

DS is Dynnikov-Shastin, arXiv:1810.06460v4. trivial_symmetry=True is used only for the knots of its Proposition 6.1.
"""
import random
import unittest
from dataclasses import replace
from functools import cache
from unittest import mock

import pytest

from legendrian_links import PlatDiagram, grid_equivalence
from legendrian_links.grid_equivalence import (
    XO,
    Reason,
    SeparatedGrids,
    check_certificate,
    compare_legendrian_knots,
    normal_form,
    reduce_grid,
    stabilize,
)
from test_grid_equivalence import CHEKANOV, DS_GRIDS, FAST_PAIRS, FIGURE_EIGHT, diagram, diagrams, ds_grid, flip, minus
from test_plat_to_grid import LINKS, plat


def menu_plat(name, **options):
    """A plat of links.json."""
    return plat(LINKS[name]['n_strands'], LINKS[name]['front_crossings'], **options)


@cache
def plat_of(grid):
    """A plat of the oriented knot L+ of a grid, given as XO: the plat of to_plat with the orientation that makes it the
    same knot as the grid."""
    n_strands, crossings, _ = diagram(grid).to_plat()
    for flipped in (False, True):
        pd = plat(n_strands, crossings, orientation_flips=[flipped])
        if compare_legendrian_knots(pd, diagram(grid), find_steps=2).answer == 'same':
            return pd
    raise AssertionError(f"neither orientation of the plat was found to be the knot of {grid}")


def ds_plats(knot, side, *names):
    """Plats of the knots L+, or of the mirror images of the knots L-, of the grids of DS with these names."""
    return [plat_of(flip(grid) if side == 'L-' else grid) for grid in (ds_grid(knot, name) for name in names)]


# ---- moves of a plat that keep its oriented Legendrian knot ----

def swap_far_crossings(rng, n, crossings):
    """Two neighbouring crossings i, j with |i - j| > 1 change places."""
    places = [k for k in range(len(crossings) - 1) if abs(crossings[k] - crossings[k + 1]) > 1]
    if not places:
        return None
    k = rng.choice(places)
    return n, [*crossings[:k], crossings[k + 1], crossings[k], *crossings[k + 2:]]


def reidemeister_3(rng, n, crossings):
    places = [k for k in range(len(crossings) - 2)
              if crossings[k] == crossings[k + 2] and abs(crossings[k] - crossings[k + 1]) == 1]
    if not places:
        return None
    k = rng.choice(places)
    i, j = crossings[k:k + 2]
    return n, [*crossings[:k], j, i, j, *crossings[k + 3:]]


def reidemeister_2(rng, n, crossings):
    """At the right end, one cusp goes past a neighbouring one, by two moves."""
    if n < 4:
        return None
    j = rng.randrange(0, n - 2, 2)
    return n, [*crossings, *rng.choice([(j + 1, j + 2, j, j + 1), (j + 1, j, j + 2, j + 1)])]


def reidemeister_1(rng, n, crossings):
    """A zigzag at the last strand, with two new strands at the bottom."""
    return n + 2, [*crossings, n - 1]


MOVES = (swap_far_crossings, reidemeister_3, reidemeister_2, reidemeister_1)


def check_moved_plats(rng, start, count, **options):
    """Compare a plat with plats that some of MOVES make of it. The answer is never 'different', and with the usual
    limits it is nearly always 'same'."""
    same = 0
    for _ in range(count):
        n, crossings, names = start.n_strands, start.front_crossings, []
        for move in rng.choices(MOVES, k=rng.randint(1, 4)):
            moved = move(rng, n, crossings)
            if moved is not None:
                n, crossings = moved
                names.append(move.__name__)
        end = plat(n, crossings, orientation_flips=start.orientation_flips)    # strand 0 at the left end is unmoved
        for limit in (100_000, rng.choice([1, 5, 50, 500])):
            pair = rng.choice([(start, end), (end, start)])
            comparison = compare_legendrian_knots(*pair, max_grids=limit, **options)
            assert comparison.answer != 'different', (names, crossings, limit)
            assert check_certificate(*pair, comparison)
            same += limit == 100_000 and comparison.answer == 'same'
    assert same >= 0.9 * count


class TestMovesOfAPlat(unittest.TestCase):

    def test_links_of_the_menu(self):
        rng = random.Random(2)
        for name in ('m3_1', '4_1', 'm5_2_1', '6_1', 'm6_1_2', 'm8_21', 'K9_46'):
            check_moved_plats(rng, menu_plat(name), 10)

    def test_knots_with_a_trivial_symmetry_group(self):
        rng = random.Random(3)
        for knot, name in [('9_42', 'R'), ('10_160', '2R')]:
            check_moved_plats(rng, *ds_plats(knot, 'L+', name), 3, trivial_symmetry=True)


@pytest.mark.slow
@pytest.mark.parametrize('name', DS_GRIDS)
def test_moves_of_the_plats_of_ds(name):
    knot, grid = name.split()
    check_moved_plats(random.Random(name), *ds_plats(knot, 'L+', grid), 4, trivial_symmetry=True)


# Some printed pairs that need no helper grids when they are given by plats. All of them are in test_find_steps.py
PAIRS = [pair for pair in FAST_PAIRS if pair[1] in ('9_42', '9_45') and pair[3] in ('R', '-R', '1R') and not pair[-1]]


@pytest.mark.parametrize('proposition, knot, side, first, second, answer, through', PAIRS)
def test_printed_pairs_from_plats(proposition, knot, side, first, second, answer, through):
    pds = ds_plats(knot, side, first, second)
    comparison = compare_legendrian_knots(*pds, trivial_symmetry=True)
    assert comparison.answer == answer
    assert check_certificate(*pds, comparison)
    without = compare_legendrian_knots(*pds)
    assert without.answer == ('same' if answer == 'same' else 'undecided')


class TestPlats(unittest.TestCase):

    def test_figure_eight_is_the_same_as_its_reverse(self):
        pds = menu_plat('4_1'), menu_plat('4_1', orientation_flips=[True])
        for options in ({}, {'trivial_symmetry': True}):
            comparison = compare_legendrian_knots(*pds, **options)
            self.assertEqual(comparison.answer, 'same')
            self.assertTrue(check_certificate(*pds, comparison))

    def test_no_assumption_no_different(self):
        """Knots that are known to be different, with the same tb and rot."""
        chekanov = [plat_of(grid) for grid in CHEKANOV]
        for pds in (chekanov, [menu_plat('m10_132_v'), menu_plat('m10_132_nv')]):
            self.assertEqual(compare_legendrian_knots(*pds).answer, 'undecided')

    def test_different_tb_or_rot(self):
        pds = plat(4, [0, 1]), plat(4, [0, 1], orientation_flips=[True])
        comparison = compare_legendrian_knots(*pds)
        self.assertEqual((comparison.answer, comparison.reason), ('different', Reason.CLASSICAL_INVARIANTS))
        self.assertTrue(check_certificate(*pds, comparison))

    def test_a_grid_and_a_plat(self):
        grid = DS_GRIDS['9_42 R']
        pair = diagram(grid), plat_of(grid)
        for diagrams_ in (pair, pair[::-1]):
            comparison = compare_legendrian_knots(*diagrams_)
            self.assertEqual(comparison.answer, 'same')
            self.assertTrue(check_certificate(*diagrams_, comparison))

    def test_the_grid_a_plat_came_from_is_not_used(self):
        """from_grid can give the reverse of the knot of the grid. Here rot tells the two apart."""
        X, O = [2, 4, 1, 3], [1, 3, 4, 2]
        pd = PlatDiagram.from_grid(X=X, O=O, lazy_disks=True)
        self.assertEqual(pd.grid_diagram.rot(), [1])
        self.assertEqual(pd.knots[0]['rot'], -1)
        self.assertEqual(compare_legendrian_knots(pd, pd.grid_diagram).answer, 'different')
        self.assertEqual(compare_legendrian_knots(pd, diagram(XO(tuple(O), tuple(X)))).answer, 'same')

    def test_a_grid_is_not_made_smaller(self):
        grid = stabilize(*DS_GRIDS['9_42 R'], 1, 'NE')
        comparison = compare_legendrian_knots(diagram(grid), diagram(grid))
        link, = comparison.certificate.links
        self.assertEqual(link.path, (normal_form(*grid),))

    def test_a_plat_as_a_step(self):
        """DS, Proposition 7.1: R and mu(R) of 9_42 need the step -R, given here by a plat made larger."""
        grids = diagrams('9_42', 'L+', 'R', 'mu(R)')
        reverse, = ds_plats('9_42', 'L+', '-R')
        step = plat(reverse.n_strands + 2, [*reverse.front_crossings, reverse.n_strands - 1],
                    orientation_flips=reverse.orientation_flips)
        self.assertEqual(compare_legendrian_knots(*grids, trivial_symmetry=True).answer, 'undecided')
        comparison = compare_legendrian_knots(*grids, through=[step], trivial_symmetry=True)
        self.assertEqual(comparison.answer, 'different')
        self.assertTrue(check_certificate(*grids, comparison))

    def test_a_limit_in_the_reduction(self):
        """9_45, 1R and 2R: 'different', unless the limit stops a reduction. It goes on with the grid it reached."""
        pds = ds_plats('9_45', 'L+', '1R', '2R')
        self.assertEqual(compare_legendrian_knots(*pds, trivial_symmetry=True).reason, Reason.THEOREM_4_2)
        for limit in (1, 3):
            comparison = compare_legendrian_knots(*pds, trivial_symmetry=True, max_grids=limit)
            self.assertEqual((comparison.answer, comparison.reason), ('undecided', Reason.LIMIT_REACHED))

    def test_a_limit_in_a_reduction_alone(self):
        """DS, Proposition 7.1, without a step. No search reaches the limit, and a reduction is said to."""
        pds = ds_plats('9_42', 'L+', 'R', 'mu(R)')
        self.assertEqual(compare_legendrian_knots(*pds).reason, Reason.NO_LINK)

        def limited(grid, max_grids):
            return reduce_grid(grid, max_grids)._replace(limit_reached=True)
        with mock.patch.object(grid_equivalence, 'reduce_grid', limited):
            self.assertEqual(compare_legendrian_knots(*pds).reason, Reason.LIMIT_REACHED)

    def test_refusals(self):
        knot = plat(4, [1, 1, 1])
        for bad, message in [(plat(4, [1, 1]), 'plat has 2 components'),
                             (PlatDiagram(4, [1], num_strands_per_handle=[2], lazy_disks=True), '1-handles')]:
            for pair, through in [((knot, bad), ()), ((bad, knot), ()), ((knot, knot), (bad,))]:
                with self.assertRaisesRegex(ValueError, message):
                    compare_legendrian_knots(*pair, through=through)
        with self.assertRaises(TypeError):
            compare_legendrian_knots(knot, (4, [1, 1, 1]))


class TestCertificatesOfPlats(unittest.TestCase):

    def assert_rejected(self, pair, comparison, field, chain):
        changed = replace(comparison, certificate=replace(comparison.certificate, **{field: tuple(chain)}))
        self.assertFalse(check_certificate(*pair, changed))

    def check_changes(self, pair, comparison, field):
        """A chain is rejected after one link is left out, or one grid or one corner in it is changed."""
        self.assertTrue(check_certificate(*pair, comparison))
        chain = getattr(comparison.certificate, field)
        other = {'NE': 'SW', 'SW': 'NE', 'NW': 'SE', 'SE': 'NW'}
        for k, link in enumerate(chain):
            self.assert_rejected(pair, comparison, field, chain[:k] + chain[k + 1:])
            changes = [{'grid_1': FIGURE_EIGHT}, {'grid_2': FIGURE_EIGHT},
                       {'path': (*link.path[:-1], normal_form(*FIGURE_EIGHT))}]
            for side in ('stabilizations_1', 'stabilizations_2'):
                if getattr(link, side):
                    first, *rest = getattr(link, side)
                    changes.append({side: (first._replace(corner=other[first.corner]), *rest)})
            for change in changes:
                self.assert_rejected(pair, comparison, field, (*chain[:k], replace(link, **change), *chain[k + 1:]))
        return len(chain)

    def test_same(self):
        pair = menu_plat('m10_132_v'), menu_plat('m10_132_v', reverse_front=True)
        comparison = compare_legendrian_knots(*pair)
        self.assertEqual(comparison.answer, 'same')
        self.assertGreater(self.check_changes(pair, comparison, 'links'), 3)

    def test_different(self):
        pair = ds_plats('9_45', 'L+', '1R', '2R')
        comparison = compare_legendrian_knots(*pair, trivial_symmetry=True)
        self.assertIsInstance(comparison.certificate, SeparatedGrids)
        for field in ('first_to_a', 'second_to_b', 'a_to_b'):
            self.assertGreater(self.check_changes(pair, comparison, field), 0)

    def test_it_starts_at_the_converted_grid(self):
        pair = menu_plat('4_1'), menu_plat('4_1', orientation_flips=[True])
        links = compare_legendrian_knots(*pair).certificate.links
        self.assertEqual([links[0].grid_1, links[-1].grid_2], [XO(*map(tuple, pd.to_grid().to_xo())) for pd in pair])
        self.assertEqual(links[-1].grid_2, minus(links[0].grid_1))


if __name__ == '__main__':
    unittest.main()
