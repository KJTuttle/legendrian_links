"""Comparing two Legendrian links by their invariants and by grid moves (link_equivalence.py)."""
import doctest
import os
import random
import re
import unittest
from dataclasses import replace
from itertools import combinations, permutations, product
from unittest import mock

import pytest

from legendrian_links import PlatDiagram, link_equivalence
from legendrian_links.atlas import grid as atlas_grid
from legendrian_links.grid_diagrams import GridDiagram, jones_polynomial_plat
from legendrian_links.grid_equivalence import Chain, Reduction, Stabilization
from legendrian_links.grid_moves import XO, exchange_moves, normal_form, stabilize
from legendrian_links.knot_diagrams import link_grid
from legendrian_links.link_equivalence import (
    LinkReason,
    _components,
    _fitting_orders,
    _search_moves,
    _stabilized_pairs,
    check_link_chain,
    compare_legendrian_links,
    needed_size,
)
from legendrian_links.link_polynomials import matching_shifts, mixed_shift_polynomials

# Two grids of size 6 whose components have 3 and 3 columns, and 4 and 2
SIX = XO((5, 6, 3, 4, 1, 2), (1, 4, 5, 2, 3, 6)), XO((1, 3, 4, 5, 6, 2), (4, 6, 2, 1, 3, 5))
# Two grids of size 7 that need one stabilization of each
SEVEN = XO((5, 4, 3, 1, 7, 2, 6), (1, 6, 5, 4, 2, 7, 3)), XO((7, 4, 6, 5, 3, 2, 1), (3, 6, 4, 2, 1, 7, 5))


def plat(n_strands, crossings, flips=None):
    return PlatDiagram(n_strands, crossings, orientation_flips=flips, lazy_disks=True)


def diagram(grid):
    return GridDiagram.from_xo(list(grid.X), list(grid.O))


def translated(grid, rng):
    """The grid after a random cyclic permutation of its columns and of its rows."""
    n = len(grid.X)
    columns, rows = rng.randrange(n), rng.randrange(n)
    return XO(*(tuple((r - 1 + rows) % n + 1 for r in line[columns:] + line[:columns]) for line in grid))


def redrawn(grid, rng, stabilizations, swaps):
    """Another grid of the same Legendrian link, by random moves that keep L+."""
    for k in range(stabilizations + swaps):
        if k < stabilizations:
            grid = stabilize(*grid, rng.randint(1, len(grid.X)), rng.choice(('NE', 'SW')))
        else:
            grid = rng.choice(exchange_moves(*grid) or [grid])
    return translated(grid, rng)


def random_link(rng, n_components, n_strands=(4, 6, 8), n_crossings=(2, 9), rot_0=False):
    """A random plat with random orientations and this number of components."""
    while True:
        n = rng.choice(n_strands)
        crossings = [rng.randrange(n - 1) for _ in range(rng.randint(*n_crossings))]
        flips = [rng.random() < 0.5 for _ in range(n // 2)]
        pd = plat(n, crossings, flips)
        if pd.n_components == n_components and not (rot_0 and any(knot['rot'] for knot in pd.knots)):
            return pd


class TestMoves(unittest.TestCase):
    def assertChain(self, first, second, max_stabilizations):
        search = _search_moves(first, second, max_stabilizations, 100_000)
        self.assertEqual(search.outcome, 'found')
        self.assertTrue(check_link_chain(diagram(first), diagram(second), search.chain))
        return search.chain

    def test_components_with_other_numbers_of_columns(self):
        """Without a further stabilization, each grid needs one of the component that has fewer columns."""
        self.assertEqual([_components(diagram(grid)).columns for grid in SIX], [(3, 3), (4, 2)])
        chain = self.assertChain(*SIX, 0)
        self.assertGreater(sum(len(join.stabilizations_1) for join in chain.links), 0)

    def test_a_further_stabilization(self):
        self.assertEqual(_search_moves(*SEVEN, 0, 100_000), ('none', None))
        self.assertChain(*SEVEN, 1)

    def test_every_order_is_searched(self):
        """The two components of L7a6_1 have the same tb and rot, so both orders fit, but no isotopy exchanges them. A
        translation can exchange their numbers, and then only the second order leads to a chain."""
        first = link_grid(atlas_grid('L7a6_1'))
        if len(set(_components(diagram(first)).columns)) == 1:
            first = stabilize(*first, 1, 'NE')
        columns = _components(diagram(first)).columns
        self.assertNotEqual(*columns)
        rng, exchanged = random.Random(1), 0
        with mock.patch.object(link_equivalence, 'reduce_grid', side_effect=lambda grid, _: Reduction(grid, (), False)):
            for _ in range(12):
                second = translated(first, rng)
                self.assertEqual(_fitting_orders(*[_components(diagram(grid)) for grid in (first, second)]),
                                 [(0, 1), (1, 0)])
                exchanged += _components(diagram(second)).columns != columns
                self.assertEqual(_search_moves(first, second, 0, 200).outcome, 'found')
        self.assertGreater(exchanged, 0)

    def test_stabilized_pairs_come_once(self):
        """Six unknots with 2 columns each. With one further pair of stabilizations, six orders of 720, six components
        and two corners give the same two grids again and again."""
        rng = random.Random(3)
        grid = XO((1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12), (2, 1, 4, 3, 6, 5, 8, 7, 10, 9, 12, 11))
        for _ in range(60):
            grid = rng.choice(exchange_moves(*grid))
        other = grid
        for _ in range(60):
            other = rng.choice(exchange_moves(*other))
        self.assertEqual(_components(diagram(grid)).columns, (2,) * 6)
        self.assertEqual(len(_fitting_orders(*[_components(diagram(g)) for g in (grid, other)])), 720)
        pairs = list(_stabilized_pairs(grid, other, 1))
        self.assertEqual(sum(not first.stabilizations for first, _ in pairs), 1)
        self.assertEqual(len(pairs), 1 + 72)

    def test_stabilizations_are_on_the_right_component(self):
        """What the pairs promise: as many columns and the same rot in L- for the components of some fitting order."""
        for grids in (SIX, SEVEN):
            for pair in _stabilized_pairs(*grids, 1):
                ends = []
                for grid, stabilized in zip(grids, pair, strict=True):
                    for stabilization in stabilized.stabilizations:
                        grid = stabilize(*grid, *stabilization)
                    ends.append(_components(diagram(grid)))
                    self.assertEqual((ends[-1].tb, ends[-1].rot),
                                     (_components(diagram(grids[len(ends) - 1])).tb,
                                      _components(diagram(grids[len(ends) - 1])).rot))
                self.assertTrue(any(all((ends[0].columns[i], ends[0].rot_minus[i])
                                        == (ends[1].columns[j], ends[1].rot_minus[j]) for i, j in enumerate(order))
                                    for order in _fitting_orders(*ends)))

    def test_moves_and_the_numbers_of_the_components(self):
        """tb of L+ plus tb of L- is minus the number of columns, for each component, and exchange moves keep all."""
        rng = random.Random(5)
        for _ in range(12):
            grid = link_grid(random_link(rng, rng.choice((2, 3))))
            before = _components(diagram(grid))
            reversal = diagram(XO(grid.X[::-1], grid.O[::-1]))
            minus = sorted(zip(reversal.tb(), reversal.rot(), strict=True))
            self.assertEqual(minus, sorted(zip((-c - t for c, t in zip(before.columns, before.tb, strict=True)),
                                               before.rot_minus, strict=True)))
            for moved in exchange_moves(*grid)[:3]:
                after = _components(diagram(moved))
                self.assertEqual(sorted(zip(before.tb, before.rot, before.columns, before.rot_minus, strict=True)),
                                 sorted(zip(after.tb, after.rot, after.columns, after.rot_minus, strict=True)))

    def test_moves_against_invariants(self):
        """Wherever moves join two links, the Jones polynomials agree and the linearized polynomials leave an order."""
        rng, links, n_same = random.Random(11), {}, 0
        for _ in range(250):
            pd = random_link(rng, 2, (4, 6), (2, 7), rot_0=True)
            data = _components(pd.to_grid())
            key = tuple(sorted(data.tb)), data.linking[0, 1]
            links.setdefault(key, []).append(pd)
        for group in links.values():
            for first, second in combinations(group[:5], 2):
                if _search_moves(link_grid(first), link_grid(second), 0, 300).outcome != 'found':
                    continue
                n_same += 1
                jones = [jones_polynomial_plat(pd.n_strands, pd.front_crossings, [
                    k for k, knot in enumerate(pd.knots) if knot['line_segments'][0].orientation == 'l'])
                    for pd in (first, second)]
                self.assertEqual(*jones)
                polynomials = [mixed_shift_polynomials(pd) for pd in (first, second)]
                orders = _fitting_orders(*[_components(pd.to_grid()) for pd in (first, second)])
                self.assertTrue(any(matching_shifts(*polynomials, order) for order in orders))
        self.assertGreater(n_same, 20)


class TestCheckOfAChain(unittest.TestCase):
    def setUp(self):
        self.links = [diagram(grid) for grid in SEVEN]
        self.chain = _search_moves(*SEVEN, 1, 100_000).chain
        self.assertTrue(check_link_chain(*self.links, self.chain))

    def changed(self, **changes):
        """The chain with its longest join changed."""
        k = max(range(len(self.chain.links)), key=lambda i: len(self.chain.links[i].path))
        links = list(self.chain.links)
        links[k] = replace(links[k], **{name: change(getattr(links[k], name)) for name, change in changes.items()})
        return Chain(tuple(links))

    def test_changed_grids(self):
        other = normal_form(*stabilize(*SIX[0], 1, 'NE'))
        for name in ('grid_1', 'grid_2'):
            self.assertFalse(check_link_chain(*self.links, self.changed(**{name: lambda _: SIX[0]})))
        length = max(len(join.path) for join in self.chain.links)
        self.assertGreater(length, 2)
        for k in range(length):
            def change(path, k=k):
                return (*path[:k], other if path[k] != other else SIX[1], *path[k + 1:])
            self.assertFalse(check_link_chain(*self.links, self.changed(path=change)), k)
        self.assertFalse(check_link_chain(*self.links, self.changed(path=lambda path: (*path[:1], *path[2:]))))

    def test_a_corner_of_type_2(self):
        """Both ends of a join that only uses type II, which is a right join of type II."""
        grid = SIX[0]
        stabilized = normal_form(*stabilize(*grid, 1, 'NW'))
        join = replace(self.chain.links[0], grid_1=grid, grid_2=stabilized, path=(stabilized,), stabilizations_2=(),
                       stabilizations_1=(Stabilization(1, 'NW'),))
        self.assertFalse(check_link_chain(diagram(grid), diagram(stabilized), Chain((join,))))
        self.assertFalse(check_link_chain(diagram(grid), diagram(stabilized), Chain((replace(join, type='II'),))))
        stabilized = normal_form(*stabilize(*grid, 1, 'NE'))
        good = replace(join, stabilizations_1=(Stabilization(1, 'NE'),), grid_2=stabilized, path=(stabilized,))
        self.assertTrue(check_link_chain(diagram(grid), diagram(good.grid_2), Chain((good,))))

    def test_another_pair(self):
        first, second = self.links
        reverse = GridDiagram.from_xo(list(SEVEN[1].O), list(SEVEN[1].X))
        for pair in ((first, first), (second, first), (first, reverse), (first, atlas_grid('L6a1_1'))):
            self.assertFalse(check_link_chain(*pair, self.chain))
        self.assertFalse(check_link_chain(first, second, Chain(())))
        self.assertFalse(check_link_chain(first, second, Chain(self.chain.links[:-1])))

    def test_refused(self):
        with self.assertRaisesRegex(ValueError, 'this is a knot'):
            check_link_chain(plat(4, [1]), self.links[1], self.chain)


class TestOrders(unittest.TestCase):
    def test_each_number_counts(self):
        """Orders by tb, by rot and by the linking numbers."""
        def orders(first, second):
            return _fitting_orders(*[_components(pd.to_grid()) for pd in (first, second)])
        self.assertEqual(orders(plat(6, [1, 1, 3, 3]), plat(6, [1, 3, 1, 3])), [(0, 1, 2), (2, 1, 0)])
        self.assertEqual(orders(plat(4, [1, 1, 2], [True, False]), plat(4, [1, 1, 2], [False, True])), [])
        self.assertEqual(orders(plat(4, [1, 1]), plat(4, [1, 1], [False, True])), [])
        self.assertEqual(orders(plat(4, [1, 1]), plat(4, [1, 1])), [(0, 1), (1, 0)])
        self.assertEqual(orders(plat(4, [1, 1]), plat(6, [1, 1, 3, 3])), [])

    def test_components_in_another_order(self):
        grid = atlas_grid('m(L9n17)_1')
        for order in permutations(range(2)):
            listed = GridDiagram([grid.components[i] for i in order])
            self.assertEqual(_fitting_orders(_components(listed), _components(grid)), [order])


class TestComparison(unittest.TestCase):
    def assertAnswer(self, first, second, verdict, reason, orders=(), **options):
        comparison = compare_legendrian_links(first, second, **options)
        self.assertEqual((comparison.verdict, comparison.reason.name, comparison.orders), (verdict, reason, orders))
        if verdict == 'same':
            self.assertTrue(check_link_chain(first, second, comparison.chain))
        else:
            self.assertIsNone(comparison.chain)
        return comparison

    def test_doctests(self):
        result = doctest.testmod(link_equivalence)
        self.assertGreater(result.attempted, 0)
        self.assertEqual(result.failed, 0)

    def test_hopf_links(self):
        hopf, six = plat(4, [1, 1]), (6, [1, 0, 3, 2, 3, 2, 1])
        both = ((0, 1), (1, 0))
        self.assertAnswer(hopf, plat(*six, [True, False]), 'same', 'CHAIN_OF_MOVES', both)
        self.assertAnswer(hopf, plat(*six), 'different', 'CLASSICAL_INVARIANTS')

    def test_atlas_links_that_linearized_homology_separates(self):
        """The atlas says that linearized contact homology separates the two links L6a1."""
        for names in (('L6a1_1', 'L6a1_2'), ('m(L7a2)_3', 'm(L7a2)_4')):
            comparison = self.assertAnswer(*map(atlas_grid, names), 'different', 'LINEARIZED_POLYNOMIALS')
            self.assertEqual(comparison.left_out, ())
        self.assertEqual([link.far for link in comparison.polynomials], [frozenset(), frozenset()])
        self.assertEqual([[p for p in link.at_zero_shifts.values() if p] for link in comparison.polynomials],
                         [[{((-2, 1), (0, 1), (1, 1), (2, 1))}], [{((0, 3), (1, 1))}]])

    def test_jones_polynomials(self):
        first, second = plat(4, [1, 1, 2], [True, False]), plat(6, [1, 4, 1, 1, 0, 3, 3, 2], [True, False])
        self.assertEqual([_components(pd.to_grid()).tb for pd in (first, second)], [(-1, -2)] * 2)
        self.assertEqual([_components(pd.to_grid()).rot for pd in (first, second)], [(0, -1)] * 2)
        comparison = self.assertAnswer(first, second, 'different', 'JONES_POLYNOMIALS')
        for pd, jones in zip((first, second), comparison.jones, strict=True):
            self.assertEqual({-power / 4: n for power, n in jones.items()},
                             jones_polynomial_plat(pd.n_strands, pd.front_crossings, [0]))

    def test_jones_polynomials_of_grids(self):
        """The same link as a grid with every orientation, whose plat can have others: against the plat itself, whose
        polynomial jones_polynomial_plat gives with the flips."""
        n_same = 0
        for flips in product((False, True), repeat=2):
            for crossings in ([1, 1], [1, 1, 1, 1], [1, 1, 2], [1, 2, 2, 1]):
                pd = plat(4, crossings, flips)
                if pd.n_components != 2:
                    continue
                expected = jones_polynomial_plat(4, crossings, [k for k in range(2) if flips[k]])
                for link in (pd, pd.to_grid()):
                    jones = link_equivalence._jones_polynomial(link_equivalence.numbered_plat(link),
                                                               _components(pd.to_grid()))
                    self.assertEqual({-power / 4: n for power, n in jones.items()}, expected)
                    n_same += 1
        self.assertGreaterEqual(n_same, 16)

    def test_only_a_rotation_number_differs(self):
        self.assertAnswer(plat(4, [1, 1, 2], [True, False]), plat(4, [1, 1, 2], [False, True]),
                          'different', 'CLASSICAL_INVARIANTS')

    def test_only_the_far_triples_differ(self):
        comparison = self.assertAnswer(plat(6, [3, 3, 4, 2, 3, 3, 3]), plat(6, [1, 1, 0, 0, 1, 1, 1], [False, True]),
                                       'different', 'LINEARIZED_POLYNOMIALS')
        self.assertEqual([link.zero_shifts for link in comparison.polynomials], [(), ()])

    def test_three_components(self):
        comparison = self.assertAnswer(plat(6, [1, 1, 3, 3]), plat(6, [1, 3, 1, 3]), 'same', 'CHAIN_OF_MOVES',
                                       ((0, 1, 2), (2, 1, 0)))
        self.assertEqual([step for step, _ in comparison.left_out], ['linearized polynomials'])
        self.assertIsNone(comparison.polynomials)
        self.assertAnswer(plat(6, [1, 1, 3, 3]), plat(4, [1, 1]), 'different', 'COMPONENTS')

    def test_links_with_themselves(self):
        """The atlas says that the components of L7a6 cannot be switched. For L10n54 see docs/atlas_links.md."""
        for name, orders in (('L7a6_1', ((0, 1),)), ('L10n54_1', ((0, 1),)), ('L2a1_1', ((0, 1), (1, 0)))):
            self.assertAnswer(atlas_grid(name), atlas_grid(name), 'same', 'CHAIN_OF_MOVES', orders)

    def test_orders_have_the_numbers_of_the_given_diagrams(self):
        """L7a6_1 with its components listed the other way round, where only one order is left."""
        grid = atlas_grid('L7a6_1')
        exchanged = GridDiagram(grid.components[::-1])
        self.assertAnswer(grid, exchanged, 'same', 'CHAIN_OF_MOVES', ((1, 0),))
        self.assertAnswer(exchanged, grid, 'same', 'CHAIN_OF_MOVES', ((1, 0),))

    def test_the_plat_of_a_grid_has_its_own_numbers(self):
        """The plats of these two grids number the components in different orders. Their polynomials would agree if
        the numbers of the plats were used."""
        grids = [atlas_grid(name) for name in ('m(L9n17)_1', 'm(L9n17)_2')]
        self.assertNotEqual(*[link_equivalence.numbered_plat(grid).components for grid in grids])
        self.assertAnswer(*grids, 'different', 'LINEARIZED_POLYNOMIALS')

    def test_further_stabilizations(self):
        six, seven = [[diagram(grid) for grid in grids] for grids in (SIX, SEVEN)]
        orders = ((0, 1), (1, 0))
        self.assertAnswer(*six, 'same', 'CHAIN_OF_MOVES', orders, max_stabilizations=0)
        self.assertAnswer(*seven, 'undecided', 'NO_CHAIN', ((0, 1),), max_stabilizations=0)
        self.assertAnswer(*seven, 'same', 'CHAIN_OF_MOVES', ((0, 1),), max_stabilizations=1)
        self.assertAnswer(*seven, 'undecided', 'LIMIT_REACHED', ((0, 1),), max_stabilizations=1, max_grids=1)
        # Here only the search for moves reaches the limit, and not the reduction of the grids
        self.assertAnswer(*seven, 'undecided', 'LIMIT_REACHED', ((0, 1),), max_stabilizations=1, max_grids=100)

    def test_steps_that_are_left_out(self):
        def left_out(first, **options):
            comparison = compare_legendrian_links(first, first, max_stabilizations=0, max_grids=1000, **options)
            self.assertNotEqual(comparison.verdict, 'different')
            return dict(comparison.left_out)
        self.assertEqual(left_out(plat(4, [1] * 12)), {})
        self.assertIn('10923 augmentations', left_out(plat(4, [1] * 14))['linearized polynomials'])
        self.assertIn('max_terms', left_out(plat(4, [1] * 20))['linearized polynomials'])
        self.assertIn('max_augmentations = 2', left_out(plat(4, [1, 1]), max_augmentations=2)['linearized polynomials'])
        found = compare_legendrian_links(plat(4, [1, 1]), plat(4, [1, 1]), max_augmentations=2)
        self.assertEqual((found.polynomials_limit, found.too_many_augmentations, found.too_many_terms),
                         ('max_augmentations', (3, -1, 2), None))
        found = compare_legendrian_links(plat(4, [1, 1]), plat(4, [1, 1]))
        self.assertEqual((found.polynomials_limit, found.too_many_augmentations), (None, None))
        self.assertIn('rotation number', left_out(plat(4, [1, 1, 2]))['linearized polynomials'])
        self.assertIn('18 strands', left_out(plat(18, [1, 3, 5, 7, 9, 11, 13]))['Jones polynomials'])
        self.assertNotIn('Jones polynomials', left_out(plat(16, [1, 3, 5, 7, 9, 11])))

    def test_refused(self):
        hopf = plat(4, [1, 1])
        unlink_7 = plat(14, [])
        with mock.patch.object(link_equivalence, 'permutations', side_effect=AssertionError('orders were listed')):
            for pair in ((hopf, unlink_7), (unlink_7, hopf), (unlink_7, unlink_7)):
                with self.assertRaisesRegex(ValueError, 'at most 6 components'):
                    compare_legendrian_links(*pair)
        for pair in ((hopf, plat(4, [1, 1, 1])), (plat(4, [1, 1, 1]), hopf)):
            with self.assertRaisesRegex(ValueError, 'compare_legendrian_knots'):
                compare_legendrian_links(*pair)
        with self.assertRaisesRegex(ValueError, '1-handles'):
            compare_legendrian_links(hopf, PlatDiagram(4, [1, 1], num_strands_per_handle=[2], lazy_disks=True))
        with self.assertRaises(TypeError):
            compare_legendrian_links(hopf, SIX[0])
        for name, values in (('max_stabilizations', (-1, 1.5, True)), ('max_grids', (0, None)),
                             ('max_augmentations', (0, -3, '1'))):
            for value in values:
                with self.assertRaisesRegex(ValueError, name):
                    compare_legendrian_links(hopf, hopf, **{name: value})

    def test_size_of_the_grids(self):
        """The size is checked after step 1 and before step 2."""
        n = 254
        large = GridDiagram.from_xo([*range(1, n + 1)], [*range(2, n - 1), 1, n, n - 1])
        self.assertEqual(sorted(_components(large).columns), [2, n - 2])
        with mock.patch.object(link_equivalence, '_jones_polynomial', side_effect=AssertionError), \
                mock.patch.object(link_equivalence, 'numbered_plat', side_effect=AssertionError):
            with self.assertRaisesRegex(ValueError, 'size 256'):
                compare_legendrian_links(large, large, max_stabilizations=2)
            with self.assertRaises(AssertionError):
                compare_legendrian_links(large, large, max_stabilizations=1)
            self.assertAnswer(large, plat(4, [1, 1]), 'different', 'CLASSICAL_INVARIANTS', max_stabilizations=2)

    def test_needed_size(self):
        """It depends on the orientations, since the orders that fit do."""
        first = plat(6, [4, 2, 1], [False, True])
        sizes = [needed_size(first, plat(6, [0, 4, 1], flips)) for flips in product((False, True), repeat=2)]
        self.assertEqual(sizes, [None, 7, 8, None])
        self.assertIsNone(needed_size(plat(4, [1, 1]), plat(6, [0, 0, 4])))    # 2 and 3 components
        with self.assertRaisesRegex(ValueError, 'this is a knot'):
            needed_size(plat(4, [1, 1, 1]), plat(4, [1, 1]))

    def test_needed_size_is_the_one_of_the_search(self):
        """compare_legendrian_links raises ValueError exactly for larger sizes than the limit."""
        first, second = plat(6, [4, 2, 1], [False, True]), plat(6, [0, 4, 1], [True, False])
        for limit, further in product((7, 8, 9, 10), (0, 1, 2)):
            with (self.subTest(limit=limit, further=further),
                  mock.patch.object(link_equivalence, 'MAX_SIZE', limit),
                  mock.patch.object(link_equivalence, 'numbered_plat', side_effect=AssertionError)):
                raised = ValueError if needed_size(first, second) + further > limit else AssertionError
                with self.assertRaises(raised):
                    compare_legendrian_links(first, second, max_stabilizations=further)

    def test_the_given_diagrams_stay_as_they_were(self):
        pd = PlatDiagram(4, [1, 1], aug_fill_na=0, lazy_lch=False)
        grid = diagram(SIX[0])
        dga, components = pd.lch_dga, [list(component) for component in grid.components]
        compare_legendrian_links(pd, plat(4, [1, 1]))
        compare_legendrian_links(grid, grid)
        self.assertIs(pd.lch_dga, dga)
        self.assertEqual((pd.front_crossings, pd.aug_fill_na, pd.orientation_flips), ([1, 1], 0, None))
        self.assertEqual(grid.components, components)


class TestRandomLinks(unittest.TestCase):
    def test_the_drawing_does_not_change_the_answer(self):
        """The same link redrawn, with its components listed in another order, and as a plat made from the grid."""
        rng, n_same = random.Random(2026), 0
        for k in range(24):
            pd = random_link(rng, 2 + k % 2, n_crossings=(2, 7), rot_0=k % 4 < 2)
            grid = redrawn(link_grid(pd), rng, rng.randint(0, 2), rng.randint(5, 20))
            other = diagram(grid)
            components = list(other.components)
            rng.shuffle(components)
            other = GridDiagram(components)
            drawn_as_plat = PlatDiagram.from_grid(grid=other.components, lazy_disks=True)
            # from_grid can turn components around, so its plat is compared with the grid of the same orientations
            for first, second in ((pd, other), (drawn_as_plat, drawn_as_plat.to_grid())):
                comparison = compare_legendrian_links(first, second, max_stabilizations=0, max_grids=300)
                self.assertNotEqual(comparison.verdict, 'different')
                if comparison.verdict == 'same':
                    n_same += 1
                    self.assertTrue(check_link_chain(first, second, comparison.chain))
        self.assertGreater(n_same, 12)

    def test_exchanging_the_links(self):
        rng, verdicts = random.Random(8), set()
        links = [random_link(rng, 2, (4, 6), (2, 6)) for _ in range(60)]
        pairs = [pair for pair in combinations(links, 2)
                 if _fitting_orders(*[_components(pd.to_grid()) for pd in pair])][:25]
        for first, second in [*pairs, (atlas_grid('L6a1_1'), atlas_grid('L6a1_2')),
                              (diagram(SEVEN[0]), GridDiagram(diagram(SEVEN[1]).components[::-1]))]:
            there, back = (compare_legendrian_links(*pair, max_grids=300)
                           for pair in ((first, second), (second, first)))
            verdicts.add(there.verdict)
            self.assertEqual((there.verdict, there.reason), (back.verdict, back.reason))
            self.assertEqual(set(there.orders), {tuple(order.index(j) for j in range(2)) for order in back.orders})
            self.assertEqual([step for step, _ in there.left_out], [step for step, _ in back.left_out])
        self.assertEqual(verdicts, {'same', 'different', 'undecided'})


def atlas_pairs():
    """(name, name, the entry under LCH) for the pairs in a table of docs/atlas_links.md."""
    path = os.path.join(os.path.dirname(__file__), '..', 'docs', 'atlas_links.md')
    with open(path, encoding='utf-8') as file:
        section = file.read().split('### Diagrams with the same classical invariants')[1].split('\n## ')[0]
    return re.findall(r'^\| (\S+) and (\S+) \|.*\| ([^|]+) \|$', section, re.MULTILINE)


ATLAS_PAIRS = atlas_pairs()


def test_the_table_of_atlas_pairs():
    entries = [entry for _, _, entry in ATLAS_PAIRS]
    assert (len(entries), entries.count('differ')) == (52, 21)


@pytest.mark.slow
@pytest.mark.parametrize(('first', 'second', 'entry'), ATLAS_PAIRS)
def test_atlas_pairs(first, second, entry):
    """All four orientations of the second link. The orientations of the atlas are a choice, so one of them can fit."""
    grid = atlas_grid(second)
    comparisons = [compare_legendrian_links(atlas_grid(first), GridDiagram(
        [component[::-1] if flip else component for component, flip in zip(grid.components, flips, strict=True)]),
        max_grids=1_000) for flips in product((False, True), repeat=2)]
    verdicts = [comparison.verdict for comparison in comparisons]
    if entry == 'differ':
        assert verdicts == ['different'] * 4
        assert LinkReason.LINEARIZED_POLYNOMIALS in [comparison.reason for comparison in comparisons]
    else:
        assert set(verdicts) != {'different'}


if __name__ == '__main__':
    unittest.main()
