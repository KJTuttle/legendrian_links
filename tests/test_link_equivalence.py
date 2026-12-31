"""Comparing two Legendrian links by their invariants and by grid moves (link_equivalence.py)."""
import random
import unittest
from dataclasses import replace
from itertools import combinations, permutations
from unittest import mock

from legendrian_links import PlatDiagram, link_equivalence
from legendrian_links.atlas import grid as atlas_grid
from legendrian_links.grid_diagrams import GridDiagram, jones_polynomial_plat
from legendrian_links.grid_equivalence import Chain, Stabilization
from legendrian_links.grid_moves import XO, exchange_moves, normal_form, stabilize
from legendrian_links.knot_diagrams import link_grid
from legendrian_links.link_equivalence import (
    _components,
    _fitting_orders,
    _search_moves,
    _stabilized_pairs,
    check_link_chain,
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
        """The two components of the first grid have 2 and 3 columns, and those of the second one 3 and 2, in the
        orders of their first columns. The Hopf link, so both orders fit."""
        rng = random.Random(1)
        hopf = link_grid(plat(4, [1, 1]))
        smallest = _search_moves(hopf, hopf, 0, 1000).chain.links[-1].grid_2
        first = stabilize(*smallest, 1, 'NE')
        for _ in range(20):
            second = translated(first, rng)
            self.assertEqual(_search_moves(first, second, 0, 1000).outcome, 'found')
        with mock.patch.object(link_equivalence, 'reduce_grid', side_effect=lambda grid, _: mock.Mock(
                grid=grid, links=(), limit_reached=False)):
            for _ in range(20):
                self.assertEqual(_search_moves(first, translated(first, rng), 0, 1000).outcome, 'found')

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


if __name__ == '__main__':
    unittest.main()
