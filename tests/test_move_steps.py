"""The moves behind an answer, step by step (move_steps.py).

The checks here are written on their own and not with those of the module. A grid is compared by its edges: the names of
the columns and the rows in which the X's and the O's lie. A braid is compared by same_braid, and the components of its
closure are followed along the strands.
"""
import doctest
import json
import os
import random
import subprocess
import sys
import tempfile
import unittest
from concurrent.futures import ThreadPoolExecutor
from dataclasses import replace
from functools import cache, partial
from itertools import pairwise, product
from pathlib import Path
from unittest import mock

import pytest

import legendrian_links as ll
from legendrian_links import grid_diagrams, move_steps
from legendrian_links.algebra.braid_moves import half_twist, power_word
from legendrian_links.algebra.three_braids import FlypeForm
from legendrian_links.grid_diagrams import GridDiagram
from legendrian_links.grid_equivalence import (
    Chain,
    Comparison,
    Link,
    Reason,
    Stabilization as LinkStabilization,
    check_certificate,
    compare_legendrian_knots,
    find_link,
)
from legendrian_links.grid_moves import (
    CORNERS,
    destabilizations,
    exchange_class,
    exchange_moves,
    normal_form,
    stabilize,
)
from legendrian_links.knot_diagrams import knot_grid, link_grid
from legendrian_links.link_equivalence import (
    LinkComparison,
    LinkReason,
    _components,
    _fitting_orders,
    compare_legendrian_links,
)
from legendrian_links.move_steps import (
    BraidPicture,
    BraidStabilization,
    Conjugation,
    Exchange,
    FlypeMove,
    GridPicture,
    Mark,
    PlatPicture,
    Relation,
    Rewriting,
    Shift,
    ShownGrid,
    Slide,
    Stabilization,
    StabilizationRemoved,
    Turn,
    component_order,
    describe_stabilization,
    describe_steps,
    save_stabilization,
    save_steps,
    stabilization_page,
    steps_page,
    word_name,
)
from legendrian_links.transverse import (
    Braid,
    BraidMove,
    ThreeBraidReason,
    TransverseComparison,
    TransverseReason,
    compare_transverse_knots,
    decide_stabilization,
    find_braid_moves,
    grid_braid_columns,
    same_braid,
    transverse_pushoff,
)
from legendrian_links.transverse_links import (
    TransverseLinkComparison,
    TransverseLinkReason,
    _order_along,
    compare_transverse_links,
)
from test_grid_equivalence import DS_GRIDS
from test_page_scripts import NODE, PageReader
from test_transverse import HIDDEN_4, HIDDEN_5, NG_GRIDS, NG_KNOTS, present_letters, random_knot, random_knot_grids


def diagram(grid):
    return GridDiagram.from_xo(list(grid[0]), list(grid[1]))


KNOT_9_42 = diagram(DS_GRIDS['9_42 R'])
REVERSE_9_42 = diagram(DS_GRIDS['9_42 R'][::-1])
FIGURE_EIGHT_PLATS = [ll.PlatDiagram(4, [1, 2, 2, 0, 0, 1, 1], orientation_flips=[flip], lazy_disks=True)
                      for flip in (False, True)]
# The two plats of docs/comparing_knots.md, a knot of type 9_42 and its Legendrian mirror (DS, Proposition 7.1)
README_PLATS = [ll.PlatDiagram(8, crossings, lazy_disks=True) for crossings in (
    [1, 2, 3, 4, 2, 3, 5, 6, 0, 4, 1, 3, 0, 6, 4, 1, 0, 6, 5, 3, 2, 4, 3, 2, 1],
    [1, 2, 3, 4, 5, 6, 4, 5, 6, 2, 5, 3, 6, 0, 5, 2, 6, 5, 4, 6, 5, 4, 3, 2, 1])]

# The braid and the grid of type 9_44 of docs/transverse.md (Ng, arXiv:1010.0451v2, p. 31)
BRAID_9_44 = Braid(4, (-3, 1, 2, -3, -2, 3, 1, -2, -3))
GRID_9_44 = GridDiagram.from_xo([5, 8, 9, 2, 6, 1, 7, 4, 3], [9, 1, 4, 7, 8, 5, 3, 2, 6])
# The first pair of Table III of Birman and Menasco, arXiv:0802.1072v2
FLYPE_PAIR = Braid(3, (1, 1, 1, -2, -2, 1, 1, -2)), Braid(3, (1, 1, -2, -2, 1, 1, 1, -2))
# Two words for one braid
SAME_BRAID = Braid(3, (1, 2, 1, 1, 2, 2)), Braid(3, (2, 1, 2, 1, 2, 2))


def marks(picture):
    """The X's and the O's of a grid, each with the names of its column and its row."""
    return {(kind, picture.columns[c], picture.rows[row - 1])
            for kind, rows in (('X', picture.X), ('O', picture.O)) for c, row in enumerate(rows)}


def is_before_the_moves(section):
    """Whether a section is about what comes before the first move: a plat as a grid, a smaller grid, or a braid."""
    return section.name.startswith(('The first plat as', 'The second plat as', 'A smaller grid of', 'The braid of'))


def without_origins(sections):
    return tuple(section for section in sections if not is_before_the_moves(section))


def names_and_steps(sections):
    return [(section.name, len(section.steps)) for section in sections]


def without_marks(picture):
    return replace(picture, marked_columns=(), marked_rows=())


def tb_and_rot(X, O):
    grid = diagram((X, O))
    return grid.tb()[0], grid.rot()[0]


class GridChecks(unittest.TestCase):

    def check_picture(self, picture):
        n = len(picture.X)
        self.assertEqual(sorted(picture.X), list(range(1, n + 1)))
        self.assertEqual((len(set(picture.columns)), len(set(picture.rows))), (n, n))
        self.assertEqual(picture.classical, tb_and_rot(*picture.grid))
        self.assertEqual(picture.classical_minus, tb_and_rot(picture.X[::-1], picture.O[::-1]))
        # A crossing is a place inside of a vertical and of a horizontal edge
        inside = {(c, r) for c in range(1, n + 1) for r in range(1, n + 1)
                  if r in range(min(picture.X[c - 1], picture.O[c - 1]) + 1, max(picture.X[c - 1], picture.O[c - 1]))
                  and c in range(min(picture.X.index(r), picture.O.index(r)) + 2,
                                 max(picture.X.index(r), picture.O.index(r)) + 1)}
        self.assertEqual((set(picture.crossings), len(picture.crossings)), (inside, len(inside)))

    def check_exchange(self, step):
        move, before, after = step.move, step.before, step.after
        self.assertIn(after.grid, exchange_moves(*before.grid))
        self.assertEqual(marks(before), marks(after))
        names, others = ('columns', 'rows') if move.line == 'column' else ('rows', 'columns')
        old, new = list(getattr(before, names)), list(getattr(after, names))
        pair = old[move.first - 1:move.first + 1]
        self.assertEqual(new, [*old[:move.first - 1], *pair[::-1], *old[move.first + 1:]])
        self.assertEqual(getattr(before, others), getattr(after, others))
        for picture in (before, after):
            self.assertEqual(sorted(getattr(picture, f'marked_{names}')), sorted(pair))
            self.assertEqual(getattr(picture, f'marked_{others}'), ())
        # The ends in the text are those of the picture before
        for name, ends in zip(pair, move.ends, strict=True):
            other_names = getattr(before, others)
            place = 1 if move.line == 'column' else 2
            self.assertEqual(sorted(other_names.index(mark[3 - place]) + 1 for mark in marks(before)
                                    if mark[place] == name), list(ends))
        (a, b), (c, d) = move.ends
        self.assertTrue({'below': a < b < c < d, 'above': c < d < a < b, 'inside': c < a < b < d,
                         'around': a < c < d < b}[move.position])

    def check_shift(self, step):
        move, before, after = step.move, step.before, step.after
        self.assertEqual(marks(before), marks(after))
        n = len(before.X)
        for number, old, new in ((move.columns, before.columns, after.columns), (move.rows, before.rows, after.rows)):
            self.assertLessEqual(abs(number), n / 2)
            self.assertEqual([old[(place + number) % n] for place in range(n)], list(new))
        self.assertNotEqual((move.columns, move.rows), (0, 0))
        self.assertEqual(normal_form(*before.grid), normal_form(*after.grid))

    def check_stabilization(self, step, link_type):
        move = step.move
        smaller, larger = (step.after, step.before) if move.undone else (step.before, step.after)
        self.assertEqual(stabilize(*smaller.grid, move.column, move.corner), larger.grid)
        self.assertEqual((move.type, move.size, move.row), (link_type, len(smaller.X), smaller.X[move.column - 1]))
        self.assertIn(move.corner, CORNERS[link_type])
        # The four corners of the small square, read from the larger picture: the empty one is where the text says
        square = {}
        for vertical, row in (('S', move.row), ('N', move.row + 1)):
            for horizontal, column in (('W', move.column), ('E', move.column + 1)):
                x, o = larger.X[column - 1], larger.O[column - 1]
                square[vertical + horizontal] = 'X' * (x == row) + 'O' * (o == row)
        self.assertEqual(square.pop(move.corner), '')
        self.assertEqual(sorted(square.values()), ['O', 'X', 'X'])
        # One new column and one new row. Without them the names are the old ones, and every O keeps its place
        new_column, = set(larger.columns) - set(smaller.columns)
        new_row, = set(larger.rows) - set(smaller.rows)
        self.assertEqual([name for name in larger.columns if name != new_column], list(smaller.columns))
        self.assertEqual([name for name in larger.rows if name != new_row], list(smaller.rows))
        self.assertEqual({mark for mark in marks(larger) if mark[0] == 'O'} - {('O', new_column, new_row)},
                         {mark for mark in marks(smaller) if mark[0] == 'O'})
        c, r = smaller.columns[move.column - 1], smaller.rows[move.row - 1]
        self.assertEqual((smaller.marked_columns, smaller.marked_rows), ((c,), (r,)))
        self.assertEqual((set(larger.marked_columns), set(larger.marked_rows)), ({c, new_column}, {r, new_row}))

    def check_section(self, section):
        for step in section.steps:
            with self.subTest(section=section.name, move=step.move):
                for picture in (step.before, step.after):
                    self.check_picture(picture)
                if isinstance(step.move, Exchange):
                    self.check_exchange(step)
                elif isinstance(step.move, Shift):
                    self.check_shift(step)
                else:
                    self.assertIsInstance(step.move, Stabilization)
                    self.check_stabilization(step, section.link_type)
                kept = ('component_numbers' if step.before.components else
                        'classical' if section.link_type == 'I' else 'classical_minus')
                self.assertEqual(getattr(step.before, kept), getattr(step.after, kept))
        for one, other in pairwise(section.steps):
            self.assertEqual(without_marks(one.after), without_marks(other.before))
            self.assertFalse(isinstance(one.move, Shift) and isinstance(other.move, Shift), 'two shifts in a row')

    def check_names(self, *sections):
        """A name that is gone does not come back for another edge."""
        for kind in ('columns', 'rows'):
            here, gone = set(), set()
            for step in (step for section in sections for step in section.steps):
                for picture in (step.before, step.after):
                    names = set(getattr(picture, kind))
                    self.assertFalse(names & gone)
                    gone |= here - names
                    here = names

    def check_ends(self, section, first, second):
        self.assertEqual((section.steps[0].before.grid, section.steps[-1].after.grid), (first, second))


class TestGridSteps(GridChecks):

    def test_9_42_and_its_reverse(self):
        comparison = compare_legendrian_knots(KNOT_9_42, REVERSE_9_42)
        overview, section = describe_steps(KNOT_9_42, REVERSE_9_42, comparison)
        self.check_section(section)
        self.check_ends(section, knot_grid(KNOT_9_42), knot_grid(REVERSE_9_42))
        self.assertEqual([len(overview.steps), overview.text], [0, ()])
        self.assertEqual([picture for _, picture in overview.pictures],
                         [without_marks(section.steps[0].before), without_marks(section.steps[-1].after)])
        self.assertEqual(section.goal, ('Goal: the second grid', without_marks(section.steps[-1].after)))
        first, second = section.steps[:2]
        self.assertEqual(first.move, Stabilization(1, 8, 'SW', 'I', 8))
        self.assertEqual(first.text[0], "The X in column 1 and row 8 becomes a small square, where columns 1 and 2 "
                         "meet rows 8 and 9. The square gets two X’s and one O, and its southwest corner stays empty. "
                         "The grid grows from size 8 to 9.")
        self.assertEqual(second.title, 'Exchange columns 2 and 3')
        self.assertEqual(second.text[:2], (
            "The two vertical edges change places. The one in column 2 runs between rows 8 and 9, and the one in "
            "column 3 between rows 1 and 4.",
            "The edge in column 2 lies completely above the one in column 3, so the two can pass each other."))

    def test_plats(self):
        """Two plats of a figure eight knot with the two orientations. The steps start at the grid of the first one."""
        comparison = compare_legendrian_knots(*FIGURE_EIGHT_PLATS)
        overview, section = without_origins(describe_steps(*FIGURE_EIGHT_PLATS, comparison))
        self.check_section(section)
        self.check_ends(section, *map(knot_grid, FIGURE_EIGHT_PLATS))
        grid = diagram(knot_grid(FIGURE_EIGHT_PLATS[1]))
        rest = ("was turned into the grid shown here, whose front is that of the plat, up to an isotopy of the plane "
                "that keeps it a front.")
        self.assertEqual(overview.text, (f"Both diagrams were given as plats. Each {rest}",))
        for pair, which in (((FIGURE_EIGHT_PLATS[0], grid), 'first'), ((grid, FIGURE_EIGHT_PLATS[0]), 'second')):
            overview, _ = without_origins(describe_steps(*pair, compare_legendrian_knots(*pair)))
            self.assertEqual(overview.text, (f"The {which} diagram was given as a plat. It {rest}",))

    def test_theorem_4_2(self):
        comparison = compare_legendrian_knots(*README_PLATS, trivial_symmetry=True, find_steps=1)
        certificate = comparison.certificate
        overview, *sections, why = without_origins(describe_steps(*README_PLATS, comparison))
        ends = [(knot_grid(README_PLATS[0]), certificate.grid_a), (knot_grid(README_PLATS[1]), certificate.grid_b),
                (certificate.grid_a, certificate.grid_b)]
        self.assertEqual([section.link_type for section in sections], ['I', 'I', 'II'])
        for section, (first, second) in zip(sections, ends, strict=True):
            self.check_section(section)
            self.check_ends(section, first, second)
        to_a, to_b, a_to_b = sections
        # The edges keep their names from the first grid to A and on to B, and those of the second knot are others
        self.assertEqual(without_marks(to_a.steps[-1].after), without_marks(a_to_b.steps[0].before))
        names = [{name for section in part for step in section.steps for picture in (step.before, step.after)
                  for name in (*picture.columns, *picture.rows)} for part in ((to_a, a_to_b), (to_b,))]
        self.assertFalse(names[0] & names[1])
        self.check_names(to_a, a_to_b)
        self.assertIn('L− is Legendrian for the mirror image', a_to_b.text[0])
        self.assertIn('columns in reverse order', a_to_b.text[1])
        # The plan shows A and B before the steps, with the names that the edges have there
        self.assertEqual(overview.pictures, (
            ('The first grid', without_marks(to_a.steps[0].before)),
            ('Goal: the grid A', without_marks(to_a.steps[-1].after)),
            ('The second grid', without_marks(to_b.steps[0].before)),
            ('Goal: the grid B', without_marks(to_b.steps[-1].after))))
        self.assertEqual([name for name, _ in overview.routes], [section.name for section in sections])
        self.assertTrue(overview.text[0].startswith(
            'Are these two Legendrian knots the same? Both have tb = −3 and rot = 0, so these numbers do not'))
        for section, label in zip(sections, ('Goal: the grid A', 'Goal: the grid B', 'Goal: the grid B'), strict=True):
            self.assertEqual(section.goal, (label, without_marks(section.steps[-1].after)))
        self.assertEqual(([picture.grid for _, picture in why.pictures], why.steps),
                         ([certificate.grid_a, certificate.grid_b], ()))
        self.assertEqual(exchange_moves(*certificate.grid_a), [])
        self.assertTrue(why.text[2].startswith('A has no exchange move at all.'))
        self.assertIn('The user stated that it is, and the program did not check it', why.text[-1])
        # A stabilization of type II changes tb of L+
        self.assertGreater(len({step.after.classical for step in a_to_b.steps}), 1)
        self.assertIn('It keeps L−, and it changes L+', a_to_b.steps[0].text[1])

    def test_grids_that_are_a_and_b(self):
        """Without helper grids, A and B are the two given grids, and the sections to them have no steps."""
        grids = [diagram(DS_GRIDS[name]) for name in ('9_45 1R', '9_45 2R')]    # DS, Proposition 7.4
        comparison = compare_legendrian_knots(*grids, trivial_symmetry=True)
        overview, to_a, to_b, a_to_b, _ = describe_steps(*grids, comparison)
        self.assertEqual((to_a.steps, to_b.steps), ((), ()))
        self.assertIn('there is no move here', to_a.text[-1])
        self.assertEqual((to_a.goal, to_b.goal), (None, None))
        self.assertEqual([picture.grid for _, picture in overview.pictures],
                         [knot_grid(grid) for grid in grids for _ in range(2)])
        self.assertEqual([picture.grid for section in (to_a, to_b) for _, picture in section.pictures],
                         [knot_grid(grid) for grid in grids])
        self.check_section(a_to_b)
        self.check_ends(a_to_b, *map(knot_grid, grids))

    def test_larger_exchange_class(self):
        grids = [diagram(DS_GRIDS[name]) for name in ('9_45 2R', '9_45 3R')]    # DS, Proposition 7.4
        comparison = compare_legendrian_knots(*grids, trivial_symmetry=True)
        n_grids = len(exchange_class(*comparison.certificate.grid_a))
        self.assertGreater(n_grids, 1)
        *_, why = describe_steps(*grids, comparison)
        self.assertEqual(why.text[2], f'Exchange moves reach from A {n_grids} grids, up to shifts and with A itself. '
                                      'The program lists them all, and B is not among them.')

    def test_names_from_section_to_section(self):
        """A column that is gone in the section to A does not give its name to a new one on the way to B."""
        grids = [diagram(DS_GRIDS[name]) for name in ('9_45 1R', '9_45 2R')]    # DS, Proposition 7.4
        comparison = compare_legendrian_knots(*grids, trivial_symmetry=True)
        grid_a = comparison.certificate.grid_a
        detour = find_link(grid_a, grid_a, 'I', stabilizations=1).link
        comparison = replace(comparison, certificate=replace(comparison.certificate, first_to_a=(detour,)))
        _, to_a, _, a_to_b, _ = describe_steps(*grids, comparison)
        for section in (to_a, a_to_b):
            self.check_section(section)
            self.assertTrue(any(isinstance(step.move, Stabilization) for step in section.steps))
        self.check_names(to_a, a_to_b)

    def test_sentences(self):
        """The sentences for moves whose numbers are known."""
        text = move_steps._exchange_text(Exchange('row', 3, ((2, 4), (1, 7))), 'II')
        self.assertEqual(text[0], 'Exchange rows 3 and 4')
        self.assertEqual(text[1][:2], (
            "The two horizontal edges change places. The one in row 3 runs between columns 2 and 4, and the one in "
            "row 4 between columns 1 and 7.",
            "The edge in row 3 fits between the ends of the one in row 4, so the two can pass each other."))
        self.assertIn('keeps both L+ and L−', text[1][2])
        for move, sentence in ((Shift(1, 0), "Move 1 column from the left edge to the right edge."),
                               (Shift(-2, 3), "Move 2 columns from the right edge to the left edge and 3 rows from the "
                                              "bottom to the top."),
                               (Shift(0, -1), "Move 1 row from the top to the bottom.")):
            self.assertEqual(move_steps._shift_text(move, 'Why.', 'I')[1][0], sentence + ' Why.')
        title, text = move_steps._stabilization_text(Stabilization(4, 2, 'NW', 'II', 9, undone=True))
        self.assertEqual(title, 'Undo a stabilization in columns 4 and 5')
        self.assertEqual(text[0], "The small square where columns 4 and 5 meet rows 2 and 3 has two X’s and one O, and "
                         "its northwest corner is empty. It shrinks to a single X in column 4 and row 2. The grid "
                         "shrinks from size 10 to 9.")
        self.assertIn('type II, read backwards. It keeps L−, and it changes L+', text[1])

    def test_equal_grids(self):
        sections = describe_steps(KNOT_9_42, KNOT_9_42, compare_legendrian_knots(KNOT_9_42, KNOT_9_42))
        self.assertEqual([section.steps for section in sections], [()])
        self.assertEqual([picture.grid for _, picture in sections[0].pictures], [knot_grid(KNOT_9_42)] * 2)
        self.assertEqual(sections[0].text, ('The two grids are the same, so there is no move to show.',))

    def test_link_from_a_translate(self):
        """The stabilization of a link refers to its own grid, which can be a translate of the one that was given."""
        comparison = compare_legendrian_knots(KNOT_9_42, REVERSE_9_42)
        X, O = knot_grid(KNOT_9_42)
        moved = diagram((X[3:] + X[:3], O[3:] + O[:3]))
        section = describe_steps(moved, REVERSE_9_42, comparison)[1]
        self.assertEqual(section.steps[0].move, Shift(-3, 0))
        self.assertEqual(section.steps[1].move, Stabilization(1, 8, 'SW', 'I', 8))
        self.check_section(section)
        self.check_ends(section, knot_grid(moved), knot_grid(REVERSE_9_42))

    def test_translate(self):
        """A grid and a translate of it differ by one shift."""
        X, O = knot_grid(KNOT_9_42)
        for columns, rows, shift in ((1, 0, Shift(1, 0)), (6, 3, Shift(-2, 3)), (0, 5, Shift(0, -3))):
            moved = diagram([[(row - 1 - rows) % 8 + 1 for row in (*a[columns:], *a[:columns])] for a in (X, O)])
            _, section = describe_steps(KNOT_9_42, moved, compare_legendrian_knots(KNOT_9_42, moved))
            self.assertEqual([step.move for step in section.steps], [shift])
            self.check_section(section)
            self.check_ends(section, knot_grid(KNOT_9_42), knot_grid(moved))


def random_link(rng, grid, link_type, n_first, n_second, n_moves):
    """A link from a grid: n_first stabilizations at any columns, up to n_moves exchange moves, and then n_second
    stabilizations undone. None if there are not so many that can be undone."""
    first, here = [], grid
    for _ in range(n_first):
        first.append(LinkStabilization(rng.randrange(len(here.X)) + 1, rng.choice(CORNERS[link_type])))
        here = stabilize(*here, *first[-1])
    path = [normal_form(*here)]
    for _ in range(n_moves):
        moves = exchange_moves(*path[-1])
        if moves:
            path.append(normal_form(*rng.choice(moves)))
    here, second = path[-1], []
    for k in range(n_second):
        # The second grid is made larger step by step, so only the last result may be a translate of the grid needed
        found = [smaller for smaller in destabilizations(*here, link_type)
                 if k == 0 or stabilize(*smaller.grid, smaller.column, smaller.corner) == here]
        if not found:
            return None
        here, column, corner = rng.choice(found)
        second.insert(0, LinkStabilization(column, corner))
    return Link(link_type, grid, here, tuple(first), tuple(second), tuple(path))


class TestRandomChains(GridChecks):
    """Chains that no comparison would make: stabilizations at any column, and two of them on one side."""

    def test_random_links(self):
        rng = random.Random(3)
        seen = {'across the border': 0, 'two undone': 0, 'two made': 0}
        for name in ('9_42 R', '9_43 1R', '9_44 1R'):
            for _ in range(12):
                links, here = [], DS_GRIDS[name]
                for _ in range(2):
                    link = random_link(rng, here, 'I', rng.randrange(1, 3), rng.randrange(1, 3), 12)
                    if link is not None:
                        links.append(link)
                        here = link.grid_2
                first, second = diagram(DS_GRIDS[name]), diagram(here)
                comparison = Comparison('same', Reason.CHAIN_OF_LINKS, Chain(tuple(links)))
                self.assertTrue(check_certificate(first, second, comparison))
                sections = describe_steps(first, second, comparison)
                if len(sections) == 1:
                    continue
                self.check_section(sections[1])
                self.check_ends(sections[1], DS_GRIDS[name], here)
                seen['two undone'] += any(len(link.stabilizations_2) == 2 for link in links)
                seen['two made'] += any(len(link.stabilizations_1) == 2 for link in links)
                seen['across the border'] += any('side by side' in step.text[0] for step in sections[1].steps)
        self.assertGreater(min(seen.values()), 0, seen)

    def test_type_ii(self):
        """Links of type II keep tb and rot of L-, and change those of L+."""
        rng, changed, undone = random.Random(5), 0, 0
        for name in ('9_42 R', '9_43 1R'):
            for _ in range(15):
                link = random_link(rng, DS_GRIDS[name], 'II', 2, rng.randrange(3), 10)
                if link is None:
                    continue
                start = move_steps._drawn(link.grid_1, 0)
                section, end, _ = move_steps._grid_section('A to B', (), start, (link,), link.grid_2, 'B', 'II',
                                                            start.size)
                if section.steps:
                    self.check_section(section)
                self.assertEqual(end.grid, link.grid_2)
                changed += len({step.after.classical for step in section.steps}) > 1
                undone += len(link.stabilizations_2) == 2
        self.assertGreater(min(changed, undone), 0)

    def test_backwards(self):
        """The same chains read backwards, so that two stabilizations are undone in the right order."""
        rng = random.Random(4)
        for name in ('9_42 R', '9_44 1R'):
            for _ in range(8):
                link = random_link(rng, DS_GRIDS[name], 'I', 2, 0, 5).reversed()
                first, second = diagram(link.grid_1), diagram(link.grid_2)
                comparison = Comparison('same', Reason.CHAIN_OF_LINKS, Chain((link,)))
                self.assertTrue(check_certificate(first, second, comparison))
                section = describe_steps(first, second, comparison)[1]
                self.check_section(section)
                self.check_ends(section, link.grid_1, link.grid_2)
                self.assertEqual([step.move.undone for step in section.steps if isinstance(step.move, Stabilization)],
                                 [True, True])


def carried(names, word):
    """Names of the strands at the left edge, taken along the strands to the right edge."""
    strands = dict(enumerate(names, 1))
    for i in map(abs, word):
        strands[i], strands[i + 1] = strands[i + 1], strands[i]
    return tuple(strands[place] for place in range(1, len(names) + 1))


def inverse(word):
    return tuple(-k for k in reversed(word))


class BraidChecks(unittest.TestCase):

    def check_picture(self, picture):
        n, word = picture.n_strands, picture.word
        # The closure joins the ends of the strands, so a component has one name, and other components have others
        self.assertEqual(carried(picture.components, word), picture.components)
        self.assertEqual(len(set(picture.components)), Braid(n, word).n_components)
        # The strands of each crossing are at the places of the letter, and the one that goes down is over if it is
        # positive
        here = list(range(1, n + 1))
        for letter, (upper, lower, over) in zip(word, picture.crossings, strict=True):
            i = abs(letter)
            self.assertEqual(here[i - 1:i + 1], [upper, lower])
            self.assertEqual(over, upper if letter > 0 else lower)
            here[i - 1:i + 1] = lower, upper
        # The self-linking number of a component is that of the braid of its strands alone
        for name, number in picture.self_linking_numbers.items():
            strands = {strand for strand, other in enumerate(picture.components, 1) if other == name}
            own = [letter for letter, crossing in zip(word, picture.crossings, strict=True)
                   if {crossing.upper, crossing.lower} <= strands]
            self.assertEqual(number, sum(1 if letter > 0 else -1 for letter in own) - len(strands))
        total = sum(picture.self_linking_numbers.values()) + 2 * sum(picture.linking_numbers.values())
        self.assertEqual(total, Braid(n, word).self_linking)

    def check_step(self, step):
        move, before, after = step.move, step.before, step.after
        for picture in (before, after):
            self.check_picture(picture)
        self.assertEqual(before.self_linking_numbers, after.self_linking_numbers)
        self.assertEqual(before.linking_numbers, after.linking_numbers)
        n, word = before.n_strands, before.word
        marked = [[picture.word[place - 1] for mark in picture.marks for place in mark.places]
                  for picture in (before, after)]
        if isinstance(move, Relation):
            self.assertTrue(same_braid(Braid(n, word), Braid(after.n_strands, after.word)))
            self.assertEqual((tuple(marked[0]), tuple(marked[1])), (move.old, move.new))
            self.assertIn((len(move.old), len(move.new)), ((0, 2), (2, 0), (2, 2), (3, 3)))
            # Without the marked letters the words are the same, cut at the same place
            rests = [[letter for place, letter in enumerate(picture.word, 1)
                      if not any(place in mark.places for mark in picture.marks)] for picture in (before, after)]
            self.assertEqual(rests[0], rests[1])
            self.assertEqual(word[:move.place - 1], after.word[:move.place - 1])
            self.assertEqual(before.components, after.components)
        elif isinstance(move, Slide):
            cut = move.number % len(word)
            self.assertEqual(after.word, word[cut:] + word[:cut])
            self.assertEqual(after.components, carried(before.components, word[:cut]))
            self.assertEqual(marked[0], marked[1])
            few = abs(move.number)
            self.assertLessEqual(2 * few, len(word))
            first, last = tuple(range(1, few + 1)), tuple(range(len(word) - few + 1, len(word) + 1))
            self.assertEqual([picture.marks[0].places for picture in (before, after)],
                             [first, last] if move.number > 0 else [last, first])
        elif isinstance(move, Turn):
            twist = half_twist(n)
            self.assertTrue(same_braid(Braid(n, (*inverse(twist), *word, *twist)), Braid(n, after.word)))
            self.assertEqual(after.components, carried(before.components, twist))
        elif isinstance(move, Conjugation):
            self.assertTrue(same_braid(Braid(n, (*inverse(move.by), *word, *move.by)), Braid(n, after.word)))
            self.assertEqual(after.components, carried(before.components, move.by))
        elif isinstance(move, Rewriting):
            self.assertTrue(same_braid(Braid(n, word), Braid(n, after.word)))
            self.assertEqual(before.components, after.components)
        elif isinstance(move, BraidStabilization):
            smaller, larger = (after, before) if move.undone else (before, after)
            m = smaller.n_strands
            self.assertEqual((move.n_strands, larger.n_strands, larger.word), (m, m + 1, (*smaller.word, m)))
            self.assertEqual(larger.components[:-1], smaller.components)
            self.assertEqual(marked, [[m], []] if move.undone else [[], [m]])
        else:
            self.assertIsInstance(move, FlypeMove)
            self.check_flype(step)

    def check_flype(self, step):
        u, v, w, e = step.move.form
        blocks = {'u': power_word(1, u), 'v': power_word(2, v), 'w': power_word(1, w), 'ε': power_word(2, e)}
        for picture, order in ((step.before, 'uvwε'), (step.after, 'wvuε')):
            self.assertEqual([mark.label for mark in picture.marks], list(order))
            self.assertEqual([tuple(picture.word[place - 1] for place in mark.places) for mark in picture.marks],
                             [blocks[label] for label in order])
            self.assertEqual(picture.word, sum((blocks[label] for label in order), ()))

    def check_sections(self, first, second, sections):
        """Check all steps, and that both ways, by single moves and by main steps, lead from the first shortened braid
        to the second one. Returns the kinds of the moves."""
        overview, *others = without_origins(sections)
        (_, start), (_, end) = overview.pictures
        self.assertEqual((overview.steps, start.braid, end.braid), ((), first.shortened(), second.shortened()))
        for way in ([section.steps for section in others], [section.main or section.steps for section in others]):
            steps = [step for steps in way for step in steps]
            for step in steps:
                with self.subTest(move=step.move, word=step.before.word):
                    self.check_step(step)
            pictures = [start, *(picture for step in steps for picture in (step.before, step.after)), end]
            for one, other in zip(pictures[::2], pictures[1::2], strict=True):
                self.assertEqual(replace(one, marks=()), replace(other, marks=()))
        return [type(step.move) for section in others for step in section.steps]

    def check_order(self, sections, order):
        """Component i of the first braid is component order[i] of the second one."""
        (_, start), (_, end) = sections[0].pictures
        self.assertEqual(start.components, start.braid.strand_components)
        self.assertEqual(tuple(order[name] for name in end.components), end.braid.strand_components)


class TestBraidSteps(BraidChecks):

    def test_9_44(self):
        """The braid and the grid of docs/transverse.md, which are not conjugate (Ng, p. 31)."""
        comparison = compare_transverse_knots(BRAID_9_44, GRID_9_44)
        sections = without_origins(describe_steps(BRAID_9_44, GRID_9_44, comparison))
        self.check_sections(BRAID_9_44, transverse_pushoff(GRID_9_44), sections)
        self.assertEqual([section.name for section in sections[1:]],
                         ['Conjugation', 'Stabilization', 'Conjugation', 'Destabilization', 'Conjugation'])
        for section in sections[1:]:
            self.assertFalse(any(isinstance(step.move, Conjugation | Rewriting) for step in section.steps))
        self.assertIn('was given as a grid. It stands for its transverse pushoff, which is the closure of the braid '
                      + word_name(transverse_pushoff(GRID_9_44).word), sections[0].text[0])

    def test_conjugation_alone(self):
        first, second = Braid(3, (1, 1, 2, 2, 1, 2)), Braid(3, (2, 1, 1, 2, 2, 1))
        comparison = compare_transverse_knots(first, second)
        self.assertEqual(comparison.reason.name, 'CONJUGATE_BRAIDS')
        sections = describe_steps(first, second, comparison)
        self.assertEqual(self.check_sections(first, second, sections), [Slide])
        step, = sections[1].steps
        self.assertEqual((step.move, step.title), (Slide(-1), 'Slide 1 crossing around'))
        self.assertTrue(step.text[0].startswith('Slide the last crossing around the closed braid to the beginning'))
        main, = sections[1].main
        self.assertEqual(main.move, Conjugation(comparison.conjugacy.by.word))

    def test_different_numbers_of_strands(self):
        """The search for a chain shows a knot on 3 strands and on 2. Only one of the braids is shortened already."""
        first, second = Braid(3, (1, 2, 2, 2, -1, 2)), Braid(2, (1, 1, 1))
        comparison = compare_transverse_knots(first, second)
        self.assertEqual(comparison.reason.name, 'BRAID_MOVES')
        sections = describe_steps(first, second, comparison)
        kinds = self.check_sections(first, second, sections)
        self.assertEqual(kinds.count(BraidStabilization), 1)
        self.assertEqual(sections[-1].steps[-1].title, 'Remove the last strand with σ₂')

    def test_negative_flype(self):
        """BM2, Table III, the first row, as it is and with the braids conjugated."""
        first, second = FLYPE_PAIR
        kinds, names = [], []
        for by_1, by_2 in (((), ()), ((2, 1, -2), ()), ((1, 2), (2, 2)), ((1, 1), (1, 2, 2))):
            braids = [Braid(3, (*inverse(by), *braid.word, *by)) for braid, by in ((first, by_1), (second, by_2))]
            comparison = compare_transverse_knots(*braids)
            self.assertEqual(comparison.reason.name, 'NEGATIVE_FLYPE')
            sections = describe_steps(*braids, comparison)
            kinds.append(self.check_sections(*braids, sections))
            names.append(' '.join(section.name for section in sections[1:]))
            flypes = [step for section in sections for step in section.steps if isinstance(step.move, FlypeMove)]
            self.assertEqual(len(flypes), 1)
            self.assertIn('not a transverse isotopy', flypes[0].warning)
            self.assertIn('arXiv:0802.1072v2, Theorem 3', flypes[0].warning)
            self.assertEqual(flypes[0].text[1], (
                'This flype keeps the knot type (Birman and Menasco, arXiv:0802.1072v2, Theorem 3).'))
            self.assertFalse(any(step.warning for section in sections for step in section.steps if step not in flypes))
        self.assertEqual(kinds[0], [FlypeMove])
        self.assertEqual(flypes[0].text[0].split(' and ε')[0], 'The word is σ₁ᵘ σ₂ᵛ σ₁ʷ σ₂ᵋ with u = 3, v = −2, w = 2')
        self.assertEqual(names, ['Flype', 'Conjugation Flype', *['Conjugation Flype Conjugation'] * 2])

    def test_no_moves(self):
        trefoil = Braid(2, (1, 1, 1))
        for first, second, sentence in ((trefoil, trefoil, 'The two braids are the same'),
                                        (*SAME_BRAID, 'words for the same braid')):
            for compare in (compare_transverse_knots, compare_transverse_links):
                comparison = compare(first, second)
                self.assertEqual(comparison.verdict, 'same')
                sections = describe_steps(first, second, comparison)
                self.assertEqual(len(sections), 1)
                self.assertEqual([picture.braid for _, picture in sections[0].pictures], [first, second])
                self.assertIn(sentence, sections[0].text[-1])
                self.assertIn('no move between them to show', sections[0].text[-1])

    def test_shortened_braid(self):
        """The words of the braid that was given and of the shortened one are both in the first section."""
        first = Braid(4, (3, 1, 2, -1, 1, 1, 1, -3, 3))
        sections = describe_steps(first, Braid(2, (1, 1, 1)), compare_transverse_knots(first, Braid(2, (1, 1, 1))))
        text, _ = sections[0].text
        for part in ('The first braid was given as σ₃ σ₁ σ₂ σ₁⁻¹ σ₁³ σ₃⁻¹ σ₃ on 4 strands.', 'is σ₁³ on 2 strands',
                     'Shortening keeps the transverse knot'):
            self.assertIn(part, text)

    def test_plat(self):
        plat = FIGURE_EIGHT_PLATS[0]
        braid = transverse_pushoff(plat)
        sections = describe_steps(plat, braid, compare_transverse_knots(plat, braid))
        self.assertIn('was given as a plat. The program turned it into a grid of the same Legendrian knot',
                      sections[0].text[0])
        self.check_sections(braid, braid, sections)

    def test_two_diagrams_of_one_kind(self):
        """What was done with both diagrams is said once, with the words of both braids."""
        grids = [diagram(knot_grid(plat)) for plat in FIGURE_EIGHT_PLATS]
        longer = Braid(4, (1, 1, 2, 2, 1, 2, 3)), Braid(4, (2, 1, 1, 2, 2, 1, 3))
        larger = diagram(stabilize(*knot_grid(GRID_9_44), 3, 'SW'))    # its braid is shortened, the other one is not
        for pair, start in (
                ((GRID_9_44, larger), 'Both diagrams were given as grids.'),
                ((larger, GRID_9_44), 'Both diagrams were given as grids.'),
                (grids, 'Both diagrams were given as grids. Each stands for'),
                (FIGURE_EIGHT_PLATS, 'Both diagrams were given as plats. The program turned each into a grid'),
                (longer, 'The two braids were given as σ₁² σ₂² σ₁ σ₂ σ₃ on 4 strands and as σ₂ σ₁² σ₂² σ₁ σ₃ on 4 ')):
            overview, *_ = describe_steps(*pair, compare_transverse_knots(*pair))
            text = overview.text[0]
            self.assertTrue(text.startswith(start), text)
            given = [knot if isinstance(knot, Braid) else transverse_pushoff(knot) for knot in pair]
            shortened = [braid.shortened() for braid in given]
            place = 0
            for braid in (*given, *(short for braid, short in zip(given, shortened, strict=True) if braid != short)):
                place = text.index(f'{word_name(braid.word)} on {braid.n_strands} strands', place) + 1
            for once in ('pushoff', 'Shortening keeps', 'was given as'):
                self.assertFalse(any(once in other for other in overview.text[1:]))
                self.assertLessEqual(text.count(once), 1)
            changed = [braid != short for braid, short in zip(given, shortened, strict=True)]
            what = {(True, True): 'both braids', (True, False): 'the first braid', (False, True): 'the second braid'}
            self.assertEqual('Shortening keeps' in text, any(changed))
            if any(changed):
                self.assertIn(f'The program shortened {what[tuple(changed)]} before it compared.', text)

    def test_limit(self):
        """Without a path of single moves a conjugation is one step, and the section says so."""
        first, second = BRAID_9_44, GRID_9_44
        comparison = compare_transverse_knots(first, second)
        with mock.patch.object(move_steps, 'MAX_PICTURE_WORDS', 3):
            sections = without_origins(describe_steps(first, second, comparison))
        kinds = self.check_sections(first, transverse_pushoff(second), sections)
        self.assertEqual(kinds.count(Conjugation), 3)
        for section in sections[1:]:
            if section.name == 'Conjugation':
                self.assertEqual((section.text, section.main), ((move_steps.NOT_FOUND,), ()))
        # The braid c is in the sentence, with the number of its crossings
        by = next(move.by for move in comparison.moves if move.by is not None)
        self.assertIn(f'Here c = {word_name(by.word)}, which has {len(by.word)} crossings.',
                      sections[1].steps[0].text[0])


class TestLinkSteps(BraidChecks):

    def check_links(self, first, second):
        comparison = compare_transverse_links(first, second, primes=())
        self.assertEqual(comparison.verdict, 'same')
        sections = describe_steps(first, second, comparison)
        kinds = self.check_sections(first, second, sections)
        self.check_order(sections, comparison.order)
        return comparison, sections, kinds

    def test_two_components(self):
        comparison, sections, kinds = self.check_links(Braid(3, (1, 1, 2, 2, 2)), Braid(3, (1, 2, 2, 2, 1)))
        self.assertEqual((comparison.order, kinds), ((1, 0), [Slide]))
        self.assertIn('A is number 0 of the first braid and number 1 of the second, B is number 1 of the first braid '
                      'and number 0 of the second.', sections[0].text[-1])

    def test_three_components(self):
        """sigma_2^2 and sigma_1^2 on 3 strands. Turning the braid over leads from one word to the other, but only with
        a slide do the components go where the conjugating braid of the answer sends them."""
        first, second = Braid(3, (2, 2)), Braid(3, (1, 1))
        comparison, sections, kinds = self.check_links(first, second)
        self.assertEqual((comparison.order, sorted(kind.__name__ for kind in kinds)), ((2, 0, 1), ['Slide', 'Turn']))
        # In one step the components follow the conjugating braid too
        with mock.patch.object(move_steps, 'MAX_PICTURE_WORDS', 2):
            sections = describe_steps(first, second, comparison)
        self.assertEqual(self.check_sections(first, second, sections), [Conjugation])
        self.check_order(sections, comparison.order)
        self.assertEqual(sections[1].text, (move_steps.NOT_FOUND,))

    def test_other_order(self):
        """A slide of one crossing leads from sigma_2 sigma_1^2 sigma_2 to sigma_1^2 sigma_2^2. But it sends the
        components elsewhere than the answer says. So this way must not be shown, and neither for the longer words."""
        first, second = Braid(3, (2, 1, 1, 2)), Braid(3, (1, 1, 2, 2))
        comparison, _, kinds = self.check_links(first, second)
        slid = carried(first.strand_components, first.word[:1])
        self.assertEqual((comparison.order, second.strand_components), ((2, 0, 1), (0, 1, 2)))
        self.assertNotEqual(tuple(comparison.order[name] for name in slid), second.strand_components)
        self.assertEqual(kinds, [Turn, Slide])
        for words in (((2, 1, 1, -2, 1, 1), (1, 1, -2, 1, 1, 2)), ((-2, 1, -2, -2, -1, -2), (-1, -2, -2, 1, -2, -2)),
                      ((-1, -2, -1, -2, 1, 2), (1, 2, -1, -2, -1, -2))):
            self.check_links(*(Braid(3, word) for word in words))

    def test_cyclic_words(self):
        """The search has one form for all rotations of a word, also if the word has a period."""
        for word in ((1, 1, 2, 2), (1, 2) * 3, (1, 1) * 2, (2, 2, 1, 1) * 2, (-1, 2) * 3, ()):
            components = Braid(3, word).strand_components
            forms = {move_steps._cyclic(word[k:] + word[:k], carried(components, word[:k])) for k in range(12)}
            self.assertEqual(len(forms), 1, word)

    def test_all_small_links(self):
        """Pairs of conjugate braids on 2 and 3 strands. For some of them the shortest path without the components would
        give another order."""
        rng, orders, found = random.Random(6), set(), 0
        braids = [Braid(n, word) for n, size in ((2, 2), (2, 4), (3, 2), (3, 3), (3, 4), (3, 5))
                  for word in product([k for i in range(1, n) for k in (i, -i)], repeat=size)]
        braids = [braid for braid in braids if braid.n_components > 1 and braid.shortened() == braid]
        for first in rng.sample(braids, 60):
            n, word = first.n_strands, first.word
            by = tuple(rng.choice((1, -1)) * rng.randrange(1, n) for _ in range(3))
            second = Braid(n, (*inverse(by), *word, *by)).shortened()
            if second.n_strands != n:
                continue
            comparison, _, kinds = self.check_links(first, second)
            orders.add(comparison.order)
            found += Conjugation not in kinds
        self.assertGreater(len(orders), 2)
        self.assertGreater(found, 25)

    def test_chain(self):
        """A chain of moves between links, with a stabilization."""
        a, b, c = power_word(1, 3), power_word(1, 4), power_word(2, -3)
        first, second = Braid(3, (*a, *c, *b, 2)), Braid(3, (*a, 2, *b, *c))
        self.assertEqual(first.n_components, 2)
        sections = self.sections_of_chain(first, second, find_braid_moves(first, second))
        self.assertIn(BraidStabilization, self.check_sections(first, second, sections))

    def sections_of_chain(self, first, second, chain):
        """The sections for a chain, given as an answer 'same'."""
        braids = first.shortened(), second.shortened()
        self.assertEqual(braids, (first, second))
        comparison = TransverseLinkComparison('same', TransverseLinkReason.BRAID_MOVES, braids, moves=tuple(chain),
                                              order=_order_along(first, chain))
        sections = describe_steps(first, second, comparison)
        self.check_order(sections, comparison.order)
        return sections

    def test_other_words_in_a_chain(self):
        """check_braid_moves compares braids and not words. So the word after a step can be another one than expected.
        The steps then lead to it, with every strand in its component."""
        first = Braid(3, (1, 1, 2, 1, 1, 2))
        chain = [BraidMove('stabilization', Braid(4, (1, 1, 2, 1, 1, 1, -1, 2, 3))),
                 BraidMove('destabilization', first)]
        sections = self.sections_of_chain(first, first, chain)
        self.assertEqual(self.check_sections(first, first, sections),
                         [BraidStabilization, Relation, Relation, BraidStabilization])
        self.assertEqual([type(step.move) for step in sections[1].main], [BraidStabilization, Rewriting])
        self.assertEqual([type(step.move) for step in sections[2].main], [Rewriting, BraidStabilization])

    def test_last_word_of_a_chain(self):
        """The chain ends at another word for the second braid."""
        first, second = Braid(3, (1, 1, 2, 1, 1, 2, 1)), Braid(3, (2, 1, 2, 2, 1, 2, 1))
        self.assertTrue(same_braid(first, second))
        chain = [BraidMove('conjugation', Braid(3, (1, 1, 2, 1, 1, 1, 2)), Braid(3, (1, 1, 2))),
                 BraidMove('conjugation', first, Braid(3, (-2, -1, -1)))]
        sections = self.sections_of_chain(first, second, chain)
        self.check_sections(first, second, sections)
        self.assertEqual([section.name for section in sections[1:]], ['Conjugation', 'Conjugation', 'Another word'])


class ReadPage(PageReader):
    """The page that save_steps writes, with its data."""

    def __init__(self, path):
        self.source = Path(path).read_text(encoding='utf-8')
        super().__init__(self.source)
        self.data = json.loads(self.scripts[0])

    def tags(self):
        return [element['tag'] for element in self.elements]


def picture_from(data):
    """The picture that the data of the page describes."""
    if data['kind'] == 'plat':
        return PlatPicture(data['strands'], tuple(data['places']))
    if data['kind'] == 'grid':
        parts = data['X'], data['O'], data['columns'], data['rows'], data['marked']['column'], data['marked']['row']
        grid = GridPicture(*map(tuple, parts), components=tuple(data.get('components', ())))
        if 'view' not in data:
            return grid
        return ShownGrid(grid, data['view'], tuple(map(tuple, data['numbers'])), data['splitRows'] is not None)
    return BraidPicture(data['strands'], tuple(data['word']), tuple(data['components']),
                        tuple(Mark(mark['label'], tuple(mark['places'])) for mark in data['marks']))


class PageChecks(unittest.TestCase):

    def setUp(self):
        folder = tempfile.TemporaryDirectory()
        self.addCleanup(folder.cleanup)
        self.path = Path(folder.name) / 'steps.html'

    def check_data(self, page, sections):
        """The data in the page gives the sections back, and the numbers under the pictures are right."""
        for data, section in zip(page.data['sections'], sections, strict=True):
            self.assertEqual((data['name'], tuple(data['text'])), (section.name, section.text))
            self.assertEqual([(picture['label'], picture_from(picture['picture'])) for picture in data['pictures']],
                             list(section.pictures))
            shown = [picture['picture'] for picture in data['pictures']]
            goal = data['goal'] and (data['goal']['label'], picture_from(data['goal']['picture']))
            self.assertEqual((goal, tuple(map(tuple, data['routes']))), (section.goal, section.routes))
            if data['goal']:
                shown.append(data['goal']['picture'])
            for kind in ('steps', 'main'):
                for step_data, step in zip(data[kind], getattr(section, kind), strict=True):
                    self.assertEqual((step_data['title'], tuple(step_data['text']), step_data['warning']),
                                     (step.title, step.text, step.warning))
                    self.assertEqual([picture_from(step_data[side]) for side in ('before', 'after')],
                                     [step.before, step.after])
                    shown += step_data['before'], step_data['after']
            for picture in shown:
                self.check_numbers(picture, section.link_type)

    def check_numbers(self, data, link_type):
        if data['kind'] == 'plat':
            self.assertEqual(list(map(tuple, data['crossings'])), list(picture_from(data).crossings))
        elif data.get('splitRows') is not None:
            X, O = data['X'], data['O']
            self.assertEqual(data['splitRows'], [r for r in range(1, len(X) + 1) if X.index(r) < O.index(r)])
            columns = [column for column, _ in data['crossings']]
            self.assertEqual([columns.count(c) for c in range(1, len(X) + 1)], list(map(len, present_letters(X, O))))
        elif data['kind'] == 'grid':
            X, O = data['X'], data['O']
            grid = GridDiagram.from_xo(X, O)
            if 'components' in data:
                self.check_component_numbers(data)
            else:
                self.assertEqual(data['plus'], [grid.tb()[0], grid.rot()[0]])
                mirror = GridDiagram.from_xo(X[::-1], O[::-1])
                self.assertEqual(data['minus'], [mirror.tb()[0], mirror.rot()[0]] if link_type == 'II' else None)
            # A column crosses a row if each has one end on each side of the other
            self.assertEqual({tuple(crossing) for crossing in data['crossings']}, {
                (c, r) for c, r in product(range(1, len(X) + 1), repeat=2)
                if min(X[c - 1], O[c - 1]) < r < max(X[c - 1], O[c - 1])
                and min(X.index(r), O.index(r)) + 1 < c < max(X.index(r), O.index(r)) + 1})
        else:
            braid = Braid(data['strands'], tuple(data['word']))
            self.assertEqual((data['sl'], data['name']), (braid.self_linking, word_name(braid.word)))
            self.assertEqual(sorted(data['componentSl'].values()), sorted(braid.self_linking_numbers))
            self.assertEqual(data['names'], ['ABC'[name] for name in data['components']])

    def check_component_numbers(self, data):
        """The numbers of each component of a link, found by walking along it from each column."""
        letters = dict(enumerate(data['names'], 1))
        self.assertEqual([letters[c] for c in range(1, len(data['X']) + 1)],
                         ['ABCDEF'[name] for name in data['components']])
        self.assertEqual((data['plus'], data['minus']), (None, None))
        tb_and_rot_of, linking = numbers_by_walking(data['X'], data['O'], letters)
        self.assertEqual({letter: (tb, rot) for letter, tb, rot in data['componentPlus']}, tb_and_rot_of)
        self.assertEqual({(a, b): number for a, b, number in data['linking']}, linking)

    def run_script(self, page):
        """Run the script of a page by Node on a stand-in for a browser. page_scripts/move_steps.mjs reads the drawn
        paths and checks which strand has the gap at each crossing."""
        script = Path(__file__).parent / 'page_scripts' / 'move_steps.mjs'
        return subprocess.run([NODE, str(script)], capture_output=True, text=True, encoding='utf-8', timeout=60,
                              input=json.dumps({'elements': page.elements, 'scripts': page.scripts}))

def numbers_by_walking(X, O, letters):
    """(tb, rot) of each component of the front of a grid, and the linking number of each two, by their letters.

    letters has the letter of each column. This is a second method: the signs of the crossings come from the directions
    of the two edges, and the cusps from the corners. The front is the grid turned by 45 degrees, so NW corners are left
    cusps and SE corners are right cusps. The writhe of the front is the negative of that of the grid, whose vertical
    edges pass over."""
    n = len(X)
    names = sorted(set(letters.values()))
    crossings = dict.fromkeys(product(names, repeat=2), 0)
    cusps = {name: {'down': 0, 'up': 0} for name in names}
    for c in range(1, n + 1):
        x, o = X[c - 1], O[c - 1]
        up = 1 if o > x else -1
        for r in range(min(x, o) + 1, max(x, o)):
            start, end = O.index(r) + 1, X.index(r) + 1
            if min(start, end) < c < max(start, end):
                right = 1 if end > start else -1
                # The strands in the front go right-down for a row to the right and right-up for a column that goes up
                crossings[letters[c], letters[end]] += up * right
        # A corner is a cusp if its row goes east and its column south, or west and north
        for here, other, leaves in ((x, o, True), (o, x, False)):
            row_end = (O if here == x else X).index(here) + 1
            east, south = row_end > c, other < here
            if east == south:
                # The column leaves the X, and it enters the O. Down in the front is down or to the right in the grid
                goes_down = south == leaves
                cusps[letters[c]]['down' if goes_down else 'up'] += 1
    tb_and_rot_of = {}
    for name in names:
        n_cusps = cusps[name]['down'] + cusps[name]['up']
        tb_and_rot_of[name] = (-crossings[name, name] - n_cusps // 2, (cusps[name]['down'] - cusps[name]['up']) // 2)
    return tb_and_rot_of, {(a, b): -(crossings[a, b] + crossings[b, a]) // 2 for a in names for b in names if a < b}


def plat(n_strands, crossings, flips=None):
    return ll.PlatDiagram(n_strands, crossings, orientation_flips=flips, lazy_disks=True)


# Two plats of the same Legendrian link, max_stabilizations, and the component of the second link for each component of
# the first one
SAME_LINKS = {
    'Hopf': (plat(4, [1, 1]), plat(6, [1, 0, 3, 2, 3, 2, 1], [True, False]), 0, (0, 1)),
    'two unknots': (plat(6, [3, 3, 3]), plat(6, [1, 1, 1], [False, True]), 0, (1, 0)),
    'by hand': (plat(6, [4, 2], [False, False, True]), plat(6, [2, 4], [False, True, False]), 0, (0, 2, 1)),
    'three': (plat(6, [2, 4, 4]), plat(6, [0, 0, 4]), 0, (1, 2, 0)),
    'stabilized': (plat(6, [1, 1, 1, 0]), plat(6, [0, 1, 2, 3, 0, 3, 1, 3]), 1, (0, 1)),
}


@cache
def compared(name):
    """The two plats with this name, and their comparison."""
    first, second, further, _ = SAME_LINKS[name]
    return first, second, compare_legendrian_links(first, second, max_stabilizations=further, max_grids=20_000)


class TestLegendrianLinkSteps(PageChecks, GridChecks):

    def check_link(self, first, second, comparison):
        """The sections of a 'same', and the order of the components, found from the letters of the pictures."""
        sections = describe_steps(first, second, comparison)
        self.assertEqual([section.name for section in sections],
                         ['The two grids', 'From the first grid to the second'][:len(sections)])
        start, end = (picture for _, picture in sections[0].pictures)
        self.assertEqual((start.grid, end.grid), (link_grid(first), link_grid(second)))
        for section in sections[1:]:
            self.check_section(section)
            self.check_names(section)
            self.check_ends(section, start.grid, end.grid)
            self.assertEqual(without_marks(section.steps[0].before), start)
            self.assertEqual(without_marks(section.steps[-1].after), end)
            letters = {}
            for step in section.steps:
                for picture in (step.before, step.after):
                    for name, letter in zip(picture.columns, picture.components, strict=True):
                        self.assertEqual(letters.setdefault(name, letter), letter)    # an edge keeps its letter
        # The components of the two given diagrams, by the letters: tb and rot of the plats themselves
        order = component_order(first, second, comparison)
        for diagram_, picture, number_of in ((first, start, range(len(order))), (second, end, order)):
            numbers, linking = numbers_by_walking(*picture.grid, dict(enumerate(picture.components, 1)))
            self.assertEqual(picture.component_numbers, (numbers, linking))
            grid = diagram_.to_grid() if isinstance(diagram_, ll.PlatDiagram) else diagram_
            for name, number in enumerate(number_of):
                self.assertEqual({column for column, _ in grid.components[number]},
                                 {column for column, other in enumerate(picture.components) if other == name})
                self.assertEqual((grid.tb()[number], grid.rot()[number]), numbers[name])
        self.assertIn(order, _fitting_orders(*(_components(
            diagram_.to_grid() if isinstance(diagram_, ll.PlatDiagram) else diagram_) for diagram_ in (first, second))))
        return sections, order

    def test_known_links(self):
        for name, (*_, order) in SAME_LINKS.items():
            with self.subTest(name=name):
                first, second, comparison = compared(name)
                sections, found = self.check_link(first, second, comparison)
                self.assertEqual(found, order)
                self.assertTrue(sections[1].steps)
                text = sections[0].text[-1]
                self.assertTrue(text.startswith(f'The link has {len(order)} components. Each keeps its letter and its '
                                                f'colour through all steps'))
                self.assertTrue(text.endswith(', '.join(
                    f"{'ABC'[k]} is number {k} of the first link and number {order[k]} of the second"
                    for k in range(len(order))) + '.'))
                self.assertIn('Both diagrams were given as plats. Each was turned into the grid shown here',
                              sections[0].text[0])

    def test_every_kind_of_move(self):
        kinds = {type(step.move) for name in SAME_LINKS for step in describe_steps(*compared(name))[1].steps}
        self.assertEqual(kinds, {Shift, Exchange, Stabilization})

    def test_sentences(self):
        """They speak of a link, name the component of a stabilization, and cite the paper about links."""
        for name in SAME_LINKS:
            for step in describe_steps(*compared(name))[1].steps:
                self.assertTrue(step.text[-1].endswith(
                    'the Legendrian link (Ng and Thurston, arXiv:0812.3665v2, Proposition 2'
                    f"{' and Table 1' * isinstance(step.move, Stabilization)})."), step.text[-1])
                self.assertNotIn('knot', ' '.join((step.title, *step.text)))
                if isinstance(step.move, Stabilization):
                    smaller = step.after if step.move.undone else step.before
                    letter = 'ABC'[smaller.components[step.move.column - 1]]
                    self.assertIn(f'It is made on component {letter} and keeps', step.text[-1])

    def test_equal_grids(self):
        first = plat(6, [2, 4, 4])
        sections, order = self.check_link(first, first, compare_legendrian_links(first, first, max_grids=3_000))
        self.assertEqual((len(sections), order), (1, (0, 1, 2)))
        self.assertEqual(sections[0].text[-1], 'The two grids are the same, so there is no move to show.')

    def test_grids_as_diagrams(self):
        """The numbers are those of grid.components, also if they are not in the order of the first columns."""
        first, second = (SAME_LINKS['three'][k].to_grid() for k in (0, 1))
        turned = GridDiagram(second.components[::-1])
        for goal, order in ((second, (1, 2, 0)), (turned, (1, 0, 2))):
            _, found = self.check_link(first, goal, compare_legendrian_links(
                first, goal, max_stabilizations=0, max_grids=20_000))
            self.assertEqual(found, order)

    def test_random_links(self):
        """The order from the letters against the orders in which tb, rot and lk of the plats agree. If only one of
        these is left, it decides."""
        rng, decided, seen = random.Random(10), 0, set()
        while decided < 12:
            n = rng.choice((4, 6))
            crossings = [rng.randrange(n - 1) for _ in range(rng.randint(2, 7))]
            first = plat(n, crossings, [rng.random() < 0.5 for _ in range(n // 2)])
            if first.n_components not in (2, 3):
                continue
            # The grid of the plat after some moves, with the components in another order
            grid = link_grid(first)
            for k in range(12):
                if k < 2:
                    grid = stabilize(*grid, rng.randint(1, len(grid[0])), rng.choice(('NE', 'SW')))
                else:
                    grid = rng.choice(exchange_moves(*grid) or [grid])
            second = diagram(grid)
            second = GridDiagram(rng.sample(second.components, len(second.components)))
            comparison = compare_legendrian_links(first, second, max_stabilizations=0, max_grids=3_000)
            if comparison.verdict != 'same':
                continue
            _, order = self.check_link(first, second, comparison)
            orders = _fitting_orders(_components(first.to_grid()), _components(second))
            if len(orders) == 1:
                self.assertEqual([order], orders)
                decided += 1
                seen.add(order)
        self.assertTrue(seen - {(0, 1), (1, 0)}, seen)    # also with three components
        self.assertIn((1, 0), seen)

    # --- What is noticed ---

    def test_only_the_first_component_would_refuse_right_moves(self):
        """tb and rot of the component in column 1 change with a shift."""
        for name in ('two unknots', 'by hand'):
            first, second, comparison = compared(name)
            steps = move_steps._link_steps(first, second, comparison)
            with self.assertRaisesRegex(RuntimeError, 'changes tb or rot'):
                move_steps._check_grid_section(steps.section, steps.start, steps.end)

    def test_exchanged_letters_are_noticed(self):
        """The letters of two components exchanged at one step, also if tb, rot and lk cannot tell them apart."""
        for name, (one, other) in (('Hopf', (0, 1)), ('three', (0, 1)), ('stabilized', (0, 1))):
            first, second, comparison = compared(name)
            section, start, end, _ = move_steps._link_steps(first, second, comparison)
            exchange = {one: other, other: one}

            def exchanged(picture, exchange=exchange):
                return replace(picture, components=tuple(exchange.get(name, name) for name in picture.components))

            for k, step in enumerate(section.steps):
                steps = [*section.steps[:k], replace(step, after=exchanged(step.after)),
                         *(replace(later, before=exchanged(later.before), after=exchanged(later.after))
                           for later in section.steps[k + 1:])]
                with self.subTest(name=name, step=k), self.assertRaisesRegex(RuntimeError, 'is wrong'):
                    move_steps._check_link_section(replace(section, steps=tuple(steps)), start, exchanged(end),
                                                   first.to_grid())

    def test_wrong_letters_at_the_start_are_noticed(self):
        for name in ('Hopf', 'by hand', 'three'):
            first, second, comparison = compared(name)
            right = move_steps._column_components
            grid = first.to_grid()
            for names in ({0: 1, 1: 0}, {0: 0, 1: 0}):
                wrong = tuple(names.get(k, k) for k in right(grid))
                with (self.subTest(name=name, names=names), self.assertRaises(RuntimeError), mock.patch.object(
                        move_steps, '_column_components', side_effect=[wrong, *[right(second.to_grid())] * 3])):
                    describe_steps(first, second, comparison)

    def test_other_numbers_at_the_start_are_noticed(self):
        """The letters are on the right columns, but the grid has another tb, rot or lk than it tells."""
        first, second, comparison = compared('three')
        section, start, end, _ = move_steps._link_steps(first, second, comparison)
        for name, value in (('tb', [-1, -2, -4]), ('rot', [0, 1, 0]), ('linking_number', 1)):
            grid = first.to_grid()
            with (self.subTest(name=name), mock.patch.object(grid, name, return_value=value),
                  self.assertRaisesRegex(RuntimeError, 'the first link has the numbers')):
                move_steps._check_link_section(section, start, end, grid)

    def test_a_stabilization_on_another_component_is_noticed(self):
        """The new column with the letter of another component, in all later pictures."""
        first, second, comparison = compared('stabilized')
        section, start, end, _ = move_steps._link_steps(first, second, comparison)
        k, step = next((k, step) for k, step in enumerate(section.steps)
                       if isinstance(step.move, Stabilization) and not step.move.undone)
        new, = set(step.after.columns) - set(step.before.columns)

        def changed(picture):
            return replace(picture, components=tuple(
                1 - letter if name == new else letter
                for name, letter in zip(picture.columns, picture.components, strict=True)))

        steps = [*section.steps[:k], replace(step, after=changed(step.after)),
                 *(replace(later, before=changed(later.before), after=changed(later.after))
                   for later in section.steps[k + 1:])]
        with self.assertRaisesRegex(RuntimeError, 'is wrong'):
            move_steps._check_link_section(replace(section, steps=tuple(steps)), start, end, first.to_grid())

    def test_an_order_that_does_not_fit_is_an_error(self):
        first, second, comparison = compared('three')
        right = move_steps._order_of_names
        for order in ((0, 1, 2), (2, 0, 1)):
            with (mock.patch.object(move_steps, '_order_of_names', side_effect=lambda *_, order=order: order),
                  self.assertRaisesRegex(RuntimeError, 'does not agree in the order')):
                component_order(first, second, comparison)
        self.assertEqual(right(*[describe_steps(first, second, comparison)[1].goal[1], second.to_grid()]), (1, 2, 0))

    def test_refused(self):
        first, second, comparison = compared('three')
        hopf, other, another = compared('Hopf')
        for pair, answer in (((first, second), another), ((hopf, other), comparison), ((second, first), comparison),
                             ((first, first), comparison), ((first, second), replace(comparison, chain=None))):
            for function in (describe_steps, component_order, steps_page):
                with self.assertRaisesRegex(ValueError, 'does not belong to the two diagrams'):
                    function(*pair, answer)
        for wrong in (LinkComparison('undecided', LinkReason.NO_CHAIN, ((0, 1, 2),)),
                      LinkComparison('different', LinkReason.JONES_POLYNOMIALS),
                      replace(comparison, verdict='undecided', reason=LinkReason.LIMIT_REACHED)):
            for function in (describe_steps, component_order, steps_page):
                with self.assertRaisesRegex(ValueError, 'There are no moves to show'):
                    function(first, second, wrong)
        with self.assertRaisesRegex(TypeError, 'not by braids'):
            describe_steps(Braid(2, (1, 1)), Braid(2, (1, 1)), comparison)

    # --- The page ---

    def test_page(self):
        for name in SAME_LINKS:
            first, second, comparison = compared(name)
            with self.subTest(name=name):
                page = ReadPage(save_steps(self.path, first, second, comparison, overwrite=True))
                self.check_data(page, describe_steps(first, second, comparison))
                self.assertEqual(page.data['title'], 'Two grids of the same Legendrian link')
                self.assertTrue(page.data['answer'].startswith(
                    "The answer is 'same': the two grids give the same oriented Legendrian link."))

    def test_data_of_other_pages(self):
        """Only the grids of links have letters. The other pages have the same data as without links."""
        knots = ll.PlatDiagram(6, [3, 3, 3, 1], lazy_disks=True), ll.PlatDiagram(4, [1, 1, 1], lazy_disks=True)
        for first, second, comparison in (
                (*knots, compare_legendrian_knots(*knots)), (*FLYPE_PAIR, compare_transverse_knots(*FLYPE_PAIR))):
            data = ReadPage(save_steps(self.path, first, second, comparison, overwrite=True)).data
            for picture in (step[side] for section in data['sections'] for step in section['steps']
                            for side in ('before', 'after')):
                if picture['kind'] == 'grid':
                    self.assertEqual(sorted(picture), ['O', 'X', 'columns', 'crossings', 'kind', 'marked', 'minus',
                                                       'plus', 'rows'])

    @unittest.skipUnless(NODE, "needs Node")
    def test_script(self):
        pages = [ReadPage(save_steps(self.path, *compared(name), overwrite=True)) for name in SAME_LINKS]
        with ThreadPoolExecutor(3) as pool:
            for done in pool.map(self.run_script, pages):
                self.assertEqual(done.returncode, 0, done.stderr[-3000:])


class TestCrossings(BraidChecks):

    def test_over_and_under(self):
        """In sigma_1 the top strand passes over the second one (NT, Section 2.2), and in its inverse under it."""
        picture = BraidPicture(3, (1, -1, -2), (0, 0, 1))
        self.assertEqual(picture.crossings, ((1, 2, 1), (2, 1, 1), (2, 3, 3)))

    def test_like_the_grid(self):
        """The vertical edges of a grid pass over. In its braid the strand of a column moves over the strands between.
        So the over strand of all letters of a column is the same."""
        for name in ('9_42 R', '9_44 1R'):
            X, O = DS_GRIDS[name]
            braid = transverse_pushoff(diagram((X, O)))
            picture = BraidPicture(braid.n_strands, braid.word, braid.strand_components)
            heights = sorted((row for row in X if X.index(row) < O.index(row)), reverse=True)
            letters = iter(picture.crossings)
            strands = list(range(1, braid.n_strands + 1))
            for x, o in zip(X, O, strict=True):
                place = heights.index(x)
                strand = strands.pop(place)
                heights.pop(place)
                new_place = sum(height > o for height in heights)
                for _ in range(abs(new_place - place)):
                    self.assertEqual(next(letters).over, strand)
                heights.insert(new_place, o)
                strands.insert(new_place, strand)
            self.assertIsNone(next(letters, None))


@pytest.mark.slow
class TestNgTable(BraidChecks):

    def test_chains_to_the_grids(self):
        """The chains between the braids and the grids of Ng's table (pp. 31 and 32)."""
        n_chains = 0
        for name, braids in NG_KNOTS.items():
            for braid, grid in zip(braids, NG_GRIDS[name], strict=True):
                pushoff = transverse_pushoff(diagram(grid))
                moves = find_braid_moves(braid.shortened(), pushoff.shortened())
                if moves is None:
                    continue
                comparison = TransverseComparison('same', TransverseReason.BRAID_MOVES, (braid.self_linking,) * 2,
                                                  moves=moves)
                self.check_sections(braid, pushoff, describe_steps(braid, pushoff, comparison))
                n_chains += 1
        self.assertGreater(n_chains, 15)


def drawn(X, O):
    """A grid with the names 0, 1, ... for its columns and its rows."""
    return GridPicture(tuple(X), tuple(O), tuple(range(len(X))), tuple(range(len(X))))


NT_GRID = drawn((1, 5, 4, 3, 2, 7, 6), (4, 2, 7, 1, 6, 5, 3))    # Ng and Thurston, arXiv:0812.3665v2, Figure 1


class TestShownPictures(unittest.TestCase):
    """The pictures of what comes before the first move."""

    def test_split_rows(self):
        shown = ShownGrid(NT_GRID, 'grid', split=True)
        self.assertEqual(shown.split_rows, (1, 3, 5))
        self.assertEqual(ShownGrid(NT_GRID, 'grid').split_rows, ())
        self.assertEqual(ShownGrid(NT_GRID, 'grid').crossings, NT_GRID.crossings)
        for options in ({'view': 'front', 'split': True}, {'view': 'grid', 'split': True, 'numbers': ((1, 2),)}):
            with self.assertRaises(ValueError):
                ShownGrid(NT_GRID, **options)

    def test_crossings_with_split_rows(self):
        """Each column crosses as many pieces as it gives letters to the braid."""
        for grid in random_knot_grids(5, 60):
            shown = ShownGrid(drawn(*grid), 'grid', split=True)
            columns = [column for column, _ in shown.crossings]
            self.assertEqual([columns.count(c) for c in range(1, len(grid.X) + 1)],
                             list(map(len, present_letters(*grid))))

    def test_strands_of_a_plat(self):
        """The strand that goes down to the right passes over."""
        self.assertEqual(PlatPicture(4, (1, 1, 1)).crossings, ((2, 3, 2), (3, 2, 3), (2, 3, 2)))
        self.assertEqual(PlatPicture(4, (0, 1)).crossings, ((1, 2, 1), (1, 3, 1)))


LINKS = json.loads((Path(ll.__file__).with_name('data') / 'links.json').read_text(encoding='utf-8'))


def menu_plat(name):
    return ll.PlatDiagram(LINKS[name]['n_strands'], LINKS[name]['front_crossings'], lazy_disks=True)


def section_named(sections, name):
    found, = (section for section in sections if section.name == name)
    return found


def edge_names(section):
    """The names of the columns and rows of all grids in a section."""
    pictures = [picture for _, picture in section.pictures]
    pictures += [picture for step in section.steps for picture in (step.before, step.after)]
    grids = [getattr(picture, 'grid', None) if isinstance(picture, ShownGrid) else picture for picture in pictures]
    return {name for grid in grids if isinstance(grid, GridPicture) for name in (*grid.columns, *grid.rows)}


class TestBeforeTheFirstMove(GridChecks):
    """The sections that show how a plat becomes a grid, this a smaller one, and a grid a braid."""

    def check_plat(self, section, plat, places):
        (_, picture), (_, front), (_, grid) = section.pictures
        self.assertEqual(picture, PlatPicture(plat.n_strands, tuple(plat.front_crossings)))
        self.assertEqual((front.view, grid.view, front.grid, grid.grid.grid),
                         ('front', 'grid', grid.grid, knot_grid(plat)))
        self.assertEqual((front.numbers, grid.numbers), (places, places))

    def check_braid(self, section, grid, letters, split_rows, given):
        (_, shown), (_, braid) = section.pictures
        self.assertEqual((shown.grid.grid, shown.split_rows, shown.split), (grid, split_rows, True))
        self.assertEqual(present_letters(*grid), letters)
        self.assertEqual((braid.braid, braid.n_strands), (given, len(split_rows)))
        place, blocks = 1, []
        for column, word in enumerate(letters, 1):
            if word:
                blocks.append(Mark(str(column), tuple(range(place, place + len(word)))))
            place += len(word)
        self.assertEqual(braid.marks, tuple(blocks))

    def test_grid_of_ng_and_thurston(self):
        """Ng and Thurston, Figures 1 and 5."""
        grid = diagram(NT_GRID.grid)
        braid = Braid(3, (-2, 1, 2, 2, 1, 1))
        _, section, *_ = describe_steps(grid, braid, compare_transverse_knots(grid, braid))
        self.assertEqual(section.name, 'The braid of the first grid')
        self.check_braid(section, NT_GRID.grid, ((-2,), (1, 2), (), (2,), (), (1,), (1,)), (1, 3, 5), braid)
        self.assertEqual(section.pictures[1][1].marks, (
            Mark('1', (1,)), Mark('2', (2, 3)), Mark('4', (4,)), Mark('6', (5,)), Mark('7', (6,))))
        self.assertIn('Some columns pass over no row', section.text[-1])

    def test_trefoil_plat(self):
        """The grid of this plat is not made smaller, so there is no section for that."""
        plat = ll.PlatDiagram(4, [1, 1, 1], lazy_disks=True)
        sections = describe_steps(plat, plat, compare_transverse_knots(plat, plat))
        self.assertEqual(names_and_steps(sections), [
            ('The two braids', 0), ('The first plat as a grid', 0), ('The braid of the first plat', 0),
            ('The second plat as a grid', 0), ('The braid of the second plat', 0)])
        for shown, braid in (sections[1:3], sections[3:]):
            self.check_plat(shown, plat, ((2, 4), (3, 3), (4, 2)))
            self.check_braid(braid, ((4, 3, 2, 1, 5), (1, 5, 4, 3, 2)), ((1, 2), (), (), (), (1, 2)), (2, 3, 4),
                             transverse_pushoff(plat))

    def test_figure_eight_plats(self):
        places = (2, 6), (2, 5), (3, 3), (4, 6), (5, 4), (5, 3), (6, 2)
        sections = describe_steps(*FIGURE_EIGHT_PLATS, compare_transverse_knots(*FIGURE_EIGHT_PLATS))
        self.assertEqual(names_and_steps(sections), [
            ('The two braids', 0),
            ('The first plat as a grid', 0), ('A smaller grid of the first plat', 3),
            ('The braid of the first plat', 0),
            ('The second plat as a grid', 0), ('A smaller grid of the second plat', 5),
            ('The braid of the second plat', 0), ('Conjugation', 1)])
        for (shown, smaller, braid), plat, grid, letters, split_rows in (
                (sections[1:4], FIGURE_EIGHT_PLATS[0], ((1, 4, 3, 5, 6, 2), (3, 2, 6, 1, 4, 5)),
                 ((), (2,), (-1,), (2,), (), (-1,)), (1, 4, 5)),
                (sections[4:7], FIGURE_EIGHT_PLATS[1], ((5, 4, 2, 3, 6, 1), (3, 6, 5, 1, 2, 4)),
                 ((1,), (), (-2,), (), (1,), (-2,)), (2, 4, 5))):
            self.check_plat(shown, plat, places)
            self.check_section(smaller)
            self.check_ends(smaller, knot_grid(plat), grid)
            self.assertEqual(smaller.goal, ('Goal: the smaller grid', braid.pictures[0][1].grid))
            self.check_braid(braid, grid, letters, split_rows, transverse_pushoff(plat))
        sections = describe_steps(*FIGURE_EIGHT_PLATS, compare_legendrian_knots(*FIGURE_EIGHT_PLATS))
        self.assertEqual(names_and_steps(sections), [
            ('The two grids', 0), ('The first plat as a grid', 0), ('The second plat as a grid', 0),
            ('From the first grid to the second', 31)])
        for section, plat in zip(sections[1:3], FIGURE_EIGHT_PLATS, strict=True):
            self.check_plat(section, plat, places)

    def test_10_132(self):
        """The plat m10_132_nv, and the grid that it becomes given as a grid. This one is not made smaller."""
        plat = menu_plat('m10_132_nv')
        X, O = (9, 7, 4, 11, 10, 2, 12, 3, 1, 8, 5, 6), (10, 11, 9, 8, 5, 12, 6, 7, 4, 1, 2, 3)
        grid = diagram((X, O))
        sections = describe_steps(grid, plat, compare_transverse_knots(grid, plat))
        self.assertEqual(names_and_steps(sections), [
            ('The two braids', 0), ('The braid of the first grid', 0), ('The second plat as a grid', 0),
            ('A smaller grid of the second plat', 16), ('The braid of the second plat', 0), ('Conjugation', 15)])
        _, of_grid, _, smaller, of_plat, _ = sections
        self.check_section(smaller)
        self.check_braid(of_plat, ((7, 6, 8, 9, 5, 2, 3, 4, 1), (5, 2, 3, 4, 1, 8, 9, 7, 6)),
                         ((3,), (3,), (2,), (1,), (1, 2, 3), (-2, -1), (-2, -1), (), ()), (6, 7, 8, 9),
                         transverse_pushoff(plat))
        self.check_braid(of_grid, (X, O), present_letters(X, O), (1, 2, 3, 4, 7, 9), transverse_pushoff(grid))

    def test_a_shorter_braid(self):
        plat = menu_plat('K14n21563')
        braid = transverse_pushoff(plat)
        sections = describe_steps(plat, braid, compare_transverse_knots(plat, braid))
        self.assertEqual([section.name for section in sections], [
            'The two braids', 'The first plat as a grid', 'A smaller grid of the first plat',
            'The braid of the first plat'])
        picture = sections[-1].pictures[1][1]
        self.assertEqual((picture.n_strands, len(picture.word)), (5, 24))
        self.assertIn('The comparison starts at a shorter braid, which has 5 strands and 22 crossings.',
                      sections[-1].text)
        self.assertEqual(sections[0].pictures[0][1].braid, braid.shortened())

    def test_9_42_plats(self):
        """The plan and the last page are those of the two grids alone, but for the sentence about the plats."""
        comparison = compare_legendrian_knots(*README_PLATS, trivial_symmetry=True, find_steps=1)
        sections = describe_steps(*README_PLATS, comparison)
        self.assertEqual(names_and_steps(sections), [
            ('The question and the plan', 0), ('The first plat as a grid', 0), ('The second plat as a grid', 0),
            ('From the first grid to A', 31), ('From the second grid to B', 46), ('From A to B', 12),
            ('Why the knots are different', 0)])
        grids = [diagram(knot_grid(plat)) for plat in README_PLATS]
        alone = describe_steps(*grids, comparison)
        plan, *moves = without_origins(sections)
        self.assertEqual((plan.pictures, plan.routes, moves), (alone[0].pictures, alone[0].routes, list(alone[1:])))
        self.assertEqual([line for line in plan.text if 'was turned into the grid' not in line], list(alone[0].text))

    def test_no_crossings(self):
        """An unknot on a grid of size 2: pictures, no blocks, and a sentence."""
        grid, plat = GridDiagram.from_xo([1, 2], [2, 1]), ll.PlatDiagram(2, [], lazy_disks=True)
        sections = describe_steps(grid, plat, compare_transverse_knots(grid, plat))
        self.assertEqual([section.name for section in sections], [
            'The two braids', 'The braid of the first grid', 'The second plat as a grid',
            'The braid of the second plat'])
        for section in (sections[1], sections[3]):
            self.assertEqual((section.pictures[1][1].word, section.pictures[1][1].marks), ((), ()))
            self.assertIn('the braid has no crossings', section.text[-1])
        self.assertIn('They have no crossings.', sections[2].text[0])

    def test_braids_and_links_have_none(self):
        links = [diagram(((1, 2, 3, 4), (3, 4, 1, 2)))] * 2
        for pair, compare in ((FLYPE_PAIR, compare_transverse_knots), (SAME_BRAID, compare_transverse_knots),
                              (links, compare_transverse_links), (FIGURE_EIGHT_PLATS, compare_transverse_links)):
            sections = describe_steps(*pair, compare(*pair))
            self.assertFalse([section.name for section in sections if is_before_the_moves(section)])

    def test_sentences(self):
        """Each section names its source."""
        sections = describe_steps(*FIGURE_EIGHT_PLATS, compare_transverse_knots(*FIGURE_EIGHT_PLATS))
        for section, source in zip(sections[1:4], (
                'arXiv:math/0611841, proof of Proposition 4.4', 'arXiv:1810.06460v4, Theorem 4.1',
                'arXiv:0812.3665v2, Section 2.4'), strict=True):
            self.assertIn(source, ' '.join(section.text))

    # ---- the names of the edges ----

    def test_names_of_legendrian_plats(self):
        """The grids of the plats have the names that they have on the first page. In a 'same' answer those of the
        second one are carried over from the first one, so an edge can be followed from one to the other."""
        comparisons = (compare_legendrian_knots(*FIGURE_EIGHT_PLATS), FIGURE_EIGHT_PLATS), (
            compare_legendrian_knots(*README_PLATS, trivial_symmetry=True, find_steps=1), README_PLATS)
        for comparison, plats in comparisons:
            sections = describe_steps(*plats, comparison)
            first_page = dict(sections[0].pictures)
            for which in ('first', 'second'):
                section = section_named(sections, f'The {which} plat as a grid')
                for _, shown in section.pictures[1:]:
                    self.assertEqual(shown.grid, first_page[f'The {which} grid'])
        sections = describe_steps(*FIGURE_EIGHT_PLATS, comparisons[0][0])
        _, first, second, moves = sections
        (start, end) = first.pictures[2][1].grid, second.pictures[2][1].grid
        self.assertEqual((start, end), (without_marks(moves.steps[0].before), without_marks(moves.steps[-1].after)))
        self.assertTrue(set(start.columns) & set(end.columns) and set(start.rows) & set(end.rows))

    def test_names_of_two_transverse_diagrams(self):
        """No edge of the second diagram has the name of an edge of the first one."""
        grid = diagram(knot_grid(FIGURE_EIGHT_PLATS[1]))
        for pair in (FIGURE_EIGHT_PLATS, (FIGURE_EIGHT_PLATS[0], grid), (grid, FIGURE_EIGHT_PLATS[0]), (grid, grid)):
            sections = [section for section in describe_steps(*pair, compare_transverse_knots(*pair))
                        if is_before_the_moves(section)]
            first, second = (set().union(*(edge_names(section) for section in sections if f' {which} ' in section.name))
                             for which in ('first', 'second'))
            self.assertTrue(first and second)
            self.assertFalse(first & second)

    def test_names_of_one_transverse_diagram(self):
        """From the grid of a plat through the smaller grid to the one with split rows, the edges keep their names."""
        sections = describe_steps(*FIGURE_EIGHT_PLATS, compare_transverse_knots(*FIGURE_EIGHT_PLATS))
        for plat, smaller, braid in (sections[1:4], sections[4:7]):
            self.assertEqual(plat.pictures[2][1].grid, without_marks(smaller.steps[0].before))
            self.assertEqual(without_marks(smaller.steps[-1].after), braid.pictures[0][1].grid)
            self.check_names(smaller)

    # ---- pictures that would be wrong ----

    def test_numbers_at_other_crossings(self):
        """The points are right, and two crossings of the plat have each other's numbers."""
        right = move_steps.plat_grid_with_crossings
        for plat, swapped in ((ll.PlatDiagram(4, [1, 1, 1], lazy_disks=True), (0, 2)), (FIGURE_EIGHT_PLATS[0], (0, 1))):
            grid, places = right(plat.n_strands, plat.front_crossings)
            points = list(places)
            i, j = swapped
            points[i], points[j] = points[j], points[i]
            picture = PlatPicture(plat.n_strands, tuple(plat.front_crossings))
            shown = ShownGrid(drawn(*knot_grid(plat)), 'grid', places)
            move_steps._check_numbers(picture, shown, [False])
            upside_down = tuple((column, len(shown.grid.X) + 1 - row) for column, row in places)
            for wrong in (tuple(points), places[:-1], (*places[:-1], places[0]), upside_down):
                with self.subTest(wrong=wrong), self.assertRaisesRegex(RuntimeError, 'the numbers'):
                    move_steps._check_numbers(picture, replace(shown, numbers=wrong), [False])
            # The names of the points in the check of the conversion itself
            left, right_cusps = ({point: k for k, point in enumerate(sorted(
                v for component in grid.components for i, v in enumerate(component)
                if grid.corner_type(0, i) == kind))} for kind in ('NW', 'SE'))
            meetings = {numbers: grid_diagrams._grid_meetings(
                grid, {(c - 1, len(shown.grid.X) - r): k for k, (c, r) in enumerate(numbers)}, left, right_cusps)[0]
                for numbers in (places, tuple(points))}
            expected = grid_diagrams._plat_meetings(plat.n_strands, plat.front_crossings, [False])[0]
            over_and_under = {numbers: grid_diagrams._from_least([m for m in found if 'cusp' not in m[0]])
                              for numbers, found in meetings.items()}
            wanted = grid_diagrams._from_least([m for m in expected if 'cusp' not in m[0]])
            self.assertEqual(over_and_under[places], wanted)
            self.assertNotEqual(over_and_under[tuple(points)], wanted)
            with (mock.patch.object(move_steps, 'plat_grid_with_crossings', lambda *_, p=tuple(points): (grid, p)),
                  self.assertRaisesRegex(RuntimeError, 'the numbers')):
                describe_steps(plat, plat, compare_legendrian_knots(plat, plat))

    def test_a_letter_under_another_column(self):
        """A letter that moves from the end of a column to the next one leaves the word as it is."""
        grid, braid = diagram(NT_GRID.grid), Braid(3, (-2, 1, 2, 2, 1, 1))
        comparison = compare_transverse_knots(grid, braid)
        right = ((-2,), (1, 2), (), (2,), (), (1,), (1,))
        self.assertEqual(move_steps.grid_braid_columns(NT_GRID.grid), (3, right))
        for wrong in (((-2,), (1,), (2,), (2,), (), (1,), (1,)),    # letter 2 from column 2 to column 3
                      ((-2, 1), (2,), (), (2,), (), (1,), (1,)), ((-2,), (1, 2), (), (2,), (1,), (), (1,))):
            self.assertEqual([k for word in wrong for k in word], list(braid.word))
            with (self.subTest(wrong=wrong),
                  mock.patch.object(move_steps, 'grid_braid_columns', lambda _, w=wrong: (3, w)),
                  self.assertRaisesRegex(RuntimeError, 'the columns give the letters')):
                describe_steps(grid, braid, comparison)

    def test_check_of_the_columns(self):
        """The module's check of the letters of each column, against the way that is written out in the tests."""
        for grid in random_knot_grids(81, 200):
            letters = present_letters(*grid)
            n_split = sum(grid.X.index(r) < grid.O.index(r) for r in grid.X)
            self.assertEqual(grid_braid_columns(grid), (n_split, letters))
            word = tuple(k for column in letters for k in column)
            shown = ShownGrid(drawn(*grid), 'grid', split=True)
            braid = Braid(len(shown.split_rows), word)
            place, blocks = 1, []
            for column, letters_here in enumerate(letters, 1):
                if letters_here:
                    blocks.append(Mark(str(column), tuple(range(place, place + len(letters_here)))))
                place += len(letters_here)
            picture = BraidPicture(braid.n_strands, word, braid.strand_components, tuple(blocks))
            move_steps._check_columns(shown, picture, letters, braid)
            wrong = [(picture, tuple(moved), braid) for moved in self.with_a_letter_moved(letters)]
            if blocks:
                later = blocks[0]._replace(places=tuple(place + 1 for place in blocks[0].places))
                wrong += [(replace(picture, marks=(later, *blocks[1:])), letters, braid),
                          (replace(picture, marks=(blocks[0]._replace(label='0'), *blocks[1:])), letters, braid),
                          (picture, letters, Braid(braid.n_strands, word[1:]))]
            for changed in wrong:
                with self.assertRaises(RuntimeError, msg=(grid, changed)):
                    move_steps._check_columns(shown, *changed)

    @staticmethod
    def with_a_letter_moved(letters):
        """The letters of the columns with the last letter of one of them put at the start of the next one."""
        for i, (here, after) in enumerate(pairwise(letters)):
            if here:
                yield (*letters[:i], here[:-1], (here[-1], *after), *letters[i + 2:])

    def test_another_smaller_grid(self):
        """The steps must end at the grid whose braid was compared."""
        plat = FIGURE_EIGHT_PLATS[0]
        comparison = compare_transverse_knots(plat, plat)
        start = drawn(*knot_grid(plat))
        reduction = move_steps.reduce_grid(start.grid, 10_000)
        less = reduction._replace(grid=start.grid, links=())
        other = Braid(3, (1, 2, 1, 2))
        with self.assertRaisesRegex(RuntimeError, 'whose braid is not'):
            move_steps._smaller_section('first', start, other, 7)
        with (mock.patch.object(move_steps, 'reduce_grid', lambda *_: less),
              self.assertRaisesRegex(RuntimeError, 'whose braid is not')):
            describe_steps(plat, plat, comparison)


HASH_SCRIPT = """
import sys
from pathlib import Path
import legendrian_links as ll
from legendrian_links.grid_equivalence import compare_legendrian_knots
from legendrian_links.move_steps import save_steps
from legendrian_links.transverse_links import Braid, compare_transverse_links
folder = Path(sys.argv[1])
links = Braid(3, (2, 1, 1, -2, 1, 1)), Braid(3, (1, 1, -2, 1, 1, 2))
save_steps(folder / f'{sys.argv[2]}_links.html', *links, compare_transverse_links(*links))
plats = [ll.PlatDiagram(4, [1, 2, 2, 0, 0, 1, 1], orientation_flips=[flip], lazy_disks=True) for flip in (False, True)]
save_steps(folder / f'{sys.argv[2]}_plats.html', *plats, compare_legendrian_knots(*plats))
"""


class TestPage(PageChecks):

    def answers(self):
        """Diagrams with their comparisons, one for each kind of page."""
        links = Braid(3, (2, 1, 1, 2)), Braid(3, (1, 1, 2, 2))
        unknots = GridDiagram.from_xo([1, 2], [2, 1]), ll.PlatDiagram(2, [], lazy_disks=True)
        grids = [diagram(DS_GRIDS[name]) for name in ('9_45 2R', '9_45 1R')]    # A and B are the two grids
        trefoil = Braid(2, (1, 1, 1))
        return ((KNOT_9_42, REVERSE_9_42, compare_legendrian_knots(KNOT_9_42, REVERSE_9_42)),
                (*README_PLATS, compare_legendrian_knots(*README_PLATS, trivial_symmetry=True, find_steps=1)),
                (BRAID_9_44, GRID_9_44, compare_transverse_knots(BRAID_9_44, GRID_9_44)),
                (*FLYPE_PAIR, compare_transverse_knots(*FLYPE_PAIR)), (*links, compare_transverse_links(*links)),
                (trefoil, trefoil, compare_transverse_knots(trefoil, trefoil)),
                (*grids, compare_legendrian_knots(*grids, trivial_symmetry=True)),
                (*FIGURE_EIGHT_PLATS, compare_transverse_knots(*FIGURE_EIGHT_PLATS)),
                (*FIGURE_EIGHT_PLATS, compare_legendrian_knots(*FIGURE_EIGHT_PLATS)),
                (*unknots, compare_transverse_knots(*unknots)))

    def test_data(self):
        """The data in the page gives the sections back, and the numbers under the pictures are right."""
        for first, second, comparison in self.answers():
            page = ReadPage(save_steps(self.path, first, second, comparison, overwrite=True))
            sections = describe_steps(first, second, comparison)
            self.check_data(page, sections)

    def test_nothing_from_outside(self):
        for first, second, comparison in self.answers():
            page = ReadPage(save_steps(self.path, first, second, comparison, overwrite=True))
            self.assertNotRegex(page.source, r'\w:(//|\\\\)|@import|url\(')
            self.assertFalse({'src', 'href', 'srcset', 'action'} & {
                name for element in page.elements for name in element['attributes']})
            self.assertNotIn('link', page.tags())
            self.assertIn("default-src 'none'", page.source)

    def test_title(self):
        """A title stays text, also with a tag, an entity or the name of a place in the template."""
        first, second, comparison = self.answers()[4]
        plain = ReadPage(save_steps(self.path, first, second, comparison))
        self.assertEqual(plain.data['title'], 'Two braids of the same transverse link')
        for title in ('</script><b>bold</b>', '</title><b>bold</b>', '', '<!-- <script>',
                      '&lt;b&gt; "quoted" \'\\', '@@DATA@@ @@TITLE@@',
                      'σ₁ \u2028'):
            with self.subTest(title=title):
                page = ReadPage(save_steps(self.path, first, second, comparison, title=title, overwrite=True))
                self.assertEqual(page.data, {**plain.data, 'title': title})
                self.assertEqual(page.tags(), plain.tags())
                self.assertEqual(next(element['text'] for element in page.elements if element['tag'] == 'title'), title)
                self.assertNotRegex(page.source.split('id="data">')[1].split('</script>')[0], '[<>&]')
        with self.assertRaises(TypeError):
            save_steps(self.path, first, second, comparison, title=3, overwrite=True)

    def test_page_as_a_string(self):
        """steps_page gives what save_steps writes, for an answer of each kind."""
        for first, second, comparison in self.answers():
            for title in (None, 'a <title>'):
                with self.subTest(answer=str(comparison)[:60], title=title):
                    path = save_steps(self.path, first, second, comparison, title=title, overwrite=True)
                    self.assertEqual(steps_page(first, second, comparison, title=title).encode(), path.read_bytes())
        with self.assertRaises(TypeError):
            steps_page(first, second, comparison, title=3)

    def test_headline(self):
        """The title and the sentence below it fit the answer."""
        for (first, second, comparison), title, sentence in zip(self.answers(), (
                'Two grids of the same Legendrian knot', 'Two grids of different Legendrian knots',
                'Two braids of the same transverse knot', 'Two braids of different transverse knots',
                'Two braids of the same transverse link', 'Two braids of the same transverse knot',
                'Two grids of different Legendrian knots', 'Two braids of the same transverse knot',
                'Two grids of the same Legendrian knot', 'Two braids of the same transverse knot'), (
                'the same Legendrian knot.', 'symmetry group of the knot is trivial, as the user stated.',
                'the same transverse knot.', 'different transverse knots of the same knot type.',
                'the same transverse link.', 'the same transverse knot.',
                'symmetry group of the knot is trivial, as the user stated.', 'the same transverse knot.',
                'the same Legendrian knot.', 'the same transverse knot.'), strict=True):
            data = ReadPage(save_steps(self.path, first, second, comparison, overwrite=True)).data
            self.assertEqual(data['title'], title)
            self.assertIn(sentence, data['answer'])
            verdict = comparison.answer if isinstance(comparison, Comparison) else comparison.verdict
            self.assertTrue(data['answer'].startswith(f"The answer is '{verdict}': "))

    def test_files(self):
        first, second, comparison = self.answers()[4]
        self.assertEqual(save_steps(str(self.path), first, second, comparison), self.path)
        self.path.write_text('mine', encoding='utf-8')
        with self.assertRaises(FileExistsError):
            save_steps(self.path, first, second, comparison)
        # An answer without moves, or for other diagrams, leaves the file as it is
        for braids, answer in (((first, second), compare_transverse_links(first, Braid(2))),
                               ((first, Braid(3, (1, 1))), comparison)):
            with self.assertRaises(ValueError):
                save_steps(self.path, *braids, answer, overwrite=True)
        self.assertEqual(self.path.read_text(encoding='utf-8'), 'mine')
        save_steps(self.path, first, second, comparison, overwrite=True)
        self.assertNotIn(b'\r', self.path.read_bytes())
        self.assertEqual([file.name for file in self.path.parent.iterdir()], ['steps.html'])

    def test_hash_seeds(self):
        """The file does not depend on the order of sets."""
        runs = [subprocess.Popen([sys.executable, '-c', HASH_SCRIPT, str(self.path.parent), seed],
                                 env={**os.environ, 'PYTHONHASHSEED': seed}, stderr=subprocess.DEVNULL)
                for seed in ('1', '2')]
        self.assertEqual([run.wait(timeout=120) for run in runs], [0, 0])
        for name in ('links', 'plats'):
            one, other = (self.path.with_name(f'{seed}_{name}.html').read_bytes() for seed in '12')
            self.assertEqual(one, other)

    @unittest.skipUnless(NODE, "needs Node")
    def test_script(self):
        pages = [ReadPage(save_steps(self.path, *answer, title='</script><b>', overwrite=True))
                 for answer in self.answers()]
        with ThreadPoolExecutor(3) as pool:
            for done in pool.map(self.run_script, pages):
                self.assertEqual(done.returncode, 0, done.stderr[-3000:])


class TestRefusals(unittest.TestCase):

    def test_transverse_answers_without_moves(self):
        first, second = Braid(4, (3, 3, -2, 3, 2, 1, 1, 2, -1)), Braid(4, (3, 3, -2, 3, 2, -1, 2, 1, 1))    # Ng, p. 31
        for braids, compare, reason in (
                ((first, second), compare_transverse_knots, 'an augmentation number differs'),
                ((first, Braid(1)), compare_transverse_knots, 'the self-linking numbers differ'),
                ((Braid(1), Braid(3, (1, 1, 1, -2))), partial(compare_transverse_knots, primes=()), 'knot types'),
                ((Braid(2), Braid(3, (1, -2, 1, -2, 1))), compare_transverse_links, 'every numbering'),
                ((Braid(1), Braid(2)), compare_transverse_links, 'the numbers of components differ')):
            comparison = compare(*braids)
            with self.subTest(reason=reason), self.assertRaisesRegex(ValueError, f'no moves to show.*{reason}'):
                describe_steps(*braids, comparison)
        undecided = compare_transverse_knots(first, second, primes=(), max_move_steps=1)
        with self.assertRaisesRegex(ValueError, "no moves to show.*'undecided'"):
            describe_steps(first, second, undecided)

    def test_other_braids(self):
        first, second = Braid(3, (1, 1, 2, 2, 1, 2)), Braid(3, (2, 1, 1, 2, 2, 1))
        other = Braid(3, (1, 1, 2, 1, 1, 2, 1, 2))
        chain = Braid(3, (1, 2, 2, 2, -1, 2)), Braid(2, (1, 1, 1))
        for braids, compare in (((first, second), compare_transverse_knots), (FLYPE_PAIR, compare_transverse_knots),
                                ((first, second), compare_transverse_links), (chain, compare_transverse_knots),
                                (chain, compare_transverse_links)):
            comparison = compare(*braids)
            for wrong in ((braids[1], braids[0]), (braids[0], other), (other, braids[1])):
                with (self.subTest(braids=braids, wrong=wrong),
                      self.assertRaisesRegex(ValueError, 'does not belong to the two diagrams')):
                    describe_steps(*wrong, comparison)

    def test_changed_certificates(self):
        """A certificate for the right braids that is wrong or gone."""
        first, second = Braid(3, (1, 1, 2, 2, 1, 2)), Braid(3, (2, 1, 1, 2, 2, 1))
        comparison = compare_transverse_knots(first, second)
        flype = compare_transverse_knots(*FLYPE_PAIR)
        three = flype.three_braids
        form = FlypeForm(2, -2, 3, -1)
        links = Braid(3, (1, 1, 2, 2, 2)), Braid(3, (1, 2, 2, 2, 1))
        link = compare_transverse_links(*links)
        for braids, wrong in (
                ((first, second), replace(comparison, conjugacy=replace(comparison.conjugacy, by=Braid(3, (1, 1))))),
                ((first, second), replace(comparison, conjugacy=None)),
                ((first, second), replace(comparison, conjugacy=replace(comparison.conjugacy, first=second))),
                ((first, first), replace(comparison, reason=TransverseReason.BRAID_MOVES)),
                ((first, second), replace(comparison, reason=TransverseReason.BRAID_MOVES)),
                (FLYPE_PAIR, replace(flype, three_braids=None)),
                (FLYPE_PAIR, replace(flype, three_braids=replace(three, flype=replace(three.flype, form=form)))),
                (FLYPE_PAIR, replace(flype, three_braids=replace(three, flype=replace(three.flype,
                                                                                      first_by=Braid(3, (1,)))))),
                (FLYPE_PAIR, replace(flype, three_braids=replace(three, reason=ThreeBraidReason.POSITIVE_FLYPE))),
                (links, replace(link, order=(0, 1)))):
            with self.subTest(wrong=wrong), self.assertRaisesRegex(ValueError, 'does not belong'):
                describe_steps(*braids, wrong)

    def test_wrong_steps_on_braids_are_noticed(self):
        """The module checks the numbers of each move, the marks and the components before it returns the steps."""
        sections = [*describe_steps(BRAID_9_44, GRID_9_44, compare_transverse_knots(BRAID_9_44, GRID_9_44)),
                    *describe_steps(*FLYPE_PAIR, compare_transverse_knots(*FLYPE_PAIR))]
        steps = [step for section in sections for step in (*section.steps, *section.main)]
        wrong = {Relation: {'place': 1, 'old': (1, 1), 'new': (1, 1)}, Slide: {'number': 3}, Turn: {'n_strands': 9},
                 Conjugation: {'by': (1, 2, 3)}, BraidStabilization: {'n_strands': 7},
                 FlypeMove: {'form': FlypeForm(1, 1, 1, -1)}}
        tried = set()
        for step in steps:
            self.assertTrue(move_steps._is_right(step))
            for name, value in wrong[type(step.move)].items():
                if getattr(step.move, name) != value:
                    tried.add((type(step.move), name))
                    changed = replace(step, move=replace(step.move, **{name: value}))
                    self.assertFalse(move_steps._is_right(changed), (step.move, name, value))
            for side in ('before', 'after'):
                picture = getattr(step, side)
                moved = tuple(mark._replace(places=tuple(place + 1 for place in mark.places)) for mark in picture.marks)
                for marks_ in (moved, (*picture.marks, Mark('x', (1,)))):
                    if marks_ != picture.marks:
                        changed = replace(step, **{side: replace(picture, marks=marks_)})
                        self.assertFalse(move_steps._is_right(changed), (step.move, side, marks_))
        self.assertEqual(len(tried), sum(map(len, wrong.values())))

    def test_no_moves(self):
        trefoil = GridDiagram.from_xo([1, 2, 3, 4, 5], [4, 5, 1, 2, 3])
        comparison = compare_legendrian_knots(KNOT_9_42, trefoil)
        with self.assertRaisesRegex(ValueError, 'no moves to show.*tb or rot differ'):
            describe_steps(KNOT_9_42, trefoil, comparison)
        comparison = compare_legendrian_knots(*README_PLATS)
        self.assertEqual(comparison.answer, 'undecided')
        with self.assertRaisesRegex(ValueError, "no moves to show.*'undecided'"):
            describe_steps(*README_PLATS, comparison)

    def test_other_diagrams(self):
        comparison = compare_legendrian_knots(KNOT_9_42, REVERSE_9_42)
        for first, second in ((KNOT_9_42, KNOT_9_42), (REVERSE_9_42, KNOT_9_42)):
            with self.assertRaisesRegex(ValueError, 'does not belong to the two diagrams'):
                describe_steps(first, second, comparison)
        with self.assertRaisesRegex(ValueError, 'does not belong'):
            describe_steps(KNOT_9_42, REVERSE_9_42, replace(comparison, certificate=None))

    def test_wrong_exchange_class(self):
        """The size of the class of A must be right, and B must not be in it."""
        comparison = compare_legendrian_knots(*README_PLATS, trivial_symmetry=True, find_steps=1)
        size = comparison.certificate.exchange_class_size
        for wrong in (size + 1, size - 1):
            certificate = replace(comparison.certificate, exchange_class_size=wrong)
            with self.subTest(size=wrong), self.assertRaises(ValueError):
                describe_steps(*README_PLATS, replace(comparison, certificate=certificate))
        with (mock.patch.object(move_steps, 'exchange_class', lambda *grid, max_grids: frozenset(
                [normal_form(*comparison.certificate.grid_b)])),
              self.assertRaisesRegex(ValueError, 'without B')):
            describe_steps(*README_PLATS, comparison)

    def test_types(self):
        comparison = compare_legendrian_knots(KNOT_9_42, REVERSE_9_42)
        with self.assertRaises(TypeError):
            describe_steps(KNOT_9_42, REVERSE_9_42, 'same')
        for first in ('9_42', Braid(2, (1, 1, 1))):
            with self.assertRaises(TypeError):
                describe_steps(first, REVERSE_9_42, comparison)
        trefoil = Braid(2, (1, 1, 1))
        with self.assertRaises(TypeError):
            describe_steps(trefoil, 'trefoil', compare_transverse_knots(trefoil, trefoil))
        with self.assertRaisesRegex(ValueError, 'components'):
            describe_steps(trefoil, Braid(2, (1, 1)), compare_transverse_knots(trefoil, trefoil))

    def test_a_wrong_step_is_noticed(self):
        """If the module made a wrong picture, describe_steps would raise."""
        comparison = compare_legendrian_knots(KNOT_9_42, REVERSE_9_42)
        exchanged = move_steps._exchanged

        def names_stay(picture, move):
            return replace(exchanged(picture, move), columns=picture.columns, rows=picture.rows)
        with (mock.patch.object(move_steps, '_exchanged', names_stay),
              self.assertRaisesRegex(RuntimeError, 'move_steps has a bug')):
            describe_steps(KNOT_9_42, REVERSE_9_42, comparison)

    def test_a_wrong_number_is_noticed(self):
        """The numbers of a move are compared with the pictures, since the sentences are made of them."""
        overview, section = describe_steps(KNOT_9_42, REVERSE_9_42, compare_legendrian_knots(KNOT_9_42, REVERSE_9_42))
        self.assertEqual(len(overview.pictures), 2)
        wrong = {Shift: {'columns': 3, 'rows': 3}, Exchange: {'line': None, 'first': 1, 'ends': ((1, 2), (3, 4))},
                 Stabilization: {'column': 5, 'row': 5, 'corner': 'NE', 'size': 5}}
        tried = 0
        for step in section.steps:
            self.assertTrue(move_steps._is_right(step))
            for name, value in wrong[type(step.move)].items():
                if name == 'line':
                    value = 'row' if step.move.line == 'column' else 'column'
                if getattr(step.move, name) != value:
                    tried += 1
                    self.assertFalse(move_steps._is_right(replace(step, move=replace(step.move, **{name: value}))),
                                     (step.move, name, value))
        self.assertGreater(tried, 80)


STABILIZED_PLAT = ll.PlatDiagram(4, [0, 1, 2, 2, 0, 0, 1, 1], orientation_flips=[True], lazy_disks=True)


class TestStabilization(PageChecks, BraidChecks):
    """The pages of a 'yes' of decide_stabilization."""

    def knots(self):
        """A chain with a stabilization in it, no moves, a grid, a plat, a longer word that is shortened, and a word
        that shows a stabilization at its first end."""
        return (HIDDEN_4[0], Braid(2, (-1,)), diagram(NG_GRIDS['m(10_145)'][0]), STABILIZED_PLAT, Braid(3, (-1, 2)),
                Braid(4, (2, 3, -1, 2, 3)))

    def check_stabilization(self, knot, **options):
        """Check all steps, and that both ways lead from the shortened braid to B. Returns the sections."""
        result = decide_stabilization(knot, **options)
        sections = describe_stabilization(knot, result)
        overview, *others = [section for section in sections if 'grid' not in section.name
                             and not section.name.startswith('The braid of')]
        (_, start), (_, end) = overview.pictures
        self.assertEqual((overview.steps, start.braid, end.braid), ((), result.braid, result.smaller))
        for way in ([section.steps for section in others], [section.main or section.steps for section in others]):
            *steps, last = [step for steps in way for step in steps]
            for step in steps:
                self.check_step(step)
                self.assertNotIsInstance(step.move, StabilizationRemoved)
                self.assertEqual(step.warning, '')
            self.check_last(last)
            pictures = [start, *(picture for step in (*steps, last) for picture in (step.before, step.after)), end]
            for one, other in zip(pictures[::2], pictures[1::2], strict=True):
                self.assertEqual(replace(one, marks=()), replace(other, marks=()))
        for section in sections[:-1]:
            self.assertFalse(any(step.warning for step in (*section.steps, *section.main)))
        return sections

    def check_last(self, step):
        """The step takes the last strand and the only letter -n or n from the braid, and this letter is -n."""
        n = step.after.n_strands
        for picture in (step.before, step.after):
            self.check_picture(picture)
        self.assertEqual((step.move, step.before.n_strands), (StabilizationRemoved(n), n + 1))
        self.assertEqual(step.before.word, (*step.after.word, -n))
        self.assertEqual((step.before.marks, step.after.marks), ((Mark('', (len(step.before.word),)),), ()))
        numbers = step.before.braid.self_linking, step.after.braid.self_linking
        self.assertEqual(numbers[1] - numbers[0], 2)
        self.assertRegex(step.warning, 'not a transverse isotopy.*undoes a transverse stabilization.*'
                         'sl goes up by 2, from {} to {}.*knot type stays the same'.format(
                             *(str(number).replace('-', '−') for number in numbers)))

    def test_sections(self):
        chain = ['Conjugation', 'Stabilization', 'Conjugation', 'Destabilization', 'Conjugation']
        plat = ['The plat as a grid', 'A smaller grid of the plat', 'The braid of the plat']
        for knot, names in zip(self.knots(), (chain, [], ['The braid of the grid', 'Conjugation'],
                                              [*plat, 'Conjugation'], [], ['Conjugation']), strict=True):
            with self.subTest(names=names):
                sections = self.check_stabilization(knot)
                self.assertEqual([section.name for section in sections], ['The braid', *names, 'The stabilization'])
                self.assertEqual([label for label, _ in sections[0].pictures],
                                 ['The shortened braid', 'The smaller braid'])
                self.assertEqual(len(sections[-1].steps), 1)

    def test_other_knots(self):
        for knot in (*HIDDEN_4[1:], *HIDDEN_5, *(NG_KNOTS[name][0] for name in ('m(10_145)', 'm(10_161)', '12n_591'))):
            with self.subTest(knot=knot):
                self.check_stabilization(knot, max_move_steps=10_000)

    def test_random_knots(self):
        rng, n_moves = random.Random(4), 0
        for _ in range(20):
            smaller = random_knot(rng, rng.randrange(2, 5), 7)
            n = smaller.n_strands
            place = rng.randrange(len(smaller.word) + 1)
            knot = Braid(n + 1, (*smaller.word[:place], -n, *smaller.word[place:]))
            n_moves += len(self.check_stabilization(knot)) > 2
        self.assertGreater(n_moves, 5)

    def test_sentences(self):
        """What the answer is, what it rests on and what it does not say. All of it is about one knot."""
        for knot in self.knots():
            sections = describe_stabilization(knot, decide_stabilization(knot))
            page = ReadPage(save_stabilization(self.path, knot, decide_stabilization(knot), overwrite=True))
            self.assertEqual(page.data['title'], 'A transverse stabilization')
            self.assertTrue(page.data['answer'].startswith("The answer is 'yes': the transverse knot is a transverse "
                                                           "stabilization."))
            text = ' '.join(sections[0].text)
            for part in ('Ng and Thurston, arXiv:0812.3665v2, Proposition 3; Ng, arXiv:1010.0451v2, proof of '
                         'Proposition 4.1', 'does not say that it is the only one'):
                self.assertIn(part, text)
            self.assertEqual('arXiv:0812.3665v2, Proposition 4)' in text, len(sections[-2].steps) > 0
                             or 'shortened this braid' in text)
            self.assertEqual('The steps on braids before the last one lead from the shortened braid' in text,
                             len(sections[-2].steps) > 0)
            self.assertEqual('does not say that the Legendrian knot itself is a stabilization' in text,
                             not isinstance(knot, Braid))
            shown = [page.data['title'], page.data['answer']]
            for section in sections:
                shown += section.name, *section.text, *(label for label, _ in section.pictures)
                for step in (*section.steps, *section.main):
                    shown += step.title, *step.text, step.warning
            for sentence in shown:
                self.assertNotRegex(sentence, r'(?i)\b(first|second|two|both) (\w+ )?(braids?|knots?|grids?|plats?|'
                                    r'diagrams?)\b|compar')
        text = ' '.join(describe_stabilization(Braid(3, (-1, 2)), decide_stabilization(Braid(3, (-1, 2))))[0].text)
        self.assertIn('The braid was given as σ₁⁻¹ σ₂ on 3 strands. The program shortened this braid before it '
                      'searched. The shortened braid, shown here, is σ₁⁻¹ on 2 strands.', text)

    def test_page(self):
        for knot in self.knots():
            result = decide_stabilization(knot)
            path = save_stabilization(self.path, knot, result, overwrite=True)
            page = ReadPage(path)
            self.check_data(page, describe_stabilization(knot, result))
            self.assertEqual(stabilization_page(knot, result).encode(), path.read_bytes())
            self.assertNotRegex(page.source, r'\w:(//|\\\\)|@import|url\(')
            titled = ReadPage(save_stabilization(path, knot, result, title='</title><b>', overwrite=True))
            self.assertEqual(titled.data, {**page.data, 'title': '</title><b>'})
        with self.assertRaises(TypeError):
            stabilization_page(knot, result, title=3)

    @unittest.skipUnless(NODE, "needs Node")
    def test_script(self):
        pages = [ReadPage(save_stabilization(self.path, knot, decide_stabilization(knot), overwrite=True))
                 for knot in self.knots()]
        with ThreadPoolExecutor(3) as pool:
            for done in pool.map(self.run_script, pages):
                self.assertEqual(done.returncode, 0, done.stderr[-3000:])

    def assert_not_written(self, error, message, knot, result):
        """The file that is there stays as it is."""
        self.path.write_text('mine', encoding='utf-8')
        with self.assertRaisesRegex(error, message):
            save_stabilization(self.path, knot, result, overwrite=True)
        self.assertEqual(self.path.read_text(encoding='utf-8'), 'mine')
        self.assertEqual([file.name for file in self.path.parent.iterdir()], ['steps.html'])

    def test_files(self):
        knot = Braid(2, (-1,))
        self.assertEqual(save_stabilization(str(self.path), knot, decide_stabilization(knot)), self.path)
        with self.assertRaises(FileExistsError):
            save_stabilization(self.path, knot, decide_stabilization(knot))

    def test_refusals(self):
        knot, trefoil = HIDDEN_4[0], Braid(2, (1, 1, 1))
        result = decide_stabilization(knot)
        for answer, message in ((decide_stabilization(trefoil), "no moves to show.*'no'.*is not 0"),
                                (decide_stabilization(trefoil, primes=(3,)), "no moves to show.*'undecided'")):
            self.assert_not_written(ValueError, message, trefoil, answer)
        self.assert_not_written(TypeError, 'not str', knot, 'yes')
        self.assert_not_written(TypeError, 'not str', 'knot', result)
        self.assert_not_written(ValueError, '2 components', Braid(2, (1, 1)), result)

    def test_wrong_certificates(self):
        """Another knot, and an answer for the right knot with something wrong in it."""
        knot = HIDDEN_4[0]
        result = decide_stabilization(knot)
        move = result.moves[0]
        wrong_move = replace(move, by=Braid(4, (*move.by.word, 1)))
        for other in (HIDDEN_4[1], knot.mirror(), Braid(4, knot.word[1:] + knot.word[:1]), Braid(2, (-1,)),
                      STABILIZED_PLAT):
            self.assert_not_written(ValueError, 'does not belong to the knot', other, result)
        for wrong in ({'smaller': Braid(3, (*result.smaller.word, 1, 1))}, {'smaller': Braid(4, result.smaller.word)},
                      {'smaller': None}, {'moves': None}, {'moves': ()}, {'moves': result.moves[:-1]},
                      {'moves': (wrong_move, *result.moves[1:])}, {'braid': HIDDEN_4[1]}):
            self.assert_not_written(ValueError, 'does not belong to the knot', knot, replace(result, **wrong))
        # The longer braid of the same knot has the same shortened braid
        self.assertEqual(describe_stabilization(Braid(5, (*knot.word, 4)), result)[1:],
                         describe_stabilization(knot, result)[1:])

    def test_wrong_last_step_is_noticed(self):
        """Also if the module itself made it."""
        for knot in self.knots():
            step = describe_stabilization(knot, decide_stabilization(knot))[-1].steps[0]
            self.assertTrue(move_steps._is_right(step))
            before, after = step.before, step.after
            n = after.n_strands
            for wrong in ({'before': replace(before, word=(*after.word, n))}, {'before': replace(before, marks=())},
                          {'before': replace(before, word=(*after.word, -n, -n))},
                          {'before': replace(before, components=(*before.components[:-1], 7))},
                          {'after': replace(after, word=(*after.word, *((1, 1) if n > 1 else (-1,))))},
                          {'after': replace(after, marks=(Mark('', (1,)),))}, {'after': before},
                          {'move': StabilizationRemoved(n + 1)}, {'move': BraidStabilization(n, undone=True)}):
                self.assertFalse(move_steps._is_right(replace(step, **wrong)), wrong)
            # A positive stabilization that is undone is not a step that removes a negative one
            positive = replace(step, before=replace(before, word=(*after.word, n)))
            self.assertFalse(move_steps._is_right(positive))
            self.assertTrue(move_steps._is_right(replace(positive, move=BraidStabilization(n, undone=True))))
        section = move_steps._stabilization_section

        def with_a_positive_letter(here):
            made, end = section(here)
            step, = made.steps
            word = (*step.before.word[:-1], -step.before.word[-1])
            return replace(made, steps=(replace(step, before=replace(step.before, word=word)),)), end

        knot = Braid(2, (-1,))
        with mock.patch.object(move_steps, '_stabilization_section', with_a_positive_letter):
            self.assert_not_written(RuntimeError, 'move_steps has a bug', knot, decide_stabilization(knot))


class TestDocstrings(unittest.TestCase):

    def test_examples(self):
        result = doctest.testmod(move_steps)
        self.assertGreater(result.attempted, 0)
        self.assertEqual(result.failed, 0)


class TestPictures(GridChecks):

    def test_small_grids(self):
        self.check_picture(GridPicture((1, 2), (2, 1), (0, 1), (0, 1)))
        self.check_picture(GridPicture((1, 5, 4, 3, 2, 7, 6), (4, 2, 7, 1, 6, 5, 3), tuple(range(7)), tuple(range(7))))


if __name__ == '__main__':
    unittest.main()
