"""The moves behind an answer, step by step (move_steps.py).

The checks here are written on their own and not with those of the module. A grid is compared by its edges: the names of
the columns and the rows in which the X's and the O's lie.
"""
import doctest
import random
import unittest
from dataclasses import replace
from itertools import pairwise
from unittest import mock

import legendrian_links as ll
from legendrian_links import move_steps
from legendrian_links.grid_diagrams import GridDiagram
from legendrian_links.grid_equivalence import (
    Chain,
    Comparison,
    Link,
    Reason,
    Stabilization as LinkStabilization,
    check_certificate,
    compare_legendrian_knots,
)
from legendrian_links.grid_moves import CORNERS, destabilizations, exchange_moves, normal_form, stabilize
from legendrian_links.knot_diagrams import knot_grid
from legendrian_links.move_steps import Exchange, GridPicture, Shift, Stabilization, describe_steps
from test_grid_equivalence import DS_GRIDS


def diagram(grid):
    return GridDiagram.from_xo(list(grid[0]), list(grid[1]))


KNOT_9_42 = diagram(DS_GRIDS['9_42 R'])
REVERSE_9_42 = diagram(DS_GRIDS['9_42 R'][::-1])
FIGURE_EIGHT_PLATS = [ll.PlatDiagram(4, [1, 2, 2, 0, 0, 1, 1], orientation_flips=[flip], lazy_disks=True)
                      for flip in (False, True)]
# The two plats of the README, a knot of type 9_42 and its Legendrian mirror (DS, Proposition 7.1)
README_PLATS = [ll.PlatDiagram(8, crossings, lazy_disks=True) for crossings in (
    [1, 2, 3, 4, 2, 3, 5, 6, 0, 4, 1, 3, 0, 6, 4, 1, 0, 6, 5, 3, 2, 4, 3, 2, 1],
    [1, 2, 3, 4, 5, 6, 4, 5, 6, 2, 5, 3, 6, 0, 5, 2, 6, 5, 4, 6, 5, 4, 3, 2, 1])]


def marks(picture):
    """The X's and the O's of a grid, each with the names of its column and its row."""
    return {(kind, picture.columns[c], picture.rows[row - 1])
            for kind, rows in (('X', picture.X), ('O', picture.O)) for c, row in enumerate(rows)}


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
                kept = 'classical' if section.link_type == 'I' else 'classical_minus'
                self.assertEqual(getattr(step.before, kept), getattr(step.after, kept))
        for one, other in pairwise(section.steps):
            self.assertEqual(without_marks(one.after), without_marks(other.before))
            self.assertFalse(isinstance(one.move, Shift) and isinstance(other.move, Shift), 'two shifts in a row')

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
        overview, section = describe_steps(*FIGURE_EIGHT_PLATS, comparison)
        self.check_section(section)
        self.check_ends(section, *map(knot_grid, FIGURE_EIGHT_PLATS))
        self.assertEqual(len(overview.text), 2)
        self.assertTrue(all('was given as a plat' in text for text in overview.text))

    def test_theorem_4_2(self):
        comparison = compare_legendrian_knots(*README_PLATS, trivial_symmetry=True, find_steps=1)
        certificate = comparison.certificate
        overview, *sections = describe_steps(*README_PLATS, comparison)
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
        self.assertIn('L− is Legendrian for the mirror image', a_to_b.text[0])
        self.assertIn('columns in reverse order', a_to_b.text[1])
        self.assertIn('exchange moves reach from A only A itself. B is not among them', overview.text[-2])
        self.assertIn('The user stated that it is, and the program did not check it', overview.text[-1])
        # A stabilization of type II changes tb of L+
        self.assertGreater(len({step.after.classical for step in a_to_b.steps}), 1)
        self.assertIn('It keeps L−, and it changes L+', a_to_b.steps[0].text[1])

    def test_grids_that_are_a_and_b(self):
        """Without helper grids, A and B are the two given grids, and the sections to them have no steps."""
        grids = [diagram(DS_GRIDS[name]) for name in ('9_45 1R', '9_45 2R')]    # DS, Proposition 7.4
        comparison = compare_legendrian_knots(*grids, trivial_symmetry=True)
        _, to_a, to_b, a_to_b = describe_steps(*grids, comparison)
        self.assertEqual((to_a.steps, to_b.steps), ((), ()))
        self.assertIn('there is no move here', to_a.text[-1])
        self.assertEqual([picture.grid for section in (to_a, to_b) for _, picture in section.pictures],
                         [knot_grid(grid) for grid in grids])
        self.check_section(a_to_b)
        self.check_ends(a_to_b, *map(knot_grid, grids))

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
                section, end = move_steps._grid_section('A to B', (), start, (link,), link.grid_2, 'B', 'II')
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


class TestRefusals(unittest.TestCase):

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
        with self.assertRaises(TypeError):
            describe_steps('9_42', REVERSE_9_42, comparison)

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
            self.assertTrue(move_steps._is_grid_step(step))
            for name, value in wrong[type(step.move)].items():
                if name == 'line':
                    value = 'row' if step.move.line == 'column' else 'column'
                if getattr(step.move, name) != value:
                    tried += 1
                    self.assertFalse(move_steps._is_grid_step(replace(step, move=replace(step.move, **{name: value}))),
                                     (step.move, name, value))
        self.assertGreater(tried, 80)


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
