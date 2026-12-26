"""The number of augmentations from rulings (rulings.augmentations_over_units) and what aug_method='solver' and 'auto'
do with it (aug_choice.py), against the solver alone and against the sweep of the front without its use of rulings."""
import itertools
import os
import pickle
import tempfile
import unittest
from collections import Counter
from unittest import mock

import sympy

from helpers import solver_alone
from legendrian_links import PlatDiagram, aug_choice, aug_sweep, rulings
from legendrian_links.algebra import DGA
from legendrian_links.algebra.aug_table import AugTable
from legendrian_links.aug_sweep import SweepLimitError, plat_count
from legendrian_links.lch import t_unit_choices
from legendrian_links.rulings import RulingFront, UnitsCount, augmentations_over_units, has_ruling, ruling_front
from test_aug_sweep import (
    FIGURE_EIGHT,
    HOPF,
    K15N41185,
    M5_2,
    M8_21,
    ODD_LINK,
    POLYFILLABLE,
    STABILIZED,
    TREFOIL,
    diagram,
)
from test_handle_augmentations import EXAMPLES
from test_rulings import handle_plat, leverson_example_2_5, rhos

# (n_strands, front crossings, orientation_flips as 0 and 1)
PLATS = [
    # knots with rot 0
    (4, '111', ''), (4, '1220011', ''), (4, '1102111', ''), (6, '11332213', ''),
    (4, '10201', '1'), (6, '120311', '1'), (6, '122031', '1'), (6, '134213', '1'), (6, '342413', '0'),
    (4, '1120021', '0'), (6, '1113', '0'), (4, '11021', '0'), (4, '12011', '1'), (4, '10001', '1'),
    # links with every rot 0
    (8, '15', '00'), (4, '1001', '00'), (4, '11', '10'), (6, '113', '01'), (6, '11', '000'), (4, '1021', '01'),
    (8, '511', '001'), (6, '313', '10'), (4, '1111', '00'), (6, '1102133', '10'), (8, '133', '100'),
    (6, '3423', '010'),
    # ODD_LINK and its reflections, whose 3-graded augmentations are nonzero in degrees 3 and -3
    (8, '11325015', ''), (8, '51052311', ''), (8, '55341651', ''), (8, '15614355', ''),
    # knots and links with some rot not 0, with ungraded and 2-graded rulings, and in the last four with 3-graded ones
    (4, '100011', '1'), (4, '120011', '0'), (4, '110221', '0'), (6, '3321443', '1'),
    (4, '110211', '01'), (6, '3314233', '11'), (6, '334233', '001'), (4, '112011', '10'), (4, '11020011', '01'),
    (4, '11000211', '10'), (6, '112011', '010'),
    (6, '11201342133', '1'), (6, '33124310211', '1'), (6, '33243102311', '1'), (6, '13123012433', '0'),
    # no ruling
    (6, '300', '01'), (8, '003', '110'), (4, '20', '11'), (4, '122002', '0'), (4, '202020', '10'), (6, '43221', '0'),
    (8, '4325', '10'), (4, '10110202', '0'), (6, '2434', '01'), (6, '00243', '11'), (4, '0111001', '11'),
    (4, '12121121', '0'), (4, '020', '10'), (6, '440', '100'), (4, '12', '1'),
]
SHIFTED = (6, [3, 3, 4, 4, 1, 3, 3])     # a link with a Z-graded ruling for the shifts [2, 0], and none without shifts
# A plat with a handle of 4 strands and no Z-graded ruling: (n_strands, front crossings, strands of each handle,
# orientation_flips). It has 3 starting pairings, and the sweeps of the two graded ones keep 13 and 11 pairings
HANDLE_WITHOUT_RULING = (6, [3, 2, 1, 4, 1, 4], [4], [True, True, False, True, True, False])
# Leverson's Example 2.5 has no Z-graded ruling with these orientations (test_rulings.py)
WITHOUT_RULING = [False, False, False]


def plats():
    """The diagrams of PLATS."""
    return [diagram((n, map(int, crossings)), orientation_flips=[flip == '1' for flip in flips] or None)
            for n, crossings, flips in PLATS]


def with_handles(case, **kwargs):
    """The diagram of a tuple such as HANDLE_WITHOUT_RULING."""
    n_strands, front_crossings, handles, flips = case
    return handle_plat(n_strands, front_crossings, handles, orientation_flips=flips, **kwargs)


def over_units(pd, q, rho=0, shifts=None):
    """augmentations_over_units of a diagram."""
    return augmentations_over_units(ruling_front(pd, rho, shifts), q)


def as_set(dga):
    """The augmentations of a DGA as a set, once it is clear that none is listed twice."""
    found = {frozenset(aug.items()) for aug in dga.augmentations}
    assert len(found) == dga.n_augs == len(dga.augmentations)
    return found


def with_disks(case, p=2, **kwargs):
    """A diagram with its LCH DGA over Z/p, and no augmentations yet."""
    pd = diagram(case, lazy_disks=False, **kwargs)
    pd.set_lch(coeff_mod=p, lazy_augs=True, lazy_bilin=True)
    return pd


def spy(target, name):
    """A mock that counts the calls of target.name and passes them on."""
    return mock.patch.object(target, name, side_effect=getattr(target, name))


def no_solver():
    """A mock in place of the solver, which finds nothing: only for tests that count its calls."""
    return mock.patch('legendrian_links.polynomials.zero_set', return_value=[])


class TestUnitsCount(unittest.TestCase):

    def test_trefoil_by_hand(self):
        """The ruling with 3 switches gives (q - 1)^(3 - 2 + 1). The other two have one switch, at an end, and then a
        departure and a return: (q - 1)^0 q each. With rho = 1 the two right cusps are free."""
        pd = diagram(TREFOIL)
        for q in (2, 3, 4, 5, 9):
            self.assertEqual(over_units(pd, q).number, (q - 1) ** 2 + 2 * q)
            self.assertEqual(over_units(pd, q).number, q * q + 1)
            self.assertEqual(over_units(pd, q, 1).number, (q * q + 1) * q * q)

    def test_sum_over_all_units(self):
        """Henry-Rutherford's sum is the number of augmentations at all units together. The counts do not use rulings
        (prune=False). Where the flag says so, the sum is also the count at t_j = -1."""
        nonzero, seen = 0, Counter()
        for pd in plats():
            some = False
            for rho, q in itertools.product(rhos(pd, top=3), (2, 3, 5)):
                with self.subTest(crossings=pd.front_crossings, rho=rho, q=q):
                    counts = {t: plat_count(pd, q, rho, t, prune=False) for t in t_unit_choices(pd.n_components, q)}
                    number, exact = over_units(pd, q, rho)
                    self.assertEqual(number, sum(counts.values()))
                    minus_ones = counts[(-1,) * pd.n_components]
                    if exact:
                        self.assertEqual(number, minus_ones)
                    some |= number > 0
                    seen['rot not 0', rho] += number > 0 and any(knot['rot'] for knot in pd.knots)
                    seen['link'] += number > 0 and pd.n_components > 1
                    seen['more than at -1'] += number > minus_ones
            nonzero += some
        self.assertEqual((len(PLATS), nonzero), (60, 45))
        for key in (('rot not 0', 1), ('rot not 0', 2), ('rot not 0', 3), 'link', 'more than at -1'):
            self.assertGreaterEqual(seen[key], 12, key)     # 3 values of q for each of at least 4 diagrams

    def test_exact(self):
        """A knot with rho even or over F_2 or F_3, any link over F_2, and the number 0."""
        for case, q, rho, exact in [
            (TREFOIL, 5, 0, True), (TREFOIL, 5, 2, True), (TREFOIL, 5, 1, False), (TREFOIL, 5, 3, False),
            (TREFOIL, 3, 1, True), (TREFOIL, 2, 3, True), (TREFOIL, 4, 1, False),
            (POLYFILLABLE, 2, 0, True), (POLYFILLABLE, 3, 0, False), (STABILIZED, 5, 1, True),
        ]:
            self.assertIs(over_units(diagram(case), q, rho).exact, exact, (case, q, rho))

    def test_shifts(self):
        """The counts at t_j = -1 are from test_aug_sweep.py; over F_3 other units add to them."""
        pd = diagram(POLYFILLABLE)
        self.assertEqual([over_units(pd, 2, 0, shifts).number for shifts in (None, [0, 1])], [12, 5])
        self.assertEqual([over_units(pd, 3, 0, shifts).number for shifts in (None, [2, 0])], [42, 10])

    def test_large(self):
        """The number for 15n41185 over F_3, and the limit, which stops the 4-copy of the trefoil early."""
        self.assertEqual(over_units(diagram(K15N41185), 3), UnitsCount(457_361_478, True))
        front = ruling_front(diagram(TREFOIL, n_copy=4))
        with self.assertRaisesRegex(SweepLimitError, 'max_pairings = 1000') as caught:
            augmentations_over_units(front, 2, max_pairings=1000)
        self.assertEqual(caught.exception.limit, 'max_pairings')

    def test_limit_is_a_total(self):
        """The trefoil keeps 1 pairing at the start and 2 after each of its 3 crossings. HANDLE_WITHOUT_RULING keeps 3
        at the start and 13 + 11 in its two sweeps, so a limit over each sweep alone can be under the total."""
        for front, total in ((ruling_front(diagram(TREFOIL)), 7),
                             (ruling_front(with_handles(HANDLE_WITHOUT_RULING)), 27)):
            self.assertIs(has_ruling(front, max_pairings=total), total == 7)
            for limit in (total - 1, 16, 1):
                if limit < total:
                    with self.assertRaises(SweepLimitError):
                        has_ruling(front, max_pairings=limit)

    def test_limit_before_the_starts_are_listed(self):
        """A handle of 40 strands has 39!! starts, about 3 * 10^23."""
        front = RulingFront(40, (), (), 1, 1, (40,), (0,) * 40)
        with self.assertRaises(SweepLimitError):
            has_ruling(front, max_pairings=10 ** 6)

    def test_refusals(self):
        front = ruling_front(diagram(TREFOIL))
        for q in (-3, 0, 1, 6):
            with self.assertRaisesRegex(ValueError, 'prime power'):
                augmentations_over_units(front, q)
        with self.assertRaisesRegex(ValueError, '1-handles'):
            augmentations_over_units(ruling_front(leverson_example_2_5()), 2)
        self.assertIsNone(ruling_front(diagram(STABILIZED)))
        with self.assertRaisesRegex(ValueError, 'rho'):
            ruling_front(diagram(TREFOIL), -1)


class TestAuto(unittest.TestCase):

    def compare(self, case, p, shifts=None, t_values=None, grading_mod=0):
        """The DGA of 'auto', which has the same augmentations as the solver alone and as the sweep."""
        pd = with_disks(case, p)
        alone = solver_alone(pd.lch_dga_with_shifts(shifts, t_values, grading_mod, lazy_augs=True))
        default, auto, sweep = (pd.lch_dga_with_shifts(shifts, t_values, grading_mod, aug_method=aug_method)
                                for aug_method in ('solver', 'auto', 'sweep'))
        for dga in (default, auto, sweep):
            self.assertEqual(as_set(dga), as_set(alone))
        self.assertEqual(default.augmentations, alone.augmentations)     # in the same order too
        return auto

    def test_same_augmentations(self):
        for case, p, shifts, t_values, grading_mod in [
            (TREFOIL, 2, None, None, 0), (TREFOIL, 3, None, None, 1), (TREFOIL, 5, None, None, 2),
            (FIGURE_EIGHT, 3, None, None, 3), (M5_2, 3, None, None, 2), (M8_21, 3, None, None, 0),
            (HOPF, 3, None, (1, 1), 1), (HOPF, 2, None, None, 0), (POLYFILLABLE, 5, None, (2, -2), 0),
            (POLYFILLABLE, 3, [2, 0], None, 0), (POLYFILLABLE, 3, None, (1, -1), 0), (ODD_LINK, 3, None, None, 3),
        ]:
            with self.subTest(case=case, p=p, shifts=shifts, t_values=t_values, grading_mod=grading_mod):
                auto = self.compare(case, p, shifts, t_values, grading_mod)
                self.assertIsInstance(auto.augmentations_compressed, AugTable)

    def test_no_ruling(self):
        """The solver alone finds nothing either."""
        for case, p, grading_mod in [('m10_132_nv', 2, 0), ('m10_132_nv', 3, 2), (STABILIZED, 3, 1), (STABILIZED, 2, 2),
                                     (SHIFTED, 3, 0)]:
            with self.subTest(case=case, p=p, grading_mod=grading_mod):
                auto = self.compare(case, p, None, None, grading_mod)
                self.assertEqual((auto.augmentations, auto.augmentations_compressed, auto.n_augs), ([], [], 0))

    def test_shifts_decide(self):
        """This link has augmentations only for some shifts, so rulings without the shifts would lose them."""
        self.assertFalse(has_ruling(ruling_front(diagram(SHIFTED))))
        for p in (2, 3):
            self.assertGreater(self.compare(SHIFTED, p, [2, 0]).n_augs, 0)
        pd = with_disks(SHIFTED)
        for aug_method in ('solver', 'auto'):
            with no_solver() as solver:
                pd.lch_dga_with_shifts([0, 0], aug_method=aug_method)
                solver.assert_not_called()
        with no_solver() as solver:
            pd.lch_dga_with_shifts([2, 0])
            solver.assert_called_once()

    def test_grading_mod_decides(self):
        """STABILIZED has no ruling for grading_mod 1 and 2. For Z gradings its rulings are not defined, which says
        nothing, so the solver runs."""
        pd = with_disks(STABILIZED)
        for grading_mod, aug_method in itertools.product((1, 2), ('solver', 'auto')):
            with no_solver() as solver:
                pd.lch_dga_with_shifts(grading_mod=grading_mod, aug_method=aug_method)
                solver.assert_not_called()
        for aug_method in ('solver', 'auto'):
            with (mock.patch.object(DGA, '_solve_for_augmentations', return_value=[]) as solver,
                  spy(aug_choice, 'augmentations_over_units') as count):
                pd.set_lch(aug_method=aug_method)
                solver.assert_called_once()
                count.assert_not_called()

    def test_the_limit(self):
        """The limit is on the size of the expanded list: with grading_mod 1 the trefoil over F_2 has a table of 5 rows
        and 20 augmentations."""
        pd = with_disks(TREFOIL)
        for grading_mod, number in ((0, 5), (1, 20)):
            for limit in (number, number - 1):
                with mock.patch.object(aug_choice, 'MAX_LISTED', limit):
                    dga = pd.lch_dga_with_shifts(grading_mod=grading_mod, aug_method='auto')
                self.assertEqual(isinstance(dga.augmentations_compressed, AugTable), limit == number)
                self.assertEqual(dga.n_augs, number)

    def test_too_many(self):
        """15n41185 over F_3 has 457,361,478 augmentations, so 'auto' takes the solver, which is not run here."""
        pd = diagram(K15N41185)
        pd.set_lch(coeff_mod=3, lazy_augs=True, lazy_bilin=True, aug_method='auto')
        with (no_solver() as solver, mock.patch.object(aug_sweep, 'list_augmentations') as sweep,
              mock.patch.object(aug_choice.LOG, 'info') as log):
            pd.lch_dga.set_augmentations(decompress=False)
        solver.assert_called_once()
        sweep.assert_not_called()
        self.assertEqual(log.call_count, 1)
        self.assertRegex(log.call_args.args[0], 'by the solver: .* 457361478 augmentations .*more than 1000000')

    def test_two_copy_without_augmentations(self):
        """The 2-copy of m10_132_nv: neither method calls the solver."""
        pd = diagram('m10_132_nv', n_copy=2)
        for aug_method in ('solver', 'auto'):
            with (no_solver() as solver, mock.patch.object(DGA, '_solve_for_augmentations') as solve,
                  mock.patch.object(aug_choice.LOG, 'info') as log):
                pd.set_lch(aug_method=aug_method)
            solver.assert_not_called()
            solve.assert_not_called()
            self.assertEqual((pd.lch_dga.augmentations, pd.lch_dga.n_augs), ([], 0))
            self.assertEqual(log.call_count, 1)
            self.assertRegex(log.call_args.args[0], 'No search .* no graded normal ruling')

    def test_sweep_limit(self):
        """When the chosen sweep reaches one of its own limits, the solver takes over."""
        pd = with_disks(M8_21)
        with mock.patch.object(aug_sweep, 'list_augmentations', side_effect=SweepLimitError('full', 'max_bytes')):
            dga = pd.lch_dga_with_shifts(aug_method='auto')
        self.assertNotIsInstance(dga.augmentations_compressed, AugTable)
        self.assertEqual(dga.n_augs, 16)

    def test_log(self):
        """'auto' says in one line what it chose. 'solver' says something only when it skips the search."""
        pd = with_disks(TREFOIL)
        for aug_method, lines in (('solver', []), ('auto', ['Augmentations by the sweep: the rulings give 5 .*'])):
            with mock.patch.object(aug_choice.LOG, 'info') as log:
                pd.lch_dga_with_shifts(aug_method=aug_method)
            self.assertEqual(log.call_count, len(lines))
            for call, line in zip(log.call_args_list, lines, strict=True):
                self.assertRegex(call.args[0], line)

    def test_every_choice_of_units(self):
        """t_values='all' counts the rulings once for all the DGAs."""
        for aug_method, p in itertools.product(('solver', 'auto'), (3, 5)):
            pd = diagram(POLYFILLABLE)
            with spy(aug_choice, 'augmentations_over_units') as count:
                pd.set_lch(coeff_mod=p, t_values='all', lazy_bilin=True, aug_method=aug_method)
            self.assertEqual((count.call_count, len(pd.lch_dgas_by_t)), (1, (p - 1) ** 2))
            for dga in pd.lch_dgas_by_t.values():
                found = as_set(dga)
                self.assertEqual(found, as_set(solver_alone(dga)))
            self.assertEqual(sum(pd.lch_n_augs_by_t.values()), over_units(pd, p).number)
        pd = diagram(SHIFTED)
        with no_solver() as solver:
            pd.set_lch(coeff_mod=5, t_values='all', aug_method='auto')
        solver.assert_not_called()
        self.assertEqual(set(pd.lch_n_augs_by_t.values()), {0})

    def test_coeff_mod_not_a_prime(self):
        """The rulings are not read. A DGA over Z/4 is refused as before, and over Z only the search is."""
        pd = diagram(TREFOIL)
        for aug_method in ('solver', 'auto'):
            with spy(aug_choice, 'ruling_front') as front, spy(rulings, '_sweep') as sweep:
                for lazy in (False, True):
                    with self.assertRaisesRegex(ValueError, 'Coefficient modulus 4 is not 0 or prime'):
                        pd.set_lch(coeff_mod=4, lazy_augs=lazy, lazy_bilin=True, aug_method=aug_method)
                pd.set_lch(coeff_mod=0, lazy_augs=True, lazy_bilin=True, aug_method=aug_method)
                with self.assertRaisesRegex(ValueError, 'over ZZ'):
                    pd.lch_dga.set_augmentations()
                front.assert_not_called()
                sweep.assert_not_called()

    def test_lazy(self):
        """No ruling is counted before the augmentations are asked for, and then once."""
        for aug_method in ('solver', 'auto'):
            pd = diagram(M8_21)
            with spy(aug_choice, 'augmentations_over_units') as count, spy(rulings, '_sweep') as sweep:
                pd.set_lch(lazy_augs=True, lazy_bilin=True, aug_method=aug_method)
                dga = pd.lch_dga_with_shifts(lazy_augs=True, aug_method=aug_method)
                sweep.assert_not_called()
                self.assertIsNone(dga.augmentations_compressed)
                for _ in range(2):
                    dga.set_augmentations(decompress=False)
                self.assertEqual((count.call_count, sweep.call_count, dga.n_augs), (1, 1, 16))

    def test_options(self):
        """The options of the solver are allowed, and those of the sweep are not, as for 'solver'."""
        dga = with_disks(M8_21).lch_dga_with_shifts(aug_method='auto')
        expected = as_set(dga)
        for options in ({'filtered': True}, {'batch_size': 2}):
            dga.set_augmentations(**options)
            self.assertEqual(as_set(dga), expected)
        with self.assertRaisesRegex(TypeError, 'max_rows'):
            dga.set_augmentations(max_rows=10)


class TestPairingLimit(unittest.TestCase):

    def test_plat(self):
        """At the limit of the trefoil (7 pairings) the rulings are used, and under it the solver runs as before."""
        pd = with_disks(TREFOIL)
        for aug_method, limit in itertools.product(('solver', 'auto'), (7, 6)):
            with (mock.patch.object(aug_choice, 'MAX_PAIRINGS', limit),
                  spy(aug_sweep, 'list_augmentations') as sweep):
                dga = pd.lch_dga_with_shifts(aug_method=aug_method)
            self.assertEqual(sweep.call_count, aug_method == 'auto' and limit == 7)
            self.assertEqual(dga.n_augs, 5)

    def test_the_default_limit(self):
        """The 4-copy of the trefoil has too many pairings, so both methods call the solver, which is not run here."""
        for aug_method in ('solver', 'auto'):
            pd = diagram(TREFOIL, n_copy=4)
            pd.set_lch(lazy_augs=True, lazy_bilin=True, aug_method=aug_method)
            with no_solver() as solver:
                pd.lch_dga.set_augmentations(decompress=False)
            solver.assert_called_once()

    def test_handles(self):
        """HANDLE_WITHOUT_RULING keeps 27 pairings in all, and at most 3 + 13 for one start. At the total there is no
        search, and under it the solver runs and finds nothing."""
        for aug_method, (limit, called) in itertools.product(('solver', 'auto'), ((27, False), (26, True), (16, True))):
            pd = with_handles(HANDLE_WITHOUT_RULING)
            with (mock.patch.object(aug_choice, 'MAX_PAIRINGS', limit),
                  mock.patch.object(DGA, '_solve_for_augmentations', autospec=True,
                                    side_effect=DGA._solve_for_augmentations) as solver):
                pd.set_lch(aug_method=aug_method)
            self.assertEqual((solver.called, pd.lch_dga.n_augs), (called, 0))


class TestHandles(unittest.TestCase):

    def test_with_ruling(self):
        """'auto' is the solver."""
        for case, p, aug_method in itertools.product(EXAMPLES[:3], (2, 3), ('solver', 'auto')):
            pd = with_handles(case)
            pd.set_lch(coeff_mod=p, lazy_bilin=True, aug_method=aug_method)
            augmentations = pd.lch_dga.augmentations
            self.assertGreater(len(augmentations), 0)
            self.assertEqual(augmentations, solver_alone(pd.lch_dga).augmentations)

    def test_without_ruling(self):
        """There is no search, and the solver alone finds nothing, at any units."""
        for p, aug_method in itertools.product((2, 3), ('solver', 'auto')):
            for pd in (leverson_example_2_5(orientation_flips=WITHOUT_RULING), with_handles(HANDLE_WITHOUT_RULING)):
                with no_solver() as solver:
                    pd.set_lch(coeff_mod=p, lazy_bilin=True, t_values='all', aug_method=aug_method)
                solver.assert_not_called()
                for dga in pd.lch_dgas_by_t.values():
                    self.assertEqual(dga.n_augs, 0)
                    self.assertEqual(solver_alone(dga).n_augs, 0)

    def test_truncated_equations(self):
        """With handle_max_degree 0 the DGA leaves out equations, so its solutions need not be augmentations and the
        rulings say nothing about them. set_lch refuses it, and a later set_augmentations solves what is there."""
        pd = leverson_example_2_5(orientation_flips=WITHOUT_RULING, handle_max_degree=0)
        for aug_method in ('solver', 'auto'):
            with self.assertRaisesRegex(ValueError, 'handle_max_degree'):
                pd.set_lch(aug_method=aug_method)
            pd.set_lch(lazy_augs=True, lazy_bilin=True, aug_method=aug_method)
            with spy(aug_choice, 'has_ruling') as exists, no_solver() as solver:
                pd.lch_dga.set_augmentations()
            exists.assert_not_called()
            solver.assert_called_once()

    def test_needs_disks(self):
        pd = with_handles(EXAMPLES[1], lazy_disks=True)
        with self.assertRaisesRegex(ValueError, 'needs the disks'):
            pd.set_lch(aug_method='auto')


class TestStateAfterASkip(unittest.TestCase):

    def state(self, dga):
        """Every attribute of a DGA but the shortcut, in a form that can be compared."""
        state = {name: value for name, value in vars(dga).items() if name != 'aug_shortcut'}
        for name in ('differentials', 'specialized_differentials'):
            state[name] = {g: d.expression for g, d in state[name].items()}
        return state

    def test_same_state_and_pickles(self):
        """After a skipped search the DGA has the attributes that it has when the solver finds nothing, with and without
        the polynomials, and both kinds of pickle work."""
        for lazy_bilin, aug_method in itertools.product((False, True), ('solver', 'auto')):
            pd = diagram('m10_132_nv')
            with no_solver() as solver:
                pd.set_lch(coeff_mod=3, lazy_bilin=lazy_bilin, aug_method=aug_method)
            solver.assert_not_called()
            skipped = pd.lch_dga
            with mock.patch.object(aug_choice, 'MAX_PAIRINGS', 0):
                pd.set_lch(coeff_mod=3, lazy_bilin=lazy_bilin)
            searched = pd.lch_dga
            self.assertEqual(self.state(skipped), self.state(searched))
            self.assertEqual({name: type(value) for name, value in self.state(skipped).items()},
                             {name: type(value) for name, value in self.state(searched).items()})
            self.assertEqual((skipped.augmentations, skipped.n_augs, skipped.n_augs_compressed), ([], 0, 0))
            self.assertEqual(skipped.lin_poly_list, None if lazy_bilin else [])
            skipped.set_homotopy_classes()
            self.assertEqual(skipped.n_homotopy_classes, 0)
            with tempfile.TemporaryDirectory() as d:
                skipped.pickle(os.path.join(d, 'skipped.pk'))
                loaded = DGA.from_pickle(os.path.join(d, 'skipped.pk'), decompress=True)
            self.assertEqual((loaded.augmentations, loaded.augmentations_compressed, loaded.n_augs), ([], [], 0))
            self.assertIsNone(loaded.aug_shortcut)

    def test_shortcut_holds_no_diagram(self):
        """It survives a pickle, before and after its rulings are counted, and names no PlatDiagram there."""
        shortcut = with_disks(TREFOIL).lch_dga_with_shifts(aug_method='auto', lazy_augs=True).aug_shortcut
        for _ in range(2):
            data = pickle.dumps(shortcut)
            self.assertNotIn(PlatDiagram.__name__.encode(), data)
            self.assertEqual(pickle.loads(data), shortcut)
            self.assertEqual(pickle.loads(data)().values.tolist(), shortcut().values.tolist())

    def test_only_the_solver_and_auto_have_one(self):
        pd = with_disks(TREFOIL)
        self.assertIsNone(pd.lch_dga_with_shifts(aug_method='sweep', lazy_augs=True).aug_shortcut)
        pd.set_lch(lazy_augs=True, lazy_bilin=True, aug_method='sweep')
        self.assertIsNone(pd.lch_dga.aug_shortcut)
        pd.set_rsft(lazy_augs=True, lazy_bilin=True)
        self.assertIsNone(pd.rsft_dga.aug_shortcut)


class TestShortcutArgument(unittest.TestCase):

    def test_table_is_checked(self):
        """A table from a shortcut is checked as one from an aug_source is."""
        source = with_disks(TREFOIL).lch_dga_with_shifts(aug_method='sweep')
        dga = with_disks(TREFOIL).lch_dga
        wrong = sympy.Symbol('wrong', commutative=False)
        dga.aug_shortcut = lambda: AugTable(source.augmentations_compressed.values[:, :1], [wrong])
        with self.assertRaisesRegex(ValueError, 'exactly the generators'):
            dga.set_augmentations()


if __name__ == "__main__":
    unittest.main()
