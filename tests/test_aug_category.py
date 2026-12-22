"""The augmentation category Aug_+ of knots and links (algebra/aug_category.py): Hom_+ with m_1 and m_2 after
Ng-Rutherford-Shende-Sivek-Zaslow (NRSSZ, arXiv:1502.04939v3, Proposition 4.26 for knots and 4.14 for links),
|Aut e| and isomorphism of augmentations.

The reference is aug_category_reference.py, which writes out the 2- and 3-copy DGAs of Proposition 4.14 as
non-commutative polynomials and reads m_1 and m_2 off the conjugated differential. The worked examples are NRSSZ's
unknot and trefoil (Sections 4.4.2 and 4.4.3), Ng-Rutherford-Shende-Sivek's m(9_45) (arXiv:1511.06724, Section 1), and
the Hopf link and the unlink of two unknots, worked out by hand. m_k for k >= 3 is compared with the (k + 1)-copy, and
checked against the A-infinity relations (NRSSZ (2.1))."""
import functools
import itertools
import math
import random
import unittest
from collections import Counter

import pytest
import sympy

import legendrian_links as ll
from aug_category_reference import MCopy, reference_m1_columns, reference_m2_coefficients, reference_mk
from legendrian_links import atlas, rulings
from legendrian_links.algebra import DGA, Differential, aug_category as ac, homotopy
from legendrian_links.data import LINKS
from legendrian_links.lch import t_unit_choices
from legendrian_links.surgery.sparse_rank import SparseMatrix, rank_mod_p
from test_grid_input import NG_PLATS
from test_homotopy import M9_45_2, lch_dga, legendrian_mirror
from test_rulings import NG_ATLAS

SMALL_KNOTS = {'unknot': (2, []), 'trefoil': (4, [1, 1, 1])} | {
    name: (LINKS[name]['n_strands'], LINKS[name]['front_crossings']) for name in ('m8_21', '4_1', 'm5_2_1', '6_1')}


def knot(name_or_plat, coeff_mod, grading_mod=0):
    """(BasePointedDGA, LCH DGA regraded mod grading_mod with its augmentations, the augmentations as Augmentation)."""
    n_strands, crossings = SMALL_KNOTS[name_or_plat] if isinstance(name_or_plat, str) else name_or_plat
    pd = ll.PlatDiagram(n_strands=n_strands, front_crossings=crossings, lazy_lch=True)
    pd.set_lch(coeff_mod=coeff_mod, lazy_augs=True, lazy_bilin=True)
    base = pd.lch_base_pointed_dga(coeff_mod, grading_mod)
    dga = lch_dga(n_strands, crossings, coeff_mod, grading_mod)
    return base, dga, [ac.augmentation_from_dga(base, dga, aug) for aug in dga.augmentations]


# (n_strands, front_crossings, orientation_flips) of small links with rotation numbers 0, apart from m(L4a1)_2 with
# (-1, 1)
SMALL_LINKS = {'hopf': (4, [1, 1], [True, False]), 'unlink': (4, [], None),
               'chain': (6, [1, 1, 3, 3], [True, False, True])} | {
    name: (atlas.ATLAS_LINKS[name]['n_strands'], atlas.ATLAS_LINKS[name]['front_crossings'], None)
    for name in ('L2a1_1', 'L4a1_1', 'm(L4a1)_2')}


def link(name, coeff_mod):
    """The PlatDiagram of a small link, with its LCH DGA but no augmentations."""
    n_strands, crossings, flips = SMALL_LINKS[name]
    pd = ll.PlatDiagram(n_strands=n_strands, front_crossings=crossings, orientation_flips=flips, lazy_lch=True)
    pd.set_lch(coeff_mod=coeff_mod, lazy_augs=True, lazy_bilin=True)
    return pd


def link_augmentations(pd, coeff_mod, grading_mod=0, maslov_shifts=None):
    """(BasePointedDGA, its augmentations at every choice of units), the augmentations from lch_dga_with_shifts."""
    base = pd.lch_base_pointed_dga(coeff_mod, grading_mod, maslov_shifts)
    augs = []
    for units in t_unit_choices(pd.n_components, coeff_mod):
        dga = pd.lch_dga_with_shifts(maslov_shifts, units, grading_mod)
        augs += [ac.augmentation_from_dga(base, dga, aug) for aug in dga.augmentations]
    return base, augs


def hopf_dga(coeff_mod):
    """The DGA of the Hopf link PlatDiagram(4, [1, 1], orientation_flips=[True, False]), written out by hand: a_0 from
    component 1 up to component 0 and a_1 from 0 up to 1 in degree 0, b_0 and b_1 on each component in degree 1, with
    d b_0 = 1 + t_0 + t_0 a_0 a_1 and d b_1 = 1 + t_1^-1 + a_1 a_0 t_1^-1."""
    t_0, t_1_inv = ac.t_letter(0), ac.t_inverse_letter(1)
    return ac.BasePointedDGA(
        gradings=(0, 0, 1, 1),
        differentials=((), (), ((1, ()), (1, (t_0,)), (1, (t_0, 0, 1))),
                       ((1, ()), (1, (t_1_inv,)), (1, (1, 0, t_1_inv)))),
        coeff_mod=coeff_mod, upper_components=(0, 1, 0, 1), lower_components=(1, 0, 0, 1), n_components=2)


def unlink_dga(coeff_mod):
    """The DGA of the two-component unlink PlatDiagram(4, []), written out by hand: d a_j = 1 + t_j^-1."""
    differentials = tuple(((1, ()), (1, (ac.t_inverse_letter(j),))) for j in range(2))
    return ac.BasePointedDGA(gradings=(1, 1), differentials=differentials, coeff_mod=coeff_mod,
                             upper_components=(0, 1), lower_components=(0, 1), n_components=2)


def all_augmentations(base):
    """Every augmentation of a BasePointedDGA, at every choice of units, by trying all values in degree 0."""
    p = base.coeff_mod
    choices = [range(p) if degree == 0 else (0,) for degree in base.gradings]
    augs = []
    for values, units in itertools.product(itertools.product(*choices),
                                           itertools.product(range(1, p), repeat=base.n_components)):
        try:
            augs.append(base.augmentation_from_values(values, units))
        except ValueError:
            continue
    return augs


def basis_vector(b):
    return {b: 1}


def as_matrix(base, columns):
    """The columns of m1_columns as a list with one for each basis element."""
    return [columns.get(b, {}) for b in range(base.hom_dimension)]


def bilinearized_dimensions(base, left, right):
    """{degree: dimension} of the bilinearized homology with left and right augmentations, nonzero dimensions only. Its
    differential d(a) = sum_b Coeff_b(d_e a^{12}) b on the chords is the transpose of the chord part of m1_columns(base,
    left, right)."""
    r = base.n_generators
    columns = ac.m1_columns(base, left, right)
    # rank[k] is the rank of d into degree k, from the chords of degree k + 1
    rank = {k: rank_mod_p(SparseMatrix([{a: c for a, c in columns.get(b, {}).items() if a < r}
                                        for b in range(r) if base.gradings[b] == k], r), base.coeff_mod)
            for k in set(base.gradings)}
    dimensions = {k: base.gradings.count(k) - rank[k] - rank.get(base.reduce_degree(k - 1), 0) for k in rank}
    return {k: n for k, n in dimensions.items() if n}


def with_t_inverted(base):
    """The same DGA with t and t^-1 swapped in every word (an automorphism of the free algebra with d t = 0, so still a
    DGA): its words have t where the plat's have t^-1, as for the knot with the opposite orientation."""
    swap = {ac.T: ac.T_INV, ac.T_INV: ac.T}
    differentials = tuple(tuple((c, tuple(swap.get(x, x) for x in word)) for c, word in terms)
                          for terms in base.differentials)
    return ac.BasePointedDGA(base.gradings, differentials, base.coeff_mod, base.grading_mod)


class TestReference(unittest.TestCase):

    def test_base_point_in_place(self):
        """With t kept where each disk passes the base point, d^2 = 0 over Z/p with t not commuting (the 1-copy of the
        reference is the DGA itself), for the knots of links.json; d^2 = 0 holds on the 2- and 3-copies too (NRSSZ
        Proposition 3.25)."""
        for name, values in LINKS.items():
            pd = ll.PlatDiagram(n_strands=values['n_strands'], front_crossings=values['front_crossings'], lazy_lch=True)
            if pd.n_components != 1 or pd.knots[0]['rot'] != 0:
                continue
            pd.set_lch(coeff_mod=3, lazy_augs=True, lazy_bilin=True)
            self.assertEqual(MCopy(pd.lch_base_pointed_dga(3), 1).d_squared(), {}, name)
        for name in ('trefoil', 'm8_21', '4_1'):
            base, _, _ = knot(name, 3)
            for m in (2, 3):
                self.assertEqual(MCopy(base, m).d_squared(), {}, (name, m))

    def test_m1_and_m2_match_reference(self):
        """m1_columns and m2_coefficients agree with the literal 2- and 3-copies on random tuples of augmentations,
        Z-graded over F_2, F_3, F_5 and ungraded over F_2, for the plats' DGAs (whose words have t^-1) and for the same
        DGAs with t and t^-1 swapped."""
        rng = random.Random(4)
        for name, (p, m), invert in itertools.product(SMALL_KNOTS, [(2, 0), (3, 0), (5, 0), (2, 1)], (False, True)):
            base, _, augs = knot(name, p, m)
            if invert:
                base = with_t_inverted(base)
                augs = [base.augmentation_from_values(e.values, pow(e.t, -1, p)) for e in augs]
            self.check_against_reference(base, augs, rng, (name, p, m, invert))

    def test_rotating_knot(self):
        """A knot with rot 3 (7_1 #2 of Ng's atlas) ungraded over F_2, where the base point has degree 0 mod 1."""
        name, n_strands, crossings, _ = next(row for row in NG_ATLAS if row[0] == '71-2')
        base, _, augs = knot((n_strands, crossings), 2, 1)
        self.check_against_reference(base, augs, random.Random(5), name)

    def check_against_reference(self, base, augs, rng, label):
        for _ in range(4):
            e_1, e_2, e_3 = (rng.choice(augs) for _ in range(3))
            self.assertEqual(ac.m1_columns(base, e_1, e_2), reference_m1_columns(base, e_1, e_2), label)
            self.assertEqual(ac.m2_coefficients(base, e_1, e_2, e_3), reference_m2_coefficients(base, e_1, e_2, e_3),
                             label)


class TestLinkDGA(unittest.TestCase):
    """BasePointedDGA and Augmentation for links."""

    def test_m_copies(self):
        """d^2 = 0 on the m-copies (NRSSZ Proposition 4.14) of the Hopf link and the unlink, for m up to 5. It fails
        when a mixed chord gets the Y of the wrong component."""
        for build, p, m in itertools.product((hopf_dga, unlink_dga), (2, 3), range(1, 6)):
            self.assertEqual(MCopy(build(p), m).d_squared(), {}, (build.__name__, p, m))
        wrong = hopf_dga(3)
        object.__setattr__(wrong, 'upper_components', wrong.lower_components)    # Y_{c(a)} A instead of Y_{r(a)} A
        self.assertNotEqual(MCopy(wrong, 2).d_squared(), {})

    def test_letters_and_basis(self):
        """T and T_INV are the letters of component 0; the basis is the chords, then the x_j^+, then the y_j^+."""
        self.assertEqual([ac.t_letter(0), ac.t_inverse_letter(0), ac.t_letter(1), ac.t_inverse_letter(1)],
                         [ac.T, ac.T_INV, -3, -4])
        base = hopf_dga(3)
        self.assertEqual([base.letter_components(w) for w in (0, 1, 2, -1, -2, -3, -4)],
                         [(0, 1), (1, 0), (0, 0), (0, 0), (0, 0), (1, 1), (1, 1)])
        self.assertEqual([base.x_index(0), base.x_index(1), base.y_index(0), base.y_index(1)], [4, 5, 6, 7])
        self.assertEqual(base.hom_dimension, 8)
        self.assertEqual([base.hom_basis(k) for k in (0, 1, 2)], [[6, 7], [0, 1, 4, 5], [2, 3]])
        trefoil, _, augs = knot('trefoil', 3)
        self.assertEqual((trefoil.x_index(0), trefoil.y_index(0)), (trefoil.x, trefoil.y))
        self.assertEqual(augs[0].units, (augs[0].t,))
        self.assertEqual(set(trefoil.upper_components + trefoil.lower_components), {0})

    def test_units_in_component_order(self):
        """With 11 components, augmentation_from_dga gives t_10 its place after t_9, not after t_1."""
        units = tuple(1 + j % 4 for j in range(11))
        pd = ll.PlatDiagram(n_strands=22, front_crossings=[], lazy_lch=True)
        pd.set_lch(coeff_mod=5, lazy_augs=True, lazy_bilin=True, t_values=units)
        a = sympy.Symbol('a', commutative=False)
        dga = DGA(gradings={a: 0}, differentials={a: Differential(0, coeff_mod=5)}, coeff_mod=5,
                  coefficient_subs=pd.lch_dga.coefficient_subs, lazy_augs=True, lazy_bilin=True)
        base = ac.BasePointedDGA((0,), ((),), 5, upper_components=(0,), lower_components=(10,), n_components=11)
        self.assertEqual(ac.augmentation_from_dga(base, dga, {a: 2}), ac.Augmentation((2,), units))

    def test_refusals(self):
        """Words that are not composable, components that do not exist, and the knot-only x, y and t."""
        def two_components(terms, upper=(0, 1), lower=(1, 0), n_components=2):
            return ac.BasePointedDGA((0, 0), (terms, ()), 2, 0, upper, lower, n_components)

        two_components(((1, (ac.t_letter(0), 0, 1, 0, ac.t_letter(1))),))
        for word in ((), (1,), (0, 0), (ac.t_letter(1), 0), (0, ac.t_inverse_letter(0)), (0, 1)):
            with self.assertRaisesRegex(ValueError, 'composable'):
                two_components(((1, word),))
        with self.assertRaisesRegex(ValueError, 'Words'):
            two_components(((1, (ac.t_letter(2), 0)),))
        for upper, lower in (((), ()), ((0,), (1, 0)), ((0, 2), (1, 0)), ((0, 1), (-1, 0))):
            with self.assertRaisesRegex(ValueError, 'one component'):
                two_components((), upper, lower)
        with self.assertRaisesRegex(ValueError, 'at least one component'):
            ac.BasePointedDGA((), (), 2, n_components=0)
        base = hopf_dga(3)
        with self.assertRaisesRegex(ValueError, 'x_index'):
            _ = base.x
        with self.assertRaisesRegex(ValueError, 'y_index'):
            _ = base.y
        for index, component in itertools.product((base.x_index, base.y_index), (-1, 2)):
            with self.assertRaisesRegex(ValueError, 'no component'):
                index(component)
        e = base.augmentation_from_values([0, 0, 0, 0], (-1, -1))
        with self.assertRaisesRegex(ValueError, 'units'):
            _ = e.t
        for units in (-1, (-1,), (-1, -1, -1), (-1, 3)):
            with self.assertRaisesRegex(ValueError, 'unit value'):
                base.augmentation_from_values([0, 0, 0, 0], units)
        with self.assertRaisesRegex(ValueError, 'not an augmentation'):
            base.augmentation_from_values([0, 0, 0, 0], (1, -1))


class TestLinkPlats(unittest.TestCase):
    """The DGAs of links from PlatDiagram: lch_base_pointed_dga and lch_dga_with_shifts."""

    def test_hand_written_dgas(self):
        """The plats of the Hopf link and the unlink give the DGAs written out by hand, up to the order of the terms."""
        for (name, build), p in itertools.product((('hopf', hopf_dga), ('unlink', unlink_dga)), (2, 3, 5)):
            base, expected = link(name, p).lch_base_pointed_dga(p), build(p)
            for field in ('gradings', 'upper_components', 'lower_components', 'n_components'):
                self.assertEqual(getattr(base, field), getattr(expected, field), (name, p, field))
            self.assertEqual([sorted(terms) for terms in base.differentials],
                             [sorted(terms) for terms in expected.differentials], (name, p))

    def test_default_shifts(self):
        """With no arguments, lch_dga_with_shifts has the gradings, differentials and augmentations of lch_dga."""
        plats = list(SMALL_KNOTS.values()) + [SMALL_LINKS[name] for name in ('hopf', 'chain', 'L2a1_1', 'L4a1_1')]
        for (n_strands, crossings, *flips), p in itertools.product(plats, (2, 3)):
            pd = ll.PlatDiagram(n_strands=n_strands, front_crossings=crossings, lazy_lch=True,
                                orientation_flips=flips[0] if flips else None)
            pd.set_lch(coeff_mod=p, lazy_bilin=True)
            dga = pd.lch_dga_with_shifts()
            self.assertIsNot(dga, pd.lch_dga)
            self.assertEqual(list(dga.gradings.items()), list(pd.lch_dga.gradings.items()))
            self.assertEqual({g: d.expression for g, d in dga.differentials.items()},
                             {g: d.expression for g, d in pd.lch_dga.differentials.items()})
            self.assertEqual(dga.coefficient_subs, pd.lch_dga.coefficient_subs)
            self.assertEqual(dga.coefficient_gradings, pd.lch_dga.coefficient_gradings)
            self.assertEqual(dga.n_augs, pd.lch_dga.n_augs)
            self.assertEqual(dga.augmentations, pd.lch_dga.augmentations)

    def test_augmentations_at_every_unit(self):
        """lch_dga_with_shifts at every choice of units gives all the augmentations of the BasePointedDGA, found by
        trying all values, and at each choice those of set_lch(t_values='all')."""
        for name, p in itertools.product(('hopf', 'unlink', 'chain', 'L2a1_1'), (2, 3)):
            pd = link(name, p)
            base, augs = link_augmentations(pd, p)
            self.assertEqual(len(set(augs)), len(augs))
            self.assertEqual(set(augs), set(all_augmentations(base)), (name, p))
            pd.set_lch(coeff_mod=p, lazy_bilin=True, t_values='all')
            for units, expected in pd.lch_dgas_by_t.items():
                dga = pd.lch_dga_with_shifts(t_values=units)
                self.assertEqual(dga.coefficient_subs, expected.coefficient_subs, (name, p))
                self.assertEqual(dga.augmentations, expected.augmentations, (name, p, units))

    def test_maslov_shifts(self):
        """PlatDiagram(4, [1, 1]) without a flip has mixed chords in degrees -1 and 1 and one augmentation over F_2.
        The shifts [1, 0] move both to degree 0, as rulings.crossing_degrees does, and give 3. Even shifts work over
        F_3, and a knot's gradings never change."""
        pd = ll.PlatDiagram(n_strands=4, front_crossings=[1, 1], lazy_lch=True)
        pd.set_lch(coeff_mod=2, lazy_augs=True, lazy_bilin=True)
        for shifts, gradings, n_augs in ((None, (-1, 1), 1), ([1, 0], (0, 0), 3), ([0, 3], (-4, 4), 1)):
            base, augs = link_augmentations(pd, 2, maslov_shifts=shifts)
            self.assertEqual(base.gradings, (*gradings, 1, 1))
            self.assertEqual(list(gradings), rulings.crossing_degrees(pd, shifts))
            self.assertEqual(len(augs), n_augs)
            self.assertEqual(MCopy(base, 2).d_squared(), {})
        shifted = link('hopf', 3).lch_base_pointed_dga(3, maslov_shifts=[5, 3])
        self.assertEqual(shifted.gradings, (2, -2, 1, 1))
        self.assertEqual(MCopy(shifted, 2).d_squared(), {})
        trefoil = ll.PlatDiagram(n_strands=4, front_crossings=[1, 1, 1], lazy_lch=True)
        trefoil.set_lch(coeff_mod=3, lazy_augs=True, lazy_bilin=True)
        self.assertEqual(trefoil.lch_base_pointed_dga(3, maslov_shifts=[7]), trefoil.lch_base_pointed_dga(3))

    def test_nonzero_rotation_numbers(self):
        """m(L4a1)_2 has rotation numbers (-1, 1). Graded mod 2 over F_3 it has 36 augmentations, 18 with
        t = (-1, -1) and 18 with t = (1, 1)."""
        pd = link('m(L4a1)_2', 3)
        self.assertEqual([knot['rot'] for knot in pd.knots], [-1, 1])
        _, augs = link_augmentations(pd, 3, grading_mod=2)
        self.assertEqual(Counter(e.units for e in augs), {(2, 2): 18, (1, 1): 18})


class TestWorkedExamples(unittest.TestCase):

    def test_unknot(self):
        """NRSSZ Section 4.4.2: d a = 1 + t^-1, Hom_+(e, e) = <y^+> + <x^+> + <a^+> in degrees 0, 1, 2, m_1(x^+) = a^+,
        and m_2(x^+, x^+) = a^+, m_2(y^+, a^+) = m_2(a^+, y^+) = -a^+, m_2(y^+, x^+) = m_2(x^+, y^+) = -x^+,
        m_2(y^+, y^+) = -y^+."""
        for p in (2, 3, 5):
            base, _, (e,) = knot('unknot', p)
            self.assertEqual(base.differentials, (((1, (ac.T_INV,)), (1, ())),))
            a, x, y = 0, base.x, base.y
            self.assertEqual([base.hom_basis(k) for k in (0, 1, 2)], [[y], [x], [a]])
            self.assertEqual(ac.m1_columns(base, e, e), {x: {a: 1}})
            coefficients = ac.m2_coefficients(base, e, e, e)
            minus = p - 1
            for (b_2, b_1), expected in [((x, x), {a: 1}), ((y, a), {a: minus}), ((a, y), {a: minus}),
                                         ((y, x), {x: minus}), ((x, y), {x: minus}), ((y, y), {y: minus})]:
                product = ac.m2(base, coefficients, basis_vector(b_2), basis_vector(b_1))
                self.assertEqual(product, expected, (p, b_2, b_1))
            self.assertEqual(ac.automorphism_count(base, e), p - 1)

    def check_tables(self, base, augs, m1, m2):
        """m_1 and m_2 for the augmentations augs = (e_1, e_2, e_3) are the tables m1 = {b: m_1(b^+)} and
        m2 = {(second, first): m_2(second^+, first^+)}, reduced mod p, and 0 where the tables have no entry."""
        def nonzero(table):
            reduced = {key: {a: c % base.coeff_mod for a, c in v.items() if c % base.coeff_mod}
                       for key, v in table.items()}
            return {key: v for key, v in reduced.items() if v}

        self.assertEqual(ac.m1_columns(base, *augs[:2]), nonzero(m1), augs)
        coefficients = ac.m2_coefficients(base, *augs)
        products = {(second, first): ac.m2(base, coefficients, basis_vector(second), basis_vector(first))
                    for second, first in itertools.product(range(base.hom_dimension), repeat=2)}
        self.assertEqual(nonzero(products), nonzero(m2), augs)

    def test_unlink(self):
        """The unlink of two unknots: two copies of NRSSZ Section 4.4.2, with no mixed terms."""
        for p in (3, 5):
            base = unlink_dga(p)
            (e,) = augs = all_augmentations(base)
            self.assertEqual(e.units, (p - 1, p - 1))
            m1, m2 = {}, {}
            for a in range(2):
                x, y = base.x_index(a), base.y_index(a)
                m1[x] = {a: 1}
                m2 |= {(x, x): {a: 1}, (a, y): {a: -1}, (y, a): {a: -1}, (x, y): {x: -1}, (y, x): {x: -1},
                       (y, y): {y: -1}}
            self.check_tables(base, augs * 3, m1, m2)
            self.assertEqual(ac.cohomology_dimensions(base, e, e), {0: 2})
            self.assertEqual(ac.automorphism_count(base, e), (p - 1) ** 2)

    def test_hopf_tables(self):
        """m_1 and m_2 of the Hopf link, worked out by hand from hopf_dga for u_i = e_i(a_0), v_i = e_i(a_1),
        s_i = e_i(t_0) and w_i = e_i(t_1), on every triple of augmentations over F_3 and a sample over F_5."""
        a_0, a_1, b_0, b_1, x_0, x_1, y_0, y_1 = range(8)
        for p in (3, 5):
            base = hopf_dga(p)
            augs = all_augmentations(base)
            triples = list(itertools.product(augs, repeat=3))
            for triple in triples if p == 3 else random.Random(6).sample(triples, 300):
                (u_1, v_1, _, _), (u_2, v_2, _, _), (_, v_3, _, _) = (e.values for e in triple)
                (s_1, w_1), (s_2, w_2), (_, w_3) = (e.units for e in triple)
                s_1_inv, s_2_inv, w_1_inv, w_2_inv, w_3_inv = (pow(c, -1, p) for c in (s_1, s_2, w_1, w_2, w_3))
                m1 = {a_0: {b_0: s_1 * v_2, b_1: v_1 * w_2_inv}, a_1: {b_0: s_1 * u_1, b_1: u_2 * w_2_inv},
                      x_0: {b_0: -s_1 * s_2_inv}, x_1: {b_1: w_1 * w_2_inv},
                      y_0: {a_0: u_2, a_1: -v_1, x_0: s_1_inv * s_2 - 1},
                      y_1: {a_0: -u_1, a_1: v_2, x_1: w_1_inv * w_2 - 1}}
                m2 = {(a_1, a_0): {b_0: -s_1}, (a_0, a_1): {b_1: -w_3_inv},
                      (a_0, x_0): {b_0: -s_1 * v_3}, (a_1, x_0): {b_0: -s_1 * u_2},
                      (x_1, a_1): {b_1: u_2 * w_3_inv}, (x_1, a_0): {b_1: v_1 * w_3_inv},
                      (x_1, x_1): {b_1: w_1 * w_3_inv},
                      (x_0, y_0): {x_0: -s_1_inv * s_2}, (x_1, y_1): {x_1: -w_1_inv * w_2}}
                m2 |= {(y, g): {g: -1} for y, g in ((y_0, x_0), (y_1, x_1), (y_0, y_0), (y_1, y_1),
                                                    (y_1, a_0), (y_0, a_1), (y_0, b_0), (y_1, b_1))}
                m2 |= {(g, y): {g: -1} for g, y in ((a_0, y_0), (a_1, y_1), (b_0, y_0), (b_1, y_1))}
                self.check_tables(base, triple, m1, m2)

    def test_hopf_augmentations(self):
        """The p^2 - p + 1 augmentations of the Hopf link, u and v with w = -(1 + uv) a unit and s = w^-1; over F_3,
        five have t_0 = t_1 = -1, and H^* Hom_+ and |Aut| are as worked out by hand."""
        for p in (2, 3, 5):
            augs = all_augmentations(hopf_dga(p))
            expected = {(u, v, 0, 0): -(1 + u * v) % p for u, v in itertools.product(range(p), repeat=2)
                        if (1 + u * v) % p}
            self.assertEqual({e.values: e.units[1] for e in augs}, expected)
            self.assertTrue(all(e.units[0] * e.units[1] % p == 1 for e in augs))
            self.assertEqual(len(augs), p ** 2 - p + 1)
        base = hopf_dga(3)
        by_uv = {e.values[:2]: e for e in all_augmentations(base)}
        self.assertEqual(sum(e.units == (2, 2) for e in by_uv.values()), 5)
        for uv, e in by_uv.items():
            dimensions, automorphisms = ({0: 2, 1: 2}, 4) if uv == (0, 0) else ({0: 1, 1: 1}, 2)
            self.assertEqual(ac.cohomology_dimensions(base, e, e), dimensions)
            self.assertEqual(ac.automorphism_count(base, e), automorphisms)
            self.assertTrue(ac.are_isomorphic(base, e, e))
        self.assertEqual(ac.cohomology_dimensions(base, by_uv[0, 0], by_uv[1, 1]), {})
        self.assertEqual(ac.cohomology_dimensions(base, by_uv[0, 0], by_uv[1, 0]), {0: 1, 1: 1})
        self.assertFalse(ac.are_isomorphic(base, by_uv[0, 0], by_uv[1, 0]))

    def test_trefoil(self):
        """NRSSZ Section 4.4.3, over Z/2: H^0 Hom_+(e, e) is the unit's line and H^1 has dimension 2; for e_i != e_j,
        H^* Hom_+(e_i, e_j) is one-dimensional in degree 1; the five augmentations are pairwise not isomorphic."""
        base, _, augs = knot('trefoil', 2)
        self.assertEqual(len(augs), 5)
        for e_1, e_2 in itertools.product(augs, repeat=2):
            expected = {0: 1, 1: 2} if e_1 == e_2 else {1: 1}
            self.assertEqual(ac.cohomology_dimensions(base, e_1, e_2), expected)
            self.assertEqual(ac.are_isomorphic(base, e_1, e_2), e_1 == e_2)
        for e in augs:
            algebra = ac.endomorphism_algebra(base, e)
            self.assertEqual((algebra.dimension, algebra.unit), (1, {0: 1}))

    def test_m9_45(self):
        """Ng-Rutherford-Shende-Sivek's m(9_45) over F_2: five classes, with |Aut| = 1, 1, 1, 2, 2 (so the groupoid
        cardinality is 4), and their Theorem 1 holds."""
        pd = ll.PlatDiagram(n_strands=M9_45_2[0], front_crossings=M9_45_2[1], lazy_lch=True)
        pd.set_lch(coeff_mod=2, lazy_bilin=True)
        dga = pd.lch_dga
        dga.set_homotopy_classes()
        base = pd.lch_base_pointed_dga(2)
        automorphisms = sorted(ac.automorphism_count(base, ac.augmentation_from_dga(base, dga, dga.augmentations[c[0]]))
                               for c in dga.homotopy_classes)
        self.assertEqual(automorphisms, [1, 1, 1, 2, 2])
        self.assertTrue(rulings.nrss_check(pd).agrees())


class TestStructure(unittest.TestCase):
    """Properties of an A-infinity category that m_1 and m_2 must have, on small knots over several fields."""

    CASES = [(name, p, m) for name in SMALL_KNOTS for p, m in [(2, 0), (3, 0), (5, 0), (3, 2), (2, 1)]]

    def test_m1_squared_and_bilinearized_part(self):
        """m_1^2 = 0, and its chord part is the bilinearized differential of the DGA (e_1 left, e_2 right), transposed:
        Coeff_b(d_e a^{12}) for chords a, b."""
        rng = random.Random(1)
        for name, p, m in self.CASES:
            base, dga, augs = knot(name, p, m)
            for _ in range(5):
                i, j = rng.randrange(len(augs)), rng.randrange(len(augs))
                columns = ac.m1_columns(base, augs[i], augs[j])
                for b, column in columns.items():
                    image = {}
                    for a, c in column.items():
                        for a_2, c_2 in columns.get(a, {}).items():
                            image[a_2] = (image.get(a_2, 0) + c * c_2) % p
                    self.assertFalse(any(image.values()), (name, p, m, b))
                left, _ = dga.bilinearized_factors(dga.augmentation_values(dga.augmentations[i]))
                _, right = dga.bilinearized_factors(dga.augmentation_values(dga.augmentations[j]))
                bilinearized = {(g, x): c % p for g, column in dga._bilin_columns(left, right).items()
                                for x, c in column.items() if c % p}
                chord_part = {(a, b): c for b, column in columns.items() if b < base.n_generators
                              for a, c in column.items() if a < base.n_generators}
                self.assertEqual(chord_part, bilinearized, (name, p, m))

    def test_duality(self):
        """dim H^k Hom_+(e, e) = dim LCH^e_{1-k} (NRSSZ duality), which homotopy.homotopy_cardinality uses."""
        for name, p, m in self.CASES:
            base, dga, augs = knot(name, p, m)
            for aug, e in zip(dga.augmentations[:6], augs[:6], strict=False):
                linearized = homotopy.homology_dimensions(dga.bilin_poincare_poly(aug, aug))
                expected = {}
                for degree, n in linearized.items():
                    k = base.reduce_degree(1 - degree)
                    expected[k] = expected.get(k, 0) + n
                self.assertEqual(ac.cohomology_dimensions(base, e, e), expected, (name, p, m))

    def test_strict_unit(self):
        """-y^+ is a strict unit (NRSSZ Proposition 3.28): m_1(-y^+) = 0 in Hom_+(e, e), and m_2(-y^+, alpha) =
        alpha = m_2(alpha, -y^+) for every basis element alpha of Hom_+(e_1, e_2), on the chain level."""
        rng = random.Random(2)
        for name, p, m in self.CASES:
            base, _, augs = knot(name, p, m)
            e = rng.choice(augs)
            self.assertNotIn(base.y, ac.m1_columns(base, e, e))
            e_1, e_2 = rng.choice(augs), rng.choice(augs)
            left = ac.m2_coefficients(base, e_1, e_2, e_2)     # m_2(unit of e_2, alpha)
            right = ac.m2_coefficients(base, e_1, e_1, e_2)    # m_2(alpha, unit of e_1)
            for b in range(base.n_generators + 2):
                alpha = basis_vector(b)
                self.assertEqual(ac.m2(base, left, ac.unit(base), alpha), alpha, (name, p, m, b))
                self.assertEqual(ac.m2(base, right, alpha, ac.unit(base)), alpha, (name, p, m, b))

    def test_m2_on_cohomology(self):
        """m_2 of two cocycles is a cocycle, m_2 of a cocycle and a coboundary is a coboundary, and the product on
        H^0 Hom_+(e, e) is associative with the class of -y^+ as its unit."""
        for name, p, m in self.CASES:
            base, _, augs = knot(name, p, m)
            for e in augs[:4]:
                columns = ac.m1_columns(base, e, e)
                h0 = ac.cohomology(base, columns, 0)
                coefficients = ac.m2_coefficients(base, e, e, e)
                for a, b in itertools.product(h0.representatives + h0.coboundaries, repeat=2):
                    product = ac.m2(base, coefficients, a, b)
                    coordinates = h0.coordinates(product, p)    # raises unless product is a cocycle
                    if a in h0.coboundaries or b in h0.coboundaries:
                        self.assertFalse(any(coordinates), (name, p, m))
                algebra = ac.endomorphism_algebra(base, e)
                basis = [{i: 1} for i in range(algebra.dimension)]
                for u, v, w in itertools.product(basis, repeat=3):
                    self.assertEqual(algebra.multiply(algebra.multiply(u, v), w),
                                     algebra.multiply(u, algebra.multiply(v, w)), (name, p, m))
                for u in basis:
                    self.assertEqual(algebra.multiply(algebra.unit, u), u)
                    self.assertEqual(algebra.multiply(u, algebra.unit), u)


class TestLinkStructure(unittest.TestCase):
    """The checks of TestReference and TestStructure for links, with augmentations of different values on the t_j."""

    # (link, p, grading_mod, maslov_shifts)
    CASES = [(name, p, 0, None) for name in ('hopf', 'unlink', 'chain', 'L2a1_1', 'L4a1_1') for p in (2, 3)] + [
        ('hopf', 5, 0, None), ('m(L4a1)_2', 3, 2, None), ('L2a1_1', 2, 1, None), ('L4a1_1', 2, 0, [1, 0]),
        ('L4a1_1', 3, 0, [2, 0]), ('chain', 3, 2, [0, 2, 0])]

    @classmethod
    def setUpClass(cls):
        cls.links = []
        for name, p, grading_mod, shifts in cls.CASES:
            base, augs = link_augmentations(link(name, p), p, grading_mod, shifts)
            cls.links.append(((name, p, grading_mod, shifts), base, augs))

    def samples(self, size, count, seed):
        """(label, base, size augmentations) for each case: count random choices, each with as many different values on
        the t_j as there are, up to size."""
        rng = random.Random(seed)
        for label, base, augs in self.links:
            by_units = {}
            for e in augs:
                by_units.setdefault(e.units, []).append(e)
            for _ in range(count):
                units = rng.sample(sorted(by_units), min(size, len(by_units)))
                units += rng.choices(sorted(by_units), k=size - len(units))
                rng.shuffle(units)
                yield label, base, [rng.choice(by_units[u]) for u in units]

    def test_values_on_t(self):
        """The samples do have augmentations with different values on the t_j, except where there is only one."""
        several = {label[:2] for label, _, augs in self.links if len({e.units for e in augs}) > 1}
        self.assertEqual(several, {('hopf', 3), ('hopf', 5), ('chain', 3), ('L2a1_1', 3), ('L4a1_1', 3),
                                   ('m(L4a1)_2', 3)})

    def test_m_copies(self):
        """d^2 = 0 on the m-copies of NRSSZ Proposition 4.14, for m up to 3."""
        for label, base, _ in self.links:
            for m in (1, 2, 3):
                self.assertEqual(MCopy(base, m).d_squared(), {}, (label, m))

    def test_m1_and_m2_match_reference(self):
        for label, base, (e_1, e_2, e_3) in self.samples(3, 4, seed=7):
            self.assertEqual(ac.m1_columns(base, e_1, e_2), reference_m1_columns(base, e_1, e_2), label)
            self.assertEqual(ac.m2_coefficients(base, e_1, e_2, e_3), reference_m2_coefficients(base, e_1, e_2, e_3),
                             label)

    def test_leibniz(self):
        """m_1^2 = 0 and m_1(m_2(a, b)) = m_2(m_1(a), b) + (-1)^|a| m_2(a, m_1(b)) (NRSSZ Section 2.3) on the chain
        level, for basis elements a of Hom_+(e_2, e_3) and b of Hom_+(e_1, e_2)."""
        for label, base, (e_1, e_2, e_3) in self.samples(3, 6, seed=8):
            p = base.coeff_mod
            m1_12, m1_23, m1_13 = (ac.m1_columns(base, *pair) for pair in ((e_1, e_2), (e_2, e_3), (e_1, e_3)))
            for column in m1_12.values():
                self.assertEqual(ac._apply(as_matrix(base, m1_12), column, p), {}, label)
            coefficients = ac.m2_coefficients(base, e_1, e_2, e_3)
            for a, b in itertools.product(range(base.hom_dimension), repeat=2):
                left = ac._apply(as_matrix(base, m1_13), ac.m2(base, coefficients, {a: 1}, {b: 1}), p)
                right = ac.m2(base, coefficients, m1_23.get(a, {}), {b: 1})
                sign = (-1) ** (base.hom_degree(a) % 2)
                for g, c in ac.m2(base, coefficients, {a: 1}, m1_12.get(b, {})).items():
                    ac._add(right, g, sign * c, p)
                self.assertEqual(left, right, (label, a, b))

    def test_strict_unit(self):
        """-sum_j y_j^+ is a strict unit (NRSSZ Proposition 3.28), on Hom_+(e_1, e_2) with e_1 and e_2 different."""
        for label, base, (e_1, e_2) in self.samples(2, 5, seed=9):
            unit = ac.unit(base)
            self.assertEqual(ac._apply(as_matrix(base, ac.m1_columns(base, e_1, e_1)), unit, base.coeff_mod), {})
            left, right = ac.m2_coefficients(base, e_1, e_2, e_2), ac.m2_coefficients(base, e_1, e_1, e_2)
            for b in range(base.hom_dimension):
                self.assertEqual(ac.m2(base, left, unit, {b: 1}), {b: 1}, (label, b))
                self.assertEqual(ac.m2(base, right, {b: 1}, unit), {b: 1}, (label, b))

    def test_associative_on_cohomology(self):
        """m_2(m_2(c, b), a) - m_2(c, m_2(b, a)) is a coboundary for degree 0 cocycles a, b, c in Hom_+(e_1, e_2),
        Hom_+(e_2, e_3) and Hom_+(e_3, e_4)."""
        n_products = 0
        for label, base, augs in self.samples(4, 6, seed=10):
            for e_1, e_2, e_3, e_4 in (augs, augs[:1] * 4, augs[:1] * 2 + augs[1:2] * 2):
                p = base.coeff_mod
                h0 = {(i, j): ac.cohomology(base, ac.m1_columns(base, e, f), 0)
                      for i, j, e, f in ((1, 2, e_1, e_2), (2, 3, e_2, e_3), (3, 4, e_3, e_4), (1, 4, e_1, e_4))}
                m2_123, m2_234, m2_134, m2_124 = (ac.m2_coefficients(base, *triple) for triple in (
                    (e_1, e_2, e_3), (e_2, e_3, e_4), (e_1, e_3, e_4), (e_1, e_2, e_4)))
                for a, b, c in itertools.product(*(h0[i, i + 1].representatives for i in (1, 2, 3))):
                    first = ac.m2(base, m2_124, ac.m2(base, m2_234, c, b), a)
                    second = ac.m2(base, m2_134, c, ac.m2(base, m2_123, b, a))
                    self.assertEqual(h0[1, 4].coordinates(first, p), h0[1, 4].coordinates(second, p), label)
                    n_products += any(h0[1, 4].coordinates(first, p))
        self.assertGreater(n_products, 50)

    def test_duality(self):
        """dim H^k Hom_+(e_1, e_2) is the dimension in degree 1 - k of the bilinearized homology with e_2 on the left
        and e_1 on the right (NRSSZ Corollary 5.6, with the degrees of Section 5.2). The bilinearized differential is
        the transpose of the chord part of m_1 on Hom_+(e_2, e_1)."""
        for label, base, (e_1, e_2) in self.samples(2, 12, seed=11):
            expected = {}
            for degree, n in bilinearized_dimensions(base, e_2, e_1).items():
                expected[base.reduce_degree(1 - degree)] = n
            self.assertEqual(ac.cohomology_dimensions(base, e_1, e_2), expected, label)

    def test_duality_with_dga(self):
        """The same with DGA.bilin_poincare_poly, for pairs with the same values on the t_j."""
        rng = random.Random(12)
        for name, p, grading_mod, shifts in self.CASES:
            pd = link(name, p)
            base = pd.lch_base_pointed_dga(p, grading_mod, shifts)
            for units in t_unit_choices(pd.n_components, p):
                dga = pd.lch_dga_with_shifts(shifts, units, grading_mod)
                for _ in range(4 if dga.augmentations else 0):
                    aug_1, aug_2 = rng.choice(dga.augmentations), rng.choice(dga.augmentations)
                    e_1, e_2 = (ac.augmentation_from_dga(base, dga, aug) for aug in (aug_1, aug_2))
                    homology = homotopy.homology_dimensions(dga.bilin_poincare_poly(aug_2, aug_1))
                    self.assertEqual(ac.cohomology_dimensions(base, e_1, e_2),
                                     {base.reduce_degree(1 - degree): n for degree, n in homology.items() if n}, name)


class TestHigherOperations(unittest.TestCase):
    """aug_category.m_k, for every k >= 1."""

    @staticmethod
    def build(name, p, grading_mod=0):
        """(BasePointedDGA, augmentations) of a small knot or link."""
        if name in SMALL_KNOTS:
            base, _, augs = knot(name, p, grading_mod)
            return base, augs
        return link_augmentations(link(name, p), p, grading_mod)

    @staticmethod
    def on_basis(base, augs, basis):
        """m_k(b_k^+, ..., b_1^+) for basis = (b_k, ..., b_1)."""
        return ac.m_k(base, augs, [basis_vector(b) for b in basis])

    @staticmethod
    def random_vector(base, rng, degree=None):
        """A random nonzero vector, of this degree if it is given."""
        indices = range(base.hom_dimension) if degree is None else base.hom_basis(degree)
        vector = {}
        while not vector:
            vector = {b: c for b in indices if (c := rng.randrange(base.coeff_mod))}
        return vector

    def test_m1_and_m2(self):
        """m_1 and m_2 are those of m1_columns and m2, on all basis inputs."""
        rng = random.Random(20)
        cases = [(name, p, m) for name in SMALL_KNOTS for p, m in ((2, 0), (3, 0), (2, 1))]
        cases += [(name, p, 0) for name in SMALL_LINKS if name != 'm(L4a1)_2' for p in (2, 3)]
        for name, p, m in cases + [('hopf', 5, 0), ('m(L4a1)_2', 3, 2)]:
            base, all_augs = self.build(name, p, m)
            augs = rng.choices(all_augs, k=3)
            columns, coefficients = ac.m1_columns(base, *augs[:2]), ac.m2_coefficients(base, *augs)
            for a in range(base.hom_dimension):
                self.assertEqual(self.on_basis(base, augs[:2], (a,)), columns.get(a, {}), (name, p, m, a))
                for b in range(base.hom_dimension):
                    self.assertEqual(self.on_basis(base, augs, (a, b)), ac.m2(base, coefficients, {a: 1}, {b: 1}),
                                     (name, p, m, a, b))

    def test_literal_copies(self):
        """m_3 and m_4 agree with the literal 4- and 5-copies on all basis inputs. m(L4a1)_2, graded mod 2, has many
        nonzero m_3 with an input of even degree."""
        rng = random.Random(21)
        cases = [(name, 3) for name in ('hopf', 'unlink', 'trefoil', 'L2a1_1')] + [('hopf', 4), ('unlink', 4)]
        cases = [(name, k, p, 0) for name, k in cases for p in (2, 3)] + [('m(L4a1)_2', 3, 3, 2)]
        for name, k, p, grading_mod in cases:
            base, all_augs = self.build(name, p, grading_mod)
            copy = MCopy(base, k + 1)
            for _ in range(3):
                augs = rng.choices(all_augs, k=k + 1)
                table = reference_mk(copy, augs)
                self.assertTrue(table)
                for basis in itertools.product(range(base.hom_dimension), repeat=k):
                    self.assertEqual(self.on_basis(base, augs, basis), table.get(basis[::-1], {}), (name, p, basis))

    def relation_terms(self, base, augs, inputs):
        """The nonzero terms of the A-infinity relation (NRSSZ (2.1), with the Koszul signs) for inputs =
        (a_1, ..., a_n), a_1 in Hom_+(e_n, e_{n+1}) and a_n in Hom_+(e_1, e_2): (-1)^(r + st + s(|a_1| + ... + |a_r|))
        m_{r+1+t}(a_1, ..., a_r, m_s(a_{r+1}, ..., a_{r+s}), a_{r+s+1}, ..., a_n) for r + s + t = n."""
        n = len(inputs)
        degrees = [base.hom_degree(next(iter(a))) for a in inputs]
        terms = []
        for r, t in itertools.product(range(n), repeat=2):
            s = n - r - t
            if s < 1:
                continue
            inner = ac.m_k(base, augs[t:t + s + 1], inputs[r:r + s])
            outer = ac.m_k(base, augs[:t + 1] + augs[t + s:], [*inputs[:r], inner, *inputs[r + s:]])
            sign = (-1) ** ((r + s * t + s * sum(degrees[:r])) % 2)
            if outer:
                terms.append({g: sign * c for g, c in outer.items()})
        return terms

    def test_a_infinity_relations(self):
        """The relations for n = 3, 4 and 5 over F_3, on random homogeneous vectors, most of degree 1. Most samples give
        0 = 0 on the first links, so the samples with a nonzero term are counted. m_3 enters n = 5 only as
        m_3(.., m_3, ..), so its sign is seen by n = 3 and 4."""
        for name, grading_mod, count, enough in (('m(L4a1)_2', 2, 80, 20), ('L2a1_1', 0, 200, 15),
                                                 ('L4a1_1', 0, 200, 15)):
            base, all_augs = self.build(name, 3, grading_mod)
            degrees = sorted({base.hom_degree(b) for b in range(base.hom_dimension)})
            for n in (3, 4, 5):
                rng, n_nonzero = random.Random(n), 0
                for _ in range(count):
                    augs = rng.choices(all_augs, k=n + 1)
                    inputs = [self.random_vector(base, rng, 1 if rng.random() < 0.8 else rng.choice(degrees))
                              for _ in range(n)]
                    terms = self.relation_terms(base, augs, inputs)
                    total = Counter()
                    for term in terms:
                        total.update(term)
                    self.assertFalse(any(c % 3 for c in total.values()), (name, n, augs, inputs))
                    n_nonzero += bool(terms)
                self.assertGreater(n_nonzero, enough, (name, n))

    def test_linear(self):
        """m_k is linear in each input, also when the inputs mix degrees."""
        rng, n_nonzero = random.Random(23), 0
        for (name, m), k in itertools.product((('hopf', 0), ('L2a1_1', 0), ('m(L4a1)_2', 2)), (1, 2, 3, 4)):
            base, all_augs = self.build(name, 3, m)
            for i in list(range(k)) * 5:
                augs = rng.choices(all_augs, k=k + 1)
                inputs = [self.random_vector(base, rng) for _ in range(k)]
                other, factor = self.random_vector(base, rng), rng.choice((1, 2))
                expected = ac.m_k(base, augs, inputs)
                for g, c in ac.m_k(base, augs, [*inputs[:i], other, *inputs[i + 1:]]).items():
                    ac._add(expected, g, factor * c, 3)
                combined = dict(inputs[i])
                for b, c in other.items():
                    ac._add(combined, b, factor * c, 3)
                self.assertEqual(ac.m_k(base, augs, [*inputs[:i], combined, *inputs[i + 1:]]), expected, (name, k, i))
                n_nonzero += bool(expected)
        self.assertGreater(n_nonzero, 50)

    def test_mixed_degrees(self):
        """m_k of inputs that mix degrees is the sum over their basis elements, each with its own sign."""
        rng = random.Random(24)
        for (name, m), k in itertools.product((('hopf', 0), ('m(L4a1)_2', 2)), (2, 3)):
            base, all_augs = self.build(name, 3, m)
            for _ in range(3):
                augs = rng.choices(all_augs, k=k + 1)
                inputs = [self.random_vector(base, rng) for _ in range(k)]
                expected = {}
                for terms in itertools.product(*(vector.items() for vector in inputs)):
                    coefficient = math.prod(c for _, c in terms)
                    for g, c in self.on_basis(base, augs, [b for b, _ in terms]).items():
                        ac._add(expected, g, coefficient * c, 3)
                self.assertEqual(ac.m_k(base, augs, inputs), expected, (name, k))

    def test_strict_unit(self):
        """m_k is 0 for k >= 3 when one input is the unit -sum_j y_j^+ (NRSSZ Proposition 3.28)."""
        rng = random.Random(25)
        for (name, m), k in itertools.product((('trefoil', 0), ('L2a1_1', 0), ('m(L4a1)_2', 2)), (3, 4, 5)):
            base, all_augs = self.build(name, 3, m)
            for i in list(range(k)) * 3:
                augs = rng.choices(all_augs, k=k)
                augs.insert(k - i, augs[k - i - 1])     # inputs[i] is alpha_{k-i}, in Hom_+(e_{k-i}, e_{k-i+1})
                inputs = [self.random_vector(base, rng) for _ in range(k)]
                inputs[i] = ac.unit(base)
                self.assertEqual(ac.m_k(base, augs, inputs), {}, (name, k, i))

    def test_degree(self):
        """m_k has degree 2 - k."""
        rng, n_nonzero = random.Random(26), 0
        for (name, m), k in itertools.product((('L2a1_1', 0), ('L4a1_1', 0), ('m(L4a1)_2', 2)), (1, 2, 3, 4)):
            base, all_augs = self.build(name, 3, m)
            for _ in range(40):
                degrees = [rng.choice((0, 1, 1, 1, 1, 2)) for _ in range(k)]
                inputs = [self.random_vector(base, rng, d) for d in degrees]
                output = ac.m_k(base, rng.choices(all_augs, k=k + 1), inputs)
                expected = base.reduce_degree(sum(degrees) + 2 - k)
                self.assertTrue(all(base.hom_degree(g) == expected for g in output), (name, k, degrees))
                n_nonzero += bool(output)
        self.assertGreater(n_nonzero, 100)

    def test_unknot_and_unlink(self):
        """NRSSZ Section 4.4.2: m_k(x^+, ..., x^+) = (-1)^floor((k-1)/2) a^+, and m_k = 0 on all other basis inputs for
        k >= 3. The unlink is two copies, with no mixed terms. With the opposite orientation, whose words have t,
        m_k = 0 for k >= 3 (NRSSZ Remark 4.28)."""
        for p in (3, 5):
            base, _, (e,) = knot('unknot', p)
            opposite = with_t_inverted(base)
            for k in range(3, 7):
                for basis in itertools.product(range(3), repeat=k):
                    expected = {0: (-1) ** ((k - 1) // 2) % p} if set(basis) == {base.x} else {}
                    self.assertEqual(self.on_basis(base, [e] * (k + 1), basis), expected, (p, basis))
                    self.assertEqual(self.on_basis(opposite, [e] * (k + 1), basis), {}, (p, basis))
            base = unlink_dga(p)
            (e,) = all_augmentations(base)
            for k in range(3, 5):
                for basis in itertools.product(range(6), repeat=k):
                    a = next((j for j in range(2) if set(basis) == {base.x_index(j)}), None)
                    expected = {} if a is None else {a: (-1) ** ((k - 1) // 2) % p}
                    self.assertEqual(self.on_basis(base, [e] * (k + 1), basis), expected, (p, basis))

    @staticmethod
    def hopf_table(augs, p):
        """{(b_k, ..., b_1): m_k(b_k^+, ..., b_1^+)} for the Hopf link, worked out by hand from hopf_dga: all
        the nonzero ones for k >= 3, and four of them for k = 2."""
        a_0, a_1, b_0, b_1, x_0, x_1 = range(6)
        k = len(augs) - 1
        sign, w_inv = (-1) ** ((k - 1) // 2), pow(augs[k].units[1], -1, p)
        (_, v_1, _, _), (u_2, _, _, _) = augs[0].values, augs[1].values
        s_1, w_1 = augs[0].units
        table = {(x_1,) * k: {b_1: sign * w_1 * w_inv},
                 (x_1,) * (k - 1) + (a_1,): {b_1: sign * u_2 * w_inv},
                 (x_1,) * (k - 1) + (a_0,): {b_1: sign * v_1 * w_inv},
                 (x_1,) * (k - 2) + (a_0, a_1): {b_1: -sign * w_inv}}
        if k == 3:
            table[a_1, a_0, x_0] = {b_0: -s_1}
        return {key: {g: c % p for g, c in v.items() if c % p} for key, v in table.items()}

    def test_hopf(self):
        """The Hopf link over F_3 and F_5: all basis inputs for k = 3 and 4, and the nonzero ones for k up to 7."""
        rng = random.Random(27)
        for p in (3, 5):
            base = hopf_dga(p)
            all_augs = all_augmentations(base)
            for k, count in ((3, 6), (4, 2)):
                for _ in range(count):
                    augs = rng.choices(all_augs, k=k + 1)
                    table = self.hopf_table(augs, p)
                    for basis in itertools.product(range(base.hom_dimension), repeat=k):
                        self.assertEqual(self.on_basis(base, augs, basis), table.get(basis, {}), (p, augs, basis))
            for k in range(2, 8):
                for _ in range(20):
                    augs = rng.choices(all_augs, k=k + 1)
                    for basis, expected in self.hopf_table(augs, p).items():
                        self.assertEqual(self.on_basis(base, augs, basis), expected, (p, augs, basis))

    def test_refusals(self):
        base = hopf_dga(3)
        e = base.augmentation_from_values([0, 0, 0, 0], (-1, -1))
        with self.assertRaisesRegex(ValueError, 'at least one input'):
            ac.m_k(base, [e], [])
        for n_augs in (0, 3, 5):
            with self.assertRaisesRegex(ValueError, 'm_3 needs 4 augmentations'):
                ac.m_k(base, [e] * n_augs, [{0: 1}] * 3)
        for index in (-1, base.hom_dimension):
            with self.assertRaisesRegex(ValueError, 'no basis element'):
                ac.m_k(base, [e] * 3, [{0: 1}, {index: 1}])
        x = base.x_index(1)
        self.assertEqual(ac.m_k(base, [e] * 4, [{x: 4}, {x: -2, 0: 3}, {x: 1}]),
                         ac.m_k(base, [e] * 4, [{x: 1}] * 3))     # coefficients are read mod p


class TestAtlasLinks(unittest.TestCase):
    """The words of the two-component links of data/atlas_two_component_links.json, with both orientations of the second
    component."""

    def check_words(self, names):
        """Words are composable (which BasePointedDGA checks), d^2 = 0 over F_3 with the t_j not commuting (the 1-copy
        is the DGA itself), and a disk passes at most one base point. Links with a nonzero rotation number are graded
        mod 2."""
        for name, flips in itertools.product(names, ([False, False], [False, True])):
            pd = atlas.plat(name, orientation_flips=flips)
            pd.set_lch(coeff_mod=3, lazy_augs=True, lazy_bilin=True)
            base = pd.lch_base_pointed_dga(3, grading_mod=2 if any(knot['rot'] for knot in pd.knots) else 0)
            self.assertEqual(MCopy(base, 1).d_squared(), {}, (name, flips))
            for disk in pd.disks:
                letters = pd._base_point_letters(disk)
                self.assertLessEqual(len(letters), 1, (name, flips))
                exponents = [letters.count(ac.t_letter(j)) - letters.count(ac.t_inverse_letter(j)) for j in range(2)]
                self.assertEqual(exponents, pd.get_disk_base_point_exponents(disk), (name, flips))

    def test_words(self):
        """Every 15th link, and m(L4a1)_2, which has nonzero rotation numbers."""
        self.check_words(list(atlas.ATLAS_LINKS)[::15] + ['m(L4a1)_2'])

    @pytest.mark.slow
    def test_words_all(self):
        self.assertEqual(len(atlas.ATLAS_LINKS), 215)
        self.check_words(atlas.ATLAS_LINKS)


class TestAutAndIsomorphism(unittest.TestCase):

    def test_isomorphism_is_homotopy(self):
        """Isomorphism in H^0 Aug_+ is DGA homotopy for a knot with one base point (NRSSZ v3, Proposition 5.19): every
        pair of augmentations of the small knots, and of the first atlas knots, over F_2 and F_3."""
        plats = list(SMALL_KNOTS) + [(n, c) for _, n, c, _ in NG_ATLAS[:6]]
        n_isomorphic = 0
        for plat, p in itertools.product(plats, (2, 3)):
            pd = ll.PlatDiagram(*(SMALL_KNOTS[plat] if isinstance(plat, str) else plat), lazy_lch=True)
            if pd.n_components != 1 or pd.knots[0]['rot'] != 0:
                continue
            base, dga, augs = knot(plat, p)
            for i, j in itertools.combinations(range(min(len(augs), 12)), 2):
                isomorphic = ac.are_isomorphic(base, augs[i], augs[j])
                self.assertEqual(isomorphic, dga.are_homotopy_equivalent(dga.augmentations[i], dga.augmentations[j]),
                                 (plat, p, i, j))
                n_isomorphic += isomorphic
        self.assertGreater(n_isomorphic, 10)

    def test_aut_shortcut(self):
        """When dim LCH_1 = 1, H^0 Hom_+(e, e) is the unit's line and |Aut e| = q - 1, which
        homotopy.homotopy_cardinality uses."""
        for name, p in itertools.product(SMALL_KNOTS, (2, 3, 5)):
            base, dga, augs = knot(name, p)
            for aug, e in zip(dga.augmentations[:8], augs[:8], strict=False):
                if homotopy.homology_dimensions(dga.bilin_poincare_poly(aug, aug)).get(1) == 1:
                    self.assertEqual(ac.automorphism_count(base, e), p - 1, (name, p))

    def test_grid_cyclic_permutations(self):
        """Cyclically permuting a grid is a Legendrian isotopy (Ozsvath-Szabo-Thurston, arXiv:math/0611841), so the
        plats of the permuted grids have the same multiset of (linearized polynomial, |Aut|) over homotopy classes."""
        for name, _, _, x, o, _ in NG_PLATS[:4]:
            n = len(x)
            grids = [(x, o), (x[1:] + x[:1], o[1:] + o[:1]), ([v % n + 1 for v in x], [v % n + 1 for v in o])]
            for p in (2, 3):
                profiles = []
                for a, b in grids:
                    pd = ll.PlatDiagram.from_grid(X=a, O=b, lazy_lch=True)
                    base, dga, augs = knot((pd.n_strands, pd.front_crossings), p)
                    dga.set_homotopy_classes()
                    profiles.append(sorted(
                        (str(dga.bilin_poincare_poly(dga.augmentations[c[0]], dga.augmentations[c[0]])),
                         ac.automorphism_count(base, augs[c[0]])) for c in dga.homotopy_classes))
                self.assertEqual(profiles[1], profiles[0], (name, p))
                self.assertEqual(profiles[2], profiles[0], (name, p))


# Links with several augmentations in an isomorphism class, and one with a chord of degree -1 (the Hopf link without a
# flip)
ISOMORPHISM_LINKS = {name: SMALL_LINKS[name] for name in ('hopf', 'chain', 'L2a1_1', 'L4a1_1')} | {
    name: (atlas.ATLAS_LINKS[name]['n_strands'], atlas.ATLAS_LINKS[name]['front_crossings'], None)
    for name in ('m(L4a1)_1', 'L6a1_2')} | {'hopf, no flip': (4, [1, 1], None)}


class TestIsomorphismOfLinks(unittest.TestCase):
    """Isomorphism by linear algebra (NRSS, arXiv:1511.06724v1, Proposition 7 and Corollary 8)."""

    @staticmethod
    def build(name, p):
        """(PlatDiagram, BasePointedDGA, augmentations at every choice of units) of one of ISOMORPHISM_LINKS."""
        n_strands, crossings, flips = ISOMORPHISM_LINKS[name]
        pd = ll.PlatDiagram(n_strands=n_strands, front_crossings=crossings, orientation_flips=flips, lazy_lch=True)
        pd.set_lch(coeff_mod=p, lazy_augs=True, lazy_bilin=True)
        return pd, *link_augmentations(pd, p)

    def check_isomorphism(self, base, e_1, e_2, label):
        """isomorphism agrees with the listing method, and what it returns is closed, of degree 0 and nonzero on every
        y_j^+. Returns whether there is one."""
        alpha = ac.isomorphism(base, e_1, e_2)
        self.assertEqual(alpha is None, ac.isomorphism_by_enumeration(base, e_1, e_2) is None, label)
        self.assertEqual(ac.are_isomorphic(base, e_1, e_2), alpha is not None, label)
        if alpha is not None:
            self.assertEqual(ac.m_k(base, [e_1, e_2], [alpha]), {}, label)
            self.assertTrue(all(base.hom_degree(b) == 0 for b in alpha), label)
            self.assertTrue(all(alpha.get(base.y_index(j)) for j in range(base.n_components)), label)
        return alpha is not None

    def test_listing(self):
        """isomorphism and automorphism_count against the methods that list elements or use the algebra, on the small
        knots and links over F_2 and F_3, Z-graded and mod 2."""
        rng, n_different = random.Random(30), Counter()
        for name, p, m in itertools.product([*SMALL_KNOTS, *SMALL_LINKS], (2, 3), (0, 2)):
            if name == 'm(L4a1)_2' and m == 0:
                continue    # its rotation numbers are not 0
            kind = 'knot' if name in SMALL_KNOTS else 'link'
            base, augs = TestHigherOperations.build(name, p, m)
            augs = rng.sample(augs, min(len(augs), 12))
            for e in augs:
                self.assertEqual(ac.automorphism_count(base, e), ac.automorphism_count_from_algebra(base, e), (name, p))
                self.assertTrue(self.check_isomorphism(base, e, e, (name, p, m)))
            for e_1, e_2 in itertools.combinations(augs, 2):
                n_different[kind, m] += self.check_isomorphism(base, e_1, e_2, (name, p, m))
        self.assertGreater(min(n_different[kind, m] for kind in ('knot', 'link') for m in (0, 2)), 10, n_different)

    def test_grading_mod_1(self):
        """With grading_mod 1 the elements are listed. For the unknot over F_2, d a = 1 + t^-1, so a -> 1 and a -> 0 are
        augmentations, and m_1(x^+) = m_1(y^+) = a^+ makes x^+ + y^+ the only nonzero closed element between them, with
        inverse x^+ + y^+. |Aut e| is the number of units of the algebra, by testing each element."""
        base, _, augs = knot('unknot', 2, 1)
        self.assertEqual(sorted(e.values for e in augs), [(0,), (1,)])
        for e_1, e_2 in (augs, augs[::-1]):
            self.assertEqual(ac.isomorphism(base, e_1, e_2), {base.x: 1, base.y: 1})
        for name in ('trefoil', 'm8_21', 'L2a1_1'):
            base, augs = TestHigherOperations.build(name, 2, 1)
            for e in augs[:6]:
                self.assertEqual(ac.automorphism_count(base, e),
                                 ac.endomorphism_algebra(base, e).count_units_by_enumeration(), name)

    def test_rescaled_homotopy(self):
        """e_1 and e_2 are isomorphic exactly when they agree on the t_j and e_1 is DGA homotopic to some
        e'(a) = d_{r(a)} d_{c(a)}^-1 e_2(a) with units d_j (proof of NRSS Proposition 7). Half of the random pairs are
        from one class."""
        p, rng = 3, random.Random(31)
        for name in ('hopf', 'chain', 'L2a1_1', 'L4a1_1', 'm(L4a1)_1', 'L6a1_2'):
            pd, base, augs = self.build(name, p)
            dgas = {tuple(u % p for u in units): pd.lch_dga_with_shifts(t_values=units)
                    for units in t_unit_choices(pd.n_components, p)}

            def rescaled_homotopic(e_1, e_2, base=base, dgas=dgas):
                if e_1.units != e_2.units:
                    return False
                dga = dgas[e_1.units]
                for d in itertools.product(range(1, p), repeat=base.n_components):
                    values = [d[r] * pow(d[c], -1, p) * v % p for r, c, v in zip(
                        base.upper_components, base.lower_components, e_2.values, strict=True)]
                    if dga.are_homotopy_equivalent(*(dict(zip(dga.gradings, v, strict=True))
                                                     for v in (e_1.values, values))):
                        return True
                return False

            large = [c for c in ac.isomorphism_classes(base, augs) if len(c) > 1]
            answers = Counter()
            for k in range(60):
                i, j = rng.sample(rng.choice(large) if k % 2 else range(len(augs)), 2)
                isomorphic = ac.are_isomorphic(base, augs[i], augs[j])
                self.assertEqual(isomorphic, rescaled_homotopic(augs[i], augs[j]), (name, augs[i], augs[j]))
                answers[isomorphic] += 1
            self.assertGreaterEqual(answers[True], 30, name)
            self.assertGreater(answers[False], 5, name)

    def test_number_of_isomorphisms(self):
        """NRSS Corollary 8: the closed isomorphisms from e to all augmentations, over every choice of units, are
        (q - 1)^l q^r' in number, r' the number of chords of degree -1."""
        for name, p in itertools.product(('hopf', 'L2a1_1', 'm(L4a1)_1', 'hopf, no flip'), (2, 3)):
            _, base, augs = self.build(name, p)
            minus_one = base.gradings.count(-1)
            if name == 'hopf, no flip':
                self.assertEqual(minus_one, 1)
            for e_1 in augs:
                total = 0
                for e_2 in augs:
                    data = ac._degree_zero(base, e_1, e_2)
                    total += len(list(ac._isomorphisms_mod_kernel(base, data.lifts))) * p ** data.kernel_dimension
                self.assertEqual(total, (p - 1) ** base.n_components * p ** minus_one, (name, p, e_1))

    def test_classes_are_not_homotopy_classes(self):
        """Over F_3 the Hopf link has 4 isomorphism classes and 7 homotopy classes, and L4a1_1 has 31 and 61. The
        classes are those of the pairs."""
        for name, n_isomorphism, n_homotopy in (('hopf', 4, 7), ('L4a1_1', 31, 61)):
            pd, base, augs = self.build(name, 3)
            classes = ac.isomorphism_classes(base, augs)
            dgas = [pd.lch_dga_with_shifts(t_values=units) for units in t_unit_choices(2, 3)]
            self.assertEqual(len(classes), n_isomorphism)
            self.assertEqual(sum(len(homotopy.homotopy_classes(dga, dga.augmentations)) for dga in dgas), n_homotopy)
            self.assertEqual(sorted(i for c in classes for i in c), list(range(len(augs))))
            self.assertEqual(classes, sorted(sorted(c) for c in classes))
            for c, d in itertools.combinations_with_replacement(classes[:8], 2):
                self.assertEqual(ac.are_isomorphic(base, augs[c[-1]], augs[d[0]]), c == d, name)
        self.assertEqual(ac.isomorphism_classes(base, []), [])
        with self.assertRaisesRegex(ValueError, 'repeats'):
            ac.isomorphism_classes(base, [augs[0], augs[1], augs[0]])

    def test_vectors_with_no_zero(self):
        """The span of (1, 1, 0) and (0, 1, 1) is nonzero on each coordinate. Over F_2 none of its vectors is nonzero on
        all three, and over F_3 the two with coefficients (1, 1) and (2, 2) are."""
        for p, expected in ((2, []), (3, [(1, 1), (2, 2)])):
            base = ac.BasePointedDGA((), (), p, n_components=3)
            y = [base.y_index(j) for j in range(3)]
            lifts = [{y[0]: 1, y[1]: 1}, {y[1]: 1, y[2]: 1}]
            self.assertEqual(list(ac._isomorphisms_mod_kernel(base, lifts)), expected)

    def test_refusals(self):
        """More than MAX_ENUMERATION elements of W are refused: the unlink has p^2."""
        base = unlink_dga(3)
        (e,) = all_augmentations(base)
        with pytest.MonkeyPatch.context() as patch:
            patch.setattr(ac, 'MAX_ENUMERATION', 9)
            self.assertEqual(ac.automorphism_count(base, e), 4)
            patch.setattr(ac, 'MAX_ENUMERATION', 8)
            for function, arguments in ((ac.automorphism_count, (e,)), (ac.isomorphism, (e, e)),
                                        (ac.are_isomorphic, (e, e))):
                with self.assertRaisesRegex(ac.TooManyElements, r'3\^2'):
                    function(base, *arguments)


def class_representatives(plat, coeff_mod, grading_mod=0):
    """(BasePointedDGA, one augmentation of each homotopy class, in the order of homotopy_classes, the classes as lists
    of augmentations) of a knot."""
    base, dga, augs = knot(plat, coeff_mod, grading_mod)
    classes = [[augs[i] for i in c] for c in homotopy.homotopy_classes(dga, dga.augmentations)]
    return base, [c[0] for c in classes], classes


# {degree: dimension} of H^* Hom_+ between the 5 classes of augmentations of m(9_45) #2 over F_2, up to the order of the
# classes
M9_45_HOMS = {'A': {0: 1, 1: 2}, 'B': {1: 1}, 'C': {-1: 1, 0: 1, 1: 1}, 'D': {1: 1, 2: 1, 3: 1},
              'E': {-1: 1, 0: 2, 1: 2, 2: 1, 3: 1}, 'F': {-1: 1, 0: 1, 1: 1, 2: 1, 3: 1}}
M9_45_TABLE = [[M9_45_HOMS[name] for name in row] for row in ('ABBCC', 'BABCC', 'BBACC', 'DDDEF', 'DDDFE')]


class TestDimensionTable(unittest.TestCase):
    """hom_dimension_table and dimension_profiles."""

    @staticmethod
    def reordered(table, order):
        """The table with one permutation applied to its rows and columns."""
        return [[table[i][j] for j in order] for i in order]

    def test_trefoil(self):
        base, augs, _ = class_representatives('trefoil', 2)
        self.assertEqual(ac.hom_dimension_table(base, augs),
                         [[{0: 1, 1: 2} if i == j else {1: 1} for j in range(5)] for i in range(5)])

    def test_mirror(self):
        """The table of m(9_45) #2, and that of its Legendrian mirror, with rows and columns swapped. Each up to the
        order of the classes."""
        transposed = [list(column) for column in zip(*M9_45_TABLE, strict=True)]
        for plat, expected in ((M9_45_2, M9_45_TABLE), (legendrian_mirror(M9_45_2), transposed)):
            base, augs, _ = class_representatives(plat, 2)
            table = ac.hom_dimension_table(base, augs)
            self.assertIn(expected, [self.reordered(table, order) for order in itertools.permutations(range(5))])
            self.assertEqual(Counter(ac.dimension_profiles(table)), Counter(ac.dimension_profiles(expected)))
        self.assertNotEqual(Counter(ac.dimension_profiles(M9_45_TABLE)), Counter(ac.dimension_profiles(transposed)))

    def test_profiles(self):
        """A profile written out, and the same profiles in every order of the list."""
        a, b, c, d = (tuple(M9_45_HOMS[name].items()) for name in 'ABCD')
        profiles = ac.dimension_profiles(M9_45_TABLE)
        self.assertEqual(profiles[0], ac.DimensionProfile(a, (c, c, a, b, b), (a, b, b, d, d)))
        for order in itertools.permutations(range(5)):
            self.assertEqual(ac.dimension_profiles(self.reordered(M9_45_TABLE, order)), [profiles[i] for i in order])


class TestComposition(unittest.TestCase):
    """composition, its rank profile and product_profile."""

    CASES = [(M9_45_2, 2, 0), (M9_45_2, 3, 0), (M9_45_2, 2, 2), ('trefoil', 3, 0)]    # (plat, p, grading_mod)

    @staticmethod
    def degrees(base, e_1, e_2):
        return sorted(ac.cohomology_dimensions(base, e_1, e_2))

    def test_unit(self):
        """The unit of End(e) is the identity on both sides, in every degree."""
        for plat, p, m in self.CASES:
            base, augs, _ = class_representatives(plat, p, m)
            for e_1, e_2 in itertools.product(augs, repeat=2):
                one_1, one_2 = (ac.endomorphism_algebra(base, e).unit for e in (e_1, e_2))
                for i in self.degrees(base, e_1, e_2):
                    left = ac.composition(base, e_1, e_2, e_2, 0, i).products
                    right = ac.composition(base, e_1, e_1, e_2, i, 0).products
                    n = len(right)
                    self.assertEqual([ac._apply([row[a] for row in left], one_2, p) for a in range(n)],
                                     [{a: 1} for a in range(n)], (plat, p, m))
                    self.assertEqual([ac._apply(list(row), one_1, p) for row in right], [{b: 1} for b in range(n)])

    def test_associative(self):
        """(c b) a = c (b a) on every fourfold choice from four random classes, in all degrees where the three factors
        and the target have nonzero cohomology."""
        rng, n_nonzero = random.Random(6), 0
        for plat, p, m in self.CASES:
            base, augs, _ = class_representatives(plat, p, m)
            augs = rng.sample(augs, 4)
            products = functools.cache(lambda e_1, e_2, e_3, i, j: ac.composition(base, e_1, e_2, e_3, i, j).products)
            for e in itertools.product(augs, repeat=4):
                target = self.degrees(base, e[0], e[3])
                for i, j, k in itertools.product(*(self.degrees(base, e[n], e[n + 1]) for n in (2, 1, 0))):
                    if base.reduce_degree(i + j + k) not in target:
                        continue
                    cb, ba = products(*e[1:], i, j), products(*e[:3], j, k)
                    cb_a, c_ba = products(e[0], e[1], e[3], i + j, k), products(e[0], e[2], e[3], i, j + k)
                    for x, y, z in itertools.product(range(len(cb)), range(len(ba)), range(len(ba[0]))):
                        product = ac._apply([row[z] for row in cb_a], cb[x][y], p)
                        self.assertEqual(product, ac._apply(list(c_ba[x]), ba[y][z], p), (plat, p, m, i, j, k))
                        n_nonzero += bool(product)
        self.assertGreater(n_nonzero, 400)

    def test_endomorphism_algebra(self):
        """In degrees (0, 0) on End(e) the products are those of endomorphism_algebra."""
        for plat, p, m in self.CASES:
            base, augs, _ = class_representatives(plat, p, m)
            for e in augs:
                products = ac.composition(base, e, e, e, 0, 0).products
                self.assertEqual(products, ac.endomorphism_algebra(base, e).products, (plat, p, m))

    def test_isomorphic_augmentations(self):
        """The rank profile does not change when each augmentation is replaced by a random member of its class."""
        rng = random.Random(7)
        for plat, p, m in self.CASES:
            base, _, classes = class_representatives(plat, p, m)
            for _ in range(12):
                chosen = [rng.choice(classes) for _ in range(3)]
                e = [c[0] for c in chosen]
                i, j = (rng.choice(self.degrees(base, e[n], e[n + 1])) for n in (1, 0))
                others = [rng.choice(c) for c in chosen]
                self.assertEqual(ac.composition(base, *e, i, j).rank_profile(),
                                 ac.composition(base, *others, i, j).rank_profile(), (plat, p, m, i, j))

    def test_rank_profile_by_hand(self):
        """Over F_3, with b_0 a_0 = c_0, b_0 a_1 = c_1, b_1 a_0 = c_1 and b_1 a_1 = 0: b = s b_0 + t b_1 has rank 2 if
        s != 0 (6 of them) and 1 if s = 0 and t != 0 (2 of them). With b_1 a_0 = 0 instead, b has rank 0 when s = 0,
        and a = u a_0 + v a_1 has rank 1 unless it is 0."""
        product = ac.Composition((({0: 1}, {1: 1}), ({1: 1}, {})), (2, 2, 2), 3)
        ranks = ((0, 1), (1, 2), (2, 6))
        self.assertEqual(product.rank_profile(), ac.RankProfile((2, 2, 2), 2, ranks, ranks))
        product = ac.Composition((({0: 1}, {1: 1}), ({}, {})), (2, 2, 2), 3)
        self.assertEqual(product.rank_profile(), ac.RankProfile((2, 2, 2), 2, ((0, 3), (2, 6)), ((0, 1), (1, 8))))
        empty = ac.Composition((), (0, 1, 1), 3)
        self.assertEqual(empty.rank_profile(), ac.RankProfile((0, 1, 1), 0, ((0, 1),), ((0, 3),)))

    def test_too_many_elements(self):
        """rank_profile and product_profile refuse to list too many elements; composition lists none. On the trefoil
        H^1 Hom_+(e, e) has 3^2 elements, as the first factor (i = 1) and as the second (j = 1)."""
        base, augs, _ = class_representatives('trefoil', 3)
        e = augs[0]
        with pytest.MonkeyPatch.context() as patch:
            patch.setattr(ac, 'MAX_ENUMERATION', 9)
            expected = ac.product_profile(base, e)
            self.assertEqual([pair for pair, _ in expected], [(0, 0), (0, 1), (1, 0)])
            patch.setattr(ac, 'MAX_ENUMERATION', 8)
            for i, j, degree in ((1, 0, 'i'), (0, 1, 'j')):
                product = ac.composition(base, e, e, e, i, j)
                self.assertEqual(product.dimensions, (1 + i, 1 + j, 2))
                with self.assertRaisesRegex(ac.TooManyElements, rf'3\^2 elements of H\^{degree}'):
                    product.rank_profile()
            with self.assertRaises(ac.TooManyElements):
                ac.product_profile(base, e)


class TestFiniteAlgebra(unittest.TestCase):

    @staticmethod
    def polynomial_quotient(coefficients, p):
        """F_p[x]/(f) for the monic f = x^d + c_{d-1} x^{d-1} + ... + c_0 (coefficients = [c_0, ..., c_{d-1}])."""
        d = len(coefficients)

        def reduce(power):
            vector = {power: 1} if power < d else {}
            if power >= d:
                # x^power = x^(power - d) x^d = -x^(power - d) sum c_i x^i
                for i, c in enumerate(coefficients):
                    for k, v in reduce(power - d + i).items():
                        vector[k] = (vector.get(k, 0) - c * v) % p
            return {k: v for k, v in vector.items() if v}

        products = tuple(tuple(reduce(i + j) for j in range(d)) for i in range(d))
        return ac.FiniteAlgebra(products, {0: 1}, p)

    @staticmethod
    def product_algebra(first, second):
        """The direct product of two FiniteAlgebras over the same field."""
        d = first.dimension
        products = tuple(
            tuple(first.products[i][j] if i < d and j < d else
                  {k + d: v for k, v in second.products[i - d][j - d].items()} if i >= d and j >= d else {}
                  for j in range(d + second.dimension))
            for i in range(d + second.dimension))
        unit = dict(first.unit) | {k + d: v for k, v in second.unit.items()}
        return ac.FiniteAlgebra(products, unit, first.p)

    def test_commutative_unit_counts(self):
        """count_units (by the Frobenius structure) agrees with listing the units, for F_p[x]/(f) with f a product of
        irreducible and repeated factors, and for products of such algebras."""
        cases = [(2, [1, 1]), (2, [0, 0]), (2, [1, 0, 1]), (2, [1, 1, 0, 1]), (3, [1, 0]), (3, [2, 0, 0]),
                 (3, [1, 0, 1]), (2, [1, 1, 1, 1]), (5, [2, 0]), (2, [0, 1, 1, 1])]
        algebras = [self.polynomial_quotient(c, p) for p, c in cases]
        algebras += [self.product_algebra(a, b) for a, b in itertools.combinations(algebras, 2) if a.p == b.p
                     and a.p ** (a.dimension + b.dimension) <= 4096]
        for algebra in algebras:
            self.assertTrue(algebra.is_commutative())
            self.assertEqual(algebra.count_units(), algebra.count_units_by_enumeration(), algebra)

    def test_field_degrees(self):
        """_field_degrees inverts n_k = sum_i gcd(k, d_i)."""
        for degrees in ([1], [2], [1, 1, 2, 3], [4, 2, 2], [6], [1, 5]):
            s = sum(degrees)
            fixed = [sum(sympy.gcd(k, d) for d in degrees) for k in range(1, s + 1)]
            expected = {d: degrees.count(d) for d in set(degrees)}
            self.assertEqual(ac._field_degrees(fixed), expected)

    def test_non_commutative(self):
        """Upper triangular 2 x 2 matrices over F_p have (p - 1)^2 p units, listed; above MAX_ENUMERATION the count is
        refused."""
        # basis e_11, e_12, e_22
        products = ((({0: 1}), {1: 1}, {}), ({}, {}, {1: 1}), ({}, {}, {2: 1}))
        for p in (2, 3):
            algebra = ac.FiniteAlgebra(products, {0: 1, 2: 1}, p)
            self.assertFalse(algebra.is_commutative())
            self.assertEqual(algebra.count_units(), (p - 1) ** 2 * p)
        big = ac.FiniteAlgebra(products, {0: 1, 2: 1}, 47)
        with pytest.MonkeyPatch.context() as patch:
            patch.setattr(ac, 'MAX_ENUMERATION', 1000)
            with self.assertRaises(ac.TooManyElements):
                big.count_units()


class TestRefusals(unittest.TestCase):

    def test_refusals(self):
        with_handle = ll.PlatDiagram(n_strands=2, front_crossings=[], num_strands_per_handle=[2], lazy_lch=True)
        with_handle.set_lch(coeff_mod=2, lazy_augs=True, lazy_bilin=True)
        hopf = link('hopf', 3)
        rotating_link = link('m(L4a1)_2', 3)
        for method in ('lch_base_pointed_dga', 'lch_dga_with_shifts'):
            arguments = {'coeff_mod': 3} if method == 'lch_base_pointed_dga' else {}
            with self.assertRaisesRegex(ValueError, '1-handles'):
                getattr(with_handle, method)(**arguments)
            with self.assertRaisesRegex(ValueError, 'component 0 has degree -2 rot'):
                getattr(rotating_link, method)(**arguments)
            with self.assertRaisesRegex(ValueError, 'must be even'):
                getattr(hopf, method)(maslov_shifts=[1, 0], **arguments)
            with self.assertRaisesRegex(ValueError, 'one entry per component'):
                getattr(hopf, method)(maslov_shifts=[2], **arguments)
        with self.assertRaisesRegex(ValueError, 'one value per component'):
            hopf.lch_dga_with_shifts(t_values=(-1,))
        with self.assertRaisesRegex(ValueError, 'units'):
            hopf.lch_dga_with_shifts(t_values=(-1, 3))
        rotating = ll.PlatDiagram(n_strands=4, front_crossings=[0, 1, 2], lazy_lch=True)    # a knot with rot -2
        rotating.set_lch(coeff_mod=2, lazy_augs=True, lazy_bilin=True)
        for grading_mod in (0, 3):
            with self.assertRaisesRegex(ValueError, 'rot'):
                rotating.lch_base_pointed_dga(2, grading_mod)
        self.assertEqual(rotating.lch_base_pointed_dga(2, 4).grading_mod, 4)
        unset = ll.PlatDiagram(n_strands=4, front_crossings=[1, 1, 1], lazy_lch=True)
        with self.assertRaisesRegex(ValueError, 'set_lch'):
            unset.lch_base_pointed_dga(2)
        with self.assertRaisesRegex(ValueError, 'set_lch'):
            unset.lch_dga_with_shifts()
        with self.assertRaisesRegex(ValueError, 'prime'):
            ac.BasePointedDGA((0,), ((),), coeff_mod=4)
        with self.assertRaisesRegex(ValueError, 'odd'):
            ac.BasePointedDGA((0,), ((),), coeff_mod=3, grading_mod=1)
        with self.assertRaisesRegex(ValueError, 'reduced'):
            ac.BasePointedDGA((2,), ((),), coeff_mod=2, grading_mod=2)
        with self.assertRaisesRegex(ValueError, 'one differential'):
            ac.BasePointedDGA((0,), (), coeff_mod=2)
        with self.assertRaisesRegex(ValueError, 'Words'):
            ac.BasePointedDGA((0,), (((1, (5,)),),), coeff_mod=2)
        base, _, augs = knot('trefoil', 3)
        with self.assertRaisesRegex(ValueError, 'not an augmentation'):
            base.augmentation_from_values([0] * base.n_generators, -1)
        with self.assertRaisesRegex(ValueError, 'one value per generator'):
            base.augmentation_from_values([0] * (base.n_generators - 1), -1)
        degree_one = base.gradings.index(1)
        with self.assertRaisesRegex(ValueError, 'outside degree 0'):
            base.augmentation_from_values([int(g == degree_one) for g in range(base.n_generators)], -1)
        with self.assertRaisesRegex(ValueError, 'one coefficient'):
            ac.augmentation_from_dga(base, lch_dga(4, [1, 1], 3), {})
        h0 = ac.cohomology(base, ac.m1_columns(base, augs[0], augs[0]), 0)
        with self.assertRaisesRegex(ValueError, 'not a cocycle'):
            h0.coordinates({base.x: 1}, 3)
        with pytest.MonkeyPatch.context() as patch:
            patch.setattr(ac, 'MAX_ENUMERATION', 0)
            with self.assertRaises(ac.TooManyElements):
                ac.are_isomorphic(base, augs[0], augs[0])


if __name__ == '__main__':
    unittest.main()
