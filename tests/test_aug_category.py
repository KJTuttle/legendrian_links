"""The augmentation category Aug_+ of a knot (algebra/aug_category.py): Hom_+ with m_1 and m_2 after
Ng-Rutherford-Shende-Sivek-Zaslow (NRSSZ, arXiv:1502.04939, Proposition 4.26), |Aut e| and isomorphism of augmentations.

The reference is aug_category_reference.py, which writes out the 2- and 3-copy DGAs of Proposition 4.26 as
non-commutative polynomials and reads m_1 and m_2 off the conjugated differential. The worked examples are NRSSZ's
unknot and trefoil (Sections 4.4.2 and 4.4.3) and Ng-Rutherford-Shende-Sivek's m(9_45) (arXiv:1511.06724, Section 1)."""
import itertools
import random
import unittest
from collections import Counter

import pytest
import sympy

import legendrian_links as ll
from aug_category_reference import MCopy, reference_m1_columns, reference_m2_coefficients
from legendrian_links import atlas, rulings
from legendrian_links.algebra import DGA, Differential, aug_category as ac, homotopy
from legendrian_links.data import LINKS
from legendrian_links.lch import t_unit_choices
from test_grid_input import NG_PLATS
from test_homotopy import M9_45_2, lch_dga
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
        trying all values, and as many as set_lch(t_values='all')."""
        for name, p in itertools.product(('hopf', 'unlink', 'chain', 'L2a1_1'), (2, 3)):
            pd = link(name, p)
            base, augs = link_augmentations(pd, p)
            self.assertEqual(len(set(augs)), len(augs))
            self.assertEqual(set(augs), set(all_augmentations(base)), (name, p))
            pd.set_lch(coeff_mod=p, lazy_bilin=True, t_values='all')
            self.assertEqual(sum(pd.lch_n_augs_by_t.values()), len(augs), (name, p))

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
