"""The L-infinity operations of plats (l_infinity_plat.py): the Hamiltonian that is read from the disks satisfies the
master equation, l_1 is the LCH differential, and the string part of l_2 agrees with Ng's count of arcs. The numbers
are from Ng, arXiv:2311.14614v2. The values of l_1 and l_2 on the two families of plats are not in the paper: they were
computed from its definitions. Every random test counts its nonzero cases, so it cannot pass on zeros."""
import random
import unittest
from collections import Counter
from itertools import combinations, permutations

import pytest
import sympy

from l_infinity_examples import (
    chi,
    chord_and_base_point_letters,
    difference,
    l_infinity_relation,
    minus_one_to,
    move_base_point,
    random_monomial,
    random_plats,
    string_part_from_arcs,
)
from legendrian_links.algebra.l_infinity import Letter, linear_combination
from legendrian_links.data import LINKS
from legendrian_links.l_infinity_plat import l_infinity_algebra
from legendrian_links.plat_diagram import PlatDiagram

TREFOIL = (4, [1, 1, 1])


def torus_plat(crossings):
    """The two-strand torus link with the second component reversed, so that every front crossing is positive."""
    return PlatDiagram(4, [1] * crossings, orientation_flips=[True, False])


def plat_of(name):
    return PlatDiagram(LINKS[name]['n_strands'], LINKS[name]['front_crossings'])


def in_r3(larger):
    """The links of links.json without 1-handles that have more than 24 crossings (larger), or at most 24."""
    return [name for name, link in LINKS.items() if not link.get('num_strands_per_handle')
            and (len(link['front_crossings']) > 24) == larger]


class TestMasterEquation(unittest.TestCase):
    """Proposition 2.32: delta(h) = 1/2 {h, h}. It involves every sign of h, delta and the bracket."""

    def check(self, pd):
        """Check the equation and return the number of terms of its sides. A failure shows only a few terms, since
        assertEqual would take minutes to compare sides with thousands of terms."""
        algebra = l_infinity_algebra(pd)
        left, right = algebra.master_equation_sides()
        wrong = difference(left, right)
        if wrong:
            some = dict(list(wrong.items())[:5])
            self.fail(f"The sides differ in {len(wrong)} terms, such as {algebra.to_string(some)}")
        return len(left)

    def test_small_plats(self):
        for pd, terms in ((PlatDiagram(*TREFOIL), 8), (torus_plat(2), 4), (torus_plat(4), 20)):
            with self.subTest(crossings=pd.front_crossings):
                self.assertEqual(self.check(pd), terms)

    def test_random_plats(self):
        plats = random_plats(200, seed=232)
        nonzero = two_positive = rotating = 0
        for pd in plats:
            with self.subTest(n_strands=pd.n_strands, crossings=pd.front_crossings, flips=pd.orientation_flips):
                terms = self.check(pd)
                nonzero += terms > 0
                two_positive += terms > 0 and any(len(disk.pos_corners) == 2 for disk in pd.disks)
                rotating += terms > 0 and any(knot['rot'] for knot in pd.knots)
        self.assertGreater(nonzero, 80)
        self.assertGreater(two_positive, 40)
        self.assertGreater(rotating, 20)

    def test_links(self):
        for name in in_r3(larger=False):
            with self.subTest(link=name):
                # Only for the unknot, with its one chord, are both sides 0
                self.assertEqual(self.check(plat_of(name)) > 0, name != 'unknot')

    @pytest.mark.slow
    def test_larger_links(self):
        names = in_r3(larger=True)
        self.assertIn('K13n3158', names)
        for name in names:
            with self.subTest(link=name):
                self.assertGreater(self.check(plat_of(name)), 0)


class TestAgainstLCH(unittest.TestCase):
    """l_1 is the LCH differential of the repo with commuting generators, after q_j -> -q_j for |q_j| even."""

    def differential(self, pd, algebra, index):
        """d q_index of pd.lch_dga, as an element, after the change of signs."""
        q_index = {g.symbol: j for j, g in enumerate(pd.lch_generators, 1)}
        t_index = {t: i for i, t in enumerate(pd.t_symbols, 1)}

        def sign(j):
            return -minus_one_to(algebra.data.chord_degrees[j - 1])

        terms = []
        symbol = pd.lch_generators[index - 1].symbol
        for term in sympy.Add.make_args(sympy.expand(pd.lch_dga.differentials[symbol].expression)):
            coefficient, word = sign(index), []
            for factor in sympy.Mul.make_args(term):
                if factor.is_number:
                    coefficient *= int(factor)
                    continue
                base, exponent = factor.as_base_exp()
                letter = (Letter('t', t_index[base], minus_one_to(int(exponent) < 0)) if base in t_index
                          else Letter('q', q_index[base]))
                word += [letter] * abs(int(exponent))
                if letter.kind == 'q':
                    coefficient *= sign(letter.number) ** int(exponent)
            terms.append((coefficient, algebra.word(word)))
        return linear_combination(terms)

    def test_l1(self):
        nonzero = 0
        for pd in [PlatDiagram(*TREFOIL), torus_plat(4)] + random_plats(60, seed=33):
            pd.set_lch(coeff_mod=0, lazy_augs=True, lazy_bilin=True)
            algebra = l_infinity_algebra(pd)
            for j in range(1, algebra.n_chords + 1):
                with self.subTest(n_strands=pd.n_strands, crossings=pd.front_crossings, chord=j):
                    value = algebra.l(algebra.letter(Letter('q', j)))
                    self.assertEqual(value, self.differential(pd, algebra, j))
                    nonzero += bool(value)
        self.assertGreater(nonzero, 100)


class TestTwoFamilies(unittest.TestCase):
    """Every l_1 and l_2 of two different letters q_j, t_i."""

    def check(self, algebra, h_2, l_1, l_2):
        self.assertEqual(algebra.h(2), algebra.element(h_2))
        letters = list(map(str, chord_and_base_point_letters(algebra)))
        for x in letters:
            with self.subTest(x=x):
                self.assertEqual(algebra.l(algebra.element(x)), algebra.element(l_1.get(x, "0")))
        for pair in combinations(letters, 2):
            with self.subTest(pair=pair):
                self.assertEqual(algebra.l(*map(algebra.element, pair)), algebra.element(l_2.get(pair, "0")))

    def test_trefoil(self):
        self.check(
            l_infinity_algebra(PlatDiagram(*TREFOIL)), "p_1 p_2 + p_2 p_3",
            {"q_4": "1 - t_1^-1 q_1 - t_1^-1 q_3 - t_1^-1 q_1 q_2 q_3", "q_5": "1 + q_1 + q_3 + q_1 q_2 q_3"},
            {("q_1", "q_2"): "-1 - q_1 q_2", ("q_2", "q_3"): "-1 - q_2 q_3", ("q_1", "q_3"): "q_1 q_3"})

    def test_torus_links(self):
        for n in (1, 2):
            algebra = l_infinity_algebra(torus_plat(2 * n))
            l_2 = {}
            for i in range(1, 2 * n + 1):
                l_2[f"q_{i}", "t_1"] = f"{minus_one_to(i)} q_{i} t_1"
                l_2[f"q_{i}", "t_2"] = f"{minus_one_to(i + 1)} q_{i} t_2"
                for j in range(i + 1, 2 * n + 1):
                    l_2[f"q_{i}", f"q_{j}"] = f"{minus_one_to(i + j + 1)} q_{i} q_{j}" + (" + 1" if j == i + 1 else "")
            for x_1, x_2 in combinations(map(str, chord_and_base_point_letters(algebra)), 2):
                with self.subTest(n=n, x_1=x_1, x_2=x_2):
                    self.assertEqual(algebra.l(algebra.element(x_1), algebra.element(x_2)),
                                     algebra.element(l_2.get((x_1, x_2), "0")))
            self.assertEqual(algebra.h(2), algebra.element(
                ' '.join(f"- p_{i} p_{i + 1}" for i in range(1, 2 * n))))


class TestIdentities(unittest.TestCase):
    def setUp(self):
        self.rng = random.Random(39)
        self.algebras = [l_infinity_algebra(pd) for pd in random_plats(30, seed=38)]

    def test_string_part(self):
        """Proposition 3.8."""
        nonzero = 0
        for algebra in self.algebras:
            for x_1, x_2 in permutations(chord_and_base_point_letters(algebra), 2):
                with self.subTest(crossings=algebra.data.components, x_1=str(x_1), x_2=str(x_2)):
                    value = algebra.string_part(algebra.letter(x_1), algebra.letter(x_2))
                    self.assertEqual(value, string_part_from_arcs(algebra, x_1, x_2))
                    nonzero += bool(value)
        self.assertGreater(nonzero, 100)

    def test_operations(self):
        """Propositions 3.4 and 3.6: symmetry of l_2, the Leibniz rule for l_1 and l_2, and the relations for up to 3
        inputs. l_3 and the relation for 4 inputs are tested in test_l_infinity.py, on data where they are not 0."""
        nonzero = Counter()
        for algebra in self.algebras:
            for _ in range(10):
                x, y, z = (random_monomial(algebra, self.rng) for _ in range(3))
                for xs in ((x,), (x, y), (x, y, z)):
                    total, kinds = l_infinity_relation(algebra, xs)
                    self.assertEqual(total, {})
                    nonzero.update(kinds)
                value = algebra.l(y, x)
                sign = chi((1, 0), [algebra.degree(x), algebra.degree(y)])
                self.assertEqual(value, linear_combination([(sign, algebra.l(x, y))]))
                nonzero['symmetry'] += bool(value)
                for xs in ((), (x,)):
                    sign = minus_one_to((sum(map(algebra.degree, xs)) + len(xs) + 1) * algebra.degree(y))
                    expected = linear_combination([(1, algebra.multiply(algebra.l(*xs, y), z)),
                                                   (sign, algebra.multiply(y, algebra.l(*xs, z)))])
                    self.assertEqual(algebra.l(*xs, algebra.multiply(y, z)), expected)
                    nonzero['Leibniz', len(xs) + 1] += bool(expected)
        for case in ((1, 2), (2, 1), (2, 2), 'symmetry', ('Leibniz', 1), ('Leibniz', 2)):
            with self.subTest(case=case):
                self.assertGreater(nonzero[case], 20)

    def test_moving_a_base_point(self):
        """Lemma 5.5 and Proposition 5.6 for k = 1 and 2, for several moves in a row."""
        nonzero, moves = Counter(), 0
        for algebra in self.algebras[:12]:
            for step in range(6):
                moved = move_base_point(algebra, step % algebra.n_base_points + 1)
                assert moved is not None   # each component has one base point and at least one chord end
                new, f = moved
                moves += 1
                self.assertEqual(new.hamiltonian, f(algebra.hamiltonian))
                left, right = new.master_equation_sides()
                self.assertEqual(left, right)
                for k in (1, 2):
                    for _ in range(8):
                        xs = [random_monomial(algebra, self.rng) for _ in range(k)]
                        value = algebra.l(*xs)
                        self.assertEqual(new.l(*map(f, xs)), f(value))
                        nonzero[k] += bool(value)
                algebra = new
        self.assertEqual(moves, 72)
        self.assertGreater(min(nonzero[1], nonzero[2]), 100)


class TestRefusals(unittest.TestCase):
    def test_one_handles(self):
        with self.assertRaisesRegex(ValueError, "1-handles"):
            l_infinity_algebra(PlatDiagram(4, [1], num_one_handle=1, num_strands_per_handle=[2]))

    def test_lazy_disks(self):
        with self.assertRaisesRegex(ValueError, "lazy_disks"):
            l_infinity_algebra(PlatDiagram(*TREFOIL, lazy_disks=True))


if __name__ == "__main__":
    unittest.main()
