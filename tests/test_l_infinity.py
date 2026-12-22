"""The L-infinity operations on the commutative Chekanov-Eliashberg algebra (algebra/l_infinity.py) for links given as
data: Ng's Hopf link and (2, 2n) torus links, an algebra with a nonzero l_3, and the identities that Ng proves. All
numbers are from Ng, arXiv:2311.14614v2. The values of l_1 and l_2 on the Hopf link are not in the paper: they were
computed from its definitions. test_l_infinity_plats.py has the tests on plats."""
import random
import unittest
from collections import Counter
from fractions import Fraction
from itertools import combinations, combinations_with_replacement, permutations, product

from l_infinity_examples import (
    HOPF_COMPONENTS,
    HOPF_WORDS,
    algebra_with_l3,
    chi,
    chord_and_base_point_letters,
    difference,
    hopf,
    hopf_data,
    l_infinity_relation,
    link_data,
    minus_one_to,
    move_base_point,
    random_monomial,
    string_part_from_arcs,
    torus_link_part,
)
from legendrian_links.algebra.l_infinity import Letter, LInfinityAlgebra, linear_combination, parse_word


class AlgebraTestCase(unittest.TestCase):
    def assert_element(self, algebra, actual, expected):
        """Compare an element with one written as a string."""
        self.assertEqual(algebra.to_string(actual), algebra.to_string(algebra.element(expected)))
        self.assertEqual(actual, algebra.element(expected))


class TestHopfLink(AlgebraTestCase):
    """The running example of the paper (Figure 3)."""

    def setUp(self):
        self.algebra = hopf()

    def l(self, *texts):
        return self.algebra.l(*map(self.algebra.element, texts))

    def test_hamiltonian(self):
        """Example 2.16, and the two sides of the master equation (Example 2.34), with 4 terms each."""
        self.assert_element(self.algebra, self.algebra.hamiltonian, ' + '.join(HOPF_WORDS))
        self.assert_element(self.algebra, self.algebra.h(2), "t_2 p_2 t_3^-1 p_1")
        self.assertEqual(self.algebra.h(3), {})
        left, right = self.algebra.master_equation_sides()
        self.assertEqual(left, right)
        self.assertEqual(len(left), 4)

    def test_bracket(self):
        """Example 2.19."""
        a = self.algebra
        bracket = a.bracket(a.element("t_1 q_1 t_3 q_2 p_3"), a.element("t_2 p_2 t_3^-1 p_1"))
        self.assert_element(a, bracket, "t_1 t_2 p_2 q_2 p_3 - t_1 q_1 p_1 t_2 p_3")

    def test_delta(self):
        """Example 2.25."""
        for x, expected in {
            "t_2": "- q_1 p_1 t_2",
            "q_1": "- q_1 p_1 q_1 - q_1 p_4 q_4 + q_1 q_4 p_4 + q_1 q_2 p_2",
            "p_1": "- q_2 p_2 p_1 - q_4 p_4 p_1 + p_4 q_4 p_1",
        }.items():
            with self.subTest(x=x):
                self.assert_element(self.algebra, self.algebra.delta(self.algebra.element(x)), expected)

    def test_l1(self):
        expected = {"q_3": "1 + t_1 t_2 + t_1 t_3 q_1 q_2", "q_4": "1 + t_3^-1 + t_2^-1 q_1 q_2"}
        for letter in map(str, chord_and_base_point_letters(self.algebra)):
            with self.subTest(letter=letter):
                self.assert_element(self.algebra, self.l(letter), expected.get(letter, "0"))

    def test_l2_on_letters(self):
        expected = {
            ("q_1", "q_2"): "t_2 t_3^-1 - 1/2 q_1 q_2",
            ("q_1", "t_1"): "-1/2 t_1 q_1", ("q_1", "t_2"): "-1/2 t_2 q_1", ("q_1", "t_3"): "t_3 q_1",
            ("q_2", "t_1"): "1/2 t_1 q_2", ("q_2", "t_2"): "1/2 t_2 q_2", ("q_2", "t_3"): "-t_3 q_2",
        }
        for pair in combinations(map(str, chord_and_base_point_letters(self.algebra)), 2):
            with self.subTest(pair=pair):
                self.assert_element(self.algebra, self.l(*pair), expected.get(pair, "0"))

    def test_l2_on_products(self):
        self.assert_element(self.algebra, self.l("q_1 t_1", "q_2"), "t_1 t_2 t_3^-1 - t_1 q_1 q_2")
        self.assert_element(self.algebra, self.l("q_1 q_3", "q_2 q_4"),
                            "t_2 t_3^-1 q_3 q_4 - 1/2 q_1 q_2 q_3 q_4")

    def test_string_part(self):
        """Proposition 3.8."""
        nonzero = 0
        for x_1, x_2 in permutations(chord_and_base_point_letters(self.algebra), 2):
            with self.subTest(x_1=str(x_1), x_2=str(x_2)):
                value = self.algebra.string_part(self.algebra.letter(x_1), self.algebra.letter(x_2))
                self.assertEqual(value, string_part_from_arcs(self.algebra, x_1, x_2))
                nonzero += bool(value)
        self.assertEqual(nonzero, 14)

    def test_relations_on_triples_of_letters(self):
        nonzero = Counter()
        letters = [self.algebra.letter(x) for x in chord_and_base_point_letters(self.algebra)]
        for xs in product(letters, repeat=3):
            total, kinds = l_infinity_relation(self.algebra, xs)
            self.assertEqual(total, {})
            nonzero.update(kinds)
        self.assertGreater(nonzero[2, 2], 20)


class TestTorusLinks(AlgebraTestCase):
    def test_bracket(self):
        """The bracket of the (2, 2n) torus link (Proposition 3.11, whose first line is for j >= i + 2)."""
        for n in (1, 2):
            algebra = torus_link_part(n)
            top = 2 * n + 2
            expected = {("t_1", "t_2"): "0"}
            for i in range(1, top + 1):
                expected[f"q_{i}", "t_1"] = f"{minus_one_to(i + 1)} q_{i} t_1"
                expected[f"q_{i}", "t_2"] = f"{minus_one_to(i)} q_{i} t_2"
                for j in range(i + 1, top + 1):
                    expected[f"q_{i}", f"q_{j}"] = f"{minus_one_to(i + j + 1)} q_{i} q_{j}"
                if i < top:
                    expected[f"q_{i}", f"q_{i + 1}"] = f"q_{i} q_{i + 1} + 1"
            expected["q_1", f"q_{top}"] = f"q_1 q_{top} - t_1 t_2^-1"
            for (x_1, x_2), value in expected.items():
                with self.subTest(n=n, x_1=x_1, x_2=x_2):
                    self.assert_element(algebra, algebra.l(algebra.element(x_1), algebra.element(x_2)), value)


class TestNonzeroL3(AlgebraTestCase):
    """Algebraic test data, not a link diagram (see algebra_with_l3)."""

    def setUp(self):
        self.algebra = algebra_with_l3()

    def test_hamiltonian(self):
        self.assertEqual(len(self.algebra.hamiltonian), 16)
        self.assertTrue(self.algebra.h(3))
        left, right = self.algebra.master_equation_sides()
        self.assertEqual(left, right)
        self.assertEqual(len(left), 6)

    def test_l3_on_letters(self):
        letters = chord_and_base_point_letters(self.algebra)
        for xs in combinations_with_replacement(letters, 3):
            with self.subTest(xs=' '.join(map(str, xs))):
                expected = "t_2 t_3^-1 q_3 q_4" if xs == parse_word("q_1 q_2 q_3") else "0"
                self.assert_element(self.algebra, self.algebra.l(*map(self.algebra.letter, xs)), expected)


class TestIdentities(unittest.TestCase):
    """The identities of Sections 2 and 3 on random products of up to 3 letters, for the Hopf link and for the data with
    a nonzero l_3. Each test counts the nonzero cases, so it cannot pass on zeros."""

    def setUp(self):
        self.rng = random.Random(2311)
        self.with_l3 = algebra_with_l3()
        self.algebras = [hopf(), self.with_l3]

    def samples(self, algebra, k, count, kinds='qt'):
        return [[random_monomial(algebra, self.rng, kinds) for _ in range(k)] for _ in range(count)]

    def test_degrees(self):
        """l_k has degree k - 2."""
        for algebra in self.algebras:
            nonzero = Counter()
            for k in (1, 2, 3):
                for xs in self.samples(algebra, k, 300):
                    value = algebra.l(*xs)
                    if value:
                        nonzero[k] += 1
                        self.assertEqual(algebra.degree(value), sum(map(algebra.degree, xs)) + k - 2)
            self.assertGreater(min(nonzero[1], nonzero[2]), 50)
        self.assertGreater(nonzero[3], 1)   # from algebra_with_l3, the last one

    def test_bracket_rules(self):
        """Proposition 2.20: symmetry and the two Leibniz rules, with letters p."""
        algebra, nonzero = self.algebras[0], Counter()
        for x, y, z in self.samples(algebra, 3, 400, 'qpt'):
            a, b, c = map(algebra.degree, (x, y, z))
            bracket, multiply = algebra.bracket, algebra.multiply
            symmetry = linear_combination([(minus_one_to(a * b + a + b), bracket(x, y))])
            self.assertEqual(bracket(y, x), symmetry)
            second = linear_combination([(1, multiply(bracket(x, y), z)),
                                         (minus_one_to((a + 1) * b), multiply(y, bracket(x, z)))])
            self.assertEqual(bracket(x, multiply(y, z)), second)
            first = linear_combination([(1, multiply(x, bracket(y, z))),
                                        (minus_one_to(b * (c + 1)), multiply(bracket(x, z), y))])
            self.assertEqual(bracket(multiply(x, y), z), first)
            nonzero.update(symmetry=bool(symmetry), second=bool(second), first=bool(first))
        self.assertGreater(min(nonzero.values()), 40)

    def test_delta_rules(self):
        """Proposition 2.26: delta is a derivation and delta^2 = 0."""
        algebra, nonzero = self.algebras[0], 0
        for x, y in self.samples(algebra, 2, 300, 'qpt'):
            expected = linear_combination([(1, algebra.multiply(algebra.delta(x), y)),
                                           (minus_one_to(algebra.degree(x)), algebra.multiply(x, algebra.delta(y)))])
            self.assertEqual(algebra.delta(algebra.multiply(x, y)), expected)
            self.assertEqual(algebra.delta(algebra.delta(x)), {})
            nonzero += bool(expected)
        self.assertGreater(nonzero, 40)

    def test_delta_of_a_bracket(self):
        """Proposition 2.30: delta{x, y} = {delta x, y} - (-1)^{|x|} {x, delta y} - (-1)^{|x|} B(x, y)
        - (-1)^{|x|(|y| + 1)} B(y, x)."""
        algebra, nonzero = self.algebras[0], 0
        for x, y in self.samples(algebra, 2, 1000, 'qpt'):
            a, b = algebra.degree(x), algebra.degree(y)
            expected = linear_combination([
                (1, algebra.bracket(algebra.delta(x), y)),
                (-minus_one_to(a), algebra.bracket(x, algebra.delta(y))),
                (-minus_one_to(a), algebra.base_point_correction(x, y)),
                (-minus_one_to(a * (b + 1)), algebra.base_point_correction(y, x))])
            self.assertEqual(algebra.delta(algebra.bracket(x, y)), expected)
            nonzero += bool(expected)
        self.assertGreater(nonzero, 50)

    def test_graded_symmetry(self):
        """Proposition 3.4: l_k(x_{s(1)}, ..., x_{s(k)}) = chi(s) l_k(x_1, ..., x_k)."""
        nonzero = Counter()
        for algebra in self.algebras:
            for k, count in ((2, 100), (3, 250), (4, 20)):
                for xs in self.samples(algebra, k, count):
                    value, degrees = algebra.l(*xs), [algebra.degree(x) for x in xs]
                    for order in permutations(range(k)):
                        self.assertEqual(algebra.l(*(xs[i] for i in order)),
                                         linear_combination([(chi(order, degrees), value)]))
                    nonzero[k] += bool(value)
        self.assertGreater(nonzero[2], 50)
        self.assertGreater(nonzero[3], 1)

    def test_leibniz_rule(self):
        """Proposition 3.4: l_k(x_1, ..., x_k y) = l_k(x_1, ..., x_k) y
        + (-1)^{(|x_1| + ... + |x_{k-1}| + k)|x_k|} x_k l_k(x_1, ..., y)."""
        nonzero = Counter()
        for algebra in self.algebras:
            for k, count in ((1, 100), (2, 100), (3, 500), (4, 20)):
                for *xs, last, y in self.samples(algebra, k + 1, count):
                    sign = minus_one_to((sum(map(algebra.degree, xs)) + k) * algebra.degree(last))
                    expected = linear_combination([(1, algebra.multiply(algebra.l(*xs, last), y)),
                                                   (sign, algebra.multiply(last, algebra.l(*xs, y)))])
                    self.assertEqual(algebra.l(*xs, algebra.multiply(last, y)), expected)
                    nonzero[k] += bool(expected)
        self.assertGreater(min(nonzero[1], nonzero[2]), 50)
        self.assertGreater(nonzero[3], 2)

    def test_l_infinity_relations(self):
        """Proposition 3.6 for up to 4 inputs. With l_3 != 0 the relation for 3 inputs has nonzero l_2(l_2), l_1(l_3)
        and l_3(l_1), and the one for 4 inputs has nonzero l_2(l_3) and l_3(l_2)."""
        nonzero = Counter()
        for algebra in self.algebras:
            for k, count in ((1, 100), (2, 150), (3, 400), (4, 400)):
                for xs in self.samples(algebra, k, count):
                    total, kinds = l_infinity_relation(algebra, xs)
                    self.assertEqual(total, {})
                    nonzero.update(kinds)
        for kind in ((1, 2), (2, 1), (2, 2), (1, 3), (3, 1), (2, 3), (3, 2)):
            with self.subTest(outer_and_inner=kind):
                self.assertGreater(nonzero[kind], 1)


class TestMovingABasePoint(unittest.TestCase):
    """Lemma 5.5 and Proposition 5.6."""

    def check_moves(self, algebra, steps, counts, seed):
        """Move the base points in turn, and count the nonzero values of l_k that are compared."""
        rng, nonzero, moves = random.Random(seed), Counter(), Counter()
        for step in range(steps):
            moved = move_base_point(algebra, step % algebra.n_base_points + 1)
            if moved is None:
                continue
            new, f = moved
            moves['done'] += 1
            self.assertEqual(new.hamiltonian, f(algebra.hamiltonian))
            left, right = new.master_equation_sides()
            self.assertEqual(left, right)
            for k, count in counts.items():
                for _ in range(count):
                    xs = [random_monomial(algebra, rng) for _ in range(k)]
                    value = algebra.l(*xs)
                    self.assertEqual(new.l(*map(f, xs)), f(value))
                    nonzero[k] += bool(value)
            algebra = new
        self.assertGreater(moves['done'], steps // 2)
        return nonzero

    def test_hopf_link(self):
        nonzero = self.check_moves(hopf(), 15, {1: 20, 2: 20}, seed=5)
        self.assertGreater(min(nonzero[1], nonzero[2]), 50)

    def test_nonzero_l3(self):
        nonzero = self.check_moves(algebra_with_l3(), 9, {1: 10, 2: 10, 3: 150}, seed=6)
        self.assertGreater(nonzero[3], 4)


class TestInput(unittest.TestCase):
    def assert_refused(self, message, make, *args, error=ValueError):
        with self.assertRaisesRegex(error, message):
            make(*args)

    def test_data_checks(self):
        degrees, t_degrees = (-2, 0, 1, 1), (2, -2, 0)
        first, second = HOPF_COMPONENTS
        for message, components, chords, points, words in (
            ("a_4\\^\\+ must appear once .* not 0", (first, "b_3 a_2^+ a_4^- a_1^-"), degrees, t_degrees, []),
            ("a_1\\^- must appear once .* not 2", (first, second + " a_1^-"), degrees, t_degrees, []),
            ("b_3 must appear once", (first, second[4:]), degrees, t_degrees, []),
            ("a_4\\^. is on a component but has no degree", HOPF_COMPONENTS, degrees[:3], t_degrees, []),
            ("has no base point", (first, second[4:]), degrees, t_degrees[:2], []),
            ("t_3\\| = 1 must be even", HOPF_COMPONENTS, degrees, (2, -2, 1), []),
            ("sign of the word", HOPF_COMPONENTS, degrees, t_degrees, [(2, "p_3")]),
            ("no letter p", HOPF_COMPONENTS, degrees, t_degrees, [(1, "q_1")]),
            ("degree -4, not -2", HOPF_COMPONENTS, degrees, t_degrees, [(1, "p_3 p_3")]),
            ("not cyclically composable", HOPF_COMPONENTS, degrees, t_degrees, [(1, "t_2 t_1 p_3")]),
            ("not a letter of this link", HOPF_COMPONENTS, degrees, t_degrees, [(1, "p_5")]),
        ):
            with self.subTest(message=message):
                self.assert_refused(message, link_data, components, chords, points, words)

    def test_with_hamiltonian_checks(self):
        a = hopf()
        for message, text in (("degree -4", "p_3^2"), ("no letter p", "t_2"), ("V = ", "p_1 p_2 p_3")):
            with self.subTest(text=text):
                self.assert_refused(message, a.with_hamiltonian, a.element(text))
        self.assertEqual(a.with_hamiltonian(a.element("p_3")).l(a.element("q_3")), {(): 1})
        self.assertEqual(len(a.hamiltonian), 7)   # a itself does not change

    def test_inputs_of_l(self):
        a = hopf()
        self.assert_refused("has no degree", a.l, a.element("q_1 + q_2"))
        self.assert_refused("letter p", a.l, a.element("p_1"))
        self.assert_refused("letter p", a.l, {}, a.element("p_1"))
        self.assert_refused("at least one input", a.l)
        self.assert_refused("int or a Fraction", a.l, {(): 0.5}, error=TypeError)
        self.assert_refused("not a monomial", a.l, {((99, 1),): 1})
        self.assertEqual(a.l({}), {})
        self.assertEqual(a.l(a.element("q_1"), {}), {})
        self.assertEqual(a.l({((0, 1),): 0}), {})

    def test_strings(self):
        a = hopf()
        for text in ("0", "1", "-3/2", "1 + t_1 t_2 - 1/2 q_1 q_2", "2 t_3^-2 q_1^3 p_3^2", "-q_1 + q_2"):
            with self.subTest(text=text):
                self.assertEqual(a.to_string(a.element(text)), text)
        self.assertEqual(a.to_string(a.element("q_4 q_3 - 2 t_1 q_2 t_1^-1")), "-2 q_2 - q_3 q_4")
        self.assertEqual(a.element("q_3 q_3"), {})
        self.assertEqual(a.element("1/2 q_1"), {((0, 1),): Fraction(1, 2)})
        for text in ("", "q_1 +", "q_1 - - q_2", "q_1 2", "q_9", "x_1", "q_1^-1", "1.5 q_1", "q_1q_2"):
            with self.subTest(text=text):
                self.assert_refused(".", a.element, text)
        self.assert_refused("denominator 0", a.element, "q_1 + 1/0 q_2")
        self.assert_refused("not a letter such as", parse_word, "q_1 r_2")

    def test_even_letters_p_have_powers(self):
        """|p_3| = -2 is even, so p_3^2 is not 0 and {p_3^2, q_3} = 2 p_3."""
        a = LInfinityAlgebra(hopf_data())
        self.assertEqual(a.bracket(a.element("p_3^2"), a.letter(Letter('q', 3))), a.element("2 p_3"))
        self.assertEqual(difference(a.element("p_1 p_2"), a.element("-p_2 p_1")), {})


if __name__ == "__main__":
    unittest.main()
