"""The degree 0 homology H_0 of the commutative Chekanov-Eliashberg algebra of a pointed Legendrian link in R^3 over Q,
as a ring with generators and relations, and Ng's Poisson bracket on it as a table. This works for the diagrams to which
the method below applies; H0Refused is raised for the others.

The numbers are from L. Ng, An L-infinity structure for Legendrian contact homology (arXiv:2311.14614v2). l_infinity
has the letters, the operations l_1 and l_2 and their signs. Here A = A^comm is the graded commutative algebra over Q on
the letters q_j and t_i^{+-1}, with the differential l_1 of degree -1.

What is proven. l_2 is a Poisson bracket on the homology of (A, l_1), over a field of characteristic other than 2
(Corollary 3.7). l_2 and the product have degree 0, so H_0 is a Poisson subalgebra. Over a field of characteristic 0 the
Poisson algebra on homology is invariant under Legendrian isotopy of pointed links with their Maslov potentials
(Proposition 5.4), and so is H_0 with its bracket. The reduction below is explained in item 3, with a reference for the
step on homology.

1. The setting. Every |t_i| must be 0; for a plat this means rotation number 0 on each component. Then a monomial of
negative degree contains a letter q_j with |q_j| < 0.

2. No chords of negative degree. Then every element of degree 0 is a cycle, and the boundaries of degree 0 are the
combinations of the l_1(q_a) with |q_a| = 1, so

    H_0 = Q[q_j with |q_j| = 0, t_i^{+-1}] / (l_1(q_a) for |q_a| = 1).

The bracket is l_2 modulo these relations. It is a derivation in each input, so the brackets of the generators q_j and
t_i determine it: with sums over the pairs x < y of generators,

    {f, g} = sum of (df/dx dg/dy - df/dy dg/dx) {x, y},    {x, t_i^-1} = -t_i^-2 {x, t_i}.

3. Removing a pair of chords. Order the chords so that l_1(q_x) only involves chords before q_x. (Such an order exists
for a plat. It is checked, with a ValueError if there is none.) Suppose that |q_b| < 0 and that

    l_1(q_a) = u q_b + w,

where u = c t^m is a nonzero rational number times a monomial in the t_i^{+-1}, and w does not contain q_b. After a
change of letters, A is a smaller algebra A' with a cancelling pair q_a, b' added, where l_1(q_a) = b' and l_1(b') = 0.
Over Q, adding such a pair does not change the homology (J. Etnyre, L. Ng and J. Sabloff, arXiv:math/0101145,
Theorem 3.14 and its proof). So neither does removing it: setting q_a = b' = 0 is a quasi-isomorphism A -> A', and the
inclusion A' -> A induces the inverse on homology.

The new letters. The letter b' = l_1(q_a) replaces q_b, with q_b = u^-1 (b' - w). Every other letter x is replaced by
x' = x - c, where c is chosen so that l_1(x') contains neither q_a nor b'. This is done one letter at a time, in an
order where l_1(x), written in the new letters, only involves q_a, b' and letters that are already replaced. If there is
no such order, the pair is not removed and the letters stay as they were.

The choice of c. Let the weight N of a monomial be its number of letters q_a and b', counted with multiplicity. Write
z = l_1(x) as the sum of its parts z_N of weight N, and let z_+ be the sum of the z_N with N > 0. Let K be the
derivation of degree +1 with K(b') = q_a and K = 0 on every other letter, so K(yz) = K(y) z + (-1)^{|y|} y K(z). Then

    c = sum over N > 0 of K(z_N) / N    satisfies    l_1(c) = z_+,

so l_1(x') = z - z_+, which contains neither q_a nor b'.

Why l_1(c) = z_+. The map l_1 K + K l_1 is a derivation. It sends q_a to q_a and b' to b', and it sends the t_i and the
letters that are already replaced to 0. So it multiplies every monomial in these letters by its weight N. Also l_1 does
not change the weight of such a monomial, so l_1(z) = 0 gives l_1(z_N) = 0 for each N. Together, l_1(K(z_N)) = N z_N.
Divide by N and add.

Example. In PlatDiagram(4, [1, 2, 0, 2, 0, 2, 1]), a trefoil, l_1(q_2) = -q_1 and l_1(q_3) = t_1^-1 q_1. With a = 2 and
b = 1 this gives b' = -q_1 and l_1(q_3) = -t_1^-1 b', so c = -t_1^-1 q_2. The new letter is q_3' = q_3 + t_1^-1 q_2, and
l_1(q_3') = 0.

Repeat with A'. The candidates (a, b) are tried in this order: smallest (most negative) |q_b|, then the fewest terms in
l_1(q_a), then the smallest a, then the smallest b. The order only makes the output reproducible.

4. The result. If no letter of negative degree is left, H_0 is as in item 2, for the last A'. The lift of a generator x'
is its expression in the original letters, which is a cycle, and t_i is its own lift. Let P be the map from A to the
last A' that rewrites an element in the new letters and sets every removed letter to 0. Then

    {x', y'} = P(l_2(lift(x'), lift(y'))) modulo the relations.

l_2 is computed in the original algebra: its formula is not applied to the new letters. If letters of negative degree
are left, H0Refused lists them. A refusal is about the method and the diagram. It does not show anything about the link:
for example PlatDiagram(6, [1, 3, 2, 3, 2, 1]) works, and PlatDiagram(6, [1, 3, 3, 2, 3, 1]), which differs from it by a
braid relation, is refused.

Original and new letters. The new letter q_j' that replaces q_j has the same degree, and it is written with the same
symbol q_j, so both kinds of elements are read and written by LInfinityAlgebra.element and to_string. The same string
can so mean two elements. Every method below says which letters it takes and gives. The two agree when the lift of q_j
is q_j.

The assumption. For a link given as data, l_1(l_1(q_j)) = 0 is checked for every chord (then l_1^2 = 0, as l_1^2 is a
derivation that is 0 on the t_i), with a ValueError if it fails. The rest of the master equation, which makes l_2 a
bracket on homology, is assumed. It holds for every pointed Legendrian link in R^3 (Proposition 2.32), and
LInfinityAlgebra.master_equation_sides checks it.
"""
from __future__ import annotations

from collections.abc import Callable, Iterable, Mapping
from dataclasses import dataclass
from fractions import Fraction
from functools import cached_property
from itertools import combinations
from typing import Any

from sympy import QQ, ring
from sympy.polys.groebnertools import groebner
from sympy.polys.orderings import ProductOrder, grevlex, lex

from .l_infinity import Coefficient, Element, Letter, LInfinityAlgebra, Monomial, linear_combination

Pair = tuple[int, int]      # the chords (a, b) of a pair q_a, q_b to remove, numbered from 1
_ONE: Element = {(): 1}


class H0Refused(ValueError):
    """The method does not apply to this diagram: some |t_i| is not 0, or chords of negative degree are left. This does
    not show anything about the link. Bad data raises a plain ValueError instead."""


# Elements of A^comm


def _letter(code: int) -> Element:
    return {((code, 1),): 1}


def _difference(x: Element, y: Element) -> Element:
    return linear_combination([(1, x), (-1, y)])


def _chord_codes(algebra: LInfinityAlgebra, x: Element) -> set[int]:
    """The codes of the letters q in x."""
    return {code for monomial in x for code, _ in monomial if code < algebra.n_chords}


def _substitute(algebra: LInfinityAlgebra, x: Element, images: Mapping[int, Element],
                inverses: Mapping[int, Element] | None = None) -> Element:
    """x with images[code] for each letter with a code in images, and inverses[code] for its inverse. The other letters
    stay. The images have the parity of their letters, so the order of the factors gives the right signs."""
    terms: list[tuple[Coefficient, Element]] = []
    for monomial, coefficient in x.items():
        product = _ONE
        for code, exponent in monomial:
            if code not in images:
                product = algebra.multiply(product, {((code, exponent),): 1})
                continue
            factor = images[code] if exponent > 0 else (inverses or {})[code]
            for _ in range(abs(exponent)):
                product = algebra.multiply(product, factor)
        terms.append((coefficient, product))
    return linear_combination(terms)


def _derivative(algebra: LInfinityAlgebra, x: Element, code: int) -> Element:
    """The derivative of x in a letter, from the left: d(yz) = d(y) z + (-1)^{|y| |letter|} y d(z)."""
    terms: list[tuple[Coefficient, Element]] = []
    for monomial, coefficient in x.items():
        for position, (other, _) in enumerate(monomial):
            if other == code:
                factor, rest = algebra._derivative(monomial, position, from_right=False)
                terms.append((factor * coefficient, {rest: 1}))
    return linear_combination(terms)


# The reduction (item 3 at the top of the module)


@dataclass(frozen=True)
class _Reduction:
    """The DGA A' after some pairs are removed. Letters are given by their codes, and a new letter has the code of the
    letter that it replaces.

    :param differentials: {letter of A': l_1 of it, in the letters of A'}.
    :param lifts: {letter of A': its expression in the original letters}.
    :param projection: {original letter q_j: P(q_j), in the letters of A'}.
    :param pairs: The removed pairs, in order.
    """
    differentials: dict[int, Element]
    lifts: dict[int, Element]
    projection: dict[int, Element]
    pairs: tuple[Pair, ...] = ()


def _start(algebra: LInfinityAlgebra) -> _Reduction:
    """A itself, after the checks that l_1^2 = 0 and that the chords have an order as in item 3."""
    letters = {code: _letter(code) for code in range(algebra.n_chords)}
    differentials = {code: algebra.l(q) for code, q in letters.items()}
    for code, differential in differentials.items():
        square = algebra.l(differential)
        if square:
            raise ValueError(f"l_1(l_1(q_{code + 1})) = {algebra.to_string(square)} is not 0, so the data does not "
                             f"give a DGA")
    done: set[int] = set()
    while len(done) < len(letters):
        ready = {code for code in letters if code not in done and _chord_codes(algebra, differentials[code]) <= done}
        if not ready:
            left = ', '.join(f"q_{code + 1}" for code in letters if code not in done)
            raise ValueError(f"The chords have no order in which l_1 of each only involves chords before it: {left} "
                             f"are left")
        done |= ready
    return _Reduction(differentials, letters, letters)


def _candidates(algebra: LInfinityAlgebra, reduction: _Reduction) -> list[Pair]:
    """The pairs (a, b) with |q_b| < 0 and l_1(q_a) = c t^m q_b + (terms without q_b), in the order of item 3."""
    degrees = algebra.data.chord_degrees
    ranked = [(degrees[b], len(differential), a + 1, b + 1)
              for a, differential in reduction.differentials.items() for b in _chord_codes(algebra, differential)
              if degrees[b] < 0 and _unit_term(algebra, differential, b) is not None]
    return [(a, b) for _, _, a, b in sorted(ranked)]


def _unit_term(algebra: LInfinityAlgebra, x: Element, b: int) -> Monomial | None:
    """The monomial t^m q_b if it is the only one of x with the letter q_b, else None."""
    with_b = [monomial for monomial in x if any(code == b for code, _ in monomial)]
    if len(with_b) == 1 and [pair for pair in with_b[0] if pair[0] < algebra.n_chords] == [(b, 1)]:
        return with_b[0]
    return None


def _remove_pair(algebra: LInfinityAlgebra, old: _Reduction, pair: Pair) -> _Reduction | None:
    """The next A', without the pair, or None if the pair has to be given up. b' has the code of q_b."""
    a, b = pair[0] - 1, pair[1] - 1
    q_b = _solve_for_b(algebra, old.differentials[a], b)
    # l_1 of each letter x in q_a, b' and the old letters. Terms can cancel here, so letters are only looked up after it
    waiting = {x: _substitute(algebra, z, {b: q_b}) for x, z in old.differentials.items() if x not in (a, b)}
    differentials: dict[int, Element] = {}
    corrections: dict[int, Element] = {}    # the c of x' = x - c
    images: dict[int, Element] = {}         # x = x' + c
    while waiting:
        ready = [x for x, z in waiting.items() if _chord_codes(algebra, z) <= images.keys() | {a, b}]
        if not ready:
            return None
        for x in ready:
            z = _substitute(algebra, waiting.pop(x), images)
            differentials[x], corrections[x] = _split(algebra, z, a, b)
            images[x] = linear_combination([(1, _letter(x)), (1, corrections[x])])

    lifts = {a: old.lifts[a], b: algebra.l(old.lifts[a])}
    for x, c in corrections.items():    # in the order in which the letters were done
        lifts[x] = _difference(old.lifts[x], _substitute(algebra, c, lifts))
    # The old letters in the new ones, with q_a = b' = 0. Every term of c contains q_a, so x = x' + c goes to x'
    to_new = {a: {}, b: _without(q_b, a, b)}
    return _Reduction(
        differentials={x: differentials[x] for x in sorted(differentials)},
        lifts={x: lifts[x] for x in sorted(differentials)},
        projection={x: _substitute(algebra, image, to_new) for x, image in old.projection.items()},
        pairs=old.pairs + (pair,))


def _solve_for_b(algebra: LInfinityAlgebra, differential: Element, b: int) -> Element:
    """q_b = u^-1 (b' - w), for l_1(q_a) = u q_b + w."""
    unit = _unit_term(algebra, differential, b)
    assert unit is not None     # the pair is a candidate
    w = {monomial: coefficient for monomial, coefficient in differential.items() if monomial != unit}
    u_inverse: Element = {tuple((code, -e) for code, e in unit if code != b): 1 / Fraction(differential[unit])}
    return algebra.multiply(u_inverse, _difference(_letter(b), w))


def _weight(monomial: Monomial, a: int, b: int) -> int:
    """N: the number of letters q_a and b', with multiplicity."""
    return sum(e for code, e in monomial if code in (a, b))


def _without(x: Element, a: int, b: int) -> Element:
    """x with q_a = b' = 0."""
    return {monomial: coefficient for monomial, coefficient in x.items() if not _weight(monomial, a, b)}


def _split(algebra: LInfinityAlgebra, z: Element, a: int, b: int) -> tuple[Element, Element]:
    """(z - z_+, K(sum over N > 0 of z_N / N)). K is q_a times the derivative in b' from the left: q_a and b' have
    different parities, so this has the sign rule of K."""
    scaled: Element = {}
    for monomial, coefficient in z.items():
        weight = _weight(monomial, a, b)
        if weight:
            scaled[monomial] = Fraction(coefficient) / weight
    return _without(z, a, b), algebra.multiply(_letter(a), _derivative(algebra, scaled, b))


def _reduce(algebra: LInfinityAlgebra, reduction: _Reduction,
            choose: Callable[[list[Pair]], Iterable[Pair]] | None) -> _Reduction:
    """Remove pairs as long as one works. choose reorders the candidates, for the tests."""
    while True:
        candidates = _candidates(algebra, reduction)
        for pair in candidates if choose is None else choose(candidates):
            following = _remove_pair(algebra, reduction, pair)
            if following is not None:
                reduction = following
                break
        else:
            return reduction


class DegreeZeroHomology:
    """H_0 with its Poisson bracket (see the top of the module). The generators, the relations and the brackets are
    computed when it is made. The Groebner basis, which can take much longer, is computed when it is first needed: by
    groebner_basis, normal_form, is_zero, is_zero_ring, inverse and check_map.

    ValueError for data where l_1^2 is not 0 or the chords have no order as in item 3, and H0Refused, a subclass, if
    some |t_i| is not 0 or chords of negative degree are left.

    Attributes:
        algebra: the LInfinityAlgebra. Its element and to_string read and write original and new letters alike.
        generators: the generators of H_0, which are new letters: q_j by chord number, then the t_i.
        removed_pairs: the removed pairs (a, b) of chord numbers, in order.
        lifts: {generator: the cycle that it stands for, in the original letters}.
        relations: the l_1'(q_a) that are not 0, for |q_a| = 1 and the differential l_1' of the last A'. New letters.
        brackets: {(x, y): {x, y}} for generators x before y. New letters, not reduced modulo the relations.
    """

    def __init__(self, algebra: LInfinityAlgebra, *,
                 _choose: Callable[[list[Pair]], Iterable[Pair]] | None = None) -> None:
        """:param algebra: The link.
        :param _choose: For the tests: gets the candidate pairs and gives them in the order to try them."""
        self.algebra = algebra
        start = _start(algebra)     # this checks the data, so it comes before the refusals
        if any(algebra.data.base_point_degrees):
            degrees = ', '.join(f"|t_{i}| = {d}" for i, d in enumerate(algebra.data.base_point_degrees, 1) if d)
            raise H0Refused(f"H_0 is only computed when every |t_i| is 0 (for a plat: rotation number 0 on each "
                            f"component), but {degrees}")
        self._reduction = _reduce(algebra, start, _choose)
        degree_of = algebra.data.chord_degrees
        negative = [code for code in self._reduction.differentials if degree_of[code] < 0]
        if negative:
            chords = ', '.join(f"q_{code + 1} of degree {degree_of[code]}" for code in negative)
            raise H0Refused(f"The method does not apply to this diagram: it leaves chords of negative degree "
                            f"({chords}). This does not show anything about the link")
        self.removed_pairs = self._reduction.pairs
        self._codes = [code for code in self._reduction.differentials if degree_of[code] == 0]
        self._codes += range(2 * algebra.n_chords, len(algebra._letters))
        self.generators: tuple[Letter, ...] = tuple(algebra._letters[code] for code in self._codes)
        self.lifts: dict[Letter, Element] = {
            x: self._reduction.lifts.get(code, _letter(code))
            for x, code in zip(self.generators, self._codes, strict=True)}
        self.relations: tuple[Element, ...] = tuple(
            z for code, z in self._reduction.differentials.items() if degree_of[code] == 1 and z)
        self.brackets: dict[tuple[Letter, Letter], Element] = {
            (x, y): self.project(algebra.l(self.lifts[x], self.lifts[y])) for x, y in combinations(self.generators, 2)}

    # Between the original and the new letters

    def project(self, x: Element) -> Element:
        """P(x), for x of any degree. Takes original letters, gives new letters. This is a map of DGAs from A to the
        last A'. Use class_of for the class of a cycle, which also checks x."""
        x = self.algebra._checked(x)
        if any(self.algebra._p_count(monomial) for monomial in x):
            raise ValueError(f"{self.algebra.to_string(x)} has a letter p, so it is not in A^comm")
        return _substitute(self.algebra, x, self._reduction.projection)

    def class_of(self, x: Element) -> Element:
        """The class in H_0 of a cycle of degree 0. Takes original letters, gives new letters, not reduced modulo the
        relations. ValueError if x is not of degree 0 or not a cycle."""
        output = self.project(x)
        x = self.algebra._checked(x)
        if not x:
            return output
        name, degree = self.algebra.to_string(x), self.algebra.degree(x)
        if degree != 0:
            raise ValueError(f"{name} has degree {degree}, not 0")
        boundary = self.algebra.l(x)
        if boundary:
            raise ValueError(f"{name} is not a cycle: l_1 of it is {self.algebra.to_string(boundary)}")
        return output

    def reduced_differential(self, x: Element) -> Element:
        """l_1'(x), the differential of the last A'. Takes and gives new letters, of any degree. ValueError for a letter
        that is not in A'."""
        x = self._checked(x, self._reduction.differentials.keys(), "the reduced algebra")
        return linear_combination((1, self.algebra.multiply(differential, _derivative(self.algebra, x, code)))
                                  for code, differential in self._reduction.differentials.items())

    # The bracket

    def bracket(self, x: Element, y: Element) -> Element:
        """{x, y} for two polynomials in the generators and the t_i^-1. Takes and gives new letters, not reduced modulo
        the relations."""
        x, y = self._polynomial_in_generators(x), self._polynomial_in_generators(y)
        multiply = self.algebra.multiply
        coded = list(zip(self.generators, self._codes, strict=True))
        x_d, y_d = ({g: _derivative(self.algebra, z, code) for g, code in coded} for z in (x, y))
        return linear_combination(
            (1, multiply(_difference(multiply(x_d[g], y_d[h]), multiply(x_d[h], y_d[g])), value))
            for (g, h), value in self.brackets.items() if value)

    def _checked(self, x: Element, chords: Iterable[int], ring_name: str) -> Element:
        """x without zero coefficients; ValueError if it has a letter other than these chords and the t_i."""
        x = self.algebra._checked(x)
        wrong = {code for monomial in x for code, _ in monomial if code < 2 * self.algebra.n_chords} - set(chords)
        if wrong:
            names = ', '.join(str(self.algebra._letters[code]) for code in sorted(wrong))
            raise ValueError(f"{self.algebra.to_string(x)} is not in {ring_name}, which has no letter {names}")
        return x

    def _polynomial_in_generators(self, x: Element) -> Element:
        return self._checked(x, self._codes, "the ring of the generators")

    # The Groebner basis. Its ring has the variables q_j, t_i and then s_i = t_i^-1, with the relations t_i s_i = 1

    def _exponents(self, monomial: Monomial) -> tuple[int, ...]:
        t_start, exponents = 2 * self.algebra.n_chords, dict(monomial)
        inverses = [max(-exponents.get(code, 0), 0) for code in self._codes if code >= t_start]
        return tuple([max(exponents.get(code, 0), 0) for code in self._codes] + inverses)

    def _polynomial(self, x: Element) -> Any:
        """x as a polynomial of _ring."""
        x = self._polynomial_in_generators(x)
        return self._ring.from_dict({self._exponents(m): QQ(*Fraction(c).as_integer_ratio()) for m, c in x.items()})

    def _element(self, polynomial: Any) -> Element:
        """A polynomial of _ring as an element, with t_i^-1 for s_i."""
        t_codes = [code for code in self._codes if code >= 2 * self.algebra.n_chords]
        terms: list[tuple[Coefficient, Element]] = []
        for exponents, c in polynomial.terms():
            total = dict(zip(self._codes, exponents, strict=False))     # the s_i come after the generators
            for code, e in zip(t_codes, exponents[len(self._codes):], strict=True):
                total[code] -= e
            coefficient = Fraction(int(c.numerator), int(c.denominator))
            terms.append((coefficient, {tuple((code, e) for code, e in sorted(total.items()) if e): 1}))
        return linear_combination(terms)

    @cached_property
    def _ring(self) -> Any:
        inverses = [f"s_{x.number}" for x in self.generators if x.kind == 't']
        return ring([str(x) for x in self.generators] + inverses, QQ, grevlex)[0]

    @cached_property
    def _basis(self) -> list[Any]:
        variables, first = self._ring.gens, len(self._codes)
        n_base_points = self.algebra.n_base_points
        units = [variables[first - n_base_points + i] * variables[first + i] - 1 for i in range(n_base_points)]
        return list(groebner([self._polynomial(x) for x in self.relations] + units, self._ring))

    @cached_property
    def groebner_basis(self) -> tuple[Element, ...]:
        """The reduced Groebner basis of the relations over Q, in the degree reverse lexicographic order on the q_j, the
        t_i and then the t_i^-1 as separate variables. The relations t_i t_i^-1 = 1 are left out. New letters."""
        return tuple(x for x in map(self._element, self._basis) if x)

    def normal_form(self, x: Element) -> Element:
        """The normal form of x modulo the relations: two polynomials in the generators are equal in H_0 exactly when
        they have the same one. Takes and gives new letters."""
        return self._element(self._polynomial(x).rem(self._basis))

    def is_zero(self, x: Element) -> bool:
        """Is x = 0 in H_0? Takes new letters."""
        return not self._polynomial(x).rem(self._basis)

    @property
    def is_zero_ring(self) -> bool:
        """Is H_0 the zero ring?"""
        return self.is_zero(_ONE)

    def inverse(self, x: Element) -> Element | None:
        """The inverse of x in H_0, or None if x is not a unit. Takes and gives new letters. No Groebner basis is needed
        for a rational number times a monomial in the t_i^{+-1}.

        For the others let R = H_0 and J = (yx - 1) in R[y], with an order in which y is larger than every monomial
        without y. If x is a unit, R[y]/J = R, and the normal form of y is the one of x^-1. So if x has an inverse, it
        is the normal form of y, which then has no y; whether that is an inverse is checked."""
        x = self._polynomial_in_generators(x)
        if len(x) == 1:
            (monomial, coefficient), = x.items()
            if all(code >= 2 * self.algebra.n_chords for code, _ in monomial):
                return {tuple((code, -e) for code, e in monomial): 1 / Fraction(coefficient)}
        order = ProductOrder((lex, lambda m: m[:1]), (grevlex, lambda m: m[1:]))
        larger = ring(['y', *map(str, self._ring.symbols)], QQ, order)[0]

        def include(polynomial: Any) -> Any:
            return larger.from_dict({(0, *exponents): c for exponents, c in polynomial.terms()})

        y = larger.gens[0]
        basis = groebner([include(p) for p in self._basis] + [y * include(self._polynomial(x)) - 1], larger)
        remainder = y.rem(basis)
        if any(exponents[0] for exponents in remainder.monoms()):
            return None
        output = self._element(self._ring.from_dict({exponents[1:]: c for exponents, c in remainder.terms()}))
        return output if self.is_zero(_difference(self.algebra.multiply(output, x), _ONE)) else None

    def summary(self) -> str:
        """The generators with their lifts, the relations and the brackets, as text. It says which letters are meant."""
        text = self.algebra.to_string
        pairs = ', '.join(f"(q_{a}, q_{b})" for a, b in self.removed_pairs) or "none"
        lines = [f"Removed pairs: {pairs}", "Generators: new letter = its lift in the original letters"]
        lines += [f"  {x} = {text(lift)}" for x, lift in self.lifts.items()]
        lines.append("Relations, in the new letters:")
        lines += [f"  {text(x)} = 0" for x in self.relations] or ["  none"]
        lines.append("Brackets of the generators, in the new letters, before reducing modulo the relations:")
        lines += [f"  {{{x}, {y}}} = {text(value)}" for (x, y), value in self.brackets.items() if value]
        lines.append("  every other bracket of two generators is 0")
        return '\n'.join(lines)


# Maps between two results


@dataclass(frozen=True)
class MapCheck:
    """What check_map found. A field is None if there is no map back. A map is only defined when the images of the t_i
    are units, so the other fields that need it are False when they are not.

    :param units: The image of every t_i is a unit.
    :param relations: Every relation of the first ring goes to 0. With units, the map is a map of rings.
    :param brackets: The map respects the brackets of the generators.
    :param back_units: The same as units, for the map back.
    :param back_relations: The same as relations, for the map back.
    :param back_after_map: The map followed by the map back is the identity on the generators of the first ring.
    :param map_after_back: The map back followed by the map is the identity on the generators of the second ring.
    """
    units: bool
    relations: bool
    brackets: bool
    back_units: bool | None = None
    back_relations: bool | None = None
    back_after_map: bool | None = None
    map_after_back: bool | None = None

    @property
    def is_poisson_map(self) -> bool:
        """The images define a map of Poisson algebras."""
        return self.units and self.relations and self.brackets

    @property
    def is_isomorphism(self) -> bool:
        """The two maps are inverse isomorphisms of Poisson algebras. False proves nothing about the two algebras."""
        return self.is_poisson_map and all(
            (self.back_units, self.back_relations, self.back_after_map, self.map_after_back))


class _RingMap:
    """The map from the free ring on the generators of source and the t_i^-1 to H_0 of target, if the images of the t_i
    are units."""

    def __init__(self, source: DegreeZeroHomology, target: DegreeZeroHomology,
                 images: Mapping[str, Element | str]) -> None:
        names = [str(x) for x in source.generators]
        if set(images) != set(names):
            raise ValueError(f"The images must be given for exactly the generators {', '.join(names)}, not for "
                             f"{', '.join(images) or 'none'}")
        self.source, self.target = source, target
        self._images: dict[int, Element] = {}
        for name, code in zip(names, source._codes, strict=True):
            image = images[name]
            self._images[code] = target._polynomial_in_generators(
                target.algebra.element(image) if isinstance(image, str) else image)
        t_start = 2 * source.algebra.n_chords
        inverses = {code: target.inverse(image) for code, image in self._images.items() if code >= t_start}
        self._inverses = {code: inverse for code, inverse in inverses.items() if inverse is not None}
        self.units = len(self._inverses) == len(inverses)

    def __call__(self, x: Element) -> Element:
        return _substitute(self.target.algebra, x, self._images, self._inverses)

    def respects_relations(self) -> bool:
        return self.units and all(self.target.is_zero(self(x)) for x in self.source.relations)

    def respects_brackets(self) -> bool:
        image = dict(zip(self.source.generators, self._images.values(), strict=True))
        return self.units and all(
            self.target.is_zero(_difference(self(value), self.target.bracket(image[x], image[y])))
            for (x, y), value in self.source.brackets.items())

    def is_undone_by(self, back: _RingMap) -> bool:
        """Is this map followed by back the identity on the generators of source?"""
        return self.units and back.units and all(
            self.source.is_zero(_difference(back(image), _letter(code))) for code, image in self._images.items())


def check_map(first: DegreeZeroHomology, second: DegreeZeroHomology, images: Mapping[str, Element | str],
              back: Mapping[str, Element | str] | None = None) -> MapCheck:
    """Check whether images of the generators define a map of Poisson algebras from first to second and, with a map
    back, whether the two are inverse isomorphisms. Arithmetic is exact, and a check that fails is reported, not raised.

    The images are in the new letters of the target. The image of t_i^-1 is the inverse of the image of t_i.

    If is_isomorphism is True, the two Poisson algebras are isomorphic: both maps are defined on H_0, since the images
    of the t_i are units and the relations go to 0; their compositions are the identity on the generators, and so on
    their inverses and everywhere; and the brackets agree on the generators, and so everywhere, as they are derivations
    in each input. The relations of second have to be checked too: the compositions alone do not show that the map back
    is defined. If is_isomorphism is False, nothing is proven about the two algebras.

    :param images: {name of a generator of first, such as "q_1": its image, an element or a string that element reads}.
    :param back: The same from second to first.
    :raises ValueError: if the images are not given for exactly the generators, or are not polynomials in the generators
        of the target and the t_i^-1.
    """
    forward = _RingMap(first, second, images)
    result = (forward.units, forward.respects_relations(), forward.respects_brackets())
    if back is None:
        return MapCheck(*result)
    backward = _RingMap(second, first, back)
    return MapCheck(*result, backward.units, backward.respects_relations(), forward.is_undone_by(backward),
                    backward.is_undone_by(forward))
