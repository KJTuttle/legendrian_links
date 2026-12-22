"""The L-infinity operations l_1, l_2, l_3, ... on the commutative Chekanov-Eliashberg algebra of a pointed Legendrian
link in R^3, from combinatorial data.

Everything follows L. Ng, An L-infinity structure for Legendrian contact homology (arXiv:2311.14614v2); all numbers
below are from it. Its signs differ from those of his earlier paper arXiv:0806.4598 (Remarks 2.17 and 2.33).

The data (PointedLinkData). A pointed link has chords a_1, ..., a_n, with upper end a_j^+ and lower end a_j^-, and base
points b_1, ..., b_s, at least one on each component. Chords and base points are numbered from 1, as in the paper. Each
component is the cyclic list of its chord ends and base points along its orientation. A marked point *_i sits just
before b_i, and the segment of b_i is the list of chord ends after b_i and before the next base point.

Letters. q_j and p_j for each chord, t_i^{+-1} for each base point. The ends of a letter (Section 2.3) are segments:

    q_j: e_- = the segment of a_j^+, e_+ = the segment of a_j^-,         p_j: the other way round,
    t_i: e_- = the segment of the base point before b_i, e_+ = that of b_i,    t_i^-1: the other way round.

|q_j| and |t_i| are given, |t_i| is even, and |p_j| = -1 - |q_j| (Section 2.4).

The algebra. A_SFT^comm is the graded commutative algebra over Q on all letters, yx = (-1)^{|x||y|} xy, so the square
of an odd letter is 0. A^comm is the part without p. An element is a dictionary {monomial: coefficient}; make one with
LInfinityAlgebra.element, from a string such as "1 + t_1 t_2 - 1/2 q_1 q_2".

The Hamiltonian h (Definitions 2.12 and 2.15) is a sum of signed words, one for each immersed disk with convex corners.
Every word has degree -2 and a letter p, and is cyclically composable: e_+ of a letter is e_- of the next one. h_k is
the part with exactly k letters p.

The bracket (Definition 2.21, Proposition 2.20) has degree +1, with {p_j, q_j} = 1 = -{q_j, p_j} and 0 for every other
pair of letters. It is a derivation in each input, with signs, so on monomials

    {x, y} = sum_j (x d/dp_j)(d/dq_j y) - (x d/dq_j)(d/dp_j y),

with the first derivative taken from the right and the second from the left.

The string coproduct delta (Definition 2.24, Proposition 2.26) has degree -1 and is a derivation with
delta(v) = theta(v) v on a letter v. Write [e] = q_j p_j for an end e of a_j, s(e) = +1 for a lower end and -1 for an
upper end, and S(E) = sum of s(e) [e] over a list E of ends. Then

    theta(t_i) = S(the segment before b_i),    theta(t_i^-1) = -theta(t_i),
    theta(q_j) = S(ends before a_j^+ on its segment) - S(ends before a_j^- on its segment) - q_j p_j,
    theta(p_j) = -theta(q_j).

The correction B for several base points (Definitions 2.28 and 2.29). V(v) = e_{e_+(v)} - e_{e_-(v)} in Z^s,
W(t_i^{+-1}) = +-e_i and W = 0 on chords, both additive on monomials;
B(x, y) = ((-1/2 V(x) + W(x)) . V(y)) x y for monomials x and y.

The operations on A^comm (Definition 3.3), l_k of degree k - 2:

    l_1(x) = {h_1, x},
    l_2(x_1, x_2) = (-1)^{|x_1|} {{h_2, x_1}, x_2} - 1/2 (-1)^{|x_1|} {delta x_1, x_2} - 1/2 {x_1, delta x_2}
                    - 1/2 B(x_1, x_2) + 1/2 (-1)^{|x_1||x_2|} B(x_2, x_1),
    l_k(x_1, ..., x_k) = (-1)^{|x_{k-1}| + |x_{k-3}| + ...} {...{{h_k, x_1}, x_2}, ..., x_k}    for k >= 3.

What is proven. For every pointed Legendrian link in R^3, over a field of characteristic other than 2:

- The master equation delta(h) = 1/2 {h, h} (Proposition 2.32). master_equation_sides computes both sides.
- The l_k satisfy graded symmetry, the Leibniz rule and the L-infinity relations (Definitions 3.1 and 3.2, Propositions
  3.4 and 3.6), so l_2 is a Poisson bracket on the homology of (A^comm, l_1) (Corollary 3.7).
- Moving a base point through a chord endpoint gives an isomorphism of the whole structure (Proposition 5.6 for an upper
  end, and the end of Section 5.2 for a lower end).

Over a field of characteristic 0, the structure up through l_2, and so the Poisson algebra on homology, is invariant
under Legendrian isotopy of pointed links with their Maslov potentials (Propositions 5.3 and 5.4).

This module knows nothing about diagrams: l_infinity_plat makes the data of a plat.
"""
from __future__ import annotations

import copy
import re
from collections.abc import Iterable, Mapping, Sequence
from dataclasses import dataclass
from fractions import Fraction
from functools import cached_property
from typing import NamedTuple

Coefficient = int | Fraction
# Pairs (letter code, exponent != 0) in increasing order of the codes, which LInfinityAlgebra numbers as q_1, ..., q_n,
# p_1, ..., p_n, t_1, ..., t_s. Only a t has a negative exponent, and an odd letter has exponent 1.
Monomial = tuple[tuple[int, int], ...]
Element = dict[Monomial, Coefficient]

_HALF = Fraction(1, 2)
_LETTER = re.compile(r'([qpt])_(\d+)(?:\^(-?\d+))?')
_TOKEN = re.compile(r'\s*(?:(?P<sign>[+-])|(?P<number>\d+(?:/\d+)?)(?![\w^])|'
                    r'(?P<letter>[qpt]_\d+(?:\^-?\d+)?)(?![\w^]))')


class Letter(NamedTuple):
    """A letter of a word: q_j or p_j (kind 'q' or 'p', exponent 1) or t_i^{+-1} (kind 't', exponent 1 or -1).
    Numbered from 1."""
    kind: str
    number: int
    exponent: int = 1

    def __str__(self) -> str:
        return f"{self.kind}_{self.number}" + (f"^{self.exponent}" if self.exponent != 1 else "")


class ChordEnd(NamedTuple):
    """An end of the chord a_j, numbered from 1: the upper end a_j^+ or the lower end a_j^-."""
    chord: int
    upper: bool

    def __str__(self) -> str:
        return f"a_{self.chord}^{'+' if self.upper else '-'}"


class BasePoint(NamedTuple):
    """The base point b_i, numbered from 1."""
    number: int

    def __str__(self) -> str:
        return f"b_{self.number}"


Word = tuple[Letter, ...]


def parse_word(text: str) -> Word:
    """The word written as letters separated by spaces, such as "t_1 q_1 t_3^-1 p_2"."""
    letters = []
    for token in text.split():
        match = _LETTER.fullmatch(token)
        if match is None:
            raise ValueError(f"{token!r} is not a letter such as q_1, p_2, t_3 or t_3^-1")
        letters.append(Letter(match[1], int(match[2]), int(match[3] or 1)))
    return tuple(letters)


def _add_to(output: Element, monomial: Monomial, coefficient: Coefficient) -> None:
    """Add coefficient * monomial to output in place, dropping a term that becomes 0."""
    total = output.get(monomial, 0) + coefficient
    if total:
        output[monomial] = total
    else:
        output.pop(monomial, None)


def linear_combination(terms: Iterable[tuple[Coefficient, Element]]) -> Element:
    """The sum of c * x over the pairs (c, x)."""
    output: Element = {}
    for c, x in terms:
        for monomial, coefficient in x.items():
            _add_to(output, monomial, c * coefficient)
    return output


@dataclass(frozen=True)
class PointedLinkData:
    """The combinatorial data of a pointed Legendrian link (see the top of the module), checked when it is made:
    ValueError unless every chord end and base point appears exactly once, each component has a base point, every |t_i|
    is even, and every word of h has a letter p, degree -2 and is cyclically composable.

    :param components: For each component, the cyclic list of its chord ends and base points along its orientation.
    :param chord_degrees: |q_1|, ..., |q_n|.
    :param base_point_degrees: |t_1|, ..., |t_s|.
    :param hamiltonian: The words of h with their signs, as pairs (1 or -1, word).
    """
    components: tuple[tuple[ChordEnd | BasePoint, ...], ...]
    chord_degrees: tuple[int, ...]
    base_point_degrees: tuple[int, ...]
    hamiltonian: tuple[tuple[int, Word], ...]

    def __post_init__(self) -> None:
        self._check_components()
        for i, degree in enumerate(self.base_point_degrees, 1):
            if degree % 2:
                raise ValueError(f"|t_{i}| = {degree} must be even")
        for sign, word in self.hamiltonian:
            self._check_word(sign, word)

    def _check_components(self) -> None:
        marks = [mark for component in self.components for mark in component]
        expected: set[ChordEnd | BasePoint] = {
            ChordEnd(j, upper) for j in range(1, len(self.chord_degrees) + 1) for upper in (True, False)}
        expected |= {BasePoint(i) for i in range(1, len(self.base_point_degrees) + 1)}
        for mark in sorted(expected | set(marks), key=str):
            count = marks.count(mark)
            if mark not in expected:
                raise ValueError(f"{mark} is on a component but has no degree")
            if count != 1:
                raise ValueError(f"{mark} must appear once in the components, not {count} times")
        for component in self.components:
            if not any(isinstance(mark, BasePoint) for mark in component):
                raise ValueError(f"The component {' '.join(map(str, component))} has no base point")

    def _check_word(self, sign: int, word: Word) -> None:
        name = ' '.join(map(str, word))
        if sign not in (1, -1):
            raise ValueError(f"The sign of the word {name} must be 1 or -1, not {sign}")
        for letter in word:
            self._check_letter(letter)
        if not any(letter.kind == 'p' for letter in word):
            raise ValueError(f"The word {name!r} of h has no letter p")
        degree = sum(self.degree(letter) for letter in word)
        if degree != -2:
            raise ValueError(f"The word {name} of h has degree {degree}, not -2")
        for letter, following in zip(word, word[1:] + word[:1], strict=True):
            if self.ends(letter)[1] != self.ends(following)[0]:
                raise ValueError(f"The word {name} of h is not cyclically composable: {following} cannot follow "
                                 f"{letter}")

    def _check_letter(self, letter: Letter) -> None:
        count = len(self.base_point_degrees if letter.kind == 't' else self.chord_degrees)
        exponents = (1, -1) if letter.kind == 't' else (1,)
        if letter.kind not in ('q', 'p', 't') or not 1 <= letter.number <= count or letter.exponent not in exponents:
            raise ValueError(f"{letter} is not a letter of this link, which has {len(self.chord_degrees)} chords and "
                             f"{len(self.base_point_degrees)} base points")

    def degree(self, letter: Letter) -> int:
        """|q_j|, |p_j| = -1 - |q_j|, or |t_i^{+-1}| = +-|t_i| (Section 2.4)."""
        if letter.kind == 't':
            return letter.exponent * self.base_point_degrees[letter.number - 1]
        degree = self.chord_degrees[letter.number - 1]
        return degree if letter.kind == 'q' else -1 - degree

    def ends(self, letter: Letter) -> tuple[int, int]:
        """(e_-, e_+) of a letter, as the numbers of the base points whose segments they are (Section 2.3)."""
        if letter.kind == 't':
            ends = (self.previous_base_point[letter.number], letter.number)
            forward = letter.exponent == 1
        else:
            ends = (self.segment_of[ChordEnd(letter.number, True)], self.segment_of[ChordEnd(letter.number, False)])
            forward = letter.kind == 'q'
        return ends if forward else (ends[1], ends[0])

    @cached_property
    def segments(self) -> dict[int, tuple[ChordEnd, ...]]:
        """{i: the chord ends after b_i and before the next base point, in order}."""
        output: dict[int, tuple[ChordEnd, ...]] = {}
        for component in self.components:
            positions = [k for k, mark in enumerate(component) if isinstance(mark, BasePoint)]
            for k, following in zip(positions, positions[1:] + positions[:1], strict=True):
                stretch = component[k + 1:following] if k < following else component[k + 1:] + component[:following]
                output[component[k][0]] = tuple(mark for mark in stretch if isinstance(mark, ChordEnd))
        return output

    @cached_property
    def segment_of(self) -> dict[ChordEnd, int]:
        """{chord end: the number of the base point whose segment holds it}."""
        return {end: i for i, ends in self.segments.items() for end in ends}

    @cached_property
    def previous_base_point(self) -> dict[int, int]:
        """{i: the number of the base point before b_i along its component}, which is i if b_i is alone there."""
        output: dict[int, int] = {}
        for component in self.components:
            points = [mark.number for mark in component if isinstance(mark, BasePoint)]
            output.update(zip(points[1:] + points[:1], points, strict=True))
        return output


class LInfinityAlgebra:
    """The operations l_k of a pointed Legendrian link, with the bracket, delta and B that define them (see the top of
    the module). Elements are never changed in place, except by the private methods that add to an output."""

    def __init__(self, data: PointedLinkData) -> None:
        self.data = data
        self.n_chords = len(data.chord_degrees)
        self.n_base_points = len(data.base_point_degrees)
        self._letters = [Letter(kind, j) for kind in 'qp' for j in range(1, self.n_chords + 1)]
        self._letters += [Letter('t', i) for i in range(1, self.n_base_points + 1)]
        self._code = {(letter.kind, letter.number): code for code, letter in enumerate(self._letters)}
        self._degrees = [data.degree(letter) for letter in self._letters]
        self._odd = [degree % 2 == 1 for degree in self._degrees]
        self._v = [self._letter_v(letter) for letter in self._letters]
        self._theta = [self._letter_theta(letter) for letter in self._letters]
        self._set_hamiltonian(linear_combination((sign, self.word(word)) for sign, word in data.hamiltonian))

    def _set_hamiltonian(self, hamiltonian: Element) -> None:
        self.hamiltonian = hamiltonian
        self._h_parts: dict[int, Element] = {}
        for monomial, coefficient in hamiltonian.items():
            self._h_parts.setdefault(self._p_count(monomial), {})[monomial] = coefficient
        self._h_derivatives = {k: self._right_derivatives(part) for k, part in self._h_parts.items()}

    def with_hamiltonian(self, hamiltonian: Element) -> LInfinityAlgebra:
        """The same algebra, bracket, delta and B with another element of A_SFT^comm as h. The element need not come
        from disks. ValueError unless every term has degree -2, a letter p and V = 0, which every sum of cyclically
        composable words has. The l_k satisfy the L-infinity relations when it also satisfies the master equation,
        which is not checked here (see master_equation_sides)."""
        hamiltonian = self._checked(hamiltonian)
        for monomial in hamiltonian:
            name = self.to_string({monomial: 1})
            if self._monomial_degree(monomial) != -2:
                raise ValueError(f"The term {name} has degree {self._monomial_degree(monomial)}, not -2")
            if self._p_count(monomial) == 0:
                raise ValueError(f"The term {name} has no letter p")
            if any(self._monomial_v(monomial)):
                raise ValueError(f"The term {name} has V = {tuple(self._monomial_v(monomial))}, not 0")
        output = copy.copy(self)
        output._set_hamiltonian(hamiltonian)
        return output

    # Elements

    def letter(self, letter: Letter) -> Element:
        """A letter as an element."""
        self.data._check_letter(letter)
        return {((self._code[letter.kind, letter.number], letter.exponent),): 1}

    def word(self, word: Sequence[Letter]) -> Element:
        """The product of the letters of a word, in order."""
        output: Element = {(): 1}
        for letter in word:
            output = self.multiply(output, self.letter(letter))
        return output

    def element(self, text: str) -> Element:
        """The element written in the form that to_string gives, such as "1 + t_1 t_2^-1 - 1/2 q_1 q_2": a sum of
        products of an optional rational number and letters with optional integer exponents. The letters may come in any
        order and are multiplied in the order given. ValueError for anything else."""
        output: Element = {}
        text = text.strip()
        position, sign = 0, 1
        term: Element | None = None   # the product read so far in the current term
        while position < len(text):
            match = _TOKEN.match(text, position)
            if match is None:
                raise ValueError(f"Cannot read {text!r} as an element, from {text[position:]!r} on")
            if match['sign']:
                if term is not None:
                    output = linear_combination([(1, output), (sign, term)])
                elif position != 0:
                    raise ValueError(f"Two signs in a row in {text!r}")
                sign, term = (1 if match['sign'] == '+' else -1), None
            elif match['number']:
                if term is not None:
                    raise ValueError(f"The number {match['number']} in {text!r} must come first in its term")
                try:
                    number = Fraction(match['number'])
                except ZeroDivisionError:
                    raise ValueError(f"The number {match['number']} in {text!r} has denominator 0") from None
                term = {}
                _add_to(term, (), number.numerator if number.denominator == 1 else number)
            else:
                start: Element = {(): 1}
                term = self.multiply(start if term is None else term, self._letter_power(match['letter']))
            position = match.end()
        if term is None:
            raise ValueError(f"{text!r} is empty or ends in a sign")
        return linear_combination([(1, output), (sign, term)])

    def _letter_power(self, text: str) -> Element:
        match = _LETTER.fullmatch(text)
        assert match is not None  # _TOKEN only gives letters
        exponent = int(match[3] or 1)
        if exponent < 0 and match[1] != 't':
            raise ValueError(f"{text}: only the t_i are invertible")
        factor = self.letter(Letter(match[1], int(match[2]), -1 if exponent < 0 else 1))
        output: Element = {(): 1}
        for _ in range(abs(exponent)):
            output = self.multiply(output, factor)
        return output

    def to_string(self, x: Element) -> str:
        """x in a readable form that element reads back, with the t_i first (they are even, so no sign comes in)."""
        def order(monomial: Monomial) -> tuple[int, Monomial]:
            return sum(e for code, e in monomial if code < 2 * self.n_chords), monomial

        output = ''
        for monomial in sorted(x, key=order):
            coefficient = x[monomial]
            t_part = [pair for pair in monomial if pair[0] >= 2 * self.n_chords]
            letters = ' '.join(str(self._letters[code]._replace(exponent=e))
                               for code, e in t_part + list(monomial[:len(monomial) - len(t_part)]))
            size = abs(coefficient)
            body = letters if letters and size == 1 else f"{size} {letters}".strip()
            if output:
                output += f" {'-' if coefficient < 0 else '+'} {body}"
            else:
                output = f"{'-' if coefficient < 0 else ''}{body}"
        return output or '0'

    def degree(self, x: Element) -> int:
        """|x| of a homogeneous element that is not 0; ValueError for any other."""
        degrees = {self._monomial_degree(monomial) for monomial in x}
        if len(degrees) != 1:
            raise ValueError(f"{self.to_string(x)} has no degree: its terms have degrees {sorted(degrees)}")
        return degrees.pop()

    def _checked(self, x: Element) -> Element:
        """x without zero coefficients; TypeError for a coefficient that is not an int or a Fraction, and ValueError
        for a monomial that is not in the form of Monomial for this algebra."""
        for monomial, coefficient in x.items():
            if not isinstance(coefficient, int | Fraction):
                raise TypeError(f"The coefficient {coefficient!r} must be an int or a Fraction")
            codes = [code for code, _ in monomial]
            if (codes != sorted(set(codes)) or any(not 0 <= code < len(self._letters) for code in codes)
                    or any(e == 0 or (e < 0 and code < 2 * self.n_chords) or (e != 1 and self._odd[code])
                           for code, e in monomial)):
                raise ValueError(f"{monomial} is not a monomial of this algebra (make elements with element or word)")
        return {monomial: coefficient for monomial, coefficient in x.items() if coefficient}

    def _monomial_degree(self, monomial: Monomial) -> int:
        return sum(self._degrees[code] * e for code, e in monomial)

    def _p_count(self, monomial: Monomial) -> int:
        return sum(e for code, e in monomial if self.n_chords <= code < 2 * self.n_chords)

    def multiply(self, x: Element, y: Element) -> Element:
        """The product xy in A_SFT^comm."""
        output: Element = {}
        self._add_product(output, 1, x, y)
        return output

    def _add_product(self, output: Element, scale: Coefficient, x: Element, y: Element) -> None:
        """Add scale * xy to output."""
        for a, a_coefficient in x.items():
            for b, b_coefficient in y.items():
                sign, monomial = self._multiply_monomials(a, b)
                if sign:
                    _add_to(output, monomial, sign * scale * a_coefficient * b_coefficient)

    def _multiply_monomials(self, a: Monomial, b: Monomial) -> tuple[int, Monomial]:
        """(sign, monomial) with ab = sign * monomial; the sign is 0 if ab = 0, as an odd letter appears twice."""
        exponents = dict(a)
        odd_in_a = [code for code, _ in a if self._odd[code]]
        swaps = 0
        for code, e in b:
            if self._odd[code]:
                if code in exponents:
                    return 0, ()
                swaps += sum(other > code for other in odd_in_a)
            exponents[code] = exponents.get(code, 0) + e
        return -1 if swaps % 2 else 1, tuple(sorted((code, e) for code, e in exponents.items() if e))

    # The bracket

    def bracket(self, x: Element, y: Element) -> Element:
        """{x, y} (Definition 2.21, Proposition 2.20)."""
        output: Element = {}
        self._add_bracket(output, 1, self._right_derivatives(x), y)
        return output

    def _derivative(self, monomial: Monomial, position: int, from_right: bool) -> tuple[int, Monomial]:
        """(c, m) with c * m the derivative of a monomial in its letter at a position, taken from the right or from the
        left: the letter is moved to that side, past the odd letters there, and removed."""
        code, e = monomial[position]
        passed = monomial[position + 1:] if from_right else monomial[:position]
        negative = self._odd[code] and sum(self._odd[other] for other, _ in passed) % 2
        left = ((code, e - 1),) if e != 1 else ()
        return -e if negative else e, monomial[:position] + left + monomial[position + 1:]

    def _right_derivatives(self, x: Element) -> dict[int, list[tuple[Monomial, Coefficient]]]:
        """{code of a letter q or p: the terms of the derivative of x in it from the right}. The bracket {x, .} only
        needs these, so h is indexed once and for all."""
        output: dict[int, list[tuple[Monomial, Coefficient]]] = {}
        for monomial, coefficient in x.items():
            for position, (code, _) in enumerate(monomial):
                if code < 2 * self.n_chords:
                    factor, rest = self._derivative(monomial, position, from_right=True)
                    output.setdefault(code, []).append((rest, factor * coefficient))
        return output

    def _add_bracket(self, output: Element, scale: Coefficient,
                     x_derivatives: Mapping[int, list[tuple[Monomial, Coefficient]]], y: Element) -> None:
        """Add scale * {x, y} to output, for x given by _right_derivatives."""
        n = self.n_chords
        for monomial, coefficient in y.items():
            for position, (code, _) in enumerate(monomial):
                if code >= 2 * n:
                    continue
                partner = code + n if code < n else code - n
                if partner not in x_derivatives:
                    continue
                factor, rest = self._derivative(monomial, position, from_right=False)
                # {p_j, q_j} = 1 and {q_j, p_j} = -1
                y_coefficient = scale * coefficient * (factor if partner >= n else -factor)
                for x_rest, x_coefficient in x_derivatives[partner]:
                    sign, product = self._multiply_monomials(x_rest, rest)
                    if sign:
                        _add_to(output, product, sign * x_coefficient * y_coefficient)

    # The string coproduct and the correction for several base points

    def _signed_ends(self, ends: Iterable[ChordEnd]) -> Element:
        """S(ends): the sum of +q_j p_j for each lower end a_j^- and -q_j p_j for each upper end a_j^+."""
        return linear_combination((-1 if end.upper else 1, self._chord_product(end.chord)) for end in ends)

    def _chord_product(self, chord: int) -> Element:
        return {((self._code['q', chord], 1), (self._code['p', chord], 1)): 1}

    def _letter_theta(self, letter: Letter) -> Element:
        """theta(v) with delta(v) = theta(v) v, for v = q_j, p_j or t_i."""
        data = self.data
        if letter.kind == 't':
            return self._signed_ends(data.segments[data.previous_base_point[letter.number]])
        before = {}
        for upper in (True, False):
            end = ChordEnd(letter.number, upper)
            segment = data.segments[data.segment_of[end]]
            before[upper] = self._signed_ends(segment[:segment.index(end)])
        sign = 1 if letter.kind == 'q' else -1
        return linear_combination([(sign, before[True]), (-sign, before[False]),
                                   (-sign, self._chord_product(letter.number))])

    def delta(self, x: Element) -> Element:
        """The string coproduct delta(x) (Definition 2.24, Proposition 2.26). theta is odd, so moving it to the front of
        a monomial cancels the signs of the Leibniz rule: delta(m) = (sum of theta(v) over the letters v of m) m."""
        output: Element = {}
        for monomial, coefficient in x.items():
            theta = linear_combination((e, self._theta[code]) for code, e in monomial)
            self._add_product(output, coefficient, theta, {monomial: 1})
        return output

    def _letter_v(self, letter: Letter) -> list[int]:
        """V(v) = e_{e_+(v)} - e_{e_-(v)}."""
        start, end = self.data.ends(letter)
        v = [0] * self.n_base_points
        v[end - 1] += 1
        v[start - 1] -= 1
        return v

    def _monomial_v(self, monomial: Monomial) -> list[int]:
        return [sum(self._v[code][i] * e for code, e in monomial) for i in range(self.n_base_points)]

    def _monomial_w(self, monomial: Monomial) -> list[int]:
        w = [0] * self.n_base_points
        for code, e in monomial:
            if code >= 2 * self.n_chords:
                w[code - 2 * self.n_chords] = e
        return w

    def base_point_correction(self, x: Element, y: Element) -> Element:
        """B(x, y) (Definitions 2.28 and 2.29)."""
        output: Element = {}
        y_vectors = [(b, coefficient, self._monomial_v(b)) for b, coefficient in y.items()]
        for a, a_coefficient in x.items():
            left = [w - _HALF * v for v, w in zip(self._monomial_v(a), self._monomial_w(a), strict=True)]
            for b, b_coefficient, v_b in y_vectors:
                beta = sum((c * v for c, v in zip(left, v_b, strict=True)), Fraction(0))
                if beta:
                    self._add_product(output, beta, {a: a_coefficient}, {b: b_coefficient})
        return output

    # The operations

    def h(self, k: int) -> Element:
        """h_k, the part of the Hamiltonian with exactly k letters p."""
        return dict(self._h_parts.get(k, {}))

    def master_equation_sides(self) -> tuple[Element, Element]:
        """(delta(h), 1/2 {h, h}), which are equal for the h of a pointed Legendrian link (Proposition 2.32)."""
        right = linear_combination([(_HALF, self.bracket(self.hamiltonian, self.hamiltonian))])
        return self.delta(self.hamiltonian), right

    def l(self, *inputs: Element) -> Element:
        """l_k(x_1, ..., x_k) for k = the number of inputs, at least 1 (Definition 3.3). Each input is a homogeneous
        element of A^comm, so without p; ValueError for any other. An input of 0 gives 0."""
        if not inputs:
            raise ValueError("l_k needs at least one input")
        xs = [self._checked(x) for x in inputs]
        for x in xs:
            if any(self._p_count(monomial) for monomial in x):
                raise ValueError(f"{self.to_string(x)} has a letter p, so it is not in A^comm")
        odd = [self.degree(x) % 2 for x in xs if x]
        if len(odd) < len(xs):
            return {}
        k = len(xs)
        output: Element = {}
        sign = -1 if sum(odd[i] for i in range(k - 2, -1, -2)) % 2 else 1
        self._add_bracket(output, sign, self._h_derivatives.get(k, {}), xs[0])
        for x in xs[1:]:
            output = self.bracket(output, x)
        if k == 2:
            return linear_combination([(1, output), (1, self.string_part(xs[0], xs[1]))])
        return output

    def string_part(self, x: Element, y: Element) -> Element:
        """The part of l_2(x, y) that does not involve h, for homogeneous x and y (see Proposition 3.8):
        - 1/2 (-1)^{|x|} {delta x, y} - 1/2 {x, delta y} - 1/2 B(x, y) + 1/2 (-1)^{|x||y|} B(y, x)."""
        if not x or not y:
            return {}
        x_odd, y_odd = self.degree(x) % 2, self.degree(y) % 2
        return linear_combination([
            (_HALF if x_odd else -_HALF, self.bracket(self.delta(x), y)),
            (-_HALF, self.bracket(x, self.delta(y))),
            (-_HALF, self.base_point_correction(x, y)),
            (-_HALF if x_odd and y_odd else _HALF, self.base_point_correction(y, x)),
        ])
