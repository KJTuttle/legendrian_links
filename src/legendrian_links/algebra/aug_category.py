"""The augmentation category Aug_+ of a Legendrian knot with one base point: the morphism complexes Hom_+(e_1, e_2)
with their differential m_1 and composition m_2, the endomorphism algebras H^0 Hom_+(e, e), their unit groups Aut e,
and isomorphism of augmentations.

Everything follows Ng-Rutherford-Shende-Sivek-Zaslow, Augmentations are sheaves (NRSSZ, arXiv:1502.04939), Proposition
4.26, which describes Aug_+ of a knot with a single base point directly from its Chekanov-Eliashberg DGA A. The DGA is
semi-free (NRSSZ Definition 3.1): generators a_1, ..., a_r (the Reeb chords) and t^{+-1} of degree 0 with d t = 0, where
t does not commute with the a_k, so each word of a differential has its t letters in place. BasePointedDGA holds it.

The m-copy DGA A^m (NRSSZ Propositions 3.25 and 4.26) has generators a_k^{ij} (1 <= i, j <= m) of degree |a_k|, x^{ij}
of degree 0 and y^{ij} of degree -1 (i < j), and (t^i)^{+-1}. With the m x m matrices A_k = (a_k^{ij}), the unipotent
upper triangular X and the strictly upper triangular Y, Delta = Diag(t^1, ..., t^m) and the algebra map Phi(a_k) = A_k,
Phi(t) = Delta X, its differential is

    d A_k = Phi(d a_k) + Y A_k - (-1)^|a_k| A_k Y,    d X = Delta^-1 Y Delta X - X Y,    d Y = Y^2.

Hom_+(e_1, e_2) has the basis a_k^+ (degree |a_k| + 1), x^+ (degree 1) and y^+ (degree 0), dual to the generators
a_k^{12}, x^{12}, y^{12} of A^2. For augmentations e_1, ..., e_{k+1} of A, the diagonal augmentation e of A^{k+1} is
e_i(a) on a^{ii}, e_i(t) on t^i and 0 on every other generator; d_e = phi_e d phi_e^-1 with phi_e(a) = a + e(a), and

    m_k(alpha_k, ..., alpha_1) = (-1)^sigma sum_a a^+ Coeff_{alpha_1^{12} ... alpha_k^{k,k+1}}(d_e a^{1,k+1}),
    sigma = k(k-1)/2 + sum_{p<q} |alpha_p^+||alpha_q^+| + |alpha_{k-1}^+| + |alpha_{k-3}^+| + ...

with a over the chords a_k, x and y, alpha_1 in Hom_+(e_1, e_2) and alpha_k in Hom_+(e_k, e_{k+1}). The unit of
Hom_+(e, e) is -y^+ (NRSSZ Proposition 3.28). Only m_1 and m_2 are built here, which is all that H^0 Hom_+(e, e) and
isomorphism of objects need.

Expanding these formulas gives the coefficients below (e_i also on the t letters, as e_i(t)^{+-1}). The (i, j) entry,
i < j, of the matrix of a letter is a^{ij} for a chord a, t^i x^{ij} for t, and -x^{ij} (t^j)^-1 for t^-1 when j = i + 1
(_off_diagonal_entry); the (1, 3) entry of the matrix of t^-1 also has the term x^{12} x^{23} (t^3)^-1.

- m_1(b^+) = sum_a Coeff_b(d_e a^{12}) a^+. A term c w_1 ... w_n of d a contributes, for each letter w_p, its (1, 2)
  entry times c e_1(w_1 ... w_{p-1}) e_2(w_{p+1} ... w_n). The chord part is the bilinearized differential with e_1 on
  the left and e_2 on the right; t letters give x^{12}. From Y A - (-1)^|a| A Y, Coeff_y(d_e a^{12}) = e_2(a) - e_1(a)
  (e_i vanish outside degree 0); from d X, Coeff_y(d_e x^{12}) = e_1(t)^-1 e_2(t) - 1.
- m_2: Coeff_{b_1 b_2}(d_e a^{13}) with b_1 from the (1, 2) entry of a letter w_p and b_2 from the (2, 3) entry of a
  later letter w_q, times c e_1(w_1 ... w_{p-1}) e_2(w_{p+1} ... w_{q-1}) e_3(w_{q+1} ... w_n); plus x^{12} x^{23} from
  each t^-1 letter; plus y^{12} a^{23} (coefficient 1) and a^{12} y^{23} (coefficient -(-1)^|a|) from Y A - A Y;
  plus, from d x^{13} = (t^1)^-1 y^{12} t^2 x^{23} - x^{12} y^{23} + ..., the coefficients e_1(t)^-1 e_2(t) of y x and
  -1 of x y; plus y^{12} y^{23} in d y^{13} = (Y^2)^{13}.
"""
from __future__ import annotations

import itertools
import math
from collections.abc import Iterator, Sequence
from dataclasses import dataclass
from functools import cached_property
from typing import TYPE_CHECKING, Any, NamedTuple

from ..surgery.sparse_rank import SparseMatrix, rank_mod_p, reduce_with_chains
from .homotopy import solve_mod_p

if TYPE_CHECKING:
    from sympy.core.symbol import Symbol

    from .dga import DGA

T = -1      # the letter t in a word of a BasePointedDGA
T_INV = -2  # the letter t^-1

# Units of a non-commutative H^0 Hom_+(e, e), and isomorphisms, are found by listing elements: at most this many
MAX_ENUMERATION = 2 ** 16


class TooManyElements(ValueError):
    """Raised when a count or a search would list more than MAX_ENUMERATION elements."""

Word = tuple[int, ...]
Vector = dict[int, int]     # {basis index: nonzero coefficient mod p}


class Augmentation(NamedTuple):
    """An augmentation of a BasePointedDGA: its values on the generators, in order, and its value on t (a unit). Build
    it with BasePointedDGA.augmentation_from_values (or augmentation_from_dga), which checks it."""
    values: tuple[int, ...]
    t: int


class _LinearSlot(NamedTuple):
    """A letter w_p of a term c w of d(generator) whose other letters all have degree 0: it can contribute to m_1."""
    generator: int
    letter: int
    coefficient: int
    before: Word
    after: Word


class _QuadraticSlot(NamedTuple):
    """Two letters w_p, w_q (p < q) of a term c w of d(generator) whose other letters all have degree 0: they can
    contribute to m_2."""
    generator: int
    first: int
    second: int
    coefficient: int
    before: Word
    middle: Word
    after: Word


@dataclass(frozen=True)
class BasePointedDGA:
    """A semi-free DGA over Z/p of a Legendrian knot with one base point (NRSSZ arXiv:1502.04939, Definition 3.1):
    generators 0, ..., r - 1 with gradings, and the letters T = t and T_INV = t^-1 of degree 0 kept in place in each
    word. differentials[g] lists the terms (coefficient, word) of d(g); a word is a tuple of generators and T, T_INV,
    and the empty word is the constant 1. Gradings are reduced mod grading_mod (0 for Z gradings)."""
    gradings: tuple[int, ...]
    differentials: tuple[tuple[tuple[int, Word], ...], ...]
    coeff_mod: int
    grading_mod: int = 0

    def __post_init__(self) -> None:
        p = self.coeff_mod
        if p < 2 or any(p % d == 0 for d in range(2, math.isqrt(p) + 1)):
            raise ValueError(f"The augmentation category is built over a field Z/p, so coeff_mod must be a prime, not "
                             f"{p}")
        if self.grading_mod % 2 and p != 2:
            raise ValueError(f"With grading_mod {self.grading_mod} (odd) the signs (-1)^|a| are not defined, so the "
                             f"augmentation category needs coeff_mod 2, not {p}")
        if self.grading_mod and any(not 0 <= g < self.grading_mod for g in self.gradings):
            raise ValueError(f"Gradings must be reduced mod grading_mod {self.grading_mod}")
        if len(self.differentials) != len(self.gradings):
            raise ValueError("BasePointedDGA needs one differential per generator")
        letters = {x for terms in self.differentials for _, word in terms for x in word}
        if not letters <= set(range(len(self.gradings))) | {T, T_INV}:
            raise ValueError(f"Words may only hold generators 0..{len(self.gradings) - 1}, T and T_INV")

    @property
    def n_generators(self) -> int:
        """The number r of generators a_k (Reeb chords)."""
        return len(self.gradings)

    @property
    def x(self) -> int:
        """The index of x^+ in the basis of Hom_+: the chords a_k^+ are 0, ..., r - 1, then x^+ and y^+."""
        return self.n_generators

    @property
    def y(self) -> int:
        """The index of y^+ in the basis of Hom_+."""
        return self.n_generators + 1

    def reduce_degree(self, degree: int) -> int:
        """A degree reduced mod grading_mod."""
        return degree % self.grading_mod if self.grading_mod else degree

    def letter_degree(self, letter: int) -> int:
        """The degree of a letter of a word; t and t^-1 have degree 0."""
        return 0 if letter < 0 else self.gradings[letter]

    def hom_degree(self, b: int) -> int:
        """The degree of the basis element b of Hom_+: |a_k^+| = |a_k| + 1, |x^+| = 1, |y^+| = 0 (NRSSZ Prop. 4.26)."""
        degree = self.gradings[b] + 1 if b < self.n_generators else 1 if b == self.x else 0
        return self.reduce_degree(degree)

    def hom_basis(self, degree: int) -> list[int]:
        """The basis elements of Hom_+ of this degree (mod grading_mod)."""
        return [b for b in range(self.n_generators + 2) if self.hom_degree(b) == self.reduce_degree(degree)]

    @cached_property
    def linear_slots(self) -> tuple[_LinearSlot, ...]:
        """Every place where a term of a differential can contribute to m_1 (see _LinearSlot). Augmentations vanish
        outside degree 0, so the other letters of the term must have degree 0."""
        slots: list[_LinearSlot] = []
        for g, terms in enumerate(self.differentials):
            for c, word in terms:
                nonzero = [i for i, x in enumerate(word) if self.letter_degree(x) != 0]
                positions = nonzero if len(nonzero) == 1 else range(len(word)) if not nonzero else []
                slots.extend(_LinearSlot(g, word[i], c, word[:i], word[i + 1:]) for i in positions)
        return tuple(slots)

    @cached_property
    def quadratic_slots(self) -> tuple[_QuadraticSlot, ...]:
        """Every place where a term of a differential can contribute to m_2 (see _QuadraticSlot)."""
        slots: list[_QuadraticSlot] = []
        for g, terms in enumerate(self.differentials):
            for c, word in terms:
                nonzero = {i for i, x in enumerate(word) if self.letter_degree(x) != 0}
                if len(nonzero) > 2:
                    continue
                for i, j in itertools.combinations(range(len(word)), 2):
                    if nonzero <= {i, j}:
                        slots.append(_QuadraticSlot(g, word[i], word[j], c, word[:i], word[i + 1:j], word[j + 1:]))
        return tuple(slots)

    @cached_property
    def t_inverse_slots(self) -> tuple[_LinearSlot, ...]:
        """The t^-1 letters of terms whose other letters all have degree 0: the (1, 3) entry of Phi(t^-1) =
        X^-1 Delta^-1 has the term x^{12} x^{23} (t^3)^-1, so each contributes to m_2(x^+, x^+)."""
        return tuple(slot for slot in self.linear_slots if slot.letter == T_INV)

    def augmentation_from_values(self, values: Sequence[int], t: int) -> Augmentation:
        """An Augmentation from its values on the generators and on t, reduced mod p. Raises ValueError unless it is
        graded (zero outside degree 0), t is a unit and e(d a) = 0 for every generator a."""
        p = self.coeff_mod
        aug = Augmentation(tuple(v % p for v in values), t % p)
        if len(values) != self.n_generators or not aug.t:
            raise ValueError("An augmentation needs one value per generator and a unit value on t")
        if any(v and self.gradings[g] != 0 for g, v in enumerate(aug.values)):
            raise ValueError("An augmentation vanishes outside degree 0")
        if any(sum(c * _word_value(aug, word, p) for c, word in terms) % p for terms in self.differentials):
            raise ValueError(f"{values} with t = {t} is not an augmentation: e(d a) != 0 for some generator a")
        return aug


def augmentation_from_dga(base: BasePointedDGA, dga: DGA, aug: dict[Symbol, Any]) -> Augmentation:
    """The Augmentation of base for an augmentation of dga, the same DGA with t a commuting coefficient (as
    PlatDiagram.lch_dga and lch_base_pointed_dga): its values in the order of dga.gradings and its t from
    dga.coefficient_subs."""
    if len(dga.coefficient_subs) != 1:
        raise ValueError("The DGA of a knot with one base point has one coefficient t")
    (t,) = dga.coefficient_subs.values()
    return base.augmentation_from_values(dga.augmentation_values(aug), t)


def _letter_value(aug: Augmentation, letter: int, p: int) -> int:
    """The value of an augmentation on a letter: e(a), e(t) or e(t)^-1."""
    if letter == T:
        return aug.t
    if letter == T_INV:
        return pow(aug.t, -1, p)
    return aug.values[letter]


def _word_value(aug: Augmentation, word: Word, p: int) -> int:
    """The value of an augmentation on a word, mod p."""
    value = 1
    for letter in word:
        value = value * _letter_value(aug, letter, p) % p
        if not value:
            break
    return value


def _off_diagonal_entry(dga: BasePointedDGA, letter: int, left: Augmentation, right: Augmentation) -> tuple[int, int]:
    """The (i, i + 1) entry of Phi(letter) after the diagonal augmentation, as (basis element of Hom_+, factor), with
    left = e_i and right = e_{i+1}: a^{i,i+1} for a chord a, t^i x^{i,i+1} for t and -x^{i,i+1} (t^{i+1})^-1 for t^-1
    (Phi(t) = Delta X, NRSSZ Prop. 4.26)."""
    p = dga.coeff_mod
    if letter == T:
        return dga.x, left.t
    if letter == T_INV:
        return dga.x, -pow(right.t, -1, p) % p
    return letter, 1


def _add(vector: Vector, index: int, value: int, p: int) -> None:
    """vector[index] += value mod p, keeping only nonzero entries."""
    new = (vector.get(index, 0) + value) % p
    if new:
        vector[index] = new
    else:
        vector.pop(index, None)


def m1_columns(dga: BasePointedDGA, e_1: Augmentation, e_2: Augmentation) -> dict[int, Vector]:
    """The differential m_1 of Hom_+(e_1, e_2) as {b: m_1(b^+)}, with m_1(b^+) = sum_a Coeff_b(d_e a^{12}) a^+ (NRSSZ
    Prop. 4.26 with k = 1, sigma = 0). The coefficients are in the module docstring. Zero columns are left out."""
    p = dga.coeff_mod
    columns: dict[int, Vector] = {}
    for a, letter, c, before, after in dga.linear_slots:
        b, factor = _off_diagonal_entry(dga, letter, e_1, e_2)
        value = c * factor * _word_value(e_1, before, p) * _word_value(e_2, after, p)
        _add(columns.setdefault(b, {}), a, value, p)
    y_column = columns.setdefault(dga.y, {})
    for a in range(dga.n_generators):
        # Y A - (-1)^|a| A Y gives y^{12} a^{22} - (-1)^|a| a^{11} y^{12}
        _add(y_column, a, e_2.values[a] - (-1) ** (dga.gradings[a] % 2) * e_1.values[a], p)
    # d x^{12} = (t^1)^-1 y^{12} t^2 - y^{12}
    _add(y_column, dga.x, pow(e_1.t, -1, p) * e_2.t - 1, p)
    return {b: column for b, column in columns.items() if column}


def m2_coefficients(
    dga: BasePointedDGA, e_1: Augmentation, e_2: Augmentation, e_3: Augmentation
) -> dict[tuple[int, int], Vector]:
    """{(b_1, b_2): {a: Coeff_{b_1^{12} b_2^{23}}(d_e a^{13})}} for the diagonal augmentation e = (e_1, e_2, e_3) of
    the 3-copy, before the sign of m_2 (see m2). The coefficients are in the module docstring."""
    p = dga.coeff_mod
    coefficients: dict[tuple[int, int], Vector] = {}
    for a, first, second, c, before, middle, after in dga.quadratic_slots:
        b_1, factor_1 = _off_diagonal_entry(dga, first, e_1, e_2)
        b_2, factor_2 = _off_diagonal_entry(dga, second, e_2, e_3)
        value = c * factor_1 * factor_2 * _word_value(e_1, before, p) * _word_value(e_2, middle, p) * _word_value(
            e_3, after, p)
        _add(coefficients.setdefault((b_1, b_2), {}), a, value, p)
    for a, _, c, before, after in dga.t_inverse_slots:
        # the term x^{12} x^{23} (t^3)^-1 of the (1, 3) entry of Phi(t^-1) = X^-1 Delta^-1
        value = c * _word_value(e_1, before, p) * pow(e_3.t, -1, p) * _word_value(e_3, after, p)
        _add(coefficients.setdefault((dga.x, dga.x), {}), a, value, p)
    for a in range(dga.n_generators):
        # Y A - (-1)^|a| A Y gives y^{12} a^{23} - (-1)^|a| a^{12} y^{23}
        _add(coefficients.setdefault((dga.y, a), {}), a, 1, p)
        _add(coefficients.setdefault((a, dga.y), {}), a, -(-1) ** (dga.gradings[a] % 2), p)
    # d x^{13} = (t^1)^-1 y^{12} t^2 x^{23} - x^{12} y^{23} + (terms with x^{13}, y^{13}); d y^{13} = y^{12} y^{23}
    _add(coefficients.setdefault((dga.y, dga.x), {}), dga.x, pow(e_1.t, -1, p) * e_2.t, p)
    _add(coefficients.setdefault((dga.x, dga.y), {}), dga.x, -1, p)
    _add(coefficients.setdefault((dga.y, dga.y), {}), dga.y, 1, p)
    return {key: vector for key, vector in coefficients.items() if vector}


def m2(
    dga: BasePointedDGA, coefficients: dict[tuple[int, int], Vector], alpha_2: Vector, alpha_1: Vector
) -> Vector:
    """m_2(alpha_2, alpha_1) in Hom_+(e_1, e_3) for alpha_1 in Hom_+(e_1, e_2) and alpha_2 in Hom_+(e_2, e_3), from
    m2_coefficients(dga, e_1, e_2, e_3): the sum over basis elements b_1 of alpha_1 and b_2 of alpha_2 of
    (-1)^sigma Coeff_{b_1 b_2}(d_e a^{13}) a^+ with sigma = 1 + |b_1^+||b_2^+| + |b_1^+| (NRSSZ Prop. 4.26, k = 2)."""
    p = dga.coeff_mod
    result: Vector = {}
    for b_1, c_1 in alpha_1.items():
        d_1 = dga.hom_degree(b_1)
        for b_2, c_2 in alpha_2.items():
            vector = coefficients.get((b_1, b_2))
            if vector is None:
                continue
            sign = (-1) ** ((1 + d_1 * dga.hom_degree(b_2) + d_1) % 2)
            for a, c in vector.items():
                _add(result, a, sign * c_1 * c_2 * c, p)
    return result


def unit(dga: BasePointedDGA) -> Vector:
    """The unit -y^+ of Hom_+(e, e) (NRSSZ Proposition 3.28)."""
    return {dga.y: dga.coeff_mod - 1}


def _sparse(vectors: Sequence[Vector], n_rows: int) -> SparseMatrix:
    """The SparseMatrix with these columns."""
    return SparseMatrix([dict(v) for v in vectors], n_rows)


def _express(columns: Sequence[Vector], target: Vector, p: int) -> list[int] | None:
    """Coefficients c_j with sum_j c_j columns[j] = target mod p, or None if target is not in their span."""
    rows: dict[int, dict[int, int]] = {}
    for j, column in enumerate(columns):
        for i, c in column.items():
            rows.setdefault(i, {})[j] = c
    solution = solve_mod_p(rows, target, list(range(len(columns))), p)
    return None if solution is None else [solution.get(j, 0) for j in range(len(columns))]


class Cohomology(NamedTuple):
    """A degree of the cohomology of Hom_+(e_1, e_2): representatives of a basis of H^k (cocycles, as vectors in the
    basis of Hom_+) and a basis of the coboundaries B^k, so that each class has one representative mod B^k."""
    representatives: list[Vector]
    coboundaries: list[Vector]

    def coordinates(self, cocycle: Vector, p: int) -> list[int]:
        """The coordinates of the class of a cocycle in the basis of representatives."""
        solution = _express(self.coboundaries + self.representatives, cocycle, p)
        if solution is None:
            raise ValueError(f"{cocycle} is not a cocycle of this degree")
        return solution[len(self.coboundaries):]


def cohomology(dga: BasePointedDGA, columns: dict[int, Vector], degree: int) -> Cohomology:
    """H^degree of the complex (Hom_+, m_1) given by m1_columns. Cocycles are the combinations of the degree basis that
    m_1 kills (the chains of reduce_with_chains that reduce to zero); representatives are the cocycles that stay
    independent of the coboundaries, the images of the basis of degree - 1."""
    p = dga.coeff_mod
    basis = dga.hom_basis(degree)
    size = dga.n_generators + 2
    leads, chains = reduce_with_chains(_sparse([columns.get(b, {}) for b in basis], size), p)
    cocycles = [{basis[j]: c for j, c in chain.items()} for lead, chain in zip(leads, chains, strict=True)
                if lead is None]
    images = [columns[b] for b in dga.hom_basis(degree - 1) if b in columns]
    leads, _ = reduce_with_chains(_sparse(images + cocycles, size), p)
    coboundaries = [v for v, lead in zip(images, leads[:len(images)], strict=True) if lead is not None]
    representatives = [v for v, lead in zip(cocycles, leads[len(images):], strict=True) if lead is not None]
    return Cohomology(representatives, coboundaries)


def cohomology_dimensions(dga: BasePointedDGA, e_1: Augmentation, e_2: Augmentation) -> dict[int, int]:
    """{k: dim H^k Hom_+(e_1, e_2)} for the degrees with nonzero cohomology (mod grading_mod), from the ranks of m_1."""
    p = dga.coeff_mod
    columns = m1_columns(dga, e_1, e_2)
    degrees = sorted({dga.hom_degree(b) for b in range(dga.n_generators + 2)})
    size = dga.n_generators + 2
    rank = {k: rank_mod_p(_sparse([columns.get(b, {}) for b in dga.hom_basis(k)], size), p) for k in degrees}
    dims = {k: len(dga.hom_basis(k)) - rank[k] - rank.get(dga.reduce_degree(k - 1), 0) for k in degrees}
    return {k: n for k, n in dims.items() if n}


@dataclass(frozen=True)
class FiniteAlgebra:
    """A finite-dimensional unital associative algebra over F_p by structure constants: products[i][j] is e_i e_j in
    the basis e_0, ..., e_{d-1}, and unit is the vector of 1."""
    products: tuple[tuple[Vector, ...], ...]
    unit: Vector
    p: int

    @property
    def dimension(self) -> int:
        """The dimension d over F_p."""
        return len(self.products)

    def multiply(self, u: Vector, v: Vector) -> Vector:
        """The product u v."""
        result: Vector = {}
        for i, a in u.items():
            for j, b in v.items():
                for k, c in self.products[i][j].items():
                    _add(result, k, a * b * c, self.p)
        return result

    def is_commutative(self) -> bool:
        """Whether e_i e_j = e_j e_i for all i, j."""
        pairs = itertools.combinations(range(self.dimension), 2)
        return all(self.products[i][j] == self.products[j][i] for i, j in pairs)

    def elements(self) -> Iterator[Vector]:
        """Every element, as a vector; p^d of them."""
        for values in itertools.product(range(self.p), repeat=self.dimension):
            yield {i: v for i, v in enumerate(values) if v}

    def is_unit(self, a: Vector) -> bool:
        """Whether a is invertible: in a finite-dimensional algebra, exactly when left multiplication by a is
        injective."""
        images = [self.multiply(a, {i: 1}) for i in range(self.dimension)]
        return rank_mod_p(_sparse(images, self.dimension), self.p) == self.dimension

    def count_units(self) -> int:
        """The number of units. For a commutative algebra this uses its structure (_count_units_commutative); otherwise
        it lists the p^d elements, and raises TooManyElements above MAX_ENUMERATION."""
        if self.is_commutative():
            return self._count_units_commutative()
        if self.p ** self.dimension > MAX_ENUMERATION:
            raise TooManyElements(f"Counting the units of a non-commutative algebra of dimension {self.dimension} over "
                             f"F_{self.p} lists {self.p}^{self.dimension} elements, more than {MAX_ENUMERATION}")
        return self.count_units_by_enumeration()

    def count_units_by_enumeration(self) -> int:
        """The number of units, by testing every element (the reference for count_units)."""
        return sum(1 for a in self.elements() if self.is_unit(a))

    def _frobenius(self, v: Vector) -> Vector:
        """v^p."""
        result = self.unit
        for _ in range(self.p):
            result = self.multiply(result, v)
        return result

    def _count_units_commutative(self) -> int:
        """The number of units of a commutative algebra R over F_p. The Frobenius F(v) = v^p is F_p-linear, its d-th
        power kills exactly the nilradical N, and its image S is a reduced subalgebra isomorphic to R/N, a product of
        fields F_{p^{d_i}} on which F is an automorphism. Units of R are the elements whose image in R/N is a unit, so
        there are |N| prod_i (p^{d_i} - 1). The degrees d_i come from the dimensions n_k = dim ker(F^k - 1) on S =
        sum_i gcd(k, d_i) (the fixed field of F^k in F_{p^d} is F_{p^gcd(k, d)}), by Moebius inversion in
        _field_degrees."""
        d, p = self.dimension, self.p
        images = [{i: 1} for i in range(d)]
        for _ in range(d):
            images = [self._frobenius(v) for v in images]
        leads, _ = reduce_with_chains(_sparse(images, d), p)
        s_basis = [v for v, lead in zip(images, leads, strict=True) if lead is not None]
        nilradical_dimension = d - len(s_basis)
        # the matrix of F on S, as columns of coordinates in s_basis
        frobenius = []
        for v in s_basis:
            coordinates = _express(s_basis, self._frobenius(v), p)
            assert coordinates is not None   # F maps S to itself
            frobenius.append({i: c for i, c in enumerate(coordinates) if c})
        fixed_dimensions = []
        power = [{i: 1} for i in range(len(s_basis))]
        for _ in range(len(s_basis)):
            power = [_apply(frobenius, column, p) for column in power]
            shifted = [dict(column) for column in power]
            for i, column in enumerate(shifted):
                _add(column, i, -1, p)
            fixed_dimensions.append(len(s_basis) - rank_mod_p(_sparse(shifted, len(s_basis)), p))
        units = p ** nilradical_dimension
        for degree, count in _field_degrees(fixed_dimensions).items():
            units *= (p ** degree - 1) ** count
        return units


def _apply(matrix: list[Vector], vector: Vector, p: int) -> Vector:
    """The matrix (a list of columns) applied to a vector."""
    result: Vector = {}
    for j, c in vector.items():
        for i, v in matrix[j].items():
            _add(result, i, c * v, p)
    return result


def _moebius(n: int) -> int:
    """The Moebius function."""
    result, m, f = 1, n, 2
    while f * f <= m:
        if m % f == 0:
            m //= f
            if m % f == 0:
                return 0
            result = -result
        f += 1
    return -result if m > 1 else result


def _totient(n: int) -> int:
    """Euler's totient function."""
    return sum(1 for k in range(1, n + 1) if math.gcd(k, n) == 1)


def _field_degrees(fixed_dimensions: Sequence[int]) -> dict[int, int]:
    """{d: how many factors F_{p^d}} of a product of finite fields of total dimension s = len(fixed_dimensions), from
    n_k = fixed_dimensions[k - 1] = sum_i gcd(k, d_i) for k = 1..s. Writing gcd(k, d) = sum_{f | k, f | d} phi(f) gives
    n_k = sum_{f | k} phi(f) D_f with D_f = #{i : f | d_i}, so phi(k) D_k = sum_{f | k} mu(k/f) n_f, and the number of
    factors of degree exactly d is sum_{d | f} mu(f/d) D_f."""
    s = len(fixed_dimensions)
    divisible = {k: sum(_moebius(k // f) * fixed_dimensions[f - 1] for f in range(1, k + 1) if k % f == 0)
                 // _totient(k) for k in range(1, s + 1)}
    counts = {d: sum(_moebius(f // d) * divisible[f] for f in range(d, s + 1, d)) for d in range(1, s + 1)}
    return {d: c for d, c in counts.items() if c}


def endomorphism_algebra(dga: BasePointedDGA, e: Augmentation) -> FiniteAlgebra:
    """H^0 Hom_+(e, e) with the product [a][b] = [m_2(a, b)] (composition), in a basis of cohomology classes. m_2 is
    a chain map for m_1 and associative on cohomology (NRSSZ Section 3.3), and -y^+ is its unit (Prop. 3.28)."""
    p = dga.coeff_mod
    h0 = cohomology(dga, m1_columns(dga, e, e), 0)
    coefficients = m2_coefficients(dga, e, e, e)
    products = tuple(
        tuple({k: c for k, c in enumerate(h0.coordinates(m2(dga, coefficients, a, b), p)) if c}
              for b in h0.representatives)
        for a in h0.representatives)
    identity = {k: c for k, c in enumerate(h0.coordinates(unit(dga), p)) if c}
    return FiniteAlgebra(products, identity, p)


def automorphism_count(dga: BasePointedDGA, e: Augmentation) -> int:
    """|Aut e|, the number of units of H^0 Hom_+(e, e) (Ng-Rutherford-Shende-Sivek, arXiv:1511.06724, Section 1)."""
    return endomorphism_algebra(dga, e).count_units()


def are_isomorphic(dga: BasePointedDGA, e_1: Augmentation, e_2: Augmentation) -> bool:
    """Whether e_1 and e_2 are isomorphic in H^0 Aug_+: some class f in H^0 Hom_+(e_1, e_2) has a g in
    H^0 Hom_+(e_2, e_1) with g f = 1 and f g = 1, found by listing the classes f.
    For a knot with one base point this is DGA homotopy (NRSSZ v3, Proposition 5.19), which algebra/homotopy.py decides
    by linear algebra; this is the check against it. Raises TooManyElements above MAX_ENUMERATION classes."""
    p = dga.coeff_mod
    forward = cohomology(dga, m1_columns(dga, e_1, e_2), 0)
    backward = cohomology(dga, m1_columns(dga, e_2, e_1), 0)
    if len(forward.representatives) != len(backward.representatives):
        return False
    if p ** len(forward.representatives) > MAX_ENUMERATION:
        raise TooManyElements(f"are_isomorphic lists {p}^{len(forward.representatives)} classes, more than "
                         f"{MAX_ENUMERATION}")
    end_1 = cohomology(dga, m1_columns(dga, e_1, e_1), 0)
    end_2 = cohomology(dga, m1_columns(dga, e_2, e_2), 0)
    back_then_forth = m2_coefficients(dga, e_1, e_2, e_1)    # g f in Hom_+(e_1, e_1)
    forth_then_back = m2_coefficients(dga, e_2, e_1, e_2)    # f g in Hom_+(e_2, e_2)
    unit_1, unit_2 = end_1.coordinates(unit(dga), p), end_2.coordinates(unit(dga), p)
    for values in itertools.product(range(p), repeat=len(forward.representatives)):
        f: Vector = {}
        for value, representative in zip(values, forward.representatives, strict=True):
            for b, c in representative.items():
                _add(f, b, value * c, p)
        left = [end_1.coordinates(m2(dga, back_then_forth, g, f), p) for g in backward.representatives]
        right = [end_2.coordinates(m2(dga, forth_then_back, f, g), p) for g in backward.representatives]
        if _solvable(left, unit_1, p) and _solvable(right, unit_2, p):
            return True
    return False


def _solvable(columns: list[list[int]], target: list[int], p: int) -> bool:
    """Whether target is a combination of the columns (all as coordinate lists)."""
    return _express([{i: c for i, c in enumerate(col) if c} for col in columns],
                    {i: c for i, c in enumerate(target) if c}, p) is not None
