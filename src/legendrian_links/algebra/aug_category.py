"""The augmentation category Aug_+ of a Legendrian knot or link in R^3 with one base point on each component: the
morphism complexes Hom_+(e_1, e_2) with their differential m_1, composition m_2 and higher operations m_k, the
endomorphism algebras H^0 Hom_+(e, e), their unit groups Aut e, isomorphism of augmentations, the sizes of the
isomorphism classes, and the dimensions and products of H^* Hom_+ in every degree.

Everything follows Ng-Rutherford-Shende-Sivek-Zaslow, Augmentations are sheaves (NRSSZ, arXiv:1502.04939v3), Proposition
4.14, which describes the m-copies of a link directly from its Chekanov-Eliashberg DGA A, and Definitions 3.16 and 4.3,
which make Aug_+ from them. Proposition 4.26 is the case of a knot with a single base point. The DGA is semi-free (NRSSZ
Definition 3.1): generators a_1, ..., a_r (the Reeb chords) and t_j^{+-1} of degree 0 with d t_j = 0, one for each
component j, where the t_j commute with nothing, so each word of a differential has its t letters in place.
BasePointedDGA holds it. A chord a goes from the component c(a) of its lower end up to the component r(a) of its upper
end, and the words of d a are composable from r(a) to c(a) (NRSSZ Definition 3.5).

The m-copy DGA A^m has generators a_k^{ij} (1 <= i, j <= m) of degree |a_k|, x_j^{ik} of degree 0 and y_j^{ik} of degree
-1 (i < k), and (t_j^i)^{+-1}. With the m x m matrices A_k = (a_k^{ij}), the unipotent upper triangular X_j and the
strictly upper triangular Y_j, Delta_j = Diag(t_j^1, ..., t_j^m) and the algebra map Phi(a_k) = A_k,
Phi(t_j) = Delta_j X_j, its differential is

    d A_k = Phi(d a_k) + Y_{r(a_k)} A_k - (-1)^|a_k| A_k Y_{c(a_k)},
    d X_j = Delta_j^-1 Y_j Delta_j X_j - X_j Y_j,    d Y_j = Y_j^2.

For a knot there is one X, Y and Delta.

Hom_+(e_1, e_2) has the basis a_k^+ (degree |a_k| + 1), x_j^+ (degree 1) and y_j^+ (degree 0), dual to the generators
a_k^{12}, x_j^{12}, y_j^{12} of A^2. For augmentations e_1, ..., e_{k+1} of A, the diagonal augmentation e of A^{k+1} is
e_i(a) on a^{ii}, e_i(t_j) on t_j^i and 0 on every other generator; d_e = phi_e d phi_e^-1 with phi_e(a) = a + e(a), and

    m_k(alpha_k, ..., alpha_1) = (-1)^sigma sum_a a^+ Coeff_{alpha_1^{12} ... alpha_k^{k,k+1}}(d_e a^{1,k+1}),
    sigma = k(k-1)/2 + sum_{p<q} |alpha_p^+||alpha_q^+| + |alpha_{k-1}^+| + |alpha_{k-3}^+| + ...

with a over the chords a_k, the x_j and the y_j, alpha_1 in Hom_+(e_1, e_2) and alpha_k in Hom_+(e_k, e_{k+1}). The unit
of Hom_+(e, e) is -sum_j y_j^+ (NRSSZ Proposition 3.28). The operations satisfy the A-infinity relations (NRSSZ (2.1)).

m1_columns and m2_coefficients list all coefficients of m_1 and m_2, which is all that H^0 Hom_+(e, e) needs.
Isomorphism of objects and |Aut e| need only m_1, unless grading_mod is 1: a closed element of degree 0 is an
isomorphism exactly when its coefficient on every y_j^+ is nonzero (Ng-Rutherford-Shende-Sivek, arXiv:1511.06724v1,
Proposition 7 and Corollary 8; see isomorphism and automorphism_count), and isomorphism_class_size is their Corollary
11. m_k evaluates the operation on given vectors, for any k >= 1, without a table of coefficients or the (k + 1)-copy.

hom_dimension_table and composition give the dimensions of H^* Hom_+ and the products that m_2 induces on it.
DimensionProfile, RankProfile and product_profile keep only what does not depend on bases or on the order of a list of
augmentations, for comparing knots (aug_invariants.py).

Expanding these formulas gives the coefficients below (e_i also on the t letters, as e_i(t_j)^{+-1}). The (i, k) entry,
i < k, of the matrix of a letter is a^{ik} for a chord a, t_j^i x_j^{ik} for t_j, and -x_j^{ik} (t_j^k)^-1 for t_j^-1
when k = i + 1 (_off_diagonal_entry); the (1, 3) entry of the matrix of t_j^-1 also has the term
x_j^{12} x_j^{23} (t_j^3)^-1.

- m_1(b^+) = sum_a Coeff_b(d_e a^{12}) a^+. A term c w_1 ... w_n of d a contributes, for each letter w_p, its (1, 2)
  entry times c e_1(w_1 ... w_{p-1}) e_2(w_{p+1} ... w_n). The chord part is the bilinearized differential with e_1 on
  the left and e_2 on the right; t_j letters give x_j^{12}. From Y_{r(a)} A - (-1)^|a| A Y_{c(a)}, Coeff_{y_j}(d_e
  a^{12}) is e_2(a) if j = r(a), minus e_1(a) if j = c(a) (e_i vanish outside degree 0); from d X_j,
  Coeff_{y_j}(d_e x_j^{12}) = e_1(t_j)^-1 e_2(t_j) - 1.
- m_2: Coeff_{b_1 b_2}(d_e a^{13}) with b_1 from the (1, 2) entry of a letter w_p and b_2 from the (2, 3) entry of a
  later letter w_q, times c e_1(w_1 ... w_{p-1}) e_2(w_{p+1} ... w_{q-1}) e_3(w_{q+1} ... w_n); plus x_j^{12} x_j^{23}
  from each t_j^-1 letter; plus y_{r(a)}^{12} a^{23} (coefficient 1) and a^{12} y_{c(a)}^{23} (coefficient -(-1)^|a|);
  plus, from d x_j^{13} = (t_j^1)^-1 y_j^{12} t_j^2 x_j^{23} - x_j^{12} y_j^{23} + ..., the coefficients
  e_1(t_j)^-1 e_2(t_j) of y_j x_j and -1 of x_j y_j; plus y_j^{12} y_j^{23} in d y_j^{13} = (Y_j^2)^{13}.
- m_k: a word w_1 ... w_n of d a is read from left to right, with the number i of inputs used so far. A letter either
  uses no input, with the factor e_{i+1}(w), or uses alpha_{i+1} by its (i + 1, i + 2) entry; t_j^-1 can also use s >= 1
  inputs at once, by the term (-1)^s x_j^{i+1,i+2} ... x_j^{i+s,i+s+1} (t_j^{i+s+1})^-1 of its (i + 1, i + s + 1) entry
  (_letter_steps). All k inputs must be used at the end. The words from the Y_j have at most two letters, so they only
  enter m_1 and m_2: for k >= 3, m_k is a combination of the a^+ and is 0 when an input is a y_j^+.
"""
from __future__ import annotations

import itertools
import math
from collections import Counter
from collections.abc import Iterable, Iterator, Sequence
from dataclasses import dataclass
from functools import cached_property
from typing import TYPE_CHECKING, Any, NamedTuple

from ..surgery.sparse_rank import SparseMatrix, rank_mod_p, reduce_with_chains
from .homotopy import solve_mod_p

if TYPE_CHECKING:
    from sympy.core.symbol import Symbol

    from .dga import DGA

T = -1      # the letter t = t_0 in a word of a BasePointedDGA
T_INV = -2  # the letter t^-1 = t_0^-1

# Isomorphisms are found by listing the values of closed elements on the y_j^+. With grading_mod 1 they, and the units
# of a non-commutative H^0 Hom_+(e, e), are found by listing classes. Each list has at most this many elements
MAX_ENUMERATION = 2 ** 16


class TooManyElements(ValueError):
    """Raised when a count or a search would list more than MAX_ENUMERATION elements, and by
    aug_invariants.distinguishing_value when a knot has more classes than its max_classes."""

Word = tuple[int, ...]
Vector = dict[int, int]     # {basis index: nonzero coefficient mod p}


def t_letter(component: int) -> int:
    """The letter t_j of the base point of component j in a word of a BasePointedDGA: -(2j + 1), so T for j = 0."""
    return -(2 * component + 1)


def t_inverse_letter(component: int) -> int:
    """The letter t_j^-1 of the base point of component j in a word of a BasePointedDGA: -(2j + 2), so T_INV for
    j = 0."""
    return -(2 * component + 2)


def _base_point(letter: int) -> tuple[int, int]:
    """(j, 1) for the letter t_j and (j, -1) for t_j^-1 (a negative letter)."""
    component, inverse = divmod(-letter - 1, 2)
    return component, -1 if inverse else 1


class Augmentation(NamedTuple):
    """An augmentation of a BasePointedDGA: its values on the generators, in order, and its values on the t_j (units),
    one for each component j. Build it with BasePointedDGA.augmentation_from_values (or augmentation_from_dga), which
    checks it."""
    values: tuple[int, ...]
    units: tuple[int, ...]

    @property
    def t(self) -> int:
        """The value on t, for a knot. A link has one value for each component (units), so this raises ValueError."""
        if len(self.units) != 1:
            raise ValueError(f"This augmentation has {len(self.units)} values on the t_j, one per component: use units")
        return self.units[0]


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
    """A semi-free DGA over Z/p of a Legendrian link with one base point on each component (NRSSZ arXiv:1502.04939v3,
    Definition 3.1): generators 0, ..., r - 1 with gradings, and the letters t_j and t_j^-1 (t_letter,
    t_inverse_letter) of degree 0 kept in place in each word, for the components j = 0, ..., n_components - 1. The t_j
    commute with nothing. For a knot the letters are T = t and T_INV = t^-1. differentials[g] lists the terms
    (coefficient, word) of d(g); a word is a tuple of letters, and the empty word is the constant 1. Gradings are
    reduced mod grading_mod (0 for Z gradings).

    upper_components[g] = r(g) and lower_components[g] = c(g) are the components of the upper and lower ends of the
    chord g, the link grading of NRSSZ Definition 3.5, with r(t_j) = c(t_j) = j. Every word w_1 ... w_n of d(g) must be
    composable: r(w_1) = r(g), c(w_i) = r(w_{i+1}) and c(w_n) = c(g), so a constant term needs r(g) = c(g). For a knot
    both can be left out, and are then all 0."""
    gradings: tuple[int, ...]
    differentials: tuple[tuple[tuple[int, Word], ...], ...]
    coeff_mod: int
    grading_mod: int = 0
    upper_components: tuple[int, ...] = ()
    lower_components: tuple[int, ...] = ()
    n_components: int = 1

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
        if not letters <= set(range(-2 * self.n_components, len(self.gradings))):
            raise ValueError(f"Words may only hold generators 0..{len(self.gradings) - 1} and the letters t_j, t_j^-1 "
                             f"of {self.n_components} component(s), T and T_INV for a knot")
        self._check_link_grading()

    def _check_link_grading(self) -> None:
        """Fill in the components of the chords of a knot, and check that they and the words are as the class docstring
        says."""
        if self.n_components < 1:
            raise ValueError(f"A link has at least one component, not {self.n_components}")
        if self.n_components == 1 and not self.upper_components and not self.lower_components:
            object.__setattr__(self, 'upper_components', (0,) * self.n_generators)
            object.__setattr__(self, 'lower_components', (0,) * self.n_generators)
        ends = self.upper_components + self.lower_components
        if not len(self.upper_components) == len(self.lower_components) == self.n_generators or any(
                not 0 <= j < self.n_components for j in ends):
            raise ValueError("upper_components and lower_components need one component, from 0 to n_components - 1, "
                             "per generator")
        for g, terms in enumerate(self.differentials):
            for _, word in terms:
                if not self._is_composable(g, word):
                    raise ValueError(f"The word {word} of d({g}) is not composable from component "
                                     f"{self.upper_components[g]} to component {self.lower_components[g]}")

    def _is_composable(self, g: int, word: Word) -> bool:
        """Whether a word is composable from r(g) to c(g)."""
        component = self.upper_components[g]
        for letter in word:
            upper, lower = self.letter_components(letter)
            if upper != component:
                return False
            component = lower
        return component == self.lower_components[g]

    def letter_components(self, letter: int) -> tuple[int, int]:
        """(r(w), c(w)) for a letter w of a word: the components of the upper and lower ends of a chord, and (j, j) for
        t_j and t_j^-1."""
        if letter < 0:
            component, _ = _base_point(letter)
            return component, component
        return self.upper_components[letter], self.lower_components[letter]

    @property
    def n_generators(self) -> int:
        """The number r of generators a_k (Reeb chords)."""
        return len(self.gradings)

    @property
    def hom_dimension(self) -> int:
        """The number of basis elements of Hom_+: the chords a_k^+ are 0, ..., r - 1, then x_0^+, ..., x_{l-1}^+ and
        y_0^+, ..., y_{l-1}^+ for the l components."""
        return self.n_generators + 2 * self.n_components

    def x_index(self, component: int) -> int:
        """The index of x_j^+ in the basis of Hom_+, for the component j."""
        return self.n_generators + self._checked_component(component)

    def y_index(self, component: int) -> int:
        """The index of y_j^+ in the basis of Hom_+, for the component j."""
        return self.n_generators + self.n_components + self._checked_component(component)

    def _checked_component(self, component: int) -> int:
        """The component, or ValueError if there is none with this number."""
        if not 0 <= component < self.n_components:
            raise ValueError(f"There is no component {component}: they are 0..{self.n_components - 1}")
        return component

    @property
    def x(self) -> int:
        """The index of x^+ in the basis of Hom_+, for a knot (x_index for a link)."""
        self._require_knot('x')
        return self.x_index(0)

    @property
    def y(self) -> int:
        """The index of y^+ in the basis of Hom_+, for a knot (y_index for a link)."""
        self._require_knot('y')
        return self.y_index(0)

    def _require_knot(self, name: str) -> None:
        """Raise ValueError for a link, which has one x_j^+ and one y_j^+ for each component."""
        if self.n_components != 1:
            raise ValueError(f"{name} is for a knot; this link has {self.n_components} components: use "
                             f"{name}_index(component)")

    def reduce_degree(self, degree: int) -> int:
        """A degree reduced mod grading_mod."""
        return degree % self.grading_mod if self.grading_mod else degree

    def letter_degree(self, letter: int) -> int:
        """The degree of a letter of a word; t_j and t_j^-1 have degree 0."""
        return 0 if letter < 0 else self.gradings[letter]

    def hom_degree(self, b: int) -> int:
        """The degree of the basis element b of Hom_+: |a_k^+| = |a_k| + 1, |x_j^+| = 1, |y_j^+| = 0 (NRSSZ
        Definition 3.16 with Proposition 4.14)."""
        r = self.n_generators
        degree = self.gradings[b] + 1 if b < r else 1 if b < r + self.n_components else 0
        return self.reduce_degree(degree)

    def hom_basis(self, degree: int) -> list[int]:
        """The basis elements of Hom_+ of this degree (mod grading_mod)."""
        return [b for b in range(self.hom_dimension) if self.hom_degree(b) == self.reduce_degree(degree)]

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
        """The t_j^-1 letters of terms whose other letters all have degree 0: the (1, 3) entry of Phi(t_j^-1) =
        X_j^-1 Delta_j^-1 has the term x_j^{12} x_j^{23} (t_j^3)^-1, so each contributes to m_2(x_j^+, x_j^+)."""
        return tuple(slot for slot in self.linear_slots if slot.letter < 0 and _base_point(slot.letter)[1] == -1)

    def augmentation_from_values(self, values: Sequence[int], t: int | Sequence[int]) -> Augmentation:
        """An Augmentation from its values on the generators and on the t_j, reduced mod p: t is one unit for a knot, or
        a sequence with one unit for each component. Raises ValueError unless it is graded (zero outside degree 0), the
        t_j go to units and e(d a) = 0 for every generator a."""
        p = self.coeff_mod
        units = tuple(t) if isinstance(t, Sequence) else (t,)
        aug = Augmentation(tuple(v % p for v in values), tuple(u % p for u in units))
        if len(values) != self.n_generators or len(units) != self.n_components or not all(aug.units):
            raise ValueError(f"An augmentation needs one value per generator and a unit value on t_j for each of the "
                             f"{self.n_components} component(s)")
        if any(v and self.gradings[g] != 0 for g, v in enumerate(aug.values)):
            raise ValueError("An augmentation vanishes outside degree 0")
        if any(sum(c * _word_value(aug, word, p) for c, word in terms) % p for terms in self.differentials):
            raise ValueError(f"{values} with t = {t} is not an augmentation: e(d a) != 0 for some generator a")
        return aug


def augmentation_from_dga(base: BasePointedDGA, dga: DGA, aug: dict[Symbol, Any]) -> Augmentation:
    """The Augmentation of base for an augmentation of dga, the same DGA with the t_j commuting coefficients (as
    PlatDiagram.lch_dga and lch_base_pointed_dga): its values in the order of dga.gradings, and its units from
    dga.coefficient_subs, which lists the t_j in the order of the components."""
    if len(dga.coefficient_subs) != base.n_components:
        raise ValueError(f"The DGA of a link with one base point on each component has one coefficient t_j for each: "
                         f"{base.n_components}, not {len(dga.coefficient_subs)}")
    return base.augmentation_from_values(dga.augmentation_values(aug), tuple(dga.coefficient_subs.values()))


def _letter_value(aug: Augmentation, letter: int, p: int) -> int:
    """The value of an augmentation on a letter: e(a), e(t_j) or e(t_j)^-1."""
    if letter >= 0:
        return aug.values[letter]
    component, exponent = _base_point(letter)
    return pow(aug.units[component], exponent, p)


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
    left = e_i and right = e_{i+1}: a^{i,i+1} for a chord a, t_j^i x_j^{i,i+1} for t_j and -x_j^{i,i+1} (t_j^{i+1})^-1
    for t_j^-1 (Phi(t_j) = Delta_j X_j, NRSSZ Prop. 4.14)."""
    if letter >= 0:
        return letter, 1
    p = dga.coeff_mod
    component, exponent = _base_point(letter)
    factor = left.units[component] if exponent == 1 else -pow(right.units[component], -1, p) % p
    return dga.x_index(component), factor


def _add(vector: Vector, index: int, value: int, p: int) -> None:
    """vector[index] += value mod p, keeping only nonzero entries."""
    new = (vector.get(index, 0) + value) % p
    if new:
        vector[index] = new
    else:
        vector.pop(index, None)


def _linear_y_part(
    dga: BasePointedDGA, e_1: Augmentation, e_2: Augmentation
) -> Iterator[tuple[tuple[int], int, int]]:
    """((b,), g, c) for the terms c b^{12} of d_e g^{12} that come from the matrices Y_j (NRSSZ Prop. 4.14), where b is
    a y_j. The same (b,) and g can occur twice, and c can be 0 mod p."""
    p = dga.coeff_mod
    for a in range(dga.n_generators):
        # Y_{r(a)} A - (-1)^|a| A Y_{c(a)} gives y_{r(a)}^{12} a^{22} - (-1)^|a| a^{11} y_{c(a)}^{12}
        upper, lower = dga.letter_components(a)
        yield (dga.y_index(upper),), a, e_2.values[a]
        yield (dga.y_index(lower),), a, -(-1) ** (dga.gradings[a] % 2) * e_1.values[a]
    for j in range(dga.n_components):
        # d x_j^{12} = (t_j^1)^-1 y_j^{12} t_j^2 - y_j^{12}
        yield (dga.y_index(j),), dga.x_index(j), pow(e_1.units[j], -1, p) * e_2.units[j] - 1


def _quadratic_y_part(
    dga: BasePointedDGA, e_1: Augmentation, e_2: Augmentation
) -> Iterator[tuple[tuple[int, int], int, int]]:
    """((b_1, b_2), g, c) for the terms c b_1^{12} b_2^{23} of d_e g^{13} that come from the matrices Y_j (NRSSZ Prop.
    4.14), where b_1 or b_2 is a y_j. They do not depend on e_3."""
    for a in range(dga.n_generators):
        # Y_{r(a)} A - (-1)^|a| A Y_{c(a)} gives y_{r(a)}^{12} a^{23} - (-1)^|a| a^{12} y_{c(a)}^{23}
        upper, lower = dga.letter_components(a)
        yield (dga.y_index(upper), a), a, 1
        yield (a, dga.y_index(lower)), a, -(-1) ** (dga.gradings[a] % 2)
    for j in range(dga.n_components):
        # d x_j^{13} = (t_j^1)^-1 y_j^{12} t_j^2 x_j^{23} - x_j^{12} y_j^{23} + (terms with x_j^{13}, y_j^{13});
        # d y_j^{13} = y_j^{12} y_j^{23}
        x, y = dga.x_index(j), dga.y_index(j)
        yield (y, x), x, pow(e_1.units[j], -1, dga.coeff_mod) * e_2.units[j]
        yield (x, y), x, -1
        yield (y, y), y, 1


def m1_columns(dga: BasePointedDGA, e_1: Augmentation, e_2: Augmentation) -> dict[int, Vector]:
    """The differential m_1 of Hom_+(e_1, e_2) as {b: m_1(b^+)}, with m_1(b^+) = sum_a Coeff_b(d_e a^{12}) a^+ (NRSSZ
    Definition 3.16 with k = 1, sigma = 0, on the 2-copy of Prop. 4.14). The coefficients are in the module docstring.
    Zero columns are left out."""
    p = dga.coeff_mod
    columns: dict[int, Vector] = {}
    for a, letter, c, before, after in dga.linear_slots:
        b, factor = _off_diagonal_entry(dga, letter, e_1, e_2)
        value = c * factor * _word_value(e_1, before, p) * _word_value(e_2, after, p)
        _add(columns.setdefault(b, {}), a, value, p)
    for (b,), g, value in _linear_y_part(dga, e_1, e_2):
        _add(columns.setdefault(b, {}), g, value, p)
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
    for a, letter, c, before, after in dga.t_inverse_slots:
        # the term x_j^{12} x_j^{23} (t_j^3)^-1 of the (1, 3) entry of Phi(t_j^-1) = X_j^-1 Delta_j^-1
        x = dga.x_index(_base_point(letter)[0])
        value = c * _word_value(e_1, before, p) * _letter_value(e_3, letter, p) * _word_value(e_3, after, p)
        _add(coefficients.setdefault((x, x), {}), a, value, p)
    for pair, g, value in _quadratic_y_part(dga, e_1, e_2):
        _add(coefficients.setdefault(pair, {}), g, value, p)
    return {key: vector for key, vector in coefficients.items() if vector}


def m2(
    dga: BasePointedDGA, coefficients: dict[tuple[int, int], Vector], alpha_2: Vector, alpha_1: Vector
) -> Vector:
    """m_2(alpha_2, alpha_1) in Hom_+(e_1, e_3) for alpha_1 in Hom_+(e_1, e_2) and alpha_2 in Hom_+(e_2, e_3), from
    m2_coefficients(dga, e_1, e_2, e_3): the sum over basis elements b_1 of alpha_1 and b_2 of alpha_2 of
    (-1)^sigma Coeff_{b_1 b_2}(d_e a^{13}) a^+ with sigma = 1 + |b_1^+||b_2^+| + |b_1^+| (NRSSZ Definition 3.16,
    k = 2)."""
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


def _use_input(dga: BasePointedDGA, k: int, used: int, parity: int, b: int) -> tuple[int, int]:
    """The sign from using the input alpha_{used+1} of m_k on the basis element b, and the new parity. parity is that of
    |alpha_1| + ... + |alpha_used|. Over all k inputs these signs give (-1)^(sigma - k(k-1)/2), with sigma as in m_k:
    |b| times the earlier degrees gives sum_{p<q} |alpha_p||alpha_q|, and |b| counts once more for alpha_{k-1},
    alpha_{k-3}, ..."""
    degree = dga.hom_degree(b)
    return (-1) ** (degree * (parity + k - used - 1) % 2), (parity + degree) % 2


def _letter_steps(
    dga: BasePointedDGA, values: Sequence[Vector], inputs: Sequence[Vector], letter: int, used: int, parity: int
) -> Iterator[tuple[int, int, int]]:
    """(new_used, new_parity, factor) for each way to read a letter of a word of d a in the state (used, parity) of
    _word_coefficient. The factor is the entry (used + 1, new_used + 1) of Phi(letter), with values[i] = e_{i+1} on the
    diagonal generators and the inputs, with their signs, on the ones above the diagonal:

    - the diagonal entry e_{used+1}(letter), which uses no input;
    - a^{i,i+1} for a chord a and t_j^i x_j^{i,i+1} for t_j, i = used + 1, which use one input;
    - (-1)^s x_j^{i,i+1} ... x_j^{i+s-1,i+s} (t_j^{i+s})^-1 for t_j^-1, i = used + 1, which uses s >= 1 inputs
      (Phi(t_j^-1) = X_j^-1 Delta_j^-1)."""
    k = len(inputs)
    yield used, parity, values[used][letter]
    if letter >= 0:
        if used < k:
            sign, parity = _use_input(dga, k, used, parity, letter)
            yield used + 1, parity, sign * inputs[used].get(letter, 0)
        return
    component, exponent = _base_point(letter)
    x = dga.x_index(component)
    if exponent == 1:
        if used < k:
            sign, parity = _use_input(dga, k, used, parity, x)
            yield used + 1, parity, sign * values[used][letter] * inputs[used].get(x, 0)
        return
    product = 1
    for i in range(used, k):
        sign, parity = _use_input(dga, k, i, parity, x)
        product = -product * sign * inputs[i].get(x, 0) % dga.coeff_mod
        yield i + 1, parity, product * values[i + 1][letter]


def _word_coefficient(dga: BasePointedDGA, values: Sequence[Vector], inputs: Sequence[Vector], word: Word) -> int:
    """The contribution of a word of d a to the coefficient of a^+ in m_k, for inputs = (alpha_1, ..., alpha_k), without
    the coefficient of the word and the sign (-1)^(k(k-1)/2). values[i] is e_{i+1} on every letter.

    The word is read from left to right. The state (used, parity) means that alpha_1, ..., alpha_used have been used,
    and that |alpha_1| + ... + |alpha_used| has this parity. So the cost is linear in the length of the word."""
    p = dga.coeff_mod
    states = {(0, 0): 1}
    for letter in word:
        new: dict[tuple[int, int], int] = {}
        for (used, parity), value in states.items():
            for new_used, new_parity, factor in _letter_steps(dga, values, inputs, letter, used, parity):
                state = new_used, new_parity
                new[state] = (new.get(state, 0) + value * factor) % p
        states = {state: value for state, value in new.items() if value}
    return sum(value for (used, _), value in states.items() if used == len(inputs)) % p


def _tuple_coefficient(dga: BasePointedDGA, inputs: Sequence[Vector], basis: Sequence[int]) -> int:
    """The product of the coefficients of b_i^+ in alpha_i, for basis = (b_1, ..., b_k) and inputs = (alpha_1, ...,
    alpha_k), with the signs of _use_input."""
    coefficient, parity = 1, 0
    for i, b in enumerate(basis):
        sign, parity = _use_input(dga, len(inputs), i, parity, b)
        coefficient = coefficient * sign * inputs[i].get(b, 0) % dga.coeff_mod
    return coefficient


def _checked_vector(dga: BasePointedDGA, vector: Vector) -> Vector:
    """The vector with its coefficients reduced mod p, or ValueError if an index is not one of the basis of Hom_+."""
    for b in vector:
        if not 0 <= b < dga.hom_dimension:
            raise ValueError(f"There is no basis element {b} of Hom_+: they are 0..{dga.hom_dimension - 1}")
    return {b: c % dga.coeff_mod for b, c in vector.items() if c % dga.coeff_mod}


def m_k(dga: BasePointedDGA, augmentations: Sequence[Augmentation], alphas: Sequence[Vector]) -> Vector:
    """m_k(alpha_k, ..., alpha_1) in Hom_+(e_1, e_{k+1}), of degree 2 - k, for any k >= 1: augmentations =
    (e_1, ..., e_{k+1}) and alphas = (alpha_k, ..., alpha_1) with alpha_i in Hom_+(e_i, e_{i+1}), in the paper's order
    and that of m2. It is

        (-1)^sigma sum_g g^+ Coeff_{alpha_1^{12} ... alpha_k^{k,k+1}}(d_e g^{1,k+1}),
        sigma = k(k-1)/2 + sum_{p<q} |alpha_p||alpha_q| + |alpha_{k-1}| + |alpha_{k-3}| + ...

    on homogeneous inputs, with their degrees in Hom_+ (NRSSZ arXiv:1502.04939v3, equation (3.1) and Definition 3.16, on
    the (k + 1)-copy of Prop. 4.14), and linear in each input, so an input may mix degrees. The terms from Phi(d a) are
    read off the words of d a (_word_coefficient). Those from the matrices Y_j have at most two letters, so they only
    enter m_1 and m_2.

    Raises ValueError for no inputs, for a number of augmentations other than k + 1 and for an index that is not in the
    basis of Hom_+."""
    k, p = len(alphas), dga.coeff_mod
    if k == 0:
        raise ValueError("m_k needs at least one input")
    if len(augmentations) != k + 1:
        raise ValueError(f"m_{k} needs {k + 1} augmentations, not {len(augmentations)}")
    inputs = [_checked_vector(dga, alpha) for alpha in reversed(alphas)]
    letters = range(-2 * dga.n_components, dga.n_generators)
    values = [{letter: _letter_value(e, letter, p) for letter in letters} for e in augmentations]
    overall_sign = (-1) ** (k * (k - 1) // 2 % 2)
    result: Vector = {}
    for a, terms in enumerate(dga.differentials):
        for c, word in terms:
            _add(result, a, overall_sign * c * _word_coefficient(dga, values, inputs, word), p)
    y_part: Iterable[tuple[tuple[int, ...], int, int]] = ()
    if k <= 2:
        y_part = (_linear_y_part if k == 1 else _quadratic_y_part)(dga, augmentations[0], augmentations[1])
    for basis, g, c in y_part:
        _add(result, g, overall_sign * c * _tuple_coefficient(dga, inputs, basis), p)
    return result


def unit(dga: BasePointedDGA) -> Vector:
    """The unit -sum_j y_j^+ of Hom_+(e, e), over the components j: -y^+ for a knot (NRSSZ Proposition 3.28)."""
    return {dga.y_index(j): dga.coeff_mod - 1 for j in range(dga.n_components)}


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
    size = dga.hom_dimension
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
    degrees = sorted({dga.hom_degree(b) for b in range(dga.hom_dimension)})
    size = dga.hom_dimension
    rank = {k: rank_mod_p(_sparse([columns.get(b, {}) for b in dga.hom_basis(k)], size), p) for k in degrees}
    dims = {k: len(dga.hom_basis(k)) - rank[k] - rank.get(dga.reduce_degree(k - 1), 0) for k in degrees}
    return {k: n for k, n in dims.items() if n}


def hom_dimension_table(dga: BasePointedDGA, augmentations: Sequence[Augmentation]) -> list[list[dict[int, int]]]:
    """The table whose entry [i][j] is cohomology_dimensions(dga, e_i, e_j), the dimensions of H^* Hom_+(e_i, e_j)."""
    return [[cohomology_dimensions(dga, e_1, e_2) for e_2 in augmentations] for e_1 in augmentations]


Dimensions = tuple[tuple[int, int], ...]    # the pairs (degree, dimension) of a cohomology, sorted, dimensions nonzero


class DimensionProfile(NamedTuple):
    """The dimensions of H^* Hom_+ for one augmentation e_i of a list: those of End(e_i), and the sorted multisets of
    those of its row, Hom_+(e_i, e_j), and of its column, Hom_+(e_j, e_i), over all j. It does not depend on the order
    of the list. For a Legendrian mirror over F_2 rows and columns swap, so they are kept apart."""
    end: Dimensions
    row: tuple[Dimensions, ...]
    column: tuple[Dimensions, ...]


def dimension_profiles(table: Sequence[Sequence[dict[int, int]]]) -> list[DimensionProfile]:
    """The DimensionProfile of each augmentation, in order, from hom_dimension_table."""
    entries: list[list[Dimensions]] = [[tuple(sorted(dimensions.items())) for dimensions in row] for row in table]
    return [DimensionProfile(row[i], tuple(sorted(row)), tuple(sorted(other[i] for other in entries)))
            for i, row in enumerate(entries)]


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
    a chain map for m_1 and associative on cohomology (NRSSZ Section 3.3), and -sum_j y_j^+ is its unit (Prop. 3.28)."""
    p = dga.coeff_mod
    h0 = cohomology(dga, m1_columns(dga, e, e), 0)
    coefficients = m2_coefficients(dga, e, e, e)
    products = tuple(
        tuple({k: c for k, c in enumerate(h0.coordinates(m2(dga, coefficients, a, b), p)) if c}
              for b in h0.representatives)
        for a in h0.representatives)
    identity = {k: c for k, c in enumerate(h0.coordinates(unit(dga), p)) if c}
    return FiniteAlgebra(products, identity, p)


RankCounts = tuple[tuple[int, int], ...]    # pairs (rank, number of elements), sorted


class RankProfile(NamedTuple):
    """Numbers of a Composition H^i Hom_+(e_2, e_3) x H^j Hom_+(e_1, e_2) -> H^{i+j} Hom_+(e_1, e_3) that do not depend
    on the bases, nor on the choice of e_1, e_2 and e_3 in their isomorphism classes."""
    dimensions: tuple[int, int, int]    # of H^i, H^j and H^{i+j}
    span: int                           # the dimension of the span of all products
    left: RankCounts                    # for each rank, how many b in H^i give a map a -> b a of this rank
    right: RankCounts                   # for each rank, how many a in H^j give a map b -> b a of this rank


def _rank_counts(matrices: Sequence[Sequence[Vector]], n_rows: int, p: int) -> RankCounts:
    """For each rank, how many of the p^n combinations of these n matrices, each a list of columns, have it. Nonzero
    multiples have the same rank, so only combinations whose first nonzero coefficient is 1 are listed."""
    n = len(matrices)
    counts = Counter({0: 1})    # the zero combination
    for first in range(n):
        for rest in itertools.product(range(p), repeat=n - first - 1):
            coefficients = {first: 1} | {first + 1 + k: c for k, c in enumerate(rest) if c}
            columns = [_apply(list(column), coefficients, p) for column in zip(*matrices, strict=True)]
            counts[rank_mod_p(_sparse(columns, n_rows), p)] += p - 1
    return tuple(sorted(counts.items()))


@dataclass(frozen=True)
class Composition:
    """The product H^i Hom_+(e_2, e_3) x H^j Hom_+(e_1, e_2) -> H^{i+j} Hom_+(e_1, e_3), (b, a) -> b a, by structure
    constants: products[k][l] is the product of basis classes k of H^i and l of H^j, as a vector in the basis of
    H^{i+j}. dimensions are those of H^i, H^j and H^{i+j}, and p is the characteristic."""
    products: tuple[tuple[Vector, ...], ...]
    dimensions: tuple[int, int, int]
    p: int

    def is_zero(self) -> bool:
        """Whether every product is 0."""
        return not any(product for row in self.products for product in row)

    def rank_profile(self) -> RankProfile:
        """The RankProfile, by listing the elements of H^i and of H^j. Raises TooManyElements when one of them has more
        than MAX_ENUMERATION."""
        n_left, n_right, n_target = self.dimensions
        for degree, n in (('i', n_left), ('j', n_right)):
            if self.p ** n > MAX_ENUMERATION:
                raise TooManyElements(f"The rank profile lists the {self.p}^{n} elements of H^{degree}, more than "
                                      f"{MAX_ENUMERATION}")
        by_right = [[row[k] for row in self.products] for k in range(n_right)]
        everything = [product for row in self.products for product in row]
        return RankProfile(self.dimensions, rank_mod_p(_sparse(everything, n_target), self.p),
                           _rank_counts(self.products, n_target, self.p), _rank_counts(by_right, n_target, self.p))


def composition(
    dga: BasePointedDGA, e_1: Augmentation, e_2: Augmentation, e_3: Augmentation, i: int, j: int
) -> Composition:
    """The product H^i Hom_+(e_2, e_3) x H^j Hom_+(e_1, e_2) -> H^{i+j} Hom_+(e_1, e_3) that m_2 induces, [b][a] =
    [m_2(b, a)], in the bases that cohomology returns (m_2 is a chain map for m_1, NRSSZ Section 3.3). The later
    morphism is the first factor, and i is its degree, as in m2 and endomorphism_algebra, which is the case e_1 = e_2 =
    e_3 and i = j = 0. Degrees are mod grading_mod."""
    p = dga.coeff_mod
    later = cohomology(dga, m1_columns(dga, e_2, e_3), i).representatives
    earlier = cohomology(dga, m1_columns(dga, e_1, e_2), j).representatives
    target = cohomology(dga, m1_columns(dga, e_1, e_3), i + j)
    coefficients = m2_coefficients(dga, e_1, e_2, e_3)
    products = tuple(
        tuple({k: c for k, c in enumerate(target.coordinates(m2(dga, coefficients, b, a), p)) if c} for a in earlier)
        for b in later)
    return Composition(products, (len(later), len(earlier), len(target.representatives)), p)


ProductProfile = tuple[tuple[tuple[int, int], RankProfile], ...]    # pairs ((i, j), RankProfile), sorted by (i, j)


def product_profile(dga: BasePointedDGA, e: Augmentation) -> ProductProfile:
    """The rank profiles of the products H^i x H^j -> H^{i+j} on End(e) = H^* Hom_+(e, e), as pairs ((i, j), profile)
    sorted by (i, j), for the degrees (mod grading_mod) where the product is not 0. Isomorphic augmentations have the
    same one. Raises TooManyElements as Composition.rank_profile does."""
    degrees = sorted(cohomology_dimensions(dga, e, e))
    products = (((i, j), composition(dga, e, e, e, i, j)) for i in degrees for j in degrees)
    return tuple((pair, product.rank_profile()) for pair, product in products if not product.is_zero())


def _y_part(dga: BasePointedDGA, vector: Vector) -> Vector:
    """The coordinates {j: d_j} of the y_j^+ in a vector of Hom_+, zeros left out."""
    first = dga.y_index(0)
    return {b - first: c for b, c in vector.items() if b >= first}


class _DegreeZero(NamedTuple):
    """The closed elements Z of degree 0 in Hom_+(e_1, e_2), for the test of isomorphism on their y_j^+ coordinates."""
    lifts: list[Vector]     # elements of Z whose y parts are a basis of W, the projection of Z to the y_j^+
    kernel_dimension: int   # dim Z - dim W
    coboundary_dimension: int


def _degree_zero(dga: BasePointedDGA, e_1: Augmentation, e_2: Augmentation) -> _DegreeZero:
    """_DegreeZero for Hom_+(e_1, e_2)."""
    h0 = cohomology(dga, m1_columns(dga, e_1, e_2), 0)
    cocycles = h0.representatives + h0.coboundaries
    leads, _ = reduce_with_chains(_sparse([_y_part(dga, v) for v in cocycles], dga.n_components), dga.coeff_mod)
    lifts = [v for v, lead in zip(cocycles, leads, strict=True) if lead is not None]
    return _DegreeZero(lifts, len(cocycles) - len(lifts), len(h0.coboundaries))


def _isomorphisms_mod_kernel(dga: BasePointedDGA, lifts: Sequence[Vector]) -> Iterator[tuple[int, ...]]:
    """The coefficients of every combination of the lifts whose y_j^+ coordinates are all nonzero, one for each such
    vector of W. Lists the p^(dim W) elements of W, and raises TooManyElements above MAX_ENUMERATION."""
    p = dga.coeff_mod
    if p ** len(lifts) > MAX_ENUMERATION:
        raise TooManyElements(f"The isomorphisms are found by listing the {p}^{len(lifts)} values that closed elements "
                              f"take on the y_j^+, more than {MAX_ENUMERATION}")
    parts = [_y_part(dga, v) for v in lifts]
    rows = [[part.get(j, 0) for part in parts] for j in range(dga.n_components)]
    for coefficients in itertools.product(range(p), repeat=len(lifts)):
        if all(sum(c * d for c, d in zip(coefficients, row, strict=True)) % p for row in rows):
            yield coefficients


def automorphism_count(dga: BasePointedDGA, e: Augmentation) -> int:
    """|Aut e|, the number of units of H^0 Hom_+(e, e) (Ng-Rutherford-Shende-Sivek, NRSS, arXiv:1511.06724v1, Section
    1). Unless grading_mod is 1, a closed element of degree 0 is a unit exactly when its coefficients on the y_j^+ are
    all nonzero (NRSS Proposition 7, see isomorphism). With N the number of such vectors in the projection W of the
    closed elements Z of degree 0, and B the coboundaries, which have no y_j^+ term, that gives

        |Aut e| = N p^(dim Z - dim W - dim B).

    With grading_mod 1 it comes from automorphism_count_from_algebra. Raises TooManyElements when W, or the list there,
    has more than MAX_ENUMERATION elements."""
    if dga.grading_mod == 1:
        return automorphism_count_from_algebra(dga, e)
    data = _degree_zero(dga, e, e)
    n_unit_vectors = sum(1 for _ in _isomorphisms_mod_kernel(dga, data.lifts))
    return n_unit_vectors * dga.coeff_mod ** (data.kernel_dimension - data.coboundary_dimension)


def automorphism_count_from_algebra(dga: BasePointedDGA, e: Augmentation) -> int:
    """|Aut e| from the products of H^0 Hom_+(e, e), for any grading_mod (the reference for automorphism_count). Raises
    TooManyElements for a non-commutative algebra with more than MAX_ENUMERATION elements."""
    return endomorphism_algebra(dga, e).count_units()


def isomorphism_class_size(dga: BasePointedDGA, e: Augmentation) -> int:
    """The number of augmentations isomorphic to e in Aug_+, e included, over every choice of units t_j (NRSS
    arXiv:1511.06724v1, Corollary 11):

        q^(dim Hom^0 - dim B^0 - l) (q - 1)^l / |Aut e|,

    with q = coeff_mod, l the number of components, Hom^0 the degree 0 part of the complex Hom_+(e, e) and B^0 its
    coboundaries. Raises ValueError unless grading_mod is 0, since the corollary is stated for Z gradings,
    ArithmeticError if the division is not exact, and TooManyElements as automorphism_count does."""
    if dga.grading_mod:
        raise ValueError(f"isomorphism_class_size needs Z gradings (grading_mod 0), not grading_mod {dga.grading_mod}: "
                         f"use isomorphism_classes, which lists the classes")
    q, n_components = dga.coeff_mod, dga.n_components
    exponent = len(dga.hom_basis(0)) - _degree_zero(dga, e, e).coboundary_dimension - n_components
    numerator, automorphisms = q ** exponent * (q - 1) ** n_components, automorphism_count(dga, e)
    size, remainder = divmod(numerator, automorphisms)
    if remainder:
        raise ArithmeticError(f"The size of an isomorphism class would be {numerator}/{automorphisms}, not an integer")
    return size


def isomorphism(dga: BasePointedDGA, e_1: Augmentation, e_2: Augmentation) -> Vector | None:
    """A closed element of degree 0 in Hom_+(e_1, e_2) whose class is an isomorphism e_1 -> e_2 in H^0 Aug_+, or None
    if there is none.

    When grading_mod is not 1, the elements of degree 0 are the sum_j d_j y_j^+ + sum_a k_a a^+, with a over the chords
    of degree -1. A closed one is an isomorphism exactly when every d_j is nonzero (NRSS arXiv:1511.06724v1, Proposition
    7 and Corollary 8), and the one returned is found by linear algebra from that. When grading_mod is 1 the x_j^+ have
    degree 0 too, so that criterion is not used: the element comes from isomorphism_by_enumeration, and nothing is
    claimed about its coefficients.

    Isomorphic augmentations have the same values on the t_j (proof of NRSS Proposition 7), so other pairs give None at
    once. Raises TooManyElements when more than MAX_ENUMERATION elements would be listed."""
    if e_1.units != e_2.units:
        return None
    if dga.grading_mod == 1:
        return isomorphism_by_enumeration(dga, e_1, e_2)
    lifts = _degree_zero(dga, e_1, e_2).lifts
    coefficients = next(_isomorphisms_mod_kernel(dga, lifts), None)
    return None if coefficients is None else _apply(lifts, dict(enumerate(coefficients)), dga.coeff_mod)


def are_isomorphic(dga: BasePointedDGA, e_1: Augmentation, e_2: Augmentation) -> bool:
    """Whether e_1 and e_2 are isomorphic in H^0 Aug_+ (see isomorphism). For a knot with one base point and Z gradings
    this is DGA homotopy (NRSSZ v3, Proposition 5.19), as in algebra/homotopy.py. For a link it is not: the Hopf link
    over F_3 has 4 isomorphism classes and 7 homotopy classes."""
    return isomorphism(dga, e_1, e_2) is not None


def isomorphism_by_enumeration(dga: BasePointedDGA, e_1: Augmentation, e_2: Augmentation) -> Vector | None:
    """isomorphism for any grading_mod, from the definition: a class f in H^0 Hom_+(e_1, e_2) with a g in
    H^0 Hom_+(e_2, e_1) such that g f = 1 and f g = 1, found by listing the classes f. Raises TooManyElements above
    MAX_ENUMERATION classes."""
    p = dga.coeff_mod
    forward = cohomology(dga, m1_columns(dga, e_1, e_2), 0)
    backward = cohomology(dga, m1_columns(dga, e_2, e_1), 0)
    if len(forward.representatives) != len(backward.representatives):
        return None
    if p ** len(forward.representatives) > MAX_ENUMERATION:
        raise TooManyElements(f"isomorphism_by_enumeration lists {p}^{len(forward.representatives)} classes, more than "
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
            return f
    return None


def isomorphism_classes(dga: BasePointedDGA, augmentations: Sequence[Augmentation]) -> list[list[int]]:
    """The isomorphism classes in H^0 Aug_+ of the given augmentations, as sorted lists of their indices, ordered by
    smallest index. A partial list gives the classes restricted to it. Raises ValueError for repeats and
    TooManyElements as isomorphism does.

    Each augmentation is tested against one member of each class found so far with the same values on the t_j and the
    same dimensions of H^* Hom_+(e, e), which isomorphic augmentations share."""
    if len(set(augmentations)) != len(augmentations):
        raise ValueError("The list of augmentations has repeats")
    candidates: dict[Any, list[list[int]]] = {}
    classes: list[list[int]] = []
    for i, e in enumerate(augmentations):
        invariant = e.units, tuple(sorted(cohomology_dimensions(dga, e, e).items()))
        similar = candidates.setdefault(invariant, [])
        for members in similar:
            if are_isomorphic(dga, augmentations[members[0]], e):
                members.append(i)
                break
        else:
            similar.append([i])
            classes.append(similar[-1])
    return classes


def _solvable(columns: list[list[int]], target: list[int], p: int) -> bool:
    """Whether target is a combination of the columns (all as coordinate lists)."""
    return _express([{i: c for i, c in enumerate(col) if c} for col in columns],
                    {i: c for i, c in enumerate(target) if c}, p) is not None
