"""The linearized differential over Z of a Legendrian knot in R^3 with rotation number 0, for all integer augmentations
at once.

The ring. A = Z[x_i : |i| = 0] / (p_y : |y| = 1) has one commuting variable x_i for each chord i of degree 0. Here p_y
is d(y) with its constant term, with t = -1, and without the words that contain a chord of nonzero degree. The ring maps
from A to Z are exactly the integer augmentations (LN, Section 2.1).

The matrices. M_k is the matrix over A of the linearized differential C_(k+1) -> C_k. It has a row for each chord y of
degree k + 1 and a column for each chord w of degree k. The values of an augmentation, put into M_k, give the matrix of
its linearized differential (LN, Section 2.1).

Chords are numbered from 0, by their position in dga.gradings, and the variables from 0, by the position of the chord
among those of degree 0.

Source:

- LN: R. Lipshitz and L. Ng, "Torsion in linearized contact homology for Legendrian knots", arXiv:2308.13482v2.
"""
from __future__ import annotations

from typing import TYPE_CHECKING

from .integer_groebner import Monomials, Polynomial, add_multiple
from .integral import _augmentation_equations

if TYPE_CHECKING:
    from .dga import DGA

PolynomialMatrix = dict[int, dict[int, Polynomial]]    # {row: {column: nonzero entry}}


# ---- the ring and the matrices ----

def degree_zero_variables(dga: DGA) -> dict[int, int]:
    """{chord of degree 0: number of its variable}."""
    chords = [i for i, degree in enumerate(dga.gradings.values()) if degree == 0]
    return {chord: variable for variable, chord in enumerate(chords)}


def ring_equations(dga: DGA) -> list[Polynomial]:
    """The different nonzero p_y for the chords y of degree 1, with their constant terms. The monomials are those of
    Monomials(number of chords of degree 0)."""
    variables = degree_zero_variables(dga)
    monomials = Monomials(len(variables))
    return [{monomials.product_of(variables[x] for x in letters): c for letters, c in equation.terms}
            for equation in _augmentation_equations(dga)]


def differential_matrix(dga: DGA, k: int) -> PolynomialMatrix:
    """The matrix M_k, with a row, which can be empty, for each chord of degree k + 1. The monomials are those of
    ring_equations.

    For a word c * w_1 ... w_m of d(y) and each position i where w_i has degree k and all other letters have degree 0,
    the entry (y, w_i) gets the term c * (product of the other letters)."""
    variables = degree_zero_variables(dga)
    monomials = Monomials(len(variables))
    gradings, words = dga.indexed_differential_words()
    matrix: PolynomialMatrix = {y: {} for y, degree in gradings.items() if degree == k + 1}
    for y, row in matrix.items():
        for coefficient, word in words[y]:
            for i, w in enumerate(word):
                others = word[:i] + word[i + 1:]
                if gradings[w] == k and all(gradings[x] == 0 for x in others):
                    monomial = monomials.product_of(variables[x] for x in others)
                    add_multiple(row.setdefault(w, {}), {monomial: coefficient})
        matrix[y] = {w: entry for w, entry in row.items() if entry}
    return matrix
