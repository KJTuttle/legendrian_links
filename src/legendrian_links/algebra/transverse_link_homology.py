"""The relations of the degree 0 transverse homology of a braid whose closure is a link, and the number of its ring maps
to F_p.

A braid on n strands is a word of nonzero integers, k for sigma_k and -k for its inverse, read from left to right, as in
transverse_homology.py. transverse.py has the braids and transverse_links.py the functions for users.

The strands are numbered from the top at the left edge. The components of the closure are numbered from 0 by their first
strands: component 0 has the first strand, component 1 the first strand that is not in component 0, and so on. Below,
c(i) is the component of strand i, and w_c is the sum of the signs of the crossings of component c with itself.

Variables. This module uses the variables of EENS, with one lambda_c and one mu_c for each component. They are not those
of transverse_homology.py, which are Ng's: for a knot, lambda and mu there are -lambda and 1/mu here (Ng, Section 3.4;
Survey, p. 35). transverse_links.py goes from one to the other.

The action (EENS, p. 3). Each strand has a variable mt_i. With q = mt_k / mt_(k+1), phi of sigma_k is, for i other than
k and k + 1,

    a_k(k+1) -> -a_(k+1)k        a_(k+1)k -> -q a_k(k+1)
    a_(k+1)i -> a_ki             a_ki -> a_(k+1)i - a_(k+1)k a_ki
    a_i(k+1) -> a_ik             a_ik -> a_i(k+1) - a_ik a_k(k+1)      if i < k
                                 a_ik -> a_i(k+1) - q a_ik a_k(k+1)    if i > k + 1

mt_k and mt_(k+1) are exchanged, and everything else stays. So phi of its inverse is

    a_(k+1)k -> -a_k(k+1)        a_k(k+1) -> -q a_(k+1)k
    a_ki -> a_(k+1)i             a_(k+1)i -> a_ki - a_k(k+1) a_(k+1)i
    a_ik -> a_i(k+1)             a_i(k+1) -> a_ik - q a_i(k+1) a_(k+1)k    if i < k
                                 a_i(k+1) -> a_ik - a_i(k+1) a_(k+1)k      if i > k + 1

with the same exchange. phi of B1 B2 is phi_B1 after phi_B2, so phi_B is built letter by letter from the left: a letter
takes the images so far of the a_ij and of mt_k and mt_(k+1) in its formulas. At the start mt_i = mu_c(i). PhiL_B and
PhiR_B come from the action with one more strand, which has the number 0 (EENS, p. 4; for links it makes a difference
that it is not n + 1: Survey, p. 33):

    phi_B(a_i0) = sum_j (PhiL_B)_ij a_j0        phi_B(a_0j) = sum_i a_0i (PhiR_B)_ij

So the rows of PhiL_B change like the entries a_ki and a_(k+1)i, and the columns of PhiR_B like the entries a_ik and
a_i(k+1) with i < k.

The relations. Let A have the entries a_ij above the diagonal, 1 + mu_c(i) on it and mu_c(j) a_ij below it, and let AU
have U a_ij, U + mu_c(i) and mu_c(j) a_ij there (EENS, pp. 3 and 4, with V = 1). One strand of each component is chosen
as the leading one. La is diagonal, with the entry lambda_c mu_c^(w_c) at the leading strand of component c and 1 at the
other strands (Survey, p. 34). The degree 0 transverse homology is the algebra modulo the entries of

    -La^(-1) A La + PhiL_B A PhiR_B        and        A La + AU PhiR_B

(EENS, Theorem 1.3, with V = 1). La^(-1) times the second matrix, added to the first, gives (La^(-1) AU + PhiL_B A)
PhiR_B, and PhiR_B is invertible (EENS, p. 3). So the entries of the following matrices give the same algebra. These are
the relations used here:

    AU + La PhiL_B A        and        A La + AU PhiR_B

The hat version has U = 0 (EENS, p. 2).

The number. For nonzero values of all lambda_c and mu_c in F_p, a ring map to F_p with these values is a common zero of
the relations in F_p^(n(n-1)), and the relations are taken as commuting polynomials, as in transverse_homology.py. The
number of these maps is an invariant of the transverse link with numbered components (EENS, Theorem 1.1; Survey, p. 34).

Sources:

- EENS: T. Ekholm, J. Etnyre, L. Ng and M. Sullivan, "Filtrations on the knot contact homology of transverse knots",
  arXiv:1010.0450v2 (Math. Ann. 355 (2013), 1561-1591).
- Survey: L. Ng, "A topological introduction to knot contact homology", arXiv:1210.4803v2.
- Ng: L. Ng, "Combinatorial knot contact homology and transverse knots", arXiv:1010.0451v2.
"""
from __future__ import annotations

from collections.abc import Sequence

from .transverse_homology import (
    Action,
    Polynomial,
    PolynomialRing,
    StepLimitError,
    _identity,
    count_zeros,
    variable_number,
)

FIRST_ROTATION_STEPS = 1000    # the steps for each rotation of the word in the first round of best_rotation


# ---- the components ----

def labels_after(labels: Sequence[int], word: Sequence[int]) -> list[int]:
    """Labels of the strands from the top at the left edge, carried along the strands to the right edge."""
    moved = list(labels)
    for k in map(abs, word):
        moved[k - 1], moved[k] = moved[k], moved[k - 1]
    return moved


def strand_components(n: int, word: Sequence[int]) -> list[int]:
    """The component of each strand of a braid on n strands."""
    ends = labels_after(range(n), word)    # the closure joins the strand ends[i] to the strand i
    components: dict[int, int] = {}
    n_components = 0
    for first in range(n):
        if first in components:
            continue
        strand = first
        while strand not in components:
            components[strand] = n_components
            strand = ends[strand]
        n_components += 1
    return [components[strand] for strand in range(n)]


def crossing_signs(n: int, word: Sequence[int]) -> list[list[int]]:
    """The symmetric matrix of the sums of the signs of the crossings of two components, with the crossings of a
    component with itself on the diagonal."""
    labels = strand_components(n, word)
    n_components = max(labels) + 1
    signs = [[0] * n_components for _ in range(n_components)]
    for k in word:
        place, sign = abs(k), 1 if k > 0 else -1
        a, b = labels[place - 1], labels[place]
        signs[a][b] += sign
        if a != b:
            signs[b][a] += sign
        labels[place - 1], labels[place] = b, a
    return signs


# ---- the action of a braid ----

def _moved(ring: PolynomialRing, first: Polynomial, second: Polynomial, factor: Polynomial, scale: int, positive: bool
           ) -> tuple[Polynomial, Polynomial]:
    """What a letter k or -k makes of two entries in the rows k and k + 1, or in the columns k and k + 1:
    (second - scale factor first, first) for k and (second, first - scale factor second) for -k."""
    one = ring.constant(1)
    if positive:
        return ring.combination((1, second, one), (-scale, factor, first)), first
    return second, ring.combination((1, first, one), (-scale, factor, second))


def _after_letter(ring: PolynomialRing, action: Action, letter: int, ratio: int) -> Action:
    """The action of B sigma from that of B, for a letter sigma = k or -k. ratio is phi_B(mt_k / mt_(k+1))."""
    images, left, right = ([row[:] for row in matrix] for matrix in action)
    n, positive = len(images), letter > 0
    k = abs(letter) - 1
    above, below = images[k][k + 1], images[k + 1][k]
    row_factor, column_factor = (below, above) if positive else (above, below)
    scale_before, scale_after = (1, ratio) if positive else (ratio, 1)    # in the columns, for i < k and for i > k + 1
    for i in range(n):
        left[k][i], left[k + 1][i] = _moved(ring, left[k][i], left[k + 1][i], row_factor, 1, positive)
        right[i][k], right[i][k + 1] = _moved(ring, right[i][k], right[i][k + 1], column_factor, scale_before, positive)
        if i not in (k, k + 1):
            scale = scale_before if i < k else scale_after
            images[k][i], images[k + 1][i] = _moved(ring, images[k][i], images[k + 1][i], row_factor, 1, positive)
            images[i][k], images[i][k + 1] = _moved(ring, images[i][k], images[i][k + 1], column_factor, scale,
                                                    positive)
    one = ring.constant(1)
    images[k][k + 1] = ring.combination((-1 if positive else -ratio, below, one))
    images[k + 1][k] = ring.combination((-ratio if positive else -1, above, one))
    return Action(images, left, right)


def link_action(ring: PolynomialRing, word: Sequence[int], strand_mus: Sequence[int]) -> Action:
    """The action of a word, where strand_mus are the values of mt_1, ..., mt_n at the start, which are not 0 mod p. The
    action and its steps depend only on their ratios. Raises StepLimitError."""
    n, p = len(strand_mus), ring.p
    images = [[{} if i == j else ring.variable(variable_number(n, i, j)) for j in range(n)] for i in range(n)]
    action = Action(images, _identity(ring, n), _identity(ring, n))
    values = list(strand_mus)
    for letter in word:
        k = abs(letter) - 1
        action = _after_letter(ring, action, letter, values[k] * pow(values[k + 1], -1, p) % p)
        values[k], values[k + 1] = values[k + 1], values[k]
    return action


def best_rotation(p: int, n: int, word: Sequence[int], max_steps: int) -> int:
    """The number of letters to move from the front of the word to its end, so that the action at mu = 1 has few terms.
    Rotating the word is a conjugation.

    Each rotation gets the same number of steps and is given up when it needs more. If none of them ends, all of them
    get another round with 4 times as many. The answer is the rotation with the fewest terms in the first round in which
    some rotation ends, and of several the first one.

    The whole search has max_steps, so the last rotation gets no more steps than are left. If it needs more, the search
    is over. Then the answer is the best rotation that has ended by then, and 0, the word as it is, only if none has."""
    left, bound = max_steps, FIRST_ROTATION_STEPS
    best: tuple[int, int] | None = None    # the number of terms and the rotation
    while best is None:
        for start in range(max(1, len(word))):
            ring = PolynomialRing(p, n * (n - 1), min(bound, left))
            try:
                size = link_action(ring, [*word[start:], *word[:start]], [1] * n).size()
                best = (size, start) if best is None else min(best, (size, start))
            except StepLimitError:
                if left <= bound:
                    return 0 if best is None else best[1]
            left -= ring.steps
        bound *= 4
    return best[1]


# ---- the relations ----

def relations(ring: PolynomialRing, action: Action, components: Sequence[int], corners: Sequence[int],
              mus: Sequence[int], U: int = 0) -> list[Polynomial]:
    """The entries of AU + La PhiL_B A and A La + AU PhiR_B, at values of the mu_c and U. components has the component
    of each strand and corners the diagonal of La."""
    n = len(components)

    def matrix(above: int) -> list[list[Polynomial]]:
        """A for above = 1, and AU for above = U."""
        def entry(i: int, j: int) -> Polynomial:
            if i == j:
                return ring.constant(above + mus[components[i]])
            scale = (above if i < j else mus[components[j]]) % ring.p
            return dict.fromkeys(ring.variable(variable_number(n, i, j)), scale) if scale else {}
        return [[entry(i, j) for j in range(n)] for i in range(n)]

    A, AU, one = matrix(1), matrix(U), ring.constant(1)
    found = []
    for i in range(n):
        for j in range(n):
            found.append(ring.combination((1, AU[i][j], one),
                                          *((corners[i], action.left[i][m], A[m][j]) for m in range(n))))
            found.append(ring.combination((corners[j], A[i][j], one),
                                          *((1, AU[i][m], action.right[m][j]) for m in range(n))))
    return found


class TransverseLinkHomology:
    """The degree 0 transverse homology over F_p of a braid whose closure can be a link, in the variables of EENS.

    The word is rotated by best_rotation. The components keep the numbers that they have in the word as it was given.

    The action depends on the mu_c only through their ratios. It is kept for each tuple of them up to a common factor,
    with the steps that it took, and these count for every number that uses it. So whether a number is found does not
    depend on which others are asked for. The search for the rotation has max_steps for itself and does not count.

    rotation and leading are for tests: a rotation to use in place of the best one, and the leading strand of each
    component, counted from 0 in the rotated word, in place of its first strand."""

    def __init__(self, n_strands: int, word: Sequence[int], p: int, max_steps: int, rotation: int | None = None,
                 leading: Sequence[int] | None = None) -> None:
        self.p, self.n, self.max_steps = p, n_strands, max_steps
        start = best_rotation(p, n_strands, word, max_steps) if rotation is None else rotation
        self.word = [*word[start:], *word[:start]]
        self.components = labels_after(strand_components(n_strands, word), word[:start])
        signs = crossing_signs(n_strands, word)
        self.writhes = [signs[c][c] for c in range(len(signs))]
        self.leading = [self.components.index(c) for c in range(len(signs))] if leading is None else leading
        self.actions: dict[tuple[int, ...], tuple[Action, int] | None] = {}    # with the steps, or None at the limit

    def _action(self, mus: Sequence[int]) -> tuple[Action, int]:
        """The action at these values of the mu_c, and its steps. Raises StepLimitError."""
        inverse = pow(mus[0], -1, self.p)
        ratios = tuple(mu * inverse % self.p for mu in mus)
        if ratios not in self.actions:
            ring = PolynomialRing(self.p, self.n * (self.n - 1), self.max_steps)
            try:
                self.actions[ratios] = link_action(ring, self.word, [ratios[c] for c in self.components]), ring.steps
            except StepLimitError:
                self.actions[ratios] = None
        found = self.actions[ratios]
        if found is None:
            raise StepLimitError(self.max_steps)
        return found

    def number(self, lams: Sequence[int], mus: Sequence[int], U: int = 0) -> int:
        """The number of ring maps to F_p with these values of U, the lambda_c and the mu_c, in the order of the
        components. The lambda_c and mu_c are not 0 mod p. Raises StepLimitError."""
        action, steps = self._action(mus)
        ring = PolynomialRing(self.p, self.n * (self.n - 1), self.max_steps, steps)
        corners = [1] * self.n
        for strand in self.leading:
            c = self.components[strand]
            corners[strand] = lams[c] * pow(mus[c], self.writhes[c], self.p) % self.p
        return count_zeros(ring, relations(ring, action, self.components, corners, mus, U), ring.n_variables)
