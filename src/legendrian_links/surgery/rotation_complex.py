"""A smaller complex for the Hochschild homology of a quiver DGA over Q: one plain and one marked cell for each rotation
class of closed words, where HochschildComplex (hochschild.py) has one for each rotation.

Notation. Every word is a closed composable word and |v| is its degree. T moves the first letter to the end with the
Koszul sign, so T^g v = (-1)^{|A| |B|} B A for v = A B with A of length g. As in cyclic_words.rotation_data, n(v) is the
period, m(v) = length / n(v), rep(v) the least rotation and r(v) the number in 1, ..., n(v) with
T^{r(v)} v = s(v) rep(v), so r(v) = n(v) when v is rep(v). The word is good when T^{n(v)} v = v and bad when it is -v.

The cells are

- ('t', i): the empty loop at component i, degree 0, weight 0;
- ('c', w), written check[w]: a good word w with w = rep(w), degree |w|;
- ('h', w), written hat[w]: the same word marked, degree |w| + 1.

The differential is d(t_i) = 0 and

(a) d(hat[w]) = - sum over w' of (m(w') / m(w)) c(w, w') hat[w'], where c(w, w') is the coefficient of w' in the cyclic
    differential of w (CyclicComplex.compute_boundary). The divisions are exact.
(b) d(check[w]) = (the cyclic differential of w, in checks) + (the constants of dw, in t_{top(c_1)}) + (a hat part).
    For the hat part take each term c v of dw with v not empty, bad words included. Set
        x = 2 and I = {r(v), ..., n(v) - 1} if v is good (so I is empty if v = rep(v)),
        x = -1 and I = {0, ..., n(v) - 1} if v is bad.
    For each position q of v (from 0) write v = A e B with A of length q, and for each term lambda b of d(e) let
    y = A b B. If y is not empty and good, it adds c x (-1)^{|A|} lambda s(y) N hat[rep(y)], where N is the number of
    positions g' of y with g' + 1 = r(y) mod n(y) whose letter comes from a position of v in I. A letter of b comes
    from q, and a letter of A or B from its own place.

Why the homology is that of HochschildComplex. This proof has not been verified by a person (docs/code_explanation.md,
section 11.6).

1. Write the differential of HochschildComplex as D0 + D1, with D0(hat v) = check(T v) - check(v) and D0 = 0 on the
   other elements. With N(v) = sum of hat(T^g v) over 0 <= g < n(v), the maps
       i[w] = check(w),   p(check v) = s(v) [rep v],   i^[w] = N(w),   p^(hat v) = s(v) [rep v]^ if r(v) = 1, else 0,
       h(check v) = sum of hat(T^g v) over r(v) <= g < n(v),   h(hat v) = 0
   on the good words, p = p^ = 0 and h(check v) = -1/2 N(v) on the bad ones, and i = p = 1 and h = 0 on the t_i, satisfy
   p i = 1, D0 h + h D0 = 1 - i p, h i = 0, p h = 0 and h h = 0.
2. By the perturbation lemma the small complex with the differential p D1 i - p D1 h D1 i is homotopy equivalent to
   HochschildComplex: Crainic, arXiv:math/0403266v1, 2.4 with Remarks 2.3, and 3.2 (his h is -h here). The series stops
   there because h D1 h = 0.
3. i, p and h keep the weight and D1 lowers it, so the equivalence restricts to every F_W and commutes with the
   inclusions F_W -> F_W': every homology and persistence rank agrees. For filtered complexes the lemma is Lemma 2.3 of
   Huebschmann, arXiv:math/0401160v6 (his h is -h here too).
4. hat[w] is 1/2 N(w), which makes every coefficient an integer. Then (b) is the formula of step 2 on check(w), and (a)
   follows from D1(NN(v)) = -NN(dv) for NN(v) = sum of hat(T^g v) over 0 <= g < length of v, which is m(v) N(v) for a
   good word and 0 for a bad one.

Coefficients. The complex is defined over Z, but the homotopy equivalence uses 1/2. So its homology is that of
HochschildComplex over Q and modulo every odd prime, and not modulo 2.

A letter that is invertible can make a rotation shorter, so none of this applies to LaurentHochschildComplex.
"""
from __future__ import annotations

from collections import defaultdict
from collections.abc import Sequence
from typing import TYPE_CHECKING, Any

from .cyclic_complex import CyclicComplex
from .cyclic_words import rotation_data
from .hochschild import ClosedWordComplex

if TYPE_CHECKING:
    from legendrian_links.surgery.quiver_dga import QuiverDGA


class RotationComplex(ClosedWordComplex):
    """The complex of the module docstring for a QuiverDGA with the given action weights (by default the least ones, see
    weights.py). Its ranks are those of HochschildComplex over Q and modulo odd primes, not modulo 2.

    :param include_tau: include the empty loops t_i, as in HochschildComplex
    """

    def __init__(self, dga: QuiverDGA, weights: Sequence[int] | None = None, include_tau: bool = True) -> None:
        super().__init__(dga, weights, include_tau)
        self._cyclic = CyclicComplex(dga, self.weights)

    def basis(self, degree: int, max_weight: int) -> Any:
        """The cells of the given degree and weight <= max_weight, sorted by (weight, element)."""
        key = (degree, max_weight)
        if key not in self._basis:
            cells: list[Any] = []
            if degree == 0 and self.include_tau and max_weight >= 0:
                cells += [('t', i) for i in range(self.dga.n_components)]
            cells += [('c', w) for w in self._cyclic.basis(degree, max_weight)]
            cells += [('h', w) for w in self._cyclic.basis(degree - 1, max_weight)]
            self._basis[key] = tuple(sorted(cells, key=lambda e: (self.weight(e), e)))
        return self._basis[key]

    def compute_boundary(self, element: Any) -> Any:
        """d(element) as {element: nonzero integer coefficient}, not cached (boundary() caches it)."""
        kind = element[0]
        if kind == 'h':
            return self._marked_boundary(element[1])
        return self._plain_boundary(element[1]) if kind == 'c' else {}

    def _multiplicity(self, word: tuple[int, ...]) -> int:
        """m(word): how many times the word repeats its period."""
        return len(word) // rotation_data(self.dga, word).period

    def _marked_boundary(self, word: tuple[int, ...]) -> dict[Any, int]:
        """d(hat[word]), formula (a)."""
        m = self._multiplicity(word)
        out = {}
        for target, c in self._cyclic.compute_boundary(word).items():
            coefficient, remainder = divmod(-c * self._multiplicity(target), m)
            if remainder:
                raise ArithmeticError(f"the coefficient of {self.show(('h', target))} in the boundary of "
                                      f"{self.show(('h', word))} is not an integer")
            out[('h', target)] = coefficient
        return out

    def _plain_boundary(self, word: tuple[int, ...]) -> dict[Any, int]:
        """d(check[word]), formula (b), with one rotation_data for each term of d(word)."""
        out: defaultdict[Any, int] = defaultdict(int)
        for v, c in self.dga.apply_differential(word).items():
            if not v:
                if self.include_tau:
                    out[('t', self.dga.generators[word[0]].top)] += c
                continue
            sign, rep, r, period = rotation_data(self.dga, v)
            if sign:
                out[('c', rep)] += sign * c
                self._add_hat_part(out, v, 2 * c, range(r, period))
            else:
                self._add_hat_part(out, v, -c, range(period))
        return {e: v for e, v in out.items() if v}

    def _add_hat_part(self, out: defaultdict[Any, int], v: tuple[int, ...], factor: int, marked: range) -> None:
        """Add to `out` what the term v of d(word) gives in the hat part of (b), where factor is c x and marked is I."""
        if not marked:
            return
        dga = self.dga
        sign_before = 1     # (-1)^{|A|}
        for q, e in enumerate(v):
            for coeff, b in dga.differential[e]:
                y = v[:q] + b + v[q + 1:]
                if not y:
                    continue
                sign, rep, r, period = rotation_data(dga, y)
                if not sign:
                    continue
                # The positions of y whose marked rotation p^ sends to +-hat[rep], by where their letter comes from
                count = sum(_source(g, q, len(b)) in marked for g in range(r - 1, len(y), period))
                if count:
                    out[('h', rep)] += factor * sign_before * coeff * sign * count
            if dga.generators[e].degree % 2:
                sign_before = -sign_before


def _source(g: int, q: int, inserted: int) -> int:
    """The position in v = A e B that the letter g of y = A b B comes from, for A of length q and b of length
    `inserted`: q for the letters of b."""
    if g < q:
        return g
    return q if g < q + inserted else g - inserted + 1
