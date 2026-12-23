"""The Hochschild complex of a quiver DGA, truncated by action weight: a model for symplectic homology after surgery.

For X = B^4 with 2-handles attached along a Legendrian link, Bourgeois, Ekholm and Eliashberg (arXiv:0911.0026,
Theorem 5.6 and Corollary 5.7) give SH(X) = LH^Ho(L), and LH^Ho is the Hochschild homology HH(A) of the
Chekanov-Eliashberg DGA A over R = Q^{components}. This module uses the small model from the bimodule resolution

    0 -> A (x)_R V (x)_R A -> A (x)_R A -> A -> 0,

where V is spanned by the generators. Its basis in each degree is

- ('t', i): the empty loop at component i, degree 0, weight 0;
- ('c', w): a nonempty word w that closes up into a composable cycle, read from its first letter (so rotations count
  separately), degree |w|;
- ('h', w): the same word with its first letter marked, degree |w| + 1.

With rot(c_1 ... c_l, i) = (-1)^{|c_1 ... c_{i-1}| |c_i ... c_l|} c_i ... c_l c_1 ... c_{i-1}, the differential is

    d(t_i) = 0,
    d(check w) = check(d w), with an empty output word going to t_{top(c_1)},
    d(hat(c u)) = check(rot(c u, 2)) - check(c u)
                  - sum over lambda b_1 ... b_m in d(c) of lambda sum_{i=1}^m hat(rot(b_1 ... b_m u, i))
                  + (-1)^{|c| + 1} hat(c d(u)),

where d is the DGA differential by the Leibniz rule (QuiverDGA.apply_differential) and hat(...) marks the first letter.
A constant term of d(c) gives nothing in the middle sum. These are BEE's (4-2) to (4-5) (arXiv:0911.0026v4, section
4.4) with two misprints corrected: (4-5) puts the second check on the last letter instead of the second, and the S
term of (4-4) has the wrong sign. As printed they give d^2 != 0 (docs/code_explanation.md, section 11.6);
`check_d_squared` tests the signs used.

The rotation part keeps the weight and every other part lowers it, so the elements of weight <= W span a subcomplex
F_W, finite in each degree, and HH_k is the colimit of H_k(F_W). FilteredRanks works on this complex unchanged.

Gradings: LH^Ho_j = SH^{2 - j}(X) in the cohomological convention of Seidel and Etgu-Lekili. The unit of SH is in
LH^Ho_2, and for X = T*Q Viterbo's isomorphism makes LH^Ho_j = H_j(LQ; Q).
"""
from __future__ import annotations

from collections import defaultdict
from collections.abc import Sequence
from typing import TYPE_CHECKING, Any

from .sparse_rank import FilteredComplex
from .weights import action_weights, word_weight

if TYPE_CHECKING:
    from legendrian_links.surgery.quiver_dga import QuiverDGA


def _sign(exponent: int) -> int:
    return -1 if exponent % 2 else 1


class ClosedWordComplex(FilteredComplex):
    """What the complexes on the empty loops ('t', i), the words ('c', w) and the marked words ('h', w) share: the
    weight, the degree and the name of an element. HochschildComplex takes every closed word w, and RotationComplex
    (rotation_complex.py) one for each rotation class. Subclasses give basis and compute_boundary."""

    def __init__(self, dga: QuiverDGA, weights: Sequence[int] | None = None, include_tau: bool = True) -> None:
        self.dga = dga
        self.weights = tuple(weights) if weights is not None else action_weights(dga)
        if any(w < 1 for w in self.weights):
            raise ValueError("every generator needs action weight >= 1")
        self.include_tau = include_tau
        self._basis: dict[tuple[int, int], tuple[Any, ...]] = {}
        self._boundary: dict[Any, dict[Any, int]] = {}

    def weight(self, element: Any) -> int:
        """The action weight of an element: 0 for an empty loop ('t', i), otherwise the weight of its word."""
        return 0 if element[0] == 't' else word_weight(self.weights, element[1])

    def degree(self, element: Any) -> int:
        """The degree of an element: 0 for ('t', i), |w| for ('c', w) and |w| + 1 for ('h', w)."""
        if element[0] == 't':
            return 0
        return self.dga.word_degree(element[1]) + (1 if element[0] == 'h' else 0)

    def show(self, element: tuple[Any, ...]) -> str:
        """A readable name: 't0', or the word's generator names with the marked letter hatted."""
        if element[0] == 't':
            return f"t{element[1]}"
        names = [self.dga.generators[c].name for c in element[1]]
        if element[0] == 'h':
            names[0] = '^' + names[0]
        return ' '.join(names)


class HochschildComplex(ClosedWordComplex):
    """The small Hochschild complex of a QuiverDGA with the given action weights (by default the least ones, see
    weights.py). Bases and boundaries are computed on demand and cached, so one instance serves every degree and cap.

    :param include_tau: include the empty loops t_i. Leaving them out gives the reduced complex (the quotient by the
        chains of R), which differs only in degree 0 and, through d(check w) hitting t_i, in degree 1.
    """

    def __init__(self, dga: QuiverDGA, weights: Sequence[int] | None = None, include_tau: bool = True) -> None:
        super().__init__(dga, weights, include_tau)
        self._words: dict[tuple[int, int | None, int | None], dict[tuple[int, ...], tuple[int, int]]] = {}

    # ---- the words and the basis ----

    def _degree_reach(self, max_weight: int) -> tuple[list[int], list[int]]:
        """(rise, fall): rise[r] and fall[r] are the most a word's degree can go up or down when letters of total weight
        at most r are added to it, ignoring which letters can follow which."""
        letters = [(w, g.degree) for w, g in zip(self.weights, self.dga.generators, strict=True) if w <= max_weight]
        rise, fall = [0] * (max_weight + 1), [0] * (max_weight + 1)
        for r in range(1, max_weight + 1):
            rise[r] = max([rise[r - 1]] + [d + rise[r - w] for w, d in letters if w <= r])
            fall[r] = max([fall[r - 1]] + [-d + fall[r - w] for w, d in letters if w <= r])
        return rise, fall

    def closed_words(self, max_weight: int, low: int | None = None, high: int | None = None) -> Any:
        """Nonempty words of weight <= max_weight closing up into a composable cycle, with degree between low and high
        (None for no bound), as {word: (degree, weight)}.

        The words are found by extending words one letter at a time, and a word is dropped as soon as no extension
        within the weight cap can bring its degree into [low, high] (see _degree_reach). Each search is cached, and a
        later call that a cached search covers filters it instead of searching again."""
        for (cap, lo, hi), words in sorted(self._words.items(), key=lambda item: len(item[1])):
            if cap >= max_weight and (lo is None or (low is not None and lo <= low)) and \
                    (hi is None or (high is not None and hi >= high)):
                return {w: (d, wt) for w, (d, wt) in words.items() if wt <= max_weight
                        and (low is None or d >= low) and (high is None or d <= high)}
        dga, weights = self.dga, self.weights
        degrees = [g.degree for g in dga.generators]
        followers = dga.followers
        rise, fall = self._degree_reach(max_weight)

        def reachable(weight: int, degree: int) -> bool:
            r = max_weight - weight
            return (low is None or degree + rise[r] >= low) and (high is None or degree - fall[r] <= high)

        out: dict[tuple[int, ...], tuple[int, int]] = {}
        stack: list[tuple[tuple[int, ...], int, int]] = [((c,), weights[c], degrees[c]) for c in range(len(degrees))
                 if weights[c] <= max_weight and reachable(weights[c], degrees[c])]
        while stack:
            word, weight, degree = stack.pop()
            in_range = (low is None or degree >= low) and (high is None or degree <= high)
            if dga.composable(word[-1], word[0]) and in_range:
                out[word] = (degree, weight)
            for c in followers[word[-1]]:
                w, d = weight + weights[c], degree + degrees[c]
                if w <= max_weight and reachable(w, d):
                    stack.append((word + (c,), w, d))
        self._words[(max_weight, low, high)] = out
        return out

    def basis(self, degree: int, max_weight: int) -> Any:
        """The basis elements of the given degree and weight <= max_weight, sorted by (weight, element)."""
        key = (degree, max_weight)
        if key not in self._basis:
            out = []
            if degree == 0 and self.include_tau and max_weight >= 0:
                out += [(0, ('t', i)) for i in range(self.dga.n_components)]
            for word, (d, w) in self.closed_words(max_weight, degree - 1, degree).items():
                out.append((w, ('c', word) if d == degree else ('h', word)))
            self._basis[key] = tuple(e for _, e in sorted(out))
        return self._basis[key]

    # ---- the differential ----

    def rot(self, word: tuple[int, ...], i: int) -> Any:
        """The graded rotation moving letter i (counted from 1) to the front, as (sign, word)."""
        before, after = word[:i - 1], word[i - 1:]
        return _sign(self.dga.word_degree(before) * self.dga.word_degree(after)), after + before

    def compute_boundary(self, element: Any) -> Any:
        """d(element) as {element: nonzero integer coefficient}, not cached (boundary() caches it)."""
        dga = self.dga
        out: defaultdict[Any, int] = defaultdict(int)
        kind = element[0]
        if kind == 'c':
            word = element[1]
            top = dga.generators[word[0]].top
            for w, v in dga.apply_differential(word).items():
                if w:
                    out[('c', w)] += v
                elif self.include_tau:
                    out[('t', top)] += v
        elif kind == 'h':
            word = element[1]
            c, u = word[0], word[1:]
            # rotation part: check(rot(cu, 2)) - check(cu); zero for a one-letter word
            if u:
                s, w = self.rot(word, 2)
                out[('c', w)] += s
                out[('c', word)] -= 1
            # the letters of d(c), each marked in turn
            for lam, b in dga.differential[c]:
                if not b:
                    continue
                full = b + u
                for i in range(1, len(b) + 1):
                    s, w = self.rot(full, i)
                    out[('h', w)] -= lam * s
            # c stays marked in front of d(u)
            if u:
                sign = _sign(dga.generators[c].degree + 1)
                for w, v in dga.apply_differential(u).items():
                    out[('h', (c,) + w)] += sign * v
        return {e: v for e, v in out.items() if v}
