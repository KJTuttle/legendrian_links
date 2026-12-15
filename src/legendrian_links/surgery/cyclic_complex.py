"""The cyclic complex LH^cyc of a quiver DGA, truncated by action weight.

Its basis in degree k is the good cyclic words of degree k (canonical representatives, see cyclic_words.py), and its
differential applies the Leibniz rule to a representative and reduces each output word to ± its canonical
representative, dropping bad words and the empty word. There is no 1/m factor. Every word of d(rep) is strictly lighter
than rep, so the words of weight <= W span a subcomplex F_W.
"""
from __future__ import annotations

from collections import defaultdict
from typing import TYPE_CHECKING, Any

from .cyclic_words import canonical, cyclic_words
from .sparse_rank import FilteredComplex
from .weights import action_weights, word_weight

if TYPE_CHECKING:
    from legendrian_links.surgery.quiver_dga import QuiverDGA


class CyclicComplex(FilteredComplex):
    """LH^cyc of a quiver DGA with the given action weights (by default the least ones, see weights.py). Bases and
    boundaries are computed on demand and cached, so one instance serves every degree and weight cap."""

    def __init__(self, dga: QuiverDGA, weights: tuple[int, ...] | None = None) -> None:
        self.dga = dga
        self.weights = tuple(weights) if weights is not None else action_weights(dga)
        self._basis: dict[tuple[int, int], tuple[tuple[int, ...], ...]] = {}
        self._boundary: dict[tuple[int, ...], dict[tuple[int, ...], int]] = {}

    def weight(self, rep: tuple[int, ...]) -> int:
        """The action weight of a cyclic word."""
        return word_weight(self.weights, rep)

    def degree(self, rep: tuple[int, ...]) -> int:
        """The degree of a cyclic word."""
        return self.dga.word_degree(rep)

    def basis(self, degree: int, max_weight: int) -> Any:
        """The canonical good cyclic words of the given degree and weight <= max_weight, sorted by (weight, rep)."""
        key = (degree, max_weight)
        if key not in self._basis:
            bigger = [cap for (k, cap) in self._basis if k == degree and cap > max_weight]
            if bigger:
                self._basis[key] = tuple(r for r in self._basis[(degree, min(bigger))]
                                         if self.weight(r) <= max_weight)
            else:
                self._basis[key] = cyclic_words(self.dga, self.weights, degree, max_weight)
        return self._basis[key]

    def boundary(self, rep: tuple[int, ...]) -> Any:
        """d_cyc of the class of rep, as {rep: nonzero integer coefficient}."""
        if rep not in self._boundary:
            out: defaultdict[tuple[int, ...], int] = defaultdict(int)
            for word, coeff in self.dga.apply_differential(rep).items():
                if not word:
                    continue
                sign, target = canonical(self.dga, word)
                if sign:
                    out[target] += sign * coeff
            self._boundary[rep] = {r: v for r, v in out.items() if v}
        return self._boundary[rep]
