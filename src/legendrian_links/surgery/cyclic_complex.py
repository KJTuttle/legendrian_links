"""The cyclic complex LH^cyc of a quiver DGA, truncated by action weight.

Its basis in degree k is the good cyclic words of degree k (canonical representatives, see cyclic_words.py), and its
differential applies the Leibniz rule to a representative and reduces each output word to ± its canonical
representative, dropping bad words and the empty word. There is no 1/m factor. Every word of d(rep) is strictly lighter
than rep, so the words of weight <= W span a subcomplex F_W.
"""
from collections import defaultdict
from .cyclic_words import canonical, cyclic_words
from .sparse_rank import SparseMatrix
from .weights import action_weights, word_weight


class CyclicComplex:
    """LH^cyc of a quiver DGA with the given action weights (by default the least ones, see weights.py). Bases and
    boundaries are computed on demand and cached, so one instance serves every degree and weight cap."""

    def __init__(self, dga, weights=None):
        self.dga = dga
        self.weights = tuple(weights) if weights is not None else action_weights(dga)
        self._basis = {}
        self._boundary = {}

    def weight(self, rep):
        return word_weight(self.weights, rep)

    def degree(self, rep):
        return self.dga.word_degree(rep)

    def basis(self, degree, max_weight):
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

    def boundary(self, rep):
        """d_cyc of the class of rep, as {rep: nonzero integer coefficient}."""
        if rep not in self._boundary:
            out = defaultdict(int)
            for word, coeff in self.dga.apply_differential(rep).items():
                if not word:
                    continue
                sign, target = canonical(self.dga, word)
                if sign:
                    out[target] += sign * coeff
            self._boundary[rep] = {r: v for r, v in out.items() if v}
        return self._boundary[rep]

    def matrix(self, degree, max_weight, row_index=None):
        """The matrix of d_cyc on basis(degree, max_weight). Rows are numbered as their words first appear, unless
        row_index ({rep: row}) is given, in which case every target must be in it."""
        labels = None
        if row_index is None:
            row_index, labels = {}, []
        columns = []
        for rep in self.basis(degree, max_weight):
            col = {}
            for target, v in self.boundary(rep).items():
                if target not in row_index:
                    if labels is None:
                        raise KeyError(f"boundary term {target} is not in the given row index")
                    row_index[target] = len(labels)
                    labels.append(target)
                col[row_index[target]] = v
            columns.append(col)
        n_rows = len(labels) if labels is not None else len(row_index)
        return SparseMatrix(columns, n_rows, labels)

    def check_d_squared(self, degree, max_weight):
        """The basis words of the given degree and weight cap with d_cyc(d_cyc(rep)) != 0."""
        bad = []
        for rep in self.basis(degree, max_weight):
            total = defaultdict(int)
            for r2, v in self.boundary(rep).items():
                for r3, v3 in self.boundary(r2).items():
                    total[r3] += v * v3
            if any(total.values()):
                bad.append(rep)
        return bad
