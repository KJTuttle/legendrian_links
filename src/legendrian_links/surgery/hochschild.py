"""The Hochschild complex of a quiver DGA, truncated by action weight: a model for symplectic homology after surgery.

For X = B^4 with 2-handles attached along a Legendrian link, Bourgeois, Ekholm and Eliashberg (arXiv:0911.0026,
Theorem 5.6 and Corollary 5.7) give SH(X) = LH^Ho(L), and LH^Ho is the Hochschild homology HH(A) of the Chekanov-Eliashberg
DGA A over R = Q^{components}. This module uses the small model from the bimodule resolution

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
A constant term of d(c) gives nothing in the middle sum. These are not BEE's literal signs (theirs give d^2 != 0 here,
see the Plan 1 doc); `check_d_squared` tests the ones used.

The rotation part keeps the weight and every other part lowers it, so the elements of weight <= W span a subcomplex
F_W, finite in each degree, and HH_k is the colimit of H_k(F_W). FilteredRanks works on this complex unchanged.

Gradings: LH^Ho_j = SH^{2 - j}(X) in the cohomological convention of Seidel and Etgu-Lekili. The unit of SH is in
LH^Ho_2, and for X = T*Q Viterbo's isomorphism makes LH^Ho_j = H_j(LQ; Q).
"""
from collections import defaultdict
from .sparse_rank import SparseMatrix
from .weights import action_weights, word_weight


def _sign(exponent):
    return -1 if exponent % 2 else 1


class HochschildComplex:
    """The small Hochschild complex of a QuiverDGA with the given action weights (by default the least ones, see
    weights.py). Bases and boundaries are computed on demand and cached, so one instance serves every degree and cap.

    :param include_tau: include the empty loops t_i. Leaving them out gives the reduced complex (the quotient by the
        chains of R), which differs only in degree 0 and, through d(check w) hitting t_i, in degree 1.
    """

    def __init__(self, dga, weights=None, include_tau=True):
        self.dga = dga
        self.weights = tuple(weights) if weights is not None else action_weights(dga)
        if any(w < 1 for w in self.weights):
            raise ValueError("every generator needs action weight >= 1")
        self.include_tau = include_tau
        self._words = {}
        self._basis = {}
        self._boundary = {}

    # ---- elements ----

    def weight(self, element):
        return 0 if element[0] == 't' else word_weight(self.weights, element[1])

    def degree(self, element):
        if element[0] == 't':
            return 0
        return self.dga.word_degree(element[1]) + (1 if element[0] == 'h' else 0)

    def closed_words(self, max_weight):
        """Nonempty words of weight <= max_weight closing up into a composable cycle, as {word: degree}."""
        if max_weight not in self._words:
            bigger = [cap for cap in self._words if cap > max_weight]
            if bigger:
                self._words[max_weight] = {w: d for w, d in self._words[min(bigger)].items()
                                           if word_weight(self.weights, w) <= max_weight}
                return self._words[max_weight]
            dga, weights = self.dga, self.weights
            n = len(dga.generators)
            followers = [[c for c in range(n) if dga.composable(a, c)] for a in range(n)]
            out = {}
            stack = [((c,), weights[c], dga.generators[c].degree) for c in range(n) if weights[c] <= max_weight]
            while stack:
                word, weight, degree = stack.pop()
                if dga.composable(word[-1], word[0]):
                    out[word] = degree
                for c in followers[word[-1]]:
                    if weight + weights[c] <= max_weight:
                        stack.append((word + (c,), weight + weights[c], degree + dga.generators[c].degree))
            self._words[max_weight] = out
        return self._words[max_weight]

    def basis(self, degree, max_weight):
        """The basis elements of the given degree and weight <= max_weight, sorted by (weight, element)."""
        key = (degree, max_weight)
        if key not in self._basis:
            out = []
            if degree == 0 and self.include_tau and max_weight >= 0:
                out += [('t', i) for i in range(self.dga.n_components)]
            for word, d in self.closed_words(max_weight).items():
                if d == degree:
                    out.append(('c', word))
                if d + 1 == degree:
                    out.append(('h', word))
            self._basis[key] = tuple(sorted(out, key=lambda e: (self.weight(e), e)))
        return self._basis[key]

    # ---- the differential ----

    def rot(self, word, i):
        """The graded rotation moving letter i (counted from 1) to the front, as (sign, word)."""
        before, after = word[:i - 1], word[i - 1:]
        return _sign(self.dga.word_degree(before) * self.dga.word_degree(after)), after + before

    def boundary(self, element):
        """d(element) as {element: nonzero integer coefficient}."""
        if element in self._boundary:
            return self._boundary[element]
        dga = self.dga
        out = defaultdict(int)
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
        self._boundary[element] = {e: v for e, v in out.items() if v}
        return self._boundary[element]

    def matrix(self, degree, max_weight, row_index=None):
        """The matrix of d on basis(degree, max_weight). Rows are numbered as their elements first appear, unless
        row_index ({element: row}) is given, in which case every target must be in it."""
        labels = None
        if row_index is None:
            row_index, labels = {}, []
        columns = []
        for element in self.basis(degree, max_weight):
            col = {}
            for target, v in self.boundary(element).items():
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
        """The basis elements of the given degree and cap with d(d(element)) != 0, computed in integers."""
        bad = []
        for element in self.basis(degree, max_weight):
            total = defaultdict(int)
            for e2, v in self.boundary(element).items():
                for e3, v3 in self.boundary(e2).items():
                    total[e3] += v * v3
            if any(total.values()):
                bad.append(element)
        return bad

    def show(self, element):
        """A readable name: 't0', or the word's generator names with the marked letter hatted."""
        if element[0] == 't':
            return f"t{element[1]}"
        names = [self.dga.generators[c].name for c in element[1]]
        if element[0] == 'h':
            names[0] = '^' + names[0]
        return ' '.join(names)
