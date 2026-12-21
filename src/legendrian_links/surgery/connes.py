"""Verification only: reduced cyclic homology of a quiver DGA through the normalized (b, B) bicomplex, to compare with
the homology of the cyclic complex.

A = T_R(V) is the quiver DGA over the idempotent ring R = Q^{components}. A normalized Hochschild chain relative to R is
a0[a1|...|an] with a0 a word (possibly empty, standing for an idempotent) and a1, ..., an nonempty words, such that the
concatenation a0 a1 ... an closes up into a composable cycle. Its degree is |a0| + (|a1| + 1) + ... + (|an| + 1) and its
action weight is the total weight of its letters. The differentials are

- the internal one, from the DGA's differential by the Leibniz rule;
- Hochschild's b, which multiplies neighbours, including a_n a0;
- Connes' B, which moves the cyclic rotations of [a0|...|an] behind a new empty a0.

All signs are the Koszul signs for the suspended entries s a1, ..., s an. Connes' total complex in degree k is the sum
over p >= 0 of the chains of degree k - 2p (the p-th column), with differential b + d_int within a column and B from
column p to column p - 1. The chains of R alone (an empty a0 with n = 0, one in each even degree per component) form a
subcomplex, and reduced cyclic homology HC^red is the homology of the quotient, which this module computes by leaving
them out.

b and B keep the weight and the internal differential lowers it, so the chains of weight <= W span a subcomplex, and
HC^red_k at cap W means the homology of that subcomplex. tests/test_surgery_connes.py checks that its
dimension equals dim H_k(F_W) of the cyclic complex, over ranges of k and W, on unknots, the Hopf link, the trefoil
and the figure eight.
"""
from __future__ import annotations

from collections import defaultdict
from collections.abc import Sequence
from itertools import combinations
from typing import TYPE_CHECKING, Any

from .sparse_rank import DEFAULT_CERTIFY_BELOW, DEFAULT_PRIMES, SparseMatrix, rank_q
from .weights import action_weights

if TYPE_CHECKING:
    from legendrian_links.surgery.quiver_dga import QuiverDGA
    from legendrian_links.surgery.sparse_rank import RankResult


def _sign(exponent: int) -> int:
    """(-1)^exponent as an integer, for any integer exponent."""
    return -1 if exponent % 2 else 1


class ConnesComplex:

    """The normalized (b, B) bicomplex of a quiver DGA, truncated by action weight, for checking the cyclic complex (see
    the module docstring)."""
    def __init__(self, dga: QuiverDGA, weights: Sequence[int] | None = None) -> None:
        self.dga = dga
        self.weights = tuple(weights) if weights is not None else action_weights(dga)
        if any(w < 1 for w in self.weights):
            raise ValueError("every generator needs action weight >= 1")
        self._closed_words: dict[int, Any] = {}
        self._basis: dict[tuple[int, int], list[Any]] = {}
        self._ranks: dict[Any, Any] = {}

    # ---- chains ----

    def chain_degree(self, chain: Any) -> int:
        """The degree of a chain a0[a1|...|an]: |a0| + (|a1| + 1) + ... + (|an| + 1)."""
        return self.dga.word_degree(chain[0]) + sum(self.dga.word_degree(a) + 1 for a in chain[1:])

    def chain_weight(self, chain: Any) -> int:
        """The action weight of a chain: the total weight of its letters."""
        return sum(self.weights[c] for a in chain for c in a)

    def closed_words(self, max_weight: int) -> Any:
        """Nonempty words of weight <= max_weight that close up into a composable cycle, read from a starting point
        (so rotations count separately), as {word: (degree, weight)}."""
        if max_weight not in self._closed_words:
            dga, weights = self.dga, self.weights
            out = {}

            def extend(word: tuple[int, ...], weight: int, degree: int) -> None:
                if dga.composable(word[-1], word[0]):
                    out[word] = (degree, weight)
                for c in dga.followers[word[-1]]:
                    if weight + weights[c] <= max_weight:
                        extend(word + (c,), weight + weights[c], degree + dga.generators[c].degree)

            for c in range(len(dga.generators)):
                if weights[c] <= max_weight:
                    extend((c,), weights[c], dga.generators[c].degree)
            self._closed_words[max_weight] = out
        return self._closed_words[max_weight]

    def basis(self, degree: int, max_weight: int) -> list[Any]:
        """The basis of the reduced total complex in the given degree: pairs (p, chain), where chain has degree
        degree - 2p and weight <= max_weight."""
        key = (degree, max_weight)
        if key not in self._basis:
            out = []
            for word, (internal, _) in self.closed_words(max_weight).items():
                length = len(word)
                p = 0
                while True:
                    n = degree - 2 * p - internal
                    if n < 0:
                        break
                    if n <= length:
                        # a0 = word[:c1] (possibly empty), a_i = word[c_i:c_{i+1}], with 0 <= c1 < ... < cn < length
                        for cuts in combinations(range(length), n):
                            bounds = (0,) + cuts + (length,)
                            chain = tuple(word[bounds[i]:bounds[i + 1]] for i in range(n + 1))
                            out.append((p, chain))
                    p += 1
            self._basis[key] = out
        return self._basis[key]

    # ---- differentials ----

    def _suspended_degrees(self, chain: Any) -> list[int]:
        """|a0|, |a1| + 1, ..., |an| + 1."""
        degrees = [self.dga.word_degree(chain[0])]
        degrees += [self.dga.word_degree(a) + 1 for a in chain[1:]]
        return degrees

    def hochschild(self, chain: Any) -> Any:
        """(b + d_int)(chain), as {chain: coefficient}, leaving out chains with an empty a_i for i >= 1 and the chains
        of R alone."""
        out: defaultdict[Any, int] = defaultdict(int)
        n = len(chain) - 1
        s = self._suspended_degrees(chain)
        eps = [sum(s[:i + 1]) for i in range(n + 1)]   # eps[i] = s_0 + ... + s_i
        # internal differential
        for i in range(n + 1):
            sign = 1 if i == 0 else -_sign(eps[i - 1])
            for word, coeff in self.dga.apply_differential(chain[i]).items():
                if i >= 1 and not word:
                    continue
                out[chain[:i] + (word,) + chain[i + 1:]] += sign * coeff
        # Hochschild's b
        for i in range(n):
            out[chain[:i] + (chain[i] + chain[i + 1],) + chain[i + 2:]] += _sign(eps[i])
        if n >= 1:
            out[(chain[n] + chain[0],) + chain[1:n]] -= _sign(s[n] * eps[n - 1])
        return {c: v for c, v in out.items() if v and (len(c) > 1 or c[0])}

    def connes_b(self, chain: Any) -> Any:
        """Connes' B(chain): the sum over rotations of [a0|a1|...|an] placed behind an empty a0, with the Koszul sign
        of moving the suspended entries. Rotations that put the empty a0 in a slot vanish."""
        if not chain[0]:
            return {}
        n = len(chain) - 1
        x = [self.dga.word_degree(a) + 1 for a in chain]   # all entries suspended
        out: defaultdict[Any, int] = defaultdict(int)
        for i in range(n + 1):
            sign = _sign(sum(x[:i]) * sum(x[i:]))
            out[((),) + chain[i:] + chain[:i]] += sign
        return {c: v for c, v in out.items() if v}

    def boundary(self, p: int, chain: Any) -> Any:
        """The total differential of (p, chain), as {(p', chain'): coefficient}."""
        out = {(p, c): v for c, v in self.hochschild(chain).items()}
        if p >= 1:
            for c, v in self.connes_b(chain).items():
                out[(p - 1, c)] = out.get((p - 1, c), 0) + v
        return {key: v for key, v in out.items() if v}

    def matrix(self, degree: int, max_weight: int) -> SparseMatrix:
        """The matrix of the total differential on basis(degree, max_weight), rows numbered as they first appear."""
        row_index: dict[Any, int] = {}
        columns = []
        for p, chain in self.basis(degree, max_weight):
            col = {}
            for target, v in self.boundary(p, chain).items():
                col[row_index.setdefault(target, len(row_index))] = v
            columns.append(col)
        return SparseMatrix(columns, len(row_index))

    def check_d_squared(self, degree: int, max_weight: int) -> list[Any]:
        """The basis elements of the given degree and cap whose total differential squares to a nonzero chain."""
        bad = []
        for p, chain in self.basis(degree, max_weight):
            total: defaultdict[Any, int] = defaultdict(int)
            for (p2, c2), v in self.boundary(p, chain).items():
                for target, v3 in self.boundary(p2, c2).items():
                    total[target] += v * v3
            if any(total.values()):
                bad.append((p, chain))
        return bad

    # ---- homology ----

    def rank(
        self,
        degree: int,
        max_weight: int,
        primes: tuple[int, int] = DEFAULT_PRIMES,
        certify_below: int = DEFAULT_CERTIFY_BELOW,
    ) -> RankResult:
        """The rank of the total differential out of degree `degree`, as a RankResult."""
        key = (degree, max_weight)
        if key not in self._ranks:
            self._ranks[key] = rank_q(self.matrix(degree, max_weight), primes, certify_below)
        return self._ranks[key]

    def reduced_cyclic_homology(
        self,
        degree: int,
        max_weight: int,
        primes: tuple[int, int] = DEFAULT_PRIMES,
        certify_below: int = DEFAULT_CERTIFY_BELOW,
    ) -> tuple[int, bool]:
        """dim HC^red_degree of the chains of weight <= max_weight, and whether both ranks were certified over Q."""
        out_rank = self.rank(degree, max_weight, primes, certify_below)
        in_rank = self.rank(degree + 1, max_weight, primes, certify_below)
        dim = len(self.basis(degree, max_weight)) - out_rank.value - in_rank.value
        return dim, out_rank.certified and in_rank.certified
