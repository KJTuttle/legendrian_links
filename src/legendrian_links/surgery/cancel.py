"""Cancelling pairs of generators of a quiver DGA, and removing components with a certificate that they are acyclic.

The cancellation lemma. Suppose a generator a has

    d a = lam * b + v,    lam = +1 or -1,

where b is another generator, the word sum v contains neither a nor b (constants allowed) and d b does not contain a.
Let A' be the free algebra on the other generators and pi : A -> A' the algebra map with

    pi(a) = 0,   pi(b) = -lam * v,   pi(c) = c otherwise,   d' c = pi(d c).

Then pi is a chain map and a quasi-isomorphism (Chekanov, "Differential algebras of Legendrian links", Invent. Math.
150 (2002), sections 3-4: after the tame change b' = lam * b + v, d a = b' and d b' = 0, and destabilization removes the
pair). Every invariant of semifree DGAs up to quasi-isomorphism over Q is unchanged, in particular the homology of the
cyclic complex LH^cyc. Since lam = +-1, -lam^-1 = -lam and the new differential stays integral.

What changes is the action filtration: substituting v for b can make a word heavier than before, so weights carried
over from the original DGA may have to be raised. Ranks at a fixed weight cap compare only between DGAs filtered by the
same weights, see `carry_weights`. It can also lead from a letter of v back to b. Then the smaller DGA has no action
weights at all, and `cancel` leaves that pair in place.

Do not use the cancelled DGA for augmentations or bilinearized homology: an augmentation of A' pulls back to A, but
counting them needs the change of variables, which is not tracked here. To count augmentations of a
diagram without 1-handles, use DGA.destabilized() of the LCH DGA, which keeps the multiplier that the count needs
(algebra/destabilize.py).
"""
from __future__ import annotations

from collections import defaultdict
from collections.abc import Iterable, Iterator, Sequence
from dataclasses import dataclass, replace
from fractions import Fraction
from typing import Any

from .quiver_dga import Generator, QuiverDGA, _sorted_terms
from .weights import NotActionDecreasing, action_weights, least_weights_above


@dataclass(frozen=True)
class CancelledPair:
    """One cancelled pair: d a = sign * b + (the rest), and b was replaced by `substitution` everywhere."""
    a: str
    b: str
    sign: int                 # lam, the coefficient of b in d a
    substitution: tuple       # pi(b) = -lam * v, as ((coefficient, word of names), ...)


@dataclass(frozen=True)
class CancellationResult:
    """The DGA left after cancelling pairs, the pairs in order, and the action weights carried over to it."""
    dga: QuiverDGA            # the cancelled DGA, generators in their original order
    pairs: tuple              # CancelledPair, in the order they were cancelled
    weights: tuple            # action weights for dga, carried over from the original ones (see carry_weights)
    weights_kept: bool        # True when the original weights were still action-decreasing and were kept unchanged
    original_weights: tuple   # the weights of the original DGA that the search started from

    @property
    def weights_by_name(self) -> dict[str, int]:
        """The carried action weights by generator name."""
        return {g.name: w for g, w in zip(self.dga.generators, self.weights, strict=True)}


def carry_weights(dga: QuiverDGA, initial: Sequence[int]) -> tuple[tuple[int, ...], bool]:
    """Action weights for dga that are pointwise >= `initial`: the least such w with w(c) >= 1 + w(word) for every word
    of d(c). Returns (weights, kept), kept being True when `initial` already works.

    :raises NotActionDecreasing: when dga has no action weights at all
    """
    n = len(dga.generators)
    w = list(initial)
    if len(w) != n:
        raise ValueError(f"{len(w)} initial weights for {n} generators")
    if any(x < 1 for x in w):
        raise ValueError("weights must be positive")
    return least_weights_above(dga, w)


def _find_pairs(names: Iterable[str], degrees: dict[str, int], weights: dict[str, int],
                diff: dict[str, list[tuple[int, tuple[str, ...]]]]
                ) -> Iterator[tuple[str, str, int, list[tuple[int, tuple[str, ...]]]]]:
    """The pairs (a, b, lam, rest) that satisfy the lemma, scanning a by weight (heaviest first) and then by name, and
    the terms of d a in their stored order. diff maps a name to a list of (coefficient, word of names)."""
    for a in sorted(names, key=lambda x: (-weights[x], x)):
        terms = diff[a]
        for coeff, word in terms:
            if len(word) != 1 or coeff not in (1, -1):
                continue
            b = word[0]
            if b == a:
                continue
            rest = [(c, w) for c, w in terms if w != word]
            if any(a in w or b in w for _, w in rest):
                continue
            if any(a in w for _, w in diff[b]):
                continue
            # Degrees always match in a graded DGA; checked so that hand-entered data cannot produce a wrong map
            if degrees[b] != degrees[a] - 1:
                continue
            yield a, b, coeff, rest


def _substitute(terms: list[tuple[Any, tuple[str, ...]]], b: str,
                replacement: Sequence[tuple[int, tuple[str, ...]]]) -> list[tuple[Any, tuple[str, ...]]]:
    """Apply the algebra map b -> replacement (a list of (coefficient, word)) to a list of (coefficient, word), with
    integers or fractions. No sign is needed, since the replacement is homogeneous of the degree of b."""
    if not any(b in word for _, word in terms):
        return terms
    out: defaultdict[tuple[str, ...], Any] = defaultdict(int)
    for coeff, word in terms:
        partial: list[tuple[Any, tuple[str, ...]]] = [(coeff, ())]
        for letter in word:
            if letter == b:
                partial = [(c1 * c2, w1 + w2) for c1, w1 in partial for c2, w2 in replacement]
            else:
                partial = [(c1, w1 + (letter,)) for c1, w1 in partial]
        for c1, w1 in partial:
            out[w1] += c1
    return [(c, w) for w, c in out.items() if c]


def cancel(dga: QuiverDGA, weights: Sequence[int] | None = None, max_pairs: int | None = None) -> CancellationResult:
    """Cancel pairs as in the module docstring until none is left (or max_pairs have been cancelled).

    Pairs are chosen deterministically: candidates a are scanned heaviest first (by the weights carried along), then
    by name; for each, the terms of d a are tried in order and the first term +-b that satisfies the lemma is used. A
    pair is skipped when the DGA without it has no action weights, and tried again after another pair is cancelled.
    The greedy order can miss pairs that another order would find; the result is still quasi-isomorphic.

    :param dga: a QuiverDGA
    :param weights: action weights of dga to start from (default: action_weights(dga))
    :param max_pairs: stop after this many pairs
    :return: CancellationResult; its DGA has been validated (d^2 = 0, degrees, ends)
    :raises NotActionDecreasing: when dga itself has no action weights
    """
    original = tuple(weights) if weights is not None else action_weights(dga)
    names = [g.name for g in dga.generators]
    by_name = {g.name: g for g in dga.generators}
    start = dict(zip(names, original, strict=True))
    weight = dict(start)
    degrees = {g.name: g.degree for g in dga.generators}
    diff = {g.name: [(coeff, tuple(names[i] for i in word)) for coeff, word in dga.differential[c]]
            for c, g in enumerate(dga.generators)}
    alive = list(names)
    carry_weights(dga, original)      # raises when dga has no action weights, so that a failure below is a pair's
    pairs: list[CancelledPair] = []
    while max_pairs is None or len(pairs) < max_pairs:
        for a, b, lam, rest in _find_pairs(alive, degrees, weight, diff):
            replacement = [(-lam * c, w) for c, w in rest]
            left = [x for x in alive if x not in (a, b)]
            # pi(a) = 0; a cannot occur in the substituted words, since v has no a
            new_diff = {x: [(c, w) for c, w in _substitute(diff[x], b, replacement) if a not in w] for x in left}
            try:
                # The new words may be heavier: the least weights above the original ones, for the next choice of pair
                new_weights, _ = carry_weights(_build(dga, by_name, left, new_diff), [start[x] for x in left])
            except NotActionDecreasing:
                continue
            pairs.append(CancelledPair(a=a, b=b, sign=lam, substitution=tuple(replacement)))
            alive, diff, weight = left, new_diff, dict(zip(left, new_weights, strict=True))
            break
        else:
            break

    result = _build(dga, by_name, alive, diff)
    result.validate()
    final, kept = carry_weights(result, [start[x] for x in alive])
    return CancellationResult(dga=result, pairs=tuple(pairs), weights=final, weights_kept=kept,
                              original_weights=original)


def _build(dga: QuiverDGA, by_name: dict[str, Generator], alive: list[str],
           diff: dict[str, list[tuple[int, tuple[str, ...]]]]) -> QuiverDGA:
    gens = tuple(by_name[x] for x in alive)
    index = {x: i for i, x in enumerate(alive)}
    terms = []
    for x in alive:
        collected: defaultdict[tuple[int, ...], int] = defaultdict(int)
        for coeff, word in diff[x]:
            collected[tuple(index[letter] for letter in word)] += coeff
        terms.append(_sorted_terms(collected))
    return QuiverDGA(gens, tuple(terms), dga.n_components)


# ---- acyclicity ----

@dataclass(frozen=True)
class AcyclicityCertificate:
    """Proof that the idempotent e_i of a component is a boundary: e_i = d x with x = sum of coefficient * word.
    Then every class of H(A) that starts or ends at component i is zero (z = e_i z = d(x z) for a cycle z)."""
    component: int
    x: tuple                  # ((Fraction coefficient, word of names), ...), with d x = e_i
    max_weight: int           # the weight cap within which x was found (in the smaller DGA, for lift_certificate)


def _loop_words(dga: QuiverDGA, weights: Sequence[int], component: int, degree: int,
                max_weight: int, max_words: int | None = None) -> list[tuple[int, ...]] | None:
    """Composable words of the given degree and weight <= max_weight that start and end at `component`, or None when
    more than max_words composable words of any degree start there."""
    gens = dga.generators
    n = len(gens)
    followers = dga.followers
    found = []
    n_words = 0

    def extend(word: tuple[int, ...], weight: int, deg: int) -> None:
        nonlocal n_words
        n_words += 1
        if max_words is not None and n_words > max_words:
            return
        last = word[-1]
        if deg == degree and gens[last].bottom == component:
            found.append(word)
        for c in followers[last]:
            w = weight + weights[c]
            if w <= max_weight:
                extend(word + (c,), w, deg + gens[c].degree)

    for first in range(n):
        if gens[first].top == component and weights[first] <= max_weight:
            extend((first,), weights[first], gens[first].degree)
    return None if max_words is not None and n_words > max_words else found


def too_many_loop_words(dga: QuiverDGA, component: int, max_weight: int, max_words: int) -> bool:
    """Whether acyclicity_certificate(dga, max_weight, component=component, max_words=max_words) stops at max_words."""
    return _loop_words(dga, action_weights(dga), component, 1, max_weight, max_words) is None


def _solve(columns: list[dict[Any, int]], target: dict[Any, int]) -> dict[int, Fraction] | None:
    """A rational solution y of sum_j y_j * columns[j] = target, or None. Columns and target are {row: int}."""
    # (lead row, column as {row: Fraction}, combination as {j: Fraction})
    pivots: list[tuple[Any, dict[Any, Fraction], dict[int, Fraction]]] = []
    for j, column in enumerate(columns + [target]):
        col = {i: Fraction(v) for i, v in column.items() if v}
        combo = {j: Fraction(1)}
        for lead, pcol, pcombo in pivots:
            f = col.get(lead)
            if f:
                for i, v in pcol.items():
                    col[i] = col.get(i, 0) - f * v
                    if not col[i]:
                        del col[i]
                for k, v in pcombo.items():
                    combo[k] = combo.get(k, 0) - f * v
        if j == len(columns):
            if col:
                return None
            # target - sum combo_k col_k = 0 with combo[target] = 1
            return {k: -v for k, v in combo.items() if k != j and v}
        if col:
            lead = min(col)
            inv = 1 / col[lead]
            pivots.append((lead, {i: v * inv for i, v in col.items()}, {k: v * inv for k, v in combo.items()}))
    return None


def acyclicity_certificate(dga: QuiverDGA, max_weight: int, weights: Sequence[int] | None = None,
                           component: int | None = None,
                           max_words: int | None = None) -> dict[int, AcyclicityCertificate | None]:
    """Look for x with d x = e_i, for each component i (or only `component`), using composable degree 1 loop words at
    i of weight <= max_weight.

    A generator c with d c = k (a nonzero integer, no other terms) gives x = c / k at once. Otherwise the linear system
    is solved exactly over Q. Finding x proves that every class of H(A) at component i is zero; finding none says
    nothing beyond max_weight.

    :param max_words: give up on a component where more than this many composable words would have to be looked at
    :return: {component: AcyclicityCertificate or None}
    """
    weights = tuple(weights) if weights is not None else action_weights(dga)
    names = [g.name for g in dga.generators]
    components = range(dga.n_components) if component is None else [component]
    out: dict[int, AcyclicityCertificate | None] = {}
    for i in components:
        quick = None
        for c, g in enumerate(dga.generators):
            if g.top == g.bottom == i and len(dga.differential[c]) == 1 and dga.differential[c][0][1] == () \
                    and weights[c] <= max_weight:
                quick = AcyclicityCertificate(i, ((Fraction(1, dga.differential[c][0][0]), (g.name,)),), max_weight)
                break
        if quick is not None:
            out[i] = quick
            continue
        words = _loop_words(dga, weights, i, 1, max_weight, max_words)
        if words is None:
            out[i] = None
            continue
        rows: dict[tuple[int, ...], int] = {(): 0}
        columns = []
        for word in words:
            col = {}
            for w, v in dga.apply_differential(word).items():
                if w not in rows:
                    rows[w] = len(rows)
                col[rows[w]] = v
            columns.append(col)
        solution = _solve(columns, {0: 1})
        if solution is None:
            out[i] = None
        else:
            x = tuple((v, tuple(names[c] for c in words[j])) for j, v in sorted(solution.items()))
            out[i] = AcyclicityCertificate(i, x, max_weight)
    return out


def check_certificate(dga: QuiverDGA, certificate: AcyclicityCertificate) -> bool:
    """Whether x is a sum of loops at the certificate's component i and d x = e_i holds exactly, recomputed from the
    DGA."""
    index = {g.name: c for c, g in enumerate(dga.generators)}
    ends = (certificate.component, certificate.component)
    total: defaultdict[tuple[int, ...], Fraction] = defaultdict(Fraction)
    for coeff, names in certificate.x:
        if not names or any(x not in index for x in names):
            return False
        word = tuple(index[x] for x in names)
        if not dga.is_composable_word(word) or dga.word_ends(word) != ends:
            return False
        for w, v in dga.apply_differential(word).items():
            total[w] += coeff * v
    return {w: v for w, v in total.items() if v} == {(): Fraction(1)}


# A sum of words of names, as {word: coefficient}
_Chain = dict[tuple[str, ...], Fraction]


def lift_certificate(dga: QuiverDGA, cancellation: CancellationResult,
                     certificate: AcyclicityCertificate) -> AcyclicityCertificate:
    """The certificate for dga that comes from one for the smaller DGA cancellation.dga, where cancellation is
    cancel(dga): x' with d'x' = e_i gives x with d x = e_i in dga itself. check_certificate can check it.

    The pairs are put back one at a time, the last one first. In the DGA with the pair (a, b), let B = d a = lam b + v,
    and write b as lam B + pi(b). The words without a and B are those of the smaller DGA, so z = d x' - e_i is a cycle
    in which every word contains a or B. On such words let h replace the first of these letters by a if it is B, as in
    h(u B w) = (-1)^|u| u a w, and give 0 if it is a. Then d h + h d is the identity plus words in which the letters
    before the first a or B weigh less. So z - d(h z) is again such a cycle, with less weight before the first a or B,
    and after finitely many steps nothing is left: z = d y, and x = x' - y.

    :raises ValueError: when certificate is not one for cancellation.dga
    """
    degrees = {g.name: g.degree for g in dga.generators}
    names = [g.name for g in dga.generators]
    diff = {g.name: [(coeff, tuple(names[c] for c in word)) for coeff, word in terms]
            for g, terms in zip(dga.generators, dga.differential, strict=True)}
    stages = []
    for pair in cancellation.pairs:
        stages.append((pair, diff))
        diff = {x: [(c, w) for c, w in _substitute(terms, pair.b, pair.substitution) if pair.a not in w]
                for x, terms in diff.items() if x not in (pair.a, pair.b)}
    x: _Chain = {word: Fraction(coeff) for coeff, word in certificate.x}
    for pair, before in reversed(stages):
        x = _lift_through_pair(x, pair, before, degrees)
    terms = tuple((x[word], word) for word in sorted(x, key=lambda word: (len(word), word)))
    return AcyclicityCertificate(certificate.component, terms, certificate.max_weight)


def _lift_through_pair(x: _Chain, pair: CancelledPair, diff: dict[str, list[tuple[int, tuple[str, ...]]]],
                       degrees: dict[str, int]) -> _Chain:
    """One step of lift_certificate: from x' without the pair to x with it. diff is the differential with the pair."""
    a, b = pair.a, pair.b
    boundary = 'd ' + a        # the letter B; no generator has this name, since names contain no space
    to_boundary = [(pair.sign, (boundary,)), *pair.substitution]
    new_diff = {c: _substitute(terms, b, to_boundary) for c, terms in diff.items() if c not in (a, b)}
    new_diff |= {a: [(1, (boundary,))], boundary: []}
    degrees = {**degrees, boundary: degrees[b]}

    def d(chain: _Chain) -> _Chain:
        out: defaultdict[tuple[str, ...], Fraction] = defaultdict(Fraction)
        for word, value in chain.items():
            sign = 1
            for i, letter in enumerate(word):
                for coeff, w in new_diff[letter]:
                    out[word[:i] + w + word[i + 1:]] += sign * coeff * value
                if degrees[letter] % 2:
                    sign = -sign
        return {w: v for w, v in out.items() if v}

    out = dict(x)
    rest = d(x)
    if rest.pop((), 0) != 1:
        raise ValueError(f"not a certificate of the DGA without {a} and {b}")
    while rest:
        y: _Chain = {}
        for word, value in rest.items():
            first = next((i for i, letter in enumerate(word) if letter in (a, boundary)), None)
            if first is None:
                raise ValueError(f"not a certificate of the DGA without {a} and {b}")
            if word[first] == boundary:
                odd = sum(degrees[letter] for letter in word[:first]) % 2
                y[word[:first] + (a,) + word[first + 1:]] = -value if odd else value
        rest = _difference(rest, d(y))
        out = _difference(out, y)
    # Back from B to b, with B = lam b - lam pi(b)
    from_boundary = [(pair.sign, (b,)), *((-pair.sign * c, w) for c, w in pair.substitution)]
    return {w: v for v, w in _substitute([(v, w) for w, v in out.items()], boundary, from_boundary)}


def _difference(chain: _Chain, other: _Chain) -> _Chain:
    out = dict(chain)
    for word, value in other.items():
        out[word] = out.get(word, Fraction(0)) - value
    return {w: v for w, v in out.items() if v}


def remove_components(dga: QuiverDGA, certificates: Iterable[AcyclicityCertificate]) -> QuiverDGA:
    """The quotient B of the DGA A by the ideal I of all words that visit a certified component. B has the generators
    with neither end on a certified component, and d of B leaves out the words that visit one. The other components are
    renumbered in order.

    A -> B is a quasi-isomorphism over Q, so HH(A) = HH(B). Cut each word of I at its first visit to a certified
    component i, as u v, and filter I by the action weight of u. Since d lowers weights, d only changes v on the graded
    pieces, and they are acyclic: x_i v is a contraction, as d x_i = e_i. So I is acyclic (docs/code_explanation.md,
    section 11.5).

    :raises ValueError: for a certificate that check_certificate refuses
    """
    removed = set()
    for certificate in certificates:
        if not check_certificate(dga, certificate):
            raise ValueError(f"not an acyclicity certificate for component {certificate.component} of this DGA")
        removed.add(certificate.component)
    number = {i: k for k, i in enumerate(i for i in range(dga.n_components) if i not in removed)}
    kept = [c for c, g in enumerate(dga.generators) if g.top in number and g.bottom in number]
    index = {c: k for k, c in enumerate(kept)}
    generators = tuple(replace(dga.generators[c], top=number[dga.generators[c].top],
                               bottom=number[dga.generators[c].bottom]) for c in kept)
    differential = tuple(tuple((coeff, tuple(index[x] for x in word)) for coeff, word in dga.differential[c]
                               if all(x in index for x in word)) for c in kept)
    out = QuiverDGA(generators, differential, len(number))
    out.validate()
    return out
