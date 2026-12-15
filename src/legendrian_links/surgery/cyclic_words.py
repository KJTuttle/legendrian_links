"""Cyclic words: the rotation sign, canonical representatives, bad words and enumeration by degree and weight.

The cyclic complex is spanned by classes of cyclically composable words modulo the rotation
P(c_1 c_2 ... c_m) = (-1)^{|c_1| (|c_2| + ... + |c_m|)} c_2 ... c_m c_1. A class is represented by its least rotation in
index order. A word u^k with |u| odd and k even is bad: P^{|u|} acts on it by -1, so its class is zero.
"""
from __future__ import annotations

from collections.abc import Iterable, Sequence
from fractions import Fraction
from typing import TYPE_CHECKING, Any

if TYPE_CHECKING:
    from legendrian_links.surgery.quiver_dga import QuiverDGA


def rotation_sign(dga: QuiverDGA, word: tuple[int, ...], word_degree: int | None = None) -> int:
    """The sign of P on c_1 ... c_m: (-1)^{|c_1| (|c_2| + ... + |c_m|)}. The only place the sign is written.

    word_degree, the degree |c_1| + ... + |c_m| of the whole word, can be passed to save adding it up again; the
    degree of the rest is then word_degree - |c_1|."""
    if not word:
        return 1
    first = dga.generators[word[0]].degree
    if word_degree is None:
        word_degree = dga.word_degree(word)
    rest = word_degree - first
    return -1 if (first * rest) % 2 else 1


def canonical(dga: QuiverDGA, word: tuple[int, ...]) -> Any:
    """(sign, rep) with [word] = sign * [rep], where rep is the least rotation of word in index order. The sign is 0
    when the class is zero, which happens exactly for bad words."""
    word = tuple(word)
    m = len(word)
    if m == 0:
        raise ValueError("the empty word has no cyclic class")
    best, best_sign = word, 1
    sign, current = 1, word
    # Rotating does not change the degree of the word, so it is added up once
    word_degree = dga.word_degree(word)
    for _r in range(1, m + 1):
        sign *= rotation_sign(dga, current, word_degree)
        current = current[1:] + current[:1]
        if current == word:
            # r is the period; P^r acts on the word by sign, so the class is zero when sign == -1
            if sign == -1:
                return 0, best
            break
        if current < best:
            best, best_sign = current, sign
    return best_sign, best


def is_cyclically_composable(dga: QuiverDGA, word: Sequence[int]) -> bool:
    """Whether the word is composable around the circle, last letter to first included."""
    m = len(word)
    return m > 0 and all(dga.composable(word[i], word[(i + 1) % m]) for i in range(m))


def cyclic_words(dga: QuiverDGA, weights: Sequence[int], degree: int, max_weight: int) -> Any:
    """The canonical representatives of good cyclic words of the given degree and weight <= max_weight, sorted by
    (weight, rep).

    Depth-first search over composable prefixes. A canonical rep starts with its least letter, so every later letter
    has index >= the first. The degree still reachable with the remaining weight is bounded using the largest and
    smallest ratio degree / weight over the generators, which allows chords of negative degree.
    """
    gens = dga.generators
    n = len(gens)
    if n == 0 or max_weight <= 0:
        return ()
    ratios = [Fraction(g.degree, weights[c]) for c, g in enumerate(gens)]
    hi_ratio = max(max(ratios), Fraction(0))
    lo_ratio = min(min(ratios), Fraction(0))
    # The bounds as numerator / denominator (denominator > 0), so reachable compares integers
    hi_num, hi_den = hi_ratio.numerator, hi_ratio.denominator
    lo_num, lo_den = lo_ratio.numerator, lo_ratio.denominator
    followers = dga.followers
    degrees = [g.degree for g in gens]
    found = []

    def reachable(deg: int, weight: int) -> bool:
        """deg + remaining * lo_ratio <= degree <= deg + remaining * hi_ratio, multiplied through by the
        denominators."""
        remaining = max_weight - weight
        gap = degree - deg
        return remaining * lo_num <= gap * lo_den and gap * hi_den <= remaining * hi_num

    def extend(prefix: tuple[int, ...], first: int, weight: int, deg: int) -> None:
        last = prefix[-1]
        if deg == degree and dga.composable(last, first):
            sign, rep = canonical(dga, prefix)
            if sign != 0 and rep == prefix:
                found.append((weight, prefix))
        for c in followers[last]:
            if c < first:
                continue
            w = weight + weights[c]
            if w > max_weight:
                continue
            d = deg + degrees[c]
            if not reachable(d, w):
                continue
            extend(prefix + (c,), first, w, d)

    for first in range(n):
        w = weights[first]
        if w <= max_weight and reachable(degrees[first], w):
            extend((first,), first, w, degrees[first])
    found.sort()
    return tuple(rep for _, rep in found)


def word_counts_by_degree(dga: QuiverDGA, weights: Sequence[int], degrees: Iterable[int],
                          max_weight: int) -> dict[int, int]:
    """{degree: number of good cyclic words of that degree and weight <= max_weight}."""
    return {k: len(cyclic_words(dga, weights, k, max_weight)) for k in degrees}
