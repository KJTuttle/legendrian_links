"""Cyclic words: the rotation sign, canonical representatives, bad words and enumeration by degree and weight.

The cyclic complex is spanned by classes of cyclically composable words modulo the rotation
P(c_1 c_2 ... c_m) = (-1)^{|c_1| (|c_2| + ... + |c_m|)} c_2 ... c_m c_1. A class is represented by its least rotation in
index order. A word u^k with |u| odd and k even is bad: P^{|u|} acts on it by -1, so its class is zero.
"""
from __future__ import annotations

from collections.abc import Iterable, Sequence
from fractions import Fraction
from typing import TYPE_CHECKING, Any, NamedTuple

if TYPE_CHECKING:
    from legendrian_links.surgery.quiver_dga import QuiverDGA


def rotation_sign(dga: QuiverDGA, word: tuple[int, ...], word_degree: int | None = None, letters: int = 1) -> int:
    """The sign of P^letters on c_1 ... c_m, for 0 <= letters <= m: (-1)^{|A| |B|}, where A is the first `letters`
    letters, which go to the end, and B the rest. For one letter this is (-1)^{|c_1| (|c_2| + ... + |c_m|)}. The only
    place the sign is written.

    Only parities matter, so they are added up from dga.parities. word_degree, the degree |c_1| + ... + |c_m| of the
    whole word or any number of the same parity, can be passed to save adding it up again; the degree of the rest is
    then word_degree - |A|."""
    if letters == len(word):
        return 1    # nothing moves
    parity = dga.parities.__getitem__
    first = sum(map(parity, word[:letters]))
    if first % 2 == 0:
        return 1
    if word_degree is None:
        word_degree = sum(map(parity, word))
    return -1 if (word_degree - first) % 2 else 1


class RotationData(NamedTuple):
    """How a word v sits in its rotation class, see rotation_data."""
    sign: int                 # P^r v = sign * rep; 0 when v is bad
    rep: tuple[int, ...]      # the least rotation of v in index order
    r: int                    # the number in 1, ..., period with P^r v = +-rep, so r = period when v is rep
    period: int               # the least n >= 1 such that the rotation of v by n letters is v


def rotation_data(dga: QuiverDGA, word: tuple[int, ...]) -> RotationData:
    """The least rotation of a nonempty closed word, the rotation that leads to it with its sign, and the period.

    For a good word sign is 1 or -1. A bad word has P^period v = -v, so its class is zero and sign is 0, but rep, r and
    period are given for it too. Only the rotations that start with the least letter are compared."""
    m = len(word)
    if m == 0:
        raise ValueError("the empty word has no cyclic class")
    least = min(word)
    rep, first, period = None, 0, m
    for g, c in enumerate(word):
        if c != least:
            continue
        rotated = word[g:] + word[:g]
        if rep is None or rotated < rep:
            rep, first = rotated, g
        elif rotated == rep:
            # The second place where rep starts is one period after the first
            period = g - first
            break
    assert rep is not None  # the least letter is in the word
    r = first or period
    if period < m and rotation_sign(dga, word, letters=period) == -1:
        return RotationData(0, rep, r, period)
    return RotationData(rotation_sign(dga, word, letters=r), rep, r, period)


def canonical(dga: QuiverDGA, word: tuple[int, ...]) -> Any:
    """(sign, rep) with [word] = sign * [rep], where rep is the least rotation of word in index order. The sign is 0
    when the class is zero, which happens exactly for bad words."""
    data = rotation_data(dga, tuple(word))
    return data.sign, data.rep


def is_cyclically_composable(dga: QuiverDGA, word: Sequence[int]) -> bool:
    """Whether the word is composable around the circle, last letter to first included."""
    m = len(word)
    return m > 0 and all(dga.composable(word[i], word[(i + 1) % m]) for i in range(m))


def cyclic_words(dga: QuiverDGA, weights: Sequence[int], degree: int, max_weight: int) -> Any:
    """The canonical representatives of good cyclic words of the given degree and weight <= max_weight, sorted by
    (weight, rep).

    Depth-first search over the composable prenecklaces, the prefixes of least rotations. Let p be the length of the
    longest Lyndon prefix of a prenecklace a_1 ... a_t (a Lyndon word is less than all its other rotations). Then
    a_1 ... a_t b is a prenecklace exactly when b >= a_{t+1-p}, and its longest Lyndon prefix has length p if they are
    equal and t + 1 if b is larger (J. Sawada, Theoret. Comput. Sci. 301 (2003) 477-489, Theorem 1). The word is a
    least rotation exactly when p divides t (the remark after that theorem), and then p is its period. So no rotations
    are compared.

    The degree still reachable with the remaining weight is bounded using the largest and smallest ratio
    degree / weight over the generators, which allows chords of negative degree.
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

    def is_good(word: tuple[int, ...], period: int) -> bool:
        """Whether a least rotation of the wanted degree is good. Only a proper power can be bad."""
        return period == len(word) or rotation_sign(dga, word, degree, period) == 1

    def extend(prefix: tuple[int, ...], lyndon: int, weight: int, deg: int) -> None:
        """Collect the words that start with this prenecklace, whose longest Lyndon prefix has length `lyndon`."""
        length = len(prefix)
        if (deg == degree and length % lyndon == 0 and dga.composable(prefix[-1], prefix[0])
                and is_good(prefix, lyndon)):
            found.append((weight, prefix))
        least = prefix[length - lyndon]     # the least letter that keeps it a prenecklace
        for c in followers[prefix[-1]]:
            if c < least:
                continue
            w = weight + weights[c]
            if w > max_weight:
                continue
            d = deg + degrees[c]
            if not reachable(d, w):
                continue
            extend(prefix + (c,), lyndon if c == least else length + 1, w, d)

    for first in range(n):
        w = weights[first]
        if w <= max_weight and reachable(degrees[first], w):
            extend((first,), 1, w, degrees[first])
    found.sort()
    return tuple(rep for _, rep in found)


def word_counts_by_degree(dga: QuiverDGA, weights: Sequence[int], degrees: Iterable[int],
                          max_weight: int) -> dict[int, int]:
    """{degree: number of good cyclic words of that degree and weight <= max_weight}."""
    return {k: len(cyclic_words(dga, weights, k, max_weight)) for k in degrees}
