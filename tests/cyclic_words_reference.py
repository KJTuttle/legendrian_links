"""The enumeration of cyclic words and rotation_data as they were before surgery/cyclic_words.py generated least
rotations directly: every composable prefix is visited, and every closed word is tested by comparing its rotations. The
code is unchanged and imports nothing from cyclic_words.py, so the tests can compare with it."""
from fractions import Fraction
from typing import NamedTuple


def rotation_sign(dga, word, word_degree: int | None = None, letters: int = 1) -> int:
    """The sign of P^letters on c_1 ... c_m, for 0 <= letters <= m: (-1)^{|A| |B|}, where A is the first `letters`
    letters, which go to the end, and B the rest. For one letter this is (-1)^{|c_1| (|c_2| + ... + |c_m|)}.

    word_degree, the degree |c_1| + ... + |c_m| of the whole word, can be passed to save adding it up again; the
    degree of the rest is then word_degree - |A|."""
    first = dga.word_degree(word[:letters])
    if word_degree is None:
        word_degree = dga.word_degree(word)
    rest = word_degree - first
    return -1 if (first * rest) % 2 else 1


class RotationData(NamedTuple):
    """How a word v sits in its rotation class, see rotation_data."""
    sign: int                 # P^r v = sign * rep; 0 when v is bad
    rep: tuple[int, ...]      # the least rotation of v in index order
    r: int                    # the number in 1, ..., period with P^r v = +-rep, so r = period when v is rep
    period: int               # the least n >= 1 such that the rotation of v by n letters is v


def rotation_data(dga, word) -> RotationData:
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
    word_degree = dga.word_degree(word)
    if period < m and rotation_sign(dga, word, word_degree, period) == -1:
        return RotationData(0, rep, r, period)
    return RotationData(rotation_sign(dga, word, word_degree, r), rep, r, period)


def canonical(dga, word):
    """(sign, rep) with [word] = sign * [rep], where rep is the least rotation of word in index order. The sign is 0
    when the class is zero, which happens exactly for bad words."""
    data = rotation_data(dga, tuple(word))
    return data.sign, data.rep


def cyclic_words(dga, weights, degree: int, max_weight: int):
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
