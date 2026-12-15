"""The necklace generating function: the number of good cyclic words in each degree, computed in closed form.

With F[a][b] = the sum of t^{|c|} over chords c with top(c) = a and bottom(c) = b, the generating function of good
cyclic words by degree is

    P(t) = - sum_{d >= 1} (phi(d) / d) log det(I - F((-1)^{d+1} t^d)).

It counts the words, so it equals dim H_k(LH^cyc) when the differential is zero and bounds it otherwise. This module
uses only the generators' degrees and ends, never the differential, so it checks the enumeration in cyclic_words.py
independently.

Power series here are graded by a weight (the action weight, or the degree when every degree is >= 1) and have
coefficients that are Laurent polynomials in t, stored as {degree: Fraction}.
"""
from __future__ import annotations

from collections import defaultdict
from collections.abc import Sequence
from fractions import Fraction
from typing import TYPE_CHECKING, Any

if TYPE_CHECKING:
    from legendrian_links.surgery.quiver_dga import QuiverDGA


def _totient(n: int) -> int:
    result, m, p = n, n, 2
    while p * p <= m:
        if m % p == 0:
            while m % p == 0:
                m //= p
            result -= result // p
        p += 1
    if m > 1:
        result -= result // m
    return result


# ---- series graded by weight 0..W, each coefficient a dict {degree: Fraction} ----

def _poly_mul(a: dict[int, Fraction], b: dict[int, Fraction]) -> dict[int, Fraction]:
    out: defaultdict[int, Fraction] = defaultdict(Fraction)
    for i, x in a.items():
        for j, y in b.items():
            out[i + j] += x * y
    return {k: v for k, v in out.items() if v}


def _poly_add(a: dict[int, Fraction], b: dict[int, Fraction], scale: int | Fraction = 1) -> dict[int, Fraction]:
    out = dict(a)
    for k, v in b.items():
        out[k] = out.get(k, Fraction(0)) + scale * v
        if not out[k]:
            del out[k]
    return out


def _series_mul(a: list[dict[int, Fraction]], b: list[dict[int, Fraction]], top: int) -> list[dict[int, Fraction]]:
    out: list[dict[int, Fraction]] = [{} for _ in range(top + 1)]
    for i in range(top + 1):
        if not a[i]:
            continue
        for j in range(top + 1 - i):
            if b[j]:
                out[i + j] = _poly_add(out[i + j], _poly_mul(a[i], b[j]))
    return out


def _series_sub(a: list[dict[int, Fraction]], b: list[dict[int, Fraction]], top: int) -> list[dict[int, Fraction]]:
    return [_poly_add(a[i], b[i], -1) for i in range(top + 1)]


def _one(top: int) -> list[dict[int, Fraction]]:
    return [{0: Fraction(1)}] + [{} for _ in range(top)]


def _zero(top: int) -> list[dict[Any, Any]]:
    return [{} for _ in range(top + 1)]


def _series_inverse(a: list[dict[int, Fraction]], top: int) -> list[dict[int, Fraction]]:
    """1 / a for a series whose weight-0 part is the constant 1."""
    if a[0] != {0: Fraction(1)}:
        raise ValueError("can only invert a series with constant term 1 in weight 0")
    inv = _one(top)
    for w in range(1, top + 1):
        acc: dict[int, Fraction] = {}
        for i in range(1, w + 1):
            if a[i] and inv[w - i]:
                acc = _poly_add(acc, _poly_mul(a[i], inv[w - i]))
        inv[w] = {k: -v for k, v in acc.items()}
    return inv


def _series_log(a: list[dict[int, Fraction]], top: int) -> list[dict[int, Fraction]]:
    """log a = sum_{k >= 1} (-1)^{k+1} (a - 1)^k / k for a series with constant term 1 in weight 0."""
    u = _series_sub(a, _one(top), top)
    result = _zero(top)
    power = _one(top)
    for k in range(1, top + 1):
        power = _series_mul(power, u, top)
        if not any(power):
            break
        sign = Fraction(1 if k % 2 else -1, k)
        result = [_poly_add(result[i], power[i], sign) for i in range(top + 1)]
    return result


def _det(matrix: list[list[list[dict[int, Fraction]]]], top: int) -> list[dict[int, Fraction]]:
    """The determinant of a square matrix of series, by elimination; the diagonal must have weight-0 part 1 and the
    off-diagonal entries weight-0 part 0, which elimination preserves."""
    m = [row[:] for row in matrix]
    n = len(m)
    det = _one(top)
    for i in range(n):
        pivot_inv = _series_inverse(m[i][i], top)
        det = _series_mul(det, m[i][i], top)
        for j in range(i + 1, n):
            if not any(m[j][i]):
                continue
            factor = _series_mul(m[j][i], pivot_inv, top)
            for k in range(i, n):
                m[j][k] = _series_sub(m[j][k], _series_mul(factor, m[i][k], top), top)
    return det


def _counts(dga: QuiverDGA, weights: Sequence[int], max_weight: int) -> dict[tuple[int, int], int]:
    """{(degree, weight): number of good cyclic words} for weight <= max_weight."""
    top = max_weight
    if any(w < 1 for w in weights):
        raise ValueError("weights must be positive")
    total = _zero(top)
    n = dga.n_components
    for d in range(1, top + 1):
        coefficient = Fraction(_totient(d), d)
        matrix = [[_one(top) if a == b else _zero(top) for b in range(n)] for a in range(n)]
        for c, g in enumerate(dga.generators):
            w = d * weights[c]
            if w > top:
                continue
            sign = -1 if ((d + 1) * g.degree) % 2 else 1
            entry = matrix[g.top][g.bottom]
            entry[w] = _poly_add(entry[w], {d * g.degree: Fraction(-sign)})      # I - F(...)
        log_det = _series_log(_det(matrix, top), top)
        total = [_poly_add(total[i], log_det[i], -coefficient) for i in range(top + 1)]
    out = {}
    for w in range(top + 1):
        for k, v in total[w].items():
            if v.denominator != 1:
                raise ArithmeticError(f"non-integer count {v} in degree {k}, weight {w}")
            if v:
                out[(k, w)] = int(v)
    return out


def necklace_series(dga: QuiverDGA, max_degree: int) -> list[int]:
    """[number of good cyclic words of degree k for k = 0, ..., max_degree]. Needs every chord degree >= 1, so that
    each degree has finitely many words; otherwise use necklace_series_weighted."""
    if any(g.degree < 1 for g in dga.generators):
        raise ValueError("necklace_series needs every chord degree >= 1; use necklace_series_weighted instead")
    counts = _counts(dga, [g.degree for g in dga.generators], max_degree)
    return [counts.get((k, k), 0) for k in range(max_degree + 1)]


def necklace_series_weighted(dga: QuiverDGA, weights: tuple[int, ...], max_weight: int) -> dict[int, int]:
    """{degree: number of good cyclic words of that degree and weight <= max_weight}, for any chord degrees."""
    out: defaultdict[int, int] = defaultdict(int)
    for (k, _), v in _counts(dga, weights, max_weight).items():
        out[k] += v
    return dict(out)
