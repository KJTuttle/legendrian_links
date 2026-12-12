"""Contact homology after Legendrian surgery: combine CH(B^4) and H(LH^cyc) into bounds on CH(X), and the entry point
`compute_surgery_ch`.

By Bourgeois, Ekholm and Eliashberg (arXiv:0911.0026, Theorem 5.2), CH(X) is the homology of CH(B^4) + LH^cyc with
the differential [[d, 0], [delta, d_cyc]], where CH(B^4) is Q in each odd degree >= 3 with zero differential. So

    dim CH_k(X) = h_k + c_k - rank delta_{k+1} - rank delta_k,

with h_k = dim H_k(LH^cyc), c_k = dim CH_k(B^4) and delta_k : CH_k(B^4) -> H_{k-1}(LH^cyc). The connecting map delta
counts holomorphic cylinders and is not computed here, so the result gives the bounds

    h_k + c_k - min(c_{k+1}, h_k) - min(c_k, h_{k-1})  <=  dim CH_k(X)  <=  h_k + c_k,

which agree exactly when delta is forced to vanish.
"""
import re
from dataclasses import dataclass, field
from .cyclic_complex import CyclicComplex
from .necklace import necklace_series, necklace_series_weighted
from .quiver_dga import QuiverDGA
from .sparse_rank import DEFAULT_PRIMES, SparseMatrix, rank_q


def ch_b4_rank(k):
    """dim CH_k(B^4): 1 for odd k >= 3, else 0."""
    return 1 if k >= 3 and k % 2 == 1 else 0


def ch_bounds(k, h, c):
    """(lower, upper) bounds on dim CH_k(X) from h = {k: h_k} (needs k and k - 1) and c = {k: c_k}."""
    upper = h[k] + c[k]
    lower = upper - min(c[k + 1], h[k]) - min(c[k], h[k - 1])
    return lower, upper


@dataclass(frozen=True)
class SurgeryResult:
    degrees: tuple            # the requested degrees
    max_weight: int
    window: int
    h: dict                   # {k: rank of H_k(F_max_weight) -> H_k(F_max_weight + window)}, also for each k - 1
    h_stable: dict            # {k: h[k] equals the persistence rank one window lower}
    h_ranks: dict             # {k: (dim H_k(F_max_weight), rank of H_k(F_{max_weight - window}) -> H_k(F_max_weight),
                              #      h[k])}; with window = 0 the middle one is None
    certified: dict           # {k: every rank behind h[k] was checked exactly over Q}
    c: dict                   # {k: dim CH_k(B^4)}
    ch_bounds: dict           # {k: (lower, upper)} on dim CH_k(X), for the requested degrees
    word_counts: dict         # {(k, cap): number of cyclic words}
    weights: dict             # {generator name: action weight}
    conventions: dict
    necklace: dict = field(default=None)    # {k: number of good cyclic words of degree k, weight <= max_weight}
    warnings: tuple = ()

    def exact(self, k):
        lower, upper = self.ch_bounds[k]
        return lower == upper

    def table(self):
        """One row per requested degree: h_k, whether it looks stable, c_k and the bounds on dim CH_k(X)."""
        header = f"{'k':>3}  {'h_k':>5}  {'stable':>6}  {'c_k':>3}  {'dim CH_k(X)':>11}"
        lines = [f"Cyclic words of action weight <= {self.max_weight}"
                 + (f" (h_k from weight {self.max_weight} to {self.max_weight + self.window}, stability checked "
                    f"against {self.max_weight - self.window} to {self.max_weight})" if self.window else ""),
                 header, '-' * len(header)]
        for k in self.degrees:
            lower, upper = self.ch_bounds[k]
            ch = str(upper) if lower == upper else f"{lower}..{upper}"
            stable = ('yes' if self.h_stable[k] else 'no') if self.window else '-'
            lines.append(f"{k:>3}  {self.h[k]:>5}  {stable:>6}  {self.c[k]:>3}  {ch:>11}")
        lines += self.warnings
        return '\n'.join(lines)

    def to_dict(self):
        return {
            'degrees': list(self.degrees),
            'max_weight': self.max_weight,
            'window': self.window,
            'h': {str(k): v for k, v in sorted(self.h.items())},
            'h_stable': {str(k): v for k, v in sorted(self.h_stable.items())},
            'h_ranks': {str(k): list(v) for k, v in sorted(self.h_ranks.items())},
            'certified': {str(k): v for k, v in sorted(self.certified.items())},
            'c': {str(k): v for k, v in sorted(self.c.items())},
            'ch_bounds': {str(k): list(v) for k, v in sorted(self.ch_bounds.items())},
            'word_counts': {f"{k},{cap}": v for (k, cap), v in sorted(self.word_counts.items())},
            'weights': dict(self.weights),
            'conventions': dict(self.conventions),
            'necklace': None if self.necklace is None else {str(k): v for k, v in sorted(self.necklace.items())},
            'warnings': list(self.warnings),
        }


class _Ranks:
    """Ranks of d_cyc on basis(k, cap), cached, and the persistence ranks built from them."""

    def __init__(self, cx, primes, certify_below):
        self.cx = cx
        self.primes = primes
        self.certify_below = certify_below
        self._rank = {}

    def rank_d(self, k, cap):
        if (k, cap) not in self._rank:
            self._rank[(k, cap)] = rank_q(self.cx.matrix(k, cap), self.primes, self.certify_below)
        return self._rank[(k, cap)]

    def homology(self, k, cap):
        """(dim H_k(F_cap), certified)."""
        a, b = self.rank_d(k, cap), self.rank_d(k + 1, cap)
        return len(self.cx.basis(k, cap)) - a.value - b.value, a.certified and b.certified

    def persistence(self, k, cap, big_cap):
        """(rank of H_k(F_cap) -> H_k(F_big_cap), certified). F_cap is zero for cap < 1."""
        if cap < 1:
            return 0, True
        if big_cap == cap:
            return self.homology(k, cap)
        a, b = self.rank_d(k, cap), self.rank_d(k + 1, big_cap)
        m = self.cx.matrix(k + 1, big_cap)
        high = {i for i, r in enumerate(m.row_labels) if self.cx.weight(r) > cap}
        projected = SparseMatrix([{i: v for i, v in col.items() if i in high} for col in m.columns], m.n_rows)
        p = rank_q(projected, self.primes, self.certify_below)
        value = len(self.cx.basis(k, cap)) - a.value - (b.value - p.value)
        return value, a.certified and b.certified and p.certified


def parse_degrees(text):
    """Parse degrees as the script and the web app take them.

    '0-4' -> [0, 1, 2, 3, 4]; '1,3,5' -> [1, 3, 5]; '-1-2' -> [-1, 0, 1, 2].
    """
    degrees = []
    for part in text.split(','):
        match = re.fullmatch(r'\s*(-?\d+)\s*(?:-\s*(-?\d+)\s*)?', part)
        if match is None:
            raise ValueError(f"bad degree range {part!r}")
        low = int(match.group(1))
        high = int(match.group(2)) if match.group(2) is not None else low
        degrees.extend(range(low, high + 1))
    return sorted(set(degrees))


def compute_surgery_ch(source, degrees, max_weight, window=0, primes=DEFAULT_PRIMES, certify_below=2000,
                       t_value=-1):
    """Bounds on dim CH_k(X) for the 4-manifold X obtained by Legendrian surgery on a link, in the given degrees.

    :param source: a PlatDiagram (converted at t_j = t_value) or a QuiverDGA
    :param degrees: the degrees k to report; h_{k-1} is computed too, since the bounds need it
    :param max_weight: use cyclic words of action weight <= max_weight
    :param window: h_k is the rank of H_k(F_max_weight) -> H_k(F_max_weight + window), where F_W is spanned by the
        words of weight <= W (with window = 0, dim H_k(F_max_weight)). A degree is marked stable when h_k equals the
        same persistence rank one window lower, H_k(F_{max_weight - window}) -> H_k(F_max_weight): evidence that the
        rank has settled, not a proof. With window = 0 no degree is marked stable.
    :param primes: ranks are computed modulo these primes, and the largest is taken
    :param certify_below: matrices with at most this many columns have their rank checked exactly over Q
    :return: SurgeryResult
    """
    dga = source if isinstance(source, QuiverDGA) else QuiverDGA.from_plat_diagram(source, t_value=t_value)
    degrees = tuple(sorted(set(int(k) for k in degrees)))
    if not degrees:
        raise ValueError("no degrees requested")
    if max_weight < 1 or window < 0:
        raise ValueError("max_weight must be positive and window non-negative")
    cx = CyclicComplex(dga)
    ranks = _Ranks(cx, primes, certify_below)
    big = max_weight + window
    needed = sorted(set(degrees) | {k - 1 for k in degrees})

    h, h_stable, h_ranks, certified, word_counts = {}, {}, {}, {}, {}
    for k in needed:
        at_cap, cert = ranks.homology(k, max_weight)
        if window:
            # h_k is the persistence rank: the classes born by max_weight that survive to max_weight + window. The
            # rank of H_k(F_max_weight) alone overcounts, since classes near the cap are killed by heavier words.
            persistent, cert_p = ranks.persistence(k, max_weight, big)
            # The same rank one window lower. dim H_k at either cap is not compared, since it overcounts for the same
            # reason and would mark almost every degree of a real knot unstable.
            previous, cert_prev = ranks.persistence(k, max_weight - window, max_weight)
            cert = cert and cert_p and cert_prev
            h_stable[k] = previous == persistent
        else:
            persistent, previous = at_cap, None
            h_stable[k] = False
        h[k] = persistent
        h_ranks[k] = (at_cap, previous, persistent)
        certified[k] = cert
        for cap in sorted({max_weight} | ({big} if k in degrees else set())):
            word_counts[(k, cap)] = len(cx.basis(k, cap))

    c = {k: ch_b4_rank(k) for k in range(min(needed), max(degrees) + 2)}
    bounds = {k: ch_bounds(k, h, c) for k in degrees}

    if all(g.degree >= 1 for g in dga.generators):
        series = necklace_series(dga, max(degrees))
        necklace = {k: series[k] for k in degrees if k >= 0}
    else:
        counts = necklace_series_weighted(dga, cx.weights, max_weight)
        necklace = {k: counts.get(k, 0) for k in degrees}

    warnings = []
    if window:
        unstable = [k for k in needed if not h_stable[k]]
        if unstable:
            warnings.append(f"h_k differs from its value one window lower (weight {max_weight - window} to "
                            f"{max_weight}) in degrees "
                            f"{', '.join(map(str, unstable))}; those values and the bounds that use them are "
                            "truncation-limited.")
    else:
        warnings.append("window = 0: stability was not checked.")
    uncertified = [k for k in needed if not certified[k]]
    if uncertified:
        warnings.append(f"ranks in degrees {', '.join(map(str, uncertified))} are modulo {len(primes)} primes, not "
                        "certified over Q.")
    if any(not exact for exact in (bounds[k][0] == bounds[k][1] for k in degrees)):
        warnings.append("delta is bounded, not computed, so dim CH_k(X) is an interval where it could be nonzero.")

    conventions = {
        't': t_value if not isinstance(source, QuiverDGA) else 'as given',
        'grading': 'LCHGenerator.grading (|t| = -2 rot = 0)',
        'word rule': 'c1 c2 is composable when bottom(c1) == top(c2)',
        'rotation sign': '(-1)^{|c1| (|c2| + ... + |cm|)}',
        'weights': 'least positive integer action weights; combinatorial, not chord lengths',
        'coefficients': 'Q (ranks modulo primes near 2^31, certified exactly below the column limit)',
    }
    return SurgeryResult(
        degrees=degrees, max_weight=max_weight, window=window, h=h, h_stable=h_stable, h_ranks=h_ranks,
        certified=certified, c=c, ch_bounds=bounds, word_counts=word_counts,
        weights={g.name: w for g, w in zip(dga.generators, cx.weights)}, conventions=conventions,
        necklace=necklace, warnings=tuple(warnings))
