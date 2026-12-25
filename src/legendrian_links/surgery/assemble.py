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
from __future__ import annotations

import math
import re
from collections.abc import Iterable, Sequence
from dataclasses import dataclass, field, replace
from typing import TYPE_CHECKING, Any

from .cancel import (
    AcyclicityCertificate,
    acyclicity_certificate,
    cancel,
    lift_certificate,
    remove_components,
    too_many_loop_words,
)
from .cyclic_complex import CyclicComplex
from .groups import FreeAbelianGroup
from .hochschild import HochschildComplex
from .laurent import LaurentDGA, LaurentHochschildComplex, cancel_units
from .necklace import necklace_series, necklace_series_weighted
from .one_relator import one_relator_prediction, one_relator_shape
from .quiver_dga import QuiverDGA
from .rotation_complex import RotationComplex
from .sparse_rank import DEFAULT_CERTIFY_BELOW, DEFAULT_PRIMES, FilteredRanks
from .weights import action_weights

if TYPE_CHECKING:
    from legendrian_links.plat_diagram import PlatDiagram

WORD_RULE = 'c1 c2 is composable when bottom(c1) == top(c2)'
# compute_symplectic_homology looks for acyclicity certificates of components among words of at most this weight,
# and at each weight only while there are at most CERTIFICATE_MAX_WORDS words to look at. This keeps the search under
# about a second; acyclicity_certificate has no such limit. The result says where a search stopped at the limit.
DEFAULT_CERTIFICATE_WEIGHT = 8
CERTIFICATE_MAX_WORDS = 1000
# The values of the argument basis of compute_symplectic_homology, with the complex that each one uses
_COMPLEX_CONVENTIONS = {
    'words': 'small Hochschild complex from the bimodule resolution (hochschild.py), with the empty loops t_i',
    'classes': 'one plain and one marked cell for each rotation class of words (rotation_complex.py), with the empty '
               'loops t_i',
}


def ch_b4_rank(k: int) -> int:
    """dim CH_k(B^4): 1 for odd k >= 3, else 0."""
    return 1 if k >= 3 and k % 2 == 1 else 0


def ch_bounds(k: int, h: dict[int, int], c: dict[int, int]) -> tuple[int, int]:
    """(lower, upper) bounds on dim CH_k(X) from h = {k: h_k} (needs k and k - 1) and c = {k: c_k}."""
    upper = h[k] + c[k]
    lower = upper - min(c[k + 1], h[k]) - min(c[k], h[k - 1])
    return lower, upper


@dataclass(frozen=True)
class SurgeryResult:
    """What compute_surgery_ch found. Keys k are degrees; h, h_stable, h_ranks and certified also hold each k - 1."""
    degrees: tuple            # the requested degrees
    max_weight: int
    window: int
    h: dict                   # {k: rank of H_k(F_max_weight) -> H_k(F_max_weight + window)}, also for each k - 1
    h_stable: dict            # {k: h[k] equals the persistence rank one window lower}
    h_ranks: dict             # {k: (dim H_k(F_max_weight), rank of H_k(F_{max_weight - window}) -> H_k(F_max_weight),
                              #      h[k])}; the middle one is None when stability was not checked
    certified: dict           # {k: every rank behind h[k] was checked exactly over Q}
    c: dict                   # {k: dim CH_k(B^4)}
    ch_bounds: dict           # {k: (lower, upper)} on dim CH_k(X), for the requested degrees
    word_counts: dict         # {(k, cap): number of cyclic words}
    weights: dict             # {generator name: action weight}
    conventions: dict
    necklace: dict | None = field(default=None)    # {k: number of good cyclic words of degree k, weight <= max_weight}
    warnings: tuple = ()
    cancelled: tuple = ()     # with simplify=True, the cancelled pairs (a, b) by name, in order

    def exact(self, k: int) -> bool:
        """Whether the lower and upper bounds on dim CH_k(X) agree."""
        lower, upper = self.ch_bounds[k]
        return lower == upper

    def table(self) -> str:
        """One row per requested degree: h_k, whether it looks stable, c_k and the bounds on dim CH_k(X)."""
        header = f"{'k':>3}  {'h_k':>5}  {'stable':>6}  {'c_k':>3}  {'dim CH_k(X)':>11}"
        checked = _stability_is_checked(self.max_weight, self.window)
        lines = [f"Cyclic words of action weight <= {self.max_weight}"
                 + (f" (h_k from weight {self.max_weight} to {self.max_weight + self.window}"
                    + (f", stability checked against {self.max_weight - self.window} to {self.max_weight}"
                       if checked else '') + ')' if self.window else ""),
                 header, '-' * len(header)]
        for k in self.degrees:
            lower, upper = self.ch_bounds[k]
            ch = str(upper) if lower == upper else f"{lower}..{upper}"
            stable = ('yes' if self.h_stable[k] else 'no') if checked else '-'
            lines.append(f"{k:>3}  {self.h[k]:>5}  {stable:>6}  {self.c[k]:>3}  {ch:>11}")
        lines += self.warnings
        return '\n'.join(lines)

    def to_dict(self) -> dict[str, Any]:
        """The result as a JSON-ready dict."""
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
            'cancelled': [list(pair) for pair in self.cancelled],
        }


def parse_degrees(text: str) -> list[int]:
    """Parse degrees as the script and the web app take them.

    '0-4' -> [0, 1, 2, 3, 4]; '1,3,5' -> [1, 3, 5]; '-1-2' -> [-1, 0, 1, 2].
    """
    degrees: list[int] = []
    for part in text.split(','):
        match = re.fullmatch(r'\s*(-?\d+)\s*(?:-\s*(-?\d+)\s*)?', part)
        if match is None:
            raise ValueError(f"bad degree range {part!r}")
        low = int(match.group(1))
        high = int(match.group(2)) if match.group(2) is not None else low
        degrees.extend(range(low, high + 1))
    return sorted(set(degrees))


def _simplified(
    dga: QuiverDGA, simplify: bool
) -> tuple[QuiverDGA, None, tuple[()]] | tuple[QuiverDGA, tuple[int, ...], tuple[tuple[str, str], ...]]:
    """(dga, weights, cancelled pairs by name): with simplify, the DGA after cancel() with its carried-over weights;
    otherwise dga itself, weights None (the least action weights) and no pairs."""
    if not simplify:
        return dga, None, ()
    cancellation = cancel(dga)
    return cancellation.dga, cancellation.weights, tuple((pair.a, pair.b) for pair in cancellation.pairs)


def _checked_degrees(degrees: Iterable[int], max_weight: int, window: int) -> tuple[int, ...]:
    """The requested degrees, sorted without repeats, after checking the degrees, cap and window."""
    degrees = tuple(sorted({int(k) for k in degrees}))
    if not degrees:
        raise ValueError("no degrees requested")
    if max_weight < 1 or window < 0:
        raise ValueError("max_weight must be positive and window non-negative")
    return degrees


def _stability_is_checked(max_weight: int, window: int) -> bool:
    """Whether a rank is compared with the same rank one window lower. With window >= max_weight, no word would be left
    there to compare with."""
    return 0 < window < max_weight


def _stability_warning(max_weight: int, window: int) -> list[str]:
    """A warning when window > 0 and stability was not checked."""
    if not window or _stability_is_checked(max_weight, window):
        return []
    return ["window >= max_weight: stability was not checked, since no words are left one window lower."]


def _persistence_ranks(
    cx: HochschildComplex | RotationComplex | CyclicComplex | LaurentHochschildComplex,
    ranks: FilteredRanks,
    needed: Sequence[int],
    reported: tuple[int, ...],
    max_weight: int,
    window: int,
) -> tuple[dict, ...]:
    """The ranks behind a result, for each degree k in `needed`, as the dicts (h, h_stable, h_ranks, certified,
    word_counts) described in SurgeryResult. Basis sizes are counted at max_weight, and also at max_weight + window
    for the degrees in `reported`.

    :param cx: the filtered complex, with basis(k, cap)
    :param ranks: a FilteredRanks of cx
    """
    big = max_weight + window
    # Reduce each differential once, from the top degree down so that each one clears the next (FilteredRanks): d_k
    # is needed at max_weight + window when it is the d_{j+1} of a needed degree j, and otherwise at max_weight.
    caps = dict.fromkeys(needed, max_weight)
    caps.update({k + 1: big for k in needed})
    ranks.prepare(caps)
    h: dict[int, int] = {}
    h_stable: dict[int, bool] = {}
    h_ranks: dict[int, tuple[int, int | None, int]] = {}
    certified: dict[int, bool] = {}
    word_counts: dict[Any, Any] = {}
    for k in needed:
        at_cap = ranks.homology(k, max_weight)
        # h_k is the persistence rank: the classes born by max_weight that survive to max_weight + window. The rank of
        # H_k(F_max_weight) alone overcounts, since classes near the cap are killed by heavier words.
        persistent = ranks.persistence(k, max_weight, big) if window else at_cap
        if _stability_is_checked(max_weight, window):
            # The same rank one window lower. dim H_k at either cap is not compared, since it overcounts for the same
            # reason and would mark almost every degree of a real knot unstable.
            previous = ranks.persistence(k, max_weight - window, max_weight)
            h_stable[k] = previous.value == persistent.value
            certified[k] = at_cap.certified and persistent.certified and previous.certified
            h_ranks[k] = (at_cap.value, previous.value, persistent.value)
        else:
            h_stable[k] = False
            certified[k] = at_cap.certified and persistent.certified
            h_ranks[k] = (at_cap.value, None, persistent.value)
        h[k] = persistent.value
        for cap in sorted({max_weight} | ({big} if k in reported else set())):
            word_counts[(k, cap)] = len(cx.basis(k, cap))
    return h, h_stable, h_ranks, certified, word_counts


def _uncertified_warning(degrees: Sequence[int], certified: dict[int, bool], primes: tuple[int, int]) -> list[Any]:
    """A one-item list warning about the degrees whose ranks were not checked over Q, or an empty list."""
    uncertified = [k for k in degrees if not certified[k]]
    if not uncertified:
        return []
    return [f"ranks in degrees {', '.join(map(str, uncertified))} are modulo {len(primes)} primes, not certified "
            "over Q."]


def _weights_convention(simplify: bool) -> str:
    return ('least positive integer action weights; combinatorial, not chord lengths'
            + ('; after cancelling, the least weights at or above the original ones' if simplify else ''))


def _coefficients_convention(primes: tuple[int, int], certify_below: int) -> str:
    return (f'Q (ranks modulo the primes {tuple(primes)}, recomputed exactly over Q for matrices with at most '
            f'{certify_below} columns)')


def compute_surgery_ch(
    source: QuiverDGA | PlatDiagram,
    degrees: Iterable[int],
    max_weight: int,
    window: int = 0,
    primes: tuple[int, int] = DEFAULT_PRIMES,
    certify_below: int = DEFAULT_CERTIFY_BELOW,
    t_value: int = -1,
    simplify: bool = False,
) -> SurgeryResult:
    """Bounds on dim CH_k(X) for the 4-manifold X obtained by Legendrian surgery on a link, in the given degrees.

    :param source: a PlatDiagram (converted at t_j = t_value) or a QuiverDGA
    :param degrees: the degrees k to report; h_{k-1} is computed too, since the bounds need it
    :param max_weight: use cyclic words of action weight <= max_weight
    :param window: h_k is the rank of H_k(F_max_weight) -> H_k(F_max_weight + window), where F_W is spanned by the
        words of weight <= W (with window = 0, dim H_k(F_max_weight)). A degree is marked stable when h_k equals the
        same persistence rank one window lower, H_k(F_{max_weight - window}) -> H_k(F_max_weight): evidence that the
        rank has settled, not a proof. With window = 0 or window >= max_weight no degree is marked stable.
    :param primes: ranks are computed modulo these primes, and the largest is taken
    :param certify_below: matrices with at most this many columns have their rank checked exactly over Q
    :param simplify: first cancel pairs of generators (cancel.py). The homology of LH^cyc is unchanged, but the words
        and their weights are those of the smaller DGA, with weights carried over from the original ones (raised where
        a substitution needs it), so ranks at a finite cap can differ from the unsimplified ones until both settle
    :return: SurgeryResult
    """
    dga = source if isinstance(source, QuiverDGA) else QuiverDGA.from_plat_diagram(source, t_value=t_value)
    dga, weights, cancelled = _simplified(dga, simplify)
    degrees = _checked_degrees(degrees, max_weight, window)
    cx = CyclicComplex(dga, weights)
    needed = sorted(set(degrees) | {k - 1 for k in degrees})
    h, h_stable, h_ranks, certified, word_counts = _persistence_ranks(
        cx, FilteredRanks(cx, primes, certify_below), needed, degrees, max_weight, window)

    c = {k: ch_b4_rank(k) for k in range(min(needed), max(degrees) + 2)}
    bounds = {k: ch_bounds(k, h, c) for k in degrees}

    if all(g.degree >= 1 for g in dga.generators):
        series = necklace_series(dga, max(degrees))
        necklace = {k: series[k] for k in degrees if k >= 0}
    else:
        counts = necklace_series_weighted(dga, cx.weights, max_weight)
        necklace = {k: counts.get(k, 0) for k in degrees}

    warnings = []
    if _stability_is_checked(max_weight, window):
        unstable = [k for k in needed if not h_stable[k]]
        if unstable:
            warnings.append(f"h_k differs from its value one window lower (weight {max_weight - window} to "
                            f"{max_weight}) in degrees "
                            f"{', '.join(map(str, unstable))}; those values and the bounds that use them are "
                            "truncation-limited.")
    elif not window:
        warnings.append("window = 0: stability was not checked.")
    warnings += _stability_warning(max_weight, window)
    warnings += _uncertified_warning(needed, certified, primes)
    if any(lower != upper for lower, upper in bounds.values()):
        warnings.append("delta is bounded, not computed, so dim CH_k(X) is an interval where it could be nonzero.")

    conventions = {
        't': t_value if not isinstance(source, QuiverDGA) else 'as given',
        'grading': 'LCHGenerator.grading (|t| = -2 rot = 0)',
        'word rule': WORD_RULE,
        'rotation sign': '(-1)^{|c1| (|c2| + ... + |cm|)}',
        'weights': _weights_convention(simplify),
        'coefficients': _coefficients_convention(primes, certify_below),
    }
    return SurgeryResult(
        degrees=degrees, max_weight=max_weight, window=window, h=h, h_stable=h_stable, h_ranks=h_ranks,
        certified=certified, c=c, ch_bounds=bounds, word_counts=word_counts,
        weights={g.name: w for g, w in zip(dga.generators, cx.weights, strict=True)}, conventions=conventions,
        necklace=necklace, warnings=tuple(warnings), cancelled=cancelled)


@dataclass(frozen=True)
class GrowthFit:
    """Least-squares fits of log r(W) against log W (slope = polynomial degree) and against W (slope = exponential
    rate), over the caps with r(W) > 0. These are estimates from finitely many caps, not proofs."""
    caps: tuple
    ranks: tuple
    poly_degree: float
    poly_residual: float      # root mean square residual of the log-log fit
    exp_rate: float
    exp_residual: float       # root mean square residual of the log-linear fit

    def likely(self) -> str:
        """'polynomial' or 'exponential', when the residual of that fit is less than a third of the other's, and
        'undecided' otherwise. With one or two caps in the fit it is always 'undecided', since two points lie on a
        curve of both kinds. Equal ranks are 'polynomial', of degree 0."""
        if len(self.caps) < 3:
            return 'undecided'
        if len(set(self.ranks)) == 1 or 3 * self.poly_residual < self.exp_residual:
            return 'polynomial'
        return 'exponential' if 3 * self.exp_residual < self.poly_residual else 'undecided'


def growth_profile(
    source: QuiverDGA,
    caps: list[int],
    degrees: Iterable[int],
    factor: int = 2,
    simplify: bool = False,
    t_value: int = -1,
    primes: tuple[int, int] = DEFAULT_PRIMES,
    certify_below: int = DEFAULT_CERTIFY_BELOW,
) -> dict[int, int]:
    """r(W) = sum over the given degrees k of rank(H_k(F_W) -> H_k(F_{factor * W})) for the cyclic complex LH^cyc,
    for each cap W. This is the quantity whose growth in W McLean's growth rate measures (arXiv:1011.2542, for SH);
    the weights are within constant factors of the true action, so the polynomial degree or exponential type of r is
    meaningful, while the values themselves are not invariants.

    :param degrees: the degrees to sum over; they must include every degree where the persistence rank is nonzero for
        the result to mean anything
    :return: {W: r(W)}
    """
    dga = source if isinstance(source, QuiverDGA) else QuiverDGA.from_plat_diagram(source, t_value=t_value)
    dga, weights, _ = _simplified(dga, simplify)
    if factor < 1:
        raise ValueError("factor must be at least 1")
    degrees = list(degrees)
    ranks = FilteredRanks(CyclicComplex(dga, weights), primes, certify_below)
    if caps:
        # One reduction per differential at the largest caps serves every smaller cap.
        top = max(caps)
        prepared = dict.fromkeys(degrees, top)
        prepared.update({k + 1: int(factor * top) for k in degrees})
        ranks.prepare(prepared)
    return {cap: sum(ranks.persistence(k, cap, int(factor * cap)).value for k in degrees) for cap in sorted(caps)}


def _least_squares(xs: list[int | float], ys: list[float]) -> tuple[float, float]:
    n = len(xs)
    mx, my = sum(xs) / n, sum(ys) / n
    sxx = sum((x - mx) ** 2 for x in xs)
    slope = sum((x - mx) * (y - my) for x, y in zip(xs, ys, strict=True)) / sxx
    intercept = my - slope * mx
    residual = math.sqrt(sum((y - intercept - slope * x) ** 2 for x, y in zip(xs, ys, strict=True)) / n)
    return slope, residual


def fit_growth(profile: dict[int, int]) -> GrowthFit:
    """Fit a growth_profile {W: r(W)}. The caps with r(W) = 0 are left out, since log 0 is not defined, and at least two
    others are needed. The caps of the result are those that were used."""
    points = [(cap, r) for cap, r in sorted(profile.items()) if r > 0]
    if len(points) < 2:
        raise ValueError("need at least two caps with a nonzero rank")
    caps, ranks = zip(*points, strict=True)
    log_r = [math.log(r) for r in ranks]
    poly, poly_res = _least_squares([math.log(c) for c in caps], log_r)
    rate, exp_res = _least_squares(list(caps), log_r)
    return GrowthFit(caps=tuple(caps), ranks=tuple(ranks), poly_degree=poly, poly_residual=poly_res, exp_rate=rate,
                     exp_residual=exp_res)


@dataclass(frozen=True)
class SymplecticResult:
    """What compute_symplectic_homology found. Keys j are degrees of LH^Ho = HH(A); SH^{2 - j}(X) is the same group."""
    degrees: tuple            # the requested degrees j
    max_weight: int
    window: int
    h: dict                   # {j: rank of H_j(F_max_weight) -> H_j(F_max_weight + window)}
    h_stable: dict            # {j: h[j] equals the persistence rank one window lower}
    h_ranks: dict             # {j: (dim H_j(F_max_weight), rank one window lower or None if not checked, h[j])}
    certified: dict           # {j: every rank behind h[j] was checked exactly over Q}
    sh_degree: dict           # {j: 2 - j}, the cohomological degree of SH^*(X) that LH^Ho_j computes
    word_counts: dict         # {(j, cap): number of basis elements}
    weights: dict             # {generator name: action weight}
    conventions: dict
    warnings: tuple = ()
    cancelled: tuple = ()     # with simplify=True, the cancelled pairs (a, b) by name, in order
    handle_levels: int | None = None  # for diagrams with 1-handles, the levels p <= handle_levels of c^p_ij used
    handle_model: str | None = None  # for diagrams with 1-handles: 'truncation', 'etgu-lekili' or 'laurent'
    loop_class: tuple | None = None  # with handle_model='laurent', the loop class in Z^{handles} computed (None: all)
    conjugacy_class: str | None = None  # with handle_model='laurent', the class of pi_1(X) computed, as a word
    predicted: dict | None = None  # {j: rank over Q} from group homology for a one-relator DGA (one_relator.py)
    # The AcyclicityCertificates of the components removed first (cancel.remove_components), in that order and with the
    # component numbers of the input. Each holds in the DGA that is left after the earlier rounds of removals.
    removed: tuple = ()
    acyclic: tuple = ()  # the same as removed when no component is left, which proves that every rank is 0
    # The components, numbered as in the input, where the search for a certificate stopped before certificate_weight
    # because there were too many words, so that it can have missed one
    search_stopped: tuple = ()

    def table(self) -> str:
        """One row per requested degree: j, the SH degree 2 - j, the rank, whether it looks stable, and the predicted
        rank when there is one."""
        header = f"{'j':>3}  {'SH^':>4}  {'rank':>5}  {'stable':>6}" + (f"  {'predicted':>9}" if self.predicted else '')
        if self.acyclic:
            rows = [f"{j:>3}  {self.sh_degree[j]:>4}  {self.h[j]:>5}  {'proven':>6}" for j in self.degrees]
            return '\n'.join(['Symplectic homology of an acyclic DGA', header, '-' * len(header), *rows,
                              *self.warnings])
        checked = _stability_is_checked(self.max_weight, self.window)
        lines = [f"Hochschild complex, action weight <= {self.max_weight}"
                 + (f" (rank from weight {self.max_weight} to {self.max_weight + self.window}"
                    + (f", stability checked against {self.max_weight - self.window} to {self.max_weight}"
                       if checked else '') + ')' if self.window else ""),
                 header, '-' * len(header)]
        for j in self.degrees:
            stable = ('yes' if self.h_stable[j] else 'no') if checked else '-'
            lines.append(f"{j:>3}  {self.sh_degree[j]:>4}  {self.h[j]:>5}  {stable:>6}"
                         + (f"  {self.predicted[j]:>9}" if self.predicted else ''))
        lines += self.warnings
        return '\n'.join(lines)

    def to_dict(self) -> dict[str, Any]:
        """The result as a JSON-ready dict."""
        return {
            'degrees': list(self.degrees),
            'max_weight': self.max_weight,
            'window': self.window,
            'h': {str(k): v for k, v in sorted(self.h.items())},
            'h_stable': {str(k): v for k, v in sorted(self.h_stable.items())},
            'h_ranks': {str(k): list(v) for k, v in sorted(self.h_ranks.items())},
            'certified': {str(k): v for k, v in sorted(self.certified.items())},
            'sh_degree': {str(k): v for k, v in sorted(self.sh_degree.items())},
            'word_counts': {f"{k},{cap}": v for (k, cap), v in sorted(self.word_counts.items())},
            'weights': dict(self.weights),
            'conventions': dict(self.conventions),
            'warnings': list(self.warnings),
            'cancelled': [list(pair) for pair in self.cancelled],
            'handle_levels': self.handle_levels,
            'handle_model': self.handle_model,
            'loop_class': list(self.loop_class) if self.loop_class is not None else None,
            'conjugacy_class': self.conjugacy_class,
            'predicted': {str(k): v for k, v in sorted(self.predicted.items())} if self.predicted else None,
            'search_stopped': list(self.search_stopped),
            **{key: [{'component': c.component, 'x': [[str(v), list(word)] for v, word in c.x]} for c in certificates]
               for key, certificates in (('removed', self.removed), ('acyclic', self.acyclic))},
        }


def _lightest_certificate(dga: QuiverDGA, component: int, certificate_weight: int) -> AcyclicityCertificate | None:
    """A certificate for the component among words of weight at most certificate_weight, trying small weights first."""
    found = (acyclicity_certificate(dga, w, component=component, max_words=CERTIFICATE_MAX_WORDS)[component]
             for w in range(1, certificate_weight + 1))
    return next((c for c in found if c is not None), None)


def _certificates(dga: QuiverDGA, certificate_weight: int) -> tuple[list[AcyclicityCertificate], list[int]]:
    """(certificates, stopped): a certificate for each component where one is found, first in dga itself and then in
    the smaller DGA that cancel() gives, where it is often a single generator; and the components without one where the
    second search stopped at CERTIFICATE_MAX_WORDS words. Every certificate is one for dga (lift_certificate)."""
    if certificate_weight < 1:
        return [], []
    found, stopped = [], []
    smaller = cancel(dga)
    for i in range(dga.n_components):
        certificate = _lightest_certificate(dga, i, certificate_weight)
        if certificate is None and smaller.pairs:
            certificate = _lightest_certificate(smaller.dga, i, certificate_weight)
            if certificate is not None:
                certificate = lift_certificate(dga, smaller, certificate)
        if certificate is not None:
            found.append(certificate)
        elif too_many_loop_words(smaller.dga, i, certificate_weight, CERTIFICATE_MAX_WORDS):
            stopped.append(i)
    return found, stopped


def _without_certified_components(
    dga: QuiverDGA, certificate_weight: int
) -> tuple[QuiverDGA, tuple[AcyclicityCertificate, ...], tuple[int, ...]]:
    """Remove the components with a certificate, and repeat until no component has one, since removing one can make
    another's certificate lighter. Returns the DGA that is left, with the same HH, the certificates in the order of
    removal, and the components that are left where the last search stopped early (_certificates), all with the
    component numbers of the input. For a diagram with 1-handles, dga may be a truncation of the whole DGA: it is a
    sub-DGA, so d x = e_i holds in the whole DGA too."""
    numbers = list(range(dga.n_components))
    removed: list[AcyclicityCertificate] = []
    while True:
        found, stopped = _certificates(dga, certificate_weight)
        if not found:
            return dga, tuple(removed), tuple(numbers[i] for i in stopped)
        dga = remove_components(dga, found)
        removed += [replace(c, component=numbers[c.component]) for c in found]
        gone = {c.component for c in found}
        numbers = [i for k, i in enumerate(numbers) if k not in gone]


def _component_list(components: Iterable[int]) -> str:
    """'component 0' or 'components 0, 2', for a warning."""
    numbers = sorted(components)
    return f"component{'s' if len(numbers) > 1 else ''} {', '.join(map(str, numbers))}"


def _stopped_search_warning(stopped: Sequence[int], h: dict[int, int], h_stable: dict[int, bool]) -> list[str]:
    """A warning about the components in stopped (SymplecticResult.search_stopped), when a rank depends on it: one that
    is stable and not 0, which could still be 0."""
    if not stopped or not any(h[j] and h_stable[j] for j in h):
        return []
    return [f"the search for an acyclicity certificate at {_component_list(stopped)} stopped early, because there "
            "were too many words. One that it missed could make a stable nonzero rank wrong."]


def _removed_warning(removed: Sequence[AcyclicityCertificate]) -> list[str]:
    if not removed:
        return []
    return [f"removed {_component_list(c.component for c in removed)}: the empty loop there is a boundary, so SH does "
            "not change. The ranks are computed from the other components."]


def _acyclic_result(
    dga: QuiverDGA, certificates: tuple[AcyclicityCertificate, ...], degrees: Iterable[int], max_weight: int,
    window: int, handle_model: str | None, loop_class: tuple[int, ...] | None = None,
    conjugacy_class: str | None = None,
) -> SymplecticResult:
    """The SymplecticResult with every rank 0, for a DGA A with certificates that remove every component: then A is
    acyclic and HH(A) = 0."""
    degrees = _checked_degrees(degrees, max_weight, window)
    zeros = dict.fromkeys(degrees, 0)
    return SymplecticResult(
        degrees=degrees, max_weight=max_weight, window=window, h=zeros, h_stable=dict.fromkeys(degrees, True),
        h_ranks=dict.fromkeys(degrees, (0, 0, 0)), certified=dict.fromkeys(degrees, True),
        sh_degree={j: 2 - j for j in degrees}, word_counts={},
        weights={g.name: w for g, w in zip(dga.generators, action_weights(dga), strict=True)},
        conventions={'grading': 'LH^Ho_j = SH^{2-j}(X)', 'method': 'acyclicity certificates (cancel.py)'},
        warnings=("every rank is 0, proven and not truncated: the DGA is acyclic, since each empty loop e_i is a "
                  "boundary.",),
        handle_model=handle_model, loop_class=loop_class, conjugacy_class=conjugacy_class, removed=certificates,
        acyclic=certificates)


def compute_symplectic_homology(
    source: QuiverDGA | PlatDiagram,
    degrees: Iterable[int],
    max_weight: int,
    window: int = 0,
    primes: tuple[int, int] = DEFAULT_PRIMES,
    certify_below: int = DEFAULT_CERTIFY_BELOW,
    t_value: int = -1,
    simplify: bool = False,
    handle_model: str = 'truncation',
    loop_class: tuple[int, ...] | None = None,
    conjugacy_class: str | None = None,
    certificate_weight: int = DEFAULT_CERTIFICATE_WEIGHT,
    basis: str = 'words',
) -> SymplecticResult:
    """The symplectic homology of the 4-manifold X obtained by Legendrian surgery on a link, as LH^Ho = HH(A)
    (Bourgeois, Ekholm and Eliashberg, arXiv:0911.0026, Corollary 5.7), in the given degrees j. LH^Ho_j is
    SH^{2 - j}(X) in the cohomological convention, and H_j(LQ; Q) when X = T*Q.

    Unlike compute_surgery_ch there is no unknown connecting map: SH(B^4) = 0, so the ranks are the answer, up to
    truncation by action weight.

    :param source: a PlatDiagram (converted at t_j = t_value) or a QuiverDGA
    :param degrees: the degrees j to report
    :param max_weight: use basis elements of action weight <= max_weight
    :param window: h_j is the rank of H_j(F_max_weight) -> H_j(F_max_weight + window); a degree is marked stable when
        it equals the same rank one window lower. This is evidence and not a proof, and a stable rank can be too low
        or too high. With window = 0, h_j is dim H_j(F_max_weight), which overcounts near the cap. Nothing is marked
        stable with window = 0 or window >= max_weight. The exception for every window: when certificates prove SH = 0
        (certificate_weight), h_j is 0
    :param simplify: first cancel pairs of generators (cancel.py). HH is unchanged, since the cancelled DGA is
        quasi-isomorphic to the original, but ranks at a finite cap can differ until both settle
    :param handle_model: for a PlatDiagram with 1-handles (X = (natural sum of S^1 x B^3) with 2-handles, still
        SH(X) = HH(A) since the subcritical part has SH = 0). 'truncation' keeps the internal generators c^p_{ij}
        with p <= P = ceil((max_weight + window + 1) / 2); every generator left out has weight >= 2P + 1, so each
        F_W used is exactly that of the infinite DGA. 'etgu-lekili' keeps p <= 1 only, which Etgu and Lekili
        (arXiv:1703.04515, Theorem 12) show is quasi-isomorphic to the whole internal algebra: the same HH, but with
        other weights, so it only agrees with 'truncation' over long windows. 'laurent' replaces each 2-strand handle
        (of any degree |c^0_12|) by an invertible letter u, as Etgu and Lekili do in arXiv:1703.04515, Section 3.2
        (justified by their Lemma 10: the internal algebra of a 2-strand handle is quasi-isomorphic to K_2, two
        mutually inverse arrows), and cancels chords against unit monomials (laurent.py): the same HH, and classes
        that the tower model only sees at very large weights appear early. A handle with 3 or more strands has no
        letter model (K_n is not formal for n >= 3), so it keeps its 'etgu-lekili' generators c^0, c^1, and a
        diagram can mix both kinds
    :param loop_class: with handle_model='laurent', compute only this loop class in Z^{handles} (the H_1 class of
        the loop in #(S^1 x S^2), coordinates counting handle crossings); None computes all classes together
    :param conjugacy_class: with handle_model='laurent' and a PlatDiagram, compute only this free homotopy class of
        loops in X (a conjugacy class of pi_1(X)), given as a word in the handle letters of the cancelled DGA ('u0',
        'u0 u1^-1', '1' for contractible loops). It refines loop_class: for X = T*Sigma_g with g >= 2 every H_1 class
        holds infinitely many conjugacy classes. pi_1(X) needs a conjugacy algorithm (free, free abelian, or C'(1/6)
        small cancellation, see groups.py)
    :param certificate_weight: first remove the components whose empty loop is a boundary, with a certificate among
        words of weight at most this (acyclicity_certificate, remove_components). It is looked for in the DGA and in
        the smaller one that cancel gives, whatever simplify is, and each search stops at CERTIFICATE_MAX_WORDS words.
        This does not change SH, and makes the ranks settle earlier. The result names the removed components (removed,
        and a line of the table) and those where the search stopped early (search_stopped, and a warning when a stable
        rank is not 0). If none is left, every rank is 0 and nothing else is computed. 0 skips all this. With
        loop_class or conjugacy_class nothing is removed unless everything is, and a warning names the certified
        components. A LaurentDGA given as source is not looked at
    :param basis: the complex to compute with. 'words' is HochschildComplex, with a plain and a marked element for every
        closed word. 'classes' is RotationComplex, with one of each for every rotation class: the same ranks over Q and
        modulo odd primes, and so the same h, h_stable and h_ranks, from a much smaller complex. word_counts then counts
        its cells, more ranks can be certified, and conventions['complex'] names it. It cannot be used with
        handle_model='laurent'
    :return: SymplecticResult; with handle_model='laurent', its predicted field holds the ranks one_relator.py
        predicts from group homology when the DGA has one chord with d x = +-(A - B) and the class's centraliser is
        known, and a warning lists the degrees where the computed rank differs
    """
    if basis not in _COMPLEX_CONVENTIONS:
        raise ValueError(f"unknown basis {basis!r}; use 'words' or 'classes'")
    if basis == 'classes' and handle_model == 'laurent':
        raise ValueError("basis='classes' cannot be used with handle_model='laurent': its complex needs rotations to "
                         "keep the weight of a word, and a rotation can shorten a word with invertible letters")
    degrees = _checked_degrees(degrees, max_weight, window)
    if handle_model not in ('truncation', 'etgu-lekili', 'laurent'):
        raise ValueError(f"unknown handle_model {handle_model!r}; use 'truncation', 'etgu-lekili' or 'laurent'")
    if handle_model == 'laurent':
        return _laurent_symplectic_homology(source, degrees, max_weight, window, primes, certify_below, t_value,
                                            loop_class, conjugacy_class, certificate_weight)
    if loop_class is not None or conjugacy_class is not None:
        raise ValueError("loop_class and conjugacy_class need handle_model='laurent'")
    handle_levels = None
    if isinstance(source, QuiverDGA):
        dga = source
    else:
        if source.has_one_handles():
            handle_levels = max(1, -(-(max_weight + window + 1) // 2)) if handle_model == 'truncation' else 1
        dga = QuiverDGA.from_plat_diagram(source, t_value=t_value, handle_levels=handle_levels)
        if handle_levels is not None and handle_model == 'truncation':
            _check_handle_weights(dga, handle_levels, max_weight + window)
    model = handle_model if handle_levels is not None else None
    whole = dga
    dga, removed, stopped = _without_certified_components(whole, certificate_weight)
    if not dga.n_components:
        return replace(_acyclic_result(whole, removed, degrees, max_weight, window, model), handle_levels=handle_levels)
    if removed and handle_levels is not None and handle_model == 'truncation':
        _check_handle_weights(dga, handle_levels, max_weight + window)
    dga, weights, cancelled = _simplified(dga, simplify)
    degrees = _checked_degrees(degrees, max_weight, window)
    cx: HochschildComplex | RotationComplex
    if basis == 'classes':
        cx = RotationComplex(dga, weights)
    else:
        cx = HochschildComplex(dga, weights)
        # One search for the words of every degree the ranks need: the basis elements in degrees k and k + 1, and the
        # rows of d_k in degree k - 1.
        cx.closed_words(max_weight + window, min(degrees) - 2, max(degrees) + 1)
    h, h_stable, h_ranks, certified, word_counts = _persistence_ranks(
        cx, FilteredRanks(cx, primes, certify_below), degrees, degrees, max_weight, window)

    warnings = _removed_warning(removed)
    if _stability_is_checked(max_weight, window):
        unstable = [j for j in degrees if not h_stable[j]]
        if unstable:
            warnings.append(f"the rank differs from its value one window lower (weight {max_weight - window} to "
                            f"{max_weight}) in degrees {', '.join(map(str, unstable))}; those values are "
                            "truncation-limited.")
    elif not window:
        warnings.append("window = 0: ranks are dim H_j(F_W), which overcounts near the cap, and stability was not "
                        "checked.")
    warnings += _stability_warning(max_weight, window)
    warnings += _uncertified_warning(degrees, certified, primes) + _stopped_search_warning(stopped, h, h_stable)

    conventions = {
        't': t_value if not isinstance(source, QuiverDGA) else 'as given',
        'grading': 'LH^Ho_j = SH^{2-j}(X) (cohomological, Seidel and Etgu-Lekili); = H_j(LQ) for X = T*Q',
        'complex': _COMPLEX_CONVENTIONS[basis],
        'word rule': WORD_RULE,
        'weights': _weights_convention(simplify),
        'coefficients': _coefficients_convention(primes, certify_below),
    }
    return SymplecticResult(
        degrees=degrees, max_weight=max_weight, window=window, h=h, h_stable=h_stable, h_ranks=h_ranks,
        certified=certified, sh_degree={j: 2 - j for j in degrees}, word_counts=word_counts,
        weights={g.name: w for g, w in zip(dga.generators, cx.weights, strict=True)}, conventions=conventions,
        warnings=tuple(warnings), cancelled=cancelled, handle_levels=handle_levels, handle_model=model, removed=removed,
        search_stopped=stopped)


def _laurent_symplectic_homology(
    source: PlatDiagram | QuiverDGA | LaurentDGA,
    degrees: Iterable[int],
    max_weight: int,
    window: int,
    primes: tuple[int, int],
    certify_below: int,
    t_value: int,
    loop_class: tuple[int, ...] | None,
    conjugacy_class: str | None = None,
    certificate_weight: int = 0,
) -> SymplecticResult:
    """compute_symplectic_homology with handle_model='laurent': the handle letters always get cancelled against
    (cancel_units), since that is what makes the model small."""
    dga = None
    if isinstance(source, LaurentDGA):
        ldga = source
    elif isinstance(source, QuiverDGA):
        dga = source
        ldga = LaurentDGA.from_quiver_dga(source)
    else:
        if not source.has_one_handles():
            raise ValueError("handle_model='laurent' needs a diagram with 1-handles")
        ldga = LaurentDGA.from_plat_diagram(source, t_value=t_value,
                                            split_classes=loop_class is not None or conjugacy_class is not None)
        dga = QuiverDGA.from_plat_diagram(source, t_value=t_value, handle_levels=1) if certificate_weight else None
    removed: tuple[AcyclicityCertificate, ...] = ()
    stopped: tuple[int, ...] = ()
    warnings = []
    if dga is not None:
        rest, removed, stopped = _without_certified_components(dga, certificate_weight)
        if not rest.n_components:
            return _acyclic_result(dga, removed, degrees, max_weight, window, 'laurent', loop_class, conjugacy_class)
        if removed and loop_class is None and conjugacy_class is None:
            ldga = LaurentDGA.from_quiver_dga(rest)
            warnings = _removed_warning(removed)
        elif removed:
            warnings = [f"{_component_list(c.component for c in removed)} could be removed, since the empty loop there "
                        "is a boundary, but this is not done with loop_class or conjugacy_class. The ranks are for all "
                        "components, and a stable rank can be too high."]
            removed = ()
    ldga, pairs = cancel_units(ldga)
    degrees = _checked_degrees(degrees, max_weight, window)
    cx = LaurentHochschildComplex(ldga, loop_class=loop_class, conjugacy_class=conjugacy_class)
    h, h_stable, h_ranks, certified, word_counts = _persistence_ranks(
        cx, FilteredRanks(cx, primes, certify_below), degrees, degrees, max_weight, window)
    if _stability_is_checked(max_weight, window):
        unstable = [j for j in degrees if not h_stable[j]]
        if unstable:
            warnings.append(f"the rank differs from its value one window lower (weight {max_weight - window} to "
                            f"{max_weight}) in degrees {', '.join(map(str, unstable))}; those values are "
                            "truncation-limited.")
    elif not window:
        warnings.append("window = 0: ranks are dim H_j(F_W), which overcounts near the cap, and stability was not "
                        "checked.")
    warnings += _stability_warning(max_weight, window)
    warnings += _uncertified_warning(degrees, certified, primes) + _stopped_search_warning(stopped, h, h_stable)
    predicted = _one_relator_prediction(ldga, cx, degrees)
    warnings += _prediction_warning(degrees, h, h_stable, predicted)
    conventions = {
        't': t_value if not isinstance(source, (QuiverDGA, LaurentDGA)) else 'as given',
        'grading': 'LH^Ho_j = SH^{2-j}(X) (cohomological, Seidel and Etgu-Lekili); = H_j(LQ) for X = T*Q',
        'complex': 'small Hochschild complex of k[free group] * T(chords) (laurent.py), with the empty loops t_i',
        'handles': 'each 2-strand handle is an invertible letter u_h (c^0_12 -> u_h, Etgu-Lekili arXiv:1703.04515 '
                   'Sec. 3.2), weight 1, degree |c^0_12| (u_h^-1 the opposite); a 3+ strand handle keeps its c^0, '
                   'c^1 (Etgu-Lekili Theorem 12)',
        'word rule': WORD_RULE + '; words reduced in the free group',
        'weights': 'least weights after cancelling chords against unit monomials, handle letters weighing 1',
        'coefficients': _coefficients_convention(primes, certify_below),
    }
    names = [ldga.name(c) for c in range(ldga.n_letters)]
    return SymplecticResult(
        degrees=degrees, max_weight=max_weight, window=window, h=h, h_stable=h_stable, h_ranks=h_ranks,
        certified=certified, sh_degree={j: 2 - j for j in degrees}, word_counts=word_counts,
        weights=dict(zip(names, cx.weights, strict=True)), conventions=conventions, warnings=tuple(warnings),
        cancelled=tuple((pair.a, pair.b) for pair in pairs), handle_model='laurent',
        loop_class=cx.loop_class, conjugacy_class=(' '.join(ldga.name(c) for c in cx.target_word) or '1')
        if cx.target is not None else None, predicted=predicted, removed=removed, search_stopped=stopped)


def _one_relator_prediction(
    ldga: LaurentDGA, cx: LaurentHochschildComplex, degrees: tuple[int, ...]
) -> dict[int, int] | None:
    """The ranks one_relator.py predicts in each requested degree, for the class that cx keeps, or None. A conjugacy
    class has a prediction when its centraliser is known; a loop class only when pi_1 is abelian, where loop classes
    are conjugacy classes; all classes together never (there are infinitely many)."""
    if cx.target is not None:
        ranks = one_relator_prediction(ldga, cx.target_word)
    else:
        shape = one_relator_shape(ldga)
        if shape is None or cx.loop_class is None or not isinstance(shape.letter_group, FreeAbelianGroup):
            return None
        ranks = one_relator_prediction(ldga, ())
    return None if ranks is None else {j: ranks.get(j, 0) for j in degrees}


def _prediction_warning(
    degrees: tuple[int, ...], h: dict[int, int], h_stable: dict[int, bool], predicted: dict[int, int] | None
) -> list[str]:
    """A warning listing the degrees whose rank differs from the one-relator prediction. Stability is only evidence:
    a class born above the cap looks stable at zero, so a stable difference is either that or an error to look into."""
    if predicted is None:
        return []
    differ = [j for j in degrees if h[j] != predicted[j]]
    if not differ:
        return []
    listed = ', '.join(f"{j} (computed {h[j]}, predicted {predicted[j]}{', stable' if h_stable[j] else ''})"
                       for j in differ)
    return [f"{'degree' if len(differ) == 1 else 'degrees'} {listed} differ from the one-relator prediction (group "
            "homology of the centraliser over Q, one_relator.py). A larger cap may reach it; a difference that "
            "persists after the class's weight is passed would mean an error."]


_HANDLE_NAME = re.compile(r'C(\d+)_\d+_\d+_\d+')


def _check_handle_weights(dga: QuiverDGA, levels: int, cap: int) -> None:
    """The truncation at `levels` is exact up to `cap` when every top-level handle generator has weight >= 2 levels - 1:
    then the next level, left out, weighs >= 2 levels + 1 > cap (each c^{p+1}_ij has c^1_ii c^p_ij in its differential).
    """
    if 2 * levels + 1 <= cap:
        raise ValueError(f"{levels} handle levels are not enough for weight cap {cap}")
    weights = action_weights(dga)
    for g, w in zip(dga.generators, weights, strict=True):
        match = _HANDLE_NAME.fullmatch(g.name)
        if match and int(match.group(1)) == levels and w < 2 * levels - 1:
            raise ArithmeticError(f"handle generator {g.name} has weight {w} < {2 * levels - 1}; the truncation at "
                                  f"level {levels} would not be exact")
