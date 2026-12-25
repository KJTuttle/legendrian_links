"""Polynomial helpers for augmentations: zero sets of polynomial systems over Z/p (Groebner bases with a timeout,
then splitting into cases), substitution trees, and small utilities on sympy expressions."""
from __future__ import annotations

import itertools
import os
import random
import signal
import string
import threading
from collections import Counter
from collections.abc import Iterable, Iterator
from contextlib import contextmanager
from time import monotonic
from typing import TYPE_CHECKING, Any, NoReturn

import sympy
import sympy.polys.rings
from sympy.polys.groebnertools import groebner

from . import utils

if TYPE_CHECKING:
    from sympy.core.expr import Expr
    from sympy.core.symbol import Symbol

LOG = utils.get_logger(__name__)
# How long (in seconds) before we abandon computing a Groebner basis and go on splitting into cases instead. A tuning
# choice: it changes speed, never which augmentations are found. It can change which variables are left free
# (UNSET_VAR), so DGA uses 'never' when aug_fill_na picks some of the zeros by filling these.
GROEBNER_TIMEOUT_DEFAULT = .1
# Where the augmentation search computes Groebner bases (also a speed choice that never changes the zeros found):
# 'root' only at the first node of each search, 'every' at every node (the behaviour before Dec 19, 2026), 'never'.
# Every node also runs linear_reduce_polys, which is cheap. On Petkova-Schwartz grids about 80% of the Groebner bases
# computed at inner nodes were not used (unchanged or larger), and 'every' was about 7-16x slower than 'root' on four
# of the slowest grids (for example 567 s against 36 s).
GROEBNER_MODES = ('root', 'every', 'never')
GROEBNER_MODE_DEFAULT = 'root'
UNSET_VAR = None
OS_IS_POSIX = os.name == 'posix'


# Helpers

def unique_elements(array: Iterable[Any]) -> list[Any]:
    """Return the distinct elements of array, in order of first appearance.

    Unhashable elements (such as dicts) fall back to a slower comparison by ==.

    :param array: iterable
    :return: list
    """
    array = list(array)
    try:
        return list(dict.fromkeys(array))
    except TypeError:
        output = []
        for x in array:
            if x not in output:
                output.append(x)
        return output


def symbol_frequencies(poly_to_symbols: Any, symbols: Iterable[Symbol]) -> dict[Symbol, int]:
    """For each symbol, the number of polynomials it appears in. Symbols in no polynomial get 0.

    :param poly_to_symbols: dict mapping each polynomial to its set of symbols
    :param symbols: all symbols
    :return: dict
    """
    counts: Counter[Any] = Counter()
    for symbol_set in poly_to_symbols.values():
        counts.update(list(symbol_set))
    symbol_freq = dict(counts)
    for sym in symbols:
        if sym not in symbol_freq:
            symbol_freq[sym] = 0
    return symbol_freq


def tiny_id(k: int = 4) -> str:
    """Generate an id string. Functional, but less safe than UUID. See https://stackoverflow.com/a/56398787.

    :param k: length of the id
    :return: str
    """
    return ''.join(random.choices(string.ascii_letters + string.digits, k=k))


# Timeout context from https://www.jujens.eu/posts/en/2018/Jun/02/python-timeout-function/#:~:text=You%20can%20use%20signals%20and,alarm%20signal%20for%20the%20timeout.
# It only works in main thread as `signal.signal` can only make calls from the main thread.

def in_main_thread() -> bool:
    """Is this the main thread? timeout_ctx (SIGALRM) only works there."""
    return threading.current_thread() == threading.main_thread()


@contextmanager
def timeout_ctx(time: float) -> Iterator[None]:
    """Stop the body of the with block, without an error, after time seconds.

    An alarm the caller had set is put on hold and set again afterwards, with the time that is left, and the caller's
    SIGALRM handler is put back.

    The alarm can arrive just as the body finishes, before the cleanup below runs; the TimeoutError then comes out of
    the with statement. Callers should also catch TimeoutError around the with block (see _simplify_polys).

    It uses SIGALRM, so it needs a POSIX system and the main thread. See https://docs.python.org/3/library/signal.html
    """
    if not OS_IS_POSIX:
        raise RuntimeError("timeout_ctx needs SIGALRM, which only POSIX systems have.")
    if not in_main_thread():
        raise RuntimeError("Trying to use timeout_ctx outside of main thread.")
    # Stop the caller's timer first, so that it cannot fire while our handler is in place.
    held_time, held_interval = signal.setitimer(signal.ITIMER_REAL, 0)
    started = monotonic()
    # Register a function to raise a TimeoutError on the signal.
    held_handler = signal.signal(signal.SIGALRM, raise_timeout_error)
    # Schedule the signal to be sent after ``time``.
    # Using signal.alarm(time) requires time to be int while signal.setitimer allows float.
    # This is essential as waiting 1 second can be extremely expensive.
    signal.setitimer(signal.ITIMER_REAL, time)
    try:
        yield
    except TimeoutError:
        LOG.debug(f"Timeout reached at {time}s")
    finally:
        # Cancel the timer and put the caller's handler back, so ours won't be triggered if the timeout is not reached.
        # The handler is None when it was not set from Python, and then it cannot be put back.
        # The alarm can still arrive while this runs; retry until both calls have gone through.
        while True:
            try:
                signal.setitimer(signal.ITIMER_REAL, 0)
                signal.signal(signal.SIGALRM, signal.SIG_IGN if held_handler is None else held_handler)
                break
            except TimeoutError:
                continue
        if held_time:
            # A time that ran out meanwhile gives an alarm at once (0 would cancel it)
            signal.setitimer(signal.ITIMER_REAL, max(held_time - (monotonic() - started), 1e-6), held_interval)


def raise_timeout_error(signum: int, frame: Any) -> NoReturn:
    """Signal handler for timeout_ctx."""
    raise TimeoutError


def expand_zero_set_from_unset(zeros: list[Any], modulus: int = 2, fill_na: int | None = None) -> list[Any]:
    """Turn zeros that may hold UNSET_VAR (free variables) or affine expressions into fully numeric zeros.

    With fill_na=None each free variable is expanded over every element of Z/modulus, so one zero with k free
    variables becomes modulus**k zeros; otherwise every free variable is set to fill_na. Values that are expressions
    in other variables are then solved by substitution, and every value is reduced mod modulus.

    Each zero is resolved once, so that every value becomes a polynomial in its free variables with integer
    coefficients, and those polynomials are then evaluated with Python ints at each point.

    :param zeros: list of dicts symbol -> value
    :param modulus: int
    :param fill_na: None or an element of Z/modulus
    :return: list of dicts symbol -> int (as sympy Integers)
    """
    LOG.info(f"Expanding {len(zeros)} with modulus={modulus} and fill_na={fill_na}")
    ff_elements = finite_field_elements(modulus)
    if fill_na is not None and fill_na not in ff_elements:
        raise ValueError(f"Attempting to fill_na with {fill_na} not in Z/{modulus}Z")
    output = []
    for z in zeros:
        if fill_na is not None:
            # Only one point, so set the free variables before solving for the rest
            z = {k: fill_na if v is UNSET_VAR else v for k, v in z.items()}
        free = [k for k, v in z.items() if v is UNSET_VAR]
        values_as_terms = {k: _integer_terms(v, free, modulus) for k, v in _solve_in_free_variables(z, free).items()}
        # The last free variable varies slowest and each runs from modulus - 1 down to 0, the order in which this
        # function has always listed points.
        for reversed_values in itertools.product(reversed(ff_elements), repeat=len(free)):
            values = reversed_values[::-1]
            assignment = dict(zip(free, values, strict=True))
            for k, terms in values_as_terms.items():
                assignment[k] = _evaluate_terms(terms, values) % modulus
            output.append({k: sympy.Integer(assignment[k]) for k in z})
    LOG.info(f"Completed expansion to {len(output)} zeros")
    return output


def _solve_in_free_variables(zero: Any, free: Iterable[Any]) -> Any:
    """The values of a zero that are not UNSET_VAR, each written in terms of the free variables alone by substituting
    the values that are already solved into the rest.

    :raises ValueError: if some values only refer to each other, so they can't be solved this way
    """
    free = set(free)  # set for fast lookups
    unsolved = {k: sympy.sympify(v) for k, v in zero.items() if v is not UNSET_VAR}
    solved = {}
    while unsolved:
        newly_solved = {k: v for k, v in unsolved.items() if v.free_symbols <= free}
        if not newly_solved:
            raise ValueError(f"Can't solve {list(unsolved)} in terms of the free variables")
        solved.update(newly_solved)
        unsolved = {k: v.xreplace(newly_solved) for k, v in unsolved.items() if k not in newly_solved}
    return solved


def _integer_terms(expr: Expr, free: list[Any], modulus: int) -> list[Any]:
    """expr, a polynomial in the variables free with integer coefficients, as a list of (coefficient mod modulus,
    exponents), with the exponents listed in the order of free.

    :raises ValueError: if expr involves a symbol outside free or has a coefficient that is not an integer
    """
    if expr.is_Integer:
        return [(int(expr) % modulus, (0,) * len(free))]
    symbols = sorted(expr.free_symbols, key=str)
    if any(s not in free for s in symbols):
        raise ValueError(f"{expr} involves symbols that are not free variables of the zero")
    position = {s: i for i, s in enumerate(symbols)}
    terms = []
    for monom, coeff in sympy.Poly(expr, *symbols).terms():
        if not coeff.is_Integer:
            raise ValueError(f"{expr} has a coefficient {coeff} that is not an integer")
        terms.append((int(coeff) % modulus, tuple(monom[position[f]] if f in position else 0 for f in free)))
    return terms


def _evaluate_terms(terms: list[Any], point: tuple[int, ...]) -> int:
    """The integer value of a polynomial from _integer_terms at point, a list of ints in the order of free."""
    total = 0
    for coeff, exponents in terms:
        term = coeff
        for x, e in zip(point, exponents, strict=True):
            if e:
                term *= x ** e
        total += term
    return total


def reduce_mod(expr: Expr, modulus: int) -> Expr:
    """Expand expr and replace each coefficient c by c % modulus."""
    return sympy.Add(*[(c % modulus) * m for m, c in sympy.expand(expr).as_coefficients_dict().items()])


def polys_have_nonzero_const(polys: list[Any], modulus: int = 2) -> bool:
    """Is a nonzero constant (an int in 1, ..., modulus - 1) one of polys? Then the system has no zeros."""
    ff_elements = finite_field_elements(modulus)
    ff_elements.remove(0)
    return any(i in polys for i in ff_elements)


@utils.log_start_stop
def zero_set(
    polys: list[Any],
    symbols: list[Any],
    modulus: int = 2,
    subs_dicts: Any = None,
    existence_only: bool = False,
    groebner_timeout: float = GROEBNER_TIMEOUT_DEFAULT,
    allow_unset: bool = True,
    groebner_mode: str = GROEBNER_MODE_DEFAULT,
) -> list[Any] | bool:
    """
    Enumerate points in affine space generated by `symbols` in the intersection of the varieties
    determined by the polys. Like most of our code, this is a knock-off of Sivek's lch.sage code.

    We use depth first search so that it if augmentations exist you can more quickly track their existence by watching
    logs from the command line.

    :param polys: List of sympy polynomials. Must have commutative variables.
    :param symbols: List of sympy symbols.
    :param modulus: Coefficient modulus.
    :param subs_dicts: List of dicts mapping symbols to values which we require to be satisfied.
    :param existence_only: Bool. Are we just checking existence?
    :param groebner_timeout: compute Groebner bases until timeout is reached. If failed try larger number of simpler
        problems.
    :param allow_unset: Bool. If a variable is arbitrary, we make it UNSET_VAR.
    :param groebner_mode: 'root', 'every' or 'never': where Groebner bases are tried (see GROEBNER_MODES).
    :return: List of points in the intersection of varieties if existence_only==False else Boolean
        indicating if the zeroset is non-empy.
    """
    LOG.info(f"Searching for zero set of {len(polys)} polynomials in {len(symbols)} variables")
    if modulus == 0:
        raise ValueError("We can only solve for zero sets over Z/mZ with m!=0.")
    if groebner_mode not in GROEBNER_MODES:
        raise ValueError(f"groebner_mode must be one of {GROEBNER_MODES}, not {groebner_mode!r}")
    if polys_have_nonzero_const(polys=polys, modulus=modulus):
        return []
    if len(symbols) == 0:
        return [{}]
    if subs_dicts is None:
        subs_dicts = [{}]
    roots = []
    counter: Counter[str] = Counter()
    poly_ring = polynomial_ring(symbols, modulus)
    polys = [to_ring(poly_ring, p) for p in polys]
    for sd in subs_dicts:
        subs_node = SubsNode(subs=sd, parent=None)
        # The polys may still contain the symbols set by sd, so they must be generators of the root's Polys.
        # Symbols set by sd are not searched over, as SolutionSearchNode.get_unset_vars leaves them out.
        roots.append(
            SolutionSearchNode(
                polys=polys,
                symbols=symbols,
                counter=counter,
                modulus=modulus,
                parent=None,
                initial_subs_node=subs_node,
                groebner_timeout=groebner_timeout,
                allow_unset=allow_unset,
                poly_ring=poly_ring,
                groebner_mode=groebner_mode,
            )
        )
    living_nodes = roots
    solution_nodes: list[Any] = []
    loop_counter = 0
    n_analyzed_nodes = 0
    try:
        while True:
            LOG.info(f"{loop_counter}th loop of zero_set search: "
                     f"{len(living_nodes)} living nodes, "
                     f"{n_analyzed_nodes} analyzed nodes, "
                     f"{len(solution_nodes)} solution nodes")
            loop_counter += 1
            if len(living_nodes) == 0:
                break
            node = living_nodes.pop(0)
            node.run()
            n_analyzed_nodes += 1
            if node.has_solution():
                solution_nodes.append(node)
                # Terminate as early as possible if only checking existence
                if existence_only:
                    return True
            else:
                # Search depth first by spawning at the first unspawned node
                living_nodes = node.spawn + living_nodes
        if existence_only:
            return len(solution_nodes) > 0
        output = [{k: from_ring(v) for k, v in node.subs_node.full_subs().items()} for node in solution_nodes]
        n_unique = len(unique_elements(output))
        if n_unique != len(output):
            raise RuntimeError(f"zero_set augs are not unique! n_unique={n_unique}, n={len(output)}")
        LOG.info(f"zero_set search statistics: {dict(counter)}")
    except KeyboardInterrupt as e:
        LOG.info(f"zero_set search statistics: {dict(counter)}")
        raise e
    return output


def filtered_zero_set(
    polys: list[Expr],
    symbols: list[Symbol],
    filtration_levels: dict[Symbol, int],
    modulus: int = 2,
    groebner_timeout: float = GROEBNER_TIMEOUT_DEFAULT,
    groebner_mode: str = GROEBNER_MODE_DEFAULT,
) -> list[Any]:
    """Zero set of polys over Z/modulus, solved one filtration level at a time: at level f, solve the polys whose
    symbols all have level <= f, starting from the solutions of the levels below. Symbols that no poly constrains are
    left as UNSET_VAR.

    :param polys: list of sympy expressions
    :param symbols: list of symbols
    :param filtration_levels: dict symbol -> level
    :param modulus: int, nonzero
    :param groebner_timeout: seconds per Groebner basis attempt (speed only, see zero_set)
    :param groebner_mode: where Groebner bases are tried (speed only, see zero_set)
    :return: list of dicts symbol -> value or UNSET_VAR
    """
    if modulus == 0:
        raise ValueError("We can only solve for zero sets over Z/mZ with m!=0.")
    if polys_have_nonzero_const(polys=polys, modulus=modulus):
        return []
    if len(symbols) == 0:
        return [{}]
    f_level_values = sorted(unique_elements(list(filtration_levels.values())))
    f_to_sym = {
        f: {sym for sym in symbols if filtration_levels[sym] == f}
        for f in f_level_values
    }
    cum_sym = set()
    f_to_sym_cum = {}
    for f in f_level_values:
        cum_sym.update(f_to_sym[f])
        f_to_sym_cum[f] = cum_sym.copy()
    poly_to_symbols = {p: poly_symbols(p) for p in polys}
    f_to_poly = {
        f: {k for k, v in poly_to_symbols.items() if v.issubset(f_to_sym_cum[f])}
        for f in f_level_values
    }
    subs_dicts: list[dict[Any, Any]] = [{}]
    running_symbols = set()
    analyzed_polys = set()
    for f in f_level_values:
        running_symbols.update(f_to_sym[f])
        new_polys = [p for p in f_to_poly[f] if p not in analyzed_polys]
        analyzed_polys.update(new_polys)
        LOG.info(f"At filtration level={f}: {len(subs_dicts)} prior augmentations")
        # As in batch_zero_set: a symbol left free (UNSET_VAR) at a lower level is unknown again here. Substituting
        # UNSET_VAR (None) into the polys, as this code used to, raised a SympifyError.
        subs_dicts = zero_set(
            polys=new_polys,
            symbols=list(running_symbols),
            modulus=modulus,
            subs_dicts=[_resolve_subs(sd, modulus) for sd in subs_dicts],
            groebner_timeout=groebner_timeout,
            allow_unset=True,
            groebner_mode=groebner_mode,
        )
        if len(subs_dicts) == 0:
            break
    for sd in subs_dicts:
        for sym in symbols:
            sd.setdefault(sym, UNSET_VAR)
    return subs_dicts


@utils.log_start_stop
def batch_zero_set(
    polys: list[Expr],
    symbols: list[Symbol],
    modulus: int = 2,
    groebner_timeout: float = GROEBNER_TIMEOUT_DEFAULT,
    batch_size: int = 10,
    groebner_mode: str = GROEBNER_MODE_DEFAULT,
) -> list[Any]:
    """
    Enumerate points in affine space generated by `symbols` in the intersection of the varieties determined by
    the polys. The batch implementation proceeds by iteratively adding new variables and new polynomials in batches.

    Should only be necessary when there are eg. > 100 polys.

    :param polys: List of sympy polynomials. Must have commutative variables.
    :param symbols: List of sympy symbols.
    :param modulus: Coefficient modulus.
    :param groebner_timeout: compute Groebner bases until timeout is reached.
        If failed try larger number of simpler problems.
    :param batch_size: Size of batches used.
    :param groebner_mode: where Groebner bases are tried (speed only, see zero_set)
    :return: List of points in the intersection of varieties if existence_only==False else Boolean
        indicating if the zeroset is non-empy.
    """
    LOG.info(f"Searching for (batch) zero set of {len(polys)} polynomials in {len(symbols)} variables")
    if modulus == 0:
        raise ValueError("We can only solve for zero sets over Z/mZ with m!=0.")
    if batch_size <= 0:
        raise ValueError(f"Need batch_size={batch_size} at least 1")
    if polys_have_nonzero_const(polys=polys, modulus=modulus):
        return []
    if len(symbols) == 0:
        return [{}]
    poly_to_symbols = {p: poly_symbols(p) for p in polys}
    # Frequencies of symbols will help isolate those which occur most often
    ## Could just try to find zeros determined by polynomials having the most frequent symbols
    ## eg. take top 10 symbols appearing most frequently. then polys defined in terms of those symbols
    symbol_freq = symbol_frequencies(poly_to_symbols, symbols)
    analyzed_polys: list[Any] = []
    analyzed_symbols = set()
    subs_dicts: list[dict[Any, Any]] = [{}]
    loop_counter = 0
    n_analyzed_symbols = 0
    # poly_to_symbols, not polys, because polys can repeat; with len(polys) a repeat made this loop forever
    while len(analyzed_polys) < len(poly_to_symbols) and len(subs_dicts) > 0:
        # We want to add new variables so that the ratio of new_polys / new_vars is the highest
        # This pattern gives a heuristic
        unanalyzed_symbols = [x for x in symbols if x not in analyzed_symbols]
        unanalyzed_symbols.sort(key=lambda k: symbol_freq[k])
        new_symbols = []
        new_polys: list[Any] = []
        while len(unanalyzed_symbols) > 0 and len(new_polys) <= batch_size:
            new_symbols.append(unanalyzed_symbols.pop())
            analyzed_symbols.update(set(new_symbols))
            new_polys = [
                k for k, v in poly_to_symbols.items()
                if v.issubset(analyzed_symbols) and k not in analyzed_polys
            ]
        LOG.info(f"Analysis on {loop_counter}th iteration of batch_zero_set:\n"
                 f"    n possible augmentations: {len(subs_dicts)}\n"
                 f"    n analyzed variables: {n_analyzed_symbols}\n"
                 f"    n analyzed polynomials: {len(analyzed_polys)}\n"
                 f"    n new variables: {len(analyzed_symbols) - n_analyzed_symbols}\n"
                 f"    n new polynomials: {len(new_polys)}\n"
                 f"    new polynomials: {new_polys}")
        analyzed_polys += new_polys
        n_analyzed_symbols = len(analyzed_symbols)
        loop_counter += 1
        # A symbol left free (UNSET_VAR) by an earlier batch may appear in the new polys, so it is unknown again.
        subs_dicts = zero_set(
            polys=new_polys,
            symbols=list(analyzed_symbols),
            modulus=modulus,
            subs_dicts=[_resolve_subs(sd, modulus) for sd in subs_dicts],
            groebner_timeout=groebner_timeout,
            allow_unset=True,
            groebner_mode=groebner_mode,
        )
    # Symbols in none of the polys are free
    for sd in subs_dicts:
        for sym in symbols:
            sd.setdefault(sym, UNSET_VAR)
    return subs_dicts


def _resolve_subs(subs: dict[Symbol, Expr | int | None], modulus: int) -> dict[Symbol, Expr]:
    """Drop the UNSET_VAR entries of a zero_set solution and substitute its values into each other, so that each value
    is a number or a polynomial in symbols that subs does not set. (zero_set's values can refer to symbols that it set
    later.)"""
    resolved = {k: sympy.sympify(v) for k, v in subs.items() if v is not UNSET_VAR}
    while True:
        new = {k: reduce_mod(v.subs(resolved), modulus) for k, v in resolved.items()}
        if new == resolved:
            return resolved
        resolved = new


def linear_reduce_polys(polys: list[Any], modulus: int) -> list[Any] | None:
    """Row reduce polys (elements of one polynomial ring over Z/modulus, modulus prime) as vectors of coefficients,
    with the monomials of highest degree eliminated first. The rows span the same space of polynomials, so they have
    the same zeros, and any combination of the polys that is affine (degree <= 1) shows up as a row, ready for the
    affine substitutions of the search. A much cheaper relative of a Groebner basis: it multiplies polys only by
    constants.

    :return: the reduced polys, or None when that gives no fewer polys and no more affine ones than polys already has
    """
    polys = [p for p in polys if p]
    if not polys:
        return None
    ring = polys[0].ring
    monomials = sorted({m for p in polys for m in p.itermonoms()}, key=lambda m: (-sum(m), m))
    column = {m: i for i, m in enumerate(monomials)}
    pivots: dict[int, dict[int, int]] = {}
    for p in polys:
        row = {column[m]: int(c) % modulus for m, c in p.iterterms()}
        row = {k: v for k, v in row.items() if v}
        while row:
            lead = min(row)
            pivot = pivots.get(lead)
            if pivot is None:
                pivots[lead] = row
                break
            factor = row[lead] * pow(pivot[lead], -1, modulus) % modulus
            for k, v in pivot.items():
                value = (row.get(k, 0) - factor * v) % modulus
                if value:
                    row[k] = value
                else:
                    row.pop(k, None)
    reduced = [ring.from_dict({monomials[k]: v for k, v in row.items()}) for row in pivots.values()]
    affine_before = sum(1 for p in polys if p.is_linear)
    affine_after = sum(1 for p in reduced if p.is_linear)
    if len(reduced) < len(polys) or affine_after > affine_before:
        return reduced
    return None


def polynomial_ring(symbols: list[Symbol], modulus: int) -> sympy.polys.rings.PolyRing:
    """The sparse polynomial ring GF(modulus)[symbols] with grlex order (see ring_ideal_basis), showing coefficients as
    0, ..., modulus - 1."""
    poly_ring, *_ = sympy.polys.rings.ring(symbols, sympy.GF(modulus, symmetric=False), order='grlex')
    return poly_ring


def to_ring(poly_ring: sympy.polys.rings.PolyRing, value: Any) -> sympy.polys.rings.PolyElement:
    """value (an int, a sympy expression or Poly, or already an element of poly_ring) as an element of poly_ring."""
    if isinstance(value, sympy.polys.rings.PolyElement) and value.ring == poly_ring:
        return value
    if isinstance(value, sympy.Poly):
        value = value.as_expr()
    return poly_ring(sympy.sympify(value))


def from_ring(value: sympy.polys.rings.PolyElement | None) -> Expr | int | None:
    """Undo to_ring for an output: an int if value is constant, otherwise a sympy expression. UNSET_VAR stays."""
    if value is UNSET_VAR:
        return UNSET_VAR
    if value.is_ground:
        return int(value.LC)
    return value.as_expr()


def ring_ideal_basis(polys: list[Any], poly_ring: sympy.polys.rings.PolyRing) -> list[Any]:
    """The reduced Groebner basis of the ideal generated by polys (elements of poly_ring), which has the same zeros.

    The order is grlex, which is much faster than lex here. sympy offers the 'buchberger' and 'f5b' algorithms; both
    give the same reduced basis, and buchberger was about 15% faster on the atlas augmentation searches we timed."""
    return groebner(polys, poly_ring, method='buchberger')


def finite_field_elements(modulus: int) -> list[int]:
    """The elements 0, ..., modulus - 1 of Z/modulus as ints."""
    return list(range(modulus))


def is_linear(poly: Expr | int) -> bool:
    """Is the polynomial linear? This is not the same as being affine :)

    :param poly: polynomial
    :return: Bool... is linear or not
    """
    if poly == 0:
        return True
    poly = sympy.sympify(poly)
    coeff_dict = poly.as_coefficients_dict()
    return all(k.is_symbol for k in list(coeff_dict.keys()))


def is_affine(poly: Expr | int) -> bool:
    """Is the polynomial affine?

    :param poly: polynomial
    :return: Bool... is affine or not
    """
    if poly == 0:
        return True
    poly = sympy.sympify(poly)
    coeff_dict = poly.as_coefficients_dict()
    return all(k.is_symbol or k.is_number for k in list(coeff_dict.keys()))


def poly_symbols(poly: Expr) -> set[Symbol]:
    """Return the set of symbols which appear in a polynomial (a sympy expression or Poly).

    :param poly:
    :return: set of symbols
    """
    return sympy.sympify(poly).as_expr().free_symbols


class SubsNode:
    """
    To prevent replication of subs dicts (taking up tons of memory). These objects
    will patch together substitutions in a tree. Each node only stores the incremental
    changes to the subs dictionaries along with a pointer to the parent. From this data,
    we can construct the entire subs dict.
    """

    def __init__(self, subs: dict[Symbol, Expr | sympy.polys.rings.PolyElement],
                 parent: SubsNode | None = None) -> None:
        self.subs = subs
        self.parent = parent

    def full_subs(self) -> dict[Symbol, sympy.polys.rings.PolyElement | None]:
        """The substitutions of this node merged with those of all its ancestors. RuntimeError if two nodes give
        different values for the same symbol. Note that this adds the ancestors' entries to self.subs in place."""
        output = self.subs
        current_node: SubsNode | None = self
        while True:
            assert current_node is not None
            current_node = current_node.parent
            if current_node is None:
                return output
            new_subs = current_node.subs
            for k, v in new_subs.items():
                if k in output:
                    old = output[k]
                    if old != v:
                        raise RuntimeError(f"Found mismatching duplicate subs, old={k}:{output[k]}, new={k}:{v}")
                output[k] = v


class SolutionSearchNode:
    """
    Similar to SubsNode, instances of this class form a tree. Data is reconstructed by traversing to the root.
    This way we don't have to store the data of all polynomials and all of their substitutions.

    The polynomials are elements of one sparse polynomial ring GF(modulus)[symbols] (see polynomial_ring), shared by
    the whole tree. Setting a symbol to a value is then a ring operation (compose), with no conversion to and from
    sympy expressions, and the cost of an operation grows with the number of terms rather than the number of symbols.

    Usage pattern...
    node = SolutionSearchNode(...) # set root node
    node.run()                     # do a bunch of stuff
    children = nodes.spawn         # get child nodes

    """
    STATE_INIT = 0
    STATE_RUNNING = 1
    STATE_RUN_COMPLETE = 2
    STATE_TEARDOWN_COMPLETE = 3

    EVENT_ELIM_0 = 'elim_zero_poly'
    EVENT_NON0 = 'nonzero_poly'
    EVENT_AFFINE_SUB = 'affine_sub'
    EVENT_QUAD_SUB = 'quad_sub'

    def __init__(
        self,
        initial_subs_node: SubsNode,
        polys: list[Any],
        counter: Counter,
        symbols: list[Symbol] | None = None,
        modulus: int | None = None,
        parent: SolutionSearchNode | None = None,
        groebner_timeout: float = GROEBNER_TIMEOUT_DEFAULT,
        allow_unset: bool = False,
        poly_ring: sympy.polys.rings.PolyRing | None = None,
        groebner_mode: str = GROEBNER_MODE_DEFAULT,
    ) -> None:
        """For the root (parent=None), polys may be sympy expressions and initial_subs_node's values may be numbers or
        sympy expressions; they are converted into poly_ring (built from symbols and modulus when not given). Child
        nodes take their parent's ring elements as they are."""
        self.initial_subs_node = initial_subs_node
        self.parent = parent
        if self.parent is not None:
            self._set_from_parents()
        else:
            if symbols is None or modulus is None or allow_unset is None:
                raise ValueError("Node not properly initialized")
            self.symbols = symbols
            self.modulus = modulus
            self.allow_unset = allow_unset
            self.depth = 0
            self.groebner_timeout = groebner_timeout
            self.groebner_mode = groebner_mode
            self.ff_elements = finite_field_elements(self.modulus)
            self.poly_ring = poly_ring if poly_ring is not None else polynomial_ring(symbols, modulus)
            self.gen_of = dict(zip(self.poly_ring.symbols, self.poly_ring.gens, strict=True))
            polys = [to_ring(self.poly_ring, p) for p in polys]
            initial_subs = self.initial_subs_node.subs
            for k, v in initial_subs.items():
                if v is not UNSET_VAR:
                    initial_subs[k] = to_ring(self.poly_ring, v)
        self.polys = list(polys)
        self.counter = counter
        self._set_id()
        self.TERMINAL = False
        self.UNSOLVEABLE = False
        self.state = self.STATE_INIT

    def run(self) -> None:
        """Apply this node's substitutions, simplify the polys, mark the node terminal if every symbol is set (or the
        polys are gone, when allow_unset), and otherwise make the child nodes in self.spawn."""
        self.state = self.STATE_RUNNING
        self._set_subs_dict_from_subs_node()
        # Substitute before marking unused symbols free: a value can bring in a symbol the polys did not contain
        self._apply_subs()
        self._cleanup_subs_and_symbols()
        if len(self.polys) > 0:
            self._unique_polys()
            self._update_subs_and_polys()
        self._cleanup_subs_and_symbols()
        self._set_subs_node()
        self._check_unset_vars()
        self._set_spawn()
        self.state = self.STATE_RUN_COMPLETE
        self._teardown()
        self.state = self.STATE_TEARDOWN_COMPLETE

    def get_unset_vars(self) -> list[Any]:
        """
        :return: list of symbols not already set by self.subs_dict
        """
        return [g for g in self.symbols if g not in self.subs_dict]

    def has_solution(self) -> bool:
        """
        :return: Bool for if the node has an already set solution
        """
        return self.TERMINAL and (not self.UNSOLVEABLE)

    def get_symbols_in_polys(self) -> set[Symbol]:
        """Get a set of symbols which appear in self.polys

        :return: set
        """
        ring_symbols = self.poly_ring.symbols
        return {ring_symbols[i] for i in self._generator_term_counts()}

    def _generator_term_counts(self) -> Counter:
        """dict generator index -> number of terms of self.polys that contain it (indices of absent generators are
        left out). Powers are not weighted: a term counts once for each generator dividing it."""
        counts: Counter[int] = Counter()
        for p in self.polys:
            for monom in p.itermonoms():
                counts.update(i for i, e in enumerate(monom) if e)
        return counts

    def _teardown(self) -> None:
        if self.parent is not None:
            del self.symbols
            del self.polys
            del self.modulus
            del self.groebner_timeout
            del self.groebner_mode
            del self.allow_unset
            del self.ff_elements
            del self.depth
            del self.subs_dict
            del self.poly_ring
            del self.gen_of

    def _set_from_parents(self) -> None:
        node = self
        depth = 0
        while node.parent is not None:
            node = node.parent
            depth += 1
        self.symbols = node.symbols
        self.modulus = node.modulus
        self.allow_unset = node.allow_unset
        self.groebner_timeout = node.groebner_timeout
        self.groebner_mode = node.groebner_mode
        self.ff_elements = node.ff_elements
        self.poly_ring = node.poly_ring
        self.gen_of = node.gen_of
        self.depth = depth

    def _set_subs_dict_from_subs_node(self) -> None:
        self.subs_dict = self.initial_subs_node.full_subs()

    def _set_subs_node(self) -> None:
        old_subs = self.initial_subs_node.full_subs()
        subs = {k: v for k, v in self.subs_dict.items() if k not in old_subs}
        self.subs_node = SubsNode(subs=subs, parent=self.initial_subs_node)

    def _set_spawn(self) -> None:
        """Unless terminal, branch on the unset symbol that appears in the most terms: one child node per value
        in Z/modulus."""
        output = []
        if not self.TERMINAL:
            # We choose the symbol which appears in the most terms; ties go to the first in self.symbols
            counts = self._generator_term_counts()
            index_of = {s: i for i, s in enumerate(self.poly_ring.symbols)}
            g = max(self.get_unset_vars(), key=lambda s: counts[index_of[s]])
            for c in self.ff_elements:
                subs_copy = self.subs_dict.copy()
                subs_copy[g] = self.poly_ring(c)
                old_subs = self.initial_subs_node.full_subs()
                new_subs = {k: v for k, v in subs_copy.items() if k not in old_subs}
                next_subs_node = SubsNode(subs=new_subs, parent=self.subs_node)
                output.append(SolutionSearchNode(
                    initial_subs_node=next_subs_node, polys=self.polys, counter=self.counter, parent=self))
        self.spawn = output

    def _set_id(self) -> None:
        self.id = "{" + f"D={self.depth}:id=" + tiny_id() + "}"

    def _cleanup_subs_and_symbols(self) -> None:
        """With allow_unset, mark symbols no poly uses as UNSET_VAR and stop tracking them."""
        if self.allow_unset:
            used_symbols = self.get_symbols_in_polys()
            output_symbols = []
            for g in self.symbols:
                if g in used_symbols:
                    output_symbols.append(g)
                else:
                    if g not in self.subs_dict:
                        self.subs_dict[g] = UNSET_VAR
            self.symbols = output_symbols

    def _check_unset_vars(self) -> None:
        """Mark the node terminal if every symbol is set, or, with allow_unset, if no polys are left."""
        if len(self.get_unset_vars()) == 0:
            self.TERMINAL = True
        if self.allow_unset and len(self.polys) == 0:
            self.TERMINAL = True
            for g in self.symbols:
                if g not in self.subs_dict:
                    self.subs_dict[g] = UNSET_VAR

    def _update_subs_and_polys(self) -> None:
        """Update self.subs_dict and self.polys

        :return: None
        """
        n_unset_vars = len(self.get_unset_vars())
        n_polys = len(self.polys)
        if n_polys == 0:
            return
        LOG.debug(f"SolutionSearchNode={self.id}: "
                  f"{n_unset_vars} unset vars & {n_polys} polys")
        while not self.UNSOLVEABLE:
            self._manually_reduce_polys()
            n_old_unset_vars = n_unset_vars
            n_unset_vars = len(self.get_unset_vars())
            # Break if we didn't eliminate any variables
            if n_unset_vars == n_old_unset_vars:
                break
        if self.UNSOLVEABLE:
            self.TERMINAL = True
            return
        if n_unset_vars == 0:
            self.TERMINAL = True
            return
        modified = self._simplify_polys()
        self._cleanup_subs_and_symbols()
        if modified:
            self._update_subs_and_polys()

    def _apply_subs(self, specific_subs: dict[Symbol, sympy.polys.rings.PolyElement] | None = None) -> None:
        """Update self.polys by applying substitutions in self.subs_dict or specific_subs.

        Contract is that we do not remove items from or add items to self.polys.

        :param specific_subs: dict or None... substitutions to apply to self.polys
        :return: None
        """
        subs_to_apply = specific_subs if specific_subs is not None else self.subs_dict
        # Only the generators that still appear need replacing; the rest of subs_to_apply was applied higher up the
        # tree. compose replaces all of them at once.
        present = self.get_symbols_in_polys()
        replacements = [
            (self.gen_of[k], v) for k, v in subs_to_apply.items()
            if v is not UNSET_VAR and k in present
        ]
        if replacements:
            self.polys = [p.compose(replacements) for p in self.polys]

    def _unique_polys(self) -> None:
        self.polys = unique_elements(self.polys)

    def _simplify_polys(self) -> bool:
        """Simplify the polys without changing their zeros: a Groebner basis where self.groebner_mode asks for one
        (see GROEBNER_MODES), otherwise or when that changes nothing, linear_reduce_polys.

        Returns True/False for if self.polys has been modified.

        :return: Bool
        """
        if self.groebner_mode == 'every' or (self.groebner_mode == 'root' and self.depth == 0):
            if self._groebner_simplify_polys():
                return True
            if self.groebner_mode == 'every':
                return False
        reduced = linear_reduce_polys(self.polys, self.modulus)
        if reduced is None:
            return False
        LOG.debug(f"SolutionSearchNode={self.id}: linear reduction took {len(self.polys)} polys to {len(reduced)}")
        self.polys = reduced
        return True

    def _groebner_simplify_polys(self) -> bool:
        """Attempt to simplify ideal for polynomials using Groebner bases until timeout.

        Returns True/False for if self.polys has been modified.

        :return: Bool
        """
        # If not running from the main thread, skip usage of Groebner.
        # For app usage (when we'll be in a worker thread), we have to assume that zero_set args are pretty simple...
        # We need to be in the main thread in order to use timeout_ctx
        # In a browser (Pyodide) Python has no timers, so timeout_ctx cannot work there either
        if not in_main_thread() or not OS_IS_POSIX or not hasattr(signal, 'setitimer'):
            return False
        grob_polys = None
        try:
            with timeout_ctx(self.groebner_timeout):
                grob_polys = ring_ideal_basis(self.polys, self.poly_ring)
        except TimeoutError:
            # The alarm can arrive after the body has finished but before timeout_ctx's own cleanup runs (inside
            # contextlib's __exit__), where timeout_ctx cannot catch it. It is still just a Groebner timeout.
            grob_polys = None
        if grob_polys is None:
            LOG.debug(f"SolutionSearchNode={self.id}: Failed to compute Groebner basis")
            return False
        n_polys = len(self.polys)
        n_grob_polys = len(grob_polys)
        if set(self.polys) == set(grob_polys):
            return False
        LOG.debug(f"SolutionSearchNode={self.id}: Groebner simplified {n_polys} polys to {n_grob_polys}")
        # Groebner can increase sizes of generating sets
        if n_grob_polys > n_polys:
            return False
        self.polys = grob_polys
        return True

    def _manually_reduce_polys(self) -> bool:
        """Make a single pass over self.polys. Each affine polynomial a*g + r with a invertible mod self.modulus is
        solved as g = -a^-1 * r, for the first such g in the order of the ring's generators.

        :return: Bool. Are we modifying the set of polynomials?
        """
        n_polys = len(self.polys)
        del_indices = set()
        modified = False
        for i in range(n_polys):
            p = self.polys[i]
            # remove zero polynomials
            if not p:
                del_indices.add(i)
                modified = True
                self.counter.update([self.EVENT_ELIM_0])
                continue
            # if a poly is non-zero constant, we can never find a zero
            if p.is_ground:
                # Must be non-zero due to previous `if`
                self.TERMINAL = True
                self.UNSOLVEABLE = True
                modified = True
                self.counter.update([self.EVENT_NON0])
                break
            # check for affine terms... linear_combination + const
            if p.is_linear:
                linear_terms = sorted((monom.index(1), coeff) for monom, coeff in p.iterterms() if any(monom))
                for k, a in linear_terms:
                    try:
                        a_inv = pow(int(a), -1, self.modulus)
                    except ValueError:
                        # a is not invertible mod self.modulus
                        continue
                    gen = self.poly_ring.gens[k]
                    g_value = gen - a_inv * p
                    del_indices.add(i)
                    self.subs_dict[self.poly_ring.symbols[k]] = g_value
                    self._apply_subs(specific_subs={self.poly_ring.symbols[k]: g_value})
                    modified = True
                    self.counter.update([self.EVENT_AFFINE_SUB])
                    break
            # The F_2 shortcut (1 + x_1*...*x_k = 0 forces every x_i = 1) was tried and dropped: no speedup.
        if modified:
            polys_copy = [v for i, v in enumerate(self.polys) if i not in del_indices]
            self.polys = polys_copy
            self._unique_polys()
        return modified
