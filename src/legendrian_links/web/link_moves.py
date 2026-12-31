"""The comparison of two Legendrian links in the web app, where at least one has several components.

It asks compare_legendrian_links (link_equivalence.py), which looks for a difference in tb, rot and the linking numbers,
in the Jones polynomials and in the linearized polynomials, and then for grid moves that join the links. web/moves.py is
about two knots.

Components are numbered from 0, as in pd.knots of the diagram that was given and as orientation_flips counts them.

Orientations. The page compares links without their orientations, but compare_legendrian_links compares oriented ones.
The first link keeps the orientation that it is drawn with, that is with the orientation_flips of its own request. The
second one is tried with every choice of components to reverse, 2^n for n components. A choice has the numbers of the
components that are reversed against the drawing. So the plat of a choice gets the flips of the request, changed for
these components (flips_with).

The answers:

- 'same': a chain of moves was found for one choice, and check_link_chain has checked it.
- 'different', for one of two reasons:
  - The numbers of components differ.
  - compare_legendrian_links gives 'different' for every choice. A 'different' for one choice alone decides nothing.
    The reason is the one of the first choice that tb, rot and the linking numbers do not exclude, or these numbers if
    they exclude all choices. docs/code_explanation/comparing_knots.md says why the Jones polynomials, and the
    linearized polynomials, then differ for all of these choices or for none. The program does not use this.
- 'undecided': everything else. It says nothing about the links, which can be the same or different.

Rounds. Each round tries all choices that are left, with its own limits. A choice that is 'different' is not tried
again. The size of the grids that a choice needs depends on it, since the orders of the components that fit do. If the
grids could grow above MAX_SIZE in a round, the choice is left out in this round. It is not 'different' then, and it
stays among those that are left."""
from __future__ import annotations

from collections.abc import Callable, Iterator, Mapping, Sequence
from dataclasses import asdict, dataclass, replace
from fractions import Fraction
from itertools import combinations
from typing import Any, Literal, NamedTuple

from legendrian_links.grid_moves import MAX_SIZE
from legendrian_links.link_equivalence import (
    MAX_COMPONENTS,
    LeftOut,
    LinkComparison,
    LinkReason,
    Order,
    check_link_chain,
    compare_legendrian_links,
    needed_size,
)
from legendrian_links.link_polynomials import FarTriple, MixedShiftPolynomials, Polynomial, polynomials_at
from legendrian_links.move_steps import component_order, steps_page
from legendrian_links.pages import polynomial_text
from legendrian_links.plat_diagram import PlatDiagram
from legendrian_links.web.arguments import BadRequest, LinkRequest, counted
from legendrian_links.web.compute import build_plat
from legendrian_links.web.pairs import diagram_of, pair_label

# The numbers of the components of the second link that are reversed against its drawing, in increasing order
Choice = tuple[int, ...]


class LinkRound(NamedTuple):
    """The limits of one round of the search, as arguments of compare_legendrian_links."""
    max_stabilizations: int
    max_grids: int


# Each round tries all choices of orientations that are left. The first 'same' ends the search
ROUNDS = (LinkRound(0, 20_000), LinkRound(0, 100_000), LinkRound(1, 20_000))
# What the Python code on the page goes on with
LARGER_ROUND = LinkRound(2, 1_000_000)
# Why a search is undecided if all grids that it needs are too large, beside NO_CHAIN and LIMIT_REACHED of LinkReason
GRID_TOO_LARGE = 'GRID_TOO_LARGE'


# --- The two links ---

def orientation_choices(n_components: int) -> Iterator[Choice]:
    """Every choice of components to reverse: none, then fewer before more, then smaller numbers first.

    >>> list(orientation_choices(2))
    [(), (0,), (1,), (0, 1)]
    """
    for number in range(n_components + 1):
        yield from combinations(range(n_components), number)


def flips_with(req: LinkRequest, choice: Choice, n_components: int) -> list[bool]:
    """The orientation_flips of the link of a request after these components are reversed against its drawing."""
    drawn = req.orientation_flips or [False] * n_components
    return [flip != (k in choice) for k, flip in enumerate(drawn)]


def oriented_link(req: LinkRequest, choice: Choice, n_components: int) -> PlatDiagram:
    """The plat of the diagram of a request, with these components reversed against its drawing. It has none of the
    options of the request."""
    flips = flips_with(req, choice, n_components)
    return build_plat(replace(diagram_of(req), lazy_disks=True, orientation_flips=flips))


def drawn_plat(req: LinkRequest) -> PlatDiagram:
    """The plat of a request as it is drawn, without disks or DGAs."""
    return build_plat(replace(req, lazy_disks=True, lch=False, rsft=False, lch_signs=False))


def link_of(req: LinkRequest, which: str) -> PlatDiagram:
    """The plat of a request, as it is drawn: a knot or a link in R^3 with at most MAX_COMPONENTS components. Raises
    BadRequest for others. which, 'first' or 'second', names the link in the message."""
    plat = drawn_plat(req)
    check_link(req, len(plat.knots), which)
    return plat


def check_link(req: LinkRequest, n_components: int, which: str) -> None:
    """Raise BadRequest for a diagram that link_of refuses. It has this number of components."""
    if req.strands_per_handle:
        raise BadRequest(f"The search for moves is for {'knots' if n_components == 1 else 'links'} in R³, and the "
                         f"{which} diagram has {counted(len(req.strands_per_handle), '1-handle')}")
    if n_components > MAX_COMPONENTS:
        raise BadRequest(f"The search for moves takes links with at most {MAX_COMPONENTS} components, and the {which} "
                         f"link has {n_components}")


# --- The answer ---

class LinkNumbers(NamedTuple):
    """tb and rot of each component of a link, by its number, and (i, j, lk) for each two components i < j."""
    tb: tuple[int, ...]
    rot: tuple[int, ...]
    linking: tuple[tuple[int, int, int], ...]


class LinkTry(NamedTuple):
    """One call of compare_legendrian_links: its round, counted from 1, the choice of orientations, the answer, and the
    name of its LinkReason."""
    round: int
    reversed: Choice
    answer: str
    reason: str


class TooLarge(NamedTuple):
    """A try that was not made: its round, counted from 1, the choice of orientations, and the size that a grid could
    need, which is above MAX_SIZE."""
    round: int
    reversed: Choice
    size: int


class Left(NamedTuple):
    """A choice of orientations that an 'undecided' leaves, and the size of needed_size for it."""
    reversed: Choice
    size: int


class ShiftedPolynomials(NamedTuple):
    """The linearized polynomials of a link at all shifts, as text: (s, the polynomials) for some shifts s, and the
    polynomials at every other shift, with s in them."""
    at_shifts: tuple[tuple[int, tuple[str, ...]], ...]
    others: tuple[str, ...]


@dataclass(frozen=True)
class LinkMovesResult:
    """The answer of a search, in plain values, which can be sent between processes and saved."""
    answer: Literal['same', 'undecided', 'different']
    # The numbers of the two links as they are drawn
    first: LinkNumbers
    second: LinkNumbers
    # The name of a LinkReason or GRID_TOO_LARGE. Empty for 'same'
    reason: str = ''
    tries: tuple[LinkTry, ...] = ()
    too_large: tuple[TooLarge, ...] = ()
    # For 'same': the components of the second link that are reversed, and the component order[i] of the second link for
    # each component i of the first one, by the moves that were found
    reversed: Choice | None = None
    order: Order | None = None
    # For JONES_POLYNOMIALS: (twice the power of t, coefficient) for each term of the polynomial of each link
    jones: tuple[tuple[tuple[int, int], ...], ...] = ()
    # For LINEARIZED_POLYNOMIALS: those of each link
    polynomials: tuple[ShiftedPolynomials, ...] = ()
    # For 'undecided'
    left: tuple[Left, ...] = ()
    # The steps of compare_legendrian_links that were left out in some try, each once, with the reasons of page_left_out
    left_out: tuple[LeftOut, ...] = ()
    # The page of steps (move_steps.steps_page), for 'same'
    page: str = ''

    def data(self) -> dict[str, Any]:
        """Everything but the page, as plain values for JSON. from_data reads it."""
        fields = asdict(self)
        del fields['page']
        return fields

    @classmethod
    def from_data(cls, data: dict[str, Any], page: str) -> LinkMovesResult:
        """The result whose data() is data, also after it was written as JSON and read again."""
        fields = {name: _as_tuples(value) for name, value in data.items()}
        for name in ('first', 'second'):
            fields[name] = LinkNumbers(*fields[name])
        kinds: dict[str, Callable[..., Any]] = {
            'tries': LinkTry, 'too_large': TooLarge, 'polynomials': ShiftedPolynomials, 'left': Left,
            'left_out': LeftOut}
        for name, kind in kinds.items():
            fields[name] = tuple(kind(*item) for item in fields[name])
        return cls(**fields, page=page)

    @property
    def compared(self) -> Choice:
        """For a 'different' by polynomials, the choice of orientations whose polynomials are in jones or polynomials:
        the first one that tb, rot and the linking numbers do not exclude."""
        return next(item.reversed for item in self.tries if item.reason != LinkReason.CLASSICAL_INVARIANTS.name)

    @property
    def least_size(self) -> int:
        """The smallest size that a try that was not made could need."""
        return min(size for _, _, size in self.too_large)


def _as_tuples(value: Any) -> Any:
    """A value of JSON with tuples in the place of lists."""
    return tuple(map(_as_tuples, value)) if isinstance(value, list | tuple) else value


def numbers_of(link: PlatDiagram) -> LinkNumbers:
    """tb, rot and the linking numbers of a link in R^3, with the orientations it has."""
    matrix = link.linking_matrix
    assert matrix is not None    # link_of has refused 1-handles
    return LinkNumbers(tuple(int(knot['tb']) for knot in link.knots), tuple(int(knot['rot']) for knot in link.knots),
                       tuple((i, j, int(matrix[i, j])) for i, j in combinations(range(len(link.knots)), 2)))


# --- The polynomials as the page writes them ---

SUPERSCRIPTS = str.maketrans('0123456789+-s', '⁰¹²³⁴⁵⁶⁷⁸⁹⁺⁻ˢ')


def _shifted_text(polynomial: Polynomial, sign: Literal['', '-']) -> str:
    """q^s or q^(-s) times a Laurent polynomial that is not 0, for the sign '' or '-'."""
    if len(polynomial) > 1:
        return f"q{f'{sign}s'.translate(SUPERSCRIPTS)}({polynomial_text(dict(polynomial), 'q')})"
    (power, coefficient), = polynomial
    exponent = f"{sign}s{f'{power:+}' if power else ''}"
    return f"{'' if coefficient == 1 else coefficient}q{exponent.translate(SUPERSCRIPTS)}"


def far_text(triple: FarTriple) -> str:
    """The sum C + q^s A + q^(-s) B of a triple.

    >>> far_text(FarTriple(((1, 2),), ((0, 1), (2, 1)), ((-2, 1), (0, 1)))), far_text(FarTriple((), ((1, 1),), ()))
    ('2q + qˢ(q² + 1) + q⁻ˢ(1 + q⁻²)', 'qˢ⁺¹')
    """
    pure, raised, lowered = triple
    terms = [polynomial_text(dict(pure), 'q')] if pure else []
    terms += [_shifted_text(raised, '')] if raised else []
    terms += [_shifted_text(lowered, '-')] if lowered else []
    return ' + '.join(terms) or '0'


def shifted_polynomials(link: MixedShiftPolynomials) -> ShiftedPolynomials:
    """The sets P(s) of a link as text, with s from Z for some shifts and the sums of T for all others."""
    return ShiftedPolynomials(
        tuple((s, tuple(polynomial_text(dict(polynomial), 'q') for polynomial in sorted(polynomials_at(link, s))))
              for s in link.zero_shifts),
        tuple(map(far_text, sorted(link.far))))


def terms_in_t(polynomial: Mapping[int, int]) -> tuple[tuple[int, int], ...]:
    """A Jones polynomial {power of A: coefficient}, where t = A^(-4), as (twice the power of t, coefficient) for each
    term, with the lowest power of t first."""
    if any(power % 2 for power in polynomial):
        raise RuntimeError(f"A Jones polynomial has only even powers of A, and this one is {dict(polynomial)}")
    return tuple(sorted((-power // 2, coefficient) for power, coefficient in polynomial.items()))


def polynomial_in_t(terms: Sequence[Sequence[int]]) -> list[tuple[str, str]]:
    """What the page writes for the terms of terms_in_t: the sign and coefficient of each term with t, and the power,
    which is empty for t and for a number. Minus signs are those of a printed formula.

    >>> polynomial_in_t([(0, 1), (1, 2), (2, 1), (4, 1)])
    [('1', ''), (' + 2t', '1/2'), (' + t', ''), (' + t', '2')]
    """
    made = []
    for place, (twice, coefficient) in enumerate(terms):
        sign = ('−' if coefficient < 0 else '') if place == 0 else (' − ' if coefficient < 0 else ' + ')
        number = '' if abs(coefficient) == 1 and twice else str(abs(coefficient))
        power = Fraction(twice, 2)
        made.append((sign + number + ('t' if twice else ''), '' if power in (0, 1) else str(power).replace('-', '−')))
    return made or [('0', '')]


# --- The search ---

def reversed_text(choice: Choice) -> str:
    """'component 1' or 'components 0 and 2', for a choice that reverses some.

    >>> reversed_text((1,)), reversed_text((0, 2, 3))
    ('component 1', 'components 0, 2 and 3')
    """
    *others, last = map(str, choice)
    return f"components {', '.join(others)} and {last}" if others else f"component {last}"


def choice_text(choice: Choice) -> str:
    """'as drawn', or which components are reversed.

    >>> choice_text(()), choice_text((0, 1))
    ('as drawn', 'with components 0 and 1 reversed')
    """
    return f"with {reversed_text(choice)} reversed" if choice else 'as drawn'


def link_steps_title(first: LinkRequest, second: LinkRequest, choice: Choice) -> str:
    """The title of the page of steps."""
    return (f"The same Legendrian link: {pair_label(first, second)}"
            f"{f', with {reversed_text(choice)} of the second one reversed' if choice else ''}")


def _difference(comparisons: Sequence[LinkComparison]) -> dict[str, Any]:
    """The reason of a 'different' and what the page shows for it, from the answers for all choices. It is that of the
    first choice that tb, rot and the linking numbers do not exclude."""
    found = next((comparison for comparison in comparisons if comparison.reason is not LinkReason.CLASSICAL_INVARIANTS),
                 comparisons[0])
    return {'reason': found.reason.name, 'jones': tuple(map(terms_in_t, found.jones or ())),
            'polynomials': tuple(map(shifted_polynomials, found.polynomials or ()))
            if found.reason is LinkReason.LINEARIZED_POLYNOMIALS else ()}


def _limit_text(comparison: LinkComparison) -> str:
    """Why the linearized polynomials were left out, if it was at a limit. Raises RuntimeError for a limit that
    compare_legendrian_links cannot reach with the limits of the page."""
    if comparison.too_many_terms is not None:
        terms, most = comparison.too_many_terms
        return f"the differential would need at least {terms:,} terms, more than the limit of {most:,}"
    if comparison.too_many_augmentations is not None:
        number, shift, most = comparison.too_many_augmentations
        return f"a link has {number:,} augmentations at the shift {shift}, more than the limit of {most:,}"
    if comparison.polynomials_limit in ('max_matrices', 'max_bytes'):
        return "counting the augmentations would need too much memory"
    raise RuntimeError(f"The page has no text for the limit {comparison.polynomials_limit}")


def page_left_out(comparison: LinkComparison) -> tuple[LeftOut, ...]:
    """The steps that a comparison left out, and why, as the page says it. If the linearized polynomials were left out
    at a limit, the message in the comparison names arguments of Python functions. Then the page has a text of
    its own."""
    if comparison.polynomials_limit is None:
        return comparison.left_out
    why = _limit_text(comparison)
    return tuple(item._replace(why=why) if item.step == 'linearized polynomials' else item
                 for item in comparison.left_out)


def _undecided_reason(tries: Sequence[LinkTry]) -> str:
    """Why a search is undecided. It is GRID_TOO_LARGE only if no choice that fits tb, rot and the linking numbers was
    tried in any round."""
    if all(item.reason == LinkReason.CLASSICAL_INVARIANTS.name for item in tries):
        return GRID_TOO_LARGE
    limited = any(item.reason == LinkReason.LIMIT_REACHED.name for item in tries)
    return (LinkReason.LIMIT_REACHED if limited else LinkReason.NO_CHAIN).name


def search_links(pair: tuple[LinkRequest, LinkRequest]) -> LinkMovesResult:
    """Compare two links, by the rules at the top of this file. It runs in a child process.

    Raises BadRequest for diagrams that link_of refuses, and RuntimeError if moves were found but do not pass
    check_link_chain or the checks of the steps."""
    first, second = pair
    link, drawn = link_of(first, 'first'), link_of(second, 'second')
    numbers = numbers_of(link), numbers_of(drawn)
    n = len(link.knots)
    if n != len(drawn.knots):
        return LinkMovesResult('different', *numbers, reason=LinkReason.COMPONENTS.name)
    others = {choice: oriented_link(second, choice, n) for choice in orientation_choices(n)}
    # None for a choice that does not fit tb, rot and the linking numbers. It needs no grids
    sizes = {choice: needed_size(link, other) for choice, other in others.items()}
    tries: list[LinkTry] = []
    too_large: list[TooLarge] = []
    different: list[LinkComparison] = []
    left_out: dict[LeftOut, None] = {}
    left = list(others)
    for number, limits in enumerate(ROUNDS, start=1):
        for choice in tuple(left):
            size, other = sizes[choice], others[choice]
            if size is not None and size + limits.max_stabilizations > MAX_SIZE:
                too_large.append(TooLarge(number, choice, size + limits.max_stabilizations))
                continue
            comparison = compare_legendrian_links(link, other, **limits._asdict())
            tries.append(LinkTry(number, choice, comparison.verdict, comparison.reason.name))
            left_out.update(dict.fromkeys(page_left_out(comparison)))
            if comparison.verdict == 'same':
                if comparison.chain is None or not check_link_chain(link, other, comparison.chain):
                    raise RuntimeError('The moves that the search found did not pass the check')
                return LinkMovesResult(
                    'same', *numbers, tries=tuple(tries), too_large=tuple(too_large), reversed=choice,
                    order=component_order(link, other, comparison), left_out=tuple(left_out),
                    page=steps_page(link, other, comparison, title=link_steps_title(first, second, choice)))
            if comparison.verdict == 'different':
                different.append(comparison)
                left.remove(choice)
        if not left:
            return LinkMovesResult('different', *numbers, tries=tuple(tries), left_out=tuple(left_out),
                                   **_difference(different))
    remaining = tuple(Left(choice, size) for choice in left if (size := sizes[choice]) is not None)
    return LinkMovesResult('undecided', *numbers, reason=_undecided_reason(tries), tries=tuple(tries),
                           too_large=tuple(too_large), left=remaining, left_out=tuple(left_out))


# --- Python code that goes on with the search ---

def further_stabilizations(result: LinkMovesResult, item: Left) -> int | None:
    """max_stabilizations for a larger search with a choice that is left, or None if it would find nothing that the page
    has not looked for.

    It is that of LARGER_ROUND, or less if the grids could grow above MAX_SIZE. With less, the larger search only goes
    on where a search of the page reached max_grids. A round that ended without this limit has seen all grids."""
    most = min(LARGER_ROUND.max_stabilizations, MAX_SIZE - item.size)
    if most == LARGER_ROUND.max_stabilizations:
        return most
    last_reasons = {}    # of the last round with each number of stabilizations
    for made in result.tries:
        if made.reversed == item.reversed:
            last_reasons[ROUNDS[made.round - 1].max_stabilizations] = made.reason
    limited = any(reason == LinkReason.LIMIT_REACHED.name for number, reason in last_reasons.items() if number <= most)
    return most if limited else None


def without_code(result: LinkMovesResult) -> tuple[Choice, ...]:
    """The choices that are left and for which link_search_code has no code."""
    return tuple(item.reversed for item in result.left if further_stabilizations(result, item) is None)


def _plat_code(req: LinkRequest, flips: str) -> str:
    """Python code for the link of a request, without disks or DGAs."""
    args = [f"n_strands={req.n_strands}", f"front_crossings={req.crossings}"]
    if req.n_copy > 1:
        args.append(f"n_copy={req.n_copy}")
    if req.reverse_front:
        args.append("reverse_front=True")
    args += [f"orientation_flips={flips}", "lazy_disks=True", "lazy_lch=True", "lazy_rsft=True"]
    return f"ll.PlatDiagram({', '.join(args)})"


def link_search_code(first: LinkRequest, second: LinkRequest, result: LinkMovesResult) -> str:
    """Python code for a larger search between the two links of an 'undecided'. It tries the choices of orientations
    that are left, in the order of the page, and stops at 'same'. It is empty if a larger search would need grids above
    MAX_SIZE for all of them."""
    n = len(result.second.tb)
    choices = [(flips_with(second, item.reversed, n), most) for item in result.left
               if (most := further_stabilizations(result, item)) is not None]
    if not choices:
        return ''
    return '\n'.join([
        "import legendrian_links as ll",
        "from legendrian_links.link_equivalence import compare_legendrian_links",
        "",
        f"first = {_plat_code(first, str(flips_with(first, (), n)))}",
        "# The orientations of the second link that are left, each with max_stabilizations",
        "choices = [",
        *(f"    ({flips}, {most})," for flips, most in choices),
        "]",
        "# This can take long",
        "for flips, stabilizations in choices:",
        f"    second = {_plat_code(second, 'flips')}",
        "    comparison = compare_legendrian_links(first, second, max_stabilizations=stabilizations,",
        f"                                          max_grids={LARGER_ROUND.max_grids:_})",
        "    print(flips, comparison.verdict, comparison.reason)",
        "    if comparison.verdict == 'same':",
        "        break",
        ""])
