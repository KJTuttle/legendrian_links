"""The normal rulings of a plat in R^3 as one HTML page, which shows them one at a time on the front.

rulings_page takes the list of normal_rulings (rulings.py), checks it with check_rulings, and makes the page from the
template data/rulings.html. save_rulings writes it as a file. The conventions are those of rulings.py. On the page,
places are counted from the top and crossings from the left, both from 1.

check_rulings does not use the code that makes the list. It reads the definition from the eyes: C. Leverson,
arXiv:1403.4982, Definition 2.8 and Figure 7 for knots, and arXiv:1510.06071v1, Definition 2.11 for links. It also
checks that no ruling is left out or there twice.
"""
from __future__ import annotations

import os
from collections import Counter
from collections.abc import Sequence
from itertools import pairwise
from pathlib import Path
from typing import Any, Literal

from . import pages
from .pages import DATA_FOLDER, FRONT_PARTS, check_title, filled_template, write_page
from .plat_diagram import PlatDiagram
from .rulings import (
    MAX_PAIRINGS,
    MAX_RULINGS,
    NormalRuling,
    NormalRulings,
    RulingFront,
    normal_rulings,
    number_of_endings,
    ruling_front_in_r3,
    ruling_polynomial_from_front,
)

TEMPLATE = DATA_FOLDER / 'rulings.html'
Position = Literal['partners', 'disjoint', 'nested', 'interlaced']


# ---- checking the list ----

def _require(condition: bool, what: str) -> None:
    if not condition:
        raise RuntimeError(f"The list of normal rulings is wrong, so no page is written: {what}")


def _position(eyes: Sequence[int], i: int) -> Position:
    """How the eyes of the places i and i + 1, counted from 0, lie just before a crossing of these places."""
    p, q = ([place for place, eye in enumerate(eyes) if eye == eyes[here]] for here in (i, i + 1))
    if p == q:
        return 'partners'
    if p[1] < q[0] or q[1] < p[0]:
        return 'disjoint'
    outer, inner = (p, q) if p[0] < q[0] else (q, p)
    return 'nested' if inner[1] < outer[1] else 'interlaced'


def _allows_degree(rho: int, degree: int) -> bool:
    """Whether the degree of a crossing is 0 mod rho. For rho = 0 it has to be 0."""
    return degree == 0 or (rho != 0 and degree % rho == 0)


def _check_ruling(front: RulingFront, ruling: NormalRuling) -> None:
    """Raises RuntimeError if this is not a rho-graded normal ruling of the front with the right power of z."""
    name = f"the ruling with the switches {ruling.switches}"
    n, m = front.n_strands, len(front.front_crossings)
    _require(ruling.switches == tuple(t for t in range(1, m + 1) if t in ruling.switches),
             f"{name} does not name crossings from left to right")
    _require(len(ruling.eyes) == m + 1, f"{name} does not have its eyes before each crossing and at the right end")
    _require(ruling.eyes[0] == tuple(eye for eye in range(1, n // 2 + 1) for _ in range(2)),
             f"{name} does not start at the left cusps")
    for t, (i, degree) in enumerate(zip(front.front_crossings, front.degrees, strict=True), 1):
        before = ruling.eyes[t - 1]
        after = list(before)
        position = _position(before, i)
        _require(position != 'partners', f"in {name} the two edges of an eye cross at crossing {t}")
        if t in ruling.switches:
            _require(position != 'interlaced', f"{name} has a switch between interlaced eyes at crossing {t}")
            _require(_allows_degree(front.rho, degree), f"{name} has a switch of degree {degree} at crossing {t}")
        else:
            after[i], after[i + 1] = after[i + 1], after[i]
        _require(ruling.eyes[t] == tuple(after), f"{name} has a wrong eye after crossing {t}")
    end = ruling.eyes[-1]
    _require(end[::2] == end[1::2], f"{name} does not close at the right cusps")
    _require(ruling.power == len(ruling.switches) - n // 2 + front.n_components, f"{name} has a wrong power of z")


def _number_before(front: RulingFront, ruling: NormalRuling, max_pairings: int | None) -> int:
    """How many rulings of the front come before this one: those that agree with it up to a crossing, and have a switch
    there where this one has none. Each sweep has max_pairings to itself. It keeps only pairings that the sweep of the
    whole front keeps too, so it stays within a limit that is enough for that one."""
    number = 0
    for t, (i, degree) in enumerate(zip(front.front_crossings, front.degrees, strict=True), 1):
        here = ruling.eyes[t - 1]
        if t in ruling.switches or _position(here, i) == 'interlaced' or not _allows_degree(front.rho, degree):
            continue
        partners = tuple(next(other for other, eye in enumerate(here) if eye == here[place] and other != place)
                         for place in range(front.n_strands))
        number += number_of_endings(front, partners, t, max_pairings)
    return number


def check_rulings(front: RulingFront, found: NormalRulings, max_rulings: int, max_pairings: int | None = None) -> None:
    """Check what normal_rulings found for a front with these limits. Every ruling is checked on its own, and the list
    as a whole:

    - It is in its order, so no ruling is there twice.
    - The number of all rulings is that of the ruling polynomial.
    - If the list has all rulings, their terms add up to the ruling polynomial.
    - Otherwise it has max_rulings rulings, and as many come before the last one as are listed before it.

    :raises RuntimeError: if something is wrong
    :raises SweepLimitError: if one of the sweeps keeps more than max_pairings pairings. That does not happen if
        normal_rulings stayed within this limit
    """
    _require(found.degrees == front.degrees, "it has other degrees")
    for ruling in found.rulings:
        _check_ruling(front, ruling)
    crossings = range(1, len(front.front_crossings) + 1)
    order = [[t not in ruling.switches for t in crossings] for ruling in found.rulings]
    _require(all(one < other for one, other in pairwise(order)),
             "a ruling is there twice or in a wrong place")
    # This is the sweep that normal_rulings counts with, so it needs no limit of its own
    polynomial = ruling_polynomial_from_front(*front)
    _require(found.number == sum(polynomial.values()), "the number of all rulings is not that of the ruling polynomial")
    if found.is_complete:
        _require(Counter(ruling.power for ruling in found.rulings) == polynomial,
                 "the terms do not add up to the ruling polynomial")
        return
    _require(len(found.rulings) == max_rulings < found.number, "it has a wrong length")
    _require(_number_before(front, found.rulings[-1], max_pairings) == max_rulings - 1,
             "a ruling before the last one is left out")


# ---- the sentences ----

def _power_text(power: int) -> str:
    """z to a power, for example z² or 1."""
    return pages.power_text('z', power)


def polynomial_text(polynomial: dict[int, int]) -> str:
    """A ruling polynomial {power of z: coefficient}, the highest power first.

    >>> polynomial_text({0: 2, 2: 1}), polynomial_text({1: 3, 3: 1}), polynomial_text({})
    ('z² + 2', 'z³ + 3z', '0')
    """
    return pages.polynomial_text(polynomial, 'z')


def _definition(is_link: bool) -> str:
    source = 'arXiv:1510.06071v1, Definition 2.11' if is_link else 'arXiv:1403.4982, Definition 2.8 and Figure 7'
    return ("A normal ruling divides the front into eyes: each eye starts at a left cusp, ends at a right cusp, and "
            "has two strands as its edges in between. At a crossing two eyes pass through each other along the "
            "strands, or both turn back there, which is called a switch and is allowed only if the eyes are disjoint "
            f"or nested (C. Leverson, {source}).")


def _rho_text(rho: int) -> str:
    """rho = ... with spaces at which a line does not break."""
    return f'ρ\u00a0=\u00a0{rho}'


def _grading_text(rho: int) -> str:
    if rho == 0:
        return f"{_rho_text(rho)} (graded rulings): a switch is allowed only at a crossing of degree 0."
    if rho == 1:
        return f"{_rho_text(rho)} (ungraded rulings): a switch is allowed at a crossing of any degree."
    return f"{_rho_text(rho)}: a switch is allowed only at a crossing whose degree is divisible by {rho}."


def _number_text(found: NormalRulings) -> str:
    listed = len(found.rulings)
    if found.number == 0:
        return "This front has no such ruling."
    if not found.is_complete:
        shown = "only the first one is" if listed == 1 else f"only the first {listed:,} are"
        return (f"There are {found.number:,} such rulings, and {shown} shown here. At the first crossing where two "
                "rulings differ, the one with a switch there comes first.")
    return ("There is one such ruling, and it is shown here." if listed == 1 else
            f"There are {listed:,} such rulings, and all of them are shown here.")


def _no_ruling_text(front: RulingFront) -> str:
    source = 'arXiv:1403.4982' if front.n_components == 1 else 'arXiv:1510.06071v1'
    return (f"So the DGA of this front has no ρ-graded augmentation to any field, for {_rho_text(front.rho)} "
            f"(C. Leverson, {source}, Theorem 1.1).")


def _potentials_text(front: RulingFront, maslov_shifts: Sequence[int] | None) -> str:
    shifts = [0] * front.n_components if maslov_shifts is None else list(maslov_shifts)
    text = (f"This is a link with {front.n_components} components. The degrees of the crossings between two components "
            f"depend on the Maslov potentials of the components")
    text += ("." if front.rho == 1 else ", and so do the rulings.")
    text += f" The shifts used here are maslov_shifts = {shifts}."
    return text + (f" For {_rho_text(1)} they do not change the rulings." if front.rho == 1 else "")


def _summary(front: RulingFront, maslov_shifts: Sequence[int] | None) -> list[str]:
    """The sentences at the top of the page, below the definition."""
    polynomial = polynomial_text(ruling_polynomial_from_front(*front))
    lines = [f"The plat has {front.n_strands} strands and front_crossings = {list(front.front_crossings)}.",
             _grading_text(front.rho), f"The ruling polynomial is {polynomial}."]
    if front.n_components > 1:
        lines.append(_potentials_text(front, maslov_shifts))
    return lines


# ---- the page ----

def _ruling_data(front: RulingFront, ruling: NormalRuling) -> dict[str, Any]:
    """A ruling for the page. positions says how the two eyes lie at each crossing."""
    positions = [_position(eyes, i) for eyes, i in zip(ruling.eyes[:-1], front.front_crossings, strict=True)]
    return {'switches': ruling.switches, 'eyes': ruling.eyes, 'positions': positions, 'power': ruling.power,
            'term': _power_text(ruling.power)}


def _page_data(title: str, front: RulingFront, found: NormalRulings, maslov_shifts: Sequence[int] | None
               ) -> dict[str, Any]:
    """The data of the page. number is a text, as it can be too large for the numbers of JavaScript."""
    return {'title': title, 'definition': _definition(front.n_components > 1),
            'summary': _summary(front, maslov_shifts), 'numberText': _number_text(found),
            'noRuling': None if found.number else _no_ruling_text(front), 'isComplete': found.is_complete,
            'number': f'{found.number:,}', 'strands': front.n_strands, 'places': front.front_crossings,
            'degrees': front.degrees, 'graded': [_allows_degree(front.rho, degree) for degree in front.degrees],
            'rho': front.rho, 'components': front.n_components,
            'rulings': [_ruling_data(front, ruling) for ruling in found.rulings]}


def rulings_page(pd: PlatDiagram, rho: int = 0, *, maslov_shifts: Sequence[int] | None = None,
                 max_rulings: int = MAX_RULINGS, max_pairings: int | None = MAX_PAIRINGS, title: str | None = None
                 ) -> str:
    """The page of save_rulings as text, with the same arguments. check_rulings checks every ruling and the list before
    the page is made. Raises what save_rulings raises, except for FileExistsError.

    >>> import legendrian_links as ll
    >>> rulings_page(ll.PlatDiagram(n_strands=4, front_crossings=[1, 1, 1]), title='The trefoil')[:15]
    '<!DOCTYPE html>'
    """
    check_title(title)
    found = normal_rulings(pd, rho, maslov_shifts, max_rulings, max_pairings)
    front = ruling_front_in_r3(pd, rho, maslov_shifts)
    check_rulings(front, found, max_rulings, max_pairings)
    title = "Normal rulings of a plat" if title is None else title
    return filled_template(TEMPLATE, title, _page_data(title, front, found, maslov_shifts), FRONT_PARTS)


def save_rulings(path: str | os.PathLike[str], pd: PlatDiagram, rho: int = 0, *,
                 maslov_shifts: Sequence[int] | None = None, max_rulings: int = MAX_RULINGS,
                 max_pairings: int | None = MAX_PAIRINGS, title: str | None = None, overwrite: bool = False) -> Path:
    """Write the rho-graded normal rulings of a plat in R^3 as one HTML file, which a browser shows one at a time on the
    front, with the eyes in colours. Returns the path. The file needs no network and no other file.

    Before the file is written, check_rulings checks every ruling and the list again. If there are more than max_rulings
    rulings, the page shows the first ones and says how many there are. If there is none, it shows the front and says
    so.

    :param maslov_shifts, max_rulings, max_pairings: as in normal_rulings
    :param title: the title of the page
    :param overwrite: whether a file that is there already may be replaced

    Raises what normal_rulings raises: ValueError for a plat with 1-handles and if rho-graded rulings are not defined,
    and SweepLimitError over max_pairings pairings. Raises TypeError if title is not a string, RuntimeError if the check
    fails, and FileExistsError if the file is there and overwrite is False. In all these cases nothing is written.

    >>> import tempfile
    >>> import legendrian_links as ll
    >>> with tempfile.TemporaryDirectory() as folder:
    ...     path = save_rulings(Path(folder) / 'rulings.html', ll.PlatDiagram(n_strands=4, front_crossings=[1, 1, 1]))
    ...     path.name, path.read_text(encoding='utf-8')[:15]
    ('rulings.html', '<!DOCTYPE html>')
    """
    page = rulings_page(pd, rho, maslov_shifts=maslov_shifts, max_rulings=max_rulings, max_pairings=max_pairings,
                        title=title)
    return write_page(path, page, overwrite)
