"""The Xu symbol of a braid on 3 strands, which decides conjugacy, and the list of its flype forms.

A braid is a word as in transverse.py, which has the functions for users: 1 and 2 are sigma_1 and sigma_2, -1 and -2
their inverses, read from left to right.

Band generators (BM2, (3) on p. 4). a_1 = sigma_1, a_2 = sigma_2 and a_3 = sigma_1^(-1) sigma_2 sigma_1, and
delta = a_2 a_1 = a_3 a_2 = a_1 a_3. These are a_21, a_32 and a_31 of braid_conjugacy.py, with the same delta. On 3
strands a_1, a_2 and a_3 are the only canonical factors other than e and delta. So the normal form there is
delta^m a_(r1) ... a_(rs), and it is that of BM2, Section 2.2.

Xu symbol (BM2, Section 2.3, from the work of P. J. Xu). Take a conjugate delta^m a_(r1) ... a_(rs) with the largest m.
Cycling moves the first letter past delta^m to the end. Read the letters around this cycle, and cut it wherever two
neighbours are different. The lengths of the blocks are the tail (l_1, ..., l_t), up to rotation, and here the
lexicographically smallest rotation is used. Without a cut the tail is (s), and it is empty for s = 0. Two braids on 3
strands are conjugate if and only if their symbols (m; tail) are the same.

Flypes (BM2, p. 2). For integers u, v and w and e = 1 or -1 write

    F(u, v, w, e) = sigma_1^u sigma_2^v sigma_1^w sigma_2^e.

A flype leads from F(u, v, w, e) to F(w, v, u, e). It is positive for e = 1 and negative for e = -1, and it is
non-degenerate if these two braids are not conjugate. This holds if and only if |v| >= 2, the numbers u, v + e and w are
pairwise different, and neither u nor w is 0, e or 2e (BM2, Lemma 1 (i)).

Flype forms. A flype form of a braid X is a (u, v, w, e) with a non-degenerate flype such that X is conjugate to
F(u, v, w, e). Table II of BM2 has the symbols of the F(u, v, w, e) for 8 of the 16 patterns of signs, up to rotation of
the tail. The inverse of F(u, v, w, e) is conjugate to F(-w, -v, -u, -e), which gives the other 8. So the forms of X are
found by comparing the symbols of X and of X^(-1) with every row of the table, and there are finitely many.

Source:

- BM2: J. Birman and W. Menasco, "A note on closed 3-braids", arXiv:0802.1072v2.
"""
from __future__ import annotations

from collections.abc import Iterator
from itertools import pairwise
from typing import NamedTuple

from .braid_conjugacy import _Steps, normal_form, shifted, ultra_summit_element
from .braid_moves import Word, inverse_word, power_word


class XuSymbol(NamedTuple):
    """The symbol (power; tail) of the conjugacy class of a braid on 3 strands (module docstring)."""
    power: int
    tail: tuple[int, ...]


class FlypeForm(NamedTuple):
    """The numbers of the braid F(u, v, w, e) = sigma_1^u sigma_2^v sigma_1^w sigma_2^e (module docstring)."""
    u: int
    v: int
    w: int
    e: int

    def word(self) -> Word:
        """The word of F(u, v, w, e).

        >>> FlypeForm(3, -2, 2, -1).word()
        (1, 1, 1, -2, -2, 1, 1, -2)
        """
        return (*power_word(1, self.u), *power_word(2, self.v), *power_word(1, self.w), *power_word(2, self.e))

    def exchanged(self) -> FlypeForm:
        """(w, v, u, e), where the flype leads."""
        return FlypeForm(self.w, self.v, self.u, self.e)


# ---- the symbol ----

def _rotations(tail: tuple[int, ...]) -> list[tuple[int, ...]]:
    """All rotations of a tail. The empty tail has one."""
    return [tail[place:] + tail[:place] for place in range(max(len(tail), 1))]


def xu_symbol(word: Word, steps: _Steps) -> XuSymbol:
    """The symbol of a word on 3 strands. Raises _LimitReachedError if there are not enough steps.

    >>> xu_symbol((-1, -1, -1, -1, -1, 2), _Steps(100))    # BM2, p. 7
    XuSymbol(power=-5, tail=(1, 1, 1, 1, 2))
    """
    element = ultra_summit_element(normal_form(3, word), steps).braid    # its power is the largest one
    letters = element.factors
    if not letters:
        return XuSymbol(element.power, ())
    around = (*letters, shifted(letters[0], -element.power))    # the last one is where cycling moves the first one
    cuts = [place for place, (one, other) in enumerate(pairwise(around), 1) if one != other]
    if not cuts:
        return XuSymbol(element.power, (len(letters),))
    lengths = [end - start for start, end in pairwise((*cuts, cuts[0] + len(letters)))]
    return XuSymbol(element.power, min(_rotations(tuple(lengths))))


# ---- flypes ----

def is_non_degenerate(u: int, v: int, w: int, e: int) -> bool:
    """Whether F(u, v, w, e) and F(w, v, u, e) are not conjugate, for e = 1 or -1 (BM2, Lemma 1 (i)).

    >>> is_non_degenerate(3, -2, 2, -1), is_non_degenerate(3, 3, 2, -1)    # in the second one v + e = w
    (True, False)
    """
    return abs(v) >= 2 and len({u, v + e, w}) == 3 and not {u, w} & {0, e, 2 * e}


class _Entry(NamedTuple):
    """An entry of a tail in Table II: the number p, q or r plus a shift, or, for ones, so many entries 1."""
    number: str
    shift: int
    ones: bool = False


class _Row(NamedTuple):
    """A row of Table II. The braid is F(u, v, w, e) for p, q and r with the four signs. The power is m minus the number
    p, q or r that is named after m, or just m if that is None."""
    signs: tuple[int, int, int, int]
    power: tuple[int, str | None]
    tail: tuple[_Entry, ...]


def _ones(number: str, shift: int) -> _Entry:
    """1^(number + shift) of the paper."""
    return _Entry(number, shift, True)


# BM2, Table II (p. 7), in the order of the page. p, q and r are |u|, |v| and |w|
TABLE_II = (
    _Row((+1, +1, +1, +1), (3, None), (_Entry('p', -2), _Entry('q', -1), _Entry('r', -2))),
    _Row((-1, +1, +1, +1), (1, 'p'), (_Entry('q', 0), _Entry('r', -1), _ones('p', 0))),
    _Row((+1, -1, +1, +1), (2, 'q'), (_Entry('p', -1), _ones('q', -1), _Entry('r', -1))),
    _Row((+1, +1, -1, +1), (1, 'r'), (_Entry('p', -1), _Entry('q', 0), _ones('r', 0))),
    _Row((+1, +1, +1, -1), (0, None), (_Entry('p', 0), _Entry('q', -1), _Entry('r', 0))),
    _Row((-1, +1, +1, -1), (0, 'p'), (_Entry('q', 0), _Entry('r', 1), _ones('p', -2))),
    _Row((+1, -1, +1, -1), (-1, 'q'), (_Entry('r', 1), _Entry('p', 1), _ones('q', -1))),
    _Row((+1, +1, -1, -1), (0, 'r'), (_Entry('p', 1), _Entry('q', 0), _ones('r', -2))),
)


def _solved(row: _Row, power: int, tail: tuple[int, ...]) -> dict[str, int] | None:
    """The p, q and r for which a row has this power and this tail, as it stands and not up to rotation, or None."""
    n_ones = len(tail) - sum(not entry.ones for entry in row.tail)
    if n_ones < 0:
        return None
    numbers, place = {}, 0
    for number, shift, ones in row.tail:
        length = n_ones if ones else 1
        if ones and any(entry != 1 for entry in tail[place:place + length]):
            return None
        numbers[number] = (n_ones if ones else tail[place]) - shift
        place += length
    m, minus = row.power
    right = place == len(tail) and power == m - (numbers[minus] if minus else 0) and min(numbers.values()) > 0
    return numbers if right else None


def _forms_in_the_table(symbol: XuSymbol) -> Iterator[FlypeForm]:
    """The forms that the rows of Table II give for a symbol, some of them more than once."""
    for tail in _rotations(symbol.tail):
        for row in TABLE_II:
            numbers = _solved(row, symbol.power, tail)
            if numbers is not None:
                u, v, w = (sign * numbers[number] for sign, number in zip(row.signs[:3], 'pqr', strict=True))
                if is_non_degenerate(u, v, w, row.signs[3]):
                    yield FlypeForm(u, v, w, row.signs[3])


def flype_forms(word: Word, steps: _Steps) -> tuple[FlypeForm, ...]:
    """All flype forms of a word on 3 strands, sorted (module docstring). Many braids have none. Raises
    _LimitReachedError if there are not enough steps.

    Every form is checked: its word must have the symbol of the braid. RuntimeError if not, which would be a bug.

    >>> [tuple(form) for form in flype_forms(FlypeForm(-5, 3, -3, -1).word(), _Steps(1000))]    # BM2, p. 9
    [(-5, 3, -3, -1), (-3, -4, 2, -1), (2, -2, -5, -1)]
    """
    symbol = xu_symbol(word, steps)
    forms = set(_forms_in_the_table(symbol))
    # The braid is conjugate to F(-w, -v, -u, -e) if its inverse is conjugate to F(u, v, w, e)
    forms.update(FlypeForm(-w, -v, -u, -e) for u, v, w, e in _forms_in_the_table(
        xu_symbol(inverse_word(word), steps)))
    for form in sorted(forms):
        if xu_symbol(form.word(), steps) != symbol:
            raise RuntimeError(f"flype_forms has a bug: {form} is no form of {word}, which has another symbol")
    return tuple(sorted(forms))
