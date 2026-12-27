"""Moves between braids that keep the transverse closure, written out as conjugations and positive stabilizations.

A braid on n strands is a word as in transverse.py, which has the functions for users: k is sigma_k and -k its inverse,
read from left to right. Conjugating X by c gives c^(-1) X c.

Steps. A conjugation, a positive stabilization (B on n strands goes to B sigma_n on n + 1 strands) and its inverse, a
destabilization, keep the transverse closure (NT, Proposition 4 on p. 3), also of links (NT, p. 1). A negative
stabilization, with sigma_n^(-1), is another transverse link and never a step. Every move here is a list of steps.

Destabilization. If n - 1 is a letter of the word exactly once and -(n - 1) is not, the word is rotated so that n - 1 is
its last letter, and this letter is left out. A rotation is a conjugation.

Swap. Write s = sigma_(n-1) and t = sigma_n. For words a and b with letters below n - 1 in absolute value and an integer
v other than 0, the braids a s^v b s and a s b s^v have the same transverse closure, by these steps:

1. conjugate a s^v b s by a s, which gives s^(v-1) b s a s;
2. stabilize, which gives s^(v-1) b s a s t on n + 1 strands;
3. conjugate by (a s t)^(-1) t^(v-1) s^(-1), which gives s a s b s^(v-1) t;
4. destabilize, which gives s a s b s^(v-1);
5. conjugate by s, which gives a s b s^v.

Step 3 uses that t commutes with a and b, and that s t s^k = t^k s t and t s t^k = s^k t s for every integer k:

    s t^(1-v) (a s t) s^(v-1) b s t^(v-1) s^(-1) = s a t^(1-v) t^(v-1) s t b s t^(v-1) s^(-1)
        = s a s b t s t^(v-1) s^(-1) = s a s b s^(v-1) t.

For v = -1 the swap is an exchange move (NT, p. 5), and on 3 strands it is a positive flype (BM, p. 2). The same with
s^(-1) in place of the single s is a negative flype on 3 strands. It can change the transverse knot (BM, Theorem 3), so
it is not a move here.

Both ends. Conjugation by the half twist sends sigma_i to sigma_(n - i). So a move at sigma_1 is one at sigma_(n-1)
after one more conjugation.

Sources:

- NT: L. Ng and D. Thurston, "Grid diagrams, braids, and contact geometry", arXiv:0812.3665v2.
- BM: J. Birman and W. Menasco, "A note on transversal knots which are closed 3-braids", arXiv:math/0703669v3.
"""
from __future__ import annotations

from collections.abc import Iterator
from typing import Literal, NamedTuple

Word = tuple[int, ...]


class Step(NamedTuple):
    """A step from one braid to the next one, and the braid after it as a word on n_strands strands. For a conjugation,
    by^(-1) before by = after."""
    kind: Literal['conjugation', 'stabilization', 'destabilization']
    n_strands: int
    word: Word
    by: Word | None = None


# ---- words ----

def inverse_word(word: Word) -> Word:
    """The word of the inverse braid."""
    return tuple(-k for k in reversed(word))


def power_word(k: int, exponent: int) -> Word:
    """sigma_k^exponent, for any integer exponent."""
    return (k,) * exponent if exponent >= 0 else (-k,) * -exponent


def half_twist(n: int) -> Word:
    """The half twist on n strands. Conjugation by it sends sigma_i to sigma_(n - i).

    >>> half_twist(4)
    (1, 2, 1, 3, 2, 1)
    """
    return tuple(k for top in range(1, n) for k in range(top, 0, -1))


def turned(n: int, word: Word) -> Word:
    """The word with sigma_(n - i) in place of sigma_i, which is its conjugate by the half twist."""
    return tuple(n - k if k > 0 else -n - k for k in word)


# ---- moves ----

def swap_steps(n: int, a: Word, v: int, b: Word) -> list[Step]:
    """The five steps from a s^v b s to a s b s^v on n strands (module docstring)."""
    s, t = n - 1, n
    before, after = (*power_word(s, v - 1), *b, s, *a, s), (s, *a, s, *b, *power_word(s, v - 1))
    return [Step('conjugation', n, before, (*a, s)),
            Step('stabilization', n + 1, (*before, t)),
            Step('conjugation', n + 1, (*after, t), (*inverse_word((*a, s, t)), *power_word(t, v - 1), -s)),
            Step('destabilization', n, after),
            Step('conjugation', n, (*a, s, *b, *power_word(s, v)), (s,))]


def _destabilizations_at_the_end(n: int, word: Word) -> Iterator[tuple[int, list[Step]]]:
    """The place of the only letter n - 1, if there is one, and the step after the rotation that makes it the last."""
    if word.count(n - 1) == 1 and 1 - n not in word:
        place = word.index(n - 1)
        yield place, [Step('destabilization', n - 1, word[place + 1:] + word[:place])]


def _swaps_at_the_end(n: int, word: Word) -> Iterator[tuple[int, list[Step]]]:
    """The places of the letters n - 1 that can be the single s of a swap, each with the steps after the rotation that
    makes it the last letter. The other letters n - 1 and -(n - 1) are one block of equal letters, and other letters
    are between s and the block on both sides. v = 1 is left out, since the swap then changes nothing."""
    for place, k in enumerate(word):
        if k != n - 1:
            continue
        rest = word[place + 1:] + word[:place]
        block = [i for i, letter in enumerate(rest) if abs(letter) == n - 1]
        if not block or len({rest[i] for i in block}) > 1 or block[-1] - block[0] != len(block) - 1:
            continue
        a, b = rest[:block[0]], rest[block[-1] + 1:]
        v = len(block) if rest[block[0]] > 0 else -len(block)
        if a and b and v != 1:
            yield place, swap_steps(n, a, v, b)


def moves(n: int, word: Word) -> Iterator[list[Step]]:
    """The destabilizations and the swaps that a word shows, at sigma_(n-1) and at sigma_1, each as its steps from the
    word on.

    >>> [move[-1] for move in moves(3, (1, 1, 1, 2))]
    [Step(kind='destabilization', n_strands=2, word=(1, 1, 1), by=None)]
    """
    for twist in ((), half_twist(n)) if n > 2 else ((),):
        at_the_end = turned(n, word) if twist else word
        for find in (_destabilizations_at_the_end, _swaps_at_the_end):
            for place, steps in find(n, at_the_end):
                start, rest = at_the_end[:place + 1], at_the_end[place + 1:]
                yield [Step('conjugation', n, rest + start, twist + start), *steps]
