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

The search for a chain of these moves (find_steps). There is one side for each of the two braids. A side is a list of
conjugacy classes, which its braid leads to, breadth first.

- A class is given by a word. It is new if the element of its ultra summit set that ultra_summit_element finds is not
  known on this side. Then the elements of the ultra summit set are listed, with at most MAX_CLASS_STEPS steps.
- To find moves, words for the braids of the class are listed: its own word and those of the listed elements, up to half
  of the MAX_CLASS_WORDS places, and then the words that one relation of the braid group leads to from these. A word
  stands for all its rotations. Every move that a word shows leads to a class.
- There are two such lists, each with MAX_CLASS_WORDS places. One extends its words in the order in which they came, and
  the other a shortest one first. Each finds chains that the other misses: words from the normal form can be long, and
  they and the words from them can fill the first list, while the second can miss moves that only longer words show.
- The two sides take turns, class by class. They meet when an element of a new class is known on the other side. The
  chain then has the steps of one side to this element and those of the other side backwards.

What a side reaches does not depend on the other side, so exchanging the two braids does not change whether a chain is
found. The search is not complete: a chain can need braids with more strands than its two ends, or words that are not
listed. So a search without a chain proves nothing.

The search for a transverse stabilization (find_stabilization). A braid B sigma_n^(-1) on n + 1 strands, with B a word
on the first n strands, is a negative stabilization of B, and its closure is the transverse stabilization of that of B
(NT, Proposition 3). This search looks for steps from one braid to such a braid. The negative stabilization itself is
no step, so it is only ever where a chain ends.

- A word shows such a braid at its last end if -(n - 1) is a letter exactly once and n - 1 is not. For the word
  u, -(n - 1), v, conjugation by u sigma_(n-1)^(-1) gives v u sigma_(n-1)^(-1), and B = v u. The same at its first end,
  with sigma_1, after conjugation by the half twist (shown_stabilization).
- The given word is looked at first, which takes no steps of the limit. Then the search goes through conjugacy classes
  breadth first, as one side of find_steps does. All listed words of a class are looked at when it is entered, before
  the moves from it lead on.

This search is not complete either, so if it finds nothing, that proves nothing.

Sources:

- NT: L. Ng and D. Thurston, "Grid diagrams, braids, and contact geometry", arXiv:0812.3665v2.
- BM: J. Birman and W. Menasco, "A note on transversal knots which are closed 3-braids", arXiv:math/0703669v3.
"""
from __future__ import annotations

from collections.abc import Iterator, Sequence
from contextlib import suppress
from dataclasses import dataclass, field
from heapq import heappop, heappush
from itertools import pairwise
from typing import Literal, NamedTuple

from .braid_conjugacy import (
    Conjugate,
    Links,
    NormalForm,
    _conjugation,
    _LimitReachedError,
    _Steps,
    _without_pairs,
    explore,
    normal_form,
    ultra_summit_element,
)

Word = tuple[int, ...]

MAX_CLASS_STEPS = 5_000    # the most steps for listing the ultra summit set of one class
MAX_CLASS_WORDS = 1_000    # the most words in each of the two lists of words for the braids of one class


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


# ---- the words of a class ----

def _first_rotation(word: Word) -> int:
    """The place at which the smallest rotation of a word starts."""
    return min(range(len(word)), key=lambda place: word[place:] + word[:place], default=0)


def _rewritten(first: Word) -> Word | None:
    """What a relation of the braid group makes of two or three letters, or None if there is none for them:

    - k and -k are left out;
    - two letters that differ by at least 2 in absolute value are exchanged;
    - for i and j that differ by 1, i j i = j i j, and i j^e i^(-1) = j^(-1) i^e j for e = 1 and -1. The same holds with
      all signs changed."""
    i, j = first[0], first[1]
    if len(first) == 2:
        return () if i == -j else (j, i) if abs(abs(i) - abs(j)) > 1 else None
    if abs(abs(i) - abs(j)) != 1 or abs(first[2]) != abs(i):
        return None
    sign, e = (1 if i > 0 else -1), (1 if j > 0 else -1)
    if first[2] == i:
        return (j, i, j) if e == sign else None
    return -sign * abs(j), e * abs(i), sign * abs(j)


def _neighbours(word: Word) -> Iterator[tuple[Word, Word]]:
    """The words that one relation at any place of a cyclic word leads to, each with a braid that conjugates the word to
    it."""
    for place in range(len(word)):
        rotated = word[place:] + word[:place]
        for length in range(2, min(3, len(word)) + 1):
            new = _rewritten(rotated[:length])
            if new is not None:
                yield new + rotated[length:], word[:place]


class _Origin(NamedTuple):
    """Where a word of a class comes from: a braid by conjugates that of the word before it, that of an element of the
    ultra summit set, or, if start is None, that of the word of the class, to that of this word."""
    start: Word | NormalForm | None
    by: Word


@dataclass
class _Class:
    """A conjugacy class on one side of the search. The word of the class is the end of the steps, which start at a word
    of the class before it."""
    n_strands: int
    word: Word
    element: Conjugate    # an element of the ultra summit set, and a braid that conjugates the word of the class to it
    links: Links    # the elements that were found
    before: tuple[_Class, Word] | None = None
    steps: Sequence[Step] = ()
    words: dict[Word, _Origin] = field(default_factory=dict)

    def list_words(self, steps: _Steps) -> Iterator[Word]:
        """The words of both lists (module docstring), each as its smallest rotation. A word that is in both comes once.
        Raises _LimitReachedError."""
        for shortest_first in (False, True):
            yield from self._list(shortest_first, steps)

    def _list(self, shortest_first: bool, steps: _Steps) -> Iterator[Word]:
        """Make one of the two lists, and give the words that are not in self.words yet, which gets them."""
        listed: set[Word] = set()
        todo: list[tuple[int, int, Word]] = []    # a heap of the words to extend

        def add(word: Word, start: Word | NormalForm | None, by: Word = ()) -> Iterator[Word]:
            cut = _first_rotation(word)
            rotated = word[cut:] + word[:cut]
            if rotated in listed:
                return
            steps.take()
            heappush(todo, (len(rotated) if shortest_first else 0, len(listed), rotated))
            listed.add(rotated)
            if rotated not in self.words:
                self.words[rotated] = _Origin(start, by + word[:cut])
                yield rotated

        yield from add(self.word, None)
        for element in self.links:
            if len(listed) >= MAX_CLASS_WORDS // 2:
                break
            yield from add(element.word(), element)
        while todo:
            *_, word = heappop(todo)
            for other, by in _neighbours(word):
                if len(listed) >= MAX_CLASS_WORDS:
                    return
                yield from add(other, word, by)

    def to_element(self, element: NormalForm) -> Word:
        """A braid that conjugates the braid of the word of the class to an element that was found."""
        return (self.element.by * _conjugation(self.links, element)).word()

    def to_word(self, word: Word) -> Word:
        """A braid that conjugates the braid of the word of the class to that of one of the words."""
        by: Word = ()
        while True:
            start, last = self.words[word]
            by = last + by
            if start is None:
                return by
            if isinstance(start, NormalForm):
                return self.to_element(start) + by
            word = start

    def chain(self, element: NormalForm) -> list[Step]:
        """The steps from the braid of this side to an element of this class that was found."""
        return self._from_the_start(Step('conjugation', self.n_strands, element.word(), self.to_element(element)))

    def chain_to_word(self, word: Word) -> list[Step]:
        """The steps from the braid of this side to one of the words of this class."""
        return self._from_the_start(Step('conjugation', self.n_strands, word, self.to_word(word)))

    def _from_the_start(self, last: Step) -> list[Step]:
        """The steps from the braid of this side to the word of this class, and then the last one."""
        chain = [last]
        here = self
        while here.before is not None:
            before, word = here.before
            chain = [Step('conjugation', before.n_strands, word, before.to_word(word)), *here.steps, *chain]
            here = before
        return chain


# ---- the search ----

class _Side:
    """The classes that the moves lead to from one braid."""

    def __init__(self, n: int, word: Word, max_steps: int) -> None:
        self.n_strands, self.word = n, word
        self.steps = _Steps(max_steps)
        self.classes: list[_Class] = []
        self.known: dict[NormalForm, _Class] = {}    # the elements that were found, each with a class that has it
        self.entered: set[tuple[int, Word]] = set()    # the words that led to a class, by their smallest rotations
        self.n_done = 0    # how many of the classes were searched for moves
        self.ended = False

    def _enter(self, n: int, word: Word, before: tuple[_Class, Word] | None, steps: Sequence[Step]
               ) -> Iterator[_Class]:
        """The class of a word, if it is new. Raises _LimitReachedError."""
        cut = _first_rotation(word)
        if (n, word[cut:] + word[:cut]) in self.entered:
            return
        self.entered.add((n, word[cut:] + word[:cut]))
        self.steps.take()
        element = ultra_summit_element(normal_form(n, word), self.steps)
        if element.braid in self.known:
            return
        links: Links = {}
        listing = _Steps(min(MAX_CLASS_STEPS, self.steps.max_steps - self.steps.used))
        with suppress(_LimitReachedError):    # then links has what was found so far
            explore(element.braid, None, listing, links)
        self.steps.used += listing.used
        new = _Class(n, word, element, links, before, steps)
        self.classes.append(new)
        for braid in links:
            self.known.setdefault(braid, new)
        yield new

    def turn(self) -> Iterator[_Class]:
        """Enter the braid of this side, or search the next class for moves, and give each new class as it comes."""
        try:
            if not self.classes:
                yield from self._enter(self.n_strands, self.word, None, ())
            elif self.n_done < len(self.classes):
                here = self.classes[self.n_done]
                self.n_done += 1
                for word in here.list_words(self.steps):
                    for move in moves(here.n_strands, word):
                        yield from self._enter(move[-1].n_strands, move[-1].word, (here, word), move)
            else:
                self.ended = True
        except _LimitReachedError:
            self.ended = True


def _backwards(n: int, word: Word, chain: Sequence[Step]) -> list[Step]:
    """The steps from the end of a chain back to its start, a word on n strands."""
    ends = [(n, word), *((step.n_strands, step.word) for step in chain)]
    result = []
    for (before, _), step in zip(pairwise(ends), chain, strict=True):
        if step.kind == 'conjugation':
            result.append(Step('conjugation', *before, inverse_word(step.by or ())))
        else:
            result.append(Step('destabilization' if step.kind == 'stabilization' else 'stabilization', *before))
    return result[::-1]


def _short_word(n: int, word: Word) -> Word:
    """A word without neighbours k, -k that conjugates every braid to the same one as the given word: this word without
    such neighbours, or the word of its normal form without powers of the central braid, if that is shorter."""
    return min(_without_pairs(word), normal_form(n, word).with_central_power_removed().word(), key=len)


def _joined(chain: Sequence[Step]) -> list[Step]:
    """The chain with neighbouring conjugations put together, without those that change nothing, and with words for the
    braids that have no neighbours k, -k."""
    result: list[Step] = []
    for step in chain:
        if step.kind == 'conjugation' and result and result[-1].kind == 'conjugation':
            step = step._replace(by=(result.pop().by or ()) + (step.by or ()))
        result.append(step._replace(word=_without_pairs(step.word)))
    result = [step if step.by is None else step._replace(by=_short_word(step.n_strands, step.by)) for step in result]
    return [step for step in result if step.by != ()]


def find_steps(first: tuple[int, Word], second: tuple[int, Word], max_steps: int) -> list[Step] | None:
    """Steps from one braid to another, each given as its number of strands and a word, or None if the search finds
    none (module docstring). Each of the two sides has max_steps. A step here is a cycling, a decycling, a canonical
    factor looked at, a new word of a class or a word that leads to a class. The chain is not checked here."""
    sides = _Side(*first, max_steps), _Side(*second, max_steps)
    while not (sides[0].ended and sides[1].ended):
        for side, other in (sides, sides[::-1]):
            for new in side.turn():
                common = next((element for element in new.links if element in other.known), None)
                if common is None:
                    continue
                classes = (new, other.known[common]) if side is sides[0] else (other.known[common], new)
                there, back = (each.chain(common) for each in classes)
                return _joined([*there, *_backwards(*second, back)])
    return None


# ---- the search for a transverse stabilization ----

def shown_stabilization(n: int, word: Word) -> tuple[list[Step], Word] | None:
    """The steps from a word on n strands to B sigma_(n-1)^(-1) and the word B on n - 1 strands, if the word shows them
    at its last end or else at its first end (module docstring). There is no step if the word already ends like this,
    and otherwise one conjugation. None if the word shows nothing, as for n = 1, where there is no letter.

    >>> shown_stabilization(4, (1, 1, -2, -3, 1))
    ([Step(kind='conjugation', n_strands=4, word=(1, 1, 1, -2, -3), by=(1, 1, -2, -3))], (1, 1, 1, -2))
    """
    if n < 2:
        return None
    last = 1 - n
    for twist in ((), half_twist(n)) if n > 2 else ((),):
        at_the_end = turned(n, word) if twist else word
        if at_the_end.count(last) != 1 or -last in at_the_end:
            continue
        place = at_the_end.index(last)
        before, after = at_the_end[:place], at_the_end[place + 1:]
        smaller = after + before
        by = twist + ((*before, last) if after else ())
        return [Step('conjugation', n, (*smaller, last), by)] if by else [], smaller
    return None


def _entered_classes(side: _Side) -> Iterator[_Class]:
    """The classes of one side, breadth first, each when it is entered. The words of a class must be listed before the
    next class is asked for, since the moves are those that the listed words show. Raises _LimitReachedError."""
    yield from side._enter(side.n_strands, side.word, None, ())
    for here in side.classes:    # this list grows while the loop runs
        for word in list(here.words):
            for move in moves(here.n_strands, word):
                yield from side._enter(move[-1].n_strands, move[-1].word, (here, word), move)


def find_stabilization(n: int, word: Word, max_steps: int) -> tuple[list[Step], Word] | None:
    """Steps from a braid on n strands to a braid B sigma_m^(-1) on m + 1 strands, and the word B on m strands. None if
    the search finds none (module docstring). The steps are those of find_steps, and max_steps counts the same as for
    one side there. The chain is not checked here."""
    shown = shown_stabilization(n, word)
    if shown is not None:
        return shown
    side = _Side(n, word, max_steps)
    with suppress(_LimitReachedError):
        for new in _entered_classes(side):
            for listed in new.list_words(side.steps):
                shown = shown_stabilization(new.n_strands, listed)
                if shown is not None:
                    steps, smaller = shown
                    # The word of the last step may get shorter, and its last letter stays, as it has no inverse there
                    return _joined([*new.chain_to_word(listed), *steps]), _without_pairs(smaller)
    return None
