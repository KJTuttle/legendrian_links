"""Cancelling pairs of generators of a DGA over F_p before its augmentations are counted.

Conventions. p = coeff_mod is a prime and m = grading_mod. "Degree 0" means 0 mod m, and 0 itself if m = 0. An
augmentation is an algebra map e to F_p with e(d g) = 0 for every generator g, which is 0 on every generator whose
degree is not 0. Words are not commutative. The generators are numbered by their place in dga.gradings, and a
differential is a dict {word: coefficient mod p} without zero coefficients, where the empty word () is the constant
term.

One step. Take generators a and b with

    d a = u b + v,    u not 0 mod p,

where v is the rest of d a. Suppose that the generators can be put in an order in which every d g has only letters
before g, and v has only letters before b. Then a and b go away. In every other d g, each word that contains a is
dropped, and every b is replaced by -u^(-1) v, multiplied out in its place. There are no other signs, because b and v
have the same degree.

Why. Replace a by u^(-1) a. This is an isomorphism of DGAs, and now d a = b + u^(-1) v. This is the case of Move III:
the DGA is then tame isomorphic to the smaller one with two more generators e_1 and e_2, where |e_1| = |a|, d e_1 = e_2
and d e_2 = 0 (a stabilization).

- Over Z/2: Yu. Chekanov, "Differential algebras of Legendrian links", arXiv:math/9709233: stabilization and tame
  isomorphism on p. 4, and Move III with d a = b + v on pp. 23-24, where Lemma 6.2 compares the two differentials.
- With signs: J. Etnyre, L. Ng and J. Sabloff, "Invariants of Legendrian knots and coherent orientations",
  arXiv:math/0101145: Definitions 3.8 and 3.9 on p. 7, and Section 6.3 on pp. 14-15.

The order is needed because the proof in these papers builds the isomorphism one generator at a time, from the lowest
to the highest. There the order is the one by height. Here it is enough that no generator leads to itself when one goes
from each g to the letters of d g. Then such an order exists exactly when no letter of v is b or leads to b, and a can
come right after b. In the smaller DGA again no generator leads to itself, so the step can be repeated.

The counts. An augmentation e of the smaller DGA with e_1 and e_2 added is 0 on e_2 = d e_1. On e_1 it has any value if
|a| is 0 mod m, and otherwise the value 0. So the number of augmentations of the DGA is p^k times that of the smaller
one, where k is the number of cancelled pairs (a, b) in which the degree of a is 0 mod m. For Z/2 this is in L. Ng and
J. Sabloff, "The correspondence between augmentations and rulings for Legendrian knots", arXiv:math/0503168, p. 3.

Linearized homology. The isomorphism takes the augmentations and their linearized complexes to each other, and the pair
e_1 -> e_2 adds a summand without homology (Chekanov, Lemmas 4.1 and 4.4 on pp. 10-11, over Z/2). So the number of
augmentations with a given linearized Poincare polynomial is p^k times that number for the smaller DGA. As everywhere in
DGA, linearized homology needs p = 2, or m even or 0.
"""
from __future__ import annotations

from collections import Counter
from collections.abc import Iterable, Iterator
from dataclasses import dataclass
from typing import TYPE_CHECKING, NamedTuple

import sympy

from .linear import Differential

if TYPE_CHECKING:
    from sympy.core.symbol import Symbol

    from .dga import DGA

Word = tuple[int, ...]
Words = dict[int, dict[Word, int]]      # {generator: its differential}
MAX_TERMS_DEFAULT = 20_000


@dataclass(frozen=True)
class Destabilized:
    """The DGA that is left after cancelling pairs, and how its counts give those of the first DGA (see the module
    docstring). dga has the generators that are left, in their old order. pairs holds the pairs (a, b) in the order in
    which they were cancelled. multiplier is p^k, where k is the number of pairs in which the degree of a is 0 mod m."""
    dga: DGA
    pairs: tuple[tuple[Symbol, Symbol], ...]
    multiplier: int

    def count_augmentations(self) -> int:
        """The number of all augmentations of the first DGA: multiplier times that of the smaller one, whose
        augmentations are found first if they are missing, and not expanded."""
        if self.dga.augmentations_compressed is None:
            self.dga.set_augmentations(decompress=False)
        return self.multiplier * self.dga._count_augs_from_compressed()


class _Candidate(NamedTuple):
    """A pair with d a = u b + v. The tuples are compared in the order in which the pairs are tried."""
    cost: int
    a: int
    b: int


def destabilize(dga: DGA, max_terms: int = MAX_TERMS_DEFAULT) -> Destabilized:
    """Cancel pairs of generators of dga, as in the module docstring, until none is left that is allowed. dga itself
    does not change.

    Which pairs are cancelled is a choice for speed. It does not change the counts. Each step takes the first allowed
    pair by (cost, place of a, place of b), where

        cost = (occ(b) - 1) (number of words of d a - 2) - occ(a)

    and occ(g) counts the letter g in all words of all differentials, with repetition. The last two generators are never
    cancelled, because a DGA needs at least one generator.

    ValueError when the step is not known to be right for dga: coeff_mod is not a prime, the DGA is commutative or
    truncated (homology_max_degree), a generator leads to itself, d does not lower the degree by 1 mod grading_mod, or
    p = 2 and d^2 is not 0. For p > 2, d^2 = 0 is assumed and not checked. Its signs come from the parities of the
    degrees, which the degrees mod an odd grading_mod no longer give.

    :param max_terms: substituting for b can multiply words. A pair is left alone if the other differentials could then
        have more than max_terms words and also more than all differentials have now
    """
    _check_settings(dga)
    p, words = dga.coeff_mod, _words(dga)
    _check_degrees(dga, words)
    _check_no_cycle(dga, words)
    if p == 2 and (failures := dga.check_d_squared()):
        raise ValueError(f"d^2 is not 0 on {failures[0]}, so pairs of generators cannot be cancelled")
    symbols = list(dga.gradings)
    pairs: list[tuple[Symbol, Symbol]] = []
    multiplier = 1
    while (pair := _next_pair(words, max_terms)) is not None:
        a, b = pair
        words = _cancel_pair(words, a, b, p)
        pairs.append((symbols[a], symbols[b]))
        if dga.gradings[symbols[a]] == 0:
            multiplier *= p
    return Destabilized(dga=_smaller_dga(dga, words), pairs=tuple(pairs), multiplier=multiplier)


def _check_settings(dga: DGA) -> None:
    """ValueError for a DGA of a kind that destabilize does not cover."""
    if not sympy.isprime(dga.coeff_mod):
        raise ValueError(f"Pairs of generators are cancelled over Z/p for a prime p, not for coeff_mod {dga.coeff_mod}")
    if dga.commutative or any(g.is_commutative for g in dga.gradings):
        raise ValueError("Pairs of generators are cancelled in a DGA whose generators do not commute, and here they do")
    if dga.homology_max_degree is not None:
        raise ValueError(f"The DGA is truncated by degree (homology_max_degree {dga.homology_max_degree}), and pairs "
                         "of generators are cancelled only in a whole DGA")


def _words(dga: DGA) -> Words:
    """The differentials after coefficient_subs, with their constant terms."""
    p = dga.coeff_mod
    _, indexed = dga.indexed_differential_words()
    output: Words = {}
    for g, constant in enumerate(dga.differential_constants()):
        collected: Counter[Word] = Counter({(): constant})
        for coeff, word in indexed[g]:
            collected[word] += coeff
        output[g] = _reduced(collected, p)
    return output


def _reduced(differential: dict[Word, int], p: int) -> dict[Word, int]:
    """The coefficients mod p, without zeros."""
    return {word: c % p for word, c in differential.items() if c % p}


def _check_degrees(dga: DGA, words: Words) -> None:
    """ValueError unless every word of every d g has degree |g| - 1 mod grading_mod. A constant has degree 0."""
    m, symbols, degrees = dga.grading_mod, list(dga.gradings), list(dga.gradings.values())
    for g, differential in words.items():
        for word in differential:
            difference = sum(degrees[x] for x in word) - (degrees[g] - 1)
            if difference % m if m else difference:
                raise ValueError(
                    f"A word of degree {sum(degrees[x] for x in word)} is in the differential of {symbols[g]}, which "
                    f"has degree {degrees[g]}, with grading_mod {m}. Pairs of generators are cancelled only if the "
                    "differential lowers the degree by 1. In the LCH DGA of a link this fails when a component has "
                    "rotation number r not 0, unless grading_mod > 0 divides 2r")


def _letters(differential: Iterable[Word]) -> set[int]:
    return {x for word in differential for x in word}


def _check_no_cycle(dga: DGA, words: Words) -> None:
    """ValueError if some generator leads to itself, going from each g to the letters of d g. Takes away, again and
    again, the generators whose differentials have only letters that are gone."""
    letters = {g: _letters(differential) for g, differential in words.items()}
    while ready := {g for g, below in letters.items() if not below}:
        letters = {g: below - ready for g, below in letters.items() if g not in ready}
    if letters:
        symbols = list(dga.gradings)
        raise ValueError("The generators cannot be put in an order in which each differential has only letters before "
                         f"its generator: some of {[symbols[g] for g in letters]} lead to themselves")


def _leads_to(words: Words, starts: set[int], b: int) -> bool:
    """Whether some generator of starts is b or leads to b, going from each g to the letters of d g."""
    seen, waiting = set(starts), list(starts)
    while waiting:
        g = waiting.pop()
        if g == b:
            return True
        new = _letters(words[g]) - seen
        seen |= new
        waiting.extend(new)
    return False


def _candidates(words: Words) -> Iterator[_Candidate]:
    """The pairs that the order allows (the module docstring says when), in the order in which destabilize tries
    them."""
    occ = Counter(x for differential in words.values() for word in differential for x in word)
    found = sorted(_Candidate((occ[word[0]] - 1) * (len(differential) - 2) - occ[a], a, word[0])
                   for a, differential in words.items() for word in differential if len(word) == 1)
    for candidate in found:
        rest = _letters(word for word in words[candidate.a] if word != (candidate.b,))
        if not _leads_to(words, rest, candidate.b):
            yield candidate


def _size_bound(words: Words, a: int, b: int) -> int:
    """At most this many words are in the other differentials once a and b are cancelled. Each word without a becomes
    (number of words of v)^(number of b in it) words before equal ones are collected, where 0^0 = 1."""
    n_rest = len(words[a]) - 1
    return sum(n_rest ** word.count(b) for g, differential in words.items() if g not in (a, b)
               for word in differential if a not in word)


def _next_pair(words: Words, max_terms: int) -> tuple[int, int] | None:
    """The pair (a, b) that destabilize cancels next, or None if it stops."""
    if len(words) <= 2:
        return None
    limit = max(max_terms, sum(map(len, words.values())))
    for _, a, b in _candidates(words):
        if _size_bound(words, a, b) <= limit:
            return a, b
    return None


def _cancel_pair(words: Words, a: int, b: int, p: int) -> Words:
    """The differentials of the smaller DGA: a -> 0 and b -> -u^(-1) v, where d a = u b + v."""
    minus_inverse = -pow(words[a][(b,)], -1, p)
    replacement = [(word, minus_inverse * c % p) for word, c in words[a].items() if word != (b,)]
    return {g: _substitute(differential, a, b, replacement, p)
            for g, differential in words.items() if g not in (a, b)}


def _substitute(differential: dict[Word, int], a: int, b: int, replacement: list[tuple[Word, int]],
                p: int) -> dict[Word, int]:
    """One differential with the words that contain a dropped, and with every b replaced where it stands, so that the
    letters before and after it keep their places."""
    output: Counter[Word] = Counter()
    for word, coeff in differential.items():
        if a in word:
            continue
        partial: list[tuple[Word, int]] = [((), coeff)]
        for letter in word:
            by = replacement if letter == b else [((letter,), 1)]
            partial = [(left + right, c * e % p) for left, c in partial for right, e in by]
        for new_word, c in partial:
            output[new_word] += c
    return _reduced(output, p)


def _smaller_dga(dga: DGA, words: Words) -> DGA:
    """The DGA with these differentials, on the generators of dga that are left. It finds its augmentations and their
    homology only when asked."""
    from .dga import DGA
    symbols = list(dga.gradings)
    differentials = {
        symbols[g]: Differential(sympy.Add(*(c * sympy.Mul(*(symbols[x] for x in word))
                                             for word, c in differential.items())), coeff_mod=dga.coeff_mod)
        for g, differential in words.items()}
    return DGA(gradings={symbols[g]: dga.gradings[symbols[g]] for g in words}, differentials=differentials,
               coeff_mod=dga.coeff_mod, grading_mod=dga.grading_mod, lazy_augs=True, lazy_bilin=True)
