"""Finitely presented groups with a decidable conjugacy problem, for splitting symplectic homology by free homotopy
class of loops (conjugacy classes in pi_1(X)).

Words are tuples of nonzero integers: generator g (0-based) is g + 1 and its inverse is -(g + 1). presented_group
picks one of three cases and refuses the rest:

- FreeGroup: no relators (after free reduction). Conjugacy classes are cyclic words, keyed by the least rotation.
- FreeAbelianGroup: the relators are exactly the commutators [g_i, g_j] of all pairs of generators (up to cyclic
  permutation and inversion), so the group is Z^n and the key is the exponent-sum vector. This is T*T^2.
- SmallCancellationGroup: the symmetrized relators satisfy C'(1/6) (every piece is shorter than a sixth of each
  relator containing it), as for the fundamental group of a closed orientable surface of genus >= 2 (C'(1/7)). Then

  * Dehn's algorithm solves the word problem: a freely reduced word w is trivial if and only if it contains more than
    half of a symmetrized relator r = s t, and replacing s by t^-1 shortens it (Lyndon-Schupp, Combinatorial Group
    Theory, Theorem V.4.4);
  * two cyclically reduced words u, v that contain no more than half of a symmetrized relator even cyclically, and are
    conjugate, are conjugate by a piece after cyclic permutations: the reduced annular diagram joining them has a
    region meeting both boundaries (Lyndon-Schupp, Theorem V.5.4), hence a single layer of regions, each meeting both
    boundaries (Theorem V.5.5), so the radial edges between regions are interior edges, labelled by pieces, and one of
    them joins a cyclic permutation of u to one of v. Where the boundaries touch, no conjugator is needed.
    is_conjugate tries the empty word and every piece.

  The tests compare is_conjugate with a brute-force search over short conjugators on short words.
"""
from __future__ import annotations

from collections.abc import Mapping, Sequence
from functools import lru_cache
from itertools import combinations
from typing import Any


def free_reduce(word: Any) -> tuple[int, ...]:
    """The word with every adjacent pair x, -x cancelled."""
    out: list[int] = []
    for x in word:
        if out and out[-1] == -x:
            out.pop()
        else:
            out.append(x)
    return tuple(out)


def invert(word: tuple[int, ...]) -> tuple[int, ...]:
    """The inverse word: the letters reversed and negated."""
    return tuple(-x for x in reversed(word))


def cyclic_reduce(word: tuple[int, ...]) -> tuple[int, ...]:
    """The freely reduced word with matching inverse letters at the two ends removed (a conjugate of `word`)."""
    word = free_reduce(word)
    i, j = 0, len(word)
    while j - i >= 2 and word[i] == -word[j - 1]:
        i, j = i + 1, j - 1
    return word[i:j]


def rotations(word: tuple[int, ...]) -> list[tuple[int, ...]]:
    """Every cyclic rotation of `word` (just the empty word when it is empty)."""
    return [word[k:] + word[:k] for k in range(len(word))] or [()]


def least_rotation(word: tuple[int, ...]) -> tuple[int, ...]:
    """The lexicographically least rotation, a key for a cyclic word."""
    return min(rotations(word))


def exponent_sums(word: tuple[int, ...], n: int) -> tuple[int, ...]:
    """The exponent sum of each of the n generators in `word`: its image in Z^n."""
    v = [0] * n
    for x in word:
        v[abs(x) - 1] += 1 if x > 0 else -1
    return tuple(v)


def parse_word(text: str, names: Mapping[str, int]) -> tuple[int, ...]:
    """A word from letter names separated by spaces, each optionally followed by ^-1 (or '1' / '' for the identity).

    :param names: {name: generator index}
    """
    out = []
    for token in text.split():
        if token == '1':
            continue
        inverse = token.endswith('^-1')
        base = token[:-3] if inverse else token
        if base not in names:
            raise ValueError(f"unknown letter {base!r} (known: {', '.join(sorted(names))})")
        g = names[base] + 1
        out.append(-g if inverse else g)
    return free_reduce(out)


def show_word(word: tuple[int, ...], names: Mapping[int, str] | None = None) -> str:
    """A readable form of `word`, such as 'u0 u1^-1' ('1' when empty).

    :param names: {generator index: name}, default g0, g1, ..."""
    if not word:
        return '1'
    labels = names or {}
    return ' '.join((labels.get(abs(x) - 1, f'g{abs(x) - 1}')) + ('^-1' if x < 0 else '') for x in word)


class FreeGroup:
    """The free group on n generators."""

    def __init__(self, n_generators: int) -> None:
        self.n_generators = n_generators
        self.relators = ()

    def __repr__(self) -> str:
        return f"FreeGroup({self.n_generators})"

    def is_trivial(self, word: tuple[int, ...]) -> bool:
        """Whether `word` is the identity (it freely reduces to the empty word)."""
        return not free_reduce(word)

    def equal(self, a: tuple[int, ...], b: tuple[int, ...]) -> bool:
        """Whether words `a` and `b` are the same element."""
        return self.is_trivial(tuple(a) + invert(b))

    def conjugacy_key(self, word: tuple[int, ...]) -> tuple[int, ...]:
        """The least rotation of the cyclic reduction: equal exactly for conjugate words."""
        return least_rotation(cyclic_reduce(word))

    def is_conjugate(self, u: tuple[int, ...], v: tuple[int, ...]) -> bool:
        """Whether `u` and `v` are conjugate."""
        return self.conjugacy_key(u) == self.conjugacy_key(v)


class FreeAbelianGroup:
    """Z^n, presented by the commutators of all pairs of generators."""

    def __init__(self, n_generators: int, relators: Sequence[tuple[int, ...]] = ()) -> None:
        self.n_generators = n_generators
        self.relators = tuple(relators)

    def __repr__(self) -> str:
        return f"FreeAbelianGroup({self.n_generators})"

    def is_trivial(self, word: tuple[int, ...]) -> bool:
        """Whether every exponent sum of `word` is 0."""
        return not any(exponent_sums(word, self.n_generators))

    def equal(self, a: tuple[int, ...], b: tuple[int, ...]) -> bool:
        """Whether `a` and `b` have the same exponent sums."""
        return exponent_sums(a, self.n_generators) == exponent_sums(b, self.n_generators)

    def conjugacy_key(self, word: tuple[int, ...]) -> tuple[int, ...]:
        """The exponent-sum vector (Z^n is abelian, so conjugacy is equality)."""
        return exponent_sums(word, self.n_generators)

    def is_conjugate(self, u: tuple[int, ...], v: tuple[int, ...]) -> bool:
        """Whether `u` and `v` are conjugate, that is equal."""
        return self.equal(u, v)


class SmallCancellationGroup:
    """F / <<relators>> for relators whose symmetrization satisfies C'(1/6); see the module docstring."""

    def __init__(self, n_generators: int, relators: Sequence[tuple[int, ...]]) -> None:
        self.n_generators = n_generators
        self.relators = tuple(cyclic_reduce(r) for r in relators if cyclic_reduce(r))
        symmetrized = set()
        for r in self.relators:
            for s in (r, invert(r)):
                symmetrized.update(rotations(s))
        self.symmetrized = tuple(sorted(symmetrized))
        if not self.satisfies_c_prime(1 / 6):
            raise ValueError(f"the relators {self.relators} do not satisfy C'(1/6)")
        # more than half of a symmetrized relator r = s t, s -> t^-1
        self._half: dict[tuple[int, ...], tuple[int, ...]] = {}
        for r in self.symmetrized:
            for k in range(len(r) // 2 + 1, len(r) + 1):
                self._half.setdefault(r[:k], invert(r[k:]))
        self._half_lengths = sorted({len(s) for s in self._half}, reverse=True)
        # radial edges of a one-layer annular diagram are interior edges, so pieces; the empty word is for a diagram
        # whose boundaries touch, as for a^2 and a^-2 in <a | a^4>
        self._conjugators = sorted({r[:k] for r in self.symmetrized for k in range(self.max_piece() + 1)})
        self._conjugate = lru_cache(maxsize=200000)(self._conjugate_uncached)

    def __repr__(self) -> str:
        return f"SmallCancellationGroup({self.n_generators}, {self.relators})"

    def max_piece(self) -> int:
        """The longest piece: a common prefix of two different symmetrized relators."""
        best = 0
        for a, b in combinations(self.symmetrized, 2):
            k = 0
            while k < min(len(a), len(b)) and a[k] == b[k]:
                k += 1
            best = max(best, k)
        return best

    def satisfies_c_prime(self, lam: float) -> bool:
        """Whether every piece is shorter than `lam` times each symmetrized relator (condition C'(lam))."""
        piece = self.max_piece()
        return all(piece < lam * len(r) for r in self.symmetrized)

    def dehn_reduce(self, word: tuple[int, ...]) -> tuple[int, ...]:
        """Dehn's algorithm: a word equal to `word`, shortened while it contains more than half of a relator."""
        letters = list(free_reduce(word))
        changed = True
        while changed:
            changed = False
            for length in self._half_lengths:
                for i in range(len(letters) - length + 1):
                    replacement = self._half.get(tuple(letters[i:i + length]))
                    if replacement is not None:
                        letters = list(free_reduce(letters[:i] + list(replacement) + letters[i + length:]))
                        changed = True
                        break
                if changed:
                    break
        return tuple(letters)

    def cyclic_dehn_reduce(self, word: tuple[int, ...]) -> tuple[int, ...]:
        """A cyclically reduced conjugate of `word` with no cyclic subword more than half of a relator."""
        word = cyclic_reduce(self.dehn_reduce(word))
        changed = True
        while changed and word:
            changed = False
            n = len(word)
            doubled = word + word
            for length in self._half_lengths:
                if length > n:
                    continue
                for i in range(n):
                    replacement = self._half.get(doubled[i:i + length])
                    if replacement is not None:
                        rotated = doubled[i + length:i + n]
                        word = cyclic_reduce(self.dehn_reduce(replacement + rotated))
                        changed = True
                        break
                if changed:
                    break
        return word

    def is_trivial(self, word: tuple[int, ...]) -> bool:
        """Whether `word` is the identity, by Dehn's algorithm."""
        return not self.dehn_reduce(word)

    def equal(self, a: tuple[int, ...], b: tuple[int, ...]) -> bool:
        """Whether words `a` and `b` are the same element."""
        return self.is_trivial(tuple(a) + invert(b))

    def conjugacy_key(self, word: tuple[int, ...]) -> tuple[int, ...]:
        """A representative of the conjugacy class, for caching only: conjugate words can get different keys, so compare
        classes with is_conjugate."""
        return least_rotation(self.cyclic_dehn_reduce(word))

    def is_conjugate(self, u: tuple[int, ...], v: tuple[int, ...]) -> bool:
        """Whether `u` and `v` are conjugate, by trying the empty word and every piece as a conjugator (see the
        module docstring)."""
        return self._conjugate(self.conjugacy_key(u), self.conjugacy_key(v))

    def _conjugate_uncached(self, u: tuple[int, ...], v: tuple[int, ...]) -> bool:
        if not u or not v:
            return u == v
        if least_rotation(u) == least_rotation(v):
            return True
        for a in rotations(u):
            for b in rotations(v):
                b_inv = invert(b)
                for z in self._conjugators:
                    if self.is_trivial(z + a + invert(z) + b_inv):
                        return True
        return False


def _is_commutator(r: tuple[int, ...]) -> tuple[int, ...] | None:
    """(i, j) when the cyclic word r is [g_i^e, g_j^f] for e, f = +-1, i != j, up to rotation; else None."""
    if len(r) != 4:
        return None
    for s in rotations(r):
        a, b, c, d = s
        if c == -a and d == -b and abs(a) != abs(b):
            return tuple(sorted((abs(a) - 1, abs(b) - 1)))
    return None


def presented_group(
    n_generators: int, relators: Sequence[tuple[int, ...]]
) -> FreeAbelianGroup | SmallCancellationGroup | FreeGroup:
    """The group F_n / <<relators>> as FreeGroup, FreeAbelianGroup or SmallCancellationGroup.

    :raises NotImplementedError: when none of the three applies
    """
    relators = tuple(r for r in (cyclic_reduce(r) for r in relators) if r)
    if not relators:
        return FreeGroup(n_generators)
    pairs = {_is_commutator(r) for r in relators}
    if None not in pairs and pairs == set(combinations(range(n_generators), 2)):
        return FreeAbelianGroup(n_generators, relators)
    try:
        return SmallCancellationGroup(n_generators, relators)
    except ValueError:
        raise NotImplementedError(f"no conjugacy algorithm for the presentation with relators {relators}: it is not "
                                  "free, free abelian, or C'(1/6)") from None


# ---- finite quotients, for pruning searches ----

def _compose(p: tuple[int, ...], q: tuple[int, ...]) -> tuple[int, ...]:
    """The permutation 'p then q' (words act left to right, so the image of a word is the product in order)."""
    return tuple(q[i] for i in p)


def _perm_inverse(p: tuple[int, ...]) -> tuple[int, ...]:
    out = [0] * len(p)
    for i, x in enumerate(p):
        out[x] = i
    return tuple(out)


class FiniteQuotient:
    """A homomorphism from a presented group onto a group of permutations, given by the images of the generators.

    Used only to prune searches (a word whose image cannot reach the target conjugacy class within the remaining
    weight is dropped), so any quotient is valid; a larger nonabelian one prunes more."""

    def __init__(self, images: Sequence[Sequence[int]]) -> None:
        self.images = tuple(tuple(p) for p in images)
        self.identity = tuple(range(len(self.images[0]))) if self.images else ()
        self.inverses = tuple(_perm_inverse(p) for p in self.images)
        elements, frontier = {self.identity}, [self.identity]
        while frontier:
            nxt = []
            for e in frontier:
                for p in self.images + self.inverses:
                    f = _compose(e, p)
                    if f not in elements:
                        elements.add(f)
                        nxt.append(f)
            frontier = nxt
        self.elements = frozenset(elements)

    def image(self, word: tuple[int, ...]) -> tuple[int, ...]:
        """The permutation that `word` maps to."""
        out = self.identity
        for x in word:
            out = _compose(out, self.images[x - 1] if x > 0 else self.inverses[-x - 1])
        return out

    def conjugacy_class(self, element: tuple[int, ...]) -> frozenset[tuple[int, ...]]:
        """The conjugacy class of a permutation `element` in the image group."""
        return frozenset(_compose(_compose(_perm_inverse(h), element), h) for h in self.elements)

    def multiply(self, p: tuple[int, ...], q: tuple[int, ...]) -> tuple[int, ...]:
        """The product `p` then `q` in the image group."""
        return _compose(p, q)


def finite_quotient(
    n_generators: int, relators: Sequence[tuple[int, ...]], degree: int = 5, tries: int = 20000, seed: int = 0
) -> FiniteQuotient | None:
    """A FiniteQuotient onto a nonabelian subgroup of S_degree killing every relator, found by random search (the
    largest image found within `tries`), or None."""
    import random
    rng = random.Random(seed)
    best = None
    points = list(range(degree))
    for _ in range(tries):
        images = []
        for _ in range(n_generators):
            rng.shuffle(points)
            images.append(tuple(points))
        q = FiniteQuotient.__new__(FiniteQuotient)
        q.images = tuple(images)
        q.inverses = tuple(_perm_inverse(p) for p in images)
        q.identity = tuple(range(degree))
        if any(q.image(r) != q.identity for r in relators):
            continue
        if all(_compose(a, b) == _compose(b, a) for a in images for b in images):
            continue
        quotient = FiniteQuotient(images)
        if best is None or len(quotient.elements) > len(best.elements):
            best = quotient
            if len(best.elements) == _factorial(degree):
                break
    return best


def _factorial(n: int) -> int:
    out = 1
    for k in range(2, n + 1):
        out *= k
    return out
