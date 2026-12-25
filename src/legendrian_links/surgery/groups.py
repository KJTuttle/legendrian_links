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
  * let u, v be cyclically reduced words that contain no more than half of a symmetrized relator even cyclically. If
    they are conjugate, a reduced annular diagram joins them (Theorem V.5.4), which has one or two layers of regions or
    boundaries that touch. An edge between two regions is labelled by a piece.
    - Where the boundaries touch, no conjugator is needed.
    - If some region has an edge on both boundaries, every region does (Theorem V.5.5), so there is one layer. Then a
      piece joins a cyclic permutation of u to one of v.
    - Otherwise every region has an edge on one boundary, exactly four edges inside, and every inner vertex has degree 3
      (Theorem V.5.3, quoted as Theorem 6.4 in Logan, arXiv:1709.06441v2). So there are two layers, a ring of regions
      along u and one along v. A region shares two of its inner edges with its neighbours in the ring. The other two lie
      on the middle curve, where the edges to u and to v alternate. The word of the middle curve is conjugate to v, and
      a piece joins a cyclic permutation of it to one of u.
    is_conjugate tries the empty word and every piece, and then the same with each middle word that a ring of regions
    along v can have (_middle_words). An inner vertex of degree 3 needs three relators that meet two by two in inverse
    letters (_can_have_two_layers), which no surface group has.

  The tests compare is_conjugate with a brute-force search over short conjugators on short words.
"""
from __future__ import annotations

from collections import Counter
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
        prefixes = Counter(r[:k] for r in self.symmetrized for k in range(1, self.max_piece() + 1))
        self._pieces = {p for p, count in prefixes.items() if count > 1}
        # The empty word is for an annular diagram whose boundaries touch, as for a^2 and a^-2 in <a | a^4>
        self._conjugators = [(), *sorted(self._pieces)]
        self._two_layers = self._can_have_two_layers()
        self._rings = lru_cache(maxsize=1000)(self._middle_words)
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

    def _can_have_two_layers(self) -> bool:
        """Whether an annular diagram with two layers of regions is possible (False is certain). Its inner vertices have
        degree 3. Three regions around a vertex are relators that start with letters x, y, z and end with y^-1, z^-1,
        x^-1. And the four inner pieces of a region are at least half of it."""
        if all(8 * self.max_piece() < len(r) for r in self.relators):
            return False
        joined = {(r[0], -r[-1]) for r in self.symmetrized}
        return any((z, x) in joined for x, y in joined for z in {b for a, b in joined if a == y})

    def _middle_words(self, u: tuple[int, ...]) -> set[tuple[int, ...]]:
        """The words along the inner side of the rings of regions that have the cyclic word u along their outer side,
        where every region has two pieces on the inner side and shares a piece with each neighbour. They are conjugate
        to u, across the ring.

        A region is a symmetrized relator e s m^-1 t^-1: e is its part of u, t and s are the pieces from the outer to
        the inner side before and after e, and m is its part of the inner side."""
        found = set()
        longest = self.max_piece()
        for word in set(rotations(u)):
            # The part of word that is used, the piece t of the next region, t of the first one, the inner side so far
            rings: list[tuple[int, tuple[int, ...] | None, tuple[int, ...] | None, tuple[int, ...]]] = [
                (0, None, None, ())]
            while rings:
                used, t, first, middle = rings.pop()
                if used == len(word):
                    if t == first:
                        found.add(middle)
                    continue
                for r in self.symmetrized:
                    # At most half of a relator is in u, and the four pieces make up the rest
                    for k in range(max(1, len(r) - 4 * longest), min(len(r) // 2, len(word) - used) + 1):
                        if r[:k] != word[used:used + k]:
                            break
                        starts = [t] if t is not None else [
                            invert(r[-n:]) for n in range(1, longest + 1) if r[-n:] in self._pieces]
                        for t0 in starts:
                            if r[-len(t0):] != invert(t0):
                                continue
                            inside = r[k:-len(t0)]
                            for n in range(1, min(longest, len(inside) - 2) + 1):
                                s, m = inside[:n], invert(inside[n:])
                                if s in self._pieces and self._is_two_pieces(m):
                                    rings.append((used + k, s, first or t0, middle + m))
        return found

    def _is_two_pieces(self, word: tuple[int, ...]) -> bool:
        return any(word[:n] in self._pieces and word[n:] in self._pieces for n in range(1, len(word)))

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
        """Whether `u` and `v` are conjugate, by looking for an annular diagram with one or two layers of regions (see
        the module docstring)."""
        return self._conjugate(self.conjugacy_key(u), self.conjugacy_key(v))

    def _conjugate_uncached(self, u: tuple[int, ...], v: tuple[int, ...]) -> bool:
        if not u or not v:
            return u == v
        return self._conjugate_by_a_piece(u, v) or (
            self._two_layers and any(self._conjugate_by_a_piece(u, w) for w in self._rings(v)))

    def _conjugate_by_a_piece(self, u: tuple[int, ...], v: tuple[int, ...]) -> bool:
        """Whether the empty word or a piece conjugates a cyclic permutation of u to one of v."""
        if least_rotation(u) == least_rotation(v):
            return True
        return any(self.is_trivial(z + a + invert(z) + invert(b))
                   for a in rotations(u) for b in rotations(v) for z in self._conjugators)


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
