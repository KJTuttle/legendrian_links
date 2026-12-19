"""Predicted symplectic homology for a laurent DGA with one chord whose differential is a relator (Step 4 of the plan
"Symplectic homology split by conjugacy class").

After cancel_units, the DGA of T*T^2 and of T*Sigma_g (g >= 2) is B = k[F] * k<x>, with F free on the handle letters,
every handle letter in degree 0, |x| = 1 and

    d x = lam (A - B),   A, B words in the handle letters,

(Etgu-Lekili, arXiv:1703.04515, Lemma 18). Write R for the cyclically reduced word A B^-1 and G = F / <<R>>. When R is
not a proper power, Lyndon's identity theorem (R. Lyndon, "Cohomology theory of groups with a single defining relation",
Ann. of Math. 52, 1950) says the presentation complex of G is aspherical and the relation module is a free
Z[G]-module on the class of R. Then the map B -> k[G], x -> 0, u -> u, is a quasi-isomorphism: B is the free
resolution of k[G] that the presentation gives. So HH(B) = HH(k[G]), and HH(k[G]) splits by conjugacy class gamma
of G, with

    HH_j(k[G])_gamma = H_j(C_G(gamma); k),

the group homology of the centraliser of gamma. This module computes that prediction in the cases where the centraliser
is known:

- the trivial class: C_G(1) = G, whose homology is that of the aspherical presentation complex (one vertex, one edge per
  handle, one face): over Q, ranks 1, n - e, 1 - e in degrees 0, 1, 2, where n is the number of handles and e is 1 when
  some exponent sum of R is nonzero and 0 otherwise;
- G free abelian (R a commutator of the two handles, as for T*T^2): every centraliser is G = Z^2, so 1, 2, 1;
- G a C'(1/6) small cancellation group (as for surface groups of genus >= 2): G is torsion-free, since R is not a
  proper power (Karrass-Magnus-Solitar), and hyperbolic (it has a Dehn presentation), so the centraliser of gamma != 1
  is infinite cyclic, with ranks 1, 1.

The Hochschild complex sorts words by their labels in pi_1(X) (LaurentDGA.labels and .group), while Lyndon's theorem is
about the presentation by the handle letters. The prediction is made only when the two agree: the map u_h -> label(u_h)
is an automorphism of the free group (its images generate it, found by Stallings folding) and sends R to a conjugate of
pi_1's relator or its inverse. Then it induces an isomorphism between the two groups, and the class of a word is
decided by its label in pi_1(X), as the complex decides it.

All ranks are over Q. The prediction rests on these theorems, not on the Hochschild computation, so it checks the
computation: the computed ranks should agree with it wherever they are stable.
"""
from __future__ import annotations

from collections.abc import Sequence
from dataclasses import dataclass
from math import comb, gcd
from typing import TYPE_CHECKING, Any

from .groups import (
    FreeAbelianGroup,
    SmallCancellationGroup,
    cyclic_reduce,
    free_reduce,
    invert,
    least_rotation,
    presented_group,
)
from .sparse_rank import SparseMatrix, reduce_with_chains

if TYPE_CHECKING:
    from legendrian_links.surgery.laurent import LaurentDGA, LaurentHochschildComplex


@dataclass(frozen=True)
class OneRelatorShape:
    """A laurent DGA of the shape the module docstring describes.

    relator is R = A B^-1, cyclically reduced, as a word in the handle letters (handle h is h + 1 and its inverse
    -(h + 1), as in groups.py), and letter_group is F / <<R>> with a conjugacy algorithm (free abelian or C'(1/6)), or
    None when groups.py has none for it. labels_match says whether the labels of the handle letters identify F / <<R>>
    with pi_1(X) (always False for a DGA without labels)."""
    chord: int
    relator: tuple[int, ...]
    n_handles: int
    letter_group: FreeAbelianGroup | SmallCancellationGroup | None
    labels_match: bool


def handle_word(ldga: LaurentDGA, word: Sequence[int]) -> tuple[int, ...]:
    """A word in ldga's handle letters as a freely reduced word in the handles: u_h is h + 1 and u_h^-1 is -(h + 1).

    :raises ValueError: for a word with a chord in it
    """
    if any(ldga.is_chord(c) for c in word):
        raise ValueError("handle_word takes handle letters only")
    return free_reduce([(ldga.handle_of(c) + 1) * (-1 if ldga.is_inverse_letter(c) else 1) for c in word])


def is_proper_power(word: tuple[int, ...]) -> bool:
    """Whether a cyclically reduced word is S^k for some word S and k >= 2."""
    n = len(word)
    return any(n % d == 0 and word == word[:d] * (n // d) for d in range(1, n))


def generates_free_group(words: Sequence[tuple[int, ...]], n_generators: int) -> bool:
    """Whether the words generate the whole free group on n_generators (words as in groups.py), by Stallings folding:
    the words, as loops at a base vertex, fold to a graph whose loops at the base spell the subgroup they generate,
    and that subgroup is the whole group exactly when every generator is a loop at the base. n_generators words that
    generate F_n form a basis, since F_n is Hopfian."""
    parent: list[int] = [0]
    edges: list[dict[int, int]] = [{}]

    def find(v: int) -> int:
        while parent[v] != v:
            parent[v] = parent[parent[v]]
            v = parent[v]
        return v

    pending: list[tuple[int, int, int]] = []
    for word in words:
        v = 0
        for i, x in enumerate(word):
            if i == len(word) - 1:
                w = 0
            else:
                w = len(parent)
                parent.append(w)
                edges.append({})
            pending += [(v, x, w), (w, -x, v)]
            v = w
    while pending:
        v, x, w = pending.pop()
        v, w = find(v), find(w)
        other = edges[v].get(x)
        if other is None:
            edges[v][x] = w
            continue
        other = find(other)
        if other == w:
            continue
        # fold: merge w into other, carrying w's edges over
        parent[w] = other
        pending += [(other, y, u) for y, u in edges[w].items()]
        edges[w] = {}
    base = find(0)
    loops = edges[base]
    return all(x in loops and find(loops[x]) == base for g in range(n_generators) for x in (g + 1, -(g + 1)))


def _labels_match(ldga: LaurentDGA, relator: tuple[int, ...]) -> bool:
    """Whether u_h -> label(u_h) is an automorphism of the free group that sends R to a conjugate of pi_1(X)'s one
    relator or its inverse (see the module docstring)."""
    if ldga.labels is None or ldga.n_handle_generators != len(ldga.handles):
        return False
    relators = [r for r in (cyclic_reduce(r) for r in ldga.relators) if r]
    if len(relators) != 1:
        return False
    images = [ldga.labels[ldga.n_chords + 2 * h] for h in range(len(ldga.handles))]
    if not generates_free_group(images, ldga.n_handle_generators):
        return False
    image = cyclic_reduce(tuple(y for x in relator for y in (images[x - 1] if x > 0 else invert(images[-x - 1]))))
    return least_rotation(image) in (least_rotation(relators[0]), least_rotation(invert(relators[0])))


def one_relator_shape(ldga: LaurentDGA) -> OneRelatorShape | None:
    """The OneRelatorShape of ldga, or None when ldga does not have it: one component, one chord x of degree 1, every
    handle letter of degree 0, d x = lam (A - B) with A and B words in the handle letters, and R = A B^-1 nonempty and
    not a proper power after cyclic reduction."""
    if ldga.n_components != 1 or ldga.n_chords != 1 or ldga.degree(0) != 1:
        return None
    if any(ldga.degree(c) != 0 for c in range(ldga.n_chords, ldga.n_letters)):
        return None
    terms = ldga.differential[0]
    if len(terms) != 2 or terms[0][0] != -terms[1][0] or terms[0][0] == 0:
        return None
    (_, a), (_, b) = terms
    if any(ldga.is_chord(c) for c in a + b):
        return None
    n = len(ldga.handles)
    relator = cyclic_reduce(handle_word(ldga, a) + invert(handle_word(ldga, b)))
    if not relator or is_proper_power(relator):
        return None
    return OneRelatorShape(0, relator, n, _conjugacy_group(n, relator), _labels_match(ldga, relator))


def _conjugacy_group(n: int, relator: tuple[int, ...]) -> FreeAbelianGroup | SmallCancellationGroup | None:
    """F_n / <<relator>> when groups.py decides conjugacy in it, else None."""
    try:
        group = presented_group(n, [relator])
    except NotImplementedError:
        return None
    return group if isinstance(group, (FreeAbelianGroup, SmallCancellationGroup)) else None


def centraliser_ranks(
    group: FreeAbelianGroup | SmallCancellationGroup | None, relator: tuple[int, ...], n: int, word: tuple[int, ...]
) -> dict[int, int] | None:
    """The ranks over Q of H_j(C_G(gamma)) degree by degree (zero in the degrees left out), for G = F_n / <<relator>>
    with relator not a proper power, gamma the class of `word`, and `group` its conjugacy oracle (or None); None when
    the centraliser is not known here.

    The contractible class gives the homology of the aspherical presentation complex, whose only nonzero boundary
    sends the face to the exponent sums of the relator; a free abelian G gives H_*(Z^n) in every class; a C'(1/6) G
    gives H_*(Z) in every other class."""
    word = free_reduce(word)
    if isinstance(group, FreeAbelianGroup):
        return {j: comb(n, j) for j in range(n + 1)}
    if not word or (group is not None and group.is_trivial(word)):
        e = 1 if any(sum(1 if x == g + 1 else -1 if x == -(g + 1) else 0 for x in relator) for g in range(n)) else 0
        return {0: 1, 1: n - e, 2: 1 - e}
    if isinstance(group, SmallCancellationGroup):
        return {0: 1, 1: 1}
    return None


def one_relator_prediction(
    ldga: LaurentDGA, conjugacy_word: Sequence[int] | None = None
) -> dict[int, int] | None:
    """The predicted ranks over Q of HH_j(ldga) (= SH^{2 - j}) degree by degree, zero in the degrees left out, in the
    conjugacy class of conjugacy_word, a word in ldga's letters (the empty word for contractible loops), or None when
    ldga does not have the one-relator shape or the class's centraliser is not known here.

    With labels, the class is that of the word's label in pi_1(X), as LaurentHochschildComplex decides it, and the
    prediction needs the labels to match the presentation (OneRelatorShape.labels_match). Without labels, the word must
    be made of handle letters."""
    shape = one_relator_shape(ldga)
    if shape is None:
        return None
    word = tuple(conjugacy_word or ())
    if ldga.labels is not None:
        if not shape.labels_match:
            return None
        relator = cyclic_reduce(next(r for r in ldga.relators if cyclic_reduce(r)))
        n = ldga.n_handle_generators
        return centraliser_ranks(_conjugacy_group(n, relator), relator, n, ldga.word_label(word))
    if any(ldga.is_chord(c) for c in word):
        return None
    return centraliser_ranks(shape.letter_group, shape.relator, shape.n_handles, handle_word(ldga, word))


def marked_chord_sum(chain: dict[tuple, Any], chord: int = 0) -> Any:
    """The sum of the coefficients of the hatted elements of a chain whose marked letter is `chord`.

    For the one-relator shape this vanishes on every boundary of the laurent Hochschild complex, in any class and at
    any weight: in d of a basis element, an element marked at x only comes from the last term of d(hat(x u)), which
    replaces one x of u by A - B, so it comes in pairs with opposite coefficients. (The rotation term gives checked
    elements, and marking the letters of d x marks handle letters.) So a cycle on which it is nonzero is not a boundary
    in any F_W: its class is nonzero at every cap at or above its weight."""
    return sum(c for e, c in chain.items() if e[0] == 'h' and e[1][0] == chord)


def contractible_class_cycle(cx: LaurentHochschildComplex) -> dict[tuple, int] | None:
    """An explicit degree-2 cycle of the contractible class whose class is nonzero at every cap at or above its weight
    (marked_chord_sum is nonzero on it), or None if cx's DGA lacks the one-relator shape, cx keeps another class, or
    the search below finds none.

    The candidates come from the cyclic word x B^-1 x A^-1 and its variants with one x replaced by A or B: their
    rotations as checked words, and each rotation marked at its first letter as a hatted word (an inverse letter u^-1
    through mark(u^-1) = -u^-1 du u^-1). The cycles in their span are found exactly over Q, and the one of least weight
    (then fewest terms) with a nonzero marked_chord_sum is returned with integer coefficients. On T*T^2 this gives a
    4-term cycle of weight 10, and on T*Sigma_2 an 8-term cycle of weight 22, above caps the full search reaches."""
    ldga = cx.ldga
    shape = one_relator_shape(ldga)
    if shape is None or (cx.loop_class is not None and any(cx.loop_class)):
        return None
    if cx.target is not None and not cx.target_trivial:
        return None
    (_, a), (_, b) = ldga.differential[shape.chord]
    x, a_inv, b_inv = (shape.chord,), ldga.invert_word(a), ldga.invert_word(b)
    variants = {x + b_inv + x + a_inv, a + b_inv + x + a_inv, b + b_inv + x + a_inv, x + b_inv + a + a_inv,
                x + b_inv + b + a_inv}
    words = {ldga.reduce(v[k:] + v[:k]) for v in variants for k in range(len(v))}
    candidates: set[tuple] = set()
    for word in filter(None, words):
        candidates.add(('c', word))
        for k in range(len(word)):
            m, rest = word[k], word[k + 1:] + word[:k]
            if ldga.is_inverse_letter(m):
                u = ldga.inverse(m)
                assert u is not None  # an inverse letter has a handle letter
                candidates.add(('h', (u,) + ldga.reduce((m,) + rest + (m,))))
            else:
                candidates.add(('h', (m,) + ldga.reduce(rest)))
    basis = sorted(e for e in candidates if cx.degree(e) == 2 and cx._in_class(e[1]))
    rows: dict[tuple, int] = {}
    columns = [{rows.setdefault(f, len(rows)): v for f, v in cx.compute_boundary(e).items()} for e in basis]
    leads, chains = reduce_with_chains(SparseMatrix(columns, len(rows)), 0)
    cycles = [{basis[j]: c for j, c in chain.items()} for lead, chain in zip(leads, chains, strict=True)
              if lead is None]
    found = [z for z in cycles if marked_chord_sum(z, shape.chord)]
    if not found:
        return None
    z = min(found, key=lambda z: (max(cx.weight(e) for e in z), len(z)))
    scale = 1
    for c in z.values():
        scale = scale * c.denominator // gcd(scale, c.denominator)
    return {e: int(c * scale) for e, c in z.items() if c}
