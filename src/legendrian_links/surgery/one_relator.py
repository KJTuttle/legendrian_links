"""Predicted symplectic homology for a laurent DGA with one chord whose differential is a relator (Step 4 of the plan
"Symplectic homology split by conjugacy class").

After cancel_units, the DGA of T*T^2 and of T*Sigma_g (g >= 2) is B = k[F] * k<x>, with F free on the handle letters,
every handle letter in degree 0, |x| = 1 and

    d x = lam (A - B),   A, B words in the handle letters,

(Etgu-Lekili, arXiv:1703.04515, Lemma 18). Write R for the cyclically reduced word A B^-1 and G = F / <<R>>. When R is
not a proper power, Lyndon's identity theorem (R. Lyndon, "Cohomology theory of groups with a single defining relation",
Ann. of Math. 52, 1950) says the presentation complex of G is aspherical and the relation module is free on R - 1. Then
the map B -> k[G], x -> 0, u -> u, is a quasi-isomorphism: B is the free resolution of k[G] that the presentation
gives. So HH(B) = HH(k[G]), and HH(k[G]) splits by conjugacy class gamma of G, with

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

The prediction rests on these theorems, not on the Hochschild computation, so it checks the computation: the computed
ranks should agree with it wherever they are stable.
"""
from __future__ import annotations

from collections.abc import Sequence
from dataclasses import dataclass
from math import comb
from typing import TYPE_CHECKING

from .groups import FreeAbelianGroup, SmallCancellationGroup, cyclic_reduce, free_reduce, invert, presented_group

if TYPE_CHECKING:
    from legendrian_links.surgery.laurent import LaurentDGA


@dataclass(frozen=True)
class OneRelatorShape:
    """A laurent DGA of the shape the module docstring describes.

    relator is R = A B^-1, cyclically reduced, as a word in the handles (handle h is the letter h + 1 and its inverse
    -(h + 1), as in groups.py); group is F / <<R>> with a conjugacy algorithm (free abelian or C'(1/6)), or None when
    groups.py has none for it."""
    chord: int
    relator: tuple[int, ...]
    n_handles: int
    group: FreeAbelianGroup | SmallCancellationGroup | None

    def trivial_class_ranks(self) -> dict[int, int]:
        """The ranks over Q of H_j(G) for j = 0, 1, 2 (zero in every other degree): the homology of the aspherical
        presentation complex, whose only nonzero boundary sends the face to the exponent sums of R."""
        e = 1 if any(sum(1 if x == g + 1 else -1 if x == -(g + 1) else 0 for x in self.relator)
                     for g in range(self.n_handles)) else 0
        return {0: 1, 1: self.n_handles - e, 2: 1 - e}

    def class_ranks(self, word: Sequence[int]) -> dict[int, int] | None:
        """The predicted ranks of HH_j(B) in the conjugacy class of `word` (a word in the handles, as in groups.py),
        degree by degree (zero in the degrees left out), or None when the centraliser is not known here."""
        word = free_reduce(word)
        if isinstance(self.group, FreeAbelianGroup):
            n = self.group.n_generators
            return {j: comb(n, j) for j in range(n + 1)}
        if not word:
            return self.trivial_class_ranks()
        if isinstance(self.group, SmallCancellationGroup):
            return self.trivial_class_ranks() if self.group.is_trivial(word) else {0: 1, 1: 1}
        return None


def handle_word(ldga: LaurentDGA, word: Sequence[int]) -> tuple[int, ...]:
    """A word in ldga's handle letters as a freely reduced word in the handles: u_h is h + 1 and u_h^-1 is -(h + 1)."""
    return free_reduce([(ldga.handle_of(c) + 1) * (-1 if ldga.is_inverse_letter(c) else 1) for c in word])


def is_proper_power(word: tuple[int, ...]) -> bool:
    """Whether a cyclically reduced word is S^k for some word S and k >= 2."""
    n = len(word)
    return any(n % d == 0 and word == word[:d] * (n // d) for d in range(1, n))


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
    try:
        group = presented_group(n, [relator])
    except NotImplementedError:
        group = None
    if not isinstance(group, (FreeAbelianGroup, SmallCancellationGroup)):
        group = None
    return OneRelatorShape(0, relator, n, group)


def one_relator_prediction(
    ldga: LaurentDGA, conjugacy_word: Sequence[int] | None = None
) -> dict[int, int] | None:
    """The predicted ranks of HH_j(ldga) (= SH^{2 - j}) degree by degree in the conjugacy class of conjugacy_word, a
    word in ldga's handle letters (the empty word for contractible loops), or None when ldga does not have the
    one-relator shape or the class's centraliser is not known here. Degrees left out are predicted to be 0."""
    shape = one_relator_shape(ldga)
    if shape is None:
        return None
    return shape.class_ranks(handle_word(ldga, conjugacy_word or ()))
