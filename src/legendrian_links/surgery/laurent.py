"""Symplectic homology with each 2-strand 1-handle replaced by an invertible letter (the 'laurent' handle model).

This is the simplification of Etgu and Lekili, "Fukaya categories of plumbings and multiplicative preprojective
algebras" (arXiv:1703.04515, Quantum Topology 10 (2019)):

- Section 2.1, Definition 8 and Lemma 10: the Ekholm-Ng internal DG-algebra I_n of an n-strand 1-handle is
  quasi-isomorphic to the A-infinity category K_n, and for n = 2 (their display after Definition 9)

      K_2 = k_2<x_1, x_2> / (x_2 x_1 = e_1, x_1 x_2 = e_2),   |x_2| = -|x_1|,

  for any Maslov potentials m_1, m_2, that is for any degree of c^0_{12}. So c^0_{12} and c^1_{21} are inverse to
  each other up to homotopy, and the higher levels only fill in the higher homotopies.
- Section 3.2: when the two strands belong to the same component (base ring K), I_2 is quasi-isomorphic to
  K[z, z^-1], so "the internal generators c^0_{12}, c^1_{21} can be replaced by the generators of K[z, z^-1] ... and
  the rest of the internal generators ... can be dropped". When they belong to two components (base ring k_2), the
  letter is an invertible arrow between the two idempotents, as in K_2 itself.

Here the letter is called u_h (z_a in their Section 3.2) and the DGA map is

    c^0_{12} -> u,   c^1_{21} -> (-1)^{|u|} u^-1,   every other c^p_{ij} -> 0

(the sign, in this repo's conventions, is the one that kills d c^1_{11} = 1 +- c^0_{12} c^1_{21}; the tests check that
the map commutes with d).

It is a quasi-isomorphism on one handle and stays one after the knot chords are attached, so the free product
B = k[F] * T(V) of the free group on one letter per handle and the free algebra on the chords has the same Hochschild
homology as the full surgery DGA. Chords only use c^0, so their differentials carry over unchanged with c^0 -> u, and
u has the degree of c^0_{12} (u^-1 the opposite degree). Etgu and Lekili's conventions are cohomological with
products read right to left; this module keeps the repo's (homological, left to right), in which
|c^0_{12}| = m(1) - m(2) - 1.

Two things make B much cheaper than the truncated handle tower:

- its small Hochschild complex has the same two-term shape (the free group algebra has a two-term bimodule resolution,
  with one marked letter du per handle and d-marking rule  mark(u^-1) = -u^-1 du u^-1), and words are reduced, so the
  homotopy-inverse correction terms of the tower never appear;
- a chord a with  d a = lam * p b q + v,  p and q words in the handle letters, b a chord, can be cancelled with b after
  the invertible change of variables b' = lam p b q + v (cancel_units), the same lemma as cancel.py with units allowed.

The weights of B are recomputed: handle letters weigh 1, and each chord the least integer above its differential. Any
weights that make d decrease give the same colimit, so HH is unchanged. On the T*T^2 plat this leaves one chord and
gives 1, 2, 1 in every loop class, where the handle tower gives no trivial-class SH^0 class below weight 13.

Handles with 3 or more strands have no letter model: K_n is not formal for n >= 3 (Etgu-Lekili, after Definition 9;
Baecke, arXiv:2303.12178, Theorem 1.2, gives its minimal model, with one higher product mu_n). For them the model keeps
Etgu and Lekili's finite subalgebra A_n (the c^0 and c^1 of that handle, their Theorem 12) as ordinary generators, so a
diagram can mix 2-strand letters with 3+ strand handles; the cancellation and the recomputed weights then act on both.
1-strand handles are refused (use handle_model='etgu-lekili' or 'truncation').

HH splits by free homotopy class of loops in X. loop_classes gives the H_1 class of every letter in Z^{handles};
loop_words gives its label in the free group on the handles, with one relator per component, so that a closed word's
label is a conjugacy class of pi_1(X). LaurentHochschildComplex(conjugacy_class=...) keeps one such class, deciding
conjugacy with groups.py, which is what makes T*Sigma_g (g >= 2) computable: there each H_1 class holds infinitely
many conjugacy classes.

Letters of a word: chords are 0..n-1; handle h is the letter n + 2h (u_h) and its inverse n + 2h + 1 (u_h^-1), of
degrees |c^0_{12}| and -|c^0_{12}|. A word is a tuple of letters, always kept reduced (no u u^-1 or u^-1 u next to
each other).
"""
from __future__ import annotations

import contextlib
import re
from collections import defaultdict
from collections.abc import Iterator, Sequence
from dataclasses import dataclass, replace
from functools import cached_property, lru_cache
from typing import TYPE_CHECKING, Any

from legendrian_links.utils import parity_sign

from .groups import (
    FreeAbelianGroup,
    FreeGroup,
    SmallCancellationGroup,
    _perm_inverse,
    cyclic_reduce,
    finite_quotient,
    free_reduce,
    invert,
    least_rotation,
    presented_group,
)
from .quiver_dga import Generator, InvalidDGA, QuiverDGA
from .sparse_rank import FilteredComplex
from .weights import NotActionDecreasing

if TYPE_CHECKING:
    from legendrian_links.front import LineSegment
    from legendrian_links.plat_diagram import PlatDiagram

HANDLE_NAME = re.compile(r'C(\d+)_(\d+)_(\d+)_(\d+)$')


@lru_cache(maxsize=64)
def _presented_group(
    n_generators: int, relators: Sequence[tuple[int, ...]]
) -> FreeGroup | FreeAbelianGroup | SmallCancellationGroup:
    return presented_group(n_generators, relators)


@dataclass(frozen=True)
class HandleLetter:
    """The invertible letter u_h standing for c^0_{ij} of a 2-strand handle (top, bottom and degree as for that
    generator; u_h^-1 has the opposite degree). It is z_a in Etgu-Lekili (arXiv:1703.04515), Section 3.2."""
    name: str          # 'u0'
    top: int
    bottom: int
    source: str        # the generator it replaces, e.g. 'C0_2_3_1'
    degree: int = 0


@dataclass(frozen=True)
class LaurentDGA:
    """A DGA B = k[F] * T(chords) over R = Q^{components}: chords with differentials, handle letters with d = 0.

    differential[c] is a tuple of (integer coefficient, reduced word) for chord c, the empty word standing for 1.
    classes, when given, is the loop class in Z^{handles} of every letter (chords first, then u_0, u_0^-1, u_1, ...),
    and every differential is homogeneous for it. labels, when given, is the label of every letter in the free group on
    the plat's n_handle_generators handles (words as in groups.py), and relators the words that the 2-handles kill
    (see loop_words); every term of every differential then has the label of its chord in pi_1(X) = group."""
    generators: tuple[Generator, ...]
    differential: tuple[tuple[tuple[int, tuple[int, ...]], ...], ...]
    handles: tuple[HandleLetter, ...]
    n_components: int
    classes: Sequence | None = None
    labels: Sequence | None = None
    relators: tuple = ()
    n_handle_generators: int = 0

    # ---- letters ----

    @property
    def n_chords(self) -> int:
        """The number of chords (the letters 0 .. n_chords - 1)."""
        return len(self.generators)

    @property
    def n_letters(self) -> int:
        """The number of letters: the chords, then u_h and u_h^-1 for each handle."""
        return len(self.generators) + 2 * len(self.handles)

    def is_chord(self, letter: int) -> bool:
        """Whether `letter` is a chord rather than a handle letter."""
        return letter < len(self.generators)

    def inverse(self, letter: int) -> int | None:
        """The inverse of a handle letter (None for a chord)."""
        if letter < len(self.generators):
            return None
        return letter + 1 if (letter - len(self.generators)) % 2 == 0 else letter - 1

    def is_inverse_letter(self, letter: int) -> bool:
        """Whether `letter` is some u_h^-1."""
        return letter >= len(self.generators) and (letter - len(self.generators)) % 2 == 1

    def handle_of(self, letter: int) -> int:
        """The handle h of a handle letter u_h or u_h^-1."""
        return (letter - len(self.generators)) // 2

    def degree(self, letter: int) -> int:
        """The degree of a letter (u_h^-1 has minus the degree of u_h)."""
        if letter < len(self.generators):
            return self.generators[letter].degree
        d = self.handles[self.handle_of(letter)].degree
        return -d if self.is_inverse_letter(letter) else d

    def ends(self, letter: int) -> tuple[int, int]:
        """(top, bottom) of a letter; an inverse handle letter has the ends of u_h swapped."""
        if letter < len(self.generators):
            g = self.generators[letter]
            return g.top, g.bottom
        u = self.handles[self.handle_of(letter)]
        return (u.bottom, u.top) if self.is_inverse_letter(letter) else (u.top, u.bottom)

    def name(self, letter: int) -> str:
        """The name of a letter: a chord's generator name, or 'u0', 'u0^-1' and so on for handle letters."""
        if letter < len(self.generators):
            return self.generators[letter].name
        u = self.handles[self.handle_of(letter)]
        return u.name + ('^-1' if self.is_inverse_letter(letter) else '')

    def show(self, word: Sequence[int]) -> str:
        """A readable form of a word ('1' when empty)."""
        return ' '.join(self.name(c) for c in word) or '1'

    def word_degree(self, word: Sequence[int]) -> int:
        """The degree of a word: the sum of its letters' degrees."""
        return sum(self.degree(c) for c in word)

    def composable(self, a: int, b: int) -> bool:
        """Whether letter `b` can follow letter `a` (the bottom of a is the top of b)."""
        return self.ends(a)[1] == self.ends(b)[0]

    def reduce(self, word: Sequence[int]) -> tuple[int, ...]:
        """The word with every u u^-1 and u^-1 u removed."""
        out: list[int] = []
        for letter in word:
            if out and self.inverse(letter) == out[-1]:
                out.pop()
            else:
                out.append(letter)
        return tuple(out)

    def invert_word(self, word: Sequence[int]) -> tuple[int, ...]:
        """The inverse of a word in handle letters only."""
        out = []
        for c in reversed(word):
            inv = self.inverse(c)
            if inv is None:
                raise ValueError("invert_word takes handle letters only")
            out.append(inv)
        return tuple(out)

    def letter_class(self, letter: int) -> tuple[int, ...]:
        """The loop class of a letter in Z^{handles} (() when classes were not computed)."""
        return self.classes[letter] if self.classes is not None else ()

    def word_class(self, word: Sequence[int]) -> tuple[int, ...]:
        """The loop class of a word in Z^{handles}: the sum of its letters' classes (() without classes)."""
        if self.classes is None:
            return ()
        total = [0] * len(self.handles)
        for c in word:
            for i, x in enumerate(self.classes[c]):
                total[i] += x
        return tuple(total)

    def word_label(self, word: Sequence[int]) -> tuple[int, ...]:
        """The label of a word in the free group on the handle generators (freely reduced)."""
        labels = self.labels
        if labels is None:
            raise ValueError("this LaurentDGA has no loop labels")
        return free_reduce([x for c in word for x in labels[c]])

    @cached_property
    def group(self) -> FreeGroup | FreeAbelianGroup | SmallCancellationGroup:
        """pi_1(X) as a presented group (groups.presented_group), from the labels' relators.

        :raises NotImplementedError: when no conjugacy algorithm applies to the presentation
        """
        if self.labels is None:
            raise ValueError("this LaurentDGA has no loop labels")
        return _presented_group(self.n_handle_generators, self.relators)

    # ---- the differential ----

    def apply_differential(self, word: tuple[int, ...]) -> dict[tuple[int, ...], int]:
        """d(word) by the Leibniz rule (handle letters have d = 0), as {reduced word: coefficient}."""
        out: defaultdict[tuple[int, ...], int] = defaultdict(int)
        degree_before = 0
        for i, c in enumerate(word):
            if c < len(self.generators):
                sign = parity_sign(degree_before)
                for coeff, w in self.differential[c]:
                    out[self.reduce(word[:i] + w + word[i + 1:])] += sign * coeff
            degree_before += self.degree(c)
        return {w: v for w, v in out.items() if v}

    def validate(self) -> None:
        """Raise InvalidDGA unless every term of every d(c) is reduced, composable, of degree |c| - 1 with the ends of
        c, homogeneous for the loop classes and labels (when given; labels only when the group has a conjugacy
        algorithm), and d^2 = 0."""
        group = None
        if self.labels is not None:
            with contextlib.suppress(NotImplementedError):
                group = self.group
        for c, g in enumerate(self.generators):
            for _coeff, w in self.differential[c]:
                if self.reduce(w) != w:
                    raise InvalidDGA(f"d({g.name}) has the unreduced term {self.show(w)}")
                if not w:
                    if g.top != g.bottom or g.degree != 1:
                        raise InvalidDGA(f"d({g.name}) has a constant term but {g.name} is not a degree-1 loop")
                    continue
                if any(not self.composable(w[i], w[i + 1]) for i in range(len(w) - 1)):
                    raise InvalidDGA(f"d({g.name}) has the non-composable term {self.show(w)}")
                if (self.ends(w[0])[0], self.ends(w[-1])[1]) != (g.top, g.bottom):
                    raise InvalidDGA(f"d({g.name}) has the term {self.show(w)} with the wrong ends")
                if self.word_degree(w) != g.degree - 1:
                    raise InvalidDGA(f"d({g.name}) has the term {self.show(w)} of the wrong degree")
                if self.classes is not None and self.word_class(w) != self.letter_class(c):
                    raise InvalidDGA(f"d({g.name}) has the term {self.show(w)} in another loop class")
                if (group is not None and self.labels is not None
                        and not group.equal(self.word_label(w), self.labels[c])):
                    raise InvalidDGA(f"d({g.name}) has the term {self.show(w)} with another label in pi_1")
            total: defaultdict[tuple[int, ...], int] = defaultdict(int)
            for coeff, w in self.differential[c]:
                for w2, v in self.apply_differential(w).items():
                    total[w2] += coeff * v
            if any(total.values()):
                raise InvalidDGA(f"d^2 != 0 on {g.name}")

    def least_weights(self, initial: Sequence[int] | None = None) -> tuple[int, ...]:
        """The least chord weights w >= initial (default 1) with w(c) >= 1 + w(word) + 2 w(u) for every word of d(c)
        and every inverse letter u^-1 in it (w(c) >= 1 + w(word) when it has none), handle letters weighing 1.

        The extra 2 w(u) is what makes every weight-truncation F_W of the Hochschild complex a subcomplex: its
        differential marks each letter of d(c) in turn, and marking u^-1 gives -u^-1 du u^-1, two letters longer.
        Returns the weights of all letters (chords first, then u_0, u_0^-1, ...)."""
        n = len(self.generators)
        w = list(initial) if initial is not None else [1] * n
        w += [1] * (2 * len(self.handles))

        def bound(word: tuple[int, ...]) -> int:
            extra = max([2 * w[x] for x in word if self.is_inverse_letter(x)] + [0])
            return sum(w[x] for x in word) + extra
        for _ in range(n + 1):
            changed = False
            for c in range(n):
                need = 1 + max([bound(word) for _, word in self.differential[c]] + [0])
                if need > w[c]:
                    w[c] = need
                    changed = True
            if not changed:
                return tuple(w)
        raise NotActionDecreasing("the differential of the Laurent DGA is not action-decreasing")

    # ---- construction ----

    @classmethod
    def from_quiver_dga(
        cls, dga: QuiverDGA, classes: dict[str, tuple[int, ...]] | None = None, labels: tuple | None = None
    ) -> LaurentDGA:
        """Replace the handle generators of each 2-strand handle of a QuiverDGA (named 'C{p}_{i}_{j}_{h}', as
        from_plat_diagram names them) by a handle letter: c^0_{ij} -> u_h, every other c^p dropped (Etgu-Lekili,
        arXiv:1703.04515, Section 3.2). The letter keeps the degree of c^0_{ij}. A handle with 3 or more strands keeps
        its generators c^0, c^1 as ordinary generators (Etgu-Lekili, Theorem 12).

        :param classes: optional {generator name: loop class} for the chords and every kept handle generator
        :param labels: optional (labels, relators, number of handles) from loop_words, labels by generator name
        :raises InvalidDGA: for a 1-strand handle, a 3+ strand handle with levels other than 0 and 1, or a chord that
            uses a dropped generator
        """
        handle_gens = defaultdict(list)
        chords = []
        for i, g in enumerate(dga.generators):
            m = HANDLE_NAME.match(g.name)
            if m:
                handle_gens[int(m.group(4))].append((int(m.group(1)), i, g))
            else:
                chords.append(i)
        handles: list[HandleLetter] = []
        letter_of: dict[int, int] = {}
        two_strand = {}
        for h in sorted(handle_gens):
            levels = {p for p, i, g in handle_gens[h]}
            strands: set[str] = set()
            for _, _, g in handle_gens[h]:
                match = HANDLE_NAME.match(g.name)
                assert match is not None  # handle_gens holds handle generators only
                strands.update(match.group(2, 3))
            if len(strands) < 2:
                raise InvalidDGA(f"handle {h} has {len(strands)} strand; handle_model='laurent' needs 2 or more "
                                 "(use handle_model='etgu-lekili' or 'truncation')")
            if len(strands) == 2:
                two_strand[h] = [(i, g) for p, i, g in handle_gens[h] if p == 0]
            elif levels != {0, 1}:
                raise InvalidDGA(f"handle {h} has {len(strands)} strands, so handle_model='laurent' keeps its "
                                 "Etgu-Lekili generators c^0, c^1 (Theorem 12), and needs handle_levels=1")
            else:
                # K_n is not formal for n >= 3, so there is no letter model: keep the finite Etgu-Lekili algebra A_n
                # (c^0 and c^1 only) as ordinary generators.
                chords += sorted(i for p, i, g in handle_gens[h])
        n = len(chords)
        for h, level0 in two_strand.items():
            if len(level0) != 1:
                raise InvalidDGA(f"handle {h} has {len(level0)} generators c^0")
            i, g = level0[0]
            letter_of[i] = n + 2 * len(handles)
            handles.append(HandleLetter(name=f'u{len(handles)}', top=g.top, bottom=g.bottom, source=g.name,
                                        degree=g.degree))
        index = {c: k for k, c in enumerate(chords)}
        index.update(letter_of)
        diff = []
        for c in chords:
            terms: defaultdict[tuple[int, ...], int] = defaultdict(int)
            for coeff, word in dga.differential[c]:
                if any(x not in index for x in word):
                    raise InvalidDGA(f"d({dga.generators[c].name}) uses a 2-strand handle generator other than "
                                     "c^0")
                terms[tuple(index[x] for x in word)] += coeff
            diff.append(tuple((v, w) for w, v in sorted(terms.items(), key=lambda t: (len(t[0]), t[0])) if v))
        letter_classes: tuple[tuple[int, ...], ...] | None = None
        if classes is not None:
            class_list = [tuple(classes[dga.generators[c].name]) for c in chords]
            for u in handles:
                cl = tuple(classes[u.source])
                class_list += [cl, tuple(-x for x in cl)]
            letter_classes = tuple(class_list)
        letter_labels: tuple[Any, ...] | None = None
        relators: Any = ()
        n_handle_generators = 0
        if labels is not None:
            names, relators, n_handle_generators = labels
            label_list = [names[dga.generators[c].name] for c in chords]
            for u in handles:
                label_list += [names[u.source], invert(names[u.source])]
            letter_labels = tuple(label_list)
        out = cls(tuple(dga.generators[c] for c in chords), tuple(diff), tuple(handles), dga.n_components,
                  letter_classes, letter_labels, tuple(relators), n_handle_generators)
        out.validate()
        return out

    @classmethod
    def from_plat_diagram(cls, pd: PlatDiagram, t_value: int = -1, split_classes: bool = True) -> LaurentDGA:
        """The Laurent DGA of a plat with 1-handles, with loop classes and pi_1 labels when split_classes (see
        loop_classes and loop_words)."""
        dga = QuiverDGA.from_plat_diagram(pd, t_value=t_value, handle_levels=1)
        if not split_classes:
            return cls.from_quiver_dga(dga)
        labels, relators = loop_words(pd, dga)
        return cls.from_quiver_dga(dga, loop_classes(pd, dga),
                                   (labels, relators, len(pd.num_strands_per_handle)))


def loop_words(pd: PlatDiagram, dga: QuiverDGA) -> tuple[dict[str, tuple[int, ...]], tuple[tuple[int, ...], ...]]:
    """Labels in pi_1(X) for the chords and handle generators of a plat with 1-handles, and the relators of pi_1(X).

    pi_1 of the 1-handlebody is free on one generator g_h per handle, the class of a loop through handle h once from
    right to left. Walk each component from its first line segment, recording the word phi(segment) of handles crossed
    so far (g_h when crossing right to left, g_h^-1 the other way), and give a chord or handle generator the label
    phi(upper strand) phi(lower strand)^-1. A closed word c_1 ... c_k then traces a loop of class
    phi(t_1) phi(b_1)^-1 ... phi(t_k) phi(b_k)^-1 up to conjugacy (the knot paths from b_i to t_{i+1} carry
    phi(b_i)^-1 phi(t_{i+1}), the chords themselves stay in the simply connected front), and the word R_i of each whole
    component is killed by its 2-handle, so labels live in pi_1(X) = F / <<R_1, ..., R_m>>. Abelianized, these are the
    classes of loop_classes.

    :return: ({generator name: word}, (R_1, ..., R_m)), words as tuples of +-(h + 1) (see groups.py)
    """
    phi, relators = {}, []
    for knot in pd.knots:
        start = knot['line_segments'][0]
        current, orientation = start, start.orientation
        v: list[int] = []
        while True:
            phi[id(current)] = tuple(v)
            nxt, next_orientation = pd._next_line_segment_and_orientation(current, orientation)
            h = current.one_handle_index
            if h is not None and ((orientation == 'r' and current.x_left == pd.max_x_left and nxt.x_left == 0) or
                                  (orientation == 'l' and current.x_left == 0 and nxt.x_left == pd.max_x_left)):
                v = list(free_reduce(v + [h + 1 if orientation == 'r' else -(h + 1)]))
            current, orientation = nxt, next_orientation
            if current is start:
                break
        relators.append(tuple(v))
    out = {}

    def label(top: LineSegment, bottom: LineSegment) -> tuple[int, ...]:
        return free_reduce(phi[id(top)] + invert(phi[id(bottom)]))
    chords = sorted(pd.chords, key=lambda c: c.x)
    for g, chord in zip(dga.generators, chords, strict=False):
        out[g.name] = label(chord.top_line_segment, chord.bottom_line_segment)
    for g in dga.generators:
        m = HANDLE_NAME.match(g.name)
        if m:
            i, j = int(m.group(2)), int(m.group(3))
            out[g.name] = label(*(pd.get_line_segment_by_left_xy(x=0, y=y) for y in (i, j)))
    return out, tuple(relators)


def loop_classes(pd: PlatDiagram, dga: QuiverDGA) -> dict[str, tuple[int, ...]]:
    """{generator name: class in Z^{handles}} for the chords and the handle generators c^p_{ij} of a plat with 1-handles
    (c^p_{ij} gets the class of c^0_{ij}, as d c^p_{ij} is homogeneous).

    Walk each component from its first line segment, adding +-e_h each time it crosses handle h from right to left
    (that is, in the direction the plat leaves the right edge and re-enters at the left), and give a chord the class
    phi(upper strand) - phi(lower strand). Closed words get the H_1 class of the loop they trace in #(S^1 x S^2), which
    is a class of X only when every component's own class is 0 (the 2-handle kills it).

    :raises InvalidDGA: if some component has a nonzero class, so that Z^{handles} does not grade HH(X)
    """
    n_handles = len(pd.num_strands_per_handle)
    phi = {}
    for label, knot in enumerate(pd.knots):
        start = knot['line_segments'][0]
        current, orientation, v = start, start.orientation, [0] * n_handles
        while True:
            phi[id(current)] = tuple(v)
            nxt, next_orientation = pd._next_line_segment_and_orientation(current, orientation)
            h = current.one_handle_index
            if h is not None and ((orientation == 'r' and current.x_left == pd.max_x_left and nxt.x_left == 0) or
                                  (orientation == 'l' and current.x_left == 0 and nxt.x_left == pd.max_x_left)):
                v[h] += 1 if orientation == 'r' else -1
            current, orientation = nxt, next_orientation
            if current is start:
                break
        if any(v):
            raise InvalidDGA(f"component {label} has the loop class {tuple(v)}, so loop classes in Z^{n_handles} do "
                             "not split HH(X); pass loop_class=None")
    out = {}
    chords = sorted(pd.chords, key=lambda c: c.x)
    for g, chord in zip(dga.generators, chords, strict=False):
        top, bottom = phi[id(chord.top_line_segment)], phi[id(chord.bottom_line_segment)]
        out[g.name] = tuple(a - b for a, b in zip(top, bottom, strict=True))
    for g in dga.generators:
        m = HANDLE_NAME.match(g.name)
        if m:
            i, j = int(m.group(2)), int(m.group(3))
            top_ls, bottom_ls = (pd.get_line_segment_by_left_xy(x=0, y=y) for y in (i, j))
            out[g.name] = tuple(a - b for a, b in zip(phi[id(top_ls)], phi[id(bottom_ls)], strict=True))
    return out


# ---- cancelling against units ----

@dataclass(frozen=True)
class UnitPair:
    """One cancelled pair: d a = sign * p b q + (the rest), p and q words in handle letters; b was replaced by
    `substitution` = -sign p^-1 (the rest) q^-1 everywhere."""
    a: str
    b: str
    sign: int
    left: str                 # p, by letter names ('1' when empty)
    right: str                # q
    substitution: tuple       # ((coefficient, word of letter names), ...)


def cancel_units(ldga: LaurentDGA) -> tuple[LaurentDGA, tuple[UnitPair, ...]]:
    """Cancel pairs (a, b) with d a = lam * p b q + v, lam = +-1, p and q words in handle letters, until none is left.

    The conditions are those of cancel.py: v contains neither a nor b, and d b does not contain a. Since p and q are
    invertible, b' = lam p b q + v is an invertible change of variables with d a = b', and the pair (a, b') is removed
    by the algebra map a -> 0, b -> -lam p^-1 v q^-1, a quasi-isomorphism. Candidates a are scanned heaviest first
    (least weights, recomputed after each pair), then by name. As in cancel.py, a pair is skipped when the DGA without
    it has no action weights, and tried again after another pair is cancelled.

    :return: (cancelled LaurentDGA, tuple of UnitPair)
    :raises NotActionDecreasing: when ldga itself has no action weights
    """
    alive = list(range(ldga.n_chords))
    diff = {c: list(ldga.differential[c]) for c in alive}
    weights = ldga.least_weights()
    pairs: list[UnitPair] = []
    while True:
        for a, b, lam, p, q, rest in _find_unit_pairs(ldga, alive, diff, weights):
            p_inv, q_inv = ldga.invert_word(p), ldga.invert_word(q)
            replacement = [(-lam * coeff, ldga.reduce(p_inv + w + q_inv)) for coeff, w in rest]
            left = [x for x in alive if x not in (a, b)]
            new_diff = {x: _substitute(ldga, diff[x], a, b, replacement) for x in left}
            try:
                new_weights = _rebuild(ldga, left, new_diff, validate=False).least_weights()
            except NotActionDecreasing:
                continue
            pairs.append(UnitPair(
                a=ldga.name(a), b=ldga.name(b), sign=lam, left=ldga.show(p), right=ldga.show(q),
                substitution=tuple((coeff, tuple(ldga.name(x) for x in w)) for coeff, w in replacement)))
            alive, diff, weights = left, new_diff, new_weights
            break
        else:
            return _lighten(_rebuild(ldga, alive, diff)), tuple(pairs)


def _lighten(ldga: LaurentDGA) -> LaurentDGA:
    """Replace chords c by c' = p c q, p and q handle letters or empty, while that lowers the total least weight.

    c -> p^-1 c' q^-1 is an invertible change of variables, so HH is unchanged; it only moves unit letters out of the
    differentials (on the T*T^2 plat, d c = -u0 + u1^-1 u0 u1 becomes d c' = -u1 u0 + u0 u1, of weight 3 instead of 4).
    """
    units = [()] + [(x,) for x in range(ldga.n_chords, ldga.n_letters)]
    current = ldga
    best = sum(current.least_weights()[:current.n_chords])
    improved = True
    while improved:
        improved = False
        for c in range(current.n_chords):
            for p in units:
                for q in units:
                    if not p and not q:
                        continue
                    candidate = _conjugated(current, c, p, q)
                    if candidate is None:
                        continue
                    total = sum(candidate.least_weights()[:candidate.n_chords])
                    if total < best:
                        current, best, improved = candidate, total, True
    return current


def _conjugated(ldga: LaurentDGA, c: int, p: tuple[int, ...], q: tuple[int, ...]) -> LaurentDGA | None:
    """The DGA with chord c replaced by c' = p c q, or None when p c q is not composable. Handle letters have d = 0, so
    d c' = (-1)^|p| p (d c) q."""
    g = ldga.generators[c]
    if (p and ldga.ends(p[-1])[1] != g.top) or (q and ldga.ends(q[0])[0] != g.bottom):
        return None
    top = ldga.ends(p[0])[0] if p else g.top
    bottom = ldga.ends(q[-1])[1] if q else g.bottom
    p_inv, q_inv = ldga.invert_word(p), ldga.invert_word(q)
    diff = {}
    for x in range(ldga.n_chords):
        terms = list(ldga.differential[x])
        if x == c:
            terms = [(parity_sign(ldga.word_degree(p)) * v, ldga.reduce(p + w + q)) for v, w in terms]
        replaced: defaultdict[tuple[int, ...], int] = defaultdict(int)
        for v, w in terms:
            word = []
            for letter in w:
                word += list(p_inv) + [c] + list(q_inv) if letter == c else [letter]
            replaced[ldga.reduce(word)] += v
        diff[x] = [(v, w) for w, v in replaced.items() if v]
    gens = list(ldga.generators)
    gens[c] = Generator(name=g.name, degree=ldga.word_degree(p) + g.degree + ldga.word_degree(q), top=top,
                        bottom=bottom)
    classes, labels = ldga.classes, ldga.labels
    if classes is not None:
        classes = list(classes)
        classes[c] = ldga.word_class(p + (c,) + q)
        classes = tuple(classes)
    if labels is not None:
        labels = list(labels)
        labels[c] = ldga.word_label(p + (c,) + q)
        labels = tuple(labels)
    moved = replace(ldga, generators=tuple(gens), classes=classes, labels=labels)
    out = _rebuild(moved, list(range(ldga.n_chords)), diff, validate=False)
    if any(_has_constant_problem(out, x) for x in range(out.n_chords)):
        return None
    out.validate()
    return out


def _has_constant_problem(ldga: LaurentDGA, c: int) -> bool:
    """A constant term on a chord that is no longer a loop (cannot happen for a valid change, checked anyway)."""
    g = ldga.generators[c]
    return any(not w and g.top != g.bottom for _, w in ldga.differential[c])


def _find_unit_pairs(ldga: LaurentDGA, alive: list[int], diff: dict[int, list[tuple[int, tuple[int, ...]]]],
                     weights: Sequence[int]) -> Iterator[tuple[Any, ...]]:
    """The pairs (a, b, lam, p, q, rest) that satisfy the conditions of cancel_units, in its order. weights are the
    least weights of the chords in alive."""
    order = sorted(range(len(alive)), key=lambda k: (-weights[k], ldga.generators[alive[k]].name))
    for k in order:
        a = alive[k]
        terms = diff[a]
        for coeff, word in terms:
            if coeff not in (1, -1):
                continue
            chords_in = [i for i, x in enumerate(word) if ldga.is_chord(x)]
            if len(chords_in) != 1:
                continue
            pos = chords_in[0]
            b = word[pos]
            if b == a or ldga.word_degree(word) != ldga.degree(a) - 1:
                continue
            rest = [(c, w) for c, w in terms if w != word]
            if any(a in w or b in w for _, w in rest):
                continue
            if any(a in w for _, w in diff[b]):
                continue
            yield a, b, coeff, word[:pos], word[pos + 1:], rest


def _substitute(
    ldga: LaurentDGA,
    terms: list[tuple[int, tuple[int, ...]]],
    a: int,
    b: int,
    replacement: list[tuple[int, tuple[int, ...]]],
) -> list[tuple[int, tuple[int, ...]]]:
    """Apply a -> 0 and b -> replacement to a list of (coefficient, word), reducing the words."""
    out: defaultdict[tuple[int, ...], int] = defaultdict(int)
    for coeff, word in terms:
        if a in word:
            continue
        partial: list[tuple[int, tuple[int, ...]]] = [(coeff, ())]
        for letter in word:
            if letter == b:
                partial = [(c1 * c2, w1 + w2) for c1, w1 in partial for c2, w2 in replacement]
            else:
                partial = [(c1, w1 + (letter,)) for c1, w1 in partial]
        for c1, w1 in partial:
            out[ldga.reduce(w1)] += c1
    return [(c, w) for w, c in out.items() if c]


def _rebuild(ldga: LaurentDGA, alive: list[int], diff: dict[int, list[tuple[int, tuple[int, ...]]]],
             validate: bool = True) -> LaurentDGA:
    """The LaurentDGA on the chords in `alive` (original indices), with handle letters renumbered after them."""
    n_old, n_new = ldga.n_chords, len(alive)
    index = {c: k for k, c in enumerate(alive)}
    index.update({n_old + k: n_new + k for k in range(2 * len(ldga.handles))})
    terms = []
    for c in alive:
        collected: defaultdict[tuple[int, ...], int] = defaultdict(int)
        for coeff, w in diff[c]:
            collected[tuple(index[x] for x in w)] += coeff
        terms.append(tuple((v, w) for w, v in sorted(collected.items(), key=lambda t: (len(t[0]), t[0])) if v))
    classes = labels = None
    if ldga.classes is not None:
        classes = tuple(ldga.classes[c] for c in alive) + tuple(ldga.classes[n_old:])
    if ldga.labels is not None:
        labels = tuple(ldga.labels[c] for c in alive) + tuple(ldga.labels[n_old:])
    out = replace(ldga, generators=tuple(ldga.generators[c] for c in alive), differential=tuple(terms),
                  classes=classes, labels=labels)
    if validate:
        out.validate()
    return out


# ---- the Hochschild complex ----

class LaurentHochschildComplex(FilteredComplex):
    """The small Hochschild complex of a LaurentDGA, truncated by action weight, in one loop class (or all).

    Basis elements, as in hochschild.py but with reduced words:

    - ('t', i): the empty loop at component i (only in the trivial class);
    - ('c', w): a nonempty reduced word w closing up into a composable cycle;
    - ('h', w): w[0] is the marked letter, a chord c or a handle letter u_h standing for du_h, and w[1:] is a reduced
      word (possibly empty) with w closing up. Inverse letters are never marked.

    The differential is that of HochschildComplex, products taken in B (words reduced), with marking extended to the
    free group by  mark(u) = du,  mark(u^-1) = -u^-1 du u^-1, and d(du) = 0:

        d(hat(m u)) = check(reduce(rot(m u, 2))) - check(reduce(m u))
                      - sum over lam b_1 ... b_k in d(m), letters b_i, of lam * (marking of b_i, rotated to the front)
                      + (-1)^{|m| + 1} hat(m d(u)).

    :param loop_class: a tuple in Z^{handles} (needs ldga.classes), or None for every class at once
    :param weights: weights of all letters (default ldga.least_weights())
    :param conjugacy_class: a free homotopy class of loops in X, that is a conjugacy class of pi_1(X), given by a
        word in the handle letters (names separated by spaces, as 'u0 u1^-1', or '1' for the trivial class) or as a
        tuple of letters; keeps only the words whose label (ldga.labels) is conjugate to its label in ldga.group.
        Needs labels; the loop class in Z^{handles} is then that word's class, used for pruning only
    """

    def __init__(
        self,
        ldga: LaurentDGA,
        loop_class: tuple[int, ...] | None = None,
        weights: Sequence[int] | None = None,
        include_tau: bool = True,
        conjugacy_class: str | Sequence[int] | None = None,
    ) -> None:
        self.target = None
        if conjugacy_class is not None:
            if ldga.labels is None:
                raise ValueError("conjugacy_class needs a LaurentDGA with loop labels (split_classes=True)")
            if isinstance(conjugacy_class, str):
                names = {ldga.name(c): c for c in range(ldga.n_letters)}
                letters = []
                for token in conjugacy_class.split():
                    if token != '1' and token not in names:
                        raise ValueError(f"unknown letter {token!r} in conjugacy_class (letters: "
                                         f"{', '.join(names)})")
                    if token != '1':
                        letters.append(names[token])
                word = tuple(letters)
            else:
                word = tuple(conjugacy_class)
            group = ldga.group
            self.target = cyclic_reduce(ldga.word_label(word))
            self.target_word = word
            self.target_trivial = group.is_trivial(self.target)
            if ldga.classes is not None:
                cls = ldga.word_class(word)
                if loop_class is not None and tuple(loop_class) != cls:
                    raise ValueError(f"conjugacy_class has the loop class {cls}, not {tuple(loop_class)}")
                loop_class = cls
            self._conjugate: dict[Any, Any] = {}
            self.quotient = (finite_quotient(group.n_generators, group.relators, degree=6)
                             if isinstance(group, SmallCancellationGroup) else None)
            if self.quotient is not None:
                self._target_in_quotient = self.quotient.conjugacy_class(self.quotient.image(self.target))
        self._table: tuple[int, tuple[Any, Any, Any, list[frozenset[Any]]]] | None = None
        if loop_class is not None:
            if ldga.classes is None:
                raise ValueError("loop_class needs a LaurentDGA with loop classes")
            loop_class = tuple(loop_class)
            if len(loop_class) != len(ldga.handles):
                raise ValueError(f"loop_class needs {len(ldga.handles)} coordinates")
        self.ldga = ldga
        self.loop_class = loop_class
        self.weights = tuple(weights) if weights is not None else ldga.least_weights()
        if any(w < 1 for w in self.weights):
            raise ValueError("every letter needs weight >= 1")
        self.include_tau = (include_tau and (loop_class is None or not any(loop_class))
                            and (self.target is None or self.target_trivial))
        self._words: dict[tuple[int | None, int], tuple[int, list[tuple[tuple[int, ...], int]]]] = {}
        self._basis: dict[Any, tuple[Any, ...]] = {}
        self._boundary: dict[Any, dict[tuple, int]] = {}

    def weight(self, element: tuple) -> int:
        """The action weight of a basis element: the sum of its letters' weights (0 for an empty loop)."""
        return 0 if element[0] == 't' else sum(self.weights[c] for c in element[1])

    def degree(self, element: tuple) -> int:
        """The degree of a basis element: its word's degree, plus 1 when it is hatted."""
        if element[0] == 't':
            return 0
        return self.ldga.word_degree(element[1]) + (1 if element[0] == 'h' else 0)

    def _in_class(self, word: Sequence[int], cls: tuple[int, ...] | None = None) -> bool:
        """Whether a closed word lies in the loop class and the conjugacy class kept (if any). cls, when given, is the
        word's loop class, already known."""
        if self.loop_class is not None and (cls if cls is not None else self.ldga.word_class(word)) != self.loop_class:
            return False
        if self.target is None:
            return True
        key = least_rotation(cyclic_reduce(self.ldga.word_label(word)))
        found = self._conjugate.get(key)
        if found is None:
            if self.quotient is not None and self.quotient.image(key) not in self._target_in_quotient:
                found = False
            else:
                found = self.ldga.group.is_conjugate(key, self.target)
            self._conjugate[key] = found
        return found

    def _search(self, marker: int | None, degree: int, max_weight: int) -> list[tuple[tuple[int, ...], int]]:
        """The words of the basis elements of `degree` and weight <= max_weight of one kind, as (word, weight): the
        checked words ('c') when marker is None, otherwise the words of the hatted elements ('h') marked by `marker`,
        which start with it. Only closed words in the class kept (_in_class) are returned.

        Words are extended one letter at a time, and a partial word is dropped as soon as its degree cannot reach
        `degree` within the weight left (degree reach), its loop class cannot reach the target class (each letter
        moves it by at most `slope` per unit of weight, in the L1 norm), or its image in a finite quotient Q of pi_1
        cannot be completed to the target's conjugacy class by letters of the weight left (composability ignored). A
        hatted word is searched with its marker in front, so all three tests see the whole word and its own budget.
        The letter after the marker may be the marker's inverse, since the marker stands for du, not u; the rest of
        the word is reduced. Results are cached, and a search at a smaller cap filters a cached one."""
        key = (marker, degree)
        cached = self._words.get(key)
        if cached is not None and cached[0] >= max_weight:
            return cached[1] if cached[0] == max_weight else [(w, wt) for w, wt in cached[1] if wt <= max_weight]
        L = self.ldga
        n = L.n_letters
        weights, degrees = self.weights, [L.degree(c) for c in range(n)]
        letters = [(weights[c], degrees[c]) for c in range(n) if weights[c] <= max_weight]
        rise, fall = [0] * (max_weight + 1), [0] * (max_weight + 1)
        for r in range(1, max_weight + 1):
            rise[r] = max([rise[r - 1]] + [d + rise[r - w] for w, d in letters if w <= r])
            fall[r] = max([fall[r - 1]] + [-d + fall[r - w] for w, d in letters if w <= r])
        ends = [L.ends(c) for c in range(n)]
        followers = [[b for b in range(n) if ends[a][1] == ends[b][0] and L.inverse(a) != b] for a in range(n)]

        target = self.loop_class
        if target is not None:
            classes = [L.letter_class(c) for c in range(n)]
            slope_num, slope_den = max(((sum(map(abs, classes[c])), weights[c]) for c in range(n)),
                                       key=lambda t: t[0] / t[1], default=(0, 1))

        def reachable(weight: int, deg: int, cls: Any) -> bool:
            r = max_weight - weight
            if not deg - fall[r] <= degree <= deg + rise[r]:
                return False
            if target is None:
                return True
            return sum(abs(a - b) for a, b in zip(target, cls, strict=True)) * slope_den <= slope_num * r

        zero = tuple(0 for _ in L.handles)
        add = (lambda cls, c: tuple(a + b for a, b in zip(cls, classes[c], strict=True))) if target is not None else \
            (lambda cls, c: zero)
        table = self._quotient_table(max_weight)
        good: list[frozenset[Any]] | None = None
        if table is not None:
            images, identity, multiply, good = table
            step = lambda q, c: multiply(q, images[c])
        else:
            identity = None
            step = lambda q, c: None

        def allowed(weight: int, q: Any) -> bool:
            return good is None or q in good[max_weight - weight]

        # A stack entry: (word, weight, degree, loop class, image in Q, letters allowed next).
        stack: list[tuple[tuple[int, ...], int, int, Any, Any, list[int]]] = []
        if marker is None:
            starts = [(c, followers[c]) for c in range(n)]
            shift = 0
        else:
            starts = [(marker, [b for b in range(n) if ends[marker][1] == ends[b][0]])]
            shift = 1  # the mark raises the degree by one
        for c, after in starts:
            cls, q, w, deg = add(zero, c), step(identity, c), weights[c], degrees[c] + shift
            if w <= max_weight and reachable(w, deg, cls) and allowed(w, q):
                stack.append(((c,), w, deg, cls, q, after))
        out: list[tuple[tuple[int, ...], int]] = []
        while stack:
            word, weight, deg, cls, q, after = stack.pop()
            closed = ends[word[-1]][1] == ends[word[0]][0]
            if deg == degree and closed and self._in_class(word, cls if target is not None else None):
                out.append((word, weight))
            for c in after:
                w, dd = weight + weights[c], deg + degrees[c]
                if w > max_weight:
                    continue
                k = add(cls, c)
                if reachable(w, dd, k):
                    q2 = step(q, c)
                    if allowed(w, q2):
                        stack.append((word + (c,), w, dd, k, q2, followers[c]))
        self._words[key] = (max_weight, out)
        return out

    def _quotient_table(self, max_weight: int) -> tuple[Any, Any, Any, list[frozenset[Any]]] | None:
        """For a conjugacy class target in a group with a finite quotient Q: (letter images, identity, multiply,
        good) with good[r] the elements q of Q such that q s lies in the target's class in Q for the image s of some
        word of weight <= r; None otherwise."""
        if self.target is None or self.quotient is None:
            return None
        if self._table is not None and self._table[0] >= max_weight:
            return self._table[1]
        Q, L = self.quotient, self.ldga
        assert L.labels is not None  # a conjugacy target needs letter labels
        images = [Q.image(L.labels[c]) for c in range(L.n_letters)]
        target = Q.conjugacy_class(Q.image(self.target))
        reach = [{Q.identity}]
        for r in range(1, max_weight + 1):
            new = set(reach[r - 1])
            for c in range(L.n_letters):
                if self.weights[c] <= r:
                    new.update(Q.multiply(x, images[c]) for x in reach[r - self.weights[c]])
            reach.append(new)
        good = [frozenset(Q.multiply(t, _perm_inverse(s)) for t in target for s in reach[r])
                for r in range(max_weight + 1)]
        table = (images, Q.identity, Q.multiply, good)
        self._table = (max_weight, table)
        return table

    def basis(self, degree: int, max_weight: int) -> tuple[tuple, ...]:
        """The basis elements in `degree` of weight at most `max_weight`, sorted by (weight, element) (cached)."""
        key = (degree, max_weight)
        if key in self._basis:
            return self._basis[key]
        L = self.ldga
        out: list[tuple[int, tuple[str, Any]]] = []
        if degree == 0 and self.include_tau:
            out += [(0, ('t', i)) for i in range(L.n_components)]
        out += [(w, ('c', word)) for word, w in self._search(None, degree, max_weight)]
        for m in range(L.n_letters):
            if not L.is_inverse_letter(m):
                out += [(w, ('h', word)) for word, w in self._search(m, degree, max_weight)]
        self._basis[key] = tuple(e for _, e in sorted(out))
        return self._basis[key]

    def _check(self, word: tuple[int, ...], top: int) -> tuple | None:
        """The basis element of a closed product word (already reduced): the empty word is the empty loop."""
        return ('c', word) if word else (('t', top) if self.include_tau else None)

    def compute_boundary(self, element: tuple) -> dict[tuple, int]:
        """The differential of a basis element as {basis element: integer coefficient}, not cached (boundary() caches
        it); see the class docstring."""
        L = self.ldga
        out: defaultdict[tuple, int] = defaultdict(int)
        kind = element[0]
        if kind == 'c':
            word = element[1]
            top = L.ends(word[0])[0]
            for w, v in L.apply_differential(word).items():
                e = self._check(w, top)
                if e is not None:
                    out[e] += v
        elif kind == 'h':
            word = element[1]
            m, u = word[0], word[1:]
            top = L.ends(m)[0]
            # rotation part
            s = parity_sign(L.degree(m) * L.word_degree(u))
            for sign, w, t in ((s, L.reduce(u + (m,)), L.ends(u[0])[0] if u else top), (-1, L.reduce(word), top)):
                e = self._check(w, t)
                if e is not None:
                    out[e] += sign
            # the letters of d(m), each marked in turn
            if L.is_chord(m):
                for lam, b in L.differential[m]:
                    for i, letter in enumerate(b):
                        before, after = b[:i], b[i + 1:]
                        rest = L.word_degree(after) + L.word_degree(u)
                        if L.is_inverse_letter(letter):
                            # mark(u^-1) = -u^-1 du u^-1: rotate (before u^-1) to the back, past du u^-1 (after) u,
                            # whose degree is that of (after) u since |du| counts as |u| = -|u^-1|
                            handle = L.inverse(letter)
                            assert handle is not None  # letter is an inverse handle letter
                            sign = lam * parity_sign((L.word_degree(before) + L.degree(letter)) * rest)
                            out[('h', (handle,) + L.reduce((letter,) + after + u + before + (letter,)))] += sign
                        else:
                            sign = lam * parity_sign(L.word_degree(before) * (L.degree(letter) + rest))
                            out[('h', (letter,) + L.reduce(after + u + before))] -= sign
            # m stays marked in front of d(u)
            if u:
                sign = parity_sign(L.degree(m) + 1)
                for w, v in L.apply_differential(u).items():
                    out[('h', (m,) + w)] += sign * v
        return {e: v for e, v in out.items() if v}

    def show(self, element: tuple) -> str:
        """A readable form of a basis element: 't0' for an empty loop, and a word with '^' before a marked
        chord or 'd' before a marked handle letter (as 'du0')."""
        if element[0] == 't':
            return f"t{element[1]}"
        names = [self.ldga.name(c) for c in element[1]]
        if element[0] == 'h':
            names[0] = ('d' if not self.ldga.is_chord(element[1][0]) else '^') + names[0]
        return ' '.join(names)
