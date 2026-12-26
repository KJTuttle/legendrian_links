"""Quiver DGAs: semi-free DGAs over the idempotent ring R = Q^{components}, with plain-integer data.

This is the only module that knows about PlatDiagram and sympy (in `QuiverDGA.from_plat_diagram`). The value of t, the
word rule and the grading are fixed here:

- t_j is set to `t_value` (default -1) for every component;
- the degree of a chord is `LCHGenerator.grading`;
- a word c1 c2 is composable when bottom(c1) == top(c2), where top and bottom are the components of the upper and lower
  strands of the chord. This is the opposite order to `Chord.is_composable_with`, which is not used here.
"""
from __future__ import annotations

import copy
from collections import defaultdict
from collections.abc import Iterable, Sequence
from dataclasses import dataclass
from functools import cached_property
from typing import TYPE_CHECKING

if TYPE_CHECKING:
    from legendrian_links.front import LineSegment
    from legendrian_links.plat_diagram import PlatDiagram

Word = tuple[int, ...]
Term = tuple[int, Word]


class InvalidDGA(ValueError):
    """The data do not define a quiver DGA in the conventions of this subpackage."""


@dataclass(frozen=True)
class Generator:
    """A generator of a quiver DGA: its name, degree, and the components of its upper and lower strands."""
    name: str          # "{3}" for the chord at x = 3
    degree: int        # LCHGenerator.grading
    top: int           # u(c): component of the upper strand
    bottom: int        # b(c): component of the lower strand


@dataclass(frozen=True)
class QuiverDGA:
    """Generators 0, ..., n - 1 and their differentials, each a tuple of (integer coefficient, word) terms with
    the empty word standing for the constant 1 (the idempotent of the generator's component)."""
    generators: tuple[Generator, ...]
    differential: tuple[tuple[Term, ...], ...]
    n_components: int

    # ---- the word rule, degrees and ends ----

    def composable(self, a: int, b: int) -> bool:
        """Whether the word (a, b) is composable. The only place the word rule is written."""
        return self.generators[a].bottom == self.generators[b].top

    @cached_property
    def followers(self) -> tuple[tuple[int, ...], ...]:
        """followers[a] lists, in increasing order, the generators b with (a, b) composable."""
        n = len(self.generators)
        return tuple(tuple(b for b in range(n) if self.composable(a, b)) for a in range(n))

    @cached_property
    def parities(self) -> tuple[int, ...]:
        """The degree of each generator modulo 2, all that signs depend on."""
        return tuple(g.degree % 2 for g in self.generators)

    def is_composable_word(self, word: Sequence[int]) -> bool:
        """Whether each pair of neighbouring letters is composable."""
        return all(self.composable(word[i], word[i + 1]) for i in range(len(word) - 1))

    def word_degree(self, word: Iterable[int]) -> int:
        """The degree of a word: the sum of its letters' degrees."""
        return sum(self.generators[c].degree for c in word)

    def word_ends(self, word: Sequence[int]) -> tuple[int, int]:
        """(top of the first letter, bottom of the last letter) of a nonempty word."""
        return self.generators[word[0]].top, self.generators[word[-1]].bottom

    def index(self, name: str) -> int:
        """The index of the generator with this name; KeyError if there is none."""
        for i, g in enumerate(self.generators):
            if g.name == name:
                return i
        raise KeyError(name)

    # ---- the differential ----

    def apply_differential(self, word: tuple[int, ...]) -> dict[tuple[int, ...], int]:
        """d(word) by the Leibniz rule, as {word: coefficient} without zero coefficients. The term where letter i is
        differentiated has the sign (-1)^{|c_1| + ... + |c_{i-1}|}. The empty word maps to {}."""
        out: defaultdict[tuple[int, ...], int] = defaultdict(int)
        degree_before = 0
        for i, c in enumerate(word):
            sign = -1 if degree_before % 2 else 1
            for coeff, w in self.differential[c]:
                out[word[:i] + w + word[i + 1:]] += sign * coeff
            degree_before += self.generators[c].degree
        return {w: v for w, v in out.items() if v}

    def d_squared_failures(self) -> list[int]:
        """Indices of generators c with d(d(c)) != 0, computed in integers."""
        bad = []
        for c in range(len(self.generators)):
            total: defaultdict[tuple[int, ...], int] = defaultdict(int)
            for coeff, w in self.differential[c]:
                for w2, v in self.apply_differential(w).items():
                    total[w2] += coeff * v
            if any(total.values()):
                bad.append(c)
        return bad

    def validate(self) -> None:
        """Raise InvalidDGA unless every term of d(c) is composable, has ends (top(c), bottom(c)) (a constant term
        needing top(c) == bottom(c)) and has degree |c| - 1, and d^2 = 0 in integers."""
        n = len(self.generators)
        if len(self.differential) != n:
            raise InvalidDGA(f"{n} generators but {len(self.differential)} differentials")
        for c, g in enumerate(self.generators):
            if not (0 <= g.top < self.n_components and 0 <= g.bottom < self.n_components):
                raise InvalidDGA(f"generator {g.name} has a component outside 0..{self.n_components - 1}")
            for coeff, w in self.differential[c]:
                if not isinstance(coeff, int) or coeff == 0:
                    raise InvalidDGA(f"d({g.name}) has the coefficient {coeff!r}")
                if any(not (0 <= letter < n) for letter in w):
                    raise InvalidDGA(f"d({g.name}) has a letter outside the generators in {w}")
                if not w:
                    if g.top != g.bottom:
                        raise InvalidDGA(f"d({g.name}) has a constant term but {g.name} is a mixed chord")
                    if g.degree != 1:
                        raise InvalidDGA(f"d({g.name}) has a constant term but {g.name} has degree {g.degree}")
                    continue
                if not self.is_composable_word(w):
                    raise InvalidDGA(f"d({g.name}) has the non-composable term {self._show(w)}")
                if self.word_ends(w) != (g.top, g.bottom):
                    raise InvalidDGA(f"d({g.name}) has the term {self._show(w)} with ends {self.word_ends(w)}, "
                                     f"not {(g.top, g.bottom)}")
                if self.word_degree(w) != g.degree - 1:
                    raise InvalidDGA(f"d({g.name}) has the term {self._show(w)} of degree {self.word_degree(w)}, "
                                     f"not {g.degree - 1}")
            if len({w for _, w in self.differential[c]}) != len(self.differential[c]):
                raise InvalidDGA(f"d({g.name}) repeats a word")
        bad = self.d_squared_failures()
        if bad:
            raise InvalidDGA(f"d^2 != 0 on {', '.join(self.generators[c].name for c in bad)}")

    def _show(self, word: Iterable[int]) -> str:
        return ' '.join(self.generators[c].name for c in word) or '1'

    # ---- construction ----

    @classmethod
    def from_terms(cls, generators: Sequence[Generator | tuple[str, int, int, int]],
                   differential_by_name: dict[str, list[tuple[int, Sequence[str]]]], n_components: int | None = None,
                   validate: bool = True) -> QuiverDGA:
        """Build a DGA from hand-entered data.

        :param generators: list of Generator or of (name, degree, top, bottom)
        :param differential_by_name: {name: [(coefficient, word of names), ...]}; missing names have d = 0
        :param n_components: defaults to 1 + the largest component used
        :param validate: call validate() before returning
        """
        gens = tuple(g if isinstance(g, Generator) else Generator(*g) for g in generators)
        index = {g.name: i for i, g in enumerate(gens)}
        if len(index) != len(gens):
            raise InvalidDGA("generator names repeat")
        unknown = set(differential_by_name) - set(index)
        if unknown:
            raise InvalidDGA(f"differentials given for unknown generators {sorted(unknown)}")
        diff = []
        for g in gens:
            terms: defaultdict[tuple[int, ...], int] = defaultdict(int)
            for coeff, word in differential_by_name.get(g.name, []):
                try:
                    terms[tuple(index[name] for name in word)] += int(coeff)
                except KeyError as e:
                    raise InvalidDGA(f"d({g.name}) uses the unknown generator {e.args[0]}") from None
            diff.append(_sorted_terms(terms))
        if n_components is None:
            n_components = 1 + max([max(g.top, g.bottom) for g in gens] + [0])
        dga = cls(gens, tuple(diff), n_components)
        if validate:
            dga.validate()
        return dga

    @classmethod
    def from_plat_diagram(cls, pd: PlatDiagram, t_value: int = -1, handle_levels: int | None = None) -> QuiverDGA:
        """The LCH DGA of a plat diagram over Z with every t_j = t_value, chord generators ordered by chord.x.

        Refuses components with rot != 0, since BEE's Z-grading needs rot = 0. A diagram with 1-handles is refused
        unless handle_levels = P is given: then the DGA also has the internal generators c^p_{ij} of every handle
        with p <= P (Ekholm-Ng, arXiv:1307.8436, section 2.3), named "C{p}_{i}_{j}_{handle}", with top and bottom the
        components of strands i and j. Since d(c^p) only uses levels <= p and chords only use c^0, this is a sub-DGA,
        and it has the same least action weights as the infinite DGA, with weight(c^p) >= 2p - 1. pd is not changed:
        when its LCH DGA is not over Z, or keeps fewer levels, the one needed is built on a copy.
        """
        import sympy

        # set_lch only gives a PlatDiagram new attributes, so a shallow copy keeps pd and its LCH DGA as they are
        pd = copy.copy(pd)
        has_handles = pd.has_one_handles()
        if has_handles and handle_levels is None:
            raise InvalidDGA("surgery CH is not implemented for links in #k(S^1 x S^2) (diagrams with 1-handles): "
                             "contact homology with 1-handles needs CH(#S^1 x S^2); use compute_symplectic_homology")
        levels_kept = handle_levels if handle_levels is not None else 0
        if has_handles and levels_kept < 1:
            raise InvalidDGA("handle_levels must be at least 1")
        if pd.lch_dga is None:
            pd.set_lch(lazy_augs=True, lazy_bilin=True, coeff_mod=0)
        for label, knot in enumerate(pd.knots):
            rot = pd.rotation_number_with_handles(label) if has_handles else knot['rot']
            if rot != 0 or knot.get('maslov_mismatch', 0) != 0:
                raise InvalidDGA(f"component {label} has rot = {rot}; surgery needs rot = 0 on every component")
        if has_handles:
            spread = max(max(m.values()) - min(m.values()) for m in pd.handle_potentials)
            needed = 2 * levels_kept - 1 + spread
            if pd.handle_max_degree < needed:
                pd.handle_max_degree = needed
                pd.set_lch(lazy_augs=True, lazy_bilin=True, coeff_mod=0)
        if pd.lch_dga is None or pd.lch_dga.coeff_mod != 0:
            pd.set_lch(lazy_augs=True, lazy_bilin=True, coeff_mod=0)

        lch_generators = sorted(pd.lch_generators, key=lambda g: g.chord.x)
        gens = [Generator(name=str(g.symbol), degree=int(g.grading),
                          top=_component(g.chord.top_line_segment),
                          bottom=_component(g.chord.bottom_line_segment))
                for g in lch_generators]
        symbol_list = [g.symbol for g in lch_generators]
        if has_handles:
            handle_generators = sorted((g for g in pd.handle_generators.values() if g.p <= levels_kept),
                                       key=lambda g: (g.handle_index, g.p, g.i, g.j))
            for h in range(len(pd.num_strands_per_handle)):
                levels = {g.p for g in handle_generators if g.handle_index == h}
                first = 0 if pd.num_strands_per_handle[h] > 1 else 1     # c^0_ij needs i < j
                if levels != set(range(first, levels_kept + 1)):
                    raise InvalidDGA(f"handle {h} has levels {sorted(levels)}, not {first}..{handle_levels}")
            component = {}
            for h in range(len(pd.num_strands_per_handle)):
                for y in pd.handle_potentials[h]:
                    component[(h, y)] = _component(pd.get_line_segment_by_left_xy(x=0, y=y))
            gens += [Generator(name=str(g.symbol), degree=int(g.grading), top=component[(g.handle_index, g.i)],
                               bottom=component[(g.handle_index, g.j)])
                     for g in handle_generators]
            symbol_list += [g.symbol for g in handle_generators]
        assert pd.lch_dga is not None  # set by set_lch above
        symbols = {sym: i for i, sym in enumerate(symbol_list)}
        subs = dict.fromkeys(pd.t_symbols, t_value)
        diff = []
        for sym in symbol_list:
            expr = sympy.expand(sympy.sympify(pd.lch_dga.differentials[sym].expression).subs(subs))
            terms: defaultdict[tuple[int, ...], int] = defaultdict(int)
            for term in sympy.Add.make_args(expr):
                if term == 0:
                    continue
                commuting, non_commuting = term.args_cnc()
                coeff = sympy.Integer(1)
                word = []
                for factor in commuting + non_commuting:
                    base, exp = factor.as_base_exp()
                    if base.is_number:
                        coeff *= factor
                    elif base in symbols and exp.is_Integer and exp > 0:
                        word += [symbols[base]] * int(exp)
                    else:
                        raise InvalidDGA(f"d({sym}) has the unexpected factor {factor}")
                if not coeff.is_Integer:
                    raise InvalidDGA(f"d({sym}) has the non-integer coefficient {coeff}")
                terms[tuple(word)] += int(coeff)
            diff.append(_sorted_terms(terms))
        dga = cls(tuple(gens), tuple(diff), len(pd.knots))
        dga.validate()
        return dga


def _component(segment: LineSegment | None) -> int:
    """The component label of a line segment, which set_knots fills in for every segment."""
    if segment is None or segment.knot_label is None:
        raise InvalidDGA("a line segment has no component label")
    return int(segment.knot_label)


def _sorted_terms(terms: dict[tuple[int, ...], int]) -> tuple[tuple[int, tuple[int, ...]], ...]:
    """{word: coefficient} as a tuple of (coefficient, word) without zeros, sorted by (length, word)."""
    return tuple((v, w) for w, v in sorted(terms.items(), key=lambda item: (len(item[0]), item[0])) if v)
