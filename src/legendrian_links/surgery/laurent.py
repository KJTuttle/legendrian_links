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

Letters of a word: chords are 0..n-1; handle h is the letter n + 2h (u_h) and its inverse n + 2h + 1 (u_h^-1), of
degrees |c^0_{12}| and -|c^0_{12}|. A word is a tuple of letters, always kept reduced (no u u^-1 or u^-1 u next to
each other).
"""
import re
from collections import defaultdict
from dataclasses import dataclass
from .quiver_dga import Generator, InvalidDGA, QuiverDGA
from .sparse_rank import FilteredComplex
from .weights import NotActionDecreasing

HANDLE_NAME = re.compile(r'C(\d+)_(\d+)_(\d+)_(\d+)$')


def _sign(exponent):
    return -1 if exponent % 2 else 1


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
    and every differential is homogeneous for it."""
    generators: tuple[Generator, ...]
    differential: tuple[tuple[tuple[int, tuple[int, ...]], ...], ...]
    handles: tuple[HandleLetter, ...]
    n_components: int
    classes: tuple = None

    # ---- letters ----

    @property
    def n_chords(self):
        return len(self.generators)

    @property
    def n_letters(self):
        return len(self.generators) + 2 * len(self.handles)

    def is_chord(self, letter):
        return letter < len(self.generators)

    def inverse(self, letter):
        """The inverse of a handle letter (None for a chord)."""
        if letter < len(self.generators):
            return None
        return letter + 1 if (letter - len(self.generators)) % 2 == 0 else letter - 1

    def is_inverse_letter(self, letter):
        return letter >= len(self.generators) and (letter - len(self.generators)) % 2 == 1

    def handle_of(self, letter):
        return (letter - len(self.generators)) // 2

    def degree(self, letter):
        if letter < len(self.generators):
            return self.generators[letter].degree
        d = self.handles[self.handle_of(letter)].degree
        return -d if self.is_inverse_letter(letter) else d

    def ends(self, letter):
        """(top, bottom) of a letter; an inverse handle letter has the ends of u_h swapped."""
        if letter < len(self.generators):
            g = self.generators[letter]
            return g.top, g.bottom
        u = self.handles[self.handle_of(letter)]
        return (u.bottom, u.top) if self.is_inverse_letter(letter) else (u.top, u.bottom)

    def name(self, letter):
        if letter < len(self.generators):
            return self.generators[letter].name
        u = self.handles[self.handle_of(letter)]
        return u.name + ('^-1' if self.is_inverse_letter(letter) else '')

    def show(self, word):
        return ' '.join(self.name(c) for c in word) or '1'

    def word_degree(self, word):
        return sum(self.degree(c) for c in word)

    def composable(self, a, b):
        return self.ends(a)[1] == self.ends(b)[0]

    def reduce(self, word):
        """The word with every u u^-1 and u^-1 u removed."""
        out = []
        for letter in word:
            if out and self.inverse(letter) == out[-1]:
                out.pop()
            else:
                out.append(letter)
        return tuple(out)

    def invert_word(self, word):
        """The inverse of a word in handle letters only."""
        return tuple(self.inverse(c) for c in reversed(word))

    def letter_class(self, letter):
        return self.classes[letter] if self.classes is not None else ()

    def word_class(self, word):
        if self.classes is None:
            return ()
        total = [0] * len(self.handles)
        for c in word:
            for i, x in enumerate(self.classes[c]):
                total[i] += x
        return tuple(total)

    # ---- the differential ----

    def apply_differential(self, word):
        """d(word) by the Leibniz rule (handle letters have d = 0), as {reduced word: coefficient}."""
        out = defaultdict(int)
        degree_before = 0
        for i, c in enumerate(word):
            if c < len(self.generators):
                sign = _sign(degree_before)
                for coeff, w in self.differential[c]:
                    out[self.reduce(word[:i] + w + word[i + 1:])] += sign * coeff
            degree_before += self.degree(c)
        return {w: v for w, v in out.items() if v}

    def validate(self):
        """Raise InvalidDGA unless every term of every d(c) is reduced, composable, of degree |c| - 1 with the ends of
        c, homogeneous for the loop classes (when given), and d^2 = 0."""
        for c, g in enumerate(self.generators):
            for coeff, w in self.differential[c]:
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
            total = defaultdict(int)
            for coeff, w in self.differential[c]:
                for w2, v in self.apply_differential(w).items():
                    total[w2] += coeff * v
            if any(total.values()):
                raise InvalidDGA(f"d^2 != 0 on {g.name}")

    def least_weights(self, initial=None):
        """The least chord weights w >= initial (default 1) with w(c) >= 1 + w(word) for every word of d(c), handle
        letters weighing 1. Returns the weights of all letters (chords first, then u_0, u_0^-1, ...)."""
        n = len(self.generators)
        w = list(initial) if initial is not None else [1] * n
        w += [1] * (2 * len(self.handles))
        for _ in range(n + 1):
            changed = False
            for c in range(n):
                need = 1 + max([sum(w[x] for x in word) for _, word in self.differential[c]] + [0])
                if need > w[c]:
                    w[c] = need
                    changed = True
            if not changed:
                return tuple(w)
        raise NotActionDecreasing("the differential of the Laurent DGA is not action-decreasing")

    # ---- construction ----

    @classmethod
    def from_quiver_dga(cls, dga, classes=None):
        """Replace the handle generators of each 2-strand handle of a QuiverDGA (named 'C{p}_{i}_{j}_{h}', as
        from_plat_diagram names them) by a handle letter: c^0_{ij} -> u_h, every other c^p dropped (Etgu-Lekili,
        arXiv:1703.04515, Section 3.2). The letter keeps the degree of c^0_{ij}. A handle with 3 or more strands keeps
        its generators c^0, c^1 as ordinary generators (Etgu-Lekili, Theorem 12).

        :param classes: optional {generator name: loop class} for the chords and every kept handle generator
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
        handles, letter_of = [], {}
        two_strand = {}
        for h in sorted(handle_gens):
            levels = {p for p, i, g in handle_gens[h]}
            strands = {k for p, i, g in handle_gens[h] for k in HANDLE_NAME.match(g.name).group(2, 3)}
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
            terms = defaultdict(int)
            for coeff, word in dga.differential[c]:
                if any(x not in index for x in word):
                    raise InvalidDGA(f"d({dga.generators[c].name}) uses a 2-strand handle generator other than "
                                     "c^0")
                terms[tuple(index[x] for x in word)] += coeff
            diff.append(tuple((v, w) for w, v in sorted(terms.items(), key=lambda t: (len(t[0]), t[0])) if v))
        letter_classes = None
        if classes is not None:
            letter_classes = [tuple(classes[dga.generators[c].name]) for c in chords]
            for u in handles:
                cl = tuple(classes[u.source])
                letter_classes += [cl, tuple(-x for x in cl)]
            letter_classes = tuple(letter_classes)
        out = cls(tuple(dga.generators[c] for c in chords), tuple(diff), tuple(handles), dga.n_components,
                  letter_classes)
        out.validate()
        return out

    @classmethod
    def from_plat_diagram(cls, pd, t_value=-1, split_classes=True):
        """The Laurent DGA of a plat with 1-handles, with loop classes when split_classes (see loop_classes)."""
        dga = QuiverDGA.from_plat_diagram(pd, t_value=t_value, handle_levels=1)
        return cls.from_quiver_dga(dga, loop_classes(pd, dga) if split_classes else None)


def loop_classes(pd, dga):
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
    for g, chord in zip(dga.generators, chords):
        out[g.name] = tuple(a - b for a, b in zip(phi[id(chord.top_line_segment)], phi[id(chord.bottom_line_segment)]))
    for g in dga.generators:
        m = HANDLE_NAME.match(g.name)
        if m:
            i, j = int(m.group(2)), int(m.group(3))
            top, bottom = (pd.get_line_segment_by_left_xy(x=0, y=y) for y in (i, j))
            out[g.name] = tuple(a - b for a, b in zip(phi[id(top)], phi[id(bottom)]))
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


def cancel_units(ldga):
    """Cancel pairs (a, b) with d a = lam * p b q + v, lam = +-1, p and q words in handle letters, until none is left.

    The conditions are those of cancel.py: v contains neither a nor b, and d b does not contain a. Since p and q are
    invertible, b' = lam p b q + v is an invertible change of variables with d a = b', and the pair (a, b') is removed
    by the algebra map a -> 0, b -> -lam p^-1 v q^-1, a quasi-isomorphism. Candidates a are scanned heaviest first
    (least weights, recomputed after each pair), then by name.

    :return: (cancelled LaurentDGA, tuple of UnitPair)
    """
    n = ldga.n_chords
    alive = list(range(n))
    diff = {c: list(ldga.differential[c]) for c in range(n)}
    pairs = []
    while True:
        found = _find_unit_pair(ldga, alive, diff)
        if found is None:
            break
        a, b, lam, p, q, rest = found
        p_inv, q_inv = ldga.invert_word(p), ldga.invert_word(q)
        replacement = [(-lam * coeff, ldga.reduce(p_inv + w + q_inv)) for coeff, w in rest]
        pairs.append(UnitPair(a=ldga.name(a), b=ldga.name(b), sign=lam, left=ldga.show(p), right=ldga.show(q),
                              substitution=tuple((coeff, tuple(ldga.name(x) for x in w)) for coeff, w in replacement)))
        alive = [x for x in alive if x not in (a, b)]
        del diff[a], diff[b]
        for x in alive:
            diff[x] = _substitute(ldga, diff[x], a, b, replacement)
    return _lighten(_rebuild(ldga, alive, diff)), tuple(pairs)


def _lighten(ldga):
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


def _conjugated(ldga, c, p, q):
    """The DGA with chord c replaced by c' = p c q, or None when p c q is not composable."""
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
            terms = [(v, ldga.reduce(p + w + q)) for v, w in terms]
        replaced = defaultdict(int)
        for v, w in terms:
            word = []
            for letter in w:
                word += list(p_inv) + [c] + list(q_inv) if letter == c else [letter]
            replaced[ldga.reduce(word)] += v
        diff[x] = [(v, w) for w, v in replaced.items() if v]
    gens = list(ldga.generators)
    gens[c] = Generator(name=g.name, degree=ldga.word_degree(p) + g.degree + ldga.word_degree(q), top=top,
                        bottom=bottom)
    classes = ldga.classes
    if classes is not None:
        classes = list(classes)
        classes[c] = ldga.word_class(p + (c,) + q)
        classes = tuple(classes)
    moved = LaurentDGA(tuple(gens), ldga.differential, ldga.handles, ldga.n_components, classes)
    out = _rebuild(moved, list(range(ldga.n_chords)), diff, validate=False)
    if any(_has_constant_problem(out, x) for x in range(out.n_chords)):
        return None
    out.validate()
    return out


def _has_constant_problem(ldga, c):
    """A constant term on a chord that is no longer a loop (cannot happen for a valid change, checked anyway)."""
    g = ldga.generators[c]
    return any(not w and g.top != g.bottom for _, w in ldga.differential[c])


def _find_unit_pair(ldga, alive, diff):
    sub = _rebuild(ldga, alive, diff, validate=False)
    weights = sub.least_weights()
    order = sorted(range(len(alive)), key=lambda k: (-weights[k], sub.generators[k].name))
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
            return a, b, coeff, word[:pos], word[pos + 1:], rest
    return None


def _substitute(ldga, terms, a, b, replacement):
    """Apply a -> 0 and b -> replacement to a list of (coefficient, word), reducing the words."""
    out = defaultdict(int)
    for coeff, word in terms:
        if a in word:
            continue
        partial = [(coeff, ())]
        for letter in word:
            if letter == b:
                partial = [(c1 * c2, w1 + w2) for c1, w1 in partial for c2, w2 in replacement]
            else:
                partial = [(c1, w1 + (letter,)) for c1, w1 in partial]
        for c1, w1 in partial:
            out[ldga.reduce(w1)] += c1
    return [(c, w) for w, c in out.items() if c]


def _rebuild(ldga, alive, diff, validate=True):
    """The LaurentDGA on the chords in `alive` (original indices), with handle letters renumbered after them."""
    n_old, n_new = ldga.n_chords, len(alive)
    index = {c: k for k, c in enumerate(alive)}
    index.update({n_old + k: n_new + k for k in range(2 * len(ldga.handles))})
    terms = []
    for c in alive:
        collected = defaultdict(int)
        for coeff, w in diff[c]:
            collected[tuple(index[x] for x in w)] += coeff
        terms.append(tuple((v, w) for w, v in sorted(collected.items(), key=lambda t: (len(t[0]), t[0])) if v))
    classes = None
    if ldga.classes is not None:
        classes = tuple(ldga.classes[c] for c in alive) + ldga.classes[n_old:]
    out = LaurentDGA(tuple(ldga.generators[c] for c in alive), tuple(terms), ldga.handles, ldga.n_components, classes)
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
    """

    def __init__(self, ldga, loop_class=None, weights=None, include_tau=True):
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
        self.include_tau = include_tau and (loop_class is None or not any(loop_class))
        self._words = {}
        self._basis = {}
        self._boundary = {}

    def weight(self, element):
        return 0 if element[0] == 't' else sum(self.weights[c] for c in element[1])

    def degree(self, element):
        if element[0] == 't':
            return 0
        return self.ldga.word_degree(element[1]) + (1 if element[0] == 'h' else 0)

    def _in_class(self, word):
        return self.loop_class is None or self.ldga.word_class(word) == self.loop_class

    def _search(self, max_weight, low, high):
        """Reduced composable words (the empty one excluded) of weight <= max_weight and degree in [low, high], as a
        list of (word, degree, weight), extending one letter at a time with degree-reach pruning."""
        key = (max_weight, low, high)
        if key in self._words:
            return self._words[key]
        L = self.ldga
        n = L.n_letters
        weights, degrees = self.weights, [L.degree(c) for c in range(n)]
        letters = [(weights[c], degrees[c]) for c in range(n) if weights[c] <= max_weight]
        rise, fall = [0] * (max_weight + 1), [0] * (max_weight + 1)
        for r in range(1, max_weight + 1):
            rise[r] = max([rise[r - 1]] + [d + rise[r - w] for w, d in letters if w <= r])
            fall[r] = max([fall[r - 1]] + [-d + fall[r - w] for w, d in letters if w <= r])
        followers = [[b for b in range(n) if L.composable(a, b) and L.inverse(a) != b] for a in range(n)]

        # Class pruning: each letter moves the class by at most `slope` (in the L1 norm) per unit of weight, so a word
        # of weight w can only extend to the target class if its class is within slope * (max_weight - w) of it. The
        # same bound holds for the words after a marked letter, whose target is shifted by the marker's class.
        target = self.loop_class
        if target is not None:
            classes = [L.letter_class(c) for c in range(n)]
            slope_num, slope_den = max(((sum(map(abs, classes[c])), weights[c]) for c in range(n)),
                                       key=lambda t: t[0] / t[1], default=(0, 1))

        def reachable(weight, degree, cls):
            r = max_weight - weight
            if not (degree + rise[r] >= low and degree - fall[r] <= high):
                return False
            return target is None or sum(abs(a - b) for a, b in zip(target, cls)) * slope_den <= slope_num * r

        zero = tuple(0 for _ in L.handles)
        add = (lambda cls, c: tuple(a + b for a, b in zip(cls, classes[c]))) if target is not None else \
            (lambda cls, c: zero)
        out = []
        stack = []
        for c in range(n):
            cls = add(zero, c)
            if weights[c] <= max_weight and reachable(weights[c], degrees[c], cls):
                stack.append(((c,), weights[c], degrees[c], cls))
        while stack:
            word, weight, degree, cls = stack.pop()
            if low <= degree <= high:
                out.append((word, degree, weight))
            for c in followers[word[-1]]:
                w, d, k = weight + weights[c], degree + degrees[c], add(cls, c)
                if w <= max_weight and reachable(w, d, k):
                    stack.append((word + (c,), w, d, k))
        self._words[key] = out
        return out

    def basis(self, degree, max_weight):
        key = (degree, max_weight)
        if key in self._basis:
            return self._basis[key]
        L = self.ldga
        out = []
        if degree == 0 and self.include_tau:
            out += [(0, ('t', i)) for i in range(L.n_components)]
        markers = [c for c in range(L.n_letters) if not L.is_inverse_letter(c)]
        top_degree = max([L.degree(m) for m in markers] + [0])
        low_degree = min([L.degree(m) for m in markers] + [0])
        words = self._search(max_weight, degree - 1 - top_degree, max(degree, degree - 1 - low_degree))
        for word, d, w in words:
            if d == degree and L.composable(word[-1], word[0]) and self._in_class(word):
                out.append((w, ('c', word)))
        for m in markers:
            wm, dm = self.weights[m], L.degree(m)
            top, bottom = L.ends(m)
            if top == bottom and dm + 1 == degree and wm <= max_weight and self._in_class((m,)):
                out.append((wm, ('h', (m,))))
        for word, d, w in words:
            for m in markers:
                if d + L.degree(m) + 1 != degree or w + self.weights[m] > max_weight:
                    continue
                if not (L.composable(m, word[0]) and L.composable(word[-1], m)):
                    continue
                full = (m,) + word
                if self._in_class(full):
                    out.append((w + self.weights[m], ('h', full)))
        self._basis[key] = tuple(e for _, e in sorted(out))
        return self._basis[key]

    def _check(self, word, top):
        """The basis element of a closed product word (already reduced): the empty word is the empty loop."""
        return ('c', word) if word else (('t', top) if self.include_tau else None)

    def boundary(self, element):
        if element in self._boundary:
            return self._boundary[element]
        L = self.ldga
        out = defaultdict(int)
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
            s = _sign(L.degree(m) * L.word_degree(u))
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
                            v = L.inverse(letter)
                            sign = lam * _sign((L.word_degree(before) + L.degree(letter)) * rest)
                            out[('h', (v,) + L.reduce((letter,) + after + u + before + (letter,)))] += sign
                        else:
                            sign = lam * _sign(L.word_degree(before) * (L.degree(letter) + rest))
                            out[('h', (letter,) + L.reduce(after + u + before))] -= sign
            # m stays marked in front of d(u)
            if u:
                sign = _sign(L.degree(m) + 1)
                for w, v in L.apply_differential(u).items():
                    out[('h', (m,) + w)] += sign * v
        self._boundary[element] = {e: v for e, v in out.items() if v}
        return self._boundary[element]

    def show(self, element):
        if element[0] == 't':
            return f"t{element[1]}"
        names = [self.ldga.name(c) for c in element[1]]
        if element[0] == 'h':
            names[0] = ('d' if not self.ldga.is_chord(element[1][0]) else '^') + names[0]
        return ' '.join(names)
