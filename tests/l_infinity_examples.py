"""Pointed links given as data, random elements, and second computations, shared by the tests of the L-infinity
operations. All numbers are from Ng, arXiv:2311.14614v2."""
import random
from fractions import Fraction
from itertools import combinations

from legendrian_links.algebra.l_infinity import (
    BasePoint,
    ChordEnd,
    Letter,
    LInfinityAlgebra,
    PointedLinkData,
    linear_combination,
    parse_word,
)
from legendrian_links.plat_diagram import PlatDiagram

HOPF_COMPONENTS = ("b_1 a_1^+ b_2 a_2^- a_3^- a_3^+", "b_3 a_2^+ a_4^+ a_4^- a_1^-")
HOPF_WORDS = ("p_3", "t_1 t_2 p_3", "t_1 q_1 t_3 q_2 p_3", "p_4", "t_3^-1 p_4", "q_2 t_2^-1 q_1 p_4",
              "t_2 p_2 t_3^-1 p_1")


def component(text):
    """A cyclic list written as in "b_1 a_1^+ a_2^-"."""
    return tuple(BasePoint(int(mark[2:])) if mark[0] == 'b' else ChordEnd(int(mark[2:-2]), mark[-1] == '+')
                 for mark in text.split())


def link_data(components, chord_degrees, base_point_degrees, signed_words):
    return PointedLinkData(tuple(component(c) for c in components), tuple(chord_degrees), tuple(base_point_degrees),
                           tuple((sign, parse_word(word)) for sign, word in signed_words))


def hopf_data():
    """Ng's Hopf link (Figure 3), with the gradings of Example 2.6 and the h of Example 2.16."""
    return link_data(HOPF_COMPONENTS, (-2, 0, 1, 1), (2, -2, 0), [(1, word) for word in HOPF_WORDS])


def hopf():
    return LInfinityAlgebra(hopf_data())


def algebra_with_l3():
    """An algebra with a nonzero l_3. This is algebraic test data, not a link diagram. From the Hopf link's h and
    g = q_1 q_3 q_4 p_1 p_3 (|g| = -1, V(g) = 0) take H_0 = h, H_1 = {h, g} - delta(g), H_{m+1} = {H_m, g}/(m + 1), so
    that H_3 = 0, and h' = H_0 + H_1 + H_2. The proof that the l_k satisfy the relations (Section 4) only uses
    |h'| = -2, V(h') = 0, a letter p in every term and the master equation."""
    algebra = hopf()
    g = algebra.element("q_1 q_3 q_4 p_1 p_3")
    h_1 = linear_combination([(1, algebra.bracket(algebra.hamiltonian, g)), (-1, algebra.delta(g))])
    h_2 = linear_combination([(Fraction(1, 2), algebra.bracket(h_1, g))])
    assert algebra.bracket(h_2, g) == {}
    return algebra.with_hamiltonian(linear_combination([(1, algebra.hamiltonian), (1, h_1), (1, h_2)]))


def torus_link_part(n):
    """The part of the (2, 2n) torus link that the proof of Proposition 3.11 uses, with N = 2n + 2 chords."""
    top = 2 * n + 2
    signs = {1: '-+', 2: '+-'}
    components = [' '.join([f"b_{i}"] + [f"a_{j}^{signs[i][(j - 1) % 2]}" for j in range(1, top + 1)]) for i in (1, 2)]
    words = [(-1, f"p_{j} p_{j + 1}") for j in range(1, top)] + [(-1, f"t_2^-1 p_{top} t_1 p_1")]
    return LInfinityAlgebra(link_data(components, [0] * top, (0, 0), words))


def random_plats(count, seed, strands=(4, 6), max_crossings=8, max_disks=80):
    """Plats in R^3 with random crossings and orientations; rotation numbers need not be 0."""
    rng = random.Random(seed)
    output = []
    while len(output) < count:
        n_strands = rng.choice(strands)
        crossings = [rng.randrange(n_strands - 1) for _ in range(rng.randint(2, max_crossings))]
        flips = [rng.random() < 0.5 for _ in range(n_strands // 2)]
        pd = PlatDiagram(n_strands, crossings, orientation_flips=flips)
        if len(pd.disks) <= max_disks:
            output.append(pd)
    return output


def difference(x, y):
    return linear_combination([(1, x), (-1, y)])


def chord_and_base_point_letters(algebra, kinds='qt'):
    """The letters q_j, t_i (and p_j if 'p' is in kinds), without inverses."""
    counts = {'q': algebra.n_chords, 'p': algebra.n_chords, 't': algebra.n_base_points}
    return [Letter(kind, i) for kind in kinds for i in range(1, counts[kind] + 1)]


def random_monomial(algebra, rng, kinds='qt', max_length=3):
    """A random nonzero product of 1 to max_length letters; a t_i can be inverted."""
    letters = chord_and_base_point_letters(algebra, kinds)
    letters += [letter._replace(exponent=-1) for letter in letters if letter.kind == 't']
    while True:
        x = algebra.word([rng.choice(letters) for _ in range(rng.randint(1, max_length))])
        if x:
            return x


def minus_one_to(exponent):
    return -1 if exponent % 2 else 1


def chi(permutation, degrees):
    """The alternating Koszul sign of the reordering x_{permutation[0]}, x_{permutation[1]}, ...: a swap of neighbors
    x, y gives -(-1)^{|x||y|}."""
    order, sign = list(permutation), 1
    for end in range(len(order) - 1, 0, -1):
        for i in range(end):
            if order[i] > order[i + 1]:
                sign *= -minus_one_to(degrees[order[i]] * degrees[order[i + 1]])
                order[i], order[i + 1] = order[i + 1], order[i]
    return sign


def l_infinity_relation(algebra, xs):
    """The left side of the L-infinity relation for the inputs xs (Definition 3.1), and the set of the pairs
    (k - i + 1, i) for which some l_{k-i+1}(l_i(...), ...) in it is not 0."""
    k = len(xs)
    degrees = [algebra.degree(x) for x in xs]
    terms, nonzero = [], set()
    for i in range(1, k + 1):
        for first in combinations(range(k), i):
            rest = tuple(j for j in range(k) if j not in first)
            inner = algebra.l(*(xs[j] for j in first))
            outer = algebra.l(inner, *(xs[j] for j in rest))
            terms.append((minus_one_to(i * (k - i)) * chi(first + rest, degrees), outer))
            if outer:
                nonzero.add((k - i + 1, i))
    return linear_combination(terms), nonzero


def string_part_from_arcs(algebra, x_1, x_2):
    """The string part of l_2 on two different letters q_j or t_i by Proposition 3.8: 1/2 (sum of n) x_1 x_2 over the
    arcs of the link that join an end of x_1 to an end of x_2 with no base point inside."""
    def letter_of(mark):
        return Letter('t', mark.number) if isinstance(mark, BasePoint) else Letter('q', mark.chord)

    def sign_of(mark):
        return 1 if mark.upper else -1

    total = 0
    for marks in algebra.data.components:
        for i, start in enumerate(marks):
            for end in marks[i + 1:] + marks[:i]:   # the arc from start to end along the orientation
                for sigma, first, second in ((1, start, end), (-1, end, start)):
                    if (letter_of(first), letter_of(second)) != (x_1, x_2):
                        continue
                    if x_1.kind == x_2.kind == 'q':
                        total -= sign_of(first) * sign_of(second) * sigma
                    elif x_1.kind == 'q':
                        total -= sign_of(first)
                    elif x_2.kind == 'q':
                        total += sign_of(second)
                    else:
                        total += sigma
                if isinstance(end, BasePoint):
                    break
    return linear_combination([(Fraction(total, 2), algebra.word([x_1, x_2]))])


def move_base_point(algebra, number):
    """Move b_i, i = number, forward through the chord end after it (Lemma 5.5 and Proposition 5.6). Returns the algebra
    of the new link and the map f to it, or None if the next mark is a base point.

    The new words come from the old ones by writing the new t letter on the side where the word passes the chord end:
    before q_j and after p_j for a_j^+, after q_j and before p_j for a_j^-. PointedLinkData checks that they are
    composable. An algebra made with with_hamiltonian gets the image of its Hamiltonian under f."""
    data = algebra.data
    components = [list(marks) for marks in data.components]
    marks = next(marks for marks in components if BasePoint(number) in marks)
    here = marks.index(BasePoint(number))
    after = (here + 1) % len(marks)
    end = marks[after]
    if isinstance(end, BasePoint):
        return None
    marks[here], marks[after] = end, marks[here]
    j, t, t_inverse = end.chord, Letter('t', number), Letter('t', number, -1)
    if end.upper:
        images = {Letter('q', j): (t_inverse, Letter('q', j)), Letter('p', j): (Letter('p', j), t)}
    else:
        images = {Letter('q', j): (Letter('q', j), t), Letter('p', j): (t_inverse, Letter('p', j))}
    degrees = list(data.chord_degrees)
    degrees[j - 1] += (1 if end.upper else -1) * data.base_point_degrees[number - 1]
    words = tuple((sign, tuple(new for letter in word for new in images.get(letter, (letter,))))
                  for sign, word in data.hamiltonian)
    new_algebra = LInfinityAlgebra(PointedLinkData(tuple(map(tuple, components)), tuple(degrees),
                                                   data.base_point_degrees, words))

    def f(x):
        """f on an element, letter by letter."""
        terms = []
        for monomial, coefficient in x.items():
            image = {(): 1}
            for code, exponent in monomial:
                letter = algebra._letters[code]
                factor = (new_algebra.word(images[letter]) if letter in images
                          else new_algebra.letter(letter._replace(exponent=minus_one_to(exponent < 0))))
                for _ in range(abs(exponent)):
                    image = new_algebra.multiply(image, factor)
            terms.append((coefficient, image))
        return linear_combination(terms)

    if algebra.hamiltonian != LInfinityAlgebra(data).hamiltonian:
        new_algebra = new_algebra.with_hamiltonian(f(algebra.hamiltonian))
    return new_algebra, f
