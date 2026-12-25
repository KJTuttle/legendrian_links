"""The 'laurent' handle model (surgery/laurent.py): 2-strand 1-handles as invertible letters, and cancelling
against units."""
import logging
import unittest
from collections import defaultdict

import pytest

import legendrian_links as ll
from legendrian_links.surgery import (
    HandleLetter,
    HochschildComplex,
    LaurentDGA,
    LaurentHochschildComplex,
    QuiverDGA,
    cancel_units,
    compute_symplectic_homology,
)
from legendrian_links.surgery.laurent import HANDLE_NAME
from legendrian_links.surgery.quiver_dga import Generator, InvalidDGA
from legendrian_links.surgery.sparse_rank import FilteredRanks
from surgery_examples import HOPF, TREFOIL, UNKNOT

logging.getLogger('legendrian_links').setLevel(logging.WARNING)

# Etgu-Lekili (arXiv:1703.04515) Fig. 9, as a plat through two 2-strand handles: X = T*T^2
T_STAR_T2 = [3, 4, 2, 3, 1, 2, 0, 1, 1, 3, 2, 4, 3, 5, 4, 6, 5, 1, 3, 4, 1, 0, 2, 1, 3, 2, 4, 3, 0, 2, 1]


def t_star_t2():
    return ll.PlatDiagram(n_strands=8, front_crossings=T_STAR_T2, num_strands_per_handle=[2, 2], lazy_lch=True)


def circle():
    """One handle letter u and no chords: B = k[u, u^-1], whose HH is H_*(L S^1): 1, 1 in degrees 0, 1 in every
    loop class."""
    return LaurentDGA((), (), (HandleLetter('u0', 0, 0, 'C0_0_1_0'),), 1, ((1,), (-1,)))


def ranks(cx, degrees, a, b):
    fr = FilteredRanks(cx, certify_below=0)
    return {j: fr.persistence(j, a, b).value for j in degrees}


class TestLaurentDGA(unittest.TestCase):

    def test_words_reduce(self):
        L = circle()
        u, v = 0, 1
        self.assertEqual(L.reduce((u, v, u, u, v)), (u,))
        self.assertEqual(L.invert_word((u, u)), (v, v))
        self.assertEqual(L.show(()), '1')

    def test_no_handles_matches_hochschild(self):
        """With no handles the Laurent complex is the ordinary small Hochschild complex."""
        for example in (UNKNOT, HOPF, TREFOIL):
            dga = QuiverDGA.from_terms(*example)
            ordinary = FilteredRanks(HochschildComplex(dga), certify_below=0)
            laurent = FilteredRanks(LaurentHochschildComplex(LaurentDGA.from_quiver_dga(dga)), certify_below=0)
            for j in range(5):
                self.assertEqual(laurent.homology(j, 6).value, ordinary.homology(j, 6).value, (example, j))

    def test_circle(self):
        for cls in ((0,), (1,), (-2,)):
            cx = LaurentHochschildComplex(circle(), loop_class=cls)
            for j in range(3):
                self.assertEqual(cx.check_d_squared(j, 6), [])
            self.assertEqual(ranks(cx, range(3), 4, 6), {0: 1, 1: 1, 2: 0}, cls)

    def test_weights_make_a_filtration(self):
        """d c = u0 u1^-1 - u1^-1 u0: marking u1^-1 gives -u1^-1 du1 u1^-1, two letters longer, so c needs weight
        1 + 2 + 2 = 5 for every F_W to be a subcomplex (with weight 3, dim H_2(F_10) of T*T^2 came out negative)."""
        handles = (HandleLetter('u0', 0, 0, 'C0_0_1_0'), HandleLetter('u1', 0, 0, 'C0_2_3_1'))
        L = LaurentDGA((Generator('c', 1, 0, 0),), (((1, (1, 4)), (-1, (4, 1))),), handles, 1)
        L.validate()
        self.assertEqual(L.least_weights()[0], 5)
        cx = LaurentHochschildComplex(L)
        for j in range(4):
            for e in cx.basis(j, 10):
                self.assertTrue(all(cx.weight(t) <= cx.weight(e) for t in cx.boundary(e)), cx.show(e))

    def test_unit_cancellation(self):
        """d a = u b q + 1 with q = u: b is replaced by -u^-1 u^-1, and nothing is left."""
        gens = (Generator('a', 1, 0, 0), Generator('b', 0, 0, 0))
        L = LaurentDGA(gens, ((), ()), (HandleLetter('u0', 0, 0, 'C0_0_1_0'),), 1)
        L = LaurentDGA(gens, (((1, ()), (1, (2, 1, 2))), ()), L.handles, 1)
        L.validate()
        reduced, pairs = cancel_units(L)
        self.assertEqual(reduced.n_chords, 0)
        self.assertEqual((pairs[0].a, pairs[0].b, pairs[0].left, pairs[0].right), ('a', 'b', 'u0', 'u0'))
        self.assertEqual(pairs[0].substitution, ((-1, ('u0^-1', 'u0^-1')),))


class TestTStarT2(unittest.TestCase):

    @classmethod
    def setUpClass(cls):
        cls.ldga = LaurentDGA.from_plat_diagram(t_star_t2())
        cls.reduced, cls.pairs = cancel_units(cls.ldga)

    def test_conversion(self):
        self.assertEqual(len(self.ldga.handles), 2)
        self.assertEqual(self.ldga.n_chords, 35)
        self.assertEqual({u.source for u in self.ldga.handles}, {'C0_0_1_0', 'C0_2_3_1'})

    def test_reduces_to_the_commutator(self):
        """Everything cancels but one degree-1 chord whose differential is a commutator of the two handle letters."""
        R = self.reduced
        self.assertEqual(len(self.pairs), 17)
        self.assertEqual(R.n_chords, 1)
        self.assertEqual(R.generators[0].degree, 1)
        terms = R.differential[0]
        self.assertEqual(sorted(v for v, _ in terms), [-1, 1])
        a, b = (w for _, w in terms)
        self.assertEqual((len(a), len(b)), (2, 2))
        self.assertEqual(a, b[::-1])
        self.assertEqual(R.least_weights()[0], 3)

    def test_d_squared(self):
        for L, cap in ((self.ldga, 5), (self.reduced, 8)):
            for cls in ((0, 0), (1, 0), (0, -1)):
                cx = LaurentHochschildComplex(L, loop_class=cls)
                for j in range(4):
                    self.assertEqual(cx.check_d_squared(j, cap), [], (cls, j))

    @pytest.mark.slow
    def test_symplectic_homology(self):
        """SH of T*T^2 is H_*(L T^2): 1, 2, 1 in degrees 0, 1, 2 in every loop class."""
        for cls in ((0, 0), (1, 0), (0, 1), (1, -1)):
            result = compute_symplectic_homology(t_star_t2(), range(4), 10, window=4, handle_model='laurent',
                                                 loop_class=cls, certify_below=0)
            self.assertEqual(result.h, {0: 1, 1: 2, 2: 1, 3: 0}, cls)
            self.assertEqual(result.handle_model, 'laurent')


def graded_plat(front_crossings, n_strands=4):
    """A plat through one 2-strand handle whose c^0_12 has degree -1."""
    return ll.PlatDiagram(n_strands=n_strands, front_crossings=front_crossings, num_strands_per_handle=[2],
                          lazy_lch=True)


def handle_map(dga, ldga):
    """The DGA map of Etgu-Lekili (arXiv:1703.04515, Section 3.2) from the Ekholm-Ng DGA with levels p <= 1 to the
    Laurent DGA, as {generator index: ((coefficient, Laurent word), ...)}: chords to themselves, c^0_12 -> u,
    c^1_21 -> (-1)^|c^0_12| u^-1, every other c^1 -> 0."""
    image, chord = {}, 0
    by_source = {u.source: ldga.n_chords + 2 * k for k, u in enumerate(ldga.handles)}
    for i, g in enumerate(dga.generators):
        m = HANDLE_NAME.match(g.name)
        if not m:
            image[i] = ((1, (chord,)),)
            chord += 1
            continue
        p, a, b, h = m.groups()
        source = f'C0_{min(a, b)}_{max(a, b)}_{h}'
        if p == '0':
            image[i] = ((1, (by_source[source],)),)
        elif p == '1' and a > b:
            image[i] = ((-1 if ldga.degree(by_source[source]) % 2 else 1, (by_source[source] + 1,)),)
        else:
            image[i] = ()
    return image


def apply_map(ldga, image, terms):
    out = {}
    for coeff, word in terms:
        partial = [(coeff, ())]
        for x in word:
            partial = [(c1 * c2, w1 + w2) for c1, w1 in partial for c2, w2 in image[x]]
        for c, w in partial:
            w = ldga.reduce(w)
            out[w] = out.get(w, 0) + c
    return {w: c for w, c in out.items() if c}


class TestGradedHandles(unittest.TestCase):
    """2-strand handles whose c^0_12 has nonzero degree (Etgu-Lekili's K_2 allows any Maslov potentials)."""

    def test_letters_keep_the_degree(self):
        L = LaurentDGA.from_plat_diagram(graded_plat([1, 1, 1, 0]), split_classes=False)
        self.assertEqual(L.handles[0].degree, -1)
        u = L.n_chords
        self.assertEqual((L.degree(u), L.degree(u + 1)), (-1, 1))

    def test_chain_map(self):
        """c^0_12 -> u, c^1_21 -> (-1)^|u| u^-1, other c^1 -> 0 commutes with d, for degrees 0 and -1, one or two
        components through the handle."""
        for pd in (t_star_t2(), graded_plat([1, 1, 1, 0]), graded_plat([]), graded_plat([0, 1, 2, 2])):
            dga = QuiverDGA.from_plat_diagram(pd, handle_levels=1)
            L = LaurentDGA.from_quiver_dga(dga)
            image = handle_map(dga, L)
            for i, g in enumerate(dga.generators):
                left = apply_map(L, image, dga.differential[i])
                right = {}
                for coeff, word in image[i]:
                    for w, v in L.apply_differential(word).items():
                        right[w] = right.get(w, 0) + coeff * v
                self.assertEqual(left, {w: v for w, v in right.items() if v}, g.name)

    def test_d_squared(self):
        for front in ([1, 1, 1, 0], [], [0, 1, 2, 2], [1]):
            L = LaurentDGA.from_plat_diagram(graded_plat(front), split_classes=False)
            for D in (L, cancel_units(L)[0]):
                cx = LaurentHochschildComplex(D)
                for j in range(-2, 5):
                    self.assertEqual(cx.check_d_squared(j, 7), [], (front, j))

    def test_odd_letter(self):
        """front_crossings [1]: after cancelling, one chord a of degree 0 is left beside u of degree -1, and lightening
        replaces it by x = u^-1 a of degree 1, a loop. B is Morita equivalent to the free algebra on the odd letter
        x, whose HH (the empty loop, then x^n and x^(n-1) dx for odd n) has rank 1 in every degree >= 0. The
        etgu-lekili model only reaches degree 3 at cap 12."""
        L = LaurentDGA.from_plat_diagram(graded_plat([1]), split_classes=False)
        R, _ = cancel_units(L)
        self.assertEqual([g.degree for g in R.generators], [1])
        self.assertEqual(R.generators[0].top, R.generators[0].bottom)
        result = compute_symplectic_homology(graded_plat([1]), range(-1, 7), 14, window=6, handle_model='laurent',
                                             certify_below=0)
        self.assertEqual(result.h, {-1: 0, 0: 1, 1: 1, 2: 1, 3: 1, 4: 1, 5: 1, 6: 1})

    def test_matches_etgu_lekili(self):
        """Two unknots joined through the handle: both models give 2 in degrees 0, 1, 2."""
        for model in ('laurent', 'etgu-lekili'):
            result = compute_symplectic_homology(graded_plat([]), range(-1, 3), 8, window=3, handle_model=model,
                                                 certify_below=0)
            self.assertEqual(result.h, {-1: 0, 0: 2, 1: 2, 2: 2}, model)

    def test_substitution_signs(self):
        """Clearing c^0 from the differential of a chord takes a sign from the word before it. Without that sign,
        d^2 != 0 on the last chord of this knot."""
        ranks = {}
        for model in ('laurent', 'etgu-lekili'):
            pd = ll.PlatDiagram(n_strands=4, front_crossings=[1, 1, 0, 0, 1, 1], num_strands_per_handle=[2])
            result = compute_symplectic_homology(pd, range(3), 6, window=4, handle_model=model)
            self.assertTrue(all(result.h_stable.values()))
            ranks[model] = result.h
        self.assertEqual(ranks['laurent'], ranks['etgu-lekili'])

    def test_marked_inverse_letter(self):
        """d^2 = 0 on the Hochschild complex with d(c) = u^-1, for u of degree 1, -1, 3 and 2: the terms that mark
        u^-1 carry the sign of its degree."""
        for degree in (1, -1, 3, 2):
            dga = LaurentDGA((Generator('c', 1 - degree, 0, 0),), (((1, (2,)),),),
                             (HandleLetter('u0', 0, 0, 'C0_0_1_0', degree),), 1)
            dga.validate()
            complex_ = LaurentHochschildComplex(dga)
            n_checked = 0
            for k in range(-4, 5):
                for element in complex_.basis(k, 7):
                    total = defaultdict(int)
                    for x, v in complex_.boundary(element).items():
                        for y, w in complex_.boundary(x).items():
                            total[y] += v * w
                    self.assertFalse(any(total.values()), (degree, element))
                    n_checked += 1
            self.assertGreater(n_checked, 0)


def handle_plat(n_strands, front_crossings, strands_per_handle):
    return ll.PlatDiagram(n_strands=n_strands, front_crossings=front_crossings,
                          num_one_handle=len(strands_per_handle), num_strands_per_handle=strands_per_handle,
                          lazy_lch=True)


class TestHandlesWithMoreStrands(unittest.TestCase):
    """Handles with 3 or more strands keep their Etgu-Lekili generators c^0, c^1 (no letter model: K_n is not
    formal)."""

    def test_mixed_handles(self):
        """A 3-strand and a 2-strand handle: one letter, and the 3-strand handle's 12 generators kept."""
        pd = handle_plat(7, [], [3, 2])
        ldga = LaurentDGA.from_plat_diagram(pd, split_classes=False)
        self.assertEqual(len(ldga.handles), 1)
        kept = [g.name for g in ldga.generators if HANDLE_NAME.match(g.name)]
        self.assertEqual(len(kept), 12)
        self.assertTrue(all(HANDLE_NAME.match(name).group(4) == '0' for name in kept))

    def test_matches_etgu_lekili(self):
        result = {model: compute_symplectic_homology(handle_plat(7, [], [3, 2]), range(-1, 2), 6, window=2,
                                                     handle_model=model, certify_below=0).h
                  for model in ('laurent', 'etgu-lekili')}
        self.assertEqual(result['laurent'], {-1: 0, 0: 4, 1: 4})
        self.assertEqual(result['laurent'], result['etgu-lekili'])

    def test_pairs_that_leave_no_weights(self):
        """cancel_units leaves a pair in place when the DGA without it has no action weights."""
        ranks = compute_symplectic_homology(ll.PlatDiagram(5, [0, 0, 1], num_strands_per_handle=[3]), range(3), 4,
                                            window=2, handle_model='laurent', certificate_weight=0)
        self.assertEqual(ranks.cancelled, (('{6}', 'C0_0_2_0'), ('{3}', 'C0_1_2_0'), ('{1}', 'C0_0_1_0')))

    def test_settles_earlier(self):
        """One 3-strand handle: the recomputed weights give 1, 1 in degrees 0, 1 at cap 7, where 'etgu-lekili' still
        shows 2 in degree 0 (stable over a window of 3) and needs cap 12, window 6, to get there. All this is
        without removing the two components that have certificates, which settles it at once."""
        pd = handle_plat(5, [0], [3])
        laurent = compute_symplectic_homology(pd, range(-1, 2), 7, window=3, handle_model='laurent', certify_below=0,
                                              certificate_weight=0)
        self.assertEqual(laurent.h, {-1: 0, 0: 1, 1: 1})
        short = compute_symplectic_homology(pd, range(-1, 2), 7, window=3, handle_model='etgu-lekili',
                                            simplify=True, certify_below=0, certificate_weight=0)
        self.assertEqual(short.h[0], 2)
        long = compute_symplectic_homology(pd, range(-1, 2), 12, window=6, handle_model='etgu-lekili',
                                           simplify=True, certify_below=0, certificate_weight=0)
        self.assertEqual(long.h, laurent.h)
        removed = compute_symplectic_homology(pd, range(-1, 2), 7, window=3, handle_model='etgu-lekili')
        self.assertEqual((len(removed.removed), removed.h), (2, laurent.h))


T_STAR_T2_FRONT = [3, 4, 2, 3, 1, 2, 0, 1, 1, 3, 2, 4, 3, 5, 4, 6, 5, 1, 3, 4, 1, 0, 2, 1, 3, 2, 4, 3, 0, 2, 1]


def _bubble(order, target):
    """Front crossings (one per pair of strands) taking the strand order `order` to `target`."""
    order, word, pos = list(order), [], {s: i for i, s in enumerate(target)}
    for _ in order:
        for j in range(len(order) - 1):
            if pos[order[j]] > pos[order[j + 1]]:
                order[j], order[j + 1] = order[j + 1], order[j]
                word.append(j)
    return word


def surface_plat(genus):
    """The 2-handle of T*Sigma_g as Etgu-Lekili build it (arXiv:1703.04515, Section 4.1, Fig. 10): the Legendrian
    connected sum of g copies of the T*T^2 knot of their Fig. 9, stacked, through 2g handles. The handle strands sit at
    the top of a plat, so each copy's cusps are moved past the next copies' handle strands (Legendrian Reidemeister II
    moves, one crossing per pair of strands), and one crossing next to the left cusps joins neighbouring copies."""
    handle = [('h', c, k) for c in range(genus) for k in range(4)]
    plat = [('p', c, k) for c in range(genus) for k in range(4)]
    blocks = [x for c in range(genus) for x in handle[4 * c:4 * c + 4] + plat[4 * c:4 * c + 4]]
    joins = [4 * genus + 4 * c + 3 for c in range(genus - 1)]
    word = _bubble(handle + plat, blocks)
    for c in range(genus):
        word += [x + 8 * c for x in T_STAR_T2_FRONT]
    word += _bubble(blocks, handle + plat)
    return ll.PlatDiagram(n_strands=8 * genus, front_crossings=joins + word, num_one_handle=2 * genus,
                          num_strands_per_handle=[2] * (2 * genus), lazy_lch=True)


def _surface_genus(relator, n_generators):
    """The genus of the closed orientable surface glued from the polygon of a quadratic relator (one vertex class
    expected), from its Euler characteristic V - E + F with E = n_generators and F = 1."""
    n, parent, ends = len(relator), list(range(len(relator))), defaultdict(list)

    def find(x):
        while parent[x] != x:
            x = parent[x]
        return x
    for i, (letter, exponent) in enumerate(relator):
        ends[letter].append((i, (i + 1) % n) if exponent == 1 else ((i + 1) % n, i))
    for (t1, h1), (t2, h2) in ends.values():
        parent[find(t1)] = find(t2)
        parent[find(h1)] = find(h2)
    chi = len({find(i) for i in range(n)}) - n_generators + 1
    return (2 - chi) // 2


class TestSurfaces(unittest.TestCase):
    """T*Sigma_g: the plat reduces to Etgu-Lekili's Lemma 18 DGA, one chord x with d x = A - B where A B^-1 is a
    genus-g surface relator, so HH is HH(K[pi_1 Sigma_g]) = H_*(L Sigma_g)."""

    def test_genus_2_and_3(self):
        for genus in (2, 3):
            pd = surface_plat(genus)
            self.assertEqual(pd.n_components, 1)
            self.assertEqual(pd.rotation_number_with_handles(0), 0)
            chords = sorted(pd.chords, key=lambda c: c.x)
            tb = sum(c.sign for c in chords[:len(pd.front_crossings)]) - 2 * genus
            self.assertEqual(tb, 2 * genus - 1)
            ldga, _ = cancel_units(LaurentDGA.from_plat_diagram(pd))
            self.assertEqual(ldga.n_chords, 1)
            self.assertEqual(ldga.generators[0].degree, 1)
            (c1, a), (c2, b) = ldga.differential[0]
            self.assertEqual(c1, -c2)
            self.assertTrue(all(not ldga.is_chord(x) for x in a + b))

            def letters(word):
                return [(ldga.handle_of(x), -1 if ldga.is_inverse_letter(x) else 1) for x in word]
            relator = letters(a) + [(h, -e) for h, e in reversed(letters(b))]
            self.assertEqual(_surface_genus(relator, 2 * genus), genus)


class TestConjugacyClasses(unittest.TestCase):
    """SH split by free homotopy class of loops, a conjugacy class of pi_1(X) (loop_words, groups.py)."""

    def test_t_star_t2_is_abelian(self):
        """pi_1 of T*T^2 is Z^2, so conjugacy classes are the loop classes and the split is the same."""
        ldga, _ = cancel_units(LaurentDGA.from_plat_diagram(t_star_t2()))
        self.assertEqual(type(ldga.group).__name__, 'FreeAbelianGroup')
        for word, _cls in (('1', (0, 0)), ('u0', None), ('u0 u1', None)):
            by_class = compute_symplectic_homology(t_star_t2(), range(3), 7, window=2, handle_model='laurent',
                                                   conjugacy_class=word, certify_below=0)
            by_h1 = compute_symplectic_homology(t_star_t2(), range(3), 7, window=2, handle_model='laurent',
                                                loop_class=by_class.loop_class, certify_below=0)
            self.assertEqual(by_class.h, by_h1.h, word)
            self.assertEqual(by_class.conjugacy_class, word)

    def test_contractible_class_from_another_word(self):
        """On T*T^2 the commutator of the two letters is contractible, so it gives the ranks of the class '1'."""
        found = [compute_symplectic_homology(t_star_t2(), range(3), 4, window=2, handle_model='laurent',
                                             conjugacy_class=word).h for word in ('1', 'u0 u1 u0^-1 u1^-1')]
        self.assertEqual(found[0], found[1])
        self.assertEqual(found[0][0], 1)

    def test_genus_2_labels(self):
        """The labels of the T*Sigma_2 plat give the surface group, and the differential respects them."""
        ldga, _ = cancel_units(LaurentDGA.from_plat_diagram(surface_plat(2)))
        group = ldga.group
        self.assertEqual(type(group).__name__, 'SmallCancellationGroup')
        (relator,) = group.relators
        self.assertEqual(len(relator), 8)
        self.assertEqual(group.max_piece(), 1)
        for c in range(ldga.n_chords):
            for _, w in ldga.differential[c]:
                self.assertTrue(group.equal(ldga.word_label(w), ldga.labels[c]))

    def test_genus_2_classes(self):
        """H_*(L Sigma_2): the contractible loops give 1, 2g = 4 in degrees 0, 1, and the class of u0 gives 1, 1 (the
        degree-2 class of the contractible loops lies above these caps)."""
        for word, expected in (('1', {0: 1, 1: 4}), ('u0', {0: 1, 1: 1})):
            result = compute_symplectic_homology(surface_plat(2), range(2), 6, window=2, handle_model='laurent',
                                                 conjugacy_class=word, certify_below=0)
            self.assertEqual(result.h, expected, word)
            self.assertTrue(all(result.h_stable.values()), word)

    def test_class_filter_matches_filtering_afterwards(self):
        """The class tests inside the word search keep exactly the words that filtering the unsplit basis keeps, and
        the split ranks add up to the unsplit ones."""
        ldga, _ = cancel_units(LaurentDGA.from_plat_diagram(t_star_t2(), split_classes=True))
        full, cap = LaurentHochschildComplex(ldga), 5
        zero = (0, 0)
        for k in range(3):
            by_class = defaultdict(list)
            for e in full.basis(k, cap):
                by_class[zero if e[0] == 't' else ldga.word_class(e[1])].append(e)
            total = FilteredRanks(full, certify_below=0).homology(k, cap).value
            split = 0
            for cls, elements in by_class.items():
                cx = LaurentHochschildComplex(ldga, loop_class=cls)
                with self.subTest(k=k, cls=cls):
                    self.assertEqual(cx.basis(k, cap), tuple(elements))
                split += FilteredRanks(cx, certify_below=0).homology(k, cap).value
            self.assertEqual(split, total, k)

        sigma, _ = cancel_units(LaurentDGA.from_plat_diagram(surface_plat(2), split_classes=True))
        full = LaurentHochschildComplex(sigma)
        for word in ('1', 'u0'):
            cx = LaurentHochschildComplex(sigma, conjugacy_class=word)
            target = sigma.word_label(cx.target_word)
            for k in range(3):
                kept = tuple(e for e in full.basis(k, 5)
                             if sigma.group.is_conjugate(() if e[0] == 't' else sigma.word_label(e[1]), target))
                with self.subTest(word=word, k=k):
                    self.assertEqual(cx.basis(k, 5), kept)
                    # a smaller cap filters the cached search, and gives what a fresh search gives
                    self.assertEqual(cx.basis(k, 3), LaurentHochschildComplex(sigma, conjugacy_class=word).basis(k, 3))

    def test_needs_labels(self):
        with self.assertRaisesRegex(ValueError, 'labels'):
            LaurentHochschildComplex(LaurentDGA.from_quiver_dga(QuiverDGA.from_terms(*UNKNOT)),
                                     conjugacy_class='1')


class TestRefusals(unittest.TestCase):

    def test_one_strand_handle(self):
        pd = ll.PlatDiagram(n_strands=3, front_crossings=[], num_one_handle=1, num_strands_per_handle=[1],
                            lazy_lch=True)
        with self.assertRaisesRegex(InvalidDGA, 'truncation'):
            compute_symplectic_homology(pd, range(3), 4, handle_model='laurent')

    def test_loop_class_needs_laurent(self):
        with self.assertRaisesRegex(ValueError, 'laurent'):
            compute_symplectic_homology(QuiverDGA.from_terms(*UNKNOT), range(3), 4, loop_class=(0,))

    def test_component_with_a_loop_class(self):
        """A knot that runs twice through the 1-handle has loop class 2, so loop classes do not split the complex."""
        pd = ll.PlatDiagram(n_strands=2, front_crossings=[0], num_one_handle=1, num_strands_per_handle=[2],
                            lazy_lch=True)
        with self.assertRaisesRegex(InvalidDGA, r'component 0 has the loop class \(2,\)'):
            compute_symplectic_homology(pd, range(3), 4, handle_model='laurent', loop_class=(0,),
                                        certificate_weight=0)

    def test_loop_class_needs_classes(self):
        with self.assertRaises(ValueError):
            LaurentHochschildComplex(LaurentDGA.from_quiver_dga(QuiverDGA.from_terms(*UNKNOT)), loop_class=(0,))


if __name__ == '__main__':
    unittest.main()
