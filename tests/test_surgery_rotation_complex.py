"""RotationComplex (surgery/rotation_complex.py): hand computations, the definition of its differential by homological
perturbation, and its ranks against HochschildComplex."""
import functools
import logging
import random
import unittest
from collections import Counter, defaultdict
from dataclasses import dataclass
from fractions import Fraction

import pytest

import legendrian_links as ll
from legendrian_links.surgery import (
    CyclicComplex,
    HochschildComplex,
    InvalidDGA,
    NotActionDecreasing,
    QuiverDGA,
    RotationComplex,
    cancel,
    compute_symplectic_homology,
)
from legendrian_links.surgery.sparse_rank import FilteredRanks
from surgery_examples import EXAMPLES, HOPF, TREFOIL, UNKNOT
from test_surgery_dga import converted
from test_surgery_hochschild import handle_plat

logging.getLogger('legendrian_links').setLevel(logging.WARNING)

MAX_CAP = 7
MAX_WORDS = 400     # a random DGA is tested up to the largest cap <= MAX_CAP with at most this many closed words


@dataclass(frozen=True)
class Case:
    """A DGA with its weights, tested on the elements of weight <= cap, which have degrees in `degrees`."""
    label: str
    dga: QuiverDGA
    weights: tuple | None
    cap: int
    handles: bool = False

    @property
    def degrees(self):
        found = {d for d, _ in HochschildComplex(self.dga, self.weights).closed_words(self.cap).values()} | {0}
        return range(min(found) - 1, max(found) + 3)


def make_case(label, dga, weights=None, handles=False):
    cx = HochschildComplex(dga, weights)
    cap = 1
    while cap < MAX_CAP and len(cx.closed_words(cap + 1)) <= MAX_WORDS:
        cap += 1
    return Case(label, dga, weights, cap, handles)


def random_diagram(rng, handles):
    """A random small diagram in R^3 or with 1 to 3 strands through each of one or two 1-handles, with the number of
    handle levels to keep, or None when it has more than 8 strands."""
    strands = [rng.randint(1, 3) for _ in range(rng.randint(1, 2))] if handles else []
    n = sum(strands) + (rng.choice([0, 2, 4]) if handles else rng.choice([2, 4, 6, 8]))
    if n > 8:
        return None
    crossings = [rng.randrange(n - 1) for _ in range(rng.randint(0, 8))] if n > 1 else []
    pd = ll.PlatDiagram(n_strands=n, front_crossings=crossings, lazy_lch=True, lazy_rsft=True,
                        orientation_flips=[rng.random() < 0.5 for _ in range(n)],
                        num_one_handle=len(strands), num_strands_per_handle=strands)
    return pd, rng.randint(1, 3) if handles else None


@functools.cache
def random_cases(count=50):
    """(cases, counter): `count` random DGAs in R^3 and `count` with 1-handles, each also after cancel() when that
    cancels something. The seeds are fixed. cancel() raises NotActionDecreasing on some DGAs with 1-handles; then only
    the DGA itself is tested."""
    cases, counts = [], Counter()
    for handles in (False, True):
        rng, found = random.Random(2026 + handles), 0
        while found < count:
            drawn = random_diagram(rng, handles)
            if drawn is None:
                continue
            pd, levels = drawn
            try:
                dga = QuiverDGA.from_plat_diagram(pd, handle_levels=levels)
            except InvalidDGA:     # a component with rotation number != 0
                continue
            found += 1
            label = f"{pd.n_strands} {pd.front_crossings} {pd.num_strands_per_handle} levels {levels}"
            cases.append(make_case(label, dga, handles=handles))
            try:
                smaller = cancel(dga)
            except NotActionDecreasing:
                counts['cancel raised'] += 1
                continue
            counts['cancel worked'] += 1
            if smaller.pairs:
                cases.append(make_case(label + ' cancelled', smaller.dga, smaller.weights, handles))
    return tuple(cases), counts


@functools.cache
def example_cases():
    dgas = {name: QuiverDGA.from_terms(*example) for name, example in EXAMPLES.items()}
    dgas |= {name: converted(name)[1] for name in ('unknot_n4', 'unknot_tb-3', 'figure_eight')}
    return tuple(make_case(name, dga) for name, dga in dgas.items())


def linear(f, chain):
    """The linear extension of f to a chain {element: coefficient}."""
    out = defaultdict(Fraction)
    for element, coefficient in chain.items():
        for target, v in f(element).items():
            out[target] += coefficient * v
    return {e: v for e, v in out.items() if v}


def combine(*terms):
    """The sum of coefficient * chain over the pairs (coefficient, chain)."""
    out = defaultdict(Fraction)
    for coefficient, chain in terms:
        for e, v in chain.items():
            out[e] += coefficient * v
    return {e: v for e, v in out.items() if v}


class LiteralMaps:
    """The maps i, p, h, D0 and D1 of the docstring of rotation_complex.py, written out from their definitions. They
    use HochschildComplex for the differential and the rotation, and nothing of cyclic_words.py. A cell ('h', w)
    stands for [w]^ here, which is twice the marked cell of RotationComplex."""

    def __init__(self, dga, weights):
        self.hh = HochschildComplex(dga, weights)

    def rotations(self, word):
        """[(sign, T^g word) for g = 0, ..., period], and whether the word is good."""
        out = [(1, word)]
        while len(out) == 1 or out[-1][1] != word:
            out.append(self.hh.rot(word, len(out) + 1) if len(out) < len(word) else (1, word))
        return out, out[-1][0] == 1

    def normal_form(self, word):
        """(good, s, rep, r) with T^r word = s rep and 1 <= r <= period."""
        rotations, good = self.rotations(word)
        rep = min(w for _, w in rotations)
        r = next(g for g, (_, w) in enumerate(rotations) if g and w == rep)
        return good, rotations[r][0], rep, r

    def hats(self, word, start):
        """The sum of hat(T^g word) over start <= g < period."""
        return {('h', w): s for s, w in self.rotations(word)[0][start:-1]}

    def i(self, cell):
        return self.hats(cell[1], 0) if cell[0] == 'h' else {cell: 1}

    def p(self, element):
        if element[0] == 't':
            return {element: 1}
        good, s, rep, r = self.normal_form(element[1])
        return {(element[0], rep): s} if good and (element[0] == 'c' or r == 1) else {}

    def h(self, element):
        if element[0] != 'c':
            return {}
        good, _, _, r = self.normal_form(element[1])
        return self.hats(element[1], r) if good else combine((Fraction(-1, 2), self.hats(element[1], 0)))

    def d0(self, element):
        """The part of d(hat v) in the checks; the rest of the differential is d1."""
        return {e: v for e, v in self.hh.boundary(element).items() if element[0] == 'h' and e[0] == 'c'}

    def d1(self, element):
        return combine((1, self.hh.boundary(element)), (-1, self.d0(element)))

    def small_boundary(self, cell):
        """p D1 i - p D1 h D1 i on a cell of RotationComplex, whose marked cells are half of those here."""
        first = linear(self.d1, self.i(cell))
        total = combine((1, linear(self.p, first)),
                        (-1, linear(self.p, linear(self.d1, linear(self.h, first)))))
        half = Fraction(1, 2) if cell[0] == 'h' else 1
        return {e: v * half * (2 if e[0] == 'h' else 1) for e, v in total.items()}


class TestByHand(unittest.TestCase):

    def test_unknot(self):
        """a^m is bad for even m, so there is one cell in each degree 0 to 8 up to weight 7, and every boundary is 0."""
        cx = RotationComplex(QuiverDGA.from_terms(*UNKNOT))
        cells = [('t', 0)] + [(kind, (0,) * m) for m in (1, 3, 5, 7) for kind in 'ch']
        self.assertEqual([cx.basis(k, 7) for k in range(-1, 10)], [()] + [(e,) for e in cells] + [()])
        self.assertEqual([cx.degree(e) for e in cells], list(range(9)))
        self.assertEqual([cx.boundary(e) for e in cells], [{}] * 9)
        ranks = FilteredRanks(cx)
        self.assertEqual([ranks.homology(k, 7).value for k in range(9)], [1] * 9)

    def test_hopf(self):
        """The boundaries of ten cells, among them two whose hat part needs h on a good and on a bad word."""
        dga = QuiverDGA.from_terms(*HOPF)
        cx = RotationComplex(dga)
        for cell, expected in {
            'p': {'x y': -1},
            '^p': {'^x y': 1},
            'x y p': {'x y x y': -1},
            '^x y p': {'^x y x y': 2},
            '^x y x y p': {'^x y x y x y': 3},
            'x y p p': {'^x y x y x y': -2},
            'x q y p': {'x y x y p': 1, 'x y x q y': 1, '^x y x y x y': 2},
            'p p p': {'x y p p': -3, '^x y x y p': -2},
            '^p p p': {'^x y p p': 1},
            'x y p p p': {'x y x y p p': -2, '^x y x y x y p': -1},
        }.items():
            element = ('h' if cell[0] == '^' else 'c', tuple(map(dga.index, cell.strip('^').split())))
            self.assertEqual(cx.show(element), cell)
            self.assertIn(element, cx.basis(cx.degree(element), cx.weight(element)))
            self.assertEqual({cx.show(e): v for e, v in cx.boundary(element).items()}, expected, cell)
        for word in ('p p', 'x y p x y p'):
            element = ('c', tuple(map(dga.index, word.split())))
            self.assertNotIn(element, cx.basis(cx.degree(element), cx.weight(element)))

    def test_number_of_cells(self):
        for example, cap, degrees, small, large in (
            (HOPF, 14, range(-1, 7), [0, 9, 19, 34, 38, 21, 5, 0], [0, 16, 86, 262, 282, 124, 32, 0]),
            (TREFOIL, 8, range(5), [1375, 1616, 243, 1, 0], [9841, 10934, 1098, 4, 0]),
        ):
            dga = QuiverDGA.from_terms(*example)
            for complex_, expected in ((RotationComplex(dga), small), (HochschildComplex(dga), large)):
                self.assertEqual([len(complex_.basis(k, cap)) for k in degrees], expected)

    def test_trefoil_ranks(self):
        dga = QuiverDGA.from_terms(*TREFOIL)
        for cx in (RotationComplex(dga), HochschildComplex(dga)):
            ranks = FilteredRanks(cx)
            self.assertEqual([ranks.homology(k, 8).value for k in range(4)], [1165, 1195, 31, 0])

    def test_refusals(self):
        dga = QuiverDGA.from_terms(*HOPF)
        with self.assertRaisesRegex(ValueError, 'every generator needs action weight >= 1'):
            RotationComplex(dga, (1, 0, 3, 3))
        # p p p repeats three times and x y p p once, so an odd coefficient 1 between them cannot be divided by 3
        cx = RotationComplex(dga)
        cx._cyclic.compute_boundary = lambda word: {(0, 1, 2, 2): 1}
        with self.assertRaisesRegex(ArithmeticError, 'not an integer'):
            cx.boundary(('h', (2, 2, 2)))

    def test_not_modulo_2(self):
        """d(hat a a) = -2 check(a a) vanishes modulo 2, and the small complex has no cells for the bad word a a."""
        dga = QuiverDGA.from_terms(*UNKNOT)
        small, large = (FilteredRanks(kind(dga), primes=(2,), certify_below=0).homology(2, 3).value
                        for kind in (RotationComplex, HochschildComplex))
        self.assertEqual((small, large), (1, 2))


class TestDefinition(unittest.TestCase):
    """The formulas of compute_boundary against the maps they come from."""

    def test_contraction(self):
        """The identities of step 1 on every element: D0 h + h D0 = 1 - i p, p i = 1, and D0 i, p D0, h i, p h, h h and
        h D1 h are 0."""
        checked = 0
        for case in example_cases() + random_cases()[0][::2]:
            f, cx = LiteralMaps(case.dga, case.weights), RotationComplex(case.dga, case.weights)
            for k in case.degrees:
                for e in f.hh.basis(k, case.cap):
                    homotopy = combine((1, linear(f.d0, f.h(e))), (1, linear(f.h, f.d0(e))),
                                       (1, linear(f.i, f.p(e))))
                    self.assertEqual(homotopy, {e: 1}, (case.label, e))
                    zeros = (linear(f.p, f.d0(e)), linear(f.p, f.h(e)), linear(f.h, f.h(e)),
                             linear(f.h, linear(f.d1, f.h(e))))
                    self.assertEqual(zeros, ({}, {}, {}, {}), (case.label, e))
                    checked += 1
                for cell in cx.basis(k, case.cap):
                    self.assertEqual(linear(f.p, f.i(cell)), {cell: 1}, (case.label, cell))
                    self.assertEqual((linear(f.d0, f.i(cell)), linear(f.h, f.i(cell))), ({}, {}), (case.label, cell))
        self.assertGreater(checked, 20000)

    def test_formulas(self):
        """compute_boundary is p D1 i - p D1 h D1 i on every cell, the check part is the cyclic differential, every term
        is lighter and one degree lower, and d^2 = 0."""
        seen = Counter()
        for case in example_cases() + random_cases()[0]:
            f, cx = LiteralMaps(case.dga, case.weights), RotationComplex(case.dga, case.weights)
            cyclic = CyclicComplex(case.dga, case.weights)
            for k in case.degrees:
                for cell in cx.basis(k, case.cap):
                    boundary = cx.boundary(cell)
                    self.assertEqual(boundary, f.small_boundary(cell), (case.label, cell))
                    for e, v in boundary.items():
                        self.assertIsInstance(v, int)
                        self.assertLess(cx.weight(e), cx.weight(cell))
                        self.assertEqual(cx.degree(e), k - 1)
                    kinds = {e[0] for e in boundary}
                    if cell[0] == 'c':
                        self.assertEqual({e[1]: v for e, v in boundary.items() if e[0] == 'c'},
                                         cyclic.compute_boundary(cell[1]), (case.label, cell))
                        seen.update({'hat part': 'h' in kinds, 'constant': 't' in kinds})
                    elif cell[0] == 'h':
                        seen['repeats'] += cx._multiplicity(cell[1]) > 1
                    seen['cells'] += 1
                self.assertEqual(cx.check_d_squared(k, case.cap), [], case.label)
        self.assertGreater(seen['cells'], 15000)
        for kind in ('hat part', 'constant', 'repeats'):
            self.assertGreater(seen[kind], 50, kind)

    def test_random_cases_cover(self):
        """What the random DGAs of this file contain."""
        cases, counts = random_cases()
        self.assertGreater(counts['cancel worked'], 9 * counts['cancel raised'])
        self.assertGreater(sum('cancelled' in case.label for case in cases), 35)
        self.assertGreater(sum(case.dga.n_components > 1 for case in cases), 60)
        self.assertGreater(sum(case.handles for case in cases), 60)
        self.assertGreater(sum(any(g.degree < 0 for g in case.dga.generators) for case in cases), 80)
        self.assertGreater(sum(case.cap >= 4 for case in cases), 70)


class TestRanks(unittest.TestCase):
    """The homology of every F_W and every map F_W -> F_W' have the ranks of HochschildComplex."""

    def compare(self, case, include_tau=True, **options):
        """Compare all degrees and all pairs of caps. Returns the number of nonzero ranks."""
        small, large = (FilteredRanks(kind(case.dga, case.weights, include_tau), **options)
                        for kind in (RotationComplex, HochschildComplex))
        nonzero = 0
        for k in case.degrees[:-1]:
            for hi in range(case.cap, 0, -1):
                for lo in range(1, hi + 1):
                    a, b = small.persistence(k, lo, hi), large.persistence(k, lo, hi)
                    self.assertEqual(a.value, b.value, (case.label, k, lo, hi, options))
                    self.assertGreaterEqual(a.certified, b.certified)
                    nonzero += a.value > 0
        return nonzero

    def test_over_q(self):
        self.assertGreater(sum(map(self.compare, example_cases() + random_cases()[0])), 1000)

    def test_modulo_3(self):
        cases = example_cases() + random_cases()[0][::4]
        self.assertGreater(sum(self.compare(case, primes=(3,), certify_below=0) for case in cases), 200)

    def test_without_empty_loops(self):
        cases = example_cases() + random_cases()[0][::4]
        self.assertGreater(sum(self.compare(case, include_tau=False) for case in cases), 200)

    def test_hopf_modulo_3(self):
        """Etgu and Lekili, arXiv:1502.07922v6, page 54: if the characteristic divides n + 1, HH^* of the zigzag algebra
        of A_n has rank n for * = 1, 2 and n + 1 for * <= 0. By their Theorem 27 this is HH^* of the Ginzburg DGA. The
        Hopf link is n = 2, and degree j here is * = 2 - j."""
        ranks = FilteredRanks(RotationComplex(QuiverDGA.from_terms(*HOPF)), primes=(3,), certify_below=0)
        self.assertEqual([ranks.persistence(k, 22, 24).value for k in range(6)], [2, 2, 3, 3, 3, 3])



class TestOption(unittest.TestCase):
    """compute_symplectic_homology with basis='classes' against the default basis='words'."""

    def compare(self, source, degrees, max_weight, window, **options):
        """Everything but word_counts, conventions['complex'], certified and its warning agrees. Returns the result with
        basis='classes'."""
        plain = compute_symplectic_homology(source, degrees, max_weight, window, **options)
        words, classes = (compute_symplectic_homology(source, degrees, max_weight, window, basis=basis, **options)
                          for basis in ('words', 'classes'))
        self.assertEqual(words, plain)
        for name in ('degrees', 'h', 'h_stable', 'h_ranks', 'sh_degree', 'weights', 'cancelled', 'handle_levels',
                     'handle_model', 'removed', 'acyclic'):
            self.assertEqual(getattr(classes, name), getattr(words, name), name)
        self.assertEqual([w for w in classes.warnings if 'not certified' not in w],
                         [w for w in words.warnings if 'not certified' not in w])
        for j in words.degrees:
            self.assertGreaterEqual(classes.certified[j], words.certified[j])
        self.assertEqual({k: v for k, v in classes.conventions.items() if k != 'complex'},
                         {k: v for k, v in words.conventions.items() if k != 'complex'})
        self.assertIn('hochschild.py', words.conventions['complex'])
        self.assertIn('rotation_complex.py', classes.conventions['complex'])
        self.assertEqual(classes.word_counts.keys(), words.word_counts.keys())
        self.assertLess(sum(classes.word_counts.values()), sum(words.word_counts.values()))
        return classes

    def test_links_in_r3(self):
        self.compare(ll.PlatDiagram(2, []), range(-1, 5), 8, 4)
        self.compare(ll.PlatDiagram(4, [1, 1]), range(-2, 5), 10, 4)
        self.compare(ll.PlatDiagram(4, [1, 1, 1]), range(4), 6, 2, simplify=True)
        result = self.compare(converted('figure_eight')[1], [-1, 1, 2], 6, 2, simplify=True)
        self.assertEqual(len(result.cancelled), 1)

    def test_more_ranks_are_certified(self):
        """The largest matrix has more than 100 columns on the words and fewer on the classes."""
        dga = QuiverDGA.from_terms(*HOPF)
        for basis, certified in (('words', False), ('classes', True)):
            result = compute_symplectic_homology(dga, range(3), 12, 2, certify_below=100, basis=basis)
            self.assertEqual((all(result.certified.values()), any('not certified' in w for w in result.warnings)),
                             (certified, not certified))

    def test_one_handles(self):
        for model in ('truncation', 'etgu-lekili'):
            result = self.compare(handle_plat(3, [], [1]), range(-1, 6), 6, 2, handle_model=model)
            self.assertEqual(result.handle_model, model)

    def test_removed_components(self):
        """A component with a certificate beside an unknot, with and without looking for certificates."""
        pd = ll.PlatDiagram(4, [0], num_strands_per_handle=[2])
        self.assertEqual([c.component for c in self.compare(pd, range(3), 8, 2).removed], [0])
        self.assertEqual(self.compare(pd, range(2), 6, 2, certificate_weight=0).removed, ())

    def test_words_are_not_searched(self):
        """basis='classes' never lists the closed words."""
        search = HochschildComplex.closed_words
        HochschildComplex.closed_words = None
        try:
            result = compute_symplectic_homology(QuiverDGA.from_terms(*UNKNOT), range(3), 5, 2, basis='classes')
        finally:
            HochschildComplex.closed_words = search
        self.assertEqual(result.h, {0: 1, 1: 1, 2: 1})

    def test_hopf_is_the_a2_milnor_fiber(self):
        """Etgu and Lekili, arXiv:1502.07922v6, Corollary 42: over a field of characteristic 0, SH^* of the A_n Milnor
        fiber has rank n for * <= 2. The Hopf link is n = 2, and degree j here is SH^(2 - j)."""
        result = compute_symplectic_homology(ll.PlatDiagram(4, [1, 1]), range(7), 22, 2, basis='classes')
        self.assertEqual(result.h, dict.fromkeys(range(7), 2))

    @pytest.mark.slow
    def test_hopf_higher_degrees(self):
        """The same Corollary in degrees 7 and 8, which need cap 32 (at cap 28 they give 1)."""
        pd = ll.PlatDiagram(4, [1, 1])
        result = compute_symplectic_homology(pd, range(9), 32, 2, basis='classes')
        self.assertEqual(result.h, dict.fromkeys(range(9), 2))
        self.assertTrue(all(result.h_stable.values()))
        early = compute_symplectic_homology(pd, (7, 8), 28, 2, basis='classes')
        self.assertEqual(early.h, {7: 1, 8: 1})

    def test_refusals(self):
        """Refused before anything is computed: the source is not even a diagram."""
        with self.assertRaisesRegex(ValueError, "unknown basis 'letters'; use 'words' or 'classes'"):
            compute_symplectic_homology(None, range(3), 5, basis='letters')
        with self.assertRaisesRegex(ValueError, 'a rotation can shorten a word with invertible letters'):
            compute_symplectic_homology(None, range(3), 5, basis='classes', handle_model='laurent')
        for option in ({'loop_class': (0,)}, {'conjugacy_class': '1'}):
            with self.assertRaisesRegex(ValueError, "need handle_model='laurent'"):
                compute_symplectic_homology(QuiverDGA.from_terms(*UNKNOT), range(3), 5, basis='classes', **option)


if __name__ == '__main__':
    unittest.main()
