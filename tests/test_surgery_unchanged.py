"""The faster handling of words in the surgery modules leaves every result as it was. The words are compared with the
earlier code (cyclic_words_reference.py), whole results with ones stored before the change, and the homology of the
cyclic complex with plain linear algebra that uses no code of surgery/ but the data of a QuiverDGA.

`python tests/test_surgery_unchanged.py FILE` writes the results of the installed package to FILE.
data/surgery_results.json was written this way at commit 78ae8ab, before the change."""
import functools
import json
import logging
import sys
import unittest
from collections import Counter, defaultdict
from fractions import Fraction
from pathlib import Path
from unittest import mock

import cyclic_words_reference as reference
import legendrian_links as ll
from legendrian_links.surgery import (
    CyclicComplex,
    QuiverDGA,
    RotationComplex,
    compute_surgery_ch,
    compute_symplectic_homology,
)
from legendrian_links.surgery.cyclic_words import cyclic_words, rotation_data
from legendrian_links.surgery.sparse_rank import FilteredRanks
from legendrian_links.surgery.weights import action_weights
from surgery_examples import EXAMPLES
from test_surgery_dga import converted
from test_surgery_hochschild import handle_plat
from test_surgery_laurent import graded_plat, t_star_t2
from test_surgery_rotation_complex import random_cases

logging.getLogger('legendrian_links').setLevel(logging.WARNING)

STORED_RESULTS = Path(__file__).parent / 'data' / 'surgery_results.json'

# Three loops at one component, of degrees 1, 2 and -1, with zero differential. Bad words: a a, c c and (a b)(a b)
ODD_LOOPS = ([('a', 1, 0, 0), ('b', 2, 0, 0), ('c', -1, 0, 0)], {})
# d x = a a - b, so the square of the odd chord a is a term of a differential
ODD_SQUARE = ([('a', 1, 0, 0), ('b', 2, 0, 0), ('x', 3, 0, 0)], {'x': [(1, ('a', 'a')), (-1, ('b',))]})


@functools.cache
def named_dgas():
    """{name: (dga, weight cap)}. The Hopf link and the figure eight knot have chords of degree -1."""
    return {
        'trefoil': (converted('trefoil')[1], 9),
        'hopf': (converted('hopf')[1], 11),
        'figure eight': (converted('figure_eight')[1], 8),
        'odd loops': (QuiverDGA.from_terms(*ODD_LOOPS), 8),
        'odd square': (QuiverDGA.from_terms(*ODD_SQUARE), 10),
    }


def degree_range(dga, weights, cap):
    """Every degree that a word of weight <= cap can have, and one more on each side."""
    ratios = [Fraction(g.degree, w) for g, w in zip(dga.generators, weights, strict=True)]
    return range(int(min(*ratios, 0) * cap) - 1, int(max(*ratios, 0) * cap) + 2)


class TestWords(unittest.TestCase):
    """cyclic_words gives the words of the earlier enumeration, in the same order."""

    def compare(self, label, dga, weights, cap, seen):
        for degree in degree_range(dga, weights, cap):
            words = cyclic_words(dga, weights, degree, cap)
            self.assertEqual(words, reference.cyclic_words(dga, weights, degree, cap), (label, degree, cap))
            periods = [reference.rotation_data(dga, word).period for word in words]
            seen['words'] += len(words)
            seen['powers'] += sum(period < len(word) for period, word in zip(periods, words, strict=True))
            seen['words of negative degree'] += len(words) if degree < 0 else 0

    def test_named_dgas(self):
        seen = Counter()
        for name, (dga, cap) in named_dgas().items():
            self.compare(name, dga, action_weights(dga), cap, seen)
        for case in ('words', 'powers', 'words of negative degree'):
            self.assertGreater(seen[case], 100, case)

    def test_random_links(self):
        """The 100 random links with rot = 0 of random_cases, 50 of them through 1-handles, before and after cancel."""
        seen = Counter()
        for case in random_cases():
            weights = case.weights or action_weights(case.dga)
            self.compare(case.label, case.dga, weights, case.cap + 1, seen)
        for case in ('words', 'powers', 'words of negative degree'):
            self.assertGreater(seen[case], 100, case)

    def test_bad_words_by_hand(self):
        """Of the powers of the odd chord a only the odd ones are good, and (a b)(a b) is bad while a b is good."""
        dga = QuiverDGA.from_terms(*ODD_SQUARE)
        ones = (1, 1, 1)
        self.assertEqual([(0,) * k in cyclic_words(dga, ones, k, 6) for k in range(1, 7)], [True, False] * 3)
        self.assertIn((0, 1), cyclic_words(dga, ones, 3, 6))
        self.assertNotIn((0, 1, 0, 1), cyclic_words(dga, ones, 6, 6))


class TestRotations(unittest.TestCase):
    """rotation_data and the boundaries made from it are those of the earlier code."""

    def compare(self, label, dga, weights, cap, seen):
        """Compare rotation_data on every word of d(w) for w in the basis, and the boundaries of CyclicComplex and
        RotationComplex with the ones they give when they use the earlier rotation_data."""
        cyclic, small = CyclicComplex(dga, weights), RotationComplex(dga, weights)
        for degree in degree_range(dga, weights, cap):
            words, cells = cyclic.basis(degree, cap), small.basis(degree, cap)
            for word in {v for w in words for v in dga.apply_differential(w) if v}.union(words):
                data = rotation_data(dga, word)
                self.assertEqual(tuple(data), tuple(reference.rotation_data(dga, word)), (label, word))
                seen[f'sign {data.sign}'] += 1
            new = [cyclic.compute_boundary(w) for w in words], [small.compute_boundary(e) for e in cells]
            with (mock.patch('legendrian_links.surgery.cyclic_complex.canonical', reference.canonical),
                  mock.patch('legendrian_links.surgery.rotation_complex.rotation_data', reference.rotation_data)):
                old = [cyclic.compute_boundary(w) for w in words], [small.compute_boundary(e) for e in cells]
            self.assertEqual(new, old, (label, degree))
            seen['boundaries'] += sum(map(bool, new[0] + new[1]))

    def check_seen(self, seen):
        for case in ('sign 1', 'sign -1', 'sign 0', 'boundaries'):
            self.assertGreater(seen[case], 5, case)

    def test_named_dgas(self):
        seen = Counter()
        for name, (dga, cap) in named_dgas().items():
            self.compare(name, dga, action_weights(dga), cap - 2, seen)
        self.check_seen(seen)

    def test_random_links(self):
        seen = Counter()
        for case in random_cases():
            self.compare(case.label, case.dga, case.weights or action_weights(case.dga), case.cap, seen)
        self.check_seen(seen)


# ---- whole results ----

def stored_cases():
    """{label: function that computes a result}. The small certify_below leaves some ranks uncertified."""
    trefoil, hopf = ll.PlatDiagram(4, [1, 1, 1]), ll.PlatDiagram(4, [1, 1])
    figure_eight = ll.PlatDiagram(4, [1, 2, 2, 0, 0, 1, 1])
    cases = {}
    for name, source, cap in (('trefoil', trefoil, 6), ('hopf', hopf, 8), ('figure eight', figure_eight, 5)):
        for simplify in (False, True):
            for certify_below in (30, 2000):
                label = f'{name}, simplify={simplify}, certify_below={certify_below}'
                options = {'window': 2, 'simplify': simplify, 'certify_below': certify_below}
                cases['CH ' + label] = functools.partial(compute_surgery_ch, source, range(-1, 5), cap, **options)
                for basis in ('words', 'classes'):
                    cases[f'SH {label}, basis={basis}'] = functools.partial(
                        compute_symplectic_homology, source, range(-1, 5), cap, basis=basis, **options)
    graded, one_strand = graded_plat([1]), handle_plat(3, [], [1])
    for name, source, model, basis in (
            ('graded', graded, 'truncation', 'words'), ('graded', graded, 'truncation', 'classes'),
            ('one strand', one_strand, 'truncation', 'words'), ('one strand', one_strand, 'truncation', 'classes'),
            ('graded', graded, 'laurent', 'words'), ('T*T^2', t_star_t2(), 'laurent', 'words')):
        for simplify in (False, True):
            cases[f'SH {name}, simplify={simplify}, {model}, basis={basis}'] = functools.partial(
                compute_symplectic_homology, source, range(-1, 5), 6, 2, simplify=simplify, handle_model=model,
                basis=basis)
    return cases


def as_json(result):
    """to_dict() as it comes back from a JSON file."""
    return json.loads(json.dumps(result.to_dict()))


class TestStoredResults(unittest.TestCase):

    def test_to_dict(self):
        stored = json.loads(STORED_RESULTS.read_text(encoding='utf-8'))
        cases = stored_cases()
        self.assertEqual(stored.keys(), cases.keys())
        for label, compute in cases.items():
            self.assertEqual(as_json(compute()), stored[label], label)


# ---- plain linear algebra ----

def rank(vectors):
    """The rank over Q of vectors given as {key: coefficient}."""
    pivots = {}
    for vector in vectors:
        row = {key: Fraction(value) for key, value in vector.items() if value}
        while row:
            key = max(row)
            if key not in pivots:
                pivots[key] = row
                break
            factor = row[key] / pivots[key][key]
            for other, value in pivots[key].items():
                row[other] = row.get(other, 0) - factor * value
                if not row[other]:
                    del row[other]
    return len(pivots)


class AllClosedWords:
    """The span V of all nonempty closed words of weight <= cap, with the differential d and the rotation T, which
    moves the first letter to the end with the Koszul sign. V / (1 - T) V is the cyclic complex."""

    def __init__(self, dga, weights, cap):
        self.dga, self.degrees = dga, [g.degree for g in dga.generators]
        self.words = defaultdict(list)
        self.collect((), weights, cap)

    def collect(self, word, weights, room):
        gens = self.dga.generators
        if word and gens[word[-1]].bottom == gens[word[0]].top:
            self.words[self.degree(word)].append(word)
        for c, g in enumerate(gens):
            if weights[c] <= room and (not word or gens[word[-1]].bottom == g.top):
                self.collect(word + (c,), weights, room - weights[c])

    def degree(self, word):
        return sum(self.degrees[c] for c in word)

    def one_minus_t(self, word):
        out = defaultdict(int, {word: 1})
        out[word[1:] + word[:1]] -= (-1) ** (self.degree(word[:1]) * self.degree(word[1:]) % 2)
        return out

    def d(self, word):
        out = defaultdict(int)
        for i, c in enumerate(word):
            for coefficient, middle in self.dga.differential[c]:
                if len(word) > 1 or middle:
                    out[word[:i] + middle + word[i + 1:]] += (-1) ** (self.degree(word[:i]) % 2) * coefficient
        return out

    def quotient_ranks(self, k):
        """(dim of V_k / (1 - T), rank of d from there to V_{k-1} / (1 - T))."""
        relations = [self.one_minus_t(w) for w in self.words[k - 1]]
        rank_d = rank(relations + [self.d(w) for w in self.words[k]]) - rank(relations)
        return len(self.words[k]) - rank(self.one_minus_t(w) for w in self.words[k]), rank_d

    def homology(self, k):
        dim, out = self.quotient_ranks(k)
        return dim - out - self.quotient_ranks(k + 1)[1]


class TestAgainstLinearAlgebra(unittest.TestCase):

    def test_homology_of_all_closed_words(self):
        """dim H_k(F_cap) of CyclicComplex is that of all closed words modulo 1 - T, and so is the number of words."""
        dgas = {name: (QuiverDGA.from_terms(*EXAMPLES[name]), cap) for name, cap in (('trefoil', 6), ('hopf', 7))}
        dgas['figure eight'] = converted('figure_eight')[1], 4
        dgas['odd loops'] = QuiverDGA.from_terms(*ODD_LOOPS), 5
        dgas['odd square'] = QuiverDGA.from_terms(*ODD_SQUARE), 7
        total = 0
        for name, (dga, cap) in dgas.items():
            weights = action_weights(dga)
            literal, cx = AllClosedWords(dga, weights, cap), CyclicComplex(dga)
            ranks = FilteredRanks(cx)
            for k in degree_range(dga, weights, cap):
                self.assertEqual(len(cx.basis(k, cap)), literal.quotient_ranks(k)[0], (name, k))
                self.assertEqual(ranks.homology(k, cap).value, literal.homology(k), (name, k))
                total += literal.homology(k)
        self.assertGreater(total, 100)


if __name__ == '__main__':
    results = {label: as_json(compute()) for label, compute in stored_cases().items()}
    Path(sys.argv[1]).write_text(json.dumps(results, indent=1, sort_keys=True) + '\n', encoding='utf-8')
