"""Cancelling pairs in a complex over F_p (algebra/cancelling.py): an example by hand, and seeded random complexes whose
homology is known because they come from a sum of pairs by changes of basis."""
import doctest
import random
import unittest
from collections import Counter

from legendrian_links.algebra import cancelling
from legendrian_links.algebra.cancelling import Cancelling, Change, Step, balanced, cancel_one, cancel_pairs

# Over F_5, from the plat PlatDiagram(4, [1, 1, 1, 1, 2, 2, 1]) with the augmentation {2: 2, 3: 1, 4: -1, 7: 1}
DEGREES = {1: 0, 2: 0, 3: 0, 4: 0, 5: 1, 6: -1, 7: 0, 8: 1, 9: 1}
ARROWS = {(5, 1): -1, (5, 3): -1, (5, 4): 1, (7, 6): -1, (8, 1): -2, (8, 4): -1, (9, 1): 2, (9, 3): -1}


def random_complex(rng, p):
    """(degrees, arrows, homology) of a random complex: some pairs and some single generators, with homology only at the
    single ones, after random changes x -> x + c y of its basis. Numbers do not follow the degrees."""
    degrees, arrows, homology = {}, {}, Counter()
    numbers = rng.sample(range(1, 40), 14)
    for _ in range(rng.randint(2, 5)):
        a, b = numbers.pop(), numbers.pop()
        degrees[a] = rng.randint(0, 2)
        degrees[b] = degrees[a] - 1
        arrows[a, b] = rng.randrange(1, p)
    for x in numbers[:rng.randint(0, 4)]:
        degrees[x] = rng.randint(-2, 2)
        homology[degrees[x]] += 1
    for _ in range(80):
        x, y = rng.sample(sorted(degrees), 2)
        if degrees[x] != degrees[y]:
            continue
        c = rng.randrange(1, p)
        for z in degrees:
            # x is now x + c y, so an old x in a differential is the new x minus c y
            arrows[x, z] = (arrows.get((x, z), 0) + c * arrows.get((y, z), 0)) % p
            arrows[z, y] = (arrows.get((z, y), 0) - c * arrows.get((z, x), 0)) % p
    return degrees, {arrow: balanced(c, p) for arrow, c in arrows.items() if c}, homology


def rank(rows, p):
    """The rank over F_p of vectors {place: entry}."""
    rows, found = [dict(row) for row in rows], 0
    while rows:
        row = {k: c % p for k, c in rows.pop().items() if c % p}
        if not row:
            continue
        found += 1
        pivot = next(iter(row))
        for other in rows:
            factor = other.get(pivot, 0) * pow(row[pivot], -1, p)
            for k, c in row.items():
                other[k] = (other.get(k, 0) - factor * c) % p
    return found


def image(chain, arrows, p):
    """The differential of a chain {generator: coefficient}."""
    total = Counter()
    for (x, y), c in arrows.items():
        total[y] += chain.get(x, 0) * c
    return {y: c % p for y, c in total.items() if c % p}


class TestByHand(unittest.TestCase):

    def test_example(self):
        self.assertEqual(cancel_pairs(DEGREES, ARROWS, 5), Cancelling(
            steps=(
                Step((5, 1), -1, (Change(8, 3, 0, 2), Change(8, 4, -1, 2), Change(9, 3, -1, 2), Change(9, 4, 0, 2))),
                Step((8, 3), 2, (Change(9, 4, 2, 0),)),
                Step((7, 6), -1, ())),
            left=(2, 4, 9), cycles=(((2, 1),), ((4, 1),), ((5, -1), (8, -1), (9, 1)))))

    def test_arrows_after_each_step(self):
        first, arrows = cancel_one(ARROWS, (5, 1), 5)
        self.assertEqual(arrows, {(7, 6): -1, (8, 3): 2, (8, 4): 2, (9, 3): 2, (9, 4): 2})
        self.assertEqual(first.unit, -1)
        _, arrows = cancel_one(arrows, (8, 3), 5)
        self.assertEqual(arrows, {(7, 6): -1})
        self.assertEqual(cancel_one(arrows, (7, 6), 5), (Step((7, 6), -1, ()), {}))

    def test_order(self):
        """The degree of the source counts first, from high to low, and then the two numbers."""
        degrees = {1: 0, 2: -1, 3: 1, 4: 0, 5: 1, 6: 0}
        found = cancel_pairs(degrees, {(1, 2): 1, (5, 4): 1, (3, 6): 1, (3, 4): 1}, 2)
        self.assertEqual([step.pair for step in found.steps], [(3, 4), (5, 6), (1, 2)])

    def test_no_arrows(self):
        self.assertEqual(cancel_pairs({3: 1, 1: 0}, {(3, 1): 5}, 5), Cancelling((), (1, 3), (((1, 1),), ((3, 1),))))
        self.assertEqual(cancel_pairs({}, {}, 2), Cancelling((), (), ()))

    def test_balanced(self):
        self.assertEqual([balanced(value, 7) for value in range(-3, 11)],
                         [-3, -2, -1, 0, 1, 2, 3, -3, -2, -1, 0, 1, 2, 3])

    def test_refused(self):
        for message, degrees, arrows, p in (
                ('4 is not a prime', {1: 0}, {}, 4), ('0 is not a prime', {1: 0}, {}, 0),
                ('an end that is not a generator', {1: 1}, {(1, 2): 1}, 2),
                ('from degree 1 to degree 1', {1: 1, 2: 1}, {(1, 2): 1}, 2),
                ('not a complex', {1: 2, 2: 1, 3: 0}, {(1, 2): 1, (2, 3): 1}, 3)):
            with self.subTest(message=message), self.assertRaisesRegex(ValueError, message):
                cancel_pairs(degrees, arrows, p)


class TestRandomComplexes(unittest.TestCase):

    def setUp(self):
        rng = random.Random(20261228)
        self.cases = [(p, *random_complex(rng, p)) for p in (2, 3, 5, 7) for _ in range(60)]
        # Steps that change arrows, with a unit that is not its own inverse for some of them
        steps = [(p, step) for p, degrees, arrows, _ in self.cases for step in cancel_pairs(degrees, arrows, p).steps]
        self.assertGreater(sum(bool(step.changes) for _, step in steps), 200)
        self.assertGreater(sum(bool(step.changes) and step.unit ** 2 % p != 1 for p, step in steps), 50)

    def test_homology(self):
        for p, degrees, arrows, homology in self.cases:
            found = cancel_pairs(degrees, arrows, p)
            self.assertEqual(Counter(degrees[z] for z in found.left), homology)
            self.assertEqual(len(found.left) + 2 * len(found.steps), len(degrees))

    def test_cycles(self):
        """The r_z are cycles of the degree of z, and linearly independent modulo the image of d."""
        for p, degrees, arrows, _ in self.cases:
            found = cancel_pairs(degrees, arrows, p)
            boundaries = [image({x: 1}, arrows, p) for x in degrees]
            for z, cycle in zip(found.left, map(dict, found.cycles), strict=True):
                self.assertEqual({degrees[x] for x in cycle}, {degrees[z]})
                self.assertEqual((cycle[z], image(cycle, arrows, p)), (1, {}))
            self.assertEqual(rank([*boundaries, *map(dict, found.cycles)], p), rank(boundaries, p) + len(found.left))

    def test_each_step(self):
        """d(g(z)) = g(d'(z)) with g(z) = z - u^-1 d(z, b) a, and the arrows that a step does not name stay."""
        for p, degrees, arrows, _ in self.cases:
            for step in cancel_pairs(degrees, arrows, p).steps:
                (a, b), inverse = step.pair, pow(step.unit, -1, p)
                again, after = cancel_one(arrows, step.pair, p)
                self.assertEqual(again, step)

                def g(chain):
                    total = Counter(chain)
                    for z, c in chain.items():
                        total[a] -= c * inverse * arrows.get((z, b), 0)
                    return {x: c % p for x, c in total.items() if c % p}

                for z in degrees.keys() - {a, b}:
                    self.assertEqual(image(g({z: 1}), arrows, p), g(image({z: 1}, after, p)))
                changed = {(change.source, change.target): (change.before, change.after) for change in step.changes}
                for arrow in arrows.keys() | after.keys():
                    if a not in arrow and b not in arrow:
                        both = arrows.get(arrow, 0), after.get(arrow, 0)
                        self.assertEqual(both, changed.get(arrow, (both[0], both[0])))
                        self.assertEqual(arrow in changed, both[0] != both[1])
                arrows, degrees = after, {x: k for x, k in degrees.items() if x not in (a, b)}
            self.assertFalse(arrows)


class TestDocstrings(unittest.TestCase):

    def test_examples(self):
        result = doctest.testmod(cancelling)
        self.assertGreater(result.attempted, 0)
        self.assertEqual(result.failed, 0)
