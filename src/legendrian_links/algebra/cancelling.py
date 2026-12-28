"""Cancelling pairs of generators in a chain complex over F_p, one at a time, until only the homology is left.

The complex has a finite basis whose elements are numbered, each with a degree. d(x, y) is the coefficient of y in the
differential of x, and there is an arrow x -> y if it is not 0. An arrow goes from a degree k to the degree k - 1.
Coefficients are integers c with -p/2 < c <= p/2 (balanced), for example -1 and 1 over F_3.

One step. Take an arrow a -> b with the coefficient u = d(a, b). Then a and b go away with all their arrows, and

    d'(z, w) = d(z, w) - d(z, b) u^-1 d(a, w)

for all other z and w. The new complex is homotopy equivalent to the old one: D. Bar-Natan, "Fast Khovanov homology
computations", arXiv:math/0606318v1, Lemma 4.2, p. 5, which holds in any additive category. Only the arrows z -> w with
z -> b and a -> w change, and all of these do, because in a field the product is not 0.

The order. Each step cancels the first arrow a -> b that is there, sorted by the degree of a from high to low, then by
the number of a, then by the number of b. Which generators are left depends on this order. How many are left in each
degree does not, as this is the dimension of the homology.

Cycles. The map g(z) = z - u^-1 d(z, b) a from the new complex to the old one is a chain map and a homotopy
equivalence. This is the change of basis in the proof of that lemma. So for each generator z that is left at the end,
the image r_z of z under all these maps is a cycle of the first complex, and the classes of the r_z are a basis of its
homology.
"""
from __future__ import annotations

from collections.abc import Mapping
from dataclasses import dataclass
from typing import NamedTuple

import sympy

Arrow = tuple[int, int]
Chain = dict[int, int]


class Change(NamedTuple):
    """An arrow that a step changes: its coefficients before and after the step, where 0 means that there is none."""
    source: int
    target: int
    before: int
    after: int


class Step(NamedTuple):
    """One step: the pair (a, b) that cancels, the coefficient u of its arrow, and the arrows between the other
    generators that change, sorted by their two numbers."""
    pair: Arrow
    unit: int
    changes: tuple[Change, ...]


@dataclass(frozen=True)
class Cancelling:
    """What cancel_pairs found. cycles[i] is the cycle of left[i], as pairs (number, coefficient) sorted by number."""
    steps: tuple[Step, ...]
    left: tuple[int, ...]
    cycles: tuple[tuple[tuple[int, int], ...], ...]


def balanced(value: int, p: int) -> int:
    """The integer c with c = value mod p and -p/2 < c <= p/2.

    >>> [balanced(value, 5) for value in range(5)], [balanced(value, 2) for value in range(2)]
    ([0, 1, 2, -2, -1], [0, 1])
    """
    rest = value % p
    return rest - p if 2 * rest > p else rest


def _check_complex(degrees: Mapping[int, int], arrows: Mapping[Arrow, int], p: int) -> None:
    """Raises ValueError if p is not a prime or this is not a chain complex."""
    if not sympy.isprime(p):
        raise ValueError(f"Cancelling pairs needs a field F_p, and {p} is not a prime")
    for x, y in arrows:
        if x not in degrees or y not in degrees:
            raise ValueError(f"The arrow {x} -> {y} has an end that is not a generator")
        if degrees[y] != degrees[x] - 1:
            raise ValueError(f"The arrow {x} -> {y} goes from degree {degrees[x]} to degree {degrees[y]}")
    square: dict[Arrow, int] = {}
    for (x, y), c in arrows.items():
        for z in degrees:
            if (y, z) in arrows:
                square[x, z] = square.get((x, z), 0) + c * arrows[y, z]
    for (x, z), c in square.items():
        if c % p:
            raise ValueError(f"This is not a complex: the differential of the differential of {x} contains {z}")


def cancel_one(arrows: Mapping[Arrow, int], pair: Arrow, p: int) -> tuple[Step, dict[Arrow, int]]:
    """Cancel the pair (a, b), whose arrow has to be there. Returns the step and the arrows after it. The coefficients
    in arrows have to be balanced and not 0, and those that are returned are so too."""
    a, b = pair
    unit = arrows[pair]
    inverse = pow(unit, -1, p)
    into_b = {x: c for (x, y), c in arrows.items() if y == b and x != a}
    from_a = {y: c for (x, y), c in arrows.items() if x == a and y != b}
    after = {arrow: c for arrow, c in arrows.items() if a not in arrow and b not in arrow}
    changes = []
    for z in sorted(into_b):
        for w in sorted(from_a):
            old = arrows.get((z, w), 0)
            new = balanced(old - into_b[z] * inverse * from_a[w], p)
            changes.append(Change(z, w, old, new))
            if new:
                after[z, w] = new
            else:
                del after[z, w]
    return Step(pair, unit, tuple(changes)), after


def _add_multiple(chain: Chain, factor: int, other: Mapping[int, int], p: int) -> Chain:
    """chain + factor * other, without the coefficients that are 0."""
    total = {x: balanced(chain.get(x, 0) + factor * other.get(x, 0), p) for x in chain.keys() | other.keys()}
    return {x: c for x, c in total.items() if c}


def cancel_pairs(degrees: Mapping[int, int], arrows: Mapping[Arrow, int], p: int) -> Cancelling:
    """Cancel pairs in the order of the module docstring until no arrow is left.

    :param degrees: {number of a generator: its degree}
    :param arrows: {(x, y): d(x, y)}, as integers, which are reduced mod p. Missing ones are 0
    :raises ValueError: if p is not a prime, if an arrow does not lower the degree by 1, or if d^2 is not 0

    >>> found = cancel_pairs({1: 0, 2: 0, 3: 1, 4: 1}, {(3, 1): 1, (3, 2): 1, (4, 1): 1, (4, 2): 1}, 2)
    >>> found.steps
    (Step(pair=(3, 1), unit=1, changes=(Change(source=4, target=2, before=1, after=0),)),)
    >>> found.left, found.cycles
    ((2, 4), (((2, 1),), ((3, 1), (4, 1))))
    """
    _check_complex(degrees, arrows, p)
    current = {arrow: balanced(c, p) for arrow, c in arrows.items() if c % p}
    cycles: dict[int, Chain] = {x: {x: 1} for x in degrees}
    steps = []
    while current:
        a, b = min(current, key=lambda arrow: (-degrees[arrow[0]], *arrow))
        step, following = cancel_one(current, (a, b), p)
        inverse = pow(step.unit, -1, p)
        cycle_of_a = cycles.pop(a)
        del cycles[b]
        for (z, y), c in current.items():
            if y == b and z != a:
                cycles[z] = _add_multiple(cycles[z], -inverse * c, cycle_of_a, p)
        steps.append(step)
        current = following
    left = tuple(sorted(cycles))
    return Cancelling(tuple(steps), left, tuple(tuple(sorted(cycles[z].items())) for z in left))
