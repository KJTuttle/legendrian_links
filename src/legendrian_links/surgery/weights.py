"""Positive integer action weights for a quiver DGA, with every word of the differential of c lighter than c.

Plats carry no true chord lengths, so these weights are combinatorial: enough for the truncation of the cyclic complex,
but barcodes built from them are not Legendrian invariants.
"""
from __future__ import annotations

from collections.abc import Sequence
from typing import TYPE_CHECKING, Any

if TYPE_CHECKING:
    from legendrian_links.surgery.quiver_dga import QuiverDGA


class NotActionDecreasing(ValueError):
    """The differential has a cycle of generators, each appearing in the differential of the previous one."""


def word_weight(weights: Any, word: tuple[int, ...]) -> int:
    """The action weight of a word: the sum of its letters' weights."""
    return sum(weights[c] for c in word)


def action_weights(dga: QuiverDGA) -> tuple[int, ...]:
    """The pointwise smallest positive integers w with w(c) >= 1 + w(word) for every word of d(c), where w(word) is
    the sum over its letters and the constant word has weight 0.

    :raises NotActionDecreasing: naming a cycle, when no such weights exist
    """
    return least_weights_above(dga, [1] * len(dga.generators))[0]


def checked_weights(dga: QuiverDGA, weights: Sequence[int] | None) -> tuple[int, ...]:
    """The weights a complex of words should use: the least ones (action_weights) when `weights` is None, and otherwise
    `weights`, once they are known to filter it.

    :raises ValueError: unless every weight is at least 1 and w(c) >= 1 + w(word) for every word of d(c)
    """
    if weights is None:
        return action_weights(dga)
    if any(w < 1 for w in weights):
        raise ValueError("every generator needs action weight >= 1")
    least, kept = least_weights_above(dga, list(weights))
    if not kept:
        too_light = [g.name for g, w, needed in zip(dga.generators, weights, least, strict=True) if w < needed]
        raise ValueError("the weights do not make the differential lower the weight: they are too small on "
                         f"{', '.join(too_light)}")
    return tuple(weights)


def least_weights_above(dga: QuiverDGA, initial: list[Any]) -> Any:
    """The pointwise smallest integers w >= `initial` with w(c) >= 1 + w(word) for every word of d(c). Returns
    (weights, kept), kept being True when `initial` already has this property.

    Each round raises w(c) to 1 + max w(word) for every c, carrying the constraints one more step down every chain
    c -> (letter of d c) -> ...; without a cycle these chains have fewer than n steps, so nothing changes after n
    rounds.

    :raises NotActionDecreasing: naming a cycle, when no such weights exist
    """
    n = len(dga.generators)
    w = list(initial)
    kept = True
    for _ in range(n + 1):
        changed = False
        for c in range(n):
            need = 1 + max([word_weight(w, word) for _, word in dga.differential[c]] + [0])
            if need > w[c]:
                w[c] = need
                changed = True
                kept = False
        if not changed:
            return tuple(w), kept
    raise NotActionDecreasing(f"the differential is not action-decreasing: {_find_cycle(dga)}")


def _find_cycle(dga: QuiverDGA) -> str:
    """A cycle c_1 -> c_2 -> ... -> c_1, where c_{i+1} appears in d(c_i), as a string of names."""
    n = len(dga.generators)
    edges = [sorted({letter for _, word in dga.differential[c] for letter in word}) for c in range(n)]
    state = [0] * n          # 0 unvisited, 1 on the stack, 2 done
    stack = []

    def visit(c: int) -> list[int] | None:
        state[c] = 1
        stack.append(c)
        for e in edges[c]:
            if state[e] == 1:
                return stack[stack.index(e):] + [e]
            if state[e] == 0:
                found = visit(e)
                if found:
                    return found
        stack.pop()
        state[c] = 2
        return None

    for c in range(n):
        if state[c] == 0:
            found = visit(c)
            if found:
                return ' -> '.join(dga.generators[i].name for i in found)
    return 'no cycle found'
