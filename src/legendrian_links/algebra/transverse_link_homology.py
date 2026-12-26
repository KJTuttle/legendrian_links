"""The components of the closure of a braid, for transverse links.

A braid on n strands is a word of nonzero integers, k for sigma_k and -k for its inverse, read from left to right, as in
transverse_homology.py. transverse.py has the braids and transverse_links.py the functions for users.

The strands are numbered from the top at the left edge. The components of the closure are numbered from 0 by their first
strands: component 0 has the first strand, component 1 the first strand that is not in component 0, and so on.
"""
from __future__ import annotations

from collections.abc import Sequence


def labels_after(labels: Sequence[int], word: Sequence[int]) -> list[int]:
    """Labels of the strands from the top at the left edge, carried along the strands to the right edge."""
    moved = list(labels)
    for k in map(abs, word):
        moved[k - 1], moved[k] = moved[k], moved[k - 1]
    return moved


def strand_components(n: int, word: Sequence[int]) -> list[int]:
    """The component of each strand of a braid on n strands."""
    ends = labels_after(range(n), word)    # the closure joins the strand ends[i] to the strand i
    components: dict[int, int] = {}
    n_components = 0
    for first in range(n):
        if first in components:
            continue
        strand = first
        while strand not in components:
            components[strand] = n_components
            strand = ends[strand]
        n_components += 1
    return [components[strand] for strand in range(n)]


def crossing_signs(n: int, word: Sequence[int]) -> list[list[int]]:
    """The symmetric matrix of the sums of the signs of the crossings of two components, with the crossings of a
    component with itself on the diagonal."""
    labels = strand_components(n, word)
    n_components = max(labels) + 1
    signs = [[0] * n_components for _ in range(n_components)]
    for k in word:
        place, sign = abs(k), 1 if k > 0 else -1
        a, b = labels[place - 1], labels[place]
        signs[a][b] += sign
        if a != b:
            signs[b][a] += sign
        labels[place - 1], labels[place] = b, a
    return signs
