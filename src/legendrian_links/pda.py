"""The differential of Avdek's planar diagram algebra (PDA, arXiv:2205.13031) by inscribing disks into PD(w).

A generator is an admissible cyclic word w = (k_0, ..., k_{l-1}) of Reeb chords: top(k_i) = bottom(k_{i+1}), indices
mod l, and the top components are distinct. Its planar diagram PD(w) is a polygon with a vertex at each letter. The
arc from k_i to k_{i+1} is arc i, and it lies on the component top(k_i) = bottom(k_{i+1}). Each component labels at
most one arc, since the top components are distinct.

A disk (corners counterclockwise) contributes to d(w) when it inscribes into PD(w):

- each boundary arc of the disk lies on the arc of PD(w) with the same component label,
- each positive corner is a letter of w, met in order around PD(w) (around a positive corner the boundary goes
  from bottom to top, as it does at a vertex of PD(w)),
- each negative corner c cuts off a region of PD(w): its boundary goes from arc top(c) across c to arc bottom(c),
  skipping the vertices in between, and
- going once around the disk goes once around PD(w).

Each region gives an output word: the negative chord followed by the vertices it skips. The term is the product of
these words, ordered by order_output_words.

For a partition of the link into sublinks (Avdek allows any), "component" above means the block of the partition:
arcs of PD(w) are labeled by blocks, and a word visits each block at most once as a top. The functions take the
block of each component as a dict `blocks` (component -> block), and None for the finest partition.

Words here are plain tuples. The functions only use chord.top_line_segment.knot_label and
chord.bottom_line_segment.knot_label, so they work for any objects with those attributes.
"""
from __future__ import annotations

from collections.abc import Callable
from typing import TYPE_CHECKING, Any

if TYPE_CHECKING:
    from legendrian_links.front import Chord


def top(chord: Chord, blocks: dict[int, int] | None = None) -> int:
    """The component of the chord's upper strand, or its block when blocks maps components to blocks."""
    label = chord.top_line_segment.knot_label
    assert label is not None
    return label if blocks is None else blocks[label]


def bottom(chord: Chord, blocks: dict[int, int] | None = None) -> int:
    """The component of the chord's lower strand, or its block when blocks maps components to blocks."""
    label = chord.bottom_line_segment.knot_label
    assert label is not None
    return label if blocks is None else blocks[label]


def order_output_words(regions: list[Any]) -> Any:
    """Avdek's rule (Def. 3.4 and 3.2.2): traverse the boundary of PD(w) from k_0 in the boundary orientation; each
    output word starts at its least letter in this traversal, and the words are multiplied in the order of their
    starting letters. So a word starts with its negative chord unless it contains k_0.

    :param regions: list of regions, each a list of (position, letter) in cyclic order around the region. The
        position of a letter is where it is met in the traversal: vertex k_i is at (i, 0, 0), and the j-th negative
        corner of the disk, sitting on arc i, is at (i, 1, j), between k_i and k_{i+1}.
    :return: tuple of output words, each a tuple of letters
    """
    words = []
    for region in regions:
        start = min(range(len(region)), key=lambda k: region[k][0])
        rotated = region[start:] + region[:start]
        words.append((rotated[0][0], tuple(letter for _, letter in rotated)))
    return tuple(word for _, word in sorted(words, key=lambda pair: pair[0]))


def inscribe(
    word: tuple[Chord, ...], corners: list[tuple[Chord, str]], blocks: dict[int, int] | None = None
) -> list[Any] | None:
    """Inscribe a disk into PD(word).

    :param word: tuple of chords, an admissible cyclic word
    :param corners: list of (chord, pos_neg) counterclockwise around the disk, pos_neg in {'+', '-'}
    :param blocks: the block of each component, or None for the finest partition
    :return: list of regions in the format of order_output_words, or None if the disk does not inscribe
    """
    length = len(word)
    arc_labels = [top(c, blocks) for c in word]
    arc_of_label = {label: i for i, label in enumerate(arc_labels)}
    positive = [k for k, (_, pn) in enumerate(corners) if pn == '+']
    if not positive:
        return None
    # Start at a positive corner
    corners = corners[positive[0]:] + corners[:positive[0]]
    first_chord = corners[0][0]
    if first_chord not in word:
        return None
    arc = word.index(first_chord)  # the disk leaves the first corner along arc `arc`
    progress = 0  # vertices of PD(w) passed
    regions: list[Any] = []
    for chord, pos_neg in corners[1:] + corners[:1]:
        if pos_neg == '+':
            # The next vertex of PD(w), reached along the arc labeled bottom(chord)
            next_vertex = (arc + 1) % length
            if arc_labels[arc] != bottom(chord, blocks) or word[next_vertex] is not chord:
                return None
            arc = next_vertex
            progress += 1
        else:
            if arc_labels[arc] != top(chord, blocks) or bottom(chord, blocks) not in arc_of_label:
                return None
            new_arc = arc_of_label[bottom(chord, blocks)]
            skipped = [(arc + k) % length for k in range(1, (new_arc - arc) % length + 1)]
            region = [((arc, 1, len(regions)), chord)] + [((i, 0, 0), word[i]) for i in skipped]
            regions.append(region)
            arc = new_arc
            progress += len(skipped)
        if progress > length:
            return None
    if progress != length:
        return None
    return regions


def disk_term(word: tuple[Chord, ...], corners: list[tuple[Chord, str]], blocks: dict[int, int] | None = None) -> Any:
    """The output words of a disk inscribed into PD(word), in order, or None if it does not inscribe.
    () means the disk has no negative corners and contributes 1."""
    regions = inscribe(word, corners, blocks)
    if regions is None:
        return None
    return order_output_words(regions)


def differential(
    words: list[tuple[Chord, ...]],
    disks: list[list[tuple[Chord, str]]],
    weights: list[tuple[int, ...]] | None = None,
    blocks: dict[int, int] | None = None,
) -> Any:
    """d(w) for each word, mod 2.

    :param words: iterable of tuples of chords, the generators
    :param disks: iterable of corner lists [(chord, pos_neg), ...], counterclockwise
    :param weights: optional list of hashable coefficients, one per disk, such as the exponents of the T variables
        of F[H1]. Defaults to () for every disk.
    :param blocks: the block of each component, or None for the finest partition
    :return: dict mapping each word to the set of its terms. A term is (weight, monomial), the monomial a tuple of
        words. A term appearing an even number of times cancels.
    """
    words = list(words)
    disks = list(disks)
    if weights is None:
        weights = [()] * len(disks)
    output: dict[tuple[Chord, ...], set[Any]] = {w: set() for w in words}
    words_with_chord: dict[Chord, list[tuple[Chord, ...]]] = {}
    for w in words:
        for chord in w:
            words_with_chord.setdefault(chord, []).append(w)
    for corners, weight in zip(disks, weights, strict=True):
        positive = [chord for chord, pn in corners if pn == '+']
        if not positive:
            continue
        for w in words_with_chord.get(positive[0], []):
            term = disk_term(w, corners, blocks)
            if term is not None:
                output[w] ^= {(weight, term)}
    return output


# --- Quotient algebras ---------------------------------------------------------------------------------------------

RSFT_ALGEBRAS = ('tensor', 'commutative', 'cyclic')


def canonical_rotation(word: tuple[Chord, ...], key: Callable) -> tuple[Chord, ...]:
    """The rotation of a cyclic word that is least under key applied letter by letter."""
    rotations = [word[k:] + word[:k] for k in range(len(word))]
    return min(rotations, key=lambda w: tuple(key(c) for c in w))


def to_algebra(terms: Any, algebra: str, letter_key: Callable) -> Any:
    """Project differentials onto a quotient of the tensor algebra T(V), mod 2.

    tensor: unchanged. commutative (PDA^com): forget the order of the words in each monomial; mod 2 this sorts
    the factors. cyclic (PDA^cyc): also forget the cyclic order of the letters in each word, so a generator is a
    rotation class, represented by its canonical rotation.

    :param terms: dict word -> set of terms (weight, monomial), as returned by differential
    :param algebra: one of RSFT_ALGEBRAS
    :param letter_key: sort key of letters. Factors are sorted by length, then letter by letter.
    :return: dict generator -> set of terms. For cyclic, the keys are the canonical rotations, and every
        rotation of a word must have the same image (ValueError otherwise).
    """
    if algebra not in RSFT_ALGEBRAS:
        raise ValueError(f"rsft_algebra must be one of {RSFT_ALGEBRAS}, not {algebra!r}")
    if algebra == 'tensor':
        return {w: set(t) for w, t in terms.items()}

    def word_key(word: tuple[Chord, ...]) -> tuple[int, tuple[Any, ...]]:
        return len(word), tuple(letter_key(c) for c in word)

    def canon(word: tuple[Chord, ...]) -> tuple[Chord, ...]:
        return canonical_rotation(word, letter_key) if algebra == 'cyclic' else word

    output: dict[Any, set[Any]] = {}
    for w, monomials in terms.items():
        image: set[Any] = set()
        for weight, m in monomials:
            image ^= {(weight, tuple(sorted((canon(f) for f in m), key=word_key)))}
        key = canon(w)
        if key in output and output[key] != image:
            raise ValueError(f"Rotations of {w} have different differentials in PDA^cyc")
        output[key] = image
    return output
