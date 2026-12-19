"""Builds the RSFT DGA of a plat diagram, whose generators are cyclic words of chords. PlatDiagram inherits these
methods; set_rsft is the entry point."""
from __future__ import annotations

import math
from collections.abc import Hashable, Sequence
from typing import TYPE_CHECKING, Any, Literal, overload

import sympy
from sympy import Expr

from . import algebra, pda, utils
from .algebra.linear import prod
from .generators import RSFTGenerator

if TYPE_CHECKING:

    from legendrian_links.disks import Disk
    from legendrian_links.front import CappingPath, Chord

LOG = utils.get_logger(__name__)


def is_nonrepeating(array: Sequence[Hashable]) -> bool:
    """Are the elements of a list or tuple (of hashable items) all different?

    :param array: list
    :return: Bool
    """
    return len(set(array)) == len(array)


def rotate[T](array: list[T], n: int) -> list[T]:
    """Rotates a tuple so that the nth entry is in the 0th slot
    rotate([0, 1, 2, 3, 4], 2) = [2, 3, 4, 0, 1]

    :param array: list
    :param n: how many times to rotate
    :return: list
    """
    n %= len(array)
    return array[n:] + array[:n]


class DiskExtension:
    """Extension of a holomorphic disk obtained by attaching RSFT generators to negative punctures"""

    def __init__(self, disk: Disk, output_gens: list[Any] | None = None) -> None:
        """
        :param disk: Disk instance
        :param output_gens: list of RSFT generators
        """
        if output_gens is None:
            output_gens = []
        self.disk = disk
        self.output_gens = output_gens
        self._set_disk_asymptotics()
        self._set_asymptotics()
        self._set_first_neg_chord()

    def positive(self) -> bool:
        """Does the extended disk have no negative punctures left?"""
        return self.n_neg_punctures == 0

    def partially_admissible(self) -> bool:
        """False if two consecutive positive punctures are not composable or if the positive punctures reach the
        same component twice."""
        to_knot_labels = []
        for i in range(len(self.asymptotics)):
            j = (i + 1) % len(self.asymptotics)
            current_a = self.asymptotics[i]
            next_a = self.asymptotics[j]
            if current_a['pos_neg'] == '+':
                current_to_label = current_a['to_knot_label']
                to_knot_labels.append(current_to_label)
                # False if consecutive positive punctures are not composable
                if next_a['pos_neg'] == '+' and current_to_label != next_a['from_knot_label']:
                    return False
        return is_nonrepeating(to_knot_labels)

    def get_word(self) -> list[Chord]:
        """The chords at the punctures of the extended disk, in order."""
        return [a['chord'] for a in self.asymptotics]

    def _set_disk_asymptotics(self) -> None:
        """The punctures of the original disk, with sign and the components at the top and bottom of each chord."""
        self.disk_asymptotics: list[dict[str, Any]] = [
            {
                'chord': dc.chord,
                'pos_neg': dc.pos_neg,
                'to_knot_label': dc.chord.top_line_segment.knot_label,
                'from_knot_label': dc.chord.bottom_line_segment.knot_label
            }
            for dc in self.disk.disk_corners
        ]
        self.disk_n_neg_punctures = len([a for a in self.disk_asymptotics if a['pos_neg'] == '-'])

    def _set_asymptotics(self) -> None:
        """Replace each negative puncture that starts an output generator's word by positive punctures at the rest
        of that word, using the output generators in order."""
        asymptotics: list[dict[str, Any]] = []
        temp_output_words = [g.word for g in self.output_gens]
        for a in self.disk_asymptotics:
            if a['pos_neg'] == '+':
                asymptotics.append(a)
            else:
                if a['chord'] in [w[0] for w in temp_output_words]:
                    new_word = next(w for w in temp_output_words if w[0] == a['chord'])
                    asymptotics.extend({
                        'chord': chord,
                        'pos_neg': '+',
                        'to_knot_label': chord.top_line_segment.knot_label,
                        'from_knot_label': chord.bottom_line_segment.knot_label
                    } for chord in new_word[1:])
                    temp_output_words = temp_output_words[1:]
                else:
                    asymptotics.append(a)
        self.asymptotics = asymptotics
        self.n_neg_punctures = len([a for a in self.asymptotics if a['pos_neg']=='-'])

    def _set_first_neg_chord(self) -> None:
        """Index and chord of the first negative puncture left, or None if there is none."""
        if self.positive():
            self.first_neg_index = None
            self.first_neg_chord = None
            return
        for i in range(len(self.asymptotics)):
            a = self.asymptotics[i]
            if a['pos_neg'] == '-':
                self.first_neg_index = i
                self.first_neg_chord = a['chord']
                return


RSFT_METHODS = ('pda', 'legacy')

# Why set_rsft refuses diagrams with 1-handles. Avdek's planar diagram algebra (arXiv:2205.13031) is defined for
# contactizations R x W, and #^k(S^1 x S^2) is not one; Ekholm and Ng (arXiv:1307.8436) treat 1-handles only for LCH,
# whose disks have one positive corner. The web app shows this message as a note.
RSFT_ONE_HANDLES_MESSAGE = (
    "RSFT is not defined for links in #^k(S^1 x S^2) (plats with 1-handles): no published construction covers disks "
    "through a 1-handle. LCH, augmentations, rulings and symplectic homology do take 1-handles.")


class RSFTMixin:
    """RSFT methods of PlatDiagram. They use the diagram's chords, knots, capping paths and disks.

    The differential is computed by one of two methods. 'pda' (default) inscribes each disk into the planar
    diagram PD(w) of each word, in pda.py. 'legacy' is the original extension of disks by words at their negative
    punctures, kept for comparison. Both give the differential in the tensor algebra T(V), mod 2, which is then
    projected onto the algebra chosen by rsft_algebra (see pda.to_algebra).
    """

    if TYPE_CHECKING:
        # Set or defined by PlatDiagram and LCHMixin.
        knots: list[dict[str, Any]]
        chords: list[Chord]
        disks: list[Disk]
        rsft_partition: list[list[int]] | None
        composable_admissible_words: list[list[list[Chord]]] | None
        rsft_dga: algebra.DGA | None
        composable_pairs: list[tuple[Chord, Chord]]
        aug_fill_na: int | None
        spec_poly: bool
        lin_only: bool

        def get_capping_path(self, start_chord: Chord, end_chord: Chord) -> CappingPath: ...
        def _ensure_capping_paths(self) -> None: ...
        def get_disk_base_point_exponents(self, disk: Disk) -> list[int]: ...
        def has_one_handles(self) -> bool: ...

    @overload
    def get_rsft_generator_from_word(
        self, word: Sequence[Chord], raise_if_not_found: Literal[True] = True
    ) -> RSFTGenerator: ...

    @overload
    def get_rsft_generator_from_word(self, word: Sequence[Chord], raise_if_not_found: bool) -> RSFTGenerator | None: ...

    def get_rsft_generator_from_word(
        self, word: Sequence[Chord], raise_if_not_found: bool = True
    ) -> RSFTGenerator | None:
        """The RSFT generator for a word of chords; ValueError if there is none, unless raise_if_not_found is False."""
        generator = self._rsft_generators_by_word.get(tuple(word))
        if generator is None and raise_if_not_found:
            raise ValueError(f"No RSFT generator found matching word {word}")
        return generator

    def word_is_admissible(self, word: list[Chord], cyclic: bool = True) -> bool:
        """Returns True / False for if the word of chords is `admissible`. This means that each pair of chords is
        composable and that the endpoints of chords hit each block of the partition (each knot, for the finest
        partition) at most once.

        :param word: list of chords
        :param cyclic: Are we requiring that word[-1] is composable with word[0]?
        :return: Boolean
        """
        if len(word) == 1:
            return self.rsft_composable(word[0], word[0]) if cyclic else True
        output = all(self.rsft_composable(word[i], word[i + 1]) for i in range(len(word) - 1))
        output &= is_nonrepeating([pda.top(c, self.rsft_blocks()) for c in word])
        if not cyclic:
            return output
        return output and self.rsft_composable(word[-1], word[0])

    def rsft_blocks(self) -> dict[int, int] | None:
        """The block of each component in the partition of the link used by RSFT, as a dict, or None for the
        finest partition (each component its own block)."""
        partition = getattr(self, 'rsft_partition', None)
        if partition is None:
            return None
        return {component: b for b, block in enumerate(partition) for component in block}

    def rsft_composable(self, chord_1: Chord, chord_2: Chord) -> bool:
        """chord_1 then chord_2 is composable: chord_1 ends on the block where chord_2 starts. For the finest
        partition these are the composable_pairs."""
        blocks = self.rsft_blocks()
        if blocks is None:
            return (chord_1, chord_2) in self._composable_pair_set()
        return pda.top(chord_1, blocks) == pda.bottom(chord_2, blocks)

    def _composable_pair_set(self) -> set[tuple[Chord, Chord]]:
        """composable_pairs as a set, for fast membership tests. Rebuilt if composable_pairs changes."""
        cached = getattr(self, '_composable_pairs_cache', None)
        if cached is None or cached[0] is not self.composable_pairs:
            cached = (self.composable_pairs, set(self.composable_pairs))
            self._composable_pairs_cache = cached
        return cached[1]

    def set_rsft_partition(self, partition: list[list[int]] | None) -> None:
        """Check and store a partition of the components (a list of lists of component indices covering each
        component once), or None for the finest partition. The words of set_rsft are recomputed."""
        if partition is not None:
            partition = [sorted(int(c) for c in block) for block in partition]
            flat = sorted(c for block in partition for c in block)
            if flat != list(range(len(self.knots))) or any(not block for block in partition):
                raise ValueError(f"rsft_partition must split the components 0 to {len(self.knots) - 1} into nonempty "
                                 f"blocks, each component once, not {partition}")
            partition = None if len(partition) == len(self.knots) else sorted(partition)
        if partition != getattr(self, 'rsft_partition', None):
            self.composable_admissible_words = None
        self.rsft_partition = partition

    def _check_rsft_is_defined(self) -> None:
        """NotImplementedError for a diagram with 1-handles, where RSFT is not defined (RSFT_ONE_HANDLES_MESSAGE)."""
        if self.has_one_handles():
            raise NotImplementedError(RSFT_ONE_HANDLES_MESSAGE)

    def _set_rsft_grading_mod(self, h1_coefficients: bool = False) -> None:
        """Gradings of words come from Maslov potentials (see rsft_word_grading), which jump by -2 rot_j at the
        base point of component j. So they are well defined in Z/(2 gcd of the rotation numbers), which is Z when
        every rot is 0, and in Z when the T_j variables of F[H1] coefficients carry the jumps (|T_j| = -2 rot_j)."""
        self._check_rsft_is_defined()
        if h1_coefficients:
            self.rsft_grading_mod = 0
        else:
            self.rsft_grading_mod = 2 * math.gcd(*[abs(k['rot']) for k in self.knots])

    def rsft_word_grading(self, word: list[Chord]) -> int:
        """|w| = sum over letters of (mu(top) - mu(bottom)) + len(w) - 1, with mu the Maslov potentials. This is
        Avdek's |w| = n - 3 + l + Mas(w) in the code's conventions (n = 2), checked against capping paths in the
        tests when every rotation number is 0."""
        total = len(word) - 1
        for c in word:
            top, bottom = c.top_line_segment.maslov_potential, c.bottom_line_segment.maslov_potential
            assert top is not None and bottom is not None
            total += top - bottom
        return total

    @utils.log_start_stop
    def _set_composable_admissible_words(self) -> None:
        """Store all composable admissible (not necessarily cyclic) words in memory for lookup access"""
        # length 1 composable words
        composable_admissible_words = [[[chord] for chord in self.chords]]
        # dynamic algo to find words of length n from words of length n-1
        partition = self.rsft_partition if self.rsft_blocks() is not None else None
        n_blocks = len(self.knots) if partition is None else len(partition)
        for _ in range(2, n_blocks + 1):
            largest_length_words = composable_admissible_words[-1]
            new_words = [
                word + [chord] for word in largest_length_words for chord in self.chords
                if self.rsft_composable(word[-1], chord)]
            # filter on admissibility
            new_words = [word for word in new_words if self.word_is_admissible(word, cyclic=False)]
            composable_admissible_words.append(new_words)
        self.composable_admissible_words = composable_admissible_words

    @utils.log_start_stop
    def _set_rsft_generators(self) -> None:
        """Cyclic words among the composable admissible words, graded by rsft_word_grading mod rsft_grading_mod."""
        if getattr(self, "rsft_grading_mod", None) is None:
            self._set_rsft_grading_mod()
        assert self.composable_admissible_words is not None  # set by set_rsft before the generators
        self.rsft_generators = [
            RSFTGenerator(word=w, grading_mod=self.rsft_grading_mod, grading=self.rsft_word_grading(w))
            for words in self.composable_admissible_words for w in words if self.rsft_composable(w[-1], w[0])]
        self._rsft_generators_by_word = {tuple(g.word): g for g in self.rsft_generators}

    def rsft_capping_path_grading(self, generator: RSFTGenerator) -> Expr:
        """Grading of a word from capping paths along the orientation (the original definition), in Z. Only
        meaningful when every rotation number is 0; kept to check rsft_word_grading."""
        self._check_rsft_is_defined()
        self._ensure_capping_paths()
        w = generator.word
        capping_paths = [self.get_capping_path(w[i], w[(i + 1) % len(w)]) for i in range(len(w))]
        return RSFTGenerator(word=w, grading_mod=0, capping_paths=capping_paths).grading

    def _rsft_disk_corners(self) -> list[list[tuple[Chord, str]]]:
        """Corner lists [(chord, pos_neg), ...] of the disks, counterclockwise, cached."""
        cached = getattr(self, '_rsft_disk_corners_cache', None)
        if cached is None or cached[0] is not self.disks:
            corners = [[(dc.chord, dc.pos_neg) for dc in d.disk_corners] for d in self.disks]
            cached = (self.disks, corners)
            self._rsft_disk_corners_cache = cached
        return cached[1]

    def _rsft_disk_weights(self, h1_coefficients: bool) -> list[tuple[int, ...]]:
        """Coefficient of each disk: the exponents of T_0, ..., T_{n-1}, the signed number of times its boundary
        passes each component's base point (the same base points as the t_j of LCH). () without coefficients."""
        if not h1_coefficients:
            return [()] * len(self.disks)
        return [tuple(self.get_disk_base_point_exponents(d)) for d in self.disks]

    @utils.log_start_stop
    def _rsft_terms_pda(self, h1_coefficients: bool = False) -> Any:
        """Differential in T(V) mod 2 by inscription: dict word -> set of terms (weight, monomial), the monomial a
        tuple of words and the weight the exponents of the T variables (or ())."""
        words = [tuple(g.word) for g in self.rsft_generators]
        return pda.differential(words, self._rsft_disk_corners(), weights=self._rsft_disk_weights(h1_coefficients),
                                blocks=self.rsft_blocks())

    @utils.log_start_stop
    def _rsft_terms_legacy(self) -> Any:
        """Differential in T(V) mod 2 by the original method, in the same format as _rsft_terms_pda (no T)."""
        symbol_to_word = {g.symbol: tuple(g.word) for g in self.rsft_generators}
        output = {}
        for g, expr in self._legacy_rsft_differentials().items():
            terms: set[Any] = set()
            for term in sympy.Add.make_args(sympy.expand(sympy.sympify(expr))):
                if term == 0:
                    continue
                coeff, factors = term.as_coeff_mul()
                monomial = []
                for f in factors:
                    base, exp = f.as_base_exp()
                    monomial += [symbol_to_word[base]] * int(exp)
                if int(coeff) % 2:
                    terms ^= {((), tuple(monomial))}
            output[tuple(g.word)] = terms
        return output

    @utils.log_start_stop
    def _set_rsft_dga(
        self,
        lazy_augs: bool = False,
        lazy_bilin: bool = False,
        method: str = 'pda',
        rsft_algebra: str = 'commutative',
        h1_coefficients: bool = False,
    ) -> None:
        """Build self.rsft_dga, with self.rsft_terms the differential in T(V) and self.rsft_algebra_terms its image in
        the chosen algebra, both as dicts word -> set of terms (see _rsft_terms_pda).

        With h1_coefficients the coefficients are F[H1] = F[T_0^{+-1}, ..., T_{n-1}^{+-1}], with commuting symbols
        self.rsft_t_symbols of degree -2 rot_j. Augmentations and (bi)linearized homology set every T_j = 1."""
        if method not in RSFT_METHODS:
            raise ValueError(f"method must be one of {RSFT_METHODS}, not {method!r}")
        if h1_coefficients and method != 'pda':
            raise ValueError("F[H1] coefficients are only computed by method='pda'")
        if self.rsft_blocks() is not None and method != 'pda':
            raise ValueError("Partitions other than the finest are only computed by method='pda'")
        self.rsft_method = method
        self.rsft_algebra = rsft_algebra
        self.rsft_h1_coefficients = h1_coefficients
        self.rsft_t_symbols = [sympy.Symbol(f"T_{j}") for j in range(len(self.knots))] if h1_coefficients else []
        self.rsft_terms = self._rsft_terms_pda(h1_coefficients) if method == 'pda' else self._rsft_terms_legacy()
        self.rsft_algebra_terms = pda.to_algebra(self.rsft_terms, rsft_algebra, letter_key=lambda c: c.x)
        generators = [self.get_rsft_generator_from_word(w) for w in self.rsft_algebra_terms]
        symbols = {tuple(g.word): g.symbol for g in generators}

        def coefficient(weight: Sequence[int]) -> Expr:
            """The monomial in the T symbols with exponents given by an H1 weight."""
            return prod([t ** e for t, e in zip(self.rsft_t_symbols, weight, strict=False) if e != 0])

        # Coefficients are Z/2 on purpose: orientation signs for RSFT are not worked out yet (see the README to-do
        # list), so coeff_mod is fixed at 2 here and below.
        rsft_del = {
            symbols[w]: algebra.Differential(
                sympy.Add(*[coefficient(weight) * prod([symbols[f] for f in m])
                            for weight, m in sorted(terms, key=str)]),
                coeff_mod=2)
            for w, terms in self.rsft_algebra_terms.items()
        }
        self.rsft_dga = algebra.DGA(
            gradings={g.symbol: g.grading for g in generators},
            differentials=rsft_del,
            filtration_levels={g.symbol: g.filtration_level for g in generators},
            coeff_mod=2,
            grading_mod=self.rsft_grading_mod,
            lazy_augs=lazy_augs,
            lazy_bilin=lazy_bilin,
            aug_fill_na=self.aug_fill_na,
            spec_poly=self.spec_poly,
            lin_only=self.lin_only,
            commutative=rsft_algebra != 'tensor',
            coefficient_subs=dict.fromkeys(self.rsft_t_symbols, 1),
            coefficient_gradings={t: k['maslov_mismatch']
                                  for t, k in zip(self.rsft_t_symbols, self.knots, strict=False)},
        )

    def _legacy_rsft_differentials(self) -> dict[RSFTGenerator, Expr | int]:
        """The original computation: extend each disk by words at its negative punctures. Returns a dict mapping
        each generator to its differential as a sympy expression in non-commuting symbols."""
        disks = self.disks
        rsft_del = dict.fromkeys(self.rsft_generators, 0)

        for d in disks:
            # Create a list of possible extensions to cyclic words of chords
            # while keeping track of the words we use to extend.
            extensions = [DiskExtension(d, output_gens=[])]
            while not all(de.positive() for de in extensions):
                updated_extensions = []
                for ext in extensions:
                    if ext.partially_admissible():
                        if ext.positive():
                            updated_extensions.append(ext)
                        else:
                            new_generators = [
                                g for g in self.rsft_generators
                                if g.word[0] == ext.first_neg_chord
                            ]
                            for new_gen in new_generators:
                                new_ext = DiskExtension(d, output_gens=ext.output_gens + [new_gen])
                                updated_extensions.append(new_ext)
                extensions = [ext for ext in updated_extensions if ext.partially_admissible()]
            # Now filter for those extensions which are RSFT generators
            extensions = [
                ext for ext in extensions
                if self.get_rsft_generator_from_word(ext.get_word(), raise_if_not_found=False) is not None
            ]
            # At this point we have all extensions of the disk to cyclic words of chords.
            # Now we want to cyclically rotate the input words in all possible ways
            # and add these to our differentials.
            for ext in extensions:
                for i in range(len(ext.asymptotics)):
                    input_word = rotate([a['chord'] for a in ext.asymptotics], i)
                    first_input_chord = input_word[0]
                    input_generator = self.get_rsft_generator_from_word(input_word)
                    if len(ext.output_gens) == 0:
                        # if there are no negative chords, then we contribute 1 to the differential
                        rsft_del[input_generator] += 1
                    else:
                        if first_input_chord in [a['chord'] for a in ext.disk_asymptotics if a['pos_neg'] == '+']:
                            # if the first chord of the input word is in the holo disk,
                            # get the appropriate order
                            index_in_jdisk = [a['chord'] for a in ext.disk_asymptotics].index(first_input_chord)
                            next_negative_puncture_index = index_in_jdisk
                            while ext.disk_asymptotics[next_negative_puncture_index]['pos_neg'] == '+':
                                next_negative_puncture_index += 1
                                next_negative_puncture_index %= len(ext.disk.disk_corners)
                            next_negative_chord = ext.disk_asymptotics[next_negative_puncture_index]['chord']
                            # Here we use the fact that in a plat diagram, each chord can appear at most once
                            # at a negative puncture of an index one disk.
                            output_w_next_neg = next(g for g in ext.output_gens if next_negative_chord in g.word)
                            index_of_first_output_gen = ext.output_gens.index(output_w_next_neg)
                            output_gens = rotate(ext.output_gens, index_of_first_output_gen)
                        else:
                            # if the first chord in the input word is in one of the output words...
                            first_output_gen = next(g for g in ext.output_gens if first_input_chord in g.word)
                            index_of_first_output_gen = ext.output_gens.index(first_output_gen)
                            output_words = rotate([g.word for g in ext.output_gens], index_of_first_output_gen)
                            # rotate the first output word so that the first_input_chord leads
                            first_output_word = output_words[0]
                            index_of_chord_in_first_word = first_output_word.index(first_input_chord)
                            first_output_word = rotate(first_output_word, index_of_chord_in_first_word)
                            output_words[0] = first_output_word
                            output_gens = [self.get_rsft_generator_from_word(w) for w in output_words]
                        output_symbols = [g.symbol for g in output_gens]
                        output_monomial = prod(output_symbols)
                        rsft_del[input_generator] += output_monomial
        return rsft_del
