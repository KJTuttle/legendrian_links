"""Builds the RSFT DGA of a plat diagram, whose generators are cyclic words of chords. PlatDiagram inherits these
methods; set_rsft is the entry point."""
import sympy
from . import algebra, pda, utils
from .algebra.linear import prod
from .generators import RSFTGenerator


LOG = utils.get_logger(__name__)


def is_nonrepeating(array):
    """Are the elements in a tuple unique? Will have to do this over and over...
    Faster and less memory expensive than `len(set(tuple)) == len(tuple)` for large arrays

    :param array: list
    :return: Bool
    """
    known = []
    while len(array) > 0:
        if array[0] in known:
            return False
        else:
            known.append(array[0])
            array = array[1:]
    return True


def rotate(array, n):
    """Rotates a tuple so that the nth entry is in the 0th slot
    rotate([0, 1, 2, 3, 4], 2) = [2, 3, 4, 0, 1]

    :param array: list
    :param n: how many times to rotate
    :return: list
    """
    n %= len(array)
    return array[n:] + array[:n]


class DiskExtension(object):
    """Extension of a holomorphic disk obtained by attaching RSFT generators to negative punctures"""

    def __init__(self, disk, output_gens=None):
        """
        :param disk: Disk instance
        :param gens: list of RSFT generators
        """
        if output_gens is None:
            output_gens = []
        self.disk = disk
        self.output_gens = output_gens
        self._set_disk_asymptotics()
        self._set_asymptotics()
        self._set_first_neg_chord()

    def positive(self):
        return self.n_neg_punctures == 0

    def partially_admissible(self):
        to_knot_labels = []
        for i in range(len(self.asymptotics)):
            j = (i + 1) % len(self.asymptotics)
            current_a = self.asymptotics[i]
            next_a = self.asymptotics[j]
            if current_a['pos_neg'] == '+':
                current_to_label = current_a['to_knot_label']
                to_knot_labels.append(current_to_label)
                if next_a['pos_neg'] == '+':
                    # False if consecutive positive punctures are not composable
                    if current_to_label != next_a['from_knot_label']:
                        return False
        return is_nonrepeating(to_knot_labels)

    def get_word(self):
        return [a['chord'] for a in self.asymptotics]

    def _set_disk_asymptotics(self):
        self.disk_asymptotics = [
            {
                'chord': dc.chord,
                'pos_neg': dc.pos_neg,
                'to_knot_label': dc.chord.top_line_segment.knot_label,
                'from_knot_label': dc.chord.bottom_line_segment.knot_label
            }
            for dc in self.disk.disk_corners
        ]
        self.disk_n_neg_punctures = len([a for a in self.disk_asymptotics if a['pos_neg'] == '-'])

    def _set_asymptotics(self):
        asymptotics = []
        temp_output_words = [g.word for g in self.output_gens]
        for a in self.disk_asymptotics:
            if a['pos_neg'] == '+':
                asymptotics.append(a)
            else:
                if a['chord'] in [w[0] for w in temp_output_words]:
                    new_word = [w for w in temp_output_words if w[0] == a['chord']][0]
                    for chord in new_word[1:]:
                        asymptotics.append({
                            'chord': chord,
                            'pos_neg': '+',
                            'to_knot_label': chord.top_line_segment.knot_label,
                            'from_knot_label': chord.bottom_line_segment.knot_label
                        })
                    temp_output_words = temp_output_words[1:]
                else:
                    asymptotics.append(a)
        self.asymptotics = asymptotics
        self.n_neg_punctures = len([a for a in self.asymptotics if a['pos_neg']=='-'])

    def _set_first_neg_chord(self):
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


class RSFTMixin(object):
    """RSFT methods of PlatDiagram. They use the diagram's chords, knots, capping paths and disks.

    The differential is computed by one of two methods. 'pda' (default) inscribes each disk into the planar
    diagram PD(w) of each word, in pda.py. 'legacy' is the original extension of disks by words at their negative
    punctures, kept for comparison. Both give the differential in the tensor algebra T(V), mod 2, which is then
    projected onto the algebra chosen by rsft_algebra (see pda.to_algebra).
    """

    def get_rsft_generator_from_word(self, word, raise_if_not_found=True):
        generator = self._rsft_generators_by_word.get(tuple(word))
        if generator is None and raise_if_not_found:
            raise ValueError(f"No RSFT generator found matching word {word}")
        return generator

    def word_is_admissible(self, word, cyclic=True):
        """Returns True / False for if the word of chords is `admissible`. This means that each pair of chords is
        composable and that the endpoints of chords hit eat knot at most once.

        :param word: list of chords
        :param cyclic: Are we requiring that word[-1] is composable with word[0]?
        :return: Boolean
        """
        pairs = self._composable_pair_set()
        if len(word) == 1:
            if cyclic:
                return (word[0], word[0]) in pairs
            else:
                return True
        else:
            output = True
            output &= all([(word[i], word[i+1]) in pairs for i in range(len(word) - 1)])
            endpoint_labels = [c.top_line_segment.knot_label for c in word]
            output &= is_nonrepeating(endpoint_labels)
            if not cyclic:
                return output
            output &= (word[-1], word[0]) in pairs
            return output

    def _composable_pair_set(self):
        """composable_pairs as a set, for fast membership tests. Rebuilt if composable_pairs changes."""
        cached = getattr(self, '_composable_pairs_cache', None)
        if cached is None or cached[0] is not self.composable_pairs:
            cached = (self.composable_pairs, set(self.composable_pairs))
            self._composable_pairs_cache = cached
        return cached[1]

    def _set_rsft_grading_mod(self):
        """Only use Z gradings if all knot components have rot=0. This can be improved.
        rot is None (undefined) when there are one handles, so we fall back to Z/2 gradings."""
        if all([k['rot'] is not None and k['rot'] == 0 for k in self.knots]):
            self.rsft_grading_mod = 0
        else:
            self.rsft_grading_mod = 2

    @utils.log_start_stop
    def _set_composable_admissible_words(self):
        """Store all composable admissible (not necessarily cyclic) words in memory for lookup access"""
        # length 1 composable words
        composable_admissible_words = [[[chord] for chord in self.chords]]
        # dynamic algo to find words of length n from words of length n-1
        for _ in range(2, len(self.knots)+1):
            largest_length_words = composable_admissible_words[-1]
            new_words = [
                word + [chord] for word in largest_length_words for chord in self.chords
                if word[-1].is_composable_with(chord)]
            # filter on admissibility
            new_words = [word for word in new_words if self.word_is_admissible(word, cyclic=False)]
            composable_admissible_words.append(new_words)
        self.composable_admissible_words = composable_admissible_words

    @utils.log_start_stop
    def _set_rsft_generators(self):
        # Only build capping paths if RSFT is Z-graded
        if getattr(self, "rsft_grading_mod", None) is None:
            self._set_rsft_grading_mod()
        if self.rsft_grading_mod == 0:
            self._ensure_capping_paths()

        cyclic_composable_admissible_words = []
        for wl in range(len(self.composable_admissible_words)):
            for w in self.composable_admissible_words[wl]:
                if w[-1].is_composable_with(w[0]):
                    capping_paths = None
                    if self.rsft_grading_mod == 0:
                        if len(w) == 1:
                            capping_paths = [self.get_capping_path(w[0], w[0])]
                        else:
                            capping_paths = [self.get_capping_path(w[i], w[i+1]) for i in range(len(w) - 1)]
                            capping_paths.append(self.get_capping_path(w[-1], w[0]))
                    cyclic_composable_admissible_words.append(
                        RSFTGenerator(word=w, grading_mod=self.rsft_grading_mod, capping_paths=capping_paths)
                    )
        self.rsft_generators = cyclic_composable_admissible_words
        self._rsft_generators_by_word = {tuple(g.word): g for g in self.rsft_generators}

    def _rsft_disk_corners(self):
        """Corner lists [(chord, pos_neg), ...] of the disks, counterclockwise, cached."""
        cached = getattr(self, '_rsft_disk_corners_cache', None)
        if cached is None or cached[0] is not self.disks:
            corners = [[(dc.chord, dc.pos_neg) for dc in d.disk_corners] for d in self.disks]
            cached = (self.disks, corners)
            self._rsft_disk_corners_cache = cached
        return cached[1]

    @utils.log_start_stop
    def _rsft_terms_pda(self):
        """Differential in T(V) mod 2 by inscription: dict word -> set of monomials (tuples of words)."""
        words = [tuple(g.word) for g in self.rsft_generators]
        return pda.differential(words, self._rsft_disk_corners())

    @utils.log_start_stop
    def _rsft_terms_legacy(self):
        """Differential in T(V) mod 2 by the original method, in the same format as _rsft_terms_pda."""
        symbol_to_word = {g.symbol: tuple(g.word) for g in self.rsft_generators}
        output = dict()
        for g, expr in self._legacy_rsft_differentials().items():
            terms = set()
            for term in sympy.Add.make_args(sympy.expand(sympy.sympify(expr))):
                if term == 0:
                    continue
                coeff, factors = term.as_coeff_mul()
                monomial = []
                for f in factors:
                    base, exp = f.as_base_exp()
                    monomial += [symbol_to_word[base]] * int(exp)
                if int(coeff) % 2:
                    terms ^= {tuple(monomial)}
            output[tuple(g.word)] = terms
        return output

    @utils.log_start_stop
    def _set_rsft_dga(self, lazy_augs=False, lazy_bilin=False, method='pda', rsft_algebra='commutative'):
        """Build self.rsft_dga, with self.rsft_terms the differential in T(V) and self.rsft_algebra_terms its image in
        the chosen algebra, both as dicts word -> set of monomials (tuples of words)."""
        if method not in RSFT_METHODS:
            raise ValueError(f"method must be one of {RSFT_METHODS}, not {method!r}")
        self.rsft_method = method
        self.rsft_algebra = rsft_algebra
        self.rsft_terms = self._rsft_terms_pda() if method == 'pda' else self._rsft_terms_legacy()
        self.rsft_algebra_terms = pda.to_algebra(self.rsft_terms, rsft_algebra, letter_key=lambda c: c.x)
        generators = [self.get_rsft_generator_from_word(w) for w in self.rsft_algebra_terms]
        symbols = {tuple(g.word): g.symbol for g in generators}
        rsft_del = {
            symbols[w]: algebra.Differential(
                sum(prod([symbols[f] for f in m]) for m in sorted(monomials, key=str)), coeff_mod=2)
            for w, monomials in self.rsft_algebra_terms.items()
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
            commutative=rsft_algebra != 'tensor',
        )

    def _legacy_rsft_differentials(self):
        """The original computation: extend each disk by words at its negative punctures. Returns a dict mapping
        each generator to its differential as a sympy expression in non-commuting symbols."""
        disks = self.disks
        rsft_del = {w: 0 for w in self.rsft_generators}

        for d in disks:
            # Create a list of possible extensions to cyclic words of chords
            # while keeping track of the words we use to extend.
            extensions = [DiskExtension(d, output_gens=[])]
            while not all([de.positive() for de in extensions]):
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
                            output_w_next_neg = [g for g in ext.output_gens if next_negative_chord in g.word][0]
                            index_of_first_output_gen = ext.output_gens.index(output_w_next_neg)
                            output_gens = rotate(ext.output_gens, index_of_first_output_gen)
                        else:
                            # if the first chord in the input word is in one of the output words...
                            first_output_gen = [g for g in ext.output_gens if first_input_chord in g.word][0]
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
