"""Builds the RSFT DGA of a plat diagram, whose generators are cyclic words of chords. PlatDiagram inherits these
methods; set_rsft is the entry point."""
from . import algebra, utils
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


class RSFTMixin(object):
    """RSFT methods of PlatDiagram. They use the diagram's chords, knots, capping paths and disks."""

    def get_rsft_generator_from_word(self, word, raise_if_not_found=True):
        search_results = [w for w in self.rsft_generators if w.word == word]
        n_results = len(search_results)
        if n_results > 1:
            raise RuntimeError(f"Found {n_results} possible RSFT generators for word {word}")
        if n_results == 0:
            if raise_if_not_found:
                raise ValueError(f"No RSFT generator found matching word {word}")
            return
        return search_results[0]

    def word_is_admissible(self, word, cyclic=True):
        """Returns True / False for if the word of chords is `admissible`. This means that each pair of chords is
        composable and that the endpoints of chords hit eat knot at most once.

        :param word: list of chords
        :param cyclic: Are we requiring that word[-1] is composable with word[0]?
        :return: Boolean
        """
        if len(word) == 1:
            if cyclic:
                return (word[0], word[0]) in self.composable_pairs
            else:
                return True
        else:
            output = True
            output &= all([(word[i], word[i+1]) in self.composable_pairs for i in range(len(word) - 1)])
            endpoint_labels = [c.top_line_segment.knot_label for c in word]
            output &= is_nonrepeating(endpoint_labels)
            if not cyclic:
                return output
            output &= (word[-1], word[0]) in self.composable_pairs
            return output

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

    @utils.log_start_stop
    def _set_rsft_dga(self, lazy_augs=False, lazy_bilin=False):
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
        rsft_del = {
            g.symbol: algebra.Differential(rsft_del[g])
            for g in rsft_del.keys()
        }
        gradings = {g.symbol: g.grading for g in self.rsft_generators}
        filtration_levels = {g.symbol: g.filtration_level for g in self.rsft_generators}
        self.rsft_dga = algebra.DGA(
            gradings=gradings,
            differentials=rsft_del,
            filtration_levels=filtration_levels,
            coeff_mod=2,
            grading_mod=self.rsft_grading_mod,
            lazy_augs=lazy_augs,
            lazy_bilin=lazy_bilin,
            aug_fill_na=self.aug_fill_na,
            spec_poly=self.spec_poly
        )
