import sympy
from . import algebra, utils
from .disks import DiskSegmentGraph
from .front import HALF, CappingPath, Chord, LineSegment, PlatSegment
from .generators import HandleGenerator, LCHGenerator, RSFTGenerator


LOG = utils.get_logger(__name__)


class PlatDiagram(object):

    def __init__(
            self, n_strands, front_crossings=[], n_copy=1, orientation_flips=None, mirror=False, lazy_disks=False,
            lazy_lch=True, lazy_rsft=True, aug_fill_na=None, spec_poly=False, num_one_handle=0, num_strands_per_handle=None,
            handle_max_degree=1
    ):
        """Plat diagram of a Legendrian link in R^3, or in #^k(S^1xS^2) when num_strands_per_handle is given.
        See the README for the other parameters.

        :param handle_max_degree: The LCH DGA includes every internal 1-handle generator c^p_{ij;l} of degree
            <= handle_max_degree (Ekholm-Ng have infinitely many). Default 1 covers degrees 0 and 1, which is all
            augmentations need. Homology in degree d needs handle_max_degree >= d + 1.
        """
        self.lch_dga = None
        self.rsft_dga = None
        LOG.debug("Set self.lch_dga and self.rsft_dga to None")
        LOG.debug("PlatDiagram __init__ START")
        self.n_strands = n_strands
        if mirror:
            self.front_crossings = list(reversed(front_crossings))
        else:
            self.front_crossings = front_crossings
        self.spec_poly = spec_poly
        self.n_copy = n_copy
        self.orientation_flips = orientation_flips
        self.lazy_disks = lazy_disks
        self.lazy_lch = lazy_lch
        self.lazy_rsft = lazy_rsft
        self.aug_fill_na = aug_fill_na
        self.num_one_handle = num_one_handle
        self.num_strands_per_handle = num_strands_per_handle or []
        self.handle_max_degree = handle_max_degree
        LOG.info(
            f"PlatDiagram(n_strands={n_strands}, front_crossings={front_crossings}, mirror={mirror}, "
            f"n_copy={n_copy}, lazy_disks={lazy_disks}, lazy_lch={lazy_lch}, lazy_rsft={lazy_rsft}), "
            f"aug_fill_na={aug_fill_na}, num_one_handle={num_one_handle}, num_strands_per_handle={num_strands_per_handle}")

        if lazy_disks and ((not lazy_lch) or (not lazy_rsft)):
            raise ValueError("Cannot autocompute DGAs with lazy_disks=True")

        if n_copy > 1:
            self.front_crossings = self.copy_front_crossings(n_copy)
            self.n_strands = n_copy * self.n_strands
            self.n_copy = 1

        self._set_line_segments()
        self.max_x_left = max([ls.x_left for ls in self.line_segments])
        self.max_x_right = max([ls.x_right for ls in self.line_segments])
        self._label_line_segments()
        # wait to set crossings until the line segments have been labeled
        self._set_chords()
        self._set_knots()
        self._set_linking_matrix()
        if lazy_disks:
            LOG.debug("Exiting __init__ early due to lazy_disks=True")
            LOG.debug(f"At end of __init__, hasattr(self, 'lch_dga')={hasattr(self, 'lch_dga')}, id(self)={id(self)}")
            return
        self.assign_local_maslov_potentials()
        self.set_disks_and_gradings()
        if not lazy_lch:
            LOG.debug("Calling set_lch()")
            self.set_lch()
        if not lazy_rsft:
            LOG.debug("Calling set_rsft()")
            self.set_rsft()
        LOG.debug("PlatDiagram __init__ END")
        LOG.debug(f"At end of __init__, hasattr(self, 'lch_dga')={hasattr(self, 'lch_dga')}, id(self)={id(self)}")

    def copy_front_crossings(self, n):
        new_front_crossings = []

        # Each left cusp creates these new crossings
        left_triangle = []
        for i in range(1, n):
            left_triangle += [i + 2*j for j in range(n-i)]
        # Each right cusp creates these new crossings
        right_triangle = list(reversed(left_triangle))
        # Each old front crossing creates these new front crossings
        crossing_block = []
        for i in range(n - 1, -1, -1):
            crossing_block += [i + j for j in range(n)]

        # Crossings for left cusps
        for i in range(self.n_strands):
            if i % 2 == 0:
                new_front_crossings += [j + n*i for j in left_triangle]

        # New crossings from old
        for c in self.front_crossings:
            new_front_crossings += [c*n + j for j in crossing_block]

        # Crossings for right cusps
        for i in range(self.n_strands):
            if i % 2 == 0:
                new_front_crossings += [j + n*i for j in right_triangle]

        LOG.info(f"Front crossings after applying {n}-copy: {new_front_crossings}")
        return new_front_crossings

    def get_line_segment_array(self):
        return [
            {
                'array': ls.to_array(),
                'knot_label': ls.knot_label,
                'orientation': ls.orientation,
                't_label': ls.t_label
            }
            for ls in self.line_segments]

    def get_line_segment_by_right_xy(self, x, y):
        search_results = [ls for ls in self.line_segments if ls.x_right == x and ls.y_right == y]
        n_results = len(search_results)
        if n_results != 1:
            raise RuntimeError(
                f'Found {n_results} in search for line segment by right_xy, rather than 1 at x,y={x},{y}. '
                f'Line segments available: {[ls.to_array() for ls in self.line_segments]}')
        return search_results[0]

    def get_line_segment_by_left_xy(self, x, y):
        search_results = [ls for ls in self.line_segments if ls.x_left == x and ls.y_left == y]
        n_results = len(search_results)
        if n_results != 1:
            raise RuntimeError(
                f'Found {n_results} in search for line segment by left_xy, rather than 1 at x,y={x},{y}. '
                f'Line segments available: {[ls.to_array() for ls in self.line_segments]}')
        return search_results[0]
    
    # --- One-handle helper: boundary y-orders and reversed partner mapping ---
    def _get_handle_boundary_ys(self, handle_idx):
        if not hasattr(self, "_handle_boundary_ys"):
            self._handle_boundary_ys = {}
        if handle_idx in self._handle_boundary_ys:
            return self._handle_boundary_ys[handle_idx]
        left_ys = sorted({
            ls.y_left for ls in self.line_segments
            if getattr(ls, "one_handle_index", None) == handle_idx and ls.x_left == 0
        })
        right_ys = sorted({
            ls.y_left for ls in self.line_segments
            if getattr(ls, "one_handle_index", None) == handle_idx and ls.x_left == self.max_x_left
        })
        self._handle_boundary_ys[handle_idx] = (left_ys, right_ys)
        return left_ys, right_ys

    def _one_handle_partner_y(self, handle_idx, y, from_side):
        # from_side: "left" means mapping from x=0 -> x=max; "right" means from x=max -> x=0
        left_ys, right_ys = self._get_handle_boundary_ys(handle_idx)
        if from_side == "right":
            idx = right_ys.index(y)
            return left_ys[-1 - idx]
        else:
            idx = left_ys.index(y)
            return right_ys[-1 - idx]

    def get_next_line_segment(self, ls, reverse=False):
        orientation = ls.orientation
        if reverse:
            orientation = 'l' if orientation == 'r' else 'r'
        return self._next_line_segment_and_orientation(ls, orientation)[0]

    def _next_line_segment_and_orientation(self, ls, orientation):
        """The line segment after ls when traveling in direction orientation, and the direction of travel there,
        which reverses at a cusp."""
        # One handle teleports (reversed strand pairing)
        if getattr(ls, "one_handle_index", None) is not None:
            h = ls.one_handle_index
            if orientation == 'r' and ls.x_left == self.max_x_left:
                partner_y = self._one_handle_partner_y(h, ls.y_left, from_side="right")
                next_ls = [seg for seg in self.line_segments
                           if getattr(seg, "one_handle_index", None) == h and seg.x_left == 0 and seg.y_left == partner_y][0]
                return next_ls, 'r'
            elif orientation == 'l' and ls.x_left == 0:
                partner_y = self._one_handle_partner_y(h, ls.y_left, from_side="left")
                next_ls = [seg for seg in self.line_segments
                           if getattr(seg, "one_handle_index", None) == h and seg.x_left == self.max_x_left and seg.y_left == partner_y][0]
                return next_ls, 'l'

        if orientation == 'r':
            if ls.x_left == self.max_x_left:
                if ls.y_left > ls.y_right:
                    return self.get_line_segment_by_left_xy(x=ls.x_left, y=ls.y_left - 1), 'l'
                else:
                    return self.get_line_segment_by_left_xy(x=ls.x_left, y=ls.y_left + 1), 'l'
            else:
                return self.get_line_segment_by_left_xy(x=ls.x_right, y=ls.y_right), 'r'
        else:
            if ls.x_left == 0:
                if ls.y_left > ls.y_right:
                    return self.get_line_segment_by_right_xy(x=ls.x_right, y=ls.y_right + 1), 'r'
                else:
                    return self.get_line_segment_by_right_xy(x=ls.x_right, y=ls.y_right - 1), 'r'
            else:
                return self.get_line_segment_by_right_xy(x=ls.x_left, y=ls.y_left), 'l'

    def line_segment_is_incoming_to_left_up_cusp(self, line_segment):
        if not (line_segment.x_left == 0 and line_segment.orientation == 'l'):
            return False
        if getattr(line_segment, 'one_handle_index', None) is not None:
            return False
        next_ls = self.get_next_line_segment(line_segment)
        return next_ls.y_right < line_segment.y_right

    def line_segment_is_incoming_to_left_down_cusp(self, line_segment):
        if not (line_segment.x_left == 0 and line_segment.orientation == 'l'):
            return False
        if getattr(line_segment, 'one_handle_index', None) is not None:
            return False
        next_ls = self.get_next_line_segment(line_segment)
        return next_ls.y_right > line_segment.y_right

    def line_segment_is_incoming_to_right_up_cusp(self, line_segment):
        if not (line_segment.x_left == self.max_x_left and line_segment.orientation == 'r'):
            return False
        if getattr(line_segment, 'one_handle_index', None) is not None:
            return False
        next_ls = self.get_next_line_segment(line_segment)
        return next_ls.y_left < line_segment.y_left

    def line_segment_is_incoming_to_right_down_cusp(self, line_segment):
        if not (line_segment.x_left == self.max_x_left and line_segment.orientation == 'r'):
            return False
        if getattr(line_segment, 'one_handle_index', None) is not None:
            return False
        next_ls = self.get_next_line_segment(line_segment)
        return next_ls.y_left > line_segment.y_left

    def get_capping_path(self, start_chord, end_chord):
        search_results = [p for p in self.capping_paths if p.start_chord == start_chord and p.end_chord == end_chord]
        n_results = len(search_results)
        if n_results != 1:
            raise RuntimeError(f"Found {n_results} possible capping paths for"
                               f"start_chord={start_chord} and"
                               f"end_chord={end_chord}")
        return search_results[0]

    def get_chord_from_x(self, x):
        search_results = [c for c in self.chords if c.x == x]
        if len(search_results) != 1:
            raise ValueError(f"{len(search_results)} possible chords found with x={x}")
        return search_results[0]

    def get_lch_generator_from_chord(self, chord):
        if chord not in self._lch_generator_by_chord:
            raise RuntimeError(f"Found no LCH generator for chord {chord}")
        return self._lch_generator_by_chord[chord]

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
            output &= utils.is_nonrepeating(endpoint_labels)
            if not cyclic:
                return output
            output &= (word[-1], word[0]) in self.composable_pairs
            return output

    def set_disks_and_gradings(self):
        self._set_composable_pairs()
        #self._set_capping_paths() # Moved to _set_rsft_generators to avoid unnecessary computation for LCH
        self._set_plat_segments()
        self._set_disk_graph()
        self._set_disks()

    def set_lch(self, lazy_augs=False, lazy_bilin=False, coeff_mod=2):
        # Skip augmentations with 1-handles for now: bilinearized homology would need a degree window, since the
        # internal generators c^p are truncated at handle_max_degree.
        if self.has_one_handles():
            lazy_augs = True
            lazy_bilin = True
        self._set_lch_grading_mod()
        self._set_t_variables()
        self._set_lch_generators()
        self._set_handle_generators()
        self._set_lch_dga(lazy_augs=lazy_augs, lazy_bilin=lazy_bilin, coeff_mod=coeff_mod)

    def set_rsft(self, lazy_augs=False, lazy_bilin=False):
        self._set_composable_admissible_words()
        self._set_rsft_grading_mod()
        self._set_rsft_generators()
        self._set_rsft_dga(lazy_augs=lazy_augs, lazy_bilin=lazy_bilin)

    # Here is where we resolve the front diagram into a lagrangian projection, and in doing so
    # we create an extra crossing at the right cusp then close. 
    def _set_line_segments(self):
        lines = []
        #Right cusps generate a crossing when converting to lagrangian projection
        lag_crossings_from_right_cusps = [
            i + sum(self.num_strands_per_handle)
            for i in range(self.n_strands - sum(self.num_strands_per_handle))
            if i % 2 == 0
        ]
        
        #One handles generate a half twists when converting to lagrangian projection
        lag_crossings_from_one_handles = []
        offset = 0
        for n in self.num_strands_per_handle:
            # Reversed triangular pattern within the handle block 
            if n > 1:
                for start in range(n - 2, -1, -1):
                    for j in range(start, n - 1):
                        lag_crossings_from_one_handles.append(offset + j)
            offset += n

        lag_crossings = self.front_crossings + lag_crossings_from_one_handles + lag_crossings_from_right_cusps

        # --- Identify one handle and plat closure y-values ---
        n_one_handle_strands = sum(self.num_strands_per_handle or [])
        plat_ys = list(range(n_one_handle_strands, self.n_strands))

        # --- LEFT closing part ---
        x = 0
        offset = 0
        for handle_idx, n in enumerate(self.num_strands_per_handle or []):
            for y in range(offset, offset + n):
                ls = LineSegment(x_left=x, y_left=y, x_right=x+1, y_right=y)
                ls.one_handle_index = handle_idx
                lines.append(ls)
            offset += n
        # Plat closure: paired up adjacent remaining strands with cusps
        plat_ys_sorted = sorted(plat_ys)
        if len(plat_ys_sorted) % 2 != 0:
            raise ValueError("Number of plat closure strands must be even for proper plat closure.")
        for i in range(0, len(plat_ys_sorted), 2):
            y1 = plat_ys_sorted[i]
            y2 = plat_ys_sorted[i+1]
            lines.append(LineSegment(x_left=x, y_left=y1 + .5, x_right=x+1, y_right=y1))
            lines.append(LineSegment(x_left=x, y_left=y2 - .5, x_right=x+1, y_right=y2))

        # --- Segments at x values where there are crossings ---
        if lag_crossings is not None:
            for fcy in lag_crossings:
                x += 1
                for s in range(self.n_strands):
                    if s == fcy:
                        lines.append(LineSegment(x_left=x, y_left=s, x_right=x + 1, y_right=s + 1))
                    elif s == fcy + 1:
                        lines.append(LineSegment(x_left=x, y_left=s, x_right=x + 1, y_right=s - 1))
                    else:
                        lines.append(LineSegment(x_left=x, y_left=s, x_right=x + 1, y_right=s))
        
        # --- RIGHT closing part ---
        x += 1
        offset = 0
        for handle_idx, n in enumerate(self.num_strands_per_handle or []):
            for y in range(offset, offset + n):
                ls = LineSegment(x_left=x, y_left=y, x_right=x+1, y_right=y)
                ls.one_handle_index = handle_idx
                lines.append(ls)
            offset += n
        # Plat closure: paired up with cusps
        for i in range(0, len(plat_ys_sorted), 2):
            y1 = plat_ys_sorted[i]
            y2 = plat_ys_sorted[i+1]
            lines.append(LineSegment(x_left=x, y_left=y1, x_right=x+1, y_right=y1 + .5))
            lines.append(LineSegment(x_left=x, y_left=y2, x_right=x+1, y_right=y2 - .5))
        self.line_segments = lines

    def _label_line_segments(self):
        knot_label = 0
        while True:
            unlabeled_line_segments = [ls for ls in self.line_segments if ls.knot_label is None]
            n_unlabeled_line_segments = len(unlabeled_line_segments)
            if n_unlabeled_line_segments == 0:
                break
            initial_ls = unlabeled_line_segments[0]
            #LOG.info(f"Starting new component {knot_label} at segment {initial_ls.to_array()}")
            initial_ls.set_knot_label(knot_label)
            left_right = 'r'
            if self.orientation_flips is not None:
                flip_flag = self.orientation_flips[knot_label]
                if flip_flag:
                    left_right = 'l'
            initial_ls.set_orientation(left_right)
            ls = self._label_next_line_segment(initial_ls)
            while ls != initial_ls:
                #LOG.info(f"Tracing component {knot_label}: at segment {ls.to_array()} with orientation {ls.orientation}")
                ls = self._label_next_line_segment(ls)
            LOG.info(f"Finished component {knot_label}")
            knot_label += 1
        self.n_components = len(set([ls.knot_label for ls in self.line_segments]))
        # add a t label to exactly one line segment in each component of the link
        for knot_label in range(self.n_components):
            knot = [ls for ls in self.line_segments if ls.knot_label == knot_label]
            knot[0].toggle_t_label()

    def _label_next_line_segment(self, ls):
        if ls not in self.line_segments:
            LOG.error('line_segment does not belong to PlatDiagram instance')
            raise ValueError('line_segment does not belong to PlatDiagram instance')
        if ls.orientation is None:
            LOG.error('Cannot find next line segment if it is not orientated')
            raise ValueError('Cannot find next line segment if it is not orientated')
        if ls.knot_label is None:
            LOG.error('Cannot find knot_label for line_segment')
            raise ValueError('Cannot find knot_label for line_segment')
        next_ls, orientation = self._next_line_segment_and_orientation(ls, ls.orientation)
        next_ls.set_orientation(orientation)
        next_ls.set_knot_label(ls.knot_label)
        return next_ls

    def _set_chords(self):
        chords = []
        for x in range(0, self.max_x_left):
            x_segments = [ls for ls in self.line_segments if ls.x_left == x]
            for y in range(self.n_strands - 1):
                if x == 0:
                    top_left_ls = [ls for ls in x_segments if ls.y_right == y][0]
                    bottom_left_ls = [ls for ls in x_segments if ls.y_right == y + 1][0]
                else:
                    top_left_ls = [ls for ls in x_segments if ls.y_left == y][0]
                    bottom_left_ls = [ls for ls in x_segments if ls.y_left == y + 1][0]
                are_crossing = (top_left_ls.y_right == y + 1) and (bottom_left_ls.y_right == y)
                if are_crossing:
                    chords.append(Chord(top_line_segment=top_left_ls, bottom_line_segment=bottom_left_ls))
        self.chords = chords

    def has_one_handles(self):
        return sum(self.num_strands_per_handle) > 0

    def _set_knots(self):
        knot_labels = sorted(list(set([ls.knot_label for ls in self.line_segments])))
        knots = list()
        for kl in knot_labels:
            knot_line_segments = [ls for ls in self.line_segments if ls.knot_label == kl]
            # With one handles, tb and rot are only defined for null-homologous components, and the
            # writhe of the Lagrangian projection picks up the half twist crossings. Suppress them.
            if self.has_one_handles():
                knots.append({
                    'line_segments': knot_line_segments,
                    'tb': None,
                    'rot': None
                })
                continue
            # compute tb as writhe in the Lagrangian projection
            self_chords = [c for c in self.chords
                           if c.top_line_segment.knot_label == kl and c.bottom_line_segment.knot_label == kl]
            tb = sum([c.sign for c in self_chords])
            # compute rot from the left and right cusps
            rot = 0
            for ls in knot_line_segments:
                if self.line_segment_is_incoming_to_left_down_cusp(ls):
                    rot += 1
                if self.line_segment_is_incoming_to_right_up_cusp(ls):
                    rot += 1
                if self.line_segment_is_incoming_to_left_up_cusp(ls):
                    rot -= 1
                if self.line_segment_is_incoming_to_right_down_cusp(ls):
                    rot -= 1
            rot = rot // 2

            knots.append({
                'line_segments': knot_line_segments,
                'tb': tb,
                'rot': rot
            })

        self.knots = knots
        self.link_is_connected = len(self.knots) == 1

    def _set_linking_matrix(self):
        # Linking numbers are only defined for null-homologous components when there are one handles.
        if self.has_one_handles():
            self.linking_matrix = None
            return
        output = dict()
        for k_1 in range(len(self.knots)):
            for k_2 in range(len(self.knots)):
                output[(k_1, k_2)] = 0
        for c in self.chords:
            if not c.is_pure():
                start = c.bottom_line_segment.knot_label
                end = c.top_line_segment.knot_label
                output[(start, end)] += HALF * c.sign
                output[(end, start)] += HALF * c.sign
        self.linking_matrix = output


    def _set_lch_grading_mod(self):
        self.lch_grading_mod = 0

    def _set_rsft_grading_mod(self):
        """Only use Z gradings if all knot components have rot=0. This can be improved.
        rot is None (undefined) when there are one handles, so we fall back to Z/2 gradings."""
        if all([k['rot'] is not None and k['rot'] == 0 for k in self.knots]):
            self.rsft_grading_mod = 0
        else:
            self.rsft_grading_mod = 2

    @utils.log_start_stop
    def _set_composable_pairs(self):
        self.composable_pairs = [
            (chord_1, chord_2) for chord_1 in self.chords for chord_2 in self.chords
            if chord_1.is_composable_with(chord_2)
        ]
    def assign_local_maslov_potentials(self):
        """
        Assign Maslov potentials to all line segments in each knot component.
        Start at the t-labeled segment (potential 0, or maslov_mismatch, see below), propagate using
        get_next_line_segment.
        At each segment, increment or decrement the potential according to cusp logic.
        self.knots[knot_label]['maslov_mismatch'] is how far the potential is off on returning to the start, which is
        -2 rot when rot is defined. The potential jumps by this amount at the component's base point, which is the
        right end (x = 1) of its t-labeled segment (see _set_t_variables). The t-labeled segment is in column 0, so the
        base point is never at a crossing or in a 1-handle, and the potential is the same at both ends of a 1-handle.
        """
        for knot_label in range(self.n_components):
            knot = [ls for ls in self.line_segments if ls.knot_label == knot_label]
            start = [ls for ls in knot if ls.t_label][0]
            current = start
            current.maslov_potential = 0
            LOG.info(f"[Maslov] Start knot {knot_label} at segment {current.to_array()} (t_label={current.t_label}), set potential = 0")
            visited = set()
            while True:
                visited.add(current)
                next_ls = self.get_next_line_segment(current)
                # Start with the current potential
                next_potential = current.maslov_potential
                # Apply cusp rules, right cusp rules are backwards as the resolution turns
                # down cusps into up cusps via an extra crossing
                if self.line_segment_is_incoming_to_left_down_cusp(current):
                    #LOG.info(f"[Maslov] {current.to_array()} incoming to left down cusp: -1")
                    next_potential -= 1
                if self.line_segment_is_incoming_to_right_up_cusp(current):
                    #LOG.info(f"[Maslov] {current.to_array()} incoming to right up cusp: -1")
                    next_potential -= 1
                if self.line_segment_is_incoming_to_left_up_cusp(current):
                    #LOG.info(f"[Maslov] {current.to_array()} incoming to left up cusp: +1")
                    next_potential += 1
                if self.line_segment_is_incoming_to_right_down_cusp(current):
                    #LOG.info(f"[Maslov] {current.to_array()} incoming to right down cusp: +1")
                    next_potential += 1
                if next_ls in visited:
                    mismatch = next_potential - next_ls.maslov_potential
                    self.knots[knot_label]['maslov_mismatch'] = mismatch
                    # The walk started at the left end of the t-labeled segment when it is oriented left to right.
                    # Move the jump to its right end, the base point.
                    if start.orientation == 'r':
                        start.maslov_potential += mismatch
                    LOG.info(f"[Maslov] Finished knot {knot_label} loop at segment {next_ls.to_array()}, "
                             f"mismatch {mismatch}")
                    break  # Finished the loop
                next_ls.maslov_potential = next_potential
                #LOG.info(f"[Maslov] Set segment {next_ls.to_array()} potential = {next_potential}")
                current = next_ls
        self._normalize_maslov_parity()

    def _normalize_maslov_parity(self):
        """Shift each component's Maslov potential by 1 if needed so that its parity matches the orientation: even on
        strands oriented left to right, odd on strands oriented right to left. The crossing signs (Etnyre-Ng, Fig. 4)
        are read from orientations while the Leibniz signs use gradings, so d^2 = 0 over Z needs the two to agree.
        On 1-handle strands this is also the parity Ekholm-Ng require (arXiv:1307.8436, 2.4.B and Remark 2.6), which
        the signs sigma_i = (-1)^{m(i)} in d(c^0_{ij}) depend on.

        parity(m) + [orientation is 'l'] is constant along a component: a cusp changes both by one, and crossings
        and 1-handles change neither. So shifting a whole component by 1 fixes the parity of all its strands.
        This only changes gradings of generators between different components, which are a choice anyway."""
        for knot_label, knot in enumerate(self.knots):
            # 0 when the potential already has the required parity, 1 when the component needs a shift
            parity_errors = {(ls.maslov_potential + (ls.orientation == 'l')) % 2 for ls in knot['line_segments']}
            if len(parity_errors) != 1:
                raise RuntimeError(f"Inconsistent Maslov parity on component {knot_label}")
            if parity_errors.pop() == 1:
                for ls in knot['line_segments']:
                    ls.maslov_potential += 1

    def _ensure_capping_paths(self):
        if hasattr(self, "capping_paths") and isinstance(self.capping_paths, list) and len(self.capping_paths) > 0:
            return
        LOG.debug("[Capping] ensuring capping paths (lazy build)")
        self._set_capping_paths()
            
    @utils.log_start_stop
    def _set_capping_paths(self):
        self.capping_paths = []
        for start_chord, end_chord in self.composable_pairs:
            start_segment = start_chord.top_line_segment
            end_segment = end_chord.bottom_line_segment
            capping_path_segments = [start_segment]
            path_is_t_labeled = False
            while capping_path_segments[-1] != end_segment:
                next_segment = self.get_next_line_segment(capping_path_segments[-1])
                if next_segment.t_label:
                    path_is_t_labeled = True
                capping_path_segments.append(next_segment)
            self.capping_paths.append(
                CappingPath(
                    start_chord=start_chord,
                    end_chord=end_chord,
                    line_segments=capping_path_segments,
                    t_label=path_is_t_labeled
                )
            )

    @utils.log_start_stop
    def _set_plat_segments(self):
        max_left_x = max([ls.x_left for ls in self.line_segments])
        plat_segments = []
        for x in range(0, max_left_x + 1):
            left_x_segments = [ls for ls in self.line_segments if ls.x_left == x]
            left_close = x == 0
            right_close = x == max_left_x
            chords = [c for c in self.chords
                      if c.bottom_line_segment in left_x_segments or c.top_line_segment in left_x_segments]
            if len(chords) > 1:
                raise ValueError(f'More than 1 chord at a plat segment')
            chord = chords[0] if len(chords) == 1 else None
            ps = PlatSegment(left_x_segments, chord = chord, left_close=left_close, right_close=right_close)
            plat_segments.append(ps)
        self.plat_segments = plat_segments

    @utils.log_start_stop
    def _set_disk_graph(self):
        disk_graph = DiskSegmentGraph(n_segments=len(self.plat_segments))
        for x in range(len(self.plat_segments)):
            segment = self.plat_segments[x]
            disk_segments = segment.get_disk_segments()
            for d in disk_segments:
                disk_graph.add_vertex(d)
        disk_graph.compute_edges()
        self.disk_graph = disk_graph

    @utils.log_start_stop
    def _set_disks(self):
        self.disks = self.disk_graph.compute_disks()
        #For debug
        LOG.info(f"Found {len(self.disks)} rigid holomorphic disks")
        for k, d in enumerate(self.disks):
            LOG.info(f"[Disk {k}] {d.debug_summary()}")
    @utils.log_start_stop
    def _set_lch_generators(self):
        lch_generators = []
        for chord in self.chords:
            # Debug: verify parity at chord endpoints
            top = chord.top_line_segment.maslov_potential
            bot = chord.bottom_line_segment.maslov_potential
            LOG.debug(f"[LCH] chord x={chord.x} maslov(top-bottom)={top}-{bot}={top-bot}")
            lch_generators.append(
                LCHGenerator(
                    chord=chord,
                    grading_mod=self.lch_grading_mod,
                    capping_path=None)
            )
        self.lch_generators = lch_generators
        self._lch_generator_by_chord = {g.chord: g for g in lch_generators}

    def _set_handle_potentials(self):
        """self.handle_potentials[l] maps each strand label of handle l (its y value at x=0, in increasing order)
        to its Maslov potential."""
        self.handle_potentials = [
            {y: self.get_line_segment_by_left_xy(x=0, y=y).maslov_potential for y in self._get_handle_boundary_ys(h)[0]}
            for h in range(len(self.num_strands_per_handle))
        ]

    def _handle_max_level(self, handle_index):
        """Smallest cutoff P >= 1 such that every c^p_{ij} with degree <= self.handle_max_degree has p <= P.
        |c^p_{ij}| = 2p - 1 + m(i) - m(j) <= D  <=>  p <= (D + 1 - m(i) + m(j)) / 2."""
        potentials = self.handle_potentials[handle_index]
        levels = [(self.handle_max_degree + 1 - potentials[i] + potentials[j]) // 2
                  for i in potentials for j in potentials]
        return max([1] + levels)

    @utils.log_start_stop
    def _set_handle_generators(self):
        """self.handle_generators maps (p, i, j, l) to the generator c^p_{ij;l}: c^0_{ij} for i < j, and c^p_{ij}
        for all i, j and 1 <= p <= P, with P = _handle_max_level(l). We always keep p = 1, which carries the 1
        in d(c^1_{ii})."""
        self._set_handle_potentials()
        self.handle_generators = dict()
        for h, potentials in enumerate(self.handle_potentials):
            for p in range(0, self._handle_max_level(h) + 1):
                for i in potentials:
                    for j in potentials:
                        if p == 0 and not i < j:
                            continue
                        self.handle_generators[(p, i, j, h)] = HandleGenerator(
                            p=p, i=i, j=j, handle_index=h, maslov_i=potentials[i], maslov_j=potentials[j])

    def _handle_differential(self, generator):
        """Ekholm-Ng (arXiv:1307.8436, section 2.3), with sigma_i = (-1)^{m(i)} and c^0_{ij} = 0 for i >= j:
            d(c^0_{ij}) = sum_m sigma_i sigma_m c^0_{im} c^0_{mj}
            d(c^1_{ij}) = delta_{ij} + sum_m sigma_i sigma_m (c^0_{im} c^1_{mj} + c^1_{im} c^0_{mj})
            d(c^p_{ij}) = sum_{l=0}^{p} sum_m sigma_i sigma_m c^l_{im} c^{p-l}_{mj}    (p >= 2)
        The p = 0 and p = 1 cases are the general sum restricted to the terms that exist, plus delta_{ij}."""
        p, i, j, h = generator.p, generator.i, generator.j, generator.handle_index
        potentials = self.handle_potentials[h]
        output = 1 if (p == 1 and i == j) else 0
        for m in potentials:
            sign = (-1) ** ((potentials[i] + potentials[m]) % 2)
            for l in range(0, p + 1):
                # c^0_{ab} = 0 for a >= b
                if (l == 0 and not i < m) or (l == p and not m < j):
                    continue
                left = self.get_handle_generator(l, i, m, h)
                right = self.get_handle_generator(p - l, m, j, h)
                output += sign * left.symbol * right.symbol
        return output

    def get_handle_generator(self, p, i, j, handle_index):
        generator = self.handle_generators.get((p, i, j, handle_index))
        if generator is None:
            raise RuntimeError(f"No generator c^{p}_{{{i}{j}}} for handle {handle_index}")
        return generator

    def _c0_label_of_disk_end(self, disk_segment):
        """Return (i, j, l) naming the C0 generator where a disk ends in handle l.

        Strand labels are y values at x=0. A right end has y values at x=max, which are sent to the label
        of the strand they connect to through the handle (the pairing is reversed, see _one_handle_partner_y)."""
        if not disk_segment.ends_on_one_handle:
            raise RuntimeError(f"Disk segment {disk_segment} does not end in a 1-handle")
        h = disk_segment.one_handle_index
        ys = disk_segment.one_handle_indices
        if disk_segment.x != 0:
            ys = [self._one_handle_partner_y(h, y, from_side="right") for y in ys]
        i, j = sorted(ys)
        return i, j, h

    def _c0_corner_orientation(self, disk_segment):
        """Orientation sign of the C0 corner where a disk ends in a 1-handle (Ekholm-Ng, arXiv:1307.8436, 2.4.C):
        +1 at the left end (x=0), and (-1)^{m(i) - m(j)} = (-1)^{|c^0_{ij}| + 1} at the right end."""
        if disk_segment.x == 0:
            return 1
        i, j, h = self._c0_label_of_disk_end(disk_segment)
        potentials = self.handle_potentials[h]
        return (-1) ** ((potentials[i] - potentials[j]) % 2)

    def get_lch_disk_orientation(self, disk):
        """Sign of an LCH disk: the product of the orientation signs of its crossing corners and its C0 corners."""
        orientation = disk.lch_orientation
        for ds in disk.disk_segments:
            if ds.ends_on_one_handle:
                orientation *= self._c0_corner_orientation(ds)
        return orientation

    def _set_t_variables(self):
        """One commuting variable t_j for each link component j, as in Etnyre-Ng (arXiv:1811.10966, section 3.1) and
        Ekholm-Ng (arXiv:1307.8436, section 2.4.A). Component j has its base point at the right end (x = 1) of its
        t-labeled segment, where its Maslov potential jumps (see assign_local_maslov_potentials). Gradings are
        |t_j| = -2 rot = maslov_mismatch, which makes the differential homogeneous over Z when rot != 0."""
        if any(ls.t_label and ls.x_left != 0 for ls in self.line_segments):
            raise RuntimeError("A t-labeled segment is not in column 0, where get_lch_disk_t_monomial looks for it")
        self.t_symbols = [sympy.Symbol(f"t_{j}") for j in range(self.n_components)]
        self.t_gradings = {t: knot['maslov_mismatch'] for t, knot in zip(self.t_symbols, self.knots)}

    def get_lch_disk_t_monomial(self, disk):
        """Product of t_j^{n_j} over components j, where n_j counts the times the counterclockwise boundary of the disk
        passes the base point of component j: +1 along the orientation of the component and -1 against it (Etnyre-Ng,
        arXiv:1811.10966, section 3.1 and Examples 3.5, 3.6). A base point lies at x = 1 on a segment in column 0, so
        the boundary passes it exactly when the disk's first segment is in column 0 and has that segment on top
        (traversed right to left) or on the bottom (left to right)."""
        output = 1
        first = disk.disk_segments[0]
        if first.x == 0:
            for ls, direction in ((first.top_left_ls, 'l'), (first.bottom_left_ls, 'r')):
                if ls.t_label:
                    output *= self.t_symbols[ls.knot_label] ** (1 if ls.orientation == direction else -1)
        return output

    def get_lch_word(self, disk):
        """Return (positive chord, list of negative generator symbols in counterclockwise order) for an LCH disk.
        C0 symbols appear in the word where the disk meets a 1-handle."""
        boundary = disk.get_ccw_boundary()
        pos_index = [k for k, (kind, item) in enumerate(boundary) if kind == 'corner' and item.pos_neg == '+'][0]
        pos_chord = boundary[pos_index][1].chord
        neg_symbols = []
        for kind, item in boundary[pos_index + 1:] + boundary[:pos_index]:
            if kind == 'corner':
                neg_symbols.append(self.get_lch_generator_from_chord(item.chord).symbol)
            else:
                neg_symbols.append(self.get_handle_generator(0, *self._c0_label_of_disk_end(item)).symbol)
        return pos_chord, neg_symbols

    @utils.log_start_stop
    def _set_lch_dga(self, lazy_augs=False, lazy_bilin=False, coeff_mod=2):
        lch_disks = [d for d in self.disks if d.is_lch()]
        lch_del = {g: 0 for g in self.lch_generators}
        for d in lch_disks:
            pos_chord, neg_symbols = self.get_lch_word(d)
            pos_generator = self.get_lch_generator_from_chord(pos_chord)
            LOG.info(f"[LCH disk] pos={pos_chord.x}, neg word={[str(s) for s in neg_symbols]}")
            neg_monomial = utils.prod(neg_symbols)
            lch_del[pos_generator] += self.get_lch_disk_orientation(d) * self.get_lch_disk_t_monomial(d) * neg_monomial

        generators = self.lch_generators + list(self.handle_generators.values())
        # Canonicalize gradings at build time (defensive)
        if self.lch_grading_mod == 2:
            gradings = {g.symbol: (int(g.grading) % 2) for g in generators}
        else:
            gradings = {g.symbol: int(g.grading) for g in generators}
        lch_del = {g.symbol: algebra.Differential(lch_del[g], coeff_mod=coeff_mod) for g in lch_del.keys()}
        for g in self.handle_generators.values():
            lch_del[g.symbol] = algebra.Differential(self._handle_differential(g), coeff_mod=coeff_mod)

        self.lch_dga = algebra.DGA(
            gradings=gradings, differentials=lch_del, coeff_mod=coeff_mod, grading_mod=self.lch_grading_mod,
            lazy_augs=lazy_augs, lazy_bilin=lazy_bilin, aug_fill_na=self.aug_fill_na,
            coefficient_subs={t: 1 for t in self.t_symbols}
        )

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

        # Helper methods for dealing with extensions of disks to admissible cyclic words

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
                return utils.is_nonrepeating(to_knot_labels)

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
                    input_word = utils.rotate([a['chord'] for a in ext.asymptotics], i)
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
                            output_gens = utils.rotate(ext.output_gens, index_of_first_output_gen)
                        else:
                            # if the first chord in the input word is in one of the output words...
                            first_output_gen = [g for g in ext.output_gens if first_input_chord in g.word][0]
                            index_of_first_output_gen = ext.output_gens.index(first_output_gen)
                            output_words = utils.rotate([g.word for g in ext.output_gens], index_of_first_output_gen)
                            # rotate the first output word so that the first_input_chord leads
                            first_output_word = output_words[0]
                            index_of_chord_in_first_word = first_output_word.index(first_input_chord)
                            first_output_word = utils.rotate(first_output_word, index_of_chord_in_first_word)
                            output_words[0] = first_output_word
                            output_gens = [self.get_rsft_generator_from_word(w) for w in output_words]
                        output_symbols = [g.symbol for g in output_gens]
                        output_monomial = utils.prod(output_symbols)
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
