"""DGAs: augmentations, (bi)linearized homology, the Baues-Lemaire cylinder, and pickling."""
from __future__ import annotations

import operator
import pickle
from types import MappingProxyType
from typing import TYPE_CHECKING, Any

import sympy

from .. import polynomials, utils
from . import bilinearized, homotopy, integral, no_torsion
from .aug_table import AugTable
from .complexes import DGBase, SparseFilteredLayout, SparseGradedLayout
from .linear import Differential, prod, word_factors

if TYPE_CHECKING:
    from collections.abc import Callable, Mapping, Sequence

    from sympy.core.expr import Expr
    from sympy.core.symbol import Symbol

    from .aug_table import AugShortcut, AugSource
    from .destabilize import Destabilized

LOG = utils.get_logger(__name__)
# The version of what DGA.pickle stores, saved as 'format' in each pickle. Raise it when the stored data, or what it
# means, changes. Pickles from before the key existed load with pickle_format 0. Format 2 added spec_poly,
# bilin_d_squared_failures and n_augs. From format 3 on augmentations_compressed can be an AugTable, which code from
# before it cannot load.
PICKLE_FORMAT = 3


class _Unpickler(pickle.Unpickler):
    """Also loads pickles saved before the code became the legendrian_links package, when the classes lived in the
    top-level modules algebra and polynomials."""
    OLD_MODULES = MappingProxyType({
        'algebra': 'legendrian_links.algebra',
        'polynomials': 'legendrian_links.polynomials',
    })

    def find_class(self, module: str, name: str) -> Any:
        """Map the old module names to their current homes before looking up the class."""
        return super().find_class(self.OLD_MODULES.get(module, module), name)


def _word_value(values: Sequence[int], word: tuple[int, ...]) -> int:
    """The product of values[x] over the letters x of word (1 for the empty word), stopping at the first zero."""
    value = 1
    for x in word:
        value *= values[x]
        if not value:
            break
    return value


class DGA(DGBase):
    """A non-commutative DGA over Z/coeff_mod (or Z when coeff_mod=0) with graded generators. On top of DGBase it
    finds augmentations (graded algebra maps to Z/coeff_mod that kill the differential), the Poincare polynomials of
    the (bi)linearized homologies for pairs of augmentations, and the Baues-Lemaire cylinder.

    Augmentations are computed on construction unless lazy_augs, and bilinearized homologies unless lazy_bilin."""

    def __init__(
        self,
        gradings: dict[Symbol, int],
        differentials: dict[Symbol, Differential],
        filtration_levels: dict[Symbol, int] | None = None,
        coeff_mod: int = 0,
        grading_mod: int = 0,
        spec_poly: bool = False,
        lazy_augs: bool = False,
        lazy_bilin: bool = False,
        aug_fill_na: int | None = None,
        coefficient_subs: dict[Symbol, int] | None = None,
        coefficient_gradings: dict[Symbol, int] | None = None,
        commutative: bool = False,
        lin_only: bool = False,
        homology_max_degree: int | None = None,
        aug_source: AugSource | None = None,
        aug_shortcut: AugShortcut | None = None,
    ) -> None:
        """
        :param commutative: The DGA is the (graded) commutative quotient of a tensor algebra, as for PDA^com.
            check_d_squared then compares terms up to the order of their factors (signs are not tracked, so this is
            meant for coeff_mod=2). The differentials should already have their factors in a fixed order, which
            bilinearization uses.
        :param coefficient_subs: Values for commuting coefficient variables in the differentials, such as the t's of
            LCH. Augmentations, bilinearized homology and the cylinder use the differentials after this substitution.
        :param coefficient_gradings: Gradings of the coefficient variables, such as |t_j| = -2 rot. Used by degree.
        :param lin_only: set_all_bilin computes only the linearized polynomials (pairs (i, i)), not the bilinearized
            ones for pairs of different augmentations, and leaves bilin_poly_list as None. With n augmentations that
            is n complexes instead of n**2.
        :param homology_max_degree: The (bi)linearized Poincare polynomials leave out the degrees above this. For a DGA
            truncated by degree, as the LCH DGA with 1-handles keeps only the internal generators up to
            handle_max_degree, homology is only right in the degrees d whose generators in degrees d - 1, d and d + 1
            are all there.
        :param aug_source: Where set_augmentations takes the augmentations from in place of the solver (None): a
            callable that returns every augmentation as an aug_table.AugTable whose columns are generators of this DGA.
            It is kept as the attribute aug_source, which may be changed before the next set_augmentations. Neither
            pickle nor get_cylinder passes it on.
        :param aug_shortcut: Called just before the solver would search, when there is no aug_source. It returns every
            augmentation, as an AugTable or as an empty list, and then there is no search, or None to let the solver
            search (see aug_choice.py). Kept as an attribute like aug_source: set it to None to always use the solver.
        """
        super().__init__(
            gradings=gradings,
            differentials=differentials,
            filtration_levels=filtration_levels,
            coeff_mod=coeff_mod,
            grading_mod=grading_mod
        )
        self.commutative = commutative
        self.lin_only = lin_only
        self.homology_max_degree = homology_max_degree
        self.coefficient_subs = coefficient_subs or {}
        self.coefficient_gradings = coefficient_gradings or {}
        # xreplace, which is much faster than subs, is enough here: the keys are symbols and the values are numbers, so
        # nothing has to be matched or put in order. It needs sympy objects.
        values = {symbol: sympy.sympify(value) for symbol, value in self.coefficient_subs.items()}
        self.specialized_differentials = self.differentials if not values else {
            g: Differential(sympy.sympify(d.expression).xreplace(values), coeff_mod=coeff_mod)
            for g, d in self.differentials.items()}
        self._differential_words: dict[Symbol, list[tuple[int, tuple[Symbol, ...]]]] | None = None
        # filled in by differential_words()
        self._indexed_differential_words: tuple[dict[int, int], dict[int, list[tuple[int, tuple[int, ...]]]]] | None = (
            None)
        # filled in by indexed_differential_words()
        self._differential_constants: list[int] | None = None
        # filled in by differential_constants()
        self._bilinearized_slots: list[tuple[int, int, int, tuple[int, ...], tuple[int, ...]]] | None = None
        # filled in by bilinearized_slots()
        self._bilinearized_layout: SparseGradedLayout | None = None
        # filled in by bilinearized_layout()
        self._filtered_layout: SparseFilteredLayout | None = None
        # filled in by _bilin_spectral_poly_from_factors()
        self._destabilized: Destabilized | None = None
        # filled in by destabilized()
        if spec_poly and grading_mod != 0:
            raise ValueError(f"Spectral sequence computations only available when grading_mod=0 != {grading_mod}")
        self.spec_poly=spec_poly
        self.augmentations: list[dict[Symbol, int]] | None = None
        # The solver's compressed solutions, or the table of aug_source, both keyed by the commutative symbols
        self.augmentations_compressed: Sequence[dict[Symbol, Any]] | None = None
        self.aug_source = aug_source
        self.aug_shortcut = aug_shortcut
        self.n_augs: int | None = None
        self.n_augs_compressed: int | None = None
        self.bilin_polys: dict[tuple[int, int], Expr] = {}
        self.lin_poly_list: list[Expr] | None = None
        self.bilin_poly_list: list[Expr] | None = None
        # Pairs (i, j) of augmentations whose bilinearized differential has d^2 != 0, found by set_all_bilin
        self.bilin_d_squared_failures: list[tuple[int, int]] = []
        # The format of the pickle this DGA was loaded from (from_pickle), or None for a DGA computed here
        self.pickle_format: int | None = None
        self.homotopy_classes: list[list[int]] | None = None
        # filled in by set_homotopy_classes()
        self.n_homotopy_classes: int | None = None
        self.lazy_augs = lazy_augs
        self.lazy_bilin = lazy_bilin
        self.aug_fill_na = aug_fill_na
        if lazy_augs and not lazy_bilin:
            raise ValueError("DGA cannot autocompute bilinearized polys without autocomputing augmentations")

        # Variables needed to setup augs
        self._aug_vars_set = False
        self.aug_comm_symbols_to_symbols: dict[Symbol, Symbol] = {}
        self.aug_symbols_to_comm_symbols: dict[Symbol, Symbol] = {}
        self.aug_analysis_table: list[Any] | None = None
        self.aug_polys: list[Expr] = []
        if not lazy_augs:
            self.set_aug_data()
            self.set_augmentations()
            if not lazy_bilin:
                self.set_all_bilin()

    def degree(self, term: Expr) -> int:
        """Degree of a monomial, from the gradings of its generators and coefficient variables, mod grading_mod.

        :param term: sympy monomial
        :return: int
        """
        degree = 0
        for factor in sympy.Mul.make_args(term):
            if factor.is_number:
                continue
            base, exp = factor.as_base_exp()
            grading = self.gradings[base] if base in self.gradings else self.coefficient_gradings[base]
            degree += grading * int(exp)
        return degree % self.grading_mod if self.grading_mod else degree

    def apply_differential(self, expr: Expr) -> Expr:
        """d(expr) by the Leibniz rule d(xy) = d(x)y + (-1)^{|x|} x d(y), with coefficients reduced mod coeff_mod.
        Uses the differentials before coefficient_subs. Factors that are not generators, such as integers and the t_j
        of LCH, are coefficients with d = 0.

        :param expr: sympy polynomial in the generators
        :return: sympy expression
        """
        return self._apply_differential(expr, self._differential_expressions())

    def check_d_squared(self) -> list[Any]:
        """Generators g with d(d(g)) != 0. An empty list means d^2 = 0.

        :return: list of generators
        """
        diff = self._differential_expressions()
        if not self.commutative:
            return [g for g, d in diff.items() if self._apply_differential(d, diff) != 0]
        to_commutative = {s: sympy.Symbol(s.name, commutative=True) for s in self.symbols}
        output = []
        for g, d in diff.items():
            d_squared = sympy.expand(sympy.sympify(self._apply_differential(d, diff)).subs(to_commutative))
            if Differential(d_squared, coeff_mod=self.coeff_mod).expression != 0:
                output.append(g)
        return output

    def _differential_expressions(self) -> dict[Symbol, Expr]:
        """The differentials as sympy expressions, keyed by generator."""
        return {g: sympy.sympify(d.expression) for g, d in self.differentials.items()}

    def _apply_differential(self, expr: Expr, diff: dict[Symbol, Expr]) -> Expr:
        output = 0
        for term in sympy.Add.make_args(sympy.expand(expr)):
            commuting, non_commuting = term.args_cnc()
            coeff = 1
            factors = []
            for f in commuting + non_commuting:
                base, exp = f.as_base_exp()
                if base in diff:
                    factors += [base] * int(exp)
                else:
                    coeff *= f
            degree_so_far = 0
            for k, factor in enumerate(factors):
                sign = (-1) ** (degree_so_far % 2)
                output += sign * coeff * sympy.Mul(*factors[:k]) * diff[factor] * sympy.Mul(*factors[k + 1:])
                degree_so_far += self.gradings[factor]
        return Differential(sympy.expand(output), coeff_mod=self.coeff_mod).expression

    def get_cylinder(
        self, spec_poly: bool = False, lazy_augs: bool = False, lazy_bilin: bool = False, aug_fill_na: int | None = None
    ) -> DGA:
        """Return the Baues-Lemaire cylinder of this DGA.

        Each generator x gets three copies: xL and xR in the same degree as x, and xH one degree higher. The
        differentials are d(xL) = d(x) with every generator replaced by its L copy (likewise for R), and
        d(xH) = xR - xL + the sum over monomials x_1...x_n of d(x) of x_1L ... x_(i-1)L x_iH x_(i+1)R ... x_nR.
        No Koszul signs are inserted, so d^2 = 0 holds only mod 2, and NotImplementedError is raised unless
        coeff_mod is 2. (The signs are left out until their convention is checked against a published source.)
        The specialized differentials are used, so the coefficient variables (such as the t's) are already
        substituted.
        """
        if self.coeff_mod != 2:
            raise NotImplementedError(
                f"The Baues-Lemaire cylinder is built without Koszul signs, so d^2 = 0 holds only mod 2: it needs "
                f"coeff_mod=2, not {self.coeff_mod}")
        symbols_l = {v: sympy.Symbol(v.name + 'L', commutative=False) for v in self.symbols}
        symbols_r = {v: sympy.Symbol(v.name + 'R', commutative=False) for v in self.symbols}
        symbols_h = {v: sympy.Symbol(v.name + 'H', commutative=False) for v in self.symbols}

        cyl_gradings: dict[Symbol, int] = {}
        for k, v in self.gradings.items():
            cyl_gradings[symbols_l[k]] = v
            cyl_gradings[symbols_r[k]] = v
            cyl_gradings[symbols_h[k]] = v + 1

        cyl_diffs: dict[Symbol, Differential] = {}
        for k, d in self.specialized_differentials.items():
            poly = sympy.sympify(d.expression)
            diff_l = poly.subs(symbols_l, simultaneous=True)
            diff_r = poly.subs(symbols_r, simultaneous=True)
            diff_h = symbols_r[k] - symbols_l[k]
            if not poly.is_number:
                for monom, coeff in dict(poly.as_coefficients_dict()).items():
                    factors = word_factors(monom)
                    for i in range(len(factors)):
                        factor_1 = prod([symbols_l[s] for s in factors[:i]])
                        factor_2 = prod([symbols_r[s] for s in factors[i + 1:]])
                        diff_h += coeff * factor_1 * symbols_h[factors[i]] * factor_2
            cyl_diffs[symbols_l[k]] = Differential(expression=diff_l, coeff_mod=self.coeff_mod)
            cyl_diffs[symbols_r[k]] = Differential(expression=diff_r, coeff_mod=self.coeff_mod)
            cyl_diffs[symbols_h[k]] = Differential(expression=diff_h, coeff_mod=self.coeff_mod)
        return DGA(
            gradings=cyl_gradings,
            differentials=cyl_diffs,
            filtration_levels=self.filtration_levels,
            coeff_mod=self.coeff_mod,
            grading_mod=self.grading_mod,
            spec_poly=spec_poly,
            lazy_augs=lazy_augs, lazy_bilin=lazy_bilin,
            aug_fill_na=aug_fill_na
        )

    def pickle(self, file_name: str, compress: bool = True) -> None:
        """Save the DGA and its augmentation data to file_name. With compress, only the compressed augmentations
        (with UNSET_VAR for free generators) are stored, or the table of an aug_source as it is. aug_fill_na, the
        aug_source and aug_shortcut themselves, the homotopy classes and the cylinder are not stored."""
        storage: dict[str, Any] = {'format': PICKLE_FORMAT}
        # Required for init
        storage['gradings'] = self.gradings
        storage['differentials'] = self.differentials
        storage['filtration_levels'] = self.filtration_levels
        storage['bilin_polys'] = self.bilin_polys
        storage['lin_poly_list'] = self.lin_poly_list
        storage['bilin_poly_list'] = self.bilin_poly_list
        storage['coeff_mod'] = self.coeff_mod
        storage['grading_mod'] = self.grading_mod
        storage['coefficient_subs'] = self.coefficient_subs
        storage['coefficient_gradings'] = self.coefficient_gradings
        storage['commutative'] = self.commutative
        storage['lin_only'] = self.lin_only
        storage['homology_max_degree'] = self.homology_max_degree
        storage['spec_poly'] = self.spec_poly
        storage['bilin_d_squared_failures'] = self.bilin_d_squared_failures
        storage['n_augs'] = self.n_augs
        # Data we want to set up
        storage['_aug_vars_set'] = self._aug_vars_set
        storage['aug_comm_symbols_to_symbols'] = self.aug_comm_symbols_to_symbols
        storage['aug_symbols_to_comm_symbols'] = self.aug_symbols_to_comm_symbols
        storage['aug_analysis_table'] = self.aug_analysis_table
        storage['aug_polys'] = self.aug_polys
        storage['augmentations_compressed'] = self.augmentations_compressed
        if compress:
            storage['augmentations'] = None
        else:
            storage['augmentations'] = self.augmentations
        with open(file_name, 'wb') as f:
            pickle.dump(storage, f)

    @classmethod
    def from_pickle(cls, file_name: str, decompress: bool = False) -> DGA:
        """Load a DGA saved with pickle (also from before the package moved to legendrian_links). Nothing is recomputed;
        with decompress, the augmentations are expanded from the compressed ones when they were not stored. The stored
        polynomials are then kept only when they are for that same list, and not when they were computed for some of the
        augmentations (fill_na), nor from pickles before format 2, where some can belong to an older list. A warning
        says when the polynomials that are kept come from only some of the augmentations (has_all_polynomials), or from
        a pickle before format 2. dga.pickle_format is the file's format (PICKLE_FORMAT when it was saved by this code,
        0 when it is older than the format key). Pickles before format 2 do not say whether spec_poly was set or which
        pairs had d^2 != 0. The DGA has no aug_source or aug_shortcut: it keeps the stored list, and calling
        set_augmentations on it runs the solver. Python's pickle can run code from the file it opens, so load only files
        you trust."""
        with open(file_name, 'rb') as f:
            storage = _Unpickler(f).load()
        dga = DGA(
            gradings=storage['gradings'],
            differentials=storage['differentials'],
            filtration_levels=storage['filtration_levels'],
            coeff_mod=storage['coeff_mod'],
            grading_mod=storage['grading_mod'],
            spec_poly=storage.get('spec_poly', False),
            lazy_augs=True,
            lazy_bilin=True,
            coefficient_subs=storage.get('coefficient_subs'),
            coefficient_gradings=storage.get('coefficient_gradings'),
            commutative=storage.get('commutative', False),
            lin_only=storage.get('lin_only', False),
            homology_max_degree=storage.get('homology_max_degree')
        )
        dga.pickle_format = storage.get('format', 0)
        dga._aug_vars_set = storage.get('_aug_vars_set')
        dga.aug_comm_symbols_to_symbols = storage.get('aug_comm_symbols_to_symbols')
        dga.aug_symbols_to_comm_symbols = storage.get('aug_symbols_to_comm_symbols')
        dga.aug_analysis_table = storage.get('aug_analysis_table')
        dga.aug_polys = storage.get('aug_polys')
        dga.bilin_polys = storage.get('bilin_polys')
        dga.lin_poly_list = storage.get('lin_poly_list')
        dga.bilin_poly_list = storage.get('bilin_poly_list')
        dga.bilin_d_squared_failures = storage.get('bilin_d_squared_failures') or []
        dga.augmentations_compressed = storage.get('augmentations_compressed')
        if dga.augmentations_compressed is not None:
            dga.n_augs_compressed = len(dga.augmentations_compressed)
        dga.augmentations = storage.get('augmentations')
        dga.n_augs = storage.get('n_augs')
        if dga.n_augs is None and dga.augmentations is not None:
            dga.n_augs = len(dga.augmentations)
        if decompress and dga.augmentations is None:
            polynomials_stored = (dga.bilin_polys, dga.lin_poly_list, dga.bilin_poly_list,
                                  dga.bilin_d_squared_failures)
            dga.decompress_augmentations()
            assert dga.augmentations is not None
            # A list made with fill_na is shorter than the full one unless no generator is free, when the two are equal.
            # Before format 2, polynomials of an older list could stay when a shorter list replaced it
            if (dga.pickle_format >= 2
                    and {i for i, _ in polynomials_stored[0] or {}} == set(range(len(dga.augmentations)))):
                (dga.bilin_polys, dga.lin_poly_list, dga.bilin_poly_list,
                 dga.bilin_d_squared_failures) = polynomials_stored
        if dga.bilin_polys and dga.pickle_format < 2:
            LOG.warning(f"{file_name} is an old pickle (format {dga.pickle_format}): if fill_na was used after its "
                        "polynomials were computed, some of them belong to other augmentations. Compute them again")
        elif dga.bilin_polys and dga.augmentations_compressed is not None and not dga.has_all_polynomials():
            LOG.warning(f"The polynomials in {file_name} come from only {len({i for i, _ in dga.bilin_polys})} of the "
                        f"{dga._count_augs_from_compressed()} augmentations (fill_na)")
        return dga

    def get_verbose_subs_from_aug(self, aug: dict[Symbol, Expr]) -> dict[Symbol, Expr | int]:
        """Return a copy of aug extended to all generators, with value 0 on generators aug leaves out (those of nonzero
        degree). aug itself is not changed.

        :param aug: dict
        :return: dict
        """
        verbose = dict(aug)
        for s in self.symbols:
            verbose.setdefault(s, 0)
        return verbose

    def get_bilin_differential(
        self, aug_1: dict[Symbol, Expr], aug_2: dict[Symbol, Expr]
    ) -> dict[Symbol, Differential]:
        """The bilinearized differential for the augmentations aug_1 (left factors) and aug_2 (right factors), from
        the differentials after coefficient_subs, keyed by generator. ValueError where d^2 = 0 can fail
        (_check_bilinearization_is_defined)."""
        self._check_bilinearization_is_defined()
        subs_1 = self.get_verbose_subs_from_aug(aug_1)
        subs_2 = self.get_verbose_subs_from_aug(aug_2)
        output = {}
        for g, v in self.specialized_differentials.items():
            bi_diff = v.bilinearize(subs_1, subs_2)
            output[g] = bi_diff
        return output

    def differential_words(self) -> dict[Symbol, Any]:
        """The differentials after coefficient_subs as lists of terms {generator: [(coefficient, word), ...]}, with
        each word the tuple of its generators in order and powers written out (x**2*y -> (x, x, y)). Computed once.
        Every factor of a word must be a generator, so the coefficients must already be numbers."""
        if self._differential_words is None:
            words = {}
            for g, d in self.specialized_differentials.items():
                terms = []
                for monom, coeff in sympy.sympify(d.expression).as_coefficients_dict().items():
                    if monom == 1:
                        continue
                    word = tuple(word_factors(monom))
                    if any(s not in self.gradings for s in word) or not coeff.is_Integer:
                        raise ValueError(f"The term {coeff * monom} of the differential of {g} is not an integer "
                                         f"times a word in the generators")
                    terms.append((int(coeff), word))
                words[g] = terms
            self._differential_words = words
        return self._differential_words

    def indexed_differential_words(self) -> Any:
        """differential_words with every generator replaced by its position in self.gradings, together with the
        gradings by position: ({position: grading}, {position of g: [(coefficient, word of positions), ...]}).
        Computed once."""
        if self._indexed_differential_words is None:
            position = {g: i for i, g in enumerate(self.gradings)}
            gradings = dict(enumerate(self.gradings.values()))
            words = {
                position[g]: [(coeff, tuple(position[s] for s in word)) for coeff, word in terms]
                for g, terms in self.differential_words().items()
            }
            self._indexed_differential_words = (gradings, words)
        return self._indexed_differential_words

    def differential_constants(self) -> list[int]:
        """The constant terms of the differentials after coefficient_subs, which differential_words leaves out, in the
        order of self.gradings. Computed once. ValueError if one is not an integer."""
        if self._differential_constants is None:
            constants = []
            for g in self.gradings:
                expression = sympy.sympify(self.specialized_differentials[g].expression)
                constant = sympy.sympify(expression.as_coefficients_dict().get(sympy.S.One, 0))
                if not constant.is_Integer:
                    raise ValueError(f"The constant term {constant} of the differential of {g} is not an integer")
                constants.append(int(constant))
            self._differential_constants = constants
        return self._differential_constants

    def exact_values(self, aug: Mapping[Symbol, Any]) -> list[int]:
        """The values of aug as Python integers in the order of self.gradings. Generators that are missing from aug
        count as 0. Unlike augmentation_values, it raises ValueError for a key that is not a generator, and for a value
        that is not an integer: it takes what operator.index takes, such as int and sympy's Integer, but not 1/2 or 2.0.
        It does not check that aug is an augmentation."""
        values = dict.fromkeys(self.gradings, 0)
        for g, value in aug.items():
            if g not in values:
                raise ValueError(f"{g!r} is not a generator of the DGA")
            try:
                values[g] = operator.index(value)
            except TypeError:
                raise ValueError(f"The value {value!r} on {g} is not an integer") from None
        return list(values.values())

    def augmentation_failure(self, values: Sequence[int]) -> str | None:
        """Why the values that exact_values gives are not an augmentation, at the first generator where they fail, or
        None if they are one. An augmentation e is 0 on the generators of nonzero degree, and e(d x) = 0 for every
        generator x, with the constant term of d x included. All this is mod coeff_mod, unless that is 0."""
        def reduced(value: int) -> int:
            return value % self.coeff_mod if self.coeff_mod else value

        _, words = self.indexed_differential_words()
        constants = self.differential_constants()
        for i, (g, degree) in enumerate(self.gradings.items()):
            if degree != 0 and reduced(values[i]):
                return f"the value on {g} is {values[i]}, not 0, and {g} has degree {degree}"
            image = reduced(constants[i] + sum(coeff * _word_value(values, word) for coeff, word in words[i]))
            if image:
                return f"the differential of {g} is sent to {image}, not to 0"
        return None

    def is_augmentation(self, aug: Mapping[Symbol, Any]) -> bool:
        """Whether aug, {generator: value}, is an augmentation to Z/coeff_mod, or to Z when coeff_mod is 0: it is 0 on
        the generators of nonzero degree, and e(d x) = 0 for every generator x (Lipshitz and Ng, arXiv:2308.13482v2,
        Section 2.1). The values of the coefficient variables, such as t = -1, are those of coefficient_subs. Generators
        that are missing from aug count as 0. ValueError for a key that is not a generator and for a value that is not
        an integer (exact_values)."""
        return self.augmentation_failure(self.exact_values(aug)) is None

    def integral_homology(
        self, aug_1: Mapping[Symbol, Any], aug_2: Mapping[Symbol, Any] | None = None
    ) -> dict[int, integral.AbelianGroup]:
        """The bilinearized homology {degree: group} over Z, with its torsion, for two integer augmentations of a knot
        with rotation number 0: aug_1 for the letters on the left and aug_2 for those on the right. Without aug_2 it is
        the linearized homology of aug_1. ValueError for values that are not an augmentation, and for a DGA that this
        does not cover. See integral.integral_homology."""
        return integral.integral_homology(self, aug_1, aug_2)

    def proves_no_torsion(self, all_degrees: bool = False, time_limit: float | None = 60) -> no_torsion.NoTorsionResult:
        """Try to prove that the linearized homology over Z of a knot with rotation number 0 has no torsion for any
        integer augmentation. The status of the result is 'proved', 'no integer augmentations' or 'not decided', and the
        last one doesn't say that there is torsion. The result is true only for 'proved', so False doesn't mean torsion.
        This doesn't cover the bilinearized homology of two different augmentations, which can still have torsion.
        By default only the degrees k <= -1 are tested, and all_degrees=True tests every degree. The time_limit is in
        seconds, None for no limit. See no_torsion.proves_no_torsion."""
        return no_torsion.proves_no_torsion(self, all_degrees, time_limit)

    def augmentation_values(self, aug: dict[Symbol, Expr | int]) -> list[int]:
        """The values of an augmentation as a list of ints in the order of self.gradings. Generators missing from
        aug count as 0. An augmentation vanishes outside degree 0, which bilinearized_slots relies on, so a nonzero
        value on a generator of nonzero degree raises ValueError."""
        values = [int(aug.get(g, 0)) for g in self.gradings]
        for value, (g, grading) in zip(values, self.gradings.items(), strict=True):
            if value and grading != 0:
                raise ValueError(f"The augmentation is {value} on {g}, which has degree {grading}, not 0")
        return values

    def bilinearized_slots(self) -> list[Any]:
        """The places where a term of a differential can contribute to a bilinearized differential, with generators
        numbered by their position in self.gradings. Computed once.

        A term c * w_1 ... w_k of d(g) contributes c * aug_1(w_1 ... w_{i-1}) * aug_2(w_{i+1} ... w_k) to the
        coefficient of w_i in the bilinearized d(g), for each i. Augmentations vanish outside degree 0, so this can
        only be nonzero when every letter but w_i has degree 0. Each such (term, i) is a slot
        (g, w_i, c, (w_1, ..., w_{i-1}), (w_{i+1}, ..., w_k)), and the other ones are left out."""
        if self._bilinearized_slots is None:
            gradings, words = self.indexed_differential_words()
            slots: list[tuple[Any, ...]] = []
            for g, terms in words.items():
                for coeff, word in terms:
                    nonzero_degree = [i for i, x in enumerate(word) if gradings[x] != 0]
                    if len(nonzero_degree) > 1:
                        continue
                    positions = nonzero_degree if nonzero_degree else range(len(word))
                    slots.extend((g, word[i], coeff, word[:i], word[i + 1:]) for i in positions)
            self._bilinearized_slots = slots
        return self._bilinearized_slots

    def bilinearized_factors(self, values: list[int]) -> tuple[list[Any], ...]:
        """For an augmentation given by augmentation_values, the factors it brings to each slot of
        bilinearized_slots as the left and as the right augmentation: (left, right) with left[s] = c * aug(w_1 ...
        w_{i-1}) and right[s] = aug(w_{i+1} ... w_k) for slot s. The bilinearized differential for (aug_1, aug_2) has
        the term left_1[s] * right_2[s] * w_i in d(g) for each slot s, so these are computed once per augmentation
        rather than once per pair."""
        left, right = [], []
        for _, _, coeff, before, after in self.bilinearized_slots():
            left.append(coeff * _word_value(values, before))
            right.append(_word_value(values, after))
        return left, right

    def _check_bilinearization_is_defined(self) -> None:
        """Raise ValueError when (bi)linearized homology is not defined: with grading_mod odd and coeff_mod not 2. An
        augmentation can then be nonzero on generators x of odd degree, where the Leibniz sign (-1)^|x| is not defined
        mod grading_mod, and the linear part of the differential need not square to zero. Example: the knot
        PlatDiagram(4, [1, 1, 0, 0, 2, 1]) over Z/3 with grading_mod 1. Augmentations and their counts make sense."""
        if self.grading_mod % 2 and self.coeff_mod != 2:
            raise ValueError(f"With grading_mod {self.grading_mod} (odd) the signs (-1)^|x| are not defined, so "
                             f"(bi)linearized homology needs coeff_mod 2, not {self.coeff_mod}")

    def _clear_bilin_polys(self) -> None:
        """Forget the (bi)linearized polynomials, which are numbered by the current list of augmentations."""
        self.bilin_polys = {}
        self.lin_poly_list = self.bilin_poly_list = None
        self.bilin_d_squared_failures = []

    def bilin_poincare_poly(self, aug_1: dict[Symbol, Expr | int], aug_2: dict[Symbol, Expr | int]) -> Expr:
        """The Poincare polynomial of the bilinearized homology for aug_1 (left factors) and aug_2 (right factors).

        It equals ChainComplex(self.gradings, self.get_bilin_differential(aug_1, aug_2)).poincare_poly() but works on
        integers: each slot of bilinearized_slots adds c * aug_1(w_1 ... w_{i-1}) * aug_2(w_{i+1} ... w_k) to the
        coefficient of w_i in the bilinearized d(g), and the ranks come from sparse elimination. Generators missing
        from an augmentation count as 0. ValueError where the homology is not defined
        (_check_bilinearization_is_defined)."""
        self._check_bilinearization_is_defined()
        left_1, _ = self.bilinearized_factors(self.augmentation_values(aug_1))
        _, right_2 = self.bilinearized_factors(self.augmentation_values(aug_2))
        return self._bilin_poincare_poly_from_factors(left_1, right_2)

    def _bilin_columns(self, left_1: list[Any], right_2: list[Any]) -> dict[int, dict[int, int]]:
        """The bilinearized differential from the left factors of aug_1 and the right factors of aug_2, as sparse
        integer columns {position of g: {position of x: coefficient}}."""
        columns: dict[int, dict[int, int]] = {}
        for (g, x, _, _, _), a, b in zip(self.bilinearized_slots(), left_1, right_2, strict=True):
            c = a * b
            if c:
                column = columns.setdefault(g, {})
                column[x] = column.get(x, 0) + c
        return columns

    def _bilin_d_squared_is_zero(self, columns: dict[int, dict[int, int]]) -> bool:
        """Whether the bilinearized differential given by its sparse columns (as _bilin_columns gives them) squares to
        zero, with coefficients mod coeff_mod. It does for an LCH DGA, but need not for an algebra that is not a DGA
        in the usual sense, such as the RSFT tensor algebra (rsft_algebra='tensor')."""
        for column in columns.values():
            square: dict[int, int] = {}
            for x, c in column.items():
                for y, e in columns.get(x, {}).items():
                    square[y] = square.get(y, 0) + c * e
            if any(v % self.coeff_mod if self.coeff_mod else v for v in square.values()):
                return False
        return True

    def _bilin_poincare_poly_from_factors(self, left_1: list[Any], right_2: list[Any]) -> Expr:
        """bilin_poincare_poly from the left factors of aug_1 and the right factors of aug_2, as bilinearized_factors
        gives them."""
        return self._bilin_poincare_poly_from_columns(self._bilin_columns(left_1, right_2))

    def _bilin_poincare_poly_from_columns(self, columns: dict[int, dict[int, int]]) -> Expr:
        """bilin_poincare_poly from the bilinearized differential's sparse columns."""
        return self.bilinearized_layout().poincare_poly(columns)

    def bilinearized_layout(self) -> SparseGradedLayout:
        """The generators by position, sorted by degree. Every pair of augmentations has the same ones, so this is
        computed once."""
        if self._bilinearized_layout is None:
            gradings, _ = self.indexed_differential_words()
            self._bilinearized_layout = SparseGradedLayout(gradings, coeff_mod=self.coeff_mod,
                                                           grading_mod=self.grading_mod,
                                                           max_degree=self.homology_max_degree)
        return self._bilinearized_layout

    def destabilized(self) -> Destabilized:
        """This DGA with pairs of generators cancelled, and the power of coeff_mod by which its counts are smaller (see
        algebra/destabilize.py). Computed once. destabilized().count_augmentations() counts all augmentations, whatever
        aug_fill_na is, and stores nothing in this DGA. ValueError for a DGA that destabilize.destabilize refuses."""
        if self._destabilized is None:
            from .destabilize import destabilize
            self._destabilized = destabilize(self)
        return self._destabilized

    def linearized_poincare_counts(self, lane_bits: int | None = None, destabilize: bool = False) -> dict[Expr, int]:
        """{linearized homology Poincare polynomial: number of augmentations with it} over all augmentations, over
        Z/2, without expanding the compressed augmentations (see algebra/bitsliced.py). The polynomials are the ones
        bilin_poincare_poly(aug, aug) gives, and the counts add up to n_augs.

        :param lane_bits: at most 2^lane_bits augmentations are handled at once (default bitsliced.LANE_BITS_DEFAULT)
        :param destabilize: count on the smaller DGA of destabilized() and multiply. The answer is the same. It does not
            search for the augmentations of this DGA, and changes nothing that is stored about them. ValueError for a
            DGA that destabilize.destabilize refuses
        """
        if destabilize:
            smaller = self.destabilized()
            counts = smaller.dga.linearized_poincare_counts(lane_bits=lane_bits)
            return {poly: smaller.multiplier * n for poly, n in counts.items()}
        from . import bitsliced
        if lane_bits is None:
            lane_bits = bitsliced.LANE_BITS_DEFAULT
        return bitsliced.linearized_poincare_polys(self, lane_bits=lane_bits)

    def bilin_spectral_poly(self, aug_1: dict[Symbol, Expr], aug_2: dict[Symbol, Expr]) -> Expr:
        """The spectral sequence Poincare polynomial of the bilinearized complex for aug_1 (left factors) and aug_2
        (right factors), filtered by self.filtration_levels. It equals SpectralSequence(self.gradings,
        self.get_bilin_differential(aug_1, aug_2), self.filtration_levels, ...).poincare_poly() but works on sparse
        integer columns (SparseFilteredLayout). ValueError where the homology is not defined
        (_check_bilinearization_is_defined)."""
        self._check_bilinearization_is_defined()
        left_1, _ = self.bilinearized_factors(self.augmentation_values(aug_1))
        _, right_2 = self.bilinearized_factors(self.augmentation_values(aug_2))
        return self._bilin_spectral_poly_from_factors(left_1, right_2)

    def bilin_spectral_representatives(
        self, aug_1: dict[Symbol, Expr], aug_2: dict[Symbol, Expr]
    ) -> dict[tuple[int, int, int], list[dict[Symbol, Any]]]:
        """Chains of generators whose classes form a basis of each page of the spectral sequence that
        bilin_spectral_poly counts: the value at (k, f, d) is a basis of E_{k+1}^{f, d}, one chain ({generator:
        coefficient}) for each unit of the coefficient of r^k p^f q^d. See SparseFilteredLayout.representatives.
        ValueError where the homology is not defined (_check_bilinearization_is_defined)."""
        self._check_bilinearization_is_defined()
        left_1, _ = self.bilinearized_factors(self.augmentation_values(aug_1))
        _, right_2 = self.bilinearized_factors(self.augmentation_values(aug_2))
        generators = list(self.gradings)
        reps = self._spectral_layout().representatives(self._bilin_columns(left_1, right_2))
        return {key: [{generators[i]: c for i, c in chain.items()} for chain in chains] for key, chains in reps.items()}

    def _spectral_layout(self) -> SparseFilteredLayout:
        """The SparseFilteredLayout of the generators by position, built once."""
        if self._filtered_layout is None:
            gradings, _ = self.indexed_differential_words()
            levels = {i: self.filtration_levels[g] for i, g in enumerate(self.gradings)}
            self._filtered_layout = SparseFilteredLayout(gradings, levels, coeff_mod=self.coeff_mod)
        return self._filtered_layout

    def _bilin_spectral_poly_from_factors(self, left_1: list[int], right_2: list[int]) -> Expr:
        """bilin_spectral_poly from the factors of the two augmentations, as bilinearized_factors gives them."""
        return self._spectral_layout().poincare_poly(self._bilin_columns(left_1, right_2))

    @utils.log_start_stop
    def set_all_bilin(self) -> None:
        """Poincare polynomials of the (bi)linearized homologies for all pairs of augmentations. In a commutative DGA
        only the linearized ones (i == j) are computed: bilinearizing with two different augmentations depends on the
        order of the factors, which the commutative quotient forgets. With lin_only, likewise only the linearized
        ones are computed, and bilin_poly_list is left as None. The pairs are handled together
        (algebra/bilinearized.py), except with spec_poly, since spectral sequences need more than ranks, and for
        integer augmentations (coeff_mod 0).

        Each bilinearized differential is checked for d^2 = 0. The pairs where it fails are kept in
        bilin_d_squared_failures and reported in a warning: their polynomials are not the ranks of a homology.
        ValueError for an odd grading_mod over a field of odd characteristic (_check_bilinearization_is_defined)."""
        self._check_bilinearization_is_defined()
        if self.augmentations is None:
            raise ValueError("Set the augmentations (set_augmentations) before the bilinearized polys")
        self._clear_bilin_polys()
        if self.spec_poly or self.coeff_mod == 0:
            self._set_bilin_polys_pair_by_pair(self.augmentations)
        else:
            self.bilin_polys, self.bilin_d_squared_failures = bilinearized.all_poincare_polys(self)
        LOG.info(f"Computed {len(self.bilin_polys)} bilinearized Poincare polys")
        if self.bilin_d_squared_failures:
            LOG.warning(f"{len(self.bilin_d_squared_failures)} of {len(self.bilin_polys)} (bi)linearized complexes "
                        f"have d^2 != 0, so their polynomials are not homology (see bilin_d_squared_failures)")
        self.lin_poly_list = sorted(
            polynomials.unique_elements([v for k, v in self.bilin_polys.items() if k[0] == k[1]]),
            key=str
        )
        if self.lin_only:
            self.bilin_poly_list = None
        else:
            self.bilin_poly_list = sorted(
                polynomials.unique_elements(self.bilin_polys.values()),
                key=str
            )

    def _set_bilin_polys_pair_by_pair(self, augmentations: list[dict[Symbol, int]]) -> None:
        """Set bilin_polys and bilin_d_squared_failures for these augmentations, one pair after the other."""
        n_augs = len(augmentations)
        factors = [self.bilinearized_factors(self.augmentation_values(aug)) for aug in augmentations]
        for i in range(n_augs):
            for j in range(n_augs):
                if (self.commutative or self.lin_only) and i != j:
                    continue
                columns = self._bilin_columns(factors[i][0], factors[j][1])
                if not self._bilin_d_squared_is_zero(columns):
                    self.bilin_d_squared_failures.append((i, j))
                if self.spec_poly:
                    self.bilin_polys[(i, j)] = self._spectral_layout().poincare_poly(columns)
                else:
                    self.bilin_polys[(i, j)] = self._bilin_poincare_poly_from_columns(columns)
                LOG.debug(f"Computed {len(self.bilin_polys)} bilinearized Poincare polys so far")

    def are_homotopy_equivalent(self, aug_1: dict[Symbol, Any], aug_2: dict[Symbol, Any]) -> bool:
        """Whether aug_1 and aug_2 are DGA homotopic: e_1 - e_2 = K d for an (e_1, e_2)-derivation K of degree +1. This
        is a linear system over Z/coeff_mod, the bilinearized differential from degree 0 to degree -1 (the argument is
        in algebra/homotopy.py). For a knot with one base point it is isomorphism in Aug_+ (NRSSZ arXiv:1502.04939v3,
        Proposition 5.19), unless grading_mod is 1: t then has degree -1 mod 1, so a homotopy can be nonzero on t, while
        K(t) = 0 here, so the classes can be finer. homotopy.homotopy gives the K."""
        return homotopy.homotopy(self, aug_1, aug_2) is not None

    @utils.log_start_stop
    def set_homotopy_classes(self, method: str | None = None) -> None:
        """Group self.augmentations into homotopy classes: self.homotopy_classes (lists of indices into
        self.augmentations) and self.n_homotopy_classes. Needs the decompressed augmentations, since classes are
        found among them. See homotopy.homotopy_classes for method."""
        if self.augmentations is None:
            raise ValueError("Set the decompressed augmentations (set_augmentations with decompress=True) first")
        self.homotopy_classes = homotopy.homotopy_classes(self, self.augmentations, method=method)
        self.n_homotopy_classes = len(self.homotopy_classes)
        LOG.info(f"Found {self.n_homotopy_classes} homotopy classes of {len(self.augmentations)} augmentations")

    def homotopy_cardinality(self, automorphisms: Callable[[int], int | None] | None = None) -> homotopy.Cardinality:
        """The homotopy cardinality of the augmentation category over F_q, q = coeff_mod, or None with the reason
        (homotopy.homotopy_cardinality, which explains automorphisms). Sets the homotopy classes first if needed.
        Raises ValueError, before any of that, for a short list of augmentations or a homology_max_degree."""
        if self.augmentations is not None:      # otherwise set_homotopy_classes says what is missing
            homotopy.check_cardinality_data(self)
        if self.homotopy_classes is None:
            self.set_homotopy_classes()
        assert self.augmentations is not None and self.homotopy_classes is not None
        linearized = [
            self.bilin_polys[(i, i)] if self.bilin_polys and (i, i) in self.bilin_polys and not self.spec_poly
            else self.bilin_poincare_poly(aug, aug)
            for i, aug in enumerate(self.augmentations)]
        return homotopy.homotopy_cardinality(self, self.homotopy_classes, linearized, automorphisms)

    @utils.log_start_stop
    def set_aug_data(self) -> None:
        """Set variables needed to compute augmentations.

        :return: None
        """
        zero_graded_symbols = [g for g in self.symbols if self.gradings[g] == 0]
        LOG.info(f"DGA has {len(zero_graded_symbols)} generators with 0 grading")
        self.aug_symbols_to_comm_symbols = {g: sympy.Symbol(str(g), commutative=True) for g in zero_graded_symbols}
        self.aug_comm_symbols_to_symbols = {v: k for k, v in self.aug_symbols_to_comm_symbols.items()}
        # Only need to mod out by differentials of degree 1 elements. Gradings are already reduced mod grading_mod,
        # so degree 1 is 1 % grading_mod: with grading_mod = 1 every generator has degree 0 = 1 mod 1.
        degree_one = 1 % self.grading_mod if self.grading_mod else 1
        d_expressions = {k: v.expression for k, v in self.specialized_differentials.items()
                         if self.gradings[k] == degree_one}
        LOG.info(f"Differentials required to compute augs: {len(d_expressions)}")
        # Set all non-zero graded elements to zero.
        # sympy zero, not int 0: xreplace does not sympify, and a differential that is one such
        # generator would otherwise become a plain int.
        zero_substitutions = {g: sympy.S.Zero for g in self.symbols if self.gradings[g] != 0}
        # Make polynomials in commutative variables of the deg=0 generators.
        # This is required to apply zero_set which only works with commuting variables!
        LOG.info("Eliminating degree-non-zero terms from polys")
        zeroed_polys = {
            k: sympy.sympify(v).xreplace(zero_substitutions)
            for k, v in d_expressions.items()
        }
        LOG.info("Replacing non-commutative symbols with commutative")
        commutative_polys = {
            k: v.xreplace(self.aug_symbols_to_comm_symbols)
            for k, v in zeroed_polys.items()
        }
        aug_polys = polynomials.unique_elements(commutative_polys.values())
        if 0 in aug_polys:
            aug_polys.remove(0)
        LOG.info(f"Polynomials required to compute augs after simplification: {len(aug_polys)}")
        self.aug_polys = aug_polys
        # Create table to help inform batch size
        poly_to_symbols = {p: polynomials.poly_symbols(p) for p in aug_polys}
        symbol_freq = polynomials.symbol_frequencies(poly_to_symbols, self.aug_comm_symbols_to_symbols.keys())
        symbol_table = [
            {
                "symbol": k,
                "freq": v
            }
            for k, v in symbol_freq.items()
        ]
        symbol_table.sort(key=lambda d: d["freq"], reverse=True)
        running_symbol_set = set()
        for i in range(len(symbol_table)):
            running_symbol_set.add(symbol_table[i]["symbol"])
            running_polys = [k for k, v in poly_to_symbols.items() if v.issubset(running_symbol_set)]
            symbol_table[i]["n_cum_polys"] = len(running_polys)
            symbol_table[i]["poly_to_sym_ratio"] = 1.0*len(running_polys) / (i+1)
        self.aug_analysis_table = symbol_table
        LOG.info("Aug analysis table: \n" + "\n".join([str(r) for r in symbol_table]))
        self._aug_vars_set = True

    @utils.log_start_stop
    def set_augmentations(self, batch_size: int | None = None, filtered: bool = False, decompress: bool = True,
                          **source_options: Any) -> None:
        """Find the augmentations by solving the polynomial equations in self.aug_polys over Z/coeff_mod, or take them
        from self.aug_source when it is set. Without a source, self.aug_shortcut can give them instead of the solver.

        The new list replaces the old one, so this clears self.augmentations and everything numbered by it, also with
        decompress=False. If the search or the source raises, the DGA keeps what it had. A source that raises is never
        replaced by the solver.

        :param batch_size: solve in batches of this many polys (batch_zero_set); not with an aug_source. This and
            filtered do nothing when self.aug_shortcut gives the augmentations
        :param filtered: solve one filtration level at a time (filtered_zero_set); not together with batch_size, and
            not with an aug_source
        :param decompress: expand the compressed solutions into self.augmentations; otherwise only count them
        :param source_options: passed to self.aug_source, such as the limits of aug_sweep.SweepSource (max_rows=...)
        """
        found = self._find_augmentations(batch_size=batch_size, filtered=filtered, **source_options)
        self._store_compressed(found)
        self._clear_augmentations()
        if decompress:
            self.decompress_augmentations()
        else:
            self._set_n_augs_from_compressed()
            LOG.info(f"Found {self.n_augs} (uncompressed) augmentations of DGA")

    def _find_augmentations(self, batch_size: int | None = None, filtered: bool = False,
                            **source_options: Any) -> Sequence[dict[Symbol, Any]]:
        """What set_augmentations stores in self.augmentations_compressed, without storing it."""
        # this pattern is bad, because we allow 0 coeff_mod upon instance creation and then this method always runs
        if self.coeff_mod == 0:
            raise ValueError("We cannot search for augmentations over ZZ. It's too difficult :(")
        if filtered and batch_size is not None:
            raise ValueError("Cannot do batch and filtered simultaneously")
        if self.aug_source is not None and (filtered or batch_size is not None):
            raise ValueError("batch_size and filtered are options of the solver, and this DGA takes its augmentations "
                             "from its aug_source. Set aug_source to None to use the solver")
        if self.aug_source is None and source_options:
            raise TypeError(f"set_augmentations got the options {sorted(source_options)}, which only an aug_source "
                            "can take, and this DGA has none")
        if not self._aug_vars_set:
            self.set_aug_data()
        if self.aug_source is not None:
            return self._checked_table(self.aug_source(**source_options))
        found = self.aug_shortcut() if self.aug_shortcut is not None else None
        if found is None:
            return self._solve_for_augmentations(batch_size, filtered)
        return self._checked_table(found) if isinstance(found, AugTable) else found

    def _checked_table(self, table: AugTable) -> AugTable:
        """A table of augmentations keyed by the commutative symbols. ValueError unless its generators are those of
        degree 0 and its values lie in 0, ..., coeff_mod - 1."""
        table.validate(self.aug_symbols_to_comm_symbols, self.coeff_mod)
        return table.relabeled(self.aug_symbols_to_comm_symbols)

    def _solve_for_augmentations(self, batch_size: int | None, filtered: bool) -> list[dict[Symbol, Any]]:
        """The compressed solutions of self.aug_polys. With aug_fill_na set, the search does without Groebner bases:
        whether one is found depends on the platform, the thread and the speed of the computer, and with it which
        generators are left free, and so which augmentations aug_fill_na keeps."""
        comm_symbols = list(self.aug_symbols_to_comm_symbols.values())
        groebner_mode = polynomials.GROEBNER_MODE_DEFAULT if self.aug_fill_na is None else 'never'
        if batch_size is not None:
            return polynomials.batch_zero_set(
                polys=self.aug_polys, symbols=comm_symbols, modulus=self.coeff_mod, batch_size=batch_size,
                groebner_mode=groebner_mode)
        if filtered:
            comm_filtration_levels = {
                v: self.filtration_levels[k]
                for k, v in self.aug_symbols_to_comm_symbols.items()
            }
            return polynomials.filtered_zero_set(
                polys=self.aug_polys, symbols=comm_symbols,
                filtration_levels=comm_filtration_levels, modulus=self.coeff_mod, groebner_mode=groebner_mode)
        return polynomials.zero_set(polys=self.aug_polys, symbols=comm_symbols, modulus=self.coeff_mod,
                                    groebner_mode=groebner_mode)

    def _store_compressed(self, found: Sequence[dict[Symbol, Any]]) -> None:
        """Set self.augmentations_compressed and self.n_augs_compressed."""
        self.augmentations_compressed = found
        self.n_augs_compressed = len(found)
        LOG.info(f"Found {self.n_augs_compressed} compressed augmentations of DGA")

    def _clear_augmentations(self) -> None:
        """Forget the expanded list and everything numbered by it."""
        self.augmentations = self.n_augs = None
        self.homotopy_classes = self.n_homotopy_classes = None
        self._clear_bilin_polys()

    def get_compressed_augmentations(self) -> Sequence[dict[Symbol, Any]]:
        """self.augmentations_compressed, found first if it is missing. A DGA from an old pickle can have only the
        expanded list. Finding the compressed one then replaces nothing, so the expanded list, its number n_augs and
        everything numbered by it stay."""
        if self.augmentations_compressed is None:
            self._store_compressed(self._find_augmentations())
            if self.augmentations is None:
                self._set_n_augs_from_compressed()
        assert self.augmentations_compressed is not None
        return self.augmentations_compressed

    def get_decompressed_augmentations(
        self, start_i: int | None = None, end_i: int | None = None, fill_na: int | None = None
    ) -> list[Any]:
        """Expand the compressed augmentations start_i to end_i into augmentations keyed by generator. Free
        generators (UNSET_VAR) take every value, or only fill_na (default self.aug_fill_na) when it is set. The solver
        and a table (aug_source) can leave different generators free, and then fill_na keeps different subsets."""
        if fill_na is None:
            fill_na = self.aug_fill_na
        if fill_na is not None:
            LOG.info(f"Working with a subset of augmentations using default value {fill_na}")
        if start_i is None:
            start_i = 0
        if self.augmentations_compressed is None:
            raise ValueError("Find the compressed augmentations (set_augmentations) first")
        if end_i is None:
            end_i = len(self.augmentations_compressed)
        augs_compressed = self.augmentations_compressed[start_i:end_i]
        if isinstance(augs_compressed, AugTable):
            return augs_compressed.relabeled(self.aug_comm_symbols_to_symbols).expand(self.coeff_mod, fill_na)
        comm_augmentations = polynomials.expand_zero_set_from_unset(
            list(augs_compressed), modulus=self.coeff_mod, fill_na=fill_na
        )
        return [{self.aug_comm_symbols_to_symbols[k]: v for k, v in aug.items()} for aug in comm_augmentations]

    @utils.log_start_stop
    def decompress_augmentations(self, fill_na: int | None = None) -> None:
        """Set self.augmentations and self.n_augs from all the compressed augmentations. This clears the (bi)linearized
        polynomials and the homotopy classes, which are numbered by the old list.

        Which augmentations a fill_na keeps depends on the generators that the compressed list leaves free, and those
        can differ from one platform to another. They are the same everywhere when self.aug_fill_na was already set
        when that list was found."""
        # comm_augs will be a list of dicts whose keys are the commutative symbols.
        # We need to switch them back!
        if fill_na is None:
            fill_na = self.aug_fill_na
        augmentations = self.get_decompressed_augmentations(fill_na=fill_na)
        self._clear_augmentations()
        self.augmentations = augmentations
        self.n_augs = len(augmentations)
        LOG.info(f"Found {self.n_augs} augmentations of DGA")

    def _count_augs_from_compressed(self) -> int:
        """Count the augmentations without expanding them: each free generator multiplies the count by coeff_mod.
        This is the full count even when aug_fill_na is set."""
        if self.augmentations_compressed is None:
            raise ValueError("Find the compressed augmentations (set_augmentations) first")
        if isinstance(self.augmentations_compressed, AugTable):
            return self.augmentations_compressed.n_augmentations(self.coeff_mod)
        count = 0
        for aug_c in self.augmentations_compressed:
            n_unset_vars = len([k for k, v in aug_c.items() if v is polynomials.UNSET_VAR])
            count += self.coeff_mod ** n_unset_vars
        return count

    def _set_n_augs_from_compressed(self) -> None:
        """Set self.n_augs to the full count, without expanding the augmentations."""
        self.n_augs = self._count_augs_from_compressed()

    def has_all_polynomials(self) -> bool:
        """Whether bilin_polys, lin_poly_list and bilin_poly_list are for every augmentation, and not only for some of
        them (fill_na) or not computed. It also works for a DGA from a pickle, whose augmentations may not be expanded.
        ValueError when the compressed augmentations are missing."""
        return bool(self.bilin_polys) and len({i for i, _ in self.bilin_polys}) == self._count_augs_from_compressed()

    def has_all_augmentations(self) -> bool:
        """Whether self.augmentations lists every augmentation. It does not when aug_fill_na, or the fill_na of
        decompress_augmentations, filled free variables with one value, or before the augmentations are decompressed.
        Compared with the full count at each call, so it always describes the current list."""
        if self.augmentations is None or self.augmentations_compressed is None:
            return False
        return len(self.augmentations) == self._count_augs_from_compressed()
