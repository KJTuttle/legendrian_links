"""Chain complexes and spectral sequences, with their Poincare polynomials."""
from __future__ import annotations

import functools
from bisect import bisect_left, bisect_right
from collections.abc import Iterable
from typing import TYPE_CHECKING, Any

import sympy
from sympy import Expr

from .. import polynomials, utils
from ..surgery.sparse_rank import SparseMatrix, pivot_rows_by_prefix, rank_exact, rank_mod_p, reduce_with_chains
from .linear import Differential, LinearMap, Matrix

if TYPE_CHECKING:
    from sympy.core.symbol import Symbol

LOG = utils.get_logger(__name__)
PAGE_VAR = sympy.Symbol('r', commutative=True)
FILTRATION_VAR = sympy.Symbol('p', commutative=True)
# Not t, which would clash with the t_j of PlatDiagram.t_symbols
DEGREE_VAR = sympy.Symbol('q', commutative=True)


class DGBase:
    """Base class for differential graded objects which are instantiated using sympy expressions for differentials"""

    def __init__(
        self,
        gradings: dict[Symbol, int],
        differentials: dict[Symbol, Differential],
        filtration_levels: dict[Symbol, int] | None = None,
        coeff_mod: int = 0,
        grading_mod: int = 0,
    ) -> None:
        """
        :param gradings: Dictionary mapping generator -> grading.
        :param differentials: Dictionary mapping generator -> polynomial.
        :param coeff_mod: m when using Z/mZ coeffs. Must be zero or prime.
        :param grading_mod: m when using Z/mZ grading.
        """
        self.gradings = gradings
        self.symbols = self.gradings.keys()
        self.differentials = differentials
        self.filtration_levels: dict[Symbol, int] = (
            filtration_levels if filtration_levels is not None else dict.fromkeys(gradings, 1))
        self.coeff_mod = coeff_mod
        self.grading_mod = grading_mod
        self._verify_init_args()
        self._normalize_differentials_to_mod()
        self._correct_gradings()
        self._correct_filtration_levels()
        self._set_min_max_gradings()

    def get_generators_by_grading(self, grading: int) -> list[Symbol]:
        """The generators of the given grading."""
        return [k for k, v in self.gradings.items() if v == grading]

    def get_generators_by_filtration(self, filtration: int) -> list[Symbol]:
        """The generators at the given filtration level."""
        return [k for k, v in self.filtration_levels.items() if v == filtration]

    def _set_min_max_gradings(self) -> None:
        grading_values = set(self.gradings.values())
        self.max_grading = max(grading_values)
        self.min_grading = min(grading_values)

    def _correct_filtration_levels(self) -> None:
        self.max_filtration = max(self.filtration_levels.values())

    def _verify_init_args(self) -> None:
        if self.coeff_mod != 0 and not sympy.isprime(self.coeff_mod):
            raise ValueError(f"Coefficient modulus {self.coeff_mod} is not 0 or prime")
        if self.symbols != self.differentials.keys():
            raise ValueError("generators don't match in symbols and keys")
        for g, d in self.differentials.items():
            if not isinstance(d, Differential):
                raise ValueError(f"Differential for {g} is not instance of class Differential.")

    def _normalize_differentials_to_mod(self) -> None:
        # Re-wrap differentials with this DGA’s coeff_mod so printing and algebra agree
        self.differentials = {
            g: Differential(d.expression, coeff_mod=self.coeff_mod)
            for g, d in self.differentials.items()
        }

    def _correct_gradings(self) -> None:
        if self.grading_mod != 0:
            corrected_gradings = {g: self.gradings[g] % self.grading_mod for g in self.gradings}
            self.gradings = corrected_gradings


class ChainComplex(DGBase):
    """Additive chain complex instantiated from sympy expressions for differentials.

    Use this class to access chain complex homotopy invariants.
    """

    def __init__(
        self,
        gradings: dict[Symbol, int],
        differentials: dict[Symbol, Differential],
        filtration_levels: dict[Symbol, int] | None = None,
        coeff_mod: int = 0,
        grading_mod: int = 0,
    ) -> None:
        super().__init__(
            gradings=gradings,
            differentials=differentials,
            filtration_levels=filtration_levels,
            coeff_mod=coeff_mod,
            grading_mod=grading_mod
        )
        self._verify_linear_differentials()
        self._set_matrices()
        self._poincare_poly: Expr | None = None

    def rank_homology(self, grading: int) -> int:
        """:return: int rank of homology at specified grading degree: dim C_k - rank d_k - rank d_{k+1}"""
        above = grading + 1
        if self.grading_mod != 0:
            grading %= self.grading_mod
            above %= self.grading_mod
        out_of = self.matrices.get(grading)
        into = self.matrices.get(above)
        return (self.ranks.get(grading, 0) - (out_of.rank_im() if out_of is not None else 0)
                - (into.rank_im() if into is not None else 0))

    def poincare_poly(self) -> Expr:
        """:return: sympy expression for poincare polynomial"""
        if self._poincare_poly is None:
            self._poincare_poly = sympy.Add(*[self.rank_homology(k) * DEGREE_VAR ** k for k in self.ranks])
        return self._poincare_poly

    def _verify_linear_differentials(self) -> None:
        for k, v in self.differentials.items():
            if not v.is_linear():
                raise ValueError(f"Trying to instantiate ChainComplex with non-linear differential {k}: {v}")

    def _set_matrices(self) -> None:
        """For each degree i, the number of generators and the matrix (LinearMap) of d from degree i to degree i - 1,
        when both are nonzero."""
        self.ranks: dict[int, int] = {}
        self.matrices: dict[int, Matrix] = {}
        gradings: Iterable[int]
        if self.grading_mod != 0:
            gradings = polynomials.finite_field_elements(self.grading_mod)
        else:
            gradings = range(self.min_grading, self.max_grading + 1)
        for i in gradings:
            i_min_1 = i - 1
            if self.grading_mod != 0:
                i_min_1 %= self.grading_mod
            range_symbols = [s for s in self.symbols if self.gradings[s] == i_min_1]
            domain_symbols = [s for s in self.symbols if self.gradings[s] == i]
            self.ranks[i] = len(domain_symbols)
            if domain_symbols and range_symbols:
                self.matrices[i] = LinearMap(
                    coeff_dict={s: self.differentials[s].expression for s in domain_symbols},
                    range_symbols=range_symbols,
                    coeff_mod=self.coeff_mod,
                ).matrix


def sparse_poincare_poly(gradings: dict[Any, int], columns: dict[Any, dict[Any, int]], coeff_mod: int = 0,
                         grading_mod: int = 0) -> Expr:
    """Poincare polynomial of the chain complex with generators graded by gradings whose differential sends each
    generator g to the linear combination columns[g] ({generator: int}); entries outside degree |g| - 1 are ignored, as
    LinearMap ignores them. It equals ChainComplex(gradings, differentials, coeff_mod, grading_mod).poincare_poly() for
    the same differential, but needs no sympy: dim H_k = dim C_k - rank d_k - rank d_{k+1}, with each rank found by
    sparse elimination mod coeff_mod (or exactly over Q when coeff_mod is 0). For many differentials on the same
    generators, build one SparseGradedLayout and call its poincare_poly.

    :param gradings: dict generator -> int, already reduced mod grading_mod
    :param columns: dict generator -> dict generator -> int
    :param coeff_mod: 0 or a prime
    :param grading_mod: int
    :return: sympy expression in DEGREE_VAR
    """
    return SparseGradedLayout(gradings, coeff_mod=coeff_mod, grading_mod=grading_mod).poincare_poly(columns)


class SparseGradedLayout:
    """The generators of a graded vector space sorted by degree, so that sparse_poincare_poly can be computed for many
    differentials on the same generators without sorting them again each time. by_grading[k] lists the generators of
    degree k, the columns of the matrix of d_k, and row_of[k][x] is the row of a generator x of degree k - 1 in it.
    needed_degrees lists the k whose rank d_k the Poincare polynomial needs."""

    def __init__(
        self, gradings: dict[int, int], coeff_mod: int = 0, grading_mod: int = 0, max_degree: int | None = None
    ) -> None:
        """
        :param gradings: dict generator -> int, already reduced mod grading_mod
        :param coeff_mod: 0 or a prime
        :param grading_mod: int
        :param max_degree: leave the degrees above this out of the Poincare polynomial (with grading_mod 0), as for a
            DGA truncated by degree, whose homology is only right up to some degree
        """
        if coeff_mod != 0 and not sympy.isprime(coeff_mod):
            raise ValueError(f"Coefficient modulus {coeff_mod} is not 0 or prime")
        if max_degree is not None and grading_mod != 0:
            raise ValueError("max_degree needs grading_mod=0")
        self.coeff_mod = coeff_mod
        self.grading_mod = grading_mod
        self.max_degree = max_degree
        self.by_grading: dict[int, list[Symbol]] = {}
        for g, k in gradings.items():
            self.by_grading.setdefault(k, []).append(g)
        if grading_mod != 0:
            self.all_gradings = list(polynomials.finite_field_elements(grading_mod))
        else:
            self.all_gradings = list(range(min(self.by_grading), max(self.by_grading) + 1))
        self.row_of = {k: {x: i for i, x in enumerate(self.by_grading.get(self.shift(k, -1), []))}
                       for k in self.all_gradings}
        self.needed_degrees = [k for k in self.all_gradings if max_degree is None or k <= max_degree + 1]

    def shift(self, k: int, by: int) -> int:
        """The degree k + by, mod grading_mod."""
        return (k + by) % self.grading_mod if self.grading_mod != 0 else k + by

    def poincare_poly(self, columns: dict[int, dict[int, int]]) -> Expr:
        """sparse_poincare_poly for the differential sending g to columns[g] ({generator: int}); generators missing
        from columns are sent to 0."""
        ranks = {}
        for k in self.needed_degrees:
            domain = self.by_grading.get(k, [])
            row_index = self.row_of[k]
            if not domain or not row_index:
                continue
            matrix = SparseMatrix(
                columns=[{row_index[x]: c for x, c in columns.get(g, {}).items() if x in row_index} for g in domain],
                n_rows=len(row_index))
            ranks[k] = rank_mod_p(matrix, self.coeff_mod) if self.coeff_mod != 0 else rank_exact(matrix)
        return self.poly_from_ranks(ranks)

    def poly_from_ranks(self, ranks: dict[int, int]) -> Expr:
        """The Poincare polynomial for the ranks {k: rank d_k}, where a degree that is left out has rank 0: dim H_k =
        dim C_k - rank d_k - rank d_{k+1}."""
        dims = tuple((k, len(self.by_grading.get(k, [])) - ranks.get(k, 0) - ranks.get(self.shift(k, 1), 0))
                     for k in self.all_gradings if self.max_degree is None or k <= self.max_degree)
        return _poincare_poly_from_dims(dims)


def trim_repeated_pages(polynomial: Expr) -> Expr:
    """A spectral sequence Poincare polynomial without the final pages that repeat the one before them.

    SpectralSequence and SparseFilteredLayout count one page for each filtration level. For the PDA of a link the number
    of levels depends on the diagram, and past the last nonzero differential every page is the same. So the
    polynomials of two diagrams of one link agree only after this: 2*p*q*r + 2*p*q and 2*p*q both give 2*p*q."""
    pages: dict[int, Expr] = {}
    for term in sympy.Add.make_args(sympy.expand(polynomial)):
        dims, page = term.as_coeff_exponent(PAGE_VAR)
        pages[int(page)] = pages.get(int(page), sympy.Integer(0)) + dims
    last = max(pages)
    while last and pages[last] == pages.get(last - 1):
        del pages[last]
        last -= 1
    return sympy.Add(*(dims * PAGE_VAR ** page for page, dims in pages.items()))


def pages_key(polynomial: Expr, n_pages: int) -> str:
    """The pages of a spectral sequence Poincare polynomial with n_pages pages, as text that is the same however often
    the last page repeats. It is trim_repeated_pages, which cannot show that the last pages are 0, with a note when they
    are: with 3 pages, 2*p*q*r + 2*p*q gives '2*p*q*r + 2*p*q, then 0'."""
    polynomial = sympy.expand(polynomial)
    if polynomial != 0 and sympy.degree(polynomial, PAGE_VAR) < n_pages - 1:
        return f'{polynomial}, then 0'
    return str(trim_repeated_pages(polynomial))


class SparseFilteredLayout:
    """The generators of a filtered, Z-graded vector space sorted by degree and then filtration level, so that the
    spectral sequence Poincare polynomial of many differentials on the same generators (as for the bilinearized
    complexes of a DGA) can be computed from sparse integer columns, with no sympy and no dense matrices.

    The polynomial is the one SpectralSequence.poincare_poly gives: the sum over pages k = 0, ..., max_filtration - 1,
    filtration levels f = 1, ..., max_filtration and degrees d of dim E_{k+1}^{f, d} r^k p^f q^d, where d_k lowers the
    filtration by k and E_{k+1} is the homology of d_k. Like SpectralSequence, the parts of the differential that
    raise the filtration are dropped.

    It uses the usual description of the pages of the filtered complex F_f (the span of the generators of level <= f):
    with Z^k_f = {x in F_f : dx in F_{f-k}} and B^k_f = F_f ∩ d(F_{f+k}),

        E_k^f = Z^k_f / (Z^{k-1}_{f-1} + B^{k-1}_f),   dim E_k^f = z(k, f) - z(k-1, f-1) - b(k-1, f) + b(k, f-1),

    since Z^{k-1}_{f-1} ∩ B^{k-1}_f = F_{f-1} ∩ d(F_{f+k-1}) = B^k_{f-1}. Every term is a rank of the matrix of d with
    the columns of level <= a and the rows of level <= b set to zero, R(a, b). With the columns sorted by level and the
    rows by level, one elimination of the columns in order gives R(a, b) for every a and b (see
    pivot_rows_by_prefix)."""

    def __init__(
        self,
        gradings: dict[int, int] | dict[Symbol, int],
        filtration_levels: dict[int, int] | dict[Symbol, int],
        coeff_mod: int = 2,
    ) -> None:
        """
        :param gradings: dict generator -> int (Z gradings)
        :param filtration_levels: dict generator -> int, at least 1
        :param coeff_mod: 0 or a prime
        """
        if coeff_mod != 0 and not sympy.isprime(coeff_mod):
            raise ValueError(f"Coefficient modulus {coeff_mod} is not 0 or prime")
        too_low = {g: f for g, f in filtration_levels.items() if f < 1}
        if too_low:
            raise ValueError(f"Filtration levels must be at least 1, since the pages are summed from level 1 up, not "
                             f"{too_low}; add a constant to every level")
        self.coeff_mod = coeff_mod
        self.levels = dict(filtration_levels)
        self.max_filtration = max(self.levels.values())
        self.by_grading: dict[int, list[Symbol]] = {}
        for g in sorted(gradings, key=lambda g: (self.levels[g], str(g))):
            self.by_grading.setdefault(gradings[g], []).append(g)
        self.degrees = list(range(min(self.by_grading), max(self.by_grading) + 1))
        self.row_of = {k: {x: i for i, x in enumerate(self.by_grading.get(k - 1, []))} for k in self.degrees}
        # level_ends[k][f] = the number of generators of degree k with level <= f, for f = 0, ..., max_filtration
        self.level_ends = {}
        for k in self.degrees + [self.degrees[-1] + 1]:
            levels = [self.levels[g] for g in self.by_grading.get(k, [])]
            self.level_ends[k] = [bisect_right(levels, f) for f in range(self.max_filtration + 1)]

    def poincare_poly(
        self, columns: dict[Symbol, dict[Symbol, int]] | dict[int, dict[int, int]] | dict[Symbol, dict[Any, Any]]
    ) -> Expr:
        """The spectral sequence Poincare polynomial of the differential sending g to columns[g] ({generator: int});
        generators missing from columns are sent to 0, and entries outside degree |g| - 1 or of a higher level than g
        are ignored."""
        top = self.max_filtration
        pivots: dict[int, list[list[Any]] | None] = {}
        for k in self.degrees:
            domain, row_index = self.by_grading.get(k, []), self.row_of[k]
            if not domain or not row_index:
                pivots[k] = None
                continue
            pivots[k] = pivot_rows_by_prefix(self._matrix(k, columns), self.level_ends[k], self.coeff_mod)

        def rank(k: int, a: int, b: int) -> int:
            """R_k(a, b): the rank of d out of degree k on the columns of level <= a, rows of level <= b set to 0."""
            prefixes = pivots.get(k)
            if prefixes is None or a < 1:
                return 0
            rows = prefixes[min(a, top)]
            split = self.level_ends[k - 1][max(0, min(b, top))] if b >= 0 else 0
            return len(rows) - bisect_left(rows, split)

        def z(k: int, page: int, f: int) -> int:
            """dim Z^page_f in degree k."""
            if f < 1:
                return 0
            return self.level_ends[k][min(f, top)] - rank(k, f, f - page)

        def b(k: int, page: int, f: int) -> int:
            """dim B^page_f in degree k."""
            if f < 1:
                return 0
            return rank(k + 1, f + page, -1) - rank(k + 1, f + page, f)

        terms = []
        for page in range(1, top + 1):
            for f in range(1, top + 1):
                for k in self.degrees:
                    dim = z(k, page, f) - z(k, page - 1, f - 1) - b(k, page - 1, f) + b(k, page, f - 1)
                    if dim:
                        terms.append(dim * PAGE_VAR ** (page - 1) * FILTRATION_VAR ** f * DEGREE_VAR ** k)
        return sympy.Add(*terms)

    def _matrix(self, k: int, columns: Any) -> SparseMatrix:
        """The differential out of degree k as a SparseMatrix, columns and rows sorted by level, with the entries
        outside degree k - 1 or of a higher level than their column left out."""
        domain, row_index = self.by_grading.get(k, []), self.row_of[k]
        return SparseMatrix(
            columns=[{row_index[x]: c for x, c in columns.get(g, {}).items()
                      if x in row_index and self.levels[x] <= self.levels[g]} for g in domain],
            n_rows=len(row_index))

    def representatives(
        self, columns: dict[Symbol, dict[Symbol, int]] | dict[int, dict[int, int]] | dict[Symbol, dict[Any, Any]]
    ) -> dict[tuple[int, int, int], list[dict[Any, Any]]]:
        """Chains whose classes form a basis of each page, for the differential poincare_poly takes.

        The value at (k, f, d) is a list of chains ({generator: coefficient}) of degree d and filtration level f, as
        many as the coefficient of r^k p^f q^d in poincare_poly, whose classes form a basis of E_{k+1}^{f, d}: each x
        has dx of level <= f - k - 1, and no combination of them lies in Z^k_{f-1} + B^k_f. Coefficients are integers
        modulo coeff_mod, or sympy Rationals over Q. Keys with no classes are left out.

        They come from the column elimination of poincare_poly, done one degree at a time with the generators sorted
        by level (reduce_with_chains): the chain V_g of a generator g is g plus earlier generators of level <= level(g).
        When V_g is not a cycle, its boundary leads with a row generator h. With s = level(g) - level(h), d_s on page
        E_s takes V_g to V_h, so both represent classes on the pages E_1, ..., E_s and none later (none at all when
        s = 0). A cycle V_g that leads no boundary represents a class on every page."""
        top = self.max_filtration
        chains: dict[Any, dict[Any, Any]] = {}
        lifetime: dict[Any, int | None] = {}
        for k in self.degrees:
            domain = self.by_grading.get(k, [])
            if not domain:
                continue
            leads, index_chains = reduce_with_chains(self._matrix(k, columns), self.coeff_mod)
            rows = self.by_grading.get(k - 1, [])
            for j, g in enumerate(domain):
                chains[g] = {domain[i]: c if self.coeff_mod else sympy.Rational(c.numerator, c.denominator)
                             for i, c in index_chains[j].items()}
                lifetime.setdefault(g, None)
                lead = leads[j]
                if lead is not None:
                    h = rows[lead]
                    span = self.levels[g] - self.levels[h]
                    lifetime[g] = span
                    lifetime[h] = span
        reps: dict[tuple[int, int, int], list[dict[Any, Any]]] = {}
        for d in self.degrees:
            for g in self.by_grading.get(d, []):
                life = lifetime[g]
                for k in range(top if life is None else min(life, top)):
                    reps.setdefault((k, self.levels[g], d), []).append(chains[g])
        return reps


def sparse_spectral_poincare_poly(
    gradings: dict[Symbol, int],
    filtration_levels: dict[Symbol, int],
    columns: dict[Symbol, dict[Symbol, int]],
    coeff_mod: int = 2,
) -> Expr:
    """SparseFilteredLayout(gradings, filtration_levels, coeff_mod).poincare_poly(columns): the
    SpectralSequence.poincare_poly of the filtered complex whose differential sends g to columns[g]
    ({generator: int})."""
    return SparseFilteredLayout(gradings, filtration_levels, coeff_mod=coeff_mod).poincare_poly(columns)


@functools.cache
def _poincare_poly_from_dims(dims: tuple[tuple[int, int], ...]) -> Expr:
    """The sum of dim * DEGREE_VAR**k over the pairs (k, dim) in dims. Cached, because the many complexes of one DGA
    share a few Poincare polynomials, and building a sympy expression for each one takes a large share of the time
    for small complexes."""
    return sympy.Add(*[dim * DEGREE_VAR ** k for k, dim in dims])


class SpectralSequence(DGBase):
    """Spectral sequence associated to a filtered chain complex. Only available for Z-gradings (grading_mod=0)"""

    def __init__(
        self,
        gradings: dict[Symbol, int],
        differentials: dict[Symbol, Differential],
        filtration_levels: dict[Symbol, int] | None = None,
        coeff_mod: int = 2,
        grading_mod: int = 0,
    ) -> None:
        super().__init__(
            gradings=gradings,
            differentials=differentials,
            filtration_levels=filtration_levels,
            coeff_mod=coeff_mod,
            grading_mod=grading_mod
        )
        self._verify_z_grading()
        self._sparse_columns = self._columns()
        self._poincare_poly: Expr | None = None

    def _columns(self) -> dict[Symbol, dict[Any, int]]:
        """The differential as sparse integer columns ({generator: coefficient}). ValueError for a term that is not a
        multiple of one generator, and for a coefficient that is not an integer."""
        columns = {}
        for g, d in self.differentials.items():
            column = {}
            for term, c in sympy.expand(sympy.sympify(d.expression)).as_coefficients_dict().items():
                if not c:
                    continue
                if term not in self.gradings:
                    raise ValueError(f"The differential of {g} has the term {c * term}, which is not a multiple of a "
                                     "generator, so it is not that of a chain complex")
                if not c.is_Integer:
                    raise ValueError(f"The differential of {g} has the coefficient {c}, which is not an integer. "
                                     f"Replace {g} by a multiple of it to clear the denominators")
                value = int(c) % self.coeff_mod if self.coeff_mod else int(c)
                if value:
                    column[term] = value
            columns[g] = column
        return columns

    def _layout(self) -> SparseFilteredLayout:
        levels = self.filtration_levels or dict.fromkeys(self.gradings, 1)
        return SparseFilteredLayout(self.gradings, levels, coeff_mod=self.coeff_mod)

    @utils.log_start_stop
    def poincare_poly(self) -> Expr:
        """The polynomial sum over pages k >= 0 of dim E_{k+1}^{f, d} r^k p^f q^d, computed by
        SparseFilteredLayout."""
        if self._poincare_poly is None:
            self._poincare_poly = self._layout().poincare_poly(self._sparse_columns)
        return self._poincare_poly

    def representatives(self) -> dict[tuple[int, int, int], list[dict[Any, Any]]]:
        """Chains whose classes form a basis of each page: the value at (k, f, d) is a basis of E_{k+1}^{f, d}, one
        chain ({generator: coefficient}) for each unit of the coefficient of r^k p^f q^d in poincare_poly. See
        SparseFilteredLayout.representatives."""
        return self._layout().representatives(self._sparse_columns)

    def _verify_z_grading(self) -> None:
        if self.grading_mod != 0:
            raise NotImplementedError("Spectral sequences only implemented for Z graded complexes")

