"""Chain complexes and spectral sequences, with their Poincare polynomials."""
from __future__ import annotations

import functools
from bisect import bisect_left, bisect_right
from collections.abc import Iterable
from typing import TYPE_CHECKING, Any

import numpy as np
import sympy
from sympy import Expr

from .. import polynomials, utils
from ..surgery.sparse_rank import SparseMatrix, pivot_rows_by_prefix, rank_exact, rank_mod_p
from .linear import Differential, LinearMap, Matrix, one_hot_array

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
        self._set_matrix_cx()
        self._poincare_poly = None

    def rank_homology(self, grading: int) -> int:
        """:return: int rank of homology at specified grading degree"""
        return self.matrix_cx.rank_homology(grading)

    def poincare_poly(self) -> Expr:
        """:return: sympy expression for poincare polynomial"""
        if self._poincare_poly is None:
            self._poincare_poly = self.matrix_cx.poincare_poly()
        return self._poincare_poly

    def _verify_linear_differentials(self) -> None:
        for k, v in self.differentials.items():
            if not v.is_linear():
                raise ValueError(f"Trying to instantiate ChainComplex with non-linear differential {k}: {v}")

    def _set_matrix_cx(self) -> None:
        differentials = {}
        ranks = {}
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
            ranks[i] = len(domain_symbols)
            differentials[i] = LinearMap(
                coeff_dict={s: self.differentials[s].expression for s in domain_symbols},
                range_symbols=range_symbols,
                coeff_mod=self.coeff_mod,
            ).matrix
        self.matrix_cx = MatrixChainComplex(
            ranks=ranks,
            differentials=differentials,
            coeff_mod=self.coeff_mod,
            grading_mod=self.grading_mod
        )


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
    degree k, the columns of the matrix of d_k, and row_of[k][x] is the row of a generator x of degree k - 1 in it."""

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

    def shift(self, k: int, by: int) -> int:
        """The degree k + by, mod grading_mod."""
        return (k + by) % self.grading_mod if self.grading_mod != 0 else k + by

    def poincare_poly(self, columns: dict[int, dict[int, int]]) -> Expr:
        """sparse_poincare_poly for the differential sending g to columns[g] ({generator: int}); generators missing
        from columns are sent to 0."""
        ranks = {}
        needed = self.all_gradings if self.max_degree is None else \
            [k for k in self.all_gradings if k <= self.max_degree + 1]
        for k in needed:
            domain = self.by_grading.get(k, [])
            row_index = self.row_of[k]
            if not domain or not row_index:
                ranks[k] = 0
                continue
            matrix = SparseMatrix(
                columns=[{row_index[x]: c for x, c in columns.get(g, {}).items() if x in row_index} for g in domain],
                n_rows=len(row_index))
            ranks[k] = rank_mod_p(matrix, self.coeff_mod) if self.coeff_mod != 0 else rank_exact(matrix)
        dims = tuple((k, len(self.by_grading.get(k, [])) - ranks[k] - ranks.get(self.shift(k, 1), 0))
                     for k in self.all_gradings if self.max_degree is None or k <= self.max_degree)
        return _poincare_poly_from_dims(dims)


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
            matrix = SparseMatrix(
                columns=[{row_index[x]: c for x, c in columns.get(g, {}).items()
                          if x in row_index and self.levels[x] <= self.levels[g]} for g in domain],
                n_rows=len(row_index))
            pivots[k] = pivot_rows_by_prefix(matrix, self.level_ends[k], self.coeff_mod)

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


class MatrixChainComplex:
    """Chain complex determined by a pair of dictionaries

    ranks[deg] -> number of generators of degree deg space
    differentials[deg] -> if ranks[deg] & ranks[deg - 1] are both non-zero, then gives differential as a Matrix
    """

    def __init__(
        self, ranks: dict[int, int], differentials: dict[int, Matrix], coeff_mod: int = 2, grading_mod: int = 0
    ) -> None:
        self.ranks = ranks
        self._set_chi()
        self.grading_mod = grading_mod
        self.coeff_mod = coeff_mod
        if self.coeff_mod != 0 and not sympy.isprime(self.coeff_mod):
            raise ValueError(f"Coefficient modulus {self.coeff_mod} is not 0 or prime")
        self.differentials = differentials
        self._validate_differentials()
        self.max_grading = max(ranks.keys())
        self.min_grading = min(ranks.keys())
        self._poincare_poly: Expr | None = None
        self._dim_kers: dict[int, int] = {}
        self._dim_ims: dict[int, int] = {}
        self.qrs_decomposition: dict[int, dict[str, Matrix | None]] | None = None

    def poincare_poly(self) -> Expr:
        """:return: sympy expression for poincare polynomial"""
        if self._poincare_poly is not None:
            return self._poincare_poly
        output = 0
        gradings: Iterable[int]
        if self.grading_mod != 0:
            gradings = polynomials.finite_field_elements(self.grading_mod)
        else:
            gradings = range(self.min_grading, self.max_grading + 1)
        poincare_chi = 0
        for grading in gradings:
            poincare_chi += self.rank_homology(grading) * ((-1)**grading)
            output += self.rank_homology(grading) * (DEGREE_VAR ** grading)
        if poincare_chi != self.chi:
            raise RuntimeError(f"chi={self.chi} computed from ranks "
                               f"not matching chi={poincare_chi} computed "
                               f"from poincare polynomial {output}\n"
                               f"self.grading_mod={self.grading_mod}\n"
                               f"ranks={self.ranks}\n"
                               f"_dim_kers={self._dim_kers}\n"
                               f"_dim_ims={self._dim_ims}\n"
                               f"differentials={self.differentials}")
        self._poincare_poly = output
        return self._poincare_poly

    def rank_im(self, grading: int) -> int:
        """:return: int rank of image of differential at specified grading degree"""
        if self.grading_mod != 0:
            grading %= self.grading_mod
        if grading in self._dim_ims:
            return self._dim_ims[grading]
        if grading not in self.differentials:
            self._dim_ims[grading] = 0
        else:
            self._dim_ims[grading] = self.differentials[grading].rank_im()
        return self._dim_ims[grading]

    def rank_ker(self, grading: int) -> int:
        """:return: int rank of kernel of differential at specified grading degree"""
        if self.grading_mod != 0:
            grading %= self.grading_mod
        if grading in self._dim_kers:
            return self._dim_kers[grading]
        if grading not in self.differentials:
            self._dim_kers[grading] = self.ranks.get(grading, 0)
        else:
            self._dim_kers[grading] = self.differentials[grading].rank_ker()
        return self._dim_kers[grading]

    def rank_homology(self, grading: int) -> int:
        """:return: int rank of homology at specified grading degree"""
        gr_plus_1 = grading + 1
        if self.grading_mod != 0:
            grading = grading % self.grading_mod
            gr_plus_1 %= self.grading_mod
        return self.rank_ker(grading) - self.rank_im(gr_plus_1)

    @utils.log_start_stop
    def set_qrs_decomposition(self) -> None:
        """Compute qrs decomposition of the chain complex. Requires complex to be Z-graded"""
        if self.grading_mod != 0:
            raise ValueError(f"Trying to compute qrs decomposition of MatrixChainComplex"
                             f" with grading_mod={self.grading_mod}")
        if self.qrs_decomposition is not None:
            return
        current_grading = self.max_grading
        qrs_decomposition = {}
        dim_ims = {}
        dim_kers = {}
        previous_ref_q = None
        previous_im_rank = 0
        while current_grading >= self.min_grading:
            # current_matrix = M_n
            current_matrix = self.differentials.get(current_grading)
            if current_matrix is None or 0 in current_matrix.values.shape or current_matrix.n_cols == previous_im_rank:
                dim_ims[current_grading] = 0
                dim_kers[current_grading] = self.ranks.get(current_grading, 0)
                # The next differential then starts from the standard basis
                previous_ref_q = None
                previous_im_rank = 0
                current_grading -= 1
                continue

            # Set current matrix to M_n Q_{n+1}
            if previous_ref_q is not None:
                current_matrix = current_matrix * previous_ref_q
            if np.any(current_matrix.values[:, :previous_im_rank]):
                raise RuntimeError(f"M_n Q_(n+1) is not zero on the image of the previous differential at grading "
                                   f"{current_grading}")

            # Compute Q_n, R_n so that Q_n R_n = M_n Q_{n+1}.
            # Then throw out the first columns of M_n Q_{n+1} which correspond to
            # image of the previous del and compute RREF.
            # We have to add back in the thrown out columns to recover R_n
            truncated_matrix = Matrix(
                current_matrix.values[:, previous_im_rank:],
                coeff_mod=self.coeff_mod
            )
            truncated_matrix.set_red_row_echelon()
            dim_ims[current_grading] = truncated_matrix.rank_im()
            dim_kers[current_grading] = previous_im_rank + truncated_matrix.rank_ker()
            assert truncated_matrix.ref is not None and truncated_matrix.ref_q is not None  # set by set_red_row_echelon
            if previous_im_rank > 0:
                expanded_ref = Matrix(
                    np.concatenate(
                        (np.zeros((current_matrix.n_rows, previous_im_rank)), truncated_matrix.ref.values), axis=1),
                    coeff_mod=self.coeff_mod
                )
            else:
                expanded_ref = truncated_matrix.ref
            # check that the expanded ref has the same dimensions as the original matrix
            # the long error message helps with troubleshooting
            if current_matrix.values.shape != expanded_ref.values.shape:
                raise RuntimeError(f"current_matrix.values.shape={current_matrix.values.shape} != "
                                   f"expanded_ref.values.shape={expanded_ref.values.shape}.\n"
                                   f"previous_im_rank={previous_im_rank},\n"
                                   f"truncated_matrix.values.shape={truncated_matrix.values.shape}")
            # Update gradings
            qrs_decomposition[current_grading] = {
                "ref_q": truncated_matrix.ref_q,
                "ref_q_inv": truncated_matrix.ref_q_inv,
                "ref": expanded_ref
            }

            # compute the S_n matrix
            # kernels for the truncated R_n matrix, upgraded to have the correct dimension
            s_matrix_rows = [np.concatenate((np.zeros(previous_im_rank), v), axis=0)
                             for v in truncated_matrix.kernel()]
            # vectors spanning image of the previous differential
            s_matrix_rows.extend(one_hot_array(i, current_matrix.n_cols) for i in range(previous_im_rank))
            # vectors for the pivot indices of the truncated R_n matrix
            assert truncated_matrix.ref_pivot_indices is not None
            r_n_pivots_cols = [ind[1] for ind in truncated_matrix.ref_pivot_indices]
            s_matrix_rows.extend(one_hot_array(col_num + previous_im_rank, current_matrix.n_cols)
                                 for col_num in r_n_pivots_cols)
            s_matrix = Matrix(s_matrix_rows, coeff_mod=self.coeff_mod)
            if not s_matrix.n_cols == current_matrix.n_cols:
                raise RuntimeError(f"s_matrix.n_cols = {s_matrix.n_cols} "
                                   f"!= current_matrix.n_cols = {current_matrix.n_cols}")
            if not s_matrix.n_rows == current_matrix.n_cols:
                raise RuntimeError(f"s_matrix.n_rows = {s_matrix.n_rows} "
                                   f"!= current_matrix.n_cols = {current_matrix.n_cols}")
            qrs_decomposition[current_grading]["s"] = s_matrix
            qrs_decomposition[current_grading]["s_inv"] = s_matrix.get_inverse()

            # set up for next iteration: in the basis given by the columns of Q_n, the first dim_ims[n] vectors span
            # the image of M_n, so M_{n-1} Q_n vanishes on them and they are left out of the next reduction
            if current_grading - 1 in self.differentials:
                previous_ref_q = truncated_matrix.ref_q
                previous_im_rank = dim_ims[current_grading]
            else:
                previous_ref_q = None
                previous_im_rank = 0
            current_grading -= 1
        self.qrs_decomposition = qrs_decomposition

    def _set_chi(self) -> None:
        self.chi = sum([v*((-1)**k) for k, v in self.ranks.items()])

    def _validate_differentials(self) -> None:
        for d in self.differentials.values():
            if not isinstance(d, Matrix):
                raise ValueError(f"Differential {d} is not a matrix")
            if not d.coeff_mod == self.coeff_mod:
                raise ValueError(f"Coeff_mods disagree {d.coeff_mod} != {self.coeff_mod}.")
        # Throw out matrices which have no rows
        self.differentials = {k: v for k, v in self.differentials.items() if v.n_rows != 0}
        for k, d in self.differentials.items():
            if d.n_cols != self.ranks[k]:
                raise ValueError(f"Differential at degree {k} "
                                 f"has n_cols={d.n_cols} != self.ranks[k] = {self.ranks[k]}")
            k_min_1 = k - 1
            if self.grading_mod != 0:
                k_min_1 %= self.grading_mod
            k_min_1_rank = self.ranks.get(k_min_1, 0)
            if d.n_rows != k_min_1_rank:
                raise ValueError(f"Differential at degree k={k} "
                                 f"has n_rows={d.n_rows} != self.ranks[{k_min_1}] = {k_min_1_rank}")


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
        self._rank_homology = None
        self._poincare_poly = None
        self._matrices: dict[Any, Matrix] = {}

    @utils.log_start_stop
    def poincare_poly(self) -> Expr:
        """The polynomial sum over pages k >= 0 of dim E_{k+1}^{f, d} r^k p^f q^d, computed by
        SparseFilteredLayout. dense_poincare_poly is the older page-by-page computation, kept for comparison: it
        gives wrong pages on some complexes and stops with an error on a few others."""
        if self._poincare_poly is None:
            columns = {}
            for g, d in self.differentials.items():
                column = {}
                for term, c in sympy.expand(sympy.sympify(d.expression)).as_coefficients_dict().items():
                    value = int(c) % self.coeff_mod if self.coeff_mod else int(c)
                    if value and term != 1:
                        column[term] = value
                columns[g] = column
            levels = self.filtration_levels or dict.fromkeys(self.gradings, 1)
            self._poincare_poly = sparse_spectral_poincare_poly(self.gradings, levels, columns,
                                                                coeff_mod=self.coeff_mod)
        return self._poincare_poly

    @utils.log_start_stop
    def dense_poincare_poly(self) -> Expr:
        """The older page-by-page computation of the spectral sequence polynomial, kept for comparison with
        poincare_poly. It gives wrong pages on some complexes and stops with an error on a few others."""
        self._set_filtered_vars()
        self._set_filtered_differentials()
        self._set_initial_matrices()

        rank_homology = {}
        poincare_poly = 0
        page_num = 0
        # ranks[(filt, deg)] = # variables with prescribed filtration level and degree
        # on page r, this will be the rank of E^{p}_{filt, deg}
        # We'll throw out the ones with zero rank
        page_ranks = {k: len(v) for k, v in self._filtered_vars.items()}
        page_ranks = {k: v for k, v in page_ranks.items() if v != 0}
        while page_num < self.max_filtration:
            shapes = {k: v.values.shape for k, v in self._matrices.items()}
            LOG.info(f"Computing page={page_num} of spectral sequence using \n"
                     f"ranks = {page_ranks},\n"
                     f"matrix shapes = {shapes}")
            self._verify_matrix_dimensions()
            page_data: list[dict[str, Any]] = []
            untouched_indices = set(page_ranks.keys())
            while len(untouched_indices) > 0:
                # collect all of the data according to one line on the page and add it to page_data
                # starting with some random unanalyzed index
                filt, deg = untouched_indices.pop()
                cx_indices = [(filt, deg)]
                # Using a copy so we don't modify the list during iteration
                for f, d in untouched_indices.copy():
                    # (filt, deg) -> (filt - page_num, deg - 1) -> (filt - 2 (page_num), deg - 2)
                    # f = filt + (d - deg)(page_num)
                    if f == filt + (d - deg)*page_num:
                        cx_indices.append((f, d))
                        untouched_indices.remove((f, d))
                # throw out these variables as I want to reuse their names
                del filt
                del deg
                # sort the indices by their degrees (descending)
                cx_indices.sort(key=lambda pair: pair[1], reverse=True)
                LOG.info(f"Analyzing line on page_num={page_num} with indices {cx_indices}")

                # organize differentials and ranks by degree to set up matrix chain complex
                cx_differentials = {
                    loc_dom[1]: self._matrices[(loc_dom, loc_target)]
                    for loc_dom in cx_indices
                    for loc_target in cx_indices
                    if (loc_dom, loc_target) in self._matrices
                }
                cx_ranks = {deg: page_ranks[(filt, deg)] for filt, deg in cx_indices}
                page_data.append(
                    {
                        'cx': MatrixChainComplex(
                                ranks=cx_ranks,
                                differentials=cx_differentials,
                                coeff_mod=self.coeff_mod,
                                grading_mod=self.grading_mod
                            ),
                        'indices': cx_indices
                    }
                )
            # throw out the ranks and matrices which are used for the current page
            # don't need these for computation of future pages
            page_indices: list[tuple[int, int]] = []
            for data in page_data:
                page_indices += data['indices']
            this_page_indices = [((filt, deg), (filt - page_num, deg-1)) for filt, deg in page_indices]
            self._matrices = {k: v for k, v in self._matrices.items() if k not in this_page_indices}

            # compute qrs decomposition of each complex in the page and
            # gather into transformation data for the next page
            page_q = {}
            page_q_inv = {}
            page_s = {}
            page_s_inv = {}
            LOG.info(f"Computed {len(page_data)} chain complexes on page_num={page_num}")
            new_ranks = {}
            while len(page_data) > 0:
                data = page_data.pop()
                data['cx'].set_qrs_decomposition()
                for filt, deg in data['indices']:
                    # add contributions to the specseq homology ranks and poincare polynomial
                    betti = data['cx'].rank_homology(deg)
                    rank_homology[(page_num + 1, filt, deg)] = betti
                    new_ranks[(filt, deg)] = betti
                    poincare_poly += betti * (DEGREE_VAR ** deg) * (FILTRATION_VAR ** filt) * (PAGE_VAR ** page_num)
                    # add the transformation data going from
                    # (filt, deg) -> (filt - page_num * deg, deg - 1)
                    if deg in data['cx'].qrs_decomposition:
                        page_q[(filt, deg)] = data['cx'].qrs_decomposition[deg]['ref_q']
                        page_q_inv[(filt, deg)] = data['cx'].qrs_decomposition[deg]['ref_q_inv']
                        page_s[(filt, deg)] = data['cx'].qrs_decomposition[deg]['s']
                        page_s_inv[(filt, deg)] = data['cx'].qrs_decomposition[deg]['s_inv']
            page_ranks = new_ranks

            # manual override prevents us from applying a bunch of unneeded transformations below
            if page_num == self.max_filtration - 1:
                break
            # update self.matrices by applying matrix mult and slicing only the relevant indices
            new_matrices = {}
            for loc_dom, loc_target in self._matrices:
                if page_ranks.get(loc_dom, 0) == 0 or page_ranks.get(loc_target, 0) == 0:
                    continue
                mat = self._matrices[(loc_dom, loc_target)]
                if mat is None or 0 in mat.values.shape:
                    continue
                # now replace mat with
                # S_{filt_target, deg - 1} * Q_{filt_target, deg}^{-1} * mat * Q_{filt, deg+1} * S_{filt, deg}^{-1}
                # and slice to get the first b^{r}_{filt_target, deg-1} rows and first b^{r}_{filt, deg} columns
                filt_dom, deg = loc_dom
                filt_target, deg_target = loc_target
                if deg_target != deg - 1:
                    raise ValueError(f"Filtered differential from degree {deg} lands in degree {deg_target}, "
                                     f"not {deg - 1}")
                try:
                    if (filt_dom, deg + 1) in page_q:
                        mat *= page_q[(filt_dom, deg + 1)]
                    if (filt_dom, deg) in page_s_inv:
                        mat *= page_s_inv[(filt_dom, deg)]
                    if (filt_target, deg) in page_q_inv:
                        mat = page_q_inv[(filt_target, deg)] * mat
                    if (filt_target, deg-1) in page_s:
                        mat = page_s[(filt_target, deg-1)] * mat
                except ValueError as e:
                    LOG.error(f"Failed at filt_dom, filt_target, deg = {filt_dom}, {filt_target}, {deg}")
                    raise e
                sliced = mat.values[
                      :rank_homology.get((page_num + 1, filt_target, deg - 1), 0),
                      :rank_homology.get((page_num + 1, filt_dom, deg), 0),
                      ]
                new_matrices[(loc_dom, loc_target)] = Matrix(sliced, coeff_mod=self.coeff_mod)
            self._matrices = new_matrices
            page_num += 1
        return poincare_poly

    def _verify_z_grading(self) -> None:
        if self.grading_mod != 0:
            raise NotImplementedError("Spectral sequences only implemented for Z graded complexes")

    def _set_filtered_vars(self) -> None:
        filtered_vars = {}
        for filt_level in range(1, self.max_filtration + 1):
            for deg in range(self.min_grading, self.max_grading + 1):
                fv = self.get_generators_by_filtration(filt_level)
                vars = [v for v in self.get_generators_by_grading(deg) if v in fv]
                filtered_vars[(filt_level, deg)] = sorted(vars, key=str)
        self._filtered_vars = filtered_vars

    def _set_filtered_differentials(self) -> None:
        """Sets filtered differentials as expressions"""
        diffs = {}
        # Each filtration level once, in order of first appearance (the keys repeat it for every degree)
        filtration_values = list(dict.fromkeys(f for f, _ in self._filtered_vars))
        for filt_dom, deg in self._filtered_vars:
            for filt_target in [f for f in filtration_values if f <= filt_dom]:
                non_target_subs = {k: 0 for k, v in self.filtration_levels.items() if v != filt_target}
                diffs[((filt_dom, deg), (filt_target, deg - 1))] = {
                    k: sympy.sympify(v.expression).subs(non_target_subs)
                    for k, v in self.differentials.items()
                    if k in self._filtered_vars[(filt_dom, deg)]
                }
        self._filtered_diffs = diffs

    def _set_initial_matrices(self) -> None:
        mats = {}
        for k in self._filtered_diffs:
            _loc_dom, loc_target = k
            linear_map = LinearMap(
                coeff_dict=self._filtered_diffs[k],
                range_symbols=self._filtered_vars.get(loc_target, []),
                coeff_mod=self.coeff_mod
            )
            mats[k] = linear_map.matrix
        self._matrices = mats

    def _verify_matrix_dimensions(self) -> None:
        ranks = {}
        for k in self._matrices:
            loc_dom, loc_target = k
            mat = self._matrices[k]
            if loc_dom not in ranks:
                ranks[loc_dom] = mat.n_cols
            else:
                if ranks[loc_dom] != mat.n_cols:
                    shapes = {k: v.values.shape for k, v in self._matrices.items() if k[0] == loc_dom}
                    raise ValueError(f"Matrices have mismatching dimensions for domain (filt, deg)={loc_dom}:\n"
                                     f"shapes={shapes}")
            if loc_target not in ranks:
                ranks[loc_target] = mat.n_rows
            else:
                if ranks[loc_target] != mat.n_rows:
                    shapes = {k: v.values.shape for k, v in self._matrices.items() if k[1] == loc_target}
                    raise ValueError(f"Matrices have mismatching dimensions for target (filt, deg)={loc_target}:\n"
                                     f"shapes={shapes}")
