"""Differentials of single generators, and matrices and linear maps over Z or Z/m."""
from __future__ import annotations

import math
from collections.abc import Iterable, Sequence
from typing import TYPE_CHECKING, Any, overload

import numpy as np
import sympy

from .. import polynomials

if TYPE_CHECKING:
    from numpy import int64, ndarray
    from sympy.core.expr import Expr
    from sympy.core.symbol import Symbol


def prod(array: list[Any]) -> Any:
    """
    Take a product of a list of algebraic objects, multiplying left to right (so the order of non-commutative
    factors is kept). Does not modify the list. Returns 1 for an empty list.

    :param array: list
    :return: obj
    """
    if len(array) == 0:
        return 1
    output = array[0]
    for factor in array[1:]:
        output = output * factor
    return output


def word_factors(monom: Expr) -> list[Any]:
    """Return the generators of a non-commutative monomial in order, with powers written out:
    x**2*y -> [x, x, y]. The constant monomial 1 gives []. ValueError on a power that is not a positive integer."""
    if monom == 1:
        return []
    factors = []
    for arg in (monom.args if monom.is_Mul else (monom,)):
        if arg.is_Pow:
            if not (arg.exp.is_Integer and arg.exp > 0):
                raise ValueError(f"{arg} in {monom} is not a word in the generators: powers must be positive integers")
            factors.extend([arg.base] * int(arg.exp))
        else:
            factors.append(arg)
    return factors


def num_inverse(n: Expr | int64 | int, coeff_mod: int) -> Expr | int:
    """The inverse of n: an exact rational over Q (coeff_mod=0), otherwise the inverse mod coeff_mod."""
    if coeff_mod == 0:
        return sympy.Rational(n)**(-1)
    return pow(int(n), -1, coeff_mod)


def residue(number: Any, coeff_mod: int) -> int:
    """A rational number a/b mod coeff_mod, as a b^-1 in 0, ..., coeff_mod - 1. A float must be a whole number. Raises
    ValueError when b is not invertible mod coeff_mod, so when p divides b for a prime coeff_mod = p."""
    value = sympy.sympify(number)
    if value.is_Float and float(value).is_integer():
        value = sympy.Integer(int(value))
    if not value.is_Rational:
        raise ValueError(f"The coefficient {number} is not a rational number, so it has no value mod {coeff_mod}")
    if math.gcd(int(value.q), coeff_mod) != 1:
        raise ValueError(f"The coefficient {number} has no value mod {coeff_mod}: its denominator {value.q} is not "
                         f"invertible")
    return int(value.p) * pow(int(value.q), -1, coeff_mod) % coeff_mod


def _rational_array(a: ndarray) -> ndarray:
    """An object array of sympy Rationals with the values of a, for exact arithmetic over Q."""
    out = np.empty(a.shape, dtype=object)
    for index, value in np.ndenumerate(a):
        out[index] = sympy.Rational(value)
    return out


def _exact_array(a: ndarray) -> ndarray:
    """An object array with the values of a as Python integers, and as sympy Rationals where they are not whole. Unlike
    those of an int64 array, the entries can grow without limit."""
    out = np.empty(a.shape, dtype=object)
    for index, value in np.ndenumerate(a):
        exact = sympy.Rational(value)
        out[index] = int(exact) if exact.is_Integer else exact
    return out


def one_hot_array(i: int, shape: int) -> ndarray:
    """Return an array of size shape with zeros everywhere except having a one at index i

    :param i: Index of the 1
    :param shape: length of the array
    :return: numpy array of vector shape
    """
    output = np.zeros(shape)
    output[i] = 1
    return output


class Differential:
    """Differential of a sympy symbol."""

    def __init__(self, expression: Any, coeff_mod: int = 2) -> None:
        self.coeff_mod = coeff_mod
        # store expression reduced modulo coeff_mod (so display and downstream agree)
        self.expression = self._reduce_mod(expression) if coeff_mod != 0 else sympy.sympify(expression)

    def __repr__(self) -> str:
        # Always render reduced form when working over a finite field
        if self.coeff_mod != 0:
            return str(self._reduce_mod(self.expression))
        return str(self.expression)

    def is_linear(self) -> bool:
        """Returns True or False is the expression is linear"""
        return polynomials.is_linear(self.expression)

    def linearize(self, subs: dict[Symbol, int]) -> Differential:
        """Return linearized differential"""
        return self.bilinearize(subs, subs)

    def bilinearize(self, subs_1: dict[Symbol, Expr | int], subs_2: dict[Symbol, Expr | int]) -> Differential:
        """The bilinearized differential: each monomial x_1 ... x_n becomes the sum over i of
        subs_1(x_1 ... x_(i-1)) x_i subs_2(x_(i+1) ... x_n), with powers read as repeated letters (x**2 = x x).
        Commuting factors (coefficient symbols such as t) are part of the coefficient, not letters."""
        poly = sympy.sympify(self.expression)
        output = 0
        if not poly.is_number:
            # override use of defaultdict
            coeff_dict = dict(poly.as_coefficients_dict())
            output_summands = []
            for monom, coeff in coeff_dict.items():
                if monom.is_number:
                    continue
                commuting, non_commuting = monom.args_cnc()
                coeff *= prod(commuting)
                args = word_factors(prod(non_commuting))
                for i in range(len(args)):
                    factor_1 = prod([subs_1.get(s, s) for s in args[:i]])
                    factor_2 = prod([subs_2.get(s, s) for s in args[i+1:]])
                    output_summands.append(coeff * factor_1 * args[i] * factor_2)
            output = sum(output_summands)
        return Differential(expression=output, coeff_mod=self.coeff_mod)

    def _reduce_mod(self, expr: Any) -> Expr:
        """expr with each coefficient reduced mod coeff_mod (see residue)."""
        poly = sympy.sympify(expr)
        if poly.is_number:
            return sympy.Integer(residue(poly, self.coeff_mod))
        terms = []
        for monom, coeff in dict(poly.as_coefficients_dict()).items():
            c = residue(coeff, self.coeff_mod)
            if c != 0:
                terms.append(c * monom)
        return sympy.Add(*terms)


class Matrix:
    """Attributes:

    values: np.array
    n_rows: Int
    n_cols: Int
    coeff_mod: Consider as matrix with coeffs modulus this number
    ref: Row echelon form
    ref_q: Matrix such that ref_q * ref = self
    ref_q_inv: Inverse of ref_q
    ref_form: Is the matrix REF (row echelon form) or RREF (reduced row echeleon form)?

    With coeff_mod=0 the computations are exact, with Python integers and rationals, so that no entry can overflow.
    """
    REF = 'REF'
    RREF = 'RREF'
    # From this modulus on, a product of two residues could pass the limits of int64 and float64 arrays
    LARGE_MODULUS = 2 ** 20

    def __init__(self, values: Sequence[ndarray | list[int]] | ndarray, coeff_mod: int = 0) -> None:
        self._exact = coeff_mod == 0 or coeff_mod >= self.LARGE_MODULUS
        self.values = np.array(values, dtype=object if self._exact else None)
        if self.values.ndim != 2:
            raise ValueError(f'Matrix has unfriendly shape {self.values.shape}')
        if self._exact:
            self.values = _exact_array(self.values)
        self.n_rows, self.n_cols = self.values.shape
        self.coeff_mod = coeff_mod
        self._weird_shape = False
        if self.n_rows == 0:
            self._init_wrong_shape()
            return

        if coeff_mod != 0:
            self.values %= self.coeff_mod
        self.ref_form: str | None = None
        self.ref: Matrix | None = None
        self.ref_q: Matrix | None = None
        self.ref_q_inv: Matrix | None = None
        self.ref_free_indices: list[int] | None = None
        self.ref_pivot_indices: list[list[int]] | None = None
        self._kernel: list[ndarray] | None = None
        self._rank_im: int | None = None
        self._rank_ker: int | None = None
        self._det: Any = None
        self._n_swaps = 0

    def __repr__(self) -> str:
        return str(self.values)

    @overload
    def __mul__(self, other: Matrix) -> Matrix: ...

    @overload
    def __mul__(self, other: ndarray | list[int]) -> ndarray: ...

    def __mul__(self, other: Matrix | ndarray | list[int]) -> Matrix | ndarray:
        """Allows us to use X * Y with X a matrix and Y a matrix or array"""
        if isinstance(other, Matrix):
            return self.multiply(other)
        return self.multiply_array(other)

    def _init_wrong_shape(self) -> None:
        """A matrix with no rows (a map to the zero space) is already in row echelon form."""
        self._weird_shape = True
        self.ref = self
        self.ref_q = self
        self.ref_q_inv = self
        self._rank_im = 0
        self._rank_ker = self.n_cols
        self._det = 0
        self.ref_pivot_indices = []
        self.ref_free_indices = list(range(self.n_cols))

    def delete(self, rows: Iterable[int] = (), cols: Iterable[int] = ()) -> Matrix:
        """Return the Matrix obtained by deleting rows and columns"""
        return Matrix(np.delete(np.delete(self.values, list(rows), 0), list(cols), 1), coeff_mod=self.coeff_mod)

    def multiply(self, other: Matrix) -> Matrix:
        """Multiply self with another Matrix. Must have appropriate dimensions and have the same coeff modulus.

        :param other: Other instance of Matrix
        :return: Matrix
        """
        if not isinstance(other, Matrix):
            raise ValueError(f"Trying to multiply matrix with {other.__class__}")
        if not self.coeff_mod == other.coeff_mod:
            raise ValueError(f"Trying to multiply matrix having coeff_modulus={self.coeff_mod} "
                             f"with other having coeff_modulus={other.coeff_mod}")
        values = np.dot(self.values, other.values)
        return Matrix(values=values, coeff_mod=self.coeff_mod)

    def multiply_array(self, array: ndarray | list[int]) -> ndarray:
        """Multiple self with a 1-d array.

        :param array: 1-d array (list or numpy array)
        :return: 1-d numpy array
        """
        output = np.dot(self.values, array)
        if self.coeff_mod != 0:
            output %= self.coeff_mod
        return output

    def rank_im(self) -> int:
        """The rank of the matrix (the dimension of its image)."""
        if self.n_rows == 0 or self.n_cols == 0:
            return 0
        if self._rank_im is None:
            self.set_row_echelon()
        assert self._rank_im is not None
        return self._rank_im

    def rank_ker(self) -> int:
        """The dimension of the kernel, n_cols minus the rank."""
        if self.n_cols == 0:
            return 0
        if self.n_rows == 0:
            return self.n_cols
        if self._rank_ker is None:
            self.set_row_echelon()
        assert self._rank_ker is not None
        return self._rank_ker

    def set_row_echelon(self) -> None:
        """Set ref, ref_q, ref_q_inv, rank_im, rank_ker attributes for self. Sets self.ref_form = self.REF

        :return: None
        """
        if self._weird_shape:
            return
        ref = self.values.copy()
        ref_q = np.identity(self.n_rows)
        ref_q_inv = np.identity(self.n_rows)
        if self._exact or ref.dtype == object:
            ref, ref_q, ref_q_inv = (_exact_array(a) for a in (ref, ref_q, ref_q_inv))
        self._n_swaps = 0
        row_num = 0
        col_num = 0
        while row_num < self.n_rows:
            while col_num < self.n_cols and not (np.any(ref[row_num:, col_num])):
                col_num += 1
            if col_num == self.n_cols:
                break
            ref, ref_q, ref_q_inv = self._row_reduce(ref, ref_q, ref_q_inv, row_num, col_num)
            row_num += 1
        self.ref = Matrix(ref, coeff_mod=self.coeff_mod)
        self.ref.ref_form = self.REF
        self.ref_q = Matrix(ref_q, coeff_mod=self.coeff_mod)
        self.ref_q_inv = Matrix(ref_q_inv, coeff_mod=self.coeff_mod)
        self._rank_im = row_num
        self._rank_ker = self.n_cols - row_num
        # The pivot of each of the first rank rows is its first nonzero entry; every other column is free
        pivot_indices = [[r, int(np.flatnonzero(ref[r])[0])] for r in range(row_num)]
        pivot_columns = {c for _, c in pivot_indices}
        self.ref_pivot_indices = pivot_indices
        self.ref_free_indices = [c for c in range(self.n_cols) if c not in pivot_columns]
        self.ref_form = self.REF
        if self.n_rows == self.n_cols:
            # Each row swap flips the sign; the other row operations add multiples of rows and keep it.
            det = (-1) ** self._n_swaps * prod([self.ref.values[k, k] for k in range(self.n_cols)])
            if self.coeff_mod != 0:
                det %= self.coeff_mod
            self._det = det

    def set_red_row_echelon(self) -> None:
        """Override the ref variables with variables associated to reduced row echelon form,
        Sets self.ref_form = self.RREF

        :return: None
        """
        if self._weird_shape:
            return
        if self.ref is None:
            self.set_row_echelon()
        assert self.ref is not None and self.ref_q is not None and self.ref_q_inv is not None
        assert self.ref_pivot_indices is not None
        ref, ref_q, ref_q_inv = self.ref.values, self.ref_q.values, self.ref_q_inv.values
        if self.coeff_mod == 0:
            # Over Q the pivots are divided out, so hold exact rationals rather than integers that would truncate
            ref, ref_q, ref_q_inv = (_rational_array(a) for a in (ref, ref_q, ref_q_inv))
        for row_num, col_num in self.ref_pivot_indices:
            if self.coeff_mod != 2:
                ref, ref_q, ref_q_inv = self._rref_normalize(ref, ref_q, ref_q_inv, row_num, col_num)
            ref, ref_q, ref_q_inv = self._rref_column_clean(ref, ref_q, ref_q_inv, row_num, col_num)
        self.ref = Matrix(ref, coeff_mod=self.coeff_mod)
        self.ref.ref_form = self.RREF
        self.ref_q = Matrix(ref_q, coeff_mod=self.coeff_mod)
        self.ref_q_inv = Matrix(ref_q_inv, coeff_mod=self.coeff_mod)
        self.ref_form = self.RREF

    def kernel(self) -> list[ndarray]:
        """Sets and returns the kernel as a list of column vectors"""
        if self._kernel is not None:
            return self._kernel
        if self.ref_form != self.RREF:
            self.set_red_row_echelon()
        assert self.ref is not None and self.ref_pivot_indices is not None and self.ref_free_indices is not None
        # we can compute the span of the kernel using the free variable columns
        kernel = []
        # sorted pivot indices with largest row coming first
        pivot_indices = sorted(self.ref_pivot_indices, key=lambda t: t[0], reverse=True)
        for i in self.ref_free_indices:
            free_column = self.ref.values[:, i].copy()
            v = np.zeros(self.n_cols, dtype=object if self._exact else float)
            v[i] = 1
            relevant_pivots = [[r, c] for r, c in pivot_indices if c < i]
            for r, c in relevant_pivots:
                coeff = -free_column[r]
                v[c] = coeff
                free_column += coeff*self.ref.values[:, c]
            if self.coeff_mod != 0:
                v %= self.coeff_mod
            kernel.append(v)
        self._kernel = kernel
        return self._kernel

    def is_square(self) -> bool:
        """Return True or False for if the matrix is square"""
        return self.n_rows == self.n_cols

    def det(self) -> Any:
        """Return determinant of matrix as element of Z/coeff_mod, exactly over Q when coeff_mod is 0"""
        if not self.is_square():
            raise ValueError("Trying to compute det of non-square matrix")
        if self._det is None:
            self.set_row_echelon()
        assert self._det is not None
        return self._det

    def get_inverse(self) -> Matrix:
        """Return inverse if it exists, otherwise raise ValueError"""
        if not self.is_square():
            raise ValueError("Trying to invert non-square matrix")
        if self.det() == 0:
            raise ValueError(f"Trying to invert non-invertible matrix,\n{self}")
        # ref_q_inv * self = ref, and ref is the identity only once it is in reduced row echelon form.
        if self.ref_form != self.RREF:
            self.set_red_row_echelon()
        assert self.ref_q_inv is not None
        return self.ref_q_inv

    def _row_reduce(self, ref: ndarray, ref_q: ndarray, ref_q_inv: ndarray, k: int, l: int) -> tuple[ndarray, ...]:
        while np.any(ref[k + 1:, l]):
            ref, ref_q, ref_q_inv = self._ref_swap(ref, ref_q, ref_q_inv, k, l)
            ref, ref_q, ref_q_inv = self._ref_addition(ref, ref_q, ref_q_inv, k, l)
        if self.coeff_mod != 0:
            ref %= self.coeff_mod
            ref_q %= self.coeff_mod
            ref_q_inv %= self.coeff_mod
        return ref, ref_q, ref_q_inv

    def _ref_swap(
        self, ref: ndarray, ref_q: ndarray, ref_q_inv: ndarray, row_num: int, col_num: int
    ) -> tuple[ndarray, ...]:
        (_a, i) = self._smallest_nonzero_index(ref[:, col_num], row_num)
        if i != row_num:
            self._n_swaps += 1
        ref[[i, row_num], :] = ref[[row_num, i], :]
        ref_q_inv[[i, row_num], :] = ref_q_inv[[row_num, i], :]  # row swap
        ref_q[:, [i, row_num]] = ref_q[:, [row_num, i]]  # column swap
        if self.coeff_mod != 0:
            ref %= self.coeff_mod
            ref_q %= self.coeff_mod
            ref_q_inv %= self.coeff_mod
        return ref, ref_q, ref_q_inv

    @staticmethod
    def _smallest_nonzero_index(v: ndarray, k: int) -> tuple[Any, Any]:
        """Return (alpha, i) where alpha is the smallest absolute value of a nonzero entry v[i] with i >= k, and i is
        the first index where it occurs. Returns (0, nan) if v[k:] is zero."""
        tail = np.abs(v[k:])
        nonzero = np.nonzero(tail)[0]
        if len(nonzero) == 0:
            return 0, np.nan
        i = nonzero[np.argmin(tail[nonzero])]
        return tail[i], k + int(i)

    def _ref_addition(
        self, ref: ndarray, ref_q: ndarray, ref_q_inv: ndarray, row_num: int, col_num: int
    ) -> tuple[ndarray, ...]:
        for i in range(row_num + 1, ref_q.shape[0]):
            coeff = (ref[i, col_num] // ref[row_num, col_num])
            if self.coeff_mod != 0:
                coeff %= self.coeff_mod
            # row add i,k,-q
            ref[i] += (-coeff * ref[row_num])
            ref_q_inv[i] += (-coeff * ref_q_inv[row_num])  # row add
            ref_q[:, row_num] += (coeff * ref_q[:, i])  # column add (note i,k are switched)
            if self.coeff_mod != 0:
                ref[i] %= self.coeff_mod
                ref_q_inv[i] %= self.coeff_mod
                ref_q[:, row_num] %= self.coeff_mod
        if self.coeff_mod != 0:
            ref %= self.coeff_mod
            ref_q %= self.coeff_mod
            ref_q_inv %= self.coeff_mod
        return ref, ref_q, ref_q_inv

    def _rref_normalize(
        self, ref: ndarray, ref_q: ndarray, ref_q_inv: ndarray, row_num: int, col_num: int
    ) -> tuple[ndarray, ...]:
        coeff = ref[row_num, col_num]
        coeff_inv = num_inverse(coeff, self.coeff_mod)
        # divide ref and ref_q_inv row by coefficient at the pivot
        ref[row_num, :] = coeff_inv * ref[row_num, :]
        ref_q_inv[row_num, :] = coeff_inv * ref_q_inv[row_num, :]
        # multiple ref_q column by coefficient at the pivot
        ref_q[:, row_num] = coeff * ref_q[:, row_num]
        if self.coeff_mod != 0:
            ref %= self.coeff_mod
            ref_q %= self.coeff_mod
            ref_q_inv %= self.coeff_mod
        return ref, ref_q, ref_q_inv

    def _rref_column_clean(
        self, ref: ndarray, ref_q: ndarray, ref_q_inv: ndarray, row_num: int, col_num: int
    ) -> tuple[ndarray, ...]:
        # add rows to eliminate entries above the specified pivot entry
        if not ref[row_num, col_num] == 1:
            raise ValueError(f"ref[row_num, col_num] = {ref[row_num, col_num]} != 1")
        if row_num == 0:
            return ref, ref_q, ref_q_inv
        for i in range(row_num):
            coeff = ref[i, col_num]
            ref[i, :] -= coeff * ref[row_num, :]
            ref_q_inv[i, :] -= coeff * ref_q_inv[row_num, :]
            ref_q[:, row_num] += coeff * ref_q[:, i]
        if self.coeff_mod != 0:
            ref %= self.coeff_mod
            ref_q %= self.coeff_mod
            ref_q_inv %= self.coeff_mod
        return ref, ref_q, ref_q_inv


class LinearMap:
    """Interface to matrices for linear polynomial expressions"""

    def __init__(self, coeff_dict: dict[Symbol, Expr], range_symbols: list[Any], coeff_mod: int = 2) -> None:
        """
        :param coeff_dict: Dict of the form {symbol: sympy expression}
        :param range_symbols: Symbols of the target.
        :param coeff_mod: Coefficient modulus to use
        """
        self.coeff_dict = coeff_dict
        self.range_symbols = range_symbols
        self.coeff_mod = coeff_mod
        self._set_dims()
        self._set_domain_symbols()
        self._set_matrix()
        self._kernel: list[Expr | int] | None = None

    def __repr__(self) -> str:
        return str(self.coeff_dict)

    def rank_ker(self) -> int:
        """The dimension of the kernel of the linear map."""
        return self.matrix.rank_ker()

    def rank_im(self) -> int:
        """The rank of the linear map."""
        return self.matrix.rank_im()

    def array_to_domain_expression(self, array: ndarray) -> Expr | int:
        """The linear combination of the domain symbols with the coefficients in array."""
        array_len = len(array)
        n_symbols = len(self.domain_symbols)
        if not array_len == n_symbols:
            raise ValueError(f"Trying to get expression for len(array)={array_len} from {n_symbols} symbols")
        v_out = 0
        for i in range(self.dim_domain):
            v_out += array[i] * self.domain_symbols[i]
        return v_out

    def kernel(self) -> list[Expr | int]:
        """A basis of the kernel, as linear combinations of the domain symbols (cached)."""
        if self._kernel is None:
            mat_ker = self.matrix.kernel()
            self._kernel = [self.array_to_domain_expression(v) for v in mat_ker]
        return self._kernel

    def _set_dims(self) -> None:
        self.dim_domain = len(self.coeff_dict.keys())
        self.dim_range = len(self.range_symbols)

    def _set_domain_symbols(self) -> None:
        """Encode input and output symbols as `onehot` vectors so that they could be turned into a matrix"""
        self.domain_symbols = sorted(self.coeff_dict.keys(), key=str)

    def _set_matrix(self) -> None:
        """Column i holds the coefficients of the image of domain_symbols[i], one row per range symbol: exact rational
        numbers over Q, and residues mod coeff_mod. The expressions should be linear in the range symbols; any other
        terms are ignored."""
        # Python integers and rationals, so that nothing is rounded or cut off
        values = np.zeros((len(self.range_symbols), len(self.domain_symbols)), dtype=object)
        row_index = {s: j for j, s in enumerate(self.range_symbols)}
        for i, symbol in enumerate(self.domain_symbols):
            coeffs = sympy.expand(sympy.sympify(self.coeff_dict[symbol])).as_coefficients_dict()
            for monom, coeff in coeffs.items():
                j = row_index.get(monom)
                if j is not None:
                    values[j][i] = residue(coeff, self.coeff_mod) if self.coeff_mod else sympy.Rational(coeff)
        if self.coeff_mod:
            values = values.astype(np.int64 if self.coeff_mod < Matrix.LARGE_MODULUS else object)
        self.matrix = Matrix(values=values, coeff_mod=self.coeff_mod)
