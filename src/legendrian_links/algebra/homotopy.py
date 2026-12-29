"""Homotopy of augmentations: whether two augmentations of a DGA are DGA homotopic, the homotopy classes of a list of
augmentations, the numbers of classes without listing them, and the homotopy cardinality of the augmentation category
(Ng-Rutherford-Shende-Sivek).

An augmentation e: A -> Z/p is a graded algebra map with e d = 0, so it is nonzero only on generators of degree 0
(mod grading_mod). Two augmentations are DGA homotopic (Kalman, Braid-positive Legendrian links, 2006) when there is a
linear map K: A -> Z/p of degree +1 with

    K(xy) = K(x) e_2(y) + (-1)^|x| e_1(x) K(y)    and    e_1 - e_2 = K d.

For a knot with one base point this is isomorphism in the augmentation category Aug_+ (Ng-Rutherford-Shende-Sivek-
Zaslow, arXiv:1502.04939v3, Proposition 5.19), unless grading_mod is 1. There t has degree -1 mod 1, so a homotopy can
be nonzero on t, while this module takes K(t) = 0, so its classes can be finer.

Homotopy reduces to linear algebra over Z/p:

1. Generators suffice: for augmentations e_1, e_2 and an (e_1, e_2)-derivation K, both sides of e_1 - e_2 = K d are
   (e_1, e_2)-derivations, so they agree on A once they agree on generators.
2. K is nonzero only on generators of degree -1 and e_1 - e_2 only on generators of degree 0, so there is one equation
   for each generator g of degree 0, and none for the other generators.
3. A nonzero term e_1(w_1 ... w_{i-1}) K(w_i) e_2(w_{i+1} ... w_k) of K(w_1 ... w_k) has a prefix of degree 0, so every
   sign is +1. (With an odd grading_mod the signs are not defined, so that needs coefficients Z/2.)
4. The equation for g is (e_1 - e_2)(g) = sum_x M[g][x] K(x), where M is the bilinearized differential for (e_1, e_2)
   (e_1 on the letters left of x, e_2 on those right of it: DGA.bilinearized_slots) from degree 0 to degree -1.

So e_1 and e_2 are homotopic iff e_1 - e_2, as a vector on the degree 0 generators, is in the span of the columns of M.
Equivalently, the functional e_1 - e_2 vanishes on bilinearized H_0 (it vanishes on bilinearized boundaries anyway).

For a knot in R^3 with Z gradings, the class of e has p^rho(e) augmentations, with rho(e) the rank of the linearized
differential of e from degree 0 to degree -1 (Ng-Rutherford-Shende-Sivek, arXiv:1511.06724v1, Corollary 11), and the
linearized homology determines rho(e). homotopy_class_counts counts the classes from this.
"""
from __future__ import annotations

import graphlib
import itertools
from collections import Counter
from collections.abc import Callable, Iterable, Iterator, Sequence
from typing import TYPE_CHECKING, Any, NamedTuple

import sympy

from ..surgery.sparse_rank import SparseMatrix, reduce_with_chains
from .complexes import DEGREE_VAR

if TYPE_CHECKING:
    from sympy.core.expr import Expr
    from sympy.core.symbol import Symbol

    from .dga import DGA

# homotopy_classes lists each class (the orbit method) only when there are at most this many maps K (coeff_mod ** number
# of degree -1 generators) and no more than augmentations: a map costs about as much as a fifth of a pair test
MAX_ORBIT = 2 ** 16


class Cardinality(NamedTuple):
    """The homotopy cardinality of the augmentations, or None with the reason it could not be computed."""
    value: Expr | None
    reason: str


def _check_supported(dga: DGA) -> None:
    """Raise ValueError for a DGA whose homotopies this module does not handle."""
    if dga.commutative:
        raise ValueError("Homotopy of augmentations needs a non-commutative DGA: the commutative quotient forgets the "
                         "order of factors, which the bilinearized differential depends on")
    if not dga.coeff_mod:
        raise ValueError("Homotopy of augmentations needs coefficients Z/p (coeff_mod a prime), not Z")
    if dga.grading_mod % 2 and dga.coeff_mod != 2:
        raise ValueError(f"With grading_mod {dga.grading_mod} (odd) the signs (-1)^|x| are not defined, so homotopy "
                         f"needs coeff_mod 2, not {dga.coeff_mod}")


def _degree_minus_one(dga: DGA) -> int:
    """The degree -1, reduced mod grading_mod as the gradings are."""
    return -1 % dga.grading_mod if dga.grading_mod else -1


def _positions_of_degree(dga: DGA, degree: int) -> list[int]:
    """The positions in dga.gradings of the generators of this degree."""
    return [i for i, grading in enumerate(dga.gradings.values()) if grading == degree]


def _system_from_factors(
    dga: DGA, values_1: Sequence[int], values_2: Sequence[int], left_1: list[Any], right_2: list[Any]
) -> tuple[dict[int, dict[int, int]], dict[int, int]]:
    """homotopy_system from the augmentation values and their bilinearized_factors (left factors of aug_1, right
    factors of aug_2), so that classes can reuse the factors of each augmentation."""
    p = dga.coeff_mod
    gradings, _ = dga.indexed_differential_words()
    minus_one = _degree_minus_one(dga)
    rows: dict[int, dict[int, int]] = {}
    for g, column in dga._bilin_columns(left_1, right_2).items():
        if gradings[g] != 0:
            continue
        row = {x: c % p for x, c in column.items() if gradings[x] == minus_one and c % p}
        if row:
            rows[g] = row
    rhs = {g: (a - b) % p for g, (a, b) in enumerate(zip(values_1, values_2, strict=True)) if (a - b) % p}
    return rows, rhs


def homotopy_system(
    dga: DGA, aug_1: dict[Symbol, Any], aug_2: dict[Symbol, Any]
) -> tuple[dict[int, dict[int, int]], dict[int, int]]:
    """The linear system for a homotopy from aug_1 to aug_2 (module docstring, step 4), with generators numbered by
    their position in dga.gradings: (rows, rhs) with rows[g] = {x: M[g][x]} for the degree 0 generators g and degree -1
    generators x, and rhs[g] = (aug_1(g) - aug_2(g)) mod p. Zero entries are left out. A homotopy is a K with
    sum_x M[g][x] K(x) = rhs[g] for every degree 0 generator g."""
    _check_supported(dga)
    values_1, values_2 = dga.augmentation_values(aug_1), dga.augmentation_values(aug_2)
    left_1, _ = dga.bilinearized_factors(values_1)
    _, right_2 = dga.bilinearized_factors(values_2)
    return _system_from_factors(dga, values_1, values_2, left_1, right_2)


def solve_mod_p(
    rows: dict[int, dict[int, int]], rhs: dict[int, int], unknowns: Sequence[int], p: int
) -> dict[int, int] | None:
    """A solution K ({unknown: nonzero value mod p}) of sum_x rows[g][x] K(x) = rhs[g] for every g, or None if there is
    none. The columns of the system and then rhs are reduced with reduce_with_chains: rhs is in the column span iff it
    reduces to zero, and its chain then says which combination of columns gives it."""
    equations = sorted(set(rows) | set(rhs))
    row_index = {g: i for i, g in enumerate(equations)}
    unknown_index = {x: j for j, x in enumerate(unknowns)}
    columns: list[dict[int, int]] = [{} for _ in unknowns]
    for g, row in rows.items():
        for x, c in row.items():
            columns[unknown_index[x]][row_index[g]] = c
    columns.append({row_index[g]: c for g, c in rhs.items()})
    leads, chains = reduce_with_chains(SparseMatrix(columns, len(equations)), p)
    if leads[-1] is not None:
        return None
    # chains[-1] has rhs - sum_j (-chain[j]) column_j = 0, with chain[rhs] = 1
    return {unknowns[j]: -c % p for j, c in chains[-1].items() if j < len(unknowns) and -c % p}


def homotopy(dga: DGA, aug_1: dict[Symbol, Any], aug_2: dict[Symbol, Any]) -> dict[Symbol, int] | None:
    """A homotopy from aug_1 to aug_2: the values {generator: K(generator)} of K on the degree -1 generators (zero
    values left out), or None if the augmentations are not homotopic. See the module docstring."""
    rows, rhs = homotopy_system(dga, aug_1, aug_2)
    k = solve_mod_p(rows, rhs, _positions_of_degree(dga, _degree_minus_one(dga)), dga.coeff_mod)
    if k is None:
        return None
    generators = list(dga.gradings)
    return {generators[x]: value for x, value in k.items()}


def _suffix_order(dga: DGA) -> list[int] | None:
    """The degree 0 generators (by position) in an order where every letter right of a degree -1 letter in a term of
    d(g) comes before g, or None when there is no such order. For an LCH DGA the action order is one, since d lowers
    action. This is the order in which _class_members solves for the values of an augmentation."""
    gradings, _ = dga.indexed_differential_words()
    minus_one = _degree_minus_one(dga)
    dependencies: dict[int, set[int]] = {g: set() for g in _positions_of_degree(dga, 0)}
    for g, x, _, _, after in dga.bilinearized_slots():
        if gradings[g] == 0 and gradings[x] == minus_one:
            dependencies[g].update(after)
    try:
        return list(graphlib.TopologicalSorter(dependencies).static_order())
    except graphlib.CycleError:
        return None


def _class_members(dga: DGA, values: Sequence[int], order: list[int]) -> Iterator[tuple[int, ...]]:
    """The values of every augmentation e' homotopic to the augmentation with these values (some more than once).

    For each K on the degree -1 generators, e' is solved from e - e' = K d in the order of _suffix_order: for a degree
    0 generator g, e'(g) = e(g) - sum c e(before) K(x) e'(after) over the slots (g, x, c, before, after) of
    bilinearized_slots with x of degree -1, and e'(after) only needs generators that come before g. Every e' homotopic
    to e arises this way (from its homotopy K). Conversely an e' that arises and is an augmentation is homotopic to e
    (module docstring, step 1), so the caller keeps only those found among its augmentations."""
    gradings, _ = dga.indexed_differential_words()
    minus_one = _degree_minus_one(dga)
    p = dga.coeff_mod
    unknowns = _positions_of_degree(dga, minus_one)
    unknown_index = {x: j for j, x in enumerate(unknowns)}
    left, _ = dga.bilinearized_factors(list(values))
    terms: dict[int, list[tuple[int, int, tuple[int, ...]]]] = {g: [] for g in order}
    for (g, x, _, _, after), c in zip(dga.bilinearized_slots(), left, strict=True):
        if c % p and gradings[g] == 0 and gradings[x] == minus_one:
            terms[g].append((c % p, unknown_index[x], after))
    for k in itertools.product(range(p), repeat=len(unknowns)):
        new = [0] * len(values)
        for g in order:
            value = values[g]
            for c, j, after in terms[g]:
                if k[j]:
                    product = c * k[j]
                    for y in after:
                        product *= new[y]
                    value -= product
            new[g] = value % p
        yield tuple(new)


def _orbit_classes(dga: DGA, values: list[tuple[int, ...]], order: list[int]) -> list[list[int]]:
    """homotopy_classes by listing the class of each augmentation not yet placed (_class_members)."""
    index = {v: i for i, v in enumerate(values)}
    placed = [False] * len(values)
    classes = []
    for i, v in enumerate(values):
        if placed[i]:
            continue
        members = sorted({index[w] for w in _class_members(dga, v, order) if w in index})
        for j in members:
            placed[j] = True
        classes.append(members)
    return classes


def _pair_classes(dga: DGA, values: list[tuple[int, ...]]) -> list[list[int]]:
    """homotopy_classes by testing each augmentation against one member of each class found so far. Homotopic
    augmentations have isomorphic linearized homology (their linearized complexes are isomorphic), so only classes
    with the same linearized Poincare polynomial are tried."""
    p = dga.coeff_mod
    unknowns = _positions_of_degree(dga, _degree_minus_one(dga))
    factors = [dga.bilinearized_factors(list(v)) for v in values]
    class_by_poly: dict[Any, list[int]] = {}
    classes: list[list[int]] = []
    for i, v in enumerate(values):
        left_i, right_i = factors[i]
        candidates = class_by_poly.setdefault(dga._bilin_poincare_poly_from_factors(left_i, right_i), [])
        for c in candidates:
            j = classes[c][0]
            rows, rhs = _system_from_factors(dga, values[j], v, factors[j][0], right_i)
            if solve_mod_p(rows, rhs, unknowns, p) is not None:
                classes[c].append(i)
                break
        else:
            candidates.append(len(classes))
            classes.append([i])
    return classes


def homotopy_classes(
    dga: DGA, augmentations: Sequence[dict[Symbol, Any]], method: str | None = None
) -> list[list[int]]:
    """The homotopy classes of the given augmentations, as sorted lists of their indices, ordered by smallest index.
    Classes are those of the whole DGA restricted to the list, so a partial list gives classes of that part.

    :param method: 'orbit' lists the class of each augmentation from all maps K on the degree -1 generators (needs an
        order as in _suffix_order); 'pairs' tests pairs with solve_mod_p; None picks 'orbit' when there is such an
        order and at most MAX_ORBIT maps K, else 'pairs'.
    """
    _check_supported(dga)
    values = [tuple(dga.augmentation_values(aug)) for aug in augmentations]
    if len(set(values)) != len(values):
        raise ValueError("The list of augmentations has repeats")
    order = _suffix_order(dga)
    n_maps = dga.coeff_mod ** len(_positions_of_degree(dga, _degree_minus_one(dga)))
    if method is None:
        method = 'orbit' if order is not None and n_maps <= min(MAX_ORBIT, len(values)) else 'pairs'
    if method == 'orbit':
        if order is None:
            raise ValueError("The orbit method needs the degree 0 generators in an order where d(g) only uses earlier "
                             "ones to the right of its degree -1 letter, and this DGA has none")
        return _orbit_classes(dga, values, order)
    if method == 'pairs':
        return _pair_classes(dga, values)
    raise ValueError(f"method must be None, 'orbit' or 'pairs', not {method!r}")


def homology_dimensions(poly: Expr) -> dict[int, int]:
    """{degree: dimension} from a (bi)linearized Poincare polynomial in DEGREE_VAR, such as 2*q + 4 + 1/q."""
    dims: dict[int, int] = {}
    for term, coefficient in sympy.expand(poly).as_coefficients_dict().items():
        base, exponent = term.as_base_exp()
        degree = 0 if term == 1 else int(exponent) if base == DEGREE_VAR else None
        if degree is None:
            raise ValueError(f"{poly} is not a Laurent polynomial in {DEGREE_VAR}")
        dims[degree] = dims.get(degree, 0) + int(coefficient)
    return {d: n for d, n in dims.items() if n}


def rank_to_degree_minus_one(gradings: Iterable[int], homology: dict[int, int]) -> int:
    """The rank of the linearized differential d_0 from the chords of degree 0 to those of degree -1, from the Z
    gradings of the chords and the dimensions {degree: dim H_k} of the linearized homology.

    With c_k chords of degree k, dim H_k = c_k - rank d_k - rank d_{k+1}. So rank d_k = c_k - dim H_k - rank d_{k+1}
    gives every rank from the top degree down. Raises ArithmeticError if one of them would be negative."""
    n_chords = Counter(gradings)
    rank = 0
    for k in range(max(n_chords, default=-1), -1, -1):
        rank = n_chords[k] - homology.get(k, 0) - rank
        if rank < 0:
            raise ArithmeticError(f"The homology {homology} does not fit the numbers of chords {dict(n_chords)}: the "
                                  f"differential from degree {k} would have rank {rank}")
    return rank


def _check_class_count_data(dga: DGA) -> None:
    """Raise ValueError unless homotopy_class_counts applies to dga."""
    _check_supported(dga)
    if dga.grading_mod:
        raise ValueError(f"homotopy_class_counts needs Z gradings (grading_mod 0), not grading_mod {dga.grading_mod}: "
                         f"use homotopy_classes, which lists the classes")
    if len(dga.coefficient_gradings) != 1:
        raise ValueError(f"homotopy_class_counts is for a knot with one base point, whose DGA has one entry in "
                         f"coefficient_gradings, not {len(dga.coefficient_gradings)}: for a link use "
                         f"aug_category.isomorphism_classes")
    if dga.homology_max_degree is not None:
        raise ValueError("homotopy_class_counts needs the whole linearized homology: use a DGA without "
                         "homology_max_degree (which a plat with 1-handles sets)")
    if dga.spec_poly:
        raise ValueError("homotopy_class_counts counts by linearized Poincare polynomials, not by those of a spectral "
                         "sequence: use a DGA without spec_poly")


def _has_linearized_polynomials(dga: DGA) -> bool:
    """Whether dga.bilin_polys holds the linearized Poincare polynomial of every augmentation of dga, at (i, i). Not
    when they are those of a spectral sequence, and not after a pickle too old to say whether they are, or whether they
    belong to its list (DGA.from_pickle)."""
    if dga.spec_poly or (dga.pickle_format is not None and dga.pickle_format < 2) or not dga.has_all_augmentations():
        return False
    assert dga.augmentations is not None
    polys = dga.bilin_polys or {}
    return all((i, i) in polys for i in range(len(dga.augmentations)))


def linearized_counts(dga: DGA) -> dict[Expr, int]:
    """{linearized Poincare polynomial: number of augmentations with it}, over all augmentations of dga.

    The polynomials in dga.bilin_polys are counted when they are there for every augmentation. Otherwise, over F_2 with
    compressed augmentations, DGA.linearized_poincare_counts counts the augmentations without expanding them, and the
    count is the full one also with aug_fill_na. In all other cases dga.augmentations must list all of them, and
    ValueError is raised if it does not."""
    if _has_linearized_polynomials(dga):
        assert dga.augmentations is not None
        return dict(Counter(dga.bilin_polys[i, i] for i in range(len(dga.augmentations))))
    if dga.coeff_mod == 2 and dga.augmentations_compressed is not None:
        return dga.linearized_poincare_counts()
    if dga.augmentations is not None and dga.has_all_augmentations():
        return dict(Counter(dga.bilin_poincare_poly(aug, aug) for aug in dga.augmentations))
    raise ValueError("homotopy_class_counts needs all the augmentations: call set_augmentations first, without "
                     "aug_fill_na or fill_na (over F_2 the compressed ones are enough)")


def homotopy_class_counts(dga: DGA) -> dict[Expr, int]:
    """{linearized Poincare polynomial: number of homotopy classes of augmentations with it}, for the Z-graded LCH DGA
    of a knot in R^3 with one base point, without grouping the augmentations into classes. A DGA does not know where it
    comes from, so this is not checked.

    By Ng-Rutherford-Shende-Sivek (arXiv:1511.06724v1), Proposition 7 and Corollary 11, and because homotopy is
    isomorphism in Aug_+ for a knot (NRSSZ arXiv:1502.04939v3, Proposition 5.19), the class of e has q^rho(e)
    augmentations, q = coeff_mod, with rho(e) the rank of the linearized differential of e from degree 0 to degree -1
    (docs/code_explanation.md, section 6.5). The linearized homology of e determines rho(e)
    (rank_to_degree_minus_one). So the number of classes with a polynomial is the number of augmentations with it
    divided by q^rho.

    linearized_counts counts the augmentations, and says when they need not be expanded.

    Raises ValueError for a commutative DGA, coefficients Z, grading_mod other than 0, a number of base points other
    than one, homology_max_degree, spec_poly and an incomplete list of augmentations, and ArithmeticError if a number of
    augmentations is not a multiple of the size of its classes."""
    _check_class_count_data(dga)
    counts: dict[Expr, int] = {}
    for poly, n in linearized_counts(dga).items():
        size = dga.coeff_mod ** rank_to_degree_minus_one(dga.gradings.values(), homology_dimensions(poly))
        counts[poly], remainder = divmod(n, size)
        if remainder:
            raise ArithmeticError(f"{n} augmentations have the linearized polynomial {poly}, not a multiple of the "
                                  f"size {size} of their homotopy classes")
    return counts


def check_cardinality_data(dga: DGA) -> None:
    """Raise ValueError unless dga has what homotopy_cardinality needs: every augmentation, decompressed, and no
    homology_max_degree. DGA.homotopy_cardinality also calls it first, before computing the homotopy classes."""
    if dga.homology_max_degree is not None or not dga.has_all_augmentations():
        raise ValueError("The homotopy cardinality needs all the augmentations (decompressed, with no free variables "
                         "filled by aug_fill_na or fill_na) and their whole linearized homology (no "
                         "homology_max_degree)")


def homotopy_cardinality(
    dga: DGA,
    classes: Sequence[Sequence[int]],
    linearized_polys: Sequence[Expr],
    automorphisms: Callable[[int], int | None] | None = None,
) -> Cardinality:
    """The homotopy cardinality of the augmentation category Aug_+ over F_q, q = coeff_mod (Ng-Rutherford-Shende-
    Sivek, arXiv:1511.06724, Section 1): the sum over homotopy classes [e] of

        q^(dim H^-1 - dim H^-2 + dim H^-3 - ...) / |Aut e|,    H^k = H^k Hom_+(e, e).

    Duality in Aug_+ (NRSSZ arXiv:1502.04939) gives dim H^k Hom_+(e, e) = dim LCH^e_{1-k}, the linearized homology in
    degree 1 - k. H^0 Hom_+(e, e) is spanned by the unit when dim LCH^e_1 = 1, so then |Aut e| = q - 1. Otherwise
    |Aut e| needs the product on H^0 Hom_+ (aug_category.automorphism_count): automorphisms(i) gives it for the
    augmentation with index i, or None when it cannot, and without it the value is None with the reason. This is for
    a Z-graded DGA (grading_mod 0) of a knot with one base point, where classes are isomorphism classes.

    :param classes: homotopy classes of all the augmentations, as from homotopy_classes
    :param linearized_polys: linearized Poincare polynomial of each augmentation, indexed as in classes
    :param automorphisms: |Aut e| of the augmentation with this index, for classes with dim LCH^e_1 > 1
    """
    check_cardinality_data(dga)
    if dga.grading_mod:
        return Cardinality(None, f"the homotopy cardinality needs Z gradings, not grading_mod {dga.grading_mod}")
    q = sympy.Integer(dga.coeff_mod)
    total = sympy.Integer(0)
    for members in classes:
        dims = homology_dimensions(linearized_polys[members[0]])
        dim_1 = dims.get(1, 0)
        count = q - 1 if dim_1 == 1 else automorphisms(members[0]) if dim_1 > 1 and automorphisms else None
        if count is None:
            return Cardinality(None, f"augmentation {members[0]} has dim LCH_1 = {dim_1}, so |Aut| needs the product "
                                     f"on H^0 Hom_+ (aug_category.automorphism_count), which gave no count")
        exponent = sum((-1) ** d * n for d, n in dims.items() if d >= 2)
        total += q ** exponent / count
    return Cardinality(total, "")
