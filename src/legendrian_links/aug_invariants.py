"""Telling two Legendrian knots in R^3 apart by their augmentation categories Aug_+.

Legendrian isotopic links have A-infinity equivalent categories Aug_+ (Ng-Rutherford-Shende-Sivek-Zaslow, NRSSZ,
arXiv:1502.04939v3, Theorem 4.20), also for gradings mod m when m divides 2r, r the rotation number, if m is even or the
field has characteristic 2 (their Remark 4.4). An equivalence gives a bijection of isomorphism classes of augmentations
and degree-preserving linear isomorphisms of all H^* Hom_+(e, f) that respect composition. So what is read from the
dimensions and the composition up to linear isomorphism, and counted over isomorphism classes, is an invariant.

distinguishing_value compares two knots by such counts. augmentations_by_unit lists all the augmentations of a link, at
every choice of units t_j; rulings.nrss_check_link uses it too.
"""
from __future__ import annotations

from collections import Counter
from collections.abc import Iterable, Iterator, Sequence
from typing import TYPE_CHECKING, Any, NamedTuple

from .algebra import aug_category, homotopy
from .lch import t_unit_choices

if TYPE_CHECKING:
    from .algebra.dga import DGA
    from .plat_diagram import PlatDiagram


def augmentations_by_unit(
    pd: PlatDiagram, base: aug_category.BasePointedDGA, caller: str, maslov_shifts: Sequence[int] | None = None
) -> Iterator[tuple[DGA, list[aug_category.Augmentation]]]:
    """For each choice of units t_j, the LCH DGA at these units (PlatDiagram.lch_dga_with_shifts) and its augmentations
    as Augmentations of base, in the order of dga.augmentations. base is pd.lch_base_pointed_dga(p, grading_mod,
    maslov_shifts) with p the coeff_mod of pd.lch_dga. Raises ValueError, in the name of the function caller, when
    aug_fill_na leaves some augmentations out."""
    for units in t_unit_choices(pd.n_components, base.coeff_mod):
        dga = pd.lch_dga_with_shifts(maslov_shifts, units, base.grading_mod)
        if dga.augmentations is None or not dga.has_all_augmentations():
            raise ValueError(f"{caller} needs all the augmentations: build the diagram without aug_fill_na, which "
                             f"keeps only some of them")
        yield dga, [aug_category.augmentation_from_dga(base, dga, aug) for aug in dga.augmentations]


class Distinction(NamedTuple):
    """A value that the isomorphism classes of augmentations of two knots take different numbers of times."""
    kind: str                   # 'dimensions' or 'products'
    value: aug_category.DimensionProfile | aug_category.ProductProfile
    counts: tuple[int, int]     # how many classes of the first and of the second knot have it


def _knot_base(pd: PlatDiagram, grading_mod: int) -> aug_category.BasePointedDGA:
    """The BasePointedDGA of a knot over the field of its set_lch. Raises ValueError as distinguishing_value says; with
    1-handles and for a wrong grading_mod this comes from lch_base_pointed_dga."""
    if pd.n_components != 1:
        raise ValueError(f"distinguishing_value compares knots, not links with {pd.n_components} components: for a "
                         f"link use the functions of algebra/aug_category.py")
    if pd.lch_dga is None or not pd.lch_dga.coeff_mod:
        raise ValueError("distinguishing_value needs the LCH DGA over a field: call set_lch with a prime coeff_mod "
                         "first")
    return pd.lch_base_pointed_dga(pd.lch_dga.coeff_mod, grading_mod)


def _class_representatives(pd: PlatDiagram, base: aug_category.BasePointedDGA) -> list[aug_category.Augmentation]:
    """One augmentation of each isomorphism class of a knot. Isomorphic ones have the same value on t, so each unit is
    done by itself. Unless grading_mod is 1 the classes are the homotopy classes (NRSSZ Proposition 5.19), which are
    faster to find."""
    representatives = []
    for dga, augmentations in augmentations_by_unit(pd, base, 'distinguishing_value'):
        if base.grading_mod == 1:
            classes = aug_category.isomorphism_classes(base, augmentations)
        else:
            assert dga.augmentations is not None    # checked by augmentations_by_unit
            classes = homotopy.homotopy_classes(dga, dga.augmentations)
        representatives += [augmentations[members[0]] for members in classes]
    return representatives


def _first_difference(kind: str, values_1: Iterable[Any], values_2: Iterable[Any]) -> Distinction | None:
    """The smallest value that the two lists hold different numbers of times, or None if they are equal as multisets."""
    counts_1, counts_2 = Counter(values_1), Counter(values_2)
    for value in sorted(counts_1.keys() | counts_2.keys()):
        if counts_1[value] != counts_2[value]:
            return Distinction(kind, value, (counts_1[value], counts_2[value]))
    return None


_Classes = tuple[aug_category.BasePointedDGA, Sequence[aug_category.Augmentation]]


def _compare_classes(classes_1: _Classes, classes_2: _Classes) -> Distinction | None:
    """Steps 1 and 2 of distinguishing_value, for two DGAs, each with one augmentation of every isomorphism class."""
    knots = classes_1, classes_2
    dimensions = [aug_category.dimension_profiles(aug_category.hom_dimension_table(base, classes))
                  for base, classes in knots]
    difference = _first_difference('dimensions', *dimensions)
    if difference is not None:
        return difference
    products = [[aug_category.product_profile(base, e) for e in classes] for base, classes in knots]
    return _first_difference('products', *products)


def _check_class_count(n_classes: int, max_classes: int | None) -> None:
    """Raise aug_category.TooManyElements if a knot has more than max_classes isomorphism classes."""
    if max_classes is not None and n_classes > max_classes:
        raise aug_category.TooManyElements(f"A knot has {n_classes} isomorphism classes of augmentations, more than "
                                           f"max_classes = {max_classes}")


def distinguishing_value(pd_1: PlatDiagram, pd_2: PlatDiagram, grading_mod: int = 0,
                         max_classes: int | None = None) -> Distinction | None:
    """A value of the augmentation categories that tells two Legendrian knots in R^3 apart, or None if the values
    compared here agree. If it is not None the knots are not Legendrian isotopic (module docstring).

    None means only that these values agree. It does not show that the knots are isotopic. The smooth type, tb and the
    rotation number of the knots are not compared, so check those first.

    The field is F_p with p the coeff_mod of set_lch, which must be called first on both (lazy_augs=True is enough). The
    augmentations are graded mod grading_mod and taken at every unit t. With one augmentation from each isomorphism
    class, it compares

    1. how many classes have each DimensionProfile (kind 'dimensions'): the dimensions of H^* Hom_+ of the class with
       itself, and with all the classes;
    2. only if these agree, how many classes have each product_profile (kind 'products'): the rank profiles of the
       products on H^* Hom_+(e, e).

    The answer is the smallest value whose counts differ, so it does not depend on the order of the augmentations.

    max_classes is the most isomorphism classes that either knot may have, counted over every unit t. The table of
    dimensions has one entry for each pair of classes of a knot. None, the default, is no limit.

    Raises ValueError for a link, with 1-handles, without an LCH DGA over a field, for two different primes, when
    grading_mod does not divide 2r for both knots (0 needs r = 0) or is odd with p other than 2, and when aug_fill_na
    leaves out augmentations. Raises aug_category.TooManyElements when a rank profile (Composition.rank_profile), or
    with grading_mod 1 an isomorphism, would list too many elements, and when a knot has more than max_classes classes,
    before any dimension is computed."""
    base_1, base_2 = _knot_base(pd_1, grading_mod), _knot_base(pd_2, grading_mod)
    if base_1.coeff_mod != base_2.coeff_mod:
        raise ValueError(f"The knots have LCH DGAs over different fields, F_{base_1.coeff_mod} and "
                         f"F_{base_2.coeff_mod}: call set_lch with the same coeff_mod on both")
    classes = []
    for pd, base in ((pd_1, base_1), (pd_2, base_2)):
        representatives = _class_representatives(pd, base)
        _check_class_count(len(representatives), max_classes)
        classes.append((base, representatives))
    return _compare_classes(*classes)
