"""Augmentation numbers of transverse links in the standard contact R^3, given by braids.

Braids are those of transverse.py. The components of the closure are numbered from 0 by their first strands at the left
edge (Braid.strand_components), and everything with one entry for each component is in this order.

The augmentation number of a transverse link has one nonzero l_c and one nonzero m_c in F_p for each component c. It is
the number of ring maps to F_p from the hat version of the degree 0 transverse homology of the link with lambda_c = -l_c
and mu_c = 1 / m_c in the variables of EENS. For a knot, l and m are then lambda and mu in the convention of Ng (Ng,
Section 3.4; Survey, p. 35), and the number is that of transverse.augmentation_number. So this is Ng's convention for a
knot, used for each component of a link.

The number is an invariant of the transverse link with numbered components (EENS, Theorem 1.1; Survey, p. 34). So two
transverse links are different if no numbering of the components of the second one gives it the self-linking numbers,
linking numbers and augmentation numbers of the first one, all with the same numbering and for all primes at once.
Different numbers under one numbering prove nothing if another one fits, and equal numbers prove nothing.

algebra/transverse_link_homology.py has the relations, the count and the sources EENS, Survey and Ng.
"""
from __future__ import annotations

from collections.abc import Iterable, Sequence
from itertools import product

from .algebra.transverse_link_homology import TransverseLinkHomology
from .transverse import MAX_STEPS, Braid, _check_braid, _check_nonzero, _check_prime, _check_steps

Values = tuple[int, ...]    # one value for each component


# ---- augmentation numbers ----

def _check_values(name: str, values: Sequence[int], p: int, n_components: int) -> None:
    """Raise TypeError or ValueError unless there is one integer that is not 0 mod p for each component."""
    if not isinstance(values, Sequence):
        raise TypeError(f"{name} must be a sequence with an integer for each component, not {values!r}")
    if len(values) != n_components:
        raise ValueError(f"{name} must have one value for each of the {n_components} components, not {len(values)}")
    for c, value in enumerate(values):
        _check_nonzero(f"{name}[{c}]", value, p)


def _number(homology: TransverseLinkHomology, lams: Sequence[int], mus: Sequence[int]) -> int:
    """The number at l_c = lams[c] and m_c = mus[c], which are not 0 mod p (module docstring). Raises
    StepLimitError."""
    p = homology.p
    return homology.number([-lam % p for lam in lams], [pow(mu, -1, p) for mu in mus])


def _places(p: int, n_components: int) -> Iterable[tuple[Values, Values]]:
    """All (lams, mus) with entries from 1 to p - 1, in order."""
    values = list(product(range(1, p), repeat=n_components))
    return product(values, values)


def link_augmentation_number(braid: Braid, p: int, lams: Sequence[int], mus: Sequence[int],
                             max_steps: int = MAX_STEPS) -> int:
    """The augmentation number over F_p of the closure of a braid, which can be a link (module docstring).

    :param lams: one integer for each component, in the order of Braid.strand_components, that is not 0 mod p. The same
        for mus
    :param max_steps: the most steps that may be used, which are products of terms of polynomials and not seconds. The
        search for a good rotation of the word has as many again for itself

    Raises StepLimitError (algebra/transverse_homology.py) if the number is not found within max_steps, TypeError for
    anything but a Braid, integers and sequences of integers, and ValueError if p is not prime, if a value is 0 mod p or
    if there is not one value for each component.

    >>> hopf = Braid(2, (1, 1))
    >>> link_augmentation_number(hopf, 3, (2, 2), (1, 1)), link_augmentation_number(hopf, 3, (1, 2), (1, 2))
    (5, 2)
    """
    _check_braid(braid)
    _check_prime(p)
    _check_steps(max_steps)
    for name, values in (('lams', lams), ('mus', mus)):
        _check_values(name, values, p, braid.n_components)
    return _number(TransverseLinkHomology(braid.n_strands, braid.word, p, max_steps), lams, mus)


def link_augmentation_numbers(braid: Braid, p: int, max_steps: int = MAX_STEPS) -> dict[tuple[Values, Values], int]:
    """The augmentation numbers {(lams, mus): number} over F_p for all values from 1 to p - 1, in order, with the zeros.

    For r components there are (p - 1)^(2 r) of them: over F_3 these are 16 for two components and 64 for three. Every
    number has max_steps to itself, so there is an answer exactly if link_augmentation_number has one for each of them.
    Raises what link_augmentation_number raises.

    >>> numbers = link_augmentation_numbers(Braid(2, (1, 1)), 3)    # the Hopf link
    >>> {place: number for place, number in numbers.items() if number}
    {((1, 1), (2, 2)): 2, ((1, 2), (1, 2)): 2, ((2, 1), (2, 1)): 2, ((2, 2), (1, 1)): 5}
    """
    _check_braid(braid)
    _check_prime(p)
    _check_steps(max_steps)
    homology = TransverseLinkHomology(braid.n_strands, braid.word, p, max_steps)
    return {(lams, mus): _number(homology, lams, mus) for lams, mus in _places(p, braid.n_components)}
