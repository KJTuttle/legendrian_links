"""Contact homology of the 4-manifold obtained by Legendrian surgery on a link in S^3, after Bourgeois, Ekholm and
Eliashberg (arXiv:0911.0026, Theorem 5.2).

CH(X) is the homology of CH(B^4) + LH^cyc(L) with the differential [[d, 0], [delta, d_cyc]]. This subpackage computes
the homology of the cyclic complex LH^cyc in a range of degrees, truncated by action weight, and bounds CH(X) where the
connecting map delta is not computed. compute_symplectic_homology computes SH(X) = HH(A) (Corollary 5.7) from the
Hochschild complex (hochschild.py), also for links through 1-handles.

>>> from legendrian_links import PlatDiagram
>>> from legendrian_links.surgery import compute_surgery_ch
>>> result = compute_surgery_ch(PlatDiagram(n_strands=2, front_crossings=[]), degrees=range(0, 8), max_weight=8)
>>> result.ch_bounds[3]
(2, 2)
"""
from .assemble import (
    GrowthFit,
    SurgeryResult,
    SymplecticResult,
    ch_b4_rank,
    compute_surgery_ch,
    compute_symplectic_homology,
    fit_growth,
    growth_profile,
    parse_degrees,
)
from .cancel import (
    AcyclicityCertificate,
    CancellationResult,
    CancelledPair,
    acyclicity_certificate,
    cancel,
    carry_weights,
    check_certificate,
    lift_certificate,
    remove_components,
)
from .cyclic_complex import CyclicComplex
from .hochschild import HochschildComplex
from .laurent import HandleLetter, LaurentDGA, LaurentHochschildComplex, UnitPair, cancel_units, loop_classes
from .necklace import necklace_series, necklace_series_weighted
from .one_relator import (
    OneRelatorShape,
    contractible_class_cycle,
    marked_chord_sum,
    one_relator_prediction,
    one_relator_shape,
)
from .quiver_dga import Generator, InvalidDGA, QuiverDGA
from .rotation_complex import RotationComplex
from .weights import NotActionDecreasing, action_weights

__all__ = [
    'AcyclicityCertificate',
    'CancellationResult',
    'CancelledPair',
    'CyclicComplex',
    'Generator',
    'GrowthFit',
    'HandleLetter',
    'HochschildComplex',
    'InvalidDGA',
    'LaurentDGA',
    'LaurentHochschildComplex',
    'NotActionDecreasing',
    'OneRelatorShape',
    'QuiverDGA',
    'RotationComplex',
    'SurgeryResult',
    'SymplecticResult',
    'UnitPair',
    'action_weights',
    'acyclicity_certificate',
    'cancel',
    'cancel_units',
    'carry_weights',
    'ch_b4_rank',
    'check_certificate',
    'compute_surgery_ch',
    'compute_symplectic_homology',
    'contractible_class_cycle',
    'fit_growth',
    'growth_profile',
    'lift_certificate',
    'loop_classes',
    'marked_chord_sum',
    'necklace_series',
    'necklace_series_weighted',
    'one_relator_prediction',
    'one_relator_shape',
    'parse_degrees',
    'remove_components',
]
