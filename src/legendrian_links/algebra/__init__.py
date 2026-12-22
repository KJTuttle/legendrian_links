"""Linear algebra, chain complexes, spectral sequences and DGAs."""
from .complexes import (
    DEGREE_VAR,
    FILTRATION_VAR,
    PAGE_VAR,
    ChainComplex,
    DGBase,
    SpectralSequence,
    trim_repeated_pages,
)
from .dga import DGA
from .linear import Differential, LinearMap, Matrix

__all__ = [
    'DEGREE_VAR',
    'DGA',
    'FILTRATION_VAR',
    'PAGE_VAR',
    'ChainComplex',
    'DGBase',
    'Differential',
    'LinearMap',
    'Matrix',
    'SpectralSequence',
    'trim_repeated_pages',
]
