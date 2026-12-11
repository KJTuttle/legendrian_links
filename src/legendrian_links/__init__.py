"""Legendrian contact homology and RSFT DGAs of Legendrian links, computed from plat diagrams.

>>> import legendrian_links as ll
>>> pd = ll.PlatDiagram(n_strands=4, front_crossings=[1, 1, 1])
"""
from .plat_diagram import PlatDiagram
from .algebra import DGA

__all__ = ['PlatDiagram', 'DGA']
