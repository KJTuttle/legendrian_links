"""Legendrian contact homology and RSFT DGAs of Legendrian links, computed from plat diagrams.

>>> import legendrian_links as ll
>>> pd = ll.PlatDiagram(n_strands=4, front_crossings=[1, 1, 1])
"""
from .algebra import DGA
from .plat_diagram import PlatDiagram

__all__ = ['PlatDiagram', 'DGA']
