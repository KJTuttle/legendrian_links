"""Two-component Legendrian links from the Chongchitmate-Ng atlas, as plats.

The atlas of two-component Legendrian links of W. Chongchitmate and L. Ng (its link table is posted with their
Legendrian knot atlas at https://sites.math.duke.edu/~ng/atlas/) draws each Legendrian link as a grid diagram, the
red (thicker) component first. data/atlas_two_component_links.json keeps the grids transcribed from it, with what
the atlas prints next to each (atlas_tb), the plat that grid_diagrams.GridDiagram.to_plat makes of each grid and the
invariants read off the grid. tests/test_atlas_links.py checks them, and docs/atlas_links.md says what was found.

Rotation numbers and linking numbers orient each component along the order of its grid vertices. The atlas links
are unoriented, so their signs are a choice.
"""
from __future__ import annotations

import json
import os
from collections.abc import Iterable
from typing import Any

import sympy

from . import algebra
from .grid_diagrams import GridDiagram, trace_plat
from .plat_diagram import PlatDiagram

with open(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'data', 'atlas_two_component_links.json')) as f:
    ATLAS_LINKS = {e['name']: e for e in json.load(f)}


def grid(name: str) -> GridDiagram:
    """The GridDiagram of an atlas link, from its grid in the atlas data."""
    return GridDiagram(ATLAS_LINKS[name]['grid'])


def plat(name: str, **kwargs: Any) -> PlatDiagram:
    """The PlatDiagram of an atlas link, with lazy_lch and lazy_rsft unless kwargs say otherwise."""
    e = ATLAS_LINKS[name]
    kwargs = {'lazy_disks': False, 'lazy_lch': True, 'lazy_rsft': True, **kwargs}
    return PlatDiagram(n_strands=e['n_strands'], front_crossings=e['front_crossings'], **kwargs)


def grid_component_of_knot(name: str, pd: PlatDiagram | None = None) -> dict[int, int]:
    """{knot label of the PlatDiagram: index of the grid component}. The plat code numbers components in the order
    of their first left cusp pair, which need not be the atlas order (red first)."""
    e = ATLAS_LINKS[name]
    comp_of_pair, _ = trace_plat(e['n_strands'], e['front_crossings'])
    out: dict[int, int] = {}
    for k, c in enumerate(comp_of_pair):
        out.setdefault(c, e['cusp_pair_components'][k])
    if pd is not None:
        # trace_plat numbers components the same way as PlatDiagram: in order of the first unlabeled cusp pair
        for knot_label, knot in enumerate(pd.knots):
            pairs = {ls.y_right // 2 for ls in knot['line_segments'] if ls.x_left == 0}
            if {comp_of_pair[p] for p in pairs} != {knot_label}:
                raise RuntimeError('trace_plat and PlatDiagram number the components differently')
    return out


def lin_polys_by_mixed_shift(
    pd: PlatDiagram, knot_label: int, shifts: Iterable[int], coeff_mod: int | None = None
) -> dict[int, tuple[int | None, list[str]]]:
    """Linearized polynomials of a link's LCH DGA (over Z/coeff_mod at t = -1) for several relative gradings.

    coeff_mod is the prime of pd.lch_dga, and may be left out. For a DGA over Z it is any prime, 2 by default.

    The degree of a chord between two components depends on how their Maslov potentials are offset, which is a
    choice (the plat code fixes one). Shifting the potential of component knot_label by s adds s to the degree of
    every chord whose upper end is on it and subtracts s for every chord whose lower end is on it. The differential
    does not change, but which maps are graded augmentations does.

    Returns {s: (number of augmentations, sorted list of linearized polynomials as strings)}. pd must have had
    set_lch called (lazy_augs=True is enough). ValueError for a coeff_mod other than the DGA's prime, and for an odd
    shift over an odd prime: the disk signs are read from the orientations and the Leibniz signs from the gradings, and
    an odd shift makes the two disagree."""
    dga = pd.lch_dga
    if dga is None:
        raise ValueError("Build the LCH DGA (set_lch) first")
    if coeff_mod is None:
        coeff_mod = dga.coeff_mod or 2
    if dga.coeff_mod not in (0, coeff_mod):
        raise ValueError(f"The LCH DGA is over Z/{dga.coeff_mod}, so it cannot give polynomials over Z/{coeff_mod}; "
                         f"build it with set_lch(coeff_mod={coeff_mod}) or set_lch(coeff_mod=0, lazy_augs=True, "
                         "lazy_bilin=True)")
    shifts = list(shifts)
    if coeff_mod != 2 and any(s % 2 for s in shifts):
        raise ValueError(f"The shifts must be even over Z/{coeff_mod}: an odd one makes the signs of the gradings "
                         "disagree with those of the disks")
    out = {}
    for s in shifts:
        gradings = {}
        for g in pd.lch_generators:
            top = g.chord.top_line_segment.knot_label == knot_label
            bottom = g.chord.bottom_line_segment.knot_label == knot_label
            gradings[g.symbol] = int(g.grading) + s * (int(top) - int(bottom))
        shifted = algebra.DGA(gradings=gradings, differentials=dga.differentials, coeff_mod=coeff_mod,
                              grading_mod=0, coefficient_subs=dga.coefficient_subs,
                              coefficient_gradings=dga.coefficient_gradings, lazy_bilin=True)
        # Only the linearized polynomials (one per augmentation), not all n^2 bilinearized ones.
        polys = set()
        for aug in shifted.augmentations or []:
            polys.add(str(sympy.sympify(shifted.bilin_poincare_poly(aug, aug))))
        out[s] = (shifted.n_augs, sorted(polys))
    return out


def same_up_to_translation(
    profile_1: dict[int, tuple[int, list[str]]], profile_2: dict[int, tuple[int, list[str]]]
) -> list[int]:
    """The shifts d with profile_1[s] and profile_2[s + d] having the same linearized polynomials for every s where
    both are defined (and at least three such s). Augmentation counts are not compared: they are not invariant."""
    out = []
    for d in range(min(profile_2) - max(profile_1), max(profile_2) - min(profile_1) + 1):
        common = [s for s in profile_1 if s + d in profile_2]
        if len(common) >= 3 and all(profile_1[s][1] == profile_2[s + d][1] for s in common):
            out.append(d)
    return out
