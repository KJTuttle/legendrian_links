"""LCH of a few Petkova-Schwartz atlas plats, one or two per crossing-number group, checked against the full atlas run.

The plats come from the Petkova-Schwartz atlas of Legendrian knots of arc index 10 (see test_petkova_atlas.py for how
the grids are read). For each, the expected values are the number of augmentations over Z/2 of the LCH DGA (t = -1)
graded mod m and the set of linearized homology Poincare polynomials (degree: dimension) over all of them, at m = 0 and
m = 2. They were computed on Dec 13, 2026 in the run over all 2,696 atlas diagrams, in which every Legendrian mirror,
reverse and mirror-reverse pair the atlas lists gave matching answers.
"""
import unittest

import pytest
import sympy

from legendrian_links import PlatDiagram, algebra

# (knot, atlas grid ID, strands, front crossings, {m: (augmentation count, linearized homology polynomials)})
ROWS = [
    # 8a1 (8 crossings)
    ('8a1', 'G1011', 6, [1, 2, 3, 4, 4, 2, 4, 3, 2, 0, 2, 2, 2, 2, 2, 1],
     {0: (4, [{-1: 3, 1: 4}]),
      2: (4, [{1: 7}])}),
    # m10n4 (10 crossings)
    ('m10n4', 'G1312', 6, [1, 2, 3, 4, 2, 4, 3, 3, 2, 4, 0, 2, 4, 3, 2, 2, 2, 1],
     {0: (288, [{-1: 1, 0: 6, 1: 2}, {0: 4, 1: 1}]),
      2: (288, [{0: 4, 1: 1}, {0: 6, 1: 3}])}),
    # 10n14 (10 crossings)
    ('10n14', 'G48', 6, [1, 3, 1, 2, 3, 2, 3, 4, 0, 2, 4, 4, 4, 3, 2, 1],
     {0: (2, [{-1: 3, 1: 4}]),
      2: (4, [{1: 7}])}),
    # 11n134 (11 crossings)
    ('11n134', 'G2359', 10, [3, 4, 1, 5, 7, 8, 6, 7, 2, 4, 3, 1, 7, 5, 0, 4, 8, 6, 3, 2, 0, 8, 7, 6, 5, 4, 4, 3, 2, 1],
     {0: (576, [{-1: 1, 0: 4, 1: 2}, {0: 2, 1: 1}]),
      2: (576, [{0: 2, 1: 1}, {0: 4, 1: 3}])}),
    # m11n110 (11 crossings)
    ('m11n110', 'G2534', 6, [3, 1, 2, 2, 2, 1, 3, 1, 0, 4, 2, 2, 1, 3, 2, 4, 3, 0, 2, 1],
     {0: (16, [{-1: 1, 1: 2}]),
      2: (16, [{1: 3}])}),
    # m12n280 (12 crossings)
    ('m12n280', 'G1549', 8, [3, 4, 5, 6, 4, 1, 2, 4, 6, 1, 4, 3, 5, 4, 6, 5, 2, 3, 1, 3, 0, 4, 2, 4, 3, 2, 1],
     {0: (128, [{-1: 1, 0: 2, 1: 2}, {-1: 2, 0: 4, 1: 3}]),
      2: (256, [{0: 2, 1: 3}, {0: 4, 1: 5}])}),
    # 12n356 (12 crossings)
    ('12n356', 'G2002', 6, [1, 3, 1, 2, 0, 3, 2, 1, 3, 1, 4, 2, 0, 2, 4, 3, 2, 1],
     {0: (4, [{-1: 2, 1: 3}]),
      2: (8, [{1: 5}])}),
    # m13n2533 (13 crossings)
    ('m13n2533', 'G2253', 6, [1, 1, 3, 4, 2, 3, 1, 3, 2, 4, 0, 2, 3, 1, 4, 3, 0, 4, 3, 2, 4, 3, 2, 1],
     {0: (32, [{-1: 2, 0: 2, 1: 3}, {-1: 3, 0: 4, 1: 4}]),
      2: (128, [{0: 2, 1: 5}, {0: 4, 1: 7}])}),
    # m13n3596 (13 crossings)
    ('m13n3596', 'G1681', 8, [3, 5, 6, 4, 5, 1, 2, 2, 5, 3, 4, 1, 4, 0, 3, 5, 4, 2, 6, 6, 5, 4, 3, 2, 1],
     {0: (80, [{0: 2, 1: 1}]),
      2: (160, [{0: 2, 1: 1}])}),
    # m14n21069 (14 to 17 crossings)
    ('m14n21069', 'G1720', 6, [1, 2, 3, 4, 2, 0, 4, 1, 3, 1, 2, 0, 3, 2, 1, 3, 4, 1, 2, 0, 4, 3, 2, 1],
     {0: (352, [{-1: 1, 0: 4, 1: 2}, {0: 2, 1: 1}]),
      2: (352, [{0: 2, 1: 1}, {0: 4, 1: 3}])}),
    # 16n245346 (14 to 17 crossings)
    ('16n245346', 'G885', 8, [1, 5, 3, 2, 4, 3, 3, 4, 2, 3, 5, 1, 6, 0, 3, 2, 4, 6, 5, 4, 3, 2, 1],
     {0: (16, [{-1: 1, 0: 2, 1: 2}]),
      2: (32, [{0: 2, 1: 3}])}),
]
SLOW = {'G1720', 'G2359'}


def graded_dga(n_strands, front_crossings, m):
    """The LCH DGA over Z/2 with t = -1, its gradings reduced mod m (m = 0 keeps the Z-grading)."""
    pd = PlatDiagram(n_strands=n_strands, front_crossings=front_crossings, lazy_disks=False)
    pd.set_lch(coeff_mod=2, lazy_augs=True, lazy_bilin=True)
    base = pd.lch_dga
    dga = algebra.DGA(gradings={g: (int(v) % m if m else int(v)) for g, v in base.gradings.items()},
                      differentials=base.differentials, coeff_mod=2, grading_mod=m,
                      coefficient_subs=base.coefficient_subs, coefficient_gradings=base.coefficient_gradings,
                      lazy_augs=True, lazy_bilin=True)
    dga.set_aug_data()
    dga.set_augmentations()
    return dga


def degrees(poly):
    """A Laurent polynomial in one variable as {degree: coefficient}."""
    expr = sympy.expand(sympy.sympify(poly))
    out = {}
    for term in sympy.Add.make_args(expr):
        if term == 0:
            continue
        coeff, rest = term.as_coeff_Mul()
        _, exp = rest.as_base_exp() if rest != 1 else (None, 0)
        out[int(exp)] = out.get(int(exp), 0) + int(coeff)
    return out


def canonical(polys):
    return sorted(tuple(sorted(p.items())) for p in polys)


class TestPetkovaSchwartzLCH(unittest.TestCase):
    def check(self, rows):
        for knot, grid_id, n_strands, front_crossings, expected in rows:
            for m, (n_augs, lins) in expected.items():
                with self.subTest(knot=knot, grid=grid_id, m=m):
                    dga = graded_dga(n_strands, front_crossings, m)
                    self.assertEqual(dga.n_augs, n_augs)
                    found = [degrees(dga.bilin_poincare_poly(a, a)) for a in dga.augmentations]
                    self.assertEqual(sorted(set(canonical(found))), canonical(lins))

    def test_quick_plats(self):
        self.check([r for r in ROWS if r[1] not in SLOW])

    @pytest.mark.slow
    def test_slower_plats(self):
        self.check([r for r in ROWS if r[1] in SLOW])


if __name__ == "__main__":
    unittest.main()
