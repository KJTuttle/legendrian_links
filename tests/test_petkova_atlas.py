"""Grids from the Petkova-Schwartz atlas of Legendrian knots of arc index 10.

I. Petkova and N. Schwartz, "A Legendrian knot atlas for knots of arc index 10", arXiv:2307.11212; data in
github.com/ipetkova/LegendrianAtlas, file layer1.csv (2,696 grids). Each entry below is copied from that file:
(knot type, grid ID, X permutation, O permutation, tb, r). The full file is not in this repository; set
PETKOVA_LAYER1_CSV to its path to check every row.

Reading the grids. The atlas numbers columns from 0 at the left and rows from 0 at the bottom (the authors' code moves
up a row when the row number increases), and follows Ozsvath-Szabo-Stipsicz: northeast and southwest corners become
cusps, the grid is turned 45 degrees clockwise and the crossings are switched. Our code turns northwest and southeast
corners into cusps with the vertical strand in front, so we read the listed grid with its columns in reverse order:
GridDiagram.from_xo(X[::-1], O[::-1], one_based=False, rows_from_bottom=True). The two fronts then differ by
(x, y, z) -> (-x, -y, z), a rotation about the z-axis that preserves the contact form dz - y dx and is isotopic to the
identity through contactomorphisms, so they give the same oriented Legendrian knot. Reading the rows from the top
instead gives the Legendrian mirror, with r of the opposite sign.
"""
import ast
import csv
import os
import unittest

from legendrian_links import PlatDiagram
from legendrian_links.grid_diagrams import GridDiagram, jones_polynomial_plat

# Chosen to cover every plat size (6 to 14 strands), every r (-4 to 4), the largest and smallest tb, the plat with the
# most crossings (77), a knot type with both chiralities (8a1, m8a1) and the type the atlas did not identify (17?).
ROWS = [
    ('8a6', 'G1041', [0, 9, 8, 1, 3, 5, 4, 7, 6, 2], [3, 2, 0, 4, 9, 1, 6, 5, 8, 7], -9, -2),
    ('8a3', 'G1024', [0, 9, 2, 1, 4, 3, 7, 8, 5, 6], [5, 1, 0, 3, 2, 8, 9, 6, 7, 4], -5, 0),
    ('m8a10', 'G1785', [0, 9, 8, 4, 5, 6, 3, 2, 1, 7], [5, 1, 0, 6, 7, 9, 8, 4, 3, 2], -8, -3),
    ('m8a1', 'G1849', [0, 1, 8, 9, 6, 7, 5, 4, 2, 3], [2, 9, 0, 7, 8, 4, 3, 6, 5, 1], -3, 0),
    ('8a2', 'G1019', [0, 9, 7, 6, 5, 3, 4, 2, 1, 8], [7, 6, 5, 4, 1, 8, 0, 9, 3, 2], -11, 2),
    ('8a2', 'G1014', [0, 2, 3, 9, 8, 7, 6, 5, 4, 1], [3, 4, 1, 2, 0, 9, 8, 7, 6, 5], -11, -4),
    ('m8a7', 'G1872', [0, 5, 4, 3, 2, 1, 7, 6, 8, 9], [8, 9, 6, 5, 4, 3, 2, 0, 1, 7], -8, -3),
    ('8a2', 'G1012', [0, 9, 7, 8, 6, 5, 3, 2, 4, 1], [2, 1, 0, 5, 4, 9, 7, 6, 8, 3], -11, -2),
    ('8a7', 'G1047', [0, 1, 5, 6, 7, 8, 9, 4, 3, 2], [3, 6, 7, 8, 9, 0, 2, 1, 5, 4], -2, -1),
    ('8a1', 'G1011', [0, 9, 2, 1, 4, 3, 7, 8, 5, 6], [8, 1, 0, 3, 2, 5, 4, 6, 7, 9], -7, 0),
    ('8a7', 'G1049', [0, 9, 8, 3, 4, 5, 6, 7, 1, 2], [8, 7, 1, 0, 2, 3, 4, 5, 6, 9], -2, 1),
    ('m8a7', 'G1877', [0, 1, 7, 6, 5, 2, 4, 3, 9, 8], [2, 6, 5, 4, 3, 9, 0, 8, 7, 1], -8, 3),
    ('8a2', 'G1021', [0, 7, 6, 5, 4, 3, 2, 8, 9, 1], [6, 5, 4, 3, 2, 1, 9, 0, 7, 8], -11, 4),
    ('m17?', 'G1779', [0, 1, 2, 3, 4, 5, 6, 7, 8, 9], [6, 7, 8, 9, 1, 0, 2, 3, 4, 5], 13, 0),
    ('17?', 'G889', [0, 9, 8, 7, 6, 5, 4, 3, 2, 1], [3, 4, 2, 1, 0, 9, 8, 7, 6, 5], -23, -2),
    ('m8a16', 'G1846', [0, 5, 9, 6, 8, 7, 3, 2, 4, 1], [6, 8, 7, 3, 4, 2, 1, 5, 0, 9], -8, 3),
    ('m8a1', 'G1848', [0, 8, 1, 9, 4, 2, 5, 3, 7, 6], [5, 2, 7, 3, 0, 6, 1, 8, 9, 4], -3, 0),
]


def read_grid(X, O):
    """The atlas's grid as our code reads it: columns in reverse order, rows from the bottom, numbered from 0."""
    return GridDiagram.from_xo(list(X)[::-1], list(O)[::-1], one_based=False, rows_from_bottom=True)


def jones(grid):
    n, crossings, _ = grid.to_plat()
    return jones_polynomial_plat(n, crossings)


def mirror(poly):
    return {-k: v for k, v in poly.items()}


class TestPetkovaSchwartzGrids(unittest.TestCase):
    def test_tb_and_r(self):
        for _knot, gid, X, O, tb, r in ROWS:
            with self.subTest(grid=gid):
                g = read_grid(X, O)
                self.assertEqual(len(g.components), 1)
                self.assertEqual((g.tb(), g.rot()), ([tb], [r]))

    def test_rows_from_the_top_give_the_mirror(self):
        """Reading rows from the top keeps tb but flips the sign of r, so it is the wrong reading."""
        for _knot, _gid, X, O, tb, r in ROWS:
            if r:
                g = GridDiagram.from_xo(X, O, one_based=False, rows_from_bottom=False)
                self.assertEqual((g.tb(), g.rot()), ([tb], [-r]))

    def test_plats_keep_tb_and_r(self):
        for _knot, gid, X, O, tb, r in ROWS:
            with self.subTest(grid=gid):
                pd = PlatDiagram.from_grid(X=list(X)[::-1], O=list(O)[::-1], one_based=False)
                self.assertEqual([(k['tb'], abs(k['rot'])) for k in pd.knots], [(tb, abs(r))])

    def test_jones_by_knot_type(self):
        """Grids of one type have the same Jones polynomial, and 8a1, m8a1 and 17?, m17? have mirror polynomials."""
        by_id = {gid: read_grid(X, O) for _, gid, X, O, _, _ in ROWS}
        self.assertEqual(jones(by_id['G1848']), jones(by_id['G1849']))
        self.assertEqual(jones(by_id['G1012']), jones(by_id['G1014']))
        self.assertEqual(mirror(jones(by_id['G1011'])), jones(by_id['G1848']))
        self.assertEqual(mirror(jones(by_id['G889'])), jones(by_id['G1779']))
        self.assertNotEqual(jones(by_id['G1011']), jones(by_id['G1848']))


@unittest.skipUnless(os.environ.get('PETKOVA_LAYER1_CSV'), 'set PETKOVA_LAYER1_CSV to the path of layer1.csv')
class TestPetkovaSchwartzFullAtlas(unittest.TestCase):
    def test_every_row(self):
        with open(os.environ['PETKOVA_LAYER1_CSV'], encoding='utf-8-sig') as f:
            rows = list(csv.DictReader(f))
        self.assertEqual(len(rows), 2696)
        polys = {}
        for row in rows:
            X, O = ast.literal_eval(row['X-Permutation']), ast.literal_eval(row['O-Permutation'])
            g = read_grid(X, O)
            self.assertEqual((g.tb(), g.rot()), ([int(row['tb'])], [int(row['r'])]), row['Grid ID'])
            p = jones(g)
            self.assertEqual(polys.setdefault(row['Knot Type'], p), p, row['Grid ID'])
        for knot, p in polys.items():
            if knot.startswith('m') and knot[1:] in polys:
                self.assertEqual(mirror(p), polys[knot[1:]], knot)


if __name__ == '__main__':
    unittest.main()
