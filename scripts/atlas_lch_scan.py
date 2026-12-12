"""Linearized polynomials of atlas links over a range of relative gradings of their two components.

    python scripts/atlas_lch_scan.py L6a1_1 L6a1_2 --shifts -4 4

Names are those of data/atlas_two_component_links.json. For each shift s the blue (second) component's Maslov
potential is moved by s (see legendrian_links.atlas.lin_polys_by_mixed_shift), and the script prints the number of
graded augmentations over Z/2 and the linearized polynomials. The offset s = 0 is the plat code's own choice, which
depends on the diagram, so two diagrams are compared up to a translation of s."""
import argparse
import logging
import time

from legendrian_links import atlas

logging.disable(logging.INFO)

parser = argparse.ArgumentParser()
parser.add_argument('names', nargs='+')
parser.add_argument('--shifts', nargs=2, type=int, default=[-4, 4])
args = parser.parse_args()

for name in args.names:
    start = time.time()
    pd = atlas.plat(name)
    pd.set_lch(lazy_augs=True, lazy_bilin=True, coeff_mod=2)
    blue = [k for k, c in atlas.grid_component_of_knot(name, pd).items() if c == 1][0]
    e = atlas.ATLAS_LINKS[name]
    print(f"{name}: tb {e['tb']}, rot {e['rot']}, plat {e['n_strands']} strands, {len(e['front_crossings'])} crossings")
    profile = atlas.lin_polys_by_mixed_shift(pd, blue, range(args.shifts[0], args.shifts[1] + 1))
    for s, (n_augs, polys) in profile.items():
        print(f"  s = {s:+d}: {n_augs} augmentations, linearized polynomials {', '.join(polys) or '-'}")
    print(f"  ({time.time() - start:.0f} s)", flush=True)
