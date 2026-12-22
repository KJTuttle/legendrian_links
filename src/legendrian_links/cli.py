"""Command-line tools, installed with the package:

    legendrian-surgery --link m3_1 --degrees 0-4 --max-weight 10 --window 2
    legendrian-surgery --sh --n-strands 3 --strands-per-handle 1 --degrees 0-6 --max-weight 8
    legendrian-atlas-scan L6a1_1 L6a1_2 --shifts -4 4

or, without installing the commands, ``python -m legendrian_links.cli surgery ...`` and
``python -m legendrian_links.cli atlas-scan ...``. ``--help`` lists the options of each.
"""
from __future__ import annotations

import argparse
import json
import logging
import sys
import time
from typing import TYPE_CHECKING

if TYPE_CHECKING:
    from legendrian_links.surgery.assemble import SurgeryResult, SymplecticResult

SURGERY_DESCRIPTION = """Bounds on the contact homology of the contact (-1)-surgery on a Legendrian link.

Prints the table from compute_surgery_ch and writes the full result as JSON. With --sh it computes symplectic
homology instead (compute_symplectic_homology), which also works with 1-handles (--strands-per-handle). See the
"Surgery contact homology" section of the README for what is computed and its limits."""

ATLAS_SCAN_DESCRIPTION = """Linearized polynomials of atlas links over a range of relative gradings of their two
components.

Names are those of data/atlas_two_component_links.json. For each shift s the blue (second) component's Maslov
potential is moved by s (see legendrian_links.atlas.lin_polys_by_mixed_shift), and the command prints the number of
graded augmentations over Z/2 and the linearized polynomials. The offset s = 0 is the plat code's own choice, which
depends on the diagram, so two diagrams are compared up to a translation of s."""


def parse_surgery_args(argv: list[str] | None = None) -> argparse.Namespace:
    """The options of legendrian-surgery."""
    from .data import LINKS
    from .surgery import parse_degrees
    parser = argparse.ArgumentParser(prog='legendrian-surgery', description=SURGERY_DESCRIPTION,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    source = parser.add_mutually_exclusive_group(required=True)
    source.add_argument('--link', help=f"a name from the data set, one of: {', '.join(sorted(LINKS))}")
    source.add_argument('--n-strands', type=int, help="number of strands of a plat (use with --crossings)")
    parser.add_argument('--crossings', default='', help="front crossings of the plat, comma separated, e.g. 1,1,1")
    parser.add_argument('--degrees', type=parse_degrees, default='0-4',
                        help="degrees k to report, e.g. 0-4 or 1,3 (default 0-4)")
    parser.add_argument('--max-weight', type=int, default=10, help="action weight cap W (default 10)")
    parser.add_argument('--window', type=int, default=2,
                        help="h_k is the rank of H_k(F_W) -> H_k(F_{W+window}) (default 2; 0 means dim H_k(F_W))")
    parser.add_argument('--sh', action='store_true',
                        help="compute symplectic homology SH = LH^Ho instead of bounds on contact homology")
    parser.add_argument('--strands-per-handle', '--handles', dest='handles', default='',
                        help="strands through each 1-handle, comma separated, e.g. 2,2 (with --n-strands; needs --sh), "
                             "as num_strands_per_handle in Python and URLs; --handles is the old name")
    parser.add_argument('--json', dest='json_path',
                        help="where to write the JSON result (default surgery_ch_<name>.json, or with --sh "
                             "surgery_sh_<name>.json)")
    return parser.parse_args(argv)


def run_surgery(argv: list[str] | None = None) -> SymplecticResult | SurgeryResult:
    """Run legendrian-surgery with these arguments (default sys.argv[1:]) and return the result."""
    from . import PlatDiagram
    from .data import LINKS
    from .surgery import compute_surgery_ch, compute_symplectic_homology
    args = parse_surgery_args(argv)
    if args.link is not None:
        if args.handles.strip():
            sys.exit("--strands-per-handle needs --n-strands: the links of --link have no 1-handles")
        if args.link not in LINKS:
            sys.exit(f"Unknown link {args.link!r}. Known links: {', '.join(sorted(LINKS))}")
        data = {key: value for key, value in LINKS[args.link].items() if key != 'comment'}
        name = args.link
    else:
        crossings = [int(x) for x in args.crossings.split(',') if x.strip()]
        data = {'n_strands': args.n_strands, 'front_crossings': crossings}
        name = f"plat_{args.n_strands}_" + ('_'.join(str(x) for x in crossings) or 'none')
        handles = [int(x) for x in args.handles.split(',') if x.strip()]
        if handles:
            if not args.sh:
                sys.exit("--strands-per-handle needs --sh: contact homology with 1-handles is not implemented")
            data.update(num_one_handle=len(handles), num_strands_per_handle=handles)
            name += "_handles_" + '_'.join(map(str, handles))
    pd = PlatDiagram(lazy_disks=False, lazy_lch=True, lazy_rsft=True, **data)
    start = time.time()
    compute = compute_symplectic_homology if args.sh else compute_surgery_ch
    result = compute(pd, degrees=args.degrees, max_weight=args.max_weight, window=args.window)
    elapsed = time.time() - start
    print(f"{name}: n_strands={data['n_strands']}, front_crossings={data['front_crossings']}"
          + (f", strands per handle={data['num_strands_per_handle']}" if 'num_strands_per_handle' in data else ''))
    print(result.table())
    print(f"Computed in {elapsed:.1f} s")
    json_path = args.json_path or f"surgery_{'sh' if args.sh else 'ch'}_{name}.json"
    output = {'link': name, 'plat': data, 'seconds': round(elapsed, 2), **result.to_dict()}
    with open(json_path, 'w') as f:
        json.dump(output, f, indent=2, default=str)
    print(f"Wrote {json_path}")
    return result


def surgery(argv: list[str] | None = None) -> None:
    """The legendrian-surgery command (returns nothing, since the console script exits with the return value)."""
    run_surgery(argv)


def run_atlas_scan(argv: list[str] | None = None) -> dict[str, dict[int, tuple[int | None, list[str]]]]:
    """Run legendrian-atlas-scan with these arguments; return {name: {shift: (augmentation count, polynomials)}}."""
    from . import atlas
    parser = argparse.ArgumentParser(prog='legendrian-atlas-scan', description=ATLAS_SCAN_DESCRIPTION,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument('names', nargs='+', help="atlas link names, e.g. L6a1_1")
    parser.add_argument('--shifts', nargs=2, type=int, default=[-4, 4], metavar=('LOW', 'HIGH'),
                        help="range of shifts s, inclusive (default -4 4)")
    args = parser.parse_args(argv)
    unknown = [name for name in args.names if name not in atlas.ATLAS_LINKS]
    if unknown:
        sys.exit(f"Unknown atlas link(s): {', '.join(unknown)}")
    logging.disable(logging.INFO)
    profiles = {}
    for name in args.names:
        start = time.time()
        pd = atlas.plat(name)
        pd.set_lch(lazy_augs=True, lazy_bilin=True, coeff_mod=2)
        blue = next(k for k, c in atlas.grid_component_of_knot(name, pd).items() if c == 1)
        e = atlas.ATLAS_LINKS[name]
        print(f"{name}: tb {e['tb']}, rot {e['rot']}, plat {e['n_strands']} strands, "
              f"{len(e['front_crossings'])} crossings")
        profile = atlas.lin_polys_by_mixed_shift(pd, blue, range(args.shifts[0], args.shifts[1] + 1))
        for s, (n_augs, polys) in profile.items():
            print(f"  s = {s:+d}: {n_augs} augmentations, linearized polynomials {', '.join(polys) or '-'}")
        print(f"  ({time.time() - start:.0f} s)", flush=True)
        profiles[name] = profile
    return profiles


def atlas_scan(argv: list[str] | None = None) -> None:
    """The legendrian-atlas-scan command."""
    run_atlas_scan(argv)


COMMANDS = {'surgery': surgery, 'atlas-scan': atlas_scan}


def main(argv: list[str] | None = None) -> None:
    """``python -m legendrian_links.cli COMMAND ...``, with COMMAND one of surgery or atlas-scan."""
    argv = sys.argv[1:] if argv is None else list(argv)
    if not argv or argv[0] not in COMMANDS:
        sys.exit(f"usage: python -m legendrian_links.cli {{{','.join(COMMANDS)}}} ...")
    COMMANDS[argv[0]](argv[1:])


if __name__ == '__main__':
    main()
