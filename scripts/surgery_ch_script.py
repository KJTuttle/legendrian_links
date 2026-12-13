"""Bounds on the contact homology of the contact (-1)-surgery on a Legendrian link.

Prints the table from compute_surgery_ch and writes the full result as JSON. With --sh it computes symplectic
homology instead (compute_symplectic_homology), which also works with 1-handles (--handles). Examples:

    python scripts/surgery_ch_script.py --link m3_1 --degrees 0-4 --max-weight 10 --window 2
    python scripts/surgery_ch_script.py --n-strands 2 --degrees 0-7 --max-weight 8 --window 2
    python scripts/surgery_ch_script.py --sh --n-strands 2 --degrees 0-6 --max-weight 8 --window 4
    python scripts/surgery_ch_script.py --sh --n-strands 3 --handles 1 --degrees 0-6 --max-weight 8 --window 4

See the "Surgery contact homology" section of the README for what is computed and its limits.
"""
import argparse
import json
import sys
import time

import legendrian_links as ll
from legendrian_links.data import LINKS
from legendrian_links.surgery import compute_surgery_ch, compute_symplectic_homology, parse_degrees


def parse_args(argv=None):
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    source = parser.add_mutually_exclusive_group(required=True)
    source.add_argument('--link', help=f"a name from the data set, one of: {', '.join(sorted(LINKS))}")
    source.add_argument('--n-strands', type=int, help="number of strands of a plat (use with --crossings)")
    parser.add_argument('--crossings', default='', help="front crossings of the plat, comma separated, e.g. 1,1,1")
    parser.add_argument('--degrees', type=parse_degrees, default='0-4', help="degrees k to report, e.g. 0-4 or 1,3 (default 0-4)")
    parser.add_argument('--max-weight', type=int, default=10, help="action weight cap W (default 10)")
    parser.add_argument('--window', type=int, default=2,
                        help="h_k is the rank of H_k(F_W) -> H_k(F_{W+window}) (default 2; 0 means dim H_k(F_W))")
    parser.add_argument('--sh', action='store_true',
                        help="compute symplectic homology SH = LH^Ho instead of bounds on contact homology")
    parser.add_argument('--handles', default='',
                        help="strands through each 1-handle, comma separated, e.g. 2,2 (with --n-strands; needs --sh)")
    parser.add_argument('--json', dest='json_path',
                        help="where to write the JSON result (default surgery_ch_<name>.json, or surgery_sh_<name>.json)")
    return parser.parse_args(argv)


def main(argv=None):
    args = parse_args(argv)
    if args.link is not None:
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
                sys.exit("--handles needs --sh: contact homology with 1-handles is not implemented")
            data.update(num_one_handle=len(handles), num_strands_per_handle=handles)
            name += "_handles_" + '_'.join(map(str, handles))
    pd = ll.PlatDiagram(lazy_disks=False, lazy_lch=True, lazy_rsft=True, **data)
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


if __name__ == '__main__':
    main()
