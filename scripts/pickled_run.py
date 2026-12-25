"""A long augmentation computation in steps, pickling the DGA after each one so that a run can be stopped and resumed.

    python scripts/pickled_run.py --link m3_1 --dga rsft --pickle m3_1.pk
    python scripts/pickled_run.py --preset 10_146_twisted_2copy --dga lch --pickle 10_146_lch_double.pk
    python scripts/pickled_run.py --pickle 10_146_lch_double.pk --resume --steps augs,bilin
    python scripts/pickled_run.py --pickle 10_46_double.pk --resume --steps decompress,bilin --fill-na 0 \
        --out 10_146_double_fillna_0.pk

The steps, in order: aug_data (the augmentation equations), augs (the augmentation search, decompressed unless
--compressed), decompress (expand compressed augmentations, with --fill-na to pick a subset when there are too many)
and bilin (all bilinearized Poincare polynomials). Without --resume the DGA is built first. Each step is followed by a
pickle to --out (default --pickle), which stores the augmentations compressed; load the result with
legendrian_links.DGA.from_pickle. With decompress=True that also expands the augmentations, but it drops the
polynomials of a run with --fill-na, since they are for only some of the augmentations.

This replaces the earlier 10_146_*.py and m3_1_script.py scripts; their pickles load with --resume.
"""
import argparse
import sys

import legendrian_links as ll
from legendrian_links import utils
from legendrian_links.data import LINKS

LOG = utils.LOG

PRESETS = {
    # Twisted two-copy of the Legendrian 10_146 (Ng's atlas 10_146_1), as a 16-strand plat.
    '10_146_twisted_2copy': (16, [
        1, 0, 0, 5, 9, 13, 7, 8, 6, 7, 9, 10, 8, 9, 9, 10, 8, 9, 5, 6, 4, 5, 7, 8, 6, 7, 11, 12, 10, 11, 13, 14, 12, 13,
        3, 4, 2, 3, 1, 2, 0, 1, 9, 10, 8, 9, 11, 12, 10, 11, 5, 6, 4, 5, 3, 4, 2, 3, 3, 4, 2, 3, 7, 8, 6, 7, 11, 12, 10,
        11, 1, 2, 0, 1, 5, 6, 4, 5, 9, 10, 8, 9, 13, 14, 12, 13, 1, 2, 0, 1, 3, 4, 2, 3, 5, 6, 4, 5, 13, 14, 12, 13,
        11, 12, 10, 11, 5, 6, 4, 5, 7, 8, 6, 7, 1, 5, 9, 13]),
}
STEPS = ('aug_data', 'augs', 'decompress', 'bilin')


def parse_args(argv=None):
    """The command-line arguments (see the module docstring)."""
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    source = parser.add_mutually_exclusive_group()
    source.add_argument('--link', help="a name from links.json")
    source.add_argument('--preset', choices=sorted(PRESETS), help="a plat kept in this script")
    source.add_argument('--n-strands', type=int, help="number of strands of a plat (use with --crossings)")
    parser.add_argument('--crossings', default='', help="front crossings of the plat, comma separated")
    parser.add_argument('--n-copy', type=int, default=1, help="n-copy of the plat (default 1)")
    parser.add_argument('--dga', choices=('lch', 'rsft'), default='lch', help="which DGA (default lch)")
    parser.add_argument('--pickle', required=True, help="pickle file: read with --resume, written after each step")
    parser.add_argument('--out', help="write the pickles here instead of --pickle")
    parser.add_argument('--resume', action='store_true', help="load --pickle instead of building the DGA")
    parser.add_argument('--steps', default='aug_data,augs,bilin',
                        help=f"comma separated, from {', '.join(STEPS)} (default aug_data,augs,bilin)")
    parser.add_argument('--compressed', action='store_true', help="augs: keep the augmentations compressed")
    parser.add_argument('--fill-na', type=int, help="decompress: set free variables to this value")
    parser.add_argument('--recursion-limit', type=int, default=10000,
                        help="sympy's substitutions recurse deeply on big DGAs (default 10000)")
    args = parser.parse_args(argv)
    args.steps = [s.strip() for s in args.steps.split(',') if s.strip()]
    bad = [s for s in args.steps if s not in STEPS]
    if bad:
        parser.error(f"unknown steps {bad}; choose from {', '.join(STEPS)}")
    if not args.resume and args.link is None and args.preset is None and args.n_strands is None:
        parser.error("give --link, --preset or --n-strands, or --resume")
    return args


def build_dga(args):
    """The LCH or RSFT DGA of the chosen link, with augmentations and bilinearized homology left for the steps."""
    if args.link is not None:
        n_strands, front = LINKS[args.link]['n_strands'], LINKS[args.link]['front_crossings']
    elif args.preset is not None:
        n_strands, front = PRESETS[args.preset]
    else:
        n_strands, front = args.n_strands, [int(x) for x in args.crossings.split(',') if x.strip()]
    pd = ll.PlatDiagram(n_strands=n_strands, front_crossings=front, n_copy=args.n_copy, lazy_disks=False,
                        lazy_lch=True, lazy_rsft=True)
    if args.dga == 'lch':
        pd.set_lch(lazy_augs=True, lazy_bilin=True)
        return pd.lch_dga
    pd.set_rsft(lazy_augs=True, lazy_bilin=True)
    return pd.rsft_dga


def main(argv=None):
    """Run the requested steps, pickling the DGA after each one."""
    args = parse_args(argv)
    sys.setrecursionlimit(args.recursion_limit)
    out = args.out or args.pickle
    if args.resume:
        # Expand the stored (compressed) augmentations only when bilin needs them and no earlier step sets them.
        first = next((s for s in args.steps if s in ('augs', 'decompress', 'bilin')), None)
        dga = ll.DGA.from_pickle(args.pickle, decompress=first == 'bilin')
    else:
        dga = build_dga(args)
        dga.pickle(out)
        LOG.info(f"Pickled the DGA to {out}")
    for step in args.steps:
        if step == 'aug_data':
            dga.set_aug_data()
        elif step == 'augs':
            dga.set_augmentations(decompress=not args.compressed)
        elif step == 'decompress':
            dga.decompress_augmentations(fill_na=args.fill_na)
        elif step == 'bilin':
            dga.set_all_bilin()
        dga.pickle(out)
        LOG.info(f"Pickled after {step} to {out}")
    return dga


if __name__ == '__main__':
    main()
