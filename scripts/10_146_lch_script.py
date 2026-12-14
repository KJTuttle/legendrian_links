import sys

import legendrian_links as ll  # noqa: F401 (used by the commented-out setup below)
from legendrian_links import algebra, utils

LOG = utils.LOG
PK_NAME = '10_46_lch_double.pk'

# This sympy code is blowing up the recursion limit when doing polynomial substitutions
# https://github.com/sympy/sympy/blob/master/sympy/polys/densebasic.py#L452
sys.setrecursionlimit(10000)

# Twisted two-copy of 10_146_1
front = [1,0,0,5,9,13,7,8,6,7,9,10,8,9,9,10,8,9,5,6,4,5,7,8,6,7,11,12,10,11,13,14,12,13,3,4,2,3,1,2,0,1,9,10,8,9,11,12,10,11,5,6,4,5,3,4,2,3,3,4,2,3,7,8,6,7,11,12,10,11,1,2,0,1,5,6,4,5,9,10,8,9,13,14,12,13,1,2,0,1,3,4,2,3,5,6,4,5,13,14,12,13,11,12,10,11,5,6,4,5,7,8,6,7,1,5,9,13]

# The first run builds the DGA and pickles it (the commented-out lines below). Later runs load that pickle and go on
# with the augmentation search, which is the slow part.
# pd = ll.PlatDiagram(n_strands=16, front_crossings=front, n_copy=1, lazy_disks=False, lazy_lch=True, lazy_rsft=True)
# pd.set_lch(lazy_augs=True, lazy_bilin=True)
# dga = pd.lch_dga
# dga.pickle(PK_NAME)
# LOG.info("Pickling after set_aug_data")
dga = algebra.DGA.from_pickle(PK_NAME)
dga.set_augmentations()
LOG.info("Pickling after set_augmentations")
dga.pickle(PK_NAME)
dga.set_all_bilin()
