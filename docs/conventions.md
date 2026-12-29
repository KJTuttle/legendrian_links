# Conventions

[Documentation](README.md) · See also: [Describing a link](describing_links.md) · [How it works](code_explanation/reference.md#13-conventions-in-one-place)

## Indices and coordinates

- **Indices** of components, strands, handles and `t_j` start at 0, in the code and on the web page, including the handle numbers in the drawing's boxes. The cited papers count from 1.
- **x** names both a column and a vertical line. Column x is the strip between the lines x and x + 1, numbered from 0 at the left, as along the bottom of the drawing. Its chord, if any, is labeled `{x}`. The left edge is the line x = 0, and a column-0 segment ends on the line x = 1.
- **y** is a strand's position at the left edge: 0 at the top, increasing downwards, so `i < j` means strand `i` is above strand `j`.

## Where the chords come from

The chords are the crossings of the Lagrangian resolution (Ng, *Computable Legendrian invariants*, Topology 42 (2003), section 2). It has more crossings than the front:

- one for each front crossing;
- a half twist of n(n − 1)/2 crossings for each 1-handle with n strands;
- one for each right cusp.

<img src="figures/unknot_resolution.svg" width="70%" alt="The standard unknot: its front, a closed curve with a left cusp and a right cusp, and its resolved diagram, a figure eight in columns x = 0 to 2 whose single crossing, chord {1}, comes from the right cusp; the base point t0 and orientation arrows are on the left loop">

The columns come in that order. Column 0 holds the left cusps and has no crossings. So the trefoil has 3 + 2 = 5 chords, the polyfillable link 7 + 3 = 10, and the [1-handle example](one_handles.md#drawing-conventions) 3 + 1 + 1 = 5.

## Maslov potentials

A **Maslov potential** gives each strand of the front, between its cusps, an integer, so that at every cusp the upper strand has the value of the lower one plus 1. The degree of a crossing is the potential of the strand that comes in at the top left minus that of the strand that comes in at the bottom left. A chord from a right cusp has degree 1. If the rotation number of a component is not 0, its potential jumps at the base point (see [t variables](#t-variables)).

The potential of each component is fixed only up to a constant. So the degree of a chord between two components depends on a choice, and for links the results that use degrees do too. That is why some functions have an argument `maslov_shifts`.

**The code's choice.** Each component's potential is even on strands oriented left to right and odd on the others. Crossing signs come from orientations and Leibniz signs from gradings, so $d^2 = 0$ over the integers needs this normalization.

<img src="figures/trefoil_potentials.svg" width="80%" alt="The trefoil's resolved diagram with the Maslov potential written on every strand segment in columns x = 0 to 6: 0 and −2 on the segments oriented left to right, −1 on the others, changing by 1 at each cusp. Under each crossing is its grading: |{1}| = |{2}| = |{3}| = 0 and |{4}| = |{5}| = 1. At {4} the potentials 0 and −1 of its two strands are ringed, giving |{4}| = 0 − (−1) = 1">

## Signs

Orientation signs follow Figure 4 of [Etnyre and Ng's survey](https://arxiv.org/abs/1811.10966) (section 3.1). The figure shades the two quadrants on the left of the under-strand at a positive crossing and none at a negative one. A crossing is positive when its strands point the same way, which after the normalization above means even degree.

<img src="figures/orientation_signs.svg" width="90%" alt="Three crossings, each with its four quadrants labeled by corner name and orientation sign. Both strands pointing right (even degree): the quadrants 'r' and 'd' have sign −1, 'l' and 'u' have +1. Both strands pointing left (even degree): 'l' and 'u' have −1, 'r' and 'd' have +1. Strands in opposite directions (odd degree): every quadrant has +1. In each case the −1 quadrants are the two on the left of the under-strand, which goes up from left to right">

*A disk's sign over $`\mathbb{Z}`$ is the product of the orientation signs at its corners. Only crossings of even degree have quadrants with sign −1: the two on the left of the under-strand.*

## t variables

The LCH DGA is defined over $\mathbb{Z}[t_0^{\pm 1}, \dots, t_{s-1}^{\pm 1}]$, with one variable `t_j` for each component `j`. The `t_j` commute with everything, as in [Ekholm and Ng](https://arxiv.org/abs/1307.8436) (section 2.4.A).

- **Base points.** Each component has one, on its topmost segment in column 0, at x = 1. For a component through a 1-handle this is the segment leaving the handle's left box, and the base point is outside the box. Column 0 has no crossings, so any point on that segment gives the same powers of t. The web page draws the base point as a dot labeled `t_j`, with an orientation arrow on its segment; the page's "Knots with classical invariants" table lists each `|t_j|`.
- **Powers of t.** A disk gets `t_j^n`, where `n` counts the passes of its counterclockwise boundary through the base point of component `j`: `+1` along the orientation, `-1` against. This is Etnyre and Ng's convention (survey, section 3.1); for their standard unknot we get their `d(a) = 1 + t^-1` exactly.
- **Grading.** `|t_j| = -2 rot` (`PlatDiagram.t_gradings`). This is how far the Maslov potential is off after one trip around the component, so it is defined with 1-handles too (see [Rotation numbers with 1-handles](one_handles.md#rotation-numbers-with-1-handles)). The potential jumps by that amount at the base point, which makes the differential homogeneous over $\mathbb{Z}$ even when `rot != 0`.
- **Moving the base point** replaces some generators `a` with `t^(+-1) a`.

<img src="figures/t_power_disk.svg" width="100%" alt="Two disks of the trefoil with their counterclockwise boundaries drawn as arrows. Left, disk 0, from the positive corner {4} to the negative corner {3}: its boundary runs along the top segment of column 0 from right to left, through the base point t0 at x = 1, against the component's orientation, which runs left to right there. So the disk gets the factor t0^-1 and gives the term {3}/t0 of d{4}. Right, disk 3, from {5} to {3}: it meets column 0 only on the lower loop, which has no base point, so it gives the term −{3} of d{5} with no t0">

*Disk 0 passes the base point against the orientation, so its term in d{4} carries 1/t0. Disk 3 does not pass it.*

### Values of t used for augmentations

Augmentations, bilinearized homology and cylinders are computed at `t_j = -1`. (Older results used `t_j = 1`; see [Changes that affect old results](changes.md).) The `DGA` argument `coefficient_subs` sets these values.

- **Knots:** this misses nothing, since a $\mathbb{Z}$-graded augmentation of a knot to a field sends `t` to `-1` ([Leverson](https://arxiv.org/abs/1403.4982), Theorem 1.1). At `t = 1` most knots have no augmentations mod an odd prime: the trefoil has none to $\mathbb{Z}/3$, against 10 at `t = -1`.
- **Links:** an augmentation may send each `t_j` to any nonzero value ([Henry and Rutherford](https://arxiv.org/abs/1308.4662), Definition 3.1), but by default only `t_j = -1` for all `j` is used. To try the others:
  - `pd.set_lch(t_values='all')` builds one DGA per choice of units, in `pd.lch_dgas_by_t`, with counts in `pd.lch_n_augs_by_t`; `pd.lch_dga` stays the one at `t_j = -1`.
  - `t_values` also takes one choice, such as `(1, 1)`.
  - Units are written between `-p/2` and `p/2`.
  - Bilinearized homology is only computed between augmentations with the same `t` values.

Example: the 2-component `polyfillable` link.

| Coefficients | `(t_0, t_1)` | Augmentations |
|---|---|---|
| $\mathbb{Z}/3$ | `(-1, -1)` | 36 |
| $\mathbb{Z}/3$ | `(1, 1)` | 6 |
| $\mathbb{Z}/5$ | `(-1, -1)` | 150 |
| $\mathbb{Z}/5$ | `(1, 1)`, `(2, -2)`, `(-2, 2)` | 20 each |

Leverson's paper on links (*Augmentations and rulings of Legendrian links in #^k(S^1×S^2)*, Pacific J. Math. 288 (2017), Theorem 1.1) explains this. Take a link with base points `t_1, ..., t_s`, numbered from 1 as in the paper. Every ρ-graded augmentation with ρ even ($\mathbb{Z}$-graded included) sends `t_1 ... t_s` to `(-1)^s`. The counts fit: every choice of `t` with augmentations has `t_0 t_1 = 1`. A choice with that product can still have none.
