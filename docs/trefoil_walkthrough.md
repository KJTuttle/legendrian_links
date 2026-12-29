# How the code computes LCH and augmentations: the trefoil, step by step

[Documentation](README.md)

This walkthrough follows one example through the whole program: the right-handed trefoil with maximal
Thurston–Bennequin number, tb = 1. For each step it names the function that runs, what goes in, what comes out,
and why.

Every code block is real. The `>>>` blocks run as doctests in the test suite on every push, so their outputs
match the code in the same commit of the repository. If a doctest fails, the walkthrough is out of date.

**Who this is for.**

* **Contact topologists** who know the literature but not this code. Skim the definitions; the new information is
  in how each one is implemented and which function does it.
* **Programmers** who know Python but little topology. Use [Conventions and names](#conventions-and-names) as a
  glossary.

**What you should know first.** Legendrian knots in $`\mathbb{R}^3`$, front and Lagrangian projections, Reeb
chords, and the Chekanov–Eliashberg DGA (Legendrian contact homology, LCH).
[Etnyre and Ng's survey](https://arxiv.org/abs/1811.10966) is a good reference. The code follows the survey's sign
conventions and its conventions for the base point variable `t`.

**What you will learn.**

1. How a plat diagram is stored as line segments and crossings.
2. How the code finds Maslov potentials, gradings and holomorphic disks.
3. How the disks become the LCH differential, with signs and the base point variable `t`.
4. How augmentations are found by solving polynomial equations over $`\mathbb{Z}/p`$.
5. How linearized and bilinearized homology are computed from augmentations.

**How each step is laid out.** Every step opens with three lines: **Runs** (the function and its file),
**Input** and **Output**. Then it explains the method, runs it on the trefoil, and checks the result.

**Setting up.** Install the program as in the [Quick start](../README.md#installation).

To check every output in this walkthrough, run it as a doctest:
`python -m doctest -o NORMALIZE_WHITESPACE docs/trefoil_walkthrough.md`.

The examples form one Python session. Later blocks use names such as `pd` and `dga` from earlier blocks, so run
them in order.

---

## The short version

All of the work below happens inside two calls: the `PlatDiagram` constructor and `set_lch`.

```pycon
>>> import logging
>>> logging.disable(logging.CRITICAL)          # the code logs every step; silence it for this handout
>>> import legendrian_links as ll
>>> pd = ll.PlatDiagram(n_strands=4, front_crossings=[1, 1, 1])
>>> pd.set_lch(coeff_mod=2)
>>> pd.lch_dga.n_augs
5
>>> pd.lch_dga.lin_poly_list
[q + 2]

```

The trefoil has 5 augmentations to $`\mathbb{Z}/2`$. Each has linearized Poincaré polynomial `q + 2`: its
linearized homology has dimension 2 in degree 0 and dimension 1 in degree 1. The rest of this walkthrough opens
up those two calls.

## The input: a plat diagram

A **plat** front with `n_strands = 4` has three parts, read from left to right:

1. **Two left cusps**, one joining heights 0 and 1 and one joining heights 2 and 3. Height 0 is at the top.
2. **The crossings listed in `front_crossings`**, from left to right. The number `k` means that the strands at
   heights `k` and `k + 1` cross.
3. **Two right cusps**, joining the same pairs of heights as the left cusps.

So `front_crossings=[1, 1, 1]` is a front with three crossings, all between the middle two strands. This is the
standard front of the right-handed trefoil with tb = 1. The same diagram is stored as `m3_1` in
`src/legendrian_links/data/links.json`. The left half of the
[first figure in step 1](#step-1-from-the-front-to-line-segments) draws this front.

## The eleven steps

From this input the program runs eleven steps. Steps 1 to 6 run inside
`PlatDiagram.__init__`, and steps 7 to 11 inside `set_lch`. File names are under `src/legendrian_links/`.

| Step | Function | File | Input | Output for the trefoil |
|---|---|---|---|---|
| [1](#step-1-from-the-front-to-line-segments) | `PlatDiagram._set_line_segments` | `plat_diagram.py` | `n_strands=4`, `front_crossings=[1, 1, 1]` | 28 line segments in columns 0–6; crossings at heights `[1, 1, 1, 0, 2]` |
| [2](#step-2-orientation-components-and-base-point) | `PlatDiagram._label_line_segments` | `plat_diagram.py` | segments | orientation; 1 component; base point on `[[0, 0.5], [1, 0]]` |
| [3](#step-3-crossings-reeb-chords) | `PlatDiagram._set_chords` | `plat_diagram.py` | labeled segments | the 5 crossings (Reeb chords) `{1}`–`{5}`, signs `+, +, +, -, -` |
| [4](#step-4-classical-invariants) | `PlatDiagram._set_knots`, `_set_linking_matrix` | `plat_diagram.py` | chords, cusps | tb = 1, rot = 0; linking matrix `{(0, 0): 0}` |
| [5](#step-5-maslov-potentials) | `PlatDiagram.assign_local_maslov_potentials` | `plat_diagram.py` | segments, base point | a Maslov potential on each segment: 0, -1, -1, -2 on the four strands at `x = 4`; mismatch 0 |
| [6](#step-6-holomorphic-disks) | `PlatDiagram.set_disks` | `plat_diagram.py`, `front.py`, `disks.py` | columns, chords | 49 disk segments, 55 edges, 10 disks, 8 with one positive corner (counted by LCH) |
| [7](#step-7-the-lch-differential) | `PlatDiagram.set_lch` | `plat_diagram.py`, `lch.py`, `generators.py` | disks, potentials | the LCH differential: `\|{1}\| = \|{2}\| = \|{3}\| = 0`, `\|{4}\| = \|{5}\| = 1`; $`d\{4\} = 1 + t_0^{-1} (\{1\} + \{3\} + \{1\}\{2\}\{3\})`$, `d{5} = 1 - {1} - {3} - {3}{2}{1}` |
| [8](#step-8-specializing-t-and-choosing-coefficients) | `DGA.__init__` | `algebra/dga.py` | differentials, `t_0 = -1`, Z/p | the DGA, with `d{4} = 1 - {1} - {3} - {1}{2}{3}` over Z at `t_0 = -1` |
| [9](#step-9-augmentations-as-polynomial-equations) | `DGA.set_aug_data` | `algebra/dga.py` | degree-1 differentials | the equations for augmentations: one, `1 + x1 + x3 + x1 x2 x3 = 0` (Z/2) |
| [10](#step-10-solving-the-equations) | `DGA.set_augmentations` → `polynomials.zero_set` | `algebra/dga.py`, `polynomials.py` | equations | the augmentations: 3 compressed solutions, 5 augmentations (Z/2); 6 and 10 (Z/3) |
| [11](#step-11-linearized-and-bilinearized-homology) | `DGA.set_all_bilin` | `algebra/dga.py`, `algebra/bilinearized.py`, `algebra/linear.py`, `algebra/complexes.py` | augmentations | (bi)linearized homology: `q + 2` for every augmentation; bilinearized `1` for all 20 pairs of different augmentations |

![The eleven steps as boxes in two rows. The first row, PlatDiagram(n_strands=4, front_crossings=[1, 1, 1]), runs steps 1 to 6 in the constructor: 1 line segments, 28 segments in 7 columns; 2 orientation, 1 component, base point at x = 1; 3 chords, 5 crossings {1} to {5}; 4 invariants, tb = 1, rot = 0; 5 Maslov potentials, one per segment, mismatch 0; 6 disks, 10 disks, 8 counted by LCH. The second row, pd.set_lch(coeff_mod=2), runs steps 7 to 11: 7 LCH differential, |{4}| = |{5}| = 1, d{4} and d{5} over Z; 8 specialize t, t0 = −1, coefficients Z/2; 9 equations, 1 equation in x1, x2, x3; 10 solve, 3 compressed solutions, 5 augmentations; 11 homology, linearized q + 2, 20 pairs give 1](figures/trefoil_steps.svg)

*The eleven steps and what each makes for the trefoil. The top row runs inside the `PlatDiagram` constructor,
the bottom row inside `set_lch`.*

## Conventions and names

The code and the literature sometimes use different words for the same thing. This walkthrough uses the terms
below. Skim the table now and come back to it when a term is unfamiliar.

| Term | Meaning |
|---|---|
| column `x` | The diagram is cut into vertical columns `x = 0, 1, ..., 6`. Column `x` runs from `x` to `x + 1`. |
| height (row) `y` | The row of a strand: 0 to 3, with 0 at the top and `y` growing downwards. In the front it orders the strands from top to bottom; in the resolved diagram it is the vertical position in the picture. "Above" means smaller `y`. A row index, not the contact coordinate *y*. |
| segment | One `LineSegment`: the piece of one strand inside one column. Each column holds four. |
| orientation `'r'`, `'l'` | A segment oriented left to right (`'r'`) or right to left (`'l'`). |
| base point, `t_0` | One marked point per component; `t_0` is its variable. |
| crossing, chord, generator | One crossing of the Lagrangian diagram is one Reeb chord and one generator of the DGA. All three are written `{k}`, where `k` is the column of the crossing. The over-strand is the chord's upper end (larger *z*). |
| crossing sign | `+1` or `-1`, used for the writhe ([step 3](#step-3-crossings-reeb-chords)). |
| positive / negative corner | The Reeb sign of a corner of a disk ([step 6](#step-6-holomorphic-disks)). The literature says positive or negative *puncture*. |
| orientation sign | The `+1` or `-1` coefficient that a disk contributes to the differential ([step 7](#step-7-the-lch-differential)). |
| `d` | The differential, written ∂ in the literature. |
| augmentation | A map from the DGA to $`\mathbb{Z}/p`$ that kills the differential ([step 9](#step-9-augmentations-as-polynomial-equations)). |
| `x1`, `x2`, `x3` | The values of an augmentation on `{1}`, `{2}`, `{3}`, used as unknowns in steps 9 and 10. |
| free unknown, `None` | An unknown that any value solves; the solver stores it as `None` ([step 10](#step-10-solving-the-equations)). |
| compressed solution | A solution with free unknowns left as `None`; it stands for several augmentations ([step 10](#step-10-solving-the-equations)). |
| `q` | The variable of Poincaré polynomials ([step 11](#step-11-linearized-and-bilinearized-homology)). |

> **Three different "signs".** Keep them apart:
>
> * the **crossing sign** of a crossing, used for the writhe (step 3);
> * the **Reeb sign** of a disk's corner, which says whether the corner is positive or negative (step 6);
> * the **orientation sign** of a corner, whose product over a disk is the disk's coefficient in the
>   differential (step 7).

---

## Step 1: From the front to line segments

* **Runs:** `PlatDiagram._set_line_segments` (`plat_diagram.py`)
* **Input:** `n_strands = 4`, `front_crossings = [1, 1, 1]`
* **Output:** `pd.line_segments`, a list of `LineSegment` objects (`front.py`). Each runs from `(x, y_left)` to
  `(x + 1, y_right)`.

The code computes Legendrian contact homology from a Lagrangian projection: the one given by Ng's
*resolution* of the front ([Ng, *Computable Legendrian invariants*](https://arxiv.org/abs/math/0011265),
section 2). Resolution does three things:

* front crossings stay crossings;
* left cusps are smoothed;
* each right cusp becomes a small loop with one extra crossing.

![Two panels. Left: the trefoil's front as typed, with strands 0 to 3 from top to bottom, two left cusps joining strands 0–1 and 2–3, three crossings all at crossing position 1 (between strands 1 and 2), and two right cusps. Right: the resolved diagram in columns x = 0 to 6, with the left cusps smoothed, the front crossings {1}, {2}, {3} in columns 1 to 3, the right cusps turned into loops with the extra crossings {4} (column 4, top pair of strands) and {5} (column 5, bottom pair), the base point t0 at x = 1 at the right end of the top left cusp's upper branch, and arrows showing the orientation](figures/plat_anatomy.svg)

*Left: the front you type, `front_crossings=[1, 1, 1]`; the figure's "strand" numbers are the heights. Right: its
resolution, with the code's height `y` as the vertical axis (0 at the top). Each chord `{x}` is named by its
column `x`. A gap marks the under-strand at each crossing.*

The Lagrangian diagram therefore has one more crossing per right cusp:

```
lag_crossings = front_crossings + [one crossing for each right cusp] = [1, 1, 1] + [0, 2]
```

The right cusps sit at heights 0–1 and 2–3, so their crossings are at heights 0 and 2. The code cuts the
diagram into columns `x = 0, 1, ..., 6`. Each column holds one segment per strand:

| Column `x` | What happens there |
|---|---|
| 0 | left cusps: each cusp is two segments, starting at height 0.5 or 2.5 |
| 1, 2, 3 | the three front crossings, between heights 1 and 2 |
| 4 | the crossing from the right cusp at heights 0–1 |
| 5 | the crossing from the right cusp at heights 2–3 |
| 6 | right cusps: segments ending at height 0.5 or 2.5 |

```pycon
>>> len(pd.line_segments)
28
>>> pd.max_x_left                              # the last column
6
>>> [ls.to_array() for ls in pd.line_segments if ls.x_left == 1]
[[[1, 0], [2, 0]], [[1, 1], [2, 2]], [[1, 2], [2, 1]], [[1, 3], [2, 3]]]

```

Seven columns of four segments give 28 segments. In column 1, the strands at heights 1 and 2 swap and the
other two run straight.

The code stores the diagram as straight segments, one per strand in each column:

![The resolved trefoil as the code stores it: 28 straight segments in 7 columns, labeled column 0 to column 6 at their centers, with heights y = 0 to 3 and 0 at the top. The five crossings are circled and named {1} to {5}: {1}, {2}, {3} between heights 1 and 2 in columns 1 to 3, {4} between heights 0 and 1 in column 4, {5} between heights 2 and 3 in column 5. Column 1 is highlighted, and a box under it lists its four segments from top to bottom: [[1, 0], [2, 0]], [[1, 1], [2, 2]], [[1, 2], [2, 1]], [[1, 3], [2, 3]]](figures/trefoil_columns.svg)

*The 28 segments. Column `x` runs from `x` to `x + 1`, so the labels sit at the column centers. Column 1 is
highlighted, with the four values that the doctest above prints. Each crossing `{x}` is named by its column, and
a gap marks the under-strand.*

## Step 2: Orientation, components and base point

* **Runs:** `PlatDiagram._label_line_segments` (`plat_diagram.py`)
* **Input:** the unlabeled segments
* **Output:** each segment gets
  * `knot_label`: its component;
  * `orientation`: `'r'` for left to right, `'l'` for right to left;
  * `t_label = True` on one segment per component, which carries the base point.

The code labels the segments in three moves:

1. Take the first unlabeled segment and orient it `'r'`. This segment gets the component's base point.
2. Walk along the knot with `_next_line_segment_and_orientation`, which turns around at each cusp. Every segment
   reached gets the same `knot_label`.
3. If unlabeled segments remain, start a new component.

```pycon
>>> pd.n_components
1
>>> [(ls.to_array(), ls.orientation) for ls in pd.line_segments if ls.t_label]
[([[0, 0.5], [1, 0]], 'r')]

```

The trefoil has one component. Its base point is on the upper branch of the top left cusp, at the right end of
that segment, `x = 1`.

## Step 3: Crossings (Reeb chords)

* **Runs:** `PlatDiagram._set_chords` (`plat_diagram.py`)
* **Input:** the labeled segments
* **Output:** `pd.chords`, a list of `Chord` objects (`front.py`)

Each crossing of the Lagrangian diagram is a Reeb chord, and each Reeb chord will be a generator of the DGA.

In each column the code looks for two adjacent segments that swap heights. For each such pair it records:

* **`top_line_segment`**: the strand that enters the column at height `y` and goes down to `y + 1`. It is the
  upper end of the Reeb chord (larger *z*), drawn as the over-strand. This holds at every crossing, whether it
  comes from the front or from a right cusp. This is how Ng's resolution resolves a crossing: the strand with the
  smaller slope in the front becomes the over-strand (NRSSZ, [arXiv:1502.04939](https://arxiv.org/abs/1502.04939),
  section 2.2.2; Etnyre and Ng's Figure 3 shows the loop of a right cusp the same way). Here is the
  reason. At the front crossing, or at the tip of the loop, the two strands have the same *z*. The Reeb chord lies a
  little to one side of that point. Look at the strand that goes down, and remember that $`dz = y\,dx`$. If
  the chord is to the right of that point, this strand has the larger *y* in between, so it gains more *z*. If the chord
  is to the left, it has the smaller *y* in between, so it loses less *z* on the way there. In both cases it has the
  larger *z* at the chord.
* **`sign`**: `+1` when the two strands point the same way and `-1` otherwise. This is the **crossing sign**,
  used for the writhe.

```pycon
>>> [(c.x, c.y, c.sign) for c in pd.chords]
[(1, 1, 1), (2, 1, 1), (3, 1, 1), (4, 0, -1), (5, 2, -1)]

```

There are five crossings, named `{1}` to `{5}` by their column `x`. The front crossings `{1}`, `{2}`, `{3}` have
sign `+1`. The crossings `{4}` and `{5}`, from the right cusps, have sign `-1`.

## Step 4: Classical invariants

* **Runs:** `PlatDiagram._set_knots` and `_set_linking_matrix` (`plat_diagram.py`)
* **Input:** the chords and the cusps
* **Output:** `pd.knots`, one dictionary per component with `tb` and `rot`; and `pd.linking_matrix`

**Thurston–Bennequin number.** `tb` is the writhe of the Lagrangian diagram, the sum of the crossing signs:
`1 + 1 + 1 - 1 - 1 = 1`.

**Rotation number.** Walk along the knot in the front and count the cusps passed going down ($`D`$) and going up
($`U`$). Then $`\mathrm{rot} = \tfrac12(D - U)`$. This is Ng's $`r = -c/2`$, where $`c`$ counts upward cusps
minus downward ones ([Ng](https://arxiv.org/abs/math/0011265), section 2.2). For the standard unknot, the walk
passes one cusp going down and one going up, so `rot = 0`.

The code (`_cusp_direction`) reads the left cusps in column 0 and the right cusps in the resolved diagram's last
column, where the loop's crossing has swapped the two branches. So in the code a left cusp passed going down and
a right cusp passed going *up* both count `+1`. Read in the front, both are cusps passed going down.

```pycon
>>> [(k['tb'], k['rot']) for k in pd.knots]
[(1, 0)]
>>> pd.linking_matrix
{(0, 0): 0}

```

**Linking matrix.** Entry `(i, j)` is half the signed count of crossings between components `i` and `j`. Only
crossings between different components count, so the diagonal is always 0.

## Step 5: Maslov potentials

* **Runs:** `PlatDiagram.assign_local_maslov_potentials` (`plat_diagram.py`)
* **Input:** the segments and the base point
* **Output:** `ls.maslov_potential` on every segment, and `pd.knots[j]['maslov_mismatch']`

A **Maslov potential** is an integer on each strand of the front that changes by 1 at each cusp. In the front,
the upper strand of a cusp has potential one more than the lower strand.

The code computes it in three moves:

1. **Walk.** Start at the base point of each component with potential 0. Walk around the component, adding or
   subtracting 1 at each cusp passed. Each segment keeps the potential of the front strand it comes from.
   (As in step 4, the loop's crossing swaps the two branches of each right cusp. So in the last column the upper
   branch carries the smaller potential, and the rule looks reversed in the code.)
2. **Check the closing.** Back at the start, the potential is off by `maslov_mismatch`, which is `-2 rot`. For
   the trefoil `rot = 0`, so the walk closes up.
3. **Fix the parity.** `_normalize_maslov_parity` shifts a whole component by 1 if needed, so that the potential
   is even on strands oriented left to right and odd on the others. The sign rules of step 7 rely on this.

```pycon
>>> pd.knots[0]['maslov_mismatch']
0
>>> [(ls.to_array(), ls.maslov_potential) for ls in pd.line_segments if ls.x_left == 4]
[([[4, 0], [5, 1]], 0), ([[4, 1], [5, 0]], -1), ([[4, 2], [5, 2]], -1), ([[4, 3], [5, 3]], -2)]

```

The figure below shows the same numbers that `ls.maslov_potential` holds, one label per segment. For example,
column `x = 4` reads 0, -1, -1, -2 from top to bottom, as printed above. Under each crossing it also gives the
crossing's grading, which the next paragraph defines.

![The resolved trefoil in columns x = 0 to 6 with a circled number on every segment giving its Maslov potential: 0 along the top strand, -1 and -2 on the lower strands, the base point t0 at x = 1 on the top left and arrows for the orientation. Under each crossing is its grading: |{1}| = 0, |{2}| = 0, |{3}| = 0, |{4}| = 1, |{5}| = 1. At {4} the potentials 0 (top strand) and -1 (bottom strand) are ringed in orange, and a line below reads: at {4}, top strand 0, bottom strand −1, so |{4}| = 0 − (−1) = 1](figures/trefoil_potentials.svg)

*Maslov potentials and gradings. The two ringed potentials at `{4}` give its grading, as worked out below.*

**From potentials to gradings.** The grading of a crossing is the potential of its top strand minus that of
its bottom strand (`LCHGenerator._set_grading`, `generators.py`). At crossing `{4}`:

* the top strand `[[4, 0], [5, 1]]` has potential 0;
* the bottom strand `[[4, 1], [5, 0]]` has potential -1;
* so `|{4}| = 0 - (-1) = 1`.

The figure gives all five gradings, and step 7 prints them from the code.

## Step 6: Holomorphic disks

* **Runs:** `PlatDiagram.set_disks` (`plat_diagram.py`, `front.py`, `disks.py`)
* **Input:** the columns and the chords
* **Output:** `pd.disks`, 10 disks, of which 8 count for LCH

This is the geometric heart of the program. A rigid holomorphic disk in the Lagrangian projection is an immersed
polygon whose corners are convex corners at crossings: at each corner the disk covers exactly one of the four
quadrants. LCH counts the disks with exactly one positive corner. RSFT also counts those with two, such as disks
6 and 7 below.

(`set_disks` was called `set_disks_and_gradings`, and the old name still works. When it was named, in 2022, it
also built the capping paths, whose rotation numbers gave the gradings. Gradings now come from the Maslov potentials
of step 5. The capping paths are built only for `rsft_capping_path_grading`, which the tests use as a cross-check.)

### Corner types

A corner is **positive** when the disk covers the left or right quadrant, and **negative** when it covers the
upper or lower one. In `disks.py` each corner is named by the direction in which it *points*
(`DiskCorner.CORNER_TYPES`).

| Letter | Corner points | The disk… | Quadrant covered | Reeb sign |
|---|---|---|---|---|
| `'l'` | left | starts at the crossing | right | `+` |
| `'r'` | right | ends at the crossing | left | `+` |
| `'d'` | down | passes above the crossing, which is a corner of its bottom boundary | upper | `-` |
| `'u'` | up | passes below the crossing, which is a corner of its top boundary | lower | `-` |

![Four copies of one crossing, with the descending strand on top. Each shades one quadrant and shows the corner letter, an arrow pointing the way the corner points, the quadrant's name and the Reeb sign: 'l', right quadrant shaded, pointing left, positive, the disk starts here; 'r', left quadrant, pointing right, positive, the disk ends here; 'u', lower quadrant, pointing up, negative, on the top boundary; 'd', upper quadrant, pointing down, negative, on the bottom boundary](figures/corners.svg)

*The four corner types. The descending strand is the over-strand, as in step 3.*

### How the code finds the disks

**Why a left-to-right sweep finds every disk.** In the resolution of a plat, each disk is swept out from left to
right by vertical segments. Along its boundary, $`x`$ has exactly one minimum, at a left cusp or an `'l'` corner,
and one maximum, at a right cusp or an `'r'` corner. Ng
([*Computable Legendrian invariants*](https://arxiv.org/abs/math/0011265), section 2.3) states this for simple
fronts. Avdek ([arXiv:2104.00505](https://arxiv.org/abs/2104.00505) v4) proves it for every rigid disk of a
left-right-simple diagram, which a resolved plat is (his remark after Definition 1.3). His index formula
(Theorem 6.6) leaves a rigid disk either one positive corner and one point at a cusp, or two positive corners and no
point at a cusp, and his Lemma 6.8 turns that into an embedding (Proposition 6.9 and its proof). So each disk is a chain of vertical
slices, one per column, and listing all such chains lists every disk.

The code builds and searches these chains with four functions:

1. **`_set_composable_pairs`** lists the ordered pairs of chords that can be joined end to end: the first chord
   ends (at its top) on the component where the second starts (at its bottom). LCH does not use this list; the
   RSFT part of the code (`rsft.py`) does. The trefoil is a knot, so all 5 × 5 = 25 ordered pairs of its chords
   are composable.

2. **`_set_plat_segments`** groups the segments of each column into a `PlatSegment` (`front.py`), together with
   the chord in that column, if any.

3. **`_set_disk_graph`** builds a directed graph, `DiskSegmentGraph` (`disks.py`), whose vertices are **disk
   segments**.
   * A disk segment is the slice of a possible disk inside one column. It has a top boundary strand, a bottom
     boundary strand, and possibly a corner at that column's crossing. Each column lists its disk segments with
     `PlatSegment.get_disk_segments`.
   * In a column with a crossing, the slice can start at the crossing (`'l'`), end at it (`'r'`), pass above it
     (`'d'`) or pass below it (`'u'`).
   * Column 0 contributes one slice per left cusp, and column 6 one per right cusp.
   * `compute_edges` joins slice `i` to slice `j` when `j` is in the next column and its left ends match `i`'s
     right ends.

4. **`_set_disks`** calls `DiskSegmentGraph.compute_disks`. A disk is a path in this graph that
   * starts at a cusp in column 0 or at an `'l'` corner (`vertex_is_initial`), and
   * ends at a cusp in column 6 or at an `'r'` corner (`vertex_is_terminal`).

```pycon
>>> len(pd.composable_pairs)
25
>>> len(pd.plat_segments)
7
>>> len(pd.disk_graph.vertices), len(pd.disk_graph.edges)
(49, 55)
>>> len(pd.disks)
10

```

The figures below draw this graph and three of its paths.

![The trefoil's disk segment graph: 49 numbered vertices arranged in columns x = 0 to 6, each column ordered top to bottom and each vertex labeled with the heights of its top and bottom strands, such as 0–1, with the 55 edges between neighboring columns in light grey. Initial vertices (cusps in column 0 and 'l' corners: 0, 1, 9, 18, 27, 36, 45) are ringed in green, terminal vertices ('r' corners and the cusps in column 6: 10, 19, 28, 37, 46, 47, 48) in purple, and small letters give each corner vertex's corner type. Three colored paths start at vertex 0 and end at vertex 37: disk 0 in gold through 2, 12, 25; disk 1 in blue through 7, 11, 21; disk 2 in red through 7, 16, 25. Where two paths share an edge (0 to 7, and 25 to 37) they run side by side](figures/trefoil_disk_graph.svg)

*The disk segment graph. Each vertex is a disk segment, numbered by its index in `pd.disk_graph.vertices` and
labeled with the heights of its top and bottom strands (such as 0–1), so it can be found in the diagram. Each edge
joins slices in neighboring columns whose ends match. A disk is a path from a green (initial) vertex to a purple
(terminal) one. The colored paths are the three disks that start at vertex 0.*

![Three copies of the resolved trefoil, one per disk that starts at vertex 0, each with the disk shaded and its corners marked + and −. Disk 0: {4} → {3}, path 0, 2, 12, 25, 37. Disk 1: {4} → {1}, path 0, 7, 11, 21, 37. Disk 2: {4} → {1}{2}{3}, path 0, 7, 16, 25, 37](figures/trefoil_disks.svg)

*The same three paths as disks in the diagram. Each panel gives the disk's vertex path in the graph above.*

### The 10 disks

`Disk._set_disk_corners` lists each disk's corners counterclockwise, starting from its left end:

1. the `'l'` and `'d'` corners, from left to right along the bottom;
2. the `'r'` corner at the right end;
3. the `'u'` corners, from right to left along the top.

"Counterclockwise" means as the figures are drawn: in the Lagrangian projection plane, oriented as in Etnyre and
Ng. In terms of the code's row index `y`, which grows downwards, it is clockwise.

```pycon
>>> for k, d in enumerate(pd.disks):
...     print(k, d.is_lch(), [(c.corner, c.chord.x) for c in d.disk_corners])
0 True [('d', 3), ('r', 4)]
1 True [('d', 1), ('r', 4)]
2 True [('d', 1), ('d', 2), ('d', 3), ('r', 4)]
3 True [('r', 5), ('u', 3)]
4 True [('r', 5), ('u', 1)]
5 True [('r', 5), ('u', 3), ('u', 2), ('u', 1)]
6 False [('l', 1), ('r', 2)]
7 False [('l', 2), ('r', 3)]
8 True [('l', 4)]
9 True [('l', 5)]

```

![Ten copies of the resolved trefoil, one for each disk of pd.disks, each with the disk shaded in its family's color (one color for disks 0–2, one for 3–5, one for 8–9, grey for 6–7) and its corners marked + (positive) or − (negative). Titles: Disk 0: {4} → {3}; Disk 1: {4} → {1}; Disk 2: {4} → {1}{2}{3}; Disk 3: {5} → {3}; Disk 4: {5} → {1}; Disk 5: {5} → {3}{2}{1}; Disk 6: positive corners {1}{2}, not in LCH; Disk 7: positive corners {2}{3}, not in LCH; Disk 8: {4} → 1; Disk 9: {5} → 1](figures/trefoil_all_disks.svg)

*The 10 disks, numbered as printed above. Each title reads "positive corner → negative corners,
counterclockwise"; a disk with no negative corner gives `1`. The colors mark the four families in the table
below, with the two disks that LCH does not count in grey.*

`Disk.is_lch` is `True` when the disk has exactly one positive corner. LCH counts those 8 disks. They fall into
four families:

| Disks | Shape | Counted by LCH? |
|---|---|---|
| 0, 1, 2 | start at the top left cusp, run along the top of the diagram, end at an `'r'` corner at `{4}` | yes |
| 3, 4, 5 | start at the bottom left cusp, end at an `'r'` corner at `{5}` | yes |
| 6, 7 | thin bigons between neighboring crossings `{1}–{2}` and `{2}–{3}`: two positive corners | no (RSFT only) |
| 8, 9 | the small loops that resolution created at the right cusps: one positive corner and nothing else | yes |

The RSFT code goes through every disk, disks 6 and 7 included.

## Step 7: The LCH differential

* **Runs:** `PlatDiagram.set_lch` (`plat_diagram.py`, `lch.py`, `generators.py`)
* **Input:** the disks and the Maslov potentials
* **Output:** the generators, their gradings, and the differential `pd.lch_dga.differentials`

### Generators and gradings

`set_lch` calls five methods from `lch.py`, in this order:

1. **`_set_lch_grading_mod`** sets `pd.lch_grading_mod = 0`: the DGA is graded by $`\mathbb{Z}`$. It does this for
   every link; the method is kept for a planned mod-2 option. The `t_j` carry degree `-2 rot` (next item), which
   makes the differential homogeneous over $`\mathbb{Z}`$ even when `rot` is not 0.
2. **`_set_t_variables`** makes one commuting variable `t_j` per component, with grading `|t_j| = -2 rot`.
3. **`_set_lch_generators`** makes one `LCHGenerator` (`generators.py`) per chord, with a non-commuting sympy
   symbol `{x}` and the grading from step 5.
4. **`_set_handle_generators`** makes the internal generators of 1-handles. The trefoil has no 1-handles, so
   there are none.
5. **`_set_lch_dga`** turns each LCH disk into a term of the differential and builds the `DGA`.

```pycon
>>> pd.t_symbols, pd.t_gradings
([t_0], {t_0: 0})
>>> [(g.symbol, g.grading) for g in pd.lch_generators]
[({1}, 0), ({2}, 0), ({3}, 0), ({4}, 1), ({5}, 1)]
>>> pd.handle_generators
{}

```

So the generators are `{1}, {2}, {3}` in degree 0 and `{4}, {5}` in degree 1.

### From a disk to a term

For each LCH disk, `_set_lch_dga` adds one term to the differential of the disk's positive corner:

```
d(positive corner) += sign × t-monomial × (product of the negative corners, counterclockwise)
```

Three functions supply the three parts.

**The word.** `get_lch_word` returns the positive chord and the negative corners, read counterclockwise starting
just after the positive corner.

**The orientation sign.** `get_lch_disk_orientation` returns the product of the signs of the corners
(`DiskCorner.set_lch_orientation`). A corner's sign depends on its type and on the directions of the two strands
at its crossing:

| Strands at the crossing | `'l'` | `'r'` | `'u'` | `'d'` |
|---|---|---|---|---|
| point in opposite directions | `+1` | `+1` | `+1` | `+1` |
| both point right | `+1` | `-1` | `+1` | `-1` |
| both point left | `-1` | `+1` | `-1` | `+1` |

At `{1}`, `{2}` and `{3}` both strands point left, so `'u'` corners there have sign `-1`.

This is the rule of Etnyre and Ng's Figure 4 (section 3.1). The figure states it by crossing sign: at a positive
crossing, one whose strands point the same way (step 3), the two quadrants on the left of the under-strand are
shaded, and at a negative crossing none are. After parity normalization (step 5), the two strands point the same
way exactly when the crossing has even degree. So at an odd crossing every sign is `+1`. At an even crossing, the
two corners on the left of the under-strand (read along its orientation) have sign `-1`.

![Three crossings, each with its four quadrants labeled by corner name and orientation sign. Both strands pointing right (even degree): 'r' and 'd' have sign −1. Both strands pointing left (even degree), as at the trefoil's crossings {1}, {2} and {3}: 'l' and 'u' have sign −1, 'r' and 'd' have +1. Strands in opposite directions (odd degree), as at {4} and {5}: every quadrant has +1. The −1 quadrants are always the two on the left of the under-strand](figures/orientation_signs.svg)

*The middle panel is the trefoil's crossings `{1}`, `{2}` and `{3}`, where both strands point left; the right panel
is `{4}` and `{5}`. This is why the `'u'` corners at `{1}`, `{2}` and `{3}` have sign `-1` in the table above.*

**The power of `t`.** `get_lch_disk_t_monomial` returns `t_j^n`. Here `n` counts how often the counterclockwise
boundary of the disk passes the base point of component `j`: `+1` each time it passes along the knot's
orientation, `-1` each time against it.

To find these passes, the code checks only the disk's first disk segment. Only a disk that starts at a left cusp
can reach `x = 1`, and then its first disk segment is in column 0. If the boundary runs along the base point's
segment there, the base point counts once.

* Disks 0, 1 and 2 are such disks: they run right to left along the top of the top left cusp. That segment
  points right, so these disks pass the base point against the orientation, and each gets $`t_0^{-1}`$ (the code
  prints `1/t_0`).
* No disk boundary starts or ends exactly at the base point (`x = 1`), so there is no edge case.

The loop below prints, for each LCH disk in order (disks 0–5, 8, 9): the positive chord's column, the word, the
orientation sign and the power of `t_0`.

```pycon
>>> for d in pd.disks:
...     if d.is_lch():
...         pos, neg = pd.get_lch_word(d)
...         print(pos.x, neg, pd.get_lch_disk_orientation(d), pd.get_lch_disk_t_monomial(d))
4 [{3}] 1 1/t_0
4 [{1}] 1 1/t_0
4 [{1}, {2}, {3}] 1 1/t_0
5 [{3}] -1 1
5 [{1}] -1 1
5 [{3}, {2}, {1}] -1 1
4 [] 1 1
5 [] 1 1

```

Combining the corner lists of step 6 with the sign table above gives each disk's term. The corner signs are
listed in the same order as the corners; `{4}` and `{5}` are odd, so every corner there has sign `+1`.

| Disk | Corners | Corner signs | `t` | Term | Added to |
|---|---|---|---|---|---|
| 0 | `'d'` at `{3}`, `'r'` at `{4}` | `(+1)(+1)` | $`t_0^{-1}`$ | $`+\, t_0^{-1}`$ `{3}` | `d{4}` |
| 1 | `'d'` at `{1}`, `'r'` at `{4}` | `(+1)(+1)` | $`t_0^{-1}`$ | $`+\, t_0^{-1}`$ `{1}` | `d{4}` |
| 2 | `'d'` at `{1}`, `{2}`, `{3}`, `'r'` at `{4}` | `(+1)(+1)(+1)(+1)` | $`t_0^{-1}`$ | $`+\, t_0^{-1}`$ `{1}{2}{3}` | `d{4}` |
| 3 | `'r'` at `{5}`, `'u'` at `{3}` | `(+1)(-1)` | `1` | `- {3}` | `d{5}` |
| 4 | `'r'` at `{5}`, `'u'` at `{1}` | `(+1)(-1)` | `1` | `- {1}` | `d{5}` |
| 5 | `'r'` at `{5}`, `'u'` at `{3}`, `{2}`, `{1}` | `(+1)(-1)(-1)(-1)` | `1` | `- {3}{2}{1}` | `d{5}` |
| 8 | `'l'` at `{4}` | `(+1)` | `1` | `+ 1` | `d{4}` |
| 9 | `'l'` at `{5}` | `(+1)` | `1` | `+ 1` | `d{5}` |

The figure below puts the table together: each term of `d{4}` and `d{5}` under its disk.

![Two equations in large type, each term under a thumbnail of its disk. Top row: d{4} = 1 + t0^-1 {1} + t0^-1 {3} + t0^-1 {1}{2}{3}, under disks 8, 1, 0 and 2. Bottom row: d{5} = 1 − {1} − {3} − {3}{2}{1}, under disks 9, 4, 3 and 5. The signs + and − are purple; the factors t0^-1 are red. In the thumbnails the base point is a red dot, ringed on disks 0, 1 and 2, whose boundaries pass it; the 'u' corners of disks 3, 4 and 5 at {1}, {2}, {3} are tagged −1 in purple, one tag on disks 3 and 4 and three on disk 5; small + and − marks give the Reeb signs of the corners](figures/trefoil_differential.svg)

*The differential, assembled. The purple sign of each term is the product of its corners' orientation signs: one
purple `−1` gives `−`, three give `−` again. The red $`t_0^{-1}`$ comes from the ringed base point.*

### The differential over the integers

Adding these terms up gives the differential. To see the signs, build the DGA over the integers
(`coeff_mod=0`). The options `lazy_augs` and `lazy_bilin` stop the DGA from searching for augmentations, which
needs a finite field.

*From here on, `pd.lch_dga` is over the integers.*

```pycon
>>> pd.set_lch(coeff_mod=0, lazy_augs=True, lazy_bilin=True)
>>> for g, d in pd.lch_dga.differentials.items():
...     print(g, '->', d)
{1} -> 0
{2} -> 0
{3} -> 0
{4} -> 1 + {1}/t_0 + {1}*{2}*{3}/t_0 + {3}/t_0
{5} -> 1 - {1} - {3} - {3}*{2}*{1}
>>> pd.lch_dga.check_d_squared()               # generators with d(d(g)) != 0
[]

```

The products keep their order: `{1}*{2}*{3}` and `{3}*{2}*{1}` are different, because the DGA is non-commutative.

**Comparison with Etnyre and Ng.** In their Example 3.6 ([arXiv:1811.10966](https://arxiv.org/abs/1811.10966)) the
same knot has generators $`a_1, \dots, a_5`$:

| Code | `{4}` | `{5}` | `{3}` | `{2}` | `{1}` |
|---|---|---|---|---|---|
| Etnyre–Ng | $`a_1`$ | $`a_2`$ | $`a_3`$ | $`a_4`$ | $`a_5`$ |

Their base point is elsewhere. Replace `{1}`, `{2}`, `{3}` by $`t a_5`$, $`t^{-1} a_4`$, $`t a_3`$, with $`t`$
central as in the survey. Then `d{4}` and `d{5}` become their differential:

* $`\partial a_1 = 1 + a_3 + a_5 + a_5 a_4 a_3`$;
* $`\partial a_2 = 1 - t a_3 - t a_5 - t a_3 a_4 a_5`$.

**Checking $`d^2 = 0`$.** `check_d_squared` applies the Leibniz rule (`DGA.apply_differential`) to each `d(g)`.
For the trefoil $`d^2 = 0`$ holds trivially, since the degree-0 generators have zero differential. For a real
check, try the figure eight knot `PlatDiagram(n_strands=4, front_crossings=[1, 2, 2, 0, 0, 1, 1])` over the
integers. Its chords are numbered by their own columns. `{6}` is the front crossing in column 6, of degree 0, and
$`|\{5\}| = -1`$:

* $`d\{6\} = \{3\} + \{5\}\{4\}\{3\} + \{5\}t_0^{-1} + \{5\}\{2\}\{3\}t_0^{-1}`$, with $`d\{4\} = \{1\}t_0^{-1}`$
  and $`d\{2\} = -\{1\}`$;
* $`d(d\{6\}) = -\{5\}\{1\}\{3\}t_0^{-1} + \{5\}\{1\}\{3\}t_0^{-1} = 0`$. The first sign comes from the Leibniz
  rule, because `{5}` has odd degree; the second comes from $`d\{2\}`$.

## Step 8: Specializing t and choosing coefficients

* **Runs:** `DGA.__init__` (`algebra/dga.py`)
* **Input:** the differentials, `t_0 = -1`, and the coefficients $`\mathbb{Z}/p`$
* **Output:** the `DGA`, with `specialized_differentials`

The last thing `_set_lch_dga` does is build a `DGA` (`algebra/dga.py`) with

* `gradings`: the dictionary of gradings above;
* `differentials`: one `Differential` (`algebra/linear.py`) per generator;
* `coeff_mod`: the coefficients $`\mathbb{Z}/p`$ (`0` means the integers);
* `coefficient_subs = {t_0: -1}` and `coefficient_gradings = {t_0: 0}`.

`DGA.__init__` stores the differential as it is. It also stores a copy with `t_0 = -1` substituted, in
`specialized_differentials`. Augmentations and (bi)linearized homology use the specialized copy.

**Why `t = -1`?** An augmentation is defined on `t` too. Leverson
([arXiv:1403.4982](https://arxiv.org/abs/1403.4982), Theorem 3.1) proved that
an augmentation of a knot to a field that is graded mod an even $`\rho`$, in particular a $`\mathbb{Z}`$-graded
one, must send `t` to `-1`. Mod 2, `-1 = 1`. For every other coefficient ring, the integers included, the
specialized differential depends on the choice. (Leverson's theorem concerns augmentations to fields. It
follows that an augmentation of a knot to the integers also sends `t` to `-1`. This walkthrough uses fields only; the
search over the integers is in [section 7.5 of the code explanation](code_explanation/linearized_homology.md#75-homology-over-the-integers-and-its-torsion).)
[Over Z/3](#the-same-computation-over-z3) shows what goes
wrong at `t = 1`.

**Links.** By default the code only looks at `t_j = -1` for every component, but an augmentation of a link may
send each `t_j` to another unit. `set_lch(t_values='all')` finds the others. See
[Values of t used for augmentations](conventions.md#values-of-t-used-for-augmentations).

**Reducing mod p.** `Differential` also reduces every coefficient mod `p` (`Differential._reduce_mod`). Compare
$`\mathbb{Z}`$, $`\mathbb{Z}/2`$ and $`\mathbb{Z}/3`$ (here `pd.lch_generators[3]` is `{4}`):

*The loop rebuilds `pd.lch_dga` three times and leaves it over Z/3.*

```pycon
>>> for p in (0, 2, 3):
...     pd.set_lch(coeff_mod=p, lazy_augs=True, lazy_bilin=True)
...     print(p, pd.lch_dga.specialized_differentials[pd.lch_generators[3].symbol])
0 1 - {1} - {1}*{2}*{3} - {3}
2 1 + {1} + {1}*{2}*{3} + {3}
3 1 + 2*{1} + 2*{1}*{2}*{3} + 2*{3}

```

## Step 9: Augmentations as polynomial equations

* **Runs:** `DGA.set_aug_data` (`algebra/dga.py`)
* **Input:** the specialized differentials of the degree-1 generators
* **Output:** `dga.aug_polys`, the equations, and `dga.aug_symbols_to_comm_symbols`, the unknowns

An **augmentation** to $`\mathbb{Z}/p`$ is an algebra map $`\varepsilon`$ from the DGA to $`\mathbb{Z}/p`$ with
$`\varepsilon \circ d = 0`$. We look for *graded* augmentations, which vanish on generators of nonzero degree.
Two things follow:

* $`\varepsilon`$ is determined by its values on the degree-0 generators `{1}, {2}, {3}`;
* $`\varepsilon \circ d = 0`$ needs checking only on degree-1 generators, since `d` lowers degree by 1 and
  $`\varepsilon`$ is zero away from degree 0.

`set_aug_data` turns this into polynomial equations:

1. Take the specialized differentials of the degree-1 generators: `d{4}` and `d{5}`.
2. Set every generator of nonzero degree to 0.
3. Replace the non-commuting symbols by commuting ones, because $`\mathbb{Z}/p`$ is commutative:
   $`\varepsilon(xy) = \varepsilon(x)\varepsilon(y)`$.
4. Remove repeated polynomials and zeros.

*From here on, `pd.lch_dga` is over Z/2 again.*

```pycon
>>> pd.set_lch(coeff_mod=2, lazy_augs=True, lazy_bilin=True)
>>> dga = pd.lch_dga
>>> dga.set_aug_data()
>>> list(dga.aug_symbols_to_comm_symbols)      # the unknowns
[{1}, {2}, {3}]
>>> dga.aug_polys
[{1}*{2}*{3} + {1} + {3} + 1]

```

Once the symbols commute, `{1}*{2}*{3}` and `{3}*{2}*{1}` are the same. So `d{4}` and `d{5}` give the same
polynomial, and one equation is left. Writing `x1, x2, x3` for the values of the augmentation on `{1}, {2}, {3}`:

```
ε(d{4}) = 1 + x1 + x3 + x1 x2 x3 = 0   over Z/2.
```

## Step 10: Solving the equations

* **Runs:** `DGA.set_augmentations` → `polynomials.zero_set(polys, symbols, modulus)` (`algebra/dga.py`,
  `polynomials.py`)
* **Input:** the equations and the unknowns
* **Output:** every solution, first in compressed form (`dga.augmentations_compressed`), then as a full list
  (`dga.augmentations`)

`zero_set` returns every solution. Two alternatives also exist, and all three find the same set of zeros (the
same augmentations):

* `batch_zero_set` adds equations a few at a time;
* `filtered_zero_set` solves one filtration level at a time. For RSFT the level is the word length of the
  generators; the LCH DGA has a single level, so for the trefoil it solves everything at once.

### The search

`zero_set` is a **depth-first search**. Each node of the search tree is a `SolutionSearchNode` holding the
polynomials and the values chosen so far. `SolutionSearchNode.run` does four things:

1. **Substitute** the values chosen so far into the polynomials (`_apply_subs`).
2. **Mark free unknowns** (`_cleanup_subs_and_symbols`). An unknown that no longer appears in any polynomial is
   **free**, because any value works. Free unknowns get the value `UNSET_VAR`, which is `None`.
3. **Simplify** (`_update_subs_and_polys`), repeating while it makes progress:
   * `_manually_reduce_polys` deletes zero polynomials, and gives up if a polynomial is a nonzero constant (no
     solution). It solves every *affine* equation `a·g + r = 0` with `a` invertible as `g = -a⁻¹ r`.
   * `_simplify_polys` tries to replace the polynomials by a smaller Gröbner basis (`ring_ideal_basis`).
   * Free unknowns are marked again.
4. **Branch** (`_set_spawn`). If unknowns are still undetermined, pick the one that appears in the most monomials
   (ties go to the first in the list of symbols), and make one child node for each value in $`\mathbb{Z}/p`$.

A node with no polynomials left is a solution. Free unknowns stay `None`, so one solution can stand for many
augmentations. This is the **compressed** form.

### The search tree for the trefoil

Here is the search tree over $`\mathbb{Z}/2`$, first as a figure and then as text. (Mod 2, `-1 = 1`.)

![The search tree over Z/2. The root holds 1 + x1 + x3 + x1 x2 x3 = 0: nothing to solve, so it branches on x1, which ties with x3 and comes first. The edge x1 = 0 leads to a leaf, 1 + x3 = 0: affine, so x3 = 1, and no polynomials are left, so x2 is free; solution {x1: 0, x2: None, x3: 1}, 2 augmentations. The edge x1 = 1 leads to x3 + x2 x3 = 0: nothing to solve, so it branches on x3, which has 2 monomials to x2's 1. Its edge x3 = 0 leads to a leaf, 0 = 0, x2 free; solution {x1: 1, x2: None, x3: 0}, 2 augmentations. Its edge x3 = 1 leads to a leaf, 1 + x2 = 0, so x2 = 1; solution {x1: 1, x2: 1, x3: 1}, 1 augmentation. A line below: 3 compressed solutions, 2 + 2 + 1 = 5 augmentations over Z/2](figures/trefoil_search_tree.svg)

*The search tree, drawn from a traced run of `zero_set`. Each box gives the equation left after the values on the
edges above it. The green leaves are the compressed solutions.*

```
root: 1 + x1 + x3 + x1 x2 x3 = 0         nothing to solve; branch on x1 (it ties with x3 and comes first)
├── x1 = 0:  1 + x3 = 0                  affine, so x3 = 1; no polynomials left, so x2 is free
│            → solution {x1: 0, x2: None, x3: 1}                         (2 augmentations)
└── x1 = 1:  x3 + x2 x3 = 0              nothing to solve; branch on x3 (2 monomials, x2 has 1)
    ├── x3 = 0:  0 = 0                   x2 is free
    │            → solution {x1: 1, x2: None, x3: 0}                     (2 augmentations)
    └── x3 = 1:  1 + x2 = 0              x2 = 1
                 → solution {x1: 1, x2: 1, x3: 1}                        (1 augmentation)
```

The code finds the same three solutions:

```pycon
>>> dga.set_augmentations(decompress=False)
>>> dga.augmentations_compressed
[{{1}: 0, {2}: None, {3}: 1}, {{3}: 0, {1}: 1, {2}: None}, {{3}: 1, {1}: 1, {2}: 1}]
>>> dga.n_augs                                 # each None counts 2 ways
5

```

The order of the keys does not matter, but it is not the order of the tree either. Each node lists the value it
was given first, then its ancestors' values, then the values it finds itself. So in the second solution `{3}`
(chosen last) comes before `{1}`, and the free `{2}` comes at the end.

### Decompressing

`decompress_augmentations` calls `polynomials.expand_zero_set_from_unset`, which replaces each `None` by every
element of $`\mathbb{Z}/p`$ in turn. The result is a list of dictionaries from the original (non-commuting)
generators to $`\mathbb{Z}/p`$:

```pycon
>>> dga.decompress_augmentations()
>>> for aug in dga.augmentations:
...     print({str(g): aug[g] for g in sorted(aug, key=str)})
{'{1}': 0, '{2}': 1, '{3}': 1}
{'{1}': 0, '{2}': 0, '{3}': 1}
{'{1}': 1, '{2}': 1, '{3}': 0}
{'{1}': 1, '{2}': 0, '{3}': 0}
{'{1}': 1, '{2}': 1, '{3}': 1}

```

Check one by hand: for the last, `1 + 1 + 1 + 1·1·1 = 4 = 0` mod 2. You can check that the other 3 assignments
of `x1, x2, x3` are not solutions.

![The cube of the 8 points (x1, x2, x3) in (Z/2)^3, with axes x1, x2, x3. The 5 augmentations, (0, 0, 1), (0, 1, 1), (1, 0, 0), (1, 1, 0) and (1, 1, 1), are filled dots; the 3 non-solutions, (0, 0, 0), (0, 1, 0) and (1, 0, 1), are open dots. The compressed solution {x1: 0, x2: None, x3: 1} is drawn as a thick blue edge from (0, 0, 1) to (0, 1, 1), parallel to the x2 axis; {x1: 1, x2: None, x3: 0} as a thick orange edge from (1, 0, 0) to (1, 1, 0); {x1: 1, x2: 1, x3: 1} as a purple ring around the single point (1, 1, 1)](figures/trefoil_aug_cube.svg)

*The 5 augmentations among the 8 points of $`(\mathbb{Z}/2)^3`$. A compressed solution with a free `x2` is an
edge along the `x2` axis, which holds 2 augmentations; the third solution is one point.*

## Step 11: Linearized and bilinearized homology

* **Runs:** `DGA.set_all_bilin` (`algebra/dga.py`, `algebra/bilinearized.py`, `algebra/linear.py`, `algebra/complexes.py`)
* **Input:** the augmentations
* **Output:** `dga.bilin_polys`, one Poincaré polynomial for each ordered pair of augmentations

### The bilinearized differential

Given two augmentations $`\varepsilon_1`$ and $`\varepsilon_2`$, the **bilinearized differential** keeps only the
part of `d` that is linear in the generators. Each monomial `x_1 x_2 ... x_n` in `d(g)` becomes

```
Σ_i  ε1(x_1 ... x_{i-1}) · x_i · ε2(x_{i+1} ... x_n),
```

and constants are dropped. This is `Differential.bilinearize` (`algebra/linear.py`), which
`DGA.get_bilin_differential` calls on each specialized differential. When $`\varepsilon_1 = \varepsilon_2`$ this
is the linearized differential.

**A hand check.** Take the first augmentation, `ε = (x1, x2, x3) = (0, 1, 1)`, and
`d{4} = 1 + {1} + {3} + {1}{2}{3}` over $`\mathbb{Z}/2`$.

* The constant 1 goes.
* `{1}` and `{3}` stay.
* The cubic term gives `{1}·ε({2})ε({3}) + ε({1})·{2}·ε({3}) + ε({1})ε({2})·{3} = {1} + 0 + 0`.

So the linear part is `{1} + {3} + {1} = {3}`.

```pycon
>>> aug = dga.augmentations[0]
>>> for g, d in dga.get_bilin_differential(aug, aug).items():
...     print(g, '->', d)
{1} -> 0
{2} -> 0
{3} -> 0
{4} -> {3}
{5} -> {3}

```

### Homology from a matrix

A `ChainComplex` (`algebra/complexes.py`) built from this linear differential gives the homology. For each
degree `i`, `ChainComplex._set_matrices` uses `LinearMap` to write `d` from degree `i` to degree `i - 1` as a
matrix over $`\mathbb{Z}/p`$:

* its columns are the degree-`i` generators, sorted by name;
* its rows are the degree-`(i - 1)` generators.

Here `d` from degree 1 to degree 0 has columns `{4}, {5}` and rows `{1}, {2}, {3}`:

```pycon
>>> from legendrian_links.algebra.complexes import ChainComplex
>>> cx = ChainComplex(gradings=dga.gradings, differentials=dga.get_bilin_differential(aug, aug), coeff_mod=2)
>>> cx.ranks
{0: 3, 1: 2}
>>> cx.matrices[1].values.tolist()
[[0, 0], [0, 0], [1, 1]]

```

The matrix has rank 1, and there are no generators in degree 2. So:

* in degree 1 the homology is the kernel, of dimension 2 - 1 = 1;
* in degree 0 the homology has dimension 3 - 1 = 2.

![Two panels over Z/2, each with {4} and {5} in a top row (degree 1) and {1}, {2}, {3} in a bottom row (degree 0), and an orange arrow for each nonzero entry of the matrix of d. Left, (aug 0, aug 0), linearized, with ε1 = ε2 = (0, 1, 1): arrows {4} → {3} and {5} → {3}, so d{4} = {3}, d{5} = {3}, rank 1; the sum {4} + {5} is ringed in green as the surviving class in degree 1, and {1} and {2} are ringed in degree 0; Poincaré polynomial q + 2. Right, (aug 0, aug 1), bilinearized, with ε1 = (0, 1, 1), ε2 = (0, 0, 1): arrows {4} → {1}, {4} → {3} and {5} → {3}, so d{4} = {1} + {3}, d{5} = {3}, rank 2; only {2} is ringed; Poincaré polynomial 1](figures/trefoil_linearized_complex.svg)

*The complex for `(aug 0, aug 0)`, computed above, beside the one for `(aug 0, aug 1)`, computed at the end of
this step. Each arrow is a `1` in the matrix of `d`; the green rings are the classes that survive in homology.*

`ChainComplex.poincare_poly` puts this together as $`\sum_i \dim H_i \cdot q^i`$:

```pycon
>>> cx.poincare_poly()
q + 2

```

(The variable is `q`, not `t`, so that it is not confused with the base point variable `t_0`.)

### The fast path for one pair

`DGA.bilin_poincare_poly` gives the same polynomial and skips the sympy expressions:

1. It keeps each differential as a list of words (`DGA.differential_words`). For example, `d{4}` is
   `1 + {1} + {3} + {1}{2}{3}`, so its words are `({1},)`, `({3},)` and `({1}, {2}, {3})`.
2. It applies the formula above with integers.
3. It finds the ranks by sparse elimination (`complexes.sparse_poincare_poly`).

```pycon
>>> dga.bilin_poincare_poly(aug, aug)
q + 2

```

### All pairs of augmentations

`set_all_bilin` computes this for every ordered pair of augmentations, 5 × 5 = 25 pairs, many pairs at a time
(`algebra/bilinearized.py`), and stores the results in `dga.bilin_polys[(i, j)]`. The linearized polynomials are the
ones with `i = j`. Two lists collect the distinct polynomials, sorted by their written form:

* `lin_poly_list` from the pairs `(ε, ε)`;
* `bilin_poly_list` from all pairs, the diagonal included. That is why `[1, q + 2]` contains the linearized
  `q + 2`.

```pycon
>>> dga.set_all_bilin()
>>> dga.lin_poly_list, dga.bilin_poly_list
([q + 2], [1, q + 2])
>>> dga.bilin_polys[(0, 0)], dga.bilin_polys[(0, 1)]
(q + 2, 1)

```

Every linearized polynomial is `q + 2`. This is Chekanov's linearized polynomial for this trefoil, written
$`t + 2`$ in his notation (Chekanov, *Differential algebra of Legendrian links*, Invent. Math. 150 (2002)). Melvin
and Shrestha ([arXiv:math/0411206](https://arxiv.org/abs/math/0411206)) note that all 5 augmentations give it.
All 20 ordered pairs of different augmentations give bilinearized polynomial `1`. So the 5 × 5 table of
`dga.bilin_polys[(i, j)]` has `q + 2` on the diagonal and `1` everywhere else:

| `(i, j)` | `j = 0` | `j = 1` | `j = 2` | `j = 3` | `j = 4` |
|---|---|---|---|---|---|
| `i = 0` | `q + 2` | `1` | `1` | `1` | `1` |
| `i = 1` | `1` | `q + 2` | `1` | `1` | `1` |
| `i = 2` | `1` | `1` | `q + 2` | `1` | `1` |
| `i = 3` | `1` | `1` | `1` | `q + 2` | `1` |
| `i = 4` | `1` | `1` | `1` | `1` | `q + 2` |

For example, for `(ε1, ε2) = (aug 0, aug 1)` the differential has rank 2, which leaves one generator of homology,
in degree 0:

```pycon
>>> for g, d in dga.get_bilin_differential(dga.augmentations[0], dga.augmentations[1]).items():
...     print(g, '->', d)
{1} -> 0
{2} -> 0
{3} -> 0
{4} -> {1} + {3}
{5} -> {3}

```

---

## The same computation over Z/3

Nothing changes until step 8, where the coefficients become $`\mathbb{Z}/3`$. With `t_0 = -1`, `d{4}` and
`d{5}` still give the same equation, `1 + 2x1 + 2x3 + 2x1x2x3 = 0`. The search now branches three ways.

*From here on, `pd.lch_dga` is over Z/3.*

```pycon
>>> pd.set_lch(coeff_mod=3)
>>> pd.lch_dga.aug_polys
[2*{1}*{2}*{3} + 2*{1} + 2*{3} + 1]
>>> pd.lch_dga.augmentations_compressed
[{{1}: 0, {2}: None, {3}: 1}, {{3}: 0, {1}: 1, {2}: None}, {{3}: 1, {1}: 1, {2}: 2}, {{3}: 2, {1}: 1, {2}: 2}, {{3}: 1, {1}: 2, {2}: 2}, {{3}: 2, {1}: 2, {2}: 0}]
>>> pd.lch_dga.n_augs, pd.lch_dga.lin_poly_list
(10, [q + 2])

```

Two of the six solutions have a free unknown, so there are 3 + 3 + 1 + 1 + 1 + 1 = 10 augmentations. Each
still has linearized polynomial `q + 2`.

![The search tree over Z/3. The root holds 1 + 2x1 + 2x3 + 2x1 x2 x3 = 0; the search scales it by 2 to 2 + x1 + x3 + x1 x2 x3 and branches on x1, which ties with x3. The edge x1 = 0 leads to a leaf, 2 + x3 = 0: affine, so x3 = 1, and x2 is free; solution {x1: 0, x2: None, x3: 1}, 3 augmentations. The edge x1 = 1 leads to x3 + x2 x3 = 0, which branches on x3. Its edge x3 = 0 leads to 0 = 0, x2 free; solution {x1: 1, x2: None, x3: 0}, 3 augmentations. Its edge x3 = 1 leads to 1 + x2 = 0, so x2 = 2; solution {x1: 1, x2: 2, x3: 1}. Its edge x3 = 2 leads to 2 + 2x2 = 0, so x2 = 2; solution {x1: 1, x2: 2, x3: 2}. The edge x1 = 2 leads to 1 + x3 + 2x2 x3 = 0, which also branches on x3. Its edge x3 = 0 leads to 1 = 0, a nonzero constant, so no solution, drawn as a grey dashed box. Its edge x3 = 1 leads to 2 + 2x2 = 0, so x2 = 2; solution {x1: 2, x2: 2, x3: 1}. Its edge x3 = 2 leads to x2 = 0; solution {x1: 2, x2: 0, x3: 2}. Each of the last four solutions is 1 augmentation. A line below: 6 compressed solutions, 3 + 3 + 1 + 1 + 1 + 1 = 10 augmentations over Z/3](figures/trefoil_search_tree_z3.svg)

*The same search over Z/3, drawn like [the tree over Z/2](#the-search-tree-for-the-trefoil). Each node now has
three children, and one branch, `x1 = 2, x3 = 0`, ends in `1 = 0` with no solution. The leaves are the six
solutions above, in the same order.*

### What `t = 1` would have done

At `t_0 = 1`:

* `d{4}` becomes `1 + {1} + {3} + {1}{2}{3}`;
* `d{5}` is `1 - {1} - {3} - {3}{2}{1}`.

After the symbols commute, the two equations add up to `2 = 0`, which has no solution mod 3. You can see this by
building a DGA from the same differentials with `coefficient_subs={t_0: 1}`:

```pycon
>>> from legendrian_links import algebra
>>> dga3 = pd.lch_dga
>>> at_1 = algebra.DGA(gradings=dga3.gradings, differentials=dga3.differentials, coeff_mod=3,
...                    coefficient_subs={pd.t_symbols[0]: 1}, lazy_bilin=True)
>>> at_1.aug_polys
[{1}*{2}*{3} + {1} + {3} + 1, 2*{1}*{2}*{3} + 2*{1} + 2*{3} + 1]
>>> at_1.n_augs
0

```

## Exercises

1. **By hand.** Using the differential in step 7, list all 8 maps `{1}, {2}, {3} → Z/2` and check which 5 are
   augmentations.

   <details><summary>Answer</summary>

   The equation is `1 + x1 + x3 + x1 x2 x3 = 0`. Its solutions `(x1, x2, x3)` are `(1, 0, 0)`, `(0, 0, 1)`,
   `(1, 1, 0)`, `(0, 1, 1)` and `(1, 1, 1)`. The other three, `(0, 0, 0)`, `(0, 1, 0)` and `(1, 0, 1)`, give 1.

   </details>
2. **The trefoil over Z/5.** Run `pd.set_lch(coeff_mod=5)`. How many augmentations do you get? The counts over
   Z/2 and Z/3 were 5 and 10. Guess a formula in `p`, and check it against the result.

   <details><summary>Answer</summary>

   You get 26. In general the count is $`p^2 + 1`$: 5, 10, 26 and 50 for $`p`$ = 2, 3, 5 and 7. This is the ruling
   polynomial $`z^2 + 2`$ (one ruling with 3 switches, two with 1) at $`z = p^{1/2} - p^{-1/2}`$, times $`p`$
   ([Henry and Rutherford](https://arxiv.org/abs/1308.4662), Theorem 1.1).

   </details>
3. **Disk 2.** Draw disk 2 from step 6 on the straight-segment figure of step 1: it has corners `'d'` at `{1}`,
   `{2}`, `{3}` and `'r'` at `{4}`. Which line segments form its top and bottom boundary?

   <details><summary>Answer</summary>

   Top: `[[0, 0.5], [1, 0]]`, `[[1, 0], [2, 0]]`, `[[2, 0], [3, 0]]`, `[[3, 0], [4, 0]]` and `[[4, 0], [5, 1]]`.
   Bottom: `[[0, 0.5], [1, 1]]`, `[[1, 1], [2, 2]]`, `[[2, 1], [3, 2]]`, `[[3, 1], [4, 2]]` and
   `[[4, 1], [5, 0]]`. The bottom turns at the `'d'` corners `{1}`, `{2}` and `{3}`, and the disk ends at `{4}`.

   </details>
4. **Where the base point is.** The base point is on the first segment the code finds. Read
   `get_lch_disk_t_monomial` and explain why disks 3, 4 and 5 get no power of `t_0`.

   <details><summary>Answer</summary>

   The base point is on `[[0, 0.5], [1, 0]]`, the upper branch of the upper left cusp. Disks 3, 4 and 5 start in
   column 0 at the lower left cusp, between heights 2 and 3, so their boundary never runs along that segment.
   `get_disk_base_point_exponents`, which `get_lch_disk_t_monomial` calls, looks only at the top and bottom
   segments of the first disk segment.

   </details>
5. **The figure eight knot.** The knot `4_1` in `src/legendrian_links/data/links.json` is
   `PlatDiagram(n_strands=4, front_crossings=[1, 2, 2, 0, 0, 1, 1])`, with tb = -3. Repeat
   [the short version](#the-short-version) and [Over Z/3](#the-same-computation-over-z3) for it. Over Z/2 the
   code finds 2 augmentations, each with linearized polynomial `2q + 1/q`. How many generators does its LCH DGA
   have in each degree? Compare with `2q + 1/q`: what are the ranks of the differential?

   <details><summary>Answer</summary>

   9 generators (7 front crossings and 2 right cusps): 2 in degree -1, 3 in degree 0 and 4 in degree 1. The Euler
   characteristic is -2 + 3 - 4 = -3 = tb. Comparing with `2q + 1/q`, the differential has rank 1 from degree 0
   to degree -1, and rank 2 from degree 1 to degree 0.

   </details>

## Summary

The trefoil goes through eleven steps, six in the `PlatDiagram` constructor and five in `set_lch`. The
[table of the eleven steps](#the-eleven-steps) near the top gives each step's function, file, input and output
for the trefoil.

## References

- R. Avdek, *Simplified SFT moduli spaces for Legendrian links*, J. Symplectic Geom. 21 (2023),
  [arXiv:2104.00505](https://arxiv.org/abs/2104.00505). Theorem 6.6, Lemma 6.8 and Proposition 6.9 (step 6).
- Yu. Chekanov, *Differential algebra of Legendrian links*, Invent. Math. 150 (2002). The linearized polynomial
  `q + 2` (step 11).
- J. Etnyre and L. Ng, *Legendrian contact homology in R^3*, [arXiv:1811.10966](https://arxiv.org/abs/1811.10966).
  Section 3.1, Figures 3 and 4, and Example 3.6 (steps 3, 6 and 7).
- M. Henry and D. Rutherford, *Ruling polynomials and augmentations over finite fields*,
  [arXiv:1308.4662](https://arxiv.org/abs/1308.4662). Theorem 1.1 (exercise 2).
- C. Leverson, *Augmentations and rulings of Legendrian knots*, [arXiv:1403.4982](https://arxiv.org/abs/1403.4982).
  Theorem 3.1 (step 8).
- P. Melvin and S. Shrestha, *The nonuniqueness of Chekanov polynomials of Legendrian knots*, Geom. Topol. 9
  (2005), [arXiv:math/0411206](https://arxiv.org/abs/math/0411206). All five augmentations give `q + 2` (step 11).
- L. Ng, *Computable Legendrian invariants*, Topology 42 (2003),
  [arXiv:math/0011265](https://arxiv.org/abs/math/0011265). The resolution, section 2; the rotation number,
  section 2.2; disks of simple fronts, section 2.3 (steps 1, 3, 4 and 6).
- L. Ng, D. Rutherford, V. Shende, S. Sivek and E. Zaslow (NRSSZ), *Augmentations are sheaves*, Geom. Topol. 24
  (2020), [arXiv:1502.04939](https://arxiv.org/abs/1502.04939). The over-strand at a resolved crossing, section
  2.2.2 (step 3).
