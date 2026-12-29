# Diagrams, gradings and disks

[Documentation](../README.md) · [How the code works](../code_explanation.md) · Next: [Comparing Legendrian knots](comparing_knots.md)

Papers that the text names without a link are in the [references](reference.md#15-references).

- [2. Legendrian links and plat diagrams](#2-legendrian-links-and-plat-diagrams)
    - [2.1 Fronts, Lagrangian projections and Reeb chords](#21-fronts-lagrangian-projections-and-reeb-chords)
    - [2.2 Plat diagrams](#22-plat-diagrams)
    - [2.3 From the front to the Lagrangian projection: Ng's resolution](#23-from-the-front-to-the-lagrangian-projection-ngs-resolution)
    - [2.4 Orientations and base points](#24-orientations-and-base-points)
    - [2.5 n-copies](#25-n-copies)
    - [2.6 Grid diagrams as input](#26-grid-diagrams-as-input)
- [3. Maslov potentials and gradings](#3-maslov-potentials-and-gradings)
    - [3.1 The Maslov potential](#31-the-maslov-potential)
    - [3.2 Gradings of chords](#32-gradings-of-chords)
- [4. Disks](#4-disks)
    - [4.1 What is counted](#41-what-is-counted)
    - [4.2 Slicing disks into columns](#42-slicing-disks-into-columns)
    - [4.3 The search](#43-the-search)

The examples on this page share one Python session. It starts with these lines, which also switch off the log
messages:

```pycon
>>> import logging
>>> logging.disable(logging.CRITICAL)
>>> import legendrian_links as ll

```

## 2. Legendrian links and plat diagrams

### 2.1 Fronts, Lagrangian projections and Reeb chords

The standard contact structure on $`\mathbb{R}^3`$ is the plane field $`\xi = \ker(dz - y\,dx)`$. A *Legendrian link* is a link that is
everywhere tangent to $`\xi`$. There are two useful ways to draw one (see section 2 of Etnyre and Ng's survey).

- The **front projection** forgets $`y`$ and draws the link in the $`(x, z)`$ plane. Because $`dz - y\,dx = 0`$ along the
  link, $`y = dz/dx`$ is the slope of the front, so the front determines the link. A front has no vertical tangents.
  It has cusps instead, and at a crossing the strand with the smaller slope is in front.
- The **Lagrangian projection** forgets $`z`$ and draws the link in the $`(x, y)`$ plane. Here $`z`$ can be recovered by
  integrating $`y\,dx`$, so again the drawing determines the link (up to translation in $`z`$).

A *Reeb chord* is a segment parallel to the $`z`$ axis that starts and ends on the link. Reeb chords are exactly the
crossings of the Lagrangian projection, since a crossing there is a pair of points with the same $`x`$ and $`y`$ and
different $`z`$. Reeb chords are the generators of Legendrian contact homology.

Three classical invariants appear everywhere in the code.

- The **Thurston–Bennequin number** $`tb`$ of a component is the writhe of its Lagrangian projection, the signed count
  of its self crossings.
- The **rotation number** $`\mathrm{rot}`$ of a component is the winding number of its Lagrangian projection. It can
  be read off a front from its cusps.
- The **linking number** of two components is half the signed count of the crossings between them.

### 2.2 Plat diagrams

The code describes every Legendrian link by a front of a special kind, a *plat*. A plat on `n_strands` strands
(an even number, except with 1-handles, [section 8](contact_homology.md#8-links-in-connected-sums-of-s1-x-s2-1-handles)) looks like this:

- At the left, the strands are paired by left cusps: strands 0 and 1, strands 2 and 3, and so on.
- In the middle, there is a sequence of crossings. The entry $`k`$ of `front_crossings` means "strands $`k`$ and $`k + 1`$
  cross".
- At the right, the strands are paired again by right cusps, in the same way.

![The front of the trefoil plat front_crossings = [1, 1, 1], with strands 0 to 3 and crossing positions 0, 1, 2 marked, and its resolved diagram with chords {1} to {5} and the base point t0](../figures/plat_anatomy.svg)

*Left: the front of `PlatDiagram(n_strands=4, front_crossings=[1, 1, 1])`, the right-handed trefoil. The positions
0, 1, 2 beside the front are the possible entries of `front_crossings`; each entry is one crossing, read from left to
right. Right: its resolved diagram (section 2.3), with chords `{1}` to `{5}` named by their column and the base
point `t0` (section 2.4).*

Strands are numbered from the top, so strand 0 is the highest. The code calls the height of a strand $`y`$, even
though it is the $`z`$ direction of the front (section 2.3 lists the senses of $`y`$). Here is the front of
`PlatDiagram(n_strands=4, front_crossings=[1, 1])`, on the left. Strands 1 and 2 cross twice:

![The front of the Hopf link plat and its resolved diagram](../figures/hopf_front_and_resolution.svg)

*Left: the front of `PlatDiagram(n_strands=4, front_crossings=[1, 1])`, one color per component. Right: the same
link after Ng's resolution (section 2.3). The resolved diagram has chords `{1}` to `{4}`, named by their column; at
each crossing the strand with the larger $`z`$ coordinate passes over. The small arrows show the orientation and the
red dots are the base points `t0` and `t1` (section 2.4).*

This is the Hopf link: strands 0 and 1 form one unknot, strands 2 and 3 form another, and the two crossings link
them. Every Legendrian link in $`\mathbb{R}^3`$ is Legendrian isotopic to one with a front of this form: Legendrian
Reidemeister II moves push all left cusps to the far left and all right cusps to the far right (Sabloff,
*Augmentations and rulings of Legendrian knots*, section 2.1; compare Ng's simple fronts below). So nothing is lost by
restricting to plats.

Why plats? There are two reasons.

1. **They are easy to store and to generate.** A plat is a pair `(n_strands, front_crossings)`, so links can be
   listed in `data/links.json`, typed into a URL in the web app, and produced by programs.
2. **They make the holomorphic disks combinatorial.** This is the main reason. In the Lagrangian projection of a
   plat (built as in the next section), every disk that counts in the differential is swept out from left to right
   by vertical segments, so it can be cut into vertical slices, one per column of the diagram. Section 4 explains
   how the code uses this to find every disk by a search through a graph. Avdek's
   [*Simplified SFT moduli spaces for Legendrian links*](https://arxiv.org/abs/2104.00505), which [Describing a link](../describing_links.md) links,
   proves (Theorem 1.2) that after the resolution of a plat every rigid holomorphic disk, the kind LCH and the PDA
   count, has one or two positive corners, projects to an embedded polygon, and is one of finitely many.

**Plats are simple fronts.** Ng calls a front *simple* when it is smoothly isotopic to a front whose right cusps all
have the same $`x`$ coordinate, and shows that every Legendrian link has a simple front
([Ng, *Computable Legendrian invariants*](https://arxiv.org/abs/math/0011265)). For a simple front, Ng shows that the
disks counted by the differential can be read off the front: each one starts at a crossing or a right cusp and runs
to the left until it reaches a left cusp. A plat is a simple front that also has all of its left cusps at the same
$`x`$ coordinate. The search of section 4 is a systematic way of listing these disks.

### 2.3 From the front to the Lagrangian projection: Ng's resolution

The computation never uses a picture of the front. From the list of crossings the code builds directly a diagram that is
isotopic to the Lagrangian projection, using Ng's *resolution* (described in the same paper of Ng, and in section 2 of Etnyre and Ng's survey):

- each crossing of the front becomes a crossing of the Lagrangian diagram;
- each left cusp is smoothed out;
- each right cusp is replaced by a small loop, which adds one crossing.

So the Reeb chords of a plat are its front crossings and one extra chord for each right cusp (with 1-handles, also
the half twist crossings of [section 8](contact_homology.md#8-links-in-connected-sums-of-s1-x-s2-1-handles)).

The code lays the resolved diagram out in columns:

- column `x = 0` holds the left cusps;
- then each crossing gets a column of its own: first the front crossings in order, then the half twist crossings of
  the 1-handles, if any ([section 8](contact_homology.md#8-links-in-connected-sums-of-s1-x-s2-1-handles)), then the crossings from the right cusps;
- the last column holds the right ends of the loops.

In each column, every strand is a straight *line segment* from `(x, y_left)` to `(x + 1, y_right)`, and two segments
cross when they swap heights. `PlatDiagram._set_line_segments` builds these segments and `PlatDiagram._set_chords`
finds the crossings.

The standard unknot shows both rules. Its front is an eye with one left cusp and one right cusp. The left cusp
becomes a smooth turn, and the right cusp becomes a loop with one crossing, the chord `{1}`:

![The front of the standard unknot and its resolution](../figures/unknot_resolution.svg)

The figures on these pages draw each line segment as a smooth curve, so that they look like the usual pictures.
The code only needs the endpoints.

**One extra kind of disk.** The loop adds a disk that the front does not show. The inside of the loop is a disk
whose only corner is the loop's crossing, at the disk's left end. So each right cusp chord gets the constant term 1.
A disk on the other side of the crossing can give a second one when it has no negative corners, as in the unknot's
$`\partial a = 1 + t^{-1}`$ ([section 5.3](contact_homology.md#53-the-variables-t_j)).

For the Hopf link (the right half of the figure in section 2.2), the two front crossings are chords 1 and 2, and the
two right cusps give chords 3 and 4:

```pycon
>>> hopf = ll.PlatDiagram(n_strands=4, front_crossings=[1, 1])
>>> [(c.x, c.y, c.sign, c.bottom_line_segment.knot_label, c.top_line_segment.knot_label) for c in hopf.chords]
[(1, 1, -1, 1, 0), (2, 1, -1, 0, 1), (3, 0, -1, 0, 0), (4, 2, -1, 1, 1)]

```

Each tuple is `(x, y, sign, component of the bottom strand, component of the top strand)`.

- **Line segments.** A chord is made of two line segments that swap places in its column: `top_line_segment` enters
  the column at height $`y`$ and leaves at $`y + 1`$, and `bottom_line_segment` does the opposite.
- **Components.** The code walks each component once (`_label_line_segments`) to give every segment a component
  number and an orientation, so each chord knows which components it joins. Chords 1 and 2 join the two components
  (they are *mixed*). Chords 3 and 4 have both ends on one component (they are *pure*).
- **Sign.** The sign of a crossing is $`+1`$ when its two strands point the same way in $`x`$ (both left to right or
  both right to left) and $`-1`$ otherwise. This is the writhe sign of the crossing.
  - On front crossings it is the front's writhe sign (Ng, section 2.5).
  - The crossing of each right cusp's loop always has sign $`-1`$.
  - So the signed count of a component's self crossings is $`w - c/2 = tb`$, where $`w`$ is the writhe of its front
    and $`c`$ its number of cusps.

From this, `_set_knots` and `_set_linking_matrix` compute the classical invariants:

```pycon
>>> [(k['tb'], k['rot']) for k in hopf.knots]
[(-1, 0), (-1, 0)]
>>> hopf.linking_matrix[(0, 1)]
-1

```

Each component is a standard unknot with $`tb = -1`$ (its only self crossing is the one from its right cusp, with sign
$`-1`$), and the two mixed crossings of sign $`-1`$ give linking number $`-1`$.

**Coordinates and names in the code.** A few words are used in more than one sense, so here they are in one place
([section 13](reference.md#13-conventions-in-one-place) has the full list).

- **$`y`$** means three things. In the mathematics (section 2.1) it is the coordinate of $`\mathbb{R}^3`$ that the front
  forgets, the slope $`dz/dx`$. In the code it is the height of a strand in the drawing, a strand number that starts
  at 0 at the top and grows downwards. On the front that height stands for $`z`$, and on the resolved diagram it is
  the vertical coordinate of the drawing, which Ng's resolution makes look like the front. `Chord.y` is the number of
  the upper of the two strands that cross.
- **Columns.** Column $`x`$ is the strip from `x` to `x + 1`, where every line segment starts at `x_left = x`. Column 0
  also holds the 1-handle strands ([section 8](contact_homology.md#8-links-in-connected-sums-of-s1-x-s2-1-handles)). A chord is named `{x}` after its column, so chord numbers start at 1.
- **Top and bottom of a chord.** `top_line_segment` and `bottom_line_segment` are the upper and lower ends of the
  Reeb chord, the strands with the larger and the smaller $`z`$ there. In the drawing the top segment is the higher
  one on the left of the column, but it goes down across the crossing and is the lower one on the right, so "top"
  is not a position in the picture. For a chord, $`\mathrm{top}`$ and $`\mathrm{bottom}`$ also name the components of these two
  ends (sections [9](planar_diagram_algebra.md#9-the-planar-diagram-algebra-rsft-in-the-code) and [11](surgery.md#11-contact-homology-after-legendrian-surgery)).

### 2.4 Orientations and base points

**Orientation.** The code orients each component so that it starts out going left to right along its first segment,
its topmost segment in column 0, unless the `orientation_flips` argument says otherwise.

**Base points.** The code also puts one *base point* on each component. It lies on that same column 0 segment, at
its right end ($`x = 1`$), so it is never at a crossing or in a 1-handle. Base points are where

- the variables $`t_j`$ of the LCH DGA are counted ([section 5.3](contact_homology.md#53-the-variables-t_j)), and
- the Maslov potential is allowed to jump (section 3).

The web app draws the base points as dots labeled $`t_j`$. Moving a base point changes the DGA only by replacing some
generators $`a`$ by $`t^{\pm 1} a`$, so where the code puts it is a choice of convention, not of invariant.

### 2.5 n-copies

The *n-copy* of a Legendrian link is the link made of $`n`$ copies of it. The code builds the *front* n-copy of Ng,
Rutherford, Shende, Sivek and Zaslow ([arXiv:1502.04939](https://arxiv.org/abs/1502.04939), section 4.1; *NRSSZ*
below):

- take $`n`$ copies of the plat's front, each translated a little in the $`z`$ direction (copy 1 on top);
- resolve the result as in section 2.3.

No Morse function is used. The cusps of different copies cross, which gives the triangles below.

**Why n-copies matter.** In the code, n-copies are test cases with many components: the PDA examples of [section 9](planar_diagram_algebra.md#9-the-planar-diagram-algebra-rsft-in-the-code)
use them a lot. In the theory they also give the augmentation category of [section 6.6](augmentation_category.md#66-the-augmentation-category). NRSSZ allow two kinds of
copies (section 4.1): this front n-copy (their section 4.2.1) and a Lagrangian n-copy perturbed by a Morse function.
For a plat both give the same category up to $`A_\infty`$ equivalence (their Theorem 4.20 and Proposition 4.23).

- With augmentations $`\varepsilon_1, \varepsilon_2`$ on copies 1 and 2 of the front 2-copy,
  $`\mathrm{Hom}_+(\varepsilon_1, \varepsilon_2)`$ is spanned by the duals of the mixed chords whose upper end is on
  copy 1: the front crossings and the crossings at the left cusps (their Definition 4.3 and section 4.2.1).
- The mixed chords in the other direction, among them the crossings at the right cusps, give
  $`\mathrm{Hom}_-(\varepsilon_2, \varepsilon_1)`$.
- An exact triangle and a duality tie $`\mathrm{Hom}_+`$ to bilinearized homology (their Theorem 1.2; [section 6.6](augmentation_category.md#66-the-augmentation-category)).

The code never reads $`\mathrm{Hom}_+`$ from the 2-copy; [section 6.6](augmentation_category.md#66-the-augmentation-category) builds it from the knot's DGA. The two agree
where they were compared: on the trefoil, $`m(8_{21})`$ and $`4_1`$ over $`\mathbb{F}_2`$ or $`\mathbb{F}_3`$, the
homology of those mixed chords, linearized with $`\varepsilon_1`$ on copy 1 and $`\varepsilon_2`$ on copy 2, has in
degree $`k - 1`$ the dimension of $`H^k \mathrm{Hom}_+(\varepsilon_1, \varepsilon_2)`$ from `cohomology_dimensions`.

`PlatDiagram(..., n_copy=n)` replaces the diagram by a plat for its n-copy before doing anything else
(`copy_front_crossings`):

- every strand becomes $`n`$ parallel strands;
- every front crossing becomes the $`n^2`$ crossings of two bundles of strands crossing each other;
- every left or right cusp adds the $`n(n-1)/2`$ crossings of a triangle of strands, which twist the copies past each
  other.

With 1-handles `n_copy` raises `ValueError`: the code copies only strands that close up with cusps, and a handle would
need $`n`$ times as many strands.

For example, the 2-copy of the standard unknot has four strands and the front crossings `[1, 1]`:

```pycon
>>> unknot_2_copy = ll.PlatDiagram(n_strands=2, front_crossings=[], n_copy=2)
>>> unknot_2_copy.n_strands, unknot_2_copy.front_crossings
(4, [1, 1])

```

That is exactly the plat of the Hopf link above: the 2-copy of the unknot is the Hopf link. The 2-copy of the trefoil
has 8 strands and 16 front crossings.

### 2.6 Grid diagrams as input

Many tables of Legendrian links, such as Chongchitmate and Ng's atlas, draw each link as a *grid diagram* rather than
as a plat. A grid diagram is an $`n \times n`$ grid in which every row and every column holds exactly two corners of the
link, joined by a horizontal or a vertical segment, and at each crossing the vertical segment passes over the
horizontal one. `PlatDiagram.from_grid` (in `grid_diagrams.py`) turns a grid into a plat, so everything else on these pages applies to it.

There are two ways to write a grid, and `from_grid` takes both.

- As `X` and `O`: entry $`i`$ is the row of the X (or of the O) in column $`i`$, numbered from 1 with rows counted from
  the bottom. This is how the atlas and gridlink write grids.
- As `grid`: a list of components, each a list of corners `(column, row)` in order around the component, numbered from
  0 with rows counted from the top.

The conversion has two steps.

1. **From the grid to a front.** Rotating the grid $`45^\circ`$ counterclockwise gives a front.
   - A corner at `(column, row)` goes to the front point $`x = \text{column} + \text{row}`$,
     $`z = \text{column} - \text{row}`$. Here columns and rows are numbered from 0 and rows are counted from the top,
     as in the `grid` form (`from_grid` converts `X` and `O` to that form first).
   - Horizontal segments get slope $`+1`$ and vertical segments slope $`-1`$. So the vertical segment has the smaller
     slope and is in front, as the grid says.
   - Northwest corners become left cusps, southeast corners become right cusps, and the other corners are smoothed
     out.
2. **From the front to a plat.** `GridDiagram.to_plat` sweeps the front from left to right into a list of cusps and
   crossings.
   - It first slides each cusp past the events it does not touch.
   - Then it moves every left cusp to the far left and every right cusp to the far right by Legendrian Reidemeister
     II moves. Each time a cusp passes a strand, the move adds two crossings.
   - At the end it checks that the plat has the same $`tb`$ and linking numbers as the grid, and raises an error if
     not.

The atlas's first diagram of $`m(3_1)`$ becomes a plat on 4 strands with 7 crossings, with $`tb = 1`$. (In the atlas's
convention $`m(3_1)`$ is the right-handed trefoil.)

```pycon
>>> m3_1 = ll.PlatDiagram.from_grid(X=[5, 4, 3, 2, 1], O=[2, 1, 5, 4, 3])
>>> m3_1.n_strands, m3_1.front_crossings
(4, [1, 2, 0, 2, 0, 2, 1])
>>> [(k['tb'], k['rot']) for k in m3_1.knots]
[(1, 0)]

```

Because of the Reidemeister II moves, a plat made from a grid is usually larger than one drawn by hand. The Hopf link
on a $`4 \times 4`$ grid becomes a plat with 6 crossings instead of the 2 of section 2.2. Each component is again an
unknot with $`tb = -1`$ and $`\mathrm{rot} = 0`$:

```pycon
>>> hopf_grid = ll.PlatDiagram.from_grid(grid=[[(0, 0), (2, 0), (2, 2), (0, 2)], [(1, 1), (3, 1), (3, 3), (1, 3)]])
>>> hopf_grid.n_strands, hopf_grid.front_crossings
(4, [1, 2, 0, 2, 2, 1])
>>> [(k['tb'], k['rot']) for k in hopf_grid.knots], hopf_grid.grid_diagram.linking_number()
([(-1, 0), (-1, 0)], 1)

```

The linking number is $`+1`$ here and $`-1`$ in section 2.3 because the two plats orient one component in opposite
directions (a grid's components are oriented along the order of their corners), and reversing one component changes
the sign.

**Where the grid goes.** The grid is kept as `pd.grid_diagram`, and other keyword arguments of `from_grid` are passed
on to `PlatDiagram`. The web app takes a grid in the URL arguments `grid_x` and `grid_o`, or `grid`, in place of
`n_strands` and `crossings`.

**Other rotations.** Not every table uses the same rotation. Grids from Petkova and Schwartz's atlas of arc index 10
turn the other way (northeast and southwest corners become cusps) and number rows and columns from 0. They are read
with the columns reversed, `PlatDiagram.from_grid(X=X[::-1], O=O[::-1], one_based=False)`. This gives the same
oriented Legendrian knot, since the two fronts differ by a rotation about the $`z`$ axis, which is contact isotopic to
the identity. The grid (`pd.grid_diagram`) has the $`tb`$ and signed rotation number listed in their atlas; the plat has
the same $`tb`$ and $`|\mathrm{rot}|`$, because the plat orients each component its own way.

**From a plat to a grid.** `pd.to_grid()` is the converse of `from_grid`. It gives a `GridDiagram` whose front is the
front of the plat, up to an isotopy of the plane that keeps it a front, so it uses no Reidemeister move. That every
Legendrian front can be turned into a grid is in Ozsváth, Szabó and Thurston
([arXiv:math/0611841v2](https://arxiv.org/abs/math/0611841v2), proof of Proposition 4.4): stretch the front until
nothing is steeper than $`45^\circ`$, approximate it by segments of slope $`+1`$ and $`-1`$, turn it by $`45^\circ`$ and
move the segments to consecutive integers. (Their cusps are the southwest and northeast corners, so they turn it the
other way.) `PlatSweep` in `grid_diagrams.py` is one explicit choice of the segments and their places. It reads the plat
from left to right. In the grid every strand then goes right along rows and down along columns, and the program keeps
the list of the strands from top to bottom, each on a column (V) or on a row (H).

- A new column is put directly to the left of the column of the nearest V strand above its place in the list, or at the
  far right if there is none. A new row is put directly above the row of the nearest H strand below its place, or at the
  very bottom if there is none.
- At a left cusp a new column and a new row meet in a northwest corner. The upper strand starts on the row, the lower
  one on the column.
- Before a crossing or a right cusp of strands $`i`$ and $`i + 1`$, strand $`i`$ turns onto a new column if it is not on
  one, and then strand $`i + 1`$ onto a new row if it is not on one. At a crossing this column crosses this row, and at
  a right cusp they end in a southeast corner.

Why this works: from bottom to top of the list, the columns of the V strands go from left to right and the rows of the H
strands go upwards. If a V strand is above an H strand in the list, nothing has yet been drawn at or beyond the point
where its column and that row meet, that is both to the right of or on the column and below or on the row. A new line is
put directly beside such lines, so it meets nothing that is drawn, and each step keeps both statements. So the grid has
the crossings and cusps of the plat and no others, in the same order along each strand, with the same strand over.

Every conversion is also checked, and raises `RuntimeError` if the check fails. The crossings and cusps of the grid must
be the expected points and no others. Along each component they must come in the same cyclic order and direction as in
the plat, over or under as there. And $`tb`$, $`\mathrm{rot}`$ and the linking numbers must agree. The grid has the
orientation of the plat, which `pd.grid_diagram` need not have. It need not be the smallest grid of the link. The figure
eight knot of the menu gives a grid of size 7:

```pycon
>>> k4_1_plat = ll.PlatDiagram(4, [1, 2, 2, 0, 0, 1, 1])
>>> k4_1_plat.to_grid().to_xo()
([6, 3, 5, 7, 2, 1, 4], [5, 7, 1, 4, 6, 3, 2])

```

**Whole tables.** Grid input is what made it possible to run the code over whole tables. `atlas.py` holds the 215
two-component links of Chongchitmate and Ng's link atlas, converted to plats, and the LCH of every one of them. The
[atlas write-up](../atlas_links.md) says what was found. The tests check the converted plats against data that does not
come from the converter ([section 12.5](architecture.md#125-tests)):

- the $`tb`$ numbers printed in the atlases;
- the Jones polynomials of the Knot Atlas;
- the $`tb`$ and rotation numbers listed by Petkova and Schwartz, for a sample of their 2,696 grids, or for all of
  them when their data file is given.

## 3. Maslov potentials and gradings

### 3.1 The Maslov potential

The generators of LCH are graded by integers, and the grading comes from a *Maslov potential*: a function $`\mu`$ that
assigns an integer to each strand of the front, away from the cusps, so that at every cusp the upper branch has
potential one more than the lower branch. Walking once around a component along its orientation, the potential comes
back changed by $`-2\,\mathrm{rot}`$, so for a component with $`\mathrm{rot} = 0`$ the potential is well defined.

**Capping paths.** Etnyre and Ng's survey defines the grading with paths along the link (section 3.1) and relates it to
the Maslov potential (Remark 3.4). A
*capping path* of a pure chord is a path along the link from one end of the chord to the other. The usual definition
of the grading counts how far the tangent line turns along it, and for a front this gives the same answer as the
difference of Maslov potentials. The code keeps capping paths as `CappingPath` objects, and the tests use them to
check the gradings.

**How the code computes $`\mu`$.** `PlatDiagram.assign_local_maslov_potentials` walks along each component from its
base point and adds or subtracts 1 at each cusp:

| Cusp | Walk turns downwards | Walk turns upwards |
|---|---|---|
| left cusp | subtract 1 | add 1 |
| right cusp (in the resolved diagram) | add 1 | subtract 1 |

At a left cusp, "turns downwards" means going from the upper branch to the lower one. The rule at a right cusp looks
reversed because the code walks the resolved diagram. The crossing of the loop of Ng's resolution swaps the two
branches just before the cusp, so a walk that turns downwards in the resolved diagram is going from the lower branch
of the front to the upper one.

![Three panels. A left cusp of the resolved diagram, with its upper branch labeled mu + 1 and its lower branch mu, as in the front: a walk that comes in along the upper branch and turns downwards goes from mu + 1 to mu, so it subtracts 1. A right cusp of the front, with the same labels. Its resolution, Ng's loop: the two branches cross before the turn, so the loop's upper branch carries the front's lower branch, mu, and its lower branch carries mu + 1; a walk that turns downwards there goes from mu to mu + 1, so it adds 1](../figures/maslov_cusp_rules.svg)

*The walks drawn with arrows turn downwards at the cusp. At the left cusp this subtracts 1, and at the right cusp of
the resolved diagram it adds 1, because the crossing of Ng's loop has swapped the branches.*

The walk follows the component's orientation. When it comes back to the start, the difference is the *Maslov
mismatch*, the change in the potential after one turn along the orientation, which equals $`-2\,\mathrm{rot}`$. The
code puts this jump at the base point. The mismatch is also the grading of the variable $`t_j`$ of that component
([section 5.3](contact_homology.md#53-the-variables-t_j)).

![The trefoil's resolved diagram with the Maslov potential of every line segment after parity normalization: 0 and -1 on the upper component pieces, down to -2 at the bottom, with the base point t0. Under each crossing is its grading: |{1}| = |{2}| = |{3}| = 0 and |{4}| = |{5}| = 1](../figures/trefoil_potentials.svg)

**Parity normalization.** A Maslov potential can be shifted by a constant on each component. The code uses this
freedom to make the parity of $`\mu`$ match the orientation (`_normalize_maslov_parity`):

- $`\mu`$ is even on strands oriented left to right, and
- odd on strands oriented right to left.

This matters for signs over the integers ([section 5.2](contact_homology.md#52-signs)).

- *Why it is always possible.* Each cusp reverses the direction of travel, and crossings and 1-handles do not. So a
  component passes an even number of cusps, its Maslov mismatch is even, and one shift by 1 fixes the parity of all
  its strands.
- *What it changes.* Only the gradings of chords (and handle generators) between different components, which depend
  on a choice anyway.

### 3.2 Gradings of chords

The grading of a chord $`c`$ is the difference of the Maslov potentials of its two strands,

```math
\vert c \vert = \mu(\text{top line segment}) - \mu(\text{bottom line segment}),
```

computed in `LCHGenerator._set_grading`. A chord from a right cusp joins the two branches of the cusp, whose
potentials differ by one, so it always has degree 1. For the Hopf link (the arguments of `set_lch` are explained in
[section 5.2](contact_homology.md#52-signs): here they build the DGA over $`\mathbb{Z}`$ without looking for augmentations):

```pycon
>>> hopf.set_lch(coeff_mod=0, lazy_augs=True, lazy_bilin=True)     # makes the generators
>>> [(g.symbol, g.grading) for g in hopf.lch_generators]
[({1}, -1), ({2}, 1), ({3}, 1), ({4}, 1)]

```

When some component has $`\mathrm{rot} \neq 0`$, the gradings of its pure chords are only defined mod
$`2\,\mathrm{rot}`$. The LCH DGA is still graded in $`\mathbb{Z}`$, because the $`t_j`$ carry the difference:
$`\vert t_j \vert = -2\,\mathrm{rot}_j`$ ([section 5.3](contact_homology.md#53-the-variables-t_j)). So `lch_grading_mod` is always 0. (Only the base-pointed
DGA of [section 6.6](augmentation_category.md#66-the-augmentation-category) takes another grading modulus.)

The [trefoil walkthrough](../trefoil_walkthrough.md) (step 5) shows the potentials of the trefoil segment by segment.

## 4. Disks

### 4.1 What is counted

The differentials of LCH and of the PDA count *rigid holomorphic disks*. For a Lagrangian projection in $`\mathbb{R}^2`$, these are
immersed polygons whose boundary lies on the diagram and whose corners are convex corners at crossings (see section
3.1 of Etnyre and Ng's survey). At each corner, the disk covers one of the four quadrants of a crossing. The quadrants
come with *Reeb signs*: two opposite quadrants are positive and the other two are negative.

- A disk counted in the LCH differential has exactly one positive corner.
- The PDA also counts disks with two positive corners. In a plat a disk has at most two, one at each end.

In the resolved diagram of a plat, the code labels a corner by the direction it points:

| Corner | The crossing is at the disk's... | Reeb sign |
|---|---|---|
| `'l'` | left end | positive |
| `'r'` | right end | positive |
| `'u'` | top boundary (the corner points up) | negative |
| `'d'` | bottom boundary (the corner points down) | negative |

![The four kinds of corner](../figures/corners.svg)

*In each picture, the shaded wedge is the part of the disk next to the crossing: yellow for a positive corner, blue
for a negative one. The strand drawn on top, with a white halo, goes down from left to right. It is the chord's
`top_line_segment` (section 2.3), and with it on top the left and right quadrants are the positive ones.*

So in a plat, positive corners are always at the left or right end of a disk, and negative corners are always on its
top or bottom boundary.

### 4.2 Slicing disks into columns

Because each disk is swept out from left to right, it meets each column of the diagram in a single vertical strip:
the region between two line segments of that column, possibly with a corner. The code calls such a strip a
`DiskSegment`. A disk segment records

- its column $`x`$,
- the line segments that bound it on the top and the bottom, at its left and at its right end, and
- its corner, if it has one.

`PlatSegment.get_disk_segments` (in `front.py`) lists every possible disk segment of a column:

- in a column without a corner: a strip between any two line segments that do not cross each other;
- in the column of a chord: a strip with the chord on its top or bottom boundary (a `'u'` or `'d'` corner), and the
  two strips that start or end at the chord (an `'l'` or `'r'` corner);
- in the first and last columns: the strips closed off by a cusp (or by a 1-handle, [section 8](contact_homology.md#8-links-in-connected-sums-of-s1-x-s2-1-handles)).

Two disk segments in neighboring columns fit together when the right ends of the first agree with the left ends of
the second. This defines a directed graph, the `DiskSegmentGraph` (in `disks.py`):

- its **vertices** are all the disk segments of all the columns;
- its **edges** join each disk segment to the segments in the next column that fit with it;
- a vertex is **initial** when a disk can start there (in column 0, or at an `'l'` corner), and **terminal** when a
  disk can end there (in the last column, or at an `'r'` corner).

**Every disk is a path in this graph from an initial vertex to a terminal vertex, with no other terminal vertex on it,
and every such path is a disk.**
A path meets each column in one strip, so it traces an embedded polygon with convex corners. By the Riemann mapping
theorem such a polygon is the image of exactly one holomorphic disk. Avdek's index formula (Theorem 6.6 of the
paper cited in section 2.2, for left-right-simple diagrams) shows that it is rigid, whether it has one positive
corner or two:

- the index of a disk is $`-2 + n_x + n_+`$, where $`n_+`$ counts its positive corners and $`n_x`$ the points of its
  boundary where $`x`$ is extremal on the diagram (the smoothed left cusps and the right ends of the loops);
- a path has $`n_x + n_+ = 2`$, its two ends, so its index is 0, which is Avdek's definition of rigid (his
  Definition 4.2).

Conversely, by the same formula a rigid disk has one positive corner and one such extremal point, or two positive
corners and none, so $`x`$ has exactly one minimum and one maximum on its boundary. Avdek's Lemma 6.8 then makes it
an embedding swept out by vertical segments (his Proposition 6.9 and its proof). No rigid disk has three positive
corners (his Theorem 6.6, consequence (1)). The resolution of a plat is left-right-simple (Avdek, after Definition 1.3). So "disk" in the code
means rigid holomorphic disk, and the computation of the differential is completely combinatorial.

A path can start at an `'l'` corner and end in the last column. Disks 8 and 9 of the trefoil do this: each is the
inside of a right cusp's loop, with its `'l'` corner at the loop's crossing. Here is the graph of the trefoil:

```pycon
>>> trefoil = ll.PlatDiagram(n_strands=4, front_crossings=[1, 1, 1])
>>> len(trefoil.disk_graph.vertices), len(trefoil.disk_graph.edges), len(trefoil.disks)
(49, 55, 10)
>>> trefoil.disk_graph.compute_paths_from_vertex(0)
[[0, 2, 12, 25, 37], [0, 7, 11, 21, 37], [0, 7, 16, 25, 37]]
>>> for ds in trefoil.disks[2].disk_segments:
...     print(ds.short_str())
(x=0, c=., L=[0.5, 0.5], R=[0, 1], C0=None)
(x=1, c=d, L=[0, 1], R=[0, 1], C0=None)
(x=2, c=d, L=[0, 1], R=[0, 1], C0=None)
(x=3, c=d, L=[0, 1], R=[0, 1], C0=None)
(x=4, c=r, L=[0, 1], R=[None, None], C0=None)

```

![The disk segment graph of the trefoil](../figures/trefoil_disk_graph.svg)

*The disk segment graph of the trefoil, drawn column by column. Each vertex is labeled with the heights of its top and
bottom strands, such as 0–1. Green vertices are initial, purple ones are terminal, and the three colored paths are
the disks that start at vertex 0.*

Vertex 0 is the strip closed off by the upper left cusp, and three paths lead from it to a terminal vertex. The
search starts from vertex 0, so these are disks 0, 1 and 2, and disk 2 is the third path.

The fields of `short_str()` are:

| Field | Meaning |
|---|---|
| `x` | the column |
| `c` | the corner: `l`, `r`, `u`, `d`, or `.` for none |
| `L` | the heights of the segment's top and bottom boundary at its left end |
| `R` | the same at its right end (`[None, None]` in disk 2's last segment, which ends at an `'r'` corner) |
| `C0` | the 1-handle generator, if the segment ends in a 1-handle ([section 8](contact_homology.md#8-links-in-connected-sums-of-s1-x-s2-1-handles)) |

Read disk 2's segments from left to right:

1. it starts at the left cusp of strands 0 and 1 (`0.5` is the height of the cusp: a cusp between strands $`i`$ and
   $`i + 1`$ is at height $`i + 0.5`$);
2. it has the chords at `x = 1, 2, 3` on its bottom boundary (three `'d'` corners, which are negative);
3. it ends at the chord of the right cusp at `x = 4` (an `'r'` corner, which is positive).

So it contributes the word `{1}{2}{3}` to the differential of `{4}`. Here are the three disks of the graph above, drawn
on the trefoil's diagram, with the sign of each corner:

![The three disks of the trefoil that start at vertex 0](../figures/trefoil_disks.svg)

Disk 0 shows that a strand of the diagram can pass through a disk. At vertex 2, from heights `[0, 1]` to `[0, 2]`,
the disk's bottom boundary goes straight through the crossing `{1}` without turning, so that strip has no corner, and
the other strand of `{1}` enters the disk; it leaves again at `{2}`. The disk is still embedded, since it meets each
column in one strip. The [trefoil walkthrough](../trefoil_walkthrough.md) (steps 6 to 8) draws all ten disks.

### 4.3 The search

`DiskSegmentGraph.compute_paths` finds the disks by a depth first search that never gets stuck.

1. A table of outgoing edges is built once (`compute_edges`).
2. Going through the columns from the right, the search marks each vertex from which a terminal vertex can be reached:
   the terminal vertices, and those with an edge to a marked vertex (`_onward_vertices`).
3. It goes depth first from each marked initial vertex, in the order of the vertices, and enters only marked vertices. A
   terminal vertex ends the path, which is a disk. Pending vertices are kept on a stack, so there is no recursion.
4. Each disk's corners are put in counterclockwise order (`Disk._set_disk_corners`): the `'l'` and `'d'` corners
   from left to right along the bottom boundary, then the `'u'` and `'r'` corners from right to left along the top
   boundary.

The recursive `compute_paths_from_vertex`, used in the example of section 4.2, finds the same paths from one vertex,
in the same order. The library never calls it: it is kept as the reference for the tests and for examples and
figures.

**The search finds every disk, with one or two positive corners.** LCH keeps the disks with one positive corner
(`Disk.is_lch`), and the PDA uses all of them. The trefoil has 10 disks. Eight of them are LCH disks, and the other
two (disks 6 and 7) have two positive corners each, at `{1}` and `{2}` and at `{2}` and `{3}`. The
[trefoil walkthrough](../trefoil_walkthrough.md) (step 6) draws all ten. Links with several components have such disks
too, and [section 9](planar_diagram_algebra.md#9-the-planar-diagram-algebra-rsft-in-the-code) shows what they are for.

**Cost.** The search is exhaustive. Marking looks at each edge at most once. After that every partial path is the
beginning of a disk, so the cost is at most about the number of disks times their length.

**History.** The library first called the recursive search, which also follows the paths that get stuck. Later it built
the paths from every vertex once, column by column from the right, also from vertices that no disk reaches. The present
search replaced this in December 2026. On one machine it finds the disks of the 3-copy of `m10_132_nv` (56,941 disks) in
1.1 s in place of 3.7 s. For a plat with 24 strands, 191 crossings and six 1-handles (`surface_plat(3)` in
`tests/test_surgery_laurent.py`, 71,969 disks) it takes 2.0 s in place of 11.6 s.
