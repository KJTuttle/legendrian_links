# How the code works: the mathematics, the algorithms and the architecture

This document explains what `legendrian_links` computes and how it computes it. It covers three things:

- **the mathematics** behind the code: Legendrian links, plat diagrams, Legendrian contact homology (LCH), the
  planar diagram algebra (PDA), which the code calls RSFT (`rsft`), and contact and symplectic homology after
  surgery;
- **the algorithms** the code uses to find disks, augmentations and homology;
- **the architecture**: how the modules fit together.

It is a companion to two other documents.

- The [README](../README.md) says how to install and run the program, and the [documentation](README.md) lists its
  options.
- The [trefoil walkthrough](trefoil_walkthrough.md) follows one example through the LCH computation, function by
  function. This document often points to it instead of repeating it.

**What you should know first.** Some familiarity with Legendrian knots helps: front and Lagrangian projections,
Reeb chords and the Chekanov–Eliashberg DGA. The best place to learn these is
[Etnyre and Ng's survey *Legendrian contact homology in R^3*](https://arxiv.org/abs/1811.10966), which is very
well written. Where this document gives only a short account of a piece of LCH, it points to the relevant part of
the survey. The code follows the survey's sign and $`t`$ conventions.

**How to read this document.** The sections build on each other.

| Sections | What they cover | Read them if you... |
|---|---|---|
| 2 to 4 | The objects everything else uses: the diagram, the gradings and the disks. | want to know how a link becomes data. Everyone should read these. |
| 5 to 8 | Legendrian contact homology: the DGA, its augmentations, the rulings that count them, (bi)linearized homology, and links in $`\#^k (S^1 \times S^2)`$. | use the LCH side of the program. |
| 9 and 10 | The planar diagram algebra (PDA) and its spectral sequences. | use the PDA side (`set_rsft`). |
| 11 | The surgery subpackage: contact and symplectic homology after Legendrian surgery. | use `legendrian-surgery` or `compute_symplectic_homology`. |
| 12 to 15 | Architecture, conventions, limitations and references. | want to change the code, or look something up. |

![A map of the sections. Sections 2 to 4 (diagrams, gradings, disks) lead to section 5 (the LCH DGA) and to section 9 (the PDA). Section 5 leads to 6 (augmentations), which leads to 7 ((bi)linearized homology), and to 8 (1-handles), which leads to 11 (surgery). Section 9 leads to 10 (spectral sequences). Sections 12 to 15 are reference, to read any time](figures/reading_map.svg)

*Each arrow points from a section to one that builds on it. Section 11 uses sections 5 and 8.*

Paragraphs labeled **Implementation note** (how a step is made fast), **Portability note** (where a step is skipped
on some platforms) or **History** (an older method, for readers who knew it) can be skipped: nothing later depends
on them. Section 13 lists the symbols and words that have more than one meaning.

**Checking the examples.** Every code block in this document was run on this version of the code, and the outputs
are copied from that run. From the root of the repository, with the package installed as in the README, you can
check all of them at once:

```
$ python -m doctest -o NORMALIZE_WHITESPACE docs/code_explanation.md
```

`tests/test_docs.py` runs the same check with the other tests, so it also runs on GitHub.

The examples share one Python session, so later blocks use names defined in earlier ones. We start by turning off
the log messages, which the code prints for every step:

```pycon
>>> import logging
>>> logging.disable(logging.CRITICAL)
>>> import sympy
>>> import legendrian_links as ll

```

## Contents

1. [The big picture](#1-the-big-picture)
2. [Legendrian links and plat diagrams](#2-legendrian-links-and-plat-diagrams)
    - [2.1 Fronts, Lagrangian projections and Reeb chords](#21-fronts-lagrangian-projections-and-reeb-chords)
    - [2.2 Plat diagrams](#22-plat-diagrams)
    - [2.3 From the front to the Lagrangian projection: Ng's resolution](#23-from-the-front-to-the-lagrangian-projection-ngs-resolution)
    - [2.4 Orientations and base points](#24-orientations-and-base-points)
    - [2.5 n-copies](#25-n-copies)
    - [2.6 Grid diagrams as input](#26-grid-diagrams-as-input)
    - [2.7 Comparing Legendrian knots by grid moves](#27-comparing-legendrian-knots-by-grid-moves)
    - [2.8 Testing for a trivial symmetry group](#28-testing-for-a-trivial-symmetry-group)
    - [2.9 Transverse knots, braids and augmentation numbers](#29-transverse-knots-braids-and-augmentation-numbers)
    - [2.10 Transverse links](#210-transverse-links)
    - [2.11 The moves behind an answer, step by step](#211-the-moves-behind-an-answer-step-by-step)
3. [Maslov potentials and gradings](#3-maslov-potentials-and-gradings)
    - [3.1 The Maslov potential](#31-the-maslov-potential)
    - [3.2 Gradings of chords](#32-gradings-of-chords)
4. [Disks](#4-disks)
    - [4.1 What is counted](#41-what-is-counted)
    - [4.2 Slicing disks into columns](#42-slicing-disks-into-columns)
    - [4.3 The search](#43-the-search)
5. [Legendrian contact homology](#5-legendrian-contact-homology)
    - [5.1 The DGA](#51-the-dga)
    - [5.2 Signs](#52-signs)
    - [5.3 The variables t_j](#53-the-variables-t_j)
    - [5.4 Example: the Hopf link over Z](#54-example-the-hopf-link-over-z)
    - [5.5 Ng's L-infinity operations](#55-ngs-l-infinity-operations)
    - [5.6 The Poisson bracket on H_0](#56-the-poisson-bracket-on-h_0)
    - [5.7 Building the differential by a sweep of the front](#57-building-the-differential-by-a-sweep-of-the-front)
6. [Augmentations](#6-augmentations)
    - [6.1 What an augmentation is](#61-what-an-augmentation-is)
    - [6.2 Setting t_j = -1](#62-setting-t_j---1)
    - [6.3 Solving the polynomial equations: the search tree](#63-solving-the-polynomial-equations-the-search-tree)
    - [6.4 Rulings: counting augmentations without solving](#64-rulings-counting-augmentations-without-solving)
    - [6.5 Homotopy of augmentations](#65-homotopy-of-augmentations)
    - [6.6 The augmentation category](#66-the-augmentation-category)
    - [6.7 Homotopy cardinality](#67-homotopy-cardinality)
    - [6.8 Listing augmentations by a sweep of the front](#68-listing-augmentations-by-a-sweep-of-the-front)
7. [Linearized and bilinearized homology](#7-linearized-and-bilinearized-homology)
    - [7.1 The idea](#71-the-idea)
    - [7.2 How the code computes it](#72-how-the-code-computes-it)
    - [7.3 A second example: the figure eight knot](#73-a-second-example-the-figure-eight-knot)
    - [7.4 Obstructions to Lagrangian cobordisms](#74-obstructions-to-lagrangian-cobordisms)
    - [7.5 Homology over the integers and its torsion](#75-homology-over-the-integers-and-its-torsion)
8. [Links in connected sums of $`S^1 \times S^2`$ (1-handles)](#8-links-in-connected-sums-of-s1-x-s2-1-handles)
9. [The planar diagram algebra (RSFT in the code)](#9-the-planar-diagram-algebra-rsft-in-the-code)
    - [9.1 What "RSFT" means in this code](#91-what-rsft-means-in-this-code)
    - [9.2 Generators: admissible cyclic words](#92-generators-admissible-cyclic-words)
    - [9.3 The differential: inscribing disks into PD(w)](#93-the-differential-inscribing-disks-into-pdw)
    - [9.4 How the code computes the differential](#94-how-the-code-computes-the-differential)
    - [9.5 Which algebra?](#95-which-algebra)
    - [9.6 Example: the polyfillable link](#96-example-the-polyfillable-link)
10. [Filtrations and spectral sequences](#10-filtrations-and-spectral-sequences)
    - [10.1 Why a spectral sequence](#101-why-a-spectral-sequence)
    - [10.2 The convention](#102-the-convention)
    - [10.3 How the code computes the pages](#103-how-the-code-computes-the-pages)
11. [Contact homology after Legendrian surgery](#11-contact-homology-after-legendrian-surgery)
    - [11.1 The mathematics](#111-the-mathematics)
    - [11.2 Why the code needs action weights](#112-why-the-code-needs-action-weights)
    - [11.3 The steps in code](#113-the-steps-in-code)
    - [11.4 Cancelling generators](#114-cancelling-generators)
    - [11.5 Proofs of vanishing and growth rates](#115-proofs-of-vanishing-and-growth-rates)
    - [11.6 Symplectic homology](#116-symplectic-homology)
    - [11.7 The Laurent handle model](#117-the-laurent-handle-model)
    - [11.8 Splitting by conjugacy class](#118-splitting-by-conjugacy-class)
12. [Code architecture](#12-code-architecture)
    - [12.1 The modules](#121-the-modules)
    - [12.2 The life of a PlatDiagram](#122-the-life-of-a-platdiagram)
    - [12.3 Mixins](#123-mixins)
    - [12.4 One DGA class for both theories](#124-one-dga-class-for-both-theories)
    - [12.5 Tests](#125-tests)
    - [12.6 Logging](#126-logging)
13. [Conventions in one place](#13-conventions-in-one-place)
14. [Known limitations and open questions](#14-known-limitations-and-open-questions)
15. [References](#15-references)

---

## 1. The big picture

The input to the program is a *plat diagram*: a number of strands and a list of crossings. A link can also be given
as a grid diagram, which the code first turns into a plat (section 2.6). Everything else is computed from the plat.
Here is the path the data takes, with the module that does each step.

![The pipeline: a grid or a plat becomes a PlatDiagram. Its front alone gives the ruling polynomial (rulings.py). It feeds the LCH DGA, the RSFT DGA (PDA) and the QuiverDGA of the surgery code. Both DGAs are algebra.DGA objects, which also give homotopy classes of augmentations and the augmentation category (homotopy.py, aug_category.py). The QuiverDGA's cyclic and Hochschild complexes give contact and symplectic homology](figures/pipeline.svg)

A `PlatDiagram` holds the first three steps: building one computes the diagram, the invariants of the link and the
disks (section 12.2 lists the steps). Then `set_lch()` and `set_rsft()` build the two DGAs, and each DGA finds its
own augmentations and homology. Rulings (section 6.4) branch off early: they need only the front. For example, for the trefoil this prints the number of augmentations to
$`\mathbb{Z}/2`$ and the distinct linearized Poincaré polynomials:

```pycon
>>> pd = ll.PlatDiagram(n_strands=4, front_crossings=[1, 1, 1])    # the right-handed trefoil
>>> pd.set_lch(coeff_mod=2)
>>> pd.lch_dga.n_augs, pd.lch_dga.lin_poly_list
(5, [q + 2])

```

The trefoil has 5 augmentations to $`\mathbb{Z}/2`$, and every one of them has linearized Poincaré polynomial $`q + 2`$. The
trefoil walkthrough explains each step of this computation in detail. This document looks instead at the ideas behind
each step and at the choices the code makes, using several small examples.

The surgery subpackage (section 11) starts from the integer LCH DGA (built if needed). It does three things:

- it bounds the contact homology of the 3-manifold made by Legendrian surgery on the link;
- it computes the symplectic homology of the 4-manifold made by attaching 2-handles along the link;
- it can first shrink the DGA by cancelling pairs of generators.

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
(an even number, except with 1-handles, section 8) looks like this:

- At the left, the strands are paired by left cusps: strands 0 and 1, strands 2 and 3, and so on.
- In the middle, there is a sequence of crossings. The entry $`k`$ of `front_crossings` means "strands $`k`$ and $`k + 1`$
  cross".
- At the right, the strands are paired again by right cusps, in the same way.

![The front of the trefoil plat front_crossings = [1, 1, 1], with strands 0 to 3 and crossing positions 0, 1, 2 marked, and its resolved diagram with chords {1} to {5} and the base point t0](figures/plat_anatomy.svg)

*Left: the front of `PlatDiagram(n_strands=4, front_crossings=[1, 1, 1])`, the right-handed trefoil. The positions
0, 1, 2 beside the front are the possible entries of `front_crossings`; each entry is one crossing, read from left to
right. Right: its resolved diagram (section 2.3), with chords `{1}` to `{5}` named by their column and the base
point `t0` (section 2.4).*

Strands are numbered from the top, so strand 0 is the highest. The code calls the height of a strand $`y`$, even
though it is the $`z`$ direction of the front (section 2.3 lists the senses of $`y`$). Here is the front of
`PlatDiagram(n_strands=4, front_crossings=[1, 1])`, on the left. Strands 1 and 2 cross twice:

![The front of the Hopf link plat and its resolved diagram](figures/hopf_front_and_resolution.svg)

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
   [*Simplified SFT moduli spaces for Legendrian links*](https://arxiv.org/abs/2104.00505), which [Describing a link](describing_links.md) links,
   proves (Theorem 1.2) that after the resolution of a plat every rigid holomorphic disk, the kind LCH and the PDA
   count, has one or two positive corners, projects to an embedded polygon, and is one of finitely many.

**Plats are simple fronts.** Ng calls a front *simple* when it is smoothly isotopic to a front whose right cusps all
have the same $`x`$ coordinate, and shows that every Legendrian link has a simple front
([Ng, *Computable Legendrian invariants*](https://arxiv.org/abs/math/0011265)). For a simple front, Ng shows that the
disks counted by the differential can be read off the front: each one starts at a crossing or a right cusp and runs
to the left until it reaches a left cusp. A plat is a simple front that also has all of its left cusps at the same
$`x`$ coordinate. The search of section 4 is a systematic way of listing these disks.

### 2.3 From the front to the Lagrangian projection: Ng's resolution

The code never draws the front itself. It builds a diagram that is isotopic to the Lagrangian projection using
Ng's *resolution* (described in the same paper of Ng, and in section 2 of Etnyre and Ng's survey):

- each crossing of the front becomes a crossing of the Lagrangian diagram;
- each left cusp is smoothed out;
- each right cusp is replaced by a small loop, which adds one crossing.

So the Reeb chords of a plat are its front crossings and one extra chord for each right cusp (with 1-handles, also
the half twist crossings of section 8).

The code lays the resolved diagram out in columns:

- column `x = 0` holds the left cusps;
- then each crossing gets a column of its own: first the front crossings in order, then the half twist crossings of
  the 1-handles, if any (section 8), then the crossings from the right cusps;
- the last column holds the right ends of the loops.

In each column, every strand is a straight *line segment* from `(x, y_left)` to `(x + 1, y_right)`, and two segments
cross when they swap heights. `PlatDiagram._set_line_segments` builds these segments and `PlatDiagram._set_chords`
finds the crossings.

The standard unknot shows both rules. Its front is an eye with one left cusp and one right cusp. The left cusp
becomes a smooth turn, and the right cusp becomes a loop with one crossing, the chord `{1}`:

![The front of the standard unknot and its resolution](figures/unknot_resolution.svg)

The figures in this document draw each line segment as a smooth curve, so that they look like the usual pictures.
The code only needs the endpoints.

**One extra kind of disk.** The loop adds a disk that the front does not show. The inside of the loop is a disk
whose only corner is the loop's crossing, at the disk's left end. So each right cusp chord gets the constant term 1.
A disk on the other side of the crossing can give a second one when it has no negative corners, as in the unknot's
$`\partial a = 1 + t^{-1}`$ (section 5.3).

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
(section 13 has the full list).

- **$`y`$** means three things. In the mathematics (section 2.1) it is the coordinate of $`\mathbb{R}^3`$ that the front
  forgets, the slope $`dz/dx`$. In the code it is the height of a strand in the drawing, a strand number that starts
  at 0 at the top and grows downwards. On the front that height stands for $`z`$, and on the resolved diagram it is
  the vertical coordinate of the drawing, which Ng's resolution makes look like the front. `Chord.y` is the number of
  the upper of the two strands that cross.
- **Columns.** Column $`x`$ is the strip from `x` to `x + 1`, where every line segment starts at `x_left = x`. Column 0
  also holds the 1-handle strands (section 8). A chord is named `{x}` after its column, so chord numbers start at 1.
- **Top and bottom of a chord.** `top_line_segment` and `bottom_line_segment` are the upper and lower ends of the
  Reeb chord, the strands with the larger and the smaller $`z`$ there. In the drawing the top segment is the higher
  one on the left of the column, but it goes down across the crossing and is the lower one on the right, so "top"
  is not a position in the picture. For a chord, $`\mathrm{top}`$ and $`\mathrm{bottom}`$ also name the components of these two
  ends (sections 9 and 11).

### 2.4 Orientations and base points

**Orientation.** The code orients each component so that it starts out going left to right along its first segment,
its topmost segment in column 0, unless the `orientation_flips` argument says otherwise.

**Base points.** The code also puts one *base point* on each component. It lies on that same column 0 segment, at
its right end ($`x = 1`$), so it is never at a crossing or in a 1-handle. Base points are where

- the variables $`t_j`$ of the LCH DGA are counted (section 5.3), and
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

**Why n-copies matter.** In the code, n-copies are test cases with many components: the PDA examples of section 9
use them a lot. In the theory they also give the augmentation category of section 6.6. NRSSZ allow two kinds of
copies (section 4.1): this front n-copy (their section 4.2.1) and a Lagrangian n-copy perturbed by a Morse function.
For a plat both give the same category up to $`A_\infty`$ equivalence (their Theorem 4.20 and Proposition 4.23).

- With augmentations $`\varepsilon_1, \varepsilon_2`$ on copies 1 and 2 of the front 2-copy,
  $`\mathrm{Hom}_+(\varepsilon_1, \varepsilon_2)`$ is spanned by the duals of the mixed chords whose upper end is on
  copy 1: the front crossings and the crossings at the left cusps (their Definition 4.3 and section 4.2.1).
- The mixed chords in the other direction, among them the crossings at the right cusps, give
  $`\mathrm{Hom}_-(\varepsilon_2, \varepsilon_1)`$.
- An exact triangle and a duality tie $`\mathrm{Hom}_+`$ to bilinearized homology (their Theorem 1.2; section 6.6).

The code never reads $`\mathrm{Hom}_+`$ from the 2-copy; section 6.6 builds it from the knot's DGA. The two agree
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
horizontal one. `PlatDiagram.from_grid` (in `grid_diagrams.py`) turns a grid into a plat, so everything else in this
document applies to it.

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
[atlas write-up](atlas_links.md) says what was found. The tests check the converted plats against data that does not
come from the converter (section 12.5):

- the $`tb`$ numbers printed in the atlases;
- the Jones polynomials of the Knot Atlas;
- the $`tb`$ and rotation numbers listed by Petkova and Schwartz, for a sample of their 2,696 grids, or for all of
  them when their data file is given.

### 2.7 Comparing Legendrian knots by grid moves

`grid_equivalence.compare_legendrian_knots` takes two knots, given by grids or by plats, and answers `'same'`,
`'different'` or `'undecided'` for their Legendrian knots. It follows Dynnikov and Shastin,
[arXiv:1810.06460v4](https://arxiv.org/abs/1810.06460v4), called DS in this section. Grids are written as `X` and `O`,
as in section 2.6. The moves are in `grid_moves.py`.

**Two knots from one grid.** Turning a grid $`R`$ counterclockwise gives the front of section 2.6. Its knot is
$`L_+(R)`$. Turning $`R`$ clockwise gives a knot $`L_-(R)`$ that is Legendrian for the mirror image of the standard
contact structure (DS, p. 8). The front of the grid with its columns in reverse order is the mirror image of
$`L_-(R)`$, so two grids have the same $`L_-`$ exactly when their column reversals have the same $`L_+`$.

**The moves.** Grids are taken up to translation, that is up to cyclic permutations of the columns and of the rows.

- An *exchange move* (DS, Definition 4.2) moves an edge to a free place, across a rectangle of the torus that contains
  no other corner of the grid. It keeps the size of the grid, $`L_+`$ and $`L_-`$. `exchange_moves` lists the simplest
  ones: two neighbouring columns with corners in rows $`\{a, b\}`$ and $`\{c, d\}`$ are swapped when the four rows are
  different and $`c, d`$ lie in the same one of the two arcs into which $`a, b`$ cut the circle of rows. The last column
  is a neighbour of the first, and the same holds for rows. Every exchange move is a chain of such swaps, up to
  translation (Dynnikov, [arXiv:1911.11806v1](https://arxiv.org/abs/1911.11806v1), start of the proof of Proposition
  5.4).
- The *exchange class* of a grid is everything that exchange moves reach from it. It is finite. `exchange_class`
  returns all of it, or raises `TooManyGrids` at its limit.
- A *stabilization* (DS, Definition 4.3) replaces a corner by the three other corners of a small new square, so the
  size grows by one. It is of type I if the empty corner of the square is the northeast or the southwest one, and of
  type II if it is the northwest or the southeast one. Type I keeps $`L_+`$, and type II keeps $`L_-`$. `stabilize`
  makes one at the X of a column.

**The two theorems**, for grids $`R_1`$ and $`R_2`$ of knots:

- *Theorem 4.1* (Ozsváth, Szabó and Thurston, [arXiv:math/0611841](https://arxiv.org/abs/math/0611841)):
  $`L_+(R_1) = L_+(R_2)`$ if and only if exchange moves and stabilizations and destabilizations of type I lead from
  $`R_1`$ to $`R_2`$. The same holds for $`L_-`$ with type II.
- *Theorem 4.2*: if the orientation-preserving symmetry group of the knot is trivial, then
  $`L_+(R_1) = L_+(R_2)`$ and $`L_-(R_1) = L_-(R_2)`$ together hold if and only if exchange moves alone lead from
  $`R_1`$ to $`R_2`$. The group is trivial if every diffeomorphism of $`S^3`$ that keeps the orientations of $`S^3`$ and
  of the knot is isotopic to the identity through such diffeomorphisms (Definition 3.1).

**The rules.** A *link* of type I between two grids is a number of type I stabilizations of each (or none) that lie in
one exchange class. By Theorem 4.1 it proves that $`L_+`$ is the same. A link of type II does this for $`L_-`$. Links can
be chained.

1. If tb or rot differ, the answer is `'different'`.
2. If a chain of type I links joins the two grids, it is `'same'`.
3. Suppose that the caller says that the symmetry group is trivial (section 2.8 is about how to find out), and that
   there are grids $`A`$ and $`B`$ such that chains of type I links join the first grid to $`A`$ and the second to
   $`B`$, a chain of type II links joins $`A`$ to $`B`$, and the complete exchange class of $`A`$ does not contain
   $`B`$. Then the answer is `'different'`: if the knots were the same, $`A`$ and $`B`$ would agree in both $`L_+`$ and
   $`L_-`$, and Theorem 4.2 would put $`B`$ in the exchange class of $`A`$. In the simplest case $`A`$ and $`B`$ are the
   two given grids. Others can come from the argument `through`, or be found by the program (see below).
4. Otherwise it is `'undecided'`. This does not mean that the knots are the same or hard to tell apart.

Two knots of type $`9_{45}`$ with the same tb and rot are different (DS, Proposition 7.4), and the symmetry group of
$`9_{45}`$ is trivial (Sakuma; see DS, Proposition 6.1). The certificate holds the links and the size of the exchange
class of $`A`$:

```pycon
>>> from legendrian_links.grid_diagrams import GridDiagram
>>> from legendrian_links.grid_equivalence import check_certificate, compare_legendrian_knots
>>> k9_45_1 = GridDiagram.from_xo([2, 8, 9, 3, 5, 4, 6, 7, 1], [9, 1, 4, 7, 2, 8, 3, 5, 6])
>>> k9_45_2 = GridDiagram.from_xo([5, 8, 9, 4, 6, 1, 7, 2, 3], [9, 2, 7, 8, 3, 5, 4, 6, 1])
>>> [(k.tb(), k.rot()) for k in (k9_45_1, k9_45_2)]
[([-10], [1]), ([-10], [1])]
>>> comparison = compare_legendrian_knots(k9_45_1, k9_45_2, trivial_symmetry=True)
>>> comparison.answer, comparison.reason.name, comparison.certificate.exchange_class_size
('different', 'THEOREM_4_2', 1)
>>> [(l.type, len(l.stabilizations_1), len(l.stabilizations_2)) for l in comparison.certificate.a_to_b]
[('II', 1, 1)]
>>> check_certificate(k9_45_1, k9_45_2, comparison)
True

```

**Why the assumption is needed.** The figure eight knot below and its reverse are joined by a link of type I and by one
of type II, each with one stabilization, and neither grid lies in the exchange class of the other. So they are the same
Legendrian knot, and the symmetry group of $`4_1`$ cannot be trivial. If the search for links of type I were cut short
here, rule 3 with a wrong claim about the symmetry group would give a wrong `'different'`. `compare_legendrian_knots`
does not check the claim. It always looks for `'same'` first:

```pycon
>>> from legendrian_links.grid_equivalence import XO, exchange_class, find_link, normal_form
>>> k4_1 = XO((6, 1, 4, 5, 3, 2), (3, 5, 6, 2, 1, 4))
>>> k4_1_reverse = XO(k4_1.O, k4_1.X)
>>> [find_link(k4_1, k4_1_reverse, link_type, stabilizations=1).outcome for link_type in ('I', 'II')]
['found', 'found']
>>> normal_form(*k4_1_reverse) in exchange_class(*k4_1)
False
>>> compare_legendrian_knots(GridDiagram.from_xo(*k4_1), GridDiagram.from_xo(*k4_1_reverse)).answer
'same'

```

**The search.** `find_link` looks for one link.

- Exchange moves keep the size, tb and rot of $`L_+`$ and of $`L_-`$. So both sides are stabilized to the same size, and
  only choices of corners for which the rotation numbers agree are tried. All of these are tried, those that use both
  corners evenly first.
- The stabilizations are always made at the X of the first column. This affects only what the search finds, never
  whether a link that it finds is right.
- It then looks for a path of swaps from both ends at once, always growing the side with the smaller frontier. It ends
  when the two sides meet, when one side has no new grids, which proves that there is no path, or when the two sides
  have seen `max_grids` grids.
- A grid is stored up to translation as the bytes $`o_1 - x_1, x_2 - x_1, o_2 - x_2, \ldots, x_1 - x_n`$ mod $`n`$, in
  the least of the $`n`$ rotations by two bytes. So grids are limited to size 255.

The comparison tries links with no stabilizations first, then with one, and so on up to `max_stabilizations` on the
larger grid. If a limit was reached and rules 1 to 3 do not decide, the answer is `'undecided'` with the reason
`LIMIT_REACHED`.

**Plats, and making a grid smaller.** A plat is converted to a grid with `to_grid` (section 2.6), and tb and rot are
compared. The grid is often larger than needed, and large grids have large exchange classes. So `reduce_grid` makes it
smaller:

- It goes through the exchange class breadth first and looks for a grid that is the stabilization of type I of a smaller
  one at an X. Such a grid has an O with an X directly above or below it in its column and an X directly to its right or
  left in its row, where the last row is next to the first and the same for columns. The empty corner is on the side of
  the two X's, and the type is I if this is the northeast or the southwest corner (`destabilizations`).
- To undo the stabilization, the column and the row of that O are removed, and the X of the neighbouring column is put
  in the row of the other X. Then the search goes on from the smaller grid.
- It ends when a complete exchange class has no such grid, or at `max_grids` in one class. The comparison then goes on
  with the grid it reached, and the limit counts for the reason of an `'undecided'`.

The size reached can depend on the order of the search, and a smaller grid of the same knot can exist. Each step is a
link of type I with no stabilization of the larger grid and one of the smaller. These links come first in the chains, so
a certificate starts at the converted grid:

```pycon
>>> from legendrian_links.grid_equivalence import reduce_grid
>>> X, O = k4_1_plat.to_grid().to_xo()
>>> smaller = reduce_grid(XO(tuple(X), tuple(O)))
>>> len(X), len(smaller.grid.X), [(l.type, len(l.stabilizations_1), len(l.stabilizations_2)) for l in smaller.links]
(7, 6, [('I', 0, 1)])

```

A grid given as a `GridDiagram` is not made smaller.

**Helper grids found by the program.** A plat keeps only $`L_+`$. Its grid has the right $`L_+`$, but $`L_-`$ depends on
how the grid was made. So rule 3 often needs other grids with the same $`L_+`$, and the argument `find_steps` lets the
program look for them.

- A *step* of type I from a grid stabilizes the X of column 1 with an empty corner of the type, goes through the whole
  exchange class of the result, and undoes stabilizations of type I at an X wherever one of its grids allows it. This is
  done for both corners. Each new grid is joined to the old one by a link with one stabilization on each side. Steps of
  type II are the same with the other two corners.
- Grids of one exchange class are identified, and one of each class is kept. The next round takes a step from every class
  found so far. An exchange class above `max_grids` is left out with all its links, and then an `'undecided'` has the
  reason `LIMIT_REACHED`.

With `find_steps` $`= k > 0`$ the rules come in this order:

1. tb and rot;
2. `'same'` by the links between the given grids;
3. `'same'` by up to $`k`$ rounds of steps of type I from both knots, if they reach a common class;
4. only then `'different'` by rule 3 above: first by the links between the given grids, then by up to $`k`$ steps of type
   II from a grid $`A`$ to a grid $`B`$ that the steps of type I reached from the first and from the second knot.

So with `find_steps` $`= k`$ a `'different'` by Theorem 4.2 comes only after $`k`$ rounds found no `'same'`. This does
not check the claim about the symmetry group. The steps start from the two knots and from the grids of `through` that links
join to them.

The two plats below are of type $`9_{42}`$, whose symmetry group is trivial (DS, Proposition 6.1). They are a knot and
its Legendrian mirror, which are different (DS, Proposition 7.1):

```pycon
>>> k9_42 = ll.PlatDiagram(8, [1, 2, 3, 4, 2, 3, 5, 6, 0, 4, 1, 3, 0, 6, 4, 1, 0, 6, 5, 3, 2, 4, 3, 2, 1],
...                        lazy_disks=True)
>>> k9_42_mirror = ll.PlatDiagram(8, [1, 2, 3, 4, 5, 6, 4, 5, 6, 2, 5, 3, 6, 0, 5, 2, 6, 5, 4, 6, 5, 4, 3, 2, 1],
...                               lazy_disks=True)
>>> [compare_legendrian_knots(k9_42, k9_42_mirror, trivial_symmetry=True, find_steps=k).answer for k in (0, 1)]
['undecided', 'different']

```

The search can miss helper grids: it stabilizes at one X, once for each step, and stops after $`k`$ rounds. Steps keep
the size of a grid. So two knots whose grids were reduced to different sizes can meet only through a link between the given
grids or through a grid in `through`. An `'undecided'` still does not mean that the knots are the same or hard to tell
apart.

**Checking an answer.** `check_certificate` replays the links behind an answer, without a search: the stabilizations and
their types, each exchange move, and that the chains join the right grids. For rule 3 it does not compute the exchange
class of $`A`$ again (`exchange_class` does this), and it cannot check the symmetry group. A plat is converted to its
grid again. `compare_legendrian_knots` does not call it. Section 2.11 shows the moves one at a time.

**The search of the web app.** When `/compare` finds no invariant that tells two knots apart, it links to `/moves`. This
page asks `compare_legendrian_knots` by the rules of `web/moves.py`:

- *Orientations.* `/compare` compares knots without their orientations, but `compare_legendrian_knots` compares oriented
  ones. So the second knot is tried as it is drawn, and with its orientation reversed. The argument `reverse_front` is
  something else: it turns the front around and keeps the Legendrian knot.
- *Which tries are made.* A try is made only if tb and rot of the second knot, in that orientation, are those of the
  first knot. Reversing a knot keeps tb and changes the sign of rot. So if tb and $`|\mathrm{rot}|`$
  agree, both orientations are tried when rot is 0, and otherwise one is.
- *Rounds.* There are three, each with the knot as drawn first: `find_steps=0` with `max_grids=20_000`, `find_steps=1`
  with `max_grids=20_000`, and `find_steps=0` with `max_grids=100_000`. The first `'same'` ends the search.
- *Same.* One try gave `'same'` (DS, Theorem 4.1), and `check_certificate` accepts its moves. If it does not, this is an
  error and no answer. The page says in which orientation the knots are the same.
- *Different.* tb or $`|\mathrm{rot}|`$ differ, and then no try is made. This is the only reason for this answer.
- *Undecided.* Everything else. The page gives the first of these reasons that some try had: `SYMMETRY_NOT_STATED`,
  `LIMIT_REACHED`, `NO_LINK`. As above, this shows nothing about the knots.

The page never uses rule 3. Theorem 4.2 needs a knot whose symmetry group is trivial, and nothing in the web app can know
that. So `trivial_symmetry` is not set. If a try finds grids $`A`$ and $`B`$ as in rule 3, the pair stays undecided with
the reason `SYMMETRY_NOT_STATED`. A search that is stopped, or that reaches the time or memory limit, has no answer at
all.

### 2.8 Testing for a trivial symmetry group

Theorem 4.2 of section 2.7 needs a knot $`K`$ whose orientation-preserving symmetry group is trivial. This is the group
of the diffeomorphisms of $`S^3`$ that keep the orientations of $`S^3`$ and of $`K`$, up to isotopy through such
diffeomorphisms (DS, Definition 3.1, with DS as in section 2.7). `symmetry_test.trivial_symmetry_test` can prove that it
is trivial. It answers `'trivial'` or `'undecided'`, and never that the group is not trivial. The method is that of the
proof of DS, Proposition 6.2. It needs the Alexander polynomial of $`K`$ and the knowledge that $`K`$ is hyperbolic.

**The polynomial.** `knot_diagrams.alexander_polynomial` takes a grid or a plat of a knot. A plat goes through `to_grid`
(section 2.6). Let $`n`$ be the size of the grid, and take the $`n \times n`$ matrix with an entry $`t^{-w}`$ for each
lattice point, where $`w`$ is the winding number of the knot around the point. Its determinant is the Alexander
polynomial $`D`$ up to a sign, a power of $`t`$ and the factor $`(1 - t)^{n-1}`$ (Ozsváth, Stipsicz and Szabó,
Definition 3.3.4 and Theorem 3.3.6).

- The determinant is a sum of $`n!`$ terms $`\pm t^k`$, so its coefficients are at most $`n!`$ in absolute value. The
  powers are shifted to be at least 0, and $`t`$ is set to one integer $`B > 2 \cdot n!`$. Then the coefficients are the
  digits of one integer determinant in base $`B`$, with digits between $`-B/2`$ and $`B/2`$.
- The result is written with powers $`0, \ldots, d`$, symmetric and with $`D(1) = 1`$. If this fails, or if the division
  by $`(1 - t)^{n-1}`$ leaves a remainder, there is a bug and the function raises `RuntimeError`.

```pycon
>>> from legendrian_links.knot_diagrams import alexander_polynomial, planar_diagram_code
>>> grid_9_42 = GridDiagram.from_xo([8, 4, 3, 2, 5, 7, 6, 1], [2, 1, 7, 6, 8, 4, 3, 5])
>>> alexander_polynomial(grid_9_42)
{0: -1, 1: 2, 2: -1, 3: 2, 4: -1}

```

**The crossings.** `planar_diagram_code` writes the same knot as a list of crossings, so that another program can read
exactly this knot. With $`c`$ crossings, the arcs are numbered $`0, \ldots, 2c - 1`$ along the knot. A crossing is
$`[i, j, k, l]`$, where $`i`$ is the incoming under arc and the others follow counterclockwise. This is the convention
of the packages [KnotTheory](http://katlas.org/wiki/Planar_Diagrams) and
[SnapPy](https://snappy.computop.org/spherogram.html). The left-handed trefoil:

```pycon
>>> planar_diagram_code(GridDiagram.from_xo([1, 2, 3, 4, 5], [4, 5, 1, 2, 3]))
[[0, 3, 1, 4], [2, 5, 3, 0], [4, 1, 5, 2]]

```

**Hyperbolic by an angle structure.** Cut the complement of $`K`$ into $`n`$ ideal tetrahedra. Opposite edges of a
tetrahedron have equal dihedral angles, so there are $`3n`$ angles, written here as fractions of $`\pi`$. An *angle
structure* is a choice of positive angles such that the three angles of each tetrahedron add up to 1 and the angles
around each of the $`n`$ edges of the triangulation add up to 2 (Futer and Guéritaud, Definition 3.1).

- *Casson's theorem* (Futer and Guéritaud, Theorem 1.1): if an ideal triangulation of an orientable 3-manifold whose
  boundary consists of tori has an angle structure, the manifold is hyperbolic. So $`K`$ is neither a torus knot nor a
  satellite.
- If a triangulation has no angle structure, the theorem says nothing. Every hyperbolic link complement in $`S^3`$ has
  some ideal triangulation with an angle structure (Hodgson, Rubinstein and Segerman, Corollary 1.2).

`angle_structures.angle_structure` takes one row for each edge: how often each of the $`3n`$ angles occurs around it. It
writes each angle as $`s + y`$ with $`y \ge 0`$ and finds the largest $`s`$ by the simplex method in fractions, with
Bland's rule. There is an angle structure exactly when this is positive. The solution is checked in the equations before
it is returned. `None` proves nothing, as another triangulation may have an angle structure. The function cannot check
that the rows come from the complement of a given knot. This package makes no triangulations; [Is the symmetry group trivial?](comparing_knots.md#is-the-symmetry-group-trivial) shows how to
get one from another program. The figure eight knot and a trefoil, with two tetrahedra each:

```pycon
>>> from legendrian_links.angle_structures import angle_structure
>>> [str(angle) for angle in angle_structure([[0, 2, 1, 0, 2, 1], [2, 0, 1, 2, 0, 1]])]
['1/3', '1/3', '1/3', '1/3', '1/3', '1/3']
>>> angle_structure([[2, 1, 2, 2, 2, 1], [0, 1, 0, 0, 0, 1]]) is None
True

```

**The test.** Call an integer polynomial $`f`$ *knot-like* if it is symmetric and $`f(1) = \pm 1`$. Let $`d`$ be the
degree of $`D`$. The steps are the following, and each can end the test with `'undecided'` and the reason named:

0. `CYCLOTOMIC` if every irreducible factor of $`D`$ is cyclotomic or $`D = 1`$, and `DEGREE` if $`d > 54`$. Step 2 needs
   a factor that is not cyclotomic and a degree of at most 54.
1. `PERIOD`, *periods*. If $`K`$ has prime period $`p`$, there are a knot-like divisor $`f`$ of $`D`$ over the integers
   and an integer $`m \ge 1`$ not divisible by $`p`$ with $`D = f^p (1 + t + \cdots + t^{m-1})^{p-1}`$ modulo $`p`$, up
   to a factor $`c t^k`$ (Murasugi; restated by Hillman, Livingston and Naik, Theorems 1 and 2). Here $`f`$ is the
   polynomial of the quotient knot. The primes to test are those up to $`d + 1`$ and the larger ones that divide the
   leading coefficient of $`D`$ (Davis and Livingston, Corollary 4.2(a)). It matters that $`f`$ divides $`D`$ over the
   integers: for $`9_{42}`$, $`D`$ is a square modulo 2, but no such $`f`$ exists.
2. `FREE_PERIOD`, *free periods*. If $`K`$ has prime free period $`p`$, there is a knot-like $`G`$ of degree $`d`$ with
   $`D(t^p) = \pm \prod_{i=0}^{p-1} G(\zeta^i t)`$, where $`\zeta`$ is a primitive $`p`$-th root of unity (Hartley,
   Theorem 1.2; restated by Boyle, Rouse and Williams). The next two paragraphs say which primes are tested and how.
3. `NOT_KNOWN_HYPERBOLIC` if the caller did not say that $`K`$ is hyperbolic. This comes last, so that one learns first
   whether it is worth finding out.
4. Otherwise the answer is `'trivial'`. $`K`$ is hyperbolic, so its symmetry group is finite and is realized by a finite
   group acting on $`(S^3, K)`$ (Boyle, Rouse and Williams, *Types of symmetries of knots*, Theorem 3.4 and Proposition
   3.5). If the part that keeps both orientations were not trivial, it would have an element of prime order $`p`$. By
   Smith theory and the Smith conjecture this fixes a circle off $`K`$ or nothing at all, so $`p`$ would be a period or
   a free period, and steps 1 and 2 exclude both (DS, proof of Proposition 6.2).

*Which free periods.* This is Hartley's argument (Corollary to Lemma 4.1) with Mahler measures. The Mahler measure
$`M(f)`$ is the absolute value of the leading coefficient times the product of the $`\max(1, |\alpha|)`$ over the roots
$`\alpha`$. It is multiplicative, and rotating the roots does not change it, so $`M(D) = M(D(t^p)) = M(G)^p`$. As $`D`$
has a factor that is not cyclotomic, so has $`G`$, and then $`M(G) \ge 1.17628`$, because its degree is at most 54
(Mossinghoff, Rhin and Wu; restated by Sawin, Shusterman and Stoll, Section 2). On the other side $`M(f) \le |f|`$,
where $`|f|^2`$ is the sum of the squared coefficients (Landau). Let $`D_0 = D`$ and
$`D_{r+1}(t^2) = D_r(t) D_r(-t)`$. The roots of $`D_{r+1}`$ are the squares of those of $`D_r`$, so
$`M(D)^{2^r} = M(D_r) \le |D_r|`$. Hence $`p`$ is excluded if $`(147/125)^{2^{r+1} p} > |D_r|^2`$ for some $`r`$, as
$`147/125 = 1.176`$. The code compares integers, for $`r = 0, \ldots, 4`$.

*One free period.* A fast test comes first. Let $`h`$ be a noncyclotomic irreducible factor of $`D`$ with multiplicity
$`s`$ and a root $`\alpha`$. If $`p`$ is allowed, $`\alpha^s`$ is a $`p`$-th power in $`\mathbb{Q}(\alpha)`$ (Boyle,
Rouse and Williams, *Obstructions to free periodicity*, Proposition 2.6 and Corollary 2.9). So for a prime $`q = 1`$
modulo $`p`$ that does not divide the leading coefficient of $`h`$, and a simple root $`a \ne 0`$ of $`h`$ modulo $`q`$,
$`a^s`$ is a $`p`$-th power modulo $`q`$. If $`a^{s(q-1)/p} \ne 1`$ modulo $`q`$, then $`p`$ is excluded. If 40 primes
$`q`$ exclude nothing, the condition is decided exactly. The leading coefficient of $`D`$ must be a $`p`$-th power up to
sign (Hartley, (1.5)). Then $`D(t^p)`$ is factored over the integers, and every product of factors that is knot-like of
degree $`d`$ is tried as $`G`$. With $`s = t^p`$ the product over $`i`$ is the determinant of the multiplication by
$`G(y)`$ modulo $`y^p - s`$, a polynomial of degree at most $`d`$ in $`s`$, and it is compared with $`\pm D(s)`$ at
$`d + 1`$ integers.

The group of $`9_{42}`$ is trivial (DS, Proposition 6.1), and the test finds it. The group of $`10_{128}`$ is trivial
too, but its polynomial allows a period 2:

```pycon
>>> from legendrian_links.symmetry_test import trivial_symmetry_test
>>> test = trivial_symmetry_test(grid_9_42)
>>> test.answer, test.reason.name, test.period_primes, test.free_period_primes
('undecided', 'NOT_KNOWN_HYPERBOLIC', (2, 3, 5), (2, 3))
>>> trivial_symmetry_test(grid_9_42, hyperbolic=True).answer
'trivial'
>>> grid_10_128 = GridDiagram.from_xo([5, 1, 9, 4, 3, 2, 8, 7, 6], [9, 8, 2, 1, 7, 6, 5, 4, 3])
>>> test = trivial_symmetry_test(grid_10_128, hyperbolic=True)
>>> test.answer, test.reason.name, test.prime
('undecided', 'PERIOD', 2)

```

If the test stops early, the lists of primes have only those tested so far.

**What the answer means.** The test often stays `'undecided'`, mostly because the polynomial allows a period 2. This
says nothing about the group. `'trivial'` rests on the caller's word that the knot is hyperbolic, which the test does
not check. This cannot be left out: the satellite below, three strands along a trefoil, passes steps 0 to 2:

```pycon
>>> satellite = GridDiagram.from_xo([3, 1, 2, 6, 4, 5, 8, 9, 7, 11, 12, 10, 13, 15, 14],
...                                 [11, 10, 12, 15, 13, 14, 1, 3, 2, 4, 6, 5, 8, 9, 7])
>>> trivial_symmetry_test(satellite).reason.name
'NOT_KNOWN_HYPERBOLIC'

```

**Using the answer.** `compare_legendrian_knots` does not run the test. If the answer is `'trivial'` for one diagram of
the knot, pass `trivial_symmetry=True`. If it is `'undecided'`, a published source or another program may still tell. The
[page on comparing knots](comparing_knots.md#is-the-symmetry-group-trivial) lists the ways and says which of them are proofs.

### 2.9 Transverse knots, braids and augmentation numbers

A *transverse knot* is an oriented knot in $`\mathbb{R}^3`$ along which $`dz - y\,dx > 0`$. `transverse.py` describes
such knots by braids, computes Ng's augmentation numbers of their transverse homology, and uses them to tell two
transverse knots apart. A conjugation of the braids, or a chain of braid moves, can show that two transverse knots are
the same. For closed 3-braids it also uses their classification. It can also try to decide whether a transverse knot is a
transverse stabilization. Ng is *Combinatorial knot contact homology and transverse knots*, arXiv:1010.0451v2, and NT is
Ng and Thurston, *Grid diagrams, braids, and contact geometry*, arXiv:0812.3665v2.

**Braids.** A braid on $`n`$ strands is a word of nonzero integers, read from left to right: `k` is the generator
$`\sigma_k`$ and `-k` its inverse. Strand 1 is on top, and in $`\sigma_1`$ the top strand passes over the second one
(NT, Section 2.2). The closure of a braid is a transverse link. Two braids give the same one exactly when conjugations,
positive stabilizations, which take $`B`$ on $`n`$ strands to $`B\sigma_n`$ on $`n + 1`$ strands, and their inverses lead
from one to the other (the transverse Markov theorem; NT, Proposition 4; Ng, Definition 1.1). With $`w`$ the sum of the
signs of the letters, the self-linking number is $`sl = w - n`$ (Ng, Definition 1.3). Going from $`B`$ to
$`B\sigma_n^{-1}`$ is the *transverse stabilization*, which lowers $`sl`$ by 2.

Ng's table (p. 31) has two braids for $`m(7_2)`$ with $`sl = 1`$:

```pycon
>>> from legendrian_links.transverse import Braid
>>> first = Braid(4, (3, 3, -2, 3, 2, 1, 1, 2, -1))
>>> second = Braid(4, (3, 3, -2, 3, 2, -1, 2, 1, 1))
>>> first.self_linking, second.self_linking, first.n_components
(1, 1, 1)

```

`Braid.shortened()` looks for a shorter word of the same transverse knot. It removes a letter and its inverse if the
letters between them, going around the word, commute with them, and it undoes positive stabilizations, at $`\sigma_{n-1}`$
and at $`\sigma_1`$. It never undoes a negative stabilization, as that is another transverse knot. The functions in the
rest of this section are for knots and refuse a braid whose closure has several components. Section 2.10 is about links.

**The relations.** The braid group acts on the algebra generated by $`a_{ij}`$ with $`i \neq j`$ in $`1, \ldots, n`$ (Ng,
Section 2). The automorphism $`\phi`$ of $`\sigma_k`$ is, for $`i \neq k, k + 1`$,

$$
\begin{aligned}
a_{ki} &\mapsto -a_{k+1,i} - a_{k+1,k}\, a_{ki}, & a_{k+1,i} &\mapsto a_{ki}, & a_{k,k+1} &\mapsto a_{k+1,k}, \\
a_{ik} &\mapsto -a_{i,k+1} - a_{ik}\, a_{k,k+1}, & a_{i,k+1} &\mapsto a_{ik}, & a_{k+1,k} &\mapsto a_{k,k+1},
\end{aligned}
$$

and it keeps the other generators. With one more strand, two matrices $`\Phi^L_B`$ and $`\Phi^R_B`$ are defined by

$$
\phi_B(a_{i,n+1}) = \sum_l (\Phi^L_B)_{il}\, a_{l,n+1}, \qquad \phi_B(a_{n+1,i}) = \sum_l a_{n+1,l}\, (\Phi^R_B)_{li}.
$$

Let $`\hat A`$ have the entries $`a_{ij}`$ below the diagonal, $`-1 - \mu U`$ on it and $`\mu U a_{ij}`$ above it, and let
$`\check A`$ have $`V a_{ij}`$, $`-V - \mu`$ and $`\mu a_{ij}`$ there. Let $`\Lambda`$ be the diagonal matrix with entries
$`\lambda \mu^{-w}, 1, \ldots, 1`$. The *degree 0 transverse homology* of $`B`$ is the algebra modulo all entries of the
two matrices

$$
\hat A - \Lambda\, \Phi^L_B\, \check A \qquad \text{and} \qquad \check A - \hat A\, \Phi^R_B\, \Lambda^{-1}
$$

(Ng, Definition 2.1). The code uses the *hat version*, which has $`U = 0`$ and $`V = 1`$. It is an invariant of the
transverse knot (Ng, Theorem 1.4 (1)).

**Augmentation numbers.** For a prime $`p`$ and nonzero $`\lambda_0, \mu_0`$ in $`\mathbb{F}_p`$, the augmentation number is
the number of ring maps from the hat version to $`\mathbb{F}_p`$ that send $`\lambda`$ to $`\lambda_0`$ and $`\mu`$ to
$`\mu_0`$ (Ng, Definition 5.4). If two transverse knots have different numbers for some $`p, \lambda_0, \mu_0`$, they are
not transversely isotopic (Ng, Proposition 5.5). These are not the augmentations of a Legendrian knot of section 6.

The braid on 1 strand without letters is the unknot with $`sl = -1`$. It has the single relation
$`-1 - \mu U + \lambda V + \lambda \mu`$ (Ng, Example 2.3), so the number is 1 if $`\lambda_0 (1 + \mu_0) = 1`$ and 0
otherwise. The two braids of $`m(7_2)`$ have the numbers 0 and 5 at $`p = 3`$, $`\lambda_0 = 2`$ and $`\mu_0 = 1`$, as
in Ng's table:

```pycon
>>> from legendrian_links.transverse import augmentation_number, augmentation_numbers
>>> augmentation_numbers(Braid(1), 3)
{(1, 1): 0, (1, 2): 0, (2, 1): 1, (2, 2): 0}
>>> augmentation_number(first, 3, 2, 1), augmentation_number(second, 3, 2, 1)
(0, 5)

```

**How the relations are made smaller.** The entries of $`\Phi^L_B`$ and $`\Phi^R_B`$ grow quickly with the length of the
word. For $`B = B_1 B_2`$ the algebra is isomorphic to the one with the relations

$$
\Phi^L_{B_1^{-1}} \hat A - \Lambda\, \Phi^L_{B_2} \check A \qquad \text{and} \qquad
\check A\, \Phi^R_{B_1^{-1}} - \hat A\, \Phi^R_{B_2} \Lambda^{-1},
$$

where $`\Lambda`$ still has the writhe of the whole braid $`B`$ (Ng, footnote 4 on p. 29). With $`B_1`$ half of the word,
the entries come from words of half the length. Rotating the word is a conjugation, so `best_split` tries the rotations
and takes the one with the fewest terms. It gives a rotation up once it is too large, and spends at most a fifth of the
limit below on the search.

The matrices are built letter by letter from the left, by the chain rule
$`\Phi^L_{B\sigma} = \Phi^L_\sigma(\phi_B(A))\, \Phi^L_B`$ and $`\Phi^R_{B\sigma} = \Phi^R_B\, \Phi^R_\sigma(\phi_B(A))`$
(Ng, p. 22, for $`\Phi^L`$). A letter changes only two rows or two columns.

**How the zeros are counted.** Products in $`\mathbb{F}_p`$ commute, so the number is that of the common zeros of
commuting polynomials in the $`n(n - 1)`$ variables $`a_{ij}`$, and $`x^p = x`$ keeps the exponents below $`p`$
(`count_zeros`):

1. While some equation is $`c x + g`$ with a constant $`c \neq 0`$ and $`g`$ without $`x`$, put $`-g / c`$ in place of
   $`x`$ everywhere, the cheapest such step first.
2. If there is none, go through the $`p`$ values of the variable in the most terms, and add up the counts.
3. A variable that is in no equation any more gives a factor $`p`$.

**The limit.** `max_steps`, by default 5,000,000, limits the work for one number: the products of terms, and the terms
read, for the relations and for the count. It does not count seconds, so an answer does not depend on the computer. A
number that needs more raises `StepLimitError`, which means that it is not known. There is no partial count. On braids
with 5 to 9 strands a number at the default limit took up to about 5 seconds, and the whole program up to 270 MB of
memory.

**From a grid to a braid.** In a grid (section 2.6) the columns go from X to O, the rows from O to X, and the vertical
segments pass over. A row that runs to the left is replaced by two pieces that run to the right, under all columns: from
the O to the right edge, and from the left edge to the X. This is a braid (NT, Section 2.4), and its closure is the
*positive transverse pushoff* of the Legendrian knot of the grid. To read off the word, keep the heights of the strands
as a list from the top. At the left edge these are the rows whose X is to the left of their O. In each column the strand
at the height of the X moves to the height of the O. Each time it passes a strand on the way down, from place $`i`$ to
place $`i + 1`$, it writes `i`, and on the way up, from place $`i + 1`$ to place $`i`$, it writes `-i`. For the grid of
NT, Figures 1 and 5:

```pycon
>>> from legendrian_links.grid_diagrams import GridDiagram
>>> from legendrian_links.transverse import transverse_pushoff
>>> transverse_pushoff(GridDiagram.from_xo([1, 5, 4, 3, 2, 7, 6], [4, 2, 7, 1, 6, 5, 3]))
Braid(n_strands=3, word=(-2, 1, 2, 2, 1, 1))

```

The pushoff has $`sl = tb - rot`$ (Etnyre, *Legendrian and transversal knots*, arXiv:math/0306256v2, Lemma 2.22). It does
not change under Legendrian isotopies and negative stabilizations, and a positive stabilization is a transverse
stabilization of it (NT, Proposition 3 and Table 1). A plat is first turned into a grid of the same oriented Legendrian
knot, and this grid is made smaller (`reduce_grid`, section 2.7).

**The orientation counts.** Reversing a Legendrian knot changes the sign of rot, and can change the numbers.
`PlatDiagram` orients its knot by a rule of its own (section 2.4), so the plat that `PlatDiagram.from_grid` makes of a
grid can have the reverse of the grid's knot. `orientation_flips=[True]` gives the other orientation.

**The normal form of a braid.** `algebra/braid_conjugacy.py` decides whether two words are the same braid, with the
*band generators* of Birman, Ko and Lee (BKL, *A new approach to the word and conjugacy problems in the braid groups*,
arXiv:math/9712211v2). For $`n \geq t > s \geq 1`$ these are

$$
a_{ts} = (\sigma_{t-1} \cdots \sigma_{s+1})\, \sigma_s\, (\sigma_{s+1}^{-1} \cdots \sigma_{t-1}^{-1})
$$

(BKL, (4)). The *fundamental braid* is $`\delta = \sigma_{n-1} \cdots \sigma_2 \sigma_1`$, and $`\delta^n`$ is central.

- The *canonical factors* are the positive braids between the trivial braid $`e`$ and $`\delta`$. They correspond to the
  noncrossing partitions of $`\{1, \ldots, n\}`$: a block $`t_1 > \cdots > t_j`$ stands for
  $`a_{t_1 t_2} a_{t_2 t_3} \cdots a_{t_{j-1} t_j}`$ (BKL, Theorem 3.4). There is a Catalan number of them (BKL,
  Corollary 3.5). The code keeps a factor as its permutation, in which every element of a block goes to the next larger
  one and the largest to the smallest.
- The complements of a factor $`A`$ are the factors with $`A A^* = A' A = \delta`$. The *meet* of two factors is their
  largest common left factor, and its blocks are the intersections of their blocks (BKL, Lemma 4.1).
- $`\tau(A) = \delta^{-1} A \delta`$ moves every index up by 1, mod $`n`$ (BKL, Lemma 2.3).

Every braid is $`\delta^u A_1 \cdots A_k`$ in exactly one way with canonical factors other than $`e`$ and $`\delta`$
such that the meet of $`A_i^*`$ and $`A_{i+1}`$ is $`e`$ for all $`i`$ (BKL, Theorem 3.10). Then $`\inf = u`$ and
$`\sup = u + k`$. Two words are the same braid exactly when their normal forms are equal, which is what `same_braid`
compares:

```pycon
>>> from legendrian_links.transverse import same_braid
>>> same_braid(Braid(3, (1, 2, 1)), Braid(3, (2, 1, 2)))
True

```

**Conjugate braids.** Conjugate braids have the same transverse closure (NT, Proposition 4). `braid_conjugacy` decides
whether two braids are conjugate. Gebhardt is *A new approach to the conjugacy problem in Garside groups*,
arXiv:math/0306199v2; its results hold for the band generators (Example 1.7). For $`X = \delta^u A_1 \cdots A_k`$ with
$`k > 0`$, *cycling* and *decycling* are the conjugations

$$
c(X) = \delta^u A_2 \cdots A_k\, \tau^{-u}(A_1) \qquad \text{and} \qquad
d(X) = \delta^u\, \tau^u(A_k)\, A_1 \cdots A_{k-1}.
$$

1. Cycling until a braid comes back gives the largest $`\inf`$ of all conjugates, and then decycling until one comes
   back the smallest $`\sup`$ (BKL, Theorem 5.1 and p. 30). The conjugates with both are the *super summit set*. If two
   braids have a different $`\inf`$ or $`\sup`$ there, they are not conjugate.
2. The *ultra summit set* has the braids $`Y`$ of the super summit set with $`c^m(Y) = Y`$ for some $`m > 0`$ (Gebhardt,
   Definition 1.16). It is a union of circuits under cycling, and cycling once more until a braid comes back gives one
   of its elements. Two braids are conjugate exactly when their ultra summit sets have a common element (Gebhardt, p.
   7).
3. The other circuits come from one element $`Y`$ of each circuit: add the circuit of $`s^{-1} Y s`$ for each canonical
   factor $`s \neq e`$ with which this lies in the set. It is enough to use the smallest such $`s`$, for left factors
   (Gebhardt, Corollaries 1.18 and 1.20, Theorem 1.21 and Algorithm 1.22). So the code goes through the $`s`$ by their
   number of band generators, and skips $`s`$ if one that worked for this $`Y`$ is a left factor of it.

The search starts from the first braid and stops when it meets the element of the second one. The conjugations on the
way give the braid `by`, with $`b^{-1} X b = Y`$. Two things keep its word short: the power of $`\delta`$ is taken mod
$`n`$, and powers of $`X`$ at the front of $`b`$ are left out, because $`X`$ commutes with them. The word can still be
long. Before the answer is given, $`b^{-1} X b = Y`$ is checked by the normal forms of the words.

`max_steps`, by default 100,000, limits each of up to four searches: one for an element of each ultra summit set, one
for the rest of the first set, and one for the rest of the second set if that one reaches the limit. A step is a
cycling, a decycling or a canonical factor looked at. If there are more canonical factors than steps, only the first
circuit is looked at. Beyond the limit the answer is `'undecided'`, in both orders of the braids.

The two braids of $`m(7_2)`$ above are not conjugate, and the first one is conjugate to its reversed word:

```pycon
>>> from legendrian_links.transverse import braid_conjugacy
>>> braid_conjugacy(first, second).verdict, braid_conjugacy(first, first.mirror()).verdict
('not conjugate', 'conjugate')

```

Braids that are not conjugate can still have the same transverse closure, since positive stabilizations can lead from
one to the other. So `'not conjugate'` alone never shows that two transverse knots are different.

**Braid moves.** `find_braid_moves` looks for a chain of conjugations, positive stabilizations and their inverses, the
*destabilizations*, from one braid to another. Then the two have the same transverse closure (NT, Proposition 4). BM is
Birman and Menasco, *A note on transversal knots which are closed 3-braids*, arXiv:math/0703669v3. Two moves are used:

1. The *destabilization*. If $`\sigma_{n-1}`$ occurs exactly once in a word and $`\sigma_{n-1}^{-1}`$ does not, the word
   is rotated so that this letter is the last one, and the letter is left out.
2. The *swap*. Write $`s = \sigma_{n-1}`$ and $`t = \sigma_n`$. For words $`a`$ and $`b`$ in the $`\sigma_i^{\pm 1}`$
   with $`i < n - 1`$ and an integer $`v \neq 0`$, the braids $`a s^v b s`$ and $`a s b s^v`$ have the same transverse
   closure. With $`c^{-1} X c`$ for $`X`$ conjugated by $`c`$, the steps are:

   - conjugate by $`a s`$, which gives $`s^{v-1} b s a s`$;
   - stabilize, which gives $`s^{v-1} b s a s t`$;
   - conjugate by $`(a s t)^{-1} t^{v-1} s^{-1}`$, which gives $`s a s b s^{v-1} t`$. This uses that $`t`$ commutes with
     $`a`$ and $`b`$, and that $`s t s^k = t^k s t`$ and $`t s t^k = s^k t s`$;
   - destabilize, which gives $`s a s b s^{v-1}`$;
   - conjugate by $`s`$, which gives $`a s b s^v`$.

For $`v = -1`$ the swap is an exchange move (NT, p. 5), and on 3 strands it is a positive flype (BM, p. 2). The same
with $`s^{-1}`$ in place of the last $`s`$ is a negative flype on 3 strands, which can change the transverse knot (BM,
Theorem 3), so it is not used. Conjugation by the half twist sends $`\sigma_i`$ to $`\sigma_{n-i}`$, so both moves are
also made at $`\sigma_1`$. All steps keep $`sl`$ and the number of components. If these differ, there is no search.

The search (`algebra/braid_moves.py`) goes from both braids at once, breadth first through conjugacy classes:

- A class is new if its element of the ultra summit set is not known yet from the same braid. The ultra summit set is
  then listed, in at most 5,000 steps.
- For each class two lists of words are made, each with at most 1,000 words. They start with the word of the class and
  words of the elements of its ultra summit set, and go on with the words that one relation of the braid group leads to.
  One list extends its words in the order in which they came, and the other a shortest one first. Each finds chains that
  the other misses. Every move that a word shows leads to a class.
- When an element of the ultra summit set of a class is known from both braids, the steps on both ways are put together.

`check_braid_moves` replays a chain step by step with `same_braid`, without a search, and no chain is returned that it
does not accept. `max_steps`, by default 100,000, limits the search from each braid. Exchanging the two braids does not
change whether a chain is found. The search is not complete, so a search without a chain proves nothing.

The next two braids have different numbers of strands, and `shortened()` leaves both as they are:

```pycon
>>> from legendrian_links.transverse import check_braid_moves, find_braid_moves
>>> longer, trefoil = Braid(3, (1, 2, 2, 2, -1, 2)), Braid(2, (1, 1, 1))
>>> moves = find_braid_moves(longer, trefoil)
>>> [(move.kind, move.braid.n_strands, move.braid.word) for move in moves]
[('conjugation', 3, (1, 1, 1, 2)), ('destabilization', 2, (1, 1, 1))]
>>> check_braid_moves(longer, trefoil, moves)
True

```

**Closed 3-braids.** `compare_closed_3_braids` decides whether two transverse knots with the same $`sl`$ are the same,
if both are closures of braids on at most 3 strands. It uses the classification of closed 3-braids. BM2 is Birman and
Menasco, *A note on closed 3-braids*, arXiv:0802.1072v2.

*Three strands.* Positive stabilizations keep the transverse knot. So the braid on 1 strand is replaced by
$`\sigma_1 \sigma_2`$, and a word $`B`$ on 2 strands by $`B \sigma_2`$.

*The symbol* (BM2, Section 2.3, from the work of P. J. Xu). On 3 strands the band generators are $`a_1 = \sigma_1`$,
$`a_2 = \sigma_2`$ and $`a_3 = \sigma_1^{-1} \sigma_2 \sigma_1`$, with
$`\delta = a_2 a_1 = a_3 a_2 = a_1 a_3`$. The normal form above is $`\delta^m a_{r_1} \cdots a_{r_s}`$. Take a conjugate
with the largest $`m`$. Cycling moves the first letter past $`\delta^m`$ to the end. Read the letters around this cycle,
and cut it wherever two neighbours are different. The lengths of the blocks are the *tail* $`(l_1, \ldots, l_t)`$, up to
rotation. The code uses the lexicographically smallest rotation. Two 3-braids are conjugate if and only if $`m`$ and the
tail are the same.

*Flypes.* Write $`F(u, v, w, e) = \sigma_1^u \sigma_2^v \sigma_1^w \sigma_2^e`$ for integers $`u, v, w`$ and
$`e = \pm 1`$. A flype leads from $`F(u, v, w, e)`$ to $`F(w, v, u, e)`$, and is *positive* for $`e = 1`$ and *negative*
for $`e = -1`$ (BM2, p. 2). It is *non-degenerate* if the two braids are not conjugate. This holds if and only if
$`|v| \geq 2`$, the numbers $`u, v + e, w`$ are pairwise different, and neither $`u`$ nor $`w`$ is $`0`$, $`e`$ or
$`2e`$ (BM2, Lemma 1 (i)). `flype_forms` finds all $`(u, v, w, e)`$ with a non-degenerate flype such that a given braid
is conjugate to $`F(u, v, w, e)`$. It compares the symbol of the braid with BM2, Table II (p. 7), which holds up to
rotation of the tail. Here $`p, q, r > 0`$, and $`1^k`$ stands for $`k`$ entries 1:

| $`(u, v, w, e)`$ | Symbol |
|---|---|
| $`(p, q, r, 1)`$ | $`(3;\ (p - 2, q - 1, r - 2))`$ |
| $`(-p, q, r, 1)`$ | $`(1 - p;\ (q, r - 1, 1^p))`$ |
| $`(p, -q, r, 1)`$ | $`(2 - q;\ (p - 1, 1^{q-1}, r - 1))`$ |
| $`(p, q, -r, 1)`$ | $`(1 - r;\ (p - 1, q, 1^r))`$ |
| $`(p, q, r, -1)`$ | $`(0;\ (p, q - 1, r))`$ |
| $`(-p, q, r, -1)`$ | $`(-p;\ (q, r + 1, 1^{p-2}))`$ |
| $`(p, -q, r, -1)`$ | $`(-q - 1;\ (r + 1, p + 1, 1^{q-1}))`$ |
| $`(p, q, -r, -1)`$ | $`(-r;\ (p + 1, q, 1^{r-2}))`$ |

The other eight patterns of signs come from the inverse braid, since the inverse of $`F(u, v, w, e)`$ is conjugate to
$`F(-w, -v, -u, -e)`$. The symbol of every form that is found is compared with that of the braid.

*The classification* (BM2, Theorem 1). A link type of braid index 3 has at most two conjugacy classes of 3-braids. If
there are two, a non-degenerate flype joins them. The other closed 3-braids are conjugate to $`\sigma_1^k \sigma_2`$ or
$`\sigma_1^k \sigma_2^{-1}`$. Link types are oriented here. A positive flype is a transverse isotopy (BM2, p. 3), and it
is the swap above. If the class of $`F(u, v, w, -1)`$ has a non-degenerate negative flype and admits no positive one,
the closures of $`F(u, v, w, -1)`$ and $`F(w, v, u, -1)`$ are different transverse knots (BM2, Theorem 3; BM, Theorem
3). A class with a non-degenerate negative flype admits a positive one if and only if $`u = 1`$, $`w = 1`$ or $`v = 2`$
(BM2, Lemma 1 (ii)).

*The decision.* The first of these that holds is the answer for two braids $`X`$ and $`Y`$ on 3 strands with the same
$`sl`$, so with the same exponent sum:

1. `CONJUGATE`, `'same'`: $`X`$ and $`Y`$ are conjugate.
2. `POSITIVE_FLYPE`, `'same'`: they are conjugate to $`F(u, v, w, 1)`$ and $`F(w, v, u, 1)`$.
3. `NEGATIVE_FLYPE`, `'different'`: they are conjugate to $`F(u, v, w, -1)`$ and $`F(w, v, u, -1)`$. The knot types are
   the same. The class of $`X`$ admits no positive flype, since that would lead to $`Y`$, the only other class.
4. `KNOT_TYPES`, `'different'`: none of these. If one of the two has braid index 3, the types are different by the
   classification. Otherwise equal exponent sums leave only $`\sigma_1^k \sigma_2`$ and
   $`\sigma_1^{k+2} \sigma_2^{-1}`$. Their closures are the torus knots $`(2, k)`$ and $`(2, k + 2)`$ with the
   determinants $`|k|`$ and $`|k + 2|`$. These are equal only for $`k = -1`$, and then the half twist conjugates one
   braid to the other.

If a search reaches `max_steps`, the answer is `'undecided'` with the reason `LIMIT`. `'same'` has a chain of braid
moves, which `check_braid_moves` has accepted, and for a flype the answer has the braids that conjugate $`X`$ and $`Y`$
to its two sides. In cases 2 and 3 exchanging $`u`$ and $`w`$ in all forms of $`X`$ must give exactly the forms of
$`Y`$. This and other contradictions, such as equal symbols of braids that are not conjugate, are errors and never
answers.

*Transverse mirrors.* The *transverse mirror* of a transverse knot is the closure of the word in reverse order (Ng,
Definition 4.5). For $`F(u, v, w, e)`$ this word is conjugate to $`F(w, v, u, e)`$ (Ng, p. 25, for $`e = -1`$). So in
case 3 each knot is the transverse mirror of the other. In case 4 a knot can differ from its transverse mirror by its
oriented type, since the mirror has the type of the reverse knot.

The first pair is the first row of BM2, Table III. The second pair is a knot and its transverse mirror:

```pycon
>>> from legendrian_links.transverse import compare_closed_3_braids
>>> braid = Braid(3, (1, 1, 1, -2, -2, 1, 1, -2))
>>> answer = compare_closed_3_braids(braid, Braid(3, (1, 1, -2, -2, 1, 1, 1, -2)))
>>> answer.verdict, answer.reason.name, answer.flype.form
('different', 'NEGATIVE_FLYPE', FlypeForm(u=3, v=-2, w=2, e=-1))
>>> [tuple(symbol) for symbol in answer.symbols]
[(-3, (1, 3, 4)), (-3, (1, 4, 3))]
>>> braid = Braid(3, (-1, -1, 2, -1, 2, -1, 2, 2))
>>> answer = compare_closed_3_braids(braid, braid.mirror())
>>> answer.verdict, answer.reason.name
('different', 'KNOT_TYPES')

```

**Comparing two transverse knots.** `compare_transverse_knots` takes any two of a `Braid`, a `GridDiagram` and a
`PlatDiagram`. It compares $`sl`$ first. If that agrees, it shortens both braids, and if these have as many strands, it
asks whether they are conjugate. If they are not, or if that stays undecided, it compares the numbers, for each $`p`$ in
`primes` (by default 2 and 3) from the smallest on, and for each $`\lambda_0`$ and then $`\mu_0`$. The first difference
ends it. If there is none, it looks for a chain of braid moves between the shortened braids. If it finds none and both
have at most 3 strands, it asks `compare_closed_3_braids`. This step comes last, so it can change only an answer
`'undecided'`. These are the grids drawn in Ng's table for the two braids above:

```pycon
>>> from legendrian_links.transverse import compare_transverse_knots
>>> grid_1 = GridDiagram.from_xo([6, 4, 9, 8, 1, 7, 3, 2, 5], [9, 8, 7, 5, 6, 2, 1, 4, 3])
>>> grid_2 = GridDiagram.from_xo([6, 4, 9, 8, 2, 7, 1, 5, 3], [9, 8, 7, 5, 6, 3, 4, 2, 1])
>>> result = compare_transverse_knots(grid_1, grid_2)
>>> result.verdict, result.reason.name, (result.p, result.lam, result.mu), result.numbers
('different', 'AUGMENTATION_NUMBER', (3, 2, 1), (0, 5))
>>> result = compare_transverse_knots(grid_1, first)
>>> result.verdict, result.reason.name, result.conjugacy.by
('same', 'CONJUGATE_BRAIDS', Braid(n_strands=4, word=(2, 1, 3, 2, 3)))

```

- **`'same'`** means that the transverse knots are transversely isotopic. If the shortened braids are conjugate,
  `result.conjugacy` has them and the braid that conjugates them. Otherwise `result.moves` is the chain. If both knots
  are pushoffs, the oriented Legendrian knots become Legendrian isotopic after enough negative stabilizations of both
  (NT, p. 6). They need not be Legendrian isotopic themselves.
- **`'different'`** means that the transverse knots are not transversely isotopic. If both are pushoffs, the oriented
  Legendrian knots are different too. If $`sl`$ or a number shows it, this says nothing about the knot types. For
  `NEGATIVE_FLYPE` the knot types are the same, and for `KNOT_TYPES` the oriented knot types are different.
  `result.three_braids` has the details for these two.
- **`'undecided'`** means that neither was shown. Equal numbers prove nothing, and neither do braids that are not
  conjugate or a search without a chain. If both shortened braids have at most 3 strands, the answer is `'undecided'`
  only if a search of `compare_closed_3_braids` reaches `max_conjugacy_steps`.
- **Transverse mirrors.** A transverse knot and its transverse mirror always have the same numbers (Ng, Proposition 4.6
  and p. 29). In this program they can be `'different'` only by the classification of closed 3-braids. If the shortened
  braids have more than 3 strands, they are `'same'` or `'undecided'`.
- **`left_out`** lists the $`(p, \lambda_0, \mu_0)`$ at which a number of one of the two needs more than `max_steps`. They
  decide nothing. If the comparison ends with a difference, the places after it were not tried and are not listed.

**Transverse stabilizations.** A transverse knot $`T`$ is a transverse stabilization if there is a transverse knot whose
transverse stabilization is $`T`$. `decide_stabilization` tries to decide this for the closure of a braid, or for the
pushoff of a grid or a plat. It starts at the shortened braid.

*Yes.* Suppose that conjugations, positive stabilizations and destabilizations lead from the braid of $`T`$ to
$`B\sigma_n^{-1}`$ on $`n + 1`$ strands, where $`B`$ is a word on the first $`n`$ strands. Then $`T`$ is the transverse
stabilization of the closure of $`B`$. The moves keep $`T`$ (NT, Proposition 4), and a negative stabilization of a braid
is the transverse stabilization of its closure (NT, Proposition 3; Ng, proof of Proposition 4.1). The closure of $`B`$
has a self-linking number that is larger by 2.

*What a word shows.* Let the letter `-(n - 1)` occur exactly once in a word on $`n \geq 2`$ strands, and `n - 1` not at
all. Write the word as $`u\, \sigma_{n-1}^{-1}\, v`$. Conjugating it by $`u\, \sigma_{n-1}^{-1}`$ gives
$`v\, u\, \sigma_{n-1}^{-1}`$, so $`B = v u`$ on $`n - 1`$ strands. If $`v`$ is empty, the word already has this form.
The same is tried at $`\sigma_1`$, after conjugation by the half twist (`shown_stabilization`).

*The search* (`find_stabilization`). The shortened word is looked at first. Then the search goes through conjugacy
classes as the search for braid moves above does, with the same classes, words and moves, but from one braid only. Every
listed word of a class is looked at when the class is entered, before the moves of any class are followed from there. The
negative stabilization is only ever the end of a chain and never a step in it. `max_move_steps`, by default 100,000,
limits the search, and `check_braid_moves` has accepted every chain that is returned.

*No.* If $`T`$ is a transverse stabilization, $`p`$ is a prime and $`\mu_0 \neq -1`$ in $`\mathbb{F}_p`$, then every
augmentation number of $`T`$ at $`(\lambda_0, \mu_0)`$ is 0 (Ng, footnote 4 on p. 29). So one number that is not 0, at a
$`\mu_0 \neq -1`$, shows that $`T`$ is not a stabilization. Ng names the argument, and this is the proof:

1. $`T`$ is the closure of a braid $`B\sigma_n^{-1}`$ on $`n + 1`$ strands, with $`B`$ a word on the first $`n`$ strands.
   The augmentation numbers depend only on $`T`$ (Ng, Proposition 5.5), so they can be computed from this braid.
2. Look at the entry $`(n, n)`$ of the second matrix above,
   $`\check A - \hat A\, \Phi^R_{B\sigma_n^{-1}}\, \Lambda^{-1}`$. The automorphism of $`\sigma_n^{-1}`$ sends
   $`a_{*n}`$ to $`a_{*,n+1}`$, where $`*`$ is one more strand, and $`B`$ does not touch strand $`n + 1`$. So column
   $`n`$ of $`\Phi^R_{B\sigma_n^{-1}}`$ has 1 in row $`n + 1`$ and 0 elsewhere. The entry $`(n, n)`$ of $`\check A`$ is
   $`-V - \mu`$, and the entry $`(n, n + 1)`$ of $`\hat A`$ is $`\mu U a_{n,n+1}`$. Together the entry is
   $`-V - \mu - c\, \mu U a_{n,n+1}`$. Here $`c`$ is the entry $`(n, n)`$ of $`\Lambda^{-1}`$: $`c = 1`$ for
   $`n \geq 2`$, and $`c = \lambda^{-1} \mu^w`$ for $`n = 1`$, with $`w`$ the writhe of $`B\sigma_n^{-1}`$.
3. The hat version has $`U = 0`$ and $`V = 1`$. There this entry is $`-1 - \mu`$, so $`\mu = -1`$ in the degree 0 hat
   homology of $`T`$. Ng's $`d_{00}`$ on p. 16 is for the infinity version. Without the power of $`U/V`$ in it, it
   becomes the same constant $`-1 - \mu`$ at $`U = 0`$ and $`V = 1`$.
4. A ring map to $`\mathbb{F}_p`$ that sends $`\mu`$ to $`\mu_0`$ sends $`-1 - \mu = 0`$ to $`-1 - \mu_0`$. So it needs
   $`\mu_0 = -1`$. For every other $`\mu_0`$ there is no such map, and the number is 0.

*The numbers.* If the search finds no chain, the function goes through the $`p`$ in `primes`, by default 3 and 5, from
the smallest on, then through $`\lambda_0 = 1, \ldots, p - 1`$, and then through $`\mu_0 = 1, \ldots, p - 2`$. The value
$`p - 1`$ is $`-1`$ and is never used. In $`\mathbb{F}_2`$ the only $`\mu_0`$ is $`1 = -1`$, so `primes` must not have 2.
The first number that is not 0 ends the function. A number that needs more than `max_steps` decides nothing, and
`left_out` lists its place, if it comes before the end.

The first braid shows a stabilization after one conjugation. The second one shows it in none of its rotations, and its
chain goes up to 5 strands. The trefoil is not a stabilization. $`\mathbb{F}_5`$ shows this and $`\mathbb{F}_3`$ does
not:

```pycon
>>> from legendrian_links.transverse import decide_stabilization
>>> result = decide_stabilization(Braid(4, (1, 1, -2, -3, 1)))
>>> result.verdict, result.smaller, [(move.kind, move.braid.word, move.by.word) for move in result.moves]
('yes', Braid(n_strands=3, word=(1, 1, 1, -2)), [('conjugation', (1, 1, 1, -2, -3), (1, 1, -2, -3))])
>>> hidden = Braid(4, (2, 1, -2, 3, 2, -1, -3))
>>> result = decide_stabilization(hidden)
>>> result.verdict, [move.braid.n_strands for move in result.moves]
('yes', [4, 5, 5, 4, 4])
>>> n = result.smaller.n_strands
>>> check_braid_moves(result.braid, Braid(n + 1, (*result.smaller.word, -n)), result.moves)
True
>>> result.braid.self_linking, result.smaller.self_linking
(-3, -1)
>>> result = decide_stabilization(trefoil)
>>> result.verdict, (result.p, result.lam, result.mu), result.number
('no', (5, 1, 2), 1)
>>> decide_stabilization(trefoil, primes=(3,)).verdict
'undecided'

```

- **`'yes'`** gives one transverse knot whose transverse stabilization is $`T`$, the closure of `smaller`. It does not
  say that this is the only one.
- **`'no'`** gives $`p`$, $`\lambda_0`$, $`\mu_0`$ and the number that is not 0.
- **`'undecided'`** proves nothing: not that $`T`$ is a stabilization, and not that it is not one. The search is not
  complete, and all numbers at $`\mu \neq -1`$ for the given primes can be 0 for a knot that is not a stabilization.
  `Braid(2, (1, 1, 1))` over $`\mathbb{F}_3`$ is an example.
- **Legendrian knots.** For a grid or a plat the answer is about the pushoff. A positive Legendrian stabilization becomes
  the transverse stabilization, and a negative one does not change the pushoff (NT, Proposition 3 and p. 6). So `'no'`
  shows that the oriented Legendrian knot is not a positive stabilization. It can still be a negative one. `'yes'` does
  not say that the Legendrian knot itself is a stabilization. The orientation counts.

The next two plats are one Legendrian unknot with its two orientations. It is a stabilization, a negative one for
$`rot = -1`$ and a positive one for $`rot = 1`$:

```pycon
>>> from legendrian_links.plat_diagram import PlatDiagram
>>> for flip in (False, True):
...     plat = PlatDiagram(2, [0], orientation_flips=[flip], lazy_disks=True)
...     print(plat.knots[0]['tb'], plat.knots[0]['rot'], decide_stabilization(plat).verdict)
-2 -1 no
-2 1 yes

```

### 2.10 Transverse links

`transverse_links.py` extends section 2.9 to links. EENS is Ekholm, Etnyre, Ng and Sullivan, *Filtrations on the knot
contact homology of transverse knots*, arXiv:1010.0450v2, and Survey is Ng, *A topological introduction to knot contact
homology*, arXiv:1210.4803v2. The links are given by the braids of section 2.9.

**Components.** The components of the closure of a braid are numbered from 0 by their first strands: component 0 has
strand 1, component 1 the first strand that is not in component 0, and so on. Let $`c(i)`$ be the component of strand
$`i`$, $`w_c`$ the sum of the signs of the crossings of component $`c`$ with itself, and $`n_c`$ its number of strands.
Component $`c`$ alone is the closure of a braid on $`n_c`$ strands with writhe $`w_c`$, so its self-linking number is
$`sl_c = w_c - n_c`$. The linking number of two components is half the sum of the signs of their crossings with each
other. So $`w - n`$ of the whole braid is the sum of the $`sl_c`$ and of twice the linking numbers of all pairs.

```pycon
>>> whitehead = Braid(3, (1, -2, 1, -2, 1))
>>> whitehead.strand_components, whitehead.self_linking_numbers, whitehead.linking_number(0, 1)
((0, 1, 1), (-1, -1), 0)

```

`Braid.shortened()` takes links too, and can number the components in another way, because their first strands change.

**The relations.** They are those of EENS, in its variables, with one $`\lambda_c`$ and one $`\mu_c`$ for each
component. Each strand has a variable $`\tilde\mu_i`$. With $`q = \tilde\mu_k \tilde\mu_{k+1}^{-1}`$, the automorphism
$`\phi`$ of $`\sigma_k`$ is, for $`i \neq k, k + 1`$ (EENS, p. 3),

$$
\begin{aligned}
a_{k,k+1} &\mapsto -a_{k+1,k}, & a_{k+1,k} &\mapsto -q\, a_{k,k+1}, \\
a_{k+1,i} &\mapsto a_{ki}, & a_{ki} &\mapsto a_{k+1,i} - a_{k+1,k}\, a_{ki}, \\
a_{i,k+1} &\mapsto a_{ik}, & a_{ik} &\mapsto a_{i,k+1} - q_i\, a_{ik}\, a_{k,k+1},
\end{aligned}
$$

with $`q_i = 1`$ for $`i < k`$ and $`q_i = q`$ for $`i > k + 1`$. It exchanges $`\tilde\mu_k`$ and $`\tilde\mu_{k+1}`$
and keeps everything else. $`\phi`$ of $`B_1 B_2`$ is $`\phi_{B_1}`$ after $`\phi_{B_2}`$. At the start
$`\tilde\mu_i = \mu_{c(i)}`$. The matrices $`\Phi^L_B`$ and $`\Phi^R_B`$ come from the action with one more strand,
which has the number 0:

$$
\phi_B(a_{i0}) = \sum_j (\Phi^L_B)_{ij}\, a_{j0}, \qquad \phi_B(a_{0j}) = \sum_i a_{0i}\, (\Phi^R_B)_{ij}
$$

(EENS, p. 4). For links it makes a difference that this strand is not the last one (Survey, p. 33). Let $`A`$ have the
entries $`a_{ij}`$ above the diagonal, $`1 + \mu_{c(i)}`$ on it and $`\mu_{c(j)} a_{ij}`$ below it, and let $`A^U`$ have
$`U a_{ij}`$, $`U + \mu_{c(i)}`$ and $`\mu_{c(j)} a_{ij}`$ there. One strand of each component is chosen as the
*leading* one; the code takes the first one. Let $`\Lambda`$ be the diagonal matrix with $`\lambda_c \mu_c^{w_c}`$ at
the leading strand of component $`c`$ and 1 at the other strands (Survey, p. 34). The degree 0 transverse homology is
the algebra modulo the entries of

$$
-\Lambda^{-1} A \Lambda + \Phi^L_B\, A\, \Phi^R_B \qquad \text{and} \qquad A \Lambda + A^U \Phi^R_B
$$

(EENS, Theorem 1.3, with $`V = 1`$). Adding $`\Lambda^{-1}`$ times the second matrix to the first one gives
$`(\Lambda^{-1} A^U + \Phi^L_B A)\, \Phi^R_B`$, and $`\Phi^R_B`$ is invertible (EENS, p. 3). So the entries of

$$
A^U + \Lambda\, \Phi^L_B\, A \qquad \text{and} \qquad A \Lambda + A^U \Phi^R_B
$$

give the same algebra, and the code uses these. The hat version has $`U = 0`$ (EENS, p. 2).

**Augmentation numbers.** The variables of Ng in section 2.9 are others: for a knot, $`\lambda`$ and $`\mu`$ of Ng are
$`-\lambda`$ and $`\mu^{-1}`$ of EENS (Ng, Section 3.4; Survey, p. 35). To keep one convention, the augmentation number
of a link at $`(l_0, \ldots, l_{r-1})`$ and $`(m_0, \ldots, m_{r-1})`$, all nonzero in $`\mathbb{F}_p`$, is the number
of ring maps from the hat version to $`\mathbb{F}_p`$ with $`\lambda_c = -l_c`$ and $`\mu_c = m_c^{-1}`$. This is Ng's
convention for a knot, used for each component of a link. For a knot it is the number of section 2.9. It is an invariant
of the transverse link with numbered components (EENS, Theorem 1.1; Survey, p. 34).

```pycon
>>> from legendrian_links.transverse_links import link_augmentation_number, link_augmentation_numbers
>>> link_augmentation_number(whitehead, 3, (2, 2), (1, 1))
5
>>> {place: number for place, number in link_augmentation_numbers(whitehead, 3).items() if number}
{((1, 1), (2, 2)): 2, ((1, 2), (1, 2)): 2, ((2, 1), (2, 1)): 2, ((2, 2), (1, 1)): 5}

```

**How it is computed.** The matrices are built letter by letter from the left, and the zeros are counted by
`count_zeros` of section 2.9. The size of the matrices depends very much on the rotation of the word. `best_rotation`
gives every rotation the same small number of steps, at $`\mu = 1`$, and 4 times as many in each further round, until
some rotation ends. In that round it takes the one with the fewest terms. This search has `max_steps` for itself. At its
limit it takes the best rotation that has ended by then, and the word as it is if none has. The action depends on the
$`\tilde\mu_i`$ only through their ratios, so it is kept for each tuple of the $`\mu_c`$ up to a common factor. Its
steps count for every number that uses it, so whether a number is found does not depend on which others are asked for.

**Pushoffs of Legendrian links.** `transverse_link_pushoff` reads a braid off a grid or a plat as in section 2.9 (NT,
Section 2.4; a knot in NT can be a link, p. 1). Each component has $`sl = tb - rot`$. The numbering of the components of
the braid need not be that of the diagram.

**Comparing two transverse links.** Two transverse links are different if no numbering of the components of the second
one makes all self-linking numbers, linking numbers and augmentation numbers equal to those of the first one. The same
numbering has to work for everything at once, for all primes. Different numbers under one numbering prove nothing if
another one fits. So `compare_transverse_links` shortens both braids and lists every order of the components in which
the self-linking and linking numbers agree. If there is one and the braids have as many strands, it asks whether they
are conjugate, as in section 2.9. If they are not, or if that stays undecided, it looks for each $`p`$ in `primes` for
an augmentation number that excludes the order. If an order is left, it looks for a chain of braid moves. The unlink of
two components and the Whitehead link agree in both orders, but not in the numbers over $`\mathbb{F}_2`$:

```pycon
>>> from legendrian_links.transverse_links import compare_transverse_links
>>> result = compare_transverse_links(Braid(2), whitehead)
>>> result.verdict, result.reason.name
('different', 'AUGMENTATION_NUMBERS')
>>> [(removed.order, removed.p, removed.lams, removed.mus, removed.numbers) for removed in result.removed]
[((0, 1), 2, (1, 1), (1, 1), (0, 1)), ((1, 0), 2, (1, 1), (1, 1), (0, 1))]

```

If $`b^{-1} X b = Y`$ and strand $`i`$ of $`b`$ ends at place $`p(i)`$, the component of the closure of $`X`$ with
strand $`i`$ goes to the component of the closure of $`Y`$ with strand $`p(i)`$. `order` lists these for the components
of the first link:

```pycon
>>> result = compare_transverse_links(Braid(3, (1, 1, 2, 2, 2)), Braid(3, (1, 2, 2, 2, 1)))
>>> result.verdict, result.order
('same', (1, 0))

```

Along a chain of braid moves, each conjugation sends the components in this way. A positive stabilization adds strand
$`n + 1`$ to the component of strand $`n`$. So the first strands of the components stay the same, and with them their
numbers, also for a destabilization. The order of the chain has to be one of those that are left, and any other one is
reported as an error.

- **`'same'`** means that the transverse links are transversely isotopic, with the components sent along by `order`.
  Other orders can be possible too. For two pushoffs it means the same as for knots.
- **`'different'`** means that no order is left. It does not say whether the two are the same as topological links.
- **`'undecided'`** means that neither was shown. Equal numbers prove nothing, and neither do braids that are not
  conjugate or a search without a chain.
- **`left_out`** has for each of the two links the places $`(p, l, m)`$ at which its number was needed and took more
  than `max_steps`. Such a number excludes no order.

### 2.11 The moves behind an answer, step by step

`move_steps.py` shows the moves behind an answer of sections 2.7, 2.9 and 2.10. `describe_steps` takes the two diagrams
and the answer, and returns sections of steps. Each step has a move, sentences about it, and a picture before and after
it. `save_steps` writes them as one HTML file, with the code in `pages.py` and `data/plat_drawing.js` that the pages of
rulings (section 6.4) and of linearized homology (section 7.2) use too. `steps_page` returns the same page as a string,
and the web app shows it for two knots when its search finds moves (section 2.7). This adds no mathematics and changes no
answer.
DS, NT and BM2 are the papers of sections 2.7 and 2.9.

These answers have moves:

- `'same'` for Legendrian knots: the chain of links of type I.
- `'different'` for them by Theorem 4.2: the links of type I from the first grid to $`A`$ and from the second to $`B`$,
  and the links of type II from $`A`$ to $`B`$. The first section shows $`A`$ and $`B`$ too, with the plan of the
  argument. A last section without steps gives the reason: if the two knots were the same, exchange moves would lead
  from $`A`$ to $`B`$. It says that $`A`$ has no exchange move, or how many grids the exchange class of $`A`$ has.
- `'same'` for transverse knots and links: the conjugation, or the chain of braid moves.
- `'different'` for transverse knots by a negative flype: a conjugation to one side of the flype, the flype, and a
  conjugation from its other side. The flype has a warning that it is not a transverse isotopy.

All others, such as `'undecided'` and a `'different'` by a number, raise `ValueError`. The answer of
`decide_stabilization` is about one knot and has functions of its own, at the end of this section.

**Grids.** The grids on the path of a link are stored up to translation, so two neighbours on it can look quite
different. Here one grid is drawn and changed, and each picture differs from the one before only by the move:

- Every column and every row has a name that moves along with it. A stabilization gives new names to one column and one
  row. So an edge can be followed through all steps.
- Each exchange move on the path becomes a swap of two neighbouring columns or rows of the drawn grid. If only the first
  and the last one will do, a shift by one puts them side by side before.
- A link gives its stabilizations for its grids as they are stored. A shift brings the drawn grid to that position. The
  stabilizations of the first grid are made, and those of the second are undone in reverse order.

A shift is a cyclic permutation of the columns and of the rows. It keeps the Legendrian knot (Ozsváth, Szabó and
Thurston, Lemma 4.3 and Proposition 4.4).

Each section of steps on grids has a `goal`, the drawn grid at its end. The page shows it beside every step. Its columns
and rows have the names that they have after the last step, so an edge that is followed is marked there too.

**Before the first move.** If a knot was given as a plat, or a transverse knot as a grid, further sections come right
after the first one. They show what the program did with the diagram, for the first one and then for the second one:

- *The plat as a grid.* `plat_grid_with_crossings` gives the grid of `to_grid` and the column and row of each crossing of
  the plat. The page shows the plat (`PlatPicture`), the front of the grid and the grid (`ShownGrid`), with the numbers
  1, 2, ... at the crossings, counted from the left in the plat. Every front can be turned into a grid in this way
  (Ozsváth, Szabó and Thurston, proof of Proposition 4.4).
- *A smaller grid,* for transverse knots. These are the links of `reduce_grid` as steps. They are exchange moves and
  undone stabilizations of type I, which keep the Legendrian knot (DS, Theorem 4.1). If the grid is not made smaller,
  this section is left out.
- *The braid of the grid,* for transverse knots. A row whose X is to the left of its O is drawn as two pieces that run to
  the right, one from the O to the right edge and one from the left edge to the X. All rows pass under the columns. This
  is the braid of NT, Section 2.4. `grid_braid_columns` gives the letters of each column, and the braid has a block for
  each column with letters. If the braid is shortened before the comparison, the section says so.

For Legendrian knots the grids have the names of the first page, so an edge can be followed from there. For transverse
knots the edges of the two diagrams have different names, and within one diagram they keep them through these sections.

```pycon
>>> from legendrian_links.move_steps import describe_steps
>>> from legendrian_links.plat_diagram import PlatDiagram
>>> plats = [PlatDiagram(4, [1, 2, 2, 0, 0, 1, 1], orientation_flips=[flip], lazy_disks=True) for flip in (False, True)]
>>> for section in describe_steps(*plats, compare_transverse_knots(*plats)):
...     print(section.name, len(section.steps))
The two braids 0
The first plat as a grid 0
A smaller grid of the first plat 3
The braid of the first plat 0
The second plat as a grid 0
A smaller grid of the second plat 5
The braid of the second plat 0
Conjugation 1

```

Links have none of these sections.

**Braids.** The pictures are words, whose closures are meant. They start at the shortened braids. A conjugation by
$`c`$ gives $`c^{-1} X c`$, and with a long $`c`$ this explains little. So `_single_moves` looks for a path of small
moves from one word to the other:

- It goes from both ends at once, breadth first, through words up to rotation. A move is one relation of the braid
  group at any place of the closed word, or turning the braid over, which is conjugation by the half twist. From each
  end, relations can leave out a pair $`\sigma_i^{\pm 1} \sigma_i^{\mp 1}`$, but never put one in. Read from the first
  word to the second, the moves of the second side go backwards, so there such a pair can appear.
- The pictures show words with a beginning. So where a relation goes across the place at which the closed braid is cut
  open, and at the end, some crossings slide around the closed braid. This is a conjugation too.
- The search can end without a path: when no side has new words, or when the two sides have seen `MAX_PICTURE_WORDS`
  $`= 20{,}000`$ words. Then the conjugation is shown in one step, and the page says so. This does not touch the answer:
  the conjugating braid is known, and the step is checked with it.

A stabilization and a destabilization are one step each. If the word has to be written in another way for them, the same
search looks for the small moves. Where small moves are shown, the page can also show the larger steps alone.

**Links.** A path of small moves conjugates the first braid to the second one, but not always by the braid of the
answer. Two such braids can send the components of a link to different places, and then the pictures would contradict
`order` (section 2.10). So the search keeps the component of each strand at the left edge with every word, and a path
has to end at the right word with the right components. In the next example, turning the braid over already gives the
second word. But only with the slide do the components go where the answer sends them:

```pycon
>>> first, second = Braid(3, (2, 2)), Braid(3, (1, 1))
>>> result = compare_transverse_links(first, second)
>>> result.verdict, result.order
('same', (2, 0, 1))
>>> _, section = describe_steps(first, second, result)
>>> [(step.title, step.after.word, step.after.components) for step in section.steps]
[('Turn the braid over', (1, 1), (2, 1, 0)), ('Slide 1 crossing around', (1, 1), (1, 2, 0))]

```

At the end the first strand belongs to component 1, the second to component 2 and the third to component 0. This is
`order`: it sends component 0 to component 2, 1 to 0, and 2 to 1. In the pictures a component keeps its letter and its
colour, also where its number changes.

**The checks.** `compare_legendrian_knots` does not replay its links before it answers. `describe_steps` checks the
certificate for all answers, before it makes the steps:

- For Legendrian knots by `check_certificate`. For Theorem 4.2 it also lists the exchange class of $`A`$ again and
  checks its size, and that $`B`$ is not in it.
- For a conjugation or a chain of braid moves by `check_braid_moves`, and for links it compares `order` with the moves.
- For a negative flype it asks `compare_closed_3_braids` again, and checks the two conjugations with `same_braid`.

If this fails, the answer does not belong to the two diagrams, and `describe_steps` raises `ValueError`. Then it checks
each step by its two pictures: that it starts where the one before it ends, that the picture after it is what the move
makes of the one before, with the numbers that the sentences name, and that the last step ends at the right diagram. For
grids, steps of type I have to keep tb and rot of $`L_+`$, and steps of type II those of $`L_-`$. Braids are compared by
`same_braid`, and each step has to keep the self-linking and linking numbers of the components. A step that fails is
reported as an error. `save_steps` opens the file only after all this.

The sections before the first move are checked as well, and `RuntimeError` is raised if one is wrong:

- The numbered points are exactly the crossings of the grid. The knot goes through them in the same cyclic order and
  direction as in the plat, over or under in both.
- The letters of each column are found a second time, from the rows that the column crosses. One after the other they are
  the word of the braid that was compared, before it was shortened, and each block has the letters of its column.
- The steps to the smaller grid end at the grid whose braid this is.

**What this proves.** For `'same'` the moves are the proof, together with the theorems that the page names. A
`'different'` also rests on a theorem: on DS, Theorem 4.2, or on BM2, Theorem 3. For Theorem 4.2 it rests on the
caller's word that the symmetry group is trivial too, which nothing here checks.

**A transverse stabilization.** `describe_stabilization`, `stabilization_page` and `save_stabilization` take one knot and
the answer of `decide_stabilization` for it. Only a `'yes'` has moves, and `'no'` and `'undecided'` raise `ValueError`.
The sections are:

- *The braid,* with the pictures of the shortened braid and of the smaller braid $`B`$, what the answer rests on, and
  that $`B`$ need not be the only one. For a grid or a plat it also says that the answer is about the pushoff.
- For a grid or a plat, the sections before the first move, as above.
- The chain of braid moves from the shortened braid to $`B\sigma_n^{-1}`$, drawn as above. If there are no moves, it is
  left out.
- *The stabilization,* with one step, `StabilizationRemoved`. It takes the last strand with its one crossing
  $`\sigma_n^{-1}`$ away. It has a warning that it is not a transverse isotopy: it undoes a transverse stabilization, and
  $`sl`$ goes up by 2.

The shortened braid of the knot has to be the one in the answer, and `check_braid_moves` replays the chain to
$`B\sigma_n^{-1}`$. If this fails, the answer does not belong to the knot, which raises `ValueError`. The last step
changes $`sl`$, so it has a check of its own: the last letter is $`\sigma_n^{-1}`$, the rest of the word is $`B`$, and
$`sl`$ goes up by 2. All other steps are checked as above and have to keep $`sl`$.

```pycon
>>> from legendrian_links.move_steps import describe_stabilization
>>> sections = describe_stabilization(hidden, decide_stabilization(hidden))
>>> [section.name for section in sections[:2]], [section.name for section in sections[-2:]]
(['The braid', 'Conjugation'], ['Conjugation', 'The stabilization'])
>>> step, = sections[-1].steps
>>> step.title, step.before.word, step.after.word
('Remove the last strand with σ₃⁻¹', (2, 2, 1, -2, -3), (2, 2, 1, -2))

```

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

![Three panels. A left cusp of the resolved diagram, with its upper branch labeled mu + 1 and its lower branch mu, as in the front: a walk that comes in along the upper branch and turns downwards goes from mu + 1 to mu, so it subtracts 1. A right cusp of the front, with the same labels. Its resolution, Ng's loop: the two branches cross before the turn, so the loop's upper branch carries the front's lower branch, mu, and its lower branch carries mu + 1; a walk that turns downwards there goes from mu to mu + 1, so it adds 1](figures/maslov_cusp_rules.svg)

*The walks drawn with arrows turn downwards at the cusp. At the left cusp this subtracts 1, and at the right cusp of
the resolved diagram it adds 1, because the crossing of Ng's loop has swapped the branches.*

The walk follows the component's orientation. When it comes back to the start, the difference is the *Maslov
mismatch*, the change in the potential after one turn along the orientation, which equals $`-2\,\mathrm{rot}`$. The
code puts this jump at the base point. The mismatch is also the grading of the variable $`t_j`$ of that component
(section 5.3).

![The trefoil's resolved diagram with the Maslov potential of every line segment after parity normalization: 0 and -1 on the upper component pieces, down to -2 at the bottom, with the base point t0. Under each crossing is its grading: |{1}| = |{2}| = |{3}| = 0 and |{4}| = |{5}| = 1](figures/trefoil_potentials.svg)

**Parity normalization.** A Maslov potential can be shifted by a constant on each component. The code uses this
freedom to make the parity of $`\mu`$ match the orientation (`_normalize_maslov_parity`):

- $`\mu`$ is even on strands oriented left to right, and
- odd on strands oriented right to left.

This matters for signs over the integers (section 5.2).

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
section 5.2: here they build the DGA over $`\mathbb{Z}`$ without looking for augmentations):

```pycon
>>> hopf.set_lch(coeff_mod=0, lazy_augs=True, lazy_bilin=True)     # makes the generators
>>> [(g.symbol, g.grading) for g in hopf.lch_generators]
[({1}, -1), ({2}, 1), ({3}, 1), ({4}, 1)]

```

When some component has $`\mathrm{rot} \neq 0`$, the gradings of its pure chords are only defined mod
$`2\,\mathrm{rot}`$. The LCH DGA is still graded in $`\mathbb{Z}`$, because the $`t_j`$ carry the difference:
$`\vert t_j \vert = -2\,\mathrm{rot}_j`$ (section 5.3). So `lch_grading_mod` is always 0. (Only the base-pointed
DGA of section 6.6 takes another grading modulus.)

The trefoil walkthrough (step 5) shows the potentials of the trefoil segment by segment.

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

![The four kinds of corner](figures/corners.svg)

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
- in the first and last columns: the strips closed off by a cusp (or by a 1-handle, section 8).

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

![The disk segment graph of the trefoil](figures/trefoil_disk_graph.svg)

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
| `C0` | the 1-handle generator, if the segment ends in a 1-handle (section 8) |

Read disk 2's segments from left to right:

1. it starts at the left cusp of strands 0 and 1 (`0.5` is the height of the cusp: a cusp between strands $`i`$ and
   $`i + 1`$ is at height $`i + 0.5`$);
2. it has the chords at `x = 1, 2, 3` on its bottom boundary (three `'d'` corners, which are negative);
3. it ends at the chord of the right cusp at `x = 4` (an `'r'` corner, which is positive).

So it contributes the word `{1}{2}{3}` to the differential of `{4}`. Here are the three disks of the graph above, drawn
on the trefoil's diagram, with the sign of each corner:

![The three disks of the trefoil that start at vertex 0](figures/trefoil_disks.svg)

Disk 0 shows that a strand of the diagram can pass through a disk. At vertex 2, from heights `[0, 1]` to `[0, 2]`,
the disk's bottom boundary goes straight through the crossing `{1}` without turning, so that strip has no corner, and
the other strand of `{1}` enters the disk; it leaves again at `{2}`. The disk is still embedded, since it meets each
column in one strip. The trefoil walkthrough (steps 6 to 8) draws all ten disks.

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
[trefoil walkthrough](trefoil_walkthrough.md) (step 6) draws all ten. Links with several components have such disks
too, and section 9 shows what they are for.

**Cost.** The search is exhaustive. Marking looks at each edge at most once. After that every partial path is the
beginning of a disk, so the cost is at most about the number of disks times their length.

**History.** The library first called the recursive search, which also follows the paths that get stuck. Later it built
the paths from every vertex once, column by column from the right, also from vertices that no disk reaches. The present
search replaced this in December 2026. On one machine it finds the disks of the 3-copy of `m10_132_nv` (56,941 disks) in
1.1 s in place of 3.7 s. For a plat with 24 strands, 191 crossings and six 1-handles (`surface_plat(3)` in
`tests/test_surgery_laurent.py`, 71,969 disks) it takes 2.0 s in place of 11.6 s.

## 5. Legendrian contact homology

### 5.1 The DGA

The *Chekanov–Eliashberg DGA* of a Legendrian link $`\Lambda`$ is the free non-commutative algebra generated by the Reeb
chords of $`\Lambda`$, over the ring $`\mathbb{Z}[t_0^{\pm 1}, \dots, t_{s-1}^{\pm 1}]`$ with one variable for each component. Its differential
counts LCH disks. If a disk has its positive corner at the chord $`a`$, and its negative corners at the chords
$`b_1, \dots, b_k`$ in counterclockwise order starting from $`a`$, it contributes

```math
(\text{sign of the disk}) \cdot (t \text{ monomial of the disk}) \cdot b_1 b_2 \cdots b_k
```

to $`\partial a`$. Then $`\partial`$ is extended to products by the graded Leibniz rule. Chekanov and Eliashberg proved that $`\partial^2 = 0`$,
and that the DGA up to stable tame isomorphism, and so its homology (*Legendrian contact homology*), is an invariant
of the Legendrian link up to Legendrian isotopy. Section 3 of Etnyre and Ng's survey is the reference for all of
this, with many worked examples.

The code builds this DGA in `LCHMixin._set_lch_dga` (in `lch.py`). For each LCH disk, `get_lch_word` reads the
positive chord and the word of negative chords from the counterclockwise boundary, and the term is added to the
differential of the positive chord. The result is an `algebra.DGA`, which holds the gradings, the differentials and
everything computed from them (section 12.4). For a diagram whose disks have not been found, section 5.7 gives the same
DGA without them.

### 5.2 Signs

Over $`\mathbb{Z}`$, each disk has a sign. Following Etnyre and Ng, the sign of a disk is the product of the
*orientation signs* of its corners.

- At a crossing of odd degree, every quadrant has orientation sign $`+1`$.
- At a crossing of even degree, the two quadrants on the left of the under-strand, read along its orientation, have
  orientation sign $`-1`$ (Etnyre and Ng, section 3.1, Figure 4; Ekholm and Ng, section 2.4.C, allow either side
  of the under-strand, which gives an isomorphic DGA). Etnyre and Ng state the rule by crossing sign: their figure
  shades these two quadrants at a positive crossing and none at a negative one. A crossing is positive exactly when
  its strands point the same way (section 2.3), which after the normalization below means even degree. In the
  code's corner names: $`-1`$ on `'r'` and `'d'` when both
  strands point right, and on `'l'` and `'u'` when both point left.

![Three crossings drawn as in the corner figure, with the over-strand going down from left to right, each quadrant labeled with the corner name of a disk that covers it and its orientation sign. Both strands pointing right: the left quadrant 'r' and the upper quadrant 'd' are hatched with sign -1, 'l' and 'u' are +1. Both strands pointing left: the right quadrant 'l' and the lower quadrant 'u' are -1, 'r' and 'd' are +1. Strands in opposite directions (odd degree): every quadrant is +1](figures/orientation_signs.svg)

*The orientation sign of each quadrant, as `DiskCorner.set_lch_orientation` computes it. Each quadrant carries the
corner name of a disk that covers it (section 4.1). The hatched quadrants, with sign $`-1`$, are the two on the left
of the under-strand.*

`DiskCorner.set_lch_orientation` reads these signs from the orientations of the two strands. This works because of
the parity normalization of section 3.1: a crossing has odd degree exactly when its two strands point in opposite
directions. Without that normalization, the crossing signs (read from orientations) and the signs of the Leibniz
rule (read from gradings) would not agree, and $`\partial^2 = 0`$ could fail over $`\mathbb{Z}`$.

**Coefficients.** `coeff_mod=0` means "work over $`\mathbb{Z}`$". With `coeff_mod=p` the coefficients are reduced mod
$`p`$. Augmentations need a field, so with `coeff_mod=0` the code builds the DGA but does not look for augmentations:
`set_lch` raises an error unless `lazy_augs=True`. The examples below use `lazy_augs=True` and `lazy_bilin=True` to
build the DGA without looking for augmentations yet; section 6 does that.

### 5.3 The variables t_j

Each component $`j`$ has a variable $`t_j`$, which commutes with everything and has degree
$`\vert t_j \vert = -2\,\mathrm{rot}_j`$. A disk gets the factor $`t_j^n`$, where $`n`$ counts how many times its
counterclockwise boundary passes the base point of component $`j`$, with `+1` along the orientation of the component
and `-1` against it (Etnyre and Ng, section 3.1).

Every base point lies on its component's topmost column 0 segment (section 2.4), which without 1-handles is the upper
branch of its topmost left cusp. So a disk passes a base point exactly when it starts in column 0 at the strip that
has that segment on its boundary, and `get_lch_disk_t_monomial` only looks at a disk's first segment. (Disks starting
at another left cusp of the same component, such as the trefoil's disks 3 to 5, get no $`t`$.)

The standard unknot is the simplest example. Its plat has two strands and no front crossings, so its only chord comes
from the right cusp. It has two disks, one on each side of that chord.

- The disk with its positive corner on its right (it starts at the left cusp and ends at `{1}`) passes the base
  point against the orientation and gives $`t^{-1}`$.
- The disk to the right of the crossing, the loop of the right cusp, gives 1.

So Etnyre and Ng's formula $`\partial a = 1 + t^{-1}`$ comes out exactly:

```pycon
>>> unknot = ll.PlatDiagram(n_strands=2, front_crossings=[])
>>> unknot.set_lch(coeff_mod=0, lazy_augs=True, lazy_bilin=True)
>>> [[(dc.corner, dc.chord.x) for dc in d.disk_corners] for d in unknot.disks]
[[('r', 1)], [('l', 1)]]
>>> unknot.lch_dga.differentials
{{1}: 1 + 1/t_0}

```

### 5.4 Example: the Hopf link over Z

Here is the LCH DGA of the Hopf link from section 2.3, over $`\mathbb{Z}`$:

```pycon
>>> hopf.set_lch(coeff_mod=0, lazy_augs=True, lazy_bilin=True)
>>> for g, d in hopf.lch_dga.differentials.items():
...     print(g, hopf.lch_dga.gradings[g], '->', d)
{1} -1 -> 0
{2} 1 -> 0
{3} 1 -> 1 + 1/t_0 + {1}*{2}/t_0
{4} 1 -> 1 + 1/t_1 + {2}*{1}/t_1
>>> hopf.lch_dga.check_d_squared()
[]

```

Each chord from a right cusp has the two "unknot" disks, giving $`1 + 1/t`$, and one more disk with two negative
corners at the mixed chords. `check_d_squared` applies $`\partial`$ twice to every generator and lists the generators
where the result is not 0, so the empty list confirms $`\partial^2 = 0`$.

### 5.5 Ng's L-infinity operations

Make the generators of the LCH DGA commute, up to the signs of a graded commutative algebra, and keep the
$`t_i^{\pm 1}`$ as generators. The result is the *commutative Chekanov–Eliashberg algebra*
$`\mathcal{A}^{\mathrm{comm}}`$, here over $`\mathbb{Q}`$. Ng
([arXiv:2311.14614](https://arxiv.org/abs/2311.14614); numbers as in v2) defines operations $`\ell_1, \ell_2, \ell_3,
\dots`$ on it. $`\ell_k`$ takes $`k`$ inputs and has degree $`k - 2`$, $`\ell_1`$ is the LCH differential, and
$`\ell_2`$ is a bracket. The core, `algebra/l_infinity.py`, computes them from combinatorial data, and
`l_infinity_plat.py` makes the data of a plat in $`\mathbb{R}^3`$. The module docstrings give every formula.

**The ingredients.**

- *The data.* Each component is the cyclic list of its chord ends $`a_j^\pm`$ (upper and lower) and base points
  $`b_i`$ along its orientation. A component can have several base points, but `l_infinity_plat` gives each one.
- *The letters.* Each chord has two letters: $`q_j`$, the LCH generator, and $`p_j`$ of degree $`-1 - |q_j|`$. The
  elements of $`\mathcal{A}^{\mathrm{comm}}`$ have no $`p`$.
- *The Hamiltonian* $`h`$ (Definitions 2.12 and 2.15) is the sum over all disks of a sign times the word of the disk's
  boundary, with a $`p`$ at each positive corner and a $`q`$ at each negative one. $`h_k`$ is the part with $`k`$
  letters $`p`$.
- *The bracket* $`\{\cdot, \cdot\}`$ (Definition 2.21) is the derivation in both inputs with $`\{p_j, q_j\} = 1`$. It
  pairs each $`p_j`$ with a $`q_j`$ and removes both.
- *The string coproduct* $`\delta`$ (Definition 2.24) and *the correction* $`B`$ for several base points (Definition
  2.29) do not involve disks. They only depend on the order of the chord ends and base points along the link.

Then $`\ell_1(x) = \{h_1, x\}`$, $`\ell_2(x_1, x_2)`$ is $`\pm\{\{h_2, x_1\}, x_2\}`$ plus a part made from
$`\delta`$ and $`B`$, and $`\ell_k(x_1, \dots, x_k) = \pm\{\dots\{\{h_k, x_1\}, x_2\}, \dots, x_k\}`$ for
$`k \geq 3`$ (Definition 3.3).

**What is proven.**

- For every pointed Legendrian link in $`\mathbb{R}^3`$, over a field of characteristic other than 2, the $`\ell_k`$
  satisfy graded symmetry, the Leibniz rule and the $`L_\infty`$ relations (Propositions 3.4 and 3.6). So $`\ell_2`$
  is a Poisson bracket on the homology of $`(\mathcal{A}^{\mathrm{comm}}, \ell_1)`$ (Corollary 3.7).
- Over a field of characteristic 0, the structure up through $`\ell_2`$, and so the Poisson algebra on homology, is
  invariant under Legendrian isotopy of pointed links with their Maslov potentials (Propositions 5.3 and 5.4).
- Moving a base point through a chord endpoint gives an isomorphism of the whole structure (Proposition 5.6 and the end
  of section 5.2 there).
- On a plat every disk has one or two positive corners (Avdek,
  [arXiv:2104.00505](https://arxiv.org/abs/2104.00505), Theorem 1.2 (1); section 2.2). So $`h = h_1 + h_2`$, and
  $`\ell_k = 0`$ for $`k \geq 3`$ by Definition 3.3. The core computes $`\ell_k`$ for every $`k`$, since its data need
  not come from a plat.

**Example: Ng's Hopf link** (his Figure 3 and Examples 2.6 and 2.16), entered as data. Chords and base points are
numbered from 1, and the first component has two base points:

```pycon
>>> from legendrian_links.algebra.l_infinity import BasePoint, ChordEnd, LInfinityAlgebra, PointedLinkData, parse_word
>>> def ng_upper(j): return ChordEnd(j, upper=True)
>>> def ng_lower(j): return ChordEnd(j, upper=False)
>>> ng_words = ["p_3", "t_1 t_2 p_3", "t_1 q_1 t_3 q_2 p_3", "p_4", "t_3^-1 p_4", "q_2 t_2^-1 q_1 p_4",
...             "t_2 p_2 t_3^-1 p_1"]
>>> ng_hopf = LInfinityAlgebra(PointedLinkData(
...     components=((BasePoint(1), ng_upper(1), BasePoint(2), ng_lower(2), ng_lower(3), ng_upper(3)),
...                 (BasePoint(3), ng_upper(2), ng_upper(4), ng_lower(4), ng_lower(1))),
...     chord_degrees=(-2, 0, 1, 1), base_point_degrees=(2, -2, 0),
...     hamiltonian=tuple((1, parse_word(word)) for word in ng_words)))
>>> ng_q = [ng_hopf.element(f"q_{j}") for j in (1, 2, 3, 4)]
>>> print(ng_hopf.to_string(ng_hopf.l(ng_q[2])))
1 + t_1 t_2 + t_1 t_3 q_1 q_2
>>> print(ng_hopf.to_string(ng_hopf.l(ng_q[0], ng_q[1])))
t_2 t_3^-1 - 1/2 q_1 q_2
>>> print(ng_hopf.to_string(ng_hopf.l(ng_hopf.element("q_1 t_1"), ng_q[1])))
t_1 t_2 t_3^-1 - t_1 q_1 q_2

```

`l(x_1, ..., x_k)` is $`\ell_k`$, on homogeneous elements without $`p`$. `element` reads the strings that `to_string`
writes. `PointedLinkData` checks its input: every chord end appears once, each component has a base point, and every
word of $`h`$ has degree $`-2`$, a letter $`p`$ and is cyclically composable.

**Example: the trefoil as a plat.** $`q_k`$ is the $`k`$-th chord of `pd.chords`, which is the chord `{k}`, and
$`t_i`$ belongs to component $`i - 1`$, so $`t_1`$ here is the $`t_0`$ of section 5.3:

```pycon
>>> from legendrian_links.l_infinity_plat import l_infinity_algebra
>>> trefoil_ops = l_infinity_algebra(ll.PlatDiagram(n_strands=4, front_crossings=[1, 1, 1]))
>>> print(trefoil_ops.to_string(trefoil_ops.h(2)))
p_1 p_2 + p_2 p_3
>>> trefoil_q = [trefoil_ops.element(f"q_{j}") for j in (1, 2, 3, 4, 5)]
>>> for pair in ((0, 1), (1, 2), (0, 2)):
...     print(trefoil_ops.to_string(trefoil_ops.l(*(trefoil_q[j] for j in pair))))
-1 - q_1 q_2
-1 - q_2 q_3
q_1 q_3
>>> left, right = trefoil_ops.master_equation_sides()
>>> left == right, len(left)
(True, 8)

```

The last lines check the *master equation* $`\delta h = \frac{1}{2}\{h, h\}`$ (Proposition 2.32). It involves every
sign of $`h`$, $`\delta`$ and the bracket, so it is the main test of the signs.

**Signs.** The signs of $`h`$ (Ng's Figure 6) are not those of section 5.2. The two agree after a change of signs of
the generators: the differential of `set_lch`, made commutative, becomes $`\ell_1`$ after $`q_j \mapsto -q_j`$ for
every chord of even degree.

### 5.6 The Poisson bracket on H_0

By Ng's Corollary 3.7, $`\ell_2`$ is a Poisson bracket on the homology of $`(\mathcal{A}^{\mathrm{comm}}, \ell_1)`$.
$`\ell_2`$ and the product have degree 0, so the homology in degree 0, $`H_0`$, is a Poisson subalgebra. Over
$`\mathbb{Q}`$ the Poisson algebra on homology is invariant under Legendrian isotopy of pointed links with their Maslov
potentials (his Proposition 5.4), and so is $`H_0`$ with its bracket. `algebra/l_infinity_h0.py` computes $`H_0`$ as a
ring with generators and relations, and the bracket as a table, for the diagrams to which the following method applies.

**The method.** Every $`|t_i|`$ must be 0, which for a plat means rotation number 0 on each component.

- *No chords of negative degree.* Then $`H_0`$ is the ring of polynomials in the $`q_j`$ of degree 0 and the
  $`t_i^{\pm 1}`$, modulo the relations $`\ell_1(q_a)`$ for $`|q_a| = 1`$. The bracket is $`\ell_2`$ modulo the
  relations. It is a derivation in each input, so the brackets of the generators determine it.
- *Removing a pair.* Let $`|q_b| < 0`$ and $`\ell_1(q_a) = u q_b + w`$, where $`u`$ is a nonzero rational number times a
  monomial in the $`t_i^{\pm 1}`$ and $`w`$ does not contain $`q_b`$. After a change of letters, the algebra is a
  smaller algebra with a cancelling pair $`q_a, b'`$ added, where $`\ell_1(q_a) = b'`$. Over $`\mathbb{Q}`$, adding such
  a pair does not change the homology (Etnyre, Ng and Sabloff, Theorem 3.14 and its proof), so neither does removing it.
  The module docstring gives the change of letters. This is repeated as long as a pair can be removed.
- *The bracket in the new letters.* The *lift* of a generator $`x'`$ is its expression in the original letters, which is
  a cycle. $`\{x', y'\}`$ is $`\ell_2`$ of the two lifts, computed in the original algebra and rewritten in the new
  letters.

**What is refused.** `H0Refused` is raised if some $`|t_i|`$ is not 0, or if chords of negative degree are left when no
pair can be removed. A refusal is about the method and the diagram, and does not show anything about the link: the plats
with crossings 1, 3, 2, 3, 2, 1 and 1, 3, 3, 2, 3, 1 on 6 strands differ by a braid relation, and only the first one works.
Refusals are common. Of the 96 two-component atlas links with rotation numbers 0, the method works on the plats of 13. Of
the links without 1-handles in `links.json`, it only works on `unknot` and `m3_1`.

**Example: two plats of the trefoil.** In the plat of section 5.5 there is nothing to remove. In the second plat the pair
$`(q_2, q_1)`$ is removed:

```pycon
>>> from legendrian_links.algebra.l_infinity_h0 import DegreeZeroHomology, check_map
>>> first_h0 = DegreeZeroHomology(trefoil_ops)
>>> second_h0 = DegreeZeroHomology(l_infinity_algebra(
...     ll.PlatDiagram(n_strands=4, front_crossings=[1, 2, 0, 2, 0, 2, 1])))
>>> print(second_h0.summary())
Removed pairs: (q_2, q_1)
Generators: new letter = its lift in the original letters
  q_3 = t_1^-1 q_2 + q_3
  q_4 = q_4
  q_5 = q_5
  q_6 = q_6
  t_1 = t_1
Relations, in the new letters:
  1 + q_3 q_5 + q_4 q_6 + t_1^-1 q_5 q_6 + q_3 q_4 q_5 q_6 = 0
  1 - q_3 - t_1^-1 q_6 - q_3 q_4 q_6 = 0
  1 - q_4 - t_1^-1 q_5 - q_3 q_4 q_5 = 0
Brackets of the generators, in the new letters, before reducing modulo the relations:
  {q_3, q_4} = -t_1^-1 - q_3 q_4
  {q_3, q_5} = 1 + q_3 q_5
  {q_3, q_6} = q_3 q_6
  {q_4, q_5} = -q_4 q_5
  {q_4, q_6} = -1 - q_4 q_6
  {q_5, q_6} = -q_5 q_6
  every other bracket of two generators is 0

```

A new letter is written like the letter that it replaces, so $`q_3`$ means two things here: on the left of its lift it is
the new letter, on the right the original one. Each method says in its docstring which letters it takes and gives.
`class_of` takes a cycle in the original letters and gives its class in the new ones. The relations simplify with a
Groebner basis, which is computed when it is first needed, since it can take much longer than the table:

```pycon
>>> for x in second_h0.groebner_basis:
...     print(second_h0.algebra.to_string(x))
1 + q_6 + q_3 q_5
1 + q_5 + q_4 q_6
1 + t_1
1 + t_1^-1

```

So $`t_1 = -1`$ in $`H_0`$ for this example.

**Comparing two results.** `check_map` takes the images of the generators under a map and, if there is one, under a map
back. It checks that the images of the $`t_i`$ are units, that the relations go to 0, that the map respects the brackets,
and that both compositions are the identity on the generators:

```pycon
>>> trefoil_check = check_map(first_h0, second_h0, {"q_1": "-q_3", "q_2": "q_4", "q_3": "q_6", "t_1": "t_1"},
...     back={"q_3": "-q_1", "q_4": "q_2", "q_5": "-1 - q_2 q_3", "q_6": "q_3", "t_1": "t_1"})
>>> trefoil_check.is_isomorphism
True
>>> wrong_check = check_map(first_h0, second_h0, {"q_1": "q_3", "q_2": "q_4", "q_3": "q_6", "t_1": "t_1"})
>>> wrong_check.units, wrong_check.relations, wrong_check.brackets
(True, False, False)

```

If `is_isomorphism` is True, the two Poisson algebras are isomorphic. If it is False, this only says that these two maps
are not inverse isomorphisms, and nothing about the algebras. The code does not search for maps.

### 5.7 Building the differential by a sweep of the front

For a plat in $`\mathbb{R}^3`$ the differential can be built without listing disks, by one pass over the front from left
to right. The result is the DGA of section 5.1, with the same signs, the same $`t_j`$ and the same order of terms. The
code is in `differential_sweep.py`. The recursion is that of section 6.8 with words in place of values.

**When it is used.** `set_lch` and `lch_base_pointed_dga` use the sweep when the diagram has no 1-handles and its disks
have not been found, that is, after `lazy_disks=True`. If the disks are there, they are used.

```pycon
>>> no_disks = ll.PlatDiagram(n_strands=4, front_crossings=[1, 1, 1], lazy_disks=True)
>>> no_disks.set_lch(coeff_mod=0, lazy_augs=True, lazy_bilin=True)
>>> for g, d in no_disks.lch_dga.differentials.items():
...     print(g, '->', d)
{1} -> 0
{2} -> 0
{3} -> 0
{4} -> 1 + {1}/t_0 + {1}*{2}*{3}/t_0 + {3}/t_0
{5} -> 1 - {1} - {3} - {3}*{2}*{1}

```

The gain is on $`n`$-copies and other large plats. Most of their disks have two positive corners, which LCH does not
use. For the 3-copy of `m10_132_nv` (18 strands, 225 chords), 6,198 of the 56,941 disks are LCH disks. On one machine
the disks take 4.0 s and `set_lch` then takes 0.8 s, while `set_lch` with the sweep takes 0.6 s in all. The sweep itself
is 0.01 s of that, and the rest is mostly sympy.

**The rule.** Number the $`n`$ strands $`0, \dots, n - 1`$ from the top. Between two crossings the sweep keeps a
strictly upper triangular $`n \times n`$ matrix $`D`$. Its entries are sums of signed words in the chords and in one
letter $`z_i`$ for each left cusp $`i`$.

- **Start.** $`D_{2i,2i+1} = z_i`$, and all other entries are 0.
- **At a front crossing** of strands $`k`$ and $`k + 1`$ with chord $`c`$, let $`s_u`$ and $`s_d`$ be the signs of its
  `u` and `d` corners (section 5.2): $`(s_u, s_d)`$ is $`(1, -1)`$ if both strands point right, $`(-1, 1)`$ if both
  point left, and $`(1, 1)`$ otherwise. Then $`\partial c = s_d D_{k,k+1}`$, and the matrix after the crossing is

```math
\begin{aligned}
D'_{k+1,j} &= D_{k,j} + s_u\, c\, D_{k+1,j}, & D'_{k,j} &= D_{k+1,j} & (j > k + 1), \\
D'_{i,k} &= D_{i,k+1} + s_d\, D_{i,k}\, c, & D'_{i,k+1} &= D_{i,k} & (i < k).
\end{aligned}
```

Here $`D'_{k,k+1} = 0`$, and the other entries stay.

- **End.** After the last front crossing, the chord of right cusp $`i`$ has differential $`1 + D_{2i,2i+1}`$.
- **Base points.** In the DGA, $`z_i`$ becomes the base points that a disk passes at left cusp $`i`$ (section 5.3): a
  $`t_j^{\pm 1}`$, or nothing.

**The trefoil.** The strands of `[1, 1, 1]` point right, left, left, right, so $`(s_u, s_d) = (-1, 1)`$ at every
crossing. The base point gives $`z_0 = t_0^{-1}`$ and $`z_1 = 1`$. Write $`x_1, x_2, x_3`$ for the chords of the
crossings.

| After | $`D_{01}`$ | $`D_{02}`$ | $`D_{13}`$ | $`D_{23}`$ |
|---|---|---|---|---|
| the left cusps | $`z_0`$ | 0 | 0 | $`z_1`$ |
| crossing 1 | $`z_0 x_1`$ | $`z_0`$ | $`z_1`$ | $`-x_1 z_1`$ |
| crossing 2 | $`z_0 + z_0 x_1 x_2`$ | $`z_0 x_1`$ | $`-x_1 z_1`$ | $`z_1 + x_2 x_1 z_1`$ |
| crossing 3 | $`z_0 x_1 + z_0 x_3 + z_0 x_1 x_2 x_3`$ | $`z_0 + z_0 x_1 x_2`$ | $`z_1 + x_2 x_1 z_1`$ | $`-x_1 z_1 - x_3 z_1 - x_3 x_2 x_1 z_1`$ |

The entry $`D_{12}`$ is 0 before every crossing, so $`\partial x_1 = \partial x_2 = \partial x_3 = 0`$. The right cusps
have differentials $`1 + D_{01}`$ and $`1 + D_{23}`$ from the last row, which are the last two lines of the output
above.

`differential_words` gives the words themselves. There the chord in column $`x`$ is the number $`x`$, and $`z_i`$ is
$`-(i + 1)`$:

```pycon
>>> from legendrian_links.differential_sweep import differential_words
>>> for terms in differential_words(4, [1, 1, 1], 'rllr')[3:]:
...     print(terms)
[(1, (-1, 3)), (1, (-1, 1)), (1, (-1, 1, 2, 3)), (1, ())]
[(-1, (3, -2)), (-1, (1, -2)), (-1, (3, 2, 1, -2)), (1, ())]

```

**Why it is right, in short.** The docstring of `differential_sweep.py` has the proof in the conventions of the code.

- *Partial disks.* $`D_{ij}`$ is the sum of the signed words of the partial disks that begin at a left cusp and have
  strand $`i`$ on top and strand $`j`$ at the bottom at this place. The word is the chords of the `u` corners from right
  to left, then $`z`$ of the left cusp, then the chords of the `d` corners from left to right. At a crossing such a disk
  goes on without a corner, or it turns at a `u` corner, which puts $`c`$ first in the word, or at a `d` corner, which
  puts $`c`$ last. This is the rule above.
- *The differential.* The LCH disks whose positive corner is a front crossing of strands $`k`$ and $`k + 1`$ are the
  partial disks with these ends, which stop there. Read counterclockwise from that corner, their words are those of the
  partial disks. The corner has the sign $`s_d`$. A right cusp has one more disk, its loop, which gives the 1.
- *No like terms* (this step has not been verified by a person). A word determines the left cusp and the turns, and so
  the partial disk. So every coefficient is $`\pm 1`$, and an entry is a plain list of signed words.
- *Order* (this step has not been verified by a person). The disks are listed by left cusp from the top. For the same
  left cusp, at the first crossing where two disks differ, the one that passes comes before the one that turns. The
  words show this as long as the $`z_i`$ are in place, so the sweep sorts the terms before the base points are put in.

Unlike in section 6.8, $`D_{k,k+1}`$ need not be 0 before a crossing, and nothing is dropped.

**Sources.** Ng, Rutherford, Shende, Sivek and Zaslow ([arXiv:1502.04939v3](https://arxiv.org/abs/1502.04939v3)) have
the rule for one crossing over $`\mathbb{Z}`$. They give a DGA to every piece of a front, with a generator $`a_{ij}`$ for
each pair of strands at its left end (Definition 6.6), and glue the DGA of a front from those of its pieces (Theorem
6.13). For a piece with one crossing $`c`$ they have $`\partial c = a_{k,k+1}`$ (Section 7.2.2) and the map from the
pairs at its right end (proof of Proposition 7.25). This is the rule above with $`(s_u, s_d) = (-1, 1)`$ when
$`\vert c \vert`$ is even and $`(1, 1)`$ when it is odd, and with $`\partial c = +a_{k,k+1}`$. The two agree after $`c`$ is
replaced by $`-c`$ at every crossing whose strands both point right. Cutting a front into pieces goes back to Sivek's
bordered algebra ([arXiv:1004.4929v2](https://arxiv.org/abs/1004.4929v2), Theorem 2.14, over $`\mathbb{Z}/2`$).

**Limits.**

- `set_lch` and `lch_base_pointed_dga` take `max_terms` (default 1,000,000), the most terms the sweep holds at once: those
  of the matrix together with those already given to the front crossings. It stops with a `SweepLimitError` before it
  goes over, and the diagram keeps the DGA it had. The message names the crossing.
- With 1-handles the differential needs the disks. Without them `set_lch` raises a `ValueError` that says to build the
  diagram with `lazy_disks=False` or to call `set_disks()` first.
- Everything else that needs disks still needs them: the PDA (`set_rsft`), the $`L_\infty`$ operations of section 5.5
  and the pictures of disks in the web app.

## 6. Augmentations

### 6.1 What an augmentation is

An *augmentation* of a DGA $`(\mathcal{A}, \partial)`$ to a field $`\mathbb{F}`$ is an algebra map $`\varepsilon \colon \mathcal{A} \to \mathbb{F}`$ with $`\varepsilon \circ \partial = 0`$ that sends every
generator of nonzero degree to 0 (Etnyre and Ng, section 4.1). The code works with $`\mathbb{F} = \mathbb{Z}/p`$.
Section 7.5 is about augmentations to $`\mathbb{Z}`$.

This turns the search for augmentations into polynomial equations.

- An augmentation is decided by its values on the generators of degree 0.
- The condition $`\varepsilon \circ \partial = 0`$ only needs to be checked on generators of degree 1. For any other
  degree, every term of $`\partial a`$ contains a generator of nonzero degree, which $`\varepsilon`$ sends to 0.
- Let $`x_1, \dots, x_m`$ be the degree 0 generators. For each degree 1 generator $`a`$, setting every other generator
  to 0 in $`\partial a`$ leaves a polynomial in the $`x_i`$.
- The augmentations are the solutions of these polynomial equations over $`\mathbb{Z}/p`$. Since $`\mathbb{F}`$ is
  commutative, the $`x_i`$ can be treated as commuting variables.

`DGA.set_aug_data` builds these polynomials: it takes the differentials of degree 1 generators, sets the generators
of nonzero degree to 0, and replaces the non-commuting sympy symbols of degree 0 by commuting ones. The trefoil
walkthrough (step 9) shows the polynomials of the trefoil.

For a DGA graded in $`\mathbb{Z}/m`$ (`grading_mod = m`), "degree 1" means $`1 \bmod m`$. With $`m = 1`$, an ungraded DGA,
every generator has degree $`0 = 1 \bmod 1`$, so every generator is a variable and every differential gives an
equation.

### 6.2 Setting t_j = -1

An augmentation also has to say what each $`t_j`$ goes to. By default the code sets $`t_j = -1`$ before solving
(`coefficient_subs` in `algebra.DGA`; `dga.specialized_differentials` holds the differentials after this
substitution). Mod 2 this is the same as $`t_j = 1`$.

**For knots nothing is lost.** A $`\mathbb{Z}`$-graded augmentation of a knot to a field must send $`t`$ to `-1`
([Leverson, *Augmentations and rulings of Legendrian knots*](https://arxiv.org/abs/1403.4982), Theorem 1.1;
Theorem 3.1 says this for every even grading). For odd gradings it need not: an ungraded augmentation of the
left-handed trefoil can send $`t`$ to any $`-x^2`$ (Leverson, Theorem 1.2), but the code's LCH DGA is always
$`\mathbb{Z}`$-graded.

**For links the default can miss augmentations.**

- An augmentation of a link may send each $`t_j`$ to any nonzero value
  ([Henry and Rutherford](https://arxiv.org/abs/1308.4662), Definition 3.1).
- Leverson's later paper on links (*Augmentations and rulings of Legendrian links in* $`\#^k(S^1 \times S^2)`$,
  Theorem 1.1) shows that every even graded augmentation of a link with base points $`t_1, \dots, t_s`$ satisfies
  $`\varepsilon(t_1 \cdots t_s) = (-1)^s`$. Values of the $`t_j`$ with this product need not have an augmentation: the
  Hopf link has none over $`\mathbb{F}_3`$ at $`(1, 1)`$.
- Her Example 2.10 has an augmentation with $`\varepsilon(t_2)`$ any nonzero value and
  $`\varepsilon(t_3) = \varepsilon(t_2)^{-1}`$.

**Finding the rest: `t_values='all'`.** `set_lch(t_values='all')` builds one DGA for each choice of a unit for each
$`t_j`$ and stores them in `pd.lch_dgas_by_t`, with the counts in `pd.lch_n_augs_by_t`. It keeps `pd.lch_dga` at
$`t_j = -1`$. Units are written between $`-p/2`$ and $`p/2`$, so mod 2 the only unit is written `-1` (for the Hopf
link the only key is `(-1, -1)`). The polyfillable link of section 9.6 has 36
augmentations to $`\mathbb{Z}/3`$ at $`(t_0, t_1) = (-1, -1)`$ and 6 more at $`(1, 1)`$:

```pycon
>>> poly_t = ll.PlatDiagram(n_strands=6, front_crossings=[3, 1, 2, 2, 1, 3, 3])
>>> poly_t.set_lch(coeff_mod=3, t_values='all', lazy_bilin=True)
>>> poly_t.lch_n_augs_by_t
{(-1, -1): 36, (-1, 1): 0, (1, -1): 0, (1, 1): 6}

```

Each choice with augmentations has $`t_0 t_1 = 1`$, as Leverson's theorem says. `t_values` also takes one choice, as a
tuple.

**Back to the Hopf link.** Its generators have degrees $`-1, 1, 1, 1`$ (section 3.2), so there are no degree 0
generators and no equations (section 6.1), and the only augmentation is the zero map:

```pycon
>>> hopf.set_lch(coeff_mod=2)
>>> hopf.lch_dga.specialized_differentials
{{1}: 0, {2}: 0, {3}: {1}*{2}, {4}: {2}*{1}}
>>> hopf.lch_dga.aug_polys, hopf.lch_dga.augmentations
([], [{}])

```

### 6.3 Solving the polynomial equations: the search tree

Finding the points of an algebraic set over a finite field is hard in general, and the number of solutions can be
huge (the number of augmentations of an n-copy grows very fast). The code uses a depth-first search that mixes
simple algebra with case splitting. It lives in `polynomials.py` and is adapted from Steven Sivek's Sage program
`lch.sage`. For plats in $`\mathbb{R}^3`$, section 6.8 has another way, which solves no equations. The main function is

```
polynomials.zero_set(polys, symbols, modulus, ...)
```

Each node of the search (`SolutionSearchNode`) holds some substitutions of values for variables. Running a node
does the following.

1. **Substitute.** Apply the substitutions made so far to the polynomials.
2. **Clean up.** Drop polynomials that became 0. If a nonzero constant appears, the node has no solutions and is
   marked unsolvable.
3. **Solve affine equations.** If a polynomial has degree at most 1, $`a_1 x_1 + \dots + a_m x_m + r`$ with $`r`$ a
   constant, and some coefficient $`a_i`$ is invertible mod $`p`$, solve it for that variable:
   $`x_i = -a_i^{-1} \bigl(r + \textstyle\sum_{j \neq i} a_j x_j\bigr)`$. Record this substitution and repeat steps 1 to 3 until nothing changes.
   (A polynomial such as $`x + y^2`$ is not solved this way, even though it is linear in $`x`$.)
4. **Simplify.** Two simplifications can reveal new affine equations, so if either changes anything, go back to
   step 1. Both only change speed: the search splits into cases anyway and finds the same solutions.
   - *Groebner basis.* At the first node of a search (`groebner_mode='root'`, the default), replace the polynomials
     by a Groebner basis of the ideal they generate, if that basis has no more polynomials. The computation is given 0.1
     seconds (`GROEBNER_TIMEOUT_DEFAULT`); if it takes longer it is abandoned. `groebner_mode='every'` tries a
     Groebner basis at every node, and `'never'` skips it. With `aug_fill_na` a DGA uses `'never'`, so that the same
     augmentations are kept everywhere.
   - *Linear reduction.* At every node, and at the first when the Groebner basis changes nothing,
     `linear_reduce_polys` row reduces the polynomials as vectors of coefficients, eliminating the monomials of
     highest degree first. Any combination of the polynomials with constant coefficients that is affine then shows
     up.
5. **Mark free variables.** A variable that no longer appears in any polynomial can take any value. Instead of
   splitting into $`p`$ cases, it is marked as free (the value `None`).
6. **Branch.** If polynomials are left, pick the unset variable that appears in the most terms of the remaining
   polynomials (ties go to the one that comes first in `symbols`), and make one child node for each of its $`p`$ possible values.
   A term counts once for each variable in it, whatever its power.

A node with no polynomials left is a solution. The search keeps a stack of living nodes and always runs the newest
one, so it goes deep first and the memory it needs stays small: only the path from the root and the siblings along
it.

**History.** `groebner_mode='every'` (a Groebner basis at every node, step 4) was the behavior before December 19,
2026. On four of the slowest Petkova and Schwartz grids it was about 7 to 16 times slower than `'root'` (for example
567 s against 36 s), because about 80% of those bases came back unchanged or larger.

The choices in steps 3 to 6 come from the shape of LCH polynomials.

- Many of them have degree 1, or reach degree 1 after a few substitutions, so affine solving removes many variables
  without branching.
- Branching on the variable that appears most often makes the most polynomials simpler at once.
- Marking free variables avoids enumerating solutions that differ only in variables that the equations do not see.

**Implementation note.** The polynomials are not sympy expressions. They are elements of one sparse polynomial ring
$`\mathbb{Z}/p[x_1, \dots, x_m]`$ (`polynomials.polynomial_ring`, sympy's `ring` with the graded lexicographic order),
shared by the whole tree. A polynomial in this ring is stored as a dictionary from exponents to coefficients, so the
cost of an operation grows with the number of terms rather than with the number of variables.

- A substitution (step 1) is a single ring operation, `compose`, which replaces all the substituted variables at
  once, with no conversion to and from sympy expressions.
- The Groebner basis of step 4 is computed in the same ring with Buchberger's algorithm (`ring_ideal_basis`). Sympy
  also offers F5B, which gives the same reduced basis, but Buchberger was about 15% faster on the atlas searches.
- The branching count of step 6 reads the exponents of each term directly (`_generator_term_counts`).
- Each node stores only the substitutions it added, with a pointer to its parent (`SubsNode`), so the substitutions
  are not copied from node to node.

Here is a small system over $`\mathbb{Z}/3`$, with polynomials $`ab + c + 1`$ and $`a + b`$:

```pycon
>>> from legendrian_links import polynomials
>>> a, b, c = sympy.symbols('a b c')
>>> solutions = polynomials.zero_set([a*b + c + 1, a + b], [a, b, c], modulus=3)
>>> [sorted(s.items(), key=str) for s in solutions]
[[(a, 2*b), (b, 0), (c, 2)], [(a, 2*b), (b, 1), (c, 0)], [(a, 2*b), (b, 2), (c, 0)]]

```

The search solved the affine equation $`a + b = 0`$ as $`a = 2b`$. That left $`2b^2 + c + 1`$, which has degree 2, so
the search branched on $`b`$. In each branch the last polynomial has degree 1 and gives $`c`$:

![The search tree of the small example](figures/search_tree.svg)

The answer keeps $`a`$ as the expression `2*b`. This is a *compressed* solution: values may be expressions in other
variables, and free variables have the value `None`. `expand_zero_set_from_unset` turns compressed solutions into
plain ones, one for each of the $`p^k`$ choices of its $`k`$ free variables:

```pycon
>>> expanded = polynomials.expand_zero_set_from_unset(solutions, modulus=3)
>>> sorted(sorted(s.items(), key=str) for s in expanded)
[[(a, 0), (b, 0), (c, 2)], [(a, 1), (b, 2), (c, 0)], [(a, 2), (b, 1), (c, 0)]]

```

**Implementation note.** `expand_zero_set_from_unset` first writes every value of a compressed solution as a
polynomial in the free variables alone, once, and then evaluates those polynomials with Python integers at each
choice of the free variables, which is much faster than substituting with sympy at every point.

**From solutions to augmentations.** For a DGA, `dga.set_augmentations()`

- runs `zero_set` on `dga.aug_polys`,
- stores the compressed solutions in `dga.augmentations_compressed` and the count in `dga.n_augs`, and,
- unless `decompress=False`, expands them into `dga.augmentations`.

When there are too many to expand (there can be $`2^{100}`$ or more), keep `decompress=False` and work with the
compressed ones: each stands for $`p^k`$ augmentations, where $`k`$ is its number of free variables. The trefoil
walkthrough (step 10) shows a compressed augmentation with a free variable.

**Variants for hard cases.**

- `batch_zero_set`, reached through `set_augmentations(batch_size=...)`, adds the polynomials a batch at a time: it
  solves the first batch and then adds the next batch to each solution.
- `filtered_zero_set`, reached through `set_augmentations(filtered=True)`, does the same one filtration level at a
  time, for filtered DGAs such as the PDA.
- `zero_set(..., existence_only=True)` decides only whether a solution exists, and stops at the first one.

**Portability note.** The Groebner timeout uses a POSIX signal, which only works in the main thread. So in other
threads and on Windows, the Groebner step is skipped. The compressed solutions can then look different (a value can be
1 where it was an expression that equals 1), but they stand for the same augmentations. The web app runs each
computation in the main thread of a separate process, so on POSIX systems it keeps the timeout.
[Troubleshooting](troubleshooting.md#threading-and-groebner-bases) says more about this. The signal can also arrive just after the Groebner computation has finished, while the timer
is being cleared; the search catches that case too and treats it as an ordinary timeout.

### 6.4 Rulings: counting augmentations without solving

A *normal ruling* of a front pairs its strands into eyes.

- The two strands born at a left cusp are partners, and the two strands that die at a right cusp must be partners.
- Partners never cross.
- At every other crossing the two strands either pass through each other or *switch*: each strand turns back into
  the other's path, so the strands keep their partners.
- A switch is *normal* when, in the vertical slice at the crossing, the two eyes that meet there are nested or
  disjoint, not interlaced. A normal ruling has only normal switches.

![The trefoil front three times, each with its two eyes shaded yellow and blue and its switches circled. First ruling: switches at all three crossings {1}, {2}, {3}, so the eyes never cross, giving 3 - 2 + 1 = 2, the term z^2. Second ruling: one switch, at {1}; the eyes cross at {2} and {3} and overlap in the lens between them, giving 1 - 2 + 1 = 0, the term 1. Third ruling: one switch, at {3}, the mirror image of the second, also giving 1. The total is z^2 + 2, the {0: 2, 2: 1} that ruling_polynomial returns](figures/trefoil_rulings.svg)

*The three normal rulings of the trefoil front. Each eye is shaded in its own color, and where the eyes overlap the
colors mix. The switches are circled. Each ruling contributes $`z`$ to the power (switches − right cusps +
components), as the ruling polynomial below explains, so the total is $`z^2 + 2`$.*

**Grading.** The ruling is $`\rho`$-graded when every switch is at a crossing whose degree (the grading of its chord,
section 3.2) is $`0 \bmod \rho`$. Here $`\rho = 0`$ means $`\mathbb{Z}`$-graded and $`\rho = 1`$ ungraded, and
$`\rho`$ must divide $`2\,\mathrm{rot}`$ of every component, that is $`2\gcd`$ of the rotation numbers (Leverson's
$`2r(\Lambda)`$). ($`\rho`$ plays the role of `grading_mod` for the DGA: a
$`\rho`$-graded augmentation is one of the DGA graded mod $`\rho`$.)

**The ruling polynomial.** The *ruling polynomial* sums $`z^{\#\text{switches} - \#\text{right cusps} + \#\text{components}}`$
over the $`\rho`$-graded normal rulings. It is a Legendrian isotopy invariant, and it is cheap: `rulings.py` sweeps
the front from left to right, keeping only the current pairing of the strands and a count of rulings by number of
switches, so it never looks at disks or polynomial equations. For knots the convention is Chekanov and Pushkar's, the
one in Chongchitmate and Ng's atlas; for a link with $`c`$ components it is $`z^c R(z)`$ in Henry and Rutherford's
notation.

```pycon
>>> trefoil_r = ll.PlatDiagram(n_strands=4, front_crossings=[1, 1, 1])
>>> trefoil_r.ruling_polynomial()
{0: 2, 2: 1}
>>> figure_eight = ll.PlatDiagram(n_strands=4, front_crossings=[1, 2, 2, 0, 0, 1, 1])    # as in section 7.3
>>> figure_eight.ruling_polynomial(rho=0), figure_eight.ruling_polynomial(rho=1)
({0: 1}, {0: 1, 2: 1})

```

So the trefoil has ruling polynomial $`z^2 + 2`$, and the figure eight knot has one graded ruling and two ungraded ones.
The answer is

- a dict from the exponent of $`z`$ to the number of rulings,
- `{}` when there are no $`\rho`$-graded rulings, and
- `None` when $`\rho`$ does not divide $`2\,\mathrm{rot}`$ of every component.

For links, the degrees of crossings between two components depend on the Maslov potential chosen on each component.
`ruling_polynomial` uses the potentials of the `PlatDiagram`, and its argument `maslov_shifts` shifts the potential
of each component.

**Rulings count augmentations.** A front has a $`\rho`$-graded normal ruling exactly when its DGA has a
$`\rho`$-graded augmentation (Fuchs, Sabloff, Leverson). Henry and Rutherford (Theorem 1.1) show more: the ruling
polynomial fixes the number of $`\rho`$-graded augmentations to every finite field $`\mathbb{F}_q`$. For $`\rho = 0`$
and $`\rho = 1`$, with $`P(z)`$ the polynomial that `ruling_polynomial` returns (this document's convention, not Henry
and Rutherford's $`R`$), the number is

```math
q^{(\chi^* + c)/2}\, P(z), \qquad z = q^{1/2} - q^{-1/2},
```

where $`c`$ is the number of components and $`\chi^*`$ is Ng and Sabloff's Euler characteristic

```math
\chi^* = \sum_{k \geq 0} (-1)^k a_k + \sum_{k < 0} (-1)^{k+1} a_k,
```

with $`a_k`$ the number of generators of degree $`k`$. (For $`\rho = 1`$ every degree is 0, so $`\chi^*`$ is the
number of generators.) Two checks:

- **Trefoil.** With three generators of degree 0 and two of degree 1, $`\chi^* = 1`$, so over $`\mathbb{Z}/3`$ there
  should be $`3 \cdot (\tfrac{4}{3} + 2) = 10`$ augmentations.
- **Figure eight knot.** With generators of degrees $`-1, -1, 0, 0, 0, 1, 1, 1, 1`$ (section 7.3),
  $`\chi^* = 2 + 3 - 4 = 1`$ and $`P = 1`$, so over $`\mathbb{Z}/2`$ there should be $`2`$, as section 7.3 finds.

The search of section 6.3 agrees:

```pycon
>>> trefoil_r.set_lch(coeff_mod=3, lazy_bilin=True)
>>> trefoil_r.lch_dga.n_augs
10
>>> figure_eight.set_lch(coeff_mod=2, lazy_bilin=True)
>>> figure_eight.lch_dga.n_augs
2

```

**Normalized counts.** `rulings.henry_rutherford_number` computes Henry and Rutherford's normalized count from a
ruling polynomial. Their count lets each $`\varepsilon(t_j)`$ be any unit, while the default DGA fixes $`t_j = -1`$
(section 6.2). For knots the two agree for even $`\rho`$, and for odd $`\rho`$ over $`\mathbb{F}_2`$ and
$`\mathbb{F}_3`$ (section 6.2; in these two fields every value $`-x^2`$ of a unit $`x`$ is $`-1`$). For links the
default can find fewer. `tests/test_rulings.py` compares
the two counts over $`\mathbb{F}_2`$ and $`\mathbb{F}_3`$, where every unit is $`\pm 1`$, after adding up the
augmentations over every choice $`t_j = \pm 1`$.

**The number itself.** `rulings.augmentations_over_units` gives the number of $`\rho`$-graded augmentations of a plat in
$`\mathbb{R}^3`$ to $`\mathbb{F}_q`$, over all choices of units $`t_j`$ together, for every $`\rho`$ that divides
$`2\,\mathrm{rot}`$ of every component. It is the sum over the $`\rho`$-graded normal rulings of

```math
(q - 1)^{j + c}\, q^r
```

(Henry and Rutherford, [arXiv:1308.4662v2](https://arxiv.org/abs/1308.4662v2), Theorem 3.4 and the proof of Theorem
1.1). Here $`j`$ is the number of switches minus the number of right cusps, $`c`$ is the number of components, and $`r`$
is the number of *returns* of degree $`0 \bmod \rho`$, plus the number of right cusps when $`\rho = 1`$. A return is a
crossing without a switch where the two eyes are interlaced just before it. The function uses the sweep of
`ruling_polynomial` and multiplies by $`q`$ at each return.

For the trefoil, the ruling with three switches gives $`(q - 1)^2`$. Each of the other two has one switch and one
return, and gives $`q`$. The sum is $`(q - 1)^2 + 2q = q^2 + 1`$:

```pycon
>>> from legendrian_links import rulings
>>> trefoil_front = rulings.ruling_front(trefoil_r)
>>> rulings.augmentations_over_units(trefoil_front, q=3)
UnitsCount(number=10, exact=True)

```

`exact` says whether the number is also the number at $`t_j = -1`$. It is when no other units can occur: over
$`\mathbb{F}_2`$, for a knot with $`\rho`$ even, and for a knot over $`\mathbb{F}_3`$. It also is when the number is 0.
Otherwise the number is an upper bound at $`t_j = -1`$, and at every other choice of units. Section 6.8 uses it to choose
how to find the augmentations.

#### Listing the rulings

`normal_rulings` lists the $`\rho`$-graded normal rulings of a plat in $`\mathbb{R}^3`$ one by one. The definition is
Leverson's ([arXiv:1403.4982](https://arxiv.org/abs/1403.4982), Definition 2.8 and Figure 7; for links
[arXiv:1510.06071v1](https://arxiv.org/abs/1510.06071v1), Definition 2.11). Each ruling has its switches, the eye of the
strand in each place before each crossing and at the right end, and its power of $`z`$. Crossings are numbered from 1 at
the left, and eye $`j`$ starts at the $`j`$-th left cusp from the top. The figure eight knot has two ungraded rulings:

```pycon
>>> figure_eight = ll.PlatDiagram(n_strands=4, front_crossings=[1, 2, 2, 0, 0, 1, 1])
>>> found = rulings.normal_rulings(figure_eight, rho=1)
>>> [(ruling.switches, ruling.power) for ruling in found.rulings]
[((3, 4, 7), 2), ((7,), 0)]
>>> found.degrees
(0, 1, -1, 1, -1, 0, 0)
>>> found.rulings[0].eyes[2], found.rulings[0].eyes[-1]
((1, 2, 2, 1), (2, 2, 1, 1))

```

Just before crossing 3, eye 1 is in the first and the last place, and eye 2 is nested in it. So a switch is allowed there
for $`\rho = 1`$. For $`\rho = 0`$ it is not, as crossing 3 has degree $`-1`$, and only the second ruling is left.

**No dead ends.** A search from left to right alone would follow many pairings that cannot close at the right cusps. So
a first sweep goes from right to left. It finds for each crossing the pairings from which the right end can be reached.
Without a switch the pairing before a crossing is the one after it with the two strands exchanged, and with a switch it is
the same one. The search from the left then takes only steps to such pairings, so each of its paths ends in a ruling.

**Order and limits.** At the first crossing where two rulings differ, the one with a switch there comes first. The search
stops after `max_rulings` rulings, so the others cost no time. Their number comes from the sweep for the ruling
polynomial, and it is `found.number`. `max_pairings` limits the pairings that this sweep keeps, and also those that the
sweep from the right keeps. Beyond it there is a `SweepLimitError`.

**The page.** `save_rulings` in `ruling_pages.py` writes the rulings as an HTML page. Between two crossings an eye is
shaded between its two strands. At a switch its edge goes to the crossing and back, and at another crossing along its
strand. The front is drawn by the part of `data/plat_drawing.js` that the page of the linearized homology (section 7.2)
uses too. Before the file is written, `check_rulings` checks the list with code that the list does not use:

- Every ruling starts at the left cusps and closes at the right ones. Its eyes are exchanged at the crossings without a
  switch and stay at the others. The two eyes at a switch are disjoint or nested, and its degree is 0 mod $`\rho`$. The
  power of $`z`$ is right.
- The rulings are in their order, so none is there twice. `found.number` is the sum of the coefficients of the ruling
  polynomial.
- If all rulings are listed, their terms add up to the ruling polynomial.
- If the limit cut the list off, it has `max_rulings` rulings, and none before the last one is left out. For this, the
  rulings that come before the last one are counted. Such a ruling agrees with the last one up to some crossing, and has a
  switch there where the last one has none. So for each crossing where the last one could have a switch but has none, a
  sweep from there to the right end counts the ways to go on after a switch. Each of these sweeps has the limit
  `max_pairings` to itself. It keeps only pairings that the sweep of the whole front keeps too, so it stays within a limit
  that was enough for the list.

If something is wrong, there is a `RuntimeError` and no file.

#### Rulings with 1-handles

For a link in $`\#^k(S^1 \times S^2)`$ (section 8) the rulings are [Leverson's](https://arxiv.org/abs/1510.06071)
(Definition 2.11). They satisfy the conditions above, and one more: at the two ends of the front, which the handles
glue together, each handle strand is paired with a strand of the same handle, by the same pairing at both ends.

**How the code sweeps.** A plat has its handle strands at the top of both ends, in the same order. So `rulings.py`
starts the sweep from every such pairing of the handle strands (with the cusp strands below paired as usual), and
keeps the rulings that end where they started.

**Grading of handle pairs.** A pair of handle strands need not meet a cusp. So being $`\rho`$-graded also asks that the
upper strand of each pair have Maslov potential one more than the lower one, mod $`\rho`$, as every pair born at a
cusp does.

- The published version of Leverson's paper (Pacific J. Math. 288 (2017), Definition 2.14) asks this of every pair;
  the arXiv version grades only the switches. The code follows the published definition.
- Her proof of Theorem 1.3 needs it: the augmentation she builds from a ruling sends $`c^0_{ij}`$ to 1 for each pair
  $`i < j`$, and $`|c^0_{ij}| = \mu(i) - \mu(j) - 1`$.

Without this condition, two parallel strands through one handle would have a graded ruling and no graded augmentation:

```pycon
>>> two_circles = ll.PlatDiagram(n_strands=2, front_crossings=[], num_one_handle=1, num_strands_per_handle=[2])
>>> two_circles.ruling_polynomial(rho=1), two_circles.ruling_polynomial(rho=0)
({2: 1}, {})
>>> two_circles.ruling_polynomial(rho=0, maslov_shifts=[1, 0])
{2: 1}

```

What Leverson proves about rulings with handles, and what the tests check:

- the ruling polynomial is still a Legendrian isotopy invariant (her Theorem 1.2);
- a $`\rho`$-graded ruling exists exactly when a $`\rho`$-graded augmentation to a field does (Theorem 1.3);
- a handle with an odd number of strands has neither (Corollary 4.3);
- her Example 2.5 (Figure 6), redrawn as a plat in `tests/test_rulings.py`, gives the $`z^{-1} + z`$ of her Example
  2.15 (2.17 when published) as $`z^2 + z^4`$ (three components);
- the tests also check [Lavrov and Rutherford's](https://arxiv.org/abs/1206.5437) 2-graded ruling polynomials of
  the links $`A_\lambda A_{-\mu}`$ in $`S^1 \times S^2`$ (Theorem 4.6), for every $`|\lambda| + |\mu| \leq 7`$.

### 6.5 Homotopy of augmentations

**Definition.** Two augmentations $`\varepsilon_1, \varepsilon_2`$ are *DGA homotopic* when
$`\varepsilon_1 - \varepsilon_2 = K \circ \partial`$ for a map $`K`$ of degree $`+1`$ that is an
$`(\varepsilon_1, \varepsilon_2)`$-derivation,

```math
K(xy) = K(x)\,\varepsilon_2(y) + (-1)^{|x|}\varepsilon_1(x)\,K(y).
```

**How it relates to the augmentation category.**

- For a knot with one base point, DGA homotopy is isomorphism in the augmentation category $`\mathcal{A}ug_+`$
  (section 6.6; NRSSZ, [arXiv:1502.04939](https://arxiv.org/abs/1502.04939) v3, Proposition 5.19, with DGA
  homotopy as in their Definition 5.15), unless `grading_mod` is 1. There $`t`$ has degree $`-1`$ mod 1, so a homotopy
  can be nonzero on $`t`$, while the code takes $`K(t) = 0`$, so its classes can be finer.
- For links (one base point per component), DGA homotopy is still an equivalence relation, and homotopic
  augmentations still have isomorphic linearized homology. But its classes are not the isomorphism classes of
  $`\mathcal{A}ug_+`$: over $`\mathbb{F}_3`$ the Hopf link of section 6.6 has 7 homotopy classes and 4 isomorphism
  classes. By the proof of Proposition 7 of Ng, Rutherford, Shende and Sivek
  ([arXiv:1511.06724](https://arxiv.org/abs/1511.06724) v1), $`\varepsilon_1`$ and $`\varepsilon_2`$ are isomorphic
  exactly when they agree on every $`t_j`$ and there are units $`d_j`$, one for each component, such that
  $`\varepsilon_1`$ is DGA homotopic to $`a \mapsto d_{r(a)} d_{c(a)}^{-1} \varepsilon_2(a)`$, unless `grading_mod` is
  1, again because the code takes $`K(t_j) = 0`$. Here $`r(a)`$ and
  $`c(a)`$ are the components of the upper and lower ends of $`a`$. For a knot the units cancel. For links,
  `aug_category.isomorphism_classes` finds the isomorphism classes (section 6.6).

**Reduction to linear algebra.** `algebra/homotopy.py` turns the definition into a linear system.

1. Both sides are derivations, so it is enough to check the equation on generators.
2. $`\varepsilon_1 - \varepsilon_2`$ lives on degree 0, and $`K`$ on degree $`-1`$.
3. Every sign is $`+1`$: the term of $`K(w_1 \cdots w_k)`$ with $`K`$ on $`w_i`$ has sign
   $`(-1)^{|w_1| + \cdots + |w_{i-1}|}`$, and it vanishes unless $`\varepsilon_1`$ is nonzero on
   $`w_1, \dots, w_{i-1}`$, which then all have degree 0.
4. So the equation for a degree 0 generator $`g`$ is $`(\varepsilon_1 - \varepsilon_2)(g) = \sum_x M_{gx} K(x)`$,
   where $`M`$ is the bilinearized differential from degree 0 to degree $`-1`$ (the slots of section 7.2, with
   $`\varepsilon_1`$ on the left of $`x`$ and $`\varepsilon_2`$ on the right).

So $`\varepsilon_1 \simeq \varepsilon_2`$ exactly when $`\varepsilon_1 - \varepsilon_2`$ is in the column span of
$`M`$ over $`\mathbb{Z}/p`$, and `homotopy.homotopy` returns $`K`$ from the chains of `reduce_with_chains`.

**What the code offers.**

- `DGA.are_homotopy_equivalent(aug_1, aug_2)` answers yes or no.
- `DGA.set_homotopy_classes()` groups `self.augmentations` into `homotopy_classes`, by one of two methods:
  - `'pairs'` tests each augmentation against one member of each class found so far with the same linearized
    polynomial;
  - `'orbit'` lists each class directly. It needs an *action order*: an order of the degree 0 generators in which,
    in each term of $`\partial g`$, the degree 0 letters to the right of a degree $`-1`$ letter come before $`g`$.
    Ordering by action is one, since $`\partial`$ lowers action. In such an order every $`K`$ on the degree $`-1`$
    generators determines the augmentation it is a homotopy to. So the class of $`\varepsilon`$ is the image of all
    $`p^{r_{-1}}`$ maps $`K`$, where $`r_{-1}`$ is the number of degree $`-1`$ generators.

  The orbit method is used when there is an action order and there are at most $`\min(2^{16}, n)`$ maps $`K`$, where
  $`n`$ is the number of augmentations.
- `homotopy.homotopy_class_counts(dga)` gives the number of homotopy classes with each linearized Poincaré polynomial,
  without listing the classes, for the $`\mathbb{Z}`$-graded LCH DGA of a knot in $`\mathbb{R}^3`$ with one base point.

**Sizes and numbers of classes.** Take $`\mathbb{Z}`$ gradings and coefficients $`\mathbb{F}_q`$, $`q = p`$.
$`\mathrm{Hom}^0`$ is the degree 0 part of the complex $`\mathrm{Hom}_+(\varepsilon, \varepsilon)`$ of section 6.6,
$`Z^0`$ its closed elements and $`B^0`$ its coboundaries.

1. *The size of an isomorphism class.* For a link in $`\mathbb{R}^3`$ with $`l`$ components and one base point on each,
   the number of augmentations isomorphic to $`\varepsilon`$ in $`\mathcal{A}ug_+`$, over every choice of units $`t_j`$,
   is (NRSS, [arXiv:1511.06724](https://arxiv.org/abs/1511.06724) v1, Corollary 11)

```math
q^{\dim \mathrm{Hom}^0 - \dim B^0 - l}\, \frac{(q - 1)^l}{|\mathrm{Aut}\,\varepsilon|}.
```

   `aug_category.isomorphism_class_size(dga, e)` computes this.

2. *The case of a knot.* Here isomorphism is DGA homotopy. The unit $`-y^+`$ is closed, so the coefficient of $`y^+`$ in
   a closed element takes every value, and the closed elements where it is nonzero are the isomorphisms (NRSS,
   Proposition 7). There are $`(q - 1) q^{\dim Z^0 - 1}`$ of them, so
   $`|\mathrm{Aut}\,\varepsilon| = (q - 1) q^{\dim Z^0 - 1 - \dim B^0}`$, and the size of the class is
   $`q^{\dim \mathrm{Hom}^0 - \dim Z^0} = q^{\rho(\varepsilon)}`$, where $`\rho(\varepsilon)`$ is the rank of $`m_1`$ on
   $`\mathrm{Hom}^0`$. Since $`y^+`$ is closed, this is the rank of the linearized differential of $`\varepsilon`$ from
   the chords of degree 0 to those of degree $`-1`$.
3. *$`\rho`$ from the homology.* Let $`c_k`$ be the number of chords of degree $`k`$, $`d_k`$ the linearized differential
   from degree $`k`$ to degree $`k - 1`$, and $`H_k`$ the linearized homology. Then
   $`\dim H_k = c_k - \mathrm{rank}\, d_k - \mathrm{rank}\, d_{k+1}`$. This gives every rank from the top degree down, and
   $`\rho = \mathrm{rank}\, d_0`$ (`homotopy.rank_to_degree_minus_one`). So all augmentations with one linearized
   polynomial have classes of the same size, and

```math
\#\{\text{classes with this polynomial}\} = \#\{\text{augmentations with this polynomial}\} \,/\, q^{\rho}.
```

`homotopy_class_counts` counts the augmentations with `DGA.linearized_poincare_counts` over $`\mathbb{F}_2`$ (section
7.2), which does not expand the compressed ones, and otherwise goes through the list of all augmentations. Both functions
raise an `ArithmeticError` if a division is not exact.

### 6.6 The augmentation category

The *augmentation category* $`\mathcal{A}ug_+`$ of NRSSZ is an $`A_\infty`$ category whose objects are the
augmentations of section 6.1.

- For two augmentations $`\varepsilon_1, \varepsilon_2`$, the morphisms form a cochain complex
  $`\mathrm{Hom}_+(\varepsilon_1, \varepsilon_2)`$, with differential $`m_1`$.
- The composition $`m_2`$ multiplies morphisms.
- The higher operations $`m_3, m_4, \dots`$ continue the list: $`m_2`$ is associative up to a homotopy given by
  $`m_3`$. All of them together satisfy the $`A_\infty`$ relations (NRSSZ, equation (2.1)).

The code uses the category for four things: to count the automorphisms $`|\mathrm{Aut}\,\varepsilon|`$ that the
homotopy cardinality of section 6.7 needs, to decide isomorphism of augmentations, to tell knots apart (*Telling two
knots apart* below), and to find obstructions to Lagrangian cobordisms (section 7.4). For knots the second is a
cross-check of section 6.5, unless `grading_mod` is 1; for links it gives the classes that section 6.7 sums over.
All four need only $`m_1`$ and $`m_2`$. `m_k` computes every operation, for use on its own.
The category lives in `algebra/aug_category.py`.

**Scope.** A knot or link with one base point on each component, without 1-handles
(section 14), and $`m_k`$ for every $`k \geq 1`$. The base point variables $`t_j`$ must have degree 0.

- When every component has $`\mathrm{rot} = 0`$, this holds with the default `grading_mod=0`, which is what
  `nrss_check` and `nrss_check_link` use.
- Otherwise pass a `grading_mod` that divides $`2\,\mathrm{rot}`$ of every component, or the code raises an error.
  Over $`\mathbb{F}_p`$ with $`p`$ odd it must also be even (NRSSZ, Remark 4.4). The augmentations must then come from
  an LCH DGA regraded the same way, which `lch_dga_with_shifts` builds (*Links* below).

On the trefoil over $`\mathbb{Z}/3`$, each of the 10 augmentations is homotopic only to itself, and each has
$`|\mathrm{Aut}\,\varepsilon| = 2`$:

```pycon
>>> from legendrian_links.algebra import aug_category
>>> pd_aut = ll.PlatDiagram(n_strands=4, front_crossings=[1, 1, 1], lazy_lch=True)
>>> pd_aut.set_lch(coeff_mod=3, lazy_bilin=True)
>>> dga_aut = pd_aut.lch_dga
>>> dga_aut.n_augs
10
>>> sum(dga_aut.are_homotopy_equivalent(e_1, e_2) for e_1 in dga_aut.augmentations for e_2 in dga_aut.augmentations)
10
>>> base = pd_aut.lch_base_pointed_dga(coeff_mod=3)
>>> {aug_category.automorphism_count(base, aug_category.augmentation_from_dga(base, dga_aut, e))
...  for e in dga_aut.augmentations}
{2}

```

**The model: the DGA of a copy, written as matrices.** The operations come from copies of the knot.
Proposition 4.26 of NRSSZ ([arXiv:1502.04939](https://arxiv.org/abs/1502.04939)) writes the DGA of the $`m`$-copy
(the knot and $`m - 1`$ copies pushed in the Reeb direction and perturbed by a Morse function) directly from the
knot's DGA. This is not the front n-copy that `n_copy` builds, though for a plat the two give equivalent
categories (section 2.5). Its generators carry two copy indices
$`i, j`$, and are collected in $`m \times m`$ matrices. Here, and only in this section, a superscript numbers copies;
it is not a power.

- $`A_k = (a_k^{ij})`$, a full matrix for each chord $`a_k`$ of the knot, so each chord gives $`m^2`$ generators;
- $`X`$, unipotent upper triangular, with generators $`x^{ij}`$ ($`i < j`$) of degree 0;
- $`Y`$, strictly upper triangular, with generators $`y^{ij}`$ ($`i < j`$) of degree $`-1`$;
- $`\Delta = \mathrm{Diag}(t^1, \dots, t^m)`$, where $`t^i`$ is the base point generator of copy $`i`$.

For a knot with $`r`$ chords, the $`m`$-copy has $`rm^2`$ chord generators, $`m(m-1)/2`$ each of $`x^{ij}`$ and
$`y^{ij}`$, and $`m`$ base point generators. The differential is

```math
\partial A_k = \Phi(\partial a_k) + Y A_k - (-1)^{|a_k|} A_k Y, \qquad
\partial X = \Delta^{-1} Y \Delta X - X Y, \qquad \partial Y = Y^2,
```

where $`\Phi`$ is the algebra map with $`\Phi(a_k) = A_k`$ and $`\Phi(t) = \Delta X`$.

**$`\Delta`$ in practice.** When $`m_k`$ is computed, each $`t^i`$ is replaced by $`\varepsilon_i(t)`$ (see below).
For a knot, $`\varepsilon_i(t) = -1`$ in every case the code builds. The augmentations come from `lch_dga` at $`t = -1`$
(section 6.2), and no other value is possible anyway: for odd $`p`$ the grading modulus is even, where Leverson's
Theorem 3.1 forces $`-1`$, and over $`\mathbb{F}_2`$ we have $`-1 = 1`$. So $`\Delta`$ evaluates
to $`-I`$, and $`\partial X`$ becomes $`YX - XY`$. The code keeps the general formula, so an augmentation built by
hand with another value of $`t`$ still works. For links other values do occur, as the example below shows.

**Links.** For a link with one base point on each component, NRSSZ's Proposition 4.14 gives the $`m`$-copy in the same
way. Write $`r(a)`$ and $`c(a)`$ for the components of the upper and lower ends of a chord $`a`$ (NRSSZ,
Definition 3.5).

- Each component $`j`$ has its own $`X_j`$, $`Y_j`$ and $`\Delta_j`$, with
  $`\partial X_j = \Delta_j^{-1} Y_j \Delta_j X_j - X_j Y_j`$, $`\partial Y_j = Y_j^2`$ and
  $`\Phi(t_j) = \Delta_j X_j`$. The $`t_j`$ commute with nothing, not even with each other.
- Each chord uses the $`Y`$ of its own two components:

```math
\partial A_k = \Phi(\partial a_k) + Y_{r(a_k)} A_k - (-1)^{|a_k|} A_k Y_{c(a_k)}.
```

- The words of $`\partial a`$ are *composable*: $`r`$ of the first letter is $`r(a)`$, $`c`$ of each letter is $`r`$ of
  the next, and $`c`$ of the last is $`c(a)`$, with $`r(t_j) = c(t_j) = j`$. So a constant term needs
  $`r(a) = c(a)`$. `BasePointedDGA` refuses other words.
- $`\mathrm{Hom}_+`$ has the basis $`a_k^+`$, $`x_j^+`$ and $`y_j^+`$, and its unit is $`-\sum_j y_j^+`$ (NRSSZ,
  Proposition 3.28).

*Gradings.* The degree of a chord between two components depends on the Maslov potentials chosen on them (section 3.2).
`lch_base_pointed_dga(coeff_mod, grading_mod, maslov_shifts)` adds `maslov_shifts[j]` to the potential of component
$`j`$, which adds $`s_{r(a)} - s_{c(a)}`$ to $`|a|`$, as `ruling_polynomial` does. Over $`\mathbb{F}_p`$ with $`p`$ odd
the differences of the shifts must be even, because the disk signs are read from the orientations and the Leibniz signs
from the gradings.

*Augmentations.* `lch_dga_with_shifts(maslov_shifts, t_values, grading_mod)` is the LCH DGA with the same shifts and
gradings, and with its augmentations at one choice of units $`t_j`$ (every $`t_j = -1`$ by default). For all
augmentations, go through the choices, which `lch.t_unit_choices` lists. The Hopf link, with one component reversed so
that its mixed chords have degree 0, has 7 augmentations over $`\mathbb{Z}/3`$, and 2 of them do not send the
$`t_j`$ to $`-1`$:

```pycon
>>> from legendrian_links.lch import t_unit_choices
>>> pd_hopf = ll.PlatDiagram(n_strands=4, front_crossings=[1, 1], orientation_flips=[True, False], lazy_lch=True)
>>> pd_hopf.set_lch(coeff_mod=3, lazy_augs=True, lazy_bilin=True)
>>> base_hopf = pd_hopf.lch_base_pointed_dga(coeff_mod=3)
>>> base_hopf.upper_components, base_hopf.lower_components
((0, 1, 0, 1), (1, 0, 0, 1))
>>> for units in t_unit_choices(2, 3):
...     dga_hopf = pd_hopf.lch_dga_with_shifts(t_values=units)
...     augs = [aug_category.augmentation_from_dga(base_hopf, dga_hopf, e) for e in dga_hopf.augmentations]
...     print(units, sorted(aug_category.automorphism_count(base_hopf, e) for e in augs))
(-1, -1) [2, 2, 2, 2, 4]
(-1, 1) []
(1, -1) []
(1, 1) [2, 2]

```

**Morphisms.** $`\mathrm{Hom}_+(\varepsilon_1, \varepsilon_2)`$ has the basis

- $`a_k^+`$, of degree $`|a_k| + 1`$, for each chord $`a_k`$;
- $`x^+`$, of degree 1 ($`x_j^+`$ for each component $`j`$ of a link);
- $`y^+`$, of degree 0 ($`y_j^+`$ for each component $`j`$ of a link).

The identity morphism of $`\mathrm{Hom}_+(\varepsilon, \varepsilon)`$, the unit for $`m_2`$, is $`-y^+`$ (NRSSZ,
Proposition 3.28). In the code a morphism is a sparse dict on one numbering of this basis: $`0, \dots, r - 1`$ are
the $`a_k^+`$, in the order of `lch_dga.gradings`, then $`r`$ is $`x^+`$ and $`r + 1`$ is $`y^+`$. For a link with
$`l`$ components, $`r + j`$ is $`x_j^+`$ and $`r + l + j`$ is $`y_j^+`$ (`x_index(j)` and `y_index(j)`; the properties
`x` and `y` are for knots).

**The operations $`m_k`$.** $`m_k`$ comes from the $`(k + 1)`$-copy: $`m_1`$ from the 2-copy, $`m_2`$ from the
3-copy. To read the coefficient of a basis element $`g^+`$ in $`m_k(b_k^+, \dots, b_1^+)`$, where the $`b_i^+`$ are
basis elements too:

1. In $`\partial g^{1,k+1}`$, replace each diagonal generator $`c^{ii}`$ by $`c^{ii} + \varepsilon_i(c)`$ and each
   $`t^i`$ by $`\varepsilon_i(t)`$. (NRSSZ call this conjugating by the diagonal augmentation, the augmentation that
   sends $`c^{ii}`$ to $`\varepsilon_i(c)`$, $`t^i`$ to $`\varepsilon_i(t)`$, and every off-diagonal generator to 0.)
2. Take the coefficient of the word $`b_1^{12} b_2^{23} \cdots b_k^{k,k+1}`$, one letter for each pair of
   neighboring copies, and give it the sign of NRSSZ's Proposition 4.26: $`(-1)^\sigma`$ with
   $`\sigma = k(k-1)/2 + \sum_{p<q} |b_p^+||b_q^+| + |b_{k-1}^+| + |b_{k-3}^+| + \cdots`$. For $`k = 1`$ this is
   $`\sigma = 0`$, so $`m_1`$ has no extra sign; for $`k = 2`$ it is $`1 + |b_1^+||b_2^+| + |b_1^+|`$.

![A schematic in three parts. Top left: the 2-copy as matrices, A with entries a^11, a^12, a^21, a^22, X = [[1, x^12], [0, 1]] and Y = [[0, y^12], [0, 0]], with the (1, 2) entries a^12, x^12, y^12 boxed and pointing to the basis a^+ (degree |a| + 1), x^+ (degree 1) and y^+ (degree 0) of Hom_+(e1, e2). Top right: one term lambda w1 b w3 of the differential of a, read in the (1, 2) entry as w1^11 b^12 w3^22; the diagonal subwords become e1(w1) and e2(w3) and b^12 is kept, so lambda e1(w1) e2(w3) a^+ is a term of m1(b^+). Bottom: one term lambda w1 b1 w3 b2 w5, read in the (1, 3) entry of the 3-copy as w1^11 b1^12 w3^22 b2^23 w5^33; the diagonal subwords become e1(w1), e2(w3), e3(w5) and b1^12 b2^23 is kept, giving with the sign of Proposition 4.26 a term of the coefficient of a^+ in m2(b2^+, b1^+)](figures/mk_coefficient.svg)

*The two steps on one term of $`\partial a`$. In the copy, a word of $`\partial a`$ becomes a sum of words with copy
indices, and the figure follows the one whose off-diagonal letters step from copy 1 to copy $`k + 1`$. Step 1 turns
the diagonal subwords into their values under $`\varepsilon_1, \varepsilon_2, \varepsilon_3`$, and step 2 keeps
the word of off-diagonal letters. Here $`\lambda`$ is the coefficient of the term.*

**The code never builds the copies.** The module docstring expands the formulas above into the coefficients of
$`m_1`$ and $`m_2`$. As with the bilinearized slots of section 7.2, these come from the places in each word of the
knot's differential where all the other letters have degree 0.

- The chord part of $`m_1`$ is the transpose of the bilinearized differential, with $`\varepsilon_1`$ on the left
  and $`\varepsilon_2`$ on the right, as in section 6.5:
  $`m_1(b^+) = \sum_a \mathrm{Coeff}_b(\partial^{\varepsilon_1, \varepsilon_2} a)\, a^+`$ for chords $`a, b`$.
  The only sign is that of each disk, already in $`\partial a`$ (NRSSZ, Lemma 5.16).
- The base point letters give the $`x^+`$ terms ($`t_j`$ gives $`x_j^+`$).

For any $`k`$, `m_k` reads each word of $`\partial a`$ once from left to right and keeps track of $`i`$, the number of
inputs used so far. In the matrices of the $`(k + 1)`$-copy this is a step from row $`i + 1`$.

- A letter $`w`$ can use no input. Its factor is $`\varepsilon_{i+1}(w)`$.
- A chord $`b`$ can use $`\alpha_{i+1}`$, by the coefficient of $`b^+`$ in it. So can $`t_j`$, by the coefficient of
  $`x_j^+`$ times $`\varepsilon_{i+1}(t_j)`$.
- $`t_j^{-1}`$ can use any number $`s \geq 1`$ of inputs at once, by their coefficients of $`x_j^+`$ times
  $`(-1)^s \varepsilon_{i+s+1}(t_j)^{-1}`$, because
  $`\Phi(t_j^{-1}) = X_j^{-1} \Delta_j^{-1}`$ and $`X_j^{-1} = \sum_s (I - X_j)^s`$.

The sum over the ways that use all $`k`$ inputs is the coefficient of $`a^+`$. The sign $`(-1)^\sigma`$ is collected one
input at a time, so inputs of mixed degree work too. The terms with $`Y`$ have at most two letters, so they only enter
$`m_1`$ and $`m_2`$. For $`k \geq 3`$, $`m_k`$ is therefore a combination of the $`a^+`$, and it is 0 when an input is
$`y_j^+`$. For the unknot, $`\partial a = 1 + t^{-1}`$, and
$`m_3(x^+, x^+, x^+) = -a^+`$ (NRSSZ, section 4.4.2). Here $`a^+`$ is the basis element 0, and $`-1`$ is 2 mod 3:

```pycon
>>> pd_unknot = ll.PlatDiagram(n_strands=2, front_crossings=[], lazy_lch=True)
>>> pd_unknot.set_lch(coeff_mod=3, lazy_bilin=True)
>>> base_unknot = pd_unknot.lch_base_pointed_dga(coeff_mod=3)
>>> e = aug_category.augmentation_from_dga(base_unknot, pd_unknot.lch_dga, pd_unknot.lch_dga.augmentations[0])
>>> x_plus = {base_unknot.x: 1}
>>> aug_category.m_k(base_unknot, [e] * 4, [x_plus] * 3)
{0: 2}

```

**Where each disk passes the base point.** The formulas need to know where in each word a disk passes the base point.
`lch_dga` forgets this, because there $`t`$ commutes with everything (section 5.3). So
`PlatDiagram.lch_base_pointed_dga(coeff_mod, grading_mod, maslov_shifts)` rebuilds the differential with
$`t^{\pm 1}`$ written in its place in each word, as a `BasePointedDGA`. There $`t_j`$ is the letter $`-(2j + 1)`$ and
$`t_j^{-1}`$ is $`-(2j + 2)`$, so for a knot they are $`-1`$ and $`-2`$ (`T` and `T_INV`).

- The base point lies at $`x = 1`$ on a segment in column 0 (section 2.4). So a disk passes it at its left end,
  between its last top corner and its first bottom corner.
- With $`t`$ in its place, $`\partial^2 = 0`$ still holds, even though $`t`$ no longer commutes with the chords.

![The trefoil's resolved diagram with disk 2 shaded, its positive corner at {4} and negative corners at {1}, {2}, {3}, and arrows along its boundary going counterclockwise: from {4} left along the top strand, past the base point t0 at x = 1, against the orientation of the strand, and then right along the bottom through {1}, {2} and {3}. Numbered badges 1 to 4 mark t0, {1}, {2}, {3} in that order, giving the base-pointed word t^-1 {1} {2} {3}, which lch_dga writes as {1}*{2}*{3}/t_0](figures/base_point_disk.svg)

*Disk 2 of the trefoil (section 4.2). Read counterclockwise from its positive corner, its boundary meets the base
point at its left end, before its bottom corners, so `lch_base_pointed_dga` writes its word as
$`t^{-1}\{1\}\{2\}\{3\}`$.*

**What the code offers.** The functions take the `BasePointedDGA` (the argument `dga`) and augmentations as
`Augmentation`s, named tuples of `values` and `units` (one unit for each $`t_j`$; for a knot, `t` is the only one);
`augmentation_from_dga` converts an augmentation dict of `lch_dga` or `lch_dga_with_shifts`. Vectors are sparse dicts
in the numbering of the basis above.

- `m1_columns` gives $`m_1`$ as `{b: {a: coefficient}}`, meaning $`m_1(b^+) = \sum_a \text{coefficient} \cdot a^+`$.
  Zero columns are left out.
- `m2_coefficients(dga, e_1, e_2, e_3)` gives the coefficients of $`m_2`$ as `{(b_1, b_2): {a: coefficient}}`,
  without the sign. `m2(dga, coefficients, alpha_2, alpha_1)` applies the sign
  $`(-1)^{1 + |b_1^+||b_2^+| + |b_1^+|}`$. The order is NRSSZ's:
  $`\alpha_1 \in \mathrm{Hom}_+(\varepsilon_1, \varepsilon_2)`$, $`\alpha_2 \in \mathrm{Hom}_+(\varepsilon_2, \varepsilon_3)`$,
  and the result is the composite
  $`\alpha_2 \circ \alpha_1`$, with $`\alpha_1`$ applied first and $`b_1`$ taken from $`\alpha_1`$.
- `m_k(dga, augmentations, alphas)` is $`m_k(\alpha_k, \dots, \alpha_1)`$ with its sign, for any $`k \geq 1`$, with
  `augmentations` $`= (\varepsilon_1, \dots, \varepsilon_{k+1})`$ and `alphas` $`= (\alpha_k, \dots, \alpha_1)`$, in the
  same order as `m2`. It evaluates on the given vectors and builds no table of coefficients, which would grow quickly
  with $`k`$.
- `cohomology` and `cohomology_dimensions` give $`H^* \mathrm{Hom}_+(\varepsilon_1, \varepsilon_2)`$. For
  $`\varepsilon_1 = \varepsilon_2 = \varepsilon`$, $`\dim H^k = \dim LCH^\varepsilon_{1-k}`$ (the duality in
  the parenthesis below). For $`\varepsilon_1 \neq \varepsilon_2`$ the same holds for bilinearized homology with the pair swapped:
  $`\dim H^k \mathrm{Hom}_+(\varepsilon_1, \varepsilon_2)`$ is the coefficient of $`q^{1-k}`$ in
  `bilin_poincare_poly(e_2, e_1)`. (This is NRSSZ's duality
  $`\mathrm{Hom}_+(\varepsilon_1, \varepsilon_2) \cong \mathrm{Hom}_-(\varepsilon_2, \varepsilon_1)^\dagger[-2]`$,
  their Theorem 1.2, proved as Proposition 5.4, with cohomology in Corollary 5.6. Their section 5.2 writes it as
  $`LCH^{\varepsilon_2, \varepsilon_1}_{-k} \cong H^{k+1}\mathrm{Hom}_+(\varepsilon_1, \varepsilon_2)`$. It holds on
  the 132 ordered pairs of distinct augmentations among 12 augmentations of $`m(8_{21})`$, over $`\mathbb{F}_2`$
  and over $`\mathbb{F}_3`$; without the swap it fails for 88 and 54 of them. For knots the tests cover only
  $`\varepsilon_1 = \varepsilon_2`$; for links they cover pairs with different values on the $`t_j`$ too.)
- `endomorphism_algebra(dga, e)` is $`H^0 \mathrm{Hom}_+(\varepsilon, \varepsilon)`$ with the product $`m_2`$, as
  structure constants: a `FiniteAlgebra`, whose `products[i][j]` is $`m_2`$ of the $`i`$-th and $`j`$-th basis
  classes, in that order.
- `automorphism_count(dga, e)` is $`|\mathrm{Aut}\,\varepsilon|`$, the number of invertible elements of that algebra (see
  below).
- `isomorphism(dga, e_1, e_2)` is a closed element of degree 0 whose class is an isomorphism
  $`\varepsilon_1 \to \varepsilon_2`$ in $`H^0 \mathcal{A}ug_+`$, or `None`; `are_isomorphic` says whether there is
  one.
- `isomorphism_classes(dga, augmentations)` groups a list of augmentations, as lists of indices. It first compares the
  values on the $`t_j`$ and the dimensions of $`H^*\mathrm{Hom}_+(\varepsilon, \varepsilon)`$, which isomorphic
  augmentations share.

**Isomorphisms by linear algebra.** Unless `grading_mod` is 1, an element of degree 0 is
$`\alpha = \sum_j d_j y_j^+ + \sum_a k_a a^+`$, with $`a`$ over the chords of degree $`-1`$. If it is closed, it is an
isomorphism exactly when every $`d_j`$ is nonzero (NRSS, [arXiv:1511.06724](https://arxiv.org/abs/1511.06724) v1,
Proposition 7 and Corollary 8).

1. Let $`Z`$ be the space of closed elements of degree 0, and $`W`$ its projection to the coordinates
   $`(d_1, \dots, d_l)`$, for $`l`$ components.
2. Let $`N`$ be the number of vectors in $`W`$ with no zero coordinate. The code lists $`W`$, which has at most
   $`p^l`$ elements.
3. $`\varepsilon_1`$ and $`\varepsilon_2`$ are isomorphic exactly when $`N > 0`$.
4. For $`\varepsilon_1 = \varepsilon_2 = \varepsilon`$, the closed elements that are isomorphisms number
   $`N p^{\dim Z - \dim W}`$. The coboundaries $`B`$ of degree 0 have no $`y_j^+`$ term, so
   $`|\mathrm{Aut}\,\varepsilon| = N p^{\dim Z - \dim W - \dim B}`$.

It is not enough that no coordinate vanishes on all of $`W`$. Over $`\mathbb{F}_2`$, the span of $`(1, 1, 0)`$ and
$`(0, 1, 1)`$ has $`N = 0`$.

With `grading_mod` 1 the $`x_j^+`$ have degree 0 too, and the code uses two general methods instead. They work for
every `grading_mod`, and the tests compare them with the linear algebra. `isomorphism_by_enumeration` lists the elements
of $`H^0 \mathrm{Hom}_+(\varepsilon_1, \varepsilon_2)`$ and solves for left and right inverses.
`automorphism_count_from_algebra` counts the invertible elements of the endomorphism algebra, as follows.

**Counting invertible elements of an algebra.** For a commutative algebra $`R`$ of dimension $`d`$ over $`\mathbb{F}_p`$, the count
comes from its structure, without listing elements.

1. The Frobenius map $`F(v) = v^p`$ is linear.
2. Its $`d`$-th power kills exactly the nilradical $`N`$, since a nilpotent element of $`R`$ has nilpotency index at
   most $`d + 1 \leq p^d`$.
3. The image $`S`$ of $`F^d`$ is reduced, and isomorphic to $`R/N \cong \prod_i \mathbb{F}_{p^{d_i}}`$.
4. On $`S`$, $`\dim\ker(F^k - 1) = \sum_i \gcd(k, d_i)`$ for $`k = 1, 2, \dots, \dim S`$, because the fixed field of
   $`F^k`$ in $`\mathbb{F}_{p^{d_i}}`$ is $`\mathbb{F}_{p^{\gcd(k, d_i)}}`$. Möbius inversion (`_field_degrees`)
   recovers the $`d_i`$.
5. An element is invertible exactly when its image modulo $`N`$ is, so the count is
   $`|N| \prod_i (p^{d_i} - 1)`$.

A non-commutative algebra is counted by listing its elements. That is limited to $`2^{16}`$ elements: dimension at
most 16 over $`\mathbb{F}_2`$, 10 over $`\mathbb{F}_3`$ and 6 over $`\mathbb{F}_5`$. `isomorphism_by_enumeration` has the
same limit on $`H^0 \mathrm{Hom}_+(\varepsilon_1, \varepsilon_2)`$, and the linear algebra has it on $`W`$.

**Dimensions and products in every degree.** Beyond $`H^0`$, the code gives the dimensions of all
$`H^*\mathrm{Hom}_+`$ and the products between them, and the numbers in them that do not depend on choices.

- `hom_dimension_table(dga, augmentations)` is the table of the dimensions of
  $`H^*\mathrm{Hom}_+(\varepsilon_i, \varepsilon_j)`$, with $`i`$ the row. `dimension_profiles(table)` gives a
  `DimensionProfile` for each $`\varepsilon_i`$: the dimensions of
  $`\mathrm{End}(\varepsilon_i) = H^*\mathrm{Hom}_+(\varepsilon_i, \varepsilon_i)`$, the sorted multiset of its row and that
  of its column. It does not depend on the order of the list.
- `composition(dga, e_1, e_2, e_3, i, j)` is the product
  $`H^i\mathrm{Hom}_+(\varepsilon_2, \varepsilon_3) \times H^j\mathrm{Hom}_+(\varepsilon_1, \varepsilon_2) \to
  H^{i+j}\mathrm{Hom}_+(\varepsilon_1, \varepsilon_3)`$, $`(b, a) \mapsto ba`$, that $`m_2`$ induces, as structure
  constants. The later morphism is the first factor, as in `endomorphism_algebra`, which is the case
  $`\varepsilon_1 = \varepsilon_2 = \varepsilon_3`$, $`i = j = 0`$.
- The structure constants depend on bases. `Composition.rank_profile()` gives numbers that do not:
  - the dimensions of $`H^i`$, $`H^j`$ and $`H^{i+j}`$;
  - `span`, the dimension of the span of all products;
  - `left`: for each rank, how many $`b \in H^i`$ give a map $`a \mapsto ba`$ of that rank;
  - `right`: for each rank, how many $`a \in H^j`$ give a map $`b \mapsto ba`$ of that rank.

  It lists the elements of $`H^i`$ and $`H^j`$, and raises `TooManyElements` when one of them has more than $`2^{16}`$.
- `product_profile(dga, e)` lists the rank profiles of the products on $`\mathrm{End}(\varepsilon)`$ for all pairs of
  degrees where the product is not 0.

Isomorphic augmentations have the same values: composing with an isomorphism on either side is a linear isomorphism of
$`H^*\mathrm{Hom}_+`$ that respects the products.

**Telling two knots apart.** If two links are Legendrian isotopic, their categories $`\mathcal{A}ug_+`$ are
$`A_\infty`$ equivalent (NRSSZ, Theorem 4.20), with gradings mod $`m`$ for $`m \mid 2r`$ as in *Scope* above (Remark 4.4). An
equivalence gives a bijection of isomorphism classes, and degree-preserving linear isomorphisms of all
$`H^*\mathrm{Hom}_+(\varepsilon, \varepsilon')`$ that respect composition. So the number of isomorphism classes with a given
dimension profile, or with a given product profile, is an invariant.

`aug_invariants.distinguishing_value(pd_1, pd_2, grading_mod=0)` compares these numbers for two knots in
$`\mathbb{R}^3`$, over the field of `set_lch`.

1. It lists all the augmentations of each knot, at every unit $`t`$ (`augmentations_by_unit`).
2. It keeps one augmentation of each isomorphism class. Unless `grading_mod` is 1 these are the homotopy classes of
   section 6.5, which are faster to find.
3. It compares how many classes have each dimension profile.
4. Only if these agree, it compares how many classes have each product profile.

It returns the smallest value whose counts differ, with its kind and the two counts, or `None`. Chekanov's two knots of
type $`m(5_2)`$, both with $`tb = 1`$ and rotation number 0, have 1 and 3 classes over $`\mathbb{F}_2`$, and the
class of the first has an $`\mathrm{End}(\varepsilon)`$ with the dimensions below, which no class of the second has:

```pycon
>>> from legendrian_links.aug_invariants import distinguishing_value
>>> chekanov = [ll.PlatDiagram(n_strands=6, front_crossings=[1, 2, 0, 2, 0, 1, 3, 4, 2, 3, 3, 1], lazy_lch=True),
...             ll.PlatDiagram(n_strands=4, front_crossings=[1, 2, 0, 2, 0, 1, 1, 0, 2, 2, 1], lazy_lch=True)]
>>> for pd_chekanov in chekanov:
...     pd_chekanov.set_lch(coeff_mod=2, lazy_augs=True, lazy_bilin=True)
>>> difference = distinguishing_value(*chekanov)
>>> difference.kind, difference.counts
('dimensions', (1, 0))
>>> difference.value.end
((-1, 1), (0, 1), (3, 1))

```

**What `None` means.** Only that these values agree. It does not show that the knots are isotopic. The function also does
not check that the knots have the same smooth type, $`tb`$ or rotation number.

*Mirrors.* For the Legendrian mirror every word of the DGA is reversed, so over $`\mathbb{F}_2`$ the category is the opposite
one: the rows and columns of the dimension table swap, and so do $`(i, \mathrm{left})`$ and $`(j, \mathrm{right})`$ in the
rank profiles. This is why the profiles keep rows and columns, and left and right, apart.

**Tests.** `tests/test_aug_category.py`

- compares $`m_1`$ and $`m_2`$ with a literal construction of the 2- and 3-copies of Proposition 4.26
  (`tests/aug_category_reference.py`);
- reproduces the unknot and trefoil computations of NRSSZ's sections 4.4.2 and 4.4.3;
- checks the strict unit, $`m_1^2 = 0`$, the transpose relation above, the duality for
  $`\varepsilon_1 = \varepsilon_2`$, and associativity on $`H^0`$;
- checks that `are_isomorphic` agrees with `are_homotopy_equivalent` on pairs of $`\mathbb{Z}`$-graded augmentations of
  knots, and for links with DGA homotopy after rescaling by units $`d_j`$ (section 6.5);
- compares `isomorphism` and `automorphism_count` with the two general methods, over $`\mathbb{F}_2`$ and
  $`\mathbb{F}_3`$, $`\mathbb{Z}`$-graded and mod 2, and checks that the isomorphisms are closed;
- checks NRSS's Corollary 8 on small links: from each $`\varepsilon`$, the closed isomorphisms to all augmentations
  number $`(q - 1)^l q^{r'}`$, with $`r'`$ the number of chords of degree $`-1`$;
- for links, compares $`m_1`$ and $`m_2`$ with the 2- and 3-copies of Proposition 4.14 and with tables worked out by
  hand for the Hopf link and the unlink of two unknots, and checks $`m_1^2 = 0`$, the Leibniz rule with its signs, the
  strict unit, associativity on $`H^0`$ and the duality for augmentations with different values on the $`t_j`$, also
  with shifted potentials and for $`m(L4a1)`$ #2, with rotation numbers $`-1`$ and $`1`$, graded mod 2;
- compares `m_k` with `m1_columns` and `m2`, with the 4- and 5-copies, with NRSSZ's section 4.4.2 for the unknot
  ($`k \leq 6`$) and with a table worked out by hand for the Hopf link ($`k \leq 7`$), and checks the
  $`A_\infty`$ relations with 3, 4 and 5 inputs, linearity, the degree $`2 - k`$ and that $`m_k`$ is 0 on the unit
  for $`k \geq 3`$;
- checks that the words of the two-component atlas links are composable and that $`\partial^2 = 0`$ with the $`t_j`$ not
  commuting (a sample; the slow run takes all 215 links, with both orientations of the second component);
- checks invariance under cyclic permutation of a grid. It forms one pair (linearized polynomial,
  $`|\mathrm{Aut}|`$) for each homotopy class, and compares the multisets of pairs for a grid, one cyclic permutation
  of its columns and one of its rows. A cyclic permutation of a grid is a Legendrian isotopy (Ozsváth, Szabó and
  Thurston, [arXiv:math/0611841](https://arxiv.org/abs/math/0611841), Lemma 4.3 and Proposition 4.4: a cyclic
  permutation is a sequence of commutations and of the grid (de)stabilizations that give Legendrian isotopies). Their
  grids become fronts by another convention, but it differs from the code's by a symmetry of the grid that takes
  cyclic permutations to cyclic permutations. $`\mathcal{A}ug_+`$ is invariant up to equivalence (NRSSZ,
  Theorem 4.20), so the multisets must agree;
- checks the dimension table on the trefoil and on two Legendrian mirrors, and for `composition` the unit, associativity
  in all degrees, $`H^0`$ against `endomorphism_algebra`, that the rank profile is the same for isomorphic
  augmentations, and rank profiles worked out by hand.

`tests/test_aug_invariants.py` checks `distinguishing_value` on Chekanov's pair and on Legendrian mirrors, and the swaps of
the mirror above. It also checks that the function finds no difference between a knot and itself with the other
orientation or after cyclic permutations of a grid. `tests/test_nrss_links.py` compares `isomorphism_class_size` with the
classes that `isomorphism_classes` lists, and `tests/test_homotopy.py` compares `homotopy_class_counts` with
`homotopy_classes`.

### 6.7 Homotopy cardinality

The homotopy classes of section 6.5 and the automorphism counts of section 6.6 together give the homotopy
cardinality of $`\mathcal{A}ug_+`$, which Ng, Rutherford, Shende and Sivek relate to the number of augmentations
and to the ruling polynomial.

- `DGA.homotopy_cardinality()` computes the homotopy cardinality of $`\mathcal{A}ug_+`$ over $`\mathbb{F}_q`$
  (here $`q = p`$, the prime `coeff_mod`; Ng, Rutherford, Shende and Sivek,
  [arXiv:1511.06724](https://arxiv.org/abs/1511.06724); *NRSS* below). It reads every dimension it needs from
  linearized *homology*, through the duality of NRSSZ (section 6.6),
  $`\dim H^k\mathrm{Hom}_+(\varepsilon,\varepsilon) = \dim LCH^\varepsilon_{1-k}`$ (their Proposition 5.4 and
  Corollary 5.6, with the degrees of their section 5.2 and Remark 5.11, which write it as
  $`LCH^\varepsilon_* \cong H^{1-*}\mathrm{Hom}_+(\varepsilon, \varepsilon)`$). It sums
  $`q^{\dim LCH_2 - \dim LCH_3 + \cdots}/|\mathrm{Aut}\,\varepsilon|`$ over the classes, where $`LCH_k`$ is the
  linearized homology of any augmentation $`\varepsilon`$ in the class.
  - $`|\mathrm{Aut}\,\varepsilon| = q - 1`$ when $`\dim LCH_1^\varepsilon = 1`$. (By the duality, $`LCH_1^\varepsilon`$
    is $`H^0\,\mathrm{Hom}_+(\varepsilon, \varepsilon)`$, which contains the identity morphism; when it has
    dimension 1 it is the field itself, with $`q - 1`$ invertible elements.)
  - Otherwise $`|\mathrm{Aut}\,\varepsilon|`$ needs the product on $`H^0\,\mathrm{Hom}_+`$, which the DGA alone does
    not have. The result is then `None` with the reason, unless the argument `automorphisms` gives
    $`|\mathrm{Aut}\,\varepsilon|`$ (section 6.6 computes it).
- `rulings.nrss_check(pd)` takes the counts $`|\mathrm{Aut}\,\varepsilon|`$ from the augmentation category (section
  6.6) and passes them on. It compares the homotopy cardinality with NRSS's two formulas, in exact arithmetic:
  - $`q^{(tb - \chi^*)/2}(q-1)^{-1}\#\mathrm{Aug}`$, and
  - $`q^{tb/2} R(q^{1/2} - q^{-1/2})`$, where their $`R`$ is $`z^{-1}`$ times the ruling polynomial of section 6.4.

  The unknot, the trefoil, $`m(8_{21})`$ (16 augmentations in 10 classes over $`\mathbb{F}_2`$) and $`m(9_{45})`$
  (5 classes, with $`|\mathrm{Aut}| = 1, 1, 1, 2, 2`$) reproduce NRSS's examples.
- `rulings.nrss_check_link(pd, maslov_shifts=None)` is the same check for a link in $`\mathbb{R}^3`$ with $`l`$
  components, all with rotation number 0. The formulas are NRSS's Theorem 1 and Corollary 2 (v1) again, with
  $`(q-1)^{-l}`$ in place of $`(q-1)^{-1}`$ and $`R`$ equal to $`z^{-l}`$ times the ruling polynomial of section 6.4.
  - The sum is over isomorphism classes, not homotopy classes (section 6.5). It takes $`|\mathrm{Aut}\,\varepsilon|`$
    and the dimensions of $`H^k\mathrm{Hom}_+(\varepsilon, \varepsilon)`$ from section 6.6.
  - $`\#\mathrm{Aug}`$ and the classes run over every choice of units $`t_j`$. For a knot only $`t = -1`$ occurs.
  - $`tb`$ is the sum of $`(-1)^{|a|}`$ over all chords: the $`tb`$ of the whole link, in the orientation that matches
    the gradings, and not the sum of the $`tb`$ of the components.
  - The same `maslov_shifts` go into the gradings and the rulings, and the three numbers depend on them. An odd shift is
    allowed only for $`p = 2`$. It reverses a component, and so changes $`tb`$.

  The Hopf link of section 6.6 has 7 augmentations over $`\mathbb{F}_3`$, in one class with
  $`|\mathrm{Aut}| = 4`$ and three with $`|\mathrm{Aut}| = 2`$. The cardinality is $`1/4 + 3/2 = 7/4`$, and the other
  two numbers agree:

```pycon
>>> from legendrian_links import rulings
>>> check = rulings.nrss_check_link(pd_hopf)
>>> check.cardinality.value, check.agrees()
(7/4, True)

```

  `tests/test_nrss_links.py` checks small links against known values, and the two-component atlas links with
  rotation numbers 0 and few enough chords of degree 0 (the slow run takes all of them), over $`\mathbb{F}_2`$ and
  $`\mathbb{F}_3`$.

### 6.8 Listing augmentations by a sweep of the front

For a plat in $`\mathbb{R}^3`$ and a prime $`p`$ there is a second way to find the augmentations to
$`\mathbb{F}_p`$. It moves along the front from left to right, keeps small matrices, and solves no equations. It lives
in `aug_sweep.py`, and `aug_method='sweep'` gives its list to the DGA. The solver of section 6.3 is the default, and
`aug_method='auto'` chooses between the two (at the end of this section).

**The matrices.** Number the $`n`$ strands $`0, \dots, n - 1`$ from the top. Between two crossings the sweep keeps a
strictly upper triangular $`n \times n`$ matrix $`D`$ over $`\mathbb{F}_p`$.

- **Start.** $`D_{2i,2i+1}`$ is the value of the $`t`$ monomial of the disks that begin at left cusp $`i`$: a product
  of values of the $`t_j^{\pm 1}`$ whose base points lie there, and 1 if there are none. All other entries are 0.
- **At a front crossing** of strands $`k`$ and $`k + 1`$ the entry $`D_{k,k+1}`$ must be 0. Otherwise this choice of
  values is dropped. The chord of the crossing then takes a value $`v`$: any element of $`\mathbb{F}_p`$ if its degree
  is $`0 \bmod \rho`$, where $`\rho`$ is `grading_mod`, and only 0 if not. Let $`s_u`$ and $`s_d`$ be the signs of the
  `u` and `d` corners of the crossing (sections 4.1 and 5.2). Add $`s_u v`$ times row $`k + 1`$ to row $`k`$, then add
  $`s_d v`$ times column $`k`$ to column $`k + 1`$, and then swap rows $`k`$ and $`k + 1`$ and columns $`k`$ and
  $`k + 1`$.
- **End.** After the last front crossing, $`D_{2i,2i+1} = -1`$ for every right cusp $`i`$.

The augmentations are the choices of values that get through. The chords of the right cusps have degree 1, so their
value is 0. With `grading_mod` 1 they have degree 0 as well, and then each takes any value.

Different choices of values often lead to the same matrix. The sweep keeps each matrix once, with the number of ways
to reach it, so counting needs much less work than listing. To list the augmentations it goes back over the same
matrices, and builds only the rows that reach the end.

**The trefoil over $`\mathbb{F}_2`$.** The front is `[1, 1, 1]` on 4 strands, and all three crossings have degree 0.
Signs do not matter mod 2. Write a matrix as the list of its entries that are 1, so `01 23` has $`D_{01} = D_{23} = 1`$.

| After | Matrix | Values of the chords so far |
|---|---|---|
| the left cusps | `01 23` | none |
| crossing 1 | `02 13` | 0 |
| | `01 02 13 23` | 1 |
| crossing 2 | `01 23` | 00, 01 |
| | `01 02 13 23` | 10 |
| | `02 13` | 11 |
| crossing 3 | `02 13` | 000, 010, 101 |
| | `01 02 13 23` | 001, 011, 100 |
| | `01 23` | 110, 111 |

For example, take the matrix `01 02 13 23` after crossing 1 and the value 1 at crossing 2. Adding row 2 to row 1 changes
$`D_{13}`$ from 1 to 0. Adding column 1 to column 2 changes $`D_{02}`$ from 1 to 0. This leaves `01 23`, and swapping
strands 1 and 2 gives `02 13`. The entry $`D_{12}`$ is 0 before every crossing here, so no choice is dropped on the
way. At the end $`D_{01}`$ and $`D_{23}`$ must be $`-1 = 1`$, which leaves the 5 choices 001, 011, 100, 110 and 111.

**Why it is right, in short.** The docstring of `aug_sweep.py` has the proof in the conventions of the code.

- *Partial disks.* $`D_{ij}`$ is the sum of the values of the partial disks that begin at a left cusp and have strand
  $`i`$ on top and strand $`j`$ at the bottom at this place. At a crossing such a disk goes on without a corner, or it
  turns at a `u` or a `d` corner, which gives the rule above. The disks of section 4 whose positive corner is a front
  crossing $`q`$ of strands $`k`$ and $`k + 1`$ are the partial disks that stop there. So $`D_{k,k+1}`$ is
  $`\varepsilon(\partial q)`$ up to a sign that depends only on $`q`$, and it must be 0. At a right cusp with chord
  $`c`$ there is one more disk, with value 1, so $`\varepsilon(\partial c) = 1 + D_{2i,2i+1}`$.
- *One sign for each strand* (this step has not been verified by a person). Multiply row $`i`$ of $`D`$ by 1 if strand $`i`$ points right and by $`-1`$ if it points
  left. The new matrix $`M`$ has $`M^2 = 0`$, and a crossing changes it to $`B^{-1} M B`$ for an invertible $`B`$. $`D`$
  itself need not have $`D^2 = 0`$. The sweep works with $`D`$ and uses $`M`$ only in the next step.
- *Dropping by rulings.* Each $`M`$ pairs the strands in one way, which the ranks of blocks of $`D`$ determine. For an
  augmentation these pairings form a normal ruling that is graded mod $`\rho`$ (section 6.4). So the sweep can drop a
  matrix as soon as no such ruling has its pairing there. This saves time and memory and does not change the
  answer. `prune=False` turns it off. In the table above, `02 13` after crossing 3 pairs strand 0 with 2 and 1 with 3,
  which no right cusp allows, so it is dropped.

Henry and Rutherford ([arXiv:1308.4662v2](https://arxiv.org/abs/1308.4662v2)) have this recursion in their
conventions (Lemma 5.4 with formula (11)), the bijection between augmentations and the sequences of matrices that they
call A-form Morse complex sequences (Theorem 5.2), and the ruling that such a sequence gives (Section 6.1.2 with Lemma
4.5).

**How to use it.** `set_lch` and `lch_dga_with_shifts` take `aug_method='sweep'`:

```pycon
>>> pd_sweep = ll.PlatDiagram(n_strands=4, front_crossings=[1, 1, 1])
>>> pd_sweep.set_lch(coeff_mod=2, aug_method='sweep')
>>> pd_sweep.lch_dga.augmentations_compressed.values.tolist()
[[0, 0, 1], [0, 1, 1], [1, 0, 0], [1, 1, 0], [1, 1, 1]]
>>> pd_sweep.lch_dga.augmentations[0]
{{1}: 0, {2}: 0, {3}: 1}
>>> pd_sweep.lch_dga.lin_poly_list
[q + 2]

```

The DGA then stores a table (`algebra/aug_table.py`) in `augmentations_compressed`, in place of the compressed
solutions of section 6.3. It has one row for each choice of values, one column for each front crossing of degree
$`0 \bmod \rho`$, and a list of free generators, which take every value. These are the right cusps when `grading_mod` is
1. A table takes little memory, so a long list can stay in this form. `linearized_poincare_counts` reads the table
directly over $`\mathbb{Z}/2`$. Here is the trefoil with `grading_mod` 1, where 5 rows and 2 free cusps give
$`5 \cdot 2^2 = 20`$ augmentations:

```pycon
>>> ungraded = pd_sweep.lch_dga_with_shifts(grading_mod=1, aug_method='sweep', lazy_augs=True)
>>> ungraded.set_augmentations(decompress=False, max_rows=1000)
>>> table = ungraded.augmentations_compressed
>>> len(table), table.free, ungraded.n_augs
(5, ({4}, {5}), 20)
>>> ungraded.linearized_poincare_counts()
{3: 20}

```

- **Only the number.** `aug_sweep.plat_count` counts without listing, so it reaches diagrams with far more augmentations.
  It needs no disks and no DGA:

```pycon
>>> from legendrian_links import aug_sweep
>>> aug_sweep.plat_count(ll.PlatDiagram(n_strands=4, front_crossings=[1] * 61, lazy_disks=True), p=2)
1537228672809129301

```

- **Limits.** The sweep stops with a `SweepLimitError` before it goes over a limit: `max_rows` (rows of the list),
  `max_matrices` (matrices made at one crossing) or `max_bytes` (estimated memory). The message names the limit. To
  raise one, build the DGA with `lazy_augs=True` and give the limit to `set_augmentations`, as above. A DGA keeps the
  augmentations it had when a limit is hit, and the solver never takes over by itself.
- **What it refuses.** A `ValueError` says so for a diagram with 1-handles, a `coeff_mod` that is not a prime, a
  component whose $`2\,\mathrm{rot}`$ is not $`0 \bmod \rho`$, and `maslov_shifts` with odd differences over an odd
  $`p`$. The DGA of `set_lch` is graded over $`\mathbb{Z}`$, so there every rotation number must be 0. Use
  `lch_dga_with_shifts` for other gradings.
- **Other solver options.** `batch_size` and `filtered` belong to the solver and are refused here.

**Which one to use.**

- *The solver* is the default. It handles 1-handles, the PDA and any DGA. Its compressed list can stand for far more
  augmentations than anyone can list, as for n-copies and many ungraded links.
- *The sweep* covers plats in $`\mathbb{R}^3`$ over $`\mathbb{F}_p`$. It lists every augmentation, so its memory grows
  with their number. It is much faster when there are thousands of them.
- *Both can be avoided* when the front has no ruling, as the next part explains.

Two knot diagrams over $`\mathbb{F}_2`$ with $`\mathbb{Z}`$ gradings, on one machine. The first number is the time of
`set_augmentations(decompress=False)`, the second that of `linearized_poincare_counts` after it. The plats are in
`tests/test_aug_sweep.py`.

| Plat | Augmentations | Solver | Sweep |
|---|---|---|---|
| `M15N52940` (10 strands) | 32,448 | 5.2 s, 4.0 s | 0.1 s, 0.04 s |
| `K15N41185` (8 strands) | 414,528 | 56 s, 182 s | 0.5 s, 0.7 s |

**The numbering differs.** The sweep lists the augmentations in lexicographic order of their values from left to right,
with the right cusps last. The solver lists them in the order of its search: for the trefoil above 011, 001, 110, 100,
111. So the keys of `bilin_polys` and the entries of `homotopy_classes` mean different augmentations for the two
methods. `fill_na` can also keep different ones, because the two methods can leave different generators free.

**Choosing before searching.** The rulings of the front (section 6.4) usually take milliseconds. `aug_choice.py` reads
two things from them, with the same `grading_mod` and `maslov_shifts` as the DGA:

- *None.* Without a $`\rho`$-graded normal ruling there is no $`\rho`$-graded augmentation to any field, for any units
  $`t_j`$ (Leverson, [arXiv:1510.06071v1](https://arxiv.org/abs/1510.06071v1), Theorem 1.1). With 1-handles this is
  Theorem 1.3 of the published version (Pacific J. Math. 288 (2017), 381-423), for the graded rulings of its Definition
  2.14. The arXiv version grades only the switches, and that is not enough here (section 6.4, "Grading of handle
  pairs"). The converse can fail at a fixed choice of the $`t_j`$, so a ruling proves nothing about $`t_j = -1`$ for a
  link.
- *How many.* In $`\mathbb{R}^3`$, `rulings.augmentations_over_units` bounds the number of augmentations at every choice
  of units.

`aug_method='solver'` uses the first: without a ruling it does not search, and the DGA is as if the search had found
nothing. `aug_method='auto'` uses both:

| What the rulings say | What `'auto'` does |
|---|---|
| there is no ruling | no search |
| at most `aug_choice.MAX_LISTED` = 1,000,000 augmentations | the sweep |
| more augmentations, or 1-handles and a ruling | the solver |
| nothing: `coeff_mod` is not a prime, or $`\rho`$ does not divide $`2\,\mathrm{rot}`$ of every component | the solver |
| the limit on the pairings is reached | the solver |

```pycon
>>> pd_auto = ll.PlatDiagram(n_strands=4, front_crossings=[1, 1, 1])
>>> pd_auto.set_lch(coeff_mod=3, lazy_bilin=True, aug_method='auto')
>>> pd_auto.lch_dga.augmentations_compressed    # a table, so this is the sweep
AugTable(10 rows, generators=({1}, {2}, {3}), free=())

```

- **The log** says in one line what was chosen and why.
- **When.** The rulings are counted when the augmentations are first asked for, so not by `set_lch(lazy_augs=True)`. All
  the DGAs of `t_values='all'` share one count.
- **What the first limit counts.** `MAX_LISTED` is about the expanded list. With `grading_mod` 1 this is the number of
  rows of the table times $`p`$ for each right cusp.
- **Too many augmentations.** `'auto'` then takes the solver, and `set_lch` expands its solutions as it always does. For
  a very long list use `lazy_augs=True` and `set_augmentations(decompress=False)`, as with `'solver'`.
- **The limit on the pairings.** The sweep of rulings keeps the pairings of the strands that can occur, and their number
  grows quickly with the number of strands: 10,131 over the whole front for the 3-copy of the trefoil, and 865,158 for
  the 4-copy. With 1-handles there is one sweep for each starting pairing, $`(N - 1)!!`$ of them for a handle with
  $`N`$ strands. `aug_choice.MAX_PAIRINGS` = 100,000 bounds the total, which takes about half a second. Over it the
  solver runs as if there were no rulings.
- **Limits of the sweep of augmentations.** If the sweep that `'auto'` chose reaches one of its own limits, the solver
  takes over.
- **The solver alone.** Set `dga.aug_shortcut = None` before `set_augmentations`. The tests that check rulings or the
  sweep against the solver do this.

None of this applies to the PDA (`set_rsft`), because the theorems are about the LCH DGA.

## 7. Linearized and bilinearized homology

### 7.1 The idea

The LCH DGA is hard to compare directly, since it is a non-commutative algebra. An augmentation turns it into
something linear.

Given two augmentations $`\varepsilon_1`$ and $`\varepsilon_2`$, the *bilinearized differential*
$`\partial^{\varepsilon_1, \varepsilon_2}`$ is a linear map on the vector space spanned by the chords. To get it, in
each monomial $`b_1 \cdots b_k`$ of $`\partial a`$:

1. keep one factor $`b_i`$ as it is;
2. replace the factors to its left by their values under $`\varepsilon_1`$, and the factors to its right by their
   values under $`\varepsilon_2`$;
3. add up over $`i`$.

When $`\varepsilon_1 = \varepsilon_2 = \varepsilon`$ this is the *linearized differential*.

$`\partial^{\varepsilon_1, \varepsilon_2}`$ squares to 0, and its homology is the *bilinearized homology* of
[Bourgeois and Chantraine](https://arxiv.org/abs/1210.7367). The set of all linearized homologies over all
augmentations is an invariant of the Legendrian link (Chekanov; Etnyre and Ng, Theorem 4.2), and so is the set of
bilinearized homologies over all ordered pairs (Bourgeois and Chantraine, Theorem 1.1). The
code records each homology as a Poincaré polynomial $`P(q) = \sum_k \dim H_k \, q^k`$.

The signs in $`\partial^{\varepsilon_1, \varepsilon_2}`$ need the parity of each degree. An odd `grading_mod` does not
give one, so the code then needs `coeff_mod=2` and raises `ValueError` otherwise. This matters: for the knot
`PlatDiagram(4, [1, 1, 0, 0, 2, 1])` graded mod 1 over $`\mathbb{Z}/3`$, the linearized differentials do not square to 0.

### 7.2 How the code computes it

- `DGA.bilin_poincare_poly(ε_1, ε_2)` computes the bilinearized homology of one pair of augmentations.
- `dga.set_all_bilin()` does it for every ordered pair and stores the results in
  - `dga.bilin_polys` (one polynomial per ordered pair),
  - `dga.lin_poly_list` (the distinct linearized polynomials), and
  - `dga.bilin_poly_list` (the distinct bilinearized ones).

With `coeff_mod=p` the ranks are computed over $`\mathbb{Z}/p`$.

**No table for the dual complex.** Over a field, the dual (cohomology) complex of each bilinearized complex has the
same ranks degree by degree. So its polynomials would repeat `dga.bilin_polys`, which already has both orders
$`(\varepsilon_1, \varepsilon_2)`$ and $`(\varepsilon_2, \varepsilon_1)`$. (Over $`\mathbb{Z}`$ the dual moves
torsion from $`H_{k-1}`$ to $`H^k`$ but keeps the ranks. `set_augmentations` finds augmentations only over
$`\mathbb{Z}/p`$; section 7.5 is about those over $`\mathbb{Z}`$.)
**History.** An unused `DGA.bilin_polys_dual` was removed in December 2026.

For the Hopf link, the only augmentation is 0, so the linearized differential is 0 and the homology is the whole
chain complex, with one generator in degree $`-1`$ and three in degree 1:

```pycon
>>> hopf.lch_dga.lin_poly_list, hopf.lch_dga.bilin_poly_list
([3*q + 1/q], [3*q + 1/q])

```

**Linearized only.** When only the linearized polynomials are needed, `lin_only=True` computes the $`n`$ complexes
with $`\varepsilon_1 = \varepsilon_2`$ and skips the other $`n^2 - n`$. It is an argument of `PlatDiagram` and of
`DGA`, and a URL argument of the web app. Then `bilin_poly_list` is `None`. For the trefoil's 5 augmentations that is 5
complexes instead of 25:

```pycon
>>> trefoil_lin = ll.PlatDiagram(n_strands=4, front_crossings=[1, 1, 1], lin_only=True)
>>> trefoil_lin.set_lch(coeff_mod=2)
>>> len(trefoil_lin.lch_dga.bilin_polys), trefoil_lin.lch_dga.lin_poly_list, trefoil_lin.lch_dga.bilin_poly_list
(5, [q + 2], None)
>>> len(pd.lch_dga.bilin_polys), pd.lch_dga.bilin_poly_list
(25, [1, q + 2])

```

**Implementation note.** A DGA can have thousands of augmentations, and then millions of ordered pairs, so
`set_all_bilin` handles many pairs at a time with numpy. Step 1 is in `algebra/dga.py`, steps 2 to 4 in
`algebra/bilinearized.py`.

![Four boxes in a row. 1, slots, once per DGA: 1 run, 10 places where a word can contribute. 2, factors, once per distinct word: 7 runs, the values of the word at all 5 augmentations. 3, differentials, once per block of pairs: 1 run, sums of the left factor of e1 times the right factor of e2. 4, ranks, per block and degree: 1 run, 25 ranks at once, here only from degree 1 to 0. Below, one slot: the word {1}{2}{3} of the differential of {4} with {2} kept, e1 applied to {1} on its left and e2 to {3} on its right, adding 1 times e1({1}) times e2({3}) to the coefficient of {2}. The results are lin_poly_list [q + 2] and bilin_poly_list [1, q + 2]](figures/bilinearized_pipeline.svg)

*The four steps below, with how often each runs for the trefoil over $`\mathbb{Z}/2`$: its differentials have 10
slots with 7 distinct words around the kept letters (one is the empty word), it has 5 augmentations and so 25 ordered
pairs, which fit into one block, and its generators lie in degrees 0 and 1, so each pair has one matrix to reduce.*

1. **Slots, once per DGA.** `DGA.bilinearized_slots` lists the places where a term of a differential can contribute
   to a bilinearized differential. A term $`c\, w_1 \cdots w_k`$ of $`\partial g`$ contributes
   $`c\, \varepsilon_1(w_1 \cdots w_{i-1})\, \varepsilon_2(w_{i+1} \cdots w_k)`$ to the coefficient of $`w_i`$ in
   $`\partial^{\varepsilon_1, \varepsilon_2} g`$. An augmentation is 0 outside degree 0, so this can only be nonzero
   when every letter except $`w_i`$ has degree 0. Each such pair (term, $`i`$) is a *slot*
   $`(g, w_i, c, w_1 \cdots w_{i-1}, w_{i+1} \cdots w_k)`$, and every other pair is dropped before any augmentation is
   looked at. Generators are numbered by their position, and the differentials are read once into tuples of these
   numbers, so after this step the code works with integers until it writes out the Poincaré polynomial.
2. **Factors, once per distinct word.** An augmentation $`\varepsilon`$ gives each slot a *left factor*
   $`c\, \varepsilon(w_1 \cdots w_{i-1})`$ and a *right factor* $`\varepsilon(w_{i+1} \cdots w_k)`$. The values of all
   augmentations are the columns of one array, with a row for each generator. Multiplying the rows of the letters of a
   word mod $`p`$ gives its value at every augmentation at once. The same words come up in many slots, and each is
   computed only once.
3. **Differentials, once per block of pairs.** For a pair $`(\varepsilon_1, \varepsilon_2)`$ the coefficient of
   $`w_i`$ in $`\partial^{\varepsilon_1, \varepsilon_2} g`$ is the sum, over the slots of $`g`$ and $`w_i`$, of the left
   factor of $`\varepsilon_1`$ times the right factor of $`\varepsilon_2`$. So the table of this coefficient, with a row
   for each $`\varepsilon_1`$ and a column for each $`\varepsilon_2`$, is a matrix product. It has one bit per pair over
   $`\mathbb{Z}/2`$, and one small integer per pair over $`\mathbb{Z}/p`$ for odd $`p`$. To bound the memory, the code takes
   a block of rows at a time, about `BLOCK_PAIRS` pairs. The same products of tables check $`\partial^2 = 0`$ for every
   pair, which can fail in the tensor algebra (section 9.5).
4. **Ranks, once per block and degree.** For each degree $`k`$, the matrix of $`\partial`$ from degree $`k`$ to degree
   $`k - 1`$ has these tables as its entries. One Gaussian elimination works on all pairs at once, and each pair has its
   own pivots: `lane_ranks` of `algebra/bitsliced.py` over $`\mathbb{Z}/2`$, and `batch_ranks_mod_p` over
   $`\mathbb{Z}/p`$. Then
   $`\dim H_k = \dim C_k - \mathrm{rank}\, \partial_k - \mathrm{rank}\, \partial_{k+1}`$. Many pairs have the same
   ranks, and each Poincaré polynomial is made once for all of them.

**One pair at a time.** `bilin_poincare_poly` takes the same steps for a single pair: `DGA.bilinearized_factors` gives
the factors of one augmentation, and the ranks come from sparse integer columns and the sparse elimination of
`surgery/sparse_rank.py` (`rank_mod_p`). The tests compare the two. `set_all_bilin` goes
through the pairs in this way only with `spec_poly`, since a spectral sequence needs more than these ranks, and for
augmentations to $`\mathbb{Z}`$ that were set by hand (`coeff_mod=0`), where the ranks are over $`\mathbb{Q}`$.

**The older sympy path.** The older path through sympy is still there, and the tests use it as a separate check.

- `Differential.bilinearize(ε_1, ε_2)` computes $`\partial^{\varepsilon_1, \varepsilon_2}`$ of one generator as a
  linear expression, by substituting $`\varepsilon_1`$ to the left and $`\varepsilon_2`$ to the right of each factor.
- `ChainComplex` collects these into matrices (`LinearMap`), one per degree, and computes their ranks by row
  reduction mod $`p`$ (`Matrix.set_row_echelon`, with integer numpy arrays).

The tests check that it gives the same polynomials as `bilin_poincare_poly`.

The trefoil walkthrough (step 11) goes through the matrices for the trefoil, and shows a pair of
augmentations whose bilinearized homology differs from both linearized ones.

#### Cancelling pairs, and the page that shows it

`save_linearized_homology` in `linearized_pages.py` writes the linearized homology of a plat in $`\mathbb{R}^3`$ over
$`\mathbb{F}_p`$, at $`t_j = -1`$, as an HTML page. The page shows the linearized complex of an augmentation and then
cancels one pair of chords after the other. The augmentations are $`\mathbb{Z}`$-graded: $`\varepsilon`$ is 0 on every
chord of nonzero degree. A plat with none can still have ungraded ones, and the page does not look for those.

**The arrows.** Let $`d(x, y)`$ be the coefficient of $`y`$ in the linearized differential of $`x`$. There is an arrow
$`x \to y`$ if it is not 0. It goes from a degree $`k`$ to the degree $`k - 1`$. The linearized differential is the
linear part of $`\phi_\varepsilon \partial \phi_\varepsilon^{-1}`$ with $`\phi_\varepsilon(x) = x + \varepsilon(x)`$
(Etnyre and Ng, [arXiv:1811.10966v5](https://arxiv.org/abs/1811.10966), Section 4.1). So a term
$`c\, w_1 \cdots w_k`$ of $`\partial x`$ adds
$`c\, \varepsilon(w_1) \cdots \varepsilon(w_{i-1})\, \varepsilon(w_{i+1}) \cdots \varepsilon(w_k)`$ to $`d(x, w_i)`$ for
each $`i`$. A letter that is twice in a word counts at each of its places.

**One step.** Take an arrow $`a \to b`$ with $`u = d(a, b)`$. In a field $`u`$ is invertible. The chords $`a`$ and
$`b`$ go away with all their arrows, and for all other chords $`z`$ and $`w`$

```math
d'(z, w) = d(z, w) - d(z, b)\, u^{-1}\, d(a, w).
```

The new complex is homotopy equivalent to the old one (Bar-Natan,
[arXiv:math/0606318v1](https://arxiv.org/abs/math/0606318v1), Lemma 4.2). Exactly the arrows $`z \to w`$ with
$`z \to b`$ and $`a \to w`$ change. They can appear, get another coefficient or vanish.

**The order.** Each step cancels the first arrow $`a \to b`$ that is there, sorted by the degree of $`a`$ from high to
low, then by the number of $`a`$, then by the number of $`b`$. When no arrow is left, the differential is 0, and the
chords that are left give the homology: each one of degree $`k`$ adds $`q^k`$ to the Poincaré polynomial. Which chords
are left depends on the order. How many are left in each degree does not, as this is the dimension of the homology.

**The cycles.** A chord that is left need not be a cycle of the first complex. It stands for the class of a cycle
$`r_z`$. To find it, start with $`r_x = x`$ for all chords. When $`a`$ and $`b`$ cancel, $`r_z`$ becomes
$`r_z - u^{-1} d(z, b)\, r_a`$ for all other $`z`$, with the $`d`$ from before the step. This follows the map
$`g(z) = z - u^{-1} d(z, b)\, a`$ from the new complex to the old one, a homotopy equivalence by the change of basis in
the proof of Bar-Natan's lemma. So at the end the classes of the $`r_z`$ are a basis of the homology.

`cancel_pairs` in `algebra/cancelling.py` does this for a complex with numbered generators. Take the trefoil over
$`\mathbb{F}_2`$ with the augmentation that is 1 on chord 3 only:

```pycon
>>> from legendrian_links.algebra.cancelling import cancel_pairs
>>> on_3 = next(aug for aug in pd.lch_dga.augmentations if pd.lch_dga.exact_values(aug) == [0, 0, 1, 0, 0])
>>> linearized = pd.lch_dga.get_bilin_differential(on_3, on_3)
>>> {str(x): str(d.expression) for x, d in linearized.items() if d.expression != 0}
{'{4}': '{1} + {3}', '{5}': '{1} + {3}'}
>>> cancelled = cancel_pairs({1: 0, 2: 0, 3: 0, 4: 1, 5: 1}, {(4, 1): 1, (4, 3): 1, (5, 1): 1, (5, 3): 1}, 2)
>>> cancelled.steps
(Step(pair=(4, 1), unit=1, changes=(Change(source=5, target=3, before=1, after=0),)),)
>>> cancelled.left, cancelled.cycles
((2, 3, 5), (((2, 1),), ((3, 1),), ((4, 1), (5, 1))))

```

The chords 4 and 1 cancel, and the arrow $`5 \to 3`$ vanishes, as $`1 - 1 \cdot 1 \cdot 1 = 0`$. Two chords of degree 0
and one of degree 1 are left, so $`P(q) = q + 2`$. Chord 5 stands for the cycle $`5 + 4`$.

**The list.** The number of all augmentations comes from the sweep of the front (`aug_sweep.plat_count`), before any is
listed. If there are more than `max_augmentations`, there is a `ValueError` with their number, so a page never has only
a part of the polynomials. The list comes from the solver, sorted by the values $`0, \dots, p - 1`$ at the chords 1, 2
and so on. The augmentations are grouped by their polynomials, and the page shows the first `per_polynomial` of each group.
If one augmentation is given, nothing is counted or listed.

**The check.** Before the file is written, `check_page` checks what the page shows. It uses no code from
`algebra/cancelling.py` but its types:

- The list has as many augmentations as the sweep counted, and none is there twice. Each one is an augmentation, and has
  the polynomial of its group, computed again from the ranks. The groups and the augmentations in them are in their
  order.
- The first complex is the same from the sympy path and from the slots and factors above. Its arrows lower the degree by
  1, and $`d^2 = 0`$.
- Each step cancels the first arrow, and $`d(g(z)) = g(d'(z))`$ holds for each chord $`z`$ that stays, compared at all
  chords. This holds for the right $`d'`$ only, as $`g(z)`$ contains $`z`$ once and no other chord that stays.
- At the end there is no arrow, and the number of chords in each degree is that of `bilin_poincare_poly`. Each $`r_z`$
  is the image of $`z`$ under all the maps $`g`$ and a cycle of the first complex, and the $`r_z`$ are linearly
  independent modulo the image of $`d`$.

If something is wrong, there is a `RuntimeError` and no file.

### 7.3 A second example: the figure eight knot

The figure eight knot has a plat with 4 strands and 7 front crossings.

- Its LCH DGA has 9 generators.
- The diagram has 29 disks, 14 of them with one positive corner, which are the ones LCH counts.
- The knot has 2 augmentations to $`\mathbb{Z}/2`$, both with linearized polynomial $`2q + q^{-1}`$.

Passing `lazy_lch=False` builds the LCH DGA right away, with the default `coeff_mod=2`:

```pycon
>>> fig8 = ll.PlatDiagram(n_strands=4, front_crossings=[1, 2, 2, 0, 0, 1, 1], lazy_lch=False)
>>> len(fig8.chords), len(fig8.disks), fig8.lch_dga.n_augs, fig8.lch_dga.lin_poly_list
(9, 29, 2, [2*q + 1/q])
>>> sorted(fig8.lch_dga.gradings.values())
[-1, -1, 0, 0, 0, 1, 1, 1, 1]

```

```pycon
>>> fig8.knots[0]['tb']
-3

```

**A sanity check on gradings.** Both Euler characteristics are $`-3`$, which is also $`tb`$:

- the chain complex has $`2`$ generators in degree $`-1`$, $`3`$ in degree 0 and $`4`$ in degree 1, giving
  $`-2 + 3 - 4`$;
- the homology, $`2q + q^{-1}`$, gives $`-2 - 1`$.

For a knot, the Euler characteristic of the LCH chain complex is always $`tb`$ (Etnyre and Ng's survey, section 3),
which makes this a useful check on gradings.

### 7.4 Obstructions to Lagrangian cobordisms

`cobordisms.cobordism_test(bottom, top)` looks for a published reason why there is no exact Lagrangian cobordism from a
Legendrian knot $`\Lambda_-`$, the bottom knot, up to a Legendrian knot $`\Lambda_+`$, the top knot. Pan is always
[arXiv:1606.05884v2](https://arxiv.org/abs/1606.05884v2), with the numbers of that version.

**The cobordisms.** Both knots are in $`\mathbb{R}^3`$ and have rotation number 0. Let
$`\alpha = dz - y\,dx`$. A *cobordism* from $`\Lambda_-`$ to $`\Lambda_+`$ is here a surface $`S`$ in
$`(\mathbb{R}_s \times \mathbb{R}^3, d(e^s \alpha))`$ with these properties:

- it is $`(-\infty, -N) \times \Lambda_-`$ below some level $`-N`$ and $`(N, \infty) \times \Lambda_+`$ above $`N`$, and
  compact in between;
- it is *exact Lagrangian*: $`e^s \alpha`$ restricted to $`S`$ is $`d\psi`$ for a function $`\psi`$ on $`S`$ that is
  constant below $`-N`$ and constant above $`N`$ (Pan, Definition 2.1);
- it is connected and orientable, and has Maslov number 0.

The function says nothing about other surfaces. The order of the knots matters, as the second example below shows.

**What an answer means.** Each test checks a condition that holds whenever there is a cobordism. If the condition fails,
there is none, and `obstruction` names the test. If no test finds a reason, `obstruction` is `None`. This does not mean
that a cobordism exists.

**The five tests** run in this order, and the first reason ends the function.

1. `TB`. $`tb(\Lambda_+) - tb(\Lambda_-) = -\chi(S)`$ (Chantraine, Theorem 1.3). As $`S`$ is connected and orientable
   with two boundary circles, $`-\chi(S) = 2g`$, where $`g \ge 0`$ is its genus. So there is no cobordism if
   $`tb(\Lambda_+) < tb(\Lambda_-)`$. Otherwise the genus must be $`g = (tb(\Lambda_+) - tb(\Lambda_-))/2`$, and all the
   later tests use this $`g`$.
2. `ALEXANDER`, only for $`g = 0`$. Then $`S`$ is a smooth concordance, so $`\Lambda_+ \# -\Lambda_-`$ is a slice knot
   (Fox and Milnor, Section 3), and the product $`D`$ of the two Alexander polynomials is $`f(t) f(1/t)`$ up to a sign
   and a power of $`t`$, for an integer polynomial $`f`$ (Fox and Milnor, Theorem 2). For a factor $`u`$ of $`D`$ let
   $`u^*(t) = t^{\deg u} u(1/t)`$. As $`D`$ is symmetric, $`u`$ and $`u^*`$ have the same multiplicity in $`D`$.
   As $`D(1) = 1`$, $`D`$ has no constant factor other than 1 and $`-1`$. So $`D`$ has the form above exactly when every
   irreducible factor with $`u^* = \pm u`$ has even multiplicity. The code factors $`D`$ over the integers and checks
   this (`satisfies_fox_milnor`).
3. `RULINGS`. Let $`R_\pm`$ be the $`\mathbb{Z}`$-graded ruling polynomials of $`\Lambda_\pm`$ (section 6.4). For every
   prime power $`q`$,

```math
R_-(z) \le q^g R_+(z) \quad \text{at } z = q^{1/2} - q^{-1/2}
```

   (Pan, Corollary 5.18). Pan assumes that $`S`$ is spin, which every orientable surface is. Pan's polynomials are those
   of section 6.4 divided by $`z`$. This does not change the inequality, because $`z > 0`$.
4. `HOMOLOGY`, over $`\mathbb{F}_p`$ for each $`p`$ in `primes`. For each linearized homology $`h`$, the number of
   homotopy classes of augmentations of $`\Lambda_-`$ with homology $`h`$ is at most the number of classes of
   $`\Lambda_+`$ whose homology is $`h`$ with $`2g`$ added to the dimension in degree 0 (Pan, Theorem 5.15 and Corollary
   5.6).
5. `PAIRS`, over $`\mathbb{F}_p`$ for each $`p`$ in `primes`. Take two different classes $`a`$ and $`b`$ of
   $`\Lambda_-`$ and the dimensions of $`H^*\mathrm{Hom}_+`$ (section 6.6) of $`(a, a)`$, $`(b, b)`$, $`(a, b)`$ and
   $`(b, a)`$, each with $`2g`$ added in degree 1. Then some two different classes of $`\Lambda_+`$ have exactly these
   four dimensions, in this order (Pan, Theorems 5.5 and 5.15).

**How `RULINGS` is decided for all prime powers.** The surface of a $`\mathbb{Z}`$-graded ruling of a knot is orientable
with one boundary circle, so only even powers of $`z`$ occur, and $`z^2 = (q - 1)^2/q`$ is a rational function of $`q`$.
Let $`2m`$ be the largest power of $`z`$ in $`R_-`$ and $`R_+`$. Then

```math
P(q) = q^m R_-(z) - q^{g+m} R_+(z)
```

is a polynomial in $`q`$ with integer coefficients, and the inequality fails at $`q`$ exactly when $`P(q) > 0`$.
`failing_prime_power` finds the smallest prime power where it fails, or shows that there is none, in integers:

- If $`P = 0`$, the inequality never fails.
- If the leading coefficient of $`P`$ is positive, $`P(q) > 0`$ for all large $`q`$. There are infinitely many prime
  powers, so the search from $`q = 2`$ upwards ends.
- If the leading coefficient $`c`$ is negative, no real root of $`P`$ is larger than Cauchy's bound $`1 + M/|c|`$, where
  $`M`$ is the largest absolute value of a coefficient. So $`P(q) < 0`$ for all larger $`q`$, and the search stops
  there.

**Why `HOMOLOGY` and `PAIRS` hold.** Pan states the two theorems separately. Together they give both tests, because they
are about the same map on augmentations. The steps below, which combine them, have not been verified by a person. Let $`S`$ be a cobordism of genus $`g`$, and fix the field $`\mathbb{F}_p`$.

*Step 1, one map for all augmentations.* $`S`$ is orientable, so it is spin, and it induces a DGA map $`\phi`$ over
$`\mathbb{F}_p`$ from the DGA of $`\Lambda_+`$ to that of $`\Lambda_-`$ (Pan, Section 2.2). This map depends on choices,
such as an almost complex structure and a path on $`S`$ between the base points. Make them once, and keep $`\phi`$. For
every augmentation $`a`$ of $`\Lambda_-`$ this gives the augmentation $`a^+ = a \circ \phi`$ of $`\Lambda_+`$, the one
*induced by* $`S`$ in both theorems. It depends only on $`a`$, and not on a second augmentation that $`a`$ is paired
with.

*Step 2, the map on classes.* The same $`\phi`$ induces an $`A_\infty`$ functor
$`\mathcal{A}ug_+(\Lambda_-) \to \mathcal{A}ug_+(\Lambda_+)`$ that is $`a \mapsto a^+`$ on objects. On cohomology it
respects products and sends units to units (Pan, proof of Theorem 5.15), so it takes isomorphisms to isomorphisms: if
$`a \cong a'`$, then $`a^+ \cong a'^+`$. So $`F([a]) = [a^+]`$ is a well-defined map from the isomorphism classes of
$`\Lambda_-`$ to those of $`\Lambda_+`$. Theorem 5.15 says that $`a^+ \cong b^+`$ implies $`a \cong b`$, which means
that $`F`$ is injective. For a knot these classes are the homotopy classes of section 6.5.

*Step 3, the dimensions.* Let $`a`$ and $`b`$ be any two augmentations of $`\Lambda_-`$, equal or not. By Theorem 5.5,
with $`-\chi(S) = 2g`$,

```math
\dim H^k\mathrm{Hom}_+(a^+, b^+) = \dim H^k\mathrm{Hom}_+(a, b) +
\begin{cases} 2g & \text{if } k = 1, \\ 0 & \text{otherwise.} \end{cases}
```

The theorem may be applied to $`(a, a)`$, $`(b, b)`$, $`(a, b)`$ and $`(b, a)`$. By step 1, the same two augmentations
$`a^+`$ and $`b^+`$ occur in all four cases.

*Step 4, any member of a class will do.* Composing with an isomorphism on either side is a linear isomorphism of
$`H^*\mathrm{Hom}_+`$ (section 6.6). So these dimensions depend only on the classes of the two augmentations, and one
augmentation from each class is enough, for $`\Lambda_+`$ as well as for $`\Lambda_-`$.

*`HOMOLOGY` follows.* $`\dim H^k\mathrm{Hom}_+(a, a)`$ is the dimension of the linearized homology of $`a`$ in degree
$`1 - k`$ (NRSSZ, Section 5.2). So step 3 for $`(a, a)`$ says that the linearized homology of $`a^+`$ is that of $`a`$
with $`2g`$ added in degree 0, which is Corollary 5.6. Let $`h'`$ be $`h`$ with $`2g`$ added in degree 0. Then $`F`$
maps the classes with homology $`h`$ into the classes with homology $`h'`$. As $`F`$ is injective, there are at least as
many of the second kind as of the first.

*`PAIRS` follows.* Let $`[a] \ne [b]`$. Then $`F([a]) \ne F([b])`$, because $`F`$ is injective. By step 3 this ordered
pair of different classes of $`\Lambda_+`$ has the four dimensions of $`(a, a)`$, $`(b, b)`$, $`(a, b)`$ and $`(b, a)`$
with $`2g`$ added in degree 1. So if no ordered pair of different classes of $`\Lambda_+`$ has all four at once, there
is no cobordism.

**How the code finds the classes.**

- It uses the DGA with $`t = -1`$. This misses nothing, because every $`\mathbb{Z}`$-graded augmentation of a knot to a
  field sends $`t`$ to $`-1`$ (section 6.2).
- The number of augmentations over $`\mathbb{F}_p`$ follows from the ruling polynomial (section 6.4), so it is known
  before a DGA is built (`augmentation_number`). If it is above `max_augmentations` for one of the knots, both tests are
  skipped for this $`p`$. Otherwise the sweep of section 6.8 lists the augmentations. If a sweep of the front reaches
  its own limit, both tests are skipped as well.
- `HOMOLOGY` takes the numbers of classes from `homotopy_class_counts` (section 6.5).
- `PAIRS` takes one augmentation from each class and the dimensions from `hom_dimension_table` (section 6.6). It is
  skipped if one of the knots has more than `max_classes` classes. If $`\Lambda_-`$ has fewer than two classes there is
  nothing to compare, and the test counts as done.
- `HOMOLOGY` runs for all $`p`$ before `PAIRS` does. If $`\Lambda_-`$ has no $`\mathbb{Z}`$-graded ruling, it has no
  augmentation over any field, and both tests count as done for every $`p`$.
- Two numbers are found in two ways: the number of augmentations and, in `PAIRS`, the number of classes with each
  linearized homology. If the two ways disagree, there is a bug, and the function raises `RuntimeError` instead of
  giving an answer.

The result lists the tests that were done in `tested` and those that a limit left out in `skipped`. `ALEXANDER` for
$`g > 0`$ is in neither, because it does not apply.

**Two examples from Pan's paper.** There is no cobordism from $`6_1`$ up to $`4_1`$ (Proposition 5.7). The knot `fig8`
of section 7.3 is the $`4_1`$:

```pycon
>>> from legendrian_links.cobordisms import cobordism_test
>>> knot_6_1 = ll.PlatDiagram(n_strands=4, front_crossings=[1, 2, 2, 0, 0, 0, 0, 1, 1])
>>> result = cobordism_test(knot_6_1, fig8)
>>> result.obstruction.name, result.tb, result.genus
('HOMOLOGY', (-5, -3), 1)
>>> result.p, result.homology, result.class_counts
(2, {-1: 2, 1: 3}, (1, 0))

```

Over $`\mathbb{F}_2`$, $`6_1`$ has one class, with the linearized polynomial $`3q + 2q^{-1}`$. A cobordism would have
genus 1, so $`4_1`$ would need a class with $`3q + 2 + 2q^{-1}`$. It has none, since its only linearized polynomial is
$`2q + q^{-1}`$ (section 7.3).

There is a cobordism from the unknot up to $`m(9_{46})`$, but none back (proof of Theorem 5.19). The knot is `K9_46` in
`links.json`. Both knots have $`tb = -1`$, so a cobordism has genus 0. Their ruling polynomials are 2 and 1, so
$`P(q) = 2 - 1 = 1`$ is positive for every $`q`$:

```pycon
>>> from legendrian_links.rulings import ruling_polynomial
>>> unknot = ll.PlatDiagram(n_strands=2, front_crossings=[])
>>> m9_46 = ll.PlatDiagram(n_strands=8, front_crossings=[1, 3, 5, 2, 4, 2, 3, 4, 4, 5, 1, 2, 3, 0, 1])
>>> ruling_polynomial(m9_46), ruling_polynomial(unknot)
({0: 2}, {0: 1})
>>> result = cobordism_test(m9_46, unknot)
>>> result.obstruction.name, result.genus, result.q
('RULINGS', 0, 2)
>>> result = cobordism_test(unknot, m9_46)
>>> print(result.obstruction)
None
>>> [step.test.name for step in result.tested], result.skipped
(['TB', 'ALEXANDER', 'RULINGS', 'HOMOLOGY', 'PAIRS'], ())

```

In the last case all five tests were done and none found a reason. That there is a cobordism is known from Pan's
construction, and not from this answer.

### 7.5 Homology over the integers and its torsion

Over a field, homology is a list of dimensions. Over $`\mathbb{Z}`$ it is a list of groups, and these can have torsion.
`algebra/integral.py` computes them for a Legendrian knot in $`\mathbb{R}^3`$ with rotation number 0. The sources are

- **LN:** Lipshitz and Ng, [arXiv:2308.13482v2](https://arxiv.org/abs/2308.13482v2);
- **BC:** Bourgeois and Connolly, [arXiv:2510.22360v1](https://arxiv.org/abs/2510.22360v1).

**Definitions.** An augmentation to $`\mathbb{Z}`$ is a ring map $`\varepsilon \colon \mathcal{A} \to \mathbb{Z}`$ that is
0 on every chord of nonzero degree and satisfies $`\varepsilon(\partial a) = 0`$ for every chord $`a`$ (LN, Section 2.1).
For a knot $`\varepsilon(t) = -1`$, because this holds for fields by Leverson's theorem (LN, Section 2.1). The linearized
and bilinearized differentials are those of section 7.1, now on the free abelian group spanned by the chords (BC, Sections
2.2 and 2.3), and

$$`H_k = \ker \partial_k / \mathrm{im}\, \partial_{k+1}.`$$

The collection of these graded groups over all augmentations is an invariant of the knot, and so is the one over all
ordered pairs (BC, Sections 2.2 and 2.3).

**Example.** Bourgeois and Connolly's Example 4.1 is a pair of augmentations of the trefoil with
$`H_0 = \mathbb{Z} \oplus \mathbb{Z}/n`$ and nothing in other degrees. Each of the two alone has the homology
$`\mathbb{Z}`$ in degree 1 and $`\mathbb{Z}^2`$ in degree 0 (BC, Section 3.2). Their three crossings have the other sign, so
their values $`-1`$ and $`n`$ are $`1`$ and $`-n`$ here. The sign of $`n`$ does not change the groups:

```pycon
>>> trefoil_z = ll.PlatDiagram(n_strands=4, front_crossings=[1, 1, 1], lazy_disks=True)
>>> trefoil_z.set_lch(coeff_mod=0, lazy_augs=True, lazy_bilin=True)
>>> dga_z = trefoil_z.lch_dga
>>> x1, x2, x3 = dga_z.get_generators_by_grading(0)
>>> e_1, e_2 = {x1: 1}, {x1: 1, x2: 6}
>>> dga_z.integral_homology(e_1, e_2)
{0: Z + Z/6}
>>> dga_z.integral_homology(e_1), dga_z.integral_homology(e_2)
({1: Z, 0: Z^2}, {1: Z, 0: Z^2})

```

**Checking an augmentation.** `DGA.is_augmentation` tests both conditions of the definition for every generator, and
`integral_homology` refuses values that fail, with the first generator where they do. The constant term of $`\partial a`$
matters here: the zero map is not an augmentation of the trefoil, since $`\partial`$ of a right cusp has the term 1.

```pycon
>>> dga_z.is_augmentation(e_2), dga_z.is_augmentation({})
(True, False)
>>> dga_z.integral_homology({})
Traceback (most recent call last):
ValueError: aug_1 is not an augmentation: the differential of {4} is sent to 1, not to 0

```

**Computing the groups.** The slots of section 7.2 give the matrix of each $`\partial_k`$ as sparse columns of integers.

1. `homology_groups` checks that $`\partial`$ lowers the degree by 1 and that $`\partial^2 = 0`$.
2. `invariant_factors` makes each matrix diagonal by row and column operations. The pivot is always an entry of smallest
   absolute value, so the entries 1 and $`-1`$ come first. If the pivot does not divide its row and column, a smaller
   entry is left and becomes the next pivot.
3. The diagonal entries need not divide each other. `divisibility_chain` replaces two entries $`a, b`$ by
   $`\gcd(a, b), \mathrm{lcm}(a, b)`$ until each divides the next one, since
   $`\mathbb{Z}/a \oplus \mathbb{Z}/b \cong \mathbb{Z}/\gcd(a, b) \oplus \mathbb{Z}/\mathrm{lcm}(a, b)`$. These are the
   invariant factors, and their number is the rank of the matrix.
4. The rank of $`H_k`$ is $`\dim C_k - \mathrm{rank}\, \partial_k - \mathrm{rank}\, \partial_{k+1}`$, and its torsion is the
   sum of the $`\mathbb{Z}/n`$ over the invariant factors $`n > 1`$ of $`\partial_{k+1}`$.

An `AbelianGroup` stores the rank and the invariant factors, so two groups are isomorphic exactly when they are equal in
Python. All of this uses Python integers, which cannot overflow.

```pycon
>>> from legendrian_links.algebra.integral import divisibility_chain, integral_augmentations
>>> divisibility_chain([4, 6, 10])
(2, 2, 60)

```

**Searching for augmentations.** `integral_augmentations(dga, bound)` finds the augmentations with all values between
$`-B`$ and $`B`$, for $`B`$ = `bound`. It goes depth first through the chords of degree 0, on the equations
$`\varepsilon(\partial a) = 0`$ for the chords $`a`$ of degree 1 (section 6.1). It takes the first equation with the fewest
open chords, gives its first open chord each value in turn, and tests an equation as soon as all its chords have values.
Chords in no equation take every value. The list is sorted by the values, chord by chord.

```pycon
>>> found = integral_augmentations(dga_z, bound=6)
>>> found.complete, {x1: 1, x2: 6, x3: 0} in found.augmentations
(True, True)

```

- A knot can have infinitely many integer augmentations: in the example $`n`$ is any integer. So the list is complete
  only for the bound, and an empty list does not show that there are none.
- The search stops at `max_augmentations` or `max_steps`. Then `complete` is False and `stopped_by` names the limit.
- The list for one bound is not an invariant. Two diagrams of one knot can have different lists.

**Checks.** The tests compare the groups with these theorems, on samples of the augmentations that the search finds.
Write $`r_k`$ for the rank and $`T_k`$ for the torsion of $`H_k`$.

- For one augmentation, $`r_1 = r_{-1} + 1`$, $`r_k = r_{-k}`$ for $`k > 1`$, $`r_0`$ is even, and $`T_k \cong T_{-k-1}`$ for
  every $`k`$ (BC, Theorem 1.1, Corollary 2.2 and Section 3.1).
- If every chord of the diagram has degree at least 0, the homology is $`\mathbb{Z}`$ in degree 1 and
  $`\mathbb{Z}^{tb+1}`$ in degree 0, for every integer augmentation (LN, Proposition 2.9).
- For one augmentation or two, the alternating sum of the $`r_k`$ is $`tb`$, the Euler characteristic of the chain
  complex (section 7.3).
- For one augmentation or two, the dimension over $`\mathbb{F}_p`$ in degree $`k`$ is $`r_k`$ plus the number of invariant
  factors of $`T_k`$ and of $`T_{k-1}`$ that $`p`$ divides (universal coefficients). The dimensions come from
  `bilin_poincare_poly` of the DGA over $`\mathbb{F}_p`$.
- For an ordered pair, $`T_k(\varepsilon_1, \varepsilon_2) \cong T_{-k-1}(\varepsilon_2, \varepsilon_1)`$ for every $`k`$
  other than 0 and $`-1`$ (BC, proof of Corollary 2.2).

**What it does not cover.** Links are refused, because an augmentation of a link need not send every $`t_j`$ to $`-1`$
(Henry and Rutherford, [arXiv:1308.4662](https://arxiv.org/abs/1308.4662)). So are 1-handles, rotation numbers other than 0
and gradings mod $`m`$. If no torsion is found, that says nothing about the knot, unless a diagram of it has only chords of
degree at least 0 (LN, Proposition 2.9).

## 8. Links in connected sums of S^1 x S^2 (1-handles)

The code can also compute LCH for Legendrian links in $`\#^k (S^1 \times S^2)`$, following
[Ekholm and Ng](https://arxiv.org/abs/1307.8436). Such a link is drawn in *Gompf standard form*: a front in a strip,
where some strands leave through the right side of a 1-handle and come back through the left side, instead of
closing up with cusps.

**In a plat:**

- `num_one_handle` sets the number of 1-handles, and `num_strands_per_handle` the number of strands through each;
- the 1-handle strands are the top strands of the diagram, and the rest close with cusps as usual;
- `n_strands` counts both kinds, so it can be odd: `PlatDiagram(n_strands=1, front_crossings=[], num_one_handle=1,
  num_strands_per_handle=[1])` is one strand through one handle (section 11.6).

[1-handles](one_handles.md) lists the conventions in detail.

What changes in the mathematics:

- **New generators.** Each 1-handle $`l`$ has infinitely many *internal generators* $`c^p_{ij;l}`$ (`Cp_i_j_l` in the
  code).
  - *Which ones.* They are indexed by $`p \geq 0`$ and pairs of strands $`i, j`$ of the handle: $`c^0_{ij;l}`$ only
    for $`i < j`$, and $`c^p_{ij;l}`$ for every pair when $`p \geq 1`$.
  - *Numbering.* Strands are numbered from 0, from the top, by their height at the left edge of the diagram, so
    `C0_0_1_0` is $`c^0_{01}`$ of handle 0. (Ekholm and Ng, and Etgü and Lekili in section 11.7, number them from 1,
    so their $`c^0_{12}`$ is the code's `C0_0_1_h`.)
  - *Differentials.* The $`c^0`$ generators appear in the differentials of chords, and all of the internal
    generators have their own differentials, given by explicit formulas in Ekholm and Ng's section 2.3 (copied
    in [1-handles](one_handles.md#internal-generators-cp_i_j_l-and-truncation)).
  - *Degrees.* $`\vert c^p_{ij;l} \vert = 2p - 1 + \mu(i) - \mu(j)`$, so each degree has finitely many of them.
- **Truncation.** Since there are infinitely many internal generators in all, the code keeps the levels
  $`p \leq P`$, where $`P`$ is the smallest level that includes every generator of degree at most `handle_max_degree`
  (default 1).
  - Keeping whole levels gives a sub-DGA, since $`\partial c^p`$ only involves $`c^q`$ with $`q \leq p`$, and the
    differentials of chords only involve $`c^0`$.
  - Every generator left out has degree above `handle_max_degree`, by the choice of $`P`$, whatever the rotation
    numbers. This uses the $`\mathbb{Z}`$ grading, which the code always has: as in Ekholm and Ng (section 2.4.B),
    $`\vert t_j \vert`$ is $`-2`$ times Gompf's rotation number (below).
  - So with the default, the generators of degree 0 and 1, which are all that augmentations need, are all there.
  - A missing generator of degree $`N + 1`$ could only add a boundary in degree $`N`$. So linearized homology in
    degree $`d`$ is right once `handle_max_degree` is at least $`d + 1`$.
  - *Nonzero rotation numbers.* Setting $`t_j = -1`$ respects the grading only when that rotation number is 0.
    Otherwise the search finds only augmentations supported in $`\mathbb{Z}`$-degree 0, not those graded mod
    $`2\,\mathrm{rot}`$, which would need infinitely many $`c^p`$ (section 14).
- **New disks.** A disk cannot pass through a 1-handle, but it can end in one, between strands $`i`$ and $`j`$. In the
  disk segment graph this is one more kind of disk segment in the first and last columns
  (`PlatSegment._closure_disk_segments`), and in the disk's word it becomes the generator $`c^0_{ij;l}`$, placed where
  the disk meets the handle in counterclockwise order (`Disk.get_ccw_boundary`).
- **Half twists.** In the Lagrangian resolution, each 1-handle with more than one strand gets a half twist, which
  adds crossings. These are added in `_set_line_segments`, between the front crossings and the right cusp crossings.
- **Invariants.** $`tb`$, $`\mathrm{rot}`$ and linking numbers are only defined for null-homologous components, so
  the code reports them as `None`.
  - Gradings still come from the Maslov potential, with $`\vert t_j \vert`$ given by the Maslov mismatch.
  - Gompf's rotation number, counted from the cusps, is defined for every component.
    `PlatDiagram.rotation_number_with_handles(k)` computes it for component $`k`$.
  - When Gompf's rotation number is 0 on every component, the Maslov potentials are single valued and every
    $`t_j`$ has degree 0, and the 4-manifold made by surgery has $`c_1 = 0`$ (Gompf, Proposition 2.3). The
    symplectic homology code of section 11.6 needs this.

![The trefoil plat with its top two strands through one 1-handle. Left, the front: strands 0 and 1 run from a box at the left edge to a box at the right edge, crossing nothing at the top while the three front crossings sit between strands 1 and 2, and strands 2 and 3 close with cusps. Right, the resolved diagram: the same boxes, the base points t0 and t1, the front crossings {1}, {2}, {3}, the half twist crossing {4} between the two handle strands and the right cusp crossing {5}. A yellow disk runs from its positive corner at {4} to the right box, where it ends between strands 0 and 1, labeled C0_0_1_0, one of the 4 terms of the differential of {4}](figures/one_handle_gompf.svg)

*Left: the front of the example below, in its strip. The strands through the handle leave through the right box and
come back through the left box at the same height. Right: its resolved diagram. The half twist adds the crossing
`{4}`, so here the handle returns its strands in reverse order: the top one on the right comes back at the bottom on
the left. The yellow disk has its positive corner at `{4}`
and ends in the handle between strands 0 and 1, so its word is the handle generator `C0_0_1_0`.*

Here is the trefoil's plat with its top two strands sent through one 1-handle, over $`\mathbb{Z}`$:

```pycon
>>> handle = ll.PlatDiagram(n_strands=4, front_crossings=[1, 1, 1], num_one_handle=1, num_strands_per_handle=[2])
>>> handle.n_components, [k['tb'] for k in handle.knots], len(handle.chords), len(handle.disks)
(2, [None, None], 5, 10)
>>> handle.set_lch(coeff_mod=0, lazy_augs=True, lazy_bilin=True)
>>> for g, d in handle.lch_dga.differentials.items():
...     print(g, handle.lch_dga.gradings[g], '->', d)
{1} 0 -> 0
{2} 0 -> 0
{3} 0 -> 0
{4} 0 -> C0_0_1_0 + t_1*C0_0_1_0*{1}/t_0 + t_1*C0_0_1_0*{1}*{2}*{3}/t_0 + t_1*C0_0_1_0*{3}/t_0
{5} 1 -> 1 + {1} + {3} + {3}*{2}*{1}
C0_0_1_0 -1 -> 0
C1_0_0_0 1 -> 1 + C0_0_1_0*C1_1_0_0
C1_0_1_0 1 -> C0_0_1_0*C1_1_1_0 + C1_0_0_0*C0_0_1_0
C1_1_0_0 1 -> 0
C1_1_1_0 1 -> 1 + C1_1_0_0*C0_0_1_0
>>> handle.lch_dga.check_d_squared()
[]

```

The chord `{4}` used to come from a right cusp. Now its strands go through the handle, so it is a half twist
crossing, and its disks end in the handle and pick up `C0_0_1_0`. The disk in the figure gives the first term. The
other three end in the left box. The signs of these new corners cannot be checked
by $`\partial^2 = 0`$ alone, so the tests compare them with a case worked by hand and with Ekholm and Ng's
Proposition 3.6.

**Augmentations and homology with handles.** Augmentations and (bi)linearized homology work with 1-handles too.

- Augmentations only see the generators of degree 0 and the differentials of degree 1, which the default
  `handle_max_degree=1` keeps, so the search is exact.
- The Poincaré polynomials stop at degree `handle_max_degree - 1` (the DGA's `homology_max_degree`), the last degree
  the truncation leaves right. Higher degrees are left out of the polynomials, so by default they show degrees at most
  0 only.

This diagram has no augmentations to $`\mathbb{Z}/2`$, because of the line `C1_0_0_0 1 -> 1 + C0_0_1_0*C1_1_0_0`
above. An augmentation sends `C0_0_1_0`, of degree $`-1`$, to 0, so it would send this differential to 1 instead of
0. `tests/test_handle_augmentations.py` has diagrams with several augmentations, checked against a brute-force search.

```pycon
>>> handle.set_lch()
>>> handle.lch_dga.n_augs
0

```

```pycon
>>> [handle.rotation_number_with_handles(k) for k in range(handle.n_components)]
[0, 0]

```

Both components of this example have Gompf rotation number 0, so its DGA is $`\mathbb{Z}`$ graded. The surgery code
of section 11 also uses 1-handles, for symplectic homology: it builds its own copy of this DGA with as many of the
$`c^p_{ij;l}`$ as the computation needs (section 11.6).

## 9. The planar diagram algebra (RSFT in the code)

### 9.1 What "RSFT" means in this code

The code's `rsft.py` and `pda.py` compute the *planar diagram algebra* (PDA) of
[Avdek, *A filtered generalization of the Chekanov–Eliashberg algebra*](https://arxiv.org/abs/2205.13031). It is
called RSFT in the code and the web app because it comes from rational symplectic field theory. It is not Ng's
Legendrian rational SFT ([arXiv:0806.4598](https://arxiv.org/abs/0806.4598)), which is a different theory with
generators $`p_i, q_i`$ for each chord.

For a link with several components, LCH counts disks with one positive corner. The PDA also counts disks with
two positive corners, which carry information about how the components interact. To do that, its generators are
words of chords that go around several components.

### 9.2 Generators: admissible cyclic words

Write $`\mathrm{bottom}(k)`$ and $`\mathrm{top}(k)`$ for the components where the chord $`k`$ starts and ends. A cyclic word of chords
$`w = k_0 k_1 \cdots k_{l-1}`$ is *admissible* when

- it is **composable**: $`\mathrm{top}(k_i) = \mathrm{bottom}(k_{i+1})`$ for every $`i`$, with indices mod $`l`$ (so the word closes up), and
- its **top components are distinct**: each component appears as a `top` at most once.

So a word goes from component to component along chords and comes back to where it started, visiting each component
at most once.

- Its length is at most the number of components.
- A word of length 1 is a pure chord.
- Rotations of a word count as different generators. ("Cyclic" here only says that the word closes up. The
  `'cyclic'` algebra of section 9.5 is a different thing: there a word is also identified with its rotations.)

**Building the words.** The code builds these words in `RSFTMixin._set_composable_admissible_words`. It starts with
the words of length 1 and builds the words of length $`n`$ from those of length $`n - 1`$, adding a chord at the end
when it is composable with the last letter and the result is still admissible. The cyclic words are the ones whose
last letter is also composable with the first (`_set_rsft_generators`).

**Grading.** The degree of a word is

```math
\vert w \vert = \sum_i \bigl(\mu(\text{top of } k_i) - \mu(\text{bottom of } k_i)\bigr) + l - 1,
```

with $`\mu`$ the Maslov potential, which is Avdek's formula in the code's conventions (`rsft_word_grading`).

- It is in $`\mathbb{Z}`$ when every rotation number is 0. Otherwise the potential jumps at the base points, and the
  degree is only defined modulo $`2\gcd(\mathrm{rot})`$.
- With `rsft_h1_coefficients=True`, the code uses coefficients in $`\mathbb{F}[H_1]`$, with one variable $`T_j`$ of
  degree $`-2\,\mathrm{rot}_j`$ for each component (counted at the same base points as the $`t_j`$ of LCH), and the
  grading is in $`\mathbb{Z}`$ again.
- With 1-handles, `set_rsft` raises `NotImplementedError`: no published construction defines the PDA for links in
  $`\#^k(S^1 \times S^2)`$ (section 14).

**Filtration.** The *filtration level* of a word is its length. Section 10 explains what it is used for.

#### Partitions into blocks

Avdek's theory allows any partition of the link into groups of components, its *blocks*. The default partition
separates every component, which is the setting described above.

- `PlatDiagram(rsft_partition=[[0, 1], [2]])`, or `set_rsft(partition=...)`, groups components into blocks.
- Then "component" in this section means block: a word visits each block at most once, and the arcs of $`PD(w)`$,
  the polygon of section 9.3, are labeled by blocks (`pda.top` and `pda.bottom` take the block of each component).
- With the whole link in one block, every word is a single chord and only disks with one positive corner inscribe,
  so the algebra is the LCH DGA mod 2:

```pycon
>>> one_block = ll.PlatDiagram(n_strands=6, front_crossings=[3, 1, 2, 2, 1, 3, 3], rsft_partition=[[0, 1]])
>>> one_block.set_rsft()
>>> one_block.set_lch()
>>> sorted(map(str, one_block.rsft_dga.lin_poly_list)) == sorted(map(str, one_block.lch_dga.lin_poly_list))
True

```

The legacy method, an older way of computing the differential that is kept for comparison (`rsft_method='legacy'`,
section 12.1), does not take partitions.

### 9.3 The differential: inscribing disks into PD(w)

Each word $`w`$ has a *planar diagram* $`PD(w)`$: a polygon with one vertex for each letter, in cyclic order. The edge
from $`k_i`$ to $`k_{i+1}`$ is labeled by the component $`\mathrm{top}(k_i) = \mathrm{bottom}(k_{i+1})`$. Since the top components are
distinct, each component labels at most one edge.

A disk contributes to $`\partial w`$ when it *inscribes* into $`PD(w)`$ (Avdek, section 3). Going around the disk
counterclockwise, starting at a positive corner:

- each boundary arc of the disk must lie on the edge of $`PD(w)`$ with the same component label;
- each positive corner must be a letter of $`w`$, and the positive corners must be met in their order around $`PD(w)`$;
- each negative corner $`c`$ cuts off a region of $`PD(w)`$: the disk's boundary goes from the edge labeled $`\mathrm{top}(c)`$,
  across $`c`$, to the edge labeled $`\mathrm{bottom}(c)`$, skipping the vertices of $`PD(w)`$ in between;
- going once around the disk goes once around $`PD(w)`$.

The letters of $`w`$ need not all be positive corners. In the polyfillable link of section 9.6, the disk with one
positive corner at `{5}` and negative corners at `{4}` and `{1}` inscribes into `{2,5}`, where `{4}` skips the vertex
`{2}`. This gives the term $`\{2,4\}\{1\}`$ of $`\partial\{2,5\}`$.

![Left: the polyfillable link's resolved diagram, components 0 in blue and 1 in orange, with the disk shaded that has its positive corner at {5} and negative corners at {1} and {4}. Right: PD({2,5}), a two-gon with vertices {2} and {5}, its upper edge labeled 1 and its lower edge labeled 0. The cut of {1} takes a small region with no vertex off edge 1, and the cut of {4} runs from edge 1 to edge 0 and takes off the region holding the vertex {2}. The output words are {2,4} and {1}, the term {2,4}{1} of the differential of {2,5}](figures/polyfillable_inscription.svg)

*Left: the disk on the diagram. Right: its inscription into $`PD(\{2,5\})`$. The region cut off by `{4}` holds the
vertex `{2}`, which is a letter of the word but not a corner of the disk, so its output word is `{2,4}`. The region
cut off by `{1}` holds no vertex, so its output word is `{1}`.*

**Output words.** Each region cut off by a negative corner gives an output word: the negative chord followed by the
vertices it skips. The disk contributes the product of these words. If the disk has no negative corners, it
contributes 1.

**Order of the factors.** The order follows Avdek's rule (Definition 3.4), implemented in `order_output_words`:

1. go around $`PD(w)`$ from $`k_0`$;
2. start each output word at its first letter in this traversal;
3. multiply the words in the order of their starting letters.

In this traversal, a negative corner $`c`$ sits on the edge labeled $`\mathrm{top}(c)`$, from $`k_i`$ to $`k_{i+1}`$: it
comes after $`k_i`$, the last vertex the disk's boundary passed, and before the vertices it skips (if any). So an
output word starts with its negative chord, unless it contains $`k_0`$, and then it starts at $`k_0`$. Section 9.4
works through one example.

**Knots.** For a knot, every admissible word is a single chord, and inscribing a disk into $`PD(k)`$ just reads off
its negative corners. So for a knot, the PDA is the Chekanov–Eliashberg DGA mod 2. The new information comes from
links.

The simplest example is the Hopf link (which, as we saw, is also the 2-copy of the unknot). It has seven disks, and
one of them, `[('l', 1), ('r', 2)]`, has two positive corners and no negative ones:

```pycon
>>> hopf_rsft = ll.PlatDiagram(n_strands=4, front_crossings=[1, 1], rsft_algebra='tensor')    # words do not commute (9.5)
>>> [[(dc.corner, dc.chord.x) for dc in d.disk_corners] for d in hopf_rsft.disks]
[[('r', 3)], [('d', 1), ('d', 2), ('r', 3)], [('r', 4)], [('r', 4), ('u', 2), ('u', 1)], [('l', 1), ('r', 2)], [('l', 3)], [('l', 4)]]
>>> hopf_rsft.set_rsft()
>>> r = hopf_rsft.rsft_dga
>>> for g, d in r.differentials.items():
...     print(g, r.gradings[g], r.filtration_levels[g], '->', d)
{3} 1 1 -> 0
{4} 1 1 -> 0
{1,2} 1 2 -> 1
{2,1} 1 2 -> 1
>>> r.n_augs
0

```

Each line shows the word, its degree, its filtration level and its differential.

- **Words of length 1.** The words `{3}` and `{4}` are the pure chords. Their LCH differentials
  $`1 + 1/t + \{1\}\{2\}/t`$ vanish here. Mod 2, and without $`t`$, the two unknot disks cancel. The third disk cannot
  inscribe, because its negative corners need an edge of $`PD(w)`$ labeled by the other component, which a word of
  length 1 does not have.
- **Words of length 2.** The words `{1,2}` and `{2,1}` go from one component to the other and back. The disk with
  positive corners at `{1}` and `{2}` inscribes into both of them, with no regions, so
  $`\partial\{1,2\} = \partial\{2,1\} = 1`$.

Since `1` is a boundary, the PDA of the Hopf link has no augmentations, while its LCH DGA has one.

![The Hopf link disk with two positive corners](figures/hopf_rsft_disk.svg)

*The disk `[('l', 1), ('r', 2)]`. It starts at `{1}`, ends at `{2}`, and has no negative corners. LCH ignores it,
but it gives the term $`1`$ in $`\partial\{1,2\}`$ and $`\partial\{2,1\}`$.*

### 9.4 How the code computes the differential

`pda.differential(words, disks)` computes $`\partial`$ in the tensor algebra, mod 2.

1. It makes an index from each chord to the words that contain it.
2. For each disk, it takes its first positive corner, looks up the words that contain that chord, and tries to
   inscribe the disk into each of them (`pda.inscribe`).
3. The inscription walks once around the disk's corners, keeping track of which edge of $`PD(w)`$ the boundary is on
   and how many vertices it has passed. It gives up as soon as a rule fails.
4. Terms are collected in sets with symmetric difference, so a term found twice cancels, as it should mod 2.

Here is one inscription in detail, in the 3-copy of the unknot. Its chords join three components, and the word
`{3,6,5}` goes around all three:

```pycon
>>> from legendrian_links import pda
>>> u3 = ll.PlatDiagram(n_strands=2, front_crossings=[], n_copy=3, rsft_algebra='tensor')
>>> [(c.x, c.bottom_line_segment.knot_label, c.top_line_segment.knot_label) for c in u3.chords]
[(1, 1, 0), (2, 2, 1), (3, 2, 0), (4, 0, 2), (5, 1, 2), (6, 0, 1), (7, 0, 0), (8, 1, 1), (9, 2, 2)]
>>> w = tuple(u3.get_chord_from_x(x) for x in (3, 6, 5))
>>> for d in u3.disks:
...     corners = [(dc.chord, dc.pos_neg) for dc in d.disk_corners]
...     if pda.inscribe(w, corners) is not None:
...         print([(dc.corner, dc.chord.x) for dc in d.disk_corners], '->', pda.disk_term(w, corners))
[('d', 2), ('d', 4), ('r', 6)] -> ((3, 4), (2, 5))
[('r', 5), ('u', 4), ('u', 1)] -> ((3, 4), (1, 6))
[('d', 2), ('r', 3), ('u', 1)] -> ((1, 6), (2, 5))

```

The edges of $`PD(w)`$ are labeled 0 (from `{3}` to `{6}`), 1 (from `{6}` to `{5}`) and 2 (from `{5}` back to
`{3}`). Follow the first disk around its boundary:

1. Its positive corner is at `{6}`, a letter of $`w`$, and its boundary leaves it along edge 1.
2. The chord `{2}` goes from component 2 up to component 1. So at the negative corner `{2}` the boundary jumps from
   edge 1 to edge 2, skipping the vertex `{5}`: the output word is `{2,5}`.
3. The chord `{4}` goes from component 0 up to component 2. So at the negative corner `{4}` the boundary jumps from
   edge 2 to edge 0, skipping the vertex `{3}`, which gives the cyclic word `{4,3}`.
4. The boundary comes back to `{6}` along edge 0, having gone once around.

Now order the output words. `{4,3}` contains $`k_0 = \{3\}`$, so it is written starting there, as `{3,4}`. `{2,5}`
does not contain $`k_0`$, so it starts with its negative chord. Ordered by starting letter, the term is `{3,4}{2,5}`.

![The disk on the diagram, and its inscription into PD(w)](figures/unknot3_inscription.svg)

*Left: the disk with corners `('d', 2)`, `('d', 4)`, `('r', 6)` in the 3-copy of the unknot: its positive corner is
at `{6}` and its negative corners at `{2}` and `{4}`. Right: $`PD(w)`$, a triangle whose edges are labeled by
components; each edge has the color of its component on the left. Each negative corner cuts off a corner of the
triangle, and the letters it cuts off, with the negative chord, make an output word.*

In the tensor algebra, the differential of `{3,6,5}` is the sum of the three terms, with their factors in this order:

```pycon
>>> u3.set_rsft(lazy_augs=True, lazy_bilin=True)
>>> u3.rsft_dga.differentials[u3.get_rsft_generator_from_word(w).symbol]
{1,6}*{2,5} + {3,4}*{1,6} + {3,4}*{2,5}

```

### 9.5 Which algebra?

Avdek defines the PDA as the tensor algebra $`T(V)`$ on the words, and also its graded commutative and cyclic
quotients $`PDA^{\mathrm{com}}`$ and $`PDA^{\mathrm{cyc}}`$ ([arXiv:2205.13031](https://arxiv.org/abs/2205.13031) v5,
section 1.2). The code computes the differential in $`T(V)`$ and then projects it with
`pda.to_algebra`, according to the `rsft_algebra` argument:

- `'tensor'`: words do not commute.
- `'commutative'` (the default): words commute. Mod 2 this just sorts the factors of each monomial.
- `'cyclic'`: words commute, and a word is identified with its rotations.

> **Open problem.** In the tensor algebra, $`\partial^2 = 0`$ fails with the code's current ordering of output words.
> Whether some other ordering, or a different reading of Avdek's definition, makes it hold is open; so is the choice
> of algebra.

What is known:

- In the tensor algebra $`\partial^2 \neq 0`$ for the 2-copy of the Hopf link, the 2-copy of the trefoil and the link
  `poly_double_trefoil` in `links.json` (a polyfillable link made of two trefoils, on 8 strands).
- In each case the leftover terms are the same products in different orders, so they cancel when words commute.
  $`\partial^2 = 0`$ holds in the commutative and cyclic algebras on the links of the tests.

The commutative algebra is the default so that augmentations and linearized homology are well defined in the
meantime:

```pycon
>>> hopf2_tensor = ll.PlatDiagram(n_strands=4, front_crossings=[1, 1], n_copy=2, rsft_algebra='tensor')
>>> hopf2_tensor.set_rsft(lazy_augs=True, lazy_bilin=True)
>>> hopf2_tensor.rsft_dga.check_d_squared()
[{6,11,10,12}, {10,12,6,11}, {11,10,12,6}, {12,6,11,10}]
>>> hopf2 = ll.PlatDiagram(n_strands=4, front_crossings=[1, 1], n_copy=2)
>>> hopf2.set_rsft(lazy_augs=True, lazy_bilin=True)
>>> hopf2.rsft_dga.check_d_squared()
[]

```

The failures are pinned by tests in `tests/test_rsft.py`, so a fix will show up as a test that unexpectedly passes.
`DGA.set_all_bilin` checks $`d^2 = 0`$ for each (bi)linearized complex. On `poly_double_trefoil` in the tensor
algebra, the linearized complexes still have $`d^2 = 0`$, but for 3,504 of the 7,056 ordered pairs of augmentations
the bilinearized differential does not, and the polynomials computed for them (some with negative coefficients) are
not homology. The code still computes them, logs a warning and lists the pairs in `bilin_d_squared_failures`.

**One more consequence of the choice.** In the commutative and cyclic algebras, bilinearized homology with two
different augmentations is not well defined. It puts $`\varepsilon_1`$ on the letters to the left of the kept letter
and $`\varepsilon_2`$ on those to the right, an order that the commutative quotient forgets. So in those algebras the
code computes only linearized homology.

### 9.6 Example: the polyfillable link

The 2-component link `PlatDiagram(n_strands=6, front_crossings=[3, 1, 2, 2, 1, 3, 3])` is the *polyfillable* link of
the [screenshot of the web app](web_app.md#example-a-polyfillable-link-with-the-planar-diagram-algebra), which Avdek also computes (section 6.5 of his paper). Its diagram has 28 disks, and 11 of
them have two positive corners:

![The polyfillable link: its front, front_crossings = [3, 1, 2, 2, 1, 3, 3], with numbered strands, and its resolved diagram, with chords {1} to {10}, the two components in blue and orange in both panels, and the base points t0 and t1](figures/polyfillable.svg)

```pycon
>>> poly = ll.PlatDiagram(n_strands=6, front_crossings=[3, 1, 2, 2, 1, 3, 3])
>>> [(k['tb'], k['rot']) for k in poly.knots], len(poly.chords), len(poly.disks)
([(-1, 0), (1, 0)], 10, 28)
>>> sum(d.is_lch() for d in poly.disks), [len(d.pos_corners) for d in poly.disks].count(2)
(17, 11)
>>> poly.set_rsft()
>>> rp = poly.rsft_dga
>>> for g, d in rp.differentials.items():
...     print(g, rp.gradings[g], rp.filtration_levels[g], '->', d)
{1} 0 1 -> 0
{6} 0 1 -> 0
{7} 0 1 -> 0
{8} 1 1 -> 0
{9} 1 1 -> 1 + {1} + {1}*{6}*{7} + {7}
{10} 1 1 -> 1 + {1} + {1}*{6}*{7} + {7}
{2,4} 0 2 -> 0
{2,5} 1 2 -> 1 + {1}*{2,4}
{3,4} 1 2 -> 1 + {1}*{2,4}
{3,5} 2 2 -> {1}*{2,5} + {1}*{3,4}
{4,2} 0 2 -> 0
{4,3} 1 2 -> 1 + {1}*{4,2}
{5,2} 1 2 -> 1 + {1}*{4,2}
{5,3} 2 2 -> {1}*{4,3} + {1}*{5,2}
>>> rp.check_d_squared()
[]

```

The words of length 1 are the pure chords, and their differentials are the LCH differentials of the two components
mod 2. The words of length 2 go from one component to the other and back, through the mixed chords `{2}` to `{5}`.
Augmentations work exactly as for LCH (section 6), with the degree 0 words as unknowns:

```pycon
>>> rp.n_augs
3
>>> [[g for g, value in aug.items() if value is None] for aug in rp.augmentations_compressed]
[[{6}], []]
>>> for aug in sorted((sorted(aug.items(), key=str) for aug in rp.augmentations), key=str):
...     print(aug)
[({1}, 1), ({2,4}, 1), ({4,2}, 1), ({6}, 0), ({7}, 0)]
[({1}, 1), ({2,4}, 1), ({4,2}, 1), ({6}, 1), ({7}, 0)]
[({1}, 1), ({2,4}, 1), ({4,2}, 1), ({6}, 1), ({7}, 1)]
>>> rp.lin_poly_list
[2*q + 2]

```

How to read these:

- Every augmentation sends `{1}` to 1, because of $`\partial\{2,5\} = 1 + \{1\}\{2,4\}`$.
- The first compressed augmentation has a free variable `{6}` (the value `None`), so it counts twice: with the second,
  that makes 3. The first two rows of the list come from it, with `{6}` = 0 and `{6}` = 1.
- In every augmentation `{2,4}` equals `{4,2}`.

## 10. Filtrations and spectral sequences

### 10.1 Why a spectral sequence

Word length filters the linearized complexes of the PDA. Here is why.

1. In the linearized differential, all the factors but one are replaced by their augmentation values, so each term
   comes from one output word of one disk.
2. That word is made of one negative chord and some of the letters of $`w`$.
3. The disk's positive corners use up at least one letter of $`w`$, so the output word is never longer than $`w`$.

So the (bi)linearized differential does not increase the filtration level, and the filtration gives a spectral
sequence, as in Avdek's paper. Its pages are finer invariants than the homology alone.

### 10.2 The convention

With `spec_poly=True`, the (bi)linearized Poincaré polynomials of the PDA are replaced by three-variable
polynomials:

| Variable | Records |
|---|---|
| $`r`$ | the page: $`r^k`$ is page $`E_{k+1}`$ |
| $`p`$ | the filtration level (here $`p`$ is not a prime) |
| $`q`$ | the degree |

In the usual notation, $`d_k`$ is the differential that lowers the filtration by $`k`$ (on the first page, $`d_0`$ is
the part of the differential that preserves the filtration), and $`E_{k+1}`$ is the homology of $`d_k`$. The code's
polynomial is

```math
P(r, p, q) = \sum_{k \geq 0} \sum_{f, d} \dim E_{k+1}^{f, d} \, r^k p^f q^d.
```

So

- the coefficient of $`r^0`$ is $`E_1`$, the homology of the filtration-preserving part;
- the coefficient of $`r^1`$ is the page left after the differential that lowers the filtration by one;
- and so on.

The code computes pages up to the length of the filtration, so the coefficient of the last power of $`r`$ is the
homology of the whole complex, even when the pages stopped changing earlier. The length of the filtration depends on
the diagram, so two diagrams of one link can give polynomials that differ in how often the last page repeats.
`algebra.trim_repeated_pages` removes the repeats. `/compare` and `/similar` compare the result, with a note when the
last pages are 0, which the polynomial does not show (`algebra.pages_key`). (Here the
exponent $`d`$ of $`q`$ is the total degree, not the complementary degree $`q`$ of the Leray–Serre $`E^{p,q}`$.)

**A small example.** The `SpectralSequence` class works for any filtered, $`\mathbb{Z}`$-graded complex whose
differential has integer coefficients. The
[example](linearized_homology.md#example-the-morse-homology-of-a-heart-shaped-sphere) in the documentation is the Morse complex of a heart-shaped sphere, filtered by height, with

- two maxima $`w`$ and $`x`$ of degree 2,
- a saddle $`y`$ of degree 1, and
- a minimum $`z`$ of degree 0.

(These $`w, x, y, z`$ are local names for this example only.)

```pycon
>>> from legendrian_links import algebra
>>> w, x, y, z = sympy.symbols('w,x,y,z')
>>> gradings = {w: 2, x: 2, y: 1, z: 0}
>>> differentials = {w: algebra.Differential(y, coeff_mod=2), x: algebra.Differential(y, coeff_mod=2),
...                  y: algebra.Differential(0, coeff_mod=2), z: algebra.Differential(0, coeff_mod=2)}
>>> filtration_levels = {w: 4, x: 3, y: 2, z: 1}
>>> ss = algebra.SpectralSequence(gradings=gradings, differentials=differentials,
...                               filtration_levels=filtration_levels, coeff_mod=2)
>>> sympy.expand(ss.poincare_poly())
p**4*q**2*r**3 + p**4*q**2*r**2 + p**4*q**2*r + p**4*q**2 + p**3*q**2 + p**2*q + p*r**3 + p*r**2 + p*r + p
>>> algebra.ChainComplex(gradings=gradings, differentials=differentials, coeff_mod=2).poincare_poly()
q**2 + 1

```

Read it one power of $`r`$ at a time.

- $`r^0`$: no part of the differential preserves the filtration ($`\partial x = y`$ and $`\partial w = y`$ both
  lower it), so $`d_0 = 0`$ and the coefficient of $`r^0`$ has every generator: $`p + p^2 q + p^3 q^2 + p^4 q^2`$.
- $`r^1`$: $`d_1`$ is $`\partial x = y`$, from filtration 3 to filtration 2. It kills $`x`$ and $`y`$, so the
  coefficient of $`r^1`$ is $`p + p^4 q^2`$.
- $`r^2`$ and $`r^3`$: the map $`\partial w = y`$ lowers the filtration by 2, but $`y`$ is already gone, so nothing
  changes after that.

The last page agrees with the homology of the sphere, $`1 + q^2`$ (the `ChainComplex` line above).

![The heart-shaped sphere's spectral sequence: the generators by filtration p and degree q, with d_1 from x to y and the d_2 from w to y that is zero on E_2](figures/heart_spectral_sequence.svg)

### 10.3 How the code computes the pages

**Every page from ranks.** `SpectralSequence.poincare_poly` and `DGA.bilin_spectral_poly` both use
`SparseFilteredLayout` (`algebra/complexes.py`), which finds every page from ranks alone. Write $`F_f`$ for the span
of the generators of filtration level at most $`f`$, and

```math
Z^k_f = \{x \in F_f : dx \in F_{f-k}\}, \qquad B^k_f = F_f \cap d(F_{f+k}).
```

The standard formula is

```math
\dim E_k^f = \dim Z^k_f - \dim Z^{k-1}_{f-1} - \dim B^{k-1}_f + \dim B^k_{f-1},
```

degree by degree. Write $`R(a, b) = \dim\big(d(F_a) \cap F_b\big)`$, so that $`R(a, \infty)`$ is the rank of $`d`$ on
$`F_a`$. Then

- $`\dim Z^k_f = \dim F_f - R(f, \infty) + R(f, f - k)`$ (the kernel of $`d`$ on $`F_f`$, plus the part of
  $`d(F_f)`$ that lies in $`F_{f-k}`$), and
- $`\dim B^k_f = R(f + k, f)`$.

One row reduction gives every $`R(a, b)`$. Order the columns by level, order the rows by level too, and put each pivot
at the largest row of its column. After the columns up to level $`a`$, $`R(a, b)`$ is the number of pivots in rows of
level at most $`b`$. (The code counts the pivots above $`b`$ instead, which is $`R(a, \infty) - R(a, b)`$.) So the
whole sequence costs one sparse row reduction per degree (`pivot_rows_by_prefix` in `surgery/sparse_rank.py`), against
one per page and per filtration level before. On the sample links this is 4 to 300 times faster; for
`poly_double_trefoil` in the tensor algebra, 7056 pairs of augmentations take 0.8 s instead of 242 s (on this link the
pages of about half the pairs are not meaningful, section 9.5).

The (bi)linearized differentials of the PDA never raise the filtration (section 10.1). For a general
`SpectralSequence` input, any part that does is left out.

**Representatives of each page.** The same row reduction gives chains that represent a basis of each page
(`SparseFilteredLayout.representatives`, `SpectralSequence.representatives`, `DGA.bilin_spectral_representatives`).

1. Reduce the columns of each degree in order of level, each against the earlier columns with the same leading row.
2. Keep track of the combination $`V_g`$ of columns behind each reduced column (`reduce_with_chains` in
   `surgery/sparse_rank.py`). $`V_g`$ is $`g`$ plus generators of level at most that of $`g`$.
3. If $`d V_g`$ is not zero, its leading row is a generator $`h`$ of the degree below. Let
   $`s = \mathrm{level}(g) - \mathrm{level}(h)`$. Then $`V_g`$ and $`V_h`$ represent classes on the pages
   $`E_1, \dots, E_s`$, and $`d_s`$ on page $`E_s`$ takes one to the other. So both are gone from $`E_{s+1}`$ on (from
   the start when $`s = 0`$).
4. A cycle $`V_g`$ that is no column's leading row represents a class on every page.

This is the reduction $`D V`$ of the boundary matrix $`D`$, as in persistent homology. The tests check, with dense
linear algebra on random filtered complexes over $`\mathbb{Q}`$ and $`\mathbb{Z}/p`$, that

- the chains on each page lie in $`Z^k_f`$,
- none of their combinations lies in $`Z^{k-1}_{f-1} + B^{k-1}_f`$, and
- there are as many as the polynomial counts.

**History.** The pages used to be computed one at a time, with a change of basis on each page (the QRS
decomposition of `MatrixChainComplex`), until that code was removed in December 2026 because it gave wrong later
pages on about one random filtered complex in ten and stopped with an error on some links, such as $`m(5_2)`$
in the commutative algebra.

**The polyfillable link.** For the PDA, `PlatDiagram(..., spec_poly=True)` computes these polynomials for each pair of
augmentations. For the polyfillable link in the tensor algebra:

```pycon
>>> poly_ss = ll.PlatDiagram(n_strands=6, front_crossings=[3, 1, 2, 2, 1, 3, 3], spec_poly=True,
...                          rsft_algebra='tensor')
>>> poly_ss.set_rsft()
>>> sorted(set(map(str, poly_ss.rsft_dga.bilin_polys.values())))
['2*p*q*r + 2*p*q + 2*p*r + 2*p', 'p*q*r + p*q + p*r + p']
>>> poly_ss.rsft_dga.check_d_squared()
[]

```

How to read this:

- The link has 3 augmentations, so there are 9 ordered pairs. The 3 pairs of equal augmentations give the first
  polynomial and the 6 pairs of different ones the second.
- The filtration has two levels, so there are two pages, the coefficients of $`r^0`$ and $`r^1`$. In both
  polynomials they are the same. So $`d_1 = 0`$: the sequence stops at its first page.
- That page is already the homology: $`2 + 2q`$ for each linearization (as in section 9.6) and $`1 + q`$ for each
  pair of different augmentations.
- Every term has $`p^1`$, so all the homology sits in filtration level 1, on the words of length 1. The words of
  length 2 cancel among themselves already on the first page.

In the tensor algebra the code can compute the bilinearized polynomials of different augmentations too, which it
does not do in the commutative algebra (section 9.5).

## 11. Contact homology after Legendrian surgery

This section covers the subpackage `legendrian_links.surgery`. It is largely independent of sections 9 and 10, and
uses only the LCH DGA of sections 5 and 8. It has two halves, which share the truncation by action weight.

| Subsection | What it covers |
|---|---|
| 11.1 to 11.3 | Contact homology $`CH(X)`$ after surgery: the cyclic complex, action weights and truncation, and the steps in code. |
| 11.4 and 11.5 | Tools for both halves: cancelling generators, proofs of vanishing, and growth rates. |
| 11.6 | Symplectic homology $`SH(X)`$ as Hochschild homology, including links with 1-handles. |
| 11.7 and 11.8 | Faster and finer models for 1-handles: the Laurent handle model and the splitting by conjugacy class, used for $`T^*T^2`$ and $`T^*\Sigma_g`$. These are the most specialized parts of the document. |

### 11.1 The mathematics

**The setting.** Contact (−1)-surgery, also called Legendrian surgery, on a Legendrian link $`\Lambda`$ in the
standard contact 3-sphere produces a new contact 3-manifold $`Y`$. It comes with a filling: the Weinstein 4-manifold
$`X`$ made by attaching 2-handles to $`B^4`$ along $`\Lambda`$, with $`\partial X = Y`$.

**What $`CH(X)`$ means.** Following [Bourgeois, Ekholm and Eliashberg](https://arxiv.org/abs/0911.0026) (section 3.1
and footnote 4), $`CH(X)`$ is the *linearized* contact homology of $`Y`$, linearized with the augmentation that the
filling $`X`$ induces (holomorphic curves anchored in $`X`$). So it depends on the filling and not only on the contact structure. In the
same way, $`CH(B^4)`$ is the linearized contact homology of the standard $`S^3`$ with its filling $`B^4`$.

**How it is computed.** Their Theorem 5.1 builds a complex and their Theorem 5.2 shows that it computes $`CH(X)`$
(section 5.1). So $`CH(X)`$ can be computed from the LCH DGA of $`\Lambda`$: up to
a connecting map, it is built from $`CH(B^4)`$ and the *cyclic complex* $`LH^{\mathrm{cyc}}`$ of the DGA.

The cyclic complex is spanned by cyclic words of chords (words up to rotation, with the sign rule for rotating odd
degree letters), and its differential is induced by the LCH differential. The subpackage computes the homology of
this complex in each degree, over $`\mathbb{Q}`$ (section 11.3 says how the ranks are found). It combines it with
$`CH(B^4)`$ to bound $`CH(X)`$:

```math
h_k + c_k - \min(c_{k+1}, h_k) - \min(c_k, h_{k-1}) \;\leq\; \dim CH_k(X) \;\leq\; h_k + c_k,
```

where $`h_k = \dim H_k(LH^{\mathrm{cyc}})`$ and $`c_k = \dim CH_k(B^4)`$, which is 1 in each odd degree
$`k \geq 3`$ and 0 otherwise. Where the bounds come from:

- In Bourgeois, Ekholm and Eliashberg's complex the cyclic complex is the subcomplex, so the connecting map
  $`\delta`$ goes from $`CH_{k+1}(B^4)`$ to $`H_k(LH^{\mathrm{cyc}})`$. (In their Theorem 5.1 the differential is the
  lower triangular matrix with $`\delta_{LCH}`$ from $`CH(X_0)`$ to $`LH^{\mathrm{cyc}}`$, and their (5-1) counts
  $`\vert \gamma \vert - \vert w \vert = 1`$.)
- So $`\dim CH_k(X) = h_k + c_k - \mathrm{rk}\,\delta_{k+1} - \mathrm{rk}\,\delta_k`$.
- The two minima are the largest possible ranks of $`\delta_{k+1}`$ and $`\delta_k`$.

The connecting map counts holomorphic disks with one interior positive puncture at an orbit of $`S^3`$ and boundary on
$`\mathbb{R} \times \Lambda`$, and is not computed. The lower and upper bounds agree whenever it is
forced to vanish. [Surgery contact homology](surgery.md) has the full statement and the options.

**Degree convention.** The degrees are those of Bourgeois, Ekholm and Eliashberg, who grade a Reeb orbit by its
Conley–Zehnder index $`CZ(\gamma)`$ rather than the more common $`CZ(\gamma) + n - 3`$ (their section 2.1 and footnote
2). The Reeb orbits of the standard $`S^3`$ (a perturbed round sphere) have $`CZ = 3, 5, 7, \dots`$, one in each odd
degree; in the common grading they would sit in degrees $`2, 4, 6, \dots`$. Their section 7.1 gives these degrees,
$`\vert \gamma_k \vert = n - 1 + 2k`$ with $`n = 2`$, and puts them in one complex with the cyclic words of the
unknot's chord.

### 11.2 Why the code needs action weights

**Truncation by action.** The cyclic complex has infinitely many words, so it has to be truncated. The natural
truncation is by action: the differential decreases the action (the total length of the chords), so the words of
action at most $`\mathcal{A}`$ span a subcomplex.

**Action weights.** The code does not know the actual lengths of the chords. Instead it uses *action weights*: the
least positive integers $`w(c)`$ such that

```math
w(c) \geq 1 + w(b_1) + \dots + w(b_k) \quad \text{for every term } b_1 \cdots b_k \text{ of } \partial c
```

(`surgery.weights.action_weights`). The weight of a word is the sum of the weights of its letters.

- The weights are found by a fixed point iteration, starting from all weights 1.
- If the iteration does not stop, the differential has a directed cycle (a generator whose weight, through a chain
  of differentials, depends on its own), and the code raises `NotActionDecreasing`.
- A complex given other weights checks them when it is built, and raises a `ValueError` unless every chord is heavier
  than every word of its differential.

**Persistence rank and stability.** So the words of weight at most $`W`$ span a subcomplex $`F_W`$. A class in
$`H_k(F_W)`$ might only survive because the words that would kill it have weight above $`W`$. To remove these, the
code reports the rank of the map

```math
H_k(F_W) \to H_k(F_{W + \mathrm{window}})
```

(the *persistence rank*) instead of $`\dim H_k(F_W)`$. It calls a degree *stable* when this rank equals the rank of
$`H_k(F_{W - \mathrm{window}}) \to H_k(F_W)`$, one window lower. That is evidence that the rank has settled, not a
proof. For example, with $`W = 6`$ and window 2, the trefoil table in section 11.3 reports the rank from weight 6 to 8
and checks it against the rank from 4 to 6.

![The trefoil's cyclic complex in degree 0. A weight axis from 0 to 9 with the nested subcomplexes F4, F6 and F8 drawn as bars from 0 to 4, 6 and 8. Below, H0(F4) of dimension 42, H0(F6) of dimension 202 and H0(F8) of dimension 1164, with the map from F4 to F6 of rank 37, labeled checked against, and the map from F6 to F8 of rank 149, labeled reported as h0. Schematic bars show a class alive from 4 to 8, counted by both ranks; a class that appears after 4, counted by h0 only; and a class killed at weight 7, counted by dim H0(F6) but not by h0. Since 149 differs from 37, degree 0 is not stable](figures/persistence_stability.svg)

*The numbers are the trefoil's, from `compute_surgery_ch` with `max_weight` 4, 6 and 8. The persistence rank 149
leaves out the 53 classes of $`H_0(F_6)`$ that die by weight 8. It differs from the rank 37 one window lower, so
degree 0 is not stable, as the table in section 11.3 reports.*

A stable rank can be too low, when a class only appears at a larger weight, or too high, when the words that kill a
class are heavier than the window reaches (section 11.6 has an example).

The same truncation, persistence rank and stability are used for symplectic homology (section 11.6).

### 11.3 The steps in code

The trefoil shows each step.

**The quiver DGA.** `QuiverDGA.from_plat_diagram(pd)` takes `pd`'s integer LCH DGA at $`t = -1`$ (`pd.lch_dga`,
built with `set_lch(coeff_mod=0)` if it is missing or not over $`\mathbb{Z}`$) and turns it into a plain data
structure with integer coefficients, where each generator records its degree and the components at its two ends. This is a
*quiver DGA*: the components are the vertices and the generators are arrows between them.

- A word $`c_1 c_2 \cdots`$ is *composable* when $`\mathrm{bottom}(c_1) = \mathrm{top}(c_2)`$, and so on. Note that
  this is the opposite order to `Chord.is_composable_with` and to the PDA words of section 9.2 (see section 13).
- A *loop at component* $`i`$ is a composable word that starts and ends at $`i`$.
- The empty word at $`i`$ is the *idempotent* $`e_i`$, which is the unit for loops at $`i`$. (The 1 in
  $`\partial\{4\}`$ below is $`e_0`$.)

```pycon
>>> from legendrian_links.surgery.quiver_dga import QuiverDGA
>>> from legendrian_links.surgery.weights import action_weights
>>> from legendrian_links.surgery.cyclic_words import cyclic_words, canonical
>>> from legendrian_links.surgery.cyclic_complex import CyclicComplex
>>> q = QuiverDGA.from_plat_diagram(ll.PlatDiagram(n_strands=4, front_crossings=[1, 1, 1]))
>>> [(g.name, g.degree) for g in q.generators]
[('{1}', 0), ('{2}', 0), ('{3}', 0), ('{4}', 1), ('{5}', 1)]
>>> q.differential[3]
((1, ()), (-1, (0,)), (-1, (2,)), (-1, (0, 1, 2)))

```

Each term is `(coefficient, word)`, and generators are numbered from 0, so this says
$`\partial\{4\} = 1 - \{1\} - \{3\} - \{1\}\{2\}\{3\}`$.

**Weights and cyclic words.** Since $`\partial\{4\}`$ contains the word `{1}{2}{3}` of weight 3, the weight of `{4}` is
4:

```pycon
>>> weights = action_weights(q)
>>> weights
(1, 1, 1, 4, 4)
>>> cyclic_words(q, weights, 1, 4)
((3,), (4,))
>>> canonical(q, (1, 0)), canonical(q, (3, 3))
((1, (0, 1)), (0, (3, 3)))

```

- `cyclic_words(q, weights, degree, max_weight)` lists the cyclic words of a degree up to a weight, each in its
  canonical rotation. It builds them by depth-first search, adding letters that are composable with the last one,
  and pruning a branch as soon as the target degree can no longer be reached within the remaining weight. It also
  drops a branch as soon as its word does not begin any least rotation. Comparing the new letter with one earlier letter
  decides this (J. Sawada, Theoret. Comput. Sci. 301 (2003) 477-489, Theorem 1). The same bookkeeping tells which
  closed words are least rotations (the remark after that theorem), so no rotations are compared.
- `canonical(q, word)` returns the sign of the rotation and the least rotation of the word.
- The word `{4}{4}` gets coefficient 0. It is a *bad* word, the square of an odd degree word, which is 0 in the
  cyclic complex because rotating it changes its sign.

**The cyclic complex.** `CyclicComplex` then gives the differential on cyclic words:

```pycon
>>> cx = CyclicComplex(q)
>>> cx.basis(1, 4)
((3,), (4,))
>>> cx.boundary((3,))
{(0,): -1, (2,): -1, (0, 1, 2): -1}

```

The empty word is not part of the cyclic complex, so the term $`1`$ of $`\partial\{4\}`$ is dropped, and the boundary of `{4}`
in the cyclic complex is $`-\{1\} - \{3\} - \{1\}\{2\}\{3\}`$.

**Putting it together.** `compute_surgery_ch` computes the ranks of the boundary maps degree by degree, and returns a
result whose `table()` shows $`h_k`$, $`c_k`$ and the bounds of section 11.1.

**Implementation note.** How `compute_surgery_ch` computes the ranks:

- For each degree it reduces the boundary map column by column, modulo two large primes (`FilteredRanks` in
  `surgery/sparse_rank.py`). The rank over $`\mathbb{Q}`$ is taken to be the larger of the two ranks mod $`p`$,
  since a rank mod $`p`$ never exceeds the rank over $`\mathbb{Q}`$.
- For maps with at most 2,000 columns the rank is also computed exactly over $`\mathbb{Q}`$, by fraction-free
  elimination, and a disagreement raises an error. Above that the result is marked as not checked exactly.
- The columns come one at a time from the complex's `compute_boundary` and are never stored as a matrix. Only the
  leading row of each reduced column is kept. That is enough for the rank at every smaller cap (a prefix of the
  columns) and for the rank of the projection onto the elements of weight above any $`W`$ (the rows of weight at most
  $`W`$ set to zero): the second counts the boundaries of a higher cap $`F_{W'}`$ that lie in $`F_W`$, and so gives
  the persistence ranks of section 11.2.
- The degrees are reduced from the top down, so that the pivots of $`\partial_{k+1}`$ skip columns of $`\partial_k`$
  that would reduce to zero (the "clearing" of Chen and Kerber, *Persistent homology computation with a twist*,
  2011). A reduced column of $`\partial_{k+1}`$ led by row $`j`$ is a cycle whose largest element is $`j`$, so column
  $`j`$ of $`\partial_k`$ depends on the columns before it. The ranks do not change, and the columns skipped are the
  ones that cost the most. The boundary of a skipped column is not computed either, when both primes skip it and, if the
  exact pass runs, that pass does too. (With only small primes given, it is still computed without the exact pass: a
  column that is zero only modulo 3 can have entries 3.)
- Before computing anything it checks the number of cyclic words in each degree against a generating function for
  necklaces (`surgery/necklace.py`), which catches mistakes in the enumeration.
- A separate model of cyclic homology, the `(b, B)` complex of Connes (`surgery/connes.py`), is used in the tests to
  check the results on small cases.

**Reading the table.** The columns of `table()` are the degree $`k`$, $`h_k`$, whether degree $`k`$ is stable
(section 11.2; `-` when stability was not checked), $`c_k`$, and the bound on $`\dim CH_k(X)`$. The bound is a single
number when the lower and upper bounds agree, and `lower..upper`, such as `164..165`, when they do not.

For the standard unknot, the lower and upper bounds agree in every degree computed. (Surgery on it gives the lens
space `L(2, 1)` with its tight contact structure.)

```pycon
>>> from legendrian_links.surgery import compute_surgery_ch
>>> result = compute_surgery_ch(ll.PlatDiagram(n_strands=2, front_crossings=[]), degrees=range(0, 8), max_weight=8)
>>> print(result.table())
Cyclic words of action weight <= 8
  k    h_k  stable  c_k  dim CH_k(X)
------------------------------------
  0      0       -    0            0
  1      1       -    0            1
  2      0       -    0            0
  3      1       -    1            2
  4      0       -    0            0
  5      1       -    1            2
  6      0       -    0            0
  7      1       -    1            2
window = 0: stability was not checked.

```

For the trefoil, $`h_0`$ grows with every cap computed, and degrees 0 and 1 stay unstable at every cap the code can
reach. The table says so:

```pycon
>>> print(compute_surgery_ch(trefoil, degrees=range(0, 5), max_weight=6, window=2).table())
Cyclic words of action weight <= 6 (h_k from weight 6 to 8, stability checked against 4 to 6)
  k    h_k  stable  c_k  dim CH_k(X)
------------------------------------
  0    149      no    0          149
  1      3      no    0            3
  2      0     yes    0            0
  3      0     yes    1            1
  4      0     yes    0            0
h_k differs from its value one window lower (weight 4 to 6) in degrees 0, 1; those values and the bounds that use them are truncation-limited.

```

**Requirements.**

- The surgery code needs every component to have $`\mathrm{rot} = 0`$.
- `compute_surgery_ch` refuses diagrams with 1-handles, since contact homology with 1-handles would need the contact
  homology of $`\#^k (S^1 \times S^2)`$. (Symplectic homology, in section 11.6, takes them.)

**Design.** The surgery code is deliberately separate from the rest of the package: only
`QuiverDGA.from_plat_diagram` touches `PlatDiagram` or sympy, and everything after that works with tuples of
integers, which is much faster.

### 11.4 Cancelling generators

The number of cyclic words grows exponentially with the cap, so a smaller DGA with the same homology helps a lot.
`surgery.cancel(dga)` removes generators in pairs, by Chekanov's destabilization. Suppose a generator $`a`$ has

```math
\partial a = \pm b + v,
```

where $`v`$ contains neither $`a`$ nor $`b`$, and $`\partial b`$ does not contain $`a`$. Then setting $`a = 0`$ and
replacing $`b`$ by $`\mp v`$ everywhere gives a smaller DGA that is quasi-isomorphic to the original.

- Since cyclic homology and Hochschild homology do not change under quasi-isomorphism, the homology of the cyclic
  complex and the symplectic homology are unchanged.
- The code repeats this until no pair is left, choosing pairs heaviest first and then by name, so the result does
  not depend on the order of the generators.

The plat `PlatDiagram(n_strands=4, front_crossings=[1])` is a standard unknot drawn with one extra crossing. Its DGA
has three generators, and $`\partial\{2\} = 1 - \{1\}`$:

```pycon
>>> from legendrian_links.surgery import cancel
>>> q_extra = QuiverDGA.from_plat_diagram(ll.PlatDiagram(n_strands=4, front_crossings=[1]))
>>> [(g.name, g.degree) for g in q_extra.generators], q_extra.differential
([('{1}', 0), ('{2}', 1), ('{3}', 1)], ((), ((1, ()), (-1, (0,))), ((1, ()), (-1, (0,)))))
>>> cancelled = cancel(q_extra)
>>> cancelled.pairs
(CancelledPair(a='{2}', b='{1}', sign=-1, substitution=((1, ()),)),)
>>> [(g.name, g.degree) for g in cancelled.dga.generators], cancelled.dga.differential
([('{3}', 1)], ((),))

```

Cancelling `{2}` against `{1}` replaces $`\{1\}`$ by $`1`$, so $`\partial\{3\} = 1 - \{1\}`$ becomes 0. What is left is one
generator of degree 1 with zero differential, the DGA of the standard unknot at $`t = -1`$.

**Weights after cancelling.** Substituting $`\mp v`$ for $`b`$ can make a word heavier than before, so the action
weights of the original DGA might no longer decrease along the new differential. `carry_weights` starts from the
original weights and raises them only where needed, and `cancelled.weights_kept` says whether any changed.
If a letter of $`v`$ leads back to $`b`$ through the differential, the smaller DGA can have no action weights at all.
Then `cancel` leaves that pair in place and tries the next one. Removing fewer pairs is always allowed.

**Using it.** `compute_surgery_ch(..., simplify=True)` and `compute_symplectic_homology(..., simplify=True)` cancel
first and list the cancelled pairs in their result. Ranks at a finite cap can differ from the unsimplified ones until
both have settled, because the two truncations are different.

The code uses the cancelled DGA only for homology. [Cancelling generators](surgery.md#cancelling-generators) advises against using it for augmentations or
bilinearized homology.

### 11.5 Proofs of vanishing and growth rates

Two more tools in `surgery/cancel.py` and `surgery/assemble.py` say something about the whole homology rather than
one degree at a time.

#### Acyclicity certificates

**The idea.** Suppose a loop $`x`$ at component $`i`$ has $`\partial x = e_i`$, the idempotent of that component.
Take any cycle $`y`$ of $`e_i\mathcal{A}`$, the complex of words $`c_1 \cdots c_n`$ with $`\mathrm{top}(c_1) = i`$ in
the order of section 11.3 (it contains the loops at $`i`$). Then $`\partial(xy) = y`$, so $`y`$ is a boundary. The
mirror argument, with $`yx`$, does the same for the words that end at $`i`$. So all of the homology at that
component vanishes.

This is the homology of the DGA $`\mathcal{A}`$ itself (over $`\mathbb{Q}`$), not a linearized homology.

**What it proves.** When every component has a certificate, the DGA is acyclic, so its Hochschild homology, and with
it the symplectic homology of section 11.6, vanishes. The cyclic complex of section 11.3 does not vanish with it,
because it leaves out the empty word: for the example below, `compute_surgery_ch` still finds $`h_1 = h_3 = 1`$.

**In code.** `acyclicity_certificate(dga, max_weight)` looks for such an $`x`$ among the degree 1 loops of weight at
most `max_weight`, by solving a linear system exactly over $`\mathbb{Q}`$. `check_certificate` recomputes
$`\partial x`$. A certificate is a proof; finding none proves nothing.

After `cancel` (section 11.4) a certificate is often a single generator, where the DGA itself needs a long sum of words.
`lift_certificate` turns one into the other. For one cancelled pair, let $`B = \partial a = \pm b + v`$. A certificate
$`x'`$ of the smaller DGA has $`\partial x' = e_i + z`$ in the larger one, where every word of the cycle $`z`$ contains
$`a`$ or $`B`$. Let $`h`$ look at the first of these letters in a word: it replaces $`B`$ by $`a`$, with the sign
$`(-1)^{\vert u \vert}`$ for the letters $`u`$ before it, and it is 0 on a word where that letter is $`a`$. Then
$`\partial h + h \partial`$ is the identity plus words with a lighter $`u`$. So $`z - \partial h z`$ is again such a
cycle, with lighter $`u`$, and after finitely many steps $`z = \partial y`$. The certificate is $`x = x' - y`$, and
`check_certificate` can check it without this argument.

For the unknot stabilized twice ($`tb = -3`$, $`\mathrm{rot} = 0`$) the certificate is $`x = -\{1\}`$:

```pycon
>>> from legendrian_links.surgery import acyclicity_certificate, check_certificate
>>> stabilized = QuiverDGA.from_plat_diagram(ll.PlatDiagram(n_strands=2, front_crossings=[0, 0]))
>>> stabilized.differential
(((-1, ()),), (), ((1, ()),))
>>> certificates = acyclicity_certificate(stabilized, 10)
>>> certificates
{0: AcyclicityCertificate(component=0, x=((Fraction(-1, 1), ('{1}',)),), max_weight=10)}
>>> check_certificate(stabilized, certificates[0])
True

```

**Removing certified components.** One certificate already helps. Let $`S`$ be a set of components with certificates
$`x_i`$, and let $`I \subset \mathcal{A}`$ be spanned by the words that visit $`S`$: that start or end on $`S`$, or have
a component of $`S`$ between two letters. The quotient $`\mathcal{B} = \mathcal{A}/I`$ has the generators with neither
end on $`S`$, and its differential leaves out the words that visit $`S`$. Then $`\mathcal{A} \to \mathcal{B}`$ is a
quasi-isomorphism over $`\mathbb{Q}`$, so $`HH(\mathcal{A}) \cong HH(\mathcal{B})`$.

1. $`I`$ is a two-sided ideal with $`\partial I \subset I`$, since $`\partial`$ replaces a letter by words with the same
   ends.
2. Cut each word of $`I`$ at its first visit to $`S`$. It is $`uv`$ in one way only, where $`u`$ visits $`S`$ only at its
   end $`i`$, and $`v`$ is any word of $`e_i\mathcal{A}`$.
3. Filter $`I`$ by the action weight of $`u`$ (section 11.2). In
   $`\partial(uv) = (\partial u) v + (-1)^{\vert u \vert} u \, \partial v`$, every word of $`\partial u`$ still ends
   on $`S`$ and is lighter than $`u`$. So after cutting $`(\partial u) v`$ at its first visits, the first factors are
   lighter than $`u`$.
4. So the graded pieces are sums of copies of $`e_i\mathcal{A}`$, one for each $`u`$, with the differential
   $`\pm\partial`$. They are acyclic, since $`\partial(x_i v) + x_i \, \partial v = v`$. By induction on the weight,
   $`I`$ is acyclic.
5. Quasi-isomorphic DGAs over a field have the same Hochschild homology, and the small complex of section 11.6 computes
   it for both, since both are free on their generators and have the weight filtration.

For a link in $`\mathbb{R}^3`$, $`\mathcal{B}`$ is the DGA of the sublink without $`S`$: a disk whose word does not
visit $`S`$ has no boundary there. `remove_components(dga, certificates)` checks each certificate and returns
$`\mathcal{B}`$. This is for $`HH`$ only. The cyclic complex of section 11.3 leaves out the empty words, so
`compute_surgery_ch` removes nothing.

#### Growth rates

In a stable degree the rank of $`H_k(F_W) \to H_k(F_{W'})`$ appears to have settled, and its value is the best
estimate of $`\dim H_k`$ (stability is evidence, not proof, section 11.2). In unstable degrees (like degree 0 of the
trefoil) the ranks keep growing with $`W`$ at the caps computed. McLean's growth rate measures how fast such ranks grow
for symplectic homology. `growth_profile(dga, caps, degrees)` returns

```math
r(W) = \sum_k \mathrm{rank}\bigl(H_k(F_W) \to H_k(F_{2W})\bigr)
```

for each cap $`W`$, summed over the given degrees, with $`F_W`$ the cyclic complex $`LH^{\mathrm{cyc}}`$ of section 11.3
truncated at weight $`W`$. The degrees should include every degree where the rank is not 0.

`fit_growth` fits $`\log r`$ against $`\log W`$ (the slope is a polynomial degree) and against $`W`$ (the slope is
an exponential rate). It leaves out the caps where $`r(W) = 0`$. `likely()` names the kind of growth whose fit is at least
three times closer. Otherwise it says `'undecided'`, as it always does for fewer than three caps with a nonzero rank.

The values of $`r`$ depend on the weights and are not invariants. McLean's growth rate uses the rank into the full
homology instead of the window $`W \to 2W`$.

For the standard unknot, $`r(W) = W/2`$, which grows like a polynomial of degree 1:

```pycon
>>> from legendrian_links.surgery import growth_profile, fit_growth
>>> unknot_q = QuiverDGA.from_plat_diagram(ll.PlatDiagram(n_strands=2, front_crossings=[]))
>>> profile = growth_profile(unknot_q, caps=[4, 6, 8, 10], degrees=range(0, 12))
>>> profile
{4: 2, 6: 3, 8: 4, 10: 5}
>>> fit = fit_growth(profile)
>>> round(fit.poly_degree, 3), fit.likely()
(1.0, 'polynomial')

```

These fits come from a few caps, so they are estimates, not proofs.

### 11.6 Symplectic homology

The 4-manifold $`X`$ of section 11.1, made by attaching 2-handles to $`B^4`$ along the link, is a Weinstein manifold
with boundary $`Y`$. Bourgeois, Ekholm and Eliashberg (Theorem 5.6 and Corollary 5.7, as $`B^4`$ is subcritical)
show that the symplectic homology of $`X`$ is their $`LH^{\mathrm{Ho}}(\Lambda)`$ (sections 4.4 and 4.5), a small
complex for the Hochschild homology of the LCH DGA $`\mathcal{A}`$, taken over the ring
$`R = \mathbb{Q}^{\#\text{components}}`$ of idempotents:

```math
SH(X) \cong LH^{\mathrm{Ho}}(\Lambda) = HH(\mathcal{A}).
```

Since $`SH(B^4) = 0`$, there is no connecting map to leave out. So unlike section 11.1 the ranks are the answer, up to
truncation by action weight. `compute_symplectic_homology(source, degrees, max_weight, window)` computes them, and
`HochschildComplex` (in `surgery/hochschild.py`) is the complex it uses.

**The complex.** The code uses the small model of $`HH`$ that comes from the resolution

```math
0 \to \mathcal{A} \otimes_R V \otimes_R \mathcal{A} \to \mathcal{A} \otimes_R \mathcal{A} \to \mathcal{A} \to 0,
```

where $`V`$ is spanned by the generators. Its basis has three kinds of elements.

- `('t', i)`: the empty loop at component $`i`$, in degree 0, written $`\tau_i`$ below. (It is the idempotent $`e_i`$, and
  has nothing to do with the base point variables $`t_j`$ of section 5.3.)
- `('c', w)`: a *checked* word, a nonempty word $`w = c_1 \cdots c_l`$ of generators that closes up into a composable
  loop, read from its first letter (so its rotations are different elements). Its degree is $`\vert w \vert`$.
- `('h', w)`: a *hatted* word, the same word with its first letter marked, in degree $`\vert w \vert + 1`$.

Write $`\mathrm{rot}(w, i)`$ for the rotation that starts at the $`i`$-th letter, with the Koszul sign (here
$`\mathrm{rot}`$ is a rotation of a word, not a rotation number):

```math
\mathrm{rot}(c_1 \cdots c_l, i) = (-1)^{\vert c_1 \cdots c_{i-1} \vert \, \vert c_i \cdots c_l \vert} \, c_i \cdots c_l \, c_1 \cdots c_{i-1}.
```

Then the differential is

```math
\begin{array}{rcl}
\partial(\tau_i) & = & 0, \\
\partial(w^{\vee}) & = & (\partial w)^{\vee}, \quad \text{with the empty word going to } \tau_{\mathrm{top}(c_1)}, \\
\partial(\widehat{c u}) & = & \mathrm{rot}(c u, 2)^{\vee} - (c u)^{\vee}
  - \displaystyle\sum_{\lambda b_1 \cdots b_m \in \partial c} \lambda \sum_{i = 1}^{m} \widehat{\mathrm{rot}(b_1 \cdots b_m u, i)}
  + (-1)^{\vert c \vert + 1} \, \widehat{c \, \partial u},
\end{array}
```

where $`w^{\vee}`$ is the checked word, a hat marks the first letter, and $`\partial w`$ and $`\partial u`$ are the DGA
differential applied by the Leibniz rule. A checked word $`c_1 \cdots c_l`$ closes up, with
$`\mathrm{bottom}(c_i) = \mathrm{top}(c_{i+1})`$ and $`\mathrm{bottom}(c_l) = \mathrm{top}(c_1)`$, so it is a loop based
at $`\mathrm{top}(c_1)`$, and the empty word goes to the idempotent of that component. A constant term of
$`\partial c`$ gives nothing in the middle sum.

- **Signs.** This is Bourgeois, Ekholm and Eliashberg's differential (4-2) to (4-5) (arXiv v4, section 4.4, page 35)
  with two misprints corrected. Their (4-5) reads
  $`d_{M}(\widehat{c_1} c_2 \cdots c_l) = \check{c}_1 c_2 \cdots c_l - c_1 \cdots \check{c}_l`$, with the second check
  on the last letter. It belongs on the second letter: the Hochschild boundary of a marked $`c`$ followed by $`u`$ is
  $`cu`$ minus $`uc`$ up to sign, and $`uc`$ starts at the second letter of $`cu`$. Their (4-4),
  $`\widehat{d}(\widehat{c} w') = S(dc)\, w' + (-1)^{\vert c \vert + 1} \widehat{c}\, (dw')`$, needs the opposite sign
  on the $`S`$ term. As printed they give $`\partial^2 \neq 0`$ for every choice of the signs of the three blocks of
  (4-2), for either word order, and for either sign of the rotation of a hatted word (on the trefoil, for example, at
  $`\widehat{a_1} a_4`$). This is not a difference of conventions. Their own Appendix D agrees with the correction: its
  (D-6), the dual of $`d_M`$, puts the last letter first, which is the transpose of the corrected $`d_M`$. With both
  corrections, and with a hatted letter counted in degree $`\vert c \vert + 1`$ when a word is rotated (the paper does
  not say), the result is this differential up to the sign of $`d_M`$ (checked on every element of the trefoil's complex
  up to weight 7). `HochschildComplex.check_d_squared` checks the signs used, and the tests compare the complex with the
  normalized bar complex degree by degree.
- **Truncation.** The rotation term keeps the action weight and every other term lowers it. So the elements of weight
  at most $`W`$ again span a subcomplex $`F_W`$, and the persistence ranks and stability of section 11.2 apply
  unchanged.

**Degrees.** $`LH^{\mathrm{Ho}}_j`$ is $`SH^{2 - j}(X)`$ in the cohomological convention of Seidel and of Etgü and
Lekili.

- The unit of $`SH`$ is in $`j = 2`$.
- When $`X = T^*Q`$, Viterbo's isomorphism makes $`LH^{\mathrm{Ho}}_j`$ the homology $`H_j(\mathcal{L}Q; \mathbb{Q})`$
  of the free loop space.
- The table prints both $`j`$ (column `j`) and $`2 - j`$ (column `SH^`).

**The unknot by hand.** The standard unknot has one generator $`c = \{1\}`$ of degree 1 with $`\partial c = 0`$ at
$`t = -1`$, so the basis up to weight 3 is:

```pycon
>>> from legendrian_links.surgery import HochschildComplex, compute_symplectic_homology
>>> hh = HochschildComplex(unknot_q)
>>> [hh.basis(j, 3) for j in range(4)]
[(('t', 0),), (('c', (0,)),), (('h', (0,)), ('c', (0, 0))), (('h', (0, 0)), ('c', (0, 0, 0)))]
>>> hh.boundary(('h', (0, 0)))
{('c', (0, 0)): -2}

```

The only nonzero part of $`\partial \widehat{cc}`$ is the rotation term. Since $`\vert c \vert = 1`$,
$`\mathrm{rot}(cc, 2) = -cc`$, so $`\partial \widehat{cc} = -cc - cc = -2\, cc`$, which kills $`cc`$ over $`\mathbb{Q}`$.

- In the same way each checked even power $`c^{2n}`$ is killed by $`\widehat{c^{2n}}`$.
- The odd powers $`c^{2n+1}`$, checked and hatted, are cycles that nothing kills.
- Together with $`\tau_0`$ this leaves rank 1 in every degree $`j \geq 0`$.
- This is the complex of Bourgeois, Ekholm and Eliashberg's Table 4 (section 7.1) for $`n = 2`$, where the only
  arrows go from $`\widehat{a^{2k}}`$ to $`\check{a}^{2k}`$. From it they get $`SH_j(T^*S^2) = \mathbb{Q}`$ for every
  $`j \geq 0`$.

Surgery on the unknot gives $`T^*S^2`$, and $`H_j(\mathcal{L}S^2; \mathbb{Q})`$ is indeed 1 in every degree
$`j \geq 0`$:

```pycon
>>> print(compute_symplectic_homology(ll.PlatDiagram(n_strands=2, front_crossings=[]), degrees=range(0, 6),
...                                   max_weight=8, window=4).table())
Hochschild complex, action weight <= 8 (rank from weight 8 to 12, stability checked against 4 to 8)
  j   SH^   rank  stable
------------------------
  0     2      1     yes
  1     1      1     yes
  2     0      1     yes
  3    -1      1     yes
  4    -2      1     yes
  5    -3      1      no
the rank differs from its value one window lower (weight 4 to 8) in degrees 5; those values are truncation-limited.

```

Degree 5 is not marked stable: its class is $`c^5`$, of weight 5, which is not yet in $`F_4`$, so the rank one window
lower is 0.

**Other checks.**

- The twice stabilized unknot gives 0 in every degree, as its certificate in section 11.5 predicts.
- The Hopf link, whose surgery is the $`A_2`$ Milnor fiber, gives ranks 2, 2, 2 in degrees $`j = 0, 1, 2`$, as Etgü
  and Lekili (arXiv:1502.07922, Corollary 42) predict: over a field of characteristic 0, $`SH^*`$ of the $`A_n`$
  Milnor fiber has rank $`n`$ in each degree $`* \leq 2`$.
- For the Hopf link, degrees $`j = 3, 4`$ give 2 and 2 too, stable from cap 20 with window 6 (2 seconds;
  timings from December 2026). Degrees 5 and 6 are 2 and stable at cap 30 (21 minutes, 2 GB). There, degrees 7 and 8 also give 2, not yet stable.
  With `basis='classes'` (below), degrees 0 to 6 take 2 minutes and 120 MB at cap 30 with window 6, and degrees 0 to 8
  are all 2 and stable at cap 32 with window 2 (48 seconds, 100 MB).

**Removed components.** `compute_symplectic_homology` first looks for acyclicity certificates of small weight, in the DGA
and in the smaller one that `cancel` gives, and removes the components that have one (section 11.5). It repeats this until no certificate is found, since removing one component
can make another's certificate lighter. The result names the removed components. For example, let one component pass
twice through a 1-handle, beside a standard unknot. Only the first has a certificate, and without it the ranks are those
of $`T^*S^2`$:

```pycon
>>> beside = ll.PlatDiagram(n_strands=4, front_crossings=[0], num_strands_per_handle=[2])
>>> ranks = compute_symplectic_homology(beside, degrees=range(0, 5), max_weight=8, window=2)
>>> ranks.h, [certificate.component for certificate in ranks.removed]
({0: 1, 1: 1, 2: 1, 3: 1, 4: 1}, [0])
>>> ranks.warnings[0]
'removed component 0: the empty loop there is a boundary, so SH does not change. The ranks are computed from the other components.'
>>> whole = compute_symplectic_homology(beside, degrees=range(0, 2), max_weight=8, window=2, certificate_weight=0)
>>> whole.h, whole.h_stable
({0: 2, 1: 2}, {0: True, 1: True})

```

The ranks of the components that are left are still truncated, so stable is still evidence there and not proof. In the
Laurent model (section 11.7), nothing is removed when `loop_class` or `conjugacy_class` is given, unless every component
is, because the classes are those of the whole link. A warning then names the components that have a certificate.

**Proven zeros.** When every component is removed, $`\mathcal{A}`$ is acyclic and $`HH(\mathcal{A}) = 0`$. Then
`compute_symplectic_homology` reports 0 as proven without computing ranks. This holds for every window: with `window=0` it returns 0, and not
$`\dim H_j(F_W)`$ for the weight cap $`W`$. One component that passes twice through a 1-handle shows why this helps.
With the certificates switched off, its ranks at cap 8 and window 2 look stable at 1:

```pycon
>>> twice = ll.PlatDiagram(n_strands=2, front_crossings=[0], num_strands_per_handle=[2])
>>> ranks = compute_symplectic_homology(twice, degrees=range(0, 2), max_weight=8, window=2, certificate_weight=0)
>>> ranks.h, ranks.h_stable
({0: 1, 1: 1}, {0: True, 1: True})
>>> print(compute_symplectic_homology(twice, degrees=range(0, 2), max_weight=8, window=2).table())
Symplectic homology of an acyclic DGA
  j   SH^   rank  stable
------------------------
  0     2      0  proven
  1     1      0  proven
every rank is 0, proven and not truncated: the DGA is acyclic, since each empty loop e_i is a boundary.

```

By hand: $`\partial \{1\} = c^0`$, $`\partial c^1_{00} = 1 + c^0 c^1_{10}`$ and $`\partial c^1_{10} = 0`$, so
$`\partial(c^1_{00} - \{1\} c^1_{10}) = 1`$.

#### Symplectic homology with 1-handles

For a link in $`\#^k (S^1 \times S^2)`$, attaching the 2-handles to $`\natural^k (S^1 \times B^3)`$ gives $`X`$. Since
the subcritical part has $`SH = 0`$, still $`SH(X) = HH(\mathcal{A})`$, with $`\mathcal{A}`$ the full DGA of Ekholm and
Ng, including the internal generators $`c^p_{ij;l}`$ of section 8. Every component must have Gompf's rotation number
0 (`rotation_number_with_handles`), so that the grading is in $`\mathbb{Z}`$.

That DGA is infinite, so `QuiverDGA.from_plat_diagram(pd, handle_levels=P)` keeps the levels $`p \leq P`$. The
`handle_model` argument chooses how: `'truncation'` and `'etgu-lekili'` below, or `'laurent'`, which replaces
2-strand handles by invertible letters (section 11.7).

- `'truncation'` (the default). The weight of $`c^p`$ is at least $`2p - 1`$.
  - Every weight is at least 1.
  - For $`p \geq 2`$, Ekholm and Ng's formula for $`\partial c^p_{ij}`$ has the term $`c^1_{ii} c^{p-1}_{ij}`$ (with
    coefficient 1, and no other term gives the same word), so
    $`w(c^p_{ij}) \geq 1 + w(c^1_{ii}) + w(c^{p-1}_{ij}) \geq 2 + w(c^{p-1}_{ij})`$.

  So the code takes $`P = \lceil (W + \text{window} + 1) / 2 \rceil`$, where $`W`$ is `max_weight`. Every generator
  left out is then heavier than any word the computation uses, so each $`F_W`$ it uses is exactly that of the
  infinite DGA.
- `'etgu-lekili'`. Keep only $`p \leq 1`$. Etgü and Lekili (Theorem 12) show that the subalgebra generated by the
  $`c^0`$ and $`c^1`$ is quasi-isomorphic to the whole internal algebra of a handle, so $`HH`$ is the same, with
  different weights. This is useful as a cross-check over long windows.

A single strand through one handle and closed up is a 1-handle cancelled by a 2-handle, so $`X = B^4`$ and $`SH = 0`$:

```pycon
>>> through_handle = ll.PlatDiagram(n_strands=1, front_crossings=[], num_one_handle=1, num_strands_per_handle=[1])
>>> through_handle.rotation_number_with_handles(0)
0
>>> sh = compute_symplectic_homology(through_handle, degrees=range(0, 5), max_weight=6, window=4)
>>> sh.handle_levels, [sh.h[j] for j in range(5)], all(sh.h_stable.values())
(6, [0, 0, 0, 0, 0], True)

```

Adding a standard unknot beside it gives $`T^*S^2`$ again, in both models (`'truncation'` and `'etgu-lekili'`).

From the command line, the surgery script (`legendrian-surgery`, section 12.1) computes symplectic homology with
`--sh`, and takes the strands through each 1-handle with `--strands-per-handle`.

#### A smaller complex: one cell for each rotation class

`HochschildComplex` has a checked and a hatted element for every rotation of a closed word. Over $`\mathbb{Q}`$ one of
each for every rotation *class* is enough. This is `RotationComplex` (`surgery/rotation_complex.py`), and
`compute_symplectic_homology(..., basis='classes')` uses it. The default is `basis='words'`, the complex above.

**Notation.** For a closed word $`v = AB`$ with $`A`$ of length $`g`$, write
$`T^g v = (-1)^{\vert A \vert \vert B \vert} B A`$, which is $`\mathrm{rot}(v, g + 1)`$. Positions count from 0.

- $`n(v)`$ is the period: the least $`n \geq 1`$ such that the rotation of $`v`$ by $`n`$ letters is $`v`$. And
  $`m(v)`$ is the length of $`v`$ divided by $`n(v)`$.
- $`v`$ is good when $`T^{n(v)} v = v`$ and bad when it is $`-v`$, as in section 11.3.
- $`\mathrm{rep}(v)`$ is the least rotation, and $`r(v)`$ is the number in $`1, \ldots, n(v)`$ with
  $`T^{r(v)} v = s(v) \, \mathrm{rep}(v)`$, $`s(v) = \pm 1`$. So $`r(v) = n(v)`$ when $`v = \mathrm{rep}(v)`$.

`rotation_data` in `surgery/cyclic_words.py` computes these.

**The cells** are the empty loops $`\tau_i`$ and, for every good word $`w = \mathrm{rep}(w)`$, a plain cell
$`[w]^{\vee}`$ of degree $`\vert w \vert`$ and a marked cell $`\widehat{[w]}`$ of degree $`\vert w \vert + 1`$. The
weights are 0 and the weight of $`w`$.

**The differential.** $`\partial \tau_i = 0`$ and:

- **(a)** With $`c(w, w')`$ the coefficient of $`w'`$ in the cyclic differential of $`w`$ (section 11.1),

  ```math
  \partial \widehat{[w]} = - \sum_{w'} \frac{m(w')}{m(w)} \, c(w, w') \, \widehat{[w']}.
  ```

  The divisions are exact.
- **(b)** $`\partial [w]^{\vee}`$ is the cyclic differential of $`w`$ in plain cells, plus the constants of
  $`\partial w`$ times $`\tau_{\mathrm{top}(c_1)}`$, plus a marked part. For the marked part, take each term $`c \, v`$
  of $`\partial w`$ with $`v`$ a nonempty word, bad words included. Set $`x = 2`$ and
  $`I = \{r(v), \ldots, n(v) - 1\}`$ if $`v`$ is good, and $`x = -1`$ and $`I = \{0, \ldots, n(v) - 1\}`$ if it is bad.
  Then, for every way to write $`v = A e B`$ with a letter $`e`$ and every term $`\lambda b`$ of $`\partial e`$, let
  $`y = A b B`$. If $`y`$ is not empty and good, add

  ```math
  c \, x \, (-1)^{\vert A \vert} \, \lambda \, s(y) \, N \; \widehat{[\mathrm{rep}(y)]},
  ```

  where $`N`$ is the number of positions $`g'`$ of $`y`$ with $`g' + 1 \equiv r(y)`$ mod $`n(y)`$ whose letter comes
  from a position of $`v`$ in $`I`$. The letters of $`b`$ come from the position of $`e`$, and the others from their own.

**The unknot by hand.** The word $`c^m`$ is bad for even $`m`$, since the first letter passes $`m - 1`$ odd letters. So
the cells are $`\tau_0`$ and $`[c^m]^{\vee}`$, $`\widehat{[c^m]}`$ for odd $`m`$, one in each degree $`j \geq 0`$. The
differential is 0, and rank 1 in each degree can be read off:

```pycon
>>> from legendrian_links.surgery import RotationComplex
>>> classes = RotationComplex(unknot_q)
>>> [classes.basis(j, 3) for j in range(6)]
[(('t', 0),), (('c', (0,)),), (('h', (0,)),), (('c', (0, 0, 0)),), (('h', (0, 0, 0)),), ()]

```

**The Hopf link by hand.** Take $`x, y, p, q`$ of degrees $`-1, 1, 1, 1`$ with $`\partial p = -xy`$ and
$`\partial q = -yx`$ (the DGA of the plat with crossings `[1, 1]`). The marked part of $`\partial [x y p p]^{\vee}`$ is
$`-2 \widehat{[x y x y x y]}`$:

- $`\partial(x y p p) = -x y x y p + x y p x y`$. The first word is its own $`\mathrm{rep}`$, so $`I`$ is empty.
- The second word $`v = x y p x y`$ is good with $`r = 3`$, $`n = 5`$ and sign $`+`$, so its plain cell cancels that of
  the first word, and $`x = 2`$, $`I = \{3, 4\}`$.
- Only $`p`$, at position 2, has $`\partial \neq 0`$. It gives $`y = x y x y x y`$ with $`\lambda = -1`$,
  $`\vert A \vert = 0`$, $`r(y) = n(y) = 2`$ and $`s(y) = 1`$.
- The positions $`g' = 1, 3, 5`$ of $`y`$ come from positions 1, 2 and 4 of $`v`$. Only 4 is in $`I`$, so $`N = 1`$, and
  the coefficient is $`1 \cdot 2 \cdot 1 \cdot (-1) \cdot 1 \cdot 1 = -2`$.

```pycon
>>> from legendrian_links.surgery import QuiverDGA
>>> hopf_q = QuiverDGA.from_terms([('x', -1, 0, 1), ('y', 1, 1, 0), ('p', 1, 0, 0), ('q', 1, 1, 1)],
...                               {'p': [(-1, ('x', 'y'))], 'q': [(-1, ('y', 'x'))]})
>>> hopf_classes = RotationComplex(hopf_q)
>>> hopf_classes.boundary(('c', (0, 1, 2, 2)))
{('h', (0, 1, 0, 1, 0, 1)): -2}
>>> hopf_classes.boundary(('h', (2, 2, 2)))
{('h', (0, 1, 2, 2)): 1}

```

The last line is formula (a): $`\partial(p p p)`$ has cyclic class $`-3 [x y p p]`$, and
$`-\tfrac{1}{3} \cdot (-3) = 1`$.

**Why the ranks are the same.** The proof of formulas (a) and (b) below has not been verified by a person. The tests
compare both formulas with the definition p D1 i - p D1 h D1 i on many examples.

1. *A contraction.* Write the differential of `HochschildComplex` as $`D_0 + D_1`$, where
   $`D_0(\widehat{v}) = (T v)^{\vee} - v^{\vee}`$ and $`D_0 = 0`$ on the checked words and the $`\tau_i`$. So $`D_1`$
   sends hatted words to hatted words. Let $`N(v) = \sum_{0 \leq g < n(v)} \widehat{T^g v}`$. Define $`i`$ from the
   small complex, $`p`$ to it, and $`h`$ by

   ```math
   \begin{array}{ll}
   i([w]^{\vee}) = w^{\vee}, & i(\widehat{[w]}) = \tfrac{1}{2} N(w), \\
   p(v^{\vee}) = s(v) \, [\mathrm{rep}(v)]^{\vee}, &
     p(\widehat{v}) = 2 s(v) \, \widehat{[\mathrm{rep}(v)]} \text{ if } r(v) = 1, \text{ otherwise } 0, \\
   h(v^{\vee}) = \displaystyle\sum_{r(v) \leq g < n(v)} \widehat{T^g v}, & h(\widehat{v}) = 0
   \end{array}
   ```

   for good $`v`$. For bad $`v`$ let $`p = 0`$ and $`h(v^{\vee}) = -\tfrac{1}{2} N(v)`$, and on the $`\tau_i`$ let
   $`i = p = 1`$ and $`h = 0`$. Then $`p i = 1`$, $`D_0 h + h D_0 = 1 - i p`$, and $`D_0 i`$, $`p D_0`$, $`h i`$,
   $`p h`$ and $`h h`$ are 0. The second one, case by case:
   - On a checked word the sum $`D_0 h`$ telescopes: to $`T^{n} v - T^{r} v = v - s(v) \, \mathrm{rep}(v)`$ for good
     $`v`$, and to $`-\tfrac{1}{2}(T^{n} v - v) = v`$ for bad $`v`$.
   - On a hatted good word with $`r(v) \geq 2`$, $`r(T v) = r(v) - 1`$, so
     $`h((T v)^{\vee}) - h(v^{\vee}) = \widehat{T^{n} v} = \widehat{v}`$.
   - If $`r(v) = 1`$, then $`r(T v) = n(v)`$, so $`h((T v)^{\vee}) = 0`$ and $`h(v^{\vee}) = N(v) - \widehat{v}`$. The
     difference is $`\widehat{v} - N(v)`$, and $`N(v) = s(v) N(\mathrm{rep}(v)) = i p (\widehat{v})`$.
   - On a hatted bad word, $`-\tfrac{1}{2}(N(T v) - N(v)) = -\tfrac{1}{2}(\widehat{T^{n} v} - \widehat{v}) = \widehat{v}`$.
2. *Perturbation.* Now add $`D_1`$. Since $`h`$ ends in hatted words, $`D_1`$ keeps them and $`h`$ is 0 there,
   $`h D_1 h = 0`$. So the series of the homological perturbation lemma (Crainic, 2.4 with Remarks 2.3, and 3.2; his
   $`h`$ is $`-h`$ here) stops after one step. It says that the small complex with the differential

   ```math
   \partial = p D_1 i - p D_1 h D_1 i
   ```

   is homotopy equivalent to `HochschildComplex`, by the maps $`i - h D_1 i`$ and $`p - p D_1 h`$.
3. *The filtration.* All rotations of a word have the same weight, so $`i`$, $`p`$ and $`h`$ keep the weight, and
   $`D_1`$ lowers it. So the maps of step 2 and their homotopy send every $`F_W`$ to $`F_W`$, and the maps commute with
   the inclusions $`F_W \to F_{W'}`$. Hence every homology and persistence rank agrees. (Huebschmann's Lemma 2.3 is the
   perturbation lemma for filtered complexes; his $`h`$ is $`-h`$ here too.)
4. *The formulas.* Sorted by the letter that $`\partial`$ acts on, $`D_1`$ is

   ```math
   (*) \qquad D_1(\widehat{T^g v}) = - \sum_{v = A e B} \; \sum_{\lambda b \in \partial e} (-1)^{\vert A \vert} \, \lambda
     \sum_{g'} \widehat{T^{g'} y}, \qquad y = A b B, \quad 0 \leq g < \mathrm{length}(v),
   ```

   where $`g'`$ runs over the positions of $`y`$ whose letter comes from position $`g`$ of $`v`$, and an empty $`y`$
   gives nothing. To see this, compare with the differential at the start of this section, on
   $`T^g v = s \, (c u)`$ with $`c`$ the letter at position $`g`$:
   - If $`e = c`$ is the marked letter, then $`u = B A`$ and $`s = (-1)^{\vert A \vert (\vert e \vert + \vert B \vert)}`$.
     The differential has the terms $`-s \lambda \widehat{\mathrm{rot}(b u, i)}`$. In $`(*)`$, moving $`A`$ behind
     $`b B`$ gives the sign $`(-1)^{\vert A \vert (\vert e \vert - 1 + \vert B \vert)} = s (-1)^{\vert A \vert}`$, so
     the terms are the same.
   - If $`e`$ comes after $`c`$, $`v = A_1 c B_1 e B_2`$, the differential has the sign
     $`s (-1)^{\vert c \vert + 1 + \vert B_1 \vert}`$. In $`(*)`$ it is
     $`-(-1)^{\vert A_1 \vert + \vert c \vert + \vert B_1 \vert}`$ times $`s (-1)^{\vert A_1 \vert}`$, the same.
   - If $`e`$ comes before $`c`$, $`v = A_1 e A_2 c B_1`$, the differential has the sign
     $`s (-1)^{\vert c \vert + 1 + \vert B_1 \vert + \vert A_1 \vert}`$. In $`(*)`$ it is $`-(-1)^{\vert A_1 \vert}`$
     times $`s (-1)^{\vert c \vert + \vert B_1 \vert}`$, the same.

   *Formula (b).* On $`[w]^{\vee}`$ the term $`p D_1 i`$ is $`p((\partial w)^{\vee})`$: the cyclic differential and the
   constants. The other term is $`-p D_1 h((\partial w)^{\vee})`$. Put in $`h`$ and $`(*)`$. By the definition of
   $`p`$, $`p(\widehat{T^{g'} y})`$ is $`2 s(y) \widehat{[\mathrm{rep}(y)]}`$ if $`y`$ is good and
   $`g' + 1 \equiv r(y)`$ mod $`n(y)`$, and 0 otherwise. The two minus signs and the factor 2 give $`x = 2`$ for good
   $`v`$, and the $`-\tfrac{1}{2}`$ in $`h`$ makes it $`x = -1`$ for bad $`v`$.

   *Formula (a).* Let $`M(v)`$ be the sum of $`\widehat{T^g v}`$ over all $`0 \leq g < \mathrm{length}(v)`$. It is
   $`m(v) N(v)`$ for good $`v`$ and 0 for bad $`v`$. Summing $`(*)`$ over $`g`$ gives $`D_1 M(v) = -M(\partial v)`$,
   where $`M`$ is extended linearly and is 0 on constants. Since $`h`$ is 0 on hatted words,
   $`\partial \widehat{[w]} = \tfrac{1}{2} p D_1 N(w)`$. So
   $`m(w) \, \partial \widehat{[w]} = \tfrac{1}{2} p D_1 M(w) = -\tfrac{1}{2} p M(\partial w)`$, and
   $`\tfrac{1}{2} p M(v) = m(v) s(v) \widehat{[\mathrm{rep}(v)]}`$ for good $`v`$. This is (a) times $`m(w)`$. The
   division is exact because $`D_1 N(w)`$ has integer coefficients and $`p`$ has even ones on hatted words.

**Coefficients.** The small complex is defined over $`\mathbb{Z}`$, but the equivalence uses $`\tfrac{1}{2}`$. So it
gives the ranks over $`\mathbb{Q}`$ and modulo every odd prime, and not modulo 2. In the Laurent model of section 11.7 a
rotation can shorten a word, so `handle_model='laurent'` refuses `basis='classes'`.

**What the option changes.** `h`, `h_stable` and `h_ranks` are the same. `word_counts` counts the cells, and
`conventions['complex']` names the complex. The matrices are smaller, so more of them are below `certify_below` and
`certified` can be true in more degrees, with fewer degrees in the warning about it.

**Times** (December 2026, with `simplify=True` and the default `certify_below`; the cells are those of weight at most
`max_weight` + `window` in degrees -1 to one above the highest degree computed):

| Link, `max_weight`, `window`, degrees | `basis` | Cells | Time | Memory |
|---|---|---|---|---|
| Hopf link, 28, 2, 0 to 6 | `'words'` | 336,358 | 58 s | 270 MB |
| | `'classes'` | 19,622 | 7.5 s | 80 MB |
| Trefoil, 10, 2, 0 to 3 | `'words'` | 1,941,341 | 36 s | 1.1 GB |
| | `'classes'` | 181,491 | 7 s | 130 MB |
| Hopf link, 32, 2, 0 to 8 | `'classes'` | 86,822 | 48 s | 100 MB |

In the last row all nine ranks are 2 and stable.

### 11.7 The Laurent handle model

*This section and the next are for readers who compute symplectic homology of links with 1-handles. Nothing else in
the document depends on them.*

**Why.** The handle tower of section 11.6 is exact but slow: classes that need the higher levels $`c^p`$ only appear
at large weights. (On the $`T^*T^2`$ plat, no contractible-loop class in $`SH^0`$ shows up below weight 13.)
`handle_model='laurent'` (`surgery/laurent.py`) replaces each 2-strand handle by one invertible letter.

**The running example.** The $`T^*T^2`$ plat, drawn from Etgü and Lekili's Figure 9, is `t_star_t2()` in
`tests/test_surgery_laurent.py`. It has 8 strands, two 1-handles with 2 strands each (`num_strands_per_handle=[2, 2]`),
31 front crossings and Gompf rotation number 0. Attaching a 2-handle along it gives $`T^*T^2`$.

**The mathematics.** Etgü and Lekili (arXiv:1703.04515, Lemma 10) show that the internal DGA of an $`n`$-strand handle
is quasi-isomorphic to an $`A_\infty`$ category $`K_n`$. For $`n = 2`$ this is formal: two arrows $`x_1, x_2`$ with
$`x_2 x_1 = e_1`$ and $`x_1 x_2 = e_2`$, for any Maslov potentials. So, as in their section 3.2, $`c^0_{12}`$ and
$`c^1_{21}`$ (in their numbering from 1; the code's `C0_0_1_h` and `C1_1_0_h`) can be replaced by a letter $`u_h`$
and its inverse, and the other internal generators dropped. The DGA map is

```math
c^0_{12} \mapsto u_h, \qquad c^1_{21} \mapsto (-1)^{\vert u_h \vert} u_h^{-1}, \qquad c^p_{ij} \mapsto 0 \text{ otherwise},
```

where $`u_h`$ keeps the degree of $`c^0_{12}`$ (in any degree, not only 0). The tests check that it commutes with
$`\partial`$.

The result is the free product $`B = k[F] * T(V)`$ of the group algebra of the free group on the letters and the free
algebra on the chords, with $`\partial u_h = 0`$. A letter is a loop when its two strands belong to one component,
and an arrow between two components otherwise.

**The Hochschild complex.** `LaurentHochschildComplex` has the same three kinds of basis elements as `HochschildComplex`
(section 11.6), with words kept reduced (no $`u u^{-1}`$). A free group algebra also has a two-term bimodule
resolution, so the only change is that a marked handle letter stands for $`du_h`$, and marking an inverse letter
expands as $`\mathrm{mark}(u^{-1}) = -u^{-1}\, du\, u^{-1}`$.

**Weights.** Handle letters weigh 1, and `LaurentDGA.least_weights` gives each chord the least weight with
$`w(c) \geq 1 + w(\text{word})`$ for every word of $`\partial c`$, plus $`2 w(u)`$ for each inverse letter $`u^{-1}`$ in the
word. The extra $`2 w(u)`$ is needed because marking $`u^{-1}`$ adds two letters; without it the weight truncations
$`F_W`$ are not subcomplexes. Any weights that make $`\partial`$ decrease give the same colimit: every element has
finite weight, so the $`F_W`$ exhaust the complex, and homology commutes with this union. So $`HH`$ does not depend on
the weights, although the ranks at a finite cap do.

**Cancelling against units.** `cancel_units` extends the cancellation of section 11.4. Suppose a chord $`a`$ has

```math
\partial a = \lambda\, p\, b\, q + v,
```

where $`\lambda = \pm 1`$, $`b`$ is a chord and $`p, q`$ are words in the handle letters (not the filtration
variables of section 10). Then $`a`$ is cancelled with $`b`$ after the invertible change of variables
$`b' = \lambda p b q + v`$. On the $`T^*T^2`$ plat this takes 35 chords down to one chord whose differential is the
commutator of the two letters. It gives ranks 1, 2, 1 in every loop class at weight 10 to 14, as
$`H_*(\mathcal{L}T^2)`$ predicts.

**Handles with 3 or more strands.** $`K_n`$ is not formal for $`n \geq 3`$ (Etgü and Lekili, after their Definition
9). Bäcke (arXiv:2303.12178) computes its minimal model. He works with the Chekanov–Eliashberg algebra of $`n`$
one-point stops on the boundary of a disk, which he calls the internal algebra of Ekholm and Ng (his section 1) and
identifies with the algebra of Etgü and Lekili's Theorem 12 (his Remark 5.25). His Theorem 1.2, written out for this
case in his Proposition 5.17 and its proof, gives the model: one arrow $`\alpha_i`$ from each point to the next around
the circle, all products of two arrows zero, and one higher product
$`\mu_n(\alpha_{i+n-1} \otimes \cdots \otimes \alpha_i) = e_i`$. For $`n = 2`$ the same rule is $`\mu_2`$ and gives the
two inverse arrows above. He notes that this case also follows from Etgü and Lekili's Corollary 11 (his section 1.1),
but he does not use the name $`K_n`$. For those handles the model keeps Etgü and Lekili's
finite generators $`c^0, c^1`$ as ordinary generators (their Theorem 12). So one diagram can mix letters with 3+
strand handles, and the cancellation and weights act on both.

**Handles with 1 strand** are refused; use `'truncation'` or `'etgu-lekili'` for them.

**Loop classes.** $`HH`$ splits by free homotopy class of loops in $`X`$, and the differential preserves the class.
`loop_classes` gives the class in $`\mathbb{Z}^{\text{handles}}`$ of every letter (its $`H_1`$ class, counting handle
crossings), and `compute_symplectic_homology(..., handle_model='laurent', loop_class=(m, n))` keeps one class.

### 11.8 Splitting by conjugacy class

For $`T^*\Sigma_g`$ with $`g \geq 2`$, each $`H_1`$ class contains infinitely many free homotopy classes of loops, so the
ranks in one $`H_1`$ class never settle. `conjugacy_class` refines `loop_class` to one conjugacy class of
$`\pi_1(X)`$.

**Labels.** $`\pi_1`$ of the 1-handlebody is free on one generator per handle, the handle letter $`u_h`$ of section 11.7
(written `u0`, `u1`, ... in the code and below). `loop_words` walks each component, recording the word of handles
crossed so far; write $`\varphi(s)`$ for that word at the strand $`s`$. It labels a chord or handle generator by
$`\varphi(\text{upper strand})\, \varphi(\text{lower strand})^{-1}`$. A closed word of generators then traces a loop whose
class is the product of its labels, up to conjugacy, and the word of each whole component is a relator killed by its
2-handle, so labels live in $`\pi_1(X) = F / \langle\langle R_1, \ldots, R_m \rangle\rangle`$.

**Deciding conjugacy.** `surgery/groups.py` handles three kinds of presentation and refuses the rest:

- `FreeGroup` (no relators): conjugacy classes are cyclic words, keyed by the least rotation of the cyclic reduction.
- `FreeAbelianGroup` (the relators are all the commutators $`[g_i, g_j]`$): the key is the exponent-sum vector. This is
  $`T^*T^2`$.
- `SmallCancellationGroup` (the symmetrized relators satisfy $`C'(1/6)`$, as surface groups of genus $`\geq 2`$ do):
  Dehn's algorithm solves the word problem: a nontrivial word equal to 1 contains more than half of a relator
  (Lyndon–Schupp, Theorem V.4.4). For conjugacy, take two words with no more than half a relator, even cyclically. If
  they are conjugate, a reduced annular diagram joins them (Theorem V.5.4). An edge between two regions of it is
  labeled by a *piece*, a common subword of two relators, or of one relator in two places. There are three cases:
  - *The boundaries touch.* Then cyclic permutations of the words are equal in the group, and no conjugator is needed.
  - *Some region has an edge on both boundaries.* Then every region does (Theorem V.5.5), so the diagram is one layer
    thick, and an edge between two neighbours conjugates cyclic permutations of the words by a piece.
  - *No region has an edge on both.* Then every region has exactly four edges inside, and every inner vertex has degree
    3 (Theorem V.5.3, as quoted by Logan, Theorem 6.4). So the diagram is two layers thick, with one ring of regions
    along each boundary. The curve between the rings is a third word. It is conjugate to the first word across one ring
    and, by a piece, to the second word across the other.

  `is_conjugate` first tries the empty word and every piece as the conjugator. Then it builds every ring of regions that
  fits along one of the words and tries the pieces again from the curve on its other side. Two layers need three
  relators that meet around a vertex, and a relator with at least half its length in four pieces, so most groups skip
  that step. In the usual presentation of a surface group an inner vertex has degree at least $`4g`$, so
  $`T^*\Sigma_g`$ never needs it. The tests compare the answers with a brute-force search over short conjugators and
  with random diagrams of two layers.

  *Example.* With generators $`a, b, c, d`$ and the relators $`c^{-1} d c b^{-1} c b d^{-1} c^{-1}`$ and
  $`a^{-1} d a b^{-1} d^{-1} d^{-1} b d`$, the words $`c^{-1} d c b^{-1}`$ and $`a^{-1} d a b^{-1}`$ are conjugate by
  $`c d d`$, and by no piece. The curve between the rings is $`d b^{-1}`$.

**Pruning.** A homomorphism onto a group of permutations (`FiniteQuotient`, found by a random search) prunes the word
search: a partial word whose image cannot reach the target conjugacy class within the remaining weight is dropped.
Any quotient gives the same answer; a larger nonabelian one prunes more.

- Each kind of basis word has its own search: the checked words, and for each marked letter the hatted words that
  start with it.
- So the degree, loop-class and quotient tests all see the whole word, marker included, with that word's own weight
  budget.
- The exact conjugacy test runs on each closed word as it is found.

The search still visits every reduced word that passes these tests. On $`T^*\Sigma_2`$ the degree-2 basis of the
contractible class grows by a factor of about 7 for every 2 units of weight (74 elements at cap 13, 522 at 15, 3,698
at 17), and the search time with it, so time, not memory, limits the cap there.

**Results.** `surface_plat(g)` in `tests/test_surgery_laurent.py` builds $`T^*\Sigma_g`$ as $`g`$ stacked copies of
the $`T^*T^2`$ knot joined by Legendrian connected sum, through $`2g`$ handles, as in Etgü and Lekili §4.1. After
`cancel_units` it has one chord, whose differential is a genus-$`g`$ surface relator (their Lemma 18). For $`g = 2`$:

| Class | Degree 0 | Degree 1 | Degree 2 |
|---|---|---|---|
| contractible | 1 | $`2g = 4`$ | not reached by the search (see below) |
| class of `u0` | 1 | 1 | |
| class of `u0 u1` | 1 | 1 | |

All of these are stable by cap 6. This matches $`H_*(\mathcal{L}\Sigma_2)`$ in those degrees: the contractible
component is homotopy equivalent to $`\Sigma_2`$ and every other component to a circle.

The degree-2 class of the contractible loops lies above the caps that the full search reaches: that degree has no
cycle at all up to weight 17 (3,698 basis elements). It is found directly instead, as the next paragraphs explain: an
explicit cycle of weight 22, so the class is born at weight 18 to 22.

**The one-relator prediction.** For these DGAs the answer is also known from group theory, and `surgery/one_relator.py`
computes it.

- *Shape.* `one_relator_shape` recognizes a cancelled DGA $`B = k[F] * k\langle x \rangle`$ with one component,
  handle letters in degree 0, $`\vert x \vert = 1`$ and $`\partial x = \lambda (A - B)`$ for words $`A, B`$ in the
  handle letters. (Note that $`B`$ names both the algebra and one of these words; section 13 lists such
  collisions.) It takes $`R = AB^{-1}`$, cyclically reduced.
- *Theorem.* When $`R`$ is not a proper power, Lyndon's identity theorem makes the presentation complex of
  $`G = F/\langle\langle R \rangle\rangle`$ aspherical, so $`B \to k[G]`$ ($`x \mapsto 0`$) is a quasi-isomorphism
  and

```math
HH_j(B)_\gamma = HH_j(k[G])_\gamma = H_j(C_G(\gamma); k),
```

the group homology of the centralizer of $`\gamma`$. What this gives:

| Class | Ranks in degrees 0, 1, 2 |
|---|---|
| contractible, any one-relator $`R`$ | $`1, n - e, 1 - e`$ (the homology of the presentation complex), with $`n`$ handles and $`e = 1`$ when some exponent sum of $`R`$ is nonzero |
| any class, $`G`$ free abelian ($`T^*T^2`$) | $`1, 2, 1`$ (every centralizer is $`\mathbb{Z}^2`$) |
| nontrivial class, $`R`$ is $`C'(1/6)`$ ($`T^*\Sigma_g`$, $`g \geq 2`$) | $`1, 1`$ (the group is torsion-free and hyperbolic, so the centralizer is infinite cyclic) |

**In the code.** `compute_symplectic_homology` with `handle_model='laurent'` puts this prediction in the result's
`predicted` field and a `predicted` column of `table()`, for a conjugacy class (or a loop class when $`G`$ is
abelian), and warns where the computed rank differs.

- The complex sorts words by their labels in $`\pi_1(X)`$. So the prediction is made only when
  $`u_h \mapsto \mathrm{label}(u_h)`$ is an automorphism of the free group (checked by Stallings folding) that sends
  $`R`$ to a conjugate of $`\pi_1(X)`$'s relator.
- The ranks are over $`\mathbb{Q}`$.
- For $`T^*\Sigma_2`$ the prediction is $`1, 4, 1`$ for the contractible class, so the degree-2 class exists.

The prediction comes from theorems, not from the Hochschild complex, so it checks the computation rather than
replacing it.

**The degree-2 class as an explicit cycle.** For the one-relator shape, `marked_chord_sum` (the sum of the
coefficients of the elements marked at $`x`$) vanishes on every boundary, in every class and at every weight.

- Why: an element marked at $`x`$ only appears in $`\partial(\widehat{x u})`$, through $`\partial u`$, which replaces
  one $`x`$ of $`u`$ by $`A - B`$ and so gives such elements in pairs with opposite coefficients.
- So a cycle on which `marked_chord_sum` is nonzero is not a boundary in any $`F_W`$.

`contractible_class_cycle` looks for such a cycle among the elements built from the cyclic word $`x B^{-1} x A^{-1}`$
and its variants with one $`x`$ replaced by $`A`$ or $`B`$ (rotations, checked or marked at their first letter),
solving $`\partial z = 0`$ exactly on their span.

- On $`T^*T^2`$ it gives a 4-term cycle of weight 10, where the full computation also finds the class.
- On $`T^*\Sigma_2`$ it gives an 8-term cycle of weight 22,

```math
z = -\widehat{x\, B^{-1}} + (x B^{-1} x A^{-1} \text{ and two rotations of it})^{\vee} + \text{four elements marked at handle letters},
```

which confirms the predicted class in the complex itself, in a second, far smaller computation.

## 12. Code architecture

### 12.1 The modules

All paths are under `src/legendrian_links/`.

| Module | What it holds |
|---|---|
| `grid_diagrams.py` | `GridDiagram`: grid diagrams, reading X and O lists, $`tb`$ and linking numbers of a grid, and `to_plat`, the conversion to a plat; `plat_to_grid`, the conversion back (section 2.6). |
| `grid_moves.py` | Grids up to translation, exchange moves, stabilizations and how to undo them, and exchange classes (section 2.7). |
| `grid_equivalence.py` | Links between grids, `reduce_grid`, `compare_legendrian_knots`, which compares two Legendrian knots given by grids or plats, and `check_certificate` (section 2.7). |
| `knot_diagrams.py` | The grid of a knot given by a grid or a plat (`knot_grid`), and what is read off it: `alexander_polynomial` and `planar_diagram_code` (section 2.8). |
| `angle_structures.py` | `angle_structure`, which decides by exact linear programming whether an ideal triangulation has an angle structure (section 2.8). |
| `symmetry_test.py` | `trivial_symmetry_test`, which can prove that the orientation-preserving symmetry group of a knot is trivial, and the conditions on the Alexander polynomial that it uses (section 2.8). |
| `cobordisms.py` | `cobordism_test`, which looks for a published reason why there is no exact Lagrangian cobordism of Maslov number 0 from one Legendrian knot up to another, with its five tests (section 7.4). |
| `transverse.py` | `Braid`, the braid of the transverse pushoff of a knot given by a grid or a plat (`transverse_pushoff`), Ng's augmentation numbers, `same_braid`, `braid_conjugacy`, `find_braid_moves`, `check_braid_moves`, `compare_closed_3_braids`, `compare_transverse_knots` and `decide_stabilization` (section 2.9). |
| `transverse_links.py` | The same for links: `transverse_link_pushoff`, the augmentation numbers with one $`\lambda`$ and one $`\mu`$ for each component, and `compare_transverse_links`, which goes through the orders of the components (section 2.10). |
| `move_steps.py` | The moves behind an answer of the comparisons of Legendrian and transverse knots, one step at a time: `describe_steps`, `save_steps`, which writes them as an HTML page, and `steps_page`, which returns the page as a string, with the template `data/move_steps.html`. `describe_stabilization`, `save_stabilization` and `stabilization_page` do the same for a transverse stabilization (section 2.11). |
| `pages.py` | What the pages of `move_steps.py`, `ruling_pages.py` and `linearized_pages.py` have in common: `filled_template` puts the title, the data and the parts of `data/plat_drawing.js` that the template needs, the script that draws strands, crossings and fronts, into a template, `polynomial_text` writes a polynomial, and `write_page` writes the file. |
| `plat_diagram.py` | `PlatDiagram`: builds the resolved diagram, labels components, computes tb, rot, linking numbers, Maslov potentials, capping paths, the disk graph and the disks. It inherits the LCH and PDA methods from two mixins. |
| `front.py` | Data classes for the diagram: `LineSegment`, `Chord`, `CappingPath`, and `PlatSegment` (one column, which lists its possible disk segments). |
| `disks.py` | `DiskCorner`, `DiskSegment`, `DiskSegmentGraph` (the graph and the path search) and `Disk`. |
| `generators.py` | Generators of the DGAs: `LCHGenerator` (a chord), `HandleGenerator` (a $`c^p_{ij;l}`$), `RSFTGenerator` (a word). Each has a grading and a non-commuting sympy symbol. |
| `lch.py` | `LCHMixin`: generators, gradings, 1-handle generators and their differentials, $`t`$ variables, disk signs and words, and `_set_lch_dga`, which takes the differential from the disks or from the sweep of section 5.7. |
| `rsft.py` | `RSFTMixin`: admissible words, their gradings, and `_set_rsft_dga`. Also the older `'legacy'` method (`DiskExtension`, chosen with `rsft_method='legacy'`), which extends each disk by words at its negative corners instead of inscribing it into $`PD(w)`$, kept for comparison. |
| `pda.py` | The planar diagram algebra on plain tuples: `inscribe`, `order_output_words`, `differential`, `to_algebra`. It only needs each chord's `top` and `bottom` components, so it does not depend on the rest of the package. |
| `algebra/linear.py` | `Differential` (one generator's differential, with `linearize` and `bilinearize`), `Matrix` (row reduction mod $`p`$), `LinearMap`. |
| `algebra/complexes.py` | `DGBase` (gradings, differentials, filtration levels), `SparseGradedLayout` (Poincaré polynomials from sparse integer differentials), `SparseFilteredLayout` (spectral sequence pages and their representatives), `ChainComplex` (homology from the ranks of `Matrix` differentials), `SpectralSequence`. |
| `algebra/dga.py` | `DGA`: augmentations, (bi)linearized homology (slots and factors, section 7.2), `check_d_squared`, the Baues–Lemaire cylinder (section 14), pickling. |
| `algebra/aug_table.py` | `AugTable`: a list of augmentations as an integer array, for a DGA that takes them from a source other than the solver (section 6.8). |
| `algebra/bilinearized.py` | The bilinearized homology of all pairs of augmentations over $`\mathbb{Z}/p`$, in blocks of pairs (section 7.2). `DGA.set_all_bilin` uses it. |
| `algebra/bitsliced.py` | Counts of linearized homology over $`\mathbb{Z}/2`$ (`DGA.linearized_poincare_counts`), 64 augmentations at a time, from the solver's compressed solutions or from a table. |
| `algebra/cancelling.py` | `cancel_pairs`, which cancels pairs of generators of a complex over $`\mathbb{F}_p`$ one at a time, with the arrows that each step changes, the generators that are left and their cycles (section 7.2). |
| `algebra/homotopy.py` | Homotopy of augmentations: the linear system and its solution $`K`$, homotopy classes and their numbers (section 6.5) and the homotopy cardinality (section 6.7). |
| `algebra/integral.py` | (Bi)linearized homology over $`\mathbb{Z}`$ of a knot, with its torsion: invariant factors, `AbelianGroup`, `integral_homology`, and `integral_augmentations`, the search for integer augmentations with bounded values (section 7.5). |
| `algebra/braid_conjugacy.py` | The normal form of a braid in the band generators, cycling and decycling, the ultra summit set, and the search for a braid that conjugates two braids (section 2.9). |
| `algebra/braid_moves.py` | The destabilization and the swap as conjugations and positive stabilizations, the search for a chain of them between two braids, and the search for a chain to a transverse stabilization (section 2.9). |
| `algebra/three_braids.py` | The Xu symbol of a braid on 3 strands, the condition for a non-degenerate flype, and all flype forms of a braid from Table II of Birman and Menasco (section 2.9). |
| `algebra/transverse_homology.py` | The relations of the degree 0 transverse homology of a braid over $`\mathbb{F}_p`$, and the count of their common zeros (section 2.9). |
| `algebra/transverse_link_homology.py` | The components of the closure of a braid, the relations of the degree 0 transverse homology of a link, and the search for a good rotation of the word (section 2.10). |
| `algebra/aug_category.py` | The augmentation category of a knot or link in $`\mathbb{R}^3`$: $`\mathrm{Hom}_+`$ with $`m_1`$, $`m_2`$ and the higher $`m_k`$, $`H^0`$ endomorphism algebras, $`|\mathrm{Aut}\,\varepsilon|`$, isomorphism of augmentations and the sizes of the classes, and the dimensions and products of $`H^*\mathrm{Hom}_+`$ with their profiles (section 6.6). |
| `aug_invariants.py` | `distinguishing_value`, which compares two knots by their augmentation categories, and the loop over all augmentations of a link at every choice of units (section 6.6). |
| `algebra/l_infinity.py` | Ng's operations $`\ell_k`$ on the commutative Chekanov–Eliashberg algebra of a pointed link given by combinatorial data (`PointedLinkData`, `LInfinityAlgebra`): the bracket, $`\delta`$, $`B`$, $`h_k`$, $`\ell_k`$ and the master equation (section 5.5). It does not depend on the rest of the package. |
| `algebra/l_infinity_h0.py` | $`H_0`$ of the commutative Chekanov–Eliashberg algebra over $`\mathbb{Q}`$ with Ng's Poisson bracket, for the diagrams to which the method applies (`DegreeZeroHomology`, `H0Refused`), and maps between two results (`check_map`) (section 5.6). It uses sympy for Groebner bases. |
| `l_infinity_plat.py` | The pointed link data of a plat in $`\mathbb{R}^3`$, with the signed words of its disks (section 5.5). |
| `polynomials.py` | The search for zeros of polynomial systems over $`\mathbb{Z}/p`$ in a sparse polynomial ring (section 6.3), and helpers for sympy polynomials. |
| `surgery/` | Contact homology and symplectic homology after surgery (section 11): `quiver_dga.py`, `weights.py`, `cyclic_words.py`, `cyclic_complex.py`, `hochschild.py`, `rotation_complex.py` (the smaller complex of section 11.6), `cancel.py` (cancelling pairs and acyclicity certificates), `necklace.py`, `sparse_rank.py`, `connes.py`, `laurent.py` (the Laurent handle model, section 11.7), `groups.py` (conjugacy in $`\pi_1(X)`$, section 11.8), `one_relator.py` (the one-relator prediction, section 11.8), and `assemble.py`, which has `compute_surgery_ch`, `compute_symplectic_homology`, `growth_profile` and `fit_growth`. |
| `rulings.py` | $`\rho`$-graded normal rulings and ruling polynomials of plats, with or without 1-handles, Henry–Rutherford's normalized augmentation number and the number of augmentations over all units for plats in $`\mathbb{R}^3`$ and the list of their rulings, `normal_rulings` (section 6.4), and `nrss_check` and `nrss_check_link` (section 6.7). |
| `ruling_pages.py` | `save_rulings`, which writes the normal rulings of a plat in $`\mathbb{R}^3`$ as an HTML page with the template `data/rulings.html`, and `check_rulings`, which checks them before (section 6.4). |
| `linearized_pages.py` | `save_linearized_homology`, which writes the linearized homology of a plat in $`\mathbb{R}^3`$ over $`\mathbb{F}_p`$ as an HTML page with the template `data/linearized.html`, and `check_page`, which checks it before (section 7.2). |
| `differential_sweep.py` | The sweep of a front that gives the words of the LCH differential of a plat in $`\mathbb{R}^3`$ without its disks (`differential_words`), on plain integers (section 5.7). |
| `aug_choice.py` | What the rulings of a front say about the augmentations of its LCH DGA before any search: that there are none, or whether `aug_method='auto'` takes the sweep or the solver (section 6.8). |
| `aug_sweep.py` | The sweep of a front that counts and lists the augmentations of a plat in $`\mathbb{R}^3`$ over $`\mathbb{F}_p`$ (`plat_count`, `plat_augmentations`), and `SweepSource`, which gives the list to a DGA (section 6.8). |
| `atlas.py` | The two-component links of Chongchitmate and Ng's atlas as plats, and helpers for comparing their linearized homology (section 2.6). |
| `utils.py` | Logging, a decorator that logs when the main steps start and end, the checks of the Maslov shifts and of the $`t_j`$ given for the components of a link, the sign $`(-1)^n`$, and `SweepLimitError`, the error of the two sweeps of the front. |
| `web/app.py` | The Flask web app: its pages (results, search, export, compare, moves between two knots and their steps, similar results, plat editor) and how each finds a result, saved or computed. Its templates, CSS and JavaScript are in `web/static/`. |
| `web/arguments.py` | Checks the URL arguments (or the form) and turns them into a `LinkRequest`, with its label and the key it is saved under. |
| `web/compute.py` | Builds the `PlatDiagram` of a request and renders the diagram and the tables, with the disk outlines for clickable disks, and the summary of the invariants that saved results, compare and export use. |
| `web/moves.py` | The search for moves between two knots: its orientations, rounds and answers, the key it is saved under, and the Python code for a larger search (section 2.7). |
| `web/names.py` | The names of links that the web app has, and finding them by the ways people write a name. |
| `web/jobs.py` | Runs computations in background threads, each in a separate process with a time limit and a memory limit. In a browser, which has neither threads nor processes, it runs them directly. |
| `web/store.py` | The saved results, in an SQLite file, and in a table of their own the answers about two knots. Both tables share one size limit. |
| `web/export.py` | The JSON, CSV and LaTeX exports and the Python code box. |
| `data/links.json` | Named plats (such as `m3_1`, `4_1`, `polyfillable`, `m10_132_nv`), used by the web app, the scripts and the tests. |
| `data/atlas_*.json` | The atlas links: their grids, the plats made from them, and their LCH profiles. |

`cli.py` holds the command-line tools installed with the package: `legendrian-surgery` (bounds on surgery contact
homology, and symplectic homology with `--sh`) and `legendrian-atlas-scan` (which computed the atlas profiles).
Outside the package, `browser/` holds the version of the web app that runs in the visitor's browser (see
[The browser version](web_limits.md#the-browser-version)), `scripts/pickled_run.py` runs long augmentation computations in resumable steps, and `tests/`
has the test suite, described in section 12.5. The figures of this document are drawn by
`docs/figures/make_figures.py`, which reads the diagrams and disks from `PlatDiagram`, so they match the code.

### 12.2 The life of a PlatDiagram

`PlatDiagram.__init__` runs these steps in order. Each one only uses what the steps before it made.
(`PlatDiagram.from_grid` first converts the grid to `n_strands` and `front_crossings`, then calls `__init__`.)

1. `copy_front_crossings`, if `n_copy > 1` (section 2.5).
2. `_set_line_segments`: the resolved diagram, column by column (section 2.3).
3. `_label_line_segments`: components, orientations and base points (section 2.4).
4. `_set_chords`, `_set_knots`, `_set_linking_matrix`: chords and the classical invariants.
5. `assign_local_maslov_potentials`: potentials and parity (section 3).
6. If `lazy_disks=True`, stop here. This is enough to draw the diagram, for any number of crossings, and for what needs
   no disks: the rulings of section 6.4, the sweep of section 6.8 and, for a link in $`\mathbb{R}^3`$, `set_lch`
   (section 5.7).
7. `set_disks` (formerly `set_disks_and_gradings`): composable pairs of chords, the columns (`PlatSegment`s), the
   disk segment graph and the disks (section 4).
8. `set_lch()` if `lazy_lch=False`, and `set_rsft()` if `lazy_rsft=False`. By default both are lazy, and you call
   them yourself.

`set_lch(coeff_mod=...)` sets the grading modulus, the $`t`$ variables, the generators (including 1-handle generators)
and then builds `pd.lch_dga`. `set_rsft()` builds the words, their gradings, the differential in the tensor algebra
(`pd.rsft_terms`), its image in the chosen algebra (`pd.rsft_algebra_terms`), and then `pd.rsft_dga`. Both pass
`lazy_augs` and `lazy_bilin` on to the `DGA`. `set_lch(aug_method='sweep')` finds the augmentations by the sweep of
section 6.8, and `'auto'` chooses between the solver and the sweep.

The flags `lazy_disks`, `lazy_lch`, `lazy_rsft`, `lazy_augs` and `lazy_bilin` exist because each step can be much
more expensive than the one before. Drawing is cheap. Disks are fine for diagrams with dozens of crossings. On larger
plats in $`\mathbb{R}^3`$, such as $`n`$-copies, `lazy_disks=True` with a later `set_lch()` gives the LCH DGA without them.
Augmentations can take hours, or be impossible, and bilinearized homology needs a computation for every pair of
augmentations.

### 12.3 Mixins

`PlatDiagram` inherits from `LCHMixin` (in `lch.py`) and `RSFTMixin` (in `rsft.py`). The mixins are not meant to be
used alone. They hold the methods that turn the diagram into each DGA, and they use the diagram's attributes
(`chords`, `knots`, `disks`, ...) directly. This keeps `plat_diagram.py` about the diagram, and puts each theory in
its own file.

### 12.4 One DGA class for both theories

LCH and the PDA produce the same kind of object, an `algebra.DGA`. A `DGA` holds

- `gradings`: a dict from generator (a non-commuting sympy symbol) to degree, with `grading_mod` saying whether
  degrees are in $`\mathbb{Z}`$ (`0`) or in $`\mathbb{Z}/m`$;
- `differentials`: a dict from generator to `Differential`;
- `filtration_levels` (for the PDA, the word length);
- `coeff_mod`, with `0` meaning $`\mathbb{Z}`$;
- `coefficient_subs` and `coefficient_gradings`, for coefficient variables such as the $`t_j`$, and
  `specialized_differentials`, the differentials after substituting `coefficient_subs`;
- `commutative`, set for the commutative and cyclic algebras of the PDA, so that `check_d_squared` compares terms up to
  the order of their factors.

Everything from section 6 on is a method of `DGA`: augmentations, linearized and bilinearized homology, spectral
sequences, `check_d_squared` and the cylinder. (The exception is the rulings of section 6.4, which work on the front
alone, and the sweep of section 6.8, which finds augmentations from the front. A DGA can take its list through the
argument `aug_source`.) So it works the same for both theories, and for any DGA you build by hand, as in the trefoil walkthrough's
section 13, "The same computation over Z/3".

`dga.pickle(...)` saves only the data of a DGA, so a saved DGA can be loaded after the code changes
(`ll.DGA.from_pickle`). A table of augmentations is saved as it is. Its source is not, so `set_augmentations` on a loaded
DGA runs the solver.

Generators are sympy symbols because sympy handles the non-commutative products and the substitutions that
augmentations need. Sympy is also the slowest part of the code. That is why the newer parts work with plain data
instead: `pda.py` computes the PDA differential on tuples of chords and only builds sympy expressions at the end,
and the surgery subpackage never uses sympy after `QuiverDGA.from_plat_diagram`.

### 12.5 Tests

The tests (`python -m pytest`) check the code against several kinds of known answers.

| What is checked | Against | Test files |
|---|---|---|
| Hand computations | computations by hand, including 1-handle cases | `test_hand_computations.py`, `test_one_handles.py` |
| Grid input | tables that do not come from the converter: the $`tb`$ numbers of Chongchitmate and Ng's link atlas and the Jones polynomials of the Knot Atlas; the atlas knots and the web arguments; the $`tb`$ and rotation numbers of Petkova and Schwartz's atlas (on a sample, or on the whole file when `PETKOVA_LAYER1_CSV` points to it) | `test_atlas_links.py`, `test_grid_input.py`, `test_petkova_atlas.py` |
| Plats to grids (section 2.6) | grids converted by hand; the front of the grid against the front of the plat as graphs, on random plats and on the links of the menu; tb, rot and linking numbers; wrong conversions, which must raise | `test_plat_to_grid.py` |
| Comparing knots by grid moves (section 2.7) | exchange moves written straight from Dynnikov and Shastin's Definition 4.2; tb and rot under every move; swaps, stabilizations and an exchange class by hand; sizes of exchange classes; the statements printed in their section 7; the figure eight knot and Chekanov's $`m(5_2)`$ pair; `distinguishing_value`; changed certificates | `test_grid_equivalence.py` |
| Comparing knots given by plats (section 2.7) | undone stabilizations against a search of all smaller grids; sizes of reduced grids; plats changed by Legendrian Reidemeister moves, which are never `'different'`; all the printed statements again from plats, with `find_steps`; a pair for which the claim about the symmetry group is false; limits; changed certificates | `test_grid_moves.py`, `test_plat_comparison.py`, `test_find_steps.py` |
| The Alexander polynomial and the planar diagram code (section 2.8) | a trefoil by hand; the polynomials of the Knot Atlas and Dynnikov and Shastin's formula (1); the Alexander matrix read off plat fronts and off the code; grid moves, the reverse and the mirror image; the writhe and the number of regions of the code | `test_knot_diagrams.py` |
| Angle structures (section 2.8) | the figure eight knot, $`9_{42}`$ and a trefoil; every vertex of the solution set, on random equations | `test_angle_structures.py` |
| The test for a trivial symmetry group (section 2.8) | the knots of Dynnikov and Shastin's Propositions 6.1 and 6.2, as grids and as plats; two-bridge knots and torus knots, which are never `'trivial'`; polynomials made to allow a period or a free period, and an example in print; the fast exclusion against the exact condition | `test_symmetry_test.py` |
| Transverse knots (section 2.9) | Ng's Example 2.3 at all values of $`U`$ and $`V`$; the numbers, words and grids of Ng's table; the braid of Ng and Thurston's Figures 1 and 5; a count over all values of the $`a_{ij}`$ with matrices of numbers, from the definitions; Ng's Lemma 2.8; every split of a word; conjugations, stabilizations, transverse mirrors and grid moves; `'same'` with its conjugating braid or its chain of moves; $`sl = tb - rot`$ on the grids of the other tests and on `data/links.json`; limits and refusals | `test_transverse.py` |
| Equal and conjugate braids (section 2.9) | the canonical factors, the meet and the pair of 4-braids printed by Birman, Ko and Lee, and their relations; normal forms against the action of the braid group on the free group; the ultra summit set against its definition; conjugate braids against the super summit sets in the classical generators; the braids of Ng's table; conjugating braids checked in both ways; limits and refusals | `test_braid_conjugacy.py` |
| Braid moves (section 2.9) | the steps of the swap by normal forms and by the free group; chains with one wrong step; a chain by hand between 3 and 2 strands; braids and grids of the same row of Ng's table, and the two braids of a row, which never get a chain; closed 3-braids with a flype against Birman and Menasco's Theorem 3; random braids and what random steps make of them; augmentation numbers, which never differ along a chain; limits and refusals | `test_braid_moves.py` |
| Transverse stabilizations (section 2.9) | the unknots of Ng's Example 2.3; braids and grids of Ng's table, with its numbers; stabilizations whose words do not show it; every chain replayed by an action on matrices, without the normal forms; the relation $`-1 - \mu`$ on random stabilizations; a count over all values of the $`a_{ij}`$ for a `'no'`; conjugations, stabilizations and transverse mirrors, which never turn `'yes'` into `'no'`; both orientations of plats; limits and refusals | `test_transverse.py`, `test_braid_moves.py` |
| Closed 3-braids (section 2.9) | the symbols, Table II, Lemma 1 and Table III of Birman and Menasco; symbols against the search for a conjugation; all flype forms with small entries; the classes of all words with at most 8 letters; chains of braid moves, Alexander polynomials and augmentation numbers of the pairs that a flype joins; braids on 1 and 2 strands; a knot that is not invertible; contradictions, which are errors; limits and refusals | `test_three_braids.py`, `test_transverse.py` |
| Transverse links (section 2.10) | the matrices printed in EENS, pp. 20 and 21, and $`\phi_B(A) = \Phi^L_B A\, \Phi^R_B`$; a count over all values of the $`a_{ij}`$ with matrices of numbers, from the definitions; the equations of augmentation varieties of links printed by Aganagic, Ekholm, Ng and Vafa; the numbers of section 2.9 for knots; conjugations, rotations, stabilizations and grid moves, with the components followed; every choice of the leading strands; exchanges of the components of torus links; the comparison against all numbers in all orders; the order of the components that a conjugating braid or a chain of braid moves gives, against all numbers; $`sl = tb - rot`$ and the linking numbers on links of the atlas; limits and refusals | `test_transverse_links.py` |
| The moves behind an answer (section 2.11) | each step carried out again from the numbers of its move; the sentences for moves with known numbers; the edges, tb and rot of the grids and the words and components of the braids after every move; the grids of Dynnikov and Shastin's section 7 and of Ng's table; links on which a shorter way sends the components elsewhere; steps and certificates with one wrong number; the places of the crossings of a plat in its grid, and the letters of each column of a grid, by hand and found a second way on random grids; the names of the edges before the first move; numbers, letters and smaller grids that are wrong; the data read back from the page, and its script in Node (skipped without Node); for a transverse stabilization its last step, answers of other knots and wrong certificates | `test_move_steps.py` |
| Published examples and tables | the differentials in Etnyre and Ng's survey; Sivek's two diagrams of $`m(10_{132})`$; the linearized polynomials of the trefoil and of $`m(8_{21})`$ from Melvin and Shrestha's *The nonuniqueness of Chekanov polynomials* (where one knot has two different polynomials); the linearized polynomials in Chongchitmate and Ng's atlas; Ekholm and Ng's half twist differentials; Avdek's examples | `test_published_examples.py`, `test_lch_invariants.py`, `test_one_handles.py`, `test_rsft.py` |
| Augmentation counts | a brute force search over all assignments | `test_lch_invariants.py`, `test_handle_augmentations.py` |
| The differential from a sweep of the front (section 5.7) | the unknot, the Hopf link, the trefoil and two more plats by hand; the DGA from the disks, over $`\mathbb{Z}`$ and mod 2 and 3, and the order of the terms, on `data/links.json`, random links and $`n`$-copies; $`\partial^2 = 0`$ on the words of a 3-copy; the numbers of terms and the limit | `test_differential_sweep.py` |
| The sweep and its table in the DGA (section 6.8) | the trefoil and the Hopf link by hand; Henry and Rutherford's formula; the augmentations of the solver, and everything numbered by them; partial disks summed one by one | `test_aug_sweep.py`, `test_aug_method.py`, `test_aug_table.py` |
| The number of augmentations from rulings, and the choice made with it (sections 6.4 and 6.8) | the trefoil by hand; the sweep without its use of rulings, at all units, on 60 plats; the solver alone; shifts that change the count; limits, with and without 1-handles; the state of the DGA after a skipped search | `test_aug_choice.py` |
| Counts of linearized homology over $`\mathbb{Z}/2`$ | one augmentation at a time, from the solver's list and from a table | `test_bitsliced.py`, `test_aug_method.py` |
| Ruling polynomials (section 6.4) | hand counts; a brute force search over every choice of switches; the polynomials in Chongchitmate and Ng's atlas; Etnyre, Ng and Vértesi's count for twist knots; invariance under front Reidemeister I moves and under reflecting the front left to right; the number of augmentations the DGA code finds, as Henry and Rutherford predict. With 1-handles: a direct search from Leverson's definition, her Example 2.5, invariance under Gompf moves 4-6, and whether augmentations exist | `test_rulings.py` |
| The list of the rulings (section 6.4) | the trefoil, the figure eight knot and the Hopf link by hand, with the eyes at every crossing; all sets of crossings that the definition allows, on random plats, in the same order; the plat turned around; the limits | `test_rulings.py` |
| The page of the rulings (section 6.4) | rulings with a forbidden switch, a wrong eye or an open end, and lists with a ruling left out, there twice or in a wrong place, which are refused; the limit just large enough for the list; the data read back from the page, and its script in Node (skipped without Node), which compares the edges of the shaded eyes with the drawn strands | `test_ruling_pages.py` |
| Homotopy of augmentations and homotopy cardinality (sections 6.5 and 6.7) | a brute force search over all maps $`K`$; NRSS's examples; for links, NRSS's formulas on small links and on the two-component atlas links; the sizes and numbers of classes against the classes listed one by one | `test_homotopy.py`, `test_nrss_links.py` |
| The augmentation category (section 6.6) | a literal construction of the 2- to 5-copies of NRSSZ's Proposition 4.14 (`tests/aug_category_reference.py`); the $`A_\infty`$ relations; NRSSZ's sections 4.4.2 and 4.4.3; $`m(9_{45})`$; the Hopf link and the two-component unlink by hand; isomorphisms by listing elements; the unit and associativity of the products in every degree | `test_aug_category.py` |
| Telling knots apart by the augmentation category (section 6.6) | tables of dimensions and products of Legendrian mirrors; Chekanov's $`m(5_2)`$ pair; a knot against itself, with the other orientation and after cyclic permutations of a grid | `test_aug_invariants.py` |
| Obstructions to Lagrangian cobordisms (section 7.4) | Pan's examples, Proposition 5.7 and the proof of Theorem 5.19; each condition alone, on polynomials, on numbers of classes and on tables of dimensions; the inequality of the ruling polynomials with fractions; the number of augmentations against their list; Legendrian isotopies and opened crossings of positive braids (Casals and Ng), where a cobordism exists and no reason may be found; the last two tests again from the bilinearized homology; limits and refusals | `test_cobordisms.py` |
| Cancelling pairs of generators (section 7.2) | an example over $`\mathbb{F}_5`$ by hand; random complexes with a known homology; the chain map of every step; the order; refusals | `test_cancelling.py` |
| The page of the linearized homology (section 7.2) | the trefoil, $`m(5_2)`$ and $`m(8_{21})`$ (Melvin and Shrestha; Etnyre and Ng, Examples 4.3 and 4.6), and an example over $`\mathbb{F}_5`$ by hand; wrong steps, cycles, polynomials and lists, which are refused; on random plats: the first complex by substitution in sympy, the dimensions by counting all vectors, another order of cancelling, and for knots the front turned around and the symmetry of the dimensions; the data read back from the page, and its script in Node (skipped without Node) | `test_linearized_pages.py` |
| Homology over $`\mathbb{Z}`$ and its torsion (section 7.5) | Lipshitz and Ng's $`m(8_{21})`$ and their family; Bourgeois and Connolly's trefoil; their theorems and the ranks over $`\mathbb{F}_2`$, $`\mathbb{F}_3`$ and $`\mathbb{F}_5`$ on samples of augmentations; invariant factors against gcds of minors and against sympy; the search against a plain loop over all values; the check of an augmentation against the solver over $`\mathbb{F}_p`$; refusals | `test_integral.py` |
| Ng's $`L_\infty`$ operations (section 5.5) | Ng's Hopf link and $`(2, 2n)`$ torus links; the master equation on random plats and on `data/links.json`; $`\ell_1`$ against the LCH differential over $`\mathbb{Z}`$; the part of $`\ell_2`$ without disks against Ng's count of arcs (Proposition 3.8); symmetry, the Leibniz rule and the relations for up to 4 inputs, on algebraic data with $`\ell_3 \neq 0`$; moving base points | `test_l_infinity.py`, `test_l_infinity_plats.py` |
| $`H_0`$ with its Poisson bracket (section 5.6) | the ring, lifts and brackets of plats of the unknot, the trefoil, the Hopf link and others; isomorphisms between plats of one link; refusals and bad data; the change of letters on algebraic data and on atlas links; on random plats: the Jacobi identity, the brackets with the relations, the classes of boundaries, of products and of $`\ell_2`$, and two orders of removing the pairs; which atlas links and links of `data/links.json` work | `test_l_infinity_h0.py` |
| Structural identities | $`\partial^2 = 0`$ on every link that builds quickly; gradings of differentials; Euler characteristics; the agreement of the PDA grading formula with the grading from capping paths | `test_dga.py`, `test_surgery_dga.py`, `test_one_handles.py`, `test_lch_invariants.py`, `test_rsft.py` |
| Invariance | different diagrams of the same link | `test_lch_invariants.py`, `test_handle_augmentations.py`, `test_homotopy.py`, `test_aug_category.py`, `test_rulings.py`, `test_surgery_homology.py` |
| The surgery subpackage, piece by piece | the necklace counts and the Connes complex; cancellation and certificates; the Hochschild complex against the normalized bar complex, the unknot, the stabilized unknot and 1-handles; the smaller complex of section 11.6 against its definition and against the Hochschild complex, on random plats with and without 1-handles, and on Etgü and Lekili's ranks of the $`A_2`$ Milnor fiber; the Laurent handle model; conjugacy classes; the one-relator prediction against the computed ranks | `test_surgery_*.py`, `test_surgery_cancel.py`, `test_surgery_hochschild.py`, `test_surgery_rotation_complex.py`, `test_surgery_laurent.py`, `test_groups.py`, `test_one_relator.py` |
| Augmentations and linearized homology with 1-handles | | `test_handle_augmentations.py` |
| LCH of a sample of Petkova and Schwartz's atlas | the run over all 2,696 of its diagrams | `test_petkova_lch.py` |
| The command-line tools and the web app | expected behavior; `test_web_features.py` also checks that the disks drawn for each LCH generator add up to its differential over $`\mathbb{Z}`$, and that the Python code box runs | `test_cli.py`, `test_web.py`, `test_web_app.py`, `test_web_features.py` |
| The drawing on the result page: lines, orientation arrows, base points, circles around chords, outlines of disks and boxes of 1-handles | the plat asked for, and $`tb`$, the rotation numbers, the linking matrix and the terms of the differential, all read from the picture | `test_web_drawing.py` |
| The web app's search for moves between two knots (section 2.7) | the pairs of Dynnikov and Shastin's Propositions 7.1 and 7.4, which must never be `'same'`; the front turned around, and rotation numbers of opposite signs; Jones and ruling polynomials, which agree whenever the answer is `'same'`, on random diagrams of one knot and of two knots with the same tb and $`|\mathrm{rot}|`$; the page of steps against `save_steps`; certificates that are refused, limits, Stop and saved answers | `test_moves_pages.py`, `test_browser.py` |
| The scripts of the web pages: the plat editor, the marks in the drawing, a page that waits for a search, and the page around the browser version | expected behavior, in Node on a small stand-in for a browser (skipped without Node) | `test_page_scripts.py` |
| The bilinearized homology of one pair | the older `ChainComplex` path | `test_dga.py` |
| The bilinearized homology of all pairs at once (section 7.2) | one pair at a time, also where $`\partial^2 \ne 0`$; the ranks of random matrices; small DGAs by hand; the 256 pairs of $`m(8_{21})`$ in Bourgeois and Galant's Example 3.4 | `test_bilinearized.py` |
| This document | its own examples (see the top) | `test_docs.py` |

**Running them.**

- Tests that take more than a few seconds are marked `slow` and left out of the default run. `python -m pytest -m slow`
  runs them, and `-m ""` runs everything. A change to `src/legendrian_links/data/` needs the slow tests too, since
  some of them list every example.
- `-n auto` runs the tests in parallel, with `pytest-xdist` from the `dev` extra. A few slow tests take much longer than
  the rest, so add `--dist worksteal` for them: an idle worker then takes over tests that wait behind a long one. On
  GitHub the fast tests take 2 to 3 minutes and the slow ones about 8 minutes.
- On GitHub, every push and pull request runs `ruff check .`, `mypy` and the default tests. The slow tests run on
  pull requests, every Monday and on demand. A new push cancels the older runs of the same branch or pull request, but
  never a run on `master`, a scheduled run or a manual one.
- Most functions have type hints, and `mypy` (configured in `pyproject.toml`) checks them, so a change that breaks a
  type fails the check like a failing test.

### 12.6 Logging

Every module logs through `utils.get_logger`. At the default level (INFO) the main steps log when they start and
end, and summaries such as the number of disks and augmentations. Set `LEGENDRIAN_LINKS_LOG_LEVEL=DEBUG` for every
disk, every node of the augmentation search and, with `spec_poly`, every pair of augmentations, which is useful for
finding where a long computation spends its time.

## 13. Conventions in one place

| Topic | Convention |
|---|---|
| Strand heights | Strand 0 is at the top; $`y`$ grows downwards. In the code $`y`$ is this height, not the coordinate $`y = dz/dx`$ (section 2.3). A cusp between strands $`i`$ and $`i + 1`$ is at height $`i + 0.5`$. |
| Front crossings | Entry $`k`$ means strands $`k`$ and $`k + 1`$ cross. |
| Copies | `n_copy` builds the front n-copy, with no Morse function (section 2.5). The augmentation category uses NRSSZ's Morse-perturbed $`m`$-copy, written as matrices and never built (section 6.6). |
| Columns | `x = 0` holds the left cusps; then one column per front crossing, per 1-handle half twist crossing, and per right cusp; the last column holds the right ends. |
| Chord names | A chord is named `{x}` by its column. `top_line_segment` is the upper end of the Reeb chord, which goes down across the crossing in the drawing. |
| Chord sign | $`+1`$ if the two strands point the same way (both left to right or both right to left), $`-1`$ otherwise. |
| Maslov potential | Even on strands oriented left to right, odd on strands oriented right to left. |
| Grading of a chord | `μ(top_line_segment) - μ(bottom_line_segment)`. |
| Base points | One per component, on its topmost segment in column 0, at the right end (`x = 1`). Only disks that start at a left cusp, or at a 1-handle on the left, pass one. |
| $`t_j`$ | Counted when a disk's counterclockwise boundary passes the base point: `+1` with the orientation, `-1` against it. $`\vert t_j \vert = -2\,\mathrm{rot}_j`$. |
| Disk words | Negative corners in counterclockwise order, starting after the positive corner. |
| Disk signs (over $`\mathbb{Z}`$) | Product of orientation signs of the corners, as in Etnyre and Ng. |
| Signs of $`h`$ ($`L_\infty`$ operations) | Ng's (arXiv:2311.14614v2, Definition 2.15), not those of the row above. The LCH differential, made commutative, becomes $`\ell_1`$ after $`q_j \mapsto -q_j`$ for every chord of even degree (section 5.5). |
| Numbering in the $`L_\infty`$ modules | From 1, as in the paper: $`q_k`$ and $`p_k`$ belong to `pd.chords[k - 1]`, and $`t_i`$ to component $`i - 1`$, so it is $`t_{i-1}`$ of the LCH DGA. |
| Augmentations | Over $`\mathbb{Z}/p`$, with every $`t_j = -1`$ unless `t_values` says otherwise. `None` in a compressed augmentation means "any value". |
| Bilinearized differential | $`\varepsilon_1`$ on factors to the left of the kept factor, $`\varepsilon_2`$ on factors to the right. |
| Poincaré polynomials | $`\sum_k \dim H_k \, q^k`$. |
| Spectral sequence polynomials | Coefficient of $`r^k p^f q^d`$ is $`\dim E_{k+1}`$ in filtration $`f`$ and degree $`d`$, where $`E_{k+1}`$ is the homology of $`d_k`$, which lowers the filtration by $`k`$. |
| PDA words | Written $`\{x_1, \dots, x_l\}`$; composable means $`\mathrm{top}(x_i) = \mathrm{bottom}(x_{i+1})`$; coefficients in $`\mathbb{Z}/2`$. |
| Surgery quiver DGA | A word $`c_1 c_2`$ is composable when $`\mathrm{bottom}(c_1) = \mathrm{top}(c_2)`$, the opposite order to `Chord.is_composable_with`. |
| Symplectic homology degrees | $`LH^{\mathrm{Ho}}_j = SH^{2 - j}(X)`$; the unit is in $`j = 2`$. |
| Grids as X and O | Entry $`i`$ is the row of the X (or O) in column $`i`$, numbered from 1, rows from the bottom (Chongchitmate and Ng, gridlink). |
| Grids as corners | Lists of `(column, row)` in order around each component, numbered from 0, rows from the top. |
| Grid to front | Rotate $`45^\circ`$ counterclockwise: northwest corners are left cusps, southeast corners right cusps, the vertical segment is in front. Petkova and Schwartz grids: reverse X and O and use `one_based=False`. |

**Words for programmers.** The topological words this document uses most, in code terms.

| Word | In the code |
|---|---|
| strand | one of the `n_strands` horizontal lines of the plat, numbered from 0 at the top |
| line segment | the part of a strand in one column, a `LineSegment` from `(x, y_left)` to `(x + 1, y_right)` (section 2.3) |
| column | the strip from `x` to `x + 1`; each crossing has its own (section 2.3) |
| component | one closed curve of the link; `knot_label` of a line segment |
| chord (Reeb chord) | a crossing of the resolved diagram, a `Chord`, named `{x}` by its column |
| pure / mixed chord | both ends on one component / on two different components |
| generator | a letter of a DGA: a chord, a 1-handle generator `Cp_i_j_l`, or (for the PDA) a word |
| degree, grading | the integer attached to a generator (section 3.2); "grading" is the function, "degree" its value |
| disk | a rigid holomorphic disk, found as a path in the disk segment graph (section 4) |
| disk segment | the part of a disk in one column, a `DiskSegment` (section 4.2) |
| word | a product of generators; for the PDA, an admissible cyclic word of chords (section 9.2) |
| block | a group of components that the PDA treats as one (section 9.2) |
| augmentation | a solution of the polynomial equations of section 6.1, a dict from degree 0 generators to values mod $`p`$ |
| level | a filtration level (PDA word length, section 9.2), or a handle level $`p`$ of $`c^p_{ij;l}`$ (section 8) |
| weight | an action weight of a generator or word (section 11.2) |
| cap | the largest weight kept, `max_weight` (section 11.2) |

**Symbols with more than one meaning.** Some letters are used for several things. The meaning is always local to a
section, but readers jumping between sections should watch for these.

| Symbol | Meanings |
|---|---|
| $`y`$ | the coordinate $`dz/dx`$ of $`\mathbb{R}^3`$; the height of a strand in the code; the vertical coordinate of the resolved diagram (section 2.3); the generators $`y^{ij}`$ and the morphism $`y^+`$ of the augmentation category (section 6.6); a saddle in the heart example (section 10.2) |
| $`x`$ | a column; a degree 0 variable $`x_i`$ (section 6.1); the generators $`x^{ij}`$ and the morphism $`x^+`$ of the augmentation category (section 6.6); a maximum in the heart example; the chord letter of the one-relator shape (section 11.8) |
| $`X`$, $`Y`$ | the matrices of the generators $`x^{ij}`$ and $`y^{ij}`$ (section 6.6); the 4-manifold $`X`$ and the 3-manifold $`Y = \partial X`$ after surgery (section 11); the X of a grid (section 2.6) |
| $`m`$ | the modulus of a $`\mathbb{Z}/m`$ grading and the number of degree 0 variables (section 6.1); the $`m`$-copy and the operations $`m_k`$ of the augmentation category (section 6.6); the constants $`m \leq M`$ (section 11.5) |
| $`k`$ | a degree; the index of a chord $`a_k`$ and the number of inputs of $`m_k`$ (section 6.6); the number of 1-handles in $`\#^k (S^1 \times S^2)`$ |
| superscripts | a copy index in $`a_k^{ij}`$ and $`t^1, \dots, t^m`$ (section 6.6), not a power; the handle level $`p`$ of $`c^p_{ij;l}`$ (section 8) |
| $`t`$, $`\tau`$ | $`t_j`$ is the base point variable of component $`j`$ (section 5.3); `('t', i)`, written $`\tau_i`$, is the empty loop of the Hochschild complex (section 11.6) |
| $`p`$ | a prime (`coeff_mod=p`); the handle level of $`c^p_{ij;l}`$ (section 8); the filtration variable of spectral sequence polynomials (section 10.2); a word in handle letters (section 11.7) |
| $`q`$ | the degree variable of Poincaré polynomials; the size of a finite field $`\mathbb{F}_q`$ (sections 6.4 and 6.7); a word in handle letters (section 11.7); the name of a `QuiverDGA` in the examples of section 11.3 |
| $`r`$ | the page variable (section 10.2); a growth profile $`r(W)`$ (section 11.5); $`2r`$ in a grading mod $`2r`$ (section 8) |
| $`\mathrm{rot}`$ | the rotation number; the rotation $`\mathrm{rot}(w, i)`$ of a word (section 11.6) |
| $`R`$ | Henry and Rutherford's ruling polynomial; the rank count $`R(a, b)`$ (section 10.3); the ring of idempotents (section 11.6); a relator (section 11.8) |
| $`B`$ | the ball $`B^4`$; the boundaries $`B^k_f`$ (section 10.3); the algebra $`B = k[F] * T(V)`$ and a word $`B`$ (sections 11.7 and 11.8) |
| $`c`$ | a chord; the number of components (section 6.4); $`c_k = \dim CH_k(B^4)`$ (section 11.1); the internal generators $`c^p_{ij;l}`$ (section 8) |
| $`w`$ | a PDA word (section 9); an action weight $`w(c)`$ (section 11.2); a maximum in the heart example; a Hochschild word (section 11.6) |
| top, bottom | the upper and lower ends of a chord (section 2.3), and the components there (sections 9 and 11); composability uses them in opposite orders in the PDA (section 9.2) and in the quiver DGA (section 11.3) |

## 14. Known limitations and open questions

- **The PDA in the tensor algebra.** With the current ordering of output words, $`\partial^2 \neq 0`$ in the tensor
  algebra on some links. Whether another ordering fixes this, and so which algebra the code should use, is open
  (section 9.5). The commutative algebra is the default for now.
- **PDA coefficients.** The PDA is computed mod 2 only. Integer coefficients need orientation signs for disks with
  several positive corners, which need theoretical work. Ng's Legendrian RSFT is not implemented. The PDA with
  1-handles is refused (`NotImplementedError`): Avdek's planar diagram algebra (arXiv:2205.13031) is defined for
  contactizations $`\mathbb{R} \times W`$, which $`\#^k(S^1 \times S^2)`$ is not, and Ekholm and Ng
  (arXiv:1307.8436) treat 1-handles only for LCH. Partitions coarser than the finest grade the chords between two
  components of one block with the components' own Maslov potentials. That is one choice of Avdek's connecting paths
  and framing data (his section 2.4.1); other choices shift those degrees, and the code offers no way to make them
  (the finest partition does not depend on this choice).
- **$`L_\infty`$ operations.** `algebra/l_infinity.py` and `l_infinity_plat.py` compute Ng's $`\ell_k`$ on the
  commutative algebra of a pointed link in $`\mathbb{R}^3`$, over $`\mathbb{Q}`$ (section 5.5). They do not cover
  1-handles, the noncommutative and cyclic versions, or more than one base point on a component of a plat. What is
  proven: symmetry, the Leibniz rule and the relations over a field of characteristic other than 2, and invariance under
  Legendrian isotopy of the structure up through $`\ell_2`$ over a field of characteristic 0.
- **The Poisson bracket on homology.** `algebra/l_infinity_h0.py` computes it in degree 0 only (section 5.6). It refuses
  links with some $`|t_i| \neq 0`$ (for a plat, a component with rotation number other than 0) and diagrams where chords
  of negative degree are left after removing pairs, which is common. A refusal does not show anything about the link, and
  another diagram of it can work. A pair is only removed when the coefficient of $`q_b`$ in $`\ell_1(q_a)`$ is a rational
  number times a monomial in the $`t_i^{\pm 1}`$. `check_map` checks given maps and does not search for isomorphisms.
- **Augmentations of links.** By default only augmentations with every $`t_j = -1`$ are found. `t_values='all'`
  tries every choice of units, one DGA each, so bilinearized homology only pairs augmentations with the same $`t`$
  values (section 6.2).
- **1-handles.** Augmentations and (bi)linearized homology work with 1-handles in the $`\mathbb{Z}`$ graded
  truncated model, but `compute_surgery_ch` refuses 1-handles. The LCH DGA truncates the internal generators by
  degree, which does not work when the grading is mod 2 or mod $`2r`$. Etgü and Lekili's finite model, which
  symplectic homology already uses as an option, is a possible fix.
- **Surgery.** Action weights are combinatorial, not true actions, and stability is evidence, not proof. The
  connecting map $`\delta`$ is not computed, so the result is a pair of bounds. Growth fits come from a few caps and
  are estimates. A DGA after cancellation is quasi-isomorphic to the original but is not meant for augmentations.
- **Symplectic homology.** The Hochschild differential corrects two misprints in Bourgeois, Ekholm and Eliashberg's
  (4-4) and (4-5), which as printed give $`\partial^2 \neq 0`$ (section 11.6); the signs used are checked by
  $`\partial^2 = 0`$ and against the bar complex. The Hopf link's ranks match Etgü and Lekili's (section 11.6) in
  degrees 0 to 6; degrees 7 and 8 reach
  the predicted 2 at cap 30 but are not yet stable there. A rank that is stable at 0 can still hide a class born above
  the cap: the degree-2 class of $`T^*\Sigma_2`$ is a stable 0 from cap 9 to cap 17 and is born at weight 18 to 22
  (section 11.8).
- **Rulings.** For links, comparing ruling polynomials with the default augmentation counts needs every choice of
  $`t_j`$, not only $`t_j = -1`$ (section 6.4).
- **Grids.** Plats made from grids are usually larger than plats drawn by hand, which makes the disk and augmentation
  searches slower.
- **Comparing knots by grid moves.** `compare_legendrian_knots` takes knots, not links, and no diagrams with
  1-handles. Apart from a difference of tb or rot, `'different'` rests on the caller's word that the symmetry group of
  the knot is trivial (section 2.8 is about how to find out). The search can miss links: it uses at most
  `max_stabilizations` stabilizations of the larger grid,
  all of one type and at the X of the first column, and stops at `max_grids`. With `find_steps` it can miss helper grids,
  and it keeps their size, so knots whose grids have different sizes do not meet in it. The grid made from a plat need
  not become the smallest one of its knot. So `'undecided'` shows nothing about the knots (section 2.7).
- **The search for moves in the web app.** `/moves` has the limits of `compare_legendrian_knots`, and fixed rounds with
  small limits. It can stay undecided for two diagrams of one knot, above all for larger diagrams. It never uses Theorem
  4.2, so it tells knots apart only by tb and $`|\mathrm{rot}|`$ (section 2.7).
- **The test for a trivial symmetry group.** `trivial_symmetry_test` takes knots, not links, and uses only the Alexander
  polynomial. It often stays `'undecided'`, mostly because the polynomial allows a period 2, and always for a polynomial
  that is a product of cyclotomic ones or has a degree above 54. It never shows that a group is not trivial. `'trivial'`
  rests on the caller's word that the knot is hyperbolic. `angle_structure` can prove this from a triangulation, which
  has to come from another program (section 2.8).
- **Transverse knots.** `compare_transverse_knots` answers `'same'`, `'different'` or `'undecided'`, and `'undecided'`
  shows nothing about the knots. If both shortened braids have at most 3 strands, it is `'undecided'` only at a step
  limit. With more strands `'same'` is found only if the shortened braids are conjugate or if the search finds a chain
  of braid moves between them. This search is not complete, and a failed search proves nothing: a chain can need braids
  with more strands than the search looks at, moves on words that it does not list, or more steps than `max_move_steps`.
  On 8 and more strands the search for a conjugation can reach its limit. The code can tell a transverse knot from its
  transverse mirror only if the shortened braids have at most 3 strands. For `'different'` with more strands it uses
  only $`sl`$ and the hat version of Ng's transverse homology in degree 0, over $`\mathbb{F}_p`$ for the $`p`$ in
  `primes`. The full differential graded algebra is not computed. The answers for closed 3-braids rest on the theorems
  and on Table II of Birman and Menasco, which the code does not prove. Numbers of braids with many strands or long
  words can need more than `max_steps`, and are then left out and listed. `Braid.shortened()` need not find the shortest
  word (section 2.9). Plats with 1-handles are refused.
- **Transverse stabilizations.** `decide_stabilization` answers `'yes'`, `'no'` or `'undecided'`, and `'undecided'`
  proves nothing about the knot. The search for a chain is not complete, for the same reasons as above. A `'no'` needs an
  augmentation number that is not 0 at a $`\mu \neq -1`$, and for the given primes all of them can be 0 for a knot that
  is not a stabilization. Only the hat version is used, and only over $`\mathbb{F}_p`$. Links are refused.
- **Transverse links.** `compare_transverse_links` has the same three answers, and `'undecided'` shows nothing about the
  links. `'same'` has the same limits as for knots with more than 3 strands. The classification of closed 3-braids is
  not used, also not for a link with one component, so for knots `compare_transverse_knots` can decide more. For
  `'different'` it also uses only the hat version in degree 0, leaves out and lists the numbers that need more than
  `max_steps`, and refuses plats with 1-handles. Its relations come from the whole word and not from two halves of it as
  those for knots, so they can be much larger. There are $`(p - 1)^{2r}`$ numbers for $`r`$ components (section 2.10).
- **The moves behind an answer.** `describe_steps` and `save_steps` show only answers that rest on moves, and raise
  `ValueError` for `'undecided'` and for a `'different'` by numbers or by knot types. The search for small moves between
  two words can end without a path, and then the page shows one large step. The moves need not be the fewest ones. The
  shortening of a braid is described in words and not shown as steps. For links, how a plat becomes a grid and a grid a
  braid is described in words too (section 2.11).
- **The list of the rulings.** `normal_rulings` and `save_rulings` take plats in $`\mathbb{R}^3`$, and raise `ValueError`
  with 1-handles. They list at most `max_rulings` rulings, by default 100, and always give the number of all. They do not
  give the returns of a ruling or its number of augmentations. A page has one $`\rho`$ (section 6.4).
- **The page of the linearized homology.** `save_linearized_homology` takes plats in $`\mathbb{R}^3`$ whose components all
  have rotation number 0, over a field $`\mathbb{F}_p`$, with $`\mathbb{Z}`$-graded augmentations at $`t_j = -1`$. It
  raises `ValueError` for 1-handles and for other rotation numbers. By default it takes at most 10,000 augmentations and
  shows 10 for each polynomial. It does not show the bilinearized homology of two different augmentations (section 7.2).
- **Obstructions to Lagrangian cobordisms.** `cobordism_test` only looks for reasons against a cobordism. When it finds
  none, that shows nothing: it does not mean that a cobordism exists. It takes knots in $`\mathbb{R}^3`$ with rotation
  number 0, not links and no diagrams with 1-handles, and speaks only about exact Lagrangian cobordisms that are
  connected and orientable and have Maslov number 0. The last two tests use only the fields $`\mathbb{F}_p`$ for the
  $`p`$ in `primes`, by default $`\mathbb{F}_2`$, and are skipped for knots with too many augmentations or classes. They
  compare numbers of classes and dimensions, and no products (section 7.4).
- **Homology over the integers.** `integral_homology` and `integral_augmentations` take the $`\mathbb{Z}`$-graded DGA of a
  knot in $`\mathbb{R}^3`$ with rotation number 0 at $`t = -1`$, not links and no diagrams with 1-handles. The search finds
  the augmentations with values up to a bound, and there can be infinitely many others. If it finds none, or none with
  torsion, that shows nothing about the others. Nothing decides whether two integer augmentations are homotopic
  (section 7.5).
- **Speed.** Augmentation counts can be astronomically large, and
  even compressed augmentations can expand a lot. Sympy is slow for large polynomials, and for polynomials in about
  300 variables its substitution code can hit Python's recursion limit ([Troubleshooting](troubleshooting.md#recursion-limits) explains the workaround).
- **Augmentation category.** `aug_category` is for knots and links with one base point on each component and no
  1-handles, after Propositions 4.14 and 4.26 of NRSSZ. `m_k` evaluates the higher operations on given vectors, and
  nothing else in the library uses them. `nrss_check` is for knots and `nrss_check_link` for links, both with rotation
  numbers 0 and $`\mathbb{Z}`$ gradings. Isomorphisms and $`|\mathrm{Aut}\,\varepsilon|`$ are found by listing at most
  $`2^{16}`$ elements, and refused above that. Unless `grading_mod` is 1 the list has at most $`p^l`$ elements for $`l`$
  components; with `grading_mod` 1 it can be all of $`H^0\,\mathrm{Hom}_+`$ (section 6.6). `isomorphism_class_size` and
  `homotopy_class_counts` need $`\mathbb{Z}`$ gradings. `distinguishing_value` is for knots. It compares the dimensions and
  the products on each $`\mathrm{End}(\varepsilon)`$, but not products of different augmentations or Massey products, and
  when it finds no difference that shows nothing about the knots.
- **The cylinder.** The Baues–Lemaire cylinder (`DGA.get_cylinder`) is a DGA with three copies $`x_L`$, $`x_R`$ and
  $`x_H`$ of each generator, built so that an augmentation of it is two augmentations of the original DGA (on the
  $`x_L`$ and on the $`x_R`$) together with a homotopy between them (on the $`x_H`$). It inserts no Koszul signs, so
  $`\partial^2 = 0`$ holds only mod 2, and it raises `NotImplementedError` unless `coeff_mod=2`.

## 15. References

**Legendrian contact homology and its computation**

- J. Etnyre and L. Ng, *Legendrian contact homology in R^3*, [arXiv:1811.10966](https://arxiv.org/abs/1811.10966).
  The main reference for LCH, signs, $`t`$ variables, augmentations and linearized homology.
- L. Ng, *An L-infinity structure for Legendrian contact homology*,
  [arXiv:2311.14614](https://arxiv.org/abs/2311.14614); numbers as in v2. The operations $`\ell_k`$ of section 5.5,
  their identities (Propositions 3.4 and 3.6), the Poisson bracket on homology of section 5.6 (Corollary 3.7) and their
  invariance (Propositions 5.3, 5.4 and 5.6).
- J. Etnyre, L. Ng and J. Sabloff, *Invariants of Legendrian knots and coherent orientations*,
  [arXiv:math/0101145](https://arxiv.org/abs/math/0101145). The homology of the commutative algebra over $`\mathbb{Q}`$
  does not change when a cancelling pair is added (Theorem 3.14 and its proof, section 5.6).
- Yu. Chekanov, *Differential algebras of Legendrian links*, Invent. Math. 150 (2002). Destabilization, used for
  cancelling generators (section 11.4).
- L. Ng, *Computable Legendrian invariants*, [arXiv:math/0011265](https://arxiv.org/abs/math/0011265). Simple fronts
  and the resolution from fronts to Lagrangian diagrams.
- F. Bourgeois and B. Chantraine, *Bilinearised Legendrian contact homology and the augmentation category*,
  [arXiv:1210.7367](https://arxiv.org/abs/1210.7367). Bilinearized homology and its invariance (Theorem 1.1,
  section 7.1).
- R. Lipshitz and L. Ng, *Torsion in linearized contact homology for Legendrian knots*,
  [arXiv:2308.13482](https://arxiv.org/abs/2308.13482); numbers as in v2. The torsion of $`m(8_{21})`$ and of a family of
  knots (Sections 2.2.1 and 2.3.1), and knots whose chords have degree at least 0 (Proposition 2.9; section 7.5).
- F. Bourgeois and S. Connolly, *On torsion in (bi)linearized Legendrian contact homology in dimension 3*,
  [arXiv:2510.22360](https://arxiv.org/abs/2510.22360); numbers as in v1. The form of the linearized homology over
  $`\mathbb{Z}`$ (Theorem 1.1), the duality of the torsion (Corollary 2.2) and Example 4.1 (section 7.5).
- D. Bar-Natan, *Fast Khovanov homology computations*, [arXiv:math/0606318](https://arxiv.org/abs/math/0606318); numbers
  as in v1. Cancelling a pair of generators by Gaussian elimination (Lemma 4.2, section 7.2).
- P. Melvin and S. Shrestha, *The nonuniqueness of Chekanov polynomials of Legendrian knots*, Geom. Topol. 9 (2005).
  The two linearized polynomials of $`m(8_{21})`$ in the tests (section 12.5).
- S. Sivek's `lch.sage`, the Sage program that the augmentation search was adapted from.
- S. Sivek, *A bordered Chekanov-Eliashberg algebra*, [arXiv:1004.4929](https://arxiv.org/abs/1004.4929); numbers as in
  v2. Cutting a front into pieces and gluing their DGAs, over $`\mathbb{Z}/2`$ (Theorem 2.14, section 5.7).

**1-handles**

- T. Ekholm and L. Ng, *Legendrian contact homology in the boundary of a subcritical Weinstein 4-manifold*,
  [arXiv:1307.8436](https://arxiv.org/abs/1307.8436). LCH in $`\#^k (S^1 \times S^2)`$, 1-handle generators and their
  differentials.
- R. Gompf, *Handlebody construction of Stein surfaces*, Ann. of Math. 148 (1998). Gompf standard form and rotation
  numbers with 1-handles (section 8).

**Augmentations, rulings and the augmentation category**

- D. Fuchs, *Chekanov–Eliashberg invariant of Legendrian knots: existence of augmentations*, J. Geom. Phys. 47
  (2003), and J. Sabloff, *Augmentations and rulings of Legendrian knots*, Int. Math. Res. Not. 2005,
  [arXiv:math/0409032](https://arxiv.org/abs/math/0409032). A front has a normal ruling exactly when its DGA has an
  augmentation (section 6.4). Sabloff's section 2.1 puts every front in plat position (section 2.2).
- C. Leverson, *Augmentations and rulings of Legendrian knots*, [arXiv:1403.4982](https://arxiv.org/abs/1403.4982).
  Even graded augmentations of knots send $`t`$ to `-1` (Theorems 1.1 and 3.1); odd graded ones need not
  (Theorem 1.2, section 6.2).
- C. Leverson, *Augmentations and rulings of Legendrian links in* $`\#^k(S^1 \times S^2)`$, Pacific J. Math. 288
  (2017), [arXiv:1510.06071](https://arxiv.org/abs/1510.06071). For links, only the product of the $`t_j`$ is fixed
  (Theorem 1.1, Example 2.10); rulings with 1-handles (section 6.4).
- M. Henry and D. Rutherford, *Ruling polynomials and augmentations over finite fields*,
  [arXiv:1308.4662](https://arxiv.org/abs/1308.4662). Augmentations of links. Ruling polynomials fix the number of
  augmentations over every finite field (Theorem 1.1, section 6.4).
- L. Ng and J. Sabloff, *The correspondence between augmentations and rulings for Legendrian knots*,
  [arXiv:math/0503168](https://arxiv.org/abs/math/0503168). The Euler characteristic $`\chi^*`$ in section 6.4.
- M. Lavrov and D. Rutherford, *On the $`S^1 \times S^2`$ HOMFLY-PT invariant and Legendrian links*, J. Knot Theory
  Ramifications 22 (2013), no. 8, 1350040, [arXiv:1206.5437](https://arxiv.org/abs/1206.5437). The 2-graded ruling
  polynomials of the links $`A_\lambda A_{-\mu}`$ in $`S^1 \times S^2`$ checked in `test_rulings.py` (section 6.4).
- J. Etnyre, L. Ng and V. Vértesi, *Legendrian and transverse twist knots*,
  [arXiv:1002.2400](https://arxiv.org/abs/1002.2400). The ruling counts of twist knots checked in `test_rulings.py`.
- L. Ng, D. Rutherford, V. Shende, S. Sivek and E. Zaslow (NRSSZ), *Augmentations are sheaves*, Geom. Topol. 24
  (2020), [arXiv:1502.04939](https://arxiv.org/abs/1502.04939); numbers as in v3. The front n-copy (sections 4.1
  and 4.2.1, and its equivalence with the Morse-perturbed copy for plats, Proposition 4.23; section 2.5), the exact
  triangle and duality of Theorem 1.2 (Proposition 5.4, Corollary 5.6 and section 5.2), DGA homotopy as isomorphism
  in $`\mathcal{A}ug_+`$ for a knot with one base point (Proposition 5.19; section 6.5, which leaves out
  `grading_mod` 1), and the matrix model of the copies used by the augmentation category (Propositions 4.14 and 4.26 and Lemma 5.16, section 6.6).
  The DGA of a piece of a front over $`\mathbb{Z}`$ and its rule for one crossing (Definition 6.6, Theorem 6.13, Section
  7.2.2 and the proof of Proposition 7.25; section 5.7).
- L. Ng, D. Rutherford, V. Shende and S. Sivek (NRSS), *The cardinality of the augmentation category of a Legendrian link*,
  Math. Res. Lett. 24 (2017), [arXiv:1511.06724](https://arxiv.org/abs/1511.06724); numbers as in v1. The homotopy
  cardinality of $`\mathcal{A}ug_+`$ (Theorem 1 and Corollary 2; section 6.7), isomorphisms by their coefficients on the
  $`y_j^+`$ (Proposition 7 and Corollary 8; section 6.6) and the size of an isomorphism class (Corollary 11; section 6.5).

**Lagrangian cobordisms** (section 7.4)

- Y. Pan, *The augmentation category map induced by exact Lagrangian cobordisms*,
  [arXiv:1606.05884v2](https://arxiv.org/abs/1606.05884v2); numbers as in v2. The definition of the
  cobordisms (Definition 2.1), what one does to $`H^*\mathrm{Hom}_+`$ and to the linearized homology (Theorem 5.5 and
  Corollary 5.6), the injective map on classes of augmentations (Theorem 5.15), the inequality of the ruling polynomials
  (Corollary 5.18), and the two examples (Proposition 5.7 and the proof of Theorem 5.19).
- B. Chantraine, *Lagrangian concordance of Legendrian knots*,
  [arXiv:math/0611848](https://arxiv.org/abs/math/0611848); numbers as in v3. The difference of the $`tb`$ numbers
  (Theorem 1.3).
- R. Fox and J. Milnor, *Singularities of 2-spheres in 4-space and cobordism of knots*, Osaka J. Math. 3 (1966),
  257–267. The Alexander polynomial of a slice knot (Theorem 2), and the slice knot that two cobordant knots give
  (Section 3).
- R. Casals and L. Ng, *Braid loops with infinite monodromy on the Legendrian contact DGA*,
  [arXiv:2101.02318](https://arxiv.org/abs/2101.02318). The cobordisms of a Legendrian isotopy and of an opened crossing
  (Section 2.1, Propositions 2.7 and 2.8), used in `test_cobordisms.py`.

**The planar diagram algebra (RSFT in the code)**

- R. Avdek, *Simplified SFT moduli spaces for Legendrian links*, [arXiv:2104.00505](https://arxiv.org/abs/2104.00505).
  Disks with one or two positive corners (Theorem 1.2, sections 2.2 and 5.5); in v4, the index formula of Theorem 6.6,
  Lemma 6.8 and Proposition 6.9 for left-right-simple diagrams, which include resolved plats (section 4.2).
- R. Avdek, *A filtered generalization of the Chekanov–Eliashberg algebra*,
  [arXiv:2205.13031](https://arxiv.org/abs/2205.13031). The planar diagram algebra, called RSFT in the code.
- L. Ng, *Rational symplectic field theory for Legendrian knots*, [arXiv:0806.4598](https://arxiv.org/abs/0806.4598).
  A different theory from the PDA.

**Surgery, contact homology and symplectic homology**

- F. Bourgeois, T. Ekholm and Y. Eliashberg, *Effect of Legendrian surgery*,
  [arXiv:0911.0026](https://arxiv.org/abs/0911.0026). Contact homology after surgery (Theorems 5.1 and 5.2), and
  symplectic homology as the complex $`LH^{\mathrm{Ho}}`$ of their section 4.4 (Theorem 5.6 and Corollary 5.7),
  whose formulas (4-4) and (4-5) have the misprints of section 11.6.
- T. Etgü and Y. Lekili, *Fukaya categories of plumbings and multiplicative preprojective algebras*,
  [arXiv:1703.04515](https://arxiv.org/abs/1703.04515). The finite model of a 1-handle (Theorem 12), used by
  `handle_model='etgu-lekili'`.
- T. Etgü and Y. Lekili, *Koszul duality patterns in Floer theory*, [arXiv:1502.07922](https://arxiv.org/abs/1502.07922).
  Symplectic homology of the $`A_n`$ Milnor fibers (Corollary 42), the check in section 11.6.
- M. Crainic, *On the perturbation lemma, and deformations*,
  [arXiv:math/0403266](https://arxiv.org/abs/math/0403266); numbers as in v1. The homological perturbation lemma (2.4,
  with Remarks 2.3, and 3.2 for special deformation retracts), used for the smaller complex of section 11.6.
- J. Huebschmann, *Homological perturbations, equivariant cohomology, and Koszul duality*,
  [arXiv:math/0401160](https://arxiv.org/abs/math/0401160); numbers as in v6. The same lemma for filtered complexes
  (Lemma 2.3; section 11.6).
- M. Bäcke, *Contact homology computations for singular Legendrian knots and the surgery formula in two dimensions*,
  [arXiv:2303.12178](https://arxiv.org/abs/2303.12178). The minimal model of the internal algebra of an $`n`$-strand
  handle, Etgü and Lekili's $`K_n`$ (Theorem 1.2 and Proposition 5.17; Remark 5.25 relates it to Etgü and Lekili;
  section 11.7).
- M. McLean, *The growth rate of symplectic homology and affine varieties*,
  [arXiv:1011.2542](https://arxiv.org/abs/1011.2542). The growth rate that `growth_profile` estimates.
- C. Chen and M. Kerber, *Persistent homology computation with a twist*, Proceedings of the 27th European Workshop
  on Computational Geometry (EuroCG 2011), 197–200. The "clearing" used in section 11.3.
- R. C. Lyndon and P. E. Schupp, *Combinatorial Group Theory*, Springer, 1977 (reprinted in Classics in Mathematics,
  2001), Theorem V.4.4 (Dehn's algorithm), Theorem V.5.4 (the conjugacy problem), and Theorems V.5.3 and V.5.5
  (annular diagrams with two layers and with one). Small cancellation and conjugacy (section 11.8).
- A. D. Logan, *Every group is the outer automorphism group of an HNN-extension of a fixed triangle group*,
  [arXiv:1709.06441](https://arxiv.org/abs/1709.06441); numbers as in v2. Theorem 6.4 quotes Lyndon and Schupp's
  Theorem V.5.3 (section 11.8).
- J. R. Stallings, *Topology of finite graphs*, Invent. Math. 71 (1983). Stallings folding (section 11.8).
- P. Seidel, *A biased view of symplectic cohomology*, Current Developments in Mathematics 2006,
  [arXiv:0704.2055](https://arxiv.org/abs/0704.2055). The cohomological convention for $`SH`$ (section 11.6).
- C. Viterbo, *Functors and computations in Floer homology with applications, Part II*,
  [arXiv:1805.01316](https://arxiv.org/abs/1805.01316). Viterbo's isomorphism for $`T^*Q`$ (section 11.6).
- A. Connes, *Non-commutative differential geometry*, Publ. Math. IHÉS 62 (1985), and J.-L. Loday, *Cyclic
  Homology*, Grundlehren 301, Springer. The $`(b, B)`$ complex of `surgery/connes.py` (section 11.3).

**Atlases and data**

- W. Chongchitmate and L. Ng, *An atlas of Legendrian knots*, [arXiv:1010.3997](https://arxiv.org/abs/1010.3997).
  Linearized polynomials used in the tests. Their table of two-component links, posted with the
  [atlas](https://sites.math.duke.edu/~ng/atlas/), is the source of the grids in `atlas.py`.
- I. Petkova and N. Schwartz, *A Legendrian knot atlas for knots of arc index 10*,
  [arXiv:2307.11212](https://arxiv.org/abs/2307.11212). Grids read in section 2.6.
- P. Ozsváth, Z. Szabó and D. Thurston, *Legendrian knots, transverse knots and combinatorial Floer homology*,
  Geom. Topol. 12 (2008), [arXiv:math/0611841](https://arxiv.org/abs/math/0611841). Grid diagrams as Legendrian
  fronts; a cyclic permutation of a grid is a Legendrian isotopy (Lemma 4.3 and Proposition 4.4; section 6.6). The
  moves between grids of one Legendrian knot (section 2.7). Every Legendrian front can be turned into a grid (proof of
  Proposition 4.4 in v2; section 2.6).
- I. Dynnikov and V. Shastin, *Distinguishing Legendrian knots with trivial orientation-preserving symmetry group*,
  Algebr. Geom. Topol. 23 (2023), 1849–1889, [arXiv:1810.06460](https://arxiv.org/abs/1810.06460); numbers as in v4.
  Comparing Legendrian knots by the moves between their grids (Theorems 4.1 and 4.2), the trivial symmetry groups
  (Proposition 6.1) and the examples of section 7, checked in `test_grid_equivalence.py` and `test_find_steps.py`
  (section 2.7). The definition of the symmetry group (Definition 3.1) and the method of section 2.8 (Proposition 6.2).
- I. Dynnikov, *Transverse-Legendrian links*, [arXiv:1911.11806](https://arxiv.org/abs/1911.11806); numbers as in v1.
  Exchange moves as chains of swaps (start of the proof of Proposition 5.4; section 2.7).

**Transverse knots and links** (sections 2.9 and 2.10)

- L. Ng, *Combinatorial knot contact homology and transverse knots*, Adv. Math. 227 (2011), 2189–2219,
  [arXiv:1010.0451](https://arxiv.org/abs/1010.0451); numbers as in v2. The braid group action, the relations
  (Definition 2.1), their invariance (Theorem 1.4), the smaller relations (footnote 4 on p. 29), the augmentation numbers
  (Definition 5.4 and Proposition 5.5), those of stabilized transverse knots (footnote 4 on p. 29 and the proof of
  Proposition 4.1), transverse mirrors (Definition 4.5 and Proposition 4.6), and the table on pp. 31 and 32, checked in
  `test_transverse.py`.
- L. Ng and D. Thurston, *Grid diagrams, braids, and contact geometry*,
  [arXiv:0812.3665](https://arxiv.org/abs/0812.3665); numbers as in v2. The braid of a grid (Section 2.4), the
  transverse Markov theorem (Proposition 4), exchange moves (p. 5), what the grid moves do to the transverse pushoff
  (Proposition 3 and Table 1), and Legendrian knots with the same pushoff (p. 6).
- J. Birman, K. H. Ko and S. J. Lee, *A new approach to the word and conjugacy problems in the braid groups*, Adv. Math.
  139 (1998), 322–353, [arXiv:math/9712211](https://arxiv.org/abs/math/9712211); numbers as in v2. The band generators,
  the canonical factors, the normal form (Theorem 3.10), cycling and decycling (Theorem 5.1), and the examples on pp.
  18, 26 and 30, checked in `test_braid_conjugacy.py`.
- V. Gebhardt, *A new approach to the conjugacy problem in Garside groups*,
  [arXiv:math/0306199](https://arxiv.org/abs/math/0306199); numbers as in v2. The ultra summit set (Definition 1.16) and
  how to compute it (Algorithm 1.22).
- J. Birman and W. Menasco, *A note on transversal knots which are closed 3-braids*,
  [arXiv:math/0703669](https://arxiv.org/abs/math/0703669); numbers as in v3. Flypes (p. 2), positive flypes as
  transverse isotopies (p. 4), and closed 3-braids with a negative flype that are different transverse knots (Theorem
  3), checked in `test_braid_moves.py`.
- J. Birman and W. Menasco, *A note on closed 3-braids*, [arXiv:0802.1072](https://arxiv.org/abs/0802.1072); numbers as
  in v2. The classification of closed 3-braids (Theorem 1), invertible knots (Theorem 2), transverse knots (Theorem 3),
  the symbol (Section 2.3), and flypes with their symbols (Lemma 1 and Table II), checked with Table III in
  `test_three_braids.py`.
- E. Artin, *Theorie der Zöpfe*, Abh. Math. Sem. Univ. Hamburg 4 (1925), 47–72. The action of the braid group on the
  free group, used in `test_braid_conjugacy.py`.
- J. Etnyre, *Legendrian and transversal knots*, [arXiv:math/0306256](https://arxiv.org/abs/math/0306256); numbers as in
  v2. The self-linking number of the transverse pushoff (Lemma 2.22).
- T. Ekholm, J. Etnyre, L. Ng and M. Sullivan, *Filtrations on the knot contact homology of transverse knots*, Math. Ann.
  355 (2013), 1561–1591, [arXiv:1010.0450](https://arxiv.org/abs/1010.0450); numbers as in v2. The action, the relations
  (Theorem 1.3) and the invariance (Theorem 1.1) for links, and the matrices on pp. 20 and 21.
- L. Ng, *A topological introduction to knot contact homology*, [arXiv:1210.4803](https://arxiv.org/abs/1210.4803);
  numbers as in v2. The extra strand (p. 33), $`\Lambda`$ and the numbered components (p. 34), and the variables of the
  different papers (p. 35).
- M. Aganagic, T. Ekholm, L. Ng and C. Vafa, *Topological strings, D-model, and knot contact homology*,
  [arXiv:1304.5778](https://arxiv.org/abs/1304.5778); numbers as in v2. The augmentation varieties of links (p. 48,
  Sections 7.1 and 7.3 and p. 121), checked in `test_transverse_links.py`.
- J. Dalton, J. Etnyre and L. Traynor, *Legendrian torus and cable links*,
  [arXiv:2107.12323](https://arxiv.org/abs/2107.12323); numbers as in v2. Exchanges of the components of transverse torus
  links (Theorem 1.3), used in `test_transverse_links.py`.

**Symmetries of knots** (section 2.8)

- P. Ozsváth, A. Stipsicz and Z. Szabó, *Grid Homology for Knots and Links*, AMS (2015). The Alexander polynomial from
  the winding numbers of a grid (Definition 3.3.4 and Theorem 3.3.6).
- D. Futer and F. Guéritaud, *From angled triangulations to hyperbolic structures*,
  [arXiv:1004.0440](https://arxiv.org/abs/1004.0440); numbers as in v2. Angle structures (Definition 3.1) and Casson's
  theorem (Theorem 1.1).
- C. Hodgson, J. H. Rubinstein and H. Segerman, *Triangulations of hyperbolic 3-manifolds admitting strict angle
  structures*, [arXiv:1111.3168](https://arxiv.org/abs/1111.3168); numbers as in v2. Every hyperbolic link complement in
  $`S^3`$ has a triangulation with an angle structure (Corollary 1.2).
- K. Boyle, N. Rouse and B. Williams, *Types of symmetries of knots*,
  [arXiv:2306.04812](https://arxiv.org/abs/2306.04812); numbers as in v3. The symmetry group of a hyperbolic knot is
  finite and realized by a finite group action (Theorem 3.4 and Proposition 3.5).
- K. Murasugi, *On periodic knots*, Comment. Math. Helv. 46 (1971), 162–174. The condition for a period.
- J. Hillman, C. Livingston and S. Naik, *Twisted Alexander polynomials of periodic knots*,
  [arXiv:math/0412380](https://arxiv.org/abs/math/0412380); numbers as in v3. Murasugi's condition restated (Theorems 1
  and 2).
- J. Davis and C. Livingston, *Alexander polynomials of periodic knots*, Topology 30 (1991), 551–564. Which primes can be
  periods (Corollary 4.2(a)).
- R. Hartley, *Knots with free period*, Canad. J. Math. 33 (1981), 91–102. The condition for a free period (Theorem 1.2),
  the leading coefficient (1.5) and the bound on the free periods (Corollary to Lemma 4.1).
- K. Boyle, N. Rouse and B. Williams, *Obstructions to free periodicity and symmetric L-space knots*,
  [arXiv:2310.01705](https://arxiv.org/abs/2310.01705); numbers as in v3. Hartley's condition restated (Theorem 1.2), and
  what it says about powers in number fields (Proposition 2.6 and Corollary 2.9).
- M. Mossinghoff, G. Rhin and Q. Wu, *Minimal Mahler measures*, Experiment. Math. 17 (2008), 451–458. The least Mahler
  measure above 1 up to degree 54.
- W. Sawin, M. Shusterman and M. Stoll, *Irreducibility of polynomials with a large gap*,
  [arXiv:1803.10811](https://arxiv.org/abs/1803.10811); numbers as in v1. Section 2 restates the bound of Mossinghoff,
  Rhin and Wu, and Landau's inequality.
