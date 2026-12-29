# Legendrian links

Compute invariants of Legendrian links from their plat diagrams: Legendrian contact homology (LCH), Avdek's planar diagram algebra (PDA), their augmentations and (bi)linearized homology, ruling polynomials, and the contact and symplectic homology of the 4-manifold obtained by Legendrian surgery on the link. Use it from a web application (no coding needed) or from Python.

This project is a fork of Russell Avdek's legendrian_links, extended to Legendrian links in #^k(S^1×S^2). Many thanks to Russell for making the original code available.

> **Status:** under active development. If you have pickles or results from before December 2026, read [Changes that affect old results](#changes-that-affect-old-results).

> **No warranty:** the software is provided "as is", without warranty of any kind (see the [license](LICENSE)). The authors do not claim that its results are correct, so check any result you rely on.

![The polyfillable link, a two-component Legendrian link given as a plat. Left: its front, with crossings 3,1,2,2,1,3,3. Right: the resolved diagram the program computes with, its chords labeled {1} to {10}, a base point t0 or t1 on each component, and arrows for the orientations](docs/figures/polyfillable.svg)

**Contents:** [Overview](#overview) · [Quick start](#quick-start) · [Web interface](#web-interface) · [Python interface](#python-interface) · [Command line](#command-line) · [Conventions](#conventions) · [1-handles](#1-handles) · [Planar diagram algebra](#planar-diagram-algebra-rsft) · [Surgery contact homology](#surgery-contact-homology) · [Symplectic homology](#symplectic-homology) · [Troubleshooting](#troubleshooting) · [Development](#development) · [Changes that affect old results](#changes-that-affect-old-results) · [To do list](#to-do-list) · [How to cite](#how-to-cite) · [Credits](#credits)

## Overview

### What it computes

| Computation | Web (URL argument) | Python | Details |
|---|---|---|---|
| LCH DGA, mod $p$ or over $\mathbb{Z}$ | `auto_dgas=lch`, `lch_signs=True` | `pd.set_lch(...)` | [Conventions](#conventions) |
| Ng's $L_\infty$ operations on the commutative LCH algebra, over $\mathbb{Q}$ | — | `l_infinity_plat.l_infinity_algebra(pd)` | [L-infinity operations](#l-infinity-operations) |
| $H_0$ of that algebra with Ng's Poisson bracket, for some diagrams | — | `algebra/l_infinity_h0.py` | [L-infinity operations](#l-infinity-operations) |
| Planar diagram algebra (PDA) | `auto_dgas=rsft` | `PlatDiagram(lazy_rsft=False)` | [Planar diagram algebra](#planar-diagram-algebra-rsft) |
| Augmentations of plats in $\mathbb{R}^3$ by a sweep of the front | — | `pd.set_lch(aug_method='sweep')` or `'auto'`, `aug_sweep.plat_count` | [Listing augmentations by a sweep](#listing-augmentations-by-a-sweep) |
| Augmentations, (bi)linearized homology, spectral sequences | with `auto_dgas`; `spec_poly`, `lin_only` | `set_augmentations()`, `set_all_bilin()` | [Python interface](#python-interface) |
| The linearized homology of a plat in $\mathbb{R}^3$ over $\mathbb{F}_p$, as an HTML page that cancels one pair of chords after the other | — | `linearized_pages.save_linearized_homology(...)` | [Seeing the linearized homology](#seeing-the-linearized-homology) |
| Ruling polynomials | `rulings`, `ruling_rho` | `pd.ruling_polynomial(rho=...)` | [Ruling polynomials](#ruling-polynomials) |
| The normal rulings one by one, and an HTML page that shows them on the front, in $\mathbb{R}^3$ | — | `rulings.normal_rulings(pd, rho=...)`, `ruling_pages.save_rulings(...)` | [Listing the rulings](#listing-the-rulings) |
| Homotopy classes of augmentations, the augmentation category | — | `DGA.set_homotopy_classes()`, `algebra/aug_category.py` | [Homotopy of augmentations](#homotopy-of-augmentations) |
| (Bi)linearized homology over $\mathbb{Z}$ with its torsion, for knots | — | `DGA.integral_homology(...)`, `algebra/integral.py` | [Torsion over the integers](#torsion-over-the-integers) |
| Transverse knots and links: augmentation numbers of their transverse homology, conjugate braids, chains of braid moves, closed 3-braids, a comparison, and whether a transverse knot is a stabilization | — | `transverse.compare_transverse_knots(...)`, `transverse_links.compare_transverse_links(...)`, `transverse.braid_conjugacy(...)`, `transverse.find_braid_moves(...)`, `transverse.compare_closed_3_braids(...)`, `transverse.decide_stabilization(...)` | [Transverse knots](#transverse-knots-and-augmentation-numbers) |
| The moves behind the answer of a comparison of Legendrian or transverse knots, or behind a transverse stabilization, as an HTML page that shows them step by step | — | `move_steps.save_steps(...)`, `move_steps.describe_steps(...)`, `move_steps.save_stabilization(...)` | [Seeing the steps](#seeing-the-steps) |
| Bounds on contact homology after Legendrian surgery | `surgery_ch` | `compute_surgery_ch(...)`, `legendrian-surgery` | [Surgery contact homology](#surgery-contact-homology) |
| Symplectic homology after Legendrian surgery | `sh` | `compute_symplectic_homology(...)`, `legendrian-surgery --sh` | [Symplectic homology](#symplectic-homology) |

The focus is on enumerating **augmentations** and computing **bilinearized homologies** of LCH DGAs and [planar diagram algebras](https://arxiv.org/abs/2205.13031). Links live in $\mathbb{R}^3$ or, with 1-handles, in $\#^k(S^1\times S^2)$ (see [1-handles](#1-handles) for what is computed there).

> **Naming.** The planar diagram algebra comes from rational SFT, so the code, the URL arguments and the web page call it `rsft` or "RSFT". This README calls it the PDA. It is Avdek's PDA, not Ng's LSFT.

![How the pieces fit: a grid or a plat becomes a PlatDiagram, which gives the LCH DGA, the planar diagram algebra (RSFT DGA) and the QuiverDGA of the surgery code; their complexes give augmentations, (bi)linearized homology, spectral sequences, and contact and symplectic homology after surgery](docs/figures/pipeline.svg)

### Describing a link: plat diagrams

Every link is represented by a **plat diagram** in $\mathbb{R}^3$; a grid diagram is converted to one (see [Grid diagrams](#grid-diagrams)). Plats make [holomorphic disks particularly nice](https://arxiv.org/abs/2104.00505), which helps the computation. The cost is size: plat position typically adds many crossings.

A plat is given by two arguments:

- `n_strands`: the number of strands, numbered from 0 at the top.
- `crossings` (Python: `front_crossings`): the front crossings from left to right, each given by its **position**, from 0 to `n_strands` - 2. Position `i` lies between strands `i` and `i + 1`.

On the web page's drawing, the numbers on the left are crossing positions. The numbers along the bottom are columns, and each chord is labeled by its column.

![The trefoil n_strands=4, crossings=1,1,1. Left, its front: strands 0 to 3 and crossing positions 0 to 2, with the three crossings at position 1 and its two right cusps circled. An arrow labeled resolve leads to the right panel, the resolved diagram the page draws, with columns x = 0 to 6, chords {1} to {5} named by column, the base point t0 and the orientation arrows. Chords {4} and {5} are circled, with the note: one chord per right cusp](docs/figures/plat_anatomy.svg)

*The trefoil's front and its resolved diagram. The circled right cusps become the circled chords {4} and {5}.*

The resolved diagram has more chords than the front has crossings: [Ng's resolution](#where-the-chords-come-from) adds one for each right cusp. The trefoil's 3 crossings give chords {1} to {3}, and its two right cusps give {4} and {5}. For indices, coordinates, signs and base points, see [Conventions](#conventions).

### Coefficients

| Computation | Coefficients |
|---|---|
| Augmentations and (bi)linearized homology | $\mathbb{Z}/p$ for a prime $p$ (`coeff_mod`, default 2; in a URL, a prime from 2 to 97). For knots with rotation number 0 also $\mathbb{Z}$, in Python only (see [Torsion over the integers](#torsion-over-the-integers)) |
| LCH differentials | also $\mathbb{Z}$: `coeff_mod=0`, in Python and in the web app (where `lch_signs=True` is the same, and no augmentations are shown) |
| Planar diagram algebra | $\mathbb{Z}/2$ |
| Surgery and symplectic homology | $\mathbb{Q}$ |

<a id="most-developed-parts"></a>
### Most mature parts

- Performance-optimized enumeration of points in varieties over finite fields (`src/legendrian_links/polynomials.py`).
- Algorithmic computation of spectral sequence Betti numbers (`src/legendrian_links/algebra/`), explained in [this note](https://drive.google.com/file/d/1BmXbRcE-ZUWhSj6n8E_wcMgKTp2UKWvf/view?usp=sharing).

### Further documentation

| Document | What it covers |
|---|---|
| [docs/code_explanation.md](docs/code_explanation.md) | How the code works: the mathematics, the algorithms and the architecture. |
| [docs/trefoil_walkthrough.md](docs/trefoil_walkthrough.md) | The trefoil through the LCH computation, function by function. |
| [docs/atlas_links.md](docs/atlas_links.md) | A report on the two-component links of Chongchitmate and Ng's atlas. |
| [docs/results.md](docs/results.md) | What the code has been checked against (knot atlases, published DGAs, symplectic homology) and how to rerun each check. |

The examples in the code explanation and the trefoil walkthrough run as tests (`tests/test_docs.py`).

## Quick start

### Installation

The code is a Python package, `legendrian_links`, and needs Python 3.12 or later. From the root of the project:

```console
$ python3 -m venv .venv
$ source .venv/bin/activate
$ python -m pip install -e ".[dev]"
```

The `-e` flag installs the package in editable mode, so code changes take effect without reinstalling.

### Run the web server

```console
$ flask --app legendrian_links.web.app run
```

You can also run `python -m legendrian_links.web.app`. Open the URL that appears in your browser. Stop the server with Ctrl+C.

### Try it without installing

[kjtuttle.github.io/legendrian_links](https://kjtuttle.github.io/legendrian_links/) runs the same web app inside your browser. See [The browser version](#the-browser-version) for what it costs.

### First computation

- **In the browser:** open `http://127.0.0.1:5000/?n_strands=4&crossings=1,1,1&lch_signs=True`, the LCH DGA of the trefoil over the integers. The [trefoil example](#example-the-trefoil-over-the-integers) shows what the page looks like.
- **In Python:** see [Setting up a `PlatDiagram`](#setting-up-a-platdiagram).

## Web interface

The web application has minimal dependencies and is built for visual inspection of diagrams.

### Using the form

A bare URL (`http://127.0.0.1:5000/`) opens the form, filled in for the trefoil `m3_1` and its LCH, with that result below.

1. **Choose a link,** in one of three ways.
   - **Name:** type a [name](#names-of-links), such as `m3_1` or `Whitehead link`, or part of a description, and pick a link from the menu. The box searches the examples (`data/links.json`), the two-component links of the Legendrian link atlas, and saved results.
   - **Plat** or **Grid diagram:** give its numbers (see [The link](#the-link)), or draw a plat in the editor.
2. **Tick what to compute:** LCH, RSFT (the [PDA](#planar-diagram-algebra-rsft)) or ruling polynomials. Everything else is in the three groups below, which open by themselves when an option in them is in use.
3. **Press Compute.** If a value cannot be used, the form marks it and says why.

The form fills in the [URL arguments](#url-arguments), so you can share or bookmark a result by its URL. To read the drawing, see [Describing a link: plat diagrams](#describing-a-link-plat-diagrams).

### Names of links

Names follow the [Knot Atlas](https://katlas.org/): the Rolfsen table for knots, and the Thistlethwaite table for links. There, 3_1 is the left-handed trefoil, and an `m` means the mirror. Other tables can differ: [KnotInfo](https://knotinfo.math.indiana.edu/)'s 3_1 is right-handed.

- **Spelling:** capitals, spaces and parentheses do not matter, so `m3_1`, `m(3_1)` and `M3_1` are the same. Subscripts and LaTeX work too, as in `m3₁`, `$m(3_1)$` and `m(3_{1})`.
- **Common names:** unknot, trefoil (the right-handed one, unless you type left-handed, left or negative), T(2,3) for the right-handed trefoil, figure eight, stevedore, Hopf link, Whitehead link and Solomon's link.
- **Searching:** the menu lists links with a name, or a word in their name or description, that starts with what you type. So `double trefoil` finds `poly_double_trefoil`, but `3_1` does not find `L6a3_1`. Numbers match whole, so `tb 1` does not find tb = -1. A name that is not there can still be given as a plat or a grid diagram.
- **Several entries:** a name such as `m(10_132)` or `Whitehead link` lists the links that have it, and you choose.
- **Mirrors:** a link is never replaced by its mirror. `3_1` has no entry, so it only suggests `m3_1`, labeled as the mirror.
- **Orientations:** LinkInfo writes one in braces, as in `L9n1{0}`. The names here do not say which orientation a link has, so this only suggests the `L9n1` links and their mirrors.
- **`K` names,** such as `K9_46`, come from lch.sage, which does not say which mirror image each one is. So `9_46` only suggests `K9_46`.

### What the results page shows

- **Main invariants** (1) at the top: tb and rot, the number of chords and each computation's main answers, with their coefficients. A surgery or symplectic homology value that changed when the weight cap was last raised is marked "not stable". One without that mark can still be wrong (see [Conventions and checks](#conventions-and-checks)).
- **Tools** (2): the editor, [Compare](#comparing-links), saved links with the same invariants, export as JSON, CSV or LaTeX (see [Other pages](#other-pages)), the address of the result to copy, and the Python code for the same result, which runs with no time limit.
- **Copy buttons:** the one beside a main polynomial copies it as the exports write it, such as `2*q + 2`; "Copy as LaTeX" copies the differentials of one DGA.
- **Links to the sections** (3), which stay in view. The differentials and the polynomials link to the parts of this README that explain them.
- **Reversed components** (`orientation_flips`) are named under the title and in the lists of saved results.
- **The drawing** (4): fits the page, or is wrapped into rows when it would be too small to read. The menu changes this, and "Full size" scrolls sideways. "Keep in view" keeps the drawing beside the chords and differentials, when it and the links take at most half the screen. Your browser keeps both choices (in its local storage).
- **Clickable chords and disks** (5): tap a chord to circle it, or a term over $\mathbb{Z}$ in the LCH differentials to shade its disk.
- **Augmentations by number** (6): tap an augmentation's number to highlight its row and column in the table of pairs. "Clear marks" clears all of these.
- **Generators** are sorted by number: the chords and words of chords first, then the 1-handle generators `Cp_i_j_l` by handle `l`, level `p` and strands `i`, `j`. The exports use the same order.
- **Formulas** are written without `*`, as in 2q + 2 and {1}{2}, with the factors of every word in order. The JSON and CSV exports and Python write `2*q + 2` and `{1}*{2}`.
- **Saved results:** every finished computation is saved, so the same URL shows it again at once.
  - The search box also finds saved results by name or invariant.
  - A polynomial, such as `q + 2`, finds results with that whole polynomial, in any order of terms.
- **Slow computations:** one that takes more than a few seconds shows a "still computing" page, which opens the result when it is ready. You can use the form meanwhile. Stop ends the computation, also for anyone else who waits for the same result. Compare and the page of saved links with the same invariants wait in the same way, and keep what you are typing.
- **1-handles** are drawn as a pair of boxes, one at each end, around their strands (here and in the editor).
- **Dark mode** follows the browser or computer setting. Drawings stay on a white background.

<img src="docs/figures/results_annotated.png" width="100%" alt="The trefoil's results page, n_strands=4, crossings=1,1,1 with auto_dgas=lch, with numbered callouts. 1: the main invariants: tb 1, rot 0, 5 chords, 5 LCH augmentations mod 2, linearized LCH q + 2 and bilinearized LCH 1, q + 2. 2: the tools: Edit the plat, Compare this link, Same invariants, Export as JSON, CSV or LaTeX, Copy address, and Python code. 3: the links to the sections Diagram, Chords, Differentials and Augmentations. 4: the options of the drawing: the Size menu, Keep in view and Clear marks, above the drawing with disk 0 shaded and chord 4 circled. 5: the chords table with chord 4 pressed, and the table of differentials with the term {3}/t0 of d{4} pressed. 6: augmentation 2 picked, its row and column highlighted in the 5 by 5 table of pairs and its row in the table of values on the degree 0 generators">

*The results page after three taps: the term {3}/t0 (its disk is shaded), chord 4 (circled) and augmentation 2. The numbers match the list above.*

### Other pages

| Page | What it does |
|---|---|
| `/export.json`, `/export.csv`, `/export.tex` | The invariants as JSON, CSV or LaTeX. JSON and CSV also hold the warnings of the page: which ranks are not stable, a $d^2$ that is not 0, and why something was not computed. The LaTeX opens with a comment that credits this project. |
| `/similar` | Saved results that agree with this one on every invariant both have (those `/compare` uses). It reads the 200 most recently used ones with the same tb and absolute value of rot, and says so when there are more. |
| `/compare` | Two links side by side, with the invariants that differ marked (see [Comparing links](#comparing-links)). |
| `/moves` | Looks for moves that show that two knots are the same Legendrian knot (see [Comparing links](#comparing-links)). Takes `a` and `b`, as `/compare` does. |
| `/steps`, `/export.steps` | The moves that `/moves` found, step by step, as a page or as a file. Without such moves they lead to `/moves`. |
| `/editor` | Draw a plat by tapping the front projection, then open it in the form to choose what to compute. Starts from `n_strands` and `crossings`, or `link`. The form keeps what the result you came from computes; otherwise LCH is ticked. Its "Strands per 1-handle" box adds 1-handle strands above the others (`num_strands_per_handle`). |
| `/form` | The form alone, filled in from the results page's URL arguments, with nothing computed. The editor and the Stop button of a result lead to it. |
| `/draw.svg` | The Lagrangian resolution alone, from the diagram arguments (`link`, or `n_strands` and `crossings`, or a grid, with `n_copy` and `reverse_front`). With `oriented=true` it also follows `orientation_flips`. |

`/export.json`, `/export.csv`, `/export.tex` and `/similar` take the results page's URL arguments.

#### Comparing links

- Give each side as a link name, a page's URL or its URL arguments, such as `4_1&auto_dgas=lch`.
- A side that gives only a link computes what the other side computes, without the options that belong to one link (`aug_fill_na`, `rsft_partition`, `sh_loop_class` and `sh_conjugacy_class`). If neither side asks for anything, both compute LCH and rulings mod 2 with `ruling_rho` 0 and 1 (`auto_dgas=lch&rulings=true`).
- When the two agree on everything, the page links to the same comparison with ruling polynomials, RSFT or LCH mod 3.
- In a URL, write each side's `&` as `%26`: `/compare?a=m3_1%26auto_dgas%3Dlch&b=4_1%26auto_dgas%3Dlch`.
- Only invariants of the unoriented link count as a difference: tb and |rot|, and for a knot whether it has augmentations, the polynomials and the rulings. The code picks each component's orientation from the diagram, so the sign of rot is not compared.
- For links, `/compare` shows the LCH polynomials and the rulings with rho other than 1 for reference only. They depend on how the Maslov potentials of the components are offset, which the code reads off the diagram. The same goes for polynomials from part of the augmentations (`aug_fill_na`), for a given `rsft_partition` and for `rsft_algebra=tensor`, where $d^2$ can fail.
- With `spec_poly`, final pages that repeat are ignored, since the number of pages depends on the diagram: 2pqr + 2pq and 2pq count as equal. The page still shows both polynomials in full.
- An entry's name says which options it was computed with, so results with different options are not compared.
- Surgery and symplectic homology ranks are for reference only, since they are truncated. Where a table could not be computed, the page says why.
- Diagrams with different numbers of 1-handles are links in different 3-manifolds, so they count as different.

**Looking for moves.** If no invariant tells two knots apart, the page links to `/moves`. It looks for moves between the grids of the two knots, as `compare_legendrian_knots` does (see [Comparing Legendrian knots by their grids](#comparing-legendrian-knots-by-their-grids)). This is for knots without 1-handles. There are three answers:

- **The same.** The program found moves and checked each one. The page links to the steps.
- **Different.** tb or |rot| differ. This is the only reason that the page uses.
- **Undecided.** The search found no moves. This says nothing about the knots: they can be the same or different. This also happens for two diagrams of one knot, above all for larger diagrams. The page gives Python code for a larger search.

`/compare` leaves out orientations, but the moves keep them. So the second knot is tried as it is drawn and with its orientation reversed, whenever tb and rot then agree with those of the first knot. The page says which of the two worked.

The search has three rounds with different limits, and the [server limits](#server-limits) hold for it too. If it is stopped or reaches the time or memory limit, the page says so, and this shows nothing about the knots.

### Examples

| Name | Diagram | What it is |
|---|---|---|
| `unknot` | `n_strands=2` | The standard Legendrian unknot, tb = -1. |
| `m3_1` | `n_strands=4&crossings=1,1,1` | The right-handed trefoil, tb = 1. |
| — (the atlas's first m(3_1); give the grid) | `grid_x=5,4,3,2,1&grid_o=2,1,5,4,3`, which gives 4 strands with crossings `1,2,0,2,0,2,1` | The same Legendrian knot type as `m3_1`, as a larger plat. |
| `polyfillable` | `n_strands=6&crossings=3,1,2,2,1,3,3` | A two-component [polyfillable link](https://arxiv.org/abs/1307.7998) (screenshot below). |
| `poly_double_trefoil` | `n_strands=8&crossings=5,1,1,3,2,4,3,3,2,4,3,1,5,5` | A polyfillable link of a pair of trefoils. |
| `m10_132_nv` | 6 strands, 22 crossings (below) | A Legendrian m(10_132) with non-vanishing contact homology, from [arXiv:1012.5038](https://arxiv.org/pdf/1012.5038.pdf). The link of a URL that has arguments but no diagram, such as `/?auto_dgas=lch`. |
| `m10_132_v` | 8 strands, 19 crossings (below) | A Legendrian m(10_132) with vanishing contact homology, from the same paper. |

<details>
<summary>Diagrams of <code>m10_132_nv</code> and <code>m10_132_v</code> (also in <code>data/links.json</code>)</summary>

- `m10_132_nv`: `n_strands=6&crossings=3,4,2,4,2,1,3,0,2,1,3,1,4,0,2,1,3,3,2,4,3,1`
- `m10_132_v`: `n_strands=8&crossings=5,6,3,2,6,4,2,5,3,1,4,0,2,1,4,1,3,5,1`

</details>

#### Example: the trefoil over the integers

`http://127.0.0.1:5000/?n_strands=4&crossings=1,1,1&lch_signs=True` computes the LCH DGA of the trefoil over the integers (see [Signs](#signs) and [t variables](#t-variables)).

![Web results page for the trefoil with lch_signs=True: the main invariants, the Lagrangian resolution with the base point t0, the chords table, the classical invariants and the LCH generators with their gradings, integer differentials, which carry powers of t0, and disks](./src/legendrian_links/web/static/screenshot_trefoil_signs.png)

Each term of the differentials is one disk. Here they all are, so each term in the table above can be matched to a picture:

<img src="docs/figures/trefoil_all_disks.svg" width="80%" alt="The trefoil's ten disks, one shaded panel each, with + at positive corners and − at negative corners. Disks 0 to 2 give the terms of d{4}: {3}, {1} and {1}{2}{3}. Disks 3 to 5 give the terms of d{5}: {3}, {1} and {3}{2}{1}. Disks 8 and 9 give the terms of d{4} and d{5} without chords. Disks 6 and 7 have two positive corners each and are marked as not in LCH">

The + and − marks are corner types. A disk has a positive corner where it fills the left or right quadrant of a crossing, and a negative corner where it fills the upper or lower quadrant:

<img src="docs/figures/corners.svg" width="80%" alt="The four kinds of corner at a crossing, each with the disk's quadrant shaded. 'l' and 'r' are positive corners, with the disk in the right quadrant (it starts there) or the left quadrant (it ends there). 'u' and 'd' are negative corners, with the disk in the lower quadrant (on its top boundary) or the upper quadrant (on its bottom boundary). The over-strand is the descending one">

#### Example: a polyfillable link with the planar diagram algebra

`http://127.0.0.1:5000/?n_strands=6&crossings=3,1,2,2,1,3,3&auto_dgas=rsft` gives the polyfillable link:

![Web results page for the two-component polyfillable link with auto_dgas=rsft: the main invariants, the drawing with base points t0 and t1, the chords, the classical invariants, the linking matrix, the 14 RSFT generators with their differentials, the linearized polynomial 2q + 2 of each of the 3 augmentations (bilinearized not computed, since the algebra is commutative), the 3 by 3 table of polynomials by pair of augmentations and the values of the augmentations](./src/legendrian_links/web/static/screenshot.png)

Add `spec_poly=True`, as in `http://127.0.0.1:5000/?n_strands=6&crossings=3,1,2,2,1,3,3&auto_dgas=rsft&spec_poly=True`, to replace the Poincaré polynomials by spectral sequence polynomials (see [Poincaré polynomials and spectral sequences](#poincaré-polynomials-and-spectral-sequences)):

![The RSFT augmentations on the same page with spec_poly=True: the spectral sequence polynomial 2pqr + 2pq + 2pr + 2p of each augmentation](./src/legendrian_links/web/static/spec_poly_screenshot.png)

#### Drawing without computing

To draw a plat of any size without computing disks or DGAs, add `lazy_disks=True` ("Only draw it" in the form): `http://127.0.0.1:5000/?n_strands=6&crossings=3,1,2,2,1,3,3&lazy_disks=True`.

- Leaving out `auto_dgas` without `lazy_disks=True` still computes the disks.
- With `lazy_disks=True`, `auto_dgas`, `lch_signs`, `surgery_ch` and `sh` are not computed, and a note says so. `rulings` still is, since it needs no disks.

### URL arguments

This is the complete list. Every true/false argument is false by default; for how its value is read, see [Argument values and errors](#argument-values-and-errors).

#### The link

| Argument | Value | Meaning |
|---|---|---|
| `link` | A [link name](#names-of-links), such as `m3_1` or an atlas name | Use this link instead of `n_strands` and `crossings`. With other arguments but no link, plat or grid, the page shows `m10_132_nv`, with its PDA if `auto_dgas` is left out too. With no arguments at all, it shows `link=m3_1&auto_dgas=lch`. |
| `n_strands` | Positive integer | Number of strands of the plat. Must be even once the strands through 1-handles are left out. |
| `crossings` | Positions from 0 to `n_strands` - 2, left to right | Crossings of the plat in the front projection, resolved by Lagrangian resolution. |
| `grid_x`, `grid_o` | Comma separated lists | A grid diagram, converted to a plat (see [Grid diagrams](#grid-diagrams)); the page names the grid. Entry i of each list is the row of the X (or O) in column i; columns (from the left) and rows (from the bottom) count from 1, as in the [Legendrian knot atlas](https://sites.math.duke.edu/~ng/atlas/) and gridlink. Example: `http://127.0.0.1:5000/?grid_x=5,4,3,2,1&grid_o=2,1,5,4,3`, the atlas's first m(3_1). |
| `grid` | Components separated by `\|`; each a list of corners `column,row` separated by `;` | A grid diagram by its corners, in order around each component; columns from the left, rows from the top, from 0. Example: the Hopf link `grid=0,0;2,0;2,2;0,2\|1,1;3,1;3,3;1,3`. A JSON list of lists also works. |
| `num_one_handle` | Integer; default 0 (a plat in $\mathbb{R}^3$) | Number of 1-handles, for Legendrians in $\#^k(S^1\times S^2)$. May be left out; if given, it must be the number of entries of `num_strands_per_handle`. |
| `num_strands_per_handle` | Comma separated positive integers | How many strands pass through each 1-handle; one entry per handle. See [1-handles](#1-handles). |

#### Changing the diagram

| Argument | Value | Meaning |
|---|---|---|
| `reverse_front` | True/false | Reverse the order of the front crossings. The result is Legendrian isotopic, so its invariants are the same, up to the choices the code reads off the diagram (the orientation of each component, which can flip the sign of rot, and the relative [Maslov potentials](#maslov-potentials) of a link, which the gradings depend on). Use it to test diagram dependence. It is **not** the mirror knot (`m3_1` with `reverse_front=True` is still right-handed, and `crossings=1,1,1` does not change), nor Ng's Legendrian mirror. See [Mirrors](#mirrors). The old name `mirror` still works. |
| `n_copy` | Positive integer, at most 4 (a web limit; see [Server limits](#server-limits)) | Make the n-copy diagram. Not available with 1-handles. |
| `orientation_flips` | Comma separated True/False, one per component | Reverse components. This shifts the component's Maslov potential by 1, to keep it [even on strands oriented left to right](#maslov-potentials), so it changes the parity of the gradings of chords between it and other components. |

#### What to compute

| Argument | Value | Meaning |
|---|---|---|
| `auto_dgas` | `lch`, `rsft`, or both (`lch,rsft`, or the argument twice) | Which DGAs to analyze; `rsft` is the PDA. |
| `lch_signs` | True/false | Compute the LCH DGA over the integers and show its differentials (Python's `set_lch(coeff_mod=0)`; `coeff_mod=0` in a URL is the same). No augmentations: `auto_dgas` and `coeff_mod` are ignored, with a note. `rulings`, `surgery_ch` and `sh` still run. |
| `lazy_disks` | True/false | Only draw the diagram, without computing disks or DGAs (see [Drawing without computing](#drawing-without-computing)). |
| `spec_poly` | True/false | With `auto_dgas=rsft`, compute the spectral sequence polynomials of bilinearizations, as in [the article](https://arxiv.org/abs/2205.13031). Needs rotation number 0 for every component, or `rsft_h1_coefficients`. |
| `lin_only` | True/false | Compute only linearized Poincaré polynomials, not bilinearized ones: for n augmentations, n complexes instead of n². Much faster with many augmentations. |
| `rulings` | True/false | Add a table of ruling polynomials (see [Ruling polynomials](#ruling-polynomials)). |
| `surgery_ch` | True/false | Add bounds on the contact homology after Legendrian surgery (see [Surgery contact homology](#surgery-contact-homology)). |
| `sh` | True/false | Add the symplectic homology of the domain after Legendrian surgery (see [Symplectic homology](#symplectic-homology)). |

#### Augmentation options

| Argument | Value | Meaning |
|---|---|---|
| `coeff_mod` | A prime from 2 to 97, or 0 | LCH augmentations and linearized homology over $\mathbb{Z}/p$. The `rsft` DGA stays over $\mathbb{Z}/2$. `coeff_mod=0` means the integers, as in Python, and is the same as `lch_signs=True`. |
| `aug_fill_na` | 0 to p - 1; leave out to keep variables free | Augmentations are found with some variables free (`None`: any value in $\mathbb{Z}/p$). This fills every free variable with the given value, keeping only a subset of the augmentations. The count and the polynomials on the page are then for this subset only, which the page says beside the count. Use it only when there are many augmentations. |
| `ruling_rho` | Comma separated gradings; default `0,1` | The gradings of the rulings for `rulings` (1 means ungraded). |

#### Planar diagram algebra options

See [Planar diagram algebra](#planar-diagram-algebra-rsft).

| Argument | Value | Meaning |
|---|---|---|
| `rsft_algebra` | `commutative` (default), `cyclic` or `tensor` (experimental: $d^2$ can fail; see the [known issue](#features)) | The algebra of the `rsft` DGA. |
| `rsft_h1_coefficients` | True/false | Coefficients in $\mathbb{Z}/2[H_1]$, one `T_j` per component. |
| `rsft_partition` | Blocks separated by `\|`, components within a block by commas, e.g. `0,1\|2` | A partition of the components. Default: every component in its own block. |

#### Surgery and symplectic homology options

| Argument | Value | Meaning |
|---|---|---|
| `surgery_max_weight` | Default 8, at most 10 | The [weight cap W](#what-is-computed) for `surgery_ch`. For larger caps use the `legendrian-surgery` command. |
| `surgery_degrees` | A range or a comma separated list; default `0-4` | The degrees for `surgery_ch`, e.g. `0-4` or `1,3`. |
| `sh_max_weight` | Default 8, at most 10 | The weight cap W for `sh`. |
| `sh_degrees` | A range or a comma separated list; default `0-4` | The Hochschild degrees j for `sh` (so $SH^{2-j}$; see [Symplectic homology](#symplectic-homology)). |
| `sh_handle_model` | `truncation` (default), `etgu-lekili` or `laurent` | The model of the 1-handles for `sh` (see [With 1-handles](#with-1-handles)). |
| `sh_loop_class`, `sh_conjugacy_class` | Loop class: integers, one per 1-handle, e.g. `1,0`. Conjugacy class: a word in the handle letters, e.g. `u0` | With `sh_handle_model=laurent`, compute only one loop class or one conjugacy class. |
| `simplify` | True/false | Cancel pairs of generators before computing `surgery_ch` and `sh`. Faster, same answer. |

The web app uses `window=2` for both `surgery_ch` and `sh` (see [What is computed](#what-is-computed)). A link with rot ≠ 0 on some component gets the reason in the surgery or SH block; the rest of the page is computed.

#### Argument values and errors

- True/false arguments are true when they read `True`, `1`, `yes` or `on`, and false when they read `False`, `0`, `no` or `off` (in any case). Anything else is refused.
- A bad argument (a crossing out of range, a number where a list is expected, an `orientation_flips` list of the wrong length) returns the form with the reason and the field marked (HTTP 400).
- Lists of numbers take commas or spaces, with or without brackets: `1,1,1`, `1 1 1` and `[1,1,1]` are the same.
- An unknown argument gets a note and is otherwise ignored.
- So does a setting of something that is not computed, such as `surgery_max_weight` without `surgery_ch`.

### Limits, performance and configuration

#### What to expect

- The web interface works best for links with few chords (the summary shows the count; say, < 30). Even then, bilinearized Poincaré polynomials may take a while.
- Many augmentations mean a long wait. The terminal logs show how many there are and what is being computed.
- For larger computations, use Python or `legendrian-surgery`, which have no limits.

#### Server limits

To keep the server responsive, each computation is limited. A computation stopped by time or memory returns HTTP 503.

| Limit | Default | Environment variable |
|---|---|---|
| Plat size (after `n_copy`) | 40 strands, 500 crossings | fixed |
| Grid size | n ≤ 20 for an n × n grid (arc index n); coordinates 0 to 19 for `grid` | fixed |
| `n_copy` | 4 (`PlatDiagram` itself has no limit) | fixed |
| Time per computation | 120 seconds | `LEGENDRIAN_WEB_TIMEOUT` (seconds; 0 for none, which also computes in the server's own process with no memory limit and no Stop button) |
| Memory per computation | 1024 MB | `LEGENDRIAN_WEB_MEMORY_MB` (0 for none). Linux and Windows enforce it; macOS may not. On Windows it counts what the computation adds to the memory Python already holds. |
| Computations at once | 2 (others wait their turn) | `LEGENDRIAN_WEB_JOBS` |
| Wait before showing "still computing" | 4 seconds | `LEGENDRIAN_WEB_WAIT` |

Each computation runs in a separate process, so the [Groebner timeout](#threading-and-groebner-bases) works in the web app too.

#### Saved results

| Setting | Default | Environment variable |
|---|---|---|
| Where results are saved | `results.sqlite3` in the user's cache folder (`~/.cache/legendrian_links/results.sqlite3`) | `LEGENDRIAN_WEB_STORE`: a file path; a folder, in which `results.sqlite3` is made; or `off` (also `none`, `false`, `0`) to save nothing |
| Size at which the least recently used results are removed | 500 MB | `LEGENDRIAN_WEB_STORE_MB` |

- Results are tied to a fingerprint of the code. After any code change they are no longer shown, and they are removed first when the store is full.
- Only finished results are saved. A computation stopped by a limit restarts when its page is reopened. A search for moves does so only after two minutes.

<img src="docs/figures/request_lifecycle.svg" width="80%" alt="A flow chart of a request to the web app. Invalid arguments give status 400 with the form and the reason. Otherwise, a result saved for this URL and this version of the code is shown at once with status 200. If none is saved, the request joins the running job for its URL or starts one, which waits its turn (at most LEGENDRIAN_WEB_JOBS run at once) and computes in a child process limited by LEGENDRIAN_WEB_TIMEOUT and LEGENDRIAN_WEB_MEMORY_MB. If the job is not done within LEGENDRIAN_WEB_WAIT seconds, the page shows still computing with status 202 and waits, or stops the job. When the job is done it loads again, which goes back to the saved-result check. A finished job gives status 200, and its result is saved; a job stopped by time or memory gives 503, and bad input or a failure gives 400 or 500; these are not saved">

*The life of a request, from `app.py` and `jobs.py`. The "still computing" page asks `/api/progress` whether the job still runs, and then loads again, unless the job was stopped. Without JavaScript it reloads every 2 seconds, which finds the result saved or joins the running job. Its Stop button posts to `/stop`.*

#### Deployment notes

- Background computations belong to one server process. With several worker processes (as with gunicorn), each runs its own, sharing the saved results.
- A script using the app object `APP` (for example its test client) must start under `if __name__ == '__main__':`, as for any `multiprocessing` program.

### The browser version

[kjtuttle.github.io/legendrian_links](https://kjtuttle.github.io/legendrian_links/) is this web app with no server: [Pyodide](https://pyodide.org) runs the Python code on the visitor's device. It has every page of the web app and gives the same results, though it can number the augmentations in another order. The differences are:

- **Download:** about 28 MB on the first visit. Browsers usually keep it for later visits.
- **Speed:** slower than the installed code. In our tests, longer computations took 1.5 to 3 times as long, after 4 to 5 seconds for Python to start.
- **No time or memory limits:** press Stop to end a computation, which leaves the page you were on, or the form with what you asked for. A very large one can run out of memory, above all on a phone.
- **Saved results** last until the page is closed. The address of a page computes it again, so it can still be shared or bookmarked. URL arguments go after `#/?`, or after `?` as here.
- **Browsers:** Chrome or Edge 119, Firefox 124, Safari 17.4, or later.

The site is in `browser/`. GitHub builds it, checks it and publishes it whenever `master` changes (`.github/workflows/browser.yml`). To build it yourself, with Python 3.14:

```console
$ python browser/build.py _site
$ node browser/smoke_test.mjs _site
$ python -m http.server --directory _site
```

## Python interface

Use Python when the web limits get in the way, or to control each step. Python has no time limit, which matters: augmentations of DGAs with many generators can take hours or exceed memory, and even gradings can be slow.

Most URL arguments are `PlatDiagram` arguments. [docs/code_explanation.md](docs/code_explanation.md) explains the options with examples.

| URL argument | Python |
|---|---|
| `crossings` | `PlatDiagram(front_crossings=...)` |
| `grid_x`, `grid_o` / `grid` | `PlatDiagram.from_grid(X=..., O=...)` / `PlatDiagram.from_grid(grid=...)` |
| `coeff_mod` | `pd.set_lch(coeff_mod=p)` |
| `lch_signs`, or `coeff_mod=0` | `pd.set_lch(coeff_mod=0)` (0 means the integers) |
| `rulings`, `ruling_rho` | `pd.ruling_polynomial(rho=...)` |
| `surgery_ch` | `compute_surgery_ch(...)` |
| `sh` | `compute_symplectic_homology(...)` |
| `auto_dgas` | `PlatDiagram(lazy_lch=False)` for `lch`, `lazy_rsft=False` for `rsft` |
| All the others (`n_strands`, `n_copy`, `reverse_front`, `orientation_flips`, `num_one_handle`, `num_strands_per_handle`, `lazy_disks`, `aug_fill_na`, `spec_poly`, `lin_only`, `rsft_algebra`, `rsft_h1_coefficients`, `rsft_partition`) | The `PlatDiagram` argument of the same name |

The `lazy...` options skip potentially heavy steps, so you can run them later, one at a time:

| Option | Of | Skips | Default |
|---|---|---|---|
| `lazy_disks` | `PlatDiagram` | the holomorphic disks, which `set_lch` does not need for a link in $\mathbb{R}^3$ (see [LCH without the disks](#lch-without-the-disks)) | `False` |
| `lazy_lch` | `PlatDiagram` | the LCH DGA | `True` |
| `lazy_rsft` | `PlatDiagram` | the PDA | `True` |
| `lazy_augs` | `set_lch`, `set_rsft` | augmentations | `False` |
| `lazy_bilin` | `set_lch`, `set_rsft` | (bi)linearized homology | `False` |

`set_lch` also takes `coeff_mod` (default 2), `t_values` (see [Values of t](#values-of-t-used-for-augmentations)) and `aug_method`: `'solver'` (the default), `'sweep'` or `'auto'` (see [Listing augmentations by a sweep](#listing-augmentations-by-a-sweep)).

### LCH without the disks

For a link in $\mathbb{R}^3$ made with `lazy_disks=True`, `set_lch` builds the LCH DGA by one sweep of the front from left to right. It is exactly the DGA from the disks, with the same signs and $t_j$. On n-copies and other large plats this saves most of the time, because most of their disks are not used by LCH:

```pycon
>>> import legendrian_links as ll
>>> pd = ll.PlatDiagram(n_strands=4, front_crossings=[1, 1, 1], n_copy=3, lazy_disks=True)
>>> pd.set_lch(lazy_augs=True, lazy_bilin=True)
```

- `lch_base_pointed_dga` works without the disks too. Diagrams that have their disks use them as before.
- **Limit.** `max_terms` (default 1,000,000), an argument of both functions, bounds the number of terms held at once. Over it they stop with a `SweepLimitError`.
- **What still needs the disks:** diagrams with 1-handles, the PDA and the $L_\infty$ operations. Leave out `lazy_disks=True` there. For the first two, calling `pd.set_disks()` before `set_lch` or `set_rsft` also works.
- `lazy_disks=True` cannot be combined with `lazy_lch=False` or `lazy_rsft=False`.

Section 5.7 of [docs/code_explanation.md](docs/code_explanation.md) explains the method.

### Setting up a `PlatDiagram`

This sets up the (2, 5) torus knot, then computes its augmentations and bilinearized homology step by step:

```pycon
$ python
>>> import legendrian_links as ll
>>> front = [1 for _ in range(5)]
>>> pd = ll.PlatDiagram(n_strands=4, front_crossings=front, lazy_disks=False, lazy_lch=True, lazy_rsft=True)
>>> pd.set_lch(lazy_augs=True, lazy_bilin=True)
>>> pd.lch_dga.set_augmentations()
>>> pd.lch_dga.set_all_bilin()
```

The bilinearized homology takes one computation for each ordered pair of augmentations: 21² = 441 here. The 2-copy of this knot (`n_copy=2`) has 61,356 augmentations, so about 3.8 billion pairs. For such links use `lin_only=True`, which computes one linearized homology for each augmentation (about 4 minutes here).

For hard cases, `set_augmentations` has the options `batch_size` and `filtered` (section 6.3 of [docs/code_explanation.md](docs/code_explanation.md)).

The same computation in one step (augmentations and all bilinearized polynomials, over $\mathbb{Z}/2$):

```pycon
$ python
>>> import legendrian_links as ll
>>> front = [1 for _ in range(5)]
>>> pd = ll.PlatDiagram(n_strands=4, front_crossings=front, lazy_disks=False, lazy_lch=False, lazy_rsft=True)
```

**With 1-handles,** pass `num_one_handle` and `num_strands_per_handle` (see [1-handles](#1-handles)):

```pycon
>>> pd = ll.PlatDiagram(n_strands=4, front_crossings=[1, 1, 1], num_one_handle=1, num_strands_per_handle=[2], lazy_disks=False, lazy_lch=True, lazy_rsft=True)
>>> pd.set_lch(coeff_mod=0, lazy_augs=True, lazy_bilin=True)
>>> for generator, differential in pd.lch_dga.differentials.items():
...     print(generator, '->', differential)
{1} -> 0
{2} -> 0
{3} -> 0
{4} -> C0_0_1_0 + t_1*C0_0_1_0*{1}/t_0 + t_1*C0_0_1_0*{1}*{2}*{3}/t_0 + t_1*C0_0_1_0*{3}/t_0
{5} -> 1 + {1} + {3} + {3}*{2}*{1}
C0_0_1_0 -> 0
C1_0_0_0 -> 1 + C0_0_1_0*C1_1_0_0
C1_0_1_0 -> C0_0_1_0*C1_1_1_0 + C1_0_0_0*C0_0_1_0
C1_1_0_0 -> 0
C1_1_1_0 -> 1 + C1_1_0_0*C0_0_1_0
```

### Checking a DGA

- `dga.check_d_squared()` lists the generators `g` with `d(d(g)) != 0`, so an empty list means $d^2 = 0$.
- `dga.apply_differential(expr)` applies `d` to any polynomial by the Leibniz rule.
- `dga.degree(term)` gives the degree of a monomial, counting `|t_j|` for LCH.

```pycon
>>> pd = ll.PlatDiagram(n_strands=4, front_crossings=[1, 1, 1], lazy_disks=False)
>>> pd.set_lch(coeff_mod=0, lazy_augs=True, lazy_bilin=True)
>>> pd.lch_dga.check_d_squared()
[]
```

### Saving and loading DGAs

To keep a DGA's results, compute them and pickle it:

```pycon
>>> pd = ll.PlatDiagram(n_strands=4, front_crossings=[1, 1, 1], lazy_disks=False, lazy_lch=False)
>>> lch = pd.lch_dga
>>> lch.pickle('my_favorite_dga.pk')
```

Reload it, with its computed data, in a new session:

```pycon
$ python
>>> import legendrian_links as ll
>>> lch = ll.DGA.from_pickle('my_favorite_dga.pk', decompress=True)
>>> lch.augmentations
# the list of augmentations computed before pickling
```

- A pickle does not store where the augmentations came from: after loading, `set_augmentations` uses the solver.
- By default a pickle stores the augmentations [compressed](#many-augmentations-compressed-representations), and `lch.augmentations` is `None` until they are expanded: `decompress=True` does that. `pickle(..., compress=False)` stores the list itself.
- Load only pickles you trust: opening one with Python's `pickle` can run code from the file.

- A pickle stores only the DGA's data, so newer code can load it. Nothing is recomputed on loading, so results keep the conventions of the code that computed them (see [Changes that affect old results](#changes-that-affect-old-results)).
- `scripts/pickled_run.py` computes augmentations in steps (`aug_data`, `augs`, `decompress`, `bilin`) and pickles after each, so long runs can be resumed. For example, `python scripts/pickled_run.py --link m3_1 --dga rsft --pickle m3_1.pk` starts a run, and `python scripts/pickled_run.py --pickle m3_1.pk --resume --steps augs,bilin` resumes it; `--help` lists the options.

### Many augmentations: compressed representations

When there are too many augmentations for memory (e.g. `2**100`), they can still be computed as **compressed representations**. Each stands for p^k augmentations, where k is its number of free variables (values `None`).

The (2, 5) torus knot itself (`n_copy=1`) has few augmentations, so decompressing them is fine:

```pycon
$ python
>>> import legendrian_links as ll
>>> front = [1 for _ in range(5)]
>>> pd = ll.PlatDiagram(n_strands=4, front_crossings=front, n_copy=1, lazy_disks=False, lazy_lch=True, lazy_rsft=True)
>>> pd.set_lch(lazy_augs=True, lazy_bilin=True)
>>> pd.lch_dga.set_augmentations(decompress=False)
>>> pd.lch_dga.decompress_augmentations()
```

`set_augmentations` logs both counts: here 8 compressed augmentations, which stand for 21 augmentations.

Bilinearized homology and the rest then work as usual. With very many augmentations, `fill_na` keeps a subset by filling every free variable with one value. `DGA.homotopy_cardinality`, `rulings.nrss_check` and `rulings.nrss_check_link` need every augmentation, so they then refuse with a `ValueError`. After loading a pickle, `has_all_polynomials()` says whether its polynomials are for every augmentation. Which ones `fill_na` keeps depends on the variables that the search left free, and that can differ between platforms. Set `aug_fill_na` before the search for a subset that is the same everywhere. Here `fill_na` keeps 8 of the 21:

```pycon
>>> pd.lch_dga.decompress_augmentations(fill_na=0)
```

### Listing augmentations by a sweep

For a plat in $\mathbb{R}^3$ and a prime `coeff_mod`, `aug_method='sweep'` finds the augmentations by moving along the front, without solving equations:

```pycon
>>> pd = ll.PlatDiagram(n_strands=4, front_crossings=[1, 1, 1])
>>> pd.set_lch(lazy_augs=True, lazy_bilin=True, aug_method='sweep')
>>> pd.lch_dga.set_augmentations(decompress=False)
>>> pd.lch_dga.n_augs
5
```

- **When to use it.** It is much faster than the solver when there are thousands of augmentations. It lists all of them, so its memory grows with their number. The solver's compressed list can stand for far more than anyone can list, and the solver also handles 1-handles, the PDA and any other DGA. It stays the default.
- **Everything else works as usual:** (bi)linearized homology, homotopy classes, counts and pickles. The augmentations are numbered in another order than the solver's: lexicographic, by their values from left to right.
- **Refusals** of `'sweep'`. A `ValueError` for 1-handles, a `coeff_mod` that is not prime and, in `set_lch`, a rotation number other than 0. `pd.lch_dga_with_shifts(grading_mod=..., aug_method='sweep')` takes other gradings, and with `lazy_augs=True` it leaves the augmentations to a later `set_augmentations`.
- **Limits.** `set_augmentations(max_rows=..., max_matrices=..., max_bytes=...)` raises the limits of the sweep. Over a limit it stops with a `SweepLimitError`.
- **Only the number:** `aug_sweep.plat_count(pd, p)` counts without listing.

`aug_method='auto'` chooses the method for you. It first counts the normal rulings of the front, usually in milliseconds:

- **No ruling:** there are no augmentations, so there is no search. This also holds with 1-handles, and `'solver'` skips its search in this case too.
- **At most 1,000,000 augmentations:** the sweep. The rulings give the number over all units $t_j$ together, which is an upper bound at each choice of units.
- **More, or no number from the rulings:** the solver. This is the case with 1-handles, for a rotation number other than 0 in `set_lch`, and for fronts with very many pairings of the strands. For a very long list use `lazy_augs=True` and `set_augmentations(decompress=False)`.

The log says what was chosen and why.

**The default is still `'solver'`.** The two methods list the same augmentations in different orders. So the keys of `bilin_polys` and the entries of `homotopy_classes`, which number the augmentations by their place in the list, mean different augmentations for the two methods. With `'auto'` the order depends on which method was chosen.

Section 6.8 of [docs/code_explanation.md](docs/code_explanation.md) explains the method.

### Counting linearized homology without expanding augmentations

`DGA.linearized_poincare_counts()` counts linearized homology over $\mathbb{Z}/2$ without expanding the compressed augmentations.

- **Output:** a dict from Poincaré polynomial to number of augmentations. The polynomials are those of `bilin_poincare_poly(aug, aug)`, and the counts add up to `n_augs`.
- **Speed:** it handles 64 augmentations per machine word and skips free generators absent from the linearized differential, so billions of augmentations take seconds to minutes (`algebra/bitsliced.py`).
- **From a table:** the list of [the sweep](#listing-augmentations-by-a-sweep) is read directly, 64 rows per machine word.
- **Only $\mathbb{Z}/2$** for now, since it stores one bit per augmentation. $\mathbb{Z}/p$ is on the [to do list](#to-do-list).
- This method has given exact m = 1 lists for 2,252 of the 2,352 Petkova–Schwartz grids that were first sampled ([docs/results.md](docs/results.md)). The other 100 are still random samples, which are lower bounds.

#### Seeing the linearized homology

`linearized_pages.save_linearized_homology` writes the linearized homology of a plat in $\mathbb{R}^3$ over $\mathbb{F}_p$ to one HTML file. Here is the trefoil over $\mathbb{F}_2$:

```pycon
>>> import legendrian_links as ll
>>> from legendrian_links.linearized_pages import save_linearized_homology
>>> trefoil = ll.PlatDiagram(n_strands=4, front_crossings=[1, 1, 1])
>>> path = save_linearized_homology('trefoil_homology.html', trefoil, coeff_mod=2)
```

The page lists the $\mathbb{Z}$-graded augmentations, which are 0 on every chord of nonzero degree, by their Poincaré polynomials. Here there are five, with q + 2. For each one it shows the chords in columns by degree, with an arrow for each coefficient of the linearized differential that is not 0. A table names the terms of the differential that give it. Then one pair of chords after the other cancels, and the page says why and which arrows change. In the end only the homology is left, with a cycle for each chord that is left. Which chords are left depends on the order of cancelling, but not how many there are in each degree.

Chords are numbered from 1: first the crossings from the left, then the right cusps from the top. Every `t_j` is -1. The file works without a network. If it is there already, `save_linearized_homology` raises `FileExistsError`, unless you set `overwrite=True`.

You can also give one augmentation, as `{number of a chord: value}`. A chord that you leave out has the value 0:

```pycon
>>> path = save_linearized_homology('one.html', trefoil, coeff_mod=3, augmentation={3: 1})
```

- **Two limits.** The page shows the first `per_polynomial=10` augmentations for each polynomial, and says how many there are. Every polynomial is there. A plat with more than `max_augmentations=10_000` augmentations raises `ValueError` with their number. For such a plat, give one augmentation or a larger limit.
- **What is refused.** 1-handles, a rotation number that is not 0, a `coeff_mod` that is not a prime, and values that are not an augmentation raise `ValueError`. So does a front that is too large to count its augmentations or to compute its differential. If a plat has no $\mathbb{Z}$-graded augmentation, the page shows the front and says so.
- **Links.** The result depends on the Maslov potentials of the components. `maslov_shifts` shifts them, and the page names the shifts. Over $\mathbb{F}_p$ with p > 2, the `maslov_shifts` have to differ by even numbers, and other units `t_j` can have other augmentations, which the page does not show.
- **What is checked.** Before the page is written, the complex, each step, the cycles and the polynomials are checked again with code that the cancelling does not use. The number of augmentations is counted by a second method. If something is wrong, `save_linearized_homology` raises `RuntimeError` and writes nothing.

### Ruling polynomials

`ruling_polynomial(rho)` gives the rho-graded ruling polynomial as `{power of z: number of rulings}`, with exponent #switches - #right cusps + #components (Chekanov–Pushkar and Ng's atlas, for knots):

```pycon
>>> ll.PlatDiagram(n_strands=4, front_crossings=[1, 1, 1]).ruling_polynomial(rho=0)
{0: 2, 2: 1}
```

- It is `None` when rho does not divide 2 rot of every component.
- It takes milliseconds, so it is a quick test for whether rho-graded augmentations exist.
- For plats in $\mathbb{R}^3$ it also gives their number over each $\mathbb{F}_q$, up to a power of $q^{1/2}$ fixed by the generators (Henry–Rutherford, Theorem 1.1; `rulings.henry_rutherford_number`). Henry and Rutherford let each `t_j` be any unit, while the DGA code fixes `t_j = -1`, so for links the DGA's count can be smaller.
- It works with or without 1-handles (`src/legendrian_links/rulings.py`). With 1-handles the rulings are Leverson's (Pacific J. Math. 288 (2017), arXiv:1510.06071, Definitions 2.11 and 2.14; docs/code_explanation.md, section 6.4).
- For links it depends on the Maslov potential of each component; `maslov_shifts` shifts them (see `rulings.py`).

#### Listing the rulings

`rulings.normal_rulings` lists the rulings of a plat in $\mathbb{R}^3$ one by one. Crossings are numbered from 1 at the left, as their chords are. The three rulings of the trefoil have these switches and powers of z:

```pycon
>>> import legendrian_links as ll
>>> from legendrian_links.rulings import normal_rulings
>>> trefoil = ll.PlatDiagram(n_strands=4, front_crossings=[1, 1, 1])
>>> found = normal_rulings(trefoil, rho=0)
>>> [(ruling.switches, ruling.power) for ruling in found.rulings]
[((1, 2, 3), 2), ((1,), 0), ((3,), 0)]
>>> found.number, found.degrees
(3, (0, 0, 0))
```

`ruling.eyes` says which eye the strand in each place belongs to, before each crossing and at the right end. `ruling_pages.save_rulings` writes the rulings to one HTML file:

```pycon
>>> from legendrian_links.ruling_pages import save_rulings
>>> path = save_rulings('trefoil.html', trefoil, rho=0)
```

The page shows one ruling at a time on the front. Each eye has its own colour, and the switches are circled. A table says for each crossing what happens there, and why there can or cannot be a switch. The file works without a network. If it is there already, `save_rulings` raises `FileExistsError`, unless you set `overwrite=True`.

- **The limit.** Both functions list at most `max_rulings` rulings (default 100). If there are more, you get the first ones, and `found.number` is still the number of all rulings. The page says how many it shows out of how many. At the first crossing where two rulings differ, the one with a switch there comes first.
- **Large fronts.** `max_pairings` (default 100,000) limits the pairings of the strands that a sweep of the front keeps. Beyond it you get a `SweepLimitError`, and no list.
- **What is checked.** Before the page is written, every ruling is checked again against the definition, with code that the list does not use. It is also checked that no ruling is there twice and that none is left out, or none before the last one listed if there are more than `max_rulings`. If something is wrong, `save_rulings` raises `RuntimeError` and writes nothing.
- **No ruling.** The list is then empty. The page shows the front and says what this means: there is no rho-graded augmentation to any field.
- **Links.** The rulings depend on the Maslov potentials of the components, except for `rho=1`. Both functions take `maslov_shifts`, and the page names the shifts.
- **What is refused.** Plats with 1-handles, and a `rho` that does not divide 2 rot of every component, raise `ValueError`.

### L-infinity operations

`l_infinity_plat.l_infinity_algebra(pd)` gives Ng's operations $\ell_1, \ell_2, \dots$ on the commutative Chekanov–Eliashberg algebra of a plat in $\mathbb{R}^3$ ([arXiv:2311.14614](https://arxiv.org/abs/2311.14614)). $\ell_1$ is the LCH differential, and $\ell_2$ induces a Poisson bracket on homology (his Corollary 3.7). For the trefoil:

```pycon
>>> from legendrian_links.l_infinity_plat import l_infinity_algebra
>>> a = l_infinity_algebra(ll.PlatDiagram(n_strands=4, front_crossings=[1, 1, 1]))
>>> q_1, q_2, q_5 = map(a.element, ("q_1", "q_2", "q_5"))
>>> print(a.to_string(a.l(q_5)))
1 + q_1 + q_3 + q_1 q_2 q_3
>>> print(a.to_string(a.l(q_1, q_2)))
-1 - q_1 q_2
```

- Chords and base points are numbered from 1: `q_k` is chord `{k}`, and `t_i` belongs to component i - 1.
- The signs differ from those of `set_lch`: `q_j` becomes `-q_j` for every chord of even degree.
- `algebra/l_infinity.py` also takes links given as data, with any number of base points (docs/code_explanation.md, section 5.5).
- 1-handles are refused.

`algebra/l_infinity_h0.py` computes the homology in degree 0, $H_0$, as a ring over $\mathbb{Q}$ with generators and relations, and Ng's Poisson bracket on it as a table:

```pycon
>>> from legendrian_links.algebra.l_infinity_h0 import DegreeZeroHomology
>>> h = DegreeZeroHomology(a)
>>> print(h.summary())
Removed pairs: none
Generators: new letter = its lift in the original letters
  q_1 = q_1
  q_2 = q_2
  q_3 = q_3
  t_1 = t_1
Relations, in the new letters:
  1 - t_1^-1 q_1 - t_1^-1 q_3 - t_1^-1 q_1 q_2 q_3 = 0
  1 + q_1 + q_3 + q_1 q_2 q_3 = 0
Brackets of the generators, in the new letters, before reducing modulo the relations:
  {q_1, q_2} = -1 - q_1 q_2
  {q_1, q_3} = q_1 q_3
  {q_2, q_3} = -1 - q_2 q_3
  every other bracket of two generators is 0
>>> print(h.algebra.to_string(h.normal_form(a.element("t_1 q_2"))))
-q_2
```

- It needs rotation number 0 on each component, and it removes pairs of chords until no chord of negative degree is left. If that fails it raises `H0Refused`. This is common, depends on the diagram, and does not show anything about the link.
- `check_map` checks whether given maps between two results are inverse isomorphisms of Poisson algebras (docs/code_explanation.md, section 5.6).

### Homotopy of augmentations

These tools are in `algebra/homotopy.py` (docs/code_explanation.md, section 6.5):

- `DGA.are_homotopy_equivalent(aug_1, aug_2)` solves a linear system over $\mathbb{Z}/p$ (`homotopy.homotopy` returns the homotopy).
- `DGA.set_homotopy_classes()` groups the augmentations into homotopy classes.
- The augmentation category itself ($\mathrm{Hom}_+$ with $m_1$, $m_2$ and the higher operations $m_k$, for knots and links in $\mathbb{R}^3$ with one base point on each component, after Ng–Rutherford–Shende–Sivek–Zaslow, Propositions 4.14 and 4.26) is in `algebra/aug_category.py` (docs/code_explanation.md, section 6.6). `aug_category.automorphism_count` gives $|\mathrm{Aut}\,\varepsilon|$, `isomorphism` an isomorphism between two augmentations and `isomorphism_classes` the isomorphism classes. For links these are not the homotopy classes.
- `homotopy.homotopy_class_counts(dga)` gives the number of homotopy classes with each linearized polynomial, without listing them, for the $\mathbb{Z}$-graded LCH DGA of a knot in $\mathbb{R}^3$.
- `aug_category.isomorphism_class_size(base, e)` gives the number of augmentations isomorphic to `e`, for knots and links with $\mathbb{Z}$ gradings.
- `aug_category.hom_dimension_table(base, augmentations)` gives the dimensions of $H^*\mathrm{Hom}_+$ for all pairs, and `dimension_profiles` turns the table into one profile for each augmentation.
- `aug_category.composition(base, e_1, e_2, e_3, i, j)` gives the product of $H^i\mathrm{Hom}_+(e_2, e_3)$ and $H^j\mathrm{Hom}_+(e_1, e_2)$, with its `rank_profile()`, and `product_profile(base, e)` those profiles for the endomorphisms of `e`.
- `aug_invariants.distinguishing_value(pd_1, pd_2, grading_mod=0)` looks for a value of the augmentation categories that tells two knots apart. `None` means only that the values it compares agree, not that the knots are isotopic. `compare_legendrian_knots` can also prove that two knots are the same (see [Comparing Legendrian knots by their grids](#comparing-legendrian-knots-by-their-grids)).
- `rulings.nrss_check(pd)` checks Ng–Rutherford–Shende–Sivek's count for a knot ([arXiv:1511.06724](https://arxiv.org/abs/1511.06724), Theorem 1 and Corollary 2). Three numbers must agree over $\mathbb{F}_q$:
  - `cardinality`: the homotopy cardinality of the augmentation category, a sum over homotopy classes of $q^{\dim LCH_2 - \dim LCH_3 + \cdots}/|\mathrm{Aut}\,\varepsilon|$;
  - `from_count`: $q^{(tb - \chi^*)/2}(q-1)^{-1}\#\mathrm{Aug}$, from the number of augmentations;
  - `from_rulings`: $q^{tb/2} R(q^{1/2} - q^{-1/2})$, from the ruling polynomial in NRSS's normalization.

  `agrees()` is True when they do. For the trefoil over $\mathbb{Z}/3$ at `t = -1`, below: 10 $\mathbb{Z}$-graded augmentations, and all three numbers are 5.

```pycon
>>> import legendrian_links as ll
>>> from legendrian_links import rulings
>>> pd = ll.PlatDiagram(n_strands=4, front_crossings=[1, 1, 1], lazy_lch=True)
>>> pd.set_lch(coeff_mod=3)
>>> c = rulings.nrss_check(pd)
>>> pd.lch_dga.n_augs, c.cardinality.value, c.from_count, c.from_rulings, c.agrees()
(10, 5, 5, 5, True)
```

- `rulings.nrss_check_link(pd, maslov_shifts=None)` is the same check for a link in $\mathbb{R}^3$ with $l$ components, all with rotation number 0. It sums over isomorphism classes, takes the augmentations at every choice of units $t_j$, and has $(q-1)^{-l}$ in place of $(q-1)^{-1}$. For the Hopf link over $\mathbb{Z}/3$, with one component reversed, all three numbers are 7/4:

```pycon
>>> hopf = ll.PlatDiagram(n_strands=4, front_crossings=[1, 1], orientation_flips=[True, False], lazy_lch=True)
>>> hopf.set_lch(coeff_mod=3, lazy_augs=True, lazy_bilin=True)
>>> c = rulings.nrss_check_link(hopf)
>>> c.cardinality.value, c.agrees()
(7/4, True)
```

### Torsion over the integers

For a Legendrian knot in $\mathbb{R}^3$ with rotation number 0, `algebra/integral.py` computes the linearized and bilinearized homology over $\mathbb{Z}$, where it can have torsion (docs/code_explanation.md, section 7.5). An example is the knot $m(8_{21})$ of [Lipshitz and Ng](https://arxiv.org/abs/2308.13482) (arXiv:2308.13482v2, Section 2.2.1). For $n \neq 0$, their augmentation $\varepsilon_n$ has the homology $\mathbb{Z}$ in degree 1, $\mathbb{Z}^2 \oplus \mathbb{Z}/n$ in degree 0 and $\mathbb{Z}/n$ in degree $-1$. Here is $n = 3$:

```pycon
>>> import legendrian_links as ll
>>> from legendrian_links.algebra.integral import integral_augmentations
>>> pd = ll.PlatDiagram(n_strands=6, front_crossings=[1, 3, 2, 2, 1, 3, 1, 3], lazy_disks=True)
>>> pd.set_lch(coeff_mod=0, lazy_augs=True, lazy_bilin=True)
>>> dga = pd.lch_dga
>>> chords = dga.get_generators_by_grading(0)
>>> chords
[{1}, {2}, {5}, {6}, {7}, {8}]
>>> e_3 = dict(zip(chords, [3, 0, -1, 0, 1, -1]))
>>> dga.is_augmentation(e_3)
True
>>> dga.integral_homology(e_3)
{1: Z, 0: Z^2 + Z/3, -1: Z/3}
>>> found = integral_augmentations(dga, bound=3)
>>> found.complete, e_3 in found.augmentations
(True, True)
```

- `DGA.is_augmentation(values)` checks whether given values are an augmentation, over $\mathbb{Z}$ or $\mathbb{Z}/p$. Chords that are left out have the value 0.
- `DGA.integral_homology(e_1, e_2)` gives the bilinearized homology as a group in each degree, with `e_1` for the letters on the left and `e_2` for those on the right. With one augmentation it gives the linearized homology. Degrees where the group is 0 are left out. Values that are not an augmentation raise `ValueError`.
- `integral.integral_augmentations(dga, bound)` lists the integer augmentations with all values between `-bound` and `bound`. A knot can have infinitely many integer augmentations, so the list is complete only for this bound, and only if `complete` is True. Otherwise `stopped_by` names the limit that ended the search (`max_augmentations` or `max_steps`). An empty list does not show that there are none.
- The collection of the homologies over all integer augmentations is an invariant of the knot. The list for one bound is not: it depends on the diagram.
- Finding no torsion says nothing about the knot, since the list for one bound can leave augmentations out.

**Limits.** This is for knots in $\mathbb{R}^3$ with rotation number 0. Links, diagrams with 1-handles, other rotation numbers and gradings mod $m$ raise `ValueError`. It does not decide whether two integer augmentations are homotopic.

### Baues–Lemaire cylinder

The cylinder needs a DGA over $\mathbb{Z}/2$ (`coeff_mod=2`, the default), such as that of the (2, 5) torus knot. It uses the DGA, not the augmentations, so they need not be computed:

```pycon
>>> import legendrian_links as ll
>>> pd = ll.PlatDiagram(n_strands=4, front_crossings=[1, 1, 1, 1, 1])
>>> pd.set_lch(lazy_augs=True, lazy_bilin=True)
>>> cyl = pd.lch_dga.get_cylinder()
```

- Each generator `x` gets copies `xL` and `xR` in the same degree and `xH` one degree higher, with `d(xH) = xR - xL + ...` (see the docstring of `DGA.get_cylinder`).
- No Koszul signs are inserted, so $d^2 = 0$ holds only mod 2, and `get_cylinder` raises `NotImplementedError` when `coeff_mod` is not 2.
- Cylinder results from before December 2026 should be redone (see [Changes that affect old results](#changes-that-affect-old-results)).

### Grid diagrams

`PlatDiagram.from_grid` converts a grid diagram to a plat, by calling `GridDiagram.to_plat` (`src/legendrian_links/grid_diagrams.py`). There are two ways to give the grid, and they number rows differently:

| Form | Python | Web | Columns | Rows | Numbered from |
|---|---|---|---|---|---|
| X and O lists: entry i is the row of the X or O in column i (as in the Legendrian knot atlas) | `X=`, `O=` | `grid_x`, `grid_o` | from the left | from the bottom | 1 |
| Corners: a list of components, each a list of corners `(column, row)` in order | `grid=` | `grid` | from the left | from the top (matrix order) | 0 |

```pycon
>>> pd = ll.PlatDiagram.from_grid(X=[5, 4, 3, 2, 1], O=[2, 1, 5, 4, 3])   # m(3_1) #1 of the atlas
>>> pd.n_strands, pd.front_crossings
(4, [1, 2, 0, 2, 0, 2, 1])
>>> pd = ll.PlatDiagram.from_grid(grid=[[(0, 0), (2, 0), (2, 2), (0, 2)], [(1, 1), (3, 1), (3, 3), (1, 3)]])   # Hopf link
```

- Other keyword arguments (`lazy_lch`, `reverse_front`, ...) are passed on to `PlatDiagram`, and the grid is kept as `pd.grid_diagram`.
- `GridDiagram.from_xo` and `GridDiagram.to_xo` convert between the two forms. `from_grid` and `from_xo` also take `rows_from_bottom` and `one_based`, for other numberings.
- `pd.to_grid()` goes the other way: it gives a `GridDiagram` of the same oriented link, for any plat without 1-handles. This is not `pd.grid_diagram`, which can have other orientations. The grid need not be the smallest one.

**How the conversion works.**

1. Rotating the grid 45 degrees counterclockwise gives a front: northwest corners become left cusps, southeast corners right cusps, and the vertical segment is in front at each crossing.
2. Legendrian Reidemeister II moves then push the cusps to the far left and right, each adding two crossings, so the plat is usually larger than a hand-drawn one.
3. The conversion checks the plat's tb and linking numbers against the grid's.

<img src="docs/figures/grid_conventions.svg" width="100%" alt="The Hopf link grid grid=0,0;2,0;2,2;0,2|1,1;3,1;3,3;1,3 drawn four ways. First, with X and O marks, columns and rows numbered from 1 and rows from the bottom: X = [2, 1, 4, 3], O = [4, 3, 2, 1]. Second, with the corners as dots, numbered from 0 with rows from the top, as the grid argument lists them. Third, as the Petkova–Schwartz atlas would list it, with the columns reversed and numbered from 0, rows from the bottom: X = [2, 3, 0, 1], O = [0, 1, 2, 3], with its NE and SW corners ringed. Fourth, the grid rotated 45 degrees counterclockwise into a front, whose NW corners become left cusps and SE corners right cusps; from_grid turns it into the plat n_strands = 4, crossings = 1,2,0,2,2,1. Arrows show each component running from X to O along columns, and the vertical segment is in front at each crossing">

*The Hopf link grid in the three numberings, and its front. The ringed corners become cusps.*

**Petkova–Schwartz atlas.** Grids from the Petkova–Schwartz atlas of arc index 10 (github.com/ipetkova/LegendrianAtlas, `layer1.csv`) use another convention: northeast and southwest corners become cusps, with columns and rows numbered from 0 and rows from the bottom.

- Read them with the columns reversed: `PlatDiagram.from_grid(X=X[::-1], O=O[::-1], one_based=False)`. This gives the same Legendrian.
- The grid (`pd.grid_diagram`) has the tb and signed r listed in the atlas. The plat has the same tb and |r|, since it orients each component its own way.
- See `tests/test_petkova_atlas.py`.

**Cyclic permutations.** Cyclically permuting the rows or the columns of a grid gives a Legendrian isotopic link ([Ozsváth, Szabó and Thurston](https://arxiv.org/abs/math/0611841), Lemma 4.3 and Proposition 4.4). Their grids follow the Petkova–Schwartz convention, and reversing the columns, which turns it into the code's, takes cyclic permutations to cyclic permutations. `tests/test_aug_category.py` uses this as a check.

### Comparing Legendrian knots by their grids

`grid_equivalence.compare_legendrian_knots(grid_1, grid_2)` takes two knots, each given as a `GridDiagram` or a `PlatDiagram`, and answers `'same'`, `'different'` or `'undecided'` for the oriented Legendrian knots of their fronts. A plat is first converted to a grid and made smaller. It can prove that two knots are the same, and it can tell apart knots whose invariants all agree. It searches for moves between the grids and rests on two theorems in Dynnikov and Shastin's [arXiv:1810.06460v4](https://arxiv.org/abs/1810.06460v4), Theorems 4.1 and 4.2.

The first pair below is a knot of type $9_{42}$ and its reverse, which are the same (their Proposition 7.1). The second is two knots of type $9_{45}$, which are different (Proposition 7.4).

```python
>>> from legendrian_links.grid_diagrams import GridDiagram
>>> from legendrian_links.grid_equivalence import check_certificate, compare_legendrian_knots
>>> X, O = [8, 4, 3, 2, 5, 7, 6, 1], [2, 1, 7, 6, 8, 4, 3, 5]
>>> knot, reverse = GridDiagram.from_xo(X, O), GridDiagram.from_xo(O, X)
>>> comparison = compare_legendrian_knots(knot, reverse)
>>> comparison.answer, comparison.reason.value
('same', 'a chain of type I links joins the grids')
>>> check_certificate(knot, reverse, comparison)    # replays the moves, without a search
True
>>> knot_1 = GridDiagram.from_xo([2, 8, 9, 3, 5, 4, 6, 7, 1], [9, 1, 4, 7, 2, 8, 3, 5, 6])
>>> knot_2 = GridDiagram.from_xo([5, 8, 9, 4, 6, 1, 7, 2, 3], [9, 2, 7, 8, 3, 5, 4, 6, 1])
>>> compare_legendrian_knots(knot_1, knot_2, trivial_symmetry=True).answer
'different'
>>> compare_legendrian_knots(knot_1, knot_2).answer
'undecided'
```

Two plats work the same way. The next two are the knot of type $9_{42}$ above and its Legendrian mirror, which are different (Proposition 7.1). Here the program has to find further grids by itself, with `find_steps`:

```python
>>> import legendrian_links as ll
>>> plat_1 = ll.PlatDiagram(8, [1, 2, 3, 4, 2, 3, 5, 6, 0, 4, 1, 3, 0, 6, 4, 1, 0, 6, 5, 3, 2, 4, 3, 2, 1], lazy_disks=True)
>>> plat_2 = ll.PlatDiagram(8, [1, 2, 3, 4, 5, 6, 4, 5, 6, 2, 5, 3, 6, 0, 5, 2, 6, 5, 4, 6, 5, 4, 3, 2, 1], lazy_disks=True)
>>> compare_legendrian_knots(plat_1, plat_2, trivial_symmetry=True).answer
'undecided'
>>> comparison = compare_legendrian_knots(plat_1, plat_2, trivial_symmetry=True, find_steps=1)
>>> comparison.answer, check_certificate(plat_1, plat_2, comparison)
('different', True)
```

- **The assumption.** If tb or the rotation numbers differ, `'different'` needs no assumption, and neither does `'same'`. Any other `'different'` rests on Theorem 4.2 and needs `trivial_symmetry=True`. With it you state that the orientation-preserving symmetry group of the knot is trivial: only the identity keeps the orientations of both $S^3$ and the knot, up to isotopy. `compare_legendrian_knots` does not check this, and such a `'different'` can be wrong if it is not true. [Is the symmetry group trivial?](#is-the-symmetry-group-trivial) lists three ways to find out.
- **`'undecided'`** does not mean that the knots are the same, or that they are hard to tell apart. It means only that this search did not decide. `comparison.reason` says whether a limit was reached, or whether only the assumption is missing.
- **Options.** `max_stabilizations` (1) and `max_grids` (100,000) bound the search. `through=[...]` gives further grids or plats of the same knot as steps between the two.
- **`find_steps`** (0) is the number of rounds in which the program looks for such steps itself. From plats, `'different'` often needs it: of the 48 pairs that the tests take from the paper as different, 24 needed 1 or 2 rounds when given as plats. It can take much longer: `find_steps=2` took up to about 40 seconds on them.
  - With `find_steps=k`, a `'different'` that needs `trivial_symmetry=True` comes only after k rounds found no `'same'`. This does not check the assumption.
  - The search can miss grids that would decide. It keeps the size of the grids, so two knots whose plats were reduced to grids of different sizes can meet only through a link that the comparison finds without `find_steps`, or through a grid in `through`.
- **Orientation of plats.** A `PlatDiagram` orients its knot by its own rule, so one made with `from_grid` can be the reverse of the grid's knot. `orientation_flips=[True]` turns it around.
- **Reverse and Legendrian mirror.** For a grid, compare the knot with `GridDiagram.from_xo(O, X)` for its reverse, and with `GridDiagram.from_xo([n + 1 - x for x in reversed(X)], [n + 1 - o for o in reversed(O)])`, where `n = len(X)`, for its Legendrian mirror. Orientation counts everywhere.

It is for knots, not links. `aug_invariants.distinguishing_value` compares two knots by their augmentations instead (see [Homotopy of augmentations](#homotopy-of-augmentations)). The [code explanation](docs/code_explanation.md#27-comparing-legendrian-knots-by-grid-moves) has the definitions and the rules.

#### Seeing the steps

`move_steps.save_steps` writes the moves behind an answer to one HTML file, which a browser shows step by step. For the knot of type $9_{42}$ and its reverse from above:

```python
>>> from legendrian_links.move_steps import save_steps
>>> path = save_steps('steps.html', knot, reverse, compare_legendrian_knots(knot, reverse))
```

It takes the two diagrams and the answer of `compare_legendrian_knots`, `compare_transverse_knots` or `compare_transverse_links`. The file works without a network. If it is there already, `save_steps` raises `FileExistsError`, unless you set `overwrite=True`.

- **What the page shows.** The page has a list of the moves and, for each move, the grid or the braid before and after it with a short explanation. Grids can also be drawn as Legendrian fronts, and a click on an edge of a grid follows it through all steps. If a plat was given, or a braid that the program shortened, the first page says so and shows what the moves start from. For grids, the grid that the moves lead to stays beside each step.
- **What comes before the first move.** A plat is shown next to the grid that the program makes of it, with the same number at the same crossing. For transverse knots, the page also shows the steps that make this grid smaller, and how a grid becomes a braid, with a block for the crossings of each column. Links have none of these parts, and the shortening of a braid is only told in words.
- **Which answers have moves.** These are `'same'`, `'different'` by Theorem 4.2, and `'different'` by a negative flype. An answer `'undecided'` has no moves to show, and neither has a `'different'` by numbers or by knot types. For these `save_steps` raises `ValueError`.
- **What the page does not prove.** `save_steps` checks every move again before it writes the page. For `'same'`, these moves are the proof, together with the theorems that the page names. For a `'different'`, the moves alone are not a proof: it also rests on the theorem that the page names. With Theorem 4.2 it rests on your statement `trivial_symmetry=True` too. The page repeats this statement, but nothing in it shows that the symmetry group is trivial.

For `'different'` by Theorem 4.2, the moves lead to two further grids, A and B. The first page shows them with the plan, and the last page says why the knots are then different. The two plats of type $9_{42}$ above are such a pair. They have the same tb, rotation number and ruling polynomials, so these do not tell them apart:

```python
>>> comparison = compare_legendrian_knots(plat_1, plat_2, trivial_symmetry=True, find_steps=1)
>>> path = save_steps('different.html', plat_1, plat_2, comparison, title='A knot of type 9_42 and its Legendrian mirror')
```

`move_steps.describe_steps(first, second, comparison)` returns the same steps as Python objects. The web app shows the same page for two knots when its search finds moves (see [Comparing links](#comparing-links)).

`move_steps.save_stabilization` writes such a page for a `'yes'` of `decide_stabilization` (see [Transverse knots and augmentation numbers](#transverse-knots-and-augmentation-numbers)):

```python
>>> from legendrian_links.move_steps import save_stabilization
>>> from legendrian_links.transverse import Braid, decide_stabilization
>>> braid = Braid(4, [2, 1, -2, 3, 2, -1, -3])
>>> path = save_stabilization('stabilization.html', braid, decide_stabilization(braid))
```

The last step removes the last strand with its one crossing $\sigma_n^{-1}$. It is not a transverse isotopy, and the page says so: it undoes the stabilization, and the self-linking number goes up by 2. `'no'` and `'undecided'` have no moves, and `save_stabilization` raises `ValueError` for them.

#### Is the symmetry group trivial?

There are three ways to find out whether you can pass `trivial_symmetry=True`.

**1. The test in this package.** `symmetry_test.trivial_symmetry_test` answers `'trivial'` or `'undecided'`. It uses the Alexander polynomial to exclude every period and every free period of the knot, as Dynnikov and Shastin do in their Proposition 6.2, and you have to know that the knot is hyperbolic. For $9_{42}$:

```python
>>> from legendrian_links.knot_diagrams import alexander_polynomial, planar_diagram_code
>>> from legendrian_links.symmetry_test import trivial_symmetry_test
>>> alexander_polynomial(knot)    # {power: coefficient}
{0: -1, 1: 2, 2: -1, 3: 2, 4: -1}
>>> trivial_symmetry_test(knot).reason.name
'NOT_KNOWN_HYPERBOLIC'
>>> trivial_symmetry_test(knot, hyperbolic=True).answer
'trivial'
```

- **`'undecided'`** says nothing about the group. It is common, mostly because the polynomial allows a period 2. That happens for $10_{128}$, whose group is trivial. `reason` says which step ended the test.
- **`hyperbolic=True`** is your statement, and `'trivial'` can be wrong if it is not true. Run the test without it first: if the reason is not `NOT_KNOWN_HYPERBOLIC`, it would not help.
- **How to know that the knot is hyperbolic.** `angle_structures.angle_structure` proves it from a triangulation of the complement of the knot (Casson's theorem, [arXiv:1004.0440v2](https://arxiv.org/abs/1004.0440v2), Theorem 1.1). This package makes no triangulations, but [SnapPy](https://snappy.computop.org) does. It is a separate program, which this package neither uses nor installs (`pip install snappy`; Sage is not needed). `planar_diagram_code` gives it exactly your knot:

```python
import snappy
from legendrian_links.angle_structures import angle_structure
from legendrian_links.knot_diagrams import planar_diagram_code
from legendrian_links.symmetry_test import trivial_symmetry_test

exterior = snappy.Link(planar_diagram_code(knot)).exterior()
edges = exterior.gluing_equations()[:-2]     # the last two rows are for the cusp
hyperbolic = angle_structure([[int(x) for x in row] for row in edges]) is not None
print(trivial_symmetry_test(knot, hyperbolic=hyperbolic).answer)
```

For $9_{42}$, SnapPy 3.3.2 gives five tetrahedra, which have an angle structure. If `angle_structure` finds none, that proves nothing: `exterior.randomize()` gives another triangulation to try. A `'trivial'` found this way is a proof by the cited theorems, up to one thing: SnapPy has to triangulate the complement correctly. That step uses no rounding.

**2. A published source.**

- The group is trivial for $9_{42}$, $9_{43}$, $9_{44}$, $9_{45}$, $10_{128}$ and $10_{160}$: Dynnikov and Shastin, Proposition 6.1, which gives the source for each (Sakuma, Boileau and Zimmermann, Lüdicke, Hartley).
- [KnotInfo](https://knotinfo.org) lists full symmetry groups, which also count the symmetries that reverse an orientation. For a reversible chiral knot, the full group D1 (order 2) means that the group needed here is trivial. Its values [come from Knotscape](https://knotinfo.org/descriptions/full_symmetry_group.html), which uses SnapPea, so they are numerical.

**3. SnapPy's symmetry group, for hyperbolic knots.** It also answers where the test stays `'undecided'`, but it is numerical and not a proof.

```python
import snappy

def preserving_both(M):
    """The number of symmetries that keep both orientations, or None. 1 means trivial."""
    if M.solution_type() != "all tetrahedra positively oriented":
        return None
    S = M.symmetry_group()
    if not S.is_full_group():
        return None
    maps = [f.cusp_maps()[0] for f in S.isometries()]
    return sum([m[0, 0], m[0, 1], m[1, 0], m[1, 1]] == [1, 0, 0, 1] for m in maps)
```

- `M` is the `exterior` from above, or `snappy.Manifold('9_42')`. In SnapPy 3.3.2 the result is 1 for $9_{42}$, 2 for $4_1$ and `None` for the trefoil $3_1$. `None` means no answer, as for torus knots and satellites.
- `S.order()` is not the answer. It is 2 for $9_{42}$, because the group also holds the reversal.
- SnapPy documents `symmetry_group`, `is_full_group` and `isometries`, but not `cusp_maps`.
- SnapPy can certify the canonical triangulation with `canonical_retriangulation(verified=True)`, and `isomorphisms_to` then lists all isometries. This needs Sage. Dunfield, Hoffman and Licata explain why it is a proof ([arXiv:1407.7827v3](https://arxiv.org/abs/1407.7827v3), Section 3).
- Names of knots differ between tables, so `planar_diagram_code` is safer than a name. The mirror image does not matter, as it has the same group.

The [code explanation](docs/code_explanation.md#28-testing-for-a-trivial-symmetry-group) has the steps of the test and their sources.

### Lagrangian cobordisms between Legendrian knots

`cobordisms.cobordism_test(bottom, top)` looks for a published reason why there is no exact Lagrangian cobordism from the Legendrian knot `bottom` up to the Legendrian knot `top`. A cobordism is here a surface in the symplectization of $\mathbb{R}^3$ that is exact Lagrangian, connected and orientable, has Maslov number 0, and is a cylinder over `bottom` far down and over `top` far up. Both knots are plats in $\mathbb{R}^3$ with rotation number 0.

- **If it finds a reason,** there is no such cobordism, by the theorem behind the test.
- **If it finds none,** that says nothing: it does not mean that a cobordism exists.
- **The order of the knots matters.** A cobordism from one knot up to another need not give one in the other direction.

Two examples from Pan's paper ([arXiv:1606.05884v2](https://arxiv.org/abs/1606.05884v2)). There is no cobordism from $6_1$ up to $4_1$ (Proposition 5.7):

```python
>>> from legendrian_links import PlatDiagram
>>> from legendrian_links.cobordisms import cobordism_test
>>> knot_6_1 = PlatDiagram(4, [1, 2, 2, 0, 0, 0, 0, 1, 1])
>>> knot_4_1 = PlatDiagram(4, [1, 2, 2, 0, 0, 1, 1])
>>> result = cobordism_test(knot_6_1, knot_4_1)
>>> result.obstruction.name, result.genus, result.p, result.homology, result.class_counts
('HOMOLOGY', 1, 2, {-1: 2, 1: 3}, (1, 0))
```

A cobordism would have genus 1. Over $\mathbb{F}_2$, $6_1$ has one class of augmentations with linearized homology of dimension 2 in degree -1 and 3 in degree 1. $4_1$ would need a class with the same dimensions and 2 more in degree 0, and it has none.

There is a cobordism from the unknot up to $m(9_{46})$, but none back (proof of Theorem 5.19). This knot is `K9_46` in `links.json`:

```python
>>> unknot = PlatDiagram(2, [])
>>> m9_46 = PlatDiagram(8, [1, 3, 5, 2, 4, 2, 3, 4, 4, 5, 1, 2, 3, 0, 1])
>>> result = cobordism_test(m9_46, unknot)
>>> result.obstruction.name, result.q
('RULINGS', 2)
>>> print(cobordism_test(unknot, m9_46).obstruction)
None
```

Each test checks a condition that holds whenever there is such a cobordism. If the condition fails, that is the reason. The tests run in this order, and the first one that finds a reason ends the function:

1. **`TB`**: $tb$ of the top knot is at least $tb$ of the bottom knot. Half the difference is the genus $g$ of a cobordism.
2. **`ALEXANDER`**, only for $g = 0$: the product of the Alexander polynomials is $f(t) f(1/t)$ up to a sign and a power of $t$, as for concordant knots.
3. **`RULINGS`**: an inequality between the graded ruling polynomials, for every prime power $q$.
4. **`HOMOLOGY`**: the top knot has enough homotopy classes of augmentations over $\mathbb{F}_p$ with each linearized homology that is needed.
5. **`PAIRS`**: for every two classes of the bottom knot, the top knot has two classes with matching dimensions of $H^* \mathrm{Hom}_+$.

`HOMOLOGY` and `PAIRS` use the field $\mathbb{F}_p$ for each $p$ in `primes`, by default only $p = 2$. They are skipped if either knot has more than `max_augmentations=20_000` augmentations, and `PAIRS` also if either knot has more than `max_classes=100` classes. `result.tested` lists the tests that were done, and `result.skipped` those that a limit left out, with the reason. The [code explanation](docs/code_explanation.md#74-obstructions-to-lagrangian-cobordisms) has the theorems and their sources.

### Transverse knots and augmentation numbers

`transverse.py` describes transverse knots in the standard contact $\mathbb{R}^3$ by braids, computes the augmentation numbers of their transverse homology (L. Ng, [arXiv:1010.0451v2](https://arxiv.org/abs/1010.0451v2)), and uses them to tell two transverse knots apart. It can also show that two transverse knots are the same, by a conjugation of their braids or by a chain of braid moves. For closed 3-braids it also uses their classification. It can also try to decide whether a transverse knot is a transverse stabilization. A browser can show the moves behind these answers step by step, and for comparisons also those of links (see [Seeing the steps](#seeing-the-steps)).

`Braid(n_strands, word)` is a braid whose closure is the transverse knot: the letter `k` is the generator $\sigma_k$ and `-k` its inverse, read from left to right. For a prime $p$ and nonzero $\lambda$ and $\mu$ in $\mathbb{F}_p$, the augmentation number is the number of ring maps from the degree 0 transverse homology (hat version) to $\mathbb{F}_p$ with these values. If two transverse knots have different numbers, they are not transversely isotopic.

These two braids for $m(7_2)$ from Ng's table (p. 31) have the same self-linking number, but the numbers 0 and 5 at $p = 3$, $\lambda = 2$, $\mu = 1$:

```python
>>> from legendrian_links.transverse import Braid, augmentation_number, compare_transverse_knots
>>> first = Braid(4, [3, 3, -2, 3, 2, 1, 1, 2, -1])
>>> second = Braid(4, [3, 3, -2, 3, 2, -1, 2, 1, 1])
>>> first.self_linking, second.self_linking
(1, 1)
>>> augmentation_number(first, 3, 2, 1), augmentation_number(second, 3, 2, 1)
(0, 5)
>>> result = compare_transverse_knots(first, second)
>>> result.verdict, (result.p, result.lam, result.mu), result.numbers
('different', (3, 2, 1), (0, 5))
```

**From a grid or a plat.** `compare_transverse_knots` also takes a `GridDiagram` or a `PlatDiagram`, which stands for the positive transverse pushoff of its Legendrian knot. `transverse_pushoff(diagram)` returns a braid of it. These are the grids of the same two knots in Ng's table:

```python
>>> from legendrian_links.grid_diagrams import GridDiagram
>>> from legendrian_links.transverse import transverse_pushoff
>>> grid_1 = GridDiagram.from_xo([6, 4, 9, 8, 1, 7, 3, 2, 5], [9, 8, 7, 5, 6, 2, 1, 4, 3])
>>> grid_2 = GridDiagram.from_xo([6, 4, 9, 8, 2, 7, 1, 5, 3], [9, 8, 7, 5, 6, 3, 4, 2, 1])
>>> transverse_pushoff(grid_1).self_linking
1
>>> compare_transverse_knots(grid_1, grid_2).verdict
'different'
```

**Conjugate braids.** Conjugate braids have the same transverse closure. So before the numbers, the comparison asks whether the two braids, made shorter first, are conjugate. It asks this only if they have the same number of strands. The first braid and the pushoff of the first grid above are the same transverse knot:

```python
>>> from legendrian_links.transverse import same_braid
>>> result = compare_transverse_knots(first, grid_1)
>>> result.verdict, result.reason.value
('same', 'the shortened braids are conjugate')
>>> answer = result.conjugacy
>>> answer.by
Braid(n_strands=4, word=(3, 2, 1, 3, 2, 3, 3))
>>> back = [-k for k in reversed(answer.by.word)]
>>> same_braid(Braid(4, [*back, *answer.first.word, *answer.by.word]), answer.second)
True
```

`answer.first` and `answer.second` are the two shortened braids, and `answer.by` is a braid $b$ with $b^{-1} \cdot$ first $\cdot\, b$ = second. The program checks this before it answers, and the last lines check it again: `same_braid` decides whether two words are the same braid. `braid_conjugacy(first, second)` asks the question for any two braids on the same number of strands, and answers `'conjugate'`, `'not conjugate'` or `'undecided'`.

**Braid moves.** Braids that are not conjugate, or that have different numbers of strands, can still give the same transverse knot. If the numbers show no difference, the comparison looks for a chain of steps from one shortened braid to the other. Each step is a conjugation, a positive stabilization ($B$ on $n$ strands becomes $B\sigma_n$ on $n + 1$ strands) or the inverse of one, a destabilization. All of these are transverse isotopies of the closure (L. Ng and D. Thurston, [arXiv:0812.3665v2](https://arxiv.org/abs/0812.3665v2), Proposition 4). Ng's table (p. 31) gives this braid and this grid for the same transverse knot of type $9_{44}$. Their shortened braids are not conjugate, but a chain leads from one to the other:

```python
>>> from legendrian_links.transverse import check_braid_moves
>>> braid = Braid(4, [-3, 1, 2, -3, -2, 3, 1, -2, -3])
>>> grid = GridDiagram.from_xo([5, 8, 9, 2, 6, 1, 7, 4, 3], [9, 1, 4, 7, 8, 5, 3, 2, 6])
>>> result = compare_transverse_knots(braid, grid)
>>> result.verdict, result.reason.name, result.conjugacy.verdict
('same', 'BRAID_MOVES', 'not conjugate')
>>> [(move.kind, move.braid.n_strands) for move in result.moves]
[('conjugation', 4), ('stabilization', 5), ('conjugation', 5), ('destabilization', 4), ('conjugation', 4)]
>>> check_braid_moves(braid.shortened(), transverse_pushoff(grid).shortened(), result.moves)
True
```

Each `move` has its `kind`, the `braid` after the step and, for a conjugation, the braid `by` that conjugates. `check_braid_moves(first, second, moves)` replays a chain step by step without any search. The program also does this before it answers. `find_braid_moves(first, second)` looks for a chain between any two braids, and returns it or `None`. The search is not complete, so `None` proves nothing.

**Closed 3-braids.** If neither the numbers nor the search for a chain decide, and both shortened braids have at most 3 strands, the comparison uses the classification of closed 3-braids (J. Birman and W. Menasco, [arXiv:0802.1072v2](https://arxiv.org/abs/0802.1072v2), Theorems 1 and 3). A *flype* leads from $\sigma_1^u\sigma_2^v\sigma_1^w\sigma_2^e$ to $\sigma_1^w\sigma_2^v\sigma_1^u\sigma_2^e$, and it is positive for $e = 1$ and negative for $e = -1$. A knot type of braid index 3 has at most two conjugacy classes of 3-braids, and if there are two, a flype joins them. A positive flype is a transverse isotopy. If only negative flypes join the two classes, the knots have the same type but are different transverse knots. The program finds the flypes of a braid with Table II of the paper. This is the first pair of Table III of that paper:

```python
>>> first, second = Braid(3, [1, 1, 1, -2, -2, 1, 1, -2]), Braid(3, [1, 1, -2, -2, 1, 1, 1, -2])
>>> result = compare_transverse_knots(first, second)
>>> result.verdict, result.reason.name
('different', 'NEGATIVE_FLYPE')
>>> result.three_braids.flype.form
FlypeForm(u=3, v=-2, w=2, e=-1)
```

`result.three_braids` has the details. Its `flype` has the numbers $u, v, w, e$ and the braids `first_by` and `second_by`, which conjugate `result.three_braids.first` and `result.three_braids.second` to the two sides of the flype. These are the shortened braids, put on 3 strands by positive stabilizations if they have fewer. The program checks these two conjugations. That the knots are different rests on the published theorems, and not on a number that differs. If no flype joins the classes of two braids that are not conjugate, the reason is `'KNOT_TYPES'`: the oriented knot types are different, so a knot and its reverse can differ here. `compare_closed_3_braids(first, second)` asks the question directly, for two knots with the same self-linking number.

- **`'same'`** means that the transverse knots are transversely isotopic. `result.reason` says whether a conjugation or a chain of moves shows it. If both are pushoffs, the oriented Legendrian knots become Legendrian isotopic after enough negative stabilizations of both. They need not be Legendrian isotopic themselves.
- **`'different'`** means that the transverse knots are different. If both are pushoffs, the oriented Legendrian knots are different too. If the self-linking numbers or the augmentation numbers show it, this says nothing about the knot types. For `'NEGATIVE_FLYPE'` the knot types are the same, and for `'KNOT_TYPES'` they are different.
- **`'undecided'`** means that neither was shown. Equal numbers prove nothing, braids that are not conjugate can still give the same transverse knot, and the search for a chain can miss one. For two knots whose shortened braids have at most 3 strands the answer is `'undecided'` only if a search for the closed 3-braids reaches `max_conjugacy_steps`. A transverse knot and its transverse mirror (`Braid.mirror()`) always have the same numbers, so the numbers never tell them apart. In this program they can be `'different'` only by the classification of closed 3-braids, as in the example above, where the second knot is the transverse mirror of the first. Negative stabilizations of a Legendrian knot do not change its pushoff, so no answer can depend on them.
- **Orientation of plats.** Reversing a Legendrian knot can change its pushoff. A `PlatDiagram` orients its knot by its own rule, so one made with `from_grid` can be the reverse of the grid's knot, and then the grid and its own plat can be `'different'`. `orientation_flips=[True]` turns the plat's knot around.
- **The limit.** `max_steps` (5,000,000) limits the work for each number, which is up to about 5 seconds and 270 MB of memory in our measurements. `augmentation_number` raises `StepLimitError` if a number needs more. The comparison leaves it out and lists its `(p, lam, mu)` in `result.left_out`. Numbers after the first difference are not tried, so they are not listed.
- **The limit for conjugations.** `max_conjugacy_steps` (100,000) limits each search for a conjugation. When it is reached, the comparison goes on with the numbers. It also limits each search for closed 3-braids. In our measurements the pushoffs of 8 knots and 72 links from the atlases in this repository and of the 20 grids in Ng's table, on up to 6 strands, needed at most 434 steps and about 0.01 seconds. Random braids with 14 to 22 letters reached the limit only on 8 or more strands, after up to about 7 seconds.
- **The limit for braid moves.** `max_move_steps` (100,000) limits the search for a chain, for each of the two braids. A search that finds none takes the longest. In our measurements it took up to about 2 seconds for each braid for the pushoffs of 8 knots and 92 links from the atlases in this repository and of the 20 grids in Ng's table, on up to 6 strands. For 30 random braids with 14 to 22 letters, on up to 10 strands, it took up to about 2.5 seconds for each braid. The whole program used up to about 110 MB of memory.
- **Options.** `primes=(2, 3)` are the primes to use, from the smallest on. If there is a conjugation, or a chain that the search finds, the answer is `'same'` for all `primes`.

**Is it a stabilization?** `decide_stabilization` tries to decide whether a transverse knot is the transverse stabilization of another one. It takes a `Braid`, a `GridDiagram` or a `PlatDiagram`:

```python
>>> from legendrian_links.transverse import decide_stabilization
>>> knot, trefoil = Braid(4, [1, 1, -2, -3, 1]), Braid(2, [1, 1, 1])
>>> result = decide_stabilization(knot)
>>> result.verdict, result.smaller
('yes', Braid(n_strands=3, word=(1, 1, 1, -2)))
>>> [(move.kind, move.braid.word) for move in result.moves]
[('conjugation', (1, 1, 1, -2, -3))]
>>> result = decide_stabilization(trefoil)
>>> result.verdict, (result.p, result.lam, result.mu), result.number
('no', (5, 1, 2), 1)
>>> decide_stabilization(trefoil, primes=(3,)).verdict
'undecided'
```

- **`'yes'`** comes with a braid $B$ on $n$ strands, `result.smaller`, and a chain of braid moves from the shortened braid to $B\sigma_n^{-1}$. The knot is the transverse stabilization of the closure of $B$ (Ng and Thurston, Propositions 3 and 4). The answer does not say that this is the only such knot.
- **`'no'`** comes with an augmentation number that is not 0 at a $\mu \neq -1$. For a stabilized transverse knot all these numbers are 0 (Ng, footnote 4 on p. 29). The reason: such a knot is the closure of a braid $B\sigma_n^{-1}$, and there one of the relations is $-1 - \mu = 0$. So a ring map to $\mathbb{F}_p$ must send $\mu$ to $-1$.
- **`'undecided'`** proves nothing: not that the knot is a stabilization, and not that it is not one. The search for a chain is not complete, and all numbers at $\mu \neq -1$ for the given primes can be 0 for a knot that is not a stabilization. The trefoil above, `Braid(2, (1, 1, 1))`, is an example over $\mathbb{F}_3$.
- **Legendrian knots.** For a grid or a plat the answer is about the pushoff. A positive Legendrian stabilization becomes the transverse stabilization, and a negative one does not change the pushoff. So `'no'` shows that the oriented Legendrian knot is not a positive stabilization, but it can still be a negative one. `'yes'` does not say that the Legendrian knot itself is a stabilization. The orientation counts.
- **Options.** `primes=(3, 5)` are the primes to use. 2 is refused, since the only $\mu$ in $\mathbb{F}_2$ is $1 = -1$. `max_steps` and `max_move_steps` are limits as above, and `result.left_out` lists the numbers that `max_steps` left out. With the default primes up to 14 numbers are computed. For two braids on 4 strands from Ng's table that stay `'undecided'`, this took 10 to 13 seconds each in our measurements.

**Links.** The functions above are for knots, except `same_braid`, `braid_conjugacy`, `find_braid_moves` and `check_braid_moves`, which also take braids whose closures are links. `transverse_links.py` has the same for transverse links, with one $\lambda$ and one $\mu$ for each component (T. Ekholm, J. Etnyre, L. Ng and M. Sullivan, [arXiv:1010.0450v2](https://arxiv.org/abs/1010.0450v2)). The values of $\lambda$ and $\mu$ are in the convention used for knots above, applied to each component, and not in the convention of that paper. The step for closed 3-braids is only for knots, so for a knot `compare_transverse_knots` can decide more than `compare_transverse_links`. The components of the closure of a braid are numbered from 0 by their first strands, from the top at the left edge. `Braid.strand_components` has the component of each strand, `Braid.self_linking_numbers` the self-linking number of each component, and `Braid.linking_number(a, b)` the linking number of two of them.

These are the unlink of two components and the Whitehead link. In both, each component has self-linking number $-1$ and the linking number is 0:

```python
>>> from legendrian_links.transverse_links import compare_transverse_links, link_augmentation_number
>>> unlink, whitehead = Braid(2), Braid(3, [1, -2, 1, -2, 1])
>>> whitehead.strand_components, whitehead.self_linking_numbers, whitehead.linking_number(0, 1)
((0, 1, 1), (-1, -1), 0)
>>> link_augmentation_number(whitehead, p=3, lams=(1, 2), mus=(1, 2))    # one value for each component
2
>>> result = compare_transverse_links(unlink, whitehead)
>>> result.verdict
'different'
>>> for removed in result.removed:
...     print(removed.order, removed.p, removed.lams, removed.mus, removed.numbers)
(0, 1) 2 (1, 1) (1, 1) (0, 1)
(1, 0) 2 (1, 1) (1, 1) (0, 1)
```

These two are different as topological links too. The example only shows how the functions are used.

- **Orders of the components.** The components of two links can correspond in several ways. `compare_transverse_links` finds every order in which the self-linking and linking numbers agree, and looks for an augmentation number that excludes it. In `removed.order`, entry `i` is the component of the second link for component `i` of the first one. `removed.lams` and `removed.mus` belong to the components of the first link, and `removed.numbers` has the number of the first link and then that of the second. The answer is `'different'` only if no order is left. It does not say whether the two are the same as topological links. If both are pushoffs and the answer is `'different'`, the oriented Legendrian links are different too.
- **`'same'`** means that the shortened braids are conjugate, or that a chain of braid moves leads from one to the other, as for knots. `check_braid_moves(*result.braids, result.moves)` checks a chain. `result.order` then says which component goes to which, as the conjugation or the chain gives it: entry `i` is the component of the second link for component `i` of the first one. Other orders can be possible too.
- **`'undecided'`** means that neither was shown. Equal numbers prove nothing, braids that are not conjugate can still give the same transverse link, and the search for a chain can miss one.
- **Shortened braids.** Both braids are shortened first, which can change the numbering of the components. All component numbers in the result are those of `result.braids`.
- **Grids and plats.** `compare_transverse_links` also takes a `GridDiagram` or a `PlatDiagram` of a Legendrian link, and `transverse_link_pushoff(diagram)` returns a braid of its positive transverse pushoff. The orientation of each component counts. For a plat, `orientation_flips` has one entry for each component.
- **All numbers.** `link_augmentation_numbers(braid, p)` returns them as `{(lams, mus): number}`. For $r$ components there are $(p-1)^{2r}$ of them: over $\mathbb{F}_3$, 16 for two components and 64 for three.
- **Time and memory.** We took every 10th of the 215 two-component links of the atlas and computed all numbers of its pushoff over $\mathbb{F}_3$. For 20 of these 22 links that took at most about 6 seconds, and for 16 of them less than 1 second. For the other two every number needs more than `max_steps`. Four braids with 5 strands and 11 letters took 2 to 13 seconds. The whole program used up to 82 MB of memory.
- **The limit.** `max_steps` (5,000,000) limits the work for each number, and `result.left_out` lists the numbers that it left out, separately for each link. It can take a while to find that every number of a link is out of reach: 49 seconds for the 16 numbers of the pushoff of the atlas link `m(L9n10)_1` over $\mathbb{F}_3$. Over $\mathbb{F}_5$ many numbers on 5 strands reach the default limit. A larger `max_steps` can bring some of them within reach.

Neither module takes diagrams with 1-handles. The code explanation has the definitions, the conventions and the sources, for [knots](docs/code_explanation.md#29-transverse-knots-braids-and-augmentation-numbers) and for [links](docs/code_explanation.md#210-transverse-links).

### Poincaré polynomials and spectral sequences

`ChainComplex` and `SpectralSequence` have `poincare_poly()` methods, which `DGA` uses for (bi)linearized homologies. For a plain chain complex, `DGA` finds the same ranks without sympy matrices: `DGA.bilin_poincare_poly` for one pair of augmentations, by sparse integer elimination, and `DGA.set_all_bilin` for all pairs, many at a time with NumPy (`algebra/bilinearized.py`).

With `coeff_mod=0`, both count dimensions over $\mathbb{Q}$ with exact arithmetic. `ChainComplex` takes fractions as coefficients. `SpectralSequence` takes only integers, and raises `ValueError` for others.

**Chain complexes:**

$$P(q) = \sum_k \dim(H_k)\, q^k.$$

**Spectral sequences:**

$$P^{spec}(r, p, q) = \sum \dim\left(E^{page}_{filt, deg}\right) r^{page - 1} p^{filt} q^{deg}$$

where

- `page >= 1` is the page number;
- `filt` is the filtration level of a generator (`filtration_levels` below), so here $p$ marks the filtration, not the prime of `coeff_mod`;
- `deg` is the homological degree.

Page 1 is the homology of the part of the differential that preserves the filtration. The differential on page `page` lowers the filtration by `page`:

$$E^{page}_{filt, deg} \longrightarrow E^{page}_{filt - page, deg-1}.$$

This is the usual convention for an increasing filtration, except that the second index is the total degree. In Serre's indexing, $E_{p,q}$ has $q = \mathrm{deg} - \mathrm{filt}$, and $d_r$ maps $E^r_{p,q}$ to $E^r_{p-r,q+r-1}$. Pages are computed up to the length of the filtration, so the coefficient of the last power of `r` is the homology of the whole complex.

#### Example: the Morse homology of a heart-shaped sphere

`SpectralSequence` takes filtered, $\mathbb{Z}$-graded chain complexes (`grading_mod = 0`). Here it is the Morse complex of a heart-shaped sphere. In the picture, dots are critical points and thick lines are Morse trajectories (the dotted one runs on the back). The thin closed curve is the sphere's outline, and the horizontal lines separate the filtration levels p = 1 to 4, labeled on the left.

<img src="docs/figures/heart_sphere.svg" width="60%" alt="A heart-shaped sphere with four critical points, one in each filtration level: w (p = 4, degree 2), x (p = 3, degree 2), y (p = 2, degree 1) and z (p = 1, degree 0). Thick lines are the Morse trajectories, one from w to y, one from x to y and two from y to z (one on the back, dotted); a thin curve is the outline, and horizontal lines separate the levels p = 1 to 4">

```python
import sympy
from legendrian_links import algebra

w, x, y, z = sympy.symbols('w,x,y,z')
gradings = {w: 2, x: 2, y: 1, z: 0}
differentials = {
    w: algebra.Differential(y, coeff_mod=2),
    x: algebra.Differential(y, coeff_mod=2),
    y: algebra.Differential(0, coeff_mod=2),
    z: algebra.Differential(0, coeff_mod=2)}
filtration_levels = {w: 4, x: 3, y: 2, z: 1}
specseq = algebra.SpectralSequence(
    gradings=gradings, differentials=differentials, filtration_levels=filtration_levels, coeff_mod=2)
p_poly = specseq.poincare_poly()
```

You can verify the result by hand, page by page:

![The pages of the heart-shaped sphere's spectral sequence, generators placed by filtration p across and degree q up. E1, the terms without r: all four generators, p + p²q + p³q² + p⁴q², and d1 maps x to y. E2, the coefficient of r: z and the class w + x remain, p + p⁴q²; d2 from w + x would land on y, which is gone, so it is zero. E3 = E4, the coefficients of r² and r³: still p + p⁴q², the homology 1 + q² of the sphere](docs/figures/heart_spectral_sequence.svg)

*The pages E1, E2 and E3 = E4 = E∞. The class at filtration 4 is the class of w, which `representatives()` gives as w + x.*

```python
p, q, r = sympy.symbols('p q r')
assert sympy.expand(p_poly - (p + (q * p**2) + (p**3 + p**4)*q**2 + (r + r**2 + r**3)*(p + (p**4)*(q**2)))) == 0
```

`specseq.representatives()` gives chains whose classes form a basis of each page. At `(k, filt, deg)` it lists chains `{generator: coefficient}`, one per unit of the coefficient of `r**k * p**filt * q**deg`. Here:

- `(3, 4, 2)` gives `[{w: 1, x: 1}]`, the class of the sphere;
- `(0, 2, 1)` gives `[{y: 1}]`, which the page-1 differential $d_1 x = y$ kills, so it is gone from page 2 (k = 1).

`DGA.bilin_spectral_representatives(aug_1, aug_2)` does the same for a bilinearized complex.

## Command line

The package installs two commands (`src/legendrian_links/cli.py`); `--help` lists their options. If they are missing, reinstall with `pip install -e ".[dev]"`.

- `legendrian-surgery`: contact homology after Legendrian surgery, and symplectic homology with `--sh` (see [Surgery contact homology](#surgery-contact-homology) and [Symplectic homology](#symplectic-homology)).
- `legendrian-atlas-scan`: for the two-component links of Chongchitmate and Ng's atlas, prints the number of graded augmentations over $\mathbb{Z}/2$ and the linearized polynomials for a range of shifts of the second component's Maslov potential (relative gradings). [docs/atlas_links.md](docs/atlas_links.md) reports on the results.

`scripts/` holds `pickled_run.py` (see [Saving and loading DGAs](#saving-and-loading-dgas)) and the two commands above under their old names.

## Conventions

### Indices and coordinates

- **Indices** of components, strands, handles and `t_j` start at 0, in the code and on the web page, including the handle numbers in the drawing's boxes. The cited papers count from 1.
- **x** names both a column and a vertical line. Column x is the strip between the lines x and x + 1, numbered from 0 at the left, as along the bottom of the drawing. Its chord, if any, is labeled `{x}`. The left edge is the line x = 0, and a column-0 segment ends on the line x = 1.
- **y** is a strand's position at the left edge: 0 at the top, increasing downwards, so `i < j` means strand `i` is above strand `j`.

### Where the chords come from

The chords are the crossings of the Lagrangian resolution (Ng, *Computable Legendrian invariants*, Topology 42 (2003), section 2). It has more crossings than the front:

- one for each front crossing;
- a half twist of n(n − 1)/2 crossings for each 1-handle with n strands;
- one for each right cusp.

<img src="docs/figures/unknot_resolution.svg" width="70%" alt="The standard unknot: its front, a closed curve with a left cusp and a right cusp, and its resolved diagram, a figure eight in columns x = 0 to 2 whose single crossing, chord {1}, comes from the right cusp; the base point t0 and orientation arrows are on the left loop">

The columns come in that order. Column 0 holds the left cusps and has no crossings. So the trefoil has 3 + 2 = 5 chords, the polyfillable link 7 + 3 = 10, and the [1-handle example](#drawing-conventions) 3 + 1 + 1 = 5.

### Maslov potentials

Each component's Maslov potential is even on strands oriented left to right and odd on the others. Crossing signs come from orientations and Leibniz signs from gradings, so $d^2 = 0$ over the integers needs this normalization.

<img src="docs/figures/trefoil_potentials.svg" width="80%" alt="The trefoil's resolved diagram with the Maslov potential written on every strand segment in columns x = 0 to 6: 0 and −2 on the segments oriented left to right, −1 on the others, changing by 1 at each cusp. Under each crossing is its grading: |{1}| = |{2}| = |{3}| = 0 and |{4}| = |{5}| = 1. At {4} the potentials 0 and −1 of its two strands are ringed, giving |{4}| = 0 − (−1) = 1">

### Signs

Orientation signs follow Figure 4 of [Etnyre and Ng's survey](https://arxiv.org/abs/1811.10966) (section 3.1). The figure shades the two quadrants on the left of the under-strand at a positive crossing and none at a negative one. A crossing is positive when its strands point the same way, which after the normalization above means even degree.

<img src="docs/figures/orientation_signs.svg" width="90%" alt="Three crossings, each with its four quadrants labeled by corner name and orientation sign. Both strands pointing right (even degree): the quadrants 'r' and 'd' have sign −1, 'l' and 'u' have +1. Both strands pointing left (even degree): 'l' and 'u' have −1, 'r' and 'd' have +1. Strands in opposite directions (odd degree): every quadrant has +1. In each case the −1 quadrants are the two on the left of the under-strand, which goes up from left to right">

*A disk's sign over $\mathbb{Z}$ is the product of the orientation signs at its corners. Only crossings of even degree have quadrants with sign −1: the two on the left of the under-strand.*

### t variables

The LCH DGA is defined over $\mathbb{Z}[t_0^{\pm 1}, \dots, t_{s-1}^{\pm 1}]$, with one variable `t_j` for each component `j`. The `t_j` commute with everything, as in [Ekholm and Ng](https://arxiv.org/abs/1307.8436) (section 2.4.A).

- **Base points.** Each component has one, on its topmost segment in column 0, at x = 1. For a component through a 1-handle this is the segment leaving the handle's left box, and the base point is outside the box. Column 0 has no crossings, so any point on that segment gives the same powers of t. The web page draws the base point as a dot labeled `t_j`, with an orientation arrow on its segment; the page's "Knots with classical invariants" table lists each `|t_j|`.
- **Powers of t.** A disk gets `t_j^n`, where `n` counts the passes of its counterclockwise boundary through the base point of component `j`: `+1` along the orientation, `-1` against. This is Etnyre and Ng's convention (survey, section 3.1); for their standard unknot we get their `d(a) = 1 + t^-1` exactly.
- **Grading.** `|t_j| = -2 rot` (`PlatDiagram.t_gradings`). This is how far the Maslov potential is off after one trip around the component, so it is defined with 1-handles too (see [Rotation numbers with 1-handles](#rotation-numbers-with-1-handles)). The potential jumps by that amount at the base point, which makes the differential homogeneous over $\mathbb{Z}$ even when `rot != 0`.
- **Moving the base point** replaces some generators `a` with `t^(+-1) a`.

<img src="docs/figures/t_power_disk.svg" width="100%" alt="Two disks of the trefoil with their counterclockwise boundaries drawn as arrows. Left, disk 0, from the positive corner {4} to the negative corner {3}: its boundary runs along the top segment of column 0 from right to left, through the base point t0 at x = 1, against the component's orientation, which runs left to right there. So the disk gets the factor t0^-1 and gives the term {3}/t0 of d{4}. Right, disk 3, from {5} to {3}: it meets column 0 only on the lower loop, which has no base point, so it gives the term −{3} of d{5} with no t0">

*Disk 0 passes the base point against the orientation, so its term in d{4} carries 1/t0. Disk 3 does not pass it.*

#### Values of t used for augmentations

Augmentations, bilinearized homology and cylinders are computed at `t_j = -1`. (Older results used `t_j = 1`; see [Changes that affect old results](#changes-that-affect-old-results).) The `DGA` argument `coefficient_subs` sets these values.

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

Leverson's paper on links (*Augmentations and rulings of Legendrian links in $\#^k(S^1\times S^2)$*, Pacific J. Math. 288 (2017), Theorem 1.1) explains this. Take a link with base points `t_1, ..., t_s`, numbered from 1 as in the paper. Every ρ-graded augmentation with ρ even ($\mathbb{Z}$-graded included) sends `t_1 ... t_s` to `(-1)^s`. The counts fit: every choice of `t` with augmentations has `t_0 t_1 = 1`. A choice with that product can still have none.

### Mirrors

- **`reverse_front`** (formerly `mirror`, which still works) applies `(x, y, z) -> (-x, -y, z)`, which reverses the order of the front crossings. This map is a rotation by 180° about the z-axis. A front shows no crossing information, which comes from the slopes, so the reversed front is the same knot turned around, not its mirror; a mirror needs a map that reverses orientation. The rotations about the z-axis are contactomorphisms in the rotationally symmetric model of the contact structure, so this map is contact isotopic to the identity, and the new diagram is Legendrian isotopic to the old one. So its invariants are the same, up to the choices the code reads off the diagram: the orientation of each component (which can flip the sign of rot) and the relative [Maslov potentials](#maslov-potentials) of a link's components (which its gradings depend on). Raw augmentation counts can also differ, since the generators' degrees change.
- **Ng's Legendrian mirror** is `(x, y, z) -> (x, -y, -z)`, which flips the front upside down. For a plat in $\mathbb{R}^3$, give it as `crossings` with each `c` replaced by `n_strands - 2 - c`.

## 1-handles

Legendrians in $\#^k(S^1\times S^2)$ are drawn in Gompf standard form with `k = num_one_handle` 1-handles. Some strands leave through the right side of a handle and return through its left side, instead of closing with cusps.

### Drawing conventions

- The 1-handle strands occupy the top `sum(num_strands_per_handle)` positions in consecutive blocks: handle 0 the first `num_strands_per_handle[0]`, handle 1 the next, and so on.
- The other `n_strands - sum(num_strands_per_handle)` strands close with cusps, so this number must be even. (`n_strands` counts all strands, and `crossings` may involve 1-handle strands.)
- In the front, each strand that leaves through the right side of a handle returns through its left side at the same height. The Lagrangian resolution inserts a [half twist](#where-the-chords-come-from) for each handle with more than one strand, so in the resolved diagram the strands are matched in reverse order: the top one on the right returns as the bottom one on the left.
- Each handle is drawn as a pair of boxes around its strands, one on each edge. The number inside is the handle's index, the last index of its generators: box 0 is handle 0, of the generators `C0_i_j_0`.

Example: `http://127.0.0.1:5000/?n_strands=4&crossings=1,1,1&num_one_handle=1&num_strands_per_handle=2&lch_signs=True` puts the top two strands through one 1-handle and closes the bottom two with cusps.

![The drawing for this example: the boxes labeled 0 (handle 0) at the left and right edges around strands 0 and 1, the base points t0 and t1 of the two components, the crossing at column 4 from the half twist, and the bottom two strands closed by cusps; tb and rot are shown as undefined](./src/legendrian_links/web/static/screenshot_one_handle.png)

<img src="docs/figures/one_handle_gompf.svg" width="100%" alt="The same example drawn from the code's data. Left, the front: strands 0 and 1 run from the box labeled 0 at the left edge to the box labeled 0 at the right edge, three crossings sit between strands 1 and 2, and strands 2 and 3 close with cusps. Right, the resolved diagram: the base points t0 and t1, the crossings {1}, {2}, {3}, the half twist crossing {4} between the two handle strands, the right cusp crossing {5}, and a yellow disk from its positive corner at {4} into the right box, labeled C0_0_1_0, one of the 4 terms of the differential of {4}">

*Left: the front you type, with the handle strands leaving through the right box and returning through the left box. Right: the resolved diagram, where the half twist `{4}` reverses the order of the handle strands. A disk can end inside a handle; its word then contains a handle generator such as `C0_0_1_0`.*

### What is and is not computed

- Augmentations and (bi)linearized homology are computed (see [Augmentations with 1-handles](#augmentations-with-1-handles)).
- The PDA is not: `set_rsft` raises `NotImplementedError`, and the web page shows a note instead.
- Rulings work for every ρ (Leverson, Theorem 1.3), but only $\mathbb{Z}$-graded augmentations are found. Mod an even ρ, every level of [internal generators](#internal-generators-cp_i_j_l-and-truncation) adds generators of degree 0, so the truncated search would not be exact. Etgü and Lekili's finite model would fix this (see the [to do list](#features)).

### Rotation numbers with 1-handles

- **Classical tb, rot and linking matrix** are shown as undefined. They are well defined only for null-homologous components, and counting crossings and cusps as in $\mathbb{R}^3$ gives wrong values in general.
- **Gompf's rotation number** is defined: `PlatDiagram.rotation_number_with_handles` computes it from cusp counts. Symplectic homology needs it to be 0 on every component.
- **`|t_j| = -2 rot`** comes from the Maslov potential's monodromy, which is also defined with handles.

### Handle generators `C0_i_j_l`

The LCH DGA includes generators `C0_i_j_l`, the `c^0_{ij;l}` of [Ekholm and Ng](https://arxiv.org/abs/1307.8436), one for each 1-handle `l` and each pair of its strands `i < j` (strand positions `y`, as in [Indices and coordinates](#indices-and-coordinates)).

- A disk cannot pass through a 1-handle, but can end in one between strands `i` and `j`, contributing `C0_i_j_l` to its word.
- They do not commute. `C0_i_j_l` sits where the disk meets the handle, in counterclockwise order with the other corners, possibly mid-word.
- Grading: `|C0_i_j_l| = m(i) - m(j) - 1`, where `m` is the Maslov potential.

The Maslov potential is normalized as in [Maslov potentials](#maslov-potentials); on 1-handle strands this is Ekholm and Ng's parity.

### Internal generators `Cp_i_j_l` and truncation

Each 1-handle also has internal generators `Cp_i_j_l` (the `c^p_{ij;l}`) for `p >= 1` and all strands `i, j`, with grading `|Cp_i_j_l| = 2p - 1 + m(i) - m(j)`. They never appear in differentials of crossings.

With `s_i = (-1)^{m(i)}` and `C0_i_j_l = 0` for `i >= j`, the internal differentials are as follows. The handle index `l` is dropped, since they hold for each handle separately.

```
d(C0_i_j) = sum_m s_i s_m C0_i_m C0_m_j
d(C1_i_j) = delta_ij + sum_m s_i s_m (C0_i_m C1_m_j + C1_i_m C0_m_j)
d(Cp_i_j) = sum_{q=0}^{p} sum_m s_i s_m Cq_i_m C(p-q)_m_j    for p >= 2
```

There are infinitely many, so we keep `p <= P`. This is a sub-DGA, since `d(Cp)` only involves `Cq` with `q <= p`.

- `P` is the smallest level that includes every generator of degree at most `handle_max_degree` (a `PlatDiagram` argument, default 1).
- Augmentations need only degrees 0 and 1.
- Homology in degree `d` needs `handle_max_degree >= d + 1`, since generators just above the cutoff are missing.

### Signs with 1-handles

Over the integers, a disk's sign is the product of the orientation signs of its corners.

- Crossing corners use the [convention above](#signs).
- A `C0_i_j_l` corner has sign `+1` at the left end of the diagram (x=0) and `(-1)^(m(i) - m(j))` at the right end, following Ekholm and Ng (section 2.4.C).

$d^2 = 0$ cannot check these signs (at one end they have the form `s_i s_j`), yet they change the DGA, for example the counts of augmentations to $\mathbb{Z}/3$. The tests compare them with a hand-worked case and with the half-twist differentials in the proof of Ekholm and Ng's Proposition 3.6.

### Augmentations with 1-handles

- Augmentations only see generators of degree 0 and differentials of degree 1. So with `handle_max_degree >= 1` (the default) the search is exact, and it finds the same augmentations for any larger cutoff.
- `set_lch` refuses `handle_max_degree = 0` unless `lazy_augs` is set.
- The Poincaré polynomials stop at degree `handle_max_degree - 1`, the last degree whose homology the truncation leaves right. So with the default they show degrees at most 0 only, and the results page and the CSV export say so. Two opposite strands through one handle, `PlatDiagram(n_strands=2, front_crossings=[], num_strands_per_handle=[2], orientation_flips=[True, False])`, give `1` by default and `q + 1` with `handle_max_degree=2`.
- `tests/test_handle_augmentations.py` checks them against a brute-force search mod 2 and mod 3 and against Reidemeister I moves on the plat strands.

## Planar diagram algebra (`rsft`)

- **Generators** are words of chords, written `{x_1,...,x_n}`, where `x_i` is a chord's label (its column). Coefficients are in $\mathbb{Z}/2$.
- **Differential.** It counts disks inscribed in the planar diagram `PD(w)` of each word `w` (`pda.py`; `rsft_method='legacy'` keeps the original computation for comparison).
- **Partitions.** The default partition fully separates the link. `rsft_partition` (a `PlatDiagram` argument, or `set_rsft(partition=...)`) groups components into blocks, such as `[[0, 1], [2]]`. Words then visit each block at most once, and the arcs of the planar diagrams are labeled by blocks. With one block for the whole link the algebra is the LCH DGA mod 2, which the tests check.

![Left: a disk with corners at chords {2}, {4} and {6} in the 3-copy of the unknot, whose three components are drawn in three colors. Right: the planar diagram PD(w) of the word w = {3,6,5}, a triangle whose vertices are the chords 3, 6 and 5 and whose edges are labeled by components; the same disk is inscribed in it as the region +{6}, cut off by dashed lines from the regions −{4} and −{2}. Output words: {2,5} and {3,4}](docs/figures/unknot3_inscription.svg)

Unlike LCH, the differential also counts disks with several positive corners, since each positive corner is a letter of `w`. The Hopf link's disk below has positive corners {1} and {2} and no negative corner. It is the only disk that inscribes into PD({1,2}), so `d{1,2} = 1`.

<img src="docs/figures/hopf_rsft_disk.svg" width="55%" alt="The Hopf link n_strands=4, crossings=1,1, with its two components in blue and orange and chords {1} to {4}. A shaded disk lies between the two crossings {1} and {2}, with a + at each: two positive corners and no negative corner">

**Options of `PlatDiagram`:**

- `rsft_algebra`: `'commutative'` (the default), `'cyclic'` or `'tensor'`.
  - `'tensor'` is experimental: $d^2 = 0$ fails there for `poly_double_trefoil` and the 2-copies of the Hopf link and the trefoil (see the [known issue](#features)), and whether it can hold is open. It holds in the commutative and cyclic quotients on the links of the tests.
  - Bilinearized homology with two different augmentations depends on the order of factors, so the commutative and cyclic algebras compute only linearized homology.
- `rsft_h1_coefficients`: coefficients in $\mathbb{Z}/2[H_1]$, one variable `T_j` per component, counting passes through the same base points as the `t_j` of LCH. Augmentations set `T_j = 1`.

**Grading.** A word has grading $\sum_i \left(\mu(\text{top } x_i) - \mu(\text{bottom } x_i)\right) + \mathrm{len}(w) - 1$, with $\mu$ the Maslov potential. The grading is

- in $\mathbb{Z}$ when every rotation number is 0;
- in $\mathbb{Z}/(2\gcd(\mathrm{rot}))$ otherwise;
- in $\mathbb{Z}$ with $|T_j| = -2\,\mathrm{rot}_j$ when `rsft_h1_coefficients=True`.

## Surgery contact homology

`legendrian_links.surgery` bounds the contact homology CH(X) of contact (−1)-surgery (Legendrian surgery) on a link in the standard contact $S^3$.

**In short:** the code computes the homology of the link's cyclic complex up to a weight cap, and knows CH($B^4$), but not the connecting map between them. So it reports a lower and an upper bound for each $\dim CH_k(X)$. The bounds agree whenever that map is forced to vanish.

### Setting

- Surgery gives a contact 3-manifold Y, filled by the Weinstein 4-manifold X made by attaching 2-handles to $B^4$ along the link.
- Following [Bourgeois, Ekholm and Eliashberg](https://arxiv.org/abs/0911.0026) (section 3.1 and footnote 4), CH(X) is the contact homology of Y linearized with the augmentation X induces, so it depends on the filling. Likewise, CH($B^4$) is that of the standard $S^3$ linearized with the augmentation of its filling $B^4$.
- By their Theorem 5.2, CH(X) is the homology of CH($B^4$) plus the cyclic complex LH^cyc of the link's LCH DGA, with a connecting map δ between them.

### What is computed

- **Weights.** The code's plat diagrams are combinatorial and carry no chord lengths, so weights stand in for action. A chord's weight w(c) is the least positive integer with w(c) ≥ 1 + w(b_1) + … + w(b_k) for every word b_1⋯b_k of ∂c. A word weighs the sum of its letters. The **weight cap W** is `max_weight`.
- `h_k` is the dimension over $\mathbb{Q}$ of the degree `k` homology of LH^cyc, from cyclic words of chords up to the weight cap W.
  - Words of weight at most W span a subcomplex F_W.
  - `h_k` is the rank of H_k(F_W) -> H_k(F_{W+window}). Using this rank, rather than H_k(F_W) itself, drops classes that survive only because the words killing them are above the cap.
  - A larger window drops more such classes, but costs words up to W + window. Use window ≥ 1; the command line and web app use 2. Python's default, `window=0`, gives dim H_k(F_W), which overcounts.
- `c_k` is the dimension of CH_k($B^4$): 1 in each odd degree `k >= 3`, else 0. These are Bourgeois, Ekholm and Eliashberg's degrees, the Conley–Zehnder index of a Reeb orbit (their section 2.1 and footnote 2). The orbits of $S^3$ have CZ = 3, 5, 7, ... (their section 7.1: |γ_k| = n - 1 + 2k with n = 2), which the more common grading CZ + n - 3 puts in degrees 2, 4, 6, ....
- δ maps CH_{k+1}($B^4$) to H_k(LH^cyc) and counts holomorphic disks with one interior positive puncture at an orbit of $S^3$. It is not computed, so the result gives

  $$h_k + c_k - \min(c_{k+1}, h_k) - \min(c_k, h_{k-1}) \le \dim CH_k(X) \le h_k + c_k,$$

  which is exact whenever δ is forced to vanish.

### Conventions and checks

- The DGA is the integer LCH DGA at `t_j = -1`. `h_k` uses the usual LCH grading of chords, which is the grading Bourgeois, Ekholm and Eliashberg use for LH^cyc alongside the CZ grading of orbits (their section 2.1 and Theorem 5.1; section 7.1 puts both in one complex for the unknot). So `h_k` and `c_k` can be added.
- Every component must have rot = 0. Otherwise `QuiverDGA.from_plat_diagram` raises `InvalidDGA`, a `ValueError` that names the component; the web page shows its message.
- Diagrams with 1-handles are refused, since contact homology with 1-handles would need CH($\#^k(S^1\times S^2)$). [Symplectic homology](#symplectic-homology) takes them.
- A degree is **stable** when `h_k` equals the rank one window lower, that of H_k(F_{W-window}) -> H_k(F_W). This is evidence that the rank has settled, not a proof: in the figure below, the trefoil's `h_2` is stable at 0 up to W = 11 and then becomes 1 (see also the Hopf link under [Symplectic homology](#symplectic-homology)).
- Ranks are computed modulo two large primes and checked exactly over $\mathbb{Q}$ for matrices with at most 2,000 columns. The output names the degrees not checked exactly.

<img src="docs/figures/surgery_convergence.svg" width="85%" alt="h_k for surgery on the trefoil against the weight cap W from 4 to 13, window 2, on a log scale. h_0 grows from 37 at W = 4 to 60,817 at W = 13 and h_1 from 1 at W = 5 to 2,222, and neither is ever stable. h_2 is 0 and stable from W = 5 to 11, then 1 at W = 12 and 3 at W = 13, not stable. h_3 and h_4 are 0 and stable at every cap">

*The trefoil's `h_k` against the weight cap. Filled points are stable. Degree 2 looks settled at 0 up to W = 11, then becomes nonzero. Data: `compute_surgery_ch` at each cap with `window=2`; W = 13 alone takes about 75 seconds.*

### Running it

From Python:

```python
from legendrian_links import PlatDiagram
from legendrian_links.surgery import compute_surgery_ch

result = compute_surgery_ch(PlatDiagram(n_strands=4, front_crossings=[1, 1, 1]), degrees=range(0, 5), max_weight=10, window=2)
print(result.table())
```

From the command line, `legendrian-surgery --link m3_1 --degrees 0-4 --max-weight 10 --window 2` prints the table below and writes the full result to `surgery_ch_m3_1.json`. A plat can also be given as `--n-strands 4 --crossings 1,1,1`.

```
Cyclic words of action weight <= 10 (h_k from weight 10 to 12, stability checked against 8 to 10)
  k    h_k  stable  c_k  dim CH_k(X)
------------------------------------
  0   3892      no    0         3892
  1    109      no    0          109
  2      0     yes    0            0
  3      0     yes    1            1
  4      0     yes    0            0
```

In the web interface, add `surgery_ch=True`, as in `http://127.0.0.1:5000/?n_strands=4&crossings=1,1,1&surgery_ch=True`.

### Limits

- The number of cyclic words grows exponentially with the cap, so caps above about 12 take minutes even for the trefoil.
- For knots like the trefoil, `h_0` keeps growing at every cap we tried, so low degrees are not stable there. Read them as truncated.
- Read only stable degrees as estimates of the true ranks, and even those are not proofs.

### Cancelling generators

`legendrian_links.surgery.cancel(dga)` shrinks a `QuiverDGA` without changing its homology.

- **Rule.** When a generator `a` has `d a = ±b + v`, with `v` containing neither `a` nor `b` and `d b` not containing `a`, the pair is removed: `a` is set to 0 and `b` replaced by `∓v` everywhere (Chekanov's destabilization). The result is quasi-isomorphic, so the homology of LH^cyc is unchanged. A pair stays when the DGA without it would have no action weights.
- **Order.** Heaviest pairs first, then by name, so the output is deterministic.
- **Weights.** Substituting can make words heavier, so weights are carried over from the original DGA and raised where needed. `weights_kept` says whether they changed.
- **Warning.** Do not use the cancelled DGA for augmentations or bilinearized homology.

Related tools:

- `compute_surgery_ch(..., simplify=True)` cancels before building the cyclic complex and lists the pairs in `cancelled`. Ranks at a finite cap can differ from unsimplified ones until both settle.
- `acyclicity_certificate(dga, max_weight)` looks, for each component `i`, for `x` with `d x = e_i` among degree 1 loops of weight at most `max_weight`, exactly over $\mathbb{Q}$. Here `e_i` is the empty loop (idempotent) at component `i`.
  - A certificate proves that every homology class of the DGA at that component is zero, as for a stabilized knot. Finding none proves nothing.
  - With a certificate at every component the DGA is acyclic, so its Hochschild homology (symplectic homology, below) vanishes. LH^cyc need not vanish, since it leaves out the empty word (the twice stabilized unknot still has h_1 = h_3 = 1).
  - `check_certificate` recomputes `d x`.
  - `lift_certificate(dga, cancel(dga), certificate)` turns a certificate for the smaller DGA that `cancel` gives into one for `dga`. In the smaller DGA it is often a single generator.
  - `remove_components(dga, certificates)` removes the certified components, with every word that visits them. The Hochschild homology does not change ([proof](docs/code_explanation.md#acyclicity-certificates)).
- `growth_profile(dga, caps, degrees)` returns r(W), the sum over the given degrees of the rank of H_k(F_W) -> H_k(F_{2W}) for LH^cyc. `fit_growth` fits log r against log W (polynomial degree) and against W (exponential rate). Its `likely()` says `'undecided'` when there are fewer than three caps with a nonzero rank, or when both fits are about as close.
  - These are estimates from a few caps, not proofs. The values depend on the weights.
  - For the tb = -1 unknot, r(W) = W / 2, degree 1.

## Symplectic homology

`compute_symplectic_homology(source, degrees, max_weight, window)` computes SH(X), for X the 4-manifold made by attaching 2-handles to $B^4$ along the link.

- Bourgeois, Ekholm and Eliashberg's Corollary 5.7 (from their Theorem 5.6, as $B^4$ is subcritical) gives SH(X) = LH^Ho, their small complex (sections 4.4 and 4.5) for the Hochschild homology HH(A) of the link's DGA A over R = $\mathbb{Q}^{\text{components}}$.
- Since SH($B^4$) = 0, there is no unknown connecting map: unlike `compute_surgery_ch`, the ranks are the answer, up to truncation at the weight cap.

Details:

- **The complex** (`HochschildComplex`, `surgery/hochschild.py`) is the small model from the bimodule resolution.
  - It has the empty loops `e_i` in degree 0 (written `t_i` in `hochschild.py`'s docstring).
  - Each word closing into a loop, read from its first letter, gives a checked copy in degree |w| and a hatted copy (first letter marked) in degree |w| + 1.
  - The module docstring gives the differential and signs. They are Bourgeois, Ekholm and Eliashberg's (4-2) to (4-5) with two misprints corrected: (4-5) puts the second check on the last letter instead of the second, and the S term of (4-4) has the wrong sign. As printed they give $d^2 \neq 0$ ([code explanation, section 11.6](docs/code_explanation.md#116-symplectic-homology)).
  - `check_d_squared` tests $d^2 = 0$, and the tests compare the reduced complex with the normalized bar complex, degree by degree.
- **A smaller complex.** `basis='classes'` computes with `RotationComplex` (`surgery/rotation_complex.py`), which has one plain and one marked cell for each rotation class of words, in place of one for each rotation. The default is `basis='words'`. The proof that the ranks are the same has not been verified by a person.
  - The tests give the same `h`, `h_stable` and `h_ranks` ([code explanation, section 11.6](docs/code_explanation.md#116-symplectic-homology)). `word_counts` counts the cells, `conventions['complex']` names the complex, and `certified` can be true in more degrees.
  - Its ranks are right over $\mathbb{Q}$ and modulo odd primes, not modulo 2.
  - It works with `simplify=True` and with 1-handles for `handle_model='truncation'` and `'etgu-lekili'`. `handle_model='laurent'` refuses it.
- **Degrees.** LH^Ho_j is SH^{2-j}(X) in the cohomological convention of Seidel and Etgü–Lekili, and H_j(LQ; $\mathbb{Q}$) when X = T\*Q. The unit of SH is in degree j = 2, and the `e_i` match H^2(X).
  - The degree arguments (`degrees`, `--degrees`, `sh_degrees`) take j. The result's `sh_degree` gives 2 - j.
  - `h`, `h_stable` and `window` mean the same as for `compute_surgery_ch`, unless SH = 0 is proven (see Proven zeros below): then `h` is 0 for every `window`. So `window=0` gives 0 there, and not dim H_j(F_W).
- **Simplifying.** `simplify=True` cancels pairs of generators first; HH does not change under quasi-isomorphism.
- **Checks.**
  - The tb = -1 unknot gives rank 1 in every degree j >= 0, which is H_*(LS^2; $\mathbb{Q}$) for X = T\*S^2.
  - A stabilized unknot gives 0.
  - The Hopf link (the A_2 Milnor fiber) gives 2, 2, 2 in degrees 0, 1, 2 at caps 6 to 10. At cap 30 it gives 2 in every degree from 0 to 6, stable. This matches [Etgü and Lekili](https://arxiv.org/abs/1502.07922), Corollary 42 (rank 2 in every degree j >= 0). With `basis='classes'`, degrees 0 to 8 are all 2 and stable at cap 32 with window 2 (48 seconds, 100 MB; December 2026).
  - Stability is not proof, and a stable rank can be too low: at cap 8 with window 2, the Hopf link reports degrees 3 and 4 as 0 and stable, though the true rank is 2.
  - Nothing is marked stable with `window=0` or `window >= max_weight`, since there is then nothing to compare with.
  - A stable rank can also be too high. One component passing twice through a 1-handle (`PlatDiagram(n_strands=2, front_crossings=[0], num_strands_per_handle=[2])`) has SH = 0, but at cap 8 with window 2 the ranks in degrees 0 and 1 are 1 and stable. Windows 3 and 4 give 0.
- **Removed components.** `compute_symplectic_homology` first looks for an acyclicity certificate at every component, among words of weight at most `certificate_weight` (default 8), in the DGA and in the smaller one that `cancel` gives. It removes the components that have one, which does not change SH, and computes the ranks from the others.
  - A line under the table names the removed components, and `result.removed` holds their certificates.
  - The ranks then settle earlier. With a component that passes twice through a 1-handle beside an unknot (`PlatDiagram(n_strands=4, front_crossings=[0], num_strands_per_handle=[2])`), cap 8 and window 2 give the right rank 1 in degrees 0 to 4. With both components, degrees 0 and 1 show a stable 2.
  - With `loop_class` or `conjugacy_class` (Laurent model) nothing is removed, unless every component is. A warning names the components that have a certificate.
  - Each search stops after 1,000 words. `result.search_stopped` lists the components where that happened before `certificate_weight`, and a warning says so when a stable rank is not 0, since the search may have missed a certificate.
  - `certificate_weight=0` skips all this.
- **Proven zeros.** If no component is left, SH = 0: the table shows `proven` in place of `stable`, and `result.acyclic` holds the certificates. The first example of a rank that is too high, above, is one. To get dim H_j(F_W) from `window=0` for such a DGA, set `certificate_weight=0`.

<img src="docs/figures/sh_heatmap.svg" width="85%" alt="The rank h_j of symplectic homology of the Hopf link, n_strands=4, crossings=1,1, for degrees j = 0 to 6 and caps 6 to 30 in steps of 2, window 2. Degrees 0 to 2 are 2 at every cap. Degrees 3 and 4 are 0 up to cap 10, 1 at cap 12, and 2 from cap 14. Degrees 5 and 6 are 0 up to cap 18, 1 at cap 20, and 2 from cap 22. From cap 24 every degree is 2 and stable, matching the prediction of 2 in every degree. At cap 8, degrees 3 and 4 are 0 and marked stable, though the true rank is 2">

*The Hopf link's ranks by degree and cap. Outlined cells are stable. The 0s at low caps are stable too, so stability alone does not show that a rank has settled.*

### Running it

```python
from legendrian_links import PlatDiagram
from legendrian_links.surgery import compute_symplectic_homology

result = compute_symplectic_homology(PlatDiagram(n_strands=2, front_crossings=[]), degrees=range(0, 5), max_weight=8, window=2)
print(result.table())
```

From the command line, add `--sh` to `legendrian-surgery`. For 1-handles, `--strands-per-handle` lists the strands through each handle, as `num_strands_per_handle` does in Python, so `--strands-per-handle 2,2` means two handles with 2 strands each; the number of handles is the list's length (`--handles` is the old name and still works). For example, `legendrian-surgery --sh --n-strands 3 --strands-per-handle 1 --degrees 0-6 --max-weight 8` has one strand through one handle and a standard unknot, the $T^*S^2$ check of [With 1-handles](#with-1-handles). It has no `--crossings`, since the default is none.

In the web interface, use the `sh` URL argument and its options ([Surgery and symplectic homology options](#surgery-and-symplectic-homology-options)).

### With 1-handles

For a link in $\#^k(S^1\times S^2)$, X is $\natural^k(S^1\times B^3)$ with 2-handles. Its subcritical part has SH = 0, so still SH(X) = HH(A), with A the full Ekholm–Ng DGA including the internal generators `c^p_{ij}`.

- Every component must have rot = 0 in Gompf's sense (`PlatDiagram.rotation_number_with_handles`; see [Rotation numbers with 1-handles](#rotation-numbers-with-1-handles)), which makes the grading single-valued. Otherwise the error is as for [surgery](#conventions-and-checks).
- The DGA is infinite, so `QuiverDGA.from_plat_diagram(pd, handle_levels=P)` keeps the levels p <= P.
- A strand through a handle once and closed up (`PlatDiagram(n_strands=1, front_crossings=[], num_one_handle=1, num_strands_per_handle=[1])`) gives SH = 0, as X = $B^4$. A standard unknot beside it gives $T^*S^2$ again, in both the truncation and the Etgü–Lekili models.

There are three models of the handles, chosen with `handle_model` (`sh_handle_model` in the web app):

| `handle_model` | What it keeps | Handles allowed | Use |
|---|---|---|---|
| `'truncation'` (default) | Levels p <= P with P = ceil((max_weight + window + 1) / 2); each `c^p` weighs at least 2p - 1 | any, including 1-strand | Every filtered piece used is exactly that of the infinite DGA. |
| `'etgu-lekili'` | p <= 1, quasi-isomorphic to the whole (Etgü and Lekili, arXiv:1703.04515, Theorem 12) | any, including 1-strand | Same HH with other weights; a cross-check over long windows. |
| `'laurent'` | 2-strand handles become invertible letters; 3+ strand handles keep `c^0`, `c^1` | 2 or more strands; 1-strand handles refused | Classes the truncation model sees only at very large weights appear early; one loop or conjugacy class at a time. |

#### The Laurent model

`handle_model='laurent'` (surgery/laurent.py) replaces each 2-strand handle by an invertible letter, following [Etgü and Lekili](https://arxiv.org/abs/1703.04515), section 3.2, where `c^0_{12}` and `c^1_{21}` become `z_a` and `z_a^-1` and the other internal generators are dropped.

- **Letters.** `u0, u1, ...` number the 2-strand handles in order from 0. With only 2-strand handles, `u_h` is handle h, drawn as box h. Each letter's `source` field names the generator it replaces, such as `C0_0_1_1`.

- **Why it works.** By their Lemma 10, the internal algebra of an n-strand handle is quasi-isomorphic to an A-infinity category K_n, which for n = 2 is just two mutually inverse arrows, for any Maslov potentials.
  - So a letter keeps the degree of `c^0_{12}` (any degree, not only 0).
  - It is a loop when both strands belong to one component, and an arrow between two components otherwise.
  - The free product of the free group on these letters with the free algebra on the chords has the same HH as the full DGA.
- **Tests** check that `c^0_{12} -> u`, `c^1_{21} -> (-1)^{|u|} u^-1`, other `c^1 -> 0` commutes with the differential.
- **Cancellation.** Chords are then cancelled against unit monomials (`d a = ±p b q + v` with p, q words in the letters) and the weights recomputed.
- **Example.** The $T^*T^2$ plat of Etgü–Lekili's Fig. 9 (in `tests/test_surgery_laurent.py`) reduces to one chord with a commutator differential. It gives 1, 2, 1 in every loop class at caps 10 to 14. The truncation model finds no contractible-loop SH^0 class up to cap 12, that is, among words of weight below 13.
- **Loop classes.** `loop_class=(m, n, ...)` computes one class in $\mathbb{Z}^{\text{handles}}$ (coordinates count handle crossings).
- **Handles with 3 or more strands** have no letter model, since K_n is not formal for n >= 3 (Etgü–Lekili, after their Definition 9). [Bäcke](https://arxiv.org/abs/2303.12178) gives its minimal model (Theorem 1.2, written out in Proposition 5.17): products of two arrows vanish and the one higher product μ_n takes n arrows around the circle to an idempotent. He computes it for n stops on the boundary of a disk, which he identifies with Etgü–Lekili's Theorem 12 algebra (his Remark 5.25). `'laurent'` keeps their finite generators `c^0`, `c^1` for such a handle (their Theorem 12), so one diagram can mix letters and 3+ strand handles, with cancellation and weights acting on both.
- **1-strand handles** are refused; use `'etgu-lekili'` or `'truncation'`.

#### Conjugacy classes

`conjugacy_class='u0 u1^-1'` (a word in the handle letters of the cancelled DGA; `'1'` for contractible loops) computes one free homotopy class of loops in X, a conjugacy class of π_1(X). This refines `loop_class`: for T\*Σ_g with g ≥ 2 each H_1 class holds infinitely many conjugacy classes, so its ranks never settle.

- **How.** Each letter is labeled by a word in the free group on the handles (walking each component, `loop_words`), and each component's word is a relator. surgery/groups.py decides conjugacy in the resulting group when it is free, free abelian, or C'(1/6) small cancellation, which covers surface groups. For small cancellation it uses Dehn's algorithm (Lyndon–Schupp, Theorem V.4.4), and it looks for the annular diagram that joins two conjugate words, which has one or two layers of regions (Theorems V.5.3 to V.5.5). A finite permutation quotient of π_1 prunes the search.
- **Example.** On the genus-2 plat of Etgü–Lekili §4.1, the contractible class gives 1 and 2g = 4 in degrees 0 and 1. The classes of `u0` and `u0 u1` give 1, 1. All are stable by cap 6. The degree-2 class of the contractible loops is born at weight 18 to 22, above what the full search reaches (it finds no degree-2 cycle up to weight 17).

#### One-relator predictions

When the cancelled DGA has one chord `x` with `d x = ±(A - B)` for words A, B in the handle letters, as for T\*T^2 and T\*Σ_g, `surgery/one_relator.py` predicts the answer from group theory.

- When A B^-1 is not a proper power, Lyndon's identity theorem makes the DGA quasi-isomorphic to the group algebra of π_1(X), and a class γ has the group homology of its centralizer over $\mathbb{Q}$.
- The result's `predicted` field and the `predicted` column of `table()`, the web page and its exports hold this prediction, for a conjugacy class (or a loop class when π_1 is abelian), with a warning where the computed rank differs, for instance because the class lies above the cap.
- For T\*Σ_2 the contractible class is predicted 1, 4, 1. `contractible_class_cycle(cx)`, where `cx` is a `LaurentHochschildComplex` (the Hochschild complex built with `handle_model='laurent'`), finds that degree-2 class directly, as an 8-term cycle of weight 22 built from the cyclic word x B^-1 x A^-1. `marked_chord_sum` is 0 on every boundary and nonzero on it, so its class is nonzero at every cap from 22 on (docs/code_explanation.md, section 11.8).

### Limits

- As for the cyclic complex, the number of words grows exponentially with the cap, and with handles each level adds n^2 generators per handle.
- The trefoil's degree 0 grows quickly with the cap.
- With handles, the truncation model needs large caps (see the $T^*T^2$ example in [The Laurent model](#the-laurent-model)).

## Troubleshooting

### Threading and Groebner bases

Groebner bases in the augmentation search can be very heavy, so they are skipped if they take too long.

- **Time limit.** `polynomials.GROEBNER_TIMEOUT_DEFAULT` (0.1 seconds); change it with the `groebner_timeout` argument.
- **Where the timeout works.** The timeout needs the main thread and POSIX signals. Elsewhere (another thread, Windows, or the browser version), `polynomials.zero_set(...)` never tries a Groebner basis, so neither does any `set_augmentations`, LCH or PDA. On POSIX systems the web app computes in the main thread of a separate process, so the timeout works there.
- **When a basis is tried.** By default only at the first node of each search (`groebner_mode='root'`; `'every'` at every node, `'never'` at none). Every node runs a cheap linear reduction instead (`polynomials.linear_reduce_polys`).
- **Effect on results.** None, only on speed: without a basis the search splits into cases and finds the same augmentations.

<img src="docs/figures/search_tree.svg" width="70%" alt="The augmentation search as a tree, for the equations ab + c + 1 = 0 and a + b = 0 over Z/3. The degree-1 equation is solved first, a = 2b, leaving 2b² + c + 1. The search then branches on b = 0, 1, 2, and each leaf solves for c, giving the solutions (a, b, c) = (0, 0, 2), (2, 1, 0) and (1, 2, 0)">

### Logging

The package logs at level INFO the start and end of each main step, and summaries such as the number of disks and augmentations. Set `LEGENDRIAN_LINKS_LOG_LEVEL` before starting Python:

- `DEBUG` for per-disk, per-search-node and per-augmentation-pair detail;
- `WARNING` to silence the progress messages.

### Recursion limits

We use [sympy](https://www.sympy.org/en/index.html) for polynomials. Its variable substitution uses a [recursive method](https://github.com/sympy/sympy/blob/master/sympy/polys/densebasic.py#L452), so very large polynomial systems (we have seen ~300 variables) can exceed Python's [default recursion depth limit](https://stackoverflow.com/questions/3323001/what-is-the-maximum-recursion-depth-in-python-and-how-to-increase-it) with `RecursionError: maximum recursion depth exceeded`. To raise the limit:

```python
import sys
sys.setrecursionlimit(10000)
```

Raising it far can crash Python.

## Development

### Layout

| Path | Contents |
|---|---|
| `src/legendrian_links/` | The package. `plat_diagram.py` holds `PlatDiagram`, with the front pieces in `front.py`, disks in `disks.py` and generators in `generators.py`. The LCH and PDA methods of `PlatDiagram` are in `lch.py` and `rsft.py`; `pda.py` computes the PDA differential. |
| `src/legendrian_links/grid_diagrams.py` | Grid diagrams and their conversion to plats and back. |
| `src/legendrian_links/grid_moves.py` | The moves between grids: exchange moves, stabilizations and exchange classes. |
| `src/legendrian_links/grid_equivalence.py` | Comparing two Legendrian knots, given by grids or plats, by the moves between their grids (see [Comparing Legendrian knots by their grids](#comparing-legendrian-knots-by-their-grids)). |
| `src/legendrian_links/knot_diagrams.py` | The Alexander polynomial and the planar diagram code of a knot given by a grid or a plat. |
| `src/legendrian_links/angle_structures.py` | Angle structures on ideal triangulations, which prove that a knot is hyperbolic. |
| `src/legendrian_links/symmetry_test.py` | A test that can prove that the symmetry group of a knot is trivial (see [Is the symmetry group trivial?](#is-the-symmetry-group-trivial)). |
| `src/legendrian_links/cobordisms.py` | Published reasons why there is no exact Lagrangian cobordism between two Legendrian knots (see [Lagrangian cobordisms between Legendrian knots](#lagrangian-cobordisms-between-legendrian-knots)). |
| `src/legendrian_links/transverse.py` | Transverse knots given by braids, grids or plats, their augmentation numbers, conjugate braids, chains of braid moves, closed 3-braids, and whether a knot is a transverse stabilization (see [Transverse knots and augmentation numbers](#transverse-knots-and-augmentation-numbers)). The relations and the count are in `algebra/transverse_homology.py`, the search for a conjugation in `algebra/braid_conjugacy.py`, the search for a chain of moves in `algebra/braid_moves.py`, and the symbols and flypes of 3-braids in `algebra/three_braids.py`. |
| `src/legendrian_links/transverse_links.py` | The same for transverse links, with one $\lambda$ and one $\mu$ for each component (see [Transverse knots and augmentation numbers](#transverse-knots-and-augmentation-numbers)). The relations are in `algebra/transverse_link_homology.py`. |
| `src/legendrian_links/move_steps.py` | The moves behind the answer of a comparison of Legendrian or transverse knots, or behind a transverse stabilization, step by step, as Python objects or as an HTML page (see [Seeing the steps](#seeing-the-steps)). |
| `src/legendrian_links/atlas.py` | The two-component links of Chongchitmate and Ng's atlas. |
| `src/legendrian_links/algebra/` | Linear algebra (`linear.py`), chain complexes and spectral sequences (`complexes.py`), the `DGA` class (`dga.py`), tables of augmentations (`aug_table.py`), bilinearized homology of all pairs of augmentations (`bilinearized.py`), counts of linearized homology over $\mathbb{Z}/2$ (`bitsliced.py`), cancelling pairs of generators (`cancelling.py`), homotopy of augmentations (`homotopy.py`), (bi)linearized homology over $\mathbb{Z}$ with its torsion (`integral.py`), the augmentation category (`aug_category.py`) and Ng's $L_\infty$ operations (`l_infinity.py`, with the data of a plat from `../l_infinity_plat.py`, and the Poisson bracket on $H_0$ in `l_infinity_h0.py`). |
| `src/legendrian_links/aug_invariants.py` | Telling two knots apart by the augmentation category. |
| `src/legendrian_links/polynomials.py` | Zero sets of polynomial systems over finite fields. |
| `src/legendrian_links/rulings.py` | Rho-graded normal rulings and ruling polynomials, with or without 1-handles, and the list of the rulings in $\mathbb{R}^3$ (see [Ruling polynomials](#ruling-polynomials)). |
| `src/legendrian_links/ruling_pages.py` | An HTML page that shows the normal rulings of a plat in $\mathbb{R}^3$ on its front (see [Listing the rulings](#listing-the-rulings)). |
| `src/legendrian_links/linearized_pages.py` | An HTML page that shows the linearized homology of a plat in $\mathbb{R}^3$ (see [Seeing the linearized homology](#seeing-the-linearized-homology)). |
| `src/legendrian_links/pages.py` | What the HTML pages of `move_steps.py`, `ruling_pages.py` and `linearized_pages.py` have in common: filling in a template, writing polynomials and writing the file. |
| `src/legendrian_links/differential_sweep.py` | The LCH differential of a plat in $\mathbb{R}^3$ by a sweep of its front (see [LCH without the disks](#lch-without-the-disks)). |
| `src/legendrian_links/aug_choice.py` | What the normal rulings of a front say about its augmentations before any search, for `aug_method='solver'` and `'auto'` (see [Listing augmentations by a sweep](#listing-augmentations-by-a-sweep)). |
| `src/legendrian_links/aug_sweep.py` | Counts and lists of the augmentations of a plat in $\mathbb{R}^3$ by a sweep of its front (see [Listing augmentations by a sweep](#listing-augmentations-by-a-sweep)). |
| `src/legendrian_links/surgery/` | Contact homology after Legendrian surgery, and symplectic homology. |
| `src/legendrian_links/data/links.json` | The table of links shown in the web app. |
| `src/legendrian_links/data/move_steps.html` | The template of the pages that `move_steps.py` writes. |
| `src/legendrian_links/data/rulings.html` | The template of the pages that `ruling_pages.py` writes. |
| `src/legendrian_links/data/linearized.html` | The template of the pages that `linearized_pages.py` writes. |
| `src/legendrian_links/data/plat_drawing.js` | The parts of the script that the templates share to draw. |
| `src/legendrian_links/web/` | The Flask app and its templates. |
| `src/legendrian_links/cli.py` | The [command-line tools](#command-line). |
| `browser/` | The browser version of the web app: its page, and the script that builds it (see [The browser version](#the-browser-version)). |
| `scripts/` | `pickled_run.py` and the old names of the commands (see [Command line](#command-line)). |
| `tests/` | The tests, one file per area. |
| `docs/` | The code explanation, the trefoil walkthrough, the atlas write-up and the results page, with their figures. |

### Testing

From the root of the project:

```console
$ python -m pytest
```

- Tests marked `slow` are left out by default. Run them with `python -m pytest -m slow`, or everything with `python -m pytest -m ""`.
- To run the tests in parallel, add `-n auto` (one worker for each processor): `python -m pytest -n auto`, or `python -m pytest -m slow -n auto --dist worksteal` for the slow ones. This needs `pytest-xdist`, which the `dev` extra installs; with an older installation, run `python -m pip install -e ".[dev]"` again.
- On GitHub the fast tests take 2 to 3 minutes and the slow ones about 8 minutes. One after another they take 4 to 7 minutes and 12 to 20 minutes.
- A change to `src/legendrian_links/data/` needs the slow tests too, since some of them list every example.
- `python -m unittest discover -s tests` also works.

### Linting and type checking

```console
$ ruff check .
```

This checks for unused imports and variables, undefined names, unsorted imports, likely bugs, lines over 120 characters, outdated syntax and code with a simpler form (the pyflakes, isort, bugbear, line length, pyupgrade, comprehension, simplify, return, ruff and performance rules; see pyproject.toml).

- `ruff check --fix .` sorts imports, updates old syntax and makes most small simplifications; long lines have to be wrapped by hand.
- Every function carries type hints. The GitHub checks run `mypy` on every push (locally: `pip install -e ".[dev]"`, then `mypy`), so new code must pass it.

### Continuous integration

- The fast tests and the ruff check run on GitHub on every push and pull request.
- The slow tests run on every pull request, every Monday, and from the repository's Actions tab (Run workflow).
- Both run in parallel, and their logs list the 15 slowest tests.
- A new push cancels the older runs of the same branch or pull request. Runs on `master`, scheduled runs and manual runs are never cancelled.

### Code conventions

- Every `zip` names `strict=`: `True` when the two sides must have the same length, `False` when one is meant to be shorter.
- Add tests for new features. When a bug is found, add a test for it, or at the least exception handling that spots it.
- The web application is helpful for checking examples during development.

## Changes that affect old results

For anyone with old pickles or results:

- **December 2026: `t_j = -1`.** Augmentations, bilinearized homology and cylinders used `t_j = 1` until December 2026, and now use `t_j = -1` (see [Values of t](#values-of-t-used-for-augmentations)). Mod 2 the two are the same.
- **December 2026: cylinder fixed.** Until December 2026, `d(xL)` and `d(xR)` in the [Baues–Lemaire cylinder](#baueslemaire-cylinder) were wrong: each monomial was added once per factor, so even-length monomials dropped out mod 2. Redo results computed with the cylinder before then. The cylinder is not pickled, so pickles need no redoing for this.
- **December 2026: `handle_model='laurent'`.** Until December 22, 2026, a sign was missing in the Laurent model when a handle's $u$ has odd degree, and a few diagrams with such a handle stopped with `d^2 != 0`.
- **December 2026: polynomials after a change of augmentations.** Until December 22, 2026, `decompress_augmentations(fill_na=...)` followed by `set_all_bilin()` kept polynomials of the old list when the new one was shorter, also in `scripts/pickled_run.py --resume --steps decompress,bilin` on a pickle that already had polynomials. Redo such lists of polynomials. `DGA.from_pickle` drops the polynomials of pickles from before then (format 0 or 1) when it expands the augmentations, and otherwise warns.
- **December 2026: `aug_fill_na`.** Until December 25, 2026, the augmentations kept by `aug_fill_na` could depend on the platform and on the speed of the computer. The search now does without Gröbner bases when `aug_fill_na` is set, so an older list can differ from a new one. With `filtered=True` or `batch_size` it could also differ from one run to the next.
- **December 2026: `conjugacy_class`.** Until December 25, 2026, the ranks of symplectic homology in one conjugacy class could be too small when $\pi_1(X)$ is a $C'(1/6)$ small cancellation group other than a surface group in its usual presentation, since some conjugate words were not recognized. For a plat this needs at least 14 strands through 1-handles.
- **December 2026: `fit_growth(...).likely()`.** Until December 25, 2026, it always named a kind of growth, also from two caps. It can now say `'undecided'`.
- **December 2026: `compare_transverse_knots` and `compare_transverse_links`.** Until December 26, 2026, they never answered `'same'`. Some answers `'undecided'` are now `'same'`, for conjugate braids and for braids that a chain of conjugations and positive stabilizations joins. Every answer `'different'` stays. Until December 27, 2026, `compare_transverse_knots` left some pairs of closed 3-braids `'undecided'`. They are now `'different'`, with one of the two new reasons `NEGATIVE_FLYPE` and `KNOT_TYPES`, or `'same'` if the search for a chain had stopped too early. Earlier answers `'same'` and `'different'` stay.
- **December 2026: complexes over $\mathbb{Q}$ entered by hand.** Until December 25, 2026, `ChainComplex` and `Matrix` with `coeff_mod=0` cut fractions to integers, and their numbers could overflow, so that ranks of matrices with more than about 30 rows, and determinants, could be wrong. `SpectralSequence` cut fractions too, and dropped terms that are not linear. The polynomials of a DGA never used this.
- **December 2026: gradings of links.** Until December 8, 2026, the LCH DGA of a link with two or more components, or with a nonzero rotation number, was graded mod 2. The pickles keep that grading, so their polynomials are for it.
- **December 2026: `set_augmentations(decompress=False)` on a DGA that already had a list.** Until December 22, 2026, the old list stayed, with its polynomials and homotopy classes, while `n_augs` became the full count. For a list made with `fill_na` the two did not match. The old list is now cleared.
- **Telling a pickle's side.** Pickles saved from December 21, 2026 on carry a format number, which `DGA.from_pickle` sets as `dga.pickle_format` (3 now, where the stored augmentations can be the table of [a sweep](#listing-augmentations-by-a-sweep), which code from before format 3 cannot open; 2 before that; 1 for pickles that do not store `spec_poly`, `n_augs` and `bilin_d_squared_failures`; 0 for an older pickle). For older pickles, a DGA's `coefficient_subs` shows which `t` values it used: `{}` before December 10, 2026 (no `t` variables, in effect `t = 1`), `{t_j: 1}` from December 10 to 14, and `{t_j: -1}` from December 14 on.

## To do list

### Features

- LCH with 1-handles for gradings mod 2 or mod 2r: infinitely many `c^p` fall in each degree, so no degree cutoff works. The finite model of [Etgü and Lekili](https://arxiv.org/abs/1703.04515) (Theorem 12), already used for symplectic homology (`handle_model='etgu-lekili'`), would fix this, but it is a quasi-isomorphism, not a stable tame isomorphism, so raw augmentation counts may differ. Their conventions differ from Ekholm and Ng's: products are read right to left, gradings are negated, and the sign in `d(c^0_{ij})` is `(-1)^{m_r+m_j}`.
- Capping paths store too much information. We really only need them for rotation numbers. Only `rsft_capping_path_grading` uses them, which the tests use to cross-check the gradings from Maslov potentials.
- Compute the full augmentation tree?
- `DGA.linearized_poincare_counts` over $\mathbb{Z}/p$ for odd primes $p$. It now works over $\mathbb{Z}/2$ only, with one bit per augmentation, and $\mathbb{Z}/p$ needs more bits for each value.
- Tools for decompressing augmentations. We want to control the order of augmentations so that we can track them by indices. [The sweep](#listing-augmentations-by-a-sweep) lists them in lexicographic order; the solver's order still depends on its search.
- How do we store augmentations more efficiently? Maybe as `SubsNode`s? The sweep's list is an integer array, which takes little memory. The solver's compressed augmentations can expand enormously.
- Is there any way to speed up the computations of Poincaré polynomials? This should boil down to speeding up `rref` computations.
- Copy more knot tables. Grids are now converted to plats (`grid_diagrams.py`), so grids from any table can be read.
- RSFT: integer coefficients with orientation signs (this requires theoretical work), 1-handles, and Ng's LSFT. No published construction defines RSFT for links in $\#^k(S^1\times S^2)$: Avdek's planar diagram algebra is for contactizations R x W, and Ekholm and Ng treat 1-handles only for LCH (hence the [`NotImplementedError`](#what-is-and-is-not-computed)).
- RSFT with a partition coarser than the finest: the grading uses the Maslov potentials of the components as they are, and `rsft_method='legacy'` does not take partitions.
- Compute differentials for twisted 2-copies.
  - Known issue: in the tensor algebra (`rsft_algebra='tensor'`) the RSFT DGA of `PlatDiagram(n_strands=4, front_crossings=[1, 1], n_copy=2)` has `d^2 != 0`, on the 4 rotations of `{6,11,10,12}`; so do the 2-copy of the trefoil and `poly_double_trefoil` (`d^2{4,11} = {4,8}{1}{3}{2} + {4,8}{3}{2}{1}`).
  - The leftover terms cancel in the commutative quotient. The failures are pinned by tests in `tests/test_rsft.py`.
  - `DGA.set_all_bilin` checks `d^2 = 0` for each (bi)linearized complex and logs a warning when it fails, listing the pairs in `bilin_d_squared_failures`; the results page says how many pairs fail: on `poly_double_trefoil` in the tensor algebra, about half of the bilinearized polynomials of pairs of augmentations are not homology (docs/code_explanation.md, section 9.5). The polynomials are still computed.

### Saving and opening results in the web interface

An idea from December 2026, not built or decided yet: a "Save result" link that downloads a result as a file, and "Open a saved result" on the form and on each side of Compare. It would help most with slow computations, and with sending a result to someone.

- **What there is now.** The installed app keeps results (see [Saved results](#saved-results)); the [browser version](#the-browser-version) loses them when the page is closed. In both, opening a result's address again computes it again, with its disks, and Compare takes two addresses.
- **Compare needs only the JSON export.** From the exported files of `m3_1` and `m10_132_nv` (LCH and rulings), it gave the same table as from the computations. It has no way to open a file yet.
- **The disks need a new kind of file.** They are not in the JSON export, which should stay as it is. The six results tried, with their pages, took 4 to 22 kB compressed. The page draws LCH disks only, up to 2,000 of them.
- **Old files.** The app counts any change to the package's Python files or page templates as a new version, even new wording: 57 of the 68 merges to `master` in the 30 days before December 23, 2026 did that. So old files should open with a warning, such as "Computed by an older version", and a "Compute again" link. Still to decide: whether to do that or to compute them again at once.
- **A file, rather than the browser's own storage.** Clearing the browsing data removes what a site has stored, and Safari also does so after [7 days of use without any interaction with the site](https://webkit.org/blog/10218/full-third-party-cookie-blocking-and-more/).
- **Security.** In the browser version the file would stay on the visitor's device: GitHub Pages cannot receive files, so neither the site nor this repository is at risk. In the installed app it would go to the app on the same computer, or to the server if someone runs the app as one. The risk is to the person who opens the file, so it should hold only data and no HTML, its text should be escaped, and a file that is too large or malformed should be refused. Its numbers could have been edited, so the page should say "Opened from a file, not computed here".

The browser version's download is a separate question. A later visit uses the browser's copy of the 28 MB (tested in Chrome with a local copy of the site). Publishing probably makes visitors download all of it again, even when only the README changed, since GitHub Pages seems to mark files by date; this is not confirmed on the live site. `browser/worker.js` could keep the files itself and download only what changed.

### Cleanup, performance, and testing

- dga.py test cases needed for more polynomials.
- Review relationships between data structures.

### Data sets

- Port more knots from the Legendrian knot atlas or other resources into `links.json`. The two-component links of the link atlas are already in `atlas.py`.

## How to cite

> Kevin Tuttle, *Legendrian Links*, https://github.com/KJTuttle/legendrian_links, commit [commit], accessed [date]. Based on Russell Avdek's legendrian_links, https://github.com/RAvdek/legendrian_links.

```bibtex
@misc{tuttle-legendrian-links,
  author       = {Tuttle, Kevin},
  title        = {{Legendrian Links}},
  howpublished = {\url{https://github.com/KJTuttle/legendrian_links}},
  note         = {Commit [commit], accessed [date]. Based on Russell Avdek's legendrian\_links,
                  \url{https://github.com/RAvdek/legendrian_links}},
}
```

Please give the commit you used, since some fixes have [changed old results](#changes-that-affect-old-results). In your copy of the code, `git rev-parse --short HEAD` prints it. The entry needs the LaTeX package `url` or `hyperref`.

## Credits

- Again thank you to Russell Avdek for the original python code and his advice and communication concerning this project.
- Much of this recreates [Sivek's lch.sage](https://www.ma.imperial.ac.uk/~ssivek/code/lch.sage) so that it will be applicable to PDA and be able to handle heavy computations.
- We've also benefited from studying code written by Josh Sabloff and collaborators which extends [gridlink](https://github.com/3-manifolds/gridlink).
- LCH differentials over the integers were added by Flore Le Roux as part of her M2 thesis.
- Thank you to Claude code for all the hours of work and checking.
