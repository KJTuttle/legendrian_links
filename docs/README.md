# Documentation

This is the index of the documentation of [Legendrian links](../README.md). New here? Start with [Quick start](../README.md#quick-start), then look at [Legendrian Links in Action](in_action.md).

## Start here

| Page | What it covers |
|---|---|
| [Legendrian Links in Action](in_action.md) | Pictures and live pages of what the program can do |
| [Walked-through examples](examples.md) | Five questions, from the input to the answer, in the web app and in Python |
| [Describing a link](describing_links.md) | Plat diagrams, grid diagrams and mirrors |

## The web app

| Page | What it covers |
|---|---|
| [The web app](web_app.md) | The form, names of links, the results page, comparing links, the editor |
| [URL arguments](url_arguments.md) | Every option of the web app |
| [Limits, saved results and the browser version](web_limits.md) | Server limits, where results are kept, and the version with no server |

## Python

| Page | What it covers |
|---|---|
| [Python interface](python.md) | Setting up a diagram, its DGA and augmentations, saving them, and the command line |
| [Augmentations](augmentations.md) | Long lists of augmentations, the sweep, homotopy, the cylinder, the L-infinity operations |
| [Linearized homology](linearized_homology.md) | Seeing and counting it, torsion over the integers, spectral sequences |
| [Ruling polynomials](rulings.md) | The polynomials, and the rulings one by one |
| [Comparing Legendrian knots by their grids](comparing_knots.md) | Moves between grids, links with several components, the page that shows the moves, and symmetry groups |
| [Lagrangian cobordisms](cobordisms.md) | Reasons why there is no cobordism between two knots |
| [Transverse knots](transverse.md) | Augmentation numbers, braid moves, closed 3-braids, stabilizations, links |

## Conventions and theories

| Page | What it covers |
|---|---|
| [Conventions](conventions.md) | Indices, chords, Maslov potentials, signs and the variables t |
| [1-handles](one_handles.md) | Links in $`\#^k(S^1\times S^2)`$ |
| [Planar diagram algebra](planar_diagram_algebra.md) | Avdek's algebra, which the code calls `rsft` |
| [Surgery contact homology](surgery.md) | Contact homology after Legendrian surgery |
| [Symplectic homology](symplectic_homology.md) | Symplectic homology after Legendrian surgery |

## Background

| Page | What it covers |
|---|---|
| [How the code works](code_explanation.md) | The mathematics, the algorithms and the architecture, on 12 pages |
| [The trefoil, step by step](trefoil_walkthrough.md) | The trefoil through the LCH computation, function by function |
| [Two-component links](atlas_links.md) | A report on the two-component links of Chongchitmate and Ng's atlas |
| [Results](results.md) | What the code has been checked against: knot atlases, published DGAs, symplectic homology |

## The project

| Page | What it covers |
|---|---|
| [Troubleshooting](troubleshooting.md) | Common messages and what to do, logging, recursion limits, Gröbner bases |
| [Development](development.md) | Layout, tests, checks and code conventions |
| [Changes that affect old results](changes.md) | For anyone with old pickles or results |
| [To do list](to_do.md) | Ideas and known issues |

The Python examples on these pages run as tests (`tests/test_docs.py`).

## What it computes

| Computation | Web (URL argument) | Python | Details |
|---|---|---|---|
| LCH DGA, mod $p$ or over $\mathbb{Z}$ | `auto_dgas=lch`, `lch_signs=True` | `pd.set_lch(...)` | [Conventions](conventions.md) |
| Augmentations, (bi)linearized homology, spectral sequences | with `auto_dgas`; `spec_poly`, `lin_only` | `set_augmentations()`, `set_all_bilin()` | [Python interface](python.md) |
| Augmentations of plats in $\mathbb{R}^3$ by a sweep of the front | — | `pd.set_lch(aug_method='sweep')` or `'auto'`, `aug_sweep.plat_count` | [Listing augmentations by a sweep](augmentations.md#listing-augmentations-by-a-sweep) |
| Homotopy classes of augmentations, the augmentation category | only the numbers of classes, for knots without 1-handles: with `auto_dgas=lch` | `DGA.set_homotopy_classes()`, `algebra/aug_category.py` | [Homotopy of augmentations](augmentations.md#homotopy-of-augmentations) |
| The linearized homology of a plat in $\mathbb{R}^3$ over $\mathbb{F}_p$, as an HTML page that cancels one pair of chords after the other | `/linearized` | `linearized_pages.save_linearized_homology(...)` | [Seeing the linearized homology](linearized_homology.md#seeing-the-linearized-homology) |
| The number of augmentations over $\mathbb{F}_p$, and counts of linearized homology over $\mathbb{Z}/2$, on a smaller DGA in which pairs of generators are cancelled | — | `DGA.destabilized()`, `DGA.linearized_poincare_counts(destabilize=True)` | [Cancelling generators first](linearized_homology.md#cancelling-generators-first) |
| (Bi)linearized homology over $\mathbb{Z}$ with its torsion, for knots, and a test that can prove that the linearized homology has no torsion for any integer augmentation | — | `DGA.integral_homology(...)`, `algebra/integral.py`, `DGA.proves_no_torsion()` | [Torsion over the integers](linearized_homology.md#torsion-over-the-integers) |
| The Alexander polynomial of a knot in $\mathbb{R}^3$ | on every results page, up to a [size limit](web_limits.md#server-limits) | `knot_diagrams.alexander_polynomial(...)` | [The results page](web_app.md#what-the-results-page-shows), [how it is computed](code_explanation/comparing_knots.md#the-alexander-polynomial) |
| The grid of a link and the planar diagram code of a knot, for other programs, in $\mathbb{R}^3$ | on every results page, and in its JSON export | `pd.to_grid().to_xo()`, `knot_diagrams.planar_diagram_code(...)` | [The results page](web_app.md#what-the-results-page-shows), [how to read the code](code_explanation/comparing_knots.md#the-crossings) |
| Ruling polynomials | `rulings`, `ruling_rho` | `pd.ruling_polynomial(rho=...)` | [Ruling polynomials](rulings.md) |
| The normal rulings one by one, and an HTML page that shows them on the front, in $\mathbb{R}^3$ | `/rulings` | `rulings.normal_rulings(pd, rho=...)`, `ruling_pages.save_rulings(...)` | [Listing the rulings](rulings.md#listing-the-rulings) |
| Planar diagram algebra (PDA) | `auto_dgas=rsft` | `PlatDiagram(lazy_rsft=False)` | [Planar diagram algebra](planar_diagram_algebra.md) |
| Whether two Legendrian knots are the same, by moves between their grids, or different, by their invariants | `/moves` | `grid_equivalence.compare_legendrian_knots(...)` | [Comparing Legendrian knots](comparing_knots.md) |
| Whether two oriented Legendrian links with 2 to 6 components are the same, by moves between their grids, or different, by their invariants | `/moves`, for links without orientations | `link_equivalence.compare_legendrian_links(...)` | [Comparing two links](comparing_knots.md#comparing-two-links) |
| Reasons why there is no exact Lagrangian cobordism between two Legendrian knots | — | `cobordisms.cobordism_test(...)` | [Lagrangian cobordisms](cobordisms.md) |
| Transverse knots and links: augmentation numbers of their transverse homology, conjugate braids, chains of braid moves, closed 3-braids, a comparison, and whether a transverse knot is a stabilization | only for the transverse pushoff of a Legendrian knot: its self-linking number and braid on every results page, up to a [size limit](web_limits.md#server-limits), `/stabilization`, and `/transverse` for the pushoffs of two knots | `transverse.transverse_pushoff(...)`, `transverse.compare_transverse_knots(...)`, `transverse_links.compare_transverse_links(...)`, `transverse.braid_conjugacy(...)`, `transverse.find_braid_moves(...)`, `transverse.compare_closed_3_braids(...)`, `transverse.decide_stabilization(...)` | [Transverse knots](transverse.md) |
| The moves behind the answer of a comparison of Legendrian or transverse knots or links, or behind a transverse stabilization, as an HTML page that shows them step by step | `/steps` for two Legendrian knots or links, `/transverse_steps` for the transverse pushoffs of two Legendrian knots, also if a negative flype shows that they are different, `/stabilization_steps` for the transverse pushoff of a Legendrian knot | `move_steps.save_steps(...)`, `move_steps.describe_steps(...)`, `move_steps.save_stabilization(...)` | [Seeing the steps](comparing_knots.md#seeing-the-steps) |
| Contact homology after Legendrian surgery: ranks up to a cap, and what they say about its dimensions | `surgery_ch` | `compute_surgery_ch(...)`, `legendrian-surgery` | [Surgery contact homology](surgery.md) |
| Symplectic homology after Legendrian surgery: ranks up to a cap | `sh` | `compute_symplectic_homology(...)`, `legendrian-surgery --sh` | [Symplectic homology](symplectic_homology.md) |
| Ng's $L_\infty$ operations on the commutative LCH algebra, over $\mathbb{Q}$ | — | `l_infinity_plat.l_infinity_algebra(pd)` | [L-infinity operations](augmentations.md#l-infinity-operations) |
| $H_0$ of that algebra with Ng's Poisson bracket, for some diagrams | — | `algebra/l_infinity_h0.py` | [L-infinity operations](augmentations.md#l-infinity-operations) |

The focus is on enumerating **augmentations** and computing **bilinearized homologies** of LCH DGAs and planar diagram algebras (R. Avdek, [*A filtered generalization of the Chekanov–Eliashberg algebra*](https://arxiv.org/abs/2205.13031)). Links live in $\mathbb{R}^3$ or, with 1-handles, in $`\#^k(S^1\times S^2)`$ (see [1-handles](one_handles.md) for what is computed there).

> **Naming.** The planar diagram algebra comes from rational SFT, so the code, the URL arguments and the web page call it `rsft` or "RSFT". These pages call it the PDA. It is Avdek's PDA, not Ng's Legendrian symplectic field theory (LSFT).

![How the pieces fit: a grid or a plat becomes a PlatDiagram, which gives the LCH DGA, the planar diagram algebra (RSFT DGA) and the QuiverDGA of the surgery code; their complexes give augmentations, (bi)linearized homology, spectral sequences, and contact and symplectic homology after surgery](figures/pipeline.svg)

## Coefficients

| Computation | Coefficients |
|---|---|
| Augmentations and (bi)linearized homology | $\mathbb{Z}/p$ for a prime $p$ (`coeff_mod`, default 2; in a URL, a prime from 2 to 97). For knots with rotation number 0 also $\mathbb{Z}$, in Python only (see [Torsion over the integers](linearized_homology.md#torsion-over-the-integers)) |
| LCH differentials | also $\mathbb{Z}$: `coeff_mod=0`, in Python and in the web app (where `lch_signs=True` is the same, and no augmentations are shown) |
| Planar diagram algebra | $\mathbb{Z}/2$ |
| Surgery and symplectic homology | $\mathbb{Q}$ |
