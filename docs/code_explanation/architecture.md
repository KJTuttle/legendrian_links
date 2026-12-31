# Code architecture

[Documentation](../README.md) · [How the code works](../code_explanation.md) · Previous: [Symplectic homology](symplectic_homology.md) · Next: [Conventions, limitations and references](reference.md)

This page is for readers who want to change the code. Papers that the text names without a link are in the [references](reference.md#15-references).

- [12. Code architecture](#12-code-architecture)
    - [12.1 The modules](#121-the-modules)
    - [12.2 The life of a PlatDiagram](#122-the-life-of-a-platdiagram)
    - [12.3 Mixins](#123-mixins)
    - [12.4 One DGA class for both theories](#124-one-dga-class-for-both-theories)
    - [12.5 Tests](#125-tests)
    - [12.6 Logging](#126-logging)

## 12. Code architecture

### 12.1 The modules

All paths are under `src/legendrian_links/`.

**Diagrams and grids**

| Module | What it holds |
|---|---|
| `grid_diagrams.py` | `GridDiagram`: grid diagrams, reading X and O lists, $`tb`$ and linking numbers of a grid, and `to_plat`, the conversion to a plat; `plat_to_grid`, the conversion back ([section 2.6](diagrams.md#26-grid-diagrams-as-input)). |
| `plat_diagram.py` | `PlatDiagram`: builds the resolved diagram, labels components, computes tb, rot, linking numbers, Maslov potentials, capping paths, the disk graph and the disks. It inherits the LCH and PDA methods from two mixins. |
| `front.py` | Data classes for the diagram: `LineSegment`, `Chord`, `CappingPath`, and `PlatSegment` (one column, which lists its possible disk segments). |
| `atlas.py` | The two-component links of Chongchitmate and Ng's atlas as plats, and helpers for comparing their linearized homology ([section 2.6](diagrams.md#26-grid-diagrams-as-input)). |

**Disks and the LCH DGA**

| Module | What it holds |
|---|---|
| `disks.py` | `DiskCorner`, `DiskSegment`, `DiskSegmentGraph` (the graph and the path search) and `Disk`. |
| `generators.py` | Generators of the DGAs: `LCHGenerator` (a chord), `HandleGenerator` (a $`c^p_{ij;l}`$), `RSFTGenerator` (a word). Each has a grading and a non-commuting sympy symbol. |
| `lch.py` | `LCHMixin`: generators, gradings, 1-handle generators and their differentials, $`t`$ variables, disk signs and words, and `_set_lch_dga`, which takes the differential from the disks or from the sweep of [section 5.7](contact_homology.md#57-building-the-differential-by-a-sweep-of-the-front). |
| `differential_sweep.py` | The sweep of a front that gives the words of the LCH differential of a plat in $`\mathbb{R}^3`$ without its disks (`differential_words`), on plain integers ([section 5.7](contact_homology.md#57-building-the-differential-by-a-sweep-of-the-front)). |
| `l_infinity_plat.py` | The pointed link data of a plat in $`\mathbb{R}^3`$, with the signed words of its disks ([section 5.5](contact_homology.md#55-ngs-l-infinity-operations)). |

**The planar diagram algebra**

| Module | What it holds |
|---|---|
| `rsft.py` | `RSFTMixin`: admissible words, their gradings, and `_set_rsft_dga`. Also the older `'legacy'` method (`DiskExtension`, chosen with `rsft_method='legacy'`), which extends each disk by words at its negative corners instead of inscribing it into $`PD(w)`$, kept for comparison. |
| `pda.py` | The planar diagram algebra on plain tuples: `inscribe`, `order_output_words`, `differential`, `to_algebra`. It only needs each chord's `top` and `bottom` components, so it does not depend on the rest of the package. |

**Augmentations and rulings**

| Module | What it holds |
|---|---|
| `polynomials.py` | The search for zeros of polynomial systems over $`\mathbb{Z}/p`$ in a sparse polynomial ring ([section 6.3](augmentations.md#63-solving-the-polynomial-equations-the-search-tree)), and helpers for sympy polynomials. |
| `aug_choice.py` | What the rulings of a front say about the augmentations of its LCH DGA before any search: that there are none, or whether `aug_method='auto'` takes the sweep or the solver ([section 6.8](augmentations.md#68-listing-augmentations-by-a-sweep-of-the-front)). |
| `aug_sweep.py` | The sweep of a front that counts and lists the augmentations of a plat in $`\mathbb{R}^3`$ over $`\mathbb{F}_p`$ (`plat_count`, `plat_augmentations`), and `SweepSource`, which gives the list to a DGA ([section 6.8](augmentations.md#68-listing-augmentations-by-a-sweep-of-the-front)). |
| `rulings.py` | $`\rho`$-graded normal rulings and ruling polynomials of plats, with or without 1-handles, Henry–Rutherford's normalized augmentation number and the number of augmentations over all units for plats in $`\mathbb{R}^3`$ and the list of their rulings, `normal_rulings` ([section 6.4](augmentations.md#64-rulings-counting-augmentations-without-solving)), and `nrss_check` and `nrss_check_link` ([section 6.7](augmentation_category.md#67-homotopy-cardinality)). |
| `ruling_pages.py` | `rulings_page`, which makes an HTML page of the normal rulings of a plat in $`\mathbb{R}^3`$ with the template `data/rulings.html`, `save_rulings`, which writes it to a file, and `check_rulings`, which checks them before ([section 6.4](augmentations.md#64-rulings-counting-augmentations-without-solving)). |
| `linearized_pages.py` | `linearized_homology_page`, which makes an HTML page of the linearized homology of a plat in $`\mathbb{R}^3`$ over $`\mathbb{F}_p`$ with the template `data/linearized.html`, `save_linearized_homology`, which writes it to a file, `check_diagram`, which refuses the plats that have no such page, and `check_page`, which checks it before ([section 7.2](linearized_homology.md#72-how-the-code-computes-it)). |
| `aug_invariants.py` | `distinguishing_value`, which compares two knots by their augmentation categories, with an optional limit on the number of classes, and the loop over all augmentations of a link at every choice of units ([section 6.6](augmentation_category.md#66-the-augmentation-category)). |

**Algebra**

| Module | What it holds |
|---|---|
| `algebra/dga.py` | `DGA`: augmentations, (bi)linearized homology (slots and factors, [section 7.2](linearized_homology.md#72-how-the-code-computes-it)), `check_d_squared`, the Baues–Lemaire cylinder ([section 14](reference.md#14-known-limitations-and-open-questions)), pickling. |
| `algebra/linear.py` | `Differential` (one generator's differential, with `linearize` and `bilinearize`), `Matrix` (row reduction mod $`p`$), `LinearMap`. |
| `algebra/complexes.py` | `DGBase` (gradings, differentials, filtration levels), `SparseGradedLayout` (Poincaré polynomials from sparse integer differentials), `SparseFilteredLayout` (spectral sequence pages and their representatives), `ChainComplex` (homology from the ranks of `Matrix` differentials), `SpectralSequence`. |
| `algebra/aug_table.py` | `AugTable`: a list of augmentations as an integer array, for a DGA that takes them from a source other than the solver ([section 6.8](augmentations.md#68-listing-augmentations-by-a-sweep-of-the-front)). |
| `algebra/bilinearized.py` | The bilinearized homology of all pairs of augmentations over $`\mathbb{Z}/p`$, in blocks of pairs ([section 7.2](linearized_homology.md#72-how-the-code-computes-it)). `DGA.set_all_bilin` uses it. |
| `algebra/bitsliced.py` | Counts of linearized homology over $`\mathbb{Z}/2`$ (`DGA.linearized_poincare_counts`), 64 augmentations at a time, from the solver's compressed solutions or from a table. |
| `algebra/cancelling.py` | `cancel_pairs`, which cancels pairs of generators of a complex over $`\mathbb{F}_p`$ one at a time, with the arrows that each step changes, the generators that are left and their cycles ([section 7.2](linearized_homology.md#72-how-the-code-computes-it)). |
| `algebra/destabilize.py` | `Destabilized` and `destabilize`, which cancels pairs of generators of a DGA over $`\mathbb{F}_p`$ before its augmentations are counted (`DGA.destabilized`, [section 7.2](linearized_homology.md#cancelling-generators-of-the-dga-first)). |
| `algebra/integral.py` | (Bi)linearized homology over $`\mathbb{Z}`$ of a knot, with its torsion: invariant factors, `AbelianGroup`, `integral_homology`, and `integral_augmentations`, the search for integer augmentations with bounded values ([section 7.5](linearized_homology.md#75-homology-over-the-integers-and-its-torsion)). |
| `algebra/no_torsion.py` | `proves_no_torsion`, a test that can prove that the linearized homology of a knot has no torsion for any integer augmentation: the linearized differential over the ring of all augmentations and the ideals of its minors ([section 7.5](linearized_homology.md#proving-that-there-is-no-torsion)). |
| `algebra/integer_groebner.py` | Polynomials over $`\mathbb{Z}`$, `StrongBasis`, a strong Gröbner basis that is computed as far as it is needed, and `Clock`, a time limit. It does not depend on the rest of the package ([section 7.5](linearized_homology.md#proving-that-there-is-no-torsion)). |
| `algebra/homotopy.py` | Homotopy of augmentations: the linear system and its solution $`K`$, homotopy classes and their numbers ([section 6.5](augmentation_category.md#65-homotopy-of-augmentations)) and the homotopy cardinality ([section 6.7](augmentation_category.md#67-homotopy-cardinality)). |
| `algebra/aug_category.py` | The augmentation category of a knot or link in $`\mathbb{R}^3`$: $`\mathrm{Hom}_+`$ with $`m_1`$, $`m_2`$ and the higher $`m_k`$, $`H^0`$ endomorphism algebras, $`\vert \mathrm{Aut}\,\varepsilon \vert`$, isomorphism of augmentations and the sizes of the classes, and the dimensions and products of $`H^*\mathrm{Hom}_+`$ with their profiles ([section 6.6](augmentation_category.md#66-the-augmentation-category)). |
| `algebra/l_infinity.py` | Ng's operations $`\ell_k`$ on the commutative Chekanov–Eliashberg algebra of a pointed link given by combinatorial data (`PointedLinkData`, `LInfinityAlgebra`): the bracket, $`\delta`$, $`B`$, $`h_k`$, $`\ell_k`$ and the master equation ([section 5.5](contact_homology.md#55-ngs-l-infinity-operations)). It does not depend on the rest of the package. |
| `algebra/l_infinity_h0.py` | $`H_0`$ of the commutative Chekanov–Eliashberg algebra over $`\mathbb{Q}`$ with Ng's Poisson bracket, for the diagrams to which the method applies (`DegreeZeroHomology`, `H0Refused`), and maps between two results (`check_map`) ([section 5.6](contact_homology.md#56-the-poisson-bracket-on-h_0)). It uses sympy for Gröbner bases. |
| `algebra/braid_conjugacy.py` | The normal form of a braid in the band generators, cycling and decycling, the ultra summit set, and the search for a braid that conjugates two braids ([section 2.9](transverse.md#29-transverse-knots-braids-and-augmentation-numbers)). |
| `algebra/braid_moves.py` | The destabilization and the swap as conjugations and positive stabilizations, the search for a chain of them between two braids, and the search for a chain to a transverse stabilization ([section 2.9](transverse.md#29-transverse-knots-braids-and-augmentation-numbers)). |
| `algebra/three_braids.py` | The Xu symbol of a braid on 3 strands, the condition for a non-degenerate flype, and all flype forms of a braid from Table II of Birman and Menasco ([section 2.9](transverse.md#29-transverse-knots-braids-and-augmentation-numbers)). |
| `algebra/transverse_homology.py` | The relations of the degree 0 transverse homology of a braid over $`\mathbb{F}_p`$, and the count of their common zeros ([section 2.9](transverse.md#29-transverse-knots-braids-and-augmentation-numbers)). |
| `algebra/transverse_link_homology.py` | The components of the closure of a braid, the relations of the degree 0 transverse homology of a link, and the search for a good rotation of the word ([section 2.10](transverse.md#210-transverse-links)). |

**Comparing knots and links**

| Module | What it holds |
|---|---|
| `grid_moves.py` | Grids up to translation, exchange moves, stabilizations and how to undo them, and exchange classes ([section 2.7](comparing_knots.md#27-comparing-legendrian-knots-by-grid-moves)). |
| `grid_equivalence.py` | Links between grids, `reduce_grid`, `compare_legendrian_knots`, which compares two Legendrian knots given by grids or plats, and `check_certificate` ([section 2.7](comparing_knots.md#27-comparing-legendrian-knots-by-grid-moves)). |
| `link_equivalence.py` | `compare_legendrian_links`, which compares two oriented Legendrian links with 2 to 6 components, given by grids or plats, `check_link_chain`, and `needed_size`, the size of the grids that it could need ([section 2.7](comparing_knots.md#comparing-two-links)). |
| `link_polynomials.py` | The linearized polynomials of a link with two components at every shift of a Maslov potential (`mixed_shift_polynomials`, `polynomials_at`), and `matching_shifts`, which compares those of two links ([section 2.7](comparing_knots.md#comparing-two-links)). |
| `knot_diagrams.py` | The grid of a knot given by a grid or a plat (`knot_grid`), and what is read off it: `alexander_polynomial` and `planar_diagram_code` ([section 2.8](comparing_knots.md#28-testing-for-a-trivial-symmetry-group)). |
| `angle_structures.py` | `angle_structure`, which decides by exact linear programming whether an ideal triangulation has an angle structure ([section 2.8](comparing_knots.md#28-testing-for-a-trivial-symmetry-group)). |
| `symmetry_test.py` | `trivial_symmetry_test`, which can prove that the orientation-preserving symmetry group of a knot is trivial, and the conditions on the Alexander polynomial that it uses ([section 2.8](comparing_knots.md#28-testing-for-a-trivial-symmetry-group)). |
| `cobordisms.py` | `cobordism_test`, which looks for a published reason why there is no exact Lagrangian cobordism of Maslov number 0 from one Legendrian knot up to another, with its five tests ([section 7.4](linearized_homology.md#74-obstructions-to-lagrangian-cobordisms)). |
| `transverse.py` | `Braid`, the braid of the transverse pushoff of a knot given by a grid or a plat (`transverse_pushoff`), Ng's augmentation numbers, `same_braid`, `braid_conjugacy`, `find_braid_moves`, `check_braid_moves`, `compare_closed_3_braids`, `compare_transverse_knots` and `decide_stabilization` ([section 2.9](transverse.md#29-transverse-knots-braids-and-augmentation-numbers)). |
| `transverse_links.py` | The same for links: `transverse_link_pushoff`, the augmentation numbers with one $`\lambda`$ and one $`\mu`$ for each component, and `compare_transverse_links`, which goes through the orders of the components ([section 2.10](transverse.md#210-transverse-links)). |
| `move_steps.py` | The moves behind an answer of the comparisons of Legendrian and transverse knots and links, one step at a time: `describe_steps`, `save_steps`, which writes them as an HTML page, and `steps_page`, which returns the page as a string, with the template `data/move_steps.html`. `component_order` says which component goes to which in the moves between two Legendrian links. `describe_stabilization`, `save_stabilization` and `stabilization_page` do the same for a transverse stabilization ([section 2.11](comparing_knots.md#211-the-moves-behind-an-answer-step-by-step)). |
| `pages.py` | What the pages of `move_steps.py`, `ruling_pages.py` and `linearized_pages.py` have in common: `filled_template` puts the title, the data and the parts of `data/plat_drawing.js` that the template needs, the script that draws strands, crossings and fronts, into a template, `polynomial_text` writes a polynomial, and `write_page` writes the file. |

**Surgery**

| Module | What it holds |
|---|---|
| `surgery/` | Contact homology and symplectic homology after surgery ([section 11](surgery.md#11-contact-homology-after-legendrian-surgery)): `quiver_dga.py`, `weights.py`, `cyclic_words.py`, `cyclic_complex.py`, `hochschild.py`, `rotation_complex.py` (the smaller complex of [section 11.6](symplectic_homology.md#116-symplectic-homology)), `cancel.py` (cancelling pairs and acyclicity certificates), `necklace.py`, `sparse_rank.py`, `connes.py`, `laurent.py` (the Laurent handle model, [section 11.7](symplectic_homology.md#117-the-laurent-handle-model)), `groups.py` (conjugacy in $`\pi_1(X)`$, [section 11.8](symplectic_homology.md#118-splitting-by-conjugacy-class)), `one_relator.py` (the one-relator prediction, [section 11.8](symplectic_homology.md#118-splitting-by-conjugacy-class)), and `assemble.py`, which has `compute_surgery_ch`, `compute_symplectic_homology`, `growth_profile` and `fit_growth`. |

**The web app**

| Module | What it holds |
|---|---|
| `web/app.py` | The Flask web app: its pages (results, search, export, compare, moves between two knots or links and their steps, normal rulings, linearized homology, the test of a transverse pushoff, the comparison of two transverse pushoffs and its steps, similar results, plat editor) and how each finds a result, saved or computed. Its templates, CSS and JavaScript are in `web/static/`. |
| `web/arguments.py` | Checks the URL arguments (or the form) and turns them into a `LinkRequest`, with its label and the key it is saved under. |
| `web/compute.py` | Builds the `PlatDiagram` of a request and renders the diagram and the tables, with the disk outlines for clickable disks, and the summary of the invariants that saved results, compare and export use. |
| `web/moves.py` | The search for moves between two knots: its orientations, rounds and answers, the tests that find a reason for "different" and their limits, and the Python code for a larger search ([section 2.7](comparing_knots.md#27-comparing-legendrian-knots-by-grid-moves)). |
| `web/link_moves.py` | The same for two links with 2 to 6 components: the choices of orientations, the rounds, the answers, the polynomials as the page writes them, and the Python code for a larger search ([section 2.7](comparing_knots.md#two-links-in-the-web-app)). |
| `web/pairs.py` | What `web/moves.py` and `web/link_moves.py` both need: the diagram of a request without its options, the names of the two diagrams, and the key that an answer is saved under. |
| `web/plat_pages.py` | The three pages about one plat, its normal rulings, its linearized homology and the test whether its transverse pushoff is a transverse stabilization ([section 2.9](transverse.md#transverse-stabilizations)): which requests have one, its title and file name, the key it is saved under, and making it. |
| `web/pushoff_pairs.py` | The comparison of the transverse pushoffs of two knots ([section 2.9](transverse.md#comparing-two-transverse-knots)): which diagrams it takes, their orientations, the order of the tests, the answer and its page of steps, and the key it is saved under. |
| `web/names.py` | The names of links that the web app has, and finding them by the ways people write a name. |
| `web/jobs.py` | Runs computations in background threads, each in a separate process with a time limit and a memory limit. In a browser, which has neither threads nor processes, it runs them directly. |
| `web/store.py` | The saved results, in an SQLite file, and in a table of their own the answers about two knots or links and the pages and answers of `web/plat_pages.py`. Both tables share one size limit. |
| `web/export.py` | The JSON, CSV and LaTeX exports and the Python code box. |

**Data and helpers**

| Module | What it holds |
|---|---|
| `data/links.json` | Named plats (such as `m3_1`, `4_1`, `polyfillable`, `m10_132_nv`), used by the web app, the scripts and the tests. |
| `data/atlas_*.json` | The atlas links: their grids, the plats made from them, and their LCH profiles. |
| `utils.py` | Logging, a decorator that logs when the main steps start and end, the checks of the Maslov shifts and of the $`t_j`$ given for the components of a link, the sign $`(-1)^n`$, and `SweepLimitError`, the error of a computation that stops because the link is too large for one of its limits. |

`cli.py` holds the command-line tools installed with the package: `legendrian-surgery` (bounds on surgery contact
homology, and symplectic homology with `--sh`) and `legendrian-atlas-scan` (which computed the atlas profiles).
Outside the package, `browser/` holds the version of the web app that runs in the visitor's browser (see
[The browser version](../web_limits.md#the-browser-version)), `scripts/pickled_run.py` runs long augmentation computations in resumable steps, and `tests/`
has the test suite, described in section 12.5. The figures of these pages are drawn by
`docs/figures/make_figures.py`, which reads the diagrams and disks from `PlatDiagram`, so they match the code.

### 12.2 The life of a PlatDiagram

`PlatDiagram.__init__` runs these steps in order. Each one only uses what the steps before it made.
(`PlatDiagram.from_grid` first converts the grid to `n_strands` and `front_crossings`, then calls `__init__`.)

1. `copy_front_crossings`, if `n_copy > 1` ([section 2.5](diagrams.md#25-n-copies)).
2. `_set_line_segments`: the resolved diagram, column by column ([section 2.3](diagrams.md#23-from-the-front-to-the-lagrangian-projection-ngs-resolution)).
3. `_label_line_segments`: components, orientations and base points ([section 2.4](diagrams.md#24-orientations-and-base-points)).
4. `_set_chords`, `_set_knots`, `_set_linking_matrix`: chords and the classical invariants.
5. `assign_local_maslov_potentials`: potentials and parity ([section 3](diagrams.md#3-maslov-potentials-and-gradings)).
6. If `lazy_disks=True`, stop here. This is enough to draw the diagram, for any number of crossings, and for what needs
   no disks: the rulings of [section 6.4](augmentations.md#64-rulings-counting-augmentations-without-solving), the sweep of [section 6.8](augmentations.md#68-listing-augmentations-by-a-sweep-of-the-front) and, for a link in $`\mathbb{R}^3`$, `set_lch`
   ([section 5.7](contact_homology.md#57-building-the-differential-by-a-sweep-of-the-front)).
7. `set_disks` (formerly `set_disks_and_gradings`): composable pairs of chords, the columns (`PlatSegment`s), the
   disk segment graph and the disks ([section 4](diagrams.md#4-disks)).
8. `set_lch()` if `lazy_lch=False`, and `set_rsft()` if `lazy_rsft=False`. By default both are lazy, and you call
   them yourself.

`set_lch(coeff_mod=...)` sets the grading modulus, the $`t`$ variables, the generators (including 1-handle generators)
and then builds `pd.lch_dga`. `set_rsft()` builds the words, their gradings, the differential in the tensor algebra
(`pd.rsft_terms`), its image in the chosen algebra (`pd.rsft_algebra_terms`), and then `pd.rsft_dga`. Both pass
`lazy_augs` and `lazy_bilin` on to the `DGA`. `set_lch(aug_method='sweep')` finds the augmentations by the sweep of
[section 6.8](augmentations.md#68-listing-augmentations-by-a-sweep-of-the-front), and `'auto'` chooses between the solver and the sweep.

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

Most of sections [6](augmentations.md#6-augmentations), [7](linearized_homology.md#7-linearized-and-bilinearized-homology) and [10](planar_diagram_algebra.md#10-filtrations-and-spectral-sequences) are methods of `DGA`: augmentations, linearized and bilinearized homology, spectral
sequences, `check_d_squared` and the cylinder. (The exception is the rulings of [section 6.4](augmentations.md#64-rulings-counting-augmentations-without-solving), which work on the front
alone, and the sweep of [section 6.8](augmentations.md#68-listing-augmentations-by-a-sweep-of-the-front), which finds augmentations from the front. A DGA can take its list through the
argument `aug_source`.) So it works the same for both theories, and for any DGA you build by hand, as in [The same computation over Z/3](../trefoil_walkthrough.md#the-same-computation-over-z3) of the trefoil walkthrough.

`dga.pickle(...)` saves only the data of a DGA, so a saved DGA can be loaded after the code changes
(`ll.DGA.from_pickle`). A table of augmentations is saved as it is. Its source is not, so `set_augmentations` on a loaded
DGA runs the solver.

Generators are sympy symbols because sympy handles the non-commutative products and the substitutions that
augmentations need. Sympy is also the slowest part of the code. That is why the newer parts work with plain data
instead: `pda.py` computes the PDA differential on tuples of chords and only builds sympy expressions at the end,
and the surgery subpackage never uses sympy after `QuiverDGA.from_plat_diagram`.

### 12.5 Tests

The tests (`python -m pytest`) check the code against several kinds of known answers.

Each entry names what is checked, what it is checked against, and the test files.

- **Hand computations**: computations by hand, including 1-handle cases. In `test_hand_computations.py`, `test_one_handles.py`.
- **Grid input**: tables that do not come from the converter: the $`tb`$ numbers of Chongchitmate and Ng's link atlas and the Jones polynomials of the Knot Atlas; the atlas knots and the web arguments; the $`tb`$ and rotation numbers of Petkova and Schwartz's atlas (on a sample, or on the whole file when `PETKOVA_LAYER1_CSV` points to it). In `test_atlas_links.py`, `test_grid_input.py`, `test_petkova_atlas.py`.
- **Plats to grids** ([section 2.6](diagrams.md#26-grid-diagrams-as-input)): grids converted by hand; the front of the grid against the front of the plat as graphs, on random plats and on the links of the menu; tb, rot and linking numbers; wrong conversions, which must raise. In `test_plat_to_grid.py`.
- **Comparing knots by grid moves** ([section 2.7](comparing_knots.md#27-comparing-legendrian-knots-by-grid-moves)): exchange moves written straight from Dynnikov and Shastin's Definition 4.2; tb and rot under every move; swaps, stabilizations and an exchange class by hand; sizes of exchange classes; the statements printed in their section 7; the figure eight knot and Chekanov's $`m(5_2)`$ pair; `distinguishing_value`; changed certificates. In `test_grid_equivalence.py`.
- **Comparing knots given by plats** ([section 2.7](comparing_knots.md#27-comparing-legendrian-knots-by-grid-moves)): undone stabilizations against a search of all smaller grids; sizes of reduced grids; plats changed by Legendrian Reidemeister moves, which are never `'different'`; all the printed statements again from plats, with `find_steps`; a pair for which the claim about the symmetry group is false; limits; changed certificates. In `test_grid_moves.py`, `test_plat_comparison.py`, `test_find_steps.py`.
- **Comparing links** ([section 2.7](comparing_knots.md#comparing-two-links)): the Hopf link by hand; the polynomials at each shift from a DGA of their own; the atlas's statements about L6a1 and L7a6; the pairs in the table of [Diagrams with the same classical invariants](../atlas_links.md#diagrams-with-the-same-classical-invariants); links redrawn by moves, which are never `'different'`; the links in the other order; moves against the invariants; changed chains; limits and refusals. In `test_link_equivalence.py`, `test_link_polynomials.py`.
- **The Alexander polynomial and the planar diagram code** ([section 2.8](comparing_knots.md#28-testing-for-a-trivial-symmetry-group)): a trefoil by hand; the polynomials of the Knot Atlas and Dynnikov and Shastin's formula (1); the Alexander matrix read off plat fronts and off the code; grid moves, the reverse and the mirror image; the writhe and the number of regions of the code. In `test_knot_diagrams.py`.
- **Angle structures** ([section 2.8](comparing_knots.md#28-testing-for-a-trivial-symmetry-group)): the figure eight knot, $`9_{42}`$ and a trefoil; every vertex of the solution set, on random equations. In `test_angle_structures.py`.
- **The test for a trivial symmetry group** ([section 2.8](comparing_knots.md#28-testing-for-a-trivial-symmetry-group)): the knots of Dynnikov and Shastin's Propositions 6.1 and 6.2, as grids and as plats; two-bridge knots and torus knots, which are never `'trivial'`; polynomials made to allow a period or a free period, and an example in print; the fast exclusion against the exact condition. In `test_symmetry_test.py`.
- **Transverse knots** ([section 2.9](transverse.md#29-transverse-knots-braids-and-augmentation-numbers)): Ng's Example 2.3 at all values of $`U`$ and $`V`$; the numbers, words and grids of Ng's table; the braid of Ng and Thurston's Figures 1 and 5; a count over all values of the $`a_{ij}`$ with matrices of numbers, from the definitions; Ng's Lemma 2.8; every split of a word; conjugations, stabilizations, transverse mirrors and grid moves; `'same'` with its conjugating braid or its chain of moves; $`sl = tb - rot`$ on the grids of the other tests and on `data/links.json`; limits and refusals. In `test_transverse.py`.
- **Equal and conjugate braids** ([section 2.9](transverse.md#29-transverse-knots-braids-and-augmentation-numbers)): the canonical factors, the meet and the pair of 4-braids printed by Birman, Ko and Lee, and their relations; normal forms against the action of the braid group on the free group; the ultra summit set against its definition; conjugate braids against the super summit sets in the classical generators; the braids of Ng's table; conjugating braids checked in both ways; limits and refusals. In `test_braid_conjugacy.py`.
- **Braid moves** ([section 2.9](transverse.md#29-transverse-knots-braids-and-augmentation-numbers)): the steps of the swap by normal forms and by the free group; chains with one wrong step; a chain by hand between 3 and 2 strands; braids and grids of the same row of Ng's table, and the two braids of a row, which never get a chain; closed 3-braids with a flype against Birman and Menasco's Theorem 3; random braids and what random steps make of them; augmentation numbers, which never differ along a chain; limits and refusals. In `test_braid_moves.py`.
- **Transverse stabilizations** ([section 2.9](transverse.md#29-transverse-knots-braids-and-augmentation-numbers)): the unknots of Ng's Example 2.3; braids and grids of Ng's table, with its numbers; stabilizations whose words do not show it; every chain replayed by an action on matrices, without the normal forms; the relation $`-1 - \mu`$ on random stabilizations; a count over all values of the $`a_{ij}`$ for a `'no'`; conjugations, stabilizations and transverse mirrors, which never turn `'yes'` into `'no'`; both orientations of plats; limits and refusals. In `test_transverse.py`, `test_braid_moves.py`.
- **Closed 3-braids** ([section 2.9](transverse.md#29-transverse-knots-braids-and-augmentation-numbers)): the symbols, Table II, Lemma 1 and Table III of Birman and Menasco; symbols against the search for a conjugation; all flype forms with small entries; the classes of all words with at most 8 letters; chains of braid moves, Alexander polynomials and augmentation numbers of the pairs that a flype joins; braids on 1 and 2 strands; a knot that is not invertible; contradictions, which are errors; limits and refusals. In `test_three_braids.py`, `test_transverse.py`.
- **Transverse links** ([section 2.10](transverse.md#210-transverse-links)): the matrices printed in EENS, pp. 20 and 21, and $`\phi_B(A) = \Phi^L_B A\, \Phi^R_B`$; a count over all values of the $`a_{ij}`$ with matrices of numbers, from the definitions; the equations of augmentation varieties of links printed by Aganagic, Ekholm, Ng and Vafa; the numbers of [section 2.9](transverse.md#29-transverse-knots-braids-and-augmentation-numbers) for knots; conjugations, rotations, stabilizations and grid moves, with the components followed; every choice of the leading strands; exchanges of the components of torus links; the comparison against all numbers in all orders; the order of the components that a conjugating braid or a chain of braid moves gives, against all numbers; $`sl = tb - rot`$ and the linking numbers on links of the atlas; limits and refusals. In `test_transverse_links.py`.
- **The moves behind an answer** ([section 2.11](comparing_knots.md#211-the-moves-behind-an-answer-step-by-step)): each step carried out again from the numbers of its move; the sentences for moves with known numbers; the edges, tb and rot of the grids and the words and components of the braids after every move; the grids of Dynnikov and Shastin's section 7 and of Ng's table; links on which a shorter way sends the components elsewhere; steps and certificates with one wrong number; the places of the crossings of a plat in its grid, and the letters of each column of a grid, by hand and found a second way on random grids; the names of the edges before the first move; numbers, letters and smaller grids that are wrong; the data read back from the page, and its script in Node (skipped without Node); for a transverse stabilization its last step, answers of other knots and wrong certificates; for Legendrian links the numbers of each component and the order of the components after every step, found a second way by walking along the grid, and letters that are exchanged. In `test_move_steps.py`.
- **Published examples and tables**: the differentials in Etnyre and Ng's survey; Sivek's two diagrams of $`m(10_{132})`$; the linearized polynomials of the trefoil and of $`m(8_{21})`$ from Melvin and Shrestha's *The nonuniqueness of Chekanov polynomials* (where one knot has two different polynomials); the linearized polynomials in Chongchitmate and Ng's atlas; Ekholm and Ng's half twist differentials; Avdek's examples. In `test_published_examples.py`, `test_lch_invariants.py`, `test_one_handles.py`, `test_rsft.py`.
- **Augmentation counts**: a brute force search over all assignments. In `test_lch_invariants.py`, `test_handle_augmentations.py`.
- **The differential from a sweep of the front** ([section 5.7](contact_homology.md#57-building-the-differential-by-a-sweep-of-the-front)): the unknot, the Hopf link, the trefoil and two more plats by hand; the DGA from the disks, over $`\mathbb{Z}`$ and mod 2 and 3, and the order of the terms, on `data/links.json`, random links and $`n`$-copies; $`\partial^2 = 0`$ on the words of a 3-copy; the numbers of terms and the limit. In `test_differential_sweep.py`.
- **The sweep and its table in the DGA** ([section 6.8](augmentations.md#68-listing-augmentations-by-a-sweep-of-the-front)): the trefoil and the Hopf link by hand; Henry and Rutherford's formula; the augmentations of the solver, and everything numbered by them; partial disks summed one by one. In `test_aug_sweep.py`, `test_aug_method.py`, `test_aug_table.py`.
- **The number of augmentations from rulings, and the choice made with it** (sections [6.4](augmentations.md#64-rulings-counting-augmentations-without-solving) and [6.8](augmentations.md#68-listing-augmentations-by-a-sweep-of-the-front)): the trefoil by hand; the sweep without its use of rulings, at all units, on 60 plats; the solver alone; shifts that change the count; limits, with and without 1-handles; the state of the DGA after a skipped search. In `test_aug_choice.py`.
- **Counts of linearized homology** over $`\mathbb{Z}/2`$: one augmentation at a time, from the solver's list and from a table. In `test_bitsliced.py`, `test_aug_method.py`.
- **Cancelling generators of the DGA before counting** ([section 7.2](linearized_homology.md#cancelling-generators-of-the-dga-first)): an example over $`\mathbb{F}_5`$ by hand; the counts of the whole DGA, and the numbers of augmentations from the sweep of the front; refusals. In `test_destabilize.py`.
- **Ruling polynomials** ([section 6.4](augmentations.md#64-rulings-counting-augmentations-without-solving)): hand counts; a brute force search over every choice of switches; the polynomials in Chongchitmate and Ng's atlas; Etnyre, Ng and Vértesi's count for twist knots; invariance under front Reidemeister I moves and under reflecting the front left to right; the number of augmentations the DGA code finds, as Henry and Rutherford predict. With 1-handles: a direct search from Leverson's definition, her Example 2.5, invariance under Gompf moves 4-6, and whether augmentations exist. In `test_rulings.py`.
- **The list of the rulings** ([section 6.4](augmentations.md#64-rulings-counting-augmentations-without-solving)): the trefoil, the figure eight knot and the Hopf link by hand, with the eyes at every crossing; all sets of crossings that the definition allows, on random plats, in the same order; the plat turned around; the limits. In `test_rulings.py`.
- **The page of the rulings** ([section 6.4](augmentations.md#64-rulings-counting-augmentations-without-solving)): rulings with a forbidden switch, a wrong eye or an open end, and lists with a ruling left out, there twice or in a wrong place, which are refused; the limit just large enough for the list; the data read back from the page, and its script in Node (skipped without Node), which compares the edges of the shaded eyes with the drawn strands. In `test_ruling_pages.py`.
- **Homotopy of augmentations and homotopy cardinality** (sections [6.5](augmentation_category.md#65-homotopy-of-augmentations) and [6.7](augmentation_category.md#67-homotopy-cardinality)): a brute force search over all maps $`K`$; NRSS's examples; for links, NRSS's formulas on small links and on the two-component atlas links; the sizes and numbers of classes against the classes listed one by one. In `test_homotopy.py`, `test_class_counts.py`, `test_nrss_links.py`.
- **The augmentation category** ([section 6.6](augmentation_category.md#66-the-augmentation-category)): a literal construction of the 2- to 5-copies of NRSSZ's Proposition 4.14 (`tests/aug_category_reference.py`); the $`A_\infty`$ relations; NRSSZ's sections 4.4.2 and 4.4.3; $`m(9_{45})`$; the Hopf link and the two-component unlink by hand; isomorphisms by listing elements; the unit and associativity of the products in every degree. In `test_aug_category.py`.
- **Telling knots apart by the augmentation category** ([section 6.6](augmentation_category.md#66-the-augmentation-category)): tables of dimensions and products of Legendrian mirrors; Chekanov's $`m(5_2)`$ pair; a knot against itself, with the other orientation and after cyclic permutations of a grid. In `test_aug_invariants.py`.
- **Obstructions to Lagrangian cobordisms** ([section 7.4](linearized_homology.md#74-obstructions-to-lagrangian-cobordisms)): Pan's examples, Proposition 5.7 and the proof of Theorem 5.19; each condition alone, on polynomials, on numbers of classes and on tables of dimensions; the inequality of the ruling polynomials with fractions; the number of augmentations against their list; Legendrian isotopies and opened crossings of positive braids (Casals and Ng), where a cobordism exists and no reason may be found; the last two tests again from the bilinearized homology; limits and refusals. In `test_cobordisms.py`.
- **Cancelling pairs of generators** ([section 7.2](linearized_homology.md#72-how-the-code-computes-it)): an example over $`\mathbb{F}_5`$ by hand; random complexes with a known homology; the chain map of every step; the order; refusals. In `test_cancelling.py`.
- **The page of the linearized homology** ([section 7.2](linearized_homology.md#72-how-the-code-computes-it)): the trefoil, $`m(5_2)`$ and $`m(8_{21})`$ (Melvin and Shrestha; Etnyre and Ng, Examples 4.3 and 4.6), and an example over $`\mathbb{F}_5`$ by hand; wrong steps, cycles, polynomials and lists, which are refused; on random plats: the first complex by substitution in sympy, the dimensions by counting all vectors, another order of cancelling, and for knots the front turned around and the symmetry of the dimensions; the data read back from the page, and its script in Node (skipped without Node). In `test_linearized_pages.py`.
- **Homology over $`\mathbb{Z}`$ and its torsion** ([section 7.5](linearized_homology.md#75-homology-over-the-integers-and-its-torsion)): Lipshitz and Ng's $`m(8_{21})`$ and their family; Bourgeois and Connolly's trefoil; their theorems and the ranks over $`\mathbb{F}_2`$, $`\mathbb{F}_3`$ and $`\mathbb{F}_5`$ on samples of augmentations; invariant factors against gcds of minors and against sympy; the search against a plain loop over all values; the check of an augmentation against the solver over $`\mathbb{F}_p`$; refusals. In `test_integral.py`.
- **Proving that there is no torsion** ([section 7.5](linearized_homology.md#proving-that-there-is-no-torsion)): small DGAs by hand; Lipshitz and Ng's positive knots, and their knots with torsion, which must not be proved; the matrices against the linearized differentials of augmentations; random DGAs against the homology at all their small augmentations; the time limit; refusals. In `test_no_torsion.py`. Strong Gröbner bases over $`\mathbb{Z}`$: ideals by hand, random ideals against values mod $`m`$, and all pairs of the complete basis. In `test_integer_groebner.py`.
- **Ng's $`L_\infty`$ operations** ([section 5.5](contact_homology.md#55-ngs-l-infinity-operations)): Ng's Hopf link and $`(2, 2n)`$ torus links; the master equation on random plats and on `data/links.json`; $`\ell_1`$ against the LCH differential over $`\mathbb{Z}`$; the part of $`\ell_2`$ without disks against Ng's count of arcs (Proposition 3.8); symmetry, the Leibniz rule and the relations for up to 4 inputs, on algebraic data with $`\ell_3 \neq 0`$; moving base points. In `test_l_infinity.py`, `test_l_infinity_plats.py`.
- **The Poisson bracket** on $`H_0`$ ([section 5.6](contact_homology.md#56-the-poisson-bracket-on-h_0)): the ring, lifts and brackets of plats of the unknot, the trefoil, the Hopf link and others; isomorphisms between plats of one link; refusals and bad data; the change of letters on algebraic data and on atlas links; on random plats: the Jacobi identity, the brackets with the relations, the classes of boundaries, of products and of $`\ell_2`$, and two orders of removing the pairs; which atlas links and links of `data/links.json` work. In `test_l_infinity_h0.py`.
- **Structural identities**: $`\partial^2 = 0`$ on every link that builds quickly; gradings of differentials; Euler characteristics; the agreement of the PDA grading formula with the grading from capping paths. In `test_dga.py`, `test_surgery_dga.py`, `test_one_handles.py`, `test_lch_invariants.py`, `test_rsft.py`.
- **Invariance**: different diagrams of the same link. In `test_lch_invariants.py`, `test_handle_augmentations.py`, `test_homotopy.py`, `test_class_counts.py`, `test_aug_category.py`, `test_rulings.py`, `test_surgery_homology.py`.
- **The surgery subpackage, piece by piece**: the necklace counts and the Connes complex; cancellation and certificates; the Hochschild complex against the normalized bar complex, the unknot, the stabilized unknot and 1-handles; the smaller complex of [section 11.6](symplectic_homology.md#116-symplectic-homology) against its definition and against the Hochschild complex, on random plats with and without 1-handles, and on Etgü and Lekili's ranks of the $`A_2`$ Milnor fiber; the Laurent handle model; conjugacy classes; the one-relator prediction against the computed ranks. In `test_surgery_*.py`, `test_surgery_cancel.py`, `test_surgery_hochschild.py`, `test_surgery_rotation_complex.py`, `test_surgery_laurent.py`, `test_groups.py`, `test_one_relator.py`.
- **Augmentations and linearized homology with 1-handles**. In `test_handle_augmentations.py`.
- **LCH of a sample of Petkova and Schwartz's atlas**: the run over all 2,696 of its diagrams. In `test_petkova_lch.py`.
- **The command-line tools and the web app**: expected behavior; `test_web_features.py` also checks that the disks drawn for each LCH generator add up to its differential over $`\mathbb{Z}`$, and that the Python code box runs. In `test_cli.py`, `test_web.py`, `test_web_app.py`, `test_web_features.py`, `test_class_counts.py`.
- **The drawing on the result page: lines, orientation arrows, base points, circles around chords, outlines of disks and boxes of 1-handles**: the plat asked for, and $`tb`$, the rotation numbers, the linking matrix and the terms of the differential, all read from the picture. In `test_web_drawing.py`.
- **The Alexander polynomial in the web app** ([section 2.8](comparing_knots.md#28-testing-for-a-trivial-symmetry-group)): values from Fox calculus on the crossings of the front; the text read back as a polynomial; the results page, the exports, the search, `/compare`, `/similar` and `/moves`; grids of size 40 and 41, links and 1-handles; two diagrams of one knot on both sides of the limit, and random diagrams of one knot, which must never count as different. In `test_alexander_web.py`.
- **The grid and the planar diagram code in the web app** ([section 2.8](comparing_knots.md#28-testing-for-a-trivial-symmetry-group)): the results page and the JSON export for copies, a reversed front and other orientations; links, 1-handles, a knot without crossings and one with 499; a plat made from a grid of another size and orientation; random grids typed into the form, which gives back $`tb`$, the rotation numbers and the linking numbers; `/compare` and the other exports, which do not use them. In `test_grid_and_code_web.py`.
- **The transverse pushoff in the web app** ([section 2.9](transverse.md#transverse-stabilizations)): $`sl`$, the braids and the answers of knots in both orientations, also with a reversed front; the links to the test, which stay with their rows after a flip and when two addresses share a saved result; the three answers, new and saved, and what they say; a grid of size 40 and one of size 41, links and 1-handles; waiting, Stop and limits; the Alexander polynomial of random knots from the reduced Burau matrices of their braids; the other exports, the lists and the tables of `/compare`, which do not use the pushoff. In `test_pushoff_web.py`.
- **The comparison of two transverse pushoffs in the web app** ([section 2.9](transverse.md#comparing-two-transverse-knots)): the grids of the first row of Ng's table with its numbers, for all four choices of orientations, reached by the links of the page; Birman and Menasco's first row of Table III; Chekanov's two knots; exchanged sides; what each answer says and does not say; $`sl`$ and the Alexander polynomials of the braids behind a "same" on random knots, and the moves checked again; a knot and its reversed front, which must not be "different" for both orientations; refusals at either side; waiting, Stop and limits, apart from `/moves` for the same two knots; the steps against `steps_page`; the link on `/compare`. In `test_pushoff_pairs.py`.
- **The web app's search for moves between two knots** ([section 2.7](comparing_knots.md#27-comparing-legendrian-knots-by-grid-moves)): the pairs of Dynnikov and Shastin's Propositions 7.1 and 7.4, which must never be `'same'`; the front turned around, and rotation numbers of opposite signs; Jones and ruling polynomials, which agree whenever the answer is `'same'`, on random diagrams of one knot and of two knots with the same tb and $`\vert \mathrm{rot} \vert`$; the page of steps against `save_steps`; certificates that are refused, grids that are too large, limits, Stop and saved answers. In `test_moves_pages.py`, `test_browser.py`.
- **The web app's search for moves between two links** ([section 2.7](comparing_knots.md#two-links-in-the-web-app)): pairs with known reversed components and a known order of the components; the pairs in the table of [Diagrams with the same classical invariants](../atlas_links.md#diagrams-with-the-same-classical-invariants); links drawn twice, which are never `'different'`; other orientations and the two links exchanged, which do not change whether the answer is `'different'`; grids that are too large for some choices or rounds; the Python code; refusals, limits, Stop and saved answers. In `test_link_moves_pages.py`.
- **The reasons for "different" from augmentations** ([section 2.7](comparing_knots.md#27-comparing-legendrian-knots-by-grid-moves)): pairs of knots in both orders, and the same counts from other options; the ruling polynomials of a knot with augmentations and of one without; the rows and columns of the table of bilinearized polynomials of a knot and its Legendrian mirror; a difference in only one orientation; each limit; and random diagrams of one knot, which must never count as different. In `test_moves_augmentations.py`.
- **The scripts of the web pages: the plat editor, the marks in the drawing, a page that waits for a search, and the page around the browser version**: expected behavior, in Node on a small stand-in for a browser (skipped without Node). In `test_page_scripts.py`.
- **The bilinearized homology of one pair**: the older `ChainComplex` path. In `test_dga.py`.
- **The bilinearized homology of all pairs at once** ([section 7.2](linearized_homology.md#72-how-the-code-computes-it)): one pair at a time, also where $`\partial^2 \ne 0`$; the ranks of random matrices; small DGAs by hand; the 256 pairs of $`m(8_{21})`$ in Bourgeois and Galant's Example 3.4. In `test_bilinearized.py`.
- [How the code works](../code_explanation.md) and the other pages in `docs/`: their own examples. In `test_docs.py`.

**Running them.**

- Tests that take more than a few seconds are marked `slow` and left out of the default run. `python -m pytest -m slow`
  runs them, and `-m ""` runs everything. A change to `src/legendrian_links/data/` needs the slow tests too, since
  some of them list every example.
- `-n auto` runs the tests in parallel, with `pytest-xdist` from the `dev` extra. A few slow tests take much longer than
  the rest, so add `--dist worksteal` for them: an idle worker then takes over tests that wait behind a long one. On
  GitHub the fast tests take 2 to 3 minutes and the slow ones about 8 minutes.
- On GitHub, every push and pull request runs `ruff check .`, `mypy`, `mypy --platform win32` and the default
  tests. The slow tests run on pull requests, every Monday and on demand. A new push cancels the older runs of the
  same branch or pull request, but never a run on `master`, a scheduled run or a manual one.
- Most functions have type hints, and `mypy` (configured in `pyproject.toml`) checks them, so a change that breaks a
  type fails the check like a failing test.

### 12.6 Logging

Every module logs through `utils.get_logger`. At the default level (INFO) the main steps log when they start and
end, and summaries such as the number of disks and augmentations. Set `LEGENDRIAN_LINKS_LOG_LEVEL=DEBUG` for every
disk, every node of the augmentation search and, with `spec_poly`, every pair of augmentations, which is useful for
finding where a long computation spends its time.
