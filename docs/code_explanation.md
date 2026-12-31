# How the code works: the mathematics, the algorithms and the architecture

[Documentation](README.md)

These pages explain what `legendrian_links` computes and how it computes it. They cover three things:

- **the mathematics** behind the code: Legendrian links, plat diagrams, Legendrian contact homology (LCH), the
  planar diagram algebra (PDA), which the code calls RSFT (`rsft`), and contact and symplectic homology after
  surgery;
- **the algorithms** the code uses to find disks, augmentations and homology;
- **the architecture**: how the modules fit together.

They are companions to two other documents.

- The [README](../README.md) says how to install and run the program, and the [documentation](README.md) lists its
  options.
- The [trefoil walkthrough](trefoil_walkthrough.md) follows one example through the LCH computation, function by
  function. These pages often point to it instead of repeating it.

**What you should know first.** Some familiarity with Legendrian knots helps: front and Lagrangian projections,
Reeb chords and the Chekanov–Eliashberg DGA. The best place to learn these is
[Etnyre and Ng's survey *Legendrian contact homology in R^3*](https://arxiv.org/abs/1811.10966), which is very
well written. Where these pages give only a short account of a piece of LCH, they point to the relevant part of
the survey. The code follows the survey's sign and $`t`$ conventions.

**How to read these pages.** The 15 sections are spread over 12 pages, listed under [Contents](#contents). They build on
each other.

| Sections | What they cover | Read them if you... |
|---|---|---|
| 2.1 to 2.6, 3 and 4 | The objects everything else uses: the diagram, the gradings and the disks. | want to know how a link becomes data. Everyone should read these. |
| 2.7 to 2.11 | Comparing Legendrian knots and links, and transverse knots and links by braids. | use `compare_legendrian_knots`, `compare_legendrian_links`, `transverse.py` or `transverse_links.py`. They need only section 2.6, except the part on links in section 2.7, which also uses the DGA, augmentations and linearized homology. Nothing later needs them. |
| 5 to 8 | Legendrian contact homology: the DGA, its augmentations, the rulings that count them, (bi)linearized homology, and links in $`\#^k (S^1 \times S^2)`$. | use the LCH side of the program. |
| 9 and 10 | The planar diagram algebra (PDA) and its spectral sequences. | use the PDA side (`set_rsft`). |
| 11 | The surgery subpackage: contact and symplectic homology after Legendrian surgery. | use `legendrian-surgery` or `compute_symplectic_homology`. |
| 12 to 15 | Architecture, conventions, limitations and references. | want to change the code, or look something up. |

![A map of the sections. Sections 2 to 4 (diagrams, gradings, disks) lead to section 5 (the LCH DGA) and to section 9 (the PDA). Section 5 leads to 6 (augmentations), which leads to 7 ((bi)linearized homology), and to 8 (1-handles), which leads to 11 (surgery). Section 9 leads to 10 (spectral sequences). Sections 12 to 15 are reference, to read any time](figures/reading_map.svg)

*Each arrow points from a section to one that builds on it. Section 11 uses sections 5 and 8.*

Paragraphs labeled **Implementation note** (how a step is made fast), **Portability note** (where a step is skipped
on some platforms) or **History** (an older method, for readers who knew it) can be skipped: nothing later depends
on them. [Section 13](code_explanation/reference.md#13-conventions-in-one-place) lists the symbols and words that have more than one meaning.

**Checking the examples.** Every code block on these pages was run on this version of the code, and the outputs are
copied from that run. `tests/test_docs.py` runs them again with the other tests, so they also run on GitHub. The examples
of a page share one Python session, which the top of the page starts. On this page it starts with

```pycon
>>> import logging
>>> logging.disable(logging.CRITICAL)    # the code prints log messages for every step
>>> import legendrian_links as ll

```

## Contents

Section 1 is on this page. Each other section is on the page that heads its list. The numbers are older than the pages, so a page can have sections that do not follow each other, such as 2.7, 2.8 and 2.11.

- [1. The big picture](#1-the-big-picture)

**[Diagrams, gradings and disks](code_explanation/diagrams.md)**

- [2. Legendrian links and plat diagrams](code_explanation/diagrams.md#2-legendrian-links-and-plat-diagrams)
    - [2.1 Fronts, Lagrangian projections and Reeb chords](code_explanation/diagrams.md#21-fronts-lagrangian-projections-and-reeb-chords)
    - [2.2 Plat diagrams](code_explanation/diagrams.md#22-plat-diagrams)
    - [2.3 From the front to the Lagrangian projection: Ng's resolution](code_explanation/diagrams.md#23-from-the-front-to-the-lagrangian-projection-ngs-resolution)
    - [2.4 Orientations and base points](code_explanation/diagrams.md#24-orientations-and-base-points)
    - [2.5 n-copies](code_explanation/diagrams.md#25-n-copies)
    - [2.6 Grid diagrams as input](code_explanation/diagrams.md#26-grid-diagrams-as-input)
- [3. Maslov potentials and gradings](code_explanation/diagrams.md#3-maslov-potentials-and-gradings)
    - [3.1 The Maslov potential](code_explanation/diagrams.md#31-the-maslov-potential)
    - [3.2 Gradings of chords](code_explanation/diagrams.md#32-gradings-of-chords)
- [4. Disks](code_explanation/diagrams.md#4-disks)
    - [4.1 What is counted](code_explanation/diagrams.md#41-what-is-counted)
    - [4.2 Slicing disks into columns](code_explanation/diagrams.md#42-slicing-disks-into-columns)
    - [4.3 The search](code_explanation/diagrams.md#43-the-search)

**[Comparing Legendrian knots](code_explanation/comparing_knots.md)**

- [2.7 Comparing Legendrian knots by grid moves](code_explanation/comparing_knots.md#27-comparing-legendrian-knots-by-grid-moves)
- [2.8 Testing for a trivial symmetry group](code_explanation/comparing_knots.md#28-testing-for-a-trivial-symmetry-group)
- [2.11 The moves behind an answer, step by step](code_explanation/comparing_knots.md#211-the-moves-behind-an-answer-step-by-step)

**[Transverse knots and links](code_explanation/transverse.md)**

- [2.9 Transverse knots, braids and augmentation numbers](code_explanation/transverse.md#29-transverse-knots-braids-and-augmentation-numbers)
- [2.10 Transverse links](code_explanation/transverse.md#210-transverse-links)

**[Legendrian contact homology](code_explanation/contact_homology.md)**

- [5. Legendrian contact homology](code_explanation/contact_homology.md#5-legendrian-contact-homology)
    - [5.1 The DGA](code_explanation/contact_homology.md#51-the-dga)
    - [5.2 Signs](code_explanation/contact_homology.md#52-signs)
    - [5.3 The variables t_j](code_explanation/contact_homology.md#53-the-variables-t_j)
    - [5.4 Example: the Hopf link over Z](code_explanation/contact_homology.md#54-example-the-hopf-link-over-z)
    - [5.5 Ng's L-infinity operations](code_explanation/contact_homology.md#55-ngs-l-infinity-operations)
    - [5.6 The Poisson bracket on H_0](code_explanation/contact_homology.md#56-the-poisson-bracket-on-h_0)
    - [5.7 Building the differential by a sweep of the front](code_explanation/contact_homology.md#57-building-the-differential-by-a-sweep-of-the-front)
- [8. Links in connected sums of $`S^1 \times S^2`$ (1-handles)](code_explanation/contact_homology.md#8-links-in-connected-sums-of-s1-x-s2-1-handles)

**[Augmentations and rulings](code_explanation/augmentations.md)**

- [6. Augmentations](code_explanation/augmentations.md#6-augmentations)
    - [6.1 What an augmentation is](code_explanation/augmentations.md#61-what-an-augmentation-is)
    - [6.2 Setting t_j = -1](code_explanation/augmentations.md#62-setting-t_j---1)
    - [6.3 Solving the polynomial equations: the search tree](code_explanation/augmentations.md#63-solving-the-polynomial-equations-the-search-tree)
    - [6.4 Rulings: counting augmentations without solving](code_explanation/augmentations.md#64-rulings-counting-augmentations-without-solving)
    - [6.8 Listing augmentations by a sweep of the front](code_explanation/augmentations.md#68-listing-augmentations-by-a-sweep-of-the-front)

**[Homotopy of augmentations and the augmentation category](code_explanation/augmentation_category.md)**

- [6.5 Homotopy of augmentations](code_explanation/augmentation_category.md#65-homotopy-of-augmentations)
- [6.6 The augmentation category](code_explanation/augmentation_category.md#66-the-augmentation-category)
- [6.7 Homotopy cardinality](code_explanation/augmentation_category.md#67-homotopy-cardinality)

**[Linearized homology](code_explanation/linearized_homology.md)**

- [7. Linearized and bilinearized homology](code_explanation/linearized_homology.md#7-linearized-and-bilinearized-homology)
    - [7.1 The idea](code_explanation/linearized_homology.md#71-the-idea)
    - [7.2 How the code computes it](code_explanation/linearized_homology.md#72-how-the-code-computes-it)
    - [7.3 A second example: the figure eight knot](code_explanation/linearized_homology.md#73-a-second-example-the-figure-eight-knot)
    - [7.4 Obstructions to Lagrangian cobordisms](code_explanation/linearized_homology.md#74-obstructions-to-lagrangian-cobordisms)
    - [7.5 Homology over the integers and its torsion](code_explanation/linearized_homology.md#75-homology-over-the-integers-and-its-torsion)

**[The planar diagram algebra and spectral sequences](code_explanation/planar_diagram_algebra.md)**

- [9. The planar diagram algebra (RSFT in the code)](code_explanation/planar_diagram_algebra.md#9-the-planar-diagram-algebra-rsft-in-the-code)
    - [9.1 What "RSFT" means in this code](code_explanation/planar_diagram_algebra.md#91-what-rsft-means-in-this-code)
    - [9.2 Generators: admissible cyclic words](code_explanation/planar_diagram_algebra.md#92-generators-admissible-cyclic-words)
    - [9.3 The differential: inscribing disks into PD(w)](code_explanation/planar_diagram_algebra.md#93-the-differential-inscribing-disks-into-pdw)
    - [9.4 How the code computes the differential](code_explanation/planar_diagram_algebra.md#94-how-the-code-computes-the-differential)
    - [9.5 Which algebra?](code_explanation/planar_diagram_algebra.md#95-which-algebra)
    - [9.6 Example: the polyfillable link](code_explanation/planar_diagram_algebra.md#96-example-the-polyfillable-link)
- [10. Filtrations and spectral sequences](code_explanation/planar_diagram_algebra.md#10-filtrations-and-spectral-sequences)
    - [10.1 Why a spectral sequence](code_explanation/planar_diagram_algebra.md#101-why-a-spectral-sequence)
    - [10.2 The convention](code_explanation/planar_diagram_algebra.md#102-the-convention)
    - [10.3 How the code computes the pages](code_explanation/planar_diagram_algebra.md#103-how-the-code-computes-the-pages)

**[Contact homology after surgery](code_explanation/surgery.md)**

- [11. Contact homology after Legendrian surgery](code_explanation/surgery.md#11-contact-homology-after-legendrian-surgery)
    - [11.1 The mathematics](code_explanation/surgery.md#111-the-mathematics)
    - [11.2 Why the code needs action weights](code_explanation/surgery.md#112-why-the-code-needs-action-weights)
    - [11.3 The steps in code](code_explanation/surgery.md#113-the-steps-in-code)
    - [11.4 Cancelling generators](code_explanation/surgery.md#114-cancelling-generators)
    - [11.5 Proofs of vanishing and growth rates](code_explanation/surgery.md#115-proofs-of-vanishing-and-growth-rates)

**[Symplectic homology](code_explanation/symplectic_homology.md)**

- [11.6 Symplectic homology](code_explanation/symplectic_homology.md#116-symplectic-homology)
- [11.7 The Laurent handle model](code_explanation/symplectic_homology.md#117-the-laurent-handle-model)
- [11.8 Splitting by conjugacy class](code_explanation/symplectic_homology.md#118-splitting-by-conjugacy-class)

**[Code architecture](code_explanation/architecture.md)**

- [12. Code architecture](code_explanation/architecture.md#12-code-architecture)
    - [12.1 The modules](code_explanation/architecture.md#121-the-modules)
    - [12.2 The life of a PlatDiagram](code_explanation/architecture.md#122-the-life-of-a-platdiagram)
    - [12.3 Mixins](code_explanation/architecture.md#123-mixins)
    - [12.4 One DGA class for both theories](code_explanation/architecture.md#124-one-dga-class-for-both-theories)
    - [12.5 Tests](code_explanation/architecture.md#125-tests)
    - [12.6 Logging](code_explanation/architecture.md#126-logging)

**[Conventions, limitations and references](code_explanation/reference.md)**

- [13. Conventions in one place](code_explanation/reference.md#13-conventions-in-one-place)
- [14. Known limitations and open questions](code_explanation/reference.md#14-known-limitations-and-open-questions)
- [15. References](code_explanation/reference.md#15-references)

## 1. The big picture

The input to the program is a *plat diagram*: a number of strands and a list of crossings. A link can also be given
as a grid diagram, which the code first turns into a plat ([section 2.6](code_explanation/diagrams.md#26-grid-diagrams-as-input)). Everything else is computed from the plat.
Here is the path the data takes, with the module that does each step.

![The pipeline: a grid or a plat becomes a PlatDiagram. Its front alone gives the ruling polynomial (rulings.py). It feeds the LCH DGA, the RSFT DGA (PDA) and the QuiverDGA of the surgery code. Both DGAs are algebra.DGA objects, which also give homotopy classes of augmentations and the augmentation category (homotopy.py, aug_category.py). The QuiverDGA's cyclic and Hochschild complexes give contact and symplectic homology](figures/pipeline.svg)

A `PlatDiagram` holds the first three steps: building one computes the diagram, the invariants of the link and the
disks ([section 12.2](code_explanation/architecture.md#122-the-life-of-a-platdiagram) lists the steps). Then `set_lch()` and `set_rsft()` build the two DGAs, and each DGA finds its
own augmentations and homology. Rulings ([section 6.4](code_explanation/augmentations.md#64-rulings-counting-augmentations-without-solving)) branch off early: they need only the front. For example, for the trefoil this prints the number of augmentations to
$`\mathbb{Z}/2`$ and the distinct linearized Poincaré polynomials:

```pycon
>>> pd = ll.PlatDiagram(n_strands=4, front_crossings=[1, 1, 1])    # the right-handed trefoil
>>> pd.set_lch(coeff_mod=2)
>>> pd.lch_dga.n_augs, pd.lch_dga.lin_poly_list
(5, [q + 2])

```

The trefoil has 5 augmentations to $`\mathbb{Z}/2`$, and every one of them has linearized Poincaré polynomial $`q + 2`$. The
[trefoil walkthrough](trefoil_walkthrough.md) explains each step of this computation in detail. These pages look instead at the ideas behind
each step and at the choices the code makes, using several small examples.

The surgery subpackage ([section 11](code_explanation/surgery.md#11-contact-homology-after-legendrian-surgery)) starts from the integer LCH DGA (built if needed). It does three things:

- it bounds the contact homology of the 3-manifold made by Legendrian surgery on the link;
- it computes the symplectic homology of the 4-manifold made by attaching 2-handles along the link;
- it can first shrink the DGA by cancelling pairs of generators.
