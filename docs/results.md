# Results

[Documentation](README.md)

What the code has been checked against, what came out, and how to run the checks again. The small checks are tests
in this repository; the full atlas runs took hours and were run with scripts kept outside the repository (each
section says which). All runs below were made in December 2026.

| Check | Size | Result | In the repo |
|---|---|---|---|
| [Two-component link atlas](#two-component-link-atlas) | 215 diagrams | conversions checked, LCH profiles stored | `tests/test_atlas_links.py`, `docs/atlas_links.md` |
| [Enhanced Legendrian knot atlas](#enhanced-legendrian-knot-atlas) | 138 diagrams, 436 rows | 434 match, 0 disagree, 2 unfinished | `tests/test_lch_invariants.py` |
| [Petkova–Schwartz atlas](#petkovaschwartz-atlas) | 2,696 diagrams | every grading done; 6,014 symmetry pairs agree | `tests/test_petkova_atlas.py`, `tests/test_petkova_lch.py` |
| [HOMFLY and Kauffman polynomials](#augmentation-counts-against-homfly-and-kauffman) | 2,419 diagrams | 0 disagree | rulings vs counts in `tests/test_lch_invariants.py` |
| [Published DGAs and examples](#published-dgas-and-examples) | 11 papers | all agree (one omission found in a paper) | `tests/test_published_examples.py`, `tests/test_integral.py`, `tests/test_transverse.py`, `tests/test_transverse_links.py`, `tests/test_braid_conjugacy.py`, `tests/test_braid_moves.py`, `tests/test_three_braids.py` |
| [Separating Legendrians](#separating-legendrians-with-the-same-classical-invariants) | 7,700 pairs | 609 proven distinct | no |
| [Symplectic homology](#symplectic-homology) | 5 manifolds | matches the known answers | `tests/test_surgery_hochschild.py`, `tests/test_surgery_laurent.py` |

Run the fast tests with `python -m pytest -n auto` and the slow ones with
`python -m pytest -m slow -n auto --dist worksteal` (2 to 3 minutes and about 8 minutes on GitHub). Without
`-n auto` the tests run one after another, the slow ones in 12 to 20 minutes.

## Two-component link atlas

The whole Chongchitmate–Ng atlas of two-component Legendrian links (215 diagrams, 56 link types) was read from the
atlas, converted from grids to plats, and run through the LCH code at nine relative gradings of the two components.
[atlas_links.md](atlas_links.md) has the details and the findings, including three labelling slips in the atlas.

- Data: `src/legendrian_links/data/atlas_two_component_links.json`; LCH results:
  `src/legendrian_links/data/atlas_lch_profiles.json`.
- Reproduce one diagram: `legendrian-atlas-scan L6a1_1 L6a1_2 --shifts -4 4`.
- Tests: `python -m pytest -m slow tests/test_atlas_links.py`.

## Enhanced Legendrian knot atlas

All 138 knot diagrams of the Chongchitmate–Ng atlas (2026 edition, with graded ruling polynomials and linearized
homology for every grading), each plat recomputed from its grid. For each diagram and each grading m (0, 1, 2, every
m the atlas lists and every divisor of 2|r|), the LCH DGA (t = −1) graded mod m was compared with the atlas:

- **Augmentation counts** against the ruling polynomials, by Ng–Sabloff and Henry–Rutherford,
  #Aug_m(F_q) = q^c R^m(q^{1/2} − q^{−1/2}): 418 exact checks and 66 checks at q = 2 and 3, all pass.
- **Linearized homology** over Z/2 (the set of Poincaré polynomials) equals the atlas's on every row. For 30 rows
  at m = 1 (2 million to 970 million augmentations) only part of the augmentations were used; the polynomials found
  are exactly the atlas list on all 30.
- 434 of 436 rows match, none disagree. Unfinished: 15n41185-1 over Z/3 at m = 0 and m = 2 (the augmentation search
  ran out of 4.5 GB of memory after 1 hour 45 minutes). Its Z/2 counts and linearized homology match.

This run found two bugs, both fixed in pull request 16: `set_aug_data` found no augmentation equations when
`grading_mod = 1`, and the Groebner time limit could raise `TimeoutError` after the block had finished.

- Tests: `TestLinearizedHomology.test_chongchitmate_ng_atlas` and `TestAugmentations` in
  `tests/test_lch_invariants.py`.
- Full run: the scripts and results are kept with the project data (`atlas-data/ng-enhanced-2026/`).

## Petkova–Schwartz atlas

The 2,696 Legendrian knot diagrams of arc index 10 of Petkova and Schwartz (466 knot types, 8 to 17 crossings).
Their grid rows count from the bottom, so a grid is read as `X[::-1], O[::-1]`; read from the top it gives the mirror
(`tests/test_petkova_atlas.py` checks this, and checks tb, r and the Jones polynomial of every diagram).

For each diagram and each grading m (0, 1, 2 and every divisor of 2|r|): the number of m-graded augmentations over
Z/2 and the set of linearized homology polynomials. Every (diagram, m) finished. When there were more than 50,000
augmentations, the polynomials of this run come from a 30-second random sample, so the list is a lower bound; this
happened for 2,352 of the m = 1 runs, 23 of the m = 2 runs and 14 of the m = 0 runs. The largest m = 1 run is G2436
(13n1692), with 2,542,620,639,232 augmentations. Exact m = 1 lists now exist for 2,252 of the 2,352 grids sampled at
m = 1; G2436 is not one of them.

- **Check:** pairs that Petkova–Schwartz list as each other's Legendrian mirror, reverse or mirror-reverse must have
  the same normalized counts and linearized homology. All 6,014 pairs agree.
- Tests: `tests/test_petkova_lch.py` checks 11 diagrams, one or two per crossing group, against the full run
  (2 are marked slow).
- Full run: the scripts and results (one JSON line per diagram and grading) are kept with the project data
  (`atlas-data/petkova-schwartz-2023/lch-run/`).

## Augmentation counts against HOMFLY and Kauffman

By Rutherford (math/0511097) the ungraded ruling polynomial of a Legendrian knot is read off its Kauffman
polynomial, and the 2-graded one off its HOMFLY polynomial, at maximal tb; with Henry–Rutherford (arXiv:1308.4662)
this predicts the augmentation counts at m = 1 and m = 2. For 2,419 Petkova–Schwartz diagrams (up to 13 crossings,
polynomials from KnotInfo) the counts from the run above agree with the prediction; none disagree.

Petkova–Schwartz's names for 8 to 10 crossing knots are not KnotInfo's, so knots were identified by their Jones
polynomial. Where two knots share one (10n14 and 10n32 are the mirrors of 10_137 and 10_155), the 2-graded
augmentation counts tell them apart. Since the m = 1 and m = 2 counts depend only on the knot type, they cannot
separate two Legendrians of the same type.

- Tests: the HOMFLY and Kauffman comparison is not in the repo (it was run with scripts kept with the project data,
  `published-examples/homfly-kauffman/`). `TestAugmentations.test_rulings_predict_augmentation_count` in
  `tests/test_lch_invariants.py` checks the step behind it, counts against graded rulings, on smaller knots.

## Published DGAs and examples

| Source | What is checked | Result | Test |
|---|---|---|---|
| Sivek, arXiv:1012.5038 | the two m(10_132) DGAs (one with vanishing contact homology), from an independent program | differentials agree, up to signs of generators | `TestSivekM10132` |
| Etnyre–Ng, arXiv:1811.10966 | unknot and trefoil differentials, signs and powers of t | agree exactly | `TestEtnyreNg` |
| Lipshitz–Ng, arXiv:2308.13482 | torsion in linearized LCH: m(8_21) and Λ_1 to Λ_4 over F_2, F_3, F_5, F_7 | 170 cases agree | no |
| Lipshitz–Ng, arXiv:2308.13482v2, Sections 2.2.1 and 2.3.1 | the linearized homology over Z of m(8_21) and Λ_1 to Λ_4, with Z/n for several n up to 10^30 | all groups agree | `TestPublishedHomology` |
| Bourgeois–Connolly, arXiv:2510.22360v1, Example 4.1 | the bilinearized homology over Z of a pair of augmentations of the trefoil, Z + Z/n in degree 0, for several n up to 10^30 | agrees | `TestPublishedHomology` |
| Ng, arXiv:1010.0451v2, table on pp. 31 and 32 | the augmentation numbers over F_3 of 10 pairs of transverse knots, from the 20 braids and again from the 20 grids | all agree | `test_transverse.py` |
| Ng, arXiv:1010.0451v2, table on pp. 31 and 32 | the braid and the grid of a row are the same transverse knot: five rows (one each of m(7_6), 9_44 and 12n_591, both of m(10_145)) whose shortened braids are not conjugate or have different numbers of strands | a chain of braid moves is found for all five, and none between the two braids of any of the 10 pairs | `test_braid_moves.py` |
| Birman–Menasco, arXiv:math/0703669v3, Theorem 3 and p. 4 | closed 3-braids σ1^u σ2^v σ1^w σ2^e and σ1^w σ2^v σ1^u σ2^e with 2 ≤ abs(u), abs(v), abs(w) ≤ 4: for e = -1, 14 pairs of different transverse knots (Theorem 3); for e = 1, 34 pairs of the same transverse knot (p. 4) | no chain of braid moves for the 14, and a chain for all 34 | `test_braid_moves.py` |
| Birman–Menasco, arXiv:0802.1072v2, Table II and Lemma 1 | the symbols of the closed 3-braids σ1^u σ2^v σ1^w σ2^e with a non-degenerate flype, for all 8 rows and abs(u), abs(v), abs(w) ≤ 6; which flypes are non-degenerate, and which classes with a negative flype also admit a positive one, for abs(u), abs(v), abs(w) ≤ 5 | all agree | `test_three_braids.py` |
| Birman–Menasco, arXiv:0802.1072v2, Table III | the 20 pairs of closed 3-braids of the same knot type that are different transverse knots, and their self-linking numbers | all agree | `test_three_braids.py` |
| Aganagic–Ekholm–Ng–Vafa, arXiv:1304.5778v2, p. 48, Sections 7.1 and 7.3 and p. 121 | the equations of the augmentation varieties of the Hopf link, T(2,4), T(2,6), T(3,3), the Whitehead link and the connected sum of two Hopf links: they hold at every point over F_3 (for T(2,6) over F_5, for the Hopf link and T(2,4) over both) where the transverse homology of the braid has a ring map to the field | all agree | `TestPrintedVarieties` |
| Birman–Ko–Lee, arXiv:math/9712211v2, pp. 18, 26 and 30 | the canonical factors of the braids on 4 strands, the meet of two factors, and two 4-braids with the same inf, sup and size of the super summit set that are not conjugate | all agree | `test_braid_conjugacy.py` |
| arXiv:2103.03951, Prop. 4.1 | twist knots have q² − q + 1 augmentations over F_q, up to a power of q that depends on the diagram | 5 twist knots (5 to 13 crossings), 20 cases agree | no |
| Henry–Rutherford | right trefoil: q² + 1 augmentations over F_q | agrees for q up to 13 | no |

The torsion paper's list of differentials for Λ_k leaves out d a2; with it as printed d² ≠ 0, and d a2 = a4 a6 fixes
this. Our own m(8_21) plat (`m8_21` in `links.json`) shows the torsion in the paper's degrees: over F_p, p² of its
augmentations have the larger linearized homology.

The twist knot family of the paper is our 4-strand plats `[1,2,0,2,0,1,1,0,2] + [1,1,2,0]*k + [2,1]` (atlas A0009
and A0027 for k = 0, 1). The atlas's other diagrams of the same knots (A0008, A0024) have q^c augmentations only, so
they are different Legendrians.

The paper-only checks were run with short scripts kept with the project data (`published-examples/`); each types in
the paper's DGA or plat and compares counts and homology.

## Separating Legendrians with the same classical invariants

Petkova–Schwartz group their diagrams by knot type, tb and r, and note (their Remark 3.2) that the GRID invariants
separate none of the pairs in a group. The 7,700 pairs of grids in the same group split as follows:

| Pairs | Status |
|---|---|
| 609 | proven to be different Legendrians |
| 1,788 | related by the symmetries Petkova–Schwartz list |
| 4,846 | complete and equal counts and linearized homology |
| 370 | some linearized homology list is still sampled: for 366 an m = 1 list, for the other 4 only an m = 0 or m = 2 list |
| 87 | neither grid has augmentations |

- **Counts and linearized homology** prove 605 of the 609 pairs different.
- **Bilinearized homology** proves the other 4, among the m14n21069 grids with tb 1 and r 0: G1717 and G1718 differ
  from G1719 and G1720 in the set of Z-graded bilinearized polynomials over F_2, a Legendrian invariant by Bourgeois
  and Chantraine ([arXiv:1210.7367](https://arxiv.org/abs/1210.7367), Theorem 1.1).
- **No more pairs** were separated by the exact m = 1 lists or by counts over Z/3 at m = 0 and m ≥ 3.

Equal invariants do not show that two grids are the same Legendrian.

## Symplectic homology

`compute_symplectic_homology` ([Symplectic homology](symplectic_homology.md)) computes SH of the 4-manifold built by attaching
2-handles along the link, and with 1-handles. Where X = T*Q, SH_j is H_j(LQ; Q), the homology of the free loop
space.

| X | Answer | What the code gives | Test |
|---|---|---|---|
| T*S^2 (tb −1 unknot) | 1 in every degree j ≥ 0 | 1, 1, 1, ... | `tests/test_surgery_hochschild.py` |
| B^4 (stabilized unknot) | 0 | 0 | `tests/test_surgery_hochschild.py` |
| A_2 Milnor fibre (Hopf link) | 2 in every degree j ≥ 0 (Etgü–Lekili, arXiv:1502.07922, Cor. 42) | 2, 2, 2 in degrees 0 to 2 at caps 6 to 10; 2 in degrees 0 to 6, stable, at cap 30 | `TestValues.test_hopf` and `test_hopf_higher_degrees` (slow, degrees 0 to 4 at cap 20) in `tests/test_surgery_hochschild.py` |
| T*T^2 (Etgü–Lekili, arXiv:1703.04515, Fig. 9) | 1, 2, 1 in every loop class | 1, 2, 1 in 5 classes at weight 10 to 14 | `TestTStarT2` (slow) in `tests/test_surgery_laurent.py` |
| T*Σ_2 (Etgü–Lekili §4.1) | contractible loops 1, 4, 1; other classes 1, 1 | contractible loops 1, 4 and the class of u0 1, 1, stable by cap 6; the degree 2 class of contractible loops as an explicit cycle of weight 22 (no degree 2 cycle up to weight 17), and 1, 4, 1 predicted from group homology | `TestConjugacyClasses` in `tests/test_surgery_laurent.py`, `tests/test_one_relator.py` |

The T*T^2 and T*Σ_2 answers need `handle_model='laurent'`, which turns each 2-strand handle into an invertible
letter ([how it works, section 11.7](code_explanation/symplectic_homology.md#117-the-laurent-handle-model)). With the default model the contractible-loop SH^0 class of T*T^2
is born at a weight between 13 and 22, beyond what can be computed. T*Σ_g needs the split by conjugacy class of
π_1 (section 11.8), since each H_1 class holds infinitely many free homotopy classes of loops.

To reproduce (the last one takes about 30 seconds):
```
from legendrian_links import PlatDiagram
from legendrian_links.surgery import compute_symplectic_homology

# T*S^2: {0: 1, 1: 1, 2: 1, 3: 1, 4: 1}
print(compute_symplectic_homology(PlatDiagram(n_strands=2, front_crossings=[]), range(0, 5), 8, window=4).h)
# The Hopf link: {0: 2, 1: 2, 2: 2}
print(compute_symplectic_homology(PlatDiagram(n_strands=4, front_crossings=[1, 1]), range(0, 3), 8, window=4).h)
# T*T^2, contractible loops: {0: 1, 1: 2, 2: 1}
t_star_t2 = PlatDiagram(n_strands=8, num_strands_per_handle=[2, 2], front_crossings=[
    3, 4, 2, 3, 1, 2, 0, 1, 1, 3, 2, 4, 3, 5, 4, 6, 5, 1, 3, 4, 1, 0, 2, 1, 3, 2, 4, 3, 0, 2, 1])
print(compute_symplectic_homology(t_star_t2, range(0, 3), 10, window=4, handle_model='laurent', loop_class=(0, 0)).h)
```
The T*Σ_g plat is built by `surface_plat(g)` in `tests/test_surgery_laurent.py`.
