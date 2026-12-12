# Two-component links from the Legendrian atlas

This records the first batch of links taken from the Chongchitmate–Ng atlas of two-component Legendrian links,
converted to plats and run through the code, with the checks made on each conversion and the results.

- Data: `src/legendrian_links/data/atlas_two_component_links.json` (load it with `legendrian_links.atlas`).
- Converter: `src/legendrian_links/grid_diagrams.py`.
- Tests: `tests/test_atlas_links.py` (the LCH comparisons for L4a1 and L6a1 are marked `slow`; run them with
  `pytest -m slow tests/test_atlas_links.py`).
- LCH scans: `python scripts/atlas_lch_scan.py L6a1_1 L6a1_2 --shifts -4 4`.

## Source

The atlas of two-component Legendrian links of W. Chongchitmate and L. Ng, posted with their Legendrian knot atlas
at https://sites.math.duke.edu/~ng/atlas/. Its link table is the PDF `link table.pdf` there (35 pages; this batch
is pages 1 to 5, L2a1 to L7a3, 33 diagrams). The table draws each Legendrian link as a grid (Cromwell) diagram, red (thicker) component first, and
prints (tb1, tb2) beside it. Its legend says the links are unoriented but ordered, and that for links whose
components can be exchanged topologically only tb1 ≤ tb2 is shown.

The PDF and arXiv could not be downloaded from this environment, so the grids were first transcribed by hand from
enlarged screenshots of the PDF, one diagram at a time, checking that every row and column holds exactly two
vertices. Later a copy of the PDF was supplied, and all 33 grids were checked against the images embedded in it,
read by machine (line positions from the red and blue pixels, then the colour of each grid edge). Every
transcribed grid matches its image exactly, colours included, and pages 1 to 5 hold no other grids. Reading the
text positions in the PDF also confirms that each (tb1, tb2) sits at the bottom of its own diagram, so the m(L4a1)
labels below are as printed, not a misreading of the layout. Jones polynomials for checking link types come from the Knot Atlas (katlas.org/wiki/L2a1 and so on).

## Grid to front to plat

The atlas does not state its convention. The one that reproduces its tb numbers is: rotate the grid 45° counter-
clockwise, so a grid point (column c, row r counted from the top) goes to front coordinates x = c + r, z = c − r;
northwest corners become left cusps, southeast corners right cusps, and the other corners are smoothed; at each
crossing the vertical segment is in front, which in the front is the strand of smaller slope, as it must be.
On the grid, tb = writhe − #SE corners and rot = (down cusps − up cusps)/2. Of the other ways to read a grid,
rotating it by 90° or reflecting it left to right or top to bottom gives the wrong tb (on L4a1 and m(L4a1) among
others), and rotating it by 180° or reflecting it in a diagonal gives the same tb numbers as this one.

The front is swept left to right into a list of cusps and crossings. Cusps are slid past events they do not touch
(a planar isotopy), then each left cusp is pulled to the far left and each right cusp to the far right by
Legendrian Reidemeister II moves, two crossings per strand passed. `to_plat` then compares the plat's tb and
linking number with the grid's and raises if they differ.

Hand check: `test_hopf_link_grid_to_plat` derives the plat of the atlas Hopf link by hand,
(4 strands, [1, 2, 0, 2, 2, 1]), and the converter gives the same.

## Checks on every diagram

For all 33 diagrams (`TestAtlasData`):

1. The grid's (tb1, tb2) is the pair printed in the atlas, except the two m(L4a1) diagrams (below).
2. The plat code (`PlatDiagram`) gives the same tb, rot and |lk| as the grid, component by component.
3. The plat's Jones polynomial is the Knot Atlas one for the link type (q → 1/q for m(L)), in one of the two
   relative orientations, and is not the mirror's. For L2a1 and L6a2 the Jones polynomial cannot tell the link from
   its mirror, so there the chirality rests on the tb numbers.

Hand computations (`TestHandConversions`): tb and rot of the first m(L4a1) diagram counted corner by corner and
crossing by crossing, and the rotation numbers of the two L6a3 links with (tb1, tb2) = (−3, −3), which the atlas
says are told apart by rotation number: (0, 0) and (−2, 2) by hand, as in the code.

### What the atlas prints for m(L4a1)

The atlas prints (−2, −2) beside the first m(L4a1) diagram and (−3, −1) beside the second. The first grid has
tb (−3, −1) and the second (−2, −2), by hand, by the converter and by the plat code, and under every way of
reading the grid listed above. All 31 other labels match, so the two labels look swapped (or the two pictures are
in the opposite order). The data keeps the printed pair in `atlas_tb` and notes this in `comment`.

## Results

rot and lk orient each component along its grid vertices (the atlas links are unoriented, so their signs are a
choice). The last column is the plat: strands, crossings.

| Name | Page | Atlas (tb1, tb2) | Grid (tb1, tb2) | (rot1, rot2) | abs lk | Plat |
|---|---|---|---|---|---|---|
| L2a1_1 | 1 | (−1, −1) | (−1, −1) | (0, 0) | 1 | 4, 6 |
| L4a1_1 | 1 | (−1, −1) | (−1, −1) | (0, 0) | 2 | 4, 8 |
| m(L4a1)_1 | 1 | (−2, −2) | (−3, −1), label swapped | (0, 0) | 2 | 4, 10 |
| m(L4a1)_2 | 1 | (−3, −1) | (−2, −2), label swapped | (−1, 1) | 2 | 6, 11 |
| L5a1_1 | 1 | (−3, −2) | (−3, −2) | (0, −1) | 0 | 6, 16 |
| L5a1_2 | 1 | (−4, −1) | (−4, −1) | (−1, 0) | 0 | 6, 20 |
| m(L5a1)_1 | 1 | (−1, −1) | (−1, −1) | (0, 0) | 0 | 6, 17 |
| L6a1_1 | 2 | (−1, −1) | (−1, −1) | (0, 0) | 2 | 8, 22 |
| L6a1_2 | 2 | (−1, −1) | (−1, −1) | (0, 0) | 2 | 4, 12 |
| m(L6a1)_1 | 2 | (−3, −3) | (−3, −3) | (0, 0) | 2 | 8, 30 |
| m(L6a1)_2 | 2 | (−4, −2) | (−4, −2) | (−1, −1) | 2 | 6, 21 |
| m(L6a1)_3 | 2 | (−5, −1) | (−5, −1) | (0, 0) | 2 | 6, 21 |
| L6a2_1 | 2 | (−2, −2) | (−2, −2) | (−1, 1) | 3 | 6, 13 |
| L6a2_2 | 2 | (−3, −1) | (−3, −1) | (0, 0) | 3 | 4, 12 |
| L6a3_1 | 3 | (−3, −3) | (−3, −3) | (0, 0) | 3 | 4, 14 |
| L6a3_2 | 3 | (−3, −3) | (−3, −3) | (−2, 2) | 3 | 10, 21 |
| L6a3_3 | 3 | (−4, −2) | (−4, −2) | (1, −1) | 3 | 6, 15 |
| L6a3_4 | 3 | (−5, −1) | (−5, −1) | (0, 0) | 3 | 6, 19 |
| m(L6a3)_1 | 3 | (−1, −1) | (−1, −1) | (0, 0) | 3 | 4, 10 |
| L7a1_1 | 3 | (−1, −2) | (−1, −2) | (0, −1) | 0 | 6, 22 |
| L7a1_2 | 3 | (−2, −1) | (−2, −1) | (−1, 0) | 0 | 6, 22 |
| m(L7a1)_1 | 4 | (−3, −3) | (−3, −3) | (0, 0) | 0 | 6, 21 |
| m(L7a1)_2 | 4 | (−4, −2) | (−4, −2) | (−1, −1) | 0 | 6, 25 |
| m(L7a1)_3 | 4 | (−5, −1) | (−5, −1) | (0, 0) | 0 | 6, 29 |
| m(L7a1)_4 | 4 | (−5, −1) | (−5, −1) | (0, 0) | 0 | 6, 25 |
| m(L7a1)_5 | 4 | (−5, −1) | (−5, −1) | (−2, 0) | 0 | 8, 34 |
| L7a2_1 | 4 | (−6, −1) | (−6, −1) | (1, 0) | 2 | 8, 23 |
| L7a2_2 | 4 | (−6, −1) | (−6, −1) | (−1, 0) | 2 | 6, 26 |
| m(L7a2)_1 | 5 | (1, −3) | (1, −3) | (0, 0) | 2 | 8, 34 |
| m(L7a2)_2 | 5 | (0, −2) | (0, −2) | (−1, 1) | 2 | 8, 30 |
| m(L7a2)_3 | 5 | (−1, −1) | (−1, −1) | (0, 0) | 2 | 8, 26 |
| m(L7a2)_4 | 5 | (−1, −1) | (−1, −1) | (0, 0) | 2 | 6, 25 |
| L7a3_1 | 5 | (1, −1) | (1, −1) | (0, 0) | 0 | 6, 19 |

Every row passes checks 1 to 3 above (with the m(L4a1) labels taken as swapped).

## Linearized contact homology

For a link, the degree of a chord between the two components depends on how their Maslov potentials are offset.
The plat code fixes one offset, which depends on the diagram, so the code's linearized polynomials of two diagrams
of the same link can differ by that choice alone. `atlas.lin_polys_by_mixed_shift` moves the second component's
potential by s, which adds s to chords from it to the first component and subtracts s from chords the other way,
and recomputes the graded augmentations and linearized polynomials over Z/2. Two diagrams of the same Legendrian
link must then give the same polynomials at every s, up to a translation of s. Augmentation counts are not compared,
since they change under stabilization of the DGA.

### Against hand computations

`tests/test_hand_computations.py` computes the DGA of two plats by hand: the Hopf link [1, 1] and the (2, 4) torus
link [1, 1, 1, 1]. These are Legendrian isotopic to the atlas's L2a1 and L4a1 (the atlas lists one Legendrian link of
each with maximal tb). The converted atlas plats give the same polynomials at every offset, after a translation by 1:

| s (hand plat) | Hopf [1, 1] and atlas L2a1 | (2, 4) torus [1, 1, 1, 1] and atlas L4a1 |
|---|---|---|
| −2 | 3q + q⁻¹ | 4q + 2q⁻¹ |
| −1 | 2q + 2 and q + 1 | 2q + 4 and q + 3 |
| 0 | 3q + q⁻¹ (the hand answer) | 4q + 2q⁻¹ (the hand answer) |
| 1 | q² + 2q + q⁻² | 2q² + 2q + 2q⁻² |
| 2 | q³ + 2q + q⁻³ | 2q³ + 2q + 2q⁻³ |

At the hand plats' own offset (s = 0) these are the hand answers, q⁻¹ + 3q and 2q⁻¹ + 4q.

### The atlas's claim about L6a1

The atlas says linearized contact homology tells its two L6a1 links apart (both (tb1, tb2) = (−1, −1), rot (0, 0)).
The code agrees: no translation of the offset matches their polynomials.

Both profiles are symmetric about a middle offset (s = 1 for L6a1_1 and s = 0 for L6a1_2 at the code's offsets),
as they should be for links whose components can be exchanged by a Legendrian isotopy (the atlas marks both
switchable). By distance from the middle:

| Distance | L6a1_1 | L6a1_2 |
|---|---|---|
| 0 | 4q + 2q⁻¹ | 2q + 4 and q + 3 |
| 1 | q² + 2q + 2 + q⁻² and q² + q + 1 + q⁻² | 4q + 2q⁻¹ |
| 2 | q³ + 3q + q⁻¹ + q⁻³ | 2q² + 2q + 2q⁻² |
| 3 | q⁴ + q² + 2q + q⁻² + q⁻⁴ | 2q³ + 2q + 2q⁻³ |

L6a1_2 has 2q + 4 and q + 3 at one offset, which L6a1_1 has at none, so they are different Legendrian links.
(L6a1_2's profile is the same as that of L4a1.) This is `test_the_two_L6a1_links_differ`.

### Other runs

- m(L5a1)_1: symmetric about s = 1/2 (the atlas marks it switchable): 2q + 1 + q⁻¹ and 3q + 2 + q⁻¹ at s = 0 and 1,
  then q² + 3q + q⁻¹ + q⁻², q³ + q² + 2q + q⁻² + q⁻³, ... moving out.
- m(L7a2)_3: graded augmentations only at s = 0, with q² + q + 1 + q⁻².
- m(L7a2)_4: the scan did not finish in the roughly 10 minutes I gave it (the augmentation search on its 25-crossing plat), so it is
  not compared with m(L7a2)_3 yet.
- At the code's own offset, the two L5a1 links and m(L4a1)_2 have no graded augmentations over Z/2, while m(L4a1)_1
  (tb −3 on its red component) has 4, with linearized polynomial q + 1. A component with tb −3 is a stabilized
  unknot as a knot, but inside the link it cannot be destabilized (the atlas lists this link), and augmentations
  that are nonzero on chords between the components can exist.

## Leads for more work

- Pairs with the same tb and the same rot up to orientation, which LCH could separate: m(L7a1)_3 and m(L7a1)_4
  ((−5, −1), rot (0, 0)), m(L7a2)_3 and m(L7a2)_4 ((−1, −1), rot (0, 0)), and L7a2_1 and L7a2_2 ((−6, −1), rot
  (±1, 0)).
- The atlas's other LCH claims are on later pages: the two L7a4 links, and L7a6, whose components LCH shows cannot
  be exchanged. Transcribing those pages is the next step.
- The converted plats are larger than hand-drawn ones (up to 10 strands and 34 crossings here). The augmentation
  search is the slow part, and it grows quickly with crossings.
