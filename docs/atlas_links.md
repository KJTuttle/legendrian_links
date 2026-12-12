# Two-component links from the Legendrian atlas

This records the whole Chongchitmate–Ng atlas of two-component Legendrian links (215 diagrams, 56 link types),
converted to plats and run through the code, with the checks made on each conversion and the results.

- Data: `src/legendrian_links/data/atlas_two_component_links.json` (load it with `legendrian_links.atlas`).
- LCH results: `src/legendrian_links/data/atlas_lch_profiles.json` (one entry per diagram, described below).
- Converter: `src/legendrian_links/grid_diagrams.py`.
- Tests: `tests/test_atlas_links.py` (the LCH tests are marked `slow`; run them with
  `pytest -m slow tests/test_atlas_links.py`; the L10n54 one takes about 5 minutes).
- LCH scans: `python scripts/atlas_lch_scan.py L6a1_1 L6a1_2 --shifts -4 4`.

## Summary

- All 215 grids were read from the atlas PDF and converted to plats; every conversion passes the converter's own
  check, and the plat code agrees with the grid on tb, |rot| and |lk|.
- 214 of 215 diagrams have the Knot Atlas Jones polynomial of their listed link type. The second L10n57 diagram
  has the Jones polynomial of m(L10n57) instead.
- The printed (tb1, tb2) matches the grid for 212 diagrams. The two m(L4a1) labels are swapped (the atlas's web
  page says the two m(L4a1) diagrams are switched by mistake), and the first m(L10n57) diagram has its two
  components the other way round from its label.
- LCH was run with a 20-minute limit per diagram: 197 diagrams finished all nine offsets and 8 were stopped at
  20 minutes. The scan was paused on request with 8 diagrams part way through and 2 not yet started. These 18
  diagrams still need to be completed (listed under "The run").
- Every diagram the atlas marks switchable, and whose LCH has graded augmentations, has a symmetric profile, as it
  must. L7a6 (which the atlas says LCH proves cannot be switched) has an asymmetric one, as the atlas says.
- **L10n54**, which the atlas marks "✗?" (believed not switchable, checked by its program only on grids up to size
  10), also has an asymmetric profile, so its two components cannot be exchanged by a Legendrian isotopy.
- Among diagrams of the same type with the same tb and rot, LCH separates 12 pairs (including the two L6a1
  links, which the atlas says LCH separates); 6 pairs have the same profile, so LCH does not separate them.

## Source

The atlas of two-component Legendrian links of W. Chongchitmate and L. Ng, posted with their Legendrian knot atlas
at https://sites.math.duke.edu/~ng/atlas/. Its link table is the PDF `link table.pdf` there (35 pages), and its
legend is `legend-link.pdf`. The table draws each Legendrian link as a grid (Cromwell) diagram, red (thicker)
component first, and prints (tb1, tb2) beside it. The links are unoriented but ordered, and for links whose
components can be exchanged topologically only tb1 ≤ tb2 is shown. The "Legendrian Switch?" column marks whether
the two components can be exchanged by a Legendrian isotopy: ✓ yes; a dash when they cannot for a trivial reason
(different knot types or different tb); and ✗ no. The legend says the ✗ marks mostly carry a question mark,
meaning the authors believe the components cannot be switched, with a superscript giving the largest grid their
program checked; the one proved ✗ is L7a6, by linearized contact homology.

The grids of pages 1 to 5 were first transcribed by hand from enlarged screenshots, before a copy of the PDF was
available. With the PDF, every grid was read by machine from the images embedded in it: the positions of the grid
lines from the red and blue pixels, then the colour of each grid edge, with the check that every row and column
holds exactly two vertices. The 33 hand transcriptions match their images exactly, colours included. Five images
draw the blue component in a light blue that the reader misses (L10n24_2, L10n56_2, L10n57_2, m(L10n57)_1 and
L11n218_2); those grids were read by eye from enlargements and then checked edge by edge against the image by
machine (no edge in the transcription is missing from the image or has the wrong colour). Each diagram's link
type comes from the label of its block in the table, and its (tb1, tb2) from the text printed in its own height
range, read with its position on the page.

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
linking number with the grid's and raises if they differ. The largest plat in the atlas has 10 strands and 44
crossings.

Hand check: `test_hopf_link_grid_to_plat` derives the plat of the atlas Hopf link by hand,
(4 strands, [1, 2, 0, 2, 2, 1]), and the converter gives the same.

## Checks on every diagram

For all 215 diagrams (`TestAtlasData`):

1. The grid's (tb1, tb2) is the pair printed in the atlas, except for the three diagrams below.
2. The plat code (`PlatDiagram`) gives the same tb, |rot| and |lk| as the grid, component by component. rot is
   compared up to sign: the components are unoriented, and the grid and the plat code can orient a component
   differently (on m(L10n23)_1 the grid's walk starts at a corner that is not the left-most cusp of its red
   component, and the signs come out opposite).
3. The plat's Jones polynomial (Kauffman bracket on the plat) is the Knot Atlas one for the link type
   (katlas.org/wiki/L2a1 and so on; q → 1/q for m(L)), in one of the two relative orientations, and is not the
   mirror's. For six types (L2a1, L6a2, L9n15, L9n19, L10n46, L11n205) the Jones polynomial cannot tell the link
   from its mirror, so there the chirality rests on the tb numbers. The one exception is L10n57_2, below.

Hand computations (`TestHandConversions`): tb and rot of the first m(L4a1) diagram counted corner by corner and
crossing by crossing, and the rotation numbers of the two L6a3 links with (tb1, tb2) = (−3, −3), which the atlas
says are told apart by rotation number: (0, 0) and (−2, 2) by hand, as in the code.

### Where the atlas and the grids disagree

- **m(L4a1)**: the atlas prints (−2, −2) beside the first diagram and (−3, −1) beside the second. The first grid
  has tb (−3, −1) and the second (−2, −2), by hand, by the converter and by the plat code, and under every way of
  reading the grid listed above. The atlas's web page notes that these two diagrams are switched by mistake. The
  switchability marks go with the printed pairs too (✓ beside (−2, −2)). The data keeps the printed pair in
  `atlas_tb` and notes this in `comment`.
- **m(L10n57)_1** (page 30): the atlas prints (−3, −1), but its red component has tb −1 and its blue one −3. The
  grid was read by eye (light blue) and checked edge by edge; the Jones polynomial matches m(L10n57), so the
  link type is right and only the order of the components differs from the label.
- **L10n57_2** (page 29, also read by eye and checked edge by edge): its Jones polynomial is that of m(L10n57),
  not L10n57, in both relative orientations, though the atlas lists it under L10n57; L10n57_1 matches L10n57.
  Either the picture is the mirror of the intended diagram or it belongs under m(L10n57). Its tb (−1, −2) is as
  printed.

## Results

rot and lk orient each component along its grid vertices (the atlas links are unoriented, so their signs are a
choice). Plat is strands, crossings. Jones: "yes" when it is the Knot Atlas polynomial of the listed type and not
of its mirror; "mirror-blind" when the two are equal. LCH: how far the scan below got.

| Name | Page | Atlas (tb1, tb2) | Grid (tb1, tb2) | (rot1, rot2) | abs lk | Plat | Jones | LCH |
|---|---|---|---|---|---|---|---|---|
| L2a1_1 | 1 | (−1, −1) | (−1, −1) | (0, 0) | 1 | 4, 6 | yes, mirror-blind | all 9 offsets, 0 s |
| L4a1_1 | 1 | (−1, −1) | (−1, −1) | (0, 0) | 2 | 4, 8 | yes | all 9 offsets, 13 s |
| m(L4a1)_1 | 1 | (−2, −2) | (−3, −1), label swapped | (0, 0) | 2 | 4, 10 | yes | all 9 offsets, 0 s |
| m(L4a1)_2 | 1 | (−3, −1) | (−2, −2), label swapped | (−1, 1) | 2 | 6, 11 | yes | none at any offset (0 s s) |
| L5a1_1 | 1 | (−3, −2) | (−3, −2) | (0, −1) | 0 | 6, 16 | yes | none at any offset (0 s s) |
| L5a1_2 | 1 | (−4, −1) | (−4, −1) | (−1, 0) | 0 | 6, 20 | yes | none at any offset (0 s s) |
| m(L5a1)_1 | 1 | (−1, −1) | (−1, −1) | (0, 0) | 0 | 6, 17 | yes | all 9 offsets, 60 s |
| L6a1_1 | 2 | (−1, −1) | (−1, −1) | (0, 0) | 2 | 8, 22 | yes | all 9 offsets, 3 s |
| L6a1_2 | 2 | (−1, −1) | (−1, −1) | (0, 0) | 2 | 4, 12 | yes | all 9 offsets, 84 s |
| m(L6a1)_1 | 2 | (−3, −3) | (−3, −3) | (0, 0) | 2 | 8, 30 | yes | all 9 offsets, 5 s |
| m(L6a1)_2 | 2 | (−4, −2) | (−4, −2) | (−1, −1) | 2 | 6, 21 | yes | none at any offset (0 s s) |
| m(L6a1)_3 | 2 | (−5, −1) | (−5, −1) | (0, 0) | 2 | 6, 21 | yes | all 9 offsets, 1 s |
| L6a2_1 | 2 | (−2, −2) | (−2, −2) | (−1, 1) | 3 | 6, 13 | yes, mirror-blind | none at any offset (0 s s) |
| L6a2_2 | 2 | (−3, −1) | (−3, −1) | (0, 0) | 3 | 4, 12 | yes, mirror-blind | all 9 offsets, 31 s |
| L6a3_1 | 3 | (−3, −3) | (−3, −3) | (0, 0) | 3 | 4, 14 | yes | all 9 offsets, 2 s |
| L6a3_2 | 3 | (−3, −3) | (−3, −3) | (−2, 2) | 3 | 10, 21 | yes | none at any offset (0 s s) |
| L6a3_3 | 3 | (−4, −2) | (−4, −2) | (1, −1) | 3 | 6, 15 | yes | none at any offset (0 s s) |
| L6a3_4 | 3 | (−5, −1) | (−5, −1) | (0, 0) | 3 | 6, 19 | yes | all 9 offsets, 29 s |
| m(L6a3)_1 | 3 | (−1, −1) | (−1, −1) | (0, 0) | 3 | 4, 10 | yes | all 9 offsets, 12 s |
| L7a1_1 | 3 | (−1, −2) | (−1, −2) | (0, −1) | 0 | 6, 22 | yes | none at any offset (0 s s) |
| L7a1_2 | 3 | (−2, −1) | (−2, −1) | (−1, 0) | 0 | 6, 22 | yes | none at any offset (0 s s) |
| m(L7a1)_1 | 4 | (−3, −3) | (−3, −3) | (0, 0) | 0 | 6, 21 | yes | none at any offset (0 s s) |
| m(L7a1)_2 | 4 | (−4, −2) | (−4, −2) | (−1, −1) | 0 | 6, 25 | yes | none at any offset (0 s s) |
| m(L7a1)_3 | 4 | (−5, −1) | (−5, −1) | (0, 0) | 0 | 6, 29 | yes | none at any offset (0 s s) |
| m(L7a1)_4 | 4 | (−5, −1) | (−5, −1) | (0, 0) | 0 | 6, 25 | yes | none at any offset (0 s s) |
| m(L7a1)_5 | 4 | (−5, −1) | (−5, −1) | (−2, 0) | 0 | 8, 34 | yes | none at any offset (0 s s) |
| L7a2_1 | 4 | (−6, −1) | (−6, −1) | (1, 0) | 2 | 8, 23 | yes | none at any offset (0 s s) |
| L7a2_2 | 4 | (−6, −1) | (−6, −1) | (−1, 0) | 2 | 6, 26 | yes | none at any offset (0 s s) |
| m(L7a2)_1 | 5 | (1, −3) | (1, −3) | (0, 0) | 2 | 8, 34 | yes | all 9 offsets, 4 min |
| m(L7a2)_2 | 5 | (0, −2) | (0, −2) | (−1, 1) | 2 | 8, 30 | yes | none at any offset (0 s s) |
| m(L7a2)_3 | 5 | (−1, −1) | (−1, −1) | (0, 0) | 2 | 8, 26 | yes | all 9 offsets, 1 s |
| m(L7a2)_4 | 5 | (−1, −1) | (−1, −1) | (0, 0) | 2 | 6, 25 | yes | all 9 offsets, 19 s |
| L7a3_1 | 5 | (1, −1) | (1, −1) | (0, 0) | 0 | 6, 19 | yes | all 9 offsets, 72 s |
| m(L7a3)_1 | 6 | (−6, −3) | (−6, −3) | (−1, 0) | 0 | 6, 28 | yes | none at any offset (0 s s) |
| m(L7a3)_2 | 6 | (−7, −2) | (−7, −2) | (0, −1) | 0 | 6, 24 | yes | none at any offset (0 s s) |
| m(L7a3)_3 | 6 | (−7, −2) | (−7, −2) | (0, 1) | 0 | 8, 33 | yes | none at any offset (0 s s) |
| m(L7a3)_4 | 6 | (−7, −2) | (−7, −2) | (−2, −1) | 0 | 8, 29 | yes | none at any offset (0 s s) |
| m(L7a3)_5 | 6 | (−8, −1) | (−8, −1) | (1, 0) | 0 | 6, 24 | yes | none at any offset (0 s s) |
| m(L7a3)_6 | 6 | (−8, −1) | (−8, −1) | (−3, 0) | 0 | 10, 38 | yes | none at any offset (0 s s) |
| L7a4_1 | 6 | (−1, −1) | (−1, −1) | (0, 0) | 0 | 10, 27 | yes | all 9 offsets, 4 s |
| L7a4_2 | 6 | (−1, −1) | (−1, −1) | (0, 0) | 0 | 6, 21 | yes | all 9 offsets, 12 s |
| m(L7a4)_1 | 7 | (−4, −3) | (−4, −3) | (−1, 0) | 0 | 6, 22 | yes | none at any offset (0 s s) |
| m(L7a4)_2 | 7 | (−5, −2) | (−5, −2) | (0, −1) | 0 | 6, 22 | yes | none at any offset (0 s s) |
| m(L7a4)_3 | 7 | (−6, −1) | (−6, −1) | (−1, 0) | 0 | 6, 22 | yes | none at any offset (0 s s) |
| L7a5_1 | 7 | (−3, −2) | (−3, −2) | (0, −1) | 1 | 6, 18 | yes | none at any offset (0 s s) |
| L7a5_2 | 7 | (−4, −1) | (−4, −1) | (−1, 0) | 1 | 6, 22 | yes | none at any offset (0 s s) |
| m(L7a5)_1 | 8 | (−2, −2) | (−2, −2) | (−1, −1) | 1 | 8, 26 | yes | none at any offset (0 s s) |
| m(L7a5)_2 | 8 | (−2, −2) | (−2, −2) | (−1, −1) | 1 | 6, 21 | yes | none at any offset (0 s s) |
| m(L7a5)_3 | 8 | (−3, −1) | (−3, −1) | (0, 0) | 1 | 8, 34 | yes | all 9 offsets, 49 s |
| m(L7a5)_4 | 8 | (−3, −1) | (−3, −1) | (0, 0) | 1 | 6, 21 | yes | all 9 offsets, 2 s |
| L7a6_1 | 8 | (−1, −1) | (−1, −1) | (0, 0) | 1 | 6, 19 | yes | all 9 offsets, 50 s |
| m(L7a6)_1 | 9 | (−4, −3) | (−4, −3) | (−1, 0) | 1 | 6, 24 | yes | none at any offset (0 s s) |
| m(L7a6)_2 | 9 | (−4, −3) | (−4, −3) | (−1, −2) | 1 | 10, 34 | yes | none at any offset (0 s s) |
| m(L7a6)_3 | 9 | (−5, −2) | (−5, −2) | (0, −1) | 1 | 6, 20 | yes | none at any offset (0 s s) |
| m(L7a6)_4 | 9 | (−5, −2) | (−5, −2) | (−2, 1) | 1 | 10, 38 | yes | none at any offset (0 s s) |
| m(L7a6)_5 | 9 | (−6, −1) | (−6, −1) | (−1, 0) | 1 | 8, 37 | yes | none at any offset (0 s s) |
| L7n1_1 | 9 | (−6, −1) | (−6, −1) | (−1, 0) | 2 | 6, 18 | yes | none at any offset (0 s s) |
| m(L7n1)_1 | 10 | (1, −1) | (1, −1) | (0, 0) | 2 | 6, 19 | yes | all 9 offsets, 87 s |
| L7n2_1 | 10 | (−6, −1) | (−6, −1) | (−1, 0) | 0 | 6, 18 | yes | none at any offset (0 s s) |
| m(L7n2)_1 | 10 | (1, −1) | (1, −1) | (0, 0) | 0 | 6, 19 | yes | all 9 offsets, 22 s |
| L8n1_1 | 10 | (−3, −1) | (−3, −1) | (0, 0) | 2 | 8, 28 | yes | all 9 offsets, 11 s |
| L8n1_2 | 10 | (−3, −1) | (−3, −1) | (0, 0) | 2 | 8, 32 | yes | all 9 offsets, 75 s |
| m(L8n1)_1 | 11 | (−3, −1) | (−3, −1) | (0, 0) | 2 | 6, 19 | yes | all 9 offsets, 14 s |
| L8n2_1 | 11 | (−3, −1) | (−3, −1) | (0, 0) | 0 | 6, 19 | yes | all 9 offsets, 13 s |
| m(L8n2)_1 | 11 | (−3, −1) | (−3, −1) | (0, 0) | 0 | 6, 19 | yes | all 9 offsets, 6 s |
| L9n1_1 | 11 | (−8, −1) | (−8, −1) | (−1, 0) | 2 | 6, 20 | yes | none at any offset (0 s s) |
| m(L9n1)_1 | 12 | (1, −1) | (1, −1) | (0, 0) | 2 | 8, 28 | yes | all 9 offsets, 23 s |
| m(L9n1)_2 | 12 | (1, −1) | (1, −1) | (0, 0) | 2 | 6, 23 | yes | all 9 offsets, 4 min |
| L9n2_1 | 12 | (−8, −1) | (−8, −1) | (−1, 0) | 0 | 6, 20 | yes | none at any offset (0 s s) |
| m(L9n2)_1 | 12 | (1, −1) | (1, −1) | (0, 0) | 0 | 10, 33 | yes | all 9 offsets, 7 s |
| m(L9n2)_2 | 12 | (1, −1) | (1, −1) | (0, 0) | 0 | 10, 41 | yes | paused before finishing, offsets done: none |
| m(L9n2)_3 | 12 | (1, −1) | (1, −1) | (0, 0) | 0 | 6, 23 | yes | all 9 offsets, 40 s |
| L9n3_1 | 12 | (−8, −1) | (−8, −1) | (−1, 0) | 0 | 6, 20 | yes | none at any offset (0 s s) |
| m(L9n3)_1 | 13 | (1, −1) | (1, −1) | (0, 0) | 0 | 8, 28 | yes | all 9 offsets, 10 s |
| m(L9n3)_2 | 13 | (1, −1) | (1, −1) | (0, 0) | 0 | 6, 23 | yes | all 9 offsets, 54 s |
| L9n4_1 | 13 | (−10, −1) | (−10, −1) | (1, 0) | 2 | 6, 22 | yes | none at any offset (0 s s) |
| L9n4_2 | 13 | (−10, −1) | (−10, −1) | (−3, 0) | 2 | 10, 36 | yes | none at any offset (0 s s) |
| m(L9n4)_1 | 13 | (3, −1) | (3, −1) | (0, 0) | 2 | 6, 21 | yes | stopped at 20 min, offsets done: none |
| L9n5_1 | 13 | (−10, −1) | (−10, −1) | (1, 0) | 0 | 6, 22 | yes | none at any offset (0 s s) |
| L9n5_2 | 13 | (−10, −1) | (−10, −1) | (−3, 0) | 0 | 10, 28 | yes | none at any offset (0 s s) |
| m(L9n5)_1 | 14 | (3, −1) | (3, −1) | (0, 0) | 0 | 6, 21 | yes | all 9 offsets, 7 min |
| L9n6_1 | 14 | (−10, −1) | (−10, −1) | (1, 0) | 0 | 6, 22 | yes | none at any offset (0 s s) |
| L9n6_2 | 14 | (−10, −1) | (−10, −1) | (1, 0) | 0 | 6, 22 | yes | none at any offset (0 s s) |
| L9n6_3 | 14 | (−10, −1) | (−10, −1) | (−3, 0) | 0 | 10, 36 | yes | none at any offset (0 s s) |
| m(L9n6)_1 | 14 | (3, −1) | (3, −1) | (0, 0) | 0 | 6, 21 | yes | all 9 offsets, 6 min |
| L9n7_1 | 14 | (−8, −1) | (−8, −1) | (−1, 0) | 2 | 8, 33 | yes | none at any offset (0 s s) |
| L9n7_2 | 14 | (−8, −1) | (−8, −1) | (−1, 0) | 2 | 8, 37 | yes | none at any offset (0 s s) |
| m(L9n7)_1 | 15 | (1, −1) | (1, −1) | (0, 0) | 2 | 8, 24 | yes | all 9 offsets, 15 s |
| m(L9n7)_2 | 15 | (1, −1) | (1, −1) | (0, 0) | 2 | 6, 23 | yes | all 9 offsets, 4 min |
| L9n8_1 | 15 | (−8, −1) | (−8, −1) | (1, 0) | 0 | 8, 33 | yes | none at any offset (0 s s) |
| L9n8_2 | 15 | (−8, −1) | (−8, −1) | (−1, 0) | 0 | 6, 20 | yes | none at any offset (0 s s) |
| m(L9n8)_1 | 15 | (1, −1) | (1, −1) | (0, 0) | 0 | 8, 28 | yes | all 9 offsets, 26 s |
| m(L9n8)_2 | 15 | (1, −1) | (1, −1) | (0, 0) | 0 | 6, 23 | yes | all 9 offsets, 2 min |
| L9n9_1 | 15 | (−8, −1) | (−8, −1) | (−1, 0) | 2 | 8, 25 | yes | none at any offset (0 s s) |
| m(L9n9)_1 | 16 | (1, −1) | (1, −1) | (0, 0) | 2 | 6, 23 | yes | all 9 offsets, 3 min |
| L9n10_1 | 16 | (−1, −1) | (−1, −1) | (0, 0) | 2 | 6, 21 | yes | all 9 offsets, 63 s |
| L9n10_2 | 16 | (−1, −1) | (−1, −1) | (0, 0) | 2 | 6, 21 | yes | all 9 offsets, 50 s |
| m(L9n10)_1 | 16 | (−3, −4) | (−3, −4) | (0, −1) | 2 | 8, 27 | yes | none at any offset (0 s s) |
| m(L9n10)_2 | 16 | (−4, −3) | (−4, −3) | (−1, 0) | 2 | 6, 26 | yes | none at any offset (0 s s) |
| m(L9n10)_3 | 16 | (−4, −3) | (−4, −3) | (−1, 0) | 2 | 6, 22 | yes | none at any offset (0 s s) |
| m(L9n10)_4 | 16 | (−5, −2) | (−5, −2) | (0, −1) | 2 | 8, 31 | yes | none at any offset (0 s s) |
| m(L9n10)_5 | 17 | (−5, −2) | (−5, −2) | (0, 1) | 2 | 8, 31 | yes | none at any offset (0 s s) |
| m(L9n10)_6 | 17 | (−5, −2) | (−5, −2) | (−2, 1) | 2 | 10, 32 | yes | none at any offset (0 s s) |
| m(L9n10)_7 | 17 | (−6, −1) | (−6, −1) | (−1, 0) | 2 | 8, 31 | yes | none at any offset (0 s s) |
| m(L9n10)_8 | 17 | (−6, −1) | (−6, −1) | (1, 0) | 2 | 8, 31 | yes | none at any offset (0 s s) |
| m(L9n10)_9 | 17 | (−6, −1) | (−6, −1) | (−1, 0) | 2 | 6, 26 | yes | none at any offset (0 s s) |
| m(L9n10)_10 | 17 | (−6, −1) | (−6, −1) | (−1, 0) | 2 | 6, 26 | yes | none at any offset (0 s s) |
| L9n11_1 | 17 | (−3, −2) | (−3, −2) | (0, 1) | 2 | 8, 25 | yes | none at any offset (0 s s) |
| L9n11_2 | 17 | (−4, −1) | (−4, −1) | (−1, 0) | 2 | 6, 28 | yes | none at any offset (0 s s) |
| m(L9n11)_1 | 18 | (−1, −3) | (−1, −3) | (0, 0) | 2 | 8, 28 | yes | all 9 offsets, 58 s |
| m(L9n11)_2 | 18 | (−1, −3) | (−1, −3) | (0, 0) | 2 | 8, 28 | yes | all 9 offsets, 48 s |
| m(L9n11)_3 | 18 | (−2, −2) | (−2, −2) | (−1, 1) | 2 | 8, 28 | yes | none at any offset (0 s s) |
| m(L9n11)_4 | 18 | (−3, −1) | (−3, −1) | (0, 0) | 2 | 8, 36 | yes | paused before finishing, offsets done: none |
| m(L9n11)_5 | 18 | (−3, −1) | (−3, −1) | (0, 0) | 2 | 8, 32 | yes | all 9 offsets, 2 min |
| L9n12_1 | 18 | (3, −1) | (3, −1) | (0, 0) | 2 | 8, 34 | yes | stopped at 20 min, offsets done: none |
| m(L9n12)_1 | 18 | (−10, −1) | (−10, −1) | (−1, 0) | 2 | 8, 27 | yes | none at any offset (0 s s) |
| L9n13_1 | 19 | (−3, −3) | (−3, −3) | (0, 0) | 1 | 8, 32 | yes | all 9 offsets, 25 s |
| L9n13_2 | 19 | (−4, −2) | (−4, −2) | (−1, −1) | 1 | 6, 19 | yes | none at any offset (0 s s) |
| L9n13_3 | 19 | (−5, −1) | (−5, −1) | (0, 0) | 1 | 6, 27 | yes | all 9 offsets, 3 s |
| L9n13_4 | 19 | (−5, −1) | (−5, −1) | (0, 0) | 1 | 8, 32 | yes | all 9 offsets, 50 s |
| m(L9n13)_1 | 19 | (−2, −1) | (−2, −1) | (−1, 0) | 1 | 6, 24 | yes | none at any offset (0 s s) |
| L9n14_1 | 20 | (1, −3) | (1, −3) | (0, 0) | 1 | 6, 27 | yes | all 9 offsets, 9 s |
| L9n14_2 | 20 | (0, −2) | (0, −2) | (−1, −1) | 1 | 6, 23 | yes | none at any offset (0 s s) |
| L9n14_3 | 20 | (−1, −1) | (−1, −1) | (0, 0) | 1 | 8, 36 | yes | all 9 offsets, 46 s |
| L9n14_4 | 20 | (−1, −1) | (−1, −1) | (0, 0) | 1 | 6, 27 | yes | all 9 offsets, 7 s |
| m(L9n14)_1 | 20 | (−6, −1) | (−6, −1) | (−1, 0) | 1 | 6, 20 | yes | none at any offset (0 s s) |
| L9n15_1 | 20 | (−7, −1) | (−7, −1) | (0, 0) | 3 | 6, 21 | yes, mirror-blind | none at any offset (0 s s) |
| L9n15_2 | 20 | (−6, −2) | (−6, −2) | (1, −1) | 3 | 8, 26 | yes, mirror-blind | none at any offset (0 s s) |
| m(L9n15)_1 | 21 | (1, −1) | (1, −1) | (0, 0) | 3 | 6, 21 | yes, mirror-blind | all 9 offsets, 17 min |
| L9n16_1 | 21 | (1, −3) | (1, −3) | (0, 0) | 3 | 8, 32 | yes | all 9 offsets, 13 min |
| L9n16_2 | 21 | (0, −2) | (0, −2) | (−1, 1) | 3 | 8, 28 | yes | none at any offset (0 s s) |
| L9n16_3 | 21 | (−1, −1) | (−1, −1) | (0, 0) | 3 | 6, 23 | yes | all 9 offsets, 2 min |
| m(L9n16)_1 | 21 | (−6, −1) | (−6, −1) | (−1, 0) | 3 | 6, 24 | yes | none at any offset (0 s s) |
| L9n17_1 | 22 | (−6, −3) | (−6, −3) | (−1, 0) | 1 | 6, 26 | yes | none at any offset (0 s s) |
| L9n17_2 | 22 | (−7, −2) | (−7, −2) | (0, 1) | 1 | 8, 27 | yes | none at any offset (0 s s) |
| L9n17_3 | 22 | (−7, −2) | (−7, −2) | (0, −1) | 1 | 6, 26 | yes | none at any offset (0 s s) |
| L9n17_4 | 22 | (−7, −2) | (−7, −2) | (0, 1) | 1 | 8, 31 | yes | none at any offset (0 s s) |
| L9n17_5 | 22 | (−7, −2) | (−7, −2) | (−2, 1) | 1 | 10, 36 | yes | none at any offset (0 s s) |
| L9n17_6 | 22 | (−7, −2) | (−7, −2) | (−2, 1) | 1 | 10, 40 | yes | none at any offset (0 s s) |
| L9n17_7 | 22 | (−8, −1) | (−8, −1) | (−1, 0) | 1 | 6, 22 | yes | none at any offset (0 s s) |
| m(L9n17)_1 | 23 | (1, −1) | (1, −1) | (0, 0) | 1 | 8, 34 | yes | all 9 offsets, 20 min |
| m(L9n17)_2 | 23 | (1, −1) | (1, −1) | (0, 0) | 1 | 6, 21 | yes | all 9 offsets, 2 min |
| L9n18_1 | 23 | (−3, −3) | (−3, −3) | (0, 0) | 4 | 6, 21 | yes | all 9 offsets, 10 s |
| L9n18_2 | 23 | (−5, −2) | (−5, −2) | (−2, 1) | 4 | 10, 32 | yes | none at any offset (0 s s) |
| m(L9n18)_1 | 23 | (−1, −1) | (−1, −1) | (0, 0) | 4 | 6, 21 | yes | all 9 offsets, 11 min |
| L9n19_1 | 23 | (−1, −3) | (−1, −3) | (0, 0) | 4 | 6, 19 | yes, mirror-blind | all 9 offsets, 65 s |
| L9n19_2 | 23 | (−3, −2) | (−3, −2) | (−2, 1) | 4 | 10, 34 | yes, mirror-blind | none at any offset (0 s s) |
| L10n23_1 | 24 | (3, −1) | (3, −1) | (0, 0) | 0 | 8, 34 | yes | stopped at 20 min, offsets done: none |
| m(L10n23)_1 | 24 | (−10, −1) | (−10, −1) | (1, 0) | 0 | 8, 31 | yes | none at any offset (0 s s) |
| L10n24_1 | 24 | (−3, −1) | (−3, −1) | (0, 0) | 0 | 8, 32 | yes | none at any offset (0 s s) |
| L10n24_2 | 24 | (−2, −3) | (−2, −3) | (−1, 0) | 0 | 10, 38 | yes | none at any offset (0 s s) |
| m(L10n24)_1 | 25 | (−1, −4) | (−1, −4) | (0, −1) | 0 | 6, 28 | yes | none at any offset (0 s s) |
| m(L10n24)_2 | 25 | (−1, −4) | (−1, −4) | (0, −1) | 0 | 8, 37 | yes | none at any offset (0 s s) |
| m(L10n24)_3 | 25 | (−2, −3) | (−2, −3) | (−1, 0) | 0 | 8, 33 | yes | none at any offset (0 s s) |
| m(L10n24)_4 | 25 | (−3, −2) | (−3, −2) | (0, 1) | 0 | 8, 29 | yes | none at any offset (0 s s) |
| m(L10n24)_5 | 25 | (−3, −2) | (−3, −2) | (0, −1) | 0 | 8, 33 | yes | none at any offset (0 s s) |
| m(L10n24)_6 | 25 | (−4, −1) | (−4, −1) | (−1, 0) | 0 | 8, 37 | yes | none at any offset (0 s s) |
| L10n34_1 | 25 | (1, −1) | (1, −1) | (0, 0) | 0 | 6, 19 | yes | all 9 offsets, 30 s |
| m(L10n34)_1 | 26 | (−6, −3) | (−6, −3) | (−1, 0) | 0 | 6, 24 | yes | none at any offset (0 s s) |
| m(L10n34)_2 | 26 | (−7, −2) | (−7, −2) | (0, 1) | 0 | 8, 29 | yes | none at any offset (0 s s) |
| m(L10n34)_3 | 26 | (−8, −1) | (−8, −1) | (−1, 0) | 0 | 8, 29 | yes | none at any offset (0 s s) |
| L10n42_1 | 26 | (1, −1) | (1, −1) | (0, 0) | 1 | 6, 21 | yes | all 9 offsets, 3 min |
| L10n42_2 | 26 | (1, −1) | (1, −1) | (0, 0) | 1 | 8, 34 | yes | stopped at 20 min, offsets done: 0 |
| m(L10n42)_1 | 26 | (−6, −3) | (−6, −3) | (1, 0) | 1 | 10, 44 | yes | not started (paused) |
| m(L10n42)_2 | 26 | (−7, −2) | (−7, −2) | (0, −1) | 1 | 8, 27 | yes | none at any offset (0 s s) |
| m(L10n42)_3 | 26 | (−8, −1) | (−8, −1) | (−1, 0) | 1 | 8, 35 | yes | none at any offset (0 s s) |
| L10n44_1 | 27 | (−4, −3) | (−4, −3) | (1, 0) | 1 | 8, 29 | yes | none at any offset (0 s s) |
| L10n44_2 | 27 | (−4, −3) | (−4, −3) | (−1, 0) | 1 | 8, 33 | yes | none at any offset (0 s s) |
| L10n44_3 | 27 | (−5, −2) | (−5, −2) | (0, 1) | 1 | 8, 25 | yes | none at any offset (0 s s) |
| L10n44_4 | 27 | (−5, −2) | (−5, −2) | (0, −1) | 1 | 8, 29 | yes | none at any offset (0 s s) |
| L10n44_5 | 27 | (−6, −1) | (−6, −1) | (−1, 0) | 1 | 6, 28 | yes | none at any offset (0 s s) |
| L10n44_6 | 27 | (−6, −1) | (−6, −1) | (−1, 0) | 1 | 8, 33 | yes | none at any offset (0 s s) |
| m(L10n44)_1 | 27 | (−1, −1) | (−1, −1) | (0, 0) | 1 | 8, 36 | yes | all 9 offsets, 3 min |
| L10n45_1 | 28 | (−3, −2) | (−3, −2) | (0, −1) | 1 | 8, 35 | yes | none at any offset (0 s s) |
| L10n45_2 | 28 | (−4, −1) | (−4, −1) | (−1, 0) | 1 | 6, 26 | yes | none at any offset (0 s s) |
| m(L10n45)_1 | 28 | (−3, −1) | (−3, −1) | (0, 0) | 1 | 8, 34 | yes | all 9 offsets, 16 min |
| m(L10n45)_2 | 28 | (−3, −1) | (−3, −1) | (0, 0) | 1 | 6, 21 | yes | all 9 offsets, 39 s |
| L10n46_1 | 28 | (−3, −1) | (−3, −1) | (0, 0) | 3 | 6, 21 | yes, mirror-blind | all 9 offsets, 54 s |
| L10n54_1 | 28 | (−1, −1) | (−1, −1) | (0, 0) | 2 | 8, 26 | yes | all 9 offsets, 5 min |
| m(L10n54)_1 | 29 | (−4, −3) | (−4, −3) | (−1, 0) | 2 | 8, 31 | yes | none at any offset (0 s s) |
| L10n56_1 | 29 | (−4, −3) | (−4, −3) | (−1, 0) | 0 | 8, 35 | yes | none at any offset (1 s s) |
| L10n56_2 | 29 | (−6, −2) | (−6, −2) | (−1, 1) | 0 | 10, 33 | yes | none at any offset (0 s s) |
| m(L10n56)_1 | 29 | (−1, −1) | (−1, −1) | (0, 0) | 0 | 8, 38 | yes | paused before finishing, offsets done: none |
| L10n57_1 | 29 | (−4, −1) | (−4, −1) | (−1, 0) | 0 | 8, 37 | yes | none at any offset (1 s s) |
| L10n57_2 | 29 | (−3, −2) | (−3, −2) | (0, 1) | 0 | 10, 34 | the mirror's | none at any offset (0 s s) |
| m(L10n57)_1 | 30 | (−3, −1) | (−1, −3), components swapped | (0, 0) | 0 | 8, 36 | yes | all 9 offsets, 76 s |
| L11n119_1 | 30 | (3, −1) | (3, −1) | (0, 0) | 0 | 8, 42 | yes | not started (paused) |
| m(L11n119)_1 | 30 | (−10, −1) | (−10, −1) | (−1, 0) | 0 | 8, 35 | yes | none at any offset (0 s s) |
| L11n132_1 | 30 | (−10, −1) | (−10, −1) | (−1, 0) | 1 | 8, 37 | yes | none at any offset (0 s s) |
| m(L11n132)_1 | 31 | (3, −1) | (3, −1) | (0, 0) | 1 | 8, 32 | yes | stopped at 20 min, offsets done: 0 |
| m(L11n132)_2 | 31 | (3, −1) | (3, −1) | (0, 0) | 1 | 6, 23 | yes | all 9 offsets, 11 min |
| L11n133_1 | 31 | (−10, −1) | (−10, −1) | (−1, 0) | 3 | 8, 33 | yes | none at any offset (0 s s) |
| m(L11n133)_1 | 31 | (3, −1) | (3, −1) | (0, 0) | 3 | 6, 23 | yes | stopped at 20 min, offsets done: none |
| L11n139_1 | 31 | (1, −1) | (1, −1) | (0, 0) | 1 | 8, 30 | yes | all 9 offsets, 7 min |
| L11n139_2 | 31 | (1, −1) | (1, −1) | (0, 0) | 1 | 6, 25 | yes | all 9 offsets, 57 s |
| m(L11n139)_1 | 32 | (−8, −1) | (−8, −1) | (−1, 0) | 1 | 8, 35 | yes | none at any offset (1 s s) |
| L11n140_1 | 32 | (−8, −1) | (−8, −1) | (−1, 0) | 1 | 6, 22 | yes | none at any offset (0 s s) |
| m(L11n140)_1 | 32 | (1, −1) | (1, −1) | (0, 0) | 1 | 8, 26 | yes | all 9 offsets, 9 s |
| m(L11n140)_2 | 32 | (1, −1) | (1, −1) | (0, 0) | 1 | 10, 39 | yes | paused before finishing, offsets done: 0 |
| m(L11n140)_3 | 32 | (1, −1) | (1, −1) | (0, 0) | 1 | 8, 38 | yes | paused before finishing, offsets done: none |
| m(L11n140)_4 | 32 | (1, −1) | (1, −1) | (0, 0) | 1 | 6, 25 | yes | all 9 offsets, 3 min |
| L11n148_1 | 33 | (1, −1) | (1, −1) | (0, 0) | 3 | 6, 25 | yes | stopped at 20 min, offsets done: none |
| m(L11n148)_1 | 33 | (−8, −1) | (−8, −1) | (−1, 0) | 3 | 8, 31 | yes | none at any offset (0 s s) |
| L11n204_1 | 33 | (−6, −3) | (−6, −3) | (−1, 0) | 4 | 6, 20 | yes | none at any offset (0 s s) |
| L11n204_2 | 33 | (−7, −2) | (−7, −2) | (−2, 1) | 4 | 10, 34 | yes | none at any offset (0 s s) |
| m(L11n204)_1 | 33 | (1, −1) | (1, −1) | (0, 0) | 4 | 6, 23 | yes | stopped at 20 min, offsets done: none |
| L11n205_1 | 34 | (−6, −1) | (−6, −1) | (−1, 0) | 4 | 8, 35 | yes, mirror-blind | none at any offset (4 s s) |
| m(L11n205)_1 | 34 | (1, −3) | (1, −3) | (0, 0) | 4 | 8, 34 | yes, mirror-blind | paused before finishing, offsets done: none |
| L11n218_1 | 34 | (1, −3) | (1, −3) | (0, 0) | 0 | 8, 34 | yes | all 9 offsets, 76 s |
| L11n218_2 | 34 | (−1, −2) | (−1, −2) | (0, 1) | 0 | 10, 36 | yes | paused before finishing, offsets done: none |
| m(L11n218)_1 | 34 | (−6, −1) | (−6, −1) | (−1, 0) | 0 | 8, 35 | yes | none at any offset (0 s s) |
| L11n219_1 | 35 | (1, −3) | (1, −3) | (0, 0) | 0 | 8, 30 | yes | none at any offset (2 s s) |
| m(L11n219)_1 | 35 | (−6, −1) | (−6, −1) | (−1, 0) | 0 | 6, 22 | yes | none at any offset (0 s s) |
| L11n226_1 | 35 | (−6, −3) | (−6, −3) | (−1, 0) | 0 | 8, 33 | yes | none at any offset (0 s s) |
| m(L11n226)_1 | 35 | (1, −1) | (1, −1) | (0, 0) | 0 | 8, 36 | yes | paused before finishing, offsets done: none |

## Linearized contact homology

For a link, the degree of a chord between the two components depends on how their Maslov potentials are offset.
The plat code fixes one offset, which depends on the diagram, so the code's linearized polynomials of two diagrams
of the same link can differ by that choice alone. `atlas.lin_polys_by_mixed_shift` moves the blue component's
potential by s, which adds s to chords from it to the red component and subtracts s from chords the other way,
and recomputes the graded augmentations and linearized polynomials over Z/2 (at t = −1). The profile of a diagram
is the set of linearized polynomials at each offset. Two diagrams of the same Legendrian link must give the same
profile up to a translation of s. Augmentation counts are not compared, since they change under stabilization of
the DGA.

### The run

Each diagram was run at s = 0, 1, −1, 2, −2, 3, −3, 4, −4 in that order, four diagrams at a time, each stopped
after 20 minutes if not finished (the aim was at least 15). 197 diagrams finished, in under 20 minutes each; 8
were stopped at 20 minutes, all at the first or second offset (the augmentation search at the middle offsets is
the slow part). The scan was then paused on request: 8 diagrams were part way through (m(L11n205)_1 had run 17
minutes, the others less) and 2 had not started (m(L10n42)_1 and L11n119_1). **These 18 diagrams still need to
be completed**; they are to be rerun once the speed-ups for large plat computations are in:

- Stopped at 20 minutes: m(L9n4)_1, L9n12_1, L10n23_1, L10n42_2, m(L11n132)_1, m(L11n133)_1, L11n148_1,
  m(L11n204)_1.
- Paused part way: m(L9n2)_2, m(L9n11)_4, m(L10n56)_1, m(L11n140)_2, m(L11n140)_3, m(L11n205)_1, L11n218_2,
  m(L11n226)_1.
- Not started: m(L10n42)_1, L11n119_1.

Of the finished diagrams, 123 have no graded augmentations at any offset (this includes every diagram with a
component of nonzero rotation number), so LCH says nothing about them here.

To make the scan feasible, `lin_polys_by_mixed_shift` now computes only the linearized polynomials (one per
augmentation) instead of first building every bilinearized complex (one per pair of augmentations); m(L6a3)_1 at
s = 0 (86 augmentations) went from more than 9 minutes to 12 s, and the slow tests give the same profiles as before.

### Far from the middle

A profile only has finitely many offsets computed, but it is determined exactly beyond a known range. Once s is
past every offset at which some mixed chord has degree 0, a graded augmentation must vanish on every mixed chord,
so the augmentations are exactly the pairs of augmentations of the two components, the same set for every such s.
The linearized complex then splits into a pure part, which does not depend on s, and the two mixed parts, whose
degrees move by −s and +s. So past that range the profile has the form C + q^(−s) A + q^(s) B (one such polynomial
per pair of augmentations), with fixed C, A and B. The range is stored per diagram as `tail_from`. Where a profile
did not reach two offsets past the range on a side, extra offsets were computed (up to s = ±10). The comparisons
below use the profiles extended this way to s = ±16, which is far enough that any translation lining two profiles
up stays inside.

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

### Switchability

Exchanging the two components of a link reflects the offset, s → −s. So if the components can be exchanged by a
Legendrian isotopy, the profile is symmetric: P(s) = P(c − s) for some c. Here is every diagram the atlas marks
other than with a dash:

| Name | Atlas mark | LCH profile |
|---|---|---|
| L2a1_1 | ✓ switchable | symmetric about s = 0 |
| L4a1_1 | ✓ switchable | symmetric about s = 0 |
| m(L4a1)_2 | ✓ switchable | no graded augmentations at any offset, so no information |
| m(L5a1)_1 | ✓ switchable | symmetric about s = 1/2 |
| L6a1_1 | ✓ switchable | symmetric about s = 1 |
| L6a1_2 | ✓ switchable | symmetric about s = 0 |
| m(L6a1)_1 | ✓ switchable | symmetric about s = 0 |
| L6a2_1 | ✓ switchable | no graded augmentations at any offset, so no information |
| L6a3_1 | ✓ switchable | symmetric about s = 0 |
| L6a3_2 | ✓ switchable | no graded augmentations at any offset, so no information |
| m(L6a3)_1 | ✓ switchable | symmetric about s = 0 |
| L7a4_1 | ✓ switchable | symmetric about s = 3/2 |
| L7a4_2 | ✓ switchable | symmetric about s = 1/2 |
| m(L7a5)_1 | ✗? (believed not, grids up to size 11) | no graded augmentations at any offset, so no information |
| m(L7a5)_2 | ✗? (believed not, grids up to size 10) | no graded augmentations at any offset, so no information |
| L7a6_1 | ✗ not switchable (proved by LCH) | **not symmetric: components cannot be switched** |
| L9n13_1 | ✗? (believed not, grids up to size 10) | symmetric about s = −1 |
| L9n18_1 | ✓ switchable | symmetric about s = 0 |
| m(L9n18)_1 | ✓ switchable | symmetric about s = 0 |
| m(L10n44)_1 | ✗? (believed not, grids up to size 10) | symmetric about s = 0 |
| L10n54_1 | ✗? (believed not, grids up to size 10) | **not symmetric: components cannot be switched** |

All the switchable diagrams with augmentations are symmetric, which checks the conversions and the scan against
the atlas. The two asymmetric profiles are the interesting ones:

- **L7a6_1** (the atlas's proof by LCH): past the range, P(s) = 2q + q^(−s)(q + 2) + q^(s)(2 + q^(−1)), so
  A = q + 2 and B = 2 + q⁻¹. Symmetry would need A = q^c B for some c, but A has coefficients 1, 2 from the top and
  B has 2, 1, so no c works. `test_L7a6_components_cannot_be_switched`.
- **L10n54_1**: past the range, P(s) = 2q + q^(−s)(1 + 3q⁻¹) + q^(s)(3q + 1), so A = 1 + 3q⁻¹ and B = 3q + 1:
  again coefficients 1, 3 against 3, 1, so no c works and the components of this Legendrian link cannot be
  exchanged. The middle of the profile is not symmetric either (2q + 5 + q⁻¹ and 3q + 6 + q⁻¹ at one offset,
  4q + 1 + 3q⁻¹ and 5q + 2 + 3q⁻¹ at the next). As a check, shifting the red component instead of the blue gives
  exactly the reflected profile, as it should. The atlas lists this as believed but unproved, so this settles it,
  assuming the code's LCH. `test_L10n54_components_cannot_be_switched`.

L9n13_1, also marked ✗?, has a symmetric profile, so LCH gives no obstruction there; m(L7a5)_1 and m(L7a5)_2 have
no graded augmentations, so LCH says nothing; m(L10n44)_1 has a profile symmetric about s = 0, so no obstruction there either.

### Diagrams with the same classical invariants

Pairs of diagrams of the same link type with the same (tb1, tb2) and the same rotation numbers up to sign, which
only a finer invariant can tell apart. Profiles are compared up to translation of the offset (and reflection,
when the components can be exchanged topologically and tb1 = tb2). "differ" means no translation lines the two
profiles up, so they are different Legendrian links; "same" means the profiles agree after a translation, so LCH
does not separate them (they may still be different).

| Diagrams | (tb1, tb2) | abs rot | LCH |
|---|---|---|---|
| L6a1_1 and L6a1_2 | (−1, −1) | (0, 0) | differ |
| m(L7a1)_3 and m(L7a1)_4 | (−5, −1) | (0, 0) | no augmentations |
| L7a2_1 and L7a2_2 | (−6, −1) | (1, 0) | no augmentations |
| m(L7a2)_3 and m(L7a2)_4 | (−1, −1) | (0, 0) | differ |
| m(L7a3)_2 and m(L7a3)_3 | (−7, −2) | (0, 1) | no augmentations |
| L7a4_1 and L7a4_2 | (−1, −1) | (0, 0) | differ |
| m(L7a5)_1 and m(L7a5)_2 | (−2, −2) | (1, 1) | no augmentations |
| m(L7a5)_3 and m(L7a5)_4 | (−3, −1) | (0, 0) | same |
| L8n1_1 and L8n1_2 | (−3, −1) | (0, 0) | differ |
| m(L9n1)_1 and m(L9n1)_2 | (1, −1) | (0, 0) | differ |
| m(L9n2)_1 and m(L9n2)_2 | (1, −1) | (0, 0) | undecided (a run did not finish) |
| m(L9n2)_1 and m(L9n2)_3 | (1, −1) | (0, 0) | differ |
| m(L9n2)_2 and m(L9n2)_3 | (1, −1) | (0, 0) | undecided (a run did not finish) |
| m(L9n3)_1 and m(L9n3)_2 | (1, −1) | (0, 0) | differ |
| L9n6_1 and L9n6_2 | (−10, −1) | (1, 0) | no augmentations |
| L9n7_1 and L9n7_2 | (−8, −1) | (1, 0) | no augmentations |
| m(L9n7)_1 and m(L9n7)_2 | (1, −1) | (0, 0) | differ |
| L9n8_1 and L9n8_2 | (−8, −1) | (1, 0) | no augmentations |
| m(L9n8)_1 and m(L9n8)_2 | (1, −1) | (0, 0) | differ |
| L9n10_1 and L9n10_2 | (−1, −1) | (0, 0) | same |
| m(L9n10)_2 and m(L9n10)_3 | (−4, −3) | (1, 0) | no augmentations |
| m(L9n10)_4 and m(L9n10)_5 | (−5, −2) | (0, 1) | no augmentations |
| m(L9n10)_7 and m(L9n10)_8 | (−6, −1) | (1, 0) | no augmentations |
| m(L9n10)_7 and m(L9n10)_9 | (−6, −1) | (1, 0) | no augmentations |
| m(L9n10)_7 and m(L9n10)_10 | (−6, −1) | (1, 0) | no augmentations |
| m(L9n10)_8 and m(L9n10)_9 | (−6, −1) | (1, 0) | no augmentations |
| m(L9n10)_8 and m(L9n10)_10 | (−6, −1) | (1, 0) | no augmentations |
| m(L9n10)_9 and m(L9n10)_10 | (−6, −1) | (1, 0) | no augmentations |
| m(L9n11)_1 and m(L9n11)_2 | (−1, −3) | (0, 0) | same |
| m(L9n11)_4 and m(L9n11)_5 | (−3, −1) | (0, 0) | undecided (a run did not finish) |
| L9n13_3 and L9n13_4 | (−5, −1) | (0, 0) | same |
| L9n14_3 and L9n14_4 | (−1, −1) | (0, 0) | same |
| L9n17_2 and L9n17_3 | (−7, −2) | (0, 1) | no augmentations |
| L9n17_2 and L9n17_4 | (−7, −2) | (0, 1) | no augmentations |
| L9n17_3 and L9n17_4 | (−7, −2) | (0, 1) | no augmentations |
| L9n17_5 and L9n17_6 | (−7, −2) | (2, 1) | no augmentations |
| m(L9n17)_1 and m(L9n17)_2 | (1, −1) | (0, 0) | differ |
| m(L10n24)_1 and m(L10n24)_2 | (−1, −4) | (0, 1) | no augmentations |
| m(L10n24)_4 and m(L10n24)_5 | (−3, −2) | (0, 1) | no augmentations |
| L10n42_1 and L10n42_2 | (1, −1) | (0, 0) | undecided (a run did not finish) |
| L10n44_1 and L10n44_2 | (−4, −3) | (1, 0) | no augmentations |
| L10n44_3 and L10n44_4 | (−5, −2) | (0, 1) | no augmentations |
| L10n44_5 and L10n44_6 | (−6, −1) | (1, 0) | no augmentations |
| m(L10n45)_1 and m(L10n45)_2 | (−3, −1) | (0, 0) | differ |
| m(L11n132)_1 and m(L11n132)_2 | (3, −1) | (0, 0) | undecided (a run did not finish) |
| L11n139_1 and L11n139_2 | (1, −1) | (0, 0) | same |
| m(L11n140)_1 and m(L11n140)_2 | (1, −1) | (0, 0) | undecided (a run did not finish) |
| m(L11n140)_1 and m(L11n140)_3 | (1, −1) | (0, 0) | undecided (a run did not finish) |
| m(L11n140)_1 and m(L11n140)_4 | (1, −1) | (0, 0) | differ |
| m(L11n140)_2 and m(L11n140)_3 | (1, −1) | (0, 0) | undecided (a run did not finish) |
| m(L11n140)_2 and m(L11n140)_4 | (1, −1) | (0, 0) | undecided (a run did not finish) |
| m(L11n140)_3 and m(L11n140)_4 | (1, −1) | (0, 0) | undecided (a run did not finish) |

L6a1: the atlas says LCH tells its two L6a1 links apart, and the code agrees: L6a1_2 has 2q + 4 and q + 3 at one
offset, which L6a1_1 has at none (L6a1_2's profile is the same as that of L4a1). `test_the_two_L6a1_links_differ`.

## Leads for more work

- The pairs whose profiles agree (listed "same") and the diagrams with no graded augmentations need another
  invariant: augmentations over other fields, the characteristic algebra, or rulings.
- L10n57_2 has the Jones polynomial of m(L10n57); worth checking against the authors' own data, or against
  Mike Wong's corrections if there are others.
- Complete the LCH scan of the 18 unfinished diagrams listed under "The run", after the speed-ups for large plat
  computations land; then fill in their rows, the pairs they belong to (L10n42, m(L9n2), m(L11n132),
  m(L11n140)) and `atlas_lch_profiles.json`. These are the largest plats (the converted plats are larger than
  hand-drawn ones, and the augmentation search is the slow part).
