# Legendrian links

An interactive application for analyzing Legendrian links. This project is currently under active development.

The program focuses on enumerations of augmentations and computation of bilinearized homologies of LCH algebras and [planar diagram algebras (PDA)](https://arxiv.org/abs/2205.13031).  It uses plat diagrams to represent Legendrians in R3. Plats make [holomorphic disks particularly nice](https://arxiv.org/abs/2104.00505) (helping with algorithmic computation), although putting a Legendrian in plat position will typically introduce many extra crossings. Analysis of links is accessible through a web application (with minimal dependencies) for easy visual inspection of link diagrams. This means you don't need to know how to code to analyze basic examples.

Augmentations and (bi)linearized homology are computed over Z/p for a prime p (`coeff_mod`, default 2). LCH differentials can also be computed over the integers, which Flore Le Roux added as part of her M2 thesis. The planar diagram algebra is computed over Z/2, and the surgery and symplectic homology code works over Q.

Much of this recreates [Sivek's lch.sage](https://www.ma.imperial.ac.uk/~ssivek/code/lch.sage) so that it will be applicable to PDA and be able to handle heavy computations. We've also benefited from studying code written by Josh Sabloff and collaborators which extends [gridlink](https://github.com/3-manifolds/gridlink). The most developed parts of this software are performance optimized algorithms for enumerating points in varieties over finite fields (see `src/legendrian_links/polynomials.py`) and algorithmic computations of spectral sequence Betti numbers (see `src/legendrian_links/algebra/`). For an explanation of the latter, see [this note](https://drive.google.com/file/d/1BmXbRcE-ZUWhSj6n8E_wcMgKTp2UKWvf/view?usp=sharing).

For how the code works, with the mathematics behind it, the algorithms and the architecture, see [docs/code_explanation.md](docs/code_explanation.md). Its examples, and those of the trefoil walkthrough, run as tests (`tests/test_docs.py`). [docs/trefoil_walkthrough.md](docs/trefoil_walkthrough.md) follows the trefoil through the LCH computation function by function, and [docs/atlas_links.md](docs/atlas_links.md) reports on the two-component links of Chongchitmate and Ng's atlas. [docs/results.md](docs/results.md) lists what the code has been checked against (knot atlases, published DGAs, symplectic homology) and how to rerun each check.

# Installation

The code is a Python package, `legendrian_links`, and needs Python 3.12 or later. To install it from the root of the project:

```
$ python3 -m venv .venv
$ source .venv/bin/activate
$ python -m pip install -e ".[dev]"
```

The `-e` flag installs it in editable mode, so changes to the code take effect without reinstalling. To run the web server:

```
$ flask --app legendrian_links.web.app run
```

or `python -m legendrian_links.web.app`.

## Layout

- `src/legendrian_links/`: the package. `plat_diagram.py` holds `PlatDiagram`, with the front pieces in `front.py`, disks in `disks.py` and generators in `generators.py`. The LCH and RSFT methods of `PlatDiagram` are in `lch.py` and `rsft.py`, and `pda.py` computes the planar diagram algebra differential.
- `src/legendrian_links/grid_diagrams.py`: grid diagrams and their conversion to plats. `atlas.py` holds the two-component links of Chongchitmate and Ng's atlas.
- `src/legendrian_links/algebra/`: linear algebra (`linear.py`), chain complexes and spectral sequences (`complexes.py`), the `DGA` class (`dga.py`), homotopy of augmentations (`homotopy.py`) and the augmentation category (`aug_category.py`).
- `src/legendrian_links/polynomials.py`: zero sets of polynomial systems over finite fields.
- `src/legendrian_links/rulings.py`: rho-graded normal rulings and ruling polynomials of plats, with or without 1-handles (`PlatDiagram.ruling_polynomial(rho)`), which say whether rho-graded augmentations exist, and for plats in R^3 how many there are over each F_q (Henry–Rutherford).
- `src/legendrian_links/surgery/`: contact homology after Legendrian surgery and symplectic homology (see [Surgery contact homology](#surgery-contact-homology)).
- `src/legendrian_links/data/links.json`: the table of links shown in the web app.
- `src/legendrian_links/web/`: the Flask app and its templates.
- `tests/`: the tests, one file per area.
- `src/legendrian_links/cli.py`: the command-line tools `legendrian-surgery` and `legendrian-atlas-scan`, installed with the package (`--help` lists their options; reinstall with `pip install -e .` if the commands are missing).
- `scripts/`: `pickled_run.py` runs a long augmentation computation in steps, pickling the DGA after each one so it can be resumed. The other two scripts are the commands above under their old names.
- `docs/`: the code explanation, the trefoil walkthrough, the atlas write-up and the results page, with their figures.

# Web interface

When you run the web server as above, a URL should appear which you can access from your web browser (stop the server with Ctrl+C). The page opens with a form: type in the link box to search the examples (`data/links.json`), the two-component links of the Legendrian link atlas and results computed before, and pick one from the menu (the box takes a link's name, such as `m3_1` for the right-handed trefoil, not a description); or give a plat or a grid diagram. Then tick what to compute and press Compute. The form fills in the URL arguments listed below, so a result can be shared or bookmarked by its URL. The `crossings` parameter gives a plat presentation of the link in the front projection, with crossing indices ranging from 0 to `n_strands` - 2, ordered from left to right.

The results page also has:
- A summary at the top: the classical invariants, the number of chords and, for each thing computed, its main answers (such as the linearized polynomials), with each row's name leading to its section.
- Clickable disks: tap a disk's term in the LCH table to shade that disk on the drawing, and tap a chord in the chords table to circle it.
- Augmentations by number: tap an augmentation's number, in the table of augmentations or the table of pairs, to highlight its row and column in the table of pairs. Clear marks clears these highlights too.
- Saved results: every finished computation is saved, so opening the same URL again shows it at once. The search box offers saved results (by name or invariant) as well as links; a polynomial, such as `q + 2`, finds the saved results that have that whole polynomial, in any order of its terms. A computation that takes more than a few seconds shows a "still computing" page that reloads itself until the result is ready.
- Export: the invariants as JSON, CSV or LaTeX (`/export.json`, `/export.csv`, `/export.tex` with the same URL arguments), and a box with the Python code that computes the same result with no time limit.
- Compare (`/compare`): two links side by side, with the invariants that differ marked. Type each side in the page's boxes as a link name, a page's URL or its URL arguments, such as `4_1&auto_dgas=lch`; a side that asks for nothing to compute compares LCH and rulings. In a URL, each side's `&` must be written `%26`, as in `/compare?a=m3_1%26auto_dgas%3Dlch&b=4_1%26auto_dgas%3Dlch`. Surgery and symplectic homology ranks are shown for reference only, since they are truncated computations.
- Saved links with the same invariants (`/similar`, with the same URL arguments as the results page): the saved results that agree with this one on every invariant both have.
- Wide drawings: two boxes above the drawing wrap a drawing wider than the page into rows, or fit it to the page width; the page remembers them. When the drawing scrolls sideways, the strand numbers stay in view.
- A dark mode, used when the browser or computer is set to dark. Drawings stay on a white background.
- Plat editor (`/editor`): draw a plat by tapping the front projection, then compute it. It starts from the plat of `n_strands` and `crossings`, or `link`, if given, with `num_strands_per_handle` for 1-handles. Each 1-handle is drawn as a pair of boxes, one at each end, around its strands (in the editor and on the results page). `/draw.svg` takes the same diagram arguments as the results page (`link`, or `n_strands` and `crossings`, or a grid, with `n_copy` and `mirror`) and gives the Lagrangian resolution alone.

Here is a screenshot for `http://127.0.0.1:5000/?n_strands=4&crossings=1,1,1&lch_signs=True` which computes the LCH algebra of the trefoil over the integers. Our convention for signs is given by Figure 4 of [Etnyre and Ng's survey](https://arxiv.org/abs/1811.10966).

![image info](./src/legendrian_links/web/static/screenshot_trefoil_signs.png)

The LCH DGA has one commuting variable `t_j` for each component `j` of the link (see [t variables](#t-variables) below).

Here is a screenshot for `http://127.0.0.1:5000/?n_strands=6&crossings=3,1,2,2,1,3,3&auto_dgas=rsft`, giving a [polyfillable link](https://arxiv.org/abs/1307.7998):

![image info](./src/legendrian_links/web/static/screenshot.png)

Here is a complete list of url arguments:
- `link`: The name of a link from the form's menu, such as `m3_1` or an atlas name, in place of `n_strands` and `crossings`. With no link, plat or grid, the page shows `m10_132_nv` with its RSFT DGA.
- `n_strands`: How many strands of the plat? Must be a positive integer, and even once the strands through 1-handles are left out.
- `crossings`: Crossings of the plat in the front projection. This will be resolved using Lagrangian resolution.
- `grid_x` and `grid_o`: A grid diagram in place of `n_strands` and `crossings`. Entry i of each comma separated list is the row of the X (or O) in column i, numbered from 1, with columns counted from the left and rows from the bottom, as in the [Legendrian knot atlas](https://sites.math.duke.edu/~ng/atlas/) and gridlink. The grid is converted to a plat (see [Grid diagrams](#grid-diagrams) below), and the page says which grid it came from. For example `http://127.0.0.1:5000/?grid_x=5,4,3,2,1&grid_o=2,1,5,4,3` is the atlas's first diagram of m(3_1).
- `grid`: A grid diagram as its corners instead, in place of `n_strands` and `crossings`: components separated by `|`, each a list of corners `column,row` in order around the component separated by `;`, with columns from the left and rows from the top, numbered from 0. For example `grid=0,0;2,0;2,2;0,2|1,1;3,1;3,3;1,3` is a Hopf link. A JSON list of lists also works.
- `num_one_handle`: Number of 1-handles, for Legendrians in #^k(S^1xS^2). Defaults to 0 (a plat in R3).
- `num_strands_per_handle`: Comma separated list of positive integers giving how many strands pass through each 1-handle. Its length must equal `num_one_handle`. See [One handles](#one-handles) below.
- `mirror`: If True, reverse the order of the front crossings. This reflects the front left to right, the contactomorphism `(x, y, z) -> (-x, -y, z)`; it keeps the topological knot type, so it is not the mirror knot (`m3_1` with `mirror=True` is still a right-handed trefoil, and for `crossings=1,1,1` nothing changes).
- `n_copy`: A positive integer n, to make the n-copy diagram (at most 4).
- `orientation_flips`: Comma separated list of True/False, one for each component. Will change the orientations of the link components. Reversing a component also shifts its Maslov potential by 1, keeping it even on strands oriented left to right and odd on strands oriented right to left. This changes the parity of the gradings of chords between that component and the others.
- `lch_signs`: If True, compute LCH DGA over the integers. Only differentials will be displayed and the remaining flags will be ignored.
- `auto_dgas`: `lch`, `rsft`, or both (`lch,rsft`, or the argument twice). Which DGAs should we analyze? Here `rsft` is the planar diagram algebra.
- `coeff_mod`: A prime p up to 97, to count LCH augmentations and compute its linearized homology over Z/p instead of Z/2. The `rsft` DGA stays over Z/2.
- `aug_fill_na`: 0 to p - 1 if used. Use only if there are many augmentations. Augmentations will always be computed with some variables set to `None` (meaning that they could take on any value, 0 or 1). If `aug_fill_na` is not None, we use this number to fill in these values.
- `lazy_disks`: If True, only draw the diagram, without computing disks or DGAs.
- `spec_poly`: If True and `auto_dgas=rsft`, will compute the spectral sequence polynomials associated to bilinearizations as described in [the article](https://arxiv.org/abs/2205.13031).
- `rsft_algebra`: `commutative` (the default), `cyclic` or `tensor`, the algebra of the `rsft` DGA (see below).
- `rsft_h1_coefficients`: If True, the `rsft` DGA has coefficients in `F[H1]`, one `T_j` per component.
- `rsft_partition`: A partition of the components for the `rsft` DGA, blocks separated by `|` and components within a block by commas, e.g. `0,1|2`. Defaults to every component in its own block.
- `lin_only`: If True, compute only the linearized Poincaré polynomials, one per augmentation, and not the bilinearized ones for pairs of augmentations. With many augmentations this is much faster (n complexes instead of n²).
- `surgery_ch`: If True, add a table of bounds on the contact homology of the Legendrian surgery on the link. See [Surgery contact homology](#surgery-contact-homology) below. Nothing is computed unless this is set.
- `surgery_max_weight`: The action weight cap for `surgery_ch`. Defaults to 8. Caps above 10 are refused; use the script for those.
- `surgery_degrees`: The degrees for `surgery_ch`, as a range or a comma separated list, e.g. `0-4` (the default) or `1,3`.
- `sh`: If True, add a table of the symplectic homology of the domain after Legendrian surgery (`compute_symplectic_homology`, see [Symplectic homology](#symplectic-homology) below).
- `sh_max_weight`, `sh_degrees`: The weight cap (default 8, at most 10) and degrees (default `0-4`) for `sh`.
- `sh_handle_model`: `truncation` (the default), `etgu-lekili` or `laurent`, the model of the 1-handles for `sh`.
- `sh_loop_class`, `sh_conjugacy_class`: With `sh_handle_model=laurent`, compute only one loop class (comma separated integers, one per 1-handle, e.g. `1,0`) or one conjugacy class (a word in the handle letters, e.g. `u0`).
- `simplify`: If True, cancel pairs of generators before computing `surgery_ch` and `sh`. Faster, with the same answer.
- `rulings`: If True, add a table of ruling polynomials (`PlatDiagram.ruling_polynomial`, see [Python interface](#python-interface) below).
- `ruling_rho`: The gradings of the rulings for `rulings`, comma separated, e.g. `0,1` (the default; 1 means ungraded).

True/false arguments are true when they read `True`, `1`, `yes` or `on` and false when they read `False`, `0`, `no` or `off` (in any case); anything else is refused. A bad argument, such as a crossing out of range, a number where a list is expected, or an `orientation_flips` list of the wrong length, gets the form back with the reason (HTTP 400). An argument the page does not read gets a note on the page and is otherwise ignored.

To keep the server responsive, the web app refuses plats with more than 40 strands or 500 crossings (after `n_copy`) and grids larger than 20, stops a computation after 120 seconds, and stops one that needs more than 1024 MB of memory (HTTP 503 for both). At most 2 computations run at once; others wait their turn. The computation runs in a separate process, so the Groebner timeout below works in the web app too. Larger computations can be done in Python or with the `legendrian-surgery` command, which have no limits. A script that uses the app object `APP` (for example its test client) must start under `if __name__ == '__main__':`, as for any program that uses `multiprocessing`.

These environment variables change the limits and the saved results:
- `LEGENDRIAN_WEB_TIMEOUT`: the time limit in seconds (default 120; 0 for none, which also computes in the server's own process with no memory limit).
- `LEGENDRIAN_WEB_MEMORY_MB`: the memory limit in MB (default 1024; 0 for none). Linux enforces it; macOS may not, and Windows has none.
- `LEGENDRIAN_WEB_JOBS`: how many computations run at once (default 2).
- `LEGENDRIAN_WEB_WAIT`: how many seconds a page waits for its computation before showing "still computing" (default 4).
- `LEGENDRIAN_WEB_STORE`: where results are saved: a folder, or `off` to save nothing (default `~/.cache/legendrian_links/results.sqlite3`). Results saved by an older version of the code are not reused. Only finished results are saved: a computation stopped by a limit starts again from the beginning when its page is opened again.
- `LEGENDRIAN_WEB_STORE_MB`: how large the saved results may grow before the least recently used are removed (default 500).

The background computations belong to one server process. With several worker processes (as with gunicorn), each runs its own computations, though they share the saved results.


If we modify the above URL to `http://127.0.0.1:5000/?n_strands=6&crossings=3,1,2,2,1,3,3&auto_dgas=rsft&spec_poly=True`, we'll see the collections of Poincaré polynomials from the above screenshot modified:

![image info](./src/legendrian_links/web/static/spec_poly_screenshot.png)

When using the planar diagram algebra (`rsft` as in the above example), the default partition fully separates the link; `rsft_partition` (a `PlatDiagram` argument, or `set_rsft(partition=...)`) groups components into blocks, such as `[[0, 1], [2]]`. Words then visit each block at most once, and the arcs of the planar diagrams are labeled by blocks. With one block for the whole link the algebra is the LCH DGA mod 2, which the tests check. Generators are words of chords written `{x_1,...,x_n}` where the `x_i` are the `x` coordinates of the chords in the diagram. Coefficients are in Z/2.

The differential counts disks inscribed in the planar diagram `PD(w)` of each word (`pda.py`; `rsft_method='legacy'` keeps the original computation for comparison). Options of `PlatDiagram`:

- `rsft_algebra`: `'commutative'` (the default), `'cyclic'` or `'tensor'`. Whether `d^2 = 0` holds in the tensor algebra is open: it fails for `poly_double_trefoil` and the 2-copies of the Hopf link and the trefoil, and holds in the commutative and cyclic quotients on every link we have tried. Bilinearized homology with two different augmentations depends on the order of factors, so in the commutative and cyclic algebras only linearized homology is computed.
- `rsft_h1_coefficients`: coefficients in `F[H1]`, one variable `T_j` per component counting passes through the same base points as the `t_j` of LCH. Augmentations set `T_j = 1`.

The grading of a word is `sum(mu(top x_i) - mu(bottom x_i)) + len(w) - 1`, with `mu` the Maslov potential. It is in `Z` when every rotation number is 0, in `Z/(2 gcd(rot))` otherwise, and in `Z` with `|T_j| = -2 rot_j` when `rsft_h1_coefficients=True`.

Computing augmentations in the web interface works best for links with small numbers of crossings (say, < 30). You can monitor the terminal to see what computations are happening. For small numbers of crossings, computations of bilinearized Poincare polynomials may still take a while. Typically things will take a long time if there are many augmentations, which can be seen in the terminal logs.

To visualize a plat diagram without computing any holomorphic disks, omit the `auto_dgas` flag. For example `http://127.0.0.1:5000/?n_strands=6&crossings=3,1,2,2,1,3,3&lazy_disks=True`. You can visualize links of any size without putting much strain on your computer.

## One handles

Legendrians in #^k(S^1xS^2) are drawn in Gompf standard form: the diagram has `k = num_one_handle` 1-handles, and some strands leave through the right side of a 1-handle and come back through the left side instead of closing up with cusps.

- The 1-handle strands occupy the top `sum(num_strands_per_handle)` strand positions, grouped consecutively: handle 0 uses the first `num_strands_per_handle[0]` strands, handle 1 the next block, and so on.
- The remaining `n_strands - sum(num_strands_per_handle)` strands are closed with left and right cusps as usual, so this number must be even.
- `n_strands` counts all strands, including the 1-handle strands. As usual, `crossings` takes indices from 0 to `n_strands - 2` and may involve 1-handle strands.
- Strands are matched up in reverse order across each 1-handle: the top strand at the right of a handle comes back as the bottom strand at its left. The Lagrangian resolution inserts a half twist for each 1-handle with more than one strand.
- In the diagram, each 1-handle is a pair of boxes, one on the left edge and one on the right, around the strands that go through it, with the handle's number inside.
- tb, rot and the linking matrix are shown as undefined. They are only well defined for null-homologous components, and counting crossings in the diagram does not compute them correctly in general. RSFT is not computed with 1-handles: `set_rsft` raises `NotImplementedError`, and the web page shows a note instead.

For example, `http://127.0.0.1:5000/?n_strands=4&crossings=1,1,1&num_one_handle=1&num_strands_per_handle=2&lch_signs=True` puts the top two strands through a single 1-handle and closes the bottom two with cusps.

The LCH DGA includes generators `C0_i_j_l`, the `c^0_{ij;l}` of [Ekholm and Ng](https://arxiv.org/abs/1307.8436), one for each 1-handle `l` and each pair of its strands `i < j`. Strands are labeled by their `y` value at the left edge of the diagram. A disk cannot pass through a 1-handle, but it can end in one between strands `i` and `j`, and this contributes `C0_i_j_l` to its word. These generators do not commute: `C0_i_j_l` appears in the word at the point where the disk meets the handle, in counterclockwise order with the other corners, which may be in the middle of the word. Their grading is `|C0_i_j_l| = m(i) - m(j) - 1`, where `m` is the Maslov potential. The Maslov potential of each component is normalized to be even on strands oriented left to right and odd on strands oriented right to left. Crossing signs are read from orientations and the signs in the Leibniz rule from gradings, so `d^2 = 0` over the integers needs this. On 1-handle strands it is also the parity Ekholm and Ng require.

Each 1-handle also has internal generators `Cp_i_j_l` (the `c^p_{ij;l}`) for `p >= 1` and all strands `i, j`, with grading `|Cp_i_j_l| = 2p - 1 + m(i) - m(j)`. These never appear in differentials of crossings. With `s_i = (-1)^{m(i)}` and `C0_i_j_l = 0` for `i >= j`, the internal differentials are
```
d(C0_i_j) = sum_m s_i s_m C0_i_m C0_m_j
d(C1_i_j) = delta_ij + sum_m s_i s_m (C0_i_m C1_m_j + C1_i_m C0_m_j)
d(Cp_i_j) = sum_{q=0}^{p} sum_m s_i s_m Cq_i_m C(p-q)_m_j    for p >= 2
```
There are infinitely many of these, so we keep `p <= P`, which is a sub-DGA since `d(Cp)` only involves `Cq` with `q <= p`. `P` is the smallest level such that every generator of degree at most `handle_max_degree` (a `PlatDiagram` argument, default 1) is included. Degrees 0 and 1 are all augmentations need; homology in degree `d` needs `handle_max_degree >= d + 1`, since generators just above the cutoff are missing.

Over the integers, a disk's sign is the product of the orientation signs of its corners. Crossing corners use the convention above. A `C0_i_j_l` corner has sign `+1` at the left end of the diagram (x=0) and `(-1)^(m(i) - m(j))` at the right end, following Ekholm and Ng (section 2.4.C). These signs cannot be checked by `d^2 = 0` alone: at one end they have the form `s_i s_j`, which `d^2 = 0` does not see, but they do change the DGA (for example, counts of augmentations to Z/3). The tests compare them with a hand-worked case and with the published differentials of half-twist crossings in Ekholm and Ng's Proposition 3.6. Augmentations and (bi)linearized homology are computed for diagrams with 1-handles too. Augmentations only see the generators of degree 0 and the differentials of degree 1, so with `handle_max_degree >= 1` (the default) the search is exact, and it finds the same augmentations for any larger cutoff; `set_lch` refuses `handle_max_degree = 0` unless `lazy_augs` is set. The Poincaré polynomials are cut off at degree `handle_max_degree - 1`, the last degree whose homology the truncation leaves right. `tests/test_handle_augmentations.py` checks them against a brute-force search mod 2 and mod 3 and against Reidemeister I moves on the plat strands. Augmentations graded mod 2 or mod 2r instead of over Z would need the model of Etgü and Lekili, and are not done.

## t variables

The LCH DGA is defined over `Z[t_0^(+-1), ..., t_(s-1)^(+-1)]`, with one variable `t_j` for each component `j`. The `t_j` commute with everything, as in [Ekholm and Ng](https://arxiv.org/abs/1307.8436) (section 2.4.A).

- Each component has one base point, at the right end (`x = 1`) of its topmost segment at the left edge of the diagram. In the web interface the base point is drawn as a dot labeled `t_j`, its segment carries an arrow showing the orientation, and the knots table lists the grading of each `t_j`. The base point is never at a crossing or in a 1-handle.
- A disk gets the factor `t_j^n`, where `n` counts the times its counterclockwise boundary passes the base point of component `j`: `+1` along the orientation of the component and `-1` against it. This is the convention of Etnyre and Ng's survey (section 3.1), and for their standard unknot we get their `d(a) = 1 + t^-1` exactly.
- The grading is `|t_j| = -2 rot`, which `PlatDiagram.t_gradings` stores. It is computed as how far the Maslov potential is off after going once around the component, so it is also defined with 1-handles. The Maslov potential jumps by that amount at the base point, and with these gradings the differential is homogeneous over Z even when `rot != 0`.
- Augmentations, bilinearized homology and cylinders are computed at `t_j = -1` (until December 2026 the code used `t_j = 1`; mod 2 the two are the same). The `DGA` argument `coefficient_subs` sets these values.
- For knots this misses nothing: a Z-graded augmentation of a knot to a field must send `t` to `-1` ([Leverson](https://arxiv.org/abs/1403.4982), Theorem 1.1). At `t = 1` most knots have no augmentations mod an odd prime; the trefoil has none to Z/3, against 10 at `t = -1`.
- For links, an augmentation may send each `t_j` to any nonzero value ([Henry and Rutherford](https://arxiv.org/abs/1308.4662), Definition 3.1). By default the code only looks at `t_j = -1` for every `j`. `pd.set_lch(t_values='all')` also finds the others: it builds one DGA for each choice of units, in `pd.lch_dgas_by_t`, with the counts in `pd.lch_n_augs_by_t`, and `pd.lch_dga` stays the one at `t_j = -1`. `t_values` also takes one choice, such as `(1, 1)`. For example, the 2-component `polyfillable` has 36 augmentations to Z/3 at `(t_0, t_1) = (-1, -1)` and 6 at `(1, 1)`, and to Z/5 it has 150 at `(-1, -1)` and 20 each at `(1, 1)`, `(2, -2)` and `(-2, 2)`. Units are written between `-p/2` and `p/2`. Bilinearized homology is only computed between augmentations with the same `t` values. Leverson's paper on links (*Augmentations and rulings of Legendrian links in #^k(S^1 x S^2)*, Pacific J. Math. 288 (2017), Theorem 1.1) shows that an even graded augmentation of a link with base points `t_1, ..., t_s` only has to send `t_1 ... t_s` to `(-1)^s`. The counts above fit this: every choice of `t` with augmentations has `t_0 t_1 = 1`.
- Moving the base point changes the DGA by replacing some generators `a` with `t^(+-1) a`.

# Python interface

Computing augmentations of DGAs with large numbers of generators can take hours or be impossible due to memory constraints. Even computing gradings for DGAs can be time consuming.

Once the package is installed, run the following code from any folder to set up the `PlatDiagram` object for a (5, 2) knot:
```
$ python
>>> import legendrian_links as ll
>>> front = [1 for _ in range(5)]
>>> pd = ll.PlatDiagram(n_strands=4, front_crossings=front, n_copy=2, lazy_disks=False, lazy_lch=True, lazy_rsft=True)
>>> pd.set_lch(lazy_augs=True, lazy_bilin=True)
>>> pd.lch_dga.set_augmentations()
>>> pd.lch_dga.set_all_bilin()
```
For diagrams with 1-handles, pass `num_one_handle` and `num_strands_per_handle` to `PlatDiagram`:
```
>>> pd = ll.PlatDiagram(n_strands=4, front_crossings=[1, 1, 1], num_one_handle=1, num_strands_per_handle=[2], lazy_disks=False, lazy_lch=True, lazy_rsft=True)
>>> pd.set_lch(coeff_mod=0, lazy_augs=True, lazy_bilin=True)
>>> pd.lch_dga.differentials
```
The `lazy...` options can prevent the kick-off of some potentially heavy computations. All of the URL arguments have counterparts for the python interface's initialization of `ll.PlatDiagram`, and [docs/code_explanation.md](docs/code_explanation.md) explains the options with examples. `set_augmentations` has options for hard cases, `batch_size` and `filtered` (section 6.3 there). We can also run the above with fewer commands:
```
$ python
>>> import legendrian_links as ll
>>> front = [1 for _ in range(5)]
>>> pd = ll.PlatDiagram(n_strands=4, front_crossings=front, n_copy=2, lazy_disks=False, lazy_lch=False, lazy_rsft=True)
```

To check a DGA, `dga.check_d_squared()` lists the generators `g` with `d(d(g)) != 0`, so an empty list means `d^2 = 0`. `dga.apply_differential(expr)` applies `d` to any polynomial by the Leibniz rule, and `dga.degree(term)` gives the degree of a monomial, counting `|t_j|` for LCH:
```
>>> pd = ll.PlatDiagram(n_strands=4, front_crossings=[1, 1, 1], lazy_disks=False)
>>> pd.set_lch(coeff_mod=0, lazy_augs=True, lazy_bilin=True)
>>> pd.lch_dga.check_d_squared()
[]
```

It can take a long time to compute augmentations and bilinearized homologies of DGAs. To store a DGA for later analysis, we use the `pickle` functions. Here is an example which assumes we have `pd` as above:
```
>>> lch = pd.lch_dga
>>> lch.pickle('my_favorite_dga.pk')
```
Now we can reload the dga with all of its computed data in a new session:
```
$ python
>>> import legendrian_links as ll
>>> lch = ll.DGA.from_pickle('my_favorite_dga.pk')
>>> lch.augmentations
... will show list of all augs ...
```
The pickle functionality only stores the data of a DGA, so that we can recover old DGAs even after our code has been updated.

It's often the case that the number of augmentations is too large to be stored in memory by any computer (eg. 2**100). If the number of augmentations is very large, they can still be computed and stored using "compressed representations". In the following example, we'll see that there are a small number of augmentations, meaning it is ok to "decompress" them to usual augmentations.
```
$ python
>>> import legendrian_links as ll
>>> front = [1 for _ in range(5)]
>>> pd = ll.PlatDiagram(n_strands=4, front_crossings=front, n_copy=1, lazy_disks=False, lazy_lch=True, lazy_rsft=True)
>>> pd.set_lch(lazy_augs=True, lazy_bilin=True)
>>> pd.lch_dga.set_augmentations(decompress=False)
2026-12-13 17:35:36,015|legendrian_links.utils:30|INFO|Starting execution set_augmentations
2026-12-13 17:35:36,021|legendrian_links.algebra.dga:576|INFO|Found 8 compressed augmentations of DGA
2026-12-13 17:35:36,021|legendrian_links.algebra.dga:581|INFO|Found 21 (uncompressed) augmentations of DGA
2026-12-13 17:35:36,021|legendrian_links.utils:32|INFO|Ending execution set_augmentations
>>> pd.lch_dga.decompress_augmentations()
```
Each compressed augmentation stands for p^k augmentations, where k is its number of free variables (the values `None`). Now we can proceed with computing bilinearized homologies, etc. If the number of augmentations is very large, we can select subsets of the augmentations using the `fill_na` option:
```
>>> pd.lch_dga.decompress_augmentations(fill_na=0)
```

To get the rho-graded ruling polynomial, {power of z: number of rulings}, with the exponent #switches - #right cusps + #components (Chekanov-Pushkar and Ng's atlas for knots):
```
>>> ll.PlatDiagram(n_strands=4, front_crossings=[1, 1, 1]).ruling_polynomial(rho=0)
{0: 2, 2: 1}
```
It is `None` when rho does not divide 2 rot. It takes milliseconds, so it is a quick test for whether rho-graded augmentations exist. For links it depends on the Maslov potential of each component; `maslov_shifts` shifts them (see `rulings.py`). With 1-handles the rulings are Leverson's (Pacific J. Math. 288 (2017), arXiv:1510.06071, Definitions 2.11 and 2.14; see docs/code_explanation.md, section 6.4).

To get the Baues-Lemaire cylinder of a DGA:
```
>>> cyl = pd.lch_dga.get_cylinder()
```
Each generator `x` gets copies `xL` and `xR` in the same degree and `xH` one degree higher, with `d(xH) = xR - xL + ...` (see the docstring of `DGA.get_cylinder`). No Koszul signs are inserted, so `d^2 = 0` holds only mod 2, and `get_cylinder` raises `NotImplementedError` for a DGA with `coeff_mod` other than 2. Until December 2026 `d(xL)` and `d(xR)` were wrong (each monomial was added once per factor, so even-length monomials dropped out mod 2); results computed with the cylinder before then should be redone.

## Grid diagrams

A Legendrian link can also be given by a grid diagram, which `PlatDiagram.from_grid` converts to a plat (`src/legendrian_links/grid_diagrams.py`). Give the grid either as the lists `X` and `O` (entry i is the row of the X or O in column i, numbered from 1 with rows from the bottom, as in the Legendrian knot atlas), or as `grid`, a list of components, each a list of corners `(column, row)` in order with rows from the top, numbered from 0:
```
>>> pd = ll.PlatDiagram.from_grid(X=[5, 4, 3, 2, 1], O=[2, 1, 5, 4, 3])   # m(3_1) #1 of the atlas
>>> pd.n_strands, pd.front_crossings
(4, [1, 2, 0, 2, 0, 2, 1])
>>> pd = ll.PlatDiagram.from_grid(grid=[[(0, 0), (2, 0), (2, 2), (0, 2)], [(1, 1), (3, 1), (3, 3), (1, 3)]])   # Hopf link
```
Other keyword arguments (`lazy_lch`, `mirror`, ...) are passed on to `PlatDiagram`, and the grid is kept as `pd.grid_diagram`. Rotating the grid 45 degrees counterclockwise gives a front (northwest corners become left cusps, southeast corners right cusps, and the vertical segment is in front at each crossing). Its cusps are then moved to the far left and right by Legendrian Reidemeister II moves, each adding two crossings, so the plat is usually larger than a plat drawn by hand. The conversion checks that the plat's tb and linking numbers are the grid's. `GridDiagram.from_xo` and `GridDiagram.to_xo` move between the two ways of writing a grid.

Grids from the Petkova–Schwartz atlas of arc index 10 (github.com/ipetkova/LegendrianAtlas, `layer1.csv`) use the other convention (northeast and southwest corners become cusps), with columns and rows numbered from 0 and rows from the bottom. Read them with the columns reversed, `PlatDiagram.from_grid(X=X[::-1], O=O[::-1], one_based=False)`, which gives the same Legendrian and the tb and r listed in the atlas; see `tests/test_petkova_atlas.py`.

# Poincare polynomials

The classes `ChainComplex` and `SpectralSequence` both have `poincare_poly()` methods. The `DGA` class can use these to compute polynomials associated to (bi)linearized homologies. (For a plain chain complex, `DGA.set_all_bilin` uses `DGA.bilin_poincare_poly`, which finds the same ranks with sparse integer elimination instead of building sympy matrices.) Our convention for polynomials of a chain complex yield
```latex
P(q) = \sum dim(H_{k})q^{k}.
```

To count the linearized homology of every augmentation over Z/2 without expanding the augmentations, use `DGA.linearized_poincare_counts()`: it returns `{Poincare polynomial: number of augmentations}` (the polynomials are those of `bilin_poincare_poly(aug, aug)`, and the counts add up to `n_augs`). It handles 64 augmentations per machine word and skips free generators that enter no entry of the linearized differential, so billions of augmentations take seconds to minutes (`algebra/bitsliced.py`). The ungraded lists of the Petkova–Schwartz atlas grids were computed this way.

Homotopy of augmentations is in `algebra/homotopy.py` (see docs/code_explanation.md, section 6.5). `DGA.are_homotopy_equivalent(aug_1, aug_2)` solves a linear system over Z/p (`homotopy.homotopy` returns the homotopy), and `DGA.set_homotopy_classes()` groups the augmentations into homotopy classes. The augmentation category itself (Hom_+ with m_1 and m_2, after Ng–Rutherford–Shende–Sivek–Zaslow, Proposition 4.26) is in `algebra/aug_category.py` (section 6.6): `aug_category.automorphism_count` gives |Aut e|. `rulings.nrss_check(pd)` checks Ng–Rutherford–Shende–Sivek's formula for the homotopy cardinality of the augmentation category of a knot:
```python
>>> from legendrian_links import rulings
>>> pd = ll.PlatDiagram(n_strands=4, front_crossings=[1, 1, 1], lazy_lch=True)
>>> pd.set_lch(coeff_mod=3)
>>> pd.lch_dga.n_augs, rulings.nrss_check(pd).cardinality.value
(10, 5)
```
For a spectral sequence, we set
```latex
P^{spec}(r, p, q) = \sum dim(E^{page}_{filt, deg})r^{page - 1}p^{filt}q^{deg}
```
where `page >= 1` is the page number, `filt` is the filtration degree of variables, and `deg` is the homological degree. Page 1 is the homology of the part of the differential that preserves the filtration, and the differential on page `page` lowers the filtration by `page`:
```latex
E^{page}_{filt, deg} --> E^{page}_{filt - page, deg-1}.
```
Note that this convention does not agree with the Leray-Serre convention. The code computes pages up to the length of the filtration, so the coefficient of the last power of `r` is the homology of the whole complex.

The `SpectralSequence` class is available for filtered, Z-graded chain complexes (meaning `grading_mod = 0`). In the following example, we compute the spectral sequence for the Morse homology of a heart-shaped sphere. The dots are critical points and the thin lines are Morse trajectories.

<img src="./src/legendrian_links/web/static/heart_sphere.png" width="50%">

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
The result we get can be verified by hand:
```python
p_poly = p + (q * p**2) + (p**3 + p**4)*q**2 + (r + r**2 + r**3)*(p + (p**4)*(q**2))
```
`specseq.representatives()` gives chains whose classes form a basis of each page: its value at `(k, filt, deg)` is a list of chains `{generator: coefficient}`, one for each unit of the coefficient of `r**k * p**filt * q**deg`. Here `(3, 4, 2)` gives `[{w: 1, x: 1}]`, the class of the sphere, and `(0, 2, 1)` gives `[{y: 1}]`, which `x` kills on the next page. `DGA.bilin_spectral_representatives(aug_1, aug_2)` does the same for a bilinearized complex.

# Surgery contact homology

The subpackage `legendrian_links.surgery` gives bounds on the contact homology CH(X) for contact (-1)-surgery (Legendrian surgery) on a link in the standard contact 3-sphere. Surgery gives a contact 3-manifold Y, and X is its filling, the Weinstein 4-manifold made by attaching 2-handles to B^4 along the link. Following [Bourgeois, Ekholm and Eliashberg](https://arxiv.org/abs/0911.0026), CH(X) is the contact homology of Y linearized with the augmentation that the filling X induces, so it depends on the filling; CH(B^4) is the same for the standard S^3 and its filling B^4. By their Theorem 5.2, CH(X) is the homology of CH(B^4) plus the cyclic complex LH^cyc of the link's LCH DGA, with a connecting map delta between them. Here:

- `h_k` is the dimension of the degree `k` homology of LH^cyc over Q, computed from cyclic words of chords up to an action weight cap `W`. The words of weight at most `W` span a subcomplex F_W, and `h_k` is the rank of H_k(F_W) -> H_k(F_{W+window}), which removes classes that only survive because the words that kill them are above the cap.
- `c_k` is the dimension of CH_k(B^4): 1 in each odd degree `k >= 3` and 0 otherwise. These are Bourgeois, Ekholm and Eliashberg's degrees, which grade a Reeb orbit by its Conley-Zehnder index (their section 2.1 and footnote 2); the orbits of S^3 have CZ = 3, 5, 7, ..., which the more common grading CZ + n - 3 would put in degrees 2, 4, 6, ....
- delta counts holomorphic cylinders and is not computed. So the result gives `h_k + c_k - min(c_{k+1}, h_k) - min(c_k, h_{k-1}) <= dim CH_k(X) <= h_k + c_k`, which is exact whenever delta is forced to vanish.

Conventions: the DGA is the integer LCH DGA at `t_j = -1`, with gradings as in the rest of the package. Every component must have rot = 0, and diagrams with 1-handles are refused (contact homology with 1-handles would need CH(#S^1 x S^2)); symplectic homology, below, takes them. A degree is marked stable when `h_k` equals the same persistence rank one window lower, the rank of H_k(F_{W-window}) -> H_k(F_W). That is evidence that the rank has settled, not a proof. Ranks are computed modulo two large primes and checked exactly over Q for matrices with at most 2,000 columns; the output says which degrees were not checked exactly.

From Python:
```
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
In the web interface, add `surgery_ch=True` to a URL, e.g. `http://127.0.0.1:5000/?n_strands=4&crossings=1,1,1&surgery_ch=True`. The web app uses `window=2`.

Limits: the number of cyclic words grows exponentially with the cap, so caps above about 12 take minutes even for the trefoil. For knots like the trefoil, `h_0` grows without bound as the cap goes up, and low degrees stay unstable at any reachable cap, so read those values as truncated. Only degrees marked stable should be read as estimates of the true ranks, and even those are not proofs.

## Cancelling generators

`legendrian_links.surgery.cancel(dga)` shrinks a `QuiverDGA` without changing its homology. Whenever a generator `a` has `d a = ±b + v`, where `v` contains neither `a` nor `b` and `d b` does not contain `a`, the pair is removed: `a` is set to 0 and `b` is replaced by `∓v` everywhere (Chekanov's destabilization). The result is quasi-isomorphic to the original, so the homology of LH^cyc is unchanged. Pairs are chosen heaviest first, then by name, so the output is deterministic. Substituting can make words heavier, so the weights are carried over from the original DGA and raised where needed; `weights_kept` says whether they changed. Do not use the cancelled DGA for augmentations or bilinearized homology.

- `compute_surgery_ch(..., simplify=True)` cancels before building the cyclic complex. The result lists the cancelled pairs in `cancelled`. Ranks at a finite cap can differ from the unsimplified ones until both have settled.
- `acyclicity_certificate(dga, max_weight)` looks, for each component `i`, for `x` with `d x = e_i` among the degree 1 loops of weight at most `max_weight`, solving exactly over Q. A certificate proves that every homology class of the DGA at that component is zero, as for a stabilized knot; finding none proves nothing. With a certificate at every component the DGA is acyclic, so its Hochschild homology (symplectic homology, below) vanishes, but the cyclic complex LH^cyc need not, since it leaves out the empty word (the twice stabilized unknot still has h_1 = h_3 = 1). `check_certificate` recomputes `d x`.
- `growth_profile(dga, caps, degrees)` returns r(W), the sum over the given degrees of the rank of H_k(F_W) -> H_k(F_{2W}) for the cyclic complex LH^cyc, and `fit_growth` fits log r against log W (polynomial degree) and against W (exponential rate). The weights are within constant factors of the true action, so the type of growth is meaningful, but these are estimates from a few caps. For the tb = -1 unknot r(W) = W / 2, degree 1.

## Symplectic homology

`compute_symplectic_homology(source, degrees, max_weight, window)` computes the symplectic homology SH(X) of the 4-manifold X obtained by attaching 2-handles to B^4 along the link. Bourgeois, Ekholm and Eliashberg's Corollary 5.7 gives SH(X) = LH^Ho, the Hochschild homology HH(A) of the link's DGA A over R = Q^{components}. Since SH(B^4) = 0 there is no unknown connecting map, so unlike `compute_surgery_ch` the ranks are the answer, up to truncation by action weight.

- The complex (`HochschildComplex`, in `surgery/hochschild.py`) is the small model from the bimodule resolution: the empty loops `t_i` in degree 0, and for each word that closes up into a loop, read from its first letter, a checked copy in degree |w| and a hatted copy (first letter marked) in degree |w| + 1. The module docstring has the differential and its signs. `check_d_squared` tests d^2 = 0, and the tests compare the reduced complex with the normalized bar complex, degree by degree.
- Degrees: LH^Ho_j is SH^{2-j}(X) in the cohomological convention of Seidel and Etgü–Lekili, and H_j(LQ; Q) when X = T*Q. The unit of SH is in degree j = 2, and the `t_i` match H^2(X). The result's `sh_degree` gives 2 - j, and `h`, `h_stable` and `window` mean the same as for `compute_surgery_ch`.
- `simplify=True` cancels pairs of generators first; HH does not change under quasi-isomorphism.
- Checks: the tb = -1 unknot gives rank 1 in every degree j >= 0, which is H_*(LS^2; Q) for X = T*S^2. A stabilized unknot gives 0. The Hopf link (the A_2 Milnor fiber) gives 2, 2, 2 in degrees 0, 1, 2 at caps 6 to 10, and 2 in every degree from 0 to 6, stable, at cap 30, matching [Etgü and Lekili](https://arxiv.org/abs/1502.07922), Corollary 42 (rank 2 in every degree j >= 0).

1-handles: for a link in #k(S^1 x S^2), X is (♮k S^1 x B^3) with 2-handles, and since the subcritical part has SH = 0, still SH(X) = HH(A), with A the full Ekholm–Ng DGA including the internal handle generators `c^p_{ij}`. Every component must have rot = 0 (`PlatDiagram.rotation_number_with_handles`, Gompf's cusp count), which makes the grading single-valued. The DGA is infinite, so `QuiverDGA.from_plat_diagram(pd, handle_levels=P)` keeps the levels p <= P. Each `c^p` weighs at least 2p - 1, so with the default `handle_model='truncation'` the code takes P = ceil((max_weight + window + 1) / 2), which makes every filtered piece it uses exactly that of the infinite DGA. `handle_model='etgu-lekili'` keeps p <= 1, the subalgebra that Etgü and Lekili (arXiv:1703.04515, Theorem 12) show is quasi-isomorphic to the whole: the same HH with other weights, useful as a cross-check over long windows. A strand through a handle once and closed up (`PlatDiagram(n_strands=1, front_crossings=[], num_one_handle=1, num_strands_per_handle=[1])`) gives SH = 0, as X = B^4, and a standard unknot beside it gives T*S^2 again, in both models.

`handle_model='laurent'` (surgery/laurent.py) replaces each 2-strand handle by an invertible letter `u_h`, following [Etgü and Lekili](https://arxiv.org/abs/1703.04515), section 3.2, where `c^0_{12}` and `c^1_{21}` become `z_a` and `z_a^-1` and the other internal generators are dropped. Their Lemma 10 shows that the internal algebra of an n-strand handle is quasi-isomorphic to an A-infinity category K_n, and for n = 2 this is just two mutually inverse arrows, for any Maslov potentials. So `u_h` keeps the degree of `c^0_{12}` (any degree, not only 0), it is a loop when both strands belong to one component and an arrow between two components otherwise, and the free product of the free group on these letters with the free algebra on the chords has the same HH as the full DGA. The tests check that `c^0_{12} -> u`, `c^1_{21} -> (-1)^{|u|} u^-1`, other `c^1 -> 0` commutes with the differential. Chords are then cancelled against unit monomials (`d a = ±p b q + v` with p, q words in the letters) and the weights recomputed. Classes the tower model only sees at very large weights appear early: the T*T^2 plat of Etgü–Lekili's Fig. 9 reduces to one chord with a commutator differential and gives 1, 2, 1 in every loop class at weight 10 to 14, where the tower model finds no trivial-class SH^0 class up to cap 12. `loop_class=(m, n, ...)` computes one class in Z^{handles} (coordinates count handle crossings). Handles with 3 or more strands have no letter model, since K_n is not formal for n >= 3 (Etgü–Lekili, after their Definition 9; [Bäcke](https://arxiv.org/abs/2303.12178), Theorem 1.2, gives its minimal model, with one higher product μ_n). For them `'laurent'` keeps Etgü–Lekili's finite generators `c^0`, `c^1` of that handle (their Theorem 12), so one diagram can mix 2-strand letters and 3+ strand handles, and the cancellation and recomputed weights act on both. 1-strand handles are refused; use `'etgu-lekili'` or `'truncation'` for them.

`conjugacy_class='u0 u1^-1'` (a word in the handle letters of the cancelled DGA, `'1'` for contractible loops) computes one free homotopy class of loops in X, a conjugacy class of π_1(X), which refines `loop_class`: for T*Σ_g with g ≥ 2 each H_1 class holds infinitely many conjugacy classes, so its ranks never settle. Each letter is labelled by a word in the free group on the handles (walking each component, `loop_words`), each component's word is a relator, and surgery/groups.py decides conjugacy in the resulting group when it is free, free abelian, or C'(1/6) small cancellation (Dehn's algorithm; conjugate words are joined by a piece, Lyndon–Schupp Theorem V.5.4), which covers surface groups. A finite permutation quotient of π_1 prunes the word search. On the genus-2 plat of Etgü–Lekili §4.1 the contractible class gives 1 and 2g = 4 in degrees 0 and 1, and the classes of `u0` and `u0 u1` give 1, 1, all stable by cap 6. The degree-2 class of the contractible loops is born at weight 18 to 22, above what the full search reaches (it finds no degree-2 cycle up to weight 17).

When the cancelled DGA has one chord `x` with `d x = ±(A - B)` for words A, B in the handle letters, as for T*T^2 and T*Σ_g, `surgery/one_relator.py` predicts the answer from group theory: when A B^-1 is not a proper power, Lyndon's identity theorem makes the DGA quasi-isomorphic to the group algebra of π_1(X), and a class γ has the group homology of its centraliser over Q. The result's `predicted` field and the `predicted` column of `table()` hold this, for a conjugacy class (or a loop class when π_1 is abelian), with a warning where the computed rank differs, for instance because the class lies above the cap. For T*Σ_2 the contractible class is predicted 1, 4, 1. `contractible_class_cycle(cx)` then finds that degree-2 class directly, as an 8-term cycle of weight 22 built from the cyclic word x B^-1 x A^-1. `marked_chord_sum` is 0 on every boundary and nonzero on it, so its class is nonzero at every cap from 22 on (docs/code_explanation.md, section 11.8).

```
from legendrian_links import PlatDiagram
from legendrian_links.surgery import compute_symplectic_homology

result = compute_symplectic_homology(PlatDiagram(n_strands=2, front_crossings=[]), degrees=range(0, 5), max_weight=8, window=4)
print(result.table())
```
From the command line, add `--sh` to `legendrian-surgery`, and `--handles 2,2` for the strands through each 1-handle: `legendrian-surgery --sh --n-strands 3 --handles 1 --degrees 0-6 --max-weight 8 --window 4`.

Limits: as for the cyclic complex, the number of words grows exponentially with the cap, and with handles each level adds n^2 generators per handle. The trefoil's degree 0 grows quickly with the cap. With handles, the tower model needs large caps: on the T*T^2 plat (Etgü–Lekili's Fig. 9, in `tests/test_surgery_laurent.py`) it finds no contractible-loop SH^0 class below weight 13, while `handle_model='laurent'` gives 1, 2, 1 in every loop class at weight 10 to 14.

# Testing

To run the tests from the root of the project:
```
$ python -m pytest
```
Tests marked `slow` are left out by default. Run them with `python -m pytest -m slow`, or everything with `python -m pytest -m ""`.
`python -m unittest discover -s tests` also works. To check for unused imports and variables, undefined names, unsorted imports, likely bugs, lines over 120 characters, outdated syntax and code that has a simpler form (the pyflakes, isort, bugbear, line length, pyupgrade, comprehension, simplify, return, ruff and performance rules):
```
$ ruff check .
```
`ruff check --fix .` sorts the imports, updates old syntax and makes most of the small simplifications ruff asks for (pyproject.toml lists the rules); long lines have to be wrapped by hand. Every `zip` names `strict=`: `True` when the two sides must have the same length, `False` when one is meant to be shorter.
Every function carries type hints. `mypy` checks them (`pip install -e .[dev]`, then `mypy`), and the GitHub checks run it on every push, so new code has to pass it too.
The fast tests and the ruff check run on GitHub on every push and pull request. The slow tests run on every pull request, every Monday, and from the repository's Actions tab (Run workflow).
Tests should be added for any new features. It is also helpful to use the web application to check examples during development. When bugs are discovered, it is best to add new tests. In the least, new exception handling should be added which spots the issue.

# Technical notes

## Threading and Groebner bases

Groebner basis computations used to search for augmentations can be very heavy and they are skipped if they take too long. The web app runs each computation in the main thread of a separate process, so the timeout works there. In general, Groebner computations will be skipped whenever `pd.rsft_dga.set_augmentations(...)` or `polynomials.zero_set(...)` are called outside of the main thread, or on a system without POSIX signals (such as Windows). The time limit is `polynomials.GROEBNER_TIMEOUT_DEFAULT` (0.1 seconds), and can be changed with the `groebner_timeout` argument. By default a Groebner basis is only tried at the first node of each search (`groebner_mode='root'`; `'every'` tries one at every node, `'never'` at none), and every node runs a cheap linear reduction instead (`polynomials.linear_reduce_polys`). It only affects speed: when a Groebner basis is skipped, the search splits into cases instead, and finds the same augmentations.

## Logging

The package logs at level INFO: the start and end of each main step, and summaries such as the number of disks and augmentations. Set the environment variable `LEGENDRIAN_LINKS_LOG_LEVEL=DEBUG` before starting Python for per-disk, per-search-node and per-augmentation-pair detail, or `WARNING` to silence the progress messages.

## Recursion limits

We use [sympy](https://www.sympy.org/en/index.html) to encode and manipulate polynomials. The functionality for performing variable substitutions in `sympy` relies on a [recursive method](https://github.com/sympy/sympy/blob/master/sympy/polys/densebasic.py#L452) which we've seen exceed python's [default recursion depth limit](https://stackoverflow.com/questions/3323001/what-is-the-maximum-recursion-depth-in-python-and-how-to-increase-it) for polynomials in ~300 variables. The error message looks like
```
  File ".../lib/python3.6/site-packages/sympy/polys/densebasic.py", line 474, in dmp_to_tuple
    return tuple(dmp_to_tuple(c, v) for c in f)
  File ".../lib/python3.6/site-packages/sympy/polys/densebasic.py", line 474, in <genexpr>
    return tuple(dmp_to_tuple(c, v) for c in f)
  File ".../lib/python3.6/site-packages/sympy/polys/densebasic.py", line 474, in dmp_to_tuple
    return tuple(dmp_to_tuple(c, v) for c in f)
  File ".../lib/python3.6/site-packages/sympy/polys/densebasic.py", line 474, in <genexpr>
    return tuple(dmp_to_tuple(c, v) for c in f)
RecursionError: maximum recursion depth exceeded
```
To manually override this, add the following lines to your code:
```
import sys
sys.setrecursionlimit(10000)
```
I cannot guarantee that this is not a bad idea!

# To do list

## Features

- LCH with 1-handles for gradings mod 2 or mod 2r: infinitely many `c^p` fall in each degree, so no degree cutoff works. The finite model of [Etgü and Lekili](https://arxiv.org/abs/1703.04515) (Theorem 12), already used for symplectic homology (`handle_model='etgu-lekili'`), would fix this, but it is a quasi-isomorphism, not a stable tame isomorphism, so raw augmentation counts may differ. Their conventions differ from Ekholm and Ng's: products are read right to left, gradings are negated, and the sign in `d(c^0_{ij})` is `(-1)^{m_r+m_j}`.
- Capping paths is storing too much info. We really only need this for rotation numbers.
- Normalized euler characteristic and normalized augmentation count.
- Compute the full augmentation tree?
- Tools for decompressing augmentations. We want to control the order of augmentations so that we can track them by indices.
- How do we more efficiently store augmentations? Maybe as `SubsNode`s? Currently it appears that compressed augs can expand enormously.
- Is there any way to speed up the computations of poincare polynomials? This should boil down to speeding up `rref` computations.
- Copy more knot tables. Grids are now converted to plats (`grid_diagrams.py`), so grids from any table can be read.
- UI: Ordering of generators is annoyingly out of place. Should also count numbers of augs.
- Make tables nicer using some JS library. Big tables can be condensed. It would also be nice to sort data.
- RSFT: integer coefficients with orientation signs (this requires theoretical work), 1-handles, and Ng's LSFT. These are Phases 6 to 8 of the RSFT coding plan. No published construction defines RSFT for links in #^k(S^1 x S^2): Avdek's planar diagram algebra is for contactizations R x W, and Ekholm and Ng treat 1-handles only for LCH. So `set_rsft` raises `NotImplementedError` on a plat with 1-handles, and the web app shows a note instead of the RSFT DGA.
- RSFT with a partition coarser than the finest: the grading uses the Maslov potentials of the components as they are, and `rsft_method='legacy'` does not take partitions.
- Compute differentials for twisted 2-copies.
  - Known issue: in the tensor algebra (`rsft_algebra='tensor'`) the RSFT DGA of `PlatDiagram(n_strands=4, front_crossings=[1, 1], n_copy=2)` has `d^2 != 0`, on the 4 rotations of `{6,11,10,12}`; so do the 2-copy of the trefoil and `poly_double_trefoil` (`d^2{4,11} = {4,8}{1}{3}{2} + {4,8}{3}{2}{1}`). The leftover terms cancel in the commutative quotient. About 20 orderings of output words have been tried without fixing it. The failures are pinned by tests in `tests/test_rsft.py`.
- In the web interface, users could flip components or mirror on the drawing, and the plat editor could take 1-handles.

## Cleanup, performance, and testing

- dga.py test cases needed for more polynomials.
- Recheck with the fixed cylinder: runs made before December 2026 suggested that m4_1 and m6_1_2, which have linearized homology in negative degree, have no interesting higher augmentations on the cylinder.
- Review relationships between data structures.

## Data sets

- Port more knots from the Legendrian knot atlas or other resources into `links.json`. The two-component links of the link atlas are already in `atlas.py`.
