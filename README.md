# Legendrian links

An interactive application for analyzing Legendrian links: Legendrian contact homology (LCH), the planar diagram algebra (PDA) and their augmentations, from a web application (no coding needed) or from Python.

> **Status:** under active development.

**Contents:** [Overview](#overview) · [Quick start](#quick-start) · [Web interface](#web-interface) · [Python interface](#python-interface) · [Command line](#command-line) · [Conventions](#conventions) · [Surgery contact homology](#surgery-contact-homology) · [Symplectic homology](#symplectic-homology) · [Troubleshooting](#troubleshooting) · [Development](#development) · [To do list](#to-do-list) · [Changes that affect old results](#changes-that-affect-old-results) · [Credits](#credits)

# Overview

The program focuses on enumerating **augmentations** and computing **bilinearized homologies** of LCH algebras and of [planar diagram algebras (PDA)](https://arxiv.org/abs/2205.13031).

It represents Legendrians in $\mathbb{R}^3$ by **plat diagrams**. Plats make [holomorphic disks particularly nice](https://arxiv.org/abs/2104.00505), which helps algorithmic computation, though putting a Legendrian in plat position typically adds many crossings. The web application has minimal dependencies and is built for visual inspection of diagrams.

> **Naming.** The planar diagram algebra comes from rational SFT, so the code, the URL arguments and the web page call it `rsft` or "RSFT". It is Avdek's PDA, not Ng's LSFT.

![How the pieces fit: a grid or a plat becomes a PlatDiagram, which gives the LCH DGA, the planar diagram algebra (RSFT DGA) and the QuiverDGA of the surgery code; their complexes give augmentations, (bi)linearized homology, spectral sequences, and contact and symplectic homology after surgery](docs/figures/pipeline.svg)

## Coefficients

| Computation | Coefficients |
|---|---|
| Augmentations and (bi)linearized homology | $\mathbb{Z}/p$ for a prime $p$ (`coeff_mod`, default 2; in a URL, a prime from 2 to 97) |
| LCH differentials | also $\mathbb{Z}$: `coeff_mod=0` in Python, `lch_signs=True` in the web app |
| Planar diagram algebra | $\mathbb{Z}/2$ |
| Surgery and symplectic homology | $\mathbb{Q}$ |

## Most developed parts

- Performance-optimized enumeration of points in varieties over finite fields (`src/legendrian_links/polynomials.py`).
- Algorithmic computation of spectral sequence Betti numbers (`src/legendrian_links/algebra/`), explained in [this note](https://drive.google.com/file/d/1BmXbRcE-ZUWhSj6n8E_wcMgKTp2UKWvf/view?usp=sharing).

## Further documentation

| Document | What it covers |
|---|---|
| [docs/code_explanation.md](docs/code_explanation.md) | How the code works: the mathematics, the algorithms and the architecture. |
| [docs/trefoil_walkthrough.md](docs/trefoil_walkthrough.md) | The trefoil through the LCH computation, function by function. |
| [docs/atlas_links.md](docs/atlas_links.md) | A report on the two-component links of Chongchitmate and Ng's atlas. |
| [docs/results.md](docs/results.md) | What the code has been checked against (knot atlases, published DGAs, symplectic homology) and how to rerun each check. |

The examples in the code explanation and the trefoil walkthrough run as tests (`tests/test_docs.py`).

# Quick start

## Installation

The code is a Python package, `legendrian_links`, and needs Python 3.12 or later. From the root of the project:

```console
$ python3 -m venv .venv
$ source .venv/bin/activate
$ python -m pip install -e ".[dev]"
```

The `-e` flag installs it in editable mode, so code changes take effect without reinstalling.

## Run the web server

```console
$ flask --app legendrian_links.web.app run
```

or `python -m legendrian_links.web.app`. Open the URL that appears in your browser. Stop the server with Ctrl+C.

## First computation

- **In the browser:** open the [trefoil example](#example-the-trefoil-over-the-integers).
- **In Python:** see [Setting up a `PlatDiagram`](#setting-up-a-platdiagram).

# Web interface

## Using the form

A bare URL (`http://127.0.0.1:5000/`) opens the form and, below it, the default link `m10_132_nv` with its PDA computed.

1. **Choose a link:** type a link's *name* (such as `m3_1`, the right-handed trefoil; not a description) and pick from the menu, or give a plat or grid diagram. The box searches the examples (`data/links.json`), the two-component links of the Legendrian link atlas, and saved results.
2. **Tick what to compute.**
3. **Press Compute.**

The form fills in the [URL arguments](#url-arguments), so a result can be shared or bookmarked by its URL.

`crossings` lists the front crossings from left to right by position, 0 to `n_strands` - 2; position `i` lies between strands `i` and `i + 1`, counted from 0 at the top. On the drawing, the numbers on the left are crossing positions and those along the bottom are the columns that label chords.

![The trefoil n_strands=4, crossings=1,1,1. Left, its front: strands 0 to 3 and crossing positions 0 to 2, with the three crossings at position 1. Right, the resolved diagram the page draws, with columns x = 0 to 6, chords named by column, the base point t0 and the orientation arrows](docs/figures/plat_anatomy.svg)

## What the results page shows

- **Summary** at the top: the classical invariants, the number of chords and each computation's main answers (such as the linearized polynomials), each linking to its section.
- **Clickable disks:** tap a disk's term in the LCH table to shade the disk; tap a chord in the chords table to circle it.
- **Augmentations by number:** tap an augmentation's number, in the table of augmentations or of pairs, to highlight its row and column in the table of pairs. Clear marks clears these too.
- **Saved results:** every finished computation is saved, so the same URL shows it again at once. The search box also finds saved results by name or invariant; a polynomial, such as `q + 2`, finds results with that whole polynomial, in any order of terms. A computation taking more than a few seconds shows a "still computing" page that reloads itself until done.
- **Export:** JSON, CSV or LaTeX (see [Other pages](#other-pages)), and a box with the Python code for the same result, with no time limit.
- **Wide drawings:** two remembered boxes wrap a wide drawing into rows or fit it to the page. When it scrolls sideways, the crossing positions (the numbers on the left) stay in view.
- **1-handles** are drawn as a pair of boxes, one at each end, around their strands (here and in the editor).
- **Dark mode** follows the browser or computer setting. Drawings stay on a white background.

## Other pages

| Page | What it does |
|---|---|
| `/export.json`, `/export.csv`, `/export.tex` | The invariants as JSON, CSV or LaTeX. |
| `/similar` | Saved results that agree with this one on every invariant both have. |
| `/compare` | Two links side by side, with the invariants that differ marked (see below). |
| `/editor` | Draw a plat by tapping the front projection, then compute it. Starts from `n_strands` and `crossings`, or `link`, with `num_strands_per_handle` for 1-handles. |
| `/draw.svg` | The Lagrangian resolution alone, from the diagram arguments (`link`, or `n_strands` and `crossings`, or a grid, with `n_copy` and `mirror`). |

The first two take the results page's URL arguments.

**Comparing links.** Give each side as a link name, a page's URL or its URL arguments, such as `4_1&auto_dgas=lch`. A side that asks for nothing compares LCH and rulings mod 2 with `ruling_rho` 0 and 1 (it adds `auto_dgas=lch&rulings=true`). In a URL, write each side's `&` as `%26`: `/compare?a=m3_1%26auto_dgas%3Dlch&b=4_1%26auto_dgas%3Dlch`. Surgery and symplectic homology ranks are for reference only, since they are truncated.

## Examples

| Name | Diagram | What it is |
|---|---|---|
| `m3_1` | `n_strands=4&crossings=1,1,1` | The right-handed trefoil, tb = 1. |
| Atlas m(3_1), first diagram | `grid_x=5,4,3,2,1&grid_o=2,1,5,4,3`, which gives 4 strands with crossings `1,2,0,2,0,2,1` | The same Legendrian knot type as `m3_1`, as a larger plat. |
| `polyfillable` | `n_strands=6&crossings=3,1,2,2,1,3,3` | A two-component [polyfillable link](https://arxiv.org/abs/1307.7998) (screenshot below). |
| `m10_132_nv` | in `data/links.json` (6 strands) | A Legendrian m(10_132) with non-vanishing contact homology, from [arXiv:1012.5038](https://arxiv.org/pdf/1012.5038.pdf). The page's default link. |
| `m10_132_v` | in `data/links.json` (8 strands) | A Legendrian m(10_132) with vanishing contact homology, from the same paper. |

### Example: the trefoil over the integers

`http://127.0.0.1:5000/?n_strands=4&crossings=1,1,1&lch_signs=True` computes the LCH algebra of the trefoil over the integers (see [Signs](#signs) and [t variables](#t-variables)).

![Web results page for the trefoil with lch_signs=True: the summary, the Lagrangian resolution with the base point t0, the classical invariants, the chords table and the LCH generators with their gradings and integer differentials, which carry powers of t0](./src/legendrian_links/web/static/screenshot_trefoil_signs.png)

### Example: a polyfillable link with the planar diagram algebra

`http://127.0.0.1:5000/?n_strands=6&crossings=3,1,2,2,1,3,3&auto_dgas=rsft` gives the polyfillable link:

![Web results page for the two-component polyfillable link with auto_dgas=rsft: the summary, the drawing with base points t0 and t1, the classical invariants, the linking matrix, the chords, the linearized polynomial 2*q + 2 of each of the 3 augmentations (bilinearized not computed, since the algebra is commutative) and the augmentations](./src/legendrian_links/web/static/screenshot.png)

Adding `spec_poly=True`, as in `http://127.0.0.1:5000/?n_strands=6&crossings=3,1,2,2,1,3,3&auto_dgas=rsft&spec_poly=True`, changes the Poincaré polynomials to spectral sequence polynomials (see [Poincaré polynomials and spectral sequences](#poincaré-polynomials-and-spectral-sequences)):

![The RSFT section of the same page with spec_poly=True: the spectral sequence polynomial 2*p*q*r + 2*p*q + 2*p*r + 2*p of each augmentation](./src/legendrian_links/web/static/spec_poly_screenshot.png)

### Drawing without computing

To draw a plat of any size without computing disks or DGAs, add `lazy_disks=True` and leave out `auto_dgas`: `http://127.0.0.1:5000/?n_strands=6&crossings=3,1,2,2,1,3,3&lazy_disks=True`. (Leaving out `auto_dgas` alone still computes the disks.) The page refuses `lazy_disks` with `auto_dgas`, `lch_signs`, `surgery_ch` or `sh`.

## URL arguments

The complete list. True/false values are explained [below](#argument-values-and-errors).

### The link

| Argument | Value | Meaning |
|---|---|---|
| `link` | A link name from the form's menu, such as `m3_1` or an atlas name | Use this link instead of `n_strands` and `crossings`. With no link, plat or grid, the page shows `m10_132_nv` with its PDA. |
| `n_strands` | Positive integer | Number of strands of the plat. Must be even once the strands through 1-handles are left out. |
| `crossings` | Positions from 0 to `n_strands` - 2, left to right | Crossings of the plat in the front projection, resolved by Lagrangian resolution. |
| `grid_x`, `grid_o` | Comma separated lists | A grid diagram, converted to a plat (see [Grid diagrams](#grid-diagrams)); the page names the grid. Entry i of each list is the row of the X (or O) in column i; columns (from the left) and rows (from the bottom) count from 1, as in the [Legendrian knot atlas](https://sites.math.duke.edu/~ng/atlas/) and gridlink. Example: `http://127.0.0.1:5000/?grid_x=5,4,3,2,1&grid_o=2,1,5,4,3`, the atlas's first m(3_1). |
| `grid` | Components separated by `\|`; each a list of corners `column,row` separated by `;` | A grid diagram by its corners, in order around each component; columns from the left, rows from the top, from 0. Example: the Hopf link `grid=0,0;2,0;2,2;0,2\|1,1;3,1;3,3;1,3`. A JSON list of lists also works. |
| `num_one_handle` | Integer; default 0 (a plat in $\mathbb{R}^3$) | Number of 1-handles, for Legendrians in $\#^k(S^1\times S^2)$. |
| `num_strands_per_handle` | Comma separated positive integers | How many strands pass through each 1-handle; one entry per handle. See [1-handles](#1-handles). |

### Changing the diagram

| Argument | Value | Meaning |
|---|---|---|
| `mirror` | True/false | Reverse the order of the front crossings: the contactomorphism `(x, y, z) -> (-x, -y, z)`. It keeps the knot type, so it is **not** the mirror knot: `m3_1` with `mirror=True` is still right-handed, and `crossings=1,1,1` does not change. |
| `n_copy` | Positive integer, at most 4 | Make the n-copy diagram. |
| `orientation_flips` | Comma separated True/False, one per component | Reverse components. This also shifts the component's Maslov potential by 1 (to stay even on strands oriented left to right, odd on the others), changing the parity of gradings of chords between it and other components. |

### What to compute

| Argument | Value | Meaning |
|---|---|---|
| `auto_dgas` | `lch`, `rsft`, or both (`lch,rsft`, or the argument twice) | Which DGAs to analyze; `rsft` is the PDA. |
| `lch_signs` | True/false | Compute the LCH DGA over the integers and show its differentials (Python's `set_lch(coeff_mod=0)`). No augmentations; `auto_dgas` and `coeff_mod` are ignored, with a note; `rulings`, `surgery_ch` and `sh` still run. |
| `lazy_disks` | True/false | Only draw the diagram, without computing disks or DGAs (see [Drawing without computing](#drawing-without-computing)). |
| `spec_poly` | True/false | With `auto_dgas=rsft`, compute the spectral sequence polynomials of bilinearizations, as in [the article](https://arxiv.org/abs/2205.13031). |
| `lin_only` | True/false | Compute only linearized Poincaré polynomials, not bilinearized ones: n complexes instead of n², much faster with many augmentations. |
| `rulings` | True/false | Add a table of ruling polynomials (see [Ruling polynomials](#ruling-polynomials)). |
| `surgery_ch` | True/false | Add bounds on the contact homology after Legendrian surgery (see [Surgery contact homology](#surgery-contact-homology)). Off by default. |
| `sh` | True/false | Add the symplectic homology of the domain after Legendrian surgery (see [Symplectic homology](#symplectic-homology)). |

### Augmentation options

| Argument | Value | Meaning |
|---|---|---|
| `coeff_mod` | A prime from 2 to 97 | LCH augmentations and linearized homology over $\mathbb{Z}/p$. The `rsft` DGA stays over $\mathbb{Z}/2$; for integers use `lch_signs`. |
| `aug_fill_na` | 0 to p - 1; leave out to keep variables free | Augmentations are found with some variables free (`None`: any value in $\mathbb{Z}/p$). This fills every free variable with the given value. Use it only when there are many augmentations. |
| `ruling_rho` | Comma separated gradings; default `0,1` | The gradings of the rulings for `rulings` (1 means ungraded). |

### Planar diagram algebra options

See [Planar diagram algebra](#planar-diagram-algebra-rsft).

| Argument | Value | Meaning |
|---|---|---|
| `rsft_algebra` | `commutative` (default), `cyclic` or `tensor` | The algebra of the `rsft` DGA. |
| `rsft_h1_coefficients` | True/false | Coefficients in $\mathbb{Z}/2[H_1]$, one `T_j` per component. |
| `rsft_partition` | Blocks separated by `\|`, components within a block by commas, e.g. `0,1\|2` | A partition of the components. Default: every component in its own block. |

### Surgery and symplectic homology options

| Argument | Value | Meaning |
|---|---|---|
| `surgery_max_weight` | Default 8, at most 10 | The action weight cap for `surgery_ch`. For larger caps use the `legendrian-surgery` command. |
| `surgery_degrees` | A range or a comma separated list; default `0-4` | The degrees for `surgery_ch`, e.g. `0-4` or `1,3`. |
| `sh_max_weight` | Default 8, at most 10 | The weight cap for `sh`. |
| `sh_degrees` | A range or a comma separated list; default `0-4` | The degrees for `sh`. |
| `sh_handle_model` | `truncation` (default), `etgu-lekili` or `laurent` | The model of the 1-handles for `sh`. |
| `sh_loop_class`, `sh_conjugacy_class` | Loop class: integers, one per 1-handle, e.g. `1,0`. Conjugacy class: a word in the handle letters, e.g. `u0` | With `sh_handle_model=laurent`, compute only one loop class or one conjugacy class. |
| `simplify` | True/false | Cancel pairs of generators before computing `surgery_ch` and `sh`. Faster, same answer. |

The web app uses `window=2` for both `surgery_ch` and `sh`.

### Argument values and errors

- True/false arguments are true when they read `True`, `1`, `yes` or `on`, and false when they read `False`, `0`, `no` or `off` (in any case). Anything else is refused.
- A bad argument (a crossing out of range, a number where a list is expected, an `orientation_flips` list of the wrong length) returns the form with the reason (HTTP 400).
- An unknown argument gets a note and is otherwise ignored.

## Limits, performance and configuration

### What to expect

- The web interface works best for links with few crossings (say, < 30), and even then bilinearized Poincaré polynomials may take a while.
- Many augmentations mean a long wait; the terminal logs show them and what is being computed.
- For larger computations use Python or `legendrian-surgery`, which have no limits.

### Server limits

To keep the server responsive, each computation is limited; one stopped by time or memory gets HTTP 503.

| Limit | Default | Environment variable |
|---|---|---|
| Plat size (after `n_copy`) | 40 strands, 500 crossings | fixed |
| Grid size | n ≤ 20 for an n × n grid (arc index n); coordinates 0 to 19 for `grid` | fixed |
| `n_copy` | 4 (`PlatDiagram` itself has no limit) | fixed |
| Time per computation | 120 seconds | `LEGENDRIAN_WEB_TIMEOUT` (seconds; 0 for none, which also computes in the server's own process with no memory limit) |
| Memory per computation | 1024 MB | `LEGENDRIAN_WEB_MEMORY_MB` (0 for none). Linux enforces it; macOS may not, and Windows has none. |
| Computations at once | 2 (others wait their turn) | `LEGENDRIAN_WEB_JOBS` |
| Wait before showing "still computing" | 4 seconds | `LEGENDRIAN_WEB_WAIT` |

Each computation runs in a separate process, so the [Groebner timeout](#threading-and-groebner-bases) works in the web app too.

### Saved results

| Setting | Default | Environment variable |
|---|---|---|
| Where results are saved | `results.sqlite3` in the user's cache folder (`~/.cache/legendrian_links/results.sqlite3`) | `LEGENDRIAN_WEB_STORE`: a file path; a folder, in which `results.sqlite3` is made; or `off` (also `none`, `false`, `0`) to save nothing |
| Size at which the least recently used results are removed | 500 MB | `LEGENDRIAN_WEB_STORE_MB` |

- Results saved by an older version of the code are not reused.
- Only finished results are saved; a computation stopped by a limit restarts when its page is reopened.

### Deployment notes

- Background computations belong to one server process. With several worker processes (as with gunicorn), each runs its own, sharing the saved results.
- A script using the app object `APP` (for example its test client) must start under `if __name__ == '__main__':`, as for any `multiprocessing` program.

# Python interface

Augmentations of DGAs with many generators can take hours or exceed memory, and even gradings can be slow. Python has no time limit and lets you control each step. Most URL arguments are `PlatDiagram` arguments, and [docs/code_explanation.md](docs/code_explanation.md) explains the options with examples.

| URL argument | Python |
|---|---|
| `crossings` | `PlatDiagram(front_crossings=...)` |
| `grid_x`, `grid_o` / `grid` | `PlatDiagram.from_grid(X=..., O=...)` / `PlatDiagram.from_grid(grid=...)` |
| `coeff_mod` | `pd.set_lch(coeff_mod=p)` |
| `lch_signs` | `pd.set_lch(coeff_mod=0)` (0 means the integers) |
| `rulings`, `ruling_rho` | `pd.ruling_polynomial(rho=...)` |
| `surgery_ch` | `compute_surgery_ch(...)` |
| `sh` | `compute_symplectic_homology(...)` |
| `auto_dgas` | `PlatDiagram(lazy_lch=False)` for `lch`, `lazy_rsft=False` for `rsft` |
| All the others (`n_strands`, `n_copy`, `mirror`, `orientation_flips`, `num_one_handle`, `num_strands_per_handle`, `lazy_disks`, `aug_fill_na`, `spec_poly`, `lin_only`, `rsft_algebra`, `rsft_h1_coefficients`, `rsft_partition`) | The `PlatDiagram` argument of the same name |

The `lazy...` options skip potentially heavy steps:

| Option | Of | Skips |
|---|---|---|
| `lazy_disks` | `PlatDiagram` | the holomorphic disks |
| `lazy_lch` | `PlatDiagram` | the LCH DGA |
| `lazy_rsft` | `PlatDiagram` | the PDA |
| `lazy_augs` | `set_lch`, `set_rsft` | augmentations |
| `lazy_bilin` | `set_lch`, `set_rsft` | (bi)linearized homology |

## Setting up a `PlatDiagram`

This sets up the 2-copy of the (2, 5) torus knot and computes its augmentations and bilinearized homology step by step:

```pycon
$ python
>>> import legendrian_links as ll
>>> front = [1 for _ in range(5)]
>>> pd = ll.PlatDiagram(n_strands=4, front_crossings=front, n_copy=2, lazy_disks=False, lazy_lch=True, lazy_rsft=True)
>>> pd.set_lch(lazy_augs=True, lazy_bilin=True)
>>> pd.lch_dga.set_augmentations()
>>> pd.lch_dga.set_all_bilin()
```

`set_augmentations` has options for hard cases, `batch_size` and `filtered` (section 6.3 of [docs/code_explanation.md](docs/code_explanation.md)). The same in one step:

```pycon
$ python
>>> import legendrian_links as ll
>>> front = [1 for _ in range(5)]
>>> pd = ll.PlatDiagram(n_strands=4, front_crossings=front, n_copy=2, lazy_disks=False, lazy_lch=False, lazy_rsft=True)
```

**With 1-handles,** pass `num_one_handle` and `num_strands_per_handle` (see [1-handles](#1-handles)):

```pycon
>>> pd = ll.PlatDiagram(n_strands=4, front_crossings=[1, 1, 1], num_one_handle=1, num_strands_per_handle=[2], lazy_disks=False, lazy_lch=True, lazy_rsft=True)
>>> pd.set_lch(coeff_mod=0, lazy_augs=True, lazy_bilin=True)
>>> pd.lch_dga.differentials
```

## Checking a DGA

- `dga.check_d_squared()` lists the generators `g` with `d(d(g)) != 0`, so an empty list means `d^2 = 0`.
- `dga.apply_differential(expr)` applies `d` to any polynomial by the Leibniz rule.
- `dga.degree(term)` gives the degree of a monomial, counting `|t_j|` for LCH.

```pycon
>>> pd = ll.PlatDiagram(n_strands=4, front_crossings=[1, 1, 1], lazy_disks=False)
>>> pd.set_lch(coeff_mod=0, lazy_augs=True, lazy_bilin=True)
>>> pd.lch_dga.check_d_squared()
[]
```

## Saving and loading DGAs

To keep a DGA's results, pickle it (with `pd` as above):

```pycon
>>> lch = pd.lch_dga
>>> lch.pickle('my_favorite_dga.pk')
```

and reload it, with its computed data, in a new session:

```pycon
$ python
>>> import legendrian_links as ll
>>> lch = ll.DGA.from_pickle('my_favorite_dga.pk')
>>> lch.augmentations
# the list of augmentations computed before pickling
```

A pickle stores only the DGA's data, so it survives code updates. `scripts/pickled_run.py` computes augmentations in steps, pickling after each, so long runs can be resumed.

## Many augmentations: compressed representations

When there are too many augmentations for memory (e.g. `2**100`), they can still be computed as "compressed representations": each stands for p^k augmentations, where k is its number of free variables (the values `None`). The (2, 5) torus knot itself (`n_copy=1`) has few, so decompressing is fine:

```pycon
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

Bilinearized homology and the rest then work as usual. With very many, `fill_na` selects a subset by filling every free variable with one value:

```pycon
>>> pd.lch_dga.decompress_augmentations(fill_na=0)
```

## Counting linearized homology without expanding augmentations

`DGA.linearized_poincare_counts()` counts linearized homology over $\mathbb{Z}/2$ without expanding augmentations. It returns `{Poincare polynomial: number of augmentations}`, with the polynomials of `bilin_poincare_poly(aug, aug)` and counts adding up to `n_augs`. It handles 64 augmentations per machine word and skips free generators absent from the linearized differential, so billions take seconds to minutes (`algebra/bitsliced.py`). The ungraded lists of the Petkova–Schwartz atlas grids were computed this way.

## Ruling polynomials

`ruling_polynomial(rho)` gives the rho-graded ruling polynomial as `{power of z: number of rulings}`, with exponent #switches - #right cusps + #components (Chekanov–Pushkar and Ng's atlas, for knots):

```pycon
>>> ll.PlatDiagram(n_strands=4, front_crossings=[1, 1, 1]).ruling_polynomial(rho=0)
{0: 2, 2: 1}
```

- It is `None` when rho does not divide 2 rot of every component.
- It takes milliseconds: a quick test for whether rho-graded augmentations exist, and for plats in $\mathbb{R}^3$ how many over each $\mathbb{F}_q$ (Henry–Rutherford).
- It works with or without 1-handles (`src/legendrian_links/rulings.py`); with 1-handles the rulings are Leverson's (Pacific J. Math. 288 (2017), arXiv:1510.06071, Definitions 2.11 and 2.14; docs/code_explanation.md, section 6.4).
- For links it depends on the Maslov potential of each component; `maslov_shifts` shifts them (see `rulings.py`).

## Homotopy of augmentations

In `algebra/homotopy.py` (docs/code_explanation.md, section 6.5):

- `DGA.are_homotopy_equivalent(aug_1, aug_2)` solves a linear system over $\mathbb{Z}/p$ (`homotopy.homotopy` returns the homotopy).
- `DGA.set_homotopy_classes()` groups the augmentations into homotopy classes.
- The augmentation category itself ($\mathrm{Hom}_+$ with $m_1$ and $m_2$, after Ng–Rutherford–Shende–Sivek–Zaslow, Proposition 4.26) is in `algebra/aug_category.py` (docs/code_explanation.md, section 6.6); `aug_category.automorphism_count` gives $|\mathrm{Aut}\,\varepsilon|$.
- `rulings.nrss_check(pd)` checks Ng–Rutherford–Shende–Sivek's formula for the homotopy cardinality of the augmentation category of a knot:

```pycon
>>> import legendrian_links as ll
>>> from legendrian_links import rulings
>>> pd = ll.PlatDiagram(n_strands=4, front_crossings=[1, 1, 1], lazy_lch=True)
>>> pd.set_lch(coeff_mod=3)
>>> pd.lch_dga.n_augs, rulings.nrss_check(pd).cardinality.value
(10, 5)
```

## Baues–Lemaire cylinder

The cylinder needs a DGA over $\mathbb{Z}/2$, such as the one in [Many augmentations](#many-augmentations-compressed-representations):

```pycon
>>> cyl = pd.lch_dga.get_cylinder()
```

- Each generator `x` gets copies `xL` and `xR` in the same degree and `xH` one degree higher, with `d(xH) = xR - xL + ...` (see the docstring of `DGA.get_cylinder`).
- No Koszul signs are inserted, so `d^2 = 0` holds only mod 2, and `get_cylinder` raises `NotImplementedError` when `coeff_mod` is not 2.
- Cylinder results from before December 2026 should be redone (see [Changes that affect old results](#changes-that-affect-old-results)).

## Grid diagrams

`PlatDiagram.from_grid` converts a grid diagram to a plat (`src/legendrian_links/grid_diagrams.py`). There are two ways to give the grid:

| Form | Python | Web | Columns | Rows | Numbered from |
|---|---|---|---|---|---|
| X and O lists: entry i is the row of the X or O in column i (as in the Legendrian knot atlas) | `X=`, `O=` | `grid_x`, `grid_o` | from the left | from the bottom | 1 |
| Corners: a list of components, each a list of corners `(column, row)` in order | `grid=` | `grid` | from the left | from the top | 0 |

```pycon
>>> pd = ll.PlatDiagram.from_grid(X=[5, 4, 3, 2, 1], O=[2, 1, 5, 4, 3])   # m(3_1) #1 of the atlas
>>> pd.n_strands, pd.front_crossings
(4, [1, 2, 0, 2, 0, 2, 1])
>>> pd = ll.PlatDiagram.from_grid(grid=[[(0, 0), (2, 0), (2, 2), (0, 2)], [(1, 1), (3, 1), (3, 3), (1, 3)]])   # Hopf link
```

- Other keyword arguments (`lazy_lch`, `mirror`, ...) are passed on to `PlatDiagram`, and the grid is kept as `pd.grid_diagram`.
- `GridDiagram.from_xo` and `GridDiagram.to_xo` convert between the two forms.

**How the conversion works.** Rotating the grid 45 degrees counterclockwise gives a front: northwest corners become left cusps, southeast corners right cusps, and the vertical segment is in front at each crossing. Legendrian Reidemeister II moves then push the cusps to the far left and right, each adding two crossings, so the plat is usually larger than a hand-drawn one. The conversion checks the plat's tb and linking numbers against the grid's.

**Petkova–Schwartz atlas.** Grids from the Petkova–Schwartz atlas of arc index 10 (github.com/ipetkova/LegendrianAtlas, `layer1.csv`) use the other convention: northeast and southwest corners become cusps, with columns and rows numbered from 0 and rows from the bottom. Read them with the columns reversed, `PlatDiagram.from_grid(X=X[::-1], O=O[::-1], one_based=False)`, which gives the same Legendrian: the grid (`pd.grid_diagram`) has the tb and signed r listed in the atlas, and the plat the same tb and |r|, since it orients each component its own way; see `tests/test_petkova_atlas.py`.

## Poincaré polynomials and spectral sequences

`ChainComplex` and `SpectralSequence` have `poincare_poly()` methods, which `DGA` uses for (bi)linearized homologies. (For a plain chain complex, `DGA.set_all_bilin` uses `DGA.bilin_poincare_poly`, which finds the same ranks by sparse integer elimination instead of sympy matrices.)

**Chain complexes:**

$$P(q) = \sum_k \dim(H_k)\, q^k.$$

**Spectral sequences:**

$$P^{spec}(r, p, q) = \sum \dim\left(E^{page}_{filt, deg}\right) r^{page - 1} p^{filt} q^{deg}$$

where `page >= 1` is the page number, `filt` the filtration level (so here $p$ marks the filtration, not the prime of `coeff_mod`) of a generator (`filtration_levels` below) and `deg` the homological degree. Page 1 is the homology of the part of the differential that preserves the filtration, and the differential on page `page` lowers the filtration by `page`:

$$E^{page}_{filt, deg} \longrightarrow E^{page}_{filt - page, deg-1}.$$

This differs from the Leray–Serre convention. Pages are computed up to the length of the filtration, so the coefficient of the last power of `r` is the homology of the whole complex.

### Example: the Morse homology of a heart-shaped sphere

`SpectralSequence` takes filtered, $\mathbb{Z}$-graded chain complexes (`grading_mod = 0`), here the Morse complex of a heart-shaped sphere. Dots are critical points, thin lines Morse trajectories, thick lines the sphere's outline and horizontal lines filtration levels.

<img src="./src/legendrian_links/web/static/heart_sphere.png" width="50%" alt="A heart-shaped sphere with four critical points: w (p=4, gr=2), x (p=3, gr=2), y (p=2, gr=1) and z (p=1, gr=0), joined by Morse trajectories">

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

The result can be verified by hand, page by page:

![The pages of the heart-shaped sphere's spectral sequence: on page 1 the differential from x to y kills both, and the class w + x (filtration 4, degree 2) survives to the end](docs/figures/heart_spectral_sequence.svg)

```python
p, q, r = sympy.symbols('p q r')
assert sympy.expand(p_poly - (p + (q * p**2) + (p**3 + p**4)*q**2 + (r + r**2 + r**3)*(p + (p**4)*(q**2)))) == 0
```

`specseq.representatives()` gives chains whose classes form a basis of each page: at `(k, filt, deg)`, a list of chains `{generator: coefficient}`, one per unit of the coefficient of `r**k * p**filt * q**deg`. Here `(3, 4, 2)` gives `[{w: 1, x: 1}]`, the class of the sphere, and `(0, 2, 1)` gives `[{y: 1}]`, which `x` kills on the next page. `DGA.bilin_spectral_representatives(aug_1, aug_2)` does the same for a bilinearized complex.

# Command line

The package installs two commands (`src/legendrian_links/cli.py`); `--help` lists their options. If they are missing, reinstall with `pip install -e ".[dev]"`.

- `legendrian-surgery`: contact homology after Legendrian surgery, and symplectic homology with `--sh` (see [Surgery contact homology](#surgery-contact-homology) and [Symplectic homology](#symplectic-homology)).
- `legendrian-atlas-scan`: for the two-component links of Chongchitmate and Ng's atlas, prints the number of graded augmentations over $\mathbb{Z}/2$ and the linearized polynomials for a range of shifts of the second component's Maslov potential (relative gradings). [docs/atlas_links.md](docs/atlas_links.md) reports on the results.

`scripts/` holds `pickled_run.py` (see [Saving and loading DGAs](#saving-and-loading-dgas)) and the two commands above under their old names.

# Conventions

## Indices and coordinates

- **Indices** of components, strands, handles and `t_j` start at 0, in the code and on the web page (except the handle numbers in the drawing's boxes, which start at 1); the cited papers count from 1.
- **x** is the column: 0, 1, 2, ... from the left, as numbered along the bottom of the drawing. Chords are labeled by column. `x = 0` is the left edge; `x = 1` is the right end of the first column's segment.
- **y** is a strand's position at the left edge: 0 at the top, increasing downwards, so `i < j` means strand `i` is above strand `j`.

## Signs

Crossing signs follow Figure 4 of [Etnyre and Ng's survey](https://arxiv.org/abs/1811.10966).

## t variables

The LCH DGA is defined over `Z[t_0^(+-1), ..., t_(s-1)^(+-1)]`, with one variable `t_j` for each component `j`. The `t_j` commute with everything, as in [Ekholm and Ng](https://arxiv.org/abs/1307.8436) (section 2.4.A).

- **Base points.** Each component has one, at the right end (`x = 1`) of its topmost segment at the left edge; never at a crossing or in a 1-handle. The web page draws it as a dot labeled `t_j`, with an orientation arrow on its segment; the knots table lists each `|t_j|`.
- **Powers of t.** A disk gets `t_j^n`, where `n` counts its counterclockwise boundary's passes through the base point of component `j`: `+1` along the orientation, `-1` against. This is Etnyre and Ng's convention (survey, section 3.1); for their standard unknot we get their `d(a) = 1 + t^-1` exactly.
- **Grading.** `|t_j| = -2 rot` (`PlatDiagram.t_gradings`): how far the Maslov potential is off after one trip around the component, so it is defined with 1-handles too (see [Rotation numbers with 1-handles](#rotation-numbers-with-1-handles)). The Maslov potential jumps by that amount at the base point, making the differential homogeneous over $\mathbb{Z}$ even when `rot != 0`.
- **Moving the base point** replaces some generators `a` with `t^(+-1) a`.

### Values of t used for augmentations

Augmentations, bilinearized homology and cylinders are computed at `t_j = -1` (older results used `t_j = 1`; see [Changes that affect old results](#changes-that-affect-old-results)). The `DGA` argument `coefficient_subs` sets these values.

- **Knots:** this misses nothing, since a $\mathbb{Z}$-graded augmentation of a knot to a field sends `t` to `-1` ([Leverson](https://arxiv.org/abs/1403.4982), Theorem 1.1). At `t = 1` most knots have no augmentations mod an odd prime: the trefoil has none to $\mathbb{Z}/3$, against 10 at `t = -1`.
- **Links:** an augmentation may send each `t_j` to any nonzero value ([Henry and Rutherford](https://arxiv.org/abs/1308.4662), Definition 3.1), but by default only `t_j = -1` for all `j` is used.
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

Leverson's paper on links (*Augmentations and rulings of Legendrian links in $\#^k(S^1\times S^2)$*, Pacific J. Math. 288 (2017), Theorem 1.1) shows that an even graded augmentation of a link with base points `t_1, ..., t_s` only has to send `t_1 ... t_s` to `(-1)^s`. The counts fit this: every choice of `t` with augmentations has `t_0 t_1 = 1`.

## 1-handles

Legendrians in $\#^k(S^1\times S^2)$ are drawn in Gompf standard form with `k = num_one_handle` 1-handles: some strands leave through the right side of a handle and return through its left side instead of closing with cusps.

### Drawing conventions

- The 1-handle strands occupy the top `sum(num_strands_per_handle)` positions in consecutive blocks: handle 0 the first `num_strands_per_handle[0]`, handle 1 the next, and so on.
- The other `n_strands - sum(num_strands_per_handle)` strands close with cusps, so this number must be even. (`n_strands` counts all strands, and `crossings` may involve 1-handle strands.)
- Strands are matched in reverse order across each handle: the top strand at its right returns as the bottom strand at its left. The Lagrangian resolution inserts a half twist for each handle with more than one strand.
- Each handle is drawn as a pair of boxes, on the left and right edges, around its strands, with its number inside, counted from 1 (handle 0 of the generators `C0_i_j_0` is box 1).

Example: `http://127.0.0.1:5000/?n_strands=4&crossings=1,1,1&num_one_handle=1&num_strands_per_handle=2&lch_signs=True` puts the top two strands through one 1-handle and closes the bottom two with cusps.

![The drawing for this example: the boxes of handle 1 at the left and right edges around strands 0 and 1, the base points t0 and t1 of the two components, the crossing at column 4 from the half twist, and the bottom two strands closed by cusps; tb and rot are shown as undefined](./src/legendrian_links/web/static/screenshot_one_handle.png)

### What is and is not computed

- Augmentations and (bi)linearized homology are computed (see [Augmentations with 1-handles](#augmentations-with-1-handles)).
- The PDA is not: `set_rsft` raises `NotImplementedError`, and the web page shows a note instead.
- Augmentations graded mod 2 or mod 2r instead of over $\mathbb{Z}$ would need the model of Etgü and Lekili, and are not done.

### Rotation numbers with 1-handles

- **Classical tb, rot and linking matrix**, counted from crossings and cusps as in $\mathbb{R}^3$, are shown as undefined: they are only well defined for null-homologous components, and counting gives wrong values in general.
- **Gompf's rotation number** is defined: `PlatDiagram.rotation_number_with_handles` computes it from cusp counts. Symplectic homology needs it to be 0 on every component.
- **`|t_j| = -2 rot`** comes from the Maslov potential's monodromy, also defined with handles.

### Handle generators `C0_i_j_l`

The LCH DGA includes generators `C0_i_j_l`, the `c^0_{ij;l}` of [Ekholm and Ng](https://arxiv.org/abs/1307.8436), one for each 1-handle `l` and each pair of its strands `i < j` (strand positions `y`, as in [Indices and coordinates](#indices-and-coordinates)).

- A disk cannot pass through a 1-handle, but can end in one between strands `i` and `j`, contributing `C0_i_j_l` to its word.
- They do not commute: `C0_i_j_l` sits where the disk meets the handle, in counterclockwise order with the other corners, possibly mid-word.
- Grading: `|C0_i_j_l| = m(i) - m(j) - 1`, where `m` is the Maslov potential.

**Maslov potential normalization.** Each component's Maslov potential is even on strands oriented left to right and odd on the others. Crossing signs come from orientations and Leibniz signs from gradings, so `d^2 = 0` over the integers needs this; on 1-handle strands it is also Ekholm and Ng's parity.

### Internal generators `Cp_i_j_l` and truncation

Each 1-handle also has internal generators `Cp_i_j_l` (the `c^p_{ij;l}`) for `p >= 1` and all strands `i, j`, with grading `|Cp_i_j_l| = 2p - 1 + m(i) - m(j)`. They never appear in differentials of crossings.

With `s_i = (-1)^{m(i)}` and `C0_i_j_l = 0` for `i >= j`, the internal differentials are as follows; the handle index `l` is dropped, since they hold for each handle separately.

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

Over the integers, a disk's sign is the product of the orientation signs of its corners. Crossing corners use the [convention above](#signs). A `C0_i_j_l` corner has sign `+1` at the left end of the diagram (x=0) and `(-1)^(m(i) - m(j))` at the right end, following Ekholm and Ng (section 2.4.C).

`d^2 = 0` cannot check these signs (at one end they have the form `s_i s_j`), yet they change the DGA, for example counts of augmentations to $\mathbb{Z}/3$. The tests compare them with a hand-worked case and with the half-twist differentials of Ekholm and Ng's Proposition 3.6.

### Augmentations with 1-handles

- Augmentations only see generators of degree 0 and differentials of degree 1, so with `handle_max_degree >= 1` (the default) the search is exact and finds the same augmentations for any larger cutoff.
- `set_lch` refuses `handle_max_degree = 0` unless `lazy_augs` is set.
- The Poincaré polynomials stop at degree `handle_max_degree - 1`, the last degree whose homology the truncation leaves right.
- `tests/test_handle_augmentations.py` checks them against a brute-force search mod 2 and mod 3 and against Reidemeister I moves on the plat strands.

## Planar diagram algebra (`rsft`)

**Generators** are words of chords written `{x_1,...,x_n}`, where `x_i` is the column (`x` coordinate) of a chord. Coefficients are in $\mathbb{Z}/2$.

**Differential.** It counts disks inscribed in the planar diagram `PD(w)` of each word (`pda.py`; `rsft_method='legacy'` keeps the original computation for comparison).

**Partitions.** The default partition fully separates the link. `rsft_partition` (a `PlatDiagram` argument, or `set_rsft(partition=...)`) groups components into blocks, such as `[[0, 1], [2]]`. Words then visit each block at most once, and the arcs of the planar diagrams are labeled by blocks. With one block for the whole link the algebra is the LCH DGA mod 2, which the tests check.

**Options of `PlatDiagram`:**

- `rsft_algebra`: `'commutative'` (the default), `'cyclic'` or `'tensor'`.
  - Whether `d^2 = 0` holds in the tensor algebra is open: it fails for `poly_double_trefoil` and the 2-copies of the Hopf link and the trefoil (see the [known issue](#features)) and holds in the commutative and cyclic quotients on every link we have tried.
  - Bilinearized homology with two different augmentations depends on the order of factors, so the commutative and cyclic algebras compute only linearized homology.
- `rsft_h1_coefficients`: coefficients in $\mathbb{Z}/2[H_1]$, one variable `T_j` per component counting passes through the same base points as the `t_j` of LCH. Augmentations set `T_j = 1`.

**Grading.** A word has grading $\sum_i \left(\mu(\text{top } x_i) - \mu(\text{bottom } x_i)\right) + \mathrm{len}(w) - 1$, with $\mu$ the Maslov potential. It is in $\mathbb{Z}$ when every rotation number is 0, in $\mathbb{Z}/(2\gcd(\mathrm{rot}))$ otherwise, and in $\mathbb{Z}$ with $|T_j| = -2\,\mathrm{rot}_j$ when `rsft_h1_coefficients=True`.

# Surgery contact homology

`legendrian_links.surgery` bounds the contact homology CH(X) of contact (−1)-surgery (Legendrian surgery) on a link in the standard contact $S^3$.

**Setting.** Surgery gives a contact 3-manifold Y, filled by the Weinstein 4-manifold X made by attaching 2-handles to $B^4$ along the link. Following [Bourgeois, Ekholm and Eliashberg](https://arxiv.org/abs/0911.0026), CH(X) is the contact homology of Y linearized with the augmentation X induces, so it depends on the filling; likewise CH($B^4$) is that of the standard $S^3$ linearized with the augmentation of its filling $B^4$. By their Theorem 5.2, CH(X) is the homology of CH($B^4$) plus the cyclic complex LH^cyc of the link's LCH DGA, with a connecting map δ between them.

**What is computed.**

- `h_k` is the dimension over $\mathbb{Q}$ of the degree `k` homology of LH^cyc, from cyclic words of chords up to an action weight cap `W`. Words of weight at most `W` span a subcomplex F_W, and `h_k` is the rank of H_k(F_W) -> H_k(F_{W+window}), which drops classes that survive only because the words killing them are above the cap.
- `c_k` is the dimension of CH_k($B^4$): 1 in each odd degree `k >= 3`, else 0. These are Bourgeois, Ekholm and Eliashberg's degrees, the Conley–Zehnder index of a Reeb orbit (their section 2.1 and footnote 2). The orbits of $S^3$ have CZ = 3, 5, 7, ..., which the more common grading CZ + n - 3 puts in degrees 2, 4, 6, ....
- δ maps CH_{k+1}($B^4$) to H_k(LH^cyc), counts holomorphic disks with one interior positive puncture at an orbit of $S^3$, and is not computed, so the result gives

  $$h_k + c_k - \min(c_{k+1}, h_k) - \min(c_k, h_{k-1}) \le \dim CH_k(X) \le h_k + c_k,$$

  which is exact whenever δ is forced to vanish.

**Conventions.**

- The DGA is the integer LCH DGA at `t_j = -1`, with the package's usual gradings.
- Every component must have rot = 0.
- Diagrams with 1-handles are refused (contact homology with 1-handles would need CH($\#^k(S^1\times S^2)$)); [symplectic homology](#symplectic-homology) takes them.
- A degree is **stable** when `h_k` equals the rank one window lower, of H_k(F_{W-window}) -> H_k(F_W): evidence that the rank has settled, not a proof.
- Ranks are computed modulo two large primes and checked exactly over $\mathbb{Q}$ for matrices with at most 2,000 columns; the output names the degrees not checked exactly.

## Running it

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

## Limits

- The number of cyclic words grows exponentially with the cap, so caps above about 12 take minutes even for the trefoil.
- For knots like the trefoil, `h_0` grows without bound with the cap and low degrees stay unstable at any reachable cap; read them as truncated.
- Read only stable degrees as estimates of the true ranks, and even those are not proofs.

## Cancelling generators

`legendrian_links.surgery.cancel(dga)` shrinks a `QuiverDGA` without changing its homology.

- **Rule.** When a generator `a` has `d a = ±b + v`, with `v` containing neither `a` nor `b` and `d b` not containing `a`, the pair is removed: `a` is set to 0 and `b` replaced by `∓v` everywhere (Chekanov's destabilization). The result is quasi-isomorphic, so the homology of LH^cyc is unchanged.
- **Order.** Heaviest pairs first, then by name, so the output is deterministic.
- **Weights.** Substituting can make words heavier, so weights are carried over from the original DGA and raised where needed; `weights_kept` says whether they changed.
- **Warning.** Do not use the cancelled DGA for augmentations or bilinearized homology.

Related tools:

- `compute_surgery_ch(..., simplify=True)` cancels before building the cyclic complex and lists the pairs in `cancelled`. Ranks at a finite cap can differ from unsimplified ones until both settle.
- `acyclicity_certificate(dga, max_weight)` looks, for each component `i`, for `x` with `d x = e_i` among degree 1 loops of weight at most `max_weight`, exactly over $\mathbb{Q}$; `e_i` is the empty loop (idempotent) at component `i`.
  - A certificate proves that every homology class of the DGA at that component is zero, as for a stabilized knot; finding none proves nothing.
  - With a certificate at every component the DGA is acyclic, so its Hochschild homology (symplectic homology, below) vanishes. LH^cyc need not, since it leaves out the empty word (the twice stabilized unknot still has h_1 = h_3 = 1).
  - `check_certificate` recomputes `d x`.
- `growth_profile(dga, caps, degrees)` returns r(W), the sum over the given degrees of the rank of H_k(F_W) -> H_k(F_{2W}) for LH^cyc, and `fit_growth` fits log r against log W (polynomial degree) and against W (exponential rate). Weights and true actions are within constant factors of each other on every word, so for the rank into the full homology (McLean's growth rate) the type of growth does not depend on the weights; for the window W -> 2W used here that is an expectation, not a proof, and these are estimates from a few caps. For the tb = -1 unknot r(W) = W / 2, degree 1.

# Symplectic homology

`compute_symplectic_homology(source, degrees, max_weight, window)` computes SH(X), for X the 4-manifold made by attaching 2-handles to $B^4$ along the link. Bourgeois, Ekholm and Eliashberg's Corollary 5.7 gives SH(X) = LH^Ho, the Hochschild homology HH(A) of the link's DGA A over R = $\mathbb{Q}^{\text{components}}$. Since SH($B^4$) = 0 there is no unknown connecting map: unlike `compute_surgery_ch`, the ranks are the answer, up to truncation by action weight.

- **The complex** (`HochschildComplex`, `surgery/hochschild.py`) is the small model from the bimodule resolution: the empty loops `e_i` in degree 0 (written `t_i` in `hochschild.py`'s docstring), and for each word closing into a loop, read from its first letter, a checked copy in degree |w| and a hatted copy (first letter marked) in degree |w| + 1. The module docstring gives the differential and signs. `check_d_squared` tests d^2 = 0, and the tests compare the reduced complex with the normalized bar complex, degree by degree.
- **Degrees.** LH^Ho_j is SH^{2-j}(X) in the cohomological convention of Seidel and Etgü–Lekili, and H_j(LQ; $\mathbb{Q}$) when X = T\*Q. The unit of SH is in degree j = 2, and the `e_i` match H^2(X). The result's `sh_degree` gives 2 - j; `h`, `h_stable` and `window` mean the same as for `compute_surgery_ch`.
- **Simplifying.** `simplify=True` cancels pairs of generators first; HH does not change under quasi-isomorphism.
- **Checks.**
  - The tb = -1 unknot gives rank 1 in every degree j >= 0, which is H_*(LS^2; $\mathbb{Q}$) for X = T\*S^2.
  - A stabilized unknot gives 0.
  - The Hopf link (the A_2 Milnor fiber) gives 2, 2, 2 in degrees 0, 1, 2 at caps 6 to 10, and 2 in every degree from 0 to 6, stable, at cap 30, matching [Etgü and Lekili](https://arxiv.org/abs/1502.07922), Corollary 42 (rank 2 in every degree j >= 0).

## Running it

```python
from legendrian_links import PlatDiagram
from legendrian_links.surgery import compute_symplectic_homology

result = compute_symplectic_homology(PlatDiagram(n_strands=2, front_crossings=[]), degrees=range(0, 5), max_weight=8, window=4)
print(result.table())
```

From the command line, add `--sh` to `legendrian-surgery`, and `--handles 2,2` for the strands through each 1-handle. For example, `legendrian-surgery --sh --n-strands 3 --handles 1 --degrees 0-6 --max-weight 8 --window 4` has no `--crossings` (the default is none): one strand through the handle and a standard unknot, the $T^*S^2$ check of [With 1-handles](#with-1-handles).

In the web interface, use the `sh` URL argument and its options ([Surgery and symplectic homology options](#surgery-and-symplectic-homology-options)).

## With 1-handles

For a link in $\#^k(S^1\times S^2)$, X is $\natural^k(S^1\times B^3)$ with 2-handles; its subcritical part has SH = 0, so still SH(X) = HH(A), with A the full Ekholm–Ng DGA including the internal generators `c^p_{ij}`.

- Every component must have rot = 0 in Gompf's sense (`PlatDiagram.rotation_number_with_handles`; see [Rotation numbers with 1-handles](#rotation-numbers-with-1-handles)), which makes the grading single-valued.
- The DGA is infinite, so `QuiverDGA.from_plat_diagram(pd, handle_levels=P)` keeps the levels p <= P.
- A strand through a handle once and closed up (`PlatDiagram(n_strands=1, front_crossings=[], num_one_handle=1, num_strands_per_handle=[1])`) gives SH = 0, as X = $B^4$. A standard unknot beside it gives $T^*S^2$ again, in both the truncation and the Etgü–Lekili models.

There are three models of the handles, chosen with `handle_model` (`sh_handle_model` in the web app):

| `handle_model` | What it keeps | Handles allowed | Use |
|---|---|---|---|
| `'truncation'` (default) | Levels p <= P with P = ceil((max_weight + window + 1) / 2); each `c^p` weighs at least 2p - 1 | any, including 1-strand | Every filtered piece used is exactly that of the infinite DGA. |
| `'etgu-lekili'` | p <= 1, quasi-isomorphic to the whole (Etgü and Lekili, arXiv:1703.04515, Theorem 12) | any, including 1-strand | Same HH with other weights; a cross-check over long windows. |
| `'laurent'` | 2-strand handles become invertible letters; 3+ strand handles keep `c^0`, `c^1` | 2 or more strands; 1-strand handles refused | Classes the truncation model sees only at very large weights appear early; one loop or conjugacy class at a time. |

### The Laurent model

`handle_model='laurent'` (surgery/laurent.py) replaces each 2-strand handle by an invertible letter `u_h`, following [Etgü and Lekili](https://arxiv.org/abs/1703.04515), section 3.2, where `c^0_{12}` and `c^1_{21}` become `z_a` and `z_a^-1` and the other internal generators are dropped.

- **Why it works.** Their Lemma 10: the internal algebra of an n-strand handle is quasi-isomorphic to an A-infinity category K_n, which for n = 2 is just two mutually inverse arrows, for any Maslov potentials. So `u_h` keeps the degree of `c^0_{12}` (any degree, not only 0); it is a loop when both strands belong to one component, an arrow between two components otherwise. The free product of the free group on these letters with the free algebra on the chords has the same HH as the full DGA.
- **Tests** check that `c^0_{12} -> u`, `c^1_{21} -> (-1)^{|u|} u^-1`, other `c^1 -> 0` commutes with the differential.
- **Cancellation.** Chords are then cancelled against unit monomials (`d a = ±p b q + v` with p, q words in the letters) and the weights recomputed.
- **Example.** The $T^*T^2$ plat of Etgü–Lekili's Fig. 9 (in `tests/test_surgery_laurent.py`) reduces to one chord with a commutator differential and gives 1, 2, 1 in every loop class at weight 10 to 14. The truncation model finds no contractible-loop SH^0 class up to cap 12 (below weight 13).
- **Loop classes.** `loop_class=(m, n, ...)` computes one class in $\mathbb{Z}^{\text{handles}}$ (coordinates count handle crossings).
- **Handles with 3 or more strands** have no letter model, since K_n is not formal for n >= 3 (Etgü–Lekili, after their Definition 9; [Bäcke](https://arxiv.org/abs/2303.12178), Theorem 1.2, gives its minimal model, with one higher product μ_n). `'laurent'` keeps their finite generators `c^0`, `c^1` for such a handle (their Theorem 12), so one diagram can mix letters and 3+ strand handles, with cancellation and weights acting on both.
- **1-strand handles** are refused; use `'etgu-lekili'` or `'truncation'`.

### Conjugacy classes

`conjugacy_class='u0 u1^-1'` (a word in the handle letters of the cancelled DGA; `'1'` for contractible loops) computes one free homotopy class of loops in X, a conjugacy class of π_1(X). This refines `loop_class`: for T\*Σ_g with g ≥ 2 each H_1 class holds infinitely many conjugacy classes, so its ranks never settle.

- **How.** Each letter is labelled by a word in the free group on the handles (walking each component, `loop_words`), and each component's word is a relator. surgery/groups.py decides conjugacy in the resulting group when it is free, free abelian, or C'(1/6) small cancellation (Dehn's algorithm; conjugate words are joined by a piece, Lyndon–Schupp Theorem V.5.4), covering surface groups. A finite permutation quotient of π_1 prunes the search.
- **Example.** On the genus-2 plat of Etgü–Lekili §4.1 the contractible class gives 1 and 2g = 4 in degrees 0 and 1, and the classes of `u0` and `u0 u1` give 1, 1, all stable by cap 6. The degree-2 class of the contractible loops is born at weight 18 to 22, above what the full search reaches (it finds no degree-2 cycle up to weight 17).

### One-relator predictions

When the cancelled DGA has one chord `x` with `d x = ±(A - B)` for words A, B in the handle letters, as for T\*T^2 and T\*Σ_g, `surgery/one_relator.py` predicts the answer from group theory.

- When A B^-1 is not a proper power, Lyndon's identity theorem makes the DGA quasi-isomorphic to the group algebra of π_1(X), and a class γ has the group homology of its centraliser over $\mathbb{Q}$.
- The result's `predicted` field and `table()` column hold this, for a conjugacy class (or a loop class when π_1 is abelian), with a warning where the computed rank differs, for instance because the class lies above the cap.
- For T\*Σ_2 the contractible class is predicted 1, 4, 1. `contractible_class_cycle(cx)`, where `cx` is a `LaurentHochschildComplex` (the Hochschild complex built with `handle_model='laurent'`), finds that degree-2 class directly, as an 8-term cycle of weight 22 built from the cyclic word x B^-1 x A^-1. `marked_chord_sum` is 0 on every boundary and nonzero on it, so its class is nonzero at every cap from 22 on (docs/code_explanation.md, section 11.8).

## Limits

- As for the cyclic complex, the number of words grows exponentially with the cap, and with handles each level adds n^2 generators per handle.
- The trefoil's degree 0 grows quickly with the cap.
- With handles, the truncation model needs large caps (see the $T^*T^2$ example in [The Laurent model](#the-laurent-model)).

# Troubleshooting

## Threading and Groebner bases

Groebner bases in the augmentation search can be very heavy, so they are skipped if they take too long.

- **Time limit.** `polynomials.GROEBNER_TIMEOUT_DEFAULT` (0.1 seconds); change it with the `groebner_timeout` argument.
- **Where the timeout works.** Groebner bases are skipped whenever `polynomials.zero_set(...)` runs outside the main thread or without POSIX signals (as on Windows), so in any `set_augmentations` there, LCH or PDA. The web app computes in the main thread of a separate process, so the timeout works there.
- **When a basis is tried.** By default only at the first node of each search (`groebner_mode='root'`; `'every'` at every node, `'never'` at none). Every node runs a cheap linear reduction instead (`polynomials.linear_reduce_polys`).
- **Effect on results.** None, only on speed: a skipped basis makes the search split into cases, finding the same augmentations.

## Logging

The package logs at level INFO the start and end of each main step and summaries such as the number of disks and augmentations. Set `LEGENDRIAN_LINKS_LOG_LEVEL` before starting Python:

- `DEBUG` for per-disk, per-search-node and per-augmentation-pair detail;
- `WARNING` to silence the progress messages.

## Recursion limits

We use [sympy](https://www.sympy.org/en/index.html) for polynomials. Its variable substitution uses a [recursive method](https://github.com/sympy/sympy/blob/master/sympy/polys/densebasic.py#L452), so very large polynomial systems (we have seen ~300 variables) can exceed Python's [default recursion depth limit](https://stackoverflow.com/questions/3323001/what-is-the-maximum-recursion-depth-in-python-and-how-to-increase-it) with `RecursionError: maximum recursion depth exceeded`. To raise the limit:

```python
import sys
sys.setrecursionlimit(10000)
```

Raising it far can crash Python.

# Development

## Layout

| Path | Contents |
|---|---|
| `src/legendrian_links/` | The package. `plat_diagram.py` holds `PlatDiagram`, with the front pieces in `front.py`, disks in `disks.py` and generators in `generators.py`. The LCH and PDA methods of `PlatDiagram` are in `lch.py` and `rsft.py`; `pda.py` computes the PDA differential. |
| `src/legendrian_links/grid_diagrams.py` | Grid diagrams and their conversion to plats. |
| `src/legendrian_links/atlas.py` | The two-component links of Chongchitmate and Ng's atlas. |
| `src/legendrian_links/algebra/` | Linear algebra (`linear.py`), chain complexes and spectral sequences (`complexes.py`), the `DGA` class (`dga.py`), homotopy of augmentations (`homotopy.py`) and the augmentation category (`aug_category.py`). |
| `src/legendrian_links/polynomials.py` | Zero sets of polynomial systems over finite fields. |
| `src/legendrian_links/rulings.py` | Rho-graded normal rulings and ruling polynomials, with or without 1-handles (see [Ruling polynomials](#ruling-polynomials)). |
| `src/legendrian_links/surgery/` | Contact homology after Legendrian surgery, and symplectic homology. |
| `src/legendrian_links/data/links.json` | The table of links shown in the web app. |
| `src/legendrian_links/web/` | The Flask app and its templates. |
| `src/legendrian_links/cli.py` | The [command-line tools](#command-line). |
| `scripts/` | `pickled_run.py` and the old names of the commands (see [Command line](#command-line)). |
| `tests/` | The tests, one file per area. |
| `docs/` | The code explanation, the trefoil walkthrough, the atlas write-up and the results page, with their figures. |

## Testing

From the root of the project:

```console
$ python -m pytest
```

- Tests marked `slow` are left out by default. Run them with `python -m pytest -m slow`, or everything with `python -m pytest -m ""`.
- `python -m unittest discover -s tests` also works.

## Linting and type checking

```console
$ ruff check .
```

checks for unused imports and variables, undefined names, unsorted imports, likely bugs, lines over 120 characters, outdated syntax and code with a simpler form (the pyflakes, isort, bugbear, line length, pyupgrade, comprehension, simplify, return, ruff and performance rules; see pyproject.toml). `ruff check --fix .` sorts imports, updates old syntax and makes most small simplifications; long lines have to be wrapped by hand.

Every function carries type hints. The GitHub checks run `mypy` on every push (locally: `pip install -e ".[dev]"`, then `mypy`), so new code must pass it.

## Continuous integration

- The fast tests and the ruff check run on GitHub on every push and pull request.
- The slow tests run on every pull request, every Monday, and from the repository's Actions tab (Run workflow).

## Code conventions

- Every `zip` names `strict=`: `True` when the two sides must have the same length, `False` when one is meant to be shorter.
- Add tests for new features. When a bug is found, add a test for it, or at the least exception handling that spots it.
- The web application is helpful for checking examples during development.

# To do list

## Features

- LCH with 1-handles for gradings mod 2 or mod 2r: infinitely many `c^p` fall in each degree, so no degree cutoff works. The finite model of [Etgü and Lekili](https://arxiv.org/abs/1703.04515) (Theorem 12), already used for symplectic homology (`handle_model='etgu-lekili'`), would fix this, but it is a quasi-isomorphism, not a stable tame isomorphism, so raw augmentation counts may differ. Their conventions differ from Ekholm and Ng's: products are read right to left, gradings are negated, and the sign in `d(c^0_{ij})` is `(-1)^{m_r+m_j}`.
- Capping paths is storing too much info. We really only need this for rotation numbers.
- Normalized euler characteristic and normalized augmentation count.
- Compute the full augmentation tree?
- Tools for decompressing augmentations. We want to control the order of augmentations so that we can track them by indices.
- How do we more efficiently store augmentations? Maybe as `SubsNode`s? Currently it appears that compressed augs can expand enormously.
- Is there any way to speed up the computations of Poincaré polynomials? This should boil down to speeding up `rref` computations.
- Copy more knot tables. Grids are now converted to plats (`grid_diagrams.py`), so grids from any table can be read.
- UI: Ordering of generators is annoyingly out of place. Should also count numbers of augs.
- Make tables nicer using some JS library. Big tables can be condensed. It would also be nice to sort data.
- RSFT: integer coefficients with orientation signs (this requires theoretical work), 1-handles, and Ng's LSFT. These are Phases 6 to 8 of the RSFT coding plan. No published construction defines RSFT for links in $\#^k(S^1\times S^2)$: Avdek's planar diagram algebra is for contactizations R x W, and Ekholm and Ng treat 1-handles only for LCH (hence the [`NotImplementedError`](#what-is-and-is-not-computed)).
- RSFT with a partition coarser than the finest: the grading uses the Maslov potentials of the components as they are, and `rsft_method='legacy'` does not take partitions.
- Compute differentials for twisted 2-copies.
  - Known issue: in the tensor algebra (`rsft_algebra='tensor'`) the RSFT DGA of `PlatDiagram(n_strands=4, front_crossings=[1, 1], n_copy=2)` has `d^2 != 0`, on the 4 rotations of `{6,11,10,12}`; so do the 2-copy of the trefoil and `poly_double_trefoil` (`d^2{4,11} = {4,8}{1}{3}{2} + {4,8}{3}{2}{1}`). The leftover terms cancel in the commutative quotient. About 20 orderings of output words have been tried without fixing it. The failures are pinned by tests in `tests/test_rsft.py`. The code does not check `d^2 = 0` before computing (bi)linearized homology: on `poly_double_trefoil` in the tensor algebra, about half of the bilinearized polynomials of pairs of augmentations are not homology (docs/code_explanation.md, section 9.5).
- In the web interface, users could flip components or mirror on the drawing, and the plat editor could take 1-handles.

## Cleanup, performance, and testing

- dga.py test cases needed for more polynomials.
- Recheck with the fixed cylinder: runs made before December 2026 suggested that m4_1 and m6_1_2, which have linearized homology in negative degree, have no interesting higher augmentations on the cylinder.
- Review relationships between data structures.

## Data sets

- Port more knots from the Legendrian knot atlas or other resources into `links.json`. The two-component links of the link atlas are already in `atlas.py`.

# Changes that affect old results

For anyone with old pickles or results:

- **December 2026: `t_j = -1`.** Augmentations, bilinearized homology and cylinders used `t_j = 1` until December 2026, and now use `t_j = -1` (see [Values of t](#values-of-t-used-for-augmentations)). Mod 2 the two are the same.
- **December 2026: cylinder fixed.** Until December 2026 `d(xL)` and `d(xR)` in the [Baues–Lemaire cylinder](#baueslemaire-cylinder) were wrong: each monomial was added once per factor, so even-length monomials dropped out mod 2. Redo results computed with the cylinder before then.

# Credits

- Much of this recreates [Sivek's lch.sage](https://www.ma.imperial.ac.uk/~ssivek/code/lch.sage) so that it will be applicable to PDA and be able to handle heavy computations.
- We've also benefited from studying code written by Josh Sabloff and collaborators which extends [gridlink](https://github.com/3-manifolds/gridlink).
- LCH differentials over the integers were added by Flore Le Roux as part of her M2 thesis.
