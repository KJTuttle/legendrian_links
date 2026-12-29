# URL arguments

[Documentation](README.md)

This is the complete list. Every true/false argument is false by default; for how its value is read, see [Argument values and errors](#argument-values-and-errors).

## The link

| Argument | Value | Meaning |
|---|---|---|
| `link` | A [link name](web_app.md#names-of-links), such as `m3_1` or an atlas name | Use this link instead of `n_strands` and `crossings`. With other arguments but no link, plat or grid, the page shows `m10_132_nv`, with its PDA if `auto_dgas` is left out too. With no arguments at all, it shows `link=m3_1&auto_dgas=lch`. |
| `n_strands` | Positive integer | Number of strands of the plat. Must be even once the strands through 1-handles are left out. |
| `crossings` | Positions from 0 to `n_strands` - 2, left to right | Crossings of the plat in the front projection, resolved by Lagrangian resolution. |
| `grid_x`, `grid_o` | Comma separated lists | A grid diagram, converted to a plat (see [Grid diagrams](describing_links.md#grid-diagrams)); the page names the grid. Entry i of each list is the row of the X (or O) in column i; columns (from the left) and rows (from the bottom) count from 1, as in the [Legendrian knot atlas](https://sites.math.duke.edu/~ng/atlas/) and gridlink. Example: `http://127.0.0.1:5000/?grid_x=5,4,3,2,1&grid_o=2,1,5,4,3`, the atlas's first m(3_1). |
| `grid` | Components separated by `\|`; each a list of corners `column,row` separated by `;` | A grid diagram by its corners, in order around each component; columns from the left, rows from the top, from 0. Example: the Hopf link `grid=0,0;2,0;2,2;0,2\|1,1;3,1;3,3;1,3`. A JSON list of lists also works. |
| `num_one_handle` | Integer; default 0 (a plat in $\mathbb{R}^3$) | Number of 1-handles, for Legendrians in $`\#^k(S^1\times S^2)`$. May be left out; if given, it must be the number of entries of `num_strands_per_handle`. |
| `num_strands_per_handle` | Comma separated positive integers | How many strands pass through each 1-handle; one entry per handle. See [1-handles](one_handles.md). |

## Changing the diagram

| Argument | Value | Meaning |
|---|---|---|
| `reverse_front` | True/false | Reverse the order of the front crossings. The result is Legendrian isotopic, so its invariants are the same, up to the choices the code reads off the diagram (the orientation of each component, which can flip the sign of rot, and the relative [Maslov potentials](conventions.md#maslov-potentials) of a link, which the gradings depend on). Use it to test diagram dependence. It is **not** the mirror knot (`m3_1` with `reverse_front=True` is still right-handed, and `crossings=1,1,1` does not change), nor Ng's Legendrian mirror. See [Mirrors](describing_links.md#mirrors). The old name `mirror` still works. |
| `n_copy` | Positive integer, at most 4 (a web limit; see [Server limits](web_limits.md#server-limits)) | Make the n-copy diagram. Not available with 1-handles. |
| `orientation_flips` | Comma separated True/False, one per component | Reverse components. This shifts the component's Maslov potential by 1, to keep it [even on strands oriented left to right](conventions.md#maslov-potentials), so it changes the parity of the gradings of chords between it and other components. |

## What to compute

| Argument | Value | Meaning |
|---|---|---|
| `auto_dgas` | `lch`, `rsft`, or both (`lch,rsft`, or the argument twice) | Which DGAs to analyze; `rsft` is the PDA. |
| `lch_signs` | True/false | Compute the LCH DGA over the integers and show its differentials (Python's `set_lch(coeff_mod=0)`; `coeff_mod=0` in a URL is the same). No augmentations: `auto_dgas` and `coeff_mod` are ignored, with a note. `rulings`, `surgery_ch` and `sh` still run. |
| `lazy_disks` | True/false | Only draw the diagram, without computing disks or DGAs (see [Drawing without computing](web_app.md#drawing-without-computing)). |
| `spec_poly` | True/false | With `auto_dgas=rsft`, compute the [spectral sequence polynomials](linearized_homology.md#poincaré-polynomials-and-spectral-sequences) of the bilinearizations, after Avdek ([arXiv:2205.13031](https://arxiv.org/abs/2205.13031)). Needs rotation number 0 for every component, or `rsft_h1_coefficients`. |
| `lin_only` | True/false | Compute only linearized Poincaré polynomials, not bilinearized ones: for n augmentations, n complexes instead of n². Much faster with many augmentations. |
| `rulings` | True/false | Add a table of ruling polynomials (see [Ruling polynomials](rulings.md)). |
| `surgery_ch` | True/false | Add ranks for the contact homology after Legendrian surgery, from words up to a cap (see [Surgery contact homology](surgery.md)). |
| `sh` | True/false | Add the symplectic homology of the domain after Legendrian surgery (see [Symplectic homology](symplectic_homology.md)). |

## Augmentation options

| Argument | Value | Meaning |
|---|---|---|
| `coeff_mod` | A prime from 2 to 97, or 0 | LCH augmentations and linearized homology over $\mathbb{Z}/p$. The `rsft` DGA stays over $\mathbb{Z}/2$. `coeff_mod=0` means the integers, as in Python, and is the same as `lch_signs=True`. The page `/linearized` needs a prime. |
| `aug_fill_na` | 0 to p - 1; leave out to keep variables free | Augmentations are found with some variables free (`None`: any value in $\mathbb{Z}/p$). This fills every free variable with the given value, keeping only a subset of the augmentations. The count and the polynomials on the page are then for this subset only, which the page says beside the count. Use it only when there are many augmentations. |
| `ruling_rho` | Comma separated gradings; default `0,1` | The gradings of the rulings for `rulings` (1 means ungraded). The page `/rulings` needs exactly one, and has no default. |

## Planar diagram algebra options

See [Planar diagram algebra](planar_diagram_algebra.md).

| Argument | Value | Meaning |
|---|---|---|
| `rsft_algebra` | `commutative` (default), `cyclic` or `tensor` (experimental: $d^2$ can fail; see the [known issue](to_do.md#known-issues)) | The algebra of the `rsft` DGA. |
| `rsft_h1_coefficients` | True/false | Coefficients in $\mathbb{Z}/2[H_1]$, one `T_j` per component. |
| `rsft_partition` | Blocks separated by `\|`, components within a block by commas, e.g. `0,1\|2` | A partition of the components. Default: every component in its own block. |

## Surgery and symplectic homology options

| Argument | Value | Meaning |
|---|---|---|
| `surgery_max_weight` | Default 8, at most 10 | The [weight cap W](surgery.md#what-is-computed) for `surgery_ch`. For larger caps use the `legendrian-surgery` command. |
| `surgery_degrees` | A range or a comma separated list; default `0-4` | The degrees for `surgery_ch`, e.g. `0-4` or `1,3`. |
| `sh_max_weight` | Default 8, at most 10 | The weight cap W for `sh`. |
| `sh_degrees` | A range or a comma separated list; default `0-4` | The Hochschild degrees j for `sh` (so $SH^{2-j}$; see [Symplectic homology](symplectic_homology.md)). |
| `sh_handle_model` | `truncation` (default), `etgu-lekili` or `laurent` | The model of the 1-handles for `sh` (see [With 1-handles](symplectic_homology.md#with-1-handles)). |
| `sh_loop_class`, `sh_conjugacy_class` | Loop class: integers, one per 1-handle, e.g. `1,0`. Conjugacy class: a word in the handle letters, e.g. `u0` | With `sh_handle_model=laurent`, compute only one loop class or one conjugacy class. |
| `simplify` | True/false | Cancel pairs of generators before computing `surgery_ch` and `sh`. Faster, same answer. |

The web app uses `window=2` for both `surgery_ch` and `sh` (see [What is computed](surgery.md#what-is-computed)). A link with rot ≠ 0 on some component gets the reason in the surgery or SH block; the rest of the page is computed.

## Argument values and errors

- True/false arguments are true when they read `True`, `1`, `yes` or `on`, and false when they read `False`, `0`, `no` or `off` (in any case). Anything else is refused.
- A bad argument (a crossing out of range, a number where a list is expected, an `orientation_flips` list of the wrong length) returns the form with the reason and the field marked (HTTP 400).
- Lists of numbers take commas or spaces, with or without brackets: `1,1,1`, `1 1 1` and `[1,1,1]` are the same.
- If an argument is given more than once, the first value counts. Several `auto_dgas` count together.
- An unknown argument gets a note and is otherwise ignored.
- So does a setting of something that is not computed, such as `surgery_max_weight` without `surgery_ch`.
