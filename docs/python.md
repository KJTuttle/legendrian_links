# Python interface

[Documentation](README.md)

Use Python when the web limits get in the way, or to control each step. Python has no time limit, which matters: augmentations of DGAs with many generators can take hours or exceed memory, and even gradings can be slow.

Most URL arguments are `PlatDiagram` arguments. [docs/code_explanation.md](code_explanation.md) explains the options with examples.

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

`set_lch` also takes `coeff_mod` (default 2), `t_values` (see [Values of t](conventions.md#values-of-t-used-for-augmentations)) and `aug_method`: `'solver'` (the default), `'sweep'` or `'auto'` (see [Listing augmentations by a sweep](augmentations.md#listing-augmentations-by-a-sweep)).

## Setting up a `PlatDiagram`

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

For hard cases, `set_augmentations` has the options `batch_size` and `filtered` ([section 6.3 of the code explanation](code_explanation/augmentations.md#63-solving-the-polynomial-equations-the-search-tree)).

The same computation in one step (augmentations and all bilinearized polynomials, over $\mathbb{Z}/2$):

```pycon
$ python
>>> import legendrian_links as ll
>>> front = [1 for _ in range(5)]
>>> pd = ll.PlatDiagram(n_strands=4, front_crossings=front, lazy_disks=False, lazy_lch=False, lazy_rsft=True)
```

**With 1-handles,** pass `num_one_handle` and `num_strands_per_handle` (see [1-handles](one_handles.md)):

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

## LCH without the disks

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

[Section 5.7 of the code explanation](code_explanation/contact_homology.md#57-building-the-differential-by-a-sweep-of-the-front) explains the method.

## Checking a DGA

- `dga.check_d_squared()` lists the generators `g` with `d(d(g)) != 0`, so an empty list means $d^2 = 0$.
- `dga.apply_differential(expr)` applies `d` to any polynomial by the Leibniz rule.
- `dga.degree(term)` gives the degree of a monomial, counting `|t_j|` for LCH.

```pycon
>>> pd = ll.PlatDiagram(n_strands=4, front_crossings=[1, 1, 1], lazy_disks=False)
>>> pd.set_lch(coeff_mod=0, lazy_augs=True, lazy_bilin=True)
>>> pd.lch_dga.check_d_squared()
[]
```

## Saving and loading DGAs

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
>>> len(lch.augmentations)    # the list of augmentations computed before pickling
5
```

- A pickle does not store where the augmentations came from: after loading, `set_augmentations` uses the solver.
- By default a pickle stores the augmentations [compressed](augmentations.md#many-augmentations-compressed-representations), and `lch.augmentations` is `None` until they are expanded: `decompress=True` does that. `pickle(..., compress=False)` stores the list itself.
- Load only pickles you trust: opening one with Python's `pickle` can run code from the file.

- A pickle stores only the DGA's data, so newer code can load it. Nothing is recomputed on loading, so results keep the conventions of the code that computed them (see [Changes that affect old results](changes.md)).
- `scripts/pickled_run.py` computes augmentations in steps (`aug_data`, `augs`, `decompress`, `bilin`) and pickles after each, so long runs can be resumed. For example, `python scripts/pickled_run.py --link m3_1 --dga rsft --pickle m3_1.pk` starts a run, and `python scripts/pickled_run.py --pickle m3_1.pk --resume --steps augs,bilin` resumes it; `--help` lists the options.

## Command line

The package installs two commands (`src/legendrian_links/cli.py`); `--help` lists their options. If they are missing, reinstall with `pip install -e ".[dev]"`.

- `legendrian-surgery`: contact homology after Legendrian surgery, and symplectic homology with `--sh` (see [Surgery contact homology](surgery.md) and [Symplectic homology](symplectic_homology.md)).
- `legendrian-atlas-scan`: for the two-component links of Chongchitmate and Ng's atlas, prints the number of graded augmentations over $\mathbb{Z}/2$ and the linearized polynomials for a range of shifts of the second component's Maslov potential (relative gradings). [docs/atlas_links.md](atlas_links.md) reports on the results.

`scripts/` holds `pickled_run.py` (see [Saving and loading DGAs](#saving-and-loading-dgas)) and the two commands above under their old names.
