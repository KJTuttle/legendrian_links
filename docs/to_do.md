# To do list

[Documentation](README.md)

## Features

- LCH with 1-handles for gradings mod 2 or mod 2r: infinitely many `c^p` fall in each degree, so no degree cutoff works. The finite model of [Etgü and Lekili](https://arxiv.org/abs/1703.04515) (Theorem 12), already used for symplectic homology (`handle_model='etgu-lekili'`), would fix this, but it is a quasi-isomorphism, not a stable tame isomorphism, so raw augmentation counts may differ. Their conventions differ from Ekholm and Ng's: products are read right to left, gradings are negated, and the sign in `d(c^0_{ij})` is `(-1)^{m_r+m_j}`.
- Capping paths store too much information. We really only need them for rotation numbers. Only `rsft_capping_path_grading` uses them, which the tests use to cross-check the gradings from Maslov potentials.
- Compute the full augmentation tree?
- `DGA.linearized_poincare_counts` over $\mathbb{Z}/p$ for odd primes $p$. It now works over $\mathbb{Z}/2$ only, with one bit per augmentation, and $\mathbb{Z}/p$ needs more bits for each value.
- Tools for decompressing augmentations. We want to control the order of augmentations so that we can track them by indices. [The sweep](augmentations.md#listing-augmentations-by-a-sweep) lists them in lexicographic order; the solver's order still depends on its search.
- How do we store augmentations more efficiently? Maybe as `SubsNode`s? The sweep's list is an integer array, which takes little memory. The solver's compressed augmentations can expand enormously.
- Is there any way to speed up the computations of Poincaré polynomials? This should boil down to speeding up `rref` computations.
- Copy more knot tables. Grids are now converted to plats (`grid_diagrams.py`), so grids from any table can be read.
- RSFT: integer coefficients with orientation signs (this requires theoretical work), 1-handles, and Ng's LSFT. No published construction defines RSFT for links in $`\#^k(S^1\times S^2)`$: Avdek's planar diagram algebra is for contactizations R x W, and Ekholm and Ng treat 1-handles only for LCH (hence the [`NotImplementedError`](one_handles.md#what-is-and-is-not-computed)).
- RSFT with a partition coarser than the finest: the grading uses the Maslov potentials of the components as they are, and `rsft_method='legacy'` does not take partitions.
- Compute differentials for twisted 2-copies.
  - Known issue: in the tensor algebra (`rsft_algebra='tensor'`) the RSFT DGA of `PlatDiagram(n_strands=4, front_crossings=[1, 1], n_copy=2)` has `d^2 != 0`, on the 4 rotations of `{6,11,10,12}`; so do the 2-copy of the trefoil and `poly_double_trefoil` (`d^2{4,11} = {4,8}{1}{3}{2} + {4,8}{3}{2}{1}`).
  - The leftover terms cancel in the commutative quotient. The failures are pinned by tests in `tests/test_rsft.py`.
  - `DGA.set_all_bilin` checks `d^2 = 0` for each (bi)linearized complex and logs a warning when it fails, listing the pairs in `bilin_d_squared_failures`; the results page says how many pairs fail: on `poly_double_trefoil` in the tensor algebra, about half of the bilinearized polynomials of pairs of augmentations are not homology ([how it works, section 9.5](code_explanation/planar_diagram_algebra.md#95-which-algebra)). The polynomials are still computed.

## Saving and opening results in the web interface

An idea from December 2026, not built or decided yet: a "Save result" link that downloads a result as a file, and "Open a saved result" on the form and on each side of Compare. It would help most with slow computations, and with sending a result to someone.

- **What there is now.** The installed app keeps results (see [Saved results](web_limits.md#saved-results)); the [browser version](web_limits.md#the-browser-version) loses them when the page is closed. In both, opening a result's address again computes it again, with its disks, and Compare takes two addresses.
- **Compare needs only the JSON export.** From the exported files of `m3_1` and `m10_132_nv` (LCH and rulings), it gave the same table as from the computations. It has no way to open a file yet.
- **The disks need a new kind of file.** They are not in the JSON export, which should stay as it is. The six results tried, with their pages, took 4 to 22 kB compressed. The page draws LCH disks only, up to 2,000 of them.
- **Old files.** The app counts any change to the package's Python files or page templates as a new version, even new wording: 57 of the 68 merges to `master` in the 30 days before December 23, 2026 did that. So old files should open with a warning, such as "Computed by an older version", and a "Compute again" link. Still to decide: whether to do that or to compute them again at once.
- **A file, rather than the browser's own storage.** Clearing the browsing data removes what a site has stored, and Safari also does so after [7 days of use without any interaction with the site](https://webkit.org/blog/10218/full-third-party-cookie-blocking-and-more/).
- **Security.** In the browser version the file would stay on the visitor's device: GitHub Pages cannot receive files, so neither the site nor this repository is at risk. In the installed app it would go to the app on the same computer, or to the server if someone runs the app as one. The risk is to the person who opens the file, so it should hold only data and no HTML, its text should be escaped, and a file that is too large or malformed should be refused. Its numbers could have been edited, so the page should say "Opened from a file, not computed here".

The browser version's download is a separate question. A later visit uses the browser's copy of the 28 MB (tested in Chrome with a local copy of the site). Publishing probably makes visitors download all of it again, even when only the README changed, since GitHub Pages seems to mark files by date; this is not confirmed on the live site. `browser/worker.js` could keep the files itself and download only what changed.

## Cleanup, performance, and testing

- dga.py test cases needed for more polynomials.
- Review relationships between data structures.

## Data sets

- Port more knots from the Legendrian knot atlas or other resources into `links.json`. The two-component links of the link atlas are already in `atlas.py`.
