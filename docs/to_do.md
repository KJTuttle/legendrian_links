# To do list

[Documentation](README.md)

Ideas, and what is known not to work.

## Known issues

- **The PDA in the tensor algebra** (`rsft_algebra='tensor'`). For some links $d^2 \neq 0$: the 2-copies of the Hopf link and of the trefoil, and `poly_double_trefoil`. For example, $d^2$ of `{4,11}` is `{4,8}{1}{3}{2} + {4,8}{3}{2}{1}` there. The leftover terms cancel when words commute, so the default, the commutative algebra, is not affected. Bilinearized polynomials of the tensor algebra can then be wrong: for `poly_double_trefoil` this is so for about half of the pairs of augmentations. The results page says how many pairs fail, and `bilin_d_squared_failures` lists them. [Section 9.5](code_explanation/planar_diagram_algebra.md#95-which-algebra) has the details.

## Features

- LCH with 1-handles for gradings mod 2 or mod 2r: infinitely many `c^p` fall in each degree, so no degree cutoff works. The finite model of [Etgü and Lekili](https://arxiv.org/abs/1703.04515) (Theorem 12), already used for symplectic homology (`handle_model='etgu-lekili'`), would fix this, but it is a quasi-isomorphism, not a stable tame isomorphism, so raw augmentation counts may differ. Their conventions differ from Ekholm and Ng's: products are read right to left, gradings are negated, and the sign in `d(c^0_{ij})` is `(-1)^{m_r+m_j}`.
- Capping paths store too much information. We really only need them for rotation numbers. Only `rsft_capping_path_grading` uses them, which the tests use to cross-check the gradings from Maslov potentials.
- Compute the full augmentation tree?
- `DGA.linearized_poincare_counts` over $\mathbb{Z}/p$ for odd primes $p$. It now works over $\mathbb{Z}/2$ only, with one bit per augmentation, and $\mathbb{Z}/p$ needs more bits for each value.
- Tools for decompressing augmentations. We want to control the order of augmentations so that we can track them by indices. [The sweep](augmentations.md#listing-augmentations-by-a-sweep) lists them in lexicographic order; the solver's order still depends on its search.
- How do we store augmentations more efficiently? Maybe as `SubsNode`s? The sweep's list is an integer array, which takes little memory. The solver's compressed augmentations can expand enormously.
- Is there any way to speed up the computations of Poincaré polynomials? This should boil down to speeding up `rref` computations.
- `planar_diagram_code` for links with several components. Two things have to be solved. A component without crossings does not appear in such a code. And the direction of the upper strand is read from the numbers of its two arcs, which does not work for a component with only two arcs, as in the Hopf link.
- Copy more knot tables. Grids are now converted to plats (`grid_diagrams.py`), so grids from any table can be read.
- RSFT: integer coefficients with orientation signs (this requires theoretical work), 1-handles, and Ng's Legendrian symplectic field theory (LSFT). No published construction defines RSFT for links in $`\#^k(S^1\times S^2)`$: Avdek's planar diagram algebra is for contactizations R x W, and Ekholm and Ng treat 1-handles only for LCH (hence the [`NotImplementedError`](one_handles.md#what-is-and-is-not-computed)).
- RSFT with a partition coarser than the finest: the grading uses the Maslov potentials of the components as they are, and `rsft_method='legacy'` does not take partitions.
- Compute differentials for twisted 2-copies.
- Web app: a "Save result" link that downloads a result as a file, and "Open a saved result" on the form and on each side of Compare. It would help most with slow computations, and with sending a result to someone. A file made by an older version of the code should open with a warning, and it should hold only data, no HTML, since it can come from anyone.
- Browser version: keep the 28 MB of files between visits, so that only what changed is downloaded again.

## Cleanup, performance, and testing

- dga.py test cases needed for more polynomials.
- Review relationships between data structures.

## Data sets

- Port more knots from the Legendrian knot atlas or other resources into `links.json`. The two-component links of the link atlas are already in `atlas.py`.
