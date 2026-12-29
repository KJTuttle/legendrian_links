# Planar diagram algebra (`rsft`)

[Documentation](README.md) · See also: [Spectral sequences](linearized_homology.md#poincaré-polynomials-and-spectral-sequences) · [How it works](code_explanation/planar_diagram_algebra.md#9-the-planar-diagram-algebra-rsft-in-the-code)

The planar diagram algebra (PDA) is a DGA that Russell Avdek attaches to a Legendrian link ([*A filtered generalization of the Chekanov–Eliashberg algebra*](https://arxiv.org/abs/2205.13031)). LCH counts holomorphic disks with one positive corner. For a link with several components, the PDA also counts disks with more positive corners, which carry information on how the components interact. For a knot it is the LCH DGA mod 2. The PDA has a filtration, so its linearized homology comes with a [spectral sequence](linearized_homology.md#poincaré-polynomials-and-spectral-sequences). The code calls it `rsft`, since it comes from rational symplectic field theory.

- **Generators** are words of chords, written `{x_1,...,x_n}`, where `x_i` is a chord's label (its column). Each chord leads from one component to another, or back to the same one. A word goes from component to component along its chords and closes up, and it visits each component at most once ([the exact rule](code_explanation/planar_diagram_algebra.md#92-generators-admissible-cyclic-words)). Coefficients are in $\mathbb{Z}/2$.
- **Differential.** The *planar diagram* $PD(w)$ of a word $w$ is a polygon with a vertex for each letter of $w$. Its edges are labeled by the components that the word visits in between. A disk counts in the differential of $w$ if it can be *inscribed* in this polygon: its boundary runs along edges with the right labels, and its positive corners are letters of $w$. Each negative corner cuts off a part of the polygon, which gives one word of the result ([the rules](code_explanation/planar_diagram_algebra.md#93-the-differential-inscribing-disks-into-pdw)). The code is in `pda.py`, and `rsft_method='legacy'` keeps the original computation for comparison.
- **Partitions.** By default every component stands for itself. `rsft_partition` (a `PlatDiagram` argument, or `set_rsft(partition=...)`) groups components into blocks, such as `[[0, 1], [2]]`. Words then visit each block at most once, and the edges of the polygons are labeled by blocks. With one block for the whole link the algebra is the LCH DGA mod 2, which the tests check.

![Left: a disk with corners at chords {2}, {4} and {6} in the 3-copy of the unknot, whose three components are drawn in three colors. Right: the planar diagram PD(w) of the word w = {3,6,5}, a triangle whose vertices are the chords 3, 6 and 5 and whose edges are labeled by components; the same disk is inscribed in it as the region +{6}, cut off by dashed lines from the regions −{4} and −{2}. Output words: {2,5} and {3,4}](figures/unknot3_inscription.svg)

Unlike LCH, the differential also counts disks with several positive corners, since each positive corner is a letter of `w`. The Hopf link's disk below has positive corners {1} and {2} and no negative corner. It is the only disk that inscribes into PD({1,2}), so `d{1,2} = 1`.

<img src="figures/hopf_rsft_disk.svg" width="55%" alt="The Hopf link n_strands=4, crossings=1,1, with its two components in blue and orange and chords {1} to {4}. A shaded disk lies between the two crossings {1} and {2}, with a + at each: two positive corners and no negative corner">

**Options of `PlatDiagram`:**

- `rsft_algebra`: `'commutative'` (the default), `'cyclic'` or `'tensor'`.
  - `'tensor'` is experimental: $d^2 = 0$ fails there for `poly_double_trefoil` and the 2-copies of the Hopf link and the trefoil (see the [known issue](to_do.md#known-issues)), and whether it can hold is open. It holds in the commutative and cyclic quotients on the links of the tests.
  - Bilinearized homology with two different augmentations depends on the order of factors, so the commutative and cyclic algebras compute only linearized homology.
- `rsft_h1_coefficients`: coefficients in $\mathbb{Z}/2[H_1]$, one variable `T_j` per component, counting passes through the same base points as the `t_j` of LCH. Augmentations set `T_j = 1`.

**Grading.** A word has grading $\sum_i \left(\mu(\text{top } x_i) - \mu(\text{bottom } x_i)\right) + \mathrm{len}(w) - 1$, with $\mu$ the Maslov potential. The grading is

- in $\mathbb{Z}$ when every rotation number is 0;
- in $\mathbb{Z}/(2\gcd(\mathrm{rot}))$ otherwise;
- in $\mathbb{Z}$ with $`|T_j| = -2\,\mathrm{rot}_j`$ when `rsft_h1_coefficients=True`.
