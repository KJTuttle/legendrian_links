# 1-handles

[Documentation](README.md) · See also: [Surgery contact homology](surgery.md) · [Symplectic homology](symplectic_homology.md) · [How it works](code_explanation/contact_homology.md#8-links-in-connected-sums-of-s1-x-s2-1-handles)

Legendrians in $`\#^k(S^1\times S^2)`$ are drawn in Gompf's standard form, with `k = num_one_handle` 1-handles. Each 1-handle is drawn as two boxes, one at the left edge and one at the right edge of the diagram, which are glued to each other. A strand that runs into the right box comes out of the left box, instead of closing with a cusp.

## Drawing conventions

- The 1-handle strands occupy the top `sum(num_strands_per_handle)` positions in consecutive blocks: handle 0 the first `num_strands_per_handle[0]`, handle 1 the next, and so on.
- The other `n_strands - sum(num_strands_per_handle)` strands close with cusps, so this number must be even. (`n_strands` counts all strands, and `crossings` may involve 1-handle strands.)
- In the front, each strand that runs into the right box comes out of the left box at the same height. The Lagrangian resolution inserts a [half twist](conventions.md#where-the-chords-come-from) for each handle with more than one strand, so in the resolved diagram the strands are matched in reverse order: the top one on the right returns as the bottom one on the left.
- The number inside a box is the handle's index, the last index of its generators: box 0 is handle 0, of the generators `C0_i_j_0`.

Example: `http://127.0.0.1:5000/?n_strands=4&crossings=1,1,1&num_one_handle=1&num_strands_per_handle=2&lch_signs=True` puts the top two strands through one 1-handle and closes the bottom two with cusps.

![The drawing for this example: the boxes labeled 0 (handle 0) at the left and right edges around strands 0 and 1, the base points t0 and t1 of the two components, the crossing at column 4 from the half twist, and the bottom two strands closed by cusps; tb and rot are shown as undefined](../src/legendrian_links/web/static/screenshot_one_handle.png)

<img src="figures/one_handle_gompf.svg" width="100%" alt="The same example drawn from the code's data. Left, the front: strands 0 and 1 run from the box labeled 0 at the left edge to the box labeled 0 at the right edge, three crossings sit between strands 1 and 2, and strands 2 and 3 close with cusps. Right, the resolved diagram: the base points t0 and t1, the crossings {1}, {2}, {3}, the half twist crossing {4} between the two handle strands, the right cusp crossing {5}, and a yellow disk from its positive corner at {4} into the right box, labeled C0_0_1_0, one of the 4 terms of the differential of {4}">

*Left: the front you type, with the handle strands leaving through the right box and returning through the left box. Right: the resolved diagram, where the half twist `{4}` reverses the order of the handle strands. A disk can end inside a handle; its word then contains a handle generator such as `C0_0_1_0`.*

## What is and is not computed

- Augmentations and (bi)linearized homology are computed (see [Augmentations with 1-handles](#augmentations-with-1-handles)).
- The PDA is not: `set_rsft` raises `NotImplementedError`, and the web page shows a note instead.
- Rulings work for every ρ (Leverson, Theorem 1.3), but only $\mathbb{Z}$-graded augmentations are found. Mod an even ρ, every level of [internal generators](#internal-generators-cp_i_j_l-and-truncation) adds generators of degree 0, so the truncated search would not be exact. Etgü and Lekili's finite model would fix this (see the [to do list](to_do.md#features)).

## Rotation numbers with 1-handles

- **Classical tb, rot and linking matrix** are shown as undefined. They are well defined only for null-homologous components, and counting crossings and cusps as in $\mathbb{R}^3$ gives wrong values in general.
- **Gompf's rotation number** is defined: `PlatDiagram.rotation_number_with_handles` computes it from cusp counts. Symplectic homology needs it to be 0 on every component.
- **`|t_j| = -2 rot`** comes from the Maslov potential's monodromy, which is also defined with handles.

## Handle generators `C0_i_j_l`

The LCH DGA includes generators `C0_i_j_l`, the `c^0_{ij;l}` of [Ekholm and Ng](https://arxiv.org/abs/1307.8436), one for each 1-handle `l` and each pair of its strands `i < j` (strand positions `y`, as in [Indices and coordinates](conventions.md#indices-and-coordinates)).

- A disk cannot pass through a 1-handle, but can end in one between strands `i` and `j`, contributing `C0_i_j_l` to its word.
- They do not commute. `C0_i_j_l` sits where the disk meets the handle, in counterclockwise order with the other corners, possibly mid-word.
- Grading: `|C0_i_j_l| = m(i) - m(j) - 1`, where `m` is the Maslov potential.

The Maslov potential is normalized as in [Maslov potentials](conventions.md#maslov-potentials); on 1-handle strands this is Ekholm and Ng's parity.

## Internal generators `Cp_i_j_l` and truncation

Each 1-handle also has internal generators `Cp_i_j_l` (the `c^p_{ij;l}`) for `p >= 1` and all strands `i, j`, with grading `|Cp_i_j_l| = 2p - 1 + m(i) - m(j)`. They never appear in differentials of crossings.

With `s_i = (-1)^{m(i)}` and `C0_i_j_l = 0` for `i >= j`, the internal differentials are as follows. The handle index `l` is dropped, since they hold for each handle separately.

```
d(C0_i_j) = sum_m s_i s_m C0_i_m C0_m_j
d(C1_i_j) = delta_ij + sum_m s_i s_m (C0_i_m C1_m_j + C1_i_m C0_m_j)
d(Cp_i_j) = sum_{q=0}^{p} sum_m s_i s_m Cq_i_m C(p-q)_m_j    for p >= 2
```

There are infinitely many, so we keep `p <= P`. This is a sub-DGA, since `d(Cp)` only involves `Cq` with `q <= p`.

- `P` is the smallest level that includes every generator of degree at most `handle_max_degree` (a `PlatDiagram` argument, default 1).
- Augmentations need only degrees 0 and 1.
- Homology in degree `d` needs `handle_max_degree >= d + 1`, since generators just above the cutoff are missing.

## Signs with 1-handles

Over the integers, a disk's sign is the product of the orientation signs of its corners.

- Crossing corners use the [convention for crossings](conventions.md#signs).
- A `C0_i_j_l` corner has sign `+1` at the left end of the diagram (x=0) and `(-1)^(m(i) - m(j))` at the right end, following Ekholm and Ng (section 2.4.C).

$d^2 = 0$ cannot check these signs (at one end they have the form `s_i s_j`), yet they change the DGA, for example the counts of augmentations to $\mathbb{Z}/3$. The tests compare them with a hand-worked case and with the half-twist differentials in the proof of Ekholm and Ng's Proposition 3.6.

## Augmentations with 1-handles

- Augmentations only see generators of degree 0 and differentials of degree 1. So with `handle_max_degree >= 1` (the default) the search is exact, and it finds the same augmentations for any larger cutoff.
- `set_lch` refuses `handle_max_degree = 0` unless `lazy_augs` is set.
- The Poincaré polynomials stop at degree `handle_max_degree - 1`, the last degree whose homology the truncation leaves right. So with the default they show degrees at most 0 only, and the results page and the CSV export say so. Two opposite strands through one handle, `PlatDiagram(n_strands=2, front_crossings=[], num_strands_per_handle=[2], orientation_flips=[True, False])`, give `1` by default and `q + 1` with `handle_max_degree=2`.
- `tests/test_handle_augmentations.py` checks them against a brute-force search mod 2 and mod 3 and against Reidemeister I moves on the plat strands.
