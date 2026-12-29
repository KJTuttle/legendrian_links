# Describing a link

[Documentation](README.md)

A link is given to the program as a plat or as a grid diagram, which it converts to a plat.

## Plat diagrams

A **plat diagram** is a front whose left cusps all lie at the left edge and whose right cusps all lie at the right edge, with only crossings in between. At both edges the cusps join strands 0 and 1, strands 2 and 3, and so on, so the number of strands is even. (Strands that run through a [1-handle](one_handles.md) are the exception: they have no cusps.) Every Legendrian link in $\mathbb{R}^3$ has such a front.

The program works with plats only, and converts a [grid diagram](#grid-diagrams) to one. Plats make [holomorphic disks particularly nice](https://arxiv.org/abs/2104.00505), which helps the computation. The cost is size: plat position typically adds many crossings.

A plat is given by two arguments:

- `n_strands`: the number of strands, numbered from 0 at the top.
- `crossings` (Python: `front_crossings`): the front crossings from left to right, each given by its **position**, from 0 to `n_strands` - 2. Position `i` lies between strands `i` and `i + 1`. You do not say which strand is in front, since in a front it is always the one with the smaller slope.

On the web page's drawing, the numbers on the left are crossing positions. The numbers along the bottom are columns, and each chord is labeled by its column.

![The trefoil n_strands=4, crossings=1,1,1. Left, its front: strands 0 to 3 and crossing positions 0 to 2, with the three crossings at position 1 and its two right cusps circled. An arrow labeled resolve leads to the right panel, the resolved diagram the page draws, with columns x = 0 to 6, chords {1} to {5} named by column, the base point t0 and the orientation arrows. Chords {4} and {5} are circled, with the note: one chord per right cusp](figures/plat_anatomy.svg)

*The trefoil's front and its resolved diagram. The circled right cusps become the circled chords {4} and {5}.*

The resolved diagram has more chords than the front has crossings: [Ng's resolution](conventions.md#where-the-chords-come-from) adds one for each right cusp. The trefoil's 3 crossings give chords {1} to {3}, and its two right cusps give {4} and {5}. For indices, coordinates, signs and base points, see [Conventions](conventions.md).

## Grid diagrams

`PlatDiagram.from_grid` converts a grid diagram to a plat, by calling `GridDiagram.to_plat` (`src/legendrian_links/grid_diagrams.py`). There are two ways to give the grid, and they number rows differently:

| Form | Python | Web | Columns | Rows | Numbered from |
|---|---|---|---|---|---|
| X and O lists: entry i is the row of the X or O in column i (as in the Legendrian knot atlas) | `X=`, `O=` | `grid_x`, `grid_o` | from the left | from the bottom | 1 |
| Corners: a list of components, each a list of corners `(column, row)` in order | `grid=` | `grid` | from the left | from the top (matrix order) | 0 |

```pycon
>>> import legendrian_links as ll
>>> pd = ll.PlatDiagram.from_grid(X=[5, 4, 3, 2, 1], O=[2, 1, 5, 4, 3])   # m(3_1) #1 of the atlas
>>> pd.n_strands, pd.front_crossings
(4, [1, 2, 0, 2, 0, 2, 1])
>>> pd = ll.PlatDiagram.from_grid(grid=[[(0, 0), (2, 0), (2, 2), (0, 2)], [(1, 1), (3, 1), (3, 3), (1, 3)]])   # Hopf link
```

- Other keyword arguments (`lazy_lch`, `reverse_front`, ...) are passed on to `PlatDiagram`, and the grid is kept as `pd.grid_diagram`.
- `GridDiagram.from_xo` and `GridDiagram.to_xo` convert between the two forms. `from_grid` and `from_xo` also take `rows_from_bottom` and `one_based`, for other numberings.
- `pd.to_grid()` goes the other way: it gives a `GridDiagram` of the same oriented link, for any plat without 1-handles. This is not `pd.grid_diagram`, which can have other orientations. The grid need not be the smallest one.

**How the conversion works.**

1. Rotating the grid 45 degrees counterclockwise gives a front: northwest corners become left cusps, southeast corners right cusps, and the vertical segment is in front at each crossing.
2. Legendrian Reidemeister II moves then push the cusps to the far left and right, each adding two crossings, so the plat is usually larger than a hand-drawn one.
3. The conversion checks the plat's tb and linking numbers against the grid's.

<img src="figures/grid_conventions.svg" width="100%" alt="The Hopf link grid grid=0,0;2,0;2,2;0,2|1,1;3,1;3,3;1,3 drawn four ways. First, with X and O marks, columns and rows numbered from 1 and rows from the bottom: X = [2, 1, 4, 3], O = [4, 3, 2, 1]. Second, with the corners as dots, numbered from 0 with rows from the top, as the grid argument lists them. Third, as the Petkova–Schwartz atlas would list it, with the columns reversed and numbered from 0, rows from the bottom: X = [2, 3, 0, 1], O = [0, 1, 2, 3], with its NE and SW corners ringed. Fourth, the grid rotated 45 degrees counterclockwise into a front, whose NW corners become left cusps and SE corners right cusps; from_grid turns it into the plat n_strands = 4, crossings = 1,2,0,2,2,1. Arrows show each component running from X to O along columns, and the vertical segment is in front at each crossing">

*The Hopf link grid in the three numberings, and its front. The ringed corners become cusps.*

**Petkova–Schwartz atlas.** Grids from the Petkova–Schwartz atlas of arc index 10 (github.com/ipetkova/LegendrianAtlas, `layer1.csv`) use another convention: northeast and southwest corners become cusps, with columns and rows numbered from 0 and rows from the bottom.

- Read them with the columns reversed: `PlatDiagram.from_grid(X=X[::-1], O=O[::-1], one_based=False)`. This gives the same Legendrian.
- The grid (`pd.grid_diagram`) has the tb and signed r listed in the atlas. The plat has the same tb and |r|, since it orients each component its own way.
- See `tests/test_petkova_atlas.py`.

**Cyclic permutations.** Cyclically permuting the rows or the columns of a grid gives a Legendrian isotopic link ([Ozsváth, Szabó and Thurston](https://arxiv.org/abs/math/0611841), Lemma 4.3 and Proposition 4.4). Their grids follow the Petkova–Schwartz convention, and reversing the columns, which turns it into the code's, takes cyclic permutations to cyclic permutations. `tests/test_aug_category.py` uses this as a check.

## Mirrors

- **`reverse_front`** (formerly `mirror`, which still works) reverses the order of the front crossings. The new link is Legendrian isotopic to the old one, so it is **not** a mirror image, and its invariants are the same. What can change is what the code reads off the diagram:
  - the orientation of each component, and with it the sign of rot;
  - the relative [Maslov potentials](conventions.md#maslov-potentials) of a link's components, on which its gradings depend;
  - the number of augmentations, which depends on the generators and their degrees.

  *Why it is the same link.* The map is $(x, y, z) \mapsto (-x, -y, z)$, the rotation by 180° about the z-axis. In the rotationally symmetric model of the contact structure, all rotations about the z-axis are contactomorphisms, so this one is contact isotopic to the identity.
- **Ng's Legendrian mirror** is $(x, y, z) \mapsto (x, -y, -z)$, which flips the front upside down. It can be a different Legendrian knot. For a plat in $\mathbb{R}^3$, give it as `crossings` with each `c` replaced by `n_strands - 2 - c`.
