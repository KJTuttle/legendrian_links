# How the code computes LCH and augmentations: the trefoil, step by step

This handout follows one example, the right-handed trefoil of maximal Thurston–Bennequin number, through the
whole program. For every step it names the function that runs, what goes in, what comes out, and why. Every code
block below is real: it was run on this version of the code, and the outputs are copied from that run.

**What you should know first.** Legendrian knots in R^3, front and Lagrangian projections, Reeb chords, and the
Chekanov–Eliashberg DGA (Legendrian contact homology, LCH). [Etnyre and Ng's survey](https://arxiv.org/abs/1811.10966)
is a good reference, and the code follows its sign and `t` conventions.

**What you will learn.**

1. How a plat diagram is stored as line segments and crossings.
2. How the code finds Maslov potentials, gradings and holomorphic disks.
3. How the disks become the LCH differential, with signs and the base point variable `t`.
4. How augmentations are found by solving polynomial equations over Z/p.
5. How linearized and bilinearized homology are computed from an augmentation.

**Setting up.** From the root of the repository (Python 3.12 or later):

```
$ python3 -m venv .venv
$ source .venv/bin/activate
$ python -m pip install -e ".[dev]"
```

You can check every output in this handout by running it as a doctest:
`python -m doctest -o NORMALIZE_WHITESPACE docs/trefoil_walkthrough.md`.

---

## 0. The short version

All of the work below happens inside two calls:

```pycon
>>> import logging
>>> logging.disable(logging.CRITICAL)          # the code logs every step; silence it for this handout
>>> import legendrian_links as ll
>>> pd = ll.PlatDiagram(n_strands=4, front_crossings=[1, 1, 1])
>>> pd.set_lch(coeff_mod=2)
>>> pd.lch_dga.n_augs
5
>>> pd.lch_dga.lin_poly_list
[q + 2]

```

The trefoil has 5 augmentations to Z/2, and each has linearized Poincaré polynomial `q + 2`: its linearized
homology has dimension 1 in degree 1 and dimension 2 in degree 0. The rest of this handout opens up those two calls.

Here is the order in which the functions run. File names are under `src/legendrian_links/`.

| Step | Function | File | What it makes |
|---|---|---|---|
| 1 | `PlatDiagram._set_line_segments` | `plat_diagram.py` | the diagram as 28 line segments |
| 2 | `PlatDiagram._label_line_segments` | `plat_diagram.py` | orientation, component and base point |
| 3 | `PlatDiagram._set_chords` | `plat_diagram.py` | the 5 crossings (Reeb chords) |
| 4 | `PlatDiagram._set_knots`, `_set_linking_matrix` | `plat_diagram.py` | tb, rot, linking numbers |
| 5 | `PlatDiagram.assign_local_maslov_potentials` | `plat_diagram.py` | a Maslov potential on each segment |
| 6 | `PlatDiagram.set_disks_and_gradings` | `plat_diagram.py`, `front.py`, `disks.py` | the 10 rigid disks |
| 7 | `PlatDiagram.set_lch` | `plat_diagram.py`, `lch.py`, `generators.py` | the LCH differential |
| 8 | `DGA.__init__` | `algebra/dga.py` | the DGA, and its differential at `t = -1` |
| 9 | `DGA.set_aug_data` | `algebra/dga.py` | the polynomial equations for augmentations |
| 10 | `DGA.set_augmentations` → `polynomials.zero_set` | `algebra/dga.py`, `polynomials.py` | the augmentations |
| 11 | `DGA.set_all_bilin` | `algebra/dga.py`, `algebra/linear.py`, `algebra/complexes.py` | (bi)linearized homology |

Steps 1 to 6 run inside `PlatDiagram.__init__`. Steps 7 to 11 run inside `set_lch`.

---

## 1. The input: a plat diagram

A **plat** front with `n_strands = 4` starts with two left cusps, one joining heights 0 and 1 and one joining
heights 2 and 3, and ends with two right cusps joining the same pairs. In between, `front_crossings` lists the
crossings from left to right: the number `k` means that the strands at heights `k` and `k + 1` cross. Height 0 is
at the top.

So `front_crossings=[1, 1, 1]` is a front with three crossings between the middle two strands. That is the
standard front of the right-handed trefoil with tb = 1. The same diagram is `m3_1` in `src/legendrian_links/data/links.json`.

## 2. Step 1: `_set_line_segments`, from a front to a Lagrangian diagram

**Input:** `n_strands = 4`, `front_crossings = [1, 1, 1]`.
**Output:** `pd.line_segments`, a list of `LineSegment` objects (`front.py`), each running from `(x, y_left)` to
`(x + 1, y_right)`.

The code computes Legendrian contact homology from the Lagrangian projection obtained by Ng's *resolution* of the
front. Resolution leaves front crossings as crossings, smooths left cusps, and turns each right cusp into a small
loop with one extra crossing. So the list of crossings in the Lagrangian diagram is

```
lag_crossings = front_crossings + [one crossing for each right cusp] = [1, 1, 1] + [0, 2]
```

The right cusps sit at heights 0–1 and 2–3, which gives the crossings at heights 0 and 2. The diagram is cut into
columns `x = 0, 1, ..., 6`, and each column holds one segment per strand:

| Column `x` | What happens there |
|---|---|
| 0 | left cusps: each cusp is two segments, starting at height 0.5 or 2.5 |
| 1, 2, 3 | the three front crossings, between heights 1 and 2 |
| 4 | the crossing from the right cusp at heights 0–1 |
| 5 | the crossing from the right cusp at heights 2–3 |
| 6 | right cusps: segments ending at height 0.5 or 2.5 |

```pycon
>>> len(pd.line_segments)
28
>>> pd.max_x_left                              # the last column
6
>>> [ls.to_array() for ls in pd.line_segments if ls.x_left == 1]
[[[1, 0], [2, 0]], [[1, 1], [2, 2]], [[1, 2], [2, 1]], [[1, 3], [2, 3]]]

```

In column 1 the strands at heights 1 and 2 swap, and the other two run straight. Seven columns of four segments
give 28 segments.

![The trefoil after resolution](trefoil_lagrangian.svg)

*The 28 segments. Circles are the crossings `{1}` to `{5}`, named by their column. The gray numbers are Maslov
potentials (step 5), the green arrows show the orientation (step 2), and the red dot is the base point `t_0`.
Height 0 is at the top, as in the code.*

## 3. Step 2: `_label_line_segments`, orientation and components

**Input:** the unlabeled segments. **Output:** each segment gets `knot_label` (its component), `orientation`
(`'r'` for left to right, `'l'` for right to left) and, for one segment per component, `t_label = True`.

The code takes the first unlabeled segment, orients it `'r'`, and walks along the knot with
`_next_line_segment_and_orientation`, which turns around at each cusp. Every segment it reaches gets the same
`knot_label`. When unlabeled segments remain, it starts a new component. The first segment of each component gets
the base point.

```pycon
>>> pd.n_components
1
>>> [(ls.to_array(), ls.orientation) for ls in pd.line_segments if ls.t_label]
[([[0, 0.5], [1, 0]], 'r')]

```

The trefoil is one component, and its base point sits on the upper branch of the top left cusp. The code places
the base point at the right end of that segment, `x = 1`.

## 4. Step 3: `_set_chords`, the crossings

**Input:** the labeled segments. **Output:** `pd.chords`, a list of `Chord` objects (`front.py`). Each crossing of
the Lagrangian diagram is a Reeb chord, and each Reeb chord will be a generator of the DGA.

In each column the code looks for two adjacent segments that swap heights. The `top_line_segment` is the one that
starts higher (smaller `y`) at the left. The chord's `sign` is `+1` when the two strands point the same way and `-1`
otherwise; this is the crossing sign used for the writhe.

```pycon
>>> [(c.x, c.y, c.sign) for c in pd.chords]
[(1, 1, 1), (2, 1, 1), (3, 1, 1), (4, 0, -1), (5, 2, -1)]

```

Five crossings, named `{1}` to `{5}` by their column `x`.

## 5. Step 4: `_set_knots` and `_set_linking_matrix`, classical invariants

**Output:** `pd.knots`, one dictionary per component with `tb` and `rot`, and `pd.linking_matrix`.

* `tb` is the writhe of the Lagrangian diagram: the sum of the crossing signs, `1 + 1 + 1 - 1 - 1 = 1`.
* `rot` counts the cusps the knot passes, going along its orientation: `+1` for a left cusp passed going down and a
  right cusp passed going up, `-1` for the other two kinds. Then it halves the sum.

```pycon
>>> [(k['tb'], k['rot']) for k in pd.knots]
[(1, 0)]
>>> pd.linking_matrix
{(0, 0): 0}

```

## 6. Step 5: `assign_local_maslov_potentials`, gradings

**Output:** `ls.maslov_potential` on every segment, and `pd.knots[j]['maslov_mismatch']`.

A Maslov potential is an integer on each strand of the front that changes by 1 at each cusp: in the front, the upper
strand of a cusp has potential one more than the lower strand. The code walks around each component from its base
point, starting at 0, and adds or subtracts 1 at each cusp it passes. (At a right cusp the rule looks reversed in the
code, because resolution swaps the two strands at the extra crossing.) When it returns to the start, the potential is
off by `maslov_mismatch`, which is `-2 rot`. For the trefoil `rot = 0`, so the walk
closes up. Then `_normalize_maslov_parity` shifts a whole component by 1 if needed, so that the potential is even on
strands oriented left to right and odd on the others. The sign rules need this.

```pycon
>>> pd.knots[0]['maslov_mismatch']
0
>>> [(ls.to_array(), ls.maslov_potential) for ls in pd.line_segments if ls.x_left == 4]
[([[4, 0], [5, 1]], 0), ([[4, 1], [5, 0]], -1), ([[4, 2], [5, 2]], -1), ([[4, 3], [5, 3]], -2)]

```

The **grading of a crossing** is the potential of its top strand minus that of its bottom strand
(`LCHGenerator._set_grading`, `generators.py`). At crossing `{4}` the top strand `[[4, 0], [5, 1]]` has potential 0
and the bottom strand `[[4, 1], [5, 0]]` has potential -1, so `|{4}| = 1`. We will see all five gradings in step 7.

## 7. Step 6: `set_disks_and_gradings`, the holomorphic disks

This is the geometric heart of the program. A rigid holomorphic disk in the Lagrangian projection is an immersed
polygon whose corners are at crossings. At each corner the disk covers one of the four quadrants of the crossing.
A corner is **positive** when the disk covers the left or right quadrant, and **negative** when it covers the upper
or lower one. In `disks.py` each corner is named by the way it points (`DiskCorner.CORNER_TYPES`: `'l'` and `'r'`
are `+`, `'u'` and `'d'` are `-`).

Plat diagrams make these disks easy to list, because a disk crosses the diagram from left to right one column at a
time. The code uses four functions.

1. **`_set_composable_pairs`** lists pairs of chords that can be joined end to end. LCH does not use it; the RSFT
   part of the code (`rsft.py`) does. For the trefoil there are 25 pairs.

2. **`_set_plat_segments`** groups the segments of each column into a `PlatSegment` (`front.py`), together with the
   chord in that column, if any.

3. **`_set_disk_graph`** asks each column for its **disk segments** (`PlatSegment.get_disk_segments`). A disk
   segment is the slice of a possible disk inside one column: a top boundary strand, a bottom boundary strand, and
   possibly a corner at that column's crossing. The corner's letter is the direction in which the corner points. In
   a column with a crossing, the disk can start at the crossing (`'l'`, the corner points left), end at it (`'r'`,
   points right), pass above it so that the crossing is a corner of its bottom boundary (`'d'`, points down), or pass
   below it (`'u'`, points up). "Above" means smaller `y`, which is higher in the figure. Column 0 contributes one
   slice per left cusp, and column 6 one per right cusp. These slices are the vertices of a directed graph, `DiskSegmentGraph` (`disks.py`).
   `compute_edges` joins slice `i` to slice `j` when `j` is in the next column and its left ends match `i`'s right
   ends.

4. **`_set_disks`** calls `DiskSegmentGraph.compute_disks`. A disk is a path in this graph that starts at a cusp in
   column 0 or at an `'l'` corner, and ends at a cusp in column 6 or at an `'r'` corner
   (`vertex_is_initial` and `vertex_is_terminal`).

```pycon
>>> len(pd.composable_pairs)
25
>>> len(pd.plat_segments)
7
>>> len(pd.disk_graph.vertices), len(pd.disk_graph.edges)
(49, 55)
>>> len(pd.disks)
10

```

Here are the 10 disks. `Disk._set_disk_corners` lists the corners counterclockwise around the boundary: the bottom
boundary from left to right (the `'l'` and `'d'` corners), then the top boundary from right to left (`'u'` and
`'r'`).

```pycon
>>> for k, d in enumerate(pd.disks):
...     print(k, d.is_lch(), [(c.corner, c.chord.x) for c in d.disk_corners])
0 True [('d', 3), ('r', 4)]
1 True [('d', 1), ('r', 4)]
2 True [('d', 1), ('d', 2), ('d', 3), ('r', 4)]
3 True [('r', 5), ('u', 3)]
4 True [('r', 5), ('u', 1)]
5 True [('r', 5), ('u', 3), ('u', 2), ('u', 1)]
6 False [('l', 1), ('r', 2)]
7 False [('l', 2), ('r', 3)]
8 True [('l', 4)]
9 True [('l', 5)]

```

`Disk.is_lch` is `True` when the disk has exactly one positive corner. Those 8 disks are the ones LCH counts.
Disks 6 and 7 are the thin bigons between neighboring crossings `{1}–{2}` and `{2}–{3}`. They have two positive
corners, so LCH skips them. The RSFT code goes through every disk, these two included.

Disks 8 and 9 are the small loops that resolution created at the right cusps: one positive corner and nothing else.
Disks 0, 1 and 2 start at the top left cusp, run along the top of the diagram and end at an `'r'` corner at `{4}`.
Disks 3, 4 and 5 start at the bottom left cusp and end at `{5}`.

## 8. Step 7: `set_lch`, the LCH differential

`set_lch` (`plat_diagram.py`) calls five methods from `lch.py`, in this order:

1. **`_set_lch_grading_mod`** sets `pd.lch_grading_mod = 0`: the DGA is graded by Z.
2. **`_set_t_variables`** makes one commuting variable `t_j` per component, with grading `|t_j| = -2 rot`.
3. **`_set_lch_generators`** makes one `LCHGenerator` (`generators.py`) per chord, with a non-commuting sympy
   symbol `{x}` and the grading from step 5.
4. **`_set_handle_generators`** makes the internal generators of 1-handles. The trefoil has no 1-handles, so there
   are none.
5. **`_set_lch_dga`** turns each LCH disk into a term of the differential and builds the `DGA`.

```pycon
>>> pd.t_symbols, pd.t_gradings
([t_0], {t_0: 0})
>>> [(g.symbol, g.grading) for g in pd.lch_generators]
[({1}, 0), ({2}, 0), ({3}, 0), ({4}, 1), ({5}, 1)]
>>> pd.handle_generators
{}

```

So the generators are `{1}, {2}, {3}` in degree 0 and `{4}, {5}` in degree 1.

**From a disk to a term.** For each LCH disk, `_set_lch_dga` adds

```
d(positive corner) += sign × t-monomial × (product of the negative corners, counterclockwise)
```

* `get_lch_word` returns the positive chord and the negative corners, read counterclockwise starting just after
  the positive corner.
* `get_lch_disk_orientation` returns the sign. It is the product of the signs of the corners
  (`DiskCorner.set_lch_orientation`). A corner's sign is `+1` when the two strands at the crossing point in opposite
  directions. When they point the same way, some corners get `-1`: the `'r'` and `'d'` corners if both strands point
  right, and the `'l'` and `'u'` corners if both point left. At `{1}`, `{2}` and `{3}` both strands point left, so
  `'u'` corners there have sign `-1`.
* `get_lch_disk_t_monomial` returns `t_j^n`, where `n` counts how often the counterclockwise boundary of the disk
  passes the base point of component `j`: `+1` along the knot's orientation and `-1` against it. Disks 0, 1 and 2
  run right to left along the top of the top left cusp, which is the base point's segment. That segment points
  right, so these disks pass the base point against the orientation, and each gets `t_0^-1`.

```pycon
>>> for d in pd.disks:
...     if d.is_lch():
...         pos, neg = pd.get_lch_word(d)
...         print(pos.x, neg, pd.get_lch_disk_orientation(d), pd.get_lch_disk_t_monomial(d))
4 [{3}] 1 1/t_0
4 [{1}] 1 1/t_0
4 [{1}, {2}, {3}] 1 1/t_0
5 [{3}] -1 1
5 [{1}] -1 1
5 [{3}, {2}, {1}] -1 1
4 [] 1 1
5 [] 1 1

```

Adding these up gives the differential. To see the signs, build the DGA over the integers (`coeff_mod=0`). The
`lazy_augs` and `lazy_bilin` options stop the DGA from searching for augmentations, which needs a finite field.

```pycon
>>> pd.set_lch(coeff_mod=0, lazy_augs=True, lazy_bilin=True)
>>> for g, d in pd.lch_dga.differentials.items():
...     print(g, '->', d)
{1} -> 0
{2} -> 0
{3} -> 0
{4} -> 1 + {1}/t_0 + {1}*{2}*{3}/t_0 + {3}/t_0
{5} -> 1 - {1} - {3} - {3}*{2}*{1}
>>> pd.lch_dga.check_d_squared()               # generators with d(d(g)) != 0
[]

```

Notice that the products keep their order: `{1}*{2}*{3}` and `{3}*{2}*{1}` are different, because the DGA is
non-commutative. `check_d_squared` applies the Leibniz rule (`DGA.apply_differential`) to each `d(g)`. Here
`d^2 = 0` holds trivially, since the degree-0 generators have zero differential.

## 9. Step 8: `DGA.__init__`, setting `t = -1` and choosing coefficients

The last thing `_set_lch_dga` does is build a `DGA` (`algebra/dga.py`) with

* `gradings`: the dictionary of gradings above,
* `differentials`: one `Differential` (`algebra/linear.py`) per generator,
* `coeff_mod`: the coefficients Z/p (`0` means the integers),
* `coefficient_subs = {t_0: -1}`, and `coefficient_gradings = {t_0: 0}`.

`DGA.__init__` stores the differential as it is and also a copy with `t_0 = -1` substituted, in
`specialized_differentials`. Augmentations and (bi)linearized homology use the specialized copy. Why `-1`? An
augmentation is defined on `t` too, and Leverson ([arXiv:1403.4982](https://arxiv.org/abs/1403.4982),
Theorem 3.1) proved that a Z-graded augmentation of a knot to a field must send `t` to `-1`. Mod 2, `-1 = 1`, so the
choice matters only for odd primes. The README's "t variables" section says more, including what this misses for
links.

`Differential` also reduces every coefficient mod `p` (`Differential._reduce_mod`). Compare Z, Z/2 and Z/3:

```pycon
>>> for p in (0, 2, 3):
...     pd.set_lch(coeff_mod=p, lazy_augs=True, lazy_bilin=True)
...     print(p, pd.lch_dga.specialized_differentials[pd.lch_generators[3].symbol])
0 1 - {1} - {1}*{2}*{3} - {3}
2 1 + {1} + {1}*{2}*{3} + {3}
3 1 + 2*{1} + 2*{1}*{2}*{3} + 2*{3}

```

## 10. Step 9: `set_aug_data`, augmentations as polynomial equations

An **augmentation** to Z/p is an algebra map `ε` from the DGA to Z/p with `ε ∘ d = 0`. We look for *graded*
augmentations, which vanish on generators of nonzero degree. So `ε` is determined by its values on the degree-0
generators `{1}, {2}, {3}`, and `ε ∘ d = 0` needs checking only on degree-1 generators, since `d` lowers degree by 1
and `ε` is zero away from degree 0.

`set_aug_data` turns this into polynomial equations:

1. Take the specialized differentials of the degree-1 generators: `d{4}` and `d{5}`.
2. Set every generator of nonzero degree to 0.
3. Replace the non-commuting symbols by commuting ones, because Z/p is commutative: `ε(xy) = ε(x)ε(y)`.
4. Remove repeated polynomials and zeros.

```pycon
>>> pd.set_lch(coeff_mod=2, lazy_augs=True, lazy_bilin=True)
>>> dga = pd.lch_dga
>>> dga.set_aug_data()
>>> list(dga.aug_symbols_to_comm_symbols)      # the unknowns
[{1}, {2}, {3}]
>>> dga.aug_polys
[{1}*{2}*{3} + {1} + {3} + 1]

```

Once the symbols commute, `{1}*{2}*{3}` and `{3}*{2}*{1}` are the same, so `d{4}` and `d{5}` give the same
polynomial, and one equation is left:

```
ε(d{4}) = 1 + x1 + x3 + x1 x2 x3 = 0   over Z/2.
```

## 11. Step 10: `set_augmentations`, solving the equations

`set_augmentations` calls `polynomials.zero_set(polys, symbols, modulus)`, which returns every solution. (It can
instead call `batch_zero_set`, which adds equations a few at a time, or `filtered_zero_set`, which goes by
filtration level. All three give the same answer.)

`zero_set` is a **depth-first search**. Each node of the search tree is a `SolutionSearchNode` holding the
polynomials and the values chosen so far. `SolutionSearchNode.run` does four things:

1. **Substitute** the values chosen so far into the polynomials (`_apply_subs`).
2. **Mark free unknowns** (`_cleanup_subs_and_symbols`): an unknown that no longer appears in any polynomial is
   **free** (`UNSET_VAR`, which is `None`), because any value works.
3. **Simplify** (`_update_subs_and_polys`), repeating while it makes progress:
   * `_manually_reduce_polys` deletes zero polynomials, gives up if a polynomial is a nonzero constant (no
     solution), and solves every *affine* equation `a·g + r = 0` with `a` invertible as `g = -a⁻¹ r`;
   * `_simplify_polys` tries to replace the polynomials by a smaller Gröbner basis (`ring_ideal_basis`);
   * free unknowns are marked again.
4. **Branch** (`_set_spawn`): if unknowns are still undetermined, pick the one in the most monomials (ties go to
   the first in the list of symbols) and make one child node for each value in Z/p.

A node with no polynomials left is a solution. Free unknowns stay `None`, so one solution can stand for many
augmentations. This is the **compressed** form.

Here is the search tree for the trefoil over Z/2. (Mod 2, `-1 = 1`.)

```
root: 1 + x1 + x3 + x1 x2 x3 = 0         nothing to solve; branch on x1 (it ties with x3 and comes first)
├── x1 = 0:  1 + x3 = 0                  affine, so x3 = 1; no polynomials left, so x2 is free
│            → solution {x1: 0, x2: None, x3: 1}                         (2 augmentations)
└── x1 = 1:  x3 + x2 x3 = 0              nothing to solve; branch on x3 (2 monomials, x2 has 1)
    ├── x3 = 0:  0 = 0                   x2 is free
    │            → solution {x1: 1, x2: None, x3: 0}                     (2 augmentations)
    └── x3 = 1:  1 + x2 = 0              x2 = 1
                 → solution {x1: 1, x2: 1, x3: 1}                        (1 augmentation)
```

```pycon
>>> dga.set_augmentations(decompress=False)
>>> dga.augmentations_compressed
[{{1}: 0, {2}: None, {3}: 1}, {{3}: 0, {1}: 1, {2}: None}, {{3}: 1, {1}: 1, {2}: 1}]
>>> dga.n_augs                                 # each None counts 2 ways
5

```

`decompress_augmentations` calls `polynomials.expand_zero_set_from_unset`, which replaces each `None` by every
element of Z/p in turn. The result is a list of dictionaries from the original (non-commuting) generators to Z/p:

```pycon
>>> dga.decompress_augmentations()
>>> for aug in dga.augmentations:
...     print({str(g): aug[g] for g in sorted(aug, key=str)})
{'{1}': 0, '{2}': 1, '{3}': 1}
{'{1}': 0, '{2}': 0, '{3}': 1}
{'{1}': 1, '{2}': 1, '{3}': 0}
{'{1}': 1, '{2}': 0, '{3}': 0}
{'{1}': 1, '{2}': 1, '{3}': 1}

```

Check one by hand: for the last, `1 + 1 + 1 + 1·1·1 = 4 = 0` mod 2. You can check that the other 3 assignments of
`x1, x2, x3` are not solutions.

## 12. Step 11: `set_all_bilin`, linearized and bilinearized homology

Given two augmentations `ε1` and `ε2`, the **bilinearized differential** keeps only the part of `d` that is linear
in the generators. Each monomial `x_1 x_2 ... x_n` in `d(g)` becomes

```
Σ_i  ε1(x_1 ... x_{i-1}) · x_i · ε2(x_{i+1} ... x_n),
```

and constants are dropped. This is `Differential.bilinearize` (`algebra/linear.py`), which `DGA.get_bilin_differential`
calls on each specialized differential. When `ε1 = ε2` this is the linearized differential.

Take the first augmentation, `ε = (x1, x2, x3) = (0, 1, 1)`, and `d{4} = 1 + {1} + {3} + {1}{2}{3}` over Z/2. The
constant 1 goes. `{1}` and `{3}` stay. The cubic term gives `{1}·ε({2})ε({3}) + ε({1})·{2}·ε({3}) + ε({1})ε({2})·{3}
= {1} + 0 + 0`. So the linear part is `{1} + {3} + {1} = {3}`.

```pycon
>>> aug = dga.augmentations[0]
>>> for g, d in dga.get_bilin_differential(aug, aug).items():
...     print(g, '->', d)
{1} -> 0
{2} -> 0
{3} -> 0
{4} -> {3}
{5} -> {3}

```

A `ChainComplex` (`algebra/complexes.py`) built from this linear differential shows the homology. For each degree
`i`, `ChainComplex._set_matrix_cx` uses `LinearMap` to write `d` from degree `i` to degree `i - 1` as a matrix over
Z/p: its columns are the degree-`i` generators, sorted by name, and its rows the degree-`(i - 1)` generators. Here
`d` from degree 1 to degree 0 has columns `{4}, {5}` and rows `{1}, {2}, {3}`:

```pycon
>>> from legendrian_links.algebra.complexes import ChainComplex
>>> cx = ChainComplex(gradings=dga.gradings, differentials=dga.get_bilin_differential(aug, aug), coeff_mod=2)
>>> cx.matrix_cx.ranks
{0: 3, 1: 2}
>>> cx.matrix_cx.differentials[1].values.tolist()
[[0, 0], [0, 0], [1, 1]]

```

The matrix has rank 1. So in degree 1 the kernel has dimension 2 - 1 = 1, and in degree 0 the homology has
dimension 3 - 1 = 2. `MatrixChainComplex.poincare_poly` puts this together as `Σ_i dim H_i · q^i`:

```pycon
>>> cx.poincare_poly()
q + 2

```

(The variable is `q`, not `t`, so that it is not confused with the base point variable `t_0`.)

`set_all_bilin` gets the same polynomial from `DGA.bilin_poincare_poly`, which skips the sympy expressions. It keeps
each differential as a list of words (`DGA.differential_words`: `d{4}` is `1 + {1} + {3} + {1}{2}{3}`, so its words
are `({1},)`, `({3},)` and `({1}, {2}, {3})`), applies the formula above with integers, and finds the ranks by sparse
elimination (`complexes.sparse_poincare_poly`):

```pycon
>>> dga.bilin_poincare_poly(aug, aug)
q + 2

```

`set_all_bilin` does this for every ordered pair of augmentations, 5 × 5 = 25 pairs, and stores the results in
`dga.bilin_polys[(i, j)]`. The linearized polynomials are the ones with `i = j`.

```pycon
>>> dga.set_all_bilin()
>>> dga.lin_poly_list, dga.bilin_poly_list
([q + 2], [1, q + 2])
>>> dga.bilin_polys[(0, 0)], dga.bilin_polys[(0, 1)]
(q + 2, 1)

```

Every linearized polynomial is `q + 2`, the known value for this trefoil. Two different augmentations give
bilinearized polynomial `1`. For example, for `(ε1, ε2) = (aug 0, aug 1)` the differential has rank 2, which leaves
one generator of homology, in degree 0:

```pycon
>>> for g, d in dga.get_bilin_differential(dga.augmentations[0], dga.augmentations[1]).items():
...     print(g, '->', d)
{1} -> 0
{2} -> 0
{3} -> 0
{4} -> {1} + {3}
{5} -> {3}

```

## 13. The same computation over Z/3

Nothing changes until step 8, where the coefficients become Z/3. With `t_0 = -1` both `d{4}` and `d{5}` still give
the same equation, `1 + 2x1 + 2x3 + 2x1x2x3 = 0`, and the search now branches three ways.

```pycon
>>> pd.set_lch(coeff_mod=3)
>>> pd.lch_dga.aug_polys
[2*{1}*{2}*{3} + 2*{1} + 2*{3} + 1]
>>> pd.lch_dga.augmentations_compressed
[{{1}: 0, {2}: None, {3}: 1}, {{3}: 0, {1}: 1, {2}: None}, {{3}: 1, {1}: 1, {2}: 2}, {{3}: 2, {1}: 1, {2}: 2}, {{3}: 1, {1}: 2, {2}: 2}, {{3}: 2, {1}: 2, {2}: 0}]
>>> pd.lch_dga.n_augs, pd.lch_dga.lin_poly_list
(10, [q + 2])

```

Two of the six solutions have a free unknown, so there are 3 + 3 + 1 + 1 + 1 + 1 = 10 augmentations, and each still
has linearized polynomial `q + 2`.

**What `t = 1` would have done.** At `t_0 = 1`, `d{4}` becomes `1 + {1} + {3} + {1}{2}{3}` while `d{5}` is
`1 - {1} - {3} - {3}{2}{1}`. After the symbols commute, the two equations add up to `2 = 0`, which has no solution
mod 3. You can see this by building a DGA from the same differentials with `coefficient_subs={t_0: 1}`:

```pycon
>>> from legendrian_links import algebra
>>> dga3 = pd.lch_dga
>>> at_1 = algebra.DGA(gradings=dga3.gradings, differentials=dga3.differentials, coeff_mod=3,
...                    coefficient_subs={pd.t_symbols[0]: 1}, lazy_bilin=True)
>>> at_1.aug_polys
[{1}*{2}*{3} + {1} + {3} + 1, 2*{1}*{2}*{3} + 2*{1} + 2*{3} + 1]
>>> at_1.n_augs
0

```

## 14. Exercises

1. **By hand.** Using the differential in step 7, list all 8 maps `{1}, {2}, {3} → Z/2` and check which 5 are
   augmentations.
2. **The trefoil over Z/5.** Run `pd.set_lch(coeff_mod=5)`. How many augmentations do you get? The counts over Z/2
   and Z/3 were 5 and 10. Guess a formula in `p`, and check it against the result.
3. **Disk 2.** Draw disk 2 from step 6 on the figure: it has corners `'d'` at `{1}`, `{2}`, `{3}` and `'r'` at
   `{4}`. Which line segments form its top and bottom boundary?
4. **Move the base point.** The base point is on the first segment the code finds. Read
   `get_lch_disk_t_monomial` and explain why disks 3, 4 and 5 get no power of `t_0`.
5. **The figure eight knot.** The knot `4_1` in `src/legendrian_links/data/links.json` is
   `PlatDiagram(n_strands=4, front_crossings=[1, 2, 2, 0, 0, 1, 1])`, with tb = -3. Repeat sections 0 and 13 for
   it. Over Z/2 the code finds 2 augmentations, each with linearized polynomial `2q + 1/q`. How many generators
   does it have in each degree?

## 15. Summary: inputs and outputs of each step for the trefoil

| Step | Function | Input | Output for the trefoil |
|---|---|---|---|
| 1 | `_set_line_segments` | `n_strands=4`, `front_crossings=[1, 1, 1]` | 28 segments in columns 0–6; crossings at heights `[1, 1, 1, 0, 2]` |
| 2 | `_label_line_segments` | segments | 1 component; base point on `[[0, 0.5], [1, 0]]` |
| 3 | `_set_chords` | labeled segments | chords `{1}`–`{5}`, signs `+, +, +, -, -` |
| 4 | `_set_knots` | chords, cusps | tb = 1, rot = 0 |
| 5 | `assign_local_maslov_potentials` | segments, base point | potentials 0, -1, -1, -2 on the four strands at `x = 4`; mismatch 0 |
| 6 | `set_disks_and_gradings` | columns, chords | 49 disk segments, 55 edges, 10 disks, 8 with one positive corner |
| 7 | `set_lch` | disks, potentials | `\|{1}\| = \|{2}\| = \|{3}\| = 0`, `\|{4}\| = \|{5}\| = 1`; `d{4} = 1 + t⁻¹({1} + {3} + {1}{2}{3})`, `d{5} = 1 - {1} - {3} - {3}{2}{1}` |
| 8 | `DGA.__init__` | differentials, `t_0 = -1`, Z/p | `d{4} = 1 - {1} - {3} - {1}{2}{3}` over Z |
| 9 | `set_aug_data` | degree-1 differentials | one equation: `1 + x1 + x3 + x1x2x3 = 0` (Z/2) |
| 10 | `set_augmentations` | equations | 3 compressed solutions, 5 augmentations (Z/2); 6 and 10 (Z/3) |
| 11 | `set_all_bilin` | augmentations | linearized `q + 2` for every augmentation; bilinearized `1` for different pairs |
