# Comparing Legendrian knots

[Documentation](../README.md) · [How the code works](../code_explanation.md) · Previous: [Diagrams, gradings and disks](diagrams.md) · Next: [Transverse knots and links](transverse.md)

This page builds on [grids](diagrams.md#26-grid-diagrams-as-input), and nothing later depends on it. Only [Comparing two links](#comparing-two-links) also uses [augmentations](augmentations.md#6-augmentations) and [linearized homology](linearized_homology.md#7-linearized-and-bilinearized-homology). Papers that the text names without a link are in the [references](reference.md#15-references).

- [2.7 Comparing Legendrian knots by grid moves](#27-comparing-legendrian-knots-by-grid-moves)
- [2.8 Testing for a trivial symmetry group](#28-testing-for-a-trivial-symmetry-group)
- [2.11 The moves behind an answer, step by step](#211-the-moves-behind-an-answer-step-by-step)

**Papers with short names on this page:**

| Short name | Paper |
|---|---|
| DS | I. Dynnikov and V. Shastin, *Distinguishing Legendrian knots with trivial orientation-preserving symmetry group*, [arXiv:1810.06460v4](https://arxiv.org/abs/1810.06460v4) |
| NT | L. Ng and D. Thurston, *Grid diagrams, braids, and contact geometry*, [arXiv:0812.3665v2](https://arxiv.org/abs/0812.3665v2) |
| NRSSZ | L. Ng, D. Rutherford, V. Shende, S. Sivek and E. Zaslow, *Augmentations are sheaves*, [arXiv:1502.04939v3](https://arxiv.org/abs/1502.04939v3) |
| Ng | L. Ng, *Computable Legendrian invariants*, [arXiv:math/0011265v2](https://arxiv.org/abs/math/0011265v2) |
| BM2 | J. Birman and W. Menasco, *A note on closed 3-braids*, [arXiv:0802.1072v2](https://arxiv.org/abs/0802.1072v2) |

The examples on this page share one Python session. It starts with these lines, which also switch off the log
messages:

```pycon
>>> import logging
>>> logging.disable(logging.CRITICAL)
>>> import legendrian_links as ll
>>> from legendrian_links.transverse import Braid, compare_transverse_knots, decide_stabilization
>>> from legendrian_links.transverse_links import compare_transverse_links
>>> k4_1_plat = ll.PlatDiagram(4, [1, 2, 2, 0, 0, 1, 1])    # the figure eight knot

```

## 2.7 Comparing Legendrian knots by grid moves

`grid_equivalence.compare_legendrian_knots` takes two knots, given by grids or by plats, and answers `'same'`,
`'different'` or `'undecided'` for their Legendrian knots. It follows Dynnikov and Shastin,
[arXiv:1810.06460v4](https://arxiv.org/abs/1810.06460v4), called DS on this page. Grids are written as `X` and `O`,
as in [section 2.6](diagrams.md#26-grid-diagrams-as-input). The moves are in `grid_moves.py`.

### Two knots from one grid

Turning a grid $`R`$ counterclockwise gives the front of [section 2.6](diagrams.md#26-grid-diagrams-as-input). Its knot is
$`L_+(R)`$. Turning $`R`$ clockwise gives a knot $`L_-(R)`$ that is Legendrian for the mirror image of the standard
contact structure (DS, p. 8). The front of the grid with its columns in reverse order is the mirror image of
$`L_-(R)`$, so two grids have the same $`L_-`$ exactly when their column reversals have the same $`L_+`$.

### The moves of grids

Grids are taken up to translation, that is up to cyclic permutations of the columns and of the rows.

- An *exchange move* (DS, Definition 4.2) moves an edge to a free place, across a rectangle of the torus that contains
  no other corner of the grid. It keeps the size of the grid, $`L_+`$ and $`L_-`$. `exchange_moves` lists the simplest
  ones: two neighboring columns with corners in rows $`\{a, b\}`$ and $`\{c, d\}`$ are swapped when the four rows are
  different and $`c, d`$ lie in the same one of the two arcs into which $`a, b`$ cut the circle of rows. The last column
  is a neighbor of the first, and the same holds for rows. Every exchange move is a chain of such swaps, up to
  translation (Dynnikov, [arXiv:1911.11806v1](https://arxiv.org/abs/1911.11806v1), start of the proof of Proposition
  5.4).
- The *exchange class* of a grid is everything that exchange moves reach from it. It is finite. `exchange_class`
  returns all of it, or raises `TooManyGrids` at its limit.
- A *stabilization* (DS, Definition 4.3) replaces a corner by the three other corners of a small new square, so the
  size grows by one. It is of type I if the empty corner of the square is the northeast or the southwest one, and of
  type II if it is the northwest or the southeast one. Type I keeps $`L_+`$, and type II keeps $`L_-`$. `stabilize`
  makes one at the X of a column.

**The two theorems**, for grids $`R_1`$ and $`R_2`$ of knots:

- *Theorem 4.1* (Ozsváth, Szabó and Thurston, [arXiv:math/0611841](https://arxiv.org/abs/math/0611841)):
  $`L_+(R_1) = L_+(R_2)`$ if and only if exchange moves and stabilizations and destabilizations of type I lead from
  $`R_1`$ to $`R_2`$. The same holds for $`L_-`$ with type II.
- *Theorem 4.2*: if the orientation-preserving symmetry group of the knot is trivial, then
  $`L_+(R_1) = L_+(R_2)`$ and $`L_-(R_1) = L_-(R_2)`$ together hold if and only if exchange moves alone lead from
  $`R_1`$ to $`R_2`$. The group is trivial if every diffeomorphism of $`S^3`$ that keeps the orientations of $`S^3`$ and
  of the knot is isotopic to the identity through such diffeomorphisms (Definition 3.1).

### The rules

A *link* of type I between two grids is a number of type I stabilizations of each (or none) that lie in
one exchange class. By Theorem 4.1 it proves that $`L_+`$ is the same. A link of type II does this for $`L_-`$. Links can
be chained.

1. If tb or rot differ, the answer is `'different'`.
2. If a chain of type I links joins the two grids, it is `'same'`.
3. Suppose that the caller says that the symmetry group is trivial (section 2.8 is about how to find out), and that
   there are grids $`A`$ and $`B`$ such that chains of type I links join the first grid to $`A`$ and the second to
   $`B`$, a chain of type II links joins $`A`$ to $`B`$, and the complete exchange class of $`A`$ does not contain
   $`B`$. Then the answer is `'different'`: if the knots were the same, $`A`$ and $`B`$ would agree in both $`L_+`$ and
   $`L_-`$, and Theorem 4.2 would put $`B`$ in the exchange class of $`A`$. In the simplest case $`A`$ and $`B`$ are the
   two given grids. Others can come from the argument `through`, or be found by the program (see below).
4. Otherwise it is `'undecided'`. This does not mean that the knots are the same or hard to tell apart.

Two knots of type $`9_{45}`$ with the same tb and rot are different (DS, Proposition 7.4), and the symmetry group of
$`9_{45}`$ is trivial (Sakuma; see DS, Proposition 6.1). The certificate holds the links and the size of the exchange
class of $`A`$:

```pycon
>>> from legendrian_links.grid_diagrams import GridDiagram
>>> from legendrian_links.grid_equivalence import check_certificate, compare_legendrian_knots
>>> k9_45_1 = GridDiagram.from_xo([2, 8, 9, 3, 5, 4, 6, 7, 1], [9, 1, 4, 7, 2, 8, 3, 5, 6])
>>> k9_45_2 = GridDiagram.from_xo([5, 8, 9, 4, 6, 1, 7, 2, 3], [9, 2, 7, 8, 3, 5, 4, 6, 1])
>>> [(k.tb(), k.rot()) for k in (k9_45_1, k9_45_2)]
[([-10], [1]), ([-10], [1])]
>>> comparison = compare_legendrian_knots(k9_45_1, k9_45_2, trivial_symmetry=True)
>>> comparison.answer, comparison.reason.name, comparison.certificate.exchange_class_size
('different', 'THEOREM_4_2', 1)
>>> [(l.type, len(l.stabilizations_1), len(l.stabilizations_2)) for l in comparison.certificate.a_to_b]
[('II', 1, 1)]
>>> check_certificate(k9_45_1, k9_45_2, comparison)
True

```

### Why the assumption is needed

The figure eight knot below and its reverse are joined by a link of type I and by one
of type II, each with one stabilization, and neither grid lies in the exchange class of the other. So they are the same
Legendrian knot, and the symmetry group of $`4_1`$ cannot be trivial. If the search for links of type I were cut short
here, rule 3 with a wrong claim about the symmetry group would give a wrong `'different'`. `compare_legendrian_knots`
does not check the claim. It always looks for `'same'` first:

```pycon
>>> from legendrian_links.grid_equivalence import XO, exchange_class, find_link, normal_form
>>> k4_1 = XO((6, 1, 4, 5, 3, 2), (3, 5, 6, 2, 1, 4))
>>> k4_1_reverse = XO(k4_1.O, k4_1.X)
>>> [find_link(k4_1, k4_1_reverse, link_type, stabilizations=1).outcome for link_type in ('I', 'II')]
['found', 'found']
>>> normal_form(*k4_1_reverse) in exchange_class(*k4_1)
False
>>> compare_legendrian_knots(GridDiagram.from_xo(*k4_1), GridDiagram.from_xo(*k4_1_reverse)).answer
'same'

```

### The search

`find_link` looks for one link.

- Exchange moves keep the size, tb and rot of $`L_+`$ and of $`L_-`$. So both sides are stabilized to the same size, and
  only choices of corners for which the rotation numbers agree are tried. All of these are tried, those that use both
  corners evenly first.
- The stabilizations are always made at the X of the first column. This affects only what the search finds, never
  whether a link that it finds is right.
- It then looks for a path of swaps from both ends at once, always growing the side with the smaller frontier. It ends
  when the two sides meet, when one side has no new grids, which proves that there is no path, or when the two sides
  have seen `max_grids` grids.
- A grid is stored up to translation as the bytes $`o_1 - x_1, x_2 - x_1, o_2 - x_2, \ldots, x_1 - x_n`$ mod $`n`$, in
  the least of the $`n`$ rotations by two bytes. So grids are limited to size 255.

The comparison tries links with no stabilizations first, then with one, and so on up to `max_stabilizations` on the
larger grid. If a limit was reached and rules 1 to 3 do not decide, the answer is `'undecided'` with the reason
`LIMIT_REACHED`.

### Plats, and making a grid smaller

A plat is converted to a grid with `to_grid` ([section 2.6](diagrams.md#26-grid-diagrams-as-input)), and tb and rot are
compared. The grid is often larger than needed, and large grids have large exchange classes. So `reduce_grid` makes it
smaller:

- It goes through the exchange class breadth first and looks for a grid that is the stabilization of type I of a smaller
  one at an X. Such a grid has an O with an X directly above or below it in its column and an X directly to its right or
  left in its row, where the last row is next to the first and the same for columns. The empty corner is on the side of
  the two X's, and the type is I if this is the northeast or the southwest corner (`destabilizations`).
- To undo the stabilization, the column and the row of that O are removed, and the X of the neighboring column is put
  in the row of the other X. Then the search goes on from the smaller grid.
- It ends when a complete exchange class has no such grid, or at `max_grids` in one class. The comparison then goes on
  with the grid it reached, and the limit counts for the reason of an `'undecided'`.

The size reached can depend on the order of the search, and a smaller grid of the same knot can exist. Each step is a
link of type I with no stabilization of the larger grid and one of the smaller. These links come first in the chains, so
a certificate starts at the converted grid:

```pycon
>>> from legendrian_links.grid_equivalence import reduce_grid
>>> X, O = k4_1_plat.to_grid().to_xo()
>>> smaller = reduce_grid(XO(tuple(X), tuple(O)))
>>> len(X), len(smaller.grid.X), [(l.type, len(l.stabilizations_1), len(l.stabilizations_2)) for l in smaller.links]
(7, 6, [('I', 0, 1)])

```

A grid given as a `GridDiagram` is not made smaller.

### Helper grids found by the program

A plat keeps only $`L_+`$. Its grid has the right $`L_+`$, but $`L_-`$ depends on
how the grid was made. So rule 3 often needs other grids with the same $`L_+`$, and the argument `find_steps` lets the
program look for them.

- A *step* of type I from a grid stabilizes the X of column 1 with an empty corner of the type, goes through the whole
  exchange class of the result, and undoes stabilizations of type I at an X wherever one of its grids allows it. This is
  done for both corners. Each new grid is joined to the old one by a link with one stabilization on each side. Steps of
  type II are the same with the other two corners.
- Grids of one exchange class are identified, and one of each class is kept. The next round takes a step from every class
  found so far. An exchange class above `max_grids` is left out with all its links, and then an `'undecided'` has the
  reason `LIMIT_REACHED`.

With `find_steps` $`= k > 0`$ the rules come in this order:

1. tb and rot;
2. `'same'` by the links between the given grids;
3. `'same'` by up to $`k`$ rounds of steps of type I from both knots, if they reach a common class;
4. only then `'different'` by rule 3 above: first by the links between the given grids, then by up to $`k`$ steps of type
   II from a grid $`A`$ to a grid $`B`$ that the steps of type I reached from the first and from the second knot.

So with `find_steps` $`= k`$ a `'different'` by Theorem 4.2 comes only after $`k`$ rounds found no `'same'`. This does
not check the claim about the symmetry group. The steps start from the two knots and from the grids of `through` that links
join to them.

The two plats below are of type $`9_{42}`$, whose symmetry group is trivial (DS, Proposition 6.1). They are a knot and
its Legendrian mirror, which are different (DS, Proposition 7.1):

```pycon
>>> k9_42 = ll.PlatDiagram(8, [1, 2, 3, 4, 2, 3, 5, 6, 0, 4, 1, 3, 0, 6, 4, 1, 0, 6, 5, 3, 2, 4, 3, 2, 1],
...                        lazy_disks=True)
>>> k9_42_mirror = ll.PlatDiagram(8, [1, 2, 3, 4, 5, 6, 4, 5, 6, 2, 5, 3, 6, 0, 5, 2, 6, 5, 4, 6, 5, 4, 3, 2, 1],
...                               lazy_disks=True)
>>> [compare_legendrian_knots(k9_42, k9_42_mirror, trivial_symmetry=True, find_steps=k).answer for k in (0, 1)]
['undecided', 'different']

```

The search can miss helper grids: it stabilizes at one X, once for each step, and stops after $`k`$ rounds. Steps keep
the size of a grid. So two knots whose grids were reduced to different sizes can meet only through a link between the given
grids or through a grid in `through`. An `'undecided'` still does not mean that the knots are the same or hard to tell
apart.

### Checking an answer

`check_certificate` replays the links behind an answer, without a search: the stabilizations and
their types, each exchange move, and that the chains join the right grids. For rule 3 it does not compute the exchange
class of $`A`$ again (`exchange_class` does this), and it cannot check the symmetry group. A plat is converted to its
grid again. `compare_legendrian_knots` does not call it. Section 2.11 shows the moves one at a time.

### Comparing two links

`link_equivalence.compare_legendrian_links` compares two oriented Legendrian links with 2 to 6 components. Its answers are
those for knots, but the methods differ: Theorem 4.2 is not used, and there are invariants instead. An order
$`\sigma`$ sends component $`i`$ of the first link to component $`\sigma(i)`$ of the second one. In this part, a *join* is
what the parts above call a link between two grids.

**Numbers and the Jones polynomial.** An order fits if tb and rot of each component and all linking numbers agree. An
isotopy gives an order that fits, so without one the links are different. The Jones polynomial of the oriented link does
not depend on the order. It is $`(-A^3)^{-w} \langle D \rangle`$, where $`\langle D \rangle`$ is the bracket of a plat of the
link and $`w`$ is the writhe of its front. A front with $`n / 2`$ right cusps has

```math
w = \sum_i tb(i) + 2 \sum_{i < j} lk(i, j) + \frac{n}{2}.
```

The bracket and the number $`n`$ of strands are those of one plat. For a grid, this is the plat of `GridDiagram.to_plat`.
That plat can have other orientations and other numbers of the components. So tb and lk come from the given diagram.

**Shifts of the Maslov potential.** Let a link have the components $`K_0`$ and $`K_1`$, both with rotation number 0. The
degree of a mixed chord depends on the Maslov potentials of both components. The *shift* $`s`$ raises the potential of
$`K_1`$ by $`s`$. It adds $`s`$ to the degree of a mixed chord whose upper end is on $`K_1`$, and subtracts $`s`$ if the
lower end is on $`K_1`$. The differential does not change. Let $`P(s)`$ be the set of the Poincaré polynomials
$`\sum_k \dim H_k\, q^k`$ of the linearized homology over $`\mathbb{F}_2`$, over all $`\mathbb{Z}`$-graded augmentations at
the shift $`s`$. It does not say how often a polynomial occurs.

If the first link is isotopic to the second one with the order $`\sigma`$, there is an integer $`d`$ such that, for every
integer $`s`$,

```math
P(s) = P'(s + d) \ \text{ if } \sigma = (0, 1), \qquad P(s) = P'(-s + d) \ \text{ if } \sigma = (1, 0).
```

- For each Maslov potential of the first link, there is one of the second link such that the DGAs are stable tame
  isomorphic (NRSSZ, Theorem 2.4). An isotopy carries the potentials along. So raising $`K_1`$ by $`s`$ goes to raising
  its image by $`s`$. If the image is component 0, this is the same as lowering component 1 by $`s`$, since only the
  difference of the two potentials counts. The potentials that the program starts from differ from these by constants,
  which gives $`d`$.
- A stable tame isomorphism that keeps the grading carries the graded augmentations of one DGA to those of the other, and
  the linearized homology stays the same. A stabilization adds two generators whose homology is 0. So the set of the
  polynomials does not change. The method is that of Chekanov's Lemma 4.1, which is about total dimensions.

So if no $`d`$ exists for an order, this order is excluded.

Ng has a similar statement for oriented links with all gradings: for each grading and each augmentation of the DGA of the
first link, there are a grading and an augmentation for the second link that give the same polynomials (Ng, Theorem 2.23).
His augmentations are 0 on the mixed chords (Ng, Definition 2.22). Those used here need not be: at a shift where a mixed
chord has degree 0, an augmentation can be 1 on it.

**Finitely many tests are enough.** Let $`Z`$ be the set of the shifts at which some mixed chord has degree 0. It is
finite.

- *Outside $`Z`$.* A graded augmentation is 0 on every chord whose degree is not 0. So outside $`Z`$ it is 0 on the mixed
  chords. Each term in the differential of a mixed chord contains a mixed chord, and a term in that of a pure chord
  contains none or at least two. So the graded augmentations are the same for every $`s`$ outside $`Z`$. The linearized
  complex splits into three parts: the pure chords, the chords raised by $`s`$ and the chords lowered by $`s`$. So there is
  one finite set $`T`$ of triples of Laurent polynomials with
  $`P(s) = \{C + q^s A + q^{-s} B : (C, A, B) \in T\}`$ for every $`s`$ outside $`Z`$.
  [Far from the middle](../atlas_links.md#far-from-the-middle) uses the same for the atlas. There $`A`$ and $`B`$ have
  each other's names.
- *Reading off $`T`$.* Let $`E`$ be the largest absolute value of the degree of a chord at $`s = 0`$. At $`s = 2E + 1`$ the
  pure chords have degrees from $`-E`$ to $`E`$, the raised ones have degrees above $`E`$ and the lowered ones have degrees
  below $`-E`$. So each polynomial falls apart into $`C`$, $`q^s A`$ and $`q^{-s} B`$.
- *One $`d`$.* At large $`s`$ the three parts of a polynomial lie apart. So if the equality holds for every $`s`$, then
  $`d`$ carries $`T'`$ to $`T`$: the triples of $`T`$ are $`(C, q^d A, q^{-d} B)`$ for $`(C, A, B)`$ in $`T'`$ if
  $`\sigma = (0, 1)`$, and $`(C, q^{-d} B, q^d A)`$ if $`\sigma = (1, 0)`$. If this holds, then the equality holds for every
  $`s`$ outside $`Z`$ whose shift of the second link, $`s + d`$ or $`-s + d`$, is outside $`Z'`$. Only finitely many $`s`$
  are left, and `matching_shifts` compares them one by one. The shifts that come from $`Z'`$ are needed: $`T`$ can be empty
  although $`P(s)`$ is not empty for some $`s`$ in $`Z`$.
- *All $`d`$.* Let $`D`$ be the largest absolute value of the degree of a mixed chord at $`s = 0`$, or 0 if there is none.
  Then $`Z`$ lies between $`-D`$ and $`D`$. If some $`d`$ works, then one with absolute value at most $`D + D'`$ works. To see
  this, first let some $`A`$ or $`B`$ in $`T`$ be nonzero. Then $`d`$ moves powers between $`-D'`$ and $`D'`$ to powers
  between $`-D`$ and $`D`$, so $`d`$ itself is small enough. Otherwise $`P`$ is constant outside $`Z`$, and $`P'`$ outside
  $`Z'`$. If the absolute value of $`d`$ is larger than $`D + D'`$, no $`s`$ in $`Z`$ belongs to a shift in $`Z'`$. So $`P`$
  and $`P'`$ are constant everywhere and equal, and $`d = 0`$ works.

This argument has not been verified by a person.

For the Hopf link with the front crossings `[1, 1]`, $`Z = \{-1\}`$, and $`T`$ has the one triple $`(2q, q, q^{-1})`$:

```pycon
>>> from legendrian_links.link_polynomials import matching_shifts, mixed_shift_polynomials, polynomials_at
>>> hopf = mixed_shift_polynomials(ll.PlatDiagram(4, [1, 1], lazy_disks=True))
>>> hopf.zero_shifts, [tuple(triple) for triple in hopf.far]    # pairs (power, coefficient)
((-1,), [(((1, 2),), ((1, 1),), ((-1, 1),))])
>>> sorted(polynomials_at(hopf, 0)), sorted(polynomials_at(hopf, -1))    # q^(-1) + 3 q, and 1 + q and 2 + 2 q
([((-1, 1), (1, 3))], [((0, 1), (1, 1)), ((0, 2), (1, 2))])
>>> other = mixed_shift_polynomials(ll.PlatDiagram(6, [1, 0, 3, 2, 3, 2, 1], lazy_disks=True))
>>> matching_shifts(hopf, other, (0, 1)), matching_shifts(hopf, other, (1, 0))
([1], [-1])

```

**Moves.** Translations, exchange moves, and stabilizations and destabilizations of type I at an X keep the oriented
Legendrian link of a grid (NT, Proposition 2; a knot in NT can be a link, p. 1). So a chain of them shows that two links
are the same. Both grids are made smaller first, with `reduce_grid`, also if they were given as grids.

For a link, the result of a stabilization depends on the component:

- A stabilization of type I at an X of a component adds one column to this component. It keeps tb and rot in $`L_+`$, and
  changes the rotation number of this component in $`L_-`$ by 1 or $`-1`$. In $`L_-`$, tb needs no test of its own: for each
  component, $`tb(L_+) + tb(L_-)`$ is minus its number of columns.
- Exchange moves keep the number of columns of each component and its tb and rot in $`L_+`$ and $`L_-`$.

So the program goes through the orders that fit. For each one, components $`i`$ and $`\sigma(i)`$ need the same number of
columns and the same rotation number in $`L_-`$. The smaller one of the two gets the missing stabilizations. Then up to
`max_stabilizations` further pairs are added, one stabilization of component $`i`$ and one of component $`\sigma(i)`$ for
each pair. Each one is made at the X of the first column of the component. Then `_find_path` searches for exchange moves.
Many choices give the same two grids up to translation, and each pair of grids is searched once.

`reduce_grid` can change the numbers of the components. So the search finds the orders that fit again, for the smaller
grids. It does not use the orders that the polynomials excluded. This is safe, since a chain is a proof for any order.
The orders in the answer have the numbers of the given diagrams.

`check_link_chain` makes every move of a chain again, without a search.

### The search of the web app

This part is about knots, and the [next one](#two-links-in-the-web-app) is about links.

When `/compare` finds no invariant that tells two knots apart, it links to `/moves`. This
page asks `compare_legendrian_knots` by the rules of `web/moves.py`:

- *Orientations.* `/compare` compares knots without their orientations, but `compare_legendrian_knots` compares oriented
  ones. So the second knot is tried as it is drawn, and with its orientation reversed. The argument `reverse_front` is
  something else: it turns the front around and keeps the Legendrian knot.
- *Which tries are made.* A try is made only if tb and rot of the second knot, in that orientation, are those of the
  first knot. Reversing a knot keeps tb and changes the sign of rot. So if tb and $`|\mathrm{rot}|`$
  agree, both orientations are tried when rot is 0, and otherwise one is.
- *Rounds.* There are three, each with the knot as drawn first: `find_steps=0` with `max_grids=20_000`, `find_steps=1`
  with `max_grids=20_000`, and `find_steps=0` with `max_grids=100_000`. The first `'same'` ends the search.
- *Same.* One try gave `'same'` (DS, Theorem 4.1), and `check_certificate` accepts its moves. If it does not, this is an
  error and no answer. The page says in which orientation the knots are the same.
- *Different.* There are four reasons (`moves.Difference`), and then no try is made.
  - tb or $`|\mathrm{rot}|`$ differ.
  - The [Alexander polynomials](#the-alexander-polynomial) differ. The argument is below.
  - One knot has augmentations over $`\mathbb{F}_2`$ and the other has none.
  - Both have augmentations, and `aug_invariants.distinguishing_value` finds a
    [difference between their categories](augmentation_category.md#telling-two-knots-apart) $`\mathcal{A}ug_+`$ over
    $`\mathbb{F}_2`$. The argument for the last two is below too.
- *Undecided.* Everything else. As above, this shows nothing about the knots. The page gives one of these reasons:
  - `GRID_TOO_LARGE`: the grid of one of the knots has a size above 254, and then no try is made. A round can make the
    larger grid one size larger, and `compare_legendrian_knots` raises `ValueError` for grids that would grow above
    `grid_moves.MAX_SIZE` = 255. The size is that of `PlatDiagram.to_grid`, before `reduce_grid` makes the grid smaller.
    The reasons for "different" come first. The page gives no Python code here, because the larger search would raise
    the same error.
  - `SYMMETRY_NOT_STATED`, `LIMIT_REACHED` or `NO_LINK`: the first of these that some try had.

*Why different Alexander polynomials are enough.* The Alexander polynomial depends only on the smooth knot without its
orientation. For a Seifert matrix $`V`$ of the knot it is $`\det(V - tV^T)`$ up to a sign and a power of $`t`$, and it is
symmetric. Reversing the knot turns $`V`$ into $`V^T`$, and the mirror image has the matrix $`-V`$, so both have the same
polynomial (Ozsváth, Stipsicz and Szabó, Theorem 2.4.1, Lemma 2.4.3 and Exercise 2.4.4(b)). A Legendrian isotopy is a
smooth isotopy. So if the polynomials differ, the knots are different in both orientations. Equal polynomials show
nothing, and neither does a polynomial that was not computed. In both cases the search goes on.

*Why augmentations are enough.* If two knots are Legendrian isotopic, their categories $`\mathcal{A}ug_+`$ are
$`A_\infty`$ equivalent (Ng, Rutherford, Shende, Sivek and Zaslow,
[arXiv:1502.04939v3](https://arxiv.org/abs/1502.04939v3), Theorem 4.20). The objects of the category are the
augmentations. So if two knots are isotopic, both have augmentations or neither has, and `distinguishing_value` gives
`None`. The number of augmentations depends on the diagram. Only whether it is 0 counts.

- *Gradings.* The augmentations are graded over $`\mathbb{Z}`$, which needs rotation number 0. For other knots this test
  is left out.
- *Orientations.* The page compares knots without their orientations, and `distinguishing_value` compares oriented ones.
  So the answer is `'different'` only if the test tells the first knot from the second one in every orientation that
  would be tried. With rotation number 0 these are both.
- *Options.* The test builds the plats without the options of the request (`moves.plain_knot`), because `aug_fill_na`
  leaves out augmentations.
- *Order.* `aug_sweep.plat_count` counts the augmentations without the DGA. If one count is 0 and the other is not, this
  decides. If both are 0, there is nothing to compare. Otherwise `distinguishing_value` is called.
- *Limits.* The test gives up, without an answer, over `MAX_COUNT_MATRICES` matrices in the count, `MAX_AUGMENTATIONS`
  augmentations, `MAX_LCH_TERMS` terms held at once while the differential is built or `MAX_CLASSES` isomorphism
  classes, or if a rank profile would list too many elements. If it reaches a limit in one orientation, a difference
  in the other one is not used. The [numbers](../web_limits.md#the-test-by-augmentations) are in `web/moves.py`.

If the test finds nothing, this shows nothing about the knots, and the search goes on.

The page never uses rule 3. Theorem 4.2 needs a knot whose symmetry group is trivial, and nothing in the web app can know
that. So `trivial_symmetry` is not set. If a try finds grids $`A`$ and $`B`$ as in rule 3, the pair stays undecided with
the reason `SYMMETRY_NOT_STATED`. A search that is stopped, or that reaches the time or memory limit, has no answer at
all.

### Two links in the web app

If one of the two diagrams has several components, `/moves` asks `compare_legendrian_links` by the rules of
`web/link_moves.py`:

- *Orientations.* The first link stays as it is drawn, with the `orientation_flips` of its own request. For $`n`$
  components there are $`2^n`$ *choices*: each one is a set of components of the second link that are reversed against
  its drawing. They come in the order of `orientation_choices`: fewer reversed components first, and then smaller numbers
  first. A choice *fits* if some order of the components makes tb, rot and all linking numbers agree.
- *Rounds.* There are three: `max_stabilizations=0` with `max_grids=20_000`, `max_stabilizations=0` with
  `max_grids=100_000`, and `max_stabilizations=1` with `max_grids=20_000`. Each round tries all choices that are left. The
  first `'same'` ends the search. A choice with the answer `'different'` is not tried again.
- *Same.* One choice gave `'same'`, and `check_link_chain` accepts its moves. If it does not, this is an error and no
  answer. The page names the reversed components, and the order that `move_steps.component_order` finds
  ([section 2.11](#grids-of-links)).
- *Different.* The numbers of components differ, or every choice gave `'different'`. One choice alone decides nothing:
  the links can be the same with other orientations.
- *Size.* `needed_size` gives the size of the largest grid that a choice could need, and with each further stabilization
  the size grows by 1. If it is above `grid_moves.MAX_SIZE` = 255 in some round, the choice is left out in this round.
  This does not make it `'different'`. It stays, so the answer cannot be `'different'` then.
- *Undecided.* Everything else, and it shows nothing about the links. The page gives one of these reasons:
  - `GRID_TOO_LARGE`: every choice that fits was too large in every round, so no moves were searched.
  - `LIMIT_REACHED`: some try reached `max_grids`.
  - `NO_CHAIN`: all others.
- *Python code.* It tries the choices that are left, with `max_stabilizations=2` and `max_grids=1_000_000`. If two
  stabilizations could lead to grids above size 255, it takes fewer. With fewer, it only finds more than the page if the
  last round with at most this number of stabilizations reached `max_grids`. Otherwise there is no code for this choice.

*The reason is the same for every choice that fits.* The page shows the polynomials for the first choice that fits. The
others would give the same reason. The program does not use this: it asks for every choice.

- *Jones polynomials.* The bracket $`\langle D \rangle`$ does not depend on the orientations, and reversing a component
  does not change its tb. If a choice fits, $`\sum_i tb(i)`$ and $`\sum_{i < j} lk(i, j)`$ are those of the first link. So
  by the formula for $`w`$ in [Comparing two links](#comparing-two-links), all choices that fit have the same writhe, and so
  the same Jones polynomial.
- *Linearized polynomials.* They do not depend on the orientations, up to a constant shift. They are compared only for two
  components with rotation number 0. There an order fits if the linking number and tb of the components agree. All choices
  that fit have the same linking number, so the same orders fit for all of them.

*However they are oriented.* If the Jones polynomials differ for the choices that fit, the links are not smoothly isotopic
for any choice, also for those that do not fit. Suppose that a smooth isotopy leads from the first link to the second one
with some choice. It keeps the sum of the linking numbers. Reversing components keeps $`\sum_i tb(i)`$ of the second link,
and this is the sum of the first link, since some choice fits. So this choice has the same writhe as the choices that
fit, and the same Jones polynomial. But the isotopy keeps the Jones polynomial, so it would be that of the first link.
This is a contradiction.

This also follows from the reversing result for the Jones polynomial: reversing a component $`K`$ multiplies it by
$`t^{-3\lambda}`$, where $`\lambda`$ is the linking number of $`K`$ with the rest of the link (Lickorish and Millett, *The
reversing result for the Jones polynomial*, Pacific J. Math. 124 (1986), 173–176). Here $`t = A^{-4}`$, and
$`\lambda`$ is the number before $`K`$ is reversed. The paper writes $`t`$ for this $`t^{-1}`$, so its factor is
$`t^{3\lambda}`$ (Theorem, p. 173).

## 2.8 Testing for a trivial symmetry group

Theorem 4.2 of section 2.7 needs a knot $`K`$ whose orientation-preserving symmetry group is trivial. This is the group
of the diffeomorphisms of $`S^3`$ that keep the orientations of $`S^3`$ and of $`K`$, up to isotopy through such
diffeomorphisms (DS, Definition 3.1). `symmetry_test.trivial_symmetry_test` can prove that it
is trivial. It answers `'trivial'` or `'undecided'`, and never that the group is not trivial. The method is that of the
proof of DS, Proposition 6.2. It needs the Alexander polynomial of $`K`$ and the knowledge that $`K`$ is hyperbolic.

### The Alexander polynomial

`knot_diagrams.alexander_polynomial` takes a grid or a plat of a knot. A plat goes through `to_grid`
([section 2.6](diagrams.md#26-grid-diagrams-as-input)). Let $`n`$ be the size of the grid, and take the $`n \times n`$ matrix with an entry $`t^{-w}`$ for each
lattice point, where $`w`$ is the winding number of the knot around the point. Its determinant is the Alexander
polynomial $`D`$ up to a sign, a power of $`t`$ and the factor $`(1 - t)^{n-1}`$ (Ozsváth, Stipsicz and Szabó,
Definition 3.3.4 and Theorem 3.3.6).

- The determinant is a sum of $`n!`$ terms $`\pm t^k`$, so its coefficients are at most $`n!`$ in absolute value. The
  powers are shifted to be at least 0, and $`t`$ is set to one integer $`B > 2 \cdot n!`$. Then the coefficients are the
  digits of one integer determinant in base $`B`$, with digits between $`-B/2`$ and $`B/2`$.
- The result is written with powers $`0, \ldots, d`$, symmetric and with $`D(1) = 1`$. If this fails, or if the division
  by $`(1 - t)^{n-1}`$ leaves a remainder, there is a bug and the function raises `RuntimeError`.

```pycon
>>> from legendrian_links.knot_diagrams import alexander_polynomial, planar_diagram_code
>>> grid_9_42 = GridDiagram.from_xo([8, 4, 3, 2, 5, 7, 6, 1], [2, 1, 7, 6, 8, 4, 3, 5])
>>> alexander_polynomial(grid_9_42)
{0: -1, 1: 2, 2: -1, 3: 2, 4: -1}

```

*In the web app.* The results page, `/compare`, `/moves` and `/transverse` use this polynomial (`get_alexander_context` in
`web/compute.py`). Since the powers start at 0 and $`D(1) = 1`$, two knots have the same polynomial exactly when the two
results are equal. The app computes it only for a grid of size $`n \le 40`$ (`MAX_ALEXANDER_GRID`). The entries of
the integer determinant are powers of $`B > 2 \cdot n!`$, so the time grows fast with $`n`$. Every results page has the
polynomial, so without a limit a large plat could reach the time limit even if the page only draws it. The function
itself has no limit.

### The crossings

`planar_diagram_code` writes the same knot as a list of crossings, so that another program can read
exactly this knot. With $`c`$ crossings, the arcs are numbered $`0, \ldots, 2c - 1`$ along the knot. A crossing is
$`[i, j, k, l]`$, where $`i`$ is the incoming under arc and the others follow counterclockwise. This is the convention
of the packages [KnotTheory](http://katlas.org/wiki/Planar_Diagrams) and
[SnapPy](https://snappy.computop.org/spherogram.html), but KnotTheory counts the arcs from 1. The results page of the
web app shows this code for the grid of its plat (`get_grid_context` in `web/compute.py`). The left-handed trefoil:

```pycon
>>> planar_diagram_code(GridDiagram.from_xo([1, 2, 3, 4, 5], [4, 5, 1, 2, 3]))
[[0, 3, 1, 4], [2, 5, 3, 0], [4, 1, 5, 2]]

```

### Hyperbolic by an angle structure

Cut the complement of $`K`$ into $`n`$ ideal tetrahedra. Opposite edges of a
tetrahedron have equal dihedral angles, so there are $`3n`$ angles, written here as fractions of $`\pi`$. An *angle
structure* is a choice of positive angles such that the three angles of each tetrahedron add up to 1 and the angles
around each of the $`n`$ edges of the triangulation add up to 2 (Futer and Guéritaud, Definition 3.1).

- *Casson's theorem* (Futer and Guéritaud, Theorem 1.1): if an ideal triangulation of an orientable 3-manifold whose
  boundary consists of tori has an angle structure, the manifold is hyperbolic. So $`K`$ is neither a torus knot nor a
  satellite.
- If a triangulation has no angle structure, the theorem says nothing. Every hyperbolic link complement in $`S^3`$ has
  some ideal triangulation with an angle structure (Hodgson, Rubinstein and Segerman, Corollary 1.2).

`angle_structures.angle_structure` takes one row for each edge: how often each of the $`3n`$ angles occurs around it. It
writes each angle as $`s + y`$ with $`y \ge 0`$ and finds the largest $`s`$ by the simplex method in fractions, with
Bland's rule. There is an angle structure exactly when this is positive. The solution is checked in the equations before
it is returned. `None` proves nothing, as another triangulation may have an angle structure. The function cannot check
that the rows come from the complement of a given knot. This package makes no triangulations; [Is the symmetry group trivial?](../comparing_knots.md#is-the-symmetry-group-trivial) shows how to
get one from another program. The figure eight knot and a trefoil, with two tetrahedra each:

```pycon
>>> from legendrian_links.angle_structures import angle_structure
>>> [str(angle) for angle in angle_structure([[0, 2, 1, 0, 2, 1], [2, 0, 1, 2, 0, 1]])]
['1/3', '1/3', '1/3', '1/3', '1/3', '1/3']
>>> angle_structure([[2, 1, 2, 2, 2, 1], [0, 1, 0, 0, 0, 1]]) is None
True

```

### The steps of the test

Call an integer polynomial $`f`$ *knot-like* if it is symmetric and $`f(1) = \pm 1`$. Let $`d`$ be the
degree of $`D`$. The steps are the following, and each can end the test with `'undecided'` and the reason named:

0. `CYCLOTOMIC` if every irreducible factor of $`D`$ is cyclotomic or $`D = 1`$, and `DEGREE` if $`d > 54`$. Step 2 needs
   a factor that is not cyclotomic and a degree of at most 54.
1. `PERIOD`, *periods*. If $`K`$ has prime period $`p`$, there are a knot-like divisor $`f`$ of $`D`$ over the integers
   and an integer $`m \ge 1`$ not divisible by $`p`$ with $`D = f^p (1 + t + \cdots + t^{m-1})^{p-1}`$ modulo $`p`$, up
   to a factor $`c t^k`$ (Murasugi; restated by Hillman, Livingston and Naik, Theorems 1 and 2). Here $`f`$ is the
   polynomial of the quotient knot. The primes to test are those up to $`d + 1`$ and the larger ones that divide the
   leading coefficient of $`D`$ (Davis and Livingston, Corollary 4.2(a)). It matters that $`f`$ divides $`D`$ over the
   integers: for $`9_{42}`$, $`D`$ is a square modulo 2, but no such $`f`$ exists.
2. `FREE_PERIOD`, *free periods*. If $`K`$ has prime free period $`p`$, there is a knot-like $`G`$ of degree $`d`$ with
   $`D(t^p) = \pm \prod_{i=0}^{p-1} G(\zeta^i t)`$, where $`\zeta`$ is a primitive $`p`$-th root of unity (Hartley,
   Theorem 1.2; restated by Boyle, Rouse and Williams). The next two paragraphs say which primes are tested and how.
3. `NOT_KNOWN_HYPERBOLIC` if the caller did not say that $`K`$ is hyperbolic. This comes last, so that one learns first
   whether it is worth finding out.
4. Otherwise the answer is `'trivial'`. $`K`$ is hyperbolic, so its symmetry group is finite and is realized by a finite
   group acting on $`(S^3, K)`$ (Boyle, Rouse and Williams, *Types of symmetries of knots*, Theorem 3.4 and Proposition
   3.5). If the part that keeps both orientations were not trivial, it would have an element of prime order $`p`$. By
   Smith theory and the Smith conjecture this fixes a circle off $`K`$ or nothing at all, so $`p`$ would be a period or
   a free period, and steps 1 and 2 exclude both (DS, proof of Proposition 6.2).

*Which free periods.* This is Hartley's argument (Corollary to Lemma 4.1) with Mahler measures. The Mahler measure
$`M(f)`$ is the absolute value of the leading coefficient times the product of the $`\max(1, |\alpha|)`$ over the roots
$`\alpha`$. It is multiplicative, and rotating the roots does not change it, so $`M(D) = M(D(t^p)) = M(G)^p`$. As $`D`$
has a factor that is not cyclotomic, so has $`G`$, and then $`M(G) \ge 1.17628`$, because its degree is at most 54
(Mossinghoff, Rhin and Wu; restated by Sawin, Shusterman and Stoll, Section 2). On the other side $`M(f) \le |f|`$,
where $`|f|^2`$ is the sum of the squared coefficients (Landau). Let $`D_0 = D`$ and
$`D_{r+1}(t^2) = D_r(t) D_r(-t)`$. The roots of $`D_{r+1}`$ are the squares of those of $`D_r`$, so
$`M(D)^{2^r} = M(D_r) \le |D_r|`$. Hence $`p`$ is excluded if $`(147/125)^{2^{r+1} p} > |D_r|^2`$ for some $`r`$, as
$`147/125 = 1.176`$. The code compares integers, for $`r = 0, \ldots, 4`$.

*One free period.* A fast test comes first. Let $`h`$ be a noncyclotomic irreducible factor of $`D`$ with multiplicity
$`s`$ and a root $`\alpha`$. If $`p`$ is allowed, $`\alpha^s`$ is a $`p`$-th power in $`\mathbb{Q}(\alpha)`$ (Boyle,
Rouse and Williams, *Obstructions to free periodicity*, Proposition 2.6 and Corollary 2.9). So for a prime $`q = 1`$
modulo $`p`$ that does not divide the leading coefficient of $`h`$, and a simple root $`a \ne 0`$ of $`h`$ modulo $`q`$,
$`a^s`$ is a $`p`$-th power modulo $`q`$. If $`a^{s(q-1)/p} \ne 1`$ modulo $`q`$, then $`p`$ is excluded. If 40 primes
$`q`$ exclude nothing, the condition is decided exactly. The leading coefficient of $`D`$ must be a $`p`$-th power up to
sign (Hartley, (1.5)). Then $`D(t^p)`$ is factored over the integers, and every product of factors that is knot-like of
degree $`d`$ is tried as $`G`$. With $`s = t^p`$ the product over $`i`$ is the determinant of the multiplication by
$`G(y)`$ modulo $`y^p - s`$, a polynomial of degree at most $`d`$ in $`s`$, and it is compared with $`\pm D(s)`$ at
$`d + 1`$ integers.

The group of $`9_{42}`$ is trivial (DS, Proposition 6.1), and the test finds it. The group of $`10_{128}`$ is trivial
too, but its polynomial allows a period 2:

```pycon
>>> from legendrian_links.symmetry_test import trivial_symmetry_test
>>> test = trivial_symmetry_test(grid_9_42)
>>> test.answer, test.reason.name, test.period_primes, test.free_period_primes
('undecided', 'NOT_KNOWN_HYPERBOLIC', (2, 3, 5), (2, 3))
>>> trivial_symmetry_test(grid_9_42, hyperbolic=True).answer
'trivial'
>>> grid_10_128 = GridDiagram.from_xo([5, 1, 9, 4, 3, 2, 8, 7, 6], [9, 8, 2, 1, 7, 6, 5, 4, 3])
>>> test = trivial_symmetry_test(grid_10_128, hyperbolic=True)
>>> test.answer, test.reason.name, test.prime
('undecided', 'PERIOD', 2)

```

If the test stops early, the lists of primes have only those tested so far.

### What the answer means

The test often stays `'undecided'`, mostly because the polynomial allows a period 2. This
says nothing about the group. `'trivial'` rests on the caller's word that the knot is hyperbolic, which the test does
not check. This cannot be left out: the satellite below, three strands along a trefoil, passes steps 0 to 2:

```pycon
>>> satellite = GridDiagram.from_xo([3, 1, 2, 6, 4, 5, 8, 9, 7, 11, 12, 10, 13, 15, 14],
...                                 [11, 10, 12, 15, 13, 14, 1, 3, 2, 4, 6, 5, 8, 9, 7])
>>> trivial_symmetry_test(satellite).reason.name
'NOT_KNOWN_HYPERBOLIC'

```

### Using the answer

`compare_legendrian_knots` does not run the test. If the answer is `'trivial'` for one diagram of
the knot, pass `trivial_symmetry=True`. If it is `'undecided'`, a published source or another program may still tell. The
[page on comparing knots](../comparing_knots.md#is-the-symmetry-group-trivial) lists the ways and says which of them are proofs.

## 2.11 The moves behind an answer, step by step

`move_steps.py` shows the moves behind an answer of sections 2.7, [2.9](transverse.md#29-transverse-knots-braids-and-augmentation-numbers) and [2.10](transverse.md#210-transverse-links). `describe_steps` takes the two diagrams
and the answer, and returns sections of steps. Each step has a move, sentences about it, and a picture before and after
it. `save_steps` writes them as one HTML file, with the code in `pages.py` and `data/plat_drawing.js` that the pages of
rulings ([section 6.4](augmentations.md#64-rulings-counting-augmentations-without-solving)) and of linearized homology ([section 7.2](linearized_homology.md#72-how-the-code-computes-it)) use too. `steps_page` returns the same page as a string,
and the web app shows it for two knots or two links when its search finds moves (section 2.7), and for the transverse pushoffs of two
knots when their comparison has moves ([section 2.9](transverse.md#comparing-two-transverse-knots)). The web app also shows the page of a
transverse stabilization, which is described at the end of this section. This adds no mathematics and changes no answer.

The parts about transverse knots use the braids, the pushoff and the flypes of [section 2.9](transverse.md#29-transverse-knots-braids-and-augmentation-numbers), so read
that section first for them.

These answers have moves:

- `'same'` for Legendrian knots: the chain of links of type I.
- `'same'` for Legendrian links: the chain of `compare_legendrian_links`, whose moves are of the same kinds.
- `'different'` for Legendrian knots by Theorem 4.2: the links of type I from the first grid to $`A`$ and from the second to $`B`$,
  and the links of type II from $`A`$ to $`B`$. The first section shows $`A`$ and $`B`$ too, with the plan of the
  argument. A last section without steps gives the reason: if the two knots were the same, exchange moves would lead
  from $`A`$ to $`B`$. It says that $`A`$ has no exchange move, or how many grids the exchange class of $`A`$ has.
- `'same'` for transverse knots and links: the conjugation, or the chain of braid moves.
- `'different'` for transverse knots by a negative flype: a conjugation to one side of the flype, the flype, and a
  conjugation from its other side. The flype has a warning that it is not a transverse isotopy.

All others, such as `'undecided'` and a `'different'` by a number, raise `ValueError`. The answer of
`decide_stabilization` is about one knot and has functions of its own, at the end of this section.

### Grids

The grids on the path of a link are stored up to translation, so two neighbors on it can look quite
different. Here one grid is drawn and changed, and each picture differs from the one before only by the move:

- Every column and every row has a name that moves along with it. A stabilization gives new names to one column and one
  row. So an edge can be followed through all steps.
- Each exchange move on the path becomes a swap of two neighboring columns or rows of the drawn grid. If only the first
  and the last one will do, a shift by one puts them side by side before.
- A link gives its stabilizations for its grids as they are stored. A shift brings the drawn grid to that position. The
  stabilizations of the first grid are made, and those of the second are undone in reverse order.

A shift is a cyclic permutation of the columns and of the rows. It keeps the Legendrian knot (Ozsváth, Szabó and
Thurston, Lemma 4.3 and Proposition 4.4).

Each section of steps on grids has a `goal`, the drawn grid at its end. The page shows it beside every step. Its columns
and rows have the names that they have after the last step, so an edge that is followed is marked there too.

### Grids of links

For two Legendrian links, `GridPicture.components` has the component of each column. Component $`k`$ of the first link, in the
numbers of the given diagram, has the name $`k`$ through all steps, and the page writes A, B, C and so on. A shift and an
exchange move carry the name along with the column. A new column of a stabilization gets the name of the component of its
X. That these moves keep the oriented Legendrian link is NT, Proposition 2 and Table 1 (a knot in NT can be a link, p. 1).

At the last grid, the names give the component $`\sigma(k)`$ of the second link that component $`k`$ has become. This is
the order that `component_order` returns:

```pycon
>>> from legendrian_links.link_equivalence import compare_legendrian_links
>>> from legendrian_links.move_steps import component_order
>>> first, second = (ll.PlatDiagram(6, crossings, lazy_disks=True) for crossings in ([2, 4, 4], [0, 0, 4]))
>>> component_order(first, second, compare_legendrian_links(first, second, max_grids=20_000))
(1, 2, 0)
>>> [knot['tb'] for knot in first.knots], [knot['tb'] for knot in second.knots]
([-1, -2, -3], [-3, -1, -2])

```

An isotopy keeps tb and rot of each component and all linking numbers. So $`\sigma`$ has to be one of the orders that fit,
and otherwise `RuntimeError` is raised.

### Before the first move

If a knot was given as a plat, or a transverse knot as a grid, further sections come right
after the first one. They show what the program did with the diagram, for the first one and then for the second one:

- *The plat as a grid.* `plat_grid_with_crossings` gives the grid of `to_grid` and the column and row of each crossing of
  the plat. The page shows the plat (`PlatPicture`), the front of the grid and the grid (`ShownGrid`), with the numbers
  1, 2, ... at the crossings, counted from the left in the plat. Every front can be turned into a grid in this way
  (Ozsváth, Szabó and Thurston, proof of Proposition 4.4).
- *A smaller grid,* for transverse knots. These are the links of `reduce_grid` as steps. They are exchange moves and
  undone stabilizations of type I, which keep the Legendrian knot (DS, Theorem 4.1). If the grid is not made smaller,
  this section is left out.
- *The braid of the grid,* for transverse knots. A row whose X is to the left of its O is drawn as two pieces that run to
  the right, one from the O to the right edge and one from the left edge to the X. All rows pass under the columns. This
  is the braid of NT, Section 2.4. `grid_braid_columns` gives the letters of each column, and the braid has a block for
  each column with letters. If the braid is shortened before the comparison, the section says so.

For Legendrian knots the grids have the names of the first page, so an edge can be followed from there. For transverse
knots the edges of the two diagrams have different names, and within one diagram they keep them through these sections.

```pycon
>>> from legendrian_links.move_steps import describe_steps
>>> from legendrian_links.plat_diagram import PlatDiagram
>>> plats = [PlatDiagram(4, [1, 2, 2, 0, 0, 1, 1], orientation_flips=[flip], lazy_disks=True) for flip in (False, True)]
>>> for section in describe_steps(*plats, compare_transverse_knots(*plats)):
...     print(section.name, len(section.steps))
The two braids 0
The first plat as a grid 0
A smaller grid of the first plat 3
The braid of the first plat 0
The second plat as a grid 0
A smaller grid of the second plat 5
The braid of the second plat 0
Conjugation 1

```

Links, Legendrian or transverse, have none of these sections.

### Braids

The pictures are words, whose closures are meant. They start at the shortened braids. A conjugation by
$`c`$ gives $`c^{-1} X c`$, and with a long $`c`$ this explains little. So `_single_moves` looks for a path of small
moves from one word to the other:

- It goes from both ends at once, breadth first, through words up to rotation. A move is one relation of the braid
  group at any place of the closed word, or turning the braid over, which is conjugation by the half twist. From each
  end, relations can leave out a pair $`\sigma_i^{\pm 1} \sigma_i^{\mp 1}`$, but never put one in. Read from the first
  word to the second, the moves of the second side go backwards, so there such a pair can appear.
- The pictures show words with a beginning. So where a relation goes across the place at which the closed braid is cut
  open, and at the end, some crossings slide around the closed braid. This is a conjugation too.
- The search can end without a path: when no side has new words, or when the two sides have seen `MAX_PICTURE_WORDS`
  $`= 20{,}000`$ words. Then the conjugation is shown in one step, and the page says so. This does not touch the answer:
  the conjugating braid is known, and the step is checked with it.

A stabilization and a destabilization are one step each. If the word has to be written in another way for them, the same
search looks for the small moves. Where small moves are shown, the page can also show the larger steps alone.

### Links

A path of small moves conjugates the first braid to the second one, but not always by the braid of the
answer. Two such braids can send the components of a link to different places, and then the pictures would contradict
`order` ([section 2.10](transverse.md#210-transverse-links)). So the search keeps the component of each strand at the left edge with every word, and a path
has to end at the right word with the right components. In the next example, turning the braid over already gives the
second word. But only with the slide do the components go where the answer sends them:

```pycon
>>> first, second = Braid(3, (2, 2)), Braid(3, (1, 1))
>>> result = compare_transverse_links(first, second)
>>> result.verdict, result.order
('same', (2, 0, 1))
>>> _, section = describe_steps(first, second, result)
>>> [(step.title, step.after.word, step.after.components) for step in section.steps]
[('Turn the braid over', (1, 1), (2, 1, 0)), ('Slide 1 crossing around', (1, 1), (1, 2, 0))]

```

At the end the first strand belongs to component 1, the second to component 2 and the third to component 0. This is
`order`: it sends component 0 to component 2, 1 to 0, and 2 to 1. In the pictures a component keeps its letter and its
color, also where its number changes.

### The checks

`compare_legendrian_knots` does not replay its links before it answers. `describe_steps` checks the
certificate for all answers, before it makes the steps:

- For Legendrian knots by `check_certificate`. For Theorem 4.2 it also lists the exchange class of $`A`$ again and
  checks its size, and that $`B`$ is not in it.
- For Legendrian links by `check_link_chain`.
- For a conjugation or a chain of braid moves by `check_braid_moves`, and for links it compares `order` with the moves.
- For a negative flype it asks `compare_closed_3_braids` again, and checks the two conjugations with `same_braid`.

If this fails, the answer does not belong to the two diagrams, and `describe_steps` raises `ValueError`. Then it checks
each step by its two pictures: that it starts where the one before it ends, that the picture after it is what the move
makes of the one before, with the numbers that the sentences name, and that the last step ends at the right diagram. For
grids, steps of type I have to keep tb and rot of $`L_+`$, and steps of type II those of $`L_-`$. Braids are compared by
`same_braid`, and each step has to keep the self-linking and linking numbers of the components. For the grids of two
Legendrian links, the names at the first grid have to be the components of the given diagram, with their tb, rot and
linking numbers. Each step has to keep these numbers for every name. A step that fails is reported as an error.
`save_steps` opens the file only after all this.

The sections before the first move are checked as well, and `RuntimeError` is raised if one is wrong:

- The numbered points are exactly the crossings of the grid. The knot goes through them in the same cyclic order and
  direction as in the plat, over or under in both.
- The letters of each column are found a second time, from the rows that the column crosses. One after the other they are
  the word of the braid that was compared, before it was shortened, and each block has the letters of its column.
- The steps to the smaller grid end at the grid whose braid this is.

### What this proves

For `'same'` the moves are the proof, together with the theorems that the page names. A
`'different'` also rests on a theorem: on DS, Theorem 4.2, or on BM2, Theorem 3. For Theorem 4.2 it rests on the
caller's word that the symmetry group is trivial too, which nothing here checks.

### A transverse stabilization

`describe_stabilization`, `stabilization_page` and `save_stabilization` take one knot and
the answer of `decide_stabilization` for it. Only a `'yes'` has moves, and `'no'` and `'undecided'` raise `ValueError`.
The sections are:

- *The braid,* with the pictures of the shortened braid and of the smaller braid $`B`$, what the answer rests on, and
  that $`B`$ need not be the only one. For a grid or a plat it also says that the answer is about the pushoff.
- For a grid or a plat, the sections before the first move, as above.
- The chain of braid moves from the shortened braid to $`B\sigma_n^{-1}`$, drawn as above. If there are no moves, it is
  left out.
- *The stabilization,* with one step, `StabilizationRemoved`. It takes the last strand with its one crossing
  $`\sigma_n^{-1}`$ away. It has a warning that it is not a transverse isotopy: it undoes a transverse stabilization, and
  $`sl`$ goes up by 2.

The shortened braid of the knot has to be the one in the answer, and `check_braid_moves` replays the chain to
$`B\sigma_n^{-1}`$. If this fails, the answer does not belong to the knot, which raises `ValueError`. The last step
changes $`sl`$, so it has a check of its own: the last letter is $`\sigma_n^{-1}`$, the rest of the word is $`B`$, and
$`sl`$ goes up by 2. All other steps are checked as above and have to keep $`sl`$.

```pycon
>>> from legendrian_links.move_steps import describe_stabilization
>>> hidden = Braid(4, (2, 1, -2, 3, 2, -1, -3))
>>> sections = describe_stabilization(hidden, decide_stabilization(hidden))
>>> [section.name for section in sections[:2]], [section.name for section in sections[-2:]]
(['The braid', 'Conjugation'], ['Conjugation', 'The stabilization'])
>>> step, = sections[-1].steps
>>> step.title, step.before.word, step.after.word
('Remove the last strand with σ₃⁻¹', (2, 2, 1, -2, -3), (2, 2, 1, -2))

```
