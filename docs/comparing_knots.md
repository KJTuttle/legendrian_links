# Comparing Legendrian knots by their grids

[Documentation](README.md) · See also: [Transverse knots](transverse.md) · [Example](examples.md#2-are-these-two-grids-the-same-legendrian-knot) · [How it works](code_explanation/comparing_knots.md#27-comparing-legendrian-knots-by-grid-moves)

`grid_equivalence.compare_legendrian_knots(grid_1, grid_2)` takes two knots, each given as a `GridDiagram` or a `PlatDiagram`, and answers `'same'`, `'different'` or `'undecided'` for the oriented Legendrian knots of their fronts. A plat is first converted to a grid and made smaller. It can prove that two knots are the same, and it can tell apart knots whose invariants all agree. It searches for moves between the grids.

**Why moves can show both.** The method is Dynnikov and Shastin's ([arXiv:1810.06460v4](https://arxiv.org/abs/1810.06460v4)). Turning a grid by 45 degrees one way gives the front of a Legendrian knot, here called $L_+$. Turning it the other way gives a second knot $L_-$, which is Legendrian for the mirror image of the contact structure. There are three kinds of moves: exchange moves keep both knots, (de)stabilizations of type I keep $L_+$, and those of type II keep $L_-$.

- *Theorem 4.1:* two grids have the same $L_+$ exactly when exchange moves and (de)stabilizations of type I join them. The same holds for $L_-$ and type II. So a chain of such moves proves `'same'`.
- *Theorem 4.2:* if the symmetry group of the knot is trivial (see below), and two grids have the same $L_+$ and the same $L_-$, then exchange moves alone join them. For `'different'`, the program finds a grid A with the $L_+$ of the first knot and a grid B with the $L_+$ of the second, such that A and B have the same $L_-$. If the two knots were the same, exchange moves would join A and B. The program lists all grids that exchange moves reach from A, and B is not one of them.

The first pair below is a knot of type $9_{42}$ and its reverse, which are the same (their Proposition 7.1). The second is two knots of type $9_{45}$, which are different (Proposition 7.4).

```python
>>> from legendrian_links.grid_diagrams import GridDiagram
>>> from legendrian_links.grid_equivalence import check_certificate, compare_legendrian_knots
>>> X, O = [8, 4, 3, 2, 5, 7, 6, 1], [2, 1, 7, 6, 8, 4, 3, 5]
>>> knot, reverse = GridDiagram.from_xo(X, O), GridDiagram.from_xo(O, X)
>>> comparison = compare_legendrian_knots(knot, reverse)
>>> comparison.answer, comparison.reason.value
('same', 'a chain of type I links joins the grids')
>>> check_certificate(knot, reverse, comparison)    # replays the moves, without a search
True
>>> knot_1 = GridDiagram.from_xo([2, 8, 9, 3, 5, 4, 6, 7, 1], [9, 1, 4, 7, 2, 8, 3, 5, 6])
>>> knot_2 = GridDiagram.from_xo([5, 8, 9, 4, 6, 1, 7, 2, 3], [9, 2, 7, 8, 3, 5, 4, 6, 1])
>>> compare_legendrian_knots(knot_1, knot_2, trivial_symmetry=True).answer
'different'
>>> compare_legendrian_knots(knot_1, knot_2).answer
'undecided'
```

In the reason above, a "link" is not a link in the sense of knot theory. A *link of type I* between two grids means that after some stabilizations of type I of each (or none), exchange moves join them. So both grids have the same $L_+$. A link of type II is the same with type II and $L_-$.

Two plats work the same way. The next two are the knot of type $9_{42}$ above and its Legendrian mirror, which are different (Proposition 7.1). Here the program has to find further grids by itself, with `find_steps`:

```python
>>> import legendrian_links as ll
>>> plat_1 = ll.PlatDiagram(8, [1, 2, 3, 4, 2, 3, 5, 6, 0, 4, 1, 3, 0, 6, 4, 1, 0, 6, 5, 3, 2, 4, 3, 2, 1], lazy_disks=True)
>>> plat_2 = ll.PlatDiagram(8, [1, 2, 3, 4, 5, 6, 4, 5, 6, 2, 5, 3, 6, 0, 5, 2, 6, 5, 4, 6, 5, 4, 3, 2, 1], lazy_disks=True)
>>> compare_legendrian_knots(plat_1, plat_2, trivial_symmetry=True).answer
'undecided'
>>> comparison = compare_legendrian_knots(plat_1, plat_2, trivial_symmetry=True, find_steps=1)
>>> comparison.answer, check_certificate(plat_1, plat_2, comparison)
('different', True)
```

- **The assumption.** If tb or the rotation numbers differ, `'different'` needs no assumption, and neither does `'same'`. Any other `'different'` rests on Theorem 4.2 and needs `trivial_symmetry=True`. With it you state that the orientation-preserving symmetry group of the knot is trivial: only the identity keeps the orientations of both $S^3$ and the knot, up to isotopy. `compare_legendrian_knots` does not check this, and such a `'different'` can be wrong if it is not true. [Is the symmetry group trivial?](#is-the-symmetry-group-trivial) lists three ways to find out.
- **`'undecided'`** does not mean that the knots are the same, or that they are hard to tell apart. It means only that this search did not decide. `comparison.reason` says whether a limit was reached, or whether only the assumption is missing.
- **Options.** `max_stabilizations` (1) and `max_grids` (100,000) bound the search. `through=[...]` gives further grids or plats of the same knot as steps between the two.
- **`find_steps`** (0) is the number of rounds in which the program looks for such steps itself. From plats, `'different'` often needs it: of the 48 pairs that the tests take from the paper as different, 24 needed 1 or 2 rounds when given as plats. It can take much longer: `find_steps=2` took up to about 40 seconds on them.
  - With `find_steps=k`, a `'different'` that needs `trivial_symmetry=True` comes only after k rounds found no `'same'`. This does not check the assumption.
  - The search can miss grids that would decide. It keeps the size of the grids, so two knots whose plats were reduced to grids of different sizes can meet only through a link that the comparison finds without `find_steps`, or through a grid in `through`.
- **Orientation of plats.** A `PlatDiagram` orients its knot by its own rule, so one made with `from_grid` can be the reverse of the grid's knot. `orientation_flips=[True]` turns it around.
- **Reverse and Legendrian mirror.** For a grid, compare the knot with `GridDiagram.from_xo(O, X)` for its reverse, and with `GridDiagram.from_xo([n + 1 - x for x in reversed(X)], [n + 1 - o for o in reversed(O)])`, where `n = len(X)`, for its Legendrian mirror. Orientation counts everywhere.

It is for knots, not links. For links, see [Comparing two links](#comparing-two-links). `aug_invariants.distinguishing_value` compares two knots by their augmentations instead (see [Homotopy of augmentations](augmentations.md#homotopy-of-augmentations)). The [code explanation](code_explanation/comparing_knots.md#27-comparing-legendrian-knots-by-grid-moves) has the definitions and the rules.

## Comparing two links

`link_equivalence.compare_legendrian_links(first, second)` asks whether two oriented Legendrian links with 2 to 6 components are Legendrian isotopic. Each one is given as a `GridDiagram` or a `PlatDiagram`. The components have no fixed order, so an isotopy may exchange them. In this section, a link is always a link in the sense of knot theory.

The first pair below is two diagrams of a Hopf link. The second is the two links of type L6a1 in the atlas of Chongchitmate and Ng, which linearized contact homology separates, as the atlas says.

```python
>>> from legendrian_links import atlas
>>> from legendrian_links.link_equivalence import check_link_chain, compare_legendrian_links
>>> hopf = ll.PlatDiagram(4, [1, 1], lazy_disks=True)
>>> other = ll.PlatDiagram(6, [1, 0, 3, 2, 3, 2, 1], orientation_flips=[True, False], lazy_disks=True)
>>> comparison = compare_legendrian_links(hopf, other)
>>> comparison.verdict, comparison.reason.value
('same', 'a chain of grid moves that keep the Legendrian link joins the grids')
>>> check_link_chain(hopf, other, comparison.chain)    # makes the moves again, without a search
True
>>> comparison = compare_legendrian_links(atlas.grid('L6a1_1'), atlas.grid('L6a1_2'))
>>> comparison.verdict, comparison.reason.value
('different', 'every order of the components that fits is excluded by the linearized polynomials')
```

The function takes these steps, and the first one that decides gives the answer:

1. It lists the orders of the components in which tb, the rotation numbers and the linking numbers agree. If there is none, the links are different.
2. It compares the Jones polynomials of the oriented links.
3. For two components with rotation number 0, it compares the linearized polynomials over $`\mathbb{F}_2`$. The Maslov potential of one component can be shifted against that of the other, and all shifts are compared. This can exclude orders. If none is left, the links are different.
4. It searches for grid moves that keep the Legendrian link. If a chain of them joins the two grids, the links are the same.

The answers:

- **`'same'`** and **`'different'`** are about oriented links. If you turn a component around, the answer can change.
- **`'undecided'`** shows nothing. The links can be the same or different.
- **`comparison.orders`** has the orders that steps 1 and 3 did not exclude. If the links are different, it is empty. In the order `(1, 0)`, component 0 of the first link goes to component 1 of the second one. The numbers are those of the diagrams that you gave: `pd.knots` for a plat and `grid.components` for a grid. A `'same'` does not confirm one of these orders. Its chain can belong to any order that fits in step 1. `move_steps.component_order(first, second, comparison)` follows the components through the moves and returns the order of this chain.

Some steps can be left out. `comparison.left_out` names them and says why:

- Step 2 is left out if a plat has more than 16 strands. A grid is first converted to a plat for this.
- Step 3 is left out for three or more components, for other rotation numbers, for more than `max_augmentations` (10,000) augmentations at one shift, and for a differential that is too large.

`max_stabilizations` (1) and `max_grids` (100,000) bound the search in step 4. `max_grids` holds for each search on its own. There is one search for each pair of stabilized grids, so the total time grows with the number of pairs. For six components that no number tells apart, there are up to 72 pairs with one further stabilization.

The function raises `ValueError` for knots, for more than 6 components, for 1-handles and for grids that could grow beyond size 255. `needed_size(first, second)` returns the size of the largest grid that the search could need without further stabilizations. It is `None` if no order fits in step 1. The [code explanation](code_explanation/comparing_knots.md#comparing-two-links) says why the steps are right.

The page `/moves` of the web app compares two links without their orientations, and [Seeing the steps](#seeing-the-steps) shows the moves of a `'same'`. [Comparing links](web_app.md#comparing-links) says what the page does.

## Seeing the steps

`move_steps.save_steps` writes the moves behind an answer to one HTML file, which a browser shows step by step. For the knot of type $9_{42}$ and its reverse from above:

```python
>>> from legendrian_links.move_steps import save_steps
>>> path = save_steps('steps.html', knot, reverse, compare_legendrian_knots(knot, reverse))
```

It takes the two diagrams and the answer of `compare_legendrian_knots`, `compare_legendrian_links`, `compare_transverse_knots` or `compare_transverse_links`. The file works without a network. If it is there already, `save_steps` raises `FileExistsError`, unless you set `overwrite=True`.

- **What the page shows.** The page has a list of the moves and, for each move, the grid or the braid before and after it with a short explanation. Grids can also be drawn as Legendrian fronts, and a click on an edge of a grid follows it through all steps. If a plat was given, or a braid that the program shortened, the first page says so and shows what the moves start from. For grids, the grid that the moves lead to stays beside each step.
- **What the page shows for Legendrian links.** Component 0 of the first link is called A, component 1 is called B, and so on. A component keeps its letter and its color through all steps. The first page says which component of the second link each letter becomes. The caption of each grid has tb and rot of each component and the linking number of each two.
- **What comes before the first move.** A plat is shown next to the grid that the program makes of it, with the same number at the same crossing. For transverse knots, the page also shows the steps that make this grid smaller, and how a grid becomes a braid, with a block for the crossings of each column. Links, Legendrian or transverse, have none of these parts. For them, the first page says in words how a plat became a grid or that a braid was shortened.
- **Which answers have moves.** These are `'same'`, `'different'` by Theorem 4.2, and `'different'` by a negative flype. An answer `'undecided'` has no moves to show, and neither has a `'different'` by numbers or by knot types. For these `save_steps` raises `ValueError`.
- **What the page does not prove.** `save_steps` checks every move again before it writes the page. For `'same'`, these moves are the proof, together with the theorems that the page names. For a `'different'`, the moves alone are not a proof: it also rests on the theorem that the page names. With Theorem 4.2 it rests on your statement `trivial_symmetry=True` too. The page repeats this statement, but nothing in it shows that the symmetry group is trivial.

For `'different'` by Theorem 4.2, the moves lead to two further grids, A and B. The first page shows them with the plan, and the last page says why the knots are then different. The two plats of type $9_{42}$ above are such a pair. They have the same tb, rotation number and ruling polynomials, so these do not tell them apart:

```python
>>> comparison = compare_legendrian_knots(plat_1, plat_2, trivial_symmetry=True, find_steps=1)
>>> path = save_steps('different.html', plat_1, plat_2, comparison, title='A knot of type 9_42 and its Legendrian mirror')
```

`move_steps.describe_steps(first, second, comparison)` returns the same steps as Python objects. The web app shows the same page for two knots or two links when its search finds moves (see [Comparing links](web_app.md#comparing-links)), and for the transverse pushoffs of two knots when its comparison has moves (see [Comparing transverse pushoffs](web_app.md#comparing-transverse-pushoffs)).

`move_steps.save_stabilization` writes such a page for a `'yes'` of `decide_stabilization` (see [Transverse knots and augmentation numbers](transverse.md)):

```python
>>> from legendrian_links.move_steps import save_stabilization
>>> from legendrian_links.transverse import Braid, decide_stabilization
>>> braid = Braid(4, [2, 1, -2, 3, 2, -1, -3])
>>> path = save_stabilization('stabilization.html', braid, decide_stabilization(braid))
```

The last step removes the last strand with its one crossing $\sigma_n^{-1}$. It is not a transverse isotopy, and the page says so: it undoes the stabilization, and the self-linking number goes up by 2. `'no'` and `'undecided'` have no moves, and `save_stabilization` raises `ValueError` for them. The web app shows the same page for the transverse pushoff of a Legendrian knot, if its test finds that the pushoff is a transverse stabilization (`/stabilization_steps` in [Other pages](web_app.md#other-pages)).

## Is the symmetry group trivial?

There are three ways to find out whether you can pass `trivial_symmetry=True`.

**1. The test in this package.** `symmetry_test.trivial_symmetry_test` answers `'trivial'` or `'undecided'`. It uses the Alexander polynomial to exclude every period and every free period of the knot, as Dynnikov and Shastin do in their Proposition 6.2, and you have to know that the knot is hyperbolic. For $9_{42}$:

```python
>>> from legendrian_links.knot_diagrams import alexander_polynomial, planar_diagram_code
>>> from legendrian_links.symmetry_test import trivial_symmetry_test
>>> alexander_polynomial(knot)    # {power: coefficient}
{0: -1, 1: 2, 2: -1, 3: 2, 4: -1}
>>> trivial_symmetry_test(knot).reason.name
'NOT_KNOWN_HYPERBOLIC'
>>> trivial_symmetry_test(knot, hyperbolic=True).answer
'trivial'
```

- **`'undecided'`** says nothing about the group. It is common, mostly because the polynomial allows a period 2. That happens for $10_{128}$, whose group is trivial. `reason` says which step ended the test.
- **`hyperbolic=True`** is your statement, and `'trivial'` can be wrong if it is not true. Run the test without it first: if the reason is not `NOT_KNOWN_HYPERBOLIC`, it would not help.
- **How to know that the knot is hyperbolic.** `angle_structures.angle_structure` proves it from a triangulation of the complement of the knot (Casson's theorem, [arXiv:1004.0440v2](https://arxiv.org/abs/1004.0440v2), Theorem 1.1). This package makes no triangulations, but [SnapPy](https://snappy.computop.org) does. It is a separate program, which this package neither uses nor installs (`pip install snappy`; Sage is not needed). The [results page](web_app.md#what-the-results-page-shows) of a knot shows a planar diagram code that you can copy into SnapPy. In Python, `planar_diagram_code` gives it exactly your knot:

```python
import snappy
from legendrian_links.angle_structures import angle_structure
from legendrian_links.knot_diagrams import planar_diagram_code
from legendrian_links.symmetry_test import trivial_symmetry_test

exterior = snappy.Link(planar_diagram_code(knot)).exterior()
edges = exterior.gluing_equations()[:-2]     # the last two rows are for the cusp
hyperbolic = angle_structure([[int(x) for x in row] for row in edges]) is not None
print(trivial_symmetry_test(knot, hyperbolic=hyperbolic).answer)
```

For $9_{42}$, SnapPy 3.3.2 gives five tetrahedra, which have an angle structure. If `angle_structure` finds none, that proves nothing: `exterior.randomize()` gives another triangulation to try. A `'trivial'` found this way is a proof by the cited theorems, up to one thing: SnapPy has to triangulate the complement correctly. That step uses no rounding.

**2. A published source.**

- The group is trivial for $9_{42}$, $9_{43}$, $9_{44}$, $9_{45}$, $10_{128}$ and $10_{160}$: Dynnikov and Shastin, Proposition 6.1, which gives the source for each (Sakuma, Boileau and Zimmermann, Lüdicke, Hartley).
- [KnotInfo](https://knotinfo.org) lists full symmetry groups, which also count the symmetries that reverse an orientation. For a reversible chiral knot, the full group D1 (order 2) means that the group needed here is trivial. Its values [come from Knotscape](https://knotinfo.org/descriptions/full_symmetry_group.html), which uses SnapPea, so they are numerical.

**3. SnapPy's symmetry group, for hyperbolic knots.** It also answers where the test stays `'undecided'`, but it is numerical and not a proof.

```python
import snappy

def preserving_both(M):
    """The number of symmetries that keep both orientations, or None. 1 means trivial."""
    if M.solution_type() != "all tetrahedra positively oriented":
        return None
    S = M.symmetry_group()
    if not S.is_full_group():
        return None
    maps = [f.cusp_maps()[0] for f in S.isometries()]
    return sum([m[0, 0], m[0, 1], m[1, 0], m[1, 1]] == [1, 0, 0, 1] for m in maps)
```

- `M` is the `exterior` from above, or `snappy.Manifold('9_42')`. In SnapPy 3.3.2 the result is 1 for $9_{42}$, 2 for $4_1$ and `None` for the trefoil $3_1$. `None` means no answer, as for torus knots and satellites.
- `S.order()` is not the answer. It is 2 for $9_{42}$, because the group also holds the reversal.
- SnapPy documents `symmetry_group`, `is_full_group` and `isometries`, but not `cusp_maps`.
- SnapPy can certify the canonical triangulation with `canonical_retriangulation(verified=True)`, and `isomorphisms_to` then lists all isometries. This needs Sage. Dunfield, Hoffman and Licata explain why it is a proof ([arXiv:1407.7827v3](https://arxiv.org/abs/1407.7827v3), Section 3).
- Names of knots differ between tables, so `planar_diagram_code` is safer than a name. The mirror image does not matter, as it has the same group.

The [code explanation](code_explanation/comparing_knots.md#28-testing-for-a-trivial-symmetry-group) has the steps of the test and their sources.
