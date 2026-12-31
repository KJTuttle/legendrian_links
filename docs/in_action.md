# Legendrian Links in Action

[Documentation](README.md)

Pictures and live pages of what the program can do. Each "live page" opens in your browser with nothing to install. For questions answered from start to end, see the [walked-through examples](examples.md).

**Contents:** [Moves between Legendrian knots](#moves-between-legendrian-knots) · [Two knots that differ](#two-knots-that-differ) · [Moves between transverse knots](#moves-between-transverse-knots) · [Normal rulings](#normal-rulings) · [Linearized homology](#linearized-homology) · [The web app](#the-web-app) · [Holomorphic disks](#holomorphic-disks) · [Spectral sequences](#spectral-sequences) · [1-handles](#1-handles) · [Surgery](#surgery) · [Make your own](#make-your-own)

## Moves between Legendrian knots

The program found 33 moves from a knot of type $9_{42}$ to the same knot with its orientation reversed. The page shows them one by one, or plays them like a film. Click on an edge to follow it through all steps.

![Step 6 of 33: two columns of a grid change places, with the grid before and after and the reason why the move is allowed](in_action/grid_moves.png)

The same step, with the grids drawn as Legendrian fronts:

![The same step with the grids shown as Legendrian fronts, the two moving strands in orange](in_action/grid_moves_front.png)

**[Open the live page](https://kjtuttle.github.io/legendrian_links/in_action/grid_moves.html)** · [How it works](comparing_knots.md#seeing-the-steps)

## Two knots that differ

This knot of type $9_{42}$ and its Legendrian mirror have the same tb, rotation number and ruling polynomials. Moves lead to two further grids, A and B, and a theorem of Dynnikov and Shastin then shows that the knots are different. The theorem needs one fact about the topological knot: up to isotopy, no symmetry except the identity keeps the orientations of both $S^3$ and the knot. This is known for $9_{42}$.

![The plan of the page: 31 steps from the first grid to A, 46 steps from the second grid to B, and 12 steps from A to B that keep a third knot](in_action/different_knots.png)

**[Open the live page](https://kjtuttle.github.io/legendrian_links/in_action/different_knots.html)** · [How it works](comparing_knots.md)

## Moves between transverse knots

A braid and a grid from Ng's table give the same transverse knot of type $9_{44}$. Their braids are not conjugate, so the chain of moves adds a strand and takes it away again.

![Step 13 of 46: a fifth strand is added with a positive crossing. The braid is drawn before and after, with a color for each strand](in_action/braid_moves.png)

**Live pages:**

- [The same transverse knot, by 46 moves](https://kjtuttle.github.io/legendrian_links/in_action/braid_moves.html)
- [Two transverse knots that a negative flype joins](https://kjtuttle.github.io/legendrian_links/in_action/negative_flype.html), so they have the same knot type and are different
- [A braid that is a transverse stabilization](https://kjtuttle.github.io/legendrian_links/in_action/stabilization.html), with the moves that show it

[How it works](transverse.md)

## Normal rulings

The rulings of a front, one at a time. Each eye has its own color, the switches are circled, and the table says why there can or cannot be a switch at each crossing.

![The first of the five graded rulings of m(8_21), with its three eyes in color and the table of its crossings](in_action/rulings.png)

**[Open the live page](https://kjtuttle.github.io/legendrian_links/in_action/rulings.html)** · [How it works](rulings.md#listing-the-rulings)

## Linearized homology

For each augmentation, one pair of chords after the other cancels until only the homology is left. New arrows are green.

![Step 1 for an augmentation of m(8_21): chords 5 and 3 cancel, and two new arrows appear](in_action/homology_m8_21.png)

**Live pages:**

- [The knot m(8_21)](https://kjtuttle.github.io/legendrian_links/in_action/homology_m8_21.html), whose augmentations have two different polynomials
- [The first](https://kjtuttle.github.io/legendrian_links/in_action/homology_chekanov_1.html) and [the second](https://kjtuttle.github.io/legendrian_links/in_action/homology_chekanov_2.html) of Chekanov's two knots of type $m(5_2)$, which these polynomials tell apart

[How it works](linearized_homology.md#seeing-the-linearized-homology)

## The web app

The web app draws a link and lists its chords, disks, differentials, augmentations and homology. Tap a term of a differential to shade its disk in the drawing.

<img src="figures/results_annotated.png" width="100%" alt="The results page of the trefoil with numbered callouts: the main invariants, the tools, the links to the sections, the drawing with a shaded disk, the chords and differentials, the table of augmentations, and the transverse pushoff">

It also compares two links and marks the invariants that differ:

![The compare page for Chekanov's two knots: the linearized polynomials, the bilinearized polynomials, the numbers of homotopy classes of augmentations and the graded ruling polynomials differ](in_action/web_compare_chekanov.png)

**Live in your browser** (about 28 MB on the first visit):

- [The trefoil over the integers](https://kjtuttle.github.io/legendrian_links/#/?n_strands=4&crossings=1,1,1&lch_signs=True)
- [Chekanov's two knots, compared](https://kjtuttle.github.io/legendrian_links/#/compare?a=n_strands=6%26crossings=1,2,0,2,0,1,3,4,2,3,3,1&b=n_strands=4%26crossings=1,2,0,2,0,1,1,0,2,2,1)
- [Is this transverse pushoff a stabilization?](https://kjtuttle.github.io/legendrian_links/#/stabilization?n_strands=4&crossings=0,1,1,1&orientation_flips=true)
- [Are the transverse pushoffs of these two knots the same?](https://kjtuttle.github.io/legendrian_links/#/transverse?a=grid_x=6,4,9,8,1,7,3,2,5%26grid_o=9,8,7,5,6,2,1,4,3&b=grid_x=6,4,9,8,2,7,1,5,3%26grid_o=9,8,7,5,6,3,4,2,1)
- [The plat editor](https://kjtuttle.github.io/legendrian_links/#/editor), where you draw a front by tapping

[How to use it](web_app.md)

## Holomorphic disks

The differentials count disks. These are all ten of the trefoil's disks, with + at the positive corners and − at the negative ones:

<img src="figures/trefoil_all_disks.svg" width="80%" alt="The trefoil's ten disks, one shaded panel each">

[How the code finds them](trefoil_walkthrough.md#step-6-holomorphic-disks)

## Spectral sequences

The planar diagram algebra has a filtration, so its linearized homology comes with a spectral sequence. The same code works for any filtered complex, such as the Morse complex of a heart-shaped sphere:

![The pages of the heart-shaped sphere's spectral sequence: four generators on the first page, two of which cancel](figures/heart_spectral_sequence.svg)

[How it works](linearized_homology.md#poincaré-polynomials-and-spectral-sequences)

## 1-handles

Links in $`\#^k(S^1\times S^2)`$ run through 1-handles, drawn as pairs of boxes. A disk can end inside a handle.

<img src="figures/one_handle_gompf.svg" width="100%" alt="A link with two strands through a 1-handle: its front on the left and the resolved diagram on the right, with a disk that ends in the right box">

[How it works](one_handles.md)

## Surgery

Attach handles along a link, and the program computes truncated ranks of the contact and symplectic homology of the result. For the Hopf link the true rank is 2 in every degree, and the ranks reach it as the cap on the weight of words grows:

<img src="figures/sh_heatmap.svg" width="85%" alt="The ranks of symplectic homology of the Hopf link by degree and weight cap. They fill up with 2s as the cap grows">

[Contact homology](surgery.md) · [Symplectic homology](symplectic_homology.md)

## Make your own

Four functions write such pages for your own knots. Each page is one file that works without a network, so you can send it to someone or show it in a talk:

```pycon
>>> import legendrian_links as ll
>>> from legendrian_links.linearized_pages import save_linearized_homology
>>> from legendrian_links.ruling_pages import save_rulings
>>> knot = ll.PlatDiagram(n_strands=4, front_crossings=[1, 2, 2, 0, 0, 1, 1])    # the figure eight knot
>>> path = save_rulings('my_rulings.html', knot)
>>> path = save_linearized_homology('my_homology.html', knot)
```

`move_steps.save_steps` and `move_steps.save_stabilization` write the pages of moves (see [Seeing the steps](comparing_knots.md#seeing-the-steps)). The live pages above are in [docs/in_action](in_action/), and `docs/figures/make_action_pages.py` writes them and their pictures.
