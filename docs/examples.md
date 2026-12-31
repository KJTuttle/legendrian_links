# Walked-through examples

[Documentation](README.md)

Five questions about Legendrian and transverse links, each from the input to the answer, in the web app or in Python:

1. [Are these two Legendrian knots different?](#1-are-these-two-legendrian-knots-different) Chekanov's pair, told apart by linearized homology.
2. [Are these two grids the same Legendrian knot?](#2-are-these-two-grids-the-same-legendrian-knot) A chain of grid moves shows that they are.
3. [How do rulings count augmentations?](#3-how-do-rulings-count-augmentations) The five rulings and sixteen augmentations of m(8_21).
4. [What is the symplectic homology after surgery?](#4-what-is-the-symplectic-homology-after-surgery) The Hopf link, and why a stable rank is no proof.
5. [Are these two transverse knots different?](#5-are-these-two-transverse-knots-different) Augmentation numbers and a negative flype.

They show how to use the program and how to read its answers. For how it computes them, see [the trefoil, step by step](trefoil_walkthrough.md). For more pictures, see [Legendrian Links in Action](in_action.md).

The addresses below are those of the web app on your computer (see [Quick start](../README.md#quick-start)). In the [browser version](https://kjtuttle.github.io/legendrian_links/), type the same numbers into the form. The Python examples share one session, which starts with

```pycon
>>> import legendrian_links as ll
```

## 1. Are these two Legendrian knots different?

Chekanov's two knots of type $m(5_2)$ have the same knot type, the same Thurston–Bennequin number and the same rotation number. They are not Legendrian isotopic, as Chekanov showed with linearized homology (*Differential algebra of Legendrian links*, Invent. Math. 150 (2002)).

**Enter the first knot.** In the form, choose Plat and give 6 strands and the crossings `1,2,0,2,0,1,3,4,2,3,3,1`. Tick LCH and press Compute, or open `http://127.0.0.1:5000/?n_strands=6&crossings=1,2,0,2,0,1,3,4,2,3,3,1&auto_dgas=lch`.

![The top of the results page for the first knot: tb 1, rot 0, Alexander polynomial 2 - 3t + 2t², 15 chords, 2 augmentations mod 2, linearized and bilinearized LCH q² + q + q⁻², and the resolved diagram on 6 strands](in_action/web_chekanov_form.png)

At the top are tb = 1, rot = 0 and the Poincaré polynomial $q^2 + q + q^{-2}$ of the linearized homology. The knot has two augmentations over $\mathbb{Z}/2$, and both give this polynomial.

**Compare it with the second knot.** Press "Compare this link" and give the second knot as `n_strands=4&crossings=1,2,0,2,0,1,1,0,2,2,1`.

![The table of the compare page: These links are not Legendrian isotopic. Both have tb 1, |rot| 0 and the Alexander polynomial 2 - 3t + 2t². Four rows are marked as different: the linearized polynomials q² + q + q⁻² and q + 2, the bilinearized polynomials, the numbers of homotopy classes of augmentations (1 with q² + q + q⁻² and 3 with q + 2), and the ruling polynomials 1 and 1 + z² for rho = 0. The ruling polynomials for rho = 1 agree](in_action/web_compare_chekanov.png)

The set of linearized polynomials is an invariant of the Legendrian knot. For the first knot it holds only $q^2 + q + q^{-2}$ and for the second only $q + 2$, so the knots are different. The graded ruling polynomials differ too. The ungraded ones ($\rho = 1$) agree, so they would not have been enough.

**The same in Python:**

```pycon
>>> first = ll.PlatDiagram(n_strands=6, front_crossings=[1, 2, 0, 2, 0, 1, 3, 4, 2, 3, 3, 1])
>>> second = ll.PlatDiagram(n_strands=4, front_crossings=[1, 2, 0, 2, 0, 1, 1, 0, 2, 2, 1])
>>> for knot in (first, second):
...     knot.set_lch(coeff_mod=2)
...     print(knot.lch_dga.n_augs, knot.lch_dga.lin_poly_list, knot.ruling_polynomial(rho=0))
2 [q**2 + q + q**(-2)] {0: 1}
12 [q + 2] {0: 1, 2: 1}
```

The numbers 2 and 12 of augmentations are not a reason: they depend on the diagram, and stabilizing the DGA changes them.

**Where the polynomial comes from.** `save_linearized_homology` writes a page that cancels the chords in pairs until only the homology is left:

```pycon
>>> from legendrian_links.linearized_pages import save_linearized_homology
>>> path = save_linearized_homology('first_knot.html', first, coeff_mod=2)
```

![The first complex of the first knot: its front with 15 numbered chords and the augmentation that is 1 on chords 11 and 12, and below it the chords in columns by degree, from 2 to −2, joined by arrows](in_action/homology_chekanov_1.png)

Here are both pages: the [first knot](https://kjtuttle.github.io/legendrian_links/in_action/homology_chekanov_1.html) and the [second knot](https://kjtuttle.github.io/legendrian_links/in_action/homology_chekanov_2.html). Press Next until three chords are left in each. For the first knot they have degrees 2, 1 and −2, for the second 1, 0 and 0.

## 2. Are these two grids the same Legendrian knot?

This is a knot of type $9_{42}$ and the same knot with its orientation reversed. In a grid, reversing the knot swaps the X's and the O's. Dynnikov and Shastin show that the two are Legendrian isotopic ([arXiv:1810.06460v4](https://arxiv.org/abs/1810.06460v4), Proposition 7.1).

**Compare the invariants first.** On the Compare page, give the two sides as

- `grid_x=8,4,3,2,5,7,6,1&grid_o=2,1,7,6,8,4,3,5`
- `grid_x=2,1,7,6,8,4,3,5&grid_o=8,4,3,2,5,7,6,1`

![The compare page for the two grids: they agree on every invariant both sides computed, and the page links to a search for moves that show they are the same Legendrian knot, or for a reason why they are different. The table lists equal values for tb, the Alexander polynomial, the LCH polynomials, the numbers of homotopy classes of augmentations and the ruling polynomials](in_action/web_compare_9_42.png)

Everything agrees. That does not show that the knots are the same, only that these invariants cannot tell them apart.

**Look for moves.** Follow the link "Look for moves that show they are the same Legendrian knot, or for a reason why they are different".

![The page Look for moves between two knots: These are the same Legendrian knot as they are drawn, with their orientations. The program found moves between their grids and checked each one. Below are links to see the moves step by step or to save that page as a file](in_action/web_moves_9_42.png)

Now there is a proof: a list of moves, each of which keeps the Legendrian knot.

**Read the moves.** "See the moves step by step" shows each move with the grid before and after it. In step 6 two columns change places:

![Step 6 of 33, Exchange columns 6 and 7: the grid before and after, with the two columns marked, the reason why their edges can pass each other, and the second grid as the goal](in_action/grid_moves.png)

[Open this page](https://kjtuttle.github.io/legendrian_links/in_action/grid_moves.html) and press Play to see all 33 steps.

**The same in Python:**

```pycon
>>> from legendrian_links.grid_diagrams import GridDiagram
>>> from legendrian_links.grid_equivalence import check_certificate, compare_legendrian_knots
>>> from legendrian_links.move_steps import save_steps
>>> X, O = [8, 4, 3, 2, 5, 7, 6, 1], [2, 1, 7, 6, 8, 4, 3, 5]
>>> knot, reverse = GridDiagram.from_xo(X, O), GridDiagram.from_xo(O, X)
>>> comparison = compare_legendrian_knots(knot, reverse)
>>> comparison.answer
'same'
>>> check_certificate(knot, reverse, comparison)    # replays the moves, without a search
True
>>> path = save_steps('steps.html', knot, reverse, comparison)
```

If the answer is `'undecided'`, nothing is known: the search found no moves, but there may be some. [Comparing Legendrian knots by their grids](comparing_knots.md) explains the three answers and what `'different'` rests on.

## 3. How do rulings count augmentations?

The ruling polynomial can be read off the front, without any disks. It still knows how many augmentations there are. The knot $m(8_{21})$ (`m8_21` in the web app) is a good example, since its augmentations do not all have the same linearized homology.

**List the rulings.** Python lists them one by one, and `save_rulings` draws them:

```pycon
>>> from legendrian_links.ruling_pages import save_rulings
>>> from legendrian_links.rulings import normal_rulings
>>> m8_21 = ll.PlatDiagram(n_strands=6, front_crossings=[1, 1, 3, 3, 2, 2, 1, 3])
>>> [ruling.switches for ruling in normal_rulings(m8_21, rho=0).rulings]
[(1, 2, 3, 7), (1, 3, 4, 8), (1, 3), (1, 8), (3, 7)]
>>> m8_21.ruling_polynomial(rho=0)    # {power of z: number of rulings}
{0: 3, 2: 2}
>>> path = save_rulings('rulings.html', m8_21, rho=0)
```

![The first of five rulings of m(8_21) on its front, with the three eyes in blue, orange and green and the switches at crossings 1, 2, 3 and 7 circled, and a table that says for each crossing what happens there](in_action/rulings.png)

*Each eye has its own color, and the circles mark the switches, where the eyes turn back instead of crossing. [Open this page](https://kjtuttle.github.io/legendrian_links/in_action/rulings.html) to see all five rulings.*

A ruling with $s$ switches gives the term $z^{s - c + 1}$, where $c = 3$ is the number of right cusps. Two rulings have 4 switches and three have 2, so $R(z) = 2z^2 + 3$.

**Count the augmentations.** By a theorem of Henry and Rutherford ([arXiv:1308.4662](https://arxiv.org/abs/1308.4662), Theorem 1.1), the number of augmentations of a knot over the field with $q$ elements is $R(q^{1/2} - q^{-1/2})$ times a power of $q^{1/2}$ that depends only on the degrees of the generators. For this diagram the power is $q^2$. At $z = q^{1/2} - q^{-1/2}$, $z^2 = q - 2 + 1/q$:

| $q$ | $z^2$ | $R(z)$ | $q^2 R(z)$ |
|---|---|---|---|
| 2 | 1/2 | 4 | 16 |
| 3 | 4/3 | 17/3 | 51 |

The search for augmentations finds the same numbers:

```pycon
>>> for q in (2, 3):
...     m8_21.set_lch(coeff_mod=q)
...     print(q, m8_21.lch_dga.n_augs)
2 16
3 51
```

**Look at their homology.** Over $\mathbb{Z}/2$, twelve of the sixteen have the polynomial $q + 2$ and four have $2q + 4 + q^{-1}$, as Melvin and Shrestha found ([arXiv:math/0411206](https://arxiv.org/abs/math/0411206)):

```pycon
>>> m8_21.set_lch(coeff_mod=2, lazy_bilin=True)
>>> counts = m8_21.lch_dga.linearized_poincare_counts()
>>> sorted((number, str(polynomial)) for polynomial, number in counts.items())
[(4, '2*q + 4 + 1/q'), (12, 'q + 2')]
>>> path = save_linearized_homology('homology.html', m8_21, coeff_mod=2)
```

![Step 1 of the linearized homology of m(8_21): chords 5 and 3 cancel. The list on the left groups the augmentations by polynomial, 12 with q + 2 and 4 with 2q + 4 + q⁻¹. Two new arrows appear, from chords 10 and 11 to chord 4](in_action/homology_m8_21.png)

*Here the chords 5 and 3 cancel, which gives two new arrows. [Open this page](https://kjtuttle.github.io/legendrian_links/in_action/homology_m8_21.html) to follow any of the augmentations.*

## 4. What is the symplectic homology after surgery?

Attach 2-handles to the 4-ball along the Hopf link of two unknots with tb = −1. The result is the $A_2$ Milnor fiber, and its symplectic homology has rank 2 in every degree $j \ge 0$ (Etgü and Lekili, [arXiv:1502.07922](https://arxiv.org/abs/1502.07922), Corollary 42). Here $j$ is the program's degree, which stands for $SH^{2-j}$ in the usual cohomological grading. What does the program say?

**In the web app,** draw the Hopf link with 4 strands and the crossings `1,1`, and ask for symplectic homology with the largest weight cap that the web app allows: `http://127.0.0.1:5000/?n_strands=4&crossings=1,1&sh=True&sh_max_weight=10`.

![The results page of the Hopf link: both components have tb −1 and rot 0, the Alexander polynomial is computed only for knots, there are 4 chords, and the ranks of symplectic homology from words of weight at most 10 are 2, 2, 2, 0, 0. Below them: Unmarked values are stable, which is evidence, not proof](in_action/web_symplectic_homology.png)

The last two ranks are 0, though the true ranks are 2. No value is marked "not stable", and still two of them are wrong. The ranks come from words up to a weight cap, and here the words that matter in degrees 3 and 4 are heavier than the cap.

**In Python** there is no limit on the cap, so raise it until the ranks have changed and settled again:

```pycon
>>> from legendrian_links.surgery import compute_symplectic_homology
>>> hopf = ll.PlatDiagram(n_strands=4, front_crossings=[1, 1])
>>> for cap in (10, 14, 18):
...     result = compute_symplectic_homology(hopf, degrees=range(5), max_weight=cap, window=2)
...     print(cap, list(result.h.values()), all(result.h_stable.values()))
10 [2, 2, 2, 0, 0] True
14 [2, 2, 2, 2, 2] False
18 [2, 2, 2, 2, 2] True
```

At cap 18 the ranks in degrees 0 to 4 are those of the theorem. Higher degrees need higher caps:

<img src="figures/sh_heatmap.svg" width="85%" alt="The rank of symplectic homology of the Hopf link for degrees 0 to 6 and caps 6 to 30. Degrees 3 and 4 become 2 at cap 14, and degrees 5 and 6 at cap 22">

The lesson: "stable" means that the last step up changed nothing. Before you rely on a rank, compute it for several caps, and compare with a theorem where there is one. [Symplectic homology](symplectic_homology.md) says when a rank is certified.

## 5. Are these two transverse knots different?

Ng's table of transverse knots ([arXiv:1010.0451v2](https://arxiv.org/abs/1010.0451v2), p. 31) has two braids whose closures have the same knot type $m(7_2)$ and the same self-linking number:

```pycon
>>> from legendrian_links.transverse import Braid, compare_transverse_knots
>>> first = Braid(4, [3, 3, -2, 3, 2, 1, 1, 2, -1])    # k is the generator sigma_k, -k its inverse
>>> second = Braid(4, [3, 3, -2, 3, 2, -1, 2, 1, 1])
>>> first.self_linking, second.self_linking
(1, 1)
>>> result = compare_transverse_knots(first, second)
>>> result.verdict, (result.p, result.lam, result.mu), result.numbers
('different', (3, 2, 1), (0, 5))
```

Over the field with 3 elements, at $\lambda = 2$ and $\mu = 1$, the transverse homology of the first knot has no augmentations and that of the second has 5. (Transverse homology is Ng's invariant of transverse knots, and $\lambda$ and $\mu$ are two parameters of it that are not 0.) This number is an invariant of the transverse knot, so the two are different.

**In the web app.** Ng's table also has a grid for each of the two knots. The page `/transverse` [compares the transverse pushoffs of these grids](https://kjtuttle.github.io/legendrian_links/#/transverse?a=grid_x=6,4,9,8,1,7,3,2,5%26grid_o=9,8,7,5,6,2,1,4,3&b=grid_x=6,4,9,8,2,7,1,5,3%26grid_o=9,8,7,5,6,3,4,2,1). It gives the same numbers, 0 and 5. The answer depends on the orientations: with the other orientation of the first knot, the pushoffs are the same, for both orientations of the second one. The page lists the four choices with a link to each.

**When the numbers agree.** A transverse knot and its transverse mirror always have the same augmentation numbers. For closed 3-braids the program can still decide, by Birman and Menasco's classification ([arXiv:0802.1072v2](https://arxiv.org/abs/0802.1072v2)):

```pycon
>>> first, second = Braid(3, [1, 1, 1, -2, -2, 1, 1, -2]), Braid(3, [1, 1, -2, -2, 1, 1, 1, -2])
>>> result = compare_transverse_knots(first, second)
>>> result.verdict, result.reason.name
('different', 'NEGATIVE_FLYPE')
>>> path = save_steps('flype.html', first, second, result)
```

![A negative flype: the two braids before and after it, with the blocks u, v, w and epsilon marked. A warning says that this step is not a transverse isotopy, and that the two transverse knots are different although they have the same knot type](in_action/negative_flype.png)

*A negative flype keeps the knot type but not the transverse knot. [Open this page](https://kjtuttle.github.io/legendrian_links/in_action/negative_flype.html).*

This answer rests on the published theorem, not on a number that differs. [Transverse knots](transverse.md) has the other answers, for links too.
