# Linearized homology

[Documentation](../README.md) · [How the code works](../code_explanation.md) · Previous: [Homotopy of augmentations and the augmentation category](augmentation_category.md) · Next: [The planar diagram algebra and spectral sequences](planar_diagram_algebra.md)

This page builds on [augmentations](augmentations.md). Papers that the text names without a link are in the [references](reference.md#15-references).

- [7. Linearized and bilinearized homology](#7-linearized-and-bilinearized-homology)
    - [7.1 The idea](#71-the-idea)
    - [7.2 How the code computes it](#72-how-the-code-computes-it)
    - [7.3 A second example: the figure eight knot](#73-a-second-example-the-figure-eight-knot)
    - [7.4 Obstructions to Lagrangian cobordisms](#74-obstructions-to-lagrangian-cobordisms)
    - [7.5 Homology over the integers and its torsion](#75-homology-over-the-integers-and-its-torsion)

The examples on this page share one Python session. It starts with these lines, which also switch off the log
messages:

```pycon
>>> import logging
>>> logging.disable(logging.CRITICAL)
>>> import legendrian_links as ll
>>> pd = ll.PlatDiagram(n_strands=4, front_crossings=[1, 1, 1])    # the right-handed trefoil
>>> hopf = ll.PlatDiagram(n_strands=4, front_crossings=[1, 1])    # the Hopf link of section 2.2
>>> pd.set_lch(coeff_mod=2)
>>> hopf.set_lch(coeff_mod=2)

```

## 7. Linearized and bilinearized homology

### 7.1 The idea

The LCH DGA is hard to compare directly, since it is a non-commutative algebra. An augmentation turns it into
something linear.

Given two augmentations $`\varepsilon_1`$ and $`\varepsilon_2`$, the *bilinearized differential*
$`\partial^{\varepsilon_1, \varepsilon_2}`$ is a linear map on the vector space spanned by the chords. To get it, in
each monomial $`b_1 \cdots b_k`$ of $`\partial a`$:

1. keep one factor $`b_i`$ as it is;
2. replace the factors to its left by their values under $`\varepsilon_1`$, and the factors to its right by their
   values under $`\varepsilon_2`$;
3. add up over $`i`$.

When $`\varepsilon_1 = \varepsilon_2 = \varepsilon`$ this is the *linearized differential*.

$`\partial^{\varepsilon_1, \varepsilon_2}`$ squares to 0, and its homology is the *bilinearized homology* of
[Bourgeois and Chantraine](https://arxiv.org/abs/1210.7367). The set of all linearized homologies over all
augmentations is an invariant of the Legendrian link (Chekanov; Etnyre and Ng, Theorem 4.2), and so is the set of
bilinearized homologies over all ordered pairs (Bourgeois and Chantraine, Theorem 1.1). The
code records each homology as a Poincaré polynomial $`P(q) = \sum_k \dim H_k \, q^k`$.

The signs in $`\partial^{\varepsilon_1, \varepsilon_2}`$ need the parity of each degree. An odd `grading_mod` does not
give one, so the code then needs `coeff_mod=2` and raises `ValueError` otherwise. This matters: for the knot
`PlatDiagram(4, [1, 1, 0, 0, 2, 1])` graded mod 1 over $`\mathbb{Z}/3`$, the linearized differentials do not square to 0.

### 7.2 How the code computes it

- `DGA.bilin_poincare_poly(ε_1, ε_2)` computes the bilinearized homology of one pair of augmentations.
- `dga.set_all_bilin()` does it for every ordered pair and stores the results in
  - `dga.bilin_polys` (one polynomial per ordered pair),
  - `dga.lin_poly_list` (the distinct linearized polynomials), and
  - `dga.bilin_poly_list` (the distinct bilinearized ones).

With `coeff_mod=p` the ranks are computed over $`\mathbb{Z}/p`$.

**No table for the dual complex.** Over a field, the dual (cohomology) complex of each bilinearized complex has the
same ranks degree by degree. So its polynomials would repeat `dga.bilin_polys`, which already has both orders
$`(\varepsilon_1, \varepsilon_2)`$ and $`(\varepsilon_2, \varepsilon_1)`$. (Over $`\mathbb{Z}`$ the dual moves
torsion from $`H_{k-1}`$ to $`H^k`$ but keeps the ranks. `set_augmentations` finds augmentations only over
$`\mathbb{Z}/p`$; section 7.5 is about those over $`\mathbb{Z}`$.)
For the Hopf link, the only augmentation is 0, so the linearized differential is 0 and the homology is the whole
chain complex, with one generator in degree $`-1`$ and three in degree 1:

```pycon
>>> hopf.lch_dga.lin_poly_list, hopf.lch_dga.bilin_poly_list
([3*q + 1/q], [3*q + 1/q])

```

**Linearized only.** When only the linearized polynomials are needed, `lin_only=True` computes the $`n`$ complexes
with $`\varepsilon_1 = \varepsilon_2`$ and skips the other $`n^2 - n`$. It is an argument of `PlatDiagram` and of
`DGA`, and a URL argument of the web app. Then `bilin_poly_list` is `None`. For the trefoil's 5 augmentations that is 5
complexes instead of 25:

```pycon
>>> trefoil_lin = ll.PlatDiagram(n_strands=4, front_crossings=[1, 1, 1], lin_only=True)
>>> trefoil_lin.set_lch(coeff_mod=2)
>>> len(trefoil_lin.lch_dga.bilin_polys), trefoil_lin.lch_dga.lin_poly_list, trefoil_lin.lch_dga.bilin_poly_list
(5, [q + 2], None)
>>> len(pd.lch_dga.bilin_polys), pd.lch_dga.bilin_poly_list
(25, [1, q + 2])

```

**Implementation note.** A DGA can have thousands of augmentations, and then millions of ordered pairs, so
`set_all_bilin` handles many pairs at a time with numpy. Step 1 is in `algebra/dga.py`, steps 2 to 4 in
`algebra/bilinearized.py`.

![Four boxes in a row. 1, slots, once per DGA: 1 run, 10 places where a word can contribute. 2, factors, once per distinct word: 7 runs, the values of the word at all 5 augmentations. 3, differentials, once per block of pairs: 1 run, sums of the left factor of e1 times the right factor of e2. 4, ranks, per block and degree: 1 run, 25 ranks at once, here only from degree 1 to 0. Below, one slot: the word {1}{2}{3} of the differential of {4} with {2} kept, e1 applied to {1} on its left and e2 to {3} on its right, adding 1 times e1({1}) times e2({3}) to the coefficient of {2}. The results are lin_poly_list [q + 2] and bilin_poly_list [1, q + 2]](../figures/bilinearized_pipeline.svg)

*The four steps below, with how often each runs for the trefoil over $`\mathbb{Z}/2`$: its differentials have 10
slots with 7 distinct words around the kept letters (one is the empty word), it has 5 augmentations and so 25 ordered
pairs, which fit into one block, and its generators lie in degrees 0 and 1, so each pair has one matrix to reduce.*

1. **Slots, once per DGA.** `DGA.bilinearized_slots` lists the places where a term of a differential can contribute
   to a bilinearized differential. A term $`c\, w_1 \cdots w_k`$ of $`\partial g`$ contributes
   $`c\, \varepsilon_1(w_1 \cdots w_{i-1})\, \varepsilon_2(w_{i+1} \cdots w_k)`$ to the coefficient of $`w_i`$ in
   $`\partial^{\varepsilon_1, \varepsilon_2} g`$. An augmentation is 0 outside degree 0, so this can only be nonzero
   when every letter except $`w_i`$ has degree 0. Each such pair (term, $`i`$) is a *slot*
   $`(g, w_i, c, w_1 \cdots w_{i-1}, w_{i+1} \cdots w_k)`$, and every other pair is dropped before any augmentation is
   looked at. Generators are numbered by their position, and the differentials are read once into tuples of these
   numbers, so after this step the code works with integers until it writes out the Poincaré polynomial.
2. **Factors, once per distinct word.** An augmentation $`\varepsilon`$ gives each slot a *left factor*
   $`c\, \varepsilon(w_1 \cdots w_{i-1})`$ and a *right factor* $`\varepsilon(w_{i+1} \cdots w_k)`$. The values of all
   augmentations are the columns of one array, with a row for each generator. Multiplying the rows of the letters of a
   word mod $`p`$ gives its value at every augmentation at once. The same words come up in many slots, and each is
   computed only once.
3. **Differentials, once per block of pairs.** For a pair $`(\varepsilon_1, \varepsilon_2)`$ the coefficient of
   $`w_i`$ in $`\partial^{\varepsilon_1, \varepsilon_2} g`$ is the sum, over the slots of $`g`$ and $`w_i`$, of the left
   factor of $`\varepsilon_1`$ times the right factor of $`\varepsilon_2`$. So the table of this coefficient, with a row
   for each $`\varepsilon_1`$ and a column for each $`\varepsilon_2`$, is a matrix product. It has one bit per pair over
   $`\mathbb{Z}/2`$, and one small integer per pair over $`\mathbb{Z}/p`$ for odd $`p`$. To bound the memory, the code takes
   a block of rows at a time, about `BLOCK_PAIRS` pairs. The same products of tables check $`\partial^2 = 0`$ for every
   pair, which can fail in the tensor algebra ([section 9.5](planar_diagram_algebra.md#95-which-algebra)).
4. **Ranks, once per block and degree.** For each degree $`k`$, the matrix of $`\partial`$ from degree $`k`$ to degree
   $`k - 1`$ has these tables as its entries. One Gaussian elimination works on all pairs at once, and each pair has its
   own pivots: `lane_ranks` of `algebra/bitsliced.py` over $`\mathbb{Z}/2`$, and `batch_ranks_mod_p` over
   $`\mathbb{Z}/p`$. Then
   $`\dim H_k = \dim C_k - \mathrm{rank}\, \partial_k - \mathrm{rank}\, \partial_{k+1}`$. Many pairs have the same
   ranks, and each Poincaré polynomial is made once for all of them.

**One pair at a time.** `bilin_poincare_poly` takes the same steps for a single pair: `DGA.bilinearized_factors` gives
the factors of one augmentation, and the ranks come from sparse integer columns and the sparse elimination of
`surgery/sparse_rank.py` (`rank_mod_p`). The tests compare the two. `set_all_bilin` goes
through the pairs in this way only with `spec_poly`, since a spectral sequence needs more than these ranks, and for
augmentations to $`\mathbb{Z}`$ that were set by hand (`coeff_mod=0`), where the ranks are over $`\mathbb{Q}`$.

**The older sympy path.** The older path through sympy is still there, and the tests use it as a separate check.

- `Differential.bilinearize(ε_1, ε_2)` computes $`\partial^{\varepsilon_1, \varepsilon_2}`$ of one generator as a
  linear expression, by substituting $`\varepsilon_1`$ to the left and $`\varepsilon_2`$ to the right of each factor.
- `ChainComplex` collects these into matrices (`LinearMap`), one per degree, and computes their ranks by row
  reduction mod $`p`$ (`Matrix.set_row_echelon`, with integer numpy arrays).

The tests check that it gives the same polynomials as `bilin_poincare_poly`.

The [trefoil walkthrough](../trefoil_walkthrough.md) (step 11) goes through the matrices for the trefoil, and shows a pair of
augmentations whose bilinearized homology differs from both linearized ones.

#### Cancelling generators of the DGA first

`DGA.destabilized()` cancels pairs of generators of the DGA before its augmentations are counted. This is Chekanov's
destabilization, in `algebra/destabilize.py`. The counts for the whole DGA are those for the smaller one times a power
of $`p`$. [Cancelling generators first](../linearized_homology.md#cancelling-generators-first) shows how to use it.

This is not the cancelling of the next part. There one augmentation is fixed, and pairs of generators of its linearized
complex cancel. Here generators of the DGA cancel, before any augmentation is known.

**One step.** Let $`p`$ be `coeff_mod` and $`m`$ be `grading_mod`. "Degree 0" means 0 mod $`m`$, and 0 itself if
$`m = 0`$. Take generators $`a`$ and $`b`$ with

```math
\partial a = u b + v, \qquad u \not\equiv 0 \pmod p,
```

where $`v`$ is the rest of $`\partial a`$. Suppose that the generators can be put in an order in which every
$`\partial g`$ has only letters before $`g`$, and $`v`$ has only letters before $`b`$. Then $`a`$ goes to 0 and $`b`$ to
$`-u^{-1} v`$: in every other $`\partial g`$, each word with an $`a`$ is dropped, and every $`b`$ is replaced in its
place. There are no other signs, because $`b`$ and $`v`$ have the same degree. The code repeats this for as long as it
can.

**Why it is allowed.** Replace $`a`$ by $`u^{-1} a`$. This is an isomorphism of DGAs, and now
$`\partial a = b + u^{-1} v`$. This is the case of Move III: the DGA is then tame isomorphic to the smaller one with two
more generators $`e_1`$ and $`e_2`$, where $`\vert e_1 \vert = \vert a \vert`$, $`\partial e_1 = e_2`$ and
$`\partial e_2 = 0`$. Over $`\mathbb{Z}/2`$ this is in Chekanov
([arXiv:math/9709233](https://arxiv.org/abs/math/9709233), pp. 23–24), and with signs in Etnyre, Ng and Sabloff
([arXiv:math/0101145](https://arxiv.org/abs/math/0101145), Section 6.3, pp. 14–15).

**Why the order is needed.** The proof in these papers builds the isomorphism one generator at a time, from the lowest
to the highest. There the order is the one by height. Here it is enough that no generator leads to itself when one goes
from each $`g`$ to the letters of $`\partial g`$, and that no letter of $`v`$ is $`b`$ or leads to $`b`$. In the smaller
DGA again no generator leads to itself, so the step can be repeated.

**The number of augmentations.** An augmentation of the smaller DGA with $`e_1`$ and $`e_2`$ added is 0 on
$`e_2 = \partial e_1`$. Its value on $`e_1`$ depends on the degree of $`a`$:

- If this degree is 0 mod $`m`$, the value is free. So the pair multiplies the number of augmentations by $`p`$. In the
  whole DGA, the value of $`a`$ is free and that of $`b`$ is forced.
- Otherwise the value is 0, as on every generator whose degree is not 0. So the pair does not change the number.

With $`k`$ pairs of the first kind, the whole DGA has $`p^k`$ times as many augmentations as the smaller one. This
$`p^k`$ is `multiplier`. For $`\mathbb{Z}/2`$ this is in Ng and Sabloff
([arXiv:math/0503168](https://arxiv.org/abs/math/0503168), p. 3).

**The linearized homology.** The isomorphism takes the augmentations and their linearized complexes to each other. The
pair $`e_1 \to e_2`$ adds a summand without homology (Chekanov, Lemmas 4.1 and 4.4, pp. 10–11, over $`\mathbb{Z}/2`$).
So the homology does not change, and the number of augmentations with a given Poincaré polynomial is also $`p^k`$ times
that for the smaller DGA.

**Pairs that stay.** Replacing $`b`$ can make the differentials longer. A pair that would make them too long stays
(`max_terms` of `destabilize.destabilize`). Cancelling fewer pairs never changes the answer.

**An example by hand.** Take $`p = 5`$, with $`x, y, b`$ of degree 0, $`a, s, z`$ of degree 1 and $`w`$ of degree 2. Let

```math
\begin{aligned}
\partial a &= 2b + xy + 1, & \partial s &= x, \\
\partial z &= bxb, & \partial w &= 2bs + xys + s - ax,
\end{aligned}
```

and let the other differentials be 0.

1. Cancel $`(a, b)`$. Here $`u = 2`$ and $`-u^{-1} = 2`$ mod 5, so $`b`$ goes to $`2(xy + 1) = 2 + 2xy`$. Then
   $`\partial z = 4x + 4xxy + 4xyx + 4xyxxy`$. In $`\partial w`$ the word $`ax`$ is dropped and $`2bs`$ becomes
   $`4s + 4xys`$, so $`\partial w = 5s + 5xys = 0`$.
2. Cancel $`(s, x)`$. Now $`x`$ goes to 0, so $`\partial z = 0`$.

This leaves $`y, z, w`$ with $`\partial = 0`$. With `grading_mod` 1 every degree is 0 mod 1. So $`y, z, w`$ can have any
values, which gives $`5^3 = 125`$ augmentations, and each of the two pairs multiplies by 5. The whole DGA has
$`25 \cdot 125 = 3125`$ augmentations. The code cancels $`(s, x)`$ first and then $`(a, b)`$, with the same result.

#### Cancelling pairs, and the page that shows it

`linearized_homology_page` in `linearized_pages.py` makes an HTML page of the linearized homology of a plat in
$`\mathbb{R}^3`$ over $`\mathbb{F}_p`$, at $`t_j = -1`$, and `save_linearized_homology` writes it to a file. The web app
shows the same page at `/linearized`, through `web/plat_pages.py`. The page shows the linearized complex of an
augmentation and then cancels one pair of chords after the other. The augmentations are $`\mathbb{Z}`$-graded:
$`\varepsilon`$ is 0 on every chord of nonzero degree. A plat with none can still have ungraded ones, and the page does
not look for those.

**The arrows.** Let $`d(x, y)`$ be the coefficient of $`y`$ in the linearized differential of $`x`$. There is an arrow
$`x \to y`$ if it is not 0. It goes from a degree $`k`$ to the degree $`k - 1`$. The linearized differential is the
linear part of $`\phi_\varepsilon \partial \phi_\varepsilon^{-1}`$ with $`\phi_\varepsilon(x) = x + \varepsilon(x)`$
(Etnyre and Ng, [arXiv:1811.10966v5](https://arxiv.org/abs/1811.10966), Section 4.1). So a term
$`c\, w_1 \cdots w_k`$ of $`\partial x`$ adds
$`c\, \varepsilon(w_1) \cdots \varepsilon(w_{i-1})\, \varepsilon(w_{i+1}) \cdots \varepsilon(w_k)`$ to $`d(x, w_i)`$ for
each $`i`$. A letter that is twice in a word counts at each of its places.

**One step.** Take an arrow $`a \to b`$ with $`u = d(a, b)`$. In a field $`u`$ is invertible. The chords $`a`$ and
$`b`$ go away with all their arrows, and for all other chords $`z`$ and $`w`$

```math
d'(z, w) = d(z, w) - d(z, b)\, u^{-1}\, d(a, w).
```

The new complex is homotopy equivalent to the old one (Bar-Natan,
[arXiv:math/0606318v1](https://arxiv.org/abs/math/0606318v1), Lemma 4.2). Exactly the arrows $`z \to w`$ with
$`z \to b`$ and $`a \to w`$ change. They can appear, get another coefficient or vanish.

**The order.** Each step cancels the first arrow $`a \to b`$ that is there, sorted by the degree of $`a`$ from high to
low, then by the number of $`a`$, then by the number of $`b`$. When no arrow is left, the differential is 0, and the
chords that are left give the homology: each one of degree $`k`$ adds $`q^k`$ to the Poincaré polynomial. Which chords
are left depends on the order. How many are left in each degree does not, as this is the dimension of the homology.

**The cycles.** A chord that is left need not be a cycle of the first complex. It stands for the class of a cycle
$`r_z`$. To find it, start with $`r_x = x`$ for all chords. When $`a`$ and $`b`$ cancel, $`r_z`$ becomes
$`r_z - u^{-1} d(z, b)\, r_a`$ for all other $`z`$, with the $`d`$ from before the step. This follows the map
$`g(z) = z - u^{-1} d(z, b)\, a`$ from the new complex to the old one, a homotopy equivalence by the change of basis in
the proof of Bar-Natan's lemma. So at the end the classes of the $`r_z`$ are a basis of the homology.

`cancel_pairs` in `algebra/cancelling.py` does this for a complex with numbered generators. Take the trefoil over
$`\mathbb{F}_2`$ with the augmentation that is 1 on chord 3 only:

```pycon
>>> from legendrian_links.algebra.cancelling import cancel_pairs
>>> on_3 = next(aug for aug in pd.lch_dga.augmentations if pd.lch_dga.exact_values(aug) == [0, 0, 1, 0, 0])
>>> linearized = pd.lch_dga.get_bilin_differential(on_3, on_3)
>>> {str(x): str(d.expression) for x, d in linearized.items() if d.expression != 0}
{'{4}': '{1} + {3}', '{5}': '{1} + {3}'}
>>> cancelled = cancel_pairs({1: 0, 2: 0, 3: 0, 4: 1, 5: 1}, {(4, 1): 1, (4, 3): 1, (5, 1): 1, (5, 3): 1}, 2)
>>> cancelled.steps
(Step(pair=(4, 1), unit=1, changes=(Change(source=5, target=3, before=1, after=0),)),)
>>> cancelled.left, cancelled.cycles
((2, 3, 5), (((2, 1),), ((3, 1),), ((4, 1), (5, 1))))

```

The chords 4 and 1 cancel, and the arrow $`5 \to 3`$ vanishes, as $`1 - 1 \cdot 1 \cdot 1 = 0`$. Two chords of degree 0
and one of degree 1 are left, so $`P(q) = q + 2`$. Chord 5 stands for the cycle $`5 + 4`$.

**The list.** The number of all augmentations comes from the sweep of the front (`aug_sweep.plat_count`), before any is
listed. If there are more than `max_augmentations`, there is a `ValueError` with their number, so a page never has only
a part of the polynomials. The list comes from the solver, sorted by the values $`0, \dots, p - 1`$ at the chords 1, 2
and so on. The augmentations are grouped by their polynomials, and the page shows the first `per_polynomial` of each group.
If one augmentation is given, nothing is counted or listed.

**The check.** Before the page is made, `check_page` checks what the page shows. It uses no code from
`algebra/cancelling.py` but its types:

- The list has as many augmentations as the sweep counted, and none is there twice. Each one is an augmentation, and has
  the polynomial of its group, computed again from the ranks. The groups and the augmentations in them are in their
  order.
- The first complex is the same from the sympy path and from the slots and factors above. Its arrows lower the degree by
  1, and $`d^2 = 0`$.
- Each step cancels the first arrow, and $`d(g(z)) = g(d'(z))`$ holds for each chord $`z`$ that stays, compared at all
  chords. This holds for the right $`d'`$ only, as $`g(z)`$ contains $`z`$ once and no other chord that stays.
- At the end there is no arrow, and the number of chords in each degree is that of `bilin_poincare_poly`. Each $`r_z`$
  is the image of $`z`$ under all the maps $`g`$ and a cycle of the first complex, and the $`r_z`$ are linearly
  independent modulo the image of $`d`$.

If something is wrong, there is a `RuntimeError` and no file.

### 7.3 A second example: the figure eight knot

The figure eight knot has a plat with 4 strands and 7 front crossings.

- Its LCH DGA has 9 generators.
- The diagram has 29 disks, 14 of them with one positive corner, which are the ones LCH counts.
- The knot has 2 augmentations to $`\mathbb{Z}/2`$, both with linearized polynomial $`2q + q^{-1}`$.

Passing `lazy_lch=False` builds the LCH DGA right away, with the default `coeff_mod=2`:

```pycon
>>> fig8 = ll.PlatDiagram(n_strands=4, front_crossings=[1, 2, 2, 0, 0, 1, 1], lazy_lch=False)
>>> len(fig8.chords), len(fig8.disks), fig8.lch_dga.n_augs, fig8.lch_dga.lin_poly_list
(9, 29, 2, [2*q + 1/q])
>>> sorted(fig8.lch_dga.gradings.values())
[-1, -1, 0, 0, 0, 1, 1, 1, 1]

```

```pycon
>>> fig8.knots[0]['tb']
-3

```

**A sanity check on gradings.** Both Euler characteristics are $`-3`$, which is also $`tb`$:

- the chain complex has $`2`$ generators in degree $`-1`$, $`3`$ in degree 0 and $`4`$ in degree 1, giving
  $`-2 + 3 - 4`$;
- the homology, $`2q + q^{-1}`$, gives $`-2 - 1`$.

For a knot, the Euler characteristic of the LCH chain complex is always $`tb`$ (Etnyre and Ng's survey, section 3),
which makes this a useful check on gradings.

### 7.4 Obstructions to Lagrangian cobordisms

`cobordisms.cobordism_test(bottom, top)` looks for a published reason why there is no exact Lagrangian cobordism from a
Legendrian knot $`\Lambda_-`$, the bottom knot, up to a Legendrian knot $`\Lambda_+`$, the top knot. Pan is always
[arXiv:1606.05884v2](https://arxiv.org/abs/1606.05884v2), with the numbers of that version.

**The cobordisms.** Both knots are in $`\mathbb{R}^3`$ and have rotation number 0. Let
$`\alpha = dz - y\,dx`$. A *cobordism* from $`\Lambda_-`$ to $`\Lambda_+`$ is here a surface $`S`$ in
$`(\mathbb{R}_s \times \mathbb{R}^3, d(e^s \alpha))`$ with these properties:

- it is $`(-\infty, -N) \times \Lambda_-`$ below some level $`-N`$ and $`(N, \infty) \times \Lambda_+`$ above $`N`$, and
  compact in between;
- it is *exact Lagrangian*: $`e^s \alpha`$ restricted to $`S`$ is $`d\psi`$ for a function $`\psi`$ on $`S`$ that is
  constant below $`-N`$ and constant above $`N`$ (Pan, Definition 2.1);
- it is connected and orientable, and has Maslov number 0.

The function says nothing about other surfaces. The order of the knots matters, as the second example below shows.

**What an answer means.** Each test checks a condition that holds whenever there is a cobordism. If the condition fails,
there is none, and `obstruction` names the test. If no test finds a reason, `obstruction` is `None`. This does not mean
that a cobordism exists.

**The five tests** run in this order, and the first reason ends the function.

1. `TB`. $`tb(\Lambda_+) - tb(\Lambda_-) = -\chi(S)`$ (Chantraine, Theorem 1.3). As $`S`$ is connected and orientable
   with two boundary circles, $`-\chi(S) = 2g`$, where $`g \ge 0`$ is its genus. So there is no cobordism if
   $`tb(\Lambda_+) < tb(\Lambda_-)`$. Otherwise the genus must be $`g = (tb(\Lambda_+) - tb(\Lambda_-))/2`$, and all the
   later tests use this $`g`$.
2. `ALEXANDER`, only for $`g = 0`$. Then $`S`$ is a smooth concordance, so $`\Lambda_+ \# -\Lambda_-`$ is a slice knot
   (Fox and Milnor, Section 3), and the product $`D`$ of the two Alexander polynomials is $`f(t) f(1/t)`$ up to a sign
   and a power of $`t`$, for an integer polynomial $`f`$ (Fox and Milnor, Theorem 2). For a factor $`u`$ of $`D`$ let
   $`u^*(t) = t^{\deg u} u(1/t)`$. As $`D`$ is symmetric, $`u`$ and $`u^*`$ have the same multiplicity in $`D`$.
   As $`D(1) = 1`$, $`D`$ has no constant factor other than 1 and $`-1`$. So $`D`$ has the form above exactly when every
   irreducible factor with $`u^* = \pm u`$ has even multiplicity. The code factors $`D`$ over the integers and checks
   this (`satisfies_fox_milnor`).
3. `RULINGS`. Let $`R_\pm`$ be the $`\mathbb{Z}`$-graded ruling polynomials of $`\Lambda_\pm`$ ([section 6.4](augmentations.md#64-rulings-counting-augmentations-without-solving)). For every
   prime power $`q`$,

```math
R_-(z) \le q^g R_+(z) \quad \text{at } z = q^{1/2} - q^{-1/2}
```

   (Pan, Corollary 5.18). Pan assumes that $`S`$ is spin, which every orientable surface is. Pan's polynomials are those
   of [section 6.4](augmentations.md#64-rulings-counting-augmentations-without-solving) divided by $`z`$. This does not change the inequality, because $`z > 0`$.
4. `HOMOLOGY`, over $`\mathbb{F}_p`$ for each $`p`$ in `primes`. For each linearized homology $`h`$, the number of
   homotopy classes of augmentations of $`\Lambda_-`$ with homology $`h`$ is at most the number of classes of
   $`\Lambda_+`$ whose homology is $`h`$ with $`2g`$ added to the dimension in degree 0 (Pan, Theorem 5.15 and Corollary
   5.6).
5. `PAIRS`, over $`\mathbb{F}_p`$ for each $`p`$ in `primes`. Take two different classes $`a`$ and $`b`$ of
   $`\Lambda_-`$ and the dimensions of $`H^*\mathrm{Hom}_+`$ ([section 6.6](augmentation_category.md#66-the-augmentation-category)) of $`(a, a)`$, $`(b, b)`$, $`(a, b)`$ and
   $`(b, a)`$, each with $`2g`$ added in degree 1. Then some two different classes of $`\Lambda_+`$ have exactly these
   four dimensions, in this order (Pan, Theorems 5.5 and 5.15).

**How `RULINGS` is decided for all prime powers.** The surface of a $`\mathbb{Z}`$-graded ruling of a knot is orientable
with one boundary circle, so only even powers of $`z`$ occur, and $`z^2 = (q - 1)^2/q`$ is a rational function of $`q`$.
Let $`2m`$ be the largest power of $`z`$ in $`R_-`$ and $`R_+`$. Then

```math
P(q) = q^m R_-(z) - q^{g+m} R_+(z)
```

is a polynomial in $`q`$ with integer coefficients, and the inequality fails at $`q`$ exactly when $`P(q) > 0`$.
`failing_prime_power` finds the smallest prime power where it fails, or shows that there is none, in integers:

- If $`P = 0`$, the inequality never fails.
- If the leading coefficient of $`P`$ is positive, $`P(q) > 0`$ for all large $`q`$. There are infinitely many prime
  powers, so the search from $`q = 2`$ upwards ends.
- If the leading coefficient $`c`$ is negative, no real root of $`P`$ is larger than Cauchy's bound $`1 + M/|c|`$, where
  $`M`$ is the largest absolute value of a coefficient. So $`P(q) < 0`$ for all larger $`q`$, and the search stops
  there.

**Why `HOMOLOGY` and `PAIRS` hold.** Pan states the two theorems separately. Together they give both tests, because they
are about the same map on augmentations. The steps below, which combine them, have not been verified by a person. Let $`S`$ be a cobordism of genus $`g`$, and fix the field $`\mathbb{F}_p`$.

*Step 1, one map for all augmentations.* $`S`$ is orientable, so it is spin, and it induces a DGA map $`\phi`$ over
$`\mathbb{F}_p`$ from the DGA of $`\Lambda_+`$ to that of $`\Lambda_-`$ (Pan, Section 2.2). This map depends on choices,
such as an almost complex structure and a path on $`S`$ between the base points. Make them once, and keep $`\phi`$. For
every augmentation $`a`$ of $`\Lambda_-`$ this gives the augmentation $`a^+ = a \circ \phi`$ of $`\Lambda_+`$, the one
*induced by* $`S`$ in both theorems. It depends only on $`a`$, and not on a second augmentation that $`a`$ is paired
with.

*Step 2, the map on classes.* The same $`\phi`$ induces an $`A_\infty`$ functor
$`\mathcal{A}ug_+(\Lambda_-) \to \mathcal{A}ug_+(\Lambda_+)`$ that is $`a \mapsto a^+`$ on objects. On cohomology it
respects products and sends units to units (Pan, proof of Theorem 5.15), so it takes isomorphisms to isomorphisms: if
$`a \cong a'`$, then $`a^+ \cong a'^+`$. So $`F([a]) = [a^+]`$ is a well-defined map from the isomorphism classes of
$`\Lambda_-`$ to those of $`\Lambda_+`$. Theorem 5.15 says that $`a^+ \cong b^+`$ implies $`a \cong b`$, which means
that $`F`$ is injective. For a knot these classes are the homotopy classes of [section 6.5](augmentation_category.md#65-homotopy-of-augmentations).

*Step 3, the dimensions.* Let $`a`$ and $`b`$ be any two augmentations of $`\Lambda_-`$, equal or not. By Theorem 5.5,
with $`-\chi(S) = 2g`$,

```math
\dim H^k\mathrm{Hom}_+(a^+, b^+) = \dim H^k\mathrm{Hom}_+(a, b) +
\begin{cases} 2g & \text{if } k = 1, \\ 0 & \text{otherwise.} \end{cases}
```

The theorem may be applied to $`(a, a)`$, $`(b, b)`$, $`(a, b)`$ and $`(b, a)`$. By step 1, the same two augmentations
$`a^+`$ and $`b^+`$ occur in all four cases.

*Step 4, any member of a class will do.* Composing with an isomorphism on either side is a linear isomorphism of
$`H^*\mathrm{Hom}_+`$ ([section 6.6](augmentation_category.md#66-the-augmentation-category)). So these dimensions depend only on the classes of the two augmentations, and one
augmentation from each class is enough, for $`\Lambda_+`$ as well as for $`\Lambda_-`$.

*`HOMOLOGY` follows.* $`\dim H^k\mathrm{Hom}_+(a, a)`$ is the dimension of the linearized homology of $`a`$ in degree
$`1 - k`$ (NRSSZ, Section 5.2). So step 3 for $`(a, a)`$ says that the linearized homology of $`a^+`$ is that of $`a`$
with $`2g`$ added in degree 0, which is Corollary 5.6. Let $`h'`$ be $`h`$ with $`2g`$ added in degree 0. Then $`F`$
maps the classes with homology $`h`$ into the classes with homology $`h'`$. As $`F`$ is injective, there are at least as
many of the second kind as of the first.

*`PAIRS` follows.* Let $`[a] \ne [b]`$. Then $`F([a]) \ne F([b])`$, because $`F`$ is injective. By step 3 this ordered
pair of different classes of $`\Lambda_+`$ has the four dimensions of $`(a, a)`$, $`(b, b)`$, $`(a, b)`$ and $`(b, a)`$
with $`2g`$ added in degree 1. So if no ordered pair of different classes of $`\Lambda_+`$ has all four at once, there
is no cobordism.

**How the code finds the classes.**

- It uses the DGA with $`t = -1`$. This misses nothing, because every $`\mathbb{Z}`$-graded augmentation of a knot to a
  field sends $`t`$ to $`-1`$ ([section 6.2](augmentations.md#62-setting-t_j---1)).
- The number of augmentations over $`\mathbb{F}_p`$ follows from the ruling polynomial ([section 6.4](augmentations.md#64-rulings-counting-augmentations-without-solving)), so it is known
  before a DGA is built (`augmentation_number`). If it is above `max_augmentations` for one of the knots, both tests are
  skipped for this $`p`$. Otherwise the sweep of [section 6.8](augmentations.md#68-listing-augmentations-by-a-sweep-of-the-front) lists the augmentations. If a sweep of the front reaches
  its own limit, both tests are skipped as well.
- `HOMOLOGY` takes the numbers of classes from `homotopy_class_counts` ([section 6.5](augmentation_category.md#65-homotopy-of-augmentations)).
- `PAIRS` takes one augmentation from each class and the dimensions from `hom_dimension_table` ([section 6.6](augmentation_category.md#66-the-augmentation-category)). It is
  skipped if one of the knots has more than `max_classes` classes. If $`\Lambda_-`$ has fewer than two classes there is
  nothing to compare, and the test counts as done.
- `HOMOLOGY` runs for all $`p`$ before `PAIRS` does. If $`\Lambda_-`$ has no $`\mathbb{Z}`$-graded ruling, it has no
  augmentation over any field, and both tests count as done for every $`p`$.
- Two numbers are found in two ways: the number of augmentations and, in `PAIRS`, the number of classes with each
  linearized homology. If the two ways disagree, there is a bug, and the function raises `RuntimeError` instead of
  giving an answer.

The result lists the tests that were done in `tested` and those that a limit left out in `skipped`. `ALEXANDER` for
$`g > 0`$ is in neither, because it does not apply.

**Two examples from Pan's paper.** There is no cobordism from $`6_1`$ up to $`4_1`$ (Proposition 5.7). The knot `fig8`
of section 7.3 is the $`4_1`$:

```pycon
>>> from legendrian_links.cobordisms import cobordism_test
>>> knot_6_1 = ll.PlatDiagram(n_strands=4, front_crossings=[1, 2, 2, 0, 0, 0, 0, 1, 1])
>>> result = cobordism_test(knot_6_1, fig8)
>>> result.obstruction.name, result.tb, result.genus
('HOMOLOGY', (-5, -3), 1)
>>> result.p, result.homology, result.class_counts
(2, {-1: 2, 1: 3}, (1, 0))

```

Over $`\mathbb{F}_2`$, $`6_1`$ has one class, with the linearized polynomial $`3q + 2q^{-1}`$. A cobordism would have
genus 1, so $`4_1`$ would need a class with $`3q + 2 + 2q^{-1}`$. It has none, since its only linearized polynomial is
$`2q + q^{-1}`$ (section 7.3).

There is a cobordism from the unknot up to $`m(9_{46})`$, but none back (proof of Theorem 5.19). The knot is `K9_46` in
`links.json`. Both knots have $`tb = -1`$, so a cobordism has genus 0. Their ruling polynomials are 2 and 1, so
$`P(q) = 2 - 1 = 1`$ is positive for every $`q`$:

```pycon
>>> from legendrian_links.rulings import ruling_polynomial
>>> unknot = ll.PlatDiagram(n_strands=2, front_crossings=[])
>>> m9_46 = ll.PlatDiagram(n_strands=8, front_crossings=[1, 3, 5, 2, 4, 2, 3, 4, 4, 5, 1, 2, 3, 0, 1])
>>> ruling_polynomial(m9_46), ruling_polynomial(unknot)
({0: 2}, {0: 1})
>>> result = cobordism_test(m9_46, unknot)
>>> result.obstruction.name, result.genus, result.q
('RULINGS', 0, 2)
>>> result = cobordism_test(unknot, m9_46)
>>> print(result.obstruction)
None
>>> [step.test.name for step in result.tested], result.skipped
(['TB', 'ALEXANDER', 'RULINGS', 'HOMOLOGY', 'PAIRS'], ())

```

In the last case all five tests were done and none found a reason. That there is a cobordism is known from Pan's
construction, and not from this answer.

### 7.5 Homology over the integers and its torsion

Over a field, homology is a list of dimensions. Over $`\mathbb{Z}`$ it is a list of groups, and these can have torsion.
`algebra/integral.py` computes them for a Legendrian knot in $`\mathbb{R}^3`$ with rotation number 0. The sources are

- **LN:** Lipshitz and Ng, [arXiv:2308.13482v2](https://arxiv.org/abs/2308.13482v2);
- **BC:** Bourgeois and Connolly, [arXiv:2510.22360v1](https://arxiv.org/abs/2510.22360v1).

**Definitions.** An augmentation to $`\mathbb{Z}`$ is a ring map $`\varepsilon \colon \mathcal{A} \to \mathbb{Z}`$ that is
0 on every chord of nonzero degree and satisfies $`\varepsilon(\partial a) = 0`$ for every chord $`a`$ (LN, Section 2.1).
For a knot $`\varepsilon(t) = -1`$, because this holds for fields by Leverson's theorem (LN, Section 2.1). The linearized
and bilinearized differentials are those of section 7.1, now on the free abelian group spanned by the chords (BC, Sections
2.2 and 2.3), and

```math
H_k = \ker \partial_k / \mathrm{im}\, \partial_{k+1}.
```

The collection of these graded groups over all augmentations is an invariant of the knot, and so is the one over all
ordered pairs (BC, Sections 2.2 and 2.3).

**Example.** Bourgeois and Connolly's Example 4.1 is a pair of augmentations of the trefoil with
$`H_0 = \mathbb{Z} \oplus \mathbb{Z}/n`$ and nothing in other degrees. Each of the two alone has the homology
$`\mathbb{Z}`$ in degree 1 and $`\mathbb{Z}^2`$ in degree 0 (BC, Section 3.2). Their three crossings have the other sign, so
their values $`-1`$ and $`n`$ are $`1`$ and $`-n`$ here. The sign of $`n`$ does not change the groups:

```pycon
>>> trefoil_z = ll.PlatDiagram(n_strands=4, front_crossings=[1, 1, 1], lazy_disks=True)
>>> trefoil_z.set_lch(coeff_mod=0, lazy_augs=True, lazy_bilin=True)
>>> dga_z = trefoil_z.lch_dga
>>> x1, x2, x3 = dga_z.get_generators_by_grading(0)
>>> e_1, e_2 = {x1: 1}, {x1: 1, x2: 6}
>>> dga_z.integral_homology(e_1, e_2)
{0: Z + Z/6}
>>> dga_z.integral_homology(e_1), dga_z.integral_homology(e_2)
({1: Z, 0: Z^2}, {1: Z, 0: Z^2})

```

**Checking an augmentation.** `DGA.is_augmentation` tests both conditions of the definition for every generator, and
`integral_homology` refuses values that fail, with the first generator where they do. The constant term of $`\partial a`$
matters here: the zero map is not an augmentation of the trefoil, since $`\partial`$ of a right cusp has the term 1.

```pycon
>>> dga_z.is_augmentation(e_2), dga_z.is_augmentation({})
(True, False)
>>> dga_z.integral_homology({})
Traceback (most recent call last):
ValueError: aug_1 is not an augmentation: the differential of {4} is sent to 1, not to 0

```

**Computing the groups.** The slots of section 7.2 give the matrix of each $`\partial_k`$ as sparse columns of integers.

1. `homology_groups` checks that $`\partial`$ lowers the degree by 1 and that $`\partial^2 = 0`$.
2. `invariant_factors` makes each matrix diagonal by row and column operations. The pivot is always an entry of smallest
   absolute value, so the entries 1 and $`-1`$ come first. If the pivot does not divide its row and column, a smaller
   entry is left and becomes the next pivot.
3. The diagonal entries need not divide each other. `divisibility_chain` replaces two entries $`a, b`$ by
   $`\gcd(a, b), \mathrm{lcm}(a, b)`$ until each divides the next one, since
   $`\mathbb{Z}/a \oplus \mathbb{Z}/b \cong \mathbb{Z}/\gcd(a, b) \oplus \mathbb{Z}/\mathrm{lcm}(a, b)`$. These are the
   invariant factors, and their number is the rank of the matrix.
4. The rank of $`H_k`$ is $`\dim C_k - \mathrm{rank}\, \partial_k - \mathrm{rank}\, \partial_{k+1}`$, and its torsion is the
   sum of the $`\mathbb{Z}/n`$ over the invariant factors $`n > 1`$ of $`\partial_{k+1}`$.

An `AbelianGroup` stores the rank and the invariant factors, so two groups are isomorphic exactly when they are equal in
Python. All of this uses Python integers, which cannot overflow.

```pycon
>>> from legendrian_links.algebra.integral import divisibility_chain, integral_augmentations
>>> divisibility_chain([4, 6, 10])
(2, 2, 60)

```

**Searching for augmentations.** `integral_augmentations(dga, bound)` finds the augmentations with all values between
$`-B`$ and $`B`$, for $`B`$ = `bound`. It goes depth first through the chords of degree 0, on the equations
$`\varepsilon(\partial a) = 0`$ for the chords $`a`$ of degree 1 ([section 6.1](augmentations.md#61-what-an-augmentation-is)). It takes the first equation with the fewest
open chords, gives its first open chord each value in turn, and tests an equation as soon as all its chords have values.
Chords in no equation take every value. The list is sorted by the values, chord by chord.

```pycon
>>> found = integral_augmentations(dga_z, bound=6)
>>> found.complete, {x1: 1, x2: 6, x3: 0} in found.augmentations
(True, True)

```

- A knot can have infinitely many integer augmentations: in the example $`n`$ is any integer. So the list is complete
  only for the bound, and an empty list does not show that there are none.
- The search stops at `max_augmentations` or `max_steps`. Then `complete` is False and `stopped_by` names the limit.
- The list for one bound is not an invariant. Two diagrams of one knot can have different lists.

**Checks.** The tests compare the groups with these theorems, on samples of the augmentations that the search finds.
Write $`r_k`$ for the rank and $`T_k`$ for the torsion of $`H_k`$.

- For one augmentation, $`r_1 = r_{-1} + 1`$, $`r_k = r_{-k}`$ for $`k > 1`$, $`r_0`$ is even, and $`T_k \cong T_{-k-1}`$ for
  every $`k`$ (BC, Theorem 1.1, Corollary 2.2 and Section 3.1).
- If every chord of the diagram has degree at least 0, the homology is $`\mathbb{Z}`$ in degree 1 and
  $`\mathbb{Z}^{tb+1}`$ in degree 0, for every integer augmentation (LN, Proposition 2.9).
- For one augmentation or two, the alternating sum of the $`r_k`$ is $`tb`$, the Euler characteristic of the chain
  complex (section 7.3).
- For one augmentation or two, the dimension over $`\mathbb{F}_p`$ in degree $`k`$ is $`r_k`$ plus the number of invariant
  factors of $`T_k`$ and of $`T_{k-1}`$ that $`p`$ divides (universal coefficients). The dimensions come from
  `bilin_poincare_poly` of the DGA over $`\mathbb{F}_p`$.
- For an ordered pair, $`T_k(\varepsilon_1, \varepsilon_2) \cong T_{-k-1}(\varepsilon_2, \varepsilon_1)`$ for every $`k`$
  other than 0 and $`-1`$ (BC, proof of Corollary 2.2).

**What it does not cover.** Links are refused, because an augmentation of a link need not send every $`t_j`$ to $`-1`$
(Henry and Rutherford, [arXiv:1308.4662](https://arxiv.org/abs/1308.4662)). So are 1-handles, rotation numbers other than 0
and gradings mod $`m`$. If the search finds no torsion, that says nothing about the knot, unless a diagram of it has only
chords of degree at least 0 (LN, Proposition 2.9). The next part has a test that can prove that there is no torsion.

#### Proving that there is no torsion

With the search, the homology has to be computed for one augmentation after the other. `DGA.proves_no_torsion` treats all
integer augmentations of a knot at once, and it can prove that none of them has torsion in its linearized homology. It is in `algebra/no_torsion.py`.

**The ring of all augmentations.** Take one commuting variable $`x_i`$ for each chord $`i`$ of degree 0. For a chord
$`y`$ of degree 1, let $`p_y`$ be $`\partial y`$ with its constant term, at $`t = -1`$, without the words that contain a
chord of nonzero degree. Let

```math
A = \mathbb{Z}[x_i : \vert i \vert = 0] \,/\, (p_y : \vert y \vert = 1).
```

The ring maps from $`A`$ to $`\mathbb{Z}`$ are exactly the integer augmentations (LN, Section 2.1).

**The matrices.** $`M_k`$ is the matrix over $`A`$ of the linearized differential $`C_{k+1} \to C_k`$. It has a row for
each chord $`y`$ of degree $`k + 1`$ and a column for each chord $`w`$ of degree $`k`$. Take a word $`c\, w_1 \cdots w_m`$ of
$`\partial y`$ and a position $`i`$ such that $`w_i`$ has degree $`k`$ and all other letters have degree 0. It adds
$`c`$ times the product of the other letters to the entry $`(y, w_i)`$. For $`k = 0`$ every position of a word of chords of
degree 0 counts, also when a letter occurs twice. The values of an augmentation, put into $`M_k`$, give its linearized
differential.

**The test.** Let $`I_r`$ be the ideal of $`A`$ generated by the $`r \times r`$ minors of $`M_k`$. If for every $`r`$ from 1
to the smaller size of $`M_k`$

- $`I_r^2 = I_r`$, or
- $`I_r^2 = 0`$,

then no integer augmentation has torsion in degree $`k`$. The condition can be a different one for each $`r`$. For larger
$`r`$ there are no minors, and $`I_r = 0`$.

This proof has not been verified by a person.

*Claim.* If $`I_r^2 = I_r`$ or $`I_r^2 = 0`$ in $`A`$ for every $`r \geq 1`$, then for every integer augmentation
$`\varepsilon`$ the homology in degree $`k`$ has no torsion.

*Proof.* Let $`N = \varepsilon(M_k)`$, an integer matrix of rank $`s`$. If $`s = 0`$, the cokernel $`C_k / \mathrm{im}\, N`$
is free, so let $`s \geq 1`$. Let $`d_1, \ldots, d_s`$ be the nonzero entries of the Smith normal form of $`N`$. The
$`s \times s`$ minors of $`N`$ generate the ideal $`(n)`$ of $`\mathbb{Z}`$ with $`n = d_1 \cdots d_s \neq 0`$. Since
$`\varepsilon`$ is a ring map onto $`\mathbb{Z}`$, $`\varepsilon(I_s) = (n)`$ and $`\varepsilon(I_s^2) = (n^2)`$. If
$`I_s^2 = 0`$, then $`n^2 = 0`$, which is impossible. So $`I_s^2 = I_s`$ and $`(n^2) = (n)`$. Then $`n = n^2 m`$ for some
integer $`m`$, so $`1 = nm`$ and $`n = \pm 1`$. Hence every $`d_i`$ is $`\pm 1`$, and the cokernel of $`N`$ has no torsion.
The homology $`\ker \partial_k / \mathrm{im}\, \partial_{k+1}`$ is a subgroup of the cokernel
$`C_k / \mathrm{im}\, \partial_{k+1}`$, so it has no torsion either. ∎

The rank $`s`$ can be different for each augmentation, so every $`r`$ has to be tested.

**The degrees.** The torsion in degree $`k`$ is isomorphic to the torsion in degree $`-k-1`$ (BC, Theorem 1.1 and
Corollary 2.2). So by default only the degrees $`k \leq -1`$ are tested. This uses BC, which is a preprint. With
`all_degrees=True` every degree is tested, and BC is not used. Only the degrees $`k`$ with a chord of degree $`k`$ and a
chord of degree $`k + 1`$ need a test.

**Two examples.** The plat below is the second Legendrian $`m(5_2)`$ of the Chongchitmate-Ng atlas. It is a positive
knot, so it has no torsion (LN, page 18, where it is called $`m(5_2)_B`$, and Proposition 2.9), and the test proves this.
The knot $`m(8_{21})`$ has augmentations with torsion $`\mathbb{Z}/n`$ for every $`n \geq 2`$
(LN, Section 2.2.1). There the test fails for $`k = -1`$ and $`r = 1`$, where $`I_1`$ is generated by the variables of the
chords 1 and 2:

```pycon
>>> m5_2 = ll.PlatDiagram(n_strands=4, front_crossings=[1, 2, 0, 2, 0, 1, 1, 2, 0, 2, 1], lazy_disks=True)
>>> m5_2.set_lch(coeff_mod=0, lazy_augs=True, lazy_bilin=True)
>>> m5_2.lch_dga.proves_no_torsion().status
'proved'
>>> everything = m5_2.lch_dga.proves_no_torsion(all_degrees=True)
>>> everything.status, everything.degrees
('proved', (-1, 0))
>>> m8_21 = ll.PlatDiagram(n_strands=6, front_crossings=[1, 3, 2, 2, 1, 3, 1, 3], lazy_disks=True)
>>> m8_21.set_lch(coeff_mod=0, lazy_augs=True, lazy_bilin=True)
>>> undecided = m8_21.lch_dga.proves_no_torsion()
>>> undecided.status, undecided.failed_at, undecided.time_limit_reached
('not decided', (-1, 1), False)

```

**What the answers mean.**

- `'proved'`: for every integer augmentation, the linearized homology has no torsion. This does not say that there is an
  integer augmentation. For a ring such as $`\mathbb{Z}[x]/(2x + 1)`$, which has no ring map to $`\mathbb{Z}`$, the answer
  can be `'proved'` too. It also says nothing about the bilinearized homology of two different augmentations: the answer
  for the trefoil is `'proved'`, but the pair in the example at the start of this section has
  $`H_0 = \mathbb{Z} \oplus \mathbb{Z}/6`$.
- `'no integer augmentations'`: $`1 = 0`$ in $`A`$, so there are none.
- `'not decided'`: the test failed, and `failed_at` is the first $`(k, r)`$ where it did, or the time limit was reached. This
  shows nothing about the knot. In particular it does not say that there is torsion.

The result counts as true only for `'proved'`. So `False` does not mean torsion. The answer depends on the diagram: one
diagram of a knot can give `'proved'` and another one `'not decided'`. The time limit is 60 seconds unless `time_limit` is
given, and `None` means no limit. When the limit is reached, the answer can depend on the speed of the computer. The
function takes the same knots as `integral_homology` and raises `ValueError` for the others.

**How the code computes it.** All steps are exact, with Python integers.

1. An equation $`\pm x + g = 0`$ without $`x`$ in $`g`$ removes the variable $`x`$.
2. An entry $`\pm 1`$ of $`M_k`$ clears its column by row operations. Then its row and column are dropped. The ideal $`I_r`$
   is the ideal $`I_{r-1}`$ of the smaller matrix, with $`I_0 = A`$. The result still counts $`r`$ in the whole matrix.
3. The minors are expanded along their last column, from the minors of the size before.
4. Let $`m_1, \ldots, m_N`$ generate $`I_r`$. Two shortcuts come first: all $`m_i`$ are 0 in $`A`$, or 1 is in $`I_r`$. In both
   cases $`I_r^2 = I_r`$. Otherwise the products decide. $`I_r^2 = 0`$ if all $`m_i m_j`$ with $`i \leq j`$ are 0 in $`A`$, and
   $`I_r^2 = I_r`$ if every $`m_i`$ is in the ideal of $`A`$ that these products generate.

Each question is whether polynomials are in an ideal of $`\mathbb{Z}[x_i]`$. `algebra/integer_groebner.py` answers it with a
strong Gröbner basis over $`\mathbb{Z}`$ (Eder, Pfister and Popescu, [arXiv:1811.05736](https://arxiv.org/abs/1811.05736),
Algorithm 3 and Theorem 17). Over $`\mathbb{Z}`$ a term can be reduced only if the leading coefficient divides its
coefficient too. So besides the S-polynomials the algorithm needs GCD-polynomials: $`x`$ is in the ideal $`(2x, 3x)`$, but
neither $`2x`$ nor $`3x`$ reduces it. Everything found on the way is in the ideal, so a "yes" can come long before the basis
is complete. A "no" always waits for the complete basis. If the time limit ends the work first, the answer is
`'not decided'`.
