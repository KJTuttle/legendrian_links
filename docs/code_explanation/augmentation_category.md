# Homotopy of augmentations and the augmentation category

[Documentation](../README.md) · [How the code works](../code_explanation.md) · Previous: [Augmentations and rulings](augmentations.md) · Next: [Linearized homology](linearized_homology.md)

This page builds on [augmentations](augmentations.md) and uses the slots of [linearized homology](linearized_homology.md#72-how-the-code-computes-it). Papers that the text names without a link are in the [references](reference.md#15-references).

- [6.5 Homotopy of augmentations](#65-homotopy-of-augmentations)
- [6.6 The augmentation category](#66-the-augmentation-category)
- [6.7 Homotopy cardinality](#67-homotopy-cardinality)

The examples on this page share one Python session. It starts with these lines, which also switch off the log
messages:

```pycon
>>> import logging
>>> logging.disable(logging.CRITICAL)
>>> import legendrian_links as ll

```

## 6.5 Homotopy of augmentations

**Definition.** Two augmentations $`\varepsilon_1, \varepsilon_2`$ are *DGA homotopic* when
$`\varepsilon_1 - \varepsilon_2 = K \circ \partial`$ for a map $`K`$ of degree $`+1`$ that is an
$`(\varepsilon_1, \varepsilon_2)`$-derivation,

```math
K(xy) = K(x)\,\varepsilon_2(y) + (-1)^{|x|}\varepsilon_1(x)\,K(y).
```

**How it relates to the augmentation category.**

- For a knot with one base point, DGA homotopy is isomorphism in the augmentation category $`\mathcal{A}ug_+`$
  (section 6.6; NRSSZ, [arXiv:1502.04939](https://arxiv.org/abs/1502.04939) v3, Proposition 5.19, with DGA
  homotopy as in their Definition 5.15), unless `grading_mod` is 1. There $`t`$ has degree $`-1`$ mod 1, so a homotopy
  can be nonzero on $`t`$, while the code takes $`K(t) = 0`$, so its classes can be finer.
- For links (one base point per component), DGA homotopy is still an equivalence relation, and homotopic
  augmentations still have isomorphic linearized homology. But its classes are not the isomorphism classes of
  $`\mathcal{A}ug_+`$: over $`\mathbb{F}_3`$ the Hopf link of section 6.6 has 7 homotopy classes and 4 isomorphism
  classes. By the proof of Proposition 7 of Ng, Rutherford, Shende and Sivek
  ([arXiv:1511.06724](https://arxiv.org/abs/1511.06724) v1), $`\varepsilon_1`$ and $`\varepsilon_2`$ are isomorphic
  exactly when they agree on every $`t_j`$ and there are units $`d_j`$, one for each component, such that
  $`\varepsilon_1`$ is DGA homotopic to $`a \mapsto d_{r(a)} d_{c(a)}^{-1} \varepsilon_2(a)`$, unless `grading_mod` is
  1, again because the code takes $`K(t_j) = 0`$. Here $`r(a)`$ and
  $`c(a)`$ are the components of the upper and lower ends of $`a`$. For a knot the units cancel. For links,
  `aug_category.isomorphism_classes` finds the isomorphism classes (section 6.6).

**Reduction to linear algebra.** `algebra/homotopy.py` turns the definition into a linear system.

1. Both sides are derivations, so it is enough to check the equation on generators.
2. $`\varepsilon_1 - \varepsilon_2`$ lives on degree 0, and $`K`$ on degree $`-1`$.
3. Every sign is $`+1`$: the term of $`K(w_1 \cdots w_k)`$ with $`K`$ on $`w_i`$ has sign
   $`(-1)^{|w_1| + \cdots + |w_{i-1}|}`$, and it vanishes unless $`\varepsilon_1`$ is nonzero on
   $`w_1, \dots, w_{i-1}`$, which then all have degree 0.
4. So the equation for a degree 0 generator $`g`$ is $`(\varepsilon_1 - \varepsilon_2)(g) = \sum_x M_{gx} K(x)`$,
   where $`M`$ is the bilinearized differential from degree 0 to degree $`-1`$ (the slots of [section 7.2](linearized_homology.md#72-how-the-code-computes-it), with
   $`\varepsilon_1`$ on the left of $`x`$ and $`\varepsilon_2`$ on the right).

So $`\varepsilon_1 \simeq \varepsilon_2`$ exactly when $`\varepsilon_1 - \varepsilon_2`$ is in the column span of
$`M`$ over $`\mathbb{Z}/p`$, and `homotopy.homotopy` returns $`K`$ from the chains of `reduce_with_chains`.

**What the code offers.**

- `DGA.are_homotopy_equivalent(aug_1, aug_2)` answers yes or no.
- `DGA.set_homotopy_classes()` groups `self.augmentations` into `homotopy_classes`, by one of two methods:
  - `'pairs'` tests each augmentation against one member of each class found so far with the same linearized
    polynomial;
  - `'orbit'` lists each class directly. It needs an *action order*: an order of the degree 0 generators in which,
    in each term of $`\partial g`$, the degree 0 letters to the right of a degree $`-1`$ letter come before $`g`$.
    Ordering by action is one, since $`\partial`$ lowers action. In such an order every $`K`$ on the degree $`-1`$
    generators determines the augmentation it is a homotopy to. So the class of $`\varepsilon`$ is the image of all
    $`p^{r_{-1}}`$ maps $`K`$, where $`r_{-1}`$ is the number of degree $`-1`$ generators.

  The orbit method is used when there is an action order and there are at most $`\min(2^{16}, n)`$ maps $`K`$, where
  $`n`$ is the number of augmentations.
- `homotopy.homotopy_class_counts(dga)` gives the number of homotopy classes with each linearized Poincaré polynomial,
  without listing the classes, for the $`\mathbb{Z}`$-graded LCH DGA of a knot in $`\mathbb{R}^3`$ with one base point.

**Sizes and numbers of classes.** Take $`\mathbb{Z}`$ gradings and coefficients $`\mathbb{F}_q`$, $`q = p`$.
$`\mathrm{Hom}^0`$ is the degree 0 part of the complex $`\mathrm{Hom}_+(\varepsilon, \varepsilon)`$ of section 6.6,
$`Z^0`$ its closed elements and $`B^0`$ its coboundaries.

1. *The size of an isomorphism class.* For a link in $`\mathbb{R}^3`$ with $`l`$ components and one base point on each,
   the number of augmentations isomorphic to $`\varepsilon`$ in $`\mathcal{A}ug_+`$, over every choice of units $`t_j`$,
   is (NRSS, [arXiv:1511.06724](https://arxiv.org/abs/1511.06724) v1, Corollary 11)

```math
q^{\dim \mathrm{Hom}^0 - \dim B^0 - l}\, \frac{(q - 1)^l}{|\mathrm{Aut}\,\varepsilon|}.
```

   `aug_category.isomorphism_class_size(dga, e)` computes this.

2. *The case of a knot.* Here isomorphism is DGA homotopy. The unit $`-y^+`$ is closed, so the coefficient of $`y^+`$ in
   a closed element takes every value, and the closed elements where it is nonzero are the isomorphisms (NRSS,
   Proposition 7). There are $`(q - 1) q^{\dim Z^0 - 1}`$ of them, so
   $`|\mathrm{Aut}\,\varepsilon| = (q - 1) q^{\dim Z^0 - 1 - \dim B^0}`$, and the size of the class is
   $`q^{\dim \mathrm{Hom}^0 - \dim Z^0} = q^{\rho(\varepsilon)}`$, where $`\rho(\varepsilon)`$ is the rank of $`m_1`$ on
   $`\mathrm{Hom}^0`$. Since $`y^+`$ is closed, this is the rank of the linearized differential of $`\varepsilon`$ from
   the chords of degree 0 to those of degree $`-1`$.
3. *$`\rho`$ from the homology.* Let $`c_k`$ be the number of chords of degree $`k`$, $`d_k`$ the linearized differential
   from degree $`k`$ to degree $`k - 1`$, and $`H_k`$ the linearized homology. Then
   $`\dim H_k = c_k - \mathrm{rank}\, d_k - \mathrm{rank}\, d_{k+1}`$. This gives every rank from the top degree down, and
   $`\rho = \mathrm{rank}\, d_0`$ (`homotopy.rank_to_degree_minus_one`). So all augmentations with one linearized
   polynomial have classes of the same size, and

```math
\#\{\text{classes with this polynomial}\} = \#\{\text{augmentations with this polynomial}\} \,/\, q^{\rho}.
```

`homotopy_class_counts` counts the augmentations with `DGA.linearized_poincare_counts` over $`\mathbb{F}_2`$ ([section
7.2](linearized_homology.md#72-how-the-code-computes-it)), which does not expand the compressed ones, and otherwise goes through the list of all augmentations. Both functions
raise an `ArithmeticError` if a division is not exact.

## 6.6 The augmentation category

The *augmentation category* $`\mathcal{A}ug_+`$ of NRSSZ is an $`A_\infty`$ category whose objects are the
augmentations of [section 6.1](augmentations.md#61-what-an-augmentation-is).

- For two augmentations $`\varepsilon_1, \varepsilon_2`$, the morphisms form a cochain complex
  $`\mathrm{Hom}_+(\varepsilon_1, \varepsilon_2)`$, with differential $`m_1`$.
- The composition $`m_2`$ multiplies morphisms.
- The higher operations $`m_3, m_4, \dots`$ continue the list: $`m_2`$ is associative up to a homotopy given by
  $`m_3`$. All of them together satisfy the $`A_\infty`$ relations (NRSSZ, equation (2.1)).

The code uses the category for four things: to count the automorphisms $`|\mathrm{Aut}\,\varepsilon|`$ that the
homotopy cardinality of section 6.7 needs, to decide isomorphism of augmentations, to tell knots apart (*Telling two
knots apart* below), and to find obstructions to Lagrangian cobordisms ([section 7.4](linearized_homology.md#74-obstructions-to-lagrangian-cobordisms)). For knots the second is a
cross-check of section 6.5, unless `grading_mod` is 1; for links it gives the classes that section 6.7 sums over.
All four need only $`m_1`$ and $`m_2`$. `m_k` computes every operation, for use on its own.
The category lives in `algebra/aug_category.py`.

**Scope.** A knot or link with one base point on each component, without 1-handles
([section 14](reference.md#14-known-limitations-and-open-questions)), and $`m_k`$ for every $`k \geq 1`$. The base point variables $`t_j`$ must have degree 0.

- When every component has $`\mathrm{rot} = 0`$, this holds with the default `grading_mod=0`, which is what
  `nrss_check` and `nrss_check_link` use.
- Otherwise pass a `grading_mod` that divides $`2\,\mathrm{rot}`$ of every component, or the code raises an error.
  Over $`\mathbb{F}_p`$ with $`p`$ odd it must also be even (NRSSZ, Remark 4.4). The augmentations must then come from
  an LCH DGA regraded the same way, which `lch_dga_with_shifts` builds (*Links* below).

On the trefoil over $`\mathbb{Z}/3`$, each of the 10 augmentations is homotopic only to itself, and each has
$`|\mathrm{Aut}\,\varepsilon| = 2`$:

```pycon
>>> from legendrian_links.algebra import aug_category
>>> pd_aut = ll.PlatDiagram(n_strands=4, front_crossings=[1, 1, 1], lazy_lch=True)
>>> pd_aut.set_lch(coeff_mod=3, lazy_bilin=True)
>>> dga_aut = pd_aut.lch_dga
>>> dga_aut.n_augs
10
>>> sum(dga_aut.are_homotopy_equivalent(e_1, e_2) for e_1 in dga_aut.augmentations for e_2 in dga_aut.augmentations)
10
>>> base = pd_aut.lch_base_pointed_dga(coeff_mod=3)
>>> {aug_category.automorphism_count(base, aug_category.augmentation_from_dga(base, dga_aut, e))
...  for e in dga_aut.augmentations}
{2}

```

**The model: the DGA of a copy, written as matrices.** The operations come from copies of the knot.
Proposition 4.26 of NRSSZ ([arXiv:1502.04939](https://arxiv.org/abs/1502.04939)) writes the DGA of the $`m`$-copy
(the knot and $`m - 1`$ copies pushed in the Reeb direction and perturbed by a Morse function) directly from the
knot's DGA. This is not the front n-copy that `n_copy` builds, though for a plat the two give equivalent
categories ([section 2.5](diagrams.md#25-n-copies)). Its generators carry two copy indices
$`i, j`$, and are collected in $`m \times m`$ matrices. Here, and only in this section, a superscript numbers copies;
it is not a power.

- $`A_k = (a_k^{ij})`$, a full matrix for each chord $`a_k`$ of the knot, so each chord gives $`m^2`$ generators;
- $`X`$, unipotent upper triangular, with generators $`x^{ij}`$ ($`i < j`$) of degree 0;
- $`Y`$, strictly upper triangular, with generators $`y^{ij}`$ ($`i < j`$) of degree $`-1`$;
- $`\Delta = \mathrm{Diag}(t^1, \dots, t^m)`$, where $`t^i`$ is the base point generator of copy $`i`$.

For a knot with $`r`$ chords, the $`m`$-copy has $`rm^2`$ chord generators, $`m(m-1)/2`$ each of $`x^{ij}`$ and
$`y^{ij}`$, and $`m`$ base point generators. The differential is

```math
\partial A_k = \Phi(\partial a_k) + Y A_k - (-1)^{|a_k|} A_k Y, \qquad
\partial X = \Delta^{-1} Y \Delta X - X Y, \qquad \partial Y = Y^2,
```

where $`\Phi`$ is the algebra map with $`\Phi(a_k) = A_k`$ and $`\Phi(t) = \Delta X`$.

**$`\Delta`$ in practice.** When $`m_k`$ is computed, each $`t^i`$ is replaced by $`\varepsilon_i(t)`$ (see below).
For a knot, $`\varepsilon_i(t) = -1`$ in every case the code builds. The augmentations come from `lch_dga` at $`t = -1`$
([section 6.2](augmentations.md#62-setting-t_j---1)), and no other value is possible anyway: for odd $`p`$ the grading modulus is even, where Leverson's
Theorem 3.1 forces $`-1`$, and over $`\mathbb{F}_2`$ we have $`-1 = 1`$. So $`\Delta`$ evaluates
to $`-I`$, and $`\partial X`$ becomes $`YX - XY`$. The code keeps the general formula, so an augmentation built by
hand with another value of $`t`$ still works. For links other values do occur, as the example below shows.

**Links.** For a link with one base point on each component, NRSSZ's Proposition 4.14 gives the $`m`$-copy in the same
way. Write $`r(a)`$ and $`c(a)`$ for the components of the upper and lower ends of a chord $`a`$ (NRSSZ,
Definition 3.5).

- Each component $`j`$ has its own $`X_j`$, $`Y_j`$ and $`\Delta_j`$, with
  $`\partial X_j = \Delta_j^{-1} Y_j \Delta_j X_j - X_j Y_j`$, $`\partial Y_j = Y_j^2`$ and
  $`\Phi(t_j) = \Delta_j X_j`$. The $`t_j`$ commute with nothing, not even with each other.
- Each chord uses the $`Y`$ of its own two components:

```math
\partial A_k = \Phi(\partial a_k) + Y_{r(a_k)} A_k - (-1)^{|a_k|} A_k Y_{c(a_k)}.
```

- The words of $`\partial a`$ are *composable*: $`r`$ of the first letter is $`r(a)`$, $`c`$ of each letter is $`r`$ of
  the next, and $`c`$ of the last is $`c(a)`$, with $`r(t_j) = c(t_j) = j`$. So a constant term needs
  $`r(a) = c(a)`$. `BasePointedDGA` refuses other words.
- $`\mathrm{Hom}_+`$ has the basis $`a_k^+`$, $`x_j^+`$ and $`y_j^+`$, and its unit is $`-\sum_j y_j^+`$ (NRSSZ,
  Proposition 3.28).

*Gradings.* The degree of a chord between two components depends on the Maslov potentials chosen on them ([section 3.2](diagrams.md#32-gradings-of-chords)).
`lch_base_pointed_dga(coeff_mod, grading_mod, maslov_shifts)` adds `maslov_shifts[j]` to the potential of component
$`j`$, which adds $`s_{r(a)} - s_{c(a)}`$ to $`|a|`$, as `ruling_polynomial` does. Over $`\mathbb{F}_p`$ with $`p`$ odd
the differences of the shifts must be even, because the disk signs are read from the orientations and the Leibniz signs
from the gradings.

*Augmentations.* `lch_dga_with_shifts(maslov_shifts, t_values, grading_mod)` is the LCH DGA with the same shifts and
gradings, and with its augmentations at one choice of units $`t_j`$ (every $`t_j = -1`$ by default). For all
augmentations, go through the choices, which `lch.t_unit_choices` lists. The Hopf link, with one component reversed so
that its mixed chords have degree 0, has 7 augmentations over $`\mathbb{Z}/3`$, and 2 of them do not send the
$`t_j`$ to $`-1`$:

```pycon
>>> from legendrian_links.lch import t_unit_choices
>>> pd_hopf = ll.PlatDiagram(n_strands=4, front_crossings=[1, 1], orientation_flips=[True, False], lazy_lch=True)
>>> pd_hopf.set_lch(coeff_mod=3, lazy_augs=True, lazy_bilin=True)
>>> base_hopf = pd_hopf.lch_base_pointed_dga(coeff_mod=3)
>>> base_hopf.upper_components, base_hopf.lower_components
((0, 1, 0, 1), (1, 0, 0, 1))
>>> for units in t_unit_choices(2, 3):
...     dga_hopf = pd_hopf.lch_dga_with_shifts(t_values=units)
...     augs = [aug_category.augmentation_from_dga(base_hopf, dga_hopf, e) for e in dga_hopf.augmentations]
...     print(units, sorted(aug_category.automorphism_count(base_hopf, e) for e in augs))
(-1, -1) [2, 2, 2, 2, 4]
(-1, 1) []
(1, -1) []
(1, 1) [2, 2]

```

**Morphisms.** $`\mathrm{Hom}_+(\varepsilon_1, \varepsilon_2)`$ has the basis

- $`a_k^+`$, of degree $`|a_k| + 1`$, for each chord $`a_k`$;
- $`x^+`$, of degree 1 ($`x_j^+`$ for each component $`j`$ of a link);
- $`y^+`$, of degree 0 ($`y_j^+`$ for each component $`j`$ of a link).

The identity morphism of $`\mathrm{Hom}_+(\varepsilon, \varepsilon)`$, the unit for $`m_2`$, is $`-y^+`$ (NRSSZ,
Proposition 3.28). In the code a morphism is a sparse dict on one numbering of this basis: $`0, \dots, r - 1`$ are
the $`a_k^+`$, in the order of `lch_dga.gradings`, then $`r`$ is $`x^+`$ and $`r + 1`$ is $`y^+`$. For a link with
$`l`$ components, $`r + j`$ is $`x_j^+`$ and $`r + l + j`$ is $`y_j^+`$ (`x_index(j)` and `y_index(j)`; the properties
`x` and `y` are for knots).

**The operations $`m_k`$.** $`m_k`$ comes from the $`(k + 1)`$-copy: $`m_1`$ from the 2-copy, $`m_2`$ from the
3-copy. To read the coefficient of a basis element $`g^+`$ in $`m_k(b_k^+, \dots, b_1^+)`$, where the $`b_i^+`$ are
basis elements too:

1. In $`\partial g^{1,k+1}`$, replace each diagonal generator $`c^{ii}`$ by $`c^{ii} + \varepsilon_i(c)`$ and each
   $`t^i`$ by $`\varepsilon_i(t)`$. (NRSSZ call this conjugating by the diagonal augmentation, the augmentation that
   sends $`c^{ii}`$ to $`\varepsilon_i(c)`$, $`t^i`$ to $`\varepsilon_i(t)`$, and every off-diagonal generator to 0.)
2. Take the coefficient of the word $`b_1^{12} b_2^{23} \cdots b_k^{k,k+1}`$, one letter for each pair of
   neighboring copies, and give it the sign of NRSSZ's Proposition 4.26: $`(-1)^\sigma`$ with
   $`\sigma = k(k-1)/2 + \sum_{p<q} |b_p^+||b_q^+| + |b_{k-1}^+| + |b_{k-3}^+| + \cdots`$. For $`k = 1`$ this is
   $`\sigma = 0`$, so $`m_1`$ has no extra sign; for $`k = 2`$ it is $`1 + |b_1^+||b_2^+| + |b_1^+|`$.

![A schematic in three parts. Top left: the 2-copy as matrices, A with entries a^11, a^12, a^21, a^22, X = [[1, x^12], [0, 1]] and Y = [[0, y^12], [0, 0]], with the (1, 2) entries a^12, x^12, y^12 boxed and pointing to the basis a^+ (degree |a| + 1), x^+ (degree 1) and y^+ (degree 0) of Hom_+(e1, e2). Top right: one term lambda w1 b w3 of the differential of a, read in the (1, 2) entry as w1^11 b^12 w3^22; the diagonal subwords become e1(w1) and e2(w3) and b^12 is kept, so lambda e1(w1) e2(w3) a^+ is a term of m1(b^+). Bottom: one term lambda w1 b1 w3 b2 w5, read in the (1, 3) entry of the 3-copy as w1^11 b1^12 w3^22 b2^23 w5^33; the diagonal subwords become e1(w1), e2(w3), e3(w5) and b1^12 b2^23 is kept, giving with the sign of Proposition 4.26 a term of the coefficient of a^+ in m2(b2^+, b1^+)](../figures/mk_coefficient.svg)

*The two steps on one term of $`\partial a`$. In the copy, a word of $`\partial a`$ becomes a sum of words with copy
indices, and the figure follows the one whose off-diagonal letters step from copy 1 to copy $`k + 1`$. Step 1 turns
the diagonal subwords into their values under $`\varepsilon_1, \varepsilon_2, \varepsilon_3`$, and step 2 keeps
the word of off-diagonal letters. Here $`\lambda`$ is the coefficient of the term.*

**The code never builds the copies.** The module docstring expands the formulas above into the coefficients of
$`m_1`$ and $`m_2`$. As with the bilinearized slots of [section 7.2](linearized_homology.md#72-how-the-code-computes-it), these come from the places in each word of the
knot's differential where all the other letters have degree 0.

- The chord part of $`m_1`$ is the transpose of the bilinearized differential, with $`\varepsilon_1`$ on the left
  and $`\varepsilon_2`$ on the right, as in section 6.5:
  $`m_1(b^+) = \sum_a \mathrm{Coeff}_b(\partial^{\varepsilon_1, \varepsilon_2} a)\, a^+`$ for chords $`a, b`$.
  The only sign is that of each disk, already in $`\partial a`$ (NRSSZ, Lemma 5.16).
- The base point letters give the $`x^+`$ terms ($`t_j`$ gives $`x_j^+`$).

For any $`k`$, `m_k` reads each word of $`\partial a`$ once from left to right and keeps track of $`i`$, the number of
inputs used so far. In the matrices of the $`(k + 1)`$-copy this is a step from row $`i + 1`$.

- A letter $`w`$ can use no input. Its factor is $`\varepsilon_{i+1}(w)`$.
- A chord $`b`$ can use $`\alpha_{i+1}`$, by the coefficient of $`b^+`$ in it. So can $`t_j`$, by the coefficient of
  $`x_j^+`$ times $`\varepsilon_{i+1}(t_j)`$.
- $`t_j^{-1}`$ can use any number $`s \geq 1`$ of inputs at once, by their coefficients of $`x_j^+`$ times
  $`(-1)^s \varepsilon_{i+s+1}(t_j)^{-1}`$, because
  $`\Phi(t_j^{-1}) = X_j^{-1} \Delta_j^{-1}`$ and $`X_j^{-1} = \sum_s (I - X_j)^s`$.

The sum over the ways that use all $`k`$ inputs is the coefficient of $`a^+`$. The sign $`(-1)^\sigma`$ is collected one
input at a time, so inputs of mixed degree work too. The terms with $`Y`$ have at most two letters, so they only enter
$`m_1`$ and $`m_2`$. For $`k \geq 3`$, $`m_k`$ is therefore a combination of the $`a^+`$, and it is 0 when an input is
$`y_j^+`$. For the unknot, $`\partial a = 1 + t^{-1}`$, and
$`m_3(x^+, x^+, x^+) = -a^+`$ (NRSSZ, section 4.4.2). Here $`a^+`$ is the basis element 0, and $`-1`$ is 2 mod 3:

```pycon
>>> pd_unknot = ll.PlatDiagram(n_strands=2, front_crossings=[], lazy_lch=True)
>>> pd_unknot.set_lch(coeff_mod=3, lazy_bilin=True)
>>> base_unknot = pd_unknot.lch_base_pointed_dga(coeff_mod=3)
>>> e = aug_category.augmentation_from_dga(base_unknot, pd_unknot.lch_dga, pd_unknot.lch_dga.augmentations[0])
>>> x_plus = {base_unknot.x: 1}
>>> aug_category.m_k(base_unknot, [e] * 4, [x_plus] * 3)
{0: 2}

```

**Where each disk passes the base point.** The formulas need to know where in each word a disk passes the base point.
`lch_dga` forgets this, because there $`t`$ commutes with everything ([section 5.3](contact_homology.md#53-the-variables-t_j)). So
`PlatDiagram.lch_base_pointed_dga(coeff_mod, grading_mod, maslov_shifts)` rebuilds the differential with
$`t^{\pm 1}`$ written in its place in each word, as a `BasePointedDGA`. There $`t_j`$ is the letter $`-(2j + 1)`$ and
$`t_j^{-1}`$ is $`-(2j + 2)`$, so for a knot they are $`-1`$ and $`-2`$ (`T` and `T_INV`).

- The base point lies at $`x = 1`$ on a segment in column 0 ([section 2.4](diagrams.md#24-orientations-and-base-points)). So a disk passes it at its left end,
  between its last top corner and its first bottom corner.
- With $`t`$ in its place, $`\partial^2 = 0`$ still holds, even though $`t`$ no longer commutes with the chords.

![The trefoil's resolved diagram with disk 2 shaded, its positive corner at {4} and negative corners at {1}, {2}, {3}, and arrows along its boundary going counterclockwise: from {4} left along the top strand, past the base point t0 at x = 1, against the orientation of the strand, and then right along the bottom through {1}, {2} and {3}. Numbered badges 1 to 4 mark t0, {1}, {2}, {3} in that order, giving the base-pointed word t^-1 {1} {2} {3}, which lch_dga writes as {1}*{2}*{3}/t_0](../figures/base_point_disk.svg)

*Disk 2 of the trefoil ([section 4.2](diagrams.md#42-slicing-disks-into-columns)). Read counterclockwise from its positive corner, its boundary meets the base
point at its left end, before its bottom corners, so `lch_base_pointed_dga` writes its word as
$`t^{-1}\{1\}\{2\}\{3\}`$.*

**What the code offers.** The functions take the `BasePointedDGA` (the argument `dga`) and augmentations as
`Augmentation`s, named tuples of `values` and `units` (one unit for each $`t_j`$; for a knot, `t` is the only one);
`augmentation_from_dga` converts an augmentation dict of `lch_dga` or `lch_dga_with_shifts`. Vectors are sparse dicts
in the numbering of the basis above.

- `m1_columns` gives $`m_1`$ as `{b: {a: coefficient}}`, meaning $`m_1(b^+) = \sum_a \text{coefficient} \cdot a^+`$.
  Zero columns are left out.
- `m2_coefficients(dga, e_1, e_2, e_3)` gives the coefficients of $`m_2`$ as `{(b_1, b_2): {a: coefficient}}`,
  without the sign. `m2(dga, coefficients, alpha_2, alpha_1)` applies the sign
  $`(-1)^{1 + |b_1^+||b_2^+| + |b_1^+|}`$. The order is NRSSZ's:
  $`\alpha_1 \in \mathrm{Hom}_+(\varepsilon_1, \varepsilon_2)`$, $`\alpha_2 \in \mathrm{Hom}_+(\varepsilon_2, \varepsilon_3)`$,
  and the result is the composite
  $`\alpha_2 \circ \alpha_1`$, with $`\alpha_1`$ applied first and $`b_1`$ taken from $`\alpha_1`$.
- `m_k(dga, augmentations, alphas)` is $`m_k(\alpha_k, \dots, \alpha_1)`$ with its sign, for any $`k \geq 1`$, with
  `augmentations` $`= (\varepsilon_1, \dots, \varepsilon_{k+1})`$ and `alphas` $`= (\alpha_k, \dots, \alpha_1)`$, in the
  same order as `m2`. It evaluates on the given vectors and builds no table of coefficients, which would grow quickly
  with $`k`$.
- `cohomology` and `cohomology_dimensions` give $`H^* \mathrm{Hom}_+(\varepsilon_1, \varepsilon_2)`$. For
  $`\varepsilon_1 = \varepsilon_2 = \varepsilon`$, $`\dim H^k = \dim LCH^\varepsilon_{1-k}`$ (the duality in
  the parenthesis below). For $`\varepsilon_1 \neq \varepsilon_2`$ the same holds for bilinearized homology with the pair swapped:
  $`\dim H^k \mathrm{Hom}_+(\varepsilon_1, \varepsilon_2)`$ is the coefficient of $`q^{1-k}`$ in
  `bilin_poincare_poly(e_2, e_1)`. (This is NRSSZ's duality
  $`\mathrm{Hom}_+(\varepsilon_1, \varepsilon_2) \cong \mathrm{Hom}_-(\varepsilon_2, \varepsilon_1)^\dagger[-2]`$,
  their Theorem 1.2, proved as Proposition 5.4, with cohomology in Corollary 5.6. Their section 5.2 writes it as
  $`LCH^{\varepsilon_2, \varepsilon_1}_{-k} \cong H^{k+1}\mathrm{Hom}_+(\varepsilon_1, \varepsilon_2)`$. It holds on
  the 132 ordered pairs of distinct augmentations among 12 augmentations of $`m(8_{21})`$, over $`\mathbb{F}_2`$
  and over $`\mathbb{F}_3`$; without the swap it fails for 88 and 54 of them. For knots the tests cover only
  $`\varepsilon_1 = \varepsilon_2`$; for links they cover pairs with different values on the $`t_j`$ too.)
- `endomorphism_algebra(dga, e)` is $`H^0 \mathrm{Hom}_+(\varepsilon, \varepsilon)`$ with the product $`m_2`$, as
  structure constants: a `FiniteAlgebra`, whose `products[i][j]` is $`m_2`$ of the $`i`$-th and $`j`$-th basis
  classes, in that order.
- `automorphism_count(dga, e)` is $`|\mathrm{Aut}\,\varepsilon|`$, the number of invertible elements of that algebra (see
  below).
- `isomorphism(dga, e_1, e_2)` is a closed element of degree 0 whose class is an isomorphism
  $`\varepsilon_1 \to \varepsilon_2`$ in $`H^0 \mathcal{A}ug_+`$, or `None`; `are_isomorphic` says whether there is
  one.
- `isomorphism_classes(dga, augmentations)` groups a list of augmentations, as lists of indices. It first compares the
  values on the $`t_j`$ and the dimensions of $`H^*\mathrm{Hom}_+(\varepsilon, \varepsilon)`$, which isomorphic
  augmentations share.

**Isomorphisms by linear algebra.** Unless `grading_mod` is 1, an element of degree 0 is
$`\alpha = \sum_j d_j y_j^+ + \sum_a k_a a^+`$, with $`a`$ over the chords of degree $`-1`$. If it is closed, it is an
isomorphism exactly when every $`d_j`$ is nonzero (NRSS, [arXiv:1511.06724](https://arxiv.org/abs/1511.06724) v1,
Proposition 7 and Corollary 8).

1. Let $`Z`$ be the space of closed elements of degree 0, and $`W`$ its projection to the coordinates
   $`(d_1, \dots, d_l)`$, for $`l`$ components.
2. Let $`N`$ be the number of vectors in $`W`$ with no zero coordinate. The code lists $`W`$, which has at most
   $`p^l`$ elements.
3. $`\varepsilon_1`$ and $`\varepsilon_2`$ are isomorphic exactly when $`N > 0`$.
4. For $`\varepsilon_1 = \varepsilon_2 = \varepsilon`$, the closed elements that are isomorphisms number
   $`N p^{\dim Z - \dim W}`$. The coboundaries $`B`$ of degree 0 have no $`y_j^+`$ term, so
   $`|\mathrm{Aut}\,\varepsilon| = N p^{\dim Z - \dim W - \dim B}`$.

It is not enough that no coordinate vanishes on all of $`W`$. Over $`\mathbb{F}_2`$, the span of $`(1, 1, 0)`$ and
$`(0, 1, 1)`$ has $`N = 0`$.

With `grading_mod` 1 the $`x_j^+`$ have degree 0 too, and the code uses two general methods instead. They work for
every `grading_mod`, and the tests compare them with the linear algebra. `isomorphism_by_enumeration` lists the elements
of $`H^0 \mathrm{Hom}_+(\varepsilon_1, \varepsilon_2)`$ and solves for left and right inverses.
`automorphism_count_from_algebra` counts the invertible elements of the endomorphism algebra, as follows.

**Counting invertible elements of an algebra.** For a commutative algebra $`R`$ of dimension $`d`$ over $`\mathbb{F}_p`$, the count
comes from its structure, without listing elements.

1. The Frobenius map $`F(v) = v^p`$ is linear.
2. Its $`d`$-th power kills exactly the nilradical $`N`$, since a nilpotent element of $`R`$ has nilpotency index at
   most $`d + 1 \leq p^d`$.
3. The image $`S`$ of $`F^d`$ is reduced, and isomorphic to $`R/N \cong \prod_i \mathbb{F}_{p^{d_i}}`$.
4. On $`S`$, $`\dim\ker(F^k - 1) = \sum_i \gcd(k, d_i)`$ for $`k = 1, 2, \dots, \dim S`$, because the fixed field of
   $`F^k`$ in $`\mathbb{F}_{p^{d_i}}`$ is $`\mathbb{F}_{p^{\gcd(k, d_i)}}`$. Möbius inversion (`_field_degrees`)
   recovers the $`d_i`$.
5. An element is invertible exactly when its image modulo $`N`$ is, so the count is
   $`|N| \prod_i (p^{d_i} - 1)`$.

A non-commutative algebra is counted by listing its elements. That is limited to $`2^{16}`$ elements: dimension at
most 16 over $`\mathbb{F}_2`$, 10 over $`\mathbb{F}_3`$ and 6 over $`\mathbb{F}_5`$. `isomorphism_by_enumeration` has the
same limit on $`H^0 \mathrm{Hom}_+(\varepsilon_1, \varepsilon_2)`$, and the linear algebra has it on $`W`$.

**Dimensions and products in every degree.** Beyond $`H^0`$, the code gives the dimensions of all
$`H^*\mathrm{Hom}_+`$ and the products between them, and the numbers in them that do not depend on choices.

- `hom_dimension_table(dga, augmentations)` is the table of the dimensions of
  $`H^*\mathrm{Hom}_+(\varepsilon_i, \varepsilon_j)`$, with $`i`$ the row. `dimension_profiles(table)` gives a
  `DimensionProfile` for each $`\varepsilon_i`$: the dimensions of
  $`\mathrm{End}(\varepsilon_i) = H^*\mathrm{Hom}_+(\varepsilon_i, \varepsilon_i)`$, the sorted multiset of its row and that
  of its column. It does not depend on the order of the list.
- `composition(dga, e_1, e_2, e_3, i, j)` is the product
  $`H^i\mathrm{Hom}_+(\varepsilon_2, \varepsilon_3) \times H^j\mathrm{Hom}_+(\varepsilon_1, \varepsilon_2) \to
  H^{i+j}\mathrm{Hom}_+(\varepsilon_1, \varepsilon_3)`$, $`(b, a) \mapsto ba`$, that $`m_2`$ induces, as structure
  constants. The later morphism is the first factor, as in `endomorphism_algebra`, which is the case
  $`\varepsilon_1 = \varepsilon_2 = \varepsilon_3`$, $`i = j = 0`$.
- The structure constants depend on bases. `Composition.rank_profile()` gives numbers that do not:
  - the dimensions of $`H^i`$, $`H^j`$ and $`H^{i+j}`$;
  - `span`, the dimension of the span of all products;
  - `left`: for each rank, how many $`b \in H^i`$ give a map $`a \mapsto ba`$ of that rank;
  - `right`: for each rank, how many $`a \in H^j`$ give a map $`b \mapsto ba`$ of that rank.

  It lists the elements of $`H^i`$ and $`H^j`$, and raises `TooManyElements` when one of them has more than $`2^{16}`$.
- `product_profile(dga, e)` lists the rank profiles of the products on $`\mathrm{End}(\varepsilon)`$ for all pairs of
  degrees where the product is not 0.

Isomorphic augmentations have the same values: composing with an isomorphism on either side is a linear isomorphism of
$`H^*\mathrm{Hom}_+`$ that respects the products.

**Telling two knots apart.** If two links are Legendrian isotopic, their categories $`\mathcal{A}ug_+`$ are
$`A_\infty`$ equivalent (NRSSZ, Theorem 4.20), with gradings mod $`m`$ for $`m \mid 2r`$ as in *Scope* above (Remark 4.4). An
equivalence gives a bijection of isomorphism classes, and degree-preserving linear isomorphisms of all
$`H^*\mathrm{Hom}_+(\varepsilon, \varepsilon')`$ that respect composition. So the number of isomorphism classes with a given
dimension profile, or with a given product profile, is an invariant.

`aug_invariants.distinguishing_value(pd_1, pd_2, grading_mod=0)` compares these numbers for two knots in
$`\mathbb{R}^3`$, over the field of `set_lch`.

1. It lists all the augmentations of each knot, at every unit $`t`$ (`augmentations_by_unit`).
2. It keeps one augmentation of each isomorphism class. Unless `grading_mod` is 1 these are the homotopy classes of
   section 6.5, which are faster to find.
3. It compares how many classes have each dimension profile.
4. Only if these agree, it compares how many classes have each product profile.

It returns the smallest value whose counts differ, with its kind and the two counts, or `None`. Chekanov's two knots of
type $`m(5_2)`$, both with $`tb = 1`$ and rotation number 0, have 1 and 3 classes over $`\mathbb{F}_2`$, and the
class of the first has an $`\mathrm{End}(\varepsilon)`$ with the dimensions below, which no class of the second has:

```pycon
>>> from legendrian_links.aug_invariants import distinguishing_value
>>> chekanov = [ll.PlatDiagram(n_strands=6, front_crossings=[1, 2, 0, 2, 0, 1, 3, 4, 2, 3, 3, 1], lazy_lch=True),
...             ll.PlatDiagram(n_strands=4, front_crossings=[1, 2, 0, 2, 0, 1, 1, 0, 2, 2, 1], lazy_lch=True)]
>>> for pd_chekanov in chekanov:
...     pd_chekanov.set_lch(coeff_mod=2, lazy_augs=True, lazy_bilin=True)
>>> difference = distinguishing_value(*chekanov)
>>> difference.kind, difference.counts
('dimensions', (1, 0))
>>> difference.value.end
((-1, 1), (0, 1), (3, 1))

```

**What `None` means.** Only that these values agree. It does not show that the knots are isotopic. The function also does
not check that the knots have the same smooth type, $`tb`$ or rotation number.

*Mirrors.* For the Legendrian mirror every word of the DGA is reversed, so over $`\mathbb{F}_2`$ the category is the opposite
one: the rows and columns of the dimension table swap, and so do $`(i, \mathrm{left})`$ and $`(j, \mathrm{right})`$ in the
rank profiles. This is why the profiles keep rows and columns, and left and right, apart.

**Tests.** `tests/test_aug_category.py`

- compares $`m_1`$ and $`m_2`$ with a literal construction of the 2- and 3-copies of Proposition 4.26
  (`tests/aug_category_reference.py`);
- reproduces the unknot and trefoil computations of NRSSZ's sections 4.4.2 and 4.4.3;
- checks the strict unit, $`m_1^2 = 0`$, the transpose relation above, the duality for
  $`\varepsilon_1 = \varepsilon_2`$, and associativity on $`H^0`$;
- checks that `are_isomorphic` agrees with `are_homotopy_equivalent` on pairs of $`\mathbb{Z}`$-graded augmentations of
  knots, and for links with DGA homotopy after rescaling by units $`d_j`$ (section 6.5);
- compares `isomorphism` and `automorphism_count` with the two general methods, over $`\mathbb{F}_2`$ and
  $`\mathbb{F}_3`$, $`\mathbb{Z}`$-graded and mod 2, and checks that the isomorphisms are closed;
- checks NRSS's Corollary 8 on small links: from each $`\varepsilon`$, the closed isomorphisms to all augmentations
  number $`(q - 1)^l q^{r'}`$, with $`r'`$ the number of chords of degree $`-1`$;
- for links, compares $`m_1`$ and $`m_2`$ with the 2- and 3-copies of Proposition 4.14 and with tables worked out by
  hand for the Hopf link and the unlink of two unknots, and checks $`m_1^2 = 0`$, the Leibniz rule with its signs, the
  strict unit, associativity on $`H^0`$ and the duality for augmentations with different values on the $`t_j`$, also
  with shifted potentials and for $`m(L4a1)`$ #2, with rotation numbers $`-1`$ and $`1`$, graded mod 2;
- compares `m_k` with `m1_columns` and `m2`, with the 4- and 5-copies, with NRSSZ's section 4.4.2 for the unknot
  ($`k \leq 6`$) and with a table worked out by hand for the Hopf link ($`k \leq 7`$), and checks the
  $`A_\infty`$ relations with 3, 4 and 5 inputs, linearity, the degree $`2 - k`$ and that $`m_k`$ is 0 on the unit
  for $`k \geq 3`$;
- checks that the words of the two-component atlas links are composable and that $`\partial^2 = 0`$ with the $`t_j`$ not
  commuting (a sample; the slow run takes all 215 links, with both orientations of the second component);
- checks invariance under cyclic permutation of a grid. It forms one pair (linearized polynomial,
  $`|\mathrm{Aut}|`$) for each homotopy class, and compares the multisets of pairs for a grid, one cyclic permutation
  of its columns and one of its rows. A cyclic permutation of a grid is a Legendrian isotopy (Ozsváth, Szabó and
  Thurston, [arXiv:math/0611841](https://arxiv.org/abs/math/0611841), Lemma 4.3 and Proposition 4.4: a cyclic
  permutation is a sequence of commutations and of the grid (de)stabilizations that give Legendrian isotopies). Their
  grids become fronts by another convention, but it differs from the code's by a symmetry of the grid that takes
  cyclic permutations to cyclic permutations. $`\mathcal{A}ug_+`$ is invariant up to equivalence (NRSSZ,
  Theorem 4.20), so the multisets must agree;
- checks the dimension table on the trefoil and on two Legendrian mirrors, and for `composition` the unit, associativity
  in all degrees, $`H^0`$ against `endomorphism_algebra`, that the rank profile is the same for isomorphic
  augmentations, and rank profiles worked out by hand.

`tests/test_aug_invariants.py` checks `distinguishing_value` on Chekanov's pair and on Legendrian mirrors, and the swaps of
the mirror above. It also checks that the function finds no difference between a knot and itself with the other
orientation or after cyclic permutations of a grid. `tests/test_nrss_links.py` compares `isomorphism_class_size` with the
classes that `isomorphism_classes` lists, and `tests/test_homotopy.py` compares `homotopy_class_counts` with
`homotopy_classes`.

## 6.7 Homotopy cardinality

The homotopy classes of section 6.5 and the automorphism counts of section 6.6 together give the homotopy
cardinality of $`\mathcal{A}ug_+`$, which Ng, Rutherford, Shende and Sivek relate to the number of augmentations
and to the ruling polynomial.

- `DGA.homotopy_cardinality()` computes the homotopy cardinality of $`\mathcal{A}ug_+`$ over $`\mathbb{F}_q`$
  (here $`q = p`$, the prime `coeff_mod`; Ng, Rutherford, Shende and Sivek,
  [arXiv:1511.06724](https://arxiv.org/abs/1511.06724); *NRSS* below). It reads every dimension it needs from
  linearized *homology*, through the duality of NRSSZ (section 6.6),
  $`\dim H^k\mathrm{Hom}_+(\varepsilon,\varepsilon) = \dim LCH^\varepsilon_{1-k}`$ (their Proposition 5.4 and
  Corollary 5.6, with the degrees of their section 5.2 and Remark 5.11, which write it as
  $`LCH^\varepsilon_* \cong H^{1-*}\mathrm{Hom}_+(\varepsilon, \varepsilon)`$). It sums
  $`q^{\dim LCH_2 - \dim LCH_3 + \cdots}/|\mathrm{Aut}\,\varepsilon|`$ over the classes, where $`LCH_k`$ is the
  linearized homology of any augmentation $`\varepsilon`$ in the class.
  - $`|\mathrm{Aut}\,\varepsilon| = q - 1`$ when $`\dim LCH_1^\varepsilon = 1`$. (By the duality, $`LCH_1^\varepsilon`$
    is $`H^0\,\mathrm{Hom}_+(\varepsilon, \varepsilon)`$, which contains the identity morphism; when it has
    dimension 1 it is the field itself, with $`q - 1`$ invertible elements.)
  - Otherwise $`|\mathrm{Aut}\,\varepsilon|`$ needs the product on $`H^0\,\mathrm{Hom}_+`$, which the DGA alone does
    not have. The result is then `None` with the reason, unless the argument `automorphisms` gives
    $`|\mathrm{Aut}\,\varepsilon|`$ (section 6.6 computes it).
- `rulings.nrss_check(pd)` takes the counts $`|\mathrm{Aut}\,\varepsilon|`$ from the augmentation category (section
  6.6) and passes them on. It compares the homotopy cardinality with NRSS's two formulas, in exact arithmetic:
  - $`q^{(tb - \chi^*)/2}(q-1)^{-1}\#\mathrm{Aug}`$, and
  - $`q^{tb/2} R(q^{1/2} - q^{-1/2})`$, where their $`R`$ is $`z^{-1}`$ times the ruling polynomial of [section 6.4](augmentations.md#64-rulings-counting-augmentations-without-solving).

  The unknot, the trefoil, $`m(8_{21})`$ (16 augmentations in 10 classes over $`\mathbb{F}_2`$) and $`m(9_{45})`$
  (5 classes, with $`|\mathrm{Aut}| = 1, 1, 1, 2, 2`$) reproduce NRSS's examples.
- `rulings.nrss_check_link(pd, maslov_shifts=None)` is the same check for a link in $`\mathbb{R}^3`$ with $`l`$
  components, all with rotation number 0. The formulas are NRSS's Theorem 1 and Corollary 2 (v1) again, with
  $`(q-1)^{-l}`$ in place of $`(q-1)^{-1}`$ and $`R`$ equal to $`z^{-l}`$ times the ruling polynomial of [section 6.4](augmentations.md#64-rulings-counting-augmentations-without-solving).
  - The sum is over isomorphism classes, not homotopy classes (section 6.5). It takes $`|\mathrm{Aut}\,\varepsilon|`$
    and the dimensions of $`H^k\mathrm{Hom}_+(\varepsilon, \varepsilon)`$ from section 6.6.
  - $`\#\mathrm{Aug}`$ and the classes run over every choice of units $`t_j`$. For a knot only $`t = -1`$ occurs.
  - $`tb`$ is the sum of $`(-1)^{|a|}`$ over all chords: the $`tb`$ of the whole link, in the orientation that matches
    the gradings, and not the sum of the $`tb`$ of the components.
  - The same `maslov_shifts` go into the gradings and the rulings, and the three numbers depend on them. An odd shift is
    allowed only for $`p = 2`$. It reverses a component, and so changes $`tb`$.

  The Hopf link of section 6.6 has 7 augmentations over $`\mathbb{F}_3`$, in one class with
  $`|\mathrm{Aut}| = 4`$ and three with $`|\mathrm{Aut}| = 2`$. The cardinality is $`1/4 + 3/2 = 7/4`$, and the other
  two numbers agree:

```pycon
>>> from legendrian_links import rulings
>>> check = rulings.nrss_check_link(pd_hopf)
>>> check.cardinality.value, check.agrees()
(7/4, True)

```

  `tests/test_nrss_links.py` checks small links against known values, and the two-component atlas links with
  rotation numbers 0 and few enough chords of degree 0 (the slow run takes all of them), over $`\mathbb{F}_2`$ and
  $`\mathbb{F}_3`$.
