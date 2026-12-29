# Augmentations and rulings

[Documentation](../README.md) · [How the code works](../code_explanation.md) · Previous: [Legendrian contact homology](contact_homology.md) · Next: [Homotopy of augmentations and the augmentation category](augmentation_category.md)

This page builds on [Legendrian contact homology](contact_homology.md). Papers that the text names without a link are in the [references](reference.md#15-references).

- [6. Augmentations](#6-augmentations)
    - [6.1 What an augmentation is](#61-what-an-augmentation-is)
    - [6.2 Setting t_j = -1](#62-setting-t_j---1)
    - [6.3 Solving the polynomial equations: the search tree](#63-solving-the-polynomial-equations-the-search-tree)
    - [6.4 Rulings: counting augmentations without solving](#64-rulings-counting-augmentations-without-solving)
    - [6.8 Listing augmentations by a sweep of the front](#68-listing-augmentations-by-a-sweep-of-the-front)

The examples on this page share one Python session. It starts with these lines, which also switch off the log
messages:

```pycon
>>> import logging
>>> logging.disable(logging.CRITICAL)
>>> import sympy
>>> import legendrian_links as ll
>>> hopf = ll.PlatDiagram(n_strands=4, front_crossings=[1, 1])    # the Hopf link of section 2.2

```

## 6. Augmentations

### 6.1 What an augmentation is

An *augmentation* of a DGA $`(\mathcal{A}, \partial)`$ to a field $`\mathbb{F}`$ is an algebra map $`\varepsilon \colon \mathcal{A} \to \mathbb{F}`$ with $`\varepsilon \circ \partial = 0`$ that sends every
generator of nonzero degree to 0 (Etnyre and Ng, section 4.1). The code works with $`\mathbb{F} = \mathbb{Z}/p`$.
[Section 7.5](linearized_homology.md#75-homology-over-the-integers-and-its-torsion) is about augmentations to $`\mathbb{Z}`$.

This turns the search for augmentations into polynomial equations.

- An augmentation is decided by its values on the generators of degree 0.
- The condition $`\varepsilon \circ \partial = 0`$ only needs to be checked on generators of degree 1. For any other
  degree, every term of $`\partial a`$ contains a generator of nonzero degree, which $`\varepsilon`$ sends to 0.
- Let $`x_1, \dots, x_m`$ be the degree 0 generators. For each degree 1 generator $`a`$, setting every other generator
  to 0 in $`\partial a`$ leaves a polynomial in the $`x_i`$.
- The augmentations are the solutions of these polynomial equations over $`\mathbb{Z}/p`$. Since $`\mathbb{F}`$ is
  commutative, the $`x_i`$ can be treated as commuting variables.

`DGA.set_aug_data` builds these polynomials: it takes the differentials of degree 1 generators, sets the generators
of nonzero degree to 0, and replaces the non-commuting sympy symbols of degree 0 by commuting ones. The [trefoil
walkthrough](../trefoil_walkthrough.md) (step 9) shows the polynomials of the trefoil.

For a DGA graded in $`\mathbb{Z}/m`$ (`grading_mod = m`), "degree 1" means $`1 \bmod m`$. With $`m = 1`$, an ungraded DGA,
every generator has degree $`0 = 1 \bmod 1`$, so every generator is a variable and every differential gives an
equation.

### 6.2 Setting t_j = -1

An augmentation also has to say what each $`t_j`$ goes to. By default the code sets $`t_j = -1`$ before solving
(`coefficient_subs` in `algebra.DGA`; `dga.specialized_differentials` holds the differentials after this
substitution). Mod 2 this is the same as $`t_j = 1`$.

**For knots nothing is lost.** A $`\mathbb{Z}`$-graded augmentation of a knot to a field must send $`t`$ to `-1`
([Leverson, *Augmentations and rulings of Legendrian knots*](https://arxiv.org/abs/1403.4982), Theorem 1.1;
Theorem 3.1 says this for every even grading). For odd gradings it need not: an ungraded augmentation of the
left-handed trefoil can send $`t`$ to any $`-x^2`$ (Leverson, Theorem 1.2), but the code's LCH DGA is always
$`\mathbb{Z}`$-graded.

**For links the default can miss augmentations.**

- An augmentation of a link may send each $`t_j`$ to any nonzero value
  ([Henry and Rutherford](https://arxiv.org/abs/1308.4662), Definition 3.1).
- Leverson's later paper on links (*Augmentations and rulings of Legendrian links in* $`\#^k(S^1 \times S^2)`$,
  Theorem 1.1) shows that every even graded augmentation of a link with base points $`t_1, \dots, t_s`$ satisfies
  $`\varepsilon(t_1 \cdots t_s) = (-1)^s`$. Values of the $`t_j`$ with this product need not have an augmentation: the
  Hopf link has none over $`\mathbb{F}_3`$ at $`(1, 1)`$.
- Her Example 2.10 has an augmentation with $`\varepsilon(t_2)`$ any nonzero value and
  $`\varepsilon(t_3) = \varepsilon(t_2)^{-1}`$.

**Finding the rest: `t_values='all'`.** `set_lch(t_values='all')` builds one DGA for each choice of a unit for each
$`t_j`$ and stores them in `pd.lch_dgas_by_t`, with the counts in `pd.lch_n_augs_by_t`. It keeps `pd.lch_dga` at
$`t_j = -1`$. Units are written between $`-p/2`$ and $`p/2`$, so mod 2 the only unit is written `-1` (for the Hopf
link the only key is `(-1, -1)`). The polyfillable link of [section 9.6](planar_diagram_algebra.md#96-example-the-polyfillable-link) has 36
augmentations to $`\mathbb{Z}/3`$ at $`(t_0, t_1) = (-1, -1)`$ and 6 more at $`(1, 1)`$:

```pycon
>>> poly_t = ll.PlatDiagram(n_strands=6, front_crossings=[3, 1, 2, 2, 1, 3, 3])
>>> poly_t.set_lch(coeff_mod=3, t_values='all', lazy_bilin=True)
>>> poly_t.lch_n_augs_by_t
{(-1, -1): 36, (-1, 1): 0, (1, -1): 0, (1, 1): 6}

```

Each choice with augmentations has $`t_0 t_1 = 1`$, as Leverson's theorem says. `t_values` also takes one choice, as a
tuple.

**Back to the Hopf link.** Its generators have degrees $`-1, 1, 1, 1`$ ([section 3.2](diagrams.md#32-gradings-of-chords)), so there are no degree 0
generators and no equations (section 6.1), and the only augmentation is the zero map:

```pycon
>>> hopf.set_lch(coeff_mod=2)
>>> hopf.lch_dga.specialized_differentials
{{1}: 0, {2}: 0, {3}: {1}*{2}, {4}: {2}*{1}}
>>> hopf.lch_dga.aug_polys, hopf.lch_dga.augmentations
([], [{}])

```

### 6.3 Solving the polynomial equations: the search tree

Finding the points of an algebraic set over a finite field is hard in general, and the number of solutions can be
huge (the number of augmentations of an n-copy grows very fast). The code uses a depth-first search that mixes
simple algebra with case splitting. It lives in `polynomials.py` and is adapted from Steven Sivek's Sage program
`lch.sage`. For plats in $`\mathbb{R}^3`$, section 6.8 has another way, which solves no equations. The main function is

```
polynomials.zero_set(polys, symbols, modulus, ...)
```

Each node of the search (`SolutionSearchNode`) holds some substitutions of values for variables. Running a node
does the following.

1. **Substitute.** Apply the substitutions made so far to the polynomials.
2. **Clean up.** Drop polynomials that became 0. If a nonzero constant appears, the node has no solutions and is
   marked unsolvable.
3. **Solve affine equations.** If a polynomial has degree at most 1, $`a_1 x_1 + \dots + a_m x_m + r`$ with $`r`$ a
   constant, and some coefficient $`a_i`$ is invertible mod $`p`$, solve it for that variable:
   $`x_i = -a_i^{-1} \bigl(r + \textstyle\sum_{j \neq i} a_j x_j\bigr)`$. Record this substitution and repeat steps 1 to 3 until nothing changes.
   (A polynomial such as $`x + y^2`$ is not solved this way, even though it is linear in $`x`$.)
4. **Simplify.** Two simplifications can reveal new affine equations, so if either changes anything, go back to
   step 1. Both only change speed: the search splits into cases anyway and finds the same solutions.
   - *Gröbner basis.* At the first node of a search (`groebner_mode='root'`, the default), replace the polynomials
     by a Gröbner basis of the ideal they generate, if that basis has no more polynomials. The computation is given 0.1
     seconds (`GROEBNER_TIMEOUT_DEFAULT`); if it takes longer it is abandoned. `groebner_mode='every'` tries a
     Gröbner basis at every node, and `'never'` skips it. With `aug_fill_na` a DGA uses `'never'`, so that the same
     augmentations are kept everywhere.
   - *Linear reduction.* At every node, and at the first when the Gröbner basis changes nothing,
     `linear_reduce_polys` row reduces the polynomials as vectors of coefficients, eliminating the monomials of
     highest degree first. Any combination of the polynomials with constant coefficients that is affine then shows
     up.
5. **Mark free variables.** A variable that no longer appears in any polynomial can take any value. Instead of
   splitting into $`p`$ cases, it is marked as free (the value `None`).
6. **Branch.** If polynomials are left, pick the unset variable that appears in the most terms of the remaining
   polynomials (ties go to the one that comes first in `symbols`), and make one child node for each of its $`p`$ possible values.
   A term counts once for each variable in it, whatever its power.

A node with no polynomials left is a solution. The search keeps a stack of living nodes and always runs the newest
one, so it goes deep first and the memory it needs stays small: only the path from the root and the siblings along
it.

**History.** `groebner_mode='every'` (a Gröbner basis at every node, step 4) was the behavior before December 19,
2026. On four of the slowest Petkova and Schwartz grids it was about 7 to 16 times slower than `'root'` (for example
567 s against 36 s), because about 80% of those bases came back unchanged or larger.

The choices in steps 3 to 6 come from the shape of LCH polynomials.

- Many of them have degree 1, or reach degree 1 after a few substitutions, so affine solving removes many variables
  without branching.
- Branching on the variable that appears most often makes the most polynomials simpler at once.
- Marking free variables avoids enumerating solutions that differ only in variables that the equations do not see.

**Implementation note.** The polynomials are not sympy expressions. They are elements of one sparse polynomial ring
$`\mathbb{Z}/p[x_1, \dots, x_m]`$ (`polynomials.polynomial_ring`, sympy's `ring` with the graded lexicographic order),
shared by the whole tree. A polynomial in this ring is stored as a dictionary from exponents to coefficients, so the
cost of an operation grows with the number of terms rather than with the number of variables.

- A substitution (step 1) is a single ring operation, `compose`, which replaces all the substituted variables at
  once, with no conversion to and from sympy expressions.
- The Gröbner basis of step 4 is computed in the same ring with Buchberger's algorithm (`ring_ideal_basis`). Sympy
  also offers F5B, which gives the same reduced basis, but Buchberger was about 15% faster on the atlas searches.
- The branching count of step 6 reads the exponents of each term directly (`_generator_term_counts`).
- Each node stores only the substitutions it added, with a pointer to its parent (`SubsNode`), so the substitutions
  are not copied from node to node.

Here is a small system over $`\mathbb{Z}/3`$, with polynomials $`ab + c + 1`$ and $`a + b`$:

```pycon
>>> from legendrian_links import polynomials
>>> a, b, c = sympy.symbols('a b c')
>>> solutions = polynomials.zero_set([a*b + c + 1, a + b], [a, b, c], modulus=3)
>>> [sorted(s.items(), key=str) for s in solutions]
[[(a, 2*b), (b, 0), (c, 2)], [(a, 2*b), (b, 1), (c, 0)], [(a, 2*b), (b, 2), (c, 0)]]

```

The search solved the affine equation $`a + b = 0`$ as $`a = 2b`$. That left $`2b^2 + c + 1`$, which has degree 2, so
the search branched on $`b`$. In each branch the last polynomial has degree 1 and gives $`c`$:

![The search tree of the small example](../figures/search_tree.svg)

The answer keeps $`a`$ as the expression `2*b`. This is a *compressed* solution: values may be expressions in other
variables, and free variables have the value `None`. `expand_zero_set_from_unset` turns compressed solutions into
plain ones, one for each of the $`p^k`$ choices of its $`k`$ free variables:

```pycon
>>> expanded = polynomials.expand_zero_set_from_unset(solutions, modulus=3)
>>> sorted(sorted(s.items(), key=str) for s in expanded)
[[(a, 0), (b, 0), (c, 2)], [(a, 1), (b, 2), (c, 0)], [(a, 2), (b, 1), (c, 0)]]

```

**Implementation note.** `expand_zero_set_from_unset` first writes every value of a compressed solution as a
polynomial in the free variables alone, once, and then evaluates those polynomials with Python integers at each
choice of the free variables, which is much faster than substituting with sympy at every point.

**From solutions to augmentations.** For a DGA, `dga.set_augmentations()`

- runs `zero_set` on `dga.aug_polys`,
- stores the compressed solutions in `dga.augmentations_compressed` and the count in `dga.n_augs`, and,
- unless `decompress=False`, expands them into `dga.augmentations`.

When there are too many to expand (there can be $`2^{100}`$ or more), keep `decompress=False` and work with the
compressed ones: each stands for $`p^k`$ augmentations, where $`k`$ is its number of free variables. The [trefoil
walkthrough](../trefoil_walkthrough.md) (step 10) shows a compressed augmentation with a free variable.

**Variants for hard cases.**

- `batch_zero_set`, reached through `set_augmentations(batch_size=...)`, adds the polynomials a batch at a time: it
  solves the first batch and then adds the next batch to each solution.
- `filtered_zero_set`, reached through `set_augmentations(filtered=True)`, does the same one filtration level at a
  time, for filtered DGAs such as the PDA.
- `zero_set(..., existence_only=True)` decides only whether a solution exists, and stops at the first one.

**Portability note.** The Gröbner timeout uses a POSIX signal, which only works in the main thread. So in other
threads and on Windows, the Gröbner step is skipped. The compressed solutions can then look different (a value can be
1 where it was an expression that equals 1), but they stand for the same augmentations. The web app runs each
computation in the main thread of a separate process, so on POSIX systems it keeps the timeout.
[Troubleshooting](../troubleshooting.md#threading-and-gröbner-bases) says more about this. The signal can also arrive just after the Gröbner computation has finished, while the timer
is being cleared; the search catches that case too and treats it as an ordinary timeout.

### 6.4 Rulings: counting augmentations without solving

A *normal ruling* of a front pairs its strands into eyes.

- The two strands born at a left cusp are partners, and the two strands that die at a right cusp must be partners.
- Partners never cross.
- At every other crossing the two strands either pass through each other or *switch*: each strand turns back into
  the other's path, so the strands keep their partners.
- A switch is *normal* when, in the vertical slice at the crossing, the two eyes that meet there are nested or
  disjoint, not interlaced. A normal ruling has only normal switches.

![The trefoil front three times, each with its two eyes shaded yellow and blue and its switches circled. First ruling: switches at all three crossings {1}, {2}, {3}, so the eyes never cross, giving 3 - 2 + 1 = 2, the term z^2. Second ruling: one switch, at {1}; the eyes cross at {2} and {3} and overlap in the lens between them, giving 1 - 2 + 1 = 0, the term 1. Third ruling: one switch, at {3}, the mirror image of the second, also giving 1. The total is z^2 + 2, the {0: 2, 2: 1} that ruling_polynomial returns](../figures/trefoil_rulings.svg)

*The three normal rulings of the trefoil front. Each eye is shaded in its own color, and where the eyes overlap the
colors mix. The switches are circled. Each ruling contributes $`z`$ to the power (switches − right cusps +
components), as the ruling polynomial below explains, so the total is $`z^2 + 2`$.*

**Grading.** The ruling is $`\rho`$-graded when every switch is at a crossing whose degree (the grading of its chord,
[section 3.2](diagrams.md#32-gradings-of-chords)) is $`0 \bmod \rho`$. Here $`\rho = 0`$ means $`\mathbb{Z}`$-graded and $`\rho = 1`$ ungraded, and
$`\rho`$ must divide $`2\,\mathrm{rot}`$ of every component, that is $`2\gcd`$ of the rotation numbers (Leverson's
$`2r(\Lambda)`$). ($`\rho`$ plays the role of `grading_mod` for the DGA: a
$`\rho`$-graded augmentation is one of the DGA graded mod $`\rho`$.)

**The ruling polynomial.** The *ruling polynomial* sums $`z^{\#\text{switches} - \#\text{right cusps} + \#\text{components}}`$
over the $`\rho`$-graded normal rulings. It is a Legendrian isotopy invariant, and it is cheap: `rulings.py` sweeps
the front from left to right, keeping only the current pairing of the strands and a count of rulings by number of
switches, so it never looks at disks or polynomial equations. For knots the convention is Chekanov and Pushkar's, the
one in Chongchitmate and Ng's atlas; for a link with $`c`$ components it is $`z^c R(z)`$ in Henry and Rutherford's
notation.

```pycon
>>> trefoil_r = ll.PlatDiagram(n_strands=4, front_crossings=[1, 1, 1])
>>> trefoil_r.ruling_polynomial()
{0: 2, 2: 1}
>>> figure_eight = ll.PlatDiagram(n_strands=4, front_crossings=[1, 2, 2, 0, 0, 1, 1])    # as in section 7.3
>>> figure_eight.ruling_polynomial(rho=0), figure_eight.ruling_polynomial(rho=1)
({0: 1}, {0: 1, 2: 1})

```

So the trefoil has ruling polynomial $`z^2 + 2`$, and the figure eight knot has one graded ruling and two ungraded ones.
The answer is

- a dict from the exponent of $`z`$ to the number of rulings,
- `{}` when there are no $`\rho`$-graded rulings, and
- `None` when $`\rho`$ does not divide $`2\,\mathrm{rot}`$ of every component.

For links, the degrees of crossings between two components depend on the Maslov potential chosen on each component.
`ruling_polynomial` uses the potentials of the `PlatDiagram`, and its argument `maslov_shifts` shifts the potential
of each component.

**Rulings count augmentations.** A front has a $`\rho`$-graded normal ruling exactly when its DGA has a
$`\rho`$-graded augmentation (Fuchs, Sabloff, Leverson). Henry and Rutherford (Theorem 1.1) show more: the ruling
polynomial fixes the number of $`\rho`$-graded augmentations to every finite field $`\mathbb{F}_q`$. For $`\rho = 0`$
and $`\rho = 1`$, with $`P(z)`$ the polynomial that `ruling_polynomial` returns (the convention of these pages, not Henry
and Rutherford's $`R`$), the number is

```math
q^{(\chi^* + c)/2}\, P(z), \qquad z = q^{1/2} - q^{-1/2},
```

where $`c`$ is the number of components and $`\chi^*`$ is Ng and Sabloff's Euler characteristic

```math
\chi^* = \sum_{k \geq 0} (-1)^k a_k + \sum_{k < 0} (-1)^{k+1} a_k,
```

with $`a_k`$ the number of generators of degree $`k`$. (For $`\rho = 1`$ every degree is 0, so $`\chi^*`$ is the
number of generators.) Two checks:

- **Trefoil.** With three generators of degree 0 and two of degree 1, $`\chi^* = 1`$, so over $`\mathbb{Z}/3`$ there
  should be $`3 \cdot (\tfrac{4}{3} + 2) = 10`$ augmentations.
- **Figure eight knot.** With generators of degrees $`-1, -1, 0, 0, 0, 1, 1, 1, 1`$ ([section 7.3](linearized_homology.md#73-a-second-example-the-figure-eight-knot)),
  $`\chi^* = 2 + 3 - 4 = 1`$ and $`P = 1`$, so over $`\mathbb{Z}/2`$ there should be $`2`$, as [section 7.3](linearized_homology.md#73-a-second-example-the-figure-eight-knot) finds.

The search of section 6.3 agrees:

```pycon
>>> trefoil_r.set_lch(coeff_mod=3, lazy_bilin=True)
>>> trefoil_r.lch_dga.n_augs
10
>>> figure_eight.set_lch(coeff_mod=2, lazy_bilin=True)
>>> figure_eight.lch_dga.n_augs
2

```

**Normalized counts.** `rulings.henry_rutherford_number` computes Henry and Rutherford's normalized count from a
ruling polynomial. Their count lets each $`\varepsilon(t_j)`$ be any unit, while the default DGA fixes $`t_j = -1`$
(section 6.2). For knots the two agree for even $`\rho`$, and for odd $`\rho`$ over $`\mathbb{F}_2`$ and
$`\mathbb{F}_3`$ (section 6.2; in these two fields every value $`-x^2`$ of a unit $`x`$ is $`-1`$). For links the
default can find fewer. `tests/test_rulings.py` compares
the two counts over $`\mathbb{F}_2`$ and $`\mathbb{F}_3`$, where every unit is $`\pm 1`$, after adding up the
augmentations over every choice $`t_j = \pm 1`$.

**The number itself.** `rulings.augmentations_over_units` gives the number of $`\rho`$-graded augmentations of a plat in
$`\mathbb{R}^3`$ to $`\mathbb{F}_q`$, over all choices of units $`t_j`$ together, for every $`\rho`$ that divides
$`2\,\mathrm{rot}`$ of every component. It is the sum over the $`\rho`$-graded normal rulings of

```math
(q - 1)^{j + c}\, q^r
```

(Henry and Rutherford, [arXiv:1308.4662v2](https://arxiv.org/abs/1308.4662v2), Theorem 3.4 and the proof of Theorem
1.1). Here $`j`$ is the number of switches minus the number of right cusps, $`c`$ is the number of components, and $`r`$
is the number of *returns* of degree $`0 \bmod \rho`$, plus the number of right cusps when $`\rho = 1`$. A return is a
crossing without a switch where the two eyes are interlaced just before it. The function uses the sweep of
`ruling_polynomial` and multiplies by $`q`$ at each return.

For the trefoil, the ruling with three switches gives $`(q - 1)^2`$. Each of the other two has one switch and one
return, and gives $`q`$. The sum is $`(q - 1)^2 + 2q = q^2 + 1`$:

```pycon
>>> from legendrian_links import rulings
>>> trefoil_front = rulings.ruling_front(trefoil_r)
>>> rulings.augmentations_over_units(trefoil_front, q=3)
UnitsCount(number=10, exact=True)

```

`exact` says whether the number is also the number at $`t_j = -1`$. It is when no other units can occur: over
$`\mathbb{F}_2`$, for a knot with $`\rho`$ even, and for a knot over $`\mathbb{F}_3`$. It also is when the number is 0.
Otherwise the number is an upper bound at $`t_j = -1`$, and at every other choice of units. Section 6.8 uses it to choose
how to find the augmentations.

#### Listing the rulings

`normal_rulings` lists the $`\rho`$-graded normal rulings of a plat in $`\mathbb{R}^3`$ one by one. The definition is
Leverson's ([arXiv:1403.4982](https://arxiv.org/abs/1403.4982), Definition 2.8 and Figure 7; for links
[arXiv:1510.06071v1](https://arxiv.org/abs/1510.06071v1), Definition 2.11). Each ruling has its switches, the eye of the
strand in each place before each crossing and at the right end, and its power of $`z`$. Crossings are numbered from 1 at
the left, and eye $`j`$ starts at the $`j`$-th left cusp from the top. The figure eight knot has two ungraded rulings:

```pycon
>>> figure_eight = ll.PlatDiagram(n_strands=4, front_crossings=[1, 2, 2, 0, 0, 1, 1])
>>> found = rulings.normal_rulings(figure_eight, rho=1)
>>> [(ruling.switches, ruling.power) for ruling in found.rulings]
[((3, 4, 7), 2), ((7,), 0)]
>>> found.degrees
(0, 1, -1, 1, -1, 0, 0)
>>> found.rulings[0].eyes[2], found.rulings[0].eyes[-1]
((1, 2, 2, 1), (2, 2, 1, 1))

```

Just before crossing 3, eye 1 is in the first and the last place, and eye 2 is nested in it. So a switch is allowed there
for $`\rho = 1`$. For $`\rho = 0`$ it is not, as crossing 3 has degree $`-1`$, and only the second ruling is left.

**No dead ends.** A search from left to right alone would follow many pairings that cannot close at the right cusps. So
a first sweep goes from right to left. It finds for each crossing the pairings from which the right end can be reached.
Without a switch the pairing before a crossing is the one after it with the two strands exchanged, and with a switch it is
the same one. The search from the left then takes only steps to such pairings, so each of its paths ends in a ruling.

**Order and limits.** At the first crossing where two rulings differ, the one with a switch there comes first. The search
stops after `max_rulings` rulings, so the others cost no time. Their number comes from the sweep for the ruling
polynomial, and it is `found.number`. `max_pairings` limits the pairings that this sweep keeps, and also those that the
sweep from the right keeps. Beyond it there is a `SweepLimitError`.

**The page.** `rulings_page` in `ruling_pages.py` makes an HTML page of the rulings, and `save_rulings` writes it to a
file. The web app shows the same page at `/rulings`, through `web/plat_pages.py`. Between two crossings an eye is shaded
between its two strands. At a switch its edge goes to the crossing and back, and at another crossing along its strand.
The front is drawn by the part of `data/plat_drawing.js` that the page of the linearized homology
([section 7.2](linearized_homology.md#72-how-the-code-computes-it)) uses too. Before the page is made, `check_rulings`
checks the list with code that the list does not use:

- Every ruling starts at the left cusps and closes at the right ones. Its eyes are exchanged at the crossings without a
  switch and stay at the others. The two eyes at a switch are disjoint or nested, and its degree is 0 mod $`\rho`$. The
  power of $`z`$ is right.
- The rulings are in their order, so none is there twice. `found.number` is the sum of the coefficients of the ruling
  polynomial.
- If all rulings are listed, their terms add up to the ruling polynomial.
- If the limit cut the list off, it has `max_rulings` rulings, and none before the last one is left out. For this, the
  rulings that come before the last one are counted. Such a ruling agrees with the last one up to some crossing, and has a
  switch there where the last one has none. So for each crossing where the last one could have a switch but has none, a
  sweep from there to the right end counts the ways to go on after a switch. Each of these sweeps has the limit
  `max_pairings` to itself. It keeps only pairings that the sweep of the whole front keeps too, so it stays within a limit
  that was enough for the list.

If something is wrong, there is a `RuntimeError` and no file.

#### Rulings with 1-handles

For a link in $`\#^k(S^1 \times S^2)`$ ([section 8](contact_homology.md#8-links-in-connected-sums-of-s1-x-s2-1-handles)) the rulings are [Leverson's](https://arxiv.org/abs/1510.06071)
(Definition 2.11). They satisfy the conditions above, and one more: at the two ends of the front, which the handles
glue together, each handle strand is paired with a strand of the same handle, by the same pairing at both ends.

**How the code sweeps.** A plat has its handle strands at the top of both ends, in the same order. So `rulings.py`
starts the sweep from every such pairing of the handle strands (with the cusp strands below paired as usual), and
keeps the rulings that end where they started.

**Grading of handle pairs.** A pair of handle strands need not meet a cusp. So being $`\rho`$-graded also asks that the
upper strand of each pair have Maslov potential one more than the lower one, mod $`\rho`$, as every pair born at a
cusp does.

- The published version of Leverson's paper (Pacific J. Math. 288 (2017), Definition 2.14) asks this of every pair;
  the arXiv version grades only the switches. The code follows the published definition.
- Her proof of Theorem 1.3 needs it: the augmentation she builds from a ruling sends $`c^0_{ij}`$ to 1 for each pair
  $`i < j`$, and $`|c^0_{ij}| = \mu(i) - \mu(j) - 1`$.

Without this condition, two parallel strands through one handle would have a graded ruling and no graded augmentation:

```pycon
>>> two_circles = ll.PlatDiagram(n_strands=2, front_crossings=[], num_one_handle=1, num_strands_per_handle=[2])
>>> two_circles.ruling_polynomial(rho=1), two_circles.ruling_polynomial(rho=0)
({2: 1}, {})
>>> two_circles.ruling_polynomial(rho=0, maslov_shifts=[1, 0])
{2: 1}

```

What Leverson proves about rulings with handles, and what the tests check:

- the ruling polynomial is still a Legendrian isotopy invariant (her Theorem 1.2);
- a $`\rho`$-graded ruling exists exactly when a $`\rho`$-graded augmentation to a field does (Theorem 1.3);
- a handle with an odd number of strands has neither (Corollary 4.3);
- her Example 2.5 (Figure 6), redrawn as a plat in `tests/test_rulings.py`, gives the $`z^{-1} + z`$ of her Example
  2.15 (2.17 when published) as $`z^2 + z^4`$ (three components);
- the tests also check [Lavrov and Rutherford's](https://arxiv.org/abs/1206.5437) 2-graded ruling polynomials of
  the links $`A_\lambda A_{-\mu}`$ in $`S^1 \times S^2`$ (Theorem 4.6), for every $`|\lambda| + |\mu| \leq 7`$.

### 6.8 Listing augmentations by a sweep of the front

For a plat in $`\mathbb{R}^3`$ and a prime $`p`$ there is a second way to find the augmentations to
$`\mathbb{F}_p`$. It moves along the front from left to right, keeps small matrices, and solves no equations. It lives
in `aug_sweep.py`, and `aug_method='sweep'` gives its list to the DGA. The solver of section 6.3 is the default, and
`aug_method='auto'` chooses between the two (at the end of this section).

**The matrices.** Number the $`n`$ strands $`0, \dots, n - 1`$ from the top. Between two crossings the sweep keeps a
strictly upper triangular $`n \times n`$ matrix $`D`$ over $`\mathbb{F}_p`$.

- **Start.** $`D_{2i,2i+1}`$ is the value of the $`t`$ monomial of the disks that begin at left cusp $`i`$: a product
  of values of the $`t_j^{\pm 1}`$ whose base points lie there, and 1 if there are none. All other entries are 0.
- **At a front crossing** of strands $`k`$ and $`k + 1`$ the entry $`D_{k,k+1}`$ must be 0. Otherwise this choice of
  values is dropped. The chord of the crossing then takes a value $`v`$: any element of $`\mathbb{F}_p`$ if its degree
  is $`0 \bmod \rho`$, where $`\rho`$ is `grading_mod`, and only 0 if not. Let $`s_u`$ and $`s_d`$ be the signs of the
  `u` and `d` corners of the crossing (sections [4.1](diagrams.md#41-what-is-counted) and [5.2](contact_homology.md#52-signs)). Add $`s_u v`$ times row $`k + 1`$ to row $`k`$, then add
  $`s_d v`$ times column $`k`$ to column $`k + 1`$, and then swap rows $`k`$ and $`k + 1`$ and columns $`k`$ and
  $`k + 1`$.
- **End.** After the last front crossing, $`D_{2i,2i+1} = -1`$ for every right cusp $`i`$.

The augmentations are the choices of values that get through. The chords of the right cusps have degree 1, so their
value is 0. With `grading_mod` 1 they have degree 0 as well, and then each takes any value.

Different choices of values often lead to the same matrix. The sweep keeps each matrix once, with the number of ways
to reach it, so counting needs much less work than listing. To list the augmentations it goes back over the same
matrices, and builds only the rows that reach the end.

**The trefoil over $`\mathbb{F}_2`$.** The front is `[1, 1, 1]` on 4 strands, and all three crossings have degree 0.
Signs do not matter mod 2. Write a matrix as the list of its entries that are 1, so `01 23` has $`D_{01} = D_{23} = 1`$.

| After | Matrix | Values of the chords so far |
|---|---|---|
| the left cusps | `01 23` | none |
| crossing 1 | `02 13` | 0 |
| | `01 02 13 23` | 1 |
| crossing 2 | `01 23` | 00, 01 |
| | `01 02 13 23` | 10 |
| | `02 13` | 11 |
| crossing 3 | `02 13` | 000, 010, 101 |
| | `01 02 13 23` | 001, 011, 100 |
| | `01 23` | 110, 111 |

For example, take the matrix `01 02 13 23` after crossing 1 and the value 1 at crossing 2. Adding row 2 to row 1 changes
$`D_{13}`$ from 1 to 0. Adding column 1 to column 2 changes $`D_{02}`$ from 1 to 0. This leaves `01 23`, and swapping
strands 1 and 2 gives `02 13`. The entry $`D_{12}`$ is 0 before every crossing here, so no choice is dropped on the
way. At the end $`D_{01}`$ and $`D_{23}`$ must be $`-1 = 1`$, which leaves the 5 choices 001, 011, 100, 110 and 111.

**Why it is right, in short.** The docstring of `aug_sweep.py` has the proof in the conventions of the code.

- *Partial disks.* $`D_{ij}`$ is the sum of the values of the partial disks that begin at a left cusp and have strand
  $`i`$ on top and strand $`j`$ at the bottom at this place. At a crossing such a disk goes on without a corner, or it
  turns at a `u` or a `d` corner, which gives the rule above. The disks of [section 4](diagrams.md#4-disks) whose positive corner is a front
  crossing $`q`$ of strands $`k`$ and $`k + 1`$ are the partial disks that stop there. So $`D_{k,k+1}`$ is
  $`\varepsilon(\partial q)`$ up to a sign that depends only on $`q`$, and it must be 0. At a right cusp with chord
  $`c`$ there is one more disk, with value 1, so $`\varepsilon(\partial c) = 1 + D_{2i,2i+1}`$.
- *One sign for each strand* (this step has not been verified by a person). Multiply row $`i`$ of $`D`$ by 1 if strand $`i`$ points right and by $`-1`$ if it points
  left. The new matrix $`M`$ has $`M^2 = 0`$, and a crossing changes it to $`B^{-1} M B`$ for an invertible $`B`$. $`D`$
  itself need not have $`D^2 = 0`$. The sweep works with $`D`$ and uses $`M`$ only in the next step.
- *Dropping by rulings.* Each $`M`$ pairs the strands in one way, which the ranks of blocks of $`D`$ determine. For an
  augmentation these pairings form a normal ruling that is graded mod $`\rho`$ (section 6.4). So the sweep can drop a
  matrix as soon as no such ruling has its pairing there. This saves time and memory and does not change the
  answer. `prune=False` turns it off. In the table above, `02 13` after crossing 3 pairs strand 0 with 2 and 1 with 3,
  which no right cusp allows, so it is dropped.

Henry and Rutherford ([arXiv:1308.4662v2](https://arxiv.org/abs/1308.4662v2)) have this recursion in their
conventions (Lemma 5.4 with formula (11)), the bijection between augmentations and the sequences of matrices that they
call A-form Morse complex sequences (Theorem 5.2), and the ruling that such a sequence gives (Section 6.1.2 with Lemma
4.5).

**How to use it.** `set_lch` and `lch_dga_with_shifts` take `aug_method='sweep'`:

```pycon
>>> pd_sweep = ll.PlatDiagram(n_strands=4, front_crossings=[1, 1, 1])
>>> pd_sweep.set_lch(coeff_mod=2, aug_method='sweep')
>>> pd_sweep.lch_dga.augmentations_compressed.values.tolist()
[[0, 0, 1], [0, 1, 1], [1, 0, 0], [1, 1, 0], [1, 1, 1]]
>>> pd_sweep.lch_dga.augmentations[0]
{{1}: 0, {2}: 0, {3}: 1}
>>> pd_sweep.lch_dga.lin_poly_list
[q + 2]

```

The DGA then stores a table (`algebra/aug_table.py`) in `augmentations_compressed`, in place of the compressed
solutions of section 6.3. It has one row for each choice of values, one column for each front crossing of degree
$`0 \bmod \rho`$, and a list of free generators, which take every value. These are the right cusps when `grading_mod` is
1. A table takes little memory, so a long list can stay in this form. `linearized_poincare_counts` reads the table
directly over $`\mathbb{Z}/2`$. Here is the trefoil with `grading_mod` 1, where 5 rows and 2 free cusps give
$`5 \cdot 2^2 = 20`$ augmentations:

```pycon
>>> ungraded = pd_sweep.lch_dga_with_shifts(grading_mod=1, aug_method='sweep', lazy_augs=True)
>>> ungraded.set_augmentations(decompress=False, max_rows=1000)
>>> table = ungraded.augmentations_compressed
>>> len(table), table.free, ungraded.n_augs
(5, ({4}, {5}), 20)
>>> ungraded.linearized_poincare_counts()
{3: 20}

```

- **Only the number.** `aug_sweep.plat_count` counts without listing, so it reaches diagrams with far more augmentations.
  It needs no disks and no DGA:

```pycon
>>> from legendrian_links import aug_sweep
>>> aug_sweep.plat_count(ll.PlatDiagram(n_strands=4, front_crossings=[1] * 61, lazy_disks=True), p=2)
1537228672809129301

```

- **Limits.** The sweep stops with a `SweepLimitError` before it goes over a limit: `max_rows` (rows of the list),
  `max_matrices` (matrices made at one crossing) or `max_bytes` (estimated memory). The message names the limit. To
  raise one, build the DGA with `lazy_augs=True` and give the limit to `set_augmentations`, as above. A DGA keeps the
  augmentations it had when a limit is hit, and the solver never takes over by itself.
- **What it refuses.** A `ValueError` says so for a diagram with 1-handles, a `coeff_mod` that is not a prime, a
  component whose $`2\,\mathrm{rot}`$ is not $`0 \bmod \rho`$, and `maslov_shifts` with odd differences over an odd
  $`p`$. The DGA of `set_lch` is graded over $`\mathbb{Z}`$, so there every rotation number must be 0. Use
  `lch_dga_with_shifts` for other gradings.
- **Other solver options.** `batch_size` and `filtered` belong to the solver and are refused here.

**Which one to use.**

- *The solver* is the default. It handles 1-handles, the PDA and any DGA. Its compressed list can stand for far more
  augmentations than anyone can list, as for n-copies and many ungraded links.
- *The sweep* covers plats in $`\mathbb{R}^3`$ over $`\mathbb{F}_p`$. It lists every augmentation, so its memory grows
  with their number. It is much faster when there are thousands of them.
- *Both can be avoided* when the front has no ruling, as the next part explains.

Two knot diagrams over $`\mathbb{F}_2`$ with $`\mathbb{Z}`$ gradings, on one machine. The first number is the time of
`set_augmentations(decompress=False)`, the second that of `linearized_poincare_counts` after it. The plats are in
`tests/test_aug_sweep.py`.

| Plat | Augmentations | Solver | Sweep |
|---|---|---|---|
| `M15N52940` (10 strands) | 32,448 | 5.2 s, 4.0 s | 0.1 s, 0.04 s |
| `K15N41185` (8 strands) | 414,528 | 56 s, 182 s | 0.5 s, 0.7 s |

**The numbering differs.** The sweep lists the augmentations in lexicographic order of their values from left to right,
with the right cusps last. The solver lists them in the order of its search: for the trefoil above 011, 001, 110, 100,
111. So the keys of `bilin_polys` and the entries of `homotopy_classes` mean different augmentations for the two
methods. `fill_na` can also keep different ones, because the two methods can leave different generators free.

**Choosing before searching.** The rulings of the front (section 6.4) usually take milliseconds. `aug_choice.py` reads
two things from them, with the same `grading_mod` and `maslov_shifts` as the DGA:

- *None.* Without a $`\rho`$-graded normal ruling there is no $`\rho`$-graded augmentation to any field, for any units
  $`t_j`$ (Leverson, [arXiv:1510.06071v1](https://arxiv.org/abs/1510.06071v1), Theorem 1.1). With 1-handles this is
  Theorem 1.3 of the published version (Pacific J. Math. 288 (2017), 381-423), for the graded rulings of its Definition
  2.14. The arXiv version grades only the switches, and that is not enough here (section 6.4, "Grading of handle
  pairs"). The converse can fail at a fixed choice of the $`t_j`$, so a ruling proves nothing about $`t_j = -1`$ for a
  link.
- *How many.* In $`\mathbb{R}^3`$, `rulings.augmentations_over_units` bounds the number of augmentations at every choice
  of units.

`aug_method='solver'` uses the first: without a ruling it does not search, and the DGA is as if the search had found
nothing. `aug_method='auto'` uses both:

| What the rulings say | What `'auto'` does |
|---|---|
| there is no ruling | no search |
| at most `aug_choice.MAX_LISTED` = 1,000,000 augmentations | the sweep |
| more augmentations, or 1-handles and a ruling | the solver |
| nothing: `coeff_mod` is not a prime, or $`\rho`$ does not divide $`2\,\mathrm{rot}`$ of every component | the solver |
| the limit on the pairings is reached | the solver |

```pycon
>>> pd_auto = ll.PlatDiagram(n_strands=4, front_crossings=[1, 1, 1])
>>> pd_auto.set_lch(coeff_mod=3, lazy_bilin=True, aug_method='auto')
>>> pd_auto.lch_dga.augmentations_compressed    # a table, so this is the sweep
AugTable(10 rows, generators=({1}, {2}, {3}), free=())

```

- **The log** says in one line what was chosen and why.
- **When.** The rulings are counted when the augmentations are first asked for, so not by `set_lch(lazy_augs=True)`. All
  the DGAs of `t_values='all'` share one count.
- **What the first limit counts.** `MAX_LISTED` is about the expanded list. With `grading_mod` 1 this is the number of
  rows of the table times $`p`$ for each right cusp.
- **Too many augmentations.** `'auto'` then takes the solver, and `set_lch` expands its solutions as it always does. For
  a very long list use `lazy_augs=True` and `set_augmentations(decompress=False)`, as with `'solver'`.
- **The limit on the pairings.** The sweep of rulings keeps the pairings of the strands that can occur, and their number
  grows quickly with the number of strands: 10,131 over the whole front for the 3-copy of the trefoil, and 865,158 for
  the 4-copy. With 1-handles there is one sweep for each starting pairing, $`(N - 1)!!`$ of them for a handle with
  $`N`$ strands. `aug_choice.MAX_PAIRINGS` = 100,000 bounds the total, which takes about half a second. Over it the
  solver runs as if there were no rulings.
- **Limits of the sweep of augmentations.** If the sweep that `'auto'` chose reaches one of its own limits, the solver
  takes over.
- **The solver alone.** Set `dga.aug_shortcut = None` before `set_augmentations`. The tests that check rulings or the
  sweep against the solver do this.

None of this applies to the PDA (`set_rsft`), because the theorems are about the LCH DGA.
