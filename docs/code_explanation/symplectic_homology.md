# Symplectic homology

[Documentation](../README.md) · [How the code works](../code_explanation.md) · Previous: [Contact homology after surgery](surgery.md) · Next: [Code architecture](architecture.md)

This page builds on [contact homology after surgery](surgery.md). Papers that the text names without a link are in the [references](reference.md#15-references).

- [11.6 Symplectic homology](#116-symplectic-homology)
- [11.7 The Laurent handle model](#117-the-laurent-handle-model)
- [11.8 Splitting by conjugacy class](#118-splitting-by-conjugacy-class)

The examples on this page share one Python session. It starts with these lines, which also switch off the log
messages:

```pycon
>>> import logging
>>> logging.disable(logging.CRITICAL)
>>> import legendrian_links as ll
>>> from legendrian_links.surgery.quiver_dga import QuiverDGA
>>> unknot_q = QuiverDGA.from_plat_diagram(ll.PlatDiagram(n_strands=2, front_crossings=[]))

```

## 11.6 Symplectic homology

The 4-manifold $`X`$ of [section 11.1](surgery.md#111-the-mathematics), made by attaching 2-handles to $`B^4`$ along the link, is a Weinstein manifold
with boundary $`Y`$. Bourgeois, Ekholm and Eliashberg (Theorem 5.6 and Corollary 5.7, as $`B^4`$ is subcritical)
state, with sketched proofs ([section 11.1](surgery.md#111-the-mathematics)), that the symplectic homology of $`X`$ is their $`LH^{\mathrm{Ho}}(\Lambda)`$ (sections 4.4 and 4.5), a small
complex for the Hochschild homology of the LCH DGA $`\mathcal{A}`$, taken over the ring
$`R = \mathbb{Q}^{\#\text{components}}`$ of idempotents:

```math
SH(X) \cong LH^{\mathrm{Ho}}(\Lambda) = HH(\mathcal{A}).
```

Since $`SH(B^4) = 0`$, there is no connecting map to leave out. So unlike [section 11.1](surgery.md#111-the-mathematics) the ranks are the answer, up to
truncation by action weight. `compute_symplectic_homology(source, degrees, max_weight, window)` computes them, and
`HochschildComplex` (in `surgery/hochschild.py`) is the complex it uses.

### The complex

The code uses the small model of $`HH`$ that comes from the resolution

```math
0 \to \mathcal{A} \otimes_R V \otimes_R \mathcal{A} \to \mathcal{A} \otimes_R \mathcal{A} \to \mathcal{A} \to 0,
```

where $`V`$ is spanned by the generators. Its basis has three kinds of elements.

- `('t', i)`: the empty loop at component $`i`$, in degree 0, written $`\tau_i`$ below. (It is the idempotent $`e_i`$, and
  has nothing to do with the base point variables $`t_j`$ of [section 5.3](contact_homology.md#53-the-variables-t_j).)
- `('c', w)`: a *checked* word, a nonempty word $`w = c_1 \cdots c_l`$ of generators that closes up into a composable
  loop, read from its first letter (so its rotations are different elements). Its degree is $`\vert w \vert`$.
- `('h', w)`: a *hatted* word, the same word with its first letter marked, in degree $`\vert w \vert + 1`$.

Write $`\mathrm{rot}(w, i)`$ for the rotation that starts at the $`i`$-th letter, with the Koszul sign (here
$`\mathrm{rot}`$ is a rotation of a word, not a rotation number):

```math
\mathrm{rot}(c_1 \cdots c_l, i) = (-1)^{\vert c_1 \cdots c_{i-1} \vert \, \vert c_i \cdots c_l \vert} \, c_i \cdots c_l \, c_1 \cdots c_{i-1}.
```

Then the differential is

```math
\begin{array}{rcl}
\partial(\tau_i) & = & 0, \\
\partial(w^{\vee}) & = & (\partial w)^{\vee}, \quad \text{with the empty word going to } \tau_{\mathrm{top}(c_1)}, \\
\partial(\widehat{c u}) & = & \mathrm{rot}(c u, 2)^{\vee} - (c u)^{\vee}
  - \displaystyle\sum_{\lambda b_1 \cdots b_m \in \partial c} \lambda \sum_{i = 1}^{m} \widehat{\mathrm{rot}(b_1 \cdots b_m u, i)}
  + (-1)^{\vert c \vert + 1} \, \widehat{c \, \partial u},
\end{array}
```

where $`w^{\vee}`$ is the checked word, a hat marks the first letter, and $`\partial w`$ and $`\partial u`$ are the DGA
differential applied by the Leibniz rule. A checked word $`c_1 \cdots c_l`$ closes up, with
$`\mathrm{bottom}(c_i) = \mathrm{top}(c_{i+1})`$ and $`\mathrm{bottom}(c_l) = \mathrm{top}(c_1)`$, so it is a loop based
at $`\mathrm{top}(c_1)`$, and the empty word goes to the idempotent of that component. A constant term of
$`\partial c`$ gives nothing in the middle sum.

- **Signs.** This is Bourgeois, Ekholm and Eliashberg's differential (4-2) to (4-5) with two misprints corrected (*The two
  misprints* below). `HochschildComplex.check_d_squared` checks the signs used, and the tests compare the complex with the
  normalized bar complex degree by degree.
- **Truncation.** The rotation term keeps the action weight and every other term lowers it. So the elements of weight
  at most $`W`$ again span a subcomplex $`F_W`$, and the persistence ranks and stability of [section 11.2](surgery.md#112-why-the-code-needs-action-weights) apply
  unchanged.

### Degrees

$`LH^{\mathrm{Ho}}_j`$ is $`SH^{2 - j}(X)`$ in the cohomological convention of Seidel and of Etgü and
Lekili.

- The unit of $`SH`$ is in $`j = 2`$.
- When $`X = T^*Q`$, Viterbo's isomorphism makes $`LH^{\mathrm{Ho}}_j`$ the homology $`H_j(\mathcal{L}Q; \mathbb{Q})`$
  of the free loop space.
- The table prints both $`j`$ (column `j`) and $`2 - j`$ (column `SH^`).

### The unknot by hand

The standard unknot has one generator $`c = \{1\}`$ of degree 1 with $`\partial c = 0`$ at
$`t = -1`$, so the basis up to weight 3 is:

```pycon
>>> from legendrian_links.surgery import HochschildComplex, compute_symplectic_homology
>>> hh = HochschildComplex(unknot_q)
>>> [hh.basis(j, 3) for j in range(4)]
[(('t', 0),), (('c', (0,)),), (('h', (0,)), ('c', (0, 0))), (('h', (0, 0)), ('c', (0, 0, 0)))]
>>> hh.boundary(('h', (0, 0)))
{('c', (0, 0)): -2}

```

The only nonzero part of $`\partial \widehat{cc}`$ is the rotation term. Since $`\vert c \vert = 1`$,
$`\mathrm{rot}(cc, 2) = -cc`$, so $`\partial \widehat{cc} = -cc - cc = -2\, cc`$, which kills $`cc`$ over $`\mathbb{Q}`$.

- In the same way each checked even power $`c^{2n}`$ is killed by $`\widehat{c^{2n}}`$.
- The odd powers $`c^{2n+1}`$, checked and hatted, are cycles that nothing kills.
- Together with $`\tau_0`$ this leaves rank 1 in every degree $`j \geq 0`$.
- This is the complex of Bourgeois, Ekholm and Eliashberg's Table 4 (section 7.1) for $`n = 2`$, where the only
  arrows go from $`\widehat{a^{2k}}`$ to $`\check{a}^{2k}`$. From it they get $`SH_j(T^*S^2) = \mathbb{Q}`$ for every
  $`j \geq 0`$.

Surgery on the unknot gives $`T^*S^2`$, and $`H_j(\mathcal{L}S^2; \mathbb{Q})`$ is indeed 1 in every degree
$`j \geq 0`$:

```pycon
>>> print(compute_symplectic_homology(ll.PlatDiagram(n_strands=2, front_crossings=[]), degrees=range(0, 6),
...                                   max_weight=8, window=4).table())
Hochschild complex, action weight <= 8 (rank from weight 8 to 12, stability checked against 4 to 8)
  j   SH^   rank  stable
------------------------
  0     2      1     yes
  1     1      1     yes
  2     0      1     yes
  3    -1      1     yes
  4    -2      1     yes
  5    -3      1      no
the rank differs from its value one window lower (weight 4 to 8) in degrees 5; those values are truncation-limited.

```

Degree 5 is not marked stable: its class is $`c^5`$, of weight 5, which is not yet in $`F_4`$, so the rank one window
lower is 0.

### Other checks


- The twice stabilized unknot gives 0 in every degree, as its certificate in [section 11.5](surgery.md#115-proofs-of-vanishing-and-growth-rates) predicts.
- The Hopf link, whose surgery is the $`A_2`$ Milnor fiber, gives ranks 2, 2, 2 in degrees $`j = 0, 1, 2`$, as Etgü
  and Lekili (arXiv:1502.07922, Corollary 42) predict: over a field of characteristic 0, $`SH^*`$ of the $`A_n`$
  Milnor fiber has rank $`n`$ in each degree $`* \leq 2`$.
- For the Hopf link, degrees $`j = 3, 4`$ give 2 and 2 too, stable from cap 20 with window 6 (2 seconds;
  timings from December 2026). Degrees 5 and 6 are 2 and stable at cap 30 (21 minutes, 2 GB). There, degrees 7 and 8 also give 2, not yet stable.
  With `basis='classes'` (below), degrees 0 to 6 take 2 minutes and 120 MB at cap 30 with window 6, and degrees 0 to 8
  are all 2 and stable at cap 32 with window 2 (48 seconds, 100 MB).

### Removed components

`compute_symplectic_homology` first looks for acyclicity certificates of small weight, in the DGA
and in the smaller one that `cancel` gives, and removes the components that have one ([section 11.5](surgery.md#115-proofs-of-vanishing-and-growth-rates)). It repeats this until no certificate is found, since removing one component
can make another's certificate lighter. The result names the removed components. For example, let one component pass
twice through a 1-handle, beside a standard unknot. Only the first has a certificate, and without it the ranks are those
of $`T^*S^2`$:

```pycon
>>> beside = ll.PlatDiagram(n_strands=4, front_crossings=[0], num_strands_per_handle=[2])
>>> ranks = compute_symplectic_homology(beside, degrees=range(0, 5), max_weight=8, window=2)
>>> ranks.h, [certificate.component for certificate in ranks.removed]
({0: 1, 1: 1, 2: 1, 3: 1, 4: 1}, [0])
>>> ranks.warnings[0]
'removed component 0: the empty loop there is a boundary, so SH does not change. The ranks are computed from the other components.'
>>> whole = compute_symplectic_homology(beside, degrees=range(0, 2), max_weight=8, window=2, certificate_weight=0)
>>> whole.h, whole.h_stable
({0: 2, 1: 2}, {0: True, 1: True})

```

The ranks of the components that are left are still truncated, so stable is still evidence there and not proof. In the
Laurent model (section 11.7), nothing is removed when `loop_class` or `conjugacy_class` is given, unless every component
is, because the classes are those of the whole link. A warning then names the components that have a certificate.

### Proven zeros

When every component is removed, $`\mathcal{A}`$ is acyclic and $`HH(\mathcal{A}) = 0`$. Then
`compute_symplectic_homology` reports 0 as proven without computing ranks. This holds for every window: with `window=0` it returns 0, and not
$`\dim H_j(F_W)`$ for the weight cap $`W`$. One component that passes twice through a 1-handle shows why this helps.
With the certificates switched off, its ranks at cap 8 and window 2 look stable at 1:

```pycon
>>> twice = ll.PlatDiagram(n_strands=2, front_crossings=[0], num_strands_per_handle=[2])
>>> ranks = compute_symplectic_homology(twice, degrees=range(0, 2), max_weight=8, window=2, certificate_weight=0)
>>> ranks.h, ranks.h_stable
({0: 1, 1: 1}, {0: True, 1: True})
>>> print(compute_symplectic_homology(twice, degrees=range(0, 2), max_weight=8, window=2).table())
Symplectic homology of an acyclic DGA
  j   SH^   rank  stable
------------------------
  0     2      0  proven
  1     1      0  proven
every rank is 0, proven and not truncated: the DGA is acyclic, since each empty loop e_i is a boundary.

```

By hand: $`\partial \{1\} = c^0`$, $`\partial c^1_{00} = 1 + c^0 c^1_{10}`$ and $`\partial c^1_{10} = 0`$, so
$`\partial(c^1_{00} - \{1\} c^1_{10}) = 1`$.

### The two misprints

The differential above is Bourgeois, Ekholm and Eliashberg's (4-2) to (4-5) (arXiv v4, section 4.4, page 35) with two
misprints corrected. Their (4-5) reads
$`d_{M}(\widehat{c_1} c_2 \cdots c_l) = \check{c}_1 c_2 \cdots c_l - c_1 \cdots \check{c}_l`$, with the second check
on the last letter. It belongs on the second letter: the Hochschild boundary of a marked $`c`$ followed by $`u`$ is
$`cu`$ minus $`uc`$ up to sign, and $`uc`$ starts at the second letter of $`cu`$. Their (4-4),
$`\widehat{d}(\widehat{c} w') = S(dc)\, w' + (-1)^{\vert c \vert + 1} \widehat{c}\, (dw')`$, needs the opposite sign
on the $`S`$ term. As printed they give $`\partial^2 \neq 0`$ for every choice of the signs of the three blocks of
(4-2), for either word order, and for either sign of the rotation of a hatted word (on the trefoil, for example, at
$`\widehat{a_1} a_4`$). This is not a difference of conventions. Their own Appendix D agrees with the correction: its
(D-6), the dual of $`d_M`$, puts the last letter first, which is the transpose of the corrected $`d_M`$. With both
corrections, and with a hatted letter counted in degree $`\vert c \vert + 1`$ when a word is rotated (the paper does
not say), the result is this differential up to the sign of $`d_M`$ (checked on every element of the trefoil's complex
up to weight 7).

### Symplectic homology with 1-handles

For a link in $`\#^k (S^1 \times S^2)`$, attaching the 2-handles to $`\natural^k (S^1 \times B^3)`$ gives $`X`$. Since
the subcritical part has $`SH = 0`$, still $`SH(X) = HH(\mathcal{A})`$, with $`\mathcal{A}`$ the full DGA of Ekholm and
Ng, including the internal generators $`c^p_{ij;l}`$ of [section 8](contact_homology.md#8-links-in-connected-sums-of-s1-x-s2-1-handles). Every component must have Gompf's rotation number
0 (`rotation_number_with_handles`), so that the grading is in $`\mathbb{Z}`$.

That DGA is infinite, so `QuiverDGA.from_plat_diagram(pd, handle_levels=P)` keeps the levels $`p \leq P`$. The
`handle_model` argument chooses how: `'truncation'` and `'etgu-lekili'` below, or `'laurent'`, which replaces
2-strand handles by invertible letters (section 11.7).

- `'truncation'` (the default). The weight of $`c^p`$ is at least $`2p - 1`$.
  - Every weight is at least 1.
  - For $`p \geq 2`$, Ekholm and Ng's formula for $`\partial c^p_{ij}`$ has the term $`c^1_{ii} c^{p-1}_{ij}`$ (with
    coefficient 1, and no other term gives the same word), so
    $`w(c^p_{ij}) \geq 1 + w(c^1_{ii}) + w(c^{p-1}_{ij}) \geq 2 + w(c^{p-1}_{ij})`$.

  So the code takes $`P = \lceil (W + \text{window} + 1) / 2 \rceil`$, where $`W`$ is `max_weight`. Every generator
  left out is then heavier than any word the computation uses, so each $`F_W`$ it uses is exactly that of the
  infinite DGA.
- `'etgu-lekili'`. Keep only $`p \leq 1`$. Etgü and Lekili (Theorem 12) show that the subalgebra generated by the
  $`c^0`$ and $`c^1`$ is quasi-isomorphic to the whole internal algebra of a handle, so $`HH`$ is the same, with
  different weights. This is useful as a cross-check over long windows.

A single strand through one handle and closed up is a 1-handle cancelled by a 2-handle, so $`X = B^4`$ and $`SH = 0`$:

```pycon
>>> through_handle = ll.PlatDiagram(n_strands=1, front_crossings=[], num_one_handle=1, num_strands_per_handle=[1])
>>> through_handle.rotation_number_with_handles(0)
0
>>> sh = compute_symplectic_homology(through_handle, degrees=range(0, 5), max_weight=6, window=4)
>>> sh.handle_levels, [sh.h[j] for j in range(5)], all(sh.h_stable.values())
(6, [0, 0, 0, 0, 0], True)

```

Adding a standard unknot beside it gives $`T^*S^2`$ again, in both models (`'truncation'` and `'etgu-lekili'`).

From the command line, the surgery script (`legendrian-surgery`, [section 12.1](architecture.md#121-the-modules)) computes symplectic homology with
`--sh`, and takes the strands through each 1-handle with `--strands-per-handle`.

### A smaller complex: one cell for each rotation class

The number of words grows exponentially with the weight cap, so a smaller complex reaches higher caps. For the Hopf link at
cap 28 this one has 17 times fewer elements and takes 7.5 seconds instead of 58 (*Times* below).

`HochschildComplex` has a checked and a hatted element for every rotation of a closed word. Over $`\mathbb{Q}`$ one of
each for every rotation *class* is enough. This is `RotationComplex` (`surgery/rotation_complex.py`), and
`compute_symplectic_homology(..., basis='classes')` uses it. The default is `basis='words'`, the complex above.

**Notation.** For a closed word $`v = AB`$ with $`A`$ of length $`g`$, write
$`T^g v = (-1)^{\vert A \vert \vert B \vert} B A`$, which is $`\mathrm{rot}(v, g + 1)`$. Positions count from 0.

- $`n(v)`$ is the period: the least $`n \geq 1`$ such that the rotation of $`v`$ by $`n`$ letters is $`v`$. And
  $`m(v)`$ is the length of $`v`$ divided by $`n(v)`$.
- $`v`$ is good when $`T^{n(v)} v = v`$ and bad when it is $`-v`$, as in [section 11.3](surgery.md#113-the-steps-in-code).
- $`\mathrm{rep}(v)`$ is the least rotation, and $`r(v)`$ is the number in $`1, \ldots, n(v)`$ with
  $`T^{r(v)} v = s(v) \, \mathrm{rep}(v)`$, $`s(v) = \pm 1`$. So $`r(v) = n(v)`$ when $`v = \mathrm{rep}(v)`$.

`rotation_data` in `surgery/cyclic_words.py` computes these.

**The cells** are the empty loops $`\tau_i`$ and, for every good word $`w = \mathrm{rep}(w)`$, a plain cell
$`[w]^{\vee}`$ of degree $`\vert w \vert`$ and a marked cell $`\widehat{[w]}`$ of degree $`\vert w \vert + 1`$. The
weights are 0 and the weight of $`w`$.

**The differential.** $`\partial \tau_i = 0`$ and:

- **(a)** With $`c(w, w')`$ the coefficient of $`w'`$ in the cyclic differential of $`w`$ ([section 11.1](surgery.md#111-the-mathematics)),

  ```math
  \partial \widehat{[w]} = - \sum_{w'} \frac{m(w')}{m(w)} \, c(w, w') \, \widehat{[w']}.
  ```

  The divisions are exact.
- **(b)** $`\partial [w]^{\vee}`$ is the cyclic differential of $`w`$ in plain cells, plus the constants of
  $`\partial w`$ times $`\tau_{\mathrm{top}(c_1)}`$, plus a marked part. For the marked part, take each term $`c \, v`$
  of $`\partial w`$ with $`v`$ a nonempty word, bad words included. Set $`x = 2`$ and
  $`I = \{r(v), \ldots, n(v) - 1\}`$ if $`v`$ is good, and $`x = -1`$ and $`I = \{0, \ldots, n(v) - 1\}`$ if it is bad.
  Then, for every way to write $`v = A e B`$ with a letter $`e`$ and every term $`\lambda b`$ of $`\partial e`$, let
  $`y = A b B`$. If $`y`$ is not empty and good, add

  ```math
  c \, x \, (-1)^{\vert A \vert} \, \lambda \, s(y) \, N \; \widehat{[\mathrm{rep}(y)]},
  ```

  where $`N`$ is the number of positions $`g'`$ of $`y`$ with $`g' + 1 \equiv r(y)`$ mod $`n(y)`$ whose letter comes
  from a position of $`v`$ in $`I`$. The letters of $`b`$ come from the position of $`e`$, and the others from their own.

**The unknot by hand.** The word $`c^m`$ is bad for even $`m`$, since the first letter passes $`m - 1`$ odd letters. So
the cells are $`\tau_0`$ and $`[c^m]^{\vee}`$, $`\widehat{[c^m]}`$ for odd $`m`$, one in each degree $`j \geq 0`$. The
differential is 0, and rank 1 in each degree can be read off:

```pycon
>>> from legendrian_links.surgery import RotationComplex
>>> classes = RotationComplex(unknot_q)
>>> [classes.basis(j, 3) for j in range(6)]
[(('t', 0),), (('c', (0,)),), (('h', (0,)),), (('c', (0, 0, 0)),), (('h', (0, 0, 0)),), ()]

```

**The Hopf link by hand.** Take $`x, y, p, q`$ of degrees $`-1, 1, 1, 1`$ with $`\partial p = -xy`$ and
$`\partial q = -yx`$ (the DGA of the plat with crossings `[1, 1]`). The marked part of $`\partial [x y p p]^{\vee}`$ is
$`-2 \widehat{[x y x y x y]}`$:

- $`\partial(x y p p) = -x y x y p + x y p x y`$. The first word is its own $`\mathrm{rep}`$, so $`I`$ is empty.
- The second word $`v = x y p x y`$ is good with $`r = 3`$, $`n = 5`$ and sign $`+`$, so its plain cell cancels that of
  the first word, and $`x = 2`$, $`I = \{3, 4\}`$.
- Only $`p`$, at position 2, has $`\partial \neq 0`$. It gives $`y = x y x y x y`$ with $`\lambda = -1`$,
  $`\vert A \vert = 0`$, $`r(y) = n(y) = 2`$ and $`s(y) = 1`$.
- The positions $`g' = 1, 3, 5`$ of $`y`$ come from positions 1, 2 and 4 of $`v`$. Only 4 is in $`I`$, so $`N = 1`$, and
  the coefficient is $`1 \cdot 2 \cdot 1 \cdot (-1) \cdot 1 \cdot 1 = -2`$.

```pycon
>>> from legendrian_links.surgery import QuiverDGA
>>> hopf_q = QuiverDGA.from_terms([('x', -1, 0, 1), ('y', 1, 1, 0), ('p', 1, 0, 0), ('q', 1, 1, 1)],
...                               {'p': [(-1, ('x', 'y'))], 'q': [(-1, ('y', 'x'))]})
>>> hopf_classes = RotationComplex(hopf_q)
>>> hopf_classes.boundary(('c', (0, 1, 2, 2)))
{('h', (0, 1, 0, 1, 0, 1)): -2}
>>> hopf_classes.boundary(('h', (2, 2, 2)))
{('h', (0, 1, 2, 2)): 1}

```

The last line is formula (a): $`\partial(p p p)`$ has cyclic class $`-3 [x y p p]`$, and
$`-\tfrac{1}{3} \cdot (-3) = 1`$.

**Why the ranks are the same.** The proof of formulas (a) and (b) below has not been verified by a person. The tests
compare both formulas with the definition p D1 i - p D1 h D1 i on many examples.

1. *A contraction.* Write the differential of `HochschildComplex` as $`D_0 + D_1`$, where
   $`D_0(\widehat{v}) = (T v)^{\vee} - v^{\vee}`$ and $`D_0 = 0`$ on the checked words and the $`\tau_i`$. So $`D_1`$
   sends hatted words to hatted words. Let $`N(v) = \sum_{0 \leq g < n(v)} \widehat{T^g v}`$. Define $`i`$ from the
   small complex, $`p`$ to it, and $`h`$ by

   ```math
   \begin{array}{ll}
   i([w]^{\vee}) = w^{\vee}, & i(\widehat{[w]}) = \tfrac{1}{2} N(w), \\
   p(v^{\vee}) = s(v) \, [\mathrm{rep}(v)]^{\vee}, &
     p(\widehat{v}) = 2 s(v) \, \widehat{[\mathrm{rep}(v)]} \text{ if } r(v) = 1, \text{ otherwise } 0, \\
   h(v^{\vee}) = \displaystyle\sum_{r(v) \leq g < n(v)} \widehat{T^g v}, & h(\widehat{v}) = 0
   \end{array}
   ```

   for good $`v`$. For bad $`v`$ let $`p = 0`$ and $`h(v^{\vee}) = -\tfrac{1}{2} N(v)`$, and on the $`\tau_i`$ let
   $`i = p = 1`$ and $`h = 0`$. Then $`p i = 1`$, $`D_0 h + h D_0 = 1 - i p`$, and $`D_0 i`$, $`p D_0`$, $`h i`$,
   $`p h`$ and $`h h`$ are 0. The second one, case by case:
   - On a checked word the sum $`D_0 h`$ telescopes: to $`T^{n} v - T^{r} v = v - s(v) \, \mathrm{rep}(v)`$ for good
     $`v`$, and to $`-\tfrac{1}{2}(T^{n} v - v) = v`$ for bad $`v`$.
   - On a hatted good word with $`r(v) \geq 2`$, $`r(T v) = r(v) - 1`$, so
     $`h((T v)^{\vee}) - h(v^{\vee}) = \widehat{T^{n} v} = \widehat{v}`$.
   - If $`r(v) = 1`$, then $`r(T v) = n(v)`$, so $`h((T v)^{\vee}) = 0`$ and $`h(v^{\vee}) = N(v) - \widehat{v}`$. The
     difference is $`\widehat{v} - N(v)`$, and $`N(v) = s(v) N(\mathrm{rep}(v)) = i p (\widehat{v})`$.
   - On a hatted bad word, $`-\tfrac{1}{2}(N(T v) - N(v)) = -\tfrac{1}{2}(\widehat{T^{n} v} - \widehat{v}) = \widehat{v}`$.
2. *Perturbation.* Now add $`D_1`$. Since $`h`$ ends in hatted words, $`D_1`$ keeps them and $`h`$ is 0 there,
   $`h D_1 h = 0`$. So the series of the homological perturbation lemma (Crainic, 2.4 with Remarks 2.3, and 3.2; his
   $`h`$ is $`-h`$ here) stops after one step. It says that the small complex with the differential

   ```math
   \partial = p D_1 i - p D_1 h D_1 i
   ```

   is homotopy equivalent to `HochschildComplex`, by the maps $`i - h D_1 i`$ and $`p - p D_1 h`$.
3. *The filtration.* All rotations of a word have the same weight, so $`i`$, $`p`$ and $`h`$ keep the weight, and
   $`D_1`$ lowers it. So the maps of step 2 and their homotopy send every $`F_W`$ to $`F_W`$, and the maps commute with
   the inclusions $`F_W \to F_{W'}`$. Hence every homology and persistence rank agrees. (Huebschmann's Lemma 2.3 is the
   perturbation lemma for filtered complexes; his $`h`$ is $`-h`$ here too.)
4. *The formulas.* Sorted by the letter that $`\partial`$ acts on, $`D_1`$ is

   ```math
   (*) \qquad D_1(\widehat{T^g v}) = - \sum_{v = A e B} \; \sum_{\lambda b \in \partial e} (-1)^{\vert A \vert} \, \lambda
     \sum_{g'} \widehat{T^{g'} y}, \qquad y = A b B, \quad 0 \leq g < \mathrm{length}(v),
   ```

   where $`g'`$ runs over the positions of $`y`$ whose letter comes from position $`g`$ of $`v`$, and an empty $`y`$
   gives nothing. To see this, compare with the differential at the start of this section, on
   $`T^g v = s \, (c u)`$ with $`c`$ the letter at position $`g`$:
   - If $`e = c`$ is the marked letter, then $`u = B A`$ and $`s = (-1)^{\vert A \vert (\vert e \vert + \vert B \vert)}`$.
     The differential has the terms $`-s \lambda \widehat{\mathrm{rot}(b u, i)}`$. In $`(*)`$, moving $`A`$ behind
     $`b B`$ gives the sign $`(-1)^{\vert A \vert (\vert e \vert - 1 + \vert B \vert)} = s (-1)^{\vert A \vert}`$, so
     the terms are the same.
   - If $`e`$ comes after $`c`$, $`v = A_1 c B_1 e B_2`$, the differential has the sign
     $`s (-1)^{\vert c \vert + 1 + \vert B_1 \vert}`$. In $`(*)`$ it is
     $`-(-1)^{\vert A_1 \vert + \vert c \vert + \vert B_1 \vert}`$ times $`s (-1)^{\vert A_1 \vert}`$, the same.
   - If $`e`$ comes before $`c`$, $`v = A_1 e A_2 c B_1`$, the differential has the sign
     $`s (-1)^{\vert c \vert + 1 + \vert B_1 \vert + \vert A_1 \vert}`$. In $`(*)`$ it is $`-(-1)^{\vert A_1 \vert}`$
     times $`s (-1)^{\vert c \vert + \vert B_1 \vert}`$, the same.

   *Formula (b).* On $`[w]^{\vee}`$ the term $`p D_1 i`$ is $`p((\partial w)^{\vee})`$: the cyclic differential and the
   constants. The other term is $`-p D_1 h((\partial w)^{\vee})`$. Put in $`h`$ and $`(*)`$. By the definition of
   $`p`$, $`p(\widehat{T^{g'} y})`$ is $`2 s(y) \widehat{[\mathrm{rep}(y)]}`$ if $`y`$ is good and
   $`g' + 1 \equiv r(y)`$ mod $`n(y)`$, and 0 otherwise. The two minus signs and the factor 2 give $`x = 2`$ for good
   $`v`$, and the $`-\tfrac{1}{2}`$ in $`h`$ makes it $`x = -1`$ for bad $`v`$.

   *Formula (a).* Let $`M(v)`$ be the sum of $`\widehat{T^g v}`$ over all $`0 \leq g < \mathrm{length}(v)`$. It is
   $`m(v) N(v)`$ for good $`v`$ and 0 for bad $`v`$. Summing $`(*)`$ over $`g`$ gives $`D_1 M(v) = -M(\partial v)`$,
   where $`M`$ is extended linearly and is 0 on constants. Since $`h`$ is 0 on hatted words,
   $`\partial \widehat{[w]} = \tfrac{1}{2} p D_1 N(w)`$. So
   $`m(w) \, \partial \widehat{[w]} = \tfrac{1}{2} p D_1 M(w) = -\tfrac{1}{2} p M(\partial w)`$, and
   $`\tfrac{1}{2} p M(v) = m(v) s(v) \widehat{[\mathrm{rep}(v)]}`$ for good $`v`$. This is (a) times $`m(w)`$. The
   division is exact because $`D_1 N(w)`$ has integer coefficients and $`p`$ has even ones on hatted words.

**Coefficients.** The small complex is defined over $`\mathbb{Z}`$, but the equivalence uses $`\tfrac{1}{2}`$. So it
gives the ranks over $`\mathbb{Q}`$ and modulo every odd prime, and not modulo 2. In the Laurent model of section 11.7 a
rotation can shorten a word, so `handle_model='laurent'` refuses `basis='classes'`.

**What the option changes.** `h`, `h_stable` and `h_ranks` are the same. `word_counts` counts the cells, and
`conventions['complex']` names the complex. The matrices are smaller, so more of them are below `certify_below` and
`certified` can be true in more degrees, with fewer degrees in the warning about it.

**Times** (December 2026, with `simplify=True` and the default `certify_below`; the cells are those of weight at most
`max_weight` + `window` in degrees -1 to one above the highest degree computed):

| Link, `max_weight`, `window`, degrees | `basis` | Cells | Time | Memory |
|---|---|---|---|---|
| Hopf link, 28, 2, 0 to 6 | `'words'` | 336,358 | 58 s | 270 MB |
| | `'classes'` | 19,622 | 7.5 s | 80 MB |
| Trefoil, 10, 2, 0 to 3 | `'words'` | 1,941,341 | 36 s | 1.1 GB |
| | `'classes'` | 181,491 | 7 s | 130 MB |
| Hopf link, 32, 2, 0 to 8 | `'classes'` | 86,822 | 48 s | 100 MB |

In the last row all nine ranks are 2 and stable.

## 11.7 The Laurent handle model

*This section and the next are for readers who compute symplectic homology of links with 1-handles. Nothing else on
these pages depends on them.*

**Why.** The handle tower of section 11.6 is exact but slow: classes that need the higher levels $`c^p`$ only appear
at large weights. (On the $`T^*T^2`$ plat, no contractible-loop class in $`SH^0`$ shows up below weight 13.)
`handle_model='laurent'` (`surgery/laurent.py`) replaces each 2-strand handle by one invertible letter.

**The running example.** The $`T^*T^2`$ plat, drawn from Etgü and Lekili's Figure 9, is `t_star_t2()` in
`tests/test_surgery_laurent.py`. It has 8 strands, two 1-handles with 2 strands each (`num_strands_per_handle=[2, 2]`),
31 front crossings and Gompf rotation number 0. Attaching a 2-handle along it gives $`T^*T^2`$.

**The mathematics.** Etgü and Lekili (arXiv:1703.04515, Lemma 10) show that the internal DGA of an $`n`$-strand handle
is quasi-isomorphic to an $`A_\infty`$ category $`K_n`$. For $`n = 2`$ this is formal: two arrows $`x_1, x_2`$ with
$`x_2 x_1 = e_1`$ and $`x_1 x_2 = e_2`$, for any Maslov potentials. So, as in their section 3.2, $`c^0_{12}`$ and
$`c^1_{21}`$ (in their numbering from 1; the code's `C0_0_1_h` and `C1_1_0_h`) can be replaced by a letter $`u_h`$
and its inverse, and the other internal generators dropped. The DGA map is

```math
c^0_{12} \mapsto u_h, \qquad c^1_{21} \mapsto (-1)^{\vert u_h \vert} u_h^{-1}, \qquad c^p_{ij} \mapsto 0 \text{ otherwise},
```

where $`u_h`$ keeps the degree of $`c^0_{12}`$ (in any degree, not only 0). The tests check that it commutes with
$`\partial`$.

The result is the free product $`B = k[F] * T(V)`$ of the group algebra of the free group on the letters and the free
algebra on the chords, with $`\partial u_h = 0`$. A letter is a loop when its two strands belong to one component,
and an arrow between two components otherwise.

**The Hochschild complex.** `LaurentHochschildComplex` has the same three kinds of basis elements as `HochschildComplex`
(section 11.6), with words kept reduced (no $`u u^{-1}`$). A free group algebra also has a two-term bimodule
resolution, so the only change is that a marked handle letter stands for $`du_h`$, and marking an inverse letter
expands as $`\mathrm{mark}(u^{-1}) = -u^{-1}\, du\, u^{-1}`$.

**Weights.** Handle letters weigh 1, and `LaurentDGA.least_weights` gives each chord the least weight with
$`w(c) \geq 1 + w(\text{word})`$ for every word of $`\partial c`$, plus $`2 w(u)`$ for each inverse letter $`u^{-1}`$ in the
word. The extra $`2 w(u)`$ is needed because marking $`u^{-1}`$ adds two letters; without it the weight truncations
$`F_W`$ are not subcomplexes. Any weights that make $`\partial`$ decrease give the same colimit: every element has
finite weight, so the $`F_W`$ exhaust the complex, and homology commutes with this union. So $`HH`$ does not depend on
the weights, although the ranks at a finite cap do.

**Cancelling against units.** `cancel_units` extends the cancellation of [section 11.4](surgery.md#114-cancelling-generators). Suppose a chord $`a`$ has

```math
\partial a = \lambda\, p\, b\, q + v,
```

where $`\lambda = \pm 1`$, $`b`$ is a chord and $`p, q`$ are words in the handle letters (not the filtration
variables of [section 10](planar_diagram_algebra.md#10-filtrations-and-spectral-sequences)). Then $`a`$ is cancelled with $`b`$ after the invertible change of variables
$`b' = \lambda p b q + v`$. On the $`T^*T^2`$ plat this takes 35 chords down to one chord whose differential is the
commutator of the two letters. It gives ranks 1, 2, 1 in every loop class at weight 10 to 14, as
$`H_*(\mathcal{L}T^2)`$ predicts.

**Handles with 3 or more strands.** $`K_n`$ is not formal for $`n \geq 3`$ (Etgü and Lekili, after their Definition
9). Bäcke (arXiv:2303.12178) computes its minimal model. He works with the Chekanov–Eliashberg algebra of $`n`$
one-point stops on the boundary of a disk, which he calls the internal algebra of Ekholm and Ng (his section 1) and
identifies with the algebra of Etgü and Lekili's Theorem 12 (his Remark 5.25). His Theorem 1.2, written out for this
case in his Proposition 5.17 and its proof, gives the model: one arrow $`\alpha_i`$ from each point to the next around
the circle, all products of two arrows zero, and one higher product
$`\mu_n(\alpha_{i+n-1} \otimes \cdots \otimes \alpha_i) = e_i`$. For $`n = 2`$ the same rule is $`\mu_2`$ and gives the
two inverse arrows above. He notes that this case also follows from Etgü and Lekili's Corollary 11 (his section 1.1),
but he does not use the name $`K_n`$. For those handles the model keeps Etgü and Lekili's
finite generators $`c^0, c^1`$ as ordinary generators (their Theorem 12). So one diagram can mix letters with 3+
strand handles, and the cancellation and weights act on both.

**Handles with 1 strand** are refused; use `'truncation'` or `'etgu-lekili'` for them.

**Loop classes.** $`HH`$ splits by free homotopy class of loops in $`X`$, and the differential preserves the class.
`loop_classes` gives the class in $`\mathbb{Z}^{\text{handles}}`$ of every letter (its $`H_1`$ class, counting handle
crossings), and `compute_symplectic_homology(..., handle_model='laurent', loop_class=(m, n))` keeps one class.

## 11.8 Splitting by conjugacy class

For $`T^*\Sigma_g`$ with $`g \geq 2`$, each $`H_1`$ class contains infinitely many free homotopy classes of loops, so the
ranks in one $`H_1`$ class never settle. `conjugacy_class` refines `loop_class` to one conjugacy class of
$`\pi_1(X)`$.

**Labels.** $`\pi_1`$ of the 1-handlebody is free on one generator per handle, the handle letter $`u_h`$ of section 11.7
(written `u0`, `u1`, ... in the code and below). `loop_words` walks each component, recording the word of handles
crossed so far; write $`\varphi(s)`$ for that word at the strand $`s`$. It labels a chord or handle generator by
$`\varphi(\text{upper strand})\, \varphi(\text{lower strand})^{-1}`$. A closed word of generators then traces a loop whose
class is the product of its labels, up to conjugacy, and the word of each whole component is a relator killed by its
2-handle, so labels live in $`\pi_1(X) = F / \langle\langle R_1, \ldots, R_m \rangle\rangle`$.

**Deciding conjugacy.** `surgery/groups.py` handles three kinds of presentation and refuses the rest:

- `FreeGroup` (no relators): conjugacy classes are cyclic words, keyed by the least rotation of the cyclic reduction.
- `FreeAbelianGroup` (the relators are all the commutators $`[g_i, g_j]`$): the key is the exponent-sum vector. This is
  $`T^*T^2`$.
- `SmallCancellationGroup` (the symmetrized relators satisfy $`C'(1/6)`$, as surface groups of genus $`\geq 2`$ do):
  Dehn's algorithm solves the word problem: a nontrivial word equal to 1 contains more than half of a relator
  (Lyndon–Schupp, Theorem V.4.4). For conjugacy, take two words with no more than half a relator, even cyclically. If
  they are conjugate, a reduced annular diagram joins them (Theorem V.5.4). An edge between two regions of it is
  labeled by a *piece*, a common subword of two relators, or of one relator in two places. There are three cases:
  - *The boundaries touch.* Then cyclic permutations of the words are equal in the group, and no conjugator is needed.
  - *Some region has an edge on both boundaries.* Then every region does (Theorem V.5.5), so the diagram is one layer
    thick, and an edge between two neighbors conjugates cyclic permutations of the words by a piece.
  - *No region has an edge on both.* Then every region has exactly four edges inside, and every inner vertex has degree
    3 (Theorem V.5.3, as quoted by Logan, Theorem 6.4). So the diagram is two layers thick, with one ring of regions
    along each boundary. The curve between the rings is a third word. It is conjugate to the first word across one ring
    and, by a piece, to the second word across the other.

  `is_conjugate` first tries the empty word and every piece as the conjugator. Then it builds every ring of regions that
  fits along one of the words and tries the pieces again from the curve on its other side. Two layers need three
  relators that meet around a vertex, and a relator with at least half its length in four pieces, so most groups skip
  that step. In the usual presentation of a surface group an inner vertex has degree at least $`4g`$, so
  $`T^*\Sigma_g`$ never needs it. The tests compare the answers with a brute-force search over short conjugators and
  with random diagrams of two layers.

  *Example.* With generators $`a, b, c, d`$ and the relators $`c^{-1} d c b^{-1} c b d^{-1} c^{-1}`$ and
  $`a^{-1} d a b^{-1} d^{-1} d^{-1} b d`$, the words $`c^{-1} d c b^{-1}`$ and $`a^{-1} d a b^{-1}`$ are conjugate by
  $`c d d`$, and by no piece. The curve between the rings is $`d b^{-1}`$.

**Pruning.** A homomorphism onto a group of permutations (`FiniteQuotient`, found by a random search) prunes the word
search: a partial word whose image cannot reach the target conjugacy class within the remaining weight is dropped.
Any quotient gives the same answer; a larger nonabelian one prunes more.

- Each kind of basis word has its own search: the checked words, and for each marked letter the hatted words that
  start with it.
- So the degree, loop-class and quotient tests all see the whole word, marker included, with that word's own weight
  budget.
- The exact conjugacy test runs on each closed word as it is found.

The search still visits every reduced word that passes these tests. On $`T^*\Sigma_2`$ the degree-2 basis of the
contractible class grows by a factor of about 7 for every 2 units of weight (74 elements at cap 13, 522 at 15, 3,698
at 17), and the search time with it, so time, not memory, limits the cap there.

**Results.** `surface_plat(g)` in `tests/test_surgery_laurent.py` builds $`T^*\Sigma_g`$ as $`g`$ stacked copies of
the $`T^*T^2`$ knot joined by Legendrian connected sum, through $`2g`$ handles, as in Etgü and Lekili §4.1. After
`cancel_units` it has one chord, whose differential is a genus-$`g`$ surface relator (their Lemma 18). For $`g = 2`$:

| Class | Degree 0 | Degree 1 | Degree 2 |
|---|---|---|---|
| contractible | 1 | $`2g = 4`$ | not reached by the search (see below) |
| class of `u0` | 1 | 1 | |
| class of `u0 u1` | 1 | 1 | |

All of these are stable by cap 6. This matches $`H_*(\mathcal{L}\Sigma_2)`$ in those degrees: the contractible
component is homotopy equivalent to $`\Sigma_2`$ and every other component to a circle.

The degree-2 class of the contractible loops lies above the caps that the full search reaches: that degree has no
cycle at all up to weight 17 (3,698 basis elements). It is found directly instead, as the next paragraphs explain: an
explicit cycle of weight 22, so the class is born at weight 18 to 22.

**The one-relator prediction.** For these DGAs the answer is also known from group theory, and `surgery/one_relator.py`
computes it.

- *Shape.* `one_relator_shape` recognizes a cancelled DGA $`B = k[F] * k\langle x \rangle`$ with one component,
  handle letters in degree 0, $`\vert x \vert = 1`$ and $`\partial x = \lambda (A - B)`$ for words $`A, B`$ in the
  handle letters. (Note that $`B`$ names both the algebra and one of these words; [section 13](reference.md#13-conventions-in-one-place) lists such
  collisions.) It takes $`R = AB^{-1}`$, cyclically reduced.
- *Theorem.* When $`R`$ is not a proper power, Lyndon's identity theorem makes the presentation complex of
  $`G = F/\langle\langle R \rangle\rangle`$ aspherical, so $`B \to k[G]`$ ($`x \mapsto 0`$) is a quasi-isomorphism
  and

```math
HH_j(B)_\gamma = HH_j(k[G])_\gamma = H_j(C_G(\gamma); k),
```

the group homology of the centralizer of $`\gamma`$. What this gives:

| Class | Ranks in degrees 0, 1, 2 |
|---|---|
| contractible, any one-relator $`R`$ | $`1, n - e, 1 - e`$ (the homology of the presentation complex), with $`n`$ handles and $`e = 1`$ when some exponent sum of $`R`$ is nonzero |
| any class, $`G`$ free abelian ($`T^*T^2`$) | $`1, 2, 1`$ (every centralizer is $`\mathbb{Z}^2`$) |
| nontrivial class, $`R`$ is $`C'(1/6)`$ ($`T^*\Sigma_g`$, $`g \geq 2`$) | $`1, 1`$ (the group is torsion-free and hyperbolic, so the centralizer is infinite cyclic) |

**In the code.** `compute_symplectic_homology` with `handle_model='laurent'` puts this prediction in the result's
`predicted` field and a `predicted` column of `table()`, for a conjugacy class (or a loop class when $`G`$ is
abelian), and warns where the computed rank differs.

- The complex sorts words by their labels in $`\pi_1(X)`$. So the prediction is made only when
  $`u_h \mapsto \mathrm{label}(u_h)`$ is an automorphism of the free group (checked by Stallings folding) that sends
  $`R`$ to a conjugate of $`\pi_1(X)`$'s relator.
- The ranks are over $`\mathbb{Q}`$.
- For $`T^*\Sigma_2`$ the prediction is $`1, 4, 1`$ for the contractible class, so the degree-2 class exists.

The prediction comes from theorems, not from the Hochschild complex, so it checks the computation rather than
replacing it.

**The degree-2 class as an explicit cycle.** For the one-relator shape, `marked_chord_sum` (the sum of the
coefficients of the elements marked at $`x`$) vanishes on every boundary, in every class and at every weight.

- Why: an element marked at $`x`$ only appears in $`\partial(\widehat{x u})`$, through $`\partial u`$, which replaces
  one $`x`$ of $`u`$ by $`A - B`$ and so gives such elements in pairs with opposite coefficients.
- So a cycle on which `marked_chord_sum` is nonzero is not a boundary in any $`F_W`$.

`contractible_class_cycle` looks for such a cycle among the elements built from the cyclic word $`x B^{-1} x A^{-1}`$
and its variants with one $`x`$ replaced by $`A`$ or $`B`$ (rotations, checked or marked at their first letter),
solving $`\partial z = 0`$ exactly on their span.

- On $`T^*T^2`$ it gives a 4-term cycle of weight 10, where the full computation also finds the class.
- On $`T^*\Sigma_2`$ it gives an 8-term cycle of weight 22,

```math
z = -\widehat{x\, B^{-1}} + (x B^{-1} x A^{-1} \text{ and two rotations of it})^{\vee} + \text{four elements marked at handle letters},
```

which confirms the predicted class in the complex itself, in a second, far smaller computation.
