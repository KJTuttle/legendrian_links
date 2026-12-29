# Contact homology after surgery

[Documentation](../README.md) · [How the code works](../code_explanation.md) · Previous: [The planar diagram algebra and spectral sequences](planar_diagram_algebra.md) · Next: [Symplectic homology](symplectic_homology.md)

This page builds on [Legendrian contact homology](contact_homology.md). Papers that the text names without a link are in the [references](reference.md#15-references).

- [11. Contact homology after Legendrian surgery](#11-contact-homology-after-legendrian-surgery)
    - [11.1 The mathematics](#111-the-mathematics)
    - [11.2 Why the code needs action weights](#112-why-the-code-needs-action-weights)
    - [11.3 The steps in code](#113-the-steps-in-code)
    - [11.4 Cancelling generators](#114-cancelling-generators)
    - [11.5 Proofs of vanishing and growth rates](#115-proofs-of-vanishing-and-growth-rates)

The examples on this page share one Python session. It starts with these lines, which also switch off the log
messages:

```pycon
>>> import logging
>>> logging.disable(logging.CRITICAL)
>>> import legendrian_links as ll
>>> trefoil = ll.PlatDiagram(n_strands=4, front_crossings=[1, 1, 1])

```

## 11. Contact homology after Legendrian surgery

This section covers the subpackage `legendrian_links.surgery`. It is largely independent of sections [9](planar_diagram_algebra.md#9-the-planar-diagram-algebra-rsft-in-the-code) and [10](planar_diagram_algebra.md#10-filtrations-and-spectral-sequences), and
uses only the LCH DGA of sections [5](contact_homology.md#5-legendrian-contact-homology) and [8](contact_homology.md#8-links-in-connected-sums-of-s1-x-s2-1-handles). It has two halves, which share the truncation by action weight.

| Subsection | What it covers |
|---|---|
| 11.1 to 11.3 | Contact homology $`CH(X)`$ after surgery: the cyclic complex, action weights and truncation, and the steps in code. |
| 11.4 and 11.5 | Tools for both halves: cancelling generators, proofs of vanishing, and growth rates. |
| [11.6](symplectic_homology.md#116-symplectic-homology) | Symplectic homology $`SH(X)`$ as Hochschild homology, including links with 1-handles. |
| [11.7](symplectic_homology.md#117-the-laurent-handle-model) and [11.8](symplectic_homology.md#118-splitting-by-conjugacy-class) | Faster and finer models for 1-handles: the Laurent handle model and the splitting by conjugacy class, used for $`T^*T^2`$ and $`T^*\Sigma_g`$. These are the most specialized parts of these pages. |

### 11.1 The mathematics

**The setting.** Contact (−1)-surgery, also called Legendrian surgery, on a Legendrian link $`\Lambda`$ in the
standard contact 3-sphere produces a new contact 3-manifold $`Y`$. It comes with a filling: the Weinstein 4-manifold
$`X`$ made by attaching 2-handles to $`B^4`$ along $`\Lambda`$, with $`\partial X = Y`$.

**What $`CH(X)`$ means.** Following [Bourgeois, Ekholm and Eliashberg](https://arxiv.org/abs/0911.0026) (section 3.1
and footnote 4), $`CH(X)`$ is the *linearized* contact homology of $`Y`$, linearized with the augmentation that the
filling $`X`$ induces (holomorphic curves anchored in $`X`$). So it depends on the filling and not only on the contact structure. In the
same way, $`CH(B^4)`$ is the linearized contact homology of the standard $`S^3`$ with its filling $`B^4`$.

**How it is computed.** Their Theorem 5.1 builds a complex and their Theorem 5.2 says that it computes $`CH(X)`$
(section 5.1). The paper only sketches the proofs of these theorems, as its introduction says. Ekholm later proved the
properties of holomorphic curves behind a related theorem, on the co-core disks of the handles
([arXiv:1906.07228](https://arxiv.org/abs/1906.07228)). So $`CH(X)`$ can be computed from the LCH DGA of $`\Lambda`$: up to
a connecting map, it is built from $`CH(B^4)`$ and the *cyclic complex* $`LH^{\mathrm{cyc}}`$ of the DGA.

The cyclic complex is spanned by cyclic words of chords (words up to rotation, with the sign rule for rotating odd
degree letters), and its differential is induced by the LCH differential. The subpackage computes the homology of
this complex in each degree, over $`\mathbb{Q}`$ (section 11.3 says how the ranks are found). It combines it with
$`CH(B^4)`$ to bound $`CH(X)`$:

```math
h_k + c_k - \min(c_{k+1}, h_k) - \min(c_k, h_{k-1}) \;\leq\; \dim CH_k(X) \;\leq\; h_k + c_k,
```

where $`h_k = \dim H_k(LH^{\mathrm{cyc}})`$ and $`c_k = \dim CH_k(B^4)`$, which is 1 in each odd degree
$`k \geq 3`$ and 0 otherwise. These are bounds for the true dimensions $`h_k`$. The code puts in the ranks up to the weight cap
(section 11.2), so what it prints are bounds only where these ranks have reached their final value, which it cannot
prove. Where the bounds come from:

- In Bourgeois, Ekholm and Eliashberg's complex the cyclic complex is the subcomplex, so the connecting map
  $`\delta`$ goes from $`CH_{k+1}(B^4)`$ to $`H_k(LH^{\mathrm{cyc}})`$. (In their Theorem 5.1 the differential is the
  lower triangular matrix with $`\delta_{LCH}`$ from $`CH(X_0)`$ to $`LH^{\mathrm{cyc}}`$, and their (5-1) counts
  $`\vert \gamma \vert - \vert w \vert = 1`$.)
- So $`\dim CH_k(X) = h_k + c_k - \mathrm{rk}\,\delta_{k+1} - \mathrm{rk}\,\delta_k`$.
- The two minima are the largest possible ranks of $`\delta_{k+1}`$ and $`\delta_k`$.

The connecting map counts holomorphic disks with one interior positive puncture at an orbit of $`S^3`$ and boundary on
$`\mathbb{R} \times \Lambda`$, and is not computed. The lower and upper bounds agree whenever it is
forced to vanish. [Surgery contact homology](../surgery.md) has the full statement and the options.

**Degree convention.** The degrees are those of Bourgeois, Ekholm and Eliashberg, who grade a Reeb orbit by its
Conley–Zehnder index $`CZ(\gamma)`$ rather than the more common $`CZ(\gamma) + n - 3`$ (their section 2.1 and footnote
2). The Reeb orbits of the standard $`S^3`$ (a perturbed round sphere) have $`CZ = 3, 5, 7, \dots`$, one in each odd
degree; in the common grading they would sit in degrees $`2, 4, 6, \dots`$. Their section 7.1 gives these degrees,
$`\vert \gamma_k \vert = n - 1 + 2k`$ with $`n = 2`$, and puts them in one complex with the cyclic words of the
unknot's chord.

### 11.2 Why the code needs action weights

**Truncation by action.** The cyclic complex has infinitely many words, so it has to be truncated. The natural
truncation is by action: the differential decreases the action (the total length of the chords), so the words of
action at most $`\mathcal{A}`$ span a subcomplex.

**Action weights.** The code does not know the actual lengths of the chords. Instead it uses *action weights*: the
least positive integers $`w(c)`$ such that

```math
w(c) \geq 1 + w(b_1) + \dots + w(b_k) \quad \text{for every term } b_1 \cdots b_k \text{ of } \partial c
```

(`surgery.weights.action_weights`). The weight of a word is the sum of the weights of its letters.

- The weights are found by a fixed point iteration, starting from all weights 1.
- If the iteration does not stop, the differential has a directed cycle (a generator whose weight, through a chain
  of differentials, depends on its own), and the code raises `NotActionDecreasing`.
- A complex given other weights checks them when it is built, and raises a `ValueError` unless every chord is heavier
  than every word of its differential.

**Persistence rank and stability.** So the words of weight at most $`W`$ span a subcomplex $`F_W`$. A class in
$`H_k(F_W)`$ might only survive because the words that would kill it have weight above $`W`$. To remove these, the
code reports the rank of the map

```math
H_k(F_W) \to H_k(F_{W + \mathrm{window}})
```

(the *persistence rank*) instead of $`\dim H_k(F_W)`$. It calls a degree *stable* when this rank equals the rank of
$`H_k(F_{W - \mathrm{window}}) \to H_k(F_W)`$, one window lower. That is evidence that the rank has settled, not a
proof. For example, with $`W = 6`$ and window 2, the trefoil table in section 11.3 reports the rank from weight 6 to 8
and checks it against the rank from 4 to 6.

![The trefoil's cyclic complex in degree 0. A weight axis from 0 to 9 with the nested subcomplexes F4, F6 and F8 drawn as bars from 0 to 4, 6 and 8. Below, H0(F4) of dimension 42, H0(F6) of dimension 202 and H0(F8) of dimension 1164, with the map from F4 to F6 of rank 37, labeled checked against, and the map from F6 to F8 of rank 149, labeled reported as h0. Schematic bars show a class alive from 4 to 8, counted by both ranks; a class that appears after 4, counted by h0 only; and a class killed at weight 7, counted by dim H0(F6) but not by h0. Since 149 differs from 37, degree 0 is not stable](../figures/persistence_stability.svg)

*The numbers are the trefoil's, from `compute_surgery_ch` with `max_weight` 4, 6 and 8. The persistence rank 149
leaves out the 53 classes of $`H_0(F_6)`$ that die by weight 8. It differs from the rank 37 one window lower, so
degree 0 is not stable, as the table in section 11.3 reports.*

A stable rank can be too low, when a class only appears at a larger weight, or too high, when the words that kill a
class are heavier than the window reaches ([section 11.6](symplectic_homology.md#116-symplectic-homology) has an example).

The same truncation, persistence rank and stability are used for symplectic homology ([section 11.6](symplectic_homology.md#116-symplectic-homology)).

### 11.3 The steps in code

The trefoil shows each step.

**The quiver DGA.** `QuiverDGA.from_plat_diagram(pd)` takes `pd`'s integer LCH DGA at $`t = -1`$ (`pd.lch_dga`,
built with `set_lch(coeff_mod=0)` if it is missing or not over $`\mathbb{Z}`$) and turns it into a plain data
structure with integer coefficients, where each generator records its degree and the components at its two ends. This is a
*quiver DGA*: the components are the vertices and the generators are arrows between them.

- A word $`c_1 c_2 \cdots`$ is *composable* when $`\mathrm{bottom}(c_1) = \mathrm{top}(c_2)`$, and so on. Note that
  this is the opposite order to `Chord.is_composable_with` and to the PDA words of [section 9.2](planar_diagram_algebra.md#92-generators-admissible-cyclic-words) (see [section 13](reference.md#13-conventions-in-one-place)).
- A *loop at component* $`i`$ is a composable word that starts and ends at $`i`$.
- The empty word at $`i`$ is the *idempotent* $`e_i`$, which is the unit for loops at $`i`$. (The 1 in
  $`\partial\{4\}`$ below is $`e_0`$.)

```pycon
>>> from legendrian_links.surgery.quiver_dga import QuiverDGA
>>> from legendrian_links.surgery.weights import action_weights
>>> from legendrian_links.surgery.cyclic_words import cyclic_words, canonical
>>> from legendrian_links.surgery.cyclic_complex import CyclicComplex
>>> q = QuiverDGA.from_plat_diagram(ll.PlatDiagram(n_strands=4, front_crossings=[1, 1, 1]))
>>> [(g.name, g.degree) for g in q.generators]
[('{1}', 0), ('{2}', 0), ('{3}', 0), ('{4}', 1), ('{5}', 1)]
>>> q.differential[3]
((1, ()), (-1, (0,)), (-1, (2,)), (-1, (0, 1, 2)))

```

Each term is `(coefficient, word)`, and generators are numbered from 0, so this says
$`\partial\{4\} = 1 - \{1\} - \{3\} - \{1\}\{2\}\{3\}`$.

**Weights and cyclic words.** Since $`\partial\{4\}`$ contains the word `{1}{2}{3}` of weight 3, the weight of `{4}` is
4:

```pycon
>>> weights = action_weights(q)
>>> weights
(1, 1, 1, 4, 4)
>>> cyclic_words(q, weights, 1, 4)
((3,), (4,))
>>> canonical(q, (1, 0)), canonical(q, (3, 3))
((1, (0, 1)), (0, (3, 3)))

```

- `cyclic_words(q, weights, degree, max_weight)` lists the cyclic words of a degree up to a weight, each in its
  canonical rotation. It builds them by depth-first search, adding letters that are composable with the last one,
  and pruning a branch as soon as the target degree can no longer be reached within the remaining weight. It also
  drops a branch as soon as its word does not begin any least rotation. Comparing the new letter with one earlier letter
  decides this (J. Sawada, Theoret. Comput. Sci. 301 (2003) 477-489, Theorem 1). The same bookkeeping tells which
  closed words are least rotations (the remark after that theorem), so no rotations are compared.
- `canonical(q, word)` returns the sign of the rotation and the least rotation of the word.
- The word `{4}{4}` gets coefficient 0. It is a *bad* word, the square of an odd degree word, which is 0 in the
  cyclic complex because rotating it changes its sign.

**The cyclic complex.** `CyclicComplex` then gives the differential on cyclic words:

```pycon
>>> cx = CyclicComplex(q)
>>> cx.basis(1, 4)
((3,), (4,))
>>> cx.boundary((3,))
{(0,): -1, (2,): -1, (0, 1, 2): -1}

```

The empty word is not part of the cyclic complex, so the term $`1`$ of $`\partial\{4\}`$ is dropped, and the boundary of `{4}`
in the cyclic complex is $`-\{1\} - \{3\} - \{1\}\{2\}\{3\}`$.

**Putting it together.** `compute_surgery_ch` computes the ranks of the boundary maps degree by degree, and returns a
result whose `table()` shows $`h_k`$, $`c_k`$ and the bounds of section 11.1.

**Implementation note.** How `compute_surgery_ch` computes the ranks:

- For each degree it reduces the boundary map column by column, modulo two large primes (`FilteredRanks` in
  `surgery/sparse_rank.py`). The rank over $`\mathbb{Q}`$ is taken to be the larger of the two ranks mod $`p`$,
  since a rank mod $`p`$ never exceeds the rank over $`\mathbb{Q}`$.
- For maps with at most 2,000 columns the rank is also computed exactly over $`\mathbb{Q}`$, by fraction-free
  elimination, and a disagreement raises an error. Above that the result is marked as not checked exactly.
- The columns come one at a time from the complex's `compute_boundary` and are never stored as a matrix. Only the
  leading row of each reduced column is kept. That is enough for the rank at every smaller cap (a prefix of the
  columns) and for the rank of the projection onto the elements of weight above any $`W`$ (the rows of weight at most
  $`W`$ set to zero): the second counts the boundaries of a higher cap $`F_{W'}`$ that lie in $`F_W`$, and so gives
  the persistence ranks of section 11.2.
- The degrees are reduced from the top down, so that the pivots of $`\partial_{k+1}`$ skip columns of $`\partial_k`$
  that would reduce to zero (the "clearing" of Chen and Kerber, *Persistent homology computation with a twist*,
  2011). A reduced column of $`\partial_{k+1}`$ led by row $`j`$ is a cycle whose largest element is $`j`$, so column
  $`j`$ of $`\partial_k`$ depends on the columns before it. The ranks do not change, and the columns skipped are the
  ones that cost the most. The boundary of a skipped column is not computed either, when both primes skip it and, if the
  exact pass runs, that pass does too. (With only small primes given, it is still computed without the exact pass: a
  column that is zero only modulo 3 can have entries 3.)
- Before computing anything it checks the number of cyclic words in each degree against a generating function for
  necklaces (`surgery/necklace.py`), which catches mistakes in the enumeration.
- A separate model of cyclic homology, the `(b, B)` complex of Connes (`surgery/connes.py`), is used in the tests to
  check the results on small cases.

**Reading the table.** The columns of `table()` are the degree $`k`$, $`h_k`$, whether degree $`k`$ is stable
(section 11.2; `-` when stability was not checked), $`c_k`$, and the bound on $`\dim CH_k(X)`$. The bound is a single
number when the lower and upper bounds agree, and `lower..upper`, such as `164..165`, when they do not.

For the standard unknot, the lower and upper bounds agree in every degree computed. (Surgery on it gives the lens
space `L(2, 1)` with its tight contact structure.)

```pycon
>>> from legendrian_links.surgery import compute_surgery_ch
>>> result = compute_surgery_ch(ll.PlatDiagram(n_strands=2, front_crossings=[]), degrees=range(0, 8), max_weight=8)
>>> print(result.table())
Cyclic words of action weight <= 8
  k    h_k  stable  c_k  dim CH_k(X)
------------------------------------
  0      0       -    0            0
  1      1       -    0            1
  2      0       -    0            0
  3      1       -    1            2
  4      0       -    0            0
  5      1       -    1            2
  6      0       -    0            0
  7      1       -    1            2
window = 0: stability was not checked.

```

For the trefoil, $`h_0`$ grows with every cap computed, and degrees 0 and 1 stay unstable at every cap the code can
reach. The table says so:

```pycon
>>> print(compute_surgery_ch(trefoil, degrees=range(0, 5), max_weight=6, window=2).table())
Cyclic words of action weight <= 6 (h_k from weight 6 to 8, stability checked against 4 to 6)
  k    h_k  stable  c_k  dim CH_k(X)
------------------------------------
  0    149      no    0          149
  1      3      no    0            3
  2      0     yes    0            0
  3      0     yes    1            1
  4      0     yes    0            0
h_k differs from its value one window lower (weight 4 to 6) in degrees 0, 1; those values and the bounds that use them are truncation-limited.

```

**Requirements.**

- The surgery code needs every component to have $`\mathrm{rot} = 0`$.
- `compute_surgery_ch` refuses diagrams with 1-handles, since contact homology with 1-handles would need the contact
  homology of $`\#^k (S^1 \times S^2)`$. (Symplectic homology, in [section 11.6](symplectic_homology.md#116-symplectic-homology), takes them.)

**Design.** The surgery code is deliberately separate from the rest of the package: only
`QuiverDGA.from_plat_diagram` touches `PlatDiagram` or sympy, and everything after that works with tuples of
integers, which is much faster.

### 11.4 Cancelling generators

The number of cyclic words grows exponentially with the cap, so a smaller DGA with the same homology helps a lot.
`surgery.cancel(dga)` removes generators in pairs, by Chekanov's destabilization. Suppose a generator $`a`$ has

```math
\partial a = \pm b + v,
```

where $`v`$ contains neither $`a`$ nor $`b`$, and $`\partial b`$ does not contain $`a`$. Then setting $`a = 0`$ and
replacing $`b`$ by $`\mp v`$ everywhere gives a smaller DGA that is quasi-isomorphic to the original.

- Since cyclic homology and Hochschild homology do not change under quasi-isomorphism, the homology of the cyclic
  complex and the symplectic homology are unchanged.
- The code repeats this until no pair is left, choosing pairs heaviest first and then by name, so the result does
  not depend on the order of the generators.

The plat `PlatDiagram(n_strands=4, front_crossings=[1])` is a standard unknot drawn with one extra crossing. Its DGA
has three generators, and $`\partial\{2\} = 1 - \{1\}`$:

```pycon
>>> from legendrian_links.surgery import cancel
>>> q_extra = QuiverDGA.from_plat_diagram(ll.PlatDiagram(n_strands=4, front_crossings=[1]))
>>> [(g.name, g.degree) for g in q_extra.generators], q_extra.differential
([('{1}', 0), ('{2}', 1), ('{3}', 1)], ((), ((1, ()), (-1, (0,))), ((1, ()), (-1, (0,)))))
>>> cancelled = cancel(q_extra)
>>> cancelled.pairs
(CancelledPair(a='{2}', b='{1}', sign=-1, substitution=((1, ()),)),)
>>> [(g.name, g.degree) for g in cancelled.dga.generators], cancelled.dga.differential
([('{3}', 1)], ((),))

```

Cancelling `{2}` against `{1}` replaces $`\{1\}`$ by $`1`$, so $`\partial\{3\} = 1 - \{1\}`$ becomes 0. What is left is one
generator of degree 1 with zero differential, the DGA of the standard unknot at $`t = -1`$.

**Weights after cancelling.** Substituting $`\mp v`$ for $`b`$ can make a word heavier than before, so the action
weights of the original DGA might no longer decrease along the new differential. `carry_weights` starts from the
original weights and raises them only where needed, and `cancelled.weights_kept` says whether any changed.
If a letter of $`v`$ leads back to $`b`$ through the differential, the smaller DGA can have no action weights at all.
Then `cancel` leaves that pair in place and tries the next one. Removing fewer pairs is always allowed.

**Using it.** `compute_surgery_ch(..., simplify=True)` and `compute_symplectic_homology(..., simplify=True)` cancel
first and list the cancelled pairs in their result. Ranks at a finite cap can differ from the unsimplified ones until
both have settled, because the two truncations are different.

The code uses the cancelled DGA only for homology. [Cancelling generators](../surgery.md#cancelling-generators) advises against using it for augmentations or
bilinearized homology. To count augmentations of a diagram without 1-handles, use `DGA.destabilized()` of the LCH DGA,
which keeps the multiplier that the count needs ([section 7.2](linearized_homology.md#cancelling-generators-of-the-dga-first)).

### 11.5 Proofs of vanishing and growth rates

Two more tools in `surgery/cancel.py` and `surgery/assemble.py` say something about the whole homology rather than
one degree at a time.

#### Acyclicity certificates

**The idea.** Suppose a loop $`x`$ at component $`i`$ has $`\partial x = e_i`$, the idempotent of that component.
Take any cycle $`y`$ of $`e_i\mathcal{A}`$, the complex of words $`c_1 \cdots c_n`$ with $`\mathrm{top}(c_1) = i`$ in
the order of section 11.3 (it contains the loops at $`i`$). Then $`\partial(xy) = y`$, so $`y`$ is a boundary. The
mirror argument, with $`yx`$, does the same for the words that end at $`i`$. So all of the homology at that
component vanishes.

This is the homology of the DGA $`\mathcal{A}`$ itself (over $`\mathbb{Q}`$), not a linearized homology.

**What it proves.** When every component has a certificate, the DGA is acyclic, so its Hochschild homology, and with
it the symplectic homology of [section 11.6](symplectic_homology.md#116-symplectic-homology), vanishes. The cyclic complex of section 11.3 does not vanish with it,
because it leaves out the empty word: for the example below, `compute_surgery_ch` still finds $`h_1 = h_3 = 1`$.

**In code.** `acyclicity_certificate(dga, max_weight)` looks for such an $`x`$ among the degree 1 loops of weight at
most `max_weight`, by solving a linear system exactly over $`\mathbb{Q}`$. `check_certificate` recomputes
$`\partial x`$. A certificate is a proof; finding none proves nothing.

After `cancel` (section 11.4) a certificate is often a single generator, where the DGA itself needs a long sum of words.
`lift_certificate` turns one into the other. For one cancelled pair, let $`B = \partial a = \pm b + v`$. A certificate
$`x'`$ of the smaller DGA has $`\partial x' = e_i + z`$ in the larger one, where every word of the cycle $`z`$ contains
$`a`$ or $`B`$. Let $`h`$ look at the first of these letters in a word: it replaces $`B`$ by $`a`$, with the sign
$`(-1)^{\vert u \vert}`$ for the letters $`u`$ before it, and it is 0 on a word where that letter is $`a`$. Then
$`\partial h + h \partial`$ is the identity plus words with a lighter $`u`$. So $`z - \partial h z`$ is again such a
cycle, with lighter $`u`$, and after finitely many steps $`z = \partial y`$. The certificate is $`x = x' - y`$, and
`check_certificate` can check it without this argument.

For the unknot stabilized twice ($`tb = -3`$, $`\mathrm{rot} = 0`$) the certificate is $`x = -\{1\}`$:

```pycon
>>> from legendrian_links.surgery import acyclicity_certificate, check_certificate
>>> stabilized = QuiverDGA.from_plat_diagram(ll.PlatDiagram(n_strands=2, front_crossings=[0, 0]))
>>> stabilized.differential
(((-1, ()),), (), ((1, ()),))
>>> certificates = acyclicity_certificate(stabilized, 10)
>>> certificates
{0: AcyclicityCertificate(component=0, x=((Fraction(-1, 1), ('{1}',)),), max_weight=10)}
>>> check_certificate(stabilized, certificates[0])
True

```

**Removing certified components.** One certificate already helps. Let $`S`$ be a set of components with certificates
$`x_i`$, and let $`I \subset \mathcal{A}`$ be spanned by the words that visit $`S`$: that start or end on $`S`$, or have
a component of $`S`$ between two letters. The quotient $`\mathcal{B} = \mathcal{A}/I`$ has the generators with neither
end on $`S`$, and its differential leaves out the words that visit $`S`$. Then $`\mathcal{A} \to \mathcal{B}`$ is a
quasi-isomorphism over $`\mathbb{Q}`$, so $`HH(\mathcal{A}) \cong HH(\mathcal{B})`$.

1. $`I`$ is a two-sided ideal with $`\partial I \subset I`$, since $`\partial`$ replaces a letter by words with the same
   ends.
2. Cut each word of $`I`$ at its first visit to $`S`$. It is $`uv`$ in one way only, where $`u`$ visits $`S`$ only at its
   end $`i`$, and $`v`$ is any word of $`e_i\mathcal{A}`$.
3. Filter $`I`$ by the action weight of $`u`$ (section 11.2). In
   $`\partial(uv) = (\partial u) v + (-1)^{\vert u \vert} u \, \partial v`$, every word of $`\partial u`$ still ends
   on $`S`$ and is lighter than $`u`$. So after cutting $`(\partial u) v`$ at its first visits, the first factors are
   lighter than $`u`$.
4. So the graded pieces are sums of copies of $`e_i\mathcal{A}`$, one for each $`u`$, with the differential
   $`\pm\partial`$. They are acyclic, since $`\partial(x_i v) + x_i \, \partial v = v`$. By induction on the weight,
   $`I`$ is acyclic.
5. Quasi-isomorphic DGAs over a field have the same Hochschild homology, and the small complex of [section 11.6](symplectic_homology.md#116-symplectic-homology) computes
   it for both, since both are free on their generators and have the weight filtration.

For a link in $`\mathbb{R}^3`$, $`\mathcal{B}`$ is the DGA of the sublink without $`S`$: a disk whose word does not
visit $`S`$ has no boundary there. `remove_components(dga, certificates)` checks each certificate and returns
$`\mathcal{B}`$. This is for $`HH`$ only. The cyclic complex of section 11.3 leaves out the empty words, so
`compute_surgery_ch` removes nothing.

#### Growth rates

In a stable degree the rank of $`H_k(F_W) \to H_k(F_{W'})`$ appears to have settled, and its value is the best
estimate of $`\dim H_k`$ (stability is evidence, not proof, section 11.2). In unstable degrees (like degree 0 of the
trefoil) the ranks keep growing with $`W`$ at the caps computed. McLean's growth rate measures how fast such ranks grow
for symplectic homology. `growth_profile(dga, caps, degrees)` returns

```math
r(W) = \sum_k \mathrm{rank}\bigl(H_k(F_W) \to H_k(F_{2W})\bigr)
```

for each cap $`W`$, summed over the given degrees, with $`F_W`$ the cyclic complex $`LH^{\mathrm{cyc}}`$ of section 11.3
truncated at weight $`W`$. The degrees should include every degree where the rank is not 0.

`fit_growth` fits $`\log r`$ against $`\log W`$ (the slope is a polynomial degree) and against $`W`$ (the slope is
an exponential rate). It leaves out the caps where $`r(W) = 0`$. `likely()` names the kind of growth whose fit is at least
three times closer. Otherwise it says `'undecided'`, as it always does for fewer than three caps with a nonzero rank.

The values of $`r`$ depend on the weights and are not invariants. McLean's growth rate uses the rank into the full
homology instead of the window $`W \to 2W`$.

For the standard unknot, $`r(W) = W/2`$, which grows like a polynomial of degree 1:

```pycon
>>> from legendrian_links.surgery import growth_profile, fit_growth
>>> unknot_q = QuiverDGA.from_plat_diagram(ll.PlatDiagram(n_strands=2, front_crossings=[]))
>>> profile = growth_profile(unknot_q, caps=[4, 6, 8, 10], degrees=range(0, 12))
>>> profile
{4: 2, 6: 3, 8: 4, 10: 5}
>>> fit = fit_growth(profile)
>>> round(fit.poly_degree, 3), fit.likely()
(1.0, 'polynomial')

```

These fits come from a few caps, so they are estimates, not proofs.
