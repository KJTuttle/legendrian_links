# Symplectic homology

[Documentation](README.md) · See also: [Surgery contact homology](surgery.md) · [1-handles](one_handles.md) · [Example](examples.md#4-what-is-the-symplectic-homology-after-surgery) · [How it works](code_explanation/symplectic_homology.md#116-symplectic-homology)

`compute_symplectic_homology(source, degrees, max_weight, window)` computes the symplectic homology $SH(X)$, where $X$ is the 4-manifold made by attaching 2-handles to $B^4$ along the link.

The symplectic homology of $X$ is the Hochschild homology of the link's LCH DGA $A$, over the ring $R$ with one copy of $\mathbb{Q}$ for each component:

$$SH(X) \cong LH^{\mathrm{Ho}} = HH(A).$$

- This is Bourgeois, Ekholm and Eliashberg's Corollary 5.7 (from their Theorem 5.6, as $B^4$ is subcritical). $LH^{\mathrm{Ho}}$ is their small complex for $HH(A)$ (sections 4.4 and 4.5). The paper only sketches the proofs of these theorems, as its introduction says ([arXiv:0911.0026](https://arxiv.org/abs/0911.0026)).
- Since $SH(B^4) = 0$, there is no unknown connecting map as for [contact homology](surgery.md): the ranks are the answer, up to truncation at the weight cap.
- A printed rank can be too low or too high, also when it is marked stable. [How far to trust a rank](#how-far-to-trust-a-rank) says why.

## Running it

```python
from legendrian_links import PlatDiagram
from legendrian_links.surgery import compute_symplectic_homology

result = compute_symplectic_homology(PlatDiagram(n_strands=2, front_crossings=[]), degrees=range(0, 5), max_weight=8, window=2)
print(result.table())
```

From the command line, add `--sh` to `legendrian-surgery`. For 1-handles, `--strands-per-handle` lists the strands through each handle, as `num_strands_per_handle` does in Python, so `--strands-per-handle 2,2` means two handles with 2 strands each; the number of handles is the list's length (`--handles` is the old name and still works). For example, `legendrian-surgery --sh --n-strands 3 --strands-per-handle 1 --degrees 0-6 --max-weight 8` has one strand through one handle and a standard unknot, the $`T^*S^2`$ check of [With 1-handles](#with-1-handles). It has no `--crossings`, since the default is none.

In the web interface, use the `sh` URL argument and its options ([Surgery and symplectic homology options](url_arguments.md#surgery-and-symplectic-homology-options)).

## Degrees

$LH^{\mathrm{Ho}}_j$ is $SH^{2-j}(X)$ in the cohomological convention of Seidel and of Etgü and Lekili, and it is $H_j(\mathcal{L}Q; \mathbb{Q})$, the homology of the free loop space, when $`X = T^*Q`$. The unit of $SH$ is in degree $j = 2$, and the empty loops `e_i` match $H^2(X)$.

- The degree arguments (`degrees`, `--degrees`, `sh_degrees`) take $j$. The result's `sh_degree` gives $2 - j$.
- `h`, `h_stable` and `window` mean the same as for `compute_surgery_ch`, unless $SH = 0$ is proven (see [Removed components and proven zeros](#removed-components-and-proven-zeros)): then `h` is 0 for every `window`.

## How far to trust a rank

A rank is **stable** when the last step up of the cap did not change it. This is evidence, not a proof:

- **A stable rank can be too low.** At cap 8 with window 2, the Hopf link reports degrees 3 and 4 as 0 and stable, though the true rank is 2.
- **A stable rank can be too high.** One component passing twice through a 1-handle (`PlatDiagram(n_strands=2, front_crossings=[0], num_strands_per_handle=[2])`) has $SH = 0$. But if the program does not look for a proof of that (`certificate_weight=0`, see below), the ranks in degrees 0 and 1 at cap 8 with window 2 are 1 and stable. Windows 3 and 4 give 0.
- **Nothing is marked stable** with `window=0` or `window >= max_weight`, since there is then nothing to compare with.

So compute a rank for several caps, and compare with a theorem where there is one:

- The tb = -1 unknot gives rank 1 in every degree $j \ge 0$, which is $`H_*(\mathcal{L}S^2; \mathbb{Q})`$ for $`X = T^*S^2`$. A stabilized unknot gives 0.
- The Hopf link (the $A_2$ Milnor fiber) gives 2, 2, 2 in degrees 0, 1, 2 at caps 6 to 10. At cap 30 it gives 2 in every degree from 0 to 6, stable. This matches [Etgü and Lekili](https://arxiv.org/abs/1502.07922), Corollary 42 (rank 2 in every degree $j \ge 0$). With `basis='classes'`, degrees 0 to 8 are all 2 and stable at cap 32 with window 2 (48 seconds, 100 MB; December 2026).

<img src="figures/sh_heatmap.svg" width="85%" alt="The rank h_j of symplectic homology of the Hopf link, n_strands=4, crossings=1,1, for degrees j = 0 to 6 and caps 6 to 30 in steps of 2, window 2. Degrees 0 to 2 are 2 at every cap. Degrees 3 and 4 are 0 up to cap 10, 1 at cap 12, and 2 from cap 14. Degrees 5 and 6 are 0 up to cap 18, 1 at cap 20, and 2 from cap 22. From cap 24 every degree is 2 and stable, matching the prediction of 2 in every degree. At cap 8, degrees 3 and 4 are 0 and marked stable, though the true rank is 2">

*The Hopf link's ranks by degree and cap. Outlined cells are stable. The 0s at low caps are stable too, so stability alone does not show that a rank has settled.*

### Removed components and proven zeros

`compute_symplectic_homology` first looks for an acyclicity certificate at every component, among words of weight at most `certificate_weight` (default 8), in the DGA and in the smaller one that `cancel` gives. It removes the components that have one, which does not change $SH$, and computes the ranks from the others.

- A line under the table names the removed components, and `result.removed` holds their certificates.
- The ranks then settle earlier. With a component that passes twice through a 1-handle beside an unknot (`PlatDiagram(n_strands=4, front_crossings=[0], num_strands_per_handle=[2])`), cap 8 and window 2 give the right rank 1 in degrees 0 to 4. With both components, degrees 0 and 1 show a stable 2.
- With `loop_class` or `conjugacy_class` (Laurent model) nothing is removed, unless every component is. A warning names the components that have a certificate.
- Each search stops after 1,000 words. `result.search_stopped` lists the components where that happened before `certificate_weight`, and a warning says so when a stable rank is not 0, since the search may have missed a certificate.
- `certificate_weight=0` skips all this.

**Proven zeros.** If no component is left, $SH = 0$: the table shows `proven` in place of `stable`, and `result.acyclic` holds the certificates. The rank that is too high, above, is one. To get $\dim H_j(F_W)$ from `window=0` for such a DGA, set `certificate_weight=0`.

## The complex

The code uses the small model of the Hochschild complex that comes from the bimodule resolution (`HochschildComplex` in `surgery/hochschild.py`):

- It has the empty loops `e_i` in degree 0 (written `t_i` in `hochschild.py`'s docstring).
- Each word closing into a loop, read from its first letter, gives a checked copy in degree |w| and a hatted copy (first letter marked) in degree |w| + 1.
- The module docstring gives the differential and signs. They are Bourgeois, Ekholm and Eliashberg's (4-2) to (4-5) with two misprints corrected: (4-5) puts the second check on the last letter instead of the second, and the S term of (4-4) has the wrong sign. As printed they give $d^2 \neq 0$ ([code explanation, section 11.6](code_explanation/symplectic_homology.md#116-symplectic-homology)).
- `check_d_squared` tests $d^2 = 0$, and the tests compare the reduced complex with the normalized bar complex, degree by degree.

**Simplifying.** `simplify=True` cancels pairs of generators first ([Cancelling generators](surgery.md#cancelling-generators)). This does not change $HH(A)$, since the smaller DGA is quasi-isomorphic.

**A smaller complex.** `basis='classes'` computes with `RotationComplex` (`surgery/rotation_complex.py`), which has one plain and one marked cell for each rotation class of words, in place of one for each rotation. The default is `basis='words'`. The proof that the ranks are the same has not been verified by a person.

- The tests give the same `h`, `h_stable` and `h_ranks` ([code explanation, section 11.6](code_explanation/symplectic_homology.md#116-symplectic-homology)). `word_counts` counts the cells, `conventions['complex']` names the complex, and `certified` can be true in more degrees.
- Its ranks are right over $\mathbb{Q}$ and modulo odd primes, not modulo 2.
- It works with `simplify=True` and with 1-handles for `handle_model='truncation'` and `'etgu-lekili'`. `handle_model='laurent'` refuses it.

## With 1-handles

For a link in $`\#^k(S^1\times S^2)`$, $X$ is $\natural^k(S^1\times B^3)$ with 2-handles. Its subcritical part has $SH = 0$, so still $SH(X) = HH(A)$, with $A$ the full Ekholm–Ng DGA including the internal generators `c^p_{ij}`.

- Every component must have rot = 0 in Gompf's sense (`PlatDiagram.rotation_number_with_handles`; see [Rotation numbers with 1-handles](one_handles.md#rotation-numbers-with-1-handles)), which makes the grading single-valued. Otherwise the error is as for [surgery](surgery.md#conventions-and-checks).
- The DGA is infinite, so `QuiverDGA.from_plat_diagram(pd, handle_levels=P)` keeps the levels p <= P.
- A strand through a handle once and closed up (`PlatDiagram(n_strands=1, front_crossings=[], num_one_handle=1, num_strands_per_handle=[1])`) gives SH = 0, as X = $B^4$. A standard unknot beside it gives $`T^*S^2`$ again, in both the truncation and the Etgü–Lekili models.

There are three models of the handles, chosen with `handle_model` (`sh_handle_model` in the web app):

| `handle_model` | What it keeps | Handles allowed | Use |
|---|---|---|---|
| `'truncation'` (default) | Levels p <= P with P = ceil((max_weight + window + 1) / 2); each `c^p` weighs at least 2p - 1 | any, including 1-strand | Every filtered piece used is exactly that of the infinite DGA. |
| `'etgu-lekili'` | p <= 1, quasi-isomorphic to the whole (Etgü and Lekili, arXiv:1703.04515, Theorem 12) | any, including 1-strand | Same HH with other weights; a cross-check over long windows. |
| `'laurent'` | 2-strand handles become invertible letters; 3+ strand handles keep `c^0`, `c^1` | 2 or more strands; 1-strand handles refused | Classes the truncation model sees only at very large weights appear early; one loop or conjugacy class at a time. |

### The Laurent model

`handle_model='laurent'` (surgery/laurent.py) replaces each 2-strand handle by an invertible letter, following [Etgü and Lekili](https://arxiv.org/abs/1703.04515), section 3.2, where `c^0_{12}` and `c^1_{21}` become `z_a` and `z_a^-1` and the other internal generators are dropped.

- **Letters.** `u0, u1, ...` number the 2-strand handles in order from 0. With only 2-strand handles, `u_h` is handle h, drawn as box h. Each letter's `source` field names the generator it replaces, such as `C0_0_1_1`.

- **Why it works.** By their Lemma 10, the internal algebra of an n-strand handle is quasi-isomorphic to an A-infinity category K_n, which for n = 2 is just two mutually inverse arrows, for any Maslov potentials.
  - So a letter keeps the degree of `c^0_{12}` (any degree, not only 0).
  - It is a loop when both strands belong to one component, and an arrow between two components otherwise.
  - The free product of the free group on these letters with the free algebra on the chords has the same HH as the full DGA.
- **Tests** check that `c^0_{12} -> u`, `c^1_{21} -> (-1)^{|u|} u^-1`, other `c^1 -> 0` commutes with the differential.
- **Cancellation.** Chords are then cancelled against unit monomials (`d a = ±p b q + v` with p, q words in the letters) and the weights recomputed.
- **Example.** The $`T^*T^2`$ plat of Etgü–Lekili's Fig. 9 (in `tests/test_surgery_laurent.py`) reduces to one chord with a commutator differential. It gives 1, 2, 1 in every loop class at caps 10 to 14. The truncation model finds no contractible-loop SH^0 class up to cap 12, that is, among words of weight below 13.
- **Loop classes.** `loop_class=(m, n, ...)` computes one class in $\mathbb{Z}^{\text{handles}}$ (coordinates count handle crossings).
- **Handles with 3 or more strands** have no letter model, since K_n is not formal for n >= 3 (Etgü–Lekili, after their Definition 9). [Bäcke](https://arxiv.org/abs/2303.12178) gives its minimal model (Theorem 1.2, written out in Proposition 5.17): products of two arrows vanish and the one higher product μ_n takes n arrows around the circle to an idempotent. He computes it for n stops on the boundary of a disk, which he identifies with Etgü–Lekili's Theorem 12 algebra (his Remark 5.25). `'laurent'` keeps their finite generators `c^0`, `c^1` for such a handle (their Theorem 12), so one diagram can mix letters and 3+ strand handles, with cancellation and weights acting on both.
- **1-strand handles** are refused; use `'etgu-lekili'` or `'truncation'`.

### Conjugacy classes

`conjugacy_class='u0 u1^-1'` (a word in the handle letters of the cancelled DGA; `'1'` for contractible loops) computes one free homotopy class of loops in X, a conjugacy class of π_1(X). This refines `loop_class`: for $`T^*\Sigma_g`$ with $g \ge 2$ each $H_1$ class holds infinitely many conjugacy classes, so its ranks never settle.

- **How.** Each letter is labeled by a word in the free group on the handles (walking each component, `loop_words`), and each component's word is a relator. surgery/groups.py decides conjugacy in the resulting group when it is free, free abelian, or C'(1/6) small cancellation, which covers surface groups. For small cancellation it uses Dehn's algorithm (Lyndon–Schupp, Theorem V.4.4), and it looks for the annular diagram that joins two conjugate words, which has one or two layers of regions (Theorems V.5.3 to V.5.5). A finite permutation quotient of π_1 prunes the search.
- **Example.** On the genus-2 plat of Etgü–Lekili §4.1, the contractible class gives 1 and 2g = 4 in degrees 0 and 1. The classes of `u0` and `u0 u1` give 1, 1. All are stable by cap 6. The degree-2 class of the contractible loops is born at weight 18 to 22, above what the full search reaches (it finds no degree-2 cycle up to weight 17).

### One-relator predictions

When the cancelled DGA has one chord `x` with `d x = ±(A - B)` for words A, B in the handle letters, as for $`T^*T^2`$ and $`T^*\Sigma_g`$, `surgery/one_relator.py` predicts the answer from group theory.

- When A B^-1 is not a proper power, Lyndon's identity theorem makes the DGA quasi-isomorphic to the group algebra of π_1(X), and a class γ has the group homology of its centralizer over $\mathbb{Q}$.
- The result's `predicted` field and the `predicted` column of `table()`, the web page and its exports hold this prediction, for a conjugacy class (or a loop class when π_1 is abelian), with a warning where the computed rank differs, for instance because the class lies above the cap.
- For $`T^*\Sigma_2`$ the contractible class is predicted 1, 4, 1. `contractible_class_cycle(cx)`, where `cx` is a `LaurentHochschildComplex` (the Hochschild complex built with `handle_model='laurent'`), finds that degree-2 class directly, as an 8-term cycle of weight 22 built from the cyclic word x B^-1 x A^-1. `marked_chord_sum` is 0 on every boundary and nonzero on it, so its class is nonzero at every cap from 22 on ([how it works, section 11.8](code_explanation/symplectic_homology.md#118-splitting-by-conjugacy-class)).

## Limits

- As for the cyclic complex, the number of words grows exponentially with the cap, and with handles each level adds n^2 generators per handle.
- The trefoil's degree 0 grows quickly with the cap.
- With handles, the truncation model needs large caps (see the $`T^*T^2`$ example in [The Laurent model](#the-laurent-model)).
