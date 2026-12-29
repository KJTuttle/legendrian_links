# Surgery contact homology

[Documentation](README.md) · See also: [Symplectic homology](symplectic_homology.md) · [1-handles](one_handles.md) · [How it works](code_explanation/surgery.md#11-contact-homology-after-legendrian-surgery)

`legendrian_links.surgery` studies the contact homology $CH(X)$ of contact (−1)-surgery (Legendrian surgery) on a link in the standard contact $S^3$.

**In short:** $CH(X)$ is built from two parts, the homology of the link's cyclic complex and $CH(B^4)$, and a connecting map between them. The code computes the first part up to a weight cap, and knows the second, but not the map. From the true ranks of the first part one gets a lower and an upper bound for each $\dim CH_k(X)$, and they agree whenever the map is forced to vanish.

> **What the printed numbers are.** The code puts the ranks up to the cap into these bounds. So the numbers are bounds for $\dim CH_k(X)$ only in degrees where the ranks have reached their final value. The code cannot prove that they have: "stable" is evidence, not a proof.

## Setting

- Surgery gives a contact 3-manifold $Y$, filled by the Weinstein 4-manifold $X$ made by attaching 2-handles to $B^4$ along the link.
- Following [Bourgeois, Ekholm and Eliashberg](https://arxiv.org/abs/0911.0026) (section 3.1 and footnote 4), $CH(X)$ is the contact homology of $Y$ linearized with the augmentation that $X$ induces, so it depends on the filling. Likewise, $CH(B^4)$ is that of the standard $S^3$ linearized with the augmentation of its filling $B^4$.
- By their Theorem 5.2, $CH(X)$ is the homology of $CH(B^4)$ plus the cyclic complex $LH^{\mathrm{cyc}}$ of the link's LCH DGA, with a connecting map $\delta$ between them.
- That paper only sketches the proofs of these theorems, as its introduction says. Everything on this page rests on them.

## What is computed

- **Weights.** The code's plat diagrams are combinatorial and carry no chord lengths, so weights stand in for action. A chord's weight $w(c)$ is the least positive integer with $w(c) \ge 1 + w(b_1) + \cdots + w(b_k)$ for every word $b_1 \cdots b_k$ of $\partial c$. A word weighs the sum of its letters. The **weight cap** $W$ is `max_weight`.
- `h_k` stands for the dimension over $\mathbb{Q}$ of the degree $k$ homology of $LH^{\mathrm{cyc}}$. The code computes it from the cyclic words of chords up to the weight cap $W$.
  - Words of weight at most $W$ span a subcomplex $F_W$.
  - `h_k` is the rank of the map $H_k(F_W) \to H_k(F_{W + \mathrm{window}})$. Using this rank, rather than the dimension of $H_k(F_W)$ itself, drops classes that survive only because the words killing them are above the cap.
  - A larger window drops more such classes, but costs words up to $W$ + window. Use window ≥ 1; the command line and web app use 2. Python's default, `window=0`, gives $\dim H_k(F_W)$, which overcounts.
- `c_k` is the dimension of $CH_k(B^4)$: 1 in each odd degree $k \ge 3$, else 0. These are Bourgeois, Ekholm and Eliashberg's degrees, the Conley–Zehnder index of a Reeb orbit (their section 2.1 and footnote 2). The orbits of $S^3$ have $CZ = 3, 5, 7, \ldots$ (their section 7.1: $|\gamma_k| = n - 1 + 2k$ with $n = 2$), which the more common grading $CZ + n - 3$ puts in degrees 2, 4, 6, ....
- $\delta$ maps $CH_{k+1}(B^4)$ to $H_k(LH^{\mathrm{cyc}})$ and counts holomorphic disks with one interior positive puncture at an orbit of $S^3$. It is not computed. For the true dimensions $h_k$ this leaves

  $$h_k + c_k - \min(c_{k+1}, h_k) - \min(c_k, h_{k-1}) \le \dim CH_k(X) \le h_k + c_k,$$

  which is exact whenever $\delta$ is forced to vanish. With truncated ranks in place of $h_k$ the two sides can still change when the cap goes up.

## Conventions and checks

- The DGA is the integer LCH DGA at `t_j = -1`. `h_k` uses the usual LCH grading of chords, which is the grading Bourgeois, Ekholm and Eliashberg use for $LH^{\mathrm{cyc}}$ alongside the CZ grading of orbits (their section 2.1 and Theorem 5.1; section 7.1 puts both in one complex for the unknot). So `h_k` and `c_k` can be added.
- Every component must have rot = 0. Otherwise `QuiverDGA.from_plat_diagram` raises `InvalidDGA`, a `ValueError` that names the component; the web page shows its message.
- Diagrams with 1-handles are refused, since contact homology with 1-handles would need the contact homology of $`\#^k(S^1\times S^2)`$. [Symplectic homology](symplectic_homology.md) takes them.
- A degree is **stable** when `h_k` equals the rank one window lower, that of $H_k(F_{W - \mathrm{window}}) \to H_k(F_W)$. This is evidence that the rank has settled, not a proof: in the figure below, the trefoil's `h_2` is stable at 0 up to W = 11 and then becomes 1 (see also the Hopf link under [Symplectic homology](symplectic_homology.md)).
- Ranks are computed modulo two large primes and checked exactly over $\mathbb{Q}$ for matrices with at most 2,000 columns. The output names the degrees not checked exactly.

<img src="figures/surgery_convergence.svg" width="85%" alt="h_k for surgery on the trefoil against the weight cap W from 4 to 13, window 2, on a log scale. h_0 grows from 37 at W = 4 to 60,817 at W = 13 and h_1 from 1 at W = 5 to 2,222, and neither is ever stable. h_2 is 0 and stable from W = 5 to 11, then 1 at W = 12 and 3 at W = 13, not stable. h_3 and h_4 are 0 and stable at every cap">

*The trefoil's `h_k` against the weight cap. Filled points are stable. Degree 2 looks settled at 0 up to W = 11, then becomes nonzero. Data: `compute_surgery_ch` at each cap with `window=2`; W = 13 alone takes about 75 seconds.*

## Running it

From Python:

```python
from legendrian_links import PlatDiagram
from legendrian_links.surgery import compute_surgery_ch

result = compute_surgery_ch(PlatDiagram(n_strands=4, front_crossings=[1, 1, 1]), degrees=range(0, 5), max_weight=10, window=2)
print(result.table())
```

From the command line, `legendrian-surgery --link m3_1 --degrees 0-4 --max-weight 10 --window 2` prints the table below and writes the full result to `surgery_ch_m3_1.json`. A plat can also be given as `--n-strands 4 --crossings 1,1,1`.

```
Cyclic words of action weight <= 10 (h_k from weight 10 to 12, stability checked against 8 to 10)
  k    h_k  stable  c_k  dim CH_k(X)
------------------------------------
  0   3892      no    0         3892
  1    109      no    0          109
  2      0     yes    0            0
  3      0     yes    1            1
  4      0     yes    0            0
```

The rows for degrees 0 and 1 are not stable. The numbers 3892 and 109 there only say how far the computation got, and are not dimensions of $CH_0(X)$ and $CH_1(X)$.

In the web interface, add `surgery_ch=True`, as in `http://127.0.0.1:5000/?n_strands=4&crossings=1,1,1&surgery_ch=True`.

## Limits

- The number of cyclic words grows exponentially with the cap, so caps above about 12 take minutes even for the trefoil.
- For knots like the trefoil, `h_0` keeps growing at every cap we tried, so low degrees are not stable there. Read them as truncated.
- Read only stable degrees as estimates of the true ranks, and even those are not proofs.

## Cancelling generators

`legendrian_links.surgery.cancel(dga)` shrinks a `QuiverDGA` without changing its homology.

- **Rule.** When a generator `a` has `d a = ±b + v`, with `v` containing neither `a` nor `b` and `d b` not containing `a`, the pair is removed: `a` is set to 0 and `b` replaced by `∓v` everywhere (Chekanov's destabilization). The result is quasi-isomorphic, so the homology of $LH^{\mathrm{cyc}}$ is unchanged. A pair stays when the DGA without it would have no action weights.
- **Order.** Heaviest pairs first, then by name, so the output is deterministic.
- **Weights.** Substituting can make words heavier, so weights are carried over from the original DGA and raised where needed. `weights_kept` says whether they changed.
- **Warning.** Do not use the cancelled DGA for augmentations or bilinearized homology. To count augmentations of a diagram without 1-handles, use `DGA.destabilized()` of the LCH DGA, which keeps the multiplier that the count needs ([Cancelling generators first](linearized_homology.md#cancelling-generators-first)).

Related tools:

- `compute_surgery_ch(..., simplify=True)` cancels before building the cyclic complex and lists the pairs in `cancelled`. Ranks at a finite cap can differ from unsimplified ones until both settle.
- `acyclicity_certificate(dga, max_weight)` looks, for each component `i`, for `x` with `d x = e_i` among degree 1 loops of weight at most `max_weight`, exactly over $\mathbb{Q}$. Here `e_i` is the empty loop (idempotent) at component `i`.
  - A certificate proves that every homology class of the DGA at that component is zero, as for a stabilized knot. Finding none proves nothing.
  - With a certificate at every component the DGA is acyclic, so its Hochschild homology ([symplectic homology](symplectic_homology.md)) vanishes. $LH^{\mathrm{cyc}}$ need not vanish, since it leaves out the empty word (the twice stabilized unknot still has h_1 = h_3 = 1).
  - `check_certificate` recomputes `d x`.
  - `lift_certificate(dga, cancel(dga), certificate)` turns a certificate for the smaller DGA that `cancel` gives into one for `dga`. In the smaller DGA it is often a single generator.
  - `remove_components(dga, certificates)` removes the certified components, with every word that visits them. The Hochschild homology does not change ([proof](code_explanation/surgery.md#acyclicity-certificates)).
- `growth_profile(dga, caps, degrees)` returns $r(W)$, the sum over the given degrees of the rank of $H_k(F_W) \to H_k(F_{2W})$ for $LH^{\mathrm{cyc}}$. `fit_growth` fits log r against log W (polynomial degree) and against W (exponential rate). Its `likely()` says `'undecided'` when there are fewer than three caps with a nonzero rank, or when both fits are about as close.
  - These are estimates from a few caps, not proofs. The values depend on the weights.
  - For the tb = -1 unknot, r(W) = W / 2, degree 1.
