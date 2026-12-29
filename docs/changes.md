# Changes that affect old results

[Documentation](README.md)

Some fixes changed results. If you have pickles or results from before December 28, 2026, find in the table what you used. If your result is older than the date, do what the last column says. All dates are in 2026.

**How old is a pickle?** Nothing is computed again when a pickle is loaded, so its results are those of the code that made it.

- Pickles saved from December 21 on have a format number, which `DGA.from_pickle` sets as `dga.pickle_format`: 3 now, where the stored augmentations can be the table of [a sweep](augmentations.md#listing-augmentations-by-a-sweep) (code from before format 3 cannot open these), 2 before that, and 1 for pickles that do not store `spec_poly`, `n_augs` and `bilin_d_squared_failures`. 0 stands for an older pickle.
- For an older pickle of an LCH DGA, `coefficient_subs` shows which values of `t` it used: `{}` before December 10 (no `t` variables, in effect `t = 1`), `{t_j: 1}` from December 10 to 12, and `{t_j: -1}` after that.

| If you used | Fixed on | What was wrong or changed | What to do |
|---|---|---|---|
| Augmentations, bilinearized homology or cylinders over $\mathbb{Z}/p$ with $p$ odd | December 12 | They used `t_j = 1`, and now use `t_j = -1` (see [Values of t](conventions.md#values-of-t-used-for-augmentations)). Mod 2 the two are the same. | Compute them again. |
| The LCH DGA of a link with two or more components, or with a nonzero rotation number | December 8 | It was graded mod 2. Pickles keep that grading, so their polynomials are for it. | Compute it again for the $\mathbb{Z}$ grading. |
| `spec_poly=True`, or `SpectralSequence` | December 14 | Later pages of a spectral sequence could be wrong, and some computations stopped with an error. The first page (the coefficient of $r^0$) of the old code agreed with the present code on about 1,400 random filtered complexes. | Compute the polynomials again. |
| The [Baues–Lemaire cylinder](augmentations.md#baueslemaire-cylinder) | December 12 | `d(xL)` and `d(xR)` were wrong: each monomial was added once per factor, so monomials of even length dropped out mod 2. | Compute results from the cylinder again. The cylinder is not pickled, so pickles are fine. |
| `handle_model='laurent'` | December 22 | A sign was missing when a handle's $u$ has odd degree, and a few diagrams with such a handle stopped with `d^2 != 0`. | Compute these diagrams again. |
| `decompress_augmentations(fill_na=...)` and then `set_all_bilin()`, also through `scripts/pickled_run.py --resume --steps decompress,bilin` | December 22 | Polynomials of the old list were kept when the new list was shorter. | Compute such lists of polynomials again. `DGA.from_pickle` drops the polynomials of pickles of format 0 or 1 when it expands the augmentations, and otherwise warns. |
| `set_augmentations(decompress=False)` on a DGA that already had a list | December 22 | The old list stayed, with its polynomials and homotopy classes, while `n_augs` became the full count. For a list made with `fill_na` the two did not match. | The old list is now cleared. Compute it again if you need it. |
| `aug_fill_na` | December 25 | Which augmentations were kept could depend on the platform and on the speed of the computer, and with `filtered=True` or `batch_size` also on the run. | An older list is a valid subset, but can differ from a new one. |
| `conjugacy_class` | December 25 | Ranks of symplectic homology in one conjugacy class could be too small when $\pi_1(X)$ is a $C'(1/6)$ small cancellation group other than a surface group in its usual presentation, since some conjugate words were not recognized. For a plat this needs at least 14 strands through 1-handles. | Compute these ranks again. |
| `fit_growth(...).likely()` | December 25 | It always named a kind of growth, also from two caps. It can now say `'undecided'`. | Ask again. |
| `ChainComplex` or `Matrix` with `coeff_mod=0` on complexes entered by hand | December 25 | Fractions were cut to integers, and numbers could overflow, so ranks of matrices with more than about 30 rows, and determinants, could be wrong. `SpectralSequence` cut fractions too, and dropped terms that are not linear. The polynomials of a DGA never used this. | Compute them again. |
| `compare_transverse_knots` or `compare_transverse_links` | December 26 and 27 | They never answered `'same'` before December 26, and left some pairs of closed 3-braids `'undecided'` before December 27. | Ask again where the answer was `'undecided'`. Every earlier `'same'` and `'different'` stays. |
