# Augmentations

[Documentation](README.md) · See also: [Ruling polynomials](rulings.md) · [Linearized homology](linearized_homology.md) · [Example](examples.md#3-how-do-rulings-count-augmentations) · [How it works](code_explanation/augmentations.md#6-augmentations)

An **augmentation** is a map of DGAs from the LCH DGA to a field that has the zero differential. So it is a choice of a value for each chord of degree 0, and 0 for all others, such that every differential goes to 0. (The variables $t_j$ get values too, see [Values of t](conventions.md#values-of-t-used-for-augmentations).) Each augmentation turns the DGA into a finite chain complex, whose homology is the [linearized homology](linearized_homology.md).

[Python interface](python.md) shows how to compute augmentations with `set_augmentations`. This page has the tools for very long lists of them and for comparing them, and two more constructions on the DGA: the cylinder and Ng's L-infinity operations.

## Many augmentations: compressed representations

When there are too many augmentations for memory (e.g. `2**100`), they can still be computed as **compressed representations**. Each stands for p^k augmentations, where k is its number of free variables (values `None`).

The (2, 5) torus knot has few augmentations, so decompressing them is fine:

```pycon
>>> import legendrian_links as ll
>>> pd = ll.PlatDiagram(n_strands=4, front_crossings=[1, 1, 1, 1, 1])
>>> pd.set_lch(lazy_augs=True, lazy_bilin=True)
>>> pd.lch_dga.set_augmentations(decompress=False)
>>> pd.lch_dga.decompress_augmentations()
```

`set_augmentations` logs both counts: here 8 compressed augmentations, which stand for 21 augmentations.

Bilinearized homology and the rest then work as usual.

**Keeping only some of them.** When there are too many augmentations to list, `fill_na` gives every free variable the same value, so each compressed representation stands for one augmentation. Here this keeps 8 of the 21:

```pycon
>>> pd.lch_dga.decompress_augmentations(fill_na=0)
>>> len(pd.lch_dga.augmentations)
8
```

- Which augmentations are kept depends on the variables that the search left free, and that can differ between platforms. For a subset that is the same everywhere, set `aug_fill_na` before the search.
- `DGA.homotopy_cardinality`, `rulings.nrss_check` and `rulings.nrss_check_link` need every augmentation, so with a subset they raise `ValueError`.
- After loading a pickle, `has_all_polynomials()` says whether its polynomials are for every augmentation.

**Only their number.** `DGA.destabilized().count_augmentations()` counts all augmentations over $\mathbb{F}_p$, for every prime p, on a smaller DGA in which pairs of generators are cancelled. It gives no list of them. [Cancelling generators first](linearized_homology.md#cancelling-generators-first) has an example and says what is refused.

## Listing augmentations by a sweep

For a plat in $\mathbb{R}^3$ and a prime `coeff_mod`, `aug_method='sweep'` finds the augmentations by moving along the front, without solving equations:

```pycon
>>> pd = ll.PlatDiagram(n_strands=4, front_crossings=[1, 1, 1])
>>> pd.set_lch(lazy_augs=True, lazy_bilin=True, aug_method='sweep')
>>> pd.lch_dga.set_augmentations(decompress=False)
>>> pd.lch_dga.n_augs
5
```

- **When to use it.** It is much faster than the solver when there are thousands of augmentations. It lists all of them, so its memory grows with their number. The solver's compressed list can stand for far more than anyone can list, and the solver also handles 1-handles, the PDA and any other DGA. It stays the default.
- **Everything else works as usual:** (bi)linearized homology, homotopy classes, counts and pickles. The augmentations are numbered in another order than the solver's: lexicographic, by their values from left to right.
- **Refusals** of `'sweep'`. A `ValueError` for 1-handles, a `coeff_mod` that is not prime and, in `set_lch`, a rotation number other than 0. `pd.lch_dga_with_shifts(grading_mod=..., aug_method='sweep')` takes other gradings, and with `lazy_augs=True` it leaves the augmentations to a later `set_augmentations`.
- **Limits.** `set_augmentations(max_rows=..., max_matrices=..., max_bytes=...)` raises the limits of the sweep. Over a limit it stops with a `SweepLimitError`.
- **Only the number:** `aug_sweep.plat_count(pd, p)` counts without listing.

`aug_method='auto'` chooses the method for you. It first counts the normal rulings of the front, usually in milliseconds:

- **No ruling:** there are no augmentations, so there is no search. This also holds with 1-handles, and `'solver'` skips its search in this case too.
- **At most 1,000,000 augmentations:** the sweep. The rulings give the number over all units $t_j$ together, which is an upper bound at each choice of units.
- **More, or no number from the rulings:** the solver. This is the case with 1-handles, for a rotation number other than 0 in `set_lch`, and for fronts with very many pairings of the strands. For a very long list use `lazy_augs=True` and `set_augmentations(decompress=False)`.

The log says what was chosen and why.

**The default is still `'solver'`.** The two methods list the same augmentations in different orders. So the keys of `bilin_polys` and the entries of `homotopy_classes`, which number the augmentations by their place in the list, mean different augmentations for the two methods. With `'auto'` the order depends on which method was chosen.

[Section 6.8 of the code explanation](code_explanation/augmentations.md#68-listing-augmentations-by-a-sweep-of-the-front) explains the method.

## Homotopy of augmentations

Two augmentations can be homotopic as maps of DGAs. Homotopic augmentations have the same linearized homology, so a list of homotopy classes is shorter and loses nothing there. For a knot in $\mathbb{R}^3$, the number of classes does not depend on the diagram, unlike the number of augmentations.

### Homotopy classes

These tools are in `algebra/homotopy.py` ([how it works, section 6.5](code_explanation/augmentation_category.md#65-homotopy-of-augmentations)):

- `DGA.are_homotopy_equivalent(aug_1, aug_2)` solves a linear system over $\mathbb{Z}/p$ (`homotopy.homotopy` returns the homotopy).
- `DGA.set_homotopy_classes()` groups the augmentations into homotopy classes.
- `homotopy.homotopy_class_counts(dga)` gives the number of homotopy classes with each linearized polynomial, without listing them, for the $\mathbb{Z}$-graded LCH DGA of a knot in $\mathbb{R}^3$.

These numbers of classes do not depend on the diagram, so they can tell two knots apart. The web app shows them on the [results page](web_app.md#what-the-results-page-shows) of a knot and compares them on [`/compare`](web_app.md#comparing-links). The knots `K9_46` and `K10_140_1` have the same linearized polynomial, but different numbers of classes:

```pycon
>>> from legendrian_links.algebra import homotopy
>>> from legendrian_links.data import LINKS
>>> for name in ('K9_46', 'K10_140_1'):
...     pd = ll.PlatDiagram(LINKS[name]['n_strands'], LINKS[name]['front_crossings'], lazy_lch=True)
...     pd.set_lch(coeff_mod=2)
...     print(pd.lch_dga.lin_poly_list, homotopy.homotopy_class_counts(pd.lch_dga), pd.ruling_polynomial(rho=0))
[q] {q: 2} {0: 2}
[q] {q: 1} {0: 1}
```

The [ruling polynomials](rulings.md) for rho = 0, 2 and 1, differ here too. Equal numbers of classes do not show that two knots are the same.

### The augmentation category

The augmentation category $`\mathcal{A}ug_+`$ of Ng, Rutherford, Shende, Sivek and Zaslow has the augmentations as its objects. Between two of them there is a complex $\mathrm{Hom}_+$ with differential $m_1$, and there are products $m_2$ and higher operations $m_k$. The category sees more than the homology of each augmentation on its own: also how the augmentations are related to each other. `algebra/aug_category.py` computes it for knots and links in $\mathbb{R}^3$ with one base point on each component ([arXiv:1502.04939](https://arxiv.org/abs/1502.04939), Propositions 4.14 and 4.26; [how it works, section 6.6](code_explanation/augmentation_category.md#66-the-augmentation-category)):

- `aug_category.isomorphism` gives an isomorphism between two augmentations, `isomorphism_classes` the isomorphism classes, and `automorphism_count` the number of automorphisms $`|\mathrm{Aut}\,\varepsilon|`$. For links the isomorphism classes are not the homotopy classes.
- `aug_category.isomorphism_class_size(base, e)` gives the number of augmentations isomorphic to `e`, for knots and links with $\mathbb{Z}$ gradings.
- `aug_category.hom_dimension_table(base, augmentations)` gives the dimensions of $H^*\mathrm{Hom}_+$ for all pairs, and `dimension_profiles` turns the table into one profile for each augmentation.
- `aug_category.composition(base, e_1, e_2, e_3, i, j)` gives the product of $`H^i\mathrm{Hom}_+(e_2, e_3)`$ and $`H^j\mathrm{Hom}_+(e_1, e_2)`$, with its `rank_profile()`, and `product_profile(base, e)` those profiles for the endomorphisms of `e`.
- `aug_invariants.distinguishing_value(pd_1, pd_2, grading_mod=0, max_classes=None)` looks for a value of the augmentation categories that tells two knots apart. `None` means only that the values it compares agree, not that the knots are isotopic. With `max_classes` it raises `TooManyElements` for a knot with more isomorphism classes of augmentations than this number. The page `/moves` of the web app [uses this function](web_app.md#comparing-links). `compare_legendrian_knots` can also prove that two knots are the same (see [Comparing Legendrian knots by their grids](comparing_knots.md)).

### Checking a count of augmentations

This count can be computed in three ways, from three independent parts of the code, so it is a good check of all of them.

- `rulings.nrss_check(pd)` checks Ng–Rutherford–Shende–Sivek's count for a knot ([arXiv:1511.06724](https://arxiv.org/abs/1511.06724), Theorem 1 and Corollary 2). Three numbers must agree over $\mathbb{F}_q$:
  - `cardinality`: the homotopy cardinality of the augmentation category, a sum over homotopy classes of $`q^{\dim LCH_2 - \dim LCH_3 + \cdots}/|\mathrm{Aut}\,\varepsilon|`$;
  - `from_count`: $`q^{(tb - \chi^*)/2}(q-1)^{-1}\#\mathrm{Aug}`$, from the number of augmentations;
  - `from_rulings`: $q^{tb/2} R(q^{1/2} - q^{-1/2})$, from the ruling polynomial $R$ in the normalization of that paper: a ruling counts as $z$ to the power #switches - #right cusps, so $R$ is [ours](rulings.md) divided by $z$ for a knot.

  `agrees()` is True when they do. For the trefoil over $\mathbb{Z}/3$ at `t = -1`, below: 10 $\mathbb{Z}$-graded augmentations, and all three numbers are 5.

```pycon
>>> import legendrian_links as ll
>>> from legendrian_links import rulings
>>> pd = ll.PlatDiagram(n_strands=4, front_crossings=[1, 1, 1], lazy_lch=True)
>>> pd.set_lch(coeff_mod=3)
>>> c = rulings.nrss_check(pd)
>>> pd.lch_dga.n_augs, c.cardinality.value, c.from_count, c.from_rulings, c.agrees()
(10, 5, 5, 5, True)
```

- `rulings.nrss_check_link(pd, maslov_shifts=None)` is the same check for a link in $\mathbb{R}^3$ with $l$ components, all with rotation number 0. It sums over isomorphism classes, takes the augmentations at every choice of units $t_j$, and has $(q-1)^{-l}$ in place of $(q-1)^{-1}$. For the Hopf link over $\mathbb{Z}/3$, with one component reversed, all three numbers are 7/4:

```pycon
>>> hopf = ll.PlatDiagram(n_strands=4, front_crossings=[1, 1], orientation_flips=[True, False], lazy_lch=True)
>>> hopf.set_lch(coeff_mod=3, lazy_augs=True, lazy_bilin=True)
>>> c = rulings.nrss_check_link(hopf)
>>> c.cardinality.value, c.agrees()
(7/4, True)
```

## Baues–Lemaire cylinder

The cylinder is a DGA that describes homotopies: an augmentation of the cylinder is two augmentations of the original DGA together with a homotopy between them.

The cylinder needs a DGA over $\mathbb{Z}/2$ (`coeff_mod=2`, the default), such as that of the (2, 5) torus knot. It uses the DGA, not the augmentations, so they need not be computed:

```pycon
>>> import legendrian_links as ll
>>> pd = ll.PlatDiagram(n_strands=4, front_crossings=[1, 1, 1, 1, 1])
>>> pd.set_lch(lazy_augs=True, lazy_bilin=True)
>>> cyl = pd.lch_dga.get_cylinder()
```

- Each generator `x` gets copies `xL` and `xR` in the same degree and `xH` one degree higher, with `d(xH) = xR - xL + ...` (see the docstring of `DGA.get_cylinder`).
- No Koszul signs are inserted, so $d^2 = 0$ holds only mod 2, and `get_cylinder` raises `NotImplementedError` when `coeff_mod` is not 2.
- Cylinder results from before December 2026 should be redone (see [Changes that affect old results](changes.md)).

## L-infinity operations

`l_infinity_plat.l_infinity_algebra(pd)` gives Ng's operations $\ell_1, \ell_2, \dots$ on the commutative Chekanov–Eliashberg algebra of a plat in $\mathbb{R}^3$ ([arXiv:2311.14614](https://arxiv.org/abs/2311.14614)). $\ell_1$ is the LCH differential, and $\ell_2$ induces a Poisson bracket on homology (his Corollary 3.7). For the trefoil:

```pycon
>>> from legendrian_links.l_infinity_plat import l_infinity_algebra
>>> a = l_infinity_algebra(ll.PlatDiagram(n_strands=4, front_crossings=[1, 1, 1]))
>>> q_1, q_2, q_5 = map(a.element, ("q_1", "q_2", "q_5"))
>>> print(a.to_string(a.l(q_5)))
1 + q_1 + q_3 + q_1 q_2 q_3
>>> print(a.to_string(a.l(q_1, q_2)))
-1 - q_1 q_2
```

- Chords and base points are numbered from 1: `q_k` is chord `{k}`, and `t_i` belongs to component i - 1.
- The signs differ from those of `set_lch`: `q_j` becomes `-q_j` for every chord of even degree.
- `algebra/l_infinity.py` also takes links given as data, with any number of base points ([how it works, section 5.5](code_explanation/contact_homology.md#55-ngs-l-infinity-operations)).
- 1-handles are refused.

`algebra/l_infinity_h0.py` computes the homology in degree 0, $H_0$, as a ring over $\mathbb{Q}$ with generators and relations, and Ng's Poisson bracket on it as a table:

```pycon
>>> from legendrian_links.algebra.l_infinity_h0 import DegreeZeroHomology
>>> h = DegreeZeroHomology(a)
>>> print(h.summary())
Removed pairs: none
Generators: new letter = its lift in the original letters
  q_1 = q_1
  q_2 = q_2
  q_3 = q_3
  t_1 = t_1
Relations, in the new letters:
  1 - t_1^-1 q_1 - t_1^-1 q_3 - t_1^-1 q_1 q_2 q_3 = 0
  1 + q_1 + q_3 + q_1 q_2 q_3 = 0
Brackets of the generators, in the new letters, before reducing modulo the relations:
  {q_1, q_2} = -1 - q_1 q_2
  {q_1, q_3} = q_1 q_3
  {q_2, q_3} = -1 - q_2 q_3
  every other bracket of two generators is 0
>>> print(h.algebra.to_string(h.normal_form(a.element("t_1 q_2"))))
-q_2
```

- It needs rotation number 0 on each component, and it removes pairs of chords until no chord of negative degree is left. If that fails it raises `H0Refused`. This is common, depends on the diagram, and does not show anything about the link.
- `check_map` checks whether given maps between two results are inverse isomorphisms of Poisson algebras ([how it works, section 5.6](code_explanation/contact_homology.md#56-the-poisson-bracket-on-h_0)).
