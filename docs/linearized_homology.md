# Linearized homology

[Documentation](README.md) · See also: [Augmentations](augmentations.md) · [Lagrangian cobordisms](cobordisms.md) · [Example](examples.md#1-are-these-two-legendrian-knots-different) · [How it works](code_explanation/linearized_homology.md#7-linearized-and-bilinearized-homology)

An [augmentation](augmentations.md) $\varepsilon$ makes the chords into a finite chain complex: in each term of a differential, all letters but one are replaced by their values under $\varepsilon$. Its homology is the **linearized homology**. The set of the Poincaré polynomials that all the augmentations give is an invariant of the Legendrian knot. (For a link, this holds once the Maslov potentials of the components are fixed.) With two augmentations, one for the letters to the left of the kept one and one for those to the right, it is the **bilinearized homology** of Bourgeois and Chantraine.

[Python interface](python.md) shows how to compute both with `set_all_bilin`. This page shows how to see the homology, how to count it for very many augmentations, how to find torsion over the integers, and how the spectral sequences of filtered complexes are written.

## Seeing the linearized homology

`linearized_pages.save_linearized_homology` writes the linearized homology of a plat in $\mathbb{R}^3$ over $\mathbb{F}_p$ to one HTML file. Here is the trefoil over $\mathbb{F}_2$:

```pycon
>>> import legendrian_links as ll
>>> from legendrian_links.linearized_pages import save_linearized_homology
>>> trefoil = ll.PlatDiagram(n_strands=4, front_crossings=[1, 1, 1])
>>> path = save_linearized_homology('trefoil_homology.html', trefoil, coeff_mod=2)
```

The page lists the $\mathbb{Z}$-graded augmentations, which are 0 on every chord of nonzero degree, by their Poincaré polynomials. Here there are five, with q + 2. For each one it shows the chords in columns by degree, with an arrow for each coefficient of the linearized differential that is not 0. A table names the terms of the differential that give it. Then one pair of chords after the other cancels, and the page says why and which arrows change. In the end only the homology is left, with a cycle for each chord that is left. Which chords are left depends on the order of cancelling, but not how many there are in each degree.

Chords are numbered from 1: first the crossings from the left, then the right cusps from the top. Every `t_j` is -1. The file works without a network. If it is there already, `save_linearized_homology` raises `FileExistsError`, unless you set `overwrite=True`. `linearized_pages.linearized_homology_page` takes the same arguments without the path and `overwrite`, and returns the page as text.

The web app shows this page for all augmentations at `/linearized`, and saves it as a file at `/export.linearized`. The [results page](web_app.md#what-the-results-page-shows) links to both beside the linearized polynomials of LCH mod p.

You can also give one augmentation, as `{number of a chord: value}`. A chord that you leave out has the value 0:

```pycon
>>> path = save_linearized_homology('one.html', trefoil, coeff_mod=3, augmentation={3: 1})
```

- **Two limits.** The page shows the first `per_polynomial=10` augmentations for each polynomial, and says how many there are. Every polynomial is there. A plat with more than `max_augmentations=10_000` augmentations raises `SweepLimitError` with their number. For such a plat, give one augmentation or a larger limit.
- **What is refused.** 1-handles, a rotation number that is not 0, a `coeff_mod` that is not a prime, and values that are not an augmentation raise `ValueError`. A front that is too large to count its augmentations or to compute its differential raises `SweepLimitError`. This error is a `ValueError` too, so code that catches `ValueError` also catches it. If a plat has no $\mathbb{Z}$-graded augmentation, the page shows the front and says so.
- **In the web app** the two limits have their defaults, and the [time and memory limits](web_limits.md#server-limits) of the server hold too. If a limit stops the page, this does not mean that there are no augmentations. In Python you can set a larger `max_augmentations`.
- **Links.** The result depends on the Maslov potentials of the components. `maslov_shifts` shifts them, and the page names the shifts. Over $\mathbb{F}_p$ with p > 2, the `maslov_shifts` have to differ by even numbers, and other units `t_j` can have other augmentations, which the page does not show.
- **What is checked.** Before the page is written, the complex, each step, the cycles and the polynomials are checked again with code that the cancelling does not use. The number of augmentations is counted by a second method. If something is wrong, `save_linearized_homology` raises `RuntimeError` and writes nothing.

## Counting linearized homology without expanding augmentations

`DGA.linearized_poincare_counts()` counts linearized homology over $\mathbb{Z}/2$ without expanding the compressed augmentations.

- **Output:** a dict from Poincaré polynomial to number of augmentations. The polynomials are those of `bilin_poincare_poly(aug, aug)`, and the counts add up to `n_augs`.
- **Speed:** it handles 64 augmentations per machine word and skips free generators absent from the linearized differential, so billions of augmentations take seconds to minutes (`algebra/bitsliced.py`).
- **From a table:** the list of [the sweep](augmentations.md#listing-augmentations-by-a-sweep) is read directly, 64 rows per machine word.
- **Only $\mathbb{Z}/2$** for now, since it stores one bit per augmentation. $\mathbb{Z}/p$ is on the [to do list](to_do.md).
- For its use on a large atlas, see [Results](results.md#petkovaschwartz-atlas).

### Cancelling generators first

`linearized_poincare_counts(destabilize=True)` gives the same dict, and is often much faster for a large DGA. It first makes the DGA smaller with `DGA.destabilized()`, which cancels pairs of generators (Chekanov's destabilization):

```pycon
>>> import legendrian_links as ll
>>> pd = ll.PlatDiagram(n_strands=6, front_crossings=[1, 2, 3, 4, 2, 4, 3, 3, 2, 4, 0, 2, 4, 3, 2, 2, 2, 1])
>>> pd.set_lch(lazy_augs=True, lazy_bilin=True)
>>> dga = pd.lch_dga_with_shifts(grading_mod=1, lazy_augs=True)
>>> small = dga.destabilized()
>>> len(dga.gradings), len(small.dga.gradings), small.multiplier, small.count_augmentations()
(21, 17, 4, 20992)
>>> dga.linearized_poincare_counts(destabilize=True)
{5: 15872, 9: 5120}
```

Here two pairs cancel, so 17 of the 21 generators are left. The whole DGA has 4 times as many augmentations as the smaller one.

- **What `destabilized()` returns:** `dga` is the smaller DGA, and `pairs` has the pairs in the order in which they were cancelled. `count_augmentations()` is the number of augmentations of the whole DGA: `multiplier` times that of the smaller one. The result is computed once.
- **Coefficients:** the counts of linearized homology are over $\mathbb{Z}/2$ only, with or without the option. `count_augmentations()` works over $\mathbb{F}_p$ for every prime p.
- **Only counts:** the augmentations of the smaller DGA are not a list of those of the whole DGA. The list, bilinearized homology and homotopy classes still need the whole DGA.
- **What is refused:** `ValueError` for
  - a `coeff_mod` that is 0 or not a prime;
  - a commutative DGA, such as the [PDA](planar_diagram_algebra.md) by default;
  - 1-handles;
  - a DGA over $\mathbb{Z}/2$ in which the square of the differential is not 0;
  - a grading that the differential does not respect once the `t_j` have their values, as for `grading_mod=0` when the rotation number is not 0.

[How it works](code_explanation/linearized_homology.md#cancelling-generators-of-the-dga-first) says why the counts are right.

## Torsion over the integers

For a Legendrian knot in $\mathbb{R}^3$ with rotation number 0, `algebra/integral.py` computes the linearized and bilinearized homology over $\mathbb{Z}$, where it can have torsion ([how it works, section 7.5](code_explanation/linearized_homology.md#75-homology-over-the-integers-and-its-torsion)). An example is the knot $m(8_{21})$ of [Lipshitz and Ng](https://arxiv.org/abs/2308.13482) (arXiv:2308.13482v2, Section 2.2.1). For $n \neq 0$, their augmentation $\varepsilon_n$ has the homology $\mathbb{Z}$ in degree 1, $\mathbb{Z}^2 \oplus \mathbb{Z}/n$ in degree 0 and $\mathbb{Z}/n$ in degree $-1$. Here is $n = 3$:

```pycon
>>> import legendrian_links as ll
>>> from legendrian_links.algebra.integral import integral_augmentations
>>> pd = ll.PlatDiagram(n_strands=6, front_crossings=[1, 3, 2, 2, 1, 3, 1, 3], lazy_disks=True)
>>> pd.set_lch(coeff_mod=0, lazy_augs=True, lazy_bilin=True)
>>> dga = pd.lch_dga
>>> chords = dga.get_generators_by_grading(0)
>>> chords
[{1}, {2}, {5}, {6}, {7}, {8}]
>>> e_3 = dict(zip(chords, [3, 0, -1, 0, 1, -1]))
>>> dga.is_augmentation(e_3)
True
>>> dga.integral_homology(e_3)
{1: Z, 0: Z^2 + Z/3, -1: Z/3}
>>> found = integral_augmentations(dga, bound=3)
>>> found.complete, e_3 in found.augmentations
(True, True)
```

- `DGA.is_augmentation(values)` checks whether given values are an augmentation, over $\mathbb{Z}$ or $\mathbb{Z}/p$. Chords that are left out have the value 0.
- `DGA.integral_homology(e_1, e_2)` gives the bilinearized homology as a group in each degree, with `e_1` for the letters on the left and `e_2` for those on the right. With one augmentation it gives the linearized homology. Degrees where the group is 0 are left out. Values that are not an augmentation raise `ValueError`.
- `integral.integral_augmentations(dga, bound)` lists the integer augmentations with all values between `-bound` and `bound`. A knot can have infinitely many integer augmentations, so the list is complete only for this bound, and only if `complete` is True. Otherwise `stopped_by` names the limit that ended the search (`max_augmentations` or `max_steps`). An empty list does not show that there are none.
- The collection of the homologies over all integer augmentations is an invariant of the knot. The list for one bound is not: it depends on the diagram.
- Finding no torsion in this list says nothing about the knot, since the list for one bound can leave augmentations out. `DGA.proves_no_torsion` can prove that there is none.
- `DGA.proves_no_torsion()` tests all integer augmentations at once ([how it works](code_explanation/linearized_homology.md#proving-that-there-is-no-torsion)). The proof behind it has not been verified by a person. Its `status` is one of
    - `'proved'`: for every integer augmentation, the linearized homology has no torsion. This does not say that there is an integer augmentation. It does not cover the bilinearized homology of two different augmentations, which can still have torsion.
    - `'no integer augmentations'`: the knot has none.
    - `'not decided'`: the test failed or reached its `time_limit`, by default 60 seconds. This shows nothing about the knot, and it does not say that there is torsion.

  The result counts as true only for `'proved'`, so `False` does not mean torsion. By default the test uses a theorem from a preprint to leave out the degrees $k \geq 0$. With `all_degrees=True` it tests every degree and does not use the theorem.

```pycon
>>> dga.proves_no_torsion().status    # m(8_21), which has torsion
'not decided'
>>> trefoil = ll.PlatDiagram(n_strands=4, front_crossings=[1, 1, 1], lazy_disks=True)
>>> trefoil.set_lch(coeff_mod=0, lazy_augs=True, lazy_bilin=True)
>>> trefoil.lch_dga.proves_no_torsion(all_degrees=True).status
'proved'
```

**Limits.** This is for knots in $\mathbb{R}^3$ with rotation number 0. Links, diagrams with 1-handles, other rotation numbers and gradings mod $m$ raise `ValueError`. It does not decide whether two integer augmentations are homotopic.

## Poincaré polynomials and spectral sequences

`ChainComplex` and `SpectralSequence` have `poincare_poly()` methods, which `DGA` uses for (bi)linearized homologies. For a plain chain complex, `DGA` finds the same ranks without sympy matrices: `DGA.bilin_poincare_poly` for one pair of augmentations, by sparse integer elimination, and `DGA.set_all_bilin` for all pairs, many at a time with NumPy (`algebra/bilinearized.py`).

With `coeff_mod=0`, both count dimensions over $\mathbb{Q}$ with exact arithmetic. `ChainComplex` takes fractions as coefficients. `SpectralSequence` takes only integers, and raises `ValueError` for others.

**Chain complexes:**

```math
P(q) = \sum_k \dim(H_k)\, q^k.
```

**Spectral sequences:**

$$P^{spec}(r, p, q) = \sum \dim\left(E^{page}_{filt, deg}\right) r^{page - 1} p^{filt} q^{deg}$$

where

- `page >= 1` is the page number;
- `filt` is the filtration level of a generator (`filtration_levels` below), so here $p$ marks the filtration, not the prime of `coeff_mod`;
- `deg` is the homological degree.

Page 1 is the homology of the part of the differential that preserves the filtration. The differential on page `page` lowers the filtration by `page`:

$$E^{page}_{filt, deg} \longrightarrow E^{page}_{filt - page, deg-1}.$$

This is the usual convention for an increasing filtration, except that the second index is the total degree. In Serre's indexing, $E_{p,q}$ has $q = \mathrm{deg} - \mathrm{filt}$, and $d_r$ maps $E^r_{p,q}$ to $E^r_{p-r,q+r-1}$. Pages are computed up to the length of the filtration, so the coefficient of the last power of `r` is the homology of the whole complex.

### Example: the Morse homology of a heart-shaped sphere

`SpectralSequence` takes filtered, $\mathbb{Z}$-graded chain complexes (`grading_mod = 0`). Here it is the Morse complex of a heart-shaped sphere. In the picture, dots are critical points and thick lines are Morse trajectories (the dotted one runs on the back). The thin closed curve is the sphere's outline, and the horizontal lines separate the filtration levels p = 1 to 4, labeled on the left.

<img src="figures/heart_sphere.svg" width="60%" alt="A heart-shaped sphere with four critical points, one in each filtration level: w (p = 4, degree 2), x (p = 3, degree 2), y (p = 2, degree 1) and z (p = 1, degree 0). Thick lines are the Morse trajectories, one from w to y, one from x to y and two from y to z (one on the back, dotted); a thin curve is the outline, and horizontal lines separate the levels p = 1 to 4">

```python
import sympy
from legendrian_links import algebra

w, x, y, z = sympy.symbols('w,x,y,z')
gradings = {w: 2, x: 2, y: 1, z: 0}
differentials = {
    w: algebra.Differential(y, coeff_mod=2),
    x: algebra.Differential(y, coeff_mod=2),
    y: algebra.Differential(0, coeff_mod=2),
    z: algebra.Differential(0, coeff_mod=2)}
filtration_levels = {w: 4, x: 3, y: 2, z: 1}
specseq = algebra.SpectralSequence(
    gradings=gradings, differentials=differentials, filtration_levels=filtration_levels, coeff_mod=2)
p_poly = specseq.poincare_poly()
```

You can verify the result by hand, page by page:

![The pages of the heart-shaped sphere's spectral sequence, generators placed by filtration p across and degree q up. E1, the terms without r: all four generators, p + p²q + p³q² + p⁴q², and d1 maps x to y. E2, the coefficient of r: z and the class w + x remain, p + p⁴q²; d2 from w + x would land on y, which is gone, so it is zero. E3 = E4, the coefficients of r² and r³: still p + p⁴q², the homology 1 + q² of the sphere](figures/heart_spectral_sequence.svg)

*The pages E1, E2 and E3 = E4 = E∞. The class at filtration 4 is the class of w, which `representatives()` gives as w + x.*

```python
p, q, r = sympy.symbols('p q r')
assert sympy.expand(p_poly - (p + (q * p**2) + (p**3 + p**4)*q**2 + (r + r**2 + r**3)*(p + (p**4)*(q**2)))) == 0
```

`specseq.representatives()` gives chains whose classes form a basis of each page. At `(k, filt, deg)` it lists chains `{generator: coefficient}`, one per unit of the coefficient of `r**k * p**filt * q**deg`. Here:

- `(3, 4, 2)` gives `[{w: 1, x: 1}]`, the class of the sphere;
- `(0, 2, 1)` gives `[{y: 1}]`, which the page-1 differential $d_1 x = y$ kills, so it is gone from page 2 (k = 1).

`DGA.bilin_spectral_representatives(aug_1, aug_2)` does the same for a bilinearized complex.
