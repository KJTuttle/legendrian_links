# Lagrangian cobordisms between Legendrian knots

[Documentation](README.md) · See also: [Linearized homology](linearized_homology.md) · [How it works](code_explanation/linearized_homology.md#74-obstructions-to-lagrangian-cobordisms)

`cobordisms.cobordism_test(bottom, top)` looks for a published reason why there is no exact Lagrangian cobordism from the Legendrian knot `bottom` up to the Legendrian knot `top`. A cobordism is here a surface in the symplectization of $\mathbb{R}^3$ that is exact Lagrangian, connected and orientable, has Maslov number 0, and is a cylinder over `bottom` far down and over `top` far up. Both knots are plats in $\mathbb{R}^3$ with rotation number 0.

- **If it finds a reason,** there is no such cobordism, by the theorem behind the test.
- **If it finds none,** that says nothing: it does not mean that a cobordism exists.
- **The order of the knots matters.** A cobordism from one knot up to another need not give one in the other direction.

Two examples from Pan's paper ([arXiv:1606.05884v2](https://arxiv.org/abs/1606.05884v2)). There is no cobordism from $6_1$ up to $4_1$ (Proposition 5.7):

```python
>>> from legendrian_links import PlatDiagram
>>> from legendrian_links.cobordisms import cobordism_test
>>> knot_6_1 = PlatDiagram(4, [1, 2, 2, 0, 0, 0, 0, 1, 1])
>>> knot_4_1 = PlatDiagram(4, [1, 2, 2, 0, 0, 1, 1])
>>> result = cobordism_test(knot_6_1, knot_4_1)
>>> result.obstruction.name, result.genus, result.p, result.homology, result.class_counts
('HOMOLOGY', 1, 2, {-1: 2, 1: 3}, (1, 0))
```

A cobordism would have genus 1. Over $\mathbb{F}_2$, $6_1$ has one class of augmentations with linearized homology of dimension 2 in degree -1 and 3 in degree 1. $4_1$ would need a class with the same dimensions and 2 more in degree 0, and it has none.

There is a cobordism from the unknot up to $m(9_{46})$, but none back (proof of Theorem 5.19). This knot is `K9_46` in `links.json` and in the web app:

```python
>>> unknot = PlatDiagram(2, [])
>>> m9_46 = PlatDiagram(8, [1, 3, 5, 2, 4, 2, 3, 4, 4, 5, 1, 2, 3, 0, 1])
>>> result = cobordism_test(m9_46, unknot)
>>> result.obstruction.name, result.q
('RULINGS', 2)
>>> print(cobordism_test(unknot, m9_46).obstruction)
None
```

Each test checks a condition that holds whenever there is such a cobordism. If the condition fails, that is the reason. The tests run in this order, and the first one that finds a reason ends the function:

1. **`TB`**: $tb$ of the top knot is at least $tb$ of the bottom knot. Half the difference is the genus $g$ of a cobordism.
2. **`ALEXANDER`**, only for $g = 0$: the product of the Alexander polynomials is $f(t) f(1/t)$ up to a sign and a power of $t$, as for concordant knots.
3. **`RULINGS`**: an inequality between the graded ruling polynomials, for every prime power $q$.
4. **`HOMOLOGY`**: the top knot has enough homotopy classes of augmentations over $\mathbb{F}_p$ with each linearized homology that is needed.
5. **`PAIRS`**: for every two classes of the bottom knot, the top knot has two classes with matching dimensions of $H^* \mathrm{Hom}_+$.

`HOMOLOGY` and `PAIRS` use the field $\mathbb{F}_p$ for each $p$ in `primes`, by default only $p = 2$. They are skipped if either knot has more than `max_augmentations=20_000` augmentations, and `PAIRS` also if either knot has more than `max_classes=100` classes. `result.tested` lists the tests that were done, and `result.skipped` those that a limit left out, with the reason. The [code explanation](code_explanation/linearized_homology.md#74-obstructions-to-lagrangian-cobordisms) has the theorems and their sources.
