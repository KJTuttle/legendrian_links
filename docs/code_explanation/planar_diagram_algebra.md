# The planar diagram algebra and spectral sequences

[Documentation](../README.md) · [How the code works](../code_explanation.md) · Previous: [Linearized homology](linearized_homology.md) · Next: [Contact homology after surgery](surgery.md)

This page builds on [diagrams, gradings and disks](diagrams.md) and uses [augmentations](augmentations.md) and [linearized homology](linearized_homology.md). Papers that the text names without a link are in the [references](reference.md#15-references).

- [9. The planar diagram algebra (RSFT in the code)](#9-the-planar-diagram-algebra-rsft-in-the-code)
    - [9.1 What "RSFT" means in this code](#91-what-rsft-means-in-this-code)
    - [9.2 Generators: admissible cyclic words](#92-generators-admissible-cyclic-words)
    - [9.3 The differential: inscribing disks into PD(w)](#93-the-differential-inscribing-disks-into-pdw)
    - [9.4 How the code computes the differential](#94-how-the-code-computes-the-differential)
    - [9.5 Which algebra?](#95-which-algebra)
    - [9.6 Example: the polyfillable link](#96-example-the-polyfillable-link)
- [10. Filtrations and spectral sequences](#10-filtrations-and-spectral-sequences)
    - [10.1 Why a spectral sequence](#101-why-a-spectral-sequence)
    - [10.2 The convention](#102-the-convention)
    - [10.3 How the code computes the pages](#103-how-the-code-computes-the-pages)

The examples on this page share one Python session. It starts with these lines, which also switch off the log
messages:

```pycon
>>> import logging
>>> logging.disable(logging.CRITICAL)
>>> import sympy
>>> import legendrian_links as ll

```

## 9. The planar diagram algebra (RSFT in the code)

### 9.1 What "RSFT" means in this code

The code's `rsft.py` and `pda.py` compute the *planar diagram algebra* (PDA) of
[Avdek, *A filtered generalization of the Chekanov–Eliashberg algebra*](https://arxiv.org/abs/2205.13031). It is
called RSFT in the code and the web app because it comes from rational symplectic field theory. It is not Ng's
Legendrian rational SFT ([arXiv:0806.4598](https://arxiv.org/abs/0806.4598)), which is a different theory with
generators $`p_i, q_i`$ for each chord.

For a link with several components, LCH counts disks with one positive corner. The PDA also counts disks with
two positive corners, which carry information about how the components interact. To do that, its generators are
words of chords that go around several components.

### 9.2 Generators: admissible cyclic words

Write $`\mathrm{bottom}(k)`$ and $`\mathrm{top}(k)`$ for the components where the chord $`k`$ starts and ends. A cyclic word of chords
$`w = k_0 k_1 \cdots k_{l-1}`$ is *admissible* when

- it is **composable**: $`\mathrm{top}(k_i) = \mathrm{bottom}(k_{i+1})`$ for every $`i`$, with indices mod $`l`$ (so the word closes up), and
- its **top components are distinct**: each component appears as a `top` at most once.

So a word goes from component to component along chords and comes back to where it started, visiting each component
at most once.

- Its length is at most the number of components.
- A word of length 1 is a pure chord.
- Rotations of a word count as different generators. ("Cyclic" here only says that the word closes up. The
  `'cyclic'` algebra of section 9.5 is a different thing: there a word is also identified with its rotations.)

**Building the words.** The code builds these words in `RSFTMixin._set_composable_admissible_words`. It starts with
the words of length 1 and builds the words of length $`n`$ from those of length $`n - 1`$, adding a chord at the end
when it is composable with the last letter and the result is still admissible. The cyclic words are the ones whose
last letter is also composable with the first (`_set_rsft_generators`).

**Grading.** The degree of a word is

```math
\vert w \vert = \sum_i \bigl(\mu(\text{top of } k_i) - \mu(\text{bottom of } k_i)\bigr) + l - 1,
```

with $`\mu`$ the Maslov potential, which is Avdek's formula in the code's conventions (`rsft_word_grading`).

- It is in $`\mathbb{Z}`$ when every rotation number is 0. Otherwise the potential jumps at the base points, and the
  degree is only defined modulo $`2\gcd(\mathrm{rot})`$.
- With `rsft_h1_coefficients=True`, the code uses coefficients in $`\mathbb{F}[H_1]`$, with one variable $`T_j`$ of
  degree $`-2\,\mathrm{rot}_j`$ for each component (counted at the same base points as the $`t_j`$ of LCH), and the
  grading is in $`\mathbb{Z}`$ again.
- With 1-handles, `set_rsft` raises `NotImplementedError`: no published construction defines the PDA for links in
  $`\#^k(S^1 \times S^2)`$ ([section 14](reference.md#14-known-limitations-and-open-questions)).

**Filtration.** The *filtration level* of a word is its length. Section 10 explains what it is used for.

#### Partitions into blocks

Avdek's theory allows any partition of the link into groups of components, its *blocks*. The default partition
separates every component, which is the setting described above.

- `PlatDiagram(rsft_partition=[[0, 1], [2]])`, or `set_rsft(partition=...)`, groups components into blocks.
- Then "component" in this section means block: a word visits each block at most once, and the arcs of $`PD(w)`$,
  the polygon of section 9.3, are labeled by blocks (`pda.top` and `pda.bottom` take the block of each component).
- With the whole link in one block, every word is a single chord and only disks with one positive corner inscribe,
  so the algebra is the LCH DGA mod 2:

```pycon
>>> one_block = ll.PlatDiagram(n_strands=6, front_crossings=[3, 1, 2, 2, 1, 3, 3], rsft_partition=[[0, 1]])
>>> one_block.set_rsft()
>>> one_block.set_lch()
>>> sorted(map(str, one_block.rsft_dga.lin_poly_list)) == sorted(map(str, one_block.lch_dga.lin_poly_list))
True

```

The legacy method, an older way of computing the differential that is kept for comparison (`rsft_method='legacy'`,
[section 12.1](architecture.md#121-the-modules)), does not take partitions.

### 9.3 The differential: inscribing disks into PD(w)

Each word $`w`$ has a *planar diagram* $`PD(w)`$: a polygon with one vertex for each letter, in cyclic order. The edge
from $`k_i`$ to $`k_{i+1}`$ is labeled by the component $`\mathrm{top}(k_i) = \mathrm{bottom}(k_{i+1})`$. Since the top components are
distinct, each component labels at most one edge.

A disk contributes to $`\partial w`$ when it *inscribes* into $`PD(w)`$ (Avdek, section 3). Going around the disk
counterclockwise, starting at a positive corner:

- each boundary arc of the disk must lie on the edge of $`PD(w)`$ with the same component label;
- each positive corner must be a letter of $`w`$, and the positive corners must be met in their order around $`PD(w)`$;
- each negative corner $`c`$ cuts off a region of $`PD(w)`$: the disk's boundary goes from the edge labeled $`\mathrm{top}(c)`$,
  across $`c`$, to the edge labeled $`\mathrm{bottom}(c)`$, skipping the vertices of $`PD(w)`$ in between;
- going once around the disk goes once around $`PD(w)`$.

The letters of $`w`$ need not all be positive corners. In the polyfillable link of section 9.6, the disk with one
positive corner at `{5}` and negative corners at `{4}` and `{1}` inscribes into `{2,5}`, where `{4}` skips the vertex
`{2}`. This gives the term $`\{2,4\}\{1\}`$ of $`\partial\{2,5\}`$.

![Left: the polyfillable link's resolved diagram, components 0 in blue and 1 in orange, with the disk shaded that has its positive corner at {5} and negative corners at {1} and {4}. Right: PD({2,5}), a two-gon with vertices {2} and {5}, its upper edge labeled 1 and its lower edge labeled 0. The cut of {1} takes a small region with no vertex off edge 1, and the cut of {4} runs from edge 1 to edge 0 and takes off the region holding the vertex {2}. The output words are {2,4} and {1}, the term {2,4}{1} of the differential of {2,5}](../figures/polyfillable_inscription.svg)

*Left: the disk on the diagram. Right: its inscription into $`PD(\{2,5\})`$. The region cut off by `{4}` holds the
vertex `{2}`, which is a letter of the word but not a corner of the disk, so its output word is `{2,4}`. The region
cut off by `{1}` holds no vertex, so its output word is `{1}`.*

**Output words.** Each region cut off by a negative corner gives an output word: the negative chord followed by the
vertices it skips. The disk contributes the product of these words. If the disk has no negative corners, it
contributes 1.

**Order of the factors.** The order follows Avdek's rule (Definition 3.4), implemented in `order_output_words`:

1. go around $`PD(w)`$ from $`k_0`$;
2. start each output word at its first letter in this traversal;
3. multiply the words in the order of their starting letters.

In this traversal, a negative corner $`c`$ sits on the edge labeled $`\mathrm{top}(c)`$, from $`k_i`$ to $`k_{i+1}`$: it
comes after $`k_i`$, the last vertex the disk's boundary passed, and before the vertices it skips (if any). So an
output word starts with its negative chord, unless it contains $`k_0`$, and then it starts at $`k_0`$. Section 9.4
works through one example.

**Knots.** For a knot, every admissible word is a single chord, and inscribing a disk into $`PD(k)`$ just reads off
its negative corners. So for a knot, the PDA is the Chekanov–Eliashberg DGA mod 2. The new information comes from
links.

The simplest example is the Hopf link (which is also the 2-copy of the unknot, [section 2.5](diagrams.md#25-n-copies)). It has seven disks, and
one of them, `[('l', 1), ('r', 2)]`, has two positive corners and no negative ones:

```pycon
>>> hopf_rsft = ll.PlatDiagram(n_strands=4, front_crossings=[1, 1], rsft_algebra='tensor')    # words do not commute (9.5)
>>> [[(dc.corner, dc.chord.x) for dc in d.disk_corners] for d in hopf_rsft.disks]
[[('r', 3)], [('d', 1), ('d', 2), ('r', 3)], [('r', 4)], [('r', 4), ('u', 2), ('u', 1)], [('l', 1), ('r', 2)], [('l', 3)], [('l', 4)]]
>>> hopf_rsft.set_rsft()
>>> r = hopf_rsft.rsft_dga
>>> for g, d in r.differentials.items():
...     print(g, r.gradings[g], r.filtration_levels[g], '->', d)
{3} 1 1 -> 0
{4} 1 1 -> 0
{1,2} 1 2 -> 1
{2,1} 1 2 -> 1
>>> r.n_augs
0

```

Each line shows the word, its degree, its filtration level and its differential.

- **Words of length 1.** The words `{3}` and `{4}` are the pure chords. Their LCH differentials
  $`1 + 1/t + \{1\}\{2\}/t`$ vanish here. Mod 2, and without $`t`$, the two unknot disks cancel. The third disk cannot
  inscribe, because its negative corners need an edge of $`PD(w)`$ labeled by the other component, which a word of
  length 1 does not have.
- **Words of length 2.** The words `{1,2}` and `{2,1}` go from one component to the other and back. The disk with
  positive corners at `{1}` and `{2}` inscribes into both of them, with no regions, so
  $`\partial\{1,2\} = \partial\{2,1\} = 1`$.

Since `1` is a boundary, the PDA of the Hopf link has no augmentations, while its LCH DGA has one.

![The Hopf link disk with two positive corners](../figures/hopf_rsft_disk.svg)

*The disk `[('l', 1), ('r', 2)]`. It starts at `{1}`, ends at `{2}`, and has no negative corners. LCH ignores it,
but it gives the term $`1`$ in $`\partial\{1,2\}`$ and $`\partial\{2,1\}`$.*

### 9.4 How the code computes the differential

`pda.differential(words, disks)` computes $`\partial`$ in the tensor algebra, mod 2.

1. It makes an index from each chord to the words that contain it.
2. For each disk, it takes its first positive corner, looks up the words that contain that chord, and tries to
   inscribe the disk into each of them (`pda.inscribe`).
3. The inscription walks once around the disk's corners, keeping track of which edge of $`PD(w)`$ the boundary is on
   and how many vertices it has passed. It gives up as soon as a rule fails.
4. Terms are collected in sets with symmetric difference, so a term found twice cancels, as it should mod 2.

Here is one inscription in detail, in the 3-copy of the unknot. Its chords join three components, and the word
`{3,6,5}` goes around all three:

```pycon
>>> from legendrian_links import pda
>>> u3 = ll.PlatDiagram(n_strands=2, front_crossings=[], n_copy=3, rsft_algebra='tensor')
>>> [(c.x, c.bottom_line_segment.knot_label, c.top_line_segment.knot_label) for c in u3.chords]
[(1, 1, 0), (2, 2, 1), (3, 2, 0), (4, 0, 2), (5, 1, 2), (6, 0, 1), (7, 0, 0), (8, 1, 1), (9, 2, 2)]
>>> w = tuple(u3.get_chord_from_x(x) for x in (3, 6, 5))
>>> for d in u3.disks:
...     corners = [(dc.chord, dc.pos_neg) for dc in d.disk_corners]
...     if pda.inscribe(w, corners) is not None:
...         print([(dc.corner, dc.chord.x) for dc in d.disk_corners], '->', pda.disk_term(w, corners))
[('d', 2), ('d', 4), ('r', 6)] -> ((3, 4), (2, 5))
[('r', 5), ('u', 4), ('u', 1)] -> ((3, 4), (1, 6))
[('d', 2), ('r', 3), ('u', 1)] -> ((1, 6), (2, 5))

```

The edges of $`PD(w)`$ are labeled 0 (from `{3}` to `{6}`), 1 (from `{6}` to `{5}`) and 2 (from `{5}` back to
`{3}`). Follow the first disk around its boundary:

1. Its positive corner is at `{6}`, a letter of $`w`$, and its boundary leaves it along edge 1.
2. The chord `{2}` goes from component 2 up to component 1. So at the negative corner `{2}` the boundary jumps from
   edge 1 to edge 2, skipping the vertex `{5}`: the output word is `{2,5}`.
3. The chord `{4}` goes from component 0 up to component 2. So at the negative corner `{4}` the boundary jumps from
   edge 2 to edge 0, skipping the vertex `{3}`, which gives the cyclic word `{4,3}`.
4. The boundary comes back to `{6}` along edge 0, having gone once around.

Now order the output words. `{4,3}` contains $`k_0 = \{3\}`$, so it is written starting there, as `{3,4}`. `{2,5}`
does not contain $`k_0`$, so it starts with its negative chord. Ordered by starting letter, the term is `{3,4}{2,5}`.

![The disk on the diagram, and its inscription into PD(w)](../figures/unknot3_inscription.svg)

*Left: the disk with corners `('d', 2)`, `('d', 4)`, `('r', 6)` in the 3-copy of the unknot: its positive corner is
at `{6}` and its negative corners at `{2}` and `{4}`. Right: $`PD(w)`$, a triangle whose edges are labeled by
components; each edge has the color of its component on the left. Each negative corner cuts off a corner of the
triangle, and the letters it cuts off, with the negative chord, make an output word.*

In the tensor algebra, the differential of `{3,6,5}` is the sum of the three terms, with their factors in this order:

```pycon
>>> u3.set_rsft(lazy_augs=True, lazy_bilin=True)
>>> u3.rsft_dga.differentials[u3.get_rsft_generator_from_word(w).symbol]
{1,6}*{2,5} + {3,4}*{1,6} + {3,4}*{2,5}

```

### 9.5 Which algebra?

Avdek defines the PDA as the tensor algebra $`T(V)`$ on the words, and also its graded commutative and cyclic
quotients $`PDA^{\mathrm{com}}`$ and $`PDA^{\mathrm{cyc}}`$ ([arXiv:2205.13031](https://arxiv.org/abs/2205.13031) v5,
section 1.2). The code computes the differential in $`T(V)`$ and then projects it with
`pda.to_algebra`, according to the `rsft_algebra` argument:

- `'tensor'`: words do not commute.
- `'commutative'` (the default): words commute. Mod 2 this just sorts the factors of each monomial.
- `'cyclic'`: words commute, and a word is identified with its rotations.

> **Open problem.** In the tensor algebra, $`\partial^2 = 0`$ fails with the code's current ordering of output words.
> Whether some other ordering, or a different reading of Avdek's definition, makes it hold is open; so is the choice
> of algebra.

What is known:

- In the tensor algebra $`\partial^2 \neq 0`$ for the 2-copy of the Hopf link, the 2-copy of the trefoil and the link
  `poly_double_trefoil` in `links.json` (a polyfillable link made of two trefoils, on 8 strands).
- In each case the leftover terms are the same products in different orders, so they cancel when words commute.
  $`\partial^2 = 0`$ holds in the commutative and cyclic algebras on the links of the tests.

The commutative algebra is the default so that augmentations and linearized homology are well defined in the
meantime:

```pycon
>>> hopf2_tensor = ll.PlatDiagram(n_strands=4, front_crossings=[1, 1], n_copy=2, rsft_algebra='tensor')
>>> hopf2_tensor.set_rsft(lazy_augs=True, lazy_bilin=True)
>>> hopf2_tensor.rsft_dga.check_d_squared()
[{6,11,10,12}, {10,12,6,11}, {11,10,12,6}, {12,6,11,10}]
>>> hopf2 = ll.PlatDiagram(n_strands=4, front_crossings=[1, 1], n_copy=2)
>>> hopf2.set_rsft(lazy_augs=True, lazy_bilin=True)
>>> hopf2.rsft_dga.check_d_squared()
[]

```

The failures are pinned by tests in `tests/test_rsft.py`, so a fix will show up as a test that unexpectedly passes.
`DGA.set_all_bilin` checks $`d^2 = 0`$ for each (bi)linearized complex. On `poly_double_trefoil` in the tensor
algebra, the linearized complexes still have $`d^2 = 0`$, but for 3,504 of the 7,056 ordered pairs of augmentations
the bilinearized differential does not, and the polynomials computed for them (some with negative coefficients) are
not homology. The code still computes them, logs a warning and lists the pairs in `bilin_d_squared_failures`.

**One more consequence of the choice.** In the commutative and cyclic algebras, bilinearized homology with two
different augmentations is not well defined. It puts $`\varepsilon_1`$ on the letters to the left of the kept letter
and $`\varepsilon_2`$ on those to the right, an order that the commutative quotient forgets. So in those algebras the
code computes only linearized homology.

### 9.6 Example: the polyfillable link

The 2-component link `PlatDiagram(n_strands=6, front_crossings=[3, 1, 2, 2, 1, 3, 3])` is the *polyfillable* link of
the [screenshot of the web app](../web_app.md#example-a-polyfillable-link-with-the-planar-diagram-algebra), which Avdek also computes (section 6.5 of his paper). Its diagram has 28 disks, and 11 of
them have two positive corners:

![The polyfillable link: its front, front_crossings = [3, 1, 2, 2, 1, 3, 3], with numbered strands, and its resolved diagram, with chords {1} to {10}, the two components in blue and orange in both panels, and the base points t0 and t1](../figures/polyfillable.svg)

```pycon
>>> poly = ll.PlatDiagram(n_strands=6, front_crossings=[3, 1, 2, 2, 1, 3, 3])
>>> [(k['tb'], k['rot']) for k in poly.knots], len(poly.chords), len(poly.disks)
([(-1, 0), (1, 0)], 10, 28)
>>> sum(d.is_lch() for d in poly.disks), [len(d.pos_corners) for d in poly.disks].count(2)
(17, 11)
>>> poly.set_rsft()
>>> rp = poly.rsft_dga
>>> for g, d in rp.differentials.items():
...     print(g, rp.gradings[g], rp.filtration_levels[g], '->', d)
{1} 0 1 -> 0
{6} 0 1 -> 0
{7} 0 1 -> 0
{8} 1 1 -> 0
{9} 1 1 -> 1 + {1} + {1}*{6}*{7} + {7}
{10} 1 1 -> 1 + {1} + {1}*{6}*{7} + {7}
{2,4} 0 2 -> 0
{2,5} 1 2 -> 1 + {1}*{2,4}
{3,4} 1 2 -> 1 + {1}*{2,4}
{3,5} 2 2 -> {1}*{2,5} + {1}*{3,4}
{4,2} 0 2 -> 0
{4,3} 1 2 -> 1 + {1}*{4,2}
{5,2} 1 2 -> 1 + {1}*{4,2}
{5,3} 2 2 -> {1}*{4,3} + {1}*{5,2}
>>> rp.check_d_squared()
[]

```

The words of length 1 are the pure chords, and their differentials are the LCH differentials of the two components
mod 2. The words of length 2 go from one component to the other and back, through the mixed chords `{2}` to `{5}`.
Augmentations work exactly as for LCH ([section 6](augmentations.md#6-augmentations)), with the degree 0 words as unknowns:

```pycon
>>> rp.n_augs
3
>>> [[g for g, value in aug.items() if value is None] for aug in rp.augmentations_compressed]
[[{6}], []]
>>> for aug in sorted((sorted(aug.items(), key=str) for aug in rp.augmentations), key=str):
...     print(aug)
[({1}, 1), ({2,4}, 1), ({4,2}, 1), ({6}, 0), ({7}, 0)]
[({1}, 1), ({2,4}, 1), ({4,2}, 1), ({6}, 1), ({7}, 0)]
[({1}, 1), ({2,4}, 1), ({4,2}, 1), ({6}, 1), ({7}, 1)]
>>> rp.lin_poly_list
[2*q + 2]

```

How to read these:

- Every augmentation sends `{1}` to 1, because of $`\partial\{2,5\} = 1 + \{1\}\{2,4\}`$.
- The first compressed augmentation has a free variable `{6}` (the value `None`), so it counts twice: with the second,
  that makes 3. The first two rows of the list come from it, with `{6}` = 0 and `{6}` = 1.
- In every augmentation `{2,4}` equals `{4,2}`.

## 10. Filtrations and spectral sequences

### 10.1 Why a spectral sequence

Word length filters the linearized complexes of the PDA. Here is why.

1. In the linearized differential, all the factors but one are replaced by their augmentation values, so each term
   comes from one output word of one disk.
2. That word is made of one negative chord and some of the letters of $`w`$.
3. The disk's positive corners use up at least one letter of $`w`$, so the output word is never longer than $`w`$.

So the (bi)linearized differential does not increase the filtration level, and the filtration gives a spectral
sequence, as in Avdek's paper. Its pages are finer invariants than the homology alone.

### 10.2 The convention

With `spec_poly=True`, the (bi)linearized Poincaré polynomials of the PDA are replaced by three-variable
polynomials:

| Variable | Records |
|---|---|
| $`r`$ | the page: $`r^k`$ is page $`E_{k+1}`$ |
| $`p`$ | the filtration level (here $`p`$ is not a prime) |
| $`q`$ | the degree |

In the usual notation, $`d_k`$ is the differential that lowers the filtration by $`k`$ (on the first page, $`d_0`$ is
the part of the differential that preserves the filtration), and $`E_{k+1}`$ is the homology of $`d_k`$. The code's
polynomial is

```math
P(r, p, q) = \sum_{k \geq 0} \sum_{f, d} \dim E_{k+1}^{f, d} \, r^k p^f q^d.
```

So

- the coefficient of $`r^0`$ is $`E_1`$, the homology of the filtration-preserving part;
- the coefficient of $`r^1`$ is the page left after the differential that lowers the filtration by one;
- and so on.

The code computes pages up to the length of the filtration, so the coefficient of the last power of $`r`$ is the
homology of the whole complex, even when the pages stopped changing earlier. The length of the filtration depends on
the diagram, so two diagrams of one link can give polynomials that differ in how often the last page repeats.
`algebra.trim_repeated_pages` removes the repeats. `/compare` and `/similar` compare the result, with a note when the
last pages are 0, which the polynomial does not show (`algebra.pages_key`). (Here the
exponent $`d`$ of $`q`$ is the total degree, not the complementary degree $`q`$ of the Leray–Serre $`E^{p,q}`$.)

**A small example.** The `SpectralSequence` class works for any filtered, $`\mathbb{Z}`$-graded complex whose
differential has integer coefficients. The
[example](../linearized_homology.md#example-the-morse-homology-of-a-heart-shaped-sphere) in the documentation is the Morse complex of a heart-shaped sphere, filtered by height, with

- two maxima $`w`$ and $`x`$ of degree 2,
- a saddle $`y`$ of degree 1, and
- a minimum $`z`$ of degree 0.

(These $`w, x, y, z`$ are local names for this example only.)

```pycon
>>> from legendrian_links import algebra
>>> w, x, y, z = sympy.symbols('w,x,y,z')
>>> gradings = {w: 2, x: 2, y: 1, z: 0}
>>> differentials = {w: algebra.Differential(y, coeff_mod=2), x: algebra.Differential(y, coeff_mod=2),
...                  y: algebra.Differential(0, coeff_mod=2), z: algebra.Differential(0, coeff_mod=2)}
>>> filtration_levels = {w: 4, x: 3, y: 2, z: 1}
>>> ss = algebra.SpectralSequence(gradings=gradings, differentials=differentials,
...                               filtration_levels=filtration_levels, coeff_mod=2)
>>> sympy.expand(ss.poincare_poly())
p**4*q**2*r**3 + p**4*q**2*r**2 + p**4*q**2*r + p**4*q**2 + p**3*q**2 + p**2*q + p*r**3 + p*r**2 + p*r + p
>>> algebra.ChainComplex(gradings=gradings, differentials=differentials, coeff_mod=2).poincare_poly()
q**2 + 1

```

Read it one power of $`r`$ at a time.

- $`r^0`$: no part of the differential preserves the filtration ($`\partial x = y`$ and $`\partial w = y`$ both
  lower it), so $`d_0 = 0`$ and the coefficient of $`r^0`$ has every generator: $`p + p^2 q + p^3 q^2 + p^4 q^2`$.
- $`r^1`$: $`d_1`$ is $`\partial x = y`$, from filtration 3 to filtration 2. It kills $`x`$ and $`y`$, so the
  coefficient of $`r^1`$ is $`p + p^4 q^2`$.
- $`r^2`$ and $`r^3`$: the map $`\partial w = y`$ lowers the filtration by 2, but $`y`$ is already gone, so nothing
  changes after that.

The last page agrees with the homology of the sphere, $`1 + q^2`$ (the `ChainComplex` line above).

![The heart-shaped sphere's spectral sequence: the generators by filtration p and degree q, with d_1 from x to y and the d_2 from w to y that is zero on E_2](../figures/heart_spectral_sequence.svg)

### 10.3 How the code computes the pages

**Every page from ranks.** `SpectralSequence.poincare_poly` and `DGA.bilin_spectral_poly` both use
`SparseFilteredLayout` (`algebra/complexes.py`), which finds every page from ranks alone. Write $`F_f`$ for the span
of the generators of filtration level at most $`f`$, and

```math
Z^k_f = \{x \in F_f : dx \in F_{f-k}\}, \qquad B^k_f = F_f \cap d(F_{f+k}).
```

The standard formula is

```math
\dim E_k^f = \dim Z^k_f - \dim Z^{k-1}_{f-1} - \dim B^{k-1}_f + \dim B^k_{f-1},
```

degree by degree. Write $`R(a, b) = \dim\big(d(F_a) \cap F_b\big)`$, so that $`R(a, \infty)`$ is the rank of $`d`$ on
$`F_a`$. Then

- $`\dim Z^k_f = \dim F_f - R(f, \infty) + R(f, f - k)`$ (the kernel of $`d`$ on $`F_f`$, plus the part of
  $`d(F_f)`$ that lies in $`F_{f-k}`$), and
- $`\dim B^k_f = R(f + k, f)`$.

One row reduction gives every $`R(a, b)`$. Order the columns by level, order the rows by level too, and put each pivot
at the largest row of its column. After the columns up to level $`a`$, $`R(a, b)`$ is the number of pivots in rows of
level at most $`b`$. (The code counts the pivots above $`b`$ instead, which is $`R(a, \infty) - R(a, b)`$.) So the
whole sequence costs one sparse row reduction per degree (`pivot_rows_by_prefix` in `surgery/sparse_rank.py`), against
one per page and per filtration level before. On the sample links this is 4 to 300 times faster; for
`poly_double_trefoil` in the tensor algebra, 7056 pairs of augmentations take 0.8 s instead of 242 s (on this link the
pages of about half the pairs are not meaningful, section 9.5).

The (bi)linearized differentials of the PDA never raise the filtration (section 10.1). For a general
`SpectralSequence` input, any part that does is left out.

**Representatives of each page.** The same row reduction gives chains that represent a basis of each page
(`SparseFilteredLayout.representatives`, `SpectralSequence.representatives`, `DGA.bilin_spectral_representatives`).

1. Reduce the columns of each degree in order of level, each against the earlier columns with the same leading row.
2. Keep track of the combination $`V_g`$ of columns behind each reduced column (`reduce_with_chains` in
   `surgery/sparse_rank.py`). $`V_g`$ is $`g`$ plus generators of level at most that of $`g`$.
3. If $`d V_g`$ is not zero, its leading row is a generator $`h`$ of the degree below. Let
   $`s = \mathrm{level}(g) - \mathrm{level}(h)`$. Then $`V_g`$ and $`V_h`$ represent classes on the pages
   $`E_1, \dots, E_s`$, and $`d_s`$ on page $`E_s`$ takes one to the other. So both are gone from $`E_{s+1}`$ on (from
   the start when $`s = 0`$).
4. A cycle $`V_g`$ that is no column's leading row represents a class on every page.

This is the reduction $`D V`$ of the boundary matrix $`D`$, as in persistent homology. The tests check, with dense
linear algebra on random filtered complexes over $`\mathbb{Q}`$ and $`\mathbb{Z}/p`$, that

- the chains on each page lie in $`Z^k_f`$,
- none of their combinations lies in $`Z^{k-1}_{f-1} + B^{k-1}_f`$, and
- there are as many as the polynomial counts.

**History.** The pages used to be computed one at a time, with a change of basis on each page (the QRS
decomposition of `MatrixChainComplex`), until that code was removed in December 2026 because it gave wrong later
pages on about one random filtered complex in ten and stopped with an error on some links, such as $`m(5_2)`$
in the commutative algebra.

**The polyfillable link.** For the PDA, `PlatDiagram(..., spec_poly=True)` computes these polynomials for each pair of
augmentations. For the polyfillable link in the tensor algebra:

```pycon
>>> poly_ss = ll.PlatDiagram(n_strands=6, front_crossings=[3, 1, 2, 2, 1, 3, 3], spec_poly=True,
...                          rsft_algebra='tensor')
>>> poly_ss.set_rsft()
>>> sorted(set(map(str, poly_ss.rsft_dga.bilin_polys.values())))
['2*p*q*r + 2*p*q + 2*p*r + 2*p', 'p*q*r + p*q + p*r + p']
>>> poly_ss.rsft_dga.check_d_squared()
[]

```

How to read this:

- The link has 3 augmentations, so there are 9 ordered pairs. The 3 pairs of equal augmentations give the first
  polynomial and the 6 pairs of different ones the second.
- The filtration has two levels, so there are two pages, the coefficients of $`r^0`$ and $`r^1`$. In both
  polynomials they are the same. So $`d_1 = 0`$: the sequence stops at its first page.
- That page is already the homology: $`2 + 2q`$ for each linearization (as in section 9.6) and $`1 + q`$ for each
  pair of different augmentations.
- Every term has $`p^1`$, so all the homology sits in filtration level 1, on the words of length 1. The words of
  length 2 cancel among themselves already on the first page.

In the tensor algebra the code can compute the bilinearized polynomials of different augmentations too, which it
does not do in the commutative algebra (section 9.5).
