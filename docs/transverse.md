# Transverse knots and augmentation numbers

[Documentation](README.md) · See also: [Comparing Legendrian knots](comparing_knots.md) · [Example](examples.md#5-are-these-two-transverse-knots-different) · [How it works](code_explanation/transverse.md#29-transverse-knots-braids-and-augmentation-numbers)

`transverse.py` describes transverse knots in the standard contact $\mathbb{R}^3$ by braids, computes the augmentation numbers of their transverse homology (L. Ng, [arXiv:1010.0451v2](https://arxiv.org/abs/1010.0451v2)), and uses them to tell two transverse knots apart. It can also show that two transverse knots are the same, by a conjugation of their braids or by a chain of braid moves. For closed 3-braids it also uses their classification. It can also try to decide whether a transverse knot is a transverse stabilization. A browser can show the moves behind these answers step by step, and for comparisons also those of links (see [Seeing the steps](comparing_knots.md#seeing-the-steps)).

`Braid(n_strands, word)` is a braid whose closure is the transverse knot: the letter `k` is the generator $\sigma_k$ and `-k` its inverse, read from left to right.

*Transverse homology* is Ng's invariant of transverse knots, a refinement of knot contact homology. The program uses its part in degree 0. This is an algebra given by generators and relations that are read off the braid. Its coefficients contain the variables $\lambda$ and $\mu$, which stand for the longitude and the meridian of the knot, and two more variables $U$ and $V$. The program uses Ng's *hat version*, which sets $U = 0$ and $V = 1$ ([section 2.9](code_explanation/transverse.md#29-transverse-knots-braids-and-augmentation-numbers) has the definition).

For a prime $p$ and nonzero $\lambda$ and $\mu$ in $\mathbb{F}_p$, the **augmentation number** is the number of ring maps from this algebra to $\mathbb{F}_p$ that send the variables $\lambda$ and $\mu$ to these values. If two transverse knots have different numbers, they are not transversely isotopic.

These two braids for $m(7_2)$ from Ng's table (p. 31) have the same self-linking number, but the numbers 0 and 5 at $p = 3$, $\lambda = 2$, $\mu = 1$:

```python
>>> from legendrian_links.transverse import Braid, augmentation_number, compare_transverse_knots
>>> first = Braid(4, [3, 3, -2, 3, 2, 1, 1, 2, -1])
>>> second = Braid(4, [3, 3, -2, 3, 2, -1, 2, 1, 1])
>>> first.self_linking, second.self_linking
(1, 1)
>>> augmentation_number(first, 3, 2, 1), augmentation_number(second, 3, 2, 1)
(0, 5)
>>> result = compare_transverse_knots(first, second)
>>> result.verdict, (result.p, result.lam, result.mu), result.numbers
('different', (3, 2, 1), (0, 5))
```

## From a grid or a plat

`compare_transverse_knots` also takes a `GridDiagram` or a `PlatDiagram`, which stands for the positive transverse pushoff of its Legendrian knot. `transverse_pushoff(diagram)` returns a braid of it. These are the grids of the same two knots in Ng's table:

```python
>>> from legendrian_links.grid_diagrams import GridDiagram
>>> from legendrian_links.transverse import transverse_pushoff
>>> grid_1 = GridDiagram.from_xo([6, 4, 9, 8, 1, 7, 3, 2, 5], [9, 8, 7, 5, 6, 2, 1, 4, 3])
>>> grid_2 = GridDiagram.from_xo([6, 4, 9, 8, 2, 7, 1, 5, 3], [9, 8, 7, 5, 6, 3, 4, 2, 1])
>>> transverse_pushoff(grid_1).self_linking
1
>>> compare_transverse_knots(grid_1, grid_2).verdict
'different'
```

The [results page](web_app.md#what-the-results-page-shows) of the web app shows the pushoff of a knot for both orientations: its self-linking number and the shortened braid. Its page `/transverse` [compares the pushoffs of two knots](web_app.md#comparing-transverse-pushoffs), for one choice of orientations at a time.

## Conjugate braids

Conjugate braids have the same transverse closure. So before the numbers, the comparison asks whether the two braids, made shorter first, are conjugate. It asks this only if they have the same number of strands. The first braid and the pushoff of the first grid above are the same transverse knot:

```python
>>> from legendrian_links.transverse import same_braid
>>> result = compare_transverse_knots(first, grid_1)
>>> result.verdict, result.reason.value
('same', 'the shortened braids are conjugate')
>>> answer = result.conjugacy
>>> answer.by
Braid(n_strands=4, word=(3, 2, 1, 3, 2, 3, 3))
>>> back = [-k for k in reversed(answer.by.word)]
>>> same_braid(Braid(4, [*back, *answer.first.word, *answer.by.word]), answer.second)
True
```

`answer.first` and `answer.second` are the two shortened braids, and `answer.by` is a braid $b$ with $b^{-1} \cdot$ first $`\cdot\, b`$ = second. The program checks this before it answers, and the last lines check it again: `same_braid` decides whether two words are the same braid. `braid_conjugacy(first, second)` asks the question for any two braids on the same number of strands, and answers `'conjugate'`, `'not conjugate'` or `'undecided'`.

## Braid moves

Braids that are not conjugate, or that have different numbers of strands, can still give the same transverse knot. If the numbers show no difference, the comparison looks for a chain of steps from one shortened braid to the other. Each step is a conjugation, a positive stabilization ($B$ on $n$ strands becomes $B\sigma_n$ on $n + 1$ strands) or the inverse of one, a destabilization. All of these are transverse isotopies of the closure (L. Ng and D. Thurston, [arXiv:0812.3665v2](https://arxiv.org/abs/0812.3665v2), Proposition 4). Ng's table (p. 31) gives this braid and this grid for the same transverse knot of type $9_{44}$. Their shortened braids are not conjugate, but a chain leads from one to the other:

```python
>>> from legendrian_links.transverse import check_braid_moves
>>> braid = Braid(4, [-3, 1, 2, -3, -2, 3, 1, -2, -3])
>>> grid = GridDiagram.from_xo([5, 8, 9, 2, 6, 1, 7, 4, 3], [9, 1, 4, 7, 8, 5, 3, 2, 6])
>>> result = compare_transverse_knots(braid, grid)
>>> result.verdict, result.reason.name, result.conjugacy.verdict
('same', 'BRAID_MOVES', 'not conjugate')
>>> [(move.kind, move.braid.n_strands) for move in result.moves]
[('conjugation', 4), ('stabilization', 5), ('conjugation', 5), ('destabilization', 4), ('conjugation', 4)]
>>> check_braid_moves(braid.shortened(), transverse_pushoff(grid).shortened(), result.moves)
True
```

Each `move` has its `kind`, the `braid` after the step and, for a conjugation, the braid `by` that conjugates. `check_braid_moves(first, second, moves)` replays a chain step by step without any search. The program also does this before it answers. `find_braid_moves(first, second)` looks for a chain between any two braids, and returns it or `None`. The search is not complete, so `None` proves nothing.

## Closed 3-braids

If neither the numbers nor the search for a chain decide, and both shortened braids have at most 3 strands, the comparison uses the classification of closed 3-braids (J. Birman and W. Menasco, [arXiv:0802.1072v2](https://arxiv.org/abs/0802.1072v2), Theorems 1 and 3). A *flype* leads from $\sigma_1^u\sigma_2^v\sigma_1^w\sigma_2^e$ to $\sigma_1^w\sigma_2^v\sigma_1^u\sigma_2^e$, and it is positive for $e = 1$ and negative for $e = -1$. A knot type of braid index 3 has at most two conjugacy classes of 3-braids, and if there are two, a flype joins them. A positive flype is a transverse isotopy. If only negative flypes join the two classes, the knots have the same type but are different transverse knots. The program finds the flypes of a braid with Table II of the paper. This is the first pair of Table III of that paper:

```python
>>> first, second = Braid(3, [1, 1, 1, -2, -2, 1, 1, -2]), Braid(3, [1, 1, -2, -2, 1, 1, 1, -2])
>>> result = compare_transverse_knots(first, second)
>>> result.verdict, result.reason.name
('different', 'NEGATIVE_FLYPE')
>>> result.three_braids.flype.form
FlypeForm(u=3, v=-2, w=2, e=-1)
```

`result.three_braids` has the details. Its `flype` has the numbers $u, v, w, e$ and the braids `first_by` and `second_by`, which conjugate `result.three_braids.first` and `result.three_braids.second` to the two sides of the flype. These are the shortened braids, put on 3 strands by positive stabilizations if they have fewer. The program checks these two conjugations. That the knots are different rests on the published theorems, and not on a number that differs. If no flype joins the classes of two braids that are not conjugate, the reason is `'KNOT_TYPES'`: the oriented knot types are different, so a knot and its reverse can differ here. `compare_closed_3_braids(first, second)` asks the question directly, for two knots with the same self-linking number.

## Reading the answer

- **`'same'`** means that the transverse knots are transversely isotopic. `result.reason` says whether a conjugation or a chain of moves shows it. If both are pushoffs, the oriented Legendrian knots become Legendrian isotopic after enough negative stabilizations of both. They need not be Legendrian isotopic themselves.
- **`'different'`** means that the transverse knots are different. If both are pushoffs, the oriented Legendrian knots are different too. If the self-linking numbers or the augmentation numbers show it, this says nothing about the knot types. For `'NEGATIVE_FLYPE'` the knot types are the same, and for `'KNOT_TYPES'` the knots are different as oriented knots. Without orientations they can still be the same.
- **`'undecided'`** means that neither was shown. Equal numbers prove nothing, braids that are not conjugate can still give the same transverse knot, and the search for a chain can miss one. For two knots whose shortened braids have at most 3 strands the answer is `'undecided'` only if a search for the closed 3-braids reaches `max_conjugacy_steps`. A transverse knot and its transverse mirror (`Braid.mirror()`) always have the same numbers, so the numbers never tell them apart. In this program they can be `'different'` only by the classification of closed 3-braids, as in the example above, where the second knot is the transverse mirror of the first. Negative stabilizations of a Legendrian knot do not change its pushoff, so no answer can depend on them.
- **Orientation of plats.** Reversing a Legendrian knot can change its pushoff. A `PlatDiagram` orients its knot by its own rule, so one made with `from_grid` can be the reverse of the grid's knot, and then the grid and its own plat can be `'different'`. `orientation_flips=[True]` turns the plat's knot around. So two plats have four choices of orientations, and the answers can be different. The page `/transverse` lists all four.
- **Alexander polynomials.** `compare_transverse_knots` does not compare them. `/transverse` does so right after the self-linking numbers. If they differ, the smooth knots are different, and so are the transverse knots.
- **Options.** `primes=(2, 3)` are the primes to use, from the smallest on. If there is a conjugation, or a chain that the search finds, the answer is `'same'` for all `primes`.

## Is it a stabilization?

`decide_stabilization` tries to decide whether a transverse knot is the transverse stabilization of another one. It takes a `Braid`, a `GridDiagram` or a `PlatDiagram`:

```python
>>> from legendrian_links.transverse import decide_stabilization
>>> knot, trefoil = Braid(4, [1, 1, -2, -3, 1]), Braid(2, [1, 1, 1])
>>> result = decide_stabilization(knot)
>>> result.verdict, result.smaller
('yes', Braid(n_strands=3, word=(1, 1, 1, -2)))
>>> [(move.kind, move.braid.word) for move in result.moves]
[('conjugation', (1, 1, 1, -2, -3))]
>>> result = decide_stabilization(trefoil)
>>> result.verdict, (result.p, result.lam, result.mu), result.number
('no', (5, 1, 2), 1)
>>> decide_stabilization(trefoil, primes=(3,)).verdict
'undecided'
```

- **`'yes'`** comes with a braid $B$ on $n$ strands, `result.smaller`, and a chain of braid moves from the shortened braid to $B\sigma_n^{-1}$. The knot is the transverse stabilization of the closure of $B$ (Ng and Thurston, Propositions 3 and 4). The answer does not say that this is the only such knot.
- **`'no'`** comes with an augmentation number that is not 0 at a $\mu \neq -1$. For a stabilized transverse knot all these numbers are 0 (Ng, footnote 4 on p. 29). The reason: such a knot is the closure of a braid $B\sigma_n^{-1}$, and there one of the relations is $-1 - \mu = 0$. So a ring map to $\mathbb{F}_p$ must send $\mu$ to $-1$.
- **`'undecided'`** proves nothing: not that the knot is a stabilization, and not that it is not one. The search for a chain is not complete, and all numbers at $\mu \neq -1$ for the given primes can be 0 for a knot that is not a stabilization. The trefoil above, `Braid(2, (1, 1, 1))`, is an example over $\mathbb{F}_3$.
- **Legendrian knots.** For a grid or a plat the answer is about the pushoff. A positive Legendrian stabilization becomes the transverse stabilization, and a negative one does not change the pushoff. So `'no'` shows that the oriented Legendrian knot is not a positive stabilization, but it can still be a negative one. `'yes'` does not say that the Legendrian knot itself is a stabilization. The orientation counts.
- **In the web app.** A link below each braid on the [results page](web_app.md#what-the-results-page-shows) opens this test for the pushoff, with the default options. The page says what its answer shows and does not show, and a "yes" has its moves step by step. The diagram must not be too large ([server limits](web_limits.md#server-limits)).
- **Options.** `primes=(3, 5)` are the primes to use. 2 is refused, since the only $\mu$ in $\mathbb{F}_2$ is $1 = -1$. `max_steps` and `max_move_steps` are the [limits below](#limits-and-running-time), and `result.left_out` lists the numbers that `max_steps` left out. With the default primes up to 14 numbers are computed. For two braids on 4 strands from Ng's table that stay `'undecided'`, this took 10 to 13 seconds each in our measurements.

## Links

The functions above are for knots, except `same_braid`, `braid_conjugacy`, `find_braid_moves` and `check_braid_moves`, which also take braids whose closures are links. `transverse_links.py` has the same for transverse links, with one $\lambda$ and one $\mu$ for each component (T. Ekholm, J. Etnyre, L. Ng and M. Sullivan, [arXiv:1010.0450v2](https://arxiv.org/abs/1010.0450v2)). The values of $\lambda$ and $\mu$ are in the convention used for knots above, applied to each component, and not in the convention of that paper. The step for closed 3-braids is only for knots, so for a knot `compare_transverse_knots` can decide more than `compare_transverse_links`. The components of the closure of a braid are numbered from 0 by their first strands, from the top at the left edge. `Braid.strand_components` has the component of each strand, `Braid.self_linking_numbers` the self-linking number of each component, and `Braid.linking_number(a, b)` the linking number of two of them.

These are the unlink of two components and the Whitehead link. In both, each component has self-linking number $-1$ and the linking number is 0:

```python
>>> from legendrian_links.transverse_links import compare_transverse_links, link_augmentation_number
>>> unlink, whitehead = Braid(2), Braid(3, [1, -2, 1, -2, 1])
>>> whitehead.strand_components, whitehead.self_linking_numbers, whitehead.linking_number(0, 1)
((0, 1, 1), (-1, -1), 0)
>>> link_augmentation_number(whitehead, p=3, lams=(1, 2), mus=(1, 2))    # one value for each component
2
>>> result = compare_transverse_links(unlink, whitehead)
>>> result.verdict
'different'
>>> for removed in result.removed:
...     print(removed.order, removed.p, removed.lams, removed.mus, removed.numbers)
(0, 1) 2 (1, 1) (1, 1) (0, 1)
(1, 0) 2 (1, 1) (1, 1) (0, 1)
```

These two are different as topological links too. The example only shows how the functions are used.

- **Orders of the components.** The components of two links can correspond in several ways. `compare_transverse_links` finds every order in which the self-linking and linking numbers agree, and looks for an augmentation number that excludes it. In `removed.order`, entry `i` is the component of the second link for component `i` of the first one. `removed.lams` and `removed.mus` belong to the components of the first link, and `removed.numbers` has the number of the first link and then that of the second. The answer is `'different'` only if no order is left. It does not say whether the two are the same as topological links. If both are pushoffs and the answer is `'different'`, the oriented Legendrian links are different too.
- **`'same'`** means that the shortened braids are conjugate, or that a chain of braid moves leads from one to the other, as for knots. `check_braid_moves(*result.braids, result.moves)` checks a chain. `result.order` then says which component goes to which, as the conjugation or the chain gives it: entry `i` is the component of the second link for component `i` of the first one. Other orders can be possible too.
- **`'undecided'`** means that neither was shown. Equal numbers prove nothing, braids that are not conjugate can still give the same transverse link, and the search for a chain can miss one.
- **Shortened braids.** Both braids are shortened first, which can change the numbering of the components. All component numbers in the result are those of `result.braids`.
- **Grids and plats.** `compare_transverse_links` also takes a `GridDiagram` or a `PlatDiagram` of a Legendrian link, and `transverse_link_pushoff(diagram)` returns a braid of its positive transverse pushoff. The orientation of each component counts. For a plat, `orientation_flips` has one entry for each component.
- **All numbers.** `link_augmentation_numbers(braid, p)` returns them as `{(lams, mus): number}`. For $r$ components there are $(p-1)^{2r}$ of them: over $\mathbb{F}_3$, 16 for two components and 64 for three.

## Limits and running time

Three arguments limit the work. Beyond a limit there is no error in a comparison: it leaves out that part and goes on. The times are from our measurements.

| Argument | Default | What it limits | What happens beyond it |
|---|---|---|---|
| `max_steps` | 5,000,000 | each augmentation number | The comparison leaves the number out and lists its `(p, lam, mu)` in `result.left_out`. `augmentation_number` itself raises `StepLimitError`. |
| `max_conjugacy_steps` | 100,000 | each search for a conjugation, and each search for closed 3-braids | For a conjugation, the comparison goes on with the numbers. For closed 3-braids, the answer is `'undecided'`. |
| `max_move_steps` | 100,000 | the search for a chain of moves, for each of the two braids | The search ends without a chain, which proves nothing. |

Numbers after the first difference are not tried, so `result.left_out` does not list them. For links it lists the numbers separately for each link.

- **Numbers of knots.** One number at the limit took up to about 5 seconds and 270 MB of memory.
- **Numbers of links.** We took every 10th of the 215 two-component links of the atlas and computed all numbers of its pushoff over $\mathbb{F}_3$. For 20 of these 22 links that took at most about 6 seconds. For the other two every number is out of reach, and it can take a while to find that out: 49 seconds for the 16 numbers of the link `m(L9n10)_1`. Over $\mathbb{F}_5$ many numbers on 5 strands reach the limit. A larger `max_steps` can bring some of them within reach.
- **Conjugations.** The pushoffs of 8 knots and 72 links from the atlases in this repository and of the 20 grids in Ng's table, on up to 6 strands, needed at most 434 steps and about 0.01 seconds. Random braids with 14 to 22 letters reached the limit only on 8 or more strands, after up to about 7 seconds.
- **Chains of moves.** A search that finds none takes the longest: up to about 2.5 seconds for each braid, for these pushoffs and for random braids on up to 10 strands.

Neither module takes diagrams with 1-handles. The code explanation has the definitions, the conventions and the sources, for [knots](code_explanation/transverse.md#29-transverse-knots-braids-and-augmentation-numbers) and for [links](code_explanation/transverse.md#210-transverse-links).
