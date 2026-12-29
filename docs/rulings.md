# Ruling polynomials

[Documentation](README.md) · See also: [Augmentations](augmentations.md) · [Example](examples.md#3-how-do-rulings-count-augmentations) · [How it works](code_explanation/augmentations.md#64-rulings-counting-augmentations-without-solving)

A **normal ruling** pairs the strands of a front at each place between the crossings. Each pair bounds a disk, called an *eye*, that runs from a left cusp to a right cusp. At some crossings, the *switches*, the two strands of the crossing do not pass through each other but turn back, so that they bound two different eyes there. The word "normal" stands for a rule on how these two eyes may lie: one inside the other or beside each other, but not interleaved. Rulings are read off the front, without any holomorphic disks. Counted by their number of switches, they give a polynomial that is an invariant of the Legendrian knot. In a **rho-graded** ruling every switch is at a crossing whose degree is divisible by rho, so for `rho=0` the degree is 0 and for `rho=1` there is no condition.

`ruling_polynomial(rho)` gives the rho-graded ruling polynomial as `{power of z: number of rulings}`. A ruling counts as z to the power #switches - #right cusps + #components, as in Chekanov and Pushkar's work and, for knots, in Ng's atlas. (Ng, Rutherford, Shende and Sivek leave out the number of components, so for a knot their polynomial is this one divided by z.)

```pycon
>>> import legendrian_links as ll
>>> ll.PlatDiagram(n_strands=4, front_crossings=[1, 1, 1]).ruling_polynomial(rho=0)
{0: 2, 2: 1}
```

- It is `None` when rho does not divide 2 rot of every component.
- It takes milliseconds, so it is a quick test for whether rho-graded augmentations exist.
- For plats in $\mathbb{R}^3$ it also gives their number over each $\mathbb{F}_q$, up to a power of $q^{1/2}$ fixed by the generators (Henry–Rutherford, Theorem 1.1; `rulings.henry_rutherford_number`). Henry and Rutherford let each `t_j` be any unit, while the DGA code fixes `t_j = -1`, so for links the DGA's count can be smaller.
- It works with or without 1-handles (`src/legendrian_links/rulings.py`). With 1-handles the rulings are Leverson's (Pacific J. Math. 288 (2017), arXiv:1510.06071, Definitions 2.11 and 2.14; [how it works, section 6.4](code_explanation/augmentations.md#64-rulings-counting-augmentations-without-solving)).
- For links it depends on the Maslov potential of each component; `maslov_shifts` shifts them (see `rulings.py`).

## Listing the rulings

`rulings.normal_rulings` lists the rulings of a plat in $\mathbb{R}^3$ one by one. Crossings are numbered from 1 at the left, as their chords are. The three rulings of the trefoil have these switches and powers of z:

```pycon
>>> import legendrian_links as ll
>>> from legendrian_links.rulings import normal_rulings
>>> trefoil = ll.PlatDiagram(n_strands=4, front_crossings=[1, 1, 1])
>>> found = normal_rulings(trefoil, rho=0)
>>> [(ruling.switches, ruling.power) for ruling in found.rulings]
[((1, 2, 3), 2), ((1,), 0), ((3,), 0)]
>>> found.number, found.degrees
(3, (0, 0, 0))
```

`ruling.eyes` says which eye the strand in each place belongs to, before each crossing and at the right end. `ruling_pages.save_rulings` writes the rulings to one HTML file:

```pycon
>>> from legendrian_links.ruling_pages import save_rulings
>>> path = save_rulings('trefoil.html', trefoil, rho=0)
```

The page shows one ruling at a time on the front. Each eye has its own color, and the switches are circled. A table says for each crossing what happens there, and why there can or cannot be a switch. The file works without a network. If it is there already, `save_rulings` raises `FileExistsError`, unless you set `overwrite=True`. `ruling_pages.rulings_page` takes the same arguments without the path and `overwrite`, and returns the page as text.

The web app shows this page at `/rulings`, and saves it as a file at `/export.rulings`. The [results page](web_app.md#what-the-results-page-shows) links to both beside each ruling polynomial.

- **The limit.** Both functions list at most `max_rulings` rulings (default 100). If there are more, you get the first ones, and `found.number` is still the number of all rulings. The page says how many it shows out of how many. At the first crossing where two rulings differ, the one with a switch there comes first.
- **Large fronts.** `max_pairings` (default 100,000) limits the pairings of the strands that a sweep of the front keeps. Beyond it you get a `SweepLimitError`, and no list.
- **In the web app** these two limits have their defaults, and the [time and memory limits](web_limits.md#server-limits) of the server hold too. If a limit stops the page, this does not mean that there are no rulings. In Python you can set a larger `max_pairings`.
- **What is checked.** Before the page is written, every ruling is checked again against the definition, with code that the list does not use. It is also checked that no ruling is there twice and that none is left out, or none before the last one listed if there are more than `max_rulings`. If something is wrong, `save_rulings` raises `RuntimeError` and writes nothing.
- **No ruling.** The list is then empty. The page shows the front and says what this means: there is no rho-graded augmentation to any field.
- **Links.** The rulings depend on the Maslov potentials of the components, except for `rho=1`. Both functions take `maslov_shifts`, and the page names the shifts.
- **What is refused.** Plats with 1-handles, and a `rho` that does not divide 2 rot of every component, raise `ValueError`.
