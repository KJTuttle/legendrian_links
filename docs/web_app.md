# The web app

[Documentation](README.md)

The web application has minimal dependencies and is built for visual inspection of diagrams. [Quick start](../README.md#quick-start) says how to run it or open it without installing. The [walked-through examples](examples.md) use it from the form to the answer.

## Using the form

A bare URL (`http://127.0.0.1:5000/`) opens the form, filled in for the trefoil `m3_1` and its LCH, with that result below.

1. **Choose a link,** in one of three ways.
   - **Name:** type a [name](#names-of-links), such as `m3_1` or `Whitehead link`, or part of a description, and pick a link from the menu. The box searches the examples (`data/links.json`), the two-component links of the Legendrian link atlas, and saved results.
   - **Plat** or **Grid diagram:** give its numbers (see [The link](url_arguments.md#the-link)), or draw a plat in the editor.
2. **Tick what to compute:** LCH, RSFT (the [PDA](planar_diagram_algebra.md)) or ruling polynomials. Everything else is in the three groups below, which open by themselves when an option in them is in use.
3. **Press Compute.** If a value cannot be used, the form marks it and says why.

The form fills in the [URL arguments](url_arguments.md), so you can share or bookmark a result by its URL. To read the drawing, see [Plat diagrams](describing_links.md#plat-diagrams).

## Names of links

Names follow the [Knot Atlas](https://katlas.org/): the Rolfsen table for knots, and the Thistlethwaite table for links. There, 3_1 is the left-handed trefoil, and an `m` means the mirror. Other tables can differ: [KnotInfo](https://knotinfo.math.indiana.edu/)'s 3_1 is right-handed.

- **Spelling:** capitals, spaces and parentheses do not matter, so `m3_1`, `m(3_1)` and `M3_1` are the same. Subscripts and LaTeX work too, as in `m3₁`, `$m(3_1)$` and `m(3_{1})`.
- **Common names:** unknot, trefoil (the right-handed one, unless you type left-handed, left or negative), T(2,3) for the right-handed trefoil, figure eight, stevedore, Hopf link, Whitehead link and Solomon's link.
- **Searching:** the menu lists links with a name, or a word in their name or description, that starts with what you type. So `double trefoil` finds `poly_double_trefoil`, but `3_1` does not find `L6a3_1`. Numbers match whole, so `tb 1` does not find tb = -1. A name that is not there can still be given as a plat or a grid diagram.
- **Several entries:** a name such as `m(10_132)` or `Whitehead link` lists the links that have it, and you choose.
- **Mirrors:** a link is never replaced by its mirror. `3_1` has no entry, so it only suggests `m3_1`, labeled as the mirror.
- **Orientations:** LinkInfo writes one in braces, as in `L9n1{0}`. The names here do not say which orientation a link has, so this only suggests the `L9n1` links and their mirrors.
- **`K` names,** such as `K9_46`, come from lch.sage, which does not say which mirror image each one is. So `9_46` only suggests `K9_46`. This one is $m(9_{46})$: its tb is -1, and no Legendrian knot of type $9_{46}$ has a tb above -7.

## What the results page shows

The numbers in the list are those in the picture.

<img src="figures/results_annotated.png" width="100%" alt="The trefoil's results page, n_strands=4, crossings=1,1,1 with auto_dgas=lch, with numbered callouts. 1: the main invariants: tb 1, rot 0, Alexander polynomial 1 - t + t², 5 chords, 5 LCH augmentations mod 2, linearized LCH q + 2 and bilinearized LCH 1, q + 2. 2: the tools: Edit the plat, Compare this link, Same invariants, Export as JSON, CSV or LaTeX, Copy address, and Python code. 3: the links to the sections Diagram, Chords, Differentials, Augmentations and Transverse pushoff. 4: the options of the drawing: the Size menu, Keep in view and Clear marks, above the drawing with disk 0 shaded and chord 4 circled. 5: the chords table with chord 4 pressed, and the table of differentials with the term {3}/t0 of d{4} pressed. 6: augmentation 2 picked, its row and column highlighted in the 5 by 5 table of pairs and its row in the table of values on the degree 0 generators. Above the table of pairs, a table gives the numbers of augmentations and of homotopy classes, 5 and 5 for q + 2. Below the tables, the section Transverse pushoff has sl = 1 and a braid for both orientations">

*The results page after three taps: the term {3}/t0 (its disk is shaded), chord 4 (circled) and augmentation 2. The numbers match the list below.*

- **Main invariants** (1) at the top: tb and rot, the Alexander polynomial, the number of chords and each computation's main answers, with their coefficients. A surgery or symplectic homology value that changed when the weight cap was last raised is marked "not stable". One without that mark can still be wrong (see [Conventions and checks](surgery.md#conventions-and-checks)).
- **Tools** (2): the editor, [Compare](#comparing-links), saved links with the same invariants, export as JSON, CSV or LaTeX (see [Other pages](#other-pages)), the address of the result to copy, and the Python code for the same result, which runs with no time limit.
- **Links to the sections** (3), which stay in view. The differentials and the polynomials link to the parts of the documentation that explain them.
- **The drawing** (4): fits the page, or is wrapped into rows when it would be too small to read. The menu changes this, and "Full size" scrolls sideways. "Keep in view" keeps the drawing beside the chords and differentials, when it and the links take at most half the screen. Your browser keeps both choices (in its local storage).
- **Clickable chords and disks** (5): tap a chord to circle it, or a term over $\mathbb{Z}$ in the LCH differentials to shade its disk.
- **Augmentations by number** (6): tap an augmentation's number to highlight its row and column in the table of pairs, and its row in the table of values. There is no table of pairs when only the linearized polynomials are computed: with `lin_only`, and for RSFT unless `rsft_algebra` is `tensor`. The table of values then also has the polynomial of each augmentation, and a tap highlights the row there. "Clear marks" clears all of these.

**Good to know:**

- **Where the polynomials come from:** Two kinds of polynomials have links to a page that shows where they come from, and to the same page as a file.
  - "Show on the front", in the table of the ruling polynomials, opens the [normal rulings](rulings.md#listing-the-rulings) for the rho of its row. The page shows the first 100 rulings, and says how many there are.
  - "See it step by step", at the linearized polynomials of LCH mod p, opens the [linearized homology](linearized_homology.md#seeing-the-linearized-homology) over $\mathbb{F}_p$. This page is always about all augmentations: it counts all of them, and shows the first 10 for each polynomial. If `aug_fill_na` is set, it can have more augmentations than the results page, and so also more polynomials. The results page then says so.
  - The page is about the diagram of the results page, with the same copies, reversed front and orientations. Links with 1-handles have no such page.
- **Alexander polynomial:** for a knot, the page writes it with the lowest power first and with the value 1 at t = 1, such as `1 - t + t^2` for a trefoil. It does not depend on any option, so it is there even if the page only draws the link. The JSON export has the key `alexander_polynomial` with a `polynomial` and a `reason`, and one of the two is `null`. The CSV export has one row, with the polynomial or the reason. In three cases there is no polynomial, and the page gives the reason:
  - The link has several components, as every link with `n_copy` above 1 has. The app computes it only for knots.
  - The diagram has 1-handles.
  - The [grid](code_explanation/diagrams.md#26-grid-diagrams-as-input) of the diagram has a size above 40, the limit in the row "Alexander polynomial" of the [server limits](web_limits.md#server-limits). `knot_diagrams.alexander_polynomial` in Python has no limit.
- **Grid and planar diagram code:** the section "Diagram" has both in a part that you can open, with buttons that copy them for other programs. They describe the link on the page, with its copies, its reversed front and its orientations.
  - The grid is a [grid diagram](describing_links.md#grid-diagrams) of the same oriented Legendrian link. It is given by the rows of the X and the O in each column, numbered from 1 and from the bottom. If you typed in a grid, this one can have another size and other orientations.
  - You can type the grid into the form, if its size is at most 20. The form chooses the orientations itself, so a component that you reversed (`orientation_flips`) is no longer reversed. This can change the sign of its rot and of linking numbers. It can also give another plat of the same Legendrian link.
  - The planar diagram code lists the crossings of a knot, each with the four arcs that meet there ([how to read it](code_explanation/comparing_knots.md#the-crossings)). SnapPy reads it as it is. KnotTheory counts the arcs from 1, not from 0, and writes each crossing as `X[...]`.
  - The code has one entry for each crossing of the front. The drawing has more crossings, since it is the Lagrangian resolution. The code describes only the smooth knot, without tb and rot.
  - A link with several components has a grid but no code. A diagram with 1-handles has neither. The page then gives the reason.
  - For a knot whose front has no crossings, the code is `[]`. SnapPy reads this as a link with 0 components, not as the unknot.
  - The JSON export has the key `grid` with `x`, `o` and a `reason`, and the key `planar_diagram_code` with a `code` and a `reason`. The reason is `null` if there is a grid or a code, and otherwise the other values are `null`. The CSV and LaTeX exports have neither.
- **Transverse pushoff:** for a knot, this section gives the positive [transverse pushoff](transverse.md#from-a-grid-or-a-plat) for both orientations. "As drawn" is the orientation of the knot on the page, and "Reversed" is the other one. Reversing a knot keeps tb and changes the sign of rot.
  - For each orientation there are the self-linking number sl = tb − rot and a braid whose closure is the pushoff. You can copy the word of the braid into `Braid(n, [...])` in Python, where n is the number of strands. The section says how to read a word.
  - A braid with 1 strand has no crossings, so its word is empty. The section then says this in words.
  - The link below each braid tests whether this pushoff is a transverse stabilization (`/stabilization` in [Other pages](#other-pages)).
  - A link with several components or with 1-handles has no pushoff here, and the section gives the reason.
  - If the [grid](code_explanation/diagrams.md#26-grid-diagrams-as-input) of the diagram has a size above 40 ([server limits](web_limits.md#server-limits)), the section gives sl for both orientations, and a reason in place of the braids. There is no test then.
  - The JSON export has the key `transverse_pushoff` with `as_drawn`, `reversed` and `reason`. The first two have `self_linking`, `n_strands` and `word`. They are `null` if there is no pushoff. If only the grid is too large, `n_strands` and `word` are `null`. `reason` is `null` if there are braids. The CSV and LaTeX exports have nothing about the pushoff.
- **Homotopy classes:** below the LCH polynomials, a table gives for each linearized polynomial the number of augmentations and the number of their [homotopy classes](augmentations.md#homotopy-classes). The numbers of classes do not depend on the diagram. The numbers of augmentations do.
  - The table is for knots without 1-handles, and only when every augmentation is listed. If `aug_fill_na` leaves some out, a sentence says so instead.
  - The JSON export has the same rows as `homotopy_classes`. The list is empty for a knot without 1-handles that has no augmentations, and `null` where the numbers are not defined or not complete. The CSV export has one row for each polynomial.
  - The Python code prints the numbers for a knot without 1-handles, if `aug_fill_na` is not set.
- **Copy buttons:** the one beside a main polynomial copies it as the exports write it, such as `2*q + 2`; "Copy as LaTeX" copies the differentials of one DGA.
- **Reversed components** (`orientation_flips`) are named under the title and in the lists of saved results.
- **Generators** are sorted by number: the chords and words of chords first, then the 1-handle generators `Cp_i_j_l` by handle `l`, level `p` and strands `i`, `j`. The exports use the same order.
- **Formulas** are written without `*`, as in 2q + 2 and {1}{2}, with the factors of every word in order. The JSON and CSV exports and Python write `2*q + 2` and `{1}*{2}`.
- **Saved results:** every finished computation is saved, so the same URL shows it again at once.
  - The search box also finds saved results by name or invariant.
  - A polynomial, such as `q + 2` or `1 - t + t^2`, finds results with that whole polynomial, in any order of terms.
- **Slow computations:** one that takes more than a few seconds shows a "still computing" page, which opens the result when it is ready. You can use the form meanwhile. Stop ends the computation, also for anyone else who waits for the same result. Compare and the page of saved links with the same invariants wait in the same way, and keep what you are typing.
- **1-handles** are drawn as a pair of boxes, one at each end, around their strands (here and in the editor).
- **Dark mode** follows the browser or computer setting. Drawings stay on a white background.

## Other pages

| Page | What it does |
|---|---|
| `/export.json`, `/export.csv`, `/export.tex` | The invariants as JSON, CSV or LaTeX. JSON and CSV also hold the warnings of the page: which ranks are not stable, a $d^2$ that is not 0, and why something was not computed. The LaTeX opens with a comment that credits this project. |
| `/similar` | Saved results that agree with this one on every invariant both have (those `/compare` uses). It reads the 200 most recently used ones with the same tb and absolute value of rot, and says so when there are more. |
| `/compare` | Two links side by side, with the invariants that differ marked (see [Comparing links](#comparing-links)). |
| `/moves` | Looks for moves that show that two knots, or two links with 2 to 6 components, are the same Legendrian knot or link, or for a reason why they are different (see [Comparing links](#comparing-links)). Takes `a` and `b`, as `/compare` does. |
| `/steps`, `/export.steps` | The moves that `/moves` found between two knots or two links, step by step, as a page or as a file. Without such moves they lead to `/moves`. |
| `/rulings`, `/export.rulings` | The normal rulings on the front, one at a time, as a page or as a file (see [Listing the rulings](rulings.md#listing-the-rulings)). Needs `rulings=true` and one number in `ruling_rho`. |
| `/linearized`, `/export.linearized` | The linearized homology of LCH over $\mathbb{F}_p$, step by step, as a page or as a file (see [Seeing the linearized homology](linearized_homology.md#seeing-the-linearized-homology)). p is `coeff_mod`, or 2 without it. |
| `/stabilization` | Tests whether the positive transverse pushoff of a knot is a transverse stabilization, for the orientation that `orientation_flips` gives. The page names this orientation, with tb, rot, sl and the braid, and says what its answer shows and does not show (see [Is it a stabilization?](transverse.md#is-it-a-stabilization)). |
| `/stabilization_steps`, `/export.stabilization_steps` | The moves behind a "yes" of `/stabilization`, step by step, as a page or as a file. Without a "yes" they lead to `/stabilization`. |
| `/transverse` | Compares the positive transverse pushoffs of two knots, each with the orientation that `orientation_flips` in its own arguments gives (see [Comparing transverse pushoffs](#comparing-transverse-pushoffs)). Takes `a` and `b`, as `/compare` does. |
| `/transverse_steps`, `/export.transverse_steps` | The moves behind the answer of `/transverse`, step by step, as a page or as a file. Every "same" has them, and a "different" by a negative flype. In every other case they lead to `/transverse`. |
| `/editor` | Draw a plat by tapping the front projection, then open it in the form to choose what to compute. Starts from `n_strands` and `crossings`, or `link`. The form keeps what the result you came from computes; otherwise LCH is ticked. Its "Strands per 1-handle" box adds 1-handle strands above the others (`num_strands_per_handle`). |
| `/form` | The form alone, filled in from the results page's URL arguments, with nothing computed. The editor and the Stop button of a result lead to it. |
| `/draw.svg` | The Lagrangian resolution alone, from the diagram arguments (`link`, or `n_strands` and `crossings`, or a grid, with `n_copy` and `reverse_front`). With `oriented=true` it also follows `orientation_flips`. |

`/export.json`, `/export.csv`, `/export.tex`, `/similar`, `/rulings`, `/linearized`, `/stabilization`, `/stabilization_steps` and the files of these pages take the results page's URL arguments.

**When there is no page.** `/rulings`, `/linearized`, `/stabilization` and `/transverse` then say why:

- All four refuse links with 1-handles.
- `/rulings` refuses a missing rho, several of them, and a rho that does not divide twice the rotation number of every component. For rho = 0 every rotation number has to be 0.
- `/linearized` refuses a component whose rotation number is not 0, and LCH over the integers (`coeff_mod=0` or `lch_signs=true`).
- `/stabilization` and `/transverse` refuse a link with several components, and a diagram whose grid has a size above 40. `/transverse` gives the reason at the side that has it. Over their [limits](web_limits.md#server-limits) in steps both still give an answer, which can be "undecided".
- `/rulings` and `/linearized` have [limits of their own](web_limits.md#server-limits), besides the time and memory limits of every computation. If a limit or Stop ends one of these pages, this does not mean that there are no rulings, or no augmentations.
- If the time limit, the memory limit or Stop ends `/stabilization`, this shows nothing: the pushoff can be a transverse stabilization or not. The same holds for `/transverse`: the pushoffs can be the same or different.

### Comparing links

- Give each side as a link name, a page's URL or its URL arguments, such as `4_1&auto_dgas=lch`.
- A side that gives only a link computes what the other side computes, without the options that belong to one link (`aug_fill_na`, `rsft_partition`, `sh_loop_class` and `sh_conjugacy_class`). If neither side asks for anything, both compute LCH and rulings mod 2 with `ruling_rho` 0 and 1 (`auto_dgas=lch&rulings=true`).
- When the two agree on everything, the page links to the same comparison with ruling polynomials, RSFT or LCH mod 3.
- In a URL, write each side's `&` as `%26`: `/compare?a=m3_1%26auto_dgas%3Dlch&b=4_1%26auto_dgas%3Dlch`.
- Only invariants of the unoriented link count as a difference: tb and |rot|, and for a knot the Alexander polynomial, whether it has augmentations, the polynomials, the numbers of homotopy classes and the rulings. The code picks each component's orientation from the diagram, so the sign of rot is not compared.
- For links, `/compare` shows the LCH polynomials and the rulings with rho other than 1 for reference only. They depend on how the Maslov potentials of the components are offset, which the code reads off the diagram. The same goes for polynomials from part of the augmentations (`aug_fill_na`), for a given `rsft_partition` and for `rsft_algebra=tensor`, where $d^2$ can fail.
- For knots without 1-handles, one row has the Alexander polynomial, which depends only on the smooth knot.
  - If it differs, the two are not even the same smooth knot, and `/moves` answers "different" for them without a search.
  - If it is equal, this shows nothing. `K14n15581` has the polynomial 1, as the unknot has, and a knot and its mirror image always have the same one.
  - If the page of one side gives [a reason instead](#what-the-results-page-shows), the row says "not computed" for it and does not count as a difference. If both do, there is no row.
- For knots without 1-handles, one row has the numbers of [homotopy classes](augmentations.md#homotopy-classes) of LCH augmentations by linearized polynomial, such as "4 with 2q + 4 + 1/q, 6 with q + 2". A side where `aug_fill_na` leaves augmentations out has no such numbers. The row then says "not computed" and does not count as a difference.
- With `spec_poly`, final pages that repeat are ignored, since the number of pages depends on the diagram: 2pqr + 2pq and 2pq count as equal. The page still shows both polynomials in full.
- An entry's name says which options it was computed with, so results with different options are not compared.
- Surgery and symplectic homology ranks are for reference only, since they are truncated. Where a table could not be computed, the page says why.
- Diagrams with different numbers of 1-handles are links in different 3-manifolds, so they count as different.

**Looking for moves.** If no invariant tells two knots apart, the page links to `/moves`. It looks for moves between the grids of the two knots, as `compare_legendrian_knots` does (see [Comparing Legendrian knots by their grids](comparing_knots.md)). This is for knots without 1-handles. There are three answers:

- **The same.** The program found moves and checked each one. The page links to the steps.
- **Different.** There are four reasons, and none of them needs a search for moves:
  - tb or |rot| differ.
  - The Alexander polynomials differ. Then the knots are different even as smooth knots, and the page gives both polynomials.
  - One knot has augmentations over $`\mathbb{Z}/2`$, and the other has none.
  - Both have augmentations, and their augmentation categories over $`\mathbb{Z}/2`$ differ. The page gives two numbers: how many isomorphism classes of augmentations of each knot have one and the same pattern of dimensions, or of products, of the cohomology of $`\mathrm{Hom}_+`$ (see [Telling two knots apart](code_explanation/augmentation_category.md#telling-two-knots-apart)).
- **Undecided.** The search found no moves, or a grid is [too large for it](web_limits.md#server-limits). This says nothing about the knots: they can be the same or different. This also happens for two diagrams of one knot, above all for larger diagrams. The page gives Python code for a larger search. If a grid is too large, it gives none, since the larger search cannot take that grid either.

The last two reasons need rotation number 0, and [diagrams that are not too large](web_limits.md#the-test-by-augmentations). They are about the Legendrian knots, and the smooth knots can be the same. The last one can tell some knots from their Legendrian mirrors, which `/compare` cannot do. The Legendrian mirror is the front reflected top to bottom. If no reason is found, this shows nothing, and the search for moves begins, unless a grid is too large for it.

`/compare` leaves out orientations, but the moves keep them. So the second knot is tried as it is drawn and with its orientation reversed, whenever tb and rot then agree with those of the first knot. The page says which of the two worked. The augmentations count as a reason only if they tell the first knot from the second one in both orientations.

The search has three rounds with different limits, and the [server limits](web_limits.md#server-limits) hold for it too. If it is stopped or reaches the time or memory limit, the page says so, and this shows nothing about the knots.

**Looking for moves between two links.** `/compare` also links to `/moves` for two links with the same number of components, from 2 to 6, if both have no 1-handles and no invariant in the table differs. The page works as `compare_legendrian_links` does (see [Comparing two links](comparing_knots.md#comparing-two-links)), but without orientations. The first link stays as it is drawn. For the second one, the page tries every choice of components to reverse, for example none, 0, 1, and both for two components. Components are numbered from 0, as `orientation_flips` counts them. The page shows the color of each number below the drawings. The answers:

- **The same.** The program found moves for one choice and checked each one. The page says which components of the second link are reversed, and links to the second link with these orientations. It also says which component goes to which in these moves, and links to the steps.
- **Different.** The links are different for every choice of orientations. There are four reasons:
  - The numbers of components differ.
  - No order of the components and no choice of orientations makes tb, rot and the linking numbers agree. The page has a table with these numbers for both links as they are drawn.
  - The Jones polynomials differ. Then the links are different even as smooth links, however they are oriented. The page gives both polynomials in $`t`$, where the unknot has the polynomial 1. For an even number of components the powers of $`t`$ are half-integers, such as $`t^{1/2}`$.
  - For two components with rotation number 0, the linearized polynomials over $`\mathbb{Z}/2`$ differ. They depend on a shift s, which moves the Maslov potential of component 1 against that of component 0. For both links the page lists the polynomials at each s. The last line has the polynomials at every other s, where s itself is in the powers of q. If a link has no augmentations at some s, the page says so. The two links are different because no fixed shift of the second one makes all lists agree. This is about the Legendrian links, and the smooth links can be the same.
- **Undecided.** This shows nothing: the links can be the same or different. The page names the choices of orientations that are left. It also gives Python code for a larger search, which tries only these. If a grid could become [too large](web_limits.md#server-limits) for some choice, the page says which searches it left out. If the larger search would find nothing new without such grids, there is no code.

The page also says which polynomials were not compared and why, for example the linearized polynomials of three components. It refuses diagrams with 1-handles or with more than 6 components.

### Comparing transverse pushoffs

For two knots without 1-handles, `/compare` links to `/transverse`, also when its table has differences: different Legendrian knots can have the same [transverse pushoff](transverse.md#from-a-grid-or-a-plat). This page asks whether the positive transverse pushoffs of the two knots are transversely isotopic.

**The orientations count.** Each knot has the orientation that `orientation_flips` in its own arguments gives. Two knots have four choices of orientations, and the answers can be different. The page lists the four choices, with rot and sl of both knots, and marks the present one. The others are links, and each has an answer of its own.

For each knot the page shows the orientation, the drawing, tb, rot, sl = tb − rot and a braid whose closure is the pushoff, with a button that copies its word. There are three answers:

- **Same.** The pushoffs are transversely isotopic. The page links to the moves that show it. This does not show that the Legendrian knots are the same. It shows that with these orientations they become Legendrian isotopic after enough negative stabilizations of both.
- **Different.** The pushoffs are not transversely isotopic. So the Legendrian knots with these orientations are not Legendrian isotopic. The page gives the reason, and what it shows about the smooth knots:
  - The self-linking numbers or the augmentation numbers differ. This shows nothing about the smooth knots.
  - The Alexander polynomials differ. Then the smooth knots are different, and the Legendrian knots are different with all orientations.
  - A negative flype joins the braids. Then the smooth knots are the same. The page links to the steps.
  - The closures of two braids with at most 3 strands are different as oriented knots. Without orientations they can still be the same.
- **Undecided.** This shows nothing: the pushoffs can be the same or different. The page says how many of the 5 augmentation numbers were left out because they need too many steps. A transverse knot and its transverse mirror always have equal augmentation numbers. In Python, `compare_transverse_knots` takes other primes and larger limits.

If the time limit, the memory limit or Stop ends the comparison, this shows nothing either. The page still shows the two knots and the four choices. [Transverse knots](transverse.md#reading-the-answer) says more about the answers.

## Examples

| Name | Diagram | What it is |
|---|---|---|
| `unknot` | `n_strands=2` | The standard Legendrian unknot, tb = -1. |
| `m3_1` | `n_strands=4&crossings=1,1,1` | The right-handed trefoil, tb = 1. |
| — (the atlas's first m(3_1); give the grid) | `grid_x=5,4,3,2,1&grid_o=2,1,5,4,3`, which gives 4 strands with crossings `1,2,0,2,0,2,1` | The same Legendrian knot type as `m3_1`, as a larger plat. |
| `polyfillable` | `n_strands=6&crossings=3,1,2,2,1,3,3` | A two-component [polyfillable link](https://arxiv.org/abs/1307.7998) (screenshot below). |
| `poly_double_trefoil` | `n_strands=8&crossings=5,1,1,3,2,4,3,3,2,4,3,1,5,5` | A polyfillable link of a pair of trefoils. |
| `m10_132_nv` | 6 strands, 22 crossings (below) | A Legendrian m(10_132) with non-vanishing contact homology, from [arXiv:1012.5038](https://arxiv.org/pdf/1012.5038.pdf). It is also the link that you get when a URL has arguments but names no link, such as `/?auto_dgas=lch`. |
| `m10_132_v` | 8 strands, 19 crossings (below) | A Legendrian m(10_132) with vanishing contact homology, from the same paper. |

<details>
<summary>Diagrams of <code>m10_132_nv</code> and <code>m10_132_v</code> (also in <code>data/links.json</code>)</summary>

- `m10_132_nv`: `n_strands=6&crossings=3,4,2,4,2,1,3,0,2,1,3,1,4,0,2,1,3,3,2,4,3,1`
- `m10_132_v`: `n_strands=8&crossings=5,6,3,2,6,4,2,5,3,1,4,0,2,1,4,1,3,5,1`

</details>

### Example: the trefoil over the integers

`http://127.0.0.1:5000/?n_strands=4&crossings=1,1,1&lch_signs=True` computes the LCH DGA of the trefoil over the integers (see [Signs](conventions.md#signs) and [t variables](conventions.md#t-variables)).

![Web results page for the trefoil with lch_signs=True: the main invariants, the Lagrangian resolution with the base point t0, the chords table, the classical invariants and the LCH generators with their gradings, integer differentials, which carry powers of t0, and disks, and the transverse pushoff for both orientations](../src/legendrian_links/web/static/screenshot_trefoil_signs.png)

Each term of the differentials is one disk. Here they all are, so each term in the table above can be matched to a picture:

<img src="figures/trefoil_all_disks.svg" width="80%" alt="The trefoil's ten disks, one shaded panel each, with + at positive corners and − at negative corners. Disks 0 to 2 give the terms of d{4}: {3}, {1} and {1}{2}{3}. Disks 3 to 5 give the terms of d{5}: {3}, {1} and {3}{2}{1}. Disks 8 and 9 give the terms of d{4} and d{5} without chords. Disks 6 and 7 have two positive corners each and are marked as not in LCH">

The + and − marks are corner types. A disk has a positive corner where it fills the left or right quadrant of a crossing, and a negative corner where it fills the upper or lower quadrant:

<img src="figures/corners.svg" width="80%" alt="The four kinds of corner at a crossing, each with the disk's quadrant shaded. 'l' and 'r' are positive corners, with the disk in the right quadrant (it starts there) or the left quadrant (it ends there). 'u' and 'd' are negative corners, with the disk in the lower quadrant (on its top boundary) or the upper quadrant (on its bottom boundary). The over-strand is the descending one">

### Example: a polyfillable link with the planar diagram algebra

`http://127.0.0.1:5000/?n_strands=6&crossings=3,1,2,2,1,3,3&auto_dgas=rsft` gives the polyfillable link:

![Web results page for the two-component polyfillable link with auto_dgas=rsft: the main invariants, the drawing with base points t0 and t1, the chords, the classical invariants, the linking matrix, the 14 RSFT generators with their differentials, and one table with the linearized polynomial 2q + 2 of each of the 3 augmentations and its values on the degree 0 generators (bilinearized not computed, since the algebra is commutative). The transverse pushoff is given only for knots](../src/legendrian_links/web/static/screenshot.png)

Add `spec_poly=True`, as in `http://127.0.0.1:5000/?n_strands=6&crossings=3,1,2,2,1,3,3&auto_dgas=rsft&spec_poly=True`, to replace the Poincaré polynomials by spectral sequence polynomials (see [Poincaré polynomials and spectral sequences](linearized_homology.md#poincaré-polynomials-and-spectral-sequences)):

![The RSFT augmentations on the same page with spec_poly=True: the spectral sequence polynomial 2pqr + 2pq + 2pr + 2p of each augmentation](../src/legendrian_links/web/static/spec_poly_screenshot.png)

### Drawing without computing

To draw a plat of any size without computing disks or DGAs, add `lazy_disks=True` ("Only draw it" in the form): `http://127.0.0.1:5000/?n_strands=6&crossings=3,1,2,2,1,3,3&lazy_disks=True`.

- Leaving out `auto_dgas` without `lazy_disks=True` still computes the disks.
- With `lazy_disks=True`, `auto_dgas`, `lch_signs`, `surgery_ch` and `sh` are not computed, and a note says so. `rulings` still is, since it needs no disks.
