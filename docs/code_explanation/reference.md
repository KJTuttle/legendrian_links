# Conventions, limitations and references

[Documentation](../README.md) · [How the code works](../code_explanation.md) · Previous: [Code architecture](architecture.md)

This page is for looking things up. Papers that the text names without a link are in the [references](#15-references).

- [13. Conventions in one place](#13-conventions-in-one-place)
- [14. Known limitations and open questions](#14-known-limitations-and-open-questions)
- [15. References](#15-references)

## 13. Conventions in one place

| Topic | Convention |
|---|---|
| Strand heights | Strand 0 is at the top; $`y`$ grows downwards. In the code $`y`$ is this height, not the coordinate $`y = dz/dx`$ ([section 2.3](diagrams.md#23-from-the-front-to-the-lagrangian-projection-ngs-resolution)). A cusp between strands $`i`$ and $`i + 1`$ is at height $`i + 0.5`$. |
| Front crossings | Entry $`k`$ means strands $`k`$ and $`k + 1`$ cross. |
| Copies | `n_copy` builds the front n-copy, with no Morse function ([section 2.5](diagrams.md#25-n-copies)). The augmentation category uses NRSSZ's Morse-perturbed $`m`$-copy, written as matrices and never built ([section 6.6](augmentation_category.md#66-the-augmentation-category)). |
| Columns | `x = 0` holds the left cusps; then one column per front crossing, per 1-handle half twist crossing, and per right cusp; the last column holds the right ends. |
| Chord names | A chord is named `{x}` by its column. `top_line_segment` is the upper end of the Reeb chord, which goes down across the crossing in the drawing. |
| Chord sign | $`+1`$ if the two strands point the same way (both left to right or both right to left), $`-1`$ otherwise. |
| Maslov potential | Even on strands oriented left to right, odd on strands oriented right to left. |
| Grading of a chord | `μ(top_line_segment) - μ(bottom_line_segment)`. |
| Base points | One per component, on its topmost segment in column 0, at the right end (`x = 1`). Only disks that start at a left cusp, or at a 1-handle on the left, pass one. |
| $`t_j`$ | Counted when a disk's counterclockwise boundary passes the base point: `+1` with the orientation, `-1` against it. $`\vert t_j \vert = -2\,\mathrm{rot}_j`$. |
| Disk words | Negative corners in counterclockwise order, starting after the positive corner. |
| Disk signs (over $`\mathbb{Z}`$) | Product of orientation signs of the corners, as in Etnyre and Ng. |
| Signs of $`h`$ ($`L_\infty`$ operations) | Ng's (arXiv:2311.14614v2, Definition 2.15), not those of the row above. The LCH differential, made commutative, becomes $`\ell_1`$ after $`q_j \mapsto -q_j`$ for every chord of even degree ([section 5.5](contact_homology.md#55-ngs-l-infinity-operations)). |
| Numbering in the $`L_\infty`$ modules | From 1, as in the paper: $`q_k`$ and $`p_k`$ belong to `pd.chords[k - 1]`, and $`t_i`$ to component $`i - 1`$, so it is $`t_{i-1}`$ of the LCH DGA. |
| Augmentations | Over $`\mathbb{Z}/p`$, with every $`t_j = -1`$ unless `t_values` says otherwise. `None` in a compressed augmentation means "any value". |
| Bilinearized differential | $`\varepsilon_1`$ on factors to the left of the kept factor, $`\varepsilon_2`$ on factors to the right. |
| Poincaré polynomials | $`\sum_k \dim H_k \, q^k`$. |
| Spectral sequence polynomials | Coefficient of $`r^k p^f q^d`$ is $`\dim E_{k+1}`$ in filtration $`f`$ and degree $`d`$, where $`E_{k+1}`$ is the homology of $`d_k`$, which lowers the filtration by $`k`$. |
| PDA words | Written $`\{x_1, \dots, x_l\}`$; composable means $`\mathrm{top}(x_i) = \mathrm{bottom}(x_{i+1})`$; coefficients in $`\mathbb{Z}/2`$. |
| Surgery quiver DGA | A word $`c_1 c_2`$ is composable when $`\mathrm{bottom}(c_1) = \mathrm{top}(c_2)`$, the opposite order to `Chord.is_composable_with`. |
| Symplectic homology degrees | $`LH^{\mathrm{Ho}}_j = SH^{2 - j}(X)`$; the unit is in $`j = 2`$. |
| Grids as X and O | Entry $`i`$ is the row of the X (or O) in column $`i`$, numbered from 1, rows from the bottom (Chongchitmate and Ng, gridlink). |
| Grids as corners | Lists of `(column, row)` in order around each component, numbered from 0, rows from the top. |
| Grid to front | Rotate $`45^\circ`$ counterclockwise: northwest corners are left cusps, southeast corners right cusps, the vertical segment is in front. Petkova and Schwartz grids: reverse X and O and use `one_based=False`. |

**Words for programmers.** The topological words these pages use most, in code terms.

| Word | In the code |
|---|---|
| strand | one of the `n_strands` horizontal lines of the plat, numbered from 0 at the top |
| line segment | the part of a strand in one column, a `LineSegment` from `(x, y_left)` to `(x + 1, y_right)` ([section 2.3](diagrams.md#23-from-the-front-to-the-lagrangian-projection-ngs-resolution)) |
| column | the strip from `x` to `x + 1`; each crossing has its own ([section 2.3](diagrams.md#23-from-the-front-to-the-lagrangian-projection-ngs-resolution)) |
| component | one closed curve of the link; `knot_label` of a line segment |
| chord (Reeb chord) | a crossing of the resolved diagram, a `Chord`, named `{x}` by its column |
| pure / mixed chord | both ends on one component / on two different components |
| generator | a letter of a DGA: a chord, a 1-handle generator `Cp_i_j_l`, or (for the PDA) a word |
| degree, grading | the integer attached to a generator ([section 3.2](diagrams.md#32-gradings-of-chords)); "grading" is the function, "degree" its value |
| disk | a rigid holomorphic disk, found as a path in the disk segment graph ([section 4](diagrams.md#4-disks)) |
| disk segment | the part of a disk in one column, a `DiskSegment` ([section 4.2](diagrams.md#42-slicing-disks-into-columns)) |
| word | a product of generators; for the PDA, an admissible cyclic word of chords ([section 9.2](planar_diagram_algebra.md#92-generators-admissible-cyclic-words)) |
| block | a group of components that the PDA treats as one ([section 9.2](planar_diagram_algebra.md#92-generators-admissible-cyclic-words)) |
| augmentation | a solution of the polynomial equations of [section 6.1](augmentations.md#61-what-an-augmentation-is), a dict from degree 0 generators to values mod $`p`$ |
| level | a filtration level (PDA word length, [section 9.2](planar_diagram_algebra.md#92-generators-admissible-cyclic-words)), or a handle level $`p`$ of $`c^p_{ij;l}`$ ([section 8](contact_homology.md#8-links-in-connected-sums-of-s1-x-s2-1-handles)) |
| weight | an action weight of a generator or word ([section 11.2](surgery.md#112-why-the-code-needs-action-weights)) |
| cap | the largest weight kept, `max_weight` ([section 11.2](surgery.md#112-why-the-code-needs-action-weights)) |

**Symbols with more than one meaning.** Some letters are used for several things. The meaning is always local to a
section, but readers jumping between sections should watch for these.

| Symbol | Meanings |
|---|---|
| $`y`$ | the coordinate $`dz/dx`$ of $`\mathbb{R}^3`$; the height of a strand in the code; the vertical coordinate of the resolved diagram ([section 2.3](diagrams.md#23-from-the-front-to-the-lagrangian-projection-ngs-resolution)); the generators $`y^{ij}`$ and the morphism $`y^+`$ of the augmentation category ([section 6.6](augmentation_category.md#66-the-augmentation-category)); a saddle in the heart example ([section 10.2](planar_diagram_algebra.md#102-the-convention)) |
| $`x`$ | a column; a degree 0 variable $`x_i`$ ([section 6.1](augmentations.md#61-what-an-augmentation-is)); the generators $`x^{ij}`$ and the morphism $`x^+`$ of the augmentation category ([section 6.6](augmentation_category.md#66-the-augmentation-category)); a maximum in the heart example; the chord letter of the one-relator shape ([section 11.8](symplectic_homology.md#118-splitting-by-conjugacy-class)) |
| $`X`$, $`Y`$ | the matrices of the generators $`x^{ij}`$ and $`y^{ij}`$ ([section 6.6](augmentation_category.md#66-the-augmentation-category)); the 4-manifold $`X`$ and the 3-manifold $`Y = \partial X`$ after surgery ([section 11](surgery.md#11-contact-homology-after-legendrian-surgery)); the X of a grid ([section 2.6](diagrams.md#26-grid-diagrams-as-input)) |
| $`m`$ | the modulus of a $`\mathbb{Z}/m`$ grading and the number of degree 0 variables ([section 6.1](augmentations.md#61-what-an-augmentation-is)); the $`m`$-copy and the operations $`m_k`$ of the augmentation category ([section 6.6](augmentation_category.md#66-the-augmentation-category)) |
| $`k`$ | a degree; the index of a chord $`a_k`$ and the number of inputs of $`m_k`$ ([section 6.6](augmentation_category.md#66-the-augmentation-category)); the number of 1-handles in $`\#^k (S^1 \times S^2)`$ |
| superscripts | a copy index in $`a_k^{ij}`$ and $`t^1, \dots, t^m`$ ([section 6.6](augmentation_category.md#66-the-augmentation-category)), not a power; the handle level $`p`$ of $`c^p_{ij;l}`$ ([section 8](contact_homology.md#8-links-in-connected-sums-of-s1-x-s2-1-handles)) |
| $`t`$, $`\tau`$ | $`t_j`$ is the base point variable of component $`j`$ ([section 5.3](contact_homology.md#53-the-variables-t_j)); `('t', i)`, written $`\tau_i`$, is the empty loop of the Hochschild complex ([section 11.6](symplectic_homology.md#116-symplectic-homology)) |
| $`p`$ | a prime (`coeff_mod=p`); the handle level of $`c^p_{ij;l}`$ ([section 8](contact_homology.md#8-links-in-connected-sums-of-s1-x-s2-1-handles)); the filtration variable of spectral sequence polynomials ([section 10.2](planar_diagram_algebra.md#102-the-convention)); a word in handle letters ([section 11.7](symplectic_homology.md#117-the-laurent-handle-model)) |
| $`q`$ | the degree variable of Poincaré polynomials; the size of a finite field $`\mathbb{F}_q`$ (sections [6.4](augmentations.md#64-rulings-counting-augmentations-without-solving) and [6.7](augmentation_category.md#67-homotopy-cardinality)); a word in handle letters ([section 11.7](symplectic_homology.md#117-the-laurent-handle-model)); the name of a `QuiverDGA` in the examples of section 11.3 |
| $`r`$ | the page variable ([section 10.2](planar_diagram_algebra.md#102-the-convention)); a growth profile $`r(W)`$ ([section 11.5](surgery.md#115-proofs-of-vanishing-and-growth-rates)); $`2r`$ in a grading mod $`2r`$ ([section 8](contact_homology.md#8-links-in-connected-sums-of-s1-x-s2-1-handles)) |
| $`\mathrm{rot}`$ | the rotation number; the rotation $`\mathrm{rot}(w, i)`$ of a word ([section 11.6](symplectic_homology.md#116-symplectic-homology)) |
| $`R`$ | Henry and Rutherford's ruling polynomial; the rank count $`R(a, b)`$ ([section 10.3](planar_diagram_algebra.md#103-how-the-code-computes-the-pages)); the ring of idempotents ([section 11.6](symplectic_homology.md#116-symplectic-homology)); a relator ([section 11.8](symplectic_homology.md#118-splitting-by-conjugacy-class)) |
| $`B`$ | the ball $`B^4`$; the boundaries $`B^k_f`$ ([section 10.3](planar_diagram_algebra.md#103-how-the-code-computes-the-pages)); the algebra $`B = k[F] * T(V)`$ and a word $`B`$ (sections [11.7](symplectic_homology.md#117-the-laurent-handle-model) and [11.8](symplectic_homology.md#118-splitting-by-conjugacy-class)) |
| $`\rho`$ | the modulus of the grading of rulings and augmentations ([section 6.4](augmentations.md#64-rulings-counting-augmentations-without-solving)) |
| number of components | $`c`$ in [section 6.4](augmentations.md#64-rulings-counting-augmentations-without-solving), $`l`$ in sections [6.5 to 6.7](augmentation_category.md), $`s`$ in sections [5.1](contact_homology.md#51-the-dga) and [6.2](augmentations.md#62-setting-t_j---1), $`r`$ in [section 2.10](transverse.md#210-transverse-links), after the papers that each section follows |
| $`c`$ | a chord; the number of components ([section 6.4](augmentations.md#64-rulings-counting-augmentations-without-solving)); $`c_k = \dim CH_k(B^4)`$ ([section 11.1](surgery.md#111-the-mathematics)); the internal generators $`c^p_{ij;l}`$ ([section 8](contact_homology.md#8-links-in-connected-sums-of-s1-x-s2-1-handles)) |
| $`w`$ | a PDA word ([section 9](planar_diagram_algebra.md#9-the-planar-diagram-algebra-rsft-in-the-code)); an action weight $`w(c)`$ ([section 11.2](surgery.md#112-why-the-code-needs-action-weights)); a maximum in the heart example; a Hochschild word ([section 11.6](symplectic_homology.md#116-symplectic-homology)) |
| top, bottom | the upper and lower ends of a chord ([section 2.3](diagrams.md#23-from-the-front-to-the-lagrangian-projection-ngs-resolution)), and the components there (sections [9](planar_diagram_algebra.md#9-the-planar-diagram-algebra-rsft-in-the-code) and [11](surgery.md#11-contact-homology-after-legendrian-surgery)); composability uses them in opposite orders in the PDA ([section 9.2](planar_diagram_algebra.md#92-generators-admissible-cyclic-words)) and in the quiver DGA ([section 11.3](surgery.md#113-the-steps-in-code)) |

## 14. Known limitations and open questions

- **The PDA in the tensor algebra.** With the current ordering of output words, $`\partial^2 \neq 0`$ in the tensor
  algebra on some links. Whether another ordering fixes this, and so which algebra the code should use, is open
  ([section 9.5](planar_diagram_algebra.md#95-which-algebra)). The commutative algebra is the default for now.
- **PDA coefficients.** The PDA is computed mod 2 only. Integer coefficients need orientation signs for disks with
  several positive corners, which need theoretical work. Ng's Legendrian RSFT is not implemented. The PDA with
  1-handles is refused (`NotImplementedError`): Avdek's planar diagram algebra (arXiv:2205.13031) is defined for
  contactizations $`\mathbb{R} \times W`$, which $`\#^k(S^1 \times S^2)`$ is not, and Ekholm and Ng
  (arXiv:1307.8436) treat 1-handles only for LCH. Partitions coarser than the finest grade the chords between two
  components of one block with the components' own Maslov potentials. That is one choice of Avdek's connecting paths
  and framing data (his section 2.4.1); other choices shift those degrees, and the code offers no way to make them
  (the finest partition does not depend on this choice).
- **$`L_\infty`$ operations.** `algebra/l_infinity.py` and `l_infinity_plat.py` compute Ng's $`\ell_k`$ on the
  commutative algebra of a pointed link in $`\mathbb{R}^3`$, over $`\mathbb{Q}`$ ([section 5.5](contact_homology.md#55-ngs-l-infinity-operations)). They do not cover
  1-handles, the noncommutative and cyclic versions, or more than one base point on a component of a plat. What is
  proven: symmetry, the Leibniz rule and the relations over a field of characteristic other than 2, and invariance under
  Legendrian isotopy of the structure up through $`\ell_2`$ over a field of characteristic 0.
- **The Poisson bracket on homology.** `algebra/l_infinity_h0.py` computes it in degree 0 only ([section 5.6](contact_homology.md#56-the-poisson-bracket-on-h_0)). It refuses
  links with some $`|t_i| \neq 0`$ (for a plat, a component with rotation number other than 0) and diagrams where chords
  of negative degree are left after removing pairs, which is common. A refusal does not show anything about the link, and
  another diagram of it can work. A pair is only removed when the coefficient of $`q_b`$ in $`\ell_1(q_a)`$ is a rational
  number times a monomial in the $`t_i^{\pm 1}`$. `check_map` checks given maps and does not search for isomorphisms.
- **Augmentations of links.** By default only augmentations with every $`t_j = -1`$ are found. `t_values='all'`
  tries every choice of units, one DGA each, so bilinearized homology only pairs augmentations with the same $`t`$
  values ([section 6.2](augmentations.md#62-setting-t_j---1)).
- **1-handles.** Augmentations and (bi)linearized homology work with 1-handles in the $`\mathbb{Z}`$ graded
  truncated model, but `compute_surgery_ch` refuses 1-handles. The LCH DGA truncates the internal generators by
  degree, which does not work when the grading is mod 2 or mod $`2r`$. Etgü and Lekili's finite model, which
  symplectic homology already uses as an option, is a possible fix.
- **Surgery.** Action weights are combinatorial, not true actions, and stability is evidence, not proof. The
  connecting map $`\delta`$ is not computed, so the result is a pair of bounds. Growth fits come from a few caps and
  are estimates. A DGA after cancellation is quasi-isomorphic to the original but is not meant for augmentations.
- **Symplectic homology.** The Hochschild differential corrects two misprints in Bourgeois, Ekholm and Eliashberg's
  (4-4) and (4-5), which as printed give $`\partial^2 \neq 0`$ ([section 11.6](symplectic_homology.md#116-symplectic-homology)); the signs used are checked by
  $`\partial^2 = 0`$ and against the bar complex. The Hopf link's ranks match Etgü and Lekili's ([section 11.6](symplectic_homology.md#116-symplectic-homology)) in
  degrees 0 to 6; degrees 7 and 8 reach
  the predicted 2 at cap 30 but are not yet stable there. A rank that is stable at 0 can still hide a class born above
  the cap: the degree-2 class of $`T^*\Sigma_2`$ is a stable 0 from cap 9 to cap 17 and is born at weight 18 to 22
  ([section 11.8](symplectic_homology.md#118-splitting-by-conjugacy-class)).
- **Rulings.** For links, comparing ruling polynomials with the default augmentation counts needs every choice of
  $`t_j`$, not only $`t_j = -1`$ ([section 6.4](augmentations.md#64-rulings-counting-augmentations-without-solving)).
- **Grids.** Plats made from grids are usually larger than plats drawn by hand, which makes the disk and augmentation
  searches slower.
- **Comparing knots by grid moves.** `compare_legendrian_knots` takes knots, not links, and no diagrams with
  1-handles. Apart from a difference of tb or rot, `'different'` rests on the caller's word that the symmetry group of
  the knot is trivial ([section 2.8](comparing_knots.md#28-testing-for-a-trivial-symmetry-group) is about how to find out). The search can miss links: it uses at most
  `max_stabilizations` stabilizations of the larger grid,
  all of one type and at the X of the first column, and stops at `max_grids`. With `find_steps` it can miss helper grids,
  and it keeps their size, so knots whose grids have different sizes do not meet in it. The grid made from a plat need
  not become the smallest one of its knot. So `'undecided'` shows nothing about the knots ([section 2.7](comparing_knots.md#27-comparing-legendrian-knots-by-grid-moves)).
- **Comparing links.** `compare_legendrian_links` takes oriented links with 2 to 6 components in $`\mathbb{R}^3`$, and
  `'undecided'` shows nothing about them. The Jones polynomials are left out if a plat has more than 16 strands. The
  linearized polynomials are used only for two components with rotation number 0, over $`\mathbb{F}_2`$. They are left out
  for more than `max_augmentations` augmentations at one shift, by default 10,000, and at the limits of the sweeps, with
  at most 10,000 terms of the differential. The search for moves is not complete. It adds at most `max_stabilizations`
  further stabilizations to each grid, each at the X of the first column of a component, and takes no grids that could
  grow beyond size 255. `max_grids` holds for each search on its own, so the total time grows with the number of pairs of
  stabilized grids. For six components that no number tells apart there are up to 72 pairs with one further
  stabilization. A `'same'` does not say which component goes to which, but `move_steps.component_order` finds it for its
  moves ([section 2.7](comparing_knots.md#comparing-two-links)).
- **The search for moves in the web app.** `/moves` has the limits of `compare_legendrian_knots`, and fixed rounds with
  small limits. It can stay undecided for two diagrams of one knot, above all for larger diagrams. It never uses Theorem
  4.2. So it tells knots apart only by tb and $`|\mathrm{rot}|`$, the Alexander polynomial, and the augmentations over
  $`\mathbb{F}_2`$ of knots with rotation number 0 ([section 2.7](comparing_knots.md#27-comparing-legendrian-knots-by-grid-moves)),
  and it takes no grid above size 254. For links it has the limits of `compare_legendrian_links`, again with fixed
  rounds, and it leaves out each search that could need a grid above size 255
  ([section 2.7](comparing_knots.md#two-links-in-the-web-app)).
- **The test for a trivial symmetry group.** `trivial_symmetry_test` takes knots, not links, and uses only the Alexander
  polynomial. It often stays `'undecided'`, mostly because the polynomial allows a period 2, and always for a polynomial
  that is a product of cyclotomic ones or has a degree above 54. It never shows that a group is not trivial. `'trivial'`
  rests on the caller's word that the knot is hyperbolic. `angle_structure` can prove this from a triangulation, which
  has to come from another program ([section 2.8](comparing_knots.md#28-testing-for-a-trivial-symmetry-group)).
- **Transverse knots.** `compare_transverse_knots` answers `'same'`, `'different'` or `'undecided'`, and `'undecided'`
  shows nothing about the knots. If both shortened braids have at most 3 strands, it is `'undecided'` only at a step
  limit. With more strands `'same'` is found only if the shortened braids are conjugate or if the search finds a chain
  of braid moves between them. This search is not complete, and a failed search proves nothing: a chain can need braids
  with more strands than the search looks at, moves on words that it does not list, or more steps than `max_move_steps`.
  `/transverse` in the web app uses the defaults, takes no grid above size 40, and answers for one choice of orientations
  at a time.
  On 8 and more strands the search for a conjugation can reach its limit. The code can tell a transverse knot from its
  transverse mirror only if the shortened braids have at most 3 strands. For `'different'` with more strands it uses
  only $`sl`$ and the hat version of Ng's transverse homology in degree 0, over $`\mathbb{F}_p`$ for the $`p`$ in
  `primes`. The full differential graded algebra is not computed. The answers for closed 3-braids rest on the theorems
  and on Table II of Birman and Menasco, which the code does not prove. Numbers of braids with many strands or long
  words can need more than `max_steps`, and are then left out and listed. `Braid.shortened()` need not find the shortest
  word ([section 2.9](transverse.md#29-transverse-knots-braids-and-augmentation-numbers)). Plats with 1-handles are refused.
- **Transverse stabilizations.** `decide_stabilization` answers `'yes'`, `'no'` or `'undecided'`, and `'undecided'`
  proves nothing about the knot. The search for a chain is not complete, for the same reasons as above. A `'no'` needs an
  augmentation number that is not 0 at a $`\mu \neq -1`$, and for the given primes all of them can be 0 for a knot that
  is not a stabilization. Only the hat version is used, and only over $`\mathbb{F}_p`$. Links are refused.
  The web app tests only the pushoff of a Legendrian knot whose diagram has a grid of size at most 40, and always with
  the default limits.
- **Transverse links.** `compare_transverse_links` has the same three answers, and `'undecided'` shows nothing about the
  links. `'same'` has the same limits as for knots with more than 3 strands. The classification of closed 3-braids is
  not used, also not for a link with one component, so for knots `compare_transverse_knots` can decide more. For
  `'different'` it also uses only the hat version in degree 0, leaves out and lists the numbers that need more than
  `max_steps`, and refuses plats with 1-handles. Its relations come from the whole word and not from two halves of it as
  those for knots, so they can be much larger. There are $`(p - 1)^{2r}`$ numbers for $`r`$ components ([section 2.10](transverse.md#210-transverse-links)).
- **The moves behind an answer.** `describe_steps` and `save_steps` show only answers that rest on moves, and raise
  `ValueError` for `'undecided'` and for a `'different'` by numbers or by knot types. The search for small moves between
  two words can end without a path, and then the page shows one large step. The moves need not be the fewest ones. The
  shortening of a braid is described in words and not shown as steps. For links, how a plat becomes a grid and a grid a
  braid is described in words too ([section 2.11](comparing_knots.md#211-the-moves-behind-an-answer-step-by-step)).
- **The list of the rulings.** `normal_rulings` and `save_rulings` take plats in $`\mathbb{R}^3`$, and raise `ValueError`
  with 1-handles. They list at most `max_rulings` rulings, by default 100, and always give the number of all. They do not
  give the returns of a ruling or its number of augmentations. A page has one $`\rho`$ ([section 6.4](augmentations.md#64-rulings-counting-augmentations-without-solving)).
  In the web app the limits are the defaults. A link over `max_pairings` gets no page, which does not mean that it has no
  rulings.
- **The page of the linearized homology.** `save_linearized_homology` takes plats in $`\mathbb{R}^3`$ whose components all
  have rotation number 0, over a field $`\mathbb{F}_p`$, with $`\mathbb{Z}`$-graded augmentations at $`t_j = -1`$. It
  raises `ValueError` for 1-handles and for other rotation numbers. By default it takes at most 10,000 augmentations and
  shows 10 for each polynomial. It does not show the bilinearized homology of two different augmentations ([section 7.2](linearized_homology.md#72-how-the-code-computes-it)).
  In the web app the page is always about all augmentations. The limits are the defaults. A link over a limit gets no
  page, which does not mean that it has no augmentations.
- **Obstructions to Lagrangian cobordisms.** `cobordism_test` only looks for reasons against a cobordism. When it finds
  none, that shows nothing: it does not mean that a cobordism exists. It takes knots in $`\mathbb{R}^3`$ with rotation
  number 0, not links and no diagrams with 1-handles, and speaks only about exact Lagrangian cobordisms that are
  connected and orientable and have Maslov number 0. The last two tests use only the fields $`\mathbb{F}_p`$ for the
  $`p`$ in `primes`, by default $`\mathbb{F}_2`$, and are skipped for knots with too many augmentations or classes. They
  compare numbers of classes and dimensions, and no products ([section 7.4](linearized_homology.md#74-obstructions-to-lagrangian-cobordisms)).
- **Homology over the integers.** `integral_homology` and `integral_augmentations` take the $`\mathbb{Z}`$-graded DGA of a
  knot in $`\mathbb{R}^3`$ with rotation number 0 at $`t = -1`$, not links and no diagrams with 1-handles. The search finds
  the augmentations with values up to a bound, and there can be infinitely many others. If it finds none, or none with
  torsion, that shows nothing about the others. `DGA.proves_no_torsion` can prove that no integer augmentation has torsion
  in its linearized homology. Its answer `'not decided'` shows nothing about the knot. Nothing decides whether
  two integer augmentations are homotopic
  ([section 7.5](linearized_homology.md#75-homology-over-the-integers-and-its-torsion)).
- **Speed.** Augmentation counts can be astronomically large, and
  even compressed augmentations can expand a lot. Sympy is slow for large polynomials, and for polynomials in about
  300 variables its substitution code can hit Python's recursion limit ([Troubleshooting](../troubleshooting.md#recursion-limits) explains the workaround).
- **Augmentation category.** `aug_category` is for knots and links with one base point on each component and no
  1-handles, after Propositions 4.14 and 4.26 of NRSSZ. `m_k` evaluates the higher operations on given vectors, and
  nothing else in the library uses them. `nrss_check` is for knots and `nrss_check_link` for links, both with rotation
  numbers 0 and $`\mathbb{Z}`$ gradings. Isomorphisms and $`|\mathrm{Aut}\,\varepsilon|`$ are found by listing at most
  $`2^{16}`$ elements, and refused above that. Unless `grading_mod` is 1 the list has at most $`p^l`$ elements for $`l`$
  components; with `grading_mod` 1 it can be all of $`H^0\,\mathrm{Hom}_+`$ ([section 6.6](augmentation_category.md#66-the-augmentation-category)). `isomorphism_class_size` and
  `homotopy_class_counts` need $`\mathbb{Z}`$ gradings. `distinguishing_value` is for knots. It compares the dimensions and
  the products on each $`\mathrm{End}(\varepsilon)`$, but not products of different augmentations or Massey products, and
  when it finds no difference that shows nothing about the knots.
- **The cylinder.** The Baues–Lemaire cylinder (`DGA.get_cylinder`) is a DGA with three copies $`x_L`$, $`x_R`$ and
  $`x_H`$ of each generator, built so that an augmentation of it is two augmentations of the original DGA (on the
  $`x_L`$ and on the $`x_R`$) together with a homotopy between them (on the $`x_H`$). It inserts no Koszul signs, so
  $`\partial^2 = 0`$ holds only mod 2, and it raises `NotImplementedError` unless `coeff_mod=2`.

## 15. References

**Legendrian contact homology and its computation**

- J. Etnyre and L. Ng, *Legendrian contact homology in R^3*, [arXiv:1811.10966](https://arxiv.org/abs/1811.10966).
  The main reference for LCH, signs, $`t`$ variables, augmentations and linearized homology.
- L. Ng, *An L-infinity structure for Legendrian contact homology*,
  [arXiv:2311.14614](https://arxiv.org/abs/2311.14614); numbers as in v2. The operations $`\ell_k`$ of [section 5.5](contact_homology.md#55-ngs-l-infinity-operations),
  their identities (Propositions 3.4 and 3.6), the Poisson bracket on homology of [section 5.6](contact_homology.md#56-the-poisson-bracket-on-h_0) (Corollary 3.7) and their
  invariance (Propositions 5.3, 5.4 and 5.6).
- J. Etnyre, L. Ng and J. Sabloff, *Invariants of Legendrian knots and coherent orientations*,
  [arXiv:math/0101145](https://arxiv.org/abs/math/0101145). The homology of the commutative algebra over $`\mathbb{Q}`$
  does not change when a cancelling pair is added (Theorem 3.14 and its proof, [section 5.6](contact_homology.md#56-the-poisson-bracket-on-h_0)).
- Yu. Chekanov, *Differential algebra of Legendrian links*, Invent. Math. 150 (2002). Destabilization, used for
  cancelling generators ([section 11.4](surgery.md#114-cancelling-generators)). The dimensions of the linearized homology of all augmentations as an invariant
  (Lemma 4.1 of the preprint [arXiv:math/9709233](https://arxiv.org/abs/math/9709233); [section 2.7](comparing_knots.md#comparing-two-links)).
- L. Ng, *Computable Legendrian invariants*, [arXiv:math/0011265](https://arxiv.org/abs/math/0011265); numbers as in v2.
  Simple fronts and the resolution from fronts to Lagrangian diagrams. The polynomials of oriented links with all
  gradings, for augmentations that are 0 on the mixed chords (Definition 2.22 and Theorem 2.23). The augmentations in the
  comparison of two links need not be 0 there ([section 2.7](comparing_knots.md#comparing-two-links)).
- F. Bourgeois and B. Chantraine, *Bilinearised Legendrian contact homology and the augmentation category*,
  [arXiv:1210.7367](https://arxiv.org/abs/1210.7367). Bilinearized homology and its invariance (Theorem 1.1,
  [section 7.1](linearized_homology.md#71-the-idea)).
- R. Lipshitz and L. Ng, *Torsion in linearized contact homology for Legendrian knots*,
  [arXiv:2308.13482](https://arxiv.org/abs/2308.13482); numbers as in v2. The torsion of $`m(8_{21})`$ and of a family of
  knots (Sections 2.2.1 and 2.3.1), and knots whose chords have degree at least 0 (Proposition 2.9; [section 7.5](linearized_homology.md#75-homology-over-the-integers-and-its-torsion)).
- F. Bourgeois and S. Connolly, *On torsion in (bi)linearized Legendrian contact homology in dimension 3*,
  [arXiv:2510.22360](https://arxiv.org/abs/2510.22360); numbers as in v1. The form of the linearized homology over
  $`\mathbb{Z}`$ (Theorem 1.1), the duality of the torsion (Corollary 2.2) and Example 4.1 ([section 7.5](linearized_homology.md#75-homology-over-the-integers-and-its-torsion)).
- D. Bar-Natan, *Fast Khovanov homology computations*, [arXiv:math/0606318](https://arxiv.org/abs/math/0606318); numbers
  as in v1. Cancelling a pair of generators by Gaussian elimination (Lemma 4.2, [section 7.2](linearized_homology.md#72-how-the-code-computes-it)).
- P. Melvin and S. Shrestha, *The nonuniqueness of Chekanov polynomials of Legendrian knots*, Geom. Topol. 9 (2005).
  The two linearized polynomials of $`m(8_{21})`$ in the tests ([section 12.5](architecture.md#125-tests)).
- S. Sivek's `lch.sage`, the Sage program that the augmentation search was adapted from.
- S. Sivek, *A bordered Chekanov-Eliashberg algebra*, [arXiv:1004.4929](https://arxiv.org/abs/1004.4929); numbers as in
  v2. Cutting a front into pieces and gluing their DGAs, over $`\mathbb{Z}/2`$ (Theorem 2.14, [section 5.7](contact_homology.md#57-building-the-differential-by-a-sweep-of-the-front)).

**1-handles**

- T. Ekholm and L. Ng, *Legendrian contact homology in the boundary of a subcritical Weinstein 4-manifold*,
  [arXiv:1307.8436](https://arxiv.org/abs/1307.8436). LCH in $`\#^k (S^1 \times S^2)`$, 1-handle generators and their
  differentials.
- R. Gompf, *Handlebody construction of Stein surfaces*, Ann. of Math. 148 (1998). Gompf standard form and rotation
  numbers with 1-handles ([section 8](contact_homology.md#8-links-in-connected-sums-of-s1-x-s2-1-handles)).

**Augmentations, rulings and the augmentation category**

- D. Fuchs, *Chekanov–Eliashberg invariant of Legendrian knots: existence of augmentations*, J. Geom. Phys. 47
  (2003), and J. Sabloff, *Augmentations and rulings of Legendrian knots*, Int. Math. Res. Not. 2005,
  [arXiv:math/0409032](https://arxiv.org/abs/math/0409032). A front has a normal ruling exactly when its DGA has an
  augmentation ([section 6.4](augmentations.md#64-rulings-counting-augmentations-without-solving)). Sabloff's section 2.1 puts every front in plat position ([section 2.2](diagrams.md#22-plat-diagrams)).
- C. Leverson, *Augmentations and rulings of Legendrian knots*, [arXiv:1403.4982](https://arxiv.org/abs/1403.4982).
  Even graded augmentations of knots send $`t`$ to `-1` (Theorems 1.1 and 3.1); odd graded ones need not
  (Theorem 1.2, [section 6.2](augmentations.md#62-setting-t_j---1)).
- C. Leverson, *Augmentations and rulings of Legendrian links in* $`\#^k(S^1 \times S^2)`$, Pacific J. Math. 288
  (2017), [arXiv:1510.06071](https://arxiv.org/abs/1510.06071). For links, only the product of the $`t_j`$ is fixed
  (Theorem 1.1, Example 2.10); rulings with 1-handles ([section 6.4](augmentations.md#64-rulings-counting-augmentations-without-solving)).
- M. Henry and D. Rutherford, *Ruling polynomials and augmentations over finite fields*,
  [arXiv:1308.4662](https://arxiv.org/abs/1308.4662). Augmentations of links. Ruling polynomials fix the number of
  augmentations over every finite field (Theorem 1.1, [section 6.4](augmentations.md#64-rulings-counting-augmentations-without-solving)).
- L. Ng and J. Sabloff, *The correspondence between augmentations and rulings for Legendrian knots*,
  [arXiv:math/0503168](https://arxiv.org/abs/math/0503168). The Euler characteristic $`\chi^*`$ in [section 6.4](augmentations.md#64-rulings-counting-augmentations-without-solving).
- M. Lavrov and D. Rutherford, *On the $`S^1 \times S^2`$ HOMFLY-PT invariant and Legendrian links*, J. Knot Theory
  Ramifications 22 (2013), no. 8, 1350040, [arXiv:1206.5437](https://arxiv.org/abs/1206.5437). The 2-graded ruling
  polynomials of the links $`A_\lambda A_{-\mu}`$ in $`S^1 \times S^2`$ checked in `test_rulings.py` ([section 6.4](augmentations.md#64-rulings-counting-augmentations-without-solving)).
- J. Etnyre, L. Ng and V. Vértesi, *Legendrian and transverse twist knots*,
  [arXiv:1002.2400](https://arxiv.org/abs/1002.2400). The ruling counts of twist knots checked in `test_rulings.py`.
- L. Ng, D. Rutherford, V. Shende, S. Sivek and E. Zaslow (NRSSZ), *Augmentations are sheaves*, Geom. Topol. 24
  (2020), [arXiv:1502.04939](https://arxiv.org/abs/1502.04939); numbers as in v3. The front n-copy (sections 4.1
  and 4.2.1, and its equivalence with the Morse-perturbed copy for plats, Proposition 4.23; [section 2.5](diagrams.md#25-n-copies)), the exact
  triangle and duality of Theorem 1.2 (Proposition 5.4, Corollary 5.6 and section 5.2), DGA homotopy as isomorphism
  in $`\mathcal{A}ug_+`$ for a knot with one base point (Proposition 5.19; [section 6.5](augmentation_category.md#65-homotopy-of-augmentations), which leaves out
  `grading_mod` 1), and the matrix model of the copies used by the augmentation category (Propositions 4.14 and 4.26 and Lemma 5.16, [section 6.6](augmentation_category.md#66-the-augmentation-category)).
  The DGA of a piece of a front over $`\mathbb{Z}`$ and its rule for one crossing (Definition 6.6, Theorem 6.13, Section
  7.2.2 and the proof of Proposition 7.25; [section 5.7](contact_homology.md#57-building-the-differential-by-a-sweep-of-the-front)).
  The DGAs of isotopic links and their Maslov potentials (Theorem 2.4; [section 2.7](comparing_knots.md#comparing-two-links)).
- L. Ng, D. Rutherford, V. Shende and S. Sivek (NRSS), *The cardinality of the augmentation category of a Legendrian link*,
  Math. Res. Lett. 24 (2017), [arXiv:1511.06724](https://arxiv.org/abs/1511.06724); numbers as in v1. The homotopy
  cardinality of $`\mathcal{A}ug_+`$ (Theorem 1 and Corollary 2; [section 6.7](augmentation_category.md#67-homotopy-cardinality)), isomorphisms by their coefficients on the
  $`y_j^+`$ (Proposition 7 and Corollary 8; [section 6.6](augmentation_category.md#66-the-augmentation-category)) and the size of an isomorphism class (Corollary 11; [section 6.5](augmentation_category.md#65-homotopy-of-augmentations)).

**Lagrangian cobordisms** ([section 7.4](linearized_homology.md#74-obstructions-to-lagrangian-cobordisms))

- Y. Pan, *The augmentation category map induced by exact Lagrangian cobordisms*,
  [arXiv:1606.05884v2](https://arxiv.org/abs/1606.05884v2); numbers as in v2. The definition of the
  cobordisms (Definition 2.1), what one does to $`H^*\mathrm{Hom}_+`$ and to the linearized homology (Theorem 5.5 and
  Corollary 5.6), the injective map on classes of augmentations (Theorem 5.15), the inequality of the ruling polynomials
  (Corollary 5.18), and the two examples (Proposition 5.7 and the proof of Theorem 5.19).
- B. Chantraine, *Lagrangian concordance of Legendrian knots*,
  [arXiv:math/0611848](https://arxiv.org/abs/math/0611848); numbers as in v3. The difference of the $`tb`$ numbers
  (Theorem 1.3).
- R. Fox and J. Milnor, *Singularities of 2-spheres in 4-space and cobordism of knots*, Osaka J. Math. 3 (1966),
  257–267. The Alexander polynomial of a slice knot (Theorem 2), and the slice knot that two cobordant knots give
  (Section 3).
- R. Casals and L. Ng, *Braid loops with infinite monodromy on the Legendrian contact DGA*,
  [arXiv:2101.02318](https://arxiv.org/abs/2101.02318). The cobordisms of a Legendrian isotopy and of an opened crossing
  (Section 2.1, Propositions 2.7 and 2.8), used in `test_cobordisms.py`.

**The planar diagram algebra (RSFT in the code)**

- R. Avdek, *Simplified SFT moduli spaces for Legendrian links*, [arXiv:2104.00505](https://arxiv.org/abs/2104.00505).
  Disks with one or two positive corners (Theorem 1.2, sections [2.2](diagrams.md#22-plat-diagrams) and [5.5](contact_homology.md#55-ngs-l-infinity-operations)); in v4, the index formula of Theorem 6.6,
  Lemma 6.8 and Proposition 6.9 for left-right-simple diagrams, which include resolved plats ([section 4.2](diagrams.md#42-slicing-disks-into-columns)).
- R. Avdek, *A filtered generalization of the Chekanov–Eliashberg algebra*,
  [arXiv:2205.13031](https://arxiv.org/abs/2205.13031). The planar diagram algebra, called RSFT in the code.
- L. Ng, *Rational symplectic field theory for Legendrian knots*, [arXiv:0806.4598](https://arxiv.org/abs/0806.4598).
  A different theory from the PDA.

**Surgery, contact homology and symplectic homology**

- F. Bourgeois, T. Ekholm and Y. Eliashberg, *Effect of Legendrian surgery*,
  [arXiv:0911.0026](https://arxiv.org/abs/0911.0026). Contact homology after surgery (Theorems 5.1 and 5.2), and
  symplectic homology as the complex $`LH^{\mathrm{Ho}}`$ of their section 4.4 (Theorem 5.6 and Corollary 5.7),
  whose formulas (4-4) and (4-5) have the misprints of [section 11.6](symplectic_homology.md#116-symplectic-homology).
- T. Etgü and Y. Lekili, *Fukaya categories of plumbings and multiplicative preprojective algebras*,
  [arXiv:1703.04515](https://arxiv.org/abs/1703.04515). The finite model of a 1-handle (Theorem 12), used by
  `handle_model='etgu-lekili'`.
- T. Etgü and Y. Lekili, *Koszul duality patterns in Floer theory*, [arXiv:1502.07922](https://arxiv.org/abs/1502.07922).
  Symplectic homology of the $`A_n`$ Milnor fibers (Corollary 42), the check in [section 11.6](symplectic_homology.md#116-symplectic-homology).
- M. Crainic, *On the perturbation lemma, and deformations*,
  [arXiv:math/0403266](https://arxiv.org/abs/math/0403266); numbers as in v1. The homological perturbation lemma (2.4,
  with Remarks 2.3, and 3.2 for special deformation retracts), used for the smaller complex of [section 11.6](symplectic_homology.md#116-symplectic-homology).
- J. Huebschmann, *Homological perturbations, equivariant cohomology, and Koszul duality*,
  [arXiv:math/0401160](https://arxiv.org/abs/math/0401160); numbers as in v6. The same lemma for filtered complexes
  (Lemma 2.3; [section 11.6](symplectic_homology.md#116-symplectic-homology)).
- M. Bäcke, *Contact homology computations for singular Legendrian knots and the surgery formula in two dimensions*,
  [arXiv:2303.12178](https://arxiv.org/abs/2303.12178). The minimal model of the internal algebra of an $`n`$-strand
  handle, Etgü and Lekili's $`K_n`$ (Theorem 1.2 and Proposition 5.17; Remark 5.25 relates it to Etgü and Lekili;
  [section 11.7](symplectic_homology.md#117-the-laurent-handle-model)).
- M. McLean, *The growth rate of symplectic homology and affine varieties*,
  [arXiv:1011.2542](https://arxiv.org/abs/1011.2542). The growth rate that `growth_profile` estimates.
- C. Chen and M. Kerber, *Persistent homology computation with a twist*, Proceedings of the 27th European Workshop
  on Computational Geometry (EuroCG 2011), 197–200. The "clearing" used in [section 11.3](surgery.md#113-the-steps-in-code).
- R. C. Lyndon and P. E. Schupp, *Combinatorial Group Theory*, Springer, 1977 (reprinted in Classics in Mathematics,
  2001), Theorem V.4.4 (Dehn's algorithm), Theorem V.5.4 (the conjugacy problem), and Theorems V.5.3 and V.5.5
  (annular diagrams with two layers and with one). Small cancellation and conjugacy ([section 11.8](symplectic_homology.md#118-splitting-by-conjugacy-class)).
- A. D. Logan, *Every group is the outer automorphism group of an HNN-extension of a fixed triangle group*,
  [arXiv:1709.06441](https://arxiv.org/abs/1709.06441); numbers as in v2. Theorem 6.4 quotes Lyndon and Schupp's
  Theorem V.5.3 ([section 11.8](symplectic_homology.md#118-splitting-by-conjugacy-class)).
- J. R. Stallings, *Topology of finite graphs*, Invent. Math. 71 (1983). Stallings folding ([section 11.8](symplectic_homology.md#118-splitting-by-conjugacy-class)).
- P. Seidel, *A biased view of symplectic cohomology*, Current Developments in Mathematics 2006,
  [arXiv:0704.2055](https://arxiv.org/abs/0704.2055). The cohomological convention for $`SH`$ ([section 11.6](symplectic_homology.md#116-symplectic-homology)).
- C. Viterbo, *Functors and computations in Floer homology with applications, Part II*,
  [arXiv:1805.01316](https://arxiv.org/abs/1805.01316). Viterbo's isomorphism for $`T^*Q`$ ([section 11.6](symplectic_homology.md#116-symplectic-homology)).
- A. Connes, *Non-commutative differential geometry*, Publ. Math. IHÉS 62 (1985), and J.-L. Loday, *Cyclic
  Homology*, Grundlehren 301, Springer. The $`(b, B)`$ complex of `surgery/connes.py` ([section 11.3](surgery.md#113-the-steps-in-code)).

**Atlases and data**

- W. Chongchitmate and L. Ng, *An atlas of Legendrian knots*, [arXiv:1010.3997](https://arxiv.org/abs/1010.3997).
  Linearized polynomials used in the tests. Their table of two-component links, posted with the
  [atlas](https://sites.math.duke.edu/~ng/atlas/), is the source of the grids in `atlas.py`.
- I. Petkova and N. Schwartz, *A Legendrian knot atlas for knots of arc index 10*,
  [arXiv:2307.11212](https://arxiv.org/abs/2307.11212). Grids read in [section 2.6](diagrams.md#26-grid-diagrams-as-input).
- P. Ozsváth, Z. Szabó and D. Thurston, *Legendrian knots, transverse knots and combinatorial Floer homology*,
  Geom. Topol. 12 (2008), [arXiv:math/0611841](https://arxiv.org/abs/math/0611841). Grid diagrams as Legendrian
  fronts; a cyclic permutation of a grid is a Legendrian isotopy (Lemma 4.3 and Proposition 4.4; [section 6.6](augmentation_category.md#66-the-augmentation-category)). The
  moves between grids of one Legendrian knot ([section 2.7](comparing_knots.md#27-comparing-legendrian-knots-by-grid-moves)). Every Legendrian front can be turned into a grid (proof of
  Proposition 4.4 in v2; [section 2.6](diagrams.md#26-grid-diagrams-as-input)).
- I. Dynnikov and V. Shastin, *Distinguishing Legendrian knots with trivial orientation-preserving symmetry group*,
  Algebr. Geom. Topol. 23 (2023), 1849–1889, [arXiv:1810.06460](https://arxiv.org/abs/1810.06460); numbers as in v4.
  Comparing Legendrian knots by the moves between their grids (Theorems 4.1 and 4.2), the trivial symmetry groups
  (Proposition 6.1) and the examples of section 7, checked in `test_grid_equivalence.py` and `test_find_steps.py`
  ([section 2.7](comparing_knots.md#27-comparing-legendrian-knots-by-grid-moves)). The definition of the symmetry group (Definition 3.1) and the method of [section 2.8](comparing_knots.md#28-testing-for-a-trivial-symmetry-group) (Proposition 6.2).
- I. Dynnikov, *Transverse-Legendrian links*, [arXiv:1911.11806](https://arxiv.org/abs/1911.11806); numbers as in v1.
  Exchange moves as chains of swaps (start of the proof of Proposition 5.4; [section 2.7](comparing_knots.md#27-comparing-legendrian-knots-by-grid-moves)).
- W. B. R. Lickorish and K. C. Millett, *The reversing result for the Jones polynomial*, Pacific J. Math. 124 (1986),
  173–176, [doi:10.2140/pjm.1986.124.173](https://doi.org/10.2140/pjm.1986.124.173). What reversing a component does to
  the Jones polynomial (Theorem, p. 173; [section 2.7](comparing_knots.md#two-links-in-the-web-app)).

**Transverse knots and links** (sections [2.9](transverse.md#29-transverse-knots-braids-and-augmentation-numbers) and [2.10](transverse.md#210-transverse-links))

- L. Ng, *Combinatorial knot contact homology and transverse knots*, Adv. Math. 227 (2011), 2189–2219,
  [arXiv:1010.0451](https://arxiv.org/abs/1010.0451); numbers as in v2. The braid group action, the relations
  (Definition 2.1), their invariance (Theorem 1.4), the smaller relations (footnote 4 on p. 29), the augmentation numbers
  (Definition 5.4 and Proposition 5.5), those of stabilized transverse knots (footnote 4 on p. 29 and the proof of
  Proposition 4.1), transverse mirrors (Definition 4.5 and Proposition 4.6), and the table on pp. 31 and 32, checked in
  `test_transverse.py`.
- L. Ng and D. Thurston, *Grid diagrams, braids, and contact geometry*,
  [arXiv:0812.3665](https://arxiv.org/abs/0812.3665); numbers as in v2. The braid of a grid (Section 2.4), the
  transverse Markov theorem (Proposition 4), exchange moves (p. 5), what the grid moves do to the transverse pushoff
  (Proposition 3 and Table 1), and Legendrian knots with the same pushoff (p. 6). The grid moves that keep a Legendrian
  link (Proposition 2 and Table 1; [section 2.7](comparing_knots.md#comparing-two-links)).
- J. Birman, K. H. Ko and S. J. Lee, *A new approach to the word and conjugacy problems in the braid groups*, Adv. Math.
  139 (1998), 322–353, [arXiv:math/9712211](https://arxiv.org/abs/math/9712211); numbers as in v2. The band generators,
  the canonical factors, the normal form (Theorem 3.10), cycling and decycling (Theorem 5.1), and the examples on pp.
  18, 26 and 30, checked in `test_braid_conjugacy.py`.
- V. Gebhardt, *A new approach to the conjugacy problem in Garside groups*,
  [arXiv:math/0306199](https://arxiv.org/abs/math/0306199); numbers as in v2. The ultra summit set (Definition 1.16) and
  how to compute it (Algorithm 1.22).
- J. Birman and W. Menasco, *A note on transversal knots which are closed 3-braids*,
  [arXiv:math/0703669](https://arxiv.org/abs/math/0703669); numbers as in v3. Flypes (p. 2), positive flypes as
  transverse isotopies (p. 4), and closed 3-braids with a negative flype that are different transverse knots (Theorem
  3), checked in `test_braid_moves.py`.
- J. Birman and W. Menasco, *A note on closed 3-braids*, [arXiv:0802.1072](https://arxiv.org/abs/0802.1072); numbers as
  in v2. The classification of closed 3-braids (Theorem 1), invertible knots (Theorem 2), transverse knots (Theorem 3),
  the symbol (Section 2.3), and flypes with their symbols (Lemma 1 and Table II), checked with Table III in
  `test_three_braids.py`.
- E. Artin, *Theorie der Zöpfe*, Abh. Math. Sem. Univ. Hamburg 4 (1925), 47–72. The action of the braid group on the
  free group, used in `test_braid_conjugacy.py`.
- J. Etnyre, *Legendrian and transversal knots*, [arXiv:math/0306256](https://arxiv.org/abs/math/0306256); numbers as in
  v2. The self-linking number of the transverse pushoff (Lemma 2.22).
- T. Ekholm, J. Etnyre, L. Ng and M. Sullivan, *Filtrations on the knot contact homology of transverse knots*, Math. Ann.
  355 (2013), 1561–1591, [arXiv:1010.0450](https://arxiv.org/abs/1010.0450); numbers as in v2. The action, the relations
  (Theorem 1.3) and the invariance (Theorem 1.1) for links, and the matrices on pp. 20 and 21.
- L. Ng, *A topological introduction to knot contact homology*, [arXiv:1210.4803](https://arxiv.org/abs/1210.4803);
  numbers as in v2. The extra strand (p. 33), $`\Lambda`$ and the numbered components (p. 34), and the variables of the
  different papers (p. 35).
- M. Aganagic, T. Ekholm, L. Ng and C. Vafa, *Topological strings, D-model, and knot contact homology*,
  [arXiv:1304.5778](https://arxiv.org/abs/1304.5778); numbers as in v2. The augmentation varieties of links (p. 48,
  Sections 7.1 and 7.3 and p. 121), checked in `test_transverse_links.py`.
- J. Dalton, J. Etnyre and L. Traynor, *Legendrian torus and cable links*,
  [arXiv:2107.12323](https://arxiv.org/abs/2107.12323); numbers as in v2. Exchanges of the components of transverse torus
  links (Theorem 1.3), used in `test_transverse_links.py`.

**Symmetries of knots** ([section 2.8](comparing_knots.md#28-testing-for-a-trivial-symmetry-group))

- P. Ozsváth, A. Stipsicz and Z. Szabó, *Grid Homology for Knots and Links*, AMS (2015). The Alexander polynomial from
  the winding numbers of a grid (Definition 3.3.4 and Theorem 3.3.6). It is an invariant (Theorem 2.4.1), it is
  symmetric (Lemma 2.4.3), and it is the same for the reverse and the mirror image of a knot (Exercise 2.4.4(b)).
- D. Futer and F. Guéritaud, *From angled triangulations to hyperbolic structures*,
  [arXiv:1004.0440](https://arxiv.org/abs/1004.0440); numbers as in v2. Angle structures (Definition 3.1) and Casson's
  theorem (Theorem 1.1).
- C. Hodgson, J. H. Rubinstein and H. Segerman, *Triangulations of hyperbolic 3-manifolds admitting strict angle
  structures*, [arXiv:1111.3168](https://arxiv.org/abs/1111.3168); numbers as in v2. Every hyperbolic link complement in
  $`S^3`$ has a triangulation with an angle structure (Corollary 1.2).
- K. Boyle, N. Rouse and B. Williams, *Types of symmetries of knots*,
  [arXiv:2306.04812](https://arxiv.org/abs/2306.04812); numbers as in v3. The symmetry group of a hyperbolic knot is
  finite and realized by a finite group action (Theorem 3.4 and Proposition 3.5).
- K. Murasugi, *On periodic knots*, Comment. Math. Helv. 46 (1971), 162–174. The condition for a period.
- J. Hillman, C. Livingston and S. Naik, *Twisted Alexander polynomials of periodic knots*,
  [arXiv:math/0412380](https://arxiv.org/abs/math/0412380); numbers as in v3. Murasugi's condition restated (Theorems 1
  and 2).
- J. Davis and C. Livingston, *Alexander polynomials of periodic knots*, Topology 30 (1991), 551–564. Which primes can be
  periods (Corollary 4.2(a)).
- R. Hartley, *Knots with free period*, Canad. J. Math. 33 (1981), 91–102. The condition for a free period (Theorem 1.2),
  the leading coefficient (1.5) and the bound on the free periods (Corollary to Lemma 4.1).
- K. Boyle, N. Rouse and B. Williams, *Obstructions to free periodicity and symmetric L-space knots*,
  [arXiv:2310.01705](https://arxiv.org/abs/2310.01705); numbers as in v3. Hartley's condition restated (Theorem 1.2), and
  what it says about powers in number fields (Proposition 2.6 and Corollary 2.9).
- M. Mossinghoff, G. Rhin and Q. Wu, *Minimal Mahler measures*, Experiment. Math. 17 (2008), 451–458. The least Mahler
  measure above 1 up to degree 54.
- W. Sawin, M. Shusterman and M. Stoll, *Irreducibility of polynomials with a large gap*,
  [arXiv:1803.10811](https://arxiv.org/abs/1803.10811); numbers as in v1. Section 2 restates the bound of Mossinghoff,
  Rhin and Wu, and Landau's inequality.
