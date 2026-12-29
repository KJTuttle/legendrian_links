# Development

[Documentation](README.md)

## Layout

| Path | Contents |
|---|---|
| `src/legendrian_links/` | The package. `plat_diagram.py` holds `PlatDiagram`, with the front pieces in `front.py`, disks in `disks.py` and generators in `generators.py`. The LCH and PDA methods of `PlatDiagram` are in `lch.py` and `rsft.py`; `pda.py` computes the PDA differential. |
| `src/legendrian_links/grid_diagrams.py` | Grid diagrams and their conversion to plats and back. |
| `src/legendrian_links/grid_moves.py` | The moves between grids: exchange moves, stabilizations and exchange classes. |
| `src/legendrian_links/grid_equivalence.py` | Comparing two Legendrian knots, given by grids or plats, by the moves between their grids (see [Comparing Legendrian knots by their grids](comparing_knots.md)). |
| `src/legendrian_links/knot_diagrams.py` | The Alexander polynomial and the planar diagram code of a knot given by a grid or a plat. |
| `src/legendrian_links/angle_structures.py` | Angle structures on ideal triangulations, which prove that a knot is hyperbolic. |
| `src/legendrian_links/symmetry_test.py` | A test that can prove that the symmetry group of a knot is trivial (see [Is the symmetry group trivial?](comparing_knots.md#is-the-symmetry-group-trivial)). |
| `src/legendrian_links/cobordisms.py` | Published reasons why there is no exact Lagrangian cobordism between two Legendrian knots (see [Lagrangian cobordisms between Legendrian knots](cobordisms.md)). |
| `src/legendrian_links/transverse.py` | Transverse knots given by braids, grids or plats, their augmentation numbers, conjugate braids, chains of braid moves, closed 3-braids, and whether a knot is a transverse stabilization (see [Transverse knots and augmentation numbers](transverse.md)). The relations and the count are in `algebra/transverse_homology.py`, the search for a conjugation in `algebra/braid_conjugacy.py`, the search for a chain of moves in `algebra/braid_moves.py`, and the symbols and flypes of 3-braids in `algebra/three_braids.py`. |
| `src/legendrian_links/transverse_links.py` | The same for transverse links, with one $\lambda$ and one $\mu$ for each component (see [Transverse knots and augmentation numbers](transverse.md)). The relations are in `algebra/transverse_link_homology.py`. |
| `src/legendrian_links/move_steps.py` | The moves behind the answer of a comparison of Legendrian or transverse knots, or behind a transverse stabilization, step by step, as Python objects or as an HTML page (see [Seeing the steps](comparing_knots.md#seeing-the-steps)). |
| `src/legendrian_links/atlas.py` | The two-component links of Chongchitmate and Ng's atlas. |
| `src/legendrian_links/algebra/` | Linear algebra (`linear.py`), chain complexes and spectral sequences (`complexes.py`), the `DGA` class (`dga.py`), tables of augmentations (`aug_table.py`), bilinearized homology of all pairs of augmentations (`bilinearized.py`), counts of linearized homology over $\mathbb{Z}/2$ (`bitsliced.py`), cancelling pairs of generators (`cancelling.py`), homotopy of augmentations (`homotopy.py`), (bi)linearized homology over $\mathbb{Z}$ with its torsion (`integral.py`), the augmentation category (`aug_category.py`) and Ng's $L_\infty$ operations (`l_infinity.py`, with the data of a plat from `../l_infinity_plat.py`, and the Poisson bracket on $H_0$ in `l_infinity_h0.py`). |
| `src/legendrian_links/aug_invariants.py` | Telling two knots apart by the augmentation category. |
| `src/legendrian_links/polynomials.py` | Zero sets of polynomial systems over finite fields. |
| `src/legendrian_links/rulings.py` | Rho-graded normal rulings and ruling polynomials, with or without 1-handles, and the list of the rulings in $\mathbb{R}^3$ (see [Ruling polynomials](rulings.md)). |
| `src/legendrian_links/ruling_pages.py` | An HTML page that shows the normal rulings of a plat in $\mathbb{R}^3$ on its front (see [Listing the rulings](rulings.md#listing-the-rulings)). |
| `src/legendrian_links/linearized_pages.py` | An HTML page that shows the linearized homology of a plat in $\mathbb{R}^3$ (see [Seeing the linearized homology](linearized_homology.md#seeing-the-linearized-homology)). |
| `src/legendrian_links/pages.py` | What the HTML pages of `move_steps.py`, `ruling_pages.py` and `linearized_pages.py` have in common: filling in a template, writing polynomials and writing the file. |
| `src/legendrian_links/differential_sweep.py` | The LCH differential of a plat in $\mathbb{R}^3$ by a sweep of its front (see [LCH without the disks](python.md#lch-without-the-disks)). |
| `src/legendrian_links/aug_choice.py` | What the normal rulings of a front say about its augmentations before any search, for `aug_method='solver'` and `'auto'` (see [Listing augmentations by a sweep](augmentations.md#listing-augmentations-by-a-sweep)). |
| `src/legendrian_links/aug_sweep.py` | Counts and lists of the augmentations of a plat in $\mathbb{R}^3$ by a sweep of its front (see [Listing augmentations by a sweep](augmentations.md#listing-augmentations-by-a-sweep)). |
| `src/legendrian_links/surgery/` | Contact homology after Legendrian surgery, and symplectic homology. |
| `src/legendrian_links/data/links.json` | The table of links shown in the web app. |
| `src/legendrian_links/data/move_steps.html` | The template of the pages that `move_steps.py` writes. |
| `src/legendrian_links/data/rulings.html` | The template of the pages that `ruling_pages.py` writes. |
| `src/legendrian_links/data/linearized.html` | The template of the pages that `linearized_pages.py` writes. |
| `src/legendrian_links/data/plat_drawing.js` | The parts of the script that the templates share to draw. |
| `src/legendrian_links/web/` | The Flask app and its templates. |
| `src/legendrian_links/cli.py` | The [command-line tools](python.md#command-line). |
| `browser/` | The browser version of the web app: its page, and the script that builds it (see [The browser version](web_limits.md#the-browser-version)). |
| `scripts/` | `pickled_run.py` and the old names of the commands (see [Command line](python.md#command-line)). |
| `tests/` | The tests, one file per area. |
| `docs/` | The documentation, one page for each topic, with its figures. `docs/README.md` is the index. |
| `docs/in_action/` | The HTML pages and pictures of [Legendrian Links in Action](in_action.md), which `docs/figures/make_action_pages.py` writes. The browser version publishes the HTML pages. |

## Testing

From the root of the project:

```console
$ python -m pytest
```

- Tests marked `slow` are left out by default. Run them with `python -m pytest -m slow`, or everything with `python -m pytest -m ""`.
- To run the tests in parallel, add `-n auto` (one worker for each processor): `python -m pytest -n auto`, or `python -m pytest -m slow -n auto --dist worksteal` for the slow ones. This needs `pytest-xdist`, which the `dev` extra installs; with an older installation, run `python -m pip install -e ".[dev]"` again.
- On GitHub the fast tests take 2 to 3 minutes and the slow ones about 8 minutes. One after another they take 4 to 7 minutes and 12 to 20 minutes.
- A change to `src/legendrian_links/data/` needs the slow tests too, since some of them list every example.
- `python -m unittest discover -s tests` also works.

## Linting and type checking

```console
$ ruff check .
```

This checks for unused imports and variables, undefined names, unsorted imports, likely bugs, lines over 120 characters, outdated syntax and code with a simpler form (the pyflakes, isort, bugbear, line length, pyupgrade, comprehension, simplify, return, ruff and performance rules; see pyproject.toml).

- `ruff check --fix .` sorts imports, updates old syntax and makes most small simplifications; long lines have to be wrapped by hand.
- Every function carries type hints. The GitHub checks run `mypy` on every push (locally: `pip install -e ".[dev]"`, then `mypy`), so new code must pass it.

## Continuous integration

- The fast tests and the ruff check run on GitHub on every push and pull request.
- The slow tests run on every pull request, every Monday, and from the repository's Actions tab (Run workflow).
- Both run in parallel, and their logs list the 15 slowest tests.
- A new push cancels the older runs of the same branch or pull request. Runs on `master`, scheduled runs and manual runs are never cancelled.

## Documentation

- A new feature is described on the page of its topic, with a line in the table of [What it computes](README.md#what-it-computes). The main README changes only for a new kind of computation.
- How it works goes on a page of the [code explanation](code_explanation.md), whose sections keep their numbers, since the code cites them. A new section goes into its contents.
- A new page gets a line in the [index](README.md).
- `tests/test_docs.py` runs the Python examples (`pycon` blocks and `python` blocks with `>>>`) of every page, one session for each page, and checks that every link between the pages leads to a file and a heading that exist.

## Code conventions

- Every `zip` names `strict=`: `True` when the two sides must have the same length, `False` when one is meant to be shorter.
- Add tests for new features. When a bug is found, add a test for it, or at the least exception handling that spots it.
- The web application is helpful for checking examples during development.
