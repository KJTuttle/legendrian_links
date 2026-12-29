# Development

[Documentation](README.md)

## Layout

| Path | Contents |
|---|---|
| `src/legendrian_links/` | The package. [The modules](code_explanation/architecture.md#121-the-modules) says what each file holds. `plat_diagram.py`, with `PlatDiagram`, is a good place to start. |
| `src/legendrian_links/algebra/` | The algebra that does not depend on a diagram: complexes, spectral sequences, the `DGA` class, the augmentation category, braids. |
| `src/legendrian_links/surgery/` | Contact homology after Legendrian surgery, and symplectic homology. |
| `src/legendrian_links/data/` | The tables of links, and the templates of the HTML pages that the package writes. |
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
- Every function carries type hints. The GitHub checks run `mypy` and `mypy --platform win32` on every push (locally: `pip install -e ".[dev]"`, then the same two commands), so new code must pass both. The second one checks the code as on Windows.

## Continuous integration

- The fast tests and the ruff check run on GitHub on every push and pull request.
- The slow tests run on every pull request, every Monday, and from the repository's Actions tab (Run workflow).
- Both run in parallel, and their logs list the 15 slowest tests.
- A new push cancels the older runs of the same branch or pull request. Runs on `master`, scheduled runs and manual runs are never cancelled.

## Documentation

- A new feature is described on the page of its topic, with a line in the table of [What it computes](README.md#what-it-computes). The main README changes only for a new kind of computation.
- How it works goes on a page of the [code explanation](code_explanation.md), whose sections keep their numbers, since the code cites them. A new section goes into its contents.
- A new module gets a line in the [table of the modules](code_explanation/architecture.md#121-the-modules).
- A new page gets a line in the [index](README.md).
- `tests/test_docs.py` runs the Python examples (`pycon` blocks and `python` blocks with `>>>`) of every page, one session for each page, and checks that every link between the pages leads to a file and a heading that exist.

## Code conventions

- Every `zip` names `strict=`: `True` when the two sides must have the same length, `False` when one is meant to be shorter.
- Add tests for new features. When a bug is found, add a test for it, or at the least exception handling that spots it.
- The web application is helpful for checking examples during development.
