# Limits, saved results and the browser version

[Documentation](README.md)

What limits the web app, how it keeps results, and what differs when it runs in your browser alone.

## What to expect

- The web interface works best for links with few chords (the summary shows the count; say, < 30). Even then, bilinearized Poincaré polynomials may take a while.
- Many augmentations mean a long wait. The terminal logs show how many there are and what is being computed.
- For larger computations, use Python or `legendrian-surgery`, which have no limits.

## Server limits

To keep the server responsive, each computation is limited. A computation stopped by time or memory returns HTTP 503.

| Limit | Default | Environment variable |
|---|---|---|
| Plat size (after `n_copy`) | 40 strands, 500 crossings | fixed |
| Grid size | n ≤ 20 for an n × n grid (arc index n); coordinates 0 to 19 for `grid` | fixed |
| `n_copy` | 4 (`PlatDiagram` itself has no limit) | fixed |
| Alexander polynomial | size 40 for the grid that the plat is converted to (`PlatDiagram.to_grid`). Above it, the page gives a reason in place of the polynomial, and the rest of the page is still computed | fixed |
| Transverse pushoff | size 40 for the same grid. Above it, the page gives the self-linking numbers and a reason in place of the braids, and `/stabilization` and `/transverse` refuse the diagram | fixed |
| Grids for `/moves` | size 254 for the grids that the two plats are converted to (`PlatDiagram.to_grid`). Above it, the answer is "undecided" without a search for moves, unless the page finds a reason why the knots are different | fixed |
| Grids for `/moves` with links | size 255 for the largest grid that a search could need, after the components of both links have the same numbers of columns. This size depends on the orientations of the second link. A search that could need a larger grid is left out, and the page still tries the other ones | fixed |
| Polynomials for `/moves` with links | 16 strands for the Jones polynomials, and, for the linearized polynomials, 10,000 augmentations at one shift (`max_augmentations` in Python), 10,000 terms of the differential, and the memory for counting the augmentations. Over a limit, these polynomials are not compared, and the page says so | fixed |
| `/rulings` | 100,000 pairings of the strands, which a sweep of the front keeps (`max_pairings` in Python) | fixed |
| `/linearized` | 10,000 augmentations (`max_augmentations` in Python) | fixed |
| `/stabilization` | the defaults of `max_steps` and `max_move_steps` of `transverse.decide_stabilization` ([limits and running time](transverse.md#limits-and-running-time)). Over them the page is not refused, but its answer can be "undecided" | fixed |
| `/transverse` | the primes 2 and 3 and the default limits of `transverse.compare_transverse_knots` ([limits and running time](transverse.md#limits-and-running-time)). Over them the page is not refused, but its answer can be "undecided" | fixed |
| Time per computation | 120 seconds | `LEGENDRIAN_WEB_TIMEOUT` (seconds; 0 for none, which also computes in the server's own process with no memory limit and no Stop button) |
| Memory per computation | 1024 MB | `LEGENDRIAN_WEB_MEMORY_MB` (0 for none). Linux and Windows enforce it; macOS may not. On Linux and Windows it counts what the computation adds to the memory Python already holds. |
| Computations at once | 2 (others wait their turn) | `LEGENDRIAN_WEB_JOBS` |
| Wait before showing "still computing" | 4 seconds | `LEGENDRIAN_WEB_WAIT` |

Over the limit of `/rulings` or `/linearized`, or with too large a grid for `/stabilization` or `/transverse`, the page is refused with HTTP 400, not 503. `/linearized` also refuses a front that is too large to count its augmentations or to compute its differential in this way. [When there is no page](web_app.md#other-pages) lists the other reasons.

Each computation runs in a separate process, so the [Gröbner timeout](troubleshooting.md#threading-and-gröbner-bases) works in the web app too.

### The test by augmentations

Before `/moves` searches for moves, it [compares the augmentations](web_app.md#comparing-links) of two knots with rotation number 0. This test has limits of its own, which are fixed:

| Limit, for each of the two knots | Value |
|---|---|
| Matrices kept while the augmentations are counted | 65,536 |
| Augmentations | 1,000 |
| Terms held at once while the LCH differential is built | 10,000 |
| Isomorphism classes of augmentations | 50 |
| Elements of one cohomology group, listed to compare products | 65,536 |

Over one of them nothing is refused: the search goes on without this test. If one knot has no augmentations and the other has some, their number does not matter. The test can add about 10 seconds to a search, and more in the browser version.

## Saved results

| Setting | Default | Environment variable |
|---|---|---|
| Where results are saved | `results.sqlite3` in the user's cache folder (`~/.cache/legendrian_links/results.sqlite3`) | `LEGENDRIAN_WEB_STORE`: a file path; a folder, in which `results.sqlite3` is made; or `off` (also `none`, `false`, `0`) to save nothing |
| Size at which the least recently used results are removed | 500 MB | `LEGENDRIAN_WEB_STORE_MB` |

- Results are tied to a fingerprint of the code. After any code change they are no longer shown, and they are removed first when the store is full.
- Only finished results are saved, and so are the finished pages of `/rulings` and `/linearized` and every answer of `/moves`, `/stabilization` and `/transverse`, also "undecided". An answer of `/moves` is saved for the two diagrams with the orientations in which they are drawn. An answer of `/transverse` is saved for one choice of orientations and one order of the two knots. A computation stopped by a limit starts again when you reopen its page. A search for moves, `/rulings`, `/linearized`, `/stabilization` and `/transverse` do so only if you reopen the page more than two minutes later. Until then the page says which limit it reached.

<img src="figures/request_lifecycle.svg" width="80%" alt="A flow chart of a request to the web app. Invalid arguments give status 400 with the form and the reason. Otherwise, a result saved for this URL and this version of the code is shown at once with status 200. If none is saved, the request joins the running job for its URL or starts one, which waits its turn (at most LEGENDRIAN_WEB_JOBS run at once) and computes in a child process limited by LEGENDRIAN_WEB_TIMEOUT and LEGENDRIAN_WEB_MEMORY_MB. If the job is not done within LEGENDRIAN_WEB_WAIT seconds, the page shows still computing with status 202 and waits, or stops the job. When the job is done it loads again, which goes back to the saved-result check. A finished job gives status 200, and its result is saved; a job stopped by time or memory gives 503, and bad input or a failure gives 400 or 500; these are not saved">

*The life of a request, from `app.py` and `jobs.py`. The "still computing" page asks `/api/progress` whether the job still runs, and then loads again, unless the job was stopped. Without JavaScript it reloads every 2 seconds, which finds the result saved or joins the running job. Its Stop button posts to `/stop`.*

## Deployment notes

- Background computations belong to one server process. With several worker processes (as with gunicorn), each runs its own, sharing the saved results.
- A script using the app object `APP` (for example its test client) must start under `if __name__ == '__main__':`, as for any `multiprocessing` program.

## The browser version

[kjtuttle.github.io/legendrian_links](https://kjtuttle.github.io/legendrian_links/) is this web app with no server: [Pyodide](https://pyodide.org) runs the Python code on the visitor's device. It has every page of the web app and gives the same results, though it can number the augmentations in another order. The differences are:

- **Download:** about 28 MB on the first visit. Browsers usually keep it for later visits.
- **Speed:** slower than the installed code. In our tests, longer computations took 1.5 to 3 times as long, after 4 to 5 seconds for Python to start.
- **No time or memory limits:** press Stop to end a computation, which leaves the page you were on, or the form with what you asked for. A very large one can run out of memory, above all on a phone. The limits of `/moves`, `/rulings`, `/linearized`, `/stabilization` and `/transverse` hold here too, and so does the one of the transverse pushoff.
- **Saved results** last until the page is closed. The address of a page computes it again, so it can still be shared or bookmarked. URL arguments go after `#/?`, or after `?` as here.
- **Browsers:** Chrome or Edge 119, Firefox 124, Safari 17.4, or later.

The site is in `browser/`, and it also holds the live pages of [Legendrian Links in Action](in_action.md). GitHub builds it and checks it for every pull request, and whenever `master`, `claude/development` or `claude/code-maintenance` changes (`.github/workflows/browser.yml`). It publishes the site only from `master`. To build it yourself, with Python 3.14:

```console
$ python browser/build.py _site
$ node browser/smoke_test.mjs _site
$ python -m http.server --directory _site
```
