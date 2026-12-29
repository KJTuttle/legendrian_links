# Troubleshooting

[Documentation](README.md)

| What you see | What it means | What to do |
|---|---|---|
| `legendrian-surgery` or `legendrian-atlas-scan` is not found | The package is not installed in this environment, or was installed before these commands existed. | Activate the environment and install the package again (see [Installation](../README.md#installation)). |
| "Still computing" in the web app | The computation takes more than a few seconds. | Wait, or press Stop. The page opens the result when it is ready. |
| The web app stops a computation at a time or memory limit (HTTP 503) | The [server limits](web_limits.md#server-limits) protect the server. | Raise the limits with the environment variables listed there, or use [Python](python.md), which has none. |
| Far too many augmentations, or no memory left | Their number can grow exponentially with the number of chords of degree 0. | Keep them [compressed](augmentations.md#many-augmentations-compressed-representations), or [count the homology without listing them](linearized_homology.md#counting-linearized-homology-without-expanding-augmentations). |
| `n_augs` is 0 | The link has no $\mathbb{Z}$-graded augmentation over this field with `t_j = -1`. A stabilized knot never has one. | For a link, try other [values of t](conventions.md#values-of-t-used-for-augmentations) and other Maslov shifts. The [ruling polynomials](rulings.md) say for which gradings a knot has augmentations. |
| `InvalidDGA`, or an error that names a rotation number | The function needs rotation number 0 on every component. This holds for surgery, symplectic homology and several others. | Such a link is out of reach there. The page of the function says what it takes. |
| `SweepLimitError` or `StepLimitError` | A computation would need more work than a limit allows, so there is no answer. | Raise the limit that the message names, or use another method. |
| `'undecided'` from a comparison | The search did not decide. This says nothing about the knots. | See [Comparing Legendrian knots](comparing_knots.md) and [Transverse knots](transverse.md#reading-the-answer) for ways to search further. |
| `RecursionError` | A polynomial system is very large. | See [Recursion limits](#recursion-limits). |

## Logging

The package logs at level INFO the start and end of each main step, and summaries such as the number of disks and augmentations. Set `LEGENDRIAN_LINKS_LOG_LEVEL` before starting Python:

- `DEBUG` for per-disk, per-search-node and per-augmentation-pair detail;
- `WARNING` to silence the progress messages.

## Recursion limits

We use [sympy](https://www.sympy.org/en/index.html) for polynomials. Its variable substitution uses a [recursive method](https://github.com/sympy/sympy/blob/master/sympy/polys/densebasic.py#L452), so very large polynomial systems (we have seen ~300 variables) can exceed Python's [default recursion depth limit](https://stackoverflow.com/questions/3323001/what-is-the-maximum-recursion-depth-in-python-and-how-to-increase-it) with `RecursionError: maximum recursion depth exceeded`. To raise the limit:

```python
import sys
sys.setrecursionlimit(10000)
```

Raising it far can crash Python.

## Threading and Gröbner bases

You need not do anything about these. The augmentation search tries Gröbner bases where they are quick, and skips them if they take too long. Its result is the same either way.

- **Time limit.** `polynomials.GROEBNER_TIMEOUT_DEFAULT` (0.1 seconds); change it with the `groebner_timeout` argument.
- **Where the timeout works.** The timeout needs the main thread and POSIX signals. Elsewhere (another thread, Windows, or the browser version), `polynomials.zero_set(...)` never tries a Gröbner basis, so neither does any `set_augmentations`, LCH or PDA. On POSIX systems the web app computes in the main thread of a separate process, so the timeout works there.
- **When a basis is tried.** By default only at the first node of each search (`groebner_mode='root'`; `'every'` at every node, `'never'` at none). Every node runs a cheap linear reduction instead (`polynomials.linear_reduce_polys`).
- **Effect on results.** None, only on speed: without a basis the search splits into cases and finds the same augmentations.

<img src="figures/search_tree.svg" width="70%" alt="The augmentation search as a tree, for the equations ab + c + 1 = 0 and a + b = 0 over Z/3. The degree-1 equation is solved first, a = 2b, leaving 2b² + c + 1. The search then branches on b = 0, 1, 2, and each leaf solves for c, giving the solutions (a, b, c) = (0, 0, 2), (2, 1, 0) and (1, 2, 0)">
