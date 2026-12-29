# Troubleshooting

[Documentation](README.md)

## Threading and Groebner bases

Groebner bases in the augmentation search can be very heavy, so they are skipped if they take too long.

- **Time limit.** `polynomials.GROEBNER_TIMEOUT_DEFAULT` (0.1 seconds); change it with the `groebner_timeout` argument.
- **Where the timeout works.** The timeout needs the main thread and POSIX signals. Elsewhere (another thread, Windows, or the browser version), `polynomials.zero_set(...)` never tries a Groebner basis, so neither does any `set_augmentations`, LCH or PDA. On POSIX systems the web app computes in the main thread of a separate process, so the timeout works there.
- **When a basis is tried.** By default only at the first node of each search (`groebner_mode='root'`; `'every'` at every node, `'never'` at none). Every node runs a cheap linear reduction instead (`polynomials.linear_reduce_polys`).
- **Effect on results.** None, only on speed: without a basis the search splits into cases and finds the same augmentations.

<img src="figures/search_tree.svg" width="70%" alt="The augmentation search as a tree, for the equations ab + c + 1 = 0 and a + b = 0 over Z/3. The degree-1 equation is solved first, a = 2b, leaving 2b² + c + 1. The search then branches on b = 0, 1, 2, and each leaf solves for c, giving the solutions (a, b, c) = (0, 0, 2), (2, 1, 0) and (1, 2, 0)">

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
