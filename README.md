# Legendrian links

Compute invariants of Legendrian links from their plat diagrams: Legendrian contact homology (LCH), Avdek's planar diagram algebra (PDA), their augmentations and (bi)linearized homology, and ruling polynomials. For Legendrian surgery on the link, the program also estimates the contact homology of the new contact 3-manifold and the symplectic homology of the 4-manifold that it bounds.

The program is for researchers and students in contact topology. You give a Legendrian link as a plat (a front with all its left cusps at the left edge and all its right cusps at the right edge) or as a grid diagram. You get its invariants, or a comparison with a second link. Use it from a web application (no coding needed) or from Python.

This project is a fork of Russell Avdek's legendrian_links, extended to Legendrian links in $`\#^k(S^1\times S^2)`$. Many thanks to Russell for making the original code available.

> **Status:** under active development. If you have pickles or results from before December 28, 2026, read [Changes that affect old results](docs/changes.md).

> **No warranty:** the software is provided "as is", without warranty of any kind (see the [license](LICENSE)). The authors do not claim that its results are correct, so check any result you rely on.

![The polyfillable link, a two-component Legendrian link given as a plat. Left: its front, with crossings 3,1,2,2,1,3,3. Right: the resolved diagram the program computes with, its chords labeled {1} to {10}, a base point t0 or t1 on each component, and arrows for the orientations](docs/figures/polyfillable.svg)

**[Documentation](docs/README.md)** · [Legendrian Links in Action](docs/in_action.md) · [Walked-through examples](docs/examples.md) · [Run it in your browser](https://kjtuttle.github.io/legendrian_links/)

## What it computes

For Legendrian links in $\mathbb{R}^3$ and, with 1-handles, in $`\#^k(S^1\times S^2)`$:

- **The LCH DGA** mod a prime or over $\mathbb{Z}$, with its [conventions](docs/conventions.md), and the [planar diagram algebra](docs/planar_diagram_algebra.md)
- **[Augmentations](docs/augmentations.md)** and their [(bi)linearized homology](docs/linearized_homology.md) and spectral sequences
- **[Normal rulings](docs/rulings.md)** and ruling polynomials
- **[Contact homology](docs/surgery.md) and [symplectic homology](docs/symplectic_homology.md)** after Legendrian surgery on the link

It also compares knots:

- **[Legendrian knots](docs/comparing_knots.md)**, by moves between their grid diagrams
- **[Transverse knots and links](docs/transverse.md)**, by augmentation numbers and braid moves
- **[Lagrangian cobordisms](docs/cobordisms.md)** between Legendrian knots, by looking for reasons why there is none

The [documentation](docs/README.md#what-it-computes) has the full table, with the URL argument and the Python function for each computation.

## Quick start

### Installation

The code is a Python package, `legendrian_links`, and needs Python 3.12 or later. Get the code and install it in a virtual environment:

```console
$ git clone https://github.com/KJTuttle/legendrian_links.git
$ cd legendrian_links
$ python3 -m venv .venv
$ source .venv/bin/activate
$ python -m pip install -e .
```

On Windows, use `py -m venv .venv` for the third line and `.venv\Scripts\activate` for the fourth. The `-e` flag installs the package in editable mode, so code changes take effect without reinstalling. To run the tests as well, install `".[dev]"` in place of `.` (see [Development](docs/development.md)).

### Run the web server

```console
$ flask --app legendrian_links.web.app run
```

You can also run `python -m legendrian_links.web.app`. Open the URL that appears in your browser. Stop the server with Ctrl+C.

### Try it without installing

[kjtuttle.github.io/legendrian_links](https://kjtuttle.github.io/legendrian_links/) runs the same web app inside your browser. See [The browser version](docs/web_limits.md#the-browser-version) for what it costs.

### First computation

- **In the browser:** open `http://127.0.0.1:5000/?n_strands=4&crossings=1,1,1&lch_signs=True`, the LCH DGA of the trefoil over the integers. The [trefoil example](docs/web_app.md#example-the-trefoil-over-the-integers) shows what the page looks like.
- **In Python:** the trefoil's augmentations over $\mathbb{Z}/2$, their linearized Poincaré polynomials and the ruling polynomial $z^2 + 2$:

```pycon
>>> import legendrian_links as ll
>>> trefoil = ll.PlatDiagram(n_strands=4, front_crossings=[1, 1, 1])
>>> trefoil.set_lch(coeff_mod=2)
>>> trefoil.lch_dga.n_augs, trefoil.lch_dga.lin_poly_list
(5, [q + 2])
>>> trefoil.ruling_polynomial()    # {power of z: number of rulings}
{0: 2, 2: 1}
```

So the trefoil has 5 augmentations over $\mathbb{Z}/2$, all with the linearized Poincaré polynomial $q + 2$.

A link is given by the number of strands of a plat and the positions of its crossings, or by a grid diagram: see [Describing a link](docs/describing_links.md).

## Web interface

The web app draws a link, computes its invariants and compares it with other links, with no coding. [The web app](docs/web_app.md) explains the form and the results, and [URL arguments](docs/url_arguments.md) lists every option.

## Documentation

- **[Index of the documentation](docs/README.md)**, with a page for each topic
- **[Legendrian Links in Action](docs/in_action.md)**: pictures and live pages of what the program can do
- **[Walked-through examples](docs/examples.md)**: five questions, from the input to the answer
- **[Python interface](docs/python.md)**
- **[How the code works](docs/code_explanation.md)**: the mathematics, the algorithms and the architecture
- **[Results](docs/results.md)**: what the code has been checked against
- **[Troubleshooting](docs/troubleshooting.md)** and [development](docs/development.md)

## How to cite

> Kevin Tuttle, *Legendrian Links*, https://github.com/KJTuttle/legendrian_links, commit [commit], accessed [date]. Based on Russell Avdek's legendrian_links, https://github.com/RAvdek/legendrian_links.

```bibtex
@misc{tuttle-legendrian-links,
  author       = {Tuttle, Kevin},
  title        = {{Legendrian Links}},
  howpublished = {\url{https://github.com/KJTuttle/legendrian_links}},
  note         = {Commit [commit], accessed [date]. Based on Russell Avdek's legendrian\_links,
                  \url{https://github.com/RAvdek/legendrian_links}},
}
```

Please give the commit you used, since some fixes have [changed old results](docs/changes.md). In your copy of the code, `git rev-parse --short HEAD` prints it. The entry needs the LaTeX package `url` or `hyperref`.

## Credits

- Again thank you to Russell Avdek for the original python code and his advice and communication concerning this project.
- Much of this recreates [Sivek's lch.sage](https://www.ma.imperial.ac.uk/~ssivek/code/lch.sage) so that it will be applicable to PDA and be able to handle heavy computations.
- We've also benefited from studying code written by Josh Sabloff and collaborators which extends [gridlink](https://github.com/3-manifolds/gridlink).
- LCH differentials over the integers were added by Flore Le Roux as part of her M2 thesis.
- Thank you to Claude code for all the hours of work and checking.
