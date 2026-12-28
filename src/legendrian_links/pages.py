"""What the modules that write a page have in common: move_steps.py (save_steps), ruling_pages.py (save_rulings) and
linearized_pages.py (save_linearized_homology).

A page is one HTML file that needs no other file and no network. Its template in data/ has places like @@NAME@@:

- TITLE is the title, as text.
- DATA is the data of the page, as JSON.
- ELEMENTS, STRANDS, CROSSINGS and FRONT are the parts of data/plat_drawing.js, the script that the pages use to draw.
  In that file a line // @@NAME@@ starts each part. A template has the parts that its module names, and no others.
"""
from __future__ import annotations

import html
import json
import os
import re
from collections.abc import Mapping, Sequence
from pathlib import Path
from typing import Any

DATA_FOLDER = Path(__file__).with_name('data')
DRAWING = DATA_FOLDER / 'plat_drawing.js'
# The parts of DRAWING that draw plats and braids. FRONT, the front of a plat from the data of the page, uses them all
BRAID_PARTS = ('ELEMENTS', 'STRANDS', 'CROSSINGS')
FRONT_PARTS = (*BRAID_PARTS, 'FRONT')
SUPERSCRIPTS = str.maketrans('-0123456789', '⁻⁰¹²³⁴⁵⁶⁷⁸⁹')


def check_title(title: str | None) -> None:
    """Raises TypeError for a title that is neither a string nor None."""
    if title is not None and not isinstance(title, str):
        raise TypeError(f"title has to be a string, not {type(title).__name__}")


def power_text(variable: str, power: int) -> str:
    """A variable to a power, for example z² or 1."""
    if power == 0:
        return '1'
    return variable if power == 1 else variable + str(power).translate(SUPERSCRIPTS)


def polynomial_text(polynomial: Mapping[int, int], variable: str) -> str:
    """A polynomial {power: coefficient} with positive coefficients, the highest power first.

    >>> polynomial_text({-1: 1, 0: 4, 1: 2}, 'q'), polynomial_text({}, 'q')
    ('2q + 4 + q⁻¹', '0')
    """
    terms = [str(coefficient) if power == 0 else
             ('' if coefficient == 1 else str(coefficient)) + power_text(variable, power)
             for power, coefficient in sorted(polynomial.items(), reverse=True)]
    return ' + '.join(terms) or '0'


def script_parts() -> dict[str, str]:
    """The parts of data/plat_drawing.js by name, without the line that starts each one."""
    _, *found = re.split(r'^// @@(\w+)@@\n', DRAWING.read_text(encoding='utf-8'), flags=re.MULTILINE)
    return {name: part.strip('\n') for name, part in zip(found[::2], found[1::2], strict=True)}


def filled_template(template: Path, title: str, data: dict[str, Any], parts: Sequence[str] = BRAID_PARTS) -> str:
    """The template with the title, the data and the shared parts of the script. In the data the characters <, > and &
    are written as escapes of JSON, so that nothing in it can end the script or start a tag. The places are filled in
    one pass, so a title that looks like a place stays as it is.

    :param parts: the parts of data/plat_drawing.js that this template needs
    :raises RuntimeError: if the template does not have the places for the title, the data and these parts, each exactly
        once, or has another one
    """
    shared = script_parts()
    text = json.dumps(data, ensure_ascii=False, separators=(',', ':'))
    filling = {'TITLE': html.escape(title), 'DATA': re.sub('[<>&]', lambda match: f'\\u{ord(match[0]):04x}', text),
               **{name: shared[name] for name in parts}}
    source = template.read_text(encoding='utf-8')
    places = re.findall(r'@@(\w+)@@', source)
    if sorted(places) != sorted(filling):
        raise RuntimeError(f"The template {template} has the places {places}, not {list(filling)}")
    return re.sub(r'@@(\w+)@@', lambda match: filling[match[1]], source)


def write_page(path: str | os.PathLike[str], page: str, overwrite: bool) -> Path:
    """Write a page as UTF-8, with the same line ends on every system. Returns the path.

    :raises FileExistsError: if the file is there and overwrite is False
    """
    content = page.encode('utf-8')
    path = Path(path)
    with path.open('wb' if overwrite else 'xb') as file:
        file.write(content)
    return path
