"""Writes the HTML pages and pictures of docs/in_action.md and docs/examples.md into docs/in_action/.

Run from the root of the repository with

    python docs/figures/make_action_pages.py          the pages and the pictures
    python docs/figures/make_action_pages.py --pages  only the pages, which needs nothing installed besides the package

The pictures need what make_screenshots.py needs (weasyprint and pymupdf), Pillow, and Node with the package jsdom, for
example `npm install --prefix ~/jsdom jsdom` and then `JSDOM_FOLDER=~/jsdom python docs/figures/make_action_pages.py`.
No browser is started: saved_page.mjs runs the script of a page and hands the result to WeasyPrint. So the text can be
set slightly differently from what a browser shows, and menus and sliders are drawn by the style below.

browser/build.py copies the pages into the browser version, which publishes them.
"""
import argparse
import io
import json
import os
import subprocess
import sys
from pathlib import Path

os.environ.setdefault('LEGENDRIAN_LINKS_LOG_LEVEL', 'WARNING')
HERE = Path(__file__).resolve().parent
OUT = HERE.parent / 'in_action'
sys.path[:0] = [str(HERE.parents[1] / 'src'), str(HERE)]

from legendrian_links import PlatDiagram
from legendrian_links.grid_diagrams import GridDiagram
from legendrian_links.grid_equivalence import compare_legendrian_knots
from legendrian_links.linearized_pages import save_linearized_homology
from legendrian_links.move_steps import save_stabilization, save_steps
from legendrian_links.ruling_pages import save_rulings
from legendrian_links.transverse import Braid, compare_transverse_knots, decide_stabilization

# Chekanov's two knots of type m(5_2), as in section 6.6 of docs/code_explanation.md
CHEKANOV = [(6, [1, 2, 0, 2, 0, 1, 3, 4, 2, 3, 3, 1]), (4, [1, 2, 0, 2, 0, 1, 1, 0, 2, 2, 1])]
M8_21 = (6, [1, 1, 3, 3, 2, 2, 1, 3])      # m8_21 of data/links.json
KNOT_9_42 = ([8, 4, 3, 2, 5, 7, 6, 1], [2, 1, 7, 6, 8, 4, 3, 5])      # docs/comparing_knots.md, as its mirror below
PLATS_9_42 = [[1, 2, 3, 4, 2, 3, 5, 6, 0, 4, 1, 3, 0, 6, 4, 1, 0, 6, 5, 3, 2, 4, 3, 2, 1],
              [1, 2, 3, 4, 5, 6, 4, 5, 6, 2, 5, 3, 6, 0, 5, 2, 6, 5, 4, 6, 5, 4, 3, 2, 1]]


def make_pages() -> None:
    """Write every HTML page into docs/in_action/."""
    OUT.mkdir(exist_ok=True)
    x, o = KNOT_9_42
    knot, reverse = GridDiagram.from_xo(x, o), GridDiagram.from_xo(o, x)
    save_steps(OUT / 'grid_moves.html', knot, reverse, compare_legendrian_knots(knot, reverse),
               title='A knot of type 9_42 and its reverse', overwrite=True)

    plats = [PlatDiagram(8, crossings, lazy_disks=True) for crossings in PLATS_9_42]
    save_steps(OUT / 'different_knots.html', *plats,
               compare_legendrian_knots(*plats, trivial_symmetry=True, find_steps=1),
               title='A knot of type 9_42 and its Legendrian mirror', overwrite=True)

    braid = Braid(4, [-3, 1, 2, -3, -2, 3, 1, -2, -3])
    grid = GridDiagram.from_xo([5, 8, 9, 2, 6, 1, 7, 4, 3], [9, 1, 4, 7, 8, 5, 3, 2, 6])
    save_steps(OUT / 'braid_moves.html', braid, grid, compare_transverse_knots(braid, grid),
               title='A braid and a grid of the same transverse knot of type 9_44', overwrite=True)

    first, second = Braid(3, [1, 1, 1, -2, -2, 1, 1, -2]), Braid(3, [1, 1, -2, -2, 1, 1, 1, -2])
    save_steps(OUT / 'negative_flype.html', first, second, compare_transverse_knots(first, second),
               title='Two transverse knots of one type, joined by a negative flype', overwrite=True)

    stabilized = Braid(4, [2, 1, -2, 3, 2, -1, -3])
    save_stabilization(OUT / 'stabilization.html', stabilized, decide_stabilization(stabilized), overwrite=True)

    save_rulings(OUT / 'rulings.html', PlatDiagram(*M8_21), rho=0, title='The normal rulings of m(8_21)',
                 overwrite=True)
    save_linearized_homology(OUT / 'homology_m8_21.html', PlatDiagram(*M8_21), coeff_mod=2,
                             title='Linearized homology of m(8_21)', overwrite=True)
    for i, (n_strands, crossings) in enumerate(CHEKANOV, 1):
        save_linearized_homology(OUT / f'homology_chekanov_{i}.html', PlatDiagram(n_strands, crossings), coeff_mod=2,
                                 title=f"Linearized homology of Chekanov's {('first', 'second')[i - 1]} knot",
                                 overwrite=True)


# What a browser would do that WeasyPrint does not: buttons as wide as their text, a list that scrolls, and the menus,
# tick boxes and sliders that saved_page.mjs puts in place of the controls
PAGE_CSS = '''
button { width: auto !important; height: auto !important; }
label > * { flex-shrink: 0; }
#list { max-height: 640px !important; overflow: hidden !important; }
#list button { display: block !important; }
#list .number { display: inline-block; margin-right: 8px; }
#list .switches { display: inline-block; margin-right: 14px; }
.shown-menu { border: 1px solid #9aa5ab; border-radius: 5px; padding: 3px 9px; background: white; white-space: pre; }
.shown-ticked, .shown-open { display: inline-block; width: 13px; height: 13px; border: 1px solid #6b7780;
  border-radius: 3px; font-size: 11px; line-height: 13px; text-align: center; vertical-align: -2px; }
.shown-ticked { background: #124e66; color: white; border-color: #124e66; }
.shown-slider { display: inline-block; width: 112px; height: 4px; margin-right: 6px; background: #c5cdd1;
  border-radius: 2px; vertical-align: 4px; }
.shown-slider span { display: block; width: 12px; height: 12px; border-radius: 6px; background: #124e66;
  position: relative; top: -4px; }
'''
WIDTH, STAGE = 1100, 760      # the width of the picture and of the part of the page with the drawings, in pixels
NEXT = '#next'

# (picture, page, what a reader does first, where the picture ends, whether it leaves out the header). It ends above a
# text or, for (heading, text), above the last such heading above text
PAGE_SHOTS = [
    ('grid_moves.png', 'grid_moves.html', [NEXT] * 6, 'Vertical edges run', False),
    ('grid_moves_front.png', 'grid_moves.html', [NEXT] * 6 + [['#view', 'front']], 'Click on an edge', True),
    ('different_knots.png', 'different_knots.html', [], 'Vertical edges run', False),
    ('braid_moves.png', 'braid_moves.html', [NEXT] * 14, 'The braid runs', False),
    ('negative_flype.png', 'negative_flype.html', [NEXT], 'The braid runs', False),
    ('rulings.png', 'rulings.html', [], 'At a crossing the strand', False),
    ('homology_m8_21.png', 'homology_m8_21.html', [NEXT], ('Arrow', 'stays'), True),
    ('homology_chekanov_1.png', 'homology_chekanov_1.html', [], ('Arrow', 'gives'), True),
    ('homology_chekanov_2.png', 'homology_chekanov_2.html', [], ('Arrow', 'gives'), True),
]


def _side(diagram: str) -> str:
    return diagram.replace('&', '%26')


CHEKANOV_URLS = [f'n_strands={n}&crossings={",".join(map(str, crossings))}' for n, crossings in CHEKANOV]
GRID_URLS = [f'grid_x={",".join(map(str, x))}&grid_o={",".join(map(str, o))}' for x, o in (KNOT_9_42, KNOT_9_42[::-1])]
# (picture, URL of the web app, top, bottom), with top and bottom as in make_screenshots.SHOTS. bottom can also be
# (heading, text), as above
WEB_SHOTS = [
    ('web_chekanov_form.png', f'/?{CHEKANOV_URLS[0]}&auto_dgas=lch', None, ('Chords', 'Labeled by their')),
    ('web_compare_chekanov.png', f'/compare?a={_side(CHEKANOV_URLS[0])}&b={_side(CHEKANOV_URLS[1])}',
     ('Invariants', 'These links are not Legendrian isotopic'), None),
    ('web_compare_9_42.png', f'/compare?a={_side(GRID_URLS[0])}&b={_side(GRID_URLS[1])}',
     ('Invariants', 'They agree on every invariant'), None),
    ('web_moves_9_42.png', f'/moves?a={_side(GRID_URLS[0])}&b={_side(GRID_URLS[1])}', None, 'Second:'),
    ('web_symplectic_homology.png', '/?n_strands=4&crossings=1,1&sh=True&sh_max_weight=10', None,
     ('Chords', 'Labeled by their')),
]


def make_pictures() -> None:
    """Write every picture into docs/in_action/."""
    import make_screenshots as shots
    from PIL import Image
    pymupdf, weasyprint = shots.pymupdf, shots.weasyprint

    def last_above(page, heading, text):
        """The height just above the last place with heading that is not below the first place with text."""
        limit = shots.first_hit(page, text).y0 + 1
        return max(r.y0 for r in page.search_for(heading) if r.y0 <= limit) - 8

    def save(page, clip, name):
        pixels = page.get_pixmap(matrix=pymupdf.Matrix(1.5, 1.5), clip=clip)
        picture = Image.open(io.BytesIO(pixels.tobytes('png'))).convert('RGB')
        picture.quantize(256, dither=Image.Dither.NONE).save(OUT / name, optimize=True)
        print('wrote', name, picture.size)

    for name, source, actions, end, below_header in PAGE_SHOTS:
        command = ['node', str(HERE / 'saved_page.mjs'), str(OUT / source), json.dumps(actions), str(STAGE)]
        html = subprocess.run(command, capture_output=True, text=True, encoding='utf-8', check=True).stdout
        css = f'@page {{ size: {WIDTH}px 4000px; margin: 14px; }}' + PAGE_CSS
        if below_header:
            css += 'header { display: none !important; }'
        pdf = weasyprint.HTML(string=html).write_pdf(stylesheets=[weasyprint.CSS(string=css)])
        page = pymupdf.open(stream=pdf, filetype='pdf')[0]
        bottom = last_above(page, *end) if isinstance(end, tuple) else shots.first_hit(page, end).y0 - 6
        save(page, pymupdf.Rect(0, 0, page.rect.x1, bottom), name)

    client = shots.APP.test_client()
    for name, url, top, end in WEB_SHOTS:
        page, height = shots.render(client, client.get(url).get_data(as_text=True))
        if isinstance(end, tuple):
            height, end = last_above(page, *end), None
        save(page, shots.crop(page, height, top, end), name)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description='Write the pages and pictures of docs/in_action.md.')
    parser.add_argument('--pages', action='store_true', help='write only the HTML pages')
    only_pages = parser.parse_args().pages
    make_pages()
    if not only_pages:
        make_pictures()
