"""Renders the web app's pages shown in docs/ as PNG pictures, without a browser.

Run from the root of the repository with

    python docs/figures/make_screenshots.py

It needs two packages that the app itself does not: weasyprint (HTML and CSS to PDF) and pymupdf (PDF to PNG), for
example `pip install weasyprint pymupdf`. The pages come from the app's own test client, computed in this process
with nothing saved. WeasyPrint runs no JavaScript, so the pictures show the pages as the server sends them: folded
sections (such as the Python code) stay folded, and nothing is marked or highlighted.
"""
import os
import sys

os.environ['LEGENDRIAN_WEB_TIMEOUT'] = '0'   # compute in this process
os.environ['LEGENDRIAN_WEB_STORE'] = 'off'   # save nothing
os.environ.setdefault('LEGENDRIAN_LINKS_LOG_LEVEL', 'WARNING')
HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.join(HERE, '..', '..')
sys.path.insert(0, os.path.join(ROOT, 'src'))

import pymupdf
import weasyprint
from weasyprint.urls import URLFetcherResponse

from legendrian_links.web.app import APP

STATIC = os.path.join(ROOT, 'src', 'legendrian_links', 'web', 'static')
WIDTH_PX = 1100
ZOOM = 1.5
# Page size and margins; no background or footer, so that a picture can end where the results do; and what a browser
# would do that WeasyPrint does not: hide the content of closed <details>
PRINT_CSS = (f'@page {{ size: {WIDTH_PX}px 6000px; margin: 16px; }} '
             'body { background: none !important; } footer { display: none; } '
             'details:not([open]) > *:not(summary) { display: none !important; } '
             'table button { width: auto !important; }')

# (file name, URL, top, bottom). The crop is found from the text on the page, so that it follows the content when the
# page changes. top is None for the top of the page, or (heading, text) for the last heading above the first place
# where text appears. bottom is None for the end of the page, or a text: the picture stops just above it.
SHOTS = [
    ('screenshot_trefoil_signs.png', '/?n_strands=4&crossings=1,1,1&lch_signs=True', None, None),
    ('screenshot.png', '/?n_strands=6&crossings=3,1,2,2,1,3,3&auto_dgas=rsft', None, None),
    ('spec_poly_screenshot.png', '/?n_strands=6&crossings=3,1,2,2,1,3,3&auto_dgas=rsft&spec_poly=True',
     ('RSFT augmentations', 'Poincare polynomials for RSFT'), 'Transverse pushoff'),
    ('screenshot_one_handle.png',
     '/?n_strands=4&crossings=1,1,1&num_one_handle=1&num_strands_per_handle=2&lch_signs=True',
     ('Diagram', 'Lagrangian resolution of the plat'), 'Linking matrix'),
]
MARGIN = 8  # points kept above the top heading and above the bottom text


def first_hit(page, s, below=0.0):
    """The rectangle of the first place on the page, at or below the height below, where the text s appears."""
    hits = sorted((r for r in page.search_for(s) if r.y0 >= below), key=lambda r: r.y0)
    if not hits:
        raise ValueError(f'text not found on the page: {s!r}')
    return hits[0]


def crop(page, height, top, bottom):
    """The clip rectangle of the picture, from the anchors top and bottom of SHOTS."""
    y0 = 0.0
    if top is not None:
        heading, anchor = top
        anchor_y = first_hit(page, anchor).y0
        above = [r for r in page.search_for(heading) if r.y1 <= anchor_y + 1]
        if not above:
            raise ValueError(f'heading {heading!r} not found above {anchor!r}')
        y0 = max(r.y0 for r in above) - MARGIN
    y1 = height if bottom is None else first_hit(page, bottom, below=y0 + MARGIN + 1).y0 - MARGIN
    return pymupdf.Rect(0, y0, page.rect.x1, y1)


def render(client, html, css=''):
    """The first page of an HTML page of the app as PDF, with css added, and the height of the last thing drawn."""
    def fetch(address, *args, **kwargs):
        response = client.get(address.replace('http://localhost', ''))
        return URLFetcherResponse(address, body=response.data, headers={'Content-Type': response.mimetype})

    document = weasyprint.HTML(string=html, base_url='http://localhost/', url_fetcher=fetch)
    pdf = pymupdf.open(stream=document.write_pdf(stylesheets=[weasyprint.CSS(string=PRINT_CSS + css)]), filetype='pdf')
    page = pdf[0]
    bottoms = [b[3] for b in page.get_text('blocks')] + [d['rect'].y1 for d in page.get_drawings()]
    height = min(max(bottoms) + 20, page.rect.y1)
    return page, height


def main():
    """Render every picture in SHOTS into the web app's static folder."""
    client = APP.test_client()
    for name, url, top, bottom in SHOTS:
        page, height = render(client, client.get(url).get_data(as_text=True))
        clip = crop(page, height, top, bottom)
        path = os.path.join(STATIC, name)
        page.get_pixmap(matrix=pymupdf.Matrix(ZOOM, ZOOM), clip=clip).save(path)
        print('wrote', os.path.relpath(path, ROOT))


if __name__ == '__main__':
    main()
