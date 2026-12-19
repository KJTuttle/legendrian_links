"""Renders the web app's pages shown in the README as PNG pictures, without a browser.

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

import pymupdf  # noqa: E402
import weasyprint  # noqa: E402
from weasyprint.urls import URLFetcherResponse  # noqa: E402

from legendrian_links.web.app import APP  # noqa: E402

STATIC = os.path.join(ROOT, 'src', 'legendrian_links', 'web', 'static')
WIDTH_PX = 1100
ZOOM = 1.5
# Page size and margins, and what a browser would do that WeasyPrint does not: hide the content of closed <details>
PRINT_CSS = (f'@page {{ size: {WIDTH_PX}px 6000px; margin: 16px; }} body {{ max-width: none; }} '
             'details:not([open]) > *:not(summary) { display: none !important; } '
             'table button { width: auto !important; }')

# (file name, URL, (top, bottom) as fractions of the page height to keep)
SHOTS = [
    ('screenshot_trefoil_signs.png', '/?n_strands=4&crossings=1,1,1&lch_signs=True', (0, 1)),
    ('screenshot.png', '/?n_strands=6&crossings=3,1,2,2,1,3,3&auto_dgas=rsft', (0, 1)),
    ('spec_poly_screenshot.png', '/?n_strands=6&crossings=3,1,2,2,1,3,3&auto_dgas=rsft&spec_poly=True',
     (0.685, 0.84)),
    ('screenshot_one_handle.png',
     '/?n_strands=4&crossings=1,1,1&num_one_handle=1&num_strands_per_handle=2&lch_signs=True', (0.13, 0.53)),
]


def render(client, url):
    """A PNG (as a pymupdf Pixmap) of the page at url, cropped below at the last thing drawn."""
    html = client.get(url).get_data(as_text=True)

    def fetch(address, *args, **kwargs):
        response = client.get(address.replace('http://localhost', ''))
        return URLFetcherResponse(address, body=response.data, headers={'Content-Type': response.mimetype})

    document = weasyprint.HTML(string=html, base_url='http://localhost/', url_fetcher=fetch)
    pdf = pymupdf.open(stream=document.write_pdf(stylesheets=[weasyprint.CSS(string=PRINT_CSS)]), filetype='pdf')
    page = pdf[0]
    bottoms = [b[3] for b in page.get_text('blocks')] + [d['rect'].y1 for d in page.get_drawings()]
    height = min(max(bottoms) + 20, page.rect.y1)
    return page, height


def main():
    """Render every picture in SHOTS into the web app's static folder."""
    client = APP.test_client()
    for name, url, (top, bottom) in SHOTS:
        page, height = render(client, url)
        clip = pymupdf.Rect(0, height * top, page.rect.x1, height * bottom)
        path = os.path.join(STATIC, name)
        page.get_pixmap(matrix=pymupdf.Matrix(ZOOM, ZOOM), clip=clip).save(path)
        print('wrote', os.path.relpath(path, ROOT))


if __name__ == '__main__':
    main()
