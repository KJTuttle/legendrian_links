"""Answers the requests of the browser version (index.html) with the Flask web app, inside Pyodide: handle(url) returns
the page of a URL of the app, such as /?link=m3_1. The page is shown in a frame with no server behind it, so its style
sheet and script are put into the page itself, and bridge.js, put in as well, sends its links, forms and drawings back
to handle."""
from __future__ import annotations

from pathlib import Path

from legendrian_links.web.app import APP

STYLE_TAG = '<link rel="stylesheet" href="/static/app.css">'
SCRIPT_TAG = '<script src="/static/app.js"></script>'
# The header of a page that needs no style sheet, script or bridge (COMPLETE_PAGE in web/app.py)
COMPLETE_MARK = 'X-Complete-Page'
BRIDGE_PATH = Path(__file__).with_name('bridge.js')
CLIENT = APP.test_client()


def replace_once(page: str, old: str, new: str) -> str:
    """page with old, which must be there exactly once, replaced by new."""
    if page.count(old) != 1:
        raise ValueError(f"expected {old!r} once in the page, found it {page.count(old)} times")
    return page.replace(old, new)


def self_contained(page: str) -> str:
    """An HTML page of the app with app.css, app.js and bridge.js in it. Drawings (/draw.svg) are marked for bridge.js
    to fill in."""
    style, script = (CLIENT.get(f'/static/app.{kind}').get_data(as_text=True) for kind in ('css', 'js'))
    page = page.replace('<img src="/draw.svg', '<img data-draw="/draw.svg')
    # The bridge goes first, before any script of the page runs
    page = replace_once(page, STYLE_TAG, f'<style>{style}</style>\n<script>{BRIDGE_PATH.read_text()}</script>')
    return replace_once(page, SCRIPT_TAG, f'<script>{script}</script>')


def handle(url: str) -> list[str | int]:
    """[HTTP status, content type, file name (for exports, else ''), text] of the app's answer to a GET of url, or of
    the page it leads to. A page that is complete in itself, such as /steps, stays as it is."""
    response = CLIENT.get(url, follow_redirects=True)
    text = response.get_data(as_text=True)
    if response.mimetype == 'text/html' and not response.headers.get(COMPLETE_MARK):
        text = self_contained(text)
    filename = response.headers.get('Content-Disposition', '').partition('filename="')[2].rstrip('"')
    return [response.status_code, response.mimetype, filename, text]
