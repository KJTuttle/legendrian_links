"""The Python examples of README.md and docs/ run as doctests, so the docs stay in step with the code, and every link
between these pages leads somewhere."""
import contextlib
import doctest
import logging
import re
import tempfile
import unittest
from pathlib import Path

import pytest

from helpers import github_anchor

ROOT = Path(__file__).resolve().parent.parent
DOCS = ROOT / 'docs'
CODE_PAGES = sorted((DOCS / 'code_explanation').glob('*.md'))
PAGES = [ROOT / 'README.md', *sorted(DOCS.glob('*.md')), *CODE_PAGES]
IN_ACTION = 'https://kjtuttle.github.io/legendrian_links/in_action/'
# A block of code: its language and its text. A block can stand inside a list, with spaces before it.
BLOCK = re.compile(r'^ *```(\w*)\n(.*?)^ *```$', re.MULTILINE | re.DOTALL)


def name_of(page):
    return page.relative_to(ROOT).as_posix()


def text_of(page):
    return page.read_text(encoding='utf-8')


def examples_of(page):
    """The examples of a page as one session: its pycon blocks, and its python blocks that show prompts. The lines
    between them stay as empty lines, so that a failure names the right line of the page."""
    text, session, end = text_of(page), '', 0
    for block in BLOCK.finditer(text):
        if block[1] in ('pycon', 'python') and '>>> ' in block[2]:
            session += '\n' * text.count('\n', end, block.start(2)) + block[2]
            end = block.end(2)
    # The line that starts Python in a shell is no example
    return re.sub(r'^\$ .*$', '', session, flags=re.MULTILINE)


def anchors_of(page):
    """The anchors GitHub gives the headings of a page: the second heading with the same text gets -1, and so on."""
    anchors = set(re.findall(r'<a id="([^"]+)"', text_of(page)))
    for heading in re.findall(r'^#{1,6} (.*)$', BLOCK.sub('', text_of(page)), re.MULTILINE):
        # A link or a picture in a heading counts with its text only
        base = github_anchor(re.sub(r'\[([^\]]*)\]\([^)]*\)', r'\1', heading))
        anchor, number = base, 0
        while anchor in anchors:
            number += 1
            anchor = f'{base}-{number}'
        anchors.add(anchor)
    return anchors


def links_of(page):
    """The targets of the links and pictures of a page that are not web addresses, without code."""
    text = re.sub(r'(`+).+?\1', '', BLOCK.sub('', text_of(page)))
    targets = re.findall(r'\]\(([^)\s]+)\)', text) + re.findall(r'<img src="([^"]+)"', text)
    return [target for target in targets if not target.startswith(('http://', 'https://'))]


@pytest.mark.parametrize('page', [page for page in PAGES if examples_of(page).strip()], ids=name_of)
def test_examples(page):
    test = doctest.DocTestParser().get_doctest(examples_of(page), {}, name_of(page), str(page), 0)
    # Some examples write files
    with tempfile.TemporaryDirectory() as folder, contextlib.chdir(folder):
        result = doctest.DocTestRunner(optionflags=doctest.NORMALIZE_WHITESPACE).run(test)
    logging.disable(logging.NOTSET)    # some pages switch the log messages off
    assert result.attempted > 0
    assert result.failed == 0


class TestLinks(unittest.TestCase):

    def test_links_lead_somewhere(self):
        anchors = {page: anchors_of(page) for page in PAGES}
        for page in PAGES:
            for target in links_of(page):
                with self.subTest(page=name_of(page), target=target):
                    name, _, anchor = target.partition('#')
                    path = (page.parent / name).resolve() if name else page
                    self.assertTrue(path.exists())
                    if anchor:
                        self.assertIn(anchor, anchors[path])

    def test_index_lists_every_page(self):
        listed = {target.partition('#')[0] for target in links_of(DOCS / 'README.md')}
        self.assertEqual({page.name for page in DOCS.glob('*.md')} - listed, {'README.md'})

    def test_code_explanation_lists_its_pages(self):
        listed = {target.partition('#')[0] for target in links_of(DOCS / 'code_explanation.md')}
        self.assertEqual({page.relative_to(DOCS).as_posix() for page in CODE_PAGES} - listed, set())

    def test_live_pages(self):
        """The pages that the browser version publishes are those that the docs link to."""
        linked = {name for page in PAGES for name in re.findall(re.escape(IN_ACTION) + r'([\w.]+)', text_of(page))}
        self.assertEqual(linked, {path.name for path in (DOCS / 'in_action').glob('*.html')})


if __name__ == "__main__":
    unittest.main()
