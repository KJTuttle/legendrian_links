"""The names of links: the entries the web app has (LINK_NAMES), and finding them by the ways people write a name
(find_names).

Names follow the Knot Atlas: the Rolfsen table for knots, where 3_1 is the left-handed trefoil and m3_1 or m(3_1) its
mirror, and the Thistlethwaite table for links. The K names of the examples come from lch.sage, which does not say which
mirror image each one is. A link is never found as its mirror: the mirror is only suggested, and labeled. For a name of
LinkInfo with an orientation, as in L9n1{0}, everything found is only suggested."""
from __future__ import annotations

import re
import unicodedata
from collections.abc import Sequence
from typing import Any, NamedTuple

from legendrian_links import atlas
from legendrian_links.data import LINKS

# Shown wherever a mirror is suggested
NAMING_NOTE = ('Names follow the Knot Atlas, which has the Rolfsen table for knots: 3_1 is the left-handed trefoil. '
               'Other tables can differ.')

# Common names, as common_form writes them, with the names they stand for. One that does not say which mirror image is
# meant stands for both, except the trefoil, which is the right-handed one unless it says otherwise
COMMON_NAMES = {
    'trefoil': ('m(3_1)',),
    'right handed trefoil': ('m(3_1)',),
    'right trefoil': ('m(3_1)',),
    'positive trefoil': ('m(3_1)',),
    't(2,3)': ('m(3_1)',),
    '(2,3) torus': ('m(3_1)',),
    'left handed trefoil': ('3_1',),
    'left trefoil': ('3_1',),
    'negative trefoil': ('3_1',),
    'figure eight': ('4_1',),
    'figure 8': ('4_1',),
    'stevedore': ('6_1', 'm(6_1)'),
    'hopf': ('L2a1',),
    'solomon': ('L4a1', 'm(L4a1)'),
    'whitehead': ('L5a1', 'm(L5a1)'),
}
# Links that are their own mirrors, so m(4_1) is 4_1 too. (The Hopf link is one without orientations, as in the atlas)
OWN_MIRRORS = ('4_1', 'L2a1')


def all_link_names() -> dict[str, dict[str, Any]]:
    """The links the page can show by name: the examples of data/links.json, then the two-component atlas links."""
    names: dict[str, dict[str, Any]] = {}
    for key, value in LINKS.items():
        names[key] = {'n_strands': value['n_strands'], 'front_crossings': value['front_crossings'],
                      'note': value.get('comment', '').strip()}
    for key, value in atlas.ATLAS_LINKS.items():
        names[key] = {'n_strands': value['n_strands'], 'front_crossings': value['front_crossings'],
                      'note': f"two-component link of the Legendrian link atlas, tb {value['tb']}, rot {value['rot']}"}
    return names


LINK_NAMES = all_link_names()


class TableName(NamedTuple):
    """The parts of a name such as m(L5a1)_1."""
    table: str             # the name in its table, without a K: 3_1, 11n139 or L5a1
    mirror: bool | None    # whether it is the mirror of that; None when it is not known
    entry: str             # what tells entries with the same name apart, such as 1 or nv, else ''


# LinkInfo writes which components are reversed in braces after the name of a link: L9n1{0}, L6a4{1,0}
ORIENTATION = re.compile(r'(l\d+[an]\d+)\s*(\{[01](?:\s*,\s*[01])*\})', re.IGNORECASE)


def plain_form(text: str) -> str:
    """A name without its capitals, spaces and parentheses, the $ and braces of LaTeX or the orientation of LinkInfo,
    and with subscript digits written after _: M(3_1), $m(3_{1})$ and m3 with a subscript 1 are all m3_1."""
    lowered = re.sub(r'[\u2080-\u2089]+', lambda digits: '_' + unicodedata.normalize('NFKC', digits[0]),
                     ORIENTATION.sub(r'\1', text))
    return re.sub(r'[\s(){}$]', '', lowered).lower()


def common_form(text: str) -> str:
    """A common name without its capitals, hyphens, 's, the words knot and link, and spaces after commas."""
    words = re.sub(r"['\N{RIGHT SINGLE QUOTATION MARK}]s\b|(?<=,)\s+", '', text.lower()).replace('-', ' ').split()
    return ' '.join(word for word in words if word not in ('knot', 'link'))


def read_table_name(text: str) -> TableName | None:
    """The parts of a name of a table or of an entry; None for any other text."""
    match = re.fullmatch(r'(m?)(k?)(\d+_\d+|\d+[an]_?\d+|l\d+[an]\d+)(?:_(\w+))?', plain_form(text))
    if match is None:
        return None
    mirror, k, table, entry = match.groups()
    # KnotInfo writes 11n_139 for 11n139
    table = re.sub(r'([an])_', r'\1', table).replace('l', 'L')
    return TableName(table, None if k and not mirror else bool(mirror), entry or '')


ENTRIES = {plain_form(name): name for name in LINK_NAMES}
TABLE_NAMES = {name: parts for name in LINK_NAMES if (parts := read_table_name(name))}
# The atlas lists this one as L10n57, but it has the Jones polynomial of the mirror (docs/atlas_links.md)
TABLE_NAMES['L10n57_2'] = TableName('L10n57', None, '2')


class Found(NamedTuple):
    """An entry that a name finds."""
    name: str
    note: str        # what to say about it
    same: bool       # it has the name that was asked for. If not, it may only be suggested
    mirror: bool     # the note calls it a mirror, so NAMING_NOTE belongs beside it


def mirror_note(name: str) -> str:
    """What an entry is, next to its mirror."""
    table, mirror, _ = TABLE_NAMES[name]
    if name == 'm3_1':
        return "right-handed trefoil, the mirror of Rolfsen's 3_1"
    if name == 'L10n57_2':
        return 'listed as L10n57 in the atlas, but with the Jones polynomial of its mirror'
    if mirror is None:
        return 'from lch.sage, which does not say which mirror image it is'
    label = table if table.startswith('L') else f"Rolfsen's {table}"
    return f'the mirror of {label}' if mirror else f'{label} itself, not its mirror'


def find_names(text: str) -> list[Found]:
    """The entries with this name, which can be an entry's own, one of a table or a common one, then those that may be
    suggested instead: its mirrors, and entries that may be. The entries do not say which orientation of LinkInfo they
    have, so for a name with one they are all only suggested."""
    own = ENTRIES.get(plain_form(text))
    asked = [parts for name in COMMON_NAMES.get(common_form(text), (text,)) if (parts := read_table_name(name))]
    if not asked:
        return [Found(own, LINK_NAMES[own]['note'], same=True, mirror=False)] if own else []
    oriented = ORIENTATION.search(text) is not None
    found = []
    for name, (table, mirror, entry) in TABLE_NAMES.items():
        if table != asked[0].table or asked[0].entry not in ('', entry):
            continue
        same = name == own if own else table in OWN_MIRRORS or mirror in [parts.mirror for parts in asked]
        note = LINK_NAMES[name]['note']
        if same and not (mirror and len(asked) > 1):
            found.append(Found(name, note, not oriented, mirror=False))
        else:
            found.append(Found(name, f'{mirror_note(name)}; {note}' if same else mirror_note(name),
                               same and not oriented, mirror=mirror is not None))
    return sorted(found, key=lambda item: not item.same)


def has_words(words: Sequence[str], name: str, note: str) -> bool:
    """Whether a link has every word of a search: its name, with or without its m or K, starts with the word, or a word
    inside its name does, as in poly_double_trefoil, or one in its note. What starts with a digit is not looked for
    inside names, so 3_1 does not find L6a3_1. A number must be all of a number of the note, so 1 does not find tb -1 or
    tb 10."""
    plain = plain_form(name)
    names = (plain, plain.removeprefix('m'), plain.removeprefix('k'))
    for word in words:
        start = plain_form(word)
        in_note = (r'(?<![\w-])' if word[0].isdigit() else r'(?<!\w)') + re.escape(word) + r'(?!\d)'
        in_name = start and (any(text.startswith(start) for text in names) or
                             (start[0].isalpha() and f'_{start}' in plain))
        if not in_name and not re.search(in_note, note.lower()):
            return False
    return True


def entry_called(text: str) -> str | None:
    """The entry that a name stands for; None when none or several have the name."""
    same = [item.name for item in find_names(text) if item.same]
    return same[0] if len(same) == 1 else None
