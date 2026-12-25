"""The drawing on the web app's result page, read back from its SVG: lines, arrows, base points, circles around chords,
outlines of disks and boxes of 1-handles are compared with the plat asked for and with the numbers on the page.

Nothing here uses the package's own geometry. Heights grow downwards, as on the screen, and one unit is the distance
between strands or between columns."""
import itertools
import random
import re
import unittest
from collections import Counter

from legendrian_links.web.app import APP


def close(p, q):
    return abs(p[0] - q[0]) < 0.02 and abs(p[1] - q[1]) < 0.02


def point(x, y):
    """Pixels to units: the drawing starts at (60, 10)."""
    return (float(x) - 60) / 50, (float(y) - 10) / 50


def table_after(page, heading):
    """The cells of the table that starts with this heading, row by row."""
    table = page[page.index(f'<th>{heading}</th>'):]
    return [[re.sub('<[^>]*>', '', cell).strip() for cell in re.findall(r'<t[hd].*?>(.*?)</t[hd]>', row, re.S)]
            for row in table[:table.index('</table>')].split('</tr>')[:-1]]


def t_powers(term):
    """The exponents of the t_k in a term of a differential, such as '-t<sub>0</sub>{2}/t<sub>1</sub><sup>2</sup>'."""
    powers = {}
    plain = re.sub(r'<su[bp]>(-?\d+)</su[bp]>', r' \1', term)
    for sign, part in zip((1, -1), plain.split('/'), strict=False):
        for k, exponent in re.findall(r't (\d+)(?: (-?\d+))?', part):
            powers[int(k)] = sign * int(exponent or 1)
    return powers


class Drawing:
    """The parts of the drawing. A line is ((x, y), (x + 1, y')), a crossing is (point, over line, under line)."""

    def __init__(self, page):
        svg = page[page.index('class="plat"'):]
        svg = svg[:svg.index('</svg>')]
        self.lines, self.colors, self.arrows = [], [], {}
        for a, b, c, d, color, arrow in re.findall(
                r'<line\s+x1="(.*?)" y1="(.*?)" x2="(.*?)" y2="(.*?)"\s+style="stroke:(rgb\(.*?\)).*?"\s*/>'
                r'(?:\s*<polygon class="orientation-arrow" points="(.*?)")?', svg):
            if arrow:
                self.arrows[len(self.lines)] = [point(*corner.split(',')) for corner in arrow.split()]
            self.lines.append((point(a, b), point(c, d)))
            self.colors.append(color)
        self.base_points = {int(k): point(x, y) for x, y, k in re.findall(
            r'<circle cx="(.*?)" cy="(.*?)" r="5".*?dy="4">(\d+)</tspan>', svg, re.S)}
        self.marks = {name: point(x, y) for name, x, y in re.findall(
            r'data-mark="chord-(.*?)" cx="(.*?)" cy="(.*?)"', svg)}
        self.disks = {int(i): [[point(*p.split(',')) for p in re.findall(r'[\d.]+,[\d.]+', polygon)]
                               for polygon in outline.split('Z')[:-1]]
                      for i, outline in re.findall(r'data-mark="disk-(\d+)" d="(.*?)"', svg)}
        self.boxes = [(point(x, y), float(height) / 50, int(k)) for x, y, height, k in re.findall(
            r'<rect x="([^"]*)" y="([^"]*)" width="20" height="([^"]*)" rx="5".*?>(\d+)</text>', svg, re.S)]
        self.width = max(end[0] for _, end in self.lines)
        self.crossings = []
        for (i, s), (j, t) in itertools.combinations(enumerate(self.lines), 2):
            before, after = s[0][1] - t[0][1], s[1][1] - t[1][1]
            if s[0][0] == t[0][0] and before * after < 0:
                r = before / (before - after)
                at = (s[0][0] + r, s[0][1] + r * (s[1][1] - s[0][1]))
                # The strand that goes down on the screen is on top
                self.crossings.append((at, i, j) if s[1][1] > s[0][1] else (at, j, i))

    def follow(self):
        """(direction of each line, 1 to the right and -1 to the left; the component of each line), from the arrows."""
        direction, component = {}, {}
        for k, base_point in self.base_points.items():
            (first,) = [i for i in self.arrows if close(self.lines[i][1], base_point)]
            tip, *back = self.arrows[first]
            i, d = first, 1 if tip[0] > back[0][0] else -1
            while i not in direction:
                direction[i], component[i] = d, k
                end = self.lines[i][1 if d == 1 else 0]
                neighbours = [(j, 1 if close(end, line[0]) else -1) for j, line in enumerate(self.lines)
                              if j != i and (close(end, line[0]) or close(end, line[1]))]
                ((i, d),) = neighbours
            assert (i, d) == (first, direction[first])
        return direction, component

    def side(self, points):
        """The lines and the corners along one side of a disk in one column, from left to right."""
        out = []
        for p, q in itertools.pairwise(points):
            (line,) = [i for i, (a, b) in enumerate(self.lines) if a[0] - 0.01 < p[0] < q[0] < b[0] + 0.01 and all(
                abs(a[1] + (x - a[0]) * (b[1] - a[1]) - y) < 0.02 for x, y in (p, q))]
            out += [self.chord_at(p)] if out else []
            out.append(line)
        return out

    def chord_at(self, p):
        """The name of the chord whose circle has its centre at p."""
        (name,) = [name for name, centre in self.marks.items() if close(centre, p)]
        return name

    def read_disk(self, i):
        """(positive corner, boundary): the boundary counterclockwise from there, as pairs of a line or the name of a
        negative corner and the way it is passed, 1 to the right and -1 to the left."""
        top, bottom, starts, ends = [], [], [], []
        for polygon in self.disks[i]:
            turn = next(n for n in range(1, len(polygon)) if polygon[n][0] <= polygon[n - 1][0])
            upper, lower = polygon[:turn], polygon[turn:][::-1]
            starts.append((upper[0], lower[0]))
            ends.append((upper[-1], lower[-1]))
            top += [(x, -1) for x in self.side(upper)]
            bottom += [(x, 1) for x in self.side(lower)]
        for (a, b), (c, d) in zip(ends, starts[1:], strict=False):
            assert close(a, c) and close(b, d), "the columns of a disk do not fit together"
        (left, left_2), (right, right_2) = starts[0], ends[-1]
        assert close(left, left_2) and close(right, right_2)
        if left[0] == 0:  # a left cusp
            return self.chord_at(right), top[::-1] + bottom
        assert right[0] == self.width  # a right cusp
        return self.chord_at(left), bottom + top[::-1]


class TestDrawing(unittest.TestCase):

    def page(self, n_strands, crossings, handles=()):
        url = f"/?n_strands={n_strands}&crossings={','.join(map(str, crossings))}&auto_dgas=lch"
        if handles:
            url += f"&num_strands_per_handle={','.join(map(str, handles))}"
        response = APP.test_client().get(url)
        self.assertEqual(response.status_code, 200, url)
        return response.get_data(as_text=True)

    def check(self, n_strands, crossings):
        page = self.page(n_strands, crossings)
        drawing = Drawing(page)
        # One crossing in each column, in the order of the list, then those of the right cusps
        by_column = sorted((int(at[0]), int(at[1])) for at, _, _ in drawing.crossings)
        self.assertEqual(by_column, list(enumerate([*crossings, *range(0, n_strands, 2)], 1)))

        direction, component = drawing.follow()
        self.assertEqual(set(direction), set(range(len(drawing.lines))))
        _, *knots = table_after(page, 'Knot')
        self.assertEqual(len(knots), len(drawing.base_points))
        colors = re.findall(r'<circle cx="7" cy="7" r="7" fill="(.*?)"', page)
        for i, k in component.items():
            self.assertEqual(drawing.colors[i], colors[k])
        # tb and the linking numbers from the signs of the crossings
        writhe = Counter()
        for _, over, under in drawing.crossings:
            writhe[frozenset((component[over], component[under]))] += direction[over] * direction[under]
        # Half of the cusps that go down minus those that go up
        turns = Counter()
        for i, (left, right) in enumerate(drawing.lines):
            if left[0] == 0 and right[1] > left[1]:
                turns[component[i]] += direction[i]
            # The strands of a right cusp have crossed once more before the drawing closes
            if right[0] == drawing.width and left[1] < right[1]:
                turns[component[i]] -= direction[i]
        for name, _color, tb, rot, *_ in knots:
            self.assertEqual((int(tb), int(rot)), (writhe[frozenset((int(name),))], turns[int(name)] / 2))
        if len(knots) > 1:
            _, *matrix = table_after(page[page.index('Linking matrix'):], 'Knot')
            for (i, row), j in itertools.product(enumerate(matrix), range(len(knots))):
                if i != j:
                    self.assertEqual(2 * int(row[1 + j]), writhe[frozenset((i, j))])

        # Each chord goes from the lower to the upper strand of its crossing
        names, below, above = table_after(page, 'Chord')
        self.assertEqual(len(names) - 1, len(drawing.crossings))
        for name, k, m in zip(names[1:], below[1:], above[1:], strict=True):
            ((_, over, under),) = [c for c in drawing.crossings if close(c[0], drawing.marks[name])]
            self.assertEqual((int(k), int(m)), (component[under], component[over]))
            self.assertEqual(int(re.match(r'\d+', name)[0]), int(drawing.marks[name][0]))

        # The outline of each disk against its term
        n_terms = 0
        for generator, row in re.findall(
                r'<tr role="row">\s*<td role="cell" class="formula">(.*?)</td>(.*?)</tr>', page, re.S):
            for disk, term in re.findall(r'data-disk="(\d+)">(.*?)</button>', row):
                n_terms += 1
                corner, boundary = drawing.read_disk(int(disk))
                self.assertEqual(f'{{{corner}}}', generator)
                self.assertEqual([f'{{{x}}}' for x, _ in boundary if isinstance(x, str)], re.findall(r'{.*?}', term))
                passed = Counter()
                for x, way in boundary:
                    if x in drawing.arrows:
                        passed[component[x]] += way * direction[x]
                self.assertEqual({k: e for k, e in passed.items() if e}, t_powers(term))
        self.assertEqual(n_terms, len(drawing.disks))
        return Counter({'disks': n_terms, 'knots with rot': sum(int(knot[3]) != 0 for knot in knots),
                        'links': len(knots) > 1})

    def test_random_plats(self):
        rng = random.Random(0)
        seen = Counter()
        for _ in range(30):
            n = rng.choice((2, 4, 4, 6, 6, 8))
            crossings = [rng.randrange(n - 1) for _ in range(rng.randint(1, 8))]
            with self.subTest(n=n, crossings=crossings):
                seen += self.check(n, crossings)
        self.assertGreater(min(seen[x] for x in ('disks', 'knots with rot', 'links')), 5, seen)

    def test_boxes_of_handles(self):
        """Handle k has a box at each end around its strands, which are numbered from the top."""
        drawing = Drawing(self.page(7, [4, 1, 5], (2, 3)))
        for k, strands in ((0, [0, 1]), (1, [2, 3, 4])):
            for x in (-0.4, drawing.width):
                with self.subTest(handle=k, x=x):
                    ((top, height),) = [(y, height) for (left, y), height, number in drawing.boxes
                                        if number == k and close((left, 0), (x, 0))]
                    self.assertEqual([y for y in range(7) if top <= y <= top + height], strands)


if __name__ == '__main__':
    unittest.main()
