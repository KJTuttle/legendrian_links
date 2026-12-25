"""Finding links by name (web/names.py): what each way to write a name finds, and that a mirror is only suggested."""
import unittest

from legendrian_links.data import LINKS
from legendrian_links.grid_diagrams import jones_polynomial_plat
from legendrian_links.web.names import LINK_NAMES, entry_called, find_names, has_words, read_table_name

# The Jones polynomials of the Knot Atlas (katlas.org/wiki/<knot>), as {power: coefficient}
ROLFSEN_JONES = {
    '3_1': {-1: 1, -3: 1, -4: -1},
    '4_1': {-2: 1, -1: -1, 0: 1, 1: -1, 2: 1},
    '5_2': {-1: 1, -2: -1, -3: 2, -4: -1, -5: 1, -6: -1},
    '6_1': {2: 1, 1: -1, 0: 2, -1: -2, -2: 1, -3: -1, -4: 1},
    '8_21': {-1: 2, -2: -2, -3: 3, -4: -3, -5: 2, -6: -2, -7: 1},
    '10_132': {-2: 1, -4: 1, -5: -1, -6: 1, -7: -1},
}


def same_and_near(text):
    """The names of the entries that have a name, and of those that are only suggested."""
    found = find_names(text)
    return [item.name for item in found if item.same], [item.name for item in found if not item.same]


class TestLinkNames(unittest.TestCase):

    def test_every_entry_has_its_own_name(self):
        for name in LINK_NAMES:
            for text in (name, name.upper(), f' {name} ', name.replace('(', '').replace(')', '')):
                self.assertEqual(entry_called(text), name)

    def test_mirrors_in_the_names_of_the_examples(self):
        """An m in the name of an example means the mirror of the knot in the Knot Atlas."""
        tables = {name: read_table_name(name) for name in LINKS}
        numbered = {name: parts for name, parts in tables.items() if parts and parts.mirror is not None}
        self.assertEqual({parts.table for parts in numbered.values()}, set(ROLFSEN_JONES))
        for name, (table, mirror, _) in numbered.items():
            jones = jones_polynomial_plat(LINKS[name]['n_strands'], LINKS[name]['front_crossings'])
            self.assertEqual({-power if mirror else power: c for power, c in jones.items() if c},
                             ROLFSEN_JONES[table], name)

    def test_names_of_one_entry(self):
        for name, texts in {
                'm3_1': ('m(3_1)', 'M3_1', 'm 3_1', 'm3\N{SUBSCRIPT ONE}', 'm(3\N{SUBSCRIPT ONE})', '$m(3_1)$',
                         'm(3_{1})', 'trefoil', 'right-handed trefoil', 'Right handed trefoil knot', 'right trefoil',
                         'positive trefoil', 'T(2,3)', 'T(2, 3)', '(2,3) torus knot'),
                '4_1': ('figure eight', 'Figure-eight knot', 'figure 8', 'm(4_1)'),
                'unknot': ('Unknot',),
                'L2a1_1': ('Hopf link', 'hopf', 'L2a1', 'm(L2a1)'),
                'm5_2_1': ('m(5_2)', 'm(5_2)_1'),
                'm6_1_2': ('m(6_1)',),
                'm8_21': ('m(8_21)',),
                'm(L5a1)_1': ('m(L5a1)', 'mL5a1'),
                'm10_132_nv': ('m10\N{SUBSCRIPT ONE}\N{SUBSCRIPT THREE}\N{SUBSCRIPT TWO}_nv', '$m10_{132}$_nv'),
                'K9_46': ('k9_46',),
                'polyfillable': ('Polyfillable',)}.items():
            for text in texts:
                self.assertEqual(entry_called(text), name, text)

    def test_names_of_several_entries(self):
        for text, names in {
                'stevedore': ['6_1', 'm6_1_2'], "Stevedore's knot": ['6_1', 'm6_1_2'],
                'Whitehead link': ['L5a1_1', 'L5a1_2', 'm(L5a1)_1'], 'L5a1': ['L5a1_1', 'L5a1_2'],
                "Solomon's link": ['L4a1_1', 'm(L4a1)_1', 'm(L4a1)_2'],
                'm(10_132)': ['m10_132_v', 'm10_132_nv'], 'K10_140': ['K10_140_1', 'K10_140_2']}.items():
            self.assertEqual(same_and_near(text)[0], names, text)
            self.assertIsNone(entry_called(text))
        # A name for both mirror images says which are which
        notes = {item.name: item.note for item in find_names('stevedore')}
        self.assertNotIn('mirror', notes['6_1'])
        self.assertTrue(notes['m6_1_2'].startswith("the mirror of Rolfsen's 6_1; "))

    def test_never_the_mirror(self):
        """An entry of the other hand, or of an unknown one, is only suggested."""
        for text, near in {
                '3_1': ['m3_1'], '3\N{SUBSCRIPT ONE}': ['m3_1'], '$3_1$': ['m3_1'], '3_{1}': ['m3_1'],
                'left-handed trefoil': ['m3_1'], 'left trefoil': ['m3_1'], 'negative trefoil': ['m3_1'],
                '5_2': ['m5_2_1'], '8_21': ['m8_21'],
                '10_132': ['m10_132_v', 'm10_132_nv'], '9_46': ['K9_46'], 'm(9_46)': ['K9_46'],
                '11n_139': ['K11n139']}.items():
            self.assertEqual(same_and_near(text), ([], near), text)
        self.assertEqual(find_names('3_1')[0].note, "right-handed trefoil, the mirror of Rolfsen's 3_1")
        self.assertIn('does not say which mirror image', find_names('9_46')[0].note)
        # The atlas lists L10n57_2 under L10n57, but it has the Jones polynomial of the mirror
        self.assertEqual(same_and_near('L10n57'), (['L10n57_1'], ['L10n57_2', 'm(L10n57)_1']))
        self.assertEqual(entry_called('L10n57_2'), 'L10n57_2')
        # Whatever is typed, an entry that has the name also has its hand
        for text in LINK_NAMES:
            asked = read_table_name(text)
            for name in same_and_near(text)[0] if asked else []:
                self.assertEqual(read_table_name(name).mirror, asked.mirror, text)

    def test_orientations_of_linkinfo(self):
        """L9n1{0} is L9n1 with an orientation, and not L9n10. The entries do not say theirs, so they are suggested."""
        for text in ('L9n1{0}', 'L9n1{1}', 'l9n1 {0}'):
            self.assertEqual(same_and_near(text), ([], ['L9n1_1', 'm(L9n1)_1', 'm(L9n1)_2']), text)
        self.assertEqual(same_and_near('m(L9n1{1})'), ([], ['L9n1_1', 'm(L9n1)_1', 'm(L9n1)_2']))
        self.assertEqual(same_and_near('L2a1{1}'), ([], ['L2a1_1']))
        for text in ('L11n14{0}', 'm(L11n14{0})', 'L6a4{1,0}'):    # links without an entry
            self.assertEqual(find_names(text), [], text)
        # The braces of LaTeX still hold a subscript
        self.assertEqual([entry_called(text) for text in ('$m(3_{1})$', '$L5a1_{1}$')], ['m3_1', 'L5a1_1'])

    def test_other_text(self):
        for text in ('', 'nope', '8_19', 'm3', 'L5a1_9', '3_1_7', 'q + 2', 'tb -1'):
            self.assertEqual(find_names(text), [], text)

    def test_search_by_words(self):
        def found(text):
            return [name for name, entry in LINK_NAMES.items() if has_words(text.lower().split(), name, entry['note'])]
        # The start of a name, with or without its m or K, and not characters inside it
        self.assertEqual(found('10_1'), ['m10_132_v', 'm10_132_nv', 'K10_140_1', 'K10_140_2'])
        self.assertEqual(found('l10n5'), found('L10n5'))
        self.assertIn('m(L10n54)_1', found('L10n5'))
        # The start of a word inside a name
        for text in ('double trefoil', 'double_trefoil', 'trefoil doub', 'Double'):
            self.assertEqual(found(text), ['poly_double_trefoil'], text)
        self.assertEqual(found('nv'), ['m10_132_nv'])
        for text in ('3_1', '4_1'):
            self.assertFalse([name for name in found(text) if name.startswith(('L', 'm(L'))], text)
        for text in ('5_1', '7_2', '139', '(', '0_1', 'ouble', 'a3'):
            self.assertEqual(found(text), [], text)
        # The start of a word of the note, or a whole number of it
        self.assertEqual(found('tref'), ['m3_1', 'poly_double_trefoil'])
        self.assertIn('L2a1_1', found('component atlas'))
        self.assertIn('unknot', found('tb -1'))
        self.assertTrue(found('tb 1'))
        for name in found('tb 1'):
            self.assertRegex(LINK_NAMES[name]['note'], r'(?<![-\d])1(?!\d)')
        self.assertFalse(set(found('tb -10')) & {'unknot', 'L2a1_1'})


if __name__ == '__main__':
    unittest.main()
