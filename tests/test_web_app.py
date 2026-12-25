"""The web app's checks, limits, form and invariants: bad input gets a 400 with the reason, text from the URL is
escaped, big or slow requests are stopped, and the page offers the form, the link menu, mod p coefficients,
rulings, symplectic homology and simplify."""
import contextlib
import json
import re
import time
import unittest
from pathlib import Path
from unittest import mock

from legendrian_links.surgery.assemble import SurgeryResult
from legendrian_links.web import app as web, compute
from legendrian_links.web.app import APP
from legendrian_links.web.arguments import KNOWN_ARGS, LinkRequest, parse_int_list, unused_settings
from legendrian_links.web.jobs import JobRunner
from legendrian_links.web.store import ResultStore

README = Path(__file__).resolve().parent.parent / 'README.md'
STATIC = Path(web.__file__).parent / 'static'


@contextlib.contextmanager
def app_config(**config):
    """Run with these APP.config values, a store that saves nothing and fresh jobs, so a saved result or a job from
    another test is not reused; then put the old values back."""
    config = {'STORE': ResultStore(None), 'JOBS': JobRunner(2), **config}
    old = {key: APP.config[key] for key in config}
    APP.config.update(config)
    try:
        yield
    finally:
        APP.config.update(old)


class TestWebInputChecks(unittest.TestCase):

    def setUp(self):
        self.client = APP.test_client()

    def get(self, url):
        response = self.client.get(url)
        return response.status_code, response.get_data(as_text=True)

    def assert_bad(self, url, reason):
        status, html = self.get(url)
        self.assertEqual(status, 400, url)
        self.assertIn('class="error"', html)
        self.assertIn(reason, html)
        # The form comes back so the request can be fixed
        self.assertIn('<form method="get"', html)

    def test_out_of_range_crossings_get_a_reason(self):
        self.assert_bad('/?n_strands=4&crossings=9', 'Crossing 9 is out of range')
        self.assert_bad('/?n_strands=4&crossings=-1', 'out of range')

    def test_bad_counts(self):
        self.assert_bad('/?n_strands=0', 'n_strands must be at least')
        self.assert_bad('/?n_strands=3', 'n_strands')
        self.assert_bad('/?n_strands=4&crossings=1&n_copy=0', 'n_copy must be at least 1')
        self.assert_bad('/?n_strands=4&crossings=1&n_copy=-1', 'n_copy must be at least 1')

    def test_lists_of_numbers(self):
        for text in ('1,1,1', '1, 1, 1', '1 1 1', ' [1, 1, 1] ', '[1 1 1]'):
            self.assertEqual(parse_int_list(text, 'crossings'), [1, 1, 1], text)
        self.assertEqual(self.get('/?n_strands=4&crossings=1+1+1')[0], 200)
        self.assertEqual(self.get('/?grid_x=5+4+3+2+1&grid_o=[2,1,5,4,3]')[0], 200)
        self.assert_bad('/?n_strands=4&crossings=1;1;1', 'crossings must be whole numbers separated by commas or '
                                                         'spaces, such as 1,1,1, not &#39;1;1;1&#39;')
        for text in ('1,1,1,', '1,,1', '[]'):
            self.assert_bad(f'/?n_strands=4&crossings={text}', 'crossings has an empty entry')

    def test_odd_number_of_strands(self):
        self.assert_bad('/?n_strands=3', 'A plat needs an even number of strands, not 3')
        self.assert_bad('/?n_strands=4&num_strands_per_handle=3', 'minus the strands through 1-handles must be even')
        self.assertEqual(self.get('/?n_strands=3&num_strands_per_handle=1')[0], 200)

    def test_crossings_need_strands(self):
        self.assert_bad('/?crossings=1,1,1', 'n_strands')

    def test_only_one_way_to_give_the_link(self):
        self.assert_bad('/?link=m3_1&n_strands=4&crossings=1,1,1', 'link')

    def test_coeff_mod_0_is_lch_signs(self):
        """coeff_mod=0 in a URL gives the integer LCH differentials, as lch_signs=True does."""
        signs = self.client.get('/?n_strands=4&crossings=1,1,1&lch_signs=true').get_data(as_text=True)
        zero = self.client.get('/?n_strands=4&crossings=1,1,1&coeff_mod=0').get_data(as_text=True)
        self.assertIn('1 + {1}/t', zero)
        self.assertEqual(signs.count('/t<sub>0</sub>'), zero.count('/t<sub>0</sub>'))
        self.assert_bad('/?n_strands=4&crossings=1,1,1&coeff_mod=4', 'coeff_mod must be a prime')

    def test_flags_are_strict(self):
        status, _ = self.get('/?n_strands=2&crossings=0&mirror=yes')
        self.assertEqual(status, 200)
        self.assert_bad('/?n_strands=2&crossings=0&mirror=maybe', "mirror must be true or false")

    def test_orientation_flips_must_match_the_components(self):
        self.assert_bad('/?n_strands=4&crossings=1,1,1&orientation_flips=true,false',
                        'orientation_flips gives 2 values, but the link has 1 component')
        status, _ = self.get('/?n_strands=4&crossings=1,1,1&orientation_flips=true')
        self.assertEqual(status, 200)

    def test_lazy_disks_leaves_out_what_needs_the_disks(self):
        """The form has LCH ticked at first, so ticking "Only draw it" too gives the drawing, and says what is left
        out."""
        for query, left_out in (
                ('auto_dgas=lch', 'LCH'), ('lch_signs=true', 'LCH'), ('auto_dgas=lch,rsft', 'LCH, RSFT'),
                ('auto_dgas=lch&surgery_ch=true&sh=true', 'LCH, contact homology after surgery, symplectic homology'),
                ('rulings=true', None), ('', None)):
            with self.subTest(query=query):
                status, html = self.get(f'/?link=m3_1&lazy_disks=true&{query}')
                self.assertEqual(status, 200)
                self.assertIn('Only the drawing was made', html)
                self.assertEqual(re.findall(r'<p class="note">(.*?)</p>', html), [] if left_out is None else [
                    f'Not computed, since &#34;Only draw it&#34; is ticked: {left_out}.'])
                self.assertNotIn('<h2>LCH differentials</h2>', html)
                # Rulings need no disks
                self.assertEqual('<section id="rulings">' in html, query == 'rulings=true')

    def test_unknown_auto_dgas(self):
        self.assert_bad('/?link=m3_1&auto_dgas=lhc', 'auto_dgas')

    def test_notes_on_coefficients(self):
        over_z = 'LCH over Z gives only the differentials. Not computed: '
        for query, notes in (
                ('lch_signs=true', []),
                ('lch_signs=true&auto_dgas=lch', [over_z + 'augmentations.']),
                ('coeff_mod=0&auto_dgas=lch,rsft', [over_z + 'augmentations, RSFT.']),
                ('lch_signs=true&coeff_mod=3', [over_z + 'LCH mod 3.']),
                ('auto_dgas=lch,rsft&coeff_mod=3',
                 ['RSFT is computed over Z/2. The coefficients mod 3 are only for LCH.'])):
            with self.subTest(query=query):
                _, html = self.get(f'/?link=m3_1&{query}')
                self.assertEqual(re.findall(r'<p class="note">(.*?)</p>', html), notes)
        # Without a link, RSFT is on by default, but nobody asked for it
        self.assertNotIn('class="note"', self.get('/?lch_signs=true')[1])

    def test_unused_settings_get_a_note(self):
        for query, notes in (
                ('auto_dgas=lch&surgery_max_weight=99&sh_degrees=0-6&simplify=true', [
                    'contact homology after surgery is not computed: Weight at most',
                    'symplectic homology is not computed: Degrees',
                    'no homology after surgery is computed: Cancel pairs of generators first']),
                ('auto_dgas=lch&ruling_rho=0', ['ruling polynomials are not computed: Values of rho']),
                ('auto_dgas=lch&spec_poly=true&rsft_algebra=cyclic',
                 ['RSFT is not computed: Spectral sequence polynomials, Algebra']),
                ('auto_dgas=rsft&coeff_mod=3', ['LCH is not computed: Coefficients mod p']),
                ('lch_signs=true&aug_fill_na=0&lin_only=true',
                 ['no augmentations are computed: Fill unset values with, Linearized only']),
                # Used, or not given
                ('auto_dgas=lch,rsft&aug_fill_na=0&lin_only=true&spec_poly=true&rulings=true&ruling_rho=1', []),
                ('auto_dgas=lch&spec_poly=false&simplify=false&ruling_rho=&coeff_mod=3', [])):
            with self.subTest(query=query):
                status, html = self.get(f'/?link=m3_1&{query}')
                self.assertEqual(status, 200)
                self.assertEqual(re.findall(r'<p class="note">Not used, since (.*?)\.</p>', html), notes)

    def test_notes_name_settings_as_the_form_does(self):
        form = self.get('/form')[1].replace('<sub>1</sub>', '1')
        names = [name for name in KNOWN_ARGS if name.startswith(('surgery_', 'sh_', 'rsft_')) and name != 'surgery_ch']
        names += ['coeff_mod', 'aug_fill_na', 'lin_only', 'spec_poly', 'ruling_rho', 'simplify']
        for name in names:
            with self.subTest(name=name):
                req = LinkRequest(n_strands=2, crossings=[], strands_per_handle=[])
                setattr(req, name, 'given')
                label = unused_settings({name: 'given'}, req)[0].partition(': ')[2].rstrip('.')
                tag = re.search(rf'<label[^>]*>(?:(?!</label>).)*name="{name}".*?</label>', form, re.S)[0]
                self.assertIn(label, tag)

    def test_unknown_argument_gets_a_note(self):
        status, html = self.get('/?n_strands=2&crossings=0&n_strand=4')
        self.assertEqual(status, 200)
        self.assertIn('class="note"', html)
        self.assertIn('n_strand', html)


class TestWebInvalidFields(unittest.TestCase):

    def test_the_fields_at_fault_are_marked(self):
        for query, fields in (
            ('n_strands=4&crossings=9', ['crossings']),
            ('n_strands=5&crossings=1', ['n_strands']),
            ('crossings=1,1,1', ['n_strands']),
            ('link=no_such_link', ['link']),
            ('link=m3_1&n_strands=4', ['link', 'n_strands']),
            ('grid_x=1,2', ['grid_o']),
            ('grid_x=1,1&grid_o=2,2', ['grid_x', 'grid_o']),
            ('grid=0,0;x', ['grid']),
            ('link=m3_1&coeff_mod=4', ['coeff_mod']),
            ('link=m3_1&mirror=maybe', ['reverse_front']),
            ('link=m3_1&orientation_flips=true,false', ['orientation_flips']),
            ('link=m3_1&rsft_partition=x', ['rsft_partition']),
            ('link=m3_1&auto_dgas=lch,rsft&coeff_mod=3&aug_fill_na=2', ['aug_fill_na']),
            ('link=m3_1&rulings=true&ruling_rho=99', ['ruling_rho']),
            ('link=m3_1&sh=true&sh_loop_class=1', ['sh_handle_model']),
            ('link=m3_1&surgery_ch=true&surgery_degrees=x', ['surgery_degrees']),
        ):
            with self.subTest(query=query):
                response = APP.test_client().get('/?' + query)
                html = response.get_data(as_text=True)
                self.assertEqual(response.status_code, 400)
                marked = re.findall(r'<(?:input|select)[^>]* name="(\w+)"[^>]* aria-invalid="true" '
                                    r'aria-describedby="problem"', html)
                self.assertCountEqual(marked, fields)
                # The error is at the top of the page, with a link to a field, and right under that field
                self.assertEqual(html.count('id="problem"'), 1)
                target = re.search(r'<a href="#(\w+)">Go to the field</a>', html)[1]
                self.assertEqual(html.count(f' id="{target}"'), 1)
                between = html[html.index(f' id="{target}"'):html.index('id="problem"')]
                self.assertNotRegex(between, r'<(input|select|fieldset|summary)')


class TestWebEscaping(unittest.TestCase):

    def setUp(self):
        self.client = APP.test_client()

    def test_url_text_is_escaped_in_errors_and_the_form(self):
        script = '<script>alert(1)</script>'
        for url in [f'/?n_strands=3&crossings={script}', f'/?link={script}', f'/?n_strands=4&crossings=1&{script}=1',
                    f'/?grid_x={script}&grid_o=1']:
            response = self.client.get(url)
            html = response.get_data(as_text=True)
            self.assertNotIn(script, html, url)
            self.assertIn('&lt;script&gt;', html, url)
            self.assertEqual(response.mimetype, 'text/html')


class TestWebLimits(unittest.TestCase):

    def setUp(self):
        self.client = APP.test_client()

    def test_size_limits(self):
        for url in [f'/?n_strands={web.MAX_STRANDS + 2}&lazy_disks=true',
                    '/?n_strands=4&crossings=' + ','.join(['1'] * (web.MAX_CROSSINGS + 1)) + '&lazy_disks=true',
                    f'/?n_strands=4&crossings=1&n_copy={web.MAX_COPY + 1}',
                    # 4 copies of 30 crossings on 20 strands is 16 * 30 + 20 * 6 = 600 crossings
                    '/?n_strands=20&crossings=' + ','.join(['1'] * 30) + '&n_copy=4&lazy_disks=true']:
            response = self.client.get(url)
            self.assertEqual(response.status_code, 400, url)
            self.assertIn('at most', response.get_data(as_text=True), url)

    def test_large_but_allowed_drawing(self):
        response = self.client.get(f'/?n_strands={web.MAX_STRANDS}&crossings=1,2,3&lazy_disks=true')
        self.assertEqual(response.status_code, 200)

    def test_run_with_timeout(self):
        self.assertEqual(web.run_with_timeout(abs, -3, 30), 3)
        self.assertEqual(web.run_with_timeout(abs, -3, 0), 3)
        start = time.time()
        with self.assertRaises(web.ComputationTimeout):
            web.run_with_timeout(time.sleep, 30, 0.5)
        self.assertLess(time.time() - start, 20)

    def test_timeout_gives_503(self):
        with app_config(COMPUTE_TIMEOUT=0.001):
            response = self.client.get('/?link=m3_1&auto_dgas=lch')
        self.assertEqual(response.status_code, 503)
        self.assertIn('stopped after', response.get_data(as_text=True))

    def test_no_time_limit_computes_here(self):
        with app_config(COMPUTE_TIMEOUT=0):
            response = self.client.get('/?link=m3_1&auto_dgas=lch')
        self.assertEqual(response.status_code, 200)
        self.assertIn('LCH generators', response.get_data(as_text=True))


class TestWebForm(unittest.TestCase):

    def setUp(self):
        self.client = APP.test_client()

    def test_default_page(self):
        response = self.client.get('/')
        html = response.get_data(as_text=True)
        self.assertEqual(response.status_code, 200)
        self.assertIn('<title>Legendrian links', html)
        self.assertIn('<form method="get"', html)
        # The form is filled in for the result below it, the trefoil's LCH
        self.assertIn('<h1 class="wrap">m3_1</h1>', html)
        self.assertIn('LCH generators', html)
        self.assertNotIn('RSFT generators', html)
        self.assertRegex(html, r'<input type="search" name="link"[^>]* value="m3_1"')
        self.assertRegex(html, r'value="lch" checked')
        self.assertNotRegex(html, r'value="rsft" checked')

    def test_arguments_without_a_link(self):
        """Any argument, even one the page ignores, gives the default link, with the RSFT DGA if no DGA is named."""
        for query, dgas in (('auto_dgas=lch', ['lch']), ('rulings=true', ['rsft']), ('unknown=1', ['rsft'])):
            with self.subTest(query=query):
                html = self.client.get('/?' + query).get_data(as_text=True)
                self.assertIn('<h1 class="wrap">m10_132_nv</h1>', html)
                self.assertRegex(html, r'<input type="search" name="link"[^>]* value="m10_132_nv"')
                self.assertEqual(re.findall(r'value="(lch|rsft)" checked', html), dgas)

    def test_form_page_computes_nothing(self):
        with mock.patch.object(web, 'compute_results') as computed:
            html = self.client.get('/form?n_strands=4&crossings=1,1,1&auto_dgas=lch').get_data(as_text=True)
        computed.assert_not_called()
        self.assertIn('<details id="form" open>', html)
        self.assertIn('name="crossings" placeholder="1,1,1" value="1,1,1"', html)
        self.assertNotIn('LCH generators', html)

    def test_form_keeps_the_values_given(self):
        html = self.client.get('/?n_strands=4&crossings=1,1,1&auto_dgas=lch&reverse_front=true').get_data(as_text=True)
        self.assertIn('name="crossings" placeholder="1,1,1" value="1,1,1"', html)
        self.assertRegex(html, r'name="reverse_front" value="true" checked')
        # mirror, the old name, still ticks the same box
        html = self.client.get('/?n_strands=4&crossings=1,1,1&auto_dgas=lch&mirror=true').get_data(as_text=True)
        self.assertRegex(html, r'name="reverse_front" value="true" checked')
        self.assertRegex(html, r'value="lch" checked')
        self.assertNotRegex(html, r'value="rsft" checked')

    def test_options_in_use_are_shown(self):
        """Each option is in the form, and a group of options, or a way to give the link, that holds one is open."""
        html = self.client.get('/form').get_data(as_text=True)
        fields = set(re.findall(r'<(?:input|select)[^>]* name="(\w+)"', html))
        # mirror is the old name of reverse_front, and num_one_handle counts num_strands_per_handle
        self.assertEqual(fields - {'way'}, set(KNOWN_ARGS) - {'mirror', 'num_one_handle'})
        groups = re.compile(r'<details (open)?>\s*<summary>(Change|LCH|After)')
        for names, summary in zip(web.OPTION_GROUPS.values(), ('Change', 'LCH', 'After'), strict=True):
            for name in names:
                with self.subTest(name=name):
                    html = self.client.get(f'/form?link=m3_1&{name}=1').get_data(as_text=True)
                    self.assertEqual([title for is_open, title in groups.findall(html) if is_open], [summary])
        for way, names in web.WAYS.items():
            for name in names:
                with self.subTest(name=name):
                    html = self.client.get(f'/form?{name}=1').get_data(as_text=True)
                    self.assertEqual(re.findall(r'id="by-(\w+)" checked', html), [way])
                    self.assertEqual(re.findall(r'class="way by-(\w+) in-use"', html), [way])
        # Two ways are an error, and the form shows both
        html = self.client.get('/?link=m3_1&n_strands=4').get_data(as_text=True)
        self.assertEqual(re.findall(r'class="way by-(\w+) in-use"', html), ['name', 'plat'])

    def test_two_auto_dgas_boxes(self):
        """The form sends a ticked LCH box and a ticked RSFT box as two auto_dgas arguments."""
        html = self.client.get('/?n_strands=4&crossings=1,1,1&auto_dgas=lch&auto_dgas=rsft').get_data(as_text=True)
        self.assertIn('LCH generators', html)
        self.assertIn('RSFT generators', html)

    def test_link_menu(self):
        html = self.client.get('/?link=m3_1&auto_dgas=lch').get_data(as_text=True)
        self.assertIn('<p class="aside">Right handed trefoil.', html)
        self.assertIn('front crossings <span class="wrap">1,1,1</span>', html)
        # The link box keeps the name, and its list offers every link
        self.assertRegex(html, r'<input type="search" name="link"[^>]* value="m3_1"')
        self.assertIn('<option value="m3_1">', html)
        atlas_name = next(iter(web.atlas.ATLAS_LINKS))
        response = self.client.get(f'/?link={atlas_name}&lazy_disks=true')
        self.assertEqual(response.status_code, 200)
        self.assertEqual(self.client.get('/?link=no_such_link').status_code, 400)


def github_anchor(heading):
    """The anchor GitHub gives a heading: lower case, without punctuation, with - for each space."""
    return re.sub(r'[^\w\- ]', '', heading.strip().lower()).replace(' ', '-')


class TestWebGuide(unittest.TestCase):

    def setUp(self):
        self.client = APP.test_client()
        self.readme = README.read_text()

    def test_every_page_links_to_the_guide(self):
        for url in ('/', '/?link=m3_1', '/?link=no_such_link', '/form', '/editor', '/compare', '/similar?link=m3_1'):
            with self.subTest(url=url):
                self.assertRegex(self.client.get(url).get_data(as_text=True),
                                 r'legendrian_links#web-interface"[^>]*>How to use it</a>')

    def test_every_page_has_the_credit_once(self):
        for url in ('/', '/?link=no_such_link', '/form', '/editor', '/compare', '/similar?link=m3_1'):
            with self.subTest(url=url):
                html = self.client.get(url).get_data(as_text=True)
                footer = html[html.index('<footer'):html.index('</footer>')]
                for text in ('Kevin Tuttle', "Russell Avdek's code", 'MIT License', 'Source code'):
                    self.assertIn(text, footer)
                self.assertEqual(html.count('Russell Avdek'), 1)

    def test_guide_links_lead_to_headings(self):
        headings = {github_anchor(line.lstrip('#')) for line in self.readme.splitlines() if re.match(r'#+ ', line)}
        for template in STATIC.glob('*.html'):
            for anchor in re.findall(r'guide\("([^"]+)"', template.read_text()):
                with self.subTest(template=template.name, anchor=anchor):
                    self.assertIn(anchor, headings)

    def test_results_link_to_their_conventions(self):
        for query, handles in (('link=m3_1&auto_dgas=lch', False),
                               ('n_strands=4&crossings=1,1,1&num_strands_per_handle=2&lch_signs=true', True)):
            html = self.client.get('/?' + query).get_data(as_text=True)
            self.assertIn('#conventions"', html)
            self.assertEqual('#handle-generators-c0_i_j_l"' in html, handles)
        html = self.client.get('/?link=m3_1&auto_dgas=lch').get_data(as_text=True)
        self.assertIn('>How to read the polynomials</a>', html)

    def test_examples_work(self):
        html = self.client.get('/').get_data(as_text=True)
        for name, arguments in web.EXAMPLES.items():
            with self.subTest(name=name):
                self.assertIn(f'<a href="/?{arguments.replace("&", "&amp;")}">{name}</a>', html)
                self.assertEqual(self.client.get('/?' + arguments).status_code, 200)


class TestWebInvariants(unittest.TestCase):

    def setUp(self):
        self.client = APP.test_client()

    def test_no_augmentations_says_what_was_searched(self):
        def message(query):
            html = self.client.get('/?' + query).get_data(as_text=True)
            text = re.search(r'<p>(No augmentations.*?)</p>', html, re.DOTALL)[1]
            return ' '.join(re.sub(r'<.*?>', '', text).split())
        searched = 'The search covered every augmentation that is graded over Z (zero on generators of nonzero degree)'
        rest = 'Other coefficients and gradings were not searched.'
        knot, link = 'n_strands=4&crossings=1,0', 'n_strands=6&crossings=1,0'
        for query, expected in (
                # Over Z/2, 1 and -1 are the same, and 1 is the only unit
                (f'{knot}&auto_dgas=lch',
                 f'No augmentations of the LCH DGA to Z/2 were found. {searched} and sends each tj to 1. {rest}'),
                (f'{knot}&auto_dgas=lch&coeff_mod=3',
                 f'No augmentations of the LCH DGA to Z/3 were found. {searched} and sends each tj to &minus;1. '
                 f'{rest}'),
                (f'{link}&auto_dgas=lch',
                 f'No augmentations of the LCH DGA to Z/2 were found. {searched} and sends each tj to 1. {rest}'),
                (f'{link}&auto_dgas=lch&coeff_mod=5',
                 f'No augmentations of the LCH DGA to Z/5 were found. {searched} and sends each tj to &minus;1. {rest} '
                 'Nor were other values of tj.'),
                ('link=m10_132_nv&auto_dgas=rsft',
                 f'No augmentations of the RSFT DGA to Z/2 were found. {searched}. {rest}'),
                # The words of a link with rotation numbers are graded mod 2 gcd(rot), unless the T_j carry the grading
                (f'{knot}&auto_dgas=rsft',
                 f"No augmentations of the RSFT DGA to Z/2 were found. {searched.replace('over Z ', 'over Z/2 ')}. "
                 f'{rest}'),
                (f'{knot}&auto_dgas=rsft&rsft_h1_coefficients=true',
                 f'No augmentations of the RSFT DGA to Z/2 were found. {searched} and sends each Tj to 1. {rest}')):
            self.assertEqual(message(query), expected, query)

    def test_lch_mod_p(self):
        """The trefoil has 5 augmentations to Z/2 and 10 to Z/3 (tests/test_dga.py)."""
        html = self.client.get('/?link=m3_1&auto_dgas=lch').get_data(as_text=True)
        self.assertIn('LCH has 5 augmentations', html)
        html = self.client.get('/?link=m3_1&auto_dgas=lch&coeff_mod=3').get_data(as_text=True)
        self.assertIn('LCH has 10 augmentations', html)
        self.assertIn('aria-label="differential">&part;</span> (over Z/3Z)', html)
        self.assertEqual(self.client.get('/?link=m3_1&auto_dgas=lch&coeff_mod=4').status_code, 400)
        self.assertEqual(self.client.get(f'/?link=m3_1&auto_dgas=lch&coeff_mod={web.MAX_COEFF_MOD + 4}').status_code,
                         400)

    def test_coeff_mod_without_lch_gets_a_note(self):
        html = self.client.get('/?link=m3_1&auto_dgas=rsft&coeff_mod=3').get_data(as_text=True)
        self.assertIn('class="note"', html)

    def test_rsft_with_handles_gets_a_note(self):
        """RSFT is not defined with 1-handles: the page says so in a note and still shows LCH."""
        response = self.client.get('/?n_strands=4&crossings=1,1,1&num_strands_per_handle=2&auto_dgas=lch'
                                   '&auto_dgas=rsft')
        html = response.get_data(as_text=True)
        self.assertEqual(response.status_code, 200)
        self.assertRegex(html, r'<p class="note">RSFT is not defined for links in #\^k\(S\^1 x S\^2\)')
        self.assertIn('LCH generators', html)
        self.assertNotIn('RSFT generators', html)

    def test_rulings(self):
        html = self.client.get('/?link=m3_1&rulings=true&ruling_rho=0,1').get_data(as_text=True)
        section = html[html.index('id="rulings"'):]
        self.assertIn('2 + z<sup>2</sup>', section)
        self.assertEqual(self.client.get('/?link=m3_1&rulings=true&ruling_rho=x').status_code, 400)
        self.assertEqual(self.client.get('/?link=m3_1&rulings=true&ruling_rho=-1').status_code, 400)

    def test_rulings_with_handles(self):
        """T*T^2 (Etgu-Lekili 1703.04515 Fig 9) has one ruling in each grading."""
        crossings = '3,4,2,3,1,2,0,1,1,3,2,4,3,5,4,6,5,1,3,4,1,0,2,1,3,2,4,3,0,2,1'
        html = self.client.get(f'/?n_strands=8&crossings={crossings}&num_strands_per_handle=2,2&rulings=true'
                               f'&ruling_rho=0,1').get_data(as_text=True)
        section = html[html.index('id="rulings"'):]
        self.assertEqual(section.count('z<sup>2</sup>'), 2)

    def test_symplectic_homology(self):
        html = self.client.get('/?link=m3_1&sh=true&sh_max_weight=4&sh_degrees=0-2').get_data(as_text=True)
        section = html[html.index('id="sh"'):]
        self.assertIn('Symplectic homology', section)
        self.assertIn('<th>SH degree 2 &minus; j</th>', section)
        self.assertNotIn('predicted', section)
        self.assertEqual(self.client.get('/?link=m3_1&sh=true&sh_max_weight=99').status_code, 400)
        self.assertEqual(self.client.get('/?link=m3_1&sh=true&sh_handle_model=other').status_code, 400)
        # The loop and conjugacy classes need the laurent model
        self.assertEqual(self.client.get('/?link=m3_1&sh=true&sh_loop_class=1').status_code, 400)

    def test_symplectic_homology_by_conjugacy_class(self):
        """T*T^2 as a plat with two 1-handles (Etgu-Lekili 1703.04515 Fig 9), in the class of the handle u0."""
        crossings = '3,4,2,3,1,2,0,1,1,3,2,4,3,5,4,6,5,1,3,4,1,0,2,1,3,2,4,3,0,2,1'
        query = (f'n_strands=8&crossings={crossings}&num_strands_per_handle=2,2&sh=true&sh_degrees=0-2'
                 f'&sh_handle_model=laurent&sh_max_weight=4&sh_conjugacy_class=u0')
        html = self.client.get(f'/?{query}').get_data(as_text=True)
        section = html[html.index('id="sh"'):]
        self.assertIn('conjugacy class of', section)
        self.assertNotIn('Not computed', section)
        # SH^2 in the class of u0 has rank 1, stable by weight 4. The torus predicts 1, 2, 1
        self.assertRegex(section, r'<td>0</td>\s*<td>2</td>\s*<td>1</td>\s*<td>yes</td>\s*<td>1</td>')
        self.assertEqual(section.count('<th>predicted</th>'), 1)
        rows = json.loads(self.client.get(f'/export.json?{query}').data)['sh']['rows']
        self.assertEqual([row['predicted'] for row in rows], [1, 2, 1])
        table = self.client.get(f'/export.csv?{query}').get_data(as_text=True)
        self.assertEqual(re.findall(r'SH,rank SH\^.*predicted: (\d)', table), ['1', '2', '1'])

    def test_unstable_values_say_so(self):
        """Every number that is not stable is marked beside it, in the summary, the tables and /compare."""
        url = '/?link=m3_1&surgery_ch=true&sh=true'
        html = ' '.join(self.client.get(url).get_data(as_text=True).split())
        mark = ' <span class="unstable">not stable</span>'
        rest = 'Unmarked values are stable, which is evidence, not proof.'
        summary = html[html.index('class="summary"'):html.index('</section>')]
        # The trefoil at weight 8: h_0 and h_1, and SH in degrees 2, 1 and 0, change from the window below
        for values in ({'k = 0': f'697{mark}', 'k = 1': f'19{mark}', 'k = 2': '0', 'k = 3': '1', 'k = 4': '0'},
                       {'SH<sup>2</sup>': f'698{mark}', 'SH<sup>1</sup>': f'716{mark}', 'SH<sup>0</sup>': f'19{mark}',
                        'SH<sup>-1</sup>': '0', 'SH<sup>-2</sup>': '0'}):
            row = ' '.join(f'<span class="by-degree">{degree}: {value}</span>'
                           for degree, value in values.items())
            self.assertIn(f'{row} <p class="aside">{rest}</p>', summary)
        self.assertIn(f'<td>0</td><td>697{mark}</td><td>no</td><td>0</td><td>697{mark}</td>', html)
        self.assertIn(f'<td>0</td> <td>2</td> <td>698{mark}</td> <td>no</td>', html)
        self.assertEqual(html.count('That is evidence, not proof'), 2)
        compared = self.client.get('/compare?a=m3_1%26surgery_ch%3Dtrue%26sh%3Dtrue&b=m3_1').get_data(as_text=True)
        self.assertIn('<td>697 (not stable)</td>', compared)
        self.assertIn('<td>698 (not stable)</td>', compared)

    def test_bounds_that_use_an_unstable_rank(self):
        """The lower bound on dim CH_3 uses h_2, so it is not stable when h_2 is not, even if h_3 is."""
        def result(stable):
            return SurgeryResult(
                degrees=(3,), max_weight=8, window=2, h={2: 1, 3: 0}, h_stable={2: stable, 3: True}, h_ranks={},
                certified={}, c={2: 0, 3: 1, 4: 0}, ch_bounds={3: (0, 1)}, word_counts={}, weights={},
                conventions={}, necklace=None)
        for stable, expected in ((True, 'yes'), (False, 'no')):
            with mock.patch.object(compute, 'compute_surgery_ch', return_value=result(stable)):
                self.assertEqual([row['ch_stable'] for row in compute.get_surgery_context(None, 8, [3])['rows']],
                                 [expected])

    def test_proven_zeros_are_not_called_evidence(self):
        """This stabilized unknot has SH = 0 with a proof, so its ranks are proven, not just stable."""
        html = self.client.get('/?n_strands=6&crossings=1,0,3,2&sh=true').get_data(as_text=True)
        self.assertEqual(html.count('<td>proven</td>'), 5)
        self.assertIn('All proven.', html[html.index('class="summary"'):html.index('</section>')])
        self.assertNotIn('evidence', html)

    def test_simplify_with_the_laurent_model(self):
        """The laurent model cancels chords in any case, so the page does not say that simplify did it."""
        url = '/?n_strands=4&crossings=1,1&num_strands_per_handle=2&sh=true&simplify=true'
        for model in ('laurent', 'truncation'):
            with self.subTest(model=model):
                html = self.client.get(f'{url}&sh_handle_model={model}').get_data(as_text=True)
                self.assertEqual('makes no difference to symplectic homology' in html, model == 'laurent')
                self.assertEqual('after cancelling pairs' in html, model != 'laurent')

    def test_simplify(self):
        url = '/?link=m3_1&surgery_ch=true&surgery_max_weight=4'
        plain = self.client.get(url).get_data(as_text=True)
        simplified = self.client.get(url + '&simplify=true').get_data(as_text=True)
        self.assertIn('after cancelling', simplified)
        self.assertNotIn('after cancelling', plain)

        def rows(html):
            section = html[html.index('Contact homology after'):]
            return section[section.index('<table>'):section.index('</table>')]
        # Cancelling pairs of generators does not change the homology
        self.assertEqual(rows(plain), rows(simplified))


if __name__ == '__main__':
    unittest.main()
