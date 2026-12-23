"""The web app's link page: argument checking and the augmentation section."""
import unittest

from legendrian_links.web.app import APP


class TestWebLinkPage(unittest.TestCase):

    def setUp(self):
        self.client = APP.test_client()

    def test_orientation_arrow_is_drawn(self):
        """The base point's segment carries an arrowhead polygon in the strand's colour, not an emoji-prone text
        arrow, and the column numbers are centred."""
        html = self.client.get('/?n_strands=4&crossings=1,1,1').get_data(as_text=True)
        self.assertIn('class="orientation-arrow"', html)
        self.assertNotIn('\u23e9', html)
        self.assertNotIn('\u23ea', html)
        self.assertIn('text-anchor="middle"', html)

    def test_d_squared_failures_are_reported(self):
        """When set_all_bilin finds pairs with d^2 != 0, the DGA section says how many."""
        import legendrian_links as ll
        from legendrian_links.web import compute
        pd = ll.PlatDiagram(n_strands=4, front_crossings=[1, 1, 1], lazy_disks=False, lazy_lch=False, lazy_rsft=True)
        self.assertEqual(compute.get_dga_context(pd.lch_dga, name='LCH')['d_squared_failures'], 0)
        pd.lch_dga.bilin_d_squared_failures = [(0, 1), (1, 0)]
        ctx = compute.get_dga_context(pd.lch_dga, name='LCH')
        section = compute.JINJA_ENV.from_string('{% import "dga_macro.html" as m %}{{ m.augmentations(ctx) }}')
        html = section.render(ctx=ctx)
        self.assertIn('For 2 of the 25 pairs of augmentations', ' '.join(html.split()))

    def test_bad_arguments_are_rejected(self):
        for url in ['/?n_strands=3&crossings=x', '/?n_strands=5&crossings=1',
                    '/?n_strands=4&num_one_handle=1', '/?n_strands=4&n_copy=two']:
            self.assertEqual(self.client.get(url).status_code, 400, url)

    def test_commutative_rsft_says_bilinearized_not_computed(self):
        html = self.client.get('/?n_strands=4&crossings=1,1,1&auto_dgas=lch,rsft').get_data(as_text=True)
        self.assertIn('Bilinearized: not computed', html)
        # The LCH DGA is not commutative, so its bilinearized list is shown
        self.assertIn('<li>Bilinearized: ', html)

    def test_lin_only_says_bilinearized_not_computed(self):
        html = self.client.get('/?n_strands=4&crossings=1,1,1&auto_dgas=lch&lin_only=true').get_data(as_text=True)
        self.assertIn('Bilinearized: not computed, because lin_only is set', html)

    def test_rsft_algebra(self):
        """rsft_algebra=tensor computes bilinearized homology for the RSFT DGA, which the commutative default does
        not; a bad value is refused."""
        html = self.client.get('/?n_strands=4&crossings=1,1,1&auto_dgas=rsft&rsft_algebra=tensor').get_data(
            as_text=True)
        self.assertNotIn('Bilinearized: not computed', html)
        self.assertIn('<li>Bilinearized: ', html)
        html = self.client.get('/?n_strands=4&crossings=1,1,1&auto_dgas=rsft&rsft_algebra=cyclic').get_data(
            as_text=True)
        self.assertIn('Bilinearized: not computed', html)
        response = self.client.get('/?n_strands=4&crossings=1,1,1&auto_dgas=rsft&rsft_algebra=free')
        self.assertEqual(response.status_code, 400)

    def test_rsft_h1_coefficients(self):
        """With F[H1] coefficients the RSFT differentials carry the T_j of each component."""
        url = '/?n_strands=6&crossings=3,1,2,2,1,3,3&auto_dgas=rsft'
        self.assertNotIn('T<sub>0</sub>', self.client.get(url).get_data(as_text=True))
        html = self.client.get(url + '&rsft_h1_coefficients=true').get_data(as_text=True)
        self.assertIn('T<sub>0</sub>', html)

    def test_rsft_partition(self):
        """One block for the whole polyfillable link gives words of one chord only; a partition that leaves out a
        component is refused."""
        url = '/?n_strands=6&crossings=3,1,2,2,1,3,3&auto_dgas=rsft&rsft_algebra=tensor'
        self.assertIn('{2,4}', self.client.get(url).get_data(as_text=True))
        html = self.client.get(url + '&rsft_partition=0,1').get_data(as_text=True)
        self.assertNotIn('{2,4}', html)
        for bad in ('0', '0|x', '0,1|1'):
            self.assertEqual(self.client.get(url + '&rsft_partition=' + bad).status_code, 400, bad)

    def test_lch_signs(self):
        response = self.client.get('/?n_strands=4&crossings=1,1,1&lch_signs=true')
        self.assertEqual(response.status_code, 200)
        self.assertIn('LCH generators', response.get_data(as_text=True))
