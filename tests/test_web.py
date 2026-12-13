"""The web app's link page: argument checking and the augmentation section."""
import unittest

from legendrian_links.web.app import APP


class TestWebLinkPage(unittest.TestCase):

    def setUp(self):
        self.client = APP.test_client()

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

    def test_lch_signs(self):
        response = self.client.get('/?n_strands=4&crossings=1,1,1&lch_signs=true')
        self.assertEqual(response.status_code, 200)
        self.assertIn('LCH generators', response.get_data(as_text=True))
