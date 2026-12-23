"""Tests for disks.py: corners, segments and disks, including the helpers used by the web app and debug logs."""
import random
import unittest
from collections import Counter
from types import SimpleNamespace

import legendrian_links as ll
from legendrian_links import aug_sweep, disks, utils
from legendrian_links.algebra import aug_category
from legendrian_links.data import LINKS
from legendrian_links.disks import Disk, DiskCorner


class TestDisks(unittest.TestCase):

    @classmethod
    def setUpClass(cls):
        # Trefoil plat, without and with one 2-strand 1-handle.
        cls.trefoil = ll.PlatDiagram(n_strands=4, front_crossings=[1, 1, 1], lazy_lch=True)
        cls.handle = ll.PlatDiagram(
            n_strands=4, front_crossings=[1, 1, 1], num_one_handle=1, num_strands_per_handle=[2], lazy_lch=True)

    def test_shared_paths_match_the_plain_recursion(self):
        """compute_paths builds the paths from each vertex once, column by column; it finds the same paths, in the same
        order, as the plain recursion, on a 2-copy of the trefoil, which has many disks through the same segments."""
        pd = ll.PlatDiagram(n_strands=4, front_crossings=[1, 1, 1], n_copy=2, lazy_lch=True)
        graph = pd.disk_graph
        plain = [p for i in range(len(graph.vertices)) if graph.vertex_is_initial(i)
                 for p in graph.compute_paths_from_vertex(i)]
        self.assertGreater(len(plain), 50)
        self.assertEqual(graph.compute_paths(), plain)

    def check_paths(self, pd):
        """compute_paths gives the paths of compute_paths_from_vertex from each initial vertex in turn."""
        graph = pd.disk_graph
        plain = [p for i in range(len(graph.vertices)) if graph.vertex_is_initial(i)
                 for p in graph.compute_paths_from_vertex(i)]
        self.assertEqual(graph.compute_paths(), plain, (pd.n_strands, pd.front_crossings, pd.num_strands_per_handle))
        self.assertEqual(len(pd.disks), len(plain))

    def test_paths_of_random_plats(self):
        rng, seen = random.Random(43), Counter()
        for i in range(400):
            n = rng.randrange(2, 11)
            # With an odd number of strands, or for every other plat, some strands go through 1-handles
            handles = []
            if n % 2 or i % 2:
                n_through = rng.randrange(2 - n % 2, n + 1, 2)
                while sum(handles) < n_through:
                    handles.append(rng.randrange(1, min(4, n_through - sum(handles)) + 1))
            pd = ll.PlatDiagram(n, [rng.randrange(n - 1) for _ in range(rng.randrange(13))],
                                num_strands_per_handle=handles)
            self.check_paths(pd)
            seen['with 1-handles' if handles else 'without 1-handles'] += 1
            seen[n] += 1
            seen['a stuck vertex'] += len(pd.disk_graph._onward_vertices()) < len(pd.disk_graph.vertices)
        self.assertEqual({k for k in seen if isinstance(k, int)}, set(range(2, 11)))
        self.assertGreater(min(seen['with 1-handles'], seen['without 1-handles'], seen['a stuck vertex']), 80, seen)

    def test_paths_of_named_links_and_a_two_copy(self):
        for link in LINKS.values():
            self.check_paths(ll.PlatDiagram(link['n_strands'], link['front_crossings'],
                                            num_strands_per_handle=link.get('num_strands_per_handle')))
        self.check_paths(ll.PlatDiagram(4, [1, 2, 2, 0, 0, 1, 1], n_copy=2))

    def test_paths_of_a_graph_without_disks(self):
        self.assertEqual(disks.DiskSegmentGraph(n_segments=3).compute_paths(), [])

    def test_bad_corner_type(self):
        chord = self.trefoil.disks[0].disk_corners[0].chord
        with self.assertRaisesRegex(ValueError, "not in"):
            DiskCorner(chord, 'x')

    def test_corner_to_dict(self):
        disk = self.trefoil.disks[0]
        for dc in disk.disk_corners:
            out = dc.to_dict()
            self.assertEqual(out['x'], dc.chord.top_line_segment.x_left)
            self.assertEqual(out['corner'], dc.corner)
            self.assertEqual(out['pos_neg'], DiskCorner.CORNER_TYPES[dc.corner])
            self.assertIn(out['lch_orientation'], (1, -1))
            self.assertEqual(repr(dc), str(out))

    def test_segment_to_dict_and_str(self):
        for disk in self.trefoil.disks + self.handle.disks:
            for ds in disk.disk_segments:
                out = ds.to_dict()
                self.assertEqual(out['x'], ds.x)
                self.assertEqual(out['left_endpoints'], ds.left_y_values)
                self.assertEqual(out['right_endpoints'], ds.right_y_values)
                self.assertEqual(out['ends_on_one_handle'], ds.ends_on_one_handle)
                # A segment with a corner carries the corner's fields too.
                self.assertEqual('corner' in out, ds.disk_corner is not None)
                text = ds.short_str()
                self.assertEqual(repr(ds), text)
                self.assertIn(f"x={ds.x}", text)
                self.assertIn(f"c={ds.corner or '.'}", text)
                if ds.ends_on_one_handle:
                    i, j = ds.one_handle_indices
                    self.assertIn(f"C0=({i}, {j}; {ds.one_handle_index})", text)
                else:
                    self.assertIn("C0=None", text)

    def test_lch_orientation(self):
        n_lch = 0
        for disk in self.trefoil.disks + self.handle.disks:
            if disk.is_lch():
                n_lch += 1
                sign = 1
                for dc in disk.disk_corners:
                    sign *= dc.lch_orientation
                self.assertEqual(disk.lch_orientation, sign)
            else:
                self.assertIsNone(disk.lch_orientation)
                with self.assertRaises(RuntimeError):
                    disk.set_lch_orientation()
        self.assertGreater(n_lch, 0)
        self.assertTrue(any(not d.is_lch() for d in self.handle.disks))

    def test_disk_repr_and_path(self):
        disk = self.trefoil.disks[0]
        self.assertEqual(repr(disk), str([str(dc) for dc in disk.disk_corners]))
        xs = disk.path_xs()
        self.assertEqual(xs, [ds.x for ds in disk.disk_segments])
        # A disk moves one column at a time.
        self.assertEqual(xs, list(range(xs[0], xs[0] + len(xs))))

    def test_one_handle_terms(self):
        self.assertTrue(all(d.get_one_handle_terms() == [] for d in self.trefoil.disks))
        handle_disks = [d for d in self.handle.disks if d.get_one_handle_terms()]
        self.assertEqual(len(handle_disks), 4)
        for disk in handle_disks:
            terms = disk.get_one_handle_terms()
            ends = [ds for ds in disk.disk_segments if ds.ends_on_one_handle]
            self.assertEqual(len(terms), len(ends))
            for (i, j, l), ds in zip(terms, ends, strict=True):
                self.assertLess(i, j)
                self.assertEqual({i, j}, set(ds.one_handle_indices))
                self.assertEqual(l, ds.one_handle_index)
            # The handle end shows up once in the counterclockwise boundary.
            boundary = disk.get_ccw_boundary()
            self.assertEqual([item for kind, item in boundary if kind == 'handle'], ends)
            self.assertEqual(len(boundary), len(disk.disk_corners) + len(ends))

    def test_debug_summary(self):
        for disk in self.handle.disks:
            text = disk.debug_summary()
            self.assertIn(f"path_x={disk.path_xs()}", text)
            for ds in disk.disk_segments:
                self.assertIn(ds.short_str(), text)
            for i, j, l in disk.get_one_handle_terms():
                self.assertIn(f"({i}, {j}; {l})", text)

    def test_disk_from_segments(self):
        # Rebuilding a disk from its segments gives the same corners and sign.
        for disk in self.trefoil.disks:
            copy = Disk(list(disk.disk_segments))
            self.assertEqual([dc.corner for dc in copy.disk_corners], [dc.corner for dc in disk.disk_corners])
            self.assertEqual(copy.lch_orientation, disk.lch_orientation)

    def test_corner_signs(self):
        """CORNER_SIGNS holds the signs that DiskCorner gives to the 'u' and 'd' corners; 'l' has the sign of 'u' and
        'r' that of 'd'."""
        for (top, bottom), (s_u, s_d) in disks.CORNER_SIGNS.items():
            chord = SimpleNamespace(top_line_segment=SimpleNamespace(orientation=top),
                                    bottom_line_segment=SimpleNamespace(orientation=bottom))
            for corner, sign in (('u', s_u), ('d', s_d), ('l', s_u), ('r', s_d)):
                dc = DiskCorner(chord, corner)
                dc.set_lch_orientation()
                self.assertEqual(dc.lch_orientation, sign, (top, bottom, corner))
        self.assertEqual(len(disks.CORNER_SIGNS), 4)

    def test_names_shared_with_aug_sweep(self):
        self.assertIs(aug_sweep.CORNER_SIGNS, disks.CORNER_SIGNS)
        self.assertIs(aug_sweep.SweepLimitError, utils.SweepLimitError)

    def test_left_cusp_base_points(self):
        """The base points at a left cusp are those that every LCH disk starting there passes, in the same order."""
        rng, seen = random.Random(1), set()
        for _ in range(40):
            n = rng.randrange(2, 9, 2)
            pd = ll.PlatDiagram(n, [rng.randrange(n - 1) for _ in range(rng.randrange(8))],
                                orientation_flips=[rng.random() < 0.5 for _ in range(n // 2)])
            for disk in pd.disks:
                first = disk.disk_segments[0]
                if disk.is_lch() and first.x == 0:
                    points = pd.left_cusp_base_points(first.top_left_ls.y_right // 2)
                    letters = [(aug_category.t_letter if exponent == 1 else aug_category.t_inverse_letter)(component)
                               for component, exponent in points]
                    self.assertEqual(letters, pd._base_point_letters(disk))
                    seen.add((len(points), *(exponent for _, exponent in points)))
        self.assertEqual({(0,), (1, 1), (1, -1)}, seen)


if __name__ == '__main__':
    unittest.main()
