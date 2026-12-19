"""Tests for disks.py: corners, segments and disks, including the helpers used by the web app and debug logs."""
import unittest

import legendrian_links as ll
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


if __name__ == '__main__':
    unittest.main()
