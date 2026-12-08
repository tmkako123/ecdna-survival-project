"""Small deterministic tests for BED boundaries and donor-union annotation."""
import unittest
from build_enhancer_features import merge_intervals, overlaps


class EnhancerIntervalTests(unittest.TestCase):
    def setUp(self):
        rows = [(0, 10, "A"), (10, 20, "B"), (12, 15, "C")]
        self.index = {"1": (rows, [x[0] for x in rows], 10)}

    def test_union_merges_overlapping_and_touching_not_disjoint(self):
        actual = merge_intervals([("1", 0, 10), ("1", 8, 12), ("1", 12, 15),
                                  ("1", 20, 25), ("2", 0, 10), ("1", 0, 10)])
        self.assertEqual(actual, [("1", 0, 15), ("1", 20, 25), ("2", 0, 10)])

    def test_half_open_touching_boundary_is_not_overlap(self):
        hits, covered = overlaps([("1", 10, 11)], self.index)
        self.assertEqual(hits, {"B"})
        self.assertEqual(covered, 1)

    def test_overlapping_reference_records_count_separately_bases_once(self):
        hits, covered = overlaps([("1", 11, 16)], self.index)
        self.assertEqual(hits, {"B", "C"})
        self.assertEqual(covered, 5)

    def test_same_enhancer_crossing_two_segments_is_counted_once(self):
        hits, covered = overlaps([("1", 0, 2), ("1", 8, 10)], self.index)
        self.assertEqual(hits, {"A"})
        self.assertEqual(covered, 4)

    def test_empty_overlap_is_real_zero(self):
        self.assertEqual(overlaps([("1", 20, 21)], self.index), (set(), 0))


if __name__ == "__main__":
    unittest.main()
