"""Offline tests of the CEL reader and critical normalization assumptions."""
import gzip
from pathlib import Path
import struct
import tempfile
import unittest

import numpy as np

from calvin import read_cel
from normalize import check_design
from rma import normalize_ranks, sorted_profile, summarize


def layer():
    """Minimal single-group Calvin intensity dataset with a two-row grid."""
    integer = lambda x: struct.pack(">I", x)
    wide = lambda text: integer(len(text)) + text.encode("utf-16be")
    fields = {"array-type": "test".encode("utf-16be"),
              "cel-cols": integer(3), "cel-rows": integer(2),
              "scan-date": "2018-09-28T12:00".encode("utf-16be")}
    header = b"".join(wide("affymetrix-" + key) + integer(len(v)) + v
                      for key, v in fields.items())
    group = 10 + len(header)
    schema = wide("Intensity") + integer(0) + integer(1) + wide("Intensity")
    schema += bytes([6]) + integer(4) + integer(6)
    return (b";\x01" + integer(1) + integer(group) + header
            + integer(0) + integer(group+12) + integer(1)
            + integer(group+20+len(schema)) + integer(0) + schema
            + struct.pack(">6f", 5, 1, 3, 8, 9, 7))


class TestNormalization(unittest.TestCase):
    def test_sample_axis_and_platform(self):
        with tempfile.TemporaryDirectory() as folder:
            path = Path(folder) / "test.CEL.gz"
            path.write_bytes(gzip.compress(layer()))
            day, observed = read_cel(path, "test", 3, 2)
            self.assertEqual(day, "2018-09-28")
            np.testing.assert_array_equal(observed, [5, 1, 3, 8, 9, 7])
            for chip, w, h in [("other", 3, 2), ("test", 2, 3)]:
                with self.assertRaises(ValueError):
                    read_cel(path, chip, w, h)
            path.write_bytes(gzip.compress(layer()[:-4]))
            with self.assertRaises(ValueError):
                read_cel(path, "test", 3, 2)

    def test_midrank_interpolation(self):
        # A tie across positions 1..4 must use the two middle ranks.
        target = np.array([1, 3, 5, 9, 20, 40], dtype=float)
        np.testing.assert_equal(normalize_ranks(target, np.array([0, 5, 10])), [1, 7, 40])

    def test_same_profile_after_permutation(self):
        x = np.random.default_rng(239).lognormal(5, .6, 3000).round()
        select = x[[10, 21, 10, 30]]
        a, ranks = sorted_profile(x.copy(), select)
        b, other = sorted_profile(x[::-1].copy(), select)
        np.testing.assert_array_equal(a, b)
        np.testing.assert_array_equal(ranks, other)
        self.assertEqual(ranks[0], ranks[2])
        self.assertTrue((np.diff(a) >= 0).all())
        with self.assertRaises(ValueError):
            sorted_profile(x, np.array([-1.]))

    def test_polish_separates_additive_probe_effects(self):
        samples = np.array([7., 11., 4., 8.])
        values = 2 ** (samples + np.array([[-2.], [0.], [3.]]))
        np.testing.assert_allclose(summarize(values), samples)

    def test_scan_day_alias(self):
        rows = [dict(donor=d, arm="A", role=r, platform="GPL23126")
                for d in ["person1", "person2"] for r in ["X", "Y", "Z"]]
        check_design(rows, ["day1"] * 6, False)
        with self.assertRaisesRegex(ValueError, "identifiable"):
            check_design(rows, ["day1", "day2", "day3"] * 2, False)
