"""Regression tests for release comparisons and provenance."""

from pathlib import Path
from tempfile import TemporaryDirectory
import unittest
from unittest.mock import patch

import receipt


class ReceiptTests(unittest.TestCase):
    def test_field_structure(self):
        ref = {"n": 1, "ok": True, "x": [2.0, 3.0]}
        self.assertEqual(receipt.compare(ref, ref), 4)
        for bad in ({"n": True}, {"n": 1.0}, {"ok": 1}, {"x": [2, 3, 3]},
                    {"x": [3, 2]}, {"y": 0}, {"x": [float("nan"), 3]}):
            with self.subTest(bad=bad), self.assertRaises(ValueError):
                receipt.compare({**ref, **bad}, ref)
        with self.assertRaises(ValueError):
            receipt.compare({}, ref)
        with self.assertRaises(ValueError):
            receipt.compare(float("inf"), float("inf"))

    def test_duplicate_keys(self):
        with TemporaryDirectory() as directory:
            path = Path(directory) / "data.json"
            path.write_text('{"n":2,"n":1}')
            with self.assertRaises(ValueError):
                receipt.load(path)

    def test_source_identity(self):
        with patch("receipt.subprocess.check_output", side_effect=OSError):
            self.assertIn("unknown", receipt.revision())
        head = b"1" * 40
        responses = [str(receipt.ROOT).encode(), head, b" M reproduce.py"]
        with patch("receipt.subprocess.check_output", side_effect=responses):
            self.assertEqual(receipt.revision(), head.decode() + " (local modifications)")
