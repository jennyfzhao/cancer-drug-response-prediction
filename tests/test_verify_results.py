"""Unit tests for the data-free provenance check."""
import hashlib
import sys
import tempfile
import unittest
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
from verify_results import verify_hashes


class ProvenanceTests(unittest.TestCase):
    def test_valid_and_modified_file(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            p = root / "summary.json"
            p.write_bytes(b'{"n": 88}')
            expected = {"summary.json": hashlib.sha256(p.read_bytes()).hexdigest()}
            verify_hashes(root, expected)
            p.write_bytes(b'{"n": 89}')
            with self.assertRaisesRegex(ValueError, "checksum mismatch"):
                verify_hashes(root, expected)

    def test_missing_file(self):
        with tempfile.TemporaryDirectory() as tmp:
            with self.assertRaisesRegex(ValueError, "Missing provenance file"):
                verify_hashes(Path(tmp), {"missing.json": "unused"})
