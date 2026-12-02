"""Check the archive's published checksums and payload manifest offline."""

import hashlib
import json
from pathlib import Path
import unittest

ROOT = Path(__file__).resolve().parents[1]


class ArchiveIntegrity(unittest.TestCase):
    def test_recorded_checksums(self):
        for line in (ROOT / "SHA256SUMS").read_text().splitlines():
            expected, name = line.split(maxsplit=1)
            with self.subTest(path=name):
                self.assertEqual(hashlib.sha256((ROOT / name).read_bytes()).hexdigest(), expected)

    def test_payload_manifest(self):
        manifest = json.loads((ROOT / "manifest.json").read_bytes())
        for name, metadata in manifest["files"].items():
            with self.subTest(path=name):
                data = (ROOT / name).read_bytes()
                self.assertEqual(len(data), metadata["bytes"])
                self.assertEqual(hashlib.sha256(data).hexdigest(), metadata["sha256"])


if __name__ == "__main__":
    unittest.main(verbosity=2)
