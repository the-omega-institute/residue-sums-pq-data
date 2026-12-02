"""Check the extended verifier's mod-15 orbits and its archived census check."""

import csv
import json
from pathlib import Path
import sys
import unittest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
import verify_v8


class ExtendedVerification(unittest.TestCase):
    def test_mod_15_orbits(self):
        with Path(__file__).with_name("mod15.csv").open() as fixture:
            for case in csv.DictReader(fixture):
                generator, order, total, deviation = map(int, case.values())
                with self.subTest(generator=generator):
                    residues = verify_v8.orbit(generator, 15)
                    self.assertEqual(len(residues), order)
                    self.assertEqual(sum(residues), total)
                    self.assertEqual(2 * sum(residues) - 15 * len(residues), deviation)

    def test_archived_census(self):
        expected = json.loads((ROOT / "verification-results.json").read_bytes())["examples_and_census"]
        del expected["elapsed_seconds"]
        self.assertEqual(verify_v8.check_examples_and_census(), expected)


if __name__ == "__main__":
    unittest.main(verbosity=2)
