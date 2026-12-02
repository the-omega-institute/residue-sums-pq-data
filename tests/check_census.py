"""Run the census CLI for pq <= 15 and check both eligible orbit rows."""

import csv
import gzip
from pathlib import Path
import sys
import tempfile
import unittest
from unittest.mock import patch

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
import residue_sum_census


class Census(unittest.TestCase):
    def test_two_eligible_groups_modulo_15(self):
        with tempfile.TemporaryDirectory() as directory:
            archive = Path(directory) / "subgroups.csv.gz"
            with patch.object(sys, "argv", ["residue_sum_census.py", "--limit", "15", "--output", directory]):
                residue_sum_census.main()
            with gzip.open(archive, "rt", newline="") as stream:
                rows = list(csv.DictReader(stream))
            with Path(__file__).with_name("mod15.csv").open() as fixture:
                expected = [tuple(row.values()) for row in csv.DictReader(fixture)]
            self.assertEqual([row["m"] for row in rows], ["15", "15"])
            observed = [
                (row["generator"], row["k"], row["sum"], row["twice_sum_minus_mk"])
                for row in rows
            ]
            self.assertEqual(observed, expected)


if __name__ == "__main__":
    unittest.main(verbosity=2)
