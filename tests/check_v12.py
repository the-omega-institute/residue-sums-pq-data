"""Exercise the v12 verifier's residue enumeration and both prime orientations."""

import csv
from pathlib import Path
import sys
import unittest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
import verify_v12


class V12Verification(unittest.TestCase):
    def test_mod_15_orbits(self):
        with Path(__file__).with_name("mod15.csv").open() as fixture:
            for case in csv.DictReader(fixture):
                generator, order, total, deviation = map(int, case.values())
                with self.subTest(generator=generator):
                    residues = verify_v12.orbit(generator, 15)
                    self.assertEqual(len(residues), order)
                    self.assertEqual(sum(residues), total)
                    self.assertEqual(2 * sum(residues) - 15 * len(residues), deviation)

    def test_lift_at_primes_three_and_five(self):
        self.assertEqual(verify_v12.lifted_sums(3, 5, 2), [25, 35])
        self.assertEqual(
            verify_v12.check_general_lift(bound=5),
            {"prime_bound": 5, "counts": {"cosets": 10, "subgroup_prime_pairs": 5}},
        )


if __name__ == "__main__":
    unittest.main(verbosity=2)
