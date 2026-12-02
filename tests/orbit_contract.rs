//! Finite residue-orbit examples used by the census and both verifiers.
//! The Python tests check the census's emitted rows and the two orbit functions.
use vstd::prelude::*;

verus! {

spec fn next_mod15(residue: int, generator: int) -> int {
    (residue * generator) % 15
}

spec fn deviation(sum: int, length: int) -> int {
    2 * sum - 15 * length
}

proof fn two_residue_orbits() {
    assert(next_mod15(1, 2) == 2) by (compute);
    assert(next_mod15(2, 2) == 4) by (compute);
    assert(next_mod15(4, 2) == 8) by (compute);
    assert(next_mod15(8, 2) == 1) by (compute);
    assert(next_mod15(1, 14) == 14) by (compute);
    assert(next_mod15(14, 14) == 1) by (compute);
    assert(deviation(1int + 2 + 4 + 8, 4) == -30) by (compute);
    assert(deviation(1int + 14, 2) == 0) by (compute);
}

pub fn example_rows() -> (fixture: &'static str)
    ensures fixture@ == "generator,order,residue_sum,doubled_deviation\n2,4,15,-30\n14,2,15,0\n"@,
{
    include_str!("mod15.csv")
}

pub fn checked_sources() -> [&'static str; 7] {
    [
        include_str!("../residue_sum_census.py"),
        include_str!("../verify_v8.py"),
        include_str!("../verify_v12.py"),
        include_str!("check_census.py"),
        include_str!("check_extended.py"),
        include_str!("check_v12.py"),
        include_str!("check_integrity.py"),
    ]
}

}
