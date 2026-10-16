# Residue sums modulo products of two distinct odd primes: v12 data

Companion to **Haobo Ma, Mircea Merca, and Wenlin Zhang, _Residue Sums Modulo Products of Two Distinct Odd Primes_, version 12 (16 October 2026)**. Mircea Merca is the corresponding author.

Canonical public repository URL: <https://github.com/the-omega-institute/residue-sums-pq-data>. This v12 package is prepared locally for publication; no repository push or release operation was performed here. The archive name used by the manuscript is `residue-sums-pq-data-v12.zip`.

## Contents and version identity

The five original computational files are preserved byte for byte from the verified v10 materials:

- `residue_sum_census.py`: exact subgroup enumeration and arithmetic assertions.
- `data/subgroups.csv.gz`: the complete census of 75,090 eligible cyclic subgroups.
- `data/checks.json`: census counts, assertion counts, ranges, source identity, and recorded resource measurements.
- `verify_v8.py`: extended exact checks. Its historical filename is retained; it verifies results retained in v12.
- `verification-results.json`: archived output of that extended verifier.

`archive-reference.json` is a required input to `verify_v8.py`. Its `source` field names the historical archive for provenance, not an external filesystem dependency. The reference contains the old column list, row count, and canonical-row digest. No access to that old directory is required.

The v12 additions are `verify_v12.py` and `v12-results.json`. `PROVENANCE.md` and `formal-provenance.json` record the two separately linked Lean statements, immutable source URLs, source hashes, and the Lean/mathlib versions at that revision. `manifest.json` identifies the exact v12 manuscript source and all scientific payload files. `SHA256SUMS` covers every shipped file except itself, including this README and both licence files.

## Requirements and reproduction

Python 3.9 or newer, standard library only. The release was checked with **CPython 3.14.4 on macOS, arm64**. No Sage, NumPy, network access, Lean installation, or external data is needed. Run with assertions enabled: **do not use `python -O`**. Each program uses one process; it has no worker pool.

From the package root, verify the archive before running programs:

```sh
shasum -a 256 -c SHA256SUMS
```

On Linux, `sha256sum -c SHA256SUMS` is an equivalent command.

The following commands regenerate all results in a separate directory, preserving the archived outputs and their checksums:

```sh
mkdir -p reproduced
cp residue_sum_census.py verify_v8.py verify_v12.py archive-reference.json reproduced/
cd reproduced
python3 -B residue_sum_census.py --limit 10000 --output data
python3 -B verify_v8.py
python3 -B verify_v12.py
cd ..
```

Run these commands from the indicated directory: `--output data` is relative to the working directory, while the verifiers locate their inputs relative to their own script files. The census also writes aggregate CSV files and `examples.json`; they are reproducible derived outputs and are not required as inputs.

Compare the regeneration with the archived results:

```sh
python3 - <<'PY'
import json
from pathlib import Path
root = Path('.')
def stable(x):
    if isinstance(x, dict):
        return {k: stable(v) for k, v in x.items()
                if k not in {'elapsed_seconds', 'peak_RSS_MiB'}}
    if isinstance(x, list):
        return [stable(v) for v in x]
    return x
assert (root/'data/subgroups.csv.gz').read_bytes() == (root/'reproduced/data/subgroups.csv.gz').read_bytes()
for name in ['data/checks.json', 'verification-results.json', 'v12-results.json']:
    old = json.loads((root/name).read_text())
    new = json.loads((root/'reproduced'/name).read_text())
    # The Python version records the execution environment, not a result.
    if name == 'v12-results.json':
        old.pop('python', None)
        new.pop('python', None)
    assert stable(old) == stable(new), name
print('All scientific outputs match.')
PY
```

On the recorded machine, the census took about 34 seconds, the extended verifier about 57 seconds, and the v12 verifier about 7 seconds. Timings are descriptive, not requirements. Python/zlib versions can change gzip container bytes while preserving decompressed CSV content; the recorded CPython 3.14.4 regeneration was byte-identical. A byte mismatch on another runtime should be investigated first by comparing the decompressed CSV. Recorded JSON timings and peak memory naturally vary; scientific fields and source hashes should agree.

## Census meaning and expected results

The range is distinct odd primes `p < q` with `pq <= 10000`, covering 1,932 prime products. Eligible cyclic subgroups have even order and both local projection orders greater than one; equivalently, each generator `a` satisfies `gcd(a-1,pq)=1`.

| Category | Subgroups |
| --- | ---: |
| Containing -1 (direct) | 21,031 |
| Mixed, sum-balanced | 11,988 |
| Mixed, unbalanced | 42,071 |
| All eligible | 75,090 |

The unrestricted even cyclic-subgroup count is 93,815; ineligible groups are checked but omitted from the CSV. The 244 mixed balanced index-four groups split into 143 with every coset centered and 101 with exactly two centered cosets.

Each CSV row represents one subgroup, using its least positive generator. Columns give the primes, modulus `m`, generator, local orders, subgroup order `k`, half-order element and its local signs, ordinary residue sum, doubled deviation `twice_sum_minus_mk`, balance flag, number of generators, index, category, annihilator, and local character type. `coset_sums` and `all_cosets_centered` are populated at index four. In the cyclic-quotient case the cosets are ordered by the first admissible quartic character in the program's exponent ordering; in the biquadratic case they are selected by successive least remaining units. All residues and sums include the identity once per subgroup.

## Verification scope

The archived extended verifier checks all 16,282 ordered nonprincipal character pairs at distinct odd primes at most 31, using exact cyclotomic arithmetic; 2,392 odd sextic characters at primes at most 101; 222,778 pairs of odd primes at most 5,000 for the index-six structural count; and all conductor-13 lifts at primes at most 20,000, including 1,136 eligible cases in the stated family. Its census comparison also checks the required archive-reference digest.

The v12 verifier independently implements direct residue enumeration and integer-coordinate moments for:

- The general lifting identity on 6,948 cosets, from all subgroups at distinct odd primes at most 43, including both prime orientations and the trivial subgroup.
- All 1,023 quartic lifts with `5 < r <= 500`, `r = 5 mod 8`, and distinct odd prime `q <= 200`. Of these, 715 are eligible cyclic lifts; 234 are sum-balanced and 174 are fully coset-balanced. It also checks the finite CRT class counts used in the fixed-conductor density proof. The limiting density itself is a theorem using the prime number theorem in arithmetic progressions.
- All 2,346 primitive odd quartic characters with `pq <= 10000`, representing 1,173 distinct kernels, including 398 character cases with noncyclic kernel, representing 199 distinct noncyclic kernels, checking Gaussian integrality, four-coset signs, the classical norm obstruction, and the `p=5` parity consequence.
- All 337 primes `3 < q <= 5000`, `q = 2 mod 3`, for the conductor-19 sextic family. There are 55 nonzero-cancellation cases, including 19 primes `q = 29 mod 57`. The generator 11 modulo 551 has order 84 and sum 23,142.

In `v12-results.json`, the `B.counts` entries count character cases unless their name begins with `distinct_`. In particular, `centered_kernel_character_cases = 84` represents `distinct_centered_kernels = 42`. Each quartic kernel occurs through its two conjugate faithful characters; the distinct-kernel counts divide the corresponding character counts by two. The `p5_parity_cases` count uses the specified local character normalization.

Finite computation supports the separate mathematical proofs; it does not prove universal identities or novelty. Class-number entries are evaluated from the classical relative class-number formula and exact moments. **No independent ideal-class-group calculation was performed.** No Lean or Lake process was run in the v12 preparation; the pinned source files were read through the GitHub API as documented in `PROVENANCE.md`. The linked prime-modulus Lean theorem proves the **lifted** identity, not the ordinary residue-sum identity; neither cited Lean file formalizes the new quartic or sextic results.

## Licences and citation

The data (`*.json`, `*.csv.gz`, and regenerated tabular data) and this package's documentation are licensed under **Creative Commons Attribution 4.0 International (CC BY 4.0)**; see `LICENSE-DATA-CC-BY-4.0.txt`. Attribute them to Haobo Ma, Mircea Merca, and Wenlin Zhang and cite the paper title and version above. The Python code is licensed under **MIT**; see `LICENSE-CODE-MIT.txt`. Linked third-party papers and external Lean sources retain their own licences and are not included in this package.

The exact payload SHA-256 values appear below and in `manifest.json`; `SHA256SUMS` additionally verifies package documentation and licence texts.

| File | SHA-256 |
| --- | --- |
| `residue_sum_census.py` | `f1844b7e393123836daefe6ba637f6e002dbf9245b3dc98d5628a5fb909c0535` |
| `data/subgroups.csv.gz` | `8376612e9a5846b71677a15cb256bf554a879415fbd01bf61ad181bea6c67437` |
| `data/checks.json` | `4d9fb72f217dc2a11f918790a04b6187dc67481dbbb221d4eab6a39ba5703170` |
| `verify_v8.py` | `8e6d9e52c4b64029cd25913dfdc4c0c6f711afbce63cbf73d2814ff37b95cb07` |
| `verification-results.json` | `58053631e2bbc7a95a9324dcb69550b819fcaa7f70145b1c51db6a9dbbf07949` |
| `verify_v12.py` | `036dee4a2885f799959b191c2c51a90876dcfcc764925327825bcdbaa782ff6b` |
| `v12-results.json` | `75360c76cdc3e361095c07bd15f6b4844eaf966728e5a300dbaa4e8af1518bfa` |
| `archive-reference.json` | `e2208842d971810aa59c863999b7484bdf5dea4940381898f966fe74dd88d2ce` |
| `formal-provenance.json` | `0b35e3bb026520437d2d06f5d18b495defd846c3b4087a534207291131f7e3ff` |
| `PROVENANCE.md` | `8cc0e78c89c869277ed6f19936644010a133966a3d7e1d045bee71eb15e0d01b` |
| `LICENSE-DATA-CC-BY-4.0.txt` | `d557539df68e771cc1eedcc91d13f70fca930e508d11eedcafa4b15db49e3744` |
| `LICENSE-CODE-MIT.txt` | `4a4e65f7400ca9c69e22a4c406da48ce5d00f35f5aebbdb0d59a3715071f9ba0` |
## Formal-source provenance

`PROVENANCE.md` records the immutable `trureturing` revision, GitHub API retrieval commands, source paths and SHA-256 hashes, and the exact Lean declaration names and statements read from those pinned sources. It also records the limited scope of those two formalizations: the introductory counterexample and the lifted prime-modulus identity.
