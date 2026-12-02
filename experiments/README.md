# Experiments

Every number reported in the paper comes from a script in this folder; the raw outputs are kept in
`results/` exactly as produced. Scripts other than `certify_expansions.py` need NumPy and SciPy
(`pip install -e ".[experiments]"`); `native/` needs `gcc`.

| Script | Paper section | Output |
| :--- | :--- | :--- |
| `certify_expansions.py 1000000 200000` | Expansions of `C`: interval certificate plus three independent checks | `certify.log`, `results/certify_expansions.json`, `../data/b_*.txt` |
| `champernowne_comparison.py` | Section 4 (Table 4): 200,000-digit comparison of `C`, `(1+C)/10`, `C_2`, `C_{10}`, `CE_2`, and random controls | `results/champernowne_comparison.json` |
| `variants_and_arithmetic.py` | Section 4 (Table 4): base-`b` `C_b`/`CE_b` (`b=3,5,16`), odd primes, composites, squares, and denominator arithmetic | `results/variants_and_arithmetic.json` |
| `theory_check.py` | Residue: Propositions 3–5, order model | `results/residue/theory_check_1e6.txt` |
| `family.py struct` / `family.py batt <bases>` | Residue in bases 2–16 | `results/residue/family_battery_bases_2_16.txt` |
| `rigor.py controls` / `rigor.py residue LO HI` | Controlled battery | `results/randomness/rig_*.txt` |
| `series_exp.py 4000 3` | Block-wise series: `u_k`, controls, rational exponent | `results/series/series_k4000_controls.txt` |
| `series_family.py` | 38 variants of the block-wise series | `results/series/variants_38.txt` |
| `variants_oeis.py` | OEIS prefix search of series variants | printed |
| `native/gen.c`, `native/tu.c`, `native/bench.c` | Streams for TestU01/PractRand, speed | `results/randomness/pr_*`, `tu_*` |

## Stream format used for the randomness suites

Value `n` of a stream is `floor(2^16 · r(n) / pₙ)` written as a little-endian `uint16`.
`gen BASE COUNT 0 FILE` writes the residue in base `BASE`; mode `1` writes the control `BASE^n mod pₙ`;
`FILE = -` writes to standard output. The C generator was cross-checked against Python on 200 terms in
bases 7 and 10.

## Third-party test suites (not redistributed)

| Suite | Version | Source | File | Size (bytes) | SHA-256 |
| :--- | :--- | :--- | :--- | ---: | :--- |
| TestU01 | 1.2.3 | https://www.iro.umontreal.ca/~simardr/testu01/TestU01.zip | `TestU01.zip` | 3,122,963 | `eee829985b7a41427e224dbc3d2592dc88444dfab0acd269190c4ea83ab1a037` |
| PractRand | 0.94 | https://sourceforge.net/projects/pracrand/files/PractRand_0.94.zip | `PractRand_0.94.zip` | 24,562,716 | `3e6e52d8ddfc1060d0de7a354f6bc813f8717987786b43e441c901fa64236849` |
| NIST STS | 2.1.2 | https://csrc.nist.gov/CSRC/media/Projects/Random-Bit-Generation/documents/sts-2_1_2.zip | `sts-2_1_2.zip` | 43,915,127 | `0238d2f1d26e120e3cc748ed2d4c674cdc636de37fc4027c76cc2a394fff9157` |

All three were compiled from source with GCC 13.3 on Linux x86-64; the Windows executables bundled
with PractRand were not used. Build notes:

- **TestU01:** the zip does not preserve execute permissions; run `chmod +x configure config.guess config.sub install-sh depcomp missing mkinstalldirs ltmain.sh`, then
  `sh ./configure --prefix=$PWD/../install CFLAGS="-O2 -std=gnu89 -w" && make && make install`.
  Link `native/tu.c` with `-ltestu01 -lprobdist -lmylib -lm`.
- **PractRand:** headers are included with inconsistent letter case. Add the links
  `include/PractRand/tests -> Tests`, `Birthday.h -> birthday.h`, `Coup16.h -> coup16.h` and
  `NearSeq.h -> nearseq.h`, then run `make ../bin/RNG_test` inside `unix/`. Run it with `ulimit -s unlimited`.
  In this environment `RNG_test` crashed after reporting results beyond 2^28 bytes and when fed from a
  live pipe, so only file-fed results up to 2^28 bytes are reported.
- **NIST STS:** create `experiments/AlgorithmTesting/<TestName>/` for the 15 tests, then
  `printf '0\nFILE\n1\n0\n100\n1\n' | ./assess 1000000` (input file, all tests, default parameters,
  100 bitstreams, binary format).

## Controls

Negative controls (expected to pass): Mersenne Twister (Python `random`), PCG64 (NumPy).
Positive controls (expected to fail): Weyl sequence `{nφ}`, low 16 bits of the glibc LCG, and PCG64
with an injected per-bit bias of 0.002, 0.004 and 0.008. Acceptance criteria were fixed before the
residue was tested; see the docstring of `rigor.py`.

## Known defects found and fixed during the study

- The serial test originally combined two p-values with `min`, which is not uniform; the negative
  control PCG64 failed it. The two statistics are now reported as separate tests.
- In `series_family.py`, the chi-square histogram for the signed-carry mode was built on `[0, 1)`
  although `u_k ∈ [0, 0.5]`; it now normalises `u_k` first.
- A first birthday-spacings test used invalid parameters (λ far too large) and was discarded; the
  reported version uses `n = 2048`, `m = 2^30` and 300 blocks, calibrated against Mersenne Twister.
