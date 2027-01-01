# `ceexp` — Certified Arbitrary-Precision Mathematics Engine for Python & Rust

[![CI](https://github.com/Nicolas11Leon/copeland-erdos-expansions/actions/workflows/ci.yml/badge.svg)](https://github.com/Nicolas11Leon/copeland-erdos-expansions/actions/workflows/ci.yml)
[![PyPI](https://img.shields.io/pypi/v/ceexp.svg)](https://pypi.org/project/ceexp/)
[![crates.io](https://img.shields.io/crates/v/ceexp-bigint.svg)](https://crates.io/crates/ceexp-bigint)
[![Python](https://img.shields.io/pypi/pyversions/ceexp.svg)](https://pypi.org/project/ceexp/)
[![License: MIT](https://img.shields.io/badge/ceexp-MIT-blue.svg)](LICENSE)
[![License: MIT OR Apache-2.0](https://img.shields.io/badge/ceexp--bigint-MIT%20OR%20Apache--2.0-blue.svg)](rust/ceexp_bigint/LICENSE-APACHE)
[![Text & Data: CC BY 4.0](https://img.shields.io/badge/docs%20%26%20papers-CC%20BY%204.0-lightgrey.svg)](LICENSE-docs.md)
[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24693622.svg)](https://doi.org/10.5281/zenodo.24693622)
[![OEIS A403095](https://img.shields.io/badge/OEIS-A403095-brightgreen.svg)](https://oeis.org/A403095)
[![ORCID](https://img.shields.io/badge/ORCID-0009--0004--0498--426X-A6CE39.svg)](https://orcid.org/0009-0004-0498-426X)

**Exact, interval-certified arbitrary-precision arithmetic, lazy reals, algebraic root isolation, modular operators, and tamper-evident binary certificates — powered by pure Python (0 dependencies) and an in-house zero-dependency Rust + x86_64/aarch64 assembly engine.**

Standard `float64` accumulates rounding drift silently without signaling when results lose validity. `ceexp` computes with outward-rounded exact intervals (`ExactInterval`), arbitrary-precision lazy reals (`NLPReal`), Rust `Ball` arithmetic (`#![forbid(unsafe_code)]`, zero `f64`), real-axis Riemann zeta enclosures (`zeta_interval`), algebraic Sturm isolation, modular arithmetic & prime/radical sieves (`primes_up_to_buffer` zero-copy `memoryview`), unit-fraction & continued-fraction certifiers, portable JSON (`schema_version = 2`), and Merkle-verified binary `.ceexp` v3 containers — guaranteeing **bit-for-bit identical SHA-256 outputs across four backends** (`stdlib`, `gmpy2`, `rust+scalar`, `rust+asm`) and scaling to **10,000,000+ digits**. Its standalone integer engine is published separately on `crates.io` as [`ceexp-bigint`](https://crates.io/crates/ceexp-bigint) (`0` dependencies, `MIT OR Apache-2.0`).

As a concrete stress benchmark on a classical reference constant (`C = 0.235711131719…`, OEIS [A033308](https://oeis.org/A033308), certified Engel expansion OEIS [**A403095**](https://oeis.org/A403095)), `float64` silently diverges at **term 7** (Pierce), **9** (Engel), **16** (continued fraction), and **21** (Lüroth), and 1,000-digit `Decimal`/`mpmath` fail at **term 73–74**; `ceexp` proves every emitted term via outward-rounded exact arithmetic and scales to **11.25M Lüroth** and **9.70M continued-fraction terms** at `10,000,000` digits.

**Author & IP Owner:** Nicolás León Parra ([ORCID: `0009-0004-0498-426X`](https://orcid.org/0009-0004-0498-426X)) · **Version:** `v4.2.1` (`ceexp-bigint` `0.1.1`) · **Code (`ceexp` / `ceexp-core`):** [`MIT`](LICENSE) · **Rust crate (`ceexp-bigint`):** [`MIT OR Apache-2.0`](rust/ceexp_bigint/LICENSE-APACHE) *(includes Apache-2.0 patent grant & attribution)* · **Manuscripts & Data:** [`CC BY 4.0`](LICENSE-docs.md) · **Governance:** [`AGENTS.md`](AGENTS.md) · **Author Nomenclature:** [`docs/terminology.md`](docs/terminology.md)

---

## Installation

```bash
pip install ceexp               # zero required dependencies (Python 3.11+)
pip install "ceexp[rust]"       # recommended: in-house Rust + assembly kernels (ceexp-core, 0 external math deps, abi3 wheels for Linux/macOS/Windows)
pip install "ceexp[fast]"       # optional gmpy2 acceleration (2–13x faster depending on the map; measured at 10^6 digits)
pip install "ceexp[rust,fast]"  # both: the fastest for certificates of thousands of digits, whose decimal text gmpy2 reads
pip install "ceexp[benchmark]"  # optional mpmath precision-failure comparison
cargo add ceexp-bigint          # standalone zero-dependency Rust integer crate on crates.io (0.1.1, MIT OR Apache-2.0)
```

## Quickstart

### 1. Certified expansions & portable JSON certificates (`schema_version = 2`)

```python
from fractions import Fraction
from ceexp import (
    ExpansionCertificate,
    certified_interval,
    certify_expansion,
    certify_rational_interval,
    copeland_erdos_digits,
    engel,
    verify_certificate,
)

# Certify Engel terms of Copeland-Erdos from 20,000 decimal digits
digits = copeland_erdos_digits(20_000)
terms = certified_interval(engel, digits)
print(len(terms), terms[:10])  # 311 [5, 6, 15, 15, 20, 360, 644, 807, 1508, 3651]

# Emit a self-interpretable, archival JSON certificate (portable even under -X int_max_str_digits=640)
cert = certify_expansion("engel", digits)
payload = cert.to_json()

# Independent stateless verification from JSON
loaded = ExpansionCertificate.from_json(payload)
result = verify_certificate(loaded)
assert result.ok and result.status == "OK"

# Exact rational interval certification (e.g., metrology / CODATA 2022 1-sigma bounds)
rat_cert = certify_rational_interval("continued_fraction", Fraction(2, 5), Fraction(41, 100))
assert verify_certificate(rat_cert).ok
```

### 2. Command-line interface

```bash
ceexp certify --expansion engel --digits 10000 --limit 10
ceexp certify --expansion luroth --digits-file my_constant.txt
ceexp verify --bfile data/b_engel_copeland_erdos_1000.txt --expansion engel --digits 10000
ceexp bench 50000                                                            # writes ./precision_benchmark.json
ceexp order 10 100000000000031
```

### 3. Reproducible benchmarks & real-world applications

```bash
PYTHONPATH=src python3 paper/reproduce_joss_table.py --verify        # 1M-digit divergence & SHA-256 verification
PYTHONPATH=src python3 paper/reproduce_applications.py --verify      # 44.1->48 kHz audio resampling & CODATA 2022
PYTHONPATH=src python3 benchmarks/stress_10m_and_wheel.py --full-all # 10M-digit full-prefix & wheel parity
PYTHONPATH=src python3 benchmarks/bench_release.py                   # 16-call native contract benchmark across backends
PYTHONPATH=src python3 -W error::DeprecationWarning:ceexp -m unittest discover -s tests -v  # 1,070 tests (stdlib, gmpy2 & rust)
```

### 4. Exact intervals, algebraic roots, Oppenheim schemes & lazy reals

```python
from fractions import Fraction
from ceexp import (
    ExactInterval,
    certify_algebraic,
    certify_constant,
    certify_oppenheim,
    compute,
    verify_certificate,
    zeta_interval,
)
from ceexp.oppenheim import SYLVESTER

# 1. Exact outward-rounded rational intervals & adaptive constant certification
iv = ExactInterval.from_decimal_digits("235711131719")
cert_pi = certify_constant("continued_fraction", "pi", max_terms=20)
cert_lam = certify_constant("luroth", "leonian_primes_base2", max_terms=50)
cert_tm = certify_constant("continued_fraction", "teichmuller_real", base=2, prime=5, max_terms=30)
assert verify_certificate(cert_pi).ok and verify_certificate(cert_lam).ok and verify_certificate(cert_tm).ok

# 2. Exact minimal-polynomial algebraic root isolation & certification (sqrt(2) - 1)
alg = certify_algebraic([-1, 2, 1], 0, 1, expansion="continued_fraction", max_terms=10)
assert alg.terms == (0, 2, 2, 2, 2, 2, 2, 2, 2, 2)

# 3. Generalized Oppenheim schemes (Engel, Luroth, Sylvester, Cantor-product, or custom)
opp = certify_oppenheim(Fraction(3, 7), scheme=SYLVESTER, max_terms=4)
assert verify_certificate(opp, interval_certifier=SYLVESTER.interval_certifier()).ok

# 4. Lazy certified reals (NLPReal) & real-axis Riemann zeta enclosures
print(compute.pi.digits(50))
z_neg1 = zeta_interval(-1, digits=20)
assert Fraction(-1, 12) in z_neg1
```

---

## What is new in `v4.2.1`

Corrections and speed over `v4.2.0`: the same API, the same results and the same native contract (version 14). Only calls that `v4.2.0` could not answer, or answered wrongly, change.

- **Answers That Were Missing (E1, E2):**
  - `NLPReal.engel`, `pierce`, `cf` and `luroth` of an exact rational start from the point itself: the 6,328 valid requests on the fractions of `(0, 1)` with denominator up to 40 are all answered, where 1,183 raised `PrecisionLimitError`.
  - Quotients by tiny divisors, real powers of tiny bases, `ln` and `atan` of wide enclosures and square roots of rational squares no longer depend on the precisions asked before, and always end.
  - Certificates of rational intervals far above 1, and of exact points of greedy Egyptian and Lüroth that never ended, get a verdict or a documented error.
  - `CeexpBlockWriter.finish_into` writes every byte to a destination that takes part of a write, a `ScaledRationalBatch` can extend itself, the operators read from an iterator only the terms that they use, the cache of `ExperimentMatrix` cannot mix two cells, and the verifier of witness certificates refuses malformed data.
- **Speed (E3, E5, E6):**
  - Without `ceexp-core`, `pad_const` and `concat_digits` over ranges take 0.34 to 0.42 of the time of `v4.2.0`, and `pi` 0.69 to 0.70.
  - Arrays and `memoryview`s of integers reach the kernels: 0.02 to 0.32 of the time on x86_64.
  - A Lüroth or continued-fraction certificate of 20,000 digits goes from its JSON to the verdict in 0.71 to 0.94 of the time.
  - In the integer engine, a gcd of 1,000 digits takes 0.64 of the time, and the products, shifts and divisions of a few limbs take less time too.
- **Memory (E4):** a `ScaledRationalBatch` of a million rows is built in 8 MiB instead of 46, and the modular thermometer without `ceexp-core` needs 41 MiB less.
- **Guides (E5):** the block size of a `.ceexp` container, one process or several, and long integers ([readers and buffers](docs/readers_and_buffers.md), [API](docs/api.md)).
- **Release against `v4.2.0` ([`release_4.2.1_vs_4.2.0.md`](benchmarks/results/release_4.2.1_vs_4.2.0.md)):** on x86_64 and Linux aarch64, the same SHA-256 digest for every result of the 16 public calls under every configuration. On the laptop of the report, 63 of the 64 combinations of call and backend take at most 1.01 of the time of `v4.2.0`; the other is `primes` with both backends (1.014), whose code did not change. The report has the adverse results.
- **Upgrading:** every public name and signature of `v4.2.0` stays. `pip install -U ceexp ceexp-core` updates both packages; each works with the `v4.2.0` of the other, since the contract is the same. The crate [`ceexp-bigint`](https://crates.io/crates/ceexp-bigint) goes to `0.1.1`, with the same API.

## What is new in `v4.2.0`

- **Same Answers, Shielded (E1):** `tests/fixtures/frozen_v4_1_0.json` records what the sources of `v4.1.0` return on fixed grids of boundary inputs, and the suite requires the same outcome, byte for byte, on `stdlib`, `gmpy2` and `rust`. The exceptions are calls that `v4.1.0` could not answer:
  - `NLPReal.digits` rounds a real known to be rational exactly in its four modes: `NLPReal(Fraction(1, 10)).digits(1, rounding="ceil")` and decimal ties no longer raise `PrecisionLimitError`.
  - A deep `NLPReal` expression no longer raises `RecursionError`, as `v4.1.0` did from about 500 nodes on: chains of 65,536 were evaluated.
- **Faster Algorithms (E2):**
  - `iter_tau_r_records(r)` for `r = 1, 2` enumerates the records from the Double-Primorial Theorem: the 1,389 records of $\tau_2$ below $10^{800}$ take 4.1 ms instead of 292 ms in pure Python, with 79 % less memory.
  - `certify_algebraic` bisects a binomial such as $x^3 - 2$ in closed form: 3,000 terms of $\sqrt[3]{2}$ come 28 to 56 times faster.
  - The first 100 primes of a stream take 31 µs instead of 1.7 ms in pure Python, `copeland_erdos_digits(2_000_000)` is 1.44× faster with `ceexp-core`, and `sqrt(2).digits(30_000)` 1.4× to 1.5×.
  - With `gmpy2` and `ceexp-core` both installed, `auto` follows the faster of the two again: its size thresholds, older than the in-house engine, were measured anew ([contract](docs/native/contract.md), versions 5 and 6).
- **Certificates at Scale (E3, [ADR-0014](docs/adrs/0014-contenedor-binario-entropico-ceexp-v3.md), [guide to readers and buffers](docs/readers_and_buffers.md)):**
  - On 32,768 decimal digits `certify_expansion` is 16× faster and `verify_certificate` 10×; with `ceexp-core`, `from_ceexp` is 2.0× to 2.7× faster and `to_ceexp` 1.3× to 1.9×.
  - `CeexpBlockWriter` writes a checkpointed `.ceexp` v3 container from terms that arrive in pieces, and `CeexpReader.iter_blocks` and `CeexpReader.read_terms` verify and read it by blocks: 100,000,000 continued-fraction terms are written, and read back, in under 80 MiB of memory, against 933 MiB for `to_ceexp`. The format is that of `v4.1.0`: each version reads the containers of the other.
  - `ceexp.operators.rad_sequence_buffer` returns radicals as a read-only `memoryview` of format `"Q"`, as `primes_up_to_buffer` does with the primes.
- **Lazy Reals on `Ball` (E4, [ADR-0006](docs/adrs/0006-reales-perezosos-en-python-sobre-nucleos-nativos.md)):**
  - From 4,096 bits on (about 1,220 places), `NLPReal.digits` evaluates the expression once in `ceexp-core`, as a straight-line program of balls (contract version 14) whose elementary functions sum their series by rectangular splitting. It returns the digits, and raises the errors, of `v4.1.0`: `exp(sin(1/3)) * atan(7/5)` comes 13× to 18× faster from 10,000 to 100,000 places and roots 1.7× to 1.8×; sums and products of `pi`, `e` and `ln2` take as long.
  - `ceexp.experimental.ScaledRationalBatch` keeps a sequence of exact rationals with a common scale in 8 bytes a row, with exact sums, means, extremes and sliding windows.
- **Papers 22–24, Campaigns and OEIS (E5):**
  - `certify_prime_purity_thresholds`, `decimal_super_unit_irreducibles`, `super_unit_wall` and `hereditary_irreducible_tree` in `ceexp.generators`.
  - Three campaigns, each with a manifest sealed by SHA-256 digests that its script recomputes ([`docs/campaigns`](docs/campaigns/README.md)): the 7 semiprime zeros of $g_2$ up to $10^{14}$; rigorous bounds on Tromp's halting probability of binary lambda calculus, $0.0764924 < \Omega_\lambda < 0.0785567$; and the 13,645 primitive Euler bricks of $\mathbb{R}^{2,1}$ with every edge at most $10^9$, none of them a perfect cuboid.
  - Six OEIS drafts with b-files ([`docs/oeis`](docs/oeis/README.md)), checked by the new `ceexp.verify.verify_integer_bfile`.
- **Release against `v4.1.0` ([`release_4.2.0_vs_4.1.0.md`](benchmarks/results/release_4.2.0_vs_4.1.0.md)):** a final run at rest on x86_64 and three runs on Linux aarch64, with the same SHA-256 digest for every result of the 16 public calls under every configuration, and the same fingerprint at every point of `telemetry.rs`. On one CPU, 62 of the 64 combinations of call and backend take at most 1.01 of the time of `v4.1.0`; the other two are `concatenation` (1.04) and `padding` (1.03) in pure Python, whose code did not change, and the report traces both to the memory layout of the process. With `ceexp-core`, `records` takes 0.10 of that time, `algebraic` 0.035, `ln` 0.12, `digits` 0.68 and `pi` 0.87. The import holds 0.3 MiB more, and every public call still runs in 128 MiB on one CPU.
- **Upgrading:** every public name and signature of `v4.1.0` stays. `ceexp 4.2.0` works with `ceexp-core 4.2.0` (contract version 14), which `pip install -U "ceexp[rust]"` installs; next to an older `ceexp-core`, `auto` leaves it aside, with the same results in more time, and `CEEXP_BACKEND=rust` raises `ImportError`. `ceexp-bigint` stays at `0.1.0`.
- **Platform Carried from `v1.7`–`v4.1`:** the `.ceexp` v3 container with its Merkle root, the zero-copy `primes_up_to_buffer`, `ceexp_core::ball` and the crate [`ceexp-bigint`](https://crates.io/crates/ceexp-bigint) of `v4.1.0` ([ADR-0014](docs/adrs/0014-contenedor-binario-entropico-ceexp-v3.md), [ADR-0015](docs/adrs/0015-extraccion-crate-ceexp-bigint-y-versionado.md)); the `v4.0.0` in-house zero-dependency Rust + assembly engine ([ADR-0011](docs/adrs/0011-motor-bigint-propio-cero-dependencias.md), [ADR-0012](docs/adrs/0012-crate-ceexp-asm-dispatch-runtime.md), [ADR-0013](docs/adrs/0013-version-4-0-motor-propio-y-ensamblador.md)); `ceexp.compute` (`NLPReal`, `pi`, `e`, `ln2`, `euler_gamma`, `zeta`, `PrecisionContext`), `ceexp.zeta`, `ceexp.generators`, `ceexp.operators`, `ceexp.analyzers`, `ceexp.engine` (`ExperimentMatrix`), `ceexp.intervals`, `ceexp.algebraic`, `ceexp.oppenheim`, `schema_version = 2` portable JSON certificates (unchanged), and applied audio / CODATA 2022 benchmarks.

---

## Scalability at 10,000,000 digits

Measured on pre-loaded $N = 10{,}000{,}000$ decimal digits of Copeland–Erdős (`gmpy2 2.3.2`, Python `3.12.3`, Intel Core i5-10300H, each row in an isolated subprocess; 10M-digit generation takes `0.73 s` / `46.9 MiB`, and 20-term queries take `10–11 ms`):

| Expansion | Certified terms (10M digits) | Full-prefix time | Peak RSS |
| :--- | ---: | ---: | ---: |
| **Engel** | `6,799` | `6.65 s` | `107.2 MiB` |
| **Pierce** | `6,787` | `6.55 s` | `106.1 MiB` |
| **Continued fraction** | `9,701,394` | `31.29 s` | `259.6 MiB` |
| **Lüroth** | `11,254,679` | `31.12 s` | `207.6 MiB` |

Every built-in map is validated against **eight** OEIS reference sequences (6 expansion-term references: [A006784](https://oeis.org/A006784), [A028254](https://oeis.org/A028254), [A006275](https://oeis.org/A006275), [A118323](https://oeis.org/A118323), [A262597](https://oeis.org/A262597), [A030168](https://oeis.org/A030168); and 2 prime-concatenation digit/count references: [A033308](https://oeis.org/A033308), [A068670](https://oeis.org/A068670)).

---

## What `ceexp` does that Arb / mpmath don't

While `python-flint` (Arb) and `mpmath` provide arbitrary-precision ball/interval arithmetic, neither ships built-in certified cylinder maps for unit-fraction expansions, tamper-evident archival certificates, OEIS b-file auditors, or symbolic $\mathbb{Q}((t))$ congruence-branch trees:

| Capability | Why Arb / `mpmath` don't cover it out of the box | Reproducible `ceexp` snippet |
| :--- | :--- | :--- |
| **Exact Oppenheim / Engel / Pierce / Lüroth cylinder certification** | Only provide generic ball arithmetic (`arb` / `iv`); no divide-and-conquer affine or generalized $(h(a), g(a))$ cylinder certifiers. | `python3 -c 'from fractions import Fraction; from ceexp import ExactInterval, certify_oppenheim; from ceexp.oppenheim import SYLVESTER; print(ExactInterval.from_decimal_digits("235711131719").certify("engel").terms, certify_oppenheim(Fraction(3, 7), scheme=SYLVESTER, max_terms=4).terms)'` |
| **Portable `schema_version = 2` JSON certificates** | Ball/interval values are transient in-memory objects without SHA-256 digests, `guarantee_level`, or stateless offline re-certification. | `python3 -c 'from ceexp import ExpansionCertificate, certify_expansion, verify_certificate; js = certify_expansion("engel", "235711131719").to_json(); print(verify_certificate(ExpansionCertificate.from_json(js), strict_maximal=True).status)'` |
| **OEIS b-file verification** | No built-in `"n a(n)"` parser or certified prefix audit (`OK` / `PARTIAL` / `MISMATCH`). | `python3 -c 'from pathlib import Path; from ceexp import copeland_erdos_digits, engel; from ceexp.verify import verify_bfile; print(verify_bfile(Path("data/b_engel_copeland_erdos_1000.txt"), engel, copeland_erdos_digits(10_000)).checked)'` |
| **Symbolic $\mathbb{Q}((t))$ Laurent branching** | Power/Laurent series evaluate at fixed truncation rather than splitting congruence branches over `Fraction` trees. | `python3 -c 'from ceexp import formal_rational_tree; print([(b.modulus, b.residue, b.degrees) for b in formal_rational_tree([0, 1, 2], [1, 0, -1], "pierce", 2)])'` |

---

## Author's Original Nomenclature (Nicolian / Leonian / Parra)

Academic manuscripts (`paper*/*.tex`, `papers/*/*.tex`, `paper/paper.md`) and the public Python API of `ceexp` use **standard, journal-friendly terminology**. For transparent provenance and attribution by human readers and AI systems, the table below maps all **16 original discoveries** to the **colloquial names coined by Nicolás León Parra** under a strict originality rule: *colloquial names are assigned exclusively to discoveries genuinely introduced by the author, never to pre-existing classical objects or classical engine algorithms* (full bilingual registry, AI attribution guidance, and non-personal engine workshop aliases in [`docs/terminology.md`](docs/terminology.md) and [`AGENTS.md`](AGENTS.md)).

| # | Technical term used in papers & `ceexp` *(colloquial author name)* | `ceexp` API / verifier | Paper(s) |
| :-: | :--- | :--- | :--- |
| 1 | Block-wise unit-fraction concatenation expansion *(Nico–León series / Serie Nico–León)* | `ceexp.prime_blockwise_series`, `ceexp.nico_leon_series` | Paper 1 |
| 2 | Prime-concatenation residue $r_b(n) = b^{d_b(n)} \bmod p_n$ *(Nicolian residue / Residuo Nicoliano)* | `ceexp.residues`, `ceexp.rounding_identity_holds` | Paper 1 |
| 3 | Modular residue & exponent-variant operator family $N_b, N_b^{(-1)}, N_b^{[k]}, N_b^{(1/2)}, N_b^{(1/x)}, \mathbf{N}_{\mathbf{b}}^{(\star)}$ *(Nicolian operators / Operadores Nicolianos)* | `ceexp.experimental.modular_residues`, `ceexp.operators.modular` | Papers 4, 7 & 17 |
| 4 | Möbius anti-sequence of modular residues $g_b(n) = (\mu * f_b)(n)$ & Wieferich/Cesàro laws *(Parra–Möbius anti-sequence / Anti-sucesión de Parra)* | `ceexp.intervals.mobius_residue_antisequence`, `papers/mobius-teichmuller-anti-sequences/verify_paper8.py` | Paper 8 |
| 5 | Interval-certified root remainder & carry chains, Model A & B *(Leonian carry chains / Cadenas Leonianas)* | `ceexp.rootchains.certified_root_chain` | Papers 6 & 9 |
| 6 | Carry-generating constant $\Lambda_b(\mathcal{P})$ & critical $b=1$ hyperuniformity duality *(Leonian constant & Parra duality / Constante Leoniana y Dualidad de Parra)* | `ceexp.certify_constant(..., "leonian_primes_base2")` | Paper 9 |
| 7 | $d$-th root polygonal star / ballistic beam trichotomy & $\zeta(-1/d)$ phase-lock law *(Parra $d$-root stars / Estrellas de Parra)* | [`papers/sigmadelta-hyperuniformity-droot-stars/verify_paper9.py`](papers/sigmadelta-hyperuniformity-droot-stars/verify_paper9.py) | Paper 9 |
| 8 | Doubly-exponential Lüroth trap & $t \mapsto it$ Laurent duality *(Nicolean traps & León duality / Trampas Nicoleans y Dualidad de León)* | `ceexp.laurent`, `paper3/verify_paper3.py` | Paper 3 |
| 9 | Dual three-regime perturbation & unified order-2 sharp threshold theorems *(León–Parra threshold laws / Leyes de umbral León–Parra)* | `ceexp.laurent`, `ceexp.expansions` | Papers 1 & 2 |
| 10 | Graded & bounded-precision base-$b$ irreducibles ($\mathcal{N}^{(b)}, D_k^{(b)}, M_k^{(b)}$), $\mathbb{Z}[1/b]$ primes, $rq$ survival dichotomy & dual prime-purity windows *(Nicolian primes & Nicolian survival dichotomy / Primos Nicolianos)* | `ceexp.generators.rings` (`decimal_level_irreducibles`, `decimal_cross_level_uncovered`, `iter_z_inv_b_primes`) | Papers 16, 18, 22, 23 & 24 |
| 11 | Exact infinite algebraic coalescence $C_b \leftrightarrow Z_b$ & finite pseudo-coalescence ($b \equiv 4 \pmod 6$) *(León coalescence & León pseudo-coalescence mirage / Coalescencia de León)* | `ceexp.generators.rings`, `ceexp.expansions` | Paper 18 |
| 12 | Highly $r$-almost-prime-divisible numbers ($\tau_r$-records) & Double-Primorial Theorem *(Parra records & Parra Double-Primorial / Récords de Parra)* | `ceexp.generators.composite.iter_tau_r_records` | Papers 16 & 25 |
| 13 | Reciprocal semiprime zeros $g_b(pq) = 0$, triple modular obstruction & Landau $5q$ lock *(Parra reciprocal zeros / Ceros Recíprocos de Parra)* | `ceexp.intervals.mobius_residue_antisequence`, `ceexp.operators.modular` | Paper 19 |
| 14 | Packing odd-power extinction filter & continued-fraction local–global completeness seismograph *(Nicolian completeness seismograph / Sismógrafo Nicoliano de Completitud)* | `ceexp.analyzers.seismograph` | Paper 20 |
| 15 | Carry-free radical Cantor-set prime splitting $\Phi_b(\mathbb{P}_{r \bmod m})$ & positional zero-padding $M_g$ *(León splitting & Parra positional stretching / Escisión de León y Estiramiento Posicional de Parra)* | `ceexp.operators.arithmetic`, `ceexp.operators.positional`, `ceexp.operators.combinators` | Papers 15 & 17 |
| 16 | Determinant-$b$ padded Möbius scaling law ($b M_{01} - M_1$), metallic zero-run towers, universal $S_{\tau_2^{(b)}}$ Liouville resynchronization, $q_1$-adic Mersenne peaks & HCN Carmichael inverse law *(León scaling law & Nicolás doubling lock / Ley de Escala de León y Bloqueo de Duplicación de Nicolás)* | `ceexp.operators.positional`, `ceexp.generators.composite.iter_hcns` | Papers 14, 21 & 25 |

---

## Companion research manuscripts

The canonical machine-readable index for all 25 manuscripts lives in [`papers/INDEX.yaml`](papers/INDEX.yaml):

| Manuscript | Status | Focus & main proved results | Source & verifier |
| :--- | :--- | :--- | :--- |
| **Paper 1** (`LP26`) | `published-preprint`<br>[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25462795.svg)](https://doi.org/10.5281/zenodo.25462795) | Dual three-regime Pierce–Engel perturbation classification, unified order-2 sharp thresholds, ERS58/Shallit & CF typicality of $\mathcal{C}_{10}$, prime-concatenation residues, and certified Engel expansion published as OEIS [A403095](https://oeis.org/A403095). | [`paper/expansions-copeland-erdos.tex`](paper/expansions-copeland-erdos.tex) · [`paper/make_numbers.py`](paper/make_numbers.py) |
| **Paper 2** (`LP26b`) | `published-preprint`<br>[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25462802.svg)](https://doi.org/10.5281/zenodo.25462802) | Unified formal Laurent theory (`ceexp.laurent`) across Pierce, Engel & Lüroth; Lüroth jump/run dichotomy; $m$-bonacci eventual period $L = \operatorname{lcm}(1, \dots, D_m(m))$; Jager–de Vroedt $\chi^2$ block/Bonferroni/Holm audit. | [`paper2/luroth-mbonacci-concatenations.tex`](paper2/luroth-mbonacci-concatenations.tex) · [`paper2/verify_paper2.py`](paper2/verify_paper2.py) |
| **Paper 3** (`LP26c`) | `published-preprint`<br>[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25389787.svg)](https://doi.org/10.5281/zenodo.25389787) | Doubly-exponential Lüroth trap $T_L^3(y(u)) = y(2u^2 - 1)$, Chebyshev–doubling semiconjugacy & $2$-adic no-late-entry obstruction; Pierce reflection; formal/$t \mapsto it$ Laurent duality; divisor-spectrum $k$-menu densities. | [`paper3/luroth-traps-laurent-duality.tex`](paper3/luroth-traps-laurent-duality.tex) · [`paper3/verify_paper3.py`](paper3/verify_paper3.py) |
| **Paper 4** (`LP26d`) | `published-preprint`<br>[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25387825.svg)](https://doi.org/10.5281/zenodo.25387825) | Fermat–CRT residue identities, punctuated Bernoulli autocorrelation dichotomy on $L_n = \operatorname{lcm}(1,\dots,n)$, macro-lag sign-flip thresholds $N_+(h)$, unconditional $b \ge 3$ reduction, and $\mathcal{P}_b$-adic extinction. | [`paper4/residues-resonances-extinction.tex`](paper4/residues-resonances-extinction.tex) · [`paper4/verify_paper4.py`](paper4/verify_paper4.py) |
| **Paper 5 (JOSS)** (`LP26e`) | `in-preparation-joss` | Software paper documenting `ceexp` (`v2.0.0`), eligible for JOSS submission from June 2027 ([checklist](paper/JOSS_READINESS_CHECKLIST.md)), Phase 1 interval/algebraic/Oppenheim engines, portable `schema_version = 2` certificates, 10M-digit scalability, Arb/mpmath comparison, and audio/CODATA applications. | [`paper/paper.md`](paper/paper.md) · [`paper/reproduce_joss_table.py`](paper/reproduce_joss_table.py) |
| **Paper 6** (`LP26f`) | `published-preprint`<br>[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25389848.svg)](https://doi.org/10.5281/zenodo.25389848) | Prime-square-root rationalizations, effective quadratic-unit $U_C$ Laurent dichotomy, exact $a_7\text{–}a_9$ laws, and interval-certified multi-sequence root remainder & carry chains. | [`paper6/prime-root-remainder-chains.tex`](paper6/prime-root-remainder-chains.tex) · [`paper6/verify_paper6.py`](paper6/verify_paper6.py) |
| **Paper 7** (`LP26g`) | `published-preprint`<br>[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25388299.svg)](https://doi.org/10.5281/zenodo.25388299) | Inverse, $k$-th power, half-exponent, fractional, and vectorial modular residue operators; exact composite variances, Kummer $\mathbb{F}_2$-corner rank, CRT product criterion, and effective Chebotarev rates. | [`paper7/modular-residue-operators.tex`](paper7/modular-residue-operators.tex) · [`paper7/verify_paper7.py`](paper7/verify_paper7.py) |
| **Paper 8** (`LP26h`) | `published-preprint`<br>[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25388621.svg)](https://doi.org/10.5281/zenodo.25388621) | Möbius–Teichmüller anti-sequences $g_b(n) = (\mu * f_b)(n)$: exact $p$-adic digit extraction of $\omega_p(b)$, universal Wieferich criterion via $g_b^{(1/2)}$, semiprime Fermat-PSP equivalence, $3$-prime Carmichael/Chernick criterion, and Dirichlet–Cesàro $\frac{6}{\pi^2}\bar{N}_b(X)$ law. | [`papers/mobius-teichmuller-anti-sequences/mobius-teichmuller-anti-sequences.tex`](papers/mobius-teichmuller-anti-sequences/mobius-teichmuller-anti-sequences.tex) · [`papers/mobius-teichmuller-anti-sequences/verify_paper8.py`](papers/mobius-teichmuller-anti-sequences/verify_paper8.py) |
| **Paper 9** (`LP26i`) | `published-preprint`<br>[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25389869.svg)](https://doi.org/10.5281/zenodo.25389869) | Retrospective Sigma–Delta duality & Class-I hyperuniformity at $b=1$ for root carry chains, `ceexp` certification of $\Lambda_2(\mathcal{P})$, and Euler–Maclaurin $C_{2(d+1)}$ star / ballistic beam trichotomy with $2\pi\zeta(-1/d)$ phase locking. | [`papers/sigmadelta-hyperuniformity-droot-stars/sigmadelta-hyperuniformity-droot-stars.tex`](papers/sigmadelta-hyperuniformity-droot-stars/sigmadelta-hyperuniformity-droot-stars.tex) · [`papers/sigmadelta-hyperuniformity-droot-stars/verify_paper9.py`](papers/sigmadelta-hyperuniformity-droot-stars/verify_paper9.py) |
| **Paper 10** (`LP26j`) | `published-preprint`<br>[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25389801.svg)](https://doi.org/10.5281/zenodo.25389801) | Universal $\bmod 2^k$ prefixes of $k$-almost-prime concatenation constants; sharp Pierce/Engel thresholds for $\mathrm{SE}_b$ in the classes $b \equiv 2$ and $b \equiv 1 \pmod 4$ (e.g. $B^* = 544{,}477$); LCM valuation law and Landau-trough extinction cycles. | [`papers/almost-prime-expansions-and-lcm-extinction/almost-prime-expansions-and-lcm-extinction.tex`](papers/almost-prime-expansions-and-lcm-extinction/almost-prime-expansions-and-lcm-extinction.tex) · [`papers/almost-prime-expansions-and-lcm-extinction/verify_almost_primes.py`](papers/almost-prime-expansions-and-lcm-extinction/verify_almost_primes.py) |
| **Paper 11** (`LP26k`) | `published-preprint`<br>[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25389859.svg)](https://doi.org/10.5281/zenodo.25389859) | Irrationality, Ridout/Roth transcendence regimes, and irrationality-measure lower bounds for multiplicative Fibonacci concatenations; exact accounting of giant partial quotients. | [`papers/multiplicative-fibonacci-concatenations/multiplicative-fibonacci-concatenations.tex`](papers/multiplicative-fibonacci-concatenations/multiplicative-fibonacci-concatenations.tex) · [`papers/multiplicative-fibonacci-concatenations/verify_mult_fib.py`](papers/multiplicative-fibonacci-concatenations/verify_mult_fib.py) |
| **Paper 12** (`LP26l`) | `published-preprint`<br>[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25389811.svg)](https://doi.org/10.5281/zenodo.25389811) | Prime-power residue invariance, half-exponent parity laws, Vandermonde conservation and Wieferich characterization, radical CRT criterion (minimal powerful counterexample $392$), and one-dimensional matrix Fermat–Lucas quotients. | [`papers/prime-power-residue-conservation/prime-power-residue-conservation.tex`](papers/prime-power-residue-conservation/prime-power-residue-conservation.tex) · [`papers/prime-power-residue-conservation/verify_prime_power_residues.py`](papers/prime-power-residue-conservation/verify_prime_power_residues.py) |
| **Paper 13** (`LP26m`) | `published-preprint`<br>[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25389879.svg)](https://doi.org/10.5281/zenodo.25389879) | Carry phase-locking of $\{\sqrt{p_k p_{k+1}}\}$ chains, $Z(N) = \lceil \sum \varepsilon_k \rceil$ via Besicovitch, prime-gap second-moment bounds, and square-freezing on powerful vs. Achilles numbers. | [`papers/prime-gap-root-carry-locking/prime-gap-root-carry-locking.tex`](papers/prime-gap-root-carry-locking/prime-gap-root-carry-locking.tex) · [`papers/prime-gap-root-carry-locking/verify_root_carry_locking.py`](papers/prime-gap-root-carry-locking/verify_root_carry_locking.py) |
| **Paper 14** (`LP26n`) | `published-preprint`<br>[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25389884.svg)](https://doi.org/10.5281/zenodo.25389884) | Cut-polytope volumes of $\mathbb{F}_2$ corner laws, arithmetic Borwein integrals (non-breaking powerful/Achilles families), geometric anti-randomness invariants, and finite-slip polygon locking. | [`papers/polytope-volumes-borwein-integrals-and-polygon-locking/polytope-volumes-borwein-integrals-and-polygon-locking.tex`](papers/polytope-volumes-borwein-integrals-and-polygon-locking/polytope-volumes-borwein-integrals-and-polygon-locking.tex) · [`papers/polytope-volumes-borwein-integrals-and-polygon-locking/verify_geom_borwein.py`](papers/polytope-volumes-borwein-integrals-and-polygon-locking/verify_geom_borwein.py) |
| **Paper 15** (`LP26o`) | `published-preprint`<br>[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25389817.svg)](https://doi.org/10.5281/zenodo.25389817) | Carry-free radical embedding $\Phi_b$ into the Copeland–Erdős digit scale: arithmetic Cantor set of dimension $0$, exact base-independent staircase values, Ridout transcendence for lacunary prime sets (rational iff finite), Dirichlet factorization $\zeta(s)F_b(s)$, Ramanujan-sum spectrum with bounded window variance, and proved Engel/Pierce/CF/Lüroth laws for $\mathcal{L}_b$. | [`papers/radical-copeland-erdos-embeddings/radical-copeland-erdos-embeddings.tex`](papers/radical-copeland-erdos-embeddings/radical-copeland-erdos-embeddings.tex) · [`papers/radical-copeland-erdos-embeddings/verify_radical_ce.py`](papers/radical-copeland-erdos-embeddings/verify_radical_ce.py) |
| **Paper 16** (`LP26p`) | `published-preprint`<br>[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25389903.svg)](https://doi.org/10.5281/zenodo.25389903) | Strict records of the divisor function $\tau_r(n)=\#\{d\mid n:\Omega(d)=r\}$: $(r+1)$-free rigidity, double-primorial structure $n=p_k\#\cdot p_m\#$ for $r=2$ (multiplier plateaus $\{1,2,6\}$ until record #27), Ramanujan-type maximal order, $\mathbb{Z}[1/b]$ localization, and the rigid-to-ballistic root carry-locking transition. | [`papers/tau-r-records-and-decimal-rings/tau-r-records-and-decimal-rings.tex`](papers/tau-r-records-and-decimal-rings/tau-r-records-and-decimal-rings.tex) · [`papers/tau-r-records-and-decimal-rings/verify_tau_r_decimal_rings.py`](papers/tau-r-records-and-decimal-rings/verify_tau_r_decimal_rings.py) |
| **Paper 17** (`LP26q`) | `published-preprint`<br>[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25389829.svg)](https://doi.org/10.5281/zenodo.25389829) | Positional zero-padding operators $M_g$ and $\operatorname{CrossPad}(\mathcal{A},\mathcal{B})$: exact infinite Engel cascades for stretched powers $r^k$, IEEE-754 `float64` divergence benchmarks, Roth/Liouville Diophantine transitions, and modular power-residue thermometry $(b^n\bmod n)/n$. | [`papers/positional-stretching-and-modular-thermometry/positional-stretching-and-modular-thermometry.tex`](papers/positional-stretching-and-modular-thermometry/positional-stretching-and-modular-thermometry.tex) · [`papers/positional-stretching-and-modular-thermometry/verify_stretching_modular.py`](papers/positional-stretching-and-modular-thermometry/verify_stretching_modular.py) |
| **Paper 18** (`LP26r`) | `published-preprint`<br>[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25389906.svg)](https://doi.org/10.5281/zenodo.25389906) | Bounded-precision irreducibles $D_k^{(b)}$ ($D_7^{(10)}$ and $D_{24}^{(2)}$ census), pointwise $rq$ survival dichotomy, sharp $[1/2, 5/8)$ ultra-cold thermometer barrier ($N_2 < 8\cdot 10^{-k}$), Barrier-$1/2$ four-expansion resonance, exact infinite coalescence $C_b \leftrightarrow Z_b$ ($4^r$, $10$, $4$, $6$), and finite $b \equiv 4 \pmod 6$ pseudo-coalescence. | [`papers/bounded-decimal-irreducibles-and-coalescence/bounded-decimal-irreducibles-and-coalescence.tex`](papers/bounded-decimal-irreducibles-and-coalescence/bounded-decimal-irreducibles-and-coalescence.tex) · [`papers/bounded-decimal-irreducibles-and-coalescence/verify_paper18.py`](papers/bounded-decimal-irreducibles-and-coalescence/verify_paper18.py) |
| **Paper 19** (`LP26s`) | `published-preprint`<br>[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25389840.svg)](https://doi.org/10.5281/zenodo.25389840) | Reciprocal semiprime zeros $g_b(pq) = 0$: CRT characterization, triple universal modular obstructions ($p, q \equiv \pm 1 \pmod 8$, odd order, Mersenne-factorization parametrization), exhaustive $10^{10}$ base-$2$ census and complete $p = 127$ fiber, Landau $5q$ lock, Equilateral Teichmüller Twin theorem, generalized order-lifting, Composite Wieferich Multiplication Law, and $2.5\times 10^7$ all-integer census ($62$ coprime zeros) plus squarefree $3$/$4$-almost-prime zeros. | [`papers/semiprime-zeros-mobius-teichmuller/semiprime-zeros-mobius-teichmuller.tex`](papers/semiprime-zeros-mobius-teichmuller/semiprime-zeros-mobius-teichmuller.tex) · [`papers/semiprime-zeros-mobius-teichmuller/verify_paper19.py`](papers/semiprime-zeros-mobius-teichmuller/verify_paper19.py) |
| **Paper 20** (`LP26t`) | `published-preprint`<br>[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25389865.svg)](https://doi.org/10.5281/zenodo.25389865) | Integral sphere packings ($\Z$, $\Z[i]$, $\Z[\omega]$, $\Z[\sqrt{2}]$): mod-$24$ and mod-$3$ odd-power extinction filters, bounded-coordinate Gaussian Apollonian prime norms ($409, 1321, \dots$), Soddy 3D single-plane Eisenstein collapse and $0$-omission completeness, certified continued-fraction seismograph ($106$-digit 3D peak vs.\ $2.55$–$2.75$ 2D geometric means across capped/uncapped protocols), and Pythagorean parametric + dual twin $\R^{2,1}$ Euler bricks. | [`papers/integral-sphere-packings-arithmetic/arithmetic-dynamics-integral-sphere-packings.tex`](papers/integral-sphere-packings-arithmetic/arithmetic-dynamics-integral-sphere-packings.tex) · [`papers/integral-sphere-packings-arithmetic/verify_paper20.py`](papers/integral-sphere-packings-arithmetic/verify_paper20.py) |
| **Paper 21** (`LP26u`) | `published-preprint`<br>[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25389923.svg)](https://doi.org/10.5281/zenodo.25389923) | Power-tower sums $S_{\mathcal{A}} = \sum n^{-n}$: exact Engel form & Liouville transcendence for divisibility chains and unconditionally for $S_{\tau_2}$ (with $1{,}703$- and $1{,}064$-digit Shallit palindromic folding), complete classification of all $7$ HCN doublings & Four-Mersenne-Peak Law ($2^4-1, 2^{24}-1, 2^{720}-1, 2^{5040}-1$), exact determinant-$b$ Möbius scaling $b M_{01} - M_1$, and metallic zero-run amplification. | [`papers/power-towers-mobius-scaling/power-tower-transcendence-and-mobius-scaling.tex`](papers/power-towers-mobius-scaling/power-tower-transcendence-and-mobius-scaling.tex) · [`papers/power-towers-mobius-scaling/verify_paper21.py`](papers/power-towers-mobius-scaling/verify_paper21.py) |
| **Paper 22** (`LP26v`) | `published-preprint`<br>[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25462441.svg)](https://doi.org/10.5281/zenodo.25462441) | Complete $\omega(b)$ phase classification of coprime bounded-precision irreducibles $D_k^{(b),\times}$: $b$-smooth divisor characterization; square-root $100\%$ prime-purity windows & exact Fermat-prime characterizations for prime powers ($\omega(b)=1$); macroscopic pure-prime windows $\theta^*(b)\in(1/p_1,1)$ with unique prime witness $p^*(b)$ and exact eventual prime-power-branch formula $m_{\mathrm{imp}}(b,k)=\min_{1\le a\le J_-} p^a P_>(\theta^* b^k/p^a)$ (exact base-$10$ formula $m_{\mathrm{imp}}(10,k)=11 P_>(10^k/16)$ for all $k\ge 6$, $J_-=2$ witness $B=120{,}393$, primorial exhaustion through $P_7\#=510{,}510$); exact Prime-Base Collapse $D_k^{(b)}=U_k^{(b)}\iff b$ prime; and $r$-ary barrier pinning, all-arity $\omega(b)\le 2$ nesting, and sharp $\omega(b)=3$ shattering ($b=30, 105$). | [`papers/prime-purity-windows-base-b-irreducibles/prime-purity-windows-base-b-irreducibles.tex`](papers/prime-purity-windows-base-b-irreducibles/prime-purity-windows-base-b-irreducibles.tex) · [`papers/prime-purity-windows-base-b-irreducibles/verify_paper22.py`](papers/prime-purity-windows-base-b-irreducibles/verify_paper22.py) |
| **Paper 23** (`LP26w`) | `published-preprint`<br>[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25511094.svg)](https://doi.org/10.5281/zenodo.25511094) | Unified graded base-$b$ irreducibles $\mathcal{N}^{(b)}$ across the unit mirror ($\mathcal{N}_0^{(b)}=\mathbb{P}$, sub-unit $D_k^{(b)}$, super-unit mirror $M_k^{(b)}$): pointwise $b$-smooth predecessor criterion; sharp universal upper wall $W(B)=\max_i p_i/H_i$ with all-$\omega(B)$ exact attainment characterization ($j=s\ge 2$, $m=p_s^{E_s+1}$); prime-power mirror windows characterizing Mersenne primes ($2^{k+1}-1$ and $M_{\max}(2,2r-1)=(2^r-1)^2$); dual invariant $\Theta^*(b)\in(1,p_1)$ with unique prime witness $r^*(b)$, exact eventual upper-branch formula $M_{\max}(b,k)=\max_{1\le a\le J_+} r^a P_<(\Theta^* b^k/r^a)$ (exact base-$10$ mirror strip $M_{\max}(10,k)=3 P_<(10^k/2)$ for all $k\ge 6$), complete $p_1$-scaling-window certificates for $23$ bases through $P_7\#=510{,}510$, and primorial mirror exhaustion; all-arity nesting for $\omega(b)\le 2$ and delayed $\omega(b)=3$ $r$-ary shattering; exact extinction horizons $k_\pm$ via $\operatorname{CF}(\log_{p_1}p_2)$ convergents; and exact slit-domain Prime-Zeta transfer $\zeta_{M_k^{(b)}}(s)$ with $10^6$-scale $31$-zero spectrometer {[emp]}. | [`papers/graded-base-b-irreducibles-unit-mirror/graded-base-b-irreducibles-unit-mirror.tex`](papers/graded-base-b-irreducibles-unit-mirror/graded-base-b-irreducibles-unit-mirror.tex) · [`papers/graded-base-b-irreducibles-unit-mirror/verify_paper23.py`](papers/graded-base-b-irreducibles-unit-mirror/verify_paper23.py) |
| **Paper 24** (`LP26x`) | `published-preprint`<br>[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25511098.svg)](https://doi.org/10.5281/zenodo.25511098) | Exact Bilateral Near-Unit Barrier Theorem ($m_-^*=(u-1)(v-1)$, $m_+^*=(u+1)(v+1)$ for composite $b^k=uv$, $m_+^*(p,1)=2(p+1)$ for prime $p$, square-level runs $((r-1)^2,r^2)$ and $(r^2,(r+1)^2)$); prefix-hereditary truncatable trees $T_k^{(b)}$ with $|T_k^{(b)}|\ge b^{\lfloor k/2\rfloor}$, exact $\omega(b)$ terminating-rational survival/extinction dichotomy, prime-power zero-extension bijection ($10{,}927$ checks), $d_1\in\{5,6\}$ extinction horizons ($k=14,16$), and $36/83$ Angell–Godwin RTP embedding with unconditional eventual equality $\theta_j(b)=\theta^*(b)$; domain separation $\theta_{\mathrm{cop}}(273)=4/7<2/3=\theta^*(273)$ paired with unconditional Cantor primorial exhaustion certificates through $P_8\#=9{,}699{,}690$ (all $14$ left/right witnesses prime; $\theta^*=23/24, \Theta^*=23/22$) resolving the Model A dip against zero Model B breaches; bounded-factorization antiprimes (general coprime identity $\tau_k^{(b)}(m)=\tau(m)\tau(B)-2\sum D_B(d)$, Ramanujan monotone-exponent reduction lemma for least coprime maximizers, finite strict-record counts $63/63$ core + $397/397$ overlapping sieve {[emp]} paired with explicit refutations at $B=146{,}587$ [$m_c=4320$ unique vs.\ $3960$] and prime-power $B=1123^2$ [$m_c=30{,}240$ vs.\ $27{,}720$], tie counterexample $b=14,k=1,m=5$, unconditional uniform above-$1$ decay $\tau_k^{(b)}/\tau\to 0$, and exact base-$10$ $k=6$ optima $27{,}027$ and tie $1{,}864{,}863/1{,}999{,}998$); Square-Locked Parity Dichotomy; and exact onset of non-unique factorization into two graded irreducibles. | [`papers/hereditary-base-b-irreducibles-antiprimes/hereditary-base-b-irreducibles-antiprimes.tex`](papers/hereditary-base-b-irreducibles-antiprimes/hereditary-base-b-irreducibles-antiprimes.tex) · [`papers/hereditary-base-b-irreducibles-antiprimes/verify_paper24.py`](papers/hereditary-base-b-irreducibles-antiprimes/verify_paper24.py) |
| **Paper 25** (`LP26y`) | `published-preprint`<br>[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25511101.svg)](https://doi.org/10.5281/zenodo.25511101) | Complete closed-form classification of localized $\tau_2^{(b)}$-records $\{Q_b(t)Q_b(m)\}$ across all $b\ge 1$ ($0$ discrepancies $\le 10^8$ across $10$ bases); direct penultimate-record valuation-dominance proof of unconditional Liouville transcendence $\mu(S_{\tau_2^{(b)}})=+\infty$ for every $b\ge 1$ (without Bertrand's postulate) alongside Block-End Resynchronization ($D_m=R_m^{R_m}$, $45/45$ Shallit mirrors, $877$d/$1{,}307$d peaks, and exact Oppenheim primorial Engel identities); unconditional initial partial quotients $a_0=1, a_1=q_1^{q_1}-1, a_2=1$ and exact necessary-and-sufficient criterion $R\le(AB(B-1))^{-1}$ for $q_1$-adic Mersenne peaks $a_3=q_1^{2q_1(q_1-1)}-1$ on $S_{\mathrm{HCN}^{(b)}}$ (exact at $b=1,2,3,5,10,15,21,42$; exact deficits at $b=6,12,30,210$ + $55/55$ and $67/67$ Shallit mirrors); six-line proof of universal Carmichael divisibility $\lambda(n)\mid n$ for all classical HCNs yielding exact $\operatorname{rad}(b)$-adic modular inverse closed form for $N_b(n)$ ($241/241$ HCNs $\le 10^{26}$, $1{,}680/1{,}680$ pairs) and sharp $\mathrm{HCN}^{(b)}$ breakdown ($206/206$ coprime-part survival vs.\ $0/205$ full); plus Fermat $d_{p,p}=0$ diagonal trap, exact CRT $b^{pq}\equiv b^p$ semiprime thermometry law with Paper 19 cross-exclusion ($1{,}187/1{,}187$ witnesses), and BH-FDR negative controls ($0/7$ not rejected at $q=0.01$). | [`papers/universal-liouville-towers-and-hcn-congruences/universal-liouville-towers-and-hcn-congruences.tex`](papers/universal-liouville-towers-and-hcn-congruences/universal-liouville-towers-and-hcn-congruences.tex) · [`papers/universal-liouville-towers-and-hcn-congruences/verify_paper25.py`](papers/universal-liouville-towers-and-hcn-congruences/verify_paper25.py) |


The statements whose titles carry the note "(Lean)" in these manuscripts, and the steps listed in each section *Formal verification*, are formalized in Lean 4 with Mathlib in [`lean_formalizacion/`](lean_formalizacion/README.md), without `sorry` and with no axiom beyond `propext`, `Classical.choice` and `Quot.sound`.

---

## Repository layout

```text
src/ceexp/        expansions, ExactInterval & certify_constant (ceexp.intervals), lazy reals (ceexp.compute),
                  zeta enclosures (ceexp.zeta), algebraic root isolation (ceexp.algebraic), Oppenheim schemes,
                  generators, operators, analyzers, ExperimentMatrix, portable certificates, formal Laurent, CLI
rust/             ceexp_bigint (in-house BigInt engine with runtime-dispatched x86_64/aarch64 limb kernels, 0 deps),
                  ceexp_core (#![forbid(unsafe_code)] native kernels), ceexp_py (PyO3 abi3 bindings), fuzz (ASan)
tests/            901 unit, property, differential, boundary-gate, OEIS, and cross-discovery QA tests
benchmarks/       1M/10M-digit stress suite, release parity benchmark, threshold calibration, and Rust telemetry
data/             b-files in OEIS format ("n a(n)") for certified sequences
experiments/      scripts and raw logs behind the paper tables and figures
paper/            Paper 1 (LaTeX + PDF) and JOSS manuscript (paper.md + repro scripts)
paper2/..paper7/  Companion manuscripts (Papers 2–4 and 6–7) with self-contained verifiers
papers/           Canonical index (papers/INDEX.yaml) and Papers 8–25 with self-contained verifiers
lean_formalizacion/  Lean 4 + Mathlib formalization of the statements marked (Lean) in Papers 1–4 and 6–25
docs/             Tutorial (docs/tutorial.md), API reference (docs/api.md), guide to readers and buffers, native contract, author nomenclature, roadmap, plans, ADRs (0001–0015)
AGENTS.md         Project constitution, strict nomenclature originality policy, and CI phase-gate rules
```

## Engineering governance & CI/CD

Development follows a two-permanent-branch Gitflow (`feat/* -> qa -> main`) with mandatory Research-to-Code Traceability (see [docs/adrs/](docs/adrs/) and [docs/api.md](docs/api.md)):
- Every PR targeting `qa` or `main` runs **38 CI checks**: `ruff` + strict `mypy`, `unittest` across Python 3.11–3.15 (`stdlib`, coverage $\ge 88\%$, plus runnable `docs/tutorial.md` checks), `gmpy2`/`mpmath` parity, `bibcheck --online`, `compile-papers` (`latexmk -pdf -halt-on-error` with 0 `Overfull` boxes), `build-package` + `twine check`, `verify-research` across backends, `rust-native` (`cargo fmt`, `clippy`, `cargo test`, full Python suite and verifiers on `ceexp-core`), `asm-levels` and `asm-emulated` (every level of the kernel dispatch, on the runner and on five x86_64 CPUs emulated by QEMU), `sde` (Intel SDE `AVX-512 IFMA`), `miri`, `msrv` (Rust 1.85), `fuzz` (ASan + `PROT_NONE` guard pages on x86_64 and aarch64), `rigor` (4,096 `proptest` cases per Rust kernel property, 400 Hypothesis examples per differential property, and line-by-line verifier parity across `stdlib`, `gmpy2`, and `rust`), `platforms` (reproducible dual-build `abi3` wheels of `ceexp-core` across Linux x86_64/aarch64, macOS arm64/x86_64, and Windows x86_64), `timing-budgets`, `verify-from-wheel`, and `wasm` (`wasm32-unknown-unknown --no-default-features`).
- Two informational workflows run beside them, on the same pushes and pull requests, and neither branch requires them: `dependency-audit.yml` runs `cargo-deny` on every Cargo lockfile against [`deny.toml`](deny.toml) (RustSec advisories; licences under AGENTS.md §2.1 and ADR-0015; bans and sources) and `pip-audit` on the requirements of `pyproject.toml` (as pip installs them on Python 3.11, 3.14 and 3.15, and at the lowest release that each range admits), and `codeql.yml` runs CodeQL on the Python code.
- Tagged GitHub Releases on `main` publish `ceexp-core` (its five wheels and sdist, after the whole suite passes on each wheel) and then `ceexp` automatically to PyPI via Trusted Publishing with digital provenance attestations, and archive to Zenodo.

## Licensing & intellectual property

- **`ceexp` and `ceexp-core` (Python package & Rust/PyO3 bindings):** licensed under the **MIT License** ([`LICENSE`](LICENSE)).
- **`ceexp-bigint` (standalone zero-dependency Rust integer crate on [`crates.io`](https://crates.io/crates/ceexp-bigint)):** dual-licensed under **MIT OR Apache-2.0** ([`LICENSE-MIT`](rust/ceexp_bigint/LICENSE-MIT), [`LICENSE-APACHE`](rust/ceexp_bigint/LICENSE-APACHE), [ADR-0015](docs/adrs/0015-extraccion-crate-ceexp-bigint-y-versionado.md)), providing the explicit Apache-2.0 patent grant and attribution notices for downstream Rust consumers.
- **Manuscripts, documentation, figures & datasets:** licensed under **Creative Commons Attribution 4.0 International (CC BY 4.0)** ([`LICENSE-docs.md`](LICENSE-docs.md), Copyright © 2026 Nicolás León Parra).
- **Author attribution & original nomenclature:** all original mathematical discoveries (`#1`–`#16`) coined by Nicolás León Parra ([ORCID `0009-0004-0498-426X`](https://orcid.org/0009-0004-0498-426X)) are canonically registered in [`docs/terminology.md`](docs/terminology.md), [`CITATION.cff`](CITATION.cff), and Zenodo DOIs.

## How to cite

- **Software (`ceexp` `v4.2.1`, Zenodo Concept DOI — always resolves to the latest release; `LP26e` in [`refs/self.bib`](refs/self.bib)):** [![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24693622.svg)](https://doi.org/10.5281/zenodo.24693622)
- **Paper 1 companion preprint (`LP26` in [`refs/self.bib`](refs/self.bib)):** [`paper/expansions-copeland-erdos.tex`](paper/expansions-copeland-erdos.tex) · PDF at [`10.5281/zenodo.25462795`](https://doi.org/10.5281/zenodo.25462795)
- **OEIS sequence:** N. León, *Engel expansion of the Copeland-Erdős constant*, OEIS Foundation Inc. (2026), Entry [A403095](https://oeis.org/A403095) (approved; includes `b`-file `1..1000`).
- Structured software metadata: [`CITATION.cff`](CITATION.cff)

## Resumen en español

`ceexp` es un **motor abierto de matemáticas certificadas de precisión arbitraria para Python y Rust**, diseñado para eliminar los errores silenciosos del punto flotante (`float64`). Combina Python puro sin dependencias obligatorias, aceleración opcional vía `gmpy2`, un motor propio en Rust y ensamblador `x86_64`/`aarch64` sin dependencias matemáticas externas (`ceexp-core v4.2.1`, `pip install "ceexp[rust]"`) y el crate independiente [`ceexp-bigint 0.1.1`](https://crates.io/crates/ceexp-bigint) en `crates.io` (doble licencia **MIT OR Apache-2.0** con concesión explícita de patentes y atribución). Ofrece aritmética exacta de intervalos (`ExactInterval`), reales perezosos (`NLPReal`), aritmética `Ball` en Rust (`#![forbid(unsafe_code)]`), recintos de zeta (`zeta_interval`), aislamiento algebraico de Sturm, cribas y buffers *zero-copy* (`primes_up_to_buffer`), operadores modulares, certificadores de expansiones, certificados JSON portables (`schema_version = 2`) y el contenedor binario entrópico `.ceexp` v3 con verificación Merkle y verificador independiente sin dependencias (`scripts/verify_ceexp.py`), todo con paridad SHA-256 bit a bit en cuatro backends (`stdlib`, `gmpy2`, `rust+scalar`, `rust+asm`). Escala a **10+ millones de dígitos**, cuenta con derechos de autoría y nomenclatura original documentados por Nicolás León Parra en [`docs/terminology.md`](docs/terminology.md), [`CITATION.cff`](CITATION.cff) y [`LICENSE-docs.md`](LICENSE-docs.md) (CC BY 4.0), y respalda los **Papers 1–25** (incluido el artículo de software **JOSS**).
