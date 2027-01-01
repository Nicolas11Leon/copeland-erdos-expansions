# `ceexp` API Reference (`v4.2.1`)

`ceexp` provides interval-certified unit-fraction expansions, exact minimal-polynomial algebraic root certification, generalized Oppenheim schemes, a formal Laurent-series branching engine in $\mathbb{Q}((t))$, modular residue operators and partial/vectorial lattices, interval-certified quadratic-unit and root remainder chains, OEIS b-file verification, prime-concatenation helpers, residue arithmetic, and precision-failure benchmarks using only the Python standard library (with optional `gmpy2` and `mpmath` support and PEP 561 `py.typed` metadata). For a runnable walkthrough, see [the Tutorial](tutorial.md).

Package metadata:
- `ceexp.__version__: str` (`"4.2.1"`)

Guarantee legend used throughout this reference:
- **Certified:** mathematically proved over the full input interval / bounds (zero unverified truncation or heuristic approximation).
- **Exact:** deterministic algebraic or integer arithmetic without floating-point or interval approximation (exact on the stated domain).
- **Heuristic:** truncated by a precision-budget heuristic, fixed decimal context, or IEEE-754 floating-point parameter.

## API Stability Contract (Stable vs. Experimental)

`ceexp` distinguishes explicitly between its SemVer-stable core API and research-stage experimental modules:

| Tier | Modules / Entrypoints | Stability Policy |
| :--- | :--- | :--- |
| **Stable Core (`ceexp.*`)** | `ceexp.expansions`, `ceexp.certificate` (`schema_version = 2`), `ceexp.intervals` (`ExactInterval`, `certify_constant`), `ceexp.zeta` (`DecimalInterval`, `decimal_zeta_interval`, `zeta_interval`), `ceexp.algebraic` (`IntPolynomial`, `AlgebraicCertification`, `certify_algebraic`), `ceexp.oppenheim` (`OppenheimScheme`, `certify_oppenheim`), `ceexp.verify`, `ceexp.constant`, `ceexp.laurent`, `ceexp.series`, `ceexp.residue`, `ceexp.cli`, `ceexp.benchmark` | Governed by **Semantic Versioning (`MAJOR.MINOR.PATCH`)**. No breaking signature removals or incompatible certificate schema changes within a major version; `verify_certificate` preserves forward-compatible verification of `schema_version = 2` artifacts. |
| **Experimental (`ceexp.experimental.*`)** | `ceexp.experimental.modular_residues`, `ceexp.experimental.rootchains`, `ceexp.experimental.batch` (`ScaledRationalBatch`, 4.2.0) (and `ceexp.rootchains` re-export, plus convenience top-level re-exports such as `discriminant_bridge`, `certified_root_chain`, `quadratic_unit_expansions`) | **Research-stage primitives (Papers 6–9)**. Function signatures, dataclass fields, or default parameters may evolve across minor releases until formally promoted to the stable core. |
| **Internal (`ceexp._backend`)** | `force_backend()`, `force_stdlib()`, `current_backend()`, `available_backends()`, `native()`, `HAS_RUST`, `HAS_GMPY2`, `gmpy2` | **Private testing/benchmarking utilities**. Not part of the SemVer-stable public contract; the Rust-or-Python choice is local to each thread or task, but disabling `gmpy2` (`force_stdlib()`, `force_backend("stdlib")`) is not thread-safe. |

## Guarantee Levels Diagram

Every certified computation in `ceexp` ascends four verification stages, culminating in independent pure-`Fraction` differential oracles:

```mermaid
flowchart LR
    A["1. Exact Rational Bounds<br/>[lo_num/den, hi_num/den]<br/>(Fraction / decimal / base-b)"] --> B["2. Interval-Certified Prefix<br/>certified_interval / certify_*<br/>verify_certificate(strict_maximal=True)"]
    B --> C["3. Bit-Parity Dual Backend<br/>gmpy2 &lt;-&gt; force_stdlib()<br/>identical terms &amp; SHA-256"]
    C --> D["4. Independent Oracle<br/>tests/test_independent_oracle.py<br/>tests/test_rootchains_oracle.py<br/>(pure Fraction + isqrt only)"]
```

```text
[1. Exact Rational]  0 <= lo <= hi (Fraction / decimal / base-b interval)
        |
        v
[2. Interval-Certified]  certified_interval -> list[int] (certified prefix terms)
        |                  certify_* -> ExpansionCertificate (schema v2)
        |                  verify_certificate(..., strict_maximal=True) -> status == "OK"
        v
[3. Dual-Backend Parity] default (gmpy2)  === bit-for-bit ===  force_stdlib() (pure Python)
        |                  identical terms, carries, terms_sha256, interval_sha256
        v
[4. Independent Oracle]  Zero internal helpers: pure Fraction + math.isqrt differential suites
```

## Classical Expansions (`ceexp.expansions`)

- `certified_interval(expansion, digits: str, *, interval_certifier=None, assume_interval_cylinders: bool = False, **kw) -> list[int]`  
  **Guarantee:** Certified *(for the 5 built-in maps or an explicit `interval_certifier`; Heuristic when a custom `expansion` callable is passed without `interval_certifier`)*.  
  Proves every returned term for all $x \in [0.\text{digits},\; 0.\text{digits} + 10^{-N}]$.
  - **Interval-Cylinder Theorem (mathematical scope):** Endpoint agreement $\operatorname{prefix}(L) \supseteq w$ and $\operatorname{prefix}(U) \supseteq w$ implies $\operatorname{prefix}(x) \supseteq w$ for every $x \in [L, U]$ if and only if every prefix cylinder $C(w) = \{x \in (0, 1) : \operatorname{prefix}(x) \supseteq w\}$ is an interval (quasimonotonicity). This property holds for all five built-in maps (`engel`, `pierce`, `luroth`, `continued_fraction`, and `greedy_egyptian`).
  - Uses recursive divide-and-conquer affine block certification for `engel`, `pierce`, and `luroth`, recursive $2\times 2$ unimodular matrix half-GCD certification for `continued_fraction` (keeping `_certified_single_pass_reference` and `_cf_single_pass_reference` as differential-test oracles), and exact rational interval recurrence ($\lceil 1/\text{lo}\rceil = \lceil 1/\text{hi}\rceil$) for `greedy_egyptian`, automatically using `gmpy2.mpz` when installed (`pip install "ceexp[fast]"`).
  - For arbitrary custom maps whose prefix cylinders are not known to be intervals, pass `expansion=None` with an exact `interval_certifier(lo: Fraction, hi: Fraction, max_terms: int | None) -> list[int]` (passing both `expansion` and `interval_certifier`, or neither, raises `ValueError`). Passing a custom `expansion` without `interval_certifier` preserves backward-compatible endpoint comparison and emits a `UserWarning` unless `assume_interval_cylinders=True` is explicitly set.
  - Example: `ceexp.certified_interval(ceexp.engel, "2357111317192329", max_terms=4)`
- `certified_base_interval(expansion, base_digits: Sequence[int], base: int = 10, *, interval_certifier=None, assume_interval_cylinders: bool = False, **kw) -> list[int]`  
  **Guarantee:** Certified *(for the 5 built-in maps or an explicit `interval_certifier`; Heuristic when a custom `expansion` callable is passed without `interval_certifier`)*.  
  Certifies terms valid for all $x \in [L_b, L_b + b^{-M}]$ directly in `base >= 2` without decimal conversion overhead (validating every `base_digits` element strictly as a non-`bool` `int` in `[0, base)`, and rejecting `bool` / non-`int` `max_terms` with `TypeError`). For built-in fast maps with finite `max_terms > 0` and `len(base_digits) > 64`, uses adaptive prefix-doubling after up-front digit validation. Supports the same `interval_certifier` and `assume_interval_cylinders` contract as `certified_interval`.  
  Example: `ceexp.certified_base_interval(ceexp.luroth, [1, 1, 1], base=2)`
- `detect_constant_runs(terms: Sequence[int], min_length: int = 2) -> list[tuple[int, int, int]]`  
  **Guarantee:** Exact.  
  Returns `(start_0based, length, value)` for maximal contiguous constant runs.  
  Example: `ceexp.detect_constant_runs([2, 2, 2, 5])  # [(0, 3, 2)]`
- `detect_periodic_echoes(terms: Sequence[int], min_repeats: int = 3, max_period: int = 12) -> list[tuple[int, int, tuple[int, ...]]]`  
  **Guarantee:** Exact.  
  Returns `(start_0based, repeats, cycle)` for contiguous primitive periodic blocks (`period >= 2`).  
  Example: `ceexp.detect_periodic_echoes([3, 5, 3, 5, 3, 5])  # [(0, 3, (3, 5))]`
- `engel(n: int, d: int, max_terms: int | None = None, guard: int = 40) -> list[int]`  
  **Guarantee:** Heuristic *(exact step arithmetic truncated by a floating-point `guard`-digit precision budget; use `certified_interval` for interval certification)*.  
  Example: `ceexp.engel(235711, 10**6, max_terms=2, guard=0)`
- `pierce(n: int, d: int, max_terms: int | None = None, guard: int = 40) -> list[int]`  
  **Guarantee:** Heuristic *(exact step arithmetic truncated by a floating-point `guard`-digit precision budget; use `certified_interval` for interval certification)*.  
  Example: `ceexp.pierce(235711, 10**6, max_terms=2, guard=0)`
- `luroth(n: int, d: int, max_terms: int | None = None, guard: int = 40) -> list[int]`  
  **Guarantee:** Heuristic *(exact step arithmetic truncated by a floating-point `guard`-digit precision budget; use `certified_interval` for interval certification)*.  
  Example: `ceexp.luroth(2 * 10**50, 5 * 10**50, max_terms=3)`
- `continued_fraction(n: int, d: int, max_terms: int | None = None, guard: int = 40) -> list[int]`  
  **Guarantee:** Heuristic *(exact Euclidean step arithmetic truncated by a floating-point `guard`-digit precision budget; use `certified_interval` for interval certification)*.  
  Example: `ceexp.continued_fraction(235711, 10**6, max_terms=4, guard=0)`
- `greedy_egyptian(n: int, d: int, max_terms: int | None = 64, guard: int = 40) -> list[int]`  
  **Guarantee:** Heuristic *(exact step arithmetic truncated by `guard`-digit precision budget and `max_terms=64`; use `certified_interval` for interval certification)*.  
  Example: `ceexp.greedy_egyptian(3 * 10**50, 7 * 10**50, max_terms=4)`
- `certified(...)` *(deprecated)*  
  **Guarantee:** Heuristic *(precision-halving check; prefer `certified_interval`)*.

## Exportable Certificates (`ceexp.certificate`)

Pure-stdlib, self-contained certification artifacts with engine-independent SHA-256 digests (bit-identical across `stdlib` and `gmpy2`) and stateless independent verification:

- `ExpansionCertificate` *(frozen dataclass)* — **Guarantee:** Certified.  
  - Fields: `algorithm`, `base`, `digits`, `base_digits`, `lo_num`, `hi_num`, `den`, `max_terms`, `terms`, `terms_sha256`, `interval_sha256`, `ceexp_version`, `engine` (`"gmpy2"` or `"stdlib"`), `guarantee_level` (`"builtin_interval_cylinder"`, `"custom_interval_certifier"`, or `"user_assumed_interval_cylinders"`), `guard` (`int | None`, default `None`), `schema_version` (`int`, default `2`).
  - Property `interval -> tuple[Fraction, Fraction]` (**Guarantee:** Exact): exact rational endpoints `(lo_num/den, hi_num/den)`.
  - Serialization: `to_dict()`, `from_dict(data)`, `to_json(indent=None)`, `from_json(payload)`, `to_ceexp(codec=None)`, `from_ceexp(payload)`. Emits `schema_version = 2` (hashing both `guarantee_level` and `guard` into `interval_sha256`). Uses a fixed portable JSON emission threshold (`_PORTABLE_JSON_INT_DIGITS = 600`, strictly below Python's minimum `640` limit) so any term with `abs(t) >= 10**600` triggers canonical decimal string encoding regardless of the emitter's `sys.get_int_max_str_digits()`, using `str(gmpy2.mpz(t))` when `gmpy2` is installed for fast byte-identical serialization. `from_json()` also falls back to exact `int_from_digits` / `gmpy2.mpz` integer-token parsing (`parse_int`) without mutating `sys.set_int_max_str_digits()` to read legacy unquoted JSON integer terms exceeding the reader's limit while preserving strict JSON syntax and metadata-type validation; `from_dict()` also parses legacy `schema_version = 1` dictionaries (defaulting `guarantee_level` when omitted) so `verify_certificate()` can diagnose them cleanly as `"LEGACY_SCHEMA_V1"`.
- `to_ceexp(cert: ExpansionCertificate, *, codec: str | None = None, block_size: int | None = None) -> bytes` — **Guarantee:** Exact.
  Serializes `cert` into the hybrid binary `.ceexp` v3 container (`BINARY_SCHEMA_VERSION = 3`, ADR-0014). The interval (`digits`, `base_digits`, `lo_num`, `hi_num`, `den`) goes to a binary interval section after the JSON header, 19 decimal digits in 8 bytes; when `digits` (in base 10) or `base_digits` generates the endpoints, only those digits are written. The envelope ends with a domain-separated SHA-256 that covers the header and the SHA-256 of the interval section. When `block_size` is provided, partitions the payload into independently encoded blocks with position-bound SHA-256 leaf digests and a domain-separated `merkle_root_sha256`. Without it the container is flat: the shortest one, which `from_ceexp` reads whole and `CeexpReader` does not open. Small blocks answer short queries sooner and make a longer container: start with 256 for a container that you will query ([how to choose, with the times](readers_and_buffers.md#15-choosing-the-block-size)). Raises `ValueError` when `lo_num`, `hi_num` or `den` is not a canonical decimal integer string, or `digits` / `base_digits` holds an invalid digit.  
  Example: `data = ceexp.to_ceexp(ceexp.certify_expansion("luroth", ceexp.copeland_erdos_digits(2_000)), block_size=256)`
- `from_ceexp(payload: bytes | bytearray | memoryview, *, expected_merkle_root: str | None = None) -> ExpansionCertificate` — **Guarantee:** Exact.
  Decodes a flat or checkpointed `.ceexp` v3 container and verifies envelope bounds, the envelope SHA-256 (before parsing the header), the exact set of header keys, exact integer `schema_version`, the SHA-256 and canonical encoding of the interval section (every digit group below `base**k`, so no padding bit may be set; canonical LEB128 counts and endpoints; no trailing byte), digest syntax, block index contiguity, `block_size` invariants, Merkle root (plus external pinning against `expected_merkle_root` when supplied), padding bits of the body, `terms_sha256`, and `interval_sha256`; raises `ValueError` on any format, type, structural, or integrity mismatch, so a container with any bit changed is rejected (G-E3). Without `expected_merkle_root`, verification detects accidental corruption only; pin a root obtained from a trusted channel to detect deliberate forgery. To check a container or a JSON certificate without `ceexp`, run `python3 scripts/verify_ceexp.py FILE...` from a checkout of the repository: an independent implementation of ADR-0014 in pure `stdlib` that makes the same checks, then those of `verify_certificate(cert, recompute=False)`.
- `CeexpReader(payload: bytes | bytearray | memoryview, *, expected_merkle_root: str | None = None)` — **Guarantee:** Exact.
  Reusable immutable reader for checkpointed `.ceexp` v3 containers that validates envelope format and the envelope SHA-256, metadata types, 64-character lowercase hex SHA-256 digests, block contiguity, `block_size` invariants, and Merkle root (including optional external pinning against `expected_merkle_root`) once on open (raising `ValueError` on any mismatch), exposing `.block_count`, `.merkle_root_sha256`, `.term_count`, `.block_size` (the term of index `k` is in block `k // block_size`; 4.2.0, #439), `.verify_block(block_index) -> BlockVerification` (raising `IndexError` for out-of-range or non-integer `block_index`, including `bool`), `.iter_blocks() -> Iterator[BlockVerification]`, the verification of every block in order, which holds the terms of one block at a time (4.2.0, #438), and `.read_terms(start: int = 0, stop: int | None = None) -> tuple[int, ...]`, the terms of indices `start` to `stop - 1` decoded from the blocks that hold them and from no other, each verified as by `verify_block` (raising `IndexError` unless `0 <= start <= stop <= term_count`, `TypeError` for an index that is not an `int`, and `ValueError` with the detail of a block that fails; 4.2.0, #439). It never reads the interval section, which no block depends on. `docs/readers_and_buffers.md` shows when to open a reader and what each step costs. Without `expected_merkle_root`, verification detects accidental corruption only; pin a root obtained from a trusted channel to detect deliberate forgery.  
  Example: `ceexp.CeexpReader(data).read_terms(0, 5) == ceexp.from_ceexp(data).terms[:5]  # True`
- `CeexpBlockWriter(*, algorithm: str, lo_num: str, hi_num: str, den: str, base: int = 10, digits: str | None = None, base_digits: Sequence[int] | None = None, max_terms: int | None = None, guard: int | None = None, guarantee_level: str | None = None, block_size: int = 8192, codec: str | None = None, ceexp_version: str | None = None, engine: str | None = None)` — **Guarantee:** Exact. *(4.2.0, #438)*
  Writes a checkpointed `.ceexp` v3 container from terms that arrive in pieces, for expansions too long to hold as one tuple. The fields of the certificate other than its terms pass the checks of `ExpansionCertificate.from_dict`, and `interval_sha256` is computed from them; `guarantee_level` defaults as in `from_dict`, from the algorithm, and `ceexp_version` and `engine` as in `certify_expansion`. `.write(terms: Iterable[int])` takes the terms in any number of calls and encodes every block they fill. The writer keeps the terms of one block, the encoded body, the metadata of each block and a running `terms_sha256`. Its default of 8,192 terms per block suits a container that is read from end to end; smaller blocks answer short queries sooner ([how to choose](readers_and_buffers.md#15-choosing-the-block-size)). `.finish() -> bytes` returns the container, and `.finish_into(fp: BinaryIO) -> int` writes it to a binary file and returns its length. `.finish_into` writes every byte: when `fp.write` takes fewer bytes than offered, as a pipe, a socket or a raw file may, the rest goes in the next calls. A raw stream (`io.RawIOBase`) that returns `None` would block and raises `BlockingIOError` with the bytes already written in `characters_written`; a return of `0`, or one that is not an `int` from 1 to the bytes offered, raises `OSError` without a retry; any other destination whose `write` returns `None` is taken to have written all it was given, as objects that return nothing do. After such an error the destination may hold part of the container. For the same fields, terms, `block_size` and `codec`, both give the bytes that `to_ceexp` writes for the certificate whose `terms_sha256` is that of the terms, so `from_ceexp`, `CeexpReader` and `scripts/verify_ceexp.py` read the container as any other. Without `codec` the writer chooses as `to_ceexp` does: the Elias-gamma codec of a Lüroth or continued-fraction expansion while every term lies in its domain, and `varlen_zigzag` otherwise. When a term leaves the domain, the blocks already written are decoded and written again in `varlen_zigzag`. `.block_size`, `.codec` (of the blocks written so far) and `.term_count` (the terms received so far) report its state. Raises `ValueError` for an invalid field, `block_size` or `codec`, and for a term that an explicit `codec` cannot hold, with the message of `to_ceexp`. A term that is not an `int`, including `bool` and subclasses, raises `TypeError` when its block is encoded, in `.write` or in `.finish`. After an error, or once the container is written, every call raises `ValueError`. The writer is not thread-safe.
- `verify_ceexp_block(payload: bytes | bytearray | memoryview, block_index: int, *, expected_merkle_root: str | None = None) -> BlockVerification` — **Guarantee:** Exact.
  One-shot random-access block verification applying the exact same validation as `CeexpReader` and `from_ceexp` (without `expected_merkle_root`, verification detects accidental corruption only; pin a trusted root to detect deliberate forgery), with three distinct error classes:
  1. **Malformed format / metadata / hex digests** (bad magic, truncated envelope, envelope SHA-256 mismatch, missing or unknown header keys, unsupported `schema_version` or `codec`, invalid metadata types, missing checkpoints, or any `sha256` / `merkle_root_sha256` / `expected_merkle_root` that is not a 64-character lowercase hex string): raises `ValueError` before evaluating individual blocks.
  2. **Structural or integrity mismatch with well-formed metadata** (non-contiguous `start_index` / byte offsets, `block_size` violation, empty trailing block, block payload/digest or `min_term`/`max_term` mismatch, or internal / `expected_merkle_root` mismatch): returns `BlockVerification(ok=False, detail=...)` (including when querying an otherwise intact block).
  3. **Invalid `block_index`** (`< 0`, `>= block_count`, `bool`, or non-`int`): raises `IndexError`.
- `BlockVerification` *(frozen dataclass)* — **Guarantee:** Exact.
  Result of `CeexpReader.verify_block()` / `verify_ceexp_block()` (`ok`, `block_index`, `start_index`, `term_count`, `block_sha256`, `merkle_root_sha256`, `terms`, `detail`).
- `certify_expansion(expansion, digits, *, base: int = 10, max_terms: int | None = None, guard: int | None = None, interval_certifier=None, assume_interval_cylinders: bool = False, algorithm: str | None = None) -> ExpansionCertificate`  
  **Guarantee:** Certified *(for built-in maps or `interval_certifier`; Heuristic for custom `expansion` callables without `interval_certifier`)*.  
  Certifies an expansion prefix (accepting a built-in name such as `"engel"` / `"pierce"` / `"luroth"` / `"continued_fraction"` / `"greedy_egyptian"`, a callable, keyword-only `functools.partial` bindings whose effective `max_terms` and `guard` are faithfully extracted and conflict-checked against explicit arguments, or `expansion=None` with `interval_certifier=...`) and packages the result into an `ExpansionCertificate` (computing `terms_sha256` via chunked streaming hashing in 4,096-term batches). Strictly validates non-`bool` integer `base_digits` and `max_terms` (`TypeError` on `bool` or non-`int`). When `expansion` resolves to a built-in map, passing an explicit `algorithm` that differs from its canonical identifier raises `ValueError`.  
  Example: `cert = ceexp.certify_expansion("engel", ceexp.copeland_erdos_digits(200))`
- `certify_rational_interval(expansion, lo: Fraction | int, hi: Fraction | int, *, max_terms: int | None = None, guard: int | None = None, interval_certifier=None, assume_interval_cylinders: bool = False, algorithm: str | None = None) -> ExpansionCertificate`  
  **Guarantee:** Certified *(for built-in maps or `interval_certifier`; Heuristic for custom `expansion` callables without `interval_certifier`)*.  
  Certifies an expansion prefix directly over an exact rational interval `[lo, hi]` (`0 <= lo <= hi`), storing canonical rational bounds `[lo_num / den, hi_num / den]` (`digits=None`, `base_digits=None`) so built-in maps (including `greedy_egyptian` via exact rational recurrence and non-default `guard` settings) can be verified statelessly from JSON bounds without callbacks.
  - **Domain boundaries (uniform across all `guard` values):** Pierce is defined on the open interval $(0, 1)$, so whenever `lo <= 0` or `hi >= 1` (including `[lo, 1]` intervals such as `[Fraction(1, 2), Fraction(1, 1)]` whose upper endpoint `1` lies outside $(0, 1)$), no non-empty prefix holds across the closed interval and `certify_rational_interval("pierce", ...)` consistently returns an empty certified prefix `()` for all `guard` settings (`None`, `0`, `40`, `45`, …) without raising `ValueError`. Likewise, `luroth` returns `()` when `lo <= 0` or `hi > 1`, and `engel` / `greedy_egyptian` return `()` when `lo <= 0`.  
  - **Exact points (`lo == hi`):** the terms are those of the exact recurrence of the map. A `greedy_egyptian` point takes at most 64 terms without `max_terms`, and raises `ValueError`, naming the `max_terms` that certifies its prefix, before a term once the bits of the denominator and of the terms so far pass `max(2**23, 4 * bits(den))`. A `luroth` point without `max_terms` raises `ValueError` when its expansion is periodic, and when it has neither ended nor been found periodic within `2**21` terms (`2**31 / bits(den)` above `2**10` bits): every point whose terms repeat within the first `2**20` is found periodic. Under these bounds, which are the same on every backend, the terms and errors are those of 4.2.0.  
  Example: `cert = ceexp.certify_rational_interval("continued_fraction", Fraction(3, 7), Fraction(3, 7))`
- `certify_decimal_maps(digits: str, maps: Sequence[str] | None = None, *, base: int = 10, max_terms: int | None = None) -> dict[str, ExpansionCertificate]`  
  **Guarantee:** Certified.  
  Certifies multiple built-in maps (defaulting to all five built-in maps) over the same decimal interval `[0.digits, 0.digits + 10^-N]`, parsing `digits` into an integer and computing `base ** len(digits)` at most once and reusing the shared interval across every map. Produces bit-identical certificates and SHA-256 digests to calling `certify_expansion(m, digits, max_terms=max_terms)` individually.  
  Example: `certs = ceexp.certify_decimal_maps(ceexp.copeland_erdos_digits(500), ["engel", "pierce"])`
- `certify_batch(tasks: Sequence[tuple[str, str]], *, max_workers: int | None = None) -> list[ExpansionCertificate]`  
  **Guarantee:** Certified.  
  Certifies a batch of `(expansion, digits)` tasks and returns the certificates in the same order: in the calling process when `len(tasks) <= 1` or `max_workers == 1`, and otherwise in a `concurrent.futures.ProcessPoolExecutor` of `max_workers` processes (by default, one per logical CPU) with a picklable module-level worker. The certificates are the same either way. Where the workers start with `spawn` or `forkserver` (Windows, macOS, and Linux from Python 3.14 on), callers must guard their entry point with `if __name__ == "__main__":`.  
  Example: `certs = ceexp.certify_batch([("engel", "23571113"), ("pierce", "23571113")], max_workers=1)`
  - **Start with `max_workers=1`.** Starting a pool costs the same whatever the tasks are, 12 to 16 ms with `fork` and 100 to 190 ms with `spawn` on the machine below, so a pool pays only when the batch takes longer than that in one process: from about 25 ms with `fork`, and 250 ms with `spawn`. The table gives eight certificates, two of each of `engel`, `pierce`, `continued_fraction` and `luroth`, on an i5-10300H (4 cores, 8 threads) with `ceexp-core` and without `gmpy2`: the time in one process, and that of a pool of 2, of 4 and of the default 8 processes divided by it (`benchmarks/bench_usage_guides.py batch`).

    | Digits of each | One process | `fork`: 2, 4, 8 | `spawn`: 2, 4, 8 |
    | ---: | ---: | ---: | ---: |
    | 500 | 1.1 ms | 12.0, 12.8, 15.5 | 86, 128, 160 |
    | 4,000 | 6.3 ms | 2.56, 2.63, 2.98 | 17.6, 25.1, 32.5 |
    | 12,000 | 22.7 ms | 1.12, 1.00, 1.07 | 5.30, 5.92, 9.49 |
    | 30,000 | 73.5 ms | 0.75, 0.59, 0.59 | 2.02, 2.12, 3.12 |
    | 100,000 | 389 ms | 0.58, 0.44, 0.37 | 0.84, 0.72, 0.81 |

    Without `ceexp-core` each certificate takes longer and a pool pays from fewer digits, after the same time: eight of 12,000 digits take 72 ms in pure Python, and 0.71, 0.63 and 0.59 of that in a pool with `fork`.

  - **Add one layer of parallelism, not two.** With `ceexp-core`, the products of long integers, and the operators and analyzers over long sequences, already run on several threads. In a pool, threads inside each worker wait for the same cores and save no time: set `RAYON_NUM_THREADS=1` in the environment before the pool starts.
- `verify_certificate(cert: ExpansionCertificate, *, recompute: bool = True, strict_maximal: bool = False, expansion=None, interval_certifier=None, assume_interval_cylinders: bool = False) -> CertificateVerification`  
  **Guarantee:** Certified.  
  Independently verifies `schema_version` (`2`), interval consistency, `guarantee_level`, `guard`, `interval_sha256`, `terms_sha256`, and (when `recompute=True`) re-certifies the interval/prefix (from `digits`, `base_digits`, or directly from `[lo_num/den, hi_num/den]`, passing `cert.guard` when present) without mutating state. When all archived `cert.terms` match a strict prefix of the current engine's longer re-certified prefix, returns `ok=True, status="OK_PREFIX_CERTIFIED"` by default (`strict_maximal=False`) for archive-safe backward compatibility with older engines, or `ok=False, status="NON_MAXIMAL_PREFIX"` when `strict_maximal=True`; any differing or excess term yields `TERMS_MISMATCH`. The certificate of an exact point whose re-certification stops at the bounds above, which grow with the certificate's own terms (their bits for `greedy_egyptian`, one term more than it holds for `luroth`), gets the same statuses, with a detail that says why the count of the expansion is unknown; so does a periodic `luroth` point without `max_terms`, whose right prefixes are strict prefixes of its infinite expansion. Legacy `schema_version = 1` certificates return `ok=False, status="LEGACY_SCHEMA_V1"` with re-emission guidance instead of a confusing `HASH_MISMATCH`. Returns `CertificateVerification(ok, status, detail, expected_terms_sha256, expected_interval_sha256)` (truthy iff `ok=True`), with `status` in `{"OK", "OK_PREFIX_CERTIFIED", "NON_MAXIMAL_PREFIX", "HASH_MISMATCH", "INTERVAL_MISMATCH", "TERMS_MISMATCH", "UNSUPPORTED_ALGORITHM", "LEGACY_SCHEMA_V1"}`.  
  Example: `res = ceexp.verify_certificate(cert, strict_maximal=True)`

### Long-Term Archival & Self-Interpretability (`schema_version = 2`)

Every `schema_version = 2` JSON artifact is designed to be **self-interpretable** for long-term archival without external logs, runtime state, or knowledge of how the emitter was configured:

- **Self-contained provenance & mathematical contract (bound into `interval_sha256`):**
  - `guarantee_level`: records the exact trust basis of the certificate — `"builtin_interval_cylinder"` (unconditionally proved for the five built-in maps; re-certified statelessly from JSON bounds alone), `"custom_interval_certifier"` (proved by an explicit `interval_certifier(lo, hi, max_terms)` callback), or `"user_assumed_interval_cylinders"` (endpoint agreement on a custom `expansion` callable under the user-assumed interval-cylinder hypothesis, not independently proved for arbitrary expanders).
  - `guard`: records the extra-precision guard parameter (`int | None`, e.g. `None` for the standard `guard=40` fast path, or an explicit `guard` from `certify_*` / `functools.partial`), ensuring non-default guard configurations are preserved and re-applied identically during `verify_certificate()`.
  - `max_terms`: records the requested prefix cap (`int | None`) extracted from explicit arguments or `functools.partial` bindings, distinguishing a finite truncation from an uncapped maximal interval prefix.
  - `ceexp_version` & `engine`: record the emitting `ceexp` version and arithmetic backend (`"gmpy2"` or `"stdlib"`), while `terms_sha256` and `interval_sha256` remain engine-independent and bit-identical across backends.
- **Archive-safe prefix compatibility (`OK` vs. `OK_PREFIX_CERTIFIED` vs. `NON_MAXIMAL_PREFIX`):**
  - `OK`: `cert.terms` matches the current engine's re-certified prefix in both length and every term (`recompute=False` also returns `OK` after schema and SHA-256 verification).
  - `OK_PREFIX_CERTIFIED` (`ok=True`, default `strict_maximal=False`): all archived terms match a strict prefix of a longer prefix certified by the current engine (for example, historical `schema_version=2` 5-term `greedy_egyptian` certificates verified under an improved 6-term engine), keeping older archives valid as mathematical engines improve.
  - `NON_MAXIMAL_PREFIX` (`ok=False`, `strict_maximal=True`): same strict-prefix relation, rejected when the verifier explicitly enforces maximality against the current engine.
- **Unified guarantee phrasing across all verification states:** `CertificateVerification.detail` preserves the `guarantee_level` distinction consistently across `OK`, `OK_PREFIX_CERTIFIED`, and `NON_MAXIMAL_PREFIX`: built-in and `custom_interval_certifier` certificates state that archived terms are `"certified"` / `"mathematically certified"`, whereas `user_assumed_interval_cylinders` certificates qualify all three states as matching `"under the user-assumed interval-cylinder hypothesis (not independently proved for custom expanders)"`.

## Certified Real and Complex Numbers (`ceexp.compute`)

A lazy number is an expression: nothing is rounded until its digits are asked, and then each digit returned is proved by exact interval arithmetic.

- `NLPReal(value, *, label=None)` — **Guarantee:** Certified. A real number from an `int`, a `Fraction`, a decimal `str` or a function that gives its interval at any scale; never from a `float`. It has the operators of Python, `digits(n)`, `interval(bits)`, comparisons, `agrees_to(other, digits)` and the prefixes `cf`, `engel`, `pierce` and `luroth`. Since 4.3.0 `digits(n)`, which truncates unless told otherwise, gives `0.00…0` for a number closer to 0 than $10^{-n}$ even when its sign is not known. Example: `exp(pi * sqrt(163)).digits(20)  # '262537412640768743.99999999999925007259'`
- `NLPComplex(re, im=0)` (4.3.0, #560) — **Guarantee:** Certified. A complex number whose parts, `re` and `im`, are `NLPReal`. `digits(n)` is the pair of the digits of both, and `interval(bits)` a `ComplexInterval`. It has `conjugate()`, `norm()` ($|z|^2$), `abs(z)`, `arg()`, the arithmetic operators with every kind of number of this section, and powers with any exponent. Example: `exp(NLPComplex(0, pi) / 5).re.digits(20)  # '0.80901699437494742410'`
- `exp`, `ln`, `log(x, base)`, `sqrt`, `sin`, `cos`, `tan`, `atan` — **Guarantee:** Certified. Of an `NLPReal`, or since 4.3.0 of an `NLPComplex`, with the branches of `cmath`: on the cut, a part known to be zero counts as `+0.0`. When the precision cannot tell on which side of a cut a number lies, its digits raise `PrecisionLimitError` ([rules](complex_numbers.md#9-branches)). `nth_root(x, n)` and `zeta(s)` take real numbers only. Example: `ln(NLPComplex(-2)).im.digits(10)  # '3.1415926535'`
- `atan2(y, x)` (4.3.0, #560) — **Guarantee:** Certified. The angle of the point $(x, y)$ in $(-\pi, \pi]$, for two real numbers. Example: `atan2(-1, -1).digits(20)  # '-2.35619449019234492884'`
- `GaussianRational(re=0, im=0)` (4.3.0, #559) — **Guarantee:** Exact. A number of $\mathbb{Q}(i)$, with `+`, `-`, `*`, `/` and integer powers, `conjugate()`, `norm()` and `is_integer()`. `NLPComplex.exact_rational` returns one when both parts are known to be rational. Example: `GaussianRational(1, 2) / GaussianRational(3, -4)  # -1/5+(2/5)i`
- `ComplexInterval(re, im)` and the functions `civ_*` of `ceexp.compute.complex_ops` (4.3.0, #559) — **Guarantee:** Exact. A rectangle of two `BinInterval` at the same scale, and its sums, products, quotients, squares, roots, norms and integer powers. Each result but a power is the narrowest rectangle of its scale that holds the result at every point ([proofs](complex_numbers.md)). `civ_div` raises `ZeroDivisionError` when the divisor holds 0, and `civ_sqrt` raises `ValueError` when the rectangle has points on both sides of the negative real axis.
- `BinInterval(lo, hi, bits)` — **Guarantee:** Exact. The interval $[lo, hi] \cdot 2^{-bits}$ that `interval(bits)` returns.

## Exact Intervals, Constant Synthesis & Möbius–Teichmüller Helpers (`ceexp.intervals`)

Zero-dependency Phase 1 primitives built solely on exact Python integers and `fractions.Fraction` (`ExactInterval` and `certify_constant` are re-exported from top-level `ceexp`):

- `ExactInterval(lo: Fraction, hi: Fraction)` *(frozen dataclass)* — **Guarantee:** Exact.  
  Closed exact rational enclosure $[lo, hi]$ ($lo \le hi$; rejects `bool` and floats with `TypeError`, coerces exact `int` endpoints to `Fraction`).
  - Constructors: `ExactInterval.point(value)`, `ExactInterval.from_bounds(lo, hi)`, `ExactInterval.from_decimal_digits(digits)`.
  - Properties & predicates: `width`, `midpoint`, `is_point`, `contains(x)` (scalar `Fraction | int` or sub-interval `ExactInterval`; also `x in iv`), `overlaps(other)`, `intersect(other)`, `hull(other)`.
  - Exact outward-safe arithmetic: `+`, `-`, `*`, `/`, unary `+`/`-`/`abs`, `shift(delta)`, `reciprocal()` (raises `ZeroDivisionError` whenever $0 \in [lo, hi]$), and tight integer powers `iv ** n` (zero dependency blowup on even powers straddling $0$).
  - `.certify(expansion, *, max_terms=None, guard=None, interval_certifier=None, assume_interval_cylinders=False, algorithm=None) -> ExpansionCertificate`: delegates directly to `certify_rational_interval`.  
  Example: `ExactInterval(Fraction(2, 5), Fraction(41, 100)).certify("continued_fraction")`
- `certify_constant(expansion, term_or_bracket, *, tail_bound=None, precision_steps=None, max_terms=None, guard=None, interval_certifier=None, assume_interval_cylinders=False, algorithm=None, base=2, prime=5) -> ExpansionCertificate`  
  **Guarantee:** Certified *(for built-in maps or `interval_certifier` over proved input enclosures)*.  
  High-level adaptive precision-doubling driver certifying any real constant defined by:
  1. A built-in named constant (`str` in `BUILTIN_CONSTANTS`): `"e"` ($\sum 1/k!$ via binary splitting), `"ln2"` ($2\operatorname{artanh}(1/3)$ via binary splitting), `"pi"` (Machin formula $16\arctan(1/5) - 4\arctan(1/239)$ with alternating binary splitting), `"leonian_primes_base2"` (synonym `"prime_root_carry_base2"`, $\Lambda_2(\mathcal{P}) = \sum c_j^{(2)} 2^{-j} = \sum \{\sqrt{p_j}\} 2^{-j}$ via `certified_root_chain`), or `"teichmuller_real"` ($\Theta_{b,p} = \sum_{k=0}^\infty d_k p^{-(k+1)}$ via exact $p$-adic Hensel lift, configurable via `base` and `prime`, default `(2, 5)`).
  2. A static `ExactInterval` or `(lo, hi)` rational tuple.
  3. A user-supplied series callable `partial_sum_fn(N) -> ExactInterval | tuple[Fraction, Fraction]` (with `tail_bound=None`), or `partial_sum_fn(N) -> Fraction` paired with `tail_bound(N)` returning either a non-negative symmetric error bound $E_N \ge 0$ (`[S_N - E_N, S_N + E_N]`) or a directed interval `(tail_lo, tail_hi)` / `ExactInterval` (`[S_N + tail_lo, S_N + tail_hi]`). Automatically advances along `precision_steps` (default doubling `16, 32, ..., 4096`) until `max_terms` terms are certified or the precision budget is exhausted.  
  Example: `cert = ceexp.certify_constant("continued_fraction", "pi", max_terms=15)`
- Built-in exact bracket helpers (`ceexp.intervals`): `e_interval(n_terms=32)`, `ln2_interval(n_terms=32)`, `pi_interval(n_terms=32)`, `leonian_primes_interval(n_primes=64, *, base=2, guard_bits=96)`, `teichmuller_real_interval(base=2, prime=5, precision=64)` — **Guarantee:** Certified.
- Möbius–Teichmüller $p$-adic helpers (`ceexp.intervals`, Paper 8):
  - `mobius(n: int) -> int` — **Guarantee:** Exact. Exact Möbius function $\mu(n) \in \{-1, 0, 1\}$.
  - `mobius_residue_antisequence(b: int, n: int) -> int` — **Guarantee:** Exact. Dirichlet convolution $g_b(n) = (\mu * f_b)(n)$ for $f_b(d) = b^d \bmod d$ ($f_b(1) = 0$), satisfying $g_b(p^k) = d_{k-1}(b, p) p^{k-1}$.
  - `teichmuller_lift(b: int, p: int, precision: int) -> int` — **Guarantee:** Exact. Quadratic Hensel lift of $\omega_p(b) \bmod p^{\text{precision}}$.
  - `teichmuller_digits(b: int, p: int, count: int) -> tuple[int, ...]` — **Guarantee:** Exact. Canonical little-endian $p$-adic digits $(d_0, \dots, d_{\text{count}-1})$ of $\omega_p(b)$.
  - `is_wieferich_prime(p: int, base: int = 2) -> bool` — **Guarantee:** Exact. Exact Wieferich criterion $b^{p-1} \equiv 1 \pmod{p^2}$ (equivalently $g_b(p^2) = 0$ for $1 \le b < p$).

## Outward-Rounded Decimal Intervals & Riemann Zeta (`ceexp.zeta`)

Shared arbitrary-precision outward-rounded Decimal interval arithmetic and certified Riemann zeta enclosures (`DecimalInterval`, `decimal_zeta_interval`, and `zeta_interval` are re-exported from top-level `ceexp`):

- `DecimalInterval(lo: Decimal, hi: Decimal, prec: int)` *(frozen dataclass)* — **Guarantee:** Certified.  
  Closed `Decimal` interval $[lo, hi]$ using isolated `decimal.Context(..., rounding=ROUND_FLOOR / ROUND_CEILING)` instances without mutating global `decimal.getcontext()`.
  - Constructors: `DecimalInterval.point(value, prec=50)`, `DecimalInterval.from_int(n, prec)`, `DecimalInterval.from_fraction(fr, prec)`, `DecimalInterval.from_exact_interval(interval, prec)`.
  - Conversions & certification: `.to_exact_interval() -> ExactInterval` (lossless conversion via `Fraction(Decimal)`), `.certify(...) -> ExpansionCertificate`.
  - Operations: `+`, `-`, `*`, `/`, unary `+`/`-`/`abs`, `reciprocal()`, `sqrt()`, `root_int(q)`, and `pow_int(n)` / `** n` (bounding exact-integer shortcuts to `<= 256` bits and using fixed-precision outward-rounded binary multiplication `_pow_nonneg` for larger integer powers to avoid expensive giant `from_fraction` conversions).
  - Predicates & summaries: `width()`, `half_width()`, `midpoint()`, `overlaps(other)`, `contains(x)` (`x in iv`).
- `decimal_zeta_interval(s: int | Fraction, digits: int = 50, *, n_cut: int | None = None, m_terms: int | None = None, max_digits: int | None = 50_000) -> DecimalInterval` — **Guarantee:** Certified.  
  Computes an outward-rounded `DecimalInterval` enclosing $\zeta(s)$ for any rational $s \neq 1$ with `width() <= 10^-digits` (exact Bernoulli identities for $s \le 0$, direct finite truncation with integral tail bounds for large $s > 1$, and Euler–Maclaurin summation with SPF prime-power reuse and rigorously bracketed remainder otherwise).
- `zeta_interval(s: int | Fraction, digits: int = 50, *, n_cut: int | None = None, m_terms: int | None = None, max_digits: int | None = 50_000) -> ExactInterval` — **Guarantee:** Certified.  
  Returns a certified exact rational `ExactInterval` enclosing $\zeta(s)$ (`width <= 10^-digits`), directly composable with `ExactInterval` arithmetic and `ceexp.certify_rational_interval`.  
  Example: `ceexp.zeta_interval(3, digits=100).certify("continued_fraction")`
- `max_digits` (both functions): resource guard, not part of the certificate. Inputs whose estimated result magnitude or working precision exceeds `max_digits` decimal digits (for example $s = -10^6/3$, or `digits > max_digits`) raise `ValueError` immediately instead of hanging; pass a larger value or `None` to disable. The estimate itself uses floating-point Stirling bounds and is **Heuristic**, but it only decides whether to refuse a computation; every returned enclosure remains **Certified**.

## Algebraic Root Isolation & Certification (`ceexp.algebraic`)

Zero-dependency exact univariate polynomial engine over $\mathbb{Z}[x]$ (`IntPolynomial`, `AlgebraicCertification`, and `certify_algebraic` are re-exported from top-level `ceexp`):

- `IntPolynomial(coeffs: Sequence[int])` — **Guarantee:** Exact. Immutable integer polynomial $P(x) = \sum_{i=0}^d c_i x^i$ in ascending power order (`IntPolynomial.from_descending` for descending order), supporting exact `+`, `-`, `*`, Horner `eval`/`sign_at`, `derivative`, `content`, `primitive_part`, sign-preserving `pseudo_rem`, `exact_div`, `gcd`, `square_free_part`, and `cauchy_bound`.
- `sturm_sequence`, `count_real_roots`, `isolate_roots`, `refine_root` — **Guarantee:** Exact. Sturm-chain real-root counting, automatic isolating intervals, and exact rational sign-bisection refinement.
- `certify_algebraic(poly, lo=None, hi=None, *, expansion="continued_fraction", max_terms=None, target_terms=None, precision_bits=None, tol=None, root_index=None, guard=None, verify_unique=True, max_bisection_steps=16384) -> AlgebraicCertification` — **Guarantee:** Certified. Isolates (automatically via Sturm or within `[lo, hi]`) and refines a real algebraic root to produce an `AlgebraicCertification(polynomial, lo, hi, certificate, exact_rational, bisection_steps)` wrapping a verified `ExpansionCertificate`.  
  Example: `ceexp.certify_algebraic([-1, 2, 1], 0, 1, expansion="continued_fraction", max_terms=10)`

## Generalized Oppenheim Expansions (`ceexp.oppenheim`)

Unified exact point and interval-certified engine for generalized Oppenheim maps $x_{k+1} = (a_k x_k - 1) h(a_k)/g(a_k)$ with $0 < h(a)/g(a) \le a - 1$ (`OppenheimScheme` and `certify_oppenheim` are re-exported from top-level `ceexp`):

- `OppenheimScheme(name: str, h, g=_const_one, unit_term: int = 1)` — **Guarantee:** Exact *(parameterization)* / Certified *(`.interval_certifier()`)*. Presets: `ENGEL`, `LUROTH`, `SYLVESTER` (greedy Egyptian), and `CANTOR_PRODUCT` ($h(a)=1, g(a)=a+1$).
- `oppenheim_expansion(n, d, scheme=ENGEL, ...)` / `oppenheim_interval_certifier(lo, hi, max_terms=None, *, scheme=ENGEL)` / `make_oppenheim_certifier(scheme)` / `reconstruct_oppenheim(terms, scheme=ENGEL)` — **Guarantee:** Certified *(for `oppenheim_interval_certifier` and `make_oppenheim_certifier`)* / Exact *(`reconstruct_oppenheim`)*.
- `certify_oppenheim(lo, hi=None, scheme=ENGEL, *, max_terms=None, algorithm=None) -> ExpansionCertificate` — **Guarantee:** Certified (`custom_interval_certifier`). Packages an Oppenheim interval proof into a portable `ExpansionCertificate` verifiable with `verify_certificate(cert, interval_certifier=scheme.interval_certifier())`.  
  Example: `ceexp.certify_oppenheim(Fraction(3, 7), scheme=SYLVESTER, max_terms=4)`

## Verification & Reconstruction (`ceexp.verify`)

- `verify_bfile(path: Path, expansion, digits: str, expected_offset: int | None = None) -> BFileVerification`  
  **Guarantee:** Certified.  
  Verifies an OEIS b-file against `certified_interval`, requiring exactly 2 integer columns per data line and consecutive indices starting at `expected_offset` (defaults to `0` for `continued_fraction` / `functools.partial(continued_fraction, ...)`, `1` otherwise; custom `@functools.wraps` decorators should pass `expected_offset` explicitly), returning `status` in `{"OK", "PARTIAL", "MISMATCH", "INDEX_ERROR", "EMPTY"}` (`ok=True` only when all terms are certified). Handles arbitrary-size integers (>4300 digits).  
  Example: `res = verify_bfile(Path("b_engel.txt"), ceexp.engel, "23571113")`
- `verify_integer_bfile(path: Path, term: Callable[[int], int] | Sequence[int], offset: int = 1) -> BFileVerification` (4.2.0, #449)  
  **Guarantee:** Exact.  
  Verifies an OEIS b-file of an integer sequence against exact reference terms: `term` is a callable of the index `n` (called once per row, in order) or the terms from `offset` on. The indices must be consecutive from `offset`; `status` is in `{"OK", "PARTIAL", "MISMATCH", "INDEX_ERROR", "EMPTY"}`, `"PARTIAL"` when a sequence of reference terms is shorter than the b-file.  
  Example: `res = verify_integer_bfile(Path("b_mmax2.txt"), [9, 21, 49], offset=3)`
- `parse_bfile(path: Path) -> list[tuple[int, int]]`  
  **Guarantee:** Exact.  
  Example: `rows = parse_bfile(Path("b_engel.txt"))`
- `reconstruct(terms: list[int], alternating: bool, n_digits: int) -> str`  
  **Guarantee:** Certified *(outward integer Horner bounds with exact `Fraction` fallback)*.  
  Engel (`alternating=False`) / Pierce (`alternating=True`) Horner reconstruction of leading fractional digits.  
  Example: `reconstruct([5, 6, 40], alternating=False, n_digits=6)`
- `reconstruct_luroth(terms: list[int], n_digits: int) -> str`  
  **Guarantee:** Certified *(outward integer Horner bounds with exact `Fraction` fallback)*.  
  Example: `reconstruct_luroth([2, 2, 2], n_digits=4)  # "8750"`
- `engel_decimal(digits: str, count: int)` / `pierce_decimal(digits: str, count: int)`  
  **Guarantee:** Heuristic *(isolated `decimal.localcontext()` with fixed precision `len(digits) + 60`)*.  
  Example: `engel_decimal("23571113", 3)`

## Constants & Digit Utilities (`ceexp.constant`)

- `copeland_erdos_digits(n_digits: int) -> str` — **Guarantee:** Exact. Segmented odd-only `bytearray` sieve yielding primes incrementally and stopping immediately at `n_digits`. Example: `ceexp.copeland_erdos_digits(10)`
- `champernowne_digits(n_digits: int, base: int = 10) -> list[int]` — **Guarantee:** Exact. Example: `ceexp.champernowne_digits(10, base=2)`
- `concatenation_digits(n_digits: int, base: int = 10) -> list[int]` — **Guarantee:** Exact. Segmented odd-only prime sieve in arbitrary `base >= 2`. Example: `ceexp.concatenation_digits(10, base=2)`
- `digits_in_base(n: int, base: int = 10) -> list[int]` — **Guarantee:** Exact. Validated `n >= 1`, `base >= 2`. Example: `ceexp.digits_in_base(13, base=2)`
- `cumulative_digit_counts(primes: list[int], base: int = 10) -> list[int]` — **Guarantee:** Exact. Computes `d(n)` (OEIS A068670 for base 10). Example: `ceexp.cumulative_digit_counts([2, 3, 5])`
- `first_primes(count: int) -> list[int]` — **Guarantee:** Exact. Single-pass Rosser–Schoenfeld sieve. Example: `ceexp.first_primes(5)`
- `primes_up_to(limit: int) -> list[int]` — **Guarantee:** Exact. Sieve of Eratosthenes. Example: `ceexp.primes_up_to(20)`
- `primes_up_to_buffer(limit: int) -> memoryview` — **Guarantee:** Exact. The primes of `primes_up_to`, in the same order, as a read-only `memoryview` of format `"Q"`: unsigned 64-bit integers in the native byte order, 8 bytes per prime and no `int` per prime until one is read. With `ceexp-core` the view is over the buffer that the Rust sieve fills, with no copy; `numpy.frombuffer(view, dtype=numpy.uint64)` reads it with no copy either. Not picklable: `array("Q", view)` or `view.tolist()` gives an object that is. `ceexp.operators.rad_sequence_buffer(seq)` returns the radicals of `rad_sequence(seq)` in the same form, with the errors of `array("Q", rad_sequence(seq))` (4.2.0, #439); `docs/readers_and_buffers.md` shows how to count, slice and sum such views without a list, and when a list is faster. Example: `ceexp.primes_up_to_buffer(20).tolist()`
- `int_from_base_digits(digits: Sequence[int], base: int) -> int` — **Guarantee:** Exact. Divide-and-conquer base-`b` to `int`. Example: `ceexp.int_from_base_digits([1, 0, 1], 2)`
- `int_from_digits(digits: str) -> int` / `int_to_digits(n: int) -> str` — **Guarantee:** Exact. Thread-safe divide-and-conquer conversions, for integers of any length, without mutating global limits. The positional operators `format_in_base`, `concat_digits`, `pad_const`, `pad_linear` and `pad_func` of `ceexp.operators` differ on purpose: in base 10 they write each term with `str(int)`, so a term with more digits than `sys.get_int_max_str_digits()` (4,300 unless changed) raises `ValueError`. Write such terms with `int_to_digits` and join the texts ([Case 6 of the tutorial](tutorial.md)); the operators have no limit in the other bases. Example: `ceexp.int_to_digits(ceexp.int_from_digits("2357") ** 2)  # "5555449"`
- `ceexp.constant.unlimited_int_digits()` — **Deprecated** context manager kept for 1.x compatibility (not re-exported at top level). **Guarantee:** Exact *(performs no arithmetic)*. It is the only `ceexp` entry point that changes the process-global int/str limit: it emits `DeprecationWarning`, calls `sys.set_int_max_str_digits(0)` inside the `with` block and restores the previous limit on exit, also on exceptions. Not thread-safe; no library code path calls it. Use `int_from_digits` / `int_to_digits` instead.

## Formal Laurent Branching Engine (`ceexp.laurent`)

Exact rational arithmetic in $\mathbb{Q}((t))$ ($t = 1/b$) implementing the constructive quasipolynomial–jump/run dichotomy and order-$0$ collapse engine for any integer concatenation $F(t) = \sum_{n \ge 1} u_n t^n$:

- `formal_pierce_tree(coeffs, steps, *, max_branches=4096, exact=False) -> list[LaurentBranch]`  
  **Guarantee:** Exact.  
  Computes all congruence branches $b \equiv r \pmod{M_k}$, integer-valued polynomials, degrees, and boundary constants $\gamma_j$ for the Pierce expansion. Raises `ValueError` when `coeffs` has too few terms for `steps`, and on indeterminate vanishing boundaries unless `exact=True` (exact finite polynomial).  
  Example: `ceexp.formal_pierce_tree([2, 3, 5, 7, 11], steps=2)`
- `formal_engel_tree(coeffs, steps, *, max_branches=4096, exact=False) -> list[LaurentBranch]`  
  **Guarantee:** Exact.  
  Same formal branching engine for the Engel expansion.  
  Example: `ceexp.formal_engel_tree([2, 3, 5, 7, 11], steps=2)`
- `formal_luroth_tree(coeffs, steps, *, max_branches=4096, exact=False) -> list[LaurentBranch]`  
  **Guarantee:** Exact.  
  Same formal branching engine for the Lüroth expansion (tracking order-$0$ collapse and lifts back to positive order).  
  Example: `ceexp.formal_luroth_tree([2, 3, 5, 7, 11], steps=2)`
- `formal_rational_tree(num, den, expansion, steps, *, max_branches=4096) -> list[LaurentBranch]`  
  **Guarantee:** Certified.  
  Algebraically certifies formal termination (`branch.terminated=True`) in $\mathbb{Q}(t)$ for an exact rational generating function $N(t)/D(t)$ without constant term (`num[0]` must be 0), with automatic precision doubling.  
  Example: `ceexp.formal_rational_tree([0, 1], [1, -1], "pierce", steps=3)`
- `trace_formal_branch(coeffs, expansion, steps, *, residue=0, exact=False) -> list[FormalStep]`  
  **Guarantee:** Exact.  
  Traces a single congruence trajectory $b \equiv \text{residue} \pmod{M_k}$ to arbitrary depth without branch explosion.  
  Example: `ceexp.trace_formal_branch([2, 3, 5, 7, 11], "pierce", steps=2, residue=0)`
- `eval_poly(coeffs, base) -> Fraction` / `LaurentBranch.evaluate(base) -> list[int]`  
  **Guarantee:** Exact.  
  Evaluates branch polynomials exactly at a matching base.  
  Example: `ceexp.eval_poly([Fraction(1, 2), Fraction(1, 2)], 3)`
- `LaurentBranch` fields: `modulus`, `residue`, `polynomials`, `degrees`, `gammas`, `terminated`, `termination_step`, `next_order`.
- `FormalStep` fields: `step`, `degree`, `polynomial`, `leading_coeff`, `gamma`, `boundary_hit`, `tail_order`, `tail_leading`, `modulus_bound`, `terminated`.

## Block-wise Series & Residues (`ceexp.series`, `ceexp.residue`)

- `BLOCK_RULES`: `("prime", "digit", "mod_base", "digital_root")`
- `CARRY_MODES`: `("ceil", "signed", "none")`
- `blocks(primes: list[int], rule: str, base: int = 10) -> list[tuple[int, int]]` — **Guarantee:** Exact. Example: `ceexp.blocks([2, 3, 5], "prime", 10)`
- `blockwise_series(blks: list[tuple[int, int]], base: int = 10, carry: str = "ceil") -> list[SeriesTerm]` — **Guarantee:** Exact *(exact integer denominators and lazy `u_exact: Fraction`; `u` is a 9-digit `float` summary)*. Example: `ceexp.blockwise_series([(2, 1), (3, 1)], base=10)`
- `prime_blockwise_series(n_primes: int, rule: str = "prime", base: int = 10, carry: str = "ceil") -> list[SeriesTerm]` (`nico_leon_series` kept as backwards-compatible alias) — **Guarantee:** Exact *(exact denominators and lazy `u_exact: Fraction`; `u` is a `float` summary)*. Example: `ceexp.prime_blockwise_series(5, rule="prime")`
- `residues(n_terms: int, base: int = 10) -> tuple[list[int], list[int], list[int]]` — **Guarantee:** Exact. Example: `ceexp.residues(5, base=10)`
- `multiplicative_order(a: int, p: int) -> int` — **Guarantee:** Exact *(Pollard's rho factorization of `p - 1`; primality deterministic below $2^{64}$, BPSW probable prime above $2^{64}$)*. Example: `ceexp.multiplicative_order(10, 7)  # 6`
- `legendre(a: int, p: int) -> int` — **Guarantee:** Exact *(primality deterministic below $2^{64}$, BPSW probable prime above $2^{64}$)*. Example: `ceexp.legendre(10, 7)`
- `ten_is_square_mod(p: int) -> bool` — **Guarantee:** Exact *(for primes $p \neq 2, 5$, checks mod-40 criterion)*. Example: `ceexp.ten_is_square_mod(13)`
- `rounding_identity_holds(p: int, d: int) -> bool` — **Guarantee:** Exact. Example: `ceexp.rounding_identity_holds(7, 6)`

## Base-$b$ Irreducibles and Hereditary Trees (`ceexp.generators.rings`)

The irreducibles of the localized ring $\mathbb{Z}[1/b]$ and of the finite-precision base-$b$ levels of Papers 16, 18 and 22 to 24. Below 1, a level-$k$ numerator $m < b^k$ is irreducible, in $D_k^{(b)}$, when $m b^k$ has no divisor strictly between $m$ and $b^k$; above 1, a numerator $m > b^k$ that $b$ does not divide is a super-unit irreducible, in $M_k^{(b)}$, when $m b^k$ has no divisor strictly between $b^k$ and $m$. The quotients $m / b^k$ of both, with $b \nmid m$, form the graded irreducibles $\mathcal{N}_k^{(b)}$ of degree $k$ (Paper 23). Every function gives the same integers on every backend.

- `iter_z_inv_b_primes(base: int = 10, *, limit: int | None = None) -> Iterator[int]` and `iter_z_inv_b_semiprimes(...)` — **Guarantee:** Exact. The primes and semiprimes coprime to `base`. Example: `list(iter_z_inv_b_primes(10, limit=20))  # [3, 7, 11, 13, 17, 19]`
- `decimal_level_irreducibles(k: int, *, base: int = 10) -> list[int]` and `decimal_cross_level_uncovered(k: int, *, base: int = 10) -> list[int]` — **Guarantee:** Exact. $D_k^{(b)}$, and the numerators of level $k$ that no product of two lower levels reaches. Example: `decimal_level_irreducibles(1)  # [5, 6, 7, 8, 9]`
- `decimal_super_unit_irreducibles(k: int, *, base: int = 10, limit: int | None = None, coprime: bool = False) -> list[int]` (4.2.0, #446) — **Guarantee:** Exact. $M_k^{(b)}$ between $b^k$ and `limit`, which defaults to the wall $\lfloor W_k(b)\, b^k \rfloor$: above it only the primes remain (Paper 23, Theorem 2.1). `coprime=True` keeps the numerators coprime to `base`, $M_k^{(b),\times}$. Pure Python: a sieve of smallest prime factors up to `limit`, and, for each composite, the divisors of $b^k$ next to its own. Example: `decimal_super_unit_irreducibles(1)  # [11, 12, 13, 14, 15, 16, 17, 19, 23, 25]`
- `super_unit_wall(k: int, *, base: int = 10) -> Fraction` (4.2.0, #446) — **Guarantee:** Exact. $W_k(b)$, the largest ratio of consecutive divisors of $b^k$, from its closed form $\max_i p_i / (p_1^{E_1} \cdots p_{i-1}^{E_{i-1}})$ over $b^k = \prod_i p_i^{E_i}$. Example: `super_unit_wall(1)  # Fraction(5, 2)`
- `certify_prime_purity_thresholds(base: int) -> PrimePurityCertificate` (4.2.0, #446) — **Guarantee:** Exact *(certified over every prime: a finite prefix and one $p_1$-scaling window, Paper 23, Proposition 4.3)*. $\theta^*(b) = \min p / \operatorname{next}(p)$ and $\Theta^*(b) = \max p / \operatorname{prev}(p)$ over the primes $p \nmid b$, with $\operatorname{next}$ and $\operatorname{prev}$ the $b$-smooth integers around $p$, for a base with two or more distinct prime factors (a prime power raises `ValueError`). The frozen dataclass `PrimePurityCertificate` holds both thresholds, their witnesses `(p, neighbour)` and their windows; `verify()` checks the witnesses, the prefix and the window of each side from scratch, and answers `False`, without raising, when a field does not have its declared type (an `int` base of at least 2 and `int` windows, `Fraction` thresholds, witnesses that are tuples of two positive `int`), numerically equal floats and booleans included (4.2.1, #510). Example: `certify_prime_purity_thresholds(10)  # theta* = 11/16, Theta* = 3/2, both with window 16`
- `hereditary_irreducible_tree(k: int, *, base: int = 10, nonzero: bool = False, root: int | None = None) -> list[int]` (4.2.0, #446) — **Guarantee:** Exact. $T_k^{(b)}$ (Paper 24): the numerators whose every prefix of $j$ digits lies in $D_j^{(b)}$. `nonzero=True` drops the nodes with a digit 0, and `root` keeps the subtree below one node. Built one level at a time with a test per child: a sieve of smallest prime factors below $2^{22}$, Pollard's rho above. Example: `len(hereditary_irreducible_tree(6, nonzero=True))  # 37155`

## Experimental Modular Residues & Vectorial Lattices (`ceexp.experimental.modular_residues`)

Rational and algebraic primitives from Papers 7–8 (including the Papers 6×7 discriminant bridge). All canonical non-eponymous symbols live in `ceexp.experimental.modular_residues` (the pre-release `ceexp.nicolian` shim and `*_nicolian` aliases were removed prior to `v1.6.0`):

- `modular_residue_operator(b: int, n: int) -> Fraction` — **Guarantee:** Exact. Standard residue operator $N_b(n) = (b^n \bmod n) / n$. Example: `modular_residue_operator(2, 7)`
- `inverse_modular_residue(b: int, n: int) -> Fraction` — **Guarantee:** Exact. Inverse operator $N_b^{(-1)}(n) = ((b^{-1})^n \bmod n) / n$ for $\gcd(b, n) = 1$. Example: `inverse_modular_residue(2, 7)`
- `kth_power_modular_residue(b: int, k: int, n: int) -> Fraction` — **Guarantee:** Exact. $k$-th power operator $N_b^{[k]}(n) = (b^{n^k} \bmod n) / n$. Example: `kth_power_modular_residue(2, 2, 7)`
- `half_modular_residue(b: int, n: int) -> Fraction` — **Guarantee:** Exact. Half-order operator $N_b^{(1/2)}(n) = (b^{\lfloor n/2 \rfloor} \bmod n) / n$. Example: `half_modular_residue(2, 7)`
- `fractional_modular_residue(b: int, x: int, n: int) -> Fraction` — **Guarantee:** Exact. Fractional operator $N_b^{(1/x)}(n) = (b^{\lfloor (n-1)/x \rfloor} \bmod n) / n$. Example: `fractional_modular_residue(2, 3, 7)`
- `partial_modular_residue(bases: Sequence[int], n: int, *, active_axes: Sequence[int] | None = None, mode: str = "standard", k: int = 1, x: int = 2) -> tuple[Fraction, ...]` — **Guarantee:** Exact. Evaluates vectorial (`active_axes=None`) or partial (`active_axes` subset of axes) operators in $[0, 1)^d$ across any of the five modes. Example: `partial_modular_residue((2, 3), 7, mode="half")`
- `fractional_linear_residue(p: int, base: int = 2, alpha: int | Fraction | float = Fraction(1, 2)) -> Fraction` — **Guarantee:** Exact *(for `int` / `Fraction`)* / Heuristic *(for `float`)*. Evaluates $(b^{\lfloor (p-1)\alpha \rfloor} \bmod p) / p$. Example: `fractional_linear_residue(11, 2, Fraction(1, 5))`
- `power_residue(n: int, base: int = 2, alpha: int | Fraction | float = Fraction(3, 2)) -> Fraction` — **Guarantee:** Exact *(via `_iroot(n**num, den)` for `int` / `Fraction`)* / Heuristic *(for `float`)*. Evaluates $(b^{\lfloor n^\alpha \rfloor} \bmod n) / n$. Example: `power_residue(11, 2, Fraction(3, 2))`
- `bivariate_residue(p: int, b1: int = 2, b2: int = 3, alpha: int | Fraction | float = Fraction(1, 2), beta: int | Fraction | float = Fraction(1, 2)) -> Fraction` — **Guarantee:** Exact *(for `int` / `Fraction`)* / Heuristic *(for `float`)*. 2D bivariate operator $((b_1^{e_1} b_2^{e_2}) \bmod p) / p$. Example: `bivariate_residue(11, 2, 4, Fraction(1, 5), Fraction(2, 5))`
- `matrix_residue_gl2(matrix: tuple[int, int, int, int], p: int, alpha: int | Fraction | float = Fraction(1, 2), *, use_p_plus_1: bool = False) -> dict[str, object]` — **Guarantee:** Exact *(for `int` / `Fraction`)* / Heuristic *(for `float`)*. Matrix binary exponentiation in $\mathrm{GL}_2(\mathbb{Z}/p\mathbb{Z})$. Example: `matrix_residue_gl2((1, 1, 1, 0), 11, Fraction(1))`
- `iterated_inverse_residue(p: int, base: int = 2, steps: int = 5) -> list[Fraction]` — **Guarantee:** Exact. Iterated orbit of `inverse_modular_residue(base, cur)` advancing `cur = r_k.numerator`. Example: `iterated_inverse_residue(73, base=2, steps=5)`
- `is_full_product_lattice(bases: Sequence[int]) -> bool` — **Guarantee:** Exact. Theorem 5(c) iff criterion $\Lambda_{\mathbf{b}} = \prod_i \Lambda_{b_i} \iff \gcd(b_i, b_j) \in \{1, 2\}$ for all $i < j$. Example: `ceexp.is_full_product_lattice([2, 3, 5])`
- `hypercube_corner_rank(bases: Sequence[int]) -> tuple[int, frozenset[tuple[int, ...]]]` — **Guarantee:** Exact. $\mathbb{F}_2$-rank $r$ of `bases` in $\mathbb{Q}^\times / (\mathbb{Q}^\times)^2$ and exact $2^r$-element allowed corner subspace $W_{\mathbf{b}} \le \mathbb{F}_2^d$. Example: `ceexp.hypercube_corner_rank([2, 3, 6])`
- `discriminant_bridge(C: int, p: int) -> DiscriminantBridgeResult` — **Guarantee:** Exact. Bridges quadratic unit $t + t^{-1} = C$ ($\Delta = C^2 - 4$) and $N_\Delta^{(1/2)}(p)$, returning `half_modular_residue_value`, split/inert regime, Dickson trace $D_{p - (\Delta/p)}(C, 1) \bmod p$, and exact $\mathbb{F}_{p^2}^\times$ verification. Example: `ceexp.discriminant_bridge(3, 7)`
- `legendre_bitstream(b: int, n_primes: int) -> tuple[int, int]` — **Guarantee:** Exact. Fast residue-table / Euler Legendre bit-stream generator for $L_b$. Example: `ceexp.legendre_bitstream(2, 16)`
- `certify_legendre_constant(b: int, n_primes: int, algorithm: str = "continued_fraction", *, max_terms: int | None = None) -> ExpansionCertificate` — **Guarantee:** Certified. One-call `ceexp` certification of the half-order Legendre constant $L_b$. Example: `ceexp.certify_legendre_constant(2, 32)`

## Experimental Quadratic Units & Certified Root Chains (`ceexp.experimental.rootchains`, shim `ceexp.rootchains`)

Quadratic-field and interval-certified carry/remainder chain primitives from Paper 6:

- `quadratic_unit_expansions(C: int, steps: int = 8) -> QuadraticUnitExpansions` — **Guarantee:** Exact. Exact $\mathbb{Q}(\sqrt{C^2 - 4})$ prefixes of all five classical maps (`continued_fraction`, `engel`, `pierce`, `luroth`, `greedy_egyptian`) for $t^2 - Ct + 1 = 0$ ($C \ge 3$), plus Engel traces $C_{k+1} = C_k^2 - 2$ and Pierce traces $D_{k+1} = D_k^3 - 3D_k$. Example: `ceexp.quadratic_unit_expansions(3, steps=4)`
- `quad_rational_interval(A: int, B: int, C: int, D: int, *, prec_bits: int = 256) -> tuple[Fraction, Fraction]` — **Guarantee:** Certified. Exact rational interval `[lo, hi]` bracketing $(A + B\sqrt{D})/C$. Example: `ceexp.quad_rational_interval(3, -1, 2, 5, prec_bits=128)`
- `certified_root_chain(values: Sequence[int], base: int = 2, *, model: str = "B", guard_bits: int = 96, max_lag: int = 3, root_order: int = 2) -> RootChainResult` and `nth_root_chain(values, m=3, ...)` — **Guarantee:** Certified *(carries are 0-ambiguity interval-certified; remainder and discrepancy outputs are quantized IEEE-754 `float` diagnostics)*. Shrinking-precision interval-certified Model A (`base=1`) and Model B (`base >= 2`) $m$-th root carry chains. Example: `ceexp.certified_root_chain([2, 3, 5, 7], base=2)`
- `lucas_sequence(n: int) -> list[int]` — **Guarantee:** Exact. Exact Lucas numbers $L_0 = 2, L_1 = 1, L_k = L_{k-1} + L_{k-2}$. Example: `lucas_sequence(6)  # [2, 1, 3, 4, 7, 11]`
- `fibonacci_triple_residual(n: int, *, prec_bits: int = 256) -> FibonacciTripleResidual` — **Guarantee:** Certified *(exact `Fraction` interval bounds `lower_bound <= Delta_n <= upper_bound` via cancellation-free Cassini double-rationalization; `asymptotic_prediction` / `relative_error` use arbitrary-exponent `Decimal`)*. Evaluates $\sqrt{F_{n+4}} - \sqrt{F_{n+2}} - \sqrt{F_n}$ without float rounding loss or overflow. Example: `ceexp.fibonacci_triple_residual(10, prec_bits=256)`

## Experimental Compact Batches of Exact Rationals (`ceexp.experimental.batch`)

`ScaledRationalBatch` (4.2.0, #445) keeps exact rationals as the numerators of one common positive `scale`, packed as signed 64-bit integers in an `array('q')`: 8 bytes a row (8.00 B at a million rows, the header included), where a list of `Fraction` takes about 120 and a list of the numerators about 40. A value that is not a multiple of `1/scale`, or whose numerator leaves 64 bits, is an *exception*, kept exactly beside the array, as a `Fraction` with its row in a second `array('q')` (about 100 bytes each in the mix of the benchmark: 8.97 B a row with 1 % of them, 17.90 B with 10 %). It holds rationals only: `int`, `Fraction`, or an `NLPReal` known to be rational; a `float`, a `bool` or another real raises `TypeError`. It keeps no labels, and only grows. Reductions run on the packed integers with one quotient by the scale at the end; the window reductions return batches, so their results stay packed too. In pure Python (there is no native traversal yet) a `list` of the numerators with the same rules is 1.07 to 2.9 times faster on every reduction, for three to five times the memory; against a list of `Fraction` the batch is 7.7 to 41 times faster on sums and 6.2 to 16 times on extremes, and 10 times on windows without exceptions, while windows that hold values past 64 bits stay `Fraction` objects, gain nothing, and peak at 1.2 times the memory of the list (`benchmarks/results/scaled_rational_batch_x86_64.md`).

- `ScaledRationalBatch(scale: int, values: Iterable[int | Fraction | NLPReal] = ())` and `ScaledRationalBatch.from_numerators(scale, numerators: Iterable[int])` — **Guarantee:** Exact. The batch of `values`, or of the values `n / scale` for already scaled integers (one pass of `array` when they fit in 64 bits). `from_numerators` packs a list, a tuple or an `array('q')` whole, fills an array of the exact length of a `range` inside 64 bits, and reads any other iterable 1,024 numerators at a time, with the batch and the errors of a list of them: a million rows from a `range` or a generator peak at 7.7 and 8.0 MiB traced instead of 45.8 and 46.2. The array of a `range` keeps 8.00 bytes a row, as before; that of any other iterable grows as `extend` grows it, by about 1/16: 8.28 bytes a row at a million rows, at most 8.54 (#512). `len(batch)`, `batch[i]` (a `Fraction`), `batch[a:b:c]` (a batch) and iteration (`Fraction` values) give every value back exactly. Example: `batch = ScaledRationalBatch(10**6, [Fraction(12345, 10**6), Fraction(1, 3)])`
- `scale`, `exception_count`, `append(value)`, `extend(values)` — **Guarantee:** Exact. The common denominator, the number of exceptions, and the only ways to change a batch.
- `sum() -> Fraction` and `mean() -> Fraction` — **Guarantee:** Exact. One sum of the packed integers, one quotient by the scale, and the exceptions; `mean` raises `ValueError` on an empty batch.
- `maximum() -> tuple[Fraction, list[int]]` and `minimum()` — **Guarantee:** Exact. The extreme value and every index that holds it, in increasing order: ties are exact, where `float64` values of `0.1 + 0.2` and `0.3` differ.
- `window_sums(width: int) -> ScaledRationalBatch` and `window_means(width)` — **Guarantee:** Exact. The sums of the `len - width + 1` windows of `width` consecutive rows, and their means at `width` times the scale of the sums (the same numerators, no quotient). The scale of the sums is that of the batch, or, when every exception and every row is a numerator within 64 bits of the least common multiple of the scale and of the denominators of the exceptions (a few thirds among decimals), that multiple, so that no window is an exception. Otherwise a window that holds an exception, or whose numerator leaves 64 bits, is an exception of the result. Example: `batch.window_means(2).maximum()  # (Fraction(207407, 1200000), [0])`

`benchmarks/demo_million_measurements.py` processes a million readings of six decimal places with exact corrections: the exact mean as a continued-fraction certificate in a `.ceexp` container, checked by `from_ceexp` and by `scripts/verify_ceexp.py`; the window means, their largest value with an exact tie that `float64` misses, and their rounding to six places with ties to even.

## Internal Backend Utilities (`ceexp._backend`)

Three backends return bit-for-bit identical results: the optional Rust kernels of `ceexp-core` (`rust`, installed with `pip install "ceexp[rust]"`, [ADR-0004](adrs/0004-nucleo-rust-opcional-ceexp-core.md), contract in [`native/contract.md`](native/contract.md)), the optional `gmpy2` arithmetic (`gmpy2`) and the pure-Python reference (`stdlib`). `auto`, the default, uses every accelerator that is installed. The environment variable `CEEXP_BACKEND=auto|rust|gmpy2|stdlib`, read once at import, sets the process default; asking for an unavailable backend makes the import fail with `ImportError`, while a missing, broken or incompatible `ceexp-core` never breaks `auto`.

Install both accelerators for certificates of thousands of digits (`pip install "ceexp[rust,fast]"`): the decimal text of a certificate is read by `gmpy2` where it is installed, and otherwise in Python, even with `ceexp-core`. With `ceexp-core` and without `gmpy2`, `certify_expansion` takes 1.09 to 1.24 times as long at 4,300 digits and 1.43 to 2.16 at 100,000, depending on the map ([measured in 4.2.1](../benchmarks/results/evidence_v4.2.1_x86_64_aarch64.md), section 5).

- `ceexp._backend.force_backend(name: str) -> Iterator[None]` *(context manager)*  
  **Guarantee:** Testing/benchmarking utility.  
  Runs the block on `name` (`"auto"`, `"rust"`, `"gmpy2"` or `"stdlib"`). `"rust"` uses the Rust kernels where they exist and the best remaining backend elsewhere, `"gmpy2"` turns the Rust kernels off and `"stdlib"` turns both accelerators off. Raises `ValueError` for an unknown name and `RuntimeError` when the accelerator is not available. The Rust-or-Python choice lives in a `ContextVar`, so it is local to the calling thread or asyncio task; `"stdlib"` also disables `gmpy2` as `force_stdlib()` does.  
  Example: `with ceexp._backend.force_backend("rust"): digits = ceexp.copeland_erdos_digits(10**6)`
- `ceexp._backend.current_backend() -> str`, `available_backends() -> tuple[str, ...]`, `native()`, `HAS_RUST`, `RUST_UNAVAILABLE_REASON`  
  **Guarantee:** Testing/benchmarking utilities. The backend requested in the current context; the installed backends, fastest first; the loaded `ceexp_core` module when the current context may use it (else `None`); whether `ceexp-core` loaded; and why it did not.
- `ceexp._backend.force_stdlib() -> Iterator[None]` *(context manager)*  
  **Guarantee:** Testing/benchmarking utility.  
  Equivalent to `force_backend("stdlib")`: inside the `with` block `ceexp` runs exclusively on the pure-Python `stdlib` path, with the Rust kernels off and the optional `gmpy2` arithmetic backend disabled (`_backend.gmpy2 = None`, `_backend.HAS_GMPY2 = False`, and `ceexp.expansions.gmpy2 = None`), restoring the prior backend state in `finally`. **Warning — not thread-safe:** because `force_stdlib()` mutates module-level global variables, it must never be used concurrently across multiple threads or interleaved with multithreaded execution; restrict usage to single-threaded tests and benchmarks.  
  Example: `with ceexp._backend.force_stdlib(): terms = ceexp.certified_interval(ceexp.engel, "23571113")`

## CLI (`ceexp` / `ceexp-bench`)

```bash
ceexp certify --expansion engel --digits 10000 --limit 10
ceexp certify --expansion luroth --digits-file my_constant.txt
ceexp verify --bfile data/b_engel_copeland_erdos_1000.txt --expansion engel --digits 10000
ceexp bench 50000 --memory --output report.json
ceexp bench 50000 --output experiments/results/precision_benchmark.json  # regenerate tracked report
ceexp order 10 100000000000031
```
