# `ceexp` API Reference (`v1.6.0.dev0`)

`ceexp` provides interval-certified unit-fraction expansions, a formal Laurent-series branching engine in $\mathbb{Q}((t))$, Nicolian residue operators and partial/vectorial lattices, interval-certified quadratic-unit and root remainder chains, OEIS b-file verification, prime-concatenation helpers, residue arithmetic, and precision-failure benchmarks using only the Python standard library (with optional `gmpy2` and `mpmath` support and PEP 561 `py.typed` metadata).

Package metadata:
- `ceexp.__version__: str` (`"1.6.0.dev0"`)

## Classical Expansions (`ceexp.expansions`)

- `certified_interval(expansion, digits: str, *, interval_certifier=None, assume_interval_cylinders: bool = False, **kw) -> list[int]`  
  Proves every returned term for all $x \in [0.\text{digits},\; 0.\text{digits} + 10^{-N}]$.
  - **Interval-Cylinder Theorem (mathematical scope):** Endpoint agreement $\operatorname{prefix}(L) \supseteq w$ and $\operatorname{prefix}(U) \supseteq w$ implies $\operatorname{prefix}(x) \supseteq w$ for every $x \in [L, U]$ if and only if every prefix cylinder $C(w) = \{x \in (0, 1) : \operatorname{prefix}(x) \supseteq w\}$ is an interval (quasimonotonicity). This property holds for all five built-in maps (`engel`, `pierce`, `luroth`, `continued_fraction`, and `greedy_egyptian`).
  - Uses recursive divide-and-conquer affine block certification for `engel`, `pierce`, and `luroth`, recursive $2\times 2$ unimodular matrix half-GCD certification for `continued_fraction` (keeping `_certified_single_pass_reference` and `_cf_single_pass_reference` as differential-test oracles), and exact rational interval recurrence ($\lceil 1/\text{lo}\rceil = \lceil 1/\text{hi}\rceil$) for `greedy_egyptian`, automatically using `gmpy2.mpz` when installed (`pip install "ceexp[fast]"`).
  - For arbitrary custom maps whose prefix cylinders are not known to be intervals, pass `expansion=None` with an exact `interval_certifier(lo: Fraction, hi: Fraction, max_terms: int | None) -> list[int]` (passing both `expansion` and `interval_certifier`, or neither, raises `ValueError`). Passing a custom `expansion` without `interval_certifier` preserves backward-compatible endpoint comparison and emits a `UserWarning` unless `assume_interval_cylinders=True` is explicitly set.
- `certified_base_interval(expansion, base_digits: Sequence[int], base: int = 10, *, interval_certifier=None, assume_interval_cylinders: bool = False, **kw) -> list[int]`  
  Certifies terms valid for all $x \in [L_b, L_b + b^{-M}]$ directly in `base >= 2` without decimal conversion overhead (validating every `base_digits` element strictly as a non-`bool` `int` in `[0, base)`, and rejecting `bool` / non-`int` `max_terms` with `TypeError`). For built-in fast maps with finite `max_terms > 0` and `len(base_digits) > 64`, uses adaptive prefix-doubling after up-front digit validation. Supports the same `interval_certifier` and `assume_interval_cylinders` contract as `certified_interval`.
- `detect_constant_runs(terms: Sequence[int], min_length: int = 2) -> list[tuple[int, int, int]]`  
  Returns `(start_0based, length, value)` for maximal contiguous constant runs.
- `detect_periodic_echoes(terms: Sequence[int], min_repeats: int = 3, max_period: int = 12) -> list[tuple[int, int, tuple[int, ...]]]`  
  Returns `(start_0based, repeats, cycle)` for contiguous primitive periodic blocks (`period >= 2`).
- `engel(n: int, d: int, max_terms: int | None = None, guard: int = 40) -> list[int]`
- `pierce(n: int, d: int, max_terms: int | None = None, guard: int = 40) -> list[int]`
- `luroth(n: int, d: int, max_terms: int | None = None, guard: int = 40) -> list[int]`
- `continued_fraction(n: int, d: int, max_terms: int | None = None, guard: int = 40) -> list[int]`
- `greedy_egyptian(n: int, d: int, max_terms: int | None = 64, guard: int = 40) -> list[int]`
- `certified(...)` *(deprecated)*: precision-halving heuristic; prefer `certified_interval`.

## Exportable Certificates (`ceexp.certificate`)

Pure-stdlib, self-contained certification artifacts with engine-independent SHA-256 digests (bit-identical across `stdlib` and `gmpy2`) and stateless independent verification:

- `ExpansionCertificate` *(frozen dataclass)*:
  - Fields: `algorithm`, `base`, `digits`, `base_digits`, `lo_num`, `hi_num`, `den`, `max_terms`, `terms`, `terms_sha256`, `interval_sha256`, `ceexp_version`, `engine` (`"gmpy2"` or `"stdlib"`), `guarantee_level` (`"builtin_interval_cylinder"`, `"custom_interval_certifier"`, or `"user_assumed_interval_cylinders"`), `guard` (`int | None`, default `None`), `schema_version` (`int`, default `2`).
  - Property `interval -> tuple[Fraction, Fraction]`: exact rational endpoints `(lo_num/den, hi_num/den)`.
  - Serialization: `to_dict()`, `from_dict(data)`, `to_json(indent=None)`, `from_json(payload)`. Emits `schema_version = 2` (hashing both `guarantee_level` and `guard` into `interval_sha256`). Uses a fixed portable JSON emission threshold (`_PORTABLE_JSON_INT_DIGITS = 600`, strictly below Python's minimum `640` limit) so any term with `abs(t) >= 10**600` triggers canonical decimal string encoding regardless of the emitter's `sys.get_int_max_str_digits()`, using `str(gmpy2.mpz(t))` when `gmpy2` is installed for fast byte-identical serialization. `from_json()` also falls back to exact `int_from_digits` / `gmpy2.mpz` integer-token parsing (`parse_int`) without mutating `sys.set_int_max_str_digits()` to read legacy unquoted JSON integer terms exceeding the reader's limit while preserving strict JSON syntax and metadata-type validation; `from_dict()` also parses legacy `schema_version = 1` dictionaries (defaulting `guarantee_level` when omitted) so `verify_certificate()` can diagnose them cleanly as `"LEGACY_SCHEMA_V1"`.
- `certify_expansion(expansion, digits, *, base: int = 10, max_terms: int | None = None, guard: int | None = None, interval_certifier=None, assume_interval_cylinders: bool = False, algorithm: str | None = None) -> ExpansionCertificate`  
  Certifies an expansion prefix (accepting a built-in name such as `"engel"` / `"pierce"` / `"luroth"` / `"continued_fraction"` / `"greedy_egyptian"`, a callable, keyword-only `functools.partial` bindings whose effective `max_terms` and `guard` are faithfully extracted and conflict-checked against explicit arguments, or `expansion=None` with `interval_certifier=...`) and packages the result into an `ExpansionCertificate` (computing `terms_sha256` via chunked streaming hashing in 4,096-term batches). Strictly validates non-`bool` integer `base_digits` and `max_terms` (`TypeError` on `bool` or non-`int`). When `expansion` resolves to a built-in map, passing an explicit `algorithm` that differs from its canonical identifier raises `ValueError`.
- `certify_rational_interval(expansion, lo: Fraction | int, hi: Fraction | int, *, max_terms: int | None = None, guard: int | None = None, interval_certifier=None, assume_interval_cylinders: bool = False, algorithm: str | None = None) -> ExpansionCertificate`  
  Certifies an expansion prefix directly over an exact rational interval `[lo, hi]` (`0 <= lo <= hi`), storing canonical rational bounds `[lo_num / den, hi_num / den]` (`digits=None`, `base_digits=None`) so built-in maps (including `greedy_egyptian` via exact rational recurrence and non-default `guard` settings) can be verified statelessly from JSON bounds without callbacks.
  - **Domain boundaries (uniform across all `guard` values):** Pierce is defined on the open interval $(0, 1)$, so whenever `lo <= 0` or `hi >= 1` (including `[lo, 1]` intervals such as `[Fraction(1, 2), Fraction(1, 1)]` whose upper endpoint `1` lies outside $(0, 1)$), no non-empty prefix holds across the closed interval and `certify_rational_interval("pierce", ...)` consistently returns an empty certified prefix `()` for all `guard` settings (`None`, `0`, `40`, `45`, …) without raising `ValueError`. Likewise, `luroth` returns `()` when `lo <= 0` or `hi > 1`, and `engel` / `greedy_egyptian` return `()` when `lo <= 0`.
- `verify_certificate(cert: ExpansionCertificate, *, recompute: bool = True, strict_maximal: bool = False, expansion=None, interval_certifier=None, assume_interval_cylinders: bool = False) -> CertificateVerification`  
  Independently verifies `schema_version` (`2`), interval consistency, `guarantee_level`, `guard`, `interval_sha256`, `terms_sha256`, and (when `recompute=True`) re-certifies the interval/prefix (from `digits`, `base_digits`, or directly from `[lo_num/den, hi_num/den]`, passing `cert.guard` when present) without mutating state. When all archived `cert.terms` match a strict prefix of the current engine's longer re-certified prefix, returns `ok=True, status="OK_PREFIX_CERTIFIED"` by default (`strict_maximal=False`) for archive-safe backward compatibility with older engines, or `ok=False, status="NON_MAXIMAL_PREFIX"` when `strict_maximal=True`; any differing or excess term returns `TERMS_MISMATCH`. Legacy `schema_version = 1` certificates return `ok=False, status="LEGACY_SCHEMA_V1"` with re-emission guidance instead of a confusing `HASH_MISMATCH`. Returns `CertificateVerification(ok, status, detail, expected_terms_sha256, expected_interval_sha256)` (truthy iff `ok=True`), with `status` in `{"OK", "OK_PREFIX_CERTIFIED", "NON_MAXIMAL_PREFIX", "HASH_MISMATCH", "INTERVAL_MISMATCH", "TERMS_MISMATCH", "UNSUPPORTED_ALGORITHM", "LEGACY_SCHEMA_V1"}`.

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

## Verification & Reconstruction (`ceexp.verify`)

- `verify_bfile(path: Path, expansion, digits: str, expected_offset: int | None = None) -> BFileVerification`  
  Verifies an OEIS b-file against `certified_interval`, requiring exactly 2 integer columns per data line and consecutive indices starting at `expected_offset` (defaults to `0` for `continued_fraction` / `functools.partial(continued_fraction, ...)`, `1` otherwise; custom `@functools.wraps` decorators should pass `expected_offset` explicitly), returning `status` in `{"OK", "PARTIAL", "MISMATCH", "INDEX_ERROR", "EMPTY"}` (`ok=True` only when all terms are certified). Handles arbitrary-size integers (>4300 digits).
- `parse_bfile(path: Path) -> list[tuple[int, int]]`
- `reconstruct(terms: list[int], alternating: bool, n_digits: int) -> str` (Engel / Pierce Horner reconstruction)
- `reconstruct_luroth(terms: list[int], n_digits: int) -> str`
- `engel_decimal(digits: str, count: int)` / `pierce_decimal(digits: str, count: int)` (isolated `decimal.localcontext()`)

## Constants & Digit Utilities (`ceexp.constant`)

- `copeland_erdos_digits(n_digits: int) -> str` (segmented odd-only `bytearray` sieve yielding primes incrementally and stopping immediately at `n_digits`)
- `champernowne_digits(n_digits: int, base: int = 10) -> list[int]`
- `concatenation_digits(n_digits: int, base: int = 10) -> list[int]` (segmented odd-only prime sieve)
- `digits_in_base(n: int, base: int = 10) -> list[int]` (validated `n >= 1`, `base >= 2`)
- `cumulative_digit_counts(primes: list[int], base: int = 10) -> list[int]` (`d(n)`, OEIS A068670 for base 10)
- `first_primes(count: int) -> list[int]` (single-pass Rosser–Schoenfeld sieve)
- `primes_up_to(limit: int) -> list[int]`
- `int_from_base_digits(digits: Sequence[int], base: int) -> int` (divide-and-conquer base-`b` to `int`)
- `int_from_digits(digits: str) -> int` / `int_to_digits(n: int) -> str` (thread-safe divide-and-conquer)

## Formal Laurent Branching Engine (`ceexp.laurent`)

Exact rational arithmetic in $\mathbb{Q}((t))$ ($t = 1/b$) implementing the constructive quasipolynomial–jump/run dichotomy and order-$0$ collapse engine for any integer concatenation $F(t) = \sum_{n \ge 1} u_n t^n$:

- `formal_pierce_tree(coeffs, steps, *, max_branches=4096, exact=False) -> list[LaurentBranch]`  
  Computes all congruence branches $b \equiv r \pmod{M_k}$, integer-valued polynomials, degrees, and boundary constants $\gamma_j$ for the Pierce expansion. Raises `ValueError` on indeterminate vanishing boundaries unless `exact=True` (exact finite polynomial).
- `formal_engel_tree(coeffs, steps, *, max_branches=4096, exact=False) -> list[LaurentBranch]`  
  Same formal branching engine for the Engel expansion.
- `formal_luroth_tree(coeffs, steps, *, max_branches=4096, exact=False) -> list[LaurentBranch]`  
  Same formal branching engine for the Lüroth expansion (tracking order-$0$ collapse and lifts back to positive order).
- `formal_rational_tree(num, den, expansion, steps, *, max_branches=4096) -> list[LaurentBranch]`  
  Algebraically certifies formal termination (`branch.terminated=True`) in $\mathbb{Q}(t)$ for an exact rational generating function $N(t)/D(t)$ with automatic precision doubling.
- `trace_formal_branch(coeffs, expansion, steps, *, residue=0, exact=False) -> list[FormalStep]`  
  Traces a single congruence trajectory $b \equiv \text{residue} \pmod{M_k}$ to arbitrary depth without branch explosion.
- `eval_poly(coeffs, base) -> Fraction` / `LaurentBranch.evaluate(base) -> list[int]`  
  Evaluates branch polynomials exactly at a matching base.
- `LaurentBranch` fields: `modulus`, `residue`, `polynomials`, `degrees`, `gammas`, `terminated`, `termination_step`, `next_order`.
- `FormalStep` fields: `step`, `degree`, `polynomial`, `leading_coeff`, `gamma`, `boundary_hit`, `tail_order`, `tail_leading`, `modulus_bound`, `terminated`.

## Block-wise Series & Residues (`ceexp.series`, `ceexp.residue`)

- `BLOCK_RULES`: `("prime", "digit", "mod_base", "digital_root")`
- `CARRY_MODES`: `("ceil", "signed", "none")`
- `blocks(primes: list[int], rule: str, base: int = 10) -> list[tuple[int, int]]`
- `blockwise_series(blks: list[tuple[int, int]], base: int = 10, carry: str = "ceil") -> list[SeriesTerm]`
- `prime_blockwise_series(n_primes: int, rule: str = "prime", base: int = 10, carry: str = "ceil") -> list[SeriesTerm]` (`nico_leon_series` kept as backwards-compatible alias). Each `SeriesTerm` exposes `denominator`, `u` (float), and lazy `u_exact` (`fractions.Fraction`).
- `residues(n_terms: int, base: int = 10) -> tuple[list[int], list[int], list[int]]`
- `multiplicative_order(a: int, p: int) -> int` (Pollard's rho factorization of `p - 1`, validated domain)
- `legendre(a: int, p: int) -> int` (validated odd-prime domain)
- `ten_is_square_mod(p: int) -> bool` (exact mod-40 criterion for `(10/p) = +1`)
- `rounding_identity_holds(p: int, d: int) -> bool` (checks `10^d - round(10^d/p) * p` equals centred residue)

## Experimental Modular Residues & Vectorial Lattices (`ceexp.experimental.modular_residues`, deprecated shim `ceexp.nicolian`)

Rational and algebraic primitives from Papers 7–8 (including the Papers 6×7 discriminant bridge). Non-eponymous primary names live in `ceexp.experimental` (`*_nicolian` aliases in `ceexp.nicolian` and legacy top-level `ceexp` attribute access are deprecated since `v1.6` with `DeprecationWarning` and scheduled for removal in `v2.0`):

- `modular_residue_operator(b: int, n: int) -> Fraction`: standard residue operator $N_b(n) = (b^n \bmod n) / n$ (alias `nicolian`).
- `inverse_modular_residue(b: int, n: int) -> Fraction`: inverse operator $N_b^{(-1)}(n) = ((b^{-1})^n \bmod n) / n$ for $\gcd(b, n) = 1$ (alias `inverse_nicolian`).
- `kth_power_modular_residue(b: int, k: int, n: int) -> Fraction`: $k$-th power operator $N_b^{[k]}(n) = (b^{n^k} \bmod n) / n$ (alias `kth_power_nicolian`).
- `half_modular_residue(b: int, n: int) -> Fraction`: half-order operator $N_b^{(1/2)}(n) = (b^{\lfloor n/2 \rfloor} \bmod n) / n$ (alias `half_nicolian`).
- `fractional_modular_residue(b: int, x: int, n: int) -> Fraction`: fractional operator $N_b^{(1/x)}(n) = (b^{\lfloor (n-1)/x \rfloor} \bmod n) / n$ (alias `fractional_nicolian`).
- `partial_modular_residue(bases: Sequence[int], n: int, *, active_axes: Sequence[int] | None = None, mode: str = "standard", k: int = 1, x: int = 2) -> tuple[Fraction, ...]`: evaluates vectorial (`active_axes=None`) or partial (`active_axes` subset of axes) operators in $[0, 1)^d$ across any of the five modes (alias `partial_nicolian`).
- `fractional_linear_residue(p: int, base: int = 2, alpha: int | Fraction | float = Fraction(1, 2)) -> Fraction`: evaluates $(b^{\lfloor (p-1)\alpha \rfloor} \bmod p) / p$ (exact for `int`/`Fraction`; floating-point approximation for `float`; alias `fractional_linear_nicolian`).
- `power_residue(n: int, base: int = 2, alpha: int | Fraction | float = Fraction(3, 2)) -> Fraction`: evaluates $(b^{\lfloor n^\alpha \rfloor} \bmod n) / n$ (exact via `_iroot(n**num, den)` for `int`/`Fraction`; floating-point approximation for `float`; alias `power_nicolian`).
- `bivariate_residue(p: int, b1: int = 2, b2: int = 3, alpha: int | Fraction | float = Fraction(1, 2), beta: int | Fraction | float = Fraction(1, 2)) -> Fraction`: 2D bivariate operator $((b_1^{e_1} b_2^{e_2}) \bmod p) / p$ (exact for `int`/`Fraction`; alias `bivariate_nicolian`).
- `matrix_residue_gl2(matrix: tuple[int, int, int, int], p: int, alpha: int | Fraction | float = Fraction(1, 2), *, use_p_plus_1: bool = False) -> dict[str, object]`: exact matrix binary exponentiation in $\mathrm{GL}_2(\mathbb{Z}/p\mathbb{Z})$ (exact for `int`/`Fraction`; alias `matrix_nicolian_gl2`).
- `iterated_inverse_residue(p: int, base: int = 2, steps: int = 5) -> list[Fraction]`: exact iterated orbit of `inverse_modular_residue(base, cur)` advancing `cur = r_k.numerator` (alias `iterated_inverse_nicolian`).
- `is_full_product_lattice(bases: Sequence[int]) -> bool`: exact Theorem 5(c) iff criterion $\Lambda_{\mathbf{b}} = \prod_i \Lambda_{b_i} \iff \gcd(b_i, b_j) \in \{1, 2\}$ for all $i < j$.
- `hypercube_corner_rank(bases: Sequence[int]) -> tuple[int, frozenset[tuple[int, ...]]]`: $\mathbb{F}_2$-rank $r$ of `bases` in $\mathbb{Q}^\times / (\mathbb{Q}^\times)^2$ and exact $2^r$-element allowed corner subspace $W_{\mathbf{b}} \le \mathbb{F}_2^d$.
- `discriminant_bridge(C: int, p: int) -> DiscriminantBridgeResult`: bridges quadratic unit $t + t^{-1} = C$ ($\Delta = C^2 - 4$) and $N_\Delta^{(1/2)}(p)$, returning split/inert regime, Dickson trace $D_{p - (\Delta/p)}(C, 1) \bmod p$, and exact $\mathbb{F}_{p^2}^\times$ verification.
- `legendre_bitstream(b: int, n_primes: int) -> tuple[int, int]` / `certify_legendre_constant(b: int, n_primes: int, algorithm: str = "continued_fraction", *, max_terms: int | None = None) -> ExpansionCertificate`: fast residue-table / Euler Legendre bit-stream generator and one-call `ceexp` certification of $L_b$.

## Experimental Quadratic Units & Certified Root Chains (`ceexp.experimental.rootchains`, shim `ceexp.rootchains`)

Quadratic-field and interval-certified carry/remainder chain primitives from Paper 6:

- `quadratic_unit_expansions(C: int, steps: int = 8) -> QuadraticUnitExpansions`: exact $\mathbb{Q}(\sqrt{C^2 - 4})$ prefixes of all five classical maps (`continued_fraction`, `engel`, `pierce`, `luroth`, `greedy_egyptian`) for $t^2 - Ct + 1 = 0$ ($C \ge 3$), plus Engel traces $C_{k+1} = C_k^2 - 2$ and Pierce traces $D_{k+1} = D_k^3 - 3D_k$.
- `quad_rational_interval(A: int, B: int, C: int, D: int, *, prec_bits: int = 256) -> tuple[Fraction, Fraction]`: exact rational interval `[lo, hi]` bracketing $(A + B\sqrt{D})/C$.
- `certified_root_chain(values: Sequence[int], base: int = 2, *, model: str = "B", guard_bits: int = 96, max_lag: int = 3, root_order: int = 2) -> RootChainResult` and `nth_root_chain(values, m=3, ...)`: shrinking-precision interval-certified Model A (`base=1`) and Model B (`base >= 2`) $m$-th root carry chains with 0-ambiguity integer carry verification and float remainder/discrepancy diagnostics.
- `lucas_sequence(n: int) -> list[int]`: exact Lucas numbers $L_0 = 2, L_1 = 1, L_k = L_{k-1} + L_{k-2}$.
- `fibonacci_triple_residual(n: int, *, prec_bits: int = 256) -> FibonacciTripleResidual`: certified exact `Fraction` interval bounds (`lower_bound <= Delta_n <= upper_bound`) on $\sqrt{F_{n+4}} - \sqrt{F_{n+2}} - \sqrt{F_n}$ computed via the cancellation-free Cassini double-rationalization identity (no float rounding loss or overflow at `prec_bits >= 1024`), paired with arbitrary-exponent `Decimal` Binet asymptotic prediction $(-1)^n \frac{5^{3/4}}{2\varphi^3}\varphi^{-3n/2}$ and relative error.

## CLI (`ceexp` / `ceexp-bench`)

```bash
ceexp certify --expansion engel --digits 10000 --limit 10
ceexp certify --expansion luroth --digits-file my_constant.txt
ceexp verify --bfile data/b_engel_copeland_erdos_1000.txt --expansion engel --digits 10000
ceexp bench 50000 --memory --output report.json
ceexp bench 50000 --output experiments/results/precision_benchmark.json  # regenerate tracked report
ceexp order 10 100000000000031
```
