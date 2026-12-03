# `ceexp` API Reference (`v1.4.5`)

`ceexp` provides interval-certified unit-fraction expansions, a formal Laurent-series branching engine in $\mathbb{Q}((t))$, OEIS b-file verification, prime-concatenation helpers, residue arithmetic, and precision-failure benchmarks using only the Python standard library (with optional `gmpy2` and `mpmath` support and PEP 561 `py.typed` metadata).

Package metadata:
- `ceexp.__version__: str` (`"1.4.5"`)

## Classical Expansions (`ceexp.expansions`)

- `certified_interval(expansion, digits: str, **kw) -> list[int]`  
  Proves every returned term for all $x \in [0.\text{digits},\; 0.\text{digits} + 10^{-N}]$. Uses recursive divide-and-conquer affine block certification for `engel`, `pierce`, and `luroth`, and recursive $2\times 2$ unimodular matrix half-GCD certification for `continued_fraction` (keeping `_certified_single_pass_reference` and `_cf_single_pass_reference` as differential-test oracles), automatically using `gmpy2.mpz` when installed (`pip install "ceexp[fast]"`).
- `certified_base_interval(expansion, base_digits: Sequence[int], base: int = 10, **kw) -> list[int]`  
  Certifies terms valid for all $x \in [L_b, L_b + b^{-M}]$ directly in `base >= 2` without decimal conversion overhead.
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

## Verification & Reconstruction (`ceexp.verify`)

- `verify_bfile(path: Path, expansion, digits: str, expected_offset: int | None = None) -> BFileVerification`  
  Verifies an OEIS b-file against `certified_interval`, requiring exactly 2 integer columns per data line and consecutive indices starting at `expected_offset` (defaults to `0` for `continued_fraction` / `functools.partial(continued_fraction, ...)`, `1` otherwise; custom `@functools.wraps` decorators should pass `expected_offset` explicitly), returning `status` in `{"OK", "PARTIAL", "MISMATCH", "INDEX_ERROR", "EMPTY"}` (`ok=True` only when all terms are certified). Handles arbitrary-size integers (>4300 digits).
- `parse_bfile(path: Path) -> list[tuple[int, int]]`
- `reconstruct(terms: list[int], alternating: bool, n_digits: int) -> str` (Engel / Pierce Horner reconstruction)
- `reconstruct_luroth(terms: list[int], n_digits: int) -> str`
- `engel_decimal(digits: str, count: int)` / `pierce_decimal(digits: str, count: int)` (isolated `decimal.localcontext()`)

## Constants & Digit Utilities (`ceexp.constant`)

- `copeland_erdos_digits(n_digits: int) -> str`
- `champernowne_digits(n_digits: int, base: int = 10) -> list[int]`
- `concatenation_digits(n_digits: int, base: int = 10) -> list[int]`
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

## CLI (`ceexp` / `ceexp-bench`)

```bash
ceexp certify --expansion engel --digits 10000 --limit 10
ceexp certify --expansion luroth --digits-file my_constant.txt
ceexp verify --bfile data/b_engel_copeland_erdos_1000.txt --expansion engel --digits 10000
ceexp bench 50000 --memory --output report.json
ceexp bench 50000 --output experiments/results/precision_benchmark.json  # regenerate tracked report
ceexp order 10 100000000000031
```
