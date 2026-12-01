# `ceexp` API Reference (`v0.3.2`)

`ceexp` provides interval-certified unit-fraction expansions, prime-concatenation helpers, residue arithmetic, and precision-failure benchmarks using only the Python standard library (with optional `gmpy2` and `mpmath` support).

## Classical Expansions (`ceexp.expansions`)

- `certified_interval(expansion, digits: str, **kw) -> list[int]`  
  Proves every returned term for all $x \in [0.\text{digits},\; 0.\text{digits} + 10^{-N}]$ by intersecting exact rational expansions of both endpoints. Automatically uses `gmpy2.mpz` when installed.
- `engel(n: int, d: int, max_terms: int = 10**6, guard: int = 40) -> list[int]`
- `pierce(n: int, d: int, max_terms: int = 10**6, guard: int = 40) -> list[int]`
- `luroth(n: int, d: int, max_terms: int = 10**6, guard: int = 40) -> list[int]`
- `continued_fraction(n: int, d: int, max_terms: int = 10**6, guard: int = 40) -> list[int]`
- `greedy_egyptian(n: int, d: int, max_terms: int = 64, guard: int = 40) -> list[int]`
- `certified(...)` *(deprecated)*: precision-halving heuristic; prefer `certified_interval`.

## Constants & Digit Utilities (`ceexp.constant`)

- `copeland_erdos_digits(n_digits: int) -> str`
- `concatenation_digits(n_digits: int, base: int = 10) -> list[int]`
- `first_primes(count: int) -> list[int]` (uses Rosser–Schoenfeld bound for a single sieve)
- `primes_up_to(limit: int) -> list[int]`
- `int_from_digits(digits: str) -> int` / `int_to_digits(n: int) -> str` (thread-safe divide-and-conquer, no global `sys.set_int_max_str_digits` mutation)

## Block-wise Series & Residues (`ceexp.series`, `ceexp.residue`)

- `prime_blockwise_series(n_primes: int, rule: str = "prime", base: int = 10, carry: str = "ceil") -> list[SeriesTerm]` (`nico_leon_series` kept as backwards-compatible alias). Each `SeriesTerm` exposes `denominator`, `u` (float), and `u_exact` (`fractions.Fraction`).
- `residues(n_terms: int, base: int = 10) -> tuple[list[int], list[int], list[int]]`
- `multiplicative_order(a: int, p: int) -> int` (Pollard's rho factorization of `p - 1`)
- `legendre(a: int, p: int) -> int`

## Precision-Failure Benchmark (`ceexp.benchmark` / `ceexp-bench`)

```bash
ceexp-bench 50000
```

Compares `float64`, fixed-precision `Decimal`, `mpmath` (when installed), and uncertified truncation against `certified_interval`.
