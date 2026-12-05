# ADR-0002: Zero-Dependency Standard-Library Core with Optional GMP (`gmpy2`) Acceleration

- **Status:** Accepted
- **Date:** 2026-12-03

## Context

Scientific Python libraries often fail reproducibility checks years after publication due to fragile native dependency chains. At the same time, certifying $10^6$ digits of Engel, Pierce, Lüroth, and continued-fraction expansions requires sub-quadratic big-integer arithmetic and fast decimal parsing.

## Decision

1. **Zero mandatory third-party dependencies:** All nine modules in `src/ceexp/` run on Python 3.11+ standard library alone (`int`, `Fraction`, `Decimal`, `math`), with PEP 561 `py.typed` metadata.
2. **Optional transparent GMP acceleration (`pip install "ceexp[fast]"`):** When `gmpy2` is installed, `ceexp.expansions` automatically uses `gmpy2.mpz` (including direct `gmpy2.mpz(digits, 10)` parsing after strict ASCII validation) while guaranteeing bit-identical certified outputs between the stdlib and GMP engines.
3. **Exact interval certification and upward composed-map reuse:** Recursive divide-and-conquer engines (`_certify_rec_map`, `_certify_rec_cf_map`) propagate composed affine maps and $2 \times 2$ unimodular matrices upward and reuse narrow interval widths (`T(hi) = T(lo) + alpha * (hi - lo)`), avoiding redundant tree recompositions without relaxing outward interval containment.

## Consequences

- `ceexp` installs cleanly in air-gapped or minimal Python environments with zero build friction.
- Installing `gmpy2` delivers ~6.5x end-to-end speedup (certifying $10^6$ digits in ~0.52 s for Engel/Pierce, ~4.22 s for CF, and ~4.77 s for Lüroth) with 100% output parity verified in CI.
