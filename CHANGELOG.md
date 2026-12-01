# Changelog

## v0.4.0 (2026-11-30)
- Extended single-pass outward bit-pruning certification to `luroth` (`N=50,000`: `1,925 ms` -> `1,344 ms` and `56,459` certified terms, +39% more terms from the same digits).
- Added OEIS b-file verification API (`verify_bfile`, `parse_bfile`, `reconstruct_luroth`) and `ceexp verify` CLI subcommand.
- Added PEP 561 `py.typed` marker for downstream static type checking.

## v0.3.7 (2026-11-30)
- Single-pass outward bit-pruning interval certification for `engel` and `pierce` (~6.1x faster pure Python at `N = 200,000`: `2,557 ms` -> `421 ms`).

## v0.3.6 (2026-11-30)
- Exact top-bit quotient estimation + multiplication verification (`_ceil_div_rem`, `_floor_div_rem`) avoiding $O(N^2)$ Python division (~2.2x faster pure Python).

## v0.3.5 (2026-11-30)
- Strict domain validation in `digits_in_base`, `multiplicative_order`, and `legendre`; real Pollard's rho coverage (`95%` in `residue.py`); `ceexp bench --output`.

## v0.3.4 (2026-11-30)
- Full `ceexp` multi-command CLI (`certify`, `bench`, `order`), `ceexp[fast]` (`gmpy2`), GitHub Actions CI (`coverage`, `ruff`, `mypy`, `gmpy2 + mpmath`), README badges.

## v0.3.0 – v0.3.3 (2026-11-30)
- Reoriented paper to Version 0.3 (Copeland–Erdős vs. Champernowne $C_b$, exact 3-term Pierce identity for $b/(b-1)^2$, precision-failure benchmark `ceexp.benchmark`, Luroth & continued fractions, thread-safe `localcontext()` and divide-and-conquer `int_from_digits`/`int_to_digits`, lazy `u_exact`, Pollard's rho, PyPI publication).
