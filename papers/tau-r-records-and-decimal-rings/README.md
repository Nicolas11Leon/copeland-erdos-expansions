# Paper 16 — Highly $r$-Almost-Prime-Divisible Numbers ($\tau_r$-Records), Decimal-Ring Arithmetic in $\mathbb{Z}[1/b]$, and Root Carry-Locking Phase Transitions

## Files
- `tau-r-records-and-decimal-rings.tex`: LaTeX manuscript (compiles with `latexmk -pdf`, 0 overfull warnings).
- `verify_tau_r_decimal_rings.py`: exact integer verifier powered by `ceexp v3.0` (`< 0.2 s` in stdlib).
- `paper16_certificates.json`: canonical certified output (`SHA-256`: `5c061ba63084aa9099a0d664bc6bb83163a8041dec369beef05c1375eac7b453`).

## Reproducibility
```bash
PYTHONPATH=src python3 papers/tau-r-records-and-decimal-rings/verify_tau_r_decimal_rings.py
latexmk -pdf -cd papers/tau-r-records-and-decimal-rings/tau-r-records-and-decimal-rings.tex
```
