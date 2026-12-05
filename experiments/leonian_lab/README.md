# Leonian Complexity & Multi-Lens Laboratory (`exp/leonian-complexity-lab`)

Isolated experimental laboratory (separate from `qa` and `main`) investigating the computational complexity boundary between standard randomness tests (**NIST SP 800-22**) and **`ceexp` / Nicolian multi-lens reductions**.

## Scripts
- [`nist_suite.py`](nist_suite.py): Pure-Python implementation of 9 core NIST SP 800-22 statistical tests (`monobit`, `block_freq`, `runs`, `longest_run`, `dft_spectral`, `serial_m2`, `approx_entropy`, `cumsum`, `linear_comp`).
- [`complexity_ladder.py`](complexity_ladder.py): Evaluates 14 generators across 5 complexity levels (`Periodic`, `Fibonacci word`, `Thue-Morse`, `Rudin-Shapiro`, `sqrt(n)`/`sqrt(p_k)`/`sqrt(F_n)` carries, `LFSR-20`, `LCG-31`, `BBS`, `Legendre (2/p)`, `N_{10}^{(-1)}(p)`, `SHA-256`, `os.urandom`) using NIST + 5-map `ceexp` Khinchin + autocorrelation + shift-XOR out-of-sample gain.
- [`probe_nist_passers.py`](probe_nist_passers.py): Compares `#Luroth / #CF` ratio, short-lag shift-XOR (`h=1..32`), decimated strides (`m=2..8`), and Nicolian pairing across NIST passers.
- [`test_dyadic_breaker.py`](test_dyadic_breaker.py): Tests dyadic Lifting-the-Exponent shifts (`h = 2^t`, `t=0..15`) on 8/9 and 9/9 NIST passers (`N = 60,000`).

## Reproduce
```bash
PYTHONPATH=src python3 experiments/leonian_lab/complexity_ladder.py
PYTHONPATH=src python3 experiments/leonian_lab/probe_nist_passers.py
PYTHONPATH=src python3 experiments/leonian_lab/test_dyadic_breaker.py
```
