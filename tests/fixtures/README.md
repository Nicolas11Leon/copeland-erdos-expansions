# Test fixtures

- `oeis_reference.json`: terms copied from the On-Line Encyclopedia of Integer Sequences
  (https://oeis.org), entries A006784, A028254, A006275, A118323, A030168, A068670 and A033308,
  retrieved on 2026-11-30. OEIS content is licensed under CC BY-SA 4.0; these lists are used only
  as reference values in tests.
- `pi_2000.txt`: the digits 3141592... of Pi (2001 digits, decimal point removed), generated with mpmath.
- `catalan_2000.txt`: the first 2000 decimal digits of Catalan's constant after the point, generated with mpmath.
- `parity_golden.json`: term counts and `terms_sha256` / `interval_sha256` digests of the certified
  kernels on fixed inputs of up to 60,000 digits, written by `tests/test_parity_golden.py --write`.
- `api_golden.json`: one line per case of `tests/test_api_golden.py` (every public function, method
  and operator): the canonical result inline when short, otherwise its SHA-256 and a preview.
  Written by `tests/test_api_golden.py --write`.

Both golden fixtures were generated from commit `0eeb3aa`, before the v3 kernel optimisations, and
must be reproduced bit for bit on both backends. Regenerate one only when an output change is
intended and reviewed, never to make an optimisation pass.
