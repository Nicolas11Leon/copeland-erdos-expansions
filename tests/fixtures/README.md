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
- `certificates_v4_0_0.json`: certificates written by `ExpansionCertificate.to_json()` of ceexp
  4.0.0, read by `tests/test_verify_ceexp.py`.
- `frozen_v4_1_0.json`: what the sources of tag `v4.1.0` return on fixed grids of boundary inputs
  (decimal places of rationals and irrationals, decimal bounds of dyadic intervals, deep
  expressions, certificates of rational intervals with denominators up to `2^65536`, `.ceexp`
  containers and their damaged copies, errors, and the records of `iter_tau_r_records`), with the
  counts and SHA-256 digests of each grid; the calls that 4.1.0 could not answer are frozen as
  such. Written by `tests/test_frozen_v4_1_0.py --write` from an export of the tag
  (`git archive v4.1.0 src`), which refuses any package other than the one of the tag, and
  checked by the same file against oracles of its own.

`parity_golden.json` and `api_golden.json` were generated from commit `0eeb3aa`, before the v3 kernel optimisations, and
must be reproduced bit for bit on both backends. Regenerate one only when an output change is
intended and reviewed, never to make an optimisation pass.
