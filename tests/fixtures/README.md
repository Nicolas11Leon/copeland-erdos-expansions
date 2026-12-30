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
- `frozen_v4_2_0.json`: what the sources of tag `v4.2.0` return on the grids of the areas that
  the 4.2.1 tickets change (expansions of exact rationals, real powers, square roots, interval
  quotients, positional operators, scaled rational batches, the modular thermometer, `.ceexp` v3
  containers, witness certificates and the public surface), with the count and SHA-256 of each
  grid and its known failures, which may change only into the answer of the test's oracle.
  Written by `tests/test_frozen_v4_2_0.py --write` from an export of the tag, which refuses any
  package other than the one of the tag.
- `frozen_v4_2_1.json`: what the sources of tag `v4.2.1` return on the grids of the areas that
  the 4.3.0 tickets change (enclosures of the elementary functions, digits and terms of fresh lazy
  reals, certificates of decimal strings, batches of certificates, sequences and buffers, primes
  and the public surface). Enclosures are kept as the distance of each end to the optimal
  enclosure, which may only go down, to zero at most; the rest, as the count and SHA-256 of each
  grid. Written by `tests/test_frozen_v4_2_1.py --write` from an export of the tag, which refuses
  any package other than the one of the tag, and checked by the same file against
  `tests/elementary_oracle.py`, which uses nothing of `ceexp`.

`parity_golden.json` and `api_golden.json` were generated from commit `0eeb3aa`, before the v3 kernel optimisations, and
must be reproduced bit for bit on both backends. Regenerate one only when an output change is
intended and reviewed, never to make an optimisation pass.
