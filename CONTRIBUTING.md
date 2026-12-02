# Contributing to ceexp

Contributions, bug reports, new certified constants, new arithmetic engine adapters, and new applications are welcome.

## Development Setup

```bash
git clone https://github.com/Nicolas11Leon/copeland-erdos-expansions.git
cd copeland-erdos-expansions
PYTHONPATH=src python3 -W error::DeprecationWarning:ceexp -m unittest discover -s tests -v
```

Static checks (same commands as CI):

```bash
ruff check --select E,F,W --ignore E501 src/ceexp tests
mypy --ignore-missing-imports --warn-unused-ignores --warn-redundant-casts --disallow-untyped-defs src/ceexp
```

To run the precision-failure benchmark (optionally with `gmpy2` and/or `mpmath`):

```bash
PYTHONPATH=src python3 -m ceexp.benchmark 50000
```

## Ways to Contribute

1. **New engine adapters in `src/ceexp/benchmark.py`:** Add adapters for libraries such as `python-flint`, `bigfloat`, or native C/Rust arbitrary-precision backends and compare their divergence points against `certified_interval` (`gmpy2` and `mpmath` are already supported).
2. **New certified constants or expansions:** Any monotone cylinder expansion (like Engel, Pierce, Lüroth, or continued fractions) can use `ceexp.certified_interval` and should include unit tests against known OEIS or rational identities.
3. **Kernel optimizations:** Any optimization to `certified_interval` must preserve `_certified_single_pass_reference` untouched as a ground-truth oracle and pass differential tests in `tests/test_block_certification.py`.
4. **Pull Requests:** Keep changes focused, include unit tests in `tests/`, and ensure `unittest`, `ruff`, and `mypy` all pass cleanly.
