# Contributing to ceexp

Contributions, bug reports, new certified constants, new arithmetic engine adapters, and new applications are welcome.

## Development Setup

```bash
git clone https://github.com/Nicolas11Leon/copeland-erdos-expansions.git
cd copeland-erdos-expansions
PYTHONPATH=src python3 -m unittest discover -s tests -v
```

To run the precision-failure benchmark (optionally with `mpmath`):

```bash
PYTHONPATH=src python3 -m ceexp.benchmark 50000
```

## Ways to Contribute

1. **New engine adapters in `src/ceexp/benchmark.py`:** Add adapters for libraries such as `gmpy2`, `flint`, or native C/Rust arbitrary-precision backends and compare their divergence points against `certified_interval`.
2. **New certified constants or expansions:** Any monotone cylinder expansion (like Engel, Pierce, Luroth, or continued fractions) can use `ceexp.certified_interval` and should include unit tests against known OEIS or rational identities.
3. **Pull Requests:** Keep changes focused, include unit tests in `tests/`, and ensure `python3 -m unittest discover -s tests -v` passes.
