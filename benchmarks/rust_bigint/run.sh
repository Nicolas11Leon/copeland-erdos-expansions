#!/bin/bash
# Reproduces results/: the Rust side, then the Python side, one after the other.
# Needs Rust 1.100 or later (malachite-nz) and a Python with gmpy2 (PYTHON, default python3).
set -eu
cd "$(dirname "$0")"
cargo build --release --locked
./target/release/rust_bigint_bench > results/rust.tsv
"${PYTHON:-python3}" -I py_bench.py > results/py.tsv
"${PYTHON:-python3}" -I compare.py
