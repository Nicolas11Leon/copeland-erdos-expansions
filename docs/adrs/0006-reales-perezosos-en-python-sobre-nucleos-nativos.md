# ADR-0006: Lazy Reals Keep Their Python Orchestration over the Native Interval Kernels

- **Status:** Accepted; extended in 4.2.0 by the [evaluation without recursion](#evaluation-without-recursion-420-440) (#440) and the [digits on balls](#digits-on-balls-420-443) (#443)
- **Date:** 2026-12-12
- **Issues:** #255 (R2.2), epic #240; follows [ADR-0004](0004-nucleo-rust-opcional-ceexp-core.md) and [ADR-0005](0005-aritmetica-de-enteros-grandes-dashu.md)

## Context

Issue #255 asks to port `NLPReal`, `PrecisionContext` (with its rounding modes) and `decimal_predict` to Rust, with randomized differential tests and SHA-256 parity against the Python code of `v2.5.0`.

`NLPReal` (`ceexp.compute.real`) is a lazy real number: a graph of nodes (integers, rationals, decimal literals, sums, products, quotients, powers, roots and the transcendental functions of `ceexp.compute`) in which every node can return an outward-rounded `BinInterval` at any requested precision. Each node keeps the best interval it has computed. `digits(n)` runs an adaptive loop: it asks the graph for an interval with guard bits, tries to certify `n` digits with `iv_to_decimal_rounded`, and asks again with more bits while the enclosure still straddles a digit boundary. `PrecisionContext` (`ceexp.compute.context`) is a frozen dataclass held in a `ContextVar`: default digits, digit limit and rounding mode. Every arithmetic step of a node is a call to `ceexp.compute.interval_ops`, whose Rust twins exist since contract version 2 (R2.1).

Two designs were possible:

1. **Port the graph.** Nodes, caches and the adaptive loop live in Rust, and `NLPReal` becomes a thin Python handle.
2. **Port the arithmetic.** The graph stays in Python, and `interval_ops` forwards each large arithmetic step to the Rust kernels.

## Measurement

Harness: `benchmarks/bench_native_dispatch.py`. Conditions: Intel Core i5-10300H, Linux, CPython 3.12.3, Rust 1.100.0, release profile. Each point is the best of three runs (one run at 300,000 digits).

- **Crossing cost.** A native call converts its integers to and from Python objects. For the linear operations this costs more than the operation itself: through Rust, `iv_add` is 5 to 11 times slower than in Python at every size from 256 to 65,536 bits, and `iv_rescale` 3 to 5 times slower. The multiplicative kernels win above a size: by 1.6 to 2.6 times at the thresholds chosen, and by 3.7 to 29 times at 65,536 bits (tables in the [contract](../native/contract.md#contract-version-3)).
- **Design 2, end to end.** With the multiplicative steps forwarded, `NLPReal.digits(n)` returns the same digits (equal SHA-256 digests) for `sqrt(2) + 3^(1/3)/7` and `(sqrt(2) sqrt(3) - 1/3)^3 / 5^(1/5)`, with these speed-ups over pure Python: 1.0× at 30 digits, 2.8 to 3.4× at 300, 13× at 3,000, 18 to 22× at 30,000 and 34 to 36× at 300,000.
- **What is left to gain.** Separate runs that time every native call show where the rest of the time goes. At 30 digits nothing is forwarded. At 300 digits, 60 to 63 % of each run is spent inside the kernels; at 3,000 digits, 96 %; from 30,000 digits on, more than 99.5 %. The Python code of the graph, the caches, the loop and the linear operations takes the remainder.

## Decision

1. **`NLPReal` and `PrecisionContext` stay in Python.** The graph, the caches, the adaptive loop and the `ContextVar` keep their code, their errors and their behaviour under threads and tasks.
2. **`interval_ops` forwards the multiplicative operations above measured sizes:** products, quotients, roots, powers, rational enclosures, integer quotients and roots, and decimal output. The linear operations never cross. The thresholds and the measurements behind them are in the contract.
3. **`decimal_predict` is ported** (`rust/ceexp_core/src/decimal_predict.rs`): the Engel, Pierce, Lüroth and continued-fraction cylinders and the frozen-digit prediction.
4. **Python keeps the errors.** When a forwarded kernel raises, the Python code runs instead, so every exception and its message are those of the reference.
5. **No new rounding modes or names.** The four modes of `PrecisionContext` are the `rounding` argument of `iv_to_decimal_rounded`. The names `ROUND_OUT`, `ROUND_HALF_EVEN`, `ROUND_FLOOR` and `ROUND_CEIL` used in issue #255 have never existed in `ceexp`. Adding them, or a ties-to-even mode, would change the public API, which this migration does not do.

## Consequences

- Design 2 already captures the gain. From 3,000 digits on, porting the graph could save at most the 4 % of each run spent outside the kernels, and nothing measurable from 30,000 digits on. Below a few hundred digits design 1 could still help, because the interpreter dominates there, but such evaluations take tens to hundreds of microseconds.
- The public API, the outputs and the exceptions do not change. `tests/test_native_dispatch.py` checks the dispatch and the parity, digests included.
- Twelve functions of `interval_ops` gain a dispatch test. Below the thresholds it costs nothing measurable: on 128-bit operands the difference stays within the 5 % noise of the measurement.
- The thresholds were measured on one machine. They sit where Rust is clearly faster, so a moderate shift on another machine changes little, and never a result. They should be measured again on the platforms of the wheels (#264). Since 4.3.0 one command measures them, `benchmarks/bench_native_dispatch.py --part crossovers`, on x86_64 and in the CI on aarch64; the crossing is cheaper, and most of them are lower (#557).
- The transcendental functions of #256 can start from the same pattern: run their series and argument reductions on the forwarded kernels first, and port a kernel of their own only where a measurement shows the Python code dominating.
- **When to revisit.** If a real workload spends most of its time outside the kernels (for instance, millions of evaluations at low precision), port the evaluation of the graph to Rust behind the same `NLPReal` API.

## Evaluation Without Recursion (4.2.0, #440)

Up to 4.1.0 each inner node of the graph was a closure that called `interval` on its operands, so a graph about 500 nodes deep reached Python's recursion limit. Since 4.2.0 an inner node holds an operation (`_Operation` in `ceexp.compute.real`): a small object with two ways to compute its interval, which ask for the same intervals of its operands, at the same precisions and in the same order as the closures did.
- `bound(bits)` calls `interval` on the operands.
- `steps(bits)` is a generator that yields each request `(operand, bits)` and receives the interval.

`interval` takes `bound` while fewer than 64 operations of the thread are being evaluated (a `threading.local` counter), and `_evaluate` below that. `_evaluate` answers the requests of `steps` with an explicit stack, caches each interval as `interval` does, and closes the generators left on the stack when an exception passes. Every interval, cache, request and exception is the one of 4.1.0: a log of every request and operation, frozen from its sources, is the same through both paths. The recursion limit is never raised.

An operation keeps its operands in slots instead of a closure, and a node is built without `NLPReal.__init__`, so a graph takes less memory and less time to build. Since 4.2.1 a leaf that is an exact rational keeps its two integers in slots too, where a closure kept them (#513): 10,000 reals built from an `int` take 2.1 MB instead of 4.3. A chain of products still costs the square of its depth, as in 4.1.0, since each product asks for its operands at 16 bits before their full precision.

## Digits on Balls (4.2.0, #443)

Since 4.2.0, `NLPReal.digits` evaluates an expression once in `ceexp-core` from 4,096 bits on (about 1,220 places), as a straight-line program of balls (contract 14): the operations of the graph in topological order, each node once, each value a `Ball` with one midpoint instead of the two endpoints of a `BinInterval`, dropped after the last operation that reads it. `interval`, and everything built on it, keeps the intervals of this ADR: certificates, `interval_sha256` and expansions need their canonical endpoints, which balls do not give (the audit of 4.1.0 found 144 different but valid enclosures in 360 cases near a boundary).

The digits are a function of the real alone, so `digits` may take them from any enclosure that certifies them. It takes them from the balls only when two things hold, so that it returns, or raises, exactly what 4.1.0 did:
- **A margin.** The interval of the balls, at 64 bits past the first precision of `digits`, is widened by its own width and one unit before the rounding: a decimal boundary is farther from the real than the width of the balls.
- **Conditioning.** The intervals of 4.1.0 ask each operand for a fixed number of bits more than they need. The program says whether, at every operation, the derivative bounded from the balls magnifies the width of an inexact operand by at most a quarter of that. Then every interval of 4.1.0 is at most 4 units of its precision wide, and the last precision of `digits`, at least 96 bits past the first, resolves the real 2^32 times finer than the balls: it certifies the same digits.

Where an operation is not conditioned (a root or a logarithm of an inexact tiny value, a quotient by one, a large exponential of an inexact value), the intervals of 4.1.0 lose bits that the balls keep, and 4.1.0 raised `PrecisionLimitError` for reals whose digits the balls certify: the first version of this change returned those digits, in 477 of the 1,440 calls of its tests near decimal boundaries. `digits` takes the intervals there instead. When the balls do not certify or cannot evaluate (a boundary within their reach, a domain error, an oracle leaf, no native module), it runs the intervals from the same precision, which decide and raise as before. The interval of the balls stays on the root, marked so that `interval` replaces it, for a later call with as many places or fewer.

## Alternatives Considered

- **Port the graph (design 1) now.** Rejected for 3.0. It would move operator overloading, caching, the precision loop, the error messages and the transcendental nodes (not ported before #256) across the boundary, to save at most 4 % from 3,000 digits on.
- **Forward every interval operation.** Rejected: the linear operations, and the multiplicative ones on small operands, are slower through Rust.
- **Keep `gmpy2` above a size** ([ADR-0005](0005-aritmetica-de-enteros-grandes-dashu.md) §4). No module of `ceexp.compute` uses `gmpy2`, so there is no such path to keep.
