# ADR-0007: Generators Keep Their Python Generator Functions over Native Streams

- **Status:** Accepted
- **Date:** 2026-12-13
- **Issues:** #260 (R4.1), epic #240; follows [ADR-0004](0004-nucleo-rust-opcional-ceexp-core.md) and [ADR-0006](0006-reales-perezosos-en-python-sobre-nucleos-nativos.md)

## Context

Issue #260 asks to port `ceexp.generators` to streaming iterators in Rust through PyO3, with full compatibility with the Python generators and exact parity of the sequences: the segmented sieve, the semiprimes, the highly composite numbers, the records of τ_r, the sequences of Z[1/b] and k-bonacci.

The functions of `ceexp.generators` are Python generator functions. Nothing runs before the first term is requested, and the arguments are checked, and their errors raised, at that first request. Most sequences have no end: callers take a prefix (`take`, `islice`, `zip`, a `for` loop with `break`), close the generator early, or drain a bounded one with `list`. Up to contract version 7, every native function returned one value. A generator needs state that lasts from one request to the next.

Three designs were possible:

1. **Native iterators.** Each public function returns a PyO3 object with `__iter__` and `__next__`, and Rust hands out one term per call.
2. **Python generators over native streams.** The public functions stay generator functions. A native object holds the state of one sequence (its sieve segment, or its heap of exponent vectors) and returns its terms in batches, which the generator yields one at a time.
3. **Whole sequences.** The kernels return every term up to a limit, and the unbounded sequences stay in Python.

## Measurement

Harness: `benchmarks/bench_native_generators.py`, with its tables in the [contract](../native/contract.md#contract-version-8), and one-off scripts for the costs of a call and of a `yield`. Conditions: Intel Core i5-10300H, Linux, CPython 3.12.3, release profile; best of seven rounds (fifteen for the one-off scripts, which ran beside other jobs), the paths in alternation.

- **Crossing cost.** Draining the first 100,000 primes with one native call per term (`next_batch(1)`, which stands in for `__next__`) took 28.4 ms, against 9.2 ms in batches and 36.1 ms in pure Python: the calls, not the sieve, dominate design 1. A call that finds its stream ended, and so does no work, costs 0.19 µs (`next_batch`) or 0.12 µs (`next_record`).
- **Batches.** With batches of 64 terms that double up to 65,536, the public generators are 3.1 to 4.9 times faster than pure Python on runs of primes, 3.8 to 24 times on the semiprimes and 16 to 21 times on the 3-almost primes, and a caller that takes a few terms pays for at most 64. Yielding the terms of a batch one by one costs the same as `yield from` the batch (91 and 92 ns per prime over a million primes, sieve included).
- **Shortest calls.** Building a stream and draining it costs about 2 µs. With limit 2 for the primes and 4 or 5 for the semiprimes, the Python generators return sooner: Python took 0.41 to 0.89 times as long as the stream. From limits 3 and 6 on, the streams were faster on every call measured. The Python sieve of the other k-almost primes took 3.6 to 5.0 times as long as a stream already at its first term, 2^k (k = 3 to 6).
- **Linear recurrences.** A term of a linear recurrence costs Python one or a few big-integer additions, and converting it from Rust costs more. Drained as `ceexp` would drain it, the native stream took 1.7 to 8.3 times as long as the Python generator, from 100 to 10,000 terms.

## Decision

1. **The public generators stay Python generator functions**, with their signatures, their laziness, their argument checks and their error messages. They are still generator objects: `inspect.isgenerator` holds, `close` and `throw` act on them as before, and a value sent into one is ignored, because `ceexp.generators._streams.native_terms` yields each term of a batch instead of delegating to the list.
2. **Native streams hold the state.** `PrimeStream`, `AlmostPrimeStream`, `RecordStream` and `RecurrenceStream` (`rust/ceexp_core/src/generators.rs`) are frozen PyO3 classes around a lock, and their methods release the GIL. `native_terms` asks for 64 terms, doubles each batch up to 65,536, and stops at the first short batch. A record stream returns one record per call.
3. **Python takes over on refusal.** When a stream refuses a batch (a term past `2^64 − 1`, a failed allocation), the generator yields the rest of the sequence from its Python code, after skipping the terms already yielded. A stream that raised once refuses every later call, because it may have advanced past terms it never returned.
4. **Linear recurrences are not forwarded.** `iter_linear_recurrence` and `iter_kbonacci` keep their Python loops. Their kernel stays in the contract, tested against Python, for a later function that needs only selected terms.
5. **The streams start at measured limits:** 3 for the primes, 6 for the semiprimes (those of Z[1/b] included), and the first term `2^k` for the other k-almost primes. The decimal levels `D_k` are lists, so their kernels are plain functions.

## Consequences

- The public API, the sequences and the exceptions do not change. `tests/test_native_generators.py` and `tests/test_native_dispatch.py` check the parity, the dispatch and the generator protocol, and 268 calls gave the same terms, exceptions and messages as the Python code of `v2.5.0`.
- One difference remains, in the stream's favour. With a limit up to `2 · segment_size`, the Python `iter_primes` delegates to a list, so in `v2.5.0` sending it a value other than `None` raised `AttributeError`. The stream path ignores the value, as every other generator of the module does.
- A stream may compute more terms than the caller takes: at most one batch, so at most 65,536 terms, which also bounds the memory of a batch.
- A refusal midway costs a second run of the Python generator over the terms already yielded. The refusals that can occur midway (past `2^64 − 1`, a failed allocation) are out of reach in practice.
- A lock serializes the calls on one stream. A Python generator cannot run in two threads at once anyway, so the lock matters only for code that calls a stream directly.
- Records stay one per call. A batch of records would save about 0.1 µs of call per record, while records 101 to 200 of τ take 1.3 ms each on average.
- **When to revisit.** If callers need whole arrays of terms (for instance, to fill a NumPy array), a function that returns batches as lists or buffers would skip the `yield` per term; the streams already provide them.

## Alternatives Considered

- **Native iterators (design 1).** Rejected: the call per term gives up most of the gain, and the objects would not be generators (`inspect.isgenerator`, `send`, `throw`, `gi_frame`), which the "full compatibility" of #260 rules out.
- **Whole sequences (design 3).** Rejected: the unbounded generators, the most common use (`take(iter_primes(), n)`), would stay in Python.
- **Forward the linear recurrences.** Rejected by the measurement above.
- **A fixed batch size.** A large first batch makes short prefixes pay for terms they never use; a small one pays the cost of a call for every few terms. Doubling from 64 to 65,536 bounds both.
