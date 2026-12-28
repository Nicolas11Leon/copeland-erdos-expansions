# ADR-0008: Operators Read Lists, Tuples and Ranges Ahead in Native Windows, with Optional Rayon Threads

- **Status:** Accepted; amended on 2026-12-28 for arrays and views ([Amendment](#amendment-2026-12-28-arrays-and-views-of-integers))
- **Date:** 2026-12-14
- **Issues:** #261 (R4.2), epic #240; follows [ADR-0004](0004-nucleo-rust-opcional-ceexp-core.md) and [ADR-0007](0007-generadores-python-sobre-streams-nativos.md)

## Context

Issue #261 asks to port `ceexp.operators`, the positional and modular operators, to Rust with `rayon`. The module has three kinds of functions:

- **Scalars:** `rad`, `modular_power_residue` (and, through it, `normalized_residue_fraction` and `mobius_teichmuller_antiseq`) and `format_in_base`.
- **Lazy operators:** the generator functions `rad_sequence`, `diag_rad`, `iter_modular_residue` and `extinction_mask`, which map each term of an iterable; and `interleave`, `diag_add` and `diag_mul`, which cost one Python operation per term.
- **Digit builders:** `concat_digits`, `pad_const`, `pad_linear`, `pad_func`, `cross_pad`, `hex_combine`, `staircase_digits` and `radical_embed_digits`, which return one string, and `engel_dual_fraction` and `engel_dual_digits`, which return a `Fraction` and its digits.

Threads need many terms at once, but a lazy operator reads one term each time the caller asks for one. Reading ahead from an arbitrary iterable takes terms the caller has not asked for: a generator shared with other code loses them, and its body, or the `__iter__` and `__getitem__` of a subclass, runs and raises earlier than in `v2.5.0`. The epic asks for the Python API to stay intact, with the results of `v2.5.0` bit for bit.

Three designs were possible:

1. **Term by term.** Each term crosses to Rust on its own, through the scalar kernels: no reading ahead and no threads.
2. **Read ahead from every iterable.** The lazy operators take batches with `islice` and compute each batch in Rust, on several threads.
3. **Read ahead only where the caller cannot tell.** An exact `list`, `tuple` or `range` is read by index, without running Python code and without consuming anything. The lazy operators read those ahead, a window at a time, and every other iterable one term at a time.

## Measurement

Harness: `benchmarks/bench_native_operators.py`, with its tables in the [contract](../native/contract.md#contract-version-9), and one-off scripts for the thresholds. Conditions: Intel Core i5-10300H (4 cores, 8 threads), Linux, CPython 3.12.3, release profile; the paths in alternation, best of three to nine rounds.

- **Crossing cost.** A call into a kernel costs about 0.5 µs with its conversions, more than Python needs for the cheapest terms. The radical of an integer below 2^7 takes Python 0.16 to 0.62 µs by trial division, against 0.52 to 0.99 µs through the kernel; from 2^7 on the kernel wins (0.60 against 0.71 µs at 8 bits, 0.60 against 2.39 µs at 16 bits), and the gap grows with the size, since Python divides up to the square root. `pow(b, n, n)` is one C call, so its kernel wins only from about 2^12 (1.13 to 1.18 against 1.42 to 1.70 µs at 16 bits, 3.5 to 3.8 against 13 to 14 µs at 64 bits). Digits in a base other than 10 cost Python one `divmod` each: the kernel wins from five digits, and past 64 bits by far, with the subquadratic conversion of `dashu` (a 4,096-bit integer in base 2: 12.0 µs against 3.38 ms).
- **Windows.** Over 2 to 12 elements, the Python loops of `rad_sequence`, `iter_modular_residue` and `diag_rad` returned sooner than a window (0.85 to 7.3 µs against 2.6 to 5.6 µs). At 16 elements the windows were about as fast as Python (4.31 against 4.67 µs, 4.48 against 4.38 µs, 6.42 against 11.47 µs), and faster beyond: over ranges and lists of 1,000 to 100,000 elements, 4.0 to 86 times faster than Python.
- **Digit builders.** A builder makes one call for the whole string. With one term, or `radical_embed_digits(1)`, the call costs up to 0.4 µs more than the Python loop (1.34 against 0.93 µs for `concat_digits`, 0.92 against 0.87 µs for `radical_embed_digits`). From three terms on, and from `n = 10`, the kernels were faster: 1.1 to 2.2 times on three to ten terms and on `n = 10` and 210, and 5.5 to 280 times on the long strings of the contract tables.
- **Threads.** Single windows, timed in two runs on the 8 threads of the machine and on one (`RAYON_NUM_THREADS=1`): at 1,024 terms the pool computed the radicals of 33-bit integers 4.4 to 5.2 times faster (1.07 to 1.27 ms against 5.57 to 5.59 ms), while on the cheapest terms, the residues and radicals of the integers up to 1,024, it took from 7 µs longer to 6 µs less than one thread, on windows of about 100 µs. At 4,096 and 65,536 terms the pool was faster on all of them: 1.7 to 3.1 times on the cheapest terms, 4.7 to 5.7 times on 33-bit integers. Over whole calls of 5,000 to 100,000 elements, the lazy operators ran 1.4 to 4.1 times faster on 8 threads than on one.

## Decision

1. **The lazy operators read ahead only an exact `list`, `tuple` or `range`** of at least 16 elements (`WINDOW_MIN_LENGTH`): a window of 64 elements, then of twice as many each time, up to 65,536. Every other iterable (iterators, generators, subclasses, sets, dictionaries, shorter sequences) is read one term at a time, as in `v2.5.0`, and each term reaches the scalar kernels above their thresholds. Nothing is read before the caller asks for the first term.
2. **A window stops before the first element its kernel does not take** (an element that is not exactly an `int`, or lies outside `[1, 2^64 − 1]`). Python computes that term, or raises its exception, which ends the generator as in `v2.5.0`; the next window starts after it.
3. **The digit builders hand their whole `list`, `tuple` or `range` arguments to one kernel**, which reads only the elements the Python loop would reach. An element the kernel does not take fails the call only when the loop reaches it, and `ceexp` then runs the Python function, which formats the element or raises as before. `hex_combine` fails as soon as its loop reads such an element, because Python reduces `a % m` as it reads a term.
4. **The scalars forward from measured thresholds:** `rad(n)` from `n = 2^7` (`RAD_NATIVE_MIN`), the power residue from `n = 2^12` (`POW_NATIVE_MIN`), and `format_in_base` from five digits (`FORMAT_NATIVE_MIN_DIGITS`), in every base but 10, which keeps `str()`.
5. **Threads are a Cargo feature.** The feature `parallel`, on by default, spreads batches of 1,024 terms or more (`PARALLEL_MIN`) over a `rayon` thread pool of `ceexp-core`, built at the first such batch with `RAYON_NUM_THREADS` threads or one per logical CPU. The terms are the same, in the same order. Built without default features, `ceexp_core` runs every batch on the calling thread and starts no thread, as `wasm32` (#264) needs.
6. **Not forwarded:** `interleave`, `diag_add` and `diag_mul`, whose single Python operation per term costs less than a crossing; `pad_func` with an arbitrary gap function, which calls Python for every term; and `engel_dual_fraction` and `engel_dual_digits`, which work on `Fraction`s.

## Consequences

- The public API, the values, the exceptions and their messages do not change. `tests/test_native_operators.py` and `tests/test_native_dispatch.py` check the parity, the dispatch and the generator protocol, and 6,646 calls, 202 of which raise, gave the same values, exceptions and messages under `rust` and `auto` as the Python code of `v2.5.0`, except the one call written to show the difference below.
- **One difference remains.** A window holds the elements of a list as they were when it was read. A caller that changes an element of the list while a lazy operator runs over it, ahead of the term it has received, sees the old element in `ceexp` and the new one in `v2.5.0`. Elements appended to the list are read, as before: each window reads up to the length of the list at the time.
- A lazy operator may compute up to one window ahead of the caller: at most 64 terms before the caller has taken 64, and at most 65,536 later, which also bounds the memory of a window. Reading a `list`, `tuple` or `range` has no side effects, so the extra terms cost time only.
- A builder with one term, or the radical embedding of 1, costs up to 0.4 µs more than in `v2.5.0`.
- **Threads and `fork`.** The pool's threads live as long as the process, idle between batches. A child forked after the pool was built has none of them: `ceexp-core` detects the change of process and runs the child's batches on its own thread. Python 3.12 and later warn (`DeprecationWarning`) when a process with threads calls `os.fork()`, as with any library that starts native threads; the `spawn` and `forkserver` start methods of `multiprocessing` avoid both. A pool that cannot be built, for example where threads are not allowed, also leaves the batches on the calling thread.
- The thresholds are module constants, measured on one machine. They only choose the faster path: the results do not depend on them.

## Alternatives Considered

- **Term by term (design 1).** Rejected: no threads, and on the cheap terms the crossing per term costs more than the work. It remains the path of every iterable other than an exact `list`, `tuple` or `range`.
- **Read ahead from every iterable (design 2).** Rejected: it consumes terms and runs Python code earlier than `v2.5.0`, which changes what the caller observes.
- **The global `rayon` pool.** Rejected: a library that shares it with others cannot detect a forked child, and a child that hands it a batch waits forever.
- **A higher `PARALLEL_MIN`.** Not adopted: from 4,096 terms on the pool gains on the cheapest terms too, but windows of 1,024 and 2,048 costly terms would then run on one thread (4.4 to 5.2 times slower at 1,024 radicals of 33-bit integers), to save at most a few microseconds on cheap ones.
- **Threads in the digit builders.** Not adopted: a builder formats terms that cost a few nanoseconds each, and its cut at `max_terms` and `max_digits` is sequential.
- **NumPy arrays or the buffer protocol.** Rejected: NumPy is not a dependency of `ceexp` ([ADR-0002](0002-arquitectura-modular-stdlib-y-aceleracion-gmp.md)), and the operators take any iterable of `int`.

## Amendment (2026-12-28, arrays and views of integers)

`primes_up_to_buffer` (4.1.0) and `rad_sequence_buffer` (4.2.0) return a `memoryview` of 64-bit integers, and the operators read such a view, or an `array`, one element at a time in Python: over 4,096 and 50,000 primes, 3 to 41 times slower than over the same list, on x86_64 and aarch64 (#515). Reading an exact `array`, or a `memoryview` of one dimension, of integers runs no Python code and consumes nothing, so design 3 covers both.

- `ceexp` reads them ahead and gives the kernels lists of their elements: a window for the lazy operators, what the limits let it read for a digit builder. The kernels and their contract do not change.
- It does so from 16 elements on, and from 64 for the lazy operators, whose windows cost more here (below); shorter arrays and views stay in Python, which returns sooner.
- **No difference remains for them.** In 4.2.0 the lazy operators saw every change that the caller made to an array while they ran. They still do: with each term they read its elements again and compute it again if they have changed; the list and that second reading take about 70 ns per term. Lists keep the difference recorded above.
- The kernels could read the buffer itself, without a list. That changes the contract of the bridge, and is left for a later version. NumPy arrays are still read one element at a time; `memoryview(a)` of a one-dimensional array of integers takes the new path.
