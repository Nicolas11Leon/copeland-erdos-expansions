# Readers and Buffers: Long Results Without Lists of `int`s

Some results of `ceexp` are long: millions of terms of an expansion in a `.ceexp` v3 container, or millions of primes and radicals. Python holds each value as an `int` object of 28 bytes or more, plus 8 bytes for its slot in a list or tuple, and building that object costs time: decoding it from a container, or receiving it from a Rust kernel. This guide shows the interfaces that keep the values compact until they are needed, and what each step costs: opening, consuming, and converting to Python objects.

Every example below is a doctest. `tests/test_readers_and_buffers.py` runs them in each job of the continuous integration, with and without `ceexp-core`, and the results are the same in all of them.

## 1. Containers Read Block by Block

A checkpointed container, written by `to_ceexp(cert, block_size=...)` or `CeexpBlockWriter` (ADR-0014), splits the terms into blocks of `block_size` terms. Each block has its own digest, and one Merkle root covers the digests.

```pycon
>>> import ceexp
>>> cert = ceexp.certify_expansion("continued_fraction", ceexp.copeland_erdos_digits(600))
>>> len(cert.terms)
562
>>> data = ceexp.to_ceexp(cert, block_size=64)
```

### 1.1. Open the Reader Once

`CeexpReader` checks the envelope digest, parses the header and checks the Merkle root once. `verify_block(i)` then hashes and decodes block `i` alone.

```pycon
>>> reader = ceexp.CeexpReader(data)
>>> reader.term_count, reader.block_size, reader.block_count
(562, 64, 9)
>>> block = reader.verify_block(3)
>>> block.ok, block.start_index, block.term_count
(True, 192, 64)
>>> block.terms == cert.terms[192:256]
True
```

`verify_ceexp_block(data, i)` returns the same result, but it parses the header and checks the root again at every call. Keep it for a single query, and open a reader for several ([Section 4](#4-what-each-step-costs)).

```pycon
>>> ceexp.verify_ceexp_block(data, 3) == block
True
```

### 1.2. A Window of Terms

`read_terms(start, stop)` returns the terms of indices `start` to `stop - 1`. It verifies and decodes the blocks that hold them, and no other block: the term of index `k` is in block `k // block_size`.

```pycon
>>> reader.read_terms(250, 256)
(12, 1, 15, 10, 1, 1)
>>> 250 // reader.block_size, 255 // reader.block_size
(3, 3)
>>> reader.read_terms(250, 256) == cert.terms[250:256]
True
>>> reader.read_terms(500) == cert.terms[500:]
True
>>> reader.read_terms() == cert.terms
True
```

A window that leaves the terms raises `IndexError`:

```pycon
>>> reader.read_terms(560, 563)
Traceback (most recent call last):
    ...
IndexError: terms 560 to 563 out of range for 562 terms
```

A damaged block fails the windows that hold it, and only those. Here the last byte of the container, in block 8, changes:

```pycon
>>> damaged = bytearray(data)
>>> damaged[-1] ^= 1
>>> broken = ceexp.CeexpReader(damaged)
>>> broken.read_terms(0, 512) == cert.terms[:512]
True
>>> broken.read_terms(500, 520)
Traceback (most recent call last):
    ...
ValueError: .ceexp v3 block 8: block SHA-256 mismatch
>>> broken.verify_block(8).detail
'block SHA-256 mismatch'
```

`from_ceexp` reads the whole body and checks every block against its digest, so it refuses the whole container:

```pycon
>>> ceexp.from_ceexp(damaged)
Traceback (most recent call last):
    ...
ValueError: .ceexp v3 checkpoint block SHA-256 mismatch
```

### 1.3. Every Block in Turn

`iter_blocks()` verifies the blocks one after the other, as `verify_block` does, and holds the terms of one block at a time. It suits a pass over the terms of a container too long to decode at once:

```pycon
>>> total = 0
>>> for block in reader.iter_blocks():
...     total += sum(block.terms)
>>> total == sum(cert.terms)
True
```

Each block is checked against its digest, and the Merkle root that the reader checked covers the digests. The reader reads neither the interval section nor every term at once, so it does not recompute `terms_sha256`: `from_ceexp` and `scripts/verify_ceexp.py` do, from all the terms.

### 1.4. Writing in Pieces

`CeexpBlockWriter` writes the same container from terms that arrive in pieces, holding the terms of one block, the encoded body and the entry of each block. For the same fields, terms and `block_size`, its bytes are those of `to_ceexp`:

```pycon
>>> writer = ceexp.CeexpBlockWriter(
...     algorithm=cert.algorithm, lo_num=cert.lo_num, hi_num=cert.hi_num, den=cert.den,
...     digits=cert.digits, block_size=64, ceexp_version=cert.ceexp_version, engine=cert.engine,
... )
>>> for start in range(0, len(cert.terms), 100):
...     writer.write(cert.terms[start : start + 100])
>>> writer.term_count
562
>>> writer.finish() == data
True
```

`finish_into(fp)` writes the container to a binary file instead, without a copy of the body.

## 2. Primes as a Buffer

`primes_up_to_buffer(limit)` returns the primes of `primes_up_to(limit)` as a read-only `memoryview` of format `"Q"`: unsigned 64-bit integers, 8 bytes per prime, and no `int` per prime until one is read. With `ceexp-core`, the view is over the bytes that the Rust sieve fills.

```pycon
>>> primes = ceexp.primes_up_to_buffer(1_000_000)
>>> primes.format, primes.itemsize, primes.readonly, len(primes)
('Q', 8, True, 78498)
```

The primes are sorted, so two bisections count those of an interval. Each reads about 17 primes of the 78,498:

```pycon
>>> import bisect
>>> bisect.bisect_right(primes, 600_000) - bisect.bisect_left(primes, 500_000)
7560
```

A window is a slice of the view, over the same memory:

```pycon
>>> window = primes[1000:1005]
>>> window.tolist()
[7927, 7933, 7937, 7949, 7951]
>>> window.obj is primes.obj
True
```

One pass, such as a sum or the largest gap, builds one `int` at a time and keeps none:

```pycon
>>> sum(primes)
37550402023
>>> max(b - a for a, b in zip(primes, primes[1:]))
114
```

A `memoryview` cannot be pickled. `array("Q", view)` copies the primes into an object that can, still at 8 bytes per prime:

```pycon
>>> import pickle
>>> from array import array
>>> copy = array("Q", primes)
>>> pickle.loads(pickle.dumps(copy)) == copy
True
```

`numpy.frombuffer(primes, dtype=numpy.uint64)` reads the same memory without a copy, for those who have NumPy; `ceexp` does not depend on it.

**Operators and analyzers.** The functions of `ceexp.operators` and `ceexp.analyzers` that read a sequence of integers take `primes` as it is. With `ceexp-core`, those with a Rust kernel read an `array` or a `memoryview` of integers a window of at most 65,536 elements at a time, or only as far as `max_terms` and `max_digits` ask; only `analyze_modular_thermometer` builds a list of all the elements, about 40 bytes each, for the time of the call.

```pycon
>>> from ceexp.operators import concat_digits
>>> concat_digits(primes, max_digits=30)
'235711131719232931374143475359'
```

**When to convert.** Each access by index builds a new `int`. A loop that reads the same primes many times is faster on `primes.tolist()`, which builds them once ([Section 4](#4-what-each-step-costs)).

## 3. Radicals as a Buffer

`rad_sequence_buffer(seq)` (in `ceexp.operators`) returns the radicals of `rad_sequence(seq)`, in the same order, as a read-only `memoryview` of format `"Q"`. With `ceexp-core`, the Rust kernel of `rad_sequence` computes the radicals of an exact `range`, `tuple` or `list`, or of an `array` or `memoryview` of integers, a window of 65,536 terms at a time, and its values go to the buffer without a list of the whole sequence.

```pycon
>>> from ceexp.operators import rad_sequence, rad_sequence_buffer
>>> rads = rad_sequence_buffer(range(1, 13))
>>> rads.format, rads.readonly
('Q', True)
>>> rads.tolist()
[1, 2, 3, 2, 5, 6, 7, 2, 3, 10, 11, 6]
>>> rads.tolist() == list(rad_sequence(range(1, 13)))
True
```

An integer `n` is squarefree when `rad(n) == n`; there are 61 up to 100:

```pycon
>>> rads = rad_sequence_buffer(range(1, 101))
>>> sum(r == n for n, r in enumerate(rads, start=1))
61
```

The errors are those of `array("Q", rad_sequence(seq))`, at the same term: `rad` refuses a term below 1, and a radical of `2**64` or more does not fit in the buffer.

```pycon
>>> rad_sequence_buffer([6, 0, 10])
Traceback (most recent call last):
    ...
ValueError: rad(n) requires n >= 1
>>> rad_sequence_buffer([2 * 3 * 5 * 7 * 11 * 13 * 17 * 19 * 23 * 29 * 31 * 37 * 41 * 43 * 47 * 53])
Traceback (most recent call last):
    ...
OverflowError: ...
```

## 4. What Each Step Costs

`benchmarks/bench_readers_and_buffers.py` times the calls of this guide in fresh processes, on one core of an i5-10300H with `MALLOC_MMAP_THRESHOLD_=131072`: the best of 7 rounds, each round the best call of a batch of at least 50 ms. The medians are within 5 % of these times, and the A/A controls range from 0.944 to 1.031. `rust` has the bridge of this release (contract version 13); `stdlib` has neither the bridge nor `gmpy2`. Each ratio compares a call with the one above it.

**Containers.** 100,000 continued-fraction terms in 98 blocks of 1,024 terms:

| Call | `rust` | `stdlib` |
| :--- | ---: | ---: |
| `verify_ceexp_block`, 1 block | 758.5 µs | 949.2 µs |
| `CeexpReader`, then `verify_block`, 1 block | 757.9 µs (1.00×) | 926.1 µs (1.02×) |
| `verify_ceexp_block`, 4 blocks | 3.01 ms | 3.70 ms |
| `CeexpReader`, then `verify_block`, 4 blocks | 943.9 µs (3.19×) | 1.59 ms (2.33×) |
| `verify_ceexp_block`, 16 blocks | 12.47 ms | 15.06 ms |
| `CeexpReader`, then `verify_block`, 16 blocks | 1.76 ms (7.09×) | 4.42 ms (3.41×) |
| `from_ceexp`, then a window of 100 terms | 9.80 ms | 37.73 ms |
| `CeexpReader`, then `read_terms` of 100 terms | 752.0 µs (13.0×) | 931.7 µs (40.5×) |
| `CeexpReader`, then `iter_blocks` and a sum of the terms | 7.60 ms (1.29×) | 24.51 ms (1.54×) |

Opening the reader costs about as much as one call of `verify_ceexp_block`: both parse the header and check the Merkle root over the 98 digests. After that, each block costs its own digest and decoding, about 65 µs with the bridge and 225 µs without it. A window of terms costs the opening and the blocks that hold it, so it stays cheap however long the container is, while `from_ceexp` decodes and checks every term.

**Primes.** The 283,146 primes up to 4,000,000:

| Call | `rust` | `stdlib` |
| :--- | ---: | ---: |
| `primes_up_to`, a list | 9.39 ms | 151.51 ms |
| `primes_up_to_buffer` | 1.52 ms (6.17×) | 94.05 ms (1.61×) |
| `sum` over the list | 2.03 ms | 2.04 ms |
| `sum` over the buffer | 4.69 ms (0.43×) | 4.71 ms (0.43×) |
| two bisections on the list | 0.5 µs | 0.5 µs |
| two bisections on the buffer | 1.1 µs (0.44×) | 1.1 µs (0.44×) |
| 100,000 reads at random positions from the list | 8.87 ms | 8.61 ms |
| the same reads from the buffer | 6.75 ms (1.31×) | 6.63 ms (1.30×) |
| `primes_up_to`, a list | 9.39 ms | 151.51 ms |
| `primes.tolist()` | 7.40 ms (1.27×) | 7.37 ms (20.54×) |

Every value read from a buffer is a new `int`, so one pass over the buffer takes 2.3 times as long as over the list, whose `int`s exist already. Random reads went the other way, probably because the 2.2 MiB of the buffer fit in the cache of the processor (8 MiB) and the list with its `int`s, about 9.7 MiB, does not. `tolist()` builds the list from the buffer faster than `primes_up_to` builds it from the sieve, much faster without the bridge.

**Radicals.** The radicals of `range(1, 400_001)`:

| Call | `rust` | `stdlib` |
| :--- | ---: | ---: |
| `list(rad_sequence(...))` | 32.29 ms | 1,590.22 ms |
| `rad_sequence_buffer(...)` | 22.55 ms (1.43×) | 1,593.56 ms (1.00×) |
| `sum` over the list | 2.92 ms | 2.91 ms |
| `sum` over the buffer | 6.65 ms (0.44×) | 6.67 ms (0.44×) |

Without the bridge both compute every radical with `rad` in Python, and the buffer saves memory, not time.

**Memory.** The peak that `tracemalloc` traces while a call builds its result:

| Result | `rust` | `stdlib` |
| :--- | ---: | ---: |
| `primes_up_to` | 9.72 MiB | 13.58 MiB |
| `primes_up_to_buffer` | 2.52 MiB | 6.00 MiB |
| `list(rad_sequence(...))` | 14.28 MiB | 15.24 MiB |
| `rad_sequence_buffer(...)` | 7.11 MiB | 3.14 MiB |

A buffer holds 8 bytes per value: 2.16 MiB for the primes and 3.05 MiB for the radicals. The rest of each peak is the work of building it. With the bridge, `rad_sequence_buffer` also holds the list of `int`s of one window of 65,536 radicals, which the kernel returns, while it grows its array.
