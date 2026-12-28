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

### 1.5. Choosing the Block Size

The block size changes the length of the container and the time of a query, never the terms. Each block starts its encoding anew and adds an entry with its digest to the header, which the reader parses and checks when it opens the container: small blocks make a longer container that takes longer to open. And a query verifies and decodes whole blocks, however few terms it asks for: large blocks make it slower.

```pycon
>>> long = ceexp.certify_expansion("continued_fraction", ceexp.copeland_erdos_digits(5_000))
>>> archives = {size: ceexp.to_ceexp(long, block_size=size) for size in (32, 256, 2_048)}
>>> len(archives[32]) > 3 * len(archives[256]) > 3 * len(archives[2_048])
True
>>> [ceexp.CeexpReader(data).block_count for data in archives.values()]
[152, 19, 3]
>>> {ceexp.CeexpReader(data).read_terms(2_000, 2_003) for data in archives.values()}
{(1, 2, 1)}
```

The same 20,000 continued-fraction terms of the Copeland–Erdős constant, and 1,000 queries of three terms at random positions of an open reader (`benchmarks/bench_usage_guides.py blocks`; medians of 7 fresh processes on an i5-10300H, and under each query the median and the 95th percentile; `rust` has the bridge, `stdlib` neither the bridge nor `gmpy2`):

| Terms per block | Bytes | Open the reader | A query, `rust` | A query, `stdlib` | `from_ceexp`, `rust` | `stdlib` |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 32 | 132,077 | 4.2 ms | 10 µs, 19 µs | 17 µs, 32 µs | 9.3 ms | 15.6 ms |
| 256 | 38,744 | 0.56 ms | 25 µs, 34 µs | 70 µs, 89 µs | 3.5 ms | 9.3 ms |
| 1,024 | 28,493 | 0.17 ms | 71 µs, 84 µs | 252 µs, 286 µs | 2.8 ms | 9.1 ms |
| 2,048 | 26,738 | 0.10 ms | 131 µs, 156 µs | 497 µs, 582 µs | 2.7 ms | 8.7 ms |
| 8,192 | 25,511 | 0.05 ms | 476 µs, 525 µs | 1,910 µs, 2,372 µs | 2.5 ms | 8.5 ms |
| no blocks | 24,852 | | | | 1.9 ms | 7.8 ms |

- **Start with 256** for a container that you will query. It is 1.45 times as long as with 2,048, and a query takes a fifth to a seventh of the time.
- **Take 32** when one open reader answers hundreds of short queries. Against 256, each query saves 15 µs with the bridge and 53 µs without it, but the container is 3.4 times as long and takes 3.7 ms more to open: what 250 queries save with the bridge, and 70 without it.
- **Take 2,048 or more** when the container is read from end to end, or answers a query or two each time it is opened. `CeexpBlockWriter` writes 8,192 terms per block unless told otherwise.
- **Take no blocks** when only `from_ceexp` will read the container. That is what `to_ceexp` writes without `block_size`: the shortest container, which `CeexpReader` does not open.

Longer containers want larger blocks. Opening takes about 7 µs per block, and a query about 0.24 µs per term of the block that it decodes, or 0.06 µs with the bridge. So with `N` terms and `q` short queries each time the container is opened, the total time is least near `sqrt(30 * N / q)` terms per block, and near twice that with the bridge.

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

`benchmarks/bench_readers_and_buffers.py` times the calls of this guide in fresh processes, on one core of an i5-10300H with `MALLOC_MMAP_THRESHOLD_=131072`: the best of 7 rounds, each round the best call of a batch of at least 50 ms. The medians are within 8 % of these times, those of the reads at random positions within 20 %, and the A/A controls range from 0.917 to 1.048. `rust` has the bridge of this release (contract version 14); `stdlib` has neither the bridge nor `gmpy2`. Each ratio compares a call with the one above it.

**Containers.** 100,000 continued-fraction terms in 98 blocks of 1,024 terms:

| Call | `rust` | `stdlib` |
| :--- | ---: | ---: |
| `verify_ceexp_block`, 1 block | 772.8 µs | 960.6 µs |
| `CeexpReader`, then `verify_block`, 1 block | 773.7 µs (1.00×) | 950.5 µs (1.01×) |
| `verify_ceexp_block`, 4 blocks | 3.08 ms | 3.84 ms |
| `CeexpReader`, then `verify_block`, 4 blocks | 967.3 µs (3.19×) | 1.64 ms (2.34×) |
| `verify_ceexp_block`, 16 blocks | 12.54 ms | 15.59 ms |
| `CeexpReader`, then `verify_block`, 16 blocks | 1.79 ms (7.02×) | 4.54 ms (3.43×) |
| `from_ceexp`, then a window of 100 terms | 10.03 ms | 39.10 ms |
| `CeexpReader`, then `read_terms` of 100 terms | 776.1 µs (12.9×) | 960.7 µs (40.7×) |
| `CeexpReader`, then `iter_blocks` and a sum of the terms | 7.84 ms (1.28×) | 25.11 ms (1.56×) |

Opening the reader costs about as much as one call of `verify_ceexp_block`: both parse the header and check the Merkle root over the 98 digests. After that, each block costs its own digest and decoding, about 65 µs with the bridge and 235 µs without it. A window of terms costs the opening, about 7 µs for each block of the container, and the blocks that hold it, while `from_ceexp` decodes and checks every term.

**Primes.** The 283,146 primes up to 4,000,000:

| Call | `rust` | `stdlib` |
| :--- | ---: | ---: |
| `primes_up_to`, a list | 9.65 ms | 156.37 ms |
| `primes_up_to_buffer` | 1.54 ms (6.27×) | 94.21 ms (1.66×) |
| `sum` over the list | 2.07 ms | 2.11 ms |
| `sum` over the buffer | 4.72 ms (0.44×) | 4.73 ms (0.45×) |
| two bisections on the list | 0.5 µs | 0.5 µs |
| two bisections on the buffer | 1.2 µs (0.43×) | 1.2 µs (0.42×) |
| 100,000 reads at random positions from the list | 9.20 ms | 9.42 ms |
| the same reads from the buffer | 7.93 ms (1.16×) | 7.93 ms (1.19×) |
| `primes_up_to`, a list | 9.65 ms | 156.37 ms |
| `primes.tolist()` | 7.74 ms (1.25×) | 7.66 ms (20.43×) |

Every value read from a buffer is a new `int`, so one pass over the buffer takes 2.3 times as long as over the list, whose `int`s exist already. Random reads went the other way, probably because the 2.2 MiB of the buffer fit in the cache of the processor (8 MiB) and the list with its `int`s, about 9.7 MiB, does not. `tolist()` builds the list from the buffer faster than `primes_up_to` builds it from the sieve, much faster without the bridge.

**Radicals.** The radicals of `range(1, 400_001)`:

| Call | `rust` | `stdlib` |
| :--- | ---: | ---: |
| `list(rad_sequence(...))` | 31.18 ms | 1,623.18 ms |
| `rad_sequence_buffer(...)` | 22.56 ms (1.38×) | 1,607.69 ms (1.01×) |
| `sum` over the list | 3.04 ms | 2.96 ms |
| `sum` over the buffer | 6.72 ms (0.45×) | 6.84 ms (0.43×) |

Without the bridge both compute every radical with `rad` in Python, and the buffer saves memory, not time.

The same in a process that does nothing else, with its resident peak, for the 300,000 radicals of `range(1, 300_001)` (`benchmarks/bench_usage_guides.py radicals`, medians of 11 processes):

| Result | `rust` | Peak | `stdlib` | Peak |
| :--- | ---: | ---: | ---: | ---: |
| `list(rad_sequence(...))` | 22.5 ms | 34.7 MiB | 1,083 ms | 32.2 MiB |
| `rad_sequence_buffer(...)` | 18.4 ms | 30.1 MiB | 1,113 ms | 23.1 MiB |

**Memory.** The peak that `tracemalloc` traces while a call builds its result:

| Result | `rust` | `stdlib` |
| :--- | ---: | ---: |
| `primes_up_to` | 9.72 MiB | 13.58 MiB |
| `primes_up_to_buffer` | 2.52 MiB | 6.00 MiB |
| `list(rad_sequence(...))` | 14.28 MiB | 15.24 MiB |
| `rad_sequence_buffer(...)` | 7.11 MiB | 3.14 MiB |

A buffer holds 8 bytes per value: 2.16 MiB for the primes and 3.05 MiB for the radicals. The rest of each peak is the work of building it. With the bridge, `rad_sequence_buffer` also holds the list of `int`s of one window of 65,536 radicals, which the kernel returns, while it grows its array.
