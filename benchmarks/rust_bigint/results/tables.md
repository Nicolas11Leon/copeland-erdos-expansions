results compared: 187 over 39 (op, size) cases; mismatches: 0

### mul

| digits | python-int | gmpy2 | num-bigint | dashu | malachite | best Rust vs GMP |
|---|---|---|---|---|---|---|
| 1,000 | 13 µs | 2.44 µs | 3 µs | 3 µs | 2 µs | 0.82× |
| 10,000 | 526 µs | 66.8 µs | 135 µs | 113 µs | 81 µs | 1.2× |
| 100,000 | 20.6 ms | 1.72 ms | 4.28 ms | 4.69 ms | 955 µs | 0.56× |
| 1,000,000 | 939 ms | 21.5 ms | 144 ms | 89.5 ms | 11.3 ms | 0.53× |
| 10,000,000 | 38.3 s | 347 ms | 3.77 s | 1.09 s | 189 ms | 0.54× |

### divrem

| digits | python-int | gmpy2 | num-bigint | dashu | malachite | best Rust vs GMP |
|---|---|---|---|---|---|---|
| 1,000 | 20.8 µs | 3.92 µs | 8 µs | 5 µs | 5 µs | 1.3× |
| 10,000 | 1.08 ms | 155 µs | 288 µs | 215 µs | 175 µs | 1.1× |
| 100,000 | 46.9 ms | 4.35 ms | 11.8 ms | 8.05 ms | 3.97 ms | 0.91× |
| 1,000,000 | 1.91 s | 62 ms | 356 ms | 281 ms | 49 ms | 0.79× |
| 10,000,000 | — | 930 ms | 10.2 s | 5.57 s | 642 ms | 0.69× |

### gcd

| digits | python-int | gmpy2 | num-bigint | dashu | malachite | best Rust vs GMP |
|---|---|---|---|---|---|---|
| 1,000 | 60.6 µs | 20.6 µs | 196 µs | 36 µs | 25 µs | 1.2× |
| 10,000 | 1.96 ms | 785 µs | 11.9 ms | 1.15 ms | 882 µs | 1.1× |
| 100,000 | 191 ms | 30.2 ms | 1.16 s | 51.8 ms | 28.6 ms | 0.95× |
| 1,000,000 | 18.8 s | 692 ms | — | 4.53 s | 707 ms | 1× |
| 10,000,000 | — | 11.7 s | — | — | 9.81 s | 0.84× |

### isqrt

| digits | python-int | gmpy2 | num-bigint | dashu | malachite | best Rust vs GMP |
|---|---|---|---|---|---|---|
| 1,000 | 29.9 µs | 2.1 µs | 34 µs | 3 µs | 2 µs | 0.95× |
| 10,000 | 1.53 ms | 73 µs | 2.16 ms | 146 µs | 100 µs | 1.4× |
| 100,000 | 62.9 ms | 2.83 ms | 115 ms | 5.6 ms | 3.26 ms | 1.2× |
| 1,000,000 | 2.6 s | 49.6 ms | 4.96 s | 192 ms | 47.7 ms | 0.96× |
| 10,000,000 | — | 751 ms | — | 4.5 s | 482 ms | 0.64× |

### from_dec

| digits | python-int | gmpy2 | num-bigint | dashu | malachite | best Rust vs GMP |
|---|---|---|---|---|---|---|
| 1,000 | 8.46 µs | 3.72 µs | 4 µs | 3 µs | 2 µs | 0.54× |
| 10,000 | 450 µs | 97.5 µs | 149 µs | 146 µs | 103 µs | 1.1× |
| 100,000 | 22.8 ms | 3 ms | 12.2 ms | 5.34 ms | 2.63 ms | 0.88× |
| 1,000,000 | 873 ms | 54.1 ms | 1.31 s | 175 ms | 43.5 ms | 0.8× |
| 10,000,000 | 36.4 s | 888 ms | — | 3.65 s | 562 ms | 0.63× |

### to_dec

| digits | python-int | gmpy2 | num-bigint | dashu | malachite | best Rust vs GMP |
|---|---|---|---|---|---|---|
| 1,000 | 17 µs | 5.95 µs | 23 µs | 10 µs | 6 µs | 1× |
| 10,000 | 2.33 ms | 162 µs | 470 µs | 287 µs | 213 µs | 1.3× |
| 100,000 | 54.8 ms | 5.44 ms | 12.1 ms | 9.69 ms | 7.03 ms | 1.3× |
| 1,000,000 | 811 ms | 123 ms | 377 ms | 341 ms | 122 ms | 0.99× |
| 10,000,000 | 14.5 s | 2.31 s | 13.2 s | 10.5 s | 1.64 s | 0.71× |

### conv

| digits | python-int | gmpy2 | num-bigint | dashu | malachite | best Rust vs GMP |
|---|---|---|---|---|---|---|
| 1,000 | 1.29 µs | 2.02 µs | 1 µs | 0 µs | 0 µs | 0× |
| 10,000 | 8.74 µs | 13.8 µs | 8 µs | 1 µs | 2 µs | 0.072× |
| 100,000 | 76.9 µs | 158 µs | 78 µs | 10 µs | 19 µs | 0.063× |
| 1,000,000 | 883 µs | 1.52 ms | 814 µs | 104 µs | 223 µs | 0.068× |
| 10,000,000 | 9.34 ms | 16.8 ms | 7.8 ms | 1.43 ms | 3.21 ms | 0.085× |

### e

| digits | python-int | gmpy2 | num-bigint | dashu | malachite | best Rust vs GMP |
|---|---|---|---|---|---|---|
| 1,000 | 311 µs | 367 µs | 68 µs | 49 µs | 47 µs | 0.13× |
| 10,000 | 6.9 ms | 3.27 ms | 1.41 ms | 1.12 ms | 1 ms | 0.31× |
| 100,000 | 168 ms | 32.5 ms | 38.7 ms | 33.6 ms | 16.8 ms | 0.52× |
| 1,000,000 | 5.33 s | 501 ms | 1.19 s | 1.02 s | 250 ms | 0.5× |

