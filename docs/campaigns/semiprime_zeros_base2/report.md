# Census of the semiprime zeros of g_2 (Phase 2 of #363, #448)

Every squarefree semiprime `n = pq` with `2 < p < q` and `n <= 100,000,000,000,000` with `g_2(n) = 0`, where
`g_b = mu * f_b` and `f_b(n) = b^n mod n` (Paper 19, `LP26s`), found by
`scripts/census_semiprime_zeros.py`, whose docstring proves the enumeration exhaustive:
`g_2(pq) = 0` exactly when `2^(pq) = 4 (mod pq)`, that is when `ord_p(2)` divides `q - 2` and
`ord_q(2)` divides `p - 2`, and every such `q` is enumerated by its order `d`, a divisor of
`p - 2`: from the prime factors of `2^d - 1` up to `d = 64`, and by a scan of the classes
`q = 1 (mod 2d)`, `q = 2 (mod ord_p(2))`, `q = +-1 (mod 8)` above.

## 7 zeros

| n | p | q | ord_p(2) | ord_q(2) |
| ---: | ---: | ---: | ---: | ---: |
| 20,737 | 89 | 233 | 11 | 29 |
| 228,727 | 127 | 1,801 | 7 | 25 |
| 3,543,720,833 | 73 | 48,544,121 | 9 | 71 |
| 629,555,091,479 | 8,191 | 76,859,369 | 13 | 431 |
| 6,954,420,115,823 | 524,287 | 13,264,529 | 19 | 47 |
| 31,279,653,570,937 | 80,929 | 386,507,353 | 281 | 7,357 |
| 34,174,405,362,127 | 127 | 269,089,806,001 | 7 | 125 |

The census scanned 1,740,796,324 candidates. Its zeros up to `10^10` are the three of
Paper 19 (Theorem 4.1, an exhaustive enumeration of 163,272,121 candidates).

## Partitions

Contiguous ranges of `n`, each with its zeros, its candidates and the SHA-256 digest of its record:

| lo < n | n <= hi | zeros | candidates | digest |
| ---: | ---: | ---: | ---: | :--- |
| 0 | 6,250,000,000,000 | 4 | 108,795,320 | `0f3ab64de219cc8e` |
| 6,250,000,000,000 | 12,500,000,000,000 | 1 | 108,798,838 | `5bc6331357f030ef` |
| 12,500,000,000,000 | 18,750,000,000,000 | 0 | 108,799,308 | `c347c23770e19ccd` |
| 18,750,000,000,000 | 25,000,000,000,000 | 0 | 108,799,836 | `4344590b91ca173d` |
| 25,000,000,000,000 | 31,250,000,000,000 | 0 | 108,799,823 | `e4dda37c4fd7a426` |
| 31,250,000,000,000 | 37,500,000,000,000 | 2 | 108,800,087 | `9084c3f8fcf9d58c` |
| 37,500,000,000,000 | 43,750,000,000,000 | 0 | 108,799,994 | `52e9fac87c0ba88e` |
| 43,750,000,000,000 | 50,000,000,000,000 | 0 | 108,800,116 | `a919af8390263e1f` |
| 50,000,000,000,000 | 56,250,000,000,000 | 0 | 108,800,346 | `b6f35590def44a60` |
| 56,250,000,000,000 | 62,500,000,000,000 | 0 | 108,800,291 | `1e8f027f9b4156b2` |
| 62,500,000,000,000 | 68,750,000,000,000 | 0 | 108,800,075 | `4e0c651adc112dd8` |
| 68,750,000,000,000 | 75,000,000,000,000 | 0 | 108,800,452 | `b5af4439faeebcce` |
| 75,000,000,000,000 | 81,250,000,000,000 | 0 | 108,800,455 | `49c1885d79c66aa4` |
| 81,250,000,000,000 | 87,500,000,000,000 | 0 | 108,800,472 | `2b383bb7c4f2f5b4` |
| 87,500,000,000,000 | 93,750,000,000,000 | 0 | 108,800,473 | `d808332c58219637` |
| 93,750,000,000,000 | 100,000,000,000,000 | 0 | 108,800,438 | `20467d686a8d95fe` |

## Independent segment

`2^(pq) mod pq == 4` tested on every one of the 14,424,896 semiprimes `pq <= 100,000,000`
(`2 < p < q`), with no order, divisor or congruence: zeros 20,737, 228,727; the same as the census below that bound.

## Digests

- Zeros (the same for any partitions): `5d9829fd7d10402ba04de5c9817291c3b45e6ebe6e0a3800a573d3e25d3f5e83`
- Manifest: `9bf183beb019a89b5a4d87c6bf7aff81f405a75a0e63272a122354734dfc6af1`
- Two-phase sieve (`scripts/fdr_sieve.py`): `P19-CENSUS-BASE2` is `PROVED_THEOREM`, sieve digest `641725958084f04458f64bcdb6b18e1eb255cc52cc66e2810b814554ee364729`

## Reproduce

```bash
PYTHONPATH=src python3 scripts/census_semiprime_zeros.py --bound 100000000000000 --partitions 16 --independent 100000000 --out <folder>
PYTHONPATH=src python3 scripts/census_semiprime_zeros.py --check --out docs/campaigns/semiprime_zeros_base2
```
