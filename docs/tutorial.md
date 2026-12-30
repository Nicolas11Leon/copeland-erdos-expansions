# `ceexp` Tutorial: Certified Expansions in 7 Runnable Cases

Cases 1 to 4 walk through the core certification workflows of `ceexp`. Cases 5 to 7 are about three choices that depend on the workload: the block size of an archive, integers too long for `str(int)`, and one process or several. Every Python snippet below is self-contained and executable directly with `python3` (requires Python `>= 3.11`; the optional `gmpy2` and `ceexp-core` accelerate large inputs without changing outputs or SHA-256 digests).

---

## Case 1: Certifying a Constant (`certify_decimal_maps` & `certify_rational_interval`)

Use `ceexp.certify_decimal_maps` to certify all five built-in maps simultaneously over a decimal prefix interval $[0.\mathrm{digits},\; 0.\mathrm{digits} + 10^{-N}]$, and `ceexp.certify_rational_interval` to certify an exact rational interval $[lo, hi]$:

```python
from fractions import Fraction
import ceexp

# 1a. Multi-map certification over the first 200 decimal digits of Copeland-Erdos
digits = ceexp.copeland_erdos_digits(200)
certs = ceexp.certify_decimal_maps(
    digits,
    maps=("continued_fraction", "engel", "pierce", "luroth", "greedy_egyptian"),
)

for name, cert in certs.items():
    print(
        f"{name:18s} | terms={len(cert.terms):3d} | "
        f"prefix={cert.terms[:5]} | level={cert.guarantee_level}"
    )

# 1b. Exact rational interval certification for 355/113 - 3 = 16/113
q = Fraction(16, 113)
q_cert = ceexp.certify_rational_interval("continued_fraction", q, q)
assert q_cert.terms == (0, 7, 16)
assert q_cert.interval == (q, q)
print("Exact rational CF for 16/113:", q_cert.terms)
```

---

## Case 2: Independently Verifying a JSON Certificate (`verify_certificate(..., strict_maximal=True)`)

`ExpansionCertificate` serializes to portable, self-interpretable `schema_version = 2` JSON. `ceexp.verify_certificate` re-computes `interval_sha256` and `terms_sha256` and re-certifies the interval statelessly from the archived JSON bounds. Passing `strict_maximal=True` rejects truncated prefixes (`NON_MAXIMAL_PREFIX`) as well as tampered payloads (`HASH_MISMATCH` / `TERMS_MISMATCH`):

```python
import json
import ceexp

# Emit and serialize a schema_version=2 certificate
digits = ceexp.copeland_erdos_digits(120)
cert = ceexp.certify_expansion("engel", digits)
payload = cert.to_json(indent=2)

# Independent stateless reload & strict-maximal verification
loaded = ceexp.ExpansionCertificate.from_json(payload)
ver = ceexp.verify_certificate(loaded, strict_maximal=True)
assert ver.ok and ver.status == "OK"
print("Strict maximal verification:", ver.status, "| engine:", loaded.engine)

# Strict-maximal check distinguishes valid truncated prefixes from maximal ones
short_cert = ceexp.certify_expansion("engel", digits, max_terms=2)
assert ceexp.verify_certificate(short_cert, strict_maximal=True).status == "OK"

# Simulate an older-engine prefix certificate (max_terms=None, valid 2-term prefix & hash)
raw = json.loads(payload)
raw["terms"] = list(short_cert.terms)
raw["terms_sha256"] = short_cert.terms_sha256
archived_prefix = ceexp.ExpansionCertificate.from_dict(raw)

compat_ver = ceexp.verify_certificate(archived_prefix, strict_maximal=False)
strict_ver = ceexp.verify_certificate(archived_prefix, strict_maximal=True)
assert compat_ver.ok and compat_ver.status == "OK_PREFIX_CERTIFIED"
assert (not strict_ver.ok) and strict_ver.status == "NON_MAXIMAL_PREFIX"
print("Archive-safe status:", compat_ver.status, "| Strict status:", strict_ver.status)

# Tampering with a term is caught immediately
tampered_raw = json.loads(payload)
tampered_raw["terms"][0] += 1
tampered = ceexp.ExpansionCertificate.from_dict(tampered_raw)
tampered_ver = ceexp.verify_certificate(tampered, strict_maximal=True)
assert (not tampered_ver.ok) and tampered_ver.status == "HASH_MISMATCH"
print("Tamper detection:", tampered_ver.status)
```

---

## Case 3: Writing and Using a Custom `interval_certifier` (Exact Bracket for $\sqrt{2} - 1$)

When working with a custom expansion or algebraic bracket where you want `guarantee_level = "custom_interval_certifier"` instead of endpoint heuristics, pass `expansion=None` and supply an exact `interval_certifier(lo: Fraction, hi: Fraction, max_terms: int | None) -> list[int]` callback:

```python
from fractions import Fraction
import math
import ceexp


def exact_cf_interval_certifier(
    lo: Fraction,
    hi: Fraction,
    max_terms: int | None,
) -> list[int]:
    """Certify regular continued-fraction terms common to every x in [lo, hi]."""
    if lo < 0 or hi < lo or max_terms == 0:
        return []
    terms: list[int] = []
    x_lo, x_hi = lo, hi
    while max_terms is None or len(terms) < max_terms:
        q_lo = x_lo.numerator // x_lo.denominator
        q_hi = x_hi.numerator // x_hi.denominator
        if q_lo != q_hi:
            break
        terms.append(q_lo)
        rem_lo = x_lo - q_lo
        rem_hi = x_hi - q_lo
        if rem_lo == 0 or rem_hi == 0:
            break
        x_lo, x_hi = 1 / rem_hi, 1 / rem_lo
    return terms


# Construct an exact rational bracket [lo, hi] containing sqrt(2) - 1 = [0; 2, 2, 2, ...]
prec_bits = 128
s = math.isqrt(2 << (2 * prec_bits))  # floor(sqrt(2) * 2^128)
den = 1 << prec_bits
lo = Fraction(s - den, den)
hi = Fraction(s + 1 - den, den)
assert (lo + 1) ** 2 < 2 < (hi + 1) ** 2

cert = ceexp.certify_rational_interval(
    None,
    lo,
    hi,
    interval_certifier=exact_cf_interval_certifier,
    algorithm="custom_cf",
)
assert cert.guarantee_level == "custom_interval_certifier"
assert cert.terms[:10] == (0,) + (2,) * 9

# Round-trip through JSON and verify strictly with the same interval_certifier
loaded = ceexp.ExpansionCertificate.from_json(cert.to_json())
ver = ceexp.verify_certificate(
    loaded,
    strict_maximal=True,
    interval_certifier=exact_cf_interval_certifier,
)
assert ver.ok and ver.status == "OK"
print(f"Certified {len(cert.terms)} CF terms of sqrt(2)-1: {cert.terms[:12]} ...")
print("Verification:", ver.status, "| guarantee_level:", loaded.guarantee_level)
```

---

## Case 4: Certified Riemann Zeta Enclosures & Offline Verification (`zeta_interval`)

`ceexp.zeta_interval(s, digits=...)` computes an outward-rounded exact rational `ExactInterval` for $\zeta(s)$ ($s \ne 1$) via Euler–Maclaurin summation without floating-point intermediaries. Calling `.certify(...)` emits a portable `schema_version = 2` `ExpansionCertificate` that can be archived to JSON and re-verified completely offline with `verify_certificate(..., strict_maximal=True)`:

```python
import ceexp

# Certify the first 10 continued-fraction terms of Apéry's constant zeta(3)
zeta3_iv = ceexp.zeta_interval(3, digits=40)
cert = zeta3_iv.certify("continued_fraction", max_terms=10)
assert cert.terms == (1, 4, 1, 18, 1, 1, 1, 4, 1, 9)

# Serialize to portable JSON and verify strictly offline
payload = cert.to_json()
loaded = ceexp.ExpansionCertificate.from_json(payload)
ver = ceexp.verify_certificate(loaded, strict_maximal=True)
assert ver.ok and ver.status == "OK"
print("zeta(3) CF terms:", cert.terms, "| offline status:", ver.status)
```

---

## Case 5: Archiving a Long Expansion in Blocks (`to_ceexp(..., block_size=...)` & `CeexpReader`)

`ceexp.to_ceexp` writes a certificate as a binary `.ceexp` container. With `block_size`, `ceexp.CeexpReader` opens the container once and then verifies and decodes only the blocks that hold the terms you ask for. Small blocks answer short queries sooner, and large ones make a smaller file:

```python
import ceexp

cert = ceexp.certify_expansion("continued_fraction", ceexp.copeland_erdos_digits(4_000))
archives = {size: ceexp.to_ceexp(cert, block_size=size) for size in (32, 256, 2_048)}

# Every archive holds the same certificate; the larger the blocks, the smaller the file
assert all(ceexp.from_ceexp(data) == cert for data in archives.values())
assert len(archives[32]) > len(archives[256]) > len(archives[2_048])

# A query decodes the blocks that hold its terms, and no other
for size, data in archives.items():
    reader = ceexp.CeexpReader(data)
    window = reader.read_terms(1_000, 1_003)
    assert window == cert.terms[1_000:1_003]
    print(f"block_size={size:4d} | {len(data):6,d} bytes in {reader.block_count:3d} blocks | terms 1000-1002: {window}")
```

Start with 256 when you will query the archive. Take 32 when one open reader answers hundreds of short queries and the size of the file does not matter, and 2,048 or more when you read the archive from end to end. [Section 1.5 of the guide to readers and buffers](readers_and_buffers.md#15-choosing-the-block-size) has the sizes and the times.

---

## Case 6: Integers Past the `str(int)` Limit (`int_to_digits` & `concat_digits`)

By default Python refuses to write an `int` of more than 4,300 decimal digits (`sys.get_int_max_str_digits()`), a guard against very slow conversions. The positional operators of `ceexp.operators` write base-10 digits with `str(int)` and keep that limit on purpose. `ceexp.int_to_digits` splits the integer in halves instead: it has no limit, and it changes no setting of the interpreter:

```python
import sys

import ceexp
from ceexp.operators import concat_digits

limit = sys.get_int_max_str_digits()  # 4,300 unless you changed it; 0 means no limit
terms = [2, 3 ** (3 * (limit or 4_300)), 5]  # the second term has 1.4 times as many digits as the limit

if limit:
    try:
        concat_digits(terms)
    except ValueError as error:
        print("concat_digits:", error)
    else:
        raise AssertionError("concat_digits should keep the limit of str(int)")

# Write the terms with int_to_digits, join them, and certify the concatenation
digits = "".join(map(ceexp.int_to_digits, terms))
assert ceexp.int_from_digits(digits[1:-1]) == terms[1]
assert sys.get_int_max_str_digits() == limit
cert = ceexp.certify_expansion("continued_fraction", digits, max_terms=8)
print(f"{len(digits):,} digits | first terms: {cert.terms}")

# The limit is about decimal text: the other bases of the operators do not have it
assert int(concat_digits([terms[1]], base=16), 16) == terms[1]
```

---

## Case 7: A Batch in One Process First (`certify_batch(..., max_workers=1)`)

`ceexp.certify_batch` certifies a list of `(expansion, digits)` tasks. With `max_workers=1` it works in your process; otherwise it starts a pool of processes, which costs more than short certificates take. Start with one process, and add others once the batch takes a few tenths of a second:

```python
import ceexp

digits = ceexp.copeland_erdos_digits(8_000)
tasks = [(name, digits[k : k + 2_000]) for name in ("engel", "luroth") for k in range(0, 8_000, 2_000)]

certs = ceexp.certify_batch(tasks, max_workers=1)
assert certs == [ceexp.certify_expansion(name, text) for name, text in tasks]

# A pool gives the same certificates. On Windows, on macOS, and on Linux from Python 3.14 on, its
# workers import this file again: without the guard, each would try to start its own pool and fail.
if __name__ == "__main__":
    assert ceexp.certify_batch(tasks, max_workers=2) == certs
    print(f"{len(certs)} certificates, {sum(len(cert.terms) for cert in certs):,} terms in all")
```

Add one layer of parallelism, not two. With `ceexp-core`, the products of long integers and the operators and analyzers over long sequences already use several threads, and in a pool the threads of every worker wait for the same cores: set `RAYON_NUM_THREADS=1` in the environment to leave each process with one. The entry of `certify_batch` in [the API reference](api.md) shows when a pool pays.
