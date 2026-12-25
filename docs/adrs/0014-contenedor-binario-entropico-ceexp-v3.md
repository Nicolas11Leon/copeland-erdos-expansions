# ADR-0014: Contenedor Binario Entrópico `.ceexp` (`schema_version = 3`)

- **Status:** Accepted; wire layout amended on 2026-12-20, before any release, by phase gate G-E3 ([Amendment](#amendment-2026-12-20-phase-gate-g-e3)); written in pieces since 4.2.0 (#438), in the same format
- **Date:** 2026-12-19
- **Tracking:** Epic E3 (#355), Ticket B3.1 (#356), Phase gate G-E3

## Context

JSON certificates (`schema_version = 2`, `ExpansionCertificate.to_json()`) are human-readable and self-contained, but store each certified term in ASCII decimal with separators. For typical real numbers:

- Lüroth terms satisfy $P(a_k = m) = \frac{1}{m(m-1)}$ ($m \ge 2$), with Shannon entropy $h_L \approx 2.05\text{ nats} \approx 2.95\text{ bits/term}$.
- Continued-fraction partial quotients follow the Gauss–Kuzmin distribution $P(a_k = m) = \log_2 \frac{(m+1)^2}{m(m+2)}$ ($m \ge 1$), with Shannon entropy $h_{\mathrm{CF}} \approx 3.43\text{ bits/term}$.

Compact JSON spends ~2.2–2.5 bytes/term (~18–20 bits/term) and indented JSON spends ~6–8 bytes/term (~50–64 bits/term), making $10^6$–$10^7$-term certificates unnecessarily large while introducing no mathematical advantage over an exact, zero-dependency binary container.

## Decision

We introduce the hybrid binary container format `.ceexp` (`BINARY_SCHEMA_VERSION = 3`) alongside JSON `schema_version = 2` (which remains unchanged for backwards compatibility).

### Wire Layout

All multi-byte lengths are big-endian unsigned integers. `H` is the length of the header and `I` that of the interval section:

| Offset | Size | Field | Description |
| :--- | ---: | :--- | :--- |
| `0` | 8 B | `magic` | `b"CEEXP\x00\x03\n"` (format signature + binary schema version 3) |
| `8` | 4 B | `header_len` | `u32` byte length `H` of the header |
| `12` | `H` | `header_json` | Compact UTF-8 JSON object with sorted keys (fields below) |
| `12 + H` | 8 B | `interval_len` | `u64` byte length `I` of the interval section |
| `20 + H` | 8 B | `body_len` | `u64` byte length of the entropy-coded payload |
| `28 + H` | 32 B | `interval_section_sha256` | SHA-256 of `b"ceexp:interval-section:v3:"` followed by the interval section |
| `60 + H` | 32 B | `envelope_sha256` | SHA-256 of `b"ceexp:envelope:v3:"` followed by bytes `0` to `60 + H` (exclusive): every byte before this field |
| `92 + H` | `I` | `interval_section` | Digits and endpoints of the interval (below) |
| `92 + H + I` | `body_len` | `body` | MSB-first bitstream (zero-padded to byte boundary) or byte-aligned variable-length integer payload |

A container ends with its body: its length is exactly `92 + H + I + body_len` bytes.

### Header Fields

The header holds exactly these thirteen fields, and `checkpoints` when the body is checkpointed (B3.2, #357): `schema_version` (`3`), `certificate_schema_version`, `codec`, `term_count`, `algorithm`, `base`, `max_terms`, `guard`, `terms_sha256`, `interval_sha256`, `ceexp_version`, `engine` and `guarantee_level`. `checkpoints` holds exactly `block_size`, `merkle_root_sha256` and `blocks`, and each block entry exactly `offset`, `length`, `start_index`, `term_count`, `min_term`, `max_term` and `sha256`. Readers reject a missing or unknown key at any of these levels, and a key that appears twice in one object: JSON parsers disagree on which of two equal keys they keep (Python's keeps the last), so such a header could be read as two different certificates.

The writer emits compact JSON with sorted keys. Readers accept any JSON object with these keys, in any order and with any whitespace: `envelope_sha256` binds the bytes as written. The constants `NaN`, `Infinity` and `-Infinity` are rejected. `schema_version` is the integer `3`; `term_count` is a non-negative integer and `codec` one of the three names below; a boolean is never an integer. The remaining fields take the types and values of the JSON certificate, `certificate_schema_version` being its `schema_version`.

The header thus takes about 0.4 KB, plus about 0.19 KB per checkpoint block.

### Interval Section

The interval section holds the fields of the certificate that locate the expanded number: `digits`, `base_digits`, `lo_num`, `hi_num` and `den`. Its first byte holds flags, and the fields they mark follow in this order:

| Flag | Fields | Encoding |
| :--- | :--- | :--- |
| `0x01` | `digits` | `uleb128(n)`, then the run of the `n` decimal digits |
| `0x02` | `base_digits` | `uleb128(n)`, then the run of the `n` digits in base `base` |
| `0x04` | `lo_num`, `hi_num`, `den` | for each, a sign byte (`0` or `1`), `uleb128(n)` with `n ≥ 1`, then the run of the `n` decimal digits of its magnitude |

- The other five bits of the flags are zero.
- Without `0x04`, exactly one of `0x01` and `0x02` is set (`0x01` only when `base = 10`), and the endpoints are those of the canonical interval of the digits, as `certify_expansion` writes them: for `n` digits of value `v` in base `b`, `lo_num = v`, `hi_num = v + 1` and `den = b^n` (`0`, `1` and `1` when `n = 0`). The writer takes this form whenever it applies.
- With `0x04`, the endpoints are stored, after whichever digit fields the certificate carries.
- No byte follows the last field.

**Digit runs.** A run of `n` digits in base `b` stores them in groups of `g` digits, `g` being the largest `k ≥ 1` with `b^k ≤ 2^64` (19 in base 10, 40 in base 3, 64 in base 2; `g = 1` when `b > 2^64`). Each full group is the big-endian integer of its digits in `⌈bitlen(b^g − 1) / 8⌉` bytes, which is 8 bytes whenever `b ≤ 2^64`; a last group of `r = n mod g > 0` digits takes `⌈bitlen(b^r − 1) / 8⌉` bytes. In base 10, 19 digits take 8 bytes: 0.421 bytes per digit, against the bound `log2(10) / 8 = 0.415`.

**Padding.** The `w` bytes of a group of `k` digits hold integers up to `256^w − 1`, but only those below `b^k` stand for digits: the decoder rejects every group at or above `b^k`. The last 12 decimal digits, for instance, take 5 bytes, 40 bits for 39.9 bits of digits, and the values from `10^12` to `2^40 − 1` are rejected. LEB128 counts must be canonical (no final zero byte after the first) and below `2^64`, endpoints canonical (no leading zero unless the magnitude is `0`, no negative zero), and no byte may trail. Changing any bit of the section therefore either changes the fields it decodes to or makes the decoder reject it; no bit is ignored.

### Zero-Dependency Codecs

1. **`elias_gamma_luroth`** (default for `luroth` when all $a_k \ge 2$):
   - Encodes $v_k = a_k - 1 \ge 1$ using universal Elias-$\gamma$ ($L = \lfloor \log_2 v_k \rfloor$ zero bits, followed by the $(L+1)$-bit binary representation of $v_k$).
   - Theoretical expected rate on typical Lüroth expansions:
     $$\sum_{L=0}^{\infty} (2L+1)\left(\frac{1}{2^L} - \frac{1}{2^{L+1}}\right) = 3.000\text{ bits/term}$$
     (within $0.05\text{ bits/term}$ of the Shannon limit $2.95\text{ bits/term}$).
2. **`elias_gamma_cf`** (default for `continued_fraction` when $a_k \ge 1$ for $k \ge 1$):
   - Encodes $a_0$ via ZigZag($a_0$) $+ 1$ in Elias-$\gamma$, and each $a_k \ge 1$ ($k \ge 1$) directly in Elias-$\gamma(a_k)$.
   - Exact theoretical expected rate under Gauss–Kuzmin ($\Pr(A \ge m) = \log_2(1 + 1/m)$):
     $$\mathbb{E}[\ell_\gamma(A)] = 1 + 2\sum_{k=1}^{\infty} \log_2(1 + 2^{-k}) \approx 3.5070480758\text{ bits/term}$$
     (matching observed `3.508 bits/term` on Copeland–Erdős).
3. **`varlen_zigzag`** (default for `engel`, `pierce`, `greedy_egyptian`, and arbitrary custom expansions with negative or super-exponentially growing terms):
   - Maps each integer $t \in \mathbb{Z}$ to $z = 2t$ ($t \ge 0$) or $z = -2t - 1$ ($t < 0$).
   - Canonical tag byte (strictly unique representation per integer): `0..=239` stores $z < 240$ inline in 1 byte; `240..=254` stores $n = \text{tag} - 239 \in [1, 15]$ minimal little-endian bytes of $z$ (MSB non-zero, and $z \ge 240$ when $n = 1$); `255` stores a canonical unsigned LEB128 byte length $n \ge 16$ followed by $n$ minimal little-endian bytes of $z$. Non-canonical forms are rejected by both Python and Rust decoders.

### Checkpoints

A checkpointed body (B3.2, #357) is the concatenation of independently encoded blocks of consecutive terms; `checkpoints.blocks` lists them in order.

- **Partition.** Block `i` holds the terms from `start_index` to `start_index + term_count` (exclusive). The first block starts at term `0` and each next block where the previous one ends. Every block but the last holds exactly `block_size` terms (a positive integer), and the last from `1` to `block_size`; the counts add up to the header's `term_count`. A certificate without terms has no block and an empty body.
- **Bytes.** Block `i` is the `length` bytes of the body at `offset`. The first block starts at byte `0` and each next block where the previous one ends; the lengths add up to `body_len`. Each block is encoded on its own with the header's codec: an Elias-γ block is a bitstream of its own, padded with zero bits to a byte boundary, and under `elias_gamma_cf` the first term of every block, not only $a_0$, is written as ZigZag $+ 1$, so that any block decodes without the others.
- **Statistics.** `min_term` and `max_term` are the canonical decimal strings (`str(n)`: an optional `-`, no leading zero, no `-0`) of the least and greatest terms of the block.
- **Digests.** `sha256` is the SHA-256 of `b"ceexp:block:v3:"`, then of `f"{start_index}:{term_count}:{min_term}:{max_term}:"` in ASCII, then of the bytes of the block. `merkle_root_sha256` is the root of the binary tree whose leaves are `SHA-256(0x00 ‖ digest)` over the 32-byte block digests and whose nodes are `SHA-256(0x01 ‖ left ‖ right)`, the last node of a level with an odd number of nodes being paired with itself; without blocks it is the SHA-256 of `b"ceexp:merkle:empty:v3"`. Block digests and the root are written as 64 lowercase hexadecimal characters.

### Integrity & Reference Implementation

- `terms_sha256` and `interval_sha256` are **identical** to JSON `schema_version = 2`.
- **Envelope.** Every reader checks `envelope_sha256` before it parses the header. The digest covers the magic, the header (including the checkpoint index and the provenance fields `ceexp_version` and `engine`, which neither `terms_sha256` nor `interval_sha256` covers), both lengths and `interval_section_sha256`.
- **Interval section.** `from_ceexp` checks `interval_section_sha256`, then decodes the section with every check above. The section needs a digest of its own: `interval_sha256` covers `lo_num`, `hi_num` and `den` but not the digits, and when the endpoints are stored, `digits` and `base_digits` do not generate them, so nothing else would bind them.
- **Body.** Decoding verifies the exact `term_count` and `body_len`, the trailing padding bits of the bitstream (must be zero), canonical `varlen_zigzag` lengths and `terms_sha256` over all decoded terms. A checkpointed body also verifies its block index, the digest and `min_term` / `max_term` of each block, and the Merkle root.
- **Routes.** `from_ceexp` checks all of the above, then `interval_sha256` over the decoded endpoints with `algorithm`, `base`, `max_terms`, `guard` and `guarantee_level`: a container with any bit changed raises `ValueError`. `CeexpReader` and `verify_ceexp_block` check the envelope and the block index on open, and each block they are asked for. They never read the interval section, on which no block depends: a bit changed there leaves the blocks they return as they were, and a bit changed anywhere else fails on open or in the block that holds it.
- **Writes in pieces.** Since 4.2.0 (#438), `CeexpBlockWriter` writes a checkpointed container from terms that arrive in pieces, and `CeexpReader.iter_blocks` verifies one block after another. The format does not change: for the same fields, terms, `block_size` and codec, the writer writes the bytes of `to_ceexp`. It holds the terms of one block, the encoded body, the entry of each block and a running `terms_sha256`, which the comma-joined text allows to feed in pieces. No term is kept once its block is encoded. The choice of codec cannot see the terms to come, so the writer starts in the Elias-γ codec of a Lüroth or continued-fraction expansion. If a later term leaves its domain, it decodes the blocks already written and writes them again in `varlen_zigzag`, as `to_ceexp` would have chosen from the start. The fields go through the checks of `ExpansionCertificate.from_dict` and the interval section is encoded before the first term, so an invalid field fails before any work.
- **Gate tests.** `tests/test_ceexp_binary.py` flips each bit of ten containers in turn (the three codecs, flat and checkpointed bodies, every layout of the interval section, negative, empty and multi-limb terms) and requires the above of every route; it also rejects each non-canonical interval section, padding bits included, behind valid digests.
- **Independent verifier.** `scripts/verify_ceexp.py` implements this specification and the JSON certificate (`schema_version = 2`) with the Python standard library alone: it never imports `ceexp`, and runs on Python 3.11 or later with nothing installed. For each file it makes every check of `from_ceexp` (or of `ExpansionCertificate.from_json`), then those of `verify_certificate(cert, recompute=False)`, and exits with status `0` only if every file passes; `--expected-merkle-root` pins a root obtained from a trusted channel, and `--json` prints each certificate as `to_json()` writes it. It checks that a file holds exactly what its writer certified, bit for bit, not that the terms are those of the interval: that is `verify_certificate` with `recompute=True`. `tests/test_verify_ceexp.py` requires it to accept exactly the files that `ceexp` accepts, to read them as the same certificates and to report the same status: on every certificate of a corpus covering the three codecs and every layout of the interval section at five block sizes, every single-bit flip of twelve containers, 3,000 random changes to containers sealed again with their digests recomputed, 3,000 random changes to JSON certificates, inputs that each break one rule of the format, and the JSON certificates written by `ceexp` 4.0.0. It runs the script with `python -I` and every import of `ceexp` blocked.
- The canonical encoder/decoder lives in pure Python `stdlib` (`src/ceexp/certificate.py`, zero external dependencies). The term codecs have a matching `#![forbid(unsafe_code)]` Rust codec module in `rust/ceexp_core/src/codec.rs` (~770 lines including unit tests, `wasm32`-clean, zero external dependencies), locked together by shared bit-exact golden vectors across all three codecs (including 14-, 15-, and 16-byte boundaries). Since contract version 13 of `ceexp-core` (B3.1 part 2, [`docs/native/contract.md`](../native/contract.md)), the Python codecs hand the body to it on the `auto` and `rust` backends, and run themselves, as the reference, whenever it refuses: a term that is not exactly an `int`, a malformed body or an unknown codec. The envelope and the interval section have no Rust counterpart yet.

## Consequences

- **Body compression (terms payload only) and B3.1 DoD amendment:** ~**2.90–3.00 bits/term** on Lüroth and ~**3.51 bits/term** on CF; the information-theoretic Shannon ceilings vs. compact JSON (`separators=(",", ":")`) are ~**5.75×** (Lüroth, $2.95\text{ b/term}$) and ~**5.02×** (CF, $3.43\text{ b/term}$), so the B3.1 backlog target (`docs/plans/BACKLOG_V4_1.md`) was amended from an unattainable `6×` compact target to `≥ 5.5×` Lüroth / `≥ 4.5×` CF body compression (observed **5.84×** Lüroth and **4.91×** CF at 5,000 digits) and `≥ 13.5×` Lüroth / `≥ 11.5×` CF vs. 2-space indented term lists (observed **14.11×** and **11.75×**).
- **Container compression:** On 5,000 digits of Copeland–Erdős, the container takes **4,725 B** (Lüroth) and **4,753 B** (CF), with headers of 414 B and 422 B: **6.93×** and **6.50×** smaller than compact JSON, **13.10×** and **11.62×** smaller than 2-space indented JSON. The layout of 2026-12-19, which wrote `digits` into the JSON header, took 7,622 B and 7,650 B (4.29× / 4.04×; 8.12× / 7.22×).
- **Size and latency at scale:** On the 10,000,000-term CF certificate of 10.5 million digits of Copeland–Erdős, the container takes 8.84 MB at `block_size = 50,000` instead of 14.92 MB: a header of 37.6 KB instead of 10.54 MB, an interval section of 4.42 MB and the same 4.38 MB body. In three alternated runs on the same certificate (`stdlib`, i5-10300H), opening a `CeexpReader` took 1.18–1.22 ms instead of 16.98–17.73 ms (1.40–1.43 ms in the final run at rest of 4.1.0, once readers also rejected duplicate header keys), and a one-shot `verify_ceexp_block`, which no longer parses the digits, 14.50–14.89 ms at p50 instead of 34.96–36.05 ms (26.60–29.85 ms instead of 39.94–40.68 ms at `block_size = 100,000`). Queries on an open reader run the same code as before.
- **Cost of the interval section:** Writing and reading the 10.5 million digits takes about 180 ms and 100 ms in pure Python (plus 10 ms for the SHA-256 of the section), against about 20 ms and 10 ms for the JSON string. Reading the whole 10,000,000-term container with `from_ceexp` took 5.70–6.17 s instead of 5.51–5.98 s in the same runs, and writing it 2.84–3.33 s instead of 2.81–3.18 s.
- **Compatibility:** JSON `schema_version = 2` is untouched; `from_ceexp(to_ceexp(cert)) == cert` holds identically (with `schema_version` preserved as stored in the object, and `terms_sha256` bit-for-bit identical). Containers in the layout of 2026-12-19, written by `qa` between #386 and this amendment and by no release, are rejected by the amended reader.
- **Extensibility:** The header's `checkpoints` object carries the Merkle block index of B3.2 (#357).

## Amendment (2026-12-20, phase gate G-E3)

The G-E3 audit of the layout of 2026-12-19 found that `from_ceexp` accepted 527 of the 4,536 single-bit flips of a 40-digit Lüroth container, all of them in the JSON header: 71 changed `ceexp_version` or `engine`, which no digest covered, and 456 changed the name of a key, whose field then took its default value. The fuzz tests never flipped a byte of the header. The header also held `digits` as text: 10.54 MB of the 14.92 MB container at 10,000,000 terms, which every route had to read and parse.

Before any release of the format, the amendment:

1. adds `interval_len` and the two SHA-256 fields to the envelope, and has every reader check `envelope_sha256` before it parses the header;
2. moves `digits`, `base_digits`, `lo_num`, `hi_num` and `den` from the header to the binary interval section, in place of `interval_encoding`;
3. fixes the set of keys of the header, of `checkpoints` and of each block entry;
4. adds the single-bit-flip test over every byte of ten containers and the canonical-encoding tests of the interval section;
5. rejects a header with a duplicate key, which `json.loads` resolved by keeping the last one, and a block whose `min_term` or `max_term` is not a canonical decimal string: the reader parsed them with `int()`, which also accepts `+5`, `5_0` and non-ASCII digits, so containers with different block statistics, each under valid digests, decoded to the same certificate;
6. adds the independent verifier `scripts/verify_ceexp.py`, written from this specification, and the tests that cross it with `ceexp`. Items 5 and 6 complete the [Checkpoints](#checkpoints) section and the [Header Fields](#header-fields) with rules that only the code stated, so that an implementation written from this document reads containers exactly as `ceexp` does.
