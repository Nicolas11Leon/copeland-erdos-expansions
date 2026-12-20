# ADR-0014: Contenedor Binario Entrópico `.ceexp` (`schema_version = 3`)

- **Status:** Accepted
- **Date:** 2026-12-19
- **Tracking:** Epic E3 (#355), Ticket B3.1 (#356)

## Context

JSON certificates (`schema_version = 2`, `ExpansionCertificate.to_json()`) are human-readable and self-contained, but store each certified term in ASCII decimal with separators. For typical real numbers:

- Lüroth terms satisfy $P(a_k = m) = \frac{1}{m(m-1)}$ ($m \ge 2$), with Shannon entropy $h_L \approx 2.05\text{ nats} \approx 2.95\text{ bits/term}$.
- Continued-fraction partial quotients follow the Gauss–Kuzmin distribution $P(a_k = m) = \log_2 \frac{(m+1)^2}{m(m+2)}$ ($m \ge 1$), with Shannon entropy $h_{\mathrm{CF}} \approx 3.43\text{ bits/term}$.

Compact JSON spends ~2.2–2.5 bytes/term (~18–20 bits/term) and indented JSON spends ~6–8 bytes/term (~50–64 bits/term), making $10^6$–$10^7$-term certificates unnecessarily large while introducing no mathematical advantage over an exact, zero-dependency binary container.

## Decision

We introduce the hybrid binary container format `.ceexp` (`BINARY_SCHEMA_VERSION = 3`) alongside JSON `schema_version = 2` (which remains unchanged for backwards compatibility).

### Wire Layout

All multi-byte lengths are big-endian unsigned integers:

| Offset | Size | Field | Description |
| :--- | ---: | :--- | :--- |
| `0` | 8 B | `magic` | `b"CEEXP\x00\x03\n"` (format signature + binary schema version 3) |
| `8` | 4 B | `header_len` | `u32` byte length of the UTF-8 compact JSON header |
| `12` | `header_len` | `header_json` | Self-describing metadata JSON (`schema_version: 3`, `codec`, `term_count`, `algorithm`, `base`, `digits`, `base_digits`, `interval_encoding` or explicit `lo_num`/`hi_num`/`den`, `max_terms`, `guard`, `terms_sha256`, `interval_sha256`, `ceexp_version`, `engine`, `guarantee_level`, and optional `checkpoints` for B3.2) |
| `12 + header_len` | 8 B | `body_len` | `u64` byte length of the entropy-coded payload |
| `20 + header_len` | `body_len` | `body` | MSB-first bitstream (zero-padded to byte boundary) or byte-aligned variable-length integer payload |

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

### Integrity & Reference Implementation

- `terms_sha256` and `interval_sha256` are **identical** to JSON `schema_version = 2`.
- Decoding verifies magic, header fields, exact `term_count`, exact `body_len`, trailing padding bits (must be zero), canonical `varlen_zigzag` lengths, `terms_sha256` (covering all decoded terms), and `interval_sha256` (covering `algorithm`, `base`, `lo_num`, `hi_num`, `den`, `max_terms`, `guard`, and `guarantee_level`). Provenance metadata (`ceexp_version`, `engine`) is informative and not covered by `terms_sha256` / `interval_sha256`.
- The canonical encoder/decoder lives in pure Python `stdlib` (`src/ceexp/certificate.py`, ~340 lines with zero external dependencies) and has a matching `#![forbid(unsafe_code)]` Rust codec module in `rust/ceexp_core/src/codec.rs` (~580 lines including unit tests, `wasm32`-clean, zero external dependencies), locked together by shared bit-exact golden vectors across all three codecs (including 14-, 15-, and 16-byte boundaries).

## Consequences

- **Body compression (terms payload only) and B3.1 DoD amendment:** ~**2.90–3.00 bits/term** on Lüroth and ~**3.51 bits/term** on CF; the information-theoretic Shannon ceilings vs. compact JSON (`separators=(",", ":")`) are ~**5.75×** (Lüroth, $2.95\text{ b/term}$) and ~**5.02×** (CF, $3.43\text{ b/term}$), so the B3.1 backlog target (`docs/plans/BACKLOG_V4_1.md`) was amended from an unattainable `6×` compact target to `≥ 5.5×` Lüroth / `≥ 4.5×` CF body compression (observed **5.84×** Lüroth and **4.91×** CF at 5,000 digits) and `≥ 13.5×` Lüroth / `≥ 11.5×` CF vs. 2-space indented term lists (observed **14.11×** and **11.75×**).
- **Canonical decimal header compression:** When `base == 10` and `digits` generates the exact canonical decimal interval (`lo_num`, `hi_num`, `den`), omitting the three redundant endpoint strings (`interval_encoding = "canonical_decimal_digits"`) eliminates ~75 % of the decimal interval overhead (on 5,000 digits: **7,622 B** Lüroth / **7,650 B** CF, i.e., **4.29× / 4.04×** smaller full container vs. compact JSON and **8.12× / 7.22×** vs. indented JSON), while preserving 100 % backwards-compatible decoding of explicit-endpoint v3 headers.
- **Compatibility:** JSON `schema_version = 2` is untouched; `from_ceexp(to_ceexp(cert)) == cert` holds identically (with `schema_version` preserved as stored in the object, and `terms_sha256` bit-for-bit identical).
- **Extensibility:** The JSON header reserves the optional `checkpoints` object for Merkle-tree block verification in B3.2 (#357).
