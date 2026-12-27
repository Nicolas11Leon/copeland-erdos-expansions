# The vector of `parse_chunks` in registers (4.2.1)

`radix::parse_chunks` is the base case of `Int::from_decimal_digits`: it parses numbers of up to 9,728 digits whole, and the leaves of the work by halves above (at most 3,648 digits each). Its Horner loop multiplies the limbs read so far by `10^19` with the kernel `mul_1_in`, an indirect call through the table of the kernels in use, and adds the value of the next chunk of 19 digits.

Since 4.1.0, where #408 moved the engine into the crate `ceexp-bigint`, the compiler kept the vector of limbs on the stack and reloaded its pointer and its length right after each call of `mul_1_in`, where 4.0.0 had kept the pointer in a register that the call preserves. The source of the function was the same in both. The release run of 4.2.0 measured the cost on x86_64: `from_dec` at 1,000 digits about 1.6 % (14 ns) slower than in 4.0.0, under every alignment of functions, loops and blocks (#451).

Written for 4.3.0 and measured on 2026-12-24 against `qa` at 13165f4, it moved to 4.2.1 as V421-3.6 (#511), where it is the first change of `ceexp-bigint` since 0.1.0, which becomes 0.1.1. The section «Again against the qa of 4.2.1» measures it on 2026-12-26 against the `qa` of 4.2.1 and the tag `v4.2.0`.

## The change

- The table of the kernels is read once per call, with `crate::asm::kernels()`: `crate::asm::mul_1_in` read the dispatch state (a `OnceLock`) and indexed the table again for every chunk.
- Before each push, `assert!(limbs.len() < limbs.capacity())`. The capacity, one limb per chunk of 19 digits and one more, always holds the new limb: after the head and `k` chunks the number is below `10^(19 (k + 1)) < 2^(64 (k + 1))`, in at most `k + 1` limbs. The assertion leaves the push no path that grows the vector (`RawVec::grow_one`, which takes the vector's address), and with no use of its address left the compiler keeps the pointer, the length and the capacity in registers.
- No `unsafe` code (the crate denies it outside its module `asm`, ADR-0015), no zeroed buffer, no new kernel. The result is the same by construction; the tests below check it.

## Machine code (x86_64)

`objdump -d` of `radix::parse_chunks` in the telemetry example (`rust/ceexp_core/examples/telemetry.rs`), built with rustc 1.100.0 in the release profile (`codegen-units = 1`, thin LTO), linked by LLD 23.1.5. The rows count the common path of one chunk in the Horner loop: the call of `mul_1_in`, the sum of the chunk into the first limb without a carry out of it, and a push.

| build | instructions | loads from the stack | stores to the stack | loads of the dispatch |
| :--- | ---: | :--- | :--- | ---: |
| 4.0.0 | 30 | 3: the end of the block, the length, the capacity | 1: the length | 3 |
| qa (13165f4) | 29 | 3: the pointer and the length right after the call, the capacity | 1: the length | 3 |
| this branch | 21 | 1: the capacity, the same in every chunk | none | none |

The loads of the dispatch are the state of the `OnceLock`, the level and the address of the table. In qa the sum into the first limb waits for the reload of the pointer that follows the call; in this branch the pointer and the length stay in `r13` and `rbp`, the address of `mul_1_in` in `r14`, and the loop calls `*%r14` directly. The function shrinks from 1,164 to 1,057 bytes.

## Time on x86_64

Intel Core i5-10300H, Linux 7.0, glibc 2.39. `benchmarks/ab_telemetry.py`, protocol A5.2: 11 rounds, one fresh process per run in a new random order each round, the baseline 4.0.0 run twice per round (the A/A column), seed 20261224, `-- --only int`; best (median) of the 11 rounds. Six builds of `examples/telemetry.rs`, each from a tree at a path of the same length and in its own cargo profile: 4.0.0 (the binary of the 4.2.0 run at rest), qa, this branch, and the same three with the executable segment on a page boundary (`-C link-arg=-Wl,-z,separate-code`), the columns "pinned". Antigravity was closed and no other job timed anything; the one-minute load stayed between 1.44 and 4.43 (median 1.94), the benchmark's own threads included, with its peak at 07:58 during the second round, when a toolchain was installed by mistake (removed after the run). Every point gave the same fingerprint in every build.

| point | size | 4.0.0, best (median) | qa / 4.0.0 | branch / 4.0.0 | branch / qa | pinned: branch / qa | pinned: qa / 4.0.0 | A/A | fingerprints |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | :---: |
| `conv` | 1,000 | 72 ns (73 ns) | 0.931 (0.932) | 0.986 (0.973) | 1.060 (1.044) | 1.000 (1.015) | 0.931 (0.944) | 1.000 (0.986) | same |
| `mul` | 1,000 | 1.28 µs (1.28 µs) | 0.999 (1.005) | 0.991 (0.996) | 0.991 (0.991) | 1.012 (1.002) | 0.991 (0.998) | 0.991 (1.001) | same |
| `sqr` | 1,000 | 831 ns (840 ns) | 1.010 (1.007) | 1.005 (1.002) | 0.995 (0.995) | 0.993 (0.993) | 1.004 (1.004) | 0.999 (1.000) | same |
| `divrem` | 1,000 | 2.30 µs (2.33 µs) | 1.002 (0.997) | 0.993 (0.988) | 0.992 (0.991) | 0.996 (0.991) | 1.003 (1.007) | 0.987 (0.991) | same |
| `gcd` | 1,000 | 20.50 µs (20.72 µs) | 1.002 (1.002) | 1.001 (0.998) | 0.998 (0.996) | 0.989 (0.995) | 1.007 (1.001) | 1.003 (1.002) | same |
| `isqrt` | 1,000 | 2.02 µs (2.04 µs) | 0.998 (0.995) | 0.994 (0.990) | 0.996 (0.996) | 1.003 (1.000) | 1.000 (0.998) | 0.999 (0.995) | same |
| `from_dec` | 1,000 | 906 ns (913 ns) | 1.013 (1.010) | 0.969 (0.967) | 0.956 (0.958) | 0.961 (0.956) | 1.016 (1.019) | 1.000 (0.995) | same |
| `to_dec` | 1,000 | 5.24 µs (5.25 µs) | 0.999 (1.001) | 0.997 (0.998) | 0.998 (0.997) | 1.003 (1.004) | 0.999 (0.999) | 0.999 (1.000) | same |
| `conv` | 10,000 | 492 ns (495 ns) | 0.925 (0.929) | 0.996 (0.996) | 1.077 (1.072) | 1.000 (1.000) | 0.933 (0.933) | 1.000 (0.998) | same |
| `mul` | 10,000 | 44.76 µs (45.28 µs) | 1.006 (0.999) | 1.000 (0.997) | 0.994 (0.998) | 0.999 (1.004) | 1.001 (1.000) | 1.008 (0.999) | same |
| `sqr` | 10,000 | 29.30 µs (29.52 µs) | 1.004 (1.002) | 1.002 (0.999) | 0.998 (0.997) | 0.995 (0.994) | 1.006 (1.001) | 1.003 (1.002) | same |
| `divrem` | 10,000 | 92.61 µs (93.51 µs) | 0.999 (0.995) | 1.001 (0.996) | 1.002 (1.001) | 0.997 (1.008) | 0.998 (0.996) | 0.998 (0.997) | same |
| `gcd` | 10,000 | 736.30 µs (738.69 µs) | 0.995 (0.994) | 0.995 (0.994) | 1.001 (1.000) | 1.002 (0.999) | 0.996 (0.997) | 0.999 (1.001) | same |
| `isqrt` | 10,000 | 64.05 µs (64.49 µs) | 1.002 (1.000) | 0.996 (0.996) | 0.994 (0.996) | 0.996 (1.003) | 1.005 (0.997) | 1.007 (1.002) | same |
| `from_dec` | 10,000 | 64.44 µs (64.68 µs) | 1.000 (1.001) | 0.994 (0.995) | 0.994 (0.993) | 0.992 (1.002) | 0.999 (1.000) | 0.996 (1.002) | same |
| `to_dec` | 10,000 | 134.50 µs (134.99 µs) | 0.999 (0.998) | 0.998 (0.996) | 0.999 (0.997) | 1.001 (0.999) | 1.001 (1.005) | 1.000 (1.000) | same |
| `conv` | 100,000 | 5.27 µs (5.35 µs) | 0.964 (0.991) | 0.985 (1.003) | 1.021 (1.012) | 0.989 (0.986) | 0.987 (0.998) | 0.986 (1.012) | same |
| `mul` | 100,000 | 547.34 µs (566.23 µs) | 1.005 (1.019) | 0.986 (1.033) | 0.981 (1.013) | 0.994 (0.993) | 0.992 (1.013) | 1.002 (1.025) | same |
| `sqr` | 100,000 | 420.04 µs (498.82 µs) | 0.999 (0.920) | 1.003 (0.942) | 1.005 (1.024) | 1.006 (0.963) | 1.001 (0.993) | 1.007 (0.949) | same |
| `divrem` | 100,000 | 3.22 ms (3.28 ms) | 0.986 (0.990) | 1.002 (0.999) | 1.016 (1.009) | 1.020 (0.994) | 0.972 (0.997) | 1.006 (0.997) | same |
| `gcd` | 100,000 | 20.65 ms (20.79 ms) | 0.992 (0.993) | 0.994 (0.991) | 1.002 (0.998) | 1.003 (1.003) | 0.993 (0.996) | 0.996 (0.999) | same |
| `isqrt` | 100,000 | 2.38 ms (2.43 ms) | 1.007 (0.996) | 0.991 (0.993) | 0.983 (0.997) | 0.999 (0.998) | 0.996 (0.996) | 0.998 (0.989) | same |
| `from_dec` | 100,000 | 2.28 ms (2.30 ms) | 0.998 (0.998) | 0.992 (0.994) | 0.993 (0.996) | 1.005 (1.001) | 0.999 (0.992) | 0.998 (1.000) | same |
| `to_dec` | 100,000 | 4.10 ms (4.12 ms) | 1.000 (0.999) | 0.997 (0.998) | 0.997 (0.999) | 1.009 (1.003) | 0.995 (1.000) | 1.000 (0.999) | same |
| `conv` | 1,000,000 | 58.06 µs (58.89 µs) | 0.991 (0.994) | 0.997 (1.009) | 1.006 (1.016) | 0.997 (0.996) | 0.995 (0.996) | 0.996 (1.012) | same |
| `mul` | 1,000,000 | 5.48 ms (6.56 ms) | 0.929 (0.968) | 0.936 (0.948) | 1.007 (0.979) | 0.986 (0.942) | 1.035 (1.016) | 0.976 (0.953) | same |
| `sqr` | 1,000,000 | 4.01 ms (4.43 ms) | 0.951 (1.021) | 0.976 (0.998) | 1.026 (0.977) | 0.975 (0.998) | 1.051 (1.004) | 1.057 (1.017) | same |
| `divrem` | 1,000,000 | 51.96 ms (54.61 ms) | 0.971 (0.971) | 0.990 (0.982) | 1.020 (1.011) | 1.037 (1.000) | 0.981 (1.009) | 0.996 (0.972) | same |
| `gcd` | 1,000,000 | 453.03 ms (459.03 ms) | 0.958 (0.991) | 0.968 (0.993) | 1.010 (1.002) | 1.021 (1.009) | 0.986 (1.020) | 0.976 (0.993) | same |
| `isqrt` | 1,000,000 | 44.87 ms (46.50 ms) | 1.016 (1.007) | 1.008 (1.001) | 0.992 (0.994) | 0.996 (0.999) | 1.003 (0.990) | 1.002 (0.975) | same |
| `from_dec` | 1,000,000 | 28.35 ms (30.16 ms) | 1.022 (1.008) | 1.030 (0.995) | 1.008 (0.988) | 0.977 (0.974) | 1.015 (1.020) | 1.020 (1.005) | same |
| `to_dec` | 1,000,000 | 101.46 ms (103.23 ms) | 0.997 (1.000) | 0.992 (1.000) | 0.995 (1.000) | 1.017 (1.013) | 0.991 (0.993) | 0.990 (1.002) | same |

A/A of the best: 0.976 to 1.057; rounds per build: 11

- **`from_dec`.** At 1,000 digits this branch takes 0.956 of the time of qa and 0.969 of that of 4.0.0 (0.958 and 0.967 in the medians): about 878 ns against 918 and 906. With the layout pinned the same holds, 0.961 (0.956), and qa stays 1.016 (1.019) behind 4.0.0: the loss of 4.1.0 and its recovery are the machine code, not the placement. At 10,000 and 100,000 digits, where the parse is products by halves over leaves of at most 3,648 digits, the branch takes 0.993 to 0.994 of qa. At 10^6 digits the products, on the thread pool, dominate, and the A/A reads 1.020: the branch reads 1.030 (0.995) of 4.0.0, where qa reads 1.022 (1.008), and 1.008 (0.988) of qa, 0.977 (0.974) pinned.
- **`conv`, the byte round trip of a number between Python and Rust, reads 1.060, 1.077 and 1.021 of qa at 10^3 to 10^5 digits, and 0.985 to 0.997 of 4.0.0: placement.** Its code (`to_sign_magnitude_le`, `from_sign_magnitude_le`) is the same in both builds and lies before `parse_chunks` in `.text`. LLD lays `.rodata` and `.eh_frame` out before `.text`, and the message and the location of the new assertion, with the dynamic relocation of the location, move `.text` 32 bytes later: the two functions go from offsets 32 and 16 modulo 64, where qa has them, to 0 and 48, where 4.0.0 has them, and `conv` goes back to the time of 4.0.0. With the executable segment on a page boundary in both builds they sit at the same addresses, and the branch reads 1.000, 1.000, 0.989 and 0.997 of qa (best). This is the placement of the loop of `conv` that #451 found on x86_64, where 4.1.0 had gained 5 to 7 % over 4.0.0 by placement alone; any change of `.rodata` moves it, and the alignment flags of 4.3.0 are the follow-up that can hold it.
- **The products, divisions and gcds at 10^5 and 10^6 digits** run their transforms on the thread pool, and their code is unchanged. Their A/A reads 0.976 to 1.057 at the best and 0.949 to 1.025 in the medians in this run. The one cell of theirs above 1.01 in both the best and the median is `divrem` at 10^6 digits, 1.020 (1.011) of qa, inside the spread of its A/A (0.996, median 0.972), and 1.037 (1.000) with the layout pinned: noise.

## Time on aarch64

A GitHub runner `ubuntu-24.04-arm` (Neoverse-V3), run 51590018610 of a temporary workflow on a throwaway branch, deleted after the run. The same protocol: `ab_telemetry.py`, 11 rounds, 4.0.0 as the baseline with its A/A control, `-- --only int`. Five builds with rustc 1.100.0 in the release profile, each from `git archive` of its commit: 4.0.0, qa (13165f4), this branch, and qa and this branch "pinned", with the executable segment on a page boundary and every function aligned to 64 bytes (`-C link-arg=-Wl,-z,separate-code -C llvm-args=-align-all-functions=6`), the alignment that moved `conv` on this architecture in #451. The A/A read 0.998 to 1.000 and every point gave the same fingerprint in every build.

| point | size | 4.0.0, best (median) | branch / qa | branch / 4.0.0 | qa / 4.0.0 | pinned: branch / qa | A/A | fingerprints |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | :---: |
| `conv` | 1,000 | 62 ns (62 ns) | 1.000 (1.000) | 0.984 (0.984) | 0.984 (0.984) | 1.000 (1.000) | 1.000 (1.000) | same |
| `mul` | 1,000 | 1.08 µs (1.08 µs) | 1.000 (1.001) | 1.010 (1.011) | 1.010 (1.010) | 1.000 (1.000) | 1.000 (1.000) | same |
| `sqr` | 1,000 | 765 ns (766 ns) | 1.000 (1.000) | 1.007 (1.007) | 1.007 (1.007) | 1.000 (1.000) | 1.000 (1.000) | same |
| `divrem` | 1,000 | 2.07 µs (2.07 µs) | 1.000 (0.997) | 0.997 (0.996) | 0.998 (0.999) | 0.998 (1.000) | 1.000 (1.000) | same |
| `gcd` | 1,000 | 13.42 µs (13.43 µs) | 1.000 (1.000) | 0.999 (0.999) | 0.999 (0.999) | 1.000 (1.000) | 1.000 (1.000) | same |
| `isqrt` | 1,000 | 1.71 µs (1.72 µs) | 0.999 (0.999) | 0.995 (0.995) | 0.996 (0.997) | 1.000 (1.000) | 1.000 (1.000) | same |
| `from_dec` | 1,000 | 918 ns (919 ns) | 0.974 (0.975) | 0.984 (0.984) | 1.010 (1.009) | 0.977 (0.978) | 1.000 (1.001) | same |
| `to_dec` | 1,000 | 3.66 µs (3.66 µs) | 1.000 (1.000) | 0.998 (0.999) | 0.999 (0.999) | 1.001 (1.001) | 1.000 (0.999) | same |
| `conv` | 10,000 | 412 ns (414 ns) | 1.000 (1.000) | 1.000 (0.998) | 1.000 (0.998) | 1.000 (1.002) | 1.000 (1.000) | same |
| `mul` | 10,000 | 41.31 µs (41.33 µs) | 1.000 (1.000) | 1.000 (1.000) | 1.000 (1.000) | 1.000 (1.000) | 1.000 (1.000) | same |
| `sqr` | 10,000 | 27.96 µs (27.97 µs) | 1.000 (1.000) | 0.996 (0.996) | 0.996 (0.996) | 1.000 (1.000) | 1.000 (1.000) | same |
| `divrem` | 10,000 | 85.38 µs (85.40 µs) | 0.999 (0.999) | 0.999 (0.998) | 0.999 (0.999) | 1.000 (1.000) | 1.000 (1.000) | same |
| `gcd` | 10,000 | 410.99 µs (411.34 µs) | 1.000 (0.999) | 0.999 (0.998) | 0.999 (0.999) | 1.000 (1.000) | 1.000 (1.000) | same |
| `isqrt` | 10,000 | 58.69 µs (58.71 µs) | 0.999 (0.999) | 0.996 (0.996) | 0.997 (0.997) | 1.000 (1.000) | 1.000 (1.000) | same |
| `from_dec` | 10,000 | 59.59 µs (59.65 µs) | 0.996 (0.996) | 0.995 (0.996) | 0.999 (0.999) | 0.996 (0.997) | 1.000 (1.000) | same |
| `to_dec` | 10,000 | 111.37 µs (111.39 µs) | 0.999 (0.999) | 0.997 (0.997) | 0.998 (0.998) | 1.000 (1.000) | 1.000 (1.000) | same |
| `conv` | 100,000 | 3.76 µs (3.77 µs) | 1.001 (1.000) | 1.001 (1.000) | 1.000 (1.000) | 1.000 (0.997) | 1.000 (0.998) | same |
| `mul` | 100,000 | 387.88 µs (390.04 µs) | 0.989 (0.990) | 0.997 (0.999) | 1.008 (1.009) | 1.001 (0.998) | 0.998 (0.998) | same |
| `sqr` | 100,000 | 304.31 µs (305.49 µs) | 0.991 (0.992) | 1.000 (1.000) | 1.009 (1.008) | 1.000 (0.999) | 1.000 (0.999) | same |
| `divrem` | 100,000 | 2.45 ms (2.46 ms) | 1.000 (0.998) | 1.001 (1.000) | 1.001 (1.001) | 1.000 (1.000) | 1.000 (0.999) | same |
| `gcd` | 100,000 | 16.31 ms (16.33 ms) | 1.000 (1.001) | 1.001 (1.001) | 1.000 (1.000) | 1.000 (0.999) | 1.000 (0.999) | same |
| `isqrt` | 100,000 | 1.92 ms (1.92 ms) | 0.998 (1.000) | 0.999 (1.000) | 1.001 (1.001) | 1.000 (1.000) | 1.000 (1.000) | same |
| `from_dec` | 100,000 | 1.93 ms (1.93 ms) | 0.996 (0.996) | 0.999 (0.999) | 1.003 (1.003) | 0.999 (0.998) | 1.000 (1.000) | same |
| `to_dec` | 100,000 | 3.54 ms (3.54 ms) | 0.999 (0.999) | 0.998 (0.998) | 0.999 (0.999) | 1.000 (1.000) | 1.000 (1.000) | same |
| `conv` | 1,000,000 | 37.73 µs (37.79 µs) | 1.000 (1.000) | 1.000 (1.000) | 1.000 (1.000) | 1.000 (0.998) | 1.000 (1.000) | same |
| `mul` | 1,000,000 | 3.49 ms (3.49 ms) | 0.994 (0.995) | 0.997 (1.000) | 1.004 (1.005) | 1.001 (1.001) | 0.998 (0.999) | same |
| `sqr` | 1,000,000 | 2.65 ms (2.66 ms) | 0.992 (0.994) | 0.998 (1.000) | 1.006 (1.006) | 1.000 (1.001) | 0.999 (1.001) | same |
| `divrem` | 1,000,000 | 36.26 ms (36.33 ms) | 0.997 (0.998) | 0.999 (0.999) | 1.002 (1.001) | 0.999 (1.000) | 0.999 (1.000) | same |
| `gcd` | 1,000,000 | 317.70 ms (318.17 ms) | 0.997 (0.997) | 1.000 (1.000) | 1.003 (1.002) | 1.000 (1.000) | 1.000 (1.000) | same |
| `isqrt` | 1,000,000 | 32.38 ms (32.42 ms) | 0.997 (0.998) | 0.999 (0.999) | 1.002 (1.002) | 1.001 (1.000) | 1.000 (1.000) | same |
| `from_dec` | 1,000,000 | 19.90 ms (19.92 ms) | 0.995 (0.995) | 0.999 (1.000) | 1.004 (1.004) | 0.997 (0.998) | 1.000 (1.000) | same |
| `to_dec` | 1,000,000 | 79.03 ms (79.11 ms) | 0.998 (0.998) | 0.999 (0.999) | 1.001 (1.001) | 1.001 (1.000) | 1.000 (1.000) | same |

A/A of the best: 0.998 to 1.000; rounds per build: 11

- **`from_dec` takes 0.974 (0.975) of the time of qa at 1,000 digits**, 0.977 (0.978) pinned, and 0.995 to 0.996 at 10^4 to 10^6 digits. Against 4.0.0 it takes 0.984 at 1,000 digits, where qa took 1.010 on this runner.
- **No other point moves:** every ratio of the branch to qa lies between 0.989 and 1.001, and between 0.998 and 1.001 pinned. The linker here is not LLD (`.comment` names none): `.text` starts 64 bytes later in the branch, at `0xa280` against `0xa240`, a whole multiple of 64 that leaves every function before `parse_chunks` at the same offset modulo 64, and `conv` reads 1.000 of qa.
- `mul` at 1,000 digits reads 1.010 (1.011) of 4.0.0, as qa does (1.010): the open point of #451 on aarch64, inherited from 4.1.0, which this change leaves as it was (1.000 of qa).

The machine code of the loop on this runner shows the same register allocation as on x86_64. On the common path of one chunk qa takes 28 instructions: right after `blr x8`, the call of `mul_1_in`, `ldp x24, x23, [sp, #32]` reloads the pointer and the length, and the length is stored back at each push. 4.0.0 also takes 28, with the pointer kept in `x21`. Both read the dispatch state with an acquiring load (`ldar`), the level and the table in every chunk. The branch takes 19 instructions with no access to the stack: `blr x19`, the pointer in `x20`, the length in `x22` and the capacity in `x23`.

## Again against the qa of 4.2.1 (x86_64, 2026-12-26)

The plan of 4.2.1 moved this change to the 4.2 line as V421-3.6 (#511). Since the run above, `qa` has taken in 4.2.0 and the first tickets of 4.2.1; the crate `ceexp-bigint` is the same in both trees, but `ceexp_core` is not (`transcendentals.rs`, #504), so the telemetry binary is laid out anew. This run measures the change again on the same machine, against `qa` at 42fa163 and the tag `v4.2.0`.

Six builds with rustc 1.100.0 in the release profile, each from `git archive` at a path of the same length and in a cargo profile of its own: `qa` (42fa163), the branch (0ab897b, which adds only the version 0.1.1 to the code measured above), `4.2.0` (the tag), `qa` and the branch with the executable segment on a page boundary (pinned), and the `4.0.0` build of the release run of 4.2.0. `benchmarks/ab_telemetry.py`: 11 rounds, `qa` as the baseline, run twice per round (the A/A column), seed 20261226, `-- --only int`; best (median) of the 11 rounds.

The desktop of the machine was in use during the run, so the noise is wider than on 2026-12-24 where the transforms run on the thread pool (10^5 and 10^6 digits): A/A of the best from 0.911 to 1.261, of the medians from 0.891 to 1.028.

| point | size | qa, best (median) | branch / qa | branch / 4.2.0 | 4.2.0 / qa | pinned: branch / qa | branch / 4.0.0 | qa / 4.0.0 | A/A | fingerprints |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | :---: |
| `conv` | 1,000 | 72 ns (74 ns) | 0.931 (0.946) | 0.985 (1.000) | 0.944 (0.946) | 1.015 (0.986) | 0.931 (0.933) | 1.000 (0.987) | 1.000 (1.014) | same |
| `mul` | 1,000 | 1.30 µs (1.34 µs) | 0.989 (0.994) | 1.002 (1.019) | 0.987 (0.975) | 1.008 (0.969) | 1.000 (0.987) | 1.011 (0.993) | 0.991 (1.001) | same |
| `sqr` | 1,000 | 851 ns (890 ns) | 0.987 (0.974) | 1.002 (1.000) | 0.985 (0.974) | 0.996 (0.976) | 0.999 (0.964) | 1.012 (0.990) | 0.988 (0.982) | same |
| `divrem` | 1,000 | 2.33 µs (2.38 µs) | 0.988 (0.992) | 0.989 (0.990) | 0.999 (1.003) | 1.003 (0.987) | 0.998 (0.982) | 1.010 (0.990) | 0.991 (1.004) | same |
| `gcd` | 1,000 | 20.77 µs (21.45 µs) | 1.006 (0.997) | 1.004 (0.991) | 1.002 (1.006) | 0.995 (0.993) | 1.013 (1.019) | 1.008 (1.022) | 0.998 (0.996) | same |
| `isqrt` | 1,000 | 2.03 µs (2.13 µs) | 1.016 (0.994) | 1.018 (0.994) | 0.998 (1.000) | 1.000 (0.984) | 1.018 (1.019) | 1.002 (1.025) | 1.004 (0.987) | same |
| `from_dec` | 1,000 | 924 ns (963 ns) | 0.961 (0.938) | 0.960 (0.940) | 1.001 (0.998) | 0.957 (0.949) | 0.977 (0.967) | 1.017 (1.031) | 1.006 (1.000) | same |
| `to_dec` | 1,000 | 5.29 µs (5.56 µs) | 0.996 (0.968) | 0.998 (0.989) | 0.998 (0.980) | 1.007 (0.991) | 1.001 (0.984) | 1.005 (1.016) | 1.009 (0.996) | same |
| `conv` | 10,000 | 495 ns (521 ns) | 0.935 (0.916) | 1.002 (0.988) | 0.933 (0.927) | 1.002 (0.994) | 0.941 (0.941) | 1.006 (1.028) | 1.010 (0.985) | same |
| `mul` | 10,000 | 45.68 µs (47.09 µs) | 0.993 (0.998) | 0.993 (1.005) | 0.999 (0.993) | 0.996 (0.999) | 1.001 (1.000) | 1.008 (1.002) | 0.999 (1.007) | same |
| `sqr` | 10,000 | 30.30 µs (30.89 µs) | 0.980 (0.995) | 0.998 (0.998) | 0.982 (0.997) | 0.995 (1.013) | 1.005 (1.014) | 1.026 (1.019) | 0.981 (0.984) | same |
| `divrem` | 10,000 | 93.19 µs (95.84 µs) | 1.009 (0.997) | 1.000 (0.982) | 1.009 (1.015) | 1.001 (0.985) | 1.004 (0.982) | 0.996 (0.984) | 1.002 (1.002) | same |
| `gcd` | 10,000 | 735.91 µs (764.59 µs) | 1.007 (1.001) | 1.004 (1.004) | 1.003 (0.997) | 1.005 (1.007) | 1.004 (1.021) | 0.997 (1.020) | 1.001 (0.983) | same |
| `isqrt` | 10,000 | 65.74 µs (67.12 µs) | 0.987 (0.995) | 1.008 (0.990) | 0.979 (1.005) | 1.000 (0.993) | 1.002 (1.014) | 1.015 (1.019) | 0.982 (0.997) | same |
| `from_dec` | 10,000 | 65.51 µs (67.62 µs) | 0.985 (0.982) | 0.994 (0.975) | 0.990 (1.007) | 0.990 (0.984) | 0.997 (0.971) | 1.012 (0.989) | 0.990 (1.007) | same |
| `to_dec` | 10,000 | 135.64 µs (138.63 µs) | 0.999 (1.011) | 1.001 (0.999) | 0.998 (1.012) | 1.000 (1.012) | 1.003 (0.998) | 1.003 (0.987) | 0.996 (1.002) | same |
| `conv` | 100,000 | 5.26 µs (5.52 µs) | 0.998 (0.995) | 1.002 (0.991) | 0.996 (1.004) | 1.027 (0.996) | 0.998 (0.991) | 1.000 (0.996) | 1.026 (1.006) | same |
| `mul` | 100,000 | 622.85 µs (822.72 µs) | 0.924 (0.911) | 0.911 (0.963) | 1.015 (0.946) | 0.955 (0.897) | 1.028 (0.948) | 1.113 (1.041) | 0.911 (0.891) | same |
| `sqr` | 100,000 | 496.17 µs (595.37 µs) | 0.972 (0.983) | 0.956 (1.036) | 1.017 (0.950) | 0.996 (0.966) | 1.063 (1.019) | 1.093 (1.036) | 0.932 (0.974) | same |
| `divrem` | 100,000 | 3.31 ms (3.59 ms) | 0.979 (0.965) | 0.985 (0.979) | 0.994 (0.985) | 1.020 (1.008) | 1.007 (0.987) | 1.028 (1.022) | 0.979 (1.005) | same |
| `gcd` | 100,000 | 20.70 ms (21.74 ms) | 1.008 (0.982) | 1.010 (0.995) | 0.998 (0.987) | 0.989 (0.992) | 0.996 (0.988) | 0.988 (1.006) | 1.006 (0.982) | same |
| `isqrt` | 100,000 | 2.41 ms (2.59 ms) | 1.001 (0.978) | 0.996 (0.976) | 1.005 (1.003) | 0.983 (1.005) | 0.996 (1.007) | 0.995 (1.029) | 1.003 (0.994) | same |
| `from_dec` | 100,000 | 2.30 ms (2.39 ms) | 0.996 (0.984) | 1.001 (0.991) | 0.995 (0.993) | 0.990 (0.979) | 0.991 (0.990) | 0.994 (1.007) | 1.014 (1.003) | same |
| `to_dec` | 100,000 | 4.14 ms (4.28 ms) | 1.000 (1.003) | 1.001 (1.000) | 0.999 (1.003) | 0.994 (0.992) | 1.007 (1.002) | 1.007 (0.999) | 1.000 (1.012) | same |
| `conv` | 1,000,000 | 59.34 µs (61.89 µs) | 0.988 (0.987) | 1.007 (1.006) | 0.981 (0.981) | 0.984 (0.991) | 1.006 (1.000) | 1.019 (1.013) | 1.009 (1.004) | same |
| `mul` | 1,000,000 | 5.35 ms (8.40 ms) | 1.187 (0.909) | 1.000 (0.999) | 1.187 (0.910) | 0.894 (0.952) | 1.041 (0.967) | 0.877 (1.064) | 1.261 (0.963) | same |
| `sqr` | 1,000,000 | 4.72 ms (5.85 ms) | 0.976 (0.974) | 1.127 (0.943) | 0.866 (1.032) | 0.963 (1.067) | 1.097 (0.967) | 1.125 (0.993) | 1.034 (0.969) | same |
| `divrem` | 1,000,000 | 52.84 ms (59.24 ms) | 1.025 (1.004) | 1.022 (1.018) | 1.003 (0.986) | 0.995 (0.969) | 1.045 (1.015) | 1.019 (1.011) | 0.990 (1.008) | same |
| `gcd` | 1,000,000 | 448.15 ms (517.34 ms) | 1.012 (1.004) | 1.012 (0.992) | 1.000 (1.013) | 0.988 (0.960) | 1.019 (0.975) | 1.007 (0.971) | 1.016 (1.013) | same |
| `isqrt` | 1,000,000 | 46.27 ms (49.53 ms) | 1.010 (1.022) | 1.007 (0.992) | 1.004 (1.030) | 0.997 (1.018) | 0.999 (1.011) | 0.989 (0.990) | 1.000 (1.028) | same |
| `from_dec` | 1,000,000 | 29.87 ms (33.61 ms) | 1.012 (1.008) | 0.972 (1.020) | 1.042 (0.988) | 0.991 (0.931) | 1.008 (1.008) | 0.996 (1.001) | 1.022 (0.989) | same |
| `to_dec` | 1,000,000 | 104.35 ms (108.81 ms) | 0.994 (0.994) | 1.008 (0.975) | 0.987 (1.019) | 0.994 (0.987) | 1.019 (0.990) | 1.025 (0.995) | 0.981 (1.015) | same |

A/A of the best: 0.911 to 1.261; of the medians: 0.891 to 1.028; rounds per build: 11

Every fingerprint is the same in the six builds, and the branch gives the same 32 fingerprints with `CEEXP_ASM_MODE=scalar`, the safe mirror of the kernels.

- **`from_dec` at 1,000 digits takes 0.961 (0.938) of the time of `qa`, 0.957 (0.949) pinned, and 0.960 (0.940) of 4.2.0**: about 888 ns against 924 and 925. `qa` reads 1.017 (1.031) of 4.0.0, the loss of 4.1.0 that 4.2.0 kept, and the branch 0.977 (0.967). A repetition with `qa`, the branch and the pinned pair (seed 20261227; A/A of the best from 0.934 to 1.047) gives 0.957 (0.939), and 0.956 (0.973) pinned. At 10^4 and 10^5 digits the branch takes 0.985 (0.982) and 0.996 (0.984) of `qa`, and 0.995 (0.983) and 0.984 (0.996) in the repetition.
- **`conv` is placement again, this time the other way.** Its code is the same in every build. In this `qa` the change of `ceexp_core` moved it to the placement of 4.0.0: 72 ns and 495 ns at 10^3 and 10^4 digits, as 4.0.0 takes (72 and 492), against 67 and 463 in the branch and 68 and 462 in 4.2.0. With the executable segment on a page boundary `qa` takes 67 and 463 too, and the branch reads 1.015 (0.986), 1.002 (0.994) and 1.027 (0.996) of it up to 10^5 digits, where the A/A is 1.026; in the repetition, 1.000 (0.986), 0.994 (0.988) and 1.001 (0.972). The `qa` of 4.2.1 therefore reads 1.06 to 1.07 of 4.2.0 in `conv` at 10^3 and 10^4 digits in this binary, by placement alone, and this branch happens to lay it out as 4.2.0 did. The telemetry binary is not laid out as the extension module is; the placement of `conv` is the open point of #451 that V421-5.1 (#515) and the run of V421-6.1 (#517) take up.
- **The products, divisions, square roots and gcds at 10^5 and 10^6 digits** run their transforms on the pool of 8 threads, and their code is unchanged. Their ratios swing both ways between the runs, as far as their A/A. Three cells read above 1.01 of `qa` at the best in both runs, `mul`, `divrem` and `isqrt` at 10^6 digits (1.187 and 1.023, 1.025 and 1.015, 1.010 and 1.014), with medians on both sides of 1 (0.909 and 1.017, 1.004 and 0.994, 1.022 and 0.982) and pinned ratios of 0.894 and 0.944, 0.995 and 1.023, 0.997 and 0.958. On one thread, which takes the pool out, none of the 32 points reads above 1.01 of `qa`: those three read 0.980, 1.005 and 1.001.
- **Cells above 1.01 that did not repeat:** in the first run `isqrt` at 10^3 digits, 1.016 (0.994) of `qa` and 1.018 (0.994) of 4.2.0, then 1.002 (0.993) in the repetition and 0.995 (0.996) on one thread, and `gcd` and `from_dec` at 10^6 digits; in the repetition `gcd` at 10^4 digits and `sqr` at 10^5 and 10^6, and `to_dec` at 10^6 digits. Against 4.2.0 the first run also has `sqr`, `divrem` and `gcd` at 10^6 digits above 1.01 at the best (1.127, 1.022 and 1.012; 0.943, 1.018 and 0.992 in the medians), on the pool, where `qa` and 4.2.0 differ by up to 1.187 themselves.

The machine code of the loop is the one described above in both trees. In `qa` at 42fa163 the call of `mul_1_in`, `call *0x78(%rcx,%rax,1)`, reads the state of the dispatch, the level and the address of the table in every chunk and is followed by the reloads of the pointer and the length (`mov 0x8(%rsp),%rbp`, `mov 0x10(%rsp),%r12`); the push compares the capacity in memory and can call the growth through the GOT. In the branch the loop calls `*%r14`, keeps the pointer and the length in `r13` and `rbp`, and compares the capacity before the push (`cmp 0x10(%rsp),%rbp`); the growth is gone from the function (260 instructions against 267).

### On one thread

`RAYON_NUM_THREADS=1`, `qa` and the branch, 11 rounds, seed 20261228, `-- --only int`; best (median) of the 11 rounds. A/A of the best from 0.980 to 1.016, of the medians from 0.957 to 1.036; every fingerprint the same.

| point | size | qa, best (median) | branch / qa | A/A | fingerprints |
| :--- | ---: | ---: | ---: | ---: | :---: |
| `conv` | 1,000 | 71 ns (71 ns) | 0.944 (0.958) | 1.000 (1.014) | same |
| `mul` | 1,000 | 1.28 µs (1.29 µs) | 0.996 (0.995) | 0.995 (0.997) | same |
| `sqr` | 1,000 | 838 ns (845 ns) | 0.994 (0.995) | 1.001 (0.996) | same |
| `divrem` | 1,000 | 2.29 µs (2.33 µs) | 0.999 (0.995) | 1.002 (0.993) | same |
| `gcd` | 1,000 | 20.56 µs (20.79 µs) | 1.001 (0.996) | 1.003 (1.000) | same |
| `isqrt` | 1,000 | 2.02 µs (2.03 µs) | 0.995 (0.996) | 0.999 (1.001) | same |
| `from_dec` | 1,000 | 920 ns (925 ns) | 0.960 (0.956) | 1.000 (1.006) | same |
| `to_dec` | 1,000 | 5.24 µs (5.27 µs) | 1.001 (0.998) | 1.002 (1.001) | same |
| `conv` | 10,000 | 491 ns (493 ns) | 0.939 (0.939) | 0.998 (1.000) | same |
| `mul` | 10,000 | 45.29 µs (45.51 µs) | 0.994 (0.993) | 0.999 (0.999) | same |
| `sqr` | 10,000 | 29.50 µs (29.61 µs) | 0.993 (0.992) | 1.001 (1.001) | same |
| `divrem` | 10,000 | 92.84 µs (93.43 µs) | 0.999 (1.001) | 0.999 (0.998) | same |
| `gcd` | 10,000 | 733.85 µs (735.44 µs) | 0.999 (1.000) | 0.999 (1.000) | same |
| `isqrt` | 10,000 | 63.82 µs (64.50 µs) | 1.001 (0.999) | 1.003 (1.000) | same |
| `from_dec` | 10,000 | 64.59 µs (64.76 µs) | 0.992 (0.993) | 0.997 (1.000) | same |
| `to_dec` | 10,000 | 134.33 µs (134.88 µs) | 0.998 (0.999) | 1.001 (0.999) | same |
| `conv` | 100,000 | 5.25 µs (5.36 µs) | 0.974 (0.977) | 0.995 (1.013) | same |
| `mul` | 100,000 | 1.36 ms (1.36 ms) | 0.991 (0.994) | 1.002 (0.998) | same |
| `sqr` | 100,000 | 940.52 µs (945.36 µs) | 0.991 (0.994) | 1.001 (1.002) | same |
| `divrem` | 100,000 | 3.31 ms (3.33 ms) | 0.995 (0.996) | 0.995 (1.001) | same |
| `gcd` | 100,000 | 20.53 ms (20.59 ms) | 0.995 (0.999) | 0.999 (0.999) | same |
| `isqrt` | 100,000 | 2.32 ms (2.32 ms) | 0.998 (0.998) | 1.001 (1.001) | same |
| `from_dec` | 100,000 | 2.28 ms (2.29 ms) | 0.993 (0.999) | 1.004 (1.001) | same |
| `to_dec` | 100,000 | 4.10 ms (4.12 ms) | 0.994 (0.997) | 1.000 (1.000) | same |
| `conv` | 1,000,000 | 57.94 µs (59.35 µs) | 0.991 (0.985) | 1.005 (0.998) | same |
| `mul` | 1,000,000 | 13.39 ms (13.74 ms) | 0.980 (1.009) | 0.980 (0.987) | same |
| `sqr` | 1,000,000 | 9.67 ms (9.88 ms) | 0.980 (0.998) | 0.990 (1.005) | same |
| `divrem` | 1,000,000 | 73.20 ms (78.02 ms) | 1.005 (0.985) | 0.999 (0.957) | same |
| `gcd` | 1,000,000 | 546.18 ms (571.75 ms) | 1.003 (0.985) | 1.000 (0.979) | same |
| `isqrt` | 1,000,000 | 58.96 ms (60.31 ms) | 1.001 (1.014) | 0.999 (1.036) | same |
| `from_dec` | 1,000,000 | 40.82 ms (42.83 ms) | 0.988 (1.011) | 1.005 (1.014) | same |
| `to_dec` | 1,000,000 | 114.93 ms (118.17 ms) | 0.995 (1.001) | 1.016 (1.002) | same |

## Tried and left out

A first A5.2 run up to 10^4 digits (11 rounds, 4.0.0 as the baseline, A/A 0.995 to 1.007, every fingerprint equal) compared four shapes of the loop, each built from qa:

| shape | `from_dec` 1,000 / 4.0.0 | / qa | `from_dec` 10,000 / 4.0.0 | / qa |
| :--- | ---: | ---: | ---: | ---: |
| qa | 1.019 (1.014) | | 1.004 (1.007) | |
| a. the table read once, the push unchanged | 0.986 (0.978) | 0.967 (0.964) | 1.006 (1.004) | 1.002 (0.998) |
| b. the assertion before the push, the table read per chunk | 0.983 (0.981) | 0.965 (0.968) | 1.002 (0.999) | 0.999 (0.993) |
| c. both (this branch) | 0.973 (0.973) | 0.955 (0.959) | 0.994 (0.996) | 0.990 (0.989) |
| d. the table read once, the limbs in a buffer of their final length (`resize`, so `malloc` and a fill of zeros), the length kept by the loop, `split_at_mut` | 0.984 (0.985) | 0.966 (0.971) | 1.004 (1.004) | 1.000 (0.997) |

Best (median) of the 11 rounds. In a the vector stays on the stack, its length loaded and stored in every chunk, and its pointer in a register as in 4.0.0; in b the vector leaves the stack, but the dispatch is read in every chunk; d pays two bounds checks per chunk and reloads the address of the table from the stack. Only c gains at 10,000 digits. Shape d is close to the prototype of #451, which was 3.1 % slower than qa at 1,000 digits: it also keeps the limbs in a zeroed buffer with bounds checks, but reads the table once and takes the buffer from `resize` (`malloc` and a fill of zeros), where the prototype used `vec![0; n]`, a zeroed allocation that goes to `calloc`. Shape d reads 0.966 of qa and shape a, with the table read once alone, 0.967: the zeros and the bounds checks of d cost about what the vector on the stack costs in a, far from 3 %. The loss of that prototype came from elsewhere, possibly the allocation through `calloc`, which was not measured apart. The same run shows the placement of `conv` at work: shape a adds no panic site and leaves `.text` where qa has it, and `conv` read 0.947 and 0.931 of 4.0.0 at 10^3 and 10^4 digits, as in qa; b, c and d each add one (an assertion or two bounds checks), `.text` starts 32 bytes later in all three, and `conv` read 0.996 to 1.013 of 4.0.0.

## Tests

`radix::tests::the_largest_numbers_fill_the_capacity` parses the nines of every length from 1 to 1,300 digits with `parse_chunks` and checks each against Horner's rule over 19-digit chunks in `u128`. The nines are the largest number of each length, and at 634 lengths from 20 to 1,291 digits they need every limb of the capacity, so the assertion before each push holds there with no limb to spare; past 1,291 digits the capacity always keeps a limb or more in reserve. Under Miri the test takes the lengths up to 60. The tests that already covered `parse_chunks` are unchanged: random digits at 16 lengths from 1 to 50,000 digits and runs of zeros against Horner's rule, leading zeros before short and long texts, and the work by halves on short leaves against `parse_chunks` itself, with runs of zeros and of nines.

## Reproduce

Each tree from `git archive` at a path of the same length, each built in a cargo profile of its own in one target directory, with rustc 1.100.0; the pinned builds of x86_64 add the linker flag:

```bash
cargo build --locked --config 'profile.pcqa.inherits="release"' --profile pcqa -p ceexp_core --example telemetry
RUSTFLAGS='-C link-arg=-Wl,-z,separate-code' cargo build --locked --config 'profile.pcqs.inherits="release"' --profile pcqs -p ceexp_core --example telemetry
python3 benchmarks/ab_telemetry.py --build 4.0.0=BIN_400 --build qa=BIN_QA --build branch=BIN_BRANCH --rounds 11 --seed 20261224 --out OUT -- --only int
RAYON_NUM_THREADS=1 python3 benchmarks/ab_telemetry.py --build qa=BIN_QA --build branch=BIN_BRANCH --rounds 11 --seed 20261228 --out OUT -- --only int
objdump -d -C --no-show-raw-insn BIN_QA | awk '/radix::parse_chunks>:$/{p=1} p&&/^$/{exit} p'
```
