# ADR-0017: The Elementary Functions Return the Optimal Enclosure

- **Status:** Accepted
- **Date:** 2026-12-30
- **Issues:** #553 and #554 (Python), #555 (native kernels, contract 15); epic E2 of [`BACKLOG_V4_3.md`](../plans/BACKLOG_V4_3.md). Follows [ADR-0004](0004-nucleo-rust-opcional-ceexp-core.md) and [ADR-0006](0006-reales-perezosos-en-python-sobre-nucleos-nativos.md)

## Context

Until 4.2.1, `exp`, `ln`, `sin`, `cos`, `tan`, `atan` and `x**y` of an interval ran interval arithmetic through every step of their reductions and series. The enclosure was valid, and its ends were a by-product of the algorithm: the last bits depended on the number of terms and of halvings. Three problems follow.

1. **The algorithm could not change.** All backends must return the same bits, so the Rust kernels followed the Python code step by step, including its choices: one product per term, no constant kept between calls, both ends carried through every operation. A faster method would have returned other enclosures, equally valid, and changed the results of the library each time.
2. **They were slow.** At 1,024 bits, 1.5 ms for `exp` and 2.6 for `ln` in pure Python. The native kernels took from 1.6 to 27 times what `mpmath` takes with gmpy2.
3. **Wide intervals had no good answer.** `sin` and `cos` halved a wide argument and then doubled it back, so `[0, 10]` gave an interval far wider than `[-1, 1]`, or ran out of memory; `ln` and `atan` needed a special case to end at all (#504).

## Decision

1. **The result is defined by the function, not by the algorithm.** At scale $p$, a function $f$ on $[a, b]$ returns the optimal enclosure $[\lfloor 2^p \min f \rfloor, \lceil 2^p \max f \rceil]\,2^{-p}$, the narrowest interval of that scale that holds $f([a, b])$. `sin` and `cos` reach $\pm 1$ where a multiple of $\pi/2$ lies inside, and `tan` raises `ZeroDivisionError` where an odd one does.
2. **Large ends keep $p + 128$ significant bits.** An end of absolute value $2^{128}$ or more is rounded outward to that many bits. Otherwise `exp(300000)` at 64 bits would need 433,000.
3. **Every end is proved.** A kernel evaluates $f$ at one point with integers alone and returns a bound of its error. The end is the integer on which both sides of the bound agree, with more bits until they do. They come to agree because $f$ is transcendental at every dyadic point but one (Lindemann and Weierstrass). That point, the arguments next to it, and the powers whose value is dyadic are decided by exact comparisons. The bounds and their proofs are in [`docs/elementary_functions.md`](../elementary_functions.md).
4. **One implementation of each function in each language.** `ceexp.compute._elementary` holds it for Python, and the interval code that it replaces is deleted. The native kernels of contract 15 (`ceexp_core::elementary`) do the same for the two versions of 4.2, on intervals and on balls. Python and Rust no longer need the same algorithm, only the same definition.
5. **What stays between calls has a cap.** `ln 2` and $\pi$, up to $2^{22}$ bits each, and 128 entries of tables for `ln` and `atan`, under 50 kB in all. The native kernels keep `ln 2` and $\pi/4$, at most 1.3 MB each.
6. **No new public name.** The functions keep their names, arguments, exceptions and messages.

## Consequences

- **Every enclosure of these functions may be narrower than in 4.2.1, never wider.** On 149,988 seeded boxes none leaves the enclosure of 4.2.1, 68,768 are the same, and 116 have an answer where 4.2.1 raised. `tests/fixtures/frozen_v4_2_1.json` keeps the distance of each of its 442 enclosures to the optimal one, which may only fall.
- **Digits and terms of expansions do not change:** they are functions of the real number. A certificate built from the ends of `NLPReal.interval` does carry the new ends, and so another `interval_sha256`.
- **Speed in pure Python against 4.2.1,** from 64 to 4,096 bits, on an i5-10300H: `exp` 19 to 26 times, `ln` 12 to 58, `atan` 14 to 63, `sin` and `cos` 14 to 31, `tan` 17 to 32, `x**y` 13 to 45, on points and on intervals three units wide. No size measured is slower: 7 times or more below 64 bits, and 33 to 128 at 16,384. At 65,536 bits 4.2.1 took 32 s for `exp` and 55 for `tan`, and this version 0.3; at 131,072 it takes 1.2 to 2.8 s.
- **Speed in Rust.** From Python, against 4.2.1 with its own `ceexp-core`: 2 to 5 times at 64 bits, 14 to 20 at 1,024 and 31 to 56 at 4,096. The kernels alone take less time than MPFR up to 4,096 bits, and than `mpmath` with gmpy2 up to 65,536 ([contract](../native/contract.md#contract-version-15)).
- **Memory.** At their peak `exp`, and `ln` away from 1, take a quarter of the memory of 4.2.1. The arctangent takes up to 2.3 times as much, 418 kB at 65,536 bits: it keeps the powers of a block of its series.
- **Later algorithms change no result.** Methods for a million bits (#558), other crossovers or a table for `exp` only have to prove their bound.
- **A slower language bridge costs relatively more.** At 64 bits a native call spends 1.5 to 2.1 µs crossing, and its kernel 0.6 to 1.3; it spent up to 5.4 before #557.
- **Correctness rests on the bounds,** each one proved in the document above. `tests/test_elementary.py` checks each bound where the roundings are largest, and the ends against an oracle that shares no reduction with them. The tests of the native kernels do the same, and both languages, with their different series and reductions, are compared bit for bit.
- **When to revisit.** If a function without that transcendence result is added (`gamma`, `zeta` at a rational point), its loop may not end, and it needs another definition or a limit of precision.

## Alternatives Considered

- **Keep the enclosures of 4.2.1 and optimize the kernels.** The bits fix one product per term and both ends in every step, which is where the time goes.
- **Round to within one unit, as a ball does.** It saves a second evaluation, which fewer than one call in 40,000 needs, but the last bit would again depend on the algorithm, and with it the parity between backends.
- **Use MPFR through gmpy2.** Its results are correctly rounded, but it is an optional dependency, LGPL, and the pure-Python and Rust backends would still need their own code with the same bits.
- **Floating-point first guesses.** `AGENTS.md` forbids certified results that rest on `float64`. Here a guess only affects the speed, but integers cost the same at these sizes and leave nothing to argue about.
