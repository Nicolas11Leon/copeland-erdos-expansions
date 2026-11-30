# Applications: current, possible, and ruled out

Each item states what has been demonstrated and what has not.

## Demonstrated

1. **Test vectors for arbitrary-precision arithmetic.** Each certified term of the Engel and Pierce
   expansions depends on all the digits used before it, and the terms reconstruct `C` exactly to the
   available precision. A big-integer or decimal library that reproduces the b-files and the
   reconstruction is checked on multiplications and divisions of numbers with up to 10⁶ digits.
   Demonstrated here with two independent engines (Python `int` and `decimal`).
2. **Negative control with provable hidden structure for randomness test suites.** The residue and
   its base-9 variant pass TestU01 SmallCrush, PractRand up to 2²⁸ bytes and NIST STS, although the base-9
   stream consists only of quadratic residues. A suite under development can be validated against a
   stream that is known, by proof, not to be random.
3. **Seedless, reproducible deterministic sequences.** Any platform that follows the definition gets
   the same values with no stored seed or state, which is useful for reproducible procedural content
   (for example generative music). Throughput: about 3 million values per second in C.
4. **Teaching material.** The objects connect Egyptian fractions, Engel and Pierce expansions, the
   period of `1/p`, multiplicative orders, quadratic reciprocity and normal numbers, with complete
   proofs at undergraduate level and runnable code.

## Possible (hypotheses, not demonstrated)

5. **Empirical data on an open question.** `C` is normal in base 10 (Copeland–Erdős, 1946), but
   normality in base 10 is not known to imply typical behaviour of the Engel or Pierce expansion. The
   certified terms allow the growth of `aₖ^{1/k}` to be compared with the almost-everywhere value.
6. **A test bed for order heuristics.** The counts of `r(n) = 1` give a sparse sequence of moduli on
   which predictions of Artin type (distribution of `ord_p(10)`) can be compared with data.
7. **Public "nothing-up-my-sleeve" constants** for non-adversarial uses (test data, simulation
   seeds), provided the quadratic-character structure proved in the paper is acceptable for the application.

## Ruled out by the experiments

- **General-purpose random number generation:** about 280 times slower than xoshiro256**, and each
  value carries only `log₂ pₙ` bits (24 bits at `n = 10⁶`).
- **Cryptography:** the quadratic character of every value is predictable given `pₙ`.
- **Rational approximation of `C`:** the partial sums of the block-wise expansion have exponents
  `log(1/error)/log(denominator)` falling from 0.94 to 0.06, worse than truncated decimals (1) and
  continued fractions (≥ 2).
