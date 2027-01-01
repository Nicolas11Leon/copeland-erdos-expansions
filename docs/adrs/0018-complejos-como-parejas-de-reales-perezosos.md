# ADR-0018: A Complex Number Is a Pair of Lazy Reals

- **Status:** Accepted
- **Date:** 2027-01-01
- **Issues:** #559 (rectangles and exact numbers), #560 (`NLPComplex`, contract 17); epic E3 of [`BACKLOG_V4_3.md`](../plans/BACKLOG_V4_3.md). Follows [ADR-0006](0006-reales-perezosos-en-python-sobre-nucleos-nativos.md) and [ADR-0017](0017-recintos-optimos-de-las-funciones-elementales.md)

## Context

Up to 4.2.1 `ceexp` has no complex numbers. Version 4.3.0 needs them for continued fractions over the Gaussian integers (epic E6), where each step rounds both parts of a quotient to the nearest integer and has to prove it, and for series with complex terms. Three requirements:

1. **Each part has its own digits.** In $1 + 10^{-40} i$ the imaginary part counts as much as the real one.
2. **The same digits on the four backends,** as for every other number of the library.
3. **Branches that a user can predict.** The argument jumps across the negative real axis, and with it the logarithm, the square root and the powers.

## Decision

1. **`NLPComplex(re, im)` is a pair of `NLPReal`,** not a new kind of number. An operation builds the expressions of its two parts from those of its operands. The digits, the caches, the errors and the native evaluator are those of the reals, and a faster evaluator makes the complex numbers faster too.
2. **Three new operations on the reals:** the angle `atan2(y, x)` and the two parts of the principal square root of $x + iy$. Every other function is a formula on operations that existed ([`docs/complex_numbers.md`](../complex_numbers.md), section 8). These three cannot be formulas: `atan(y/x)` and $\sqrt{(|z| + x)/2}$ take one form or another according to the signs of $x$ and $y$, and building an expression must not evaluate anything. As operations, they look at the signs when the digits are asked, with the enclosures that they have then.
3. **The rectangles are the least ones.** `ComplexInterval` holds two intervals of the same scale, and each operation returns the narrowest rectangle of that scale, as ADR-0017 does for the elementary functions: the result depends on the operation and its operands alone, not on the algorithm. `atan2_interval` does the same for the angles of a box. Integer powers are the exception, two units wide at most.
4. **Contract 17** adds the kernel `atan2_interval(y, x, bits)` and the three operations to those that `lazy_digits` reads.
5. **The branches are those of `cmath`, and a part known to be zero counts as `+0.0`.** There is no $-0$. When the enclosures reach the cut and no precision tells the side, the part raises `PrecisionLimitError`, as the sign of a real that may be 0 does.
6. **A real closer to 0 than $10^{-n}$ has the truncated digits `0.00…0`, even when its sign is not known.** Until now `digits` raised `PrecisionLimitError` in its default mode for a real that is 0 and not known to be; `"nearest"` already gave those digits, and `"floor"` and `"ceil"` have a boundary at 0. Among complex numbers that is the usual case: the imaginary part of $e^{i\pi}$ is $\sin \pi$.
7. **The functions keep their names.** `exp`, `ln`, `log`, `sqrt`, `sin`, `cos`, `tan` and `atan` of `ceexp.compute` take both kinds of numbers, and the operators mix them with `int`, `Fraction`, decimal `str` and `GaussianRational`.
8. **`GaussianRational` is exact arithmetic in $\mathbb{Q}(i)$.** It is the type of a complex number whose parts are known rationals, and the oracle of the tests.

## Consequences

- **No digit, term or interval of a real changes.** Decision 6 turns an exception into an answer; nothing else of `NLPReal` does.
- **Speed.** Microseconds to build a number, apply the function and give both parts as decimal text, with `ceexp-core` and then with MPC 1.4.1 through `gmpy2`, whose last digits are not certified, on an i5-10300H. In the last three rows each part of `z` and `w` is the square root of a rational, except in the power:

  | Digits of each part | 20 | 100 | 1,000 | 10,000 |
  | :--- | ---: | ---: | ---: | ---: |
  | `exp` | 19.1 / 6.0 | 28 / 14.8 | 150 / 440 | 7,470 / 20,530 |
  | `ln` | 25 / 7.4 | 34 / 25 | 153 / 252 | 5,931 / 10,207 |
  | `sqrt` | 14.2 / 2.2 | 21 / 3.6 | 61 / 24 | 1,097 / 667 |
  | `sin` | 31 / 5.8 | 42 / 11.7 | 172 / 203 | 7,739 / 12,026 |
  | `cos` | 33 / 5.7 | 44 / 11.8 | 175 / 203 | 7,730 / 12,066 |
  | `tan` | 42 / 15.4 | 54 / 14.9 | 151 / 228 | 5,432 / 12,690 |
  | `atan` | 54 / 19.9 | 66 / 46 | 219 / 474 | 6,585 / 20,048 |
  | `z * w` | 30 / 4.2 | 40 / 5.9 | 106 / 41 | 1,292 / 799 |
  | `z / w` | 40 / 5.4 | 53 / 7.8 | 129 / 49 | 1,625 / 1,265 |
  | `z ** w` | 67 / 14.2 | 86 / 41 | 324 / 695 | 13,226 / 30,428 |

  Up to some hundreds of digits the time goes to building the expression in Python, and MPC is from 1.3 to 8 times as fast. From about 1,000 digits on, every function but the square root is ahead of MPC, by up to three times. The square root is behind, and so are the products and the quotients of the table, whose operands are square roots.
- **Both parts are evaluated one after the other.** What they share is computed twice in a native call below 1,024 bits, where the evaluator keeps nothing between calls. V43-3.3 gives both from one call.
- **A part next to 0 costs what a real next to 0 costs,** because the digits asked are decimals after the point, as for the reals.
- **No conversion to `complex`** for `NLPComplex`, as there is none to `float` for `NLPReal`: it would lose the certificate in silence. An exact `GaussianRational` has one, rounded to the nearest.
- **No order and no hash,** as the first would have no meaning, and equality may need more bits than any limit.
- **When to revisit.** If the measures of V43-3.3 show that the formulas on real parts cost much more than a complex operation made for them, the evaluator can treat a pair as one value. The public types would not change.

## Alternatives Considered

- **A native type `ComplexBall`,** a midpoint and one radius for both parts. The small part of $1 + 10^{-40} i$ would be lost in the radius of the other one. With a radius for each part it is a pair of balls, which is what the evaluator holds now.
- **Polar coordinates.** Products and powers are simple, but every sum would go through both functions, and the argument of a number next to 0 is not defined.
- **The sign of each part decided when the number is built.** Comparing two lazy reals evaluates them, and raises when they are equal. It would move that cost and those errors from the digits to the construction.
- **The signed zeros of `cmath`.** A real has one zero, and the sign of a part that rounds to 0 says nothing certified about the side of the cut.
- **`numbers.Complex`.** The abstract class asks for a conversion to `complex` and for a hash.
