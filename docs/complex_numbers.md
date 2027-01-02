# Complex numbers: rectangles, parts and branches

`ceexp.compute.complex_ops` encloses a complex number in a rectangle with dyadic sides (sections 1 to 6). `NLPComplex` is a complex number whose parts are lazy reals, with certified digits in each one (sections 7 to 10, [ADR-0018](adrs/0018-complejos-como-parejas-de-reales-perezosos.md)). Everything is an integer: no step uses a floating-point number.

## 1. What an operation returns

A `ComplexInterval(re, im)` holds the numbers $x + iy$ with $x$ in `re` and $y$ in `im`, two intervals of the same scale $p$: multiples of $2^{-p}$. For an operation $f$ and rectangles $X$, $Y$, the **least rectangle** at scale $p$ has the sides

$$\bigl[\lfloor 2^p \min \operatorname{Re} f \rfloor,\ \lceil 2^p \max \operatorname{Re} f \rceil\bigr]\cdot 2^{-p},\qquad \bigl[\lfloor 2^p \min \operatorname{Im} f \rfloor,\ \lceil 2^p \max \operatorname{Im} f \rceil\bigr]\cdot 2^{-p},$$

where the extremes run over all the points of $X$ and $Y$. It depends on $f$, $X$, $Y$ and $p$ alone. Every function of the module returns it but `civ_pow_int` (section 6).

`GaussianRational` is an exact number $a + bi$ with rational $a$ and $b$. The tests compare the rectangles with such numbers.

**Roundings.** The sections below give each extreme as an exact expression with at most two square roots and one division. For integers $j$ and $m \ge 1$ and a real $x$,

$$\Bigl\lceil \frac{j + x}m \Bigr\rceil = \Bigl\lceil \frac{j + \lceil x \rceil}m \Bigr\rceil \qquad\text{and}\qquad \lceil \sqrt x\, \rceil = \lceil \sqrt{\lceil x \rceil}\, \rceil \quad (x \ge 0),$$

and the same with floors: an integer $N$ is at least $(j+x)/m$ when $x \le Nm - j$, which is an integer, and at least $\sqrt x$ when $x \le N^2$. So rounding each step to an integer, all in the same direction, gives the rounding of the exact value.

## 2. Sums, products and squares

- **Sum and difference.** The parts are independent, and so are the two terms of each one: the range of a sum is the sum of the ranges.
- **Product.** $(a + ib)(c + id) = (ac - bd) + i(ad + bc)$. In each part, no number appears in both products, so the range of the part is the sum or the difference of the ranges of the products.
- **Square.** $z^2 = (a^2 - b^2) + 2abi$. The real part grows with $|a|$ and falls with $|b|$. `civ_mul(z, z)` takes its two arguments for different numbers and may be wider.
- **Norm and modulus.** $|z|^2 = |a|^2 + |b|^2$ grows with both, and the square root grows too.

## 3. Quotients: where the extremes are

Let $z = a + ib$ and $w = c + id$, with 0 outside the rectangle of $w$. `civ_div` raises `ZeroDivisionError` otherwise.

Since $\operatorname{Im} u = \operatorname{Re}(-iu)$ and $\min f = -\max(-f)$, the four ends of the quotient are four maxima of

$$\operatorname{Re}\frac zw = \frac{ac + bd}{c^2 + d^2}.$$

**Four quarters.** This function does not change when $(a, c)$ or $(b, d)$ changes both its signs. The axes cut the rectangle of $w$ in at most four parts, and each one can be taken to $c, d \ge 0$. There the function grows with $a$ and with $b$, so they are at their greatest values $p$ and $q$, and only $w$ is left:

$$f(c, d) = \frac{pc + qd}{c^2 + d^2} = \operatorname{Re} \frac{p + iq}w .$$

**On the border.** $f$ is the real part of an analytic function away from 0, so its maximum is on the border of the rectangle.

**On one side.** Take the side $c = \kappa > 0$, with $d = v$. The derivative of $f$ there has the sign of

$$N(v) = q(\kappa^2 - v^2) - 2p\kappa v .$$

For $q \ne 0$ the product of the roots of $N$ is $-\kappa^2$, so at most one of them has $v > 0$; for $q = 0$ none has. So $f$ has a maximum inside $(v_0, v_1)$, with $v_0 \ge 0$, exactly when $N(v_0) > 0 > N(v_1)$. At a root, $f = q/2v$, and the maximum of $f$ on the whole line is

$$\frac{p + |p + iq|}{2\kappa} \ge 0 .$$

On the side $\kappa = 0$, $f = q/v$ is monotone. The sides $d = \kappa$ are alike, with $p$ and $q$ exchanged.

**The two sides nearest to 0 are enough.** Suppose that the maximum of $f$ on the rectangle is inside a side and at no corner. It is positive: it is at least 0 by the formula above, and were it 0, then $q = 0$ and $p \le 0$, where $f$ has no maximum inside a side unless it is 0 everywhere. Now $f(\lambda w) = f(w)/\lambda$ for $\lambda > 0$, so $f$ grows on the way to 0. From the inside of one of the two far sides, a short step that way stays in the rectangle: the maximum is not there.

So the maximum is the greatest of at most four corners and two values of the formula for each quarter (`_max_re`).

## 4. Quotients: the usual case

With $s = z\bar w^2$, the derivatives of the quotient are

| | $\partial a$ | $\partial b$ | $\partial c$ | $\partial d$ |
| --- | --- | --- | --- | --- |
| $\operatorname{Re}(z/w)$ | $c/\lvert w\rvert^2$ | $d/\lvert w\rvert^2$ | $-\operatorname{Re} s/\lvert w\rvert^4$ | $\operatorname{Im} s/\lvert w\rvert^4$ |
| $\operatorname{Im}(z/w)$ | $-d/\lvert w\rvert^2$ | $c/\lvert w\rvert^2$ | $-\operatorname{Im} s/\lvert w\rvert^4$ | $-\operatorname{Re} s/\lvert w\rvert^4$ |

because $\partial(z/w)/\partial c = -z/w^2$ and $\partial(z/w)/\partial d = -iz/w^2$. If $c$, $d$, $\operatorname{Re} s$ and $\operatorname{Im} s$ keep their signs on the rectangles, each part of the quotient is monotone in each of the four numbers: its maximum and its minimum are at two opposite corners, and one division gives each end. `_slopes` bounds $s$ from the first 64 bits of each number, rounded outwards. Where it cannot tell a sign, section 3 answers. Both ways give the same rectangle.

## 5. Square roots

For $z = x + iy$, the principal root is $u + iv$ with

$$u = \sqrt{\frac{|z| + x}2},\qquad |v| = \sqrt{\frac{|z| - x}2},$$

and $v$ has the sign of $y$. As $|\partial |z| / \partial x| \le 1$, $u$ grows with $x$ and $|v|$ falls. Both grow with $|y|$. So each end is at a corner of the rectangle of $(x, |y|)$, two nested square roots.

**The cut.** The root jumps across the negative real axis, from $i\sqrt{|x|}$ above to $-i\sqrt{|x|}$ below. On the axis it takes the value from above, as `cmath.sqrt` does for the imaginary part `+0.0`. A rectangle with points on both sides has no small enclosure, and `civ_sqrt` raises `ValueError`.

## 6. Powers

`civ_pow_int` squares and multiplies, with a scale for each power. Let $|z| \le 2^\sigma$, and let $r_k$ be the longest side of the rectangle of $z^k$ over $2^{k\sigma}$.

- A square makes $r$ at most $2\sqrt2\,(1 + \sqrt2 r)$ times as large: each part has a width of at most $2(A + B)$ times that of the sides, where $(A, B)$ is the farthest corner.
- One more product by a point $z$, $\sqrt 2$ times.
- Each of the two roundings adds at most $2 \cdot 2^{-e}$, if $z^k$ has the scale $e - k\sigma$.

With $L = \lfloor \log_2 n \rfloor$ steps, the function takes

$$e = M + 2(L + 1) + 4,\qquad M = \max(0,\ p + n\sigma).$$

For a point, a step takes $r$ to less than $4r(1 + \sqrt2 r) + 4.9 \cdot 2^{-e}$, so $r$ ends below $1.8 \cdot 4^L \cdot 2^{-e} < 2^{-5-M}$. When $p + n\sigma \ge 0$, the sides are then shorter than $1/32$ of a unit of the result, and the final rounding leaves two units at most. When $p + n\sigma < 0$ the power itself is below a unit, and the rectangle is at most $[-1, 1] \times [-1, 1]$.

For $n < 0$ the powers are those of $1/z$, rounded at the scale $e - \sigma$. It adds at most $2 \cdot 2^{-e}$ to $r$ at first and $2.9 \cdot 2^{-e}$ with each product, and the sides end below $1/12$ of a unit.

## 7. Numbers with lazy parts

`NLPComplex(re, im)` is a pair of `NLPReal`. An operation does not round: it builds the expressions of its two parts from those of its operands, and each part then gives its digits like any other real number. What sections 1 to 6 do for one operation at one scale, the evaluator of `NLPReal` does here for a whole expression: each part is enclosed with more and more bits until the digits asked are decided.

**Zeros that are known.** A part is *known to be zero* when it is an exact rational 0, and not when it only evaluates next to 0. The operations keep those zeros: the product of two real numbers has the imaginary part 0, and not a sum of products that would have to be evaluated. The branches of section 9 depend on them.

**Quotient and square.**

$$\frac{a + ib}{c + id} = \frac{(ac + bd) + i(bc - ad)}{c^2 + d^2},\qquad (a + ib)^2 = (a - b)(a + b) + 2abi .$$

A real or an imaginary divisor needs no sum. An integer power squares and multiplies; that of a `GaussianRational` is exact.

## 8. The functions

With $z = a + ib$ and the sine, the cosine and the hyperbolic functions of real numbers:

| Function | Real part | Imaginary part |
| --- | --- | --- |
| `exp` | $e^a \cos b$ | $e^a \sin b$ |
| `ln` | $\frac12 \ln(a^2 + b^2)$ | $\operatorname{atan2}(b, a)$ |
| `sqrt` | $\sqrt{(\lvert z\rvert + a)/2}$ | $\pm\sqrt{(\lvert z\rvert - a)/2}$, with the sign of $b$ |
| `sin` | $\sin a \cosh b$ | $\cos a \sinh b$ |
| `cos` | $\cos a \cosh b$ | $-\sin a \sinh b$ |
| `tan` | $\dfrac{\sin 2a}{\cos 2a + \cosh 2b}$ | $\dfrac{\sinh 2b}{\cos 2a + \cosh 2b}$ |
| `atan` | $\frac12\operatorname{atan2}(2a,\ 1 - a^2 - b^2)$ | $\frac14 \ln\dfrac{a^2 + (b+1)^2}{a^2 + (b-1)^2}$ |
| `z**w` | $z^w = e^{w \ln z}$, and products for an integer $w$ | |

- **Tangent.** $\tan z = \dfrac{\sin 2a + i \sinh 2b}{\cos 2a + \cosh 2b}$. For $b \ne 0$ the denominator is positive, because $\cosh 2b > 1$: a complex number that is not real has no pole. A real one takes the tangent of `NLPReal`.
- **Arctangent.** $\arctan z = \frac1{2i} \ln \frac{1 + iz}{1 - iz}$. The product $(1 + iz)\,\overline{(1 - iz)}$ is $(1 - a^2 - b^2) + 2ai$, so the real part is half its angle. The moduli of the two factors give the imaginary part.
- **Powers.** $0^w$ is 0 for a real $w > 0$, and 1 for $w = 0$. It raises `ZeroDivisionError` for the others.

**The square root on balls and intervals.** Subtracting $|a|$ from $|z|$ would lose twice as many bits as $b$ is smaller than $a$. So the part without cancellation goes first, $r = \sqrt{(|z| + |a|)/2}$, and the other one is $|b|/2r$. Both parts come out of one evaluation: an expression that asks for the two takes the time of one. In intervals, `civ_sqrt` (section 5) gives the least rectangle.

**Roots that are exact.** If $a$, $b$ and $|z|$ are rational, both parts are roots of rationals, and the function returns them as such: $\sqrt{3 + 4i}$ is $2 + i$, a number that compares equal to it.

## 9. Branches

`ln`, `sqrt`, `atan`, `arg` and the powers with an exponent that is not an integer jump across a cut. The library follows `cmath`, with a known zero as its `+0.0`:

| Function | Cut | On the cut |
| --- | --- | --- |
| `arg`, `ln`, `sqrt`, `z**w` | $(-\infty, 0]$ | the value from above: $\arg(-1) = \pi$, $\sqrt{-1} = i$ |
| `atan` | $\pm i\,[1, \infty)$ | the value from the right: $\operatorname{Re} \arctan(\pm 2i) = \frac\pi2$ |

- A number on the cut is recognized when the part that puts it there is *known* to be zero.
- When the enclosure of a number touches the cut and its parts do not tell on which side it lies, no precision will: the parts of the result raise `PrecisionLimitError` once the limit of digits is reached. `NLPReal` does the same for the sign of a number that may be 0. For example, $x = \sqrt2\sqrt2 - 2$ is 0, but as an expression it is only next to 0, so `ln(NLPComplex(-1, x)).im` raises: it would be $\pi$ or $-\pi$ according to the sign of $x$.
- At a known 0, `ln` raises `ValueError`, and `sqrt` and `arg` give 0. For a number that is 0 and is not known to be, `sqrt` still answers, because the root is continuous there, and `arg` raises `PrecisionLimitError`.

## 10. How it is checked

- `tests/test_complex_ops.py` compares every rectangle with exact numbers of $\mathbb{Q}(i)$: it holds the results at the corners of its operands, on their sides and inside, and some of them come nearer than a unit to each of its own sides. For a quotient, the points where the derivative along a side changes its sign are found from its polynomial of degree two.
- `tests/test_complex.py` compares the angle of random boxes with the oracle of the elementary functions (`tests/elementary_oracle.py`), and random expressions with exact `GaussianRational` arithmetic. The branches are those of `cmath` on a grid of 10,000 points that holds the axes and the cuts. $e^{i\pi} + 1$ encloses 0, and $\ln(e^z) = z$ and $(\sqrt z)^2 = z$ agree to 1,000 digits.
- The native kernels: `rust/ceexp_core/src/elementary.rs` turns each point back by its angle and looks at the side on which it falls, with the sine and the cosine of `series_oracle.rs`; the balls of the angle and of the root are compared with the optimal enclosure and with exact squares (`ball.rs`), and random programs with their twins on intervals (`tests/properties.rs`).
