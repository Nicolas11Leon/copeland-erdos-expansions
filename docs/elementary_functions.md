# The elementary functions: algorithms and error bounds

`exp`, `ln`, `sin`, `cos`, `tan`, `atan` and `x**y` of an interval, and the angle `atan2(y, x)` of a box, as `ceexp.compute._elementary` computes them in Python (sections 4, 5 and 7) and `ceexp-core` in Rust (section 8) ([ADR-0017](adrs/0017-recintos-optimos-de-las-funciones-elementales.md)). Sections 1 to 3, 4.7 and 6 are common to both. Everything is an integer: no step uses a floating-point number, not even a first guess.

## 1. What they return

A `BinInterval(lo, hi, p)` is the interval $[lo, hi]\cdot 2^{-p}$. For a function $f$ and an interval $[a, b]$ with dyadic ends, the **optimal enclosure** at scale $p$ is

$$\bigl[\lfloor 2^p \min_{[a,b]} f \rfloor,\ \lceil 2^p \max_{[a,b]} f \rceil\bigr]\cdot 2^{-p}.$$

It is the narrowest interval of that scale that holds $f([a, b])$. It depends on $f$, $a$, $b$ and $p$ alone, so:

- every backend returns the same bits, whatever its algorithm;
- a faster algorithm changes no result;
- the enclosure at scale $p$ is the one at scale $p + k$ rounded outward, and a narrower argument never gives a wider enclosure.

**Large ends.** `exp(10**6)` has 1,442,696 bits before the point. An end of absolute value $2^{128}$ or more is rounded outward to $p + 128$ significant bits, not to a multiple of $2^{-p}$. The rule applies to every function; only `exp`, `x**y` and `tan` next to a pole reach it.

**Where the extremes are.** `exp`, `ln` and `atan` increase, so the ends of $f([a,b])$ are $f(a)$ and $f(b)$. `sin` and `cos` take $\pm 1$ at multiples of $\pi/2$: the ends are those of $f(a)$ and $f(b)$, and $\pm 1$ where such a multiple lies inside. `tan` raises `ZeroDivisionError` when an odd multiple of $\pi/2$ lies inside, and increases otherwise. Since $y \ln x$ is monotone in $x$ and in $y$, the extremes of $x^y$ on a box are at two of its corners, or at the better of two when $y$ changes sign and $x$ crosses 1.

**The angle of a box.** `atan2(y, x)` is the angle in $(-\pi, \pi]$ of the points $(x, y)$ of a box. Above the real axis it falls with $x$, and it grows with $y$ where $x > 0$ and falls where $x < 0$; $\operatorname{atan2}(-y, x) = -\operatorname{atan2}(y, x)$ gives the other side. So the extremes are at two corners. On the negative real axis the angle is $\pi$, and just below it, next to $-\pi$: a box with points on both sides has no small enclosure, and the function raises `ValueError`, as it does for a box that holds 0. The sides may come at two scales, since only the ratios count.

## 2. How an end is decided

A kernel returns integers $v$, $u$, $w$ with

$$|2^w f - v| < u .$$

If $\lfloor (v-u)/2^{w-p} \rfloor = \lfloor (v+u)/2^{w-p} \rfloor$, that integer is $\lfloor 2^p f \rfloor$, and $\lceil 2^p f \rceil$ is one more, because $2^p f$ is not an integer. If they differ, the kernel runs again with more bits: 16 beyond $p$ at first, then 64, 256, and so on.

**It ends.** $2^p f$ is an integer at a dyadic point only if $f$ is rational there. By the theorem of Lindemann and Weierstrass, $e^x$, $\sin x$, $\cos x$ and $\tan x$ are transcendental at every algebraic $x \ne 0$; so are $\ln x$ for $x \ne 1$ and $\arctan x$ for $x \ne 0$, and the angle of a dyadic point off the positive real axis, whose tangent is rational or infinite. The remaining points give 1 or 0 and are answered without a kernel. A power $x^y$ with dyadic $x$ and $y$ is algebraic, and may be dyadic: section 6.

**Next to those points.** Near $x = 0$ the function follows its first terms so closely that $2^p f$ can lie within any distance of an integer: $\cos 2^{-1000}$ differs from 1 by $2^{-2001}$. No fixed number of extra bits decides it, but a comparison does. For $0 < |x| < 1/4$:

| $f$ | Polynomial | $f$ minus the polynomial |
| --- | --- | --- |
| $e^x$ | $1 + x + x^2/2$ | between $x^3/8$ and $x^3/4$ |
| $\ln(1+x)$ | $x - x^2/2$ | between $x^3/4$ and $x^3/2$ |
| $\sin x$ | $x$ | between $-x^3/4$ and $-x^3/8$ |
| $\tan x$ | $x$ | between $x^3/4$ and $x^3/2$ |
| $\arctan x$ | $x$ | between $-x^3/2$ and $-x^3/4$ |
| $\cos x$ | $1 - x^2/2$ | between $x^4/32$ and $x^4/16$ |

The leading coefficients of the differences are $1/6$, $1/3$, $-1/6$, $1/3$, $-1/3$ and $1/24$. The next terms change them by a factor between $1 - \frac34|x|$ and $1 + \frac{15}{16}|x|$, the extremes being those of $\ln(1+x)$ at $|x| = 1/4$, where the ratios are 0.2812 and 0.4117. The polynomial and both bounds are dyadic, so the integers around $2^p f$ come from exact arithmetic. The rule is used for $|x|^3 \le 2^{-p}$ (and $x^4 \le 2^{-p}$ for the cosine); farther from 0 the kernels need few more bits than usual.

**Next to a multiple of $\pi/2$.** There one of the sine and the cosine is small, and the other so near 1 or $-1$ that, again, no fixed number of extra bits tells it from them. The small one, $o$, decides: if $|o| < 2^{-t}$ with $2t \ge \max(p, 2)$, the size of the other one is $\sqrt{1 - o^2} > 1 - o^2 > 1 - 2^{-2t}$, and less than 1, because $o \ne 0$ at a dyadic $x \ne 0$. So its ends are $2^p - 1$ and $2^p$, or their opposites. Its size is above $3/4$, so the value that the kernel gives has its sign. The small one decides only once its own ends are known: then 0 is not within its error, and $|o|$ is below twice the value that the kernel gives.

**Short numbers at a huge scale.** An argument $n\,2^{-e}$ may have few bits and an $e$ of any size. The time follows the length of $n$ and of the answer, not $e$: nothing as long as $2^e$ is built, since an argument is compared with 1, and an interval with a turn or with the distance between two poles, by their lengths. Where $|x| < 2^{-p}$, which decides the first terms alone, no kernel runs first.

## 3. The second end of a narrow interval

The argument is often the result of another operation, a few units wide. Then $f(b)$ needs no evaluation of its own. Let $y = b - a > 0$:

- $e^{a+y} - e^a$ lies between $y e^a$ and $(y + y^2) e^a$ for $y \le 1$;
- $\ln(a+y) - \ln a$ lies between $t - t^2$ and $t$ with $t = y/a$, for $t \ge -1/2$;
- $\arctan(a+y) - \arctan a$ differs from $y/(1+a^2)$ by at most $y^2/2$, since $|f''| \le 0.65$;
- the angle of $z + d$ differs from that of $z = (x, y)$ by $\dfrac{x\,d_y - y\,d_x}{|z|^2}$, to within $|d|^2/|z|^2$ for $|d| \le |z|/2$, since it is the imaginary part of $\ln(1 + d/z)$;
- $\sin(a+y) - \sin a$ and $\cos(a+y) - \cos a$ differ from $y\cos a$ and $-y \sin a$ by at most $y^2/2$;
- the tangent takes the quotient of the last two again;
- $x^y$ takes the step of $y \ln x$ to the exponential.

The bounds of the error enter $u$, so a wrong guess of how narrow is narrow costs a second evaluation and never a wrong end. With an argument 32 bits finer than the result, an interval costs between 1 % and a third more than a point from 16 bits on.

## 4. Series and reductions in Python

All in fixed point: an integer $a$ stands for $a/2^w$, and an error of 1 is a unit of $2^{-w}$. A value is "short by less than $c$" when the true one minus it lies in $[0, c)$, and "off by less than $c$" when the distance is below $c$. $\lfloor\lfloor a/m \rfloor/n\rfloor = \lfloor a/(mn) \rfloor$, so a shift followed by a division loses less than 1, not 2.

### 4.1 Exponential

`_exp(t, w, s)`: $0 \le t \le 0.7 \cdot 2^w$ and $s \ge 1$. Let $x = \lfloor t/2^s \rfloor$ and $\xi = x/2^w \le 0.35$.

1. The terms $a_i$ of $\cosh\xi = \sum \xi^{2i}/(2i)!$ satisfy $a_{i+1} = \lfloor a_i u / (2^w j(j-1)) \rfloor$ with $u = \lfloor x^2/2^w \rfloor$ and $j = 2(i+1)$. If $a_i$ is short by $E_i$, then $E_{i+1} < (\xi^2 E_i + 1)/(j(j-1)) + 1$, since $u$ is short by less than 1 and $a_i \le 2^w$. With $E_0 = 0$: $E_1 < 1.5$ and $E_i < 1.1$ from then on.
2. $\sinh(\xi)/\xi$ adds $\lfloor a_i/(j+1) \rfloor$, short by less than 1.5 for the first and 1.22 for the others. The loop ends when $a_i = 0$; the terms after that one add less than 0.03.
3. After $N = j/2$ rounds, $\cosh\xi$ is short by less than $1.1N + 0.5$ and $\sinh(\xi)/\xi$ by less than $1.22N + 0.3$, so $v = \cosh\xi + \xi\,(\sinh(\xi)/\xi)$ is short by less than $1.53N + 1.7$, with the unit of its own shift. The bits that $\lfloor t/2^s \rfloor$ drops add less than $e^{0.351} < 1.43$. Together, $E < 1.6N + 3.2$. With the first bits taken apart (4.7), $x < 2^{w-12}$, and the product with their value adds less than 1.02: $E < 1.6N + 4.2$ in both cases.
4. If $v$ is short by $E$, $\lfloor v^2/2^w \rfloor$ is short by less than $2E\,V/2^w + 1$, where $V$ is the true value. The factors $2V/2^w$ of the $s$ squarings multiply to $2^s e^{\tau(1 - 2^{-s})} < 2.02 \cdot 2^s$ with $\tau = t/2^w$, and the units added on the way count less than $2.02 \cdot 2^s$ in all.

So the result is short by less than $2.02 \cdot 2^s (1.6N + 5.2) < 2^s(3.3N + 10.6)$, and hence than $2^s (4N + 10)$, as $N \ge 1$. The function returns $m = 4N + 10 = 2j + 10$.

### 4.2 Cosine and sine

`_versin(t, w, s)`: $1 - \cos$ for $t \le 2^{w+1}$ and $t \le 2^{w+s}$. With $y = \lfloor t^2/2^{w+2s} \rfloor$, the terms $\xi^2/2, \xi^4/24, \dots$ of $1 - \cos\xi$, $\xi \le 1$, are each short by less than 1.2, by the argument of 4.1. Their signs alternate, so after $L$ rounds of two terms the sum is off by less than $1.2(L+1)$, and by less than 0.1 more for the terms left out.

Doubling: $1 - \cos 2\xi = 4c - 2c^2$ with $c = 1 - \cos\xi$. The derivative is $4\cos\xi$, so an error $E$ becomes at most $4E + 2E^2/2^w + 1$. After $s$ doublings it is below $4^s \left(E + \frac13 + \frac{4^s E^2}{6 \cdot 2^w}\right)$. The callers keep $4^s E^2$ below $2^w$, so the error is below $4^s(1.2L + 1.9)$. The function returns $m = 2L + 5$, hence `(j >> 1) + 4`.

With the first bits taken apart (4.7), `_cos_sin` gives the cosine and the sine of the rest, $x < 2^{w-12}$. The bounds of 4.1 hold for both series: after $N = j/2$ rounds the cosine is off by less than $1.1N + 0.5$, and the sine, which takes its error times $2^{-12}$, by less than $0.001N + 1.1$. The product with the value of the first bits takes them times 1.0003 and $2^{-11.9}$ and adds less than 1.02, and the bits that the halvings drop move the cosine by less than 0.001. So $1 - \cos$ is off by less than $1.1N + 1.6$ before the doublings and $4^s(1.1N + 2)$ after them. The function returns $m = 2N + 2 = j + 2$.

`_sine(u, w, err)`: $2^w\sin = \sqrt{2U 2^w - U^2}$ with $U$ within `err` of $u$. If $S$ and $g$ are the roots at $U$ and $u$, then $|S^2 - g^2| = |U-u|\,|2^{w+1} - U - u| \le 2^{w+1}\,err$, so $|S - g| \le 2^{w+1}\,err/g$, and the integer root is short by less than 1. When that root is 0, $S^2 < 2^{w+1}\,err + 1$.

### 4.3 The two odd series

`_odd_series(z, w, sign)`: $\operatorname{atanh}$ or $\arctan$ of $\zeta = z/2^w$, $|\zeta| \le 5/12$. The powers $a_{i+1} = \lfloor \pm a_i y/2^w \rfloor$ with $y = \lfloor z^2/2^w \rfloor$ are off by $E_{i+1} < \zeta^2 E_i + |\zeta| + 1$, so $E_i < 1.72$, and each quotient by $j \ge 3$ is off by less than 1.58. The loop ends at a power of 0, and the terms after it add less than 0.1. After $N$ terms $j = 2N + 1$, and the error is below $1.58N + 0.1$. The function returns $m = j + 3 = 2N + 4$, which leaves more than 3 units for the argument that its callers round.

### 4.4 The tables

$\ln(1 + i/64)$ and $\arctan(i/64)$ for $1 \le i \le 64$, each one computed the first time it is needed, with a quarter more bits than asked, and kept. The series of 4.3 gives them, at $\operatorname{atanh}\frac{i}{128 + i}$, at $\arctan\frac{i}{64}$ up to $5/12$, and past it at $\frac{\pi}4 - \arctan\frac{64 - i}{64 + i}$: no argument is above $5/12$. A few more bits decide the floor of each entry, so every entry is short by less than 1.

### 4.5 Logarithm

`_ln(y, w)`, $1 \le Y = y/2^w < 2$. Up to `DIRECT` bits, let $i$ be the integer next to $64(Y - 1)$, so that $|64(Y-1) - i| \le 1/2$:

$$\ln Y = \ln\Bigl(1 + \frac i{64}\Bigr) + 2 \operatorname{atanh}\frac{64 Y - (64 + i)}{64 Y + (64 + i)}.$$

The quotient is exact but for its last division, and at most $1/256$: every term of the series adds 16 bits. Its error is twice that of the series and of the division, and 1 from the table: less than $2m + 4$.

Past `DIRECT` bits, take $t \approx \ln Y$ from the function itself at $h = w/4 + 16$ bits, and one exponential:

$$\ln Y = t + 2\operatorname{atanh}\frac{Y - e^t}{Y + e^t}.$$

The identity holds for any $t$, so the error of the guess only decides how many terms the series takes: two or three. The errors are $2^s m + 1$ from `_exp`, as $e^t \ge 1$; twice that of the series; and 2.1 from the quotient.

### 4.6 Angle

`_angle(n, d, w)`: the angle of the vector $(d, n)$ in the first quadrant. Up to `DIRECT` bits, let $a \le b$ be the two coordinates and $i$ the integer next to $64a/b$. Turning $(b, a)$ back by $\arctan(i/64)$ is exact in integers:

$$\arctan\frac ab = \arctan\frac i{64} + \arctan\frac{64a - ib}{64b + ia}.$$

The last tangent is at most $1/128$: every term adds 14 bits. The series and its division take less than $m$, and the table and $\pi/2 - \arctan(a/b)$, when the coordinates were swapped, 2 more: less than $m + 5$.

Past `DIRECT` bits, take an approximate angle $t$ at $w/4 + 16$ bits, its sine and cosine, and turn the vector back:

$$\theta = t + \arctan\frac{n\cos t - d \sin t}{d\cos t + n \sin t}.$$

Let $R = |(d, n)|$ and $E$ the sum of the errors of the sine and the cosine. Both combinations are off by at most $RE$, and the lower one is $R\,2^w$ to within a part in $2^{h-3}$, so the quotient moves by less than $2E$.

### 4.7 Long sums

A sum of rational terms is the one of its two halves over a common denominator (binary splitting). Two numbers of the same length meet at every level, so with a fast product a level takes about as long as one product of full length, and a series in fixed point needs one of those for every few terms. `_splitting.py` and `splitting.rs` take the first bits of a long argument that way, in blocks (R. P. Brent, [Fast multiple-precision evaluation of elementary functions](https://doi.org/10.1145/321941.321944), 1976), and the constants (section 7).

**The blocks.** At most 12 halvings bring the argument below $2^{-12}$. Its bits are then cut into numbers $y_i = m_i 2^{-h_i} < 2^{-\ell_i}$: $\ell_i$ counts the zeros before the block, and $h_i = 4\ell_i$, or all the bits. So $\ell_1 \ge 12$ and $\ell_{i+1} \ge 4\ell_i$: the first numerators are short, and the other blocks have fewer terms. Only the blocks that start before a place `end` go this way. The rest is below $2^{-\text{end}}$ and takes the series in fixed point, which is faster for the last terms. The value is the product of the $e^{y_i}$, or of the $e^{i y_i}$, and that of the rest.

**One block.** With $y < 2^{-\ell}$, `_block` gives $S = \sum_{k=1}^n T_k$ with an error below $0.8 \cdot 2^{-K}$, where $K$ is its `keep` and

$$T_k = \frac{y^k}{D_k},\quad D_k = k!,\quad S \approx e^y - 1, \qquad\text{or}\qquad T_k = \frac{(-y^2)^k}{D_k},\quad D_k = (2k+1)!,\quad S \approx \frac{\sin y}y - 1,$$

the second with $m^2$, $2h$ and $2\ell$ in place of $m$, $h$ and $\ell$.

- *Number of terms.* $n$ is the least one with $(n+1)\ell + \lambda(n+1) \ge K + 2$, where $\lambda(k) \le \log_2 D_k$ comes from $n! \ge (n/e)^n$. The first term left out is at most $2^{-K-2}$, and each of the next ones at most a sixth of the one before: less than $0.3 \cdot 2^{-K}$ together.
- *Nodes.* The node $(a, b]$ holds $\sum_{k=a+1}^{b} T_k/T_a = t/(q\,2^c)$, where $q = D_b/D_a$. With $c = h(b - a)$ it is exact. Since $|T_a| \le 2^{-a\ell}/D_a$, a unit of $t$ weighs at most $2^{-a\ell-c}/D_b$ in $S$. So a smaller $c$ is enough, $K' - a\ell - \lambda(b)$, or 0 if that is negative: a unit then weighs at most $2^{-K'}$.
- *Losses.* A leaf loses less than one unit in its shift, and the join of two halves less than three: one in the shift of each, and one in the bits that it leaves out of the power of $m$, which would not reach a unit. With $d$ levels there are at most $2^d$ leaves and $2^d - 1$ joins, so less than $2^{d+2}$ units are lost. $K' = K + d + 3$ makes them less than $0.5 \cdot 2^{-K}$.

The parts of a level have one of two consecutive numbers of terms, so each level needs two powers of $m$, and `levels` computes each one from those of the level below.

**The product.** `wave` works with $K = w + 16$ bits. The value of a block is $1 + S$ for the exponential; for the other two, $\sin y = y(1 + S)$ and $\cos y = \sqrt{1 - \sin^2 y}$. The numerators and the denominator have at least $K$ bits, and their roundings and the error of $S$ move the value by less than $5 \cdot 2^{-K}$ of its size. After a product, cutting its numerators to $K$ bits adds less than $2.9 \cdot 2^{-K}$, and in Rust the denominator less than $2 \cdot 2^{-K}$. In Python the denominator is exact, and shorter than that up to $2^{25}$ bits. There are at most 21 blocks below $2^{45}$ bits, so the whole value is off by less than $210 \cdot 2^{-K}$, which is 0.0033 units of $2^{-w}$.

The real part is then lowered by $2^8$ of its own units, worth between 0.0039 and 0.0079 units of $2^{-w}$. So it is never above its value, and short by less than 0.012. That side matters: next to $\ln 2$, an exponential above its value could reach 2, which the fractions of section 8 do not hold. The product with the value of the rest is rounded down once, which takes less than one unit more.

**Two sums for the constants.** `e` adds $1/k!$: a part $(a, b]$ of the sum is $t/q$ over its term $a$, with whole numbers $q = b!/a!$ and $t$. The first term left out is below $2^{-(w+2)}$ and each of the next ones is at most a third of the one before, so together they are less than $3/8$ of a unit. Nothing is rounded before the last division: `e` is short by less than 1.38, and never above. `atanh_inverse` adds $1/((2k+1)q^{2k+1})$ over $n$ terms with $q^{2n} > 2^w$. Nothing is rounded before its last division either, and the terms left out add less than 0.3: it is short by less than 1.3. Up to `DIVIDE_E` and `DIVIDE_ATANH` bits, Python takes one short division for each term instead, with 16 bits more: fewer than 3,000 terms lose less than $2^{-16}$ units each, so both are short by less than 1.1.

## 5. The Python kernels at a point

- **`exp`**: $x = k\ln 2 + r$ with $k = \lfloor x/\ln 2 \rfloor$. With `kb` bits such that $|k| \le 2^{kb}$, both numbers are taken with $kb + 1$ bits more, so $r$ is off by less than 2 at scale $q$, which adds less than $2 \cdot 2.02$ to the result. The $g$ guard bits hold $2^s m$: the bound after them is $(m+4)2^{s-g} + 2$.
- **`ln`**: $x = 2^k y$ with $1 \le y < 2$. The truncation of $y$ adds 1 and $k\ln 2$ less than 2.
- **`atan`**: the vector $(1, x)$ scaled so that the larger coordinate is below $2^w$. Both truncations move the angle by less than 3. An argument of size $2^{-c}$ takes $c$ bits more.
- **`atan2`**: the vector $(|x|, y)$ scaled in the same way, and $\pi$ minus its angle on the left, which adds 1. The ends of $\pi/2$ and $\pi$, for a point on an axis, come from $\pi$ itself. Next to the positive real axis the angle lies between $t - t^3/2$ and $t - t^3/4$ for $t = y/x < 1/4$ (section 2), which exact integers compare with a multiple of the unit. For a second point, the step is off by less than 8 more units and the square of its size.
- **`sin`, `cos`**: $x = q\,\pi/2 + r$. With $x < 2^c$, $q < 2^c$, and $c + 2$ bits more leave $r$ off by less than $5/4$. When $r$ is within $2^{c}$ units of either end of its range, these bits do not decide the quarter turn, and the kernel says so. Below $1/2$ there is no reduction, and the scale grows with the size of the argument, because the sine is that small.
  Where the distance $z$ to a multiple of $\pi/2$, 0 included, is below $2^{2w/3}$ units, no series is needed: $\sin z = z$ and $\cos z = 1 - z^2/2$ are off by less than $z^3/6$ and $z^4/24$, which is $1/6$ of a unit at most. The integer $z$ is off by less than $3/2$, which the cosine takes times $z$, and the rounding of $z^2/2$ adds less than 1. The bound is 3 for both.
- **`tan`**: $\sin/\cos$. With errors $a$ and $b$, the quotient is off by less than $(a + b|\tan|)/(|\cos| - b)$. A cosine of size $2^{-c}$ costs $2c$ bits, which the kernel asks for once it knows $c$.
- **`x**y`**: `exp` of the product $y \ln x$, which is off by $|y|$ times the error of the logarithm. For an exponent off by $\delta \le 1/2$ the result is off by less than $2\delta$ of its value.

## 6. Powers that are exact

Write $x = n 2^k$ with $n$ odd, and $y = m/2^f$ with $m$ odd, or $f = 0$. If $x^y$ is rational, then $x^m = r^{2^f}$ for a rational $r$, so $2^f$ divides $m v_p(x)$ for every prime $p$, hence $v_p(x)$: $2^f$ divides $k$, and $n$ is a perfect power of exponent $2^f$. Successive integer square roots decide it. The value is then $(n^{1/2^f})^m\, 2^{(k/2^f) m}$: dyadic if $m \ge 0$ or $n = 1$, and computed exactly while it has at most $p + 128$ bits; a longer one is not a multiple of the unit of a large end. In every other case $2^p x^y$ is not an integer, and more bits decide it.

When $|y \ln x| < 2^{-p-1}$ the sign of $y(x - 1)$ gives the ends around 1. The test takes $|\ln x| \le 2|x - 1|$ for $x$ in $[1/2, 2)$. For any other $x = n\,2^{-e}$, with $n$ of $b$ bits, it takes $|\ln x| < |b - e| + 1$, because $2^{b-1} \le n < 2^b$. So an exponent next to 0 asks for no more bits, wherever $x$ is.

## 7. Constants and sizes in Python

`ln 2`, $\pi$ and the entries of the tables stay between calls, with a quarter more bits than the finest request so far. All of them are the floor of the exact number, so no result depends on earlier calls. `ln 2` and $\pi$ are kept up to $2^{22}$ bits each, half a megabyte; the 128 entries, never past 864 bits, take less than 50 kB.

`constants.py` computes them from sums of 4.7 or of the same kind, and decides the floor as in section 2, with 32 bits beyond $p$ at first. So `pi_interval`, `e_interval` and `ln2_interval` return the optimal enclosure too, and Rust sums the same series:

- $\pi = 426880\sqrt{10005}\,Q/T$, where $T/Q$ is the sum of the series of D. and G. Chudnovsky. The $n$-th term is below $(1 + 41n)\,2^{-47.11n}$ of the first one and the signs alternate, so $\lfloor w/47 \rfloor + 2$ terms leave out less than $2^{-w-20}$ of the value. The cut of $Q$ and $T$ to $w + 8$ bits or more and the root change it by less than $1/16$ of a unit.
- $\ln 2 = 18\operatorname{atanh}\frac1{26} - 2\operatorname{atanh}\frac1{4801} + 8\operatorname{atanh}\frac1{8749}$, since $\bigl(\frac{27}{25}\bigr)^9\,\frac{2400}{2401}\,\bigl(\frac{4375}{4374}\bigr)^4 = 2$. Each term is short by less than $3/2$, so the sum is above its value by less than 3 or short by less than 39.

The number of halvings before the series of `exp`, `sin` and `cos` grows as $\sqrt{w}/2$, which balances them with the terms of the series: $O(\sqrt{w})$ products in all. Five crossovers are measured, with `PYTHONPATH=src python benchmarks/bench_elementary.py --crossovers`:

- `DIRECT`, from which `ln` and `atan` correct a guess instead of using the table. On an i5-10300H the table wins up to 1,000 bits, but an entry costs more to fill in than it saves in ten calls: 0.17 ms at 640 bits, 0.4 at 900;
- `MPZ_BITS`, from which the kernels and the constants work with `mpz` numbers where gmpy2 is in use;
- `SPLIT`, from which the first bits of an argument go by binary splitting: one number for `int` and another for `mpz`;
- `DIVIDE_E` and `DIVIDE_ATANH`, from which `e` and `atanh_inverse` do, with a number for each type too.

`SPLIT_REST` is not a crossover: the blocks start before the place $12 + w/32$. Among 8, 16, 32, 64 and 128 in its place, 32 is the fastest or within 4 % of it, from 4,000 to 256,000 bits, for `exp` and the cosine and with both types. With 16 they take 4 to 22 % longer, and with 64 up to 31 %: there is one block more or one less.

## 8. The native kernels

`ceexp-core` returns the same ends since contract version 15. `rust/ceexp_core/src/elementary.rs` follows sections 1 to 3 and 6, with the same guard bits, and `elementary/fixed.rs` evaluates $f$ at a point by the methods of this section. An optimal enclosure does not depend on the algorithm, so each language has its own: most of the time goes to the interpreter in Python, and to the products of limbs in Rust.

A **fraction** of $n$ limbs is the number that they make over $B^n$, with $B = 2^{64}$: a number in $[0, 1)$, whose unit is $B^{-n}$. "Short by" and "off by" count units, as in section 4. A product of two fractions keeps the upper half of the exact one, short by less than 1. The value of a kernel is off by less than $2^{\ell}$ units: the bits from $\ell$ up to the unit of the end decide it unless they are all 0 or all 1.

### 8.1 The series

`taylor` sums $1 + \sum_{k \ge 1} \pm y^k/D_k$, where $D_k = d(1) \cdots d(k)$, for a fraction $z$:

| Sum | $z$ below | $y$ | $d(k)$ | Error in units |
| --- | --- | --- | --- | --- |
| $e^z$ | $1/32$ | $z$ | $k$ | short by less than 3 |
| $\sinh(z)/z$ | $1/8$ | $z^2$ | $2k(2k+1)$ | short by less than 2 |
| $\sin(z)/z$ | $1/8$ | $z^2$, alternating signs | $2k(2k+1)$ | off by less than 2 |
| $\cos z$ | $1/8$ | $z^2$, alternating signs | $2k(2k-1)$ | off by less than 2.5 |

The terms go in blocks of $m$, from the last one to the first, and the powers $y, \dots, y^m$ are computed once (rectangular splitting; F. Johansson, [arXiv:1410.7176](https://arxiv.org/abs/1410.7176)). An accumulator holds $c\,(1 + s)$: $s$ is the sum of the terms already taken, over the power of $y$ that starts their block and over the divisors still to come, and the integer $c$ gathers divisors while their product is below $2^{62}$. A term adds $c$ times a power, one pass over the limbs. Only the first of a block takes a product of two fractions, and only a full $c$ a division, by one limb. The products between blocks leave out the limbs that $y^k$ makes too small to count, half of them on average, so the best $m$ for $N$ terms is near $\sqrt{N/2}$.

*Number of terms.* The sum stops where a bound of the next term reaches half a unit. The bound takes $\log_2 z$ from the 7 leading bits of $z$, rounded up by less than $1/8$, and $\log_2 d(k)$ rounded down, on the line between two powers of 2. The first limb of $z$ may hold fewer than 7 of those bits, and the next one has the others.

*Bound.* What the accumulator loses when the term $k$ enters counts over $D_k$ in the sum.

- The powers are short by less than 1.04: the errors of two factors below $1/32$ add less than 0.04 to the 1 of their product. The limbs left out stand for less than 1 unit of the sum, so a term loses less than $1.04/D_k$.
- At the start of a block, the power and the product lose less than $(1.04\,(1 + s) + 1/c)/D_k < 1.6/D_k$: $s < 0.011$, and $c \ge 2$ but for the first step of all, where the accumulator is exactly 1.
- A division by $c$ loses less than $1/D_k$. None comes before $k = 4$ for $e^z$, 3 for the cosine and 2 for the others, because no factorial lies where an earlier one needs it: at $k = 3$, for instance, $2^{63} \le j! < 6 \cdot 2^{62}$.
- The last division loses less than 1. The first term left out is at most half a unit, and all of them less than 0.51.

The first power of $e^z$ is $z$ itself, so its losses start at $k = 2$. The totals are below $1.6\,(e - 2) + 0.06 + 1.51 < 2.73$, $1.6\,(\sinh 1 - 1) + 0.01 + 1.51 < 1.81$ and $1.6\,(\cosh 1 - 1) + 0.01 + 1.51 < 2.39$.

### 8.2 The reduction

`reduce`: $|x| = q c + r$ for $c = \ln 2$ or $c = \pi/4$, both kept rounded down. For $|x| < 2^{62}$, $x$ and $c$ take one limb more than $r$. The error of $c$ adds $q/B < 0.37$, the bits left out of $x$ take less than 0.01, and the last limb of $r$ less than 1: $r$ is off by less than 1.1, and $c - r$ by less than 1.4. The quotient of the two limbs at the top of $x$ by the first one of $c$, plus 1, is $q$ or at most 2 less, and subtractions correct it. From $2^{62}$ on, both numbers take as many limbs more as $q$ has, and 2, and one division gives $q$ and $r$.

### 8.3 Exponential

$x = k \ln 2 + z$ with $0 \le z < \ln 2$. Let $s$ be the halvings that bring $z$ below $2^{-h}$, with $h = 8 + \lfloor\sqrt n\rfloor$. From 24 limbs on, $S = \sinh(z/2^s)$ takes half the terms of the exponential, and gives it as $e^{z/2^s} - 1 = S + (\sqrt{1 + S^2} - 1)$.

Either way $f = e^{z/2^s} - 1$ is short by less than 4.04: 3 from the series and 1.04 from the bits that the halvings drop, or 3.14 in all through $\sinh$. A squaring, $(1 + f)^2 - 1 = 2f + f^2$, turns $E$ into less than $2gE + 1$, where $g$ is the exact value of $1 + f$. All the $g$ together multiply to less than $e^z < 2$, so the result is short by less than $2^s (2 \cdot 4.04 + 2) < 10.1 \cdot 2^s$. The error of $z$ adds less than 2.75. The kernel returns $2^{\ell} = 16 \cdot 2^h$.

From 320 limbs on, the first bits go by 4.7 after $s \le 12$ halvings, and the blocks end where the rest needs none. The series gives the exponential of the rest short by less than 3; the product with the value of the blocks makes it 4.02, and the bits that the halvings drop 5.03. After the squarings that is less than $2^s(2 \cdot 5.03 + 2) < 12.1 \cdot 2^{12}$, below $10.1 \cdot 2^h$: $h \ge 15$ from 128 limbs on, with the fewest halvings that the build accepts.

### 8.4 Sine and cosine

$x$ lies $z \le \pi/4$ past a multiple of $\pi/2$, or short of one. If $z$ is below 4 units, its errors do not tell on which side, and the kernel says so.

If $z \le 2^{-64n/3}$, then $\sin z = z$ and $\cos z = 1 - z^2/2$ up to $1/6$ of a unit, as in section 5. With the error of $z$, 1.4, and that of rounding $z^2/2$ down, less than 1, both stay below the $2^2$ that the kernel returns.

`rotation` halves $z$ until it is below $2^{-h}$, with $h = 6 + \lfloor\sqrt n\rfloor$, and works with $u = 1 - \cos$, so that no bit is lost to a cancellation. The series gives $u$ off by less than 2.63, with the bits that the halvings drop. A doubling, $1 - \cos 2\xi = 2\,(2u - u^2)$, turns $E$ into at most $4E + 2$, since its derivative is $4 - 4u$ and $u$ is far more than $E$ units: after $s$ of them, less than $4^s (2.63 + \frac23) < 3.3 \cdot 4^s$. The sine is the root of $2u - u^2$, which is exact in $2n$ limbs, so it is off by at most $E/\sin z + 1$. With $\sin z > 0.9\,z$ and $z \ge 2^{s-h-1}$, that is less than $7.34 \cdot 4^h + 1$. The direction of $(\cos z, \sin z)$ obeys the same bound.

With 2 units more for the error of $z$, all of it stays below $8 \cdot 4^h$, half of the $2^{\ell} = 16 \cdot 4^h$ that the kernel returns. A $z$ that needs no halving takes $\sin z = z\,(\sin(z)/z)$ and $\cos z = \sqrt{1 - \sin^2 z}$, both off by less than 1.4.

From 576 limbs on, the first bits go by 4.7 after $s \le 12$ halvings. The sine and the cosine of the rest are off by less than 1.4, and both parts of the product with the value of the blocks by less than 2.42. Without halvings they are the result. With them, $u$ is off by less than $4^s(2.42 + \frac23) < 3.1 \cdot 4^s$, and the sine by less than $3.44 \cdot 2^{2s + c + 1} + 1$ for a $z$ with $c$ zeros before its first bit, where $s + c = 12$: both are below $2^{27}$, and $8 \cdot 4^h \ge 2^{29}$ from 128 limbs on.

### 8.5 Logarithm and arctangent

Both correct a guess $t$, not above the value, with one evaluation of 8.3 or 8.4 at full length:

$$-\ln y = t - \ln(1 - d)\ \text{ with }\ d = 1 - y\,e^t, \qquad \arctan\frac yx = t + \arctan\frac{y\cos t - x\sin t}{x\cos t + y\sin t},$$

for $1/2 \le y < 1$ on the left, and $y \le x$, $1/2 \le x < 1$ on the right. The identities hold for every $t$, so a poor guess only costs more terms of the last series.

- **The guess of a table.** Up to 12 limbs for `ln` and 20 for `atan`, $\ln\frac{128}{64 + i}$ and $\arctan\frac i{64}$ come from two tables of 65 limbs, which the compiler computes, and the rest from their series: seven terms for $\ln(1 + \eta)$ with $\eta < 1/64$, three for the arctangent of a slope below $1/127$. What the series leave out is below $2^{-51}$, and the roundings take a few units of $2^{-64}$. The guess is lowered by $2^{-50}$, and so lies below the value by less than $2^{-49}$.
- **The guess of the function itself,** at $m = \lfloor n/4 \rfloor + 1$ limbs. Leaving the other limbs out moves the logarithm by less than 2 of its units, and the angle by less than 3. The guess is lowered by the bound of its error, $2^{\ell}$ at $m$ limbs.
- **`ln`:** $d$ is above its value by less than $10.1 \cdot 2^h + 1$, and the series of $-\ln(1 - d)$ is off by less than $2n + 4$ more: less than $16 \cdot 2^h - 4$ in all. The bits left out of $y$ and the product $k \ln 2$ take less than 2 each.
- **`atan`:** the vector $(\cos t, \sin t)$ points less than $8 \cdot 4^h$ units away from $t$, and the two combinations are exact. Their quotient is off by less than 2, and the series of the arctangent by less than $2n + 4$: less than $16 \cdot 4^h - 8$ in all. The bits left out of the coordinates take less than 3, and $\pi/2$, for a slope above 1, less than 2.
- **`atan2`:** the same function of $(|x|, y)$, with $\pi/2 - t$, $\pi/2 + t$ or $\pi - t$ according to the half and to the larger coordinate. $\pi$ takes less than 4, so 7 units in all, within the 8 that the bound keeps apart.

`add_powers` adds the terms of both series after the first one, $x v^k/(1 + jk)$ with $x, v < 2^{-48}$ and $j = 1$ or 2. Each power keeps only the limbs that count, short by less than 3.01, and its quotient loses 1 more. There are fewer than $4n/3$, so all of them lose less than $2n + 4$, with the terms left out.

### 8.6 Lengths, thresholds and constants

A call that needs $b$ good bits takes the least $n \ge 2$ with $64n \ge b + \ell$. Eight thresholds are measured on each kind of processor by `benchmarks/calibrate_thresholds.py`: the two numbers of halvings, the length from which the exponential goes through $\sinh$, the two up to which the tables serve, the two from which the first bits go by binary splitting, and how far the blocks reach ([contract](native/contract.md#thresholds-of-the-engine-and-their-calibration-309)). The bounds above hold for every value that the build accepts.

$\ln 2$ and $\pi/4$ stay between calls at $20 \cdot 2^k$ limbs, up to 81,920 (5.2 million bits): at most 1.3 MB each, with every length in use. Longer ones are computed in every call. For a result of $64n$ bits below 65,536, a call takes less memory at its peak than $32 + \sqrt n$ numbers of $n + 4$ limbs; from there on, where the products go by transforms and two threads share them, less than 160, or 80 on one thread.

From 65,536 bits on, the two halves of a long sum, of a product of blocks, and the blocks and the rest of an argument, run on two threads each. The values do not depend on the threads.

The balls of `NLPReal.digits` take these kernels at their midpoints, with 4 bits more than their own, and the bound of the error as their radius.

## 9. How it is checked

`tests/test_elementary.py` checks every bound of sections 4 and 5 at 8 to 60 bits, where the roundings are large beside the values, against an oracle that shares no reduction with this code (`tests/elementary_oracle.py`). It also requires that the largest error seen be at least a twenty-fifth of its bound. The enclosures are compared with the oracle's, and with each other across scales, methods and number types. `tests/test_splitting.py` does the same for 4.7: every block against exact rationals, the value of the blocks against the oracle, with both of its sides seen, and the constants by both methods.

The tests of `rust/ceexp_core/src/elementary/fixed.rs` check every bound of section 8 at 2 to 60 limbs, on both sides of every threshold, against the same step with 256 bits more, whose own error does not count, and with the same requirement on the largest error seen. The bound that gives the number of terms has a test of its own, in exact arithmetic, and so has each step of the long sums (`splitting.rs`). The values and the enclosures are compared with an oracle in Rust that shares no code with the kernels (`series_oracle.rs`), and `tests/elementary_memory.rs` bounds the memory. `tests/test_native_transcendentals.py` compares both languages bit for bit: with `CEEXP_FUZZ_EXAMPLES=8000`, on 1,183,930 random cases of up to 40,000 bits, none of which differs.

MPFR rounds correctly, so it gives the ends at any precision. `tests/test_elementary_mpfr.py` compares both languages with it up to 215,000 bits, where gmpy2 is installed. A longer run of that comparison, up to 1,048,576 bits, took 487,266 random points for the kernels and 496,159 for Python, and found no difference.
