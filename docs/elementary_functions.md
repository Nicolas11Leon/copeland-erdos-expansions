# The elementary functions: algorithms and error bounds

`exp`, `ln`, `sin`, `cos`, `tan`, `atan` and `x**y` of an interval, as `ceexp.compute._elementary` computes them ([ADR-0017](adrs/0017-recintos-optimos-de-las-funciones-elementales.md)). Everything is an integer: no step uses a floating-point number, not even a first guess.

## 1. What they return

A `BinInterval(lo, hi, p)` is the interval $[lo, hi]\cdot 2^{-p}$. For a function $f$ and an interval $[a, b]$ with dyadic ends, the **optimal enclosure** at scale $p$ is

$$\bigl[\lfloor 2^p \min_{[a,b]} f \rfloor,\ \lceil 2^p \max_{[a,b]} f \rceil\bigr]\cdot 2^{-p}.$$

It is the narrowest interval of that scale that holds $f([a, b])$. It depends on $f$, $a$, $b$ and $p$ alone, so:

- every backend returns the same bits, whatever its algorithm;
- a faster algorithm changes no result;
- the enclosure at scale $p$ is the one at scale $p + k$ rounded outward, and a narrower argument never gives a wider enclosure.

**Large ends.** `exp(10**6)` has 1,442,696 bits before the point. An end of absolute value $2^{128}$ or more is rounded outward to $p + 128$ significant bits, not to a multiple of $2^{-p}$. The rule applies to every function; only `exp`, `x**y` and `tan` next to a pole reach it.

**Where the extremes are.** `exp`, `ln` and `atan` increase, so the ends of $f([a,b])$ are $f(a)$ and $f(b)$. `sin` and `cos` take $\pm 1$ at multiples of $\pi/2$: the ends are those of $f(a)$ and $f(b)$, and $\pm 1$ where such a multiple lies inside. `tan` raises `ZeroDivisionError` when an odd multiple of $\pi/2$ lies inside, and increases otherwise. Since $y \ln x$ is monotone in $x$ and in $y$, the extremes of $x^y$ on a box are at two of its corners, or at the better of two when $y$ changes sign and $x$ crosses 1.

## 2. How an end is decided

A kernel returns integers $v$, $u$, $w$ with

$$|2^w f - v| < u .$$

If $\lfloor (v-u)/2^{w-p} \rfloor = \lfloor (v+u)/2^{w-p} \rfloor$, that integer is $\lfloor 2^p f \rfloor$, and $\lceil 2^p f \rceil$ is one more, because $2^p f$ is not an integer. If they differ, the kernel runs again with more bits: 16 beyond $p$ at first, then 64, 256, and so on.

**It ends.** $2^p f$ is an integer at a dyadic point only if $f$ is rational there. By the theorem of Lindemann and Weierstrass, $e^x$, $\sin x$, $\cos x$ and $\tan x$ are transcendental at every algebraic $x \ne 0$; so are $\ln x$ for $x \ne 1$ and $\arctan x$ for $x \ne 0$. The remaining points give 1 or 0 and are answered without a kernel. A power $x^y$ with dyadic $x$ and $y$ is algebraic, and may be dyadic: section 6.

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

## 3. The second end of a narrow interval

The argument is often the result of another operation, a few units wide. Then $f(b)$ needs no evaluation of its own. Let $y = b - a > 0$:

- $e^{a+y} - e^a$ lies between $y e^a$ and $(y + y^2) e^a$ for $y \le 1$;
- $\ln(a+y) - \ln a$ lies between $t - t^2$ and $t$ with $t = y/a$, for $t \ge -1/2$;
- $\arctan(a+y) - \arctan a$ differs from $y/(1+a^2)$ by at most $y^2/2$, since $|f''| \le 0.65$;
- $\sin(a+y) - \sin a$ and $\cos(a+y) - \cos a$ differ from $y\cos a$ and $-y \sin a$ by at most $y^2/2$;
- the tangent takes the quotient of the last two again;
- $x^y$ takes the step of $y \ln x$ to the exponential.

The bounds of the error enter $u$, so a wrong guess of how narrow is narrow costs a second evaluation and never a wrong end. With an argument 32 bits finer than the result, an interval costs between 1 % and a third more than a point from 16 bits on.

## 4. Series and reductions

All in fixed point: an integer $a$ stands for $a/2^w$, and an error of 1 is a unit of $2^{-w}$. A value is "short by less than $c$" when the true one minus it lies in $[0, c)$, and "off by less than $c$" when the distance is below $c$. $\lfloor\lfloor a/m \rfloor/n\rfloor = \lfloor a/(mn) \rfloor$, so a shift followed by a division loses less than 1, not 2.

### 4.1 Exponential

`_exp(t, w, s)`: $0 \le t \le 0.7 \cdot 2^w$ and $s \ge 1$. Let $x = \lfloor t/2^s \rfloor$ and $\xi = x/2^w \le 0.35$.

1. The terms $a_i$ of $\cosh\xi = \sum \xi^{2i}/(2i)!$ satisfy $a_{i+1} = \lfloor a_i u / (2^w j(j-1)) \rfloor$ with $u = \lfloor x^2/2^w \rfloor$ and $j = 2(i+1)$. If $a_i$ is short by $E_i$, then $E_{i+1} < (\xi^2 E_i + 1)/(j(j-1)) + 1$, since $u$ is short by less than 1 and $a_i \le 2^w$. With $E_0 = 0$: $E_1 < 1.5$ and $E_i < 1.1$ from then on.
2. $\sinh(\xi)/\xi$ adds $\lfloor a_i/(j+1) \rfloor$, short by less than 1.5 for the first and 1.22 for the others. The loop ends when $a_i = 0$; the terms after that one add less than 0.03.
3. After $N = j/2$ rounds, $\cosh\xi$ is short by less than $1.1N + 0.5$ and $\sinh(\xi)/\xi$ by less than $1.22N + 0.3$, so $v = \cosh\xi + \xi\,(\sinh(\xi)/\xi)$ is short by less than $1.53N + 1.7$, with the unit of its own shift. The bits that $\lfloor t/2^s \rfloor$ drops add less than $e^{0.351} < 1.43$. Together, $E < 1.6N + 3.2$.
4. If $v$ is short by $E$, $\lfloor v^2/2^w \rfloor$ is short by less than $2E\,V/2^w + 1$, where $V$ is the true value. The factors $2V/2^w$ of the $s$ squarings multiply to $2^s e^{\tau(1 - 2^{-s})} < 2.02 \cdot 2^s$ with $\tau = t/2^w$, and the units added on the way count less than $2.02 \cdot 2^s$ in all.

So the result is short by less than $2.02 \cdot 2^s (1.6N + 4.2) < 2^s(3.3N + 8.5)$, and hence than $2^s (4N + 8)$, as $N \ge 1$. The function returns $m = 4N + 8 = 2j + 8$.

### 4.2 Cosine and sine

`_versin(t, w, s)`: $1 - \cos$ for $t \le 2^{w+1}$ and $t \le 2^{w+s}$. With $y = \lfloor t^2/2^{w+2s} \rfloor$, the terms $\xi^2/2, \xi^4/24, \dots$ of $1 - \cos\xi$, $\xi \le 1$, are each short by less than 1.2, by the argument of 4.1. Their signs alternate, so after $L$ rounds of two terms the sum is off by less than $1.2(L+1)$, and by less than 0.1 more for the terms left out.

Doubling: $1 - \cos 2\xi = 4c - 2c^2$ with $c = 1 - \cos\xi$. The derivative is $4\cos\xi$, so an error $E$ becomes at most $4E + 2E^2/2^w + 1$. After $s$ doublings it is below $4^s \left(E + \frac13 + \frac{4^s E^2}{6 \cdot 2^w}\right)$. The callers keep $4^s E^2$ below $2^w$, so the error is below $4^s(1.2L + 1.9)$. The function returns $m = 2L + 5$.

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

## 5. The kernels at a point

- **`exp`**: $x = k\ln 2 + r$ with $k = \lfloor x/\ln 2 \rfloor$. With `kb` bits such that $|k| \le 2^{kb}$, both numbers are taken with $kb + 1$ bits more, so $r$ is off by less than 2 at scale $q$, which adds less than $2 \cdot 2.02$ to the result. The $g$ guard bits hold $2^s m$: the bound after them is $(m+4)2^{s-g} + 2$.
- **`ln`**: $x = 2^k y$ with $1 \le y < 2$. The truncation of $y$ adds 1 and $k\ln 2$ less than 2.
- **`atan`**: the vector $(1, x)$ scaled so that the larger coordinate is below $2^w$. Both truncations move the angle by less than 3. An argument of size $2^{-c}$ takes $c$ bits more.
- **`sin`, `cos`**: $x = q\,\pi/2 + r$. With $x < 2^c$, $q < 2^c$, and $c + 2$ bits more leave $r$ off by less than $5/4$. When $r$ is within $2^{c}$ units of either end of its range, these bits do not decide the quarter turn, and the kernel says so. Below $1/2$ there is no reduction, and the scale grows with the size of the argument, because the sine is that small.
- **`tan`**: $\sin/\cos$. With errors $a$ and $b$, the quotient is off by less than $(a + b|\tan|)/(|\cos| - b)$. A cosine of size $2^{-c}$ costs $2c$ bits, which the kernel asks for once it knows $c$.
- **`x**y`**: `exp` of the product $y \ln x$, which is off by $|y|$ times the error of the logarithm. For an exponent off by $\delta \le 1/2$ the result is off by less than $2\delta$ of its value.

## 6. Powers that are exact

Write $x = n 2^k$ with $n$ odd, and $y = m/2^f$ with $m$ odd, or $f = 0$. If $x^y$ is rational, then $x^m = r^{2^f}$ for a rational $r$, so $2^f$ divides $m v_p(x)$ for every prime $p$, hence $v_p(x)$: $2^f$ divides $k$, and $n$ is a perfect power of exponent $2^f$. Successive integer square roots decide it. The value is then $(n^{1/2^f})^m\, 2^{(k/2^f) m}$: dyadic if $m \ge 0$ or $n = 1$, and computed exactly while it has at most $p + 128$ bits; a longer one is not a multiple of the unit of a large end. In every other case $2^p x^y$ is not an integer, and more bits decide it.

When $|y \ln x| < 2^{-p-1}$ the sign of $y(x - 1)$ gives the ends around 1.

## 7. Constants and sizes

`ln 2`, $\pi$ and the entries of the tables stay between calls, with a quarter more bits than the finest request so far. All of them are the floor of the exact number, so no result depends on earlier calls. `ln 2` and $\pi$ are kept up to $2^{22}$ bits each, half a megabyte; the 128 entries, never past 864 bits, take less than 50 kB.

The number of halvings before the series of `exp`, `sin` and `cos` grows as $\sqrt{w}/2$, which balances them with the terms of the series: $O(\sqrt{w})$ products in all. Two crossovers are measured, with `PYTHONPATH=src python benchmarks/bench_elementary.py --crossovers`:

- `DIRECT`, from which `ln` and `atan` correct a guess instead of using the table. On an i5-10300H the table wins up to 1,000 bits, but an entry costs more to fill in than it saves in ten calls: 0.17 ms at 640 bits, 0.4 at 900;
- `MPZ_BITS`, from which the kernels work with `mpz` numbers where gmpy2 is in use.

## 8. How it is checked

`tests/test_elementary.py` checks every bound of sections 4 and 5 at 8 to 60 bits, where the roundings are large beside the values, against an oracle that shares no reduction with this code (`tests/elementary_oracle.py`). It also requires that the largest error seen be at least a twenty-fifth of its bound. The enclosures are compared with the oracle's, and with each other across scales, methods and number types.
