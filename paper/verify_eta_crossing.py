"""Signo de (ln b)(eta_3 - (b-1)/5) - 6/25, con intervalos enteros."""

from functools import cache

if not __debug__:
    raise SystemExit("Verification requires assertions. Run Python without -O or -OO.")

S = 1 << 136
TOP = 1 << 90


def ceildiv(n, d):
    return -(-n // d)


def log_unit(num, den):
    # Para 1 <= num/den <= 2 se tiene 0 <= z <= 1/3.
    zl = S * (num - den) // (num + den)
    zu = ceildiv(S * (num - den), num + den)
    lo = hi = 0
    pl, pu = zl, zu
    for j in range(48):
        lo += 2 * pl // (2 * j + 1)
        hi += ceildiv(2 * pu, 2 * j + 1)
        pl = pl * zl * zl // (S * S)
        pu = ceildiv(pu * zu * zu, S * S)
    return lo, hi + ceildiv(9 * S, 4 * 3**97)


LOG2 = log_unit(2, 1)


@cache
def log_int(n):
    k = n.bit_length() - 1
    a = n * TOP // (1 << k)
    b = ceildiv(n * TOP, 1 << k)
    return k * LOG2[0] + log_unit(a, TOP)[0], k * LOG2[1] + log_unit(b, TOP)[1]


def sign(b):
    q = b * (b - 2) ** 2 * (b - 1) ** 2
    a = b ** (b - 3) * (b + 1) ** 2 // ((b - 2) ** 2 * (b**3 + 2))
    bl, bu = log_int(b)
    ql, qu = log_int(q)
    pl, pu = log_int(a * q)
    lo = 5 * pl - (b - 1) * qu
    hi = 5 * pu - (b - 1) * ql
    assert lo > 0
    low = 5 * bl * lo - 6 * S * qu
    high = 5 * bu * hi - 6 * S * ql
    assert low > 0 or high < 0
    return low > 0


if __name__ == "__main__":
    for base in range(8, 2001):
        assert sign(base) == (base < 1280), base
    assert 11**15 < 2000**2 * 4**15
    print("Exact signs confirmed in bases 8 through 2000. Crossing at 1280.")
