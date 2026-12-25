#!/usr/bin/env python3
"""Deterministic pure-Python generator for Table `tab:antirandom` (`paper14_antirandom_table.csv`).

Uses 100% Python standard library only (zero numpy/scipy/mpmath dependencies).
Computes Kolmogorov--Smirnov p-values (Stephens 1970), disk volume V_disk/pi,
mean vertical arc variation ArcTV, Model A carry lag-1 autocorrelation rho_1(c),
3D 32^3 torus DFT/FFT peak-to-mean power ratio, and order-3 Bandt--Pompe
normalized permutation entropy H_perm across 12 documented sequences.
"""

from __future__ import annotations

import cmath
import csv
import hashlib
import math
from dataclasses import dataclass
from decimal import Decimal, localcontext
from io import StringIO
from pathlib import Path

if not __debug__:
    raise SystemExit("Verification requires assertions. Run Python without -O or -OO.")

_KS_SMALL_Z = 0.05
_FIRST_ODD_PRIME = 3


@dataclass(frozen=True)
class AntirandomRow:
    """One row of the anti-randomness diagnostic battery."""

    sequence: str
    sample_size: int
    parameters: str
    p_ks: float
    v_disk_over_pi: float
    arc_tv: float
    rho1_c: float
    fft3d_peak_to_mean: float
    h_perm: float
    verdict: str


class PurePCG64:
    """Standard 128-bit state, 64-bit output PCG-XSL-RR PRNG in pure Python."""

    _MASK64 = (1 << 64) - 1
    _MASK128 = (1 << 128) - 1
    _MULT = 0x2360ED051FC65DA44385DF649FCCF645

    def __init__(self, seed: int = 20261207, seq: int = 1442695040888963407) -> None:
        self.inc = ((seq << 1) | 1) & self._MASK128
        self.state = 0
        self.next_u64()
        self.state = (self.state + seed) & self._MASK128
        self.next_u64()

    def next_u64(self) -> int:
        old = self.state
        self.state = (old * self._MULT + self.inc) & self._MASK128
        x = ((old >> 64) ^ old) & self._MASK64
        rot = old >> 122
        return ((x >> rot) | (x << ((-rot) & 63))) & self._MASK64

    def random(self) -> float:
        return (self.next_u64() >> 11) * (1.0 / (1 << 53))


def sieve_primes(limit: int) -> list[int]:
    """Return all primes <= limit."""
    is_p = bytearray(b"\x01") * (limit + 1)
    is_p[0] = is_p[1] = 0
    for i in range(2, math.isqrt(limit) + 1):
        if is_p[i]:
            is_p[i * i : limit + 1 : i] = b"\x00" * (((limit - i * i) // i) + 1)
    return [i for i, v in enumerate(is_p) if v]


def pi_digit_blocks(n_blocks: int = 2000, width: int = 4) -> list[float]:
    """Generate consecutive `width`-digit decimal blocks of pi - 3 via integer Machin formula."""
    base = 10**width
    guard_blocks = 3
    scale = base ** (n_blocks + guard_blocks)

    def atan_inv_int(m: int) -> int:
        m2 = m * m
        power = scale // m
        tot = power
        k = 1
        while power != 0:
            power = -power // m2
            term = power // (2 * k + 1)
            if term == 0:
                break
            tot += term
            k += 1
        return tot

    pi_int = 4 * (4 * atan_inv_int(5) - atan_inv_int(239))
    rem = pi_int - 3 * scale
    raw: list[int] = []
    for _ in range(n_blocks + guard_blocks):
        rem, blk = divmod(rem, base)
        raw.append(blk)
    return [b / float(base) for b in reversed(raw[guard_blocks:])]


def decimal_weyl(n: int, kind: str, quadratic: bool = False) -> list[float]:
    """Compute {k * alpha} or {k^2 * alpha} in 60-digit Decimal without float drift."""
    with localcontext() as ctx:
        ctx.prec = 60
        if kind == "phi":
            alpha = (Decimal(1) + Decimal(5).sqrt()) / Decimal(2)
        elif kind == "sqrt2":
            alpha = Decimal(2).sqrt()
        else:
            raise ValueError(f"Unknown Weyl constant kind: {kind!r}")
        out: list[float] = []
        for k in range(1, n + 1):
            idx = Decimal(k * k if quadratic else k)
            frac = (idx * alpha) % Decimal(1)
            out.append(float(frac))
        return out


def logistic_r4_exact_cdf(n: int = 2000, u0: str = "0.123456789") -> list[float]:
    """Iterate u_{k+1} = 4 u_k (1 - u_k) in 1500-digit Decimal and apply arcsine CDF."""
    with localcontext() as ctx:
        ctx.prec = 1500
        u = Decimal(u0)
        one = Decimal(1)
        four = Decimal(4)
        out: list[float] = []
        for _ in range(n):
            u = four * u * (one - u)
            out.append((2.0 / math.pi) * math.asin(math.sqrt(float(u))))
        return out


def collatz_rank_uniformized(n: int = 2000, start: int = 2) -> list[float]:
    """Compute total Collatz stopping times for m in [start, start + n) and rank-uniformize."""

    def stopping_time(m: int) -> int:
        steps = 0
        while m != 1:
            m = (m >> 1) if (m & 1) == 0 else (3 * m + 1)
            steps += 1
        return steps

    keys = [(stopping_time(start + i), i) for i in range(n)]
    order = sorted(range(n), key=lambda i: keys[i])
    out = [0.0] * n
    for rank, idx in enumerate(order):
        out[idx] = (rank + 0.5) / float(n)
    return out


def van_der_corput_binary(n: int = 2000) -> list[float]:
    """Binary Van der Corput sequence for k = 1, ..., n."""
    out: list[float] = []
    for k in range(1, n + 1):
        val = 0.0
        f = 0.5
        m = k
        while m > 0:
            if m & 1:
                val += f
            m >>= 1
            f *= 0.5
        out.append(val)
    return out


def _fft_1d_radix2(x: list[complex]) -> list[complex]:
    n = len(x)
    if n == 1:
        return x
    even = _fft_1d_radix2(x[0::2])
    odd = _fft_1d_radix2(x[1::2])
    w_step = cmath.exp(-2j * math.pi / n)
    w = 1.0 + 0.0j
    out = [0.0j] * n
    half = n // 2
    for k in range(half):
        t = w * odd[k]
        out[k] = even[k] + t
        out[k + half] = even[k] - t
        w *= w_step
    return out


def fft3d_peak_to_mean(xs: list[float], grid: int = 32) -> float:
    """Compute peak-to-mean non-DC power of 3D delay triples on a `grid^3` torus grid."""
    n = len(xs)
    g2 = grid * grid
    buf = [0.0j] * (grid * g2)
    for i in range(n - 2):
        ix = min(grid - 1, max(0, int(xs[i] * grid)))
        iy = min(grid - 1, max(0, int(xs[i + 1] * grid)))
        iz = min(grid - 1, max(0, int(xs[i + 2] * grid)))
        buf[ix * g2 + iy * grid + iz] += 1.0

    for ix in range(grid):
        base = ix * g2
        for iy in range(grid):
            row = base + iy * grid
            buf[row : row + grid] = _fft_1d_radix2(buf[row : row + grid])

    for ix in range(grid):
        base = ix * g2
        for iz in range(grid):
            col_f = _fft_1d_radix2([buf[base + iy * grid + iz] for iy in range(grid)])
            for iy in range(grid):
                buf[base + iy * grid + iz] = col_f[iy]

    for iy in range(grid):
        for iz in range(grid):
            col_f = _fft_1d_radix2(
                [buf[ix * g2 + iy * grid + iz] for ix in range(grid)]
            )
            for ix in range(grid):
                buf[ix * g2 + iy * grid + iz] = col_f[ix]

    powers = [v.real * v.real + v.imag * v.imag for v in buf[1:]]
    return max(powers) / (sum(powers) / len(powers))


def compute_diagnostics(
    xs: list[float],
) -> tuple[float, float, float, float, float, float]:
    """Compute (p_KS, V_disk/pi, ArcTV, rho1(c), 3D FFT peak-to-mean, H_perm)."""
    n = len(xs)
    sxs = sorted(xs)
    d_plus = max((i + 1) / n - x for i, x in enumerate(sxs))
    d_minus = max(x - i / n for i, x in enumerate(sxs))
    d_ks = max(d_plus, d_minus)
    z = (math.sqrt(n) + 0.12 + 0.11 / math.sqrt(n)) * d_ks
    if z < _KS_SMALL_Z:
        p_ks = 1.0
    else:
        p_ks = 2.0 * sum(
            ((-1) ** (k - 1)) * math.exp(-2.0 * k * k * z * z) for k in range(1, 50)
        )
        p_ks = max(0.0, min(1.0, p_ks))

    v_disk = sum(
        (xs[i] * xs[i] + xs[i] * xs[i + 1] + xs[i + 1] * xs[i + 1]) / 3.0
        for i in range(n - 1)
    ) / (n - 1)
    arc_tv = sum(abs(xs[i + 1] - xs[i]) for i in range(n - 1)) / (n - 1)

    r = 0.0
    cs: list[int] = []
    for x in xs:
        s = r + x
        c = 1 if s >= 1.0 else 0
        r = s - c
        cs.append(c)
    mc = sum(cs) / n
    vc = sum((c - mc) * (c - mc) for c in cs) / n
    rho1_c = (sum((cs[i] - mc) * (cs[i + 1] - mc) for i in range(n - 1)) / (n - 1)) / vc

    fft_ratio = fft3d_peak_to_mean(xs, grid=32)

    counts: dict[tuple[int, int, int], int] = {}
    for i in range(n - 2):
        pat = tuple(sorted(range(3), key=lambda j: (xs[i + j], j)))
        counts[pat] = counts.get(pat, 0) + 1
    tot = n - 2
    h_perm = -sum(
        (cnt / tot) * math.log(cnt / tot) for cnt in counts.values()
    ) / math.log(6.0)
    return p_ks, v_disk, arc_tv, rho1_c, fft_ratio, h_perm


def build_antirandom_rows() -> list[AntirandomRow]:
    """Generate all 12 rows of the anti-randomness diagnostic battery."""
    primes = sieve_primes(20000)
    odd_p = [p for p in primes if p >= _FIRST_ODD_PRIME]

    pcg = PurePCG64(seed=20261207)
    randu_vals: list[float] = []
    xr = 1
    for _ in range(2000):
        xr = (65539 * xr) & 0x7FFFFFFF
        randu_vals.append(xr / float(1 << 31))

    specs: list[tuple[str, int, str, list[float], str]] = [
        (
            "PCG64 control",
            2000,
            "Pure-Python PCG64-XSL-RR seed=20261207",
            [pcg.random() for _ in range(2000)],
            "Pseudo-i.i.d. OK",
        ),
        (
            "pi (4-digit blocks)",
            2000,
            "Consecutive 4-digit fractional blocks of pi starting at digit 1",
            pi_digit_blocks(2000, 4),
            "Pseudo-i.i.d. OK",
        ),
        (
            "N_2(p^2)",
            1200,
            "First 1200 odd primes p>=3; (2^(p^2) mod p^2)/p^2",
            [pow(2, p * p, p * p) / float(p * p) for p in odd_p[:1200]],
            "Pseudo-i.i.d. OK",
        ),
        (
            "N_2^(1/2)(p^3)",
            1000,
            "First 1000 odd primes p>=3; (2^((p^3-1)/2) mod p^3)/p^3",
            [pow(2, (p**3 - 1) // 2, p**3) / float(p**3) for p in odd_p[:1000]],
            "Pseudo-i.i.d. OK",
        ),
        (
            "RANDU LCG (1968)",
            2000,
            "x_0=1, x_{k+1}=65539*x_k mod 2^31",
            randu_vals,
            "Stealth order",
        ),
        (
            "Quadratic Weyl {k^2 phi}",
            2000,
            "k=1..2000, 60-digit Decimal",
            decimal_weyl(2000, "phi", quadratic=True),
            "Stealth order",
        ),
        (
            "Logistic r=4 (exact CDF)",
            2000,
            "u_0=0.2718281828459045 in 1500-digit Decimal, (2/pi)arcsin(sqrt(u_k))",
            logistic_r4_exact_cdf(2000, "0.2718281828459045"),
            "Stealth order",
        ),
        (
            "Weyl rotation {k phi}",
            2000,
            "k=1..2000, 60-digit Decimal",
            decimal_weyl(2000, "phi", quadratic=False),
            "Stealth order",
        ),
        (
            "Weyl rotation {k sqrt(2)}",
            2000,
            "k=1..2000, 60-digit Decimal",
            decimal_weyl(2000, "sqrt2", quadratic=False),
            "Stealth order",
        ),
        (
            "{sqrt(p_k)}",
            2000,
            "First 2000 primes p>=2",
            [math.sqrt(p) - math.isqrt(p) for p in primes[:2000]],
            "Stealth order",
        ),
        (
            "Collatz steps (rank-unif.)",
            2000,
            "Total stopping times n=2..2001, stable mid-rank (r+0.5)/N",
            collatz_rank_uniformized(2000, start=2),
            "Stealth order",
        ),
        (
            "Van der Corput binary",
            2000,
            "Binary Van der Corput k=1..2000",
            van_der_corput_binary(2000),
            "Stealth order",
        ),
    ]

    rows: list[AntirandomRow] = []
    for name, n_val, params, xs, verdict in specs:
        assert len(xs) == n_val
        p_ks, v_disk, arc_tv, rho1_c, fft_ratio, h_perm = compute_diagnostics(xs)
        rows.append(
            AntirandomRow(
                sequence=name,
                sample_size=n_val,
                parameters=params,
                p_ks=p_ks,
                v_disk_over_pi=v_disk,
                arc_tv=arc_tv,
                rho1_c=rho1_c,
                fft3d_peak_to_mean=fft_ratio,
                h_perm=h_perm,
                verdict=verdict,
            )
        )
    return rows


def render_csv(rows: list[AntirandomRow]) -> str:
    """Serialize rows deterministically with LF line endings."""
    header = [
        "sequence",
        "N",
        "parameters",
        "p_KS",
        "V_disk_over_pi",
        "ArcTV",
        "rho1_c",
        "FFT3D_peak_to_mean",
        "H_perm",
        "verdict",
    ]
    buf = StringIO()
    writer = csv.writer(buf, lineterminator="\n")
    writer.writerow(header)
    for r in rows:
        writer.writerow(
            [
                r.sequence,
                r.sample_size,
                r.parameters,
                f"{r.p_ks:.4f}",
                f"{r.v_disk_over_pi:.4f}",
                f"{r.arc_tv:.4f}",
                f"{r.rho1_c:.3f}",
                f"{r.fft3d_peak_to_mean:.1f}",
                f"{r.h_perm:.4f}",
                r.verdict,
            ]
        )
    return buf.getvalue()


def lcg_power_curve(
    sample_sizes: tuple[int, ...] = (500, 1000, 2000, 5000, 10000),
) -> dict[str, list[tuple[int, float, float]]]:
    """Compute (N, p_KS, FFT3D_peak_to_mean) power curves for RANDU and a small-modulus LCG."""

    def gen_randu(n: int) -> list[float]:
        x = 1
        out: list[float] = []
        for _ in range(n):
            x = (65539 * x) & 0x7FFFFFFF
            out.append(x / float(1 << 31))
        return out

    def gen_small_lcg(n: int) -> list[float]:
        x = 1
        out: list[float] = []
        for _ in range(n):
            x = (5 * x) % 128
            out.append(x / 128.0)
        return out

    curves: dict[str, list[tuple[int, float, float]]] = {}
    for label, gen in (
        ("RANDU (mod 2^31)", gen_randu),
        ("Small LCG (5*x mod 128)", gen_small_lcg),
    ):
        pts: list[tuple[int, float, float]] = []
        for n in sample_sizes:
            p_ks, _vd, _atv, _rho1, fft3, _hp = compute_diagnostics(gen(n))
            pts.append((n, p_ks, fft3))
        curves[label] = pts
    return curves


def main() -> int:
    rows = build_antirandom_rows()
    csv_text = render_csv(rows)
    out_path = Path(__file__).resolve().parent / "paper14_antirandom_table.csv"
    out_path.write_text(csv_text, encoding="utf-8", newline="\n")
    digest = hashlib.sha256(csv_text.encode("utf-8")).hexdigest()
    print(f"Wrote {out_path} ({len(rows)} rows), sha256={digest}")
    for r in rows:
        print(
            f"  {r.sequence:26s} | N={r.sample_size:4d} | p_KS={r.p_ks:.4f} | "
            f"V_disk={r.v_disk_over_pi:.4f} | ArcTV={r.arc_tv:.4f} | "
            f"rho1={r.rho1_c:+.3f} | FFT={r.fft3d_peak_to_mean:6.1f}x | H_perm={r.h_perm:.4f}"
        )
    print("LCG power curve (p_KS and 3D FFT peak-to-mean vs N):")
    for label, pts in lcg_power_curve().items():
        summary = ", ".join(f"N={n}: p={p:.4f}/FFT={f:.1f}x" for n, p, f in pts)
        print(f"  {label}: {summary}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
