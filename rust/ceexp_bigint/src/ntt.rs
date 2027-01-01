//! Products by number-theoretic transforms, for the integer engine (ADR-0011, #299).
//!
//! The limbs of a product `a b` of `an` by `bn` limbs are the carries of the convolution
//! `c_i = sum of a_j b_(i - j)` of their limbs. A product has at most `2^26` limbs below
//! [`MAX_BITS`], so each `c_i` is below `2^26 2^128 = 2^154`. The convolution is computed
//! modulo three primes `p = c 2^k + 1` below `2^62` ([`PRIMES`]), whose product exceeds
//! `2^183`, and rebuilt from its three residues by Garner's method:
//!
//! - **Transforms.** For each prime, the limbs of `a` and of `b`, padded to `N` points, a
//!   power of 2 at least `an + bn - 1`, go through a transform in place: Cooley and Tukey's
//!   butterflies `(x, y) -> (x + w y, x - w y)`, from natural to bit-reversed order. The
//!   products of the two transforms, point by point, are the transform of the convolution,
//!   and Gentleman and Sande's butterflies `(x, y) -> (x + y, (x - y) w)` take it back,
//!   from bit-reversed to natural order.
//! - **One table of roots.** The butterflies of a block take the root `T[i] = w^bitrev(i)`
//!   of the table, for `w` of order `N`, where `i` numbers the blocks of its level from 0;
//!   the table of `N` points is the first half of that of `2N`. The backward butterflies
//!   take the same table: with the roots of the forward transform, they compute the forward
//!   transform again, which is the inverse transform times `N`, read at `-n mod N`.
//! - **Lazy reductions** (Harvey, 2014). The forward butterflies keep their values below
//!   `4p` and the backward ones below `2p`, which fit in a limb since `p < 2^62`. A product
//!   by a root `w` is Shoup's: with `w' = floor(w 2^64 / p)`,
//!   `x w - floor(x w' / 2^64) p` is below `2p` for every `x` below `2^64`. The table keeps
//!   each `w'` beside its root. As `w 2^64 = w' p + (w 2^64 mod p)`, `w'` is
//!   `-(w 2^64 mod p) p^-1 mod 2^64`, so the table costs no division.
//! - **Butterflies in `asm`.** Each level of butterflies is a limb kernel of `asm`,
//!   [`crate::asm::ntt_forward_level`] or [`crate::asm::ntt_backward_level`]. Their AVX2
//!   versions take four butterflies at a time where the halves of the blocks hold four
//!   points or more; the others, and the CPUs without AVX2, run the scalar mirror.
//! - **Products of the points.** Montgomery's product, `x y 2^-64 mod p`. These products
//!   and the backward transform leave a factor `N 2^-64`, which is taken out in advance:
//!   the limbs of one operand of a product reduce modulo `p` by a product of Shoup's with
//!   `2^64 / N mod p` instead of 1, at the same cost, and the points of a square are
//!   multiplied by it before they are squared.
//! - **Garner's method.** `c = r1 + p1 (y2 + p2 y3)`, with `y2 = (r2 - r1) / p1 mod p2` and
//!   `y3 = (r3 - r1 - p1 y2) / (p1 p2) mod p3`, is below `p1 p2 p3`, so it is `c_i`
//!   itself: three limbs, added into the product with their carries.
//! - **Limbs that wrap.** `N` is a power of 2, and a product a few limbs longer would take
//!   twice the points. A product `P` of `N + e` limbs takes `N` points all the same when `e`
//!   is at most a quarter of them ([`points`]): coefficient `N + i` adds to coefficient `i`.
//!   With `B = 2^64` and `T = sum of c_(N + i) B^i`, the sum of the `N` coefficients at their
//!   places is `S = P - (B^N - 1) T`. As `B^N T <= P`, `T` has `e` limbs at most, and as
//!   `e <= N`, `T = (S - P) mod B^e`, where `P mod B^e` comes from one more product, that of
//!   the `e` low limbs of the operands. Then `P = S - T + B^N T` ([`unwrap_limbs`]). The
//!   coefficients keep their bound: neither operand has more than `N` limbs, so that a limb
//!   of the shorter one meets at most one limb of the longer in each.
//!
//! Each prime takes `3N` limbs of the scratch, for its table (the roots and their factors)
//! and its two transforms, so a product takes `9N` limbs and a square `6N`, besides what the
//! product of the low limbs takes when some wrap. From [`PARALLEL_LEN`] points on, the three
//! primes run on threads of the pool that a host lent to the engine ([`crate::threads`]), and
//! the product of the low limbs beside them; the result does not depend on it.
//!
//! [`MAX_BITS`]: super::MAX_BITS

// Three-prime Number Theoretic Transform with Shoup butterflies and Garner reconstruction
// (non-personal workshop alias: "Molino NTT"; classical NTT/Garner, zero external deps).
use super::raw::{decrement, increment};
use crate::threads;
use crate::tune::tuned;

/// From this many points on, the three primes run on threads of the pool, when a host lent
/// one to the engine. Below it, the transforms of one prime take some 100 µs or less, of
/// which waking the threads of the pool would take too large a share.
pub(super) const PARALLEL_LEN: usize = 8_192;

/// The points of the transforms of the first band of [`CROSSINGS`].
const MIN_POINTS: usize = 4_096;

/// Sixteenths of the points of the transforms of a product that the limbs beyond them may
/// take, and wrap ([`points`]): a quarter of the points, the most that the scratch allows
/// ([`mul_scratch_len`]).
const WRAP: usize = tuned(option_env!("CEEXP_TUNE_NTT_WRAP"), 4, 0, 4);

/// For transforms of `2^12`, `2^13` and `2^14` points, with the three primes one after the
/// other: the least `an + bn` of a product, then of a square, that is faster by transforms
/// than by Toom-3, where the sums of a band, those that take the same points ([`points`]),
/// go from `5N / 8 + 1` to `5N / 4`. The transforms cost about the same up to `N` and little
/// more with the limbs that wrap, and Toom-3 grows within the band, so each band has one
/// crossing at most; from `2^15` points on, the transforms are faster throughout.
/// Calibrated on the i5-10300H with the butterflies of AVX2 (`benchmarks/calibrate_thresholds.py`).
/// On aarch64 (a Neoverse V3 of GitHub's ARM runners, #309) the transforms cross earlier,
/// and they are faster from the first sum of the third band.
const CROSSINGS: [[usize; 2]; 3] = if cfg!(target_arch = "aarch64") {
    [[3_500, 3_700], [5_800, 6_300], [10_241, 10_241]]
} else {
    [[3_800, 4_300], [6_200, 6_800], [10_800, 10_900]]
};

/// With the primes on this many threads or more, the transforms of [`PARALLEL_LEN`] points
/// or more are faster than Toom-3 throughout: those of `2^13` points already at 4,100 limbs
/// in all on both processors of [`CROSSINGS`] (#309).
const THREADS: usize = 3;

/// From this many limbs on, in the entries of a matrix and in the longer component of a
/// vector, the four products of the vector share their transforms ([`mat2_vector`]), and
/// those of the entries are shared by all such vectors. Each block of the vector then takes
/// four transforms per prime where its four products would take twelve, so the transforms
/// pay well below the sizes at which one product goes by them ([`CROSSINGS`]). Under
/// Miri, from 8 limbs, so that its short tests take both paths.
pub(super) const MAT2_FROM: usize = if cfg!(miri) {
    8
} else {
    tuned(option_env!("CEEXP_TUNE_NTT_MAT2"), 512, 8, 65_536)
};

/// How [`points_if_faster`] chooses, for the calibration of [`CROSSINGS`] (`crate::tune`): 0,
/// by the table; 1, never by transforms; 2, always from `an + bn = 3 MIN_POINTS / 4` on, with
/// [`MIN_POINTS`] points or more. Below, they are the slower on every processor measured, and
/// the products of the low limbs of those that wrap should not take them.
const MODE: usize = if cfg!(miri) {
    0
} else {
    tuned(option_env!("CEEXP_TUNE_NTT_MODE"), 0, 0, 2)
};

/// The least `an + bn` of a product, then of a square, that may go by transforms: the least
/// of [`CROSSINGS`], or the first that takes [`PARALLEL_LEN`] points where there are
/// [`THREADS`]; or that of [`MODE`] 2.
pub(super) const FIRST_SUM: [usize; 2] = if MODE == 2 {
    [3 * MIN_POINTS / 4; 2]
} else {
    [least_crossing(0), least_crossing(1)]
};

/// The least crossing in `column` of the table, and of the threads.
const fn least_crossing(column: usize) -> usize {
    let mut least = most_limbs(PARALLEL_LEN / 2, true) + 1;
    let mut i = 0;
    while i < CROSSINGS.len() {
        if CROSSINGS[i][column] < least {
            least = CROSSINGS[i][column];
        }
        i += 1;
    }
    least
}

/// Below this many points, a block of a transform runs its levels one after the other;
/// above, it splits in halves, so that the levels of each half run while it is in cache.
/// Under Miri, which interprets every step, blocks split from 16 points, so that its short
/// tests take both paths.
const LEAF_LEN: usize = if cfg!(miri) { 16 } else { 1_024 };

/// `a b mod p`, for the constants.
const fn mul_mod(a: u64, b: u64, p: u64) -> u64 {
    ((a as u128 * b as u128) % p as u128) as u64
}

/// `a^e mod p`, for the constants.
const fn pow_mod(mut a: u64, mut e: u64, p: u64) -> u64 {
    let mut power = 1;
    while e > 0 {
        if e & 1 == 1 {
            power = mul_mod(power, a, p);
        }
        a = mul_mod(a, a, p);
        e >>= 1;
    }
    power
}

/// `p^-1 mod 2^64`, for odd `p`, by Newton's iteration: `p` is its own inverse modulo
/// `2^3`, and each step doubles the bits.
pub(super) const fn inverse_mod_2_64(p: u64) -> u64 {
    let mut inverse = p;
    let mut step = 0;
    while step < 5 {
        inverse = inverse.wrapping_mul(2u64.wrapping_sub(p.wrapping_mul(inverse)));
        step += 1;
    }
    inverse
}

/// Shoup's factor of `w < p`, `floor(w 2^64 / p)`, for the constants.
const fn shoup(w: u64, p: u64) -> u64 {
    (((w as u128) << 64) / p as u128) as u64
}

/// A prime `p = c 2^k + 1` below `2^62`, with the constants of its arithmetic.
#[derive(Clone, Copy, Debug)]
struct Prime {
    p: u64,
    /// `p^-1 mod 2^64`, for Montgomery's reduction.
    p_inv: u64,
    /// `2^128 mod p`: Montgomery's product by it takes `x` to `x 2^64 mod p`.
    r2: u64,
    /// A root of unity of order `2^k`.
    root: u64,
    /// `k`, the exponent of 2 in `p - 1`.
    two_adicity: u32,
    /// `floor(2^64 / p)`, Shoup's factor of 1, which reduces any limb below `2p`.
    one: u64,
}

impl Prime {
    /// The prime `c 2^k + 1`, given `g`, a quadratic non-residue modulo it: `g^c` is then a
    /// root of unity of order exactly `2^k`.
    const fn new(c: u64, k: u32, g: u64) -> Prime {
        let p = (c << k) + 1;
        let r = ((1u128 << 64) % p as u128) as u64;
        Prime {
            p,
            p_inv: inverse_mod_2_64(p),
            r2: mul_mod(r, r, p),
            root: pow_mod(g, c, p),
            two_adicity: k,
            one: u64::MAX / p,
        }
    }

    /// `x w mod p`, below `2p`, for any `x` and a root `w < p` of Shoup's factor `ws`.
    #[inline(always)]
    fn mul_shoup(&self, x: u64, w: u64, ws: u64) -> u64 {
        let q = ((u128::from(x) * u128::from(ws)) >> 64) as u64;
        x.wrapping_mul(w).wrapping_sub(q.wrapping_mul(self.p))
    }

    /// `t 2^-64 mod p`, below `p`, for `t < p 2^64` (Montgomery's reduction). With
    /// `m = t p^-1 mod 2^64`, `t - m p` is a multiple of `2^64`, and its high limb is in
    /// `(-p, p)`.
    #[inline(always)]
    fn redc(&self, t: u128) -> u64 {
        let m = (t as u64).wrapping_mul(self.p_inv);
        let mp = ((u128::from(m) * u128::from(self.p)) >> 64) as u64;
        let r = ((t >> 64) as u64).wrapping_sub(mp);
        // Without a branch, which the processor could not predict: below `p` the sum
        // `r + p` is the larger, and when `r` wrapped around, the smaller.
        r.min(r.wrapping_add(self.p))
    }

    /// `x y 2^-64 mod p`, below `p`, for `x y < p 2^64`.
    #[inline(always)]
    fn mont_mul(&self, x: u64, y: u64) -> u64 {
        self.redc(u128::from(x) * u128::from(y))
    }

    /// `x 2^64 mod p`, for `x < p`.
    fn mont_form(&self, x: u64) -> u64 {
        self.mont_mul(x, self.r2)
    }

    /// `x mod p`, for `x < 2p`.
    #[inline(always)]
    fn reduce(&self, x: u64) -> u64 {
        // As in `redc`: below `p`, the difference wraps around and is the larger.
        x.min(x.wrapping_sub(self.p))
    }

    /// `x mod 2p`, for `x < 4p`, as `reduce` does it: without a branch, which the processor
    /// could not predict.
    #[inline(always)]
    fn reduce_twice(&self, x: u64) -> u64 {
        x.min(x.wrapping_sub(2 * self.p))
    }

    /// Fills `table`, of `N` limbs, with the `N / 2` roots of a transform of `N` points and
    /// their factors: `T[i] = w^bitrev(i)` at `2i` and its factor at `2i + 1`, for a root
    /// `w` of order `N`.
    ///
    /// The table doubles from `T[0] = 1`: for `i < m`, `T[m + i] = T[i] w_4m`, with `w_4m`
    /// of order `4m`, as the bits of `m + i` reversed are 1 followed by those of `i`. The
    /// products are independent of each other, unlike the powers of `w` one after the
    /// other. Each root carries its form of Montgomery's, `T[i] 2^64 mod p`, which is
    /// `-w' p mod 2^64` for its factor `w'`, and from which the factor of the product
    /// follows.
    fn roots(&self, table: &mut [u64]) {
        let n = table.len();
        debug_assert!(n.is_power_of_two() && n >= 2);
        debug_assert!(n.trailing_zeros() <= self.two_adicity);
        // `steps[e] = w_(2^(e + 2))`, from `w_N` down by squares.
        let levels = (n / 2).trailing_zeros() as usize;
        let mut steps = [0u64; 64];
        let mut w = self.root;
        for _ in n.trailing_zeros()..self.two_adicity {
            w = self.mont_mul(self.mont_form(w), w);
        }
        for e in (0..levels).rev() {
            steps[e] = w;
            w = self.mont_mul(self.mont_form(w), w);
        }
        table[0] = 1;
        table[1] = self.one;
        let mut m = 1;
        for &step in &steps[..levels] {
            let step_shoup = shoup(step, self.p);
            let (done, next) = table.split_at_mut(2 * m);
            for (root, new) in done.chunks_exact(2).zip(next.chunks_exact_mut(2)) {
                let montgomery = root[1].wrapping_mul(self.p).wrapping_neg();
                let montgomery = self.reduce(self.mul_shoup(montgomery, step, step_shoup));
                new[0] = self.reduce(self.mul_shoup(root[0], step, step_shoup));
                new[1] = montgomery.wrapping_neg().wrapping_mul(self.p_inv);
            }
            m *= 2;
        }
    }

    /// The residues of `limbs` times `w`, below `2p`, padded with zeros to the length of
    /// `out`, for a root `w < p` of factor `ws`.
    fn load(&self, out: &mut [u64], limbs: &[u64], w: u64, ws: u64) {
        let (head, tail) = out.split_at_mut(limbs.len());
        for (residue, &limb) in head.iter_mut().zip(limbs) {
            *residue = self.mul_shoup(limb, w, ws);
        }
        tail.fill(0);
    }

    /// The forward transform of `a`, in place, from natural to bit-reversed order: values
    /// below `4p` in and out.
    fn forward(&self, a: &mut [u64], table: &[u64]) {
        self.forward_block(a, table, 0);
    }

    /// The forward transform of the residues of `limbs` times `w`, as [`Prime::load`]
    /// gives them. When they fit in the lower half of `a`, the first level, whose root is
    /// 1, takes `(x, 0)` to `(x, x)`: a copy, and its halves go on from there.
    fn load_forward(&self, a: &mut [u64], limbs: &[u64], table: &[u64], w: u64, ws: u64) {
        let half = a.len() / 2;
        if limbs.len() <= half {
            let (lo, hi) = a.split_at_mut(half);
            self.load(lo, limbs, w, ws);
            hi.copy_from_slice(lo);
            self.forward_block(lo, table, 0);
            self.forward_block(hi, table, 1);
        } else {
            self.load(a, limbs, w, ws);
            self.forward(a, table);
        }
    }

    /// The forward transform of block `i` of its level, then of its halves, blocks `2i` and
    /// `2i + 1` of the next level.
    fn forward_block(&self, a: &mut [u64], table: &[u64], i: usize) {
        let len = a.len();
        if len <= LEAF_LEN {
            // Level by level: `count` blocks of `2 half` points, those numbered from
            // `i count` in their level.
            let (mut half, mut count) = (len / 2, 1);
            while half >= 1 {
                let roots = &table[2 * i * count..2 * (i + 1) * count];
                self.forward_level(a, roots, half);
                half /= 2;
                count *= 2;
            }
            return;
        }
        crate::asm::ntt_forward_level(a, &table[2 * i..2 * i + 2], len / 2, self.p);
        let (lo, hi) = a.split_at_mut(len / 2);
        self.forward_block(lo, table, 2 * i);
        self.forward_block(hi, table, 2 * i + 1);
    }

    /// One level of forward butterflies over `a`, in blocks of `2 half` points, block `j`
    /// with the root and factor at `roots[2j]` and `roots[2j + 1]`: Harvey's
    /// `(x, y) -> (x + w y, x - w y)`, below `4p` in and out, by the kernel of `asm`.
    #[inline(always)]
    fn forward_level(&self, a: &mut [u64], roots: &[u64], half: usize) {
        crate::asm::ntt_forward_level(a, roots, half, self.p);
    }

    /// The backward transform of `a`, in place, from bit-reversed to natural order, with
    /// the roots of the forward transform: values below `2p` in and out.
    fn backward(&self, a: &mut [u64], table: &[u64]) {
        self.backward_block(a, table, 0);
    }

    /// The backward transform of the halves of block `i`, then of the block.
    fn backward_block(&self, a: &mut [u64], table: &[u64], i: usize) {
        let len = a.len();
        if len <= LEAF_LEN {
            let (mut half, mut count) = (1, len / 2);
            while half < len {
                let roots = &table[2 * i * count..2 * (i + 1) * count];
                self.backward_level(a, roots, half);
                half *= 2;
                count /= 2;
            }
            return;
        }
        let (lo, hi) = a.split_at_mut(len / 2);
        self.backward_block(lo, table, 2 * i);
        self.backward_block(hi, table, 2 * i + 1);
        crate::asm::ntt_backward_level(a, &table[2 * i..2 * i + 2], len / 2, self.p);
    }

    /// One level of backward butterflies over `a`, with the blocks and roots of
    /// [`Prime::forward_level`]: Harvey's `(x, y) -> (x + y, (x - y) w)`, below `2p` in and
    /// out, by the kernel of `asm`.
    #[inline(always)]
    fn backward_level(&self, a: &mut [u64], roots: &[u64], half: usize) {
        crate::asm::ntt_backward_level(a, roots, half, self.p);
    }

    /// `a = a b 2^-64`, point by point, below `p`, for values below `4p`.
    fn pointwise(&self, a: &mut [u64], b: &[u64]) {
        for (x, &y) in a.iter_mut().zip(b) {
            // Below `2p` each, so that `x y < 4 p^2 < p 2^64`.
            *x = self.mont_mul(self.reduce_twice(*x), self.reduce_twice(y));
        }
    }

    /// The points of [`join`]: `x1 = (x1 y2 + x2 y1) 2^-64` and `y1 = y1 y2 k 2^-64`, below
    /// `p`, for values below `4p`, where `x1` and `x2` carry the scale `k` of factor `ks`
    /// already. The numerator takes one reduction for its two products: below `p` each,
    /// their sum is below `2 p^2 < p 2^64`.
    fn pointwise_join(
        &self,
        x1: &mut [u64],
        y1: &mut [u64],
        x2: &[u64],
        y2: &[u64],
        k: u64,
        ks: u64,
    ) {
        for ((a1, b1), (&a2, &b2)) in x1.iter_mut().zip(y1.iter_mut()).zip(x2.iter().zip(y2)) {
            let full = |x: u64| self.reduce(self.reduce_twice(x));
            let sum = u128::from(full(*a1)) * u128::from(full(b2))
                + u128::from(full(a2)) * u128::from(full(*b1));
            *a1 = self.redc(sum);
            *b1 = self.mont_mul(
                self.reduce_twice(*b1),
                self.mul_shoup(self.reduce_twice(b2), k, ks),
            );
        }
    }

    /// `a = a^2 k 2^-64`, point by point, below `p`, for values below `4p` and a root `k`
    /// of factor `ks`: the scale of [`Prime::scale`], which a square cannot take in its
    /// loads.
    fn pointwise_square(&self, a: &mut [u64], k: u64, ks: u64) {
        for x in a.iter_mut() {
            let u = self.reduce_twice(*x);
            *x = self.mont_mul(u, self.mul_shoup(u, k, ks));
        }
    }

    /// The points of a block of [`mat2_vector`]: `x = (m0 x + m1 y) 2^-64` and
    /// `y = (m2 x + m3 y) 2^-64`, below `p`, for `x` and `y` below `4p` and entries `m`
    /// below `p` or equal to it, which carry the scale and the signs of the matrix already;
    /// `negate` negates `x` and `y` first, as their components ask. Each result takes one
    /// reduction for its two products: at most `p^2` each, their sum is below `p 2^64`.
    fn pointwise_mat2(&self, x: &mut [u64], y: &mut [u64], m: [&[u64]; 4], negate: [bool; 2]) {
        let n = x.len();
        let y = &mut y[..n];
        let [m0, m1, m2, m3] = m.map(|e| &e[..n]);
        let full = |v: u64| self.reduce(self.reduce_twice(v));
        for i in 0..n {
            let (mut u, mut v) = (full(x[i]), full(y[i]));
            if negate[0] {
                u = self.p - u;
            }
            if negate[1] {
                v = self.p - v;
            }
            let (u, v) = (u128::from(u), u128::from(v));
            x[i] = self.redc(u128::from(m0[i]) * u + u128::from(m1[i]) * v);
            y[i] = self.redc(u128::from(m2[i]) * u + u128::from(m3[i]) * v);
        }
    }

    /// The factor `2^64 / n mod p` and its factor of Shoup's, which takes out in advance
    /// the factor `n 2^-64` that the products of the points and the backward transform of
    /// `n` points leave.
    fn scale(&self, n: usize) -> (u64, u64) {
        // `n` divides `p - 1`, so `n (p - (p - 1) / n) = 1 mod p`.
        let inverse = self.p - (self.p - 1) / n as u64;
        let k = self.mont_form(inverse);
        (k, shoup(k, self.p))
    }
}

/// The three primes, in increasing order, as Garner's method takes them: `27 2^56 + 1`,
/// `69 2^55 + 1` and `177 2^54 + 1`, of 61, 62 and 62 bits, with 5, 5 and 7 as quadratic
/// non-residues. Their product exceeds `2^183`, their transforms reach `2^54` points, and
/// 3 divides each `p - 1`, for transforms of `3 2^e` points.
const PRIMES: [Prime; 3] = [
    Prime::new(27, 56, 5),
    Prime::new(69, 55, 5),
    Prime::new(177, 54, 7),
];

const P1: u64 = PRIMES[0].p;
const P2: u64 = PRIMES[1].p;
const P3: u64 = PRIMES[2].p;
/// `p1^-1 mod p2`, and its factor modulo `p2`.
const P1_INV_P2: u64 = pow_mod(P1 % P2, P2 - 2, P2);
const P1_INV_P2_SHOUP: u64 = shoup(P1_INV_P2, P2);
/// `p1 mod p3`, which is `p1`, and its factor modulo `p3`.
const P1_SHOUP_P3: u64 = shoup(P1, P3);
/// `(p1 p2)^-1 mod p3`, and its factor modulo `p3`.
const P12_INV_P3: u64 = pow_mod(mul_mod(P1 % P3, P2 % P3, P3), P3 - 2, P3);
const P12_INV_P3_SHOUP: u64 = shoup(P12_INV_P3, P3);
/// `p1 p2`, in two limbs.
const P12_LOW: u64 = (P1 as u128 * P2 as u128) as u64;
const P12_HIGH: u64 = ((P1 as u128 * P2 as u128) >> 64) as u64;
/// `2^155` modulo each prime. A coefficient of [`mat2_vector`] is a sum of two products,
/// each of at most `2^25` products of two limbs below `2^128` for operands below
/// [`MAX_BITS`], so its magnitude is below `2^155`: plus `2^155`, it is a natural number
/// below `2^156`, which Garner's method rebuilds as it rebuilds a product.
///
/// [`MAX_BITS`]: super::MAX_BITS
const BIAS: [u64; 3] = [
    pow_mod(2, 155, P1),
    pow_mod(2, 155, P2),
    pow_mod(2, 155, P3),
];
/// `2^155` is `2^27` in the third limb of a coefficient.
const BIAS_LIMB: u64 = 1 << 27;

/// The least number of points that holds the convolution of a product of `limbs` limbs: a
/// power of 2 at least `limbs - 1`, its length, and at least 2.
fn transform_len(limbs: usize) -> usize {
    (limbs - 1).next_power_of_two().max(2)
}

/// The most limbs of a product that takes transforms of `n` points, on [`THREADS`] threads or
/// more when `threaded`: the `n + 1` whose convolution they hold, and from [`MIN_POINTS`] on
/// those that wrap besides, [`WRAP`] sixteenths of the points. Half as many wrap where the
/// transforms of `2n` points would run on threads and those of `n` do not: both then take
/// about the same time, and the shorter ones about half the work.
const fn most_limbs(n: usize, threaded: bool) -> usize {
    let wrap = n * WRAP / if threaded && n < PARALLEL_LEN { 32 } else { 16 };
    if n >= MIN_POINTS && wrap > 1 {
        n + wrap
    } else {
        n + 1
    }
}

/// The points of the transforms of a product of `limbs` limbs in all, for as many threads as
/// [`most_limbs`]: the least power of 2 that takes them.
fn points(limbs: usize, threaded: bool) -> usize {
    let n = transform_len(limbs);
    if limbs <= most_limbs(n / 2, threaded) {
        n / 2
    } else {
        n
    }
}

/// How many limbs of a product of `limbs` limbs wrap around `n` points: none when its
/// convolution, one coefficient shorter, fits them.
fn wrapped(limbs: usize, n: usize) -> usize {
    if limbs > n + 1 { limbs - n } else { 0 }
}

/// Whether a product of `sum` limbs in all, or a square when `square`, may go by
/// transforms, as [`points_if_faster`] decides for it: from [`FIRST_SUM`] on, so that the
/// scratch of a product, which must hold that of either method, grows with its operands.
pub(super) fn possible(sum: usize, square: bool) -> bool {
    sum >= FIRST_SUM[usize::from(square)]
}

/// The points of the transforms of a product of `an` by `bn` limbs, or of the square of `an`
/// limbs when `square`, when they are faster than Toom-3: from its crossing in [`CROSSINGS`]
/// on, or from [`PARALLEL_LEN`] points on where the lent pool has [`THREADS`]. Neither
/// operand is longer than twice the other.
pub(super) fn points_if_faster(an: usize, bn: usize, square: bool) -> Option<usize> {
    points_for(an + bn, square, threads::width)
}

/// [`points_if_faster`] for `sum` limbs in all and a pool of `width()` threads, which it
/// reads only for products that may go by transforms.
fn points_for(sum: usize, square: bool, width: impl FnOnce() -> usize) -> Option<usize> {
    if !possible(sum, square) || MODE == 1 {
        return None;
    }
    let threaded = width() >= THREADS;
    let n = points(sum, threaded);
    // From `FIRST_SUM` on, `n` is at least `MIN_POINTS`.
    let band = (n.trailing_zeros() - MIN_POINTS.trailing_zeros()) as usize;
    let faster = MODE == 2
        || (threaded && n >= PARALLEL_LEN)
        || CROSSINGS
            .get(band)
            .is_none_or(|from| sum >= from[usize::from(square)]);
    faster.then_some(n)
}

/// The points of the transforms of [`join`] for a numerator of `len` limbs.
pub(super) fn join_points(len: usize) -> usize {
    points(len, threads::width() >= THREADS)
}

/// The scratch, in limbs, of [`mul`] for operands of `an` and `bn` limbs: `9N`, for
/// transforms of `N` points, and the product of the low limbs, with its scratch, when some
/// wrap. It grows with `an + bn`, and holds what either number of points takes that
/// [`points`] may choose. The larger one is `2N` where no limb wraps; there `18N` limbs hold
/// the `9N`, the `2e <= N / 2` and the scratch of a product of `2e` limbs in all, at most
/// `9N / 2`, of the other.
pub(super) fn mul_scratch_len(an: usize, bn: usize) -> usize {
    let n = points(an + bn, true);
    let e = wrapped(an + bn, n);
    9 * n + low_scratch_len(e, super::mul::mul_scratch_len)
}

/// The scratch, in limbs, of [`sqr`] for an operand of `n` limbs: as that of [`mul`], with
/// `6N` for the transforms.
pub(super) fn sqr_scratch_len(n: usize) -> usize {
    let points = points(2 * n, true);
    let e = wrapped(2 * n, points);
    6 * points + low_scratch_len(e, |e, _| super::mul::sqr_scratch_len(e))
}

/// The scratch of the product of the `e` low limbs of two operands, with its `2e` limbs:
/// none when no limb wraps.
fn low_scratch_len(e: usize, scratch_len: impl Fn(usize, usize) -> usize) -> usize {
    if e == 0 { 0 } else { 2 * e + scratch_len(e, e) }
}

/// The scratch, in limbs, of [`join`] for a numerator of `len` limbs and transforms of `n`
/// points: `15N`, and the products of the low limbs when some wrap, one after the other,
/// with the sum of two.
pub(super) fn join_scratch_len(len: usize, n: usize) -> usize {
    let e = wrapped(len, n);
    15 * n + e + low_scratch_len(e, super::mul::mul_scratch_len)
}

/// Runs `a` and `b`: on threads of the lent pool when `parallel` and a pool is lent, and one
/// after the other otherwise.
fn both(parallel: bool, a: impl FnOnce() + Send, b: impl FnOnce() + Send) {
    if parallel {
        threads::join(a, b);
    } else {
        a();
        b();
    }
}

/// Runs the work of the three primes, as [`both`] does.
fn for_each_prime<A, B, C>(parallel: bool, a: A, b: B, c: C)
where
    A: FnOnce() + Send,
    B: FnOnce() + Send,
    C: FnOnce() + Send,
{
    both(parallel, a, || both(parallel, b, c));
}

/// `rp = P`, a product of `n + e` limbs, where `rp` holds `S`, the sum of the coefficients of
/// its cyclic convolution of `n` points at their places, and `low` the `e` low limbs of `P`,
/// for `0 < e <= n`.
///
/// `T = (S - P) mod B^e` is the sum of the coefficients that wrapped, and
/// `P = S - T + B^n T`. The low limbs of `S - T` are those of `P`, and `S - T`, the sum of the
/// first `n` coefficients of `P`, is not negative: the borrow of `S - P` out of its low limbs
/// is that of `S - T`, and stops in the limbs above.
fn unwrap_limbs(rp: &mut [u64], n: usize, low: &[u64]) {
    let e = low.len();
    debug_assert!(0 < e && e <= n && rp.len() == n + e);
    let (head, tail) = rp.split_at_mut(e);
    if crate::asm::sub_n_in(head, low) != 0 {
        let borrow = decrement(tail);
        debug_assert_eq!(borrow, 0, "unwrap_limbs: the low limbs are not those of P");
    }
    let carry = crate::asm::add_n_in(&mut tail[n - e..], head);
    debug_assert_eq!(carry, 0, "unwrap_limbs: the product outgrew its limbs");
    head.copy_from_slice(low);
}

/// `product = a b mod B^e` in its `e` low limbs, for the operands of a product of which `e`
/// limbs wrap, with `2e` limbs of `product` and the scratch of a product of `e` by `e`.
fn low_product(product: &mut [u64], a: &[u64], b: &[u64], scratch: &mut [u64]) {
    let e = product.len() / 2;
    let (a, b) = (&a[..e.min(a.len())], &b[..e.min(b.len())]);
    let (a, b) = if a.len() < b.len() { (b, a) } else { (a, b) };
    let (rp, rest) = product.split_at_mut(a.len() + b.len());
    super::mul::mul(rp, a, b, scratch);
    rest.fill(0);
}

/// `rp = ap bp`, for `ap.len() + bp.len() == rp.len()`, both at least one limb, by
/// transforms of `n` points, a power of 2 that neither operand outgrows, with at least
/// [`mul_scratch_len`] limbs of `scratch` for the points that [`points`] chooses.
pub(super) fn mul(rp: &mut [u64], ap: &[u64], bp: &[u64], n: usize, scratch: &mut [u64]) {
    debug_assert!(!ap.is_empty() && !bp.is_empty() && rp.len() == ap.len() + bp.len());
    debug_assert!(ap.len() <= n && bp.len() <= n);
    let (room1, rest) = scratch.split_at_mut(3 * n);
    let (room2, rest) = rest.split_at_mut(3 * n);
    let (room3, rest) = rest.split_at_mut(3 * n);
    let e = wrapped(rp.len(), n);
    let (low, rest) = rest.split_at_mut(2 * e);
    // In each room: the table, the transform of `a`, then that of `b`.
    let transform = |prime: &Prime, room: &mut [u64]| {
        let (table, rest) = room.split_at_mut(n);
        let (fa, fb) = rest.split_at_mut(n);
        prime.roots(table);
        let (k, ks) = prime.scale(n);
        prime.load_forward(fa, ap, table, k, ks);
        prime.load_forward(fb, bp, table, 1, prime.one);
        prime.pointwise(fa, fb);
        prime.backward(fa, table);
    };
    let parallel = n >= PARALLEL_LEN;
    both(
        parallel && e > 0,
        || {
            for_each_prime(
                parallel,
                || transform(&PRIMES[0], &mut *room1),
                || transform(&PRIMES[1], &mut *room2),
                || transform(&PRIMES[2], &mut *room3),
            );
        },
        || {
            if e > 0 {
                low_product(low, ap, bp, rest);
            }
        },
    );
    // The tables are spent: the scratch of Garner's method.
    let (middle, residues1) = room1.split_at_mut(n);
    let (high, residues2) = room2.split_at_mut(n);
    let residues = [&residues1[..n], &residues2[..n], &room3[n..2 * n]];
    garner(rp, residues, middle, high);
    if e > 0 {
        unwrap_limbs(rp, n, &low[..e]);
    }
}

/// `num = n1 d2 + n2 d1` and `den = d1 d2`, the sum of the fractions `n1 / d1` and
/// `n2 / d2` unreduced, by transforms that the three products share: each operand is
/// transformed once, the numerator sums its two products point by point, and two
/// backward transforms give both results, four forward and two backward per prime where
/// three products take six and three.
///
/// The primes run on threads of the pool from [`PARALLEL_LEN`] points on, and below when
/// `parallel`, as the product trees ask where the three products would run side by side.
///
/// The operands have from one limb to `n`, `den.len() == d1.len() + d2.len()`, and
/// `num.len()` is one more than the longest of the three products, which the numerator
/// may outgrow by one bit; `scratch` has at least [`join_scratch_len`]`(num.len(), n)` limbs.
/// The `n` points of the transforms, those of [`join_points`], hold a convolution of
/// `num.len() - 1` coefficients, the last of them zero, so that Garner's method writes every
/// limb of `num`, or the limbs of `num` beyond them wrap, at most `n` of them, and then
/// those of `den` may as well. A coefficient of the numerator is below `2 min 2^128`, for
/// the shorter operand of `min` limbs, far below the product of the primes.
pub(super) fn join(
    num: &mut [u64],
    den: &mut [u64],
    [n1, d1, n2, d2]: [&[u64]; 4],
    n: usize,
    scratch: &mut [u64],
    parallel: bool,
) {
    debug_assert!([n1, d1, n2, d2].iter().all(|x| (1..=n).contains(&x.len())));
    debug_assert!(den.len() == d1.len() + d2.len());
    debug_assert!(
        num.len()
            == (n1.len() + d2.len())
                .max(n2.len() + d1.len())
                .max(den.len())
                + 1
    );
    let (room1, rest) = scratch.split_at_mut(5 * n);
    let (room2, rest) = rest.split_at_mut(5 * n);
    let (room3, rest) = rest.split_at_mut(5 * n);
    let (e, e_den) = (wrapped(num.len(), n), wrapped(den.len(), n));
    let (num_low, rest) = rest.split_at_mut(e);
    let (product, rest) = rest.split_at_mut(2 * e);
    // In each room: the table, then the transforms of n1, d1, n2 and d2. The numerators
    // carry the scale, which the denominator takes in its points.
    let transform = |prime: &Prime, room: &mut [u64]| {
        let (table, rest) = room.split_at_mut(n);
        let (f_n1, rest) = rest.split_at_mut(n);
        let (f_d1, rest) = rest.split_at_mut(n);
        let (f_n2, f_d2) = rest.split_at_mut(n);
        prime.roots(table);
        let (k, ks) = prime.scale(n);
        prime.load_forward(f_n1, n1, table, k, ks);
        prime.load_forward(f_d1, d1, table, 1, prime.one);
        prime.load_forward(f_n2, n2, table, k, ks);
        prime.load_forward(f_d2, d2, table, 1, prime.one);
        prime.pointwise_join(f_n1, f_d1, f_n2, f_d2, k, ks);
        prime.backward(f_n1, table);
        prime.backward(f_d1, table);
    };
    let parallel = parallel || n >= PARALLEL_LEN;
    both(
        parallel && e > 0,
        || {
            for_each_prime(
                parallel,
                || transform(&PRIMES[0], &mut *room1),
                || transform(&PRIMES[1], &mut *room2),
                || transform(&PRIMES[2], &mut *room3),
            );
        },
        || {
            if e > 0 {
                low_product(product, n1, d2, rest);
                num_low.copy_from_slice(&product[..e]);
                low_product(product, n2, d1, rest);
                // The carry out is worth `B^e`.
                crate::asm::add_n_in(num_low, &product[..e]);
            }
            if e_den > 0 {
                low_product(&mut product[..2 * e_den], d1, d2, rest);
            }
        },
    );
    // The table and the transform of n2 of the first room are spent: the scratch of
    // Garner's method, for one result and then the other.
    let (middle, rest) = room1.split_at_mut(n);
    let (num1, rest) = rest.split_at_mut(n);
    let (den1, rest) = rest.split_at_mut(n);
    let high = &mut rest[..n];
    let [num2, den2, num3, den3] = [
        &room2[n..2 * n],
        &room2[2 * n..3 * n],
        &room3[n..2 * n],
        &room3[2 * n..3 * n],
    ];
    garner(num, [&*num1, num2, num3], middle, high);
    garner(den, [&*den1, den2, den3], middle, high);
    if e > 0 {
        unwrap_limbs(num, n, num_low);
    }
    if e_den > 0 {
        unwrap_limbs(den, n, &product[..e_den]);
    }
}

/// `rp = ap^2`, for `rp.len() == 2 ap.len()`, by transforms of `n` points, a power of 2 that
/// the operand does not outgrow, with at least [`sqr_scratch_len`] limbs of `scratch` for the
/// points that [`points`] chooses.
pub(super) fn sqr(rp: &mut [u64], ap: &[u64], n: usize, scratch: &mut [u64]) {
    debug_assert!(!ap.is_empty() && rp.len() == 2 * ap.len() && ap.len() <= n);
    let (room1, rest) = scratch.split_at_mut(2 * n);
    let (room2, rest) = rest.split_at_mut(2 * n);
    let (room3, rest) = rest.split_at_mut(2 * n);
    let e = wrapped(rp.len(), n);
    let (low, rest) = rest.split_at_mut(2 * e);
    let transform = |prime: &Prime, room: &mut [u64]| {
        let (table, fa) = room.split_at_mut(n);
        prime.roots(table);
        let (k, ks) = prime.scale(n);
        prime.load_forward(fa, ap, table, 1, prime.one);
        prime.pointwise_square(fa, k, ks);
        prime.backward(fa, table);
    };
    let parallel = n >= PARALLEL_LEN;
    both(
        parallel && e > 0,
        || {
            for_each_prime(
                parallel,
                || transform(&PRIMES[0], &mut *room1),
                || transform(&PRIMES[1], &mut *room2),
                || transform(&PRIMES[2], &mut *room3),
            );
        },
        || {
            if e > 0 {
                super::mul::sqr(low, &ap[..e], rest);
            }
        },
    );
    let (middle, residues1) = room1.split_at_mut(n);
    let (high, residues2) = room2.split_at_mut(n);
    garner(rp, [residues1, residues2, &room3[n..]], middle, high);
    if e > 0 {
        unwrap_limbs(rp, n, &low[..e]);
    }
}

/// The points of the transforms of [`mat2_prepare`] for entries of at most `a` limbs,
/// `a >= 1`, and vectors whose longer components have `lens` limbs. A block of a vector
/// takes `N + 1 - a` limbs, so that its products have at most `N` coefficients; the
/// least `N` leaves blocks of `a` limbs or more. Among the powers of 2 from it to four
/// times as many, and not past the one that takes the longest vector in one block, the
/// choice is the one of least cost, counting `N log N` per transform: four for the
/// entries, and two forward and two backward per block.
pub(super) fn mat2_len(a: usize, lens: &[usize]) -> usize {
    debug_assert!(a >= 1);
    let least = transform_len(2 * a);
    let longest = lens.iter().copied().max().unwrap_or(1).max(1);
    let most = transform_len(a + longest).clamp(least, 4 * least);
    let mut best = (u128::MAX, least);
    let mut n = least;
    while n <= most {
        let b = n + 1 - a;
        let blocks: usize = lens.iter().map(|&len| len.div_ceil(b)).sum();
        let transform = n as u128 * u128::from(n.trailing_zeros());
        let cost = (4 + 4 * blocks as u128) * transform;
        if cost < best.0 {
            best = (cost, n);
        }
        n *= 2;
    }
    best.1
}

/// The scratch, in limbs, of [`mat2_prepare`] and [`mat2_vector`] for transforms of `n`
/// points: for each prime, its table, the transforms of the four entries and those of a
/// block of the two components (`7N`); then the scratch of Garner's method (`2N`) and the
/// two results of a block (`2N + 4`). The transforms of the entries stay there from one
/// block, and one vector, to the next.
pub(super) fn mat2_scratch_len(n: usize) -> usize {
    25 * n + 4
}

/// The three rooms of [`mat2_prepare`], one per prime, of `7N` limbs each.
fn rooms(scratch: &mut [u64], n: usize) -> [&mut [u64]; 3] {
    let (room1, rest) = scratch.split_at_mut(7 * n);
    let (room2, rest) = rest.split_at_mut(7 * n);
    [room1, room2, &mut rest[..7 * n]]
}

/// Prepares `scratch`, of [`mat2_scratch_len`]`(n)` limbs, for [`mat2_vector`] to apply
/// the matrix `[[m0, m1], [m2, m3]]` of the magnitudes `entries` and signs `negative`:
/// for each prime, the table of `n` points and the forward transforms of the entries,
/// with the scale of [`Prime::scale`], reduced below `p` and negated where `negative`
/// (a zero negated is `p`, which the products of the points take as well). The primes run
/// on threads of the pool when `parallel` or the transforms are long, as in [`join`].
pub(super) fn mat2_prepare(
    scratch: &mut [u64],
    n: usize,
    entries: [&[u64]; 4],
    negative: [bool; 4],
    parallel: bool,
) {
    let prepare = |prime: &Prime, room: &mut [u64]| {
        let (table, rest) = room.split_at_mut(n);
        prime.roots(table);
        let (k, ks) = prime.scale(n);
        for ((f, limbs), minus) in rest.chunks_exact_mut(n).zip(entries).zip(negative) {
            prime.load_forward(f, limbs, table, k, ks);
            for v in f.iter_mut() {
                let r = prime.reduce(prime.reduce_twice(*v));
                *v = if minus { prime.p - r } else { r };
            }
        }
    };
    let [room1, room2, room3] = rooms(scratch, n);
    for_each_prime(
        parallel || n >= PARALLEL_LEN,
        || prepare(&PRIMES[0], room1),
        || prepare(&PRIMES[1], room2),
        || prepare(&PRIMES[2], room3),
    );
}

/// `r1 = m0 x + m1 y` and `r2 = m2 x + m3 y`, for the matrix of [`mat2_prepare`], whose
/// longest entry has `a` limbs, and the vector `(x, y)` of the magnitudes `x` and `y`
/// and signs `negate`; returns the signs of `r1` and `r2`, whose magnitudes it leaves in
/// them. `r1` and `r2` are zero and have `max(x.len(), y.len()) + a + 3` limbs.
///
/// The vector goes by blocks of `b = N + 1 - a` limbs. For each block and prime, the
/// forward transforms of its two components, the products of the points with those of
/// the entries ([`Prime::pointwise_mat2`]) and two backward transforms give the block's
/// two results: four transforms, where its four products would take twelve, and the
/// entries are not transformed again. Their coefficients, sums of two products of either
/// sign, are rebuilt with [`BIAS`] added ([`garner_signed`]) and added into `r1` and `r2`
/// at the block's place, as natural numbers; at the end the bias of all the blocks is
/// taken away ([`unbias`]), and a result that falls below zero is negated.
#[allow(clippy::too_many_arguments)]
pub(super) fn mat2_vector(
    scratch: &mut [u64],
    n: usize,
    a: usize,
    [x, y]: [&[u64]; 2],
    negate: [bool; 2],
    [r1, r2]: [&mut [u64]; 2],
    parallel: bool,
) -> [bool; 2] {
    let b = n + 1 - a;
    let l = x.len().max(y.len());
    debug_assert!(r1.len() == l + a + 3 && r2.len() == l + a + 3);
    let (room_part, work) = scratch.split_at_mut(21 * n);
    let (middle, work) = work.split_at_mut(n);
    let (high, work) = work.split_at_mut(n);
    let (out1, out2) = work.split_at_mut(n + 2);
    let mut start = 0;
    while start < l {
        let (xb, yb) = (block_of(x, start, b), block_of(y, start, b));
        let coefficients = a + xb.len().max(yb.len()) - 1;
        let block = |prime: &Prime, room: &mut [u64]| {
            let (table, rest) = room.split_at_mut(n);
            let (entries, rest) = rest.split_at_mut(4 * n);
            let (fx, fy) = rest.split_at_mut(n);
            prime.load_forward(fx, xb, table, 1, prime.one);
            prime.load_forward(fy, yb, table, 1, prime.one);
            let (m0, rest) = entries.split_at(n);
            let (m1, rest) = rest.split_at(n);
            let (m2, m3) = rest.split_at(n);
            prime.pointwise_mat2(fx, fy, [m0, m1, m2, m3], negate);
            prime.backward(fx, table);
            prime.backward(fy, table);
        };
        let [room1, room2, room3] = rooms(room_part, n);
        for_each_prime(
            parallel || n >= PARALLEL_LEN,
            || block(&PRIMES[0], &mut *room1),
            || block(&PRIMES[1], &mut *room2),
            || block(&PRIMES[2], &mut *room3),
        );
        // The transforms of the components hold the results: `x` the first, `y` the second.
        for (offset, out, r) in [(5 * n, &mut *out1, &mut *r1), (6 * n, &mut *out2, &mut *r2)] {
            let residues = [
                &room1[offset..offset + n],
                &room2[offset..offset + n],
                &room3[offset..offset + n],
            ];
            let out = &mut out[..coefficients + 2];
            garner_signed(out, residues, middle, high);
            let end = start + out.len();
            if crate::asm::add_n_in(&mut r[start..end], out) != 0 {
                let carry = increment(&mut r[end..]);
                debug_assert_eq!(carry, 0, "mat2_vector: a block outgrew the result");
            }
        }
        start += b;
    }
    let coverage = |j: usize| -> u64 {
        // The blocks whose coefficients reach coefficient `j`: its own, and the one before.
        let k = j / b;
        [k.checked_sub(1), Some(k)]
            .into_iter()
            .flatten()
            .filter(|&k| {
                let start = k * b;
                start < l && j - start < a + (l - start).min(b) - 1
            })
            .count() as u64
    };
    [unbias(r1, &coverage), unbias(r2, &coverage)]
}

/// The limbs of `v` from `start` on, at most `b` of them.
fn block_of(v: &[u64], start: usize, b: usize) -> &[u64] {
    &v[start.min(v.len())..(start + b).min(v.len())]
}

/// Takes the bias of [`garner_signed`] away from `r`: `2^155` for each block that reaches
/// coefficient `j`, `coverage(j)` of them, which is [`BIAS_LIMB`] in limb `j + 2`. Returns
/// whether the result is negative, and leaves its magnitude in `r`.
fn unbias(r: &mut [u64], coverage: &impl Fn(usize) -> u64) -> bool {
    let mut borrow = 0;
    for (i, limb) in r.iter_mut().enumerate() {
        let bias = match i.checked_sub(2) {
            Some(j) => BIAS_LIMB * coverage(j),
            None => 0,
        };
        let (d, o1) = limb.overflowing_sub(bias);
        let (d, o2) = d.overflowing_sub(borrow);
        *limb = d;
        borrow = u64::from(o1 | o2);
    }
    if borrow == 0 {
        return false;
    }
    // Below zero: `r` holds `2^(64 len) - |result|`.
    for limb in r.iter_mut() {
        *limb = !*limb;
    }
    increment(r);
    true
}

/// [`garner`] for coefficients of either sign below `2^155` in magnitude, as those of
/// [`mat2_vector`]: writes to `rp`, of two limbs more than the coefficients, the sum of
/// the coefficients plus [`BIAS`] each, as natural numbers below `2^156`, at their places.
fn garner_signed(rp: &mut [u64], residues: [&[u64]; 3], middle: &mut [u64], high: &mut [u64]) {
    let n = residues[0].len();
    let coefficients = rp.len() - 2;
    let (low, _) = rp.split_at_mut(coefficients);
    let (middle, high) = (&mut middle[..coefficients], &mut high[..coefficients]);
    if n >= PARALLEL_LEN {
        let third = coefficients.div_ceil(3);
        let (l1, l23) = low.split_at_mut(third.min(coefficients));
        let (m1, m23) = middle.split_at_mut(third.min(coefficients));
        let (h1, h23) = high.split_at_mut(third.min(coefficients));
        let mid = third.min(l23.len());
        let (l2, l3) = l23.split_at_mut(mid);
        let (m2, m3) = m23.split_at_mut(mid);
        let (h2, h3) = h23.split_at_mut(mid);
        threads::join(
            || coefficients_from::<true>(0, residues, l1, m1, h1),
            || {
                threads::join(
                    || coefficients_from::<true>(third, residues, l2, m2, h2),
                    || coefficients_from::<true>(2 * third, residues, l3, m3, h3),
                )
            },
        );
    } else {
        coefficients_from::<true>(0, residues, low, middle, high);
    }
    rp[coefficients] = 0;
    rp[coefficients + 1] = crate::asm::add_n_in(&mut rp[1..=coefficients], middle);
    let carry = crate::asm::add_n_in(&mut rp[2..], high);
    debug_assert_eq!(
        carry, 0,
        "garner_signed: the coefficients outgrew their limbs"
    );
}

/// Writes to `rp` the sum of the coefficients of a product at their places, from the
/// backward transforms of its three primes, of `N` points each: coefficient `i` is at
/// `-i mod N`, below `2p`. They are the `rp.len() - 1` coefficients of its convolution, and
/// their sum the product, when they fit the points; otherwise they are the `N` of its
/// cyclic convolution ([`unwrap_limbs`]). `middle` and `high`, of `N` limbs each, are
/// scratch.
///
/// Each coefficient, of three limbs, goes to limbs `i`, `i + 1` and `i + 2`: the first
/// limbs into `rp`, the second and third into `middle` and `high`, which then add into
/// `rp` shifted by one and two limbs. Without a carry from one coefficient to the next,
/// the processor works on several at once; and from [`PARALLEL_LEN`] points on, the
/// coefficients split in three parts for the threads.
fn garner(rp: &mut [u64], residues: [&[u64]; 3], middle: &mut [u64], high: &mut [u64]) {
    let n = residues[0].len();
    let coefficients = n.min(rp.len() - 1);
    let (low, top) = rp.split_at_mut(coefficients);
    let (middle, high) = (&mut middle[..coefficients], &mut high[..coefficients]);
    if n >= PARALLEL_LEN {
        let third = coefficients.div_ceil(3);
        let (l1, l23) = low.split_at_mut(third);
        let (m1, m23) = middle.split_at_mut(third);
        let (h1, h23) = high.split_at_mut(third);
        let (l2, l3) = l23.split_at_mut(third);
        let (m2, m3) = m23.split_at_mut(third);
        let (h2, h3) = h23.split_at_mut(third);
        threads::join(
            || coefficients_from::<false>(0, residues, l1, m1, h1),
            || {
                threads::join(
                    || coefficients_from::<false>(third, residues, l2, m2, h2),
                    || coefficients_from::<false>(2 * third, residues, l3, m3, h3),
                )
            },
        );
    } else {
        coefficients_from::<false>(0, residues, low, middle, high);
    }
    top.fill(0);
    // The sum of `N` coefficients of less than three limbs, as the product, ends at limb
    // `N + 1`; without wrapping, the last coefficient is a product of two limbs, and the
    // product ends one limb before.
    let end = rp.len().min(coefficients + 2);
    let carry = crate::asm::add_n_in(&mut rp[1..=coefficients], middle);
    if let Some(limb) = rp.get_mut(coefficients + 1) {
        *limb = carry;
    } else {
        debug_assert_eq!(carry, 0, "garner: the product outgrew its limbs");
        debug_assert_eq!(high[coefficients - 1], 0);
    }
    let carry = crate::asm::add_n_in(&mut rp[2..end], &high[..end - 2]);
    debug_assert_eq!(carry, 0, "garner: the product outgrew its limbs");
}

/// How many coefficients [`coefficients_from`] interleaves.
const WAYS: usize = 4;

/// The three limbs of the coefficients from `first` on, one per limb of `low`, into
/// `low`, `middle` and `high`; with `SIGNED`, of the coefficients plus [`BIAS`].
///
/// The steps of one coefficient wait on each other, some 45 cycles end to end, and the
/// processor sees about two coefficients ahead: the loop takes [`WAYS`] at a time, step
/// by step, so that their chains of products run side by side.
fn coefficients_from<const SIGNED: bool>(
    first: usize,
    residues: [&[u64]; 3],
    low: &mut [u64],
    middle: &mut [u64],
    high: &mut [u64],
) {
    let n = residues[0].len();
    // Coefficient `i` is at `-i mod N`.
    let at = |i: usize| n.wrapping_sub(i) & (n - 1);
    let whole = low.len() - low.len() % WAYS;
    let (low, low_rest) = low.split_at_mut(whole);
    let (middle, middle_rest) = middle.split_at_mut(whole);
    let (high, high_rest) = high.split_at_mut(whole);
    let blocks = low
        .chunks_exact_mut(WAYS)
        .zip(middle.chunks_exact_mut(WAYS))
        .zip(high.chunks_exact_mut(WAYS));
    for (block, ((l, m), h)) in (first..).step_by(WAYS).zip(blocks) {
        let c = coefficients::<WAYS, SIGNED>(
            core::array::from_fn::<_, WAYS, _>(|w| at(block + w)),
            residues,
        );
        for (w, limbs) in c.iter().enumerate() {
            [l[w], m[w], h[w]] = *limbs;
        }
    }
    let rest = low_rest
        .iter_mut()
        .zip(middle_rest.iter_mut().zip(high_rest));
    for (i, (l, (m, h))) in (first + whole..).zip(rest) {
        [[*l, *m, *h]] = coefficients::<1, SIGNED>([at(i)], residues);
    }
}

/// The three limbs of the coefficients at points `j` of the residues, side by side; with
/// `SIGNED`, of the coefficients plus [`BIAS`], which the residues take first.
#[inline(always)]
fn coefficients<const W: usize, const SIGNED: bool>(
    j: [usize; W],
    residues: [&[u64]; 3],
) -> [[u64; 3]; W] {
    const LIMB: u128 = u64::MAX as u128;
    let [q1, q2, q3] = PRIMES;
    let mut r1 = j.map(|j| q1.reduce(residues[0][j]));
    let mut r2 = j.map(|j| q2.reduce(residues[1][j]));
    let mut r3 = j.map(|j| q3.reduce(residues[2][j]));
    if SIGNED {
        r1 = r1.map(|r| q1.reduce(r + BIAS[0]));
        r2 = r2.map(|r| q2.reduce(r + BIAS[1]));
        r3 = r3.map(|r| q3.reduce(r + BIAS[2]));
    }
    // y2 = (r2 - r1) / p1 mod p2, with r1 < p1 < p2.
    let y2: [u64; W] = core::array::from_fn(|w| {
        q2.reduce(q2.mul_shoup(r2[w] + P2 - r1[w], P1_INV_P2, P1_INV_P2_SHOUP))
    });
    // (r1 + p1 y2) mod p3, from a sum below 2 p3 + p1 < 3 p3.
    let u: [u64; W] = core::array::from_fn(|w| {
        let u = q3.mul_shoup(y2[w], P1, P1_SHOUP_P3) + r1[w];
        q3.reduce(q3.reduce_twice(u))
    });
    // y3 = (r3 - r1 - p1 y2) / (p1 p2) mod p3.
    let y3: [u64; W] = core::array::from_fn(|w| {
        q3.reduce(q3.mul_shoup(r3[w] + P3 - u[w], P12_INV_P3, P12_INV_P3_SHOUP))
    });
    // c = r1 + p1 y2 + p1 p2 y3, below 2^183: three limbs.
    core::array::from_fn(|w| {
        let first_two = u128::from(r1[w]) + u128::from(P1) * u128::from(y2[w]);
        let m0 = u128::from(P12_LOW) * u128::from(y3[w]);
        let m1 = u128::from(P12_HIGH) * u128::from(y3[w]);
        let s0 = (first_two & LIMB) + (m0 & LIMB);
        let s1 = (first_two >> 64) + (m0 >> 64) + (m1 & LIMB) + (s0 >> 64);
        [s0 as u64, s1 as u64, ((m1 >> 64) + (s1 >> 64)) as u64]
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    /// SplitMix64, for reproducible limbs.
    struct SplitMix64(u64);

    impl SplitMix64 {
        fn next(&mut self) -> u64 {
            self.0 = self.0.wrapping_add(0x9e37_79b9_7f4a_7c15);
            let mut z = self.0;
            z = (z ^ (z >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
            z = (z ^ (z >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
            z ^ (z >> 31)
        }

        fn limbs(&mut self, n: usize) -> Vec<u64> {
            (0..n).map(|_| self.next()).collect()
        }
    }

    /// The product by rows of the scalar mirror of `asm`.
    fn schoolbook(ap: &[u64], bp: &[u64]) -> Vec<u64> {
        let mut rp = vec![0; ap.len() + bp.len()];
        crate::asm::scalar::mul_basecase(&mut rp, ap, bp);
        rp
    }

    /// `ap bp` by transforms of `n` points, into a result that starts with garbage, with a
    /// guard limb after the scratch.
    fn by_points(ap: &[u64], bp: &[u64], n: usize) -> Vec<u64> {
        let mut rp = vec![0x5a5a; ap.len() + bp.len()];
        let e = wrapped(rp.len(), n);
        let len = 9 * n + low_scratch_len(e, crate::mul::mul_scratch_len);
        let mut scratch = vec![0xbeef; len + 1];
        mul(&mut rp, ap, bp, n, &mut scratch[..len]);
        assert_eq!(scratch[len], 0xbeef, "a write past the scratch");
        rp
    }

    /// `ap^2` by transforms of `n` points, as [`by_points`].
    fn square_by_points(ap: &[u64], n: usize) -> Vec<u64> {
        let mut rp = vec![0x5a5a; 2 * ap.len()];
        let e = wrapped(rp.len(), n);
        let len = 6 * n + low_scratch_len(e, |e, _| crate::mul::sqr_scratch_len(e));
        let mut scratch = vec![0xbeef; len + 1];
        sqr(&mut rp, ap, n, &mut scratch[..len]);
        assert_eq!(scratch[len], 0xbeef, "a write past the scratch");
        rp
    }

    /// `ap bp` by transforms that hold its convolution.
    fn by_transforms(ap: &[u64], bp: &[u64]) -> Vec<u64> {
        by_points(ap, bp, transform_len(ap.len() + bp.len()))
    }

    /// `ap^2` by transforms that hold its convolution.
    fn square_by_transforms(ap: &[u64]) -> Vec<u64> {
        square_by_points(ap, transform_len(2 * ap.len()))
    }

    /// Whether `n` is prime: Miller and Rabin's test with the first twelve primes as
    /// bases, which decides every `n` below `2^64`.
    fn is_prime(n: u64) -> bool {
        const BASES: [u64; 12] = [2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37];
        if n < 2 {
            return false;
        }
        for b in BASES {
            if n % b == 0 {
                return n == b;
            }
        }
        let (d, s) = (
            (n - 1) >> (n - 1).trailing_zeros(),
            (n - 1).trailing_zeros(),
        );
        'bases: for b in BASES {
            let mut x = pow_mod(b, d, n);
            if x == 1 || x == n - 1 {
                continue;
            }
            for _ in 1..s {
                x = mul_mod(x, x, n);
                if x == n - 1 {
                    continue 'bases;
                }
            }
            return false;
        }
        true
    }

    #[test]
    fn the_crossings_lie_in_their_bands() {
        // The sums of a band of `N` points without threads. With fewer limbs that wrap than by
        // default, a crossing may lie past its band, which then stays with Toom-3.
        for (band, from) in CROSSINGS.iter().enumerate() {
            let n = MIN_POINTS << band;
            let (first, last) = (most_limbs(n / 2, false) + 1, most_limbs(n, false));
            for sum in from {
                assert!(
                    (first..=last).contains(sum) || WRAP < 4 && *sum > last,
                    "{sum} at N = {n}"
                );
            }
            assert_eq!((points(first, false), points(last, false)), (n, n));
        }
        const { assert!(PARALLEL_LEN >= MIN_POINTS) };
        for square in [false, true] {
            let first = FIRST_SUM[usize::from(square)];
            assert!(points(first, false) >= MIN_POINTS && points(first, true) >= MIN_POINTS);
            for width in [1, THREADS] {
                assert_eq!(points_for(first - 1, square, || width), None, "{first}");
                assert_eq!(points_for(1 << 16, square, || width), Some(1 << 16));
            }
        }
    }

    #[test]
    fn a_quarter_of_the_points_wraps() {
        // At each power of 2: the convolution fits up to `N + 1` limbs, and up to a quarter of
        // `N` beyond it wraps; an eighth, where twice the points would run on threads and `N`
        // do not. Below `MIN_POINTS` nothing wraps.
        for n in (4..18).map(|k| 1usize << k) {
            for threaded in [false, true] {
                // In parts of a thirty-second of the points.
                let most = match (n < MIN_POINTS, threaded && n < PARALLEL_LEN) {
                    (true, _) => 0,
                    (false, true) => WRAP,
                    (false, false) => 2 * WRAP,
                };
                for over in [0, 1, 2, 3, n / 8, n / 8 + 1, n / 4, n / 4 + 1, n / 2] {
                    let fits = over <= 1 || 32 * over <= n * most;
                    let expected = if fits { n } else { 2 * n };
                    assert_eq!(points(n + over, threaded), expected, "{n} + {over}");
                }
            }
            assert_eq!((wrapped(n, n), wrapped(n + 1, n)), (0, 0));
            assert_eq!((wrapped(n + 2, n), wrapped(2 * n, n)), (2, n));
        }
    }

    #[test]
    fn the_points_follow_the_table_and_the_threads() {
        // Each crossing, and the sum below it, for one thread. With three threads the
        // table serves the transforms that run on one, and the longer ones are always faster.
        // Both widths are checked on any machine, whatever pool, if any, is lent.
        for (band, from) in CROSSINGS.iter().enumerate() {
            let n = MIN_POINTS << band;
            for (square, &sum) in [false, true].into_iter().zip(from) {
                let below = points_for(sum - 1, square, || 1);
                assert!(below.is_none_or(|points| points < n), "{sum}");
                if sum <= most_limbs(n, false) {
                    assert_eq!(points_for(sum, square, || 1), Some(n), "{sum}");
                } else {
                    assert_eq!(points_for(most_limbs(n, false), square, || 1), None, "{n}");
                }
            }
        }
        let past = MIN_POINTS << CROSSINGS.len();
        for square in [false, true] {
            let first = most_limbs(past / 2, false) + 1;
            assert_eq!(points_for(first, square, || 1), Some(past));
            let first = most_limbs(PARALLEL_LEN / 2, true) + 1;
            assert_eq!(points_for(first, square, || THREADS), Some(PARALLEL_LEN));
            let first = CROSSINGS[0][usize::from(square)];
            if first <= most_limbs(MIN_POINTS, true) {
                assert_eq!(points_for(first, square, || THREADS), Some(MIN_POINTS));
            }
        }
    }

    #[test]
    fn the_scratch_holds_either_number_of_points() {
        // The threads may lend themselves between the scratch and the product.
        let sums = (11..17).flat_map(|k| {
            let n = 1usize << k;
            [
                0,
                1,
                2,
                3,
                n / 16,
                n / 8,
                n / 8 + 1,
                n / 4,
                n / 4 + 1,
                n / 2,
            ]
            .map(|over| n + over)
        });
        for sum in sums {
            let (an, bn) = (sum.div_ceil(2), sum / 2);
            for threaded in [false, true] {
                let n = points(sum, threaded);
                let e = wrapped(sum, n);
                let need = 9 * n + low_scratch_len(e, crate::mul::mul_scratch_len);
                assert!(need <= mul_scratch_len(an, bn), "{sum} limbs");
                let n = points(2 * bn, threaded);
                let e = wrapped(2 * bn, n);
                let need = 6 * n + low_scratch_len(e, |e, _| crate::mul::sqr_scratch_len(e));
                assert!(need <= sqr_scratch_len(bn), "{bn} squared");
            }
        }
    }

    #[test]
    fn the_primes_and_their_constants_hold() {
        let mut bits = 0;
        for q in PRIMES {
            assert!(is_prime(q.p) && q.p < 1 << 62, "{}", q.p);
            assert_eq!((q.p - 1).trailing_zeros(), q.two_adicity);
            assert!(q.two_adicity >= 50 && (q.p - 1) % 3 == 0);
            assert_eq!(q.p.wrapping_mul(q.p_inv), 1);
            let r = ((1u128 << 64) % u128::from(q.p)) as u64;
            assert_eq!(q.r2, mul_mod(r, r, q.p));
            assert_eq!(q.one, ((1u128 << 64) / u128::from(q.p)) as u64);
            // The root has order exactly 2^k.
            assert_eq!(pow_mod(q.root, 1 << (q.two_adicity - 1), q.p), q.p - 1);
            bits += 64 - q.p.leading_zeros() - 1;
        }
        const { assert!(P1 < P2 && P2 < P3) };
        // Each prime exceeds 2^(bits - 1): their product exceeds 2^182, and the bound on
        // the coefficients, 2^154, with room.
        assert!(bits >= 182, "{bits}");
        assert_eq!(mul_mod(P1_INV_P2, P1, P2), 1);
        assert_eq!(mul_mod(P12_INV_P3, mul_mod(P1, P2 % P3, P3), P3), 1);
        assert_eq!(
            u128::from(P12_HIGH) << 64 | u128::from(P12_LOW),
            u128::from(P1) * u128::from(P2)
        );
    }

    #[test]
    fn the_tables_hold_roots_and_their_factors() {
        for q in PRIMES {
            for log in [1, 2, 3, 6, 11] {
                let n = 1usize << log;
                let mut table = vec![0; n];
                q.roots(&mut table);
                let w = pow_mod(q.root, 1 << (q.two_adicity - log), q.p);
                assert_eq!(pow_mod(w, (n / 2) as u64, q.p), q.p - 1, "order {n}");
                for i in 0..n / 2 {
                    let rev = if log == 1 {
                        0
                    } else {
                        i.reverse_bits() >> (usize::BITS - (log - 1))
                    };
                    assert_eq!(table[2 * i], pow_mod(w, rev as u64, q.p), "root {i} of {n}");
                    assert_eq!(table[2 * i + 1], shoup(table[2 * i], q.p), "factor {i}");
                }
                // The table of `n` points begins that of `2n`.
                let mut longer = vec![0; 2 * n];
                q.roots(&mut longer);
                assert_eq!(longer[..n], table[..], "prefix {n}");
            }
        }
    }

    #[test]
    fn shoup_and_montgomery_products_reduce_as_asked() {
        let mut rng = SplitMix64(0x299);
        for q in PRIMES {
            for _ in 0..if cfg!(miri) { 20 } else { 20_000 } {
                let (x, w) = (rng.next(), rng.next() % q.p);
                let t = q.mul_shoup(x, w, shoup(w, q.p));
                assert!(t < 2 * q.p);
                assert_eq!(t % q.p, mul_mod(x % q.p, w, q.p));
                let (a, b) = (rng.next() % (2 * q.p), rng.next() % (2 * q.p));
                let m = q.mont_mul(a, b);
                assert!(m < q.p);
                assert_eq!(mul_mod(m, ((1u128 << 64) % u128::from(q.p)) as u64, q.p), {
                    mul_mod(a % q.p, b % q.p, q.p)
                });
            }
        }
    }

    #[test]
    fn products_match_the_schoolbook_at_every_small_length() {
        let mut rng = SplitMix64(0x2991);
        let top = if cfg!(miri) { 6 } else { 40 };
        for an in 1..=top {
            let a = rng.limbs(an);
            for bn in 1..=an {
                let b = rng.limbs(bn);
                assert_eq!(by_transforms(&a, &b), schoolbook(&a, &b), "{an} by {bn}");
                assert_eq!(by_transforms(&b, &a), schoolbook(&a, &b), "{bn} by {an}");
            }
            assert_eq!(square_by_transforms(&a), schoolbook(&a, &a), "{an} squared");
        }
    }

    #[test]
    fn products_match_the_schoolbook_across_the_leaves() {
        // Transforms of more than LEAF_LEN points split their blocks before the levels run
        // in cache: 1,025 limbs by 1,024 is just above 2^11 points, 3,000 by 3,000 just
        // below 2^13. Under Miri, 40 by 30 takes 128 points, past its leaves of 16.
        let mut rng = SplitMix64(0x2992);
        let shapes: &[(usize, usize)] = if cfg!(miri) {
            &[(40, 30)]
        } else {
            &[
                (520, 520),
                (1_025, 1_024),
                (2_000, 100),
                (3_000, 3_000),
                (4_097, 4_096),
            ]
        };
        for &(an, bn) in shapes {
            let (a, b) = (rng.limbs(an), rng.limbs(bn));
            assert_eq!(by_transforms(&a, &b), schoolbook(&a, &b), "{an} by {bn}");
            assert_eq!(square_by_transforms(&a), schoolbook(&a, &a), "{an} squared");
        }
    }

    /// Operands of `n` limbs: random, all ones, which give the largest coefficients, a
    /// single bit at the top, and zeros below random limbs, whose products have low limbs
    /// at zero.
    fn operands(rng: &mut SplitMix64, n: usize) -> [Vec<u64>; 4] {
        let mut top = vec![0; n];
        top[n - 1] = 1 << 63;
        let mut high = rng.limbs(n);
        high[..n / 2].fill(0);
        [rng.limbs(n), vec![u64::MAX; n], top, high]
    }

    #[test]
    fn products_that_wrap_match_the_schoolbook() {
        // Every shape whose limbs wrap around the points, one limb of the product past its
        // convolution to all of them, and the operands from a limb more than the points leave
        // to as many as the points.
        let mut rng = SplitMix64(0x2994);
        let lengths: &[usize] = if cfg!(miri) { &[2, 4] } else { &[2, 4, 8, 16] };
        for &n in lengths {
            for an in 1..=n {
                for bn in (n + 2).saturating_sub(an).max(1)..=n {
                    for a in &operands(&mut rng, an) {
                        for b in &operands(&mut rng, bn) {
                            let expected = schoolbook(a, b);
                            assert_eq!(by_points(a, b, n), expected, "{a:x?} by {b:x?}, {n}");
                        }
                    }
                }
                if 2 * an > n + 1 {
                    for a in &operands(&mut rng, an) {
                        assert_eq!(square_by_points(a, n), schoolbook(a, a), "{a:x?}, {n}");
                    }
                }
            }
        }
    }

    #[test]
    fn long_products_that_wrap_match_the_schoolbook() {
        // With the points that the engine chooses, from one limb that wraps to the most, below
        // and above the points that run on threads; the product of the low limbs takes each
        // method in turn.
        let shapes: &[(usize, usize, usize)] = if cfg!(miri) {
            &[(40, 30, 64)]
        } else {
            &[
                (2_049, 2_049, 4_096),
                (2_600, 2_000, 4_096),
                (2_560, 2_560, 4_096),
                (4_097, 4_097, 8_192),
                (5_120, 5_120, 8_192),
            ]
        };
        let mut rng = SplitMix64(0x2995);
        for &(an, bn, n) in shapes {
            if !cfg!(miri) && WRAP == 4 {
                assert_eq!(points(an + bn, false), n);
            }
            let (a, b) = (rng.limbs(an), rng.limbs(bn));
            assert_eq!(by_points(&a, &b, n), schoolbook(&a, &b), "{an} by {bn}");
            if 2 * an > n + 1 {
                assert_eq!(square_by_points(&a, n), schoolbook(&a, &a), "{an} squared");
            }
        }
    }

    #[test]
    fn all_ones_reach_the_largest_coefficients() {
        // All limbs 2^64 - 1: the middle coefficient is n (2^64 - 1)^2, the largest any
        // product of n by n limbs has.
        let lengths: &[usize] = if cfg!(miri) {
            &[1, 2, 7, 64]
        } else {
            &[1, 2, 7, 64, 255, 256, 257, 2_048, 3_001]
        };
        for &n in lengths {
            let ones = vec![u64::MAX; n];
            let expected = schoolbook(&ones, &ones);
            assert_eq!(by_transforms(&ones, &ones), expected, "{n} ones");
            assert_eq!(square_by_transforms(&ones), expected, "{n} ones squared");
            let mut top = vec![0; n];
            top[n - 1] = 1 << 63;
            assert_eq!(
                by_transforms(&ones, &top),
                schoolbook(&ones, &top),
                "{n} by top"
            );
        }
    }

    /// The limbs of the numerator of [`join`].
    fn numerator_len([n1, d1, n2, d2]: [&[u64]; 4]) -> usize {
        (n1.len() + d2.len())
            .max(n2.len() + d1.len())
            .max(d1.len() + d2.len())
            + 1
    }

    /// `(n1 d2 + n2 d1, d1 d2)` by [`join`] with transforms of `n` points, into results that
    /// start with garbage, with a guard limb after the scratch.
    fn joined_by_points(ops: [&[u64]; 4], n: usize) -> (Vec<u64>, Vec<u64>) {
        let num_len = numerator_len(ops);
        let mut num = vec![0x5a5a; num_len];
        let mut den = vec![0xa5a5; ops[1].len() + ops[3].len()];
        let len = join_scratch_len(num_len, n);
        let mut scratch = vec![0xbeef; len + 1];
        join(&mut num, &mut den, ops, n, &mut scratch[..len], false);
        assert_eq!(scratch[len], 0xbeef, "a write past the scratch");
        (num, den)
    }

    /// The same by transforms that hold both convolutions.
    fn joined(ops: [&[u64]; 4]) -> (Vec<u64>, Vec<u64>) {
        joined_by_points(ops, transform_len(numerator_len(ops)))
    }

    /// The same by rows: the two products of the numerator summed, and the third.
    fn joined_by_rows([n1, d1, n2, d2]: [&[u64]; 4]) -> (Vec<u64>, Vec<u64>) {
        let den = schoolbook(d1, d2);
        let num_len = (n1.len() + d2.len())
            .max(n2.len() + d1.len())
            .max(den.len())
            + 1;
        let mut num = vec![0; num_len];
        for product in [schoolbook(n1, d2), schoolbook(n2, d1)] {
            let mut carry = 0u128;
            for (i, limb) in num.iter_mut().enumerate() {
                let sum =
                    u128::from(*limb) + u128::from(product.get(i).copied().unwrap_or(0)) + carry;
                *limb = sum as u64;
                carry = sum >> 64;
            }
            assert_eq!(carry, 0);
        }
        (num, den)
    }

    #[test]
    fn joins_match_the_products_by_rows() {
        // Every operand longest in turn, the numerator past the denominator and short of
        // it, and lengths across the leaves (1,024 points), the threads (8,192 points) and
        // the edge where the numerator fills its transform: 4,096 + 4,096 + 1 limbs take
        // 8,192 points for 8,192 coefficients, the last of them zero.
        let mut rng = SplitMix64(0x2993);
        let shapes: &[[usize; 4]] = if cfg!(miri) {
            &[[1, 1, 1, 1], [5, 4, 3, 6], [2, 10, 3, 12], [20, 17, 9, 30]]
        } else {
            &[
                [1, 1, 1, 1],
                [5, 4, 3, 6],
                [2, 10, 3, 12],
                [10, 3, 2, 8],
                [20, 17, 9, 30],
                [40, 40, 40, 40],
                [520, 520, 519, 521],
                [1_500, 1_501, 1_499, 1_500],
                [3_000, 2_990, 3_001, 2_999],
                [4_096, 4_096, 4_096, 4_096],
                [4_097, 4_095, 4_096, 4_096],
            ]
        };
        for &[a, b, c, d] in shapes {
            let ops = [rng.limbs(a), rng.limbs(b), rng.limbs(c), rng.limbs(d)];
            let ops = [&ops[0][..], &ops[1], &ops[2], &ops[3]];
            assert_eq!(joined(ops), joined_by_rows(ops), "{a}, {b}, {c}, {d} limbs");
        }
        // All limbs 2^64 - 1: the top coefficient of the numerator is 2 (2^64 - 1)^2, of
        // three limbs, and the numerator carries into its last limb.
        let lengths: &[usize] = if cfg!(miri) {
            &[1, 2, 7]
        } else {
            &[1, 2, 7, 64, 255, 256, 257, 2_048, 4_096]
        };
        for &n in lengths {
            let ones = vec![u64::MAX; n];
            let ops = [&ones[..], &ones, &ones, &ones];
            let (num, den) = joined(ops);
            assert_eq!(
                (&num, &den),
                (&joined_by_rows(ops).0, &joined_by_rows(ops).1),
                "{n} ones"
            );
            assert_ne!(
                num[num.len() - 1],
                0,
                "{n} ones: the numerator fills its limbs"
            );
        }
    }

    #[test]
    fn joins_that_wrap_match_the_products_by_rows() {
        // The limbs of the numerator alone past the points, and those of both results, from
        // two to as many as the points, with operands shorter than the limbs that wrap. The
        // long ones take the points that the engine chooses.
        let mut rng = SplitMix64(0x2996);
        let shapes: &[([usize; 4], usize)] = if cfg!(miri) {
            &[([2, 3, 2, 1], 4), ([5, 5, 3, 5], 8), ([7, 8, 7, 7], 8)]
        } else {
            &[
                ([2, 3, 2, 1], 4),
                ([4, 2, 1, 3], 4),
                ([5, 4, 3, 5], 8),
                ([5, 5, 3, 5], 8),
                ([8, 2, 7, 7], 8),
                ([7, 8, 7, 7], 8),
                ([33, 32, 31, 33], 64),
                ([2_050, 2_049, 2_048, 2_050], 4_096),
                ([2_559, 2_560, 2_558, 2_559], 4_096),
                ([4_100, 4_097, 4_098, 4_099], 8_192),
                ([5_100, 5_120, 5_119, 5_110], 8_192),
            ]
        };
        for &(lens, n) in shapes {
            for ones in [false, true] {
                let ops = lens.map(|len| {
                    if ones {
                        vec![u64::MAX; len]
                    } else {
                        rng.limbs(len)
                    }
                });
                let ops = [&ops[0][..], &ops[1], &ops[2], &ops[3]];
                assert!(wrapped(numerator_len(ops), n) > 0);
                assert_eq!(
                    joined_by_points(ops, n),
                    joined_by_rows(ops),
                    "{lens:?} limbs by {n} points"
                );
            }
        }
    }

    /// The residues that [`garner`] reads for the coefficients `c`, of three limbs each,
    /// in a transform of `n` points.
    fn residues_of(c: &[[u64; 3]], n: usize) -> [Vec<u64>; 3] {
        PRIMES.map(|q| {
            // c_i mod p, at -i mod N, below 2p as the backward transform leaves it: plus p
            // at the odd i.
            let mut out = vec![0; n];
            for (i, limbs) in c.iter().enumerate() {
                let two_64 = ((1u128 << 64) % u128::from(q.p)) as u64;
                let mut residue = 0;
                for &limb in limbs.iter().rev() {
                    residue = (mul_mod(residue, two_64, q.p) + limb % q.p) % q.p;
                }
                out[if i == 0 { 0 } else { n - i }] = residue + (i as u64 % 2) * q.p;
            }
            out
        })
    }

    /// Checks the sum of the coefficients `c` that [`garner`] writes, from transforms of `n`
    /// points and into `len` limbs, against the same sum limb by limb.
    fn check_garner(c: &[[u64; 3]], n: usize, len: usize) {
        let residues = residues_of(c, n);
        let residues = [&residues[0][..], &residues[1][..], &residues[2][..]];
        // `garner` clears the limbs past its coefficients.
        let mut rp = vec![u64::MAX; len];
        let (mut middle, mut high) = (vec![0; n], vec![0; n]);
        garner(&mut rp, residues, &mut middle, &mut high);
        let mut expected = vec![0u64; c.len().max(len) + 3];
        for (i, limbs) in c.iter().enumerate() {
            let mut carry = 0u128;
            for (k, &limb) in limbs.iter().enumerate() {
                let s = u128::from(expected[i + k]) + u128::from(limb) + carry;
                expected[i + k] = s as u64;
                carry = s >> 64;
            }
            let mut k = i + 3;
            while carry != 0 {
                let s = u128::from(expected[k]) + carry;
                expected[k] = s as u64;
                carry = s >> 64;
                k += 1;
            }
        }
        assert!(expected[len..].iter().all(|&limb| limb == 0));
        assert_eq!(rp, expected[..len]);
    }

    #[test]
    fn garner_rebuilds_coefficients_up_to_the_bound() {
        // The largest coefficient below MAX_BITS, 2^26 (2^64 - 1)^2, then 2^154 - 1, then
        // random values below that bound; their sum with carries, against u128 limbs.
        let max = {
            // (2^64 - 1)^2 = 2^128 - 2^65 + 1, times 2^26.
            let square = u128::MAX - (1u128 << 65) + 2;
            let low = (square << 26) as u64;
            let mid = (square >> 38) as u64;
            let high = (square >> 102) as u64;
            [low, mid, high]
        };
        let mut rng = SplitMix64(0x2993);
        let mut c = vec![max, [u64::MAX, u64::MAX, (1 << 26) - 1]];
        for _ in 0..30 {
            c.push([rng.next(), rng.next(), rng.next() >> 38]);
        }
        // Two zero coefficients last, as in a product, for the carries of the others.
        c.extend([[0; 3]; 2]);
        check_garner(&c, 64, c.len() + 1);
        // As many coefficients as points, as in a product that wraps: the last one reaches two
        // limbs past them, and when its second limb is full the carry of the others goes to
        // the third.
        for last in [[1, 2, 3], [u64::MAX, u64::MAX, 7]] {
            c.truncate(32);
            c.resize(63, [u64::MAX, u64::MAX, 5]);
            c.push(last);
            check_garner(&c, 64, 66);
            check_garner(&c, 64, 80);
        }
    }

    /// `v` without its zero top limbs.
    fn trimmed(mut v: Vec<u64>) -> Vec<u64> {
        while v.last() == Some(&0) {
            v.pop();
        }
        v
    }

    /// `(-1)^n1 p1 + (-1)^n2 p2`, as a sign and a magnitude without zero top limbs; zero is
    /// never negative.
    fn signed_sum(p1: &[u64], n1: bool, p2: &[u64], n2: bool) -> (bool, Vec<u64>) {
        let len = p1.len().max(p2.len()) + 1;
        let pad = |v: &[u64]| {
            let mut w = v.to_vec();
            w.resize(len, 0);
            w
        };
        let (a, b) = (pad(p1), pad(p2));
        let mut r = vec![0; len];
        if n1 == n2 {
            let mut carry = 0u128;
            for i in 0..len {
                let t = u128::from(a[i]) + u128::from(b[i]) + carry;
                r[i] = t as u64;
                carry = t >> 64;
            }
            let r = trimmed(r);
            return (n1 && !r.is_empty(), r);
        }
        let less = a.iter().rev().cmp(b.iter().rev()) == core::cmp::Ordering::Less;
        let (big, small, negative) = if less { (&b, &a, n2) } else { (&a, &b, n1) };
        let mut borrow = 0u64;
        for i in 0..len {
            let (d, o1) = big[i].overflowing_sub(small[i]);
            let (d, o2) = d.overflowing_sub(borrow);
            r[i] = d;
            borrow = u64::from(o1 | o2);
        }
        let r = trimmed(r);
        (negative && !r.is_empty(), r)
    }

    /// The product of magnitudes by rows, without zero top limbs.
    fn product(x: &[u64], y: &[u64]) -> Vec<u64> {
        if x.is_empty() || y.is_empty() {
            return Vec::new();
        }
        trimmed(schoolbook(x, y))
    }

    type Signed = (bool, Vec<u64>);

    /// The images of the vectors under the matrix, by [`mat2_prepare`] and [`mat2_vector`],
    /// with a guard limb after the scratch.
    fn applied(
        entries: [&[u64]; 4],
        negative: [bool; 4],
        vectors: &[([&[u64]; 2], [bool; 2])],
    ) -> Vec<[Signed; 2]> {
        let a = entries.iter().map(|e| e.len()).max().unwrap_or(0).max(1);
        let lens: Vec<usize> = vectors
            .iter()
            .map(|(v, _)| v[0].len().max(v[1].len()))
            .collect();
        let n = mat2_len(a, &lens);
        let len = mat2_scratch_len(n);
        let mut scratch = vec![0xbeef; len + 1];
        mat2_prepare(&mut scratch[..len], n, entries, negative, false);
        let out = vectors
            .iter()
            .map(|&([x, y], negate)| {
                let l = x.len().max(y.len()) + a + 3;
                let (mut r1, mut r2) = (vec![0; l], vec![0; l]);
                let [s1, s2] = mat2_vector(
                    &mut scratch[..len],
                    n,
                    a,
                    [x, y],
                    negate,
                    [&mut r1, &mut r2],
                    false,
                );
                [(s1, trimmed(r1)), (s2, trimmed(r2))]
            })
            .collect();
        assert_eq!(scratch[len], 0xbeef, "a write past the scratch");
        out
    }

    /// The same images, by products by rows.
    fn applied_by_rows(
        entries: [&[u64]; 4],
        negative: [bool; 4],
        vectors: &[([&[u64]; 2], [bool; 2])],
    ) -> Vec<[Signed; 2]> {
        vectors
            .iter()
            .map(|&([x, y], [nx, ny])| {
                let row = |e0: usize, e1: usize| {
                    signed_sum(
                        &product(entries[e0], x),
                        negative[e0] != nx,
                        &product(entries[e1], y),
                        negative[e1] != ny,
                    )
                };
                [row(0, 1), row(2, 3)]
            })
            .collect()
    }

    #[test]
    fn matrices_match_the_products_by_rows() {
        // Entries of one length and of several, empty ones, vectors shorter than a block,
        // of one block and of many, components of different lengths and empty ones, and
        // every sign; the last shapes cross the threads (8,192 points). Past 1,000 limbs, four
        // patterns of signs, which set and clear each one, keep the products by rows short.
        let mut rng = SplitMix64(0x349);
        let shapes: &[([usize; 4], [usize; 2])] = if cfg!(miri) {
            &[
                ([1, 1, 1, 1], [1, 1]),
                ([3, 2, 0, 3], [7, 5]),
                ([2, 2, 2, 2], [0, 9]),
            ]
        } else {
            &[
                ([1, 1, 1, 1], [1, 1]),
                ([3, 2, 0, 3], [7, 5]),
                ([2, 2, 2, 2], [0, 9]),
                ([5, 5, 5, 5], [5, 5]),
                ([40, 39, 38, 40], [160, 150]),
                ([64, 64, 64, 64], [1_000, 999]),
                ([100, 0, 0, 100], [37, 512]),
                ([129, 128, 127, 129], [2_000, 1_998]),
                ([700, 699, 698, 700], [2_801, 2_800]),
                ([1_500, 1_500, 1_499, 1_498], [1_499, 1_500]),
                ([2_100, 2_100, 2_099, 2_098], [2_100, 2_099]),
                ([2_100, 2_099, 2_100, 2_098], [6_200, 6_199]),
            ]
        };
        for &(lens, [lx, ly]) in shapes {
            let entries = lens.map(|l| rng.limbs(l));
            let entries = [&entries[0][..], &entries[1], &entries[2], &entries[3]];
            let (x, y) = (rng.limbs(lx), rng.limbs(ly));
            let patterns: Vec<u32> = if lx > 1_000 {
                vec![0b00_0000, 0b11_1111, 0b10_1010, 0b01_0101]
            } else {
                (0..64).collect()
            };
            for signs in patterns {
                let negative = [0, 1, 2, 3].map(|i| signs >> i & 1 == 1);
                let negate = [signs >> 4 & 1 == 1, signs >> 5 & 1 == 1];
                let vectors = [([&x[..], &y[..]], negate)];
                assert_eq!(
                    applied(entries, negative, &vectors),
                    applied_by_rows(entries, negative, &vectors),
                    "{lens:?}, {lx}, {ly}, signs {signs:06b}"
                );
            }
        }
    }

    #[test]
    fn matrices_reach_the_largest_coefficients() {
        // All limbs 2^64 - 1, with signs that make every coefficient of a result as large
        // as it goes, and as negative; several vectors share the transforms of the entries,
        // as the certifier asks.
        let lengths: &[(usize, usize)] = if cfg!(miri) {
            &[(1, 1), (2, 5)]
        } else {
            &[(1, 1), (2, 5), (63, 64), (256, 1_100), (1_024, 4_097)]
        };
        for &(a, l) in lengths {
            let ones = vec![u64::MAX; a];
            let long = vec![u64::MAX; l];
            let short: Vec<u64> = vec![u64::MAX; l / 3 + 1];
            let entries = [&ones[..], &ones, &ones, &ones];
            for negative in [
                [false; 4],
                [true; 4],
                [false, true, true, false],
                [true, false, false, true],
            ] {
                let vectors = [
                    ([&long[..], &long[..]], [false, false]),
                    ([&long[..], &short[..]], [true, false]),
                    ([&short[..], &long[..]], [false, true]),
                ];
                assert_eq!(
                    applied(entries, negative, &vectors),
                    applied_by_rows(entries, negative, &vectors),
                    "{a}, {l}, {negative:?}"
                );
            }
        }
    }

    #[test]
    fn signed_garner_rebuilds_coefficients_of_either_sign() {
        // Coefficients at the bound, -(2^155 - 1) and 2^155 - 1, zero, and random values
        // between; their sums plus 2^155 each, with carries, against u128 limbs.
        let mut rng = SplitMix64(0x3491);
        let n = 64;
        let top = (1u64 << 27) - 1;
        let mut c: Vec<(bool, [u64; 3])> = vec![
            (true, [u64::MAX, u64::MAX, top]),
            (false, [u64::MAX, u64::MAX, top]),
            (false, [0, 0, 0]),
            (true, [1, 0, 0]),
        ];
        while c.len() < n - 1 {
            c.push((
                rng.next() & 1 == 1,
                [rng.next(), rng.next(), rng.next() & top],
            ));
        }
        let magnitudes: Vec<[u64; 3]> = c.iter().map(|&(_, m)| m).collect();
        let mut residues = residues_of(&magnitudes, n);
        for (q, r) in PRIMES.iter().zip(&mut residues) {
            for (i, &(negative, _)) in c.iter().enumerate() {
                let at = if i == 0 { 0 } else { n - i };
                if negative {
                    let v = r[at] % q.p;
                    r[at] = (q.p - v) % q.p;
                }
            }
        }
        let mut rp = vec![0; c.len() + 2];
        let (mut middle, mut high) = (vec![0; n], vec![0; n]);
        garner_signed(
            &mut rp,
            [&residues[0], &residues[1], &residues[2]],
            &mut middle,
            &mut high,
        );
        // The expected sum: each coefficient plus 2^155, a natural number of three limbs.
        let mut expected = vec![0u64; c.len() + 2];
        for (i, &(negative, m)) in c.iter().enumerate() {
            let bias = [0, 0, BIAS_LIMB];
            let value = if negative {
                let mut v = [0u64; 3];
                let mut borrow = 0;
                for k in 0..3 {
                    let (d, o1) = bias[k].overflowing_sub(m[k]);
                    let (d, o2) = d.overflowing_sub(borrow);
                    v[k] = d;
                    borrow = u64::from(o1 | o2);
                }
                assert_eq!(borrow, 0);
                v
            } else {
                let mut v = m;
                v[2] += BIAS_LIMB;
                v
            };
            let mut carry = 0u128;
            for k in 0..expected.len() - i {
                let add = if k < 3 { u128::from(value[k]) } else { 0 };
                let t = u128::from(expected[i + k]) + add + carry;
                expected[i + k] = t as u64;
                carry = t >> 64;
            }
        }
        assert_eq!(rp, expected);
    }
}
