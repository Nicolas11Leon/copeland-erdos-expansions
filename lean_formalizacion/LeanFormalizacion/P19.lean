import Mathlib

/-!
# P19 — Semiprime zeros of the Möbius–Teichmüller anti-sequence `g_b(pq) = 0`

Formalized (labels of `papers/semiprime-zeros-mobius-teichmuller/semiprime-zeros-mobius-teichmuller.tex`,
commit `b4427dc`):

* `thm:crt`, the modular core: modulo a prime `p ∤ b`, `b^{pq} ≡ 2b ⇔ b^{q-1} ≡ 2` (`crt_local`).
* `thm:obstructions` (1): `b^{q-1} ≡ 2 (mod p)` with `q` odd forces `p ≡ ±1 (mod 8)` (`qr_obstruction`);
  (3) for `b = 2`: `2^{q-1} ≡ 2 ⇔ 2^{q-2} ≡ 1`, and then `ord_p(2)` is odd (`base_two_odd_order`).
* `cor:crt-exclusion` (`crt_exclusion`).
* `thm:landau-5q`: `2^{5q} mod 5q = 32` for primes `q ≡ 1 (mod 4)`, `q ≥ 13` (`landau_lock`).
* `thm:twins`: (⇐) `ζ² + ζ + 1 = 0 ⇒ (ζ + 1)^6 = 1` in any commutative ring (`twin_sixth_root`); the key step
  of (⇒): `|z| = |z + 1| = 1 ⇒ z² + z + 1 = 0` in `ℂ` (`twin_unit_circle`).
* `thm:wief-mult` (2): for an odd prime `p ∣ b - 1`, `p^{k+1} ∣ b^{p^k} - 1`, so `f_b(p^k) = 1`
  (`cascade`).
-/

namespace Ceexp.P19

/-- **P19, Theorem `thm:crt`, local step.** For a prime `p ∤ b` and any `q`:
`b^{pq} ≡ 2b (mod p) ↔ b^{q-1} ≡ 2 (mod p)` (for `q ≥ 1`), in `ZMod p`. -/
theorem crt_local (p : ℕ) [Fact p.Prime] (b : ZMod p) (hb : b ≠ 0) (q : ℕ) (hq : 1 ≤ q) :
    b ^ (p * q) = 2 * b ↔ b ^ (q - 1) = 2 := by
  have h1 : b ^ (p * q) = b ^ q := by rw [pow_mul, ZMod.pow_card]
  have h2 : b ^ q = b ^ (q - 1) * b := by rw [← pow_succ]; congr 1; omega
  rw [h1, h2]
  constructor
  · intro h; exact mul_right_cancel₀ hb (by rw [h])
  · intro h; rw [h]

/-- **P19, Theorem `thm:obstructions` (1).** If `p` is an odd prime, `q` is odd and
`b^{q-1} ≡ 2 (mod p)`, then `p ≡ ±1 (mod 8)`. -/
theorem qr_obstruction (p : ℕ) [Fact p.Prime] (hp2 : p ≠ 2) (b : ZMod p) (q : ℕ) (hq : Odd q)
    (h : b ^ (q - 1) = 2) : p % 8 = 1 ∨ p % 8 = 7 := by
  rw [← ZMod.exists_sq_eq_two_iff hp2]
  obtain ⟨t, ht⟩ := hq
  refine ⟨b ^ t, ?_⟩
  rw [← h, show q - 1 = t + t by omega, pow_add]

/-- **P19, Theorem `thm:obstructions` (3).** For an odd prime `p`, `2^{q-1} ≡ 2 ⇔ 2^{q-2} ≡ 1`
(`q ≥ 2`), and in that case, if `q` is odd, `ord_p(2)` is odd. -/
theorem base_two_odd_order (p : ℕ) [hp : Fact p.Prime] (hp2 : p ≠ 2) (q : ℕ) (hq2 : 2 ≤ q) :
    ((2 : ZMod p) ^ (q - 1) = 2 ↔ (2 : ZMod p) ^ (q - 2) = 1) ∧
      ((2 : ZMod p) ^ (q - 2) = 1 → Odd q → Odd (orderOf (2 : ZMod p))) := by
  have h20 : (2 : ZMod p) ≠ 0 := by
    intro h
    have : ((2 : ℕ) : ZMod p) = 0 := by exact_mod_cast h
    rw [ZMod.natCast_eq_zero_iff] at this
    exact hp2 ((Nat.prime_dvd_prime_iff_eq hp.out Nat.prime_two).mp this)
  have e : (2 : ZMod p) ^ (q - 1) = 2 ^ (q - 2) * 2 := by rw [← pow_succ]; congr 1; omega
  refine ⟨?_, ?_⟩
  · rw [e]
    constructor
    · intro h; exact mul_right_cancel₀ h20 (by rw [h, one_mul])
    · intro h; rw [h, one_mul]
  · intro h hq
    have hd : orderOf (2 : ZMod p) ∣ q - 2 := orderOf_dvd_of_pow_eq_one h
    have hodd : Odd (q - 2) := by
      obtain ⟨t, ht⟩ := hq
      exact ⟨t - 1, by omega⟩
    exact Odd.of_dvd_nat hodd hd

/-- **P19, Corollary `cor:crt-exclusion`.** If `p ≥ 3` is prime, `p ∤ b` and `(p-1) ∣ (q-1)`, then
`b^{q-1} ≢ 2 (mod p)`. -/
theorem crt_exclusion (p : ℕ) [hp : Fact p.Prime] (hp3 : 3 ≤ p) (b : ZMod p) (hb : b ≠ 0) (q : ℕ)
    (hdiv : (p - 1) ∣ (q - 1)) : b ^ (q - 1) ≠ 2 := by
  obtain ⟨k, hk⟩ := hdiv
  rw [hk, pow_mul, ZMod.pow_card_sub_one_eq_one hb, one_pow]
  intro h
  have : ((1 : ℕ) : ZMod p) = ((2 : ℕ) : ZMod p) := by exact_mod_cast h
  rw [ZMod.natCast_eq_natCast_iff', Nat.mod_eq_of_lt (by omega), Nat.mod_eq_of_lt (by omega)] at this
  omega

/-- **P19, Theorem `thm:landau-5q`.** For a prime `q ≡ 1 (mod 4)` with `q ≥ 13`, `2^{5q} mod 5q = 32`
(so `g₂(5q) = 32 - 2 - 2 = 28`). -/
theorem landau_lock (q : ℕ) (hq : q.Prime) (hq4 : q % 4 = 1) (hq13 : 13 ≤ q) :
    2 ^ (5 * q) % (5 * q) = 32 := by
  have := Fact.mk hq
  have hmodq : 2 ^ (5 * q) ≡ 32 [MOD q] := by
    rw [← ZMod.natCast_eq_natCast_iff]; push_cast
    rw [mul_comm, pow_mul, ZMod.pow_card]; norm_num
  have hmod5 : 2 ^ (5 * q) ≡ 32 [MOD 5] := by
    have h4 : 5 * q % 4 = 1 := by omega
    have : 5 * q = 4 * (5 * q / 4) + 1 := by omega
    unfold Nat.ModEq
    rw [this, pow_succ, pow_mul, Nat.mul_mod, Nat.pow_mod]; norm_num
  have hcop : Nat.Coprime 5 q := (Nat.coprime_primes (by norm_num) hq).mpr (by omega)
  have h := (Nat.modEq_and_modEq_iff_modEq_mul hcop).mp ⟨hmod5, hmodq⟩
  unfold Nat.ModEq at h
  rw [h, Nat.mod_eq_of_lt (by omega)]

/-- **P19, Theorem `thm:twins` (⇐), algebraic core.** In any commutative ring, if
`ζ² + ζ + 1 = 0` then `ζ³ = 1` and `(ζ + 1)^6 = 1` (so `ζ + 1` is again a `(p-1)`-th root of unity
when `6 ∣ p - 1`). -/
theorem twin_sixth_root {R : Type*} [CommRing R] (ζ : R) (h : ζ ^ 2 + ζ + 1 = 0) :
    ζ ^ 3 = 1 ∧ (ζ + 1) ^ 6 = 1 := by
  have h3 : ζ ^ 3 = 1 := by linear_combination (ζ - 1) * h
  refine ⟨h3, ?_⟩
  have : ζ + 1 = -ζ ^ 2 := by linear_combination h
  rw [this]
  have : (-ζ ^ 2) ^ 6 = (ζ ^ 3) ^ 4 := by ring
  rw [this, h3, one_pow]

/-- **P19, Theorem `thm:twins` (⇒), key step.** If `z ∈ ℂ` satisfies `|z| = 1` and `|z + 1| = 1`,
then `z² + z + 1 = 0`. -/
theorem twin_unit_circle (z : ℂ) (h1 : ‖z‖ = 1) (h2 : ‖z + 1‖ = 1) :
    z ^ 2 + z + 1 = 0 := by
  have n1 : Complex.normSq z = 1 := by
    rw [Complex.normSq_eq_norm_sq, h1]; norm_num
  have n2 : Complex.normSq (z + 1) = 1 := by
    rw [Complex.normSq_eq_norm_sq, h2]; norm_num
  rw [Complex.normSq_apply] at n1 n2
  simp only [Complex.add_re, Complex.one_re, Complex.add_im, Complex.one_im, add_zero] at n2
  have hre : z.re = -1 / 2 := by nlinarith
  have him : z.im * z.im = 3 / 4 := by nlinarith
  apply Complex.ext
  · simp [sq, Complex.mul_re]; nlinarith
  · simp [sq, Complex.mul_im]; nlinarith

/-- **P19, Theorem `thm:wief-mult` (2).** If `p` divides `b - 1`, then `p^{k+1} ∣ b^{p^k} - 1`; hence
`b^{p^k} ≡ 1 (mod p^k)` and `f_b(p^k) = 1` for `k ≥ 1` (`p ≥ 2`). -/
theorem cascade (p b : ℕ) (hb : 1 ≤ b) (hp : (p : ℤ) ∣ (b : ℤ) - 1) (k : ℕ) (hp2 : 2 ≤ p) (hk : 1 ≤ k) :
    (p : ℤ) ^ (k + 1) ∣ (b : ℤ) ^ p ^ k - 1 ∧ b ^ p ^ k % p ^ k = 1 := by
  have h := dvd_sub_pow_of_dvd_sub hp k
  rw [one_pow] at h
  refine ⟨h, ?_⟩
  have h2 : ((p ^ k : ℕ) : ℤ) ∣ (b : ℤ) ^ p ^ k - 1 := by
    refine dvd_trans ?_ h; push_cast; exact pow_dvd_pow _ (Nat.le_succ k)
  have hm : 1 ≡ b ^ p ^ k [MOD p ^ k] := Nat.modEq_iff_dvd.mpr (by push_cast; exact h2)
  have hpk : 1 < p ^ k := Nat.one_lt_pow (by omega) (by omega)
  unfold Nat.ModEq at hm
  rw [← hm, Nat.mod_eq_of_lt hpk]

end Ceexp.P19
