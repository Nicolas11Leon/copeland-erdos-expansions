import Mathlib

/-!
# P10 — Almost-prime concatenation constants and running-LCM extinction

Formalized (labels of `papers/almost-prime-expansions-and-lcm-extinction/…extinction.tex`,
commit `b4427dc`):

* `thm:valuation`, combinatorial core: `2^{Ω(r)} ≤ r` (`two_pow_Omega_le`); a prime power `p^e`
  (`e ≤ k`) divides some `m ≤ x` with `Ω(m) = k` iff `p^e 2^{k-e} ≤ x` (`ppow_divides_iff`); and the
  monotonicity of `e ↦ p^e 2^{k-e}` that makes the set an initial segment (`threshold_mono`).
* `cor:geom-defect`, the polynomial identity behind the vanishing `O(b^{-1})` term (`geom_defect`).
* `prop:trough` (3), the ratio bound `(1 - 1/k)^{k-1} ≤ 1/2` (`trough_ratio`).
-/

namespace Ceexp.P10

open ArithmeticFunction
open scoped ArithmeticFunction.Omega

/-- **P10, Theorem `thm:valuation`, minimal cofactor.** For every `r ≥ 1`, `2^{Ω(r)} ≤ r`. -/
theorem two_pow_Omega_le (r : ℕ) (hr : 1 ≤ r) : 2 ^ (Ω r) ≤ r := by
  induction r using Nat.strong_induction_on with
  | _ n ih =>
    rcases Nat.lt_or_ge n 2 with h | h
    · interval_cases n; simp
    · set p := n.minFac
      have hp : p.Prime := Nat.minFac_prime (by omega)
      have hpn : p ∣ n := Nat.minFac_dvd n
      obtain ⟨q, hq⟩ := hpn
      have hq0 : q ≠ 0 := by rintro rfl; omega
      have hp2 := hp.two_le
      have hqlt : q < n := by rw [hq]; nlinarith [Nat.pos_of_ne_zero hq0]
      have ihq := ih q hqlt (Nat.pos_of_ne_zero hq0)
      rw [hq, cardFactors_mul hp.ne_zero hq0, cardFactors_apply_prime hp, add_comm, pow_succ]
      calc 2 ^ Ω q * 2 ≤ q * p := Nat.mul_le_mul ihq hp2
        _ = p * q := mul_comm _ _

/-- **P10, Theorem `thm:valuation`, divisibility criterion.** For a prime `p`, `1 ≤ e ≤ k` and
`x ≥ 1`: some `m ≤ x` with `Ω(m) = k` is divisible by `p^e` iff `p^e · 2^{k-e} ≤ x`. -/
theorem ppow_divides_iff (p e k x : ℕ) (hp : p.Prime) (hek : e ≤ k) :
    (∃ m, 1 ≤ m ∧ m ≤ x ∧ Ω m = k ∧ p ^ e ∣ m) ↔ p ^ e * 2 ^ (k - e) ≤ x := by
  have hpe0 : p ^ e ≠ 0 := pow_ne_zero _ hp.ne_zero
  constructor
  · rintro ⟨m, hm1, hmx, hΩ, r, rfl⟩
    have hr0 : r ≠ 0 := by rintro rfl; simp at hm1
    rw [cardFactors_mul hpe0 hr0, cardFactors_apply_prime_pow hp] at hΩ
    have hr : Ω r = k - e := by omega
    have := two_pow_Omega_le r (Nat.pos_of_ne_zero hr0)
    rw [hr] at this
    calc p ^ e * 2 ^ (k - e) ≤ p ^ e * r := Nat.mul_le_mul_left _ this
      _ ≤ x := hmx
  · intro h
    refine ⟨p ^ e * 2 ^ (k - e), Nat.one_le_iff_ne_zero.mpr (Nat.mul_ne_zero hpe0 (by positivity)), h, ?_, dvd_mul_right _ _⟩
    rw [cardFactors_mul hpe0 (by positivity), cardFactors_apply_prime_pow hp,
      cardFactors_apply_prime_pow Nat.prime_two]
    omega

/-- **P10, Theorem `thm:valuation`, initial segment.** For `p ≥ 2` and `e < k`,
`p^e 2^{k-e} ≤ p^{e+1} 2^{k-e-1}`; hence `{e ≤ k : p^e 2^{k-e} ≤ x}` is an initial segment. -/
theorem threshold_mono (p e k : ℕ) (hp : 2 ≤ p) (hek : e < k) :
    p ^ e * 2 ^ (k - e) ≤ p ^ (e + 1) * 2 ^ (k - (e + 1)) := by
  have hk : k - e = (k - (e + 1)) + 1 := by omega
  rw [hk, pow_succ, pow_succ]
  have : p ^ e * (2 ^ (k - (e + 1)) * 2) = (p ^ e * 2) * 2 ^ (k - (e + 1)) := by ring
  rw [this]
  exact Nat.mul_le_mul_right _ (Nat.mul_le_mul_left _ hp)

/-- **P10, Corollary `cor:geom-defect`.** With `u = 1/b`:
`(1 - 3u/2)(1 + 3u/2 + 9u²/4 + 5u³/2) = 1 - 7u³/8 - 15u⁴/4`. -/
theorem geom_defect (u : ℚ) :
    (1 - 3 / 2 * u) * (1 + 3 / 2 * u + 9 / 4 * u ^ 2 + 5 / 2 * u ^ 3) =
      1 - 7 / 8 * u ^ 3 - 15 / 4 * u ^ 4 := by ring

/-- **P10, Proposition `prop:trough` (3).** For every `k ≥ 2`, `(1 - 1/k)^{k-1} ≤ 1/2`, so
`f_{k+1}^{min} / f_k^{min} = (e/2)(1 - 1/k)^{k-1} ≤ e/4`. -/
theorem trough_ratio (k : ℕ) (hk : 2 ≤ k) : (1 - 1 / (k : ℝ)) ^ (k - 1) ≤ 1 / 2 := by
  have hk1 : (1 : ℝ) ≤ (k : ℝ) - 1 := by
    have : (2 : ℝ) ≤ k := by exact_mod_cast hk
    linarith
  have hkpos : (0 : ℝ) < (k : ℝ) - 1 := by linarith
  -- Bernoulli: (1 + 1/(k-1))^(k-1) ≥ 1 + (k-1)/(k-1) = 2
  have hB := one_add_mul_le_pow (a := 1 / ((k : ℝ) - 1))
    (by have : (0 : ℝ) ≤ 1 / ((k : ℝ) - 1) := by positivity
        linarith) (k - 1)
  have hcast : ((k - 1 : ℕ) : ℝ) = (k : ℝ) - 1 := by
    rw [Nat.cast_sub (by omega)]; simp
  rw [hcast, mul_one_div_cancel hkpos.ne'] at hB
  have hbase : 1 - 1 / (k : ℝ) = (1 + 1 / ((k : ℝ) - 1))⁻¹ := by
    have hk0 : (k : ℝ) ≠ 0 := by positivity
    field_simp
    ring
  rw [hbase, inv_pow]
  have hpos : (0 : ℝ) < (1 + 1 / ((k : ℝ) - 1)) ^ (k - 1) := by positivity
  rw [inv_le_comm₀ hpos (by norm_num)]
  have h2 : (1 / 2 : ℝ)⁻¹ = 2 := by norm_num
  rw [h2]; linarith

end Ceexp.P10
