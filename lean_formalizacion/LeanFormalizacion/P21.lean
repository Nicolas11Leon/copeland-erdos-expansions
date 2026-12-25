import Mathlib

/-!
# P21 — Power-tower sums, Möbius scaling of padded concatenations, zero-run amplification

Formalized (labels of `papers/power-towers-mobius-scaling/power-tower-transcendence-and-mobius-scaling.tex`,
commit `b4427dc`):

* `thm:power-tower` (1): in a divisibility chain the Engel digits `a_{k+1}^{a_{k+1}} / a_k^{a_k}` are integers
  (`tower_dvd`) and grow (`engel_growth`).
* `thm:stau2` (1): the counting step `C(ω, 2) + ω ≤ C(m, 2)` for `ω < m` (`tau2_count`).
* `thm:hcn-mersenne` (1): the three divisor-ratio inequalities, the case reduction to
  `(e₂, e₁) ∈ {(1,1), (1,2), (2,3)}`, the ratios for `12/7` and `18/11`, and the divisor counts that exclude
  `30, 72, 1800, 12600, 88200` (`hcn_ratio_three_halves`, `hcn_ratio_four_thirds`, `hcn_cases`,
  `hcn_ratio_twelve_sevenths`, `hcn_ratio_eighteen_elevenths`, `hcn_tau_values`); (2) the inequality step
  `M x + c < 1 ⇒ M / (1 + x) - c > M - 1` (`mersenne_step`).
* `thm:mobius-m01`: the affine law (`affine_law`) and `g ∣ b s²` (`gcd_dvd_bs2`).
* `lem:zero-run`, leading run: `a - ⌊A / (d + δ)⌋ = ⌈(a δ - s) / (d + δ)⌉` and
  `⌊A / (d + δ)⌋ = a ↔ a δ ≤ s` (`floor_loss`, `floor_loss_zero_iff`).
-/

namespace Ceexp.P21

/-- **P21, Theorem `thm:power-tower` (1), integrality.** If `a ∣ a'` and `a ≤ a'` then
`a^a ∣ a'^{a'}`. -/
theorem tower_dvd (a a' : ℕ) (h : a ∣ a') (hle : a ≤ a') : a ^ a ∣ a' ^ a' :=
  (pow_dvd_pow_of_dvd h a).trans (pow_dvd_pow a' hle)

/-- **P21, Theorem `thm:power-tower` (1), growth.** If `a_{k+1} ≥ 2 a_k` and `a_{k-1} ≥ 2`, then
`a_{k+1}^{a_{k+1}} a_{k-1}^{a_{k-1}} ≥ 4 · 4^{a_k} · a_k^{2 a_k}` (so `e_{k+1} / e_k ≥ 4 · 4^{a_k}`). -/
theorem engel_growth (a0 a1 a2 : ℕ) (h0 : 2 ≤ a0) (h1 : 1 ≤ a1) (h2 : 2 * a1 ≤ a2) :
    4 * 4 ^ a1 * a1 ^ (2 * a1) ≤ a2 ^ a2 * a0 ^ a0 := by
  have e1 : 4 ^ a1 * a1 ^ (2 * a1) = (2 * a1) ^ (2 * a1) := by
    rw [mul_pow, pow_mul 2 2 a1]; norm_num
  have e2 : (2 * a1) ^ (2 * a1) ≤ a2 ^ a2 :=
    (Nat.pow_le_pow_left h2 _).trans (Nat.pow_le_pow_right (by omega) h2)
  have e3 : 4 ≤ a0 ^ a0 := by
    calc 4 = 2 ^ 2 := by norm_num
      _ ≤ a0 ^ 2 := Nat.pow_le_pow_left h0 2
      _ ≤ a0 ^ a0 := Nat.pow_le_pow_right (by omega) h0
  calc 4 * 4 ^ a1 * a1 ^ (2 * a1) = (2 * a1) ^ (2 * a1) * 4 := by rw [mul_assoc, e1, mul_comm]
    _ ≤ a2 ^ a2 * a0 ^ a0 := Nat.mul_le_mul e2 e3

/-- **P21, Theorem `thm:stau2` (1), counting step.** If `ω + 1 ≤ m` then
`C(ω, 2) + ω ≤ C(m, 2)`. -/
theorem tau2_count (ω m : ℕ) (h : ω + 1 ≤ m) : ω.choose 2 + ω ≤ m.choose 2 := by
  have : (ω + 1).choose 2 = ω.choose 2 + ω := by
    rw [Nat.choose_succ_succ', Nat.choose_one_right, add_comm]
  rw [← this]
  exact Nat.choose_le_choose 2 h

/-- **P21, Theorem `thm:hcn-mersenne` (1), first ratio.** If `e₁ ≥ e₂ + 2` then
`e₁ (e₂ + 2) > (e₁ + 1)(e₂ + 1)` (so `τ(3n/2) > τ(n)`). -/
theorem hcn_ratio_three_halves (e1 e2 : ℕ) (h : e2 + 2 ≤ e1) :
    (e1 + 1) * (e2 + 1) < e1 * (e2 + 2) := by nlinarith

/-- **P21, Theorem `thm:hcn-mersenne` (1), second ratio.** If `e₂ ≥ 1` and `e₁ + 2 ≤ 2 e₂` then
`(e₁ + 3) e₂ > (e₁ + 1)(e₂ + 1)` (so `τ(4n/3) > τ(n)`). -/
theorem hcn_ratio_four_thirds (e1 e2 : ℕ) (h : e1 + 2 ≤ 2 * e2) :
    (e1 + 1) * (e2 + 1) < (e1 + 3) * e2 := by nlinarith

/-- **P21, Theorem `thm:hcn-mersenne` (1), case reduction.** If `e₂ ≥ 1` and neither ratio applies,
then `(e₂, e₁) ∈ {(1,1), (1,2), (2,3)}`. -/
theorem hcn_cases (e1 e2 : ℕ) (h1 : 1 ≤ e2) (ha : ¬ e2 + 2 ≤ e1) (hb : ¬ e1 + 2 ≤ 2 * e2) :
    (e2 = 1 ∧ (e1 = 1 ∨ e1 = 2)) ∨ (e2 = 2 ∧ e1 = 3) := by omega

/-- **P21, Theorem `thm:hcn-mersenne` (1), the `12/7` step.** For `e₁ ∈ {1, 2}`,
`(e₁ + 3) · 3 > (e₁ + 1) · 2 · 2`. -/
theorem hcn_ratio_twelve_sevenths (e1 : ℕ) (h : e1 = 1 ∨ e1 = 2) :
    (e1 + 1) * 2 * 2 < (e1 + 3) * 3 := by rcases h with rfl | rfl <;> norm_num

/-- **P21, Theorem `thm:hcn-mersenne` (1), the `18/11` step.** For `e₅ ≥ 1`,
`(3+2)(2+3) e₅ > (3+1)(2+1)(e₅+1)`. -/
theorem hcn_ratio_eighteen_elevenths (e5 : ℕ) (h : 1 ≤ e5) :
    (3 + 1) * (2 + 1) * (e5 + 1) < (3 + 2) * (2 + 3) * e5 := by omega

/-- **P21, Theorem `thm:hcn-mersenne` (1), excluded candidates.** Divisor counts:
`τ(30) = τ(24) = 8`, `τ(72) = τ(60) = 12`, `τ(1800) = 36 < 40 = τ(1680)`,
`τ(12600) = τ(10080) = 72`, `τ(88200) = 108 < 120 = τ(55440)`. -/
theorem hcn_tau_values :
    (Nat.divisors 30).card = 8 ∧ (Nat.divisors 24).card = 8 ∧
    (Nat.divisors 72).card = 12 ∧ (Nat.divisors 60).card = 12 ∧
    (Nat.divisors 1800).card = 36 ∧ (Nat.divisors 1680).card = 40 ∧
    (Nat.divisors 12600).card = 72 ∧ (Nat.divisors 10080).card = 72 ∧
    (Nat.divisors 88200).card = 108 ∧ (Nat.divisors 55440).card = 120 := by
  have c := @Nat.Coprime.card_divisors_mul
  refine ⟨by decide, by decide, by decide, by decide, ?_, ?_, ?_, ?_, ?_, ?_⟩
  · rw [show 1800 = 72 * 25 by norm_num, c (by norm_num), show 72 = 8 * 9 by norm_num, c (by norm_num)]
    decide
  · rw [show 1680 = 48 * 35 by norm_num, c (by norm_num), show 48 = 16 * 3 by norm_num,
      c (by norm_num), show 35 = 5 * 7 by norm_num, c (by norm_num)]
    decide
  · rw [show 12600 = 72 * 175 by norm_num, c (by norm_num), show 72 = 8 * 9 by norm_num,
      c (by norm_num), show 175 = 25 * 7 by norm_num, c (by norm_num)]
    decide
  · rw [show 10080 = 288 * 35 by norm_num, c (by norm_num), show 288 = 32 * 9 by norm_num,
      c (by norm_num), show 35 = 5 * 7 by norm_num, c (by norm_num)]
    decide
  · rw [show 88200 = 72 * 1225 by norm_num, c (by norm_num), show 72 = 8 * 9 by norm_num,
      c (by norm_num), show 1225 = 25 * 49 by norm_num, c (by norm_num)]
    decide
  · rw [show 55440 = 144 * 385 by norm_num, c (by norm_num), show 144 = 16 * 9 by norm_num,
      c (by norm_num), show 385 = 35 * 11 by norm_num, c (by norm_num),
      show 35 = 5 * 7 by norm_num, c (by norm_num)]
    decide

/-- **P21, Theorem `thm:hcn-mersenne` (2), inequality step.** For `M > 0`, `x ≥ 0`, `c ≥ 0`, if
`M x + c < 1` then `M / (1 + x) - c > M - 1` (applied with `x = M Q² δ`, `c = q_{r-1} / Q`). -/
theorem mersenne_step (M x c : ℝ) (hM : 0 < M) (hx : 0 ≤ x) (h : M * x + c < 1) :
    M - 1 < M / (1 + x) - c := by
  have h1 : M - M * x ≤ M / (1 + x) := by
    rw [le_div_iff₀ (by linarith)]
    nlinarith [mul_nonneg hM.le (mul_nonneg hx hx)]
  linarith

/-- **P21, Theorem `thm:mobius-m01`, affine law.** If `M₁ = x b^{-d} + b^{-d} T` and
`M₀₁ = x b^{-d} + b^{-d-1} T`, then `b M₀₁ - M₁ = (b - 1) x b^{-d}`. -/
theorem affine_law (b x T u : ℝ) (hb : b ≠ 0) :
    b * (x * u + u / b * T) - (x * u + u * T) = (b - 1) * x * u := by
  field_simp
  ring

/-- **P21, Theorem `thm:mobius-m01`, divisibility.** If `gcd(p, q) = 1` and `gcd(r, s) = 1`, then
`g := gcd(b s p - r q, s q)` divides `b s²`. -/
theorem gcd_dvd_bs2 (b s p q r : ℤ) (hpq : IsCoprime p q) (hrs : IsCoprime r s) :
    (Int.gcd (b * s * p - r * q) (s * q) : ℤ) ∣ b * s ^ 2 := by
  set g : ℤ := ((Int.gcd (b * s * p - r * q) (s * q) : ℕ) : ℤ) with hg
  have g1 : g ∣ b * s * p - r * q := Int.gcd_dvd_left _ _
  have g2 : g ∣ s * q := Int.gcd_dvd_right _ _
  have hcop : IsCoprime g p := by
    rw [Int.isCoprime_iff_gcd_eq_one]
    set d : ℤ := ((Int.gcd g p : ℕ) : ℤ) with hd
    have d1 : d ∣ g := Int.gcd_dvd_left _ _
    have d2 : d ∣ p := Int.gcd_dvd_right _ _
    have dq : IsCoprime d q := IsCoprime.of_isCoprime_of_dvd_left hpq d2
    have ds : d ∣ s := dq.dvd_of_dvd_mul_right (d1.trans g2)
    have drq : d ∣ r * q := by
      have : r * q = b * s * p - (b * s * p - r * q) := by ring
      rw [this]
      exact dvd_sub (Dvd.dvd.mul_left d2 _) (d1.trans g1)
    have dr : d ∣ r := dq.dvd_of_dvd_mul_right drq
    have hu : IsUnit d := hrs.isUnit_of_dvd' dr ds
    have h0 : 0 ≤ d := by rw [hd]; positivity
    rcases Int.isUnit_iff.mp hu with h | h
    · exact_mod_cast (show ((Int.gcd g p : ℕ) : ℤ) = 1 from h)
    · omega
  have hmul : g ∣ b * s ^ 2 * p := by
    have : b * s ^ 2 * p = s * (b * s * p - r * q) + r * (s * q) := by ring
    rw [this]
    exact dvd_add (Dvd.dvd.mul_left g1 _) (Dvd.dvd.mul_left g2 _)
  exact hcop.dvd_of_dvd_mul_right hmul

/-- **P21, Lemma `lem:zero-run`, leading zero run, floor loss.** With `A = a d + s`, `d > 0`, `δ ≥ 0`:
`a - ⌊A / (d + δ)⌋ = ⌈(a δ - s) / (d + δ)⌉`. -/
theorem floor_loss (a s : ℤ) (d δ : ℝ) (hd : 0 < d) (hδ : 0 ≤ δ) :
    (a : ℝ) - ⌊((a : ℝ) * d + s) / (d + δ)⌋ = ⌈((a : ℝ) * δ - s) / (d + δ)⌉ := by
  have hpos : 0 < d + δ := by linarith
  have key : ((a : ℝ) * d + s) / (d + δ) = (a : ℝ) + -(((a : ℝ) * δ - s) / (d + δ)) := by
    field_simp
    ring
  rw [key, Int.floor_intCast_add, Int.floor_neg]
  push_cast
  ring

/-- **P21, Lemma `lem:zero-run`, exact floor criterion.** With `a ≥ 0` and `0 ≤ s < d`:
`⌊A / (d + δ)⌋ = a ↔ a δ ≤ s`. -/
theorem floor_loss_zero_iff (a s : ℤ) (d δ : ℝ) (ha : 0 ≤ (a : ℝ)) (hd : 0 < d) (hδ : 0 ≤ δ)
    (hs0 : 0 ≤ (s : ℝ))
    (hsd : (s : ℝ) < d) :
    ⌊((a : ℝ) * d + s) / (d + δ)⌋ = a ↔ (a : ℝ) * δ ≤ s := by
  have hpos : 0 < d + δ := by linarith
  have hfl := floor_loss a s d δ hd hδ
  have hgt : -1 < ((a : ℝ) * δ - s) / (d + δ) := by
    rw [lt_div_iff₀ hpos]
    nlinarith [hsd, hs0, mul_nonneg ha hδ]
  constructor
  · intro h
    rw [h, sub_self] at hfl
    have h0 : ⌈((a : ℝ) * δ - s) / (d + δ)⌉ = 0 := by exact_mod_cast hfl.symm
    have : ((a : ℝ) * δ - s) / (d + δ) ≤ 0 := by
      have := Int.le_ceil (((a : ℝ) * δ - s) / (d + δ))
      rw [h0] at this
      exact_mod_cast this
    rw [div_nonpos_iff] at this
    rcases this with ⟨_, h2⟩ | ⟨h1, _⟩
    · linarith
    · linarith
  · intro h
    have hle : ((a : ℝ) * δ - s) / (d + δ) ≤ 0 := div_nonpos_of_nonpos_of_nonneg (by linarith) hpos.le
    have hc : ⌈((a : ℝ) * δ - s) / (d + δ)⌉ = 0 := by
      apply le_antisymm
      · exact Int.ceil_le.mpr (by simpa using hle)
      · exact Int.le_ceil_iff.mpr (by simpa using hgt)
    rw [hc] at hfl
    have : ((⌊((a : ℝ) * d + s) / (d + δ)⌋ : ℤ) : ℝ) = a := by push_cast at hfl ⊢; linarith
    exact_mod_cast this

end Ceexp.P21
