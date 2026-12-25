import Mathlib

/-!
# P23 — Graded base-`b` irreducibles across the unit mirror

Formalized (labels of
`papers/graded-base-b-irreducibles-unit-mirror/graded-base-b-irreducibles-unit-mirror.tex`, commit `b4427dc`):

* `thm:unified-char` (3): a prime `p > B` coprime to `B` has no divisor of `p B` in `(B, p)`
  (`prime_survival`).
* `thm:upper-wall` (3) and `prop:wall-attainment` (case `j = s`): for a prime `p ∤ H`, every divisor of
  `H p^{2E+1}` is `≤ H p^E` or `≥ p^{E+1}` (`wall_attained`).
* `thm:mersenne`: (2) digit balance (`mirror_balance`) and `U(p, K) > p^K` for `K = 2, 3`
  (`U_gt_two`, `U_gt_three`); (3b) the inequalities of `(⇐)` and `(⇒)` (`mersenne_survivor`,
  `mersenne_step`).
* `thm:dual-phase` (1): `Θ* < p₁` from the gap bound (`theta_lt_p1`).
* `cor:primorial-mirror`: `1 + 1/c ≤ (p_m + 1)/(p_m - 1)` for `c ≥ (p_m - 1)/2` (`primorial_mirror`).
* `thm:rary-mirror` (1): the merged factor stays in `(B, m)` (`merge_in_range`).
* `thm:extinction` (1): permanence of extinction (`extinction_permanent`), and the example
  `b = 6`, `x = 11/6` (`extinction_example`).
* `thm:upper-branch` (2): Dusart's step `e^{15} < 3269018`, `1 + 1/5625 < 15/14` (`dusart_step_mirror`).
-/

namespace Ceexp.P23

/-- **P23, Theorem `thm:unified-char` (3).** If `p` is prime, `¬ p ∣ B`, `B < p` and `d ∣ p B`, then
`d ∉ (B, p)`. -/
theorem prime_survival (p B d : ℕ) (hp : p.Prime) (hpB : ¬ p ∣ B) (hd : d ∣ p * B) :
    ¬ (B < d ∧ d < p) := by
  rintro ⟨h1, h2⟩
  by_cases hpd : p ∣ d
  · exact absurd (Nat.le_of_dvd (by omega) hpd) (by omega)
  · have hcop : Nat.Coprime d p := (Nat.coprime_comm.mp ((Nat.Prime.coprime_iff_not_dvd hp).mpr hpd))
    have : d ∣ B := hcop.dvd_of_dvd_mul_left hd
    have hB : 0 < B := by
      rcases Nat.eq_zero_or_pos B with h | h
      · subst h; exact absurd (dvd_zero p) hpB
      · exact h
    exact absurd (Nat.le_of_dvd hB this) (by omega)

/-- **P23, Theorem `thm:upper-wall` (3) / Proposition `prop:wall-attainment`, case `j = s`.** For a prime
`p ∤ H`, every divisor `a` of `H p^{2E+1}` satisfies `a ≤ H p^E` or `p^{E+1} ≤ a`; hence `m = p^{E+1}`
has no divisor of `B m` strictly inside `(B, m)` with `B = H p^E`. -/
theorem wall_attained (p H E a : ℕ) (hp : p.Prime) (hpH : ¬ p ∣ H) (hH : 0 < H)
    (ha : a ∣ H * p ^ (2 * E + 1)) : a ≤ H * p ^ E ∨ p ^ (E + 1) ≤ a := by
  have ha0 : a ≠ 0 := by
    rintro rfl
    rw [zero_dvd_iff] at ha
    have : 0 < H * p ^ (2 * E + 1) := Nat.mul_pos hH (pow_pos hp.pos _)
    omega
  obtain ⟨v, a0, ha0p, rfl⟩ := Nat.exists_eq_pow_mul_and_not_dvd ha0 p hp.ne_one
  by_cases hv : E + 1 ≤ v
  · right
    have h1 : p ^ (E + 1) ≤ p ^ v := Nat.pow_le_pow_right hp.pos hv
    have h2 : 0 < a0 := Nat.pos_of_ne_zero (by rintro rfl; simp at ha0)
    calc p ^ (E + 1) ≤ p ^ v := h1
      _ ≤ p ^ v * a0 := Nat.le_mul_of_pos_right _ h2
  · left
    have hcop : Nat.Coprime a0 (p ^ (2 * E + 1)) :=
      Nat.Coprime.pow_right _ (Nat.coprime_comm.mp ((Nat.Prime.coprime_iff_not_dvd hp).mpr ha0p))
    have h0 : a0 ∣ H * p ^ (2 * E + 1) := (Dvd.intro_left _ rfl).trans ha
    have hdH : a0 ∣ H := hcop.dvd_of_dvd_mul_right h0
    have h3 : a0 ≤ H := Nat.le_of_dvd hH hdH
    have h4 : p ^ v ≤ p ^ E := Nat.pow_le_pow_right hp.pos (by omega)
    calc p ^ v * a0 ≤ p ^ E * H := Nat.mul_le_mul h4 h3
      _ = H * p ^ E := by ring

/-- **P23, Theorem `thm:mersenne` (2), digit balance.** With `a = ⌊log_p r⌋`, `c = ⌊log_p s⌋`
(`p^a ≤ r < p^{a+1}`, `p^c ≤ s < p^{c+1}`), `p^a s < p^K` (the strict form of the criterion at `d = s`,
since `p ∤ s`) and `p^K < r s`, one has `a + c + 1 = K`. -/
theorem mirror_balance (p a c K r s : ℕ) (hp : p.Prime) (hr : r < p ^ (a + 1)) (hs0 : p ^ c ≤ s)
    (hs : s < p ^ (c + 1)) (h1 : p ^ a * s < p ^ K) (h2 : p ^ K < r * s) : a + c + 1 = K := by
  have hp1 : 1 < p := hp.one_lt
  have hc1 : a + c < K := by
    have : p ^ (a + c) ≤ p ^ a * s := by rw [pow_add]; exact Nat.mul_le_mul_left _ hs0
    exact (Nat.pow_lt_pow_iff_right hp1).mp (by omega)
  have hc2 : K < a + c + 2 := by
    have : r * s < p ^ (a + 1) * p ^ (c + 1) := Nat.mul_lt_mul'' hr hs
    rw [← pow_add] at this
    exact (Nat.pow_lt_pow_iff_right hp1).mp (by rw [show a + c + 2 = a + 1 + (c + 1) by ring]; omega)
  omega

/-- **P23, Theorem `thm:mersenne` (2), `K = 2`.** For `p ≥ 3`, `U(p, 2) = (p - 1)(p² - 1) > p²`. -/
theorem U_gt_two (p : ℕ) (hp : 3 ≤ p) : p ^ 2 < (p - 1) * (p ^ 2 - 1) := by
  obtain ⟨t, rfl⟩ : ∃ t, p = t + 3 := ⟨p - 3, by omega⟩
  have e1 : t + 3 - 1 = t + 2 := by omega
  have e2 : (t + 3) ^ 2 - 1 = t ^ 2 + 6 * t + 8 := by
    have : (t + 3) ^ 2 = t ^ 2 + 6 * t + 9 := by ring
    omega
  rw [e1, e2]
  nlinarith

/-- **P23, Theorem `thm:mersenne` (2), `K = 3`.** For `p ≥ 2`, `U(p, 3) = (p² - 1)² > p³`
(indeed `U(p, 3) - p³ = p²(p - 2)(p + 1) + 1`). -/
theorem U_gt_three (p : ℕ) (hp : 2 ≤ p) : p ^ 3 < (p ^ 2 - 1) ^ 2 := by
  obtain ⟨t, rfl⟩ : ∃ t, p = t + 2 := ⟨p - 2, by omega⟩
  have e : (t + 2) ^ 2 - 1 = t ^ 2 + 4 * t + 3 := by
    have : (t + 2) ^ 2 = t ^ 2 + 4 * t + 4 := by ring
    omega
  rw [e]
  nlinarith [sq_nonneg t]

/-- **P23, Theorem `thm:mersenne` (3b), `(⇐)`.** `2^{r-1}(2^r - 1) < 2^{2r-1}` for `r ≥ 1`. -/
theorem mersenne_survivor (r : ℕ) (hr : 1 ≤ r) : 2 ^ (r - 1) * (2 ^ r - 1) < 2 ^ (2 * r - 1) := by
  have e : 2 ^ (2 * r - 1) = 2 ^ (r - 1) * 2 ^ r := by rw [← pow_add]; congr 1; omega
  rw [e]
  have : 0 < 2 ^ r := pow_pos (by norm_num) r
  exact Nat.mul_lt_mul_of_pos_left (by omega) (pow_pos (by norm_num) _)

/-- **P23, Theorem `thm:mersenne` (3b), `(⇒)`.** With `x = 2^a`, `N = 2^r` and `4x ≤ N`:
`N² (2x - 1) < 2x (N - 1)²`, i.e. `2^a / (2^{a+1} - 1) > 2^{2r-1} / (2^r - 1)²`. -/
theorem mersenne_step (x N : ℕ) (hx : 1 ≤ x) (h : 4 * x ≤ N) :
    N ^ 2 * (2 * x - 1) < 2 * x * (N - 1) ^ 2 := by
  obtain ⟨y, rfl⟩ : ∃ y, x = y + 1 := ⟨x - 1, by omega⟩
  obtain ⟨M, rfl⟩ : ∃ M, N = M + 1 := ⟨N - 1, by omega⟩
  have e1 : 2 * (y + 1) - 1 = 2 * y + 1 := by omega
  have e2 : M + 1 - 1 = M := by omega
  rw [e1, e2]
  nlinarith

/-- **P23, Theorem `thm:dual-phase` (1), `Θ* < p₁`.** If `u₀ < p < p₁ u₀` then `p / u₀ < p₁`. -/
theorem theta_lt_p1 (p u0 p1 : ℝ) (hu : 0 < u0) (h : p < p1 * u0) : p / u0 < p1 := by
  rw [div_lt_iff₀ hu]; linarith

/-- **P23, Corollary `cor:primorial-mirror`.** If `p_m ≥ 3` and `2c ≥ p_m - 1 > 0`, then
`1 + 1/c ≤ (p_m + 1)/(p_m - 1)`. -/
theorem primorial_mirror (pm c : ℝ) (hpm : 3 ≤ pm) (hc : pm - 1 ≤ 2 * c) :
    1 + 1 / c ≤ (pm + 1) / (pm - 1) := by
  have hc0 : 0 < c := by linarith
  have hd : 0 < pm - 1 := by linarith
  have e : (1 : ℝ) + 1 / c = (c + 1) / c := by field_simp
  rw [e, div_le_div_iff₀ hc0 hd]
  nlinarith

/-- **P23, Theorem `thm:rary-mirror` (1), merged factor.** If `a_i a_j = B a'` with `a_i, a_j > B > 0`, and
`a' X = m Y` with `X > Y > 0` (`X` the product of the other factors, `Y = B^{r-1}`), then `B < a' < m`. -/
theorem merge_in_range (ai aj B a' X Y m : ℕ) (hB : 0 < B) (hi : B < ai) (hj : B < aj)
    (h1 : ai * aj = B * a') (_hY : 0 < Y) (hXY : Y < X) (h2 : a' * X = m * Y) : B < a' ∧ a' < m := by
  constructor
  · by_contra h
    push Not at h
    have : ai * aj ≤ B * B := by rw [h1]; exact Nat.mul_le_mul_left _ h
    have : B * B < ai * aj := Nat.mul_lt_mul'' hi hj
    omega
  · by_contra h
    push Not at h
    have : m * Y < a' * X := by
      calc m * Y ≤ a' * Y := Nat.mul_le_mul_right _ h
        _ < a' * X := Nat.mul_lt_mul_of_pos_left hXY (by
          rcases Nat.eq_zero_or_pos a' with h0 | h0
          · subst h0; simp at h1; rcases h1 with h1 | h1 <;> omega
          · exact h0)
    omega

/-- **P23, Theorem `thm:extinction` (1), permanence.** If `a ∣ M` with `bk < a < y` (here `bk = b^k`,
`y = x b^k`), then `a b ∣ M b²` and `bk b < a b < y b`. -/
theorem extinction_permanent (a b M bk y : ℕ) (hb : 0 < b) (hd : a ∣ M) (h1 : bk < a) (h2 : a < y) :
    a * b ∣ M * b ^ 2 ∧ bk * b < a * b ∧ a * b < y * b := by
  refine ⟨?_, Nat.mul_lt_mul_of_pos_right h1 hb, Nat.mul_lt_mul_of_pos_right h2 hb⟩
  obtain ⟨t, rfl⟩ := hd
  exact ⟨t * b, by ring⟩

/-- **P23, example after `thm:extinction`.** For `b = 6`, `x = 11/6`: at `k = 1` no divisor of `66` lies in
`(6, 11)`; at `k = 2`, `44` and `54` divide `2376` and lie in `(36, 66)`. -/
theorem extinction_example :
    (∀ d ∈ Finset.Ioo 6 11, ¬ d ∣ 66) ∧ 44 ∣ 2376 ∧ 54 ∣ 2376 ∧ 11 * 6 ^ 3 = 2376 := by
  decide

/-- **P23, Theorem `thm:upper-branch` (2), Dusart's step.** `e^{15} < 3269018` and
`1 + 1/5625 < 15/14`. -/
theorem dusart_step_mirror : Real.exp 15 < 3269018 ∧ (1 : ℝ) + 1 / 5625 < 15 / 14 := by
  refine ⟨?_, by norm_num⟩
  have h : Real.exp 1 < 2.7182818286 := Real.exp_one_lt_d9
  have h15 : Real.exp 15 = Real.exp 1 ^ 15 := by rw [← Real.exp_nat_mul]; norm_num
  rw [h15]
  calc Real.exp 1 ^ 15 < 2.7182818286 ^ 15 :=
        pow_lt_pow_left₀ h (Real.exp_pos 1).le (by norm_num)
    _ < 3269018 := by norm_num

end Ceexp.P23
