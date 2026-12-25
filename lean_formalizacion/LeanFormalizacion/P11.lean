import Mathlib

/-!
# P11 — Multiplicative Fibonacci concatenations

Formalized (labels of `papers/multiplicative-fibonacci-concatenations/…concatenations.tex`,
commit `b4427dc`):

* `prop:collapse` (1) the unified four-term collapse and (2) the five-term collapse, as identities
  in any field under the relations `T_{k-1} = w_k T_k` and `w_k = b^{δ_k} w_{k-1} w_{k-2}`
  (`collapse_four`, `collapse_five`).
* `prop:mediant` (1), the ten-term collapse identity (`collapse_ten`).
* The golden-ratio identities used in `thm:exact-den`, `lem:error-bounds` and `prop:mediant`
  (`golden_identities`, `mediant_ratio`).
* `thm:classification`, the equality case `c_D = φ^{-1}`:
  `(φ^{-1} a + c)/(φ a + φ² c) = φ^{-2}` (`cD_min_ratio`).
* `thm:classification` (4), the threshold `c_D < 3/(2√5) ⇔ ln m₂ > (3φ - 1) ln m₁`
  (`single_prime_threshold`).
-/

namespace Ceexp.P11

open Real

/-- **P11, Proposition `prop:collapse` (1).** Let `A = Σ_{k ≤ n-4} T_k`, `M = w₁ w₂ + w₁ - 1`
(`w₁ = w_{n-1}`, `w₂ = w_{n-2}`, `w₃ = w_{n-3}`), and suppose `T_{n-2} = w₁ T_{n-1}`,
`T_{n-3} = w₂ T_{n-2}`, `T_{n-4} = w₃ T_{n-3}`, `w₁ = c w₂ w₃` (`c = b^{δ_{n-1}}`). Then
`M (A + T_{n-3} + T_{n-2} + T_{n-1}) + T_{n-1} = M A + c (w₂ + 1)² T_{n-4}`. -/
theorem collapse_four {K : Type*} [Field K] (A T1 T2 T3 T4 w1 w2 w3 c : K)
    (h1 : T2 = w1 * T1) (h2 : T3 = w2 * T2) (h3 : T4 = w3 * T3) (hw : w1 = c * w2 * w3) :
    (w1 * w2 + w1 - 1) * (A + T3 + T2 + T1) + T1 =
      (w1 * w2 + w1 - 1) * A + c * (w2 + 1) ^ 2 * T4 := by
  subst h3 h2 h1 hw
  ring

/-- **P11, Proposition `prop:collapse` (2).** With, in addition, `δ_{n-1} = 0` (`w₁ = w₂ w₃`),
`T_{n-5} = w₄ T_{n-4}` and `w₂ = c' w₃ w₄` (`c' = b^{δ_{n-2}}`), writing `A' = Σ_{k ≤ n-5} T_k`:
`M (A' + T_{n-4} + … + T_{n-1}) + T_{n-1} = M A' + c' w₃ (w₁ + w₂ + w₃ + 2) T_{n-5}`. -/
theorem collapse_five {K : Type*} [Field K] (A' T1 T2 T3 T4 T5 w1 w2 w3 w4 c' : K)
    (h1 : T2 = w1 * T1) (h2 : T3 = w2 * T2) (h3 : T4 = w3 * T3) (h4 : T5 = w4 * T4)
    (hw1 : w1 = w2 * w3) (hw2 : w2 = c' * w3 * w4) :
    (w1 * w2 + w1 - 1) * (A' + T4 + T3 + T2 + T1) + T1 =
      (w1 * w2 + w1 - 1) * A' + c' * w3 * (w1 + w2 + w3 + 2) * T5 := by
  subst h4 h3 h2 h1
  subst hw1
  subst hw2
  ring

/-- **P11, Proposition `prop:mediant` (1).** Abstract form of the ten-term collapse: if
`MnRn = Mn·A + Cn·T5` and `Mn1Rn1 = Mn1·A0 + Cn1·T6` with `A = A0 + T5`, `T6 = w5·T5`,
`Mn = Mn1 + D` and `w5 + w6 - 1 = M5`, then
`w5·MnRn + (w6 - 1)·Mn1Rn1 = Mn1 (M5 A0 + T6) + D w5 A + (Cn + (w6 - 1) Cn1) T6`. -/
theorem collapse_ten {K : Type*} [Field K] (A A0 T5 T6 w5 w6 Mn Mn1 M5 D Cn Cn1 : K)
    (hA : A = A0 + T5) (hT : T6 = w5 * T5) (hM : Mn = Mn1 + D) (hM5 : w5 + w6 - 1 = M5) :
    w5 * (Mn * A + Cn * T5) + (w6 - 1) * (Mn1 * A0 + Cn1 * T6) =
      Mn1 * (M5 * A0 + T6) + D * w5 * A + (Cn + (w6 - 1) * Cn1) * T6 := by
  subst hA hT hM hM5
  ring

lemma sqrt5_eq : √5 = 2 * goldenRatio - 1 := by
  have h1 := goldenRatio_sub_goldenConj
  have h2 := goldenRatio_add_goldenConj
  linarith

/-- Generic algebra for any `g ≠ 0` with `g² = g + 1`. -/
lemma gen_identities (g : ℝ) (hg : g ^ 2 = g + 1) (h0 : g ≠ 0) :
    1 + g⁻¹ ^ 2 = (2 * g - 1) * g⁻¹ ∧ 1 + g⁻¹ ^ 3 = 2 * g⁻¹ ∧ g ^ 4 + 1 = 3 * g ^ 2 := by
  have hinv : g⁻¹ = g - 1 := by
    have h2 : g * (g - 1) = 1 := by nlinarith [hg]
    exact inv_eq_of_mul_eq_one_right h2
  refine ⟨?_, ?_, ?_⟩
  · rw [hinv]; nlinarith [hg]
  · rw [hinv]; nlinarith [hg]
  · nlinarith [hg]

/-- **P11, golden-ratio identities** used in `thm:exact-den` and `lem:error-bounds`:
`1 + φ^{-2} = √5 φ^{-1}`, `1 + φ^{-3} = 2 φ^{-1}`, `φ⁴ + 1 = 3 φ²`. -/
theorem golden_identities :
    1 + goldenRatio⁻¹ ^ 2 = √5 * goldenRatio⁻¹ ∧ 1 + goldenRatio⁻¹ ^ 3 = 2 * goldenRatio⁻¹ ∧
      goldenRatio ^ 4 + 1 = 3 * goldenRatio ^ 2 := by
  rw [sqrt5_eq]; exact gen_identities _ goldenRatio_sq goldenRatio_ne_zero

lemma gen_mediant (g : ℝ) (hg : g ^ 2 = g + 1) (hpos : 0 < g) :
    (1 + g⁻¹ ^ 2 + g⁻¹ ^ 8) / (1 + g⁻¹ ^ 5 + g⁻¹ ^ 8) = (55 - 2 * g) / 41 := by
  have hinv : g⁻¹ = g - 1 := by
    have h2 : g * (g - 1) = 1 := by nlinarith [hg]
    exact inv_eq_of_mul_eq_one_right h2
  have h1 : 1 < g := by nlinarith [hg]
  have p3 : (g - 1) ^ 2 = 2 - g := by nlinarith [hg]
  have q5 : (g - 1) ^ 5 = 5 * g - 8 := by
    have : (g - 1) ^ 5 = ((g - 1) ^ 2) ^ 2 * (g - 1) := by ring
    rw [this, p3]; nlinarith [hg]
  have q8 : (g - 1) ^ 8 = 34 - 21 * g := by
    have : (g - 1) ^ 8 = (((g - 1) ^ 2) ^ 2) ^ 2 := by ring
    rw [this, p3]; nlinarith [hg]
  rw [hinv, p3, q5, q8]
  have hden : (1 + (5 * g - 8) + (34 - 21 * g)) ≠ 0 := by
    have : g < 2 := by nlinarith [hg]
    intro h; nlinarith
  rw [div_eq_div_iff hden (by norm_num)]
  nlinarith [hg]

/-- **P11, Proposition `prop:mediant` (2).**
`(1 + φ^{-2} + φ^{-8}) / (1 + φ^{-5} + φ^{-8}) = (55 - 2φ)/41`. -/
theorem mediant_ratio :
    (1 + goldenRatio⁻¹ ^ 2 + goldenRatio⁻¹ ^ 8) / (1 + goldenRatio⁻¹ ^ 5 + goldenRatio⁻¹ ^ 8) =
      (55 - 2 * goldenRatio) / 41 :=
  gen_mediant _ goldenRatio_sq goldenRatio_pos

lemma gen_cD (g a c : ℝ) (hg : g ^ 2 = g + 1) (hpos : 0 < g) (ha : 0 ≤ a) (hc : 0 ≤ c)
    (hac : 0 < a + c) :
    (g⁻¹ * a + c) / (g * a + g ^ 2 * c) = g⁻¹ ^ 2 ∧ 1 - g⁻¹ ^ 2 = g⁻¹ := by
  have hD : 0 < g * a + g ^ 2 * c := by
    rcases lt_or_eq_of_le ha with h | h
    · have : 0 ≤ g ^ 2 * c := by positivity
      nlinarith
    · subst h; have : 0 < c := by linarith
      positivity
  have hg0 : g ≠ 0 := hpos.ne'
  constructor
  · rw [div_eq_iff hD.ne']
    have : g⁻¹ ^ 2 * (g * a + g ^ 2 * c) = g⁻¹ * a + c := by
      field_simp
    linarith
  · have hinv : g⁻¹ * g = 1 := inv_mul_cancel₀ hg0
    have : g⁻¹ = g - 1 := by
      have h2 : g * (g - 1) = 1 := by nlinarith [hg]
      exact inv_eq_of_mul_eq_one_right h2
    rw [this]; nlinarith [hg]

/-- **P11, Theorem `thm:classification`, equality case.** For `a, c ≥ 0`, not both zero,
`(φ^{-1} a + c) / (φ a + φ² c) = φ^{-2}`; hence `c_D = 1 - φ^{-2} = φ^{-1}` when
`rad(m₁ m₂) ∣ b` and all `λ_r > 0`. -/
theorem cD_min_ratio (a c : ℝ) (ha : 0 ≤ a) (hc : 0 ≤ c) (hac : 0 < a + c) :
    (goldenRatio⁻¹ * a + c) / (goldenRatio * a + goldenRatio ^ 2 * c) = goldenRatio⁻¹ ^ 2 ∧
      1 - goldenRatio⁻¹ ^ 2 = goldenRatio⁻¹ :=
  gen_cD _ a c goldenRatio_sq goldenRatio_pos ha hc hac

lemma gen_threshold (g x y : ℝ) (hg : g ^ 2 = g + 1) (hpos : 0 < g) (hx : 0 < x) (hy : 0 < y) :
    1 - y / (g * x + g ^ 2 * y) < 3 / (2 * (2 * g - 1)) ↔ (3 * g - 1) * x < y := by
  have h1 : 1 < g := by nlinarith [hg]
  have hs0 : 0 < 2 * g - 1 := by linarith
  have hD : 0 < g * x + g ^ 2 * y := by positivity
  have e : 1 - y / (g * x + g ^ 2 * y) = (g * x + g ^ 2 * y - y) / (g * x + g ^ 2 * y) := by
    field_simp
  rw [e, div_lt_div_iff₀ hD (by positivity)]
  constructor
  · intro h; nlinarith [hg, mul_pos hx hpos, mul_pos hy hpos, mul_pos hx hs0]
  · intro h; nlinarith [hg, mul_pos hx hpos, mul_pos hy hpos, mul_pos hx hs0]

/-- **P11, Theorem `thm:classification` (4), threshold.** For `x = ln m₁ > 0`, `y = ln m₂ > 0`:
`1 - y/(φ x + φ² y) < 3/(2√5)` iff `y > (3φ - 1) x`. -/
theorem single_prime_threshold (x y : ℝ) (hx : 0 < x) (hy : 0 < y) :
    1 - y / (goldenRatio * x + goldenRatio ^ 2 * y) < 3 / (2 * √5) ↔
      (3 * goldenRatio - 1) * x < y := by
  rw [sqrt5_eq]; exact gen_threshold _ x y goldenRatio_sq goldenRatio_pos hx hy

end Ceexp.P11
