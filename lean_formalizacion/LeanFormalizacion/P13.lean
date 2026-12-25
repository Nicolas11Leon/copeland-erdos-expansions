import Mathlib

/-!
# P13 — Carry phase-locking on consecutive prime products; square-freezing on powerful numbers

Formalized (labels of `papers/prime-gap-root-carry-locking/prime-gap-root-carry-locking.tex`,
commit `b4427dc`):

* `thm:rem-bounds` (1) exact representations of `δ(m,h)` and `R(m,h)` (`delta_exact`, `R_exact`) and
  the lower bounds `δ > h²/(2m)`, `R > h⁴/(8m³)` (`delta_lower`, `R_lower`).
* `thm:thresholds` (1) floor criterion and (2) upper-half criterion (`floor_threshold`,
  `half_threshold`).
* `thm:cf-periodic` (2), twin-prime exclusivity (`twin_exclusivity`).
* `thm:slip-id` (2), the exact phase-slip identity `Z = ⌈Σ ε⌉` from non-integrality (`slip_ceil`).
* `thm:modelB-lock` (1), the Model B telescoping identity (`modelB_telescope`).
* `thm:sq-runs` (1), the `8a²` trap: `m² < 8a² < (m+3)²` for some `a ≥ 1`, and `8a²` is never a
  square (`eight_trap`, `eight_sq_not_square`).
-/

namespace Ceexp.P13

open Real Finset

/-- **P13, Theorem `thm:rem-bounds` (1).** For `0 ≤ h < m`:
`m - √(m² - h²) = h² / (m + √(m² - h²))`. -/
theorem delta_exact (m h : ℝ) (hh : 0 ≤ h) (hm : h < m) :
    m - √(m ^ 2 - h ^ 2) = h ^ 2 / (m + √(m ^ 2 - h ^ 2)) := by
  have hs : 0 ≤ m ^ 2 - h ^ 2 := by nlinarith
  have hsq := Real.sq_sqrt hs
  have hpos : 0 < m + √(m ^ 2 - h ^ 2) := by
    have := Real.sqrt_nonneg (m ^ 2 - h ^ 2); linarith
  rw [eq_div_iff hpos.ne']
  nlinarith [hsq]

/-- **P13, Theorem `thm:rem-bounds` (1).**
`R = δ - h²/(2m) = h⁴ / (2m (m + √(m² - h²))²)`. -/
theorem R_exact (m h : ℝ) (hh : 0 ≤ h) (hm : h < m) :
    m - h ^ 2 / (2 * m) - √(m ^ 2 - h ^ 2) = h ^ 4 / (2 * m * (m + √(m ^ 2 - h ^ 2)) ^ 2) := by
  have hm0 : 0 < m := lt_of_le_of_lt hh hm
  have hs : 0 ≤ m ^ 2 - h ^ 2 := by nlinarith
  have hsq := Real.sq_sqrt hs
  set s := √(m ^ 2 - h ^ 2) with hsdef
  have hpos : 0 < m + s := by have := Real.sqrt_nonneg (m ^ 2 - h ^ 2); linarith
  rw [eq_div_iff (by positivity)]
  field_simp
  nlinarith [hsq, hpos, hm0]

/-- **P13, Theorem `thm:rem-bounds` (2), lower bound on `δ`.** For `0 < h < m`:
`h²/(2m) < m - √(m² - h²)`. -/
theorem delta_lower (m h : ℝ) (hh : 0 < h) (hm : h < m) :
    h ^ 2 / (2 * m) < m - √(m ^ 2 - h ^ 2) := by
  have hm0 : 0 < m := lt_trans hh hm
  have hs : 0 ≤ m ^ 2 - h ^ 2 := by nlinarith
  have hslt : √(m ^ 2 - h ^ 2) < m := by
    rw [Real.sqrt_lt' hm0]; nlinarith
  rw [delta_exact m h hh.le hm]
  have hpos : 0 < m + √(m ^ 2 - h ^ 2) := by have := Real.sqrt_nonneg (m ^ 2 - h ^ 2); linarith
  apply div_lt_div_of_pos_left (by positivity) hpos (by linarith)

/-- **P13, Theorem `thm:rem-bounds` (2), lower bound on `R`.** For `0 < h < m`:
`h⁴/(8m³) < R(m,h)`. -/
theorem R_lower (m h : ℝ) (hh : 0 < h) (hm : h < m) :
    h ^ 4 / (8 * m ^ 3) < m - h ^ 2 / (2 * m) - √(m ^ 2 - h ^ 2) := by
  have hm0 : 0 < m := lt_trans hh hm
  have hslt : √(m ^ 2 - h ^ 2) < m := by
    rw [Real.sqrt_lt' hm0]; nlinarith
  rw [R_exact m h hh.le hm]
  have hpos : 0 < m + √(m ^ 2 - h ^ 2) := by have := Real.sqrt_nonneg (m ^ 2 - h ^ 2); linarith
  have hlt : 2 * m * (m + √(m ^ 2 - h ^ 2)) ^ 2 < 8 * m ^ 3 := by
    have : (m + √(m ^ 2 - h ^ 2)) ^ 2 < (2 * m) ^ 2 := by
      apply pow_lt_pow_left₀ (by linarith) hpos.le (by norm_num)
    nlinarith
  apply div_lt_div_of_pos_left (by positivity) (by positivity) hlt

/-- **P13, Theorem `thm:thresholds` (1).** For naturals `1 ≤ h < m`:
`(m-1)² ≤ m² - h²` iff `h² ≤ 2m - 1` (so `⌊√(ab)⌋ = m - 1` iff `h² ≤ 2m - 1`). -/
theorem floor_threshold (m h : ℕ) (hh : 1 ≤ h) (hm : h < m) :
    (m - 1) ^ 2 ≤ m ^ 2 - h ^ 2 ↔ h ^ 2 ≤ 2 * m - 1 := by
  have h1 : h ^ 2 < m ^ 2 := Nat.pow_lt_pow_left hm (by norm_num)
  have e : (m - 1) ^ 2 + (2 * m - 1) = m ^ 2 := by
    cases m with
    | zero => omega
    | succ k => simp; ring_nf; omega
  omega

/-- **P13, Theorem `thm:thresholds` (2).** For naturals `1 ≤ h < m`:
`m - √(m² - h²) < 1/2` iff `h² ≤ m - 1`. -/
theorem half_threshold (m h : ℕ) (hh : 1 ≤ h) (hm : h < m) :
    (m : ℝ) - √((m : ℝ) ^ 2 - (h : ℝ) ^ 2) < 1 / 2 ↔ h ^ 2 ≤ m - 1 := by
  have hm0 : (0 : ℝ) < m := by exact_mod_cast (lt_of_le_of_lt (Nat.zero_le h) hm)
  have hs : (0 : ℝ) ≤ (m : ℝ) ^ 2 - (h : ℝ) ^ 2 := by
    have : (h : ℝ) < m := by exact_mod_cast hm
    nlinarith [(Nat.cast_nonneg h : (0 : ℝ) ≤ h)]
  have hm1 : (1 : ℝ) ≤ m := by exact_mod_cast (show 1 ≤ m by omega)
  constructor
  · intro h1
    have h2 : (m : ℝ) - 1 / 2 < √((m : ℝ) ^ 2 - (h : ℝ) ^ 2) := by linarith
    have h3 : ((m : ℝ) - 1 / 2) ^ 2 < (m : ℝ) ^ 2 - (h : ℝ) ^ 2 := by
      have := Real.lt_sqrt (by linarith) |>.mp h2
      exact this
    have h4 : ((h ^ 2 : ℕ) : ℝ) < (m : ℝ) - 1 / 4 := by push_cast; nlinarith
    have h5 : (h ^ 2 : ℕ) < m := by
      have : ((h ^ 2 : ℕ) : ℝ) < (m : ℝ) := by linarith
      exact_mod_cast this
    omega
  · intro h1
    have h1' : ((h : ℝ)) ^ 2 ≤ (m : ℝ) - 1 := by
      have : (h ^ 2 : ℕ) ≤ m - 1 := h1
      have : ((h ^ 2 : ℕ) : ℝ) ≤ ((m - 1 : ℕ) : ℝ) := by exact_mod_cast this
      push_cast [Nat.cast_sub (show 1 ≤ m by omega)] at this; exact this
    have h3 : ((m : ℝ) - 1 / 2) ^ 2 < (m : ℝ) ^ 2 - (h : ℝ) ^ 2 := by nlinarith
    have h2 : (m : ℝ) - 1 / 2 < √((m : ℝ) ^ 2 - (h : ℝ) ^ 2) :=
      (Real.lt_sqrt (by linarith)).mpr h3
    linarith

/-- **P13, Theorem `thm:cf-periodic` (2), twin-prime exclusivity.** For an odd prime `p` and
`h ≥ 2`, `h² ∤ 2(p + h)`. -/
theorem twin_exclusivity (p h : ℕ) (hp : p.Prime) (hp2 : p ≠ 2) (hh : 2 ≤ h) :
    ¬ h ^ 2 ∣ 2 * (p + h) := by
  intro hd
  have hpodd : Odd p := hp.odd_of_ne_two hp2
  rcases Nat.even_or_odd h with he | ho
  · -- `4 ∣ h²` forces `2 ∣ p + h`, hence `p` even
    obtain ⟨t, rfl⟩ := he
    have h4 : 4 ∣ 2 * (p + (t + t)) := dvd_trans ⟨t ^ 2, by ring⟩ hd
    have : 2 ∣ p + (t + t) := by omega
    have : 2 ∣ p := by omega
    exact absurd (even_iff_two_dvd.mpr this) (Nat.not_even_iff_odd.mpr hpodd)
  · -- every prime factor `ℓ` of `h` divides `p`, so `h = p^e`; then contradiction
    have hd' : h ∣ 2 * (p + h) := dvd_trans (dvd_pow_self h (by norm_num)) hd
    have hcop2 : Nat.Coprime h 2 := (Nat.coprime_two_right).mpr ho
    have hdh : h ∣ p + h := hcop2.dvd_of_dvd_mul_left hd'
    have hdp : h ∣ p := (Nat.dvd_add_left (dvd_refl h)).mp hdh
    rcases (Nat.dvd_prime hp).mp hdp with h1 | hpe
    · omega
    · subst hpe
      -- `h² ∣ 2(h + h) = 4h` with `h` odd prime ⇒ `h ∣ 4`, impossible for odd `h ≥ 3`
      have : h * h ∣ h * 4 := by
        have e : 2 * (h + h) = h * 4 := by ring
        rw [← e, ← sq]; exact hd
      have h4 : h ∣ 4 := Nat.dvd_of_mul_dvd_mul_left (by omega) this
      have : h ≤ 4 := Nat.le_of_dvd (by norm_num) h4
      have hodd : h % 2 = 1 := Nat.odd_iff.mp ho
      interval_cases h
      · omega
      · norm_num at h4
      · omega

/-- **P13, Theorem `thm:slip-id` (2).** If `Z ∈ ℤ`, `Z = S + r` with `0 ≤ r < 1` and `S ∉ ℤ`, then
`Z = ⌈S⌉` (and `r = 1 - {S}`). -/
theorem slip_ceil (S r : ℝ) (Z : ℤ) (hZ : (Z : ℝ) = S + r) (hr0 : 0 ≤ r) (hr1 : r < 1)
    (hS : ∀ n : ℤ, S ≠ n) : Z = ⌈S⌉ := by
  have hr0' : 0 < r := by
    rcases lt_or_eq_of_le hr0 with h | h
    · exact h
    · exfalso; apply hS Z; rw [hZ, ← h, add_zero]
  symm
  rw [Int.ceil_eq_iff]
  constructor <;> linarith

/-- **P13, Theorem `thm:modelB-lock` (1).** If `c_k = b r_{k-1} + x_k - r_k` (`k ≥ 1`, `r_0 = 0`),
then `Σ_{k=1}^N c_k = Σ_{k=1}^N x_k + (b - 1) Σ_{k=1}^{N-1} r_k - r_N`. -/
theorem modelB_telescope (b : ℝ) (r x c : ℕ → ℝ) (hr0 : r 0 = 0)
    (hrec : ∀ k, c (k + 1) = b * r k + x (k + 1) - r (k + 1)) (N : ℕ) :
    ∑ k ∈ range (N + 1), c (k + 1) =
      ∑ k ∈ range (N + 1), x (k + 1) + (b - 1) * ∑ k ∈ range N, r (k + 1) - r (N + 1) := by
  induction N with
  | zero => simp [hrec, hr0]
  | succ N ih =>
    rw [sum_range_succ (fun k => c (k + 1)) (N + 1), ih, hrec (N + 1),
      sum_range_succ (fun k => x (k + 1)) (N + 1), sum_range_succ (fun k => r (k + 1)) N]
    ring

/-- **P13, Theorem `thm:sq-runs` (1).** For every `m ≥ 1` there is `a ≥ 1` with
`m² < 8a² < (m+3)²`. -/
theorem eight_trap (m : ℕ) (hm : 1 ≤ m) : ∃ a, 1 ≤ a ∧ m ^ 2 < 8 * a ^ 2 ∧ 8 * a ^ 2 < (m + 3) ^ 2 := by
  set s := Nat.sqrt (m ^ 2 / 8)
  have hs1 : s * s ≤ m ^ 2 / 8 := Nat.sqrt_le _
  have hs2 : m ^ 2 / 8 < (s + 1) * (s + 1) := Nat.lt_succ_sqrt _
  refine ⟨s + 1, by omega, ?_, ?_⟩
  · have := Nat.div_add_mod (m ^ 2) 8
    have : m ^ 2 % 8 < 8 := Nat.mod_lt _ (by norm_num)
    nlinarith
  · have h8 : 8 * (s * s) ≤ m ^ 2 := by
      have := Nat.div_mul_le_self (m ^ 2) 8; nlinarith
    -- `64 s² ≤ 8 m² < 9 m²` gives `8 s < 3 m`
    have h3 : 8 * s < 3 * m := by
      by_contra hc; push Not at hc
      have : (3 * m) ^ 2 ≤ (8 * s) ^ 2 := Nat.pow_le_pow_left hc 2
      nlinarith
    nlinarith

/-- **P13, Theorem `thm:sq-runs` (1).** `8 a²` is never a perfect square for `a ≥ 1`. -/
theorem eight_sq_not_square (a c : ℕ) (ha : 1 ≤ a) : 8 * a ^ 2 ≠ c ^ 2 := by
  intro h
  have hc : c ≠ 0 := by rintro rfl; simp at h; omega
  have ha0 : a ≠ 0 := by omega
  have h2 : (8 * a ^ 2).factorization 2 = (c ^ 2).factorization 2 := by rw [h]
  rw [Nat.factorization_mul (by norm_num) (pow_ne_zero _ ha0), Nat.factorization_pow,
    Nat.factorization_pow] at h2
  simp only [Finsupp.coe_add, Finsupp.coe_smul, Pi.add_apply, Pi.smul_apply, smul_eq_mul] at h2
  have h8 : (8 : ℕ).factorization 2 = 3 := by
    rw [show (8 : ℕ) = 2 ^ 3 by norm_num, Nat.Prime.factorization_pow Nat.prime_two]; simp
  rw [h8] at h2
  omega

end Ceexp.P13
