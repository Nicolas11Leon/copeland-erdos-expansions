import Mathlib
import LeanFormalizacion.P8

/-!
# P17 — Positional stretching, Engel cascades, Liouville transitions, modular thermometry

Formalized (labels of `papers/positional-stretching-and-modular-thermometry/…thermometry.tex`,
commit `b4427dc`):

* `thm:power-cascade`, the Engel step: if `e x = 1 + x'` with `0 < x'` and `(e - 1) x' < 1`, then
  `⌈1/x⌉ = e` and the next remainder is `x'` (`engel_step_eq`); the leading-term identity
  `c b^{G-1} · r b^{-G} = 1` for `b = c r` (`leading_term`); and the Case A geometric bound
  `Σ_{s=1}^{N} r^{s-1} b^{-s} < 1/(b - r) ≤ 1/2` (`caseA_bound`).
* `prop:thermometer` (1): `f_b(2^k) = 0` for even `b` and `f_3(2^k) = 1` (`thermo_even`,
  `thermo_three`, via P8); (2) Fermat collapse `f_b(p) = b` for primes `p > b` (`fermat_collapse`).
-/

namespace Ceexp.P17

open Finset

/-- **P17, Theorem `thm:power-cascade`, Engel step.** If `e ≥ 1`, `e x = 1 + x'`, `0 < x'` and
`(e - 1) x' < 1`, then `⌈1/x⌉ = e` and `e x - 1 = x'`. -/
theorem engel_step_eq (e : ℕ) (he : 1 ≤ e) (x x' : ℝ) (hrel : (e : ℝ) * x = 1 + x') (hx' : 0 < x')
    (hlt : ((e : ℝ) - 1) * x' < 1) : ⌈1 / x⌉ = e ∧ (e : ℝ) * x - 1 = x' := by
  have he' : (1 : ℝ) ≤ e := by exact_mod_cast he
  have hx : 0 < x := by
    have : 0 < (e : ℝ) * x := by linarith
    exact pos_of_mul_pos_right this (by linarith)
  refine ⟨?_, by linarith⟩
  rw [Int.ceil_eq_iff]
  push_cast
  constructor
  · -- `e - 1 < 1/x`  ⇔  `(e - 1) x < 1`  ⇔  `x' < x`, which follows from `(e-1) x' < 1`
    rw [lt_div_iff₀ hx]
    nlinarith
  · rw [div_le_iff₀ hx]; nlinarith

/-- **P17, Theorem `thm:power-cascade`, leading term.** For `b = c r` and `G ≥ 1`:
`(c b^{G-1}) · (r b^{-G}) = 1`. -/
theorem leading_term (c r G : ℕ) (hc : 1 ≤ c) (hr : 1 ≤ r) (hG : 1 ≤ G) :
    ((c : ℝ) * ((c * r : ℕ) : ℝ) ^ (G - 1)) * ((r : ℝ) * ((((c * r : ℕ) : ℝ) ^ G)⁻¹)) = 1 := by
  have hb : (0 : ℝ) < ((c * r : ℕ) : ℝ) := by
    have : 1 ≤ c * r := Nat.one_le_iff_ne_zero.mpr (by positivity)
    exact_mod_cast (show 0 < c * r by omega)
  have e : ((c * r : ℕ) : ℝ) ^ G = ((c * r : ℕ) : ℝ) ^ (G - 1) * ((c * r : ℕ) : ℝ) := by
    rw [← pow_succ]; congr 1; omega
  rw [e]
  have h1 : ((c * r : ℕ) : ℝ) ^ (G - 1) ≠ 0 := pow_ne_zero _ hb.ne'
  field_simp
  push_cast; ring

/-- **P17, Theorem `thm:power-cascade`, Case A bound.** For `1 ≤ r` and `b ≥ r + 2`:
`Σ_{s=1}^{N} r^{s-1} b^{-s} < 1/(b - r) ≤ 1/2`. -/
theorem caseA_bound (b r : ℝ) (hr : 1 ≤ r) (hb : r + 2 ≤ b) (N : ℕ) :
    ∑ s ∈ range N, r ^ s * (b ^ (s + 1))⁻¹ < 1 / (b - r) ∧ 1 / (b - r) ≤ 1 / 2 := by
  have hb0 : 0 < b := by linarith
  have hbr : 0 < b - r := by linarith
  have hgeom : ∀ N, ∑ s ∈ range N, r ^ s * (b ^ (s + 1))⁻¹ = (1 - r ^ N / b ^ N) / (b - r) := by
    intro N
    induction N with
    | zero => simp
    | succ N ih =>
      rw [sum_range_succ, ih]
      have hbN : 0 < b ^ N := pow_pos hb0 N
      field_simp
      ring
  constructor
  · rw [hgeom]
    have : 0 < r ^ N / b ^ N := div_pos (pow_pos (by linarith) N) (pow_pos hb0 N)
    rw [div_lt_div_iff_of_pos_right hbr]; linarith
  · rw [div_le_div_iff₀ hbr (by norm_num)]; linarith

/-- **P17, Proposition `prop:thermometer` (1).** For even `b` and `k ≥ 1`, `b^{2^k} mod 2^k = 0`. -/
theorem thermo_even (b k : ℕ) (hb : 2 ∣ b) : b ^ 2 ^ k % 2 ^ k = 0 := by
  have h := Ceexp.P8.divisible_boundary 2 b k 1 (le_refl 2) hb (le_refl 1)
  rw [mul_one] at h
  exact Nat.mod_eq_zero_of_dvd h

/-- **P17, Proposition `prop:thermometer` (1).** For `k ≥ 1`, `3^{2^k} mod 2^k = 1`, so the
normalized value is `2^{-k}` (sample mean `(1 - 2^{-50})/50` over `1 ≤ k ≤ 50`). -/
theorem thermo_three (k : ℕ) (hk : 1 ≤ k) : 3 ^ 2 ^ k % 2 ^ k = 1 :=
  Ceexp.P8.two_adic_f 3 (by decide) k hk

/-- **P17, Proposition `prop:thermometer` (2).** For a prime `p > b`, `b^p mod p = b`. -/
theorem fermat_collapse (b p : ℕ) (hp : p.Prime) (hbp : b < p) : b ^ p % p = b := by
  have := Fact.mk hp
  have h : ((b ^ p : ℕ) : ZMod p) = (b : ZMod p) := by push_cast; exact ZMod.pow_card _
  rw [ZMod.natCast_eq_natCast_iff'] at h
  rw [h, Nat.mod_eq_of_lt hbp]

end Ceexp.P17
