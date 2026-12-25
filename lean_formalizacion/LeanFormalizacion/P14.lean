import Mathlib

/-!
# P14 — Polytope volumes, arithmetic Borwein integrals, anti-randomness invariants, polygon locking

Formalized (labels of `papers/polytope-volumes-borwein-integrals-and-polygon-locking/…locking.tex`,
commit `b4427dc`):

* `lem:demi` (1), disjointness of the corner simplices: for `x ∈ [0,1]^s` and `0/1` vertices `v ≠ w`
  differing in at least two coordinates, `Σ|x_i - v_i| + Σ|x_i - w_i| ≥ 2` (`corner_disjoint`).
* `thm:polytopes` (4), the identity `2^k (k!)² / (2k+1)! = k!/(2k+1)!!` (`hub_volume_identity`).
* `thm:borwein` (1), the single-term evaluations `1 - B(2,3,5) = 1/21600`,
  `1 - B(2,3,6,18) = 1/31104` and the critical sum `1/2 + 1/3 + 1/6 = 1` (`borwein_deficits`).
* `thm:antirandom` (1), the segment integral `∫₀¹ ((1-t)a + tb)² dt = (a² + ab + b²)/3` and the
  identity `(a²+ab+b²)/3 = (a²+b²)/2 - (a-b)²/6` (`disk_segment`, `disk_mssd`).
* `thm:antirandom` (3), the descent identity `c_k = 1 ⇔ r_k < r_{k-1}` (`carry_iff_descent`).
* `thm:polygon`, the deficit bound `0 < 1 - (n/2π) sin(2π/n) < 2π²/(3n²)` (`polygon_deficit`) and the
  telescoping identity `Z(N) = Σ (1 - a_k) + r_N` (`polygon_telescope`).
-/

namespace Ceexp.P14

open Real Finset
open scoped Nat

/-- **P14, Lemma `lem:demi` (1).** For `x ∈ [0,1]^s` and vertices `v, w ∈ {0,1}^s` differing in at
least two coordinates, `Σ |x_i - v_i| + Σ |x_i - w_i| ≥ 2`; hence the open corner simplices at
distinct odd vertices are disjoint. -/
theorem corner_disjoint {s : ℕ} (x : Fin s → ℝ) (hx : ∀ i, 0 ≤ x i ∧ x i ≤ 1)
    (v w : Fin s → Bool) (hvw : 2 ≤ (univ.filter (fun i => v i ≠ w i)).card) :
    2 ≤ ∑ i, |x i - (if v i then 1 else 0)| + ∑ i, |x i - (if w i then 1 else 0)| := by
  rw [← sum_add_distrib]
  set D := univ.filter (fun i => v i ≠ w i)
  have hterm : ∀ i, (if v i ≠ w i then (1 : ℝ) else 0) ≤
      |x i - (if v i then 1 else 0)| + |x i - (if w i then 1 else 0)| := by
    intro i
    obtain ⟨h0, h1⟩ := hx i
    by_cases h : v i ≠ w i
    · rw [if_pos h]
      cases hv : v i <;> cases hw : w i <;> simp_all [abs_of_nonneg, abs_of_nonpos] <;>
        · rw [abs_of_nonneg h0, abs_of_nonpos (by linarith)]; linarith
    · rw [if_neg h]; positivity
  calc (2 : ℝ) ≤ (D.card : ℝ) := by exact_mod_cast hvw
    _ = ∑ i, (if v i ≠ w i then (1 : ℝ) else 0) := by
        rw [sum_ite, sum_const_zero, add_zero, sum_const, nsmul_eq_mul, mul_one]
    _ ≤ _ := sum_le_sum (fun i _ => hterm i)

/-- **P14, Theorem `thm:polytopes` (4).** `2^k (k!)² · (2k+1)!! = k! · (2k+1)!`, i.e.
`2^k (k!)² / (2k+1)! = k! / (2k+1)!!`. -/
theorem hub_volume_identity (k : ℕ) :
    2 ^ k * (k.factorial) ^ 2 * (2 * k + 1)‼ = k.factorial * (2 * k + 1).factorial := by
  have h1 : (2 * k + 1).factorial = (2 * k + 1)‼ * (2 * k)‼ := Nat.factorial_eq_mul_doubleFactorial _
  rw [h1, Nat.doubleFactorial_two_mul]
  ring

/-- **P14, Theorem `thm:borwein` (1).** Single-term (first-crossing) evaluations of the
Borwein–Borwein formula: `1 - B(2,3,5) = (2·3·5)/(2²·3!)·(1/30)³ = 1/21600` and
`1 - B(2,3,6,18) = (2·3·6·18)/(2³·4!)·(1/18)⁴ = 1/31104 = 2⁻⁷ 3⁻⁵`; and `1/2 + 1/3 + 1/6 = 1`. -/
theorem borwein_deficits :
    ((2 * 3 * 5 : ℚ) / (2 ^ 2 * 6)) * (1 / 2 + 1 / 3 + 1 / 5 - 1) ^ 3 = 1 / 21600 ∧
      ((2 * 3 * 6 * 18 : ℚ) / (2 ^ 3 * 24)) * (1 / 2 + 1 / 3 + 1 / 6 + 1 / 18 - 1) ^ 4 = 1 / 31104 ∧
      (1 / 31104 : ℚ) = 1 / (2 ^ 7 * 3 ^ 5) ∧ (1 / 2 + 1 / 3 + 1 / 6 : ℚ) = 1 := by
  norm_num

/-- **P14, Theorem `thm:antirandom` (1), segment integral.**
`∫₀¹ ((1 - t) a + t b)² dt = (a² + ab + b²)/3`. -/
theorem disk_segment (a b : ℝ) :
    ∫ t in (0 : ℝ)..1, ((1 - t) * a + t * b) ^ 2 = (a ^ 2 + a * b + b ^ 2) / 3 := by
  have e : (fun t : ℝ => ((1 - t) * a + t * b) ^ 2) =
      fun t => a ^ 2 + (2 * a * (b - a)) * t + (b - a) ^ 2 * t ^ 2 := by
    funext t; ring
  rw [e, intervalIntegral.integral_add, intervalIntegral.integral_add, intervalIntegral.integral_const,
    intervalIntegral.integral_const_mul, intervalIntegral.integral_const_mul, integral_id, integral_pow]
  · norm_num; ring
  all_goals first
    | exact intervalIntegrable_const
    | exact (continuous_const.mul continuous_id).intervalIntegrable _ _
    | exact (continuous_const.mul (continuous_pow 2)).intervalIntegrable _ _
    | exact (continuous_const.add (continuous_const.mul continuous_id)).intervalIntegrable _ _

/-- **P14, Theorem `thm:antirandom` (1).** `(a² + ab + b²)/3 = (a² + b²)/2 - (a - b)²/6`, which
summed over segments gives `V_disk/π = E^tr[X²] - MSSD/6`. -/
theorem disk_mssd (a b : ℝ) : (a ^ 2 + a * b + b ^ 2) / 3 = (a ^ 2 + b ^ 2) / 2 - (a - b) ^ 2 / 6 := by
  ring

/-- **P14, Theorem `thm:antirandom` (3), descent identity.** If `r, X ∈ [0,1)`, `c = ⌊r + X⌋` and
`r' = r + X - c`, then `c = 1 ↔ r' < r`. -/
theorem carry_iff_descent (r X : ℝ) (hr0 : 0 ≤ r) (hr1 : r < 1) (hX0 : 0 ≤ X) (hX1 : X < 1) :
    (⌊r + X⌋ = 1 ↔ r + X - ⌊r + X⌋ < r) := by
  have hlo : 0 ≤ r + X := by linarith
  have hhi : r + X < 2 := by linarith
  have hfl : ⌊r + X⌋ = 0 ∨ ⌊r + X⌋ = 1 := by
    have h0 : 0 ≤ ⌊r + X⌋ := Int.floor_nonneg.mpr hlo
    have h1 : ⌊r + X⌋ < 2 := Int.floor_lt.mpr (by exact_mod_cast hhi)
    omega
  rcases hfl with h | h <;> rw [h] <;> push_cast
  · constructor
    · intro h'; exact absurd h' (by norm_num)
    · intro h'; linarith
  · constructor
    · intro _; linarith
    · intro _; trivial

/-- **P14, Theorem `thm:polygon`, deficit bound.** For every integer `n ≥ 3`,
`0 < 1 - (n/(2π)) sin(2π/n) < 2π²/(3n²)`. -/
theorem polygon_deficit (n : ℕ) (hn : 3 ≤ n) :
    0 < 1 - (n / (2 * π)) * Real.sin (2 * π / n) ∧
      1 - (n / (2 * π)) * Real.sin (2 * π / n) < 2 * π ^ 2 / (3 * n ^ 2) := by
  have hn0 : (0 : ℝ) < n := by exact_mod_cast (show 0 < n by omega)
  have hx : 0 < 2 * π / n := by positivity
  have hlt := Real.sin_lt hx
  have hgt := Real.sin_gt_sub_cube hx
  have hc : 0 < (n : ℝ) / (2 * π) := by positivity
  constructor
  · have : (n / (2 * π)) * Real.sin (2 * π / n) < (n / (2 * π)) * (2 * π / n) :=
      mul_lt_mul_of_pos_left hlt hc
    have e : (n / (2 * π)) * (2 * π / n) = 1 := by field_simp
    linarith
  · have : (n / (2 * π)) * ((2 * π / n) - (2 * π / n) ^ 3 / 6) <
        (n / (2 * π)) * Real.sin (2 * π / n) := mul_lt_mul_of_pos_left hgt hc
    have e : (n / (2 * π)) * ((2 * π / n) - (2 * π / n) ^ 3 / 6) = 1 - 2 * π ^ 2 / (3 * n ^ 2) := by
      field_simp; ring
    linarith

/-- **P14, Theorem `thm:polygon`, telescoping.** For the Model A chain `c_k = a_k + r_{k-1} - r_k`
(`r_0 = 0`), the number of slips is `Z(N) = Σ_{k ≤ N} (1 - c_k) = Σ_{k ≤ N} (1 - a_k) + r_N`. -/
theorem polygon_telescope (a r c : ℕ → ℝ) (hr0 : r 0 = 0)
    (hrec : ∀ k, c (k + 1) = r k + a (k + 1) - r (k + 1)) (N : ℕ) :
    ∑ k ∈ range N, (1 - c (k + 1)) = ∑ k ∈ range N, (1 - a (k + 1)) + r N := by
  induction N with
  | zero => simp [hr0]
  | succ N ih =>
    rw [sum_range_succ, ih, sum_range_succ, hrec N]; ring

end Ceexp.P14
