import Mathlib

/-!
# P9 — Retrospective Sigma–Delta duality, Class-I hyperuniformity, `d`-th root polygonal stars

Formalized (labels of `papers/sigmadelta-hyperuniformity-droot-stars/…droot-stars.tex`, commit `b4427dc`):

* `thm:duality` (1) finite retrospective identity (`retro_identity`) and (3) dynamical uniqueness
  (`dyn_uniqueness`).
* `thm:hyperuniformity` (1) Model A telescoping bound (`modelA_telescope`) and the window-sum
  rearrangement used in (2) (`window_sum`).
* `thm:block-poly`: the integral formula for `P_d(k)` (`block_poly_integral`) and the cumulative
  identity (2) (`block_poly_sum`).
* `thm:trichotomy` (1)–(2): `rad(n)`-periodicity `(m + R)^n ≡ m^n (mod n)` (`period_core`), the
  half-shift for even `d` (`even_half_shift`), and the Korselt step criterion (`korselt_step`).
* `prop:zcyc-nonvanishing`: the LTE invariance of the local factor (`local_factor_invariance`) and
  the 2-adic evaluation `y^n ≡ 1 (mod 2^a)` for odd `y` (`two_adic_unit`).
-/

namespace Ceexp.P9

open Finset

/-- **P9, Theorem `thm:duality` (1).** If `c_k - u_k = b r_{k-1} - r_k` for all `k ≥ 1` and `b ≠ 0`,
then `r_k = Σ_{j=1}^{M} (c_{k+j} - u_{k+j}) / b^j + r_{k+M} / b^M`. -/
theorem retro_identity {K : Type*} [Field K] (b : K) (hb : b ≠ 0) (r c u : ℕ → K)
    (hrec : ∀ k, c (k + 1) - u (k + 1) = b * r k - r (k + 1)) (k M : ℕ) :
    r k = (∑ j ∈ range M, (c (k + j + 1) - u (k + j + 1)) / b ^ (j + 1)) + r (k + M) / b ^ M := by
  induction M with
  | zero => simp
  | succ M ih =>
    rw [ih, sum_range_succ, hrec (k + M)]
    have hbM : b ^ M ≠ 0 := pow_ne_zero _ hb
    field_simp
    rw [show k + (M + 1) = k + M + 1 by ring]
    ring

/-- **P9, Theorem `thm:duality` (3).** If `r'_k = r_k + (c_k - c'_k)` with integers `c_k ≠ c'_k` and
`r_k ∈ [0, 1)`, then `r'_k ∉ [0, 1)`. -/
theorem dyn_uniqueness (r : ℝ) (c c' : ℤ) (hr0 : 0 ≤ r) (hr1 : r < 1) (hcc : c ≠ c') :
    ¬ (0 ≤ r + (c - c') ∧ r + (c - c') < 1) := by
  rintro ⟨h0, h1⟩
  rcases lt_or_gt_of_ne hcc with h | h
  · have : (c : ℝ) - c' ≤ -1 := by
      have : c - c' ≤ -1 := by omega
      exact_mod_cast this
    linarith
  · have : (1 : ℝ) ≤ c - c' := by
      have : 1 ≤ c - c' := by omega
      exact_mod_cast this
    linarith

/-- **P9, Theorem `thm:hyperuniformity` (1).** At `b = 1`, `Σ_{k=1}^{N} (c_k - u_k) = r_0 - r_N`,
which lies in `(-1, 1)` whenever all `r_k ∈ [0, 1)`. -/
theorem modelA_telescope (r c u : ℕ → ℝ) (hrec : ∀ k, c (k + 1) - u (k + 1) = r k - r (k + 1))
    (hr : ∀ k, 0 ≤ r k ∧ r k < 1) (N : ℕ) :
    ∑ k ∈ range N, (c (k + 1) - u (k + 1)) = r 0 - r N ∧
      -1 < r 0 - r N ∧ r 0 - r N < 1 := by
  have hsum : ∑ k ∈ range N, (c (k + 1) - u (k + 1)) = r 0 - r N := by
    simp_rw [hrec]; exact sum_range_sub' r N
  refine ⟨hsum, ?_, ?_⟩ <;> linarith [hr 0, hr N]

/-- **P9, Theorem `thm:hyperuniformity` (2), rearrangement.**
`Σ_{k=m+1}^{m+L} (b x_{k-1} - x_k) = b x_m + (b - 1) Σ_{j=m+1}^{m+L-1} x_j - x_{m+L}` (`L ≥ 1`). -/
theorem window_sum (b : ℝ) (x : ℕ → ℝ) (m L : ℕ) :
    ∑ i ∈ range (L + 1), (b * x (m + i) - x (m + i + 1)) =
      b * x m + (b - 1) * ∑ i ∈ range L, x (m + i + 1) - x (m + L + 1) := by
  induction L with
  | zero => simp
  | succ L ih =>
    rw [sum_range_succ, ih, sum_range_succ]
    rw [show m + (L + 1) = m + L + 1 by ring]
    ring

/-- `P_d(k)` in closed form. -/
noncomputable def Pd (d : ℕ) (k : ℝ) : ℝ :=
  (d : ℝ) / (d + 1) * ((k + 1) ^ (d + 1) - k ^ (d + 1)) - k * ((k + 1) ^ d - k ^ d) - 1 / 2

lemma pow_rpow_aux (x : ℝ) (hx : 0 ≤ x) (d : ℕ) (hd : 1 ≤ d) :
    (x ^ d) ^ ((1 : ℝ) / d + 1) = x ^ (d + 1) := by
  have hd0 : (d : ℝ) ≠ 0 := by positivity
  rw [← Real.rpow_natCast x d, ← Real.rpow_mul hx, ← Real.rpow_natCast x (d + 1)]
  congr 1; push_cast; field_simp; ring

/-- **P9, Theorem `thm:block-poly`, definition of `P_d`.** For `d ≥ 1` and `k ≥ 0`,
`∫_{k^d}^{(k+1)^d} (x^{1/d} - k) dx - 1/2 = P_d(k)` (closed form). -/
theorem block_poly_integral (d : ℕ) (hd : 1 ≤ d) (k : ℝ) (hk : 0 ≤ k) :
    (∫ x in (k ^ d)..((k + 1) ^ d), (x ^ ((1 : ℝ) / d) - k)) - 1 / 2 = Pd d k := by
  have hr : (-1 : ℝ) < 1 / d := by have : (0 : ℝ) < 1 / d := by positivity
                                   linarith
  rw [intervalIntegral.integral_sub (intervalIntegral.intervalIntegrable_rpow' hr)
      intervalIntegrable_const, integral_rpow (Or.inl hr), intervalIntegral.integral_const,
      pow_rpow_aux (k + 1) (by linarith) d hd, pow_rpow_aux k hk d hd]
  unfold Pd
  have hd0 : (d : ℝ) ≠ 0 := by positivity
  have hd1 : (1 : ℝ) / d + 1 ≠ 0 := by positivity
  simp only [smul_eq_mul]
  field_simp
  ring

/-- **P9, Theorem `thm:block-poly` (2).**
`Σ_{k=0}^{m-1} P_d(k) = Σ_{k=1}^{m} k^d - m^{d+1}/(d+1) - m/2`. -/
theorem block_poly_sum (d m : ℕ) :
    ∑ k ∈ range m, Pd d k =
      ∑ k ∈ range m, ((k : ℝ) + 1) ^ d - (m : ℝ) ^ (d + 1) / (d + 1) - m / 2 := by
  induction m with
  | zero => simp
  | succ m ih =>
    rw [sum_range_succ, ih, sum_range_succ]
    unfold Pd
    push_cast
    field_simp
    ring

/-- **P9, Theorem `thm:trichotomy` (1), periodicity core.** If every prime divisor of `n ≥ 1`
divides `R`, then `(m + R)^n ≡ m^n (mod n)` for every integer `m`. -/
theorem period_core (n : ℕ) (hn : n ≠ 0) (R m : ℤ)
    (hR : ∀ q : ℕ, q.Prime → q ∣ n → (q : ℤ) ∣ R) :
    (n : ℤ) ∣ (m + R) ^ n - m ^ n := by
  set x := (m + R) ^ n - m ^ n with hx
  rcases eq_or_ne x 0 with h0 | h0
  · rw [h0]; exact dvd_zero _
  rw [← Int.dvd_natAbs, Int.natCast_dvd_natCast]
  have hxa : x.natAbs ≠ 0 := Int.natAbs_ne_zero.mpr h0
  refine (Nat.factorization_prime_le_iff_dvd hn hxa).mp ?_
  intro q hq
  by_cases hqn : q ∣ n
  · set e := n.factorization q
    obtain ⟨t, ht⟩ := Nat.ordProj_dvd n q
    have hqR : ((q : ℕ) : ℤ) ∣ (m + R) - m := by rw [add_sub_cancel_left]; exact hR q hq hqn
    have h1 := dvd_sub_pow_of_dvd_sub hqR e
    have h2 : (m + R) ^ q ^ e - m ^ q ^ e ∣ x := by
      rw [hx]
      conv_rhs => rw [ht, pow_mul, pow_mul]
      exact sub_dvd_pow_sub_pow _ _ _
    have h3 : ((q ^ e : ℕ) : ℤ) ∣ x := by
      push_cast
      exact dvd_trans (pow_dvd_pow _ (Nat.le_succ e)) (dvd_trans h1 h2)
    have h4 : q ^ e ∣ x.natAbs := by
      rw [← Int.natCast_dvd_natCast, Int.natCast_natAbs]; exact (dvd_abs _ _).mpr h3
    exact (hq.pow_dvd_iff_le_factorization hxa).mp h4
  · rw [Nat.factorization_eq_zero_of_not_dvd hqn]; exact Nat.zero_le _

/-- `Φ_d(m) mod 1` representative: `-m^n/n - m/2` (`n = d + 1`). -/
noncomputable def Phi (n : ℕ) (m : ℤ) : ℚ := -((m : ℚ) ^ n) / n - m / 2

/-- **P9, Theorem `thm:trichotomy` (2), half-shift.** For odd `n` and odd `R` divisible by every
prime factor of `n`: `Φ(m + R) - Φ(m) ≡ 1/2 (mod 1)`. -/
theorem even_half_shift (n : ℕ) (hn : n ≠ 0) (R m : ℤ)
    (hR : ∀ q : ℕ, q.Prime → q ∣ n → (q : ℤ) ∣ R) (hRodd : Odd R) :
    ∃ z : ℤ, Phi n (m + R) - Phi n m = 1 / 2 + z := by
  obtain ⟨w, hw⟩ := period_core n hn R m hR
  obtain ⟨s, hs⟩ := hRodd
  refine ⟨-w - s - 1, ?_⟩
  unfold Phi
  have hn0 : (n : ℚ) ≠ 0 := by exact_mod_cast hn
  have hw' : ((m + R : ℤ) : ℚ) ^ n - (m : ℚ) ^ n = n * w := by exact_mod_cast hw
  push_cast at hw' ⊢
  rw [hs]; push_cast
  field_simp
  rw [hs] at hw'; push_cast at hw'
  linear_combination (-2) * hw'

/-- **P9, Theorem `thm:trichotomy` (2), Korselt step criterion.** The step `Φ(m+1) - Φ(m)` is
constant mod 1, i.e. `Φ(m) ≡ m (n-2)/(2n)` for all `m`, iff `n ∣ m^n - m` for all `m`. -/
theorem korselt_step (n : ℕ) (hn : n ≠ 0) :
    (∀ m : ℤ, ∃ z : ℤ, Phi n m - m * ((n : ℚ) - 2) / (2 * n) = z) ↔
      ∀ m : ℤ, (n : ℤ) ∣ m ^ n - m := by
  have hn0 : (n : ℚ) ≠ 0 := by exact_mod_cast hn
  have key : ∀ m : ℤ, Phi n m - m * ((n : ℚ) - 2) / (2 * n) = -(((m : ℚ) ^ n - m) / n) - m := by
    intro m; unfold Phi; field_simp; ring
  constructor
  · intro h m
    obtain ⟨z, hz⟩ := h m
    rw [key] at hz
    refine ⟨-z - m, ?_⟩
    have : ((m : ℚ) ^ n - m) = n * (-z - m) := by
      field_simp at hz; push_cast; linear_combination (-1) * hz
    exact_mod_cast this
  · intro h m
    obtain ⟨w, hw⟩ := h m
    refine ⟨-w - m, ?_⟩
    rw [key]
    have hw' : ((m : ℚ) ^ n - m) = n * w := by exact_mod_cast hw
    rw [hw']; push_cast; field_simp

/-- **P9, Proposition `prop:zcyc-nonvanishing`, LTE invariance.** If `q ∣ y - y'` and `q^e ∣ n`,
then `q^{e+1} ∣ y^n - y'^n`; in particular `y^n mod q^e` depends only on `y mod q`. -/
theorem local_factor_invariance (q e n : ℕ) (y y' : ℤ) (hqy : (q : ℤ) ∣ y - y') (hqn : q ^ e ∣ n) :
    (q : ℤ) ^ (e + 1) ∣ y ^ n - y' ^ n := by
  obtain ⟨t, rfl⟩ := hqn
  have h1 := dvd_sub_pow_of_dvd_sub hqy e
  refine dvd_trans h1 ?_
  rw [pow_mul, pow_mul]
  exact sub_dvd_pow_sub_pow _ _ _

/-- **P9, Theorem `thm:trichotomy` (3) / Proposition `prop:zcyc-nonvanishing`, 2-adic factor.**
For odd `y`, `a ≥ 1` and `2^{a-1} ∣ n`: `y^n ≡ 1 (mod 2^a)`. -/
theorem two_adic_unit (y a n : ℕ) (hy : Odd y) (ha : 1 ≤ a) (hn : 2 ^ (a - 1) ∣ n) :
    y ^ n ≡ 1 [MOD 2 ^ a] := by
  have hcop : Nat.Coprime y (2 ^ a) := Nat.Coprime.pow_right _ (Nat.coprime_two_right.mpr hy)
  have ht : Nat.totient (2 ^ a) = 2 ^ (a - 1) := by
    rw [Nat.totient_prime_pow Nat.prime_two (by omega)]; simp
  obtain ⟨t, rfl⟩ := hn
  rw [pow_mul]
  have := Nat.ModEq.pow_totient hcop
  rw [ht] at this
  simpa using this.pow t

end Ceexp.P9
