import Mathlib

/-!
# P15 — Carry-free radical embeddings into the Copeland–Erdős scale

Formalized (labels of `papers/radical-copeland-erdos-embeddings/radical-copeland-erdos-embeddings.tex`,
commit `b4427dc`):

* `thm:valuation` (1), the telescoping tail bound in finite form (`tail_bound`), and (2) the
  lcm/gcd valuation identity for any weight on primes (`lcm_gcd_identity`, via
  `primeFactors_lcm`).
* `thm:hyperuniform` (1), the per-prime count `Σ_{n ≤ L} p·1_{p ∣ n} = L - (L mod p)`
  (`prime_block_count`).
* `thm:Lb-expansions` (1), the Engel step for non-decreasing digit sequences (`engel_step`).
* `cor:mersenne-fermat`, the ratio bounds (`mersenne_ratio`, `fermat_ratio`).
* `prop:universal-Lb-borwein` (2), the Borwein condition in finite form (`borwein_condition`).
-/

namespace Ceexp.P15

open Finset

/-- **P15, Theorem `thm:valuation` (1), finite form.** If `L_j ≥ 1`, `S_j = S_{j-1} + L_j` and
`0 ≤ x_j ≤ b^{L_j} - 1` (`b > 1`), then `Σ_{j=k+1}^{k+N} x_j b^{-S_j} ≤ b^{-S_k} - b^{-S_{k+N}}`;
in particular every finite tail is `< b^{-S_k}`. -/
theorem tail_bound (b : ℝ) (hb : 1 < b) (S L : ℕ → ℕ) (hS : ∀ j, S (j + 1) = S j + L (j + 1))
    (x : ℕ → ℝ) (hx0 : ∀ j, 0 ≤ x j) (hx : ∀ j, x j ≤ b ^ L j - 1) (k N : ℕ) :
    ∑ i ∈ range N, x (k + i + 1) * (b ^ S (k + i + 1))⁻¹ ≤ (b ^ S k)⁻¹ - (b ^ S (k + N))⁻¹ := by
  have hb0 : 0 < b := by linarith
  induction N with
  | zero => simp
  | succ N ih =>
    rw [sum_range_succ]
    have hstep : x (k + N + 1) * (b ^ S (k + N + 1))⁻¹ ≤
        (b ^ S (k + N))⁻¹ - (b ^ S (k + N + 1))⁻¹ := by
      rw [hS (k + N), pow_add]
      have hp1 : 0 < b ^ S (k + N) := pow_pos hb0 _
      have hp2 : 0 < b ^ L (k + N + 1) := pow_pos hb0 _
      rw [mul_inv, show (b ^ S (k + N))⁻¹ - (b ^ S (k + N))⁻¹ * (b ^ L (k + N + 1))⁻¹ =
        (b ^ S (k + N))⁻¹ * (1 - (b ^ L (k + N + 1))⁻¹) by ring]
      have hx' := hx (k + N + 1)
      have : x (k + N + 1) * (b ^ L (k + N + 1))⁻¹ ≤ 1 - (b ^ L (k + N + 1))⁻¹ := by
        rw [show 1 - (b ^ L (k + N + 1))⁻¹ = (b ^ L (k + N + 1) - 1) * (b ^ L (k + N + 1))⁻¹ by
          field_simp]
        exact mul_le_mul_of_nonneg_right hx' (inv_nonneg.mpr hp2.le)
      have hi : 0 ≤ (b ^ S (k + N))⁻¹ := inv_nonneg.mpr hp1.le
      nlinarith [mul_le_mul_of_nonneg_left this hi]
    rw [show k + (N + 1) = k + N + 1 by ring]
    linarith

/-- Prime factors of an lcm. -/
theorem primeFactors_lcm (a c : ℕ) (ha : a ≠ 0) (hc : c ≠ 0) :
    (Nat.lcm a c).primeFactors = a.primeFactors ∪ c.primeFactors := by
  ext p
  have hl : Nat.lcm a c ≠ 0 := Nat.lcm_ne_zero ha hc
  simp only [Nat.mem_primeFactors, mem_union]
  constructor
  · rintro ⟨hp, hd, -⟩
    have : p ∣ a * c := dvd_trans hd (Nat.lcm_dvd_mul a c)
    rcases hp.dvd_mul.mp this with h | h
    · exact Or.inl ⟨hp, h, ha⟩
    · exact Or.inr ⟨hp, h, hc⟩
  · rintro (⟨hp, h, -⟩ | ⟨hp, h, -⟩)
    · exact ⟨hp, dvd_trans h (Nat.dvd_lcm_left a c), hl⟩
    · exact ⟨hp, dvd_trans h (Nat.dvd_lcm_right a c), hl⟩

/-- **P15, Theorem `thm:valuation` (2).** For every weight `w` on primes, writing
`Φ(n) := Σ_{p ∣ n} w p`, one has `Φ(lcm(a,c)) + Φ(gcd(a,c)) = Φ(a) + Φ(c)`; in particular
`Φ(ac) = Φ(a) + Φ(c)` for coprime `a, c` (no carries). -/
theorem lcm_gcd_identity (w : ℕ → ℝ) (a c : ℕ) (ha : a ≠ 0) (hc : c ≠ 0) :
    ∑ p ∈ (Nat.lcm a c).primeFactors, w p + ∑ p ∈ (Nat.gcd a c).primeFactors, w p =
      ∑ p ∈ a.primeFactors, w p + ∑ p ∈ c.primeFactors, w p := by
  rw [primeFactors_lcm a c ha hc, Nat.primeFactors_gcd ha hc, sum_union_inter]

theorem coprime_additive (w : ℕ → ℝ) (a c : ℕ) (hac : Nat.Coprime a c) :
    ∑ p ∈ (a * c).primeFactors, w p = ∑ p ∈ a.primeFactors, w p + ∑ p ∈ c.primeFactors, w p := by
  rw [Nat.Coprime.primeFactors_mul hac, sum_union hac.disjoint_primeFactors]

/-- **P15, Theorem `thm:hyperuniform` (1), per-prime count.** For `p ≥ 1`,
`Σ_{n=1}^{L} p · 1_{p ∣ n} = L - (L mod p)`. -/
theorem prime_block_count (p L : ℕ) (hp : 1 ≤ p) :
    ∑ n ∈ Ioc 0 L, (if p ∣ n then p else 0) = L - L % p := by
  rw [← sum_filter, sum_const, smul_eq_mul, Nat.Ioc_filter_dvd_card_eq_div]
  have := Nat.div_add_mod L p
  rw [mul_comm]; omega

/-- **P15, Theorem `thm:Lb-expansions` (1), Engel step.** If `a ≥ 2` is an integer,
`0 ≤ x' < 1/(a-1)` and `x = (1 + x')/a`, then `⌈1/x⌉ = a` and `a x - 1 = x'`. -/
theorem engel_step (a : ℕ) (ha : 2 ≤ a) (x' : ℝ) (h0 : 0 ≤ x') (h1 : x' < 1 / ((a : ℝ) - 1)) :
    ⌈1 / ((1 + x') / a)⌉ = a ∧ (a : ℝ) * ((1 + x') / a) - 1 = x' := by
  have ha' : (2 : ℝ) ≤ a := by exact_mod_cast ha
  have ha1 : (0 : ℝ) < (a : ℝ) - 1 := by linarith
  refine ⟨?_, by field_simp; ring⟩
  rw [Int.ceil_eq_iff]
  have hx : 0 < 1 + x' := by linarith
  rw [one_div_div]
  constructor
  · -- a - 1 < a / (1 + x')  ⇔  (a - 1)(1 + x') < a  ⇔  (a - 1) x' < 1
    have hx2 : ((a : ℝ) - 1) * x' < 1 := by
      have := (lt_div_iff₀ ha1).mp h1; linarith
    rw [lt_div_iff₀ hx]; push_cast; nlinarith
  · rw [div_le_iff₀ hx]; push_cast; nlinarith

/-- **P15, Corollary `cor:mersenne-fermat`, Mersenne ratio.** For `1 ≤ e < e'`,
`(2^{e'} - 1)/(2^e - 1) > 2^{e' - e}`. -/
theorem mersenne_ratio (e e' : ℕ) (he : 1 ≤ e) (hee : e < e') :
    (2 : ℝ) ^ (e' - e) < ((2 : ℝ) ^ e' - 1) / ((2 : ℝ) ^ e - 1) := by
  have h2e : (2 : ℝ) ≤ 2 ^ e := by
    calc (2 : ℝ) = 2 ^ 1 := by norm_num
      _ ≤ 2 ^ e := pow_le_pow_right₀ (by norm_num) he
  have hd : (0 : ℝ) < 2 ^ e - 1 := by linarith
  rw [lt_div_iff₀ hd]
  have e2 : (2 : ℝ) ^ e' = 2 ^ (e' - e) * 2 ^ e := by
    rw [← pow_add]; congr 1; omega
  have hpos : (1 : ℝ) < 2 ^ (e' - e) := one_lt_pow₀ (by norm_num) (by omega)
  rw [e2]; nlinarith

/-- **P15, Corollary `cor:mersenne-fermat`, Fermat ratio.** For `x = 2^{2^m} ≥ 2`,
`(x² + 1)/(x + 1) > x - 1`, i.e. `F_{m+1}/F_m > 2^{2^m} - 1`. -/
theorem fermat_ratio (x : ℝ) (hx : 0 < x) : x - 1 < (x ^ 2 + 1) / (x + 1) := by
  rw [lt_div_iff₀ (by linarith)]; nlinarith

/-- **P15, Proposition `prop:universal-Lb-borwein` (2), finite form.** If `0 ≤ c_j < 1` (the
normalized leading blocks `q_j b^{-L_j}`) and `b ≥ 2`, then
`Σ_{j=0}^{N-1} c_j b^{-j} < b/(b-1)`. -/
theorem borwein_condition (b : ℝ) (hb : 2 ≤ b) (c : ℕ → ℝ) (hc0 : ∀ j, 0 ≤ c j) (hc1 : ∀ j, c j < 1)
    (N : ℕ) : ∑ j ∈ range N, c j * (b ^ j)⁻¹ < b / (b - 1) := by
  have hb1 : 0 < b - 1 := by linarith
  have hgeom : ∀ N, ∑ j ∈ range N, (b ^ j)⁻¹ = b / (b - 1) * (1 - (b ^ N)⁻¹) := by
    intro N
    induction N with
    | zero => simp
    | succ N ih =>
      rw [sum_range_succ, ih]
      have : (0 : ℝ) < b ^ N := pow_pos (by linarith) N
      field_simp; ring
  calc ∑ j ∈ range N, c j * (b ^ j)⁻¹ ≤ ∑ j ∈ range N, (b ^ j)⁻¹ := by
        apply sum_le_sum; intro j _
        have : 0 < (b ^ j)⁻¹ := inv_pos.mpr (pow_pos (by linarith) j)
        nlinarith [hc1 j, hc0 j]
    _ = b / (b - 1) * (1 - (b ^ N)⁻¹) := hgeom N
    _ < b / (b - 1) := by
        have : 0 < (b ^ N)⁻¹ := inv_pos.mpr (pow_pos (by linarith) N)
        have : 0 < b / (b - 1) := div_pos (by linarith) hb1
        nlinarith

end Ceexp.P15
