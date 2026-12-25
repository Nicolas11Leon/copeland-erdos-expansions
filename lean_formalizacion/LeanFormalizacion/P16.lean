import Mathlib

/-!
# P16 — `τ_r`-records, decimal-ring arithmetic, root carry-locking

Formalized (labels of `papers/tau-r-records-and-decimal-rings/tau-r-records-and-decimal-rings.tex`,
commit `b4427dc`):

* `thm:r-free` (2): if `v_q(n) ≥ r + 1` then `τ_r(n/q) = τ_r(n)`, so a strict `τ_r`-record is
  `(r+1)`-free (`tau_r_div_eq`, `tau_r_le`).
* `thm:double-primorial`, the score comparison `C(k+1,2) = C(k,2) + k ≥ C(k,2) + m` (`score_step`).
* `rem:score-jumps`, corrected count: the step from `6·p_k#` to `p_{k+1}#` raises `τ₂` by `k - 2`,
  leaving exactly `k - 3` omitted values (`score_gap`).
* `thm:asymptotic`, the multiset bound used in the upper estimate (`multichoose_bound`).
-/

namespace Ceexp.P16

open ArithmeticFunction Finset
open scoped ArithmeticFunction.Omega

/-- `τ_r(n) = #{d ∣ n : Ω(d) = r}`. -/
def tau (r n : ℕ) : ℕ := (n.divisors.filter (fun d => Ω d = r)).card

/-- For `d ≠ 0`, `v_q(d) ≤ Ω(d)`. -/
lemma fact_le_Omega (d q : ℕ) : d.factorization q ≤ Ω d := by
  rw [← Nat.primeFactorsList_count_eq, cardFactors_apply]
  exact List.count_le_length

/-- **P16, Theorem `thm:r-free` (2).** If `q` is prime and `r + 1 ≤ v_q(n)` (`n ≠ 0`), then the
divisors of `n` with `Ω(d) = r` are exactly those of `n/q`; hence `τ_r(n/q) = τ_r(n)` with `n/q < n`. -/
theorem tau_r_div_eq (r n q : ℕ) (hn : n ≠ 0) (hq : q.Prime) (hv : r + 1 ≤ n.factorization q) :
    tau r (n / q) = tau r n := by
  have hqn : q ∣ n := by
    by_contra h
    rw [Nat.factorization_eq_zero_of_not_dvd h] at hv; omega
  have hnq : n / q ≠ 0 := by
    have := Nat.div_pos (Nat.le_of_dvd (Nat.pos_of_ne_zero hn) hqn) hq.pos; omega
  unfold tau
  congr 1
  ext d
  simp only [mem_filter, Nat.mem_divisors]
  constructor
  · rintro ⟨⟨hd, -⟩, hΩ⟩
    exact ⟨⟨dvd_trans hd (Nat.div_dvd_of_dvd hqn), hn⟩, hΩ⟩
  · rintro ⟨⟨hd, -⟩, hΩ⟩
    refine ⟨⟨?_, hnq⟩, hΩ⟩
    have hd0 : d ≠ 0 := by rintro rfl; simp at hd; exact hn hd
    rw [← Nat.factorization_le_iff_dvd hd0 hnq, Nat.factorization_div hqn]
    intro p
    have hdp : d.factorization p ≤ n.factorization p :=
      (Nat.factorization_le_iff_dvd hd0 hn).mpr hd p
    by_cases hpq : p = q
    · subst hpq
      have h1 := fact_le_Omega d p
      rw [hΩ] at h1
      simp [hq.factorization_self]; omega
    · simp [Finsupp.single_apply, Ne.symm hpq, hq.factorization, hdp]

/-- Consequently a strict `τ_r`-record `n` (every `m < n` has `τ_r(m) < τ_r(n)`) is `(r+1)`-free. -/
theorem tau_r_le (r n : ℕ) (hn : n ≠ 0)
    (hrec : ∀ m, 0 < m → m < n → tau r m < tau r n) (q : ℕ) (hq : q.Prime) :
    n.factorization q ≤ r := by
  by_contra h
  push Not at h
  have hqn : q ∣ n := by
    by_contra h'; rw [Nat.factorization_eq_zero_of_not_dvd h'] at h; omega
  have hlt : n / q < n := Nat.div_lt_self (Nat.pos_of_ne_zero hn) hq.one_lt
  have hpos : 0 < n / q := Nat.div_pos (Nat.le_of_dvd (Nat.pos_of_ne_zero hn) hqn) hq.pos
  have := hrec (n / q) hpos hlt
  rw [tau_r_div_eq r n q hn hq h] at this
  exact lt_irrefl _ this

/-- **P16, Theorem `thm:double-primorial`.** `C(k+1, 2) = C(k, 2) + k ≥ C(k, 2) + m` for `m ≤ k`. -/
theorem score_step (k m : ℕ) (hm : m ≤ k) :
    (k + 1).choose 2 = k.choose 2 + k ∧ k.choose 2 + m ≤ (k + 1).choose 2 := by
  have h : (k + 1).choose 2 = k.choose 2 + k := by
    rw [Nat.choose_succ_succ', Nat.choose_one_right, add_comm]
  exact ⟨h, by omega⟩

/-- **P16, Remark `rem:score-jumps` (corrected).** For `k ≥ 3`, going from `τ₂(6·p_k#) = C(k,2) + 2`
to `τ₂(p_{k+1}#) = C(k+1,2)` raises the score by `k - 2` and omits exactly `k - 3` integers. -/
theorem score_gap (k : ℕ) (hk : 3 ≤ k) :
    (k + 1).choose 2 - (k.choose 2 + 2) = k - 2 ∧
      ((Finset.Ioo (k.choose 2 + 2) ((k + 1).choose 2)).card = k - 3) := by
  have h := (score_step k 0 (Nat.zero_le k)).1
  constructor
  · omega
  · rw [Nat.card_Ioo, h]; omega

/-- **P16, Theorem `thm:asymptotic`, multiset bound.** The number of multisets of size `r` from `ω`
primes is `C(ω + r - 1, r)` and `C(ω + r - 1, r) · r! ≤ (ω + r - 1)^r`. -/
theorem multichoose_bound (ω r : ℕ) :
    (ω + r - 1).choose r * r.factorial ≤ (ω + r - 1) ^ r := by
  have h1 := Nat.descFactorial_eq_factorial_mul_choose (ω + r - 1) r
  have h2 := Nat.descFactorial_le_pow (ω + r - 1) r
  rw [mul_comm]; omega

end Ceexp.P16
