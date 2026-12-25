import Mathlib

/-!
# P4 — Residues, resonances and 𝒫_b-adic extinction

Formalized (labels of `paper4/residues-resonances-extinction.tex`, commit `b4427dc`):

* `lem:bsmooth` — `bsmooth_dvd`.
* `thm:1A` (Exact Fermat–CRT identity) — `fermat_crt`, `fermat_crt_mod`.
* `thm:3` (𝒫_b-adic ratchet collapse), Parts 1–4 — `ratchet`, `ratchet_extinction`.
* `thm:2A` (Jacobsthal numbers in base 2): the digit length, the closed form of `D_n` and the
  exact residues `2^{D_n} mod J_n` for `n ≥ 8` — `jac_length`, `jac_D`, `jac_residue`.
-/

namespace Ceexp.P4

/-! ## `lem:bsmooth` -/

/-- **P4, Lemma `lem:bsmooth`.** For every prime `q ∣ b` (`b ≥ 2`) and every `k ≥ 1`,
`q^{v_q(k)} ∣ b^k`; hence the `b`-smooth part `s_b(k)` divides `b^k`. -/
theorem bsmooth_dvd (b k q : ℕ) (hq : q.Prime) (hqb : q ∣ b) (hk : 1 ≤ k) :
    q ^ (k.factorization q) ∣ b ^ k := by
  have h1 : q ^ (k.factorization q) ∣ q ^ k := by
    apply pow_dvd_pow
    have : q ^ k.factorization q ≤ k := Nat.le_of_dvd (by omega) (Nat.ordProj_dvd k q)
    have : k < q ^ k := Nat.lt_pow_self hq.one_lt
    by_contra hc; push Not at hc
    have : q ^ k ≤ q ^ k.factorization q := Nat.pow_le_pow_right hq.pos hc.le
    omega
  exact dvd_trans h1 (pow_dvd_pow_of_dvd hqb k)

/-! ## `thm:1A` -/

/-- **P4, Theorem `thm:1A` (exact Fermat–CRT identity), congruence form.** Let `p` be a prime
with `p ∤ b k`, `n = k p`, and let `j` satisfy `j p ≡ b^{kp} - b^k (mod k)`. Then
`b^{kp} ≡ b^k + j p (mod k p)`. -/
theorem fermat_crt (b k p : ℕ) (hp : p.Prime) (hpb : ¬ p ∣ b) (hpk : ¬ p ∣ k) (j : ℤ)
    (hj : j * p ≡ (b : ℤ) ^ (k * p) - (b : ℤ) ^ k [ZMOD k]) :
    (b : ℤ) ^ (k * p) ≡ (b : ℤ) ^ k + j * p [ZMOD (k * p : ℕ)] := by
  haveI := Fact.mk hp
  -- modulo `p`: Fermat, `(b^p)^k ≡ b^k`
  have hmodp : (b : ℤ) ^ (k * p) ≡ (b : ℤ) ^ k + j * p [ZMOD p] := by
    rw [← ZMod.intCast_eq_intCast_iff]
    push_cast
    rw [ZMod.natCast_self, mul_zero, add_zero, mul_comm k p, pow_mul, ZMod.pow_card]
  -- modulo `k`
  have hmodk : (b : ℤ) ^ (k * p) ≡ (b : ℤ) ^ k + j * p [ZMOD k] := by
    have := hj.symm.add_right ((b : ℤ) ^ k)
    simp only [sub_add_cancel] at this
    rw [add_comm]; exact this
  have hcop : (k : ℤ).natAbs.Coprime (p : ℤ).natAbs := by
    simp only [Int.natAbs_natCast]
    exact (Nat.coprime_comm.mp ((Nat.Prime.coprime_iff_not_dvd hp).2 hpk))
  have := (Int.modEq_and_modEq_iff_modEq_mul hcop).1 ⟨hmodk, hmodp⟩
  simpa using this

/-- **P4, Theorem `thm:1A`, residue form.** With `j ∈ [0, k)` as above,
`b^n mod n = (b^k + j p) mod n`, so `(b^n mod n)/n = {j/k + b^k/(kp)}`. -/
theorem fermat_crt_mod (b k p j : ℕ) (hp : p.Prime) (hpb : ¬ p ∣ b) (hpk : ¬ p ∣ k)
    (hj : ((j * p : ℕ) : ℤ) ≡ (b : ℤ) ^ (k * p) - (b : ℤ) ^ k [ZMOD k]) :
    b ^ (k * p) % (k * p) = (b ^ k + j * p) % (k * p) := by
  have h := fermat_crt b k p hp hpb hpk j (by exact_mod_cast hj)
  have : ((b ^ (k * p) : ℕ) : ℤ) ≡ ((b ^ k + j * p : ℕ) : ℤ) [ZMOD (k * p : ℕ)] := by
    push_cast; exact h
  exact Int.natCast_modEq_iff.mp this

/-! ## `thm:3`: the 𝒫_b-adic ratchet -/

/-- **P4, Lemma `thm:3`, Parts 1–3.** Let `x = s u` with `gcd(u, b) = 1` and assume
`s ∣ b^D` (this is exactly the valuation threshold `(⋆)` when `s = s_b(x)`), and let
`y = b^D mod x`. Then (1) `s ∣ y`; (2) `y = 0 ↔ u = 1`; (3) if `u > 1`, then `y = s u'` with
`1 ≤ u' < u` (so the coprime part strictly decreases). -/
theorem ratchet (b D s u : ℕ) (hu : 1 ≤ u) (hs : 1 ≤ s) (hcop : Nat.Coprime u b)
    (hsD : s ∣ b ^ D) :
    s ∣ b ^ D % (s * u) ∧ (b ^ D % (s * u) = 0 ↔ u = 1) ∧
      (1 < u → ∃ u', b ^ D % (s * u) = s * u' ∧ 1 ≤ u' ∧ u' < u) := by
  have h1 : s ∣ b ^ D % (s * u) := by
    rw [Nat.dvd_mod_iff (Dvd.intro u rfl)]; exact hsD
  have h2 : b ^ D % (s * u) = 0 ↔ u = 1 := by
    constructor
    · intro h
      have hdvd : s * u ∣ b ^ D := Nat.dvd_of_mod_eq_zero h
      have : u ∣ b ^ D := dvd_trans (Dvd.intro_left s rfl) hdvd
      exact Nat.Coprime.eq_one_of_dvd (hcop.pow_right D) this
    · rintro rfl; rw [mul_one]; exact Nat.mod_eq_zero_of_dvd hsD
  refine ⟨h1, h2, fun hu1 => ?_⟩
  obtain ⟨u', hu'⟩ := h1
  have hy : b ^ D % (s * u) ≠ 0 := fun h => by have := h2.1 h; omega
  have hlt : b ^ D % (s * u) < s * u := Nat.mod_lt _ (by positivity)
  refine ⟨u', hu', ?_, ?_⟩
  · rcases Nat.eq_zero_or_pos u' with h0 | h0
    · rw [h0, mul_zero] at hu'; exact absurd hu' hy
    · exact h0
  · rw [hu'] at hlt; exact Nat.lt_of_mul_lt_mul_left hlt

/-- **P4, Lemma `thm:3`, Part 4 (finite-prefix extinction).** Every surviving term strictly
decreases (`0 ≤ b^D mod x < x`), so after at most `max c_j` iterations no positive term remains:
we record the one-step fact. -/
theorem ratchet_extinction (b D x : ℕ) (hx : 1 ≤ x) : b ^ D % x < x := Nat.mod_lt _ (by omega)

/-! ## `thm:2A`: Jacobsthal numbers in base 2 -/

/-- Jacobsthal numbers `J_n = (2^n - (-1)^n)/3` (`J_1 = J_2 = 1`). -/
def J : ℕ → ℕ
  | 0 => 0
  | 1 => 1
  | n + 2 => J (n + 1) + 2 * J n

theorem J_closed (n : ℕ) : (3 * J n : ℤ) = 2 ^ n - (-1) ^ n := by
  induction n using Nat.strong_induction_on with
  | _ n ih =>
    match n, ih with
    | 0, _ => simp [J]
    | 1, _ => simp [J]
    | k + 2, ih =>
      have h1 := ih (k + 1) (by omega)
      have h0 := ih k (by omega)
      show (3 * ((J (k + 1) + 2 * J k : ℕ) : ℤ)) = _
      push_cast
      rw [pow_succ, pow_succ, pow_succ (-1 : ℤ), pow_succ (-1 : ℤ)]
      rw [pow_succ] at h1; rw [pow_succ (-1 : ℤ)] at h1
      linear_combination h1 + 2 * h0

/-- `2^{n-2} ≤ J_n < 2^{n-1}` for `n ≥ 3`, hence the base-2 length of `J_n` is `n - 1`. -/
theorem jac_bounds (n : ℕ) (hn : 3 ≤ n) : 2 ^ (n - 2) ≤ J n ∧ J n < 2 ^ (n - 1) := by
  have h := J_closed n
  obtain ⟨m, rfl⟩ : ∃ m, n = m + 2 := ⟨n - 2, by omega⟩
  simp only [Nat.add_sub_cancel, show m + 2 - 1 = m + 1 by omega] at *
  have hm : (1 : ℤ) ≤ 2 ^ m := one_le_pow₀ (by norm_num)
  have hm2 : (2 : ℤ) ≤ 2 ^ m := by
    calc (2 : ℤ) = 2 ^ 1 := by norm_num
      _ ≤ 2 ^ m := pow_le_pow_right₀ (by norm_num) (by omega)
  have hsign : (-1 : ℤ) ^ (m + 2) = 1 ∨ (-1 : ℤ) ^ (m + 2) = -1 := by
    rcases neg_one_pow_eq_or ℤ (m + 2) with h | h <;> simp [h]
  rw [pow_add] at h
  constructor
  · have : ((2 ^ m : ℕ) : ℤ) ≤ (J (m + 2) : ℤ) := by
      push_cast; rcases hsign with hs | hs <;> rw [hs] at h <;> nlinarith
    exact_mod_cast this
  · have : (J (m + 2) : ℤ) < ((2 ^ (m + 1) : ℕ) : ℤ) := by
      push_cast; rw [pow_succ]; rcases hsign with hs | hs <;> rw [hs] at h <;> nlinarith
    exact_mod_cast this

/-- Base-2 digit length `L_2(n) = ⌊log₂ n⌋ + 1`. -/
def L2 (n : ℕ) : ℕ := Nat.log 2 n + 1

theorem jac_length (n : ℕ) (hn : 2 ≤ n) : L2 (J n) = n - 1 := by
  rcases Nat.eq_or_lt_of_le hn with rfl | h3
  · simp [L2, J]
  obtain ⟨hlo, hhi⟩ := jac_bounds n h3
  have : Nat.log 2 (J n) = n - 2 := by
    rw [Nat.log_eq_iff (Or.inl (by omega))]
    exact ⟨hlo, by rw [show n - 2 + 1 = n - 1 by omega]; exact hhi⟩
  simp only [L2, this]; omega

/-- Cumulative length `D_n = Σ_{j=1}^n L_2(J_j)`. -/
def D (n : ℕ) : ℕ := ∑ j ∈ Finset.Icc 1 n, L2 (J j)

/-- **P4, Theorem `thm:2A`, first claim:** `D_n = 1 + n(n-1)/2` for all `n ≥ 1`. -/
theorem jac_D (n : ℕ) (hn : 1 ≤ n) : 2 * D n = 2 + n * (n - 1) := by
  induction n with
  | zero => omega
  | succ k ih =>
    rcases Nat.eq_zero_or_pos k with h0 | hk
    · subst h0; simp [D, L2, J]
    · have hD : D (k + 1) = D k + L2 (J (k + 1)) := by
        simp only [D]; rw [Finset.sum_Icc_succ_top (by omega)]
      rw [hD, jac_length (k + 1) (by omega), mul_add, ih hk]
      obtain ⟨c, rfl⟩ : ∃ c, k = c + 1 := ⟨k - 1, by omega⟩
      simp only [Nat.add_sub_cancel]; ring

/-- `2^n ≡ (-1)^n (mod J_n)`. -/
theorem jac_cong (n : ℕ) : (2 : ℤ) ^ n ≡ (-1) ^ n [ZMOD (J n : ℤ)] := by
  rw [Int.modEq_iff_dvd]; exact ⟨-3, by have := J_closed n; linarith⟩

/-- If `0 ≤ r < J_n` and `2^{D_n} ≡ r (mod J_n)`, then `2^{D_n} mod J_n = r`. -/
theorem jac_key (n r : ℕ) (hr : r < J n) (h : (2 : ℤ) ^ D n ≡ r [ZMOD (J n : ℤ)]) :
    2 ^ D n % J n = r := by
  have : ((2 ^ D n : ℕ) : ℤ) ≡ (r : ℤ) [ZMOD (J n : ℤ)] := by push_cast; exact h
  rw [Int.natCast_modEq_iff.mp this]; exact Nat.mod_eq_of_lt hr

/-- Writing `D_n = Q n + R` reduces `2^{D_n}` to `((-1)^n)^Q 2^R` modulo `J_n`. -/
theorem jac_reduce (n Q R : ℕ) (hD : D n = Q * n + R) :
    (2 : ℤ) ^ D n ≡ ((-1 : ℤ) ^ n) ^ Q * 2 ^ R [ZMOD (J n : ℤ)] := by
  rw [hD, pow_add, mul_comm Q n, pow_mul]
  exact ((jac_cong n).pow Q).mul_right _

/-- **P4, Theorem `thm:2A`, residues for `n ≡ 0 (mod 4)`, `n ≥ 8`:** `2^{D_n} mod J_n = 2^{n/2+1}`. -/
theorem jac_residue_0 (t : ℕ) (ht : 2 ≤ t) :
    2 ^ D (4 * t) % J (4 * t) = 2 ^ (4 * t / 2 + 1) := by
  have hDn := jac_D (4 * t) (by omega)
  obtain ⟨c, rfl⟩ : ∃ c, t = c + 2 := ⟨t - 2, by omega⟩
  have hD : D (4 * (c + 2)) = (2 * c + 3) * (4 * (c + 2)) + (2 * c + 5) := by
    have h1 : 4 * (c + 2) - 1 = 4 * c + 7 := by omega
    rw [h1] at hDn; nlinarith
  have hsmall : 2 ^ (4 * (c + 2) / 2 + 1) < J (4 * (c + 2)) := by
    have := (jac_bounds (4 * (c + 2)) (by omega)).1
    exact lt_of_lt_of_le (Nat.pow_lt_pow_right (by norm_num) (by omega)) this
  apply jac_key _ _ hsmall
  have e : 4 * (c + 2) / 2 + 1 = 2 * c + 5 := by omega
  rw [e]
  have := jac_reduce _ _ _ hD
  rw [show ((-1 : ℤ) ^ (4 * (c + 2))) = 1 by rw [pow_mul]; norm_num, one_pow, one_mul] at this
  exact_mod_cast this

/-- **P4, Theorem `thm:2A`, residues for `n ≡ 2 (mod 4)`, `n ≥ 8`:** `2^{D_n} mod J_n = 2^{n/2+1}`. -/
theorem jac_residue_2 (t : ℕ) (ht : 2 ≤ t) :
    2 ^ D (4 * t + 2) % J (4 * t + 2) = 2 ^ ((4 * t + 2) / 2 + 1) := by
  have hDn := jac_D (4 * t + 2) (by omega)
  have hD : D (4 * t + 2) = (2 * t) * (4 * t + 2) + (2 * t + 2) := by
    have h1 : 4 * t + 2 - 1 = 4 * t + 1 := by omega
    rw [h1] at hDn; nlinarith
  have hsmall : 2 ^ ((4 * t + 2) / 2 + 1) < J (4 * t + 2) := by
    have := (jac_bounds (4 * t + 2) (by omega)).1
    exact lt_of_lt_of_le (Nat.pow_lt_pow_right (by norm_num) (by omega)) this
  apply jac_key _ _ hsmall
  have e : (4 * t + 2) / 2 + 1 = 2 * t + 2 := by omega
  rw [e]
  have := jac_reduce _ _ _ hD
  rw [show ((-1 : ℤ) ^ (4 * t + 2)) = 1 by rw [pow_add, pow_mul]; norm_num, one_pow,
    one_mul] at this
  exact_mod_cast this

/-- **P4, Theorem `thm:2A`, residues for `n ≡ 1 (mod 4)`, `n ≥ 8`:** `2^{D_n} mod J_n = 2`. -/
theorem jac_residue_1 (t : ℕ) (ht : 2 ≤ t) : 2 ^ D (4 * t + 1) % J (4 * t + 1) = 2 := by
  have hDn := jac_D (4 * t + 1) (by omega)
  have hD : D (4 * t + 1) = (2 * t) * (4 * t + 1) + 1 := by
    rw [Nat.add_sub_cancel] at hDn; nlinarith
  have hJ : 2 < J (4 * t + 1) := by
    have := (jac_bounds (4 * t + 1) (by omega)).1
    have : 2 < 2 ^ (4 * t + 1 - 2) := by
      calc 2 < 2 ^ 2 := by norm_num
        _ ≤ 2 ^ (4 * t + 1 - 2) := Nat.pow_le_pow_right (by norm_num) (by omega)
    omega
  apply jac_key _ _ hJ
  have := jac_reduce _ _ _ hD
  rw [show (((-1 : ℤ) ^ (4 * t + 1)) ^ (2 * t)) = 1 by
      rw [← pow_mul]; exact Even.neg_one_pow ⟨(4 * t + 1) * t, by ring⟩,
    one_mul, pow_one] at this
  exact_mod_cast this

/-- **P4, Theorem `thm:2A`, residues for `n ≡ 3 (mod 4)`, `n ≥ 8`:** `2^{D_n} mod J_n = J_n - 2`. -/
theorem jac_residue_3 (t : ℕ) (ht : 2 ≤ t) :
    2 ^ D (4 * t + 3) % J (4 * t + 3) = J (4 * t + 3) - 2 := by
  have hDn := jac_D (4 * t + 3) (by omega)
  have hD : D (4 * t + 3) = (2 * t + 1) * (4 * t + 3) + 1 := by
    have h1 : 4 * t + 3 - 1 = 4 * t + 2 := by omega
    rw [h1] at hDn; nlinarith
  have hJ : 2 < J (4 * t + 3) := by
    have := (jac_bounds (4 * t + 3) (by omega)).1
    have : 2 < 2 ^ (4 * t + 3 - 2) := by
      calc 2 < 2 ^ 2 := by norm_num
        _ ≤ 2 ^ (4 * t + 3 - 2) := Nat.pow_le_pow_right (by norm_num) (by omega)
    omega
  apply jac_key _ _ (by omega)
  have := jac_reduce _ _ _ hD
  have hneg : (((-1 : ℤ) ^ (4 * t + 3)) ^ (2 * t + 1)) = -1 := by
    rw [← pow_mul]
    exact Odd.neg_one_pow ⟨4 * t ^ 2 + 5 * t + 1, by ring⟩
  rw [hneg, pow_one] at this
  rw [Nat.cast_sub (by omega)]
  have h2 : (-1 : ℤ) * 2 ≡ (J (4 * t + 3) : ℤ) - 2 [ZMOD (J (4 * t + 3) : ℤ)] := by
    rw [Int.modEq_iff_dvd]; exact ⟨1, by ring⟩
  push_cast
  exact this.trans h2

end Ceexp.P4
