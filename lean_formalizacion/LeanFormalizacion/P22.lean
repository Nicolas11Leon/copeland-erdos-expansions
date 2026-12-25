import Mathlib

/-!
# P22 — Prime-purity windows in bounded-precision base-`b` irreducibles

Formalized (labels of
`papers/prime-purity-windows-base-b-irreducibles/prime-purity-windows-base-b-irreducibles.tex`, commit `b4427dc`):

* `thm:prime-base-collapse` (complete): `D ⊆ U` (`collapse_subset`); for a prime base every same-level
  factorization splits across levels (`collapse_prime`); for composite bases the primes in
  `(b^{k-1}, b^k / p₁)` lie in `U \ D` (`collapse_composite_U`, `collapse_composite_notD`).
* `thm:prime-power` (2): the digit-length balance `a + c = K - 1` (`balance`) and `L(p, K) < p^K` for `p ≥ 3`
  (`L_lt_pow`); (3b) the key inequality of `(⇒)` (`fermat_step`) and of `(⇐)` (`fermat_survivor`).
* `thm:composite-phase` (1): uniqueness of the minimizing prime (`theta_unique`).
* `thm:rary`: (1a) the explicit `r`-factorization (`rary_lower`); (2) the merge step and the pigeonhole bound
  (`merge_lt`, `pair_sum_ge`).
* `thm:prime-power-branch` (2): Dusart's step, `e^{13} < 625000` and `1 + 1/4225 < 12/11` (`dusart_step`).
-/

namespace Ceexp.P22

/-- **P22, Theorem `thm:prime-base-collapse` (1).** A cross-level factorization `m = a' c'` with
`a' < b^i`, `c' < b^{k-i}` gives the same-level factorization `(a' b^{k-i}) (c' b^i) = m b^k` with both
factors `< b^k`. -/
theorem collapse_subset (b k i a' c' : ℕ) (hb : 1 ≤ b) (hi : i ≤ k) (ha : a' < b ^ i)
    (hc : c' < b ^ (k - i)) :
    a' * b ^ (k - i) < b ^ k ∧ c' * b ^ i < b ^ k ∧
      (a' * b ^ (k - i)) * (c' * b ^ i) = (a' * c') * b ^ k := by
  have hpow : b ^ (k - i) * b ^ i = b ^ k := by rw [← pow_add, Nat.sub_add_cancel hi]
  have hpos1 : 0 < b ^ (k - i) := pow_pos (by omega) _
  have hpos2 : 0 < b ^ i := pow_pos (by omega) _
  refine ⟨?_, ?_, ?_⟩
  · calc a' * b ^ (k - i) < b ^ i * b ^ (k - i) := Nat.mul_lt_mul_of_pos_right ha hpos1
      _ = b ^ k := by rw [mul_comm, hpow]
  · calc c' * b ^ i < b ^ (k - i) * b ^ i := Nat.mul_lt_mul_of_pos_right hc hpos2
      _ = b ^ k := hpow
  · rw [← hpow]; ring

/-- **P22, Theorem `thm:prime-base-collapse` (2), `(⇐)`.** For a prime `p`, if `a c = m p^k` with
`1 ≤ a, c < p^k` and `m ≥ 1`, then there is `i ∈ [1, k-1]` and `a' < p^i`, `c' < p^{k-i}` with `a' c' = m`. -/
theorem collapse_prime (p k m a c : ℕ) (hp : p.Prime) (ha0 : 0 < a) (hc0 : 0 < c) (ha : a < p ^ k)
    (hc : c < p ^ k) (h : a * c = m * p ^ k) :
    ∃ i a' c', 1 ≤ i ∧ i ≤ k - 1 ∧ a' < p ^ i ∧ c' < p ^ (k - i) ∧ a' * c' = m := by
  obtain ⟨α, a0, ha0p, rfl⟩ := Nat.exists_eq_pow_mul_and_not_dvd ha0.ne' p hp.ne_one
  obtain ⟨γ, c0, hc0p, rfl⟩ := Nat.exists_eq_pow_mul_and_not_dvd hc0.ne' p hp.ne_one
  have hp1 : 1 < p := hp.one_lt
  have hcop : Nat.Coprime (p ^ k) (a0 * c0) :=
    Nat.Coprime.pow_left _ ((Nat.Prime.coprime_iff_not_dvd hp).mpr
      (fun hd => (Nat.Prime.dvd_mul hp).mp hd |>.elim ha0p hc0p))
  have hdiv : p ^ k ∣ p ^ (α + γ) * (a0 * c0) := ⟨m, by rw [pow_add]; linarith [h]⟩
  have hkle : k ≤ α + γ := (Nat.pow_dvd_pow_iff_le_right hp1).mp (hcop.dvd_of_dvd_mul_right hdiv)
  have hα : α < k := by
    by_contra hcon
    push Not at hcon
    have : p ^ k ≤ p ^ α * a0 :=
      (Nat.pow_le_pow_right hp.pos hcon).trans (Nat.le_mul_of_pos_right _ (by
        rcases Nat.eq_zero_or_pos a0 with h0 | h0
        · simp [h0] at ha0
        · exact h0))
    omega
  have hγ : γ < k := by
    by_contra hcon
    push Not at hcon
    have : p ^ k ≤ p ^ γ * c0 :=
      (Nat.pow_le_pow_right hp.pos hcon).trans (Nat.le_mul_of_pos_right _ (by
        rcases Nat.eq_zero_or_pos c0 with h0 | h0
        · simp [h0] at hc0
        · exact h0))
    omega
  refine ⟨k - α, a0, p ^ (α + γ - k) * c0, by omega, by omega, ?_, ?_, ?_⟩
  · have e : p ^ α * p ^ (k - α) = p ^ k := by rw [← pow_add]; congr 1; omega
    by_contra hcon
    push Not at hcon
    have : p ^ k ≤ p ^ α * a0 := by rw [← e]; exact Nat.mul_le_mul_left _ hcon
    omega
  · have e1 : k - (k - α) = α := by omega
    rw [e1]
    have e : p ^ (k - α) * p ^ (α + γ - k) = p ^ γ := by rw [← pow_add]; congr 1; omega
    by_contra hcon
    push Not at hcon
    have : p ^ k ≤ p ^ γ * c0 := by
      have e2 : p ^ k = p ^ (k - α) * p ^ α := by rw [← pow_add]; congr 1; omega
      rw [e2, ← e, mul_assoc]
      exact Nat.mul_le_mul_left _ hcon
    omega
  · have e : p ^ α * p ^ γ = p ^ (α + γ - k) * p ^ k := by rw [← pow_add, ← pow_add]; congr 1; omega
    have hpk : 0 < p ^ k := pow_pos hp.pos _
    apply Nat.eq_of_mul_eq_mul_right hpk
    calc a0 * (p ^ (α + γ - k) * c0) * p ^ k = p ^ α * a0 * (p ^ γ * c0) := by
          rw [show p ^ α * a0 * (p ^ γ * c0) = (p ^ α * p ^ γ) * (a0 * c0) by ring, e]; ring
      _ = m * p ^ k := h

/-- **P22, Theorem `thm:prime-base-collapse` (3), membership in `U`.** A prime `q > b^{k-1}` admits no
factorization `q = a' c'` with `a' < b^i`, `c' < b^{k-i}`, `1 ≤ i ≤ k - 1`. -/
theorem collapse_composite_U (b k i q a' c' : ℕ) (hb : 1 ≤ b) (hq : q.Prime) (hgt : b ^ (k - 1) < q)
    (hi1 : 1 ≤ i) (hik : i ≤ k - 1) (ha : a' < b ^ i) (hc : c' < b ^ (k - i)) (h : a' * c' = q) :
    False := by
  rcases (Nat.Prime.eq_one_or_self_of_dvd hq a' ⟨c', h.symm⟩) with h1 | h1
  · subst h1
    have : c' = q := by simpa using h
    have : b ^ (k - i) ≤ b ^ (k - 1) := Nat.pow_le_pow_right hb (by omega)
    omega
  · subst h1
    have : b ^ i ≤ b ^ (k - 1) := Nat.pow_le_pow_right hb hik
    omega

/-- **P22, Theorem `thm:prime-base-collapse` (3), non-membership in `D`.** If `p₁ ∣ b` and `p₁ q < b^k`,
then `(p₁ q) (b^k / p₁) = q b^k` with both factors `< b^k`. -/
theorem collapse_composite_notD (b k p1 q : ℕ) (hk : 1 ≤ k) (hp1 : 2 ≤ p1) (hd : p1 ∣ b) (hb : 1 ≤ b)
    (hq : p1 * q < b ^ k) :
    p1 * q < b ^ k ∧ b ^ k / p1 < b ^ k ∧ (p1 * q) * (b ^ k / p1) = q * b ^ k := by
  have hdk : p1 ∣ b ^ k := dvd_pow hd (by omega)
  obtain ⟨t, ht⟩ := hdk
  have hpos : 0 < b ^ k := pow_pos (by omega) _
  have htpos : 0 < t := by rcases Nat.eq_zero_or_pos t with h | h <;> [simp [h] at ht; exact h] <;> omega
  refine ⟨hq, ?_, ?_⟩
  · rw [ht, Nat.mul_div_cancel_left _ (by omega)]; nlinarith
  · rw [ht, Nat.mul_div_cancel_left _ (by omega)]; ring

/-- **P22, Theorem `thm:prime-power` (2), digit balance.** If `a + c ≤ K - 1`, `s < p^{c+1}` and
`p^{a+1} s ≥ p^K`, then `a + c = K - 1`. -/
theorem balance (p a c K s : ℕ) (hp : 2 ≤ p) (hK : 1 ≤ K) (h1 : a + c ≤ K - 1) (hs : s < p ^ (c + 1))
    (h2 : p ^ K ≤ p ^ (a + 1) * s) : a + c = K - 1 := by
  by_contra hne
  have hlt : a + c + 2 ≤ K := by omega
  have : p ^ (a + 1) * s < p ^ (a + 1) * p ^ (c + 1) :=
    Nat.mul_lt_mul_of_pos_left hs (pow_pos (by omega) _)
  rw [← pow_add] at this
  have : p ^ (a + 1 + (c + 1)) ≤ p ^ K := Nat.pow_le_pow_right (by omega) (by omega)
  omega

/-- **P22, Theorem `thm:prime-power` (2), `L(p, K) < p^K` for `p ≥ 3`.** With `x = p^{a₀}`, `y = p^{c₀}`,
`P = p^{K-2}`, `x, y ≤ P` and `x y = p P`: `(x + 1)(y + 1) < p² P`. -/
theorem L_lt_pow (p x y P : ℕ) (hp : 3 ≤ p) (hP : 1 ≤ P) (hx : x ≤ P) (hy : y ≤ P) (hxy : x * y = p * P) :
    (x + 1) * (y + 1) < p ^ 2 * P := by
  have e : (x + 1) * (y + 1) = x * y + x + y + 1 := by ring
  rw [e, hxy]
  have hp2 : 3 * p ≤ p ^ 2 := by nlinarith
  have h1 : 3 * (p * P) ≤ p ^ 2 * P := by
    calc 3 * (p * P) = (3 * p) * P := by ring
      _ ≤ p ^ 2 * P := Nat.mul_le_mul_right P hp2
  have h2 : 3 * P ≤ p * P := Nat.mul_le_mul_right P hp
  linarith

/-- **P22, Theorem `thm:prime-power` (3b), `(⇒)`.** With `N = 2^r`, `x = 2^a`, `4x ≤ N` (i.e. `a ≤ r - 2`),
`N ≥ 4` and a divisor `t ≥ x + 1`: `2x (N + 1)² < 2 N² t`, i.e. `2^{a+1} (m₀ / t) < 2^{2r+1}`. -/
theorem fermat_step (x t N : ℕ) (h : 4 * x ≤ N) (hN : 4 ≤ N) (ht : x + 1 ≤ t) :
    2 * x * (N + 1) ^ 2 < 2 * N ^ 2 * t := by
  have h1 : 2 * x * (N + 1) ^ 2 < 2 * N ^ 2 * (x + 1) := by nlinarith
  have h2 : 2 * N ^ 2 * (x + 1) ≤ 2 * N ^ 2 * t := Nat.mul_le_mul_left _ ht
  omega

/-- **P22, Theorem `thm:prime-power` (3b), `(⇐)`.** `2^{r+1} (2^r + 1) > 2^{2r+1}`. -/
theorem fermat_survivor (r : ℕ) : 2 ^ (2 * r + 1) < 2 ^ (r + 1) * (2 ^ r + 1) := by
  have : 2 ^ (2 * r + 1) = 2 ^ (r + 1) * 2 ^ r := by rw [← pow_add]; congr 1; ring
  rw [this]
  exact Nat.mul_lt_mul_of_pos_left (by omega) (pow_pos (by norm_num) _)

/-- **P22, Theorem `thm:composite-phase` (1), uniqueness.** If `p / u = p' / u'` with
`gcd(p, u) = gcd(p', u') = 1` and `u, u' > 0`, then `p = p'` and `u = u'`. -/
theorem theta_unique (p u p' u' : ℕ) (hu : 0 < u) (hu' : 0 < u') (h1 : Nat.Coprime p u)
    (h2 : Nat.Coprime p' u') (h : (p : ℚ) / u = p' / u') : p = p' ∧ u = u' := by
  have e : p * u' = p' * u := by
    rw [div_eq_div_iff (by positivity) (by positivity)] at h
    exact_mod_cast h
  have hu_dvd : u ∣ u' := by
    have : u ∣ p * u' := ⟨p', by rw [e]; ring⟩
    exact h1.symm.dvd_of_dvd_mul_left this
  have hu'_dvd : u' ∣ u := by
    have : u' ∣ p' * u := ⟨p, by rw [← e]; ring⟩
    exact h2.symm.dvd_of_dvd_mul_left this
  have huu : u = u' := Nat.dvd_antisymm hu_dvd hu'_dvd
  subst huu
  exact ⟨Nat.eq_of_mul_eq_mul_right hu e, rfl⟩

/-- **P22, Theorem `thm:rary` (1a).** If `p₁ ∣ B` and `p₁^{r-1} m < B` then
`(p₁^{r-1} m) (B / p₁)^{r-1} = m B^{r-1}`. -/
theorem rary_lower (B p1 m r : ℕ) (hp : 0 < p1) (hd : p1 ∣ B) :
    (p1 ^ (r - 1) * m) * (B / p1) ^ (r - 1) = m * B ^ (r - 1) := by
  obtain ⟨t, rfl⟩ := hd
  rw [Nat.mul_div_cancel_left _ hp, mul_pow]
  ring

/-- **P22, Theorem `thm:rary` (2), merge step.** If `a, c < B` and `B ∣ a c`, then `a c / B < B`. -/
theorem merge_lt (a c B : ℕ) (ha : a < B) (hc : c < B) (hd : B ∣ a * c) : a * c / B < B := by
  obtain ⟨t, ht⟩ := hd
  have hB : 0 < B := by omega
  rw [ht, Nat.mul_div_cancel_left _ hB]
  by_contra h
  push Not at h
  have : B * B ≤ B * t := Nat.mul_le_mul_left _ h
  have : a * c < B * B := Nat.mul_lt_mul'' ha hc
  omega

/-- **P22, Theorem `thm:rary` (2), pigeonhole.** For `s ≥ 3` valuations with `∑ v ≥ (s - 1) E` and every
`v_j ≤ E - 1`, any two distinct indices have `v_i + v_j ≥ E`. -/
theorem pair_sum_ge {s : ℕ} (v : Fin s → ℕ) (E : ℕ) (hsum : (s - 1) * E ≤ ∑ j, v j)
    (hle : ∀ j, v j + 1 ≤ E) (i j : Fin s) (hij : i ≠ j) : E ≤ v i + v j := by
  have hsplit : ∑ l, v l = v i + v j + ∑ l ∈ (Finset.univ.erase i).erase j, v l := by
    rw [← Finset.add_sum_erase _ _ (Finset.mem_univ i),
      ← Finset.add_sum_erase _ _ (Finset.mem_erase.mpr ⟨hij.symm, Finset.mem_univ j⟩)]
    ring
  have hcard : ((Finset.univ.erase i).erase j).card = s - 2 := by
    rw [Finset.card_erase_of_mem (Finset.mem_erase.mpr ⟨hij.symm, Finset.mem_univ j⟩),
      Finset.card_erase_of_mem (Finset.mem_univ i), Finset.card_univ, Fintype.card_fin]
    omega
  have hrest : ∑ l ∈ (Finset.univ.erase i).erase j, v l ≤ (s - 2) * (E - 1) := by
    calc ∑ l ∈ (Finset.univ.erase i).erase j, v l ≤ ∑ _l ∈ (Finset.univ.erase i).erase j, (E - 1) :=
          Finset.sum_le_sum (fun l _ => by have := hle l; omega)
      _ = (s - 2) * (E - 1) := by rw [Finset.sum_const, hcard, smul_eq_mul]
  have hs : 2 ≤ s := by
    have := Finset.card_le_univ ({i, j} : Finset (Fin s))
    rw [Finset.card_pair hij, Fintype.card_fin] at this
    exact this
  rcases Nat.eq_zero_or_pos E with hE | hE
  · omega
  · have : (s - 2) * (E - 1) + E ≤ (s - 1) * E := by
      obtain ⟨t, rfl⟩ : ∃ t, s = t + 2 := ⟨s - 2, by omega⟩
      obtain ⟨e, rfl⟩ : ∃ e, E = e + 1 := ⟨E - 1, by omega⟩
      rw [show t + 2 - 1 = t + 1 by omega, show t + 2 - 2 = t by omega, show e + 1 - 1 = e by omega]
      nlinarith
    omega

/-- **P22, Theorem `thm:prime-power-branch` (2), Dusart's step.** `e^{13} < 625000` and
`1 + 1/(25 · 13²) < 12/11`. -/
theorem dusart_step : Real.exp 13 < 625000 ∧ (1 : ℝ) + 1 / (25 * 13 ^ 2) < 12 / 11 := by
  refine ⟨?_, by norm_num⟩
  have h : Real.exp 1 < 2.7182818286 := Real.exp_one_lt_d9
  have h13 : Real.exp 13 = Real.exp 1 ^ 13 := by rw [← Real.exp_nat_mul]; norm_num
  rw [h13]
  calc Real.exp 1 ^ 13 < 2.7182818286 ^ 13 :=
        pow_lt_pow_left₀ h (Real.exp_pos 1).le (by norm_num)
    _ < 625000 := by norm_num

end Ceexp.P22
