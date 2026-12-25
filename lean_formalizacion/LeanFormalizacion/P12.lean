import Mathlib
import LeanFormalizacion.P8

/-!
# P12 — Prime-power residue invariance, Vandermonde laws, matrix Fermat quotients

Formalized (labels of `papers/prime-power-residue-conservation/prime-power-residue-conservation.tex`,
commit `b4427dc`):

* `thm:invariance` (a): `b^{p^{kr}} ≡ b^{p^r} (mod p^{r+1})` for every prime `p`, integer `b`,
  `r ≥ 0`, `k ≥ 1` (`invariance`).
* `thm:wieferich-equiv` (i) ⇔ (ii): for `p ∤ b`, `b^{p^r} ≡ b (mod p^r)` iff `b^{p-1} ≡ 1 (mod p^r)`
  (`wieferich_equiv`).
* `thm:radical-crt`, the cancellation step: for `gcd(b, m) = 1`,
  `b^{n^k} ≡ b^n (mod m)` iff `b^{n(n^{k-1}-1)} ≡ 1 (mod m)` (`radical_cancel`).
* `cor:powerful-refutation` (b): `n = 392` violates `N_b^{[2]}(n) = N_b(n)` for `b ∈ {2,3,5,10}`
  (`refute_392`), and `3 ∤ n(n-1)` for every `n = 2^{2a+1} 7^{2c}` (`achilles_mod3`).
* `lem:traceless`: `J² = (Δ/4) I`, `det J = -Δ/4`, `M^n = (V_n/2) I + U_n J` and
  `V_n² - Δ U_n² = 4 Q^n` (`traceless_sq`, `traceless_det`, `companion_split`, `lucas_det`).
-/

namespace Ceexp.P12

/-- **P12, Theorem `thm:invariance` (a).** For every prime `p`, integer `b`, `r ≥ 0`, `j ≥ 0`:
`p^{r+1} ∣ b^{p^{r+j}} - b^{p^r}`; with `j = (k-1) r` this is `b^{p^{kr}} ≡ b^{p^r} (mod p^{r+1})`. -/
theorem invariance (p : ℕ) [Fact p.Prime] (b : ℤ) (r j : ℕ) :
    (p : ℤ) ^ (r + 1) ∣ b ^ p ^ (r + j) - b ^ p ^ r := by
  induction j with
  | zero => simp
  | succ j ih =>
    have h := Ceexp.P8.teich_consistency p b (r + j)
    have h' : (p : ℤ) ^ (r + 1) ∣ b ^ p ^ (r + j + 1) - b ^ p ^ (r + j) :=
      dvd_trans (pow_dvd_pow _ (by omega)) h
    have e : b ^ p ^ (r + (j + 1)) - b ^ p ^ r =
        (b ^ p ^ (r + j + 1) - b ^ p ^ (r + j)) + (b ^ p ^ (r + j) - b ^ p ^ r) := by
      rw [show r + (j + 1) = r + j + 1 by ring]; ring
    rw [e]; exact dvd_add h' ih

/-- Consequence: `N_b^{[k]}(p^r) = N_b(p^r)`, i.e. `b^{(p^r)^k} ≡ b^{p^r} (mod p^r)`. -/
theorem kth_power_invariance (p : ℕ) [Fact p.Prime] (b r k : ℕ) (hk : 1 ≤ k) :
    b ^ ((p ^ r) ^ k) % p ^ r = b ^ (p ^ r) % p ^ r := by
  have h := invariance p (b : ℤ) r ((k - 1) * r)
  have e : (p ^ r) ^ k = p ^ (r + (k - 1) * r) := by
    rw [← pow_mul]; congr 1
    rcases k with _ | k
    · omega
    · simp; ring
  rw [e]
  have h2 : ((p ^ r : ℕ) : ℤ) ∣ (b : ℤ) ^ p ^ (r + (k - 1) * r) - (b : ℤ) ^ p ^ r := by
    refine dvd_trans ?_ h; push_cast; exact pow_dvd_pow _ (Nat.le_succ r)
  exact (Nat.modEq_iff_dvd.mpr (by exact_mod_cast h2)).symm

/-- **P12, Theorem `thm:wieferich-equiv` (i) ⇔ (ii).** For a prime `p ∤ b` and `r ≥ 1`:
`b^{p^r} ≡ b (mod p^r)` iff `b^{p-1} ≡ 1 (mod p^r)` (`p` is an order-`r` Wieferich prime). -/
theorem wieferich_equiv (p : ℕ) [hp : Fact p.Prime] (b : ℕ) (hpb : ¬ p ∣ b) (r : ℕ) (hr : 1 ≤ r) :
    b ^ p ^ r ≡ b [MOD p ^ r] ↔ b ^ (p - 1) ≡ 1 [MOD p ^ r] := by
  have hp1 := hp.out.one_lt
  have hb0 : b ≠ 0 := by rintro rfl; exact hpb (dvd_zero p)
  have hcop : Nat.Coprime b (p ^ r) :=
    Nat.Coprime.pow_right _ (Nat.coprime_comm.mp ((Nat.Prime.coprime_iff_not_dvd hp.out).2 hpb))
  obtain ⟨S, hS⟩ : (p - 1) ∣ p ^ r - 1 := by
    simpa using (Nat.sub_dvd_pow_sub_pow p 1 r)
  have hpr1 : 1 ≤ p ^ r := Nat.one_le_pow _ _ (by omega)
  have hsplit : b ^ p ^ r = b * (b ^ (p - 1)) ^ S := by
    rw [← pow_mul, ← hS, ← pow_succ']; congr 1; omega
  have key : b ^ p ^ r ≡ b [MOD p ^ r] ↔ (b ^ (p - 1)) ^ S ≡ 1 [MOD p ^ r] := by
    rw [hsplit]
    constructor
    · intro h
      have h' : b * (b ^ (p - 1)) ^ S ≡ b * 1 [MOD p ^ r] := by rwa [mul_one]
      exact Nat.ModEq.cancel_left_of_coprime (by rw [Nat.gcd_comm]; exact hcop) h'
    · intro h; have := h.mul_left b; rwa [mul_one] at this
  rw [key]
  constructor
  · intro h
    -- x := b^{p-1} in ZMod (p^r): x^S = 1 and x^{p^{r-1}} = 1, with gcd(S, p^{r-1}) = 1
    have hF : ((p : ℤ)) ∣ ((b : ℤ) ^ (p - 1)) - 1 := by
      have : (((b : ℤ) ^ (p - 1) - 1 : ℤ) : ZMod p) = 0 := by
        push_cast
        rw [ZMod.pow_card_sub_one_eq_one (by
          rw [Ne, ZMod.natCast_eq_zero_iff]; exact hpb), sub_self]
      exact (ZMod.intCast_zmod_eq_zero_iff_dvd _ _).mp this
    have h2 := dvd_sub_pow_of_dvd_sub hF (r - 1)
    rw [one_pow, show r - 1 + 1 = r by omega] at h2
    have hA : ((b : ZMod (p ^ r)) ^ (p - 1)) ^ (p ^ (r - 1)) = 1 := by
      have : ((((b : ℤ) ^ (p - 1)) ^ p ^ (r - 1) - 1 : ℤ) : ZMod (p ^ r)) = 0 := by
        rw [ZMod.intCast_zmod_eq_zero_iff_dvd]; exact_mod_cast h2
      push_cast at this; exact sub_eq_zero.mp this
    have hB : ((b : ZMod (p ^ r)) ^ (p - 1)) ^ S = 1 := by
      have : ((((b ^ (p - 1)) ^ S : ℕ)) : ZMod (p ^ r)) = ((1 : ℕ) : ZMod (p ^ r)) :=
        (ZMod.natCast_eq_natCast_iff _ _ _).mpr h
      push_cast at this; exact this
    have hSp : Nat.Coprime S p := by
      rw [Nat.coprime_comm, Nat.Prime.coprime_iff_not_dvd hp.out]
      intro hd
      have h3 : p ∣ p ^ r - 1 := by rw [hS]; exact dvd_mul_of_dvd_right hd _
      have h4 : p ∣ p ^ r := dvd_pow_self p (by omega)
      have h5 : p ∣ 1 := by
        have : p ^ r - 1 + 1 = p ^ r := by omega
        rw [← this] at h4; exact (Nat.dvd_add_right h3).mp h4
      exact hp.out.one_lt.ne' (Nat.dvd_one.mp h5)
    have hg : Nat.gcd S (p ^ (r - 1)) = 1 := Nat.Coprime.pow_right _ hSp
    have hx := (pow_gcd_eq_one (a := (b : ZMod (p ^ r)) ^ (p - 1))).mpr ⟨hB, hA⟩
    rw [hg, pow_one] at hx
    have : (((b ^ (p - 1) : ℕ)) : ZMod (p ^ r)) = ((1 : ℕ) : ZMod (p ^ r)) := by
      push_cast; exact hx
    exact (ZMod.natCast_eq_natCast_iff _ _ _).mp this
  · intro h
    have := h.pow S; rwa [one_pow] at this

/-- **P12, Theorem `thm:radical-crt`, cancellation step.** If `gcd(b, m) = 1` and `k ≥ 1`, `n ≥ 1`:
`b^{n^k} ≡ b^n (mod m)` iff `b^{n (n^{k-1} - 1)} ≡ 1 (mod m)`. -/
theorem radical_cancel (b m n k : ℕ) (hbm : Nat.Coprime b m) (hn : 1 ≤ n) (hk : 1 ≤ k) :
    b ^ (n ^ k) ≡ b ^ n [MOD m] ↔ b ^ (n * (n ^ (k - 1) - 1)) ≡ 1 [MOD m] := by
  have hle : 1 ≤ n ^ (k - 1) := Nat.one_le_pow _ _ hn
  have e : n ^ k = n + n * (n ^ (k - 1) - 1) := by
    have : n ^ k = n * n ^ (k - 1) := by
      rw [← pow_succ']; congr 1; omega
    rw [this, Nat.mul_sub, mul_one]; have : n ≤ n * n ^ (k - 1) := Nat.le_mul_of_pos_right n hle
    omega
  rw [e, pow_add]
  have hc : Nat.Coprime (b ^ n) m := Nat.Coprime.pow_left _ hbm
  constructor
  · intro h
    have h' : b ^ n * b ^ (n * (n ^ (k - 1) - 1)) ≡ b ^ n * 1 [MOD m] := by rwa [mul_one]
    exact Nat.ModEq.cancel_left_of_coprime (by rw [Nat.gcd_comm]; exact hc) h'
  · intro h; simpa using h.mul_left (b ^ n)

set_option exponentiation.threshold 200000 in
/-- **P12, Corollary `cor:powerful-refutation` (b), smallest instance.** For `b ∈ {2,3,5,10}`,
`b^{392²} ≢ b^{392} (mod 392)`, so `N_b^{[2]}(392) ≠ N_b(392)`. -/
theorem refute_392 :
    2 ^ (392 ^ 2) % 392 ≠ 2 ^ 392 % 392 ∧ 3 ^ (392 ^ 2) % 392 ≠ 3 ^ 392 % 392 ∧
      5 ^ (392 ^ 2) % 392 ≠ 5 ^ 392 % 392 ∧ 10 ^ (392 ^ 2) % 392 ≠ 10 ^ 392 % 392 := by
  refine ⟨?_, ?_, ?_, ?_⟩ <;> decide

/-- **P12, Corollary `cor:powerful-refutation` (b), the mod-3 obstruction.** For
`n = 2^{2a+1} 7^{2c}`, `3 ∤ n (n - 1)`. -/
theorem achilles_mod3 (a c : ℕ) :
    ¬ 3 ∣ (2 ^ (2 * a + 1) * 7 ^ (2 * c)) * (2 ^ (2 * a + 1) * 7 ^ (2 * c) - 1) := by
  have h2 : 2 ^ (2 * a + 1) % 3 = 2 := by
    rw [pow_succ, pow_mul, Nat.mul_mod, Nat.pow_mod]; norm_num
  have h7 : 7 ^ (2 * c) % 3 = 1 := by
    rw [Nat.pow_mod]; norm_num
  have hn : (2 ^ (2 * a + 1) * 7 ^ (2 * c)) % 3 = 2 := by
    rw [Nat.mul_mod, h2, h7]
  have hpos : 1 ≤ 2 ^ (2 * a + 1) * 7 ^ (2 * c) := Nat.one_le_iff_ne_zero.mpr (by positivity)
  intro h
  have := (Nat.Prime.dvd_mul Nat.prime_three).mp h
  rcases this with h1 | h1
  · omega
  · omega

/-! ### Traceless companion representation (`lem:traceless`) -/

open Matrix

/-- Lucas sequences `U_n(P, Q)`, `V_n(P, Q)` over `ℚ`. -/
def U (P Q : ℚ) : ℕ → ℚ
  | 0 => 0
  | 1 => 1
  | (n + 2) => P * U P Q (n + 1) - Q * U P Q n

def V (P Q : ℚ) : ℕ → ℚ
  | 0 => 2
  | 1 => P
  | (n + 2) => P * V P Q (n + 1) - Q * V P Q n

/-- Companion matrix and traceless part. -/
def Mc (P Q : ℚ) : Matrix (Fin 2) (Fin 2) ℚ := !![P, -Q; 1, 0]
def Jc (P Q : ℚ) : Matrix (Fin 2) (Fin 2) ℚ := !![P / 2, -Q; 1, -P / 2]

/-- **P12, Lemma `lem:traceless`.** `J² = (Δ/4) I`. -/
theorem traceless_sq (P Q : ℚ) : Jc P Q * Jc P Q = ((P ^ 2 - 4 * Q) / 4) • (1 : Matrix (Fin 2) (Fin 2) ℚ) := by
  ext i j; fin_cases i <;> fin_cases j <;> simp [Jc, Matrix.mul_apply, Fin.sum_univ_two] <;> ring

/-- **P12, Lemma `lem:traceless`.** `det J = -Δ/4`. -/
theorem traceless_det (P Q : ℚ) : (Jc P Q).det = -((P ^ 2 - 4 * Q) / 4) := by
  simp [Jc, Matrix.det_fin_two]; ring

/-- **P12, Lemma `lem:traceless`.** `M^n = (V_n/2) I + U_n J` for every `n`. -/
theorem companion_split (P Q : ℚ) (n : ℕ) :
    Mc P Q ^ n = (V P Q n / 2) • (1 : Matrix (Fin 2) (Fin 2) ℚ) + U P Q n • Jc P Q := by
  induction n using Nat.strong_induction_on with
  | _ n ih =>
    match n, ih with
    | 0, _ => ext i j; fin_cases i <;> fin_cases j <;> simp [U, V]
    | 1, _ => ext i j; fin_cases i <;> fin_cases j <;> simp [U, V, Mc, Jc] <;> ring
    | (n + 2), ih =>
      have h1 := ih (n + 1) (by omega)
      have h0 := ih n (by omega)
      have hM : Mc P Q ^ (n + 2) = P • Mc P Q ^ (n + 1) - Q • Mc P Q ^ n := by
        have hCH : Mc P Q * Mc P Q = P • Mc P Q - Q • (1 : Matrix (Fin 2) (Fin 2) ℚ) := by
          ext i j; fin_cases i <;> fin_cases j <;> simp [Mc, Matrix.mul_apply, Fin.sum_univ_two] <;> ring
        rw [pow_succ, pow_succ, mul_assoc, hCH, mul_sub, mul_smul_comm, mul_smul_comm, mul_one,
          ← pow_succ]
      rw [hM, h1, h0]
      ext i j; fin_cases i <;> fin_cases j <;> simp [U, V, Jc] <;> ring

/-- **P12, Lemma `lem:traceless`.** `V_n² - Δ U_n² = 4 Q^n`. -/
theorem lucas_det (P Q : ℚ) (n : ℕ) : V P Q n ^ 2 - (P ^ 2 - 4 * Q) * U P Q n ^ 2 = 4 * Q ^ n := by
  have h := congrArg Matrix.det (companion_split P Q n)
  rw [Matrix.det_pow] at h
  have hdM : (Mc P Q).det = Q := by simp [Mc, Matrix.det_fin_two]
  rw [hdM] at h
  have : ((V P Q n / 2) • (1 : Matrix (Fin 2) (Fin 2) ℚ) + U P Q n • Jc P Q).det =
      V P Q n ^ 2 / 4 - (P ^ 2 - 4 * Q) / 4 * U P Q n ^ 2 := by
    simp [Jc, Matrix.det_fin_two]; ring
  rw [this] at h
  linarith

end Ceexp.P12
