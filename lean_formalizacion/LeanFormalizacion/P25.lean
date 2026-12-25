import Mathlib

/-!
# P25 — Universal Liouville towers, HCN Mersenne peaks and Carmichael laws

Formalized (labels of
`papers/universal-liouville-towers-and-hcn-congruences/universal-liouville-towers-and-hcn-congruences.tex`,
commit `b4427dc`):

* `thm:carmichael-hcn`: the exchange inequality (`exchange_step`) and the assembly
  `(p - 1) p^{a-1} ∣ n` (`lambda_assembly`).
* `thm:hcn-loc-break` (b): a prime `ℓ ∣ gcd(p - 1, b)` with `gcd(n, b) = 1` blocks `(p - 1) ∣ n`
  (`loc_break`).
* `thm:hcn-q1` (b): the third complete quotient and its distance to `M - 1` (`x3_identity`,
  `x3_minus`), and the numerical checks of (c) (`hcn_q1_numerics`).
* `prop:fermat-diag`: `b^{2p-1} ≡ b`, `b^{2p-2} ≡ 1 (mod p)` for a prime `p ∤ b` (`fermat_diag`).
* `prop:crt-semi`: `b^{pq} ≡ b^p (mod pq)` when `(p - 1) ∣ (q - 1)` (`crt_semi`).
* `cor:nb-inverse`, examples: `10^60 mod 60 = 40`, `10^12 mod 12 = 4` (`nb_examples`).
-/

namespace Ceexp.P25

/-- **P25, Theorem `thm:carmichael-hcn` (a), exchange step.** If
`(a_q + k + 1) a_P < (a_q + 1)(a_P + 1)`, then `k a_P ≤ a_q`. -/
theorem exchange_step (aq k aP : ℕ) (h : (aq + k + 1) * aP < (aq + 1) * (aP + 1)) :
    k * aP ≤ aq := by nlinarith

/-- **P25, Theorem `thm:carmichael-hcn` (b), assembly.** If `(p - 1) ∣ n`, `p^{a-1} ∣ n` and
`gcd(p - 1, p^{a-1}) = 1` (true for a prime `p`), then `(p - 1) p^{a-1} ∣ n`. -/
theorem lambda_assembly (p a n : ℕ) (hp : p.Prime) (h1 : (p - 1) ∣ n) (h2 : p ^ (a - 1) ∣ n) :
    (p - 1) * p ^ (a - 1) ∣ n := by
  have hcop : Nat.Coprime (p - 1) (p ^ (a - 1)) := by
    apply Nat.Coprime.pow_right
    have h2le := hp.two_le
    rw [Nat.coprime_comm, Nat.Prime.coprime_iff_not_dvd hp]
    intro hd
    have hle : p ≤ p - 1 := Nat.le_of_dvd (by omega) hd
    omega
  exact hcop.mul_dvd_of_dvd_of_dvd h1 h2

/-- **P25, Theorem `thm:hcn-loc-break` (b).** If a prime `ℓ` divides `p - 1` and `b`, and `gcd(n, b) = 1`,
then `(p - 1) ∤ n`. -/
theorem loc_break (ℓ p b n : ℕ) (hℓ : ℓ.Prime) (h1 : ℓ ∣ p - 1) (h2 : ℓ ∣ b) (hn : Nat.Coprime n b) :
    ¬ (p - 1) ∣ n := by
  intro hd
  have hℓn : ℓ ∣ n := h1.trans hd
  have : ℓ ∣ Nat.gcd n b := Nat.dvd_gcd hℓn h2
  rw [hn] at this
  exact hℓ.one_lt.ne' (Nat.dvd_one.mp this)

/-- **P25, Theorem `thm:hcn-q1` (b), third complete quotient.** With `S = A⁻¹ + (AB)⁻¹ + R` the three
Euclidean steps are `x₁ - (A - 1) = N/(B + 1 + ABR)`, `x₂ - 1 = (A + A²BR)/N` with
`N = B - A + 1 - (A - 1)ABR`, and `N/(A + A²BR) = (B/A - 1 + A⁻¹ - (A - 1)BR)/(1 + ABR)`. -/
theorem x3_identity (A B R : ℝ) (hA : 0 < A) (hB : 0 < B) (hR : 0 ≤ R)
    (hN : B - A + 1 - (A - 1) * A * B * R ≠ 0) :
    1 / (A⁻¹ + (A * B)⁻¹ + R) = A * B / (B + 1 + A * B * R) ∧
    A * B / (B + 1 + A * B * R) - (A - 1) =
      (B - A + 1 - (A - 1) * A * B * R) / (B + 1 + A * B * R) ∧
    (B + 1 + A * B * R) / (B - A + 1 - (A - 1) * A * B * R) - 1 =
      (A + A ^ 2 * B * R) / (B - A + 1 - (A - 1) * A * B * R) ∧
    (B - A + 1 - (A - 1) * A * B * R) / (A + A ^ 2 * B * R) =
      (B / A - 1 + A⁻¹ - (A - 1) * B * R) / (1 + A * B * R) := by
  have hd : 0 < B + 1 + A * B * R := by positivity
  have he : 0 < A + A ^ 2 * B * R := by positivity
  have hf : 0 < 1 + A * B * R := by positivity
  refine ⟨?_, ?_, ?_, ?_⟩
  · field_simp
  · rw [eq_div_iff hd.ne']; field_simp; ring
  · rw [eq_div_iff hN, sub_mul, div_mul_cancel₀ _ hN]; ring
  · rw [div_eq_div_iff he.ne' hf.ne']; field_simp

/-- **P25, Theorem `thm:hcn-q1` (b), distance to `M - 1`.** If `M A = B`, then
`(M - 1 + A⁻¹ - (A-1) B R) - (M - 1)(1 + A B R) = A⁻¹ - (B - 1) B R`. -/
theorem x3_minus (A B M R : ℝ) (_hA : A ≠ 0) (hM : M * A = B) :
    (M - 1 + A⁻¹ - (A - 1) * B * R) - (M - 1) * (1 + A * B * R) = A⁻¹ - (B - 1) * B * R := by
  have : (M - 1) * A + (A - 1) = B - 1 := by linear_combination hM
  linear_combination (-B * R) * this

/-- **P25, Theorem `thm:hcn-q1` (c), numerical checks.** -/
theorem hcn_q1_numerics :
    (6 : ℚ) / 5 / 6 ^ 6 = 1 / 38880 ∧ (1 : ℚ) / 38880 < 1 / (4 * 64 * 63) ∧ 4 * 64 * 63 = 16128 ∧
      2 * 3 ^ 18 < 5 ^ 15 ∧ 2 * 3 ^ 18 = 774840978 ∧ 5 ^ 15 = 30517578125 := by
  norm_num

/-- **P25, Proposition `prop:fermat-diag`.** For a prime `p ∤ b`: `b^{2p-1} = b` and `b^{2p-2} = 1` in
`ZMod p`. -/
theorem fermat_diag (p : ℕ) [Fact p.Prime] (b : ZMod p) (hb : b ≠ 0) :
    b ^ (2 * p - 1) = b ∧ b ^ (2 * p - 2) = 1 := by
  have hp2 : 2 ≤ p := (Fact.out : p.Prime).two_le
  have h1 : b ^ (p - 1) = 1 := ZMod.pow_card_sub_one_eq_one hb
  constructor
  · rw [show 2 * p - 1 = (p - 1) * 2 + 1 by omega, pow_succ, pow_mul, h1, one_pow, one_mul]
  · rw [show 2 * p - 2 = (p - 1) * 2 by omega, pow_mul, h1, one_pow]

/-- **P25, Proposition `prop:crt-semi`.** If `p < q` are primes not dividing `b` and `(p - 1) ∣ (q - 1)`,
then `b^{pq} ≡ b^p (mod pq)`. -/
theorem crt_semi (b p q : ℕ) (hp : p.Prime) (hq : q.Prime) (hpq : p ≠ q) (hbp : ¬ p ∣ b) (_hbq : ¬ q ∣ b)
    (hdiv : (p - 1) ∣ (q - 1)) : b ^ (p * q) ≡ b ^ p [MOD p * q] := by
  have := Fact.mk hp
  have := Fact.mk hq
  have hcop : Nat.Coprime p q := (Nat.coprime_primes hp hq).mpr hpq
  rw [← Nat.modEq_and_modEq_iff_modEq_mul hcop]
  constructor
  · rw [← ZMod.natCast_eq_natCast_iff]
    push_cast
    have hb0 : (b : ZMod p) ≠ 0 := by
      rw [Ne, ZMod.natCast_eq_zero_iff]; exact hbp
    obtain ⟨k, hk⟩ := hdiv
    have hq1 : q = (p - 1) * k + 1 := by have := hq.one_le; omega
    have hbq' : (b : ZMod p) ^ q = b := by
      rw [hq1, pow_succ, pow_mul, ZMod.pow_card_sub_one_eq_one hb0, one_pow, one_mul]
    rw [mul_comm, pow_mul, hbq']
  · rw [← ZMod.natCast_eq_natCast_iff]
    push_cast
    rw [pow_mul, ZMod.pow_card]

/-- **P25, Corollary `cor:nb-inverse`, examples.** `10^60 mod 60 = 40` and `10^12 mod 12 = 4`. -/
theorem nb_examples : 10 ^ 60 % 60 = 40 ∧ 10 ^ 12 % 12 = 4 ∧ (60 : ℚ) ⁻¹ + 13 / 20 = 40 / 60 := by
  norm_num

end Ceexp.P25
