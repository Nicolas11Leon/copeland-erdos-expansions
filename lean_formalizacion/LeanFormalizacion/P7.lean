import Mathlib

/-!
# P7 — Inverse, higher-order, fractional and vectorial modular residue operators

Formalized (labels of `paper7/modular-residue-operators.tex`, commit `b4427dc`):

* `thm:inv-collapse` (prime modular-inverse formula) — `inv_collapse`.
* `thm:inv-crt` (1) (zero-wrap-around composite inverse Fermat–CRT identity) — `inv_crt`.
* `prop:fermat-prime-reduction` — `fermat_prime_reduction`.
* `prop:half-comp` (composite half-exponent parity law) — `half_comp`.
* `thm:vectorial` (1), deterministic subspace bound (the Legendre relation behind it) —
  `corner_relation`.
* `prop:discriminant-bridge` (2), the Dickson-trace criterion `D_n(C, 1) = 2 ↔ t^n = 1` —
  `dickson_trace_criterion`.
-/

namespace Ceexp.P7

/-- **P7, Theorem `thm:inv-collapse`.** Let `p` be a prime with `p ∤ b`, and let `1 ≤ c ≤ b - 1`
with `b ∣ c p + 1` (i.e. `c ≡ (-p)^{-1} (mod b)`). Then `m := (c p + 1)/b` satisfies `1 ≤ m < p`
and `m = (b^{-1})^p` in `ℤ/pℤ`; that is, `(b^{-1})^p mod p = (c p + 1)/b`. -/
theorem inv_collapse (b p c : ℕ) (hb : 2 ≤ b) (hp : p.Prime) (hpb : ¬ p ∣ b)
    (hc1 : 1 ≤ c) (hcb : c < b) (hdvd : b ∣ c * p + 1) :
    1 ≤ (c * p + 1) / b ∧ (c * p + 1) / b < p ∧
      (((c * p + 1) / b : ℕ) : ZMod p) = ((b : ZMod p)⁻¹) ^ p := by
  haveI := Fact.mk hp
  obtain ⟨m, hm⟩ := hdvd
  have hmeq : (c * p + 1) / b = m := by rw [hm]; exact Nat.mul_div_cancel_left m (by omega)
  rw [hmeq]
  have hp2 := hp.two_le
  refine ⟨?_, ?_, ?_⟩
  · rcases Nat.eq_zero_or_pos m with h0 | h0
    · rw [h0, mul_zero] at hm; omega
    · exact h0
  · by_contra h; push Not at h
    have : b * p ≤ b * m := Nat.mul_le_mul_left b h
    have : c * p + 1 < b * p := by nlinarith
    omega
  · have hb0 : (b : ZMod p) ≠ 0 := by
      rw [Ne, ZMod.natCast_eq_zero_iff]; exact hpb
    rw [ZMod.pow_card]
    have h1 : (b : ZMod p) * (m : ZMod p) = 1 := by
      have : ((b * m : ℕ) : ZMod p) = ((c * p + 1 : ℕ) : ZMod p) := by rw [hm]
      push_cast at this; rw [this, ZMod.natCast_self, mul_zero, zero_add]
    exact (eq_inv_of_mul_eq_one_right h1)

/-- **P7, Theorem `thm:inv-crt` (1).** Let `gcd(b, k) = 1`, `p` a prime with `p ∤ b k`, and let
`1 ≤ C < k b^k` with `b^k ∣ C p + 1` (i.e. `C ≡ -p^{-1} (mod b^k)`) and
`b^{kp} (C p + 1) ≡ b^k (mod k)` (the second CRT condition). Then `R := (C p + 1)/b^k` satisfies
`1 ≤ R < k p` and `b^{kp} R ≡ 1 (mod k p)`; that is, `R = (b^{-1})^{kp} mod kp`, with no wrap-around. -/
theorem inv_crt (b k p C : ℕ) (hb : 2 ≤ b) (hk : 1 ≤ k) (hbk : Nat.Coprime b k) (hp : p.Prime)
    (hpb : ¬ p ∣ b) (hpk : ¬ p ∣ k) (hC1 : 1 ≤ C) (hCk : C < k * b ^ k)
    (h1 : b ^ k ∣ C * p + 1) (h2 : b ^ (k * p) * (C * p + 1) ≡ b ^ k [MOD k]) :
    1 ≤ (C * p + 1) / b ^ k ∧ (C * p + 1) / b ^ k < k * p ∧
      b ^ (k * p) * ((C * p + 1) / b ^ k) ≡ 1 [MOD k * p] := by
  haveI := Fact.mk hp
  obtain ⟨R, hR⟩ := h1
  have hbk0 : 0 < b ^ k := by positivity
  have hReq : (C * p + 1) / b ^ k = R := by rw [hR]; exact Nat.mul_div_cancel_left R hbk0
  rw [hReq]
  have hp2 := hp.two_le
  have hR0 : 0 < R := by
    rcases Nat.eq_zero_or_pos R with h0 | h0
    · rw [h0, mul_zero] at hR; omega
    · exact h0
  refine ⟨hR0, ?_, ?_⟩
  · by_contra h; push Not at h
    have : b ^ k * (k * p) ≤ b ^ k * R := Nat.mul_le_mul_left _ h
    have : C * p + 1 < b ^ k * (k * p) := by
      have : (C + 1) * p ≤ k * b ^ k * p := Nat.mul_le_mul_right p hCk
      nlinarith
    omega
  · -- modulo `p`: Fermat gives `b^{kp} ≡ b^k`
    have hmodp : b ^ (k * p) * R ≡ 1 [MOD p] := by
      rw [← ZMod.natCast_eq_natCast_iff]
      push_cast
      have hF : (b : ZMod p) ^ (k * p) = (b : ZMod p) ^ k := by
        rw [mul_comm, pow_mul, ZMod.pow_card]
      rw [hF]
      have : ((b ^ k * R : ℕ) : ZMod p) = ((C * p + 1 : ℕ) : ZMod p) := by rw [hR]
      push_cast at this; rw [this, ZMod.natCast_self, mul_zero, zero_add]
    -- modulo `k`: cancel `b^k`
    have hmodk : b ^ (k * p) * R ≡ 1 [MOD k] := by
      rw [hR] at h2
      have h3 : b ^ k * (b ^ (k * p) * R) ≡ b ^ k * 1 [MOD k] := by
        rw [mul_one]; calc b ^ k * (b ^ (k * p) * R) = b ^ (k * p) * (b ^ k * R) := by ring
          _ ≡ b ^ k [MOD k] := h2
      exact Nat.ModEq.cancel_left_of_coprime (by
        rw [Nat.gcd_comm]; exact (Nat.Coprime.pow_left k hbk)) h3
    have hcop : Nat.Coprime k p := Nat.coprime_comm.mp ((Nat.Prime.coprime_iff_not_dvd hp).2 hpk)
    exact (Nat.modEq_and_modEq_iff_modEq_mul hcop).1 ⟨hmodk, hmodp⟩

/-- **P7, Proposition `prop:fermat-prime-reduction`.** For every prime `p`, base `b` and `k ≥ 0`,
`b^{p^k} ≡ b (mod p)`; hence `N_b^{[k]}(p) = N_b(p)`. -/
theorem fermat_prime_reduction (b p k : ℕ) (hp : p.Prime) : b ^ (p ^ k) ≡ b [MOD p] := by
  haveI := Fact.mk hp
  rw [← ZMod.natCast_eq_natCast_iff]; push_cast
  exact ZMod.pow_card_pow (p := p) (b : ZMod p)

/-- **P7, Proposition `prop:half-comp`.** For an odd prime `p ∤ b` and `k ≥ 1`:
`b^{⌊kp/2⌋} ≡ b^{k/2}` if `k` is even, and `≡ (b/p) b^{(k-1)/2}` if `k` is odd. -/
theorem half_comp (b : ℤ) (p k : ℕ) [Fact p.Prime] (hp2 : p ≠ 2) :
    (Even k → (b : ZMod p) ^ (k * p / 2) = (b : ZMod p) ^ (k / 2)) ∧
    (Odd k → (b : ZMod p) ^ (k * p / 2) = (legendreSym p b : ZMod p) * (b : ZMod p) ^ (k / 2)) := by
  have hpodd : p % 2 = 1 := Nat.odd_iff.mp ((Fact.out : p.Prime).odd_of_ne_two hp2)
  constructor
  · rintro ⟨m, rfl⟩
    have e1 : (m + m) * p / 2 = m * p := by
      rw [show (m + m) * p = 2 * (m * p) by ring]; omega
    have e2 : (m + m) / 2 = m := by omega
    rw [e1, e2, pow_mul, ZMod.pow_card]
  · rintro ⟨m, rfl⟩
    have e1 : (2 * m + 1) * p / 2 = m * p + p / 2 := by
      have : (2 * m + 1) * p = 2 * (m * p) + p := by ring
      rw [this]; omega
    have e2 : (2 * m + 1) / 2 = m := by omega
    rw [e1, e2, pow_add, pow_mul, ZMod.pow_card, legendreSym.eq_pow]; ring

/-- **P7, Theorem `thm:vectorial` (1), deterministic subspace bound.** If a product of bases
`∏_{i ∈ S} b_i` is a square `s²` with `p ∤ s`, then `∏_{i ∈ S} (b_i/p) = 1`. Hence every corner
vector `ε(p)` is orthogonal to `ker M_b`, i.e. lies in `W_b`. -/
theorem corner_relation (p : ℕ) [Fact p.Prime] {ι : Type*} (S : Finset ι) (b : ι → ℤ) (s : ℤ)
    (hs : ∏ i ∈ S, b i = s ^ 2) (hps : (s : ZMod p) ≠ 0) :
    ∏ i ∈ S, legendreSym p (b i) = 1 := by
  have hmul : ∀ T : Finset ι, ∏ i ∈ T, legendreSym p (b i) = legendreSym p (∏ i ∈ T, b i) := by
    intro T
    classical
    induction T using Finset.induction_on with
    | empty => simp [legendreSym.at_one]
    | insert a T ha ih =>
      rw [Finset.prod_insert ha, Finset.prod_insert ha, ih, legendreSym.mul]
  rw [hmul, hs, legendreSym.sq_one' p hps]

/-- **P7, Proposition `prop:discriminant-bridge` (2), the trace criterion.** In any field, for
`t ≠ 0`: `(t^n - 1)² = t^n (t^n + t^{-n} - 2)`, hence `t^n + t^{-n} = 2 ↔ t^n = 1`
(i.e. `D_n(C, 1) ≡ 2 ↔ ord(t) ∣ n`). -/
theorem dickson_trace_criterion {F : Type*} [Field F] (t : F) (ht : t ≠ 0) (n : ℕ) :
    (t ^ n - 1) ^ 2 = t ^ n * (t ^ n + (t ^ n)⁻¹ - 2) ∧ (t ^ n + (t ^ n)⁻¹ = 2 ↔ t ^ n = 1) := by
  have htn : t ^ n ≠ 0 := pow_ne_zero n ht
  have hid : (t ^ n - 1) ^ 2 = t ^ n * (t ^ n + (t ^ n)⁻¹ - 2) := by field_simp; ring
  refine ⟨hid, ⟨fun h => ?_, fun h => by rw [h]; norm_num⟩⟩
  have : (t ^ n - 1) ^ 2 = 0 := by rw [hid, h]; ring
  have := pow_eq_zero_iff (n := 2) (by norm_num) |>.mp this
  exact sub_eq_zero.mp this

end Ceexp.P7
