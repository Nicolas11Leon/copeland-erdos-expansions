import Mathlib

/-!
# P8 — Möbius–Teichmüller anti-sequences of modular residue operators

Formalized (labels of `papers/mobius-teichmuller-anti-sequences/mobius-teichmuller-anti-sequences.tex`,
commit `b4427dc`). Throughout `f_b(n) = b^n mod n` and `g_b(p^r) = f_b(p^r) - f_b(p^{r-1})`.

* `thm:teichmuller`: the truncation `b^{p^{r+1}} ≡ b^{p^r} (mod p^{r+1})` (`teich_consistency`) and its
  consequence, the finite form of Part (2): `g_b(p^{r+1})` is a non-negative multiple of `p^r` below
  `p^{r+1}`, i.e. a single base-`p` digit times `p^r` (`digit_extraction`).
* `prop:boundary` (1) `2^{r+2} ∣ b^{2^r} - 1` for odd `b` and `f_b(2^r) = 1` (`two_adic_boundary`,
  `two_adic_f`); (2) `p^r ∣ b^{p^{rk}}` when `p ∣ b` (`divisible_boundary`).
* `thm:wieferich` (1), the shift identity, as a statement about `b^p mod p²` (`shift_identity`).
* `thm:semiprimes` (1) (`semiprime_equiv`) and the master formula's sign bound.
* `thm:carmichael-bound` (1) (`carmichael_pair_ge_two`) and (2) (`carmichael_g2_le`).
-/

namespace Ceexp.P8

/-- Fermat in `ℤ`: `p ∣ b^p - b`. -/
lemma fermat_int (p : ℕ) [hp : Fact p.Prime] (b : ℤ) : (p : ℤ) ∣ b ^ p - b := by
  rw [← ZMod.intCast_zmod_eq_zero_iff_dvd]; push_cast; rw [ZMod.pow_card, sub_self]

/-- **P8, Theorem `thm:teichmuller` (1), truncation form.** `p^{k+1} ∣ b^{p^{k+1}} - b^{p^k}`. -/
theorem teich_consistency (p : ℕ) [Fact p.Prime] (b : ℤ) (k : ℕ) :
    (p : ℤ) ^ (k + 1) ∣ b ^ p ^ (k + 1) - b ^ p ^ k := by
  have h := dvd_sub_pow_of_dvd_sub (fermat_int p b) k
  have e : (b ^ p) ^ p ^ k = b ^ p ^ (k + 1) := by rw [← pow_mul, pow_succ']
  rw [e] at h; exact_mod_cast h

/-- `f_b(n) = b^n mod n`. -/
def f (b n : ℕ) : ℕ := b ^ n % n

/-- **P8, Theorem `thm:teichmuller` (2), finite form.** For every prime `p` and `r ≥ 0`,
`f_b(p^r) ≤ f_b(p^{r+1})`, and `g_b(p^{r+1}) = f_b(p^{r+1}) - f_b(p^r)` equals `p^r · d` with
`0 ≤ d < p`. -/
theorem digit_extraction (p : ℕ) [hp : Fact p.Prime] (b r : ℕ) :
    f b (p ^ r) ≤ f b (p ^ (r + 1)) ∧
      ∃ d, d < p ∧ f b (p ^ (r + 1)) - f b (p ^ r) = d * p ^ r := by
  have hp1 := hp.out.one_lt
  have hpr : 0 < p ^ r := by positivity
  -- `b^{p^{r+1}} ≡ b^{p^r} (mod p^r)`
  have hmod : b ^ p ^ (r + 1) ≡ b ^ p ^ r [MOD p ^ r] := by
    have h := teich_consistency p (b : ℤ) r
    have h2 : ((p ^ r : ℕ) : ℤ) ∣ (b : ℤ) ^ p ^ (r + 1) - (b : ℤ) ^ p ^ r := by
      refine dvd_trans ?_ h; push_cast; exact pow_dvd_pow _ (Nat.le_succ r)
    exact (Nat.modEq_iff_dvd.mpr (by exact_mod_cast h2)).symm
  -- `f(p^{r+1}) mod p^r = f(p^r)`
  have hdvd : p ^ r ∣ p ^ (r + 1) := pow_dvd_pow p (Nat.le_succ r)
  have hred : f b (p ^ (r + 1)) % p ^ r = f b (p ^ r) := by
    unfold f; rw [Nat.mod_mod_of_dvd _ hdvd]; exact hmod
  have hsplit := Nat.mod_add_div (f b (p ^ (r + 1))) (p ^ r)
  rw [hred] at hsplit
  have hlt : f b (p ^ (r + 1)) < p ^ (r + 1) := Nat.mod_lt _ (by positivity)
  refine ⟨by omega, f b (p ^ (r + 1)) / p ^ r, ?_, ?_⟩
  · rw [Nat.div_lt_iff_lt_mul hpr, ← pow_succ']; rw [pow_succ] at hlt ⊢; linarith [hlt]
  · rw [mul_comm]; omega

/-- **P8, Proposition `prop:boundary` (1).** For odd `b` and `r ≥ 1`, `2^{r+2} ∣ b^{2^r} - 1`. -/
theorem two_adic_boundary (b : ℤ) (hb : Odd b) (r : ℕ) (hr : 1 ≤ r) :
    (2 : ℤ) ^ (r + 2) ∣ b ^ 2 ^ r - 1 := by
  induction r, hr using Nat.le_induction with
  | base =>
    obtain ⟨m, rfl⟩ := hb
    have : (2 * m + 1) ^ 2 ^ 1 - 1 = 4 * (m * (m + 1)) := by ring
    rw [this]
    obtain ⟨t, ht⟩ := Int.even_mul_succ_self m
    rw [ht]; exact ⟨t, by ring⟩
  | succ r hr ih =>
    have e : b ^ 2 ^ (r + 1) - 1 = (b ^ 2 ^ r - 1) * (b ^ 2 ^ r + 1) := by ring
    rw [e, pow_succ]
    have hodd : Odd (b ^ 2 ^ r) := hb.pow
    obtain ⟨t, ht⟩ := hodd
    exact mul_dvd_mul ih ⟨t + 1, by rw [ht]; ring⟩

/-- Consequence: `f_b(2^r) = 1` for odd `b ≥ 1` and `r ≥ 1`. -/
theorem two_adic_f (b : ℕ) (hb : Odd b) (r : ℕ) (hr : 1 ≤ r) : f b (2 ^ r) = 1 := by
  have h := two_adic_boundary (b : ℤ) (by exact_mod_cast hb.natCast) r hr
  have h2 : ((2 ^ r : ℕ) : ℤ) ∣ (b : ℤ) ^ 2 ^ r - 1 := by
    refine dvd_trans ?_ h; push_cast; exact pow_dvd_pow _ (by omega)
  have hb1 : 1 ≤ b ^ 2 ^ r := Nat.one_le_pow _ _ (Nat.pos_of_ne_zero (by rintro rfl; simp at hb))
  have hm : 1 ≡ b ^ 2 ^ r [MOD 2 ^ r] := Nat.modEq_iff_dvd.mpr (by push_cast; exact_mod_cast h2)
  unfold f
  have h2r : 1 < 2 ^ r := Nat.one_lt_two_pow (by omega)
  rw [← hm, Nat.mod_eq_of_lt h2r]

/-- **P8, Proposition `prop:boundary` (2).** If `p ∣ b` (`p ≥ 2`), `r ≥ 0`, `k ≥ 1`, then
`p^r ∣ b^{p^{rk}}`; hence `f_b(p^r) = f_b^{[k]}(p^r) = 0`. -/
theorem divisible_boundary (p b r k : ℕ) (hp : 2 ≤ p) (hpb : p ∣ b) (hk : 1 ≤ k) :
    p ^ r ∣ b ^ p ^ (r * k) := by
  have h1 : r ≤ p ^ r := (Nat.lt_pow_self (by omega)).le
  have h2 : p ^ r ≤ p ^ (r * k) := Nat.pow_le_pow_right (by omega) (Nat.le_mul_of_pos_right r hk)
  exact dvd_trans (pow_dvd_pow_of_dvd hpb r) (pow_dvd_pow b (h1.trans h2))

/-- **P8, Theorem `thm:wieferich` (1), shift identity.** For a prime `p ∤ b`, with `b₀ = b mod p`,
`b₁ = ⌊b/p⌋ mod p` and `q = (b^{p-1} - 1)/p`, the two base-`p` digits of `b^p mod p²` are `b₀` and
`(b₁ + b₀ q) mod p`. (By `teich_consistency`, `b^p mod p²` is `ω_p(b) mod p²`, so these are
`d₀, d₁`.) -/
theorem shift_identity (p : ℕ) [hp : Fact p.Prime] (b : ℕ) (hpb : ¬ p ∣ b) :
    (b ^ p % p ^ 2) % p = b % p ∧
      (b ^ p % p ^ 2) / p = ((b / p) % p + (b % p) * ((b ^ (p - 1) - 1) / p)) % p := by
  have hp1 := hp.out.one_lt
  have hF : b ^ (p - 1) ≡ 1 [MOD p] := by
    have hcop : Nat.Coprime b p :=
      Nat.coprime_comm.mp ((Nat.Prime.coprime_iff_not_dvd hp.out).2 hpb)
    have := Nat.ModEq.pow_totient hcop
    rwa [Nat.totient_prime hp.out] at this
  have hb1 : 1 ≤ b ^ (p - 1) :=
    Nat.one_le_pow _ _ (Nat.pos_of_ne_zero (by rintro rfl; exact hpb (dvd_zero p)))
  obtain ⟨t, ht⟩ : p ∣ b ^ (p - 1) - 1 := (Nat.modEq_iff_dvd' hb1).mp hF.symm
  have htq : (b ^ (p - 1) - 1) / p = t := by rw [ht]; exact Nat.mul_div_cancel_left t (by omega)
  rw [htq]
  generalize hq' : t = q at ht
  have hq : b ^ (p - 1) = 1 + q * p := by rw [mul_comm]; omega
  generalize hb0def : b % p = b0
  generalize hBdef : b / p = B
  have hb : b = b0 + B * p := by
    have := Nat.mod_add_div b p; rw [hb0def, hBdef] at this; rw [mul_comm]; omega
  have hpow : b ^ p = b * b ^ (p - 1) := by
    rw [← pow_succ']; congr 1; omega
  set c := (B % p + b0 * q) % p with hc
  have hb0 : b0 < p := by rw [← hb0def]; exact Nat.mod_lt _ (by omega)
  have hclt : c < p := Nat.mod_lt _ (by omega)
  -- `b^p ≡ b0 + c p (mod p²)`
  have key : b ^ p ≡ b0 + c * p [MOD p ^ 2] := by
    rw [hpow, hq]
    have hBq : B % p + b0 * q ≡ B + b0 * q [MOD p] := Nat.ModEq.add_right _ (Nat.mod_modEq B p)
    have hc' : c ≡ B + b0 * q [MOD p] := (Nat.mod_modEq _ p).trans hBq
    have e1 : b * (1 + q * p) = b0 + (B + b0 * q) * p + B * q * p ^ 2 := by
      rw [hb]; ring
    rw [e1]
    have h3 : b0 + (B + b0 * q) * p + B * q * p ^ 2 ≡ b0 + (B + b0 * q) * p [MOD p ^ 2] := by
      have : B * q * p ^ 2 ≡ 0 [MOD p ^ 2] := Nat.modEq_zero_iff_dvd.mpr (dvd_mul_left _ _)
      simpa using Nat.ModEq.add_left (b0 + (B + b0 * q) * p) this
    refine h3.trans (Nat.ModEq.add_left _ ?_)
    have := Nat.ModEq.mul_right' p hc'.symm
    rwa [show p ^ 2 = p * p by ring]
  have hlt : b0 + c * p < p ^ 2 := by
    have : b0 + c * p < p + c * p := by omega
    have : p + c * p ≤ p * p := by nlinarith
    rw [sq]; omega
  have hval : b ^ p % p ^ 2 = b0 + c * p := by rw [key, Nat.mod_eq_of_lt hlt]
  rw [hval]
  constructor
  · rw [Nat.add_mul_mod_self_right, Nat.mod_eq_of_lt hb0]
  · rw [Nat.add_mul_div_right _ _ (by omega), Nat.div_eq_of_lt hb0, zero_add]

/-- **P8, Theorem `thm:semiprimes` (1).** For primes `b < p < q`:
`f_b(pq) = b ↔ b^{pq-1} ≡ 1 (mod pq)` (equivalently `g_b(pq) = f_b(pq) - b - b = -b` iff `pq` is a
base-`b` Fermat pseudoprime). -/
theorem semiprime_equiv (b p q : ℕ) (hp : p.Prime) (hq : q.Prime) (hbp : b < p) (hpq : p < q)
    (hb : 1 ≤ b) :
    f b (p * q) = b ↔ b ^ (p * q - 1) ≡ 1 [MOD p * q] := by
  have hcop : Nat.Coprime b (p * q) := by
    apply Nat.Coprime.mul_right
    · exact Nat.Coprime.symm ((Nat.Prime.coprime_iff_not_dvd hp).2
        (fun h => absurd (Nat.le_of_dvd (by omega) h) (by omega)))
    · exact Nat.Coprime.symm ((Nat.Prime.coprime_iff_not_dvd hq).2
        (fun h => absurd (Nat.le_of_dvd (by omega) h) (by omega)))
  have hp2 := hp.two_le
  have hbpq : b < p * q := lt_of_lt_of_le hbp (Nat.le_mul_of_pos_right p (by omega))
  have hpow : b ^ (p * q) = b * b ^ (p * q - 1) := by
    rw [← pow_succ']; congr 1; have : 1 ≤ p * q := by nlinarith
    omega
  unfold f
  constructor
  · intro h
    have h1 : b * b ^ (p * q - 1) ≡ b * 1 [MOD p * q] := by
      rw [← hpow, mul_one]; unfold Nat.ModEq; rw [h, Nat.mod_eq_of_lt hbpq]
    exact Nat.ModEq.cancel_left_of_coprime (by rw [Nat.gcd_comm]; exact hcop) h1
  · intro h
    rw [hpow]
    have := Nat.ModEq.mul_left b h
    unfold Nat.ModEq at this; rw [this, mul_one, Nat.mod_eq_of_lt hbpq]

/-- **P8, Theorem `thm:carmichael-bound` (1).** For primes `p < q` and `2 ≤ b < p`,
`f_b(pq) ≥ 2`. -/
theorem carmichael_pair_ge_two (b p q : ℕ) (hp : p.Prime) (hq : q.Prime) (hpq : p < q)
    (hb2 : 2 ≤ b) (hbp : b < p) : 2 ≤ f b (p * q) := by
  haveI := Fact.mk hp
  have hpnb : ¬ p ∣ b := fun h => absurd (Nat.le_of_dvd (by omega) h) (by omega)
  have hqnb : ¬ q ∣ b := fun h => absurd (Nat.le_of_dvd (by omega) h) (by omega)
  unfold f
  by_contra hcon; push Not at hcon
  have hp2 := hp.two_le
  have hpq0 : 0 < p * q := Nat.mul_pos (by omega) (by omega)
  interval_cases h : b ^ (p * q) % (p * q)
  · -- `f = 0`: then `p ∣ b^{pq}`, so `p ∣ b`
    have : p ∣ b ^ (p * q) :=
      dvd_trans (dvd_mul_right p q) (Nat.dvd_of_mod_eq_zero h)
    exact hpnb (hp.dvd_of_dvd_pow this)
  · -- `f = 1`: `b^{pq} ≡ 1 (mod p)` gives `b^q ≡ 1`, so `ord_p(b) ∣ gcd(q, p-1) = 1`
    have h1 : b ^ (p * q) ≡ 1 [MOD p] := by
      have : b ^ (p * q) ≡ 1 [MOD p * q] := by
        unfold Nat.ModEq; rw [h, Nat.mod_eq_of_lt (by nlinarith)]
      exact Nat.ModEq.of_mul_right q this
    have hz : ((b : ZMod p)) ^ q = 1 := by
      have := (ZMod.natCast_eq_natCast_iff _ _ _).mpr h1
      push_cast at this; rwa [pow_mul, ZMod.pow_card] at this
    have hb0 : (b : ZMod p) ≠ 0 := by rw [Ne, ZMod.natCast_eq_zero_iff]; exact hpnb
    have hord1 : orderOf (b : ZMod p) ∣ q := orderOf_dvd_of_pow_eq_one hz
    have hord2 : orderOf (b : ZMod p) ∣ p - 1 := ZMod.orderOf_dvd_card_sub_one hb0
    rcases (Nat.dvd_prime hq).mp hord1 with h1' | hq'
    · have : (b : ZMod p) = 1 := orderOf_eq_one_iff.mp h1'
      have h3 : ((b - 1 : ℕ) : ZMod p) = 0 := by
        rw [Nat.cast_sub (by omega), this]; simp
      rw [ZMod.natCast_eq_zero_iff] at h3
      exact absurd (Nat.le_of_dvd (by omega) h3) (by omega)
    · rw [hq'] at hord2
      exact absurd (Nat.le_of_dvd (by omega) hord2) (by omega)

/-- **P8, Theorem `thm:carmichael-bound` (2), arithmetic core.** If `g = 8 - (F₁ + F₂ + F₃)` with
each `F_i ≥ 2`, then `g ≤ 2`, with equality iff `F₁ = F₂ = F₃ = 2`. -/
theorem carmichael_g2_le (F1 F2 F3 : ℤ) (h1 : 2 ≤ F1) (h2 : 2 ≤ F2) (h3 : 2 ≤ F3) :
    8 - (F1 + F2 + F3) ≤ 2 ∧ (8 - (F1 + F2 + F3) = 2 ↔ F1 = 2 ∧ F2 = 2 ∧ F3 = 2) := by
  constructor
  · linarith
  · constructor
    · intro h; refine ⟨?_, ?_, ?_⟩ <;> linarith
    · rintro ⟨rfl, rfl, rfl⟩; norm_num

end Ceexp.P8
