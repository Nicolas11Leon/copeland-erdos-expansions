import Mathlib

/-!
# P18 — Bounded-precision decimal irreducibles, semiprime survival, coalescence of `C_b` and `Z_b`

Formalized (labels of `papers/bounded-decimal-irreducibles-and-coalescence/…coalescence.tex`,
commit `b4427dc`):

* `lem:div-interval` (`div_interval`).
* `thm:barrier` (1) (`barrier_lower`) and (2), via "every proper divisor of `n` is `≤ n / minFac n`"
  (`proper_divisor_le`, `prime_survival`).
* `lem:5smooth-gap` (`five_smooth_gap`).
* `thm:ultracold` (3): `2^{2q} mod 2q = 4` for primes `q ≥ 5` (`two_q_residue`).
* `thm:resonance`: the first digits and the parity law `a₃ = ⌊(e₂ - 2)/2⌋` (`resonance_digits`,
  `resonance_parity`).
* `thm:coalescence` (1), the Engel family `b = 4^r`: from the digit bracket on `Z_b` one gets
  `e₁(Z_b) = m`, `e₂(C_b) = 2m` and the remainder identity `x₂(C_b) = m Z_b - 1 = x₁(Z_b)`
  (`coalescence_engel`).
-/

namespace Ceexp.P18

/-- **P18, Lemma `lem:div-interval`.** For `1 ≤ m < N`: `m N = a c` with `1 ≤ a, c < N` iff `m N` has
a divisor in the open interval `(m, N)`. -/
theorem div_interval (m N : ℕ) (hm : 1 ≤ m) (hmN : m < N) :
    (∃ a c, 1 ≤ a ∧ a < N ∧ 1 ≤ c ∧ c < N ∧ m * N = a * c) ↔ (∃ a, a ∣ m * N ∧ m < a ∧ a < N) := by
  constructor
  · rintro ⟨a, c, ha1, haN, hc1, hcN, h⟩
    refine ⟨a, ⟨c, h⟩, ?_, haN⟩
    by_contra hle; push Not at hle
    have : a * c < m * N := by
      calc a * c ≤ m * c := Nat.mul_le_mul_right c hle
        _ < m * N := Nat.mul_lt_mul_of_pos_left hcN (by omega)
    omega
  · rintro ⟨a, ⟨c, hc⟩, hma, haN⟩
    have ha0 : 0 < a := by omega
    refine ⟨a, c, by omega, haN, ?_, ?_, hc⟩
    · rcases Nat.eq_zero_or_pos c with h0 | h0
      · subst h0; simp at hc; omega
      · exact h0
    · by_contra hle; push Not at hle
      have : m * N < a * c := by
        calc m * N < a * N := Nat.mul_lt_mul_of_pos_right hma (by omega)
          _ ≤ a * c := Nat.mul_le_mul_left a hle
      omega

/-- **P18, Theorem `thm:barrier` (1).** If `p ∣ b`, `1 ≤ m` and `p m < b^k`, then `a := p m` is a
divisor of `m b^k` in `(m, b^k)` (so `m` is reducible). -/
theorem barrier_lower (b k m p : ℕ) (hp : 2 ≤ p) (hpb : p ∣ b) (hk : 1 ≤ k) (hm : 1 ≤ m)
    (hlt : p * m < b ^ k) : p * m ∣ m * b ^ k ∧ m < p * m ∧ p * m < b ^ k := by
  refine ⟨?_, by nlinarith, hlt⟩
  rw [mul_comm m]
  exact mul_dvd_mul (dvd_trans hpb (dvd_pow_self b (by omega))) (dvd_refl m)

/-- Every proper divisor `a` of `n ≥ 2` satisfies `a ≤ n / minFac n`. -/
theorem proper_divisor_le (n a : ℕ) (hn : 2 ≤ n) (ha : a ∣ n) (hlt : a < n) :
    a ≤ n / n.minFac := by
  obtain ⟨c, hc⟩ := ha
  have hc1 : 2 ≤ c := by
    rcases c with _ | _ | c
    · simp at hc; omega
    · simp at hc; omega
    · omega
  have hmin : n.minFac ≤ c := by
    apply Nat.minFac_le_of_dvd hc1
    exact ⟨a, by rw [hc, mul_comm]⟩
  have hpos : 0 < n.minFac := Nat.minFac_pos n
  rw [Nat.le_div_iff_mul_le hpos]
  calc a * n.minFac ≤ a * c := Nat.mul_le_mul_left a hmin
    _ = n := hc.symm

/-- **P18, Theorem `thm:barrier` (2).** A prime `p` with `b^k / minFac b < p < b^k` (`b ≥ 2`, `k ≥ 1`)
has no divisor of `p b^k` in `(p, b^k)`; hence `p ∈ D_k^{(b)}`. -/
theorem prime_survival (b k p : ℕ) (hb : 2 ≤ b) (hk : 1 ≤ k) (hp : p.Prime)
    (hlo : b ^ k / b.minFac < p) (hhi : p < b ^ k) :
    ¬ ∃ a, a ∣ p * b ^ k ∧ p < a ∧ a < b ^ k := by
  rintro ⟨a, hdvd, hpa, hab⟩
  have hbk : 2 ≤ b ^ k := le_trans hb (Nat.le_self_pow (by omega) b)
  have hmf : (b ^ k).minFac = b.minFac := by
    have h1 : b.minFac ∣ b ^ k := dvd_trans (Nat.minFac_dvd b) (dvd_pow_self b (by omega))
    have hprime : b.minFac.Prime := Nat.minFac_prime (by omega)
    apply le_antisymm (Nat.minFac_le_of_dvd hprime.two_le h1)
    have := Nat.minFac_prime (show b ^ k ≠ 1 by omega)
    have hd : (b ^ k).minFac ∣ b := this.dvd_of_dvd_pow (Nat.minFac_dvd _)
    exact Nat.minFac_le_of_dvd this.two_le hd
  by_cases hpa' : p ∣ a
  · obtain ⟨d, rfl⟩ := hpa'
    have hd : d ∣ b ^ k := by
      have hcop : Nat.Coprime p (b ^ k) := by
        rw [Nat.Prime.coprime_iff_not_dvd hp]
        intro hpd
        have := proper_divisor_le (b ^ k) p hbk hpd hhi
        rw [hmf] at this; omega
      exact (Nat.mul_dvd_mul_iff_left hp.pos).mp hdvd
    have hd1 : 2 ≤ d := by
      rcases d with _ | _ | d
      · omega
      · omega
      · omega
    have hmin : b.minFac ≤ d := by
      rw [← hmf]; exact Nat.minFac_le_of_dvd hd1 hd
    have : b ^ k < p * b.minFac := by
      have hpos : 0 < b.minFac := Nat.minFac_pos b
      have := (Nat.div_lt_iff_lt_mul hpos).mp hlo
      linarith
    nlinarith
  · have hcop : Nat.Coprime a p := by
      rw [Nat.coprime_comm, Nat.Prime.coprime_iff_not_dvd hp]; exact hpa'
    have hd : a ∣ b ^ k := hcop.dvd_of_dvd_mul_left hdvd
    have := proper_divisor_le (b ^ k) a hbk hd hab
    rw [hmf] at this; omega

/-- **P18, Lemma `lem:5smooth-gap`.** For `k ≥ 4` and `d = 2^a 5^c` with `4 ≤ d`, `a ≤ k`,
`c ≤ k - 1`, there is a divisor `u ∣ 10^k` with `d < u` and `5u ≤ 8d`. -/
theorem five_smooth_gap (k a c : ℕ) (hk : 4 ≤ k) (ha : a ≤ k) (hc : c + 1 ≤ k)
    (hd : 4 ≤ 2 ^ a * 5 ^ c) :
    ∃ u, u ∣ 10 ^ k ∧ 2 ^ a * 5 ^ c < u ∧ 5 * u ≤ 8 * (2 ^ a * 5 ^ c) := by
  have h10 : (10 : ℕ) ^ k = 2 ^ k * 5 ^ k := by rw [show (10 : ℕ) = 2 * 5 by norm_num, mul_pow]
  rcases Nat.lt_or_ge a 2 with ha2 | ha2
  · -- `a ∈ {0, 1}` forces `c ≥ 1`; take `u = 2^{a+3} 5^{c-1}`
    have hc1 : 1 ≤ c := by
      by_contra h; push Not at h
      have : c = 0 := by omega
      subst this
      interval_cases a <;> simp at hd
    refine ⟨2 ^ (a + 3) * 5 ^ (c - 1), ?_, ?_, ?_⟩
    · rw [h10]; exact mul_dvd_mul (pow_dvd_pow 2 (by omega)) (pow_dvd_pow 5 (by omega))
    · have e : 5 ^ c = 5 * 5 ^ (c - 1) := by rw [← pow_succ']; congr 1; omega
      rw [e, pow_add]; nlinarith [pow_pos (show (0 : ℕ) < 2 by norm_num) a,
        pow_pos (show (0 : ℕ) < 5 by norm_num) (c - 1)]
    · have e : 5 ^ c = 5 * 5 ^ (c - 1) := by rw [← pow_succ']; congr 1; omega
      rw [e, pow_add]; ring_nf; omega
  · -- `a ≥ 2`; take `u = 2^{a-2} 5^{c+1}` (ratio `5/4`)
    refine ⟨2 ^ (a - 2) * 5 ^ (c + 1), ?_, ?_, ?_⟩
    · rw [h10]; exact mul_dvd_mul (pow_dvd_pow 2 (by omega)) (pow_dvd_pow 5 (by omega))
    · have e : 2 ^ a = 4 * 2 ^ (a - 2) := by
        rw [show (4 : ℕ) = 2 ^ 2 by norm_num, ← pow_add]; congr 1; omega
      rw [e, pow_succ]; nlinarith [pow_pos (show (0 : ℕ) < 2 by norm_num) (a - 2),
        pow_pos (show (0 : ℕ) < 5 by norm_num) c]
    · have e : 2 ^ a = 4 * 2 ^ (a - 2) := by
        rw [show (4 : ℕ) = 2 ^ 2 by norm_num, ← pow_add]; congr 1; omega
      rw [e, pow_succ]; nlinarith [pow_pos (show (0 : ℕ) < 2 by norm_num) (a - 2),
        pow_pos (show (0 : ℕ) < 5 by norm_num) c]

/-- **P18, Theorem `thm:ultracold` (3).** For a prime `q ≥ 5`, `2^{2q} mod 2q = 4`
(so `N₂(2q) = 4/(2q)`). -/
theorem two_q_residue (q : ℕ) (hq : q.Prime) (hq5 : 5 ≤ q) : 2 ^ (2 * q) % (2 * q) = 4 := by
  have := Fact.mk hq
  have hmodq : 2 ^ (2 * q) ≡ 4 [MOD q] := by
    rw [← ZMod.natCast_eq_natCast_iff]; push_cast
    rw [mul_comm, pow_mul, ZMod.pow_card]; norm_num
  have hmod2 : 2 ^ (2 * q) ≡ 4 [MOD 2] := by
    unfold Nat.ModEq
    rw [Nat.mod_eq_zero_of_dvd (dvd_pow_self 2 (by omega))]
  have hcop : Nat.Coprime 2 q :=
    (Nat.coprime_primes Nat.prime_two hq).mpr (by omega)
  have h := (Nat.modEq_and_modEq_iff_modEq_mul hcop).mp ⟨hmod2, hmodq⟩
  unfold Nat.ModEq at h
  rw [h, Nat.mod_eq_of_lt (by omega)]

/-- **P18, Theorem `thm:resonance`, first digits.** For `0 < ε < 1/6`, with `x = 1/2 + ε`:
`⌈1/x⌉ = 2` (Engel `e₁`), `⌊1/x⌋ = 1` (Pierce `p₁`, CF `a₁`), Engel remainder `2x - 1 = 2ε`,
`⌊1/(1 - x)⌋ = 2` (Pierce `p₂`) with remainder `1 - 2(1 - x) = 2ε`, and the CF identity
`1/x = 1 + 1/(1 + 1/(1/(4ε) - 1/2))`. -/
theorem resonance_digits (ε : ℝ) (h0 : 0 < ε) (h1 : ε < 1 / 6) :
    ⌈1 / (1 / 2 + ε)⌉ = 2 ∧ ⌊1 / (1 / 2 + ε)⌋ = 1 ∧ 2 * (1 / 2 + ε) - 1 = 2 * ε ∧
      ⌊1 / (1 - (1 / 2 + ε))⌋ = 2 ∧ 1 - 2 * (1 - (1 / 2 + ε)) = 2 * ε ∧
      1 / (1 / 2 + ε) = 1 + 1 / (1 + 1 / (1 / (4 * ε) - 1 / 2)) := by
  have hx : 0 < 1 / 2 + ε := by linarith
  have hlo : (1 : ℝ) < 1 / (1 / 2 + ε) := by rw [lt_div_iff₀ hx]; linarith
  have hhi : 1 / (1 / 2 + ε) < 2 := by rw [div_lt_iff₀ hx]; linarith
  refine ⟨?_, ?_, by ring, ?_, by ring, ?_⟩
  · rw [Int.ceil_eq_iff]; push_cast; constructor <;> linarith
  · rw [Int.floor_eq_iff]; push_cast; constructor <;> linarith
  · have hy : 0 < 1 - (1 / 2 + ε) := by linarith
    rw [Int.floor_eq_iff]; push_cast
    constructor
    · rw [le_div_iff₀ hy]; linarith
    · rw [div_lt_iff₀ hy]; linarith
  · have hy : 1 / (4 * ε) - 1 / 2 = (1 - 2 * ε) / (4 * ε) := by field_simp; ring
    have h12 : 0 < 1 - 2 * ε := by linarith
    rw [hy, one_div_div]
    have h12' : (1 : ℝ) - 2 * ε ≠ 0 := ne_of_gt h12
    have e1 : 1 + 4 * ε / (1 - 2 * ε) = (1 + 2 * ε) / (1 - 2 * ε) := by
      rw [eq_div_iff h12', add_mul, div_mul_cancel₀ _ h12']; ring
    rw [e1, one_div_div]
    have e2 : 1 + (1 - 2 * ε) / (1 + 2 * ε) = 2 / (1 + 2 * ε) := by
      have : 0 < 1 + 2 * ε := by linarith
      field_simp; ring
    rw [e2]
    have : 0 < 1 + 2 * ε := by linarith
    field_simp

/-- **P18, Theorem `thm:resonance`, parity law.** If `M ∉ ℤ` (here `M = 1/(2ε)`, `e₂ = ⌈M⌉`), then
`⌊(M - 1)/2⌋ = (⌈M⌉ - 2) / 2` (integer division), i.e. `a₃ = ⌊(e₂ - 2)/2⌋`. -/
theorem resonance_parity (M : ℝ) (hM : ∀ n : ℤ, M ≠ n) :
    ⌊(M - 1) / 2⌋ = (⌈M⌉ - 2) / 2 := by
  set c := ⌈M⌉ with hcdef
  have hc1 : (c : ℝ) - 1 < M := by
    have := Int.ceil_lt_add_one M; rw [← hcdef] at this; linarith
  have hc2 : M < c := lt_of_le_of_ne (Int.le_ceil M) (hM c)
  rw [Int.floor_eq_iff]
  rcases Int.emod_two_eq_zero_or_one c with h | h
  · have hq : (((c - 2) / 2 : ℤ) : ℝ) * 2 = (c : ℝ) - 2 := by
      have : ((c - 2) / 2 : ℤ) * 2 = c - 2 := by omega
      exact_mod_cast this
    constructor <;> linarith
  · have hq : (((c - 2) / 2 : ℤ) : ℝ) * 2 = (c : ℝ) - 3 := by
      have : ((c - 2) / 2 : ℤ) * 2 = c - 3 := by omega
      exact_mod_cast this
    constructor <;> linarith

/-- **P18, Theorem `thm:coalescence` (1).** Let `b = 3m + 1 ≥ 16` be even, `C = 2/b + Z/b` and
`3/b + 5/b² < Z < 3/b + 6/b²`. Then `⌈1/C⌉ = b/2` with remainder `Z/2`, `⌈1/Z⌉ = m`,
`⌈1/(Z/2)⌉ = 2m`, and `2m · (Z/2) - 1 = m Z - 1`: the Engel remainders `x₂(C)` and `x₁(Z)` coincide,
so all later Engel digits agree. -/
theorem coalescence_engel (m : ℕ) (hm : 5 ≤ m) (b : ℝ) (hb : b = 3 * m + 1) (Z : ℝ)
    (hZ1 : 3 / b + 5 / b ^ 2 < Z) (hZ2 : Z < 3 / b + 6 / b ^ 2) :
    ⌈1 / Z⌉ = (m : ℤ) ∧ ⌈1 / (Z / 2)⌉ = 2 * (m : ℤ) ∧ ((2 * m : ℝ) * (Z / 2) - 1 = m * Z - 1) ∧
      (b / 2) * (2 / b + Z / b) - 1 = Z / 2 := by
  have hm' : (5 : ℝ) ≤ m := by exact_mod_cast hm
  have hb16 : (16 : ℝ) ≤ b := by rw [hb]; linarith
  have hb0 : 0 < b := by linarith
  have hZ0 : 0 < Z := by
    have : 0 < 3 / b + 5 / b ^ 2 := by positivity
    linarith
  -- `1/m ≤ Z < 1/(m-1)`, i.e. `m - 1 < 1/Z ≤ m`
  have hmb : (m : ℝ) = (b - 1) / 3 := by rw [hb]; ring
  have hA : 1 / (m : ℝ) < Z := by
    rw [hmb, one_div_div]
    have : 3 / (b - 1) < 3 / b + 5 / b ^ 2 := by
      rw [div_lt_iff₀ (by linarith)]
      have : 3 / b + 5 / b ^ 2 = (3 * b + 5) / b ^ 2 := by field_simp
      rw [this, div_mul_eq_mul_div, lt_div_iff₀ (by positivity)]; nlinarith
    linarith
  have hB : Z < 1 / ((m : ℝ) - 1 / 2) := by
    rw [hmb]
    have : 3 / b + 6 / b ^ 2 < 1 / ((b - 1) / 3 - 1 / 2) := by
      have e1 : 3 / b + 6 / b ^ 2 = (3 * b + 6) / b ^ 2 := by field_simp
      have e2 : 1 / ((b - 1) / 3 - 1 / 2) = 6 / (2 * b - 5) := by field_simp; ring
      rw [e1, e2, div_lt_div_iff₀ (by positivity) (by linarith)]; nlinarith
    linarith
  have hmpos : (0 : ℝ) < m := by linarith
  refine ⟨?_, ?_, by ring, ?_⟩
  · rw [Int.ceil_eq_iff]; push_cast
    constructor
    · -- `m - 1 < 1/Z`
      rw [lt_div_iff₀ hZ0]
      have : Z * ((m : ℝ) - 1 / 2) < 1 := by
        have h := (lt_div_iff₀ (by linarith : (0 : ℝ) < (m : ℝ) - 1 / 2)).mp hB; linarith
      nlinarith
    · rw [div_le_iff₀ hZ0]
      have := (div_lt_iff₀ hmpos).mp hA; linarith
  · rw [Int.ceil_eq_iff]; push_cast
    rw [one_div_div]
    constructor
    · rw [lt_div_iff₀ hZ0]
      have h := (lt_div_iff₀ (by linarith : (0 : ℝ) < (m : ℝ) - 1 / 2)).mp hB; nlinarith
    · rw [div_le_iff₀ hZ0]
      have := (div_lt_iff₀ hmpos).mp hA; nlinarith
  · field_simp; ring

end Ceexp.P18
