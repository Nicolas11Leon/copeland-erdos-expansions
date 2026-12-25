import Mathlib

/-!
# P24 — Bilateral near-unit barriers, hereditary trees, antiprimes and non-unique factorization

Formalized (labels of
`papers/hereditary-base-b-irreducibles-antiprimes/hereditary-base-b-irreducibles-antiprimes.tex`, commit `b4427dc`):

* `thm:barrier` (below `N`): from `y₁ y₂ = q N`, `y₁, y₂ < c = y₁ + y₂ - q`, one gets a factorization
  `A B = N` with `A, B ≥ 2` and `c ≥ A + B - 1` (`barrier_below_core`); the attaining identities
  (`barrier_attained`).
* `thm:three-refutations` (3): for a fixed `d`, at most one `d p^j` lies in `(B, m)` when `m < p₁ B`,
  `p₁ ≤ p` (`decay_one_exponent`).
* `thm:square-locked` (b): if `b` is squarefree, `k` is odd and `m b^k` is a square, then `b ∣ m`
  (`square_locked`); witnesses of (c) (`square_witnesses`).
* `thm:semiprime-nuf` (a): prime-power collapse via valuations (`pp_collapse`); (b) the example `b = 404`
  (`example_404`); the non-unique-factorization identities of (c), (d) (`nuf_identities`).
* `lem:monotone-exponent`: the swap step `s x^j y^i ≤ s x^i y^j` for `x < y`, `i ≤ j` (`swap_le`).
-/

namespace Ceexp.P24

/-- **P24, Theorem `thm:barrier`, core of the sub-unit case.** If `y₁ y₂ = q N` with `q ≥ 1`, and
`y₁ < c`, `y₂ < c` where `c + q = y₁ + y₂`, then there are `A, B ≥ 2` with `A B = N` and
`A + B ≤ c + 1`. -/
theorem barrier_below_core (y1 y2 q N c : ℕ) (hq : 1 ≤ q) (h : y1 * y2 = q * N)
    (hc : c + q = y1 + y2) (h1 : y1 < c) (h2 : y2 < c) :
    ∃ A B, A * B = N ∧ 2 ≤ A ∧ 2 ≤ B ∧ A + B ≤ c + 1 := by
  set g := Nat.gcd y1 q with hg
  have hgpos : 0 < g := Nat.gcd_pos_of_pos_right _ (by omega)
  obtain ⟨A, hA⟩ : g ∣ y1 := Nat.gcd_dvd_left _ _
  obtain ⟨hh, hH⟩ : g ∣ q := Nat.gcd_dvd_right _ _
  have hcop : Nat.Coprime A hh := by
    have := Nat.coprime_div_gcd_div_gcd (m := y1) (n := q) hgpos
    rw [← hg] at this
    have e1 : y1 / g = A := by rw [hA]; exact Nat.mul_div_cancel_left _ hgpos
    have e2 : q / g = hh := by rw [hH]; exact Nat.mul_div_cancel_left _ hgpos
    rwa [e1, e2] at this
  -- A * y2 = hh * N
  have e3 : A * y2 = hh * N := by
    have : g * (A * y2) = g * (hh * N) := by
      calc g * (A * y2) = (g * A) * y2 := by ring
        _ = y1 * y2 := by rw [hA]
        _ = q * N := h
        _ = g * (hh * N) := by rw [hH]; ring
    exact Nat.eq_of_mul_eq_mul_left hgpos this
  have hdvd : hh ∣ A * y2 := ⟨N, e3⟩
  obtain ⟨B, hB⟩ : hh ∣ y2 := hcop.symm.dvd_of_dvd_mul_left hdvd
  have hhpos : 0 < hh := by
    rcases Nat.eq_zero_or_pos hh with h0 | h0
    · rw [h0, mul_zero] at hH; omega
    · exact h0
  have hAB : A * B = N := by
    have : hh * (A * B) = hh * N := by rw [← e3, hB]; ring
    exact Nat.eq_of_mul_eq_mul_left hhpos this
  -- bounds: y2 > q gives B > g, y1 > q gives A > hh
  have hy2q : q < y2 := by omega
  have hy1q : q < y1 := by omega
  have hBg : g < B := by
    have h' : hh * g < hh * B := by rw [mul_comm hh g, ← hH, ← hB]; exact hy2q
    exact Nat.lt_of_mul_lt_mul_left h'
  have hAh : hh < A := by
    have : g * hh < g * A := by rw [← hA, ← hH]; exact hy1q
    exact Nat.lt_of_mul_lt_mul_left this
  refine ⟨A, B, hAB, by omega, by omega, ?_⟩
  -- c = g A + hh B - g hh ≥ A + B - 1
  have hc' : c + g * hh = g * A + hh * B := by rw [← hH, ← hA, ← hB]; omega
  have key : (A + B : ℤ) - 1 ≤ (g * A + hh * B : ℤ) - g * hh := by
    have h1' : (0 : ℤ) ≤ ((g : ℤ) - 1) * ((A : ℤ) - hh) := by
      apply mul_nonneg <;> push_cast <;> omega
    have h2' : (0 : ℤ) ≤ ((hh : ℤ) - 1) * ((B : ℤ) - 1) := by
      apply mul_nonneg <;> push_cast <;> omega
    nlinarith
  have : (c : ℤ) = (g * A + hh * B : ℤ) - g * hh := by
    have := congrArg (fun n : ℕ => (n : ℤ)) hc'
    push_cast at this
    linarith
  omega

/-- **P24, Theorem `thm:barrier`, attainment.** With `N = u v`: `(u - 1)(v - 1) N = (N - u)(N - v)` and
`(u + 1)(v + 1) N = (N + u)(N + v)` (in `ℤ`). -/
theorem barrier_attained (u v : ℤ) :
    (u - 1) * (v - 1) * (u * v) = (u * v - u) * (u * v - v) ∧
      (u + 1) * (v + 1) * (u * v) = (u * v + u) * (u * v + v) := by
  constructor <;> ring

/-- **P24, Theorem `thm:three-refutations` (3).** If `B < d p^i`, `d p^j < m`, `i < j`, `m < p₁ B` and
`p₁ ≤ p`, contradiction: at most one exponent per `d` lands in `(B, m)`. -/
theorem decay_one_exponent (B m d p p1 i j : ℕ) (hd : 0 < d) (hp : 1 ≤ p) (hij : i < j)
    (h1 : B < d * p ^ i) (h2 : d * p ^ j < m) (h3 : m < p1 * B) (h4 : p1 ≤ p) : False := by
  have hpj : d * p ^ j = d * p ^ i * p ^ (j - i) := by
    rw [mul_assoc, ← pow_add]; congr 2; omega
  have hpp : p ≤ p ^ (j - i) := by
    calc p = p ^ 1 := (pow_one p).symm
      _ ≤ p ^ (j - i) := Nat.pow_le_pow_right hp (by omega)
  have : B * p < d * p ^ j := by
    rw [hpj]
    calc B * p < d * p ^ i * p := Nat.mul_lt_mul_of_pos_right h1 (by omega)
      _ ≤ d * p ^ i * p ^ (j - i) := Nat.mul_le_mul_left _ hpp
  have : p1 * B ≤ B * p := by rw [mul_comm]; exact Nat.mul_le_mul_left _ h4
  omega

/-- **P24, Theorem `thm:square-locked` (b).** If `b` is squarefree, `k` is odd and `m b^k` is a perfect
square, then `b ∣ m`. -/
theorem square_locked (b m k z : ℕ) (hb : Squarefree b) (hb0 : 0 < b) (hk : Odd k)
    (h : m * b ^ k = z ^ 2) : b ∣ m := by
  obtain ⟨t, rfl⟩ := hk
  have e : m * b ^ (2 * t + 1) = (m * b) * (b ^ t) ^ 2 := by ring
  rw [e] at h
  have hdiv : (b ^ t) ^ 2 ∣ z ^ 2 := ⟨m * b, by rw [← h]; ring⟩
  obtain ⟨w, hw⟩ : b ^ t ∣ z := (Nat.pow_dvd_pow_iff (by norm_num)).mp hdiv
  have hbt : 0 < (b ^ t) ^ 2 := pow_pos (pow_pos hb0 t) 2
  have hmb : m * b = w ^ 2 := by
    rw [hw] at h
    have : (m * b) * (b ^ t) ^ 2 = w ^ 2 * (b ^ t) ^ 2 := by rw [h]; ring
    exact Nat.eq_of_mul_eq_mul_right hbt this
  have hbw : b ∣ w := (hb.dvd_pow_iff_dvd (n := 2) (by norm_num)).mp ⟨m, by rw [← hmb]; ring⟩
  obtain ⟨s, rfl⟩ := hbw
  have : m * b = b * (s ^ 2 * b) := by rw [hmb]; ring
  exact ⟨s ^ 2, Nat.eq_of_mul_eq_mul_right hb0 (by rw [this]; ring)⟩

/-- **P24, Theorem `thm:square-locked` (c), witnesses** at `b = 12`, `k = 3`. -/
theorem square_witnesses :
    1587 * 12 ^ 3 = 1656 ^ 2 ∧ 1875 * 12 ^ 3 = 1800 ^ 2 ∧ 2187 * 12 ^ 3 = 1944 ^ 2 ∧
      1587 = 3 * 23 ^ 2 ∧ 1875 = 3 * 25 ^ 2 ∧ 2187 = 3 * 27 ^ 2 := by
  norm_num

/-- **P24, Theorem `thm:semiprime-nuf` (a), prime-power collapse.** If `p` is prime and
`v_p(a), v_p(c) ≤ e - 1` (graded factors) with `2e - 2 < K` (`K = k e`, `k ≥ 2` or `e = 1`), then
`p^K ∤ a c`. -/
theorem pp_collapse (p a c e K : ℕ) (hp : p.Prime) (ha : a ≠ 0) (hc : c ≠ 0)
    (hva : a.factorization p + 1 ≤ e) (hvc : c.factorization p + 1 ≤ e) (hK : 2 * e < K + 2) :
    ¬ p ^ K ∣ a * c := by
  intro hd
  have h := (hp.pow_dvd_iff_le_factorization (mul_ne_zero ha hc)).mp hd
  rw [Nat.factorization_mul ha hc] at h
  simp only [Finsupp.add_apply] at h
  omega

set_option maxRecDepth 100000 in
/-- **P24, Theorem `thm:semiprime-nuf` (b), example `b = 404`.** No divisor of `202 · 404 = 81608` lies
strictly in `(202, 404)`, and `202² = 101 · 404`. -/
theorem example_404 : (∀ d ∈ Finset.Ioo 202 404, ¬ d ∣ 81608) ∧ 202 * 404 = 81608 ∧
    202 ^ 2 = 101 * 404 := by
  decide

/-- **P24, Theorem `thm:semiprime-nuf` (c), (d), identities.** -/
theorem nuf_identities :
    5522 * 10 ^ 4 = 6875 * 8032 ∧
    828125 * 947776 = 784877 * 10 ^ 6 ∧ 851392 * 921875 = 784877 * 10 ^ 6 ∧
    238383 * 274816 = 234023 * 6 ^ 7 ∧ 247131 * 265088 = 234023 * 6 ^ 7 ∧
    19602 * 20608 = 19481 * 12 ^ 4 ∧ 19712 * 20493 = 19481 * 12 ^ 4 ∧
    775 * 864 = 744 * 30 ^ 2 ∧ 800 * 837 = 744 * 30 ^ 2 ∧
    800 * 891 = 792 * 30 ^ 2 ∧ 825 * 864 = 792 * 30 ^ 2 ∧
    24160 * 26325 = 23556 * 30 ^ 3 ∧ 24462 * 26000 = 23556 * 30 ^ 3 := by
  norm_num

/-- **P24, Lemma `lem:monotone-exponent`, swap step.** For `x < y` and `i ≤ j`,
`s x^j y^i ≤ s x^i y^j`. -/
theorem swap_le (s x y i j : ℕ) (hxy : x ≤ y) (hij : i ≤ j) :
    s * x ^ j * y ^ i ≤ s * x ^ i * y ^ j := by
  obtain ⟨t, rfl⟩ : ∃ t, j = i + t := ⟨j - i, by omega⟩
  have : x ^ t ≤ y ^ t := Nat.pow_le_pow_left hxy t
  calc s * x ^ (i + t) * y ^ i = s * x ^ i * y ^ i * x ^ t := by ring
    _ ≤ s * x ^ i * y ^ i * y ^ t := Nat.mul_le_mul_left _ this
    _ = s * x ^ i * y ^ (i + t) := by ring

end Ceexp.P24
