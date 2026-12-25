import LeanFormalizacion.P1

/-!
# P2 — m-bonacci Pierce remainder chains

Formalized (labels of `paper2/luroth-mbonacci-concatenations.tex`, commit `b4427dc`):

* `thm:mbonacci` (Complete m-bonacci Pierce remainder-chain classification), Parts 1 and 2 —
  `mbonacci_prefix`, `mbonacci_fifth`, stated for the Pierce expansion of the real number
  `b^{m-1} / D_m(b)` (definitions `PBegins`, `pAfter`, `pDigit` of `P1.lean`).
* `cor:mbonacci-max` (exact global maximum Pierce length), the arithmetic core: the remainder
  chain started at `r` has at most `r` further terms, with equality iff `D ≡ -1 (mod s)` for every
  `2 ≤ s ≤ r` — `chainLen_le`, `chainLen_eq_iff`.

`D_m(b) = b^m - (b^{m-1} + ⋯ + 1)` is defined by the recursion `D_1 = b - 1`,
`D_{m+1} = b D_m - 1` (`Dm`); `Dm_eq_sum` checks the closed form in `ℤ`.
-/

namespace Ceexp.P2

open Ceexp.P1

/-! ## Pierce expansions of rationals: the remainder chain -/

/-- One Pierce step on `r / D` (`0 < r < D`): digit `D / r`, new numerator `D % r`. -/
theorem pierce_rat_step (D r : ℕ) (hr : 0 < r) (hrD : r < D) :
    0 < ((r : ℝ) / D) ∧ pDigit ((r : ℝ) / D) = D / r ∧
      pStep ((r : ℝ) / D) = ((D % r : ℕ) : ℝ) / D := by
  have hD : (0 : ℝ) < D := by exact_mod_cast (lt_of_lt_of_le hr hrD.le)
  have hr' : (0 : ℝ) < r := by exact_mod_cast hr
  have hdig : pDigit ((r : ℝ) / D) = D / r := by
    unfold pDigit
    rw [one_div_div]
    exact Nat.floor_div_eq_div D r
  refine ⟨by positivity, hdig, ?_⟩
  rw [pStep, hdig]
  have h := Nat.div_add_mod D r
  have : ((D % r : ℕ) : ℝ) = (D : ℝ) - ((D / r : ℕ) : ℝ) * r := by
    have h' : ((r * (D / r) + D % r : ℕ) : ℝ) = D := by exact_mod_cast h
    push_cast at h'; linarith
  rw [this]; field_simp; try ring

/-- The remainder chain of `r / D` begins with the digits `l`. -/
def ChainBegins (D : ℕ) : List ℕ → ℕ → Prop
  | [], _ => True
  | q :: qs, r => 0 < r ∧ D / r = q ∧ ChainBegins D qs (D % r)

/-- Numerator after consuming `l`. -/
def chainAfter (D : ℕ) : List ℕ → ℕ → ℕ
  | [], r => r
  | _ :: qs, r => chainAfter D qs (D % r)

/-- The remainder chain computes the Pierce expansion of `r / D`. -/
theorem chain_iff_pierce (D : ℕ) (l : List ℕ) (r : ℕ) (hrD : r < D) :
    (ChainBegins D l r ↔ PBegins l ((r : ℝ) / D)) ∧
      (ChainBegins D l r → pAfter l ((r : ℝ) / D) = ((chainAfter D l r : ℕ) : ℝ) / D) := by
  induction l generalizing r with
  | nil => simp [ChainBegins, PBegins, chainAfter, pAfter]
  | cons q qs ih =>
    rcases Nat.eq_zero_or_pos r with h0 | hr
    · subst h0; simp [ChainBegins, PBegins]
    obtain ⟨hpos, hdig, hstep⟩ := pierce_rat_step D r hr hrD
    have hlt : D % r < D := lt_of_lt_of_le (Nat.mod_lt _ hr) hrD.le
    obtain ⟨ihiff, ihaft⟩ := ih (D % r) hlt
    simp only [ChainBegins, PBegins, hdig, hstep, chainAfter, pAfter]
    constructor
    · constructor
      · rintro ⟨_, hq, hrest⟩; exact ⟨hpos, hq, ihiff.1 hrest⟩
      · rintro ⟨_, hq, hrest⟩; exact ⟨hr, hq, ihiff.2 hrest⟩
    · rintro ⟨_, _, hrest⟩; exact ihaft hrest

/-! ## `D_m(b)` -/

/-- `D_m(b)`: `D_1 = b - 1`, `D_{m+1} = b D_m - 1` (natural-number version). -/
def Dm : ℕ → ℕ → ℕ
  | 0, _ => 0
  | 1, b => b - 1
  | m + 2, b => b * Dm (m + 1) b - 1

/-- Integer version of the same recursion, valid for every integer argument. -/
def DZ : ℕ → ℤ → ℤ
  | 0, _ => 0
  | 1, x => x - 1
  | m + 2, x => x * DZ (m + 1) x - 1

theorem DZ_sum (m : ℕ) (hm : 1 ≤ m) (x : ℤ) :
    DZ m x = x ^ m - ∑ j ∈ Finset.range m, x ^ j := by
  induction m with
  | zero => omega
  | succ n ih =>
    rcases Nat.eq_zero_or_pos n with h0 | hn
    · subst h0; simp [DZ]
    · obtain ⟨k, rfl⟩ : ∃ k, n = k + 1 := ⟨n - 1, by omega⟩
      show x * DZ (k + 1) x - 1 = _
      rw [ih (by omega), Finset.sum_range_succ' _ (k + 1)]
      simp only [pow_succ, pow_zero, ← Finset.sum_mul]
      ring

/-- `D_m(b) = b^m - ∑_{j<m} b^j` and the natural-number recursion agree for `b ≥ 2`. -/
theorem Dm_pos_lt (m b : ℕ) (hm : 1 ≤ m) (hb : 2 ≤ b) :
    (Dm m b : ℤ) = DZ m b ∧ 1 ≤ Dm m b ∧ Dm m b < b ^ m := by
  induction m with
  | zero => omega
  | succ n ih =>
    rcases Nat.eq_zero_or_pos n with h0 | hn
    · subst h0; simp [Dm, DZ] <;> omega
    · obtain ⟨k, rfl⟩ : ∃ k, n = k + 1 := ⟨n - 1, by omega⟩
      obtain ⟨e, h1, h2⟩ := ih (by omega)
      have hD : Dm (k + 2) b = b * Dm (k + 1) b - 1 := rfl
      have hpos : 1 ≤ b * Dm (k + 1) b := Nat.one_le_iff_ne_zero.mpr (by positivity)
      refine ⟨?_, ?_, ?_⟩
      · rw [hD, Nat.cast_sub hpos]; push_cast; rw [e]; rfl
      · rw [hD]
        have : 2 ≤ b * Dm (k + 1) b := by nlinarith
        omega
      · rw [hD, pow_succ]
        have : b * Dm (k + 1) b < b * b ^ (k + 1) := Nat.mul_lt_mul_of_pos_left h2 (by omega)
        rw [mul_comm (b ^ (k + 1)) b]; omega

theorem Dm_succ (m b : ℕ) (hm : 1 ≤ m) (hb : 2 ≤ b) : Dm (m + 1) b + 1 = b * Dm m b := by
  obtain ⟨k, rfl⟩ : ∃ k, m = k + 1 := ⟨m - 1, by omega⟩
  have h := (Dm_pos_lt (k + 1) b (by omega) hb).2.1
  show b * Dm (k + 1) b - 1 + 1 = _
  have : 1 ≤ b * Dm (k + 1) b := by nlinarith
  omega

/-- `(x - y) ∣ D_m(x) - D_m(y)`. -/
theorem DZ_sub_dvd (m : ℕ) (x y : ℤ) : (x - y) ∣ DZ m x - DZ m y := by
  induction m using Nat.strong_induction_on with
  | _ n ih =>
    match n, ih with
    | 0, _ => simp [DZ]
    | 1, _ => exact ⟨1, by simp [DZ]⟩
    | k + 2, ih =>
      obtain ⟨c, hc⟩ := ih (k + 1) (by omega)
      refine ⟨x * c + DZ (k + 1) y, ?_⟩
      show x * DZ (k + 1) x - 1 - (y * DZ (k + 1) y - 1) = _
      have : DZ (k + 1) x = DZ (k + 1) y + (x - y) * c := by linarith
      rw [this]; ring

theorem DZ_one (m : ℕ) (hm : 1 ≤ m) : DZ m 1 = 1 - m := by
  induction m with
  | zero => omega
  | succ n ih =>
    rcases Nat.eq_zero_or_pos n with h0 | hn
    · subst h0; simp [DZ]
    · obtain ⟨k, rfl⟩ : ∃ k, n = k + 1 := ⟨n - 1, by omega⟩
      show 1 * DZ (k + 1) 1 - 1 = _
      rw [ih (by omega)]; push_cast; ring

theorem Dm_mono (j b : ℕ) (hj : 1 ≤ j) (hb : 2 ≤ b) : Dm j b ≤ Dm (j + 1) b := by
  have h1 := Dm_succ j b hj hb
  have h2 := (Dm_pos_lt j b hj hb).2.1
  nlinarith

theorem Dm_ge_two (k b : ℕ) (hb : 2 ≤ b) : Dm 2 b ≤ Dm (k + 2) b := by
  induction k with
  | zero => exact le_refl _
  | succ j ih => exact le_trans ih (Dm_mono (j + 2) b (by omega) hb)

/-- `D_{n+1}(b) = (b - 2) b^n + D_n(b)`. -/
theorem Dm_step_one (n b : ℕ) (hn : 1 ≤ n) (hb : 2 ≤ b) :
    (Dm (n + 1) b : ℤ) = ((b : ℤ) - 2) * (b : ℤ) ^ n + Dm n b := by
  rw [(Dm_pos_lt (n + 1) b (by omega) hb).1, (Dm_pos_lt n b hn hb).1, DZ_sum _ (by omega),
    DZ_sum _ hn, Finset.sum_range_succ]
  ring

/-! ## `thm:mbonacci` -/

/-- The four division steps of Part 1 of `thm:mbonacci`. -/
theorem mbonacci_chain (m b : ℕ) (hm : 3 ≤ m) (hb : m ≤ b) :
    ChainBegins (Dm m b) [b - 2, b - 1, b, (Dm m b - (b - m)) / (b - 1)] (b ^ (m - 1)) ∧
      chainAfter (Dm m b) [b - 2, b - 1, b, (Dm m b - (b - m)) / (b - 1)] (b ^ (m - 1)) = b - m ∧
      b < (Dm m b - (b - m)) / (b - 1) ∧ b ^ (m - 1) < Dm m b := by
  obtain ⟨k, rfl⟩ : ∃ k, m = k + 3 := ⟨m - 3, by omega⟩
  have hb2 : 2 ≤ b := by omega
  have hpow : k + 3 - 1 = k + 2 := by omega
  rw [hpow]
  set D := Dm (k + 3) b with hDdef
  set E := Dm (k + 2) b with hEdef
  have hE := Dm_pos_lt (k + 2) b (by omega) hb2
  have hDE : D + 1 = b * E := Dm_succ (k + 2) b (by omega) hb2
  have h2 : Dm 2 b = b * (b - 1) - 1 := rfl
  have hEb : b + 2 ≤ E := by
    have := Dm_ge_two k b hb2
    have : b * (b - 1) ≥ 3 * (b - 1) := Nat.mul_le_mul_right _ (by omega)
    have : b * (b - 1) ≥ b + 3 := by
      obtain ⟨c, rfl⟩ : ∃ c, b = c + 3 := ⟨b - 3, by omega⟩
      have : c + 3 - 1 = c + 2 := by omega
      rw [this]; nlinarith
    omega
  have hstep1 : (D : ℤ) = ((b : ℤ) - 2) * (b : ℤ) ^ (k + 2) + E :=
    Dm_step_one (k + 2) b (by omega) hb2
  have hstep1' : D = E + b ^ (k + 2) * (b - 2) := by
    have : ((b - 2 : ℕ) : ℤ) = (b : ℤ) - 2 := by rw [Nat.cast_sub (by omega)]; simp
    zify; rw [this, hstep1]; ring
  have hrD : b ^ (k + 2) < D := by
    rw [hstep1']
    have : b ^ (k + 2) * 1 ≤ b ^ (k + 2) * (b - 2) := Nat.mul_le_mul_left _ (by omega)
    omega
  -- step 1
  have s1 := (Nat.div_mod_unique (a := D) (by positivity : 0 < b ^ (k + 2))).2
    ⟨hstep1'.symm, hE.2.2⟩
  -- step 2: `D = (E - 1) + E (b - 1)`
  have s2 := (Nat.div_mod_unique (a := D) (d := b - 1) (c := E - 1) (by omega : 0 < E)).2
    ⟨by
      have : E * (b - 1) + E = b * E := by
        obtain ⟨c, rfl⟩ : ∃ c, b = c + 1 := ⟨b - 1, by omega⟩
        simp only [Nat.add_sub_cancel]; ring
      omega, by omega⟩
  -- step 3: `D = (b - 1) + (E - 1) b`
  have s3 := (Nat.div_mod_unique (a := D) (d := b) (c := b - 1) (by omega : 0 < E - 1)).2
    ⟨by
      have : (E - 1) * b + b = b * E := by
        rw [Nat.sub_mul, one_mul, mul_comm b E]
        have : b ≤ E * b := Nat.le_mul_of_pos_left b (by omega)
        omega
      omega, by omega⟩
  -- step 4: `D ≡ b - m (mod b - 1)`
  have hcong : (b - 1) ∣ D - (b - (k + 3)) := by
    have h1 := DZ_sub_dvd (k + 3) (b : ℤ) 1
    rw [DZ_one _ (by omega), ← (Dm_pos_lt (k + 3) b (by omega) hb2).1] at h1
    have hle : b - (k + 3) ≤ D := by omega
    have : ((D - (b - (k + 3)) : ℕ) : ℤ) = (D : ℤ) - (1 - ((k + 3 : ℕ) : ℤ)) - ((b : ℤ) - 1) := by
      rw [Nat.cast_sub hle, Nat.cast_sub (by omega)]; push_cast; ring
    have hb1 : ((b - 1 : ℕ) : ℤ) = (b : ℤ) - 1 := by rw [Nat.cast_sub (by omega)]; simp
    rw [← Int.natCast_dvd_natCast, this, hb1]
    exact dvd_sub h1 (dvd_refl _)
  set q4 := (D - (b - (k + 3))) / (b - 1) with hq4
  have hq4eq : D = (b - (k + 3)) + (b - 1) * q4 := by
    rw [hq4, Nat.mul_div_cancel' hcong]; omega
  have s4 := (Nat.div_mod_unique (a := D) (d := q4) (c := b - (k + 3)) (by omega : 0 < b - 1)).2
    ⟨hq4eq.symm, by omega⟩
  have hq4b : b < q4 := by
    by_contra hc
    push Not at hc
    have h1 : (b - 1) * q4 ≤ (b - 1) * b := Nat.mul_le_mul_left _ hc
    have h2 : b * E ≥ b * (b + 2) := Nat.mul_le_mul_left _ hEb
    have h3 : (b - 1) * b + b = b * b := by
      rw [Nat.sub_mul, one_mul]
      have : b ≤ b * b := Nat.le_mul_self b
      omega
    have h4 : b * (b + 2) = b * b + 2 * b := by ring
    omega
  refine ⟨?_, ?_, hq4b, hrD⟩
  · simp only [ChainBegins]
    rw [s1.2, s2.2, s3.2]
    exact ⟨by positivity, s1.1, by omega, s2.1, by omega, s3.1, by omega, s4.1, trivial⟩
  · simp only [chainAfter]
    rw [s1.2, s2.2, s3.2, s4.2]

/-- **P2, Theorem `thm:mbonacci`, Part 1.** For `m ≥ 3` and `b ≥ m`, the Pierce expansion of
`b^{m-1}/D_m(b)` begins with `[b - 2, b - 1, b, (D_m(b) - (b - m))/(b - 1)]` (strictly increasing),
the remainder after these four terms is `(b - m)/D_m(b)`, so the expansion has length exactly `4`
iff `b = m`. -/
theorem mbonacci_prefix (m b : ℕ) (hm : 3 ≤ m) (hb : m ≤ b) :
    PBegins [b - 2, b - 1, b, (Dm m b - (b - m)) / (b - 1)] ((b : ℝ) ^ (m - 1) / Dm m b) ∧
      pAfter [b - 2, b - 1, b, (Dm m b - (b - m)) / (b - 1)] ((b : ℝ) ^ (m - 1) / Dm m b) =
        ((b - m : ℕ) : ℝ) / Dm m b ∧
      b < (Dm m b - (b - m)) / (b - 1) ∧
      (pAfter [b - 2, b - 1, b, (Dm m b - (b - m)) / (b - 1)]
        ((b : ℝ) ^ (m - 1) / Dm m b) = 0 ↔ b = m) := by
  obtain ⟨hc, hafter, hq4, hlt⟩ := mbonacci_chain m b hm hb
  obtain ⟨hiff, haft⟩ := chain_iff_pierce (Dm m b) _ (b ^ (m - 1)) hlt
  have hcast : ((b ^ (m - 1) : ℕ) : ℝ) = (b : ℝ) ^ (m - 1) := by push_cast; rfl
  rw [hcast] at hiff haft
  have hP := hiff.1 hc
  have hA := haft hc
  rw [hafter] at hA
  have hD : (0 : ℝ) < Dm m b := by exact_mod_cast lt_of_le_of_lt (Nat.zero_le _) hlt
  refine ⟨hP, hA, hq4, ?_⟩
  rw [hA, div_eq_zero_iff]
  constructor
  · rintro (h | h)
    · have : b - m = 0 := by exact_mod_cast h
      omega
    · exact absurd h hD.ne'
  · intro h; left; subst h; simp

/-- `D_m` is monotone in the base. -/
theorem Dm_mono_base (m : ℕ) {b b' : ℕ} (hbb : b ≤ b') : Dm m b ≤ Dm m b' := by
  induction m using Nat.strong_induction_on with
  | _ n ih =>
    match n, ih with
    | 0, _ => exact le_refl _
    | 1, _ => exact Nat.sub_le_sub_right hbb 1
    | k + 2, ih =>
      exact Nat.sub_le_sub_right (Nat.mul_le_mul hbb (ih (k + 1) (by omega))) 1

/-- **P2, Theorem `thm:mbonacci`, Part 2.** For `b > m ≥ 3`, the fifth Pierce term of
`b^{m-1}/D_m(b)` is `⌊D_m(b)/(b - m)⌋` and the fifth remainder is `r₅/D_m(b)` with
`r₅ = D_m(b) mod (b - m) = D_m(m) mod (b - m)`; in particular the expansion has length exactly `5`
iff `(b - m) ∣ D_m(m)`. -/
theorem mbonacci_fifth (m b : ℕ) (hm : 3 ≤ m) (hb : m < b) :
    let x := (b : ℝ) ^ (m - 1) / Dm m b
    let l := [b - 2, b - 1, b, (Dm m b - (b - m)) / (b - 1)]
    pDigit (pAfter l x) = Dm m b / (b - m) ∧
      pStep (pAfter l x) = ((Dm m b % (b - m) : ℕ) : ℝ) / Dm m b ∧
      Dm m b % (b - m) = Dm m m % (b - m) ∧
      (pStep (pAfter l x) = 0 ↔ (b - m) ∣ Dm m m) := by
  intro x l
  obtain ⟨-, hA, -, -⟩ := mbonacci_prefix m b hm hb.le
  obtain ⟨-, -, -, hlt⟩ := mbonacci_chain m b hm hb.le
  have hbmD : b - m < Dm m b := by
    have : b - m < b ^ (m - 1) := by
      have : b ≤ b ^ (m - 1) := by
        calc b = b ^ 1 := (pow_one b).symm
          _ ≤ b ^ (m - 1) := Nat.pow_le_pow_right (by omega) (by omega)
      omega
    omega
  obtain ⟨-, hdig, hstep⟩ := pierce_rat_step (Dm m b) (b - m) (by omega) hbmD
  have hmod : Dm m b % (b - m) = Dm m m % (b - m) := by
    have h1 := DZ_sub_dvd m (b : ℤ) (m : ℤ)
    rw [← (Dm_pos_lt m b (by omega) (by omega)).1, ← (Dm_pos_lt m m (by omega) (by omega)).1] at h1
    have hbm : ((b - m : ℕ) : ℤ) = (b : ℤ) - m := by rw [Nat.cast_sub hb.le]
    rw [← hbm] at h1
    exact ((Nat.modEq_iff_dvd' (by
      have := Dm_mono_base m hb.le; omega)).2 (by
        rw [← Int.natCast_dvd_natCast]; push_cast [Nat.cast_sub]
        have : ((Dm m b - Dm m m : ℕ) : ℤ) = (Dm m b : ℤ) - Dm m m := by
          rw [Nat.cast_sub (Dm_mono_base m hb.le)]
        rw [this]; exact h1)).symm
  have hD : (0 : ℝ) < Dm m b := by exact_mod_cast lt_of_le_of_lt (Nat.zero_le _) hlt
  refine ⟨by rw [hA]; exact hdig, by rw [hA]; exact hstep, hmod, ?_⟩
  rw [hA, hstep, div_eq_zero_iff, hmod]
  constructor
  · rintro (h | h)
    · exact Nat.dvd_of_mod_eq_zero (by exact_mod_cast h)
    · exact absurd h hD.ne'
  · intro h; left; exact_mod_cast Nat.mod_eq_zero_of_dvd h


/-! ## `cor:mbonacci-max`: exact maximal length -/

/-- Number of terms of the Pierce expansion of `r / D` computed by the remainder chain
(the "Pierce length" of `cor:mbonacci-max`). -/
def chainLen (D : ℕ) (r : ℕ) : ℕ :=
  if h : r = 0 then 0 else 1 + chainLen D (D % r)
termination_by r
decreasing_by exact Nat.mod_lt _ (Nat.pos_of_ne_zero h)

theorem chainLen_zero (D : ℕ) : chainLen D 0 = 0 := by rw [chainLen]; simp

theorem chainLen_pos (D r : ℕ) (hr : 0 < r) : chainLen D r = 1 + chainLen D (D % r) := by
  rw [chainLen, dif_neg (by omega)]

/-- The chain started at `r` has at most `r` terms. -/
theorem chainLen_le (D r : ℕ) : chainLen D r ≤ r := by
  induction r using Nat.strong_induction_on with
  | _ r ih =>
    rcases Nat.eq_zero_or_pos r with h0 | hr
    · subst h0; rw [chainLen_zero]
    · rw [chainLen_pos D r hr]
      have := ih (D % r) (Nat.mod_lt _ hr)
      have := Nat.mod_lt D hr
      omega

/-- The chain started at `r` has exactly `r` terms iff `D ≡ -1 (mod s)` for every `2 ≤ s ≤ r`
(i.e. it visits `r, r - 1, …, 1, 0`). -/
theorem chainLen_eq_iff (D r : ℕ) :
    chainLen D r = r ↔ ∀ s, 2 ≤ s → s ≤ r → D % s = s - 1 := by
  induction r using Nat.strong_induction_on with
  | _ r ih =>
    rcases Nat.lt_or_ge r 2 with hr | hr
    · interval_cases r
      · simp [chainLen_zero]
      · rw [chainLen_pos D 1 (by norm_num), Nat.mod_one, chainLen_zero]
        simp only [add_zero, true_iff]; intro s h1 h2; omega
    · rw [chainLen_pos D r (by omega)]
      have hle := chainLen_le D (D % r)
      have hmod := Nat.mod_lt D (show 0 < r by omega)
      constructor
      · intro h
        have h1 : D % r = r - 1 := by omega
        have h2 : chainLen D (r - 1) = r - 1 := by rw [← h1]; omega
        have h3 := (ih (r - 1) (by omega)).1 h2
        intro s hs1 hs2
        rcases Nat.lt_or_ge s r with hlt | hge
        · exact h3 s hs1 (by omega)
        · have : s = r := by omega
          subst this; exact h1
      · intro h
        have h1 : D % r = r - 1 := h r hr le_rfl
        have h2 := (ih (r - 1) (by omega)).2 (fun s hs1 hs2 => h s hs1 (by omega))
        rw [h1, h2]; omega

theorem chainLen_of_begins (D : ℕ) (l : List ℕ) (r : ℕ) (h : ChainBegins D l r) :
    chainLen D r = l.length + chainLen D (chainAfter D l r) := by
  induction l generalizing r with
  | nil => simp [chainAfter]
  | cons q qs ih =>
    obtain ⟨hr, -, hrest⟩ := h
    rw [chainLen_pos D r hr, ih _ hrest]
    simp [chainAfter]; ring

/-- `D ≡ -1 (mod s)` for every `2 ≤ s ≤ M` iff `lcm(1, …, M) ∣ D + 1`. -/
theorem allmod_iff_lcm (D M : ℕ) :
    (∀ s, 2 ≤ s → s ≤ M → D % s = s - 1) ↔ (Finset.Icc 1 M).lcm id ∣ D + 1 := by
  rw [Finset.lcm_dvd_iff]
  constructor
  · intro h s hs
    simp only [Finset.mem_Icc] at hs
    rcases Nat.lt_or_ge s 2 with h1 | h2
    · have : s = 1 := by omega
      subst this; exact one_dvd _
    · have := h s h2 hs.2
      simp only [id]
      rw [Nat.dvd_iff_mod_eq_zero, Nat.add_mod, this]
      have : (s - 1 + 1 % s) = s := by rw [Nat.mod_eq_of_lt (by omega)]; omega
      rw [this, Nat.mod_self]
  · intro h s hs1 hs2
    have hd := h s (by simp; omega)
    simp only [id] at hd
    have h0 : (D + 1) % s = 0 := Nat.mod_eq_zero_of_dvd hd
    have : D % s + 1 = s ∨ D % s + 1 < s := by
      have := Nat.mod_lt D (show 0 < s by omega); omega
    rcases this with h1 | h1
    · omega
    · rw [Nat.add_mod, Nat.mod_eq_of_lt (show 1 < s by omega),
        Nat.mod_eq_of_lt h1] at h0
      omega

/-- **P2, Corollary `cor:mbonacci-max`.** Let `m ≥ 3`, `M := D_m(m)`, `L := lcm(1, …, M)`, and
let `len(b)` be the number of Pierce terms of `b^{m-1}/D_m(b)`. Then `len(m) = 4`, and for every
`b > m`: `len(b) ≤ M + 5`, with equality iff `b > m + M` and `D_m(b) ≡ -1 (mod L)`. -/
theorem mbonacci_max (m b : ℕ) (hm : 3 ≤ m) (hb : m ≤ b) :
    let len := chainLen (Dm m b) (b ^ (m - 1))
    (b = m → len = 4) ∧ len ≤ Dm m m + 5 ∧
      (len = Dm m m + 5 ↔ m + Dm m m < b ∧ (Finset.Icc 1 (Dm m m)).lcm id ∣ Dm m b + 1) := by
  intro len
  obtain ⟨hc, hafter, -, -⟩ := mbonacci_chain m b hm hb
  have hlen : len = 4 + chainLen (Dm m b) (b - m) := by
    simp only [len]; rw [chainLen_of_begins _ _ _ hc, hafter]; rfl
  have hM1 : 1 ≤ Dm m m := (Dm_pos_lt m m (by omega) (by omega)).2.1
  refine ⟨fun h => by subst h; rw [hlen]; simp [chainLen_zero], ?_⟩
  rcases Nat.eq_or_lt_of_le hb with heq | hlt
  · subst heq
    rw [hlen]; simp [chainLen_zero]
  · have hr4 : 0 < b - m := by omega
    have hmod := (mbonacci_fifth m b hm hlt).2.2.1
    rw [hlen, chainLen_pos _ _ hr4, hmod]
    set M := Dm m m
    set r5 := M % (b - m)
    have hr5 : r5 ≤ M := Nat.mod_le _ _
    have hc5 := chainLen_le (Dm m b) r5
    refine ⟨by omega, ?_⟩
    rw [← allmod_iff_lcm, ← chainLen_eq_iff]
    constructor
    · intro h
      have hr5M : r5 = M := by omega
      have hbig : M < b - m := by
        by_contra hc; push Not at hc
        have : r5 < b - m := Nat.mod_lt _ hr4
        omega
      refine ⟨by omega, ?_⟩
      rw [← hr5M]; omega
    · rintro ⟨hbig, hfull⟩
      have : r5 = M := Nat.mod_eq_of_lt (by omega)
      rw [this, hfull]; omega

/-- Extremal bases exist: `b = L (m + M + 1)` attains the maximum `M + 5` (so the maximum in
`cor:mbonacci-max` is exactly `M + 5`). -/
theorem mbonacci_max_attained (m : ℕ) (hm : 3 ≤ m) :
    let L := (Finset.Icc 1 (Dm m m)).lcm id
    let b := L * (m + Dm m m + 1)
    chainLen (Dm m b) (b ^ (m - 1)) = Dm m m + 5 := by
  intro L b
  have hLpos : 0 < L := by
    apply Nat.pos_of_ne_zero
    rw [Ne, Finset.lcm_eq_zero_iff]; simp
  have hb : m + Dm m m < b := by
    have : m + Dm m m + 1 ≤ b := Nat.le_mul_of_pos_left _ hLpos
    omega
  refine ((mbonacci_max m b hm (by omega)).2.2).2 ⟨hb, ?_⟩
  -- `L ∣ b` and `D_m(b) ≡ D_m(0) = -1 (mod b)`
  have hDm0 : DZ m 0 = -1 := by
    obtain ⟨k, rfl⟩ : ∃ k, m = k + 2 := ⟨m - 2, by omega⟩
    show (0 : ℤ) * DZ (k + 1) 0 - 1 = -1
    ring
  have h1 := DZ_sub_dvd m (b : ℤ) 0
  rw [hDm0, ← (Dm_pos_lt m b (by omega) (by
    have : 1 ≤ L := hLpos
    have : 4 ≤ m + Dm m m + 1 := by omega
    nlinarith)).1, sub_zero, sub_neg_eq_add] at h1
  have hLb : (L : ℤ) ∣ (b : ℤ) := by exact_mod_cast Dvd.intro _ rfl
  exact Int.natCast_dvd_natCast.mp (by push_cast; exact dvd_trans hLb h1)

end Ceexp.P2
