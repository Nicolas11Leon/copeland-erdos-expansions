import LeanFormalizacion.P3

/-!
# P6 — Hyperbolic quadratic units across five expansion maps

Formalized (labels of `paper6/prime-root-remainder-chains.tex`, commit `b4427dc`), for
`u = u_C = (C - √(C² - 4))/2`, characterized by `0 < u`, `u + u⁻¹ = C` (`C ≥ 3`):

* `thm:UC` (2) Engel: all terms `C₁, C₂, …` (`C_{k+1} = C_k² - 2`), remainder `u^{2^k}` —
  `uc_engel`.
* `thm:UC` (3) Pierce: identical to `prop:pell-pierce` of P3 (`Ceexp.P3.pell_pierce`).
* `thm:UC` (4) greedy Egyptian: all terms `G_k = C₁ ⋯ C_k`, remainder `u^{2^k}/G_k` —
  `uc_greedy`.
* `thm:UC` (5a) Lüroth: the first three digits `C, C + 1, C` (`C ≥ 4`) — `uc_luroth3`.
* `thm:modelB` (exact base-`b` telescoping identity), Parts (1)–(2) — `modelB_telescope`.
-/

namespace Ceexp.P6

open Ceexp.P1 Ceexp.P3

/-- `C₁ = C`, `C_{k+1} = C_k² - 2`. -/
def Cs (C : ℕ) : ℕ → ℕ
  | 0 => C
  | k + 1 => Cs C k ^ 2 - 2

/-- `G_k = C₁ ⋯ C_k` (`G_0 = 1`). -/
def Gs (C : ℕ) : ℕ → ℕ
  | 0 => 1
  | k + 1 => Gs C k * Cs C k

theorem Cs_ge (C : ℕ) (hC : 3 ≤ C) (k : ℕ) : 3 ≤ Cs C k := by
  induction k with
  | zero => exact hC
  | succ k ih =>
    show 3 ≤ Cs C k ^ 2 - 2
    have : 9 ≤ Cs C k ^ 2 := by nlinarith
    omega

/-- `C_{k+1} = u^{2^k} + u^{-2^k}` (as reals). -/
theorem Cs_eq (C : ℕ) (hC : 3 ≤ C) (u : ℝ) (hu : 0 < u) (hu1 : u < 1) (hrel : u + u⁻¹ = C) (k : ℕ) :
    (Cs C k : ℝ) = u ^ (2 ^ k) + (u ^ (2 ^ k))⁻¹ := by
  induction k with
  | zero => simp only [Cs, pow_zero, pow_one]; exact hrel.symm
  | succ k ih =>
    have h2 : (Cs C (k + 1) : ℝ) = (Cs C k : ℝ) ^ 2 - 2 := by
      show ((Cs C k ^ 2 - 2 : ℕ) : ℝ) = _
      have : 2 ≤ Cs C k ^ 2 := by have := Cs_ge C hC k; nlinarith
      rw [Nat.cast_sub this]; push_cast; ring
    rw [h2, ih, show (2 : ℕ) ^ (k + 1) = 2 ^ k * 2 by ring, pow_mul]
    have hne : u ^ (2 ^ k) ≠ 0 := by positivity
    field_simp; ring

/-- Bounds on `u`: from `u + u⁻¹ = C ≥ 3` and `u > 0` we get `u < 1/(C - 1) ≤ 1/2`. -/
theorem u_bounds (C : ℕ) (hC : 3 ≤ C) (u : ℝ) (hu : 0 < u) (hu1 : u < 1) (hrel : u + u⁻¹ = C) :
    u < 1 / ((C : ℝ) - 1) ∧ 1 / (C : ℝ) < u ∧ (u ^ 2 - C * u + 1 = 0) := by
  have hC' : (3 : ℝ) ≤ C := by exact_mod_cast hC
  have hq : u ^ 2 - C * u + 1 = 0 := by
    have : u * u⁻¹ = 1 := mul_inv_cancel₀ hu.ne'
    have h := congrArg (· * u) hrel
    simp only [add_mul] at h
    rw [mul_comm u⁻¹ u, this] at h
    nlinarith
  refine ⟨?_, ?_, hq⟩
  · rw [lt_div_iff₀ (by linarith)]; nlinarith
  · rw [div_lt_iff₀ (by linarith)]; nlinarith

/-- **P6, Theorem `thm:UC`(2) (Engel).** For every `k`, the Engel expansion of `u` begins with
`[C₁, …, C_k]` and the remainder after these `k` terms is `u^{2^k}`. -/
theorem uc_engel (C : ℕ) (hC : 3 ≤ C) (u : ℝ) (hu : 0 < u) (hu1 : u < 1) (hrel : u + u⁻¹ = C) (k : ℕ) :
    EBegins ((List.range k).map (Cs C)) u ∧ eAfter ((List.range k).map (Cs C)) u = u ^ (2 ^ k) := by
  induction k with
  | zero => simp [EBegins, eAfter]
  | succ k ih =>
    obtain ⟨hb, ha⟩ := ih
    rw [List.range_succ, List.map_append, List.map_singleton]
    -- one Engel step on `v = u^{2^k}` with `v + v⁻¹ = C_{k+1}`
    set v := u ^ (2 ^ k) with hv
    have hv0 : 0 < v := by positivity
    have hvrel : v + v⁻¹ = Cs C k := (Cs_eq C hC u hu hu1 hrel k).symm
    obtain ⟨h1, h2, -⟩ := u_bounds (Cs C k) (Cs_ge C hC k) v hv0 (pow_lt_one₀ hu.le hu1 (by positivity)) hvrel
    have hCk : (3 : ℝ) ≤ Cs C k := by exact_mod_cast Cs_ge C hC k
    have hd : eDigit v = Cs C k :=
      (eDigit_eq_iff hv0 (by have := Cs_ge C hC k; omega)).2 ⟨h2.le, h1⟩
    have hs : eStep v = u ^ (2 ^ (k + 1)) := by
      rw [eStep, hd, ← hvrel, pow_succ, pow_mul, ← hv]
      field_simp; ring
    constructor
    · rw [EBegins_append, ha]
      exact ⟨hb, hv0, hd, trivial⟩
    · rw [eAfter_append, ha]
      exact hs

/-- Greedy Egyptian digit `⌈1/x⌉` and step `x - 1/⌈1/x⌉`. -/
noncomputable def gDigit (x : ℝ) : ℕ := ⌈1 / x⌉₊

noncomputable def gStep (x : ℝ) : ℝ := x - 1 / (gDigit x : ℝ)

def GBegins : List ℕ → ℝ → Prop
  | [], _ => True
  | g :: gs, x => 0 < x ∧ gDigit x = g ∧ GBegins gs (gStep x)

noncomputable def gAfter : List ℕ → ℝ → ℝ
  | [], x => x
  | _ :: gs, x => gAfter gs (gStep x)

theorem GBegins_append (l m : List ℕ) (x : ℝ) :
    GBegins (l ++ m) x ↔ GBegins l x ∧ GBegins m (gAfter l x) := by
  induction l generalizing x with
  | nil => simp [GBegins, gAfter]
  | cons a l ih => simp only [List.cons_append, GBegins, gAfter, ih]; tauto

theorem gAfter_append (l m : List ℕ) (x : ℝ) : gAfter (l ++ m) x = gAfter m (gAfter l x) := by
  induction l generalizing x with
  | nil => rfl
  | cons a l ih => exact ih _

/-- Key identity: `G_k u^{2^k} (1 - u²) = u (1 - u^{2^{k+1}})`, hence `G_k u^{2^k} < 1`. -/
theorem Gs_identity (C : ℕ) (hC : 3 ≤ C) (u : ℝ) (hu : 0 < u) (hu1 : u < 1) (hrel : u + u⁻¹ = C) (k : ℕ) :
    (Gs C k : ℝ) * u ^ (2 ^ k) * (1 - u ^ 2) = u * (1 - u ^ (2 ^ (k + 1))) := by
  induction k with
  | zero => simp [Gs]
  | succ k ih =>
    have hCk := Cs_eq C hC u hu hu1 hrel k
    have hne : u ^ (2 ^ k) ≠ 0 := by positivity
    have hmul : (Cs C k : ℝ) * u ^ (2 ^ k) = 1 + u ^ (2 ^ (k + 1)) := by
      rw [hCk, pow_succ, pow_mul]; field_simp; ring
    show ((Gs C k * Cs C k : ℕ) : ℝ) * u ^ (2 ^ (k + 1)) * (1 - u ^ 2) = _
    push_cast
    have e : u ^ (2 ^ (k + 1)) = u ^ (2 ^ k) * u ^ (2 ^ k) := by rw [pow_succ, pow_mul]; ring
    calc (Gs C k : ℝ) * Cs C k * u ^ (2 ^ (k + 1)) * (1 - u ^ 2)
        = ((Gs C k : ℝ) * u ^ (2 ^ k) * (1 - u ^ 2)) * ((Cs C k : ℝ) * u ^ (2 ^ k)) := by
          rw [e]; ring
      _ = u * (1 - u ^ (2 ^ (k + 1))) * (1 + u ^ (2 ^ (k + 1))) := by rw [ih, hmul]
      _ = u * (1 - u ^ (2 ^ (k + 2))) := by
          rw [show (2 : ℕ) ^ (k + 2) = 2 ^ (k + 1) * 2 by ring, pow_mul]; ring

/-- **P6, Theorem `thm:UC`(4) (greedy Egyptian).** For every `k`, the greedy Egyptian-fraction
expansion of `u` begins with `[G₁, …, G_k]` and the remainder after them is `u^{2^k}/G_k`. -/
theorem uc_greedy (C : ℕ) (hC : 3 ≤ C) (u : ℝ) (hu : 0 < u) (hu1 : u < 1) (hrel : u + u⁻¹ = C) (k : ℕ) :
    GBegins ((List.range k).map (fun j => Gs C (j + 1))) u ∧
      gAfter ((List.range k).map (fun j => Gs C (j + 1))) u = u ^ (2 ^ k) / Gs C k := by
  obtain ⟨hu1', -, -⟩ := u_bounds C hC u hu hu1 hrel
  have hC' : (3 : ℝ) ≤ C := by exact_mod_cast hC
  have hu2 : u < 1 / 2 := lt_of_lt_of_le hu1' (by
    rw [div_le_div_iff₀ (by linarith) (by norm_num)]; linarith)
  have hGpos : ∀ j, (0 : ℝ) < Gs C j := by
    intro j
    induction j with
    | zero => simp [Gs]
    | succ j ih =>
      show (0 : ℝ) < ((Gs C j * Cs C j : ℕ) : ℝ)
      push_cast
      have : (0 : ℝ) < Cs C j := by exact_mod_cast (by have := Cs_ge C hC j; omega : 0 < Cs C j)
      positivity
  induction k with
  | zero => simp [GBegins, gAfter, Gs]
  | succ k ih =>
    obtain ⟨hb, ha⟩ := ih
    rw [List.range_succ, List.map_append, List.map_singleton]
    set x := u ^ (2 ^ k) / Gs C k with hx
    have hx0 : 0 < x := by rw [hx]; exact div_pos (by positivity) (hGpos k)
    have hCk := Cs_eq C hC u hu hu1 hrel k
    have hne : u ^ (2 ^ k) ≠ 0 := by positivity
    -- `1/x = G_{k+1} - G_k u^{2^k}` with `0 < G_k u^{2^k} < 1`
    have hinv : 1 / x = (Gs C (k + 1) : ℝ) - Gs C k * u ^ (2 ^ k) := by
      rw [hx]
      show _ = ((Gs C k * Cs C k : ℕ) : ℝ) - _
      push_cast; rw [hCk]; field_simp; ring
    have hsmall : (Gs C k : ℝ) * u ^ (2 ^ k) < 1 := by
      have hid := Gs_identity C hC u hu hu1 hrel k
      have hp : 0 < 1 - u ^ 2 := by nlinarith
      have h1 : (Gs C k : ℝ) * u ^ (2 ^ k) = u * (1 - u ^ (2 ^ (k + 1))) / (1 - u ^ 2) := by
        rw [← hid]; field_simp
      rw [h1, div_lt_one hp]
      have : 0 < u ^ (2 ^ (k + 1)) := by positivity
      nlinarith
    have hpos : 0 < (Gs C k : ℝ) * u ^ (2 ^ k) := by
      have := hGpos k; positivity
    have hd : gDigit x = Gs C (k + 1) := by
      unfold gDigit
      rw [hinv, Nat.ceil_eq_iff (by
        have := hGpos (k + 1); intro h; rw [h] at this; simp at this)]
      have hc : ((Gs C (k + 1) - 1 : ℕ) : ℝ) = (Gs C (k + 1) : ℝ) - 1 := by
        rw [Nat.cast_sub (by have := hGpos (k + 1); exact_mod_cast this)]; simp
      rw [hc]; constructor <;> linarith
    have hs : gStep x = u ^ (2 ^ (k + 1)) / Gs C (k + 1) := by
      rw [gStep, hd, hx]
      show _ - 1 / ((Gs C k * Cs C k : ℕ) : ℝ) = _ / ((Gs C k * Cs C k : ℕ) : ℝ)
      have hG := (hGpos k).ne'
      have hCne : (Cs C k : ℝ) ≠ 0 := by
        have : (0 : ℝ) < Cs C k := by exact_mod_cast (by have := Cs_ge C hC k; omega : 0 < Cs C k)
        exact this.ne'
      push_cast
      rw [hCk] at hCne ⊢
      field_simp
      rw [show (2 : ℕ) ^ (k + 1) = 2 ^ k * 2 by ring, pow_mul]; ring
    constructor
    · rw [GBegins_append, ha]; exact ⟨hb, hx0, hd, trivial⟩
    · rw [gAfter_append, ha]; exact hs

/-- **P6, Theorem `thm:UC`(5a) (Lüroth, first three digits).** For `C ≥ 4` the Lüroth expansion
of `u` begins with `[C, C + 1, C]`, and the second remainder is `C u² (1 + u²)`. -/
theorem uc_luroth3 (C : ℕ) (hC : 4 ≤ C) (u : ℝ) (hu : 0 < u) (hu1 : u < 1) (hrel : u + u⁻¹ = C) :
    LBegins [C, C + 1, C] u ∧ lStep (lStep u) = C * u ^ 2 * (1 + u ^ 2) := by
  obtain ⟨hu1', hu2, hq⟩ := u_bounds C (by omega) u hu hu1 hrel
  have hC' : (4 : ℝ) ≤ C := by exact_mod_cast hC
  have hu3 : u < 1 / 3 := lt_of_lt_of_le hu1' (by
    rw [div_le_div_iff₀ (by linarith) (by norm_num)]; linarith)
  -- step 1: digit `C`, remainder `(C-1) u²`
  have d1 : lDigit u = C := lDigit_eq (by omega) hu1 hu2.le hu1'
  have hCu : (C : ℝ) * u = u ^ 2 + 1 := by linarith
  have s1 : lStep u = ((C : ℝ) - 1) * u ^ 2 := by rw [lStep, d1]; nlinarith
  set x1 := ((C : ℝ) - 1) * u ^ 2 with hx1
  have hx1pos : 0 < x1 := by rw [hx1]; have : (0 : ℝ) < C - 1 := by linarith
                             positivity
  -- step 2: digit `C + 1`, remainder `C (u⁴ + u²)`
  have d2 : lDigit x1 = C + 1 := by
    apply lDigit_eq (by omega)
    · rw [hx1]; nlinarith
    · push_cast; rw [div_le_iff₀ (by positivity), hx1]; nlinarith
    · push_cast; rw [show (C : ℝ) + 1 - 1 = C by ring, lt_div_iff₀ (by linarith), hx1]; nlinarith
  have hC2 : (C : ℝ) ^ 2 * u ^ 2 = (u ^ 2 + 1) ^ 2 := by rw [← hCu]; ring
  have s2 : lStep x1 = C * u ^ 2 * (1 + u ^ 2) := by
    rw [lStep, d2, hx1]; push_cast; linear_combination (C : ℝ) * hC2
  set x2 := (C : ℝ) * u ^ 2 * (1 + u ^ 2) with hx2
  have hx2pos : 0 < x2 := by rw [hx2]; positivity
  -- step 3: digit `C`
  have d3 : lDigit x2 = C := by
    apply lDigit_eq (by omega)
    · rw [hx2]; nlinarith
    · rw [div_le_iff₀ (by linarith), hx2]
      have e : (C : ℝ) * u ^ 2 * (1 + u ^ 2) * C = (u ^ 2 + 1) ^ 2 * (1 + u ^ 2) := by
        linear_combination (1 + u ^ 2) * hC2
      rw [e]; nlinarith
    · rw [lt_div_iff₀ (by linarith), hx2]
      have e : (C : ℝ) * u ^ 2 * (1 + u ^ 2) * ((C : ℝ) - 1) = (u ^ 2 + 1) ^ 2 * (u ^ 2 - u + 1) := by
        linear_combination (1 + u ^ 2) * hC2 - (1 + u ^ 2) * u * hCu
      rw [e]
      have h1 : u ^ 2 < 1 / 9 := by nlinarith
      nlinarith [mul_pos hu hu, mul_pos (mul_pos hu hu) hu]
  refine ⟨⟨hu, d1, by rw [s1]; exact hx1pos, by rw [s1]; exact d2,
    by rw [s1, s2]; exact hx2pos, by rw [s1, s2]; exact d3, trivial⟩, ?_⟩
  rw [s1, s2]

/-! ## `thm:modelB`: exact base-`b` telescoping identity -/

/-- Model B remainders `r_k = {b r_{k-1} + s_k}` (`r_0 = 0`) for a real input sequence `s`. -/
noncomputable def rB (b : ℕ) (s : ℕ → ℝ) : ℕ → ℝ
  | 0 => 0
  | k + 1 => Int.fract (b * rB b s k + s (k + 1))

/-- Model B carries `c_k = ⌊b r_{k-1} + s_k⌋ - ⌊s_k⌋`. -/
noncomputable def cB (b : ℕ) (s : ℕ → ℝ) (k : ℕ) : ℤ :=
  ⌊(b : ℝ) * rB b s (k - 1) + s k⌋ - ⌊s k⌋

/-- **P6, Theorem `thm:modelB` (1)–(2).** For every real sequence (in the paper `s_k = √x_k`),
every `b ≥ 2` and `N ≥ 1`:
`Σ c_k = Σ {s_k} + (b - 1) Σ_{k<N} r_k - r_N` and `Σ c_k b^{-k} = Σ {s_k} b^{-k} - b^{-N} r_N`. -/
theorem modelB_telescope (b : ℕ) (hb : 2 ≤ b) (s : ℕ → ℝ) (N : ℕ) :
    (∑ k ∈ Finset.Icc 1 N, (cB b s k : ℝ)) =
        (∑ k ∈ Finset.Icc 1 N, Int.fract (s k)) + ((b : ℝ) - 1) * (∑ k ∈ Finset.Ico 1 N, rB b s k)
          - rB b s N ∧
    (∑ k ∈ Finset.Icc 1 N, (cB b s k : ℝ) / (b : ℝ) ^ k) =
        (∑ k ∈ Finset.Icc 1 N, Int.fract (s k) / (b : ℝ) ^ k) - rB b s N / (b : ℝ) ^ N := by
  have hb' : (0 : ℝ) < b := by exact_mod_cast (by omega : 0 < b)
  -- one-step identity `c_k = b r_{k-1} + {s_k} - r_k`
  have step : ∀ k, 1 ≤ k → (cB b s k : ℝ) = b * rB b s (k - 1) + Int.fract (s k) - rB b s k := by
    intro k hk
    obtain ⟨j, rfl⟩ : ∃ j, k = j + 1 := ⟨k - 1, by omega⟩
    simp only [cB, Nat.add_sub_cancel]
    show (((⌊(b : ℝ) * rB b s j + s (j + 1)⌋ - ⌊s (j + 1)⌋ : ℤ)) : ℝ) = _
    have h1 := Int.floor_add_fract ((b : ℝ) * rB b s j + s (j + 1))
    have h2 := Int.floor_add_fract (s (j + 1))
    show _ = _ - Int.fract ((b : ℝ) * rB b s j + s (j + 1))
    push_cast; linarith
  induction N with
  | zero => simp [rB]
  | succ n ih =>
    obtain ⟨ih1, ih2⟩ := ih
    rw [Finset.sum_Icc_succ_top (by omega), Finset.sum_Icc_succ_top (by omega),
      Finset.sum_Icc_succ_top (by omega), Finset.sum_Icc_succ_top (by omega), ih1, ih2,
      step (n + 1) (by omega)]
    simp only [Nat.add_sub_cancel]
    constructor
    · rcases Nat.eq_zero_or_pos n with h0 | hn
      · subst h0; simp [rB]
      · rw [Finset.sum_Ico_succ_top (by omega)]; ring
    · have hne : (b : ℝ) ^ n ≠ 0 := by positivity
      rw [pow_succ]; field_simp; ring

end Ceexp.P6
