import LeanFormalizacion.P2

/-!
# P3 — Lüroth traps, Pierce reflection, divisor-termination laws

Formalized (labels of `paper3/luroth-traps-laurent-duality.tex`, commit `b4427dc`):

* `thm:luroth-trap`, Part 1 (invariant trap manifold): `luroth_trap_step`, `luroth_trap`
  (three Lüroth steps with digits `2, 2, 2u²` map `y(u)` to `y(2u² - 1)`).
* `lem:pierce-reflect` (core of Part 2): `pierce_reflect`.
* `prop:pell-pierce`, Part 1 (Shallit's cubic recurrence, with the paper's proof):
  `pell_pierce_two_steps`, `pell_pierce`.
* `cor:divisor-termination`, Part 1 (divisor-termination law and the count
  `N₃(b) = (τ(b⁴) - 1)/2`): `divisor_termination`, `divisor_count_square`.
* `thm:engel-simultaneous`, Part 1 (count `N_E(b) = τ(B) τ(B+1)/2 - 1`): `engel_divisor_count`.
-/

namespace Ceexp.P3

open Ceexp.P1 Ceexp.P2

/-! ## Lüroth expansions -/

/-- Lüroth digit: `2` at `x = 1` (cylinder `I₂ = [1/2, 1]`), else `⌈1/x⌉`. -/
noncomputable def lDigit (x : ℝ) : ℕ := if x = 1 then 2 else ⌈1 / x⌉₊

/-- Lüroth map `x ↦ (a - 1)(a x - 1)`. -/
noncomputable def lStep (x : ℝ) : ℝ := ((lDigit x : ℝ) - 1) * ((lDigit x : ℝ) * x - 1)

def LBegins : List ℕ → ℝ → Prop
  | [], _ => True
  | a :: as, x => 0 < x ∧ lDigit x = a ∧ LBegins as (lStep x)

noncomputable def lAfter : List ℕ → ℝ → ℝ
  | [], x => x
  | _ :: as, x => lAfter as (lStep x)

/-- For `x ∈ [1/a, 1/(a - 1))` with `a ≥ 2` and `x < 1`, the Lüroth digit is `a`. -/
theorem lDigit_eq {x : ℝ} {a : ℕ} (ha : 2 ≤ a) (hx1 : x < 1)
    (hlo : 1 / (a : ℝ) ≤ x) (hhi : x < 1 / ((a : ℝ) - 1)) : lDigit x = a := by
  have hx : 0 < x := lt_of_lt_of_le (by positivity) hlo
  unfold lDigit
  rw [if_neg (ne_of_lt hx1)]
  exact (eDigit_eq_iff hx ha).2 ⟨hlo, hhi⟩

/-- **Key three-step identity (proof of `thm:luroth-trap`, Part 1).** Let `v ≥ 7` and let
`α > 0` satisfy `α² - 2vα + 1 = 0` and `α < 1/(2v - 1)` (so `α = α(v) = v - √(v² - 1)`).
Then `1 - (v - 1)α/2` has Lüroth digits `2, 2, v + 1`, and its third remainder is
`1 - (v² - 1) α²`. -/
theorem luroth_trap_step (v : ℕ) (hv : 7 ≤ v) (α : ℝ) (hα : 0 < α)
    (hpell : α ^ 2 - 2 * v * α + 1 = 0) (hsmall : α < 1 / (2 * (v : ℝ) - 1)) :
    LBegins [2, 2, v + 1] (1 - ((v : ℝ) - 1) / 2 * α) ∧
      lAfter [2, 2, v + 1] (1 - ((v : ℝ) - 1) / 2 * α) = 1 - ((v : ℝ) ^ 2 - 1) * α ^ 2 := by
  have hv' : (7 : ℝ) ≤ v := by exact_mod_cast hv
  have hsm : ((v : ℝ) - 1) * α < 1 / 2 := by
    rw [lt_div_iff₀ (by linarith)] at hsmall
    nlinarith
  have hpos : 0 < ((v : ℝ) - 1) * α := by have : (0 : ℝ) < v - 1 := by linarith
                                          positivity
  -- step 1
  set y0 := 1 - ((v : ℝ) - 1) / 2 * α with hy0
  have d1 : lDigit y0 = 2 :=
    lDigit_eq le_rfl (by rw [hy0]; nlinarith) (by rw [hy0]; norm_num; nlinarith)
      (by rw [hy0]; norm_num; nlinarith)
  have s1 : lStep y0 = 1 - ((v : ℝ) - 1) * α := by
    rw [lStep, d1, hy0]; push_cast; ring
  -- step 2
  set y1 := 1 - ((v : ℝ) - 1) * α with hy1
  have d2 : lDigit y1 = 2 :=
    lDigit_eq le_rfl (by rw [hy1]; linarith) (by rw [hy1]; norm_num; linarith)
      (by rw [hy1]; norm_num; linarith)
  have s2 : lStep y1 = α * (2 - α) := by
    rw [lStep, d2, hy1]; push_cast; nlinarith
  -- step 3: `1/z = v + (v - 1)α/(2 - α)`
  set z := α * (2 - α) with hz
  have hα1 : α < 1 := by
    have : 1 / (2 * (v : ℝ) - 1) < 1 := by rw [div_lt_one (by linarith)]; linarith
    linarith
  have hzpos : 0 < z := by rw [hz]; nlinarith
  have hz1 : z < 1 := by rw [hz]; nlinarith
  have d3 : lDigit z = v + 1 := by
    apply lDigit_eq (by omega) hz1
    · -- `1/(v+1) ≤ z`
      push_cast
      rw [div_le_iff₀ (by positivity)]
      rw [hz]; nlinarith
    · push_cast
      rw [show (v : ℝ) + 1 - 1 = v by ring, lt_div_iff₀ (by linarith)]
      rw [hz]; nlinarith
  have s3 : lStep z = 1 - ((v : ℝ) ^ 2 - 1) * α ^ 2 := by
    rw [lStep, d3, hz]; push_cast
    have : (2 * (v : ℝ)) * α = α ^ 2 + 1 := by linarith
    nlinarith
  refine ⟨⟨by rw [hy0]; nlinarith, d1, by rw [s1]; linarith, by rw [s1]; exact d2,
    by rw [s1, s2]; exact hzpos,
    by rw [s1, s2]; exact d3, trivial⟩, ?_⟩
  show lAfter [] (lStep (lStep (lStep y0))) = _
  rw [s1, s2, s3]; rfl

/-- `α(m) = m - √(m² - 1)` satisfies the Pell identity and `1/(2m) < α(m) < 1/(2m - 1)`. -/
theorem alpha_props (m : ℕ) (hm : 2 ≤ m) :
    let α := (m : ℝ) - Real.sqrt ((m : ℝ) ^ 2 - 1)
    0 < α ∧ α ^ 2 - 2 * m * α + 1 = 0 ∧ α < 1 / (2 * (m : ℝ) - 1) := by
  intro α
  have hm' : (2 : ℝ) ≤ m := by exact_mod_cast hm
  set s := Real.sqrt ((m : ℝ) ^ 2 - 1) with hs
  have hs2 : s ^ 2 = (m : ℝ) ^ 2 - 1 := Real.sq_sqrt (by nlinarith)
  have hs0 : 0 ≤ s := Real.sqrt_nonneg _
  have hslt : s < m := by nlinarith
  have hsgt : (m : ℝ) - 1 < s := by nlinarith
  refine ⟨by simp only [α]; linarith, by simp only [α]; nlinarith, ?_⟩
  simp only [α]
  rw [lt_div_iff₀ (by linarith)]
  nlinarith

/-- **P3, Theorem `thm:luroth-trap`, Part 1.** For every integer `u ≥ 2`, with
`α(u) = u - √(u² - 1)` and `y(u) = 1 - (u² - 1) α(u)²`, the Lüroth map sends `y(u)` to
`y(2u² - 1)` in exactly three steps, with digits `(2, 2, 2u²)`. -/
theorem luroth_trap (u : ℕ) (hu : 2 ≤ u) :
    let α : ℕ → ℝ := fun m => (m : ℝ) - Real.sqrt ((m : ℝ) ^ 2 - 1)
    let y : ℕ → ℝ := fun m => 1 - ((m : ℝ) ^ 2 - 1) * α m ^ 2
    LBegins [2, 2, 2 * u ^ 2] (y u) ∧ lAfter [2, 2, 2 * u ^ 2] (y u) = y (2 * u ^ 2 - 1) := by
  intro α y
  set v := 2 * u ^ 2 - 1 with hv
  have hu' : (2 : ℝ) ≤ u := by exact_mod_cast hu
  have hv7 : 7 ≤ v := by have : 4 ≤ u ^ 2 := by nlinarith
                         omega
  have hvR : (v : ℝ) = 2 * (u : ℝ) ^ 2 - 1 := by
    rw [hv, Nat.cast_sub (by nlinarith)]; push_cast; ring
  -- `α(v) = α(u)²`
  have hsu : Real.sqrt ((v : ℝ) ^ 2 - 1) = 2 * u * Real.sqrt ((u : ℝ) ^ 2 - 1) := by
    rw [hvR]
    have : (2 * (u : ℝ) ^ 2 - 1) ^ 2 - 1 = (2 * u) ^ 2 * ((u : ℝ) ^ 2 - 1) := by ring
    rw [this, Real.sqrt_mul (by positivity), Real.sqrt_sq (by positivity)]
  have hαv : α v = α u ^ 2 := by
    simp only [α]
    rw [hsu]
    have h2 := Real.sq_sqrt (show (0 : ℝ) ≤ (u : ℝ) ^ 2 - 1 by nlinarith)
    rw [hvR]; nlinarith
  obtain ⟨hα0, hpell, hsm⟩ := alpha_props v (by omega)
  obtain ⟨step, aft⟩ := luroth_trap_step v hv7 (α v) hα0 hpell hsm
  have hyu : y u = 1 - ((v : ℝ) - 1) / 2 * α v := by
    simp only [y]; rw [hαv, hvR]; ring
  have hdig : v + 1 = 2 * u ^ 2 := by have : 1 ≤ 2 * u ^ 2 := by nlinarith
                                      omega
  rw [hdig] at step aft
  refine ⟨by rw [hyu]; exact step, ?_⟩
  rw [hyu, aft]

/-! ## Pierce reflection and Shallit's cubic recurrence -/

/-- **P3, Lemma `lem:pierce-reflect`, core of Part 2.** For `0 < x < 1/2`, the first Pierce digit
of `1 - x` is `1` and its first remainder is `x`; hence `Pierce(1 - x) = [1] + Pierce(x)`. -/
theorem pierce_reflect (x : ℝ) (hx0 : 0 < x) (hx : x < 1 / 2) (l : List ℕ) :
    pDigit (1 - x) = 1 ∧ pStep (1 - x) = x ∧ (PBegins (1 :: l) (1 - x) ↔ PBegins l x) := by
  have hd : pDigit (1 - x) = 1 := (pDigit_eq_iff (by linarith) le_rfl).2
    ⟨by norm_num; linarith, by norm_num; linarith⟩
  have hs : pStep (1 - x) = x := by rw [pStep, hd]; push_cast; ring
  refine ⟨hd, hs, ?_⟩
  simp only [PBegins, hd, hs, true_and]
  exact ⟨fun h => h.2, fun h => ⟨by linarith, h⟩⟩

/-- **Two-step identity of `prop:pell-pierce` (Shallit).** If `0 < a < 1/2` and `a + a⁻¹ = c`
(`c ≥ 3` an integer), then the Pierce expansion of `a` begins with `c - 1, c + 1`, the second
remainder is `a³`, and `a³ + a⁻³ = c³ - 3c`. -/
theorem pell_pierce_two_steps (c : ℕ) (hc : 3 ≤ c) (a : ℝ) (ha0 : 0 < a) (ha : a < 1 / 2)
    (hrel : a + a⁻¹ = c) :
    PBegins [c - 1, c + 1] a ∧ pAfter [c - 1, c + 1] a = a ^ 3 ∧ 0 < a ^ 3 ∧ a ^ 3 < 1 / 2 ∧
      a ^ 3 + (a ^ 3)⁻¹ = ((c ^ 3 - 3 * c : ℕ) : ℝ) := by
  have hc' : (3 : ℝ) ≤ c := by exact_mod_cast hc
  have hinv : a⁻¹ = c - a := by linarith
  have hca : (c : ℝ) * a = a ^ 2 + 1 := by
    have : a * a⁻¹ = 1 := mul_inv_cancel₀ ha0.ne'
    rw [hinv] at this; linarith
  have hc1 : ((c - 1 : ℕ) : ℝ) = (c : ℝ) - 1 := by rw [Nat.cast_sub (by omega)]; simp
  -- digit 1
  have d1 : pDigit a = c - 1 := by
    rw [pDigit_eq_iff ha0 (by omega), hc1]
    constructor
    · rw [div_lt_iff₀ (by linarith)]; nlinarith
    · rw [le_div_iff₀ (by linarith)]; nlinarith
  have s1 : pStep a = a * (1 - a) := by rw [pStep, d1, hc1]; nlinarith
  have hx2 : 0 < a * (1 - a) := by nlinarith
  -- digit 2
  have d2 : pDigit (a * (1 - a)) = c + 1 := by
    rw [pDigit_eq_iff hx2 (by omega)]
    push_cast
    constructor
    · rw [div_lt_iff₀ (by linarith)]; nlinarith
    · rw [le_div_iff₀ (by linarith)]; nlinarith
  have s2 : pStep (a * (1 - a)) = a ^ 3 := by rw [pStep, d2]; push_cast; nlinarith
  have hc3 : ((c ^ 3 - 3 * c : ℕ) : ℝ) = (c : ℝ) ^ 3 - 3 * c := by
    have h9 : 3 ≤ c * c := by nlinarith
    have h3 : 3 * c ≤ c ^ 3 := by
      have : 3 * c ≤ c * c * c := Nat.mul_le_mul_right c h9
      calc 3 * c ≤ c * c * c := this
        _ = c ^ 3 := by ring
    rw [Nat.cast_sub h3]; push_cast; ring
  refine ⟨⟨ha0, d1, by rw [s1]; exact hx2, by rw [s1]; exact d2, trivial⟩, ?_, by positivity,
    by nlinarith, ?_⟩
  · show pAfter [] (pStep (pStep a)) = _
    rw [s1, s2]; rfl
  · rw [hc3, ← inv_pow, ← hrel]
    field_simp
    ring

/-- The sequence `c₁ = c`, `c_{k+1} = c_k³ - 3c_k`. -/
def cseq (c : ℕ) : ℕ → ℕ
  | 0 => c
  | k + 1 => cseq c k ^ 3 - 3 * cseq c k

/-- The first `2k` predicted digits `[c₁ - 1, c₁ + 1, …, c_k - 1, c_k + 1]`. -/
def pellDigits (c : ℕ) : ℕ → List ℕ
  | 0 => []
  | k + 1 => pellDigits c k ++ [cseq c k - 1, cseq c k + 1]

theorem cseq_ge (c : ℕ) (hc : 3 ≤ c) (k : ℕ) : 3 ≤ cseq c k := by
  induction k with
  | zero => exact hc
  | succ k ih =>
    show 3 ≤ cseq c k ^ 3 - 3 * cseq c k
    set x := cseq c k
    have h1 : 3 * x ≤ x * x := Nat.mul_le_mul_right x ih
    have h2 : x * x * 3 ≤ x * x * x := Nat.mul_le_mul_left _ ih
    have h3 : x ^ 3 = x * x * x := by ring
    omega

theorem PBegins_append (l m : List ℕ) (x : ℝ) :
    PBegins (l ++ m) x ↔ PBegins l x ∧ PBegins m (pAfter l x) := by
  induction l generalizing x with
  | nil => simp [PBegins, pAfter]
  | cons a l ih => simp only [List.cons_append, PBegins, pAfter, ih]; tauto

theorem pAfter_append (l m : List ℕ) (x : ℝ) : pAfter (l ++ m) x = pAfter m (pAfter l x) := by
  induction l generalizing x with
  | nil => rfl
  | cons a l ih => exact ih _

/-- **P3, Proposition `prop:pell-pierce`, Part 1 (Shallit).** For every integer `c ≥ 3` and
`a = (c - √(c² - 4))/2`, the Pierce expansion of `a` is
`[c₁ - 1, c₁ + 1, c₂ - 1, c₂ + 1, …]` with `c₁ = c`, `c_{k+1} = c_k³ - 3c_k`: for every `k` it begins
with the first `2k` of these digits, and the remainder after them is `a^{3^k}`. -/
theorem pell_pierce (c : ℕ) (hc : 3 ≤ c) (k : ℕ) :
    let a := ((c : ℝ) - Real.sqrt ((c : ℝ) ^ 2 - 4)) / 2
    PBegins (pellDigits c k) a ∧ pAfter (pellDigits c k) a = a ^ (3 ^ k) := by
  intro a
  have hc' : (3 : ℝ) ≤ c := by exact_mod_cast hc
  set s := Real.sqrt ((c : ℝ) ^ 2 - 4) with hs
  have hs2 : s ^ 2 = (c : ℝ) ^ 2 - 4 := Real.sq_sqrt (by nlinarith)
  have hs0 : 0 ≤ s := Real.sqrt_nonneg _
  have hslt : s < c := by nlinarith
  have hsgt : (c : ℝ) - 1 < s := by nlinarith
  have ha0 : 0 < a := by simp only [a]; linarith
  have ha : a < 1 / 2 := by simp only [a]; linarith
  have hrel : a + a⁻¹ = c := by
    have hne : a ≠ 0 := ha0.ne'
    have : a * ((c : ℝ) - a) = 1 := by simp only [a]; nlinarith
    have hinv : a⁻¹ = c - a := inv_eq_of_mul_eq_one_right this
    rw [hinv]; ring
  -- induction on `k`, carrying `0 < a^{3^k} < 1/2` and `a^{3^k} + a^{-3^k} = c_{k+1}`
  have key : ∀ k, PBegins (pellDigits c k) a ∧ pAfter (pellDigits c k) a = a ^ (3 ^ k) ∧
      0 < a ^ (3 ^ k) ∧ a ^ (3 ^ k) < 1 / 2 ∧ a ^ (3 ^ k) + (a ^ (3 ^ k))⁻¹ = cseq c k := by
    intro k
    induction k with
    | zero => exact ⟨by simp [pellDigits, PBegins], by simp [pellDigits, pAfter],
        by simpa using ha0, by simpa using ha, by simpa [cseq] using hrel⟩
    | succ k ih =>
      obtain ⟨hb, haft, h0, h1, h2⟩ := ih
      obtain ⟨t1, t2, t3, t4, t5⟩ :=
        pell_pierce_two_steps (cseq c k) (cseq_ge c hc k) _ h0 h1 h2
      have hpow : (a ^ (3 ^ k)) ^ 3 = a ^ (3 ^ (k + 1)) := by rw [← pow_mul, pow_succ]
      refine ⟨?_, ?_, by rw [← hpow]; exact t3, by rw [← hpow]; exact t4, ?_⟩
      · simp only [pellDigits]
        rw [PBegins_append, haft]; exact ⟨hb, t1⟩
      · simp only [pellDigits]
        rw [pAfter_append, haft, t2, hpow]
      · rw [← hpow, t5]; rfl
  exact ⟨(key k).1, (key k).2.1⟩

/-! ## Divisor-termination laws (Part II) -/

/-- **P3, Corollary `cor:divisor-termination`, the remainder formula.** For `b ≥ 2`,
`1 ≤ h < b²`, `D = b⁴ + h`: the Pierce digit of `h/D` is `⌊b⁴/h⌋ + 1` and the next remainder is
`(b⁴ mod h)/D`; so the expansion stops there iff `h ∣ b⁴`. -/
theorem divisor_termination (b h : ℕ) (hb : 2 ≤ b) (hh : 1 ≤ h) (hhb : h < b ^ 2) :
    pDigit ((h : ℝ) / (b ^ 4 + h : ℕ)) = b ^ 4 / h + 1 ∧
      pStep ((h : ℝ) / (b ^ 4 + h : ℕ)) = ((b ^ 4 % h : ℕ) : ℝ) / (b ^ 4 + h : ℕ) ∧
      (pStep ((h : ℝ) / (b ^ 4 + h : ℕ)) = 0 ↔ h ∣ b ^ 4) := by
  have hlt : h < b ^ 4 + h := by have : 0 < b ^ 4 := by positivity
                                 omega
  obtain ⟨-, hd, hs⟩ := pierce_rat_step (b ^ 4 + h) h (by omega) hlt
  have h1 : (b ^ 4 + h) / h = b ^ 4 / h + 1 := Nat.add_div_right _ (by omega)
  have h2 : (b ^ 4 + h) % h = b ^ 4 % h := Nat.add_mod_right _ _
  rw [h1] at hd; rw [h2] at hs
  refine ⟨hd, hs, ?_⟩
  rw [hs, div_eq_zero_iff]
  have hD : (0 : ℝ) < ((b ^ 4 + h : ℕ) : ℝ) := by positivity
  constructor
  · rintro (h0 | h0)
    · exact Nat.dvd_of_mod_eq_zero (by exact_mod_cast h0)
    · exact absurd h0 hD.ne'
  · intro hd'; left; exact_mod_cast Nat.mod_eq_zero_of_dvd hd'

/-- Divisors of a perfect square `n²` below `n` are exactly half of the divisors other than `n`:
`2 · #{h ∈ [1, n) : h ∣ n²} + 1 = τ(n²)`. -/
theorem divisor_count_square (n : ℕ) (hn : 1 ≤ n) :
    2 * ((Finset.Ico 1 n).filter (· ∣ n ^ 2)).card + 1 = (Nat.divisors (n ^ 2)).card := by
  classical
  set S := (Finset.Ico 1 n).filter (· ∣ n ^ 2) with hS
  set T := (Nat.divisors (n ^ 2)).filter (fun d => n < d) with hT
  have hn2 : n ^ 2 ≠ 0 := by positivity
  -- divisors = S ∪ {n} ∪ T, disjoint
  have hsplit : Nat.divisors (n ^ 2) = S ∪ ({n} ∪ T) := by
    ext d
    simp only [hS, hT, Finset.mem_union, Finset.mem_filter, Finset.mem_Ico, Nat.mem_divisors,
      Finset.mem_singleton]
    constructor
    · rintro ⟨hd, -⟩
      have hd0 : 1 ≤ d := Nat.pos_of_dvd_of_pos hd (by positivity)
      rcases lt_trichotomy d n with h | h | h
      · exact Or.inl ⟨⟨hd0, h⟩, hd⟩
      · exact Or.inr (Or.inl h)
      · exact Or.inr (Or.inr ⟨⟨hd, hn2⟩, h⟩)
    · rintro (⟨-, hd⟩ | rfl | ⟨⟨hd, -⟩, -⟩)
      · exact ⟨hd, hn2⟩
      · exact ⟨⟨d, by ring⟩, hn2⟩
      · exact ⟨hd, hn2⟩
  -- `d ↦ n²/d` is a bijection `S → T`
  have hbij : S.card = T.card := by
    apply Finset.card_bij (fun d _ => n ^ 2 / d)
    · intro d hd
      simp only [hS, Finset.mem_filter, Finset.mem_Ico] at hd
      obtain ⟨⟨hd1, hdn⟩, hdd⟩ := hd
      simp only [hT, Finset.mem_filter, Nat.mem_divisors]
      refine ⟨⟨Nat.div_dvd_of_dvd hdd, hn2⟩, ?_⟩
      rw [Nat.lt_div_iff_mul_lt' hdd]
      nlinarith
    · intro d1 hd1 d2 hd2 heq
      simp only [hS, Finset.mem_filter, Finset.mem_Ico] at hd1 hd2
      have e1 := Nat.div_mul_cancel hd1.2
      have e2 := Nat.div_mul_cancel hd2.2
      have hq : 0 < n ^ 2 / d1 := Nat.div_pos (Nat.le_of_dvd (by positivity) hd1.2) (by omega)
      have : n ^ 2 / d1 * d1 = n ^ 2 / d1 * d2 := by rw [e1]; rw [heq] at *; rw [e2]
      exact Nat.eq_of_mul_eq_mul_left hq this
    · intro e he
      simp only [hT, Finset.mem_filter, Nat.mem_divisors] at he
      obtain ⟨⟨hed, -⟩, hen⟩ := he
      refine ⟨n ^ 2 / e, ?_, ?_⟩
      · simp only [hS, Finset.mem_filter, Finset.mem_Ico]
        have he0 : 0 < e := by omega
        refine ⟨⟨Nat.div_pos (Nat.le_of_dvd (by positivity) hed) he0, ?_⟩, Nat.div_dvd_of_dvd hed⟩
        rw [Nat.div_lt_iff_lt_mul he0]; nlinarith
      · exact Nat.div_div_self hed hn2
  rw [hsplit, Finset.card_union_of_disjoint, Finset.card_union_of_disjoint, Finset.card_singleton,
    ← hbij]
  · ring
  · simp [hT]
  · rw [Finset.disjoint_union_right]
    constructor
    · simp [hS]
    · rw [Finset.disjoint_left]
      intro d hd hd'
      simp only [hS, hT, Finset.mem_filter, Finset.mem_Ico] at hd hd'
      omega

/-- **P3, Corollary `cor:divisor-termination` (1), the count.** For every `b ≥ 2`, the number of
`h ∈ [1, b²)` with `h ∣ b⁴` (i.e. with Pierce termination at digit 3) is `(τ(b⁴) - 1)/2`. -/
theorem N3_formula (b : ℕ) (hb : 2 ≤ b) :
    ((Finset.Ico 1 (b ^ 2)).filter (· ∣ b ^ 4)).card = ((Nat.divisors (b ^ 4)).card - 1) / 2 := by
  have h := divisor_count_square (b ^ 2) (Nat.one_le_pow _ _ (by omega))
  rw [show (b ^ 2) ^ 2 = b ^ 4 by ring] at h
  omega

/-- **P3, Theorem `thm:engel-simultaneous` (1), the count.** For `B ≥ 1`, the number of
`d ∈ [1, B)` dividing `B (B + 1)` (equivalently of `h = B - d ∈ [1, B)` with Engel termination at
digit 3) is `τ(B) τ(B + 1)/2 - 1`. -/
theorem engel_divisor_count (B : ℕ) (hB : 1 ≤ B) :
    ((Finset.Ico 1 B).filter (· ∣ B * (B + 1))).card =
      (Nat.divisors B).card * (Nat.divisors (B + 1)).card / 2 - 1 := by
  classical
  set N := B * (B + 1) with hN
  have hN0 : N ≠ 0 := by positivity
  set S := (Finset.Icc 1 B).filter (· ∣ N) with hS
  set T := (Nat.divisors N).filter (fun d => B < d) with hT
  have hsplit : Nat.divisors N = S ∪ T := by
    ext d
    simp only [hS, hT, Finset.mem_union, Finset.mem_filter, Finset.mem_Icc, Nat.mem_divisors]
    constructor
    · rintro ⟨hd, -⟩
      have hd0 : 1 ≤ d := Nat.pos_of_dvd_of_pos hd (by positivity)
      rcases Nat.lt_or_ge B d with h | h
      · exact Or.inr ⟨⟨hd, hN0⟩, h⟩
      · exact Or.inl ⟨⟨hd0, h⟩, hd⟩
    · rintro (⟨-, hd⟩ | ⟨⟨hd, -⟩, -⟩) <;> exact ⟨hd, hN0⟩
  -- no divisor of `B(B+1)` lies in `(B, B+1)`, so `d ↦ N/d` maps `S` onto `T`
  have hbij : S.card = T.card := by
    apply Finset.card_bij (fun d _ => N / d)
    · intro d hd
      simp only [hS, Finset.mem_filter, Finset.mem_Icc] at hd
      obtain ⟨⟨hd1, hdB⟩, hdd⟩ := hd
      simp only [hT, Finset.mem_filter, Nat.mem_divisors]
      refine ⟨⟨Nat.div_dvd_of_dvd hdd, hN0⟩, ?_⟩
      rw [Nat.lt_div_iff_mul_lt' hdd, hN]
      nlinarith
    · intro d1 hd1 d2 hd2 heq
      simp only [hS, Finset.mem_filter, Finset.mem_Icc] at hd1 hd2
      have e1 := Nat.div_mul_cancel hd1.2
      have e2 := Nat.div_mul_cancel hd2.2
      have hq : 0 < N / d1 := Nat.div_pos (Nat.le_of_dvd (by positivity) hd1.2) (by omega)
      have : N / d1 * d1 = N / d1 * d2 := by rw [e1]; rw [heq] at *; rw [e2]
      exact Nat.eq_of_mul_eq_mul_left hq this
    · intro e he
      simp only [hT, Finset.mem_filter, Nat.mem_divisors] at he
      obtain ⟨⟨hed, -⟩, heB⟩ := he
      refine ⟨N / e, ?_, Nat.div_div_self hed hN0⟩
      simp only [hS, Finset.mem_filter, Finset.mem_Icc]
      have he0 : 0 < e := by omega
      refine ⟨⟨Nat.div_pos (Nat.le_of_dvd (by positivity) hed) he0, ?_⟩, Nat.div_dvd_of_dvd hed⟩
      -- `N / e ≤ B`: otherwise `N / e ≥ B + 1` and `e ≥ B + 1` give `N ≥ (B+1)²`
      by_contra hc; push Not at hc
      have h1 : (B + 1) * (B + 1) ≤ N / e * e := Nat.mul_le_mul hc heB
      rw [Nat.div_mul_cancel hed, hN] at h1
      nlinarith
  have hdisj : Disjoint S T := by
    rw [Finset.disjoint_left]
    intro d hd hd'
    simp only [hS, hT, Finset.mem_filter, Finset.mem_Icc] at hd hd'
    omega
  have hcard : (Nat.divisors N).card = 2 * S.card := by
    rw [hsplit, Finset.card_union_of_disjoint hdisj, ← hbij]; ring
  have hmul : (Nat.divisors N).card = (Nat.divisors B).card * (Nat.divisors (B + 1)).card :=
    Nat.Coprime.card_divisors_mul (Nat.coprime_self_add_right.mpr (Nat.coprime_one_right B))
  -- `S = Ico 1 B ∪ {B}`
  have hSB : S.card = ((Finset.Ico 1 B).filter (· ∣ N)).card + 1 := by
    have : S = insert B ((Finset.Ico 1 B).filter (· ∣ N)) := by
      ext d
      simp only [hS, Finset.mem_filter, Finset.mem_Icc, Finset.mem_insert, Finset.mem_Ico]
      constructor
      · rintro ⟨⟨h1, h2⟩, h3⟩
        rcases Nat.lt_or_ge d B with h | h
        · exact Or.inr ⟨⟨h1, h⟩, h3⟩
        · exact Or.inl (by omega)
      · rintro (h | ⟨⟨h1, h2⟩, h3⟩)
        · rw [h]; exact ⟨⟨hB, le_rfl⟩, ⟨B + 1, hN⟩⟩
        · exact ⟨⟨h1, h2.le⟩, h3⟩
    rw [this, Finset.card_insert_of_notMem (by simp)]
  rw [← hmul, hcard, hSB]
  omega

end Ceexp.P3
