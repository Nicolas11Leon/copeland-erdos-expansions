import Mathlib

/-!
# P1 — Engel and Pierce expansions of concatenation-normal constants

Formalized (numbering by the labels of `paper/expansions-copeland-erdos.tex`, commit `b4427dc`):

* `thm:pierce-general` (General Pierce perturbation stability and jump), Parts 1 and 2 —
  `pierce_general_part1`, `pierce_general_part2`. Part 1 is proved in the stronger form
  `pierce_cylinder`, valid for **every** strictly increasing list of positive integers (not only
  for the Pierce expansion of `r`); this is exactly what the paper's proof of Part 2 uses.
* `thm:engel-general` (General Engel left-perturbation run-length theorem) — `engel_general`.

Conventions. The Pierce map is `x ↦ 1 - ⌊1/x⌋ x` with digit `⌊1/x⌋`; the Engel map is
`x ↦ ⌈1/x⌉ x - 1` with digit `⌈1/x⌉`. "The expansion of `x` begins with the list `c`" means: the
successive remainders are positive and the successive digits are the entries of `c`
(`PBegins`, `EBegins`). Values of finite expansions: `pVal [b₁,…,b_k] = 1/b₁ - 1/(b₁b₂) + ⋯`
and `eVal [a₁,…,a_m] = 1/a₁ + 1/(a₁a₂) + ⋯`; `prodL` is the product of the entries.
-/

namespace Ceexp.P1

/-! ## Lists -/

/-- Strictly increasing list. -/
def StrictInc : List ℕ → Prop
  | [] => True
  | [_] => True
  | a :: b :: l => a < b ∧ StrictInc (b :: l)

/-- Non-decreasing list. -/
def NonDec : List ℕ → Prop
  | [] => True
  | [_] => True
  | a :: b :: l => a ≤ b ∧ NonDec (b :: l)

/-- Product of the entries (`Q_k = b₁ ⋯ b_k`). -/
def prodL : List ℕ → ℕ
  | [] => 1
  | c :: cs => c * prodL cs

theorem prodL_append (l m : List ℕ) : prodL (l ++ m) = prodL l * prodL m := by
  induction l with
  | nil => simp [prodL]
  | cons a l ih => simp [prodL, ih, mul_assoc]

theorem prodL_pos (a : List ℕ) (h : ∀ z ∈ a, 1 ≤ z) : 0 < prodL a := by
  induction a with
  | nil => simp [prodL]
  | cons z l ih => exact Nat.mul_pos (h z (by simp)) (ih (fun w hw => h w (by simp [hw])))

/-! ## Pierce expansions -/

/-- Pierce digit `⌊1/x⌋`. -/
noncomputable def pDigit (x : ℝ) : ℕ := ⌊1 / x⌋₊

/-- Pierce map `x ↦ 1 - ⌊1/x⌋ x`. -/
noncomputable def pStep (x : ℝ) : ℝ := 1 - (pDigit x : ℝ) * x

/-- The Pierce expansion of `x` begins with `c`. -/
def PBegins : List ℕ → ℝ → Prop
  | [], _ => True
  | c :: cs, x => 0 < x ∧ pDigit x = c ∧ PBegins cs (pStep x)

/-- Remainder after consuming the digits of `c`. -/
noncomputable def pAfter : List ℕ → ℝ → ℝ
  | [], x => x
  | _ :: cs, x => pAfter cs (pStep x)

/-- Value of the finite Pierce expansion `[c₁, …, c_k]`. -/
noncomputable def pVal : List ℕ → ℝ
  | [] => 0
  | c :: cs => (1 - pVal cs) / c

/-- For `x > 0` and `c ≥ 1`: `⌊1/x⌋ = c ↔ 1/(c+1) < x ≤ 1/c`. -/
theorem pDigit_eq_iff {x : ℝ} {c : ℕ} (hx : 0 < x) (hc : 1 ≤ c) :
    pDigit x = c ↔ 1 / ((c : ℝ) + 1) < x ∧ x ≤ 1 / c := by
  have hc' : (0 : ℝ) < c := by exact_mod_cast hc
  unfold pDigit
  rw [Nat.floor_eq_iff (by positivity)]
  constructor
  · rintro ⟨h1, h2⟩
    constructor
    · rw [div_lt_iff₀ (by positivity)]
      rw [le_div_iff₀ hx] at h1
      calc (1 : ℝ) = (1 / x) * x := by field_simp
        _ < ((c : ℝ) + 1) * x := by
          exact mul_lt_mul_of_pos_right h2 hx
        _ = x * (c + 1) := by ring
    · rw [le_div_iff₀ hc']
      have := mul_le_mul_of_nonneg_right h1 hx.le
      rwa [one_div, inv_mul_cancel₀ hx.ne', mul_comm] at this
  · rintro ⟨h1, h2⟩
    constructor
    · rw [le_div_iff₀ hx]
      rw [le_div_iff₀ hc'] at h2
      linarith
    · rw [div_lt_iff₀ hx]
      rw [div_lt_iff₀ (by positivity)] at h1
      linarith

/-- Sign `(-1)^k` attached to a list of length `k`. -/
noncomputable def sgn (c : List ℕ) : ℝ := (-1) ^ c.length

/-- **Cylinder lemma for Pierce expansions (strong form of `thm:pierce-general`, Part 1).**
Let `c = [c₁, …, c_k]` be any nonempty strictly increasing list of positive integers, with value
`r = pVal c` and product `Q = c₁ ⋯ c_k`. For every real `x ≠ r`, the Pierce expansion of `x`
begins with `c` iff `0 < (-1)^k Q (x - r) < 1/(c_k + 1)`; and then the remainder after `k` steps
is `(-1)^k Q (x - r)`. -/
theorem pierce_cylinder (c : List ℕ) (hne : c ≠ []) (hpos : ∀ a ∈ c, 1 ≤ a)
    (hinc : StrictInc c) (x : ℝ) :
    ((PBegins c x ∧ x ≠ pVal c) ↔
      (0 < sgn c * prodL c * (x - pVal c) ∧
        sgn c * prodL c * (x - pVal c) < 1 / ((c.getLast hne : ℝ) + 1))) ∧
    (PBegins c x → pAfter c x = sgn c * prodL c * (x - pVal c)) := by
  induction c generalizing x with
  | nil => exact absurd rfl hne
  | cons a cs ih =>
    have ha : 1 ≤ a := hpos a (by simp)
    have ha' : (0 : ℝ) < a := by exact_mod_cast ha
    rcases cs with _ | ⟨a₂, cs'⟩
    · -- base case `c = [a]`
      have hb : sgn [a] * (prodL [a] : ℝ) * (x - pVal [a]) = 1 - a * x := by
        simp only [sgn, prodL, pVal, List.length_singleton, pow_one]
        field_simp; ring
      have hlast : ([a] : List ℕ).getLast hne = a := rfl
      rw [hb, hlast]
      have e1 : x < 1 / a ↔ 0 < 1 - a * x := by
        rw [lt_div_iff₀ ha']; constructor <;> intro h <;> linarith
      have e2 : 1 / ((a : ℝ) + 1) < x ↔ 1 - a * x < 1 / ((a : ℝ) + 1) := by
        rw [div_lt_iff₀ (by positivity), lt_div_iff₀ (by positivity)]
        constructor <;> intro h <;> nlinarith
      have hval : pVal [a] = 1 / a := by simp [pVal]
      constructor
      · constructor
        · rintro ⟨⟨hx, hd, -⟩, hne'⟩
          obtain ⟨h1, h2⟩ := (pDigit_eq_iff hx ha).1 hd
          rw [hval] at hne'
          exact ⟨e1.1 (lt_of_le_of_ne h2 hne'), e2.1 h1⟩
        · rintro ⟨h1, h2⟩
          have hx1 := e1.2 h1
          have hx2 := e2.2 h2
          have hx0 : 0 < x := lt_trans (by positivity) hx2
          refine ⟨⟨hx0, (pDigit_eq_iff hx0 ha).2 ⟨hx2, hx1.le⟩, trivial⟩, ?_⟩
          rw [hval]; exact ne_of_lt hx1
      · rintro ⟨-, hd, -⟩
        show pStep x = 1 - a * x
        rw [pStep, hd]
    · -- step `c = a :: a₂ :: cs'`
      obtain ⟨haa₂, hinc'⟩ := hinc
      have hpos' : ∀ b ∈ a₂ :: cs', 1 ≤ b := fun b hb => hpos b (by simp [hb])
      have hne' : a₂ :: cs' ≠ [] := by simp
      obtain ⟨ihiff, ihaff⟩ := ih hne' hpos' hinc' (1 - a * x)
      have hlast : (a :: a₂ :: cs').getLast hne = (a₂ :: cs').getLast hne' := by
        simp [List.getLast_cons]
      have hsgn : sgn (a :: a₂ :: cs') = -sgn (a₂ :: cs') := by
        simp [sgn, pow_succ]
      have hval : pVal (a :: a₂ :: cs') = (1 - pVal (a₂ :: cs')) / a := rfl
      have hprod : (prodL (a :: a₂ :: cs') : ℝ) = a * prodL (a₂ :: cs') := by
        simp [prodL]
      -- the key algebraic identity
      have hkey : sgn (a :: a₂ :: cs') * prodL (a :: a₂ :: cs') * (x - pVal (a :: a₂ :: cs')) =
          sgn (a₂ :: cs') * prodL (a₂ :: cs') * ((1 - a * x) - pVal (a₂ :: cs')) := by
        rw [hsgn, hprod, hval]; field_simp; ring
      rw [hkey, hlast]
      -- first-digit facts for `y = 1 - a x`
      have hy_first : ∀ y, PBegins (a₂ :: cs') y → 0 < y ∧ y ≤ 1 / a₂ := by
        intro y ⟨hy, hd, _⟩
        exact ⟨hy, ((pDigit_eq_iff hy (hpos' a₂ (by simp))).1 hd).2⟩
      have hstep : ∀ x', PBegins (a :: a₂ :: cs') x' ↔
          (0 < x' ∧ pDigit x' = a ∧ PBegins (a₂ :: cs') (1 - a * x')) := by
        intro x'
        simp only [PBegins]
        constructor
        · rintro ⟨h0, hd, hrest⟩
          refine ⟨h0, hd, ?_⟩
          have : pStep x' = 1 - a * x' := by rw [pStep, hd]
          rw [← this]; exact hrest
        · rintro ⟨h0, hd, hrest⟩
          refine ⟨h0, hd, ?_⟩
          have : pStep x' = 1 - a * x' := by rw [pStep, hd]
          rw [this]; exact hrest
      have hxne : x ≠ pVal (a :: a₂ :: cs') ↔ 1 - a * x ≠ pVal (a₂ :: cs') := by
        rw [hval]; constructor
        · intro h h'; apply h; field_simp; linarith
        · intro h h'; apply h; rw [h']; field_simp; ring
      constructor
      · rw [hstep, ← ihiff]
        constructor
        · rintro ⟨⟨_, _, hrest⟩, hne2⟩
          exact ⟨hrest, hxne.1 hne2⟩
        · rintro ⟨hrest, hne2⟩
          obtain ⟨hy0, hy1⟩ := hy_first _ hrest
          -- `1 - a x < 1/(a+1)`: strict unless `a₂ = a + 1` and `1 - a x = 1/a₂`
          have hylt : 1 - a * x < 1 / ((a : ℝ) + 1) := by
            rcases lt_or_eq_of_le hy1 with hlt | heq
            · calc 1 - a * x < 1 / a₂ := hlt
                _ ≤ 1 / ((a : ℝ) + 1) := by
                  apply one_div_le_one_div_of_le (by positivity)
                  exact_mod_cast haa₂
            · exfalso
              rcases cs' with _ | ⟨a₃, cs''⟩
              · exact hne2 (by rw [heq]; simp [pVal])
              · obtain ⟨_, hd2, hrest2⟩ := hrest
                obtain ⟨h3, _, _⟩ := hrest2
                have : pStep (1 - a * x) = 0 := by
                  rw [pStep, hd2, heq]
                  have : (a₂ : ℝ) ≠ 0 := by
                    have := hpos' a₂ (by simp); positivity
                  field_simp; ring
                rw [this] at h3; exact lt_irrefl _ h3
          have hx0 : 0 < x := by
            have : 1 - a * x < 1 := lt_of_lt_of_le hylt (by
              rw [div_le_one (by positivity)]; linarith)
            nlinarith
          refine ⟨⟨hx0, (pDigit_eq_iff hx0 ha).2 ⟨?_, ?_⟩, hrest⟩, hxne.2 hne2⟩
          · rw [div_lt_iff₀ (by positivity)]
            rw [lt_div_iff₀ (by positivity)] at hylt
            nlinarith
          · rw [le_div_iff₀ ha']; linarith
      · intro hb
        rw [hstep] at hb
        obtain ⟨_, hd, hrest⟩ := hb
        have : pAfter (a :: a₂ :: cs') x = pAfter (a₂ :: cs') (1 - a * x) := by
          change pAfter (a₂ :: cs') (pStep x) = _
          rw [pStep, hd]
        rw [this, ihaff hrest]


theorem sgn_sq (c : List ℕ) : sgn c * sgn c = 1 := by
  simp [sgn, ← pow_add, ← two_mul, pow_mul]

theorem abs_eq_sgn_mul {c : List ℕ} {ε : ℝ} (h : 0 < sgn c * ε) : |ε| = sgn c * ε := by
  have h1 : |sgn c| = 1 := by simp [sgn, abs_pow]
  rw [← abs_of_pos h, abs_mul, h1, one_mul]

/-- **P1, Theorem `thm:pierce-general`, Part 1 (compatible sign).** Let `c = [b₁, …, b_k]` be
strictly increasing with `b₁ ≥ 1`, `r = pVal c`, `Q_k = b₁ ⋯ b_k`, `x = r + ε` with
`(-1)^k ε > 0` and `δ = |ε|`. The Pierce expansion of `x` begins with `[b₁, …, b_k]` iff
`Q_k (b_k + 1) δ < 1` (`0 < ⋯` is automatic), and then `b_{k+1}(x) = ⌊1/(Q_k δ)⌋`. -/
theorem pierce_general_part1 (c : List ℕ) (hne : c ≠ []) (hpos : ∀ a ∈ c, 1 ≤ a)
    (hinc : StrictInc c) (x : ℝ) (hsign : 0 < sgn c * (x - pVal c)) :
    (PBegins c x ↔ (prodL c : ℝ) * ((c.getLast hne : ℝ) + 1) * |x - pVal c| < 1) ∧
    (PBegins c x → pDigit (pAfter c x) = ⌊1 / ((prodL c : ℝ) * |x - pVal c|)⌋₊) := by
  obtain ⟨hiff, haff⟩ := pierce_cylinder c hne hpos hinc x
  have habs := abs_eq_sgn_mul hsign
  have hQ : (0 : ℝ) < prodL c := by exact_mod_cast prodL_pos c hpos
  have hxne : x ≠ pVal c := by intro h; rw [h, sub_self, mul_zero] at hsign; exact lt_irrefl _ hsign
  have hre : sgn c * prodL c * (x - pVal c) = prodL c * |x - pVal c| := by rw [habs]; ring
  have hpos' : 0 < (prodL c : ℝ) * |x - pVal c| := by
    rw [habs]; positivity
  constructor
  · constructor
    · intro hb
      have := (hiff.1 ⟨hb, hxne⟩).2
      rw [hre, lt_div_iff₀ (by positivity)] at this
      linarith
    · intro h
      refine (hiff.2 ⟨by rw [hre]; exact hpos', ?_⟩).1
      rw [hre, lt_div_iff₀ (by positivity)]; linarith
  · intro hb
    rw [haff hb, hre, pDigit]

/-- `pVal (l ++ [b - 1, b]) = pVal (l ++ [b])` for `b ≥ 2` (from `1/b = 1/(b-1) - 1/((b-1)b)`). -/
theorem pVal_split (l : List ℕ) {b : ℕ} (hb : 2 ≤ b) : pVal (l ++ [b - 1, b]) = pVal (l ++ [b]) := by
  induction l with
  | nil =>
    have h1 : ((b - 1 : ℕ) : ℝ) = (b : ℝ) - 1 := by rw [Nat.cast_sub (by omega)]; simp
    have h2 : (b : ℝ) - 1 ≠ 0 := by
      have : (2 : ℝ) ≤ b := by exact_mod_cast hb
      linarith
    have h3 : (b : ℝ) ≠ 0 := by positivity
    simp only [List.nil_append, pVal, h1]
    field_simp; ring
  | cons a l ih => simp only [List.cons_append, pVal, ih]

theorem strictInc_split (l : List ℕ) {b : ℕ} (hb : 2 ≤ b)
    (hgap : ∀ hl : l ≠ [], l.getLast hl + 2 ≤ b)
    (h : StrictInc (l ++ [b])) : StrictInc (l ++ [b - 1, b]) := by
  induction l with
  | nil => exact ⟨by omega, trivial⟩
  | cons a l ih =>
    rcases l with _ | ⟨a', l'⟩
    · have := hgap (by simp)
      simp at this
      exact ⟨by omega, by omega, trivial⟩
    · obtain ⟨haa', hrest⟩ := h
      refine ⟨haa', ?_⟩
      exact ih (fun hl => by simpa [List.getLast_cons] using hgap (by simp)) hrest

/-- **P1, Theorem `thm:pierce-general`, Part 2 (opposite sign).** Let `c = l ++ [b_k]` be
strictly increasing with entries `≥ 1`, and assume `b₁ ≥ 2` if `k = 1`, `b_k ≥ b_{k-1} + 2` if
`k ≥ 2`. If `(-1)^k ε < 0`, then the Pierce expansion of `x = r + ε` begins with
`[b₁, …, b_{k-1}, b_k - 1, b_k]` iff `Q_k (b_k - 1)(b_k + 1) δ < 1`, and then
`b_{k+2}(x) = ⌊1/(Q_k (b_k - 1) δ)⌋`. -/
theorem pierce_general_part2 (l : List ℕ) (bk : ℕ) (hpos : ∀ a ∈ l ++ [bk], 1 ≤ a)
    (hinc : StrictInc (l ++ [bk])) (hk1 : l = [] → 2 ≤ bk)
    (hgap : ∀ hl : l ≠ [], l.getLast hl + 2 ≤ bk) (x : ℝ)
    (hsign : sgn (l ++ [bk]) * (x - pVal (l ++ [bk])) < 0) :
    (PBegins (l ++ [bk - 1, bk]) x ↔
      (prodL (l ++ [bk]) : ℝ) * ((bk : ℝ) - 1) * ((bk : ℝ) + 1) * |x - pVal (l ++ [bk])| < 1) ∧
    (PBegins (l ++ [bk - 1, bk]) x →
      pDigit (pAfter (l ++ [bk - 1, bk]) x) =
        ⌊1 / ((prodL (l ++ [bk]) : ℝ) * ((bk : ℝ) - 1) * |x - pVal (l ++ [bk])|)⌋₊) := by
  have hb2 : 2 ≤ bk := by
    by_cases hl : l = []
    · exact hk1 hl
    · have := hgap hl; have := hpos (l.getLast hl) (by simp [List.getLast_mem]); omega
  set c' := l ++ [bk - 1, bk] with hc'
  have hne' : c' ≠ [] := by simp [hc']
  have hpos' : ∀ a ∈ c', 1 ≤ a := by
    intro a ha
    simp only [hc', List.mem_append, List.mem_cons, List.not_mem_nil, or_false] at ha
    rcases ha with ha | rfl | rfl
    · exact hpos a (by simp [ha])
    · omega
    · omega
  have hinc' : StrictInc c' := strictInc_split l hb2 hgap hinc
  have hval : pVal c' = pVal (l ++ [bk]) := pVal_split l hb2
  have hsgn : sgn c' = -sgn (l ++ [bk]) := by simp [hc', sgn, pow_succ]
  have hprod : (prodL c' : ℝ) = prodL (l ++ [bk]) * ((bk : ℝ) - 1) := by
    simp only [hc', prodL_append, prodL, Nat.cast_mul]
    rw [Nat.cast_sub (by omega)]; push_cast; ring
  have hlast : c'.getLast hne' = bk := by simp [hc']
  have hsign' : 0 < sgn c' * (x - pVal c') := by rw [hsgn, hval]; linarith
  obtain ⟨h1, h2⟩ := pierce_general_part1 c' hne' hpos' hinc' x hsign'
  rw [hprod, hlast, hval] at h1
  rw [hprod, hval] at h2
  refine ⟨?_, ?_⟩
  · rw [h1]; try (constructor <;> intro h <;> linarith)
  · exact h2

/-! ## Engel expansions -/

/-- Engel digit `⌈1/x⌉`. -/
noncomputable def eDigit (x : ℝ) : ℕ := ⌈1 / x⌉₊

/-- Engel map `x ↦ ⌈1/x⌉ x - 1`. -/
noncomputable def eStep (x : ℝ) : ℝ := (eDigit x : ℝ) * x - 1

/-- The Engel expansion of `x` begins with `a`. -/
def EBegins : List ℕ → ℝ → Prop
  | [], _ => True
  | a :: as, x => 0 < x ∧ eDigit x = a ∧ EBegins as (eStep x)

/-- Remainder after consuming the digits of `a`. -/
noncomputable def eAfter : List ℕ → ℝ → ℝ
  | [], x => x
  | _ :: as, x => eAfter as (eStep x)

/-- Value of the finite Engel expansion `⟨a₁, …, a_m⟩`. -/
noncomputable def eVal : List ℕ → ℝ
  | [] => 0
  | a :: as => (1 + eVal as) / a

/-- Constant term of the affine map `x ↦ eAfter l x` on the cylinder of `l`. -/
noncomputable def eN : List ℕ → ℝ
  | [] => 0
  | _ :: as => prodL as + eN as

theorem eDigit_eq_iff {x : ℝ} {a : ℕ} (hx : 0 < x) (ha : 2 ≤ a) :
    eDigit x = a ↔ 1 / (a : ℝ) ≤ x ∧ x < 1 / ((a : ℝ) - 1) := by
  have ha1 : ((a - 1 : ℕ) : ℝ) = (a : ℝ) - 1 := by rw [Nat.cast_sub (by omega)]; simp
  have ha' : (1 : ℝ) < a := by exact_mod_cast ha
  unfold eDigit
  rw [Nat.ceil_eq_iff (by omega), ha1]
  constructor
  · rintro ⟨h1, h2⟩
    constructor
    · rw [div_le_iff₀ (by linarith)]
      rw [div_le_iff₀ hx] at h2; linarith
    · rw [lt_div_iff₀ (by linarith)]
      rw [lt_div_iff₀ hx] at h1; linarith
  · rintro ⟨h1, h2⟩
    constructor
    · rw [lt_div_iff₀ hx]; rw [lt_div_iff₀ (by linarith)] at h2; linarith
    · rw [div_le_iff₀ hx]; rw [div_le_iff₀ (by linarith)] at h1; linarith

theorem EBegins_append (l m : List ℕ) (x : ℝ) :
    EBegins (l ++ m) x ↔ EBegins l x ∧ EBegins m (eAfter l x) := by
  induction l generalizing x with
  | nil => simp [EBegins, eAfter]
  | cons a l ih =>
    simp only [List.cons_append, EBegins, eAfter, ih]
    tauto

theorem eAfter_append (l m : List ℕ) (x : ℝ) : eAfter (l ++ m) x = eAfter m (eAfter l x) := by
  induction l generalizing x with
  | nil => rfl
  | cons a l ih => exact ih _

theorem eAfter_affine (l : List ℕ) (x : ℝ) (h : EBegins l x) :
    eAfter l x = prodL l * x - eN l := by
  induction l generalizing x with
  | nil => simp [eAfter, prodL, eN]
  | cons a l ih =>
    obtain ⟨-, hd, hrest⟩ := h
    show eAfter l (eStep x) = _
    rw [ih _ hrest, eStep, hd]
    simp only [prodL, eN, Nat.cast_mul]; ring

/-- Bounds on the value of a finite Engel expansion: `1/Q ≤ eVal a` and
`1/a₁ ≤ eVal a < 1/(a₁ - 1)`. -/
theorem eVal_bounds (a₁ : ℕ) (as : List ℕ) (h2 : ∀ z ∈ a₁ :: as, 2 ≤ z)
    (hnd : NonDec (a₁ :: as)) :
    1 / (prodL (a₁ :: as) : ℝ) ≤ eVal (a₁ :: as) ∧ 1 / (a₁ : ℝ) ≤ eVal (a₁ :: as) ∧
      eVal (a₁ :: as) < 1 / ((a₁ : ℝ) - 1) := by
  induction as generalizing a₁ with
  | nil =>
    have ha : (2 : ℝ) ≤ a₁ := by exact_mod_cast h2 a₁ (by simp)
    simp only [eVal, prodL, add_zero, mul_one]
    refine ⟨le_refl _, le_refl _, ?_⟩
    apply one_div_lt_one_div_of_lt (by linarith); linarith
  | cons a₂ as ih =>
    obtain ⟨h12, hnd'⟩ := hnd
    have ha1 : (2 : ℝ) ≤ a₁ := by exact_mod_cast h2 a₁ (by simp)
    have ha2 : (2 : ℝ) ≤ a₂ := by exact_mod_cast h2 a₂ (by simp)
    have h12' : (a₁ : ℝ) ≤ a₂ := by exact_mod_cast h12
    obtain ⟨i1, i2, i3⟩ := ih a₂ (fun z hz => h2 z (by simp at hz ⊢; tauto)) hnd'
    set v := eVal (a₂ :: as)
    have hQ : (0 : ℝ) < prodL (a₂ :: as) := by
      exact_mod_cast prodL_pos _ (fun z hz => by have := h2 z (by simp at hz ⊢; tauto); omega)
    have hv0 : 0 < v := lt_of_lt_of_le (by positivity) i1
    have hvlt : v < 1 / ((a₁ : ℝ) - 1) := lt_of_lt_of_le i3
      (one_div_le_one_div_of_le (by linarith) (by linarith))
    show 1 / ((a₁ * prodL (a₂ :: as) : ℕ) : ℝ) ≤ (1 + v) / a₁ ∧ 1 / (a₁ : ℝ) ≤ (1 + v) / a₁ ∧
      (1 + v) / a₁ < 1 / ((a₁ : ℝ) - 1)
    push_cast
    refine ⟨?_, ?_, ?_⟩
    · rw [div_le_div_iff₀ (by positivity) (by positivity)]
      rw [div_le_iff₀ hQ] at i1
      nlinarith
    · apply div_le_div_of_nonneg_right (by linarith) (by linarith)
    · rw [div_lt_div_iff₀ (by linarith) (by linarith)]
      rw [lt_div_iff₀ (by linarith)] at hvlt
      nlinarith

/-- Prefix lemma: if `Q δ < 1` (`δ ≥ 0`), then `eVal a - δ` keeps the first `m - 1` Engel digits
of `a`, and its remainder after them is `1/a_m - Q_{m-1} δ`. -/
theorem engel_prefix (a : List ℕ) (hne : a ≠ []) (h2 : ∀ z ∈ a, 2 ≤ z) (hnd : NonDec a)
    (δ : ℝ) (hδ : 0 ≤ δ) (hQ : (prodL a : ℝ) * δ < 1) :
    EBegins a.dropLast (eVal a - δ) ∧
      eAfter a.dropLast (eVal a - δ) = 1 / (a.getLast hne : ℝ) - prodL a.dropLast * δ := by
  induction a generalizing δ with
  | nil => exact absurd rfl hne
  | cons a₁ rest ih =>
    rcases rest with _ | ⟨a₂, rest'⟩
    · simp [EBegins, eAfter, eVal, prodL]
    · obtain ⟨h12, hnd'⟩ := hnd
      have ha1 : (2 : ℝ) ≤ a₁ := by exact_mod_cast h2 a₁ (by simp)
      have h2' : ∀ z ∈ a₂ :: rest', 2 ≤ z := fun z hz => h2 z (by simp at hz ⊢; tauto)
      obtain ⟨i1, i2, i3⟩ := eVal_bounds a₂ rest' h2' hnd'
      set v := eVal (a₂ :: rest') with hv
      have hQr : (0 : ℝ) < prodL (a₂ :: rest') := by
        exact_mod_cast prodL_pos _ (fun z hz => by have := h2' z hz; omega)
      have hprod : (prodL (a₁ :: a₂ :: rest') : ℝ) = a₁ * prodL (a₂ :: rest') := by
        simp [prodL]
      have hx : eVal (a₁ :: a₂ :: rest') - δ = (1 + v) / a₁ - δ := rfl
      -- digit `a₁`
      have hlow : 1 / (a₁ : ℝ) ≤ (1 + v) / a₁ - δ := by
        have : δ * a₁ < v := by
          rw [hprod] at hQ
          rw [div_le_iff₀ hQr] at i1
          nlinarith
        rw [div_le_iff₀ (by linarith)]
        have : ((1 + v) / a₁ - δ) * a₁ = 1 + v - δ * a₁ := by field_simp
        rw [this]; linarith
      have a12 : (a₁ : ℝ) ≤ a₂ := by exact_mod_cast h12
      have hhigh : (1 + v) / a₁ - δ < 1 / ((a₁ : ℝ) - 1) := by
        have hvlt : v < 1 / ((a₁ : ℝ) - 1) := lt_of_lt_of_le i3
          (one_div_le_one_div_of_le (by linarith) (by linarith))
        have : (1 + v) / a₁ < 1 / ((a₁ : ℝ) - 1) := by
          rw [div_lt_div_iff₀ (by linarith) (by linarith)]
          rw [lt_div_iff₀ (by linarith)] at hvlt
          nlinarith
        linarith
      have hx0 : 0 < (1 + v) / a₁ - δ := lt_of_lt_of_le (by positivity) hlow
      have hdig : eDigit ((1 + v) / a₁ - δ) = a₁ :=
        (eDigit_eq_iff hx0 (h2 a₁ (by simp))).2 ⟨hlow, hhigh⟩
      have hstep : eStep ((1 + v) / a₁ - δ) = v - a₁ * δ := by
        rw [eStep, hdig]; field_simp; ring
      have hQ' : (prodL (a₂ :: rest') : ℝ) * (a₁ * δ) < 1 := by
        rw [hprod] at hQ; linarith
      obtain ⟨ihB, ihA⟩ := ih (by simp) h2' hnd' (a₁ * δ) (by positivity) hQ'
      have hdrop : (a₁ :: a₂ :: rest').dropLast = a₁ :: (a₂ :: rest').dropLast := rfl
      rw [hdrop, hx]
      refine ⟨⟨hx0, hdig, ?_⟩, ?_⟩
      · rw [hstep]; exact ihB
      · show eAfter (a₂ :: rest').dropLast (eStep ((1 + v) / a₁ - δ)) = _
        rw [hstep, ihA]
        have hl : (a₁ :: a₂ :: rest').getLast hne = (a₂ :: rest').getLast (by simp) :=
          List.getLast_cons _
        rw [hl]
        simp only [prodL, Nat.cast_mul]
        ring

/-- The constant run at `a + 1` starting from `1/a - c` (`c > 0`): for `t ≥ 1`, the next `t`
Engel digits all equal `a + 1` iff `(a+1)^t a c ≤ 1`, and the remainder is then
`1/a - (a+1)^t c`. -/
theorem engel_run (a : ℕ) (ha : 2 ≤ a) (t : ℕ) :
    ∀ c : ℝ, 0 < c →
      (EBegins (List.replicate t (a + 1)) (1 / (a : ℝ) - c) ↔
        (t = 0 ∨ ((a : ℝ) + 1) ^ t * a * c ≤ 1)) ∧
      (EBegins (List.replicate t (a + 1)) (1 / (a : ℝ) - c) →
        eAfter (List.replicate t (a + 1)) (1 / (a : ℝ) - c) = 1 / a - ((a : ℝ) + 1) ^ t * c) := by
  have ha' : (2 : ℝ) ≤ a := by exact_mod_cast ha
  induction t with
  | zero => intro c _; simp [EBegins, eAfter]
  | succ t ih =>
    intro c hc
    obtain ⟨ihB, ihA⟩ := ih (((a : ℝ) + 1) * c) (by positivity)
    have hdig : 0 < 1 / (a : ℝ) - c → (eDigit (1 / (a : ℝ) - c) = a + 1 ↔
        ((a : ℝ) + 1) * a * c ≤ 1) := by
      intro hy
      rw [eDigit_eq_iff hy (by omega)]
      push_cast
      constructor
      · rintro ⟨h1, -⟩
        rw [div_le_iff₀ (by linarith)] at h1
        have : (1 / (a : ℝ) - c) * (a + 1) = (a + 1) / a - c * (a + 1) := by ring
        rw [this] at h1
        have : (a + 1 : ℝ) / a = 1 + 1 / a := by field_simp
        rw [this] at h1
        have h3 : c * (a + 1) ≤ 1 / a := by linarith
        rw [le_div_iff₀ (by linarith)] at h3
        nlinarith
      · intro h
        refine ⟨?_, by rw [show (a : ℝ) + 1 - 1 = a by ring]; linarith⟩
        rw [div_le_iff₀ (by linarith)]
        have : (1 / (a : ℝ) - c) * (a + 1) = 1 + 1 / a - c * (a + 1) := by field_simp; try ring
        rw [this]
        have : c * (a + 1) ≤ 1 / a := by
          rw [le_div_iff₀ (by linarith)]; nlinarith
        linarith
    have hstep : eStep (1 / (a : ℝ) - c) = (a + 1) * (1 / (a : ℝ) - c) - 1 →
        eStep (1 / (a : ℝ) - c) = 1 / a - ((a : ℝ) + 1) * c := by
      intro h; rw [h]; field_simp; ring
    rw [List.replicate_succ]
    constructor
    · constructor
      · rintro ⟨hy, hd, hrest⟩
        have h1 := (hdig hy).1 hd
        have hs : eStep (1 / (a : ℝ) - c) = 1 / a - ((a : ℝ) + 1) * c :=
          hstep (by rw [eStep, hd]; push_cast; ring)
        rw [hs] at hrest
        rcases ihB.1 hrest with h0 | h2
        · subst h0; right; simpa using h1
        · right; rw [pow_succ]; nlinarith
      · rintro (h | h)
        · exact absurd h (by omega)
        have hpow : (a : ℝ) + 1 ≤ ((a : ℝ) + 1) ^ (t + 1) := by
          calc (a : ℝ) + 1 = ((a : ℝ) + 1) ^ 1 := (pow_one _).symm
            _ ≤ _ := pow_le_pow_right₀ (by linarith) (by omega)
        have h1 : ((a : ℝ) + 1) * a * c ≤ 1 := by
          have : ((a : ℝ) + 1) * a * c ≤ ((a : ℝ) + 1) ^ (t + 1) * a * c := by
            have : 0 ≤ (a : ℝ) * c := by positivity
            nlinarith
          linarith
        have hy : 0 < 1 / (a : ℝ) - c := by
          have : c * a < 1 := by nlinarith
          rw [sub_pos, lt_div_iff₀ (by linarith)]; linarith
        have hd := (hdig hy).2 h1
        have hs : eStep (1 / (a : ℝ) - c) = 1 / a - ((a : ℝ) + 1) * c :=
          hstep (by rw [eStep, hd]; push_cast; ring)
        refine ⟨hy, hd, ?_⟩
        rw [hs]
        rcases Nat.eq_zero_or_pos t with h0 | h0
        · exact ihB.2 (Or.inl h0)
        · exact ihB.2 (Or.inr (by rw [pow_succ] at h; nlinarith))
    · rintro ⟨hy, hd, hrest⟩
      have hs : eStep (1 / (a : ℝ) - c) = 1 / a - ((a : ℝ) + 1) * c :=
        hstep (by rw [eStep, hd]; push_cast; ring)
      show eAfter (List.replicate t (a + 1)) (eStep (1 / (a : ℝ) - c)) = _
      rw [hs] at hrest ⊢
      rw [ihA hrest, pow_succ]; ring

/-- **P1, Theorem `thm:engel-general` (General Engel left-perturbation run-length theorem).**
Let `r = eVal ⟨a₁, …, a_m⟩` with `2 ≤ a₁ ≤ ⋯ ≤ a_m`, `Q_m = a₁ ⋯ a_m`, `x = r - δ` with
`δ > 0`, and `R ≥ 1`. Then the Engel expansion of `x` begins with `a₁, …, a_{m-1}` followed by a
run of exactly `R` digits `a_m + 1` (after which either the remainder is `0` or the next digit is
`≥ a_m + 2`) iff `(a_m + 1)^R Q_m δ ≤ 1 < (a_m + 1)^{R+1} Q_m δ`. -/
theorem engel_general (a : List ℕ) (hne : a ≠ []) (h2 : ∀ z ∈ a, 2 ≤ z) (hnd : NonDec a)
    (δ : ℝ) (hδ : 0 < δ) (R : ℕ) (hR : 1 ≤ R) :
    let am := a.getLast hne
    let run := a.dropLast ++ List.replicate R (am + 1)
    (EBegins run (eVal a - δ) ∧
        (eAfter run (eVal a - δ) = 0 ∨ am + 2 ≤ eDigit (eAfter run (eVal a - δ)))) ↔
      (((am : ℝ) + 1) ^ R * prodL a * δ ≤ 1 ∧ 1 < ((am : ℝ) + 1) ^ (R + 1) * prodL a * δ) := by
  intro am run
  have ham : 2 ≤ am := h2 am (List.getLast_mem hne)
  have ham' : (2 : ℝ) ≤ am := by exact_mod_cast ham
  have hsplit : a = a.dropLast ++ [am] := (List.dropLast_append_getLast hne).symm
  have hQ : (prodL a : ℝ) = prodL a.dropLast * am := by
    conv_lhs => rw [hsplit]
    simp [prodL_append, prodL]
  have hQl : (0 : ℝ) < prodL a.dropLast := by
    exact_mod_cast prodL_pos _ (fun z hz => by
      have := h2 z (List.mem_of_mem_dropLast hz); omega)
  set c := (prodL a.dropLast : ℝ) * δ with hc
  have hcpos : 0 < c := by positivity
  have hQδ : (prodL a : ℝ) * δ = am * c := by rw [hQ, hc]; ring
  obtain ⟨hrunB, hrunA⟩ := engel_run am ham R c hcpos
  -- the remainder after the prefix, whenever the prefix is present
  have hpre : EBegins a.dropLast (eVal a - δ) →
      eAfter a.dropLast (eVal a - δ) = 1 / (am : ℝ) - c := by
    intro hb
    obtain ⟨hb0, ha0⟩ := engel_prefix a hne h2 hnd 0 le_rfl (by simp)
    rw [sub_zero] at hb0 ha0
    have e1 := eAfter_affine _ _ hb
    have e2 := eAfter_affine _ _ hb0
    rw [mul_zero, sub_zero] at ha0
    have : eAfter a.dropLast (eVal a - δ) - eAfter a.dropLast (eVal a) =
        prodL a.dropLast * ((eVal a - δ) - eVal a) := by rw [e1, e2]; ring
    rw [ha0] at this; rw [hc]; linarith
  simp only [run, EBegins_append, eAfter_append]
  constructor
  · rintro ⟨⟨hb, hr⟩, hend⟩
    rw [hpre hb] at hr hend
    have h1 : ((am : ℝ) + 1) ^ R * am * c ≤ 1 := by
      rcases hrunB.1 hr with h0 | h1
      · omega
      · exact h1
    rw [hrunA hr] at hend
    refine ⟨by rw [mul_assoc, hQδ]; linarith, ?_⟩
    rw [mul_assoc, hQδ]
    rcases hend with h0 | hge
    · have : ((am : ℝ) + 1) ^ R * am * c = 1 := by
        have h3 : 1 / (am : ℝ) = ((am : ℝ) + 1) ^ R * c := by linarith
        rw [div_eq_iff (by linarith)] at h3; linarith
      rw [pow_succ]; nlinarith
    · set y := 1 / (am : ℝ) - ((am : ℝ) + 1) ^ R * c
      have hy0 : 0 ≤ y := by
        have : ((am : ℝ) + 1) ^ R * c ≤ 1 / am := by
          rw [le_div_iff₀ (by linarith)]; linarith
        simp only [y]; linarith
      rcases lt_or_eq_of_le hy0 with hy | hy
      · have hlt : ((am + 1 : ℕ) : ℝ) < 1 / y := Nat.lt_ceil.mp (by unfold eDigit at hge; omega)
        push_cast at hlt
        rw [lt_div_iff₀ hy] at hlt
        simp only [y] at hlt
        have : (am : ℝ) * (1 / am) = 1 := by field_simp
        rw [pow_succ]; nlinarith
      · rw [← hy] at hge; simp [eDigit] at hge
  · rintro ⟨h1, h2'⟩
    rw [mul_assoc, hQδ] at h1 h2'
    have hQ1 : (prodL a : ℝ) * δ < 1 := by
      have hpow : (am : ℝ) + 1 ≤ ((am : ℝ) + 1) ^ R := by
        calc (am : ℝ) + 1 = ((am : ℝ) + 1) ^ 1 := (pow_one _).symm
          _ ≤ _ := pow_le_pow_right₀ (by linarith) hR
      rw [hQδ]; nlinarith
    obtain ⟨hb, -⟩ := engel_prefix a hne h2 hnd δ hδ.le hQ1
    rw [hpre hb]
    have hr := hrunB.2 (Or.inr (by linarith))
    refine ⟨⟨hb, hr⟩, ?_⟩
    rw [hrunA hr]
    set y := 1 / (am : ℝ) - ((am : ℝ) + 1) ^ R * c
    have hy0 : 0 ≤ y := by
      have : ((am : ℝ) + 1) ^ R * c ≤ 1 / am := by
        rw [le_div_iff₀ (by linarith)]; linarith
      simp only [y]; linarith
    rcases lt_or_eq_of_le hy0 with hy | hy
    · right
      unfold eDigit
      have : ((am + 1 : ℕ) : ℝ) < 1 / y := by
        push_cast
        rw [lt_div_iff₀ hy]
        simp only [y]
        have : (am : ℝ) * (1 / am) = 1 := by field_simp
        rw [pow_succ] at h2'; nlinarith
      have := Nat.lt_ceil.mpr this
      omega
    · left; exact hy.symm


/-! ## Champernowne constants `C_b`: the parts that do not need a Lean definition of `C_b` -/

/-- **P1, Theorem `thm:pierce-cb`, identity.** For `b ≥ 4`,
`1/(b-2) - 1/((b-2) b (b-2)) + 1/((b-2) b (b-2) (b-1)^2) = b/(b-1)^2`. -/
theorem pierce_cb_identity (b : ℝ) (hb : 4 ≤ b) :
    1 / (b - 2) - 1 / ((b - 2) * (b * (b - 2))) +
      1 / ((b - 2) * (b * (b - 2)) * (b - 1) ^ 2) = b / (b - 1) ^ 2 := by
  have h1 : b - 2 ≠ 0 := by linarith
  have h2 : b ≠ 0 := by linarith
  have h3 : b - 1 ≠ 0 := by linarith
  field_simp
  ring

/-- **P1, Theorem `thm:engel-cb`, reduced to the bounds on `Δ_b`.** Let `b ≥ 5` and let `x`
be any real with `x = b/(b-1)^2 - Δ`, where `b^{-(b-1)} < Δ < b^{-(b-1)} (1 + 3/b^2)` (these are
the bounds `(eq:delta-simple)` proved in the paper for `Δ_b = b/(b-1)^2 - C_b`). Then the Engel
expansion of `x` is `b-1`, followed by a run of exactly `b - 3` digits equal to `b`, after which
the next digit is `≥ b + 1` or the remainder vanishes. -/
theorem engel_cb_reduction (b : ℕ) (hb : 5 ≤ b) (Δ : ℝ)
    (hlo : 1 / (b : ℝ) ^ (b - 1) < Δ) (hhi : Δ < 1 / (b : ℝ) ^ (b - 1) * (1 + 3 / (b : ℝ) ^ 2)) :
    EBegins ([b - 1] ++ List.replicate (b - 3) b) ((b : ℝ) / ((b : ℝ) - 1) ^ 2 - Δ) ∧
      (eAfter ([b - 1] ++ List.replicate (b - 3) b) ((b : ℝ) / ((b : ℝ) - 1) ^ 2 - Δ) = 0 ∨
        b + 1 ≤ eDigit (eAfter ([b - 1] ++ List.replicate (b - 3) b)
          ((b : ℝ) / ((b : ℝ) - 1) ^ 2 - Δ))) := by
  have hb' : (5 : ℝ) ≤ b := by exact_mod_cast hb
  have hc1 : ((b - 1 : ℕ) : ℝ) = (b : ℝ) - 1 := by rw [Nat.cast_sub (by omega)]; simp
  have hval : eVal [b - 1, b - 1] = (b : ℝ) / ((b : ℝ) - 1) ^ 2 := by
    simp only [eVal, hc1]
    have : (b : ℝ) - 1 ≠ 0 := by linarith
    field_simp; ring
  have hΔ : 0 < Δ := lt_trans (by positivity) hlo
  have key := (engel_general [b - 1, b - 1] (by simp)
    (by intro z hz; simp at hz; omega) ⟨le_refl _, trivial⟩ Δ hΔ (b - 3) (by omega))
  simp only at key
  have hlast : ([b - 1, b - 1] : List ℕ).getLast (by simp) = b - 1 := rfl
  have hdrop : ([b - 1, b - 1] : List ℕ).dropLast = [b - 1] := rfl
  have hsucc : b - 1 + 1 = b := by omega
  rw [hlast, hdrop, hsucc, hval] at key
  have hQ : (prodL [b - 1, b - 1] : ℝ) = ((b : ℝ) - 1) ^ 2 := by
    simp only [prodL, Nat.cast_mul, Nat.cast_one, mul_one, hc1]; ring
  rw [hQ] at key
  have hcast : ((b - 1 : ℕ) : ℝ) + 1 = b := by rw [hc1]; ring
  rw [hcast] at key
  have hb2 : b + 1 = b - 1 + 2 := by omega
  rw [hb2]
  apply key.2
  -- the two inequalities of `thm:engel-general` with `R = b - 3`
  have hpow1 : (b : ℝ) ^ (b - 1) = (b : ℝ) ^ (b - 3) * (b : ℝ) ^ 2 := by
    rw [← pow_add]; congr 1; omega
  have hpow2 : (b : ℝ) ^ (b - 3 + 1) * b = (b : ℝ) ^ (b - 1) := by
    rw [← pow_succ]; congr 1; omega
  have hbm1 : (0 : ℝ) < (b : ℝ) - 1 := by linarith
  have hbpos : (0 : ℝ) < (b : ℝ) ^ (b - 3) := by positivity
  constructor
  · -- `b^{b-3} (b-1)^2 Δ < (1 + 3/b^2)(1 - 1/b)^2 < 1`
    have h1 : (b : ℝ) ^ (b - 3) * ((b : ℝ) - 1) ^ 2 * Δ <
        (b : ℝ) ^ (b - 3) * ((b : ℝ) - 1) ^ 2 * (1 / (b : ℝ) ^ (b - 1) * (1 + 3 / (b : ℝ) ^ 2)) := by
      apply mul_lt_mul_of_pos_left hhi; exact mul_pos hbpos (pow_pos hbm1 2)
    have h2 : (b : ℝ) ^ (b - 3) * ((b : ℝ) - 1) ^ 2 * (1 / (b : ℝ) ^ (b - 1) * (1 + 3 / (b : ℝ) ^ 2))
        = ((b : ℝ) - 1) ^ 2 * ((b : ℝ) ^ 2 + 3) / (b : ℝ) ^ 4 := by
      rw [hpow1]; field_simp; try ring
    have h3 : ((b : ℝ) - 1) ^ 2 * ((b : ℝ) ^ 2 + 3) / (b : ℝ) ^ 4 < 1 := by
      rw [div_lt_one (by positivity)]; nlinarith
    linarith
  · -- `b^{b-2} (b-1)^2 Δ > (b-1)^2 / b > 1`
    have h1 : (b : ℝ) ^ (b - 3 + 1) * ((b : ℝ) - 1) ^ 2 * (1 / (b : ℝ) ^ (b - 1)) <
        (b : ℝ) ^ (b - 3 + 1) * ((b : ℝ) - 1) ^ 2 * Δ := by
      apply mul_lt_mul_of_pos_left hlo
      have : (0 : ℝ) < (b : ℝ) - 1 := by linarith
      positivity
    have h2 : (b : ℝ) ^ (b - 3 + 1) * ((b : ℝ) - 1) ^ 2 * (1 / (b : ℝ) ^ (b - 1)) =
        ((b : ℝ) - 1) ^ 2 / b := by
      rw [← hpow2]; field_simp; try ring
    have h3 : 1 < ((b : ℝ) - 1) ^ 2 / b := by
      rw [one_lt_div (by positivity)]; nlinarith
    linarith

/-- **P1, Theorem `thm:cb-b4-exact`, non-integrality of `A_b`.** For every `b ≥ 8`,
`(b-2)^2 (b^3+2)` does not divide `b^{b-3} (b+1)^2`; hence
`A_b = b^{b-3}(b+1)^2 / ((b-2)^2 (b^3+2)) ∉ ℤ`. (As in the paper, it already fails for the
factor `b^3 + 2`.) -/
theorem cb_b4_not_integer (b : ℕ) (hb : 8 ≤ b) :
    ¬ ((b - 2) ^ 2 * (b ^ 3 + 2) ∣ b ^ (b - 3) * (b + 1) ^ 2) := by
  intro h
  have h1 : b ^ 3 + 2 ∣ b ^ (b - 3) * (b + 1) ^ 2 := dvd_trans (Dvd.intro_left _ rfl) h
  -- `gcd(b^3 + 2, b + 1) = 1`, since `b^3 + 2 = (b + 1)(b^2 - b + 1) + 1`
  have hcop1 : Nat.Coprime (b ^ 3 + 2) (b + 1) := by
    have e : b ^ 3 + 2 = (b + 1) * (b ^ 2 - b + 1) + 1 := by
      have : b ≤ b ^ 2 := by nlinarith
      zify [this]; ring
    rw [Nat.Coprime, e, Nat.gcd_comm, Nat.gcd_mul_left_add_right]; simp
  have h2 : b ^ 3 + 2 ∣ b ^ (b - 3) := (hcop1.pow_right 2).dvd_of_dvd_mul_right h1
  -- write `b^3 + 2 = 2^e * m` with `m` odd; `m` is coprime to `b`, hence `m = 1`
  rcases Nat.even_or_odd b with ⟨k, hk⟩ | ⟨k, hk⟩
  · -- `b` even: `b^3 + 2 = 2 (4 k^3 + 1)` with `4 k^3 + 1` odd and coprime to `b`
    have e : b ^ 3 + 2 = 2 * (4 * k ^ 3 + 1) := by rw [hk]; ring
    have hm : 4 * k ^ 3 + 1 ∣ b ^ (b - 3) := dvd_trans (Dvd.intro_left _ e.symm) h2
    have hcop : Nat.Coprime (4 * k ^ 3 + 1) b := by
      rw [hk, Nat.Coprime, show k + k = 2 * k by ring]
      apply Nat.Coprime.mul_right
      · rw [Nat.coprime_two_right]
        exact ⟨2 * k ^ 3, by ring⟩
      · have : 4 * k ^ 3 + 1 = k * (4 * k ^ 2) + 1 := by ring
        rw [Nat.Coprime, this, Nat.gcd_comm, Nat.gcd_mul_left_add_right]; simp
    have h3 := Nat.Coprime.eq_one_of_dvd (hcop.pow_right (b - 3)) hm
    have hk3 : 0 < k ^ 3 := pow_pos (by omega) 3
    omega
  · -- `b` odd: `b^3 + 2` is coprime to `b` (any common divisor divides `2`, and `b` is odd)
    have hcop : Nat.Coprime (b ^ 3 + 2) b := by
      have : b ^ 3 + 2 = b * b ^ 2 + 2 := by ring
      rw [Nat.Coprime, this, Nat.gcd_comm, Nat.gcd_mul_left_add_right, Nat.gcd_comm]
      rw [← Nat.Coprime, Nat.coprime_two_left]
      exact ⟨k, hk⟩
    have := Nat.Coprime.eq_one_of_dvd (hcop.pow_right (b - 3)) h2
    have : 0 < b ^ 3 := by positivity
    omega

end Ceexp.P1
