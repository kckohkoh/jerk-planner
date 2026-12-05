import Mathlib

/-!
# Extended formal checks for
"From Integration to Optimal Control: A Tutorial on Analytical Landing Surfaces
for Jerk-Limited Motion" (Koh & Ko, v6 draft)

What is mechanised here (all kernel-checked, see `#print axioms` at the end):

* §II-C / §VIII-B  exact constant-jerk flow: `step` satisfies ṗ = v, v̇ = a, ȧ = j,
  and composes as a flow (eqs. (4)–(6), (52)–(53)).
* §III  switching acceleration (13), nonnegative durations (14), and the unsaturated
  tail: two exact arcs from (p,v,a) end at (p + D₀, 0, 0) with D₀ of (18).
* §IV   saturated tail: three exact arcs end at (p + D_A, 0, 0) with D_A of (32),
  the 3/8 coefficient (31), plateau positivity (30), time-domain check (34)–(35).
* §V    junction r = A (D₀ = D_A), separation curve (36) and both one-sided values,
  odd symmetry, worked example of §V-D.
* §VII-C derivative formulas (45), (46) as `HasDerivAt` with nonnegativity, and the
  tangency identity behind (44) on the unsaturated first arc.
* Appendix B exercises 1, 3, 5 and §VIII-D time-scaling of the limits.
* Building blocks of the comparison proof of Lemma 5 / Theorem 2 (one-sided
  integration, convex chord bound, strict integral comparison).

What is NOT mechanised: the hybrid event semantics of (41), Lemma 2 (invariance) and
Lemma 4 (arc ordering) along closed-loop trajectories, and hence Theorems 1–3 as
global statements. They would require a formal model of the event-driven closed loop.
-/

namespace LandingExt

open Real

/-! ## Exact constant-jerk flow -/

structure St where
  p : ℝ
  v : ℝ
  a : ℝ

noncomputable def step (x : St) (j t : ℝ) : St :=
  ⟨x.p + x.v * t + x.a * t ^ 2 / 2 + j * t ^ 3 / 6, x.v + x.a * t + j * t ^ 2 / 2, x.a + j * t⟩

/-- (52)–(53): the polynomial map is the exact flow of ṗ = v, v̇ = a, ȧ = j. -/
theorem step_hasDeriv (x : St) (j t : ℝ) :
    HasDerivAt (fun s => (step x j s).p) (step x j t).v t ∧
    HasDerivAt (fun s => (step x j s).v) (step x j t).a t ∧
    HasDerivAt (fun s => (step x j s).a) j t := by
  refine ⟨?_, ?_, ?_⟩
  · have h := ((((hasDerivAt_id t).const_mul x.v).const_add x.p).add
      (((hasDerivAt_pow 2 t).const_mul x.a).div_const 2)).add
      (((hasDerivAt_pow 3 t).const_mul j).div_const 6)
    convert h using 1
    all_goals first | (simp [step]; done) | (simp [step]; ring)
  · have h := (((hasDerivAt_id t).const_mul x.a).const_add x.v).add
      (((hasDerivAt_pow 2 t).const_mul j).div_const 2)
    convert h using 1
    all_goals first | (simp [step]; done) | (simp [step]; ring)
  · have h := ((hasDerivAt_id t).const_mul j).const_add x.a
    convert h using 1
    all_goals first | (simp [step]; done) | (simp [step]; ring)

theorem step_zero (x : St) (j : ℝ) : step x j 0 = x := by
  cases x; simp [step]

theorem step_comp (x : St) (j h k : ℝ) : step (step x j h) j k = step x j (h + k) := by
  cases x; simp only [step, St.mk.injEq]; refine ⟨by ring, by ring, by ring⟩

/-! ## §III  Unsaturated landing -/

/-- (11)–(13): equating the two junction velocities gives α² = q v + a²/2. -/
theorem switch_sq (v a q α : ℝ) (hq : q ≠ 0)
    (h : v + (a ^ 2 - α ^ 2) / (2 * q) = α ^ 2 / (2 * q)) : α ^ 2 = q * v + a ^ 2 / 2 := by
  field_simp at h; linarith

/-- Stopping displacement (18) with the signed reference jerk `q` (q² = J²). -/
noncomputable def D0 (v a q α : ℝ) : ℝ := a ^ 3 / (3 * q ^ 2) + v * a / q - α ^ 3 / q ^ 2

/-- Lemma 1 (unsaturated part): the two arcs (−q for (a−α)/q, then +q for −α/q)
    bring (p, v, a) exactly to rest at p + D₀. -/
theorem unsat_tail (p v a q α : ℝ) (hq : q ≠ 0) (hα : α ^ 2 = q * v + a ^ 2 / 2) :
    step (step ⟨p, v, a⟩ (-q) ((a - α) / q)) q (-α / q) = ⟨p + D0 v a q α, 0, 0⟩ := by
  simp only [step, D0, St.mk.injEq]
  refine ⟨?_, ?_, ?_⟩
  · field_simp
    have : v = (α ^ 2 - a ^ 2 / 2) / q := by field_simp; linarith
    subst this; field_simp; ring
  · field_simp
    have : v = (α ^ 2 - a ^ 2 / 2) / q := by field_simp; linarith
    subst this; field_simp; ring
  · field_simp; ring

/-- §III-B: in the positive domain (q = J > 0, C > 0) the radicand is positive and
    a + r ≥ 0, so both durations (14) are nonnegative. -/
theorem unsat_durations (v a J : ℝ) (hJ : 0 < J) (hC : 0 < v + a * |a| / (2 * J)) :
    0 < J * v + a ^ 2 / 2 ∧ 0 ≤ a + √(J * v + a ^ 2 / 2) ∧
      0 ≤ (a + √(J * v + a ^ 2 / 2)) / J ∧ 0 ≤ √(J * v + a ^ 2 / 2) / J := by
  have hrad : 0 < J * v + a ^ 2 / 2 := by
    rcases le_or_lt 0 a with ha | ha
    · rw [abs_of_nonneg ha] at hC
      have : 0 < J * v + a * a / 2 := by
        have := mul_pos hJ hC; field_simp at this ⊢; nlinarith
      nlinarith
    · rw [abs_of_neg ha] at hC
      have : a * a / (2 * J) < v := by
        have : a * -a / (2 * J) = -(a * a / (2 * J)) := by ring
        linarith
      have : a * a / 2 < J * v := by
        rw [div_lt_iff₀ (by positivity)] at this; nlinarith
      nlinarith [sq_nonneg a]
  have hr0 := Real.sqrt_nonneg (J * v + a ^ 2 / 2)
  have hsum : 0 ≤ a + √(J * v + a ^ 2 / 2) := by
    rcases le_or_lt 0 a with ha | ha
    · linarith
    · rw [abs_of_neg ha] at hC
      have hv : a * a / (2 * J) < v := by
        have : a * -a / (2 * J) = -(a * a / (2 * J)) := by ring
        linarith
      have hav : a ^ 2 < J * v + a ^ 2 / 2 := by
        rw [div_lt_iff₀ (by positivity)] at hv; nlinarith
      have : √(a ^ 2) < √(J * v + a ^ 2 / 2) := Real.sqrt_lt_sqrt (sq_nonneg a) hav
      rw [Real.sqrt_sq_eq_abs, abs_of_neg ha] at this
      linarith
  exact ⟨hrad, hsum, div_nonneg hsum hJ.le, div_nonneg hr0 hJ.le⟩

/-! ## §IV  Saturated landing -/

noncomputable def w1 (v a q b : ℝ) : ℝ := v + (a ^ 2 - b ^ 2) / (2 * q)
noncomputable def w2 (q b : ℝ) : ℝ := b ^ 2 / (2 * q)

/-- (32) with b/q written for A/J (equal because b = sA, q = sJ). -/
noncomputable def DA (v a q b : ℝ) : ℝ :=
  a ^ 3 / (3 * q ^ 2) + v * a / q + w1 v a q b ^ 2 / (2 * b) +
    b / q * (w1 v a q b + 3 * b ^ 2 / (8 * q))

/-- (31): the coefficient of b³/J². -/
theorem coeff_3_8 : (1 / 3 : ℝ) - 1 / 8 + 1 / 6 = 3 / 8 := by norm_num

/-- (30): q (w₁ − w₂) = q v + a²/2 − b². -/
theorem plateau_identity (v a q b : ℝ) (hq : q ≠ 0) :
    q * (w1 v a q b - w2 q b) = q * v + a ^ 2 / 2 - b ^ 2 := by
  unfold w1 w2; field_simp; ring

/-- (30): the plateau duration is positive exactly when r² > A² (positive domain). -/
theorem plateau_pos (v a J A : ℝ) (hJ : 0 < J) (hA : 0 < A) (hsat : A ^ 2 < J * v + a ^ 2 / 2) :
    0 < (w1 v a J A - w2 J A) / A := by
  apply div_pos _ hA
  have h := plateau_identity v a J A hJ.ne'
  have : 0 < J * (w1 v a J A - w2 J A) := by linarith
  exact pos_of_mul_pos_right this hJ.le

/-- Lemma 1 (saturated part): −q for (a+b)/q, 0 for (w₁−w₂)/b, +q for b/q end at
    (p + D_A, 0, 0). -/
theorem sat_tail (p v a q b : ℝ) (hq : q ≠ 0) (hb : b ≠ 0) :
    step (step (step ⟨p, v, a⟩ (-q) ((a + b) / q)) 0 ((w1 v a q b - w2 q b) / b)) q (b / q)
      = ⟨p + DA v a q b, 0, 0⟩ := by
  simp only [step, DA, w1, w2, St.mk.injEq]
  refine ⟨?_, ?_, ?_⟩ <;> · field_simp; ring

/-- (34)–(35): the time-domain sum of the three arc displacements equals D_A. -/
theorem sat_time_domain (v a q b : ℝ) (hq : q ≠ 0) (hb : b ≠ 0) :
    let t1 := (a + b) / q; let t2 := (w1 v a q b - w2 q b) / b; let t3 := b / q
    (v * t1 + a * t1 ^ 2 / 2 - q * t1 ^ 3 / 6) + (w1 v a q b + w2 q b) * t2 / 2 +
      (w2 q b * t3 - b * t3 ^ 2 / 2 + q * t3 ^ 3 / 6) = DA v a q b := by
  simp only [DA, w1, w2]; field_simp; ring

/-! ## §V  Joining and boundaries -/

/-- §V-A: at r = A (α = −b) the two formulas coincide. -/
theorem junction (a q b : ℝ) (hq : q ≠ 0) (hb : b ≠ 0) :
    DA ((b ^ 2 - a ^ 2 / 2) / q) a q b = D0 ((b ^ 2 - a ^ 2 / 2) / q) a q (-b) := by
  simp only [DA, D0, w1]; field_simp; ring

/-- (36): on the separation curve (a > 0, v = −a²/(2J)) one arc −J of length a/J lands. -/
theorem separation_arc (p a J : ℝ) (hJ : J ≠ 0) :
    step ⟨p, -(a ^ 2 / (2 * J)), a⟩ (-J) (a / J) = ⟨p - a ^ 3 / (6 * J ^ 2), 0, 0⟩ := by
  simp only [step, St.mk.injEq]; refine ⟨?_, ?_, ?_⟩ <;> · field_simp; ring

/-- §V-B: both one-sided values of D₀ on C = 0 (a > 0) equal −a³/(6J²):
    positive domain (q = J, α = 0) and negative domain (q = −J, α = a). -/
theorem separation_limits (a J : ℝ) (hJ : J ≠ 0) :
    D0 (-(a ^ 2 / (2 * J))) a J 0 = -(a ^ 3 / (6 * J ^ 2)) ∧
    D0 (-(a ^ 2 / (2 * J))) a (-J) a = -(a ^ 3 / (6 * J ^ 2)) := by
  constructor <;> · simp only [D0]; field_simp; ring

/-- …and the radicands that define those roots: q v + a²/2 = 0 for q = J and = a² for q = −J. -/
theorem separation_roots (a J : ℝ) (hJ : J ≠ 0) :
    J * (-(a ^ 2 / (2 * J))) + a ^ 2 / 2 = 0 ∧ (-J) * (-(a ^ 2 / (2 * J))) + a ^ 2 / 2 = a ^ 2 := by
  constructor <;> · field_simp; ring

/-- §V-C: odd symmetry D(−v,−a) = −D(v,a) for both formulas. -/
theorem odd_symmetry (v a q α b : ℝ) :
    D0 (-v) (-a) (-q) (-α) = -D0 v a q α ∧ DA (-v) (-a) (-q) (-b) = -DA v a q b := by
  constructor
  · simp only [D0]; ring
  · simp only [DA, w1, w2]; ring

/-- §V-D worked example: p_t = 10, v = 2, a = 0, J = 2. Unsaturated: α = −2, D₀ = 2.
    With A = 1: w₁ = 7/4, w₂ = 1/4, durations (1/2, 3/2, 1/2), pieces 23/24, 3/2, 1/24. -/
theorem worked_example :
    (-2 : ℝ) ^ 2 = 2 * 2 + 0 ^ 2 / 2 ∧ D0 2 0 2 (-2) = 2 ∧
    w1 2 0 2 1 = 7 / 4 ∧ w2 2 1 = 1 / 4 ∧
    ((0 : ℝ) + 1) / 2 = 1 / 2 ∧ (w1 2 0 2 1 - w2 2 1) / 1 = 3 / 2 ∧
    (2 * (1 / 2) + 0 * (1 / 2) ^ 2 / 2 - 2 * (1 / 2) ^ 3 / 6 : ℝ) = 23 / 24 ∧
    (w1 2 0 2 1 + w2 2 1) * (3 / 2) / 2 = 3 / 2 ∧
    (w2 2 1 * (1 / 2) - 1 * (1 / 2) ^ 2 / 2 + 2 * (1 / 2) ^ 3 / 6 : ℝ) = 1 / 24 ∧
    DA 2 0 2 1 = 5 / 2 := by
  simp only [D0, DA, w1, w2]; norm_num

/-! ## §VII-C  Derivatives and the tangency identity -/

/-- (45): ∂D₀/∂a = (a + r)(a + 2r)/(2J²) ≥ 0 in the positive domain, r = √(Jv + a²/2). -/
theorem dD0_da (v a J : ℝ) (hJ : 0 < J) (hrad : 0 < J * v + a ^ 2 / 2) :
    HasDerivAt (fun x => x ^ 3 / (3 * J ^ 2) + v * x / J + (√(J * v + x ^ 2 / 2)) ^ 3 / J ^ 2)
      ((a + √(J * v + a ^ 2 / 2)) * (a + 2 * √(J * v + a ^ 2 / 2)) / (2 * J ^ 2)) a := by
  set r := √(J * v + a ^ 2 / 2) with hr
  have hr0 : 0 < r := Real.sqrt_pos.mpr hrad
  have hrr : r ^ 2 = J * v + a ^ 2 / 2 := Real.sq_sqrt hrad.le
  have hin : HasDerivAt (fun x => J * v + x ^ 2 / 2) a a := by
    have := ((hasDerivAt_pow 2 a).div_const 2).const_add (J * v)
    convert this using 1; ring
  have hs : HasDerivAt (fun x => √(J * v + x ^ 2 / 2)) (a / (2 * r)) a := by
    have := hin.sqrt hrad.ne'
    convert this using 1
  have h := ((((hasDerivAt_pow 3 a).div_const (3 * J ^ 2)).add
    (((hasDerivAt_id a).const_mul v).div_const J)).add ((hs.pow 3).div_const (J ^ 2)))
  convert h using 1
  · simp only [id, Nat.cast_ofNat]
    rw [← hr]
    have hv : v = (r ^ 2 - a ^ 2 / 2) / J := by field_simp; linarith
    rw [hv]
    field_simp
    ring

theorem dD0_da_nonneg (v a J : ℝ) (hJ : 0 < J) (hC : 0 < v + a * |a| / (2 * J)) :
    0 ≤ (a + √(J * v + a ^ 2 / 2)) * (a + 2 * √(J * v + a ^ 2 / 2)) / (2 * J ^ 2) := by
  obtain ⟨_, h1, _, _⟩ := unsat_durations v a J hJ hC
  have h2 : 0 ≤ a + 2 * √(J * v + a ^ 2 / 2) := by
    have := Real.sqrt_nonneg (J * v + a ^ 2 / 2); linarith
  positivity

/-- (46): ∂D_A/∂a = (a + A) w₁/(A J) + (a + A)²/(2J²) in the positive domain. -/
theorem dDA_da (v a J A : ℝ) (hJ : J ≠ 0) (hA : A ≠ 0) :
    HasDerivAt (fun x => DA v x J A)
      ((a + A) * w1 v a J A / (A * J) + (a + A) ^ 2 / (2 * J ^ 2)) a := by
  have hw : HasDerivAt (fun x => w1 v x J A) (a / J) a := by
    unfold w1
    have := (((hasDerivAt_pow 2 a).sub_const (A ^ 2)).div_const (2 * J)).const_add v
    convert this using 1; field_simp; ring
  have h := ((((hasDerivAt_pow 3 a).div_const (3 * J ^ 2)).add
    (((hasDerivAt_id a).const_mul v).div_const J)).add ((hw.pow 2).div_const (2 * A))).add
    ((hw.add_const (3 * A ^ 2 / (8 * J))).const_mul (A / J))
  convert h using 1
  · simp only [w1, id, Nat.cast_ofNat]; field_simp; ring

theorem dDA_da_nonneg (v a J A : ℝ) (hJ : 0 < J) (hA : 0 < A) (ha : -A ≤ a)
    (hw : 0 < w1 v a J A) : 0 ≤ (a + A) * w1 v a J A / (A * J) + (a + A) ^ 2 / (2 * J ^ 2) := by
  have : 0 ≤ a + A := by linarith
  positivity

/-- Tangency identity behind (44) on the unsaturated first arc (C > 0, j_L = −J):
    a·∂D₀/∂v + j_L·∂D₀/∂a = −v, using ∂r/∂v = J/(2r). -/
theorem tangency_unsat (v a J r : ℝ) (hJ : J ≠ 0) (hr : r ≠ 0) (hrr : r ^ 2 = J * v + a ^ 2 / 2) :
    a * (a / J + 3 * r ^ 2 * (J / (2 * r)) / J ^ 2) +
      (-J) * ((a + r) * (a + 2 * r) / (2 * J ^ 2)) = -v := by
  have key : a * (a / J + 3 * r ^ 2 * (J / (2 * r)) / J ^ 2) +
      (-J) * ((a + r) * (a + 2 * r) / (2 * J ^ 2)) = (a ^ 2 - 2 * r ^ 2) / (2 * J) := by
    field_simp; ring
  rw [key, hrr]; field_simp; ring

/-! ## Appendix B and §VIII-D -/

/-- Exercise 1: J = 2, a = 1: v = −1/4 on the landing curve and D = −1/24. -/
theorem exercise1 : -((1 : ℝ) * |1| / (2 * 2)) = -1 / 4 ∧ -((1 : ℝ) ^ 3 / (6 * 2 ^ 2)) = -1 / 24 := by
  norm_num

/-- Exercise 3: +J for t, −J for 2t, +J for t from rest gives d = 2Jt³ and rest again. -/
theorem exercise3 (J t : ℝ) :
    step (step (step ⟨0, 0, 0⟩ J t) (-J) (2 * t)) J t = ⟨2 * J * t ^ 3, 0, 0⟩ := by
  simp only [step, St.mk.injEq]; refine ⟨by ring, by ring, by ring⟩

/-- Exercise 5: γ = 3/5 scales jerk by γ³ = 27/125. -/
theorem exercise5 : ((3 : ℝ) / 5) ^ 3 = 27 / 125 := by norm_num

/-- §VIII-D: p_sync(t) = p(γ t) scales v, a, j by γ, γ², γ³; with 0 < γ ≤ 1 limits are kept. -/
theorem time_scaling (γ x L : ℝ) (hγ0 : 0 ≤ γ) (hγ1 : γ ≤ 1) (hx : |x| ≤ L) (n : ℕ) :
    |γ ^ n * x| ≤ L := by
  rw [abs_mul, abs_of_nonneg (pow_nonneg hγ0 n)]
  calc γ ^ n * |x| ≤ 1 * |x| := by
        apply mul_le_mul_of_nonneg_right (pow_le_one₀ hγ0 hγ1) (abs_nonneg x)
    _ ≤ L := by simpa using hx

theorem chain_rule_scaling (f : ℝ → ℝ) (f' γ t : ℝ) (hf : HasDerivAt f f' (γ * t)) :
    HasDerivAt (fun s => f (γ * s)) (γ * f') t := by
  have := hf.comp t ((hasDerivAt_id t).const_mul γ)
  simpa [mul_comm] using this

/-! ## Building blocks of the comparison proof (Lemma 5, Theorem 2) -/

/-- Forward integration: w(t₀) ≤ 0 and w' ≤ 0 on [t₀, t₁] ⇒ w ≤ 0 there. -/
theorem forward_nonpos (w w' : ℝ → ℝ) (t₀ t₁ : ℝ)
    (hd : ∀ t ∈ Set.Icc t₀ t₁, HasDerivAt w (w' t) t) (hneg : ∀ t ∈ Set.Icc t₀ t₁, w' t ≤ 0)
    (h0 : w t₀ ≤ 0) : ∀ t ∈ Set.Icc t₀ t₁, w t ≤ 0 := by
  intro t ht
  have hanti : AntitoneOn w (Set.Icc t₀ t₁) := by
    apply antitoneOn_of_deriv_nonpos (convex_Icc t₀ t₁)
    · exact fun x hx => (hd x hx).continuousAt.continuousWithinAt
    · intro x hx; exact (hd x (interior_subset hx)).differentiableAt.differentiableWithinAt
    · intro x hx; rw [(hd x (interior_subset hx)).deriv]; exact hneg x (interior_subset hx)
  exact le_trans (hanti ⟨le_rfl, ht.1.trans ht.2⟩ ht ht.1) h0

/-- Backward integration: w(t₁) ≤ 0 and w' ≥ 0 on [t₀, t₁] ⇒ w ≤ 0 there. -/
theorem backward_nonpos (w w' : ℝ → ℝ) (t₀ t₁ : ℝ)
    (hd : ∀ t ∈ Set.Icc t₀ t₁, HasDerivAt w (w' t) t) (hpos : ∀ t ∈ Set.Icc t₀ t₁, 0 ≤ w' t)
    (h1 : w t₁ ≤ 0) : ∀ t ∈ Set.Icc t₀ t₁, w t ≤ 0 := by
  intro t ht
  have hmono : MonotoneOn w (Set.Icc t₀ t₁) := by
    apply monotoneOn_of_deriv_nonneg (convex_Icc t₀ t₁)
    · exact fun x hx => (hd x hx).continuousAt.continuousWithinAt
    · intro x hx; exact (hd x (interior_subset hx)).differentiableAt.differentiableWithinAt
    · intro x hx; rw [(hd x (interior_subset hx)).deriv]; exact hpos x (interior_subset hx)
  exact le_trans (hmono ht ⟨ht.1.trans ht.2, le_rfl⟩ ht.2) h1

/-- Convex segment (the −J arcs): a convex w with nonpositive endpoint values is nonpositive. -/
theorem convex_nonpos (w : ℝ → ℝ) (t₀ t₁ : ℝ) (hc : ConvexOn ℝ (Set.Icc t₀ t₁) w)
    (h0 : w t₀ ≤ 0) (h1 : w t₁ ≤ 0) : ∀ t ∈ Set.Icc t₀ t₁, w t ≤ 0 := by
  intro t ht
  have := hc.le_max_of_mem_Icc (Set.left_mem_Icc.mpr (ht.1.trans ht.2))
    (Set.right_mem_Icc.mpr (ht.1.trans ht.2)) ht
  exact le_trans this (max_le h0 h1)

/-- Final step of Theorem 2: a velocity that is nowhere larger and somewhere strictly
    smaller travels strictly less distance. -/
theorem strict_displacement (v u : ℝ → ℝ) (T : ℝ) (hT : 0 < T)
    (hv : ContinuousOn v (Set.Icc 0 T)) (hu : ContinuousOn u (Set.Icc 0 T))
    (hle : ∀ t ∈ Set.Icc 0 T, u t ≤ v t) (hlt : ∃ t ∈ Set.Icc 0 T, u t < v t) :
    ∫ t in (0)..T, u t < ∫ t in (0)..T, v t := by
  obtain ⟨c, hc, hlt⟩ := hlt
  exact intervalIntegral.integral_lt_integral_of_continuousOn_of_le_of_exists_lt hT hu hv
    (fun t ht => hle t (Set.Ioc_subset_Icc_self ht)) ⟨c, hc, hlt⟩

end LandingExt

#print axioms LandingExt.step_hasDeriv
#print axioms LandingExt.step_zero
#print axioms LandingExt.step_comp
#print axioms LandingExt.switch_sq
#print axioms LandingExt.unsat_tail
#print axioms LandingExt.unsat_durations
#print axioms LandingExt.coeff_3_8
#print axioms LandingExt.plateau_identity
#print axioms LandingExt.plateau_pos
#print axioms LandingExt.sat_tail
#print axioms LandingExt.sat_time_domain
#print axioms LandingExt.junction
#print axioms LandingExt.separation_arc
#print axioms LandingExt.separation_limits
#print axioms LandingExt.separation_roots
#print axioms LandingExt.odd_symmetry
#print axioms LandingExt.worked_example
#print axioms LandingExt.dD0_da
#print axioms LandingExt.dD0_da_nonneg
#print axioms LandingExt.dDA_da
#print axioms LandingExt.dDA_da_nonneg
#print axioms LandingExt.tangency_unsat
#print axioms LandingExt.exercise1
#print axioms LandingExt.exercise3
#print axioms LandingExt.exercise5
#print axioms LandingExt.time_scaling
#print axioms LandingExt.chain_rule_scaling
#print axioms LandingExt.forward_nonpos
#print axioms LandingExt.backward_nonpos
#print axioms LandingExt.convex_nonpos
#print axioms LandingExt.strict_displacement
