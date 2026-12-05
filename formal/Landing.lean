import Mathlib

/- Algebraic certificate candidates for Koh, Aum & Cho (1999).
   Kernel-checked with Lean 4.19.0 / Mathlib v4.19.0 (see axioms_Landing.txt).
   This is not a proof of the entire controller. -/
noncomputable section
namespace Landing
def entry (v a q b : ℝ) : ℝ := v + (a^2-b^2)/(2*q)
def dFirst (v a q b : ℝ) : ℝ :=
  v*(a+b)/q + a^2*(a+b)/(2*q^2) - (a^3+b^3)/(6*q^2)
def dMiddle (v1 q b : ℝ) : ℝ := (v1^2-(b^2/(2*q))^2)/(2*b)
def dLast (q b : ℝ) : ℝ := b^3/(6*q^2)
def saturated (v a q b : ℝ) : ℝ :=
  a^3/(3*q^2) + v*a/q + (entry v a q b)^2/(2*b) +
  b/q*(entry v a q b + 3*b^2/(8*q))
def basic (v a q r : ℝ) : ℝ := v*a/q + a^3/(3*q^2) - r^3/q^2

theorem coefficient : (1/3 : ℝ) - 1/8 + 1/6 = 3/8 := by norm_num

theorem saturated_identity (v a q b : ℝ) (hq : q ≠ 0) (hb : b ≠ 0) :
    dFirst v a q b + dMiddle (entry v a q b) q b + dLast q b = saturated v a q b := by
  unfold dFirst dMiddle dLast saturated entry
  field_simp [hq, hb] <;> ring

theorem basic_identity (v a q r : ℝ) (hq : q ≠ 0)
    (hr : r^2 = q*v + a^2/2) :
    v*(a-r)/q + a^2*(a-r)/(2*q^2) - (a^3-r^3)/(6*q^2) - r^3/(6*q^2) = basic v a q r := by
  unfold basic
  calc
    _ = v*a/q + a^3/(3*q^2) - r*(q*v+a^2/2)/q^2 := by
      field_simp [hq] <;> ring
    _ = _ := by rw [← hr]; ring

theorem saturation_join (a q b : ℝ) (hq : q ≠ 0) (hb : b ≠ 0) :
    saturated ((b^2-a^2/2)/q) a q b = basic ((b^2-a^2/2)/q) a q (-b) := by
  unfold saturated basic entry
  field_simp [hq, hb] <;> ring

structure State where
  p : ℝ
  v : ℝ
  a : ℝ

def step (x : State) (j t : ℝ) : State :=
  ⟨x.p + x.v*t + x.a*t^2/2 + j*t^3/6,
   x.v + x.a*t + j*t^2/2, x.a + j*t⟩

theorem step_comp (x : State) (j h k : ℝ) :
    step (step x j h) j k = step x j (h+k) := by
  cases x
  simp only [step, State.mk.injEq]
  constructor
  · ring
  · constructor <;> ring

theorem final_arc (p a q : ℝ) (hq : q ≠ 0) :
    step ⟨p, a^2/(2*q), a⟩ q (-a/q) = ⟨p-a^3/(6*q^2), 0, 0⟩ := by
  simp only [step, State.mk.injEq]
  constructor
  · field_simp [hq] <;> ring
  · constructor <;> field_simp [hq] <;> ring

#print axioms coefficient
#print axioms saturated_identity
#print axioms basic_identity
#print axioms saturation_join
#print axioms step_comp
#print axioms final_arc
end Landing
end
