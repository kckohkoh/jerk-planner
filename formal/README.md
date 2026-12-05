# Lean verification of the landing-surface tutorial

Companion files for *From Integration to Optimal Control: A Tutorial on Analytical Landing
Surfaces for Jerk-Limited Motion* (K. C. Koh and K. W. Ko).

**Status: kernel-checked.** All 37 theorems compile with Lean 4.19.0 and Mathlib v4.19.0.
Every theorem depends only on the standard axioms `propext`, `Classical.choice` and `Quot.sound`;
no `sorryAx` appears. The `#print axioms` output is in `axioms_Landing.txt` and `axioms_LandingExt.txt`.

| File | Content |
|---|---|
| `Landing.lean` | The six candidate algebraic certificates from tutorial v6. The proofs were unchanged; the only fix was `noncomputable section`, required because the definitions use real division. |
| `LandingExt.lean` | 31 further theorems, listed below. |
| `check_algebra.py`, `results.txt` | Earlier SymPy check of six identity groups. |

`LandingExt.lean` covers:

- the exact constant-jerk flow, (4)–(6) and (52)–(53), and its composition;
- the switching acceleration (13) and the nonnegative durations (14);
- the unsaturated tail: two exact arcs end at rest at p + D₀, (18);
- the saturated tail: three exact arcs end at rest at p + D_A, (32);
- the coefficient 3/8 (31), plateau positivity (30) and the time-domain sum (34)–(35);
- the junction D₀ = D_A at r = A;
- the separation curve (36) and both one-sided limits, and odd symmetry;
- the worked example of §V-D;
- the derivatives (45)–(46) as `HasDerivAt`, with their sign conditions;
- the tangency identity behind (44);
- exercises 1, 3 and 5, and time scaling (§VIII-D);
- the comparison lemmas used in the proofs of Lemma 5 and Theorem 2: forward/backward integration, convex chord bound and strict integral comparison.

**Not mechanised:** the hybrid event semantics of the feedback law (41), Lemmas 2 and 4 along closed-loop
trajectories, and therefore Theorems 1–3 as global statements. Those proofs use the lemmas above, but
their closed-loop arguments remain pen-and-paper.

Reproduce:

```
lake exe cache get
lake build
lake env lean LandingExt.lean   # prints the axiom list
```
