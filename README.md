# jerk-planner

Real-time minimum-time motion planning for a jerk-limited triple integrator
(bounds on jerk, acceleration and velocity), based on the **phase-space
landing-surface law** of Koh, Aum and Cho (IEEE CCA 1999), with two exact
discrete-time realizations:

- **Method 1 – switching-instant jerk adjustment.** In the one sample where the
  landing surface (or the velocity curve) is crossed, the jerk is found by
  bisection so that the next state lies exactly on the surface. A terminal
  linear zone (`terminal_lambda`) with a Lyapunov-certified region removes
  terminal chattering. It handles online target changes without replanning.
- **Method 2 – integer-sample exact switching.** Phase durations are rounded up
  to whole samples and the limits are scaled so that the distance is met
  exactly. The law then runs on an integer lattice (`A+=A+u`, `V+=V+2A+u`,
  `P+=P+3V+3A+u`) with a square-root-free sign test, and reaches the target
  state exactly at the planned sample (time loss < 7 Δt).

This code accompanies the manuscript *“Exact Discrete-Time Realization of a
Phase-Space Landing-Surface Law for Jerk-Limited Minimum-Time Motion
Planning”* (submitted).

## Install

```bash
python -m pip install -r requirements.txt
```

Python ≥ 3.10, NumPy, SciPy, Matplotlib.

## Quick start

```python
from jerk_planner import Limits, RealTimePlanner
from jerk_planner.integer_planner import plan_integer, simulate_integer

lim = Limits(vmax=2.0, amax=0.8, jmax=0.8)

# Method 1: feedback law, 1 ms sampling, terminal zone, online target change
planner = RealTimePlanner(lim, dt=1e-3, terminal_lambda=40)
r = planner.simulate((0, 0, 0), lambda t: 5.0 if t < 4.2 else 7.0, tol=1e-6)
print(r["arrival_time"], r["final_state"])

# Method 2: integer-sample plan executed on the integer lattice
plan = plan_integer(10.0, 1e-3, 2.0, 0.8, 0.8)
res = simulate_integer(plan)
print(plan.N1, plan.N2, plan.Nc, plan.T, res["final_int"] == (plan.P_target, 0, 0))
```

## Layout

| Path | Content |
|---|---|
| `jerk_planner/landing_surface.py` | Landing surfaces, Eqs. (11)–(13), (19)–(21) of the 1999 paper |
| `jerk_planner/realtime_planner.py` | Feedback law (Steps 1–5) + Method 1 + terminal zone |
| `jerk_planner/integer_planner.py` | Method 2: integer-sample plan, integer lattice, exact sign tests |
| `jerk_planner/analytic.py` | Seven-phase analytical family for general terminal states |
| `jerk_planner/lp_planner.py` | LP-based numerical comparator |
| `tests/run_tests.py` | 24 verification checks (`python tests/run_tests.py`) |
| `paper/make_figures.py` | Reproduces the figures of the manuscript |
| `examples/` | Figure reproduction of the 1999 paper, Colab single-file demos, experiments |
| `docs/` | Korean source manual (`python docs/build_manual.py` after `examples/paper_figures.py`) |

## Reproduce

```bash
python tests/run_tests.py            # all checks should PASS
python paper/make_figures.py         # manuscript figures -> paper/fig/
python examples/integer_planner_demo.py
python examples/target_change_experiment.py   # exact rational arithmetic, ~1 min
```

## References

- K. C. Koh, H. S. Aum, and H. S. Cho, “A minimum-time motion planning method
  based on phase space analysis,” *Proc. IEEE Int. Conf. on Control
  Applications*, pp. 273–278, 1999.

## License

MIT — see [LICENSE](LICENSE).
