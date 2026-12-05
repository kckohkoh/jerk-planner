# Landing surface algebra checks — tutorial companion

Source: K. C. Koh, H. S. Aum and H. S. Cho, IEEE CCA 1999, Eqs. (12)–(13), (20)–(21).

`check_algebra.py` was run with SymPy; `results.txt` records the six exact zero-residual identity groups. This is a symbolic algebra check, not an independent formal proof of convergence or optimality. The candidate `Landing.lean` has no `sorry` placeholders but has **not yet been compiled**. The environment lacked Lean and network access to install it. Do not claim Lean certification before a successful build and axiom audit.

To reproduce locally with Python/SymPy: `python -m pip install sympy` then `python check_algebra.py`.

With elan and Lean installed, enter this directory and run `lake update`, `lake exe cache get`, `lake build`, `lake env lean Landing.lean`. The final command prints axioms for all six theorems. Review the actual build log. The signed parameters q and b correspond to j_m* and a_m*; the algebraic statements use q² and b² and assume nonzero denominators. The physical branch conditions, feasibility, landing invariance, global finite-time convergence and minimum-time comparison are not mechanized here.
