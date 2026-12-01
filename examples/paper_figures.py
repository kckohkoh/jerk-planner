"""논문 Fig. 4~9 재현 + 일반화 종단상태 예제 그림 생성.

    python examples/paper_figures.py      → examples/output/*.png, results.json
"""
import json
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from jerk_planner import Limits, RealTimePlanner, sample_segments, solve_seven_phase, solve_short_time
from jerk_planner.landing_surface import landing_surface

OUT = ROOT / "examples" / "output"
OUT.mkdir(parents=True, exist_ok=True)
LIM = Limits(2.0, 0.8, 0.8)                 # 논문 4장 조건
plt.rcParams.update({"font.size": 10, "axes.grid": True, "grid.alpha": 0.25})
STY = {"p": ("position", "-", "#1f4e79"), "v": ("velocity", "--", "#d9822b"),
       "a": ("acceleration", "-.", "#6a3d9a"), "j": ("jerk", ":", "#b0284f")}


def plot_time(r, title, fname, extra=None):
    f, ax = plt.subplots(figsize=(7, 3.6))
    for k, (lbl, ls, c) in STY.items():
        ax.plot(r["t"], r[k], ls, color=c, label=lbl, lw=1.6)
    if extra:
        extra(ax)
    ax.set(xlabel="time [s]", ylabel="m, m/s, m/s², m/s³", title=title)
    ax.legend(loc="best", fontsize=8)
    f.tight_layout(); f.savefig(OUT / fname, dpi=130); plt.close(f)


def main():
    planner = RealTimePlanner(LIM, dt=1e-3)
    results = {}
    runs = {}
    for case, pf, fig in [("A", 1.0, 4), ("B", 5.0, 5), ("C", 10.0, 6)]:
        r = planner.simulate((0, 0, 0), pf, hold_after=0.5)
        runs[case] = r
        plot_time(r, f"Fig.{fig} reproduction — case {case}: p_f = {pf} m", f"fig{fig}_case{case}.png")
        results[f"case{case}"] = {"p_f": pf, "arrival_time": r["arrival_time"],
                                  "max_v": max(map(abs, r["v"])), "max_a": max(map(abs, r["a"]))}

    # Fig.7 위상평면 (v-a)
    f, ax = plt.subplots(figsize=(5.2, 4))
    for case, c in zip("ABC", ["#1f4e79", "#d9822b", "#6a3d9a"]):
        ax.plot(runs[case]["v"], runs[case]["a"], color=c, label=f"case {case}")
    ax.set(xlabel="velocity [m/s]", ylabel="acceleration [m/s²]", title="Fig.7 reproduction — phase plane")
    ax.legend(fontsize=8); f.tight_layout(); f.savefig(OUT / "fig7_phase_plane.png", dpi=130); plt.close(f)

    # Fig.8 3-D 착륙면 + 궤적 (목표 p_t=0 기준으로 상대좌표)
    V, A = np.meshgrid(np.linspace(-2, 2, 61), np.linspace(-0.8, 0.8, 41))
    Z = np.vectorize(lambda v, a: landing_surface(v, a, 0.0, LIM)[0])(V, A)
    Z = np.clip(Z, -12, 12)
    f = plt.figure(figsize=(6.4, 5)); ax = f.add_subplot(111, projection="3d")
    ax.plot_wireframe(V, A, Z, rstride=2, cstride=3, color="#9aa7b4", lw=0.4)
    for case, c in zip("ABC", ["#1f4e79", "#d9822b", "#b0284f"]):
        r = runs[case]; pt = r["pt"][0]
        ax.plot(r["v"], r["a"], np.array(r["p"]) - pt, color=c, lw=2, label=f"case {case}")
    ax.set(xlabel="v", ylabel="a", zlabel="p - p_t", title="Fig.8 reproduction — landing surface")
    ax.view_init(24, -58); ax.legend(fontsize=8)
    f.tight_layout(); f.savefig(OUT / "fig8_landing_surface.png", dpi=130); plt.close(f)

    # Fig.9 이동 목표
    r = planner.simulate((0, 0, 0), lambda t: 5.0 if t < 4.2 else 7.0, hold_after=0.5)
    plot_time(r, "Fig.9 reproduction — target changed 5→7 m at t=4.2 s", "fig9_moving_target.png",
              extra=lambda ax: ax.plot(r["t"], r["pt"], color="gray", lw=0.8, label="target p_t"))
    results["fig9"] = {"arrival_time": r["arrival_time"], "final_state": r["final_state"]}

    # 순수 bang-bang(논문 규칙 그대로) vs 전환 보정 비교
    pure = RealTimePlanner(LIM, dt=1e-3, switch_refine=False)
    results["pure_vs_refined"] = {
        str(pf): {"pure": pure.simulate((0, 0, 0), pf)["arrival_time"],
                  "refined": planner.simulate((0, 0, 0), pf)["arrival_time"]} for pf in (1.0, 5.0, 10.0)}

    # 일반화: 해석적 7구간 (D/E/F) + LP (B/C)
    gen = []
    for name, s, g in [("D", (0, 0, 0), (12, 0, 0)), ("E", (0, .5, .2), (12, 1, -.15)),
                       ("F", (0, -.4, -.2), (14, .5, .2))]:
        z = solve_seven_phase(s, g, LIM)
        tr = sample_segments(s, z["segments"])
        plot_time(tr, f"Analytic seven-phase — case {name}: {s} → {g}", f"analytic_{name}.png")
        gen.append({"case": name, "initial": s, "target": g, "T": z["time"], "error": z["error"],
                    "jerks": [x.jerk for x in z["segments"]],
                    "durations": [x.duration for x in z["segments"]]})
    for name, s, g in [("B", (0, .5, .2), (5, 1, -.15)), ("C", (0, -.4, -.2), (3, .5, .2))]:
        z = solve_short_time(s, g, LIM)
        h = z["T"] / z["n"]
        from jerk_planner import Segment
        tr = sample_segments(s, [Segment(j, h) for j in z["jerks"]], n_each=8)
        plot_time(tr, f"LP fallback — case {name}: {s} → {g}", f"lp_{name}.png")
        gen.append({"case": name, "initial": s, "target": g, "T": z["T"], "error": z["error"],
                    "max_v": z["max_v"], "max_a": z["max_a"]})
    results["generalized"] = gen
    (OUT / "results.json").write_text(json.dumps(results, indent=2, ensure_ascii=False), encoding="utf-8")
    print(json.dumps(results, indent=1, ensure_ascii=False))


if __name__ == "__main__":
    main()
