"""정수 격자 + 정수 샘플 + 제곱근 없는 부호 판정 계획기 데모.

    python examples/integer_planner_demo.py      → examples/output/integer_*.png

비교 대상: 같은 논문 규칙을 부동소수점으로 계산한 순수 bang-bang (switch_refine=False).
"""
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from jerk_planner import Limits, RealTimePlanner
from jerk_planner.integer_planner import plan_integer, simulate_integer

VM, AM, JM = 2.0, 0.8, 0.8
OUT = ROOT / "examples" / "output"
OUT.mkdir(parents=True, exist_ok=True)
CASES = [(1.0, 1e-3, "① jerk-limited"), (5.0, 1e-3, "② max acceleration"),
         (10.0, 1e-3, "③ max velocity"), (10.0, 7e-3, "③ max velocity, Δt=7 ms")]


def run_float(d, dt, t_max=12.0):
    return RealTimePlanner(Limits(VM, AM, JM), dt=dt, switch_refine=False).simulate(
        (0, 0, 0), d, tol=1e-6, t_max=t_max)


def main():
    rows, runs = [], []
    for d, dt, label in CASES:
        pl = plan_integer(d, dt, VM, AM, JM)
        ri = simulate_integer(pl)
        rf = run_float(d, dt)
        runs.append((d, dt, label, pl, ri, rf))
        fe = np.array(rf["final_state"]) - np.array([d, 0, 0])
        rows.append((d, dt, label, pl, ri, rf, np.abs(fe).max()))

    print(f"한계 Vm={VM}, Am={AM}, Jm={JM}\n")
    hdr = (f"{'거리':>6} {'Δt':>5} | {'N1,N2,Nc':>15} | {'J′':>8} {'A′':>8} {'V′':>8} | "
           f"{'T*(연속)':>9} {'T(정수)':>8} {'손실':>8} | {'정수 도착':>9} {'최종상태(정수)':>18} | "
           f"{'float 도착':>10} {'float 최종오차':>12} | bits")
    print(hdr)
    for d, dt, label, pl, ri, rf, fe in rows:
        print(f"{d:6g} {dt*1e3:4g}ms | {pl.N1:5d},{pl.N2:4d},{pl.Nc:5d} | {pl.J:8.6f} {pl.A:8.6f} {pl.V:8.6f} | "
              f"{pl.T_opt:9.5f} {pl.T:8.4f} {pl.loss*1e3:6.3f}ms | {ri['arrival_time']!s:>9} "
              f"{str(tuple(x - y for x, y in zip(ri['final_int'], (pl.P_target, 0, 0)))):>18} | "
              f"{rf['arrival_time']!s:>10} {fe:12.2e} | {ri['max_bits']}")

    # 그림 1: 정수 계획기 p, v, a, j (4개 경우)
    n = len(runs)
    fig, axes = plt.subplots(4, n, figsize=(4.3 * n, 9.5), sharex="col")
    lab = [("position [m]", "#1f4e79"), ("velocity [m/s]", "#d9822b"),
           ("acceleration [m/s²]", "#6a3d9a"), ("jerk [m/s³]", "#b0284f")]
    for c, (d, dt, label, pl, ri, rf) in enumerate(runs):
        for r, (key, (yl, col)) in enumerate(zip("pvaj", lab)):
            ax = axes[r, c]
            if key == "j":
                ax.step(ri["t"], ri[key], where="post", color=col, lw=1.4)
            else:
                ax.plot(ri["t"], ri[key], color=col, lw=1.6)
            ax.grid(alpha=.3)
            if c == 0:
                ax.set_ylabel(yl)
        axes[1, c].axhline(VM, ls=":", c="gray"); axes[2, c].axhline(AM, ls=":", c="gray")
        axes[2, c].axhline(-AM, ls=":", c="gray")
        axes[0, c].set_title(f"{d:g} m, Δt={dt*1e3:g} ms  {label[0]}\n"
                             f"N=({pl.N1},{pl.N2},{pl.Nc})  T={pl.T:.4f} s (T*={pl.T_opt:.4f})", fontsize=9)
        axes[3, c].set_xlabel("time [s]")
    fig.suptitle("Integer-lattice planner (exact integer arithmetic, no sqrt)", y=1.0)
    fig.tight_layout(); fig.savefig(OUT / "integer_cases.png", dpi=120); plt.close(fig)

    # 그림 2: 종단부 확대 — 부동소수점 순수 bang-bang vs 정수 격자
    fig, axes = plt.subplots(2, n, figsize=(4.3 * n, 5.2))
    for c, (d, dt, label, pl, ri, rf) in enumerate(runs):
        t0 = pl.T - 0.6
        for r, key, yl in [(0, "a", "acceleration [m/s²]"), (1, "j", "jerk [m/s³]")]:
            ax = axes[r, c]
            tf, yf = np.array(rf["t"]), np.array(rf[key])
            ti, yi = np.array(ri["t"]), np.array(ri[key])
            mf, mi = tf >= t0, ti >= t0
            if key == "j":
                ax.step(tf[mf], yf[mf], where="post", color="#c0392b", lw=1, label="float bang-bang")
                ax.step(ti[mi], yi[mi], where="post", color="#1f4e79", lw=1.8, label="integer lattice")
            else:
                ax.plot(tf[mf], yf[mf], color="#c0392b", lw=1, label="float bang-bang")
                ax.plot(ti[mi], yi[mi], color="#1f4e79", lw=1.8, label="integer lattice")
            ax.axvline(pl.T, ls=":", c="gray"); ax.grid(alpha=.3)
            if c == 0:
                ax.set_ylabel(yl)
        axes[0, c].set_title(f"{d:g} m, Δt={dt*1e3:g} ms — terminal zoom", fontsize=9)
        axes[1, c].set_xlabel("time [s]")
    axes[0, 0].legend(fontsize=8)
    fig.tight_layout(); fig.savefig(OUT / "integer_vs_float_terminal.png", dpi=120); plt.close(fig)
    print("\n그림:", OUT / "integer_cases.png", ",", OUT / "integer_vs_float_terminal.png")


if __name__ == "__main__":
    main()
