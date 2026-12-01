"""IJCAS manuscript figures (single-column width 80 mm, 600 dpi)."""
import json
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from jerk_planner import Limits, RealTimePlanner
from jerk_planner.landing_surface import landing_surface
from jerk_planner.integer_planner import plan_integer, simulate_integer

OUT = Path(__file__).resolve().parent / "fig"
OUT.mkdir(exist_ok=True)
plt.rcParams.update({"font.family": "serif", "font.serif": ["Times New Roman", "STIXGeneral"],
                     "mathtext.fontset": "stix", "font.size": 8, "axes.linewidth": 0.6,
                     "lines.linewidth": 1.0, "legend.fontsize": 7, "axes.grid": True,
                     "grid.alpha": 0.25, "grid.linewidth": 0.4, "xtick.major.width": 0.5,
                     "ytick.major.width": 0.5})
W = 3.15  # inch (80 mm)
LIM = Limits(2.0, 0.8, 0.8)
COL = {"p": "#000000", "v": "#1f4e9c", "a": "#c0392b", "j": "#2e8b57"}
LS = {"p": "-", "v": "--", "a": "-.", "j": ":"}
LBL = {"p": "position", "v": "velocity", "a": "acceleration", "j": "jerk"}
res = {}


def save(fig, name):
    fig.savefig(OUT / f"{name}.png", dpi=600, bbox_inches="tight", pad_inches=0.02)
    plt.close(fig)


def pvaj(ax, r, title=None):
    for k in "pvaj":
        if k == "j":
            ax.step(r["t"], r[k], where="post", color=COL[k], ls=LS[k], label=LBL[k])
        else:
            ax.plot(r["t"], r[k], color=COL[k], ls=LS[k], label=LBL[k])
    if title:
        ax.set_title(title, fontsize=8)


# Fig. 1 — landing surface and the three trajectories (Method 1, Δt = 1 ms)
m1 = RealTimePlanner(LIM, dt=1e-3, terminal_lambda=40)
runs = {c: m1.simulate((0, 0, 0), d) for c, d in (("A", 1.0), ("B", 5.0), ("C", 10.0))}
V, A = np.meshgrid(np.linspace(-2, 2, 49), np.linspace(-0.8, 0.8, 33))
Z = np.clip(np.vectorize(lambda v, a: landing_surface(v, a, 0.0, LIM)[0])(V, A), -10, 10)
fig = plt.figure(figsize=(W, 2.6))
ax = fig.add_subplot(111, projection="3d")
ax.plot_wireframe(V, A, Z, rstride=2, cstride=3, color="0.65", lw=0.3)
for c, colr in zip("ABC", ["#1f4e9c", "#c0392b", "#2e8b57"]):
    r = runs[c]
    ax.plot(r["v"], r["a"], np.array(r["p"]) - r["pt"][0], color=colr, lw=1.4, label=f"case {c}")
ax.set_xlabel(r"$v$ [m/s]", labelpad=-4); ax.set_ylabel(r"$a$ [m/s$^2$]", labelpad=-4)
ax.set_zlabel(r"$p-p_t$ [m]", labelpad=-4)
ax.tick_params(pad=-2, labelsize=6.5); ax.view_init(24, -58); ax.legend(loc="upper left", fontsize=6.5, bbox_to_anchor=(0.0, 0.95))
ax.set_box_aspect(None, zoom=0.82)
save(fig, "fig1_surface")

# Fig. 2 — discretization defect: pure bang-bang vs Method 1, 1 m
pure = RealTimePlanner(LIM, dt=1e-3, switch_refine=False).simulate((0, 0, 0), 1.0, tol=1e-6, t_max=4.6)
ref = m1.simulate((0, 0, 0), 1.0, tol=1e-9, t_max=4.6)
refonly = RealTimePlanner(LIM, dt=1e-3).simulate((0, 0, 0), 1.0, tol=1e-9, t_max=4.6)
fig, axs = plt.subplots(2, 1, figsize=(W, 2.5), sharex=True)
for ax, k, yl in [(axs[0], "a", r"$a$ [m/s$^2$]"), (axs[1], "j", r"$j$ [m/s$^3$]")]:
    for r, c, l, lw in [(pure, "#c0392b", "pure bang-bang [1]", 0.6), (refonly, "#e69f00", "switch refinement only", 0.6), (ref, "#1f4e9c", "Method 1 (with terminal zone)", 1.3)]:
        (ax.step if k == "j" else ax.plot)(r["t"], r[k], color=c, label=l, lw=lw,
                                           **({"where": "post"} if k == "j" else {}))
    ax.axvline(3.41995, color="0.3", ls=":", lw=0.8)
    ax.set_ylabel(yl)
axs[0].legend(loc="lower left", fontsize=6); axs[1].set_xlabel("time [s]"); axs[1].set_xlim(2.3, 4.6)
axs[0].annotate(r"$T^*=3.420$ s", xy=(3.42, 0.35), xytext=(3.55, 0.45), fontsize=7,
                arrowprops=dict(arrowstyle="->", lw=0.5))
save(fig, "fig2_defect")
res["fig2"] = {"pure_T": RealTimePlanner(LIM, dt=1e-3, switch_refine=False).simulate((0, 0, 0), 1.0)["arrival_time"],
               "m1_T3": m1.simulate((0, 0, 0), 1.0)["arrival_time"], "m1_T6": m1.simulate((0, 0, 0), 1.0, tol=1e-6)["arrival_time"]}

# Fig. 3 — Method 2 responses (5 m and 10 m, Δt = 1 ms)
fig, axs = plt.subplots(2, 1, figsize=(W, 3.4))
for ax, d in zip(axs, (5.0, 10.0)):
    pl = plan_integer(d, 1e-3, 2.0, 0.8, 0.8)
    r = simulate_integer(pl)
    pvaj(ax, r, rf"$d={d:g}$ m: $(N_1,N_2,N_c)=({pl.N1},{pl.N2},{pl.Nc})$, $T={pl.T:.3f}$ s")
    ax.set_ylabel("p, v, a, j")
axs[0].legend(ncol=4, loc="upper center", bbox_to_anchor=(0.5, 1.42), fontsize=6.5, frameon=False)
axs[1].set_xlabel("time [s]")
fig.tight_layout(h_pad=0.6)
save(fig, "fig3_method2")

# Fig. 4 — terminal behaviour, 10 m, Δt = 7 ms: float bang-bang vs integer lattice
dt = 7e-3
pl = plan_integer(10.0, dt, 2.0, 0.8, 0.8)
ri = simulate_integer(pl)
rf = RealTimePlanner(LIM, dt=dt, switch_refine=False).simulate((0, 0, 0), 10.0, tol=1e-6, t_max=10.5)
fig, axs = plt.subplots(2, 1, figsize=(W, 2.5), sharex=True)
for ax, k, yl in [(axs[0], "a", r"$a$ [m/s$^2$]"), (axs[1], "j", r"$j$ [m/s$^3$]")]:
    tf, yf = np.array(rf["t"]), np.array(rf[k]); ti, yi = np.array(ri["t"]), np.array(ri[k])
    mf, mi = tf > 7.6, ti > 7.6
    kw = {"where": "post"} if k == "j" else {}
    (ax.step if k == "j" else ax.plot)(tf[mf], yf[mf], color="#c0392b", lw=0.7, label="floating-point [1]", **kw)
    (ax.step if k == "j" else ax.plot)(ti[mi], yi[mi], color="#1f4e9c", lw=1.4, label="Method 2", **kw)
    ax.axvline(pl.T, color="0.3", ls=":", lw=0.8); ax.set_ylabel(yl)
axs[0].legend(loc="lower right"); axs[1].set_xlabel("time [s]")
save(fig, "fig4_terminal")

# Fig. 5 — target change 5 -> 7 m at t = 4.2 s (Method 1)
r = m1.simulate((0, 0, 0), lambda t: 5.0 if t < 4.2 else 7.0, hold_after=0.4)
fig, ax = plt.subplots(figsize=(W, 2.1))
pvaj(ax, r)
ax.plot(r["t"], r["pt"], color="0.55", lw=0.7, label=r"target $p_t$")
ax.axvline(4.2, color="0.3", ls=":", lw=0.8)
ax.set_xlabel("time [s]"); ax.set_ylabel("p, v, a, j"); ax.legend(ncol=3, fontsize=6.3, loc="upper left")
save(fig, "fig5_target_change")
res["fig5"] = {"arrival_1e-3": m1.simulate((0,0,0), lambda t: 5.0 if t < 4.2 else 7.0)["arrival_time"], "arrival_1e-6": m1.simulate((0,0,0), lambda t: 5.0 if t < 4.2 else 7.0, tol=1e-6)["arrival_time"]}
(OUT / "fig_results.json").write_text(json.dumps(res, indent=1))
print(res)
