"""검증 스크립트 (pytest 불필요):  python tests/run_tests.py

1) 착륙면 식 (12),(20) ↔ 정확 적분 (기계정밀도 일치)
2) 실시간 계획기 도착시간 ↔ 해석해 최소시간 (논문 3가지 경우)
3) 실시간 계획기 제약 준수 (|v|≤V_m, |a|≤A_m, |j|≤J_m)
4) 해석적 7구간 해 ↔ 원본 매뉴스크립트 표 (D/E/F)
5) LP 대비해 ↔ 원본 표 (B/C)
"""
import random
import sys
from math import sqrt
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from jerk_planner import Limits, RealTimePlanner, propagate, solve_seven_phase, solve_short_time
from jerk_planner.landing_surface import (landing_domain_jerk, is_acceleration_saturated,
                                          phi_saturated, phi_unsaturated, switching_acceleration)
from jerk_planner.kinematics import sgn

LIM = Limits(2.0, 0.8, 0.8)
failures = []


def check(name, cond, detail=""):
    print(("PASS " if cond else "FAIL ") + name + (f"  [{detail}]" if detail else ""))
    if not cond:
        failures.append(name)


def exact_landing(v, a, pt, lim):
    """착륙면 정의를 그대로 적분: 해당 bang-bang 경로로 (0,0,pt) 에 착륙하는 출발 위치."""
    js = landing_domain_jerk(v, a, lim.jmax)
    s = sgn(js)
    st = (0.0, v, a)
    if not is_acceleration_saturated(v, a, js, lim.amax):
        a1 = switching_acceleration(v, a, js)
        st = propagate(st, -js, (a - a1) / (s * lim.jmax))
        st = propagate(st, js, -a1 / (s * lim.jmax))
    else:
        b = -s * lim.amax
        st = propagate(st, -js, (a - b) / (s * lim.jmax))
        st = propagate(st, 0.0, (b * b / (2 * js) - st[1]) / b)
        st = propagate(st, js, -b / js)
    return pt - st[0], st


# 1) 착륙면 식 검증
random.seed(1)
worst_u = worst_s = 0.0
for _ in range(2000):
    v, a = random.uniform(-2, 2), random.uniform(-0.8, 0.8)
    js = landing_domain_jerk(v, a, LIM.jmax)
    ref, st = exact_landing(v, a, 3.0, LIM)
    if is_acceleration_saturated(v, a, js, LIM.amax):
        worst_s = max(worst_s, abs(ref - phi_saturated(v, a, 3.0, js, LIM.amax)))
    else:
        worst_u = max(worst_u, abs(ref - phi_unsaturated(v, a, 3.0, js)))
check("Eq.(12)-(13) 무포화 착륙면 = 정확 적분", worst_u < 1e-9, f"max err {worst_u:.2e}")
check("Eq.(20)-(21) 포화 착륙면 = 정확 적분", worst_s < 1e-9, f"max err {worst_s:.2e}")

# 2), 3) 실시간 계획기
t1 = (1.0 / (2 * LIM.jmax)) ** (1 / 3)
tau = (-3 + sqrt(9 + 4 * (5 / 0.8 - 2))) / 2
expected = {1.0: 4 * t1, 5.0: 4 + 2 * tau, 10.0: 8.5}
planner = RealTimePlanner(LIM, dt=1e-3)
for pf, T_ref in expected.items():
    r = planner.simulate((0, 0, 0), pf)
    T = r["arrival_time"]
    check(f"실시간 계획기 p_f={pf}: 도착시간 ≈ 해석해 {T_ref:.4f}s",
          T is not None and abs(T - T_ref) < 5e-3, f"T={T}")
    vmax, amax = max(map(abs, r["v"])), max(map(abs, r["a"]))
    jmax = max(map(abs, r["j"]))
    check(f"실시간 계획기 p_f={pf}: 제약 준수", vmax <= LIM.vmax + 1e-9 and amax <= LIM.amax + 1e-9
          and jmax <= LIM.jmax + 1e-9, f"|v|={vmax:.6f} |a|={amax:.6f} |j|={jmax:.6f}")

r = planner.simulate((0, 0, 0), lambda t: 5.0 if t < 4.2 else 7.0)
check("Fig.9 이동 목표(5→7m) 도착", r["arrival_time"] is not None and abs(r["final_state"][0] - 7) < 1e-3,
      f"T={r['arrival_time']}")

# 비영 초기조건: 7구간 해석해(목표 v=a=0)와 비교 — 속도 포화가 일어나는 경우
for init, pt in [((0, 0.5, 0.3), 9.0), ((0, -1.5, -0.6), 9.0)]:
    ref = solve_seven_phase(init, (pt, 0, 0), LIM)
    r = planner.simulate(init, pt)
    check(f"비영 초기상태 {init}→{pt}: 실시간 ≈ 7구간 해석해",
          ref is not None and r["arrival_time"] is not None and abs(r["arrival_time"] - ref["time"]) < 5e-3,
          f"RT={r['arrival_time']}, analytic={ref and round(ref['time'], 4)}")

# 4) 해석적 7구간 — 원본 표 값
table = [((0, 0, 0), (12, 0, 0), 9.500000), ((0, .5, .2), (12, 1, -.15), 7.398662),
         ((0, -.4, -.2), (14, .5, .2), 11.043620)]
for s, g, T_ref in table:
    z = solve_seven_phase(s, g, LIM)
    check(f"7구간 해석해 {s}→{g}: T={T_ref}", z is not None and abs(z["time"] - T_ref) < 1e-5
          and z["error"] < 1e-9, f"T={z and z['time']:.6f}")

# 5) LP — 원본 표 값
for s, g, T_ref in [((0, .5, .2), (5, 1, -.15), 3.9932), ((0, -.4, -.2), (3, .5, .2), 5.5706)]:
    z = solve_short_time(s, g, LIM)
    check(f"LP 대비해 {s}→{g}: T≈{T_ref}", abs(z["T"] - T_ref) < 2e-3 and z["error"] < 1e-8
          and z["max_v"] <= LIM.vmax + 1e-9 and z["max_a"] <= LIM.amax + 1e-9, f"T={z['T']:.4f}")

# 5b) 종단 선형존(이중 모드): 떨림 없이 10⁻⁶ 까지 수렴, 한계 준수
tz = RealTimePlanner(LIM, dt=1e-3, terminal_lambda=40)
for pf in (1.0, 5.0, 10.0):
    r = tz.simulate((0, 0, 0), pf, tol=1e-6, t_max=12)
    ok = (r["arrival_time"] is not None and max(map(abs, r["v"])) <= LIM.vmax + 1e-9
          and max(map(abs, r["a"])) <= LIM.amax + 1e-9 and max(map(abs, r["j"])) <= LIM.jmax + 1e-9)
    check(f"종단 선형존 λ=40, p_f={pf}: 1e-6 수렴", ok, f"T={r['arrival_time']}")

# 6) 정수 격자 계획기 — 정확한 도착(정수 상태가 목표와 완전히 일치), 한계 준수, 최소시간 근접
from jerk_planner.integer_planner import plan_integer, simulate_integer
for d, dt in [(1, 1e-3), (5, 1e-3), (10, 1e-3), (10, 7e-3), (-3.3333, 2e-3)]:
    pl = plan_integer(d, dt, LIM.vmax, LIM.amax, LIM.jmax)
    ri = simulate_integer(pl)
    ok = (ri["arrival_sample"] == pl.samples and ri["final_int"] == (pl.P_target, 0, 0)
          and ri["max_abs_A"] <= pl.A_max and ri["max_abs_V"] <= pl.V_max
          and pl.J <= LIM.jmax and pl.A <= LIM.amax + 1e-12 and pl.V <= LIM.vmax + 1e-12
          and 0 <= pl.loss <= 7 * dt)
    check(f"정수 격자 계획기 d={d}, Δt={dt*1e3:g}ms: 정확 도착", ok,
          f"T={ri['arrival_time']}, 계획 {pl.T:.4f}, 손실 {pl.loss*1e3:.3f}ms")

print("\n" + ("모든 검증 통과" if not failures else f"실패 {len(failures)}건: {failures}"))
sys.exit(1 if failures else 0)
