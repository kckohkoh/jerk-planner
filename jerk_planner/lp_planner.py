"""임의 종단상태용 수치 대비해(fallback) — 원본 solver_general_terminal.py 정리판.

고정 종료시간 T 에서 저크를 N 개 구간 상수(piecewise constant)로 놓으면, 종단조건과
절점(node)에서의 속도·가속도 제한이 모두 선형식이 된다. 선형계획(LP, HiGHS)으로
가능해를 찾고, T 를 증가 탐색 + 이분법으로 줄여 짧은 가능 시간을 추정한다.

주의: 격자 기반의 "짧은 가능해" 추정이며 전역 최소시간의 증명이 아니다.
"""
from __future__ import annotations

import numpy as np
from scipy.optimize import linprog

from .kinematics import Limits, State


def node_matrices(T: float, n: int, initial: State):
    """각 절점 k 에서의 (p, v, a) = 기준선(초기상태 자유운동) + 행렬 @ 저크벡터 u.

    a_k = a0 + h Σ u_i
    v_k = v0 + a0 kh + h² Σ (k-i-1/2) u_i
    p_k = p0 + v0 kh + a0 (kh)²/2 + h³/6 Σ [(k-i)³ - (k-i-1)³] u_i
    """
    p0, v0, a0 = initial
    h = T / n
    k = np.arange(n + 1)[:, None]
    i = np.arange(n)[None, :]
    d = k - i
    mask = d > 0
    A = mask.astype(float) * h
    V = mask * h ** 2 * np.maximum(d - 0.5, 0)
    P = mask * h ** 3 / 6 * (np.maximum(d, 0) ** 3 - np.maximum(d - 1, 0) ** 3)
    t = np.arange(n + 1) * h
    base = np.array([p0 + v0 * t + 0.5 * a0 * t * t, v0 + a0 * t, np.full(n + 1, a0)])
    return (P, V, A), base


def solve_fixed_time(T: float, initial: State, target: State, lim: Limits, n: int = 100):
    """고정 T 에서의 LP. 목적함수: 저크 총변동 Σ|u_i - u_{i-1}| 최소화(매끄러움).

    반환: scipy OptimizeResult (성공 시 .x 는 길이 n 의 저크 벡터)
    """
    (P, V, A), base = node_matrices(T, n, initial)
    eq = np.vstack([P[-1], V[-1], A[-1]])
    rhs = np.asarray(target, float) - base[:, -1]
    scale = np.maximum(np.linalg.norm(eq, axis=1), 0.1)   # 수치 조건 개선
    eq, rhs = eq / scale[:, None], rhs / scale
    ub = np.vstack([V, -V, A, -A])
    vguard = max(1e-5, 0.0015 * lim.vmax)                  # 절점 사이 속도 극값 보수 여유
    bub = np.hstack([lim.vmax - vguard - base[1], lim.vmax - vguard + base[1],
                     lim.amax - base[2], lim.amax + base[2]])
    m = n - 1
    dif = np.diff(np.eye(n), axis=0)
    extra = np.vstack([np.hstack([dif, -np.eye(m)]), np.hstack([-dif, -np.eye(m)])])
    A_ub = np.vstack([np.hstack([ub, np.zeros((len(ub), m))]), extra])
    b_ub = np.hstack([bub, np.zeros(2 * m)])
    A_eq = np.hstack([eq, np.zeros((3, m))])
    c = np.hstack([np.zeros(n), np.ones(m)])
    sol = linprog(c, A_ub=A_ub, b_ub=b_ub, A_eq=A_eq, b_eq=rhs,
                  bounds=[(-lim.jmax, lim.jmax)] * n + [(0, None)] * m, method="highs",
                  options={"primal_feasibility_tolerance": 1e-8, "dual_feasibility_tolerance": 1e-8})
    if sol.success:
        sol.x = sol.x[:n]
    return sol


def continuous_peaks(T: float, initial: State, jerks) -> tuple[float, float, State]:
    """구간 내부 극값까지 포함한 연속시간 최대 |v|, |a| 사후 검증."""
    h = T / len(jerks)
    p, v, a = map(float, initial)
    vpk, apk = abs(v), abs(a)
    for j in jerks:
        if abs(j) > 1e-14 and 0 < -a / j < h:
            tau = -a / j
            vpk = max(vpk, abs(v + a * tau + 0.5 * j * tau * tau))
        p, v, a = p + v * h + 0.5 * a * h * h + j * h ** 3 / 6, v + a * h + 0.5 * j * h * h, a + j * h
        vpk, apk = max(vpk, abs(v)), max(apk, abs(a))
    return vpk, apk, (p, v, a)


def solve_short_time(initial: State, target: State, lim: Limits, n: int = 100,
                     t_step: float = 0.2, t_max: float = 30.0, bisect_iter: int = 17,
                     margin: float = 0.002) -> dict:
    """T 를 t_step 간격으로 늘려 처음 가능한 구간을 찾고 이분법으로 좌측 경계를 정밀화."""
    last, found = t_step / 2, None
    for T in np.arange(t_step, t_max + 1e-9, t_step):
        if solve_fixed_time(float(T), initial, target, lim, n).success:
            found = (last, float(T))
            break
        last = float(T)
    if found is None:
        raise RuntimeError("t_max 이내에서 가능해를 찾지 못했습니다")
    lo, hi = found
    for _ in range(bisect_iter):
        mid = (lo + hi) / 2
        if solve_fixed_time(mid, initial, target, lim, n).success:
            hi = mid
        else:
            lo = mid
    T = hi + margin
    sol = solve_fixed_time(T, initial, target, lim, n)
    if not sol.success:
        raise RuntimeError("정밀화된 T 에서 LP 가 불가능해졌습니다")
    vpk, apk, end = continuous_peaks(T, initial, sol.x)
    return {"T": T, "jerks": sol.x, "n": n,
            "error": float(np.max(np.abs(np.array(end) - np.asarray(target)))),
            "max_v": vpk, "max_a": apk, "max_j": float(np.max(np.abs(sol.x)))}
