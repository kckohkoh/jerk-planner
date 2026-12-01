"""일반화 종단상태용 해석적 7구간(seven-phase) 후보해 — 원본 analytic_velocity_saturation.py 정리판.

저크 패턴  q1, 0, -q1, 0, q2, 0, -q2  (q_i = ±J_m, 일부 구간 길이는 0 가능)
 1) (v0,a0) → (u, 0) 가속도 전이 (u = ±V_m, 필요 시 가속도 포화 구간 포함)
 2) 속도 u 로 등속 순항 τ_c
 3) (u, 0) → (vf, af) 가속도 전이
각 전이의 변위는 닫힌식 D_{σ,ε}(v,a;w,c) (매뉴얼 식 5)로 계산되고, 순항시간은
τ_c = (p_f - p_0 - L - R)/u (식 7). 유한개의 부호 조합만 열거하므로 시간 격자가 없다.

주의: 이 해는 열거한 7구간 족(family) 안에서의 최단해이며 전역 최적성 증명은 아니다.
"""
from __future__ import annotations

from itertools import product
from math import sqrt
from typing import Iterator, Optional

from .kinematics import Limits, Segment, State, segment_peaks

TOL = 1e-8


def closed_displacement(v: float, a: float, w: float, c: float, b: float, q: float) -> float:
    """식 (5): q, 0, -q 전이의 변위 (시간 변수가 소거된 닫힌식).

    v,a : 시작 속도·가속도    w,c : 끝 속도·가속도
    b   : 최대(정점) 가속도 (포화 시 ±A_m, 비포화 시 식 3의 a_s)
    q   : 첫 저크 (±J_m)
    """
    if abs(b) < 1e-13:
        raise ValueError("정점 가속도 b=0 은 퇴화(degenerate) 경우입니다")
    return ((w * w - v * v) / (2 * b)
            + (v * (b - a) ** 2 + w * (b - c) ** 2) / (2 * b * q)
            + (c ** 4 - a ** 4) / (8 * b * q * q)
            + (a ** 3 - c ** 3) / (3 * q * q)
            - b * (a * a - c * c) / (4 * q * q))


def transition_modes(v0: float, a0: float, vf: float, af: float,
                     A: float, J: float) -> Iterator[list[Segment]]:
    """(v0,a0) → (vf,af) 로 가는 허용 가능한 q,0,-q 전이를 모두 생성한다 (위치는 자유).

    - 비포화: b = η·sqrt(q(vf-v0) + (a0²+af²)/2), 정속 가속 구간 τ2 = 0   (식 3)
    - 포화  : b = ε·A_m, τ2 = (vf - v0 - (2b²-a0²-af²)/(2q)) / b          (식 6)
    τ1 = (b-a0)/q, τ3 = (b-af)/q 가 모두 0 이상이고 |a| ≤ A_m 이어야 채택.
    """
    for q in (-J, J):
        sq = q * (vf - v0) + (a0 * a0 + af * af) / 2
        options: list[tuple[float, bool]] = []
        if sq >= -1e-10:
            for eta in (-1, 1):
                options.append((eta * sqrt(max(0.0, sq)), False))
        for b in (-A, A):
            options.append((b, True))
        for b, saturated in options:
            if abs(b) > A + 1e-9:
                continue
            t1, t3 = (b - a0) / q, (b - af) / q
            t2 = (vf - v0 - (2 * b * b - a0 * a0 - af * af) / (2 * q)) / b \
                if (saturated and abs(b) > 1e-12) else 0.0
            if min(t1, t2, t3) < -1e-9:
                continue
            segs = [Segment(q, max(0.0, t1)), Segment(0.0, max(0.0, t2)), Segment(-q, max(0.0, t3))]
            _, apk, st = segment_peaks((0.0, v0, a0), segs)
            if abs(st[1] - vf) > 2e-8 or abs(st[2] - af) > 2e-8 or apk > A + TOL:
                continue
            yield segs


def solve_seven_phase(initial: State, target: State, lim: Limits) -> Optional[dict]:
    """속도 포화(±V_m 순항)를 포함하는 7구간 후보 중 최단 시간 해를 반환. 없으면 None.

    반환 사전: time, segments, error, cruise_velocity, peak_v, peak_a
    """
    p0, v0, a0 = initial
    pf, vf, af = target
    V, A, J = lim.vmax, lim.amax, lim.jmax
    best = None
    for u in (-V, V):
        pre = list(transition_modes(v0, a0, u, 0.0, A, J))
        post = list(transition_modes(u, 0.0, vf, af, A, J))
        for left, right in product(pre, post):
            vpk1, apk1, st1 = segment_peaks(initial, left)
            vpk2, apk2, st2 = segment_peaks((0.0, u, 0.0), right)
            if vpk1 > V + TOL or vpk2 > V + TOL:
                continue
            L, R = st1[0] - p0, st2[0]
            # 정확 적분값과 닫힌식(식 5)이 일치하는지 교차검증
            for (sv, sa, ev, ec, segs, D) in ((v0, a0, u, 0.0, left, L), (u, 0.0, vf, af, right, R)):
                b = sa + segs[0].jerk * segs[0].duration
                if abs(b) > 1e-12:
                    Dc = closed_displacement(sv, sa, ev, ec, b, segs[0].jerk)
                    if abs(D - Dc) > 1e-7:
                        raise AssertionError("닫힌식 변위가 정확 적분과 불일치")
            tc = (pf - p0 - L - R) / u                         # 식 (7)
            if tc < -TOL:
                continue
            seq = left + [Segment(0.0, max(tc, 0.0))] + right
            _, _, final = segment_peaks(initial, seq)
            err = max(abs(x - y) for x, y in zip(final, target))
            if err > 1e-7:
                continue
            T = sum(s.duration for s in seq)
            if best is None or T < best["time"]:
                best = {"time": T, "segments": seq, "error": err, "cruise_velocity": u,
                        "peak_v": max(vpk1, vpk2), "peak_a": max(apk1, apk2)}
    return best
