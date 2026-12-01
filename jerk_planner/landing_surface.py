"""Koh, Aum, Cho (1999) 착륙면(landing surface) 식 (11)-(13), (19)-(21).

목표점 P_t = (v_t, a_t, p_t) = (0, 0, p_t) 에 대해, 위상공간 (v, a) 의 각 점에서
최소시간 bang-bang 경로로 목표에 정확히 착륙하려면 위치가 얼마여야 하는지를
나타내는 곡면 p = phi_s(v, a) 를 계산한다.

모든 식은 tests/run_tests.py 에서 정확 적분 결과와 기계정밀도로 일치함을 검증한다.
"""
from __future__ import annotations

from math import sqrt

from .kinematics import Limits, sgn


def landing_domain_jerk(v: float, a: float, jm: float) -> float:
    """식 (11): j*_m = j_m · sgn(v + a^2/(2 j_m) · sgn(a)).

    결과 부호가 + 이면 양의 착륙 영역(positive landing domain)으로,
    경로는 -j_m → +j_m 순서로 목표에 착륙한다. 경계(=0)는 양의 영역으로 본다.
    """
    s = sgn(v + a * abs(a) / (2.0 * jm))
    return jm * (s if s != 0 else 1)


def switching_acceleration(v: float, a: float, js: float) -> float:
    """식 (13): a_1 = -(v j* + a^2/2)^{1/2} · sgn(j*).  (착륙 곡선으로 갈아타는 가속도)"""
    return -sqrt(max(0.0, v * js + a * a / 2.0)) * sgn(js)


def is_acceleration_saturated(v: float, a: float, js: float, am: float) -> bool:
    """식 (19)의 가속도 포화 판정.

    무포화 경로의 전환 가속도 |a_1| 가 A_m 을 넘으면 포화 곡면을 써야 한다.
      a_1^2 = v j* + a^2/2 > A_m^2   ⇔   v·sgn(j*) > (2 A_m^2 - a^2) / (2 J_m)
    논문의 |v| ≥ |a^2 - 2A_m^2| / (2 J_m) 를 영역 부호까지 고려해 쓴 형태이다.
    """
    return v * js + a * a / 2.0 > am * am


def phi_unsaturated(v: float, a: float, pt: float, js: float) -> float:
    """식 (12): phi_s = p_t - a^3/(3 j*^2) - v a / j* + a_1^3 / j*^2."""
    a1 = switching_acceleration(v, a, js)
    return pt - a ** 3 / (3 * js ** 2) - v * a / js + a1 ** 3 / js ** 2


def phi_saturated(v: float, a: float, pt: float, js: float, am: float) -> float:
    """식 (20)-(21): 가속도 포화 착륙면.

    a_m* = A_m · sgn(j*),  v_1 = v + (a^2 - A_m^2) / (2 j*)
    phi_s = p_t - a^3/(3 j*^2) - v a/j* - v_1^2/(2 a_m*) - (a_m*/j*)(v_1 + 3 a_m*^2/(8 j*))
    """
    ams = am * sgn(js)
    v1 = v + (a * a - am * am) / (2 * js)
    return (pt - a ** 3 / (3 * js ** 2) - v * a / js
            - v1 ** 2 / (2 * ams) - ams / js * (v1 + 3 * ams ** 2 / (8 * js)))


def riding_jerk(v: float, a: float, js: float, saturated: bool, am: float) -> float:
    """점이 착륙면 위(Δp=0)에 있을 때 면을 따라 미끄러지는 저크.

    양의 영역(j*>0) 무포화: a > a_1 이면 첫 곡선 γ_s(-j*), 아니면 마지막 곡선 γ_t(+j*).
    포화: a > -A_m 이면 -j*, 가속도 한계(a=-A_m)에 닿았으면 0 (등가속 구간).
    음의 영역은 부호가 모두 반대이다.
    """
    s = sgn(js)
    if saturated:
        return -js if (a + am * s) * s > 1e-12 else 0.0
    a1 = switching_acceleration(v, a, js)
    return -js if (a - a1) * s > 1e-12 else js


def landing_surface(v: float, a: float, pt: float, lim: Limits) -> tuple[float, float, bool]:
    """Step 1-2: 영역 판정과 곡면 선택. 반환 (phi_s, j*, saturated)."""
    js = landing_domain_jerk(v, a, lim.jmax)
    sat = is_acceleration_saturated(v, a, js, lim.amax)
    phi = phi_saturated(v, a, pt, js, lim.amax) if sat else phi_unsaturated(v, a, pt, js)
    return phi, js, sat
