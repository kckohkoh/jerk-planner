"""삼중적분기(triple integrator) 정확 적분 유틸리티.

상태 x = (p, v, a), 입력 j(저크).  dp/dt = v, dv/dt = a, da/dt = j.
저크가 일정한 구간에서는 아래 식이 오차 없이 성립한다 (논문 식 16-18).

    a(t) = a0 + j t
    v(t) = v0 + a0 t + j t^2 / 2
    p(t) = p0 + v0 t + a0 t^2 / 2 + j t^3 / 6
"""
from __future__ import annotations

from dataclasses import dataclass
from typing import Iterable, Sequence

State = tuple[float, float, float]  # (p, v, a)


def sgn(x: float) -> int:
    """부호 함수: x>0 → +1, x=0 → 0, x<0 → -1."""
    return int(x > 0) - int(x < 0)


def clamp(x: float, bound: float) -> float:
    """논문 식 (22),(24)의 clam(a,b): |x| 를 bound 이하로 제한."""
    return max(-bound, min(bound, x))


@dataclass(frozen=True)
class Limits:
    """속도·가속도·저크 절대값 한계 (V_m, A_m, J_m)."""
    vmax: float
    amax: float
    jmax: float

    def __post_init__(self):
        if min(self.vmax, self.amax, self.jmax) <= 0:
            raise ValueError("모든 한계값은 양수여야 합니다")


@dataclass(frozen=True)
class Segment:
    """저크가 일정한 한 구간: jerk [m/s^3], duration [s]."""
    jerk: float
    duration: float


def propagate(state: State, jerk: float, dt: float) -> State:
    """일정 저크 jerk 로 dt 동안 상태를 정확 적분 (논문 식 16-18)."""
    p, v, a = state
    return (p + v * dt + a * dt * dt / 2 + jerk * dt ** 3 / 6,
            v + a * dt + jerk * dt * dt / 2,
            a + jerk * dt)


def propagate_segments(state: State, segments: Iterable[Segment]) -> State:
    for seg in segments:
        state = propagate(state, seg.jerk, seg.duration)
    return state


def segment_peaks(state: State, segments: Sequence[Segment]) -> tuple[float, float, State]:
    """구간열의 연속시간 최대 |v|, |a| 와 최종 상태.

    |a| 는 구간 내에서 선형이므로 끝점만, |v| 는 구간 내부에서 a=0 이 되는
    극값(tau = -a/j)까지 검사한다.
    """
    vpk, apk = abs(state[1]), abs(state[2])
    for seg in segments:
        _, v, a = state
        j, t = seg.jerk, seg.duration
        if abs(j) > 1e-13 and 0.0 < -a / j < t:
            tau = -a / j
            vpk = max(vpk, abs(v + a * tau + j * tau * tau / 2))
        state = propagate(state, j, t)
        vpk, apk = max(vpk, abs(state[1])), max(apk, abs(state[2]))
    return vpk, apk, state


def sample_segments(initial: State, segments: Sequence[Segment], n_each: int = 80) -> dict:
    """구간열을 시간 샘플링하여 {'t','p','v','a','j'} 리스트 사전으로 반환."""
    out = {k: [] for k in ("t", "p", "v", "a", "j")}
    t0, st = 0.0, tuple(map(float, initial))
    for seg in segments:
        for k in range(n_each):
            tau = k * seg.duration / n_each
            x = propagate(st, seg.jerk, tau)
            for key, val in zip(("t", "p", "v", "a", "j"), (t0 + tau, *x, seg.jerk)):
                out[key].append(val)
        st = propagate(st, seg.jerk, seg.duration)
        t0 += seg.duration
    last_j = segments[-1].jerk if segments else 0.0
    for key, val in zip(("t", "p", "v", "a", "j"), (t0, *st, last_j)):
        out[key].append(val)
    return out
