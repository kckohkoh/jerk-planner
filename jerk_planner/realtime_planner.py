"""논문 3장의 실시간 저크 결정 알고리즘 (Fig. 3 블록선도, Step 1~5).

매 샘플링 시각 k 마다 현재점 P_c^k = (v, a, p) 와 목표 위치 p_t^k 로부터
다음 저크 j^{k+1} 를 결정하고, 식 (16)-(18)로 정확 적분하여 다음 지령을 만든다.
목표가 도중에 바뀌어도(Fig. 9) 매 샘플 다시 계산하므로 그대로 동작한다.
"""
from __future__ import annotations

from dataclasses import dataclass, field
from typing import Callable, Optional

from .kinematics import Limits, State, clamp, propagate, sgn
from .landing_surface import landing_surface, riding_jerk


@dataclass
class JerkDecision:
    """한 샘플의 판단 내역 (디버깅·시각화용)."""
    jerk: float
    delta_p: float          # 식 (14) Δp_s = phi_s - p
    domain_jerk: float      # 식 (11) j*_m
    acc_saturated: bool     # Step 2 결과
    vel_limited: bool       # Step 4 적용 여부


@dataclass
class RealTimePlanner:
    """Koh-Aum-Cho (1999) 위상공간 착륙면 기반 실시간 최소시간 계획기.

    Parameters
    ----------
    limits : Limits     속도/가속도/저크 한계 (V_m, A_m, J_m)
    dt     : float      샘플링 시간 Δt_s (논문: 1 ms)
    accel_guard : bool  True 이면 어떤 경우에도 |a^{k+1}| ≤ A_m 이 되도록 저크를
                        추가로 제한한다(논문에 없는 구현상 안전장치, 기본 True).
    switch_refine : bool  True 이면 샘플 사이 전환 보정(_refine)을 사용한다.
                        False 이면 논문의 순수 bang-bang 규칙 그대로 동작한다.
    """
    limits: Limits
    dt: float = 1e-3
    accel_guard: bool = True
    switch_refine: bool = True
    surface_eps: float = 1e-12   # |Δp| 가 이 값(×max(1,|p_t|)) 이하이면 착륙면 위로 본다
    terminal_lambda: Optional[float] = None
    """종단 선형존(이중 모드). λ>0 이면 목표 근처 타원체 Ω={xᵀPx ≤ c} 안에서
    j = -Kx (K=(λ³,3λ²,3λ), 삼중극 -λ) 를 쓴다. Ω 안에서는 |Kx| ≤ J_m 이 보장되어
    포화 없이 지수 수렴한다 (매뉴얼/논문 Theorem 참조). None 이면 사용하지 않음."""

    def __post_init__(self):
        self._K = self._P = self._c = None
        if self.terminal_lambda:
            import numpy as np
            from scipy.linalg import solve_continuous_lyapunov
            lam = float(self.terminal_lambda)
            K = np.array([lam ** 3, 3 * lam ** 2, 3 * lam])
            Acl = np.array([[0, 1, 0], [0, 0, 1], [0, 0, 0]], float) - np.outer([0, 0, 1], K)
            P = solve_continuous_lyapunov(Acl.T, -np.eye(3))
            c = self.limits.jmax ** 2 / float(K @ np.linalg.solve(P, K))
            # Ω 가 가속도·속도 한계 안에 들도록 c 를 추가 제한
            Pinv = np.linalg.inv(P)
            c = min(c, self.limits.amax ** 2 / Pinv[2, 2], self.limits.vmax ** 2 / Pinv[1, 1])
            self._K, self._P, self._c = K, P, c

    def in_terminal_zone(self, state: State, target_p: float) -> bool:
        if self._K is None:
            return False
        x = (state[0] - target_p, state[1], state[2])
        P = self._P
        q = sum(x[i] * P[i][j] * x[j] for i in range(3) for j in range(3))
        return q <= self._c

    def decide(self, state: State, target_p: float) -> JerkDecision:
        p, v, a = state
        lim, dt = self.limits, self.dt
        if self.in_terminal_zone(state, target_p):
            K = self._K
            j = -(K[0] * (p - target_p) + K[1] * v + K[2] * a)
            return JerkDecision(clamp(float(j), lim.jmax), 0.0, 0.0, False, False)
        # Step 1-2: 착륙 영역(식 11) 및 착륙면 선택(식 12-13 / 20-21)
        phi, js, sat = landing_surface(v, a, target_p, lim)
        # 식 (14): z 방향 거리
        dp = phi - p
        eps = self.surface_eps * max(1.0, abs(target_p))
        on_surface = abs(dp) <= eps
        # Step 3: 저크 결정 — 식 (15) 또는 식 (22)
        if on_surface:
            # sgn(0) 처리: 이미 착륙면 위이면 면을 따라 미끄러지는 저크를 쓴다.
            j = riding_jerk(v, a, js, sat, lim.amax)
            s = sgn(js)
        else:
            s = sgn(dp)
            if not sat:
                j = lim.jmax * s
            else:
                j = clamp((lim.amax * s - a) / dt, lim.jmax)
        # Step 4: 속도 제한 — 식 (23)-(24)
        #   |v| + a^2/(2J_m) ≥ V_m 이고 계획기가 여전히 같은 방향으로 더 가속하려는
        #   경우(sgn Δp = sgn v, 가속도도 같은 방향)에만 적용한다. 그렇지 않으면
        #   등속 순항 중 감속 시점(착륙면 도달)에서도 j=0 으로 묶여 버린다.
        vel_lim = False
        if (not on_surface and abs(v) + a * a / (2 * lim.jmax) >= lim.vmax
                and s == sgn(v) and v * a >= 0):
            j = clamp(-abs(a) / dt * s, lim.jmax)
            vel_lim = True
        if self.accel_guard:
            j = self._guard(a, j)
        if self.switch_refine and not vel_lim and s == sgn(v) != 0:
            # 속도 곡선 |v|+a^2/(2J_m)=V_m 을 이번 샘플 안에 넘게 되면, 정확히 그 곡선에
            # 닿는 저크로 낮춘다(속도 overshoot 방지). 이후 샘플부터는 식 (24)가 적용된다.
            jv = self._velocity_refine(state, j)
            if jv != j:
                j, vel_lim = jv, True
        if self.switch_refine and not on_surface:
            # 속도 제한 중이면 더 가속하는 방향(j_vel 보다 v 를 키우는 쪽)은 탐색하지 않는다.
            j = self._refine(state, target_p, j, vel_cap=j if vel_lim else None)
        return JerkDecision(j, dp, js, sat, vel_lim)

    def _guard(self, a: float, j: float) -> float:
        lim, dt = self.limits, self.dt
        j = max((-lim.amax - a) / dt, min((lim.amax - a) / dt, j))
        return clamp(j, lim.jmax)

    def _velocity_refine(self, state: State, j: float) -> float:
        lim = self.limits
        d = sgn(state[1])

        def g(jj: float) -> float:          # >0 이면 다음 샘플에서 속도 곡선을 넘어섬
            _, v1, a1 = propagate(state, jj, self.dt)
            return d * v1 + max(0.0, d * a1) ** 2 / (2 * lim.jmax) - lim.vmax

        if g(j) <= 0:
            return j
        other = self._guard(state[2], -d * lim.jmax) if self.accel_guard else -d * lim.jmax
        if g(other) > 0:
            return other
        lo, hi = other, j                    # g(lo) ≤ 0 < g(hi)
        for _ in range(50):
            mid = (lo + hi) / 2
            if g(mid) > 0:
                hi = mid
            else:
                lo = mid
        return lo

    def _dp_next(self, state: State, target_p: float, j: float) -> float:
        n = propagate(state, j, self.dt)
        return landing_surface(n[1], n[2], target_p, self.limits)[0] - n[0]

    def _refine(self, state: State, target_p: float, j: float,
                vel_cap: Optional[float] = None) -> float:
        """샘플 사이 전환 보정(등가 제어, equivalent control).

        순수 bang-bang 은 착륙면을 최대 한 샘플 늦게 감지하므로 O(Δt) 의 오차가
        남아 목표 부근에서 overshoot·재전환이 생긴다. 이번 저크 j 를 쓰면 다음
        샘플에서 Δp 의 부호가 바뀌는 경우, [-|j|, |j|] 안에서 Δp^{k+1} = 0 이 되는
        저크를 이분법으로 찾아 쓴다. 저크 크기는 J_m 이하로 유지된다.
        (논문의 기본 규칙에는 없는 구현상 개선이며 switch_refine=False 로 끌 수 있다.)
        """
        jm = self.limits.jmax
        lo, hi = -jm, jm
        if self.accel_guard:
            lo, hi = self._guard(state[2], lo), self._guard(state[2], hi)
        if vel_cap is not None:          # 속도 방향으로의 추가 가속 금지
            if state[1] > 0:
                hi = min(hi, vel_cap)
            else:
                lo = max(lo, vel_cap)
        f_lo, f_hi = self._dp_next(state, target_p, lo), self._dp_next(state, target_p, hi)
        if f_lo == 0:
            return lo
        if f_hi == 0:
            return hi
        if sgn(f_lo) == sgn(f_hi):   # 한 샘플 안에 착륙면에 닿을 수 없음 → 기본 규칙 유지
            return j
        for _ in range(50):
            mid = (lo + hi) / 2
            f_mid = self._dp_next(state, target_p, mid)
            if sgn(f_mid) == sgn(f_lo):
                lo, f_lo = mid, f_mid
            else:
                hi = mid
        return (lo + hi) / 2

    def step(self, state: State, target_p: float) -> tuple[State, JerkDecision]:
        """Step 5: 결정한 저크로 Δt 만큼 정확 적분 (식 16-18)."""
        d = self.decide(state, target_p)
        return propagate(state, d.jerk, self.dt), d

    def simulate(self, initial: State, target: float | Callable[[float], float],
                 t_max: float = 30.0, tol: float = 1e-3,
                 hold_after: float = 0.0) -> dict:
        """폐루프 시뮬레이션.

        target : 고정 목표 위치(float) 또는 시간 t → 목표 위치 함수(이동 목표, Fig. 9)
        tol    : |p-p_t|, |v|, |a| 가 모두 tol 이하이면 도착으로 판정
        hold_after : 도착 후 추가로 기록할 시간(그래프 여백용, j=0, 상태 유지)
        """
        tf = target if callable(target) else (lambda _t, c=float(target): c)
        st: State = tuple(map(float, initial))
        out = {k: [] for k in ("t", "p", "v", "a", "j", "pt", "dp", "sat", "vlim")}
        t, arrived = 0.0, None
        n_max = int(round(t_max / self.dt))
        for k in range(n_max + 1):
            t = k * self.dt
            pt = tf(t)
            if abs(st[0] - pt) <= tol and abs(st[1]) <= tol and abs(st[2]) <= tol:
                arrived = t
                self._log(out, t, st, 0.0, pt, None)
                break
            nxt, d = self.step(st, pt)
            self._log(out, t, st, d.jerk, pt, d)
            st = nxt
        if hold_after > 0 and arrived is not None:
            for k in range(1, int(hold_after / self.dt) + 1):
                self._log(out, arrived + k * self.dt, st, 0.0, tf(arrived), None)
        out["arrival_time"] = arrived
        out["final_state"] = st
        return out

    @staticmethod
    def _log(out, t, st, j, pt, d: Optional[JerkDecision]):
        out["t"].append(t); out["p"].append(st[0]); out["v"].append(st[1]); out["a"].append(st[2])
        out["j"].append(j); out["pt"].append(pt)
        out["dp"].append(d.delta_p if d else 0.0)
        out["sat"].append(bool(d and d.acc_saturated)); out["vlim"].append(bool(d and d.vel_limited))
