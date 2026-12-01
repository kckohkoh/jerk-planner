"""정수 격자(양자화) + 정수 샘플 + 제곱근 없는 부호 판정 — 실시간 착륙면 계획기.

설계 (매뉴얼 "이산시간 구현" 결론부)
  1) 이동마다 구간 길이를 Δt 의 정수배(N1 램프, N2 가속도 평탄, Nc 순항)로 정하고,
     거리를 정확히 맞추도록 J' (≤Jm), A'=J'N1Δt, V'=A'(N1+N2)Δt 를 계산한다.
  2) 상태를 J'를 기준으로 한 정수 격자로 표현한다.
        a = A·(J'Δt),   v = V·(J'Δt²/2),   p = P·(J'Δt³/6)       (A, V, P ∈ ℤ)
     저크 u ∈ {-1, 0, +1} (단위 J') 로 한 샘플 정확 적분하면
        A⁺ = A + u,   V⁺ = V + 2A + u,   P⁺ = P + 3V + 3A + u
     로 모두 정수 덧셈이다 (부동소수점 반올림 없음, 누적 오차 없음).
     한계값도 정수: A_max = N1, V_max = 2·N1·(N1+N2), 목표 P_t = 6·N1·(N1+N2)·(2N1+N2+Nc).
  3) 논문 Step 1~5 의 모든 판정을 정수식으로 바꾼다. 무포화 착륙면의 제곱근 항은
     양변을 제곱해 비교하므로 sqrt 를 계산하지 않는다.

정지 → 정지 이동(목표 v=a=0, 출발 v=a=0)이 대상이다.
"""

from dataclasses import dataclass
from math import ceil, floor, sqrt


def _sgn(x: int) -> int:
    return (x > 0) - (x < 0)


# ---------------------------------------------------------------- 1) 정수 샘플 계획
@dataclass(frozen=True)
class IntegerPlan:
    distance: float      # 요청 이동거리 [m] (부호 포함)
    dt: float            # 샘플링 시간 [s]
    N1: int              # 저크 램프 샘플 수
    N2: int              # 가속도 평탄 샘플 수
    Nc: int              # 등속 순항 샘플 수
    J: float             # 조정된 저크 J' [m/s^3] (양수)
    A: float             # 조정된 가속도 A' [m/s^2]
    V: float             # 조정된 속도 V' [m/s]
    T: float             # 총 이동시간 [s] = (4N1+2N2+Nc)Δt
    T_opt: float         # 연속시간 최소시간 [s]
    vmax: float = 0.0    # 원래 물리 한계 (순항·평탄이 없는 계획에서 판정 한계로 사용)
    amax: float = 0.0

    @property
    def samples(self) -> int:
        return 4 * self.N1 + 2 * self.N2 + self.Nc

    @property
    def loss(self) -> float:
        return self.T - self.T_opt

    # 정수 격자 한계·목표
    @property
    def A_max(self) -> int:
        """판정용 가속도 한계(격자). 평탄 구간이 있으면 정확히 N1, 없으면 물리 한계 A_m."""
        if self.N2 > 0 or self.amax <= 0:
            return self.N1
        return max(self.N1, floor(self.amax / self.unit_a * (1 + 1e-12)))

    @property
    def V_max(self) -> int:
        """판정용 속도 한계(격자). 순항이 있으면 정확히 2N1(N1+N2), 없으면 물리 한계 V_m."""
        peak = 2 * self.N1 * (self.N1 + self.N2)
        if self.Nc > 0 or self.vmax <= 0:
            return peak
        return max(peak, floor(self.vmax / self.unit_v * (1 + 1e-12)))

    @property
    def P_target(self) -> int:
        s = 1 if self.distance >= 0 else -1
        return s * 6 * self.N1 * (self.N1 + self.N2) * (2 * self.N1 + self.N2 + self.Nc)

    # 격자 단위 → 물리 단위
    @property
    def unit_a(self) -> float:
        return self.J * self.dt

    @property
    def unit_v(self) -> float:
        return self.J * self.dt ** 2 / 2

    @property
    def unit_p(self) -> float:
        return self.J * self.dt ** 3 / 6


def continuous_optimum(d: float, vm: float, am: float, jm: float) -> tuple[float, float, float, float]:
    """정지→정지 연속시간 최소시간 (t1 램프, t2 평탄, tc 순항, T)."""
    d = abs(d)
    ta = min(am / jm, sqrt(vm / jm))          # 램프 시간 (속도가 먼저 걸리면 sqrt(V/J))
    apk = jm * ta
    t2v = vm / apk - ta                        # 최고속도까지의 평탄 시간
    d_vel = vm * (2 * ta + t2v)
    if d >= d_vel:                             # ③ 최고속도 도달
        return ta, t2v, (d - d_vel) / vm, 4 * ta + 2 * t2v + (d - d_vel) / vm
    if d >= 2 * jm * ta ** 3 and ta == am / jm:  # ② 최고가속도 도달
        tau = (-3 * ta + sqrt(ta * ta + 4 * d / am)) / 2
        return ta, tau, 0.0, 4 * ta + 2 * tau
    t1 = (d / (2 * jm)) ** (1 / 3)             # ① 저크만 제한
    return t1, 0.0, 0.0, 4 * t1


def plan_integer(d: float, dt: float, vm: float, am: float, jm: float, search: int = 3) -> IntegerPlan:
    """구간 샘플 수를 정수로 하는 최단 계획 (J', A', V' 는 한계 이하로 축소)."""
    if d == 0:
        raise ValueError("이동거리 0")
    D = abs(d)
    t1, t2, tc, T_opt = continuous_optimum(D, vm, am, jm)
    n1_rng = range(max(1, floor(t1 / dt) - search), ceil(t1 / dt) + search + 1)
    n2_set = {0, *range(max(0, floor(t2 / dt) - search), ceil(t2 / dt) + search + 1)}
    best = None
    for N1 in n1_rng:
        for N2 in sorted(n2_set):
            # 이 (N1, N2) 에서 허용되는 최대 J'
            jcap = min(jm, am / (N1 * dt), vm / (N1 * (N1 + N2) * dt * dt))
            unit = jcap * N1 * dt ** 3 * (N1 + N2)            # d = unit · (2N1+N2+Nc)
            Nc = max(0, ceil(D / unit - (2 * N1 + N2) - 1e-12))
            J = D / (N1 * (N1 + N2) * (2 * N1 + N2 + Nc) * dt ** 3)
            if J > jcap * (1 + 1e-12):
                continue
            T = (4 * N1 + 2 * N2 + Nc) * dt
            if best is None or T < best[0] - 1e-12:
                best = (T, N1, N2, Nc, J)
    T, N1, N2, Nc, J = best
    A = J * N1 * dt
    return IntegerPlan(d, dt, N1, N2, Nc, J, A, A * (N1 + N2) * dt, T, T_opt, vm, am)


# ---------------------------------------------------------------- 2) 정수 착륙면 판정
def domain_sign(V: int, A: int) -> int:
    """식 (11): sgn(v + a|a|/(2J))  →  격자 단위로 sgn(V + A|A|). 경계(0)는 +1."""
    return _sgn(V + A * abs(A)) or 1


def is_saturated(V: int, A: int, s: int, M: int) -> bool:
    """식 (19): v·j* + a²/2 > Am²  →  s·V + A² > 2·M²."""
    return s * V + A * A > 2 * M * M


def sign_dp_unsaturated(P: int, V: int, A: int, Pt: int, s: int) -> int:
    """식 (12)-(14): sgn(Δp) 를 제곱근 없이 정확히 계산.

    J=Δt=1 로 정규화하면 a=A, v=V/2, e=(P-Pt)/6 이고
        6·J*²·Δp·(1/3)·2  ∝  X2 − 3·s·S2·√(S2/2)
        X2 = −2A³ − 3·s·V·A − (P − Pt),   S2 = s·V + A²  (≥ 0)
    s=+1:  X2 ≤ 0 이면 음(둘 다 0이면 0), 아니면 sgn(2·X2² − 9·S2³)
    s=−1:  X2 ≥ 0 이면 양(둘 다 0이면 0), 아니면 sgn(9·S2³ − 2·X2²)
    """
    X2 = -2 * A ** 3 - 3 * s * V * A - (P - Pt)
    S2 = s * V + A * A
    if s > 0:
        if X2 <= 0:
            return -1 if (X2 < 0 or S2 > 0) else 0
        return _sgn(2 * X2 * X2 - 9 * S2 ** 3)
    if X2 >= 0:
        return 1 if (X2 > 0 or S2 > 0) else 0
    return _sgn(9 * S2 ** 3 - 2 * X2 * X2)


def sign_dp_saturated(P: int, V: int, A: int, Pt: int, s: int, M: int) -> int:
    """식 (20)-(21): 제곱근이 없으므로 24·M 을 곱해 정수 다항식의 부호로 판정.

        W = V + s(A² − M²)                        (v1 = W/2)
        24MΔp = −4M(P−Pt) − 8MA³ − 12MsVA − 3sW² − 12M²W − 9sM⁴
    """
    W = V + s * (A * A - M * M)
    val = (-4 * M * (P - Pt) - 8 * M * A ** 3 - 12 * M * s * V * A
           - 3 * s * W * W - 12 * M * M * W - 9 * s * M ** 4)
    return _sgn(val)


def riding_jerk(V: int, A: int, s: int, sat: bool, M: int) -> int:
    """Δp = 0 (정확히 착륙면 위)일 때 면을 따라가는 저크 (단위 J')."""
    if sat:
        return -s if s * A + M > 0 else 0
    S2 = s * V + A * A
    above = (s * A > 0) or (2 * A * A < S2)          # (a − a1)·s > 0, 제곱근 없이
    return -s if above else s


# ---------------------------------------------------------------- 3) 논문 Step 1~5 (정수판)
def decide(P: int, V: int, A: int, Pt: int, M: int, VM: int) -> tuple[int, int, bool, bool]:
    """반환 (u, sgnΔp, 가속도포화, 속도제한).  u ∈ {−1, 0, +1}."""
    s = domain_sign(V, A)                                         # Step 1
    sat = is_saturated(V, A, s, M)                                # Step 2
    sd = sign_dp_saturated(P, V, A, Pt, s, M) if sat else sign_dp_unsaturated(P, V, A, Pt, s)
    on_surface = sd == 0
    if on_surface:                                                # 면 위: 면을 따라감
        u, sd = riding_jerk(V, A, s, sat, M), s
    elif not sat:
        u = sd                                                    # 식 (15)
    else:
        u = max(-1, min(1, M * sd - A))                           # 식 (22)
    vlim = False
    if not on_surface and abs(V) + A * A >= VM and sd == _sgn(V) and V * A >= 0:
        u = max(-1, min(1, -abs(A) * sd))                         # 식 (23)-(24)
        vlim = True
    u = max(-M - A, min(M - A, u))                                # |A⁺| ≤ M
    return u, sd, sat, vlim


def simulate_integer(plan: IntegerPlan, max_extra: int = 2000) -> dict:
    """정수 격자 폐루프 시뮬레이션. 물리 단위 시계열과 정수 상태를 함께 반환."""
    M, VM, Pt = plan.A_max, plan.V_max, plan.P_target
    P = V = A = 0
    log = {"k": [], "P": [], "V": [], "A": [], "u": []}
    arrived = None
    max_bits = 0
    for k in range(plan.samples + max_extra + 1):
        if P == Pt and V == 0 and A == 0:
            arrived = k
            break
        u, sd, sat, vl = decide(P, V, A, Pt, M, VM)
        # 판정에 쓰인 가장 큰 정수의 비트 수 (MCU 워드 길이 추정)
        X2 = -2 * A ** 3 - 3 * V * A - (P - Pt)
        S2 = abs(V) + A * A
        max_bits = max(max_bits, (2 * X2 * X2).bit_length(), (9 * S2 ** 3).bit_length(),
                       abs(4 * M * (P - Pt)).bit_length())
        log["k"].append(k); log["P"].append(P); log["V"].append(V); log["A"].append(A); log["u"].append(u)
        P, V, A = P + 3 * V + 3 * A + u, V + 2 * A + u, A + u           # 정확 정수 적분
    log["k"].append(len(log["k"])); log["P"].append(P); log["V"].append(V); log["A"].append(A); log["u"].append(0)
    dt = plan.dt
    out = {
        "t": [k * dt for k in log["k"]],
        "p": [x * plan.unit_p for x in log["P"]],
        "v": [x * plan.unit_v for x in log["V"]],
        "a": [x * plan.unit_a for x in log["A"]],
        "j": [x * plan.J for x in log["u"]],
        "int_state": log,
        "arrival_sample": arrived,
        "arrival_time": None if arrived is None else arrived * dt,
        "final_int": (P, V, A),
        "max_abs_A": max(abs(x) for x in log["A"]),
        "max_abs_V": max(abs(x) for x in log["V"]),
        "max_bits": max_bits,
    }
    return out


# ============================================================ Colab 실행부
import numpy as np
import matplotlib.pyplot as plt

VM, AM, JM = 2.0, 0.8, 0.8                      # 물리 한계 (논문 4장)
CASES = [(1.0, 1e-3), (5.0, 1e-3), (10.0, 1e-3), (10.0, 7e-3)]   # (거리 m, Δt s) — 자유롭게 변경

print(f"한계 Vm={VM}, Am={AM}, Jm={JM}")
print(f"{'거리':>6} {'Δt':>6} | {'N1':>5} {'N2':>5} {'Nc':>6} | {'J´':>8} {'A´':>8} {'V´':>8} | "
      f"{'T*연속':>8} {'T정수':>8} {'손실ms':>7} | {'도착':>8} 최종오차(정수)  비트")
runs = []
for d, dt in CASES:
    pl = plan_integer(d, dt, VM, AM, JM)
    r = simulate_integer(pl)
    runs.append((d, dt, pl, r))
    err = tuple(x - y for x, y in zip(r["final_int"], (pl.P_target, 0, 0)))
    print(f"{d:6g} {dt*1e3:4g}ms | {pl.N1:5d} {pl.N2:5d} {pl.Nc:6d} | {pl.J:8.6f} {pl.A:8.6f} {pl.V:8.6f} | "
          f"{pl.T_opt:8.4f} {pl.T:8.4f} {pl.loss*1e3:7.3f} | {r['arrival_time']:8.4f} {str(err):>12}  {r['max_bits']}")

n = len(runs)
fig, axes = plt.subplots(4, n, figsize=(4.3 * n, 9.5), sharex="col")
axes = np.array(axes).reshape(4, n)
lab = [("position [m]", "#1f4e79"), ("velocity [m/s]", "#d9822b"),
       ("acceleration [m/s²]", "#6a3d9a"), ("jerk [m/s³]", "#b0284f")]
for c, (d, dt, pl, r) in enumerate(runs):
    for k, (key, (yl, col)) in enumerate(zip("pvaj", lab)):
        ax = axes[k, c]
        (ax.step(r["t"], r[key], where="post", color=col, lw=1.4) if key == "j"
         else ax.plot(r["t"], r[key], color=col, lw=1.6))
        ax.grid(alpha=.3)
        if c == 0: ax.set_ylabel(yl)
    axes[1, c].axhline(VM, ls=":", c="gray")
    axes[2, c].axhline(AM, ls=":", c="gray"); axes[2, c].axhline(-AM, ls=":", c="gray")
    axes[0, c].set_title(f"{d:g} m, dt={dt*1e3:g} ms | N=({pl.N1},{pl.N2},{pl.Nc})  T={pl.T:.4f} s (T*={pl.T_opt:.4f})",
                         fontsize=9)
    axes[3, c].set_xlabel("time [s]")
fig.suptitle("Integer-lattice planner: exact integer arithmetic, sqrt-free sign test", y=1.0)
fig.tight_layout(); plt.show()
