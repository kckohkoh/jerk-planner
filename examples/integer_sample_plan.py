"""정수 샘플 맞춤 계획: 모든 구간 길이를 Δt 의 정수배로 만들고, 그에 맞게 J', A', V' 를 계산.

정지→정지, 최고속도 도달형 7구간 (스위칭 6회 + 시작·끝):
  +J' | 0 | -J' | 0(순항) | -J' | 0 | +J'
  N1    N2   N1     Nc       N1    N2   N1      (샘플 수, 모두 정수)

  A' = J' N1 Δt,   V' = A' (N1+N2) Δt,   d = V' (2N1 + N2 + Nc) Δt
  제약: J' ≤ Jm, A' ≤ Am, V' ≤ Vm.  목적: T = (4N1 + 2N2 + Nc) Δt 최소.

    python examples/integer_sample_plan.py
"""
import sys
from math import ceil, floor, sqrt
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from jerk_planner import Limits, RealTimePlanner, Segment, segment_peaks

VM, AM, JM = 2.0, 0.8, 0.8


def continuous_optimum(d, vm=VM, am=AM, jm=JM):
    """연속시간 최소시간 (정지→정지, 최고속도 도달형 가정)."""
    t1 = am / jm
    t2 = vm / am - t1
    tc = (d - vm * (2 * t1 + t2)) / vm
    assert t2 >= 0 and tc >= 0, "이 거리는 최고속도 도달형이 아님"
    return t1, t2, tc, 4 * t1 + 2 * t2 + tc


def integer_plan(d, dt, vm=VM, am=AM, jm=JM, search=3):
    t1, t2, tc, T_opt = continuous_optimum(d, vm, am, jm)
    best = None
    for N1 in range(max(1, floor(t1 / dt) - search), ceil(t1 / dt) + search + 1):
        for N2 in range(max(0, floor(t2 / dt) - search), ceil(t2 / dt) + search + 1):
            # 이 (N1,N2) 에서 허용되는 최대 순항속도
            v_cap = min(vm, am * (N1 + N2) * dt, jm * N1 * dt * (N1 + N2) * dt)
            Nc = max(0, ceil(d / (v_cap * dt) - (2 * N1 + N2) - 1e-12))
            V = d / ((2 * N1 + N2 + Nc) * dt)          # 거리를 정확히 맞추도록 축소
            A = V / ((N1 + N2) * dt)
            J = A / (N1 * dt)
            if V > vm + 1e-12 or A > am + 1e-12 or J > jm + 1e-12:
                continue
            T = (4 * N1 + 2 * N2 + Nc) * dt
            if best is None or T < best["T"] - 1e-12:
                best = dict(N1=N1, N2=N2, Nc=Nc, J=J, A=A, V=V, T=T)
    best.update(T_opt=T_opt, loss=best["T"] - T_opt, cont=(t1, t2, tc))
    return best


def verify(plan, d, dt):
    """정확 적분으로 종단 오차·한계 확인 + 논문의 순수 bang-bang 피드백으로 재현."""
    J, N1, N2, Nc = plan["J"], plan["N1"], plan["N2"], plan["Nc"]
    segs = [Segment(J, N1 * dt), Segment(0, N2 * dt), Segment(-J, N1 * dt), Segment(0, Nc * dt),
            Segment(-J, N1 * dt), Segment(0, N2 * dt), Segment(J, N1 * dt)]
    vpk, apk, end = segment_peaks((0.0, 0.0, 0.0), segs)
    err = max(abs(end[0] - d), abs(end[1]), abs(end[2]))
    # 속도 곡선 판정 |v|+a²/2J ≥ V 이 정확히 등호인 샘플에서 부동소수점 반올림(-4e-14)으로
    # 한 샘플 놓치지 않도록 V 에 1e-12 상대 여유를 둔다 (정수/고정소수점 연산이면 불필요).
    pure = RealTimePlanner(Limits(plan["V"] * (1 - 1e-12), plan["A"], J), dt=dt, switch_refine=False)
    r = pure.simulate((0, 0, 0), d, tol=1e-6)
    return err, vpk, apk, r["arrival_time"]


if __name__ == "__main__":
    cases = [(10.0, 1e-3), (10.0007, 1e-3), (10.0, 3e-3), (10.0, 7e-3), (10.0, 10e-3), (10.0, 0.3)]
    print(f"원래 한계: Jm={JM}, Am={AM}, Vm={VM}\n")
    for d, dt in cases:
        p = integer_plan(d, dt)
        err, vpk, apk, t_pure = verify(p, d, dt)
        t1, t2, tc = p["cont"]
        print(f"d={d} m, Δt={dt*1e3:g} ms")
        print(f"  연속 최적 구간[샘플]: 램프 {t1/dt:.3f}, 평탄 {t2/dt:.3f}, 순항 {tc/dt:.3f}  → T*={p['T_opt']:.6f} s")
        print(f"  정수 구간[샘플]     : 램프 {p['N1']}, 평탄 {p['N2']}, 순항 {p['Nc']}")
        print(f"  조정값: J'={p['J']:.6f} ({p['J']/JM*100:.3f}%)  A'={p['A']:.6f} ({p['A']/AM*100:.3f}%)  "
              f"V'={p['V']:.6f} ({p['V']/VM*100:.3f}%)")
        print(f"  T={p['T']:.6f} s, 손실 {p['loss']*1e3:+.3f} ms ({p['loss']/p['T_opt']*100:.4f}%)  "
              f"| 정확적분 종단오차 {err:.1e}, max v {vpk:.6f}, max a {apk:.6f}")
        print(f"  논문 순수 bang-bang 피드백(J',A',V' 사용) 도착: {t_pure} s\n")
