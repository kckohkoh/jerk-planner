# ==============================================================
# Koh-Aum-Cho (1999) 위상공간 착륙면 실시간 최소시간 운동계획 — Colab 단일 셀 버전
# 이동거리별로 (1) 가속도 미포화 (2) 최고가속도 도달 (3) 최고속도 도달 구간을 비교
# ==============================================================
import numpy as np
import matplotlib.pyplot as plt
from math import sqrt

# ---------------- 설정 ----------------
VM, AM, JM = 2.0, 0.8, 0.8        # 최대 속도[m/s], 가속도[m/s^2], 저크[m/s^3] (논문 4장 조건)
DT = 1e-3                         # 샘플링 시간 [s]
DISTANCES = [1, 5, 10]            # 이동거리 [m] — ① 가속도 미달 ② 최고가속도 ③ 최고속도

# ---------------- 기본 함수 ----------------
def sgn(x): return int(x > 0) - int(x < 0)
def clamp(x, b): return max(-b, min(b, x))

def propagate(s, j, dt):          # 식 (16)-(18): 일정 저크 정확 적분, s=(p,v,a)
    p, v, a = s
    return (p + v*dt + a*dt*dt/2 + j*dt**3/6, v + a*dt + j*dt*dt/2, a + j*dt)

# ---------------- 착륙면 (논문 식 11-13, 19-21) ----------------
def landing_surface(v, a, pt):
    s = sgn(v + a*abs(a)/(2*JM)) or 1
    js = JM*s                                            # 식 (11)
    sat = v*js + a*a/2 > AM*AM                           # 식 (19) 가속도 포화 판정
    if not sat:                                          # 식 (12)-(13)
        a1 = -sqrt(max(0.0, v*js + a*a/2))*s
        phi = pt - a**3/(3*js**2) - v*a/js + a1**3/js**2
    else:                                                # 식 (20)-(21)
        ams = AM*s
        v1 = v + (a*a - AM*AM)/(2*js)
        phi = pt - a**3/(3*js**2) - v*a/js - v1**2/(2*ams) - ams/js*(v1 + 3*ams**2/(8*js))
    return phi, js, sat

def riding_jerk(v, a, js, sat):   # 착륙면 위(Δp=0)에서 면을 따라가는 저크
    s = sgn(js)
    if sat:
        return -js if (a + AM*s)*s > 1e-12 else 0.0
    a1 = -sqrt(max(0.0, v*js + a*a/2))*s
    return -js if (a - a1)*s > 1e-12 else js

def guard(a, j):                  # 다음 샘플에서 |a| <= AM 유지
    return clamp(max((-AM - a)/DT, min((AM - a)/DT, j)), JM)

def bisect(f, lo, hi, n=50):      # f(lo), f(hi) 부호가 다를 때 근 찾기
    flo = f(lo)
    for _ in range(n):
        mid = (lo + hi)/2
        if sgn(f(mid)) == sgn(flo): lo, flo = mid, f(mid)
        else: hi = mid
    return (lo + hi)/2

# ---------------- 실시간 저크 결정 (논문 Step 1~5) ----------------
def decide(st, pt):
    p, v, a = st
    phi, js, sat = landing_surface(v, a, pt)            # Step 1-2
    dp = phi - p                                         # 식 (14)
    on = abs(dp) <= 1e-12*max(1, abs(pt))
    if on:
        j, s = riding_jerk(v, a, js, sat), sgn(js)
    else:
        s = sgn(dp)
        j = JM*s if not sat else clamp((AM*s - a)/DT, JM)   # Step 3: 식 (15)/(22)
    vlim = False
    if not on and abs(v) + a*a/(2*JM) >= VM and s == sgn(v) and v*a >= 0:
        j, vlim = clamp(-abs(a)/DT*s, JM), True              # Step 4: 식 (24)
    j = guard(a, j)
    # 보정①: 이번 샘플에 속도 곡선 |v|+a^2/2J = VM 을 넘으면 정확히 닿는 저크로
    if not vlim and s == sgn(v) != 0:
        d = sgn(v)
        g = lambda jj: (lambda n: d*n[1] + max(0, d*n[2])**2/(2*JM) - VM)(propagate(st, jj, DT))
        if g(j) > 0:
            other = guard(a, -d*JM)
            j, vlim = (other if g(other) > 0 else bisect(lambda x: -g(x), other, j)), True
    # 보정②: 이번 샘플에 착륙면을 지나치면 정확히 면에 닿는 저크로 (등가 제어)
    if not on:
        lo, hi = guard(a, -JM), guard(a, JM)
        if vlim:
            if v > 0: hi = min(hi, j)
            else:     lo = max(lo, j)
        f = lambda jj: (lambda n: landing_surface(n[1], n[2], pt)[0] - n[0])(propagate(st, jj, DT))
        if sgn(f(lo)) != sgn(f(hi)):
            j = bisect(f, lo, hi)
    return j

def simulate(pt, init=(0.0, 0.0, 0.0), t_max=60.0, tol=1e-3):
    st = tuple(map(float, init))
    T, P, V, A, J = [], [], [], [], []
    for k in range(int(t_max/DT) + 1):
        if abs(st[0] - pt) <= tol and abs(st[1]) <= tol and abs(st[2]) <= tol:
            break
        j = decide(st, pt)
        T.append(k*DT); P.append(st[0]); V.append(st[1]); A.append(st[2]); J.append(j)
        st = propagate(st, j, DT)
    T.append(len(T)*DT); P.append(st[0]); V.append(st[1]); A.append(st[2]); J.append(0.0)
    return np.array(T), np.array(P), np.array(V), np.array(A), np.array(J)

# ---------------- 운동 유형 판정 (정지→정지, 해석식) ----------------
D_ACC = 2*AM**3/JM**2                    # 이 거리 이상이면 최고가속도 도달
D_VEL = VM*(VM/AM + AM/JM)               # 이 거리 이상이면 최고속도 도달 (VM >= AM^2/JM 일 때)
def regime(d):
    if d >= D_VEL: return "③ 최고속도 도달 (가속도·속도 포화)"
    if d >= D_ACC: return "② 최고가속도 도달 (속도 미포화)"
    return "① 최고가속도 미달 (저크만 제한)"

def t_analytic(d):                       # 정지→정지 최소시간 해석해 (비교용)
    if d < D_ACC: return 4*(d/(2*JM))**(1/3)
    if d < D_VEL:
        ta = AM/JM; tau = (-3*ta + sqrt(ta*ta + 4*d/AM))/2   # 0.8(1+τ)(2+τ)=d 일반형
        return 4*ta + 2*tau
    return 2*(VM/AM + AM/JM) + (d - D_VEL)/VM

print(f"한계: Vm={VM}, Am={AM}, Jm={JM},  Δt={DT*1e3:.0f} ms")
print(f"최고가속도 도달 임계거리 = {D_ACC:.3f} m,  최고속도 도달 임계거리 = {D_VEL:.3f} m\n")

# ---------------- 시뮬레이션 + 그래프 ----------------
results = []
for d in DISTANCES:
    t, p, v, a, j = simulate(float(d))
    results.append((d, t, p, v, a, j))
    print(f"{d:>5} m | {regime(d):<24} | 도착 {t[-1]:7.3f} s (해석해 {t_analytic(d):7.3f} s) "
          f"| max|v|={np.abs(v).max():.4f}  max|a|={np.abs(a).max():.4f}  max|j|={np.abs(j).max():.4f}")

# (1) 거리별 4단 그래프: 위치 / 속도 / 가속도 / 저크
n = len(results)
fig, axes = plt.subplots(4, n, figsize=(4.2*n, 10), sharex='col')
axes = np.atleast_2d(axes).reshape(4, n)
labels = [("position [m]", "#1f4e79"), ("velocity [m/s]", "#d9822b"),
          ("acceleration [m/s²]", "#6a3d9a"), ("jerk [m/s³]", "#b0284f")]
for c, (d, t, p, v, a, j) in enumerate(results):
    for r, (y, (lbl, col)) in enumerate(zip((p, v, a, j), labels)):
        ax = axes[r, c]
        if r == 3: ax.step(t, y, where="post", color=col, lw=1.4)
        else:      ax.plot(t, y, color=col, lw=1.6)
        ax.grid(alpha=.3)
        if c == 0: ax.set_ylabel(lbl)
    axes[1, c].axhline(VM, ls=":", c="gray"); axes[1, c].axhline(-VM, ls=":", c="gray")
    axes[2, c].axhline(AM, ls=":", c="gray"); axes[2, c].axhline(-AM, ls=":", c="gray")
    axes[0, c].set_title(f"{d} m  (T={t[-1]:.3f} s)\n" +
                         ["jerk-limited only", "max acceleration", "max velocity"][
                             (d >= D_ACC) + (d >= D_VEL)], fontsize=10)
    axes[3, c].set_xlabel("time [s]")
fig.suptitle(f"Minimum-time motion by distance (Vm={VM}, Am={AM}, Jm={JM})", y=1.0)
fig.tight_layout(); plt.show()

# (2) 한 그래프에 겹쳐 보기 (논문 Fig.4~6 스타일)
fig, axes = plt.subplots(1, n, figsize=(4.2*n, 3.6))
for ax, (d, t, p, v, a, j) in zip(np.atleast_1d(axes), results):
    ax.plot(t, p, "-", label="position"); ax.plot(t, v, "--", label="velocity")
    ax.plot(t, a, "-.", label="acceleration"); ax.step(t, j, ":", where="post", label="jerk")
    ax.set_title(f"{d} m"); ax.set_xlabel("time [s]"); ax.grid(alpha=.3)
np.atleast_1d(axes)[0].legend(fontsize=8)
fig.tight_layout(); plt.show()

# (3) 위상평면 (v-a)
plt.figure(figsize=(6, 4.5))
for d, t, p, v, a, j in results:
    plt.plot(v, a, label=f"{d} m")
plt.xlabel("velocity [m/s]"); plt.ylabel("acceleration [m/s²]")
plt.title("Phase plane (v–a)"); plt.grid(alpha=.3); plt.legend(); plt.show()
