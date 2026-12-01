"""이동 중 목표 변경(5→7 m, t=4.2 s) 실험: 정수 격자 피드백, 옛 격자 유지.
K=1: 순수 정수 bang-bang / K>1: 저크 격자 J/K 에서 정수 전환 보정."""
import sys, time
from pathlib import Path; sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from fractions import Fraction as Fr
from math import floor
from jerk_planner.integer_planner import (plan_integer, decide, domain_sign, is_saturated,
                                          sign_dp_unsaturated, sign_dp_saturated, _sgn)
VM,AM,JM=2.0,.8,.8; dt=1e-3; T_CH=4.2
def sdp(P,V,A,Pt,M):
    s=domain_sign(V,A)
    return sign_dp_saturated(P,V,A,Pt,s,M) if is_saturated(V,A,s,M) else sign_dp_unsaturated(P,V,A,Pt,s)
def step(P,V,A,u): return P+3*V+3*A+u, V+2*A+u, A+u
def run(K, refine):
    pl=plan_integer(5.0,dt,VM,AM,JM)
    M=floor(AM/pl.unit_a*(1+1e-12)); VMi=floor(VM/pl.unit_v*(1+1e-12)); Pt7=round(7.0/pl.unit_p)
    P=V=A=Fr(0); kch=round(T_CH/dt); log=[]; arrived=None; vmx=0
    for k in range(20000):
        Pt=pl.P_target if k<kch else Pt7; Mk=pl.A_max if k<kch else M; Vk=pl.V_max if k<kch else VMi
        if k>=kch and P==Pt7 and V==0 and A==0: arrived=k;break
        u,sd,sat,vl=decide(P,V,A,Pt,Mk,Vk)
        u=Fr(u)
        if refine and k>=kch:
            lo=max(Fr(-1),-Mk-A); hi=min(Fr(1),Mk-A)
            if vl: hi=min(hi,u) if V>0 else hi; lo=max(lo,u) if V<0 else lo
            s_lo=sdp(*step(P,V,A,lo),Pt,Mk); s_hi=sdp(*step(P,V,A,hi),Pt,Mk)
            if s_lo!=s_hi and sdp(P,V,A,Pt,Mk)!=0:
                a,b=round(lo*K),round(hi*K)          # integer search on jerk grid J/K
                sa=sdp(*step(P,V,A,Fr(a,K)),Pt,Mk)
                while b-a>1:
                    m=(a+b)//2; sm=sdp(*step(P,V,A,Fr(m,K)),Pt,Mk)
                    if sm==sa: a=m
                    else: b=m
                sb=sdp(*step(P,V,A,Fr(b,K)),Pt,Mk)
                u=Fr(b,K) if sb==0 else Fr(a,K)
        log.append((k,P,V,A,u)); vmx=max(vmx,abs(V))
        P,V,A=step(P,V,A,u)
    tail=log[-2000:]
    box=next((h[0]*dt for h in log[kch:] if abs(h[1]-Pt7)*pl.unit_p<1e-3 and abs(h[2])*pl.unit_v<1e-3 and abs(h[3])*pl.unit_a<1e-3),None)
    return dict(K=K,refine=refine,arrive=arrived and arrived*dt,box_1e3=box,
                tail_p=float(max(abs(h[1]-Pt7) for h in tail)*pl.unit_p) if not arrived else 0.0,
                tail_a=float(max(abs(h[3]) for h in tail)*pl.unit_a) if not arrived else 0.0,
                vmax=float(vmx*pl.unit_v))
for K,ref in [(1,False),(1000,True),(10**6,True)]:
    t0=time.time(); print(run(K,ref),'%.0fs'%(time.time()-t0))
