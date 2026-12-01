"""jerk_planner — Koh, Aum, Cho (1999) 위상공간 최소시간 운동계획 파이썬 구현.

모듈
  kinematics        정확 적분, 한계값, 구간 유틸리티
  landing_surface   논문 식 (11)-(13), (19)-(21) 착륙면
  realtime_planner  논문 3장 Step 1~5 실시간 저크 결정 (Fig. 3)
  analytic          일반 종단상태용 해석적 7구간 후보해
  lp_planner        일반 종단상태용 LP 수치 대비해
"""
from .kinematics import Limits, Segment, propagate, sample_segments, segment_peaks
from .landing_surface import landing_surface, landing_domain_jerk, phi_saturated, phi_unsaturated
from .realtime_planner import RealTimePlanner, JerkDecision
from .analytic import closed_displacement, solve_seven_phase
from .lp_planner import solve_fixed_time, solve_short_time

__all__ = ["Limits", "Segment", "propagate", "sample_segments", "segment_peaks",
           "landing_surface", "landing_domain_jerk", "phi_saturated", "phi_unsaturated",
           "RealTimePlanner", "JerkDecision", "closed_displacement", "solve_seven_phase",
           "solve_fixed_time", "solve_short_time"]
__version__ = "1.0.0"
