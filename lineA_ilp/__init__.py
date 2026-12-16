"""Line A 0-1 integer linear programming module for Erdos #643 (t = 3).

This package provides the HiGHS-based ILP formulation of the forbidden-configuration
avoidance problem on 3-uniform hypergraphs and exposes the three required API
entry points from `lineA_ilp.api`.
"""
from __future__ import annotations

from lineA_ilp.api import feasible_fixed, solve_exists, solve_max

__all__ = ["feasible_fixed", "solve_max", "solve_exists"]
