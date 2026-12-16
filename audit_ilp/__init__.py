"""Audit 0-1 integer linear programming module for Erdos #643 (t = 3).

Provides an independent HiGHS-based ILP formulation for the weighted audit
objective W(n; a, b) = max 2|E(H)| - a|shadow(H)| - b|D(H)| over avoiding
3-uniform hypergraphs H on [n], implementing the contract in docs/API_Z.md.
"""
from __future__ import annotations

from audit_ilp.api import solve_zhang, zhang_fixed

__all__ = ["zhang_fixed", "solve_zhang"]
