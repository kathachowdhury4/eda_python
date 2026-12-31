"""Speed profile next to a wall: friction speed from the speed at a known distance (Spalding, J. Appl. Mech. 28
(1961)), and the matching heat transfer (Kader, Int. J. Heat Mass Transfer 24 (1981))."""

from __future__ import annotations

import numpy as np

KAPPA, E = 0.41, 9.793


def _table() -> tuple[np.ndarray, np.ndarray]:
    up = np.linspace(0, 40, 8001)
    ku = KAPPA * up
    yp = up + (np.exp(ku) - 1 - ku - ku**2 / 2 - ku**3 / 6) / E
    return np.log1p(up * yp), yp


_RE, _YP = _table()


def wall_units(speed: np.ndarray, dist: np.ndarray, nu: float) -> np.ndarray:
    """Distance to the wall in wall units, y+ = u_tau y / nu."""
    return np.interp(np.log1p(np.abs(speed) * dist / nu), _RE, _YP)


def wall_viscosity(speed: np.ndarray, dist: np.ndarray, nu: float) -> np.ndarray:
    """Viscosity that gives the true wall friction when used with the straight-line speed gradient (>= nu)."""
    yp = wall_units(speed, dist, nu)
    re = np.maximum(np.abs(speed) * dist / nu, 1e-30)
    return nu * np.maximum(yp * yp / re, 1.0)


def wall_conductance(yp: np.ndarray, pr: float) -> np.ndarray:
    """Factor on the molecular conductance k / y for the heat flux through the layer next to the wall (>= 1)."""
    y = np.maximum(yp, 1e-6)
    beta = (3.85 * pr ** (1 / 3) - 1.3) ** 2 + 2.12 * np.log(pr)
    g = 0.01 * (pr * y) ** 4 / (1 + 5 * pr**3 * y)
    tp = pr * y * np.exp(-g) + (2.12 * np.log1p(y) + beta) * np.exp(-1 / np.maximum(g, 1e-30))
    return np.maximum(pr * y / np.maximum(tp, 1e-30), 1.0)


_UP = np.linspace(0, 40, 8001)


def layer_viscosity(y1: np.ndarray, y2: np.ndarray) -> np.ndarray:
    """Effective viscosity over the molecular one between two distances (wall units) of the same wall layer."""
    lo, hi = np.minimum(y1, y2), np.maximum(y1, y2)
    hi = np.maximum(hi, lo * 1.02 + 0.02)
    return (hi - lo) / np.maximum(np.interp(hi, _YP, _UP) - np.interp(lo, _YP, _UP), 1e-30)
