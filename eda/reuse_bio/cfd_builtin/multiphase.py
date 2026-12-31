"""Multiphase transport (register item 9).

* ``VOF``: two-phase volume-of-fluid for ns2d - bounded MUSCL advection of the volume fraction with algebraic
  interface compression (Weller), mixture density/viscosity, variable-coefficient pressure projection, gravity and
  continuum-surface-force surface tension (Brackbill). Verification: dam break front position (Martin & Moyce 1952).
* ``drift_flux_1d``: dispersed-phase settling with the Richardson-Zaki hindered-settling flux (Kynch theory),
  Godunov flux for the non-convex flux function; verification: mass conservation and the Kynch shock speed.
* The Lagrangian particle model (geometry_solver.physics3d) remains available for dilute dispersed phases.
"""

from __future__ import annotations
from typing import Any as _EDAAny

from dataclasses import dataclass

import numpy as np


@dataclass
class VOF:
    rho1: float = 1000.0  # phase 1 (alpha = 1), e.g. water
    rho2: float = 1.0  # phase 2, e.g. air
    mu1: float = 1e-3
    mu2: float = 1.8e-5
    sigma: float = 0.0  # surface tension N/m
    c_compress: float = 1.0
    alpha: np.ndarray | None = None

    def rho_mu(self: VOF, ns: _EDAAny) -> tuple[np.ndarray, np.ndarray]:  # noqa: ANN001
        a = np.clip(self.alpha, 0, 1)
        return a * self.rho1 + (1 - a) * self.rho2, a * self.mu1 + (1 - a) * self.mu2

    def advance(self: VOF, ns: _EDAAny, dt: float) -> None:  # noqa: ANN001
        a = ns.advect_diffuse(self.alpha, 0.0, dt)
        # interface compression: -div(u_r a (1 - a)), u_r = c |u| n
        gx, gy = np.gradient(self.alpha, ns.hx, ns.hy)
        mag = np.sqrt(gx**2 + gy**2) + 1e-12
        nxv, nyv = gx / mag, gy / mag
        uc, vc = ns.cell_velocity()
        speed = np.sqrt(uc**2 + vc**2)
        w = self.alpha * (1 - self.alpha)
        fx = self.c_compress * speed * nxv * w
        fy = self.c_compress * speed * nyv * w
        Fx = np.zeros((ns.nx + 1, ns.ny))
        Fy = np.zeros((ns.nx, ns.ny + 1))
        Fx[1:-1] = 0.5 * (fx[:-1] + fx[1:])
        Fy[:, 1:-1] = 0.5 * (fy[:, :-1] + fy[:, 1:])
        a -= dt * ((Fx[1:] - Fx[:-1]) / ns.hx + (Fy[:, 1:] - Fy[:, :-1]) / ns.hy)
        self.alpha = np.clip(a, 0.0, 1.0)

    def surface_tension(self: VOF, ns: _EDAAny) -> tuple[np.ndarray, np.ndarray]:  # noqa: ANN001
        """CSF body force sigma * kappa * grad(alpha) / rho at cell centres."""
        gx, gy = np.gradient(self.alpha, ns.hx, ns.hy)
        mag = np.sqrt(gx**2 + gy**2) + 1e-12
        kappa = -(np.gradient(gx / mag, ns.hx, axis=0) + np.gradient(gy / mag, ns.hy, axis=1))
        r, _ = self.rho_mu(ns)
        return self.sigma * kappa * gx / r, self.sigma * kappa * gy / r

    def volume(self: VOF, ns: _EDAAny) -> float:  # noqa: ANN001
        return float(self.alpha.sum() * ns.hx * ns.hy)


MARTIN_MOYCE = (
    np.array([0.41, 0.84, 1.19, 1.43, 1.63, 1.83, 1.98, 2.20, 2.32, 2.51]),
    np.array([1.11, 1.22, 1.44, 1.67, 1.89, 2.11, 2.33, 2.56, 2.78, 3.00]),
)


def dam_break(a: float = 0.05715, n_per_a: int = 16, T_end: float = 2.0) -> dict:
    """Water column a x 2a collapsing in a 4a-wide x 2.5a tank; front position Z = x/a vs T = t sqrt(2 g / a)."""
    from .ns2d import BC, NS2D

    g = 9.81
    Lx, Ly = 4 * a, 2.5 * a
    nx, ny = 4 * n_per_a, int(2.5 * n_per_a)
    vof = VOF()
    ns = NS2D(
        Lx,
        Ly,
        nx,
        ny,
        1e-6,
        {"W": BC("slip"), "E": BC("slip"), "S": BC("slip"), "N": BC("slip")},
        gravity=(0.0, -g),
        multiphase=vof,
    )
    X, Y = np.meshgrid(ns.xc, ns.yc, indexing="ij")
    vof.alpha = ((X < a) & (Y < 2 * a)).astype(float)
    V0 = vof.volume(ns)
    t_end = T_end / np.sqrt(2 * g / a)
    Ts, Zs = [], []
    while ns.t < t_end - 1e-12:
        dt = min(ns.stable_dt(0.25), t_end - ns.t, 0.25 * min(ns.hx, ns.hy) / np.sqrt(g * 2 * a))
        ns.step(dt)
        front = np.where(vof.alpha[:, 0] > 0.5)[0]
        Ts.append(ns.t * np.sqrt(2 * g / a))
        Zs.append((front.max() + 1) * ns.hx / a if len(front) else 0.0)
    Ts, Zs = np.array(Ts), np.array(Zs)
    sel = MARTIN_MOYCE[0] <= Ts.max()
    zi = np.interp(MARTIN_MOYCE[0][sel], Ts, Zs)
    return {
        "T": Ts,
        "Z": Zs,
        "volume_change": abs(vof.volume(ns) - V0) / V0,
        "max_rel_dev_vs_martin_moyce": float(np.abs(zi - MARTIN_MOYCE[1][sel]).max() / MARTIN_MOYCE[1][sel].max()),
    }


def drift_flux_1d(
    H: float = 1.0, n: int = 200, phi0: float = 0.2, v_t: float = 1e-3, n_rz: float = 4.65, t_end: float = 400.0
) -> dict:
    """Batch settling column: phi_t + d/dz [v_t phi (1 - phi)^n] = 0 (downwards), Godunov flux."""
    z = (np.arange(n) + 0.5) * H / n
    dz = H / n
    phi = np.full(n, phi0)
    f = lambda p: v_t * p * (1 - p) ** n_rz  # noqa: E731
    pm = 1 / (1 + n_rz)  # flux maximum
    t = 0.0
    m0 = phi.sum() * dz
    while t < t_end:
        dt = min(0.4 * dz / (v_t * 1.0), t_end - t)
        # Godunov flux at interfaces for downward settling: flux from cell i+1 (above) into cell i (below)
        up, lo = phi[1:], phi[:-1]  # upper cell, lower cell
        # Godunov: upstream state = upper cell (settling is downward)
        fG = np.where(
            up <= lo, np.minimum(f(up), f(lo)), np.where((lo < pm) & (pm < up), f(pm), np.maximum(f(up), f(lo)))
        )
        F = np.zeros(n + 1)
        F[1:-1] = fG  # downward flux through interior interfaces (positive = down)
        phi = phi + dt / dz * (F[1:] - F[:-1])
        phi = np.clip(phi, 0, 0.64)
        t += dt
    above = np.where(phi > 0.5 * phi0)[0]
    top = z[above.max()] if len(above) else 0.0
    kynch_speed = v_t * (1 - phi0) ** n_rz  # clear-water interface speed (shock from 0 to phi0)
    return {
        "interface_height": float(top + 0.5 * dz),
        "kynch_prediction": float(H - kynch_speed * t_end),
        "mass_error": float(abs(phi.sum() * dz - m0) / m0),
        "phi": phi,
        "z": z,
    }


def self_check() -> dict:
    db = dam_break(n_per_a=12, T_end=2.0)
    df = drift_flux_1d()
    return {
        "dam_break_max_rel_dev": db["max_rel_dev_vs_martin_moyce"],
        "dam_break_volume_change": db["volume_change"],
        "settling_interface": df["interface_height"],
        "kynch_interface": df["kynch_prediction"],
        "settling_mass_error": df["mass_error"],
    }
