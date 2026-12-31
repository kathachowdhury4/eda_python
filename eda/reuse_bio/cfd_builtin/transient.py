"""Transient integration (register item 11).

* ``CFLController``: adaptive time step for explicit/semi-implicit CFD (target CFL, viscous Fourier limit, growth
  limit), used by ns2d.NS2D.run(controller=...).
* ``PIController``: error-based step control (Gustafsson PI) for embedded integrators.
* ``rk23``: embedded Bogacki-Shampine RK2(3) with PI step control for ODE systems (lumped models, rotor, battery).
* ``bdf2`` / ``crank_nicolson``: implicit integration of M du/dt + K u = f(t) (transient conduction / FVM / FEA),
  BDF2 with variable step (Grigorieff coefficients) and an error estimate from the BDF1 predictor for adaptivity.
* Newmark-beta for structural dynamics lives in fea.FEModel.newmark.
"""

from __future__ import annotations
from typing import Any as _EDAAny

from collections.abc import Callable
from dataclasses import dataclass

import numpy as np
import scipy.sparse as sps
import scipy.sparse.linalg as spl


@dataclass
class CFLController:
    cfl: float = 0.5
    fourier: float = 0.2
    growth: float = 1.2
    dt_max: float = np.inf
    dt_min: float = 1e-12
    _last: float | None = None

    def next_dt(self: CFLController, ns: _EDAAny) -> float:  # noqa: ANN001
        dt = ns.stable_dt(self.cfl, self.fourier)
        if self._last is not None:
            dt = min(dt, self.growth * self._last)
        dt = float(np.clip(dt, self.dt_min, self.dt_max))
        self._last = dt
        return dt


@dataclass
class PIController:
    tol: float = 1e-6
    order: int = 2
    safety: float = 0.9
    kI: float = 0.3
    kP: float = 0.4
    _e_old: float = 1.0

    def update(self: PIController, dt: float, err: float) -> tuple[bool, float]:
        """Returns (accept, new_dt) from the scaled error estimate err (<= 1 accepts)."""
        err = max(err, 1e-12)
        k = 1.0 / (self.order + 1)
        fac = self.safety * err ** (-self.kI * k) * (self._e_old / err) ** (self.kP * k)
        fac = float(np.clip(fac, 0.2, 5.0))
        if err <= 1.0:
            self._e_old = err
            return True, dt * fac
        return False, dt * min(fac, 0.9)


def rk23(
    f: Callable[[float, np.ndarray], np.ndarray],
    y0: np.ndarray,
    t_span: tuple[float, float],
    rtol: float = 1e-6,
    atol: float = 1e-9,
    dt0: float | None = None,
) -> tuple[np.ndarray, np.ndarray, dict]:
    t, tf = t_span
    y = np.asarray(y0, float).copy()
    dt = dt0 or (tf - t) / 100
    ctl = PIController(order=2)
    ts, ys = [t], [y.copy()]
    k1 = f(t, y)
    nrej = 0
    while t < tf - 1e-14 * abs(tf):
        dt = min(dt, tf - t)
        k2 = f(t + dt / 2, y + dt / 2 * k1)
        k3 = f(t + 3 * dt / 4, y + 3 * dt / 4 * k2)
        yn = y + dt * (2 / 9 * k1 + 1 / 3 * k2 + 4 / 9 * k3)
        k4 = f(t + dt, yn)
        z = y + dt * (7 / 24 * k1 + 1 / 4 * k2 + 1 / 3 * k3 + 1 / 8 * k4)
        sc = atol + rtol * np.maximum(np.abs(y), np.abs(yn))
        err = float(np.sqrt(np.mean(((yn - z) / sc) ** 2)))
        ok, dtn = ctl.update(dt, err)
        if ok:
            t, y, k1 = t + dt, yn, k4
            ts.append(t)
            ys.append(y.copy())
        else:
            nrej += 1
        dt = dtn
    return np.array(ts), np.array(ys), {"steps": len(ts) - 1, "rejected": nrej}


def bdf2(
    M: sps.spmatrix,
    K: sps.spmatrix,
    f: Callable[[float], np.ndarray],
    u0: np.ndarray,
    t_end: float,
    dt0: float,
    tol: float | None = None,
    dt_max: float = np.inf,
) -> tuple[np.ndarray, np.ndarray, dict]:
    """Variable-step BDF2 for M u' + K u = f(t). With tol, the step adapts from |u_BDF2 - u_BDF1|."""
    M, K = sps.csc_matrix(M), sps.csc_matrix(K)
    t, dt = 0.0, dt0
    u_prev, u = None, np.asarray(u0, float).copy()
    ts, us = [0.0], [u.copy()]
    dt_prev = dt
    nrej = 0
    ctl = PIController(tol=1.0, order=2)
    while t < t_end - 1e-14 * t_end:
        dt = min(dt, t_end - t, dt_max)
        # BDF1 step (also the predictor / first step)
        u1 = spl.spsolve(M / dt + K, M @ u / dt + f(t + dt))
        if u_prev is None:
            un, err = u1, 0.0
        else:
            w = dt / dt_prev
            a0 = (1 + 2 * w) / (1 + w)
            a1 = -(1 + w)
            a2 = w * w / (1 + w)
            un = spl.spsolve(a0 * M / dt + K, -(a1 * (M @ u) + a2 * (M @ u_prev)) / dt + f(t + dt))
            err = float(np.abs(un - u1).max() / (tol * max(1.0, np.abs(un).max()))) if tol else 0.0
        dtn = dt
        if tol and u_prev is not None:
            ok, dtn = ctl.update(dt, err)
            if not ok:
                nrej += 1
                dt = dtn
                continue
        t += dt
        u_prev, u, dt_prev = u, un, dt
        ts.append(t)
        us.append(u.copy())
        dt = dtn
    return np.array(ts), np.array(us), {"steps": len(ts) - 1, "rejected": nrej}


def crank_nicolson(
    M: sps.spmatrix, K: sps.spmatrix, f: Callable[[float], np.ndarray], u0: np.ndarray, t_end: float, dt: float
) -> tuple[np.ndarray, np.ndarray]:
    M, K = sps.csc_matrix(M), sps.csc_matrix(K)
    lu = spl.splu((M / dt + 0.5 * K).tocsc())
    u, t = np.asarray(u0, float).copy(), 0.0
    ts, us = [0.0], [u.copy()]
    while t < t_end - 1e-12:
        u = lu.solve((M / dt - 0.5 * K) @ u + 0.5 * (f(t) + f(t + dt)))
        t += dt
        ts.append(t)
        us.append(u.copy())
    return np.array(ts), np.array(us)


def self_check() -> dict:
    # ODE: damped oscillator vs exact
    w0, z = 2.0, 0.1
    ts, ys, info = rk23(
        lambda t, y: np.array([y[1], -2 * z * w0 * y[1] - w0 * w0 * y[0]]),
        np.array([1.0, 0.0]),
        (0, 10),
        rtol=1e-8,
        atol=1e-10,
    )
    wd = w0 * np.sqrt(1 - z * z)
    ex = np.exp(-z * w0 * ts) * (np.cos(wd * ts) + z * w0 / wd * np.sin(wd * ts))
    # heat equation 1D: u_t = u_xx, u(0)=u(1)=0, u0 = sin(pi x): exact exp(-pi^2 t)
    n = 100
    h = 1 / (n + 1)
    x = np.arange(1, n + 1) * h
    K = sps.diags([-np.ones(n - 1), 2 * np.ones(n), -np.ones(n - 1)], [-1, 0, 1]) / h**2
    M = sps.eye(n)
    errs = []
    for dt in (0.02, 0.01, 0.005):
        t2, u2, _ = bdf2(M, K, lambda t: np.zeros(n), np.sin(np.pi * x), 0.2, dt)
        errs.append(abs(u2[-1].max() - np.exp(-(np.pi**2) * 0.2) * np.sin(np.pi * x).max()))
    ta, ua, inf = bdf2(M, K, lambda t: np.zeros(n), np.sin(np.pi * x), 0.2, 1e-4, tol=1e-4)
    return {
        "rk23_max_error": float(np.abs(ys[:, 0] - ex).max()),
        "rk23_steps": info["steps"],
        "bdf2_observed_order": float(np.log(errs[0] / errs[2]) / np.log(4)),
        "bdf2_adaptive_steps": inf["steps"],
        "bdf2_adaptive_error": float(abs(ua[-1].max() - np.exp(-(np.pi**2) * 0.2) * np.sin(np.pi * x).max())),
    }
