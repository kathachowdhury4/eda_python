"""Turbulence transport models (register item 8).

RANS (transported):
  * standard k-epsilon (Launder & Spalding 1974) with log-law wall functions,
  * k-omega SST (Menter 2003: blending F1/F2, SST limiter, production limiter), integrated to the wall (y+ ~ 1).
LES (algebraic sub-grid):
  * Smagorinsky with van Driest damping, WALE (Nicoud & Ducros 1999).
Use:
  * ``channel(model, Re_tau)``: fully developed channel flow, implicit 1D solve on a wall-clustered grid - the
    verification case (log law, DNS Moser-Kim-Mansour Re_tau = 395 centreline U+ = 20.1 within the model's accuracy),
  * ``KEpsilon2D`` / ``SST2D`` / ``Smagorinsky`` / ``WALE``: plug into ns2d.NS2D(turbulence=...) - each provides
    nu_t(ns) and (for RANS) advance(ns, dt) with point-implicit sinks for robustness.
"""

from __future__ import annotations
from typing import Any as _EDAAny

from dataclasses import dataclass, field

import numpy as np
from scipy.linalg import solve_banded

KAPPA, E_WALL = 0.41, 9.0
# k-epsilon
CMU, C1E, C2E, SIGK, SIGE = 0.09, 1.44, 1.92, 1.0, 1.3
# SST
A1, BETA_STAR = 0.31, 0.09
SST1 = {"sk": 0.85, "sw": 0.5, "beta": 0.075, "gamma": 5 / 9}
SST2 = {"sk": 1.0, "sw": 0.856, "beta": 0.0828, "gamma": 0.44}


# ---- 1D channel (verification) ----------------------------------------------------------------------------------------
def _grid(n: int, stretch: float = 3.0) -> np.ndarray:
    s = np.linspace(0, 1, n)
    return 1 - np.tanh(stretch * (1 - s)) / np.tanh(stretch)  # 0 (wall) .. 1 (centre), clustered at the wall


def _diffusion_matrix(y: np.ndarray, gam: np.ndarray) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Tridiagonal coefficients of d/dy(gam d/dy) on a non-uniform grid (interior nodes)."""
    n = len(y)
    a, b, c = np.zeros(n), np.zeros(n), np.zeros(n)
    for i in range(1, n - 1):
        hm, hp = y[i] - y[i - 1], y[i + 1] - y[i]
        gm, gp = 0.5 * (gam[i] + gam[i - 1]), 0.5 * (gam[i] + gam[i + 1])
        w = 2.0 / (hm + hp)
        a[i], c[i] = w * gm / hm, w * gp / hp
        b[i] = -(a[i] + c[i])
    return a, b, c


def _solve_tri(a: np.ndarray, b: np.ndarray, c: np.ndarray, r: np.ndarray) -> np.ndarray:
    ab = np.zeros((3, len(b)))
    ab[0, 1:] = c[:-1]
    ab[1] = b
    ab[2, :-1] = a[1:]
    return solve_banded((1, 1), ab, r)


def channel(
    model: str = "sst",
    Re_tau: float = 395.0,
    n: int = 121,
    iters: int = 20000,
    tol: float = 1e-9,
    dt: float | None = None,
) -> dict:
    """Half channel y in [0, 1] (wall at 0, symmetry at 1), nu = 1/Re_tau, dp/dx = -1 (u_tau = 1)."""
    nu = 1.0 / Re_tau
    y = _grid(n, 3.5 if model == "sst" else 2.0)
    u = np.minimum(y * Re_tau, 1 / KAPPA * np.log(1 + Re_tau * np.maximum(y, 1e-12)) + 5.0)
    k = np.full(n, 1.0)
    w = np.full(n, 10.0)
    eps = np.full(n, 1.0)
    dt = float(dt) if dt is not None else (0.05 if model == "sst" else 1.0)  # SST needs a smaller pseudo-step
    return _iterate_channel(Re_tau, model, n, iters, nu, y, u, k, w, eps, dt, tol)


# ---- 2D models for ns2d ------------------------------------------------------------------------------------------------
def _grads(ns: _EDAAny) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:  # noqa: ANN001
    uc, vc = ns.cell_velocity()
    return (
        np.gradient(uc, ns.hx, axis=0),
        np.gradient(uc, ns.hy, axis=1),
        np.gradient(vc, ns.hx, axis=0),
        np.gradient(vc, ns.hy, axis=1),
    )


def wall_distance(ns: _EDAAny) -> np.ndarray:  # noqa: ANN001
    """Distance from cell centres to the nearest wall side or solid cell."""
    from scipy.ndimage import distance_transform_edt

    X, Y = np.meshgrid(ns.xc, ns.yc, indexing="ij")
    d = np.full(X.shape, np.inf)
    for side, dist in (("W", X), ("E", ns.Lx - X), ("S", Y), ("N", ns.Ly - Y)):
        if ns.bc[side].kind in ("wall", "moving"):
            d = np.minimum(d, dist)
    if ns.solid.any():
        d = np.minimum(d, distance_transform_edt(~ns.solid, sampling=(ns.hx, ns.hy)) - 0.5 * min(ns.hx, ns.hy))
    d[~np.isfinite(d)] = max(ns.Lx, ns.Ly)
    return np.maximum(d, 0.5 * min(ns.hx, ns.hy))


@dataclass
class Smagorinsky:
    cs: float = 0.17
    van_driest: bool = True

    def nu_t(self: Smagorinsky, ns: _EDAAny) -> np.ndarray:  # noqa: ANN001
        ux, uy, vx, vy = _grads(ns)
        S = np.sqrt(2 * ux**2 + 2 * vy**2 + (uy + vx) ** 2)
        delta = np.sqrt(ns.hx * ns.hy)
        L = self.cs * delta
        if self.van_driest:
            d = wall_distance(ns)
            utau = np.sqrt(ns.nu * np.maximum(S.max(), 1e-12))
            L = np.minimum(L, KAPPA * d) * (1 - np.exp(-d * utau / ns.nu / 26.0))
        return L * L * S


@dataclass
class WALE:
    cw: float = 0.5

    def nu_t(self: WALE, ns: _EDAAny) -> np.ndarray:  # noqa: ANN001
        ux, uy, vx, vy = _grads(ns)
        g = np.array([[ux, uy], [vx, vy]])  # g_ij = du_i/dx_j
        g2 = np.einsum("ik...,kj...->ij...", g, g)
        tr = (g2[0, 0] + g2[1, 1]) / 3
        Sd = 0.5 * (g2 + np.swapaxes(g2, 0, 1))
        Sd[0, 0] -= tr
        Sd[1, 1] -= tr
        S = 0.5 * (g + np.swapaxes(g, 0, 1))
        SS = (S**2).sum(axis=(0, 1))
        SdSd = (Sd**2).sum(axis=(0, 1))
        delta = np.sqrt(ns.hx * ns.hy)
        return (self.cw * delta) ** 2 * SdSd**1.5 / (SS**2.5 + SdSd**1.25 + 1e-30)


@dataclass
class KEpsilon2D:
    k_in: float = 1e-3
    eps_in: float = 1e-4
    k: np.ndarray | None = None
    eps: np.ndarray | None = None
    _d: np.ndarray | None = field(default=None, repr=False)

    def _init(self: KEpsilon2D, ns: _EDAAny) -> None:  # noqa: ANN001
        if self.k is None:
            self.k = np.full((ns.nx, ns.ny), self.k_in)
            self.eps = np.full((ns.nx, ns.ny), self.eps_in)
            self._d = wall_distance(ns)

    def nu_t(self: KEpsilon2D, ns: _EDAAny) -> np.ndarray:  # noqa: ANN001
        self._init(ns)
        return np.minimum(CMU * self.k**2 / np.maximum(self.eps, 1e-14), 1e4 * ns.nu)

    def advance(self: KEpsilon2D, ns: _EDAAny, dt: float) -> None:  # noqa: ANN001
        self._init(ns)
        ux, uy, vx, vy = _grads(ns)
        S2 = 2 * ux**2 + 2 * vy**2 + (uy + vx) ** 2
        nut = self.nu_t(ns)
        P = nut * S2
        inlet = {s: (self.k_in if ns.bc[s].kind == "inlet" else None) for s in "WESN"}
        k = ns.advect_diffuse(self.k, ns.nu + nut / SIGK, dt, inlet, source=P)
        inl_e = {s: (self.eps_in if ns.bc[s].kind == "inlet" else None) for s in "WESN"}
        e = ns.advect_diffuse(
            self.eps, ns.nu + nut / SIGE, dt, inl_e, source=C1E * P * self.eps / np.maximum(self.k, 1e-14)
        )
        k = k / (1 + dt * self.eps / np.maximum(self.k, 1e-14))  # point-implicit sinks
        e = e / (1 + dt * C2E * self.eps / np.maximum(self.k, 1e-14))
        # log-law wall functions in wall-adjacent cells
        uc, vc = ns.cell_velocity()
        speed = np.sqrt(uc**2 + vc**2)
        near = self._d < 0.75 * min(ns.hx, ns.hy) + 1e-12
        yp = self._d[near]
        utau = np.maximum(
            speed[near]
            * KAPPA
            / np.log(np.maximum(E_WALL * yp * np.sqrt(np.sqrt(CMU) * np.maximum(k[near], 1e-14)) / ns.nu, 1.01)),
            1e-8,
        )
        k[near] = utau**2 / np.sqrt(CMU)
        e[near] = utau**3 / (KAPPA * yp)
        self.k, self.eps = np.maximum(k, 1e-12), np.maximum(e, 1e-12)


@dataclass
class SST2D:
    k_in: float = 1e-3
    w_in: float = 1.0
    k: np.ndarray | None = None
    w: np.ndarray | None = None
    _d: np.ndarray | None = field(default=None, repr=False)

    def _init(self: SST2D, ns: _EDAAny) -> None:  # noqa: ANN001
        if self.k is None:
            self.k = np.full((ns.nx, ns.ny), self.k_in)
            self.w = np.full((ns.nx, ns.ny), self.w_in)
            self._d = wall_distance(ns)

    def _blend(self: SST2D, ns: _EDAAny) -> tuple[_EDAAny, ...]:  # noqa: ANN001, ANN202
        d, k, w, nu = self._d, self.k, self.w, ns.nu
        gk = np.gradient(k, ns.hx, axis=0) * np.gradient(w, ns.hx, axis=0) + np.gradient(
            k, ns.hy, axis=1
        ) * np.gradient(w, ns.hy, axis=1)
        cd = np.maximum(2 * SST2["sw"] / w * gk, 1e-10)
        arg1 = np.minimum(
            np.maximum(np.sqrt(k) / (BETA_STAR * w * d), 500 * nu / (d * d * w)), 4 * SST2["sw"] * k / (cd * d * d)
        )
        arg2 = np.maximum(2 * np.sqrt(k) / (BETA_STAR * w * d), 500 * nu / (d * d * w))
        return np.tanh(arg1**4), np.tanh(arg2**2), gk

    def nu_t(self: SST2D, ns: _EDAAny) -> np.ndarray:  # noqa: ANN001
        self._init(ns)
        _, F2, _ = self._blend(ns)
        ux, uy, vx, vy = _grads(ns)
        S = np.sqrt(2 * ux**2 + 2 * vy**2 + (uy + vx) ** 2)
        return np.minimum(A1 * self.k / np.maximum(A1 * self.w, S * F2), 1e4 * ns.nu)

    def advance(self: SST2D, ns: _EDAAny, dt: float) -> None:  # noqa: ANN001
        self._init(ns)
        F1, F2, gk = self._blend(ns)
        bl = lambda key: F1 * SST1[key] + (1 - F1) * SST2[key]  # noqa: E731
        ux, uy, vx, vy = _grads(ns)
        S2 = 2 * ux**2 + 2 * vy**2 + (uy + vx) ** 2
        nut = self.nu_t(ns)
        P = np.minimum(nut * S2, 10 * BETA_STAR * self.k * self.w)
        kin = {s: (self.k_in if ns.bc[s].kind == "inlet" else None) for s in "WESN"}
        win = {s: (self.w_in if ns.bc[s].kind == "inlet" else None) for s in "WESN"}
        k = ns.advect_diffuse(self.k, ns.nu + bl("sk") * nut, dt, kin, source=P)
        w = ns.advect_diffuse(
            self.w,
            ns.nu + bl("sw") * nut,
            dt,
            win,
            source=bl("gamma") * S2 + 2 * (1 - F1) * SST2["sw"] / self.w * np.maximum(gk, 0),
        )
        k = k / (1 + dt * BETA_STAR * self.w)
        w = w / (1 + dt * bl("beta") * self.w)
        near = self._d < 0.75 * min(ns.hx, ns.hy) + 1e-12
        w[near] = 6 * ns.nu / (SST1["beta"] * self._d[near] ** 2)  # Menter wall value at the first cell
        self.k, self.w = np.maximum(k, 1e-12), np.maximum(w, 1e-8)


def self_check() -> dict:
    sst = channel("sst", 395.0)
    ke = channel("ke", 2000.0, n=81)
    return {
        "sst_Re395_U_centre_plus": sst["U_centre_plus"],
        "sst_loglaw_dev": sst["loglaw_max_rel_dev"],
        "ke_Re2000_loglaw_dev": ke["loglaw_max_rel_dev"],
        "ke_U_centre_plus": ke["U_centre_plus"],
        "dns_Re395_U_centre_plus": 20.13,
    }


def _iterate_channel(Re_tau: _EDAAny, model: _EDAAny, n: _EDAAny, iters: _EDAAny, nu: _EDAAny, y: _EDAAny, u: _EDAAny, k: _EDAAny, w: _EDAAny, eps: _EDAAny, dt: _EDAAny, tol: _EDAAny) -> dict[str, _EDAAny]:
    if model == "ke":
        yw = y[1]  # wall-function node
    for it in range(iters):
        dudy = np.gradient(u, y)
        if model == "sst":
            d = np.maximum(y, 1e-12)
            arg1 = np.minimum(
                np.maximum(np.sqrt(k) / (BETA_STAR * w * d), 500 * nu / (d * d * w)),
                4
                * SST2["sw"]
                * k
                / (np.maximum(2 * SST2["sw"] / w * np.gradient(k, y) * np.gradient(w, y), 1e-10) * d * d),
            )
            F1 = np.tanh(arg1**4)
            arg2 = np.maximum(2 * np.sqrt(k) / (BETA_STAR * w * d), 500 * nu / (d * d * w))
            F2 = np.tanh(arg2**2)
            bl = lambda key: F1 * SST1[key] + (1 - F1) * SST2[key]  # noqa: B023, E731
            nut = A1 * k / np.maximum(A1 * w, np.abs(dudy) * F2)
            P = np.minimum(nut * dudy**2, 10 * BETA_STAR * k * w)
            # k
            a, b, c = _diffusion_matrix(y, nu + bl("sk") * nut)
            B = 1 / dt - b + BETA_STAR * w
            r = k / dt + P
            a_, b_, c_ = -a, B, -c
            b_[0], c_[0], r[0] = 1.0, 0.0, 0.0
            a_[-1], b_[-1], r[-1] = -1.0, 1.0, 0.0
            k = np.maximum(_solve_tri(a_, b_, c_, r), 1e-14)
            # omega
            cross = 2 * (1 - F1) * SST2["sw"] / w * np.gradient(k, y) * np.gradient(w, y)
            a, b, c = _diffusion_matrix(y, nu + bl("sw") * nut)
            B = 1 / dt - b + bl("beta") * w
            r = w / dt + bl("gamma") / np.maximum(nut, 1e-14) * P + np.maximum(cross, 0)
            a_, b_, c_ = -a, B, -c
            b_[0], c_[0], r[0] = 1.0, 0.0, 60 * nu / (SST1["beta"] * y[1] ** 2)
            a_[-1], b_[-1], r[-1] = -1.0, 1.0, 0.0
            w = np.maximum(_solve_tri(a_, b_, c_, r), 1e-10)
            nut = A1 * k / np.maximum(A1 * w, np.abs(dudy) * F2)
        elif model == "ke":
            nut = CMU * k * k / np.maximum(eps, 1e-14)
            P = nut * dudy**2
            # wall-function node 1
            utau = 1.0
            a, b, c = _diffusion_matrix(y, nu + nut / SIGK)
            B = 1 / dt - b + eps / np.maximum(k, 1e-14)
            r = k / dt + P
            a_, b_, c_ = -a, B, -c
            b_[0], c_[0], r[0] = 1.0, 0.0, 0.0
            a_[1], b_[1], c_[1], r[1] = 0.0, 1.0, 0.0, utau**2 / np.sqrt(CMU)
            a_[-1], b_[-1], r[-1] = -1.0, 1.0, 0.0
            k = np.maximum(_solve_tri(a_, b_, c_, r), 1e-14)
            a, b, c = _diffusion_matrix(y, nu + nut / SIGE)
            B = 1 / dt - b + C2E * eps / np.maximum(k, 1e-14)
            r = eps / dt + C1E * P * eps / np.maximum(k, 1e-14)
            a_, b_, c_ = -a, B, -c
            b_[0], c_[0], r[0] = 1.0, 0.0, 0.0
            a_[1], b_[1], c_[1], r[1] = 0.0, 1.0, 0.0, utau**3 / (KAPPA * yw)
            a_[-1], b_[-1], r[-1] = -1.0, 1.0, 0.0
            eps = np.maximum(_solve_tri(a_, b_, c_, r), 1e-14)
            nut = CMU * k * k / eps
        else:
            raise ValueError(model)
        # momentum: d/dy((nu + nut) du/dy) + 1 = 0
        a, b, c = _diffusion_matrix(y, nu + nut)
        a_, b_, c_ = -a, 1 / dt - b, -c
        r = u / dt + 1.0
        b_[0], c_[0], r[0] = 1.0, 0.0, 0.0
        if model == "ke":  # log-law at the first node
            a_[1], b_[1], c_[1], r[1] = 0.0, 1.0, 0.0, 1 / KAPPA * np.log(E_WALL * yw * Re_tau)
        a_[-1], b_[-1], r[-1] = -1.0, 1.0, 0.0
        un = _solve_tri(a_, b_, c_, r)
        ch = np.abs(un - u).max()
        u = un
        if it > 50 and ch < tol:
            break
    yp, up = y * Re_tau, u
    sel = (yp > 30) & (yp < 0.3 * Re_tau)
    loglaw = 1 / KAPPA * np.log(yp[sel]) + 5.2
    return {
        "y_plus": yp,
        "u_plus": up,
        "nu_t": nut,
        "k": k,
        "iterations": it,
        "U_centre_plus": float(u[-1]),
        "loglaw_max_rel_dev": float(np.abs(up[sel] - loglaw).max() / loglaw.max()) if sel.any() else float("nan"),
        "bulk_U_plus": float(np.trapezoid(u, y)),
    }


