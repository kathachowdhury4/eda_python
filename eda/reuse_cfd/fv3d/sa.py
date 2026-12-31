"""Spalart-Allmaras one-equation model terms (Spalart and Allmaras, Rech. Aerosp. 1 (1994); standard constants, no
trip term, S-tilde limited at 0.3 Omega), shared by the 3-D solver and the 1-D channel validation, plus a
wall-resolved fully developed channel solver used to validate the model:

  0 = 1 + d/dy[(nu + nu_t) dU/dy]                                   (u_tau = 1, half-height h = 1, nu = 1/Re_tau)
  0 = cb1 S~ nt - cw1 fw (nt/y)^2 + (1/sigma)[d/dy((nu + nt) dnt/dy) + cb2 (dnt/dy)^2]

Validation targets: skin friction vs Dean's correlation Cf = 0.073 Re_m^-0.25 (Dean, J. Fluids Eng. 100 (1978),
Re_m = 2 h U_b / nu) and the log law U+ = ln(y+)/kappa + B with kappa = 0.41 and B in [4.9, 5.5].
"""

from __future__ import annotations

import numpy as np
from scipy.linalg import solve_banded

SA = {"cb1": 0.1355, "cb2": 0.622, "sigma": 2 / 3, "kappa": 0.41, "cw2": 0.3, "cw3": 2.0, "cv1": 7.1}
SA["cw1"] = SA["cb1"] / SA["kappa"] ** 2 + (1 + SA["cb2"]) / SA["sigma"]


def fv1(nt: np.ndarray, nu: float) -> np.ndarray:
    chi = np.maximum(nt, 0) / nu
    return chi**3 / (chi**3 + SA["cv1"] ** 3)


def nu_t(nt: np.ndarray, nu: float) -> np.ndarray:
    return np.maximum(nt, 0) * fv1(nt, nu)


def source_terms(nt: np.ndarray, Omega: np.ndarray, d: np.ndarray, nu: float) -> tuple[np.ndarray, np.ndarray]:
    """Return (production, destruction coefficient D) so that the source is production - D * nt."""
    nt = np.maximum(nt, 0)
    d = np.maximum(d, 1e-14)
    chi = nt / nu
    f1 = fv1(nt, nu)
    fv2 = 1 - chi / (1 + chi * f1)
    St = np.maximum(Omega + nt * fv2 / (SA["kappa"] ** 2 * d**2), 0.3 * Omega)
    r = np.minimum(nt / np.maximum(St * SA["kappa"] ** 2 * d**2, 1e-300), 10.0)
    g = r + SA["cw2"] * (r**6 - r)
    fw = g * ((1 + SA["cw3"] ** 6) / (g**6 + SA["cw3"] ** 6)) ** (1 / 6)
    return SA["cb1"] * St * nt, SA["cw1"] * fw * nt / d**2


def _tridiag(lo: np.ndarray, di: np.ndarray, up: np.ndarray, rhs: np.ndarray) -> np.ndarray:
    ab = np.zeros((3, len(di)))
    ab[0, 1:], ab[1], ab[2, :-1] = up[:-1], di, lo[1:]
    return solve_banded((1, 1), ab, rhs)


def channel(Re_tau: float = 590.0, n: int = 160, iters: int = 40000, tol: float = 1e-11) -> dict:
    """Fully developed channel, half height 1, u_tau = 1; wall at y = 0 (Dirichlet), centreline symmetry."""
    nu = 1.0 / Re_tau
    s = np.linspace(0, 1, n + 1)
    y = 1 - np.tanh(3.0 * (1 - s)) / np.tanh(3.0)  # clustered at the wall
    U = np.minimum(y * Re_tau, 2.5 * np.log1p(y * Re_tau) + 5.0)
    nt = np.maximum(SA["kappa"] * y * (1 - y), 1e-12) * 1.0
    dy = np.diff(y)
    hc = 0.5 * (dy[:-1] + dy[1:])
    it = 0
    for it in range(iters):  # noqa: B007 -- iteration count reported
        # momentum: d/dy(nu_eff dU/dy) = -1, U(0)=0, dU/dy(1)=0
        ne = nu + nu_t(nt, nu)
        nf = 0.5 * (ne[1:] + ne[:-1])
        m = n  # unknowns U[1..n]
        lo, di, up, rhs = np.zeros(m), np.zeros(m), np.zeros(m), -np.r_[hc, 0.5 * dy[-1]]
        aw, ae = nf[:-1] / dy[:-1], nf[1:] / dy[1:]
        lo[:-1], di[:-1], up[:-1] = aw, -(aw + ae), ae
        lo[-1], di[-1] = nf[-1] / dy[-1], -nf[-1] / dy[-1]
        lo[0] = 0.0
        U_new = np.r_[0.0, _tridiag(np.r_[0.0, lo[1:]], di, up, rhs)]
        U = 0.5 * U_new + 0.5 * U
        # SA: implicit diffusion and destruction, explicit production and cb2 term
        Om = np.abs(np.gradient(U, y))
        prod, D = source_terms(nt, Om, np.minimum(y, 2 - y), nu)
        dnt = np.gradient(nt, y)
        nfd = (nu + 0.5 * (nt[1:] + nt[:-1])) / SA["sigma"]
        aw, ae = nfd[:-1] / dy[:-1], nfd[1:] / dy[1:]
        lo, di, up = np.zeros(n), np.zeros(n), np.zeros(n)
        rhs = np.zeros(n)
        lo[:-1], di[:-1], up[:-1] = aw, -(aw + ae) - D[1:-1] * hc, ae
        rhs[:-1] = -(prod[1:-1] + SA["cb2"] / SA["sigma"] * dnt[1:-1] ** 2) * hc
        lo[-1] = nfd[-1] / dy[-1]
        di[-1] = -nfd[-1] / dy[-1] - D[-1] * 0.5 * dy[-1]
        rhs[-1] = -(prod[-1] + SA["cb2"] / SA["sigma"] * dnt[-1] ** 2) * 0.5 * dy[-1]
        nt_new = np.r_[0.0, np.maximum(_tridiag(np.r_[0.0, lo[1:]], di, up, rhs), 0.0)]
        change = float(np.abs(nt_new - nt).max() / max(nt.max(), 1e-300))
        nt = 0.3 * nt_new + 0.7 * nt
        if change < tol:
            break
    Ub = float(np.trapezoid(U, y))
    Re_m = 2 * Ub * Re_tau
    cf = 2 / Ub**2
    cf_dean = 0.073 * Re_m**-0.25
    yp, Up = y * Re_tau, U
    sel = (yp > 50) & (yp < 0.2 * Re_tau)
    slope, B = np.polyfit(np.log(yp[sel]), Up[sel], 1)
    return {"Re_tau": Re_tau, "U_bulk_plus": Ub, "U_centre_plus": float(U[-1]), "Re_m": Re_m, "cf": cf,
            "cf_dean": cf_dean, "cf_rel_error": abs(cf - cf_dean) / cf_dean, "kappa_fit": 1 / slope, "B_fit": B,
            "y1_plus": float(yp[1]), "iterations": it + 1}  # fmt: skip
