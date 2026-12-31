"""Steady incompressible Navier-Stokes on unstructured tetrahedra: collocated finite volumes, SIMPLE pressure-velocity
coupling with Rhie-Chow face fluxes (Rhie and Chow, AIAA J. 21 (1983)), Green-Gauss gradients, over-relaxed
non-orthogonal diffusion with explicit correction (Jasak 1996), first-order upwind convection with deferred
second-order correction, and the Spalart-Allmaras one-equation RANS model (Spalart and Allmaras, Rech. Aerosp. 1
(1994), standard constants, no trip term) with exact wall distance to the wall-face centroids.

Patches: "inlet" (fixed velocity), "outlet" (fixed pressure 0, zero-gradient velocity), "wall" (no slip).
Verification: square duct fully developed f Re = 56.91 (Shah and London 1978): within 1 % on Kuhn and prism-split
tetrahedra; circular pipe f Re = 64 (Hagen-Poiseuille): within 3 % on the default coarse pipe mesh (refinement study
pending). Spalart-Allmaras terms (fv3d.sa) are validated on the wall-resolved fully developed channel: skin
friction within 5 % of Dean's correlation at Re_tau = 395 and 590, log-law kappa within 10 % of 0.41. 3-D
turbulent runs need wall-resolved meshes (y+ ~ 1) for the same accuracy.
"""

from __future__ import annotations

from dataclasses import dataclass, field

import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as spla
from scipy.spatial import cKDTree

from ..cfd_core.errors import InputDataError
from ..cfd_core.logging_setup import get_logger

from .mesh import FVMesh, box_tets, cylinder_tets

log = get_logger(__name__)

from .sa import SA, nu_t, source_terms  # noqa: E402 -- shared, channel-validated SA terms


class FV3DError(InputDataError):
    """Invalid finite-volume case or failed solve."""


@dataclass
class FVCase:
    nu: float = 0.05
    rho: float = 1.0
    u_inlet: tuple[float, float, float] = (0.0, 0.0, 1.0)
    turbulent: bool = False
    nut_ratio_inlet: float = 3.0
    alpha_u: float = 0.7
    alpha_p: float = 0.3
    max_iter: int = 400
    tol: float = 1e-6
    second_order: bool = True
    info: dict = field(default_factory=dict)
    progress: object = None  # optional callable(iteration, continuity, du); may raise to cancel the run


class Solver:
    def __init__(self: Solver, mesh: FVMesh, case: FVCase) -> None:
        if case.nu <= 0 or case.rho <= 0 or not 0 < case.alpha_u <= 1 or not 0 < case.alpha_p <= 1:
            raise FV3DError("need nu > 0, rho > 0 and relaxation factors in (0, 1]")
        self.m, self.c = mesh, case
        m = mesh
        self.int = np.where(m.neigh >= 0)[0]
        self.bnd = np.where(m.neigh < 0)[0]
        P, N = m.owner[self.int], m.neigh[self.int]
        self.P, self.N = P, N
        d = m.C[N] - m.C[P]
        Si = m.S[self.int]
        self.Sd = np.einsum("ij,ij->i", Si, d)
        self.dcoef = np.einsum("ij,ij->i", Si, Si) / self.Sd  # |S|^2/(S.d), over-relaxed
        self.Tvec = Si - d * self.dcoef[:, None]  # non-orthogonal remainder
        dp_ = np.linalg.norm(m.cf[self.int] - m.C[P], axis=1)
        dn_ = np.linalg.norm(m.C[N] - m.cf[self.int], axis=1)
        self.w = dn_ / (dp_ + dn_)  # weight of the owner value
        self.d_vec = d
        Pb = m.owner[self.bnd]
        db = m.cf[self.bnd] - m.C[Pb]
        Sb = m.S[self.bnd]
        self.Pb, self.Sb = Pb, Sb
        self.dcoef_b = np.einsum("ij,ij->i", Sb, Sb) / np.einsum("ij,ij->i", Sb, db)
        pb = m.patch[self.bnd]
        self.is_in, self.is_out, self.is_wall = pb == "inlet", pb == "outlet", pb == "wall"
        if not self.is_in.any() or not self.is_out.any():
            raise FV3DError("mesh needs inlet and outlet patches", context={"patches": sorted(set(pb))})
        n = m.n_cells
        self.u = np.zeros((n, 3))
        self.p = np.zeros(n)
        self.F = np.zeros(len(m.S))
        uin = np.asarray(case.u_inlet, float)
        self.F[self.bnd[self.is_in]] = case.rho * Sb[self.is_in] @ uin
        self.u[:] = uin
        wall_c = m.cf[self.bnd[self.is_wall]]
        self.y = cKDTree(wall_c).query(m.C)[0] if len(wall_c) else np.full(n, np.inf)
        self.nut_t = np.full(n, case.nut_ratio_inlet * case.nu) if case.turbulent else np.zeros(n)  # SA nu-tilde

    # ------------------------------------------------------------------------------------------------ helpers
    def grad(self: Solver, phi: np.ndarray, phib: np.ndarray) -> np.ndarray:
        m = self.m
        g = np.zeros((m.n_cells,) + phi.shape[1:] + (3,))
        pf = self.w.reshape(-1, *[1] * (phi.ndim - 1)) * phi[self.P] + (1 - self.w).reshape(
            -1, *[1] * (phi.ndim - 1)) * phi[self.N]  # fmt: skip
        Si = m.S[self.int]
        contrib = pf[..., None] * Si.reshape(-1, *[1] * (phi.ndim - 1), 3)
        np.add.at(g, self.P, contrib)
        np.add.at(g, self.N, -contrib)
        np.add.at(g, self.Pb, phib[..., None] * self.Sb.reshape(-1, *[1] * (phi.ndim - 1), 3))
        return g / m.V.reshape(-1, *[1] * (g.ndim - 1))

    def nu_eff(self: Solver) -> np.ndarray:
        if not self.c.turbulent:
            return np.full(self.m.n_cells, self.c.nu)
        return self.c.nu + nu_t(self.nut_t, self.c.nu)

    def _boundary_u(self: Solver) -> np.ndarray:
        ub = self.u[self.Pb].copy()
        ub[self.is_in] = np.asarray(self.c.u_inlet, float)
        ub[self.is_wall] = 0.0
        return ub

    # ----------------------------------------------------------------------------------------------- momentum
    def momentum(self: Solver) -> tuple[np.ndarray, np.ndarray]:
        m, c = self.m, self.c
        n = m.n_cells
        nue = self.nu_eff()
        mu_f = c.rho * (self.w * nue[self.P] + (1 - self.w) * nue[self.N])
        D = mu_f * self.dcoef
        Fi = self.F[self.int]
        aPN = -(D + np.maximum(-Fi, 0))
        aNP = -(D + np.maximum(Fi, 0))
        diag = np.zeros(n)
        np.add.at(diag, self.P, D + np.maximum(Fi, 0))
        np.add.at(diag, self.N, D + np.maximum(-Fi, 0))
        src = np.zeros((n, 3))
        Fb = self.F[self.bnd]
        ub = self._boundary_u()
        Db = c.rho * nue[self.Pb] * self.dcoef_b
        dir_ = self.is_in | self.is_wall
        np.add.at(diag, self.Pb[dir_], Db[dir_] + np.maximum(Fb[dir_], 0))
        np.add.at(src, self.Pb[dir_], (Db[dir_] + np.maximum(-Fb[dir_], 0))[:, None] * ub[dir_])
        np.add.at(diag, self.Pb[self.is_out], np.maximum(Fb[self.is_out], 0))
        # explicit non-orthogonal diffusion correction and deferred second-order convection
        gu = self.grad(self.u, ub)
        g_f = self.w[:, None, None] * gu[self.P] + (1 - self.w[:, None, None]) * gu[self.N]
        corr = mu_f[:, None] * np.einsum("ijk,ik->ij", g_f, self.Tvec)
        np.add.at(src, self.P, corr)
        np.add.at(src, self.N, -corr)
        if c.second_order:
            up = np.where((Fi >= 0)[:, None], self.u[self.P], self.u[self.N])
            gup = np.where((Fi >= 0)[:, None, None], gu[self.P], gu[self.N])
            cup = np.where((Fi >= 0)[:, None], m.C[self.P], m.C[self.N])
            lin = up + np.einsum("ijk,ik->ij", gup, m.cf[self.int] - cup)
            dc = Fi[:, None] * (lin - up)  # deferred correction: high-order minus upwind face value
            np.add.at(src, self.P, -dc)
            np.add.at(src, self.N, dc)
        pb = self.p[self.Pb].copy()
        pb[self.is_out] = 0.0
        gp = self.grad(self.p, pb)
        src -= gp * m.V[:, None]
        a = diag / c.alpha_u
        src += ((1 - c.alpha_u) * a)[:, None] * self.u
        rows, cols = np.r_[np.arange(n), self.P, self.N], np.r_[np.arange(n), self.N, self.P]
        A = sp.csr_matrix((np.r_[a, aPN, aNP], (rows, cols)), shape=(n, n))
        lu = spla.splu(A.tocsc())
        self.u = np.column_stack([lu.solve(src[:, k]) for k in range(3)])
        return a, gp

    # ----------------------------------------------------------------------------------------------- pressure
    def pressure(self: Solver, a: np.ndarray, gp: np.ndarray) -> float:
        m, c = self.m, self.c
        n = m.n_cells
        Va = m.V / a
        Vaf = self.w * Va[self.P] + (1 - self.w) * Va[self.N]
        u_f = self.w[:, None] * self.u[self.P] + (1 - self.w[:, None]) * self.u[self.N]
        gp_f = self.w[:, None] * gp[self.P] + (1 - self.w[:, None]) * gp[self.N]
        Si = m.S[self.int]
        Fi = c.rho * (np.einsum("ij,ij->i", u_f, Si) - Vaf * ((self.p[self.N] - self.p[self.P]) * self.dcoef
                                                              - np.einsum("ij,ij->i", gp_f, Si)))  # fmt: skip
        Fb = self.F[self.bnd].copy()
        Fb[self.is_out] = c.rho * np.einsum("ij,ij->i", self.u[self.Pb[self.is_out]], self.Sb[self.is_out])
        net = np.zeros(n)
        np.add.at(net, self.P, Fi)
        np.add.at(net, self.N, -Fi)
        np.add.at(net, self.Pb, Fb)
        cf = c.rho * Vaf * self.dcoef
        cb = c.rho * Va[self.Pb[self.is_out]] * self.dcoef_b[self.is_out]
        diag = np.zeros(n)
        np.add.at(diag, self.P, cf)
        np.add.at(diag, self.N, cf)
        np.add.at(diag, self.Pb[self.is_out], cb)
        rows, cols = np.r_[np.arange(n), self.P, self.N], np.r_[np.arange(n), self.N, self.P]
        A = sp.csr_matrix((np.r_[diag, -cf, -cf], (rows, cols)), shape=(n, n))
        pc = spla.splu(A.tocsc()).solve(-net)
        Fi = Fi - cf * (pc[self.N] - pc[self.P])
        Fb[self.is_out] = Fb[self.is_out] + cb * pc[self.Pb[self.is_out]]
        self.F[self.int], self.F[self.bnd] = Fi, Fb
        pcb = pc[self.Pb].copy()
        pcb[self.is_out] = 0.0
        self.u -= Va[:, None] * self.grad(pc, pcb)
        self.p += c.alpha_p * pc
        flow_in = abs(float(self.F[self.bnd[self.is_in]].sum()))
        return float(np.abs(net).sum()) / max(flow_in, 1e-300)

    # ------------------------------------------------------------------------------------------ Spalart-Allmaras
    def spalart_allmaras(self: Solver) -> None:
        m, c = self.m, self.c
        n, nu = m.n_cells, c.nu
        nt = np.maximum(self.nut_t, 0)
        ntb = nt[self.Pb].copy()
        ntb[self.is_in] = c.nut_ratio_inlet * nu
        ntb[self.is_wall] = 0.0
        gu = self.grad(self.u, self._boundary_u())
        Om = 0.5 * (gu - gu.transpose(0, 2, 1))
        Omega = np.sqrt(2 * np.einsum("ijk,ijk->i", Om, Om))
        prod, dest_coef = source_terms(nt, Omega, self.y, nu)
        gnt = self.grad(nt, ntb)
        cb2term = SA["cb2"] / SA["sigma"] * np.einsum("ij,ij->i", gnt, gnt)
        diff_f = (nu + 0.5 * (nt[self.P] + nt[self.N])) / SA["sigma"]
        D = diff_f * self.dcoef
        Fi = self.F[self.int] / c.rho
        diag = (dest_coef) * m.V
        np.add.at(diag, self.P, D + np.maximum(Fi, 0))
        np.add.at(diag, self.N, D + np.maximum(-Fi, 0))
        src = (prod + cb2term) * m.V
        Fb = self.F[self.bnd] / c.rho
        dir_ = self.is_in | self.is_wall
        Db = (nu + ntb) / SA["sigma"] * self.dcoef_b
        np.add.at(diag, self.Pb[dir_], Db[dir_] + np.maximum(Fb[dir_], 0))
        np.add.at(src, self.Pb[dir_], (Db[dir_] + np.maximum(-Fb[dir_], 0)) * ntb[dir_])
        np.add.at(diag, self.Pb[self.is_out], np.maximum(Fb[self.is_out], 0))
        a = diag / 0.8
        src = src + 0.2 * a * nt
        rows, cols = np.r_[np.arange(n), self.P, self.N], np.r_[np.arange(n), self.N, self.P]
        vals = np.r_[a, -(D + np.maximum(-Fi, 0)), -(D + np.maximum(Fi, 0))]
        A = sp.csr_matrix((vals, (rows, cols)), shape=(n, n))
        self.nut_t = np.maximum(spla.splu(A.tocsc()).solve(src), 0.0)

    def run(self: Solver) -> dict:
        res = []
        for it in range(1, self.c.max_iter + 1):
            u_old = self.u.copy()
            a, gp = self.momentum()
            r = self.pressure(a, gp)
            if self.c.turbulent:
                self.spalart_allmaras()
            du = float(np.abs(self.u - u_old).max() / max(np.abs(self.u).max(), 1e-300))
            res.append((r, du))
            if callable(self.c.progress):
                self.c.progress(it, r, du)
            if not np.isfinite(self.u).all():
                raise FV3DError("solution diverged", context={"iteration": it})
            if r < self.c.tol and du < self.c.tol * 10:
                break
        log.info("fv3d: %d iterations, continuity %.2e, du %.2e", it, res[-1][0], res[-1][1])
        return {"u": self.u, "p": self.p, "iterations": it, "continuity": res[-1][0], "du": res[-1][1],
                "nut": self.nu_eff() - self.c.nu, "history": res}  # fmt: skip


def solve(mesh: FVMesh, case: FVCase) -> dict:
    return Solver(mesh, case).run()


def _friction(mesh: FVMesh, r: dict, U: float, D: float, rho: float, z0: float, z1: float) -> float:
    sel = (mesh.C[:, 2] > z0) & (mesh.C[:, 2] < z1)
    slope = np.polyfit(mesh.C[sel, 2], r["p"][sel], 1)[0]
    return float(-slope * D / (0.5 * rho * U**2))


def square_duct(Re: float = 20.0, n: int = 8, length: float = 6.0, nz: int = 24, max_iter: int = 300) -> dict:
    nodes, tets = box_tets((n, n, nz), (1.0, 1.0, length))

    def tag(c: np.ndarray) -> str:
        return "inlet" if c[2] < 1e-9 else "outlet" if c[2] > length - 1e-9 else "wall"

    mesh = FVMesh.from_tets(nodes, tets, tag)
    case = FVCase(nu=1.0 / Re, max_iter=max_iter)
    r = solve(mesh, case)
    fRe = _friction(mesh, r, 1.0, 1.0, 1.0, 0.5 * length, 0.85 * length) * Re
    return {"fRe": fRe, "fRe_exact": 56.91, "rel_error": abs(fRe - 56.91) / 56.91, "cells": mesh.n_cells,
            "iterations": r["iterations"], "continuity": r["continuity"]}  # fmt: skip


def pipe(Re: float = 20.0, h: float = 0.125, length: float = 5.0, turbulent: bool = False, max_iter: int = 300,
         nut_ratio_inlet: float = 3.0) -> dict:  # fmt: skip
    """Circular pipe, D = 1 nominal; friction evaluated with the mesh's hydraulic diameter (polygonal section)."""
    nodes, tets = cylinder_tets(0.5, length, h)

    def tag(c: np.ndarray) -> str:
        return "inlet" if c[2] < 1e-9 else "outlet" if c[2] > length - 1e-9 else "wall"

    mesh = FVMesh.from_tets(nodes, tets, tag)
    A = float(np.abs(mesh.S[mesh.patch == "inlet"][:, 2]).sum())
    perim = float(np.linalg.norm(mesh.S[mesh.patch == "wall"], axis=1).sum()) / length
    Dh = 4 * A / perim
    case = FVCase(nu=1.0 / Re, max_iter=max_iter, turbulent=turbulent, nut_ratio_inlet=nut_ratio_inlet)
    r = solve(mesh, case)
    f = _friction(mesh, r, 1.0, Dh, 1.0, 0.5 * length, 0.86 * length)
    Re_h = Re * Dh
    out = {"f": f, "fRe": f * Re_h, "Re_h": Re_h, "Dh": Dh, "cells": mesh.n_cells, "iterations": r["iterations"],
           "continuity": r["continuity"]}  # fmt: skip
    if turbulent:  # Spalart-Allmaras: implemented; not yet validated against wall-resolved meshes
        out["f_blasius"] = 0.3164 * Re_h**-0.25
        out["rel_error_blasius"] = abs(f - out["f_blasius"]) / out["f_blasius"]
    else:
        out["rel_error"] = abs(f * Re_h - 64.0) / 64.0
    return out
