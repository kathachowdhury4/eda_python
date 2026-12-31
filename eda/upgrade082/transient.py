"""Transient extension of original CFD 2.1 SIMPLE FVM; backward Euler momentum and SA transport."""
from typing import Any as _EDAAny
import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as spla
from ..reuse_cfd.fv3d.solver import Solver,SA,source_terms,nu_t
class TransientSolver(Solver):
    def __init__(self: 'TransientSolver',mesh: '_EDAAny',case: '_EDAAny') -> None:
        super().__init__(mesh,case)
        self.temperature=np.full(mesh.n_cells,293.15)
        self.body_force=np.zeros((mesh.n_cells,3))
        self.reference_temperature=293.15
        self.viscosity_coefficient=0.
    def nu_eff(self: 'TransientSolver') -> '_EDAAny':
        base=self.c.nu*np.exp(np.clip(-self.viscosity_coefficient*(self.temperature-self.reference_temperature),-4,4))
        return base+nu_t(self.nut_t,self.c.nu) if self.c.turbulent else base
    def begin(self: 'TransientSolver',dt: '_EDAAny') -> None:
        self.dt=dt
        self.previous_u=self.u.copy()
        self.previous_nut=self.nut_t.copy()
    def correct(self: 'TransientSolver') -> 'tuple[_EDAAny, ...]':
        old=self.u.copy()
        a,gp=self.momentum();r=self.pressure(a,gp)
        if self.c.turbulent:self.spalart_allmaras()
        return r,float(np.max(np.abs(self.u-old))/max(np.max(np.abs(self.u)),1e-30))
    def momentum(self: 'TransientSolver') -> tuple[np.ndarray, np.ndarray]:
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
        mass=c.rho*m.V/self.dt
        diag += mass
        src += mass[:,None]*self.previous_u + self.body_force*m.V[:,None]
        a = diag / c.alpha_u
        src += ((1 - c.alpha_u) * a)[:, None] * self.u
        rows, cols = np.r_[np.arange(n), self.P, self.N], np.r_[np.arange(n), self.N, self.P]
        A = sp.csr_matrix((np.r_[a, aPN, aNP], (rows, cols)), shape=(n, n))
        lu = spla.splu(A.tocsc())
        self.u = np.column_stack([lu.solve(src[:, k]) for k in range(3)])
        return a, gp

    def spalart_allmaras(self: 'TransientSolver') -> None:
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
        mass=m.V/self.dt
        diag += mass
        src += mass*self.previous_nut
        a = diag / 0.8
        src = src + 0.2 * a * nt
        rows, cols = np.r_[np.arange(n), self.P, self.N], np.r_[np.arange(n), self.N, self.P]
        vals = np.r_[a, -(D + np.maximum(-Fi, 0)), -(D + np.maximum(Fi, 0))]
        A = sp.csr_matrix((vals, (rows, cols)), shape=(n, n))
        self.nut_t = np.maximum(spla.splu(A.tocsc()).solve(src), 0.0)

