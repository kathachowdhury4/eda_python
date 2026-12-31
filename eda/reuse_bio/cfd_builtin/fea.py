"""Finite-element structural mechanics (register items 4, 11, 12).

Elements: tri3 / quad4 (plane stress, plane strain), tet4 / hex8 (3D), isoparametric with Gauss quadrature
(full integration; hex8/quad4 2x2(x2)).
Analyses:
  * linear static (body force, nodal loads, tractions, pressure, thermal strain, prescribed displacements),
  * modal (consistent mass, generalized eigenproblem, shift-invert),
  * transient dynamics (Newmark-beta, average acceleration; Rayleigh damping),
  * material nonlinearity: J2 (von Mises) plasticity with radial return, linear or Voce hardening, consistent
    tangent, load stepping with Newton-Raphson,
  * geometric nonlinearity: total-Lagrangian finite strain with compressible neo-Hookean material,
  * contact: frictionless penalty / augmented-Lagrange contact against a rigid plane, active-set Newton.
Results: displacements, Gauss/cell stresses, von Mises, reaction forces.
"""

from __future__ import annotations
from typing import Any as _EDAAny

from dataclasses import dataclass, field

import numpy as np
import scipy.sparse as sps
import scipy.sparse.linalg as spl

from eda.reuse_bio.cfd_core.errors import ConvergenceError

from .bcs_materials import Solid
from .linalg import solve
from .mesh import Mesh

G2 = np.array([-1, 1]) / np.sqrt(3)


def _rules(kind: str) -> tuple[np.ndarray, np.ndarray]:
    if kind == "tri":
        return np.array([[1 / 3, 1 / 3]]), np.array([0.5])
    if kind == "tet":
        return np.array([[0.25, 0.25, 0.25]]), np.array([1 / 6])
    if kind == "quad":
        return np.array([[a, b] for a in G2 for b in G2]), np.ones(4)
    return np.array([[a, b, c] for a in G2 for b in G2 for c in G2]), np.ones(8)


def _shape(kind: str, xi: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """N (nv,), dN/dxi (dim, nv)."""
    if kind == "tri":
        r, s = xi
        return np.array([1 - r - s, r, s]), np.array([[-1, 1, 0], [-1, 0, 1]], float)
    if kind == "tet":
        r, s, t = xi
        return np.array([1 - r - s - t, r, s, t]), np.array([[-1, 1, 0, 0], [-1, 0, 1, 0], [-1, 0, 0, 1]], float)
    if kind == "quad":
        r, s = xi
        sg = np.array([[-1, -1], [1, -1], [1, 1], [-1, 1]], float)
        N = 0.25 * (1 + sg[:, 0] * r) * (1 + sg[:, 1] * s)
        dN = 0.25 * np.array([sg[:, 0] * (1 + sg[:, 1] * s), sg[:, 1] * (1 + sg[:, 0] * r)])
        return N, dN
    r, s, t = xi
    sg = np.array(
        [[-1, -1, -1], [1, -1, -1], [1, 1, -1], [-1, 1, -1], [-1, -1, 1], [1, -1, 1], [1, 1, 1], [-1, 1, 1]], float
    )
    N = 0.125 * (1 + sg[:, 0] * r) * (1 + sg[:, 1] * s) * (1 + sg[:, 2] * t)
    dN = 0.125 * np.array(
        [
            sg[:, 0] * (1 + sg[:, 1] * s) * (1 + sg[:, 2] * t),
            sg[:, 1] * (1 + sg[:, 0] * r) * (1 + sg[:, 2] * t),
            sg[:, 2] * (1 + sg[:, 0] * r) * (1 + sg[:, 1] * s),
        ]
    )
    return N, dN


def _B(dNdx: np.ndarray) -> np.ndarray:
    dim, nv = dNdx.shape
    if dim == 2:
        B = np.zeros((3, 2 * nv))
        B[0, 0::2], B[1, 1::2] = dNdx[0], dNdx[1]
        B[2, 0::2], B[2, 1::2] = dNdx[1], dNdx[0]
        return B
    B = np.zeros((6, 3 * nv))
    B[0, 0::3], B[1, 1::3], B[2, 2::3] = dNdx
    B[3, 0::3], B[3, 1::3] = dNdx[1], dNdx[0]
    B[4, 1::3], B[4, 2::3] = dNdx[2], dNdx[1]
    B[5, 0::3], B[5, 2::3] = dNdx[2], dNdx[0]
    return B


@dataclass
class FEModel:
    mesh: Mesh
    material: Solid
    plane: str = "strain"  # 2D: strain | stress
    thickness: float = 1.0
    fixed: dict[int, float] = field(default_factory=dict)  # dof -> prescribed value
    loads: np.ndarray | None = None
    body: tuple[float, ...] = ()
    dT: np.ndarray | float = 0.0  # nodal temperature change (thermal strain)

    def __post_init__(self: FEModel) -> None:
        self.dim = self.mesh.dim
        self.ndof = self.dim * len(self.mesh.points)
        if self.loads is None:
            self.loads = np.zeros(self.ndof)
        self._gp = None

    # ---- helpers
    def dofs(self: FEModel, cell: np.ndarray) -> np.ndarray:
        d = self.dim
        return (cell[:, None] * d + np.arange(d)[None, :]).ravel()

    def gauss(self: FEModel) -> list[list[tuple[np.ndarray, np.ndarray, float]]]:
        """Per cell: list of (N, dNdx, weight*detJ*thickness)."""
        if self._gp is not None:
            return self._gp
        pts, w = _rules(self.mesh.kind)
        X = self.mesh.points
        out = []
        for cell in self.mesh.cells:
            xe = X[cell]
            gl = []
            for xi, wi in zip(pts, w):
                N, dN = _shape(self.mesh.kind, xi)
                J = dN @ xe
                detJ = np.linalg.det(J)
                gl.append((N, np.linalg.solve(J, dN), wi * abs(detJ) * (self.thickness if self.dim == 2 else 1.0)))
            out.append(gl)
        self._gp = out
        return out

    def fix_nodes(self: FEModel, nodes: np.ndarray, comps: tuple[int, ...] | None = None, value: float = 0.0) -> None:
        for n in nodes:
            for c in comps if comps is not None else range(self.dim):
                self.fixed[int(n) * self.dim + c] = value

    def traction(self: FEModel, tag: str, t: tuple[float, ...]) -> None:
        """Uniform traction (force/area) on tagged boundary faces, lumped to nodes."""
        T = self.mesh.topology()
        for f in self.mesh.boundary_tags[tag]:
            nodes = T["faces"][f]
            a = T["area"][f] * (self.thickness if self.dim == 2 else 1.0)
            for n in nodes:
                self.loads[n * self.dim : (n + 1) * self.dim] += np.asarray(t) * a / len(nodes)

    def pressure(self: FEModel, tag: str, p: float) -> None:
        T = self.mesh.topology()
        for f in self.mesh.boundary_tags[tag]:
            nodes = T["faces"][f]
            a = T["area"][f] * (self.thickness if self.dim == 2 else 1.0)
            for n in nodes:
                self.loads[n * self.dim : (n + 1) * self.dim] += -p * T["normal"][f] * a / len(nodes)

    # ---- linear
    def D(self: FEModel) -> np.ndarray:
        return self.material.D(self.dim, self.plane)

    def assemble_K(self: FEModel) -> tuple[sps.csr_matrix, np.ndarray]:
        D = self.D()
        rows, cols, vals = [], [], []
        f = self.loads.copy()
        dT = np.broadcast_to(np.asarray(self.dT, float), (len(self.mesh.points),))
        a = self.material.alpha
        eps_th_unit = np.array([1, 1, 0]) if self.dim == 2 else np.array([1, 1, 1, 0, 0, 0])
        if self.dim == 2 and self.plane == "strain":
            eps_th_unit = eps_th_unit * (1 + self.material.nu)
        for cell, gl in zip(self.mesh.cells, self.gauss()):
            ed = self.dofs(cell)
            Ke = np.zeros((len(ed), len(ed)))
            fe = np.zeros(len(ed))
            for N, dNdx, wd in gl:
                B = _B(dNdx)
                Ke += B.T @ D @ B * wd
                if self.body:
                    fe += np.kron(N, np.asarray(self.body)) * wd
                if a and np.any(dT):
                    fe += B.T @ D @ (a * float(N @ dT[cell]) * eps_th_unit) * wd
            rows.append(np.repeat(ed, len(ed)))
            cols.append(np.tile(ed, len(ed)))
            vals.append(Ke.ravel())
            np.add.at(f, ed, fe)
        K = sps.csr_matrix(
            (np.concatenate(vals), (np.concatenate(rows), np.concatenate(cols))), shape=(self.ndof, self.ndof)
        )
        return K, f

    def assemble_M(self: FEModel, lumped: bool = False) -> sps.csr_matrix:
        rows, cols, vals = [], [], []
        rho = self.material.rho
        for cell, gl in zip(self.mesh.cells, self.gauss()):
            ed = self.dofs(cell)
            Me = np.zeros((len(ed), len(ed)))
            for N, _, wd in gl:
                Nm = np.kron(N, np.eye(self.dim))
                Me += rho * Nm.T @ Nm * wd
            if lumped:
                Me = np.diag(Me.sum(1))
            rows.append(np.repeat(ed, len(ed)))
            cols.append(np.tile(ed, len(ed)))
            vals.append(Me.ravel())
        return sps.csr_matrix(
            (np.concatenate(vals), (np.concatenate(rows), np.concatenate(cols))), shape=(self.ndof, self.ndof)
        )

    def _apply_dirichlet(
        self: FEModel, K: sps.spmatrix, f: np.ndarray, u_presc: dict[int, float] | None = None
    ) -> tuple[sps.csr_matrix, np.ndarray, np.ndarray]:
        fixed = u_presc if u_presc is not None else self.fixed
        idx = np.array(sorted(fixed), dtype=int)
        val = np.array([fixed[i] for i in idx])
        free = np.setdiff1d(np.arange(self.ndof), idx)
        K = K.tocsr()
        rhs = f[free] - (K[free][:, idx] @ val if len(idx) else 0.0)
        return K[free][:, free], rhs, free

    def solve_linear(self: FEModel) -> np.ndarray:
        K, f = self.assemble_K()
        Kf, rhs, free = self._apply_dirichlet(K, f)
        u = np.zeros(self.ndof)
        for i, v in self.fixed.items():
            u[i] = v
        u[free], self.solve_info = solve(Kf, rhs, symmetric=True, tol=1e-12)
        self.u = u
        self.reactions = K @ u - f
        return u

    def stresses(self: FEModel, u: np.ndarray | None = None) -> np.ndarray:
        """Cell-average stress vectors (Voigt) for the linear solution."""
        u = self.u if u is None else u
        D = self.D()
        dT = np.broadcast_to(np.asarray(self.dT, float), (len(self.mesh.points),))
        a = self.material.alpha
        unit = np.array([1, 1, 0]) if self.dim == 2 else np.array([1, 1, 1, 0, 0, 0])
        if self.dim == 2 and self.plane == "strain":
            unit = unit * (1 + self.material.nu)
        out = []
        for cell, gl in zip(self.mesh.cells, self.gauss()):
            ed = self.dofs(cell)
            # sigma = D (eps - eps_thermal)
            out.append(np.mean([D @ (_B(dNdx) @ u[ed] - a * float(N @ dT[cell]) * unit) for N, dNdx, _ in gl], axis=0))
        return np.array(out)

    def von_mises(self: FEModel, s: np.ndarray | None = None) -> np.ndarray:
        s = self.stresses() if s is None else s
        if self.dim == 2:
            sz = self.material.nu * (s[:, 0] + s[:, 1]) if self.plane == "strain" else 0.0
            return np.sqrt(
                0.5 * ((s[:, 0] - s[:, 1]) ** 2 + (s[:, 1] - sz) ** 2 + (sz - s[:, 0]) ** 2) + 3 * s[:, 2] ** 2
            )
        return np.sqrt(
            0.5 * ((s[:, 0] - s[:, 1]) ** 2 + (s[:, 1] - s[:, 2]) ** 2 + (s[:, 2] - s[:, 0]) ** 2)
            + 3 * (s[:, 3] ** 2 + s[:, 4] ** 2 + s[:, 5] ** 2)
        )

    # ---- modal
    def modes(self: FEModel, n: int = 6) -> tuple[np.ndarray, np.ndarray]:
        K, _ = self.assemble_K()
        M = self.assemble_M()
        free = np.setdiff1d(np.arange(self.ndof), np.array(sorted(self.fixed), dtype=int))
        Kf, Mf = K[free][:, free].tocsc(), M[free][:, free].tocsc()
        w2, vec = spl.eigsh(Kf, k=n, M=Mf, sigma=0.0, which="LM")
        o = np.argsort(w2)
        full = np.zeros((self.ndof, n))
        full[free] = vec[:, o]
        return np.sqrt(np.maximum(w2[o], 0)) / (2 * np.pi), full

    # ---- transient (Newmark)
    def newmark(
        self: FEModel,
        force_t: _EDAAny,
        t_end: float,
        dt: float,
        alpha_r: float = 0.0,
        beta_r: float = 0.0,  # noqa: ANN001
        gamma: float = 0.5,
        beta: float = 0.25,
    ) -> tuple[np.ndarray, np.ndarray]:
        K, _ = self.assemble_K()
        M = self.assemble_M()
        C = alpha_r * M + beta_r * K
        free = np.setdiff1d(np.arange(self.ndof), np.array(sorted(self.fixed), dtype=int))
        Kf, Mf, Cf = (A[free][:, free].tocsc() for A in (K, M, C))
        Keff = (Kf + gamma / (beta * dt) * Cf + 1 / (beta * dt * dt) * Mf).tocsc()
        lu = spl.splu(Keff)
        u, v = np.zeros(len(free)), np.zeros(len(free))
        a = spl.spsolve(Mf, force_t(0.0)[free] - Kf @ u)
        ts, hist = [0.0], [u.copy()]
        t = 0.0
        while t < t_end - 1e-12:
            t += dt
            rhs = (
                force_t(t)[free]
                + Mf @ (u / (beta * dt * dt) + v / (beta * dt) + (0.5 / beta - 1) * a)
                + Cf @ (gamma / (beta * dt) * u + (gamma / beta - 1) * v + dt * (0.5 * gamma / beta - 1) * a)
            )
            un = lu.solve(rhs)
            an = (un - u) / (beta * dt * dt) - v / (beta * dt) - (0.5 / beta - 1) * a
            v = v + dt * ((1 - gamma) * a + gamma * an)
            u, a = un, an
            ts.append(t)
            hist.append(u.copy())
        H = np.zeros((len(hist), self.ndof))
        H[:, free] = np.array(hist)
        return np.array(ts), H

    # ---- nonlinear: J2 plasticity (small strain)
    def solve_plastic(self: FEModel, n_steps: int = 10, tol: float = 1e-8, max_iter: int = 30) -> dict:
        """Incremental-iterative J2 plasticity (3D or plane strain). Loads and prescribed values are scaled by the
        load factor. Returns displacements, equivalent plastic strain per Gauss point, load-displacement history."""
        mat = self.material
        lam, mu = mat.lame
        K_b = lam + 2 * mu / 3
        ng = sum(len(g) for g in self.gauss())
        nv = 6 if self.dim == 3 else 4  # plane strain keeps eps_zz = 0, sigma_zz tracked
        eps_p = np.zeros((ng, nv))
        alpha = np.zeros(ng)
        u = np.zeros(self.ndof)
        fixed_idx = np.array(sorted(self.fixed), dtype=int)
        fixed_val = np.array([self.fixed[i] for i in fixed_idx])
        free = np.setdiff1d(np.arange(self.ndof), fixed_idx)
        hist = []

        def to_full(e: np.ndarray) -> np.ndarray:  # engineering-shear Voigt -> 3D tensor-Voigt (xx,yy,zz,xy,yz,xz)
            if self.dim == 3:
                return np.array([e[0], e[1], e[2], e[3] / 2, e[4] / 2, e[5] / 2])
            return np.array([e[0], e[1], 0.0, e[2] / 2, 0.0, 0.0])

        def material_point(
            eps_full: np.ndarray, ep_old: np.ndarray, a_old: float
        ) -> tuple[np.ndarray, np.ndarray, np.ndarray, float]:
            e = eps_full - ep_old
            tr = e[:3].sum()
            dev = e.copy()
            dev[:3] -= tr / 3
            s_tr = 2 * mu * dev
            nrm = np.sqrt((s_tr[:3] ** 2).sum() + 2 * (s_tr[3:] ** 2).sum())
            sy = mat.flow_stress(a_old)
            f = nrm - np.sqrt(2 / 3) * sy
            Id = np.eye(6)  # tensor-Voigt strain -> stress (shear sigma_xy = 2 mu eps_xy)
            one = np.array([1, 1, 1, 0, 0, 0], float)
            wsh = np.array([1, 1, 1, 2, 2, 2], float)  # n : eps doubles the shear terms
            Idev = Id - np.outer(one, one) / 3
            if f <= 0:
                s = s_tr + K_b * tr * one
                Ct = K_b * np.outer(one, one) + 2 * mu * Idev
                return s, Ct, ep_old, a_old
            dg = 0.0
            for _ in range(50):  # local Newton for nonlinear (Voce) hardening
                a_new = a_old + np.sqrt(2 / 3) * dg
                g = nrm - 2 * mu * dg - np.sqrt(2 / 3) * mat.flow_stress(a_new)
                dH = (mat.flow_stress(a_new + 1e-8) - mat.flow_stress(a_new)) / 1e-8
                dgg = g / (2 * mu + 2 / 3 * dH)
                dg += dgg
                if abs(dgg) < 1e-14 * max(1.0, dg):
                    break
            a_new = a_old + np.sqrt(2 / 3) * dg
            n = s_tr / nrm
            s = s_tr - 2 * mu * dg * n + K_b * tr * one
            ep_new = ep_old + dg * n
            dH = (mat.flow_stress(a_new + 1e-8) - mat.flow_stress(a_new)) / 1e-8
            th = 1 - 2 * mu * dg / nrm
            thb = 1 / (1 + dH / (3 * mu)) - (1 - th)
            Ct = K_b * np.outer(one, one) + 2 * mu * th * Idev - 2 * mu * thb * np.outer(n, n * wsh)
            return s, Ct, ep_new, a_new

        return _plastic_load_steps(self, n_steps, tol, max_iter, mat, lam, mu, K_b, ng, nv, eps_p, alpha, u, fixed_idx, fixed_val, free, hist, to_full, material_point)

    # ---- nonlinear: neo-Hookean finite strain (total Lagrangian), optional rigid-plane contact
    def solve_hyperelastic(
        self: FEModel, n_steps: int = 10, tol: float = 1e-9, max_iter: int = 40, contact: dict | None = None
    ) -> dict:
        """Compressible neo-Hookean: psi = mu/2 (I1 - d) - mu ln J + lam/2 (ln J)^2. contact = {'normal': n,
        'offset': c, 'penalty': k} enforces x . n >= c (rigid plane) with an active-set penalty method.
        Newton with backtracking (step halved while any element inverts or the residual grows)."""
        lam, mu = self.material.lame
        d = self.dim
        X = self.mesh.points
        u = np.zeros(self.ndof)
        fixed_idx = np.array(sorted(self.fixed), dtype=int)
        fixed_val = np.array([self.fixed[i] for i in fixed_idx])
        free = np.setdiff1d(np.arange(self.ndof), fixed_idx)
        hist = []

        def assemble(uu: np.ndarray) -> tuple[sps.csr_matrix, np.ndarray, np.ndarray]:
            rows, cols, vals = [], [], []
            fint = np.zeros(self.ndof)
            for cell, gl in zip(self.mesh.cells, self.gauss()):
                ed = self.dofs(cell)
                ue = uu[ed].reshape(-1, d)
                Ke = np.zeros((len(ed), len(ed)))
                fe = np.zeros(len(ed))
                for _, dNdX, wd in gl:
                    F = np.eye(d) + ue.T @ dNdX.T
                    J = np.linalg.det(F)
                    if J <= 0:
                        raise ConvergenceError("element inverted (J <= 0)")
                    Finv = np.linalg.inv(F)
                    P = mu * (F - Finv.T) + lam * np.log(J) * Finv.T
                    fe += (P @ dNdX).T.ravel() * wd
                    A = (
                        mu * np.einsum("ik,JL->iJkL", np.eye(d), np.eye(d))
                        + (mu - lam * np.log(J)) * np.einsum("Li,Jk->iJkL", Finv, Finv)
                        + lam * np.einsum("Ji,Lk->iJkL", Finv, Finv)
                    )
                    Ke += np.einsum("Ja,iJkL,Lb->aibk", dNdX, A, dNdX).reshape(len(ed), len(ed)) * wd
                np.add.at(fint, ed, fe)
                rows.append(np.repeat(ed, len(ed)))
                cols.append(np.tile(ed, len(ed)))
                vals.append(Ke.ravel())
            Kt = sps.csr_matrix(
                (np.concatenate(vals), (np.concatenate(rows), np.concatenate(cols))), shape=(self.ndof, self.ndof)
            )
            fc = np.zeros(self.ndof)
            if contact:
                nvec = np.asarray(contact["normal"], float)
                gap = (X + uu.reshape(-1, d)) @ nvec - contact["offset"]
                act = np.where(gap < 0)[0]
                kp = contact["penalty"]
                cr, cc, cv = [], [], []
                for nd in act:
                    dd = np.arange(nd * d, nd * d + d)
                    fc[dd] += -kp * gap[nd] * nvec
                    cr.append(np.repeat(dd, d))
                    cc.append(np.tile(dd, d))
                    cv.append((kp * np.outer(nvec, nvec)).ravel())
                if act.size:
                    Kt = Kt + sps.csr_matrix(
                        (np.concatenate(cv), (np.concatenate(cr), np.concatenate(cc))), shape=Kt.shape
                    )
            return Kt, fint, fc

        return _hyperelastic_load_steps(self, n_steps, tol, max_iter, contact, lam, mu, d, X, u, fixed_idx, fixed_val, free, hist, assemble)


def self_check() -> dict:
    from .bcs_materials import SOLIDS
    from .mesh import box2d, box3d

    out = {}
    # patch test: uniform tension on a distorted quad mesh reproduces sigma_xx = t exactly
    m = box2d(2.0, 1.0, 4, 3, "quad")
    rng = np.random.default_rng(1)
    interior = np.all((m.points > 1e-9) & (m.points < [2 - 1e-9, 1 - 1e-9]), axis=1)
    m.points[interior] += rng.uniform(-0.08, 0.08, (interior.sum(), 2))
    m._topo = {}
    from .mesh import _tag_box

    _tag_box(m, (0, 0), (2, 1))
    fe = FEModel(m, SOLIDS["steel_s355"], "stress")
    fe.fix_nodes(m.boundary_nodes("xmin"), (0,))
    fe.fix_nodes([int(np.argmin(np.linalg.norm(m.points, axis=1)))], (1,))
    fe.traction("xmax", (1e6, 0.0))
    fe.solve_linear()
    s = fe.stresses()
    out["patch_test_sigma_xx_error"] = float(np.abs(s[:, 0] - 1e6).max() / 1e6)
    # 3D cantilever tip deflection vs Euler-Bernoulli (hex8, slender)
    L, b, h, P = 10.0, 1.0, 1.0, 1e3
    mat = SOLIDS["aluminium_6061"]
    m3 = box3d((L, b, h), (40, 2, 4), "hex")
    fe3 = FEModel(m3, mat)
    fe3.fix_nodes(m3.boundary_nodes("xmin"))
    fe3.traction("xmax", (0, 0, -P / (b * h)))
    u3 = fe3.solve_linear()
    tip = -u3[2::3][np.isclose(m3.points[:, 0], L)].mean()
    eb = P * L**3 / (3 * mat.E * b * h**3 / 12)
    out["cantilever_tip_vs_beam_theory"] = float(tip / eb)
    f, _ = fe3.modes(2)
    f_eb = 1.875104**2 / (2 * np.pi * L**2) * np.sqrt(mat.E * b * h**3 / 12 / (mat.rho * b * h))
    out["cantilever_f1_vs_beam_theory"] = float(f[0] / f_eb)
    # plasticity: uniaxial bar beyond yield, linear hardening: sigma = sy + Et (eps - sy/E) with Et = E H/(E+H)
    mb = box3d((1.0, 0.1, 0.1), (4, 1, 1), "hex")
    stl = SOLIDS["steel_s355"]
    fp = FEModel(mb, stl)
    fp.fix_nodes(mb.boundary_nodes("xmin"), (0,))
    fp.fix_nodes(mb.boundary_nodes("ymin"), (1,))
    fp.fix_nodes(mb.boundary_nodes("zmin"), (2,))
    eps = 0.005
    fp.fix_nodes(mb.boundary_nodes("xmax"), (0,), eps * 1.0)
    r = fp.solve_plastic(n_steps=8)
    Fx = -r["history"][-1][2][0::3][np.isclose(mb.points[:, 0], 0)].sum()
    sig = Fx / 0.01
    Et = stl.E * stl.H / (stl.E + stl.H)
    out["plastic_uniaxial_stress_error"] = float(
        abs(sig - (stl.yield_stress + Et * (eps - stl.yield_stress / stl.E))) / sig
    )
    return out


def _hyperelastic_load_steps(self: _EDAAny, n_steps: _EDAAny, tol: _EDAAny, max_iter: _EDAAny, contact: _EDAAny, lam: _EDAAny, mu: _EDAAny, d: _EDAAny, X: _EDAAny, u: _EDAAny, fixed_idx: _EDAAny, fixed_val: _EDAAny, free: _EDAAny, hist: _EDAAny, assemble: _EDAAny) -> dict[str, _EDAAny]:
    Vtot = float(self.mesh.volumes().sum()) * (self.thickness if d == 2 else 1.0)
    fref = 1e-3 * mu * Vtot ** ((d - 1) / d)  # force scale: avoids 0/0 when the body is unloaded
    u_conv = u.copy()
    for step in range(1, n_steps + 1):
        lf = step / n_steps
        u = u_conv.copy()
        # predictor: move prescribed dofs and spread the increment with the current tangent
        du_p = np.zeros(self.ndof)
        du_p[fixed_idx] = lf * fixed_val - u[fixed_idx]
        Kt, fint, fc = assemble(u)
        if np.any(du_p):
            corr, _ = solve(
                Kt[free][:, free], -(Kt[free][:, fixed_idx] @ du_p[fixed_idx]), symmetric=True, tol=1e-12
            )
            du_p[free] = corr
        s = 1.0
        while True:
            try:
                Kt, fint, fc = assemble(u + s * du_p)
                break
            except ConvergenceError:
                s *= 0.5
                if s < 1e-3:
                    raise ConvergenceError(
                        "cannot apply load step without inverting elements", context={"step": step}
                    ) from None
        if s < 1.0:
            raise ConvergenceError(
                "load step too large: reduce the step size (use more n_steps)",
                context={"step": step, "accepted_fraction": s},
            )
        u = u + du_p
        fext = lf * self.loads
        for _it in range(max_iter):
            R = fext + fc - fint
            rn = np.linalg.norm(R[free]) / max(np.linalg.norm(fext[free]) + np.linalg.norm(fint), fref)
            if rn < tol:
                break
            du, _ = solve(Kt[free][:, free], R[free], symmetric=True, tol=1e-12)
            s = 1.0
            while s > 1e-4:
                ut = u.copy()
                ut[free] += s * du
                try:
                    Kn, fn, fcn = assemble(ut)
                    Rn = fext + fcn - fn
                    if np.linalg.norm(Rn[free]) <= np.linalg.norm(R[free]) * (1 - 1e-4 * s) or s < 0.1:
                        break
                except ConvergenceError:
                    pass
                s *= 0.5
            u, Kt, fint, fc = ut, Kn, fn, fcn
        else:
            raise ConvergenceError("hyperelastic Newton did not converge", context={"step": step, "residual": rn})
        u_conv = u.copy()
        hist.append((lf, u.copy(), fc.copy()))
    self.u = u
    return {"u": u, "history": hist, "contact_force": fc}


def _plastic_load_steps(self: _EDAAny, n_steps: _EDAAny, tol: _EDAAny, max_iter: _EDAAny, mat: _EDAAny, lam: _EDAAny, mu: _EDAAny, K_b: _EDAAny, ng: _EDAAny, nv: _EDAAny, eps_p: _EDAAny, alpha: _EDAAny, u: _EDAAny, fixed_idx: _EDAAny, fixed_val: _EDAAny, free: _EDAAny, hist: _EDAAny, to_full: _EDAAny, material_point: _EDAAny) -> dict[str, _EDAAny]:
    sel = [0, 1, 3] if self.dim == 2 else [0, 1, 2, 3, 4, 5]
    scale = np.array([1, 1, 2]) if self.dim == 2 else np.array([1, 1, 1, 2, 2, 2])
    for step in range(1, n_steps + 1):
        lf = step / n_steps
        u[fixed_idx] = lf * fixed_val
        fext = lf * self.loads
        for it in range(max_iter):
            rows, cols, vals = [], [], []
            fint = np.zeros(self.ndof)
            gi = 0
            new_ep, new_a = eps_p.copy(), alpha.copy()
            for cell, gl in zip(self.mesh.cells, self.gauss()):
                ed = self.dofs(cell)
                Ke = np.zeros((len(ed), len(ed)))
                fe = np.zeros(len(ed))
                for _, dNdx, wd in gl:
                    B = _B(dNdx)
                    epsf = to_full(B @ u[ed])
                    s, Ct, epn, an = material_point(
                        epsf, eps_p[gi][:6] if nv == 6 else np.r_[eps_p[gi][:3], eps_p[gi][3], 0, 0], alpha[gi]
                    )
                    new_ep[gi] = epn if nv == 6 else epn[[0, 1, 2, 3]]
                    new_a[gi] = an
                    sv = s[sel]
                    if it == 0:  # elastic predictor spreads the prescribed increment before plastic correctors
                        Ct = K_b * np.outer([1, 1, 1, 0, 0, 0], [1, 1, 1, 0, 0, 0]) + 2 * mu * (
                            np.eye(6) - np.outer([1, 1, 1, 0, 0, 0], [1, 1, 1, 0, 0, 0]) / 3
                        )
                    Cr = Ct[np.ix_(sel, sel)] @ np.diag(1 / scale)  # engineering-shear input
                    fe += B.T @ sv * wd
                    Ke += B.T @ Cr @ B * wd
                    gi += 1
                np.add.at(fint, ed, fe)
                rows.append(np.repeat(ed, len(ed)))
                cols.append(np.tile(ed, len(ed)))
                vals.append(Ke.ravel())
            R = fext - fint
            rn = np.linalg.norm(R[free]) / max(np.linalg.norm(fext[free]) + np.linalg.norm(fint[fixed_idx]), 1e-30)
            if rn < tol and it > 0:
                eps_p, alpha = new_ep, new_a
                break
            Kt = sps.csr_matrix(
                (np.concatenate(vals), (np.concatenate(rows), np.concatenate(cols))), shape=(self.ndof, self.ndof)
            )
            du, _ = solve(Kt[free][:, free], R[free], symmetric=True, tol=1e-12)
            u[free] += du
        else:
            raise ConvergenceError("plasticity Newton did not converge", context={"step": step, "residual": rn})
        hist.append((lf, u.copy(), fint.copy()))
    self.u = u
    return {"u": u, "eps_p_eq": alpha, "history": hist}


