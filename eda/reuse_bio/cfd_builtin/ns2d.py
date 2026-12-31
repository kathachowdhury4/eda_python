"""2D incompressible Navier-Stokes on a staggered (MAC) grid (register items 3, 5, 8, 9, 11).

* Fractional-step projection, SSP-RK2 time integration, flux-form convection with van Leer limited (MUSCL) face
  values, variable effective viscosity (laminar + turbulence model nu_t), optional variable density (VOF) with a
  variable-coefficient pressure Poisson equation, Boussinesq buoyancy for a transported temperature.
* Boundaries per side (W/E/S/N): wall (no-slip), moving wall, slip/symmetry, velocity inlet (profile), pressure
  outlet with directional backflow stabilisation (inflowing momentum flux is clipped, Dong-type), convective outlet
  (du/dt + Uc du/dn = 0, Orlanski), periodic (W-E).
* General geometries by direct-forcing immersed boundaries: any solid cell mask (from CAD voxels, polygons or
  analytic shapes); face velocities touching solids are zero and the Poisson operator excludes solid cells.
* Adaptive time step from CFL and viscous limits (transient.py controllers); steady state by marching until the
  velocity change rate falls below a tolerance.
* Pressure Poisson matrix is factorised once (constant density) or solved by AMG-preconditioned Krylov (VOF).
"""

from __future__ import annotations

from collections.abc import Callable
from dataclasses import dataclass, field

import numpy as np
import scipy.sparse as sps
import scipy.sparse.linalg as spl

from eda.reuse_bio.cfd_core.errors import ConfigurationError, SolverDivergenceError

from .linalg import solve


def _vanleer(r: np.ndarray) -> np.ndarray:
    return (r + np.abs(r)) / (1 + np.abs(r))


def _face(qm1: np.ndarray, q0: np.ndarray, qp1: np.ndarray, qp2: np.ndarray, a: np.ndarray) -> np.ndarray:
    """MUSCL (van Leer) face value between q0 and qp1 for advecting velocity a."""
    d = qp1 - q0
    eps = 1e-30
    rp = (q0 - qm1) / np.where(np.abs(d) < eps, eps, d)
    rm = (qp2 - qp1) / np.where(np.abs(d) < eps, eps, d)
    fp = q0 + 0.5 * _vanleer(rp) * d
    fm = qp1 - 0.5 * _vanleer(rm) * d
    return np.where(a >= 0, fp, fm)


@dataclass
class BC:
    kind: str = "wall"  # wall | moving | slip | inlet | outlet | convective | periodic
    value: float | Callable[[np.ndarray], np.ndarray] = 0.0  # tangential speed (moving) or normal profile (inlet)
    temperature: float | None = None  # Dirichlet temperature (None = adiabatic)


@dataclass
class NS2D:
    Lx: float
    Ly: float
    nx: int
    ny: int
    nu: float
    bc: dict[str, BC]
    solid: np.ndarray | None = None
    rho: float = 1.0
    gravity: tuple[float, float] = (0.0, 0.0)
    beta: float = 0.0  # thermal expansion (Boussinesq)
    T_ref: float = 0.0
    alpha: float = 0.0  # thermal diffusivity (0: no temperature equation)
    turbulence: object | None = None  # object with .nu_t(ns) -> (nx, ny) and optional .advance(ns, dt)
    multiphase: object | None = None  # object with .advance(ns, dt), .rho_mu(ns) -> (rho, mu) cell fields
    body_velocity: tuple[float, float] | None = None  # rigid velocity of the immersed solid (moving bodies)
    u: np.ndarray = field(init=False)
    v: np.ndarray = field(init=False)
    p: np.ndarray = field(init=False)
    T: np.ndarray = field(init=False)
    t: float = 0.0
    history: list = field(default_factory=list)

    def __post_init__(self: NS2D) -> None:
        self.hx, self.hy = self.Lx / self.nx, self.Ly / self.ny
        self.u = np.zeros((self.nx + 1, self.ny + 2))
        self.v = np.zeros((self.nx + 2, self.ny + 1))
        self.p = np.zeros((self.nx, self.ny))
        self.T = np.full((self.nx, self.ny), self.T_ref)
        self.solid = np.zeros((self.nx, self.ny), bool) if self.solid is None else self.solid.astype(bool)
        for s in "WESN":
            self.bc.setdefault(s, BC())
        if (self.bc["W"].kind == "periodic") != (self.bc["E"].kind == "periodic"):
            raise ConfigurationError("periodic must be set on both W and E")
        self.periodic = self.bc["W"].kind == "periodic"
        self.xc = (np.arange(self.nx) + 0.5) * self.hx
        self.yc = (np.arange(self.ny) + 0.5) * self.hy
        self._lu = None
        self._solid_faces()

    # ---- geometry
    def _solid_faces(self: NS2D) -> None:
        s = self.solid
        su = np.zeros((self.nx + 1, self.ny), bool)
        su[1:-1] = s[:-1] | s[1:]
        su[0] |= s[0]
        su[-1] |= s[-1]
        sv = np.zeros((self.nx, self.ny + 1), bool)
        sv[:, 1:-1] = s[:, :-1] | s[:, 1:]
        sv[:, 0] |= s[:, 0]
        sv[:, -1] |= s[:, -1]
        self.su, self.sv = su, sv

    # ---- boundary conditions
    def _profile(self: NS2D, b: BC, coord: np.ndarray) -> np.ndarray:
        return (
            np.asarray(b.value(coord), float) * np.ones_like(coord)
            if callable(b.value)
            else np.full_like(coord, float(b.value))
        )

    def apply_bc(self: NS2D, u: np.ndarray, v: np.ndarray) -> None:
        bc = self.bc
        # normal components
        for side, arr, idx, _inner, coord in (("W", u, 0, 1, self.yc), ("E", u, -1, -2, self.yc)):
            b = bc[side]
            if b.kind == "periodic":
                continue
            if b.kind == "inlet":
                sgn = 1.0 if side == "W" else -1.0
                arr[idx, 1:-1] = sgn * self._profile(b, coord)
            elif b.kind in ("outlet", "convective"):
                pass  # set by the projection (outlet) / convective update
            else:
                arr[idx, 1:-1] = 0.0
        for side, idx, coord in (("S", 0, self.xc), ("N", -1, self.xc)):
            b = bc[side]
            if b.kind == "inlet":
                sgn = 1.0 if side == "S" else -1.0
                v[1:-1, idx] = sgn * self._profile(b, coord)
            elif b.kind in ("outlet", "convective"):
                pass
            else:
                v[1:-1, idx] = 0.0
        # tangential ghosts: u on S/N, v on W/E
        for side, g, ii in (("S", 0, 1), ("N", -1, -2)):
            b = bc[side]
            if b.kind in ("wall", "inlet"):
                u[:, g] = -u[:, ii]
            elif b.kind == "moving":
                u[:, g] = 2 * float(b.value if not callable(b.value) else 0.0) - u[:, ii]
            else:  # slip / outlet / convective
                u[:, g] = u[:, ii]
        if self.periodic:
            u[-1, :] = u[0, :]
            v[0, :] = v[-2, :]
            v[-1, :] = v[1, :]
        else:
            for side, g, ii in (("W", 0, 1), ("E", -1, -2)):
                b = bc[side]
                if b.kind in ("wall", "inlet"):
                    v[g, :] = -v[ii, :]
                elif b.kind == "moving":
                    v[g, :] = 2 * float(b.value if not callable(b.value) else 0.0) - v[ii, :]
                else:
                    v[g, :] = v[ii, :]
        # immersed solids (at rest, or moving rigidly with body_velocity = (ub, vb))
        ub, vb = self.body_velocity if self.body_velocity is not None else (0.0, 0.0)
        u[:, 1:-1][self.su] = ub
        v[1:-1, :][self.sv] = vb

    def _outlet_extrapolate(self: NS2D, u: np.ndarray, v: np.ndarray, dt: float) -> None:
        for side, idx, ii in (("E", -1, -2), ("W", 0, 1)):
            b = self.bc[side]
            if b.kind == "outlet":
                u[idx, 1:-1] = u[ii, 1:-1]
            elif b.kind == "convective":
                uc = float(b.value) if b.value else max(abs(u[ii, 1:-1]).mean(), 1e-12)
                u[idx, 1:-1] = u[idx, 1:-1] - dt * uc * (u[idx, 1:-1] - u[ii, 1:-1]) / self.hx * (
                    1 if side == "E" else -1
                )
        for side, idx, ii in (("N", -1, -2), ("S", 0, 1)):
            b = self.bc[side]
            if b.kind == "outlet":
                v[1:-1, idx] = v[1:-1, ii]
            elif b.kind == "convective":
                vc = float(b.value) if b.value else max(abs(v[1:-1, ii]).mean(), 1e-12)
                v[1:-1, idx] = v[1:-1, idx] - dt * vc * (v[1:-1, idx] - v[1:-1, ii]) / self.hy * (
                    1 if side == "N" else -1
                )

    # ---- operators
    def cell_velocity(self: NS2D) -> tuple[np.ndarray, np.ndarray]:
        return 0.5 * (self.u[:-1, 1:-1] + self.u[1:, 1:-1]), 0.5 * (self.v[1:-1, :-1] + self.v[1:-1, 1:])

    def nu_eff(self: NS2D) -> np.ndarray:
        nu = np.full((self.nx, self.ny), self.nu)
        if self.multiphase is not None:
            r, m = self.multiphase.rho_mu(self)
            nu = m / r
        if self.turbulence is not None:
            nu = nu + self.turbulence.nu_t(self)
        return nu

    def _rhs(self: NS2D, u: np.ndarray, v: np.ndarray, nu: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
        nx, ny, hx, hy = self.nx, self.ny, self.hx, self.hy
        backflow = {s: self.bc[s].kind in ("outlet", "convective") for s in "WESN"}
        # --- u momentum on interior u faces (i = 1..nx-1, j = 1..ny)
        nxx, nyy = nx, ny
        ue = np.pad(u, ((2, 2), (0, 0)), mode="wrap" if self.periodic else "edge")
        a = 0.5 * (u[:-1] + u[1:])  # cell-centre advecting velocity, cells 0..nx-1
        qf = _face(ue[1 : nxx + 1], ue[2 : nxx + 2], ue[3 : nxx + 3], ue[4 : nxx + 4], a)
        Fx = a * qf  # (nx, ny+2)
        uy = np.pad(u, ((0, 0), (1, 1)), mode="edge")
        vy = 0.5 * (self.v[:-1, :] + self.v[1:, :]) if v is self.v else 0.5 * (v[:-1, :] + v[1:, :])
        if backflow["N"]:
            vy[:, -1] = np.maximum(vy[:, -1], 0.0)
        if backflow["S"]:
            vy[:, 0] = np.minimum(vy[:, 0], 0.0)
        qy = _face(uy[:, 0 : nyy + 1], uy[:, 1 : nyy + 2], uy[:, 2 : nyy + 3], uy[:, 3 : nyy + 4], vy)
        Fy = vy * qy  # (nx+1, ny+1)
        conv_u = (Fx[1:, 1:-1] - Fx[:-1, 1:-1]) / hx + (Fy[1:-1, 1:] - Fy[1:-1, :-1]) / hy
        nu_x = nu  # at cell centres between u faces
        nu_c = np.pad(nu, ((1, 1), (1, 1)), mode="edge")
        nu_corner = 0.25 * (nu_c[:-1, :-1] + nu_c[1:, :-1] + nu_c[:-1, 1:] + nu_c[1:, 1:])  # (nx+1, ny+1)
        dudx = (u[1:, 1:-1] - u[:-1, 1:-1]) / hx  # cells (nx, ny)
        dudy = (u[:, 1:] - u[:, :-1]) / hy  # (nx+1, ny+1) corners
        diff_u = (nu_x[1:] * dudx[1:] - nu_x[:-1] * dudx[:-1]) / hx + (
            nu_corner[1:-1, 1:] * dudy[1:-1, 1:] - nu_corner[1:-1, :-1] * dudy[1:-1, :-1]
        ) / hy
        ru = np.zeros_like(u)
        ru[1:-1, 1:-1] = -conv_u + diff_u
        # --- v momentum on interior v faces (i = 1..nx, j = 1..ny-1)
        ve = np.pad(v, ((0, 0), (2, 2)), mode="edge")
        b = 0.5 * (v[:, :-1] + v[:, 1:])  # cells 0..ny-1
        qf = _face(ve[:, 1 : nyy + 1], ve[:, 2 : nyy + 2], ve[:, 3 : nyy + 3], ve[:, 4 : nyy + 4], b)
        Gy = b * qf  # (nx+2, ny)
        vx = np.pad(v, ((1, 1), (0, 0)), mode="wrap" if self.periodic else "edge")
        ux = 0.5 * (u[:, :-1] + u[:, 1:])  # u at v-face rows, vertical faces i=0..nx
        if backflow["E"]:
            ux[-1] = np.maximum(ux[-1], 0.0)
        if backflow["W"]:
            ux[0] = np.minimum(ux[0], 0.0)
        qx = _face(vx[0 : nxx + 1], vx[1 : nxx + 2], vx[2 : nxx + 3], vx[3 : nxx + 4], ux)
        Gx = ux * qx  # (nx+1, ny+1)
        conv_v = (Gx[1:, 1:-1] - Gx[:-1, 1:-1]) / hx + (Gy[1:-1, 1:] - Gy[1:-1, :-1]) / hy
        dvdy = (v[1:-1, 1:] - v[1:-1, :-1]) / hy  # cells (nx, ny)
        dvdx = (v[1:, :] - v[:-1, :]) / hx  # corners (nx+1, ny+1)
        diff_v = (nu_corner[1:, 1:-1] * dvdx[1:, 1:-1] - nu_corner[:-1, 1:-1] * dvdx[:-1, 1:-1]) / hx + (
            nu[:, 1:] * dvdy[:, 1:] - nu[:, :-1] * dvdy[:, :-1]
        ) / hy
        rv = np.zeros_like(v)
        rv[1:-1, 1:-1] = -conv_v + diff_v
        # buoyancy / gravity
        if self.beta and self.alpha:
            Tf = 0.5 * (self.T[:, 1:] + self.T[:, :-1])
            rv[1:-1, 1:-1] += -self.gravity[1] * self.beta * (Tf - self.T_ref) * -1.0
        elif self.multiphase is not None and any(self.gravity):
            rv[1:-1, 1:-1] += self.gravity[1]
            ru[1:-1, 1:-1] += self.gravity[0]
        return ru, rv

    # ---- pressure projection
    def _poisson(self: NS2D, rho_c: np.ndarray | None) -> sps.csr_matrix:
        nx, ny, hx, hy = self.nx, self.ny, self.hx, self.hy
        N = nx * ny
        idx = np.arange(N).reshape(nx, ny)
        fl = ~self.solid
        rows, cols, vals = [], [], []
        diag = np.zeros(N)
        inv_r = np.ones((nx, ny)) if rho_c is None else 1.0 / rho_c

        def link(a: np.ndarray, b: np.ndarray, coef: np.ndarray) -> None:
            rows.extend([a, b])
            cols.extend([b, a])
            vals.extend([-coef, -coef])
            np.add.at(diag, a, coef)
            np.add.at(diag, b, coef)

        both = fl[:-1] & fl[1:]
        cx = 2.0 / (inv_r[:-1] ** -1 + inv_r[1:] ** -1) / hx**2
        link(idx[:-1][both], idx[1:][both], cx[both])
        both = fl[:, :-1] & fl[:, 1:]
        cy = 2.0 / (inv_r[:, :-1] ** -1 + inv_r[:, 1:] ** -1) / hy**2
        link(idx[:, :-1][both], idx[:, 1:][both], cy[both])
        if self.periodic:
            both = fl[0] & fl[-1]
            cxp = 2.0 / (1 / inv_r[0] + 1 / inv_r[-1]) / hx**2
            link(idx[0][both], idx[-1][both], cxp[both])
        dirichlet = False
        for side, sl, h in (
            ("W", (0, slice(None)), hx),
            ("E", (-1, slice(None)), hx),
            ("S", (slice(None), 0), hy),
            ("N", (slice(None), -1), hy),
        ):
            if self.bc[side].kind == "outlet":
                cells = idx[sl][fl[sl]]
                np.add.at(diag, cells, 2.0 * inv_r[sl][fl[sl]] / h**2)
                dirichlet = True
        diag[~fl.ravel()] = 1.0
        if not dirichlet:
            first = idx[fl][0]
            diag[first] += 1.0 / hx**2  # pin the pressure level
        A = sps.csr_matrix(
            (
                np.concatenate(vals) if vals else [],
                (np.concatenate(rows) if rows else [], np.concatenate(cols) if cols else []),
            ),
            shape=(N, N),
        ) + sps.diags(diag)
        return A.tocsr()

    def _project(self: NS2D, u: np.ndarray, v: np.ndarray, dt: float, rho_c: np.ndarray | None) -> None:
        nx, ny, hx, hy = self.nx, self.ny, self.hx, self.hy
        div = (u[1:, 1:-1] - u[:-1, 1:-1]) / hx + (v[1:-1, 1:] - v[1:-1, :-1]) / hy
        b = -(div / dt)
        b[self.solid] = 0.0
        if rho_c is None:
            if self._lu is None:
                self._lu = spl.splu(self._poisson(None).tocsc())
            phi = self._lu.solve(b.ravel()).reshape(nx, ny)
        else:
            phi, _ = solve(self._poisson(rho_c), b.ravel(), symmetric=True, tol=1e-9)
            phi = phi.reshape(nx, ny)
        ir = np.ones((nx, ny)) if rho_c is None else 1.0 / rho_c
        irx = 2.0 / (1 / ir[:-1] + 1 / ir[1:])
        u[1:-1, 1:-1] -= dt * irx * (phi[1:] - phi[:-1]) / hx
        iry = 2.0 / (1 / ir[:, :-1] + 1 / ir[:, 1:])
        v[1:-1, 1:-1] -= dt * iry * (phi[:, 1:] - phi[:, :-1]) / hy
        if self.periodic:
            corr = dt * 2.0 / (1 / ir[0] + 1 / ir[-1]) * (phi[0] - phi[-1]) / hx
            u[0, 1:-1] -= corr
            u[-1, 1:-1] = u[0, 1:-1]
        for side in "WESN":
            if self.bc[side].kind != "outlet":
                continue
            if side == "E":
                u[-1, 1:-1] -= dt * ir[-1] * (0.0 - phi[-1]) / (0.5 * hx)
            elif side == "W":
                u[0, 1:-1] -= dt * ir[0] * (phi[0] - 0.0) / (0.5 * hx)
            elif side == "N":
                v[1:-1, -1] -= dt * ir[:, -1] * (0.0 - phi[:, -1]) / (0.5 * hy)
            else:
                v[1:-1, 0] -= dt * ir[:, 0] * (phi[:, 0] - 0.0) / (0.5 * hy)
        self.p = phi * (self.rho if rho_c is None else 1.0)

    # ---- scalars
    def advect_diffuse(
        self: NS2D,
        phi: np.ndarray,
        kappa: np.ndarray | float,
        dt: float,
        bc_values: dict | None = None,
        source: np.ndarray | float = 0.0,
    ) -> np.ndarray:
        """Explicit MUSCL advection + diffusion of a cell scalar (Dirichlet sides from bc_values, else zero-gradient)."""
        nx, ny, hx, hy = self.nx, self.ny, self.hx, self.hy
        bv = bc_values or {}
        pe = np.pad(phi, ((2, 2), (2, 2)), mode="wrap" if self.periodic else "edge")

        # Dirichlet sides: ghost = 2 phi_wall - phi_interior so the face value equals the wall value
        def side_val(key: str, n: int) -> np.ndarray:
            return np.broadcast_to(np.asarray(bv[key], float), (n,))

        if bv.get("W") is not None:
            pe[:2, 2:-2] = (2 * side_val("W", ny) - phi[0])[None, :]
        if bv.get("E") is not None:
            pe[-2:, 2:-2] = (2 * side_val("E", ny) - phi[-1])[None, :]
        if bv.get("S") is not None:
            pe[2:-2, :2] = (2 * side_val("S", nx) - phi[:, 0])[:, None]
        if bv.get("N") is not None:
            pe[2:-2, -2:] = (2 * side_val("N", nx) - phi[:, -1])[:, None]
        Fx = self.u[:, 1:-1] * _face(pe[:-3, 2:-2], pe[1:-2, 2:-2], pe[2:-1, 2:-2], pe[3:, 2:-2], self.u[:, 1:-1])
        Fy = self.v[1:-1, :] * _face(pe[2:-2, :-3], pe[2:-2, 1:-2], pe[2:-2, 2:-1], pe[2:-2, 3:], self.v[1:-1, :])
        k = np.full((nx, ny), kappa) if np.isscalar(kappa) else kappa
        kp = np.pad(k, 1, mode="edge")
        pc = pe[1:-1, 1:-1]
        kx = 0.5 * (kp[:-1, 1:-1] + kp[1:, 1:-1])
        ky = 0.5 * (kp[1:-1, :-1] + kp[1:-1, 1:])
        Dx = kx * (pc[1:, 1:-1] - pc[:-1, 1:-1]) / hx
        Dy = ky * (pc[1:-1, 1:] - pc[1:-1, :-1]) / hy
        for side in "WE":
            if bv.get(side) is None and not self.periodic:
                (Dx.__setitem__(0, 0.0) if side == "W" else Dx.__setitem__(-1, 0.0))
        for side in "SN":
            if bv.get(side) is None:
                (Dy.__setitem__((slice(None), 0), 0.0) if side == "S" else Dy.__setitem__((slice(None), -1), 0.0))
        rhs = (
            -(Fx[1:] - Fx[:-1]) / hx
            - (Fy[:, 1:] - Fy[:, :-1]) / hy
            + (Dx[1:] - Dx[:-1]) / hx
            + (Dy[:, 1:] - Dy[:, :-1]) / hy
            + source
        )
        out = phi + dt * rhs
        out[self.solid] = phi[self.solid]
        return out

    # ---- time stepping
    def stable_dt(self: NS2D, cfl: float = 0.5, fo: float = 0.2) -> float:
        umax = max(np.abs(self.u).max(), np.abs(self.v).max(), 1e-12)
        nu = self.nu_eff().max()
        h = min(self.hx, self.hy)
        dt = min(cfl * h / umax, fo * h * h / max(nu, 1e-30))
        if self.alpha:
            dt = min(dt, fo * h * h / self.alpha)
        return dt

    def step(self: NS2D, dt: float) -> None:
        rho_c = None
        if self.multiphase is not None:
            self.multiphase.advance(self, dt)
            rho_c, _ = self.multiphase.rho_mu(self)
        if self.turbulence is not None and hasattr(self.turbulence, "advance"):
            self.turbulence.advance(self, dt)
        nu = self.nu_eff()
        u0, v0 = self.u.copy(), self.v.copy()
        self.apply_bc(self.u, self.v)
        ru, rv = self._rhs(self.u, self.v, nu)
        u1, v1 = self.u + dt * ru, self.v + dt * rv
        self._outlet_extrapolate(u1, v1, dt)
        self.apply_bc(u1, v1)
        self._project(u1, v1, dt, rho_c)
        self.apply_bc(u1, v1)
        ru, rv = self._rhs(u1, v1, nu)
        u2 = 0.5 * (u0 + u1 + dt * ru)
        v2 = 0.5 * (v0 + v1 + dt * rv)
        self._outlet_extrapolate(u2, v2, 0.5 * dt)
        self.apply_bc(u2, v2)
        self._project(u2, v2, 0.5 * dt, rho_c)
        self.apply_bc(u2, v2)
        self.u, self.v = u2, v2
        if self.alpha:
            tb = {s: self.bc[s].temperature for s in "WESN"}
            self.T = self.advect_diffuse(self.T, self.alpha, dt, tb)
        self.t += dt
        if not (np.isfinite(self.u).all() and np.isfinite(self.v).all()):
            raise SolverDivergenceError("non-finite velocity", context={"t": self.t})

    def run(
        self: NS2D,
        t_end: float | None = None,
        steady_tol: float | None = 1e-5,
        max_steps: int = 200000,
        cfl: float = 0.5,
        controller: object | None = None,
        every: int = 50,
        log: Callable[[str], None] | None = None,
    ) -> NS2D:
        """March in time; stops at t_end or when max|du/dt| / U_ref < steady_tol (steady problems)."""
        uref = max(np.abs(self.u).max(), np.abs(self.v).max(), 1e-12)
        for k in range(max_steps):
            dt = controller.next_dt(self) if controller is not None else self.stable_dt(cfl)
            if t_end is not None:
                dt = min(dt, t_end - self.t)
                if dt <= 1e-14:
                    break
            uo, To = self.u.copy(), self.T.copy()
            self.step(dt)
            uref = max(uref, np.abs(self.u).max(), np.abs(self.v).max())
            rate = float(np.abs(self.u - uo).max() / dt / max(uref, 1e-12))
            if self.alpha:
                dTref = max(np.ptp(self.T), 1e-12)
                rate = max(rate, float(np.abs(self.T - To).max() / dt / dTref))
            if k % every == 0:
                self.history.append((self.t, rate, self.divergence()))
                if log:
                    log(f"step {k} t={self.t:.4g} dt={dt:.3g} rate={rate:.2e} div={self.divergence():.1e}")
            if steady_tol is not None and t_end is None and k > 200 and rate < steady_tol:
                self.history.append((self.t, rate, self.divergence()))
                break
        return self

    # ---- diagnostics
    def divergence(self: NS2D) -> float:
        div = (self.u[1:, 1:-1] - self.u[:-1, 1:-1]) / self.hx + (self.v[1:-1, 1:] - self.v[1:-1, :-1]) / self.hy
        div[self.solid] = 0
        return float(np.abs(div).max())

    def reattachment(self: NS2D, j_row: int = 0, x_from: float = 0.0) -> float:
        """x where the near-wall u (row j_row) changes from negative to positive downstream of x_from."""
        uw = self.u[:, 1 + j_row]
        x = np.arange(self.nx + 1) * self.hx
        for i in range(1, len(x)):
            if x[i] > x_from and uw[i - 1] < 0 <= uw[i]:
                return float(x[i - 1] - uw[i - 1] * (x[i] - x[i - 1]) / (uw[i] - uw[i - 1]))
        return float("nan")

    def centerline_u(self: NS2D) -> tuple[np.ndarray, np.ndarray]:
        i = self.nx // 2
        return self.yc, self.u[i, 1:-1] if self.nx % 2 == 0 else 0.5 * (self.u[i, 1:-1] + self.u[i + 1, 1:-1])


# ---- benchmark set-ups ------------------------------------------------------------------------------------------------
GHIA_RE100 = (
    np.array(
        [
            0.9766,
            0.9688,
            0.9609,
            0.9531,
            0.8516,
            0.7344,
            0.6172,
            0.5,
            0.4531,
            0.2813,
            0.1719,
            0.1016,
            0.0703,
            0.0625,
            0.0547,
        ]
    ),
    np.array(
        [
            0.84123,
            0.78871,
            0.73722,
            0.68717,
            0.23151,
            0.00332,
            -0.13641,
            -0.20581,
            -0.2109,
            -0.15662,
            -0.1015,
            -0.06434,
            -0.04775,
            -0.04192,
            -0.03717,
        ]
    ),
)


def lid_driven_cavity(n: int = 64, Re: float = 100.0) -> NS2D:
    return NS2D(1.0, 1.0, n, n, 1.0 / Re, {"N": BC("moving", 1.0)})


def backward_facing_step(Re: float = 100.0, n_per_h: int = 10, L_over_h: float = 30.0) -> NS2D:
    """Channel of height H = 2S (step S = 0.5), inlet over the upper half with a parabolic profile (mean U = 1).
    Re = U_mean * H_inlet(=S) ... uses Re based on the inlet height S and mean velocity (Gartling uses 2*U*h)."""
    S = 0.5
    H = 2 * S
    nx, ny = int(L_over_h * H * n_per_h), int(H * n_per_h)
    inlet = lambda y: np.where(y > S, 6.0 * (y - S) * (H - y) / S**2, 0.0)  # noqa: E731
    ns = NS2D(
        L_over_h * H,
        H,
        nx,
        ny,
        1.0 * S / Re,
        {"W": BC("inlet", inlet), "E": BC("outlet"), "S": BC("wall"), "N": BC("wall")},
    )
    return ns


def self_check(n: int = 32) -> dict:
    ns = lid_driven_cavity(n).run(steady_tol=1e-4, max_steps=40000)
    y, u = ns.centerline_u()
    err = float(np.abs(np.interp(GHIA_RE100[0], y, u) - GHIA_RE100[1]).max())
    bfs = backward_facing_step(Re=50, n_per_h=8, L_over_h=10).run(steady_tol=1e-4, max_steps=40000)
    return {
        "cavity_Re100_max_u_error_vs_Ghia": err,
        "cavity_divergence": ns.divergence(),
        "bfs_Re50_reattachment_x_over_S": bfs.reattachment(0) / 0.5,
        "bfs_divergence": bfs.divergence(),
    }
