"""Cell-centred finite volumes on unstructured 2D/3D meshes (register items 2, 3, 5).

Scalar transport  d(phi)/dt + div(u phi) = div(Gamma grad phi) + S  on any Mesh (tri/quad/tet/hex):
* diffusion: over-relaxed non-orthogonal correction with least-squares cell gradients (deferred correction),
* convection: upwind or bounded second-order (upwind + limited linear reconstruction, deferred correction),
* boundaries: Dirichlet / Neumann / Robin / Symmetry from bcs_materials (per tag), steady or implicit transient
  (backward Euler / BDF2),
* linear systems solved with linalg.solve (AMG-preconditioned Krylov).
"""

from __future__ import annotations
from dataclasses import dataclass as _phase_dataclass
from typing import Any as _EDAAny

from collections.abc import Callable

import numpy as np
import scipy.sparse as sps

from .bcs_materials import Dirichlet, Neumann, Robin, Symmetry, evaluate
from .linalg import solve
from .mesh import Mesh


def lsq_gradient(m: Mesh, phi: np.ndarray, bvals: np.ndarray | None = None) -> np.ndarray:
    """Least-squares cell gradients (boundary faces use face values bvals where given)."""
    t = m.topology()
    cc = m.centroids()
    nc, dim = len(cc), m.dim
    A = np.zeros((nc, dim, dim))
    rhs = np.zeros((nc, dim))
    o, n = t["owner"], t["neighbour"]
    inner = n >= 0
    d = cc[n[inner]] - cc[o[inner]]
    dphi = phi[n[inner]] - phi[o[inner]]
    w = 1.0 / np.einsum("ij,ij->i", d, d)
    for owners in (o[inner], n[inner]):  # (-d)(-dphi) = d dphi for the neighbour side
        np.add.at(A, owners, w[:, None, None] * np.einsum("ij,ik->ijk", d, d))
        np.add.at(rhs, owners, (w * dphi)[:, None] * d)
    if bvals is not None:
        b = t["boundary"]
        ok = np.isfinite(bvals[b])
        bb = b[ok]
        db = t["centre"][bb] - cc[o[bb]]
        wb = 1.0 / np.einsum("ij,ij->i", db, db)
        np.add.at(A, o[bb], wb[:, None, None] * np.einsum("ij,ik->ijk", db, db))
        np.add.at(rhs, o[bb], (wb * (bvals[bb] - phi[o[bb]]))[:, None] * db)
    A += np.eye(dim)[None] * 1e-14 * np.abs(A).max()
    return np.linalg.solve(A, rhs[..., None])[..., 0]


def solve_scalar(
    m: Mesh,
    gamma: float | np.ndarray,
    bcs: dict,
    source: Callable[[np.ndarray], np.ndarray] | np.ndarray | float = 0.0,
    velocity: np.ndarray | None = None,
    scheme: str = "upwind",
    n_correctors: int = 10,
    phi0: np.ndarray | None = None,
    dt: float | None = None,
    t: float = 0.0,
    phi_old: np.ndarray | None = None,
    phi_old2: np.ndarray | None = None,
) -> np.ndarray:
    """Solve one (steady or implicit time step) scalar problem. velocity: per-face normal velocity (nf,) or cell
    vectors (nc, dim). bcs: {tag: Dirichlet|Neumann|Robin|Symmetry}."""
    T = m.topology()
    cc = m.centroids()
    V = m.volumes()
    nc = len(cc)
    o, n, A_f, nrm, fc = T["owner"], T["neighbour"], T["area"], T["normal"], T["centre"]
    nf = len(o)
    gam_c = np.full(nc, float(gamma)) if np.isscalar(gamma) else np.asarray(gamma, float)
    inner = np.where(n >= 0)[0]
    bnd = T["boundary"]
    # face normal velocities
    if velocity is None:
        F = np.zeros(nf)
    elif velocity.ndim == 1 and len(velocity) == nf:
        F = velocity * A_f
    else:
        vf = velocity[o].copy()
        vf[inner] = 0.5 * (velocity[o[inner]] + velocity[n[inner]])
        F = np.einsum("ij,ij->i", vf, nrm) * A_f
    # boundary-condition arrays per face
    kind = np.zeros(nf, int)  # 0 interior/zero-flux, 1 Dirichlet, 2 Neumann, 3 Robin
    bval = np.full(nf, np.nan)
    rob_h = np.zeros(nf)
    for tag, bc in bcs.items():
        faces = m.boundary_tags[tag]
        if isinstance(bc, Dirichlet):
            kind[faces], bval[faces] = 1, evaluate(bc.value, fc[faces], t)
        elif isinstance(bc, Neumann):
            kind[faces], bval[faces] = 2, evaluate(bc.flux, fc[faces], t)
        elif isinstance(bc, Robin):
            kind[faces], bval[faces], rob_h[faces] = 3, evaluate(bc.t_inf, fc[faces], t), bc.h
        elif isinstance(bc, Symmetry):
            kind[faces] = 2
            bval[faces] = 0.0
    S = source(cc) if callable(source) else np.broadcast_to(np.asarray(source, float), (nc,)).copy()
    phi = np.zeros(nc) if phi0 is None else phi0.copy()
    # geometric factors
    d_in = cc[n[inner]] - cc[o[inner]]
    dist = np.linalg.norm(d_in, axis=1)
    e = d_in / dist[:, None]
    cosang = np.einsum("ij,ij->i", e, nrm[inner])
    wlin = np.linalg.norm(fc[inner] - cc[n[inner]], axis=1)
    wlin = wlin / (wlin + np.linalg.norm(fc[inner] - cc[o[inner]], axis=1))
    gam_f = 1.0 / (wlin / gam_c[o[inner]] + (1 - wlin) / gam_c[n[inner]])
    Dcoef = gam_f * A_f[inner] / (dist * cosang)  # over-relaxed orthogonal part
    tvec = nrm[inner] - e / cosang[:, None]  # non-orthogonal remainder k = n - e/cos(theta)
    db = fc[bnd] - cc[o[bnd]]
    dnb = np.abs(np.einsum("ij,ij->i", db, nrm[bnd]))
    rows, cols, vals = [], [], []

    def add(r: np.ndarray, c: np.ndarray, v: np.ndarray) -> None:
        rows.append(r)
        cols.append(c)
        vals.append(v)

    return _assemble_and_correct_scalar(_ScalarMeshGeometry(m, cc, V, nc, o, n, A_f, fc, nf, inner, bnd), _ScalarCoefficients(gam_c, F, kind, bval, rob_h, S, Dcoef, tvec, dnb, wlin, gam_f), _ScalarSparseAssembly(rows, cols, vals, add), _ScalarIteration(phi, dt, phi_old, phi_old2, n_correctors, scheme, velocity))


def self_check() -> dict:
    """MMS on a distorted triangle mesh: phi = sin(pi x) sin(pi y), -Δphi = 2 pi^2 phi, Dirichlet all round."""
    from .mesh import polygon_tri

    errs, hs = [], []
    for h in (0.1, 0.05, 0.025):
        m = polygon_tri(np.array([[0, 0], [1, 0], [1, 1], [0, 1]], float), h)
        from .mesh import _tag_box

        _tag_box(m, (0, 0), (1, 1))
        ex = lambda x, t=0: np.sin(np.pi * x[:, 0]) * np.sin(np.pi * x[:, 1])  # noqa: E731
        bcs = {k: Dirichlet(ex) for k in ("xmin", "xmax", "ymin", "ymax")}
        phi = solve_scalar(m, 1.0, bcs, source=lambda c: 2 * np.pi**2 * ex(c))  # noqa: B023 -- closure is called within the same loop iteration
        e = phi - ex(m.centroids())
        errs.append(float(np.sqrt((e**2 * m.volumes()).sum())))
        hs.append(h)
    order = float(np.polyfit(np.log(hs), np.log(errs), 1)[0])
    return {"mms_l2_errors": errs, "observed_order": order}


@_phase_dataclass(frozen=True)
class _ScalarMeshGeometry:
    """Explicit data contract for a numerical execution phase."""
    m: Mesh
    cc: np.ndarray
    V: np.ndarray
    nc: int
    o: np.ndarray
    n: np.ndarray
    A_f: np.ndarray
    fc: np.ndarray
    nf: int
    inner: np.ndarray
    bnd: np.ndarray


@_phase_dataclass(frozen=True)
class _ScalarCoefficients:
    """Explicit data contract for a numerical execution phase."""
    gam_c: np.ndarray
    F: np.ndarray
    kind: np.ndarray
    bval: np.ndarray
    rob_h: np.ndarray
    S: np.ndarray
    Dcoef: np.ndarray
    tvec: np.ndarray
    dnb: np.ndarray
    wlin: np.ndarray
    gam_f: np.ndarray


@_phase_dataclass(frozen=True)
class _ScalarSparseAssembly:
    """Explicit data contract for a numerical execution phase."""
    rows: list[np.ndarray]
    cols: list[np.ndarray]
    vals: list[np.ndarray]
    add: Callable[[np.ndarray, np.ndarray, np.ndarray], None]


@_phase_dataclass(frozen=True)
class _ScalarIteration:
    """Explicit data contract for a numerical execution phase."""
    phi: np.ndarray
    dt: float | None
    phi_old: np.ndarray | None
    phi_old2: np.ndarray | None
    n_correctors: int
    scheme: str
    velocity: np.ndarray | None


def _assemble_and_correct_scalar(geometry: _ScalarMeshGeometry, coefficients: _ScalarCoefficients, assembly: _ScalarSparseAssembly, iteration: _ScalarIteration) -> np.ndarray:
    m, cc, V, nc, o, n, A_f, fc, nf, inner, bnd = geometry.m, geometry.cc, geometry.V, geometry.nc, geometry.o, geometry.n, geometry.A_f, geometry.fc, geometry.nf, geometry.inner, geometry.bnd
    gam_c, F, kind, bval, rob_h, S, Dcoef, tvec, dnb, wlin, gam_f = coefficients.gam_c, coefficients.F, coefficients.kind, coefficients.bval, coefficients.rob_h, coefficients.S, coefficients.Dcoef, coefficients.tvec, coefficients.dnb, coefficients.wlin, coefficients.gam_f
    rows, cols, vals, add = assembly.rows, assembly.cols, assembly.vals, assembly.add
    phi, dt, phi_old, phi_old2, n_correctors, scheme, velocity = iteration.phi, iteration.dt, iteration.phi_old, iteration.phi_old2, iteration.n_correctors, iteration.scheme, iteration.velocity
    add(o[inner], o[inner], Dcoef)
    add(n[inner], n[inner], Dcoef)
    add(o[inner], n[inner], -Dcoef)
    add(n[inner], o[inner], -Dcoef)
    Fi = F[inner]
    add(o[inner], o[inner], np.maximum(Fi, 0))
    add(o[inner], n[inner], np.minimum(Fi, 0))
    add(n[inner], n[inner], np.maximum(-Fi, 0))
    add(n[inner], o[inner], np.minimum(-Fi, 0))
    b0 = S * V
    diag_b = np.zeros(nc)
    kb = kind[bnd]
    gb = gam_c[o[bnd]]
    D1 = kb == 1
    cD = gb[D1] * A_f[bnd][D1] / dnb[D1]
    np.add.at(diag_b, o[bnd][D1], cD)
    np.add.at(b0, o[bnd][D1], cD * bval[bnd][D1])
    N2 = kb == 2
    np.add.at(b0, o[bnd][N2], -bval[bnd][N2] * A_f[bnd][N2])
    R3 = kb == 3
    cR = 1.0 / (1.0 / (rob_h[bnd][R3] * A_f[bnd][R3]) + dnb[R3] / (gb[R3] * A_f[bnd][R3]))
    np.add.at(diag_b, o[bnd][R3], cR)
    np.add.at(b0, o[bnd][R3], cR * bval[bnd][R3])
    Fb = F[bnd]
    inflow = Fb < 0
    np.add.at(diag_b, o[bnd][~inflow], Fb[~inflow])
    dirin = inflow & D1
    np.add.at(b0, o[bnd][dirin], -Fb[dirin] * bval[bnd][dirin])
    if dt is not None:
        if phi_old2 is not None:
            diag_b += 1.5 * V / dt
            b0 += V / dt * (2 * phi_old - 0.5 * phi_old2)
        else:
            diag_b += V / dt
            b0 += V / dt * phi_old
    A = sps.csr_matrix((np.concatenate(vals), (np.concatenate(rows), np.concatenate(cols))), shape=(nc, nc))
    A = (A + sps.diags(diag_b)).tocsr()
    for it in range(n_correctors + 1):
        b = b0.copy()
        if it > 0 or scheme != "upwind":
            bfv = np.full(nf, np.nan)
            bfv[bnd] = np.where(kind[bnd] == 1, bval[bnd], phi[o[bnd]])
            g = lsq_gradient(m, phi, bfv)
            gf = wlin[:, None] * g[o[inner]] + (1 - wlin)[:, None] * g[n[inner]]
            corr = gam_f * A_f[inner] * np.einsum("ij,ij->i", gf, tvec)
            np.add.at(b, o[inner], corr)
            np.add.at(b, n[inner], -corr)
            if scheme != "upwind":
                up = np.where(Fi >= 0, o[inner], n[inner])
                r = fc[inner] - cc[up]
                hi = phi[up] + np.einsum("ij,ij->i", g[up], r)
                lo_v, hi_v = np.minimum(phi[o[inner]], phi[n[inner]]), np.maximum(phi[o[inner]], phi[n[inner]])
                hi = np.clip(hi, lo_v, hi_v)  # bounded (TVD-like) face value
                dc = Fi * (hi - phi[up])
                np.add.at(b, o[inner], -dc)
                np.add.at(b, n[inner], dc)
        phi_new, _ = solve(A, b, symmetric=velocity is None, tol=1e-11)
        if it > 0 and np.abs(phi_new - phi).max() < 1e-10 * max(1.0, np.abs(phi_new).max()):
            phi = phi_new
            break
        phi = phi_new
    return phi


