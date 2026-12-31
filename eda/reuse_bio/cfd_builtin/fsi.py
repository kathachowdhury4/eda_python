"""Fluid-solid coupling (register item 10).

* ``PartitionedCoupler``: Dirichlet-Neumann partitioned coupling of any fluid and solid solver through interface
  fields, with Aitken dynamic relaxation (Kuttler & Wall 2008) or IQN-ILS quasi-Newton (Degroote 2009); used for
  steady FSI and for each step of transient FSI.
* ``flexible_flap``: steady FSI of a flexible cantilever flap in channel flow - ns2d (immersed staircase flap
  rasterised from the deflected shape) coupled to an Euler-Bernoulli beam FE (pressure + shear load per segment).
* ``cht_coupled``: conjugate heat transfer between ns2d (fluid temperature) and an unstructured FV solid (fvm),
  Dirichlet-Neumann exchange (fluid gets wall temperature, solid gets heat flux) with Aitken relaxation.
* The monolithic linear CHT solver (geometry_solver.builtin_cht) remains for 3D screening.
"""

from __future__ import annotations

from collections.abc import Callable
from dataclasses import dataclass, field

import numpy as np

from eda.reuse_bio.cfd_core.errors import ConvergenceError


@dataclass
class PartitionedCoupler:
    fluid: Callable[[np.ndarray], np.ndarray]  # interface displacement (or temperature) -> load (or heat flux)
    solid: Callable[[np.ndarray], np.ndarray]  # load -> interface displacement
    method: str = "aitken"  # aitken | iqn-ils | fixed
    omega0: float = 0.3
    tol: float = 1e-6
    max_iter: int = 100
    history: list = field(default_factory=list)

    def solve(self: PartitionedCoupler, d0: np.ndarray) -> np.ndarray:
        d = np.asarray(d0, float).copy()
        w = self.omega0
        r_old = None
        V, W = [], []
        d_tilde_old = None
        for _it in range(self.max_iter):
            d_tilde = self.solid(self.fluid(d))
            r = d_tilde - d
            nr = float(np.linalg.norm(r) / max(np.linalg.norm(d_tilde), 1e-14))
            self.history.append(nr)
            if nr < self.tol:
                return d_tilde
            if self.method == "iqn-ils" and r_old is not None:
                V.insert(0, r - r_old)
                W.insert(0, d_tilde - d_tilde_old)
                Vm, Wm = np.array(V).T, np.array(W).T
                c, *_ = np.linalg.lstsq(Vm, -r, rcond=None)
                d = d_tilde + Wm @ c
            else:
                if self.method == "aitken" and r_old is not None:
                    dr = r - r_old
                    w = -w * float(r_old @ dr) / max(float(dr @ dr), 1e-300)
                    w = float(np.clip(w, -2.0, 2.0)) if np.isfinite(w) else self.omega0
                d = d + w * r
            r_old, d_tilde_old = r, d_tilde
        raise ConvergenceError("partitioned coupling did not converge", context={"residual": self.history[-1]})


def _beam_cantilever(L: float, EI: float, q: np.ndarray) -> np.ndarray:
    """Euler-Bernoulli cantilever (clamped at s = 0) under a distributed load q(s) at n element mid-points; returns
    nodal deflections w(s_i), i = 0..n (Hermite FE)."""
    n = len(q)
    h = L / n
    k = (
        EI
        / h**3
        * np.array(
            [
                [12, 6 * h, -12, 6 * h],
                [6 * h, 4 * h * h, -6 * h, 2 * h * h],
                [-12, -6 * h, 12, -6 * h],
                [6 * h, 2 * h * h, -6 * h, 4 * h * h],
            ]
        )
    )
    N = 2 * (n + 1)
    K = np.zeros((N, N))
    f = np.zeros(N)
    for e in range(n):
        s = slice(2 * e, 2 * e + 4)
        K[s, s] += k
        f[s] += q[e] * h * np.array([0.5, h / 12, 0.5, -h / 12])
    u = np.zeros(N)
    u[2:] = np.linalg.solve(K[2:, 2:], f[2:])
    return u[0::2]


def flexible_flap(U: float = 1.0, nu: float = 0.02, EI: float = 0.5, n: int = 20, method: str = "aitken") -> dict:
    """Vertical cantilever flap (height 0.5, clamped on the floor at x = 1) in a 4 x 1 channel. Interface variable:
    flap tip-line horizontal deflection at the beam nodes."""
    from .ns2d import BC, NS2D

    Lx, Ly, nx, ny = 4.0, 1.0, 16 * 4, 16
    Lf, x0, tf = 0.5, 1.0, 0.06
    nseg = 8
    s_nodes = np.linspace(0, Lf, nseg + 1)
    inlet = lambda y: 6 * U * y * (1 - y)  # noqa: E731
    state = {"ns": None}

    def fluid(w: np.ndarray) -> np.ndarray:
        X, Y = np.meshgrid((np.arange(nx) + 0.5) * Lx / nx, (np.arange(ny) + 0.5) * Ly / ny, indexing="ij")
        defl = np.interp(Y, s_nodes, w)
        solid = (np.abs(X - (x0 + defl)) < tf / 2 + 0.5 * Lx / nx) & (Y < Lf)
        ns = NS2D(
            Lx,
            Ly,
            nx,
            ny,
            nu,
            {"W": BC("inlet", inlet), "E": BC("outlet"), "S": BC("wall"), "N": BC("wall")},
            solid=solid,
        )
        if state["ns"] is not None:
            ns.u[:], ns.v[:] = state["ns"].u, state["ns"].v
        ns.run(steady_tol=1e-4, max_steps=20000)
        state["ns"] = ns
        # net horizontal load per segment from the pressure difference across the flap (upstream - downstream)
        q = np.zeros(nseg)
        for k in range(nseg):
            rows = np.where((ns.yc >= s_nodes[k]) & (ns.yc < s_nodes[k + 1]))[0]
            pu, pd = [], []
            for j in rows:
                cols = np.where(solid[:, j])[0]
                if len(cols):
                    pu.append(ns.p[max(cols.min() - 1, 0), j])
                    pd.append(ns.p[min(cols.max() + 1, nx - 1), j])
            q[k] = (np.mean(pu) - np.mean(pd)) if pu else 0.0
        return q

    def solid_fn(q: np.ndarray) -> np.ndarray:
        return _beam_cantilever(Lf, EI, q)

    cp = PartitionedCoupler(fluid, solid_fn, method=method, tol=1e-3, max_iter=30)
    w = cp.solve(np.zeros(nseg + 1))
    return {"tip_deflection": float(w[-1]), "iterations": len(cp.history), "residuals": cp.history}


def cht_coupled(h_ratio: float = 1.0) -> dict:
    """Heated solid slab (unstructured FV) under a channel flow (ns2d): fluid sees the interface temperature,
    the solid sees the interface heat flux; converged interface temperature and energy balance returned."""
    from .bcs_materials import Neumann, Robin
    from .fvm import solve_scalar
    from .mesh import box2d
    from .ns2d import BC, NS2D

    Lx, Hf, Hs = 2.0, 0.5, 0.2
    nx, nyf = 40, 20
    q_heat = 5.0  # heat flux into the solid bottom (W/m)
    k_s = 1.0
    alpha_f, nu = 0.02, 0.02
    inlet = lambda y: 6 * 0.5 * y / Hf * (1 - y / Hf)  # noqa: E731
    solid_mesh = box2d(Lx, Hs, nx, 8, "quad")
    ns = NS2D(
        Lx,
        Hf,
        nx,
        nyf,
        nu,
        {"W": BC("inlet", inlet, temperature=0.0), "E": BC("outlet"), "S": BC("wall"), "N": BC("wall")},
        alpha=alpha_f,
    )
    ns.run(steady_tol=1e-4, max_steps=20000)  # isothermal flow field first (no buoyancy)

    xs = ns.xc
    top_faces = solid_mesh.boundary_tags["ymax"]
    T_face_x = solid_mesh.topology()["centre"][top_faces][:, 0]

    hf = alpha_f / (0.5 * ns.hy)  # conductance of the half fluid cell next to the wall (rho cp = 1, k_f = alpha_f)
    dt_s = ns.stable_dt(0.4)

    def fluid(Tw: np.ndarray) -> np.ndarray:
        """Interface temperature (Dirichlet for the fluid) -> fluid temperature in the wall-adjacent cells."""
        T = ns.T.copy()
        for _ in range(20000):
            pe = T
            T = ns.advect_diffuse(T, alpha_f, dt_s, {"W": 0.0, "S": Tw})
            if np.abs(T - pe).max() < 1e-9:
                break
        ns.T = T
        return T[:, 0].copy()

    def solid_fn(T_near: np.ndarray) -> np.ndarray:
        """Robin coupling (h = half-cell conductance, T_inf = fluid near-wall temperature) -> interface temperature."""
        Tinf = lambda c, t=0: np.interp(c[:, 0], xs, T_near)  # noqa: E731
        phi = solve_scalar(solid_mesh, k_s, {"ymin": Neumann(-q_heat), "ymax": Robin(hf, Tinf)})
        T = solid_mesh.topology()
        o = T["owner"][top_faces]
        fc = T["centre"][top_faces]
        dn = fc[:, 1] - solid_mesh.centroids()[o][:, 1]
        # face temperature from the series resistance of the half solid cell and the half fluid cell
        Tw = (k_s / dn * phi[o] + hf * Tinf(fc)) / (k_s / dn + hf)
        return np.interp(xs, T_face_x, Tw)

    def coupled(Tw: np.ndarray) -> np.ndarray:
        return solid_fn(fluid(Tw))

    cp = PartitionedCoupler(lambda Tw: Tw, coupled, method="aitken", tol=1e-4, max_iter=80)
    Tw = cp.solve(np.ones(nx))
    T_near = fluid(Tw)
    q_out = hf * (Tw - T_near)
    return {
        "interface_T_max": float(Tw.max()),
        "iterations": len(cp.history),
        "energy_balance": float(abs(q_out.sum() * ns.hx - q_heat * Lx) / (q_heat * Lx)),
    }


def self_check() -> dict:
    # algebraic coupled system with known fixed point: fluid load = 10 - 2 d, solid d = load / k
    k = 0.8
    cp = PartitionedCoupler(lambda d: 10 - 2 * d, lambda f: f / k, method="aitken", omega0=0.1)
    d = cp.solve(np.array([0.0]))
    cp2 = PartitionedCoupler(lambda d: 10 - 2 * d, lambda f: f / k, method="iqn-ils", omega0=0.1)
    d2 = cp2.solve(np.array([0.0]))
    exact = 10 / (k + 2)
    return {
        "aitken_error": float(abs(d[0] - exact)),
        "aitken_iters": len(cp.history),
        "iqn_error": float(abs(d2[0] - exact)),
        "iqn_iters": len(cp2.history),
    }
