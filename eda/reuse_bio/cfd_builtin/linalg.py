"""Sparse linear and nonlinear solvers (register item 1).

* ``SmoothedAggregationAMG``: algebraic multigrid (strength-of-connection aggregation, Jacobi-smoothed prolongation,
  Galerkin coarse operators, damped-Jacobi / Gauss-Seidel smoothing). Used as a V-cycle preconditioner for CG/GMRES.
  Works on any sparse SPD-like matrix: unstructured FV, FEA stiffness, pressure Poisson.
* ``solve``: robust Krylov chain - CG(AMG) for symmetric systems, GMRES/BiCGSTAB with AMG or ILU otherwise, falling
  back to a sparse direct solve; every attempt is reported in ``SolveInfo``.
* ``newton_krylov``: Newton's method with a sparse Jacobian (analytic or finite-difference coloured), backtracking
  line search and a Picard fallback; ``picard`` for fixed-point problems with Aitken acceleration.
"""

from __future__ import annotations

from collections.abc import Callable
from dataclasses import dataclass, field

import numpy as np
import scipy.sparse as sps
import scipy.sparse.linalg as spl

from eda.reuse_bio.cfd_core.errors import ConvergenceError


@dataclass
class SolveInfo:
    method: str = ""
    iterations: int = 0
    residual: float = float("nan")
    attempts: list[str] = field(default_factory=list)


# ---- algebraic multigrid -------------------------------------------------------------------------------------------
def _strength(A: sps.csr_matrix, theta: float) -> sps.csr_matrix:
    A = A.tocsr()
    d = np.abs(A.diagonal())
    d[d == 0] = 1.0
    C = A.tocoo()
    off = C.row != C.col
    r, c, v = C.row[off], C.col[off], np.abs(C.data[off])
    keep = v >= theta * np.sqrt(d[r] * d[c])
    n = A.shape[0]
    return sps.csr_matrix((np.ones(keep.sum()), (r[keep], c[keep])), shape=(n, n))


def _aggregate(S: sps.csr_matrix) -> np.ndarray:
    """Greedy standard aggregation: seed + strong neighbours, then attach leftovers."""
    n = S.shape[0]
    agg = -np.ones(n, dtype=int)
    k = 0
    indptr, idx = S.indptr, S.indices
    for i in range(n):
        if agg[i] >= 0:
            continue
        nb = idx[indptr[i] : indptr[i + 1]]
        if np.all(agg[nb] < 0):
            agg[i] = k
            agg[nb] = k
            k += 1
    for i in np.where(agg < 0)[0]:
        nb = idx[indptr[i] : indptr[i + 1]]
        nb = nb[agg[nb] >= 0]
        if len(nb):
            agg[i] = agg[nb[0]]
        else:
            agg[i] = k
            k += 1
    return agg


class SmoothedAggregationAMG:
    def __init__(
        self: SmoothedAggregationAMG,
        A: sps.spmatrix,
        theta: float = 0.08,
        max_levels: int = 12,
        coarse_size: int = 400,
        omega: float = 4.0 / 3.0,
    ) -> None:
        A = sps.csr_matrix(A)
        self.levels: list[dict] = []
        while A.shape[0] > coarse_size and len(self.levels) < max_levels - 1:
            D = A.diagonal().copy()
            D[D == 0] = 1.0
            Dinv = 1.0 / D
            agg = _aggregate(_strength(A, theta))
            nc = agg.max() + 1
            if nc >= A.shape[0] * 0.9:
                break
            T = sps.csr_matrix((np.ones(A.shape[0]), (np.arange(A.shape[0]), agg)), shape=(A.shape[0], nc))
            rho = _spectral_radius(sps.diags(Dinv) @ A)
            P = (T - (omega / rho) * (sps.diags(Dinv) @ (A @ T))).tocsr()
            R = P.T.tocsr()
            self.levels.append({"A": A, "P": P, "R": R, "Dinv": Dinv, "rho": rho})
            A = (R @ A @ P).tocsr()
        self.coarse = spl.splu(sps.csc_matrix(A) + sps.eye(A.shape[0]) * 1e-14 * abs(A).max())
        self.coarse_A = A

    def _smooth(self: SmoothedAggregationAMG, lv: dict, x: np.ndarray, b: np.ndarray, sweeps: int = 2) -> np.ndarray:
        w = 0.6 / max(lv["rho"], 1e-12) * 2  # damped Jacobi tuned by the spectral radius of D^-1 A
        w = min(w, 0.8)
        for _ in range(sweeps):
            x = x + w * lv["Dinv"] * (b - lv["A"] @ x)
        return x

    def vcycle(self: SmoothedAggregationAMG, b: np.ndarray, lvl: int = 0) -> np.ndarray:
        if lvl == len(self.levels):
            return self.coarse.solve(b)
        lv = self.levels[lvl]
        x = self._smooth(lv, np.zeros_like(b), b)
        x = x + lv["P"] @ self.vcycle(lv["R"] @ (b - lv["A"] @ x), lvl + 1)
        return self._smooth(lv, x, b)

    def aslinearoperator(self: SmoothedAggregationAMG) -> spl.LinearOperator:
        n = self.levels[0]["A"].shape[0] if self.levels else self.coarse_A.shape[0]
        return spl.LinearOperator((n, n), matvec=self.vcycle, dtype=float)

    @property
    def complexity(self: SmoothedAggregationAMG) -> float:
        nnz0 = self.levels[0]["A"].nnz if self.levels else self.coarse_A.nnz
        return (sum(lv["A"].nnz for lv in self.levels) + self.coarse_A.nnz) / nnz0


def _spectral_radius(M: sps.spmatrix, iters: int = 15) -> float:
    rng = np.random.default_rng(0)
    x = rng.random(M.shape[0])
    lam = 1.0
    for _ in range(iters):
        y = M @ x
        lam = np.linalg.norm(y) / max(np.linalg.norm(x), 1e-300)
        x = y / max(np.linalg.norm(y), 1e-300)
    return float(lam)


# ---- robust linear solve ---------------------------------------------------------------------------------------------
def solve(
    A: sps.spmatrix,
    b: np.ndarray,
    symmetric: bool | None = None,
    tol: float = 1e-10,
    maxiter: int = 500,
    x0: np.ndarray | None = None,
    precond: str = "auto",
) -> tuple[np.ndarray, SolveInfo]:
    """Krylov + preconditioner chain with direct fallback. Returns (x, info)."""
    A = sps.csr_matrix(A)
    info = SolveInfo()
    if symmetric is None:
        symmetric = abs(A - A.T).max() <= 1e-12 * abs(A).max() if A.shape[0] < 2_000_000 else False
    bn = max(np.linalg.norm(b), 1e-300)
    M = None
    if precond in ("auto", "amg") and A.shape[0] > 2000:
        try:
            M = SmoothedAggregationAMG(A).aslinearoperator()
            info.attempts.append("amg_setup")
        except (RuntimeError, ValueError, MemoryError) as e:
            info.attempts.append(f"amg_failed:{type(e).__name__}")
    if M is None and precond in ("auto", "ilu"):
        try:
            ilu = spl.spilu(sps.csc_matrix(A), drop_tol=1e-5, fill_factor=20)
            M = spl.LinearOperator(A.shape, ilu.solve)
            info.attempts.append("ilu_setup")
        except (RuntimeError, ValueError, MemoryError) as e:
            info.attempts.append(f"ilu_failed:{type(e).__name__}")
    count = [0]

    def cb(_: object) -> None:
        count[0] += 1

    methods = [("cg", spl.cg)] if symmetric else []
    methods += [("gmres", lambda A_, b_, **k: spl.gmres(A_, b_, restart=60, **k)), ("bicgstab", spl.bicgstab)]
    for name, fn in methods:
        count[0] = 0
        try:
            x, flag = fn(A, b, x0=x0, rtol=tol, atol=0.0, maxiter=maxiter, M=M, callback=cb)
        except (ValueError, ArithmeticError) as e:
            info.attempts.append(f"{name}_error:{type(e).__name__}")
            continue
        res = np.linalg.norm(b - A @ x) / bn
        info.attempts.append(f"{name}:{flag}:{res:.1e}")
        if flag == 0 and np.isfinite(res) and res < max(10 * tol, 1e-8):
            info.method, info.iterations, info.residual = (
                name + ("+amg" if "amg_setup" in info.attempts else "+ilu" if "ilu_setup" in info.attempts else ""),
                count[0],
                res,
            )
            return x, info
    x = spl.spsolve(sps.csc_matrix(A), b)
    info.method, info.residual = "direct", float(np.linalg.norm(b - A @ x) / bn)
    info.attempts.append("direct")
    if not np.isfinite(info.residual):
        raise ConvergenceError("linear solve failed in every method", context={"attempts": info.attempts})
    return x, info


# ---- nonlinear --------------------------------------------------------------------------------------------------------
def fd_jacobian(
    F: Callable[[np.ndarray], np.ndarray], x: np.ndarray, pattern: sps.spmatrix | None = None, eps: float = 1e-7
) -> sps.csr_matrix:
    """Finite-difference Jacobian; with a sparsity pattern columns are grouped by greedy colouring (CPR)."""
    n = len(x)
    f0 = F(x)
    if pattern is None:
        J = np.zeros((len(f0), n))
        for j in range(n):
            dx = eps * max(1.0, abs(x[j]))
            xp = x.copy()
            xp[j] += dx
            J[:, j] = (F(xp) - f0) / dx
        return sps.csr_matrix(J)
    P = sps.csc_matrix(pattern)
    G = (P.T @ P).tocsr()
    color = -np.ones(n, dtype=int)
    for j in range(n):
        used = set(color[G.indices[G.indptr[j] : G.indptr[j + 1]]])
        c = 0
        while c in used:
            c += 1
        color[j] = c
    rows, cols, vals = [], [], []
    for c in range(color.max() + 1):
        cj = np.where(color == c)[0]
        d = np.zeros(n)
        d[cj] = eps * np.maximum(1.0, np.abs(x[cj]))
        df = F(x + d) - f0
        for j in cj:
            r = P.indices[P.indptr[j] : P.indptr[j + 1]]
            rows += list(r)
            cols += [j] * len(r)
            vals += list(df[r] / d[j])
    return sps.csr_matrix((vals, (rows, cols)), shape=(len(f0), n))


def newton_krylov(
    F: Callable[[np.ndarray], np.ndarray],
    x0: np.ndarray,
    J: Callable[[np.ndarray], sps.spmatrix] | None = None,
    pattern: sps.spmatrix | None = None,
    tol: float = 1e-9,
    maxiter: int = 50,
    log: Callable[[str], None] | None = None,
) -> tuple[np.ndarray, dict]:
    """Damped Newton with Armijo backtracking. Raises ConvergenceError if the residual does not drop below tol."""
    x = np.asarray(x0, float).copy()
    f = F(x)
    hist = [float(np.linalg.norm(f))]
    for it in range(maxiter):
        if hist[-1] < tol:
            return x, {"iterations": it, "residuals": hist}
        Jm = J(x) if J is not None else fd_jacobian(F, x, pattern)
        dx, _ = solve(Jm, -f, symmetric=False, tol=1e-12)
        lam = 1.0
        while lam > 1e-4:
            xn = x + lam * dx
            fn = F(xn)
            if np.all(np.isfinite(fn)) and np.linalg.norm(fn) <= (1 - 1e-4 * lam) * hist[-1]:
                break
            lam *= 0.5
        x, f = xn, fn
        hist.append(float(np.linalg.norm(f)))
        if log:
            log(f"newton {it}: |F| = {hist[-1]:.3e} (step {lam:g})")
    if hist[-1] < tol:
        return x, {"iterations": maxiter, "residuals": hist}
    raise ConvergenceError("Newton did not converge", context={"residual": hist[-1], "iterations": maxiter})


def picard(
    G: Callable[[np.ndarray], np.ndarray], x0: np.ndarray, tol: float = 1e-8, maxiter: int = 500, aitken: bool = True
) -> tuple[np.ndarray, dict]:
    """Fixed point x = G(x) with Aitken dynamic relaxation (also used for partitioned FSI)."""
    x = np.asarray(x0, float).copy()
    w, r_old = 0.5, None
    for it in range(maxiter):
        r = G(x) - x
        nr = np.linalg.norm(r)
        if nr < tol * max(1.0, np.linalg.norm(x)):
            return x, {"iterations": it, "relaxation": w}
        if aitken and r_old is not None:
            dr = r - r_old
            w = -w * float(r_old @ dr) / max(float(dr @ dr), 1e-300)
            w = float(np.clip(w, 1e-3, 1.5))
        x = x + w * r
        r_old = r
    raise ConvergenceError("fixed-point iteration did not converge", context={"residual": float(nr)})


def poisson_matrix(nx: int, ny: int, nz: int = 1, h: tuple[float, float, float] = (1.0, 1.0, 1.0)) -> sps.csr_matrix:
    """Dirichlet Laplacian (-Δ) on a structured grid - test and benchmark operator."""

    def d1(n: int, hh: float) -> sps.spmatrix:
        return sps.diags([-np.ones(n - 1), 2 * np.ones(n), -np.ones(n - 1)], [-1, 0, 1]) / hh**2

    Ix, Iy, Iz = sps.eye(nx), sps.eye(ny), sps.eye(nz)
    A = sps.kron(sps.kron(Iz, Iy), d1(nx, h[0])) + sps.kron(sps.kron(Iz, d1(ny, h[1])), Ix)
    if nz > 1:
        A = A + sps.kron(sps.kron(d1(nz, h[2]), Iy), Ix)
    return A.tocsr()


def self_check() -> dict:
    A = poisson_matrix(60, 60, 1, (1 / 61, 1 / 61, 1))
    b = np.ones(A.shape[0])
    amg = SmoothedAggregationAMG(A)
    x, it = spl.cg(A, b, rtol=1e-10, M=amg.aslinearoperator())
    x_ref = spl.spsolve(A.tocsc(), b)
    plain = [0]
    spl.cg(A, b, rtol=1e-10, callback=lambda _: plain.__setitem__(0, plain[0] + 1))
    pre = [0]
    spl.cg(A, b, rtol=1e-10, M=amg.aslinearoperator(), callback=lambda _: pre.__setitem__(0, pre[0] + 1))
    xn, info = newton_krylov(lambda z: z**3 + z - np.array([2.0, 10.0]), np.zeros(2))
    return {
        "amg_cg_matches_direct": float(np.abs(x - x_ref).max() / np.abs(x_ref).max()),
        "amg_iterations_vs_plain_cg": (pre[0], plain[0]),
        "amg_levels": len(amg.levels),
        "newton_root_error": float(np.abs(xn - np.array([1.0, 2.0])).max()),
        "newton_iters": info["iterations"],
    }
