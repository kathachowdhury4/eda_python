"""Equation solvers for the flow package: conjugate gradients with a diagonal or a multigrid helper, and BiCGStab.

The multigrid helper joins 3 x 3 x 3 neighbouring cells into one coarse cell and smooths the joining pattern once
(smoothed aggregation: Vanek, Mandel and Brezina, Computing 56 (1996)); the number of steps then hardly grows with the
mesh.
"""

from __future__ import annotations

import numpy as np
import scipy.sparse as sp
from scipy.linalg import cho_factor, cho_solve

from .errors import DivergedError


class Diagonal:
    def __init__(self: Diagonal, a: sp.csr_matrix) -> None:
        self.inv = 1.0 / a.diagonal()

    def __call__(self: Diagonal, r: np.ndarray) -> np.ndarray:
        return self.inv * r


class Multigrid:
    """One symmetric V-cycle, used as the helper of the conjugate gradient method."""

    def __init__(self: Multigrid, a: sp.csr_matrix, ijk: np.ndarray, coarsest: int = 700) -> None:
        self.levels: list[tuple] = []
        while a.shape[0] > coarsest and len(self.levels) < 8:
            d = a.diagonal()
            box = ijk // 3
            key = (box[:, 0] * (box[:, 1].max() + 1) + box[:, 1]) * (box[:, 2].max() + 1) + box[:, 2]
            _, first, agg = np.unique(key, return_index=True, return_inverse=True)
            n, nc = a.shape[0], len(first)
            if nc > 0.8 * n:
                break
            t = sp.csr_matrix((np.ones(n), (np.arange(n), agg.ravel())), shape=(n, nc))
            da = sp.diags(1.0 / d) @ a
            rho = _largest(da)
            p = (t - (4 / (3 * rho)) * (da @ t)).tocsr()
            r = p.T.tocsr()
            self.levels.append((a, (4 / (3 * rho)) / d, p, r))
            a, ijk = (r @ a @ p).tocsr(), box[first]
        full = a.toarray()
        full[np.diag_indices(len(full))] *= 1 + 1e-12
        self.last = cho_factor(0.5 * (full + full.T))

    def __call__(self: Multigrid, r: np.ndarray) -> np.ndarray:
        return self._cycle(0, r)

    def _cycle(self: Multigrid, k: int, b: np.ndarray) -> np.ndarray:
        if k == len(self.levels):
            return cho_solve(self.last, b, check_finite=False)
        a, w, p, r = self.levels[k]
        x = w * b
        x += w * (b - a @ x)
        x += p @ self._cycle(k + 1, r @ (b - a @ x))
        x += w * (b - a @ x)
        x += w * (b - a @ x)
        return x


def _largest(m: sp.csr_matrix, steps: int = 12) -> float:
    x = np.random.default_rng(1).random(m.shape[0])
    v = 1.0
    for _ in range(steps):
        x = m @ x
        v = float(np.linalg.norm(x))
        x /= max(v, 1e-300)
    return 1.1 * v


def cg(a: sp.csr_matrix, b: np.ndarray, x: np.ndarray, helper: object, tol: float, most: int = 400) -> tuple:
    """Conjugate gradients until the residual is below tol (absolute, root mean square). Returns (x, steps)."""
    r = b - a @ x
    limit = tol * np.sqrt(len(b))
    if np.linalg.norm(r) <= limit:
        return x, 0
    z = helper(r)  # type: ignore[operator]
    p, rz = z.copy(), float(r @ z)
    for k in range(1, most + 1):
        q = a @ p
        pq = float(p @ q)
        if not np.isfinite(pq):
            raise DivergedError("the solution became infinite; use more cells or a smaller time step")
        if pq <= 0:
            return x, k
        s = rz / pq
        x = x + s * p
        r = r - s * q
        if np.linalg.norm(r) <= limit:
            return x, k
        z = helper(r)  # type: ignore[operator]
        new = float(r @ z)
        p = z + (new / rz) * p
        rz = new
    return x, most


def bicgstab(a: sp.csr_matrix, b: np.ndarray, x: np.ndarray, helper: object, tol: float, most: int = 300) -> tuple:
    """BiCGStab for transport equations (van der Vorst, SIAM J. Sci. Stat. Comput. 13 (1992))."""
    r = b - a @ x
    limit = tol * np.sqrt(len(b))
    if np.linalg.norm(r) <= limit:
        return x, 0
    r0, rho, alpha, w = r.copy(), 1.0, 1.0, 1.0
    v = p = np.zeros_like(b)
    for k in range(1, most + 1):
        new = float(r0 @ r)
        if new == 0 or w == 0:
            break
        beta = (new / rho) * (alpha / w)
        rho = new
        p = r + beta * (p - w * v)
        y = helper(p)  # type: ignore[operator]
        v = a @ y
        alpha = rho / float(r0 @ v)
        s = r - alpha * v
        z = helper(s)  # type: ignore[operator]
        t = a @ z
        w = float(t @ s) / max(float(t @ t), 1e-300)
        x = x + alpha * y + w * z
        r = s - w * t
        res = np.linalg.norm(r)
        if not np.isfinite(res):
            raise DivergedError("a transport equation became infinite; use more cells or a smaller time step")
        if res <= limit:
            return x, k
    return x, most
