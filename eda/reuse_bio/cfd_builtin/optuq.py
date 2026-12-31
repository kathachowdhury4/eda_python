"""Optimisation and uncertainty quantification (register item 13).

Optimisation (multi-parameter, constrained, around any solver callable):
  * ``optimize``: multi-start SLSQP / trust-constr with bounds, inequality and equality constraints, finite-difference
    or user gradients, result caching; ``surrogate_optimize``: Gaussian-process (sklearn) surrogate with expected
    improvement and constraint models for expensive CFD/FEA objectives; ``pareto``: weighted-sum / epsilon-constraint
    front for two objectives.
Uncertainty:
  * ``lhs`` (Latin hypercube), ``monte_carlo`` propagation with confidence intervals,
  * ``pce``: polynomial chaos (Legendre for uniform / Hermite for normal inputs) by least-squares regression, with
    mean, variance and Sobol indices from the coefficients,
  * ``sobol_saltelli``: first and total Sobol indices by the Saltelli/Jansen estimators.
"""

from __future__ import annotations

import itertools
import math
from collections.abc import Callable
from dataclasses import dataclass, field

import numpy as np
from numpy.polynomial import hermite_e, legendre
from scipy.optimize import minimize
from scipy.stats import norm, qmc


@dataclass
class Problem:
    f: Callable[[np.ndarray], float]
    bounds: list[tuple[float, float]]
    ineq: list[Callable[[np.ndarray], float]] = field(default_factory=list)  # g(x) >= 0
    eq: list[Callable[[np.ndarray], float]] = field(default_factory=list)  # h(x) = 0
    cache: dict = field(default_factory=dict)

    def F(self: Problem, x: np.ndarray) -> float:
        k = tuple(np.round(x, 12))
        if k not in self.cache:
            self.cache[k] = float(self.f(np.asarray(x)))
        return self.cache[k]


def optimize(p: Problem, n_starts: int = 8, seed: int = 0, method: str = "SLSQP") -> dict:
    lo, hi = np.array(p.bounds).T
    starts = qmc.scale(qmc.LatinHypercube(d=len(lo), seed=seed).random(n_starts), lo, hi)
    cons = [{"type": "ineq", "fun": g} for g in p.ineq] + [{"type": "eq", "fun": h} for h in p.eq]
    best = None
    runs = []
    for x0 in starts:
        r = minimize(p.F, x0, method=method, bounds=p.bounds, constraints=cons, options={"maxiter": 300})
        feas = all(g(r.x) >= -1e-6 for g in p.ineq) and all(abs(h(r.x)) <= 1e-6 for h in p.eq)
        runs.append({"x": r.x.tolist(), "f": float(r.fun), "feasible": feas, "success": bool(r.success)})
        if feas and (best is None or r.fun < best.fun):
            best = r
    if best is None:
        return {"x": None, "f": None, "runs": runs, "evaluations": len(p.cache), "status": "NO_FEASIBLE_POINT"}
    return {"x": best.x.tolist(), "f": float(best.fun), "runs": runs, "evaluations": len(p.cache), "status": "OK"}


def surrogate_optimize(p: Problem, n_init: int = 10, n_iter: int = 20, seed: int = 0) -> dict:
    """Efficient global optimisation (GP + expected improvement x probability of feasibility)."""
    from sklearn.gaussian_process import GaussianProcessRegressor
    from sklearn.gaussian_process.kernels import ConstantKernel, Matern, WhiteKernel

    lo, hi = np.array(p.bounds).T
    d = len(lo)
    X = qmc.scale(qmc.LatinHypercube(d=d, seed=seed).random(n_init), lo, hi)
    y = np.array([p.F(x) for x in X])
    G = np.array([[g(x) for g in p.ineq] for x in X]) if p.ineq else np.zeros((len(X), 0))
    rng = np.random.default_rng(seed)
    kern = ConstantKernel() * Matern(length_scale=np.ones(d), nu=2.5) + WhiteKernel(1e-6)
    for _ in range(n_iter):
        Xs = (X - lo) / (hi - lo)
        gp = GaussianProcessRegressor(kern, normalize_y=True, n_restarts_optimizer=2, random_state=0).fit(Xs, y)
        gps = [
            GaussianProcessRegressor(kern, normalize_y=True, random_state=0).fit(Xs, G[:, j]) for j in range(G.shape[1])
        ]
        feas = np.all(G >= 0, axis=1) if G.shape[1] else np.ones(len(y), bool)
        fbest = y[feas].min() if feas.any() else y.min()
        cand = rng.random((4000, d))
        mu, sd = gp.predict(cand, return_std=True)
        z = (fbest - mu) / np.maximum(sd, 1e-12)
        ei = (fbest - mu) * norm.cdf(z) + sd * norm.pdf(z)
        for g in gps:
            m, s = g.predict(cand, return_std=True)
            ei *= norm.cdf(m / np.maximum(s, 1e-12))
        xn = lo + cand[np.argmax(ei)] * (hi - lo)
        X = np.vstack([X, xn])
        y = np.append(y, p.F(xn))
        if p.ineq:
            G = np.vstack([G, [g(xn) for g in p.ineq]])
    feas = np.all(G >= 0, axis=1) if G.shape[1] else np.ones(len(y), bool)
    i = np.argmin(np.where(feas, y, np.inf))
    return {"x": X[i].tolist(), "f": float(y[i]), "evaluations": len(y), "feasible": bool(feas[i])}


def pareto(
    f1: Callable[[np.ndarray], float],
    f2: Callable[[np.ndarray], float],
    bounds: list[tuple[float, float]],
    n: int = 11,
    ineq: list | None = None,
) -> list[dict]:
    """Epsilon-constraint Pareto front: minimise f1 subject to f2 <= eps over a sweep of eps."""
    a = optimize(Problem(f1, bounds, ineq or []))
    b = optimize(Problem(f2, bounds, ineq or []))
    lo_e, hi_e = f2(np.array(b["x"])), f2(np.array(a["x"]))
    front = []
    for eps in np.linspace(lo_e, hi_e, n):
        r = optimize(Problem(f1, bounds, (ineq or []) + [lambda x, e=eps: e - f2(x)]), n_starts=4)
        if r["x"] is not None:
            front.append({"x": r["x"], "f1": r["f"], "f2": float(f2(np.array(r["x"])))})
    return front


# ---- UQ --------------------------------------------------------------------------------------------------------------
def lhs(n: int, dists: list[tuple[str, float, float]], seed: int = 0) -> np.ndarray:
    """Samples for ('uniform', lo, hi) / ('normal', mean, sd) / ('lognormal', mu, sigma) inputs."""
    u = qmc.LatinHypercube(d=len(dists), seed=seed).random(n)
    out = np.empty_like(u)
    for j, (kind, a, b) in enumerate(dists):
        if kind == "uniform":
            out[:, j] = a + (b - a) * u[:, j]
        elif kind == "normal":
            out[:, j] = norm.ppf(u[:, j], a, b)
        else:
            out[:, j] = np.exp(norm.ppf(u[:, j], a, b))
    return out


def monte_carlo(f: Callable[[np.ndarray], float], dists: list, n: int = 1000, seed: int = 0) -> dict:
    X = lhs(n, dists, seed)
    y = np.array([f(x) for x in X])
    se = y.std(ddof=1) / math.sqrt(n)
    return {
        "mean": float(y.mean()),
        "std": float(y.std(ddof=1)),
        "ci95_mean": (float(y.mean() - 1.96 * se), float(y.mean() + 1.96 * se)),
        "p05": float(np.percentile(y, 5)),
        "p95": float(np.percentile(y, 95)),
        "samples": y,
    }


def _basis(xi: np.ndarray, kind: str, deg: int) -> np.ndarray:
    if kind == "uniform":  # orthonormal Legendre on [-1, 1]
        return np.array([legendre.legval(xi, [0] * k + [1]) * math.sqrt(2 * k + 1) for k in range(deg + 1)])
    return np.array([hermite_e.hermeval(xi, [0] * k + [1]) / math.sqrt(math.factorial(k)) for k in range(deg + 1)])


def pce(
    f: Callable[[np.ndarray], float],
    dists: list[tuple[str, float, float]],
    degree: int = 3,
    n: int | None = None,
    seed: int = 0,
) -> dict:
    d = len(dists)
    idx = [m for m in itertools.product(range(degree + 1), repeat=d) if sum(m) <= degree]
    n = n or 3 * len(idx)
    X = lhs(n, dists, seed)
    xi = np.empty_like(X)
    for j, (kind, a, b) in enumerate(dists):
        xi[:, j] = (
            (2 * (X[:, j] - a) / (b - a) - 1)
            if kind == "uniform"
            else (X[:, j] - a) / b
            if kind == "normal"
            else (np.log(X[:, j]) - a) / b
        )
    kinds = ["uniform" if k == "uniform" else "normal" for k, _, _ in dists]
    B = [_basis(xi[:, j], kinds[j], degree) for j in range(d)]
    Psi = np.array([np.prod([B[j][m[j]] for j in range(d)], axis=0) for m in idx]).T
    y = np.array([f(x) for x in X])
    c, *_ = np.linalg.lstsq(Psi, y, rcond=None)
    var = float((c[1:] ** 2).sum())
    S1, ST = [], []
    for j in range(d):
        only = [i for i, m in enumerate(idx) if m[j] > 0 and sum(m) == m[j]]
        anyj = [i for i, m in enumerate(idx) if m[j] > 0]
        S1.append(float((c[only] ** 2).sum() / var) if var > 0 else 0.0)
        ST.append(float((c[anyj] ** 2).sum() / var) if var > 0 else 0.0)
    loo = float(np.sqrt(np.mean((y - Psi @ c) ** 2)) / max(y.std(), 1e-300))
    return {
        "mean": float(c[0]),
        "std": math.sqrt(var),
        "sobol_first": S1,
        "sobol_total": ST,
        "fit_rel_rmse": loo,
        "terms": len(idx),
        "evaluations": n,
    }


def sobol_saltelli(f: Callable[[np.ndarray], float], dists: list, n: int = 2048, seed: int = 0) -> dict:
    d = len(dists)
    AB = lhs(2 * n, dists, seed)
    A, B = AB[:n], AB[n:]
    fA = np.array([f(x) for x in A])
    fB = np.array([f(x) for x in B])
    var = np.var(np.r_[fA, fB])
    S1, ST = [], []
    for j in range(d):
        ABj = A.copy()
        ABj[:, j] = B[:, j]
        fABj = np.array([f(x) for x in ABj])
        S1.append(float(np.mean(fB * (fABj - fA)) / var))
        ST.append(float(0.5 * np.mean((fA - fABj) ** 2) / var))
    return {"sobol_first": S1, "sobol_total": ST, "evaluations": n * (d + 2)}


def self_check() -> dict:
    # constrained Rosenbrock-like: min (1-x)^2 + 100 (y - x^2)^2 s.t. x^2 + y^2 <= 2 -> optimum (1, 1)
    p = Problem(
        lambda x: (1 - x[0]) ** 2 + 100 * (x[1] - x[0] ** 2) ** 2,
        [(-1.5, 1.5), (-0.5, 2.5)],
        ineq=[lambda x: 2 - x[0] ** 2 - x[1] ** 2],
    )
    r = optimize(p)
    s = surrogate_optimize(Problem(lambda x: (x[0] - 0.3) ** 2 + (x[1] + 0.2) ** 2, [(-1, 1), (-1, 1)]), n_iter=12)
    # Ishigami function: analytic S1 = (0.314, 0.442, 0), ST3 = 0.244
    ish = lambda x: np.sin(x[0]) + 7 * np.sin(x[1]) ** 2 + 0.1 * x[2] ** 4 * np.sin(x[0])  # noqa: E731
    dists = [("uniform", -np.pi, np.pi)] * 3
    pc = pce(ish, dists, degree=9, n=1200)
    return {
        "opt_x": r["x"],
        "opt_error": float(np.linalg.norm(np.array(r["x"]) - 1)),
        "ego_x": s["x"],
        "pce_S1": [round(v, 3) for v in pc["sobol_first"]],
        "pce_ST3": round(pc["sobol_total"][2], 3),
        "ishigami_ref_S1": [0.314, 0.442, 0.0],
    }
