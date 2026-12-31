"""Operations-research method library (14 methods) used by the selector layer and the upgraded layer.

All solvers are standard (SciPy linprog/milp/SLSQP, linear_sum_assignment, NetworkX); every function is
deterministic for a given seed and returns plain dictionaries."""

from __future__ import annotations
from typing import Any as _EDAAny

import math

from scipy.sparse.csgraph import connected_components, maximum_flow
from scipy.sparse import csr_matrix
import numpy as np
from scipy.optimize import Bounds, LinearConstraint, linear_sum_assignment, linprog, milp, minimize

METHODS = (
    "lpp",
    "nlpp",
    "goal_programming",
    "integer_programming",
    "dynamic_programming",
    "markov",
    "monte_carlo",
    "game",
    "queue",
    "assignment",
    "inventory",
    "graph_theory",
    "network",
    "topology",
)


# ------------------------------------------------------------------ LPP
def lpp_dea(X: np.ndarray, wmin: float = 0.02) -> np.ndarray:
    """Data-envelopment style favourable-weights efficiency (benefit criteria, CCR output model):
    for each alternative i maximise w.x_i s.t. w.x_j <= 1 for all j, w >= wmin."""
    n, m = X.shape
    eff = np.zeros(n)
    for i in range(n):
        r = linprog(-X[i], A_ub=X, b_ub=np.ones(n), bounds=[(wmin, None)] * m, method="highs")
        eff[i] = -r.fun if r.success else 0.0
    return eff


def lpp_l1_fit(J: np.ndarray, r0: np.ndarray, lb: np.ndarray, ub: np.ndarray) -> np.ndarray:
    """min sum |r0 + J dx| s.t. lb <= dx <= ub (linear programme with deviation variables)."""
    k, n = J.shape
    c = np.r_[np.zeros(n), np.ones(k)]
    A = np.block([[J, -np.eye(k)], [-J, -np.eye(k)]])
    b = np.r_[-r0, r0]
    r = linprog(c, A_ub=A, b_ub=b, bounds=list(zip(lb, ub)) + [(0, None)] * k, method="highs")
    return r.x[:n] if r.success else np.zeros(n)


# ------------------------------------------------------------------ NLPP
def nlpp_utility(X: np.ndarray, w0: np.ndarray, radius: float = 0.15, risk: float = 0.5) -> np.ndarray:
    """Per alternative: max_w  w.x - risk * Var_w(x) over weights in the simplex within `radius` of w0 (SLSQP)."""
    n, m = X.shape
    out = np.zeros(n)
    for i in range(n):
        x = X[i]
        f = lambda w: -(w @ x - risk * (w @ (x - w @ x) ** 2))  # noqa: B023 -- closure is consumed within this iteration (reviewed)
        cons = [
            {"type": "eq", "fun": lambda w: w.sum() - 1},
            {"type": "ineq", "fun": lambda w: radius**2 - np.sum((w - w0) ** 2)},
        ]
        r = minimize(f, w0, bounds=[(0, 1)] * m, constraints=cons, method="SLSQP")
        out[i] = -r.fun if r.success else -f(w0)
    return out


def nlpp_minimize(fun: _EDAAny, x0: _EDAAny, bounds: _EDAAny, maxiter: int=40) -> tuple[_EDAAny, ...]:
    r = minimize(fun, x0, bounds=bounds, method="SLSQP", options={"maxiter": maxiter, "ftol": 1e-8})
    return r.x, r


# ------------------------------------------------------------------ goal programming
def goal_programming(X: np.ndarray, goals: np.ndarray, priorities: list[list[int]]) -> np.ndarray:
    """Pre-emptive goal programming scoring: for each alternative, the underachievement of each priority
    level is minimised in turn by LP (deviation variables d-, d+); returns lexicographic penalty vectors
    flattened to a score (lower penalty = better)."""
    n, m = X.shape
    pen = np.zeros((n, len(priorities)))
    for i in range(n):
        fixed = []
        for p, idx in enumerate(priorities):
            # variables: d_minus (m), d_plus (m); x_j + d-_j - d+_j = g_j
            c = np.zeros(2 * m)
            c[idx] = 1.0
            A_eq = np.hstack([np.eye(m), -np.eye(m)])
            b_eq = goals - X[i]
            A_ub, b_ub = [], []
            for pidx, val in fixed:
                row = np.zeros(2 * m)
                row[pidx] = 1.0
                A_ub.append(row)
                b_ub.append(val + 1e-9)
            r = linprog(
                c,
                A_eq=A_eq,
                b_eq=b_eq,
                A_ub=np.array(A_ub) if A_ub else None,
                b_ub=np.array(b_ub) if b_ub else None,
                bounds=[(0, None)] * (2 * m),
                method="highs",
            )
            pen[i, p] = r.fun if r.success else 1e9
            fixed.append((idx, pen[i, p]))
    w = np.array([1000.0 ** (len(priorities) - 1 - p) for p in range(len(priorities))])
    return -(pen @ w)


def goal_programming_fit(J: _EDAAny, r0: _EDAAny, lb: _EDAAny, ub: _EDAAny, tol: float=1.0) -> _EDAAny:
    """Two priority levels on a linearised model: P1 bring every residual within tolerance (|r| <= tol),
    P2 minimise total absolute residual. Returns dx."""
    k, n = J.shape
    # variables dx (n), e (k) excess over tol, a (k) abs residual
    c1 = np.r_[np.zeros(n), np.ones(k), np.zeros(k)]
    A = np.block(
        [
            [J, -np.eye(k), np.zeros((k, k))],
            [-J, -np.eye(k), np.zeros((k, k))],
            [J, np.zeros((k, k)), -np.eye(k)],
            [-J, np.zeros((k, k)), -np.eye(k)],
        ]
    )
    b = np.r_[tol - r0, tol + r0, -r0, r0]
    bnds = list(zip(lb, ub)) + [(0, None)] * (2 * k)
    r1 = linprog(c1, A_ub=A, b_ub=b, bounds=bnds, method="highs")
    if not r1.success:
        return np.zeros(n)
    c2 = np.r_[np.zeros(n), np.zeros(k), np.ones(k)]
    A2 = np.vstack([A, c1])
    b2 = np.r_[b, r1.fun + 1e-9]
    r2 = linprog(c2, A_ub=A2, b_ub=b2, bounds=bnds, method="highs")
    return (r2.x if r2.success else r1.x)[:n]


# ------------------------------------------------------------------ integer programming
def ip_select(
    score: np.ndarray,
    k: int,
    cost: np.ndarray | None = None,
    budget: float | None = None,
    cover: np.ndarray | None = None,
    groups: np.ndarray | None = None,
    max_per_group: int = 1,
) -> tuple[_EDAAny, ...]:
    """MILP: choose k alternatives maximising total score s.t. budget, coverage (cover[j, i]=1 if i covers
    requirement j; each requirement covered at least once when feasible) and diversity (max per group)."""
    n = len(score)
    rows, lo, hi = [np.ones(n)], [k], [k]
    if cost is not None and budget is not None:
        rows.append(cost)
        lo.append(-np.inf)
        hi.append(budget)
    if cover is not None:
        for j in range(cover.shape[0]):
            if cover[j].any():
                rows.append(cover[j].astype(float))
                lo.append(1)
                hi.append(np.inf)
    if groups is not None:
        for g in np.unique(groups):
            rows.append((groups == g).astype(float))
            lo.append(-np.inf)
            hi.append(max_per_group)
    for _attempt in range(3):
        r = milp(
            -score, constraints=LinearConstraint(np.array(rows), lo, hi), integrality=np.ones(n), bounds=Bounds(0, 1)
        )
        if r.success:
            return np.round(r.x).astype(int), "optimal"
        rows, lo, hi = rows[: len(rows) - 1], lo[:-1], hi[:-1]  # relax the last constraint group
    order = np.argsort(-score)[:k]
    x = np.zeros(n, int)
    x[order] = 1
    return x, "relaxed-greedy"


def ip_subset(gain: np.ndarray, kmax: int, penalty: float = 0.02) -> _EDAAny:
    """Choose at most kmax items maximising sum(gain) - penalty * count (binary MILP)."""
    n = len(gain)
    if n == 0:
        return np.zeros(0, int)
    r = milp(
        -(gain - penalty),
        constraints=LinearConstraint(np.ones((1, n)), 0, kmax),
        integrality=np.ones(n),
        bounds=Bounds(0, 1),
    )
    return np.round(r.x).astype(int) if r.success else (gain > penalty).astype(int)


# ------------------------------------------------------------------ dynamic programming
def dp_sequential(
    score: np.ndarray,
    cost: np.ndarray,
    budget: float,
    k: int,
    groups: np.ndarray,
    same_group_penalty: float = 0.5,
    grid: int = 60,
) -> tuple[_EDAAny, ...]:
    """Sequential k-stage selection under a runtime budget with diminishing returns for repeated groups.
    Budget-dimension DP (knapsack with stage count); returns chosen indices and value."""
    n = len(score)
    unit = budget / grid if budget > 0 else 1.0
    c = np.minimum(np.ceil(cost / unit).astype(int), grid + 1)
    order = np.argsort(-score)[: min(n, 40)]
    # V[s][b] = best value with s picks using budget b; track picks (small n so we store sets)
    V = {(0, 0): (0.0, ())}
    for i in order:
        new = dict(V)
        for (s, b), (val, picks) in V.items():
            if s >= k or b + c[i] > grid:
                continue
            g = groups[i]
            mult = same_group_penalty ** sum(1 for p in picks if groups[p] == g)
            key = (s + 1, b + c[i])
            v = val + score[i] * mult
            if key not in new or new[key][0] < v:
                new[key] = (v, picks + (int(i),))
        V = new
    best = max((v for (s, b), v in V.items() if s == k), default=None, key=lambda t: t[0])
    if best is None:
        best = max(V.values(), key=lambda t: t[0])
    return list(best[1]), float(best[0])


def dp_budget(gains: dict, budget: int) -> _EDAAny:
    """Allocate integer budget units among activities with concave gains g_a(u) (list per activity)."""
    acts = list(gains)
    best = {0: (0.0, {})}
    for a in acts:
        nb = {}
        for used, (val, plan) in best.items():
            for u, g in enumerate(gains[a]):
                if used + u > budget:
                    break
                v = val + g
                if used + u not in nb or nb[used + u][0] < v:
                    nb[used + u] = (v, {**plan, a: u})
        best = nb
    return max(best.values(), key=lambda t: t[0])


# ------------------------------------------------------------------ Markov
def markov_pagerank(X: np.ndarray, w: np.ndarray, damping: float = 0.85) -> np.ndarray:
    """Pairwise-preference Markov chain: i -> j with weight max(0, score_j - score_i); stationary distribution."""
    s = X @ w
    n = len(s)
    P = np.maximum(0.0, s[None, :] - s[:, None])
    rs = P.sum(1, keepdims=True)
    P = np.where(rs > 0, P / np.where(rs > 0, rs, 1), 1.0 / n)
    P = damping * P + (1 - damping) / n
    pi = np.ones(n) / n
    for _ in range(500):
        nxt = pi @ P
        if np.abs(nxt - pi).sum() < 1e-12:
            break
        pi = nxt
    return pi


def markov_chain(T: np.ndarray) -> _EDAAny:
    """Stationary distribution of a row-stochastic matrix."""
    vals, vecs = np.linalg.eig(T.T)
    v = np.real(vecs[:, np.argmin(np.abs(vals - 1))])
    v = np.abs(v)
    return v / v.sum()


# ------------------------------------------------------------------ Monte Carlo
def monte_carlo_acceptability(X: np.ndarray, w0: np.ndarray, k: int = 3, n: int = 2000, conc: float = 30, seed: int=0) -> _EDAAny:
    rng = np.random.default_rng(seed)
    W = rng.dirichlet(np.maximum(w0, 1e-3) * conc, size=n)
    S = W @ X.T
    top = np.argsort(-S, axis=1)[:, :k]
    cnt = np.zeros(X.shape[0])
    for row in top:
        cnt[row] += 1
    return cnt / n


# ------------------------------------------------------------------ game theory
def zero_sum_game(A: np.ndarray) -> tuple[_EDAAny, ...]:
    """Row player maximises min over columns. Returns (row mixed strategy, game value)."""
    A = np.atleast_2d(np.asarray(A, float))
    m, n = A.shape
    shift = A.min() - 1.0
    B = A - shift
    r = linprog(np.ones(m), A_ub=-B.T, b_ub=-np.ones(n), bounds=[(0, None)] * m, method="highs")
    x = r.x / r.x.sum()
    return x, 1.0 / r.x.sum() + shift


# ------------------------------------------------------------------ queueing
def mmc(lam: float, mu: float, c: int) -> dict:
    """M/M/c queue: utilisation, probability of waiting (Erlang C), mean wait Wq and sojourn W (hours if rates /h)."""
    if mu <= 0:
        return {"stable": False}
    a = lam / mu
    rho = a / c
    if rho >= 1:
        return {"stable": False, "utilisation": rho}
    s = sum(a**k / math.factorial(k) for k in range(c))
    pc = (a**c / math.factorial(c)) / (1 - rho)
    erlang_c = pc / (s + pc)
    wq = erlang_c / (c * mu - lam)
    return {"stable": True, "utilisation": rho, "p_wait": erlang_c, "Wq": wq, "W": wq + 1 / mu}


# ------------------------------------------------------------------ assignment
def assignment(cost: np.ndarray) -> tuple[_EDAAny, ...]:
    r, c = linear_sum_assignment(cost)
    return list(zip(r.tolist(), c.tolist())), float(cost[r, c].sum())


# ------------------------------------------------------------------ inventory
def eoq(demand: float, order_cost: float, holding_cost: float, lead_time_demand_sd: float = 0.0, z: float = 1.645) -> dict[str, _EDAAny]:
    """Economic order quantity with safety stock; total annual cost."""
    q = math.sqrt(2 * demand * order_cost / holding_cost) if demand > 0 else 0.0
    ss = z * lead_time_demand_sd
    tc = (demand / q * order_cost if q > 0 else 0.0) + (q / 2 + ss) * holding_cost
    return {"Q": q, "safety_stock": ss, "reorder_cycles_per_year": demand / q if q else 0.0, "total_cost": tc}


# ------------------------------------------------------------------ graph theory / network / topology
def graph_centrality(edges: list[tuple], nodes: list) -> dict:
    index={n:i for i,n in enumerate(nodes)}
    A=np.zeros((len(nodes),len(nodes)))
    for u,v,w in edges:A[index[u],index[v]]=A[index[v],index[u]]=w
    if not np.any(A):return dict.fromkeys(nodes,0.)
    _,V=np.linalg.eigh(A);v=np.abs(V[:,-1]);return dict(zip(nodes,v.tolist()))

def network_flow(sources: dict, sinks_cap: dict, arcs: list[tuple]) -> dict:
    # Bipartite capacitated maximum flow, then minimum cost at fixed maximum flow.
    A=[];b=[]
    for u,cap in sources.items():A.append([int(x[0]==u) for x in arcs]);b.append(cap)
    for v,cap in sinks_cap.items():A.append([int(x[1]==v) for x in arcs]);b.append(cap)
    bounds=[(0,x[2]) for x in arcs];r=linprog(-np.ones(len(arcs)),A_ub=A,b_ub=b,bounds=bounds,method="highs")
    if not r.success:raise ValueError("flow infeasible")
    res=linprog([x[3] for x in arcs],A_ub=A,b_ub=b,A_eq=[np.ones(len(arcs))],b_eq=[sum(r.x)],bounds=bounds,method="highs")
    if not res.success:raise ValueError("cost flow infeasible")
    return {v:float(sum(q for q,x in zip(res.x,arcs) if x[1]==v)) for v in sinks_cap}


def maxflow_value(cap: np.ndarray) -> float:
    n,m=cap.shape
    if not n or not m:return 0.
    A=np.vstack([np.repeat(np.eye(n),m,axis=1),np.tile(np.eye(m),(1,n))])
    r=linprog(-np.ones(n*m),A_ub=A,b_ub=np.ones(n+m),bounds=[(0,float(x)) for x in cap.ravel()],method="highs")
    if not r.success:raise ValueError("max flow infeasible")
    return float(sum(r.x))

def pareto_layers(X: np.ndarray) -> np.ndarray:
    """Non-dominated sorting (benefit criteria). Layer 0 = Pareto front."""
    n = len(X)
    layer = np.full(n, -1)
    remaining = set(range(n))
    L = 0
    while remaining:
        front = [
            i for i in remaining if not any(np.all(X[j] >= X[i]) and np.any(X[j] > X[i]) for j in remaining if j != i)
        ]
        for i in front:
            layer[i] = L
        remaining -= set(front)
        L += 1
    return layer


def topology_of_set(P: np.ndarray, mask: np.ndarray, k: int = 4) -> dict:
    """Betti-0 (connected components) and cycle rank (Betti-1 of the 1-skeleton) of the k-NN graph of the
    points flagged by mask, in normalised coordinates."""
    pts = P[mask]
    if len(pts) == 0:
        return {"points": 0, "components": 0, "cycle_rank": 0}
    if len(pts) == 1:
        return {"points": 1, "components": 1, "cycle_rank": 0}
    d = np.linalg.norm(pts[:, None] - pts[None], axis=2)
    G = np.zeros((len(pts),len(pts)),dtype=int)
    allp = np.linalg.norm(P[:, None] - P[None], axis=2)
    eps = np.median(np.sort(allp, axis=1)[:, min(k, len(P) - 1)])
    for i in range(len(pts)):
        for j in np.argsort(d[i])[1 : k + 1]:
            if d[i, j] <= eps:
                G[i,j]=G[j,i]=1
    comps = connected_components(csr_matrix(G),directed=False,return_labels=False)
    return {
        "points": int(len(pts)),
        "components": int(comps),
        "cycle_rank": int(G.sum()//2 - len(pts) + comps),
    }


def borda(rankings: dict) -> np.ndarray:
    """rankings: method -> score array (higher better). Returns Borda points."""
    n = len(next(iter(rankings.values())))
    pts = np.zeros(n)
    for s in rankings.values():
        order = np.argsort(-np.asarray(s), kind="stable")
        pts[order] += np.arange(n, 0, -1)
    return pts
