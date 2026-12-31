"""14 operations-research methods applied to one model's upgrade options, with a Borda consensus.

For a model, the options are its core model and every verified upgrade. Each option is scored on benefit criteria
(columns of X, normalised to [0, 1]) and has a runtime. Every OR method ranks the options its own way; the Borda count
of the 14 rankings is the OR-selected configuration. The same function serves CFD and Engineering.

    lpp                  DEA favourable-weights efficiency (linear programme per option)
    nlpp                 mean-variance utility near the stated weights (SLSQP)
    goal_programming     pre-emptive goals: accuracy / physics content first, then the rest
    integer_programming  MILP: pick one option maximising the weighted score within a runtime budget
    dynamic_programming  budgeted sequential choice (knapsack DP) with the runtime as cost
    markov               pairwise-preference Markov chain, stationary distribution
    monte_carlo          rank acceptability under uncertain (Dirichlet) weights
    game                 selector versus nature choosing the criterion (zero-sum LP)
    queue                M/M/c turnaround of client jobs at each option's runtime
    assignment           Hungarian assignment of criteria slots to options
    inventory            EOQ total compute cost of each option
    graph_theory         criterion-option bipartite graph, eigenvector centrality
    network              min-cost max-flow from criteria through options
    topology             Pareto layers (non-dominated sorting) of the criteria space
"""

from __future__ import annotations

import numpy as np

from . import ormethods as om

METHODS = ("lpp", "nlpp", "goal_programming", "integer_programming", "dynamic_programming", "markov", "monte_carlo",
           "game", "queue", "assignment", "inventory", "graph_theory", "network", "topology")  # fmt: skip


def select(X: np.ndarray, w: np.ndarray, runtime: np.ndarray, criteria: list[str], budget: float | None = None) -> dict:
    X = np.clip(np.asarray(X, float), 0, 1)
    n, m = X.shape
    w = np.asarray(w, float) / np.sum(w)
    ws = X @ w
    rt = np.maximum(np.asarray(runtime, float), 1e-6)
    budget = budget if budget is not None else float(rt.max() * 1.01)
    S, detail = {}, {}
    S["lpp"] = om.lpp_dea(X + 1e-6) + 0.01 * ws
    S["nlpp"] = om.nlpp_utility(X, w)
    S["goal_programming"] = om.goal_programming(X, np.ones(m), [[0, 1], list(range(2, m))]) + 1e-3 * ws
    x, st = om.ip_select(ws, 1, cost=rt, budget=budget)
    S["integer_programming"] = x * 10 + ws
    detail["integer_programming"] = st
    picks, _v = om.dp_sequential(ws, rt, budget, 1, np.arange(n))
    s = ws.copy()
    s[picks] += 10
    S["dynamic_programming"] = s
    S["markov"] = om.markov_pagerank(X, w)
    S["monte_carlo"] = om.monte_carlo_acceptability(X, w, 1, n=500) + 1e-3 * ws
    strat, val = om.zero_sum_game(X * w * m)
    S["game"] = strat + 1e-3 * ws
    detail["game_value"] = float(val)
    W = []
    for sec in rt:
        q = om.mmc(2.0, 3600 / max(sec, 1e-3), 2)
        W.append(q["W"] * 3600 if q.get("stable") else 1e6)
    S["queue"] = ws - 0.05 * np.log10(1 + np.array(W))
    pairs, _ = om.assignment(-(X * w).T)  # criteria slots -> options
    s = ws.copy()
    for _r, col in pairs:
        s[col] += w[_r]
    S["assignment"] = s
    tc = np.array([om.eoq(2000 * sec / 3600, 50.0, 2.0)["total_cost"] for sec in rt])
    S["inventory"] = ws - 0.1 * tc / (tc.max() + 1e-12)
    edges = [(criteria[j], f"o{i}", float(X[i, j] * w[j]) + 1e-9) for i in range(n) for j in range(m)]
    cen = om.graph_centrality(edges, list(criteria) + [f"o{i}" for i in range(n)])
    S["graph_theory"] = np.array([cen.get(f"o{i}", 0.0) for i in range(n)]) + 1e-3 * ws
    arcs = [(criteria[j], f"o{i}", 1, float(1 - X[i, j])) for i in range(n) for j in range(m)]
    flow = om.network_flow(dict.fromkeys(criteria, 1), {f"o{i}": m for i in range(n)}, arcs)
    S["network"] = np.array([flow.get(f"o{i}", 0) for i in range(n)]) + ws
    lay = om.pareto_layers(X)
    S["topology"] = -lay + 0.01 * ws
    detail["pareto_front_size"] = int((lay == 0).sum())
    pts = om.borda(S)
    order = np.lexsort((-ws, -pts))
    picks = {k: int(np.argmax(v)) for k, v in S.items()}
    best = int(order[0])
    return {"pick": best, "borda": pts.tolist(), "weighted": ws.tolist(), "method_picks": picks,
            "agreement": sum(p == best for p in picks.values()) / len(picks), "detail": detail}  # fmt: skip
