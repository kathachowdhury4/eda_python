"""Multi-corner DAG static timing with min/max path provenance."""
from __future__ import annotations
from collections import defaultdict
from heapq import heappop, heappush
from typing import Any
import math
from eda.spec import require
from eda.observability import instrument

def _order(nodes: set[str], edges: list[dict[str, Any]]) -> tuple[list[str], dict[str, list[dict[str, Any]]]]:
    incoming: dict[str, list[dict[str, Any]]] = defaultdict(list)
    outgoing: dict[str, list[str]] = defaultdict(list)
    degree = dict.fromkeys(nodes, 0)
    for edge in edges:
        a,b = edge["source"],edge["target"]
        require(a in nodes and b in nodes and a != b, "Invalid timing edge")
        incoming[b].append(edge)
        outgoing[a].append(b)
        degree[b] += 1
    queue = sorted(n for n in nodes if degree[n] == 0)
    ordered = []
    while queue:
        n = heappop(queue)
        ordered.append(n)
        for b in outgoing[n]:
            degree[b] -= 1
            if degree[b] == 0:
                heappush(queue, b)
    require(len(ordered) == len(nodes), "Combinational timing cycle")
    return ordered, incoming

def _corner(order: list[str], incoming: dict[str,list[dict[str,Any]]], corner: str,
            launches: dict[str,list[float]], endpoints: dict[str,dict[str,float]]) -> dict[str,Any]:
    paths: dict[str,tuple[float,float,list[str],list[str]]] = {}
    for n in order:
        options = []
        if n in launches:
            lo,hi = launches[n]
            require(math.isfinite(lo) and math.isfinite(hi) and lo <= hi, "Launch timing")
            options.append((lo,hi,[n],[n]))
        for e in incoming[n]:
            a=e["source"]
            if a not in paths:
                continue
            lo,hi=e["delay"][corner]
            require(math.isfinite(lo) and math.isfinite(hi) and 0 <= lo <= hi,"Arc timing")
            pl,ph,lp,hp=paths[a]
            options.append((pl+lo,ph+hi,lp+[n],hp+[n]))
        if options:
            low=min(options,key=lambda x:(x[0],x[2]))
            high=max(options,key=lambda x:(x[1],x[3]))
            paths[n]=(low[0],high[1],low[2],high[3])
    rows={}
    for n,limits in endpoints.items():
        require(n in paths,"Unreachable timing endpoint")
        early,late,ep,lp=paths[n]
        setup=limits["capture"]+limits["period"]-limits["setup"]-late
        hold=early-limits["capture"]-limits["hold"]
        require(all(math.isfinite(x) for x in limits.values()) and limits["period"]>0 and min(limits["setup"],limits["hold"])>=0,"Endpoint constraints")
        rows[n]={"early":early,"late":late,"setup_slack":setup,"hold_slack":hold,"early_path":ep,"late_path":lp}
    return rows

@instrument("upgrade096.timing.multicorner")
def multicorner(nodes: list[str], edges: list[dict[str,Any]], corners: list[str],
                launches: dict[str,list[float]], endpoints: dict[str,dict[str,float]]) -> dict[str,Any]:
    require(0<len(nodes)<=100000 and len(nodes)==len(set(nodes)) and len(edges)<=500000,"Timing graph budget")
    require(corners and len(set(corners))==len(corners) and launches and endpoints and set(launches)|set(endpoints)<=set(nodes),"Corners and terminals")
    order,incoming=_order(set(nodes),edges)
    for e in edges:
        require(set(corners)<=set(e["delay"]),"Missing arc corner")
        for c in corners:
            lo,hi=e["delay"][c]
            require(math.isfinite(lo) and math.isfinite(hi) and 0<=lo<=hi,"Arc timing")
    results={c:_corner(order,incoming,c,launches,endpoints) for c in corners}
    passed=all(min(v["setup_slack"],v["hold_slack"])>=0 for r in results.values() for v in r.values())
    return {"status":"PASS" if passed else "VIOLATIONS","corners":results,"nodes":len(nodes)}
