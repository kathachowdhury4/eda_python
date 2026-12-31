"""Multi-order grid-routing optimization with independent connectivity/clearance audit."""
from __future__ import annotations
from typing import Any
import random
from eda.spec import require
from eda.observability import instrument
from eda.upgrade096.routing import Point,_inside,_halo,_search,_distance,verify

def _attempt(order: list[str],dims: Point,obs: set[Point],nets: dict[str,tuple[Point,Point]],
             clearance: int,via_cost: int,budget: int) -> tuple[dict[str,list[Point]],int]:
    used:set[Point]=set();routes={};expanded=0
    for name in order:
        start,goal=nets[name]
        reserved={q for n,t in nets.items() if n!=name for p in t for q in _halo(p,clearance,dims)}
        path,n=_search(start,goal,dims,obs|used|reserved,via_cost,budget-expanded)
        expanded+=n
        if not path:
            return {},expanded
        routes[name]=path
        used.update(q for p in path for q in _halo(p,clearance,dims))
    return routes,expanded

@instrument("upgrade097.pcb.optimize")
def optimize(shape: list[int],obstacles: list[list[int]],nets: dict[str,list[list[int]]],
             clearance: int=1,obstacle_clearance: int=0,via_cost: int=4,
             attempts: int=16,total_budget: int=1000000,seed: int=97) -> dict[str,Any]:
    dims=tuple(shape);obs={tuple(x) for x in obstacles};terminals={k:tuple(tuple(p) for p in v) for k,v in nets.items()}
    require(all(type(x) is int for x in (attempts,total_budget,clearance,obstacle_clearance,via_cost,seed)) and len(dims)==3 and all(type(x) is int and x>0 for x in dims) and dims[0]*dims[1]*dims[2]<=2000000
            and 1<=len(nets)<=1000 and 1<=attempts<=200 and 1<=total_budget<=3000000
            and 0<=clearance<=10 and 0<=obstacle_clearance<=10 and 1<=via_cost<=100,"Routing controls")
    require(all(_inside(p,dims) for p in obs) and all(len(v)==2 and all(_inside(p,dims) for p in v) for v in terminals.values()),"Routing coordinates")
    pins=[p for pair in terminals.values() for p in pair]
    require(len(pins)==len(set(pins)),"Distinct pins required")
    blocked={q for p in obs for q in _halo(p,obstacle_clearance,dims)}
    order=sorted(nets);orders=[order,sorted(order,key=lambda k:-_distance(*terminals[k])),sorted(order,key=lambda k:_distance(*terminals[k]))]
    randomizer=random.Random(seed);seen=set();best=None;best_cost=float("inf");expanded=0;trials=[]
    for i in range(attempts):
        candidate=orders[i] if i<len(orders) else randomizer.sample(order,len(order))
        if tuple(candidate) in seen:
            continue
        seen.add(tuple(candidate))
        paths,count=_attempt(candidate,dims,blocked,terminals,clearance,via_cost,total_budget-expanded)
        expanded+=count
        if paths:
            errors=verify(dims,blocked,terminals,paths,clearance)
            require(not errors,"Independent routing DRC failed")
            cost=sum(via_cost if a[0]!=b[0] else 1 for path in paths.values() for a,b in zip(path,path[1:]))
            if cost<best_cost:
                best,best_cost=paths,cost
            trials.append({"order":candidate,"cost":cost,"status":"PASS"})
        else:
            trials.append({"order":candidate,"status":"BLOCKED"})
        if expanded>=total_budget:
            break
    return {"status":"PASS" if best else "BLOCKED","routes":best or {},
            "cost":int(best_cost) if best else None,"expanded":expanded,"trials":trials,
            "drc_violations":[] if best else None}
