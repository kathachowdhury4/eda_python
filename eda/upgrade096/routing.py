"""Deterministic multilayer A* routing and separate route DRC."""
from __future__ import annotations
from heapq import heappop, heappush
from typing import Any
from eda.spec import require
from eda.observability import instrument

Point=tuple[int,int,int]

def _distance(a: Point,b: Point) -> int:
    return sum(abs(x-y) for x,y in zip(a,b))

def _inside(p: Point,shape: Point) -> bool:
    return len(p)==3 and all(type(x) is int and 0<=x<n for x,n in zip(p,shape))

def _halo(p: Point, clearance: int, shape: Point) -> set[Point]:
    z,y,x=p
    return {(z,y+dy,x+dx) for dy in range(-clearance,clearance+1)
            for dx in range(-clearance,clearance+1) if abs(dy)+abs(dx)<=clearance and _inside((z,y+dy,x+dx),shape)}

def _search(start: Point,goal: Point,shape: Point,blocked: set[Point],via_cost: int,budget: int) -> tuple[list[Point],int]:
    if start in blocked or goal in blocked:
        return [],0
    queue=[(_distance(start,goal),0,start)]
    costs={start:0}
    parent:dict[Point,Point]={}
    expanded=0
    while queue and expanded<budget:
        _,cost,p=heappop(queue)
        if costs[p]!=cost:
            continue
        expanded+=1
        if p==goal:
            path=[p]
            while p!=start:
                p=parent[p]
                path.append(p)
            return path[::-1],expanded
        for axis in range(3):
            for delta in (-1,1):
                q=list(p);q[axis]+=delta;v=tuple(q)
                step=via_cost if axis==0 else 1
                if _inside(v,shape) and v not in blocked and cost+step<costs.get(v,float("inf")):
                    costs[v]=cost+step;parent[v]=p
                    heappush(queue,(cost+step+_distance(v,goal),cost+step,v))
    return [],expanded

def verify(shape: Point, obstacles: set[Point], nets: dict[str,tuple[Point,Point]],
           routes: dict[str,list[Point]], clearance: int) -> list[str]:
    violations=[]
    occupied:dict[Point,str]={}
    for name,path in routes.items():
        if name not in nets or not path or (path[0],path[-1])!=nets[name]:
            violations.append(name+": terminals")
            continue
        for i,p in enumerate(path):
            if not _inside(p,shape) or p in obstacles or (i and _distance(p,path[i-1])!=1):
                violations.append(name+": invalid segment")
            if any(q in occupied and occupied[q]!=name for q in _halo(p,clearance,shape)):
                violations.append(name+": clearance")
            occupied[p]=name
    for name in set(nets)-set(routes):
        violations.append(name+": unrouted")
    return sorted(set(violations))

@instrument("upgrade096.routing.route")
def route(shape: list[int], obstacles: list[list[int]], nets: dict[str,list[list[int]]],
          clearance: int=1, via_cost: int=4, budget: int=500000) -> dict[str,Any]:
    dims=tuple(shape)
    require(len(dims)==3 and all(type(x) is int and x>0 for x in dims) and dims[0]*dims[1]*dims[2]<=2000000,"Routing grid")
    require(type(clearance) is int and 0<=clearance<=10 and type(via_cost) is int and via_cost>=1 and 0<budget<=2000000 and 0<len(nets)<=1000,"Routing controls")
    obs={tuple(p) for p in obstacles}
    terminals={k:tuple(tuple(p) for p in v) for k,v in nets.items()}
    require(all(_inside(p,dims) for p in obs) and all(len(v)==2 and all(_inside(p,dims) for p in v) for v in terminals.values()),"Routing coordinates")
    all_p=[p for pair in terminals.values() for p in pair]
    require(len(set(all_p))==len(all_p),"Distinct terminal coordinates required")
    routes={};used:set[Point]=set();expanded=0
    for name in sorted(terminals):
        a,b=terminals[name]
        reserved={q for n,pair in terminals.items() if n!=name for p in pair for q in _halo(p,clearance,dims)}
        blocked=obs|used|reserved
        path,count=_search(a,b,dims,blocked,via_cost,budget-expanded)
        expanded+=count
        if not path:
            return {"status":"BLOCKED","failed_net":name,"routes":{},"expanded":expanded}
        routes[name]=path
        used.update(q for p in path for q in _halo(p,clearance,dims))
    violations=verify(dims,obs,terminals,routes,clearance)
    require(not violations,"Independent grid DRC failed")
    return {"status":"PASS","routes":routes,"drc_violations":violations,"expanded":expanded,
            "via_count":sum(a[0]!=b[0] for path in routes.values() for a,b in zip(path,path[1:]))}
