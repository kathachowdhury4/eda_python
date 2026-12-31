"""Clock-domain-aware launch/capture timing with explicit path exceptions."""
from __future__ import annotations
from typing import Any
import math
from eda.spec import require
from eda.observability import instrument
from eda.upgrade096.timing import _order,_corner

@instrument("upgrade097.timing.clocked")
def clocked(nodes: list[str],edges: list[dict[str,Any]],corners: list[str],
            launches: dict[str,dict[str,Any]],endpoints: dict[str,dict[str,Any]],
            clocks: dict[str,float],synchronous: list[list[str]],exceptions: list[dict[str,Any]]) -> dict[str,Any]:
    require(0<len(nodes)*len(launches)<=1000000 and len(nodes)==len(set(nodes)) and len(edges)<=500000
            and len(corners)==len(set(corners)) and corners and endpoints and set(launches)|set(endpoints)<=set(nodes),"Clocked STA graph")
    require(all(math.isfinite(p) and p>0 for p in clocks.values()) and len(edges)*len(launches)*len(corners)<=10000000,"Clock periods and timing work budget")
    for e in edges:
        require(set(corners)<=set(e["delay"]),"Missing timing corner")
        for c in corners:
            lo,hi=e["delay"][c]
            require(math.isfinite(lo) and math.isfinite(hi) and 0<=lo<=hi,"Arc delay")
    rules={}
    for e in exceptions:
        require(set(e)<= {"launch","endpoint","kind","cycles"} and {"launch","endpoint","kind"}<=set(e),"Timing exception")
        pair=(e["launch"],e["endpoint"]);kind=e["kind"];cycles=e.get("cycles",1)
        require(pair[0] in launches and pair[1] in endpoints and pair not in rules and kind in ("false_path","multicycle")
                and type(cycles) is int and 1<=cycles<=100,"Path exception")
        rules[pair]=(kind,cycles)
    related={frozenset(x) for x in synchronous}
    require(all(len(x)==2 and x<=set(clocks) for x in related),"Valid synchronous clock pairs")
    order,incoming=_order(set(nodes),edges);rows=[];cdc=[];false=[]
    for origin,launch in sorted(launches.items()):
        lc=launch["clock"];require(lc in clocks,"Unknown launch clock")
        for corner in corners:
            # Reachability independent of clock constraints.
            reachable={origin}
            for node in order:
                if any(e["source"] in reachable for e in incoming[node]):
                    reachable.add(node)
            constraints={}
            for target,end in endpoints.items():
                if target not in reachable:
                    continue
                rc=end["clock"];require(rc in clocks,"Unknown capture clock")
                kind,cycles=rules.get((origin,target),("normal",1))
                if kind=="false_path":
                    false.append([origin,target,corner]);continue
                if lc!=rc and frozenset((lc,rc)) not in related:
                    cdc.append([origin,target,corner]);continue
                constraints[target]={"capture":end["capture"],"period":clocks[rc]*cycles,
                                     "setup":end["setup"],"hold":end["hold"]}
            result=_corner(order,incoming,corner,{origin:launch["arrival"]},constraints)
            rows.extend({"launch":origin,"endpoint":node,"corner":corner,**value} for node,value in result.items())
    violations=[r for r in rows if min(r["setup_slack"],r["hold_slack"])<0]
    status="CDC_REVIEW_REQUIRED" if cdc else "VIOLATIONS" if violations else "PASS" if rows else "NO_TIMED_PATHS"
    return {"status":status,"paths":rows,"violations":violations,"cdc_review":cdc,"explicit_false_paths":false,
            "scope":"Explicit clocks and path exceptions; no statistical or sign-off STA"}
