"""Routed logic implementation -> physical RC -> MMMC gate sizing.
Uses actual existing grid router and its independent connectivity checks.
RC extraction from routed segments and vias, Elmore tree moments. Research
footprints are abstract; sizing does not claim detailed cell placement.
"""
from typing import Any as _EDAAny
import collections,math
from ..spec import require
from ..upgrade067.routed_compiler import execute as route
from .sta import optimize,analyze

def extract(result: '_EDAAny',net: '_EDAAny',scenarios: '_EDAAny') -> 'dict[_EDAAny, _EDAAny]':
    p=result["project"];rules=p["rules"];points={k:tuple(v) for k,v in p["terminal_points"].items()}
    gates={g["id"]:g for g in net["gates"]};pitch=rules["pitch_m"];width=rules["trace_width_m"];rho=rules["rho_ohm_m"];height=rules["dielectric_height_m"];thick=rules["trace_thickness_m"];eps=8.8541878128e-12*rules["relative_permittivity"];wire={}
    for record in result["routing"]["nets"]:
        name=record["name"];root=points[name+".out"];adj=collections.defaultdict(list);cap=collections.defaultdict(float);wire_cap=0.
        for aa,bb in record["edges"]:
            a,b=tuple(aa),tuple(bb);vertical=a[2]!=b[2]
            length=rules["layer_height_m"] if vertical else pitch
            area=math.pi*rules["via_radius_m"]**2 if vertical else width*thick
            R=rho*length/area;C=eps*length*(2*math.pi*rules["via_radius_m"] if vertical else width)/height
            adj[a].append((b,R));adj[b].append((a,R));cap[a]+=C/2;cap[b]+=C/2;wire_cap+=C
        reverse={};sink={}
        for g in net["gates"]:
            for i,arg in enumerate(g["args"]):
                if arg!=name:continue
                point=points[g["id"]+".in"+str(i)]
                # Upper-bound sink pin capacitance over compatible sizing cells/corners.
                maximum=max(c["pins"][i] for s in scenarios for c in s["library"].values() if c["op"]==g["op"] and len(c["pins"])==len(g["args"]))
                cap[point]+=maximum;sink[point]=g["id"]+":"+str(i)
        if name in net["outputs"]:
            terminal=points["port."+name];cap[terminal]+=max(s["outputs"][name]["load_F"] for s in scenarios);sink[terminal]="@output"
        seen={root};todo=[root];edges={};ordered=[]
        while todo:
            a=todo.pop();ordered.append(a)
            for b,R in adj[a]:
                if b in seen:continue
                seen.add(b);edges[b]=(a,R);todo.append(b)
        require(len(seen)==len(adj) and len(record["edges"])==len(seen)-1,"RC requires connected acyclic routed tree")
        total={a:cap[a] for a in ordered}
        for a in reversed(ordered[1:]):total[edges[a][0]]+=total[a]
        delay={root:0.}
        for a in ordered[1:]:
            b,R=edges[a];delay[a]=delay[b]+R*total[a]
        wire[name]={"cap_F":wire_cap,"sink_delay_s":{tag:delay[point] for point,tag in sink.items()}}
    return wire

def implement(net: '_EDAAny',mapping: '_EDAAny',scenarios: '_EDAAny',routing_rules: '_EDAAny'=None,sizing_budget: 'int'=100) -> 'dict[str, _EDAAny]':
    routed=route(net,routing_rules);require(routed["status"]=="PASS","Grid physical routing")
    wire=extract(routed,net,scenarios);before=analyze(net,mapping,scenarios,wire);after=optimize(net,mapping,scenarios,wire,sizing_budget)
    return {"routing":routed,"extracted_wire":wire,"before":before,"after":after,"passed":after["analysis"]["passed"],"scope":"routed abstract gate implementation, geometric RC moment timing, conservative sizing capacitance and terminal-net physical validation; no standard-cell physical shapes or foundry signoff"}
