"""Original multi-corner, multi-transition static timing and cell sizing.
Typed NLDM tables, pin-capacitance loads, per-sink extracted RC delay,
rise/fall propagation and setup/hold gates. No unsupported extrapolation.
Combinational timing between explicitly constrained sequential boundaries.
"""
from typing import Any as _EDAAny
import collections,copy,math
import numpy as np
from scipy.interpolate import RegularGridInterpolator
from ..spec import require

def number(x: '_EDAAny') -> '_EDAAny':return type(x) in (int,float) and math.isfinite(x)
def table(t: 'dict[_EDAAny, _EDAAny]') -> '_EDAAny':
    require(type(t) is dict and set(t)=={"slew_s","load_F","values_s"},"NLDM table")
    x=np.asarray(t["slew_s"],float);y=np.asarray(t["load_F"],float);z=np.asarray(t["values_s"],float)
    require(x.ndim==y.ndim==1 and 2<=len(x)<=100 and 2<=len(y)<=100 and min(x)>=0 and min(y)>=0 and np.all(np.diff(x)>0) and np.all(np.diff(y)>0) and z.shape==(len(x),len(y)) and np.isfinite(z).all() and np.all(z>=0),"NLDM axes/values")
    return RegularGridInterpolator((x,y),z,bounds_error=True)
def linear_table(x: '_EDAAny',y: '_EDAAny',values: '_EDAAny') -> 'dict[str, _EDAAny]':return {"slew_s":x,"load_F":y,"values_s":values}
def order(net: '_EDAAny') -> 'list[_EDAAny]':
    require(set(net)=={"inputs","gates","outputs"} and 1<=len(net["inputs"])<=50000 and 1<=len(net["gates"])<=100000,"Timing DAG budget")
    ids=set(net["inputs"]);require(len(ids)==len(net["inputs"]),"Input identity")
    by={}
    for g in net["gates"]:
        require(set(g)=={"id","op","args"} and g["id"] not in ids and g["id"] not in by and 1<=len(g["args"])<=16,"Gate identity")
        by[g["id"]]=g
    ids|=set(by);require(set(net["outputs"])<=ids and net["outputs"],"Output identity")
    users=collections.defaultdict(list);pending={}
    for g in by.values():
        require(set(g["args"])<=ids,"Unknown wire")
        pending[g["id"]]=len(g["args"])
        for a in g["args"]:users[a].append(g["id"])
    q=collections.deque(net["inputs"]);seq=[]
    while q:
        a=q.popleft()
        for g in users[a]:
            pending[g]-=1
            if pending[g]==0:seq.append(by[g]);q.append(g)
    require(len(seq)==len(by),"Combinational cycle")
    return seq

def library(cells: 'dict[_EDAAny, _EDAAny]') -> 'dict[_EDAAny, _EDAAny]':
    require(type(cells) is dict and len(cells)<=500,"Liberty-style cell library")
    out={}
    for name,c in cells.items():
        require(set(c)=={"op","area_um2","leakage_W","pins","arcs"} and number(c["area_um2"]) and c["area_um2"]>0 and number(c["leakage_W"]) and c["leakage_W"]>=0,"Cell schema")
        require(len(c["pins"])==len(c["arcs"]) and 1<=len(c["pins"])<=16 and all(number(x) and x>0 for x in c["pins"]),"Pin capacitance")
        arcs=[]
        for a in c["arcs"]:
            require(set(a)=={"sense","cell_rise","cell_fall","rise_transition","fall_transition"} and a["sense"] in ("positive","negative","non_unate"),"Timing arc")
            arcs.append((a["sense"],[table(a[k]) for k in ("cell_rise","cell_fall","rise_transition","fall_transition")]))
        out[name]={**c,"compiled":arcs}
    return out

def analyze(net: '_EDAAny',mapping: '_EDAAny',scenarios: '_EDAAny',wire: 'dict[_EDAAny, _EDAAny]') -> 'dict[str, _EDAAny]':
    seq=order(net);nodes=net["inputs"]+[g["id"] for g in seq];by={g["id"]:g for g in seq}
    require(set(mapping)==set(by) and len(scenarios)>0 and len(scenarios)<=24,"Mapping/scenario coverage")
    require(type(wire) is dict and set(wire)<=set(nodes),"Wire annotation")
    results=[]
    for sc in scenarios:
        require(set(sc)=={"name","library","inputs","outputs","early_derate","late_derate","max_slew_s"},"MMMC scenario")
        lib=library(sc["library"]);require(set(sc["inputs"])==set(net["inputs"]) and set(sc["outputs"])==set(net["outputs"]),"All endpoints constrained")
        require(0<sc["early_derate"]<=sc["late_derate"] and sc["max_slew_s"]>0,"Derate/slew")
        load={n:0. for n in nodes};rc={}
        for n,v in wire.items():
            require(set(v)=={"cap_F","sink_delay_s"} and number(v["cap_F"]) and v["cap_F"]>=0 and all(number(x) and x>=0 for x in v["sink_delay_s"].values()),"RC annotation");load[n]+=v["cap_F"];rc[n]=v["sink_delay_s"]
        for g in seq:
            c=lib[mapping[g["id"]]];require(c["op"]==g["op"] and len(c["pins"])==len(g["args"]),"Equivalent logic/arity required")
            for p,a in enumerate(g["args"]):load[a]+=c["pins"][p]
        for n,con in sc["outputs"].items():
            require(set(con)=={"load_F","setup_required_s","hold_required_s"} and all(number(x) for x in con.values()) and con["load_F"]>=0,"Output constraints")
            load[n]+=con["load_F"]
        arrivals={};slews={};parents={};viol=[]
        for n,con in sc["inputs"].items():
            require(set(con)=={"early_s","late_s","slew_s"} and all(len(con[k])==2 and all(number(x) and x>=0 for x in con[k]) for k in con) and all(a<=b for a,b in zip(con["early_s"],con["late_s"])),"Rise/fall launch")
            arrivals[n]=np.array([con["early_s"],con["late_s"]],float);slews[n]=np.array([con["slew_s"],con["slew_s"]],float)
        for g in seq:
            name=g["id"];cell=lib[mapping[name]];arr=np.array([[np.inf,np.inf],[-np.inf,-np.inf]]);sl=np.zeros((2,2))
            for pin,src in enumerate(g["args"]):
                sense,tab=cell["compiled"][pin];delay=rc.get(src,{}).get(name+":"+str(pin),0.)
                for outp in range(2):
                    inp=[outp] if sense=="positive" else [1-outp] if sense=="negative" else [0,1]
                    for ip in inp:
                        for mm,derate in enumerate((sc["early_derate"],sc["late_derate"])):
                            # Lumped wire broadening, explicit per-sink Elmore delay.
                            s=math.hypot(slews[src][mm,ip],2.2*delay)
                            try:d=float(tab[outp]([[s,load[name]]])[0]);ss=float(tab[2+outp]([[s,load[name]]])[0])
                            except ValueError as exc:raise ValueError("NLDM out of characterized envelope "+name) from exc
                            candidate=arrivals[src][mm,ip]+derate*(d+delay)
                            if (candidate<arr[mm,outp] if mm==0 else candidate>arr[mm,outp]):
                                arr[mm,outp]=candidate;sl[mm,outp]=ss;parents[(name,mm,outp)]=(src,ip)
            arrivals[name]=arr;slews[name]=sl
            if np.max(sl)>sc["max_slew_s"]:viol.append({"node":name,"slew_s":float(np.max(sl))})
        def path(n: '_EDAAny',m: '_EDAAny',p: '_EDAAny') -> '_EDAAny':
            q=[n]
            while (n,m,p) in parents:n,p=parents[n,m,p];q.append(n)
            return q[::-1]
        endpoints=[]
        for n,con in sc["outputs"].items():
            ip=int(np.argmin(arrivals[n][0]));lp=int(np.argmax(arrivals[n][1]))
            port_delay=rc.get(n,{}).get("@output",0.);late=arrivals[n][1,lp]+sc["late_derate"]*port_delay;early=arrivals[n][0,ip]+sc["early_derate"]*port_delay
            su=con["setup_required_s"]-late;ho=early-con["hold_required_s"]
            endpoints.append({"endpoint":n,"setup_slack_s":float(su),"hold_slack_s":float(ho),"late_arrival_s":float(late),"early_arrival_s":float(early),"setup_path":path(n,1,lp),"hold_path":path(n,0,ip)})
        wns=min(min(e["setup_slack_s"],e["hold_slack_s"]) for e in endpoints);tns=sum(min(0,e["setup_slack_s"])+min(0,e["hold_slack_s"]) for e in endpoints)
        results.append({"name":sc["name"],"wns_s":wns,"tns_s":tns,"endpoints":endpoints,"slew_violations":viol,"passed":wns>=-1e-18 and not viol,"area_um2":sum(lib[mapping[n]]["area_um2"] for n in by),"leakage_W":sum(lib[mapping[n]]["leakage_W"] for n in by),"loads_F":load})
    return {"scenarios":results,"passed":all(s["passed"] for s in results),"worst_slack_s":min(s["wns_s"] for s in results),"scope":"combinational NLDM rise/fall path timing, explicit launch/capture constraints, RC and derates; not foundry STA"}
def optimize(net: '_EDAAny',mapping: '_EDAAny',scenarios: '_EDAAny',wire: '_EDAAny',budget: 'int'=100) -> 'dict[str, _EDAAny]':
    require(type(budget) is int and 1<=budget<=5000,"Sizing budget")
    mapping=dict(mapping);current=analyze(net,mapping,scenarios,wire);history=[];steps=0
    # Trial only cells with the same logic function and pin count in every corner.
    options=set.intersection(*(set(s["library"]) for s in scenarios))
    def quality(r: '_EDAAny') -> 'tuple[_EDAAny, ...]':
        return (r["passed"],min(0,r["worst_slack_s"]),-sum(len(s["slew_violations"]) for s in r["scenarios"]),-r["scenarios"][0]["area_um2"],-r["scenarios"][0]["leakage_W"])
    while steps<budget:
        best=None
        for g in net["gates"]:
            for name in sorted(options):
                if name==mapping[g["id"]] or not all(s["library"][name]["op"]==g["op"] and len(s["library"][name]["pins"])==len(g["args"]) for s in scenarios):continue
                trial=dict(mapping);trial[g["id"]]=name;steps+=1
                try:r=analyze(net,trial,scenarios,wire)
                except ValueError:r=None
                if r and quality(r)>quality(current) and (best is None or quality(r)>quality(best[1])):best=(trial,r,g["id"])
                if steps>=budget:break
            if steps>=budget:break
        if best is None:break
        mapping,current,node=best;history.append({"node":node,"new_cell":mapping[node],"worst_slack_s":current["worst_slack_s"]})
    return {"mapping":mapping,"analysis":current,"evaluated":steps,"changes":history}
