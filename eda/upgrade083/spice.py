"""Typed native SPICE circuit execution in an isolated subprocess.
No caller-controlled simulator directives, external files or scripts.
RLC, sources, dependent VCVS/VCCS, diode/BJT/MOS model cards, DC/AC/transient.
"""
from typing import Any as _EDAAny
from eda.architecture import handled_error as _eda_handled_error
from eda.observability import instrument as _eda_instrument
import hashlib,json,math,os,re,subprocess,sys,tempfile
from pathlib import Path
from ..spec import require
NAME=re.compile(r"[A-Za-z][A-Za-z0-9_]{0,31}\Z")
NODE=re.compile(r"(?:0|[A-Za-z][A-Za-z0-9_]{0,31})\Z")
def n(v: 'float | int') -> '_EDAAny':
    require(type(v) in (int,float) and math.isfinite(v) and abs(v)<=1e100,"Finite circuit number")
    return format(v,".17g")
def node(v: 'str') -> '_EDAAny':require(type(v) is str and NODE.fullmatch(v),"Invalid node");return v.lower()
def ident(v: 'str') -> '_EDAAny':require(type(v) is str and NAME.fullmatch(v),"Invalid identifier");return v.lower()
MODEL_TYPES={"D":{"is","n","rs","cjo","tt","bv","ibv","eg","xti","vj","m","fc"},"NPN":{"level","is","bf","br","vaf","var","ikf","ikr","cje","cjc","tf","tr","rb","rc","re","nf","nr"},"PNP":{"level","is","bf","br","vaf","var","ikf","ikr","cje","cjc","tf","tr","rb","rc","re","nf","nr"},"NMOS":{"level","vto","kp","lambda","gamma","phi","tox","nsub","vth0","u0","version","cgso","cgdo","cbd","cbs"},"PMOS":{"level","vto","kp","lambda","gamma","phi","tox","nsub","vth0","u0","version","cgso","cgdo","cbd","cbs"}}
def deck(project: 'dict[_EDAAny, _EDAAny]') -> 'tuple[_EDAAny, ...]':
    require(type(project) is dict and set(project)=={"elements","models","analysis","probe_nodes","temperature_C"},"Native circuit schema")
    require(1<=len(project["elements"])<=2000 and len(project["models"])<=200 and 1<=len(project["probe_nodes"])<=100,"Circuit budget")
    t=project["temperature_C"];require(type(t) in (int,float) and -55<=t<=175,"Temperature envelope")
    lines=["EDA typed native circuit",f".temp {n(t)}",".options reltol=1e-7 abstol=1e-13 vntol=1e-9"];models={};names=set();nodes=set()
    for m in project["models"]:
        require(set(m)=={"name","type","parameters"} and m["type"] in MODEL_TYPES,"Model type");name=ident(m["name"]);require(name not in models,"Duplicate model")
        require(set(m["parameters"])<=MODEL_TYPES[m["type"]],"Unsupported model parameter")
        models[name]=m["type"];lines.append(".model "+name+" "+m["type"]+" ("+" ".join(k+"="+n(v) for k,v in m["parameters"].items())+")")
    for e in project["elements"]:
        require(type(e) is dict and {"name","kind","nodes"}<=set(e),"Element schema")
        name=ident(e["name"]);k=e["kind"];require(k in ("R","L","C","V","I","D","Q","M","E","G") and name not in names and name[0]==k.lower(),"Typed element identity")
        names.add(name);p=[node(x) for x in e["nodes"]];nodes.update(p)
        require(len(p)==({"Q":3,"M":4,"E":4,"G":4}.get(k,2)) and p[0]!=p[1],"Pin count/connectivity")
        if k in ("R","L","C","E","G"):
            require(set(e)=={"name","kind","nodes","value"} and (k in ("E","G") or e["value"]>0),"Linear value");tail=n(e["value"])
        elif k in ("V","I"):
            require(set(e)<={"name","kind","nodes","value","pwl","ac"} and "value" in e,"Source")
            tail=n(e["value"])
            if "pwl" in e:
                w=e["pwl"];require(2<=len(w)<=10000 and w[0][0]==0 and all(len(x)==2 for x in w) and all(x[0]<y[0] for x,y in zip(w,w[1:])),"PWL")
                tail="PWL("+" ".join(n(x) for row in w for x in row)+")"
            if "ac" in e:require(len(e["ac"])==2 and e["ac"][0]>=0,"AC source");tail+=" AC "+" ".join(n(x) for x in e["ac"])
        else:
            require(set(e)<={"name","kind","nodes","model","geometry"} and "model" in e,"Device contract");model=ident(e["model"]);require(model in models and models[model] in {"D":{"D"},"Q":{"NPN","PNP"},"M":{"NMOS","PMOS"}}[k],"Device/model mismatch");tail=model
            if k=="M":
                geo=e.get("geometry",{});require(set(geo)<={"w","l","ad","as","pd","ps"} and {"w","l"}<=set(geo) and all(v>0 for v in geo.values()),"MOS geometry");tail+=" "+" ".join(k+"="+n(v) for k,v in geo.items())
            else:require("geometry" not in e,"Unsupported geometry")
        lines.append(" ".join([name,*p,tail]))
    probes=[node(p) for p in project["probe_nodes"]];require(len(set(probes))==len(probes) and set(probes)<=nodes-{"0"} and "0" in nodes,"Probe/ground")
    a=project["analysis"];kind=a.get("kind")
    if kind=="op":require(set(a)=={"kind"},"OP schema");lines.append(".op")
    elif kind=="dc":
        require(set(a)=={"kind","source","start","stop","step"} and ident(a["source"]) in names and a["source"][0].lower() in "vi" and a["step"]>0 and 1<=(a["stop"]-a["start"])/a["step"]<=20000,"DC sweep");lines.append(".dc "+ident(a["source"])+" "+" ".join(n(a[k]) for k in ("start","stop","step")))
    elif kind=="ac":
        require(set(a)=={"kind","count","start_hz","stop_hz"} and type(a["count"]) is int and 2<=a["count"]<=5000 and 0<a["start_hz"]<a["stop_hz"],"AC grid");lines.append(f".ac lin {a['count']} {n(a['start_hz'])} {n(a['stop_hz'])}")
    elif kind=="tran":
        require(set(a)=={"kind","step_s","stop_s","max_step_s"} and 0<a["max_step_s"]<=a["step_s"]<=a["stop_s"] and a["stop_s"]/a["max_step_s"]<=20000,"Transient grid")
        lines.append(".tran "+" ".join(n(x) for x in (a["step_s"],a["stop_s"],0,a["max_step_s"])))
    else:raise ValueError("Unsupported analysis")
    return lines,probes,kind

@_eda_instrument("upgrade083.spice.run")
def run(project: '_EDAAny',timeout: 'int'=120) -> '_EDAAny':
    deck(project)
    root=Path(__file__).resolve().parents[2]
    with tempfile.TemporaryDirectory(prefix="eda-spice083-") as d:
        env={**os.environ,"HOME":d,"SPICE_SCRIPTS":d,"PYTHONPATH":str(root),"OPENBLAS_NUM_THREADS":"1","OMP_NUM_THREADS":"1"}
        proc=subprocess.run([sys.executable,"-m","eda.upgrade083.spice_worker"],input=json.dumps(project),text=True,capture_output=True,cwd=d,env=env,timeout=timeout)
    require(proc.returncode==0,"Native circuit failed: "+proc.stderr[-2000:])
    return json.loads(proc.stdout)
@_eda_instrument("upgrade083.spice.corners")
def corners(project: '_EDAAny',variations: '_EDAAny',limit: '_EDAAny') -> 'dict[str, _EDAAny]':
    """Explicit deterministic corner projects; all acceptance metrics evaluated."""
    import copy,numpy as np
    require(1<=len(variations)<=200 and set(limit)=={"node","min_V","max_V"} and limit["min_V"]<=limit["max_V"],"Corner acceptance")
    rows=[]
    for v in variations:
        require(set(v)=={"name","temperature_C","multipliers"},"Corner schema")
        p=copy.deepcopy(project);p["temperature_C"]=v["temperature_C"];elements={e["name"]:e for e in p["elements"]}
        for name,factor in v["multipliers"].items():
            require(name in elements and "value" in elements[name] and type(factor) in (float,int) and 0<factor<=100,"Corner factor");elements[name]["value"]*=factor
        try:
            r=run(p);x=np.asarray(r["voltages"][limit["node"]],float);require(x.ndim==1,"Real voltage required");ok=bool(x.min()>=limit["min_V"] and x.max()<=limit["max_V"]);rows.append({"corner":v["name"],"passed":ok,"minimum_V":float(x.min()),"maximum_V":float(x.max())})
        except Exception as e:rows.append({"corner":v["name"],"passed":False,"error":_eda_handled_error(e)})
    return {"corners":rows,"passed":sum(r["passed"] for r in rows),"total":len(rows)}
