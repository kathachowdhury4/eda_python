"""Single-domain sequential STA with physically estimated balanced clock tree.
Clock buffers represented by explicit characterized intrinsic delays and branch
wire RC, not a claim of placed foundry standard-cell CTS."""
from typing import Any as _EDAAny
import copy,math
from ..spec import require
from ..upgrade083.sta import analyze,optimize,order

def tree(positions: 'dict[_EDAAny, _EDAAny]',root: '_EDAAny',wire_r_ohm_m: '_EDAAny',wire_c_F_m: '_EDAAny',buffer_delay_s: '_EDAAny',leaf_cap_F: '_EDAAny',balance_quantum_s: '_EDAAny',max_balance_buffers: 'int'=128) -> 'dict[str, _EDAAny]':
    require(type(positions) is dict and 2<=len(positions)<=20000 and all(len(p)==2 and all(math.isfinite(v) for v in p) for p in [root,*positions.values()]),"Clock geometry")
    require(all(math.isfinite(v) and v>0 for v in (wire_r_ohm_m,wire_c_F_m,buffer_delay_s,leaf_cap_F,balance_quantum_s)) and type(max_balance_buffers) is int and 0<=max_balance_buffers<=1024,"Clock technology")
    edges=[];latency={}
    def go(names: '_EDAAny',p: '_EDAAny',arrival: '_EDAAny') -> None:
        if len(names)==1:
            name=names[0];q=positions[name];length=abs(q[0]-p[0])+abs(q[1]-p[1]);d=wire_r_ohm_m*length*(leaf_cap_F+.5*wire_c_F_m*length)
            edges.append({"parent":list(p),"child":list(q),"leaf":name,"length_m":length,"delay_s":d});latency[name]=arrival+d;return
        axis=max(range(2),key=lambda i:max(positions[n][i] for n in names)-min(positions[n][i] for n in names))
        names=sorted(names,key=lambda n:(positions[n][axis],n));mid=len(names)//2
        for group in (names[:mid],names[mid:]):
            q=[sum(positions[n][i] for n in group)/len(group) for i in range(2)];length=sum(abs(q[i]-p[i]) for i in range(2))
            d=buffer_delay_s+wire_r_ohm_m*length*(leaf_cap_F+.5*wire_c_F_m*length)
            edges.append({"parent":list(p),"child":q,"leaf":None,"length_m":length,"delay_s":d});go(group,q,arrival+d)
    go(list(positions),root,0.);target=max(latency.values());buffers={k:min(max_balance_buffers,int(math.floor(max(0.,target-v)/balance_quantum_s+.5))) for k,v in latency.items()}
    balanced={k:v+buffers[k]*balance_quantum_s for k,v in latency.items()}
    return {"edges":edges,"unbalanced_s":latency,"balanced_s":balanced,"added_delay_buffers":buffers,"skew_before_s":target-min(latency.values()),"skew_after_s":max(balanced.values())-min(balanced.values()),"total_wire_length_m":sum(e["length_m"] for e in edges),"balance_limited_leaves":sum(v==max_balance_buffers and target-latency[k]>v*balance_quantum_s for k,v in buffers.items())}

def close(net: '_EDAAny',mapping: '_EDAAny',scenarios: '_EDAAny',wire: '_EDAAny',registers: 'dict[_EDAAny, _EDAAny]',clock_parameters: '_EDAAny',period_s: '_EDAAny',uncertainty_s: 'float'=0.,sizing_budget: 'int'=100) -> 'dict[str, _EDAAny]':
    require(math.isfinite(period_s) and period_s>0 and 0<=uncertainty_s<period_s,"Clock period/uncertainty")
    require(type(registers) is dict and len(registers)<=20000,"Register set")
    for r in registers.values():
        require(set(r)=={"q","d","xy_m","cq_early_s","cq_late_s","setup_s","hold_s","slew_s","load_F"} and r["q"] in net["inputs"] and r["d"] in net["outputs"] and all(math.isfinite(r[k]) and r[k]>=0 for k in ("cq_early_s","cq_late_s","setup_s","hold_s","slew_s","load_F")) and r["cq_early_s"]<=r["cq_late_s"],"Register constraint")
    require({r["q"] for r in registers.values()}==set(net["inputs"]) and {r["d"] for r in registers.values()}==set(net["outputs"]) and len(registers)==len(net["inputs"])==len(net["outputs"]),"All launch and capture registers must be unique and constrained")
    cts=tree({k:r["xy_m"] for k,r in registers.items()},**clock_parameters);sc=[]
    for corner in scenarios:
        require(set(corner)=={"name","library","early_derate","late_derate","clock_early_derate","clock_late_derate","max_slew_s"} and 0<corner["clock_early_derate"]<=corner["clock_late_derate"],"Sequential corner")
        s={k:corner[k] for k in ("name","library","early_derate","late_derate","max_slew_s")};s["inputs"]={};s["outputs"]={}
        for name,r in registers.items():
            clk=cts["balanced_s"][name];early=clk*corner["clock_early_derate"];late=clk*corner["clock_late_derate"]
            s["inputs"][r["q"]]={"early_s":[early+r["cq_early_s"]]*2,"late_s":[late+r["cq_late_s"]]*2,"slew_s":[r["slew_s"]]*2}
            s["outputs"][r["d"]]={"load_F":r["load_F"],"setup_required_s":period_s+early-r["setup_s"]-uncertainty_s,"hold_required_s":late+r["hold_s"]+uncertainty_s}
        sc.append(s)
    before=analyze(net,mapping,sc,wire)
    after=optimize(net,mapping,sc,wire,sizing_budget) if sizing_budget else {"mapping":mapping,"analysis":before,"changes":[],"evaluated":0}
    return {"passed":after["analysis"]["passed"],"clock_tree":cts,"before":before,"after":after,"period_s":period_s,"scope":"single synchronous clock domain, abstract buffered Manhattan clock tree and explicit register C-Q/setup/hold; no clock gating, CDC, CPPR or detailed placement"}
