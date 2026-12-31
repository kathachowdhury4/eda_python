"""Model-first reference expansion. Profile-specific bounded physical and digital
workloads with mathematically constructed expected values, not solver-derived
output. Reused analytic scalar oracles are explicit in campaign.py.
"""
from typing import Any as _EDAAny
import math,random
from .campaign009 import net_chain,divider
from .campaign010 import with_oracle

def register(case: '_EDAAny',CASES: '_EDAAny',STRUCTURED: '_EDAAny',MODELS: '_EDAAny') -> None:
    def c(fid: '_EDAAny',p: '_EDAAny',fn: '_EDAAny',rtol: 'float'=1e-7,atol: 'float'=1e-12) -> None:case(fid,p,fn,rtol,atol)
    def scalar(fid: '_EDAAny',p: '_EDAAny',fn: '_EDAAny',rtol: '_EDAAny'=None,atol: '_EDAAny'=None) -> None:
        if fid in CASES:
            f,r,a=with_oracle(fid,CASES,fn);c(fid,p,f,rtol if rtol is not None else r,atol if atol is not None else a)
    # P06 numerical controls with an analytic continuum/discrete exact reference.
    for fid,keys in {
        "D01-F01":{"n":lambda s:2*s+61},"D01-F03":{"cells":lambda s:s+40},
        "D01-F08":{"nodes":lambda s:2*s+101},"D01-F14":{"n":lambda s:2*s+61},
        "D02-F01":{"n":lambda s:2*s+221},"D02-F04":{"n":lambda s:2*s+121},
        "D02-F05":{"points":lambda s:2*s+521},"D02-F07":{"ions":lambda s:2100+100*s},
        "D04-F09":{"tol":lambda s:1e-6/(s+1),"dt_initial":lambda s:.0001+.00001*s},
        "D04-F12":{"n":lambda s:2*s+111},"D14-F01":{"n":lambda s:2+s%3,"wavenumber":lambda s:100.+s},
        "D14-F05":{"cells":lambda s:22+s},"D14-F13":{"nx":lambda s:2+s%4,"ny":lambda s:2+(s-1)//4,"nz":lambda s:4},
        "D15-F09":{"n":lambda s:8+2*(s%4),"steps":lambda s:s+5},
        "D15-F11":{"n":lambda s:100+s},"D15-F19":{"tol":lambda s:1e-8/(s+1),"max_iter":lambda s:500+s},
    }.items():
        scalar(fid,"P06",lambda m,s,keys=keys:{k:g(s) for k,g in keys.items()})
    # Explicit geometry changes and coupled physical parameters.
    for fid,rules in {
        "D01-F03":{"length":1},"D01-F08":{"length":1},"D01-F14":{"depth":1},
        "D02-F01":{"span":1},"D02-F05":{"mean":1,"sigma":1,"depth_max":1},
        "D14-F01":{"size":1},"D15-F09":{"size":1},"D15-F11":{"half_height":1},
        "D15-F14":{"width":1,"depth":1,"height":1},
        "D18-F18":{"panel_h":1,"board_h":1},
    }.items():
        scalar(fid,"P05",lambda m,s,rules=rules:{k:m.defaults[k]*(.705+.022*s)**p for k,p in rules.items()})
    for fid,rules in {
        "D01-F02":{"generation":1,"dt":.5},"D01-F04":{"field":1,"mobility":.5},
        "D01-F05":{"density":1,"velocity":.5},"D01-F08":{"length":1,"mass_ratio":.5},
        "D02-F04":{"dose":1,"sigma":.5},"D02-F05":{"dose":1,"sigma":.5},
        "D02-F07":{"energy":1,"mean_free_path":.5},"D02-F22":{"velocity":1,"time":.5},
        "D04-F08":{"r":1,"c":.5},"D13-F01":{"length":1,"sheet":.5},
        "D13-F02":{"length":1,"rho":.5},"D14-F06":{"a":1,"er":.5},
        "D14-F07":{"a":1,"er":.5},"D14-F13":{"width":1,"er":.5},
        "D15-F09":{"viscosity":1,"dt":.5},"D15-F11":{"nu":1,"pressure_gradient":.5},
        "D18-F18":{"panel_w":1,"board_w":.5},
    }.items():
        if fid in CASES and all(k in MODELS[fid].defaults and MODELS[fid].defaults[k] !=0 for k in rules):
            scalar(fid,"P09",lambda m,s,rules=rules:{k:m.defaults[k]*(.76+.027*s)**p for k,p in rules.items()})
    # KCL-based independent nonlinear and linear circuit operating points.
    for fid in ("D04-F03","D04-F04","D04-F05"):
        def diode(m: '_EDAAny',s: '_EDAAny',p: '_EDAAny') -> 'tuple[_EDAAny, ...]':
            voltage=.012+s*.00037
            r=500.+11*s;isat=1e-6;t=.025
            if p=="P06":r=1000.;extra={"tol":1e-10/(s+1),"max_iter":200+s}
            elif p=="P05":extra={}
            else:isat=2e-6;extra={"thermal_voltage":.027};t=.027
            return {"elements":divider(voltage+r*isat*math.expm1(voltage/t),r,isat,True),**extra},{"probe_v":voltage}
        for p in ("P05","P06","P09"):c(fid,p,lambda m,s,p=p:diode(m,s,p),atol=1e-7 if p=="P06" else 1e-8)
    # Gear BDF2 recurrence from independently stated linear differential equation.
    def gear(m: '_EDAAny',s: '_EDAAny') -> 'tuple[_EDAAny, ...]':
        dt=.0001+s*.000023;r=1000.;cap=1e-6;v=1.;x0=0.;n=s+3
        x1=(x0+dt/(r*cap)*v)/(1+dt/(r*cap))
        a,b=x0,x1
        for j in range(1,n):a,b=b,(4*b-a+2*dt*v/(r*cap))/(3+2*dt/(r*cap))
        return {"dt":dt,"steps":n},{"final_v":b}
    c("D04-F08","P06",gear)
    # Structured continuous operating profile recipes; lower and upper bands
    # refer to the tested coordinate domain, not foundry limits.
    def coord(p: '_EDAAny',s: '_EDAAny') -> '_EDAAny':
        if p=="P02":return .01+.004*s
        if p=="P03":return 8.+.27*s
        if p=="P04":return .8+.017*s
        if p=="P07":return .5+random.Random(12000+s).random()
        raise ValueError(p)
    for p in ("P02","P03","P04","P07"):
        c("D04-F24",p,lambda m,s,p=p:({"inputs":[[coord(p,s)]]*6,"dt":.07},{"final_output":coord(p,s)*(1-math.exp(-.42))}))
        c("D04-F25",p,lambda m,s,p=p:({"currents":[.3,1.8,3.4,5.1],"voltages":[coord(p,s)*i for i in (.3,1.8,3.4,5.1)]},{"resistance_ohm":coord(p,s),"rmse_v":0.}))
        c("D11-F15",p,lambda m,s,p=p:({"means":[coord(p,s),2.,3.],"sigmas":[.1,.2,.3]},{"mean_ns":coord(p,s)+5.,"sigma_ns":math.sqrt(.14)}))
        c("D18-F17",p,lambda m,s,p=p:({"gap":.0002*(.11+.02*s if p=="P02" else 4+.22*s if p=="P03" else coord(p,s)),"width":.00025},{"positive_impedance":True}))
    c("D04-F24","P06",lambda m,s:({"inputs":[[2.]]*(s+3),"dt":.5/(s+3)},{"final_output":2.*(1.-math.exp(-.5))}))
    c("D04-F24","P09",lambda m,s:({"a":[[-2.]],"b":[[3.]],"inputs":[[.1+s/20]]*4,"dt":.2},{"final_output":1.5*(.1+s/20)*(1-math.exp(-1.6))}))
    c("D04-F25","P08",lambda m,s:({"currents":[0.,.2,.4,.6,1.],"voltages":[0.,(.4+s/100)*.2,(.4+s/100)*.4,(.4+s/100)*.6,.4+s/100]},{"resistance_ohm":.4+s/100,"rmse_v":0.}))
    # Exact digital workload control: profile P02 low load, P03 higher load,
    # P04 sensitivity to timing/capacity, P07 seeded perturbations. These recipes
    # change operative inputs, not merely names. Each independent closed-form
    # reference follows from the constructed circuit or transaction.
    _register_digital_and_system_profiles(c, scalar, CASES, STRUCTURED, MODELS)


def _register_digital_and_system_profiles(c: '_EDAAny', scalar: '_EDAAny', CASES: '_EDAAny', STRUCTURED: '_EDAAny', MODELS: '_EDAAny') -> None:
    profiles=("P02","P03","P04","P07")
    def n_of(p: '_EDAAny',s: '_EDAAny') -> '_EDAAny':
        # The primary workload coordinate is separated by profile. 20 cases
        # each, with a real integer control. P07 uses a seeded permutation of
        # controlled mixed workloads, avoiding duplicate parameter tuples.
        return {"P02":s+2,"P03":s+64,"P04":s+24,"P07":random.Random(12012).sample(range(45,65),20)[s-1]}[p]
    for p in profiles:
        def n(s: '_EDAAny',p: '_EDAAny'=p) -> '_EDAAny':return n_of(p,s)
        c("D05-F01",p,lambda m,s,p=p:({"net":net_chain(n_of(p,s),"OR")},{"minterms":3}))
        c("D05-F08",p,lambda m,s,p=p:({"net":net_chain(n_of(p,s),"OR")},{"and_nodes":n_of(p,s)}))
        c("D05-F11",p,lambda m,s,p=p:({"net":net_chain(n_of(p,s),"OR"),"values":{"a":0,"b":1}},{"first_output":1}))
        c("D05-F12",p,lambda m,s,p=p:({"events":["start","stop"]*n_of(p,s)+["start"]},{"final_state":"busy"}))
        c("D05-F13",p,lambda m,s,p=p:({"symbols":["x"]*n_of(p,s),"table":{"A":{"x":["B",4]},"B":{"x":["A",6]}}},{"final_state":"B" if n_of(p,s)%2 else "A","outputs":[4+2*(j%2) for j in range(n_of(p,s))]}))
        c("D05-F14",p,lambda m,s,p=p:({"symbols":["x"]*n_of(p,s),"outputs":{"A":4,"B":6}},{"final_state":"B" if n_of(p,s)%2 else "A","outputs":[4+2*(j%2) for j in range(n_of(p,s)+1)]}))
        c("D05-F17",p,lambda m,s,p=p:({"data":[7]*n_of(p,s),"outputs":[0]*n_of(p,s)},{"hold_cycles":n_of(p,s)}))
        c("D05-F18",p,lambda m,s,p=p:({"data":list(range(1,n_of(p,s)+1)),"reset":[False]*n_of(p,s),"clock":[True]*n_of(p,s)},{"final":n_of(p,s)}))
        c("D05-F19",p,lambda m,s,p=p:({"assignments":[None,0,1]*n_of(p,s)},{"latch_required":True,"missing":n_of(p,s)}))
        c("D05-F20",p,lambda m,s,p=p:({"operations":[{"id":f"o{j}","deps":[] if j==0 else [f"o{j-1}"],"cycles":3} for j in range(n_of(p,s))]},{"makespan":3*n_of(p,s)}))
        c("D06-F01",p,lambda m,s,p=p:({"arrivals":[4*j for j in range(n_of(p,s))],"service":[3]*n_of(p,s)},{"final_cycle":4*(n_of(p,s)-1)+3,"total_wait":0}))
        c("D06-F03",p,lambda m,s,p=p:({"hops":2,"flits":n_of(p,s),"buffer":2,"cycles":n_of(p,s)+15,"sink_ready":[True]*(n_of(p,s)+15)},{"delivered":float(n_of(p,s)),"complete":True}))
        c("D06-F06",p,lambda m,s,p=p:({"requests":[1]*n_of(p,s),"outputs":3,"cycles":n_of(p,s)+3},{"grants":n_of(p,s),"completed":True}))
        c("D06-F07",p,lambda m,s,p=p:({"requests":[[1,0,1]]*n_of(p,s),"initial":0},{"grants":[2*(j%2) for j in range(n_of(p,s))]}))
        c("D06-F09",p,lambda m,s,p=p:({"requests":[[1,1,0]]*n_of(p,s)},{"grants":[0]*n_of(p,s)}))
        c("D06-F10",p,lambda m,s,p=p:({"credits":n_of(p,s)+4,"latency":5,"flits":n_of(p,s),"cycles":n_of(p,s)+8},{"sent":n_of(p,s),"stalled_cycles":0}))
        c("D06-F11",p,lambda m,s,p=p:({"addresses":[4,8]*n_of(p,s),"ways":2},{"hits":2*n_of(p,s)-2,"misses":2}))
        c("D06-F13",p,lambda m,s,p=p:({"arrivals":list(range(n_of(p,s))),"rows":[2]*n_of(p,s),"hit":3,"miss":7},{"finish":7+3*(n_of(p,s)-1),"row_hits":n_of(p,s)-1}))
        c("D07-F01",p,lambda m,s,p=p:({"net":net_chain(n_of(p,s),"OR")},{"equivalent":True,"minterms":3}))
        c("D07-F03",p,lambda m,s,p=p:({"net":net_chain(n_of(p,s),"OR")},{"equivalent":True,"truth_vectors":4.}))
        c("D07-F04",p,lambda m,s,p=p:({"net":net_chain(n_of(p,s),"OR")},{"equivalent":True,"removed":float(n_of(p,s)-1)}))
        c("D07-F08",p,lambda m,s,p=p:({"stages":2*n_of(p,s),"delay":[2.,2.5],"span":[1,2]},{"delay":2.5*n_of(p,s)}))
        c("D07-F16",p,lambda m,s,p=p:({"operands":[0,7]*n_of(p,s)+[0],"active":[True,False]*n_of(p,s)+[True],"width":3},{"isolated_toggles":0,"original_toggles":6*n_of(p,s)}))
        c("D07-F17",p,lambda m,s,p=p:({"intervals":[[j,j+4] for j in range(n_of(p,s))]},{"units":min(4,n_of(p,s))}))
        c("D07-F20",p,lambda m,s,p=p:({"net":net_chain(n_of(p,s),"OR"),"changed":["g0"]},{"affected":float(n_of(p,s))}))
        c("D08-F02",p,lambda m,s,p=p:({"functions":[{"name":f"f{j}","inputs":[f"a{j}",f"b{j}",f"c{j}",f"d{j}"]} for j in range(n_of(p,s))],"max_inputs":4},{"sites":n_of(p,s)}))
        c("D08-F03",p,lambda m,s,p=p:({"luts":[{"name":f"f{j}","inputs":[f"a{j}",f"b{j}",f"c{j}",f"d{j}"]} for j in range(n_of(p,s))],"pins_per_clb":4},{"clbs":n_of(p,s)}))
        c("D08-F05",p,lambda m,s,p=p:({"a_width":8*n_of(p,s),"b_width":24,"dsp_a":8,"dsp_b":24},{"dsp_count":n_of(p,s)}))
        c("D08-F06",p,lambda m,s,p=p:({"depth":1024*n_of(p,s),"width":18},{"blocks":n_of(p,s)}))
        c("D08-F07",p,lambda m,s,p=p:({"depth":64*n_of(p,s),"width":7},{"luts":7*n_of(p,s)}))
        c("D08-F08",p,lambda m,s,p=p:({"loads":[4]*n_of(p,s),"regions":n_of(p,s),"capacity":4},{"placed":n_of(p,s)}))
        c("D08-F10",p,lambda m,s,p=p:({"bank_capacity":[n_of(p,s),3],"pins":[[0,2.5]]*n_of(p,s)+[[1,1.8]]},{"legal":True}))
        c("D08-F13",p,lambda m,s,p=p:({"edges":[[str(j),str(j+1),3.] for j in range(n_of(p,s))],"source":"0","sink":str(n_of(p,s))},{"total_cost":3.*n_of(p,s)}))
        c("D09-F08",p,lambda m,s,p=p:({"density":[[float(n_of(p,s))]*4]*4},{"max_force":0.,"mean_potential":0.}))
        c("D09-F11",p,lambda m,s,p=p:({"points":{"a":[0,0],"b":[n_of(p,s),5],"c":[1,2]}},{"hpwl":n_of(p,s)+5}))
        c("D09-F17",p,lambda m,s,p=p:({"widths":{f"a{j}":3 for j in range(n_of(p,s))},"targets":{f"a{j}":[3*j,0] for j in range(n_of(p,s))},"sites":3*n_of(p,s)},{"placed":n_of(p,s),"overlap":False}))
        c("D09-F18",p,lambda m,s,p=p:({"targets":[float(4*j) for j in range(n_of(p,s))],"widths":[4]*n_of(p,s),"row_width":4*n_of(p,s)},{"legal":True,"total_displacement":0.}))
        for f in ("D10-F01","D10-F02","D10-F03"):
            c(f,p,lambda m,s,p=p:({"rows":n_of(p,s)+2,"cols":8,"start":[0,0],"goal":[n_of(p,s)+1,7],"blocked":[[1,3]]},{"length":n_of(p,s)+8}))
        c("D10-F04",p,lambda m,s,p=p:({"terminals":[[0,0],[n_of(p,s),0],[1,11]]},{"length":float(n_of(p,s)+11)}))
        c("D10-F05",p,lambda m,s,p=p:({"terminals":[[0,0],[n_of(p,s),0],[0,5],[0,2]]},{"length":float(n_of(p,s)+5),"connected":True}))
        c("D10-F09",p,lambda m,s,p=p:({"goal":[n_of(p,s),4],"blocked":[[0,1]]},{"length":n_of(p,s)+4}))
        c("D10-F12",p,lambda m,s,p=p:({"start":[0,0],"goal":[n_of(p,s),0],"separation":101},{"length_mismatch":0.,"length":float(n_of(p,s))}))
        c("D10-F13",p,lambda m,s,p=p:({"length":n_of(p,s)+5,"target":n_of(p,s)+9,"available_height":3},{"length":float(n_of(p,s)+9),"mismatch":0.}))
        c("D12-F05",p,lambda m,s,p=p:({"bits":[0,0,0,1,1,1]*n_of(p,s)+[0]},{"rising_activity":1/6}))
        c("D12-F10",p,lambda m,s,p=p:({"states":["ON","RETENTION","ON"]*n_of(p,s),"preserve":True},{"legal":True}))
        c("D16-F04",p,lambda m,s,p=p:({"bins":[f"b{j}" for j in range(n_of(p,s))],"observed":[f"b{j}" for j in range(0,n_of(p,s),2)]},{"coverage":math.ceil(n_of(p,s)/2)/n_of(p,s)}))
        c("D16-F05",p,lambda m,s,p=p:({"request":[1,0,0,0]*n_of(p,s),"ack":[0,0,0,1]*n_of(p,s),"bound":3},{"violations":0,"pending":0}))
        c("D16-F09",p,lambda m,s,p=p:({"edges":[[j,j+1] for j in range(n_of(p,s))],"initial":0,"bad":[n_of(p,s)+1]},{"safe":True,"reachable":n_of(p,s)+1}))
        c("D16-F12",p,lambda m,s,p=p:({"crossings":[["a","b",1]]*n_of(p,s)+[["a","a",0]]},{"unsafe":n_of(p,s)}))
        c("D16-F13",p,lambda m,s,p=p:({"crossings":[["r1","r2",False]]*n_of(p,s)+[["r1","r2",True]]},{"unsafe":n_of(p,s)}))
        c("D16-F19",p,lambda m,s,p=p:({"rectangles":[[float(4*j),0.,float(4*j)+.5,2.] for j in range(n_of(p,s))],"min_width":.8,"min_spacing":.5},{"violations":n_of(p,s)}))
        c("D18-F16",p,lambda m,s,p=p:({"count":n_of(p,s),"pitch":.003,"width":.001},{"span_m":(n_of(p,s)-1)*.003+.001,"clearance_m":.002}),atol=1e-15)
        c("D19-F17",p,lambda m,s,p=p:({"x":[[0.]]*n_of(p,s)+[[12.]]*3,"clusters":2},{"inertia":0.}))
        c("D20-F03",p,lambda m,s,p=p:({"request":[1,0,0,0]*n_of(p,s),"ack":[0,0,0,1]*n_of(p,s),"bound":3},{"violations":0,"pending":0,"passed":True}))
        c("D20-F06",p,lambda m,s,p=p:({"edges":[[f"n{j}",f"n{j+1}"] for j in range(n_of(p,s))]+[["z0","z1"]],"source":"n0","target":f"n{n_of(p,s)}"},{"found":True,"hops":n_of(p,s)}))
        c("D20-F10",p,lambda m,s,p=p:({"required":[f"e{j}" for j in range(n_of(p,s))],"present":[f"e{j}" for j in range(n_of(p,s)-2)]},{"completeness":(n_of(p,s)-2)/n_of(p,s)}))
    # More meaningful explicit coupled, size and discretization cases.
    c("D06-F02","P09",lambda m,s:({"arrival":.5+s/5,"service":6.+s/7},{"mean_system_time_s":1/(6.+s/7-.5-s/5),"utilization":(.5+s/5)/(6.+s/7)}))
    c("D06-F15","P05",lambda m,s:({"blocks":[{"area":2.,"power":1.,"latency":3.}]*(s+3),"area_limit":2.*(s+3),"power_limit":float(s+3),"latency_limit":4.},{"area":2.*(s+3),"power":float(s+3),"fits":True}))
    c("D09-F01","P05",lambda m,s:({"a":[float(s+2),3.],"b":[3.,float(s+4)],"direction":"horizontal"},{"area":float((s+5)*(s+4))}))
    c("D09-F08","P08",lambda m,s:({"density":[[float(s+2)]*5]*5},{"max_force":0.,"mean_potential":0.}))
    c("D11-F15","P09",lambda m,s:({"means":[.5,1.,s+.25],"sigmas":[.2,.3,.4]},{"mean_ns":s+1.75,"sigma_ns":math.sqrt(.29)}))
    c("D18-F01","P05",lambda m,s:({"cells":{"TOP":{"rects":[],"instances":[{"cell":"SUB","offset":[3*j,0]} for j in range(s+3)]},"SUB":{"rects":[{"layer":1,"box":[0,0,2,1]}],"instances":[]}}},{"rectangles":float(s+3),"area":2.*(s+3)}))
    c("D18-F16","P09",lambda m,s:({"count":s+3,"pitch":.003+.0001*s,"width":.001+.00003*s},{"span_m":(s+2)*(.003+.0001*s)+.001+.00003*s,"clearance_m":.002+.00007*s}),atol=1e-15)
    c("D19-F15","P05",lambda m,s:({"x":[[float(j),2.*j,3.*j] for j in range(s+4)],"components":1},{"explained_fraction":1.}))
    c("D19-F01","P05",lambda m,s:({"x":[[float(j)] for j in range(s+8)],"y":[2.+3.*j for j in range(s+8)],"groups":["a"]*2+["b"]*2+["c"]*(s+4)},{"heldout_mae":0.}),atol=1e-8)
    for f in ("D19-F05","D19-F06","D19-F07","D19-F09"):
        c(f,"P05",lambda m,s:({"x":[[float(j)] for j in range(s+8)],"y":[5.]*(s+8),"groups":["a"]*2+["b"]*2+["c"]*(s+4)},{"first_prediction":5.}))


