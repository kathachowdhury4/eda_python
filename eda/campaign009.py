"""Wave 009 research fixtures: explicit physical, logical and algorithmic oracles.

Each factory constructs inputs independently of the production solver. Size and
stress sweeps are bounded (not fabricated identifiers or repeated nominal inputs).
The tests are synthetic; neither process calibration nor signoff is implied.
"""
from typing import Any as _EDAAny
import math
import cmath
from copy import deepcopy

def register_scalar(add: '_EDAAny') -> None:
    add("D01-F09","spacing","max_abs_ev",lambda p:0.,atol=1e-12)
    add("D02-F07","mean_free_path","implanted",lambda p:float(p["ions"]))
    add("D12-F15","voltage","final_v",lambda p:p["voltage"])
    add("D14-F03","voltage","symmetry_error",lambda p:0.,atol=1e-12)
    add("D14-F01","loss","relative_error",lambda p:0.,atol=1e-8)
    add("D15-F11","pressure_gradient","wall_velocity",lambda p:0.,atol=1e-12)
    add("D18-F18","panel_w","count",lambda p:math.floor((p["panel_w"]-2*p["margin"]+p["gap"])/(p["board_w"]+p["gap"]))*math.floor((p["panel_h"]-2*p["margin"]+p["gap"])/(p["board_h"]+p["gap"])))
    add("D19-F02","alpha","first_prediction",lambda p:4.+4.5*10/(5+p["alpha"]),rtol=1e-7)
    add("D19-F03","alpha","first_prediction",lambda p:4.+4.5*max(0.,2-p["alpha"]/1.25),rtol=1e-6)
    add("D19-F04","alpha","first_prediction",lambda p:4.+4.5*max(0.,2.5-p["alpha"]*p["l1_ratio"])/(1.25+p["alpha"]*(1-p["l1_ratio"])),rtol=1e-6)

def divider(v: '_EDAAny',r1: '_EDAAny',r2: '_EDAAny',diode: 'bool'=False) -> 'list[_EDAAny]':
    return [{"type":"V","a":"in","b":"0","value":v},{"type":"R","a":"in","b":"out","value":r1},{"type":"D" if diode else "R","a":"out","b":"0","value":r2}]

def diode_fixture(m: '_EDAAny',i: '_EDAAny') -> 'tuple[_EDAAny, ...]':
    v=.0015+.0005*i;t=m.defaults["thermal_voltage"];r=800.+20*i;isat=1e-6
    return {"elements":divider(v+r*isat*math.expm1(v/t),r,isat,True)},{"probe_v":v}

def net_chain(n: '_EDAAny',op: 'str'="AND") -> 'dict[str, _EDAAny]':
    # n repeated stages, all fed by two independent primary inputs.
    gates=[{"id":f"g{k}","op":op,"args":["a" if k==0 else f"g{k-1}","b"]} for k in range(n)]
    return {"inputs":["a","b"],"gates":gates,"outputs":[f"g{n-1}"]}

def serial_net(n: '_EDAAny',op: 'str'="AND") -> 'dict[str, _EDAAny]':
    # Bus-wide gate has n distinct inputs; only used where input-count limits permit.
    return {"inputs":[f"x{k}" for k in range(n)],"gates":[{"id":"y","op":op,"args":[f"x{k}" for k in range(n)]}],"outputs":["y"]}

def scaled_fixture_register(case: '_EDAAny') -> None:
    # P05: problem size / geometry; P10: independent stress regression at
    # different sizes. The ranges are disjoint, not duplicate parameter sets.
    def sweep(fid: '_EDAAny',fn: '_EDAAny',rtol: 'float'=1e-7,atol: 'float'=1e-12,profiles: 'tuple[_EDAAny, ...]'=("P05","P10")) -> None:
        for band,pid in enumerate(profiles):
            case(fid,pid,lambda m,s,fn=fn,band=band:fn(m,s+20*band),rtol,atol)
    def boundary(fid: '_EDAAny',fn: '_EDAAny',rtol: 'float'=1e-7,atol: 'float'=1e-12) -> None:
        sweep(fid,fn,rtol,atol,profiles=("P08","P10"))
    # Circuit references from KCL and exact linear/diode voltage constraints.
    for f in ("D04-F03","D04-F04","D04-F05"):
        boundary(f,diode_fixture,atol=1e-8)
    boundary("D04-F10",lambda m,i:({"supply":[0.,(.001*i)+1000*1e-6*math.expm1(.001*i/.025)]},{"final_probe_v":.001*i}),atol=1e-8)
    sweep("D04-F01",lambda m,i:({"elements":divider(3.,100.+i*10,200.+i*20)},{"probe_v":2.}),profiles=("P05","P10"))
    sweep("D04-F02",lambda m,i:({"elements":divider(3.,100.+i*10,200.+i*20)},{"probe_v":2.,"residual":0.}),profiles=("P05","P10"))
    boundary("D04-F11",lambda m,i:({"frequencies":[float(20*i),2000.]},{"first_magnitude":1/math.hypot(1,2*math.pi*20*i*1000*1e-6)}))
    boundary("D04-F16",lambda m,i:({"noise":[float(i)+.25,4.]},{"output_psd":i+1.25}))
    boundary("D04-F20",lambda m,i:({"denominator":[1.,float(i+3),float(2*(i+1))]},{"max_pole_real":-min(2.,i+1.),"zero_count":1}))
    boundary("D04-F21",lambda m,i:({"dg":[[(i+.25)*.1,0.],[0.,0.]]},{"sensitivity":-.05*(i+.25)}))
    sweep("D04-F24",lambda m,i:({"inputs":[[1.0]]*(i+2),"dt":.05},{"final_output":1-math.exp(-.05*(i+2))}))
    sweep("D04-F25",lambda m,i:({"currents":[float(j) for j in range(1,i+3)],"voltages":[3.*j for j in range(1,i+3)]},{"resistance_ohm":3.,"rmse_v":0.}))
    # Combinational and sequential logic: closed-form test vectors.
    sweep("D05-F01",lambda m,i:({"net":net_chain(i+2)},{"minterms":1}))
    sweep("D05-F07",lambda m,i:({"variables":["a","b","c","d","e","f"],"bits":[(x+i)%2 for x in range(64)] if i<3 else [int(x==i) for x in range(64)]},{"nonterminal_nodes":1 if i<3 else 6}))
    sweep("D05-F08",lambda m,i:({"net":net_chain(i+2)},{"and_nodes":i+2}))
    sweep("D05-F10",lambda m,i:({"op":"AND","values":["1"]*(i+2)+["0","Z"] if i<=20 else ["X"]+["1"]*(i-20+2)+["0","Z"]},{"output":"0"}))
    sweep("D05-F11",lambda m,i:({"net":net_chain(i+2),"values":{"a":1,"b":1}},{"first_output":1}))
    sweep("D05-F12",lambda m,i:({"events":["start"]+["tick"]*(i+2)+["stop"]},{"final_state":"idle"}))
    sweep("D05-F13",lambda m,i:({"symbols":["x"]*(i+3)},{"final_state":"B" if (i+3)%2 else "A","outputs":[j%2 for j in range(i+3)]}))
    sweep("D05-F14",lambda m,i:({"symbols":["x"]*(i+2)},{"final_state":"B" if (i+2)%2 else "A","outputs":[j%2 for j in range(i+3)]}))
    sweep("D05-F17",lambda m,i:({"data":[1]*(i+2),"outputs":[0]*(i+2)},{"hold_cycles":i+2}))
    sweep("D05-F18",lambda m,i:({"data":list(range(1,i+3)),"reset":[False,True]+[False]*i,"clock":[True]*(i+2)},{"final":i+2,"reset_value":0}))
    sweep("D05-F19",lambda m,i:({"assignments":[1,None]*(i+2)},{"latch_required":True,"missing":i+2}))
    sweep("D05-F20",lambda m,i:({"operations":[{"id":f"o{j}","deps":[] if j==0 else [f"o{j-1}"],"cycles":2} for j in range(i+2)]},{"makespan":2*(i+2)}))
    # NoC, arbitration, queueing, memory, architecture capacity.
    sweep("D06-F01",lambda m,i:({"arrivals":[0]*(i+2),"service":[2]*(i+2)},{"final_cycle":2*(i+2),"total_wait":(i+2)*(i+1)}))
    sweep("D06-F03",lambda m,i:({"hops":3,"flits":i+2,"cycles":i+10,"sink_ready":[True]*(i+10)},{"delivered":float(i+2),"complete":True}))
    sweep("D06-F06",lambda m,i:({"requests":[0]*(i+2),"cycles":i+3},{"grants":i+2,"completed":True}))
    sweep("D06-F07",lambda m,i:({"requests":[[1,1,1]]*(i+2)},{"grants":[j%3 for j in range(i+2)]}))
    sweep("D06-F09",lambda m,i:({"requests":[[0,1,1]]*(i+2)},{"grants":[1]*(i+2)}))
    sweep("D06-F10",lambda m,i:({"credits":i+2,"flits":i+2,"cycles":i+4},{"sent":i+2,"stalled_cycles":0}))
    sweep("D06-F11",lambda m,i:({"addresses":[0,4]*(i+2)},{"hits":2*(i+2)-2,"misses":2}))
    sweep("D06-F12",lambda m,i:({"events":[[0,"R"],[1,"R"]]+[[0,"W"],[1,"R"]]*(i+2)},{"invalidations":i+2,"final_state":"SS"}))
    sweep("D06-F13",lambda m,i:({"arrivals":list(range(i+2)),"rows":[1]*(i+2)},{"finish":5+2*(i+1),"row_hits":i+1}))
    boundary("D06-F15",lambda m,i:({"area_limit":2.+(i+.25)*.2},{"area":5.,"power":5.,"fits":2+(i+.25)*.2>=5.}))
    # Synthesis and FPGA fixtures.
    sweep("D07-F01",lambda m,i:({"net":net_chain(i+2)},{"equivalent":True,"minterms":1}))
    sweep("D07-F03",lambda m,i:({"net":net_chain(i+2)},{"equivalent":True,"truth_vectors":4.}))
    sweep("D07-F05",lambda m,i:({"terms":[["a","b"]+[f"x{j}" for j in range(i+2)],["a","c"]+[f"x{j}" for j in range(i+2)] ]},{"factored":True,"common":" & ".join(sorted(["a"]+[f"x{j}" for j in range(i+2)]))}))
    sweep("D07-F08",lambda m,i:({"stages":2*(i+2)},{"delay":1.5*(i+2)}))
    sweep("D07-F10",lambda m,i:({"sinks":i+40,"max_fanout":2},{"buffers":sum(math.ceil((i+40)/2**j) for j in range(1,math.ceil(math.log2(i+40)))),"levels":math.ceil(math.log2(i+40))}))
    sweep("D07-F16",lambda m,i:({"operands":[0,15]*(i+2)+[0],"active":[True,False]*(i+2)+[True]},{"isolated_toggles":0,"original_toggles":8*(i+2)}))
    sweep("D07-F17",lambda m,i:({"intervals":[[j,j+2] for j in range(i+2)]},{"units":2}))
    sweep("D07-F20",lambda m,i:({"net":net_chain(i+2),"changed":["g0"]},{"affected":float(i+2)}))
    sweep("D08-F02",lambda m,i:({"functions":[{"name":f"f{j}","inputs":[f"a{j}",f"b{j}",f"c{j}"]} for j in range(i+2)]},{"sites":i+2}))
    sweep("D08-F03",lambda m,i:({"luts":[{"name":f"f{j}","inputs":[f"a{j}",f"b{j}",f"c{j}"]} for j in range(i+2)]},{"clbs":i+2}))
    sweep("D08-F08",lambda m,i:({"loads":[2]*(i+2),"regions":i+2,"capacity":4},{"placed":i+2}))
    sweep("D08-F10",lambda m,i:({"bank_capacity":[i+2,4],"pins":[[0,1.8]]*(i+2)+[[1,3.3]]},{"legal":True}))
    sweep("D08-F12",lambda m,i:({"anchors":[[float(j),0.] for j in range(i+2)],"sites":[[float(j),0.] for j in range(i+2)],"weights":[1.]*(i+2)},{"cost":0.,"assigned":i+2}))
    sweep("D08-F13",lambda m,i:({"edges":[[str(j),str(j+1),1.] for j in range(i+2)],"source":"0","sink":str(i+2)},{"total_cost":float(i+2)}))
    sweep("D08-F15",lambda m,i:({"rows":i+4,"cols":i+4,"regions":[[0,0,2,2],[2,0,i+2,2]]},{"legal":True}))
    # Placement and routing reference instances.
    _register_layout_and_physics(sweep, boundary)


def _register_layout_and_physics(sweep: '_EDAAny', boundary: '_EDAAny') -> None:
    boundary("D09-F01",lambda m,i:({"a":[float(i+2),3.],"b":[4.,2.]},{"area":3.*(i+6)}))
    boundary("D09-F02",lambda m,i:({"sizes":{"A":[float(i+2),1.],"B":[3.,2.]}},{"width":float(i+5),"height":2.}))
    boundary("D09-F06",lambda m,i:({"anchors":{"L":[0.,0.],"R":[float(i+2)+.25,2.]}},{"first_x":(i+2.25)/2,"first_y":1.}))
    sweep("D09-F08",lambda m,i:({"density":[[float(i+2)]*3]*3},{"max_force":0.,"mean_potential":0.}))
    boundary("D09-F11",lambda m,i:({"points":{"a":[0,0],"b":[i+3,4],"c":[1,2]}},{"hpwl":i+7}))
    boundary("D09-F13",lambda m,i:({"positions":[[0.,0.],[float(i+2),2.]],"width":float(i+2),"capacity":float(i+5)},{"total_demand":float(i+4),"overflow":0.}))
    sweep("D09-F14",lambda m,i:({"anchors":[[float(j),0.] for j in range(i+2)],"sites":[[float(j),0.] for j in range(i+2)],"cell_regions":["A"]*(i+2),"site_regions":["A"]*(i+2)},{"cost":0.,"placed":i+2}))
    sweep("D09-F17",lambda m,i:({"widths":{f"a{j}":1 for j in range(i+2)},"targets":{f"a{j}":[j,0] for j in range(i+2)},"sites":i+2},{"placed":i+2,"overlap":False}))
    sweep("D09-F18",lambda m,i:({"targets":[float(2*j) for j in range(i+2)],"widths":[2]*(i+2),"row_width":2*(i+2)},{"legal":True,"total_displacement":0.}))
    sweep("D09-F20",lambda m,i:({"sizes":[[i+2,1],[1,1]],"columns":i+3,"rows":1},{"legal":True}))
    boundary("D10-F08",lambda m,i:({"rows":i+4,"cols":4,"goal":[i+3,3],"old_path":[[j,0] for j in range(i+4)]+[[i+3,k] for k in range(1,4)]}, {"length":float(i+6),"rerouted":True}))
    boundary("D10-F09",lambda m,i:({"goal":[i+2,3]},{"length":i+5}))
    boundary("D10-F10",lambda m,i:({"goal":[float(i+5),0.]},{"length":float(i+7)}))
    boundary("D10-F13",lambda m,i:({"length":i+10,"target":i+16},{"length":float(i+16),"mismatch":0.}))
    boundary("D10-F14",lambda m,i:({"length":i+10},{"shields":2.,"min_spacing":float(m.defaults["spacing"])}))
    boundary("D10-F16",lambda m,i:({"resistances":[float(i+100),200.]},{"delay_s":(i+100)*3e-12+200*2e-12}),atol=1e-18)
    boundary("D10-F17",lambda m,i:({"sink_b":[float(i+4),0.]},{"skew":0.,"total_length":float(i+4)}))
    # Timing and power.
    boundary("D11-F01",lambda m,i:({"edges":[["a","b",1.],["a","c",2.],["b","y",float(i+4)],["c","y",1.]]},{"arrival_ns":float(i+5)}))
    boundary("D11-F08",lambda m,i:({"query":[1.+(i+.25)/21,3.]},{"delay":2.+2*(i+.25)/21}))
    boundary("D11-F10",lambda m,i:({"resistances":[float(i+100),200.]},{"delay_s":(i+100)*3e-12+200*2e-12}),atol=1e-18)
    boundary("D11-F12",lambda m,i:({"scenarios":[{"name":"slow","arrival":float(i+8),"required":float(i+10)},{"name":"fast","arrival":5.,"required":6.}]},{"worst_slack":1.,"all_pass":True}))
    sweep("D11-F15",lambda m,i:({"means":[1.]*(i+2),"sigmas":[.2]*(i+2)},{"mean_ns":float(i+2),"sigma_ns":.2*math.sqrt(i+2)}))
    sweep("D12-F05",lambda m,i:({"bits":[0,1]*(i+2)+[0]},{"rising_activity":.5}))
    boundary("D12-F07",lambda m,i:({"probabilities":{"a":i/41,"b":.5,"c":.5}},{"first_output_probability":.5+.25*i/41}))
    sweep("D12-F10",lambda m,i:({"states":["ON","RETENTION","OFF","ON"]*(i+2)},{"legal":True}))
    boundary("D12-F18",lambda m,i:({"current":.01*(i+.25)},{"feasible":True}))
    sweep("D12-F20",lambda m,i:({"points":[[float(j+1),2.*(i+2-j)/(i+2),3.] for j in range(i+2)]+[[100.,100.,4.]],"max_delay":3.},{"pareto_count":float(i+2)}))
    # RF, EM, thermal and structures.
    boundary("D13-F12",lambda m,i:({"transmissions":[i/41,.8]},{"s21":.8*i/41}))
    boundary("D13-F15",lambda m,i:({"real":[1.+(1+i/40)/(1+f*f) for f in m.defaults["frequencies"]],"imag":[-(1+i/40)*f/(1+f*f) for f in m.defaults["frequencies"]]},{"rmse":0.}),atol=1e-10)
    boundary("D14-F12",lambda m,i:({"inductance":[[4e-7*(1+i/40),0.],[0.,4e-7*(1+i/40)]]},{"min_velocity":1/math.sqrt(4e-7*(1+i/40)*1e-10)}))
    boundary("D14-F18",lambda m,i:({"half_width":(2+i*.05)*1e-6},{"guided":True}))
    sweep("D14-F10",lambda m,i:({"cells":i+22,"steps":i+2,"source":2},{"peak_cell":float(i+4),"energy":1.}))
    boundary("D15-F09",lambda m,i:({"viscosity":.0155+i*.001},{"relative_error":0.}),atol=1e-5)
    boundary("D17-F11",lambda m,i:({"cycles":[float(i+100),200.]},{"damage":(i+300)/1000}))
    boundary("D17-F12",lambda m,i:({"cycles":[float(i+100),200.]},{"damage":(i+300)/1000}))
    boundary("D17-F19",lambda m,i:({"query":i/41},{"prediction":(i/41)**2}))
    # Geometry and meshes.
    boundary("D18-F01",lambda m,i:({"cells":{"TOP":{"rects":[],"instances":[{"cell":"SUB","offset":[2,3]}]},"SUB":{"rects":[{"layer":1,"box":[0,0,i+2,1]}],"instances":[]}}},{"rectangles":1.,"area":float(i+2)}))
    boundary("D18-F02",lambda m,i:({"a":[[0.,0.,float(i+2),2.]],"b":[[1.,1.,float(i+3),3.]]},{"area":float(3*i+7)}))
    boundary("D18-F04",lambda m,i:({"size_a":[.002,.002,.002],"size_b":[.002,.002,.002],"offset":[.00002*i,0.,0.]},{"volume_m3":(.002+.00002*i)*.002*.002}),atol=1e-16)
    boundary("D18-F09",lambda m,i:({"vertices":[[0.,0.,0.],[float(i+2),0.,0.],[0.,1.,0.],[0.,0.,1.]]},{"children":2.,"volume":(i+2)/6}))
    boundary("D18-F10",lambda m,i:({"tolerance":.0002+i*.00001},{"unique":2}))
    boundary("D18-F12",lambda m,i:({"query":[.5,.5,.5,1.105+i*.02,1.105+i*.02,1.105+i*.02]},{"matches":1}))
    boundary("D18-F14",lambda m,i:({"thicknesses":[1.+i/10,1.]},{"effective_epsilon":(2+i/10)/((1+i/10)/2+1/4)}))
    boundary("D18-F24",lambda m,i:({"conductivities":[float(i+10),20.]},{"k_through":2/(1/(i+10)+1/20),"k_in_plane":(i+30)/2}))
    # Verification, coverage, assertions, graph verification.
    sweep("D16-F04",lambda m,i:({"bins":[f"b{j}" for j in range(i+3)],"observed":[f"b{j}" for j in range(i+2)]},{"coverage":(i+2)/(i+3)}))
    sweep("D16-F05",lambda m,i:({"request":[1,0]*(i+2),"ack":[0,1]*(i+2)},{"violations":0,"pending":0}))
    sweep("D16-F09",lambda m,i:({"edges":[[j,j+1] for j in range(i+2)]+[[i+2,i+2]],"initial":0,"bad":[i+3]},{"safe":True,"reachable":i+3}))
    sweep("D16-F12",lambda m,i:({"crossings":[["a","b",2]]*(i+2)+[["a","b",0]]},{"unsafe":1}))
    sweep("D16-F13",lambda m,i:({"crossings":[["r1","r2",False]]*(i+2)+[["r1","r1",False]]},{"unsafe":i+2}))
    sweep("D16-F19",lambda m,i:({"rectangles":[[float(3*j),0.,float(3*j)+.5,2.] for j in range(i+2)]},{"violations":i+2}))
    # ML constructed targets, independent known solutions and grouped holdout.
    boundary("D19-F01",lambda m,i:({"y":[float(1+(i+2)*j) for j in range(6)]},{"first_prediction":float(1+6*(i+2)),"heldout_mae":0.}))
    for fid in ("D19-F05","D19-F06","D19-F07","D19-F09"):
        boundary(fid,lambda m,i:({"y":[float(i+2)+.25]*6},{"first_prediction":float(i+2)+.25}))
    boundary("D19-F15",lambda m,i:({"x":[[float(j),float(i+1)*j] for j in range(4)]},{"explained_fraction":1.}))
    sweep("D19-F17",lambda m,i:({"x":[[0.]]*(i+2)+[[10.]]*(i+2)},{"inertia":0.}))
    boundary("D19-F18",lambda m,i:({"grid":[float(i+j) for j in range(5)],"target":float(i+2)},{"best_x":float(i+2),"best_objective":0.}))
    sweep("D19-F22",lambda m,i:({"objectives":[[float(j),float(i+2-j)] for j in range(i+2)]+[[100.,100.]],"keep":i+2},{"first_front":float(i+2)}))
    # Agent orchestration: actual graph sizes, coverage and explicit intended checks.
    sweep("D20-F03",lambda m,i:({"request":[1,0]*(i+2),"ack":[0,1]*(i+2)},{"violations":0,"pending":0,"passed":True}))
    sweep("D20-F06",lambda m,i:({"edges":[[f"n{j}",f"n{j+1}"] for j in range(i+2)],"source":"n0","target":f"n{i+2}"},{"found":True,"hops":i+2}))
    sweep("D20-F08",lambda m,i:({"tasks":[{"id":f"t{j}","deps":[] if j==0 else [f"t{j-1}"],"tool":"check"} for j in range(i+2)],"budget":i+2},{"tasks":float(i+2),"complete":True}))
    sweep("D20-F10",lambda m,i:({"required":[f"e{j}" for j in range(i+2)],"present":[f"e{j}" for j in range(i+1)]},{"completeness":(i+1)/(i+2)}))


