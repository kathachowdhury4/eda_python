"""Further checkpoint 009 cases for graph, circuit, verification and ML families."""
from typing import Any as _EDAAny
import math
from .campaign009 import net_chain

def register(case: '_EDAAny') -> None:
    def sweep(fid: '_EDAAny',fn: '_EDAAny',rtol: 'float'=1e-7,atol: 'float'=1e-12,profiles: 'tuple[_EDAAny, ...]'=("P05","P10")) -> None:
        for band,pid in enumerate(profiles):
            case(fid,pid,lambda m,s,fn=fn,band=band:fn(m,s+20*band),rtol,atol)
    def bound(fid: '_EDAAny',fn: '_EDAAny',rtol: 'float'=1e-7,atol: 'float'=1e-12) -> None:
        sweep(fid,fn,rtol,atol,("P08","P10"))
    # Monte Carlo transport: independently expected population mean with a six-sigma
    # relative tolerance (N=10,000), varying nonzero speed and seed. This is NOT
    # calibration or a deterministic exact solution.
    sweep("D01-F07",lambda m,i:({"speed":1e4*(i+1),"seed":100+i},{"mean_displacement_m":1e-8*(i+1),"mean_time_s":1e-12}),rtol=.06,atol=1e-16,profiles=("P07","P10"))
    bound("D03-F17",lambda m,i:({"vd":.005*i},{"drain_a":1e-6*(math.log1p(math.exp(.7*.5/(2*8.617333262145e-5*300)))**2-math.log1p(math.exp((.7*.5-.005*i)/(2*8.617333262145e-5*300)))**2)}),rtol=1e-6,atol=1e-14)
    bound("D04-F22",lambda m,i:({"threshold":.201+i*.01},{"first_crossing":-math.log1p(-(.201+i*.01)),"crossings":2}),atol=1e-10)
    # Multi-gate Boolean operations: chain of XOR-majority nodes has a real
    # different graph size per case; analytically the value alternates.
    sweep("D05-F09",lambda m,i:({"inputs":{"a":1,"b":1,"c":0},"nodes":[{"id":f"g{j}","op":"XOR","args":["c" if j==0 else f"g{j-1}","a"]} for j in range(i+2)],"output":f"g{i+1}"},{"output":float((i+2)%2)}))
    # Single implicant truth table with six inputs, 40 distinct singleton minterms.
    def singleton(m: '_EDAAny',i: '_EDAAny') -> 'tuple[_EDAAny, ...]':
        names=list("abcdef");bits=[(i>>j)&1 for j in reversed(range(6))]
        return {"inputs":names,"minterms":[i]},{"expression":"("+" & ".join(n if b else "~"+n for n,b in zip(names,bits))+")"}
    sweep("D05-F02",singleton)
    def canonical_pos(m: '_EDAAny',i: '_EDAAny') -> 'tuple[_EDAAny, ...]':
        names=list("abcdef");bits=[(i>>j)&1 for j in reversed(range(6))]
        return {"inputs":names,"minterms":[j for j in range(64) if j!=i]},{"expression":"("+" | ".join("~"+n if b else n for n,b in zip(names,bits))+")"}
    sweep("D05-F03",canonical_pos)
    # A cover with exactly one on-set minterm always needs exactly one cube.
    sweep("D05-F06",lambda m,i:({"width":6,"ones":[i],"dont_cares":[]},{"cubes":1.,"equivalent":True}))
    # Structural optimization.
    def duplicate_subnet(i: '_EDAAny') -> 'dict[str, _EDAAny]':
        gates=[{"id":f"g{j}","op":"AND","args":["a","b"]} for j in range(i+2)]
        for j in range(1,i+2):
            gates.append({"id":f"o{j}","op":"OR","args":["g0" if j==1 else f"o{j-1}",f"g{j}"]})
        return {"inputs":["a","b"],"gates":gates,"outputs":[f"o{i+1}"]}
    sweep("D07-F12",lambda m,i:({"net":duplicate_subnet(i)},{"removed_gates":i+1,"equivalent":True}))
    sweep("D07-F11",lambda m,i:({"sinks":i+40},{"buffers":sum(math.ceil((i+40)/3**j) for j in range(1,math.ceil(math.log(i+40,3))))}))
    bound("D07-F13",lambda m,i:({"edges_spec":[[0,1,0],[1,2,i+2]]},{"registers":float(i+2),"legal":True}))
    sweep("D07-F14",lambda m,i:({"output":[0]*(i+2)+[1],"transitions":[[(j+1)%(i+2),i+2] for j in range(i+2)]+[[i+2,i+2]]},{"states":2.}))
    sweep("D07-F15",lambda m,i:({"enables":[True,False]*(i+2),"stable_before_edge":[True]*(2*(i+2))},{"eligible":True,"saved_edges":i+2}))
    bound("D07-F18",lambda m,i:({"fast_leak":[float(i+4),float(i+4)],"slow_leak":[1.,1.]},{"leakage":float(i+5)}))
    bound("D07-F09",lambda m,i:({"area":[.5+i/100,2.],"budget":4.},{"area":4*(.5+i/100),"delay":4.}))
    # Floorplan and graph placement.
    bound("D09-F03",lambda m,i:({"sizes":[[i+2,1],[1,2],[2,1]]},{"area":float((i+3)*2)}))
    sweep("D09-F04",lambda m,i:({"sizes":[[i+2,1],[1,2],[1,1]],"columns":i+3},{"height":2.}))
    bound("D09-F05",lambda m,i:({"width":5.+i*.1},{"in_bounds":True}))
    bound("D09-F07",lambda m,i:({"width":5.+i*.1},{"in_bounds":True}))
    sweep("D09-F15",lambda m,i:({"adjacency":[[1. if abs(x-y)==1 else 0. for y in range(i+4)] for x in range(i+4)]},{"cut_weight":1.}))
    sweep("D09-F16",lambda m,i:({"vertices":2*(i+2),"nets":[[2*j,2*j+1] for j in range(i+2)],"partition":[j%2 for j in range(2*(i+2))],"imbalance":2,"passes":4},{"cut":0.}))
    bound("D09-F19",lambda m,i:({"positions":[[0.,0.],[float(i+3),0.],[1.,0.]]},{"hpwl":1.}))
    # Routing and parasitic constraints.
    bound("D10-F06",lambda m,i:({"edge_specs":[[0,1,1.,1.+i/100],[1,2,1.,1.],[0,2,1.,3.]]},{"cost":2+i/100,"flow_conservation_error":0.}))
    for f in ("D08-F11","D10-F07"):
        sweep(f,lambda m,i:({"rows":i+4,"cols":4,"nets":[[[0,0],[i+3,0]],[[0,3],[i+3,3]]]},{"overflow":0.}))
    bound("D10-F11",lambda m,i:({"options":[{"name":"a","r":1.,"c":2.,"cost":1.,"max_i":.01},{"name":"b","r":.5,"c":1.,"cost":2.+i/10,"max_i":.1}]},{"selected":"b","score":3.5+i/10}))
    sweep("D10-F15",lambda m,i:({"allowed":[[1]]*(i+2),"costs":[[1.,2.]]*(i+2)},{"cost":float(2*(i+2)),"vias":0.}))
    bound("D10-F19",lambda m,i:({"lower":[i*.1],"upper":[i*.1+1.]},{"max_skew":i*.1}))
    bound("D10-F20",lambda m,i:({"powers":[1.,2.+i/10]},{"chosen":1.,"power":2.+i/10}))
    bound("D12-F19",lambda m,i:({"crossing_penalty":.01*i},{"cost":2+.01*i}))
    # Verification. All witnesses use a transparent expected result.
    def event_delay(m: '_EDAAny',i: '_EDAAny') -> 'tuple[_EDAAny, ...]':
        t=i+3
        return {"delays":{"y":t},"events":[{"time":0,"signal":"a","value":"1"},{"time":0,"signal":"b","value":"1"},{"time":t+1,"signal":"a","value":"0"}]},{"final_output":"0","first_known_time":t,"last_event_time":2*t+1}
    bound("D16-F01",event_delay)
    sweep("D16-F02",lambda m,i:({"vectors":[{"a":0,"b":0,"c":0},{"a":1,"b":1,"c":0}]*(i+2)},{"final_first_output":1}))
    sweep("D16-F03",lambda m,i:({"width":8,"weight":4,"count":i+5},{"valid":i+5,"unique":i+5}))
    sweep("D16-F06",lambda m,i:({"transitions":{**{f"s{j}":[f"s{j+1}"] for j in range(i+2)},f"s{i+2}":[f"s{i+2}"]},"initial":"s0","bad":[f"s{i+2}"],"depth":i+2},{"safe_within_bound":False,"counterexample_depth":i+2}))
    sweep("D16-F08",lambda m,i:({"transitions":{**{f"s{j}":[f"s{(j+1)%(i+2)}"] for j in range(i+2)},"bad":["bad"]},"initial":["s0"],"invariant":[f"s{j}" for j in range(i+2)],"bad":["bad"]},{"proven":True}))
    def common_interface(n: '_EDAAny') -> '_EDAAny':
        net=net_chain(n);net["gates"][-1]["id"]="y";net["outputs"]=["y"];return net
    sweep("D16-F10",lambda m,i:({"left":common_interface(i+2),"right":common_interface(i+3)},{"equivalent":True,"checked":4}))
    def mealy(i: '_EDAAny') -> 'dict[_EDAAny, _EDAAny]':
        return {f"s{j}":{"x":[f"s{(j+1)%(i+2)}",j%2]} for j in range(i+2)}
    sweep("D16-F11",lambda m,i:({"left":mealy(i),"right":mealy(i),"initial_left":"s0","initial_right":"s0"},{"equivalent":True,"reachable_pairs":i+2}))
    sweep("D16-F14",lambda m,i:({"net":net_chain(i+2),"site":f"g{i+1}","stuck":0},{"detected_vectors":1}))
    sweep("D16-F15",lambda m,i:({"net":net_chain(i+2),"first":{"a":0,"b":1},"second":{"a":1,"b":1},"fault_node":"g0"},{"detected":True}))
    for f in ("D16-F16","D16-F17"):
        sweep(f,lambda m,i:({"net":net_chain(i+2),"fault_net":"g0","stuck":0},{"detected":True}))
    # Exact geometry scaling: same cross-section aspect ratio implies same
    # quasi-static impedance, compare to explicit closed-form approximation.
    z=60/math.sqrt(2.5+1.5/math.sqrt(13))*math.log(8.25)
    sweep("D18-F17",lambda m,i:({"width":.0002*(1+i/20),"height":.0002*(1+i/20),"gap":.0002*(1+i/20)},{"positive_impedance":True,"single_ended_ohm":z,"differential_ohm":2*z*(1-.48*math.exp(-.96))}))
    # ML inference and optimization against known structured targets.
    bound("D19-F11",lambda m,i:({"features":[[float(i+2),0.],[0.,1.]]},{"first_embedding":float(i+2)}))
    sweep("D19-F16",lambda m,i:({"x":[[.01*j] for j in range(4)]+[[100.+i]]},{"anomalies":1}))
    bound("D19-F20",lambda m,i:({"constraint_means":[5.+i/10,-5.]},{"selected_index":1}))
    bound("D19-F21",lambda m,i:({"target":[.101+i*.01,-.5]},{"near_optimum":True}))
    bound("D19-F23",lambda m,i:({"target":[.101+i*.01,-.5]},{"near_optimum":True}))
    bound("D19-F24",lambda m,i:({"grid":[float(i+j) for j in range(5)],"target":float(i+2)},{"best_x":float(i+2),"best_objective":0.}))
    # Real access-control or retrieval cases, not fabricated numerical models.
    sweep("D20-F01",lambda m,i:({"documents":[{"id":"A","text":"clock timing analysis","allowed":True,"revision":"r1"}]+[{"id":f"X{j}","text":"clock timing confidential","allowed":False,"revision":"r1"} for j in range(i+2)]},{"sources":1.,"abstained":False}))
    sweep("D20-F04",lambda m,i:({"net":net_chain(i+2)},{"vectors":4,"input_coverage":1.}))
    sweep("D20-F05",lambda m,i:({"records":[{"id":"RUN-A","text":"thermal residual above tolerance"}]+[{"id":f"R{j}","text":"digital simulation complete"} for j in range(i+2)]},{"top_id":"RUN-A","matches":1}))
