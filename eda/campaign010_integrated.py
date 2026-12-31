"""Independent discrete and coupled reference designs for model-first coverage.

Each recipe changes a real graph, workload, resource restriction or numerical
control; none alters a mere identifier to simulate another model.
"""
from typing import Any as _EDAAny
import math
from .campaign009 import net_chain

def register(case: '_EDAAny') -> None:
    def c(f: '_EDAAny',p: '_EDAAny',fn: '_EDAAny',rtol: 'float'=1e-7,atol: 'float'=1e-12) -> None:case(f,p,fn,rtol,atol)
    def composed(n: '_EDAAny') -> '_EDAAny':
        # AND chain -> OR with independent third input, equivalent to (a&b)|c.
        net=net_chain(n);net["inputs"].append("c")
        net["gates"].append({"id":"y","op":"OR","args":[f"g{n-1}","c"]});net["outputs"]=["y"];return net
    def pairterms(s: '_EDAAny') -> 'list[_EDAAny]':
        # Two truth minterms differing in the last input; all other bits fixed.
        return [2*s,2*s+1]
    def expression(s: '_EDAAny',op: '_EDAAny') -> '_EDAAny':
        names=list("abcdef")
        if op=="sop":
            def term(n: '_EDAAny') -> '_EDAAny':return "("+" & ".join(x if (n>>(5-j))&1 else "~"+x for j,x in enumerate(names))+")"
            return " | ".join(term(n) for n in pairterms(s))
        def maxterm(n: '_EDAAny') -> '_EDAAny':return "("+" | ".join("~"+x if (n>>(5-j))&1 else x for j,x in enumerate(names))+")"
        return " & ".join(maxterm(n) for n in pairterms(s))
    # Boolean composition, truth tables and alternate control conditions.
    c("D05-F01","P09",lambda m,s:({"net":composed(s+3)},{"minterms":5}))
    c("D05-F02","P08",lambda m,s:({"inputs":list("abcdef"),"minterms":pairterms(s)},{"expression":expression(s,"sop")}))
    c("D05-F03","P08",lambda m,s:({"inputs":list("abcdef"),"minterms":[j for j in range(64) if j not in pairterms(s)]},{"expression":expression(s,"pos")}))
    c("D05-F05","P09",lambda m,s:({"inputs":list("abcdef"),"minterms":pairterms(s)},{"equivalent":True,"minterms":2}))
    c("D05-F06","P08",lambda m,s:({"width":6,"ones":pairterms(s),"dont_cares":[]},{"cubes":1.,"equivalent":True}))
    c("D05-F07","P08",lambda m,s:({"variables":list("abcdef"),"bits":[int(i in pairterms(s)) for i in range(64)]},{"nonterminal_nodes":5}))
    c("D05-F08","P09",lambda m,s:({"net":composed(s+3)},{"and_nodes":s+4}))
    c("D05-F09","P09",lambda m,s:({"inputs":{"a":1,"b":1,"c":0},"nodes":[{"id":"x","op":"MAJ","args":["a","b","c"]}]+[{"id":f"g{j}","op":"XOR","args":["x" if j==0 else f"g{j-1}","a"]} for j in range(s+2)],"output":f"g{s+1}"},{"output":float((s+3)%2)}))
    c("D05-F10","P08",lambda m,s:({"op":"OR","values":["0"]*(s+2)+["X","0"]},{"output":"X"}))
    c("D05-F10","P04",lambda m,s:({"op":"XOR","values":["1"]*(s+2)+["0"]},{"output":str((s+2)%2)}))
    c("D05-F11","P09",lambda m,s:({"net":composed(s+3),"values":{"a":0,"b":1,"c":1}},{"first_output":1}))
    c("D05-F12","P09",lambda m,s:({"events":["start","tick","stop"]*(s+2)},{"final_state":"idle"}))
    c("D05-F13","P08",lambda m,s:({"symbols":["x"]*(s+3),"table":{"A":{"x":["B",s+2]},"B":{"x":["A",s+3]}}},{"outputs":[s+2+(j%2) for j in range(s+3)],"final_state":"B" if (s+3)%2 else "A"}))
    c("D05-F14","P08",lambda m,s:({"symbols":["x"]*(s+3),"outputs":{"A":s+2,"B":s+3}},{"outputs":[s+2+(j%2) for j in range(s+4)],"final_state":"B" if (s+3)%2 else "A"}))
    c("D05-F15","P08",lambda m,s:({"width":8,"inputs":[s+2,9,11],"enables":[True,False,True],"resets":[False,False,False]},{"final":s+13}))
    c("D05-F15","P09",lambda m,s:({"width":8,"inputs":[s+2,9,11],"enables":[True]*3,"resets":[False,True,False]},{"final":11}))
    c("D05-F16","P04",lambda m,s:({"width":8,"a":s+15,"b":3,"c":2},{"output":2*(s+18)}))
    c("D05-F16","P08",lambda m,s:({"width":8,"a":230+s,"b":9,"c":3},{"output":((239+s)*3)%256}))
    c("D05-F16","P09",lambda m,s:({"width":10,"a":700+s,"b":200,"c":5},{"output":((900+s)*5)%1024}))
    c("D05-F18","P08",lambda m,s:({"data":list(range(1,s+4)),"reset":[False,True]+[False]*(s+1),"clock":[True,False]+[True]*(s+1),"asynchronous":True},{"final":s+3,"reset_value":0}))
    c("D05-F19","P08",lambda m,s:({"assignments":[1]*(s+2)+[0]},{"latch_required":False,"missing":0}))
    c("D05-F20","P09",lambda m,s:({"operations":[{"id":"a","deps":[],"cycles":s+2},{"id":"b","deps":["a"],"cycles":3},{"id":"c","deps":["a"],"cycles":2},{"id":"d","deps":["b","c"],"cycles":4}]},{"makespan":s+9}))
    # Transactions, interconnect and caches.
    c("D06-F01","P08",lambda m,s:({"arrivals":[3*j for j in range(s+2)],"service":[2]*(s+2)},{"final_cycle":3*(s+1)+2,"total_wait":0}))
    c("D06-F01","P09",lambda m,s:({"arrivals":list(range(s+2)),"service":[3]*(s+2)},{"final_cycle":3*(s+2),"total_wait":(s+2)*(s+1)}))
    c("D06-F03","P08",lambda m,s:({"hops":4,"flits":s+2,"buffer":2,"cycles":s+20,"sink_ready":[False]*3+[True]*(s+17)},{"delivered":float(s+2),"complete":True}))
    c("D06-F04","P08",lambda m,s:({"rows":40,"cols":40,"src":[1,2],"dst":[s+2,3]},{"hops":s+2}))
    c("D06-F04","P09",lambda m,s:({"rows":50,"cols":50,"src":[s,3],"dst":[2*s+1,s+4]},{"hops":2*s+2}))
    c("D06-F06","P08",lambda m,s:({"requests":[j%3 for j in range(s+3)],"outputs":3,"cycles":s+4},{"grants":s+3,"completed":True}))
    c("D06-F07","P08",lambda m,s:({"requests":[[1,1,1]]*(s+3),"initial":1},{"grants":[(j+1)%3 for j in range(s+3)]}))
    c("D06-F08","P08",lambda m,s:({"weights":[2,s+2],"cycles":s+4},{"grants":[0,0]+[1]*(s+2)}))
    c("D06-F09","P08",lambda m,s:({"requests":[[0,0,1],[0,0,0]]*(s+2)},{"grants":[2,-1]*(s+2)}))
    c("D06-F10","P08",lambda m,s:({"credits":s+3,"latency":4,"flits":s+2,"cycles":s+6},{"sent":s+2,"stalled_cycles":0}))
    c("D06-F11","P08",lambda m,s:({"addresses":[0,4,8]*(s+2),"ways":3},{"hits":3*(s+2)-3,"misses":3}))
    c("D06-F11","P09",lambda m,s:({"addresses":[0,4,8]*(s+2),"ways":2},{"hits":0,"misses":3*(s+2)}))
    c("D06-F12","P08",lambda m,s:({"events":[[0,"W"],[1,"R"]]*(s+2)},{"invalidations":s+1,"final_state":"SS"}))
    c("D06-F13","P08",lambda m,s:({"arrivals":list(range(s+2)),"rows":list(range(s+2))},{"finish":5*(s+2),"row_hits":0}))
    # Synthesis and FPGA composition and resource constraints.
    c("D07-F01","P09",lambda m,s:({"net":composed(s+3)},{"equivalent":True,"minterms":5}))
    c("D07-F03","P09",lambda m,s:({"net":composed(s+3)},{"equivalent":True,"truth_vectors":8.}))
    c("D07-F04","P09",lambda m,s:({"net":composed(s+3)},{"equivalent":True,"removed":float(s+2)}))
    c("D07-F07","P09",lambda m,s:({"net":composed(s+3),"k":3},{"output_cuts":s+5}))
    c("D07-F08","P08",lambda m,s:({"stages":2*(s+2),"delay":[1.,1.25],"span":[1,2]},{"delay":1.25*(s+2)}))
    c("D07-F10","P08",lambda m,s:({"sinks":s+50,"max_fanout":3},{"buffers":sum(math.ceil((s+50)/3**j) for j in range(1,math.ceil(math.log(s+50,3)))),"levels":math.ceil(math.log(s+50,3))}))
    c("D07-F11","P08",lambda m,s:({"sinks":s+50,"max_fanout":4},{"buffers":sum(math.ceil((s+50)/4**j) for j in range(1,math.ceil(math.log(s+50,4))))}))
    c("D07-F14","P08",lambda m,s:({"output":[0]*(s+2)+[1],"transitions":[[(j+1)%(s+2),s+2] for j in range(s+2)]+[[s+2,0]]},{"states":2.}))
    c("D07-F15","P08",lambda m,s:({"enables":[True,False]*(s+2),"stable_before_edge":[False]+[True]*(2*(s+2)-1)},{"eligible":False,"saved_edges":0}))
    c("D07-F16","P08",lambda m,s:({"operands":[0,7]*(s+2)+[0],"active":[True,False]*(s+2)+[True]},{"isolated_toggles":0,"original_toggles":6*(s+2)}))
    c("D07-F17","P08",lambda m,s:({"intervals":[[j,j+3] for j in range(s+2)]},{"units":3}))
    c("D07-F20","P09",lambda m,s:({"net":composed(s+3),"changed":["g0"]},{"affected":float(s+4)}))
    c("D08-F02","P08",lambda m,s:({"functions":[{"name":f"f{j}","inputs":["a","b"]} for j in range(s+3)],"max_inputs":3},{"sites":math.ceil((s+3)/2)}))
    c("D08-F03","P08",lambda m,s:({"luts":[{"name":f"f{j}","inputs":["a","b"]} for j in range(s+3)],"luts_per_clb":3,"pins_per_clb":3},{"clbs":math.ceil((s+3)/3)}))
    c("D08-F04","P08",lambda m,s:({"width":8,"a":235+s,"b":20,"carry_in":1,"chain_length":3},{"sum":(256+s)%256,"carry_out":1,"chains":3}))
    c("D08-F05","P08",lambda m,s:({"a_width":16*(s+2),"b_width":32},{"dsp_count":2*(s+2)}))
    c("D08-F06","P08",lambda m,s:({"depth":512*(s+2),"width":72},{"blocks":2*(s+2)}))
    _register_interconnect_and_systems(c, composed)


def _register_interconnect_and_systems(c: '_EDAAny', composed: '_EDAAny') -> None:
    c("D08-F07","P08",lambda m,s:({"depth":64*(s+2),"width":16},{"luts":16*(s+2)}))
    c("D08-F08","P08",lambda m,s:({"loads":[3]*(s+2),"regions":s+2,"capacity":3},{"placed":s+2}))
    c("D08-F09","P08",lambda m,s:({"signals":{f"s{j}":[f"P{j}",f"P{j+1}"] for j in range(s+3)}},{"assigned":s+3}))
    c("D08-F10","P08",lambda m,s:({"bank_capacity":[s+3,4],"pins":[[0,1.8]]*(s+2)+[[0,3.3]]},{"legal":False}))
    c("D08-F11","P06",lambda m,s:({"rows":5,"cols":5,"nets":[[[0,0],[4,0]],[[0,4],[4,4]]],"capacity":1,"iterations":s+5,"history_weight":2.},{"overflow":0.}))
    c("D08-F12","P08",lambda m,s:({"anchors":[[float(j),0.] for j in range(s+3)],"sites":[[float(j),1.] for j in range(s+3)],"weights":[1.]*(s+3)},{"cost":float(s+3),"assigned":s+3}))
    c("D08-F13","P08",lambda m,s:({"edges":[[str(j),str(j+1),2.] for j in range(s+3)],"source":"0","sink":str(s+3)},{"total_cost":float(2*(s+3))}))
    c("D08-F14","P08",lambda m,s:({"previous":{f"p{j}":"old" for j in range(s+3)},"current":{f"p{j}":"new" for j in range(s+3)}},{"reused":0,"changed":s+3}))
    c("D08-F15","P08",lambda m,s:({"rows":s+6,"cols":s+6,"regions":[[0,0,2,2],[1,1,2,s+2]]},{"legal":False}))
    # Grid and constrained placement.
    c("D09-F08","P06",lambda m,s:({"density":[[2.]*(s+3)]*(s+3)},{"max_force":0.,"mean_potential":0.}))
    c("D09-F14","P08",lambda m,s:({"anchors":[[float(j),0.] for j in range(s+3)],"sites":[[float(j),1.] for j in range(s+3)],"cell_regions":["A"]*(s+3),"site_regions":["A"]*(s+3)},{"cost":float(s+3),"placed":s+3}))
    c("D09-F15","P08",lambda m,s:({"adjacency":[[2. if abs(x-y)==1 else 0. for y in range(s+5)] for x in range(s+5)]},{"cut_weight":2.}))
    c("D09-F17","P08",lambda m,s:({"widths":{f"a{j}":2 for j in range(s+3)},"targets":{f"a{j}":[2*j,0] for j in range(s+3)},"sites":2*(s+3)},{"placed":s+3,"overlap":False}))
    c("D09-F18","P08",lambda m,s:({"targets":[float(3*j) for j in range(s+3)],"widths":[3]*(s+3),"row_width":3*(s+3)},{"legal":True,"total_displacement":0.}))
    for f in ("D10-F01","D10-F02","D10-F03"):
        c(f,"P08",lambda m,s:({"rows":s+6,"cols":6,"start":[0,0],"goal":[s+5,5],"blocked":[[s+2,3]]},{"length":s+10}))
        c(f,"P09",lambda m,s:({"rows":s+6,"cols":7,"start":[1,0],"goal":[s+4,6],"blocked":[[s+2,3],[s+2,4]]},{"length":s+9}))
    c("D10-F04","P08",lambda m,s:({"terminals":[[0,0],[s+3,0],[0,2*s+3]]},{"length":float(3*s+6)}))
    c("D10-F05","P08",lambda m,s:({"terminals":[[0,0],[s+3,0],[0,2*s+3],[0,1]]},{"length":float(3*s+6),"connected":True}))
    c("D10-F07","P06",lambda m,s:({"rows":6,"cols":5,"nets":[[[0,0],[5,0]],[[0,4],[5,4]]],"capacity":1,"iterations":s+5,"history_weight":2.},{"overflow":0.}))
    c("D10-F12","P08",lambda m,s:({"start":[0,0],"goal":[s+5,0],"separation":3},{"length_mismatch":0.,"length":s+5.}))
    c("D10-F14","P09",lambda m,s:({"length":s+12,"spacing":3,"channel_width":8},{"shields":2.,"min_spacing":3.}))
    c("D10-F15","P08",lambda m,s:({"allowed":[[0]]*(s+3),"costs":[[1.5,10.]]*(s+3),"via_cost":4.},{"cost":1.5*(s+3),"vias":0.}))
    c("D11-F15","P07",lambda m,s:({"means":[1.]*(s+3),"sigmas":[.3]*(s+3)},{"mean_ns":float(s+3),"sigma_ns":.3*math.sqrt(s+3)}))
    c("D12-F05","P08",lambda m,s:({"bits":[0,0,1,1]*(s+2)+[0]},{"rising_activity":.25}))
    c("D12-F10","P08",lambda m,s:({"states":["ON","OFF"]*(s+2)+["ON"],"preserve":False},{"legal":True}))
    c("D12-F20","P08",lambda m,s:({"points":[[float(j+1),float(j+1),3.] for j in range(s+3)],"max_delay":float(s+3)},{"pareto_count":1.}))
    # Exact verification cases with changed constraints, data composition and
    # both positive and negative tests.
    c("D16-F02","P09",lambda m,s:({"net":composed(s+3),"vectors":[{"a":0,"b":0,"c":0},{"a":0,"b":1,"c":1}]},{"final_first_output":1}))
    c("D16-F03","P07",lambda m,s:({"width":8,"weight":4,"count":s+22,"seed":s+100},{"valid":s+22,"unique":s+22}))
    c("D16-F04","P08",lambda m,s:({"bins":[f"b{j}" for j in range(s+3)],"observed":[f"b{j}" for j in range(s+3)]},{"coverage":1.}))
    c("D16-F05","P08",lambda m,s:({"request":[1,0,0]*(s+2),"ack":[0,0,1]*(s+2),"bound":2},{"violations":0,"pending":0}))
    c("D16-F06","P06",lambda m,s:({"transitions":{"A":["B"],"B":["B"],"C":["C"]},"initial":"A","bad":["C"],"depth":s+3},{"safe_within_bound":True}))
    c("D16-F08","P09",lambda m,s:({"transitions":{**{f"s{j}":[f"s{(j+1)%(s+3)}","bad"] if j==0 else [f"s{(j+1)%(s+3)}"] for j in range(s+3)},"bad":["bad"]},"initial":["s0"],"invariant":[f"s{j}" for j in range(s+3)],"bad":["bad"]},{"proven":False}))
    c("D16-F09","P08",lambda m,s:({"edges":[[j,j+1] for j in range(s+3)],"initial":0,"bad":[s+3]},{"safe":False,"reachable":s+4}))
    c("D16-F10","P09",lambda m,s:({"left":composed(s+3),"right":composed(s+4)},{"equivalent":True,"checked":8}))
    c("D16-F12","P08",lambda m,s:({"crossings":[["a","b",0]]*(s+3)},{"unsafe":s+3}))
    c("D16-F13","P08",lambda m,s:({"crossings":[["r1","r2",True]]*(s+3)},{"unsafe":0}))
    c("D16-F14","P09",lambda m,s:({"net":composed(s+3),"site":"y","stuck":0},{"detected_vectors":5}))
    c("D16-F15","P09",lambda m,s:({"net":composed(s+3),"first":{"a":0,"b":1,"c":0},"second":{"a":1,"b":1,"c":0},"fault_node":"g0"},{"detected":True}))
    for f in ("D16-F16","D16-F17"):
        c(f,"P09",lambda m,s:({"net":composed(s+3),"fault_net":"g0","stuck":0},{"detected":True}))
    c("D16-F18","P08",lambda m,s:({"flops":[f"q{j}" for j in range(4*s+3)],"chains":4},{"max_length":s+1,"min_length":s}))
    c("D16-F19","P08",lambda m,s:({"rectangles":[[float(3*j),0.,float(3*j)+1.,2.] for j in range(s+3)]},{"violations":0}))
    c("D18-F16","P08",lambda m,s:({"count":s+4,"pitch":.002,"width":.001},{"span_m":(s+3)*.002+.001,"clearance_m":.001}),atol=1e-15)
    # Model learning and AI orchestration with actual data and constraints.
    c("D19-F10","P06",lambda m,s:({"iterations":650+5*s,"samples":120},{"test_rmse_lt_01":True}))
    c("D19-F12","P07",lambda m,s:({"seed":100+s,"size":9},{"test_mse_lt_1e_10":True}))
    c("D19-F13","P07",lambda m,s:({"seed":100+s,"nodes":90},{"max_error_lt_01":True}))
    c("D19-F14","P07",lambda m,s:({"seed":100+s,"samples":120},{"test_mse_lt_1e_10":True}))
    c("D19-F16","P07",lambda m,s:({"seed":100+s,"x":[[.01*j] for j in range(4)]+[[150.]]},{"anomalies":1}))
    c("D19-F17","P08",lambda m,s:({"x":[[0.]]*(s+3)+[[10.],[10.]],"clusters":2},{"inertia":0.}))
    c("D19-F22","P08",lambda m,s:({"objectives":[[float(j+1),float(j+1)] for j in range(s+3)],"keep":s+3},{"first_front":1.}))
    c("D19-F25","P07",lambda m,s:({"seed":100+s,"episodes":400},{"goal_reached":True}))
    c("D20-F01","P08",lambda m,s:({"documents":[{"id":"A","text":"clock timing analysis","allowed":True,"revision":"r2"}]+[{"id":f"X{j}","text":"clock timing confidential","allowed":True,"revision":"r2"} for j in range(s+3)],"revision":"r1"},{"sources":0.,"abstained":True}))
    c("D20-F03","P08",lambda m,s:({"request":[1,0,0]*(s+2),"ack":[0,0,1]*(s+2),"bound":2},{"violations":0,"pending":0,"passed":True}))
    c("D20-F04","P09",lambda m,s:({"net":composed(s+3)},{"vectors":8,"input_coverage":1.}))
    c("D20-F05","P08",lambda m,s:({"records":[{"id":"RUN-A","text":"thermal residual above tolerance"}]+[{"id":f"R{j}","text":"digital simulation complete"} for j in range(s+3)],"query":"absent topic"},{"top_id":None,"matches":0}))
    c("D20-F06","P09",lambda m,s:({"edges":[[f"n{j}",f"n{j+1}"] for j in range(s+3)]+[["n0","alternate"],["alternate",f"n{s+3}"]],"source":"n0","target":f"n{s+3}"},{"found":True,"hops":2}))
    c("D20-F08","P09",lambda m,s:({"tasks":[{"id":"design","deps":[],"tool":"propose"}]+[{"id":f"v{j}","deps":["design"],"tool":"check"} for j in range(s+2)]+[{"id":"final","deps":[f"v{j}" for j in range(s+2)],"tool":"check"}],"budget":s+4},{"tasks":float(s+4),"complete":True}))
    c("D20-F10","P09",lambda m,s:({"required":[f"e{j}" for j in range(s+3)],"present":[f"e{j}" for j in range(s+3)]},{"completeness":1.}))


