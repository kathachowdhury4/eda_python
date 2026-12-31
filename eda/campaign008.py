"""Checkpoint 008 independently specified scalar and structured fixture library.
This is synthetic reference evidence, not external model-card or PDK validation.
"""
from typing import Any as _EDAAny
import math, cmath
from copy import deepcopy

def register_scalar(add: '_EDAAny') -> None:
    add("D01-F02","generation","total_per_m2",lambda p:p["dx"]*(sum(p["initial"])*(1+p["dt"]/p["lifetime"])**(-p["steps"])+len(p["initial"])*p["generation"]*p["lifetime"]*(1-(1+p["dt"]/p["lifetime"])**(-p["steps"]))),rtol=1e-7)
    add("D01-F06","tau","forward_mean",lambda p:(sum(p["forward"])+sum(p["backward"]))/(2*len(p["forward"]))+(sum(p["forward"])-sum(p["backward"]))/(2*len(p["forward"]))*math.exp(-p["dt"]*p["steps"]/p["tau"]))
    add("D01-F17","traps_m2","current_a_m2",lambda p:1.602176634e-19*p["traps_m2"]/(1/p["capture"]+1/p["emission"]),atol=1e-20)
    add("D01-F18","temperature","mid_occupation",lambda p:1/(1+math.exp((p["energies"][1]-p["fermi"])/(8.617333262145e-5*p["temperature"]))))
    add("D02-F02","d0","total_dose",lambda p:sum(p["initial"])*p["dx"])
    add("D02-F03","d0","total_dose",lambda p:sum(p["concentration"])*p["dx"])
    add("D02-F09","time","thickness_m",lambda p:((p["a"]**2+4*p["b"]*p["time"])**.5-p["a"])/2,rtol=1e-5)
    add("D02-F10","ea","equivalent_seconds",lambda p:sum(t*math.exp(-p["ea"]/8.617333262145e-5*(1/T-1/p["tref"])) for T,t in zip(p["temperatures"],p["durations"])))
    add("D02-F14","thickness","outer_width_m",lambda p:p["width"]+2*p["thickness"])
    add("D03-F02","area","saturation_a",lambda p:p["area"]*p["richardson"]*p["temperature"]**2*math.exp(-p["barrier_ev"]/(8.617333262145e-5*p["temperature"])),atol=1e-20)
    add("D04-F08","v","final_v",lambda p:(4*(p["x0"]+p["dt"]*p["v"]/(p["r"]*p["c"]))/(1+p["dt"]/(p["r"]*p["c"]))-p["x0"]+2*p["dt"]*p["v"]/(p["r"]*p["c"]))/(3+2*p["dt"]/(p["r"]*p["c"])))
    add("D04-F13","high","initial_v",lambda p:(p["low"]+(p["high"]-p["low"])*math.exp(-p["period"]*(1-p["duty"])/(p["resistance"]*p["capacitance"]))*(1-math.exp(-p["period"]*p["duty"]/(p["resistance"]*p["capacitance"])))-p["low"]*math.exp(-p["period"]/(p["resistance"]*p["capacitance"])))/(1-math.exp(-p["period"]/(p["resistance"]*p["capacitance"]))))
    add("D04-F15","g0","center_gain",lambda p:1/p["g0"])
    add("D09-F12","max_weight","max_weight",lambda p:p["max_weight"]) # max cap >=1 in all tested regimes
    add("D11-F14","delay","derated_delay",lambda p:p["delay"]*1.1*1.05)
    add("D12-F09","rate","power_w",lambda p:p["rate"]*3.)
    add("D12-F16","r","first_magnitude",lambda p:abs(1/(1/complex(p["r"],2*math.pi*p["frequencies"][0]*p["l"])+complex(0,2*math.pi*p["frequencies"][0]*p["c"]))))
    add("D13-F05","v1","energy_j",lambda p:.5*(p["c1"]*p["v1"]**2+p["c2"]*p["v2"]**2+p["mutual"]*(p["v1"]-p["v2"])**2))
    add("D13-F06","length","inductance_h",lambda p:2e-7*p["length"]*(math.log(2*p["length"]/p["radius"])-1),atol=1e-18)
    add("D13-F07","l","z_magnitude",lambda p:math.sqrt(p["l"]/p["c"]))
    add("D13-F08","length","phase_rad",lambda p:p["length"]*cmath.sqrt(complex(p["r"],2*math.pi*p["f"]*p["l"])*complex(p["g"],2*math.pi*p["f"]*p["c"])).imag)
    add("D14-F04","radius","capacitance_f",lambda p:4*math.pi*8.8541878128e-12*p["radius"],rtol=.06,atol=1e-18)
    add("D14-F17","gamma","imag_epsilon",lambda p:-p["strength"]*p["w0"]/p["gamma"])
    add("D15-F19","i","temperature_k",lambda p:p["ambient"]+p["theta"]*p["r0"]*p["i"]**2/(1-p["alpha"]*p["theta"]*p["r0"]*p["i"]**2),rtol=1e-7)
    add("D17-F10","energy","cycles",lambda p:p["a"]*p["energy"]**p["b"]+p["crack_length"]/(p["c"]*p["energy"]**p["d"]))
    add("D18-F03","width","volume_m3",lambda p:p["width"]*p["depth"]*sum(l["thickness"] for l in p["layers"]),atol=1e-16)
    add("D18-F05","height","volume_m3",lambda p:p["width"]*p["depth"]*p["height"],atol=1e-16)
    add("D18-F06","height","volume_m3",lambda p:math.pi*p["radius"]**2*p["height"],atol=1e-16)
    add("D18-F25","pitch","minimum_clearance_m",lambda p:p["pitch"]-p["diameter"],atol=1e-14)

# Explicit, independently expected outputs. Profiles reflect what is actually changed.
# Every scope is limited to these specified test fixtures, no arbitrary production coverage.
STRUCTURED={}
def case(fid: '_EDAAny',pid: '_EDAAny',fn: '_EDAAny',rtol: 'float'=1e-7,atol: 'float'=1e-12) -> None:
    STRUCTURED[(fid,pid)]=(fn,rtol,atol)
def scale(fid: '_EDAAny',fn: '_EDAAny',rtol: 'float'=1e-7,atol: 'float'=1e-12) -> None:case(fid,"P05",fn,rtol,atol)
def boundary(fid: '_EDAAny',fn: '_EDAAny',rtol: 'float'=1e-7,atol: 'float'=1e-12) -> None:case(fid,"P08",fn,rtol,atol)
def numerical(fid: '_EDAAny',fn: '_EDAAny',rtol: 'float'=1e-7,atol: 'float'=1e-12) -> None:case(fid,"P06",fn,rtol,atol)
def variation(fid: '_EDAAny',fn: '_EDAAny',rtol: 'float'=1e-7,atol: 'float'=1e-12) -> None:case(fid,"P07",fn,rtol,atol)

# Combinational, state-machine and architecture sizes.
scale("D05-F16",lambda m,s:({"width":s+2,"a":2**(s+2)-2,"b":4,"c":3},{"output":6}))
scale("D05-F15",lambda m,s:({"width":s+2,"inputs":[2**(s+2)-1,2,3],"enables":[True]*3,"resets":[False]*3},{"final":4}))
scale("D06-F04",lambda m,s:({"rows":s+3,"cols":s+4,"src":[0,0],"dst":[s+2,s+3]},{"hops":2*s+5}))
scale("D06-F08",lambda m,s:({"weights":[s+1,1],"cycles":s+2},{"grants":[0]*(s+1)+[1]}))
scale("D07-F02",lambda m,s:({"leaves":[f"x{i}" for i in range(s+2)]},{"depth":math.ceil(math.log2(s+2)),"and_nodes":s+1}))
scale("D08-F04",lambda m,s:({"width":s+5,"a":2**(s+5)-2,"b":3,"carry_in":1,"chain_length":4},{"sum":2,"carry_out":1,"chains":math.ceil((s+5)/4)}))
scale("D08-F05",lambda m,s:({"a_width":16*(s+2),"b_width":16},{"dsp_count":s+2}))
scale("D08-F06",lambda m,s:({"depth":1024*(s+1),"width":32},{"blocks":2*(s+1)}))
scale("D08-F07",lambda m,s:({"depth":64*(s+1),"width":8},{"luts":8*(s+1)}))
scale("D08-F09",lambda m,s:({"signals":{f"s{i}":[f"P{i}"] for i in range(s+1)}},{"assigned":s+1}))
scale("D08-F14",lambda m,s:({"previous":{f"p{i}":"old" for i in range(s+1)},"current":{f"p{i}":"old" if i%2==0 else "new" for i in range(s+1)}},{"reused":s//2+1,"changed":(s+1)//2}))
scale("D10-F01",lambda m,s:({"rows":s+3,"cols":s+4,"start":[0,0],"goal":[s+2,s+3],"blocked":[]},{"length":2*s+5}))
scale("D10-F02",lambda m,s:({"rows":s+3,"cols":s+4,"start":[0,0],"goal":[s+2,s+3],"blocked":[]},{"length":2*s+5}))
scale("D10-F03",lambda m,s:({"rows":s+3,"cols":s+4,"start":[0,0],"goal":[s+2,s+3],"blocked":[]},{"length":2*s+5}))
scale("D10-F04",lambda m,s:({"terminals":[[0,0],[2*(s+1),0],[s+1,2*(s+1)]]},{"length":4*(s+1)}))
scale("D10-F05",lambda m,s:({"terminals":[[0,0],[2*(s+1),0],[s+1,2*(s+1)],[s+1,s+1]]},{"length":4*(s+1),"connected":True}))
scale("D10-F12",lambda m,s:({"start":[0,0],"goal":[s+5,0],"separation":s+1},{"length_mismatch":0.,"separation":float(s+1)}))
scale("D16-F18",lambda m,s:({"flops":[f"q{i}" for i in range(3*s+1)],"chains":3},{"max_length":s+1,"min_length":s}))
scale("D18-F03",lambda m,s:({"width":.003+s*.0003,"depth":.008},{"volume_m3":(.003+s*.0003)*.008*sum(x["thickness"] for x in m.defaults["layers"])}),atol=1e-16)
scale("D18-F05",lambda m,s:({"width":.003+s*.0003,"depth":.008,"height":.001},{"volume_m3":(.003+s*.0003)*.008*.001}),atol=1e-16)
scale("D18-F16",lambda m,s:({"count":s+4},{"span_m":(s+3)*m.defaults["pitch"]+m.defaults["width"]}),atol=1e-15)
scale("D18-F25",lambda m,s:({"rows":s+3,"cols":3},{"minimum_clearance_m":m.defaults["pitch"]-m.defaults["diameter"],"balls":3*(s+3)}))
scale("D20-F02",lambda m,s:({"width":2+s%4,"module":f"adder{s}"},{"verified":True,"vectors":float(2**(2*(2+s%4)))})) # distinct names only are not distinct physics; excluded below
# Physical and circuit boundary changes.
boundary("D01-F18",lambda m,s:({"fermi":(s-10.5)*.002},{"mid_occupation":1/(1+math.exp(-(s-10.5)*.002/(8.617333262145e-5*300))) }))
boundary("D03-F02",lambda m,s:({"voltage":.005*s},{"current_a":m.defaults["area"]*m.defaults["richardson"]*300**2*math.exp(-.5/(8.617333262145e-5*300))*math.expm1(.005*s/(8.617333262145e-5*300))}),atol=1e-20)
boundary("D04-F01",lambda m,s:({"elements":[{"type":"V","a":"in","b":"0","value":1.+s*.1},{"type":"R","a":"in","b":"out","value":1000.},{"type":"R","a":"out","b":"0","value":2000.}]},{"probe_v":(1.+s*.1)*2/3}))
boundary("D04-F02",lambda m,s:({"elements":[{"type":"V","a":"in","b":"0","value":1.+s*.1},{"type":"R","a":"in","b":"out","value":1000.},{"type":"R","a":"out","b":"0","value":2000.}]},{"probe_v":(1.+s*.1)*2/3}))
boundary("D04-F23",lambda m,s:({"sample":[s/21,1+s/21]},{"first":2*s/21}))
boundary("D06-F02",lambda m,s:({"arrival":.1+s*.2},{"mean_system_time_s":1/(m.defaults["service"]-(.1+s*.2)),"utilization":(.1+s*.2)/m.defaults["service"]}))
boundary("D11-F09",lambda m,s:({"threshold":.02*s},{"crossing_s":.04*s}))
boundary("D11-F13",lambda m,s:({"late":1.+.01*s,"early":.99-.01*s},{"late_ns":3*(1+.01*s),"early_ns":3*(.99-.01*s)}))
boundary("D12-F14",lambda m,s:({"elements":[{"type":"V","a":"vdd","b":"0","value":1.},{"type":"R","a":"vdd","b":"load","value":.1},{"type":"I","a":"load","b":"0","value":.005+.008*s}]},{"droop_v":.1*(.005+.008*s)}))
boundary("D14-F09",lambda m,s:({"translation":[s/21,0.,0.]},{"real":math.cos(math.pi*s/21),"imag":math.sin(math.pi*s/21)}))
boundary("D14-F20",lambda m,s:({"angle_deg":3.*s},{"normalized_power":math.cos(math.pi/2*math.cos(math.radians(3*s)))**2}),atol=1e-9)
boundary("D15-F02",lambda m,s:({"cold":270.+s,"hot":270.+s,"initial":270.+s},{"final_max_k":270.+s,"final_min_k":270.+s}),atol=1e-7)
boundary("D15-F20",lambda m,s:({"source_values":[s+.5,2*(s+.5)]},{"integral":3*(s+.5),"conservation_error":0.}))
boundary("D18-F11",lambda m,s:({"point":[1.+s/10,0.,0.]},{"distance_m":s/10}))
# Exact discrete propagation and mesh controls.
numerical("D14-F02",lambda m,s:({"cells":64+2*s,"steps":s+1},{"phase_shift_cells":float(s+1),"relative_error":0.}),atol=1e-10)
numerical("D18-F07",lambda m,s:({"nx":5+s%5,"ny":2+(s-1)//5},{"volume_m3":m.defaults["width"]*m.defaults["depth"]*sum(x["thickness"] for x in m.defaults["layers"])}),atol=1e-16)
numerical("D18-F08",lambda m,s:({"nx":5+s%5,"ny":2+(s-1)//5},{"volume_m3":m.defaults["width"]*m.defaults["depth"]*sum(x["thickness"] for x in m.defaults["layers"])}),atol=1e-16)
numerical("D15-F02",lambda m,s:({"steps":s+1,"dt":.002+s*.0002},{"final_max_k":300.,"final_min_k":300.}),atol=1e-7)
variation("D01-F07",lambda m,s:({"seed":s+100,"speed":0.},{"mean_displacement_m":0.}))
variation("D17-F17",lambda m,s:({"seed":s+100,"lower":-1000000.,"upper":1000000.},{"yield_fraction":1.}))
# Avoid cases whose only change is a string identifier or nominally redundant seed.
STRUCTURED.pop(("D20-F02","P05"))
STRUCTURED.pop(("D01-F07","P07"))
STRUCTURED.pop(("D17-F17","P07"))
