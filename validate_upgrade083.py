"""Deterministic competitive-depth execution and analytical truth references."""
import copy,json,math,time,sys
from pathlib import Path
import numpy as np
from eda.upgrade083 import sta,layout,spice,ams,liberty
from eda.upgrade083.project import dispatch
from eda.upgrade081.runtime import execute
from eda.upgrade083.rf_runtime import DEFAULT as RF
from eda.upgrade081.audit import audit

def cell_table(delay,area,cap):
    t={"slew_s":[1e-13,1e-9],"load_F":[0,1e-12],"values_s":[[delay,delay],[delay,delay]]}
    s={**t,"values_s":[[1e-11,1e-11],[1e-11,1e-11]]}
    return {"op":"BUF","area_um2":area,"leakage_W":area*1e-9,"pins":[cap],"arcs":[{"sense":"positive","cell_rise":t,"cell_fall":t,"rise_transition":s,"fall_transition":s}]}
def timing_fixture(chain=3):
    gates=[{"id":f"g{i}","op":"BUF","args":["IN" if i==0 else f"g{i-1}"]} for i in range(chain)]
    net={"inputs":["IN"],"outputs":[gates[-1]["id"]],"gates":gates};mapping={g["id"]:"slow" for g in gates};sc=[]
    for name,late,early,factor in [("slow_hot",1.2,.8,1.),("fast_cold",1.05,.7,.9)]:
        sc.append({"name":name,"library":{"slow":cell_table(20e-12*factor,1.,1e-15),"fast":cell_table(8e-12*factor,2.,2e-15)},"inputs":{"IN":{"early_s":[0,0],"late_s":[0,0],"slew_s":[1e-11,1e-11]}},"outputs":{gates[-1]["id"]:{"load_F":1e-14,"setup_required_s":chain*13e-12,"hold_required_s":chain*2e-12}},"early_derate":early,"late_derate":late,"max_slew_s":1e-9})
    wire={g["id"]:{"cap_F":1e-15,"sink_delay_s":{f"g{i+1}:0":1e-12} if i+1<chain else {}} for i,g in enumerate(gates)}
    return {"net":net,"mapping":mapping,"scenarios":sc,"wire":wire}
def layout_fixture():
    box=lambda x,y,u,v:[[x,y],[u,y],[u,v],[x,v],[x,y]]
    shapes=[{"id":"m1","layer":1,"polygon":box(0,0,100,40)},{"id":"m2","layer":2,"polygon":box(60,0,100,100)},{"id":"via","layer":10,"polygon":box(70,10,80,20)},{"id":"other","layer":1,"polygon":box(0,70,100,110)}]
    rules={"metals":{"1":{"width":20,"spacing":20,"min_area":400},"2":{"width":20,"spacing":20,"min_area":400}},"vias":{"10":{"lower":1,"upper":2,"min_size":10,"enclosure":5}},"density_windows":[{"layer":1,"box":[0,100,0,120],"minimum":.5,"maximum":.9}],"antenna_ratio":500}
    terminals=[{"name":"A","layer":1,"xy":[1,20],"gate_area":100},{"name":"B","layer":2,"xy":[80,80],"gate_area":0},{"name":"C","layer":1,"xy":[1,90],"gate_area":0},{"name":"D","layer":1,"xy":[99,90],"gate_area":0}]
    schematic=[{"name":"N1","terminals":["A","B"]},{"name":"N2","terminals":["C","D"]}]
    return {"shapes":shapes,"rules":rules,"terminals":terminals,"schematic":schematic}
def spice_fixture(kind="op"):
    elements=[{"name":"Vin","kind":"V","nodes":["in","0"],"value":1.,"ac":[1.,0.]},{"name":"R1","kind":"R","nodes":["in","out"],"value":1000.},{"name":"C1","kind":"C","nodes":["out","0"],"value":1e-6},{"name":"R2","kind":"R","nodes":["out","0"],"value":1000.}]
    analysis={"kind":"op"}
    if kind=="ac":analysis={"kind":"ac","count":21,"start_hz":1.,"stop_hz":1000.}
    if kind=="dc":analysis={"kind":"dc","source":"Vin","start":0.,"stop":1.,"step":.05}
    if kind=="tran":analysis={"kind":"tran","step_s":1e-4,"stop_s":.003,"max_step_s":1e-5};elements[0]["pwl"]=[[0.,0.],[1e-8,1.],[.003,1.]]
    return {"elements":elements,"models":[],"analysis":analysis,"probe_nodes":["out"],"temperature_C":27.}
def ams_fixture():
    # RC oscillator: comparator high threshold turns DAC low, low threshold turns DAC high.
    elements=[{"name":"Vdac","kind":"V","a":"drive","b":"0","value":1.},{"name":"R1","kind":"R","a":"drive","b":"out","value":1000.},{"name":"C1","kind":"C","a":"out","b":"0","value":1e-6},{"name":"Vbias","kind":"V","a":"bias","b":"0","value":0.},{"name":"Rbias","kind":"R","a":"bias","b":"out","value":1e7}]
    # Start from low DAC and low DC; drive transitions from a PWL kick via current source.
    elements.append({"name":"Istart","kind":"I","a":"0","b":"out","value":0.,"waveform":[[0.,0.],[1e-6,.001],[.001,.001],[.001001,0.],[.01,0.]]})
    return {"circuit":{"elements":elements,"devices":[]},"duration_s":.008,"max_step_s":2e-5,"sense_node":"out","dac_source":"Vdac","low_V":.25,"high_V":.75,"dac_low_V":0.,"dac_high_V":1.,"initial_logic":1,"invert":True,"tolerance_V":5e-6}
def save(root,name,x):
    (root/(name+".json")).write_text(json.dumps(x,indent=2,allow_nan=False));print(name,json.dumps(x,allow_nan=False)[:2000],flush=True)
def run(root):
    root=Path(root);root.mkdir(exist_ok=True,parents=True)
    f=timing_fixture();before=dispatch({"kind":"sta","parameters":f});after=dispatch({"kind":"sizing","parameters":{**f,"budget":200}})
    theory=1.2*(3*20e-12+2e-12);actual=before["scenarios"][0]["endpoints"][0]["late_arrival_s"];err=abs(actual-theory)/theory
    save(root,"timing",{"initial":before,"optimized":after,"analytic_late_s":theory,"relative_error":err,"grade":100*(1-err)})
    f=timing_fixture(2048);start=time.monotonic();scale=sta.analyze(**f);save(root,"timing_scale",{"gates":2048,"scenarios":2,"elapsed_s":time.monotonic()-start,"worst_slack_s":scale["worst_slack_s"],"endpoint_path_length":len(scale["scenarios"][0]["endpoints"][0]["setup_path"])})
    f=layout_fixture();good=dispatch({"kind":"layout","parameters":f});bad=copy.deepcopy(f);bad["shapes"][2]["polygon"]=[[60,0],[70,0],[70,10],[60,10],[60,0]];defect=layout.check(**bad)
    save(root,"layout",{"valid":good,"error_injected":defect,"grade":100 if good["passed"] and not defect["passed"] else 0})
    for kind in ("op","dc","ac","tran"):
        r=spice.run(spice_fixture(kind));x=np.array(r["voltages"]["out"]);z=np.array(r["scale"]) if r["scale"] is not None else None
        if kind=="op":reference=np.array([.5])
        elif kind=="dc":reference=z*.5
        elif kind=="ac":reference=1/(2+2j*math.pi*z*.001);x=x[:,0]+1j*x[:,1]
        else:reference=.5*(1-np.exp(-np.maximum(0,z-5e-9)/.0005))
        error=float(np.max(abs(x-reference))/max(float(np.max(abs(reference))),1e-30));save(root,"spice_"+kind,{"points":len(x),"max_relative_error":error,"grade":100*(1-error),"engine":r["engine"],"deck_sha256":r["deck_sha256"]})
    # independent Shockley diode with series resistor against root of exact equation
    from scipy.optimize import brentq
    p={"elements":[{"name":"Vin","kind":"V","nodes":["in","0"],"value":.8},{"name":"R1","kind":"R","nodes":["in","out"],"value":1000.},{"name":"D1","kind":"D","nodes":["out","0"],"model":"di"}],"models":[{"name":"di","type":"D","parameters":{"is":1e-12,"n":1.}}],"analysis":{"kind":"op"},"probe_nodes":["out"],"temperature_C":27.}
    r=spice.run(p);vt=1.380649e-23*(27+273.15)/1.602176634e-19;ref=brentq(lambda v:(.8-v)/1000-1e-12*math.expm1(v/vt),0,.8);error=abs(r["voltages"]["out"][0]-ref)/ref;save(root,"diode",{"actual_V":r["voltages"]["out"][0],"analytic_V":ref,"grade":100*(1-error),"relative_error":error})
    a=ams.simulate(ams_fixture());ts=[e["time_s"] for e in a["events"]];err=max(abs((b-a)/(.001*math.log(3))-1) for a,b in zip(ts,ts[1:]));save(root,"ams",{"events":a["events"],"steps":len(a["rows"]),"final_time_s":a["final_time_s"],"grade":100*(1-err)})
    f=timing_fixture();f.pop("wire");save(root,"implementation",dispatch({"kind":"implementation","parameters":f}))
    from eda.upgrade083.higher_edge import cavity
    for n in (3,5,7):save(root,"second_order_cavity_"+str(n),cavity(n))
    p=copy.deepcopy(RF);p.update(source_A_m2=[0.,100.,0.],capacity_J_m3K=1e4,steps=3,sigma_alpha_K=.01);status=execute({"engine":"edge_rf","parameters":p},root/"rf_runtime");save(root,"rf_runtime_summary",status)
    if status["status"]=="completed":save(root,"rf_runtime_audit",audit(root/"rf_runtime"))
if __name__=="__main__":run(sys.argv[1])
