"""Reproducible scoped acceptance and defect injection."""
import copy,json,math,time,sys
from pathlib import Path
from eda.upgrade084 import sequential,device_extract,rf_ports
from validate_upgrade083 import timing_fixture,cell_table
def seq_fixture(gates=3,lanes=2):
    net={"inputs":[f"Q{i}" for i in range(lanes)],"gates":[],"outputs":[]};regs={};mapping={}
    for i in range(lanes):
        a=f"Q{i}"
        for j in range(gates):
            b=f"g{i}_{j}";net["gates"].append({"id":b,"op":"BUF","args":[a]});mapping[b]="slow";a=b
        net["outputs"].append(a);regs[f"FF{i}"]={"q":f"Q{i}","d":a,"xy_m":[(i%31)*20e-6,(i//31)*20e-6],"cq_early_s":5e-12,"cq_late_s":8e-12,"setup_s":4e-12,"hold_s":1e-12,"slew_s":1e-11,"load_F":1e-14}
    sc=[{"name":"slow_hot","library":{"slow":cell_table(20e-12,1,1e-15),"fast":cell_table(8e-12,2,2e-15)},"early_derate":.8,"late_derate":1.2,"clock_early_derate":.98,"clock_late_derate":1.02,"max_slew_s":1e-9},{"name":"fast_cold","library":{"slow":cell_table(18e-12,1,1e-15),"fast":cell_table(7e-12,2,2e-15)},"early_derate":.7,"late_derate":1.05,"clock_early_derate":.99,"clock_late_derate":1.01,"max_slew_s":1e-9}]
    return {"net":net,"mapping":mapping,"scenarios":sc,"wire":{},"registers":regs,"clock_parameters":{"root":[0.,0.],"wire_r_ohm_m":2e6,"wire_c_F_m":2e-10,"buffer_delay_s":2e-12,"leaf_cap_F":2e-15,"balance_quantum_s":.1e-12},"period_s":gates*13e-12+15e-12}
def seq_args(gates=3,lanes=2):
    f=seq_fixture(gates,lanes);f["uncertainty_s"]=1e-12;return f
def layout_fixture():
    layers={k:i+1 for i,k in enumerate(("active","poly","nimplant","pimplant","nbody","pbody","metal","contact","body_contact"))}
    shapes=[]
    def put(k,tag,x,u,y,v):shapes.append({"id":tag,"layer":layers[k],"polygon":[[x,y],[u,y],[u,v],[x,v],[x,y]]})
    put("active","a",0,100,0,40);put("nimplant","imp",-5,105,-5,45);put("pbody","body",-20,120,-20,90)
    put("poly","g",45,55,-15,60)
    for tag,x,u,y,v in [("s",10,30,10,30),("d",70,90,10,30),("g",45,55,45,60),("b",95,115,60,80)]:
        put("metal","m"+tag,x,u,y,v);put("body_contact" if tag=="b" else "contact","c"+tag,x+2,u-2,y+2,v-2)
    ports=[{"name":t,"xy":xy} for t,xy in [("S",[15,15]),("D",[75,15]),("G",[50,50]),("B",[105,70])]]
    process={"layers":layers,"dbu_m":1e-9,"gate_extension":5,"contact_enclosure":2,"minimum_channel":10,"minimum_width":20,"gate_spacing":6,"metal_spacing":5}
    return {"shapes":shapes,"ports":ports,"process":process,"schematic":[{"kind":"NMOS","pins":["S","G","D","B"],"w_dbu":40,"l_dbu":10}]}
def run(root):
    root=Path(root);root.mkdir(parents=True,exist_ok=True)
    def save(key,r):
        (root/(key+".json")).write_text(json.dumps(r,indent=2,allow_nan=False));print(key,json.dumps(r)[:600],flush=True)
    f=seq_args();r=sequential.close(**f);save("sequential",r);assert r["passed"] and not r["before"]["passed"]
    f=seq_args(16,1024);f["period_s"]=1e-9;f["sizing_budget"]=0;f["clock_parameters"]["balance_quantum_s"]=2e-12;start=time.monotonic();r=sequential.close(**f);save("sequential_scale",{"gates":len(f["mapping"]),"registers":len(f["registers"]),"scenarios":2,"passed":r["passed"],"clock_skew_before_s":r["clock_tree"]["skew_before_s"],"clock_skew_after_s":r["clock_tree"]["skew_after_s"],"worst_slack_s":r["after"]["analysis"]["worst_slack_s"],"elapsed_s":time.monotonic()-start})
    f=layout_fixture();r=device_extract.extract(**f);save("device_lvs",r);assert r["passed"]
    bad=copy.deepcopy(f);bad["shapes"]=[s for s in bad["shapes"] if s["id"]!="cg"];r=device_extract.extract(**bad);save("device_lvs_injected",r);assert not r["passed"]
    for n in ([6,3,10],[10,5,16],[14,7,22]):
        r=rf_ports.waveguide([.02286,.01016,.04],n,10e9);save("waveguide_"+str(n[0]),r)
    inv=device_extract.simulate_layout(**inverter_fixture());save("inverter",inv)
    dip=rf_ports.dipole(rf_ports.C0/1e9*.5,rf_ports.C0/1e9*.001,1e9,120);save("fed_dipole",dip)
    theta=[i*math.pi/180 for i in range(181)];r=rf_ports.radiation([[0,0,0]],[[0,0,1]],1e9,[[math.sin(x),0,math.cos(x)] for x in theta]);err=max(abs(v-math.sin(t)**2) for t,v in zip(theta,r["normalized_pattern"]));save("radiation",{"directions":181,"error":err,"grade":100*(1-err)})

def inverter_fixture():
    f=layout_fixture();process=f["process"];layers=process["layers"];shapes=[]
    def put(k,tag,x,u,y,v):shapes.append({"id":tag,"layer":layers[k],"polygon":[[x,y],[u,y],[u,v],[x,v],[x,y]]})
    put("active","na",0,100,0,40);put("nimplant","ni",-5,105,-5,45);put("pbody","nb",-20,120,-30,70)
    put("active","pa",0,100,100,140);put("pimplant","pi",-5,105,95,145);put("nbody","pb",-20,120,75,170)
    put("poly","poly",45,55,-10,150)
    # Rail metal and body contact pads share contiguous rectangles.
    put("metal","gnd",10,30,-20,30);put("contact","ns",12,28,12,28);put("body_contact","nbc",12,28,-18,-4)
    put("metal","vdd",10,30,110,160);put("contact","ps",12,28,112,128);put("body_contact","pbc",12,28,145,158)
    put("metal","out",70,90,10,130);put("contact","nd",72,88,12,28);put("contact","pd",72,88,112,128)
    put("metal","input",45,55,58,82);put("contact","gc",47,53,60,80)
    ports=[{"name":"VSS","xy":[15,15]},{"name":"VDD","xy":[15,120]},{"name":"OUT","xy":[75,60]},{"name":"IN","xy":[50,70]}]
    return {"shapes":shapes,"ports":ports,"process":process,"schematic":[{"kind":"NMOS","pins":["VSS","IN","OUT","VSS"],"w_dbu":40,"l_dbu":10},{"kind":"PMOS","pins":["VDD","IN","OUT","VDD"],"w_dbu":40,"l_dbu":10}],"models":{"NMOS":{"name":"nmod","type":"NMOS","parameters":{"level":1,"vto":.3,"kp":.0001}},"PMOS":{"name":"pmod","type":"PMOS","parameters":{"level":1,"vto":-.3,"kp":.0001}}},"external_elements":[{"name":"Vdd","kind":"V","nodes":["vdd","0"],"value":1.},{"name":"Vin","kind":"V","nodes":["in","0"],"value":0.}],"analysis":{"kind":"dc","source":"Vin","start":0.,"stop":1.,"step":.025},"probe_nodes":["out"],"node_map":{"VSS":"0","VDD":"vdd","OUT":"out","IN":"in"}}

if __name__=="__main__":run(sys.argv[1])
