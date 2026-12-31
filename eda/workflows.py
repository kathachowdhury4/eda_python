"""Representative end-to-end educational workflows, not RTL-to-GDS signoff."""
from typing import Any as _EDAAny
from .digital import NET,order,truth
from .spec import require
def verilog(net: '_EDAAny', module: 'str'="eda_demo") -> '_EDAAny':
    require(module.isidentifier() and module.isascii(),"Invalid module name")
    seq=order(net)
    names=net["inputs"]+net["outputs"]+[g["id"] for g in seq]
    reserved={"module","endmodule","input","output","wire","reg","assign","always","begin","end"}
    require(all(x.isascii() and x not in reserved for x in names),"Names not supported by restricted Verilog exporter")
    require(not set(net["inputs"])&set(net["outputs"]),"Input/output must be disjoint")
    ops={"AND":"&","OR":"|","XOR":"^","NAND":"&","NOR":"|"}
    body=[f"module {module}("+", ".join(["input wire "+x for x in net["inputs"]]+["output wire "+x for x in net["outputs"]])+");"]
    internal=[g["id"] for g in seq if g["id"] not in net["outputs"]]
    if internal:body.append("  wire "+", ".join(internal)+";")
    for g in seq:
        a=g["args"];op=g["op"];expr=("~"+a[0]) if op=="NOT" else a[0] if op=="BUF" else ("~" if op in ("NAND","NOR") else "")+"("+f" {ops[op]} ".join(a)+")";body.append(f"  assign {g['id']} = {expr};")
    return "\n".join(body+["endmodule",""])
def run_demo(service: '_EDAAny') -> 'dict[str, _EDAAny]':
    stages=[("RTL accumulator","D05-F15",None),("Truth-table logic rewrite","D07-F01",None),("K-LUT covering","D08-F01",None),("Combinational equivalence","D16-F10",None),("Floorplan slicing","D09-F01",None),("Grid routing","D10-F02",None),("Timing analysis","D11-F01",None),("Power estimation","D12-F01",None),("Resistive PDN","D12-F14",None),("Layer-stack CAD","D18-F03",None),("3D FEM temperature","D15-F01",None),("Electrothermal compact coupling","D15-F19",None),("Linear surrogate","D19-F01",None)]
    logs=[]
    for label,fid,p in stages:
        r=service.run(service.catalog.fixture_id(fid),p,context={"workflow":"DEMO-01","stage":label})
        logs.append({"stage":label,"allocation_id":r["allocation_id"],"run_id":r["id"],"status":r["status"],"metrics":r["result"]["metrics"] if r["result"] else None,"error":r["error"],"output_hash":r["output_hash"]})
        if r["status"]!="succeeded":break
    return {"workflow":"DEMO-01","status":"succeeded" if len(logs)==len(stages) and all(r["status"]=="succeeded" for r in logs) else "failed","scope":"Illustrative sequential regression workflow; fixtures are separate, not a linked physical chip or RTL-to-GDSII implementation.","stages":logs,"verilog_example":verilog(NET),"truth_table":truth(NET)}

def run_linked_electrical(service: '_EDAAny',width: 'float'=.01,depth: 'float'=.01,height: 'float'=.001,er: 'float'=4.,resistance: 'float'=1000.,voltage: 'float'=2.) -> 'dict[str, _EDAAny]':
    """A real parameter-linked FEM capacitance → RC transient → RC noise example.

    Each stage retains exact input/output hashes; this is a parallel-plate device
    benchmark, not arbitrary extraction or full-chip co-simulation.
    """
    import math
    from .spec import positive
    from .catalog import hash_value
    positive(width=width,depth=depth,height=height,er=er,resistance=resistance,voltage=voltage)
    stages=[]
    def execute(fid: '_EDAAny',params: '_EDAAny',parents: '_EDAAny') -> '_EDAAny':
        context={'workflow':'DEMO-02','upstream':[{'run_id':p['id'],'output_hash':p['output_hash']} for p in parents]}
        r=service.run(service.catalog.fixture_id(fid),params,context=context);stages.append(r)
        require(r['status']=='succeeded',r['error'] or 'Stage failed');require(r['output_hash']==hash_value(r['result']),'Output integrity failure');return r
    a=execute('D14-F13',dict(width=width,depth=depth,height=height,er=er,voltage=voltage),[])
    cap=a['result']['metrics']['capacitance_f'];tau=resistance*cap
    b=execute('D04-F12',dict(r=resistance,c=cap,v=voltage,duration=tau,n=101),[a])
    c=execute('D04-F17',dict(resistance=resistance,capacitance=cap,temperature=300.,f_high=1/(2*math.pi*tau)),[a,b])
    refs={'capacitance_f':8.8541878128e-12*er*width*depth/height,'voltage_at_tau':voltage*(1-math.exp(-1)),'noise_variance_v2':1.380649e-23*300/(2*cap)}
    actual={'capacitance_f':cap,'voltage_at_tau':b['result']['metrics']['final_v'],'noise_variance_v2':c['result']['metrics']['noise_variance_v2']}
    checks={k:math.isclose(actual[k],v,rel_tol=1e-8,abs_tol=0.) for k,v in refs.items()}
    return {'workflow':'DEMO-02','status':'succeeded' if all(checks.values()) else 'failed','scope':'Analytic parallel-plate extraction to lumped circuit; synthetic reference only','stages':stages,'independent_formula_checks':checks,'expected':refs,'actual':actual,'tau_s':tau}
