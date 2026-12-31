"""Fourth independent-reference recipe wave."""
from typing import Any as _EDAAny
import math,cmath
from .expansion import Recipe
from .models import MODELS

def recipes() -> '_EDAAny':
    out={}
    def c(f: '_EDAAny',axes: '_EDAAny',fn: '_EDAAny',rtol: 'float'=1e-7,atol: 'float'=1e-12) -> None:out[f]=Recipe(axes,fn,rtol,atol)
    def a(i: '_EDAAny') -> '_EDAAny':return .87329+.00191*i
    def b(j: '_EDAAny') -> '_EDAAny':return 1.03517+.00131*j
    c("D01-F09",("uniform carrier concentration","spacing"),lambda i,j:(
        {"density":[1e21*a(i)]*5,"spacing":1e-9*b(j)},{"max_abs_ev":0.}),atol=1e-12)
    c("D02-F07",("ion energy","mean free path"),lambda i,j:(
        {"energy":100*a(i),"mean_free_path":1e-9*b(j)},{"implanted":2000.}))
    def ekv(i: '_EDAAny',j: '_EDAAny') -> 'tuple[_EDAAny, ...]':
        g=1.*a(i);d=.05*b(j);T=.025851999786435;k=.7
        soft=lambda x:math.log1p(math.exp(x))
        return {"vg":g,"vd":d},{"drain_a":1e-6*(soft(k*(g-.5)/(2*T))**2-soft((k*(g-.5)-d)/(2*T))**2)}
    c("D03-F17",("gate voltage","drain voltage"),ekv,atol=1e-15)
    c("D04-F11",("frequency","capacitor"),lambda i,j:(
        {"frequencies":[100*a(i),200.],"elements":[{"type":"V","a":"in","b":"0","value":1.},{"type":"R","a":"in","b":"out","value":1000.},{"type":"C","a":"out","b":"0","value":1e-6*b(j)}]},
        {"first_magnitude":1/math.hypot(1,2*math.pi*100*a(i)*1000*1e-6*b(j))}))
    c("D04-F15",("conductance","frequency"),lambda i,j:(
        {"g0":2*a(i),"frequency":b(j)},{"center_gain":1/math.hypot(2*a(i),b(j))}))
    c("D04-F22",("time constant","threshold"),lambda i,j:(
        {"tau":a(i),"threshold":.4*b(j)},{"crossings":2.,"first_crossing":-a(i)*math.log1p(-.4*b(j))}))
    c("D04-F23",("waveform amplitude","sample time"),lambda i,j:(
        {"values":[0.,2*a(i),0.],"sample":[.3*b(j),1.5]},{"first":2*a(i)*.3*b(j)}))
    c("D07-F12",("repeated subexpressions","distinct logic outputs"),lambda i,j:(
        {"net":{"inputs":["a","b"],"gates":[{"id":f"g{k}","op":"AND","args":["a","b"]} for k in range(i+5)]+[{"id":f"h{k}","op":"OR","args":["a","b"]} for k in range(j+3)],"outputs":[f"g{i+4}",f"h{j+2}"]}},
        {"removed_gates":i+j+4,"equivalent":True}))
    c("D07-F13",("register edge one","register edge two"),lambda i,j:(
        {"edges_spec":[[0,1,i+5],[1,2,j+7]]},{"registers":float(i+j+12),"legal":True}))
    c("D07-F14",("state count","output label"),lambda i,j:(
        {"output":[0]*(i+5)+[j+1],"transitions":[[(k+1)%(i+5),i+5] for k in range(i+5)]+[[i+5,0]]},{"states":2.}))
    c("D08-F09",("first independent group","second independent group"),lambda i,j:(
        {"signals":{**{f"s{k}":[f"P{k}"] for k in range(i+5)},**{f"t{k}":[f"Q{k}"] for k in range(j+6)}}},{"assigned":i+j+11}))
    c("D09-F05",("die width","die height"),lambda i,j:(
        {"width":5*a(i),"height":4*b(j)},{"in_bounds":True}))
    c("D09-F06",("anchor x","anchor y"),lambda i,j:(
        {"anchors":{"L":[0.,0.],"R":[10*a(i),2*b(j)]}},{"first_x":5*a(i),"first_y":b(j)}))
    c("D09-F07",("die width","die height"),lambda i,j:(
        {"width":5*a(i),"height":5*b(j)},{"in_bounds":True}))
    c("D09-F13",("wire extent","capacity"),lambda i,j:(
        {"positions":[[0.,0.],[a(i),a(i)]],"width":2.,"height":2.,"capacity":b(j)},
        {"total_demand":2*a(i)}))
    c("D09-F19",("point x","point y"),lambda i,j:(
        {"positions":[[0.,0.],[2*a(i),0.],[a(i),b(j)]],"nets":[[0,1]]},{"hpwl":min(a(i)+b(j),2*a(i))}))
    c("D10-F06",("edge cost one","edge cost two"),lambda i,j:(
        {"edge_specs":[[0,1,1.,a(i)],[1,2,1.,b(j)],[0,2,1.,10.]]},{"cost":a(i)+b(j)}))
    c("D10-F10",("route length","obstacle half-height"),lambda i,j:(
        {"goal":[5*a(i),0.],"obstacles":[[2.,-b(j),3.,b(j)]]},{"length":5*a(i)+2*b(j)}))
    c("D10-F11",("via resistance","via capacitance"),lambda i,j:(
        {"options":[{"name":"a","r":a(i),"c":b(j),"cost":1.,"max_i":.1},{"name":"b","r":20.,"c":20.,"cost":20.,"max_i":.1}],"current":.05},{"selected":"a","score":a(i)+b(j)+1}))
    c("D10-F14",("length","spacing"),lambda i,j:({"length":i+12,"spacing":j+3,"channel_width":3*(j+3)},{"shields":2.,"min_spacing":float(j+3)}))
    c("D10-F19",("minimum skew","maximum skew"),lambda i,j:(
        {"lower":[-a(i)],"upper":[b(j)]},{"max_skew":0.}))
    c("D10-F20",("capacitance","timing budget"),lambda i,j:(
        {"capacitance":1e-12*a(i),"max_delay":1e-9*b(j),"max_slew":1e-9},{"chosen":0.}))
    c("D11-F09",("capacitance","threshold"),lambda i,j:(
        {"capacitance":a(i),"threshold":.4*b(j)},{"crossing_s":a(i)*.4*b(j)}))
    c("D11-F12",("arrival","required time"),lambda i,j:(
        {"scenarios":[{"name":"slow","arrival":a(i),"required":3*b(j)}]},{"worst_slack":3*b(j)-a(i),"all_pass":True}))
    return _interconnect_and_ai_recipes(c, a, b, out)


def _interconnect_and_ai_recipes(c: '_EDAAny', a: '_EDAAny', b: '_EDAAny', out: '_EDAAny') -> '_EDAAny':
    c("D12-F07",("input A probability","input B probability"),lambda i,j:(
        {"probabilities":{"a":.4*a(i),"b":.4*b(j),"c":.5}},{"first_output_probability":.4*a(i)*.4*b(j)+.5-.5*.4*a(i)*.4*b(j)}))
    c("D12-F14",("series resistance","load current"),lambda i,j:(
        {"elements":[{"type":"V","a":"vdd","b":"0","value":1.},{"type":"R","a":"vdd","b":"load","value":.1*a(i)},{"type":"I","a":"load","b":"0","value":.2*b(j)}]},
        {"droop_v":.02*a(i)*b(j)}))
    c("D12-F18",("load current","length"),lambda i,j:(
        {"current":.01*a(i),"length":.001*b(j)},{"feasible":True}))
    c("D12-F19",("domain cost A","domain cost B"),lambda i,j:(
        {"cost_low":[a(i),4.],"cost_high":[3.,b(j)],"crossing_penalty":.5},{"cost":a(i)+b(j)+.5}))
    c("D12-F20",("candidate A cost","candidate B cost"),lambda i,j:(
        {"points":[[a(i),2.,3.],[2.,b(j),3.],[4.,4.,4.]],"max_delay":3.},{"pareto_count":2.}))
    def rational(i: '_EDAAny',j: '_EDAAny') -> 'tuple[_EDAAny, ...]':
        r=a(i);k=b(j);f=[1.,2.,3.,4.];z=[r+k/complex(1.,x) for x in f]
        return {"frequencies":f,"real":[x.real for x in z],"imag":[x.imag for x in z]},{"rmse":0.}
    c("D13-F15",("DC resistance","pole residue"),rational,atol=1e-8)
    c("D14-F01",("wavenumber","loss"),lambda i,j:(
        {"wavenumber":100*a(i),"loss":.1*b(j)},{"relative_error":0.}),atol=1e-8)
    c("D14-F02",("cells","steps"),lambda i,j:(
        {"cells":100+i*2,"steps":j+3},{"phase_shift_cells":j+3,"relative_error":0.}),atol=1e-8)
    c("D14-F03",("radius","separation"),lambda i,j:(
        {"radius":.001*a(i),"separation":.01*b(j)},{"symmetry_error":0.}),atol=1e-12)
    c("D14-F12",("inductance","capacitance"),lambda i,j:(
        {"inductance":[[4e-7*a(i),0.],[0.,4e-7*a(i)]],"capacitance":[[1e-10*b(j),0.],[0.,1e-10*b(j)]]},{"min_velocity":1/math.sqrt(4e-17*a(i)*b(j))}),rtol=1e-6)
    c("D14-F18",("core index","slab width"),lambda i,j:(
        {"core":1.50+.002*i,"half_width":2e-6*b(j)},{"guided":True}))
    c("D15-F20",("source cell 1","source cell 2"),lambda i,j:(
        {"source_values":[2*a(i),4*b(j)]},{"integral":2*a(i)+4*b(j),"conservation_error":0.}))
    c("D16-F01",("gate delay","event time"),lambda i,j:(
        {"delays":{"y":i+3},"events":[{"time":j+1,"signal":"a","value":"1"},{"time":j+1,"signal":"b","value":"1"}]},{"final_output":"1","first_known_time":i+j+4}))
    c("D16-F06",("unreachable states","proof depth"),lambda i,j:(
        {"transitions":{**{"A":["A"]},**{f"s{k}":[f"s{k}"] for k in range(i+3)}},"initial":"A","bad":["s0"],"depth":j+3},{"safe_within_bound":True}))
    c("D16-F08",("reachable cycle","unreachable cycle"),lambda i,j:(
        {"transitions":{**{f"a{k}":[f"a{(k+1)%(i+3)}"] for k in range(i+3)},**{f"b{k}":[f"b{(k+1)%(j+3)}"] for k in range(j+3)}},"initial":["a0"],"invariant":[f"a{k}" for k in range(i+3)],"bad":["b0"]},{"proven":True}))
    c("D17-F19",("process coefficient","query"),lambda i,j:(
        {"y":[a(i),0.,a(i)],"query":.2*b(j)},{"prediction":a(i)*(.2*b(j))**2}))
    c("D18-F01",("number of placements","rectangle width"),lambda i,j:(
        {"cells":{"TOP":{"rects":[],"instances":[{"cell":"SUB","offset":[(j+3)*k,0]} for k in range(i+5)]},"SUB":{"rects":[{"layer":1,"box":[0,0,j+2,1]}],"instances":[]}}},{"rectangles":float(i+5),"area":float((i+5)*(j+2))}))
    c("D18-F10",("vertex spacing","tolerance"),lambda i,j:(
        {"vertices":[[0.,0.,0.],[.0001*a(i),0.,0.],[1.,0.,0.]],"tolerance":.001*b(j)},{"unique":2}))
    c("D18-F17",("microstrip width","gap"),lambda i,j:(
        {"width":.0002*a(i),"gap":.0002*b(j)},{"positive_impedance":True}))
    c("D19-F10",("samples","training iterations"),lambda i,j:(
        {"samples":120+i,"iterations":650+2*j},{"test_rmse_lt_01":True}))
    c("D19-F11",("feature A","feature B"),lambda i,j:(
        {"features":[[a(i),0.],[0.,b(j)]]},{"first_embedding":a(i)}))
    c("D19-F12",("training samples","seed"),lambda i,j:(
        {"samples":30+i,"seed":100+j},{"test_mse_lt_1e_10":True}))
    c("D19-F13",("collocation nodes","seed"),lambda i,j:(
        {"nodes":90+i,"seed":100+j},{"max_error_lt_01":True}))
    c("D19-F18",("target","length scale"),lambda i,j:(
        {"grid":[-1.,0.,1.,2.,3.],"target":1.+i*.001,"length_scale":b(j)},{"best_x":1.}))
    c("D19-F21",("target x","target y"),lambda i,j:(
        {"target":[.25*a(i),-.5*b(j)]},{"near_optimum":True}))
    c("D19-F22",("tradeoff slope","dominated candidate cost"),lambda i,j:(
        {"objectives":[[1.,3*a(i)],[2.,2*a(i)],[3.,a(i)],[10+b(j),10+b(j)]],"keep":3},{"first_front":3.}))
    c("D19-F24",("target","seed"),lambda i,j:(
        {"grid":[-2.,-1.,0.,1.,2.],"target":1.+.001*i,"seed":100+j},{"best_x":1.}))
    c("D20-F08",("chain length","budget"),lambda i,j:(
        {"tasks":[{"id":f"t{k}","deps":[] if k==0 else [f"t{k-1}"],"tool":"check"} for k in range(i+3)],"allowlist":["check"],"budget":i+j+4},{"tasks":float(i+3),"complete":True}))
    return out


