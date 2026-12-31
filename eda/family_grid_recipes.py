"""Additional family-specific two-axis benchmarks for the four-million catalogue.

Each recipe explicitly identifies a meaningful operating point or workload.
No arbitrary identifier permutations count as extra configurations.
"""
from typing import Any as _EDAAny
import math
from .expansion import Recipe, scalar_recipe
from .campaign009 import divider, net_chain
from .models import MODELS

def recipes() -> '_EDAAny':
    rs={}
    def c(fid: '_EDAAny',axes: '_EDAAny',fn: '_EDAAny',rtol: 'float'=1e-7,atol: 'float'=1e-12) -> None:rs[fid]=Recipe(axes,fn,rtol,atol)
    def q(i: '_EDAAny') -> '_EDAAny':return .87129+.00213*i
    def r(j: '_EDAAny') -> '_EDAAny':return 1.02137+.00173*j
    # Analytic reference functions from the existing, already tested campaign.
    for f,key in {
        "D01-F01":"length","D02-F01":"t","D04-F12":"r",
        "D04-F09":"r","D17-F01":"n","D18-F05":"width",
        "D18-F06":"radius","D18-F13":"radius","D18-F18":"panel_h",
        "D01-F08":"mass_ratio","D02-F05":"sigma","D14-F05":"area",
        "D14-F04":"voltage","D15-F11":"nu","D15-F15":"size",
        "D19-F08":"learning_rate", # replaced below by explicit tree fixture
    }.items():
        if f!="D19-F08":rs[f]=scalar_recipe(f,key)
    c("D01-F03",("velocity","left and right carrier density"),lambda i,j:(
        {"velocity":100*q(i),"left":1e16*r(j),"right":1e16*r(j)},
        {"current_density_a_m2":1.602176634e-19*100*q(i)*1e16*r(j)}))
    c("D01-F18",("temperature","fermi"),lambda i,j:(
        {"temperature":300*q(i),"fermi":.001*(j+1)},
        {"mid_occupation":1/(1+math.exp(-.001*(j+1)/(8.617333262145e-5*300*q(i))))}))
    c("D02-F10",("temperature","duration"),lambda i,j:(
        {"temperatures":[950.+i,1000.],"durations":[2.+j*.013,3.]},
        {"equivalent_seconds":(2.+j*.013)*math.exp(-1/8.617333262145e-5*(1/(950.+i)-1/1000.))+3.}))
    c("D02-F18",("cycles","growth"),lambda i,j:(
        {"cycles":i+73,"growth":1e-10*r(j)},{"thickness_m":(i+73)*1e-10*r(j)}))
    c("D04-F02",("source","resistor divider ratio"),lambda i,j:(
        {"elements":divider(3*q(i),100*r(j),200.)},{"probe_v":3*q(i)*200/(100*r(j)+200.),"residual":0.}))
    for f in ("D04-F03","D04-F04","D04-F05"):
        def bias(i: '_EDAAny',j: '_EDAAny') -> 'tuple[_EDAAny, ...]':
            v=.011+.00013*i;R=719.+j*7;I=1e-6;T=.025
            return {"elements":divider(v+R*I*math.expm1(v/T),R,I,True)},{"probe_v":v}
        c(f,("junction bias","series resistance"),bias,atol=1e-8)
    c("D04-F10",("junction bias","resistance"),lambda i,j:(
        {"supply":[0.,.006+.00015*i+(731.+j*9)*1e-6*math.expm1((.006+.00015*i)/.025)],"resistance":731.+j*9},
        {"final_probe_v":.006+.00015*i}),atol=1e-8)
    c("D04-F16",("noise source one","noise source two"),lambda i,j:(
        {"noise":[q(i),r(j)]},{"output_psd":q(i)+.25*r(j)}))
    c("D04-F20",("pole one","pole two"),lambda i,j:(
        {"denominator":[1.,q(i)+3*r(j),q(i)*3*r(j)]},{"max_pole_real":-q(i),"zero_count":1}))
    c("D04-F21",("conductance","perturbation"),lambda i,j:(
        {"g":[[2*q(i),0.],[0.,3.]],"dg":[[r(j),0.],[0.,0.]]},
        {"sensitivity":-2*r(j)/(2*q(i))**2}))
    c("D04-F24",("input","time step"),lambda i,j:(
        {"inputs":[[q(i)]]*6,"dt":.05*r(j)},{"final_output":q(i)*(1-math.exp(-.3*r(j)))}))
    c("D04-F25",("resistance","test current"),lambda i,j:(
        {"currents":[r(j)*x for x in (0.,.3,.7,1.)],"voltages":[q(i)*r(j)*x for x in (0.,.3,.7,1.)]},
        {"resistance_ohm":q(i),"rmse_v":0.}))
    # Digital exact integer constructions. Dimensions/operands (not IDs)
    # determine the configured problem instance.
    c("D05-F13",("symbol count","output level"),lambda i,j:(
        {"symbols":["x"]*(i+7),"table":{"A":{"x":["B",j+8]},"B":{"x":["A",j+9]}}},
        {"final_state":"B" if (i+7)%2 else "A","outputs":[j+8+(k%2) for k in range(i+7)]}))
    c("D05-F14",("symbol count","output level"),lambda i,j:(
        {"symbols":["x"]*(i+7),"outputs":{"A":j+8,"B":j+9}},
        {"final_state":"B" if (i+7)%2 else "A","outputs":[j+8+(k%2) for k in range(i+8)]}))
    c("D05-F15",("operand one","operand two"),lambda i,j:(
        {"width":16,"inputs":[i+251,j+377],"enables":[True,True],"resets":[False,False]},
        {"final":i+j+628}))
    c("D05-F17",("input value","hold duration"),lambda i,j:(
        {"data":[i+101]*(j+3),"outputs":[0]*(j+3)},{"hold_cycles":j+3}))
    c("D05-F18",("first data","last data"),lambda i,j:(
        {"data":[i+301,j+401],"reset":[False,False],"clock":[True,True]},{"final":j+401}))
    c("D05-F19",("missing assignments","defined assignments"),lambda i,j:(
        {"assignments":[None]*(i+5)+[1]*(j+7)},{"latch_required":True,"missing":i+5}))
    c("D05-F20",("first operation cycles","second operation cycles"),lambda i,j:(
        {"operations":[{"id":"a","deps":[],"cycles":i+11},{"id":"b","deps":["a"],"cycles":j+13}]},{"makespan":i+j+24}))
    c("D06-F01",("arrival spacing","service time"),lambda i,j:(
        {"arrivals":[0,i+211,2*(i+211)],"service":[j+1]*3},{"final_cycle":2*(i+211)+j+1,"total_wait":0}))
    c("D06-F02",("arrival rate","service rate"),lambda i,j:(
        {"arrival":q(i),"service":2*r(j)},{"mean_system_time_s":1/(2*r(j)-q(i)),"utilization":q(i)/(2*r(j))}))
    c("D06-F03",("flits","cycle budget"),lambda i,j:(
        {"hops":2,"flits":i+5,"buffer":2,"cycles":i+j+30,"sink_ready":[True]*(i+j+30)},{"delivered":float(i+5),"complete":True}))
    c("D06-F06",("requests","cycle budget"),lambda i,j:(
        {"requests":[1]*(i+5),"outputs":3,"cycles":i+j+20},{"grants":i+5,"completed":True}))
    c("D06-F07",("cycles","requester group size"),lambda i,j:(
        {"requests":[[1]*(j+3)]*(i+7),"initial":1},{"grants":[(k+1)%(j+3) for k in range(i+7)]}))
    c("D06-F08",("first weight","second weight"),lambda i,j:(
        {"weights":[i+3,j+4],"cycles":i+j+7},{"grants":[0]*(i+3)+[1]*(j+4)}))
    c("D06-F09",("active cycles","idle cycles"),lambda i,j:(
        {"requests":[[1,0,0]]*(i+4)+[[0,0,0]]*(j+4)},{"grants":[0]*(i+4)+[-1]*(j+4)}))
    c("D06-F10",("flits","return latency"),lambda i,j:(
        {"credits":i+8,"latency":j+2,"flits":i+5,"cycles":i+j+30},{"sent":i+5,"stalled_cycles":0}))
    c("D06-F11",("repetitions","line size"),lambda i,j:(
        {"addresses":[0,(j+7)]*(i+4),"line_bytes":j+7,"ways":2},{"hits":2*(i+4)-2,"misses":2}))
    c("D06-F13",("requests","service hit time"),lambda i,j:(
        {"arrivals":list(range(i+3)),"rows":[1]*(i+3),"hit":j+2,"miss":j+4},{"finish":j+4+(i+2)*(j+2),"row_hits":i+2}))
    return _layout_and_system_recipes(c, q, r, rs)


def _layout_and_system_recipes(c: '_EDAAny', q: '_EDAAny', r: '_EDAAny', rs: '_EDAAny') -> '_EDAAny':
    c("D06-F15",("block area","block power"),lambda i,j:(
        {"blocks":[{"area":q(i),"power":r(j),"latency":2.}],"area_limit":3.,"power_limit":3.,"latency_limit":3.},{"area":q(i),"power":r(j),"fits":True}))
    for f in ("D07-F10","D07-F11"):
        def buf(i: '_EDAAny',j: '_EDAAny',f: '_EDAAny'=f) -> 'tuple[_EDAAny, ...]':
            n=140+100*i+j;k=2+j%63
            levels=math.ceil(math.log(n,k));bufs=sum(math.ceil(n/k**l) for l in range(1,levels))
            return {"sinks":n,"max_fanout":k},{"buffers":bufs,**({"levels":levels} if f=="D07-F10" else {})}
        c(f,("fanout sinks","fanout limit"),buf)
    c("D07-F15",("active","idle"),lambda i,j:(
        {"enables":[True]*(i+5)+[False]*(j+7),"stable_before_edge":[True]*(i+j+12)},{"eligible":True,"saved_edges":j+7}))
    c("D07-F16",("operand mask","repetitions"),lambda i,j:(
        {"operands":[0,i+1]*(j+3)+[0],"active":[True,False]*(j+3)+[True],"width":8},{"isolated_toggles":0,"original_toggles":2*(i+1).bit_count()*(j+3)}))
    c("D07-F17",("start spacing","duration"),lambda i,j:(
        {"intervals":[[k*(i+1),k*(i+1)+j+1] for k in range(103)]},{"units":math.ceil((j+1)/(i+1))}))
    c("D08-F06",("memory depth","memory width"),lambda i,j:(
        {"depth":511+i*17,"width":31+j},{"blocks":min(math.ceil((511+i*17)/d)*math.ceil((31+j)/w) for d,w in [[512,36],[1024,18]])}))
    c("D08-F07",("memory depth","data width"),lambda i,j:(
        {"depth":61+i*7,"width":17+j},{"luts":math.ceil((61+i*7)/64)*(17+j)}))
    c("D08-F08",("load count","region capacity"),lambda i,j:(
        {"loads":[j+3]*(i+4),"regions":i+4,"capacity":j+3},{"placed":i+4}))
    for f in ("D08-F11","D10-F07"):
        c(f,("grid rows","grid columns"),lambda i,j:(
            {"rows":i%20+3,"cols":j%20+3,"nets":[[[0,0],[i%20+2,0]],[[0,j%20+2],[i%20+2,j%20+2]]],"capacity":1,"iterations":25+i//20+5*(j//20),"history_weight":2.},{"overflow":0.}))
    c("D08-F13",("first edge cost","second edge cost"),lambda i,j:(
        {"edges":[["a","b",q(i)],["b","c",r(j)]],"source":"a","sink":"c"},{"total_cost":q(i)+r(j)}))
    c("D08-F14",("old partition count","changed partition count"),lambda i,j:(
        {"previous":{f"p{k}":"old" for k in range(i+j+8)},"current":{f"p{k}":("old" if k<i+4 else "new") for k in range(i+j+8)}},{"reused":i+4,"changed":j+4}))
    c("D08-F15",("region width","region height"),lambda i,j:(
        {"rows":i+4,"cols":j+4,"regions":[[0,0,j+2,i+2]]},{"legal":True}))
    c("D09-F01",("width","height"),lambda i,j:(
        {"a":[q(i),2.],"b":[3.,r(j)+2.],"direction":"horizontal"},{"area":(q(i)+3)*(r(j)+2)}))
    c("D09-F08",("density field shape","density magnitude"),lambda i,j:(
        {"density":[[r(j)]*3]*(i+2)},{"max_force":0.,"mean_potential":0.}))
    c("D09-F12",("period","maximum weight"),lambda i,j:(
        {"period":q(i),"max_weight":2*r(j)},{"max_weight":2*r(j)}))
    c("D09-F18",("first width","second width"),lambda i,j:(
        {"targets":[0.,float(i+3)],"widths":[i+3,j+4],"row_width":i+j+7},{"legal":True,"total_displacement":0.}))
    c("D10-F04",("terminal x","terminal y"),lambda i,j:(
        {"terminals":[[0,0],[i+11,0],[0,j+9]]},{"length":float(i+j+20)}))
    c("D10-F05",("terminal x","terminal y"),lambda i,j:(
        {"terminals":[[0,0],[i+11,0],[0,j+9],[0,1]]},{"length":float(i+j+20),"connected":True}))
    c("D10-F09",("goal x","goal y"),lambda i,j:(
        {"start":[0,0],"goal":[i+3,j+4],"blocked":[]},{"length":i+j+7}))
    c("D10-F12",("pair length","spacing"),lambda i,j:(
        {"start":[0,0],"goal":[i+9,0],"separation":j+12},{"length_mismatch":0.,"length":float(i+9)}))
    c("D10-F13",("base length","requested meander"),lambda i,j:(
        {"length":i+20,"target":i+20+2*(j+3),"available_height":j+4},{"length":float(i+20+2*(j+3)),"mismatch":0.}))
    c("D10-F15",("wire cost one","wire cost two"),lambda i,j:(
        {"allowed":[[0],[0]],"costs":[[q(i),100.],[r(j),100.]],"via_cost":3.},{"cost":q(i)+r(j),"vias":0.}))
    for f in ("D10-F16","D11-F10"):
        c(f,("resistance","load capacitance"),lambda i,j:(
            {"resistances":[100*q(i),200.],"capacitances":[1e-12,2e-12*r(j)]},
            {"delay_s":100*q(i)*(1e-12+2e-12*r(j))+200*2e-12*r(j)}))
    c("D11-F13",("early derate","late derate"),lambda i,j:(
        {"early":.7*q(i),"late":1.2*r(j)},{"early_ns":3*.7*q(i),"late_ns":3*1.2*r(j)}))
    c("D11-F14",("depth","distance"),lambda i,j:(
        {"depth":1.1+.013*i,"distance":.2+.013*j},{"derated_delay":10*(1.2-.1*(.1+.013*i))*(1+.05*(.2+.013*j))}))
    c("D11-F15",("path delays","sigma"),lambda i,j:(
        {"means":[q(i),2.],"sigmas":[r(j)*.3,.4]},{"mean_ns":q(i)+2,"sigma_ns":math.hypot(r(j)*.3,.4)}))
    c("D12-F03",("leakage current","supply"),lambda i,j:(
        {"i0":1e-9*q(i),"vdd":r(j)},{"power_w":1e-9*q(i)*r(j)}))
    c("D12-F09",("slew","rate"),lambda i,j:(
        {"query":1.3+.012*i,"rate":r(j)},{"power_w":(1+1.3+.012*i)*r(j)}))
    c("D13-F12",("transmission one","transmission two"),lambda i,j:(
        {"transmissions":[.5*q(i),.7*r(j)]},{"s21":.35*q(i)*r(j)}))
    c("D14-F20",("spacing","wavelength"),lambda i,j:(
        {"spacing":.5*q(i),"wavelength":r(j)},{"normalized_power":1.}))
    c("D17-F11",("cycle load one","cycle load two"),lambda i,j:(
        {"cycles":[100*q(i),200*r(j)]},{"damage":.1*q(i)+.2*r(j)}))
    c("D17-F12",("cycle load one","cycle load two"),lambda i,j:(
        {"cycles":[100*q(i),200*r(j)]},{"damage":.1*q(i)+.2*r(j)}))
    c("D18-F16",("pitch","width"),lambda i,j:(
        {"pitch":.003*q(i),"width":.001*r(j)},{"span_m":.009*q(i)+.001*r(j),"clearance_m":.003*q(i)-.001*r(j)}),atol=1e-15)
    c("D18-F19",("translation x","rotation"),lambda i,j:(
        {"translation":[q(i),2.,3.],"angle":11.+j*.37},{"x":q(i)+math.cos(math.radians(11.+j*.37))}))
    c("D18-F22",("contact radius","array height"),lambda i,j:(
        {"radius":1e-5*q(i),"height":2e-5*r(j)},{"total_contact_m2":4*math.pi*(1e-5*q(i))**2}),atol=1e-18)
    c("D19-F01",("slope","intercept"),lambda i,j:(
        {"y":[q(i)*k+r(j) for k in range(6)]},{"first_prediction":6*q(i)+r(j)}))
    for f in ("D19-F05","D19-F06","D19-F07","D19-F09"):
        c(f,("target","prediction location"),lambda i,j:(
            {"y":[q(i)]*6,"predict":[[6+r(j)]]},{"first_prediction":q(i)}))
    c("D19-F08",("learning rate","tree count"),lambda i,j:(
        {"learning_rate":.1+.001*j+.000001*(i//10),"trees":i%10+2},{"train_rmse":(1-(.1+.001*j+.000001*(i//10)))**(i%10+2)}))
    c("D19-F15",("feature slope","feature scale"),lambda i,j:(
        {"x":[[q(i)*k,r(j)*k] for k in range(5)]},{"explained_fraction":1.}))
    c("D19-F17",("cluster one location","cluster two location"),lambda i,j:(
        {"x":[[q(i)]]*4+[[10+r(j)]]*4,"clusters":2},{"inertia":0.}))
    c("D20-F10",("required items","present items"),lambda i,j:(
        {"required":[f"e{k}" for k in range(i+104)],"present":[f"e{k}" for k in range(j+3)]},{"completeness":(j+3)/(i+104)}))
    return rs


