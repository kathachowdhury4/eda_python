"""Third family-grid recipe wave: independent logic and physical fixtures."""
from typing import Any as _EDAAny
import math, cmath
from .expansion import Recipe
from .campaign009 import divider, net_chain
from .models import MODELS

def recipes() -> '_EDAAny':
    out={}
    def c(fid: '_EDAAny',axes: '_EDAAny',fn: '_EDAAny',rtol: 'float'=1e-7,atol: 'float'=1e-12) -> None:out[fid]=Recipe(axes,fn,rtol,atol)
    def a(i: '_EDAAny') -> '_EDAAny':return .82371+i*.00231
    def b(j: '_EDAAny') -> '_EDAAny':return 1.02713+j*.00117
    def net(i: '_EDAAny',j: '_EDAAny') -> 'dict[str, _EDAAny]':
        n=i+3;m=j+5
        gates=[{"id":f"u{k}","op":"OR","args":["a" if k==0 else f"u{k-1}","b"]} for k in range(n)]
        gates += [{"id":f"v{k}","op":"AND","args":[f"u{n-1}" if k==0 else f"v{k-1}","c"]} for k in range(m)]
        gates.append({"id":"y","op":"BUF","args":[f"v{m-1}"]})
        return {"inputs":["a","b","c"],"gates":gates,"outputs":["y"]}
    c("D05-F01",("OR stages","AND stages"),lambda i,j:({"net":net(i,j)},{"minterms":3}))
    c("D05-F08",("OR stages","AND stages"),lambda i,j:({"net":net(i,j)},{"and_nodes":i+j+8}))
    c("D05-F11",("OR stages","AND stages"),lambda i,j:({"net":net(i,j),"values":{"a":1,"b":0,"c":1}},{"first_output":1}))
    c("D07-F01",("OR stages","AND stages"),lambda i,j:({"net":net(i,j)},{"equivalent":True,"minterms":3}))
    c("D07-F03",("OR stages","AND stages"),lambda i,j:({"net":net(i,j)},{"equivalent":True,"truth_vectors":8.}))
    c("D07-F04",("OR stages","AND stages"),lambda i,j:({"net":net(i,j)},{"equivalent":True,"removed":float(i+j+7)}))
    c("D07-F20",("OR stages","AND stages"),lambda i,j:({"net":net(i,j),"changed":["u0"]},{"affected":float(i+j+9)}))
    c("D16-F02",("OR stages","AND stages"),lambda i,j:({"net":net(i,j),"vectors":[{"a":0,"b":0,"c":0},{"a":1,"b":0,"c":1}]},{"final_first_output":1}))
    c("D16-F10",("left stages","right stages"),lambda i,j:({"left":net(i,1),"right":net(1,j)},{"equivalent":True,"checked":8}))
    for f in ("D16-F16","D16-F17"):
        c(f,("OR stages","AND stages"),lambda i,j:({"net":net(i,j),"fault_net":"u0","stuck":0},{"detected":True}))
    c("D16-F14",("OR stages","AND stages"),lambda i,j:({"net":net(i,j),"site":f"v{j+4}","stuck":0},{"detected_vectors":3}))
    c("D16-F15",("OR stages","AND stages"),lambda i,j:({"net":net(i,j),"first":{"a":0,"b":0,"c":1},"second":{"a":1,"b":0,"c":1},"fault_node":"u0","direction":"rise"},{"detected":True}))
    names=list("abcdefgh")
    def canonical(i: '_EDAAny',j: '_EDAAny',pos: 'bool'=False) -> 'tuple[_EDAAny, ...]':
        on=[i,110+j]
        if pos:on_input=[k for k in range(256) if k not in on]
        else:on_input=on
        def term(x: '_EDAAny') -> '_EDAAny':return "(" + (" | " if pos else " & ").join(("~" if bool((x>>(7-k))&1)==pos else "")+v for k,v in enumerate(names))+")"
        return {"inputs":names,"minterms":on_input},{"expression":(" & " if pos else " | ").join(term(x) for x in on)}
    c("D05-F02",("first minterm","second minterm"),lambda i,j:canonical(i,j))
    c("D05-F03",("first maxterm","second maxterm"),lambda i,j:canonical(i,j,True))
    c("D05-F05",("first minterm","second minterm"),lambda i,j:({"inputs":names,"minterms":[i,110+j]},{"equivalent":True,"minterms":2}))
    c("D05-F06",("first minterm","second minterm"),lambda i,j:({"width":8,"ones":[i,110+j],"dont_cares":[]},{"equivalent":True,"cubes":float(1 if (i^(110+j)).bit_count()==1 else 2)}))
    def bdd(i: '_EDAAny',j: '_EDAAny') -> 'tuple[_EDAAny, ...]':
        bits=[int(k in (i,110+j)) for k in range(256)]
        # Independent symbolic Shannon node-set construction.
        def build(arr: '_EDAAny',d: '_EDAAny') -> '_EDAAny':
            if len(set(arr))==1:return arr[0]
            lo=build(arr[:len(arr)//2],d+1);hi=build(arr[len(arr)//2:],d+1)
            if lo==hi:return lo
            node=(d,lo,hi);nodes.add(node);return node
        nodes=set();build(bits,0)
        return {"variables":names,"bits":bits},{"nonterminal_nodes":len(nodes)}
    c("D05-F07",("first minterm","second minterm"),bdd)
    c("D05-F09",("XOR count","majority stages"),lambda i,j:(
        {"inputs":{"a":1,"b":0,"c":1},"nodes":[{"id":"x","op":"MAJ","args":["a","b","c"]}]+
         [{"id":f"g{k}","op":"XOR","args":["x" if k==0 else f"g{k-1}","a"]} for k in range(i+3)]+
         [{"id":f"h{k}","op":"MAJ","args":[f"g{i+2}" if k==0 else f"h{k-1}","a","b"]} for k in range(j+3)],"output":f"h{j+2}"},
        {"output":float((i+4)%2)}))
    return _layout_and_learning_recipes(c, a, b, net, out)


def _layout_and_learning_recipes(c: '_EDAAny', a: '_EDAAny', b: '_EDAAny', net: '_EDAAny', out: '_EDAAny') -> '_EDAAny':
    c("D05-F10",("ones","zeros"),lambda i,j:({"op":"XOR","values":[str((i*100+j+1)>>k&1) for k in range(16)]},{"output":str((i*100+j+1).bit_count()%2)}))
    c("D05-F12",("complete transaction cycles","busy tick count"),lambda i,j:({"events":["start","stop"]*(i+7)+["start"]+["tick"]*(j+11)},{"final_state":"busy"}))
    c("D06-F12",("writes","reads"),lambda i,j:({"events":[[0,"W"]]*(i+4)+[[1,"R"]]*(j+7)},{"invalidations":0,"final_state":"SS"}))
    c("D07-F02",("leaf count","group size"),lambda i,j:({"leaves":[f"x{k}" for k in range(200+100*i+j)]},{"depth":math.ceil(math.log2(200+100*i+j)),"and_nodes":199+100*i+j}))
    c("D07-F06",("chain length","selected node"),lambda i,j:({"net":net_chain(110+i),"node":f"g{j+3}","k":2},{"cut_count":j+5}))
    c("D07-F08",("primitive stages","characterized cell delay"),lambda i,j:({"stages":2*(i+4),"delay":[2.,b(j)],"span":[1,2]},{"delay":(i+4)*b(j)}))
    c("D07-F09",("primitive stages","delay constraint"),lambda i,j:({"stages":i%16+4,"span":[1,2],"delay":[1.,1.5],"area":[.5+a(i//16)*.01,2.],"budget":i%16+4+b(j)},{"area":(.5+a(i//16)*.01)*(i%16+4),"delay":float(i%16+4)}))
    c("D07-F18",("delay","leakage"),lambda i,j:({"fast_delay":[a(i),a(i)],"slow_delay":[2.,2.],"fast_leak":[3*b(j),3*b(j)],"slow_leak":[1.,1.],"budget":2*a(i)},{"leakage":6*b(j)}))
    c("D08-F02",("LUT count","shared input count"),lambda i,j:({"functions":[{"name":f"f{k}","inputs":[f"a{t}" for t in range(2+j%4)]} for k in range(i+7)],"max_inputs":2+j%4},{"sites":math.ceil((i+7)/2)}))
    c("D08-F03",("LUT count","logic block capacity"),lambda i,j:({"luts":[{"name":f"f{k}","inputs":["a","b"]} for k in range(i+5)],"luts_per_clb":j%30+3,"pins_per_clb":3+j//30},{"clbs":math.ceil((i+5)/(j%30+3))}))
    c("D08-F10",("bank A capacity","bank B capacity"),lambda i,j:({"bank_capacity":[i+3,j+3],"pins":[[0,1.8]]*(i+3)+[[1,3.3]]*(j+3)},{"legal":True}))
    c("D08-F12",("x distance","y distance"),lambda i,j:({"anchors":[[0.,0.],[a(i),0.]],"sites":[[0.,b(j)],[a(i),b(j)]],"weights":[1.,1.]},{"cost":2*b(j),"assigned":2}))
    c("D09-F02",("macro width","macro height"),lambda i,j:({"sizes":{"A":[a(i),1.],"B":[2.,b(j)]}},{"area":(a(i)+2)*max(1.,b(j))}))
    c("D09-F09",("smoothing gamma","coincident point"),lambda i,j:({"gamma":a(i),"points":[[b(j),b(j)],[b(j),b(j)]]},{"smooth_wirelength":4*a(i)*math.log(2)}))
    c("D09-F10",("smoothing gamma","point separation"),lambda i,j:({"gamma":a(i),"points":[[0.,0.],[2*b(j),0.]]},{"smooth_wirelength":2*b(j)*math.tanh(b(j)/a(i))}))
    c("D09-F14",("x distance","y distance"),lambda i,j:({"anchors":[[0.,0.],[a(i),0.]],"sites":[[0.,b(j)],[a(i),b(j)]],"cell_regions":["A","B"],"site_regions":["A","B"]},{"cost":2*b(j),"placed":2}))
    c("D09-F17",("first width","second width"),lambda i,j:({"widths":{"a":i+2,"b":j+2},"targets":{"a":[0,0],"b":[i+2,0]},"sites":i+j+4},{"placed":2,"overlap":False}))
    for f in ("D10-F01","D10-F02","D10-F03"):
        c(f,("row count","column count"),lambda i,j:({"rows":i%20+7,"cols":j%20+7,"start":[i//20,j//20],"goal":[i%20+6,j%20+6],"blocked":[]},{"length":abs(i%20+6-i//20)+abs(j%20+6-j//20)}))
    c("D10-F17",("sink separation","arrival difference"),lambda i,j:(
        {"sink_a":[0.,0.],"sink_b":[10*a(i),0.],"arrival_a":0.,"arrival_b":b(j)},
        {"skew":0.}))
    c("D11-F01",("path edge 1","path edge 2"),lambda i,j:({"edges":[["a","b",a(i)],["b","y",b(j)]],"endpoint":"y"},{"arrival_ns":a(i)+b(j)}))
    c("D11-F08",("slew query","load query"),lambda i,j:({"query":[1.1+.017*i,2.1+.017*j]},{"delay":1+2*(.1+.017*i)+(.1+.017*j)}))
    c("D12-F05",("zero cycles","one cycles"),lambda i,j:({"bits":[0]*(i+3)+[1]*(j+3)},{"rising_activity":1/(i+j+5)}))
    c("D12-F10",("power off duration","power on duration"),lambda i,j:({"states":["ON"]*(i+3)+["OFF"]*(j+3)+["ON"],"preserve":False},{"legal":True}))
    c("D12-F15",("supply","resistance"),lambda i,j:({"voltage":a(i),"r":.1*b(j)},{"final_v":a(i)}))
    c("D14-F09",("wavevector","translation distance"),lambda i,j:({"k":[a(i),0.,0.],"translation":[b(j),0.,0.]},{"real":math.cos(a(i)*b(j)),"imag":math.sin(a(i)*b(j))}))
    c("D14-F10",("source position","time steps"),lambda i,j:({"cells":205,"steps":j+3,"source":i+2},{"peak_cell":float(i+j+5),"energy":1.}))
    c("D15-F02",("equilibrium temperature","step duration"),lambda i,j:(
        {"initial":300*a(i),"hot":300*a(i),"cold":300*a(i),"dt":.001*b(j)},{"final_max_k":300*a(i),"final_min_k":300*a(i)}))
    c("D16-F03",("Hamming-weight count","seed"),lambda i,j:({"width":12,"weight":5,"count":i+3,"seed":j+111},{"valid":i+3,"unique":i+3}))
    for f in ("D16-F05","D20-F03"):
        c(f,("response pairs","response latency"),lambda i,j,f=f:(
            {"request":([1]+[0]*(j%70+2))*(i+3),"ack":([0]*(j%70+2)+[1])*(i+3),"bound":j%70+2+100*(j//70)},{"violations":0,"pending":0,**({"passed":True} if f=="D20-F03" else {})}))
    c("D16-F09",("path length","unreachable component"),lambda i,j:({"edges":[[k,k+1] for k in range(i+7)]+[[500+k,501+k] for k in range(j+3)],"initial":0,"bad":[900]},{"safe":True,"reachable":i+8}))
    c("D16-F12",("unsafe crossings","safe crossings"),lambda i,j:({"crossings":[["a","b",0]]*(i+5)+[["a","b",2]]*(j+7)},{"unsafe":i+5}))
    c("D16-F13",("unsafe crossings","safe crossings"),lambda i,j:({"crossings":[["a","b",False]]*(i+5)+[["a","b",True]]*(j+7)},{"unsafe":i+5}))
    c("D16-F18",("flop count","chain count"),lambda i,j:({"flops":[f"q{k}" for k in range(200+i)],"chains":j+3},{"max_length":math.ceil((200+i)/(j+3)),"min_length":(200+i)//(j+3)}))
    c("D18-F02",("overlap rectangle x","overlap rectangle y"),lambda i,j:({"a":[[0.,0.,2.,2.]],"b":[[a(i),b(j),a(i)+2,b(j)+2]],"operation":"intersection"},{"area":(2-a(i))*(2-b(j))}))
    c("D18-F04",("solid offset x","solid offset y"),lambda i,j:({"offset":[.001*a(i),.001*b(j),0.],"operation":"intersection"},{"volume_m3":(.002-.001*a(i))*(.002-.001*b(j))*.002}),atol=1e-14)
    c("D18-F11",("point x","point y"),lambda i,j:({"point":[2+a(i),3+b(j),0.]},{"distance_m":math.hypot(1+a(i),1+b(j))}))
    c("D18-F14",("layer thickness","dielectric constant"),lambda i,j:({"thicknesses":[a(i),1.],"epsilon_r":[2.,4*b(j)]},{"effective_epsilon":(a(i)+1)/(a(i)/2+1/(4*b(j)))}))
    c("D18-F24",("layer thickness","conductivity"),lambda i,j:({"thicknesses":[.001*a(i),.001],"conductivities":[10.,20*b(j)]},{"k_through":(.001*a(i)+.001)/(.001*a(i)/10+.001/(20*b(j)))}))
    c("D19-F02",("ridge regularization","prediction point"),lambda i,j:({"alpha":a(i),"predict":[[5+b(j)]]},{"first_prediction":4+(5+b(j)-1.5)*10/(5+a(i))}))
    c("D19-F03",("lasso regularization","prediction point"),lambda i,j:({"alpha":.5*a(i),"predict":[[5+b(j)]]},{"first_prediction":4+(5+b(j)-1.5)*max(0.,2-.5*a(i)/1.25)}))
    c("D19-F14",("sample size","seed"),lambda i,j:({"samples":120+i,"seed":100+j},{"test_mse_lt_1e_10":True}))
    c("D19-F16",("seed","outlier magnitude"),lambda i,j:({"seed":100+i,"x":[[.01*k] for k in range(4)]+[[50.+j]]},{"anomalies":1}))
    c("D19-F25",("episodes","seed"),lambda i,j:({"episodes":500+5*i,"seed":100+j},{"goal_reached":True}))
    for fid in ("D07-F02","D08-F02"):out.pop(fid,None)
    return out


