"""Fifth wave covering remaining broad input spaces, with finite exceptions."""
from typing import Any as _EDAAny
import itertools,math
from .expansion import Recipe
from .family_grid_recipes2 import recipes as wave3
from .models import MODELS

def recipes() -> 'dict[_EDAAny, _EDAAny]':
    out={}
    def c(f: '_EDAAny',axes: '_EDAAny',fn: '_EDAAny',rtol: 'float'=1e-7,atol: 'float'=1e-12) -> None:out[f]=Recipe(axes,fn,rtol,atol)
    def a(i: '_EDAAny') -> '_EDAAny':return .88137+.00171*i
    def b(j: '_EDAAny') -> '_EDAAny':return 1.03111+.00149*j
    c("D01-F07",("mean free time","flight speed"),lambda i,j:(
        {"tau":1e-12*a(i),"speed":1e5*b(j),"particles":50000,"seed":311},{"mean_displacement_m":1e-7*a(i)*b(j),"mean_time_s":1e-12*a(i)}),rtol=.03,atol=1e-16)
    c("D05-F04",("truth-table word high","truth-table word low"),lambda i,j:(
        {"inputs":list("abcd"),"ones":[k for k in range(16) if (100*i+j+117)>>k&1],"dont_cares":[]},
        {"truth_signature":100*i+j+117}))
    # Reference cut count on two repeated gate groups. Terminal BUF adds one singleton.
    base=wave3()["D05-F01"].factory
    c("D07-F07",("OR chain length","AND chain length"),lambda i,j:(
        {"net":base(i,j)[0]["net"],"k":3},{"output_cuts":i+j+10}))
    triples=list(itertools.islice(itertools.combinations(range(64),3),9800))
    def lut(i: '_EDAAny',j: '_EDAAny') -> 'tuple[_EDAAny, ...]':
        selected=triples[100*i+j];names=list("abcdef");gates=[];terms=[]
        for k,v in enumerate(names):gates.append({"id":"n_"+v,"op":"NOT","args":[v]})
        for ix,t in enumerate(selected):
            name=f"m{ix}";gates.append({"id":name,"op":"AND","args":[v if t>>(5-k)&1 else "n_"+v for k,v in enumerate(names)]});terms.append(name)
        gates.append({"id":"y","op":"OR","args":terms})
        return {"net":{"inputs":names,"gates":gates,"outputs":["y"]},"k":6},{"mask":sum(1<<t for t in selected),"inputs":6,"luts":1}
    c("D08-F01",("three-minterm function row","three-minterm function column"),lut)
    c("D08-F02",("group A LUT count","group B LUT count"),lambda i,j:(
        {"functions":[{"name":f"a{k}","inputs":["a","b"]} for k in range(i+5)]+[{"name":f"b{k}","inputs":["c","d"]} for k in range(j+7)],"max_inputs":2},{"sites":math.ceil((i+5)/2)+math.ceil((j+7)/2)}))
    c("D09-F03",("root width","left child width"),lambda i,j:(
        {"sizes":[[i+3,1],[j+3,1],[1,1]]},{"area":float(2*(i+j+6))}))
    c("D09-F04",("rectangle width","rectangle height"),lambda i,j:(
        {"sizes":[[i+1,j+1]],"columns":i+2},{"height":float(j+1)}))
    def graph(i: '_EDAAny',j: '_EDAAny') -> 'tuple[_EDAAny, ...]':
        x=a(i);y=b(j)
        return {"adjacency":[[0.,x,0.,0.],[x,0.,y,0.],[0.,y,0.,x],[0.,0.,x,0.]]},{"cut_weight":y}
    c("D09-F15",("outer edge weight","middle edge weight"),graph)
    c("D09-F16",("net multiplicity A","net multiplicity B"),lambda i,j:(
        {"vertices":4,"nets":[[0,1]]*(i+5)+[[2,3]]*(j+7),"partition":[0,0,1,1],"imbalance":2,"passes":4},{"cut":0.}))
    c("D09-F20",("block width","block height"),lambda i,j:(
        {"sizes":[[i+1,j+1]],"columns":i+1,"rows":j+1},{"legal":True}))
    def reroute(i: '_EDAAny',j: '_EDAAny') -> 'tuple[_EDAAny, ...]':
        x=i%12+2;y=j%12+2;r=x+2+i//12;c=y+2+j//12
        old=[[k,0] for k in range(x+1)]+[[x,k] for k in range(1,y+1)]
        return {"rows":r,"cols":c,"start":[0,0],"goal":[x,y],"old_path":old,"blocked":[[1,0]]},{"length":float(x+y),"rerouted":True}
    c("D10-F08",("grid rows","grid columns"),reroute)
    c("D15-F09",("viscosity","time step"),lambda i,j:(
        {"n":8,"viscosity":.02*a(i),"dt":.002*b(j),"steps":10},{"relative_error":0.}),atol=1e-5)
    c("D16-F11",("output value A","output value B"),lambda i,j:(
        {"left":{"A":{"x":["B",i+7]},"B":{"x":["A",j+9]}},"right":{"q0":{"x":["q1",i+7]},"q1":{"x":["q0",j+9]}}},{"equivalent":True,"reachable_pairs":2}))
    def lvs(i: '_EDAAny',j: '_EDAAny') -> 'tuple[_EDAAny, ...]':
        n=8;code=100*i+j+101
        types=["P" if code>>k&1 else "N" for k in range(n)]
        edges=[[k,k+1,"R" if code>>(k+8)&1 else "C"] for k in range(n-1)]
        return {"types_a":types,"types_b":list(reversed(types)),"edges_a":edges,"edges_b":[[n-1-x,n-1-y,t] for x,y,t in edges]},{"equivalent":True}
    c("D16-F20",("device type bits","edge device bits"),lvs)
    def yield_ref(i: '_EDAAny',j: '_EDAAny') -> 'tuple[_EDAAny, ...]':
        mu=.1*a(i);sig=.8*b(j);lo=-1.;hi=1.5
        return {"mean":mu,"sigma":sig,"lower":lo,"upper":hi,"samples":50000,"seed":713},{"yield_fraction":.5*(math.erf((hi-mu)/(math.sqrt(2)*sig))-math.erf((lo-mu)/(math.sqrt(2)*sig)))}
    c("D17-F17",("process mean","process deviation"),yield_ref,.03,.003)
    c("D17-F18",("failure threshold","importance shift"),lambda i,j:(
        {"threshold":1.4*a(i),"shift":1.5*b(j),"samples":50000,"seed":991},{"estimate":.5*math.erfc(1.4*a(i)/math.sqrt(2)),"analytic":.5*math.erfc(1.4*a(i)/math.sqrt(2))}),.06,.0002)
    c("D18-F09",("tetrahedron x","tetrahedron y"),lambda i,j:(
        {"vertices":[[0.,0.,0.],[a(i),0.,0.],[0.,b(j),0.],[0.,0.,1.]]},{"children":2.,"volume":a(i)*b(j)/6}))
    c("D18-F12",("query x extent","query y extent"),lambda i,j:(
        {"query":[.2*a(i),.2*b(j),.2,.8,.8,.8]},{"matches":1}))
    c("D19-F20",("posterior mean","constraint bound"),lambda i,j:(
        {"means":[0.,b(j)],"bound":.1*a(i)},{"selected_index":1}))
    c("D19-F23",("target x","target y"),lambda i,j:(
        {"target":[.25*a(i),-.5*b(j)]},{"near_optimum":True}))
    c("D20-F01",("authorized nonmatching docs","denied matching docs"),lambda i,j:(
        {"documents":[{"id":"good","text":"clock timing evidence","allowed":True,"revision":"r1"}]+[{"id":f"x{k}","text":"geometry shape","allowed":True,"revision":"r1"} for k in range(i+3)]+[{"id":f"y{k}","text":"clock timing restricted","allowed":False,"revision":"r1"} for k in range(j+5)]},{"sources":1.,"abstained":False}))
    c("D20-F04",("OR stages","AND stages"),lambda i,j:(
        {"net":base(i,j)[0]["net"]},{"vectors":8,"input_coverage":1.}))
    c("D20-F05",("diagnostic matches","noise records"),lambda i,j:(
        {"records":[{"id":"RUN-A","text":"thermal residual exceeded tolerance"}]+[{"id":f"other{k}","text":"thermal residual"} for k in range(i+3)]+[{"id":f"noise{k}","text":"layout completed"} for k in range(j+5)],"limit":2},{"matches":2,"top_id":"RUN-A"}))
    return out
