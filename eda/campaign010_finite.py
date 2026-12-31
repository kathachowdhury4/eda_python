"""Bounded family coverage, including deliberately finite test spaces.

Finite-purpose families are not duplicated by changing arbitrary identifiers
to pad the 20-slot allocation target. Exact meaningful cases use slot subsets.
"""
from typing import Any as _EDAAny
import math
from itertools import product
from .campaign009 import net_chain

def register(case: '_EDAAny') -> None:
    def sweep(fid: '_EDAAny',fn: '_EDAAny',rtol: 'float'=1e-7,atol: 'float'=1e-12,profiles: 'tuple[_EDAAny, ...]'=("P05","P10")) -> None:
        for band,p in enumerate(profiles):
            case(fid,p,lambda m,s,fn=fn,band=band:fn(m,s+20*band),rtol,atol)
    def kmap(m: '_EDAAny',i: '_EDAAny') -> 'tuple[_EDAAny, ...]':
        # A 4-variable implicant fixes three literals; variable j is don't-care.
        # Two on-set minterms differ only on the free bit. Forty possible
        # patterns would repeat, so only the first 32 are admissible.
        names=list("abcd");j=(i-1)//8;v=(i-1)%8;fixed=[k for k in range(4) if k!=j]
        bits={k:(v>>(2-a))&1 for a,k in enumerate(fixed)}
        ones=[n for n in range(16) if all((n>>(3-k))&1==b for k,b in bits.items())]
        expression=" & ".join([names[k] for k in fixed if bits[k]]+["~"+names[k] for k in fixed if not bits[k]])
        return {"inputs":names,"ones":ones,"dont_cares":[]},{"expression":expression}
    case("D05-F04","P10",kmap,1e-7,1e-12)
    case("D05-F04","P08",lambda m,s:kmap(m,s+20),1e-7,1e-12,slots=range(1,13))
    sweep("D05-F05",lambda m,i:({"inputs":list("abcdef"),"minterms":[i]},{"equivalent":True,"minterms":1}),profiles=("P08","P10"))
    def minterm_net(i: '_EDAAny') -> 'dict[str, _EDAAny]':
        names=list("abcdef");gates=[];terms=[]
        for k,n in enumerate(names):
            if (i>>(5-k))&1:terms.append(n)
            else:gates.append({"id":"not_"+n,"op":"NOT","args":[n]});terms.append("not_"+n)
        gates.append({"id":"y","op":"AND","args":terms})
        return {"inputs":names,"gates":gates,"outputs":["y"]}
    sweep("D08-F01",lambda m,i:({"net":minterm_net(i),"k":6},{"mask":1<<i,"inputs":6,"luts":1}),profiles=("P08","P10"))
    sweep("D07-F04",lambda m,i:({"net":net_chain(i+2)},{"equivalent":True,"removed":float(i+1)}))
    sweep("D07-F06",lambda m,i:({"net":net_chain(i+2),"node":f"g{i+1}","k":2},{"cut_count":i+3}))
    sweep("D07-F07",lambda m,i:({"net":net_chain(i+2),"k":2},{"output_cuts":i+3}))
    widths=[1,2,3,5,6,7,8]
    case("D16-F07","P05",lambda m,s:({"width":widths[s-1]},{"equivalent":True,"checked":2**(2*widths[s-1])}),1e-7,1e-12,slots=range(1,len(widths)+1))
    def lvs(m: '_EDAAny',i: '_EDAAny') -> 'tuple[_EDAAny, ...]':
        n=7;types=["P" if j%2 else "N" for j in range(n)];edges=[[j,j+1,"R" if (i>>j)&1 else "C"] for j in range(n-1)]
        return {"types_a":types,"types_b":list(reversed(types)),"edges_a":edges,"edges_b":[[n-1-a,n-1-b,k] for a,b,k in edges]},{"equivalent":True}
    sweep("D16-F20",lvs,profiles=("P08","P10"))
    # Stochastic comparisons against a known normal distribution; sample noise
    # has an explicit statistical tolerance, not exact deterministic equality.
    sweep("D17-F17",lambda m,i:({"mean":.01*i,"lower":-1.,"upper":1.5,"samples":20000,"seed":600+i},{"yield_fraction":.5*(math.erf((1.5-.01*i)/math.sqrt(2))-math.erf((-1-.01*i)/math.sqrt(2)))}),rtol=.03,atol=.003,profiles=("P07","P10"))
    sweep("D17-F18",lambda m,i:({"threshold":.75+.03*i,"shift":1.5,"samples":25000,"seed":800+i},{"estimate":.5*math.erfc((.75+.03*i)/math.sqrt(2)),"analytic":.5*math.erfc((.75+.03*i)/math.sqrt(2))}),rtol=.06,atol=.0002,profiles=("P07","P10"))
    # Held-out data/physics benchmark thresholds are predeclared.
    sweep("D19-F10",lambda m,i:({"samples":110+2*i,"iterations":600},{"test_rmse_lt_01":True}),profiles=("P05","P10"))
    sweep("D19-F12",lambda m,i:({"size":i+9},{"test_mse_lt_1e_10":True}),profiles=("P05","P10"))
    sweep("D19-F13",lambda m,i:({"nodes":90+i},{"max_error_lt_01":True}),profiles=("P06","P10"))
    sweep("D19-F14",lambda m,i:({"samples":110+i},{"test_mse_lt_1e_10":True}),profiles=("P05","P10"))
    sweep("D19-F25",lambda m,i:({"episodes":320+5*i},{"goal_reached":True}),profiles=("P06","P10"))
    # Exact finite operator/width combinations. The nominal ADD width 3 is excluded.
    opts=[(w,o) for w,o in product(range(1,7),("ADD","AND","XOR")) if (w,o)!=(3,"ADD")]
    case("D20-F02","P10",lambda m,s:({"width":opts[s-1][0],"operator":opts[s-1][1]},{"verified":True,"vectors":float(2**(2*opts[s-1][0]))}),1e-7,1e-12,slots=range(1,len(opts)+1))
    # Exact expected routing results, not inferred from the implementation.
    tasks=[("ml surrogate","D19-F01"),("cad stack","D18-F03"),("nonlinear diode dc","D04-F03"),("transient thermal simulation","D15-F02"),("electrostatic field","D14-F13"),("digital event simulation","D16-F01"),("bayesian design optimization","D19-F18"),("assertion verification","D20-F03"),("solid boolean design","D18-F04")]
    case("D20-F07","P10",lambda m,s:({"task":tasks[s-1][0]},{"selected_family":tasks[s-1][1],"requires_approval":True}),1e-7,1e-12,slots=range(1,len(tasks)+1))
    options=[(state,equal,allowed) for state,equal,allowed in product(("draft","submitted","approved","rejected","expired","executed"),(False,True),(False,True)) if not (state=="approved" and equal and allowed)]
    def approval(m: '_EDAAny',s: '_EDAAny') -> 'tuple[_EDAAny, ...]':
        state,equal,allowed=options[s-1]
        return {"state":state,"plan_hash":"plan-A","approved_hash":"plan-A" if equal else "plan-B","allowlisted":allowed},{"allowed":False}
    case("D20-F09","P10",approval,1e-7,1e-12)
