"""Additional independently constructed logic, resource and interface fixtures."""
from typing import Any as _EDAAny
import math,random
from .campaign009 import net_chain
def register(case: '_EDAAny') -> None:
    def c(f: '_EDAAny',p: '_EDAAny',fn: '_EDAAny',rt: 'float'=1e-7,at: 'float'=1e-12) -> None:case(f,p,fn,rt,at)
    profiles=("P02","P03","P04","P07")
    names=list("abcdefgh")
    def terms(p: '_EDAAny',s: '_EDAAny') -> 'list[_EDAAny]':
        # Independent fixture lattice; true minterms low density, high density
        # and single-constraint change. Randomly selected cube location and
        # size in P07 remains reproducible.
        if p=="P02":return [s+2]
        if p=="P03":return list(range(32+s,96+s))
        if p=="P04":return [4*s,4*s+1,4*s+2,4*s+3]
        k=random.Random(12021+s).randrange(0,64)
        return [4*k,4*k+1] # seeded location, with unique s embedded in real constraint below
    # P07 unique independent cube coordinates from a seeded permutation.
    perm=random.Random(12021).sample(list(range(64)),20)
    def on(p: '_EDAAny',s: '_EDAAny') -> '_EDAAny':
        if p=="P07":return [4*perm[s-1],4*perm[s-1]+1]
        return terms(p,s)
    def can(p: '_EDAAny',s: '_EDAAny',pos: 'bool'=False) -> 'tuple[_EDAAny, ...]':
        selected=on(p,s)
        if not pos:
            def term(i: '_EDAAny') -> '_EDAAny':return "("+" & ".join(x if (i>>(7-j))&1 else "~"+x for j,x in enumerate(names))+")"
            return {"inputs":names,"minterms":selected},{"expression":" | ".join(term(i) for i in selected)}
        def term(i: '_EDAAny') -> '_EDAAny':return "("+" | ".join("~"+x if (i>>(7-j))&1 else x for j,x in enumerate(names))+")"
        selected=[i for i in range(256) if i not in selected]
        return {"inputs":names,"minterms":selected},{"expression":" & ".join(term(i) for i in range(256) if i not in selected)}
    # Use moderate upper workload for expensive exact minimization.
    for p in profiles:
        c("D05-F02",p,lambda m,s,p=p:can(p,s))
        c("D05-F03",p,lambda m,s,p=p:can(p,s,True))
        # Minimized cube exact cardinality checked across all truth vectors.
        c("D05-F05",p,lambda m,s,p=p:({"inputs":names,"minterms":on(p,s)},{"equivalent":True,"minterms":len(on(p,s))}))
    for p in ("P02","P04","P07"):
        c("D05-F06",p,lambda m,s,p=p:({"width":8,"ones":on(p,s),"dont_cares":[]},{"cubes":1.,"equivalent":True}))
        c("D05-F07",p,lambda m,s,p=p:({"variables":names,"bits":[int(k in on(p,s)) for k in range(256)]},{"nonterminal_nodes":8 if p=="P02" else 6 if p=="P04" else 7}))
    def sz(p: '_EDAAny',s: '_EDAAny') -> '_EDAAny':return {"P02":s+3,"P03":s+67,"P04":s+25,"P07":random.Random(12022).sample(range(46,66),20)[s-1]}[p]
    for p in profiles:
        c("D05-F09",p,lambda m,s,p=p:({"inputs":{"a":1,"b":0,"c":1},"nodes":[{"id":"base","op":"MAJ","args":["a","b","c"]}]+[{"id":f"x{j}","op":"XOR","args":["base" if j==0 else f"x{j-1}","a"]} for j in range(sz(p,s))],"output":f"x{sz(p,s)-1}"},{"output":float(1-sz(p,s)%2)}))
        c("D05-F10",p,lambda m,s,p=p:({"op":"XOR","values":(["1"]*(s+2)+["0"]*(29-s)+["X"] if p=="P03" else ["0"]*(s+2)+["1"]*(28-s)+["X"] if p=="P07" else ["1"]*sz(p,s)+["X"])},{"output":"X"}))
        c("D05-F15",p,lambda m,s,p=p:({"width":16,"inputs":[2]*sz(p,s),"enables":[True]*sz(p,s),"resets":[False]*sz(p,s)},{"final":2*sz(p,s)}))
        c("D05-F16",p,lambda m,s,p=p:({"width":12,"a":sz(p,s),"b":17,"c":9},{"output":(sz(p,s)+17)*9}))
        c("D06-F04",p,lambda m,s,p=p:({"rows":sz(p,s)+3,"cols":7,"src":[1,1],"dst":[sz(p,s),5]},{"hops":sz(p,s)+3}))
        c("D06-F08",p,lambda m,s,p=p:({"weights":[3,sz(p,s)],"cycles":3+sz(p,s)},{"grants":[0]*3+[1]*sz(p,s)}))
        c("D06-F12",p,lambda m,s,p=p:({"events":[[0,"R"],[1,"R"]]+[[1,"W"],[0,"R"]]*sz(p,s)},{"invalidations":sz(p,s),"final_state":"SS"}))
        c("D07-F10",p,lambda m,s,p=p:({"sinks":sz(p,s)+10,"max_fanout":5},{"buffers":sum(math.ceil((sz(p,s)+10)/5**j) for j in range(1,math.ceil(math.log(sz(p,s)+10,5)))),"levels":math.ceil(math.log(sz(p,s)+10,5))}))
        c("D07-F11",p,lambda m,s,p=p:({"sinks":sz(p,s)+10,"max_fanout":5},{"buffers":sum(math.ceil((sz(p,s)+10)/5**j) for j in range(1,math.ceil(math.log(sz(p,s)+10,5))))}))
        c("D08-F04",p,lambda m,s,p=p:({"width":12,"a":sz(p,s)*4,"b":4090,"carry_in":1,"chain_length":5},{"sum":(sz(p,s)*4+4091)%4096,"carry_out":1,"chains":3}))
        c("D08-F12",p,lambda m,s,p=p:({"anchors":[[float(j),0.] for j in range(sz(p,s))],"sites":[[float(j),2.] for j in range(sz(p,s))],"weights":[1.]*sz(p,s)},{"cost":2.*sz(p,s),"assigned":sz(p,s)}))
        c("D08-F15",p,lambda m,s,p=p:({"rows":sz(p,s)+5,"cols":sz(p,s)+5,"regions":[[0,0,3,3],[3,0,sz(p,s),3]]},{"legal":True}))
        c("D16-F18",p,lambda m,s,p=p:({"flops":[f"q{j}" for j in range(5*sz(p,s)+2)],"chains":5},{"max_length":sz(p,s)+1,"min_length":sz(p,s)}))
        c("D19-F22",p,lambda m,s,p=p:({"objectives":[[float(j),float(sz(p,s)-j)] for j in range(sz(p,s))]+[[200.,200.]],"keep":sz(p,s)},{"first_front":float(sz(p,s))}))
    # Actual scale and numerical controls, not arbitrary identifier changes.
    c("D16-F01","P06",lambda m,s:({"delays":{"y":s+1},"events":[{"time":0,"signal":"a","value":"1"},{"time":0,"signal":"b","value":"1"}]},{"final_output":"1","first_known_time":s+1}))
    c("D16-F03","P06",lambda m,s:({"width":9,"weight":4,"count":s+3,"seed":1234},{"valid":s+3,"unique":s+3}))
    c("D09-F16","P06",lambda m,s:({"vertices":6,"nets":[[0,1],[2,3],[4,5]],"partition":[0,0,1,1,0,0],"imbalance":2,"passes":s},{"cut":0.}))
    c("D10-F07","P08",lambda m,s:({"rows":s+5,"cols":6,"nets":[[[0,0],[s+4,0]],[[0,5],[s+4,5]]],"capacity":1,"iterations":25,"history_weight":2.},{"overflow":0.}))
    c("D08-F11","P08",lambda m,s:({"rows":s+5,"cols":6,"nets":[[[0,0],[s+4,0]],[[0,5],[s+4,5]]],"capacity":1,"iterations":25,"history_weight":2.},{"overflow":0.}))
