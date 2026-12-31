"""Explicit scoped low/upper/sensitivity/variation and holdout profile fixtures.
Bounds are for defined research fixtures, not process or foundry operating limits.
"""
from typing import Any as _EDAAny
import math,random

def profile_int(pid: '_EDAAny',s: '_EDAAny',lo: '_EDAAny',hi: '_EDAAny') -> '_EDAAny':
    # Fixture-specific bounded range; discrete, nonoverlapping bands.
    if pid=="P02":return lo+s-1
    if pid=="P03":return hi-20+s
    if pid=="P04":return (lo+hi)//2-10+s
    if pid=="P07":return random.Random(22000+s).randint(lo+25,hi-25)
    raise ValueError(pid)

def fdtd(m: '_EDAAny',s: '_EDAAny',p: '_EDAAny') -> 'tuple[_EDAAny, ...]':
    C={"P02":.025+.01*s,"P03":.9+.0049*s,"P04":.56+.0037*s,"P07":.43+.09*random.Random(22000+s).random(),"P10":.28+.0061*s}[p]
    cells=173 if p!="P07" else 173+s;mode=3;steps=17
    k=2*math.pi*mode/cells;omega=2*math.asin(C*math.sin(k/2))
    return {"cells":cells,"courant":C,"steps":steps,"mode":mode},{"phase_shift_cells":omega*steps/k,"relative_error":0.}
def tlm(m: '_EDAAny',s: '_EDAAny',p: '_EDAAny') -> 'tuple[_EDAAny, ...]':
    if p=="P06":steps=301+s
    else:steps=profile_int(p,s,0,240)
    source=17 if p!="P07" else 17+s
    return {"cells":47,"steps":steps,"source":source},{"peak_cell":(source+steps)%47,"energy":1.}
def shield(m: '_EDAAny',s: '_EDAAny',p: '_EDAAny') -> 'tuple[_EDAAny, ...]':
    if p=="P05":spacing=11;length=201+s
    else:spacing=profile_int(p,s,1,100);length=137 if p!="P07" else 137+s
    return {"length":length,"spacing":spacing,"channel_width":207},{"shields":2,"min_spacing":spacing}
def pareto(m: '_EDAAny',s: '_EDAAny',p: '_EDAAny') -> 'tuple[_EDAAny, ...]':
    n=101 if p!="P07" else 101+s
    threshold=profile_int(p,s,1,100)
    points=[[float(n-i),float(i),1.37] for i in range(1,n+1)]
    return {"points":points,"max_delay":float(threshold)+.173},{"pareto_count":threshold}
def bstar(m: '_EDAAny',s: '_EDAAny',p: '_EDAAny') -> 'tuple[_EDAAny, ...]':
    if p=="P05":n=5+s if s<=15 else s; widths=[3+i%4 for i in range(n)]
    elif p=="P07":
        n=5;rg=random.Random(22000+s);widths=[3+s]+[rg.randint(1,40) for _ in range(n-1)]
    else:n=5;widths=[profile_int(p,s,1,100),7,11,3,9]
    h=5 if p=="P05" and s>15 else 3;sizes=[[w,h] for w in widths]
    return {"sizes":sizes,"left":list(range(1,n))+[-1],"right":[-1]*n},{"area":float(sum(widths)*h)}
def multirow(m: '_EDAAny',s: '_EDAAny',p: '_EDAAny') -> 'tuple[_EDAAny, ...]':
    if p=="P07":
        rg=random.Random(22000+s);w=[s+1,rg.randint(1,10),rg.randint(1,10)]
    else:w=[profile_int(p,s,1,70),7,9]
    h=[3,1,2]
    return {"sizes":[[a,b] for a,b in zip(w,h)],"columns":sum(w),"rows":3},{"legal":True,"occupied_area":sum(a*b for a,b in zip(w,h))}
def layers(m: '_EDAAny',s: '_EDAAny',p: '_EDAAny') -> 'tuple[_EDAAny, ...]':
    via=profile_int(p,s,0,100)*.037
    costs=[[1.31,3.],[.71,1.03],[3.,1.71]]
    if p=="P07":costs[1][0]=.31+s*.023
    return {"allowed":[[0],[0,1],[1]],"costs":costs,"via_cost":via},{"cost":1.31+min(costs[1])+1.71+via,"vias":1}
def bounded(m: '_EDAAny',s: '_EDAAny',p: '_EDAAny') -> 'tuple[_EDAAny, ...]':
    n=241;depth=profile_int(p,s,0,240);bad=119 if p!="P07" else 101+s
    trans={f"S{i}":[f"S{min(i+1,n-1)}"] for i in range(n)}
    return {"transitions":trans,"initial":"S0","bad":[f"S{bad}"],"depth":depth},{"safe_within_bound":depth<bad,"counterexample_depth":-1 if depth<bad else bad}
def pin(m: '_EDAAny',s: '_EDAAny',p: '_EDAAny') -> 'tuple[_EDAAny, ...]':
    # Vary actual graph order / allowed-edge density, not just signal names.
    count=profile_int(p,s,2,120)
    if p=="P07":count=31+s
    k=1 if p=="P02" else 2 if p=="P03" else 3 if p=="P04" else (2+s%5)
    signals={f"b{i}":([f"P{i}","Pshared"] if p=="P02" else [f"P{(i+j)%count}" for j in range(min(k,count))]) for i in range(count)}
    return {"signals":signals},{"assigned":count}
def hierarchy(m: '_EDAAny',s: '_EDAAny',p: '_EDAAny') -> 'tuple[_EDAAny, ...]':
    w=profile_int(p,s,1,100);h=3 if p!="P07" else 6+s%5
    # Two nonoverlapping instances of one actual rectangular cell.
    return {"cells":{"TOP":{"rects":[],"instances":[{"cell":"SUB","offset":[0,0]},{"cell":"SUB","offset":[w+1+(s if p=="P07" else 0),0]}]},"SUB":{"rects":[{"layer":2,"box":[0,0,w,h]}],"instances":[]}},"top":"TOP"},{"rectangles":2,"area":2*w*h}
RECIPES={}
def add(f: '_EDAAny',fn: '_EDAAny',profiles: 'tuple[_EDAAny, ...]'=("P02","P03","P04","P07"),rtol: 'float'=1e-7,atol: 'float'=1e-12) -> None:
    for p in profiles:
        RECIPES[(f,p)]=(lambda m,s,fn=fn,p=p:fn(m,s,p),rtol,atol)
add("D14-F02",fdtd,("P02","P03","P04","P07","P10"),atol=1e-8)
add("D14-F10",tlm,("P02","P03","P04","P07","P06"))
add("D10-F14",shield,("P02","P03","P04","P07","P05"))
add("D12-F20",pareto);add("D09-F03",bstar,("P02","P03","P04","P07","P05"));add("D09-F20",multirow);add("D10-F15",layers);add("D16-F06",bounded);add("D08-F09",pin);add("D18-F01",hierarchy)
