"""Explicit original-profile reference recipes: scale, resolution and workload.
No automatic substitution of unrelated fixtures into inapplicable profiles.
"""
from typing import Any as _EDAAny
import math

def ald(m: '_EDAAny',s: '_EDAAny') -> 'tuple[_EDAAny, ...]':
    n=71+3*s;g=1.17e-10;return {"cycles":n,"growth":g},{"thickness_m":n*g}
def oxide(m: '_EDAAny',s: '_EDAAny') -> 'tuple[_EDAAny, ...]':
    a,b,x,t=2e-7,3e-14,(s+2)*1.37e-9,.83
    return {"x0":x,"t":t},{"thickness_m":(math.sqrt((a+2*x)**2+4*b*t)-a)/2}
def radiation(m: '_EDAAny',s: '_EDAAny') -> 'tuple[_EDAAny, ...]':
    A=.41+s*.031;e=.81;hot=413.;cold=300.
    return {"area":A,"emissivity":e,"surface":hot},{"heat_w":5.670374419e-8*e*A*(hot**4-cold**4)}
def green(m: '_EDAAny',s: '_EDAAny') -> 'tuple[_EDAAny, ...]':
    L=.00317+s*.00023;k=83.
    return {"distance":L,"k":k},{"green":math.exp(-k*L)/(2*m.defaults["epsilon"]*k)}
def ring(m: '_EDAAny',s: '_EDAAny') -> 'tuple[_EDAAny, ...]':
    n=43+2*s;dst=n-5-s
    return {"nodes":n,"src":1,"dst":dst,"hop_ns":2.17},{"hops":s+6,"latency_ns":2.17*(s+6)}
def ring_work(m: '_EDAAny',s: '_EDAAny') -> 'tuple[_EDAAny, ...]':
    return {"nodes":67,"src":1,"dst":s+3,"hop_ns":2.31},{"hops":s+2,"latency_ns":2.31*(s+2)}
def tree(m: '_EDAAny',s: '_EDAAny') -> 'tuple[_EDAAny, ...]':
    L=5.37+s*.13;level=1+s%4
    return {"span":L,"levels":level},{"sinks":4**level,"root_to_leaf_length":L*(1-2**(-level)),"skew_length":0.}
def clock(m: '_EDAAny',s: '_EDAAny') -> 'tuple[_EDAAny, ...]':
    n=31+s*3;P=10.13*3/2
    return {"edges":n,"parent_period":10.13,"divide":3,"multiply":2,"phase_ns":.37},{"period_ns":P,"last_edge_ns":.37+(n-1)*P}
def clock_work(m: '_EDAAny',s: '_EDAAny') -> 'tuple[_EDAAny, ...]':
    ph=.137*s;P=20.6
    return {"edges":13,"parent_period":10.3,"phase_ns":ph},{"period_ns":P,"last_edge_ns":ph+12*P}
def glitch(m: '_EDAAny',s: '_EDAAny') -> 'tuple[_EDAAny, ...]':
    n=s+4;duration=1.31e-6
    return {"trace":[0,1,1,0]*n,"duration":duration},{"rises":n,"power_w":n*m.defaults["capacitance"]*m.defaults["voltage"]**2/duration}
def toggle(m: '_EDAAny',s: '_EDAAny') -> 'tuple[_EDAAny, ...]':
    n=s+4
    return {"bits":[0,1,0,0,1]*n,"v":1.17},{"power_w":2*n/(5*n-1)*m.defaults["c"]*1.17**2*m.defaults["f"]}
def dvfs(m: '_EDAAny',s: '_EDAAny') -> 'tuple[_EDAAny, ...]':
    n=1131+17*s;f=8.71e8;v=1.17
    return {"cycles":n,"f":f,"v":v},{"energy_j":n*m.defaults["c"]*v*v+m.defaults["leak"]*n/f,"latency_s":n/f}
def points(s: '_EDAAny') -> 'list[_EDAAny]':
    return [[i*.137,(i%3)*.173] for i in range(s+4)]
def smooth(m: '_EDAAny',s: '_EDAAny',control: 'bool'=False) -> 'tuple[_EDAAny, ...]':
    pts=points(10 if control else s);gamma=.213+s*.027 if control else .419
    y=0.
    for a in range(2):
        v=[z[a] for z in pts];p=[math.exp(x/gamma) for x in v];n=[math.exp(-x/gamma) for x in v]
        if m.family_id=="D09-F09":y+=gamma*math.log(sum(p)*sum(n))
        else:y+=sum(x*w for x,w in zip(v,p))/sum(p)-sum(x*w for x,w in zip(v,n))/sum(n)
    return {"points":pts,"gamma":gamma},{"smooth_wirelength":y}
def smooth_control(m: '_EDAAny',s: '_EDAAny') -> '_EDAAny':return smooth(m,s,True)
def bump(m: '_EDAAny',s: '_EDAAny') -> 'tuple[_EDAAny, ...]':
    r=8.73e-6;rows=2+s%5;cols=2+(s-1)//5
    return {"rows":rows,"cols":cols,"radius":r,"pitch":6.13e-5},{"bumps":rows*cols,"total_contact_m2":rows*cols*math.pi*r*r}
def thermo_control(m: '_EDAAny',s: '_EDAAny') -> 'tuple[_EDAAny, ...]':
    n=1+(s-1)%6;dT=7.31+1.23*((s-1)//6)
    return {"n":n,"delta_t":dT,"width":.00873},{"mean_stress_x_pa":-m.defaults["young"]*m.defaults["alpha"]*dT/(1-2*m.defaults["poisson"]),"max_displacement_m":0.}
def chip_scale(m: '_EDAAny',s: '_EDAAny') -> 'tuple[_EDAAny, ...]':
    x=.47+s*.13;y=.37+s*.02;a=37.;r=math.radians(a)
    return {"point":[x,y,.17],"translation":[.31,.91,.27],"angle":a},{"x":x*math.cos(r)-y*math.sin(r)+.31,"y":x*math.sin(r)+y*math.cos(r)+.91,"z":.44}
def gate_scale(m: '_EDAAny',s: '_EDAAny') -> 'tuple[_EDAAny, ...]':
    area=.317+s*.071;E=.91
    return {"area":area,"field":E},{"power_w":area*E**2*math.exp(-1/E)}
def physical_cost(m: '_EDAAny',s: '_EDAAny') -> 'tuple[_EDAAny, ...]':
    a=1.37+s*.13;w=2.71+a*1.3
    return {"area":a,"wirelength":w},{"cost":a+2*3.+.5*w+5.}
def slack_scale(m: '_EDAAny',s: '_EDAAny') -> 'tuple[_EDAAny, ...]':
    n=s+4;P=3.17
    return {"slack":[P*i/(n-1) for i in range(n)],"period":P,"max_weight":6.71},{"max_weight":6.71,"min_weight":1.}
def derate_scale(m: '_EDAAny',s: '_EDAAny') -> 'tuple[_EDAAny, ...]':
    n=s+4;depths=[float(i+1) for i in range(n)];q=1.37+s*.23;dist=.731
    return {"depths":depths,"depth_derates":[1.21-.007*x for x in depths],"depth":q,"distance":dist},{"derated_delay":10*(1.21-.007*q)*(1+.05*dist)}
def table_scale(m: '_EDAAny',s: '_EDAAny') -> 'tuple[_EDAAny, ...]':
    n=s+4;x=[.1+float(i) for i in range(n)];q=.173+s*.31
    return {"slew":x,"energy":[1.13+.71*a for a in x],"query":q,"rate":1.37},{"power_w":1.37*(1.13+.71*q)}
def table_work(m: '_EDAAny',s: '_EDAAny') -> 'tuple[_EDAAny, ...]':
    q=.31+s*.117
    return {"slew":[.1,3.7],"energy":[1.17,2.97],"query":q,"rate":1.31},{"power_w":1.31*(1.17+.5*(q-.1))}
def sphere_mesh(m: '_EDAAny',s: '_EDAAny') -> 'tuple[_EDAAny, ...]':
    n=181+5*s;r=.00917
    return {"panels":n,"radius":r,"voltage":.87},{"capacitance_f":4*math.pi*8.8541878128e-12*r}
def sphere_scale(m: '_EDAAny',s: '_EDAAny') -> 'tuple[_EDAAny, ...]':
    r=.00617+s*.000231
    return {"radius":r,"panels":173,"voltage":1.13},{"capacitance_f":4*math.pi*8.8541878128e-12*r}
def cyl_mesh(m: '_EDAAny',s: '_EDAAny') -> 'tuple[_EDAAny, ...]':
    r=.00117;h=.00237;tol=r/(31+4*s)
    return {"radius":r,"height":h,"tolerance":tol},{"volume_m3":math.pi*r*r*h}
RECIPES={}
def add(f: '_EDAAny',p: '_EDAAny',fn: '_EDAAny',rtol: 'float'=1e-7,atol: 'float'=1e-12) -> None:RECIPES[(f,p)]=(fn,rtol,atol)
for f,fn in (("D02-F18",ald),("D02-F08",oxide),("D15-F07",radiation),("D14-F11",green),("D06-F05",ring),("D10-F18",tree),("D11-F06",clock),("D12-F08",glitch),("D12-F06",toggle),("D12-F11",dvfs),("D09-F09",smooth),("D09-F10",smooth),("D18-F22",bump),("D18-F19",chip_scale),("D12-F04",gate_scale),("D07-F19",physical_cost),("D09-F12",slack_scale),("D11-F14",derate_scale),("D12-F09",table_scale)):
    add(f,"P05",fn,atol=1e-16 if f in ("D02-F18","D02-F08","D18-F22","D12-F11") else 1e-12)
for f,fn in (("D06-F05",ring_work),("D11-F06",clock_work),("D12-F09",table_work)):add(f,"P08",fn)
for f in ("D09-F09","D09-F10"):add(f,"P06",smooth_control)
add("D15-F14","P06",thermo_control,atol=1e-7)
add("D14-F04","P06",sphere_mesh,rtol=.05,atol=1e-18);add("D14-F04","P05",sphere_scale,rtol=.05,atol=1e-18)
add("D18-F06","P06",cyl_mesh,atol=1e-16)
