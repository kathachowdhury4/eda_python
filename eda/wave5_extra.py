"""Additional bounded circuit, routing, packaging and network algorithms."""
from typing import Any as _EDAAny
import math,itertools,re
import numpy as np
from scipy.optimize import linprog,nnls
from .spec import model,require,positive,nonnegative,result
@model("D03-F25","Restricted Verilog-A charge/current stamp","Parse exact two-terminal linear conductance and capacitance contribution grammar; no arbitrary source execution or full Verilog-A compiler","SI",dict(source="I(p,n) <+ g*V(p,n)+ddt(c*V(p,n));",g=.001,c=1e-12,vp=1.,vn=0.,dvdt=1e6),dict(current_a=.001001,charge_balance_c=0.))
def va(source: 'str',g: 'float',c: 'float',vp: 'float',vn: 'float',dvdt: 'float') -> 'dict[str, _EDAAny]':
    nonnegative(g=g,c=c);require(re.sub(r"\s+","",source)=="I(p,n)<+g*V(p,n)+ddt(c*V(p,n));","Unsupported Verilog-A statement")
    voltage=vp-vn;i=g*voltage+c*dvdt;q=c*voltage
    return result(dict(current_a=i,charge_balance_c=q-q),terminal_current_a=[i,-i],terminal_charge_c=[q,-q],conductance_jacobian=[[g,-g],[-g,g]],charge_jacobian=[[c,-c],[-c,c]])
@model("D10-F06","Multi-commodity flow LP relaxation","Directed capacity-constrained graph with fractional unit flows and weighted edge cost; rounding not claimed","cost",dict(vertices=3,edge_specs=[[0,1,1.,1.],[1,2,1.,1.],[0,2,1.,3.]],commodities=[[0,2,1.]]),dict(cost=2.))
def flow(vertices: 'int',edge_specs: 'list[_EDAAny]',commodities: 'list[_EDAAny]') -> 'dict[str, _EDAAny]':
    require(2<=vertices<=50 and 1<=len(edge_specs)<=200 and 1<=len(commodities)<=20,"Flow bounds");m=len(edge_specs);k=len(commodities);B=np.zeros((vertices,m));cap=[];c=[]
    for j,(u,v,q,w) in enumerate(edge_specs):
        require(type(u)is int and type(v)is int and 0<=u<vertices and 0<=v<vertices and u!=v and q>=0 and w>=0,"Edge bounds");B[u,j]=1;B[v,j]=-1;cap.append(q);c.append(w)
    b=np.zeros((k,vertices))
    for i,(u,v,q) in enumerate(commodities):
        require(type(u)is int and type(v)is int and 0<=u<vertices and 0<=v<vertices and u!=v and q>0,"Commodity");b[i,u]=q;b[i,v]=-q
    A=np.kron(np.eye(k),B);U=np.tile(np.eye(m),(1,k));r=linprog(np.tile(c,k),A_ub=U,b_ub=cap,A_eq=A,b_eq=b.ravel(),bounds=(0,None),method="highs");require(r.success,"Flow infeasible")
    return result(dict(cost=r.fun,flow_conservation_error=np.max(abs(A@r.x-b.ravel()))),flows=r.x.reshape(k,m))
@model("D10-F10","Gridless rectilinear visibility routing","Continuous orthogonal coordinates derived from obstacle boundaries and endpoints; obstacle interiors forbidden, zero clearance","SI",dict(start=[0.,0.],goal=[5.,0.],obstacles=[[2.,-1.,3.,1.]]),dict(length=7.))
def gridless(start: 'list[_EDAAny]',goal: 'list[_EDAAny]',obstacles: 'list[_EDAAny]') -> 'dict[str, _EDAAny]':
    import heapq
    require(len(start)==len(goal)==2 and len(obstacles)<=30 and all(len(o)==4 and o[0]<o[2] and o[1]<o[3] for o in obstacles),"Geometry bounds")
    xs=sorted({start[0],goal[0]}|{o[i] for o in obstacles for i in (0,2)});ys=sorted({start[1],goal[1]}|{o[i] for o in obstacles for i in (1,3)})
    def inside(x: '_EDAAny',y: '_EDAAny') -> '_EDAAny':return any(a<x<c and b<y<d for a,b,c,d in obstacles)
    nodes={(x,y) for x in xs for y in ys if not inside(x,y)};s=tuple(start);t=tuple(goal);require(s in nodes and t in nodes,"Endpoint blocked");adj={p:[] for p in nodes}
    for lines in [[[(x,y) for x in xs] for y in ys],[[(x,y) for y in ys] for x in xs]]:
        for line in lines:
            for a,b in zip(line,line[1:]):
                if a in nodes and b in nodes and not inside((a[0]+b[0])/2,(a[1]+b[1])/2):
                    w=abs(a[0]-b[0])+abs(a[1]-b[1]);adj[a].append((w,b));adj[b].append((w,a))
    d={s:0.};q=[(0.,s)];prev={}
    while q:
        w,p=heapq.heappop(q)
        if w!=d[p]:continue
        if p==t:break
        for c,n in adj[p]:
            if w+c<d.get(n,math.inf):d[n]=w+c;prev[n]=p;heapq.heappush(q,(w+c,n))
    require(t in d,"No route");p=[t]
    while p[-1]!=s:p.append(prev[p[-1]])
    return result(dict(length=d[t]),path=p[::-1])
@model("D10-F17","Two-sink deferred merge embedding","Exact Manhattan two-sink merge on shortest route under equal per-length delays and given sink arrivals; one merge, not full CTS","grid",dict(sink_a=[0.,0.],sink_b=[4.,0.],arrival_a=0.,arrival_b=0.,delay_per_length=1.),dict(skew=0.,total_length=4.))
def dme(sink_a: 'list[_EDAAny]',sink_b: 'list[_EDAAny]',arrival_a: 'float',arrival_b: 'float',delay_per_length: 'float') -> 'dict[str, _EDAAny]':
    positive(delay_per_length=delay_per_length);require(len(sink_a)==len(sink_b)==2,"Two sinks");d=sum(abs(a-b) for a,b in zip(sink_a,sink_b));x=(d+(arrival_b-arrival_a)/delay_per_length)/2;require(0<=x<=d,"No shortest-path zero-skew merge")
    m=list(sink_a);remaining=x
    for i in range(2):
        dist=abs(sink_b[i]-m[i]);step=min(remaining,dist);m[i]+=math.copysign(step,sink_b[i]-m[i]);remaining-=step
    return result(dict(skew=abs(arrival_a+x*delay_per_length-arrival_b-(d-x)*delay_per_length),total_length=d),merge=m)
@model("D13-F15","Passive fixed-pole rational impedance fitting","Nonnegative relaxation residues and series resistance with supplied stable real poles; positive-real construction, not general vector-fitting relocation","SI",dict(frequencies=[1.,2.,3.,4.],real=[1.5,1.2,1.1,1+1/17],imag=[-.5,-.4,-.3,-4/17],poles=[1.]),dict(rmse=0.),atol=1e-8)
def passive_fit(frequencies: 'list[_EDAAny]',real: 'list[_EDAAny]',imag: 'list[_EDAAny]',poles: 'list[_EDAAny]') -> 'dict[str, _EDAAny]':
    require(2<=len(frequencies)==len(real)==len(imag)<=2000 and 1<=len(poles)<=50 and min(frequencies)>=0 and min(poles)>0,"Spectral input")
    w=np.asarray(frequencies);A=np.c_[np.ones(len(w)),1/(np.asarray(poles)[None,:]+1j*w[:,None])];y=np.asarray(real)+1j*np.asarray(imag);c,_=nnls(np.r_[A.real,A.imag],np.r_[y.real,y.imag]);p=A@c
    return result(dict(rmse=np.sqrt(np.mean(abs(p-y)**2)),min_real=p.real.min(),passive_construction=True),coefficients=c,fitted_real=p.real,fitted_imag=p.imag)
@model("D14-F03","Electrostatic pulse-panel method of moments","Parallel uniform thin conducting disks represented by constant charge panels with regularized mutual kernel and disk self integral; approximate collocation","SI",dict(radius=.001,separation=.01,voltage=1.),dict(symmetry_error=0.),atol=1e-12)
def mom(radius: 'float',separation: 'float',voltage: 'float') -> 'dict[str, _EDAAny]':
    positive(radius=radius,separation=separation,voltage=voltage);require(separation>=2*radius,"Separated panel scope");eps=8.8541878128e-12;area=math.pi*radius**2;self_p=2*math.pi*radius/(4*math.pi*eps);mutual=area/(4*math.pi*eps*separation);A=np.array([[self_p,mutual],[mutual,self_p]]);q=np.linalg.solve(A,[voltage,-voltage])*area
    return result(dict(symmetry_error=abs(q.sum()),capacitance_f=q[0]/(2*voltage)),panel_charge_c=q)
@model("D18-F01","Hierarchical integer polygon layout","Immutable cells with rectangular polygons and translated cell instances, cycle detection, layer-preserving flattening","database units",dict(cells={"TOP":{"rects":[],"instances":[{"cell":"SUB","offset":[2,3]}]},"SUB":{"rects":[{"layer":1,"box":[0,0,2,1]}],"instances":[]}},top="TOP"),dict(rectangles=1.,area=2.))
def hierarchy(cells: 'dict[str, _EDAAny]',top: 'str') -> 'dict[str, _EDAAny]':
    require(1<=len(cells)<=100 and top in cells,"Cell scope");flat=[]
    def walk(name: '_EDAAny',x: '_EDAAny',y: '_EDAAny',seen: '_EDAAny') -> None:
        require(name in cells and name not in seen and len(seen)<20,"Hierarchy cycle or unknown cell");c=cells[name]
        for r in c["rects"]:
            a,b,d,e=r["box"];require(all(type(i)is int for i in [a,b,d,e,r["layer"]]) and a<d and b<e,"Integer rect");flat.append(dict(layer=r["layer"],box=[a+x,b+y,d+x,e+y]));require(len(flat)<=10000,"Flatten budget")
        for i in c["instances"]:
            q,w=i["offset"];require(type(q)is int and type(w)is int,"Integer translation");walk(i["cell"],x+q,y+w,seen|{name})
    walk(top,0,0,set());return result(dict(rectangles=len(flat),area=sum((r["box"][2]-r["box"][0])*(r["box"][3]-r["box"][1]) for r in flat)),flat=flat)
@model("D18-F17","Differential microstrip impedance approximation","Zero-thickness isolated microstrip closed-form quasi-static estimate with empirical edge-coupled differential correction; no EM signoff","SI",dict(width=.0002,height=.0002,gap=.0002,er=4.),dict(positive_impedance=True))
def differential(width: 'float',height: 'float',gap: 'float',er: 'float') -> 'dict[str, _EDAAny]':
    positive(width=width,height=height,gap=gap);require(er>=1 and .1<=width/height<=10 and .1<=gap/height<=10,"Approximation range");u=width/height;ee=(er+1)/2+(er-1)/2/math.sqrt(1+12/u);z=60/math.sqrt(ee)*math.log(8/u+.25*u) if u<=1 else 120*math.pi/(math.sqrt(ee)*(u+1.393+.667*math.log(u+1.444)));zd=2*z*(1-.48*math.exp(-.96*gap/height))
    return result(dict(positive_impedance=zd>0,differential_ohm=zd,single_ended_ohm=z))
