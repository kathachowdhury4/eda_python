"""D09–D11 and D16: original bounded floorplan, grid routing and timing algorithms."""
from typing import Any as _EDAAny
from collections import deque
import heapq,math
import numpy as np
from .spec import model,result,require,positive,nonnegative,ValidationError

@model("D09-F01","Slicing floorplan","Two rectangular blocks, horizontal or vertical single cut; no legal process rules","layout units",dict(a=[2.,3.],b=[4.,2.],direction="horizontal"),dict(area=18.))
def floorplan(a: 'list[_EDAAny]',b: 'list[_EDAAny]',direction: 'str') -> 'dict[str, _EDAAny]':
    require(len(a)==len(b)==2 and min(a+b)>0 and direction in ("horizontal","vertical"),"Invalid rectangle cut")
    w,h=(a[0]+b[0],max(a[1],b[1])) if direction=="horizontal" else (max(a[0],b[0]),a[1]+b[1])
    return result({"width":w,"height":h,"area":w*h},rectangles=[{"name":"A","x":0,"y":0,"w":a[0],"h":a[1]},{"name":"B","x":a[0] if direction=="horizontal" else 0,"y":0 if direction=="horizontal" else a[1],"w":b[0],"h":b[1]}])
@model("D09-F06","Quadratic placement","Weighted spring solve with fixed anchors; no density/overlap legalization","layout units",dict(anchors={"L":[0.,0.],"R":[10.,2.]},free=["A"],edges=[["L","A",1.],["R","A",1.]]),dict(first_x=5.,first_y=1.))
def quadratic(anchors: 'dict[str, _EDAAny]',free: 'list[_EDAAny]',edges: 'list[_EDAAny]') -> 'dict[str, _EDAAny]':
    require(1<=len(free)<=200 and len(free)==len(set(free)) and not set(free)&set(anchors),"Invalid free node list")
    require(all(isinstance(x,list) and len(x)==2 for x in anchors.values()),"Anchor coordinates invalid")
    index={k:i for i,k in enumerate(free)};A=np.zeros((len(free),len(free)));b=np.zeros((len(free),2))
    for u,v,w in edges:
        positive(w=w);require(u!=v and {u,v}<=set(index)|set(anchors),"Invalid edge")
        for i,j in ((u,v),(v,u)):
            if i in index:
                k=index[i];A[k,k]+=w
                if j in index:A[k,index[j]]-=w
                else:b[k]+=w*np.array(anchors[j])
    try:x=np.linalg.solve(A,b)
    except np.linalg.LinAlgError as e:raise ValidationError("Floating unanchored placement graph") from e
    require(np.linalg.norm(A@x-b,np.inf)<1e-6*max(1,np.linalg.norm(b,np.inf)),"Placement residual")
    return result({"first_x":x[0,0],"first_y":x[0,1]},locations={**anchors,**dict(zip(free,x))})
@model("D09-F11","Half-perimeter wirelength","Weighted pin bounding-box objective","layout units",dict(points={"a":[0,0],"b":[3,4],"c":[1,2]},nets=[["a","b","c"]]),dict(hpwl=7))
def hpwl(points: 'dict[str, _EDAAny]',nets: 'list[_EDAAny]') -> 'dict[str, _EDAAny]':
    require(all(isinstance(p,list) and len(p)==2 for p in points.values()) and len(nets)<=2000,"Bad coordinates or net count")
    total=0
    for n in nets:
        require(len(n)>0 and set(n)<=set(points),"Net references unknown pin")
        p=np.array([points[x] for x in n]);total+=float(np.ptp(p[:,0])+np.ptp(p[:,1]))
    return result({"hpwl":total})

def pathfind(rows: '_EDAAny',cols: '_EDAAny',start: '_EDAAny',goal: '_EDAAny',blocked: '_EDAAny',method: 'str'="astar") -> 'dict[str, _EDAAny]':
    require(1<=rows<=200 and 1<=cols<=200 and len(blocked)<=40000,"Grid limit")
    def point(p: '_EDAAny') -> '_EDAAny':return isinstance(p,list) and len(p)==2 and all(type(x) is int for x in p) and 0<=p[0]<rows and 0<=p[1]<cols
    require(all(point(p) for p in [start,goal]+blocked),"Invalid grid point")
    start,goal=tuple(start),tuple(goal);blocked=set(map(tuple,blocked));require(not {start,goal}&blocked,"Endpoint blocked")
    def h(p: '_EDAAny') -> '_EDAAny':return abs(p[0]-goal[0])+abs(p[1]-goal[1]) if method=="astar" else 0
    q=[(h(start),0,start)];cost={start:0};previous={};visits=0
    while q:
        _,g,p=heapq.heappop(q)
        if g!=cost[p]:continue
        visits+=1
        if p==goal:
            path=[p]
            while p!=start:p=previous[p];path.append(p)
            return result({"length":len(path)-1,"visited":visits},path=list(reversed(path)),blocked=list(blocked),grid=[rows,cols])
        for n in [(p[0]+1,p[1]),(p[0]-1,p[1]),(p[0],p[1]+1),(p[0],p[1]-1)]:
            if 0<=n[0]<rows and 0<=n[1]<cols and n not in blocked and g+1<cost.get(n,math.inf):
                cost[n]=g+1;previous[n]=p;heapq.heappush(q,(g+1+h(n),g+1,n))
    raise ValidationError("No legal grid path")
ROUTE=dict(rows=12,cols=15,start=[1,1],goal=[10,12],blocked=[[r,7] for r in range(3,10)])
@model("D10-F01","Lee maze routing","Uniform-cost breadth-layer search using priority queue; 2D grid, no vias","tracks",ROUTE,dict(length=20))
def lee(rows: '_EDAAny',cols: '_EDAAny',start: '_EDAAny',goal: '_EDAAny',blocked: '_EDAAny') -> '_EDAAny':return pathfind(rows,cols,start,goal,blocked,"lee")
@model("D10-F02","A-star grid routing","Manhattan heuristic on uniform single-layer 4-neighbor grid","tracks",ROUTE,dict(length=20))
def astar(rows: '_EDAAny',cols: '_EDAAny',start: '_EDAAny',goal: '_EDAAny',blocked: '_EDAAny') -> '_EDAAny':return pathfind(rows,cols,start,goal,blocked,"astar")
@model("D10-F03","Dijkstra path routing","Uniform positive edge weights; shortest single-layer 2D path","tracks",ROUTE,dict(length=20))
def dijkstra(rows: '_EDAAny',cols: '_EDAAny',start: '_EDAAny',goal: '_EDAAny',blocked: '_EDAAny') -> '_EDAAny':return pathfind(rows,cols,start,goal,blocked,"dijkstra")
@model("D10-F16","Elmore ladder delay","Lumped RC tree restricted to a serial ladder","SI",dict(resistances=[100.,200.],capacitances=[1e-12,2e-12]),dict(delay_s=7e-10),atol=1e-14)
def elmore(resistances: 'list[_EDAAny]',capacitances: 'list[_EDAAny]') -> 'dict[str, _EDAAny]':
    require(len(resistances)==len(capacitances)>0,"Ladder size mismatch");nonnegative(**{f"r{i}":v for i,v in enumerate(resistances)},**{f"c{i}":v for i,v in enumerate(capacitances)})
    return result({"delay_s":sum(r*sum(capacitances[i:]) for i,r in enumerate(resistances))})
@model("D11-F01","Timing graph longest path","Acyclic edge-delay propagation from all zero-arrival primary sources","ns",dict(edges=[["a","b",1.],["a","c",2.],["b","y",4.],["c","y",1.]],endpoint="y"),dict(arrival_ns=5.))
def timing(edges: 'list[_EDAAny]',endpoint: 'str') -> 'dict[str, _EDAAny]':
    require(0<len(edges)<=10000,"Timing graph edge limit")
    nodes=set();out={};indeg={}
    for a,b,d in edges:
        nonnegative(delay=d);nodes.update((a,b));out.setdefault(a,[]).append((b,d));indeg[b]=indeg.get(b,0)+1
    require(endpoint in nodes,"Unknown timing endpoint");q=deque(sorted(n for n in nodes if indeg.get(n,0)==0));arrival={n:0. for n in q};count=0
    while q:
        n=q.popleft();count+=1
        for b,d in out.get(n,[]):
            arrival[b]=max(arrival.get(b,-math.inf),arrival[n]+d);indeg[b]-=1
            if indeg[b]==0:q.append(b)
    require(count==len(nodes),"Timing graph contains cycle")
    return result({"arrival_ns":arrival[endpoint]},arrivals_ns=arrival)
@model("D11-F02","Setup timing check","Single synchronous endpoint, explicit arrival, setup and uncertainty","ns",dict(period=10.,arrival=7.,setup=1.,uncertainty=.5),dict(slack_ns=1.5))
def setup(period: 'float',arrival: 'float',setup: 'float',uncertainty: 'float') -> 'dict[str, _EDAAny]':
    positive(period=period);nonnegative(arrival=arrival,setup=setup,uncertainty=uncertainty);s=period-arrival-setup-uncertainty;return result({"slack_ns":s,"passes":s>=0})
@model("D11-F03","Hold timing check","Single endpoint min arrival, hold and uncertainty","ns",dict(arrival=1.2,hold=.8,uncertainty=.1),dict(slack_ns=.3))
def hold(arrival: 'float',hold: 'float',uncertainty: 'float') -> 'dict[str, _EDAAny]':
    nonnegative(arrival=arrival,hold=hold,uncertainty=uncertainty);s=arrival-hold-uncertainty;return result({"slack_ns":s,"passes":s>=0})
@model("D11-F08","NLDM bilinear lookup","Two-axis rectangular table, within tabulated range only","user-defined delay unit",dict(slew=[1.,3.],load=[2.,4.],table=[[1.,3.],[5.,7.]],query=[2.,3.]),dict(delay=4.))
def nldm(slew: 'list[_EDAAny]',load: 'list[_EDAAny]',table: 'list[_EDAAny]',query: 'list[_EDAAny]') -> 'dict[str, _EDAAny]':
    from scipy.interpolate import RegularGridInterpolator
    require(len(slew)>=2 and len(load)>=2 and len(query)==2 and all(b>a for a,b in zip(slew,slew[1:])) and all(b>a for a,b in zip(load,load[1:])),"Non-increasing table grid")
    require(np.shape(table)==(len(slew),len(load)),"Incorrect table shape")
    require(slew[0]<=query[0]<=slew[-1] and load[0]<=query[1]<=load[-1],"Out-of-table extrapolation prohibited")
    return result({"delay":float(RegularGridInterpolator((slew,load),table)(np.array([query]))[0])})
@model("D11-F10","Elmore interconnect delay","Serial lumped RC ladder","SI",dict(resistances=[100.,200.],capacitances=[1e-12,2e-12]),dict(delay_s=7e-10),atol=1e-14)
def sta_rc(resistances: 'list[_EDAAny]',capacitances: 'list[_EDAAny]') -> 'dict[str, _EDAAny]':return elmore(resistances,capacitances)
@model("D16-F19","Rectangular DRC","Illustrative axis-aligned minimum width and Euclidean spacing; not foundry DRC","layout units",dict(rectangles=[[0.,0.,1.,2.],[1.4,0.,2.,2.]],min_width=.8,min_spacing=.5),dict(violations=2))
def drc(rectangles: 'list[_EDAAny]',min_width: 'float',min_spacing: 'float') -> 'dict[str, _EDAAny]':
    nonnegative(min_width=min_width,min_spacing=min_spacing);require(0<len(rectangles)<=500,"Rectangle count limit")
    violations=[]
    for i,r in enumerate(rectangles):
        require(len(r)==4 and r[0]<r[2] and r[1]<r[3],"Invalid rectangle")
        if min(r[2]-r[0],r[3]-r[1])<min_width:violations.append(["width",i])
        for j,s in enumerate(rectangles[:i]):
            dx=max(0,r[0]-s[2],s[0]-r[2]);dy=max(0,r[1]-s[3],s[1]-r[3])
            if math.hypot(dx,dy)<min_spacing:violations.append(["spacing",j,i])
    return result({"violations":len(violations),"passes":not violations},violations=violations)
