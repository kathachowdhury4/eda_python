"""Manhattan hierarchical GDSII reader, polygon Boolean raster on exact
coordinate-compressed cells, DRC, via enclosure, LVS and density/antenna.
Integer DBU geometry is exact on supported orthogonal polygon topology.
No authorized foundry deck is included.
"""
from typing import Any as _EDAAny
import collections,math,struct
import numpy as np
from ..spec import require
from ..physical_signoff030 import lvs

def gds_real(b: '_EDAAny') -> '_EDAAny':
    if b==b'\0'*8:return 0.
    return (-1 if b[0]&128 else 1)*16.**((b[0]&127)-64)*int.from_bytes(b[1:],"big")/2.**56

def read_gds(blob: 'bytes',top: '_EDAAny') -> 'dict[str, _EDAAny]':
    require(type(blob) is bytes and 0<len(blob)<=25_000_000,"GDS input size")
    i=0;cells={};cell=None;e=None;units=None;ended=False
    while i<len(blob):
        require(i+4<=len(blob),"GDS truncated")
        n,k,t=struct.unpack_from(">HBB",blob,i);require(n>=4 and n%2==0 and i+n<=len(blob),"GDS record length");p=blob[i+4:i+n];i+=n
        if k==3:require(len(p)==16 and t==5,"GDS units");units=gds_real(p[8:])
        elif k==5:require(cell is None and e is None,"Nested cell");cell=[]
        elif k==6:
            require(cell is not None,"Cell name");name=p.rstrip(b'\0').decode("ascii");require(name not in cells,"Duplicate cell");cells[name]=cell
        elif k in (8,10,11):
            require(cell is not None and e is None,"Element nesting");e={"kind":k,"angle":0,"reflect":False,"mag":1.}
        elif k==13:require(e is not None and len(p)==2,"Layer");e["layer"]=struct.unpack(">h",p)[0]
        elif k==14:require(e is not None and len(p)==2,"Datatype");e["datatype"]=struct.unpack(">h",p)[0]
        elif k==16:
            require(e is not None and len(p)%8==0 and t==3,"XY record");e["xy"]=np.array(struct.unpack(">"+str(len(p)//4)+"i",p),dtype=np.int64).reshape(-1,2).tolist()
        elif k==18:require(e is not None,"SNAME");e["ref"]=p.rstrip(b'\0').decode("ascii")
        elif k==19:require(e is not None and len(p)==4,"COLROW");e["array"]=struct.unpack(">2h",p)
        elif k==26:require(e is not None and len(p)==2,"STRANS");flags=struct.unpack(">H",p)[0];require(flags in (0,32768),"Unsupported STRANS");e["reflect"]=bool(flags&32768)
        elif k==27:require(e is not None and len(p)==8,"MAG");e["mag"]=gds_real(p)
        elif k==28:require(e is not None and len(p)==8,"ANGLE");e["angle"]=gds_real(p)
        elif k==17:require(e is not None and "xy" in e,"Incomplete element");cell.append(e);e=None
        elif k==7:require(cell is not None and e is None,"ENDSTR");cell=None
        elif k==4:require(cell is None and e is None and i==len(blob),"ENDLIB");ended=True
        elif k not in (0,1,2):raise ValueError("Unsupported GDS record "+str(k))
    require(ended and units is not None and math.isfinite(units) and units>0 and top in cells,"GDS top/units")
    rows=[]
    def flatten(name: '_EDAAny',M: '_EDAAny',b: '_EDAAny',path: '_EDAAny') -> None:
        require(name in cells and name not in path and len(path)<32,"Missing or cyclic hierarchy")
        for j,e in enumerate(cells[name]):
            require(len(rows)<30000,"Flattened geometry budget")
            xy=np.array(e["xy"],np.int64)
            if e["kind"]==8:
                require("layer" in e and e["layer"]>=0,"Boundary layer")
                rows.append({"id":str(len(rows)),"layer":e["layer"],"polygon":(xy@M.T+b).tolist()})
            else:
                require(e["mag"]==1. and float(e["angle"]/90).is_integer(),"Only unit cardinal GDS references")
                a=int(e["angle"]//90)%4;R=np.array([[[1,0],[0,1]],[[0,-1],[1,0]],[[-1,0],[0,-1]],[[0,1],[-1,0]]][a])
                if e["reflect"]:R=R@np.diag([1,-1])
                if e["kind"]==10:require(len(xy)==1,"SREF point");offsets=[xy[0]]
                else:
                    require(len(xy)==3 and "array" in e,"AREF points");nc,nr=e["array"];require(1<=nc<=256 and 1<=nr<=256 and nc*nr<=10000,"AREF budget")
                    x,y=xy[1]-xy[0],xy[2]-xy[0];require(np.all(x%nc==0) and np.all(y%nr==0),"Noninteger array pitch")
                    offsets=[xy[0]+a*(x//nc)+c*(y//nr) for a in range(nc) for c in range(nr)]
                for o in offsets:flatten(e["ref"],M@R,M@o+b,path+(name,))
    flatten(top,np.eye(2,dtype=np.int64),np.zeros(2,np.int64),())
    return {"dbu_m":units,"shapes":rows,"cell_count":len(cells)}

def rects(poly: '_EDAAny') -> '_EDAAny':
    a=np.asarray(poly)
    require(a.ndim==2 and a.shape[1]==2 and 5<=len(a)<=5001 and a.dtype.kind in "iu" and np.array_equal(a[0],a[-1]),"Closed integer polygon")
    d=np.diff(a,axis=0);require(np.all(np.sum(d!=0,axis=1)==1),"Only nondegenerate Manhattan edges")
    # Horizontal strips: even-odd interior, independent of winding.
    ys=np.unique(a[:,1]);out=[]
    for y0,y1 in zip(ys,ys[1:]):
        yc=(int(y0)+int(y1))/2;xs=[]
        for u,v in zip(a[:-1],a[1:]):
            if u[0]==v[0] and min(u[1],v[1])<yc<max(u[1],v[1]):xs.append(int(u[0]))
        xs.sort();require(len(xs)%2==0 and len(xs)==len(set(xs)),"Self-overlap or invalid polygon")
        out += [(x,z,int(y0),int(y1)) for x,z in zip(xs[::2],xs[1::2])]
    # Detect non-simple orthogonal polygon by comparing area and strip region.
    signed=abs(sum(int(x)*int(v)-int(y)*int(u) for (x,y),(u,v) in zip(a[:-1],a[1:])))*.5
    require(signed>0 and signed==sum((u-x)*(v-y) for x,u,y,v in out),"Polygon area mismatch")
    return out

def distance(a: '_EDAAny',b: '_EDAAny') -> '_EDAAny':
    return math.hypot(max(a[0]-b[1],b[0]-a[1],0),max(a[2]-b[3],b[2]-a[3],0))
def overlap(a: '_EDAAny',b: '_EDAAny') -> '_EDAAny':
    return min(a[1],b[1])>max(a[0],b[0]) and min(a[3],b[3])>max(a[2],b[2])
def union_area(boxes: '_EDAAny') -> '_EDAAny':
    if not boxes:return 0
    xs=sorted({x for a in boxes for x in a[:2]});area=0
    for x,u in zip(xs,xs[1:]):
        y=sorted((a[2],a[3]) for a in boxes if a[0]<=x and a[1]>=u)
        if not y:continue
        lo,hi=y[0];length=0
        for a,b in y[1:]:
            if a<=hi:hi=max(hi,b)
            else:length+=hi-lo;lo,hi=a,b
        area+=(u-x)*(length+hi-lo)
    return area
def clip(a: '_EDAAny',b: '_EDAAny') -> 'tuple[_EDAAny, ...] | None':
    c=(max(a[0],b[0]),min(a[1],b[1]),max(a[2],b[2]),min(a[3],b[3]))
    return c if c[1]>c[0] and c[3]>c[2] else None

def check(shapes: 'list[_EDAAny]',rules: '_EDAAny',terminals: '_EDAAny',schematic: '_EDAAny') -> 'dict[str, _EDAAny]':
    require(type(shapes) is list and 1<=len(shapes)<=10000 and set(rules)=={"metals","vias","density_windows","antenna_ratio"},"Physical rule schema")
    metals={int(k):v for k,v in rules["metals"].items()};vias={int(k):v for k,v in rules["vias"].items()}
    require(not set(metals)&set(vias),"Distinct metal/via layers")
    for r in metals.values():require(set(r)=={"width","spacing","min_area"} and all(type(v) is int and v>0 for v in r.values()),"Metal rules")
    for r in vias.values():require(set(r)=={"lower","upper","enclosure","min_size"} and r["lower"] in metals and r["upper"] in metals and r["lower"]!=r["upper"] and all(type(r[k]) is int and r[k]>0 for k in ("enclosure","min_size")),"Via rule")
    boxes=collections.defaultdict(list);viol=[];names=set()
    for s in shapes:
        require(set(s)=={"id","layer","polygon"} and s["id"] not in names and s["layer"] in set(metals)|set(vias),"Shape identity/layer");names.add(s["id"])
        boxes[s["layer"]].extend((r,s["id"]) for r in rects(s["polygon"]))
    allmetal=[(layer,r,name) for layer,items in boxes.items() if layer in metals for r,name in items]
    require(len(allmetal)<=12000,"Decomposed metal budget")
    parent=list(range(len(allmetal)))
    def find(i: '_EDAAny') -> '_EDAAny':
        while parent[i]!=i:parent[i]=parent[parent[i]];i=parent[i]
        return i
    def merge(i: '_EDAAny',j: '_EDAAny') -> None:parent[find(i)]=find(j)
    by=collections.defaultdict(list)
    for i,(layer,r,name) in enumerate(allmetal):by[layer].append(i)
    for layer,ids in by.items():
        rule=metals[layer]
        # Sweep x interval to limit adjacency candidates.
        active=[]
        for i in sorted(ids,key=lambda i:allmetal[i][1][0]):
            a=allmetal[i][1];active=[j for j in active if allmetal[j][1][1]+rule["spacing"]>=a[0]]
            for j in active:
                b=allmetal[j][1];dd=distance(a,b)
                if dd==0:merge(i,j)
                elif dd<rule["spacing"]:viol.append({"rule":"spacing","layer":layer,"shapes":[allmetal[i][2],allmetal[j][2]],"distance_dbu":dd})
            active.append(i)
        # Boolean union cross sections, checking width/notch in both directions.
        rs=[allmetal[i][1] for i in ids]
        for axis in (0,1):
            rr=rs if axis==0 else [(y,v,x,u) for x,u,y,v in rs];xs=sorted({x for a in rr for x in a[:2]})
            for x,u in zip(xs,xs[1:]):
                intervals=sorted((a[2],a[3]) for a in rr if a[0]<=x and a[1]>=u)
                merged=[]
                for y,v in intervals:
                    if merged and y<=merged[-1][1]:merged[-1][1]=max(merged[-1][1],v)
                    else:merged.append([y,v])
                for y,v in merged:
                    if v-y<rule["width"]:viol.append({"rule":"width","layer":layer,"axis":axis,"strip":[x,u,y,v]})
                for a,b in zip(merged,merged[1:]):
                    if b[0]-a[1]<rule["spacing"]:viol.append({"rule":"notch","layer":layer,"axis":axis,"strip":[x,u,a[1],b[0]]})
        grouped=collections.defaultdict(list)
        for i in ids:grouped[find(i)].append(allmetal[i][1])
        for rs in grouped.values():
            if union_area(rs)<rule["min_area"]:viol.append({"rule":"min_area","layer":layer,"area_dbu2":union_area(rs)})
    for layer,r in vias.items():
        for via,tag in boxes[layer]:
            if min(via[1]-via[0],via[3]-via[2])<r["min_size"]:viol.append({"rule":"via_size","id":tag})
            enclosure=(via[0]-r["enclosure"],via[1]+r["enclosure"],via[2]-r["enclosure"],via[3]+r["enclosure"])
            contacts=[]
            for k in (r["lower"],r["upper"]):
                ids=[i for i in by[k] if overlap(allmetal[i][1],via)]
                covered=[c for i in by[k] if (c:=clip(allmetal[i][1],enclosure)) is not None]
                if union_area(covered)!=(enclosure[1]-enclosure[0])*(enclosure[3]-enclosure[2]):viol.append({"rule":"via_enclosure","id":tag,"metal":k})
                if not ids:viol.append({"rule":"via_open","id":tag,"metal":k})
                contacts+=ids
            if contacts:
                for i in contacts[1:]:merge(contacts[0],i)
    groups=collections.defaultdict(list);gate_area=collections.Counter();nt=set()
    for t in terminals:
        require(set(t)=={"name","layer","xy","gate_area"} and t["name"] not in nt and t["gate_area"]>=0,"Terminal")
        nt.add(t["name"]);x,y=t["xy"];hits=[i for i in by[t["layer"]] if allmetal[i][1][0]<=x<=allmetal[i][1][1] and allmetal[i][1][2]<=y<=allmetal[i][1][3]]
        if not hits:viol.append({"rule":"terminal_open","terminal":t["name"]});continue
        root=find(hits[0]);groups[root].append(t["name"]);gate_area[root]+=t["gate_area"]
    physical=collections.defaultdict(lambda:collections.defaultdict(list))
    for i,(layer,r,_) in enumerate(allmetal):physical[find(i)][layer].append(r)
    for root,ls in physical.items():
        if root not in groups:viol.append({"rule":"orphan_metal","component":root})
        area=sum(union_area(rs) for rs in ls.values())
        if gate_area[root]>0 and area/gate_area[root]>rules["antenna_ratio"]:viol.append({"rule":"antenna","component":root,"ratio":area/gate_area[root]})
    density=[]
    for w in rules["density_windows"]:
        require(set(w)=={"layer","box","minimum","maximum"} and w["layer"] in metals and 0<=w["minimum"]<=w["maximum"]<=1,"Density rule")
        a=w["box"];require(len(a)==4 and a[1]>a[0] and a[3]>a[2],"Density box")
        covered=[c for i in by[w["layer"]] if (c:=clip(allmetal[i][1],a)) is not None];value=union_area(covered)/((a[1]-a[0])*(a[3]-a[2]))
        density.append(value)
        if not w["minimum"]<=value<=w["maximum"]:viol.append({"rule":"density","layer":w["layer"],"density":value})
    extracted=[{"name":str(k),"terminals":v} for k,v in groups.items()]
    comparison=lvs({"schematic":schematic,"extracted":extracted}) if extracted else {"equivalent":False}
    return {"passed":not viol and comparison["equivalent"],"violations":viol,"violation_count":len(viol),"lvs":comparison,"extracted":extracted,"density":density,"metal_components":len(physical),"scope":"Manhattan polygons, via enclosure/connectivity, min width/spacing/area, density, antenna and terminal-net LVS; no transistor extraction or foundry deck"}
