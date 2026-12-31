"""Bounded layout and exact solid packaging operations."""
from typing import Any as _EDAAny
import math
import numpy as np
from .spec import model,result,require,positive,nonnegative
def cad_result(s: '_EDAAny',**metrics: '_EDAAny') -> 'dict[str, _EDAAny]':
    verts,tri=s.tessellate(.03)
    return result({"volume_m3":s.Volume()*1e-9,"solid_count":len(s.Solids()),**metrics},geometry={"vertices_m":[[v.x/1000,v.y/1000,v.z/1000] for v in verts],"surface_triangles":tri})
@model("D18-F02","Rectangle polygon Boolean","Exact coordinate-compressed Boolean of axis-aligned rectangle sets into disjoint tiles; no arbitrary curves","layout units",dict(a=[[0.,0.,2.,2.]],b=[[1.,1.,3.,3.]],operation="union"),dict(area=7.))
def polygon_boolean(a: 'list[_EDAAny]',b: 'list[_EDAAny]',operation: 'str') -> 'dict[str, _EDAAny]':
    require(operation in ("union","intersection","difference","xor") and 1<=len(a)+len(b)<=80,"Boolean operation/rectangle limit")
    boxes=a+b
    require(all(len(r)==4 and r[0]<r[2] and r[1]<r[3] for r in boxes),"Invalid rectangle")
    xs=sorted(set(x for r in boxes for x in [r[0],r[2]]));ys=sorted(set(y for r in boxes for y in [r[1],r[3]]))
    def inside(rs: '_EDAAny',x: '_EDAAny',y: '_EDAAny') -> '_EDAAny':return any(x1<x<x2 and y1<y<y2 for x1,y1,x2,y2 in rs)
    tiles=[]
    for x0,x1 in zip(xs,xs[1:]):
        for y0,y1 in zip(ys,ys[1:]):
            A=inside(a,(x0+x1)/2,(y0+y1)/2);B=inside(b,(x0+x1)/2,(y0+y1)/2)
            if {"union":A or B,"intersection":A and B,"difference":A and not B,"xor":A!=B}[operation]:tiles.append([x0,y0,x1,y1])
    return result({"area":sum((x1-x0)*(y1-y0) for x0,y0,x1,y1 in tiles),"tiles":len(tiles)},rectangles=tiles)
@model("D18-F04","Exact solid Boolean","CadQuery/Open CASCADE Boolean on two axis-aligned boxes with translation, m input, mm internal","SI",dict(size_a=[.002,.002,.002],size_b=[.002,.002,.002],offset=[.001,0.,0.],operation="union"),dict(volume_m3=12e-9),atol=1e-14)
def csg(size_a: 'list[_EDAAny]',size_b: 'list[_EDAAny]',offset: 'list[_EDAAny]',operation: 'str') -> 'dict[str, _EDAAny]':
    import cadquery as cq
    require(len(size_a)==len(size_b)==len(offset)==3 and min(size_a+size_b)>0 and operation in ("union","difference","intersection"),"Solid parameters")
    def box(size: '_EDAAny') -> '_EDAAny':return cq.Workplane("XY").box(*(v*1000 for v in size),centered=(False,False,False))
    a=box(size_a);b=box(size_b).translate(tuple(v*1000 for v in offset));o={"union":lambda:a.union(b),"difference":lambda:a.cut(b),"intersection":lambda:a.intersect(b)}[operation]().val()
    require(len(o.Solids())>0,"Empty solid after Boolean");return cad_result(o)
@model("D18-F06","Curved surface tessellation","Exact cylinder BRep tessellated at user chord tolerance; reports mesh and exact volume","SI",dict(radius=.001,height=.002,tolerance=.00005),dict(volume_m3=math.pi*1e-6*.002),atol=1e-14)
def tessellate(radius: 'float',height: 'float',tolerance: 'float') -> 'dict[str, _EDAAny]':
    import cadquery as cq
    positive(radius=radius,height=height,tolerance=tolerance);require(tolerance>=radius/500,"Tessellation tolerance outside budget")
    s=cq.Workplane("XY").circle(radius*1000).extrude(height*1000).val();v,tr=s.tessellate(tolerance*1000)
    return result({"volume_m3":s.Volume()*1e-9,"triangles":len(tr),"vertices":len(v)},geometry={"vertices_m":[[x.x/1000,x.y/1000,x.z/1000] for x in v],"surface_triangles":tr})
@model("D18-F12","Axis-aligned bounding volume query","Recursive median-split BVH, exact overlap against query box","SI",dict(boxes=[[0.,0.,0.,1.,1.,1.],[2.,2.,2.,3.,3.,3.]],query=[.5,.5,.5,1.5,1.5,1.5]),dict(matches=1))
def bvh(boxes: 'list[_EDAAny]',query: 'list[_EDAAny]') -> 'dict[str, _EDAAny]':
    require(1<=len(boxes)<=2000 and all(len(b)==6 and all(b[i]<b[i+3] for i in range(3)) for b in boxes+[query]),"Invalid AABB")
    a=np.array(boxes,float)
    def overlap(a: '_EDAAny',b: '_EDAAny') -> '_EDAAny':return all(a[i]<=b[i+3] and b[i]<=a[i+3] for i in range(3))
    found=[]
    def visit(ids: '_EDAAny') -> None:
        u=a[ids];bound=np.r_[u[:,:3].min(axis=0),u[:,3:].max(axis=0)]
        if not overlap(bound,query):return
        if len(ids)<=4:
            found.extend(i for i in ids if overlap(a[i],query));return
        axis=int(np.argmax(bound[3:]-bound[:3]));ids=sorted(ids,key=lambda i:a[i,axis]+a[i,axis+3]);m=len(ids)//2;visit(ids[:m]);visit(ids[m:])
    visit(list(range(len(a))));return result({"matches":len(found)},indices=sorted(found))
@model("D18-F15","Plated-through via geometry","Annular cylindrical copper barrel BRep; specified drill diameter, plating thickness and length","SI",dict(drill=.0002,plating=.00002,length=.001),dict(volume_m3=math.pi*((.0001+.00002)**2-.0001**2)*.001),atol=1e-15)
def barrel(drill: 'float',plating: 'float',length: 'float') -> 'dict[str, _EDAAny]':
    import cadquery as cq
    positive(drill=drill,plating=plating,length=length);r=drill*500;s=cq.Workplane("XY").circle(r+plating*1000).circle(r).extrude(length*1000).val();return cad_result(s)
@model("D18-F21","TSV electrical/thermal geometry","Cylindrical solid TSV resistance and conductance; no contact/liner and no stress effects","SI",dict(radius=1e-5,length=1e-4,resistivity=2e-8,conductivity=400.),dict(resistance_ohm=2e-8*1e-4/(math.pi*1e-10),thermal_conductance_w_k=400*math.pi*1e-10/1e-4))
def tsv(radius: 'float',length: 'float',resistivity: 'float',conductivity: 'float') -> 'dict[str, _EDAAny]':
    positive(radius=radius,length=length,resistivity=resistivity,conductivity=conductivity);a=math.pi*radius**2
    return result({"resistance_ohm":resistivity*length/a,"thermal_conductance_w_k":conductivity*a/length})
@model("D18-F22","Microbump contact array","Exact regular array of cylindrical nonoverlapping bumps, contact area and pitch constraints","SI",dict(rows=2,cols=2,radius=1e-5,height=2e-5,pitch=5e-5),dict(bumps=4,total_contact_m2=4*math.pi*1e-10),atol=1e-14)
def microbump(rows: 'int',cols: 'int',radius: 'float',height: 'float',pitch: 'float') -> 'dict[str, _EDAAny]':
    import cadquery as cq
    positive(radius=radius,height=height,pitch=pitch);require(1<=rows*cols<=100 and rows>0 and cols>0 and pitch>=2*radius,"Invalid bump array")
    shapes=[cq.Workplane("XY").circle(radius*1000).extrude(height*1000).translate((i*pitch*1000,j*pitch*1000,0)).val() for i in range(cols) for j in range(rows)]
    s=cq.Compound.makeCompound(shapes);return cad_result(s,bumps=len(shapes),total_contact_m2=len(shapes)*math.pi*radius**2)
@model("D18-F25","BGA clearance checking","Pairwise spherical-ball projected clearance for regular array; package boundary not included","SI",dict(rows=3,cols=3,pitch=.0005,diameter=.0003,min_clearance=.0001),dict(minimum_clearance_m=.0002,passes=True),atol=1e-12)
def bga(rows: 'int',cols: 'int',pitch: 'float',diameter: 'float',min_clearance: 'float') -> 'dict[str, _EDAAny]':
    positive(pitch=pitch,diameter=diameter);nonnegative(min_clearance=min_clearance);require(rows>0 and cols>0 and 2<=rows*cols<=10000,"Array bounds")
    c=pitch-diameter;return result({"minimum_clearance_m":c,"passes":c>=min_clearance,"balls":rows*cols})
@model("D18-F24","Package layer effective properties","Series through-plane and parallel in-plane conductivity for ideal bonded planar layers","SI",dict(thicknesses=[.001,.001],conductivities=[10.,20.]),dict(k_through=40/3,k_in_plane=15.))
def composite(thicknesses: 'list[_EDAAny]',conductivities: 'list[_EDAAny]') -> 'dict[str, _EDAAny]':
    require(len(thicknesses)==len(conductivities)>0 and min(thicknesses+conductivities)>0,"Layer vectors")
    total=sum(thicknesses);return result({"k_through":total/sum(t/k for t,k in zip(thicknesses,conductivities)),"k_in_plane":sum(t*k for t,k in zip(thicknesses,conductivities))/total})
