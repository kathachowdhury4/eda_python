"""Native polygon layout extrusion including disjoint enclosed apertures.
OCC planar face triangulation, conforming midpoint subdivision and tetrahedral extrusion.
Independent shoelace area/volume and round-trip STEP checks.
"""
from typing import Any as _EDAAny
import math
from collections import Counter
import numpy as np
from .mesh_import import validate_import
from .spec import require
def signed_area(r: '_EDAAny') -> '_EDAAny':
    return .5*sum(a[0]*b[1]-a[1]*b[0] for a,b in zip(r,r[1:]+r[:1]))
def rings(outer: '_EDAAny',holes: '_EDAAny') -> 'tuple[_EDAAny, ...]':
    require(isinstance(outer,list) and isinstance(holes,list) and len(holes)<=12,"Layout ring structure")
    rr=[outer,*holes];out=[]
    for i,r in enumerate(rr):
        require(isinstance(r,list) and 3<=len(r)<=128 and all(isinstance(x,list) and len(x)==2 and all(type(a) in (int,float) and math.isfinite(a) for a in x) for x in r),"Finite XY polygon ring")
        require(len({tuple(x) for x in r})==len(r),"Repeated polygon vertices");area=signed_area(r);require(abs(area)>1e-20,"Nonzero ring area")
        out.append(r if (area>0)==(i==0) else list(reversed(r)))
    area=sum(signed_area(r) for r in out);require(area>0,"Positive polygon net area");return out,area
def face_wires(outer: '_EDAAny',holes: '_EDAAny') -> 'tuple[_EDAAny, ...]':
    import cadquery as cq
    rr,area=rings(outer,holes)
    wires=[cq.Wire.makePolygon([cq.Vector(x*1000,y*1000,0.) for x,y in r],close=True) for r in rr]
    face=cq.Face.makeFromWires(wires[0],wires[1:]);require(face.isValid() and math.isclose(face.Area()*1e-6,area,rel_tol=1e-8),"Invalid polygon topology/holes or CAD area mismatch")
    return face,wires,rr,area
def build(outer: '_EDAAny',holes: '_EDAAny',height: 'float | int',refinement: 'int',axial: 'int',materials: '_EDAAny') -> 'dict[_EDAAny, _EDAAny]':
    require(type(height) in (int,float) and math.isfinite(height) and height>0 and type(refinement) is int and 0<=refinement<=4 and type(axial) is int and 1<=axial<=20,"Extrusion mesh settings")
    require(isinstance(materials,list) and len(materials)==axial and all(isinstance(x,str) and x for x in materials),"Materials per slab")
    face,wires,rr,area=face_wires(outer,holes)
    raw,tri=face.tessellate(1e-6);v=[];ids={}
    def coord(p: '_EDAAny') -> '_EDAAny':
        key=tuple(round(float(x),14) for x in p)
        if key not in ids:ids[key]=len(v);v.append(list(key))
        return ids[key]
    remap=[coord((p.x*1e-3,p.y*1e-3)) for p in raw];tri=[[remap[i] for i in q] for q in tri]
    require(tri and all(len(set(q))==3 for q in tri),"Planar triangulation")
    for _ in range(refinement):
        require(len(tri)*4*axial*3<=14400,"Extrusion cell budget");tmp=[]
        for a,b,c in tri:
            ab=coord((np.array(v[a])+v[b])/2);bc=coord((np.array(v[b])+v[c])/2);ca=coord((np.array(v[c])+v[a])/2)
            tmp.extend([[a,ab,ca],[ab,b,bc],[ca,bc,c],[ab,bc,ca]])
        tri=tmp
    vv=np.asarray(v);tt=np.asarray(tri);areas=abs(np.linalg.det(vv[tt[:,1:]]-vv[tt[:,:1]]))/2
    require(min(areas)>0 and math.isclose(float(areas.sum()),area,rel_tol=1e-8),"Independent net polygon area mismatch")
    planar_count=Counter(tuple(sorted((q[i],q[j]))) for q in tri for i,j in ((0,1),(1,2),(0,2)))
    require(max(planar_count.values())<=2,"Planar nonmanifold edge");edge_groups={}
    length=max(np.ptp(vv,axis=0));tol=length*1e-9+1e-13
    for edge,count in planar_count.items():
        if count!=1:continue
        pts=vv[list(edge)];tags=[]
        for j,r in enumerate(rr):
            for a,b in zip(r,r[1:]+r[:1]):
                a=np.array(a);b=np.array(b);u=b-a;param=(pts-a)@u/(u@u)
                if np.all(param>=-1e-8) and np.all(param<=1+1e-8) and np.max(np.linalg.norm(pts-a-param[:,None]*u,axis=1))<=tol:
                    tags.append("outer" if j==0 else f"hole_{j}");break
        require(len(tags)==1,"Boundary triangle edge not on one layout ring");edge_groups[edge]=tags[0]
    n=len(v);require(3*len(tri)*axial<=14400 and (axial+1)*n<=15000,"Extrusion budget")
    verts=np.array([[x,y,height*k/axial] for k in range(axial+1) for x,y in v]);tet=[];mat=[]
    for k in range(axial):
        for q in tri:
            a,b,c=[i+k*n for i in sorted(q)];tet.extend([[a,b,c,c+n],[a,b,b+n,c+n],[a,a+n,b+n,c+n]]);mat.extend([materials[k]]*3)
    t=np.array(tet);det=np.linalg.det(verts[t[:,1:]]-verts[t[:,:1]]);require(np.all(det!=0),"Degenerate prism tetrahedron")
    neg=det<0;t[neg]=t[neg][:,[1,0,2,3]]
    faces=Counter(tuple(sorted(np.delete(q,i))) for q in t for i in range(4));require(max(faces.values())<=2,"Nonmanifold extrusion")
    groups={"z_min":[],"z_max":[],"outer":[],**{f"hole_{i}":[] for i in range(1,len(rr))}}
    for f,count in faces.items():
        if count==2:continue
        if max(f)<n:tag="z_min"
        elif min(f)>=axial*n:tag="z_max"
        else:edge=tuple(sorted({i%n for i in f}));require(edge in edge_groups,"Internal side leak");tag=edge_groups[edge]
        groups[tag].append([int(i) for i in f])
    m=dict(vertices_m=verts.tolist(),tetrahedra=t.tolist(),cell_materials=mat,boundary_groups=groups);validate_import(m,sorted(set(materials)));return m
def verification(m: '_EDAAny',outer: '_EDAAny',holes: '_EDAAny',height: '_EDAAny') -> 'dict[_EDAAny, _EDAAny]':
    rr,area=rings(outer,holes);v=np.asarray(m["vertices_m"]);t=np.asarray(m["tetrahedra"]);vol=float(np.linalg.det(v[t[:,1:]]-v[t[:,:1]]).sum()/6);exact=area*height
    return dict(mesh_volume_m3=vol,exact_cad_volume_m3=exact,exact_planar_area_m2=area,volume_grade=100*max(0.,1-abs(vol/exact-1)))
def export_step(outer: '_EDAAny',holes: '_EDAAny',height: '_EDAAny',dest: '_EDAAny') -> None:
    import cadquery as cq
    face,w,rr,area=face_wires(outer,holes)
    solid=cq.Solid.extrudeLinear(w[0],w[1:],cq.Vector(0,0,height*1000));require(solid.isValid() and math.isclose(solid.Volume()*1e-9,area*height,rel_tol=1e-8),"Extruded CAD volume")
    cq.exporters.export(solid,str(dest));re=cq.importers.importStep(str(dest));require(math.isclose(re.val().Volume()*1e-9,area*height,rel_tol=1e-8),"STEP layout volume roundtrip")
