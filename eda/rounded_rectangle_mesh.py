"""Conforming rounded-rectangle extrusion mesh with exact vertical-edge fillet CAD."""
from typing import Any as _EDAAny
import math
import numpy as np
from .cylindrical_mesh import build as cylinder
from .mesh_import import validate_import
from .spec import require
def dims(w: '_EDAAny',d: '_EDAAny',h: '_EDAAny',r: '_EDAAny',corners: 'int') -> None:
    require(all(type(x) in (int,float) and math.isfinite(x) and x>0 for x in (w,d,h,r)) and 2*r<min(w,d),"Positive dimensions and strict fillet radius")
    require(type(corners) is int and 2<=corners<=64,"Corner segments budget")
def build(w: '_EDAAny',d: '_EDAAny',h: '_EDAAny',r: '_EDAAny',corners: '_EDAAny',radial: '_EDAAny',axial: '_EDAAny',materials: '_EDAAny') -> '_EDAAny':
    dims(w,d,h,r,corners)
    # Four circular arcs CCW, straight edges connecting the arc endpoints.
    xy=[]
    for k,(cx,cy) in enumerate(((w/2-r,d/2-r),(-w/2+r,d/2-r),(-w/2+r,-d/2+r),(w/2-r,-d/2+r))):
        for j in range(corners+1):
            th=(k+j/corners)*math.pi/2;xy.append((cx+r*math.cos(th),cy+r*math.sin(th)))
    n=len(xy);m=cylinder(1.,h,n,radial,axial,materials);count=1+radial*n;v=np.asarray(m["vertices_m"])
    for k in range(axial+1):
        for j in range(1,radial+1):
            offset=k*count+1+(j-1)*n
            v[offset:offset+n,:2]=np.asarray(xy)*j/radial
    m["vertices_m"]=v.tolist();validate_import(m,sorted(set(materials)));return m
def verification(m: '_EDAAny',w: '_EDAAny',d: '_EDAAny',h: '_EDAAny',r: '_EDAAny',corners: '_EDAAny') -> 'dict[_EDAAny, _EDAAny]':
    dims(w,d,h,r,corners);v=np.asarray(m["vertices_m"]);t=np.asarray(m["tetrahedra"]);vol=float(np.linalg.det(v[t[:,1:]]-v[t[:,:1]]).sum()/6)
    exact=(w*d-(4-math.pi)*r*r)*h;chord=(w*d-4*r*r+2*corners*r*r*math.sin(math.pi/(2*corners)))*h
    require(math.isclose(vol,chord,rel_tol=1e-10),"Fillet chord volume discrepancy")
    return dict(mesh_volume_m3=vol,exact_cad_volume_m3=exact,polygon_chord_volume_m3=chord,volume_grade=100*max(0.,1-abs(vol/exact-1)))
def export_step(w: '_EDAAny',d: '_EDAAny',h: '_EDAAny',r: '_EDAAny',corners: '_EDAAny',dest: '_EDAAny') -> None:
    dims(w,d,h,r,corners);import cadquery as cq
    solid=cq.Workplane("XY").box(w*1000,d*1000,h*1000,centered=(True,True,False)).edges("|Z").fillet(r*1000)
    expected=(w*d-(4-math.pi)*r*r)*h
    require(math.isclose(solid.val().Volume()*1e-9,expected,rel_tol=1e-8),"Exact fillet CAD volume")
    cq.exporters.export(solid,str(dest));re=cq.importers.importStep(str(dest))
    require(math.isclose(re.val().Volume()*1e-9,expected,rel_tol=1e-8),"STEP roundtrip fillet volume")
