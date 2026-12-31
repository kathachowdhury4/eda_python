"""Parametric conforming tapered circular via/solid mesh with exact STEP BRep.
Uses radial scaling of the conforming cylinder, with constant inner/outer ratio.
"""
from typing import Any as _EDAAny
import math
from pathlib import Path
import numpy as np
from .cylindrical_mesh import build
from .mesh_import import validate_import
from .spec import require

def frustum(bottom_radius_m: '_EDAAny',top_radius_m: '_EDAAny',height_m: '_EDAAny',angular: '_EDAAny',radial: '_EDAAny',axial: '_EDAAny',materials: '_EDAAny',inner_ratio: 'float'=0.) -> '_EDAAny':
    require(all(type(x) in (int,float) and math.isfinite(x) for x in (bottom_radius_m,top_radius_m,height_m,inner_ratio)) and min(bottom_radius_m,top_radius_m,height_m)>0 and 0<=inner_ratio<1,"Positive radii, height and valid hollow ratio")
    m=build(bottom_radius_m,height_m,angular,radial,axial,materials,bottom_radius_m*inner_ratio)
    for v in m["vertices_m"]:
        scale=1+(top_radius_m/bottom_radius_m-1)*v[2]/height_m
        v[0]*=scale;v[1]*=scale
    validate_import(m,sorted(set(materials)))
    return m

def verification(mesh: '_EDAAny',bottom_radius_m: '_EDAAny',top_radius_m: '_EDAAny',height_m: '_EDAAny',inner_ratio: 'float'=0.) -> 'dict[_EDAAny, _EDAAny]':
    v=np.asarray(mesh["vertices_m"]);t=np.asarray(mesh["tetrahedra"]);vol=float(np.linalg.det(v[t[:,1:]]-v[t[:,:1]]).sum()/6)
    a,b,H,r=bottom_radius_m,top_radius_m,height_m,inner_ratio
    exact=math.pi*H*(a*a+a*b+b*b)/3*(1-r*r)
    return dict(mesh_volume_m3=vol,exact_cad_volume_m3=exact,volume_grade=100*max(0.,1-abs(vol-exact)/exact))
def export_step(bottom_radius_m: '_EDAAny',top_radius_m: '_EDAAny',height_m: '_EDAAny',inner_ratio: '_EDAAny',dest: '_EDAAny') -> None:
    import cadquery as cq
    a,b,H,r=bottom_radius_m*1000,top_radius_m*1000,height_m*1000,inner_ratio
    outer=cq.Solid.makeCone(a,b,H) if a!=b else cq.Solid.makeCylinder(a,H)
    if r:
        inner=cq.Solid.makeCone(a*r,b*r,H) if a!=b else cq.Solid.makeCylinder(a*r,H);outer=outer.cut(inner)
    cq.exporters.export(outer,str(dest));q=cq.importers.importStep(str(dest)).val()
    exact=math.pi*H*(a*a+a*b+b*b)/3*(1-r*r)
    require(math.isclose(q.Volume(),exact,rel_tol=1e-8),"STEP tapered BRep volume mismatch")
