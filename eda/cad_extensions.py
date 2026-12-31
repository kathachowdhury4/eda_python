"""Exact BRep solid operations via existing native CadQuery dependency."""
from typing import Any as _EDAAny
from .spec import alternate_model as model,result,require,positive

def box(cq: '_EDAAny',lo: '_EDAAny',hi: '_EDAAny') -> '_EDAAny':
    require(len(lo)==len(hi)==3 and all(type(x) in (float,int) for x in lo+hi) and all(b>a for a,b in zip(lo,hi)),'Invalid box bounds');size=[(b-a)*1000 for a,b in zip(lo,hi)];require(min(size)>1e-5 and max(size)<1e6 and max(abs(a)*1000 for a in lo+hi)<1e6,'CAD kernel coordinate tolerance/budget');return cq.Workplane('XY').box(*size,centered=(False,False,False)).translate(tuple(x*1000 for x in lo)).val()
@model('D18-F04','Box constructive solid geometry','Exact native BRep union/intersection/difference of two axis-aligned boxes, tessellated output; SI input, mm kernel','SI',dict(lo_a=[0.,0.,0.],hi_a=[.002,.002,.002],lo_b=[.001,0.,0.],hi_b=[.003,.002,.002],operation='union'),dict(volume_m3=12e-9),atol=1e-14)
def csg(lo_a: 'list[_EDAAny]',hi_a: 'list[_EDAAny]',lo_b: 'list[_EDAAny]',hi_b: 'list[_EDAAny]',operation: 'str') -> 'dict[str, _EDAAny]':
    import cadquery as cq
    a=box(cq,lo_a,hi_a);b=box(cq,lo_b,hi_b);require(operation in ('union','intersection','difference'),'Unknown CSG operation');s={'union':a.fuse,'intersection':a.intersect,'difference':a.cut}[operation](b);vol=s.Volume()*1e-9;require(s.isValid(),'Invalid resulting BRep');vertices,tri=s.tessellate(.005);return result(dict(volume_m3=vol,solid_count=len(s.Solids())),geometry=dict(vertices_m=[[v.x/1000,v.y/1000,v.z/1000] for v in vertices],surface_triangles=tri) if tri else None)
