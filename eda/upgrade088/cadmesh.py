"""Boundary-conforming tetrahedralization for radially visible CAD solids.
OCCT supplies oriented B-rep surface triangulation. A center fan gives exact
conformity to the triangulated boundary, not exact curved geometry; reject
non-star-shaped or invalid meshes rather than silently filling exterior cavities.
"""
from typing import Any as _EDAAny
import numpy as np
from ..spec import require
from ..upgrade087.cad import _shape,_surface
from ..upgrade086.fem import Tetra

def convex_tets(data: '_EDAAny',fmt: '_EDAAny',tolerance: 'float'=.05,angular: 'float'=.15) -> 'dict[_EDAAny, _EDAAny]':
    shape=_shape(data,fmt);s=_surface(shape,tolerance,angular)
    require(len(shape.Solids())==1 and not s['open_edges'] and not s['nonmanifold_edges'],"Single watertight CAD solid")
    v=np.asarray(s['vertices'],float)*.001;t=np.asarray(s['triangles'],int)
    require(len(t)<=20000,"Convex fan budget")
    c=np.asarray(shape.Center().toTuple(),float)*.001;tri=v[t];n=np.cross(tri[:,1]-tri[:,0],tri[:,2]-tri[:,0])
    area=np.linalg.norm(n,axis=1);require(np.all(area>0),"Nondegenerate surface triangles")
    n/=area[:,None];orient=np.einsum('ij,ij->i',n,tri[:,0]-c)
    require(np.all(abs(orient)>1e-12),"Center lies on boundary plane")
    reverse=orient<0; t[reverse]=t[reverse][:,[0,2,1]];n[reverse]*=-1
    # A closed oriented boundary strictly visible from the center has a
    # positive radial map. Verify its spherical covering degree is exactly 1,
    # preventing overlapping fans; this also permits star-shaped tessellations.
    require(np.all(orient>0) or np.all(orient<0),"Surface not radially visible from center")
    u=(v[t]-c);u/=np.linalg.norm(u,axis=2)[:,:,None]
    a,b,d=u[:,0],u[:,1],u[:,2]
    num=np.einsum('ij,ij->i',a,np.cross(b,d))
    den=1+np.einsum('ij,ij->i',a,b)+np.einsum('ij,ij->i',b,d)+np.einsum('ij,ij->i',d,a)
    omega=2*np.arctan2(num,den)
    require(np.all(omega>0) and abs(omega.sum()-4*np.pi)<1e-7,"Invalid radial covering")
    solid=shape.Solids()[0]
    import cadquery as cq
    require(solid.isInside(cq.Vector(*(c*1000)),1e-7),"Fan center outside CAD solid")
    for pt in (tri.sum(axis=1)+c)/4:
        require(solid.isInside(cq.Vector(*(pt*1000)),max(1e-7,tolerance*1e-3)),"Fan tetra centroid outside CAD solid")
    x=np.vstack([v,c]);tet=np.column_stack([np.full(len(t),len(v),int),t]);m=Tetra(x,tet)
    brep=float(shape.Volume())*1e-9;vol=float(m.vol.sum());er=abs(vol-brep)/brep
    # Cross-check boundary facet topology exactly.
    require({tuple(sorted(f)) for f in m.boundary}=={tuple(sorted(f)) for f in t},"Conforming surface topology mismatch")
    return dict(nodes=x.tolist(),tets=tet.tolist(),boundary=t.tolist(),mesh_volume_m3=vol,brep_volume_m3=brep,volume_grade=100*(1-er),relative_volume_error=er,scope="radially visible B-rep triangulation conforming center-fan tetrahedra, sampled solid containment; no arbitrary non-star-shaped or exact curved-element meshing")
