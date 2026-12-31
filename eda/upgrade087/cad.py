"""OpenCascade B-rep import and boolean geometry, isolated bytes and explicit tessellation.

Exact B-rep geometry via the installed CadQuery/OCCT library; triangulated
surface export and voxel-conforming volume mesh are separate approximations.
"""
from typing import Any as _EDAAny
import base64,tempfile,math
from pathlib import Path
import numpy as np
from ..spec import require

def _shape(data: 'str',fmt: '_EDAAny') -> '_EDAAny':
    import cadquery as cq
    require(fmt in ('step','iges') and type(data) is str and len(data)<=16_000_000,"CAD import format/size")
    raw=base64.b64decode(data,validate=True);require(0<len(raw)<=12_000_000,"CAD byte budget")
    with tempfile.TemporaryDirectory() as tmp:
        p=Path(tmp)/('model.'+fmt);p.write_bytes(raw)
        if fmt=='step':shape=cq.importers.importStep(str(p)).val()
        else:
            from OCP.IGESControl import IGESControl_Reader
            from OCP.IFSelect import IFSelect_RetDone
            r=IGESControl_Reader();require(r.ReadFile(str(p))==IFSelect_RetDone,"IGES read failed");require(r.TransferRoots()>0,"IGES empty roots")
            shape=cq.Shape.cast(r.OneShape())
    require(shape.isValid() and len(shape.Solids())>=1,"Valid CAD solid required")
    return shape

def _surface(shape: '_EDAAny',tolerance: '_EDAAny',angular: '_EDAAny') -> 'dict[_EDAAny, _EDAAny]':
    require(1e-6<=tolerance<=100 and .01<=angular<=1.5,"Tessellation tolerances")
    pts,tri=shape.tessellate(tolerance,angular);v=np.asarray([p.toTuple() for p in pts],float);t=np.asarray(tri,int)
    require(4<=len(v)<=250000 and 4<=len(t)<=500000,"CAD tessellation budget")
    # OCCT duplicates nodes across face boundaries; weld only numerically
    # coincident vertices, keeping user tessellation tolerance separate.
    from ..upgrade086.geometry import heal
    eps=max(1e-10,1e-10*np.ptp(v,axis=0).max())
    require(len(v)<=100000,"Surface cleanup budget")
    h=heal(v.tolist(),t.tolist(),eps)
    return dict(vertices=h['vertices'],triangles=h['triangles'],open_edges=h['open_edges'],nonmanifold_edges=h['nonmanifold_edges'])

def describe(data: '_EDAAny',fmt: '_EDAAny',tolerance: 'float'=.05,angular: 'float'=.15) -> 'dict[_EDAAny, _EDAAny]':
    s=_shape(data,fmt);b=s.BoundingBox();mesh=_surface(s,tolerance,angular)
    return dict(volume_mm3=float(s.Volume()),area_mm2=float(s.Area()),solids=len(s.Solids()),faces=len(s.Faces()),bounding_box_mm=[b.xmin,b.ymin,b.zmin,b.xmax,b.ymax,b.zmax],surface=mesh,scope="OCCT B-rep solid reconstruction and tessellation; CAD kernel units mm")

def boolean(first: '_EDAAny',second: '_EDAAny',operation: '_EDAAny',tolerance: 'float'=.05,angular: 'float'=.15) -> 'dict[_EDAAny, _EDAAny]':
    a=_shape(first['data'],first['format']);b=_shape(second['data'],second['format'])
    require(operation in ('union','intersection','difference'),"CAD boolean operation")
    s={'union':lambda:a.fuse(b),'intersection':lambda:a.intersect(b),'difference':lambda:a.cut(b)}[operation]()
    require(s.isValid() and len(s.Solids())>0 and s.Volume()>0,"Empty or invalid boolean result")
    import cadquery as cq
    with tempfile.TemporaryDirectory() as tmp:
        p=Path(tmp)/'result.step';cq.exporters.export(s,str(p));data=base64.b64encode(p.read_bytes()).decode()
    return dict(volume_mm3=float(s.Volume()),area_mm2=float(s.Area()),solids=len(s.Solids()),surface=_surface(s,tolerance,angular),step_base64=data)

def voxel_mesh(data: '_EDAAny',fmt: '_EDAAny',counts: '_EDAAny',tolerance: 'float'=.05,angular: 'float'=.15) -> 'dict[_EDAAny, _EDAAny]':
    from ..upgrade082.geometry import tessellate
    s=_shape(data,fmt);surf=_surface(s,tolerance,angular)
    require(not surf['open_edges'] and not surf['nonmanifold_edges'],"Closed manifold tessellation required")
    # Geometry runtime uses metres, OCCT interchange is millimetres.
    v=(np.asarray(surf['vertices'])*.001).tolist()
    m,metrics=tessellate(v,surf['triangles'],counts)
    volume=float(s.Volume())*1e-9
    metrics['brep_volume_m3']=volume;metrics['brep_relative_volume_error']=abs(metrics['mesh_volume_m3']-volume)/volume
    return dict(mesh=m,metrics=metrics,scope="B-rep tessellation then stair-step voxel tetra mesh; not boundary-conforming high-order CAD meshing")
