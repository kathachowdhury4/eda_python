"""Independent OCCT B-rep construction for the same material CSG document.
SI inputs, CAD millimetre conversion, clipped regions and STEP round-trip.
"""
from typing import Any as _EDAAny
from eda.observability import instrument as _eda_instrument
import math
from pathlib import Path
import numpy as np
from scipy.spatial.transform import Rotation
from ..spec import require
from .geometry import raster,_evaluate

def build(node: '_EDAAny',depth: 'int'=0) -> '_EDAAny':
    import cadquery as cq
    require(depth<16,"CAD depth");kind=node['kind']
    if kind in ('union','intersection','difference'):
        a=build(node['left'],depth+1);b=build(node['right'],depth+1)
        r={'union':a.fuse,'intersection':a.intersect,'difference':a.cut}[kind](b)
    else:
        c=np.array(node['center'])*1000;R=np.asarray(node['rotation'])
        if kind=='sphere':r=cq.Solid.makeSphere(node['radius']*1000,angleDegrees1=-90,angleDegrees2=90)
        elif kind=='box':
            h=np.asarray(node['half_size'])*1000;r=cq.Solid.makeBox(*(2*h),pnt=tuple(-h))
        elif kind=='cylinder':
            h=node['half_height']*1000;r=cq.Solid.makeCylinder(node['radius']*1000,2*h,pnt=(0,0,-h))
        else:raise ValueError("CAD primitive")
        rv=Rotation.from_matrix(R).as_rotvec();ang=np.linalg.norm(rv)
        if ang>1e-14:r=r.rotate((0,0,0),tuple(rv/ang),math.degrees(ang))
        r=r.translate(tuple(c))
    require(r.isValid(),"Invalid B-rep after CSG");return r

@_eda_instrument("upgrade092.brep.compare")
def compare(shape: '_EDAAny',size: '_EDAAny',regions: '_EDAAny',step_directory: '_EDAAny'=None) -> 'dict[_EDAAny, _EDAAny]':
    import cadquery as cq
    labels,_,h=raster(shape,size,regions);domain=cq.Solid.makeBox(*(np.asarray(size)*1000))
    exact={};occupied=None;rows=[]
    if step_directory is not None:
        dest=Path(step_directory);dest.mkdir(exist_ok=False,parents=True)
    for row in reversed(regions):
        material=row['material'];solid=build(row['solid']).intersect(domain)
        if occupied is not None:effective=solid.cut(occupied)
        else:effective=solid
        occupied=solid if occupied is None else occupied.fuse(solid)
        require(effective.isValid() and occupied.isValid(),"Material clipping validity")
        volume=effective.Volume()*1e-9;vox=float((labels==material).sum()*np.prod(h))
        result=dict(material=material,brep_volume_m3=volume,voxel_volume_m3=vox,relative_error=abs(vox-volume)/volume if volume else None,solid_count=len(effective.Solids()))
        if step_directory is not None and volume>0:
            file=dest/f'material_{material}.step';cq.exporters.export(effective,str(file))
            imported=cq.importers.importStep(str(file)).val()
            delta=abs(imported.Volume()*1e-9-volume)/volume
            require(imported.isValid() and delta<1e-7,"STEP round-trip volume")
            result.update(step=file.name,step_roundtrip_relative_error=delta)
        rows.append(result);exact[material]=volume
    background=float(np.prod(size))-sum(exact.values())
    require(background>=-1e-9*float(np.prod(size)),"Material partition volume")
    return dict(materials=sorted(rows,key=lambda r:r['material']),background_brep_volume_m3=max(0,background),scope="OCCT exact primitive/Boolean B-rep volume compared with independent voxel solver representation")
