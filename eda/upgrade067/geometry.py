"""Mesh export of actual routed grid edges and placed gate footprints."""
from typing import Any as _EDAAny
from ..errors import ValidationError
from ..viewer import scene,html_viewer
import math
def make_geometry(result: '_EDAAny') -> 'dict[str, _EDAAny]':
    if result.get('status')!='PASS':raise ValidationError('Verified route required')
    project=result['project'];rules=project['rules'];p=rules['pitch_m'];layer_pitch=rules['layer_height_m'];w=rules['trace_width_m'];thick=rules['trace_thickness_m'];vr=rules['via_radius_m']
    verts=[];faces=[];groups=[];layers=[{'name':'Gate footprints','color':'#477fac','explode':0},{'name':'Planar traces','color':'#d5a44d','explode':0},{'name':'Vertical vias','color':'#77c9af','explode':0}]
    def box(origin: '_EDAAny',size: '_EDAAny',group: '_EDAAny') -> None:
        if len(faces)>=195000:raise ValidationError('Routed geometry exceeds viewer mesh budget')
        i=len(verts);x,y,z=origin;a,b,c=size
        verts.extend([[x+u*a,y+v*b,z+t*c] for u,v,t in ((0,0,0),(1,0,0),(1,1,0),(0,1,0),(0,0,1),(1,0,1),(1,1,1),(0,1,1))])
        ts=((0,2,1),(0,3,2),(4,5,6),(4,6,7),(0,1,5),(0,5,4),(1,2,6),(1,6,5),(2,3,7),(2,7,6),(3,0,4),(3,4,7))
        faces.extend([[i+j for j in t] for t in ts]);groups.extend([group]*len(ts))
    for cell in project['cell_footprints'].values():
        x,y=cell['origin'];a,b=cell['size_sites'];box([(x-.5)*p,(y-.5)*p,-layer_pitch*.5],[a*p,b*p,layer_pitch*.4],0)
    for record in result['routing']['nets']:
        for a,b in record['edges']:
            x,y,z=[min(a[i],b[i]) for i in range(3)]
            if a[2]==b[2]:
                box([x*p-w/2,y*p-w/2,z*layer_pitch-thick/2],[abs(a[0]-b[0])*p+w,abs(a[1]-b[1])*p+w,thick],1)
            else:
                # Square visual proxy for cylindrical via, exact layer height.
                box([x*p-vr,y*p-vr,z*layer_pitch],[2*vr,2*vr,layer_pitch],2)
    return {'geometry':{'vertices_m':verts,'surface_triangles':faces,'face_groups':groups,'layers':layers},'field':None,'metrics':result['metrics'],'scope':'3D mesh of actual checked research-grid routes; square via visualization proxy, not manufacturing geometry or a solved EM field'}
def viewer(result: '_EDAAny') -> '_EDAAny':
    r=make_geometry(result);s=scene('Compiler linked routed-grid geometry','EDA-ROUTED-COMPILER',r,r['scope']);s['status']='computed_geometry_only';return html_viewer([s])
