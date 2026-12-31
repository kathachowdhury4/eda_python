"""Conceptual 3D topology preview of a verified gate network.
Coordinates use explicit illustrative pitch, not design-rule checked physical routing.
"""
from typing import Any as _EDAAny
import math
from collections import defaultdict
from .netlist import order
from ..errors import ValidationError
from .gate_analysis import graph_metrics

COLORS={'INPUT':'#629ed0','AND':'#46bba0','OR':'#cfa35c','XOR':'#aa81e4','NOT':'#eb8994','BUF':'#a5b2c7','NAND':'#409a85','NOR':'#c58b4d','WIRE':'#e5b957'}

def layout(net: '_EDAAny',pitch_m: 'float'=0.0001) -> 'dict[str, _EDAAny]':
    if type(pitch_m) not in (float,int) or not math.isfinite(pitch_m) or not 1e-7<=pitch_m<=1e-2:raise ValidationError('Illustrative pitch must be 0.1µm to 10mm')
    seq=order(net);metrics=graph_metrics(net);depth=metrics['depth_by_node'];levels=defaultdict(list)
    for n in net['inputs']+[g['id'] for g in seq]:levels[depth[n]].append(n)
    positions={}
    for x,items in sorted(levels.items()):
        for y,n in enumerate(items):positions[n]=[x*pitch_m,y*pitch_m,0.]
    vertices=[];faces=[];groups=[];layers=[];layerids={}
    def box(x: '_EDAAny',y: '_EDAAny',z: '_EDAAny',w: '_EDAAny',d: '_EDAAny',h: '_EDAAny',typ: '_EDAAny') -> None:
        if min(w,d,h)<=0:raise ValidationError('Degenerate display mesh')
        if typ not in layerids:
            layerids[typ]=len(layers);layers.append({'name':typ,'color':COLORS[typ],'explode':0})
        i=len(vertices);vertices.extend([[x+a*w,y+b*d,z+c*h] for a,b,c in ((0,0,0),(1,0,0),(1,1,0),(0,1,0),(0,0,1),(1,0,1),(1,1,1),(0,1,1))])
        triangles=((0,2,1),(0,3,2),(4,5,6),(4,6,7),(0,1,5),(0,5,4),(1,2,6),(1,6,5),(2,3,7),(2,7,6),(3,0,4),(3,4,7))
        faces.extend([[i+j for j in t] for t in triangles]);groups.extend([layerids[typ]]*len(triangles))
    p=float(pitch_m);nodes=[]
    for name in net['inputs']+[g['id'] for g in seq]:
        typ='INPUT' if name in net['inputs'] else next(g['op'] for g in seq if g['id']==name)
        x,y,z=positions[name];box(x-p*.25,y-p*.25,z,p*.5,p*.5,p*.25,typ);nodes.append({'id':name,'gate':typ,'center_m':[x,y,p*.125]})
    routes=[];wirewidth=p*.035
    def segment(a: '_EDAAny',b: '_EDAAny') -> None:
        dx=[abs(a[i]-b[i]) for i in range(3)]
        if sum(t>p*1e-10 for t in dx)!=1:return
        axis=max(range(3),key=lambda i:dx[i]);base=[min(a[i],b[i])-wirewidth/2 for i in range(3)];length=[wirewidth]*3;length[axis]+=dx[axis]
        box(*base,*length,'WIRE')
    for g in seq:
        for arg in dict.fromkeys(g['args']):
            ax,ay,_=positions[arg];bx,by,_=positions[g['id']]
            h=p*(.5+.08*(len(routes)%12));z=p*.25
            points=[[ax,ay,z],[ax,ay,h],[bx,ay,h],[bx,by,h],[bx,by,z]]
            clean=[points[0]]
            for q in points[1:]:
                if q!=clean[-1]:segment(clean[-1],q);clean.append(q)
            routes.append({'from':arg,'to':g['id'],'polyline_m':clean,'length_m':sum(math.dist(a,b) for a,b in zip(clean,clean[1:]))})
    return {'geometry':{'vertices_m':vertices,'surface_triangles':faces,'face_groups':groups,'layers':layers},'field':None,'nodes':nodes,'routes':routes,'metrics':{'node_count':len(nodes),'route_count':len(routes),'illustrative_wire_length_m':sum(r['length_m'] for r in routes),'logic_depth':metrics['logic_depth'],'pitch_m':p},'scope':'illustrative topological gate placement with Manhattan polylines; not technology-mapped placement, legal detailed routing, DRC, extraction or a solved physical field'}

def viewer_html(result: '_EDAAny') -> '_EDAAny':
    from ..viewer import scene,html_viewer
    s=scene('Verified gate-network topology','EDA-COMPILER',result,result['scope'])
    s['status']='computed_abstract_geometry_only'
    return html_viewer([s])
