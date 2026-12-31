"""Parametric constructive solid geometry with physical material raster and
oriented, topology-audited voxel boundary mesh. SI units throughout.
Approximate voxel discretization is explicit; not a general B-rep kernel.
"""
from typing import Any as _EDAAny
from eda.observability import instrument as _eda_instrument
import math
import numpy as np
from ..spec import require

def _vec(v: '_EDAAny',n: 'int'=3) -> '_EDAAny':
    a=np.asarray(v,float);require(a.shape==(n,) and np.isfinite(a).all(),"Finite vector");return a

def _evaluate(node: 'dict[_EDAAny, _EDAAny]',xyz: '_EDAAny',depth: 'int'=0) -> '_EDAAny':
    require(type(node) is dict and depth<16,"CSG node/depth")
    kind=node.get('kind')
    if kind in ('union','intersection','difference'):
        require(set(node)=={'kind','left','right'},"Boolean node schema")
        a=_evaluate(node['left'],xyz,depth+1);b=_evaluate(node['right'],xyz,depth+1)
        return np.minimum(a,b) if kind=='union' else np.maximum(a,b if kind=='intersection' else -b)
    require(kind in ('box','sphere','cylinder'),"CSG primitive")
    expected={'kind','center','rotation'}|{'box':{'half_size'},'sphere':{'radius'},'cylinder':{'radius','half_height'}}[kind]
    require(set(node)==expected,"Primitive schema")
    c=_vec(node['center']);R=np.asarray(node['rotation'],float)
    require(R.shape==(3,3) and np.isfinite(R).all() and np.max(abs(R.T@R-np.eye(3)))<1e-9 and abs(np.linalg.det(R)-1)<1e-9,"Proper rotation")
    q=(xyz-c)@R
    if kind=='box':
        h=_vec(node['half_size']);require((h>0).all(),"Positive box dimensions");d=abs(q)-h
        return np.linalg.norm(np.maximum(d,0),axis=-1)+np.minimum(d.max(axis=-1),0)
    radius=float(node['radius']);require(math.isfinite(radius) and radius>0,"Positive radius")
    if kind=='sphere':return np.linalg.norm(q,axis=-1)-radius
    h=float(node['half_height']);require(math.isfinite(h) and h>0,"Positive height")
    d=np.stack([np.linalg.norm(q[...,:2],axis=-1)-radius,abs(q[...,2])-h],axis=-1)
    return np.linalg.norm(np.maximum(d,0),axis=-1)+np.minimum(d.max(axis=-1),0)

def raster(shape: 'list[_EDAAny]',size: '_EDAAny',regions: 'list[_EDAAny]') -> 'tuple[_EDAAny, ...]':
    require(type(shape) is list and len(shape)==3 and all(type(x) is int and 2<=x<=256 for x in shape) and math.prod(shape)<=2_000_000,"Geometry grid budget")
    L=_vec(size);require((L>0).all(),"Positive domain")
    require(type(regions) is list and 1<=len(regions)<=32,"Region budget")
    h=L/shape;axes=[(np.arange(n)+.5)*d for n,d in zip(shape,h)]
    labels=np.zeros(shape,np.int16);seen=set()
    # Bounded slices, no full XYZ allocation for large geometries.
    for row in regions:
        require(type(row) is dict and set(row)=={'material','solid'} and type(row['material']) is int and 1<=row['material']<=32767 and row['material'] not in seen,"Unique material region")
        seen.add(row['material'])
        for i in range(0,shape[0],8):
            xyz=np.stack(np.meshgrid(axes[0][i:i+8],axes[1],axes[2],indexing='ij'),axis=-1)
            mask=_evaluate(row['solid'],xyz)<=0
            labels[i:i+8][mask]=row['material']
    return labels,axes,h

def surface(labels: '_EDAAny',h: '_EDAAny',material: '_EDAAny'=None) -> 'dict[_EDAAny, _EDAAny]':
    """Each exterior face emitted once, outward winding, shared indexed vertices."""
    labels=np.asarray(labels);h=_vec(h);require(labels.ndim==3 and (h>0).all(),"Voxel surface input")
    active=labels!=0 if material is None else labels==material
    require(active.any(),"Empty solid")
    boundary=np.pad(active,1);faces=[];verts=[];lookup={};area=0.
    # Each pair (u,v) satisfies positive axis winding.
    for axis in range(3):
        u=(axis+1)%3;v=(axis+2)%3
        for side in (-1,1):
            sl=[slice(1,-1)]*3;sl[axis]=slice(0,-2) if side<0 else slice(2,None)
            ids=np.argwhere(active & ~boundary[tuple(sl)])
            require(len(faces)+2*len(ids)<=800000,"Surface triangle budget")
            area+=len(ids)*h[u]*h[v]
            for i in ids:
                p=i.copy();p[axis]+=side>0
                corners=[]
                for a,b in ((0,0),(1,0),(1,1),(0,1)):
                    q=p.copy();q[u]+=a;q[v]+=b;key=tuple(map(int,q))
                    if key not in lookup:lookup[key]=len(verts);verts.append((q*h).tolist())
                    corners.append(lookup[key])
                a,b,c,d=corners
                faces.extend(((a,b,c),(a,c,d)) if side>0 else ((a,c,b),(a,d,c)))
    vv=np.asarray(verts);tt=np.asarray(faces);tri=vv[tt]
    volume=float(np.einsum('ij,ij->i',tri[:,0],np.cross(tri[:,1],tri[:,2])).sum()/6)
    edges=np.concatenate([tt[:,[0,1]],tt[:,[1,2]],tt[:,[2,0]]])
    _,cnt=np.unique(np.sort(edges,axis=1),axis=0,return_counts=True)
    volume_cells=float(active.sum()*np.prod(h))
    require(abs(volume-volume_cells)<=max(volume_cells*1e-9,1e-30),"Oriented mesh volume mismatch")
    return dict(vertices=vv,triangles=tt,area_m2=float(area),volume_m3=volume,voxel_volume_m3=volume_cells,open_edges=int((cnt==1).sum()),nonmanifold_edges=int((cnt>2).sum()),watertight=bool((cnt==2).all()))

@_eda_instrument("upgrade092.geometry.model")
def model(shape: '_EDAAny',size: '_EDAAny',regions: '_EDAAny',mesh_material: '_EDAAny'=None,include_mesh: 'bool'=False) -> 'dict[_EDAAny, _EDAAny]':
    labels,_,h=raster(shape,size,regions);m=surface(labels,h,mesh_material)
    counts={str(int(i)):int(n) for i,n in zip(*np.unique(labels,return_counts=True))}
    if not include_mesh:m.pop('vertices');m.pop('triangles')
    else:
        require(m['watertight'],"Invalid topology for closed mesh export")
        m['vertices']=m['vertices'].tolist();m['triangles']=m['triangles'].tolist()
    return dict(shape=shape,material_cells=counts,material_volumes_m3={k:v*float(np.prod(h)) for k,v in counts.items()},surface=m,scope="Ordered material CSG; conservative voxel geometry, not exact curved B-rep")
