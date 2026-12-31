"""Spatial hash healing and conforming edge-based tetrahedral refinement."""
from typing import Any as _EDAAny
import itertools,math
from collections import defaultdict
import numpy as np
from ..spec import require,positive,result

def heal(vertices: '_EDAAny',tolerance: '_EDAAny') -> 'dict[str, _EDAAny]':
    positive(tolerance=tolerance);require(1<=len(vertices)<=1000 and all(len(v)==3 for v in vertices),'Point limit')
    bins=defaultdict(list);unique=[];mapping=[]
    for v in vertices:
        key=tuple(math.floor(x/tolerance) for x in v)
        x,y,z=key
        nearby=[i for a in (x-1,x,x+1) for b in (y-1,y,y+1) for c in (z-1,z,z+1) for i in bins.get((a,b,c),()) if math.dist(v,unique[i])<=tolerance]
        if nearby:i=min(nearby)
        else:i=len(unique);unique.append(v);bins[key].append(i)
        mapping.append(i)
    return result(dict(unique=len(unique)),vertices=unique,mapping=mapping)

def refine_mesh(vertices: '_EDAAny',tetrahedra: '_EDAAny',values: '_EDAAny',edge: '_EDAAny'=None) -> 'dict[str, _EDAAny]':
    """Split a shared edge across *every* incident element, avoiding hanging nodes."""
    v=np.asarray(vertices,float);t=np.asarray(tetrahedra,int);f=np.asarray(values,float)
    require(v.ndim==2 and v.shape[1]==3 and 4<=len(v)<=20000 and t.ndim==2 and t.shape[1]==4 and 1<=len(t)<=50000 and f.shape==(len(v),),'Mesh arrays')
    require(np.all((t>=0)&(t<len(v))) and all(len(set(q))==4 for q in t),'Connectivity')
    def signed(x: '_EDAAny',q: '_EDAAny') -> '_EDAAny':return np.linalg.det(x[q[1:]]-x[q[0]])/6
    vol=np.array([signed(v,q) for q in t]);require(np.all(vol!=0),'Degenerate tetrahedron')
    edges={tuple(sorted((int(a),int(b)))) for q in t for a,b in itertools.combinations(q,2)}
    a,b=max(sorted(edges),key=lambda p:math.dist(v[p[0]],v[p[1]])) if edge is None else tuple(sorted(edge))
    require((a,b) in edges,'Missing edge')
    n=len(v);nv=np.vstack([v,v[a]/2+v[b]/2]);nf=np.r_[f,f[a]/2+f[b]/2];nt=[];parent=[]
    for i,q in enumerate(t):
        parts=[np.where(q==a,n,q),np.where(q==b,n,q)] if a in q and b in q else [q.copy()]
        for p in parts:
            if signed(nv,p)<0:p[1],p[2]=p[2],p[1]
            nt.append(p);parent.append(i)
    nt=np.array(nt);child=np.array([signed(nv,q) for q in nt]);require(np.all(child>0),'Invalid child')
    require(np.allclose(np.bincount(parent,weights=child,minlength=len(t)),abs(vol),rtol=1e-10,atol=0),'Parent volume conservation')
    faces=np.sort(np.array([q[list(face)] for q in nt for face in itertools.combinations(range(4),3)]),axis=1)
    face,count=np.unique(faces,axis=0,return_counts=True);require(max(count)<=2,'Nonmanifold face')
    return result(dict(children=len(nt),volume=math.fsum(child),split_elements=len(nt)-len(t)),geometry=dict(vertices_m=nv,tetrahedra=nt,surface_triangles=face[count==1]),field=dict(name='Interpolated input field',unit='input',nodal_values=nf),parent_elements=parent,split_edge=[a,b])

def refine(vertices: '_EDAAny',values: '_EDAAny') -> '_EDAAny':
    require(len(vertices)==4 and len(values)==4,'Single tetra scope')
    return refine_mesh(vertices,[[0,1,2,3]],values)
